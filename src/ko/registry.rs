use crate::ko::genome::{DatasetStats, GenomeDataset};
use anyhow::{bail, Context, Result};
use chrono::Local;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;

pub const DEFAULT_PROFILE_ID: &str = "default";
pub const DEFAULT_PROFILE_NAME: &str = "Fusarium_graminearum PH-1 (NWAFU FgBase YL 1.0, 6 contigs)";

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GenomeProfile {
    pub id: String,
    pub name: String,
    pub description: String,
    pub genome_path: String,
    pub annotation_path: String,
    pub is_builtin: bool,
    pub managed: bool,
    pub created_at: String,
    pub stats: Option<DatasetStats>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct RegistryFile {
    active_id: String,
    profiles: Vec<GenomeProfile>,
}

fn probe_writable_dir(dir: &Path) -> bool {
    if fs::create_dir_all(dir).is_err() {
        return false;
    }
    let probe = dir.join(".write_probe");
    match fs::File::create(&probe) {
        Ok(f) => {
            drop(f);
            let _ = fs::remove_file(&probe);
            true
        }
        Err(_) => false,
    }
}

fn resolve_builtin_data_dir(app_dir: &Path) -> PathBuf {
    let direct = app_dir.join("data");
    if direct.exists() {
        return direct;
    }
    let mut candidates = vec![app_dir.join("..").join("Resources").join("data")];
    if let Ok(cwd) = std::env::current_dir() {
        candidates.push(cwd.join("data"));
    }
    candidates.push(app_dir.join("..").join("..").join("data"));
    for c in &candidates {
        if c.join("genome.fa.gz").exists() && c.join("ann.gff3.gz").exists() {
            return c.clone();
        }
    }
    direct
}

fn fallback_user_data_dir() -> PathBuf {
    let dir = crate::model::preferences::Preferences::app_data_dir().join("ko_data");
    let _ = fs::create_dir_all(&dir);
    dir
}

pub struct GenomeRegistry {
    app_dir: PathBuf,
    builtin_data_dir: PathBuf,
    user_data_dir: PathBuf,
    registry_path: PathBuf,
    custom_dir: PathBuf,
    active_id: String,
    profiles: Vec<GenomeProfile>,
    cache: HashMap<String, Arc<GenomeDataset>>,
}

impl GenomeRegistry {
    pub fn open(app_dir: &Path) -> Result<Self> {
        let builtin_data_dir = resolve_builtin_data_dir(app_dir);
        let app_data_dir = builtin_data_dir.clone();
        let user_data_dir = if probe_writable_dir(&app_data_dir) {
            app_data_dir.clone()
        } else {
            fallback_user_data_dir()
        };
        let registry_path = user_data_dir.join("genomes.json");
        let custom_dir = user_data_dir.join("custom");

        let mut active_id = DEFAULT_PROFILE_ID.to_string();
        let mut profiles: Vec<GenomeProfile> = Vec::new();

        if registry_path.exists() {
            if let Ok(raw) = fs::read_to_string(&registry_path) {
                let text = raw.strip_prefix('\u{feff}').unwrap_or(&raw);
                if let Ok(rf) = serde_json::from_str::<RegistryFile>(text) {
                    active_id = rf.active_id;
                    profiles = rf.profiles;
                }
            }
        }

        // Ensure built-in default profile exists when data/genome.fa.gz & data/ann.gff3.gz exist
        let def_fa = app_data_dir.join("genome.fa.gz");
        let def_ann = app_data_dir.join("ann.gff3.gz");
        if def_fa.exists() && def_ann.exists() {
            if let Some(existing) = profiles.iter_mut().find(|p| p.id == DEFAULT_PROFILE_ID) {
                existing.is_builtin = true;
                existing.managed = false;
                existing.genome_path = "data/genome.fa.gz".to_string();
                existing.annotation_path = "data/ann.gff3.gz".to_string();
            } else {
                profiles.insert(
                    0,
                    GenomeProfile {
                        id: DEFAULT_PROFILE_ID.to_string(),
                        name: DEFAULT_PROFILE_NAME.to_string(),
                        description: "内置参考基因组（禾谷镰孢 PH-1，NWAFU FgBase YL 1.0，Lu et al., 2022，fgbase.wheatscab.com）".to_string(),
                        genome_path: "data/genome.fa.gz".to_string(),
                        annotation_path: "data/ann.gff3.gz".to_string(),
                        is_builtin: true,
                        managed: false,
                        created_at: "built-in".to_string(),
                        stats: None,
                    },
                );
            }
        }

        if !profiles.iter().any(|p| p.id == active_id) {
            active_id = profiles
                .first()
                .map(|p| p.id.clone())
                .unwrap_or_else(|| DEFAULT_PROFILE_ID.to_string());
        }

        Ok(Self {
            app_dir: app_dir.to_path_buf(),
            builtin_data_dir,
            user_data_dir,
            registry_path,
            custom_dir,
            active_id,
            profiles,
            cache: HashMap::new(),
        })
    }

    pub fn custom_dir(&self) -> &Path {
        &self.custom_dir
    }

    pub fn active_id(&self) -> &str {
        &self.active_id
    }

    pub fn list_profiles(&self) -> (String, Vec<GenomeProfile>) {
        (self.active_id.clone(), self.profiles.clone())
    }

    pub fn get_profile(&self, id: &str) -> Option<&GenomeProfile> {
        self.profiles.iter().find(|p| p.id == id)
    }

    fn resolve_path(&self, stored: &str) -> PathBuf {
        let p = Path::new(stored);
        if p.is_absolute() {
            return p.to_path_buf();
        }
        if stored == "data/genome.fa.gz" {
            return self.builtin_data_dir.join("genome.fa.gz");
        }
        if stored == "data/ann.gff3.gz" {
            return self.builtin_data_dir.join("ann.gff3.gz");
        }
        let in_user = self.user_data_dir.join(p);
        if in_user.exists() {
            return in_user;
        }
        if let Some(stripped) = stored.strip_prefix("data/") {
            let in_user_stripped = self.user_data_dir.join(stripped);
            if in_user_stripped.exists() {
                return in_user_stripped;
            }
        }
        self.app_dir.join(p)
    }

    fn stored_rel_for_managed(&self, full_path: &Path) -> String {
        if let Ok(rel) = full_path.strip_prefix(&self.app_dir) {
            return rel.to_string_lossy().replace('\\', "/");
        }
        if let Ok(rel) = full_path.strip_prefix(&self.user_data_dir) {
            return rel.to_string_lossy().replace('\\', "/");
        }
        full_path.to_string_lossy().into_owned()
    }

    fn save(&self) -> Result<()> {
        if let Some(parent) = self.registry_path.parent() {
            fs::create_dir_all(parent)?;
        }
        let rf = RegistryFile {
            active_id: self.active_id.clone(),
            profiles: self.profiles.clone(),
        };
        let json = serde_json::to_string_pretty(&rf)?;
        fs::write(&self.registry_path, json)?;
        Ok(())
    }

    pub fn load_by_id(&mut self, id: &str) -> Result<(GenomeProfile, Arc<GenomeDataset>)> {
        if let Some(ds) = self.cache.get(id).cloned() {
            let prof = self
                .get_profile(id)
                .cloned()
                .with_context(|| format!("未找到基因组配置：{}", id))?;
            return Ok((prof, ds));
        }
        let idx = self
            .profiles
            .iter()
            .position(|p| p.id == id)
            .with_context(|| format!("未找到基因组配置：{}", id))?;
        let fa = self.resolve_path(&self.profiles[idx].genome_path);
        let ann = self.resolve_path(&self.profiles[idx].annotation_path);
        if !fa.exists() {
            bail!("基因组 FASTA 文件不存在：{}", fa.display());
        }
        if !ann.exists() {
            bail!("注释文件不存在：{}", ann.display());
        }
        let ds = Arc::new(GenomeDataset::load(&fa, &ann)?);
        let stats_changed = self.profiles[idx].stats.is_none();
        self.profiles[idx].stats = Some(ds.stats.clone());
        self.cache.insert(id.to_string(), ds.clone());
        if stats_changed && self.registry_path.exists() {
            let _ = self.save();
        }
        Ok((self.profiles[idx].clone(), ds))
    }

    pub fn active_dataset(&mut self) -> Result<(GenomeProfile, Arc<GenomeDataset>)> {
        let id = self.active_id.clone();
        self.load_by_id(&id)
    }

    pub fn select(&mut self, id: &str) -> Result<(GenomeProfile, Arc<GenomeDataset>)> {
        let (prof, ds) = self.load_by_id(id)?;
        self.active_id = id.to_string();
        self.save()?;
        Ok((prof, ds))
    }

    pub fn generate_id(&self, name: &str) -> String {
        let base: String = name
            .chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() {
                    c.to_ascii_lowercase()
                } else {
                    '-'
                }
            })
            .collect();
        let slug = base
            .split('-')
            .filter(|s| !s.is_empty())
            .collect::<Vec<_>>()
            .join("-");
        let prefix = if slug.is_empty() {
            "custom".to_string()
        } else {
            slug.chars().take(24).collect()
        };
        let mut candidate = prefix.clone();
        let mut n = 2usize;
        while candidate == DEFAULT_PROFILE_ID || self.profiles.iter().any(|p| p.id == candidate) {
            candidate = format!("{}-{}", prefix, n);
            n += 1;
        }
        candidate
    }

    pub fn add_local(
        &mut self,
        name: &str,
        description: &str,
        genome_path: &Path,
        annotation_path: &Path,
        copy_to_data: bool,
        set_active: bool,
    ) -> Result<(GenomeProfile, Arc<GenomeDataset>)> {
        let name = name.trim();
        if name.is_empty() {
            bail!("请填写基因组名称");
        }
        if !genome_path.exists() {
            bail!("基因组 FASTA 文件不存在：{}", genome_path.display());
        }
        if !annotation_path.exists() {
            bail!("注释文件不存在：{}", annotation_path.display());
        }

        // Validate & index before registering
        let ds = Arc::new(GenomeDataset::load(genome_path, annotation_path)?);
        let id = self.generate_id(name);

        let (stored_fa, stored_ann, managed) = if copy_to_data {
            let dir = self.custom_dir.join(&id);
            fs::create_dir_all(&dir)?;
            let fa_name = genome_path
                .file_name()
                .map(|s| s.to_string_lossy().into_owned())
                .unwrap_or_else(|| "genome.fa".to_string());
            let ann_name = annotation_path
                .file_name()
                .map(|s| s.to_string_lossy().into_owned())
                .unwrap_or_else(|| "annotation.gff3".to_string());
            let dst_fa = dir.join(&fa_name);
            let dst_ann = dir.join(&ann_name);
            if let Err(e) = fs::copy(genome_path, &dst_fa)
                .and_then(|_| fs::copy(annotation_path, &dst_ann))
            {
                let _ = fs::remove_dir_all(&dir);
                return Err(e.into());
            }
            (
                self.stored_rel_for_managed(&dst_fa),
                self.stored_rel_for_managed(&dst_ann),
                true,
            )
        } else {
            let abs_fa = genome_path
                .canonicalize()
                .unwrap_or_else(|_| genome_path.to_path_buf());
            let abs_ann = annotation_path
                .canonicalize()
                .unwrap_or_else(|_| annotation_path.to_path_buf());
            (
                abs_fa.to_string_lossy().into_owned(),
                abs_ann.to_string_lossy().into_owned(),
                false,
            )
        };

        let profile = GenomeProfile {
            id: id.clone(),
            name: name.to_string(),
            description: description.trim().to_string(),
            genome_path: stored_fa,
            annotation_path: stored_ann,
            is_builtin: false,
            managed,
            created_at: Local::now().format("%Y-%m-%d %H:%M:%S").to_string(),
            stats: Some(ds.stats.clone()),
        };
        self.profiles.push(profile.clone());
        self.cache.insert(id.clone(), ds.clone());
        if set_active {
            self.active_id = id;
        }
        self.save()?;
        Ok((profile, ds))
    }

    pub fn add_managed(
        &mut self,
        id: String,
        name: &str,
        description: &str,
        staged_genome_path: &Path,
        staged_ann_path: &Path,
        set_active: bool,
    ) -> Result<(GenomeProfile, Arc<GenomeDataset>)> {
        let name = name.trim();
        let cleanup_dir = staged_genome_path.parent().map(|p| p.to_path_buf());
        if name.is_empty() {
            if let Some(d) = cleanup_dir {
                let _ = fs::remove_dir_all(d);
            }
            bail!("请填写基因组名称");
        }
        let ds = match GenomeDataset::load(staged_genome_path, staged_ann_path) {
            Ok(d) => Arc::new(d),
            Err(e) => {
                if let Some(d) = cleanup_dir {
                    let _ = fs::remove_dir_all(d);
                }
                return Err(e);
            }
        };

        let rel_fa = self.stored_rel_for_managed(staged_genome_path);
        let rel_ann = self.stored_rel_for_managed(staged_ann_path);

        let profile = GenomeProfile {
            id: id.clone(),
            name: name.to_string(),
            description: description.trim().to_string(),
            genome_path: rel_fa,
            annotation_path: rel_ann,
            is_builtin: false,
            managed: true,
            created_at: Local::now().format("%Y-%m-%d %H:%M:%S").to_string(),
            stats: Some(ds.stats.clone()),
        };
        self.profiles.push(profile.clone());
        self.cache.insert(id.clone(), ds.clone());
        if set_active {
            self.active_id = id;
        }
        self.save()?;
        Ok((profile, ds))
    }

    pub fn delete(&mut self, id: &str) -> Result<String> {
        if id == DEFAULT_PROFILE_ID {
            bail!("内置默认基因组不能删除");
        }
        let Some(pos) = self.profiles.iter().position(|p| p.id == id) else {
            bail!("未找到基因组配置：{}", id);
        };
        let removed = self.profiles.remove(pos);
        self.cache.remove(id);
        if removed.managed {
            let dir = self.custom_dir.join(&removed.id);
            if dir.exists() {
                let _ = fs::remove_dir_all(&dir);
            }
        }
        if self.active_id == id {
            self.active_id = self
                .profiles
                .first()
                .map(|p| p.id.clone())
                .unwrap_or_else(|| DEFAULT_PROFILE_ID.to_string());
        }
        self.save()?;
        Ok(self.active_id.clone())
    }
}
