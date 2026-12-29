use crate::ko::thermo::rc;
use anyhow::{bail, Result};
use indexmap::IndexMap;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::fs;
use std::path::{Path, PathBuf};

pub const VERSION: &str = "3.0";
pub const WHEATSCAB_URL: &str = "http://www.wheatscab.com";
pub const NEIGHBOR_WARN: &str =
    "后续做转化子验证时建议补测邻基因 RT-qPCR 并做目标基因回补实验，以防出现邻基因效应。";
pub const BUILTIN_MARKERS: [&str; 2] = ["HTK", "G418"];

pub fn is_builtin_marker(id: &str) -> bool {
    BUILTIN_MARKERS.iter().any(|&b| b.eq_ignore_ascii_case(id.trim()))
}

/// Sanitize raw DNA/FASTA marker sequence into uppercase A/C/G/T (converting U -> T).
/// If multiple FASTA records are pasted, only the first record is parsed.
pub fn sanitize_marker_seq(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for line in raw.lines() {
        let t = line.trim();
        if t.starts_with('>') || t.starts_with(';') {
            if !out.is_empty() {
                break;
            }
            continue;
        }
        for ch in t.chars() {
            match ch.to_ascii_uppercase() {
                'A' | 'C' | 'G' | 'T' => out.push(ch.to_ascii_uppercase()),
                'U' => out.push('T'),
                _ => {}
            }
        }
    }
    out
}

/// Automatically derive Split-Marker 5' fusion tails from a full 5'->3' insertion cassette sequence.
/// Returns `(tail_2r, tail_3f, insert_len)` where:
/// - `tail_2r` = reverse complement of the 5' start (`seq[0..overlap_len]`)
/// - `tail_3f` = 3' end (`seq[len - overlap_len..len]`)
/// - `insert_len` = total sanitized cassette length in bp.
pub fn derive_marker_tails_from_cassette(
    raw_seq: &str,
    overlap_len: usize,
) -> Result<(String, String, usize)> {
    let clean = sanitize_marker_seq(raw_seq);
    let ov = overlap_len.clamp(15, 40);
    let min_len = ov * 2;
    if clean.len() < min_len {
        bail!(
            "插入序列过短（仅 {} bp 有效碱基），至少需要 {} bp（2 × {} nt）才能互不重叠地截取 2R/3F 融合接头",
            clean.len(),
            min_len,
            ov
        );
    }
    let tail_2r = rc(&clean[..ov]);
    let tail_3f = clean[clean.len() - ov..].to_string();
    Ok((tail_2r, tail_3f, clean.len()))
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Config {
    pub len: [usize; 2],
    pub gc: [f64; 2],
    pub tm: [f64; 2],
    pub tm_target: f64,
    pub gc_target: f64,
    pub poly: usize,
    pub margin_max: usize,
    pub margin_tiers: Vec<usize>,
    pub p1: [usize; 2],
    pub p2: [usize; 2],
    pub p56: [usize; 2],
    pub gap7: [usize; 2],
    pub gap8: [usize; 2],
    pub insert_len: usize,
    pub w_hairpin: f64,
    pub w_homodimer: f64,
    pub w_tm: f64,
    pub w_gc: f64,
    pub p_end_gc: f64,
    pub p_utr: f64,
    pub p_utr_frac: f64,
    pub p_utr_depth: f64,
    pub p_utr_cap: f64,
    pub p_other: f64,
    pub p_inside: f64,
    pub inside_max: usize,
    pub neighbor_warn_gap: i64,
    pub top_k: usize,
    pub top_k_pair: usize,
    pub pool_mult: usize,
    pub spec_tries: usize,
    pub markers: IndexMap<String, [String; 2]>,
    #[serde(default)]
    pub marker_labels: IndexMap<String, String>,
    #[serde(default)]
    pub marker_insert_lens: IndexMap<String, usize>,
    pub marker: String,
}

impl Default for Config {
    fn default() -> Self {
        let mut markers = IndexMap::new();
        markers.insert(
            "HTK".to_string(),
            [
                "TTGACCTCCACTAGCTCCAGCCAAGCC".to_string(),
                "CGTCCGCAATGTGTTATTAAGTCGAC".to_string(),
            ],
        );
        markers.insert(
            "G418".to_string(),
            [
                "CAGATACGGCAGAGAAATCGCAACCTC".to_string(),
                "GTTTAGATTCCAAGTGTCTACTGCTGGC".to_string(),
            ],
        );
        let mut marker_labels = IndexMap::new();
        marker_labels.insert("HTK".to_string(), "潮霉素".to_string());
        marker_labels.insert("G418".to_string(), "遗传霉素".to_string());
        let mut marker_insert_lens = IndexMap::new();
        marker_insert_lens.insert("HTK".to_string(), 1400);
        marker_insert_lens.insert("G418".to_string(), 1400);
        Self {
            len: [19, 23],
            gc: [45.0, 60.0],
            tm: [58.0, 62.0],
            tm_target: 60.0,
            gc_target: 52.0,
            poly: 5,
            margin_max: 250,
            margin_tiers: vec![250, 600, 1000],
            p1: [800, 1200],
            p2: [800, 1200],
            p56: [400, 900],
            gap7: [200, 800],
            gap8: [200, 800],
            insert_len: 1400,
            w_hairpin: 6.0,
            w_homodimer: 2.0,
            w_tm: 3.0,
            w_gc: 0.3,
            p_end_gc: 4.0,
            p_utr: 8.0,
            p_utr_frac: 12.0,
            p_utr_depth: 0.05,
            p_utr_cap: 50.0,
            p_other: 60.0,
            p_inside: 1.5,
            inside_max: 500,
            neighbor_warn_gap: 500,
            top_k: 40,
            top_k_pair: 90,
            pool_mult: 3,
            spec_tries: 10,
            markers,
            marker_labels,
            marker_insert_lens,
            marker: "HTK".to_string(),
        }
    }
}

pub fn marker_label(name: &str) -> &'static str {
    match name {
        "HTK" => "潮霉素",
        "G418" => "遗传霉素",
        _ => "",
    }
}

impl Config {
    fn merge_json_file(&mut self, path: &Path) -> Result<()> {
        let raw = fs::read_to_string(path)?;
        let content = raw.strip_prefix('\u{feff}').unwrap_or(&raw);
        let val: Value = serde_json::from_str(content)?;
        if let Value::Object(map) = val {
            if let Some(v) = map.get("len").and_then(parse_usize_pair) {
                self.len = v;
            }
            if let Some(v) = map.get("gc").and_then(parse_f64_pair) {
                self.gc = v;
            }
            if let Some(v) = map.get("tm").and_then(parse_f64_pair) {
                self.tm = v;
            }
            if let Some(v) = map.get("tm_target").and_then(Value::as_f64) {
                self.tm_target = v;
            }
            if let Some(v) = map.get("gc_target").and_then(Value::as_f64) {
                self.gc_target = v;
            }
            if let Some(v) = map.get("poly").and_then(Value::as_u64) {
                self.poly = v as usize;
            }
            if let Some(v) = map.get("margin_max").and_then(Value::as_u64) {
                self.margin_max = v as usize;
            }
            if let Some(arr) = map.get("margin_tiers").and_then(Value::as_array) {
                let parsed: Vec<usize> = arr
                    .iter()
                    .filter_map(|x| x.as_u64().map(|n| n as usize))
                    .collect();
                if !parsed.is_empty() {
                    self.margin_tiers = parsed;
                }
            }
            if let Some(v) = map.get("p1").and_then(parse_usize_pair) {
                self.p1 = v;
            }
            if let Some(v) = map.get("p2").and_then(parse_usize_pair) {
                self.p2 = v;
            }
            if let Some(v) = map.get("p56").and_then(parse_usize_pair) {
                self.p56 = v;
            }
            if let Some(v) = map.get("gap7").and_then(parse_usize_pair) {
                self.gap7 = v;
            }
            if let Some(v) = map.get("gap8").and_then(parse_usize_pair) {
                self.gap8 = v;
            }
            if let Some(v) = map.get("insert_len").and_then(Value::as_u64) {
                self.insert_len = v as usize;
            }
            if let Some(v) = map.get("w_hairpin").and_then(Value::as_f64) {
                self.w_hairpin = v;
            }
            if let Some(v) = map.get("w_homodimer").and_then(Value::as_f64) {
                self.w_homodimer = v;
            }
            if let Some(v) = map.get("w_tm").and_then(Value::as_f64) {
                self.w_tm = v;
            }
            if let Some(v) = map.get("w_gc").and_then(Value::as_f64) {
                self.w_gc = v;
            }
            if let Some(v) = map.get("p_end_gc").and_then(Value::as_f64) {
                self.p_end_gc = v;
            }
            if let Some(v) = map.get("p_utr").and_then(Value::as_f64) {
                self.p_utr = v;
            }
            if let Some(v) = map.get("p_utr_frac").and_then(Value::as_f64) {
                self.p_utr_frac = v;
            }
            if let Some(v) = map.get("p_utr_depth").and_then(Value::as_f64) {
                self.p_utr_depth = v;
            }
            if let Some(v) = map.get("p_utr_cap").and_then(Value::as_f64) {
                self.p_utr_cap = v;
            }
            if let Some(v) = map.get("p_other").and_then(Value::as_f64) {
                self.p_other = v;
            }
            if let Some(v) = map.get("p_inside").and_then(Value::as_f64) {
                self.p_inside = v;
            }
            if let Some(v) = map.get("inside_max").and_then(Value::as_u64) {
                self.inside_max = v as usize;
            }
            if let Some(v) = map.get("neighbor_warn_gap").and_then(Value::as_i64) {
                self.neighbor_warn_gap = v;
            }
            if let Some(v) = map.get("top_k").and_then(Value::as_u64) {
                self.top_k = v as usize;
            }
            if let Some(v) = map.get("top_k_pair").and_then(Value::as_u64) {
                self.top_k_pair = v as usize;
            }
            if let Some(v) = map.get("pool_mult").and_then(Value::as_u64) {
                self.pool_mult = v as usize;
            }
            if let Some(v) = map.get("spec_tries").and_then(Value::as_u64) {
                self.spec_tries = v as usize;
            }
            if let Some(Value::Object(m_obj)) = map.get("markers") {
                for (k, v) in m_obj {
                    if let Some(arr) = v.as_array() {
                        if arr.len() == 2 {
                            if let (Some(a), Some(b)) = (arr[0].as_str(), arr[1].as_str()) {
                                let ca = sanitize_marker_seq(a);
                                let cb = sanitize_marker_seq(b);
                                if !ca.is_empty() && !cb.is_empty() {
                                    self.markers.insert(k.clone(), [ca, cb]);
                                }
                            }
                        }
                    }
                }
            }
            if let Some(Value::Object(lbl_obj)) = map.get("marker_labels") {
                for (k, v) in lbl_obj {
                    if let Some(s) = v.as_str() {
                        self.marker_labels.insert(k.clone(), s.to_string());
                    }
                }
            }
            if let Some(Value::Object(len_obj)) = map.get("marker_insert_lens") {
                for (k, v) in len_obj {
                    if let Some(n) = v.as_u64() {
                        if n > 0 {
                            self.marker_insert_lens.insert(k.clone(), n as usize);
                        }
                    }
                }
            }
            if let Some(v) = map.get("marker").and_then(Value::as_str) {
                self.marker = v.to_string();
            }
        }
        Ok(())
    }

    /// Load config.json from `app_dir` if present, then overlay per-user
    /// config.json if present (Windows: `%LOCALAPPDATA%\primer-designer\config.json`,
    /// macOS: `~/Library/Application Support/primer-designer/config.json`,
    /// Linux: `~/.config/primer-designer/config.json`).
    pub fn load_from_dir(app_dir: &Path) -> Result<Self> {
        let mut cfg = Self::default();
        let path = app_dir.join("config.json");
        if path.exists() {
            cfg.merge_json_file(&path)?;
        }
        if let Some(user_cfg) = user_config_path() {
            if user_cfg.exists() && user_cfg != path {
                cfg.merge_json_file(&user_cfg)?;
            }
        }
        Ok(cfg)
    }

    pub fn insert_len_for_marker(&self, marker: &str) -> usize {
        self.marker_insert_lens
            .get(marker)
            .copied()
            .filter(|&n| n > 0)
            .unwrap_or(self.insert_len)
    }

    pub fn label_for_marker(&self, marker: &str) -> String {
        if let Some(lbl) = self.marker_labels.get(marker) {
            if !lbl.trim().is_empty() {
                return lbl.trim().to_string();
            }
        }
        marker_label(marker).to_string()
    }

    /// Register or update a custom resistance/cassette/tag sequence marker.
    /// Built-in markers (`HTK`, `G418`) are protected from overwrite.
    pub fn upsert_custom_marker(
        &mut self,
        id: &str,
        label: &str,
        tail_2r: &str,
        tail_3f: &str,
        insert_len: Option<usize>,
    ) -> Result<String> {
        let clean_id = id.trim().to_string();
        if clean_id.is_empty() {
            bail!("自定义序列/标记盒名称不能为空");
        }
        if clean_id.chars().count() > 32 {
            bail!("名称过长（请控制在 32 个字符以内）");
        }
        if is_builtin_marker(&clean_id) {
            bail!("内置标记盒 HTK / G418 不可覆盖，请使用新的自定义名称（例如 NAT、BAR、GFP）");
        }
        let t2r = sanitize_marker_seq(tail_2r);
        let t3f = sanitize_marker_seq(tail_3f);
        if t2r.len() < 12 || t3f.len() < 12 {
            bail!(
                "2R 与 3F 的 5' 融合接头均需至少 12 nt 有效 DNA 碱基（当前：2R={} nt，3F={} nt）",
                t2r.len(),
                t3f.len()
            );
        }
        let ins = insert_len
            .filter(|&n| n > 0)
            .unwrap_or(self.insert_len);
        // Deduplicate case-insensitively (e.g. replacing "nat1" with "NAT1")
        let old_keys: Vec<String> = self
            .markers
            .keys()
            .filter(|k| k.eq_ignore_ascii_case(&clean_id) && **k != clean_id)
            .cloned()
            .collect();
        for ok in old_keys {
            self.markers.shift_remove(&ok);
            self.marker_labels.shift_remove(&ok);
            self.marker_insert_lens.shift_remove(&ok);
        }
        if self.marker.eq_ignore_ascii_case(&clean_id) {
            self.marker = clean_id.clone();
        }
        self.markers.insert(clean_id.clone(), [t2r, t3f]);
        let clean_lbl = label.trim().to_string();
        if clean_lbl.is_empty() {
            self.marker_labels.shift_remove(&clean_id);
        } else {
            self.marker_labels.insert(clean_id.clone(), clean_lbl);
        }
        self.marker_insert_lens.insert(clean_id.clone(), ins);
        Ok(clean_id)
    }

    /// Remove a user-registered custom marker sequence (built-in `HTK`/`G418` cannot be deleted).
    pub fn remove_custom_marker(&mut self, id: &str) -> Result<()> {
        let key = id.trim();
        if is_builtin_marker(key) {
            bail!("内置标记盒 {} 不可删除", key);
        }
        let actual_key = if self.markers.contains_key(key) {
            key.to_string()
        } else if let Some(found) = self
            .markers
            .keys()
            .find(|k| k.eq_ignore_ascii_case(key))
            .cloned()
        {
            found
        } else {
            bail!("未找到自定义标记盒：{}", key);
        };
        if is_builtin_marker(&actual_key) {
            bail!("内置标记盒 {} 不可删除", actual_key);
        }
        self.markers.shift_remove(&actual_key);
        self.marker_labels.shift_remove(&actual_key);
        self.marker_insert_lens.shift_remove(&actual_key);
        if self.marker.eq_ignore_ascii_case(&actual_key) {
            self.marker = "HTK".to_string();
        }
        Ok(())
    }

    /// Persist current marker map, labels, and insert lengths into the per-user config.json.
    pub fn save_markers_to_user_config(&self) -> Result<PathBuf> {
        let Some(path) = user_config_path() else {
            bail!("无法定位用户配置目录");
        };
        if let Some(parent) = path.parent() {
            fs::create_dir_all(parent)?;
        }
        let mut root_map = if path.exists() {
            let raw = fs::read_to_string(&path).unwrap_or_default();
            let content = raw.strip_prefix('\u{feff}').unwrap_or(&raw);
            serde_json::from_str::<Value>(content)
                .ok()
                .and_then(|v| v.as_object().cloned())
                .unwrap_or_default()
        } else {
            serde_json::Map::new()
        };
        root_map.insert("markers".to_string(), serde_json::to_value(&self.markers)?);
        root_map.insert(
            "marker_labels".to_string(),
            serde_json::to_value(&self.marker_labels)?,
        );
        root_map.insert(
            "marker_insert_lens".to_string(),
            serde_json::to_value(&self.marker_insert_lens)?,
        );
        root_map.insert("marker".to_string(), Value::String(self.marker.clone()));
        let json = serde_json::to_string_pretty(&Value::Object(root_map))?;
        fs::write(&path, json)?;
        Ok(path)
    }

    pub fn marker_tails(&self, marker: &str) -> Result<(String, String)> {
        let Some(pair) = self.markers.get(marker) else {
            let opts: Vec<&str> = self.markers.keys().map(|s| s.as_str()).collect();
            let opts_s = if opts.is_empty() {
                "无".to_string()
            } else {
                opts.join(" / ")
            };
            bail!("未知的筛选标记盒：'{}'（可选：{}）", marker, opts_s);
        };
        Ok((pair[0].to_ascii_uppercase(), pair[1].to_ascii_uppercase()))
    }

    pub fn marker_list_json(&self) -> Vec<MarkerInfo> {
        self.markers
            .iter()
            .map(|(k, v)| MarkerInfo {
                id: k.clone(),
                label: self.label_for_marker(k),
                tail_2r_len: v[0].len(),
                tail_3f_len: v[1].len(),
                tail_2r: v[0].to_ascii_uppercase(),
                tail_3f: v[1].to_ascii_uppercase(),
                insert_len: self.insert_len_for_marker(k),
                is_builtin: is_builtin_marker(k),
            })
            .collect()
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct MarkerInfo {
    pub id: String,
    pub label: String,
    pub tail_2r_len: usize,
    pub tail_3f_len: usize,
    pub tail_2r: String,
    pub tail_3f: String,
    pub insert_len: usize,
    pub is_builtin: bool,
}

fn user_config_path() -> Option<PathBuf> {
    Some(crate::model::preferences::Preferences::app_data_dir().join("config.json"))
}

fn parse_usize_pair(v: &Value) -> Option<[usize; 2]> {
    let arr = v.as_array()?;
    if arr.len() != 2 {
        return None;
    }
    Some([arr[0].as_u64()? as usize, arr[1].as_u64()? as usize])
}

fn parse_f64_pair(v: &Value) -> Option<[f64; 2]> {
    let arr = v.as_array()?;
    if arr.len() != 2 {
        return None;
    }
    Some([arr[0].as_f64()?, arr[1].as_f64()?])
}
