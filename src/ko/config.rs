use anyhow::{bail, Result};
use indexmap::IndexMap;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::fs;
use std::path::Path;

pub const VERSION: &str = "3.0";
pub const WHEATSCAB_URL: &str = "http://www.wheatscab.com";
pub const NEIGHBOR_WARN: &str =
    "后续做转化子验证时建议补测邻基因 RT-qPCR 并做目标基因回补实验，以防出现邻基因效应。";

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
                let mut new_markers = IndexMap::new();
                for (k, v) in m_obj {
                    if let Some(arr) = v.as_array() {
                        if arr.len() == 2 {
                            if let (Some(a), Some(b)) = (arr[0].as_str(), arr[1].as_str()) {
                                new_markers.insert(k.clone(), [a.to_string(), b.to_string()]);
                            }
                        }
                    }
                }
                if !new_markers.is_empty() {
                    self.markers = new_markers;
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
                label: marker_label(k).to_string(),
                tail_2r_len: v[0].len(),
                tail_3f_len: v[1].len(),
                tail_2r: v[0].to_ascii_uppercase(),
                tail_3f: v[1].to_ascii_uppercase(),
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
}

fn user_config_path() -> Option<std::path::PathBuf> {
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
