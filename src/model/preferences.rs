use serde::{Deserialize, Serialize};
use std::path::PathBuf;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum UiLang {
    English,
    Chinese,
}

impl Default for UiLang {
    fn default() -> Self {
        Self::Chinese
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RatingWeights {
    pub dimer: f64,
    pub hairpin: f64,
    pub false_priming: f64,
    pub tm_diff: f64,
    pub cross_dimer: f64,
}

impl Default for RatingWeights {
    fn default() -> Self {
        // Neutral default scoring weights for secondary structure and Tm penalties
        Self {
            dimer: 1.5,
            hairpin: 1.5,
            false_priming: 1.5,
            tm_diff: 1.5,
            cross_dimer: 1.5,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Preferences {
    pub default_primer_length: usize,
    pub max_pairs_searched: usize,
    pub nucleic_acid_conc_pm: f64,
    pub monovalent_ion_mm: f64,
    pub free_mg_mm: f64,
    pub free_energy_temp_c: f64,
    pub rating_weights: RatingWeights,
    pub data_dir: String,
    pub waves_dir: String,
    pub recent_files: Vec<String>,
    pub ui_language: UiLang,
    pub dark_mode: bool,
}

impl Default for Preferences {
    fn default() -> Self {
        Self {
            default_primer_length: 25,
            max_pairs_searched: 100,
            nucleic_acid_conc_pm: 250.0,
            monovalent_ion_mm: 50.0,
            free_mg_mm: 1.5,
            free_energy_temp_c: 25.0,
            rating_weights: RatingWeights::default(),
            data_dir: String::new(),
            waves_dir: String::new(),
            recent_files: Vec::new(),
            ui_language: UiLang::Chinese,
            dark_mode: false,
        }
    }
}

impl Preferences {
    /// Total [Na+] equivalent in mM:
    /// Monovalent ion conc (mM) + 4 * sqrt(Free [Mg2+] (mM) * 1000)
    /// At defaults (50.0 mM, 1.5 mM) -> 204.92 mM
    pub fn total_na_eq_mm(&self) -> f64 {
        let mono = self.monovalent_ion_mm.max(0.0);
        let mg = self.free_mg_mm.max(0.0);
        mono + 4.0 * (mg * 1000.0).sqrt()
    }

    pub fn add_recent_file(&mut self, path: &str) {
        self.recent_files.retain(|p| p != path);
        self.recent_files.insert(0, path.to_string());
        self.recent_files.truncate(4);
    }

    pub fn app_data_dir() -> PathBuf {
        #[cfg(target_os = "macos")]
        {
            if let Ok(home) = std::env::var("HOME") {
                if !home.is_empty() {
                    return PathBuf::from(home)
                        .join("Library")
                        .join("Application Support")
                        .join("primerMAN");
                }
            }
        }
        #[cfg(windows)]
        {
            if let Ok(appdata) = std::env::var("APPDATA") {
                if !appdata.is_empty() {
                    return PathBuf::from(appdata).join("primerMAN");
                }
            }
        }
        #[cfg(not(any(windows, target_os = "macos")))]
        {
            if let Ok(xdg) = std::env::var("XDG_CONFIG_HOME") {
                if !xdg.is_empty() {
                    return PathBuf::from(xdg).join("primerMAN");
                }
            }
            if let Ok(home) = std::env::var("HOME") {
                if !home.is_empty() {
                    return PathBuf::from(home).join(".config").join("primerMAN");
                }
            }
        }
        if let Ok(exe) = std::env::current_exe() {
            if let Some(dir) = exe.parent() {
                return dir.to_path_buf();
            }
        }
        PathBuf::from(".")
    }

    pub fn config_path() -> PathBuf {
        Self::app_data_dir().join("primerman_prefs.json")
    }

    pub fn legacy_config_path() -> Option<PathBuf> {
        std::env::current_exe()
            .ok()
            .and_then(|exe| exe.parent().map(|d| d.join("primerman_prefs.json")))
    }

    pub fn load() -> Self {
        let path = Self::config_path();
        if let Ok(text) = std::fs::read_to_string(&path) {
            if let Ok(prefs) = serde_json::from_str::<Preferences>(&text) {
                return prefs;
            }
        }
        if let Some(legacy) = Self::legacy_config_path() {
            if legacy != path {
                if let Ok(text) = std::fs::read_to_string(&legacy) {
                    if let Ok(prefs) = serde_json::from_str::<Preferences>(&text) {
                        return prefs;
                    }
                }
            }
        }
        Self::default()
    }

    pub fn save(&self) -> Result<(), String> {
        let path = Self::config_path();
        if let Some(parent) = path.parent() {
            let _ = std::fs::create_dir_all(parent);
        }
        let json = serde_json::to_string_pretty(self).map_err(|e| e.to_string())?;
        std::fs::write(&path, json).map_err(|e| format!("Failed to save preferences: {}", e))
    }
}
