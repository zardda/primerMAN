use crate::model::primer::PrimerStrand;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DatabasePrimer {
    pub name: String,
    pub strand: PrimerStrand,
    pub seq_no: i32,
    pub sequence: String,
    pub notes: String,
    pub purification: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerDatabaseSet {
    pub name: String,
    pub primers: Vec<DatabasePrimer>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerDatabaseStore {
    pub sets: Vec<PrimerDatabaseSet>,
    pub active_idx: usize,
}

impl Default for PrimerDatabaseStore {
    fn default() -> Self {
        Self {
            sets: vec![PrimerDatabaseSet {
                name: "Database1".to_string(),
                primers: Vec::new(),
            }],
            active_idx: 0,
        }
    }
}

impl PrimerDatabaseStore {
    pub fn store_path() -> PathBuf {
        crate::model::preferences::Preferences::app_data_dir().join("primer_database.json")
    }

    pub fn legacy_store_path() -> Option<PathBuf> {
        std::env::current_exe()
            .ok()
            .and_then(|exe| exe.parent().map(|d| d.join("primer_database.json")))
    }

    pub fn load() -> Self {
        let p = Self::store_path();
        if let Ok(s) = std::fs::read_to_string(&p) {
            if let Ok(store) = serde_json::from_str::<Self>(&s) {
                if !store.sets.is_empty() {
                    return store;
                }
            }
        }
        if let Some(legacy) = Self::legacy_store_path() {
            if legacy != p {
                if let Ok(s) = std::fs::read_to_string(&legacy) {
                    if let Ok(store) = serde_json::from_str::<Self>(&s) {
                        if !store.sets.is_empty() {
                            return store;
                        }
                    }
                }
            }
        }
        Self::default()
    }

    pub fn save(&self) -> Result<(), String> {
        let p = Self::store_path();
        if let Some(parent) = p.parent() {
            let _ = std::fs::create_dir_all(parent);
        }
        let json = serde_json::to_string_pretty(self).map_err(|e| e.to_string())?;
        std::fs::write(&p, json).map_err(|e| format!("Failed to save primer database: {}", e))
    }

    pub fn active_set(&self) -> &PrimerDatabaseSet {
        let idx = self.active_idx.min(self.sets.len().saturating_sub(1));
        &self.sets[idx]
    }

    pub fn active_set_mut(&mut self) -> &mut PrimerDatabaseSet {
        let idx = self.active_idx.min(self.sets.len().saturating_sub(1));
        &mut self.sets[idx]
    }

    pub fn add_set(&mut self, name: String) -> Result<(), String> {
        let trimmed = name.trim();
        if trimmed.is_empty() {
            return Err("Database name cannot be empty.".to_string());
        }
        if self.sets.iter().any(|s| s.name.eq_ignore_ascii_case(trimmed)) {
            return Err(format!("Database '{}' already exists.", trimmed));
        }
        self.sets.push(PrimerDatabaseSet {
            name: trimmed.to_string(),
            primers: Vec::new(),
        });
        self.active_idx = self.sets.len() - 1;
        Ok(())
    }

    pub fn delete_active_set(&mut self) -> Result<(), String> {
        if self.sets.len() <= 1 {
            return Err("The last database cannot be deleted.".to_string());
        }
        self.sets.remove(self.active_idx);
        if self.active_idx >= self.sets.len() {
            self.active_idx = self.sets.len() - 1;
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OrderOligoRow {
    pub name: String,
    pub sequence: String,
    pub purification: String,
    pub scale: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SynthesisOrderForm {
    pub title: String,
    pub ship_to_address: String,
    pub ship_phone: String,
    pub ship_fax: String,
    pub ship_email: String,
    pub bill_to_address: String,
    pub bill_phone: String,
    pub bill_fax: String,
    pub bill_email: String,
    pub account_no: String,
    pub remarks: String,
    pub oligos: Vec<OrderOligoRow>,
}

impl Default for SynthesisOrderForm {
    fn default() -> Self {
        Self {
            title: "Synthesis Request Form".to_string(),
            ship_to_address: "Researcher Name\nLab / Department\nStreet Address\nCity, State ZIP".to_string(),
            ship_phone: "000-000-0000".to_string(),
            ship_fax: "000-000-0000".to_string(),
            ship_email: String::new(),
            bill_to_address: "Billing Contact\nFinance Department\nStreet Address\nCity, State ZIP".to_string(),
            bill_phone: "000-000-0000".to_string(),
            bill_fax: "000-000-0000".to_string(),
            bill_email: "orders@example.com".to_string(),
            account_no: "ACCOUNT-0001".to_string(),
            remarks: "All oligos should be HPLC purified.".to_string(),
            oligos: Vec::new(),
        }
    }
}
