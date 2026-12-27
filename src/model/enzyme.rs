use crate::model::iupac::reverse_complement;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum OverhangType {
    FivePrime,
    ThreePrime,
    Blunt,
    Unknown,
}

impl OverhangType {
    pub fn label(&self) -> &'static str {
        match self {
            Self::FivePrime => "5'",
            Self::ThreePrime => "3'",
            Self::Blunt => "Blunt",
            Self::Unknown => "Unknown",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct RawEnzymeJson {
    name: String,
    site_raw: String,
    #[serde(default)]
    heat_inactivated: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RestrictionEnzyme {
    pub name: String,
    pub site_raw: String,
    pub recognition_seq: String,
    pub cut_top: usize,
    pub cut_bottom: usize,
    pub site_len: usize,
    pub overhang_type: OverhangType,
    pub overhang_seq: String,
    pub heat_inactivated: bool,
    pub selected: bool,
}

impl RestrictionEnzyme {
    pub fn from_raw(name: String, site_raw: String, heat_inactivated: bool, selected: bool) -> Self {
        let cleaned = site_raw
            .replace('\r', "")
            .replace('\n', "")
            .trim()
            .to_ascii_uppercase();
        let (recognition_seq, cut_top) = if let Some(caret) = cleaned.find('^') {
            (cleaned.replace('^', ""), caret)
        } else {
            (cleaned.clone(), cleaned.len() / 2)
        };
        let site_len = recognition_seq.len();
        // Assume palindromic bottom cut symmetry when no explicit (n/m) is encoded
        let cut_bottom = site_len.saturating_sub(cut_top);
        let (overhang_type, overhang_seq) = if cut_top == cut_bottom {
            (OverhangType::Blunt, String::new())
        } else if cut_top < cut_bottom {
            let end = cut_bottom.min(site_len);
            let start = cut_top.min(end);
            (OverhangType::FivePrime, recognition_seq[start..end].to_string())
        } else {
            let end = cut_top.min(site_len);
            let start = cut_bottom.min(end);
            (OverhangType::ThreePrime, recognition_seq[start..end].to_string())
        };
        Self {
            name: name.trim().to_string(),
            site_raw: cleaned,
            recognition_seq,
            cut_top,
            cut_bottom,
            site_len,
            overhang_type,
            overhang_seq,
            heat_inactivated,
            selected,
        }
    }

    pub fn is_palindromic(&self) -> bool {
        self.recognition_seq == reverse_complement(&self.recognition_seq)
    }

    pub fn update_from_site_raw(&mut self, new_site: &str) {
        let updated = Self::from_raw(
            self.name.clone(),
            new_site.to_string(),
            self.heat_inactivated,
            self.selected,
        );
        *self = updated;
    }
}

#[derive(Debug, Clone)]
pub struct EnzymeFilter {
    /// Allowed recognition site lengths (index = len, 4..=13).
    pub lengths: [bool; 14],
    pub allow_blunt: bool,
    pub allow_5prime: bool,
    pub allow_3prime: bool,
    pub overhang_seq_pattern: String,
    pub heat_inactivated_only: bool,
}

impl Default for EnzymeFilter {
    fn default() -> Self {
        Self {
            lengths: [true; 14],
            allow_blunt: true,
            allow_5prime: true,
            allow_3prime: true,
            overhang_seq_pattern: String::new(),
            heat_inactivated_only: false,
        }
    }
}

impl EnzymeFilter {
    pub fn matches(&self, enz: &RestrictionEnzyme) -> bool {
        if enz.site_len >= 4 && enz.site_len <= 13 && !self.lengths[enz.site_len] {
            return false;
        }
        match enz.overhang_type {
            OverhangType::Blunt if !self.allow_blunt => return false,
            OverhangType::FivePrime if !self.allow_5prime => return false,
            OverhangType::ThreePrime if !self.allow_3prime => return false,
            _ => {}
        }
        if self.heat_inactivated_only && !enz.heat_inactivated {
            return false;
        }
        let pat = self.overhang_seq_pattern.trim().to_ascii_uppercase();
        if !pat.is_empty() {
            if enz.overhang_seq.len() != pat.len() {
                return false;
            }
            for (sb, pb) in enz.overhang_seq.bytes().zip(pat.bytes()) {
                if !crate::model::iupac::pattern_matches(sb, pb) {
                    return false;
                }
            }
        }
        true
    }
}

const DEFAULT_COMMON_ENZYMES: &[&str] = &[
    "EcoRI", "BamHI", "HindIII", "XhoI", "XbaI", "SpeI", "PstI", "SalI", "SmaI", "KpnI", "SacI",
    "NotI", "EcoRV", "NcoI", "NdeI", "BglII", "ClaI", "ApaI", "AvrII", "MluI", "NheI", "SphI",
    "ScaI", "AatII", "AgeI", "PvuII", "StuI", "HincII", "HinfI", "TaqI", "AluI", "HaeIII",
];

pub fn load_embedded_enzymes() -> Vec<RestrictionEnzyme> {
    const RAW: &str = include_str!("../../assets/enzymes.json");
    let raw: Vec<RawEnzymeJson> =
        serde_json::from_str(RAW).expect("embedded enzymes.json must be valid");
    raw.into_iter()
        .map(|r| {
            let sel = DEFAULT_COMMON_ENZYMES
                .iter()
                .any(|&d| d.eq_ignore_ascii_case(&r.name));
            RestrictionEnzyme::from_raw(r.name, r.site_raw, r.heat_inactivated, sel)
        })
        .collect()
}
