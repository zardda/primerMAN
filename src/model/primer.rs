use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum PrimerStrand {
    Sense,
    AntiSense,
}

impl PrimerStrand {
    pub fn label(&self) -> &'static str {
        match self {
            Self::Sense => "Sense",
            Self::AntiSense => "Anti-sense",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SecondaryStructureKind {
    Hairpin,
    SelfDimer,
    CrossDimer,
    FalsePriming,
}

impl SecondaryStructureKind {
    pub fn label(&self) -> &'static str {
        match self {
            Self::Hairpin => "Hairpin",
            Self::SelfDimer => "Dimer",
            Self::CrossDimer => "Cross Dimer",
            Self::FalsePriming => "False Priming",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SecondaryStructure {
    pub kind: SecondaryStructureKind,
    pub dg: f64,
    pub is_3prime: bool,
    pub bonds_3prime: usize,
    pub total_bonds: usize,
    #[serde(default)]
    pub longest_run: usize,
    pub position: Option<i32>,
    pub source_name: Option<String>,
    pub diagram_lines: Vec<String>,
}

#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
pub struct OpticalActivity {
    pub mw: f64,
    pub eps_260: f64,
    pub nmol_per_od: f64,
    pub ug_per_od: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerAnalysis {
    pub sequence: String, // Always 5' -> 3'
    pub strand: PrimerStrand,
    pub pos_0based: usize, // 5' position on Sense strand for Sense; 5' position (rightmost index) for Anti-sense
    pub seq_no: i32,
    pub length: usize,
    pub tm: f64,
    pub gc_percent: f64,
    pub degeneracy: u64,
    pub stability_3prime: f64,
    pub stability_5prime: f64,
    pub gc_clamp_5prime: usize,
    pub optical: OpticalActivity,
    pub hairpins: Vec<SecondaryStructure>,
    pub dimers: Vec<SecondaryStructure>,
    pub false_primings: Vec<SecondaryStructure>,
    pub rating: f64,
}

impl PrimerAnalysis {
    pub fn worst_hairpin_dg(&self) -> f64 {
        self.hairpins.first().map(|h| h.dg).unwrap_or(0.0)
    }

    pub fn worst_dimer_dg(&self) -> f64 {
        self.dimers.first().map(|d| d.dg).unwrap_or(0.0)
    }

    pub fn worst_false_priming_dg(&self) -> f64 {
        self.false_primings.first().map(|f| f.dg).unwrap_or(0.0)
    }

    /// Inclusive 0-based range `[start, end]` occupied by this primer on the sense template.
    pub fn template_span(&self) -> (usize, usize) {
        if self.length == 0 {
            return (self.pos_0based, self.pos_0based);
        }
        match self.strand {
            PrimerStrand::Sense => (self.pos_0based, self.pos_0based + self.length - 1),
            PrimerStrand::AntiSense => (
                self.pos_0based.saturating_sub(self.length - 1),
                self.pos_0based,
            ),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerPairAnalysis {
    pub sense: PrimerAnalysis,
    pub antisense: PrimerAnalysis,
    pub product_length: usize,
    pub product_tm: f64,
    pub ta_opt: f64,
    pub cross_dimers: Vec<SecondaryStructure>,
    pub pair_rating: f64,
    pub marked: bool,
}

impl PrimerPairAnalysis {
    pub fn worst_cross_dimer_dg(&self) -> f64 {
        self.cross_dimers.first().map(|c| c.dg).unwrap_or(0.0)
    }
}
