use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SearchFor {
    PcrPrimers,
    SequencingPrimers,
    HybridizationProbes,
}

impl SearchFor {
    pub fn label(&self) -> &'static str {
        match self {
            Self::PcrPrimers => "PCR Primers",
            Self::SequencingPrimers => "Sequencing Primers",
            Self::HybridizationProbes => "Hybridization Probes",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SearchType {
    SenseOnly,
    AntiSenseOnly,
    BothSingle,
    PrimerPairs,
    CompatibleWithSense,
    CompatibleWithAntiSense,
}

impl SearchType {
    pub fn label(&self) -> &'static str {
        match self {
            Self::SenseOnly => "Sense Primer",
            Self::AntiSenseOnly => "Anti-sense Primer",
            Self::BothSingle => "Both Primers",
            Self::PrimerPairs => "Primer Pairs",
            Self::CompatibleWithSense => "Compatible with Sense Primer",
            Self::CompatibleWithAntiSense => "Compatible with Anti-sense Primer",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SearchMode {
    Automatic,
    Manual,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Stringency {
    VeryHigh,
    High,
    Medium,
    Low,
}

impl Stringency {
    pub fn label(&self) -> &'static str {
        match self {
            Self::VeryHigh => "Very High",
            Self::High => "High",
            Self::Medium => "Medium",
            Self::Low => "Low",
        }
    }

    pub fn next_lower(self) -> Option<Self> {
        match self {
            Self::VeryHigh => Some(Self::High),
            Self::High => Some(Self::Medium),
            Self::Medium => Some(Self::Low),
            Self::Low => None,
        }
    }

    pub const ALL: [Stringency; 4] = [
        Stringency::VeryHigh,
        Stringency::High,
        Stringency::Medium,
        Stringency::Low,
    ];
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ManualSearchParams {
    pub use_tm: bool,
    pub tm_min: f64,
    pub tm_max: f64,

    pub use_gc: bool,
    pub gc_min: f64,
    pub gc_max: f64,

    pub use_degeneracy: bool,
    pub max_degenerate_pct: f64,
    pub max_degenerate_3prime_6: usize,
    pub reject_last2_3prime_degenerate: bool,

    pub use_3prime_stability: bool,
    /// Minimum allowed 3' pentamer ΔG (kcal/mol); values more negative than this are rejected.
    pub min_3prime_dg: f64,

    pub use_gc_clamp: bool,
    pub min_5prime_gc_clamp: usize,

    pub use_repeats_runs: bool,
    pub max_single_base_run: usize,
    pub reject_3_dinuc_repeats: bool,

    pub use_hairpin: bool,
    pub max_hairpin_dg: f64, // e.g., -4.0 (reject if dg < max_hairpin_dg)

    pub use_dimer: bool,
    pub max_dimer_dg: f64,
    pub max_cross_dimer_dg: f64,

    pub use_false_priming: bool,
    pub false_priming_3prime_bonds: usize,
    pub false_priming_total_bonds: usize,
    pub max_false_priming_dg: f64,

    pub max_tm_diff: f64,
}

impl Default for ManualSearchParams {
    fn default() -> Self {
        Self::preset(SearchFor::PcrPrimers, Stringency::VeryHigh, 59.5)
    }
}

impl ManualSearchParams {
    /// Generate stringency presets anchored around `t_ave` (average Tm across range).
    /// Balanced default PCR/sequencing/probe presets for each stringency tier.
    pub fn preset(search_for: SearchFor, stringency: Stringency, t_ave: f64) -> Self {
        let (tm_delta, gc_min, gc_max, tm_diff, hp, dm, cdm, run, fp3, fpt, max_fp_dg, min3p, deg_pct, deg6, clamp) =
            match (search_for, stringency) {
                (SearchFor::PcrPrimers, Stringency::VeryHigh) => {
                    (2.5, 45.0, 55.0, 3.0, -3.5, -5.0, -5.0, 4, 6, 9, -12.0, -8.5, 5.0, 1, 2)
                }
                (SearchFor::PcrPrimers, Stringency::High) => {
                    (4.0, 40.0, 60.0, 4.0, -4.5, -6.5, -6.5, 4, 7, 10, -14.0, -9.5, 10.0, 1, 1)
                }
                (SearchFor::PcrPrimers, Stringency::Medium) => {
                    (6.0, 35.0, 65.0, 5.0, -6.0, -8.5, -8.5, 5, 8, 12, -16.0, -11.0, 15.0, 2, 1)
                }
                (SearchFor::PcrPrimers, Stringency::Low) => {
                    (12.0, 30.0, 75.0, 8.0, -9.0, -12.0, -12.0, 6, 10, 14, -20.0, -14.0, 25.0, 3, 0)
                }
                (SearchFor::SequencingPrimers, Stringency::VeryHigh) => {
                    (3.0, 50.0, 60.0, 4.0, -4.0, -6.0, -6.0, 4, 6, 9, -12.0, -9.0, 5.0, 1, 2)
                }
                (SearchFor::SequencingPrimers, Stringency::High) => {
                    (4.5, 45.0, 65.0, 5.0, -5.0, -7.5, -7.5, 4, 7, 10, -14.0, -10.0, 10.0, 1, 1)
                }
                (SearchFor::SequencingPrimers, Stringency::Medium) => {
                    (7.0, 40.0, 70.0, 6.0, -6.5, -9.5, -9.5, 5, 8, 12, -16.0, -11.5, 15.0, 2, 1)
                }
                (SearchFor::SequencingPrimers, Stringency::Low) => {
                    (12.0, 35.0, 75.0, 8.0, -9.5, -12.5, -12.5, 6, 10, 14, -20.0, -14.0, 25.0, 3, 0)
                }
                (SearchFor::HybridizationProbes, Stringency::VeryHigh) => {
                    (3.0, 50.0, 65.0, 4.0, -4.5, -7.0, -7.0, 4, 6, 9, -12.0, -12.0, 5.0, 2, 1)
                }
                (SearchFor::HybridizationProbes, Stringency::High) => {
                    (5.0, 45.0, 70.0, 5.0, -6.0, -9.0, -9.0, 5, 7, 10, -14.0, -13.0, 10.0, 2, 1)
                }
                (SearchFor::HybridizationProbes, Stringency::Medium) => {
                    (8.0, 40.0, 75.0, 6.0, -8.0, -11.0, -11.0, 5, 8, 12, -16.0, -14.5, 15.0, 3, 0)
                }
                (SearchFor::HybridizationProbes, Stringency::Low) => {
                    (14.0, 30.0, 80.0, 10.0, -11.0, -14.0, -14.0, 6, 10, 14, -20.0, -16.0, 25.0, 4, 0)
                }
            };

        let center = if t_ave.is_finite() && t_ave > 10.0 {
            t_ave
        } else {
            59.5
        };
        let tm_shift = match search_for {
            SearchFor::PcrPrimers => 0.0,
            SearchFor::SequencingPrimers => 2.0,
            SearchFor::HybridizationProbes => 5.0,
        };

        Self {
            use_tm: true,
            tm_min: (center + tm_shift - tm_delta).max(20.0),
            tm_max: (center + tm_shift + tm_delta).min(95.0),
            use_gc: true,
            gc_min,
            gc_max,
            use_degeneracy: true,
            max_degenerate_pct: deg_pct,
            max_degenerate_3prime_6: deg6,
            reject_last2_3prime_degenerate: matches!(stringency, Stringency::VeryHigh | Stringency::High),
            use_3prime_stability: search_for != SearchFor::HybridizationProbes,
            min_3prime_dg: min3p,
            use_gc_clamp: search_for == SearchFor::PcrPrimers && clamp > 0,
            min_5prime_gc_clamp: clamp,
            use_repeats_runs: true,
            max_single_base_run: run,
            reject_3_dinuc_repeats: true,
            use_hairpin: true,
            max_hairpin_dg: hp,
            use_dimer: true,
            max_dimer_dg: dm,
            max_cross_dimer_dg: cdm,
            use_false_priming: true,
            false_priming_3prime_bonds: fp3,
            false_priming_total_bonds: fpt,
            max_false_priming_dg: max_fp_dg,
            max_tm_diff: tm_diff,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SearchCriteria {
    pub search_for: SearchFor,
    pub search_type: SearchType,
    pub search_mode: SearchMode,
    pub sense_from_seq_no: i32,
    pub sense_to_seq_no: i32,
    pub antisense_from_seq_no: i32,
    pub antisense_to_seq_no: i32,
    pub product_min: usize,
    pub product_max: usize,
    pub primer_len_min: usize,
    pub primer_len_max: usize,
    pub manual_params: ManualSearchParams,
    pub extra_false_priming_doc_ids: Vec<u64>,
}

impl Default for SearchCriteria {
    fn default() -> Self {
        Self {
            search_for: SearchFor::PcrPrimers,
            search_type: SearchType::PrimerPairs,
            search_mode: SearchMode::Automatic,
            sense_from_seq_no: 1,
            sense_to_seq_no: 500,
            antisense_from_seq_no: 1,
            antisense_to_seq_no: 500,
            product_min: 100,
            product_max: 500,
            primer_len_min: 18,
            primer_len_max: 24,
            manual_params: ManualSearchParams::default(),
            extra_false_priming_doc_ids: Vec::new(),
        }
    }
}
