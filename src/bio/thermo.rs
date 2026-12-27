use crate::model::iupac::{base_mask, expand_base, gc_percent};
use crate::model::preferences::Preferences;
use crate::model::primer::OpticalActivity;

/// Gas constant R in cal/(mol·K).
pub const R_CAL_MOL_K: f64 = 1.987;

/// Breslauer et al. (1986) nearest-neighbor enthalpy ΔH (cal/mol) and entropy ΔS (cal/mol·K).
/// Reference: Proc. Natl. Acad. Sci. USA, 83(11), 3746–3750.
#[inline]
pub fn breslauer_pair(b1: u8, b2: u8) -> Option<(f64, f64)> {
    let pair = (b1.to_ascii_uppercase(), b2.to_ascii_uppercase());
    let val = match pair {
        (b'A', b'A') | (b'T', b'T') => (-9100.0, -24.0),
        (b'A', b'C') | (b'G', b'T') => (-6500.0, -17.3),
        (b'A', b'G') | (b'C', b'T') => (-7800.0, -20.8),
        (b'A', b'T') => (-8600.0, -23.9),
        (b'C', b'A') | (b'T', b'G') => (-5800.0, -12.9),
        (b'C', b'C') | (b'G', b'G') => (-11000.0, -26.6),
        (b'C', b'G') => (-11900.0, -27.8),
        (b'G', b'A') | (b'T', b'C') => (-5600.0, -13.5),
        (b'G', b'C') => (-11100.0, -26.7),
        (b'T', b'A') => (-6000.0, -16.9),
        _ => return None,
    };
    Some(val)
}

/// Average ΔH and ΔS across IUPAC ambiguity codes for a single dinucleotide step.
pub fn dinuc_dh_ds(b1: u8, b2: u8) -> (f64, f64) {
    let e1 = expand_base(b1);
    let e2 = expand_base(b2);
    if e1.is_empty() || e2.is_empty() {
        return (0.0, 0.0);
    }
    let mut dh = 0.0;
    let mut ds = 0.0;
    let mut count = 0.0;
    for &x in e1 {
        for &y in e2 {
            if let Some((h, s)) = breslauer_pair(x, y) {
                dh += h;
                ds += s;
                count += 1.0;
            }
        }
    }
    if count > 0.0 {
        (dh / count, ds / count)
    } else {
        (0.0, 0.0)
    }
}

/// Total ΔH (cal/mol) and ΔS (cal/mol·K) for an oligo using Breslauer nearest-neighbor sums.
pub fn calc_dh_ds(seq: &str) -> (f64, f64) {
    let bytes = seq.as_bytes();
    if bytes.len() < 2 {
        return (0.0, 0.0);
    }
    let mut dh = 0.0;
    let mut ds = 0.0;
    for w in bytes.windows(2) {
        let (h, s) = dinuc_dh_ds(w[0], w[1]);
        dh += h;
        ds += s;
    }
    (dh, ds)
}

/// Salt correction term: 16.6 * log10([K+] / (1 + 0.7 * [K+])), where [K+] is in Molar.
pub fn salt_correction_c(prefs: &Preferences) -> f64 {
    let k_molar = (prefs.total_na_eq_mm() * 1e-3).max(1e-6);
    16.6 * (k_molar / (1.0 + 0.7 * k_molar)).log10()
}

/// Primer Tm (°C) using Breslauer (1986) nearest-neighbor + Freier/Rychlik formula:
/// Tm = ΔH / (ΔS - 10.8 + R * ln(C/4)) + 16.6 * log10([K+]/(1 + 0.7*[K+])) - 273.15
pub fn calc_primer_tm(seq: &str, prefs: &Preferences) -> f64 {
    if seq.len() < 2 {
        return 0.0;
    }
    let (dh, ds) = calc_dh_ds(seq);
    let c_molar = (prefs.nucleic_acid_conc_pm * 1e-12).max(1e-18);
    let denom = ds - 10.8 + R_CAL_MOL_K * (c_molar / 4.0).ln();
    if denom.abs() < 1e-9 {
        return 0.0;
    }
    (dh / denom) + salt_correction_c(prefs) - 273.15
}

/// PCR Product Tm (°C) using Wetmur (1991) formula:
/// Tm_product = 81.5 + 16.6 * log10([K+]/(1 + 0.7*[K+])) + 0.41 * (%G + %C) - 500/length
pub fn calc_product_tm(product_seq: &str, prefs: &Preferences) -> f64 {
    if product_seq.is_empty() {
        return 0.0;
    }
    let gc = gc_percent(product_seq);
    81.5 + salt_correction_c(prefs) + 0.41 * gc - (500.0 / product_seq.len() as f64)
}

/// Optimum Annealing Temperature Ta Opt (°C) using Rychlik (1990) formula:
/// Ta Opt = 0.3 * min(Tm_sense, Tm_antisense) + 0.7 * Tm_product - 25
pub fn calc_ta_opt(tm_sense: f64, tm_antisense: f64, tm_product: f64) -> f64 {
    0.3 * tm_sense.min(tm_antisense) + 0.7 * tm_product - 25.0
}

/// Free energy ΔG (kcal/mol) = (ΔH - T * ΔS) / 1000.
pub fn calc_dg(dh_cal: f64, ds_cal: f64, temp_c: f64) -> f64 {
    let t_k = temp_c + 273.15;
    (dh_cal - t_k * ds_cal) / 1000.0
}

/// Free energy ΔG (kcal/mol) of a duplex segment using Breslauer nearest-neighbor sums.
pub fn calc_duplex_dg(seq: &str, temp_c: f64) -> f64 {
    let (dh, ds) = calc_dh_ds(seq);
    calc_dg(dh, ds, temp_c)
}

/// Internal stability of every 5-mer window along `seq` in kcal/mol.
pub fn internal_stability_5mers(seq: &str, temp_c: f64) -> Vec<f64> {
    if seq.len() < 5 {
        return Vec::new();
    }
    let bytes = seq.as_bytes();
    let mut out = Vec::with_capacity(bytes.len() - 4);
    for w in bytes.windows(5) {
        let mut dh = 0.0;
        let mut ds = 0.0;
        for pair in w.windows(2) {
            let (h, s) = dinuc_dh_ds(pair[0], pair[1]);
            dh += h;
            ds += s;
        }
        out.push(calc_dg(dh, ds, temp_c));
    }
    out
}

/// 5' GC clamp count (number of G/C bases within the first 5 bases at 5' end).
pub fn gc_clamp_5prime(seq: &str) -> usize {
    let end = seq.len().min(5);
    seq.as_bytes()[..end]
        .iter()
        .filter(|&&b| {
            let m = base_mask(b);
            m != 0 && (m & !(crate::model::iupac::MASK_G | crate::model::iupac::MASK_C)) == 0
        })
        .count()
}

/// Optical activity: Molecular weight (g/mol), extinction coefficient ε260, nmol/OD, µg/OD.
pub fn calc_optical_activity(seq: &str) -> OpticalActivity {
    if seq.is_empty() {
        return OpticalActivity::default();
    }
    let mut mw_sum = 0.0;
    let mut eps_sum = 0.0;
    let mut count = 0usize;

    for b in seq.bytes() {
        let exp = expand_base(b);
        if exp.is_empty() {
            continue;
        }
        let mut b_mw = 0.0;
        let mut b_eps = 0.0;
        for &nuc in exp {
            let (mw, eps) = match nuc {
                b'A' => (313.21, 15400.0),
                b'C' => (289.18, 7400.0),
                b'G' => (329.21, 11500.0),
                b'T' => (304.20, 8700.0),
                _ => (0.0, 0.0),
            };
            b_mw += mw;
            b_eps += eps;
        }
        mw_sum += b_mw / exp.len() as f64;
        eps_sum += b_eps / exp.len() as f64;
        count += 1;
    }

    if count == 0 {
        return OpticalActivity::default();
    }
    let mw = (mw_sum - 61.96).max(0.0);
    let eps_260 = eps_sum.max(1.0);
    let nmol_per_od = 1_000_000.0 / eps_260;
    let ug_per_od = (nmol_per_od * mw) / 1000.0;
    OpticalActivity {
        mw,
        eps_260,
        nmol_per_od,
        ug_per_od,
    }
}

/// Wetmur DNA hybridization kinetics estimate: returns `(t_half_sec, t_90_sec)`.
/// `conc_nm` is molar probe concentration in nM.
pub fn calc_hybridization_time(length_bp: usize, conc_nm: f64) -> (f64, f64) {
    let l = length_bp.max(1) as f64;
    let c_m = (conc_nm * 1e-9).max(1e-18);
    // Wetmur nucleation rate approximation: k2 ~ 3.5e5 * L^0.5 / N, simplified for short oligos (N = L)
    // t_1/2 = ln(2) / (k2 * C), with k2 ≈ 3.5e5 / sqrt(L) M^-1 s^-1
    let k2 = 3.5e5 / l.sqrt();
    let t_half = 2.0_f64.ln() / (k2 * c_m);
    // 90% hybridization for second-order reaction: C/C0 = 0.1 -> t_90 = 9 * t_1/2
    let t_90 = 9.0 * t_half;
    (t_half, t_90)
}
