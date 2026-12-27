use crate::bio::restriction::analyze_restriction_sites;
use crate::bio::search::max_homopolymer_run;
use crate::bio::thermo::{calc_dh_ds, calc_optical_activity, dinuc_dh_ds, calc_dg, R_CAL_MOL_K};
use crate::model::oligo::{
    DnaCompHit, PcrCandidate, PcrPair, PcrSortBy, PcrStep1Params,
    PcrStep2Params, RestrictionSiteFilter, OligoTmParams, OligoTmResult,
    HybridizationType, MfeFoldResult, MisprimingHit, MisprimingParams, OligoDatabase,
    OligoDbSearchHit, TwoPrimerCompResult,
};
use crate::model::enzyme::RestrictionEnzyme;
use crate::model::iupac::{bases_complement_match, complement_base, pattern_matches, reverse_complement, sanitize_dna};

/// 1. Three-Method Melting Temperature Calculator
/// - Thermodynamic Tm (Breslauer 1986 nearest-neighbor)
/// - Hybridization Tm (DNA:DNA, DNA:RNA, RNA:RNA with Formamide & Mismatch)
/// - GC+AT Tm (Wallace rule: 2*(A+T) + 4*(G+C))
pub fn calc_oligo_tm(raw_seq: &str, params: &OligoTmParams) -> OligoTmResult {
    let seq = raw_seq
        .chars()
        .filter(|c| !c.is_whitespace() && *c != '-')
        .map(|c| c.to_ascii_uppercase())
        .collect::<String>();

    let mut count_a = 0usize;
    let mut count_c = 0usize;
    let mut count_g = 0usize;
    let mut count_t = 0usize;
    let mut count_other = 0usize;

    for b in seq.bytes() {
        match b {
            b'A' => count_a += 1,
            b'C' => count_c += 1,
            b'G' => count_g += 1,
            b'T' | b'U' => count_t += 1,
            _ => count_other += 1,
        }
    }

    let length = seq.len();
    let len_f = length.max(1) as f64;
    let gc_pct = if length == 0 {
        0.0
    } else {
        ((count_g + count_c) as f64 / len_f) * 100.0
    };
    let clean_dna = sanitize_dna(&seq);
    let mw_kda = calc_optical_activity(&clean_dna).mw / 1000.0;

    let cd_molar = (params.dna_conc_nm * 1e-9).max(1e-18);
    let cs_molar = (params.salt_mm * 1e-3).max(1e-6);
    let log_na = cs_molar.log10();

    // Thermodynamic Tm: Breslauer et al. (1986) nearest-neighbor formula
    // Tm = ΔH / (ΔS - 10.8 + R * ln(Cd/4)) - 273.15 + 16.6 * log10([Na+])
    let thermo_tm = if clean_dna.len() >= 2 {
        let (dh, ds) = calc_dh_ds(&clean_dna);
        let denom = ds - 10.8 + R_CAL_MOL_K * (cd_molar / 4.0).ln();
        if denom.abs() < 1e-9 {
            0.0
        } else {
            (dh / denom) - 273.15 + 16.6 * log_na
        }
    } else {
        0.0
    };

    // Hybridization Tm (DNA:DNA, DNA:RNA, RNA:RNA)
    let mismatch_pct = (params.mismatch_count as f64 / len_f) * 100.0;
    let gc_frac = gc_pct / 100.0;
    let hyb_tm = if length == 0 {
        0.0
    } else {
        match params.hyb_type {
            HybridizationType::DnaDna => {
                81.5 + 16.6 * log_na + 0.41 * gc_pct - 0.63 * params.formamide_pct
                    - 500.0 / len_f
                    - 1.5 * mismatch_pct
            }
            HybridizationType::DnaRna => {
                79.8 + 18.5 * log_na + 58.4 * gc_frac + 11.8 * gc_frac * gc_frac
                    - 0.5 * params.formamide_pct
                    - 820.0 / len_f
                    - 1.5 * mismatch_pct
            }
            HybridizationType::RnaRna => {
                79.8 + 18.5 * log_na + 58.4 * gc_frac + 11.8 * gc_frac * gc_frac
                    - 0.35 * params.formamide_pct
                    - 820.0 / len_f
                    - 1.5 * mismatch_pct
            }
        }
    };

    let gc_at_tm = 2.0 * (count_a + count_t) as f64 + 4.0 * (count_g + count_c) as f64;

    let report_text = format!(
        "Oligo: 5'-{}-3'\nLength: {} bp; GC%: {:.1}%\nComposition: {} A; {} C; {} G; {} T/U; {} OTHER\nPercentage: {:.1}% A; {:.1}% C; {:.1}% G; {:.1}% T/U; {:.1}% OTHER\nMolecular Weight (kDa): ssDNA: {:.2}\nHybridization type: {}\nDNA conc.: {:.1} nM | Salt conc.: {:.1} mM | Formamide: {:.1}% | Mismatch: {} bp\nThermo Tm = {:.1} °C   %GC Tm = {:.1} °C   GC+AT Tm = {:.1} °C",
        seq,
        length,
        gc_pct,
        count_a, count_c, count_g, count_t, count_other,
        (count_a as f64 / len_f) * 100.0,
        (count_c as f64 / len_f) * 100.0,
        (count_g as f64 / len_f) * 100.0,
        (count_t as f64 / len_f) * 100.0,
        (count_other as f64 / len_f) * 100.0,
        mw_kda,
        params.hyb_type.label(),
        params.dna_conc_nm,
        params.salt_mm,
        params.formamide_pct,
        params.mismatch_count,
        thermo_tm,
        hyb_tm,
        gc_at_tm
    );

    OligoTmResult {
        length,
        count_a,
        count_c,
        count_g,
        count_t,
        count_other,
        gc_pct,
        mw_kda,
        thermo_tm,
        hyb_tm,
        gc_at_tm,
        report_text,
    }
}

// ---------------------------------------------------------------------------
// 2. Zuker-Stiegler MFE DNA Folding (SantaLucia 1998 + G-T wobble)
// ---------------------------------------------------------------------------

#[inline]
fn can_pair_dna_wobble(a: u8, b: u8) -> bool {
    matches!(
        (a, b),
        (b'A', b'T')
            | (b'T', b'A')
            | (b'C', b'G')
            | (b'G', b'C')
            | (b'G', b'T')
            | (b'T', b'G')
    )
}

/// SantaLucia (1998) unified DNA nearest-neighbor ΔG°₃₇ (kcal/mol) for stacking
/// base pair `(i, j)` closing over inner base pair `(i+1, j-1)`.
fn santalucia_stack_dg37(x1: u8, x2: u8, y1: u8, y2: u8) -> f64 {
    // 5'-x1 x2-3' paired with 3'-y1 y2-5' (x1 pairs y1, x2 pairs y2)
    let is_wc = |a: u8, b: u8| {
        matches!(
            (a, b),
            (b'A', b'T') | (b'T', b'A') | (b'C', b'G') | (b'G', b'C')
        )
    };
    if is_wc(x1, y1) && is_wc(x2, y2) {
        return match (x1, x2) {
            (b'A', b'A') | (b'T', b'T') => -1.00,
            (b'A', b'T') => -0.88,
            (b'T', b'A') => -0.58,
            (b'C', b'A') | (b'T', b'G') => -1.45,
            (b'G', b'T') | (b'A', b'C') => -1.44,
            (b'C', b'T') | (b'A', b'G') => -1.28,
            (b'G', b'A') | (b'T', b'C') => -1.30,
            (b'C', b'G') => -2.17,
            (b'G', b'C') => -2.24,
            (b'G', b'G') | (b'C', b'C') => -1.84,
            _ => -0.80,
        };
    }
    // Allawi & SantaLucia (1997) G-T wobble pairs (stabilizing to mild destabilizing)
    if (x1 == b'G' && y1 == b'T') || (x1 == b'T' && y1 == b'G')
        || (x2 == b'G' && y2 == b'T') || (x2 == b'T' && y2 == b'G')
    {
        return match (x1, x2, y1, y2) {
            (b'C', b'G', b'G', b'T') | (b'T', b'G', b'G', b'C') => -0.59,
            (b'G', b'C', b'T', b'G') | (b'G', b'T', b'C', b'G') => -0.47,
            (b'G', b'A', b'T', b'T') | (b'T', b'T', b'G', b'A') => -0.13,
            (b'A', b'G', b'T', b'T') | (b'T', b'T', b'A', b'G') => 0.25,
            (b'G', b'G', b'T', b'C') | (b'C', b'T', b'G', b'G') => -0.25,
            _ => 0.35,
        };
    }
    0.80
}

fn dna_hairpin_loop_dg37(loop_len: usize) -> f64 {
    match loop_len {
        0..=2 => 99.0,
        3 => 5.4,
        4 => 5.6,
        5 => 5.7,
        6 => 5.4,
        7 => 5.9,
        8 => 5.6,
        9 => 6.4,
        10 => 6.5,
        l => 6.5 + 1.079 * ((l as f64) / 10.0).ln(),
    }
}

fn dna_bulge_dg37(size: usize) -> f64 {
    match size {
        0 => 0.0,
        1 => 3.8,
        2 => 2.8,
        3 => 3.2,
        4 => 3.6,
        5 => 4.0,
        l => 4.0 + 1.079 * ((l as f64) / 5.0).ln(),
    }
}

fn dna_internal_loop_dg37(s1: usize, s2: usize) -> f64 {
    let total = s1 + s2;
    let asym = (s1 as isize - s2 as isize).unsigned_abs() as f64;
    let base = match total {
        0..=1 => 0.0,
        2 => 1.8,
        3 => 2.4,
        4 => 2.8,
        5 => 3.2,
        6 => 3.6,
        l => 3.6 + 1.079 * ((l as f64) / 6.0).ln(),
    };
    base + (0.3 * asym).min(3.0)
}

#[derive(Clone, Copy)]
enum VChoice {
    None,
    Hairpin,
    Stack,
    Internal(usize, usize),
    Multi(usize),
}

#[derive(Clone, Copy)]
enum WChoice {
    None,
    Pair,
    SkipLeft,
    SkipRight,
    Split(usize),
}

/// Zuker-Stiegler DP Minimum Free Energy DNA folding.
/// Supports oligos up to 200 nt cleanly in milliseconds.
pub fn fold_dna_mfe_zuker(raw_seq: &str) -> MfeFoldResult {
    let seq = sanitize_dna(raw_seq).chars().take(200).collect::<String>();
    let n = seq.len();
    if n < 5 {
        return MfeFoldResult {
            seq,
            dot_bracket: ".".repeat(n),
            pairs: Vec::new(),
            min_dg_kcal: 0.0,
        };
    }

    let b = seq.as_bytes();
    let inf = 1e6_f64;
    let mut v = vec![vec![inf; n]; n];
    let mut w = vec![vec![inf; n]; n];
    let mut v_tb = vec![vec![VChoice::None; n]; n];
    let mut w_tb = vec![vec![WChoice::None; n]; n];
    // Initialize W to 0 for empty/short spans
    for i in 0..n {
        for j in i..n.min(i + 4) {
            w[i][j] = 0.0;
        }
    }

    let min_loop = 3usize;
    let max_int_loop = 12usize;

    for span in (min_loop + 1)..n {
        for i in 0..(n - span) {
            let j = i + span;

            // V[i][j]: optimal energy when (i, j) forms a base pair
            if can_pair_dna_wobble(b[i], b[j]) {
                let loop_len = j - i - 1;
                let mut best_v = dna_hairpin_loop_dg37(loop_len);
                let mut best_vc = VChoice::Hairpin;
                if b[i] == b'G' && b[j] == b'T' || b[i] == b'T' && b[j] == b'G' {
                    best_v += 0.5; // Terminal G-T mismatch penalty
                }

                // 1) Stacked helix pair (i+1, j-1)
                if j >= i + 2 && v[i + 1][j - 1] < inf * 0.5 {
                    let cand = v[i + 1][j - 1]
                        + santalucia_stack_dg37(b[i], b[i + 1], b[j], b[j - 1]);
                    if cand < best_v {
                        best_v = cand;
                        best_vc = VChoice::Stack;
                    }
                }

                // 2) Bulge / internal loops
                for p in (i + 1)..j.min(i + max_int_loop + 2) {
                    let s1 = p - i - 1;
                    let q_min = (p + min_loop + 1).max(j.saturating_sub(max_int_loop + 1));
                    for q in q_min..j {
                        let s2 = j - q - 1;
                        if s1 == 0 && s2 == 0 {
                            continue;
                        }
                        if s1 + s2 > max_int_loop || v[p][q] >= inf * 0.5 {
                            continue;
                        }
                        let loop_dg = if s1 == 0 || s2 == 0 {
                            dna_bulge_dg37(s1 + s2)
                        } else {
                            dna_internal_loop_dg37(s1, s2)
                        };
                        let cand = v[p][q] + loop_dg;
                        if cand < best_v {
                            best_v = cand;
                            best_vc = VChoice::Internal(p, q);
                        }
                    }
                }

                // 3) Multibranch bifurcation closing inside (i, j)
                if j - i >= 10 {
                    let ml_open = 3.4;
                    let ml_branch = 0.4;
                    for k in (i + 2)..(j - 2) {
                        let cand = w[i + 1][k] + w[k + 1][j - 1] + ml_open + ml_branch;
                        if cand < best_v {
                            best_v = cand;
                            best_vc = VChoice::Multi(k);
                        }
                    }
                }

                v[i][j] = best_v;
                v_tb[i][j] = best_vc;
            }

            // W[i][j]: optimal energy of subsequence i..=j
            let mut best_w = 0.0_f64;
            let mut best_wc = WChoice::None;

            if v[i][j] < best_w {
                best_w = v[i][j];
                best_wc = WChoice::Pair;
            }
            if w[i + 1][j] < best_w {
                best_w = w[i + 1][j];
                best_wc = WChoice::SkipLeft;
            }
            if w[i][j - 1] < best_w {
                best_w = w[i][j - 1];
                best_wc = WChoice::SkipRight;
            }
            for k in (i + 1)..j {
                let cand = w[i][k] + w[k + 1][j];
                if cand < best_w {
                    best_w = cand;
                    best_wc = WChoice::Split(k);
                }
            }

            w[i][j] = best_w;
            w_tb[i][j] = best_wc;
        }
    }

    // Traceback pairs
    let mut pairs = Vec::new();
    let mut dots = vec!['.'; n];
    enum Task {
        W(usize, usize),
        V(usize, usize),
    }
    let mut stack = vec![Task::W(0, n - 1)];
    while let Some(task) = stack.pop() {
        match task {
            Task::W(i, j) => {
                if i >= j {
                    continue;
                }
                match w_tb[i][j] {
                    WChoice::None => {}
                    WChoice::Pair => stack.push(Task::V(i, j)),
                    WChoice::SkipLeft => stack.push(Task::W(i + 1, j)),
                    WChoice::SkipRight => stack.push(Task::W(i, j - 1)),
                    WChoice::Split(k) => {
                        stack.push(Task::W(i, k));
                        stack.push(Task::W(k + 1, j));
                    }
                }
            }
            Task::V(i, j) => {
                if i >= j {
                    continue;
                }
                pairs.push((i, j));
                dots[i] = '(';
                dots[j] = ')';
                match v_tb[i][j] {
                    VChoice::None | VChoice::Hairpin => {}
                    VChoice::Stack => stack.push(Task::V(i + 1, j - 1)),
                    VChoice::Internal(p, q) => stack.push(Task::V(p, q)),
                    VChoice::Multi(k) => {
                        stack.push(Task::W(i + 1, k));
                        stack.push(Task::W(k + 1, j - 1));
                    }
                }
            }
        }
    }
    pairs.sort_by_key(|p| p.0);
    let min_dg = if w[0][n - 1] < 0.0 { w[0][n - 1] } else { 0.0 };

    MfeFoldResult {
        seq,
        dot_bracket: dots.into_iter().collect(),
        pairs,
        min_dg_kcal: min_dg,
    }
}

// ---------------------------------------------------------------------------
// 2b. 2D Planar Stem-Loop Layout & SVG Export
// ---------------------------------------------------------------------------

pub const FOLD_BASE_STEP: f32 = 24.0;
pub const FOLD_PAIR_DIST: f32 = 28.0;

#[derive(Debug, Clone)]
pub struct FoldLayout2D {
    pub coords: Vec<(f32, f32)>,
    pub min_x: f32,
    pub max_x: f32,
    pub min_y: f32,
    pub max_y: f32,
}

#[derive(Clone, Copy)]
enum LoopElem {
    Unpaired(usize),
    ChildStem(usize, usize),
}

fn solve_loop_radius(chords: &[f32]) -> f32 {
    if chords.len() <= 2 {
        return FOLD_PAIR_DIST * 0.7;
    }
    let max_chord = chords.iter().copied().fold(0.0_f32, f32::max);
    let mut lo = (max_chord * 0.5 + 0.25).max(10.0);
    let mut hi = chords.iter().sum::<f32>().max(lo + 20.0).min(4000.0);
    let target = 2.0 * std::f32::consts::PI;

    for _ in 0..28 {
        let mid = 0.5 * (lo + hi);
        let sum: f32 = chords
            .iter()
            .map(|&c| 2.0 * (c / (2.0 * mid)).clamp(-1.0, 1.0).asin())
            .sum();
        if sum > target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

fn normalize_vec(vx: f32, vy: f32) -> (f32, f32) {
    let len = (vx * vx + vy * vy).sqrt();
    if len > 1e-5 {
        (vx / len, vy / len)
    } else {
        (0.0, -1.0)
    }
}

fn place_stem_recursive(
    p_i: usize,
    p_j: usize,
    pos_i: (f32, f32),
    pos_j: (f32, f32),
    dir: (f32, f32),
    partner: &[Option<usize>],
    coords: &mut [(f32, f32)],
) {
    let (dx, dy) = normalize_vec(dir.0, dir.1);
    let mut s = 0usize;
    while p_i + s < p_j.saturating_sub(s) && partner[p_i + s] == Some(p_j - s) {
        let offset = s as f32 * FOLD_BASE_STEP;
        coords[p_i + s] = (pos_i.0 + dx * offset, pos_i.1 + dy * offset);
        coords[p_j - s] = (pos_j.0 + dx * offset, pos_j.1 + dy * offset);
        s += 1;
    }
    if s == 0 {
        return;
    }

    let end_i = p_i + s - 1;
    let end_j = p_j - s + 1;
    let e_i = coords[end_i];
    let e_j = coords[end_j];

    // Collect enclosed loop elements between end_i and end_j
    let mut elems = Vec::new();
    let mut k = end_i + 1;
    while k < end_j {
        if let Some(pk) = partner[k] {
            if pk > k && pk < end_j {
                elems.push(LoopElem::ChildStem(k, pk));
                k = pk + 1;
                continue;
            }
        }
        elems.push(LoopElem::Unpaired(k));
        k += 1;
    }

    if elems.is_empty() {
        return;
    }

    // Chords along polygon: e_i -> elem[0] -> ... -> elem[m-1] -> e_j -> e_i
    // Note: e_j -> e_i is the closing chord of length FOLD_PAIR_DIST.
    let mut chords: Vec<f32> = Vec::with_capacity(elems.len() * 2 + 2);
    chords.push(FOLD_PAIR_DIST); // e_j -> e_i
    for el in &elems {
        chords.push(FOLD_BASE_STEP); // step into element
        if matches!(el, LoopElem::ChildStem(_, _)) {
            chords.push(FOLD_PAIR_DIST); // opening pair of child stem
        }
    }
    chords.push(FOLD_BASE_STEP); // step from last element to e_j

    let r = solve_loop_radius(&chords);
    let mid_x = 0.5 * (e_i.0 + e_j.0);
    let mid_y = 0.5 * (e_i.1 + e_j.1);
    let half_pair = 0.5 * FOLD_PAIR_DIST;
    let center_dist = (r * r - half_pair * half_pair).max(0.0).sqrt();
    let cx = mid_x + dx * center_dist;
    let cy = mid_y + dy * center_dist;

    // Determine consistent angular walk direction from e_i away from e_j around center C
    let ang_i = (e_i.1 - cy).atan2(e_i.0 - cx);
    let ang_j = (e_j.1 - cy).atan2(e_j.0 - cx);
    let mut diff_ccw = ang_j - ang_i;
    while diff_ccw < 0.0 {
        diff_ccw += 2.0 * std::f32::consts::PI;
    }
    // The closing arc (e_j -> e_i) is the shorter chord; walk the OTHER way around the circle
    let sign = if diff_ccw > std::f32::consts::PI {
        1.0_f32
    } else {
        -1.0_f32
    };

    let chord_angle = |c: f32| -> f32 { 2.0 * (c / (2.0 * r)).clamp(-1.0, 1.0).asin() };
    let mut cur_ang = ang_i;
    let mut child_jobs: Vec<(usize, usize, (f32, f32), (f32, f32), (f32, f32))> = Vec::new();

    for el in elems {
        cur_ang += sign * chord_angle(FOLD_BASE_STEP);
        match el {
            LoopElem::Unpaired(idx) => {
                coords[idx] = (cx + r * cur_ang.cos(), cy + r * cur_ang.sin());
            }
            LoopElem::ChildStem(ci, cj) => {
                let ci_pos = (cx + r * cur_ang.cos(), cy + r * cur_ang.sin());
                cur_ang += sign * chord_angle(FOLD_PAIR_DIST);
                let cj_pos = (cx + r * cur_ang.cos(), cy + r * cur_ang.sin());
                coords[ci] = ci_pos;
                coords[cj] = cj_pos;
                let cmx = 0.5 * (ci_pos.0 + cj_pos.0);
                let cmy = 0.5 * (ci_pos.1 + cj_pos.1);
                let cdir = normalize_vec(cmx - cx, cmy - cy);
                child_jobs.push((ci, cj, ci_pos, cj_pos, cdir));
            }
        }
    }

    for (ci, cj, ci_pos, cj_pos, cdir) in child_jobs {
        place_stem_recursive(ci, cj, ci_pos, cj_pos, cdir, partner, coords);
    }
}

/// Compute 2D planar stem-loop coordinates with guaranteed non-overlapping top-level stems.
pub fn compute_planar_fold_layout(seq: &str, pairs: &[(usize, usize)]) -> FoldLayout2D {
    let n = seq.len();
    if n == 0 {
        return FoldLayout2D {
            coords: Vec::new(),
            min_x: 0.0,
            max_x: 1.0,
            min_y: 0.0,
            max_y: 1.0,
        };
    }

    let mut coords = vec![(0.0_f32, 0.0_f32); n];
    if pairs.is_empty() {
        for (i, c) in coords.iter_mut().enumerate() {
            *c = (i as f32 * FOLD_BASE_STEP, 0.0);
        }
        return finish_layout(coords);
    }

    let mut partner = vec![None; n];
    for &(i, j) in pairs {
        if i < n && j < n && i < j {
            partner[i] = Some(j);
            partner[j] = Some(i);
        }
    }

    // Extract top-level stems along the exterior loop
    let mut top_stems: Vec<(usize, usize)> = Vec::new();
    let mut idx = 0usize;
    while idx < n {
        if let Some(j) = partner[idx] {
            if j > idx {
                top_stems.push((idx, j));
                idx = j + 1;
                continue;
            }
        }
        idx += 1;
    }

    if top_stems.is_empty() {
        for (i, c) in coords.iter_mut().enumerate() {
            *c = (i as f32 * FOLD_BASE_STEP, 0.0);
        }
        return finish_layout(coords);
    }

    if top_stems.len() == 1 {
        let (i0, j0) = top_stems[0];
        let half = FOLD_PAIR_DIST * 0.5;
        place_stem_recursive(i0, j0, (-half, 0.0), (half, 0.0), (0.0, -1.0), &partner, &mut coords);
        // 5' tail extends horizontally left from i0
        for t in 0..i0 {
            let steps = (i0 - t) as f32;
            coords[t] = (coords[i0].0 - steps * FOLD_BASE_STEP, coords[i0].1);
        }
        // 3' tail extends horizontally right from j0
        for t in (j0 + 1)..n {
            let steps = (t - j0) as f32;
            coords[t] = (coords[j0].0 + steps * FOLD_BASE_STEP, coords[j0].1);
        }
    } else {
        // Place each top-level hairpin independently growing upward, then pack horizontally with clearance
        let mut cursor_x = 0.0_f32;
        let mut prev_end: Option<usize> = None;
        let half = FOLD_PAIR_DIST * 0.5;

        for (si, sj) in top_stems {
            let mut local_min_x = f32::INFINITY;
            let mut local_max_x = f32::NEG_INFINITY;
            place_stem_recursive(si, sj, (-half, 0.0), (half, 0.0), (0.0, -1.0), &partner, &mut coords);
            for &(x, _) in &coords[si..=sj] {
                local_min_x = local_min_x.min(x);
                local_max_x = local_max_x.max(x);
            }
            if let Some(pe) = prev_end {
                let linker_count = si.saturating_sub(pe + 1);
                let gap = (linker_count as f32 * FOLD_BASE_STEP).max(FOLD_BASE_STEP * 1.5);
                let shift_x = cursor_x + gap - local_min_x;
                for c in &mut coords[si..=sj] {
                    c.0 += shift_x;
                }
                let x_start = coords[pe].0;
                let x_end = coords[si].0;
                for t in (pe + 1)..si {
                    let frac = (t - pe) as f32 / (si - pe) as f32;
                    coords[t] = (x_start + frac * (x_end - x_start), 0.0);
                }
                cursor_x = local_max_x + shift_x;
            } else {
                // 5' tail before first stem
                for t in 0..si {
                    let steps = (si - t) as f32;
                    coords[t] = (coords[si].0 - steps * FOLD_BASE_STEP, 0.0);
                }
                cursor_x = local_max_x;
            }
            prev_end = Some(sj);
        }
        // 3' tail after last stem
        if let Some(last_j) = prev_end {
            for t in (last_j + 1)..n {
                let steps = (t - last_j) as f32;
                coords[t] = (coords[last_j].0 + steps * FOLD_BASE_STEP, 0.0);
            }
        }
    }

    finish_layout(coords)
}

fn finish_layout(coords: Vec<(f32, f32)>) -> FoldLayout2D {
    let mut min_x = f32::INFINITY;
    let mut max_x = f32::NEG_INFINITY;
    let mut min_y = f32::INFINITY;
    let mut max_y = f32::NEG_INFINITY;
    for &(x, y) in &coords {
        if x.is_finite() && y.is_finite() {
            min_x = min_x.min(x);
            max_x = max_x.max(x);
            min_y = min_y.min(y);
            max_y = max_y.max(y);
        }
    }
    if !min_x.is_finite() {
        min_x = 0.0;
        max_x = 1.0;
        min_y = 0.0;
        max_y = 1.0;
    }
    FoldLayout2D {
        coords,
        min_x,
        max_x,
        min_y,
        max_y,
    }
}

/// Export 2D stem-loop secondary structure diagram as a standalone vector SVG.
pub fn export_fold_svg(res: &MfeFoldResult, layout: &FoldLayout2D) -> String {
    let pad = 64.0_f32;
    let header_h = 46.0_f32;
    let w = ((layout.max_x - layout.min_x) + pad * 2.0).max(320.0);
    let h = ((layout.max_y - layout.min_y) + pad * 2.0 + header_h).max(240.0);
    let ox = pad - layout.min_x;
    let oy = pad + header_h - layout.min_y;
    let tx = |x: f32| x + ox;
    let ty = |y: f32| y + oy;

    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.0}\" height=\"{:.0}\" viewBox=\"0 0 {:.0} {:.0}\">\n<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n",
        w, h, w, h
    );
    svg.push_str(&format!(
        "<text x=\"16\" y=\"24\" font-family=\"Consolas, monospace\" font-size=\"13\" font-weight=\"bold\" fill=\"#1e293b\">Self-Complementarity (DNA) | Length: {} bp | dG = {:.2} kcal/mol | Pairs: {}</text>\n",
        res.seq.len(), res.min_dg_kcal, res.pairs.len()
    ));
    svg.push_str(&format!(
        "<text x=\"16\" y=\"42\" font-family=\"Consolas, monospace\" font-size=\"11\" fill=\"#475569\">5'-{}-3'  {}</text>\n",
        res.seq, res.dot_bracket
    ));

    let r_trim = 8.5_f32;
    // Backbone
    for i in 0..layout.coords.len().saturating_sub(1) {
        let (x1, y1) = (tx(layout.coords[i].0), ty(layout.coords[i].1));
        let (x2, y2) = (tx(layout.coords[i + 1].0), ty(layout.coords[i + 1].1));
        let (ux, uy) = normalize_vec(x2 - x1, y2 - y1);
        let dist = ((x2 - x1).powi(2) + (y2 - y1).powi(2)).sqrt();
        if dist > r_trim * 2.0 {
            svg.push_str(&format!(
                "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#64748b\" stroke-width=\"1.2\"/>\n",
                x1 + ux * r_trim, y1 + uy * r_trim, x2 - ux * r_trim, y2 - uy * r_trim
            ));
        }
    }

    // Hydrogen bonds (GC double bar, AT single bar, GT wobble dot)
    let bytes = res.seq.as_bytes();
    for &(i, j) in &res.pairs {
        let (x1, y1) = (tx(layout.coords[i].0), ty(layout.coords[i].1));
        let (x2, y2) = (tx(layout.coords[j].0), ty(layout.coords[j].1));
        let (ux, uy) = normalize_vec(x2 - x1, y2 - y1);
        let (px, py) = (-uy, ux);
        let sx = x1 + ux * (r_trim + 1.5);
        let sy = y1 + uy * (r_trim + 1.5);
        let ex = x2 - ux * (r_trim + 1.5);
        let ey = y2 - uy * (r_trim + 1.5);
        let (bi, bj) = (bytes[i], bytes[j]);
        if (bi == b'G' && bj == b'C') || (bi == b'C' && bj == b'G') {
            for off in [-2.0_f32, 2.0_f32] {
                svg.push_str(&format!(
                    "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#1d4ed8\" stroke-width=\"1.4\"/>\n",
                    sx + px * off, sy + py * off, ex + px * off, ey + py * off
                ));
            }
        } else if (bi == b'G' && bj == b'T') || (bi == b'T' && bj == b'G') {
            svg.push_str(&format!(
                "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"2.3\" fill=\"#d97706\"/>\n",
                0.5 * (x1 + x2), 0.5 * (y1 + y2)
            ));
        } else {
            svg.push_str(&format!(
                "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#dc2626\" stroke-width=\"1.5\"/>\n",
                sx, sy, ex, ey
            ));
        }
    }

    // Base glyphs + 5'/3' + ticks
    for (i, ch) in res.seq.chars().enumerate() {
        let (x, y) = (tx(layout.coords[i].0), ty(layout.coords[i].1));
        let col = match ch {
            'A' => "#15803d",
            'T' | 'U' => "#b91c1c",
            'G' => "#b45309",
            'C' => "#1d4ed8",
            _ => "#6d28d9",
        };
        svg.push_str(&format!(
            "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"8.5\" fill=\"#ffffff\"/>\n<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" dominant-baseline=\"central\" font-family=\"Consolas, monospace\" font-size=\"12\" font-weight=\"bold\" fill=\"{}\">{}</text>\n",
            x, y, x, y, col, ch
        ));
        if i == 0 {
            svg.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\" dominant-baseline=\"central\" font-family=\"Consolas, monospace\" font-size=\"11\" font-weight=\"bold\" fill=\"#0f172a\">5'</text>\n",
                x - 13.0, y
            ));
        } else if i + 1 == res.seq.len() {
            svg.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"start\" dominant-baseline=\"central\" font-family=\"Consolas, monospace\" font-size=\"11\" font-weight=\"bold\" fill=\"#0f172a\">3'</text>\n",
                x + 13.0, y
            ));
        } else if (i + 1) % 5 == 0 {
            svg.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"Consolas, monospace\" font-size=\"9\" fill=\"#64748b\">{}</text>\n",
                x, y + 15.0, i + 1
            ));
        }
    }

    svg.push_str("</svg>\n");
    svg
}

// ---------------------------------------------------------------------------
// 3. Complementarity with Template DNA
// ---------------------------------------------------------------------------

/// Find the two longest continuous complementary matches (>= `min_cont`, default 10 bp)
/// between `primer` (5'→3') and both strands of `template_dna`.
pub fn complementarity_with_dna(
    raw_primer: &str,
    template_dna: &str,
    min_cont: usize,
) -> Vec<DnaCompHit> {
    let primer = sanitize_dna(raw_primer);
    let tmpl = sanitize_dna(template_dna);
    let p_bytes = primer.as_bytes();
    let p_len = p_bytes.len();
    let t_len = tmpl.len();
    if p_len == 0 || t_len == 0 || p_len < min_cont {
        return Vec::new();
    }
    let t_rc = reverse_complement(&tmpl);
    let mut hits = Vec::new();

    // Scan both strands for primer binding:
    // - Sense binding matches template directly (binds to - strand).
    // - Anti-sense binding matches reverse-complement of template (binds to + strand).
    let strands: [(bool, &[u8]); 2] = [
        (false, tmpl.as_bytes()), // binds '-' strand
        (true, t_rc.as_bytes()),  // binds '+' strand
    ];

    for (strand_plus, s_bytes) in strands {
        let min_shift = -((p_len as isize) - min_cont as isize);
        let max_shift = (t_len as isize) - min_cont as isize;
        for shift in min_shift..=max_shift {
            let t_start = shift.max(0) as usize;
            let p_start = (-shift).max(0) as usize;
            let ov_len = (t_len - t_start).min(p_len - p_start);
            if ov_len < min_cont {
                continue;
            }
            let mut cur = 0usize;
            let mut best_len = 0usize;
            let mut best_k = 0usize;
            for k in 0..ov_len {
                if pattern_matches(s_bytes[t_start + k], p_bytes[p_start + k]) {
                    cur += 1;
                    if cur > best_len {
                        best_len = cur;
                        best_k = k + 1 - cur;
                    }
                } else {
                    cur = 0;
                }
            }
            if best_len >= min_cont {
                let s_idx = t_start + best_k;
                let pos_1based = if strand_plus {
                    t_len - (s_idx + best_len - 1)
                } else {
                    s_idx + 1
                };
                let p_match = &primer[p_start + best_k..p_start + best_k + best_len];
                let t_comp: String = s_bytes[s_idx..s_idx + best_len]
                    .iter()
                    .map(|&b| complement_base(b as char))
                    .collect();
                let strand_lbl = if strand_plus { "+" } else { "-" };
                hits.push(DnaCompHit {
                    match_len: best_len,
                    pos_1based,
                    strand_plus,
                    diagram_lines: vec![
                        format!("5'-{}-3' Primer", p_match),
                        format!("   {}", "|".repeat(best_len)),
                        format!("3'-{}-5' ({}) Strand {}", t_comp, pos_1based, strand_lbl),
                    ],
                });
            }
        }
    }

    hits.sort_by(|a, b| b.match_len.cmp(&a.match_len));
    // Deduplicate overlapping positions on same strand, returning top 2 hits
    let mut top = Vec::new();
    for h in hits {
        let overlaps = top.iter().any(|prev: &DnaCompHit| {
            prev.strand_plus == h.strand_plus
                && (prev.pos_1based as isize - h.pos_1based as isize).abs() < p_len as isize
        });
        if !overlaps {
            top.push(h);
            if top.len() >= 2 {
                break;
            }
        }
    }
    top
}

// ---------------------------------------------------------------------------
// 4. Two-Primer Complementarity
// ---------------------------------------------------------------------------

pub fn two_primer_complementarity(
    raw_p1: &str,
    raw_p2: &str,
    temp_c: f64,
) -> TwoPrimerCompResult {
    let p1 = sanitize_dna(raw_p1);
    let p2 = sanitize_dna(raw_p2);
    let a = p1.as_bytes();
    let b_rev: Vec<u8> = p2.bytes().rev().collect(); // 3' -> 5'
    let na = a.len();
    let nb = b_rev.len();

    if na == 0 || nb == 0 {
        return TwoPrimerCompResult {
            max_cont_len: 0,
            cont_dg: 0.0,
            cont_diagram: Vec::new(),
            max_discont_len: 0,
            discont_diagram: Vec::new(),
        };
    }

    let mut best_cont_len = 0usize;
    let mut best_cont_dg = 0.0f64;
    let mut best_cont_diag = Vec::new();

    let mut best_dis_len = 0usize;
    let mut best_dis_diag = Vec::new();

    let b_str = String::from_utf8_lossy(&b_rev).to_string();

    for shift in -((nb as isize) - 1)..=(na as isize - 1) {
        let a_start = shift.max(0) as usize;
        let b_start = (-shift).max(0) as usize;
        let ov_len = (na - a_start).min(nb - b_start);
        if ov_len == 0 {
            continue;
        }
        let pad_a = (-shift).max(0) as usize;
        let pad_b = shift.max(0) as usize;

        let mut total_m = 0usize;
        let mut cur = 0usize;
        let mut run_len = 0usize;
        let mut run_start = 0usize;
        let mut all_marks = vec![' '; ov_len];

        for k in 0..ov_len {
            if bases_complement_match(a[a_start + k], b_rev[b_start + k]) {
                total_m += 1;
                all_marks[k] = '|';
                cur += 1;
                if cur > run_len {
                    run_len = cur;
                    run_start = k + 1 - cur;
                }
            } else {
                cur = 0;
            }
        }

        if run_len > best_cont_len {
            best_cont_len = run_len;
            // Compute nearest-neighbor ΔG for this continuous run
            let mut dh = 0.0;
            let mut ds = 0.0;
            if run_len >= 2 {
                for k in run_start..run_start + run_len - 1 {
                    let (h, s) = dinuc_dh_ds(a[a_start + k], a[a_start + k + 1]);
                    dh += h;
                    ds += s;
                }
            }
            best_cont_dg = if run_len >= 2 {
                calc_dg(dh, ds, temp_c)
            } else {
                0.0
            };
            let mut cont_marks = vec![' '; ov_len];
            for c in &mut cont_marks[run_start..run_start + run_len] {
                *c = '|';
            }
            best_cont_diag = vec![
                format!("5'-{}{}-3'", " ".repeat(pad_a), p1),
                format!("   {}{}", " ".repeat(pad_a + a_start), cont_marks.into_iter().collect::<String>()),
                format!("3'-{}{}-5'", " ".repeat(pad_b), b_str),
            ];
        } else if run_len == best_cont_len && run_len >= 2 {
            let mut dh = 0.0;
            let mut ds = 0.0;
            for k in run_start..run_start + run_len - 1 {
                let (h, s) = dinuc_dh_ds(a[a_start + k], a[a_start + k + 1]);
                dh += h;
                ds += s;
            }
            let dg = calc_dg(dh, ds, temp_c);
            if dg < best_cont_dg {
                best_cont_dg = dg;
                let mut cont_marks = vec![' '; ov_len];
                for c in &mut cont_marks[run_start..run_start + run_len] {
                    *c = '|';
                }
                best_cont_diag = vec![
                    format!("5'-{}{}-3'", " ".repeat(pad_a), p1),
                    format!("   {}{}", " ".repeat(pad_a + a_start), cont_marks.into_iter().collect::<String>()),
                    format!("3'-{}{}-5'", " ".repeat(pad_b), b_str),
                ];
            }
        }

        if total_m > best_dis_len {
            best_dis_len = total_m;
            best_dis_diag = vec![
                format!("5'-{}{}-3'", " ".repeat(pad_a), p1),
                format!("   {}{}", " ".repeat(pad_a + a_start), all_marks.into_iter().collect::<String>()),
                format!("3'-{}{}-5'", " ".repeat(pad_b), b_str),
            ];
        }
    }

    TwoPrimerCompResult {
        max_cont_len: best_cont_len,
        cont_dg: best_cont_dg,
        cont_diagram: best_cont_diag,
        max_discont_len: best_dis_len,
        discont_diagram: best_dis_diag,
    }
}

// ---------------------------------------------------------------------------
// 5. Weighted Mispriming Analysis
// ---------------------------------------------------------------------------

#[inline]
fn mispriming_pair_score(primer_base: u8, strand_base: u8, p: &MisprimingParams) -> f32 {
    if pattern_matches(strand_base, primer_base) {
        p.score_match
    } else {
        // G-T wobble on the duplex (primer base vs complement of strand_base)
        let target_comp = complement_base(strand_base as char) as u8;
        if (primer_base == b'G' && target_comp == b'T')
            || (primer_base == b'T' && target_comp == b'G')
        {
            p.score_gt
        } else {
            p.score_mismatch
        }
    }
}

/// Build 3'-weighted position vector (3' terminal = max_3p_weight,
/// decaying linearly over `weight_3p_len` bases down to 1.0).
pub fn build_3p_weight_vector(primer_len: usize, params: &MisprimingParams) -> Vec<f32> {
    let mut w = vec![1.0_f32; primer_len];
    let wl = params.weight_3p_len.min(primer_len);
    for k in 0..wl {
        // k=0 is 3' terminal base -> max_3p_weight
        w[primer_len - 1 - k] = (params.max_3p_weight - k as f32).max(1.0);
    }
    w
}

/// Weighted semi-global DP Mispriming Analysis scanning one or both strands.
pub fn run_mispriming_analysis(
    raw_primer: &str,
    template_dna: &str,
    params: &MisprimingParams,
) -> Vec<MisprimingHit> {
    let primer = sanitize_dna(raw_primer);
    let tmpl = sanitize_dna(template_dna);
    let m = primer.len();
    let n = tmpl.len();
    if m < 4 || n < 4 {
        return Vec::new();
    }

    let p_bytes = primer.as_bytes();
    let weights = build_3p_weight_vector(m, params);
    let max_possible: f32 = weights.iter().map(|&w| w * params.score_match).sum();
    let cutoff = if params.auto_cutoff {
        0.72 * max_possible
    } else {
        params.cutoff_score
    };

    let t_rc = reverse_complement(&tmpl);
    let mut strands: Vec<(bool, &[u8])> = vec![(false, tmpl.as_bytes())];
    if params.scan_both_strands {
        strands.push((true, t_rc.as_bytes()));
    }

    let mut all_hits = Vec::new();

    for (strand_plus, s_bytes) in strands {
        // Semi-global DP: align full primer (rows 0..=m) to any substring of template (cols 0..=n)
        let cols = n + 1;
        let mut dp = vec![0.0_f32; (m + 1) * cols];
        let mut tb = vec![0u8; (m + 1) * cols]; // 0=diag, 1=up (gap in tmpl), 2=left (gap in primer)

        for i in 1..=m {
            dp[i * cols] = dp[(i - 1) * cols] + params.gap_open;
            tb[i * cols] = 1;
        }
        // Row 0 stays 0.0 -> free start position in template

        let mut local_peaks: Vec<(usize, f32)> = Vec::new();
        for i in 1..=m {
            let pb = p_bytes[i - 1];
            let wi = weights[i - 1];
            let row_off = i * cols;
            let prev_off = (i - 1) * cols;
            for j in 1..=n {
                let sub = mispriming_pair_score(pb, s_bytes[j - 1], params) * wi;
                let diag = dp[prev_off + (j - 1)] + sub;
                let up_pen = if tb[prev_off + j] == 1 {
                    params.gap_extend
                } else {
                    params.gap_open
                };
                let left_pen = if tb[row_off + (j - 1)] == 2 {
                    params.gap_extend
                } else {
                    params.gap_open
                };
                let up = dp[prev_off + j] + up_pen;
                let left = dp[row_off + (j - 1)] + left_pen;
                if diag >= up && diag >= left {
                    dp[row_off + j] = diag;
                    tb[row_off + j] = 0;
                } else if up >= left {
                    dp[row_off + j] = up;
                    tb[row_off + j] = 1;
                } else {
                    dp[row_off + j] = left;
                    tb[row_off + j] = 2;
                }
            }
        }

        let last_row = m * cols;
        for j in 1..=n {
            let sc = dp[last_row + j];
            if sc >= cutoff {
                local_peaks.push((j, sc));
            }
        }

        // Deduplicate neighboring columns keeping highest peak per window of `m`
        local_peaks.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        let mut kept: Vec<(usize, f32)> = Vec::new();
        for (j, sc) in local_peaks {
            if kept.iter().all(|&(kj, _)| (kj as isize - j as isize).abs() >= (m as isize).max(6)) {
                kept.push((j, sc));
                if kept.len() >= 30 {
                    break;
                }
            }
        }

        for (end_j, score) in kept {
            // Traceback full alignment
            let mut i = m;
            let mut j = end_j;
            let mut aln_p = Vec::new();
            let mut aln_b = Vec::new();
            let mut aln_t = Vec::new();
            while i > 0 {
                let dir = tb[i * cols + j];
                if j > 0 && dir == 0 {
                    let pb = p_bytes[i - 1];
                    let sb = s_bytes[j - 1];
                    let tc = complement_base(sb as char);
                    aln_p.push(pb as char);
                    aln_t.push(tc);
                    if pattern_matches(sb, pb) {
                        aln_b.push('|');
                    } else if (pb == b'G' && tc == 'T') || (pb == b'T' && tc == 'G') {
                        aln_b.push(':');
                    } else {
                        aln_b.push(' ');
                    }
                    i -= 1;
                    j -= 1;
                } else if dir == 1 || j == 0 {
                    aln_p.push(p_bytes[i - 1] as char);
                    aln_b.push(' ');
                    aln_t.push('-');
                    i -= 1;
                } else {
                    aln_p.push('-');
                    aln_b.push(' ');
                    aln_t.push(complement_base(s_bytes[j - 1] as char));
                    j -= 1;
                }
            }
            aln_p.reverse();
            aln_b.reverse();
            aln_t.reverse();

            let pos_1based = if strand_plus {
                n.saturating_sub(end_j.saturating_sub(1))
            } else {
                j + 1
            };
            let strand_lbl = if strand_plus { "+" } else { "-" };
            all_hits.push(MisprimingHit {
                pos_1based,
                strand_plus,
                score,
                max_possible_score: max_possible,
                pct_max: if max_possible > 0.0 {
                    (score / max_possible) * 100.0
                } else {
                    0.0
                },
                diagram_lines: vec![
                    format!("5'-{}-3'  Primer", aln_p.into_iter().collect::<String>()),
                    format!("   {}", aln_b.into_iter().collect::<String>()),
                    format!("3'-{}-5'  Pos {} ({})", aln_t.into_iter().collect::<String>(), pos_1based, strand_lbl),
                ],
            });
        }
    }

    all_hits.sort_by(|a, b| b.score.partial_cmp(&a.score).unwrap_or(std::cmp::Ordering::Equal));
    all_hits.truncate(50);
    all_hits
}

// ---------------------------------------------------------------------------
// 6. 3-Step PCR Primer Design Wizard
// ---------------------------------------------------------------------------

fn max_3prime_self_dimer(seq: &str) -> usize {
    let b = seq.as_bytes();
    let n = b.len();
    let mut best = 0usize;
    for shift in 0..n {
        // Align 3' end of b against reversed 3' end of b
        let ov = n - shift;
        let mut run = 0usize;
        for k in 0..ov {
            if bases_complement_match(b[n - 1 - k], b[n - 1 - (shift + k)]) {
                run += 1;
            } else {
                break;
            }
        }
        if run > best {
            best = run;
        }
    }
    best
}

fn max_hairpin_stem_bp(seq: &str) -> usize {
    let b = seq.as_bytes();
    let n = b.len();
    let mut best = 0usize;
    for i in 0..n {
        for j in (i + 4)..n {
            let mut stem = 0usize;
            while i + stem < j.saturating_sub(stem + 2)
                && bases_complement_match(b[i + stem], b[j - stem])
            {
                stem += 1;
            }
            if stem > best {
                best = stem;
            }
        }
    }
    best
}

fn is_3p_unique(primer: &str, unique_len: usize, tmpl: &str, tmpl_rc: &str) -> bool {
    if unique_len == 0 || primer.len() < unique_len {
        return true;
    }
    let suffix = &primer[primer.len() - unique_len..];
    let c1 = tmpl.matches(suffix).count();
    let c2 = tmpl_rc.matches(suffix).count();
    c1 + c2 <= 1
}

/// Step 1: Filter candidate Sense and Anti-sense primers by physical & disqualification criteria.
pub fn pcr_step1_filter(
    template_dna: &str,
    params: &PcrStep1Params,
) -> (Vec<PcrCandidate>, Vec<PcrCandidate>) {
    let tmpl = sanitize_dna(template_dna);
    let n = tmpl.len();
    if n < params.len_min.max(10) {
        return (Vec::new(), Vec::new());
    }
    let tmpl_rc = reverse_complement(&tmpl);
    let tm_cfg = OligoTmParams {
        dna_conc_nm: params.dna_conc_nm,
        salt_mm: params.salt_mm,
        ..Default::default()
    };

    let min_l = params.len_min.clamp(10, 70);
    let max_l = params.len_max.clamp(min_l, 70);
    let s_from = params.sense_from.saturating_sub(1).min(n.saturating_sub(1));
    let s_to = params.sense_to.saturating_sub(1).min(n.saturating_sub(1)).max(s_from);
    let a_from = params.anti_from.saturating_sub(1).min(n.saturating_sub(1));
    let a_to = params.anti_to.saturating_sub(1).min(n.saturating_sub(1)).max(a_from);

    let mut sense = Vec::new();
    let mut anti = Vec::new();

    for pos in s_from..=s_to {
        for len in min_l..=max_l {
            if pos + len > n || pos + len - 1 > s_to {
                break;
            }
            let seq = &tmpl[pos..pos + len];
            if max_homopolymer_run(seq) > params.max_polyn {
                continue;
            }
            let res = calc_oligo_tm(seq, &tm_cfg);
            if res.thermo_tm < params.tm_min || res.thermo_tm > params.tm_max {
                continue;
            }
            if res.gc_pct < params.gc_min || res.gc_pct > params.gc_max {
                continue;
            }
            if max_3prime_self_dimer(seq) > params.max_3p_dimer {
                continue;
            }
            if max_hairpin_stem_bp(seq) > params.max_hairpin_bp {
                continue;
            }
            if !is_3p_unique(seq, params.unique_3p_len, &tmpl, &tmpl_rc) {
                continue;
            }
            sense.push(PcrCandidate {
                pos_1based: pos + 1,
                strand_sense: true,
                seq: seq.to_string(),
                length: len,
                gc_pct: res.gc_pct,
                tm: res.thermo_tm,
                mispriming_score: 0.0,
            });
            break; // Keep at most 1 length per start position so candidates span the full template!
        }
    }

    for pos in (a_from..=a_to).rev() {
        for len in min_l..=max_l {
            if pos + 1 < len || pos + 1 - len < a_from {
                break;
            }
            let start = pos + 1 - len;
            let seq = reverse_complement(&tmpl[start..=pos]);
            if max_homopolymer_run(&seq) > params.max_polyn {
                continue;
            }
            let res = calc_oligo_tm(&seq, &tm_cfg);
            if res.thermo_tm < params.tm_min || res.thermo_tm > params.tm_max {
                continue;
            }
            if res.gc_pct < params.gc_min || res.gc_pct > params.gc_max {
                continue;
            }
            if max_3prime_self_dimer(&seq) > params.max_3p_dimer {
                continue;
            }
            if max_hairpin_stem_bp(&seq) > params.max_hairpin_bp {
                continue;
            }
            if !is_3p_unique(&seq, params.unique_3p_len, &tmpl, &tmpl_rc) {
                continue;
            }
            anti.push(PcrCandidate {
                pos_1based: pos + 1,
                strand_sense: false,
                seq,
                length: len,
                gc_pct: res.gc_pct,
                tm: res.thermo_tm,
                mispriming_score: 0.0,
            });
            break;
        }
    }
    // Keep up to 300 evenly distributed candidates if not shortest_only
    let _ = params.shortest_only;
    sense.truncate(400);
    anti.truncate(400);
    anti.sort_by_key(|c| c.pos_1based);

    (sense, anti)
}

/// Step 2 & 3: Refine candidates (restriction filter, mispriming, primer-primer interaction,
/// ΔTm, Southern blot hybridization product rules) and sort pairs.
pub fn pcr_step2_refine(
    template_dna: &str,
    sense: &[PcrCandidate],
    antisense: &[PcrCandidate],
    step1: &PcrStep1Params,
    step2: &PcrStep2Params,
    enzymes: &[RestrictionEnzyme],
    sort_by: PcrSortBy,
) -> Vec<PcrPair> {
    let tmpl = sanitize_dna(template_dna);
    let pass_enzyme = |seq: &str| -> bool {
        match step2.restriction_filter {
            RestrictionSiteFilter::Ignore => true,
            RestrictionSiteFilter::KeepWithSites => {
                !analyze_restriction_sites(seq, 1, enzymes).hits.is_empty()
            }
            RestrictionSiteFilter::KeepWithoutSites => {
                analyze_restriction_sites(seq, 1, enzymes).hits.is_empty()
            }
        }
    };

    let mp_params = MisprimingParams {
        auto_cutoff: false,
        cutoff_score: step2.mispriming_cutoff,
        ..Default::default()
    };
    let score_primer_mp = |seq: &str| -> f32 {
        if !step2.check_mispriming {
            return 0.0;
        }
        let hits = run_mispriming_analysis(seq, &tmpl, &mp_params);
        // Return second-highest score (secondary mispriming site)
        if hits.len() >= 2 { hits[1].score } else { 0.0 }
    };

    let f_sense: Vec<PcrCandidate> = sense
        .iter()
        .filter(|c| pass_enzyme(&c.seq))
        .filter_map(|c| {
            let mut cl = c.clone();
            let sec = score_primer_mp(&cl.seq);
            if step2.check_mispriming && sec >= step2.mispriming_cutoff {
                return None;
            }
            cl.mispriming_score = sec;
            Some(cl)
        })
        .collect();

    let f_anti: Vec<PcrCandidate> = antisense
        .iter()
        .filter(|c| pass_enzyme(&c.seq))
        .filter_map(|c| {
            let mut cl = c.clone();
            let sec = score_primer_mp(&cl.seq);
            if step2.check_mispriming && sec >= step2.mispriming_cutoff {
                return None;
            }
            cl.mispriming_score = sec;
            Some(cl)
        })
        .collect();

    let prod_tm_cfg = OligoTmParams {
        dna_conc_nm: 50.0,
        salt_mm: step1.product_salt_mm,
        ..Default::default()
    };

    let mut pairs = Vec::new();
    for s in &f_sense {
        for a in &f_anti {
            if a.pos_1based <= s.pos_1based {
                continue;
            }
            let size = a.pos_1based - s.pos_1based + 1;
            if size < step1.product_min || size > step1.product_max {
                continue;
            }
            let tm_diff = (s.tm - a.tm).abs();
            if tm_diff > step2.max_tm_diff {
                continue;
            }
            let inter = two_primer_complementarity(&s.seq, &a.seq, 25.0).max_cont_len;
            if inter > step2.max_primer_interaction {
                continue;
            }
            let s0 = s.pos_1based - 1;
            let a0 = a.pos_1based.min(tmpl.len());
            let prod_seq = &tmpl[s0..a0];
            let p_res = calc_oligo_tm(prod_seq, &prod_tm_cfg);
            if step1.product_for_hybridization {
                if p_res.hyb_tm < step1.product_tm_min || p_res.hyb_tm > step1.product_tm_max {
                    continue;
                }
                if p_res.gc_pct < step1.product_gc_min || p_res.gc_pct > step1.product_gc_max {
                    continue;
                }
                if max_homopolymer_run(prod_seq) > step1.product_max_polyn {
                    continue;
                }
            }
            pairs.push(PcrPair {
                sense: s.clone(),
                antisense: a.clone(),
                product_size: size,
                product_tm: p_res.hyb_tm,
                product_gc: p_res.gc_pct,
                max_interaction: inter,
                tm_diff,
                max_mispriming_score: s.mispriming_score.max(a.mispriming_score),
            });
            if pairs.len() >= 1000 {
                break;
            }
        }
        if pairs.len() >= 1000 {
            break;
        }
    }

    sort_pcr_pairs(&mut pairs, sort_by);
    pairs.truncate(200);
    pairs
}

pub fn sort_pcr_pairs(pairs: &mut [PcrPair], sort_by: PcrSortBy) {
    match sort_by {
        PcrSortBy::Position => pairs.sort_by_key(|p| (p.sense.pos_1based, p.antisense.pos_1based)),
        PcrSortBy::ProductSize => pairs.sort_by_key(|p| p.product_size),
        PcrSortBy::TmSum => pairs.sort_by(|a, b| {
            (b.sense.tm + b.antisense.tm)
                .partial_cmp(&(a.sense.tm + a.antisense.tm))
                .unwrap_or(std::cmp::Ordering::Equal)
        }),
        PcrSortBy::TmDiff => pairs.sort_by(|a, b| {
            a.tm_diff
                .partial_cmp(&b.tm_diff)
                .unwrap_or(std::cmp::Ordering::Equal)
        }),
        PcrSortBy::MisprimingScore => pairs.sort_by(|a, b| {
            a.max_mispriming_score
                .partial_cmp(&b.max_mispriming_score)
                .unwrap_or(std::cmp::Ordering::Equal)
        }),
    }
}

// ---------------------------------------------------------------------------
// 7. Oligo Database Search Against DNA / Open Sequences
// ---------------------------------------------------------------------------

pub fn search_oligo_db_against_dna(
    db: &OligoDatabase,
    targets: &[(String, String)],
    max_mismatches: usize,
) -> Vec<OligoDbSearchHit> {
    let mut hits = Vec::new();
    for (doc_name, raw_dna) in targets {
        let tmpl = sanitize_dna(raw_dna);
        let t_len = tmpl.len();
        if t_len == 0 {
            continue;
        }
        let tmpl_rc = reverse_complement(&tmpl);
        for rec in &db.records {
            let o_seq = sanitize_dna(&rec.seq);
            let o_len = o_seq.len();
            if o_len < 4 || o_len > t_len {
                continue;
            }
            let ob = o_seq.as_bytes();
            for (strand_plus, s_bytes) in [(true, tmpl.as_bytes()), (false, tmpl_rc.as_bytes())] {
                for i in 0..=t_len - o_len {
                    let mut mm = 0usize;
                    for k in 0..o_len {
                        if !pattern_matches(s_bytes[i + k], ob[k]) {
                            mm += 1;
                            if mm > max_mismatches {
                                break;
                            }
                        }
                    }
                    if mm <= max_mismatches {
                        let pos_1based = if strand_plus {
                            i + 1
                        } else {
                            t_len - (i + o_len - 1)
                        };
                        hits.push(OligoDbSearchHit {
                            oligo_name: rec.name.clone(),
                            doc_name: doc_name.clone(),
                            pos_1based,
                            strand_plus,
                            match_len: o_len,
                            mismatches: mm,
                            matched_seq: String::from_utf8_lossy(&s_bytes[i..i + o_len]).to_string(),
                        });
                    }
                }
            }
        }
    }
    hits.sort_by_key(|h| (h.mismatches, h.doc_name.clone(), h.pos_1based));
    hits.truncate(200);
    hits
}
