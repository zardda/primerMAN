use crate::bio::thermo::{
    calc_dg, calc_optical_activity, calc_primer_tm, calc_product_tm, calc_ta_opt, dinuc_dh_ds,
    gc_clamp_5prime, internal_stability_5mers, R_CAL_MOL_K,
};
use crate::model::iupac::{
    bases_complement_match, degeneracy_factor, gc_percent, reverse_complement, seq_number_at,
};
use crate::model::preferences::{Preferences, RatingWeights};
use crate::model::primer::{
    PrimerAnalysis, PrimerPairAnalysis, PrimerStrand, SecondaryStructure, SecondaryStructureKind,
};

/// Groebe & Uhlenbeck (1988) hairpin loop destabilizing free energy (kcal/mol).
fn hairpin_loop_dg(loop_len: usize, temp_c: f64) -> f64 {
    match loop_len {
        0..=2 => 99.0,
        3 => 5.2,
        4 => 4.5,
        5 => 4.4,
        6 => 4.3,
        7 => 4.1,
        8 => 4.1,
        l => {
            let t_k = temp_c + 273.15;
            4.1 + 1.75 * R_CAL_MOL_K * t_k / 1000.0 * ((l as f64) / 8.0).ln()
        }
    }
}

/// Evaluate ΔG of aligned paired runs (with >= 3 consecutive bonds required).
/// Returns `(dg_kcal, has_3plus_run, longest_run, total_bonds)`.
fn score_paired_duplex(
    seq_a: &[u8],
    seq_b_3to5: &[u8],
    matches: &[bool],
    temp_c: f64,
) -> (f64, bool, usize, usize) {
    let n = matches.len();
    let mut best_run_dg = 0.0f64;
    let mut longest_run = 0usize;
    let mut total_bonds = 0usize;
    let mut i = 0usize;
    let mut run_dgs: Vec<f64> = Vec::new();

    while i < n {
        if matches[i] {
            let start = i;
            while i < n && matches[i] {
                i += 1;
            }
            let len = i - start;
            total_bonds += len;
            if len > longest_run {
                longest_run = len;
            }
            if len >= 3 {
                let mut dh = 0.0;
                let mut ds = 0.0;
                for k in start..i - 1 {
                    let (h, s) = dinuc_dh_ds(seq_a[k], seq_a[k + 1]);
                    dh += h;
                    ds += s;
                }
                let dg = calc_dg(dh, ds, temp_c);
                run_dgs.push(dg);
                if dg < best_run_dg {
                    best_run_dg = dg;
                }
            }
        } else {
            i += 1;
        }
    }

    let _ = seq_b_3to5;
    if longest_run < 3 {
        return (0.0, false, longest_run, total_bonds);
    }
    // Combine primary stem/duplex run with slight contribution from additional >=3 bp runs
    let mut total_dg = best_run_dg;
    if run_dgs.len() > 1 {
        let mut sorted = run_dgs.clone();
        sorted.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        for extra in sorted.into_iter().skip(1) {
            if extra < 0.0 {
                // Penalize internal mismatch loop joining two duplex stretches
                total_dg += (extra + 2.0).min(0.0);
            }
        }
    }
    (total_dg, true, longest_run, total_bonds)
}

/// Find intramolecular hairpin structures (min 3 consecutive bonds, loop >= 3 nt).
pub fn find_hairpins(seq: &str, temp_c: f64) -> Vec<SecondaryStructure> {
    let bytes = seq.as_bytes();
    let n = bytes.len();
    if n < 9 {
        return Vec::new();
    }
    let mut results = Vec::new();
    let mut seen_sigs = std::collections::HashSet::new();

    // Enumerate stem folds: loop is bytes[loop_start .. loop_end]
    for loop_start in 3..n {
        for loop_len in 3..=n.saturating_sub(loop_start + 3) {
            let loop_end = loop_start + loop_len;
            let max_stem = loop_start.min(n - loop_end);
            if max_stem < 3 {
                continue;
            }
            // Build stem pairs outward from loop boundary: k=0 is closest to loop
            let mut matched = vec![false; max_stem];
            let mut stem_a = Vec::with_capacity(max_stem);
            let mut stem_b = Vec::with_capacity(max_stem);
            for k in 0..max_stem {
                let left_idx = loop_start - 1 - k;
                let right_idx = loop_end + k;
                let bl = bytes[left_idx];
                let br = bytes[right_idx];
                matched[k] = bases_complement_match(bl, br);
                stem_a.push(bl);
                stem_b.push(br);
            }

            // Trim trailing unmatched pairs from the outer (open) end
            while matched.last() == Some(&false) {
                matched.pop();
                stem_a.pop();
                stem_b.pop();
            }
            // Require loop-adjacent pair to participate in a valid hairpin
            let Some(first_match) = matched.iter().position(|&m| m) else {
                continue;
            };
            let eff_loop_len = loop_len + first_match * 2;
            let s_match = &matched[first_match..];
            let s_a = &stem_a[first_match..];
            let s_b = &stem_b[first_match..];
            let stem_len = s_match.len();
            if stem_len < 3 {
                continue;
            }

            // Reverse stem slice so index goes 5' -> 3' along top strand for ΔG stacking
            let mut top_rev: Vec<u8> = s_a.iter().rev().copied().collect();
            let bot_rev: Vec<u8> = s_b.iter().rev().copied().collect();
            let m_rev: Vec<bool> = s_match.iter().rev().copied().collect();

            let (mut duplex_dg, has_3plus, longest_run, total_bonds) =
                score_paired_duplex(&top_rev, &bot_rev, &m_rev, temp_c);
            if !has_3plus {
                continue;
            }

            // Add Groebe & Uhlenbeck loop destabilizing energy
            duplex_dg += hairpin_loop_dg(eff_loop_len, temp_c);

            // Check 3'-end blocking rule: does the 3' terminal base belong to a >=3 consecutive bond stretch?
            let reaches_3p_end = loop_end + first_match + stem_len == n;
            let mut bonds_3p = 0usize;
            if reaches_3p_end {
                for &m in &m_rev {
                    if m {
                        bonds_3p += 1;
                    } else {
                        break;
                    }
                }
            }
            let is_3prime = bonds_3p >= 3;
            if is_3prime {
                duplex_dg -= 1.0;
            }

            if duplex_dg >= 0.0 {
                continue;
            }

            // Deduplicate identical stem-loop folds
            let actual_left_end = loop_start - first_match;
            let actual_right_start = loop_end + first_match;
            let sig = (actual_left_end - stem_len, actual_left_end, actual_right_start, stem_len);
            if !seen_sigs.insert(sig) {
                continue;
            }

            // Format visual stem-loop diagram
            let left_tail = &seq[..actual_left_end - stem_len];
            let right_tail = &seq[actual_right_start + stem_len..];
            let loop_seq = &seq[actual_left_end..actual_right_start];
            let top_str = String::from_utf8_lossy(&top_rev).to_string();
            let bot_str = String::from_utf8_lossy(&bot_rev).to_string();

            let mut bonds_chars = vec![' '; stem_len];
            let mut bi = 0usize;
            while bi < stem_len {
                if m_rev[bi] {
                    let st = bi;
                    while bi < stem_len && m_rev[bi] {
                        bi += 1;
                    }
                    let ch = if bi - st >= 3 { '|' } else { ':' };
                    for c in &mut bonds_chars[st..bi] {
                        *c = ch;
                    }
                } else {
                    bi += 1;
                }
            }
            let bond_str: String = bonds_chars.into_iter().collect();

            let top_pad = left_tail.len().max(0);
            let mut l1 = format!("5' {}{} \\", left_tail, top_str);
            let l2 = format!("   {}{}  )", " ".repeat(top_pad), bond_str);
            let mut l3 = format!("3' {}{} /", " ".repeat(top_pad.saturating_sub(right_tail.len())), bot_str);
            if !right_tail.is_empty() {
                let rt_rev: String = right_tail.chars().rev().collect();
                l3 = format!(
                    "3' {}{} /",
                    format!("{:>width$}", rt_rev, width = top_pad),
                    bot_str
                );
            }
            l1.push_str(&format!("  [loop: {} ({} nt)]", loop_seq, eff_loop_len));
            let _ = &mut top_rev;

            results.push(SecondaryStructure {
                kind: SecondaryStructureKind::Hairpin,
                dg: duplex_dg,
                is_3prime,
                bonds_3prime: bonds_3p,
                total_bonds,
                longest_run,
                position: Some((actual_left_end - stem_len + 1) as i32),
                source_name: None,
                diagram_lines: vec![l1, l2, l3],
            });
        }
    }

    results.sort_by(|a, b| a.dg.partial_cmp(&b.dg).unwrap_or(std::cmp::Ordering::Equal));
    results.truncate(30);
    results
}

/// Find self-dimers (`is_self == true`) or cross-dimers between `seq_a` and `seq_b` (both 5'->3').
pub fn find_dimers(seq_a: &str, seq_b: &str, is_self: bool, temp_c: f64) -> Vec<SecondaryStructure> {
    let a = seq_a.as_bytes();
    let b_rev: Vec<u8> = seq_b.bytes().rev().collect(); // 3' -> 5'
    let na = a.len();
    let nb = b_rev.len();
    if na < 3 || nb < 3 {
        return Vec::new();
    }

    let mut results = Vec::new();
    let kind = if is_self {
        SecondaryStructureKind::SelfDimer
    } else {
        SecondaryStructureKind::CrossDimer
    };

    // Offset `shift` represents start index of `b_rev` relative to `a`
    let min_shift = -((nb as isize) - 3);
    let max_shift = (na as isize) - 3;

    for shift in min_shift..=max_shift {
        // Deduplicate symmetric self-dimer alignments
        if is_self {
            let sym_shift = (na as isize) - (nb as isize) - shift;
            if shift > sym_shift {
                continue;
            }
        }
        let a_start = shift.max(0) as usize;
        let b_start = (-shift).max(0) as usize;
        let ov_len = (na - a_start).min(nb - b_start);
        if ov_len < 3 {
            continue;
        }

        let slice_a = &a[a_start..a_start + ov_len];
        let slice_b = &b_rev[b_start..b_start + ov_len];
        let matched: Vec<bool> = slice_a
            .iter()
            .zip(slice_b.iter())
            .map(|(&x, &y)| bases_complement_match(x, y))
            .collect();

        let (mut dg, has_3plus, longest_run, total_bonds) =
            score_paired_duplex(slice_a, slice_b, &matched, temp_c);
        if !has_3plus {
            continue;
        }

        // Check 3'-end extension hazard: primer A's 3' end is at `na - 1`, primer B's 3' end is at `b_rev[0]`
        let mut bonds_3p_a = 0usize;
        if a_start + ov_len == na {
            for &m in matched.iter().rev() {
                if m {
                    bonds_3p_a += 1;
                } else {
                    break;
                }
            }
        }
        let mut bonds_3p_b = 0usize;
        if b_start == 0 {
            for &m in matched.iter() {
                if m {
                    bonds_3p_b += 1;
                } else {
                    break;
                }
            }
        }
        let bonds_3prime = bonds_3p_a.max(bonds_3p_b);
        let is_3prime = bonds_3prime >= 3;
        if is_3prime {
            dg -= 1.0;
        }
        if dg >= 0.0 {
            continue;
        }

        // Format 3-line alignment diagram
        let pad_a = (-shift).max(0) as usize;
        let pad_b = shift.max(0) as usize;
        let mut bond_line = vec![' '; ov_len];
        let mut bi = 0usize;
        while bi < ov_len {
            if matched[bi] {
                let st = bi;
                while bi < ov_len && matched[bi] {
                    bi += 1;
                }
                let ch = if bi - st >= 3 { '|' } else { ':' };
                for c in &mut bond_line[st..bi] {
                    *c = ch;
                }
            } else {
                bi += 1;
            }
        }
        let b_str = String::from_utf8_lossy(&b_rev);
        let l1 = format!("5' {}{} 3'", " ".repeat(pad_a), seq_a);
        let l2 = format!(
            "   {}{}",
            " ".repeat(pad_a + a_start),
            bond_line.into_iter().collect::<String>()
        );
        let l3 = format!("3' {}{} 5'", " ".repeat(pad_b), b_str);

        results.push(SecondaryStructure {
            kind,
            dg,
            is_3prime,
            bonds_3prime,
            total_bonds,
            longest_run,
            position: None,
            source_name: None,
            diagram_lines: vec![l1, l2, l3],
        });
    }

    results.sort_by(|a, b| a.dg.partial_cmp(&b.dg).unwrap_or(std::cmp::Ordering::Equal));
    results.truncate(30);
    results
}

/// Fast false-priming scanner across the template (both strands) and optional extra sequences.
pub fn find_false_priming(
    primer_seq: &str,
    intended_pos_0based: Option<usize>,
    intended_strand: PrimerStrand,
    template_dna: &str,
    start_5p: i32,
    extra_templates: &[(String, String)],
    temp_c: f64,
) -> Vec<SecondaryStructure> {
    let mut results = Vec::new();
    let p_len = primer_seq.len();
    if p_len < 5 {
        return results;
    }

    scan_template_for_fp(
        primer_seq,
        intended_pos_0based,
        Some(intended_strand),
        template_dna,
        start_5p,
        None,
        temp_c,
        &mut results,
    );

    for (name, seq) in extra_templates {
        scan_template_for_fp(
            primer_seq,
            None,
            None,
            seq,
            1,
            Some(name.as_str()),
            temp_c,
            &mut results,
        );
    }

    results.sort_by(|a, b| a.dg.partial_cmp(&b.dg).unwrap_or(std::cmp::Ordering::Equal));
    results.truncate(50);
    results
}

#[inline]
fn fast_match_bytes(a: u8, b: u8) -> bool {
    if a == b {
        return matches!(a, b'A' | b'C' | b'G' | b'T');
    }
    if matches!(a, b'A' | b'C' | b'G' | b'T') && matches!(b, b'A' | b'C' | b'G' | b'T') {
        return false;
    }
    crate::model::iupac::pattern_matches(a, b)
}

#[allow(clippy::too_many_arguments)]
fn scan_template_for_fp(
    primer_seq: &str,
    intended_pos: Option<usize>,
    intended_strand: Option<PrimerStrand>,
    template_dna: &str,
    start_5p: i32,
    source_name: Option<&str>,
    temp_c: f64,
    out: &mut Vec<SecondaryStructure>,
) {
    let p_bytes = primer_seq.as_bytes();
    let p_len = p_bytes.len();
    let t_len = template_dna.len();
    if t_len < p_len {
        return;
    }
    let t_rc = reverse_complement(template_dna);
    let strands: [(PrimerStrand, &[u8]); 2] = [
        (PrimerStrand::Sense, template_dna.as_bytes()),
        (PrimerStrand::AntiSense, t_rc.as_bytes()),
    ];
    // Pre-fetch 3' terminal 3 bases to skip ~98% of windows in 1 comparison
    let p_last3 = &p_bytes[p_len - 3..p_len];
    let p3_concrete = p_last3.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T'));

    for (strand, s_bytes) in strands {
        let max_i = s_bytes.len().saturating_sub(p_len);
        for i in 0..=max_i {
            let window = &s_bytes[i..i + p_len];
            // Fast check 3' end 3 bases first (most biologically critical false-priming case!)
            let w_last3 = &window[p_len - 3..p_len];
            let match_3p3 = if p3_concrete {
                w_last3 == p_last3
            } else {
                fast_match_bytes(w_last3[0], p_last3[0])
                    && fast_match_bytes(w_last3[1], p_last3[1])
                    && fast_match_bytes(w_last3[2], p_last3[2])
            };
            if !match_3p3 {
                continue;
            }
            let sense_pos = match strand {
                PrimerStrand::Sense => i,
                PrimerStrand::AntiSense => t_len - 1 - i,
            };
            if let (Some(ipos), Some(istr)) = (intended_pos, intended_strand) {
                if istr == strand && ipos == sense_pos {
                    continue;
                }
            }

            let mut bonds_3p = 0usize;
            for k in (0..p_len).rev() {
                if fast_match_bytes(window[k], p_bytes[k]) {
                    bonds_3p += 1;
                } else {
                    break;
                }
            }
            if bonds_3p < 3 {
                continue;
            }

            // Stack-friendly fixed-size buffer for up to 70 bp primers
            let mut matched = [false; 70];
            for k in 0..p_len.min(70) {
                matched[k] = fast_match_bytes(window[k], p_bytes[k]);
            }
            let mslice = &matched[..p_len.min(70)];
            let (mut dg, has_3plus, longest_run, total_bonds) =
                score_paired_duplex(p_bytes, window, mslice, temp_c);
            if !has_3plus {
                continue;
            }
            let is_3prime = bonds_3p >= 3;
            if is_3prime {
                dg -= 1.0;
            }
            if dg >= 0.0 {
                continue;
            }

            let seq_no = seq_number_at(start_5p, sense_pos);
            let mut bonds = vec![' '; p_len];
            let mut bi = 0usize;
            while bi < p_len.min(70) {
                if mslice[bi] {
                    let st = bi;
                    while bi < p_len.min(70) && mslice[bi] {
                        bi += 1;
                    }
                    let ch = if bi - st >= 3 { '|' } else { ':' };
                    for c in &mut bonds[st..bi] {
                        *c = ch;
                    }
                } else {
                    bi += 1;
                }
            }
            let tmpl_comp: String = window
                .iter()
                .map(|&b| crate::model::iupac::complement_base(b as char))
                .collect();
            let strand_tag = match strand {
                PrimerStrand::Sense => "S",
                PrimerStrand::AntiSense => "AS",
            };
            let label = match source_name {
                Some(n) => format!("{} ({} {})", n, strand_tag, seq_no),
                None => format!("Template {} {}", strand_tag, seq_no),
            };
            let l1 = format!("5' {} 3'  (Primer)", primer_seq);
            let l2 = format!("   {}", bonds.into_iter().collect::<String>());
            let l3 = format!("3' {} 5'  ({})", tmpl_comp, label);

            out.push(SecondaryStructure {
                kind: SecondaryStructureKind::FalsePriming,
                dg,
                is_3prime,
                bonds_3prime: bonds_3p,
                total_bonds,
                longest_run,
                position: Some(seq_no),
                source_name: source_name.map(|s| s.to_string()),
                diagram_lines: vec![l1, l2, l3],
            });
        }
    }
}

/// Single Primer Rating formula:
/// Rating = 100 - (|ΔG_dimer| * w_dimer + |ΔG_hairpin| * w_hairpin + |ΔG_false_priming| * w_fp)
pub fn calc_single_rating(
    hairpins: &[SecondaryStructure],
    dimers: &[SecondaryStructure],
    false_primings: &[SecondaryStructure],
    weights: &RatingWeights,
) -> f64 {
    let hp = hairpins.first().map(|s| s.dg.abs()).unwrap_or(0.0);
    let dm = dimers.first().map(|s| s.dg.abs()).unwrap_or(0.0);
    let fp = false_primings.first().map(|s| s.dg.abs()).unwrap_or(0.0);
    (100.0 - (dm * weights.dimer + hp * weights.hairpin + fp * weights.false_priming))
        .clamp(0.0, 100.0)
}

/// Primer Pair Rating formula:
/// Rating = Average(rating_s, rating_a) - |Tm_s - Tm_a| * w_tm_diff - |ΔG_cross_dimer| * w_cross
pub fn calc_pair_rating(
    sense_rating: f64,
    antisense_rating: f64,
    sense_tm: f64,
    antisense_tm: f64,
    cross_dimers: &[SecondaryStructure],
    weights: &RatingWeights,
) -> f64 {
    let avg = (sense_rating + antisense_rating) * 0.5;
    let tm_diff = (sense_tm - antisense_tm).abs();
    let cd = cross_dimers.first().map(|s| s.dg.abs()).unwrap_or(0.0);
    (avg - tm_diff * weights.tm_diff - cd * weights.cross_dimer).clamp(0.0, 100.0)
}

/// Full analysis for one primer (always provided in 5' -> 3' orientation).
pub fn analyze_primer(
    primer_seq: &str,
    strand: PrimerStrand,
    pos_0based: usize,
    template_dna: &str,
    start_5p: i32,
    extra_templates: &[(String, String)],
    prefs: &Preferences,
) -> PrimerAnalysis {
    let seq = primer_seq.to_ascii_uppercase();
    let length = seq.len();
    let tm = calc_primer_tm(&seq, prefs);
    let gc = gc_percent(&seq);
    let deg = degeneracy_factor(&seq);
    let stabs = internal_stability_5mers(&seq, prefs.free_energy_temp_c);
    let stability_5prime = stabs.first().copied().unwrap_or(0.0);
    let stability_3prime = stabs.last().copied().unwrap_or(0.0);
    let clamp = gc_clamp_5prime(&seq);
    let optical = calc_optical_activity(&seq);

    let hairpins = find_hairpins(&seq, prefs.free_energy_temp_c);
    let dimers = find_dimers(&seq, &seq, true, prefs.free_energy_temp_c);
    let false_primings = find_false_priming(
        &seq,
        Some(pos_0based),
        strand,
        template_dna,
        start_5p,
        extra_templates,
        prefs.free_energy_temp_c,
    );
    let rating = calc_single_rating(&hairpins, &dimers, &false_primings, &prefs.rating_weights);
    let seq_no = seq_number_at(start_5p, pos_0based);

    PrimerAnalysis {
        sequence: seq,
        strand,
        pos_0based,
        seq_no,
        length,
        tm,
        gc_percent: gc,
        degeneracy: deg,
        stability_3prime,
        stability_5prime,
        gc_clamp_5prime: clamp,
        optical,
        hairpins,
        dimers,
        false_primings,
        rating,
    }
}

/// Full analysis for a Sense + Anti-sense primer pair including product Tm, Ta Opt, cross-dimers, and rating.
pub fn analyze_primer_pair(
    sense: PrimerAnalysis,
    antisense: PrimerAnalysis,
    template_dna: &str,
    prefs: &Preferences,
) -> PrimerPairAnalysis {
    let (s_start, _s_end) = sense.template_span();
    let (_a_start, a_end) = antisense.template_span();
    let (product_length, product_tm) = if a_end >= s_start && a_end < template_dna.len() {
        let len = a_end - s_start + 1;
        let tm = calc_product_tm(&template_dna[s_start..=a_end], prefs);
        (len, tm)
    } else {
        (0, 0.0)
    };
    let ta_opt = calc_ta_opt(sense.tm, antisense.tm, product_tm);
    let cross_dimers = find_dimers(&sense.sequence, &antisense.sequence, false, prefs.free_energy_temp_c);
    let pair_rating = calc_pair_rating(
        sense.rating,
        antisense.rating,
        sense.tm,
        antisense.tm,
        &cross_dimers,
        &prefs.rating_weights,
    );

    PrimerPairAnalysis {
        sense,
        antisense,
        product_length,
        product_tm,
        ta_opt,
        cross_dimers,
        pair_rating,
        marked: false,
    }
}

/// Helper to extract a primer of length `len` at 0-based `pos` on the given strand.
pub fn extract_primer_at(template_dna: &str, pos_0based: usize, len: usize, strand: PrimerStrand) -> Option<(String, usize)> {
    let t_len = template_dna.len();
    if len == 0 || len > t_len {
        return None;
    }
    match strand {
        PrimerStrand::Sense => {
            let start = pos_0based.min(t_len - len);
            Some((template_dna[start..start + len].to_ascii_uppercase(), start))
        }
        PrimerStrand::AntiSense => {
            let end_inclusive = pos_0based.clamp(len - 1, t_len - 1);
            let start = end_inclusive + 1 - len;
            let rc = reverse_complement(&template_dna[start..=end_inclusive]);
            Some((rc, end_inclusive))
        }
    }
}

/// Find the next equal or more stable priming site for the Edit Primer `Prime` button.
pub fn find_next_binding_site(
    primer_seq: &str,
    current_pos: usize,
    strand: PrimerStrand,
    template_dna: &str,
    temp_c: f64,
) -> Option<usize> {
    let p_len = primer_seq.len();
    let t_len = template_dna.len();
    if p_len < 3 || t_len < p_len {
        return None;
    }
    let sites = find_false_priming(
        primer_seq,
        Some(current_pos),
        strand,
        template_dna,
        1,
        &[],
        temp_c,
    );
    // Return the most stable site position mapped back to 0-based index
    sites.first().and_then(|s| {
        s.position.map(|p| (p.max(1) - 1) as usize)
    })
}
