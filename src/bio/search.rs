use crate::bio::structure::{
    calc_pair_rating, find_dimers, find_false_priming, find_hairpins,
};
use crate::bio::thermo::{calc_primer_tm, calc_product_tm, calc_ta_opt, gc_clamp_5prime, internal_stability_5mers};
use crate::model::iupac::{
    degenerate_count_3prime, degenerate_percent, gc_percent, idx_from_seq_number, is_ambiguous,
    reverse_complement,
};
use crate::model::preferences::Preferences;
use crate::model::primer::{PrimerAnalysis, PrimerPairAnalysis, PrimerStrand};
use crate::model::search_params::{
    ManualSearchParams, SearchCriteria, SearchMode, SearchType, Stringency,
};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};

#[derive(Debug, Clone)]
pub struct SearchProgress {
    pub running: bool,
    pub finished: bool,
    pub cancelled: bool,
    pub status: String,
    pub active_stringency: Stringency,
    pub scanned: usize,
    pub total_positions: usize,
    pub sense_found: usize,
    pub antisense_found: usize,
    pub pairs_found: usize,
    pub error: Option<String>,
}

impl Default for SearchProgress {
    fn default() -> Self {
        Self {
            running: false,
            finished: false,
            cancelled: false,
            status: "Idle".to_string(),
            active_stringency: Stringency::VeryHigh,
            scanned: 0,
            total_positions: 0,
            sense_found: 0,
            antisense_found: 0,
            pairs_found: 0,
            error: None,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct SearchResults {
    pub sense_primers: Vec<PrimerAnalysis>,
    pub antisense_primers: Vec<PrimerAnalysis>,
    pub pairs: Vec<PrimerPairAnalysis>,
    pub used_stringency: Option<Stringency>,
}

/// Check if sequence has >= 3 consecutive identical dinucleotide repeats (e.g. ATATAT).
pub fn has_3_dinuc_repeats(seq: &str) -> bool {
    let b = seq.as_bytes();
    if b.len() < 6 {
        return false;
    }
    for i in 0..=b.len() - 6 {
        if b[i] == b[i + 2]
            && b[i + 2] == b[i + 4]
            && b[i + 1] == b[i + 3]
            && b[i + 3] == b[i + 5]
            && b[i] != b[i + 1]
        {
            return true;
        }
    }
    false
}

/// Longest single-base homopolymer run in the sequence.
pub fn max_homopolymer_run(seq: &str) -> usize {
    let mut best = 0usize;
    let mut cur = 0usize;
    let mut prev = 0u8;
    for &b in seq.as_bytes() {
        let u = b.to_ascii_uppercase();
        if u == prev {
            cur += 1;
        } else {
            prev = u;
            cur = 1;
        }
        if cur > best {
            best = cur;
        }
    }
    best
}

/// Compute average Tm (`Tave`) over candidate primers across the specified range.
pub fn compute_t_ave(
    template_dna: &str,
    from_idx: usize,
    to_idx: usize,
    avg_len: usize,
    prefs: &Preferences,
) -> f64 {
    let len = avg_len.max(10).min(template_dna.len());
    if template_dna.len() < len {
        return 59.5;
    }
    let start = from_idx.min(template_dna.len() - len);
    let end = to_idx.min(template_dna.len() - len).max(start);
    let step = ((end - start) / 120).max(1);
    let mut sum = 0.0;
    let mut count = 0usize;
    let mut i = start;
    while i <= end {
        sum += calc_primer_tm(&template_dna[i..i + len], prefs);
        count += 1;
        i += step;
    }
    if count == 0 {
        59.5
    } else {
        sum / count as f64
    }
}

fn check_fast_filters(seq: &str, params: &ManualSearchParams, prefs: &Preferences) -> bool {
    let len = seq.len();
    if params.use_degeneracy {
        if degenerate_percent(seq) > params.max_degenerate_pct {
            return false;
        }
        if degenerate_count_3prime(seq, 6) > params.max_degenerate_3prime_6 {
            return false;
        }
        if params.reject_last2_3prime_degenerate && len >= 2 {
            let b = seq.as_bytes();
            if is_ambiguous(b[len - 1]) || is_ambiguous(b[len - 2]) {
                return false;
            }
        }
    }
    if params.use_repeats_runs {
        if params.reject_3_dinuc_repeats && has_3_dinuc_repeats(seq) {
            return false;
        }
        if max_homopolymer_run(seq) > params.max_single_base_run {
            return false;
        }
    }
    if params.use_gc_clamp && gc_clamp_5prime(seq) < params.min_5prime_gc_clamp {
        return false;
    }
    if params.use_3prime_stability && len >= 5 {
        let stabs = internal_stability_5mers(seq, prefs.free_energy_temp_c);
        if let Some(&s3) = stabs.last() {
            if s3 < params.min_3prime_dg {
                return false;
            }
        }
    }
    true
}

fn scan_strand_candidates(
    template_dna: &str,
    start_5p: i32,
    range_from: usize,
    range_to: usize,
    strand: PrimerStrand,
    min_len: usize,
    max_len: usize,
    params: &ManualSearchParams,
    prefs: &Preferences,
    extra_templates: &[(String, String)],
    cancel: &AtomicBool,
    progress: &Arc<Mutex<SearchProgress>>,
) -> Vec<PrimerAnalysis> {
    let t_len = template_dna.len();
    let mut found = Vec::new();
    let max_candidates = 180usize;

    let end_limit = range_to.min(t_len.saturating_sub(1));
    let start_limit = range_from.min(end_limit);

    let mut pos = start_limit;
    while pos <= end_limit {
        if cancel.load(Ordering::Relaxed) {
            break;
        }
        if (pos - start_limit) % 40 == 0 {
            if let Ok(mut p) = progress.lock() {
                p.scanned = pos - start_limit;
            }
        }

        // Shortest-primer-first search: stop at the shortest length matching Tm & GC%
        let mut chosen: Option<String> = None;
        for len in min_len..=max_len {
            let seq = match strand {
                PrimerStrand::Sense => {
                    if pos + len > t_len || pos + len - 1 > end_limit {
                        break;
                    }
                    template_dna[pos..pos + len].to_ascii_uppercase()
                }
                PrimerStrand::AntiSense => {
                    if pos + 1 < len || pos + 1 - len < start_limit {
                        break;
                    }
                    let s = pos + 1 - len;
                    reverse_complement(&template_dna[s..=pos])
                }
            };

            let tm = calc_primer_tm(&seq, prefs);
            if params.use_tm && (tm < params.tm_min || tm > params.tm_max) {
                continue;
            }
            let gc = gc_percent(&seq);
            if params.use_gc && (gc < params.gc_min || gc > params.gc_max) {
                continue;
            }
            chosen = Some(seq);
            break;
        }

        if let Some(seq) = chosen {
            if check_fast_filters(&seq, params, prefs) {
                let hairpins = find_hairpins(&seq, prefs.free_energy_temp_c);
                let hp_ok = !params.use_hairpin
                    || hairpins.first().map(|h| h.dg).unwrap_or(0.0) >= params.max_hairpin_dg;
                if hp_ok {
                    let dimers = find_dimers(&seq, &seq, true, prefs.free_energy_temp_c);
                    let dm_ok = !params.use_dimer
                        || dimers.first().map(|d| d.dg).unwrap_or(0.0) >= params.max_dimer_dg;
                    if dm_ok {
                        let fps = find_false_priming(
                            &seq,
                            Some(pos),
                            strand,
                            template_dna,
                            start_5p,
                            extra_templates,
                            prefs.free_energy_temp_c,
                        );
                        let fp_ok = !params.use_false_priming
                            || !fps.iter().any(|f| {
                                f.bonds_3prime >= params.false_priming_3prime_bonds
                                    || f.longest_run >= params.false_priming_total_bonds
                                    || f.dg < params.max_false_priming_dg
                            });
                        if fp_ok {
                            // Reuse already-computed secondary structures instead of scanning twice!
                            let seq_no = crate::model::iupac::seq_number_at(start_5p, pos);
                            let stabs = internal_stability_5mers(&seq, prefs.free_energy_temp_c);
                            let rating = crate::bio::structure::calc_single_rating(
                                &hairpins,
                                &dimers,
                                &fps,
                                &prefs.rating_weights,
                            );
                            let analysis = PrimerAnalysis {
                                sequence: seq.clone(),
                                strand,
                                pos_0based: pos,
                                seq_no,
                                length: seq.len(),
                                tm: calc_primer_tm(&seq, prefs),
                                gc_percent: gc_percent(&seq),
                                degeneracy: crate::model::iupac::degeneracy_factor(&seq),
                                stability_5prime: stabs.first().copied().unwrap_or(0.0),
                                stability_3prime: stabs.last().copied().unwrap_or(0.0),
                                gc_clamp_5prime: gc_clamp_5prime(&seq),
                                optical: crate::bio::thermo::calc_optical_activity(&seq),
                                hairpins,
                                dimers,
                                false_primings: fps,
                                rating,
                            };
                            found.push(analysis);
                        }
                    }
                }
            }
        }
        pos += 1;
    }

    found.sort_by(|a, b| b.rating.partial_cmp(&a.rating).unwrap_or(std::cmp::Ordering::Equal));
    found.truncate(max_candidates);
    found
}

/// Execute primer search (synchronous helper used by both background worker and tests).
pub fn run_primer_search(
    template_dna: &str,
    start_5p: i32,
    criteria: &SearchCriteria,
    prefs: &Preferences,
    current_sense: Option<&PrimerAnalysis>,
    current_antisense: Option<&PrimerAnalysis>,
    extra_templates: &[(String, String)],
    cancel: &AtomicBool,
    progress: &Arc<Mutex<SearchProgress>>,
) -> SearchResults {
    let t_len = template_dna.len();
    let min_len = criteria.primer_len_min.clamp(10, 70);
    let max_len = criteria.primer_len_max.clamp(min_len, 70);
    if t_len < min_len {
        if let Ok(mut p) = progress.lock() {
            p.running = false;
            p.finished = true;
            p.error = Some(format!(
                "Sequence must be at least {} bases long for primer design.",
                min_len
            ));
        }
        return SearchResults::default();
    }

    let s_from = idx_from_seq_number(start_5p, criteria.sense_from_seq_no, t_len).unwrap_or(0);
    let s_to = idx_from_seq_number(start_5p, criteria.sense_to_seq_no, t_len)
        .unwrap_or(t_len.saturating_sub(1))
        .max(s_from);
    let a_from = idx_from_seq_number(start_5p, criteria.antisense_from_seq_no, t_len).unwrap_or(0);
    let a_to = idx_from_seq_number(start_5p, criteria.antisense_to_seq_no, t_len)
        .unwrap_or(t_len.saturating_sub(1))
        .max(a_from);

    let avg_len = (min_len + max_len) / 2;
    let t_ave = compute_t_ave(template_dna, s_from.min(a_from), s_to.max(a_to), avg_len, prefs);

    let stringencies: Vec<Stringency> = match criteria.search_mode {
        SearchMode::Automatic => Stringency::ALL.to_vec(),
        SearchMode::Manual => vec![Stringency::Medium],
    };

    for strg in stringencies {
        if cancel.load(Ordering::Relaxed) {
            break;
        }
        let params = match criteria.search_mode {
            SearchMode::Automatic => ManualSearchParams::preset(criteria.search_for, strg, t_ave),
            SearchMode::Manual => criteria.manual_params.clone(),
        };

        if let Ok(mut p) = progress.lock() {
            p.running = true;
            p.active_stringency = strg;
            p.total_positions = (s_to - s_from + 1).max(a_to - a_from + 1);
            p.status = format!("Searching ({} stringency)...", strg.label());
        }

        let need_sense = matches!(
            criteria.search_type,
            SearchType::SenseOnly
                | SearchType::BothSingle
                | SearchType::PrimerPairs
                | SearchType::CompatibleWithAntiSense
        );
        let need_anti = matches!(
            criteria.search_type,
            SearchType::AntiSenseOnly
                | SearchType::BothSingle
                | SearchType::PrimerPairs
                | SearchType::CompatibleWithSense
        );

        let sense_list = if need_sense {
            scan_strand_candidates(
                template_dna,
                start_5p,
                s_from,
                s_to,
                PrimerStrand::Sense,
                min_len,
                max_len,
                &params,
                prefs,
                extra_templates,
                cancel,
                progress,
            )
        } else if criteria.search_type == SearchType::CompatibleWithSense {
            current_sense.cloned().into_iter().collect()
        } else {
            Vec::new()
        };

        let anti_list = if need_anti {
            scan_strand_candidates(
                template_dna,
                start_5p,
                a_from,
                a_to,
                PrimerStrand::AntiSense,
                min_len,
                max_len,
                &params,
                prefs,
                extra_templates,
                cancel,
                progress,
            )
        } else if criteria.search_type == SearchType::CompatibleWithAntiSense {
            current_antisense.cloned().into_iter().collect()
        } else {
            Vec::new()
        };

        let mut pairs = Vec::new();
        let make_pairs = matches!(
            criteria.search_type,
            SearchType::PrimerPairs
                | SearchType::CompatibleWithSense
                | SearchType::CompatibleWithAntiSense
        );
        if make_pairs {
            let max_pairs = prefs.max_pairs_searched.clamp(10, 1000);
            for sp in &sense_list {
                if cancel.load(Ordering::Relaxed) {
                    break;
                }
                for ap in &anti_list {
                    if ap.pos_0based <= sp.pos_0based {
                        continue;
                    }
                    let prod_len = ap.pos_0based - sp.pos_0based + 1;
                    if prod_len < criteria.product_min || prod_len > criteria.product_max {
                        continue;
                    }
                    if (sp.tm - ap.tm).abs() > params.max_tm_diff {
                        continue;
                    }
                    let cross = find_dimers(&sp.sequence, &ap.sequence, false, prefs.free_energy_temp_c);
                    let cd_ok = !params.use_dimer
                        || cross.first().map(|c| c.dg).unwrap_or(0.0) >= params.max_cross_dimer_dg;
                    if !cd_ok {
                        continue;
                    }
                    let prod_seq = &template_dna[sp.pos_0based..=ap.pos_0based];
                    let prod_tm = calc_product_tm(prod_seq, prefs);
                    let ta_opt = calc_ta_opt(sp.tm, ap.tm, prod_tm);
                    let rating = calc_pair_rating(
                        sp.rating,
                        ap.rating,
                        sp.tm,
                        ap.tm,
                        &cross,
                        &prefs.rating_weights,
                    );
                    pairs.push(PrimerPairAnalysis {
                        sense: sp.clone(),
                        antisense: ap.clone(),
                        product_length: prod_len,
                        product_tm: prod_tm,
                        ta_opt,
                        cross_dimers: cross,
                        pair_rating: rating,
                        marked: false,
                    });
                }
            }
            pairs.sort_by(|a, b| {
                b.pair_rating
                    .partial_cmp(&a.pair_rating)
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            pairs.truncate(max_pairs);
        }

        let got_hits = if make_pairs {
            !pairs.is_empty()
        } else {
            !sense_list.is_empty() || !anti_list.is_empty()
        };

        if let Ok(mut p) = progress.lock() {
            p.sense_found = sense_list.len();
            p.antisense_found = anti_list.len();
            p.pairs_found = pairs.len();
        }

        if got_hits || criteria.search_mode == SearchMode::Manual {
            if let Ok(mut p) = progress.lock() {
                p.running = false;
                p.finished = true;
                p.cancelled = cancel.load(Ordering::Relaxed);
                p.status = if p.cancelled {
                    "Search aborted.".to_string()
                } else {
                    format!("Search Complete ({} stringency).", strg.label())
                };
            }
            return SearchResults {
                sense_primers: sense_list,
                antisense_primers: anti_list,
                pairs,
                used_stringency: Some(strg),
            };
        }
    }

    if let Ok(mut p) = progress.lock() {
        p.running = false;
        p.finished = true;
        p.cancelled = cancel.load(Ordering::Relaxed);
        p.status = if p.cancelled {
            "Search aborted.".to_string()
        } else {
            "No primers found. Try relaxing criteria or extending range.".to_string()
        };
    }
    SearchResults::default()
}
