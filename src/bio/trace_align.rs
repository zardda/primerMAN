//! Pure-Rust Sanger `.ab1` chromatogram vs reference sequence alignment engine.
//!
//! Features:
//! - Automatic forward vs reverse-complement orientation with exact peak/channel reversal
//! - K-mer diagonal window selection for long reference sequences
//! - Semi-global Gotoh affine-gap alignment (free leading/trailing gaps on reference)
//! - Heterozygous double-peak detection directly from 4-channel fluorescence traces
//! - Amino acid change annotation across reading frames +1/+2/+3
//! - CSV & TXT variant/diff report exporters

use crate::genome_browser::Ab1Trace;
use crate::model::codon::CodonTable;
use crate::model::iupac::{aa_info, complement_base, reverse_complement, sanitize_dna};
use std::collections::HashMap;

const SCORE_MATCH: i32 = 2;
const SCORE_MISMATCH: i32 = -3;
const SCORE_AMBIG: i32 = 0;
const GAP_OPEN: i32 = -5;
const GAP_EXTEND: i32 = -1;
const NEG_INF: i32 = i32::MIN / 4;

const LONG_REF_THRESHOLD: usize = 2200;
const KMER_PRIMARY: usize = 10;
const KMER_FALLBACK: usize = 7;
const WINDOW_PAD_BP: usize = 160;
const MAX_DP_CELLS: usize = 6_000_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TraceDiffKind {
    Mismatch,
    Insertion,
    Deletion,
    HetDoublePeak,
}

impl TraceDiffKind {
    pub fn label(self, zh: bool) -> &'static str {
        match (self, zh) {
            (TraceDiffKind::Mismatch, true) => "错配/SNP",
            (TraceDiffKind::Mismatch, false) => "Mismatch",
            (TraceDiffKind::Insertion, true) => "插入",
            (TraceDiffKind::Insertion, false) => "Insertion",
            (TraceDiffKind::Deletion, true) => "缺失",
            (TraceDiffKind::Deletion, false) => "Deletion",
            (TraceDiffKind::HetDoublePeak, true) => "杂合双峰",
            (TraceDiffKind::HetDoublePeak, false) => "Het Peak",
        }
    }

    pub fn code(self) -> &'static str {
        match self {
            TraceDiffKind::Mismatch => "SNP",
            TraceDiffKind::Insertion => "INS",
            TraceDiffKind::Deletion => "DEL",
            TraceDiffKind::HetDoublePeak => "HET",
        }
    }
}

#[derive(Debug, Clone)]
pub struct HetPeakInfo {
    pub read_idx: usize,
    pub primary_base: char,
    pub secondary_base: char,
    pub ratio: f32,
}

#[derive(Debug, Clone)]
pub struct TraceDiff {
    pub trace_name: String,
    /// 1-based reference position (for insertions, the base immediately before the insertion).
    pub ref_pos_1: usize,
    /// 1-based read position inside `oriented_trace.bases` (`None` for deletions).
    pub read_pos_1: Option<usize>,
    pub kind: TraceDiffKind,
    pub ref_base: String,
    pub read_base: String,
    pub quality: Option<u8>,
    pub het_secondary: Option<(char, f32)>,
    pub aa_change: Option<String>,
}

#[derive(Debug, Clone)]
pub struct AlignedTrace {
    pub id: u64,
    pub name: String,
    pub visible: bool,
    pub is_reverse: bool,
    pub oriented_trace: Ab1Trace,
    /// 1-based inclusive start coordinate on full reference.
    pub ref_start_1: usize,
    /// 1-based inclusive end coordinate on full reference.
    pub ref_end_1: usize,
    pub score: i32,
    pub identity_pct: f32,
    pub matches: usize,
    pub aligned_len: usize,
    pub avg_quality: f32,
    /// Indexed by `ref_pos_1 - ref_start_1`; `Some(read_idx_0)` for aligned base, `None` for deletion.
    pub ref_to_read: Vec<Option<usize>>,
    /// Map from 1-based reference coordinate immediately before an insertion to 0-based read indices.
    /// An insertion before `ref_start_1` is keyed by `ref_start_1.saturating_sub(1)`.
    pub insertions_after: HashMap<usize, Vec<usize>>,
    /// Map from 0-based read index to heterozygous double-peak info.
    pub het_peaks: HashMap<usize, HetPeakInfo>,
    pub diffs: Vec<TraceDiff>,
}

/// Orient an `.ab1` trace for forward (`revcomp = false`) or reverse-complement (`revcomp = true`) alignment.
///
/// Reverses every fluorescence channel, complements `base_order`, reverse-complements base calls,
/// inverts & reverses `peak_locs` relative to `n_samples - 1`, and reverses `qualities`.
pub fn orient_ab1_trace(trace: &Ab1Trace, revcomp: bool) -> Ab1Trace {
    if !revcomp {
        return trace.clone();
    }

    let n_samples = trace.channels.iter().map(|c| c.len()).max().unwrap_or(0);
    let max_idx = n_samples.saturating_sub(1);

    let base_order = [
        complement_base(trace.base_order[0]),
        complement_base(trace.base_order[1]),
        complement_base(trace.base_order[2]),
        complement_base(trace.base_order[3]),
    ];

    let channels = [
        trace.channels[0].iter().rev().copied().collect(),
        trace.channels[1].iter().rev().copied().collect(),
        trace.channels[2].iter().rev().copied().collect(),
        trace.channels[3].iter().rev().copied().collect(),
    ];

    let bases = reverse_complement(&trace.bases);

    let peak_locs = trace
        .peak_locs
        .iter()
        .rev()
        .map(|&loc| {
            if n_samples == 0 {
                0
            } else {
                let clamped = (loc as usize).min(max_idx);
                (max_idx - clamped) as u16
            }
        })
        .collect();

    let qualities = trace.qualities.iter().rev().copied().collect();

    Ab1Trace {
        name: trace.name.clone(),
        base_order,
        channels,
        bases,
        peak_locs,
        qualities,
    }
}

#[inline]
fn subst_score(q: u8, r: u8) -> i32 {
    let qu = q.to_ascii_uppercase();
    let ru = r.to_ascii_uppercase();
    if qu == b'N' || ru == b'N' {
        SCORE_AMBIG
    } else if qu == ru {
        SCORE_MATCH
    } else {
        SCORE_MISMATCH
    }
}

/// Choose a reference window `[start0, end0)` (0-based, end-exclusive) using k-mer diagonal voting.
fn select_reference_window(ref_bytes: &[u8], read_bytes: &[u8]) -> (usize, usize) {
    let ref_len = ref_bytes.len();
    let read_len = read_bytes.len();
    if ref_len <= LONG_REF_THRESHOLD || read_len == 0 {
        return (0, ref_len);
    }

    for k in [KMER_PRIMARY, KMER_FALLBACK] {
        if read_len < k || ref_len < k {
            continue;
        }
        let mut index: HashMap<&[u8], Vec<usize>> = HashMap::new();
        for pos in 0..=(ref_len - k) {
            let kmer = &ref_bytes[pos..pos + k];
            if kmer.contains(&b'N') {
                continue;
            }
            let entry = index.entry(kmer).or_default();
            if entry.len() <= 16 {
                entry.push(pos);
            }
        }

        let mut votes: HashMap<isize, u32> = HashMap::new();
        let step = if read_len > 600 { 2 } else { 1 };
        let mut qpos = 0usize;
        while qpos + k <= read_len {
            let kmer = &read_bytes[qpos..qpos + k];
            if let Some(positions) = index.get(kmer) {
                if positions.len() <= 12 {
                    for &rpos in positions {
                        let diag = rpos as isize - qpos as isize;
                        let bin = diag.div_euclid(32);
                        *votes.entry(bin).or_insert(0) += 1;
                    }
                }
            }
            qpos += step;
        }

        if let Some((&best_bin, &count)) = votes.iter().max_by_key(|&(_, &c)| c) {
            if count >= 2 {
                let diag = best_bin * 32;
                let w_start = (diag - WINDOW_PAD_BP as isize).max(0) as usize;
                let w_end = (diag + read_len as isize + WINDOW_PAD_BP as isize)
                    .max((w_start + 1) as isize)
                    .min(ref_len as isize) as usize;
                return (w_start, w_end);
            }
        }
    }

    // Fallback when no k-mer seeds found: cap window so DP stays responsive.
    let cap = (MAX_DP_CELLS / read_len.max(1)).max(read_len + 128).min(ref_len);
    (0, cap)
}

#[derive(Debug)]
struct SemiGlobalResult {
    score: i32,
    ref_slice_start0: usize,
    /// Alignment columns in 5'→3' order: `(Option<read_idx_0>, Option<ref_slice_idx_0>)`.
    cols: Vec<(Option<usize>, Option<usize>)>,
}

/// Semi-global Gotoh affine-gap DP aligning the entire `read` inside `ref_slice`
/// with free leading and trailing gaps on `ref_slice`.
fn semi_global_align(read: &[u8], ref_slice: &[u8]) -> Result<SemiGlobalResult, String> {
    let n = read.len();
    let m = ref_slice.len();
    if n == 0 || m == 0 {
        return Err("Reference or read sequence is empty.".to_string());
    }
    if (n + 1).saturating_mul(m + 1) > MAX_DP_CELLS {
        return Err(format!(
            "Alignment matrix too large ({} x {}). Please load a shorter reference region.",
            n, m
        ));
    }

    let stride = m + 1;
    let total = (n + 1) * stride;

    // Roll DP rows for speed & low memory; store compact 1-byte traceback codes.
    let mut prev_m = vec![0i32; stride]; // free leading gap on reference
    let mut prev_e = vec![NEG_INF; stride];
    let mut prev_f = vec![NEG_INF; stride];
    let mut cur_m = vec![NEG_INF; stride];
    let mut cur_e = vec![NEG_INF; stride];
    let mut cur_f = vec![NEG_INF; stride];

    // Packed traceback codes: 0 = M, 1 = E (gap in read / ref del), 2 = F (gap in ref / ins).
    let mut tb_m = vec![0u8; total];
    let mut tb_e = vec![0u8; total];
    let mut tb_f = vec![0u8; total];

    for i in 1..=n {
        let row_off = i * stride;
        let q = read[i - 1];

        cur_m[0] = NEG_INF;
        cur_e[0] = NEG_INF;
        cur_f[0] = GAP_OPEN + (i as i32) * GAP_EXTEND;
        tb_f[row_off] = if i == 1 { 0 } else { 2 };

        for j in 1..=m {
            let r = ref_slice[j - 1];
            let s = subst_score(q, r);

            // M[i][j] from (i-1, j-1)
            let mut best_m = prev_m[j - 1];
            let mut from_m = 0u8;
            if prev_e[j - 1] > best_m {
                best_m = prev_e[j - 1];
                from_m = 1;
            }
            if prev_f[j - 1] > best_m {
                best_m = prev_f[j - 1];
                from_m = 2;
            }
            cur_m[j] = if best_m <= NEG_INF / 2 {
                NEG_INF
            } else {
                best_m + s
            };
            tb_m[row_off + j] = from_m;

            // E[i][j]: gap in read (consumes ref j-1), from (i, j-1)
            let e_open_m = cur_m[j - 1] + GAP_OPEN + GAP_EXTEND;
            let e_ext = cur_e[j - 1] + GAP_EXTEND;
            let e_open_f = cur_f[j - 1] + GAP_OPEN + GAP_EXTEND;
            let mut best_e = e_open_m;
            let mut from_e = 0u8;
            if e_ext >= best_e {
                best_e = e_ext;
                from_e = 1;
            }
            if e_open_f > best_e {
                best_e = e_open_f;
                from_e = 2;
            }
            cur_e[j] = best_e;
            tb_e[row_off + j] = from_e;

            // F[i][j]: gap in ref (consumes read i-1), from (i-1, j)
            let f_open_m = prev_m[j] + GAP_OPEN + GAP_EXTEND;
            let f_ext = prev_f[j] + GAP_EXTEND;
            let f_open_e = prev_e[j] + GAP_OPEN + GAP_EXTEND;
            let mut best_f = f_open_m;
            let mut from_f = 0u8;
            if f_ext >= best_f {
                best_f = f_ext;
                from_f = 2;
            }
            if f_open_e > best_f {
                best_f = f_open_e;
                from_f = 1;
            }
            cur_f[j] = best_f;
            tb_f[row_off + j] = from_f;
        }

        std::mem::swap(&mut prev_m, &mut cur_m);
        std::mem::swap(&mut prev_e, &mut cur_e);
        std::mem::swap(&mut prev_f, &mut cur_f);
    }

    // Free trailing gap on reference: best cell on final row i = n.
    let mut best_score = NEG_INF;
    let mut best_j = m;
    let mut best_state = 0u8;
    for j in 0..=m {
        if prev_m[j] > best_score {
            best_score = prev_m[j];
            best_j = j;
            best_state = 0;
        }
        if prev_e[j] > best_score {
            best_score = prev_e[j];
            best_j = j;
            best_state = 1;
        }
        if prev_f[j] > best_score {
            best_score = prev_f[j];
            best_j = j;
            best_state = 2;
        }
    }

    let mut i = n;
    let mut j = best_j;
    let mut state = best_state;
    let mut cols_rev = Vec::with_capacity(n + 32);

    while i > 0 {
        let idx = i * stride + j;
        match state {
            0 => {
                if j == 0 {
                    // Safety guard
                    cols_rev.push((Some(i - 1), None));
                    i -= 1;
                    state = 2;
                    continue;
                }
                let prev = tb_m[idx];
                cols_rev.push((Some(i - 1), Some(j - 1)));
                i -= 1;
                j -= 1;
                state = prev;
            }
            1 => {
                if j == 0 {
                    cols_rev.push((Some(i - 1), None));
                    i -= 1;
                    state = 2;
                    continue;
                }
                let prev = tb_e[idx];
                cols_rev.push((None, Some(j - 1)));
                j -= 1;
                state = prev;
            }
            _ => {
                let prev = tb_f[idx];
                cols_rev.push((Some(i - 1), None));
                i -= 1;
                state = prev;
            }
        }
    }

    cols_rev.reverse();
    let ref_slice_start0 = j;

    Ok(SemiGlobalResult {
        score: best_score,
        ref_slice_start0,
        cols: cols_rev,
    })
}

fn detect_het_peaks(trace: &Ab1Trace, het_ratio_threshold: f32) -> HashMap<usize, HetPeakInfo> {
    let mut out = HashMap::new();
    let global_max = trace
        .channels
        .iter()
        .flat_map(|c| c.iter().copied())
        .max()
        .unwrap_or(0) as f32;
    if global_max <= 0.0 {
        return out;
    }
    let min_primary = 0.05 * global_max;
    let threshold = het_ratio_threshold.clamp(0.05, 0.99);

    for (bi, &peak_u16) in trace.peak_locs.iter().enumerate() {
        let peak = peak_u16 as usize;
        let mut vals = [
            (trace.base_order[0].to_ascii_uppercase(), 0.0_f32),
            (trace.base_order[1].to_ascii_uppercase(), 0.0_f32),
            (trace.base_order[2].to_ascii_uppercase(), 0.0_f32),
            (trace.base_order[3].to_ascii_uppercase(), 0.0_f32),
        ];
        for ch in 0..4 {
            let samples = &trace.channels[ch];
            if samples.is_empty() {
                continue;
            }
            let lo = peak.saturating_sub(2).min(samples.len() - 1);
            let hi = (peak + 2).min(samples.len() - 1);
            let mut max_v = 0u16;
            for &v in &samples[lo..=hi] {
                if v > max_v {
                    max_v = v;
                }
            }
            vals[ch].1 = max_v as f32;
        }

        vals.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal));
        let (p_base, p_val) = vals[0];
        let (s_base, s_val) = vals[1];
        if p_val >= min_primary && p_val > 0.0 && s_base != p_base {
            let ratio = s_val / p_val;
            if ratio >= threshold {
                out.insert(
                    bi,
                    HetPeakInfo {
                        read_idx: bi,
                        primary_base: p_base,
                        secondary_base: s_base,
                        ratio,
                    },
                );
            }
        }
    }

    out
}

fn aa_three_or_char(aa: char) -> String {
    if aa == '*' {
        "*".to_string()
    } else if let Some(info) = aa_info(aa) {
        info.three.to_string()
    } else {
        aa.to_string()
    }
}

fn annotate_aa_change(
    ref_bytes: &[u8],
    ref_pos_1: usize,
    alt_base: char,
    translation_frame: Option<usize>,
    codon_table: &CodonTable,
) -> Option<String> {
    let frame = translation_frame?;
    if !(1..=3).contains(&frame) || ref_pos_1 == 0 {
        return None;
    }
    let f0 = frame - 1;
    let r0 = ref_pos_1 - 1;
    if r0 < f0 {
        return None;
    }
    let codon_idx0 = (r0 - f0) / 3;
    let pos_in_codon = (r0 - f0) % 3;
    let codon_start = f0 + codon_idx0 * 3;
    if codon_start + 3 > ref_bytes.len() {
        return None;
    }
    let ref_c = [
        ref_bytes[codon_start].to_ascii_uppercase(),
        ref_bytes[codon_start + 1].to_ascii_uppercase(),
        ref_bytes[codon_start + 2].to_ascii_uppercase(),
    ];
    let mut alt_c = ref_c;
    alt_c[pos_in_codon] = alt_base.to_ascii_uppercase() as u8;

    let ref_str = std::str::from_utf8(&ref_c).ok()?;
    let alt_str = std::str::from_utf8(&alt_c).ok()?;
    let ref_aa = codon_table.lookup_codon(ref_str);
    let alt_aa = codon_table.lookup_codon(alt_str);
    let aa_pos_1 = codon_idx0 + 1;
    let ref_lbl = aa_three_or_char(ref_aa);
    let alt_lbl = aa_three_or_char(alt_aa);

    if ref_aa == alt_aa {
        Some(format!("p.{}{}= ({}→{}, silent)", ref_lbl, aa_pos_1, ref_str, alt_str))
    } else {
        Some(format!("p.{}{}{} ({}→{})", ref_lbl, aa_pos_1, alt_lbl, ref_str, alt_str))
    }
}

/// Align an `.ab1` chromatogram against a reference DNA sequence, automatically selecting
/// the higher-scoring orientation (forward or reverse-complement).
pub fn align_ab1_to_reference(
    id: u64,
    trace: &Ab1Trace,
    ref_seq_raw: &str,
    het_ratio_threshold: f32,
    translation_frame: Option<usize>,
    codon_table: &CodonTable,
) -> Result<AlignedTrace, String> {
    let ref_clean = sanitize_dna(ref_seq_raw);
    if ref_clean.is_empty() {
        return Err("Reference DNA sequence is empty.".to_string());
    }
    let ref_bytes = ref_clean.as_bytes();

    let fwd_trace = orient_ab1_trace(trace, false);
    let rev_trace = orient_ab1_trace(trace, true);

    let fwd_read = sanitize_dna(&fwd_trace.bases);
    let rev_read = sanitize_dna(&rev_trace.bases);
    if fwd_read.is_empty() {
        return Err(format!("Trace '{}' contains no valid DNA base calls.", trace.name));
    }

    let (fw_s, fw_e) = select_reference_window(ref_bytes, fwd_read.as_bytes());
    let (rv_s, rv_e) = select_reference_window(ref_bytes, rev_read.as_bytes());

    let fw_res = semi_global_align(fwd_read.as_bytes(), &ref_bytes[fw_s..fw_e])?;
    let rv_res = semi_global_align(rev_read.as_bytes(), &ref_bytes[rv_s..rv_e])?;

    let (is_reverse, oriented_trace, read_str, win_start0, aln) = if rv_res.score > fw_res.score {
        (true, rev_trace, rev_read, rv_s, rv_res)
    } else {
        (false, fwd_trace, fwd_read, fw_s, fw_res)
    };

    let read_bytes = read_str.as_bytes();
    let het_peaks = detect_het_peaks(&oriented_trace, het_ratio_threshold);

    let avg_quality = if oriented_trace.qualities.is_empty() {
        0.0
    } else {
        let sum: u64 = oriented_trace.qualities.iter().map(|&q| q as u64).sum();
        sum as f32 / oriented_trace.qualities.len() as f32
    };

    // Determine exact 1-based reference span covered by aligned reference positions.
    let first_ref0 = aln
        .cols
        .iter()
        .find_map(|&(_, r)| r.map(|off| win_start0 + off))
        .unwrap_or(win_start0 + aln.ref_slice_start0);
    let last_ref0 = aln
        .cols
        .iter()
        .rev()
        .find_map(|&(_, r)| r.map(|off| win_start0 + off))
        .unwrap_or(first_ref0);

    let ref_start_1 = (first_ref0 + 1).min(ref_bytes.len());
    let ref_end_1 = (last_ref0 + 1).max(ref_start_1).min(ref_bytes.len());
    let span_len = ref_end_1.saturating_sub(ref_start_1) + 1;

    let mut ref_to_read: Vec<Option<usize>> = vec![None; span_len];
    let mut insertions_after: HashMap<usize, Vec<usize>> = HashMap::new();
    let mut diffs: Vec<TraceDiff> = Vec::new();

    let mut matches = 0usize;
    let mut aligned_len = 0usize;
    let mut last_ref_pos_1 = ref_start_1.saturating_sub(1);

    for (q_opt, r_opt) in &aln.cols {
        match (*q_opt, *r_opt) {
            (Some(qi), Some(rj)) => {
                let ref_pos_1 = win_start0 + rj + 1;
                last_ref_pos_1 = ref_pos_1;
                if ref_pos_1 >= ref_start_1 && ref_pos_1 <= ref_end_1 {
                    ref_to_read[ref_pos_1 - ref_start_1] = Some(qi);
                }
                let r_ch = ref_bytes[win_start0 + rj].to_ascii_uppercase() as char;
                let q_ch = read_bytes[qi].to_ascii_uppercase() as char;
                let qual = oriented_trace.qualities.get(qi).copied();
                aligned_len += 1;

                if q_ch == r_ch {
                    matches += 1;
                    // Check for heterozygous double peak even when the primary called base matches ref.
                    if let Some(het) = het_peaks.get(&qi) {
                        let alt_ch = if het.secondary_base == r_ch {
                            het.primary_base
                        } else {
                            het.secondary_base
                        };
                        let aa = annotate_aa_change(ref_bytes, ref_pos_1, alt_ch, translation_frame, codon_table);
                        diffs.push(TraceDiff {
                            trace_name: oriented_trace.name.clone(),
                            ref_pos_1,
                            read_pos_1: Some(qi + 1),
                            kind: TraceDiffKind::HetDoublePeak,
                            ref_base: r_ch.to_string(),
                            read_base: format!("{}/{}", het.primary_base, het.secondary_base),
                            quality: qual,
                            het_secondary: Some((alt_ch, het.ratio)),
                            aa_change: aa,
                        });
                    }
                } else {
                    let het_secondary = het_peaks.get(&qi).map(|h| {
                        let sec = if h.primary_base == q_ch {
                            h.secondary_base
                        } else {
                            h.primary_base
                        };
                        (sec, h.ratio)
                    });
                    let aa = annotate_aa_change(ref_bytes, ref_pos_1, q_ch, translation_frame, codon_table);
                    diffs.push(TraceDiff {
                        trace_name: oriented_trace.name.clone(),
                        ref_pos_1,
                        read_pos_1: Some(qi + 1),
                        kind: TraceDiffKind::Mismatch,
                        ref_base: r_ch.to_string(),
                        read_base: q_ch.to_string(),
                        quality: qual,
                        het_secondary,
                        aa_change: aa,
                    });
                }
            }
            (None, Some(rj)) => {
                let ref_pos_1 = win_start0 + rj + 1;
                last_ref_pos_1 = ref_pos_1;
                let r_ch = ref_bytes[win_start0 + rj].to_ascii_uppercase() as char;
                aligned_len += 1;
                let aa = translation_frame.map(|_| "frameshift/del".to_string());
                diffs.push(TraceDiff {
                    trace_name: oriented_trace.name.clone(),
                    ref_pos_1,
                    read_pos_1: None,
                    kind: TraceDiffKind::Deletion,
                    ref_base: r_ch.to_string(),
                    read_base: "-".to_string(),
                    quality: None,
                    het_secondary: None,
                    aa_change: aa,
                });
            }
            (Some(qi), None) => {
                aligned_len += 1;
                insertions_after
                    .entry(last_ref_pos_1)
                    .or_default()
                    .push(qi);
            }
            (None, None) => {}
        }
    }

    // Emit grouped insertion events in coordinate order.
    let mut ins_keys: Vec<usize> = insertions_after.keys().copied().collect();
    ins_keys.sort();
    for anchor_pos in ins_keys {
        if let Some(q_indices) = insertions_after.get(&anchor_pos) {
            if q_indices.is_empty() {
                continue;
            }
            let seq: String = q_indices
                .iter()
                .filter_map(|&qi| read_bytes.get(qi).map(|&b| b as char))
                .collect();
            let qual_opt = q_indices
                .iter()
                .filter_map(|&qi| oriented_trace.qualities.get(qi).copied())
                .min();
            let aa = translation_frame.map(|_| {
                if seq.len() % 3 == 0 {
                    format!("in-frame ins (+{} aa)", seq.len() / 3)
                } else {
                    "frameshift/ins".to_string()
                }
            });
            diffs.push(TraceDiff {
                trace_name: oriented_trace.name.clone(),
                ref_pos_1: anchor_pos.max(1),
                read_pos_1: Some(q_indices[0] + 1),
                kind: TraceDiffKind::Insertion,
                ref_base: "-".to_string(),
                read_base: format!("+{}", seq),
                quality: qual_opt,
                het_secondary: None,
                aa_change: aa,
            });
        }
    }

    diffs.sort_by_key(|d| {
        let kind_rank = match d.kind {
            TraceDiffKind::Mismatch => 0,
            TraceDiffKind::Deletion => 1,
            TraceDiffKind::HetDoublePeak => 2,
            TraceDiffKind::Insertion => 3,
        };
        (d.ref_pos_1, kind_rank, d.read_pos_1.unwrap_or(0))
    });

    let identity_pct = if aligned_len == 0 {
        0.0
    } else {
        (matches as f32 / aligned_len as f32) * 100.0
    };

    Ok(AlignedTrace {
        id,
        name: oriented_trace.name.clone(),
        visible: true,
        is_reverse,
        oriented_trace,
        ref_start_1,
        ref_end_1,
        score: aln.score,
        identity_pct,
        matches,
        aligned_len,
        avg_quality,
        ref_to_read,
        insertions_after,
        het_peaks,
        diffs,
    })
}

fn csv_escape(s: &str) -> String {
    if s.contains(',') || s.contains('"') || s.contains('\n') || s.contains('\r') {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

/// Export aligned trace differences as UTF-8 CSV.
pub fn format_diff_report_csv(ref_name: &str, traces: &[AlignedTrace]) -> String {
    let mut out = String::from(
        "Reference,Trace,Orientation,Type,RefPos,ReadPos,RefBase,ReadBase,Quality,HetSecondary,AAChange\n",
    );
    for t in traces {
        let orient = if t.is_reverse { "RC(-)" } else { "FWD(+)" };
        for d in &t.diffs {
            let read_pos = d
                .read_pos_1
                .map(|p| p.to_string())
                .unwrap_or_default();
            let qual = d.quality.map(|q| q.to_string()).unwrap_or_default();
            let het = d
                .het_secondary
                .map(|(b, r)| format!("{}:{:.0}%", b, r * 100.0))
                .unwrap_or_default();
            let aa = d.aa_change.as_deref().unwrap_or("");
            out.push_str(&format!(
                "{},{},{},{},{},{},{},{},{},{},{}\n",
                csv_escape(ref_name),
                csv_escape(&t.name),
                orient,
                d.kind.code(),
                d.ref_pos_1,
                read_pos,
                csv_escape(&d.ref_base),
                csv_escape(&d.read_base),
                qual,
                csv_escape(&het),
                csv_escape(aa),
            ));
        }
    }
    out
}

/// Export aligned trace differences as a readable plain-text report.
pub fn format_diff_report_txt(ref_name: &str, traces: &[AlignedTrace]) -> String {
    let mut out = format!("primerMAN Trace Alignment Diff Report\nReference: {}\n", ref_name);
    out.push_str("============================================================\n");
    for t in traces {
        let orient = if t.is_reverse { "RC(-)" } else { "FWD(+)" };
        out.push_str(&format!(
            "\nTrace: {} [{}] | Range: {}-{} | Identity: {:.2}% ({}/{}) | AvgQ: {:.1} | Diffs: {}\n",
            t.name,
            orient,
            t.ref_start_1,
            t.ref_end_1,
            t.identity_pct,
            t.matches,
            t.aligned_len,
            t.avg_quality,
            t.diffs.len()
        ));
        if t.diffs.is_empty() {
            out.push_str("  (No differences detected)\n");
            continue;
        }
        for d in &t.diffs {
            let rp = d
                .read_pos_1
                .map(|p| p.to_string())
                .unwrap_or_else(|| "-".to_string());
            let q = d
                .quality
                .map(|v| format!("Q{}", v))
                .unwrap_or_else(|| "-".to_string());
            let het = d
                .het_secondary
                .map(|(b, r)| format!(" het={}({:.0}%)", b, r * 100.0))
                .unwrap_or_default();
            let aa = d
                .aa_change
                .as_deref()
                .map(|s| format!(" {}", s))
                .unwrap_or_default();
            out.push_str(&format!(
                "  [{:>3}] ref:{} read:{}  {} -> {}  ({}){}{}\n",
                d.kind.code(),
                d.ref_pos_1,
                rp,
                d.ref_base,
                d.read_base,
                q,
                het,
                aa
            ));
        }
    }
    out
}
