use crate::model::iupac::pattern_matches;
use crate::model::sequence::{AlignedEntry, AlignmentData, SeqType};
use serde::{Deserialize, Serialize};
use std::path::Path;
use std::process::Command;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum AlignSpeed {
    SlowAccurate,
    FastApproximate,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AlignParams {
    pub speed: AlignSpeed,
    pub pairwise_gap_open: f32,
    pub pairwise_gap_extend: f32,
    pub k_tuple: usize,
    pub top_diagonals: usize,
    pub window_size: usize,
    pub multi_gap_open: f32,
    pub multi_gap_extend: f32,
    pub delay_divergent_pct: f32,
    pub transition_weight: f32,
    pub dna_matrix: String,
    pub protein_matrix: String,
    pub prefer_external_clustalw: bool,
}

impl Default for AlignParams {
    fn default() -> Self {
        Self {
            speed: AlignSpeed::SlowAccurate,
            pairwise_gap_open: 10.0,
            pairwise_gap_extend: 0.2,
            k_tuple: 2,
            top_diagonals: 5,
            window_size: 5,
            multi_gap_open: 10.0,
            multi_gap_extend: 0.2,
            delay_divergent_pct: 30.0,
            transition_weight: 0.5,
            dna_matrix: "IUB".to_string(),
            protein_matrix: "BLOSUM".to_string(),
            prefer_external_clustalw: false,
        }
    }
}

fn is_transition(a: u8, b: u8) -> bool {
    matches!(
        (a.to_ascii_uppercase(), b.to_ascii_uppercase()),
        (b'A', b'G') | (b'G', b'A') | (b'C', b'T') | (b'T', b'C')
    )
}

fn score_pair_char(a: u8, b: u8, seq_type: SeqType, transition_weight: f32) -> f32 {
    let ua = a.to_ascii_uppercase();
    let ub = b.to_ascii_uppercase();
    if ua == b'-' && ub == b'-' {
        return 0.0;
    }
    if ua == b'-' || ub == b'-' {
        return -1.0;
    }
    if seq_type == SeqType::Protein {
        if ua == ub {
            4.0
        } else {
            -2.0
        }
    } else if ua == ub {
        5.0
    } else if pattern_matches(ua, ub) {
        2.0
    } else if is_transition(ua, ub) {
        -4.0 + 4.0 * transition_weight.clamp(0.0, 1.0)
    } else {
        -4.0
    }
}

/// Pairwise global Needleman-Wunsch profile alignment between two equal-length profiles.
fn align_profiles(
    prof_a: &[String],
    prof_b: &[String],
    seq_type: SeqType,
    params: &AlignParams,
) -> (Vec<String>, Vec<String>, f32) {
    let m = prof_a.first().map(|s| s.len()).unwrap_or(0);
    let n = prof_b.first().map(|s| s.len()).unwrap_or(0);
    if m == 0 || n == 0 {
        return (prof_a.to_vec(), prof_b.to_vec(), 0.0);
    }

    let gap_open = params.multi_gap_open.max(0.5);
    let gap_ext = params.multi_gap_extend.max(0.1);
    let cols = n + 1;
    let rows = m + 1;
    let size = rows * cols;

    // 3-state traceback: 0=diag, 1=up (gap in B), 2=left (gap in A)
    let mut dp = vec![f32::NEG_INFINITY; size];
    let mut tb = vec![0u8; size];
    dp[0] = 0.0;

    // Free terminal gaps? Mild extension penalty keeps alignments tight.
    for i in 1..=m {
        dp[i * cols] = -(gap_ext * i as f32);
        tb[i * cols] = 1;
    }
    for j in 1..=n {
        dp[j] = -(gap_ext * j as f32);
        tb[j] = 2;
    }

    for i in 1..=m {
        for j in 1..=n {
            // Average column-column score
            let mut sum = 0.0f32;
            let mut pairs = 0usize;
            for sa in prof_a {
                let ca = sa.as_bytes()[i - 1];
                for sb in prof_b {
                    let cb = sb.as_bytes()[j - 1];
                    sum += score_pair_char(ca, cb, seq_type, params.transition_weight);
                    pairs += 1;
                }
            }
            let sub = if pairs > 0 { sum / pairs as f32 } else { 0.0 };

            let idx = i * cols + j;
            let diag = dp[(i - 1) * cols + (j - 1)] + sub;
            let up_open = if tb[(i - 1) * cols + j] == 1 {
                gap_ext
            } else {
                gap_open
            };
            let left_open = if tb[i * cols + (j - 1)] == 2 {
                gap_ext
            } else {
                gap_open
            };
            let up = dp[(i - 1) * cols + j] - up_open;
            let left = dp[i * cols + (j - 1)] - left_open;

            if diag >= up && diag >= left {
                dp[idx] = diag;
                tb[idx] = 0;
            } else if up >= left {
                dp[idx] = up;
                tb[idx] = 1;
            } else {
                dp[idx] = left;
                tb[idx] = 2;
            }
        }
    }

    let score = dp[m * cols + n];
    let mut out_a: Vec<Vec<u8>> = (0..prof_a.len()).map(|_| Vec::new()).collect();
    let mut out_b: Vec<Vec<u8>> = (0..prof_b.len()).map(|_| Vec::new()).collect();

    let mut i = m;
    let mut j = n;
    while i > 0 || j > 0 {
        let dir = tb[i * cols + j];
        if i > 0 && j > 0 && dir == 0 {
            for (k, s) in prof_a.iter().enumerate() {
                out_a[k].push(s.as_bytes()[i - 1]);
            }
            for (k, s) in prof_b.iter().enumerate() {
                out_b[k].push(s.as_bytes()[j - 1]);
            }
            i -= 1;
            j -= 1;
        } else if i > 0 && (j == 0 || dir == 1) {
            for (k, s) in prof_a.iter().enumerate() {
                out_a[k].push(s.as_bytes()[i - 1]);
            }
            for k in 0..prof_b.len() {
                out_b[k].push(b'-');
            }
            i -= 1;
        } else {
            for k in 0..prof_a.len() {
                out_a[k].push(b'-');
            }
            for (k, s) in prof_b.iter().enumerate() {
                out_b[k].push(s.as_bytes()[j - 1]);
            }
            j -= 1;
        }
    }

    let fin_a = out_a
        .into_iter()
        .map(|mut v| {
            v.reverse();
            String::from_utf8_lossy(&v).to_string()
        })
        .collect();
    let fin_b = out_b
        .into_iter()
        .map(|mut v| {
            v.reverse();
            String::from_utf8_lossy(&v).to_string()
        })
        .collect();
    (fin_a, fin_b, score)
}

/// Pairwise similarity (0..=1) via aligned identities or fast k-tuple Jaccard.
fn pairwise_similarity(a: &str, b: &str, seq_type: SeqType, params: &AlignParams) -> f32 {
    if params.speed == AlignSpeed::FastApproximate {
        let k = params.k_tuple.clamp(1, 5);
        if a.len() < k || b.len() < k {
            return 0.0;
        }
        let sa: std::collections::HashSet<&[u8]> = a.as_bytes().windows(k).collect();
        let sb: std::collections::HashSet<&[u8]> = b.as_bytes().windows(k).collect();
        let inter = sa.intersection(&sb).count();
        let union = sa.union(&sb).count().max(1);
        return inter as f32 / union as f32;
    }
    let (aa, ab, _) = align_profiles(&[a.to_string()], &[b.to_string()], seq_type, params);
    let ba = aa[0].as_bytes();
    let bb = ab[0].as_bytes();
    let len = ba.len().min(bb.len());
    if len == 0 {
        return 0.0;
    }
    let mut matches = 0usize;
    let mut aligned = 0usize;
    for i in 0..len {
        if ba[i] != b'-' && bb[i] != b'-' {
            aligned += 1;
            if ba[i].eq_ignore_ascii_case(&bb[i]) {
                matches += 1;
            }
        }
    }
    if aligned == 0 {
        0.0
    } else {
        matches as f32 / aligned as f32
    }
}

/// Run progressive multiple sequence alignment (pure Rust, or optional external `Clustalw.exe`).
pub fn run_multiple_alignment(
    sequences: &[(String, String)],
    seq_type: SeqType,
    params: &AlignParams,
    data_dir: &str,
) -> Result<(AlignmentData, f32), String> {
    if sequences.len() < 2 {
        return Err("Select at least 2 sequences to perform alignment.".to_string());
    }
    for (name, seq) in sequences {
        if seq.is_empty() {
            return Err(format!("Sequence '{}' is empty.", name));
        }
    }

    // Optional external ClustalW execution
    if params.prefer_external_clustalw && !data_dir.is_empty() {
        let exe = Path::new(data_dir).join("Clustalw.exe");
        if exe.exists() {
            if let Ok(res) = run_external_clustalw(&exe, sequences, params) {
                return Ok(res);
            }
        }
    }

    // Pure-Rust progressive profile-profile alignment using UPGMA-like greedy closest pair merging
    let mut clusters: Vec<(Vec<String>, Vec<String>)> = sequences
        .iter()
        .map(|(n, s)| (vec![n.clone()], vec![s.to_ascii_uppercase()]))
        .collect();

    let mut total_score = 0.0f32;
    while clusters.len() > 1 {
        let mut best_i = 0usize;
        let mut best_j = 1usize;
        let mut best_sim = f32::NEG_INFINITY;
        for i in 0..clusters.len() {
            for j in i + 1..clusters.len() {
                let sim = pairwise_similarity(
                    &clusters[i].1[0],
                    &clusters[j].1[0],
                    seq_type,
                    params,
                );
                if sim > best_sim {
                    best_sim = sim;
                    best_i = i;
                    best_j = j;
                }
            }
        }
        let mut ci = clusters.remove(best_i);
        let cj = clusters.remove(best_j - 1);
        let (aligned_i, aligned_j, sc) = align_profiles(&ci.1, &cj.1, seq_type, params);
        total_score += sc;
        ci.0.extend(cj.0);
        let mut merged_seqs = aligned_i;
        merged_seqs.extend(aligned_j);
        clusters.push((ci.0, merged_seqs));
    }

    let (names, seqs) = clusters.pop().unwrap();
    let entries: Vec<AlignedEntry> = names
        .into_iter()
        .zip(seqs)
        .map(|(name, seq)| AlignedEntry { name, seq })
        .collect();
    let mut data = AlignmentData {
        entries,
        bias_index: 0,
        show_minority: false,
    };
    data.normalize_lengths();
    Ok((data, total_score))
}

fn run_external_clustalw(
    exe: &Path,
    sequences: &[(String, String)],
    params: &AlignParams,
) -> Result<(AlignmentData, f32), String> {
    let tmp_dir = std::env::temp_dir().join("primerman_align");
    std::fs::create_dir_all(&tmp_dir).map_err(|e| e.to_string())?;
    let in_file = tmp_dir.join("input.fasta");
    let out_file = tmp_dir.join("input.aln");
    let mut fasta = String::new();
    for (name, seq) in sequences {
        let safe_name: String = name
            .chars()
            .map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' })
            .take(24)
            .collect();
        fasta.push_str(&format!(">{}\n{}\n", safe_name, seq));
    }
    std::fs::write(&in_file, fasta).map_err(|e| e.to_string())?;

    let mut cmd = Command::new(exe);
    cmd.arg(format!("/INFILE={}", in_file.display()))
        .arg(format!("/OUTFILE={}", out_file.display()))
        .arg("/ALIGN")
        .arg(format!("/GAPOPEN={:.1}", params.multi_gap_open))
        .arg(format!("/GAPEXT={:.2}", params.multi_gap_extend));
    if params.speed == AlignSpeed::FastApproximate {
        cmd.arg("/QUICKTREE")
            .arg(format!("/KTUPLE={}", params.k_tuple))
            .arg(format!("/TOPDIAGS={}", params.top_diagonals))
            .arg(format!("/WINDOW={}", params.window_size));
    }
    let status = cmd.status().map_err(|e| e.to_string())?;
    if !status.success() {
        return Err("Clustalw.exe exited with non-zero status".to_string());
    }
    let text = std::fs::read_to_string(&out_file).map_err(|e| e.to_string())?;
    let _ = std::fs::remove_file(&in_file);
    let _ = std::fs::remove_file(&out_file);
    let data = crate::bio::io::parse_clustal_aln(&text)?;
    Ok((data, 0.0))
}
