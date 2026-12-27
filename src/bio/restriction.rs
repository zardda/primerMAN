use crate::model::enzyme::RestrictionEnzyme;
use crate::model::iupac::{pattern_matches, reverse_complement, seq_number_at};

pub const MAX_DISPLAYED_CUT_SITES: usize = 50;

#[derive(Debug, Clone)]
pub struct CutSite {
    pub pos_0based: usize,
    pub seq_no: i32,
    pub cut_pos_seq_no: i32,
    pub strand_sense: bool,
    pub matched_seq: String,
}

#[derive(Debug, Clone)]
pub struct EnzymeHit {
    pub enzyme: RestrictionEnzyme,
    pub sites: Vec<CutSite>,
    pub truncated_at_50: bool,
}

#[derive(Debug, Clone, Default)]
pub struct RestrictionAnalysisResult {
    pub hits: Vec<EnzymeHit>,
    pub non_cutters: Vec<RestrictionEnzyme>,
}

/// Scan DNA sequence for all selected restriction enzymes (Appendix D limit: 50 sites displayed per enzyme).
pub fn analyze_restriction_sites(
    dna: &str,
    start_5p: i32,
    enzymes: &[RestrictionEnzyme],
) -> RestrictionAnalysisResult {
    let seq = dna.as_bytes();
    let mut hits = Vec::new();
    let mut non_cutters = Vec::new();

    for enz in enzymes {
        if !enz.selected {
            continue;
        }
        let pat = enz.recognition_seq.as_bytes();
        let plen = pat.len();
        if plen == 0 || plen > seq.len() {
            non_cutters.push(enz.clone());
            continue;
        }
        let rc_pat_str = reverse_complement(&enz.recognition_seq);
        let rc_pat = rc_pat_str.as_bytes();
        let palindromic = enz.is_palindromic();

        let mut sites = Vec::new();
        let mut truncated = false;

        for i in 0..=seq.len() - plen {
            let win = &seq[i..i + plen];
            let match_fwd = win
                .iter()
                .zip(pat.iter())
                .all(|(&sb, &pb)| pattern_matches(sb, pb));
            if match_fwd {
                if sites.len() >= MAX_DISPLAYED_CUT_SITES {
                    truncated = true;
                    break;
                }
                let cut_idx = (i + enz.cut_top).min(seq.len().saturating_sub(1));
                sites.push(CutSite {
                    pos_0based: i,
                    seq_no: seq_number_at(start_5p, i),
                    cut_pos_seq_no: seq_number_at(start_5p, cut_idx),
                    strand_sense: true,
                    matched_seq: String::from_utf8_lossy(win).to_string(),
                });
            }
            if !palindromic {
                let match_rev = win
                    .iter()
                    .zip(rc_pat.iter())
                    .all(|(&sb, &pb)| pattern_matches(sb, pb));
                if match_rev {
                    if sites.len() >= MAX_DISPLAYED_CUT_SITES {
                        truncated = true;
                        break;
                    }
                    let rev_cut = (i + plen.saturating_sub(enz.cut_top)).min(seq.len().saturating_sub(1));
                    sites.push(CutSite {
                        pos_0based: i,
                        seq_no: seq_number_at(start_5p, i),
                        cut_pos_seq_no: seq_number_at(start_5p, rev_cut),
                        strand_sense: false,
                        matched_seq: String::from_utf8_lossy(win).to_string(),
                    });
                }
            }
        }

        if sites.is_empty() {
            non_cutters.push(enz.clone());
        } else {
            hits.push(EnzymeHit {
                enzyme: enz.clone(),
                sites,
                truncated_at_50: truncated,
            });
        }
    }

    hits.sort_by(|a, b| a.enzyme.name.cmp(&b.enzyme.name));
    non_cutters.sort_by(|a, b| a.name.cmp(&b.name));
    RestrictionAnalysisResult { hits, non_cutters }
}
