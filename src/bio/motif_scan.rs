use crate::bio::restriction::MAX_DISPLAYED_CUT_SITES;
use crate::model::iupac::{pattern_matches, reverse_complement, seq_number_at};
use crate::model::motif::BioMotif;

#[derive(Debug, Clone)]
pub struct MotifSite {
    pub pos_0based: usize,
    pub seq_no: i32,
    pub strand_sense: bool,
    pub matched_seq: String,
}

#[derive(Debug, Clone)]
pub struct MotifHit {
    pub motif: BioMotif,
    pub sites: Vec<MotifSite>,
    pub truncated_at_50: bool,
}

#[derive(Debug, Clone, Default)]
pub struct MotifAnalysisResult {
    pub hits: Vec<MotifHit>,
    pub absent: Vec<BioMotif>,
}

/// Scan DNA sequence for all selected biological motifs (Appendix D limit: 50 sites displayed per motif).
pub fn analyze_motifs(dna: &str, start_5p: i32, motifs: &[BioMotif]) -> MotifAnalysisResult {
    let seq = dna.as_bytes();
    let mut hits = Vec::new();
    let mut absent = Vec::new();

    for m in motifs {
        if !m.selected {
            continue;
        }
        let pat = m.pattern.as_bytes();
        let plen = pat.len();
        if plen == 0 || plen > seq.len() {
            absent.push(m.clone());
            continue;
        }
        let rc_pat_str = reverse_complement(&m.pattern);
        let rc_pat = rc_pat_str.as_bytes();
        let palindromic = m.pattern == rc_pat_str;

        let mut sites = Vec::new();
        let mut truncated = false;

        for i in 0..=seq.len() - plen {
            let win = &seq[i..i + plen];
            if win
                .iter()
                .zip(pat.iter())
                .all(|(&sb, &pb)| pattern_matches(sb, pb))
            {
                if sites.len() >= MAX_DISPLAYED_CUT_SITES {
                    truncated = true;
                    break;
                }
                sites.push(MotifSite {
                    pos_0based: i,
                    seq_no: seq_number_at(start_5p, i),
                    strand_sense: true,
                    matched_seq: String::from_utf8_lossy(win).to_string(),
                });
            }
            if !palindromic
                && win
                    .iter()
                    .zip(rc_pat.iter())
                    .all(|(&sb, &pb)| pattern_matches(sb, pb))
            {
                if sites.len() >= MAX_DISPLAYED_CUT_SITES {
                    truncated = true;
                    break;
                }
                sites.push(MotifSite {
                    pos_0based: i,
                    seq_no: seq_number_at(start_5p, i),
                    strand_sense: false,
                    matched_seq: String::from_utf8_lossy(win).to_string(),
                });
            }
        }

        if sites.is_empty() {
            absent.push(m.clone());
        } else {
            hits.push(MotifHit {
                motif: m.clone(),
                sites,
                truncated_at_50: truncated,
            });
        }
    }

    hits.sort_by(|a, b| a.motif.name.cmp(&b.motif.name));
    absent.sort_by(|a, b| a.name.cmp(&b.name));
    MotifAnalysisResult { hits, absent }
}
