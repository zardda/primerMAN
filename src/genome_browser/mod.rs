pub mod parsers;

use crate::model::iupac::reverse_complement;
use std::collections::HashMap;

#[derive(Debug, Clone)]
pub struct BrowserGenome {
    pub name: String,
    pub chrom_order: Vec<String>,
    pub chroms: HashMap<String, Vec<u8>>,
}

impl BrowserGenome {
    pub fn chrom_len(&self, chrom: &str) -> usize {
        self.chroms.get(chrom).map(|v| v.len()).unwrap_or(0)
    }

    /// Extract a 1-based inclusive slice `[start_1, end_1]`, clamping safely to `[1, len]`.
    pub fn slice_1based(&self, chrom: &str, start_1: usize, end_1: usize) -> Option<String> {
        let seq = self.chroms.get(chrom)?;
        if seq.is_empty() {
            return None;
        }
        let s = start_1.max(1).min(seq.len());
        let e = end_1.max(s).min(seq.len());
        Some(String::from_utf8_lossy(&seq[(s - 1)..e]).to_string())
    }
}

#[derive(Debug, Clone)]
pub struct GeneFeature {
    pub id: String,
    pub name: String,
    pub chrom: String,
    pub start: usize, // 1-based inclusive
    pub end: usize,   // 1-based inclusive
    pub strand: char, // '+', '-', or '.'
    pub feature_type: String,
    pub exons: Vec<(usize, usize)>,
    pub cds: Vec<(usize, usize)>,
}

#[derive(Debug, Clone)]
pub struct AnnotationTrack {
    pub name: String,
    pub by_chrom: HashMap<String, Vec<GeneFeature>>,
    pub max_len_by_chrom: HashMap<String, usize>,
    pub id_index: HashMap<String, (String, usize)>,
}

impl AnnotationTrack {
    pub fn total_features(&self) -> usize {
        self.by_chrom.values().map(|v| v.len()).sum()
    }

    /// Return a contiguous slice guaranteed to cover all features overlapping `[view_start, view_end]`.
    pub fn query_visible(&self, chrom: &str, view_start: usize, view_end: usize) -> &[GeneFeature] {
        let Some(list) = self.by_chrom.get(chrom) else {
            return &[];
        };
        if list.is_empty() {
            return &[];
        }
        let max_len = self.max_len_by_chrom.get(chrom).copied().unwrap_or(0);
        let lo_bound = view_start.saturating_sub(max_len);
        let start_idx = list.partition_point(|f| f.start < lo_bound);
        let end_idx = list.partition_point(|f| f.start <= view_end);
        &list[start_idx..end_idx]
    }

    /// Lookup a gene by ID or name (exact lowercase match first, then prefix/substring fallback).
    pub fn find_gene(&self, query: &str) -> Option<&GeneFeature> {
        let q = query.trim().to_ascii_lowercase();
        if q.is_empty() {
            return None;
        }
        if let Some((chrom, idx)) = self.id_index.get(&q) {
            return self.by_chrom.get(chrom).and_then(|v| v.get(*idx));
        }
        // Prefix fallback
        for (chrom, list) in &self.by_chrom {
            if let Some(f) = list.iter().find(|f| {
                f.id.to_ascii_lowercase().starts_with(&q)
                    || f.name.to_ascii_lowercase().starts_with(&q)
            }) {
                let _ = chrom;
                return Some(f);
            }
        }
        // Substring fallback
        for list in self.by_chrom.values() {
            if let Some(f) = list.iter().find(|f| {
                f.id.to_ascii_lowercase().contains(&q)
                    || f.name.to_ascii_lowercase().contains(&q)
            }) {
                return Some(f);
            }
        }
        None
    }

    pub fn finalize(&mut self) {
        self.max_len_by_chrom.clear();
        self.id_index.clear();
        for (chrom, list) in self.by_chrom.iter_mut() {
            list.sort_by_key(|f| (f.start, f.end));
            let mut max_len = 0usize;
            for (idx, f) in list.iter_mut().enumerate() {
                f.exons.sort();
                f.exons.dedup();
                f.cds.sort();
                f.cds.dedup();
                let len = f.end.saturating_sub(f.start) + 1;
                if len > max_len {
                    max_len = len;
                }
                if !f.id.is_empty() {
                    self.id_index
                        .entry(f.id.to_ascii_lowercase())
                        .or_insert_with(|| (chrom.clone(), idx));
                }
                if !f.name.is_empty() {
                    self.id_index
                        .entry(f.name.to_ascii_lowercase())
                        .or_insert_with(|| (chrom.clone(), idx));
                }
            }
            self.max_len_by_chrom.insert(chrom.clone(), max_len);
        }
    }
}

#[derive(Debug, Clone)]
pub struct BedFeature {
    pub chrom: String,
    pub start: usize, // 1-based inclusive
    pub end: usize,
    pub name: String,
    pub score: f32,
    pub strand: char,
    pub blocks: Vec<(usize, usize)>, // 1-based inclusive exon/block intervals
    pub rgb: Option<[u8; 3]>,
}

#[derive(Debug, Clone)]
pub struct SignalBin {
    pub start: usize, // 1-based inclusive
    pub end: usize,
    pub value: f32,
}

#[derive(Debug, Clone)]
pub struct VcfVariant {
    pub chrom: String,
    pub pos: usize, // 1-based
    pub id: String,
    pub ref_allele: String,
    pub alt_allele: String,
    pub qual: String,
    pub filter: String,
    pub info_brief: String,
}

#[derive(Debug, Clone)]
pub struct SamRead {
    pub qname: String,
    pub chrom: String,
    pub start: usize, // 1-based inclusive
    pub end: usize,
    pub reverse: bool,
    pub mapq: u8,
    pub cigar: String,
    pub seq: String,
}

#[derive(Debug, Clone)]
pub struct Ab1Trace {
    pub name: String,
    pub base_order: [char; 4], // from FWO_, default ['G','A','T','C']
    pub channels: [Vec<u16>; 4],
    pub bases: String,
    pub peak_locs: Vec<u16>,
    pub qualities: Vec<u8>,
}

#[derive(Debug, Clone)]
pub struct PrimerTrackFeature {
    pub name: String,
    pub chrom: String,
    pub start: usize, // 1-based inclusive
    pub end: usize,   // 1-based inclusive
    pub strand: char, // '+', '-'
    pub seq_full: String,
    pub seq_core: String,
    pub tail: Option<String>,
    pub tm_c: f64,
    pub gc_pct: f64,
    pub group: String,
    pub note: String,
}

#[derive(Debug, Clone)]
pub enum TrackData {
    Bed {
        by_chrom: HashMap<String, Vec<BedFeature>>,
        max_len: HashMap<String, usize>,
    },
    Signal {
        by_chrom: HashMap<String, Vec<SignalBin>>,
        max_len: HashMap<String, usize>,
        global_min: f32,
        global_max: f32,
    },
    Vcf {
        by_chrom: HashMap<String, Vec<VcfVariant>>,
    },
    Sam {
        by_chrom: HashMap<String, Vec<SamRead>>,
        max_len: HashMap<String, usize>,
    },
    Primers {
        by_chrom: HashMap<String, Vec<PrimerTrackFeature>>,
    },
    Ab1(Ab1Trace),
}

#[derive(Debug, Clone)]
pub struct DataTrack {
    pub id: u64,
    pub name: String,
    pub format_label: String,
    pub visible: bool,
    pub color: [u8; 3],
    pub height: f32,
    pub data: TrackData,
}

#[derive(Debug, Clone)]
pub struct RegionOfInterest {
    pub id: u64,
    pub name: String,
    pub chrom: String,
    pub start: usize, // 1-based inclusive
    pub end: usize,
    pub strand: char,
}

#[derive(Debug, Clone)]
pub struct FlankExtractOptions {
    pub upstream_bp: usize,
    pub downstream_bp: usize,
    pub strand_aware: bool,
    pub soft_mask: bool,
    pub force_revcomp: bool,
}

impl Default for FlankExtractOptions {
    fn default() -> Self {
        Self {
            upstream_bp: 0,
            downstream_bp: 0,
            strand_aware: true,
            soft_mask: true,
            force_revcomp: false,
        }
    }
}

#[derive(Debug, Clone)]
pub struct ExtractedSequence {
    pub header: String,
    pub sequence: String,
    pub chrom: String,
    pub extract_start: usize,
    pub extract_end: usize,
    pub core_start: usize,
    pub core_end: usize,
    pub strand: char,
    pub clamped_left: bool,
    pub clamped_right: bool,
}

/// Strand-aware, boundary-clamped sequence extraction with optional soft-masking.
pub fn extract_sequence_with_flanks(
    genome: &BrowserGenome,
    label: &str,
    chrom: &str,
    core_start: usize,
    core_end: usize,
    strand: char,
    opts: &FlankExtractOptions,
) -> Result<ExtractedSequence, String> {
    let chrom_seq = genome
        .chroms
        .get(chrom)
        .ok_or_else(|| format!("Chromosome '{}' not found in loaded genome.", chrom))?;
    let chrom_len = chrom_seq.len();
    if chrom_len == 0 {
        return Err(format!("Chromosome '{}' is empty.", chrom));
    }

    let c_start = core_start.min(core_end).max(1).min(chrom_len);
    let c_end = core_start.max(core_end).max(c_start).min(chrom_len);

    // On '-' strand with strand_aware, 5' upstream is at higher coordinates.
    let (left_flank_req, right_flank_req) = if opts.strand_aware && strand == '-' {
        (opts.downstream_bp, opts.upstream_bp)
    } else {
        (opts.upstream_bp, opts.downstream_bp)
    };

    let raw_left = c_start as isize - left_flank_req as isize;
    let clamped_left = raw_left < 1;
    let ext_start = raw_left.max(1) as usize;

    let raw_right = c_end.saturating_add(right_flank_req);
    let clamped_right = raw_right > chrom_len;
    let ext_end = raw_right.min(chrom_len);

    let left_raw = &chrom_seq[(ext_start - 1)..(c_start - 1)];
    let core_raw = &chrom_seq[(c_start - 1)..c_end];
    let right_raw = &chrom_seq[c_end..ext_end];

    let mut assembled = String::with_capacity(ext_end - ext_start + 1);
    if opts.soft_mask {
        for &b in left_raw {
            assembled.push((b as char).to_ascii_lowercase());
        }
        for &b in core_raw {
            assembled.push((b as char).to_ascii_uppercase());
        }
        for &b in right_raw {
            assembled.push((b as char).to_ascii_lowercase());
        }
    } else {
        for &b in &chrom_seq[(ext_start - 1)..ext_end] {
            assembled.push((b as char).to_ascii_uppercase());
        }
    }

    let should_rc = (opts.strand_aware && strand == '-') ^ opts.force_revcomp;
    let final_seq = if should_rc {
        let rc_upper = reverse_complement(&assembled.to_ascii_uppercase());
        if opts.soft_mask {
            // Mirror lowercase mask positions after reverse complement.
            let case_flags: Vec<bool> = assembled.chars().rev().map(|c| c.is_ascii_uppercase()).collect();
            rc_upper
                .chars()
                .zip(case_flags)
                .map(|(ch, is_upper)| {
                    if is_upper {
                        ch.to_ascii_uppercase()
                    } else {
                        ch.to_ascii_lowercase()
                    }
                })
                .collect()
        } else {
            rc_upper
        }
    } else {
        assembled
    };

    let strand_tag = if should_rc {
        "-"
    } else if strand == '-' {
        "-(fwd)"
    } else {
        "+"
    };
    let clean_label = if label.trim().is_empty() {
        format!("{}:{}-{}", chrom, c_start, c_end)
    } else {
        label.trim().to_string()
    };
    let header = format!(
        "{} {}:{}-{}({}) len={}bp core={}-{} up={} down={}",
        clean_label,
        chrom,
        ext_start,
        ext_end,
        strand_tag,
        final_seq.len(),
        c_start,
        c_end,
        opts.upstream_bp,
        opts.downstream_bp
    );

    Ok(ExtractedSequence {
        header,
        sequence: final_seq,
        chrom: chrom.to_string(),
        extract_start: ext_start,
        extract_end: ext_end,
        core_start: c_start,
        core_end: c_end,
        strand,
        clamped_left,
        clamped_right,
    })
}

/// Format sequence as standard FASTA with line wrapping (typically 80 bp).
pub fn format_fasta_wrapped(header: &str, seq: &str, width: usize) -> String {
    let w = width.max(1);
    let clean_header = header.trim_start_matches('>').trim();
    let mut out = String::with_capacity(clean_header.len() + seq.len() + seq.len() / w + 8);
    out.push('>');
    out.push_str(clean_header);
    out.push('\n');
    let bytes = seq.as_bytes();
    for chunk in bytes.chunks(w) {
        out.push_str(&String::from_utf8_lossy(chunk));
        out.push('\n');
    }
    out
}

/// Parse locus strings such as `chr1:1000-2000`, `chr1:1,000..2,000`, or `chr1:1500`.
pub fn parse_locus(input: &str, genome: &BrowserGenome) -> Option<(String, usize, usize)> {
    let s = input.trim();
    if s.is_empty() {
        return None;
    }
    let (chrom_raw, range_raw) = s.split_once(':')?;
    let chrom_key = chrom_raw.trim();
    let chrom = genome
        .chrom_order
        .iter()
        .find(|c| c.eq_ignore_ascii_case(chrom_key))?
        .clone();
    let len = genome.chrom_len(&chrom);
    if len == 0 {
        return None;
    }
    let cleaned = range_raw.trim().replace(',', "").replace("..", "-");
    if let Some((a, b)) = cleaned.split_once('-') {
        let mut s1 = a.trim().parse::<usize>().ok()?;
        let mut e1 = b.trim().parse::<usize>().ok()?;
        if s1 > e1 {
            std::mem::swap(&mut s1, &mut e1);
        }
        let s1 = s1.max(1).min(len);
        let e1 = e1.max(s1).min(len);
        Some((chrom, s1, e1))
    } else {
        let pos = cleaned.trim().parse::<usize>().ok()?.max(1).min(len);
        let s1 = pos.saturating_sub(500).max(1);
        let e1 = pos.saturating_add(500).min(len);
        Some((chrom, s1, e1))
    }
}
