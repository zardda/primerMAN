use crate::model::iupac::{gc_percent, reverse_complement, sanitize_dna};
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

/// DNA molecule topology (circular plasmid vs. linear fragment/vector).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Topology {
    Circular,
    Linear,
}

impl Default for Topology {
    fn default() -> Self {
        Self::Circular
    }
}

impl Topology {
    pub fn as_genbank_str(&self) -> &'static str {
        match self {
            Self::Circular => "circular",
            Self::Linear => "linear",
        }
    }

    pub fn label(&self, zh: bool) -> &'static str {
        match self {
            Self::Circular => {
                if zh {
                    "环状 (Circular)"
                } else {
                    "Circular"
                }
            }
            Self::Linear => {
                if zh {
                    "线性 (Linear)"
                } else {
                    "Linear"
                }
            }
        }
    }
}

/// Strand orientation for plasmid features and primers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum FeatureStrand {
    Forward,
    Reverse,
    None,
}

impl Default for FeatureStrand {
    fn default() -> Self {
        Self::Forward
    }
}

impl FeatureStrand {
    pub fn symbol(&self) -> &'static str {
        match self {
            Self::Forward => "+",
            Self::Reverse => "-",
            Self::None => ".",
        }
    }
}

/// Standardized molecular biology feature categories aligned with GenBank feature keys.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum FeatureKind {
    Cds,
    Promoter,
    Terminator,
    Origin,
    Resistance,
    Reporter,
    Tag,
    Enhancer,
    PrimerBind,
    AttSite,
    PolyA,
    Intron,
    MiscFeature,
}

impl Default for FeatureKind {
    fn default() -> Self {
        Self::MiscFeature
    }
}

impl FeatureKind {
    pub const ALL: &'static [FeatureKind] = &[
        FeatureKind::Cds,
        FeatureKind::Promoter,
        FeatureKind::Terminator,
        FeatureKind::Origin,
        FeatureKind::Resistance,
        FeatureKind::Reporter,
        FeatureKind::Tag,
        FeatureKind::Enhancer,
        FeatureKind::PrimerBind,
        FeatureKind::AttSite,
        FeatureKind::PolyA,
        FeatureKind::Intron,
        FeatureKind::MiscFeature,
    ];

    pub fn genbank_key(&self) -> &'static str {
        match self {
            Self::Cds => "CDS",
            Self::Promoter => "promoter",
            Self::Terminator => "terminator",
            Self::Origin => "rep_origin",
            Self::Resistance => "CDS",
            Self::Reporter => "CDS",
            Self::Tag => "misc_feature",
            Self::Enhancer => "enhancer",
            Self::PrimerBind => "primer_bind",
            Self::AttSite => "misc_recomb",
            Self::PolyA => "polyA_signal",
            Self::Intron => "intron",
            Self::MiscFeature => "misc_feature",
        }
    }

    pub fn label(&self, zh: bool) -> &'static str {
        match self {
            Self::Cds => {
                if zh {
                    "编码区 (CDS)"
                } else {
                    "CDS"
                }
            }
            Self::Promoter => {
                if zh {
                    "启动子 (Promoter)"
                } else {
                    "Promoter"
                }
            }
            Self::Terminator => {
                if zh {
                    "终止子 (Terminator)"
                } else {
                    "Terminator"
                }
            }
            Self::Origin => {
                if zh {
                    "复制起始位点 (Ori)"
                } else {
                    "Origin (rep_origin)"
                }
            }
            Self::Resistance => {
                if zh {
                    "抗性基因 (Resistance)"
                } else {
                    "Resistance"
                }
            }
            Self::Reporter => {
                if zh {
                    "报告基因 (Reporter)"
                } else {
                    "Reporter"
                }
            }
            Self::Tag => {
                if zh {
                    "蛋白标签 (Tag)"
                } else {
                    "Tag"
                }
            }
            Self::Enhancer => {
                if zh {
                    "增强子 (Enhancer)"
                } else {
                    "Enhancer"
                }
            }
            Self::PrimerBind => {
                if zh {
                    "引物结合位点"
                } else {
                    "Primer Bind"
                }
            }
            Self::AttSite => {
                if zh {
                    "重组位点 (att/loxP)"
                } else {
                    "Recomb Site (att)"
                }
            }
            Self::PolyA => {
                if zh {
                    "加尾信号 (polyA)"
                } else {
                    "polyA Signal"
                }
            }
            Self::Intron => {
                if zh {
                    "内含子 (Intron)"
                } else {
                    "Intron"
                }
            }
            Self::MiscFeature => {
                if zh {
                    "通用特征 (misc)"
                } else {
                    "Misc Feature"
                }
            }
        }
    }

    pub fn default_rgb(&self) -> [u8; 3] {
        match self {
            Self::Cds => [72, 149, 239],
            Self::Promoter => [244, 162, 97],
            Self::Terminator => [231, 111, 81],
            Self::Origin => [233, 196, 106],
            Self::Resistance => [155, 93, 229],
            Self::Reporter => [42, 157, 143],
            Self::Tag => [0, 180, 216],
            Self::Enhancer => [247, 127, 0],
            Self::PrimerBind => [114, 9, 183],
            Self::AttSite => [239, 71, 111],
            Self::PolyA => [181, 131, 141],
            Self::Intron => [141, 153, 174],
            Self::MiscFeature => [108, 117, 125],
        }
    }

    pub fn from_genbank_key_and_label(key: &str, label: &str) -> Self {
        let k = key.trim().to_ascii_lowercase();
        let l = label.to_ascii_lowercase();
        if l.contains("ampr")
            || l.contains("kanr")
            || l.contains("cmr")
            || l.contains("hygr")
            || l.contains("specr")
            || l.contains("zeor")
            || l.contains("neor")
            || l.contains("blasticidin")
            || l.contains("resistance")
            || l == "bla"
        {
            return Self::Resistance;
        }
        if l.contains("gfp")
            || l.contains("mcherry")
            || l.contains("rfp")
            || l.contains("yfp")
            || l.contains("luciferase")
            || l.contains("lacz")
        {
            return Self::Reporter;
        }
        if l.contains("his")
            || l.contains("flag")
            || l.contains("myc")
            || l.contains("strep")
            || l.contains("kozak")
            || l.contains("ha tag")
        {
            return Self::Tag;
        }
        if l.contains("attb")
            || l.contains("attp")
            || l.contains("attl")
            || l.contains("attr")
            || l.contains("loxp")
            || l.contains("frt")
        {
            return Self::AttSite;
        }
        match k.as_str() {
            "cds" | "gene" | "mat_peptide" => Self::Cds,
            "promoter" | "regulatory" => Self::Promoter,
            "terminator" => Self::Terminator,
            "rep_origin" | "ori" => Self::Origin,
            "enhancer" => Self::Enhancer,
            "primer_bind" => Self::PrimerBind,
            "misc_recomb" | "protein_bind" => Self::AttSite,
            "polya_signal" | "polya_site" => Self::PolyA,
            "intron" => Self::Intron,
            _ => Self::MiscFeature,
        }
    }
}

/// Annotated sequence feature on a circular or linear plasmid.
/// Coordinates `start_1based` and `end_1based` are inclusive 1-based positions (`1..=seq_len`).
/// For circular origin-spanning features, `start_1based > end_1based` (meaning `start..=L` joined with `1..=end`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PlasmidFeature {
    pub id: String,
    pub name: String,
    pub kind: FeatureKind,
    pub start_1based: usize,
    pub end_1based: usize,
    pub strand: FeatureStrand,
    pub color: [u8; 3],
    #[serde(default)]
    pub note: String,
    #[serde(default)]
    pub qualifiers: Vec<(String, String)>,
}

impl PlasmidFeature {
    pub fn new(
        id: impl Into<String>,
        name: impl Into<String>,
        kind: FeatureKind,
        start_1based: usize,
        end_1based: usize,
        strand: FeatureStrand,
    ) -> Self {
        Self {
            id: id.into(),
            name: name.into(),
            color: kind.default_rgb(),
            kind,
            start_1based,
            end_1based,
            strand,
            note: String::new(),
            qualifiers: Vec::new(),
        }
    }

    /// True if this feature wraps around position `seq_len -> 1` on a circular plasmid.
    pub fn wraps_origin(&self) -> bool {
        self.start_1based > self.end_1based
    }

    /// Feature length in base pairs given total plasmid length `seq_len`.
    pub fn len_bp(&self, seq_len: usize) -> usize {
        if seq_len == 0 || self.start_1based == 0 || self.end_1based == 0 {
            return 0;
        }
        let s = self.start_1based.min(seq_len);
        let e = self.end_1based.min(seq_len);
        if s <= e {
            e - s + 1
        } else {
            (seq_len - s + 1) + e
        }
    }

    pub fn color_hex(&self) -> String {
        format!("#{:02x}{:02x}{:02x}", self.color[0], self.color[1], self.color[2])
    }

    pub fn parse_hex_color(s: &str) -> Option<[u8; 3]> {
        let hex = s.trim().trim_start_matches('#');
        if hex.len() != 6 {
            return None;
        }
        let r = u8::from_str_radix(&hex[0..2], 16).ok()?;
        let g = u8::from_str_radix(&hex[2..4], 16).ok()?;
        let b = u8::from_str_radix(&hex[4..6], 16).ok()?;
        Some([r, g, b])
    }
}

/// Optional primer binding annotation stored alongside a plasmid.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PlasmidPrimer {
    pub name: String,
    pub sequence: String,
    pub bind_start_1based: usize,
    pub bind_end_1based: usize,
    pub strand: FeatureStrand,
    #[serde(default)]
    pub note: String,
}

/// Canonical plasmid / construct document for interactive mapping, GenBank/`.dna` I/O, and cloning.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PlasmidDoc {
    #[serde(default = "default_schema_version")]
    pub schema: String,
    pub name: String,
    #[serde(default)]
    pub accession: String,
    #[serde(default)]
    pub description: String,
    #[serde(default)]
    pub topology: Topology,
    pub sequence: String,
    #[serde(default)]
    pub features: Vec<PlasmidFeature>,
    #[serde(default)]
    pub primers: Vec<PlasmidPrimer>,
    #[serde(default)]
    pub notes: String,
    #[serde(skip)]
    pub file_path: Option<PathBuf>,
    #[serde(skip)]
    pub dirty: bool,
}

fn default_schema_version() -> String {
    "primerman-plasmid-v1".to_string()
}

impl PlasmidDoc {
    pub fn new(name: impl Into<String>, sequence: impl Into<String>, topology: Topology) -> Self {
        let clean = sanitize_dna(&sequence.into());
        Self {
            schema: default_schema_version(),
            name: name.into(),
            accession: String::new(),
            description: String::new(),
            topology,
            sequence: clean,
            features: Vec::new(),
            primers: Vec::new(),
            notes: String::new(),
            file_path: None,
            dirty: false,
        }
    }

    pub fn len(&self) -> usize {
        self.sequence.len()
    }

    pub fn is_empty(&self) -> bool {
        self.sequence.is_empty()
    }

    pub fn gc_percent(&self) -> f64 {
        gc_percent(&self.sequence)
    }

    pub fn alloc_feature_id(&self) -> String {
        let mut idx = self.features.len() + 1;
        loop {
            let cand = format!("feat_{}", idx);
            if !self.features.iter().any(|f| f.id == cand) {
                return cand;
            }
            idx += 1;
        }
    }

    /// Extract 5'->3' DNA sequence of a 1-based inclusive feature (handling circular origin wrap
    /// and reverse-strand orientation).
    pub fn extract_feature_seq(&self, feat: &PlasmidFeature) -> String {
        let n = self.sequence.len();
        if n == 0 || feat.start_1based == 0 || feat.end_1based == 0 {
            return String::new();
        }
        let s = feat.start_1based.min(n) - 1;
        let e = feat.end_1based.min(n) - 1;
        let raw = if s <= e {
            self.sequence[s..=e].to_string()
        } else if self.topology == Topology::Circular {
            format!("{}{}", &self.sequence[s..], &self.sequence[..=e])
        } else {
            self.sequence[e..=s].to_string()
        };
        if feat.strand == FeatureStrand::Reverse {
            reverse_complement(&raw)
        } else {
            raw
        }
    }

    /// Extract a 0-based half-open circular-aware slice `[start0, end0)` where `start0` may exceed `end0`
    /// on a circular plasmid (`seq[start0..] + seq[..end0]`).
    pub fn slice_circular_0based(&self, start0: usize, end0: usize) -> String {
        let n = self.sequence.len();
        if n == 0 {
            return String::new();
        }
        let s = start0 % n;
        let e = end0 % n;
        if s < e {
            self.sequence[s..e].to_string()
        } else if s == e {
            if start0 < end0 && end0 - start0 >= n {
                format!("{}{}", &self.sequence[s..], &self.sequence[..s])
            } else {
                String::new()
            }
        } else if self.topology == Topology::Circular {
            format!("{}{}", &self.sequence[s..], &self.sequence[..e])
        } else {
            String::new()
        }
    }

    /// Extract a 1-based inclusive circular-aware slice `[start_1based, end_1based]`.
    pub fn slice_circular_1based(&self, start_1based: usize, end_1based: usize) -> String {
        let n = self.sequence.len();
        if n == 0 || start_1based == 0 || end_1based == 0 {
            return String::new();
        }
        if start_1based <= end_1based && end_1based <= n {
            return self.sequence[start_1based - 1..end_1based].to_string();
        }
        let start0 = (start_1based - 1) % n;
        let end0 = end_1based % n;
        self.slice_circular_0based(start0, end0)
    }

    /// Sort features by start coordinate (ascending) then length (descending).
    pub fn sort_features(&mut self) {
        let n = self.sequence.len();
        self.features.sort_by(|a, b| {
            a.start_1based
                .cmp(&b.start_1based)
                .then_with(|| b.len_bp(n).cmp(&a.len_bp(n)))
        });
    }

    /// Remap features that fall completely inside a 0-based slice of this plasmid onto a new
    /// target construct at 0-based offset `dest_offset0`.
    pub fn remap_features_in_slice(
        &self,
        slice_start0: usize,
        slice_len: usize,
        dest_offset0: usize,
        dest_total_len: usize,
        reverse_flipped: bool,
    ) -> Vec<PlasmidFeature> {
        let n = self.sequence.len();
        if n == 0 || slice_len == 0 || dest_total_len == 0 {
            return Vec::new();
        }
        let mut out = Vec::new();
        for f in &self.features {
            if f.start_1based == 0 || f.end_1based == 0 || f.start_1based > n || f.end_1based > n {
                continue;
            }
            let flen = f.len_bp(n);
            if flen == 0 || flen > slice_len {
                continue;
            }
            let f_start0 = f.start_1based - 1;
            // Compute circular offset of feature start relative to slice_start0
            let rel_start = if self.topology == Topology::Circular {
                (f_start0 + n - (slice_start0 % n)) % n
            } else if f_start0 >= slice_start0 {
                f_start0 - slice_start0
            } else {
                continue;
            };
            if rel_start + flen <= slice_len {
                let (new_rel_start, new_strand) = if reverse_flipped {
                    let flipped_start = slice_len - (rel_start + flen);
                    let flipped_strand = match f.strand {
                        FeatureStrand::Forward => FeatureStrand::Reverse,
                        FeatureStrand::Reverse => FeatureStrand::Forward,
                        FeatureStrand::None => FeatureStrand::None,
                    };
                    (flipped_start, flipped_strand)
                } else {
                    (rel_start, f.strand)
                };
                let abs_start0 = (dest_offset0 + new_rel_start) % dest_total_len;
                let abs_end0 = (dest_offset0 + new_rel_start + flen - 1) % dest_total_len;
                let mut cloned = f.clone();
                cloned.start_1based = abs_start0 + 1;
                cloned.end_1based = abs_end0 + 1;
                cloned.strand = new_strand;
                out.push(cloned);
            }
        }
        out
    }

    /// Built-in realistic `pUC19-EGFP` demonstration plasmid (~3,420 bp) containing canonical
    /// public-standard elements (pUC/ColE1 ori, AmpR, lac promoter, MCS with unique EcoRI/BamHI/
    /// HindIII/XbaI/SalI/PstI/SacI/KpnI sites, Kozak + EGFP CDS + 6xHis tag, T7 terminator)
    /// so Plasmid Map, Auto-Annotation, Simulated Digest Gel, Golden Gate, Gibson, and Gateway
    /// workflows are immediately interactive out of the box.
    pub fn demo_plasmid() -> Self {
        let mut seq = String::new();
        let mut features = Vec::new();
        let mut next_id = 1usize;

        let mut push_feat = |seq_buf: &mut String,
                             name: &str,
                             kind: FeatureKind,
                             strand: FeatureStrand,
                             part: &str,
                             note: &str| {
            let start = seq_buf.len() + 1;
            seq_buf.push_str(part);
            let end = seq_buf.len();
            let mut f = PlasmidFeature::new(
                format!("feat_{}", next_id),
                name,
                kind,
                start,
                end,
                strand,
            );
            f.note = note.to_string();
            next_id += 1;
            features.push(f);
        };

        // Spacer 1 (60 bp, clean of common 6-cutters)
        seq.push_str("TCGCGCGTTTCGGTGATGACGGTGAAAACCTCTGACACATGCAGCTCCCGGAGACGGTCA");

        // lac promoter (canonical core)
        push_feat(
            &mut seq,
            "lac promoter",
            FeatureKind::Promoter,
            FeatureStrand::Forward,
            "TTTACACTTTATGCTTCCGGCTCGTATGTTGTGTGGAATTGTGAGCGGATAACAATTTCACACAGGAAACAGCT",
            "E. coli lac promoter + lac operator + RBS",
        );

        // T7 promoter
        push_feat(
            &mut seq,
            "T7 promoter",
            FeatureKind::Promoter,
            FeatureStrand::Forward,
            "TAATACGACTCACTATAGGG",
            "Bacteriophage T7 RNA polymerase promoter",
        );

        // Multiple Cloning Site (MCS) with unique HindIII, EcoRI, KpnI, BamHI, XbaI, SalI, PstI, SacI
        push_feat(
            &mut seq,
            "MCS",
            FeatureKind::MiscFeature,
            FeatureStrand::None,
            "AAGCTTGAATTCGGTACCGGATCCTCTAGAGTCGACCTGCAGGAGCTC",
            "Polylinker: HindIII-EcoRI-KpnI-BamHI-XbaI-SalI-PstI-SacI",
        );

        // Kozak consensus + EGFP CDS (720 bp standard EGFP)
        push_feat(
            &mut seq,
            "Kozak",
            FeatureKind::Tag,
            FeatureStrand::Forward,
            "GCCACC",
            "Vertebrate Kozak translation initiation motif",
        );

        let egfp_cds = concat!(
            "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACATGAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTCGAGGGCGACACCCTGGTGAACCGCATCGAGCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTGGGGCACAAGCTGGAGTACAACTACAACAGCCACAACGTCTATATCATGGCCGACAAGCAGAAGAACGGCATCAAGGTGAACTTCAAGATCCGCCACAACATCGAGGACGGCAGCGTGCAGCTCGCCGACCACTACCAGCAGAACACCCCCATCGGCGACGGCCCCGTGCTGCTGCCCGACAACCACTACCTGAGCACCCAGTCCGCCCTGAGCAAAGACCCCAACGAGAAGCGCGATCACATGGTCCTGCTGGAGTTCGTGACCGCCGCCGGGATCACTCTCGGCATGGACGAGCTGTACAAG"
        );
        push_feat(
            &mut seq,
            "EGFP",
            FeatureKind::Reporter,
            FeatureStrand::Forward,
            egfp_cds,
            "Enhanced Green Fluorescent Protein (239 aa)",
        );

        // 6xHis tag + Stop codon
        push_feat(
            &mut seq,
            "6xHis",
            FeatureKind::Tag,
            FeatureStrand::Forward,
            "CACCACCACCACCACCACTAA",
            "C-terminal hexahistidine affinity tag + TAA stop",
        );

        // Unique XhoI + NotI downstream cloning handle
        seq.push_str("CTCGAGCGGCCGCA");

        // T7 terminator
        push_feat(
            &mut seq,
            "T7 terminator",
            FeatureKind::Terminator,
            FeatureStrand::Forward,
            "TAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG",
            "Bacteriophage T7 transcription terminator",
        );

        // Backbone linker (240 bp)
        seq.push_str(concat!(
            "CTGAAAGGAGGAACTATATCCGGATTGGCGAATGGGACGCGCCCTGTAGCGGCGCATTAA",
            "GCGCGGCGGGTGTGGTGGTTACGCGCAGCGTGACCGCTACACTTGCCAGCGCCCTAGCGC",
            "CCGCTCCTTTCGCTTTCTTCCCTTCCTTTCTCGCCACGTTCGCCGGCTTTCCCCGTCAAG",
            "CTCTAAATCGGGGGCTCCCTTTAGGGTTCCGATTTAGTGCTTTACGGCACCTCGACCCCA"
        ));

        // pUC / ColE1 high-copy origin of replication (589 bp canonical core)
        let puc_ori = concat!(
            "TTGAGATCCTTTTTTTCTGCGCGTAATCTGCTGCTTGCAAACAAAAAAACCACCGCTACCAGCGGTGGTTTGTTTGCCGGATCAAGAGCTACCAACTCTTTTTCCGAAGGTAACTGGCTTCAGCAGAGCGCAGATACCAAATACTGTTCTTCTAGTGTAGCCGTAGTTAGGCCACCACTTCAAGAACTCTGTAGCACCGCCTACATACCTCGCTCTGCTAATCCTGTTACCAGTGGCTGCTGCCAGTGGCGATAAGTCGTGTCTTACCGGGTTGGACTCAAGACGATAGTTACCGGATAAGGCGCAGCGGTCGGGCTGAACGGGGGGTTCGTGCACACAGCCCAGCTTGGAGCGAACGACCTACACCGAACTGAGATACCTACAGCGTGAGCTATGAGAAAGCGCCACGCTTCCCGAAGGGAGAAAGGCGGACAGGTATCCGGTAAGCGGCAGGGTCGGAACAGGAGAGCGCACGAGGGAGCTTCCAGGGGGAAACGCCTGGTATCTTTATAGTCCTGTCGGGTTTCGCCACCTCTGACTTGAGCGTCGATTTTTGTGATGCTCGTCAGGGGGGCGGAGCCTATGGAAAA"
        );
        push_feat(
            &mut seq,
            "pUC ori",
            FeatureKind::Origin,
            FeatureStrand::Reverse,
            puc_ori,
            "High-copy-number ColE1/pMB1/pBR322/pUC origin of replication",
        );

        // Backbone linker 2 (200 bp)
        seq.push_str(concat!(
            "ACGCCAGCAACGCGGCCTTTTTACGGTTCCTGGCCTTTTGCTGGCCTTTTGCTCACATGT",
            "TCTTTCCTGCGTTATCCCCTGATTCTGTGGATAACCGTATTACCGCCTTTGAGTGAGCTG",
            "ATACCGCTCGCCGCAGCCGAACGACCGAGCGCAGCGAGTCAGTGAGCGAGGAAGCGGAAG",
            "AGCGCCCAATACGCAAACCGCCTCTCCCCGCGCGTTGGCCGATTCATTAA"
        ));

        // AmpR promoter + AmpR (bla, 861 bp canonical beta-lactamase coding sequence on reverse strand)
        let ampr_fwd = concat!(
            "ATGAGTATTCAACATTTCCGTGTCGCCCTTATTCCCTTTTTTGCGGCATTTTGCCTTCCTGTTTTTGCTCACCCAGAAACGCTGGTGAAAGTAAAAGATGCTGAAGATCAGTTGGGTGCACGAGTGGGTTACATCGAACTGGATCTCAACAGCGGTAAGATCCTTGAGAGTTTTCGCCCCGAAGAACGTTTTCCAATGATGAGCACTTTTAAAGTTCTGCTATGTGGCGCGGTATTATCCCGTATTGACGCCGGGCAAGAGCAACTCGGTCGCCGCATACACTATTCTCAGAATGACTTGGTTGAGTACTCACCAGTCACAGAAAAGCATCTTACGGATGGCATGACAGTAAGAGAATTATGCAGTGCTGCCATAACCATGAGTGATAACACTGCGGCCAACTTACTTCTGACAACGATCGGAGGACCGAAGGAGCTAACCGCTTTTTTGCACAACATGGGGGATCATGTAACTCGCCTTGATCGTTGGGAACCGGAGCTGAATGAAGCCATACCAAACGACGAGCGTGACACCACGATGCCTGTAGCAATGGCAACAACGTTGCGCAAACTATTAACTGGCGAACTACTTACTCTAGCTTCCCGGCAACAATTAATAGACTGGATGGAGGCGGATAAAGTTGCAGGACCACTTCTGCGCTCGGCCCTTCCGGCTGGCTGGTTTATTGCTGATAAATCTGGAGCCGGTGAGCGTGGGTCTCGCGGTATCATTGCAGCACTGGGGCCAGATGGTAAGCCCTCCCGTATCGTAGTTATCTACACGACGGGGAGTCAGGCAACTATGGATGAACGAAATAGACAGATCGCTGAGATAGGTGCCTCACTGATTAAGCATTGGTAA"
        );
        let ampr_rev = reverse_complement(ampr_fwd);
        push_feat(
            &mut seq,
            "AmpR",
            FeatureKind::Resistance,
            FeatureStrand::Reverse,
            &ampr_rev,
            "TEM-1 beta-lactamase conferring ampicillin/carbenicillin resistance",
        );

        let ampr_prom_rev = reverse_complement("CGCGGAACCCCTATTTGTTTATTTTTCTAAATACATTCAAATATGTATCCGCTCATGAGACAATAACCCTGATAAATGCTTCAATAATATTGAAAAAGGAAGAGT");
        push_feat(
            &mut seq,
            "AmpR promoter",
            FeatureKind::Promoter,
            FeatureStrand::Reverse,
            &ampr_prom_rev,
            "bla promoter driving AmpR expression",
        );

        // Closing spacer (120 bp)
        seq.push_str(concat!(
            "CTGTCAGACCAAGTTTACTCATATATACTTTAGATTGATTTAAAACTTCATTTTTAATTT",
            "AAAAGGATCTAGGTGAAGATCCTTTTTGATAATCTCATGACCAAAATCCCTTAACGTGAG"
        ));

        let mut doc = Self::new("pUC19-EGFP", seq, Topology::Circular);
        doc.accession = "PM_DEMO_001".to_string();
        doc.description = "Demonstration high-copy E. coli expression/reporter plasmid (pUC19-EGFP) for primerMAN Plasmid Map & Cloning".to_string();
        doc.features = features;
        doc.notes = "Built-in demo plasmid with AmpR, pUC ori, lac/T7 promoters, MCS, EGFP-6xHis, and T7 terminator.".to_string();
        doc
    }
}
