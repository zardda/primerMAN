use crate::bio::plasmid_io::load_plasmid_from_file;
use crate::model::iupac::{reverse_complement, sanitize_dna};
use crate::model::plasmid::{FeatureKind, FeatureStrand, PlasmidDoc, PlasmidFeature, Topology};
use serde::{Deserialize, Serialize};
use std::path::Path;

/// A curated reference element used by the built-in plasmid auto-annotation engine.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FeatureTemplate {
    pub name: String,
    pub kind: FeatureKind,
    pub sequence: String,
    pub note: String,
}

/// Configuration for automatic plasmid feature annotation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AutoAnnotateOptions {
    /// Minimum percent identity (0.80..=1.0, default 0.90) for matching library elements.
    pub min_identity: f64,
    /// Include built-in curated standard plasmid feature library.
    pub use_builtin_library: bool,
    /// Scan for open reading frames (ATG..TAA/TAG/TGA) not already covered by CDS/Resistance/Reporter features.
    pub detect_orfs: bool,
    /// Minimum amino acid length for auto-detected ORFs (default 100 aa = 300 bp).
    pub min_orf_aa: usize,
    /// Avoid adding a feature if an existing feature overlaps by >= 85% with the same name/span.
    pub deduplicate_existing: bool,
}

impl Default for AutoAnnotateOptions {
    fn default() -> Self {
        Self {
            min_identity: 0.90,
            use_builtin_library: true,
            detect_orfs: true,
            min_orf_aa: 100,
            deduplicate_existing: true,
        }
    }
}

/// Summary report returned by `auto_annotate_plasmid`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct AutoAnnotateReport {
    pub added_library_features: usize,
    pub added_orf_features: usize,
    pub skipped_duplicates: usize,
    pub added_names: Vec<String>,
}

/// Built-in curated clean-room library of standard public-domain molecular biology plasmid elements
/// (promoters, origins, resistance markers, reporters, tags, terminators, Gateway att sites, MCS).
pub fn builtin_feature_library() -> Vec<FeatureTemplate> {
    let entries: &[(&str, FeatureKind, &str, &str)] = &[
        // --- Promoters ---
        (
            "T7 promoter",
            FeatureKind::Promoter,
            "TAATACGACTCACTATAGGG",
            "Bacteriophage T7 RNA polymerase promoter",
        ),
        (
            "SP6 promoter",
            FeatureKind::Promoter,
            "ATTTAGGTGACACTATAG",
            "Bacteriophage SP6 RNA polymerase promoter",
        ),
        (
            "T3 promoter",
            FeatureKind::Promoter,
            "AATTAACCCTCACTAAAGGG",
            "Bacteriophage T3 RNA polymerase promoter",
        ),
        (
            "lac promoter",
            FeatureKind::Promoter,
            "TTTACACTTTATGCTTCCGGCTCGTATGTTGTGTGGAATTGTGAGCGGATAACAATTTCACACAGGAAACAGCT",
            "E. coli lac promoter & operator",
        ),
        (
            "lac operator",
            FeatureKind::Promoter,
            "AATTGTGAGCGGATAACAATT",
            "LacI repressor binding operator (lacO)",
        ),
        (
            "tac promoter",
            FeatureKind::Promoter,
            "TTGACAATTAATCATCGGCTCGTATAATGTGTGGAATTGTGAGCGGATAACAATT",
            "Hybrid trp/lac strong bacterial promoter",
        ),
        (
            "AmpR promoter",
            FeatureKind::Promoter,
            "CGCGGAACCCCTATTTGTTTATTTTTCTAAATACATTCAAATATGTATCCGCTCATGAGACAATAACCCTGATAAATGCTTCAATAATATTGAAAAAGGAAGAGT",
            "TEM-1 beta-lactamase promoter",
        ),
        (
            "CMV core promoter",
            FeatureKind::Promoter,
            "TAGGCGTGTACGGTGGGAGGTCTATATAAGCAGAGCTGGTTTAGTGAACCGTCAGATC",
            "Human cytomegalovirus immediate-early core promoter",
        ),
        (
            "SV40 core promoter",
            FeatureKind::Promoter,
            "GGAGGCCTAGGCTTTTGCAAAAAGCTCCCGGGAGCTTGTATATCCATTTTCGGATCTGATCA",
            "Simian virus 40 early promoter core",
        ),
        (
            "U6 promoter core",
            FeatureKind::Promoter,
            "TATATATCTTGTGGAAAGGACGAAACACC",
            "Human U6 RNA Pol III promoter 3' core",
        ),
        (
            "trpC promoter core",
            FeatureKind::Promoter,
            "AGAAGATGATATTGAAGGAGCACTTTTTGGGCTTGGCTGGAGCTAGTGGAGGTCAACAATGAATGCCTATTTTGG",
            "Aspergillus nidulans trpC fungal promoter core",
        ),
        // --- Terminators & polyA ---
        (
            "T7 terminator",
            FeatureKind::Terminator,
            "TAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG",
            "Bacteriophage T7 transcription terminator",
        ),
        (
            "rrnB T1 terminator",
            FeatureKind::Terminator,
            "CAAATAAAACGAAAGGCTCAGTCGAAAGACTGGGCCTTTCGTTTTATCTGTTGTTTGTCGGTGAACGCTCTC",
            "E. coli rrnB T1 strong transcriptional terminator",
        ),
        (
            "BGH polyA signal",
            FeatureKind::PolyA,
            "CTGTGCCTTCTAGTTGCCAGCCATCTGTTGTTTGCCCCTCCCCCGTGCCTTCCTTGACCCTGGAAGGTGCCACTCCCACTGTCCTTTCCTAATAAAATGAGGAAATTGCATCGCATTGTCTGAGTAGGTGTCATTCTATTCTGGGGGGTGGGGTGGGGCAGGACAGCAAGGGGGAGGATTGGGAAGACAATAGCAGGCATGCTGGGGATGCGGTGGGCTCTATGG",
            "Bovine growth hormone polyadenylation signal",
        ),
        (
            "SV40 polyA signal",
            FeatureKind::PolyA,
            "AACTTGTTTATTGCAGCTTATAATGGTTACAAATAAAGCAATAGCATCACAAATTTCACAAATAAAGCATTTTTTTCACTGCATTCTAGTTGTGGTTTGTCCAAACTCATCAATGTATCTTATCATGTCTG",
            "Simian virus 40 late polyadenylation signal",
        ),
        // --- Origins of Replication ---
        (
            "pUC ori",
            FeatureKind::Origin,
            "TTGAGATCCTTTTTTTCTGCGCGTAATCTGCTGCTTGCAAACAAAAAAACCACCGCTACCAGCGGTGGTTTGTTTGCCGGATCAAGAGCTACCAACTCTTTTTCCGAAGGTAACTGGCTTCAGCAGAGCGCAGATACCAAATACTGTTCTTCTAGTGTAGCCGTAGTTAGGCCACCACTTCAAGAACTCTGTAGCACCGCCTACATACCTCGCTCTGCTAATCCTGTTACCAGTGGCTGCTGCCAGTGGCGATAAGTCGTGTCTTACCGGGTTGGACTCAAGACGATAGTTACCGGATAAGGCGCAGCGGTCGGGCTGAACGGGGGGTTCGTGCACACAGCCCAGCTTGGAGCGAACGACCTACACCGAACTGAGATACCTACAGCGTGAGCTATGAGAAAGCGCCACGCTTCCCGAAGGGAGAAAGGCGGACAGGTATCCGGTAAGCGGCAGGGTCGGAACAGGAGAGCGCACGAGGGAGCTTCCAGGGGGAAACGCCTGGTATCTTTATAGTCCTGTCGGGTTTCGCCACCTCTGACTTGAGCGTCGATTTTTGTGATGCTCGTCAGGGGGGCGGAGCCTATGGAAAA",
            "High-copy ColE1/pUC origin of replication",
        ),
        (
            "p15A ori core",
            FeatureKind::Origin,
            "GCGCTAGCGGAGTGTATACTGGCTTACTATGTTGGCACTGATGAGGGTGTCAGTGAAGTGCTTCATGTGGCAGGAGAAAAAAGGCTGCACCGGTGCGTCAGCAGAATATGTGATACAGGATATATTCCGCTTCCTCGCTCACTGACTCGCTACGCTCGGTCGTTCGACTGCGGCGAGCGGAAATGGCTTACGAACGGGGCGGAGATTTCCTGGAAGATGCCAGGAAGATACTTAACAGGGAAGTGAGAGGGCCGCGGCAAAGCCGTTTTTCCATAGGCTCCGCCCCCCTGACAAGCATCACGAAATCTGACGCTCAAATCAGTGGTGGCGAAACCCGACAGGACTATAAAGATACCAGGCGTTTCCCCCTGGCGGCTCCCTCGTGCGCTCTCCTGTTCCTGCCTTTCGGTTTACCGGTGTCATTCCGCTGTTATGGCCGCGTTTGTCTCATTCCACGCCTGACACTCAGTTCCGGGTAGGCAGTTCGCTCCAAGCTGGACTGTATGCACGAACCCCCCGTTCAGTCCGACCGCTGCGCCTTATCCGGTAACTATCGTCTTGAGTCCAACCCGGAAAGACATGCAAAAGCACCACTGGCAGCAGCCACTGGTAATTGATTTAGAGGAGTTAGTCTTGAAGTCATGCGCCGGTTAAGGCTAAACTGAAAGGACAAGTTTTGGTGACTGCGCTCCTCCAAGCCAGTTACCTCGGTTCAAAGAGTTGGTAGCTCAGAGAACCTTCGAAAAACCGCCCTGCAAGGCGGTTTTTTCGTTTTCAGAGCAAGAGATTACGCGCAGACCAAAACGATCTCAAGAAGATCATCTTATTA",
            "Medium/low-copy p15A plasmid origin of replication",
        ),
        (
            "f1 ori core",
            FeatureKind::Origin,
            "ACGCGCCCTGTAGCGGCGCATTAAGCGCGGCGGGTGTGGTGGTTACGCGCAGCGTGACCGCTACACTTGCCAGCGCCCTAGCGCCCGCTCCTTTCGCTTTCTTCCCTTCCTTTCTCGCCACGTTCGCCGGCTTTCCCCGTCAAGCTCTAAATCGGGGGCTCCCTTTAGGGTTCCGATTTAGTGCTTTACGGCACCTCGACCCCA",
            "Bacteriophage f1 single-stranded DNA origin core",
        ),
        // --- Resistance Markers ---
        (
            "AmpR",
            FeatureKind::Resistance,
            "ATGAGTATTCAACATTTCCGTGTCGCCCTTATTCCCTTTTTTGCGGCATTTTGCCTTCCTGTTTTTGCTCACCCAGAAACGCTGGTGAAAGTAAAAGATGCTGAAGATCAGTTGGGTGCACGAGTGGGTTACATCGAACTGGATCTCAACAGCGGTAAGATCCTTGAGAGTTTTCGCCCCGAAGAACGTTTTCCAATGATGAGCACTTTTAAAGTTCTGCTATGTGGCGCGGTATTATCCCGTATTGACGCCGGGCAAGAGCAACTCGGTCGCCGCATACACTATTCTCAGAATGACTTGGTTGAGTACTCACCAGTCACAGAAAAGCATCTTACGGATGGCATGACAGTAAGAGAATTATGCAGTGCTGCCATAACCATGAGTGATAACACTGCGGCCAACTTACTTCTGACAACGATCGGAGGACCGAAGGAGCTAACCGCTTTTTTGCACAACATGGGGGATCATGTAACTCGCCTTGATCGTTGGGAACCGGAGCTGAATGAAGCCATACCAAACGACGAGCGTGACACCACGATGCCTGTAGCAATGGCAACAACGTTGCGCAAACTATTAACTGGCGAACTACTTACTCTAGCTTCCCGGCAACAATTAATAGACTGGATGGAGGCGGATAAAGTTGCAGGACCACTTCTGCGCTCGGCCCTTCCGGCTGGCTGGTTTATTGCTGATAAATCTGGAGCCGGTGAGCGTGGGTCTCGCGGTATCATTGCAGCACTGGGGCCAGATGGTAAGCCCTCCCGTATCGTAGTTATCTACACGACGGGGAGTCAGGCAACTATGGATGAACGAAATAGACAGATCGCTGAGATAGGTGCCTCACTGATTAAGCATTGGTAA",
            "TEM-1 beta-lactamase (Ampicillin/Carbenicillin resistance)",
        ),
        (
            "KanR (nptII core)",
            FeatureKind::Resistance,
            "ATGATTGAACAAGATGGATTGCACGCAGGTTCTCCGGCCGCTTGGGTGGAGAGGCTATTCGGCTATGACTGGGCACAACAGACAATCGGCTGCTCTGATGCCGCCGTGTTCCGGCTGTCAGCGCAGGGGCGCCCGGTTCTTTTTGTCAAGACCGACCTGTCCGGTGCCCTGAATGAACTGCAGGACGAGGCAGCGCGGCTATCGTGGCTGGCCACGACGGGCGTTCCTTGCGCAGCTGTGCTCGACGTTGTCACTGAAGCGGGAAGGGACTGGCTGCTATTGGGCGAAGTGCCGGGGCAGGATCTCCTGTCATCTCACCTTGCTCCTGCCGAGAAAGTATCCATCATGGCTGATGCAATGCGGCGGCTGCATACGCTTGATCCGGCTACCTGCCCATTCGACCACCAAGCGAAACATCGCATCGAGCGAGCACGTACTCGGATGGAAGCCGGTCTTGTCGATCAGGATGATCTGGACGAAGAGCATCAGGGGCTCGCGCCAGCCGAACTGTTCGCCAGGCTCAAGGCGCGCATGCCCGACGGCGAGGATCTCGTCGTGACCCATGGCGATGCCTGCTTGCCGAATATCATGGTGGAAAATGGCCGCTTTTCTGGATTCATCGACTGTGGCCGGCTGGGTGTGGCGGACCGCTATCAGGACATAGCGTTGGCTACCCGTGATATTGCTGAAGAGCTTGGCGGCGAATGGGCTGACCGCTTCCTCGTGCTTTACGGTATCGCCGCTCCCGATTCGCAGCGCATCGCCTTCTATCGCCTTCTTGACGAGTTCTTCTGA",
            "Neomycin/Kanamycin phosphotransferase II (KanR/NeoR)",
        ),
        (
            "CmR (cat)",
            FeatureKind::Resistance,
            "ATGGAGAAAAAAATCACTGGATATACCACCGTTGATATATCCCAATGGCATCGTAAAGAACATTTTGAGGCATTTCAGTCAGTTGCTCAATGTACCTATAACCAGACCGTTCAGCTGGATATTACGGCCTTTTTAAAGACCGTAAAGAAAAATAAGCACAAGTTTTATCCGGCCTTTATTCACATTCTTGCCCGCCTGATGAATGCTCATCCGGAATTCCGTATGGCAATGAAAGACGGTGAGCTGGTGATATGGGATAGTGTTCACCCTTGTTACACCGTTTTCCATGAGCAAACTGAAACGTTTTCATCGCTCTGGAGTGAATACCACGACGATTTCCGGCAGTTTCTACACATATATTCGCAAGATGTGGCGTGTTACGGTGAAAACCTGGCCTATTTCCCTAAAGGGTTTATTGAGAATATGTTTTTCGTCTCAGCCAATCCCTGGGTGAGTTTCACCAGTTTTGATTTAAACGTGGCCAATATGGACAACTTCTTCGCCCCCGTTTTCACCATGGGCAAATATTATACGCAAGGCGACAAGGTGCTGATGCCGCTGGCGATTCAGGTTCATCATGCCGTTTGTGATGGCTTCCATGTCGGCAGAATGCTTAATGAATTACAACAGTACTGCGATGAGTGGCAGGGCGGGGCGTA",
            "Chloramphenicol acetyltransferase (CmR)",
        ),
        // --- Reporters ---
        (
            "EGFP",
            FeatureKind::Reporter,
            "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACATGAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTCGAGGGCGACACCCTGGTGAACCGCATCGAGCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTGGGGCACAAGCTGGAGTACAACTACAACAGCCACAACGTCTATATCATGGCCGACAAGCAGAAGAACGGCATCAAGGTGAACTTCAAGATCCGCCACAACATCGAGGACGGCAGCGTGCAGCTCGCCGACCACTACCAGCAGAACACCCCCATCGGCGACGGCCCCGTGCTGCTGCCCGACAACCACTACCTGAGCACCCAGTCCGCCCTGAGCAAAGACCCCAACGAGAAGCGCGATCACATGGTCCTGCTGGAGTTCGTGACCGCCGCCGGGATCACTCTCGGCATGGACGAGCTGTACAAG",
            "Enhanced Green Fluorescent Protein",
        ),
        (
            "mCherry",
            FeatureKind::Reporter,
            "ATGGTGAGCAAGGGCGAGGAGGATAACATGGCCATCATCAAGGAGTTCATGCGCTTCAAGGTGCACATGGAGGGCTCCGTGAACGGCCACGAGTTCGAGATCGAGGGCGAGGGCGAGGGCCGCCCCTACGAGGGCACCCAGACCGCCAAGCTGAAGGTGACCAAGGGTGGCCCCCTGCCCTTCGCCTGGGACATCCTGTCCCCTCAGTTCATGTACGGCTCCAAGGCCTACGTGAAGCACCCCGCCGACATCCCCGACTACTTGAAGCTGTCCTTCCCCGAGGGCTTCAAGTGGGAGCGCGTGATGAACTTCGAGGACGGCGGCGTGGTGACCGTGACCCAGGACTCCTCCCTGCAGGACGGCGAGTTCATCTACAAGGTGAAGCTGCGCGGCACCAACTTCCCCTCCGACGGCCCCGTAATGCAGAAGAAGACCATGGGCTGGGAGGCCTCCTCCGAGCGGATGTACCCCGAGGACGGCGCCCTGAAGGGCGAGATCAAGCAGAGGCTGAAGCTGAAGGACGGCGGCCACTACGACGCTGAGGTCAAGACCACCTACAAGGCCAAGAAGCCCGTGCAGCTGCCCGGCGCCTACAACGTCAACATCAAGTTGGACATCACCTCCCACAACGAGGACTACACCATCGTGGAACAGTACGAACGCGCCGAGGGCCGCCACTCCACCGGCGGCATGGACGAGCTGTACAAG",
            "Monomeric red fluorescent protein mCherry",
        ),
        // --- Tags & Motifs ---
        (
            "6xHis",
            FeatureKind::Tag,
            "CACCACCACCACCACCAC",
            "Hexahistidine affinity tag",
        ),
        (
            "FLAG tag",
            FeatureKind::Tag,
            "GACTACAAAGACGATGACGACAAG",
            "DYKDDDDK epitope tag",
        ),
        (
            "HA tag",
            FeatureKind::Tag,
            "TACCCATACGATGTTCCAGATTACGCT",
            "YPYDVPDYA influenza hemagglutinin epitope tag",
        ),
        (
            "Myc tag",
            FeatureKind::Tag,
            "GAACAAAAACTCATCTCAGAAGAGGATCTG",
            "EQKLISEEDL c-Myc epitope tag",
        ),
        (
            "Strep-tag II",
            FeatureKind::Tag,
            "TGGAGCCACCCGCAGTTCGAAAAG",
            "WSHPQFEK streptavidin-binding tag",
        ),
        (
            "NLS (SV40)",
            FeatureKind::Tag,
            "CCAAAGAAGAAGCGTAAGGTA",
            "PKKKRKV SV40 nuclear localization signal",
        ),
        // --- Gateway Recombination Sites (attB / attP / attL / attR) ---
        (
            "attB1",
            FeatureKind::AttSite,
            "ACAAGTTTGTACAAAAAAGCAGGCT",
            "Gateway attB1 recombination site (25 bp)",
        ),
        (
            "attB2",
            FeatureKind::AttSite,
            "ACCCAGCTTTCTTGTACAAAGTGGT",
            "Gateway attB2 recombination site (25 bp)",
        ),
        (
            "attP1 core",
            FeatureKind::AttSite,
            "AAATAATGATTTTATTTTGACTGATAGTGACCTGTTCGTTGCAACAAATTGATGAGCAATGCTTTTTTATAATGCCAACTTTGTACAAAAAAGCTGAACGAGAAACGTAAAATGATATAAATATCAATATATTAAATTAGATTTTGCATAAAAAACAGACTACATAATACTGTAAAACACAACATATCCAGTCACTATG",
            "Gateway attP1 site (Donor vector)",
        ),
        (
            "attP2 core",
            FeatureKind::AttSite,
            "CATAGTGACTGGATATGTTGTGTTTTACAGTATTATGTAGTCTGTTTTTTATGCAAAATCTAATTTAATATATTGATATTTATATCATTTTACGTTTCTCGTTCAGCTTTCTTGTACAAAGTTGGCATTATAAAAAAGCATTGCTCATCAATTTGTTGCAACGAACAGGTCACTATCAGTCAAAATAAAATCATTATTT",
            "Gateway attP2 site (Donor vector)",
        ),
        (
            "attL1 core",
            FeatureKind::AttSite,
            "AAATAATGATTTTATTTTGACTGATAGTGACCTGTTCGTTGCAACAAATTGATGAGCAATGCTTTTTTATAATGCCAACTTTGTACAAAAAAGCAGGCT",
            "Gateway attL1 site (Entry clone)",
        ),
        (
            "attL2 core",
            FeatureKind::AttSite,
            "ACCCAGCTTTCTTGTACAAAGTTGGCATTATAAAAAAGCATTGCTCATCAATTTGTTGCAACGAACAGGTCACTATCAGTCAAAATAAAATCATTATTT",
            "Gateway attL2 site (Entry clone)",
        ),
        (
            "attR1 core",
            FeatureKind::AttSite,
            "ACAAGTTTGTACAAAAAAGCTGAACGAGAAACGTAAAATGATATAAATATCAATATATTAAATTAGATTTTGCATAAAAAACAGACTACATAATACTGTAAAACACAACATATCCAGTCACTATG",
            "Gateway attR1 site (Destination vector)",
        ),
        (
            "attR2 core",
            FeatureKind::AttSite,
            "CATAGTGACTGGATATGTTGTGTTTTACAGTATTATGTAGTCTGTTTTTTATGCAAAATCTAATTTAATATATTGATATTTATATCATTTTACGTTTCTCGTTCAGCTTTCTTGTACAAAGTGGT",
            "Gateway attR2 site (Destination vector)",
        ),
        (
            "loxP",
            FeatureKind::AttSite,
            "ATAACTTCGTATAGCATACATTATACGAAGTTAT",
            "Cre/loxP site-specific recombination motif (34 bp)",
        ),
        (
            "FRT",
            FeatureKind::AttSite,
            "GAAGTTCCTATTCTCTAGAAAGTATAGGAACTTC",
            "FLP/FRT site-specific recombination motif (34 bp)",
        ),
        (
            "MCS (pUC19-like)",
            FeatureKind::MiscFeature,
            "AAGCTTGAATTCGGTACCGGATCCTCTAGAGTCGACCTGCAGGAGCTC",
            "Multiple cloning site polylinker",
        ),
    ];

    entries
        .iter()
        .map(|(name, kind, seq, note)| FeatureTemplate {
            name: (*name).to_string(),
            kind: *kind,
            sequence: sanitize_dna(seq),
            note: (*note).to_string(),
        })
        .collect()
}

/// Load additional user-supplied feature templates from a GenBank (`.gb`/`.gbk`/`.dna`) or multi-FASTA file.
pub fn load_custom_feature_templates(path: &Path) -> Result<Vec<FeatureTemplate>, String> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| format!("Failed to read feature DB '{}': {}", path.display(), e))?;
    let trimmed = text.trim_start();
    if trimmed.starts_with('>') {
        let recs = crate::bio::io::parse_fasta(&text);
        let mut out = Vec::new();
        for (hdr, seq) in recs {
            let clean = sanitize_dna(&seq);
            if clean.len() < 12 {
                continue;
            }
            let name = hdr
                .split_whitespace()
                .next()
                .unwrap_or("CustomFeature")
                .to_string();
            let kind = FeatureKind::from_genbank_key_and_label("misc_feature", &name);
            out.push(FeatureTemplate {
                name,
                kind,
                sequence: clean,
                note: hdr,
            });
        }
        return Ok(out);
    }
    let doc = load_plasmid_from_file(path)?;
    let mut out = Vec::new();
    for f in &doc.features {
        let fseq = doc.extract_feature_seq(f);
        if fseq.len() >= 12 {
            out.push(FeatureTemplate {
                name: f.name.clone(),
                kind: f.kind,
                sequence: fseq,
                note: f.note.clone(),
            });
        }
    }
    Ok(out)
}

/// Run automatic feature annotation (built-in + custom templates + circular-aware ORF detection)
/// directly on `doc`, returning a summary report.
pub fn auto_annotate_plasmid(
    doc: &mut PlasmidDoc,
    options: &AutoAnnotateOptions,
    extra_templates: &[FeatureTemplate],
) -> AutoAnnotateReport {
    let mut report = AutoAnnotateReport::default();
    let seq_len = doc.len();
    if seq_len < 12 {
        return report;
    }

    let mut templates = Vec::new();
    if options.use_builtin_library {
        templates.extend(builtin_feature_library());
    }
    templates.extend(extra_templates.iter().cloned());

    // Build doubled search buffer when circular so origin-spanning features are found naturally
    let doubled = if doc.topology == Topology::Circular {
        format!("{}{}", doc.sequence, doc.sequence)
    } else {
        doc.sequence.clone()
    };
    let hay = doubled.as_bytes();
    let min_id = options.min_identity.clamp(0.75, 1.0);

    for tmpl in &templates {
        let tlen = tmpl.sequence.len();
        if tlen < 12 || tlen > seq_len {
            continue;
        }
        let max_start = if doc.topology == Topology::Circular {
            seq_len
        } else {
            seq_len - tlen + 1
        };

        for (strand, query) in [
            (FeatureStrand::Forward, tmpl.sequence.clone()),
            (FeatureStrand::Reverse, reverse_complement(&tmpl.sequence)),
        ] {
            let qbytes = query.as_bytes();
            let hits = find_template_matches(hay, max_start, qbytes, min_id);
            for (start0, identity) in hits {
                let start_1 = (start0 % seq_len) + 1;
                let end_1 = ((start0 + tlen - 1) % seq_len) + 1;
                if options.deduplicate_existing
                    && has_overlapping_feature(&doc.features, seq_len, start_1, end_1, Some(&tmpl.name))
                {
                    report.skipped_duplicates += 1;
                    continue;
                }
                let id = doc.alloc_feature_id();
                let mut f = PlasmidFeature::new(id, tmpl.name.clone(), tmpl.kind, start_1, end_1, strand);
                f.note = if (identity - 1.0).abs() < 1e-6 {
                    format!("{} [auto-annotated 100%]", tmpl.note)
                } else {
                    format!("{} [auto-annotated {:.1}%]", tmpl.note, identity * 100.0)
                };
                report.added_names.push(f.name.clone());
                doc.features.push(f);
                report.added_library_features += 1;
            }
        }
    }

    // Optional circular-aware ORF detection for unannotated coding regions
    if options.detect_orfs && options.min_orf_aa >= 30 {
        let orfs = detect_orfs(doc, options.min_orf_aa);
        for mut orf in orfs {
            if options.deduplicate_existing
                && has_overlapping_coding_feature(&doc.features, seq_len, orf.start_1based, orf.end_1based)
            {
                report.skipped_duplicates += 1;
                continue;
            }
            orf.id = doc.alloc_feature_id();
            report.added_names.push(orf.name.clone());
            doc.features.push(orf);
            report.added_orf_features += 1;
        }
    }

    if report.added_library_features > 0 || report.added_orf_features > 0 {
        doc.sort_features();
        doc.dirty = true;
    }
    report
}

/// Seed-accelerated mismatch-tolerant substring search returning `(start_0based, identity)`.
fn find_template_matches(
    hay: &[u8],
    max_start: usize,
    needle: &[u8],
    min_identity: f64,
) -> Vec<(usize, f64)> {
    let nlen = needle.len();
    if nlen == 0 || max_start == 0 || hay.len() < nlen {
        return Vec::new();
    }
    let max_mismatches = ((1.0 - min_identity) * nlen as f64).floor() as usize;

    // Exact match fast path (also used when max_mismatches == 0)
    let mut raw_hits: Vec<(usize, f64)> = Vec::new();
    if max_mismatches == 0 {
        let mut i = 0usize;
        while i < max_start && i + nlen <= hay.len() {
            if &hay[i..i + nlen] == needle {
                raw_hits.push((i, 1.0));
                i += nlen;
            } else {
                i += 1;
            }
        }
        return raw_hits;
    }

    // Pigeonhole k-mer seed filtering: split needle into 2 or 3 non-overlapping seeds of length 8..12
    let seed_len = (nlen / 3).clamp(8, 12).min(nlen);
    let seed_offsets = [0usize, nlen / 2 - seed_len / 2, nlen - seed_len];
    let mut visited = vec![false; max_start];

    for &soff in &seed_offsets {
        let seed = &needle[soff..soff + seed_len];
        let mut pos = 0usize;
        while pos + seed_len <= hay.len() {
            if &hay[pos..pos + seed_len] == seed {
                if pos >= soff {
                    let cand_start = pos - soff;
                    if cand_start < max_start && cand_start + nlen <= hay.len() && !visited[cand_start]
                    {
                        visited[cand_start] = true;
                        let mut mism = 0usize;
                        for k in 0..nlen {
                            if hay[cand_start + k] != needle[k] {
                                mism += 1;
                                if mism > max_mismatches {
                                    break;
                                }
                            }
                        }
                        if mism <= max_mismatches {
                            let id = (nlen - mism) as f64 / nlen as f64;
                            if id >= min_identity {
                                raw_hits.push((cand_start, id));
                            }
                        }
                    }
                }
            }
            pos += 1;
        }
    }

    // Non-maximum suppression within overlapping spans
    raw_hits.sort_by(|a, b| {
        b.1.partial_cmp(&a.1)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| a.0.cmp(&b.0))
    });
    let mut kept: Vec<(usize, f64)> = Vec::new();
    for (s, id) in raw_hits {
        if !kept.iter().any(|(ks, _)| s.abs_diff(*ks) < nlen / 2) {
            kept.push((s, id));
        }
    }
    kept.sort_by_key(|(s, _)| *s);
    kept
}

/// Detect canonical ATG-initiated ORFs (>= `min_orf_aa` amino acids) on both strands,
/// supporting circular wrap-around across origin.
pub fn detect_orfs(doc: &PlasmidDoc, min_orf_aa: usize) -> Vec<PlasmidFeature> {
    let n = doc.len();
    let min_bp = min_orf_aa * 3;
    if n < min_bp + 3 {
        return Vec::new();
    }
    let mut out = Vec::new();
    let mut orf_idx = 1usize;

    let scan_strand = |seq: &str,
                       strand: FeatureStrand,
                       out: &mut Vec<PlasmidFeature>,
                       orf_idx: &mut usize| {
        let buf = if doc.topology == Topology::Circular {
            format!("{}{}", seq, seq)
        } else {
            seq.to_string()
        };
        let bytes = buf.as_bytes();
        let limit = if doc.topology == Topology::Circular { n } else { n.saturating_sub(2) };

        for frame in 0..3 {
            let mut pos = frame;
            let mut active_start: Option<usize> = None;
            while pos + 3 <= bytes.len() {
                if active_start.is_none() && pos >= limit {
                    break;
                }
                let codon = &bytes[pos..pos + 3];
                if active_start.is_none() {
                    if codon == b"ATG" {
                        active_start = Some(pos);
                    }
                } else if codon == b"TAA" || codon == b"TAG" || codon == b"TGA" {
                    let s0 = active_start.unwrap();
                    let orf_len = (pos + 3) - s0;
                    if orf_len >= min_bp && orf_len <= n {
                        let aa_len = (orf_len / 3).saturating_sub(1);
                        let (start_1, end_1) = match strand {
                            FeatureStrand::Forward => {
                                ((s0 % n) + 1, ((s0 + orf_len - 1) % n) + 1)
                            }
                            FeatureStrand::Reverse => {
                                // Map reverse-complement coordinate [s0, s0+orf_len-1] back to forward 1-based coords
                                let rc_end0 = (s0 + orf_len - 1) % n;
                                let rc_start0 = s0 % n;
                                let fwd_start_1 = n - rc_end0;
                                let fwd_end_1 = n - rc_start0;
                                (fwd_start_1, fwd_end_1)
                            }
                            FeatureStrand::None => ((s0 % n) + 1, ((s0 + orf_len - 1) % n) + 1),
                        };
                        let mut f = PlasmidFeature::new(
                            format!("orf_{}", *orf_idx),
                            format!("ORF_{} ({} aa)", *orf_idx, aa_len),
                            FeatureKind::Cds,
                            start_1,
                            end_1,
                            strand,
                        );
                        f.note = format!(
                            "Auto-detected ORF ({} bp, {} aa, frame {}{})",
                            orf_len,
                            aa_len,
                            strand.symbol(),
                            frame + 1
                        );
                        *orf_idx += 1;
                        out.push(f);
                    }
                    active_start = None;
                } else if let Some(s0) = active_start {
                    if (pos + 3) - s0 > n {
                        active_start = None;
                    }
                }
                pos += 3;
            }
        }
    };

    scan_strand(&doc.sequence, FeatureStrand::Forward, &mut out, &mut orf_idx);
    let rc_seq = reverse_complement(&doc.sequence);
    scan_strand(&rc_seq, FeatureStrand::Reverse, &mut out, &mut orf_idx);
    out
}

fn feature_overlap_bp(seq_len: usize, s1: usize, e1: usize, s2: usize, e2: usize) -> usize {
    if seq_len == 0 {
        return 0;
    }
    let to_intervals = |s: usize, e: usize| -> Vec<(usize, usize)> {
        if s <= e {
            vec![(s, e)]
        } else {
            vec![(s, seq_len), (1, e)]
        }
    };
    let iv1 = to_intervals(s1, e1);
    let iv2 = to_intervals(s2, e2);
    let mut ov = 0usize;
    for (a1, b1) in &iv1 {
        for (a2, b2) in &iv2 {
            let lo = (*a1).max(*a2);
            let hi = (*b1).min(*b2);
            if lo <= hi {
                ov += hi - lo + 1;
            }
        }
    }
    ov
}

fn has_overlapping_feature(
    existing: &[PlasmidFeature],
    seq_len: usize,
    start_1: usize,
    end_1: usize,
    cand_name: Option<&str>,
) -> bool {
    let cand_len = if start_1 <= end_1 {
        end_1 - start_1 + 1
    } else {
        (seq_len - start_1 + 1) + end_1
    };
    if cand_len == 0 {
        return true;
    }
    for f in existing {
        let flen = f.len_bp(seq_len);
        let ov = feature_overlap_bp(seq_len, start_1, end_1, f.start_1based, f.end_1based);
        let ratio = ov as f64 / cand_len.min(flen).max(1) as f64;
        if ratio >= 0.85 {
            if let Some(cn) = cand_name {
                if f.name.eq_ignore_ascii_case(cn) || ratio >= 0.95 {
                    return true;
                }
            } else {
                return true;
            }
        }
    }
    false
}

fn has_overlapping_coding_feature(
    existing: &[PlasmidFeature],
    seq_len: usize,
    start_1: usize,
    end_1: usize,
) -> bool {
    let cand_len = if start_1 <= end_1 {
        end_1 - start_1 + 1
    } else {
        (seq_len - start_1 + 1) + end_1
    };
    for f in existing {
        if matches!(
            f.kind,
            FeatureKind::Cds | FeatureKind::Resistance | FeatureKind::Reporter
        ) {
            let ov = feature_overlap_bp(seq_len, start_1, end_1, f.start_1based, f.end_1based);
            if ov as f64 / cand_len.max(1) as f64 >= 0.65 {
                return true;
            }
        }
    }
    false
}
