use primerman::bio::search::{run_primer_search, SearchProgress};
use primerman::model::md_note::{parse_markdown_blocks, MdBlock};
use primerman::model::plasmid::{PlasmidDoc, Topology};
use primerman::model::preferences::Preferences;
use primerman::model::primer_map::{build_pcr_primer_map, MapFeature, MapPrimer, PrimerMapSpec};
use primerman::model::search_params::SearchCriteria;
use std::sync::atomic::AtomicBool;
use std::sync::{Arc, Mutex};

#[test]
fn primer_map_markdown_roundtrip_and_ref_slice() {
    let spec = PrimerMapSpec {
        title: "Test KO Map".to_string(),
        subtitle: "Unit test locus".to_string(),
        kind: "knockout".to_string(),
        chrom: "Chr2".to_string(),
        start_1: 101,
        end_1: 140,
        strand: '+',
        ref_seq: "ATGCCCCGTTACGGAGAATGTATCGATATGAGGTGGGAAC".to_string(),
        warnings: vec!["Check specificity".to_string()],
        features: vec![MapFeature {
            name: "TargetGene".to_string(),
            kind: "gene".to_string(),
            start_1: 111,
            end_1: 130,
            strand: '+',
            color: Some("#16a34a".to_string()),
            note: "CDS".to_string(),
        }],
        primers: vec![MapPrimer {
            name: "G1_1F".to_string(),
            start_1: 101,
            end_1: 110,
            strand: '+',
            seq_full: "ATGCCCCGTT".to_string(),
            seq_core: "ATGCCCCGTT".to_string(),
            tail: None,
            tm_c: 59.5,
            gc_pct: 60.0,
            hp_dg: 0.0,
            hd_dg: 0.0,
            note: "Upstream".to_string(),
        }],
        amplicons: Vec::new(),
    };

    assert_eq!(
        spec.slice_ref_1based(101, 110).as_deref(),
        Some("ATGCCCCGTT")
    );
    assert_eq!(
        spec.slice_ref_1based(111, 115).as_deref(),
        Some("ACGGA")
    );

    let md = spec.to_markdown();
    assert!(md.contains("```primerman-map"));
    assert!(md.contains("<details><summary><b>G1_1F</b>"));
    assert!(md.contains("<details><summary><b>TargetGene</b>"));

    let blocks = parse_markdown_blocks(&md);
    let parsed_map = blocks.into_iter().find_map(|b| match b {
        MdBlock::PrimerMap { spec, .. } => Some(spec),
        _ => None,
    });
    let round = parsed_map.expect("expected MdBlock::PrimerMap");
    assert_eq!(round.title, spec.title);
    assert_eq!(round.chrom, "Chr2");
    assert_eq!(round.primers.len(), 1);
    assert_eq!(round.features.len(), 1);
    assert_eq!(round.slice_ref_1based(101, 110).as_deref(), Some("ATGCCCCGTT"));
}

#[test]
fn build_pcr_primer_map_on_sample_cds() {
    let template = concat!(
        "ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAG",
        "ACAGGGGGGCCCCAGGGCTCCAGGCGGTGCTTGTTCCTCAGCCTCTTCTCCTTCCTGATC",
        "GTGGCAGGCGCCACCACGCTCTTCTGCCTGCTGCACTTTGGAGTGATCGGCCCCCAGAGG",
        "GAAGAGTTCCCCAGGGACCTCTCTCTAATCAGCCCTCTGGCCCAGGCAGTCAGATCATCT",
        "TCTCGAACCCCGAGTGACAAGCCTGTAGCCCATGTTGTAGCAAACCCTCAAGCTGAGGGG",
        "CAGCTCCAGTGGCTGAACCGCCGGGCCAATGCCCTCCTGGCCAATGGCGTGGAGCTGAGA"
    );
    let prefs = Preferences::default();
    let mut criteria = SearchCriteria::default();
    criteria.sense_from_seq_no = 1;
    criteria.sense_to_seq_no = 180;
    criteria.antisense_from_seq_no = 181;
    criteria.antisense_to_seq_no = template.len() as i32;
    criteria.product_min = 120;
    criteria.product_max = 360;

    let cancel = AtomicBool::new(false);
    let progress = Arc::new(Mutex::new(SearchProgress::default()));
    let results = run_primer_search(template, 1, &criteria, &prefs, None, None, &[], &cancel, &progress);
    let pair = results.pairs.first().expect("expected at least one PCR pair");
    let spec = build_pcr_primer_map("Sample_TNF", template, 1, pair, &[]);
    assert_eq!(spec.primers.len(), 2);
    assert_eq!(spec.amplicons.len(), 1);
    assert_eq!(spec.ref_seq.len(), template.len());
    let md = spec.to_markdown();
    assert!(md.contains("```primerman-map"));
}

#[test]
fn plasmid_circular_wrap_selection_slice() {
    let seq = "AAACCCGGGTTT"; // 12 bp
    let doc = PlasmidDoc::new("MiniCirc", seq, Topology::Circular);
    assert_eq!(doc.slice_circular_1based(4, 6), "CCC");
    // Wrap-around across 1 bp origin: bases 10..12 ("TTT") + 1..3 ("AAA")
    assert_eq!(doc.slice_circular_1based(10, 3), "TTTAAA");
}

#[test]
fn cli_primer_search_md_out_writes_interactive_map() {
    let out_path = std::env::temp_dir().join("primerman_test_pcr_map.md");
    let _ = std::fs::remove_file(&out_path);
    let template = concat!(
        "ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAG",
        "ACAGGGGGGCCCCAGGGCTCCAGGCGGTGCTTGTTCCTCAGCCTCTTCTCCTTCCTGATC",
        "GTGGCAGGCGCCACCACGCTCTTCTGCCTGCTGCACTTTGGAGTGATCGGCCCCCAGAGG",
        "GAAGAGTTCCCCAGGGACCTCTCTCTAATCAGCCCTCTGGCCCAGGCAGTCAGATCATCT",
        "TCTCGAACCCCGAGTGACAAGCCTGTAGCCCATGTTGTAGCAAACCCTCAAGCTGAGGGG",
        "CAGCTCCAGTGGCTGAACCGCCGGGCCAATGCCCTCCTGGCCAATGGCGTGGAGCTGAGA"
    );
    let args = serde_json::json!({
        "template": template,
        "product_min": 120,
        "product_max": 360,
        "top": 2,
        "md_out": out_path.to_string_lossy().to_string(),
    });
    let res = primerman::cli::handlers::handle_primer_search(&args)
        .expect("cli primer_search should succeed");
    assert!(res.get("md_out").and_then(|v| v.as_str()).is_some());
    let text = std::fs::read_to_string(&out_path).expect("md_out file should exist");
    assert!(text.contains("```primerman-map"));
    assert!(text.contains("<details><summary>"));
    let _ = std::fs::remove_file(&out_path);
}

#[test]
fn markdown_details_and_table_parse_natively() {
    let md = concat!(
        "# Header\n\n",
        "| Primer | Len | Sequence |\n",
        "| :--- | :-: | :--- |\n",
        "| `1F` | 20 | `TGGAAGAGGGATGGATAGGA` |\n\n",
        "<details><summary><b>3' Homology Arm (P2)</b> [flank_down] (1..12, +, 12 bp)</summary>\n\n",
        "```dna\nATGCCCCGTTAC\n```\n\n",
        "</details>\n"
    );
    let blocks = parse_markdown_blocks(md);

    let table = blocks.iter().find_map(|b| match b {
        MdBlock::Table { headers, rows, .. } => Some((headers, rows)),
        _ => None,
    });
    let (headers, rows) = table.expect("expected MdBlock::Table");
    assert_eq!(headers, &vec!["Primer", "Len", "Sequence"]);
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0][0], "1F");

    let det = blocks.iter().find_map(|b| match b {
        MdBlock::Details {
            summary,
            default_open,
            body_blocks,
            ..
        } => Some((summary, *default_open, body_blocks)),
        _ => None,
    });
    let (summary, open, inner) = det.expect("expected MdBlock::Details");
    assert!(!open);
    assert_eq!(summary, "3' Homology Arm (P2) [flank_down] (1..12, +, 12 bp)");
    assert!(!summary.contains('<'));
    assert!(inner
        .iter()
        .any(|b| matches!(b, MdBlock::CodeBlock { is_dna: true, .. })));
    assert!(!blocks.iter().any(|b| match b {
        MdBlock::Paragraph { spans, .. } => spans
            .iter()
            .any(|s| format!("{s:?}").contains("</details>")),
        _ => false,
    }));
}

#[test]
fn cli_format_md_returns_interactive_markdown_directly() {
    let template = concat!(
        "ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAG",
        "ACAGGGGGGCCCCAGGGCTCCAGGCGGTGCTTGTTCCTCAGCCTCTTCTCCTTCCTGATC",
        "GTGGCAGGCGCCACCACGCTCTTCTGCCTGCTGCACTTTGGAGTGATCGGCCCCCAGAGG",
        "GAAGAGTTCCCCAGGGACCTCTCTCTAATCAGCCCTCTGGCCCAGGCAGTCAGATCATCT",
        "TCTCGAACCCCGAGTGACAAGCCTGTAGCCCATGTTGTAGCAAACCCTCAAGCTGAGGGG",
        "CAGCTCCAGTGGCTGAACCGCCGGGCCAATGCCCTCCTGGCCAATGGCGTGGAGCTGAGA"
    );
    let args: Vec<String> = vec![
        "primer", "search",
        "--template", template,
        "--product-min", "120",
        "--product-max", "360",
        "--top", "2",
        "--format", "md",
    ]
    .into_iter()
    .map(String::from)
    .collect();
    let outcome = primerman::cli::run_cli(&args);
    assert_eq!(outcome.exit_code, 0);
    let rendered = outcome.render();
    assert!(rendered.starts_with("# PCR Primer Map:"));
    assert!(rendered.contains("```primerman-map"));
    assert!(rendered.contains("<details><summary>"));
}
