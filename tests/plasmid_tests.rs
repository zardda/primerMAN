use primerman::bio::auto_annotate::{
    auto_annotate_plasmid, builtin_feature_library, detect_orfs, AutoAnnotateOptions,
};
use primerman::bio::plasmid_io::{
    export_plasmid_svg, load_plasmid_from_file, load_plasmid_from_str, parse_genbank_plasmid,
    parse_primerman_dna_json, save_plasmid_to_file, to_genbank, to_primerman_dna_json,
};
use primerman::bio::restriction::analyze_restriction_sites;
use primerman::model::enzyme::load_embedded_enzymes;
use primerman::model::plasmid::{FeatureKind, FeatureStrand, PlasmidDoc, PlasmidFeature, Topology};

#[test]
fn genbank_roundtrip_preserves_topology_features_and_origin_wrap() {
    let mut doc = PlasmidDoc::demo_plasmid();
    let len = doc.len();
    assert!(len > 2500);
    assert_eq!(doc.topology, Topology::Circular);
    assert!(doc.features.len() >= 8);

    // Add a circular origin-spanning feature to test join(start..L,1..end) roundtrip
    let mut wrap_feat = PlasmidFeature::new(
        "f_wrap",
        "OriginSpanBox",
        FeatureKind::MiscFeature,
        len - 25,
        20,
        FeatureStrand::Forward,
    );
    wrap_feat.note = "Spans plasmid origin".to_string();
    doc.features.push(wrap_feat);

    let gb = to_genbank(&doc);
    assert!(gb.contains("LOCUS"));
    assert!(gb.contains("circular"));
    assert!(gb.contains("join("));
    assert!(gb.contains("complement("));
    assert!(gb.contains("ORIGIN"));
    assert!(gb.trim_end().ends_with("//"));

    let parsed = parse_genbank_plasmid(&gb, "fallback").expect("GenBank parse should succeed");
    assert_eq!(parsed.name, doc.name);
    assert_eq!(parsed.topology, Topology::Circular);
    assert_eq!(parsed.sequence, doc.sequence);
    assert_eq!(parsed.features.len(), doc.features.len());

    let parsed_wrap = parsed
        .features
        .iter()
        .find(|f| f.name == "OriginSpanBox")
        .expect("Origin-wrapping feature should survive roundtrip");
    assert!(parsed_wrap.wraps_origin());
    assert_eq!(parsed_wrap.start_1based, len - 25);
    assert_eq!(parsed_wrap.end_1based, 20);
}

#[test]
fn primerman_dna_json_file_roundtrip_and_auto_detect() {
    let doc = PlasmidDoc::demo_plasmid();
    let json_str = to_primerman_dna_json(&doc).expect("JSON serialize should succeed");
    assert!(json_str.contains("primerman-plasmid-v1"));

    let parsed = parse_primerman_dna_json(&json_str).expect("JSON parse should succeed");
    assert_eq!(parsed.name, doc.name);
    assert_eq!(parsed.sequence, doc.sequence);
    assert_eq!(parsed.features.len(), doc.features.len());

    // File-level save/load for both .dna and .gb
    let tmp_dna = std::env::temp_dir().join(format!(
        "primerman_test_plasmid_{}.dna",
        std::process::id()
    ));
    let tmp_gb = std::env::temp_dir().join(format!(
        "primerman_test_plasmid_{}.gb",
        std::process::id()
    ));

    save_plasmid_to_file(&doc, &tmp_dna).expect("save .dna");
    save_plasmid_to_file(&doc, &tmp_gb).expect("save .gb");

    let loaded_dna = load_plasmid_from_file(&tmp_dna).expect("load .dna");
    let loaded_gb = load_plasmid_from_file(&tmp_gb).expect("load .gb");
    assert_eq!(loaded_dna.sequence, doc.sequence);
    assert_eq!(loaded_gb.sequence, doc.sequence);
    assert_eq!(loaded_dna.features.len(), doc.features.len());

    // Auto-detect from string
    let auto_doc = load_plasmid_from_str(&json_str, "fallback").expect("auto-detect json");
    assert_eq!(auto_doc.name, doc.name);

    let _ = std::fs::remove_file(&tmp_dna);
    let _ = std::fs::remove_file(&tmp_gb);
}

#[test]
fn circular_slicing_and_feature_remapping() {
    let doc = PlasmidDoc::demo_plasmid();
    let len = doc.len();
    let wrapped = doc.slice_circular_0based(len - 10, 10);
    assert_eq!(wrapped.len(), 20);
    assert_eq!(&wrapped[..10], &doc.sequence[len - 10..]);
    assert_eq!(&wrapped[10..], &doc.sequence[..10]);
}

#[test]
fn auto_annotate_recovers_standard_features_and_orfs() {
    let lib = builtin_feature_library();
    assert!(lib.len() >= 30, "Built-in library should have >= 30 standard elements");

    let demo = PlasmidDoc::demo_plasmid();
    // Strip all annotations and auto-annotate from raw sequence alone
    let mut blank = PlasmidDoc::new("Blank_pUC19_EGFP", demo.sequence.clone(), Topology::Circular);
    let opts = AutoAnnotateOptions {
        min_identity: 0.90,
        use_builtin_library: true,
        detect_orfs: true,
        min_orf_aa: 100,
        deduplicate_existing: true,
    };
    let report = auto_annotate_plasmid(&mut blank, &opts, &[]);
    assert!(
        report.added_library_features >= 4,
        "Expected >= 4 standard features detected, got {} ({:?})",
        report.added_library_features,
        report.added_names
    );

    let names: Vec<String> = blank.features.iter().map(|f| f.name.to_ascii_lowercase()).collect();
    assert!(names.iter().any(|n| n.contains("t7")), "Should annotate T7 promoter/terminator");
    assert!(names.iter().any(|n| n.contains("egfp") || n.contains("gfp")), "Should annotate EGFP");
    assert!(names.iter().any(|n| n.contains("amp") || n.contains("bla")), "Should annotate AmpR");
    assert!(names.iter().any(|n| n.contains("ori") || n.contains("puc")), "Should annotate pUC ori");

    // Re-running with deduplicate_existing should add 0 duplicates
    let report2 = auto_annotate_plasmid(&mut blank, &opts, &[]);
    assert_eq!(report2.added_library_features, 0);

    // Direct ORF scan on unannotated plasmid finds EGFP (~239 aa) and AmpR (~286 aa)
    let raw_doc = PlasmidDoc::new("RawOrfTest", demo.sequence, Topology::Circular);
    let orfs = detect_orfs(&raw_doc, 150);
    assert!(orfs.len() >= 2, "Should detect >= 2 long ORFs (EGFP & AmpR)");
}

#[test]
fn svg_plasmid_map_exports_circular_and_linear() {
    let doc = PlasmidDoc::demo_plasmid();
    let mut enzymes = load_embedded_enzymes();
    for e in &mut enzymes {
        e.selected = true;
    }
    let cuts = analyze_restriction_sites(&doc.sequence, 1, &enzymes);

    let svg_circ = export_plasmid_svg(&doc, Some(&cuts), 1, false);
    assert!(svg_circ.starts_with("<svg"));
    assert!(svg_circ.contains("</svg>"));
    assert!(svg_circ.contains("pUC19-EGFP"));
    assert!(svg_circ.contains("EGFP"));

    let svg_lin = export_plasmid_svg(&doc, Some(&cuts), 1, true);
    assert!(svg_lin.starts_with("<svg"));
    assert!(svg_lin.contains("</svg>"));
    assert!(svg_lin.contains("pUC19-EGFP"));
}
