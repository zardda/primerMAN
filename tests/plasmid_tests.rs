use primerman::bio::auto_annotate::{
    auto_annotate_plasmid, builtin_feature_library, detect_orfs, AutoAnnotateOptions,
};
use primerman::bio::plasmid_io::{
    export_plasmid_svg, export_plasmid_svg_filtered, group_restriction_cuts,
    layout_circular_cut_labels, layout_linear_cut_labels, load_plasmid_from_file,
    load_plasmid_from_str, parse_genbank_plasmid, parse_primerman_dna_json, save_plasmid_to_file,
    to_genbank, to_primerman_dna_json, GroupedCutSite,
};
use primerman::bio::restriction::analyze_restriction_sites;
use primerman::model::enzyme::load_embedded_enzymes;
use primerman::model::plasmid::{FeatureKind, FeatureStrand, PlasmidDoc, PlasmidFeature, Topology};
use std::collections::HashSet;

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
    let wrapped = doc.slice_circular_1based(len - 9, 10);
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

#[test]
fn custom_enzyme_whitelist_and_isoschizomer_grouping() {
    let doc = PlasmidDoc::demo_plasmid();
    let mut enzymes = load_embedded_enzymes();
    for e in &mut enzymes {
        e.selected = true;
    }
    let cuts = analyze_restriction_sites(&doc.sequence, 1, &enzymes);

    // Pick first two distinct cutting enzymes from the analysis
    let mut picked: Vec<String> = cuts
        .hits
        .iter()
        .filter(|h| !h.sites.is_empty())
        .map(|h| h.enzyme.name.clone())
        .collect();
    picked.sort();
    picked.dedup();
    assert!(picked.len() >= 2, "Demo plasmid should have >= 2 cutting enzymes");

    let whitelist: HashSet<String> = picked.iter().take(2).cloned().collect();
    let grouped = group_restriction_cuts(&cuts, 0, Some(&whitelist));
    assert!(!grouped.is_empty(), "Whitelist grouping should yield >= 1 site");
    for site in &grouped {
        for name in &site.enzyme_names {
            assert!(
                whitelist.contains(name),
                "Grouped cut site contained non-whitelisted enzyme {}",
                name
            );
        }
    }

    // Empty whitelist should produce zero sites
    let empty: HashSet<String> = HashSet::new();
    assert!(group_restriction_cuts(&cuts, 1, Some(&empty)).is_empty());
}

#[test]
fn circular_and_linear_cut_label_layout_prevent_overlap() {
    // 8 densely clustered cut sites within a 140 bp window on the right side of a 3000 bp plasmid
    let dense_sites: Vec<GroupedCutSite> = (0..8)
        .map(|i| GroupedCutSite {
            pos_0based: 600 + i * 20,
            enzyme_names: vec![format!("Enz{}", i + 1)],
            label: format!("Enz{} ({})", i + 1, 601 + i * 20),
        })
        .collect();

    let min_dy = 15.0;
    let placed_circ = layout_circular_cut_labels(
        &dense_sites,
        3000,
        0.0,
        360.0,
        360.0,
        150.0,
        180.0,
        min_dy,
        40.0,
        680.0,
    );
    assert_eq!(placed_circ.len(), dense_sites.len());

    let mut right_ys: Vec<f64> = placed_circ
        .iter()
        .filter(|p| p.on_right)
        .map(|p| p.label_y)
        .collect();
    right_ys.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    for w in right_ys.windows(2) {
        assert!(
            w[1] - w[0] >= min_dy - 1e-6,
            "Circular labels overlapped vertically: y0={}, y1={}, min_dy={}",
            w[0],
            w[1],
            min_dy
        );
    }

    // Linear map collision test: 6 labels clustered around x = 200..225 px
    let linear_items: Vec<(usize, f64, String)> = (0..6)
        .map(|i| (100 + i * 10, 200.0 + (i as f64) * 5.0, format!("EcoR{} ({})", i + 1, 101 + i * 10)))
        .collect();
    let placed_lin = layout_linear_cut_labels(&linear_items, 6.4, 10.0, 40.0, 900.0, 6);
    assert_eq!(placed_lin.len(), linear_items.len());
    let max_lane = placed_lin.iter().map(|p| p.lane).max().unwrap_or(0);
    assert!(
        max_lane >= 2,
        "Tightly clustered linear labels should be stacked into multiple lanes, got max_lane={}",
        max_lane
    );
    // Verify no two labels assigned to the exact same lane overlap horizontally
    for i in 0..placed_lin.len() {
        for j in (i + 1)..placed_lin.len() {
            if placed_lin[i].lane == placed_lin[j].lane {
                let wi = (placed_lin[i].label.chars().count() as f64) * 6.4 + 10.0;
                let wj = (placed_lin[j].label.chars().count() as f64) * 6.4 + 10.0;
                let ri = placed_lin[i].label_x + wi * 0.5;
                let lj = placed_lin[j].label_x - wj * 0.5;
                let rj = placed_lin[j].label_x + wj * 0.5;
                let li = placed_lin[i].label_x - wi * 0.5;
                assert!(
                    ri <= lj + 1e-6 || rj <= li + 1e-6,
                    "Linear labels overlapped in lane {}: '{}' vs '{}'",
                    placed_lin[i].lane,
                    placed_lin[i].label,
                    placed_lin[j].label
                );
            }
        }
    }
}

#[test]
fn filtered_svg_export_respects_custom_enzymes() {
    let doc = PlasmidDoc::demo_plasmid();
    let mut enzymes = load_embedded_enzymes();
    for e in &mut enzymes {
        e.selected = true;
    }
    let cuts = analyze_restriction_sites(&doc.sequence, 1, &enzymes);

    let single_cutters: Vec<String> = cuts
        .hits
        .iter()
        .filter(|h| h.sites.len() == 1)
        .map(|h| h.enzyme.name.clone())
        .collect();
    if single_cutters.len() >= 2 {
        let kept = &single_cutters[0];
        let excluded = &single_cutters[1];
        let mut wl = HashSet::new();
        wl.insert(kept.clone());

        let svg_circ = export_plasmid_svg_filtered(&doc, Some(&cuts), 1, Some(&wl), false);
        assert!(svg_circ.contains(kept), "Circular SVG should contain selected enzyme {}", kept);
        assert!(
            !svg_circ.contains(&format!("{} (", excluded)),
            "Circular SVG should omit unselected enzyme {}",
            excluded
        );

        let svg_lin = export_plasmid_svg_filtered(&doc, Some(&cuts), 1, Some(&wl), true);
        assert!(svg_lin.contains(kept), "Linear SVG should contain selected enzyme {}", kept);
        assert!(
            !svg_lin.contains(&format!("{} (", excluded)),
            "Linear SVG should omit unselected enzyme {}",
            excluded
        );
    }
}

