use primerman::bio::cloning::{
    demo_gateway_insert, demo_gateway_pdest, demo_gateway_pdonr, demo_gibson_parts,
    demo_golden_gate_parts, design_gateway_attb_primers, design_gibson_assembly,
    design_golden_gate_primers, ends_are_compatible, export_gel_svg, gel_relative_migration,
    lookup_type_iis, simulate_digest, simulate_gateway_bp, simulate_gateway_lr,
    simulate_gibson_direct_overlaps, simulate_golden_gate, simulate_ligation, GelLadder,
    GibsonFragment, GoldenGatePart,
};
use primerman::model::enzyme::load_embedded_enzymes;
use primerman::model::plasmid::{PlasmidDoc, Topology};
use primerman::model::preferences::Preferences;

fn pick_enzymes(names: &[&str]) -> Vec<primerman::model::enzyme::RestrictionEnzyme> {
    let all = load_embedded_enzymes();
    names
        .iter()
        .map(|n| {
            let mut e = all
                .iter()
                .find(|x| x.name.eq_ignore_ascii_case(n))
                .unwrap_or_else(|| panic!("Enzyme '{}' not found in embedded DB", n))
                .clone();
            e.selected = true;
            e
        })
        .collect()
}

#[test]
fn restriction_digest_conserves_length_and_simulates_agarose_gel() {
    let doc = PlasmidDoc::demo_plasmid();
    let total = doc.len();

    // Single unique cutter linearizes circular plasmid into 1 full-length fragment
    let eco = pick_enzymes(&["EcoRI"]);
    let d1 = simulate_digest(&doc, &eco);
    assert_eq!(d1.fragments.len(), 1);
    assert_eq!(d1.fragments[0].length, total);
    assert!(d1.linearized);

    // Double digest with EcoRI + XhoI yields 2 fragments summing to total length
    let dbl = pick_enzymes(&["EcoRI", "XhoI"]);
    let d2 = simulate_digest(&doc, &dbl);
    assert_eq!(d2.fragments.len(), 2);
    let sum: usize = d2.fragments.iter().map(|f| f.length).sum();
    assert_eq!(sum, total);

    // Linear DNA with 1 EcoRI cut yields 2 fragments summing to total length
    let mut lin = doc.clone();
    lin.topology = Topology::Linear;
    let d_lin = simulate_digest(&lin, &eco);
    assert_eq!(d_lin.fragments.len(), 2);
    let sum_lin: usize = d_lin.fragments.iter().map(|f| f.length).sum();
    assert_eq!(sum_lin, total);

    // Ferguson mobility monotonicity: smaller bands migrate farther (larger y_frac)
    let y_3000 = gel_relative_migration(3000, 1.0);
    let y_1000 = gel_relative_migration(1000, 1.0);
    let y_300 = gel_relative_migration(300, 1.0);
    assert!(y_3000 < y_1000 && y_1000 < y_300);

    // Gel SVG export
    let svg = export_gel_svg(
        &[("EcoRI+XhoI".to_string(), d2.fragments.iter().map(|f| f.length).collect())],
        GelLadder::OneKbPlus,
        1.0,
    );
    assert!(svg.starts_with("<svg"));
    assert!(svg.contains("</svg>"));
    assert!(svg.contains("EcoRI+XhoI"));
}

#[test]
fn directional_sticky_and_isocaudomer_ligation() {
    let vec_doc = PlasmidDoc::demo_plasmid();
    let dbl = pick_enzymes(&["EcoRI", "XhoI"]);
    let vec_digest = simulate_digest(&vec_doc, &dbl);
    let vec_backbone = vec_digest
        .fragments
        .iter()
        .max_by_key(|f| f.length)
        .expect("backbone");

    // Create a linear insert flanked by EcoRI (5') and XhoI (3')
    let ins_core = "ATGGCTAGCAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTGTTGAATTAGATGGTGATGTTAATGGGCACAAATTTTCTGTCAGTGGAGAGGGTGAAGGTGATGCAACATACGGAAAACTTACCCTTAAATTTATTTGCACTACTGGAAAACTACCTGTTCCATGGCCAACACTTGTCACTACTCTGACCTATGGTGTTCAATGCTTTTCCCGTTATCCGGATCACATGAAACGGCATGACTTTTTCAAG";
    let ins_seq = format!("GCATGAATTC{}CTCGAGGCAT", ins_core);
    let ins_doc = PlasmidDoc::new("TestInsert", ins_seq, Topology::Linear);
    let ins_digest = simulate_digest(&ins_doc, &dbl);
    let ins_frag = ins_digest
        .fragments
        .iter()
        .max_by_key(|f| f.length)
        .expect("insert fragment");

    let lig = simulate_ligation(vec_backbone, ins_frag, "pUC19_NewInsert")
        .expect("Directional EcoRI+XhoI ligation should succeed");
    assert!(lig.directional, "EcoRI + XhoI should be directional");
    assert_eq!(lig.products.len(), 1);
    assert_eq!(
        lig.products[0].plasmid.len(),
        vec_backbone.length + ins_frag.length
    );

    // Isocaudomer compatibility: BamHI (G^GATCC, overhang GATC) vs BglII (A^GATCT, overhang GATC)
    let bam_doc = PlasmidDoc::new("Bam", "AAAAAAAAGGATCCAAAAAAAA".to_string(), Topology::Linear);
    let bgl_doc = PlasmidDoc::new("Bgl", "AAAAAAAAAGATCTAAAAAAAA".to_string(), Topology::Linear);
    let bam_d = simulate_digest(&bam_doc, &pick_enzymes(&["BamHI"]));
    let bgl_d = simulate_digest(&bgl_doc, &pick_enzymes(&["BglII"]));
    assert!(ends_are_compatible(
        &bam_d.fragments[0].right_end,
        &bgl_d.fragments[1].left_end
    ));
}

#[test]
fn golden_gate_simulation_and_primer_design() {
    let bsai = lookup_type_iis("BsaI");
    assert_eq!(bsai.overhang_len(), 4);

    // 1. Direct simulation on built-in Golden Gate demo parts
    let parts = demo_golden_gate_parts();
    let res = simulate_golden_gate(&parts, bsai, "pGG_Demo")
        .expect("Demo Golden Gate assembly should succeed");
    assert!(res.assembled_plasmid.len() > 200);
    assert_eq!(res.assembled_plasmid.topology, Topology::Circular);
    assert_eq!(res.ordered_parts.len(), parts.len());

    // 2. Auto-design primers for 2 raw parts and feed amplicons into simulate_golden_gate
    let prefs = Preferences::default();
    let p1_raw = "CTGAAAGGAGGAACTATATCCGGATTGGCGAATGGGACGCGCCCTGTAGCGGCGCATTAAGCGCGGCGGGTGTGGTGGTTACGCGCAGCGTGACCGCTACACTTGCCAGCGCCCTAGCGCCCGCTCCTTTCGCTTTCTTCCCTTCCTTTCTCGCCACGTTCGCCGGCTTTCCCCGTCAAGCTCTAAATCGGGGG";
    let p2_raw = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGTAA";

    let pr1 = design_golden_gate_primers("Backbone", p1_raw, bsai, "GGAG", "AATG", 60.0, &prefs)
        .expect("design p1");
    let pr2 = design_golden_gate_primers("CDS", p2_raw, bsai, "AATG", "GGAG", 60.0, &prefs)
        .expect("design p2");
    assert!(pr1.fwd_primer.contains("GGTCTC"));
    assert!(pr2.rev_primer.contains("GGTCTC"));

    let designed_parts = vec![
        GoldenGatePart {
            name: "Backbone".to_string(),
            sequence: pr1.amplicon_with_sites,
            is_vector_backbone: false,
            features: Vec::new(),
        },
        GoldenGatePart {
            name: "CDS".to_string(),
            sequence: pr2.amplicon_with_sites,
            is_vector_backbone: false,
            features: Vec::new(),
        },
    ];
    let assembled = simulate_golden_gate(&designed_parts, bsai, "pGG_PrimerDesigned")
        .expect("Primer-designed Golden Gate should assemble cleanly");
    assert_eq!(assembled.ordered_parts.len(), 2);
}

#[test]
fn gibson_assembly_primer_design_and_direct_overlap_simulation() {
    let prefs = Preferences::default();
    let frags = demo_gibson_parts();

    // 1. Auto-design overlap primers + assemble
    let res = design_gibson_assembly(&frags, 24, 60.0, true, "pGibson_Demo", &prefs)
        .expect("Gibson design should succeed");
    assert_eq!(res.primers.len(), frags.len());
    assert_eq!(res.junctions.len(), frags.len());
    let expected_len: usize = frags.iter().map(|f| f.sequence.len()).sum();
    assert_eq!(res.assembled_plasmid.len(), expected_len);
    for p in &res.primers {
        assert!(p.fwd_full.len() > p.fwd_anneal_3p.len());
        assert!(p.rev_full.len() > p.rev_anneal_3p.len());
    }

    // 2. Direct overlap simulation using pre-overlapped sequences
    let ov = 24usize;
    let s1 = &frags[0].sequence;
    let s2 = &frags[1].sequence;
    let direct_frags = vec![
        GibsonFragment {
            name: "FragA".to_string(),
            sequence: format!("{}{}", s1, &s2[..ov]),
            features: Vec::new(),
        },
        GibsonFragment {
            name: "FragB".to_string(),
            sequence: format!("{}{}", s2, &s1[..ov]),
            features: Vec::new(),
        },
    ];
    let direct = simulate_gibson_direct_overlaps(&direct_frags, 20, true, "pGibson_Direct", &prefs)
        .expect("Direct Gibson overlap simulation should succeed");
    assert_eq!(direct.assembled_plasmid.len(), s1.len() + s2.len());
}

#[test]
fn gateway_attb_primers_bp_and_lr_recombination_chain() {
    let prefs = Preferences::default();
    let cds = demo_gateway_insert();
    let pdonr = demo_gateway_pdonr();
    let pdest = demo_gateway_pdest();

    // 1. Design attB1 / attB2 primers
    let pr = design_gateway_attb_primers("GOI", &cds, true, 60.0, &prefs)
        .expect("attB primer design should succeed");
    assert!(pr.fwd_attb1_primer.contains("ACAAGTTTGTACAAAAAAGCAGGCT"));
    assert!(pr.attb_flanked_pcr_product.contains(&cds));

    // 2. BP Clonase: attB PCR x pDONR -> pENTR (attL1-GOI-attL2)
    let bp = simulate_gateway_bp(&pr.attb_flanked_pcr_product, &pdonr, "pENTR_GOI")
        .expect("BP reaction should succeed");
    assert_eq!(bp.product_plasmid.topology, Topology::Circular);
    assert!(bp.product_plasmid.sequence.contains(&cds));
    assert!(bp.byproduct_plasmid.len() > 0);

    // 3. LR Clonase: pENTR x pDEST -> Expression Clone (attB1-GOI-attB2)
    let lr = simulate_gateway_lr(&bp.product_plasmid, &pdest, "pEXP_GOI")
        .expect("LR reaction should succeed");
    assert_eq!(lr.product_plasmid.topology, Topology::Circular);
    assert!(lr.product_plasmid.sequence.contains(&cds));
    assert!(lr.byproduct_plasmid.len() > 0);
}

#[test]
fn dual_site_insertion_updates_map_and_designs_two_homology_primer_pairs() {
    use primerman::bio::cloning::insert_between_restriction_sites;
    use primerman::model::iupac::reverse_complement;
    use primerman::model::plasmid::FeatureKind;

    let prefs = Preferences::default();
    let vec_doc = PlasmidDoc::demo_plasmid();
    let ecori_pos = vec_doc.sequence.find("GAATTC").expect("EcoRI present") + 1;
    let hindiii_pos = vec_doc.sequence.find("AAGCTT").expect("HindIII present") + 1;

    // 1. Circular normal shorter-arc insertion between EcoRI and HindIII
    let insert_seq = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAG";
    let res = insert_between_restriction_sites(
        &vec_doc,
        "EcoRI",
        ecori_pos,
        "HindIII",
        hindiii_pos,
        true,
        "mTag_Insert",
        insert_seq,
        false,
        FeatureKind::Cds,
        20,
        60.0,
        &prefs,
    )
    .expect("dual-site insertion should succeed");

    assert_eq!(res.recombinant_plasmid.topology, Topology::Circular);
    assert_eq!(res.recombinant_plasmid.len(), res.retained_backbone_len + insert_seq.len());
    assert_eq!(
        res.recombinant_plasmid.sequence[res.insert_start_1based - 1..res.insert_end_1based],
        *insert_seq
    );
    assert!(res
        .recombinant_plasmid
        .features
        .iter()
        .any(|f| f.name == "mTag_Insert" && f.start_1based == res.insert_start_1based));
    // Retained vector features (AmpR / pUC ori) should still exist in remapped map
    assert!(res
        .recombinant_plasmid
        .features
        .iter()
        .any(|f| f.name.to_ascii_lowercase().contains("amp")));

    // Verify Pair 1 (Insert-F/R) homology arms match recombinant vector flanks
    let rec = &res.recombinant_plasmid;
    assert_eq!(res.insert_pair.fwd.homology_len, 20);
    assert_eq!(res.insert_pair.rev.homology_len, 20);
    let left_vec_arm = rec.slice_circular_0based(
        (res.insert_start_1based - 1 + rec.len() - 20) % rec.len(),
        res.insert_start_1based - 1,
    );
    let right_vec_arm = rec.slice_circular_0based(
        res.insert_end_1based % rec.len(),
        (res.insert_end_1based + 20) % rec.len(),
    );
    assert_eq!(res.insert_pair.fwd.homology_arm_5p, left_vec_arm);
    assert_eq!(res.insert_pair.rev.homology_arm_5p, reverse_complement(&right_vec_arm));
    assert!(insert_seq.starts_with(&res.insert_pair.fwd.anneal_core_3p));
    assert!(reverse_complement(insert_seq).starts_with(&res.insert_pair.rev.anneal_core_3p));

    // 2. Linear vector dual-site insertion
    let mut lin_doc = vec_doc.clone();
    lin_doc.topology = Topology::Linear;
    let lin_res = insert_between_restriction_sites(
        &lin_doc,
        "EcoRI",
        ecori_pos,
        "HindIII",
        hindiii_pos,
        true,
        "Lin_GOI",
        insert_seq,
        true,
        FeatureKind::Reporter,
        18,
        60.0,
        &prefs,
    )
    .expect("linear dual-site insertion should succeed");
    assert_eq!(lin_res.recombinant_plasmid.topology, Topology::Linear);
    assert_eq!(
        lin_res.recombinant_plasmid.sequence[lin_res.insert_start_1based - 1..lin_res.insert_end_1based],
        reverse_complement(insert_seq)
    );
    assert_eq!(lin_res.insert_pair.fwd.homology_len, 18);
    assert_eq!(lin_res.insert_pair.rev.homology_len, 18);
}
