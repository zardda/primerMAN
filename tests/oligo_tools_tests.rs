use primerman::bio::io::parse_genbank;
use primerman::bio::oligo_tools::{
    build_3p_weight_vector, calc_oligo_tm, complementarity_with_dna, compute_planar_fold_layout,
    export_fold_svg, fold_dna_mfe_zuker, pcr_step1_filter, pcr_step2_refine,
    run_mispriming_analysis, search_oligo_db_against_dna, two_primer_complementarity,
    FOLD_PAIR_DIST,
};
use primerman::model::enzyme::load_embedded_enzymes;
use primerman::model::iupac::reverse_complement;
use primerman::model::oligo::{
    HybridizationType, MisprimingParams, OligoDatabase, OligoRecord, OligoTmParams, PcrSortBy,
    PcrStep1Params, PcrStep2Params, RestrictionSiteFilter,
};

// Public-domain human TNF-alpha coding sequence (NCBI RefSeq NM_000594)
const SAMPLE_TNF_CDS: &str = "ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAGACAGGGGGGCCCCAGGGCTCCAGGCGGTGCTTGTTCCTCAGCCTCTTCTCCTTCCTGATCGTGGCAGGCGCCACCACGCTCTTCTGCCTGCTGCACTTTGGAGTGATCGGCCCCCAGAGGGAAGAGTTCCCCAGGGACCTCTCTCTAATCAGCCCTCTGGCCCAGGCAGTCAGATCATCTTCTCGAACCCCGAGTGACAAGCCTGTAGCCCATGTTGTAGCAAACCCTCAAGCTGAGGGGCAGCTCCAGTGGCTGAACCGCCGGGCCAATGCCCTCCTGGCCAATGGCGTGGAGCTGAGAGATAACCAGCTGGTGGTGCCATCAGAGGGCCTGTACCTCATCTACTCCCAGGTCCTCTTCAAGGGCCAAGGCTGCCCCTCCACCCATGTGCTCCTCACCCACACCATCAGCCGCATCGCCGTCTCCTACCAGACCAAGGTCAACCTCCTCTCTGCCATCAAGAGCCCCTGCCAGAGGGAGACCCCAGAGGGGGCTGAGGCCAAGCCCTGGTATGAGCCCATCTATCTGGGAGGGGTCTTCCAGCTGGAGAAGGGTGACCGACTCAGCGCTGAGATCAATCGGCCCGACTATCTCGACTTTGCCGAGTCTGGGCAGGTCTACTTTGGGATCATTGCCCTGTGA";

#[test]
fn test_odb_roundtrip_and_length_query() {
    let mut db = OligoDatabase::default();
    db.records.push(OligoRecord::new(
        "Demo_Fwd".to_string(),
        "Sample_TNF_CDS".to_string(),
        "Forward primer".to_string(),
        "GACTGCCACTTCCTCGATGAAGG".to_string(),
    ));
    db.records.push(OligoRecord::new(
        "Demo_Rev".to_string(),
        "Sample_TNF_CDS".to_string(),
        "Reverse primer".to_string(),
        "CCACTTTCACAGGCACAGGAGCA".to_string(),
    ));
    db.records.push(OligoRecord::new(
        "Demo_Short".to_string(),
        "Sample_TNF_CDS".to_string(),
        "Short oligo".to_string(),
        "TTTGACTGCCACTTCCTCGA".to_string(),
    ));

    let bytes = db.to_odb_bytes();
    let parsed = OligoDatabase::parse_odb_bytes(&bytes, "roundtrip.odb".to_string())
        .expect("failed to parse round-tripped ODB");
    assert_eq!(parsed.records.len(), 3);
    for (orig, rt) in db.records.iter().zip(parsed.records.iter()) {
        assert_eq!(orig.name, rt.name);
        assert_eq!(orig.source, rt.source);
        assert_eq!(orig.memo, rt.memo);
        assert_eq!(orig.length, rt.length);
        assert_eq!(orig.seq, rt.seq);
    }

    assert!(OligoDatabase::matches_length_query(23, "23"));
    assert!(!OligoDatabase::matches_length_query(20, "23"));
    assert!(OligoDatabase::matches_length_query(23, ">20"));
    assert!(OligoDatabase::matches_length_query(20, "<23"));
}

#[test]
fn test_oligo_text_import_export_roundtrip() {
    let mut db = OligoDatabase::default();
    let sample = "//\nNAME PrimerA\nSOURCE Demo seq\nMEMO PCR primer\nLENGTH 23\nGC% 56.5\nTM 57.0\nSEQ GACTGCCACTTCCTCGATGAAGG\n//\nNAME PrimerB\nSEQ CCACTTTCACAGGCACAGGAGCA\n";
    let added = db.import_text(sample);
    assert_eq!(added, 2);
    assert_eq!(db.records[0].length, 23);
    assert_eq!(db.records[1].name, "PrimerB");

    let exported = db.export_text();
    let mut db2 = OligoDatabase::default();
    let added2 = db2.import_text(&exported);
    assert_eq!(added2, 2);
    assert_eq!(db2.records[0].seq, db.records[0].seq);
    assert_eq!(db2.records[1].seq, db.records[1].seq);
}

#[test]
fn test_seq_origin_text_loader() {
    let text = "SEQ   DEMO_SEQ  60 bp\nORIGIN\n    1 ATGAGCACTG AAAGCATGAT CCGGGACGTG\n   31 GAGCTGGCCG AGGAGGCGCT CCCCAAGAAG\n//\n";
    let (header, dna) = parse_genbank(text);
    assert!(header.contains("DEMO_SEQ"));
    assert_eq!(dna.len(), 60);
    assert!(dna.starts_with("ATGAGCACTG"));
}

#[test]
fn test_three_tm_methods() {
    let seq = "GACTGCCACTTCCTCGATGAAGG";
    let p_dd = OligoTmParams::default(); // 50 nM, 50 mM, D:D, 0% formamide, 0 mm
    let r_dd = calc_oligo_tm(seq, &p_dd);
    assert_eq!(r_dd.length, 23);
    assert_eq!(r_dd.gc_at_tm, 72.0);
    // 81.5 + 16.6*log10(0.05) + 0.41*56.52 - 500/23 = 61.34 °C
    assert!((r_dd.hyb_tm - 61.34).abs() < 0.2, "got hyb_tm={}", r_dd.hyb_tm);
    assert!(r_dd.thermo_tm > 50.0 && r_dd.thermo_tm < 75.0, "got thermo_tm={}", r_dd.thermo_tm);
    assert!(r_dd.mw_kda > 6.5 && r_dd.mw_kda < 7.5);

    let mut p_form = p_dd.clone();
    p_form.formamide_pct = 20.0;
    let r_form = calc_oligo_tm(seq, &p_form);
    assert!(r_form.hyb_tm < r_dd.hyb_tm);

    let mut p_mm = p_dd.clone();
    p_mm.mismatch_count = 2;
    let r_mm = calc_oligo_tm(seq, &p_mm);
    assert!(r_mm.hyb_tm < r_dd.hyb_tm);

    let mut p_dr = p_dd.clone();
    p_dr.hyb_type = HybridizationType::DnaRna;
    let r_dr = calc_oligo_tm(seq, &p_dr);
    let mut p_rr = p_dd.clone();
    p_rr.hyb_type = HybridizationType::RnaRna;
    p_rr.formamide_pct = 20.0;
    let r_rr = calc_oligo_tm(seq, &p_rr);
    assert!(r_dr.hyb_tm > 0.0 && r_rr.hyb_tm > 0.0);
}

#[test]
fn test_mfe_zuker_folding() {
    let seq = "GGGGGGAAAACCCCCC";
    let res = fold_dna_mfe_zuker(seq);
    assert_eq!(res.seq.len(), seq.len());
    assert_eq!(res.dot_bracket.len(), seq.len());
    assert!(res.min_dg_kcal < -2.0, "expected stable hairpin ΔG, got {}", res.min_dg_kcal);
    assert!(!res.pairs.is_empty());

    let open = res.dot_bracket.chars().filter(|&c| c == '(').count();
    let close = res.dot_bracket.chars().filter(|&c| c == ')').count();
    assert_eq!(open, close);
    assert_eq!(open, res.pairs.len());
}

#[test]
fn test_dna_and_two_primer_complementarity() {
    let primer = &SAMPLE_TNF_CDS[10..31];
    let hits = complementarity_with_dna(primer, SAMPLE_TNF_CDS, 10);
    assert!(!hits.is_empty());
    assert_eq!(hits[0].match_len, 21);

    let p1 = "TGGGGACCAACGTGTGATGGC";
    let p2 = "TGGGGACCATTAACTTAATTC";
    let two = two_primer_complementarity(p1, p2, 25.0);
    assert!(two.max_cont_len >= 4);
    assert!(two.max_discont_len >= two.max_cont_len);
    assert!(two.cont_dg < 0.0);
}

#[test]
fn test_mispriming_weighted_dp() {
    let primer = "GACTGCCACTTCCTCGATGAAGG";
    let w = build_3p_weight_vector(primer.len(), &MisprimingParams::default());
    assert_eq!(*w.last().unwrap(), 10.0);
    assert_eq!(w[0], 1.0);
    assert_eq!(w[primer.len() - 9], 2.0);

    let mut p_mm3 = primer.as_bytes().to_vec();
    p_mm3[primer.len() - 1] = b'T';
    let mut p_mm5 = primer.as_bytes().to_vec();
    p_mm5[0] = b'C';
    let template = format!(
        "TTTTTTTTTTTT{}TTTTTTTTTTTT{}TTTTTTTTTTTT{}TTTTTTTTTTTT",
        primer,
        String::from_utf8(p_mm3).unwrap(),
        String::from_utf8(p_mm5).unwrap(),
    );

    let params = MisprimingParams {
        scan_both_strands: true,
        auto_cutoff: false,
        cutoff_score: 40.0,
        ..Default::default()
    };
    let hits = run_mispriming_analysis(primer, &template, &params);
    assert!(hits.len() >= 2, "expected exact and 5'-mm sites");
    assert_eq!(hits[0].pos_1based, 13);
    assert!((hits[0].pct_max - 100.0).abs() < 1e-3);
    if let (Some(h5), Some(h3)) = (
        hits.iter().find(|h| h.pos_1based > 50),
        hits.iter().find(|h| h.pos_1based > 25 && h.pos_1based < 50),
    ) {
        assert!(h5.score > h3.score);
    }
}

#[test]
fn test_pcr_3step_wizard_on_sample_tnf() {
    let step1 = PcrStep1Params {
        product_min: 180,
        product_max: 600,
        sense_from: 1,
        sense_to: SAMPLE_TNF_CDS.len(),
        anti_from: 1,
        anti_to: SAMPLE_TNF_CDS.len(),
        len_min: 18,
        len_max: 24,
        tm_min: 52.0,
        tm_max: 72.0,
        gc_min: 35.0,
        gc_max: 70.0,
        max_3p_dimer: 4,
        max_polyn: 4,
        max_hairpin_bp: 4,
        unique_3p_len: 0,
        ..Default::default()
    };
    let (sense, anti) = pcr_step1_filter(SAMPLE_TNF_CDS, &step1);
    assert!(!sense.is_empty() && !anti.is_empty(), "expected Step 1 candidates");

    let step2 = PcrStep2Params {
        max_primer_interaction: 8,
        max_tm_diff: 4.0,
        check_mispriming: false,
        mispriming_cutoff: 90.0,
        restriction_filter: RestrictionSiteFilter::Ignore,
    };
    let enzymes = load_embedded_enzymes();
    let pairs = pcr_step2_refine(
        SAMPLE_TNF_CDS,
        &sense,
        &anti,
        &step1,
        &step2,
        &enzymes,
        PcrSortBy::ProductSize,
    );
    assert!(
        !pairs.is_empty(),
        "expected Step 2 refined pairs (sense={}, anti={})",
        sense.len(),
        anti.len()
    );
    assert!(pairs[0].product_size >= 180 && pairs[0].product_size <= 600);
}

#[test]
fn test_oligo_db_search_in_memory() {
    let fwd = SAMPLE_TNF_CDS[0..22].to_string();
    let rev = reverse_complement(&SAMPLE_TNF_CDS[SAMPLE_TNF_CDS.len() - 22..]);
    let mut db = OligoDatabase::default();
    db.records.push(OligoRecord::new(
        "Demo_Fwd_1".to_string(),
        "Sample_TNF_CDS".to_string(),
        "Fwd".to_string(),
        fwd,
    ));
    db.records.push(OligoRecord::new(
        "Demo_Rev_1".to_string(),
        "Sample_TNF_CDS".to_string(),
        "Rev".to_string(),
        rev,
    ));
    let hits = search_oligo_db_against_dna(
        &db,
        &[("Sample_TNF_CDS".to_string(), SAMPLE_TNF_CDS.to_string())],
        0,
    );
    assert!(hits.iter().any(|h| h.oligo_name == "Demo_Fwd_1" && h.strand_plus && h.pos_1based == 1));
    assert!(hits.iter().any(|h| h.oligo_name == "Demo_Rev_1" && !h.strand_plus));
}

#[test]
fn test_2d_fold_layout_and_svg() {
    let cases = [
        ("polyA", "AAAAAAAAAAAA"),
        ("single_hairpin", "GGGGGGAAAACCCCCC"),
        ("internal_loop", "GGGGGAAAGGAAAACCCAAATCCCCC"),
        ("tandem_double_hairpin", "GGGGAAACCCCAAAAGGGGAAACCCC"),
    ];
    for (name, seq) in cases {
        let res = fold_dna_mfe_zuker(seq);
        let layout = compute_planar_fold_layout(&res.seq, &res.pairs);
        assert_eq!(layout.coords.len(), res.seq.len(), "case {}", name);
        for &(x, y) in &layout.coords {
            assert!(x.is_finite() && y.is_finite(), "NaN/inf coord in {}", name);
        }
        assert!(layout.max_x > layout.min_x, "degenerate width in {}", name);

        for &(i, j) in &res.pairs {
            let (xi, yi) = layout.coords[i];
            let (xj, yj) = layout.coords[j];
            let dist = ((xj - xi).powi(2) + (yj - yi).powi(2)).sqrt();
            assert!(
                (dist - FOLD_PAIR_DIST).abs() < 1.5,
                "case {} pair ({},{}) dist={} != {}",
                name,
                i,
                j,
                dist,
                FOLD_PAIR_DIST
            );
        }

        let svg = export_fold_svg(&res, &layout);
        assert!(svg.starts_with("<svg"), "invalid svg header in {}", name);
        assert!(svg.contains("</svg>"), "missing closing svg tag in {}", name);
        assert!(svg.contains("dG ="), "missing dG label in {}", name);
        assert!(svg.contains("5'") && svg.contains("3'"), "missing 5'/3' labels in {}", name);
    }
}
