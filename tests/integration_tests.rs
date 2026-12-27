use primerman::bio::align::{run_multiple_alignment, AlignParams};
use primerman::bio::motif_scan::analyze_motifs;
use primerman::bio::restriction::analyze_restriction_sites;
use primerman::bio::search::{run_primer_search, SearchProgress};
use primerman::bio::structure::{
    calc_pair_rating, calc_single_rating, find_dimers, find_hairpins,
};
use primerman::bio::thermo::{
    calc_dg, calc_hybridization_time, calc_optical_activity, calc_primer_tm, calc_product_tm,
    calc_ta_opt, internal_stability_5mers,
};
use primerman::model::codon::{
    back_translate_protein, load_embedded_codon_tables, translate_dna,
};
use primerman::model::enzyme::{load_embedded_enzymes, OverhangType};
use primerman::model::iupac::{idx_from_seq_number, reverse_complement, seq_number_at};
use primerman::model::motif::load_embedded_motifs;
use primerman::model::preferences::Preferences;
use primerman::model::search_params::{SearchCriteria, SearchMode, SearchType};
use primerman::model::sequence::SeqType;
use std::sync::atomic::AtomicBool;
use std::sync::{Arc, Mutex};

// Public-domain human TNF-alpha coding sequence (NCBI RefSeq NM_000594)
const SAMPLE_TNF_CDS: &str = "ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAGACAGGGGGGCCCCAGGGCTCCAGGCGGTGCTTGTTCCTCAGCCTCTTCTCCTTCCTGATCGTGGCAGGCGCCACCACGCTCTTCTGCCTGCTGCACTTTGGAGTGATCGGCCCCCAGAGGGAAGAGTTCCCCAGGGACCTCTCTCTAATCAGCCCTCTGGCCCAGGCAGTCAGATCATCTTCTCGAACCCCGAGTGACAAGCCTGTAGCCCATGTTGTAGCAAACCCTCAAGCTGAGGGGCAGCTCCAGTGGCTGAACCGCCGGGCCAATGCCCTCCTGGCCAATGGCGTGGAGCTGAGAGATAACCAGCTGGTGGTGCCATCAGAGGGCCTGTACCTCATCTACTCCCAGGTCCTCTTCAAGGGCCAAGGCTGCCCCTCCACCCATGTGCTCCTCACCCACACCATCAGCCGCATCGCCGTCTCCTACCAGACCAAGGTCAACCTCCTCTCTGCCATCAAGAGCCCCTGCCAGAGGGAGACCCCAGAGGGGGCTGAGGCCAAGCCCTGGTATGAGCCCATCTATCTGGGAGGGGTCTTCCAGCTGGAGAAGGGTGACCGACTCAGCGCTGAGATCAATCGGCCCGACTATCTCGACTTTGCCGAGTCTGGGCAGGTCTACTTTGGGATCATTGCCCTGTGA";

#[test]
fn test_embedded_data_tables_complete() {
    let enzymes = load_embedded_enzymes();
    assert!(enzymes.len() >= 180, "expected >= 180 open-domain enzymes, got {}", enzymes.len());

    let ecori = enzymes.iter().find(|e| e.name == "EcoRI").expect("EcoRI missing");
    assert_eq!(ecori.recognition_seq, "GAATTC");
    assert_eq!(ecori.overhang_type, OverhangType::FivePrime);
    assert_eq!(ecori.overhang_seq, "AATT");

    let psti = enzymes.iter().find(|e| e.name == "PstI").expect("PstI missing");
    assert_eq!(psti.recognition_seq, "CTGCAG");
    assert_eq!(psti.overhang_type, OverhangType::ThreePrime);
    assert_eq!(psti.overhang_seq, "TGCA");

    let smai = enzymes.iter().find(|e| e.name == "SmaI").expect("SmaI missing");
    assert_eq!(smai.recognition_seq, "CCCGGG");
    assert_eq!(smai.overhang_type, OverhangType::Blunt);

    let noti = enzymes.iter().find(|e| e.name == "NotI").expect("NotI missing");
    assert_eq!(noti.recognition_seq, "GCGGCCGC");
    assert_eq!(noti.overhang_type, OverhangType::FivePrime);

    let hindiii = enzymes.iter().find(|e| e.name == "HindIII").expect("HindIII missing");
    assert_eq!(hindiii.recognition_seq, "AAGCTT");

    let motifs = load_embedded_motifs();
    assert!(motifs.len() >= 55, "expected >= 55 open-domain motifs, got {}", motifs.len());
    assert!(motifs.iter().any(|m| m.name == "-10" && m.pattern == "TATAAT"));
    assert!(motifs.iter().any(|m| m.name == "TATA_Box"));
    assert!(motifs.iter().any(|m| m.name == "Kozak"));
    assert!(motifs.iter().any(|m| m.name == "PolyA_Signal"));

    let codons = load_embedded_codon_tables();
    assert_eq!(codons.len(), 8, "expected all 8 NCBI genetic code tables");
    for t in &codons {
        let mut all_codons: Vec<&str> = t
            .slots
            .iter()
            .flat_map(|s| s.codons.iter().map(|c| c.as_str()))
            .collect();
        assert_eq!(all_codons.len(), 64, "codon table {} must have 64 codons", t.name);
        all_codons.sort();
        all_codons.dedup();
        assert_eq!(all_codons.len(), 64, "codon table {} must have 64 unique codons", t.name);
    }
}

#[test]
fn test_sequence_numbering_skips_zero() {
    assert_eq!(seq_number_at(-2, 0), -2);
    assert_eq!(seq_number_at(-2, 1), -1);
    assert_eq!(seq_number_at(-2, 2), 1);
    assert_eq!(seq_number_at(-2, 3), 2);
    assert_eq!(idx_from_seq_number(-2, 0, 10), None);
    assert_eq!(idx_from_seq_number(-2, 1, 10), Some(2));
}

#[test]
fn test_thermodynamics_formulas() {
    let prefs = Preferences::default();
    let na_eq = prefs.total_na_eq_mm();
    assert!((na_eq - 204.919).abs() < 0.05, "got na_eq={}", na_eq);

    let oligo = "ATGCGTACGTACGTTAGCGA";
    let tm = calc_primer_tm(oligo, &prefs);
    assert!(tm > 45.0 && tm < 80.0, "unexpected primer Tm={}", tm);

    let prod = "ATGCGTACGTACGTTAGCGACCGGTTAA".repeat(10);
    let prod_tm = calc_product_tm(&prod, &prefs);
    assert!(prod_tm > 65.0 && prod_tm < 95.0, "unexpected product Tm={}", prod_tm);

    let ta = calc_ta_opt(58.0, 60.0, 82.0);
    assert!((ta - (0.3 * 58.0 + 0.7 * 82.0 - 25.0)).abs() < 1e-6);

    let dg = calc_dg(-9100.0, -24.0, 25.0);
    assert!((dg - (-1.9444)).abs() < 0.01, "got dg={}", dg);

    let stabs = internal_stability_5mers(oligo, 25.0);
    assert_eq!(stabs.len(), oligo.len() - 4);

    let opt = calc_optical_activity(oligo);
    assert!(opt.mw > 5000.0 && opt.ug_per_od > 20.0 && opt.nmol_per_od > 3.0);

    let (t_half, t_90) = calc_hybridization_time(20, 250.0);
    assert!(t_half > 0.0 && (t_90 / t_half - 9.0).abs() < 1e-6);
}

#[test]
fn test_secondary_structures_and_ratings() {
    // Classic hairpin with 6 bp GC stem and 4 nt loop
    let hp_seq = "GGGGGGAAAACCCCCC";
    let hps = find_hairpins(hp_seq, 25.0);
    assert!(!hps.is_empty(), "expected hairpin on {}", hp_seq);
    assert!(hps[0].dg < 0.0);
    assert!(hps[0].is_3prime, "stem reaches 3' end, expected 3' penalty flag");

    // Self-complementary palindromic dimer
    let dm_seq = "ACGTGCATGCACGT";
    let dms = find_dimers(dm_seq, dm_seq, true, 25.0);
    assert!(!dms.is_empty(), "expected self dimer");
    assert!(dms[0].dg < 0.0);

    // Cross dimer between primer and its exact reverse complement
    let a = "GCTAGCGATCGTACGTAC";
    let b = reverse_complement(a);
    let cds = find_dimers(a, &b, false, 25.0);
    assert!(!cds.is_empty() && cds[0].dg < -15.0);

    let prefs = Preferences::default();
    let w = &prefs.rating_weights;
    assert_eq!(w.dimer, 1.5);
    assert_eq!(w.hairpin, 1.5);
    assert_eq!(w.false_priming, 1.5);
    assert_eq!(w.tm_diff, 1.5);
    assert_eq!(w.cross_dimer, 1.5);

    let single_r = calc_single_rating(&hps, &dms, &[], w);
    let expected_s =
        (100.0 - (dms[0].dg.abs() * w.dimer + hps[0].dg.abs() * w.hairpin)).clamp(0.0, 100.0);
    assert!((single_r - expected_s).abs() < 1e-6);

    let pair_r = calc_pair_rating(90.0, 80.0, 60.0, 58.0, &cds, w);
    let expected_p =
        (85.0 - 2.0 * w.tm_diff - cds[0].dg.abs() * w.cross_dimer).clamp(0.0, 100.0);
    assert!((pair_r - expected_p).abs() < 1e-6);
}

#[test]
fn test_translation_and_back_translation() {
    let tables = load_embedded_codon_tables();
    let std_tbl = &tables[0];
    let prot = translate_dna("ATGGCCAAATGA", std_tbl, 1);
    assert_eq!(prot, "MAK*");

    let back = back_translate_protein("MW", std_tbl);
    assert_eq!(back, "ATGTGG");

    // Vertebrate Mitochondrial (NCBI 2) uses TGA as Trp (W) instead of Stop
    let vmito = tables.iter().find(|t| t.name.contains("Vertebrate")).unwrap();
    assert_eq!(translate_dna("ATGTGATAA", vmito, 1), "MW*");
}

#[test]
fn test_restriction_and_motif_scanning() {
    let enzymes = load_embedded_enzymes();
    let dna = "AAAAAGAATTCCCCCGGATCCTTTTTTATAATGGGG";
    let res = analyze_restriction_sites(dna, 1, &enzymes);
    assert!(res.hits.iter().any(|h| h.enzyme.name == "EcoRI" && h.sites.len() == 1));
    assert!(res.hits.iter().any(|h| h.enzyme.name == "BamHI" && h.sites.len() == 1));
    assert!(res.non_cutters.iter().any(|e| e.name == "NotI"));

    let motifs = load_embedded_motifs();
    let mres = analyze_motifs(dna, 1, &motifs);
    assert!(mres.hits.iter().any(|h| h.motif.name == "-10"));
}

#[test]
fn test_primer_search_on_sample_tnf() {
    let prefs = Preferences::default();
    let mut crit = SearchCriteria::default();
    crit.search_type = SearchType::PrimerPairs;
    crit.search_mode = SearchMode::Automatic;
    crit.sense_from_seq_no = 1;
    crit.sense_to_seq_no = SAMPLE_TNF_CDS.len() as i32;
    crit.antisense_from_seq_no = 1;
    crit.antisense_to_seq_no = SAMPLE_TNF_CDS.len() as i32;
    crit.product_min = 120;
    crit.product_max = 450;

    let cancel = AtomicBool::new(false);
    let prog = Arc::new(Mutex::new(SearchProgress::default()));
    let res = run_primer_search(SAMPLE_TNF_CDS, 1, &crit, &prefs, None, None, &[], &cancel, &prog);
    assert!(!res.pairs.is_empty(), "expected valid PCR primer pairs on Sample_TNF_CDS");
    let best = &res.pairs[0];
    assert!(best.product_length >= 120 && best.product_length <= 450);
    assert!(best.pair_rating > 0.0 && best.pair_rating <= 100.0);
}

#[test]
fn test_multiple_sequence_alignment_pure_rust() {
    let seqs = vec![
        ("S1".to_string(), "ATGAGCACTGAAAGCATGATCCGGGACGTGGAG".to_string()),
        ("S2".to_string(), "ATGAGCACTGAGAGTATGATCCGGGACGTGGAG".to_string()),
        ("S3".to_string(), "ATGAGCACGGAAAGCATGATCCGAGATGTGGAG".to_string()),
    ];
    let (aln, _score) = run_multiple_alignment(&seqs, SeqType::Dna, &AlignParams::default(), "").unwrap();
    assert_eq!(aln.entries.len(), 3);
    assert_eq!(aln.entries[0].seq.len(), aln.entries[1].seq.len());
    assert!(aln.majority_consensus().starts_with("ATGAGCAC"));
}
