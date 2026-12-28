use primerman::ko::config::Config;
use primerman::ko::engine::{design_gene, Primer, PRIMER_ORDER};
use primerman::ko::genome::GenomeDataset;
use primerman::ko::mut_primer::{
    aa_property_zh, codon_aa1, codon_aa3, design_mutations, design_mutations_from_cds,
    load_transcript_cds_preview, resolve_gene_or_transcript, sanitize_cds_input,
    translate_cds_1letter,
};
use primerman::ko::thermo::{ThermoBackend, ThermoCalc};
use std::collections::HashSet;
use std::path::Path;

#[test]
fn test_codon_translation_and_aa_properties() {
    assert_eq!(codon_aa1("ATG"), 'M');
    assert_eq!(codon_aa1("TGG"), 'W');
    assert_eq!(codon_aa1("TAA"), '*');
    assert_eq!(codon_aa1("TAG"), '*');
    assert_eq!(codon_aa1("TGA"), '*');
    assert_eq!(codon_aa1("NNN"), '?');
    assert_eq!(codon_aa3("ATG"), "Met");
    assert_eq!(codon_aa3("TAA"), "Stop");

    assert_eq!(aa_property_zh('M'), "疏水/非极性");
    assert_eq!(aa_property_zh('S'), "极性不带电");
    assert_eq!(aa_property_zh('K'), "碱性(正电)");
    assert_eq!(aa_property_zh('D'), "酸性(负电)");
    assert_eq!(aa_property_zh('*'), "终止密码子");

    assert_eq!(translate_cds_1letter(b"ATGTGGTCTGACTAA"), "MWSD*");
}

#[test]
fn test_ko_candidate_pool_and_live_slot_switching() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fa = root.join("data").join("genome.fa.gz");
    let ann = root.join("data").join("ann.gff3.gz");
    assert!(fa.exists() && ann.exists(), "built-in PH-1 data files missing");

    let cfg = Config::load_from_dir(root).unwrap();
    let ds = GenomeDataset::load(&fa, &ann).unwrap();
    let thermo = ThermoCalc::new(ThermoBackend::SantaLucia);
    let g = ds.genes.get("FG2G33560").expect("FG2G33560 not found");

    let mut r =
        design_gene(&ds, g, &cfg, &thermo, "FG2G33560", Some("HTK"), &HashSet::new()).unwrap();

    // Every 1F-8R slot should have a populated candidate pool whose #1 matches the selected primer
    for slot in PRIMER_ORDER {
        let pool = r
            .candidates
            .get(slot)
            .unwrap_or_else(|| panic!("missing candidate pool for slot {}", slot));
        assert!(!pool.is_empty(), "empty candidate pool for slot {}", slot);
        assert!(
            pool.len() <= 10,
            "candidate pool for {} exceeded cap: {}",
            slot,
            pool.len()
        );
        assert_eq!(
            pool[0].seq, r.primers[slot].seq,
            "top candidate mismatch on slot {}",
            slot
        );
    }

    // Switch 1F to candidate #2 if available and verify live recalculation
    if let Some(alt_1f) = r.candidates.get("1F").and_then(|v| v.get(1)).cloned() {
        let expected_seq = alt_1f.seq.clone();
        r.select_primer_slot("1F", alt_1f, &thermo, &cfg);
        assert_eq!(r.primers["1F"].seq, expected_seq);
        assert!(r.p1_len > 0);
        assert_eq!(r.rows.len(), 8);
        assert_eq!(r.cross.len(), 28);
    }

    // Replace 2R with a custom Primer DB entry (without tail) and confirm automatic marker tail attachment
    let custom_seq = "ACGTCCGGTTAACCTGGAAT".to_string();
    let custom_2r = Primer {
        len: custom_seq.len(),
        seq: custom_seq.clone(),
        seq_full: None,
        tail: None,
        p5: 0,
        p0: 0,
        p1: 0,
        forward: false,
        gc: 50.0,
        tm: thermo.tm(&custom_seq),
        hp: thermo.dhairpin(&custom_seq),
        hd: thermo.dhomodim(&custom_seq),
        sc: 0.0,
        upen: 0.0,
        zone: "DB:Custom2R".to_string(),
        chrom: r.seqid.clone(),
        g_start: 0,
        g_end: 0,
        spec: None,
        utr: false,
        adj_utr_bp: 0,
        adj_utr_depth: 0,
        adj_utr_len: 0,
        other_gene: None,
        other_kind: String::new(),
        other_bp: 0,
        other_non_utr_bp: 0,
    };
    r.select_primer_slot("2R", custom_2r, &thermo, &cfg);
    assert_eq!(r.primers["2R"].seq, custom_seq);
    assert!(
        r.primers["2R"].tail.is_some(),
        "2R tail should be attached automatically"
    );
    assert!(
        r.primers["2R"].full_seq().starts_with(&r.tails.0),
        "2R full_seq should start with marker 5' tail"
    );
    assert_eq!(r.rows.len(), 8);
}

#[test]
fn test_mut_cardflow_candidates_outer_override_and_dna_protein_comparison() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fa = root.join("data").join("genome.fa.gz");
    let ann = root.join("data").join("ann.gff3.gz");
    let cfg = Config::load_from_dir(root).unwrap();
    let ds = GenomeDataset::load(&fa, &ann).unwrap();
    let thermo = ThermoCalc::new(ThermoBackend::SantaLucia);
    let g = ds.genes.get("FG2G33560").expect("FG2G33560 not found");
    let ko = design_gene(&ds, g, &cfg, &thermo, "FG2G33560", Some("HTK"), &HashSet::new()).unwrap();

    let mut m = design_mutations(
        &ds,
        &cfg,
        &thermo,
        "FG2G33560",
        "125C>G",
        None,
        Some(&ko.primers),
    )
    .unwrap();

    assert_eq!(m.items.len(), 1);
    assert!(!m.wt_cds.is_empty());
    assert_eq!(m.wt_cds.len(), m.mut_cds_all.len());
    assert_eq!(m.wt_cds.as_bytes()[124], b'C');
    assert_eq!(m.mut_cds_all.as_bytes()[124], b'G');
    assert_eq!(m.wt_protein.len(), m.wt_cds.len() / 3);
    assert_eq!(m.mut_protein_all.len(), m.mut_cds_all.len() / 3);
    assert_eq!(
        m.wt_protein,
        translate_cds_1letter(m.wt_cds.as_bytes())
    );
    assert_eq!(
        m.mut_protein_all,
        translate_cds_1letter(m.mut_cds_all.as_bytes())
    );

    let cmp = m.items[0]
        .seq_comparison
        .as_ref()
        .expect("seq_comparison must be populated");
    assert!(!cmp.codons.is_empty());
    assert!(cmp.codons.iter().any(|c| c.is_mutated));
    assert!(!cmp.wt_prop.is_empty());
    assert!(!cmp.mut_prop.is_empty());
    assert_eq!(cmp.primer_len, m.items[0].pair.len);
    assert!(cmp.window_start_cds <= cmp.primer_start_cds);
    assert!(cmp.window_end_cds >= cmp.primer_end_cds);
    let mut reconstructed_f = cmp.primer_left_overhang.clone();
    let mut aligned_r_comp = String::new();
    for c in &cmp.codons {
        for k in 0..3 {
            if let Some(ch) = c.primer_f_bases[k] {
                reconstructed_f.push(ch);
            }
            if let Some(ch) = c.primer_r_comp_bases[k] {
                aligned_r_comp.push(ch);
            }
        }
    }
    reconstructed_f.push_str(&cmp.primer_right_overhang);
    assert_eq!(reconstructed_f, m.items[0].pair.seq_f);
    if cmp.primer_left_overhang.is_empty() && cmp.primer_right_overhang.is_empty() {
        let rev_r: String = aligned_r_comp.chars().rev().collect();
        assert_eq!(rev_r, m.items[0].pair.seq_r);
    }

    // Candidate overlap pairs pool should contain the primary pair at index 0
    assert!(!m.items[0].candidates.is_empty());
    assert_eq!(m.items[0].candidates[0].seq_f, m.items[0].pair.seq_f);

    if m.items[0].candidates.len() >= 2 {
        let alt_seq_f = m.items[0].candidates[1].seq_f.clone();
        let alt_len = m.items[0].candidates[1].len;
        m.select_candidate_pair(0, 1);
        assert_eq!(m.items[0].pair.seq_f, alt_seq_f);
        assert!(!m.svg.is_empty());
        assert!(!m.text.is_empty());
        let cmp2 = m.items[0]
            .seq_comparison
            .as_ref()
            .expect("seq_comparison must update after switching candidate pair");
        assert_eq!(cmp2.primer_len, alt_len);
        let mut rec_f2 = cmp2.primer_left_overhang.clone();
        for c in &cmp2.codons {
            for k in 0..3 {
                if let Some(ch) = c.primer_f_bases[k] {
                    rec_f2.push(ch);
                }
            }
        }
        rec_f2.push_str(&cmp2.primer_right_overhang);
        assert_eq!(rec_f2, alt_seq_f);
    }

    // Replace outer 7F from Primer DB and verify Ta / ΔTm recalculation
    m.set_custom_outer_primer(
        true,
        "DB_Custom_7F".to_string(),
        "GCTAGCATCGATCGATCGAT".to_string(),
        59.2,
    );
    assert_eq!(m.f7.as_ref().unwrap().name, "DB_Custom_7F");
    assert!((m.f7.as_ref().unwrap().tm - 59.2).abs() < 0.05);
    assert!(m.items[0].ta_left.is_some());
    assert!(m.items[0].dtm_left.is_some());
}

#[test]
fn test_custom_cds_sanitization_and_direct_mutation_design() {
    let raw_fasta = ">EGFP_CDS synthetic\n\
        AUGGUGAGCAAGGGCGAGGAGCUGUUCACCGGGGUGGUGCCCAUCCUGGUCGAGCUGGAC\n\
        GGCGACGUAAACGGCCACAAGUUCAGCGUGUCCGGCGAGGGCGAGGGCGAUGCCACCUAC\n\
        GGCAAGCUGACCCUGAAGUUCAUCUGCACCACCGGCAAGCUGCCCGUGCCCUGGCCCACC\n\
        CUCGUGACCACCCUGACCUACGGCGUGCAGUGCUUCAGCCGCUACCCCGACCACAUGAAG\n\
        CAGCACGACUUCUUCAAGUCCGCCAUGCCCGAAGGCUACGUCCAGGAGCGCACCAUCUUC\n\
        UUCAAGGACGACGGCAACUACAAGACCCGCGCCGAGGUGAAGUUCGAGGGCGACACCCUG\n";
    let clean = sanitize_cds_input(raw_fasta);
    assert_eq!(clean.len(), 360);
    assert!(clean.starts_with("ATGGTGAGCAAG"));
    assert!(!clean.contains('U'));

    let thermo = ThermoCalc::new(ThermoBackend::SantaLucia);
    let mut res =
        design_mutations_from_cds("EGFP", "EGFP_T1", raw_fasta, "199T>C", &thermo).unwrap();
    assert_eq!(res.gene, "EGFP");
    assert_eq!(res.tx, "EGFP_T1");
    assert_eq!(res.cds_len, 360);
    assert_eq!(res.items.len(), 1);
    assert_eq!(res.wt_cds.as_bytes()[198], b'T');
    assert_eq!(res.mut_cds_all.as_bytes()[198], b'C');
    assert_eq!(res.wt_protein.len(), 120);
    assert_eq!(res.mut_protein_all.len(), 120);
    let cmp = res.items[0].seq_comparison.as_ref().expect("seq_comparison missing");
    assert_eq!(cmp.primer_len, res.items[0].pair.len);
    assert!(cmp.window_start_cds <= cmp.primer_start_cds);
    assert!(cmp.window_end_cds >= cmp.primer_end_cds);
    let mut rec_f = cmp.primer_left_overhang.clone();
    let mut rec_r_comp = String::new();
    for c in &cmp.codons {
        for k in 0..3 {
            if let Some(ch) = c.primer_f_bases[k] {
                rec_f.push(ch);
            }
            if let Some(ch) = c.primer_r_comp_bases[k] {
                rec_r_comp.push(ch);
            }
        }
    }
    rec_f.push_str(&cmp.primer_right_overhang);
    assert_eq!(rec_f, res.items[0].pair.seq_f);
    assert_eq!(rec_r_comp.chars().rev().collect::<String>(), res.items[0].pair.seq_r);
    assert!(!res.items[0].candidates.is_empty());

    if res.items[0].candidates.len() >= 2 {
        let alt_f = res.items[0].candidates[1].seq_f.clone();
        res.select_candidate_pair(0, 1);
        assert_eq!(res.items[0].pair.seq_f, alt_f);
        let cmp2 = res.items[0].seq_comparison.as_ref().unwrap();
        let mut rec_f2 = cmp2.primer_left_overhang.clone();
        for c in &cmp2.codons {
            for k in 0..3 {
                if let Some(ch) = c.primer_f_bases[k] {
                    rec_f2.push(ch);
                }
            }
        }
        rec_f2.push_str(&cmp2.primer_right_overhang);
        assert_eq!(rec_f2, alt_f);
    }
}

#[test]
fn test_direct_transcript_id_resolution_and_cds_preview() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fa = root.join("data").join("genome.fa.gz");
    let ann = root.join("data").join("ann.gff3.gz");
    let ds = GenomeDataset::load(&fa, &ann).unwrap();

    // Load by gene ID first to get a valid transcript ID
    let (prev_by_gene, tx_list) = load_transcript_cds_preview(&ds, "FG2G33560", None).unwrap();
    assert_eq!(prev_by_gene.gene, "FG2G33560");
    assert!(!prev_by_gene.cds_seq.is_empty());
    assert_eq!(
        prev_by_gene.protein_1letter,
        translate_cds_1letter(prev_by_gene.cds_seq.as_bytes())
    );
    assert!(!tx_list.is_empty());

    // Now resolve and preview directly using the transcript ID
    let direct_tx = prev_by_gene.tx.clone();
    let (resolved_g, resolved_tx) =
        resolve_gene_or_transcript(&ds, &direct_tx).expect("direct transcript ID should resolve");
    assert_eq!(resolved_g, "FG2G33560");
    assert_eq!(resolved_tx.as_deref(), Some(direct_tx.as_str()));

    let (prev_by_tx, _) = load_transcript_cds_preview(&ds, &direct_tx, None).unwrap();
    assert_eq!(prev_by_tx.tx, direct_tx);
    assert_eq!(prev_by_tx.cds_seq, prev_by_gene.cds_seq);
    assert!(!prev_by_tx.from_custom_cds);
}

#[test]
fn test_amino_acid_direct_mutation_1bp_2bp_3bp_and_codon_alignment() {
    use primerman::ko::mut_primer::choose_best_codon_for_aa;

    // Minimum-mismatch codon selection checks (1bp, 2bp, 3bp)
    assert_eq!(choose_best_codon_for_aa("GTC", 'A'), Some(("GCC", 1))); // Val->Ala (1bp)
    assert_eq!(choose_best_codon_for_aa("ATG", 'K'), Some(("AAG", 1))); // Met->Lys (1bp)
    assert_eq!(choose_best_codon_for_aa("GTC", 'K'), Some(("AAG", 3))); // Val->Lys (3bp: GTC->AAG)
    assert_eq!(choose_best_codon_for_aa("GCG", 'K'), Some(("AAG", 2))); // Ala->Lys (2bp: GCG->AAG)

    let thermo = ThermoCalc::new(ThermoBackend::SantaLucia);
    let egfp_cds = "\
        ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGAC\
        GGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTAC\
        GGCAAGCUGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACC\
        CTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACATGAAG\
        CAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTC\
        TTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTCGAGGGCGACACCCTG";

    // Multi-base AA mutation: 3-letter protein notation + explicit codon + 1-letter + stop codon
    // Codon 16 = CTG (Leu) -> K (AAG = 2bp), Codon 20 = GAC (Asp) -> *(TAA = 2bp)
    let mut res = design_mutations_from_cds(
        "EGFP",
        "EGFP_T1",
        egfp_cds,
        "p.Leu16Lys, D20*",
        &thermo,
    )
    .expect("direct amino acid mutation design should succeed");
    assert_eq!(res.items.len(), 2);
    assert_eq!(res.wt_protein.chars().nth(15), Some('L'));
    assert_eq!(res.mut_protein_all.chars().nth(15), Some('K'));
    assert_eq!(res.wt_protein.chars().nth(19), Some('D'));
    assert_eq!(res.mut_protein_all.chars().nth(19), Some('*'));

    // Verify exact 0-shift primer-to-codon alignment on multi-base mutation
    let cmp0 = res.items[0].seq_comparison.as_ref().unwrap();
    let mut_codon_entry = cmp0.codons.iter().find(|c| c.codon_pos == 16).unwrap();
    assert_eq!(mut_codon_entry.wt_aa1, 'L');
    assert_eq!(mut_codon_entry.mut_aa1, 'K');
    assert!(mut_codon_entry.mut_offsets_in_codon.len() >= 2);
    assert_eq!(mut_codon_entry.primer_mismatch_cds, [false, false, false]);
    let mut rec_f = cmp0.primer_left_overhang.clone();
    for c in &cmp0.codons {
        for k in 0..3 {
            if let Some(ch) = c.primer_f_bases[k] {
                rec_f.push(ch);
            }
        }
    }
    rec_f.push_str(&cmp0.primer_right_overhang);
    assert_eq!(rec_f, res.items[0].pair.seq_f);

    // Switching candidate pair keeps alignment exact
    if res.items[0].candidates.len() >= 2 {
        let alt_f = res.items[0].candidates[1].seq_f.clone();
        res.select_candidate_pair(0, 1);
        let cmp2 = res.items[0].seq_comparison.as_ref().unwrap();
        let mut rec_f2 = cmp2.primer_left_overhang.clone();
        for c in &cmp2.codons {
            for k in 0..3 {
                if let Some(ch) = c.primer_f_bases[k] {
                    rec_f2.push(ch);
                }
            }
        }
        rec_f2.push_str(&cmp2.primer_right_overhang);
        assert_eq!(rec_f2, alt_f);
    }

    // Built-in genomic test (+ strand FG2G33560 & - strand FG1G00280) with aaN>Target notation
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fa = root.join("data").join("genome.fa.gz");
    let ann = root.join("data").join("ann.gff3.gz");
    let cfg = Config::load_from_dir(root).unwrap();
    let ds = GenomeDataset::load(&fa, &ann).unwrap();

    let m_plus = design_mutations(&ds, &cfg, &thermo, "FG2G33560", "aa42>K", None, None).unwrap();
    assert_eq!(m_plus.mut_protein_all.chars().nth(41), Some('K'));
    assert_eq!(m_plus.items[0].aa.codon_pos, 42);
    let cp_plus = m_plus.items[0].seq_comparison.as_ref().unwrap();
    let mut rec_plus = cp_plus.primer_left_overhang.clone();
    for c in &cp_plus.codons {
        for k in 0..3 {
            if let Some(ch) = c.primer_f_bases[k] {
                rec_plus.push(ch);
            }
        }
    }
    rec_plus.push_str(&cp_plus.primer_right_overhang);
    assert_eq!(rec_plus, m_plus.items[0].pair.seq_f);

    let m_minus = design_mutations(&ds, &cfg, &thermo, "FG1G00280", "aa50>A", None, None).unwrap();
    assert_eq!(m_minus.mut_protein_all.chars().nth(49), Some('A'));
    assert_eq!(m_minus.items[0].aa.codon_pos, 50);
    let cp_minus = m_minus.items[0].seq_comparison.as_ref().unwrap();
    let mc = cp_minus.codons.iter().find(|c| c.codon_pos == 50).unwrap();
    assert_eq!(mc.primer_mismatch_cds, [false, false, false]);
}
