use primerman::bio::trace_align::{
    align_ab1_to_reference, format_diff_report_csv, format_diff_report_txt, orient_ab1_trace,
    TraceDiffKind,
};
use primerman::genome_browser::Ab1Trace;
use primerman::model::codon::load_embedded_codon_tables;
use primerman::model::iupac::reverse_complement;

/// Build a synthetic `.ab1` trace with crisp Gaussian-like fluorescence peaks centered at
/// `10 + i * 10` for each base in `bases`.
fn make_synthetic_ab1(name: &str, bases: &str, qualities: Option<Vec<u8>>) -> Ab1Trace {
    let base_order = ['G', 'A', 'T', 'C'];
    let step = 10usize;
    let n_samples = (bases.len() + 2) * step;
    let mut channels = [
        vec![0u16; n_samples],
        vec![0u16; n_samples],
        vec![0u16; n_samples],
        vec![0u16; n_samples],
    ];
    let mut peak_locs = Vec::with_capacity(bases.len());

    for (i, ch) in bases.chars().enumerate() {
        let center = (i + 1) * step;
        peak_locs.push(center as u16);
        let ch_idx = match ch.to_ascii_uppercase() {
            'G' => 0,
            'A' => 1,
            'T' => 2,
            'C' => 3,
            _ => continue,
        };
        for d in -3isize..=3isize {
            let s = (center as isize + d) as usize;
            let amp = match d.abs() {
                0 => 1000u16,
                1 => 700u16,
                2 => 300u16,
                _ => 80u16,
            };
            channels[ch_idx][s] = channels[ch_idx][s].max(amp);
        }
    }

    let quals = qualities.unwrap_or_else(|| vec![40u8; bases.len()]);
    Ab1Trace {
        name: name.to_string(),
        base_order,
        channels,
        bases: bases.to_string(),
        peak_locs,
        qualities: quals,
    }
}

#[test]
fn test_orient_ab1_trace_reverse_complement_peaks() {
    let raw_bases = "ACGTAG";
    let quals = vec![10, 20, 30, 40, 50, 55];
    let trace = make_synthetic_ab1("fwd_test", raw_bases, Some(quals.clone()));

    let rc = orient_ab1_trace(&trace, true);
    assert_eq!(rc.bases, reverse_complement(raw_bases));
    assert_eq!(rc.qualities, vec![55, 50, 40, 30, 20, 10]);
    assert_eq!(rc.base_order, ['C', 'T', 'A', 'G']);

    let n_samples = rc.channels[0].len();
    for (i, ch) in rc.bases.chars().enumerate() {
        let ploc = rc.peak_locs[i] as usize;
        assert!(ploc < n_samples);
        let ch_idx = rc.base_order.iter().position(|&b| b == ch).unwrap();
        assert_eq!(rc.channels[ch_idx][ploc], 1000);
    }
}

#[test]
fn test_forward_read_snp_and_aa_change() {
    let tables = load_embedded_codon_tables();
    let std_code = &tables[0];

    // Frame +1: ATG CCG GCT -> Met Pro Ala
    // Mutate pos 5 (C -> G): ATG CGG GCT -> Met Arg Ala
    let ref_seq = "AAACCCGGGTTTATGCCGGCTAAACCCGGGTTTAAACCCGGGTTT";
    let read_seq = "CCGGGTTTATGCGGGCTAAACCCGGGTTTAA";
    let trace = make_synthetic_ab1("read_fwd", read_seq, None);

    let aln = align_ab1_to_reference(1, &trace, ref_seq, 0.30, Some(1), std_code).unwrap();
    assert!(!aln.is_reverse);
    assert_eq!(aln.ref_start_1, 5);
    assert_eq!(aln.ref_end_1, 35);
    assert_eq!(aln.diffs.len(), 1);

    let d = &aln.diffs[0];
    assert_eq!(d.kind, TraceDiffKind::Mismatch);
    assert_eq!(d.ref_pos_1, 17);
    assert_eq!(d.ref_base, "C");
    assert_eq!(d.read_base, "G");
    assert_eq!(d.read_pos_1, Some(13));
    let aa = d.aa_change.as_deref().unwrap();
    assert!(aa.contains("Pro6Arg"), "expected Pro6Arg, got {}", aa);
    assert!(aa.contains("CCG→CGG"), "expected CCG→CGG, got {}", aa);
}

#[test]
fn test_reverse_read_auto_orientation_snp_ins_del() {
    let tables = load_embedded_codon_tables();
    let std_code = &tables[0];

    let ref_seq = "GCTAGCTAGCATCGATCGTACGATCGATACGCTTAGCGATCGGCTAGCTAGC";
    // Build a read matching ref[4..44] (0-based) with:
    // - 1 SNP at ref pos 15 (0-based 14: A -> T)
    // - 1 insertion "G" after ref pos 24 (0-based 23)
    // - 1 deletion at ref pos 34 (0-based 33)
    let mut mut_slice = String::new();
    for (idx0, ch) in ref_seq.chars().enumerate() {
        if idx0 < 4 || idx0 >= 44 {
            continue;
        }
        if idx0 == 33 {
            continue; // deletion
        }
        if idx0 == 14 {
            mut_slice.push('T'); // SNP (ref is 'A')
        } else {
            mut_slice.push(ch);
        }
        if idx0 == 23 {
            mut_slice.push('G'); // insertion
        }
    }

    // Sequenced on reverse strand
    let rc_read = reverse_complement(&mut_slice);
    let trace = make_synthetic_ab1("read_rev", &rc_read, None);

    let aln = align_ab1_to_reference(2, &trace, ref_seq, 0.30, None, std_code).unwrap();
    assert!(aln.is_reverse, "expected auto-detected reverse orientation");

    assert!(
        aln.diffs
            .iter()
            .any(|d| d.kind == TraceDiffKind::Mismatch && d.ref_pos_1 == 15 && d.read_base == "T"),
        "missing expected SNP at pos 15: {:?}",
        aln.diffs
    );
    assert!(
        aln.diffs
            .iter()
            .any(|d| d.kind == TraceDiffKind::Insertion && d.ref_pos_1 == 24 && d.read_base == "+G"),
        "missing expected +G insertion after pos 24: {:?}",
        aln.diffs
    );
    // Positions 33-34 are a "TT" homopolymer; deleting either T is biologically equivalent
    // and standard affine-gap DP left-aligns the gap to pos 33.
    assert!(
        aln.diffs.iter().any(|d| {
            d.kind == TraceDiffKind::Deletion
                && (d.ref_pos_1 == 33 || d.ref_pos_1 == 34)
                && d.ref_base == "T"
        }),
        "missing expected T deletion at pos 33/34: {:?}",
        aln.diffs
    );
}

#[test]
fn test_heterozygous_double_peak_detection() {
    let tables = load_embedded_codon_tables();
    let std_code = &tables[0];

    let ref_seq = "ATGCCGCTAGCATGCATGCTAGCTAGCGATCGA";
    let mut trace = make_synthetic_ab1("het_read", ref_seq, None);

    // Inject a 60% secondary peak ('G', channel 0) at 1-based ref pos 5 (0-based idx 4, primary 'C')
    let target_idx = 4usize;
    let peak = trace.peak_locs[target_idx] as usize;
    trace.channels[0][peak] = 600;
    trace.channels[0][peak - 1] = 420;
    trace.channels[0][peak + 1] = 420;

    let aln = align_ab1_to_reference(3, &trace, ref_seq, 0.30, Some(1), std_code).unwrap();
    assert!(!aln.is_reverse);
    assert_eq!(aln.diffs.len(), 1);
    let d = &aln.diffs[0];
    assert_eq!(d.kind, TraceDiffKind::HetDoublePeak);
    assert_eq!(d.ref_pos_1, 5);
    assert_eq!(d.ref_base, "C");
    assert_eq!(d.read_base, "C/G");
    let (sec_b, ratio) = d.het_secondary.unwrap();
    assert_eq!(sec_b, 'G');
    assert!((ratio - 0.60).abs() < 0.05);
    assert!(d.aa_change.as_deref().unwrap_or("").contains("Pro2Arg"));

    let csv = format_diff_report_csv("TestRef", &[aln.clone()]);
    assert!(csv.contains("TestRef,het_read,FWD(+),HET,5,5,C,C/G,40,G:60%"));
    let txt = format_diff_report_txt("TestRef", &[aln]);
    assert!(txt.contains("[HET] ref:5 read:5"));
    assert!(txt.contains("Pro2Arg"));
}
