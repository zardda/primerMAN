use primerman::genome_browser::parsers::{
    load_fasta, load_gtf_or_gff3, parse_ab1_bytes, parse_bed_reader, parse_bedgraph_reader,
    parse_fasta_reader, parse_gtf_gff3_reader, parse_sam_reader, parse_vcf_reader,
    parse_wig_reader,
};
use primerman::genome_browser::{
    extract_sequence_with_flanks, format_fasta_wrapped, parse_locus, FlankExtractOptions,
    TrackData,
};
use primerman::model::iupac::reverse_complement;
use std::io::Cursor;
use std::path::Path;

#[test]
fn test_fasta_gtf_gff3_and_locus_parsing() {
    let fa = ">chr1 synthetic\nACGTACGTNNACGTACGTAC\nGGGGCCCCAAAATTTT\n>chr2\nATATATATGCGCGCGC\n";
    let genome = parse_fasta_reader(Cursor::new(fa), "test.fa".to_string()).unwrap();
    assert_eq!(genome.chrom_order, vec!["chr1", "chr2"]);
    assert_eq!(genome.chrom_len("chr1"), 36);
    assert_eq!(genome.chrom_len("chr2"), 16);
    assert_eq!(genome.slice_1based("chr1", 1, 4).unwrap(), "ACGT");

    assert_eq!(
        parse_locus("chr1:10-20", &genome),
        Some(("chr1".to_string(), 10, 20))
    );
    assert_eq!(
        parse_locus("chr1:5..15", &genome),
        Some(("chr1".to_string(), 5, 15))
    );
    assert_eq!(
        parse_locus("chr2:8", &genome),
        Some(("chr2".to_string(), 1, 16))
    );

    let gtf = concat!(
        "chr1\tsrc\texon\t5\t12\t.\t+\t.\tgene_id \"G1\"; transcript_id \"G1.1\"; gene_name \"Alpha\";\n",
        "chr1\tsrc\tCDS\t6\t11\t.\t+\t0\tgene_id \"G1\"; transcript_id \"G1.1\";\n",
        "chr1\tsrc\texon\t15\t25\t.\t+\t.\tgene_id \"G1\"; transcript_id \"G1.1\"; gene_name \"Alpha\";\n",
    );
    let ann_gtf = parse_gtf_gff3_reader(Cursor::new(gtf), "test.gtf".to_string(), true).unwrap();
    assert_eq!(ann_gtf.total_features(), 1);
    let g = ann_gtf.find_gene("alpha").unwrap();
    assert_eq!(g.id, "G1");
    assert_eq!(g.start, 5);
    assert_eq!(g.end, 25);
    assert_eq!(g.exons.len(), 2);
    assert_eq!(g.cds.len(), 1);
    assert_eq!(ann_gtf.query_visible("chr1", 10, 20).len(), 1);
    assert_eq!(ann_gtf.query_visible("chr1", 30, 36).len(), 0);

    let gff = concat!(
        "##gff-version 3\n",
        "chr1\tsrc\tgene\t3\t20\t.\t-\t.\tID=FGX1;Name=BetaGene\n",
        "chr1\tsrc\tmRNA\t3\t20\t.\t-\t.\tID=FGX1.t1;Parent=FGX1\n",
        "chr1\tsrc\tCDS\t4\t18\t.\t-\t0\tParent=FGX1.t1\n",
    );
    let ann_gff = parse_gtf_gff3_reader(Cursor::new(gff), "test.gff3".to_string(), false).unwrap();
    let b = ann_gff.find_gene("BetaGene").unwrap();
    assert_eq!(b.strand, '-');
    assert_eq!(b.cds, vec![(4, 18)]);
}

#[test]
fn test_flank_extraction_strand_softmask_and_clamping() {
    // 20 bp reference: 1..20
    let seq = "AAAAACCCCCGGGGGTTTTT";
    let fa = format!(">chr1\n{}\n", seq);
    let genome = parse_fasta_reader(Cursor::new(fa), "test.fa".to_string()).unwrap();

    // 1) '+' strand with 3 bp upstream + 4 bp downstream, soft-masked
    let plus = extract_sequence_with_flanks(
        &genome,
        "PlusFeat",
        "chr1",
        6,
        10,
        '+',
        &FlankExtractOptions {
            upstream_bp: 3,
            downstream_bp: 4,
            strand_aware: true,
            soft_mask: true,
            force_revcomp: false,
        },
    )
    .unwrap();
    assert!(!plus.clamped_left && !plus.clamped_right);
    assert_eq!(plus.sequence, "aaaCCCCCgggg");

    // 2) '-' strand, strand-aware: upstream 4 bp comes from coords 11..14 (GGGG), downstream 3 bp from 3..5 (AAA)
    // Raw genomic 3..14 = "AAACCCCCGGGG" -> RC = "CCCCGGGGGTTT" with core 6..10 ("CCCCC" -> "GGGGG") UPPERCASE
    let minus = extract_sequence_with_flanks(
        &genome,
        "MinusFeat",
        "chr1",
        6,
        10,
        '-',
        &FlankExtractOptions {
            upstream_bp: 4,
            downstream_bp: 3,
            strand_aware: true,
            soft_mask: true,
            force_revcomp: false,
        },
    )
    .unwrap();
    assert_eq!(minus.extract_start, 3);
    assert_eq!(minus.extract_end, 14);
    assert_eq!(minus.sequence, "ccccGGGGGttt");
    assert_eq!(
        minus.sequence.to_ascii_uppercase(),
        reverse_complement(&seq[2..14])
    );

    // 3) Chromosome boundary clamping
    let clamped = extract_sequence_with_flanks(
        &genome,
        "Edge",
        "chr1",
        3,
        18,
        '+',
        &FlankExtractOptions {
            upstream_bp: 100,
            downstream_bp: 100,
            strand_aware: true,
            soft_mask: false,
            force_revcomp: false,
        },
    )
    .unwrap();
    assert!(clamped.clamped_left && clamped.clamped_right);
    assert_eq!(clamped.extract_start, 1);
    assert_eq!(clamped.extract_end, 20);
    assert_eq!(clamped.sequence, seq);

    // 4) FASTA 80 bp line wrapping
    let long = "A".repeat(170);
    let wrapped = format_fasta_wrapped("demo", &long, 80);
    let lines: Vec<&str> = wrapped.lines().collect();
    assert_eq!(lines[0], ">demo");
    assert_eq!(lines[1].len(), 80);
    assert_eq!(lines[2].len(), 80);
    assert_eq!(lines[3].len(), 10);
}

#[test]
fn test_multi_track_parsers_bed_bedgraph_wig_vcf_sam() {
    let bed = "track name=peaks\nchr1\t10\t50\tPeak1\t100\t+\t10\t50\t255,0,0\t2\t10,10,\t0,30,\n";
    let t_bed = parse_bed_reader(Cursor::new(bed), 1, "peaks.bed".to_string()).unwrap();
    if let TrackData::Bed { by_chrom, .. } = t_bed.data {
        let f = &by_chrom["chr1"][0];
        assert_eq!(f.start, 11);
        assert_eq!(f.end, 50);
        assert_eq!(f.blocks, vec![(11, 20), (41, 50)]);
        assert_eq!(f.rgb, Some([255, 0, 0]));
    } else {
        panic!("expected BED track");
    }

    let bg = "track type=bedGraph\nchr1\t0\t10\t1.5\nchr1\t10\t20\t4.2\n";
    let t_bg = parse_bedgraph_reader(Cursor::new(bg), 2, "cov.bedGraph".to_string()).unwrap();
    if let TrackData::Signal {
        by_chrom,
        global_max,
        ..
    } = t_bg.data
    {
        assert_eq!(by_chrom["chr1"].len(), 2);
        assert!((global_max - 4.2).abs() < 1e-4);
    } else {
        panic!("expected Signal track");
    }

    let wig = "variableStep chrom=chr1 span=5\n10\t2.5\nfixedStep chrom=chr1 start=20 step=10 span=5\n3.5\n7.0\n";
    let t_wig = parse_wig_reader(Cursor::new(wig), 3, "sig.wig".to_string()).unwrap();
    if let TrackData::Signal { by_chrom, .. } = t_wig.data {
        assert_eq!(by_chrom["chr1"].len(), 3);
        assert_eq!(by_chrom["chr1"][0].start, 10);
        assert_eq!(by_chrom["chr1"][0].end, 14);
        assert_eq!(by_chrom["chr1"][2].start, 30);
    } else {
        panic!("expected WIG signal track");
    }

    let vcf = "##fileformat=VCFv4.2\nchr1\t42\trs1\tA\tG\t99\tPASS\tDP=30\nchr1\t88\t.\tAC\tA\t50\tPASS\tINDEL\n";
    let t_vcf = parse_vcf_reader(Cursor::new(vcf), 4, "vars.vcf".to_string()).unwrap();
    if let TrackData::Vcf { by_chrom } = t_vcf.data {
        assert_eq!(by_chrom["chr1"].len(), 2);
        assert_eq!(by_chrom["chr1"][0].pos, 42);
        assert_eq!(by_chrom["chr1"][1].ref_allele, "AC");
    } else {
        panic!("expected VCF track");
    }

    let sam = concat!(
        "@HD\tVN:1.6\n",
        "r1\t0\tchr1\t100\t60\t20M2D10M\t*\t0\t0\tACGT\tIIII\n",
        "r2\t16\tchr1\t120\t40\t15M\t*\t0\t0\tTTTT\tIIII\n",
        "r3\t4\t*\t0\t0\t*\t*\t0\t0\tAAAA\tIIII\n",
    );
    let t_sam = parse_sam_reader(Cursor::new(sam), 5, "aln.sam".to_string()).unwrap();
    if let TrackData::Sam { by_chrom, .. } = t_sam.data {
        assert_eq!(by_chrom["chr1"].len(), 2);
        assert_eq!(by_chrom["chr1"][0].start, 100);
        assert_eq!(by_chrom["chr1"][0].end, 131); // 20M + 2D + 10M = 32 bp span
        assert!(!by_chrom["chr1"][0].reverse);
        assert!(by_chrom["chr1"][1].reverse);
    } else {
        panic!("expected SAM track");
    }
}

fn push_abif_entry(
    dir: &mut Vec<u8>,
    payload: &mut Vec<u8>,
    base_payload_off: usize,
    tag: &[u8; 4],
    num: i32,
    data: &[u8],
) {
    dir.extend_from_slice(tag);
    dir.extend_from_slice(&num.to_be_bytes());
    dir.extend_from_slice(&0u16.to_be_bytes()); // elem_type
    dir.extend_from_slice(&1u16.to_be_bytes()); // elem_size
    dir.extend_from_slice(&(data.len() as u32).to_be_bytes()); // num_elems
    dir.extend_from_slice(&(data.len() as u32).to_be_bytes()); // data_size
    if data.len() <= 4 {
        let mut inline = [0u8; 4];
        inline[..data.len()].copy_from_slice(data);
        dir.extend_from_slice(&inline);
    } else {
        let off = (base_payload_off + payload.len()) as u32;
        dir.extend_from_slice(&off.to_be_bytes());
        payload.extend_from_slice(data);
    }
    dir.extend_from_slice(&0u32.to_be_bytes()); // handle
}

#[test]
fn test_ab1_sanger_chromatogram_parser() {
    let mut dir = Vec::new();
    let mut payload = Vec::new();
    let base_payload_off = 128usize;

    let ch_g: Vec<u8> = [10u16, 200, 15, 5, 10, 12]
        .iter()
        .flat_map(|v| v.to_be_bytes())
        .collect();
    let ch_a: Vec<u8> = [5u16, 10, 300, 10, 8, 5]
        .iter()
        .flat_map(|v| v.to_be_bytes())
        .collect();
    let ch_t: Vec<u8> = [5u16, 8, 12, 250, 9, 5]
        .iter()
        .flat_map(|v| v.to_be_bytes())
        .collect();
    let ch_c: Vec<u8> = [5u16, 6, 7, 8, 280, 10]
        .iter()
        .flat_map(|v| v.to_be_bytes())
        .collect();
    let ploc: Vec<u8> = [1u16, 2, 3, 4]
        .iter()
        .flat_map(|v| v.to_be_bytes())
        .collect();
    let pcon = [40u8, 45, 50, 35];

    push_abif_entry(&mut dir, &mut payload, base_payload_off, b"FWO_", 1, b"GATC");
    push_abif_entry(&mut dir, &mut payload, base_payload_off, b"DATA", 9, &ch_g);
    push_abif_entry(&mut dir, &mut payload, base_payload_off, b"DATA", 10, &ch_a);
    push_abif_entry(&mut dir, &mut payload, base_payload_off, b"DATA", 11, &ch_t);
    push_abif_entry(&mut dir, &mut payload, base_payload_off, b"DATA", 12, &ch_c);
    push_abif_entry(&mut dir, &mut payload, base_payload_off, b"PBAS", 2, b"GATC");
    push_abif_entry(&mut dir, &mut payload, base_payload_off, b"PLOC", 2, &ploc);
    push_abif_entry(&mut dir, &mut payload, base_payload_off, b"PCON", 2, &pcon);

    let dir_off = (base_payload_off + payload.len()) as u32;
    let num_entries = 8u32;

    let mut buf = vec![0u8; base_payload_off];
    buf[0..4].copy_from_slice(b"ABIF");
    buf[4..6].copy_from_slice(&101u16.to_be_bytes());
    buf[18..22].copy_from_slice(&num_entries.to_be_bytes());
    buf[26..30].copy_from_slice(&dir_off.to_be_bytes());
    buf.extend_from_slice(&payload);
    buf.extend_from_slice(&dir);

    let trace = parse_ab1_bytes(&buf, "sample.ab1".to_string()).unwrap();
    assert_eq!(trace.base_order, ['G', 'A', 'T', 'C']);
    assert_eq!(trace.bases, "GATC");
    assert_eq!(trace.peak_locs, vec![1, 2, 3, 4]);
    assert_eq!(trace.qualities, vec![40, 45, 50, 35]);
    assert_eq!(trace.channels[0][1], 200);
    assert_eq!(trace.channels[1][2], 300);
    assert_eq!(trace.channels[2][3], 250);
    assert_eq!(trace.channels[3][4], 280);
}

#[test]
fn test_builtin_ph1_genome_browser_load_and_extract() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fa = root.join("data").join("genome.fa.gz");
    let ann = root.join("data").join("ann.gff3.gz");
    let genome = load_fasta(&fa).unwrap();
    let track = load_gtf_or_gff3(&ann).unwrap();

    assert_eq!(genome.chrom_order.len(), 6);
    assert!(track.total_features() > 15_000);

    let feat = track.find_gene("FG2G33560").expect("FG2G33560 missing");
    let core_len = feat.end - feat.start + 1;
    let ext = extract_sequence_with_flanks(
        &genome,
        &feat.id,
        &feat.chrom,
        feat.start,
        feat.end,
        feat.strand,
        &FlankExtractOptions {
            upstream_bp: 500,
            downstream_bp: 500,
            strand_aware: true,
            soft_mask: true,
            force_revcomp: false,
        },
    )
    .unwrap();
    assert_eq!(ext.sequence.len(), core_len + 1000);
    assert!(ext.sequence[..500].chars().all(|c| c.is_ascii_lowercase()));
    assert!(ext.sequence[500..(500 + core_len)]
        .chars()
        .all(|c| c.is_ascii_uppercase()));
    assert!(ext.sequence[(500 + core_len)..]
        .chars()
        .all(|c| c.is_ascii_lowercase()));
}
