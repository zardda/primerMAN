use primerman::bio::oligo_tools::{
    calc_oligo_tm, fold_dna_mfe_zuker, two_primer_complementarity,
};
use primerman::bio::thermo::calc_primer_tm;
use primerman::ko::config::Config;
use primerman::ko::engine::{design_gene, design_many, meta, DesignOutcome};
use primerman::ko::export::{export_ko_csv, export_ko_xlsx, export_mut_csv, export_mut_xlsx};
use primerman::ko::genome::GenomeDataset;
use primerman::ko::mut_primer::design_mutations;
use primerman::ko::registry::GenomeRegistry;
use primerman::ko::report::render_text;
use primerman::ko::schematic::build_outcome_svg;
use primerman::ko::svg_render::render_svg_to_png;
use primerman::ko::thermo::{ThermoBackend, ThermoCalc};
use primerman::model::oligo::{OligoRecord, OligoTmParams};
use primerman::model::preferences::Preferences;
use std::collections::HashSet;
use std::fs;
use std::path::{Path, PathBuf};

fn pseudo_dna(len: usize, seed: u64) -> String {
    let bases = [b'A', b'C', b'G', b'T'];
    let mut x = seed;
    let mut out = Vec::with_capacity(len);
    for _ in 0..len {
        x = x
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let idx = ((x >> 33) as usize) % 4;
        out.push(bases[idx]);
    }
    String::from_utf8(out).unwrap()
}

fn temp_dir(tag: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!(
        "primerman_ko_test_{}_{}",
        tag,
        chrono::Local::now().format("%Y%m%d%H%M%S%f")
    ));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn test_ko_santalucia_compat_exact_parity_fg2g33560() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fa = root.join("data").join("genome.fa.gz");
    let ann = root.join("data").join("ann.gff3.gz");
    assert!(fa.exists() && ann.exists(), "built-in PH-1 data files missing");

    let cfg = Config::load_from_dir(root).unwrap();
    let ds = GenomeDataset::load(&fa, &ann).unwrap();
    assert_eq!(ds.stats.chrom_count, 6);
    assert_eq!(ds.stats.gene_count, 17189);

    let thermo = ThermoCalc::new(ThermoBackend::SantaLucia);
    let g = ds.genes.get("FG2G33560").expect("FG2G33560 not found");
    let r = design_gene(&ds, g, &cfg, &thermo, "FG2G33560", Some("HTK"), &HashSet::new()).unwrap();

    let expected = [
        ("1F", "GCCATCGGCGTTGTTACATT"),
        ("2R", "GGCAGTTACCTCACAACGGTA"),
        ("3F", "CTATCATAGTTAGCGCGACTGGA"),
        ("4R", "TAACATCGTCCCACCAGCA"),
        ("5F", "CACCAACAACAACCGCCAT"),
        ("6R", "AGGTGACAGAGACACAGTCCT"),
        ("7F", "TGCCGATCGTTGGCTGTAA"),
        ("8R", "CGATGATTTCCCGTCGGAGAA"),
    ];
    for (k, exp_seq) in expected {
        assert_eq!(
            r.primers[k].seq, exp_seq,
            "Primer {} mismatch: got {}, expected {}",
            k, r.primers[k].seq, exp_seq
        );
    }

    let m = design_mutations(
        &ds,
        &cfg,
        &thermo,
        "FG2G33560",
        "125C>G",
        None,
        Some(&r.primers),
    )
    .unwrap();
    assert_eq!(m.items.len(), 1);
    assert_eq!(
        m.items[0].pair.seq_f,
        "TGCGAGCCCCATTCACCATAGCAACCTTCAGGCTTCCAACA"
    );
    assert_eq!(m.items[0].left_len, Some(1608));
    assert_eq!(m.items[0].right_len, Some(2260));
}

#[test]
fn test_ko_primerman_main_engine_fg2g33560() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fa = root.join("data").join("genome.fa.gz");
    let ann = root.join("data").join("ann.gff3.gz");
    let cfg = Config::load_from_dir(root).unwrap();
    let ds = GenomeDataset::load(&fa, &ann).unwrap();

    let prefs = Preferences::default();
    let thermo = ThermoCalc::with_primerman_prefs(prefs.clone());
    assert_eq!(thermo.backend(), ThermoBackend::PrimerMan);

    let g = ds.genes.get("FG2G33560").expect("FG2G33560 not found");
    let r = design_gene(&ds, g, &cfg, &thermo, "FG2G33560", Some("HTK"), &HashSet::new()).unwrap();
    assert_eq!(r.primers.len(), 8);
    for (name, p) in &r.primers {
        let expected_tm = calc_primer_tm(&p.seq, &prefs);
        assert!(
            (p.tm - expected_tm).abs() < 0.15,
            "Primer {} Tm mismatch: got {}, expected {}",
            name,
            p.tm,
            expected_tm
        );
    }

    let m = design_mutations(
        &ds,
        &cfg,
        &thermo,
        "FG2G33560",
        "125C>G",
        None,
        Some(&r.primers),
    )
    .unwrap();
    assert_eq!(m.items.len(), 1);
    assert!(!m.items[0].pair.seq_f.is_empty() && !m.items[0].pair.seq_r.is_empty());
    assert!(m.items[0].left_len.unwrap_or(0) > 0 && m.items[0].right_len.unwrap_or(0) > 0);

    // Verify 1-click 2D fold review works for both KO and mutation primers
    let f1 = fold_dna_mfe_zuker(&r.primers["1F"].seq);
    assert_eq!(f1.seq.len(), r.primers["1F"].seq.len());
    let mf = fold_dna_mfe_zuker(&m.items[0].pair.seq_f);
    assert_eq!(mf.seq.len(), m.items[0].pair.seq_f.len());
}

#[test]
fn test_ko_custom_gff3_gtf_prokaryote_and_exports() {
    let dir = temp_dir("custom_formats");
    let mut seq = pseudo_dna(12000, 20261226);
    seq.replace_range(4999..5002, "ATG");
    let fa_path = dir.join("mini.fa");
    fs::write(&fa_path, format!(">chrA synthetic chromosome\n{}\n", seq)).unwrap();

    // 1) Standard GFF3 (gene -> mRNA -> exon/CDS/five_prime_UTR)
    let gff3_path = dir.join("ncbi.gff3");
    fs::write(
        &gff3_path,
        concat!(
            "##gff-version 3\n",
            "chrA\ttest\tgene\t5000\t6200\t.\t+\t.\tID=G1;Name=GeneOne\n",
            "chrA\ttest\tmRNA\t4900\t6200\t.\t+\t.\tID=G1.t1;Parent=G1\n",
            "chrA\ttest\tfive_prime_UTR\t4900\t4999\t.\t+\t.\tParent=G1.t1\n",
            "chrA\ttest\texon\t4900\t6200\t.\t+\t.\tParent=G1.t1\n",
            "chrA\ttest\tCDS\t5000\t6200\t.\t+\t0\tParent=G1.t1\n",
        ),
    )
    .unwrap();
    let ds1 = GenomeDataset::load(&fa_path, &gff3_path).unwrap();
    assert_eq!(ds1.stats.format, "GFF3");
    assert_eq!(ds1.stats.gene_count, 1);
    assert_eq!(ds1.resolve("GeneOne"), Some("G1".to_string()));

    let cfg = Config::default();
    let thermo = ThermoCalc::new(ThermoBackend::PrimerMan);
    let outcomes = design_many(&ds1, &cfg, &thermo, &["G1".to_string()], Some("HTK"), "").unwrap();
    assert_eq!(outcomes.len(), 1);
    assert!(outcomes[0].is_ok(), "Design on custom GFF3 failed: {}", render_text(&outcomes[0]));
    let svg = build_outcome_svg(&outcomes[0]);
    assert!(svg.starts_with("<svg") && svg.ends_with("</svg>"));

    let csv_bytes = export_ko_csv(&outcomes).unwrap();
    assert!(csv_bytes.starts_with(&[0xEF, 0xBB, 0xBF]));
    let m_info = meta(&cfg, &thermo, None);
    let xlsx_bytes = export_ko_xlsx(&outcomes, &m_info).unwrap();
    assert!(xlsx_bytes.starts_with(&[b'P', b'K', 0x03, 0x04]));

    let wt_base = seq.as_bytes()[5099] as char;
    let alt_base = if wt_base == 'A' { 'G' } else { 'A' };
    let mut_spec = format!("101{}>{}", wt_base, alt_base);
    let mr = design_mutations(
        &ds1,
        &cfg,
        &thermo,
        "G1",
        &mut_spec,
        None,
        outcomes[0].as_ok().map(|r| &r.primers),
    )
    .unwrap();
    assert!(mr.svg.starts_with("<svg") && mr.svg.ends_with("</svg>"));
    let m_csv = export_mut_csv(&mr).unwrap();
    assert!(m_csv.starts_with(&[0xEF, 0xBB, 0xBF]));
    let m_xlsx = export_mut_xlsx(&mr).unwrap();
    assert!(m_xlsx.starts_with(&[b'P', b'K', 0x03, 0x04]));

    // 2) GTF format
    let gtf_path = dir.join("ann.gtf");
    fs::write(
        &gtf_path,
        concat!(
            "chrA\tsrc\texon\t5000\t6200\t.\t+\t.\tgene_id \"GTFG1\"; transcript_id \"GTFG1.1\"; gene_name \"MyGene\";\n",
            "chrA\tsrc\tCDS\t5000\t6200\t.\t+\t0\tgene_id \"GTFG1\"; transcript_id \"GTFG1.1\";\n",
        ),
    )
    .unwrap();
    let ds2 = GenomeDataset::load(&fa_path, &gtf_path).unwrap();
    assert_eq!(ds2.stats.format, "GTF");
    assert_eq!(ds2.stats.gene_count, 1);
    assert_eq!(ds2.resolve("MyGene"), Some("GTFG1".to_string()));

    // 3) Prokaryotic direct gene->CDS GFF3 (no mRNA)
    let prok_path = dir.join("prok.gff3");
    fs::write(
        &prok_path,
        concat!(
            "##gff-version 3\n",
            "chrA\tRefSeq\tgene\t5000\t6200\t.\t+\t.\tID=b0001;locus_tag=b0001;Name=thrL\n",
            "chrA\tRefSeq\tCDS\t5000\t6200\t.\t+\t0\tParent=b0001\n",
        ),
    )
    .unwrap();
    let ds3 = GenomeDataset::load(&fa_path, &prok_path).unwrap();
    assert_eq!(ds3.stats.gene_count, 1);
    assert_eq!(ds3.resolve("thrL"), Some("b0001".to_string()));
    assert!(!ds3.genes["b0001"].cds.is_empty());

    // 4) Contig mismatch error
    let bad_gff = dir.join("bad.gff3");
    fs::write(
        &bad_gff,
        "chrWRONG\ttest\tgene\t100\t900\t.\t+\t.\tID=X1\nchrWRONG\ttest\tCDS\t100\t900\t.\t+\t0\tParent=X1\n",
    )
    .unwrap();
    let err = match GenomeDataset::load(&fa_path, &bad_gff) {
        Ok(_) => panic!("expected contig mismatch error"),
        Err(e) => e,
    };
    assert!(err.to_string().contains("不匹配"), "unexpected error: {}", err);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn test_ko_genome_registry_lifecycle() {
    let app_dir = temp_dir("registry");
    let data_dir = app_dir.join("data");
    fs::create_dir_all(&data_dir).unwrap();

    let seq = pseudo_dna(10000, 99999);
    let def_fa = data_dir.join("genome.fa");
    let def_ann = data_dir.join("ann.gff3");
    fs::write(&def_fa, format!(">c1\n{}\n", seq)).unwrap();
    fs::write(
        &def_ann,
        "c1\tt\tgene\t4000\t5200\t.\t+\t.\tID=G0\nc1\tt\tCDS\t4000\t5200\t.\t+\t0\tParent=G0\n",
    )
    .unwrap();

    let mut reg = GenomeRegistry::open(&app_dir).unwrap();
    assert!(reg.delete("default").is_err());

    let (prof, ds) = reg
        .add_local("Test Species", "unit test", &def_fa, &def_ann, true, true)
        .unwrap();
    assert_eq!(ds.stats.gene_count, 1);
    assert_eq!(reg.active_id(), prof.id);
    assert!(prof.managed);
    assert!(app_dir.join("data").join("custom").join(&prof.id).exists());

    let _ = reg.delete(&prof.id).unwrap();
    assert!(!app_dir.join("data").join("custom").join(&prof.id).exists());

    let _ = fs::remove_dir_all(&app_dir);
}

#[test]
fn test_ko_svg_to_png_rendering() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fa = root.join("data").join("genome.fa.gz");
    let ann = root.join("data").join("ann.gff3.gz");
    let cfg = Config::load_from_dir(root).unwrap();
    let ds = GenomeDataset::load(&fa, &ann).unwrap();
    let thermo = ThermoCalc::new(ThermoBackend::PrimerMan);

    let g = ds.genes.get("FG2G33560").expect("FG2G33560 not found");
    let r = design_gene(&ds, g, &cfg, &thermo, "FG2G33560", Some("HTK"), &HashSet::new()).unwrap();
    let ko_svg = build_outcome_svg(&DesignOutcome::Ok(r.clone()));
    let ko_png = render_svg_to_png(&ko_svg, 2.0).unwrap();
    assert!(ko_png.starts_with(b"\x89PNG\r\n\x1a\n"));

    let mr = design_mutations(&ds, &cfg, &thermo, "FG2G33560", "125C>G", None, Some(&r.primers)).unwrap();
    let mut_png = render_svg_to_png(&mr.svg, 2.0).unwrap();
    assert!(mut_png.starts_with(b"\x89PNG\r\n\x1a\n"));
}

#[test]
fn test_ko_sequence_extraction_and_db_to_oligo_bridge() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let fa = root.join("data").join("genome.fa.gz");
    let ann = root.join("data").join("ann.gff3.gz");
    let cfg = Config::load_from_dir(root).unwrap();
    let ds = GenomeDataset::load(&fa, &ann).unwrap();
    let thermo = ThermoCalc::new(ThermoBackend::PrimerMan);

    let g = ds.genes.get("FG2G33560").expect("FG2G33560 not found");
    let r = design_gene(&ds, g, &cfg, &thermo, "FG2G33560", Some("HTK"), &HashSet::new()).unwrap();
    let m = design_mutations(&ds, &cfg, &thermo, "FG2G33560", "125C>G", None, Some(&r.primers)).unwrap();

    // 1) Oriented genomic extraction for target gene and 7F-8R amplicon
    let gene_seq = ds
        .extract_oriented_region(&r.seqid, r.start, r.end, &r.strand)
        .unwrap();
    assert_eq!(gene_seq.len() as i64, r.gene_len);

    let f7 = &r.primers["7F"];
    let r8 = &r.primers["8R"];
    let s78 = f7.g_start.min(r8.g_start);
    let e78 = f7.g_end.max(r8.g_end);
    let amp_seq = ds
        .extract_oriented_region(&r.seqid, s78, e78, &r.strand)
        .unwrap();
    assert!(amp_seq.len() as i64 >= r.p78_len);

    // 2) Spliced CDS extraction for point mutation transcript
    let cds_seq = ds.extract_spliced_cds(&m.chrom, &m.segs, &m.strand).unwrap();
    assert_eq!(cds_seq.len(), m.cds_len);
    assert!(cds_seq.starts_with("ATG"), "expected spliced CDS to start with ATG, got {}", &cds_seq[..6]);

    // 3) DB -> Oligo Analysis Tools (.ODB / 3-method Tm / Zuker MFE 2D / two-primer comp)
    let p1 = OligoRecord::new(
        "FG2G33560_1F".to_string(),
        "DB".to_string(),
        "KO".to_string(),
        r.primers["1F"].seq.clone(),
    );
    let p2 = OligoRecord::new(
        "FG2G33560_2R".to_string(),
        "DB".to_string(),
        "KO".to_string(),
        r.primers["2R"].seq.clone(),
    );
    let tm_res = calc_oligo_tm(&p1.seq, &OligoTmParams::default());
    assert!(tm_res.thermo_tm > 35.0 && tm_res.hyb_tm > 35.0 && tm_res.gc_at_tm > 35.0);
    let mfe = fold_dna_mfe_zuker(&p1.seq);
    assert_eq!(mfe.seq.len(), p1.seq.len());
    let two = two_primer_complementarity(&p1.seq, &p2.seq, 25.0);
    assert!(two.max_discont_len >= two.max_cont_len);
}
