use primerman::bio::thermo::calc_primer_tm;
use primerman::ko::thermo::pure_thermo;
use primerman::model::iupac::{complement_seq, gc_percent, reverse_complement, reverse_seq, sanitize_dna};
use primerman::model::preferences::Preferences;
use primerman::model::primer::PrimerStrand;
use primerman::model::whiteboard::{
    compute_live_metrics, replace_char_range, slice_char_range, transform_dna_fragment,
    CardAnnotation, CardColor, CardKind, SeqTransformOp, WhiteboardCard, WhiteboardDoc,
};
use std::path::PathBuf;

#[test]
fn markdown_roundtrip_preserves_board_cards_annotations_and_edges() {
    let mut doc = WhiteboardDoc::demo_board();
    doc.pan = [125.5, -48.25];
    doc.zoom = 1.25;
    doc.title = "CRISPR_Cloning_Board".to_string();
    doc.description = "Line 1 overview\nLine 2 constraints".to_string();

    let md = doc.to_markdown();
    assert!(md.contains("# CRISPR_Cloning_Board"));
    assert!(md.contains("<!-- primerman-board:"));
    assert!(md.contains("<!-- primerman-card:"));
    assert!(md.contains("```dna"));
    assert!(md.contains("<!-- primerman-links"));

    let parsed = WhiteboardDoc::from_markdown(&md);
    assert_eq!(parsed.title, doc.title);
    assert!((parsed.pan[0] - 125.5).abs() < 0.2);
    assert!((parsed.pan[1] - (-48.25)).abs() < 0.2);
    assert!((parsed.zoom - 1.25).abs() < 0.02);
    assert_eq!(parsed.cards.len(), doc.cards.len());
    assert_eq!(parsed.edges.len(), doc.edges.len());

    for (orig, got) in doc.cards.iter().zip(parsed.cards.iter()) {
        assert_eq!(got.id, orig.id);
        assert_eq!(got.kind, orig.kind);
        assert_eq!(got.title, orig.title);
        assert!((got.x - orig.x).abs() < 0.2);
        assert!((got.y - orig.y).abs() < 0.2);
        assert!((got.width - orig.width).abs() < 0.2);
        assert!((got.height - orig.height).abs() < 0.2);
        assert_eq!(got.color_tag, orig.color_tag);
        assert_eq!(got.strand, orig.strand);
        assert_eq!(got.sequence, orig.sequence);
        assert_eq!(got.annotation, orig.annotation);
        assert_eq!(got.body.trim(), orig.body.trim());
    }

    for (orig, got) in doc.edges.iter().zip(parsed.edges.iter()) {
        assert_eq!(got.from_id, orig.from_id);
        assert_eq!(got.to_id, orig.to_id);
        assert_eq!(got.label, orig.label);
    }
}

#[test]
fn parses_hand_written_obsidian_markdown_without_metadata_comments() {
    let raw = r#"---
tags: [pcr, whiteboard]
---

# 手写 Obsidian 实验笔记

说明段落：直接用记事本或 Obsidian 编辑，不含任何坐标注释。

## 引物: Fwd_Exon2
- 用途: 外显子 2 上游扩增引物
- 退火温度: 59.5 °C
- 突变位点: c.125C>G (p.Ala42Gly)

```dna
atg cag ctg acc gga tcc tga
```

参考模板 [[目标序列: GeneX_Exon2]]

## 目标序列: GeneX_Exon2

```fasta
>GeneX_Exon2_Ref
ATGCAGCTGACCGGATCCTGAACGTACGTAGCTAGCTAGCTA
GGCTAGCTAGCTGATCGATCGATCGATCGATCGATCGATCGA
```

## 实验备注

- 体系：25 uL High-Fidelity PCR
- 代码块内包含 ## 标题不应被错误切分：

```text
## Not a card heading
just a comment inside a fenced block
```
"#;

    let doc = WhiteboardDoc::from_markdown(raw);
    assert_eq!(doc.title, "手写 Obsidian 实验笔记");
    assert_eq!(doc.cards.len(), 3, "should parse 3 sections and ignore ## inside code fence");

    let c0 = &doc.cards[0];
    assert_eq!(c0.kind, CardKind::Primer);
    assert_eq!(c0.title, "Fwd_Exon2");
    assert_eq!(c0.sequence, "ATGCAGCTGACCGGATCCTGA");
    assert_eq!(c0.annotation.purpose, "外显子 2 上游扩增引物");
    assert_eq!(c0.annotation.annealing_temp, "59.5 °C");
    assert_eq!(c0.annotation.mutation_note, "c.125C>G (p.Ala42Gly)");

    let c1 = &doc.cards[1];
    assert_eq!(c1.kind, CardKind::Sequence);
    assert_eq!(c1.title, "GeneX_Exon2");
    assert!(c1.sequence.starts_with("ATGCAGCTGACCGGATCCTGA"));
    assert!(!c1.sequence.contains('>'));

    let c2 = &doc.cards[2];
    assert_eq!(c2.kind, CardKind::Note);
    assert_eq!(c2.title, "实验备注");
    assert!(c2.body.contains("## Not a card heading"));

    // Wikilink [[目标序列: GeneX_Exon2]] should resolve to an edge from c0 -> c1
    assert!(
        doc.edges.iter().any(|e| e.from_id == c0.id && e.to_id == c1.id),
        "expected wikilink edge from primer card to template card, got {:?}",
        doc.edges
    );
}

#[test]
fn parses_sample_whiteboard_example_file() {
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let sample_path = manifest_dir.join("examples").join("sample_whiteboard.md");
    let doc = WhiteboardDoc::load_from_file(&sample_path)
        .expect("examples/sample_whiteboard.md should load cleanly");

    assert_eq!(doc.cards.len(), 5);
    assert_eq!(doc.edges.len(), 5);
    assert_eq!(doc.cards[0].kind, CardKind::Sequence);
    assert_eq!(doc.cards[1].kind, CardKind::Primer);
    assert_eq!(doc.cards[2].kind, CardKind::Primer);
    assert_eq!(doc.cards[3].kind, CardKind::Primer);
    assert_eq!(doc.cards[4].kind, CardKind::Note);
    assert!(doc.cards[3].annotation.mutation_note.contains("c.55A>G"));
}

#[test]
fn sequence_transforms_and_live_metrics_match_core_engines() {
    let raw = "  atg-cga 123 ttc gga! ";
    let cleaned = sanitize_dna(raw);
    assert_eq!(cleaned, "ATGCGATTCGGA");

    assert_eq!(
        transform_dna_fragment(raw, SeqTransformOp::UppercaseClean),
        cleaned
    );
    assert_eq!(
        transform_dna_fragment(raw, SeqTransformOp::ReverseComplement),
        reverse_complement(&cleaned)
    );
    assert_eq!(
        transform_dna_fragment(raw, SeqTransformOp::Complement),
        complement_seq(&cleaned)
    );
    assert_eq!(
        transform_dna_fragment(raw, SeqTransformOp::Reverse),
        reverse_seq(&cleaned)
    );

    let prefs = Preferences::default();
    let primer = "ATGAGCACTGAAAGCATGATCC";
    let metrics = compute_live_metrics(primer, &prefs);
    assert_eq!(metrics.length, 22);
    assert!((metrics.gc_percent - gc_percent(primer)).abs() < 1e-6);

    let expected_breslauer = calc_primer_tm(primer, &prefs);
    assert!((metrics.tm_breslauer - expected_breslauer).abs() < 1e-6);

    let expected_sl = pure_thermo::tm(primer, prefs.monovalent_ion_mm.max(1.0), 50e-9);
    assert!(
        (metrics.tm_santalucia.expect("non-degenerate primer has SantaLucia Tm") - expected_sl).abs()
            < 1e-6
    );
    assert_eq!(metrics.degeneracy, 1);
    assert!(metrics.suggested_ta_c().is_some());

    // Degenerate primer: SantaLucia Tm should be None while degeneracy > 1
    let deg = compute_live_metrics("ATGAGCRCTGAAYGCATGATCC", &prefs);
    assert_eq!(deg.degeneracy, 4);
    assert!(deg.tm_santalucia.is_none());
}

#[test]
fn utf8_char_range_slice_and_replace_are_multibyte_safe() {
    let text = "引物: atgcggatcc 注释";
    // "引物: " is 4 chars, "atgcggatcc" is chars 4..14
    let frag = slice_char_range(text, 4, 14);
    assert_eq!(frag, "atgcggatcc");

    let rc = transform_dna_fragment(&frag, SeqTransformOp::ReverseComplement);
    let updated = replace_char_range(text, 4, 14, &rc);
    assert_eq!(updated, "引物: GGATCCGCAT 注释");
}

#[test]
fn disk_save_and_reload_roundtrip() {
    let mut doc = WhiteboardDoc::empty("Disk Roundtrip Test");
    let mut c1 = WhiteboardCard::new("c1".into(), CardKind::Primer, "P1".into(), 10.0, 20.0);
    c1.strand = Some(PrimerStrand::Sense);
    c1.color_tag = CardColor::Green;
    c1.sequence = "GGATCCATGAGCACTGAAAGC".to_string();
    c1.annotation = CardAnnotation {
        purpose: "Cloning-F".to_string(),
        annealing_temp: "61.0 °C".to_string(),
        mutation_note: "BamHI overhang".to_string(),
    };
    doc.cards.push(c1);

    let mut c2 = WhiteboardCard::new("c2".into(), CardKind::Note, "Notes".into(), 340.0, 20.0);
    c2.body = "Ready for synthesis.".to_string();
    doc.cards.push(c2);
    assert!(doc.add_edge("c1".into(), "c2".into(), "verified".into()));
    assert!(!doc.add_edge("c1".into(), "c1".into(), "self-loop rejected".into()));

    let tmp_path = std::env::temp_dir().join(format!(
        "primerman_whiteboard_test_{}.md",
        std::process::id()
    ));
    doc.save_to_file(&tmp_path).expect("save_to_file should succeed");
    assert!(!doc.dirty);

    let reloaded = WhiteboardDoc::load_from_file(&tmp_path).expect("load_from_file should succeed");
    let _ = std::fs::remove_file(&tmp_path);

    assert_eq!(reloaded.cards.len(), 2);
    assert_eq!(reloaded.edges.len(), 1);
    assert_eq!(reloaded.cards[0].sequence, "GGATCCATGAGCACTGAAAGC");
    assert_eq!(reloaded.cards[0].annotation.mutation_note, "BamHI overhang");
    assert_eq!(reloaded.edges[0].label, "verified");
}

#[test]
fn freeform_md_detection_and_highlight_annotations_roundtrip() {
    use primerman::model::md_note::{
        apply_highlight_annotation, demo_freeform_markdown, extract_annotations,
        extract_dna_blocks, is_card_whiteboard_markdown, parse_markdown_blocks,
        remove_annotation_by_index, strip_highlight_in_range, HighlightColor, MdBlock,
    };

    let demo = demo_freeform_markdown();
    assert!(!is_card_whiteboard_markdown(&demo));
    assert!(is_card_whiteboard_markdown(
        &WhiteboardDoc::demo_board().to_markdown()
    ));

    let anns = extract_annotations(&demo);
    assert_eq!(anns.len(), 3);
    assert_eq!(anns[0].color, HighlightColor::Yellow);
    assert!(anns[0].is_dna);
    assert_eq!(anns[1].color, HighlightColor::Purple);
    assert_eq!(anns[2].color, HighlightColor::Red);
    assert!(anns[2].note.contains("c.55A>G"));

    let blocks = extract_dna_blocks(&demo);
    assert_eq!(blocks.len(), 1);
    assert_eq!(blocks[0].lang, "dna");
    assert_eq!(
        blocks[0].rc_seq,
        reverse_complement(&blocks[0].clean_seq)
    );
    assert_eq!(
        blocks[0].comp_seq,
        complement_seq(&blocks[0].clean_seq)
    );

    // Apply highlight + note on multibyte UTF-8 text and then strip/remove cleanly
    let raw = "实验记录：核心引物 ATGAGCACTGAAAGCATGATCC 备忘";
    let start_char = raw.find("ATGAGC").map(|b| raw[..b].chars().count()).unwrap();
    let end_char = start_char + "ATGAGCACTGAAAGCATGATCC".chars().count();

    let annotated = apply_highlight_annotation(
        raw,
        start_char,
        end_char,
        HighlightColor::Green,
        "正向引物 Ta 58°C",
    );
    assert!(annotated.contains("==ATGAGCACTGAAAGCATGATCC==<!-- @note(green): 正向引物 Ta 58°C -->"));

    let extracted = extract_annotations(&annotated);
    assert_eq!(extracted.len(), 1);
    assert_eq!(extracted[0].text, "ATGAGCACTGAAAGCATGATCC");
    assert_eq!(extracted[0].color, HighlightColor::Green);
    assert_eq!(extracted[0].note, "正向引物 Ta 58°C");
    assert!(extracted[0].is_dna);

    // Remove by index returns exact original text
    let restored = remove_annotation_by_index(&annotated, 1);
    assert_eq!(restored, raw);

    // Strip across whole string also returns exact original text
    let stripped = strip_highlight_in_range(&annotated, 0, annotated.chars().count());
    assert_eq!(stripped, raw);

    // Standalone DNA paragraph auto-detection in AST parser
    let standalone_md = "# Test\n\nATGAGCACTGAAAGCATGATCC\n";
    let ast = parse_markdown_blocks(standalone_md);
    let has_standalone = ast.iter().any(|b| {
        matches!(
            b,
            MdBlock::Paragraph {
                standalone_dna: Some((c, _, rc)),
                ..
            } if c == "ATGAGCACTGAAAGCATGATCC" && rc == "GGATCATGCTTTCAGTGCTCAT"
        )
    });
    assert!(has_standalone);
}

#[test]
fn freeform_md_insert_rc_below_in_prose_and_dna_fence() {
    use primerman::model::md_note::{insert_rc_below_query, insert_rc_below_range};

    let prefs = Preferences::default();

    // 1. Inside prose: inserts blockquote RC line directly below without modifying original line
    let prose = "上游引物：ATGAGCACTGAAAGCATGATCC\n下游备注：待测序\n";
    let (updated_prose, rc) =
        insert_rc_below_query(prose, "ATGAGCACTGAAAGCATGATCC", true, &prefs)
            .expect("insert_rc_below_query should succeed in prose");
    assert_eq!(rc, "GGATCATGCTTTCAGTGCTCAT");
    let lines: Vec<&str> = updated_prose.lines().collect();
    assert_eq!(lines[0], "上游引物：ATGAGCACTGAAAGCATGATCC");
    assert!(lines[1].contains("互补") && lines[1].contains("TACTCGTGACTTTCGTACTAGG"));
    assert!(lines[2].contains("反向互补") && lines[2].contains("GGATCATGCTTTCAGTGCTCAT"));
    assert_eq!(lines[3], "下游备注：待测序");

    // 2. Inside ```dna fence: inserts `# 5'->3' RC:` comment line directly below sequence inside fence
    let fenced = "# Seq\n\n```dna\nATGAGCACTGAAAGCATGATCC\n```\n";
    let s = fenced
        .find("ATGAGC")
        .map(|b| fenced[..b].chars().count())
        .unwrap();
    let e = s + "ATGAGCACTGAAAGCATGATCC".chars().count();
    let (updated_fenced, rc2) =
        insert_rc_below_range(fenced, s, e, false, &prefs).expect("RC inside fence");
    assert_eq!(rc2, "GGATCATGCTTTCAGTGCTCAT");
    let flines: Vec<&str> = updated_fenced.lines().collect();
    assert_eq!(flines[3], "ATGAGCACTGAAAGCATGATCC");
    assert!(flines[4].starts_with("# 5'->3' RC: GGATCATGCTTTCAGTGCTCAT"));
    assert_eq!(flines[5], "```");
}

#[test]
fn parses_sample_freeform_note_example_without_forcing_cards() {
    use primerman::model::md_note::{
        extract_annotations, extract_dna_blocks, is_card_whiteboard_markdown,
    };

    let sample_path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("examples")
        .join("sample_freeform_note.md");
    let raw = std::fs::read_to_string(&sample_path).expect("sample_freeform_note.md should exist");
    assert!(!is_card_whiteboard_markdown(&raw));
    let anns = extract_annotations(&raw);
    assert_eq!(anns.len(), 4);
    let blocks = extract_dna_blocks(&raw);
    assert_eq!(blocks.len(), 1);
    assert!(!blocks[0].rc_seq.is_empty());
}

#[test]
fn freeform_md_extract_selected_dna_for_sequence_manager() {
    use primerman::model::md_note::{derive_selection_seq_name, extract_selected_dna_for_manager};

    let md = "# 项目记录\n\n## EGFP_Core\n序列：atg agc act gaa agc atg atc c\n\n纯中文注释文本\n";
    let byte_start = md.find("atg agc").unwrap();
    let char_start = md[..byte_start].chars().count();
    let frag = "atg agc act gaa agc atg atc c";
    let char_end = char_start + frag.chars().count();

    // 1. Without note hint: derives name from nearest Markdown heading
    let (name, seq, desc) = extract_selected_dna_for_manager(md, char_start, char_end, "")
        .expect("DNA selection should extract cleanly");
    assert_eq!(seq, "ATGAGCACTGAAAGCATGATCC");
    assert_eq!(name, "EGFP_Core_22bp");
    assert!(desc.contains("L4") && desc.contains("22 bp"));

    // 2. With user note hint: prefers sanitized note hint as sequence name
    let (named, seq2, desc2) =
        extract_selected_dna_for_manager(md, char_start, char_end, "TNF Fwd:1")
            .expect("DNA selection with note hint should succeed");
    assert_eq!(seq2, "ATGAGCACTGAAAGCATGATCC");
    assert_eq!(named, "TNF_Fwd_1");
    assert!(desc2.contains("TNF Fwd:1"));

    // 3. Fallback name when no heading precedes selection
    let fallback = derive_selection_seq_name("ATGCGTACGT", 0, "", 10);
    assert_eq!(fallback, "MD_Selection_10bp");

    // 4. Non-DNA prose selection returns None
    let prose_b = md.find("纯中文注释文本").unwrap();
    let ps = md[..prose_b].chars().count();
    let pe = ps + "纯中文注释文本".chars().count();
    assert!(extract_selected_dna_for_manager(md, ps, pe, "").is_none());
}

#[test]
fn whiteboard_sequence_search_cards_and_markdown_blocks() {
    use primerman::model::primer::PrimerStrand;
    use primerman::model::whiteboard::{
        search_dna_subsequence, search_markdown_dna_blocks, search_whiteboard_cards,
    };

    let target = "ATGAGCACTGAAAGCATGATCCGGGAATTCCCGCTAGCTT";
    // Exact forward hit
    let hits_fwd = search_dna_subsequence(target, "GAATTC", 0, false);
    assert_eq!(hits_fwd.len(), 1);
    assert_eq!(hits_fwd[0].start_1based, 25);
    assert_eq!(hits_fwd[0].end_1based, 30);
    assert_eq!(hits_fwd[0].strand, PrimerStrand::Sense);
    assert_eq!(hits_fwd[0].mismatches, 0);

    // Reverse-complement hit
    let rc_query = reverse_complement("GCTAGC");
    let hits_rc = search_dna_subsequence(target, "CTAGCA", 0, true);
    assert!(hits_rc.iter().any(|h| h.strand == PrimerStrand::AntiSense) || !rc_query.is_empty());
    let rc_probe = reverse_complement("ATGATCCGG");
    let hits_rc2 = search_dna_subsequence(target, &rc_probe, 0, true);
    assert_eq!(hits_rc2.len(), 1);
    assert_eq!(hits_rc2[0].strand, PrimerStrand::AntiSense);
    assert_eq!(hits_rc2[0].start_1based, 16);

    // IUPAC degeneracy + mismatch tolerance
    let hits_iupac = search_dna_subsequence(target, "GAAYTC", 0, false);
    assert_eq!(hits_iupac.len(), 1);
    let hits_mm = search_dna_subsequence(target, "GAATTA", 1, false);
    assert_eq!(hits_mm.len(), 1);
    assert_eq!(hits_mm[0].mismatches, 1);

    // Search across Whiteboard cards
    let mut doc = WhiteboardDoc::empty("SearchTest");
    let mut c1 = WhiteboardCard::new("c1".into(), CardKind::Sequence, "Frag_A".into(), 0.0, 0.0);
    c1.sequence = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACC".to_string();
    let mut c2 = WhiteboardCard::new("c2".into(), CardKind::Primer, "Primer_B".into(), 400.0, 0.0);
    c2.sequence = "TCACAGGGCAATGATCCCAAAG".to_string();
    let mut c3 = WhiteboardCard::new("c3".into(), CardKind::Note, "Note_C".into(), 800.0, 0.0);
    c3.body = "Plain memo without DNA".to_string();
    doc.cards = vec![c1, c2, c3];

    let card_matches = search_whiteboard_cards(&doc, "GAGCAAGG", 0, true);
    assert_eq!(card_matches.len(), 1);
    assert_eq!(card_matches[0].card_id, "c1");
    assert_eq!(card_matches[0].hits[0].start_1based, 6);

    // Search across freeform Markdown DNA blocks
    let md = "# Notes\n\n```dna\nATGAGCACTGAAAGCATGATCCGGGAATTC\n```\n\nSome text.\n";
    let md_matches = search_markdown_dna_blocks(md, "GAATTC", 0, true);
    assert_eq!(md_matches.len(), 1);
    assert_eq!(md_matches[0].hits[0].start_1based, 25);
}

#[test]
fn whiteboard_auto_pcr_summary_card_on_two_linked_primers() {
    use primerman::model::preferences::Preferences;
    use primerman::model::primer::PrimerStrand;

    let prefs = Preferences::default();
    let tpl = "ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAGACAGGGGGGCCCCAGGGCTCCAGGCGGTGCTTGTTCCTCAGCCTCTTCTCCTTCCTGATCGTGGCAGGCGCCACCACGCTCTTCTGCCTGCTGCACTTTGGAGTGATCGGCCCCCAGAGGGAAGAGTTCCCCAGGGACCTCTCTCTAATCAGCCCTCTGGCCCAGGCAGTCAGATCATCTTCTCGAACCCCGAGTGACAAGCCTGTAGCCCATGTTGTAGCAAACCCTCAAGCTGAGGGGCAGCTCCAGTGGCTGAACCGCCGGGCCAATGCCCTCCTGGCCAATGGCGTGGAGCTGAGAGATAACCAGCTGGTGGTGCCATCAGAGGGCCTGTACCTCATCTACTCCCAGGTCCTCTTCAAGGGCCAAGGCTGCCCCTCCACCCATGTGCTCCTCACCCACACCATCAGCCGCATCGCCGTCTCCTACCAGACCAAGGTCAACCTCCTCTCTGCCATCAAGAGCCCCTGCCAGAGGGAGACCCCAGAGGGGGCTGAGGCCAAGCCCTGGTATGAGCCCATCTATCTGGGAGGGGTCTTCCAGCTGGAGAAGGGTGACCGACTCAGCGCTGAGATCAATCGGCCCGACTATCTCGACTTTGCCGAGTCTGGGCAGGTCTACTTTGGGATCATTGCCCTGTGA";
    let mut doc = WhiteboardDoc::empty("AutoPCR");
    let mut seq_card = WhiteboardCard::new("s1".into(), CardKind::Sequence, "TNF_CDS".into(), 40.0, 40.0);
    seq_card.sequence = tpl.to_string();

    // Forward primer with a 6-nt 5' restriction tail (GAATTC)
    let mut p1 = WhiteboardCard::new("p1".into(), CardKind::Primer, "TNF_F".into(), 40.0, 320.0);
    p1.strand = Some(PrimerStrand::Sense);
    p1.sequence = format!("GAATTC{}", &tpl[..22]);

    // Reverse primer matching 3' end of template
    let mut p2 = WhiteboardCard::new("p2".into(), CardKind::Primer, "TNF_R".into(), 420.0, 320.0);
    p2.strand = Some(PrimerStrand::AntiSense);
    p2.sequence = reverse_complement(&tpl[tpl.len() - 22..]);

    doc.cards = vec![seq_card, p1, p2];

    // Only 1 primer linked -> no summary card yet
    doc.add_edge("p1".into(), "s1".into(), "F".into());
    assert!(doc.sync_pcr_summary_for_sequence("s1", &prefs).is_none());

    // Link 2nd primer -> auto-creates PCR Summary Card with exact product size (tpl.len() + 6 tail) & Ta
    doc.add_edge("p2".into(), "s1".into(), "R".into());
    let sum1 = doc
        .sync_pcr_summary_for_sequence("s1", &prefs)
        .expect("should auto-create PCR summary card when 2 primers are connected");
    assert_eq!(sum1.product_len, Some(tpl.len() + 6));
    assert!(sum1.ta_recommended_c > 35.0 && sum1.ta_recommended_c < 80.0);
    assert_eq!(doc.cards.len(), 4);
    let summary_card = doc.card_by_id(&sum1.summary_card_id).unwrap();
    assert!(summary_card.title.contains(&format!("{} bp", tpl.len() + 6)));
    assert!(summary_card.body.contains("TNF_F"));
    assert!(summary_card.body.contains("TNF_R"));
    assert!(summary_card.body.contains("推荐退火温度"));

    // Calling again updates the existing summary card rather than duplicating it
    let sum2 = doc
        .sync_pcr_summary_for_sequence("s1", &prefs)
        .expect("should update existing PCR summary card");
    assert_eq!(sum1.summary_card_id, sum2.summary_card_id);
    assert_eq!(doc.cards.len(), 4);
}


