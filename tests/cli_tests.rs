use primerman::cli::{
    dispatch_tool, handle_mcp_jsonrpc_message, process_batch_ndjson, run_cli, EXIT_INVALID_ARG,
    EXIT_NOT_FOUND, EXIT_OK,
};
use serde_json::{json, Value};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};

static TEST_SEQ: AtomicU64 = AtomicU64::new(1);

fn temp_file(stem: &str, ext: &str) -> PathBuf {
    let n = TEST_SEQ.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    std::env::temp_dir().join(format!("primerman_cli_test_{}_{}_{}.{}", pid, stem, n, ext))
}

fn s_args(items: &[&str]) -> Vec<String> {
    items.iter().map(|s| s.to_string()).collect()
}

#[test]
fn cli_schema_discovery_all_formats() {
    let base = run_cli(&s_args(&["schema"]));
    assert_eq!(base.exit_code, EXIT_OK);
    assert!(base.envelope.ok);
    let data = base.envelope.data.as_ref().unwrap();
    let count = data["tool_count"].as_u64().unwrap();
    assert!(count >= 24, "expected >=24 AI tools, got {}", count);

    let oai = run_cli(&s_args(&["schema", "--format", "openai"]));
    assert_eq!(oai.exit_code, EXIT_OK);
    let oai_tools = oai.envelope.data.as_ref().unwrap()["tools"]
        .as_array()
        .unwrap();
    assert_eq!(oai_tools.len() as u64, count);
    assert_eq!(oai_tools[0]["type"], "function");
    assert!(oai_tools[0]["function"]["parameters"].is_object());

    let mcp = run_cli(&s_args(&["schema", "--format", "mcp"]));
    assert_eq!(mcp.exit_code, EXIT_OK);
    let mcp_tools = mcp.envelope.data.as_ref().unwrap()["tools"]
        .as_array()
        .unwrap();
    assert_eq!(mcp_tools.len() as u64, count);
    assert!(mcp_tools[0]["inputSchema"].is_object());
}

#[test]
fn cli_sequence_operations_and_formats() {
    // Reverse complement via CLI flags
    let out = run_cli(&s_args(&[
        "seq",
        "transform",
        "--seq",
        "atg gct aac",
        "--op",
        "rc",
    ]));
    assert_eq!(out.exit_code, EXIT_OK);
    let d = out.envelope.data.as_ref().unwrap();
    assert_eq!(d["output"], "GTTAGCCAT");
    assert_eq!(d["length"], 9);

    // Compact JSON & Text output rendering
    let text_out = run_cli(&s_args(&[
        "seq",
        "transform",
        "--seq",
        "ATGCG",
        "--op",
        "comp",
        "--format",
        "text",
    ]));
    assert_eq!(text_out.exit_code, EXIT_OK);
    assert!(text_out.render().contains("TACGC"));

    // Sequence info
    let info = dispatch_tool("seq_info", &json!({"seq": "ATGCGCTAGC"}));
    assert!(info.ok);
    let id = info.data.unwrap();
    assert_eq!(id["length"], 10);
    assert_eq!(id["counts"]["G"], 3);
    assert_eq!(id["counts"]["C"], 3);
    assert_eq!(id["gc_percent"], 60.0);

    // Translation +1
    let tr = dispatch_tool("seq_translate", &json!({"seq": "ATGGCTTAA", "frame": 1}));
    assert!(tr.ok);
    let td = tr.data.unwrap();
    assert_eq!(td["protein"], "MA*");
    assert_eq!(td["stop_codon_count"], 1);

    // Subsequence extraction (1-based inclusive) with RC
    let ex = dispatch_tool(
        "seq_extract",
        &json!({"seq": "ATGAGCACTGAAAGCATGATCC", "start": 1, "end": 6, "rc": true}),
    );
    assert!(ex.ok);
    assert_eq!(ex.data.unwrap()["sequence"], "GCTCAT");
}

#[test]
fn cli_primer_tm_fold_dimer_and_analyze() {
    // Dual Tm engine (Breslauer + SantaLucia + 3-method Oligo)
    let tm = run_cli(&s_args(&[
        "primer",
        "tm",
        "--seq",
        "ATGAGCACTGAAAGCATGATCC",
        "--na-mm",
        "50",
        "--mg-mm",
        "1.5",
    ]));
    assert_eq!(tm.exit_code, EXIT_OK);
    let td = tm.envelope.data.as_ref().unwrap();
    assert_eq!(td["length"], 22);
    assert!(td["tm_breslauer_c"].as_f64().unwrap() > 45.0);
    assert!(td["tm_santalucia_c"].as_f64().unwrap() > 45.0);
    assert!(td["suggested_ta_c"].as_f64().is_some());

    // Zuker MFE 2D folding + SVG output
    let svg_path = temp_file("fold", "svg");
    let fold = dispatch_tool(
        "primer_fold",
        &json!({
            "seq": "GCGCGCAAAAGCGCGC",
            "svg_out": svg_path.to_string_lossy()
        }),
    );
    assert!(fold.ok);
    let fd = fold.data.unwrap();
    assert!(fd["min_dg_kcal"].as_f64().unwrap() < 0.0);
    assert!(fd["pair_count"].as_u64().unwrap() >= 4);
    assert!(svg_path.exists());
    let svg_text = std::fs::read_to_string(&svg_path).unwrap();
    assert!(svg_text.contains("<svg"));
    let _ = std::fs::remove_file(&svg_path);

    // Pairwise cross-dimer check
    let dim = dispatch_tool(
        "primer_dimer",
        &json!({
            "seq1": "ATGAGCACTGAAAGCGCGCGC",
            "seq2": "TCACAGGGCAATGAAGCGCGC"
        }),
    );
    assert!(dim.ok);
    let dd = dim.data.unwrap();
    assert_eq!(dd["mode"], "cross_dimer");
    assert!(dd["max_continuous_bp"].as_u64().unwrap() >= 4);

    // Pair analysis against TNF-alpha template
    let template = "ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAGACAGGGGGGCCCCAGGGCTCCAGGCGGTGCTTGTTCCTCAGCCTCTTCTCCTTCCTGATCGTGGCAGGCGCCACCACGCTCTTCTGCCTGCTGCACTTTGGAGTGATCGGCCCCCAGAGGGAAGAGTTCCCCAGGGACCTCTCTCTAATCAGCCCTCTGGCCCAGGCAGTCAGATCATCTTCTCGAACCCCGAGTGACAAGCCTGTAGCCCATGTTGTAGCAAACCCTCAAGCTGAGGGGCAGCTCCAGTGGCTGAACCGCCGGGCCAATGCCCTCCTGGCCAATGGCGTGGAGCTGAGAGATAACCAGCTGGTGGTGCCATCAGAGGGCCTGTACCTCATCTACTCCCAGGTCCTCTTCAAGGGCCAAGGCTGCCCCTCCACCCATGTGCTCCTCACCCACACCATCAGCCGCATCGCCGTCTCCTACCAGACCAAGGTCAACCTCCTCTCTGCCATCAAGAGCCCCTGCCAGAGGGAGACCCCAGAGGGGGCTGAGGCCAAGCCCTGGTATGAGCCCATCTATCTGGGAGGGGTCTTCCAGCTGGAGAAGGGTGACCGACTCAGCGCTGAGATCAATCGGCCCGACTATCTCGACTTTGCCGAGTCTGGGCAGGTCTACTTTGGGATCATTGCCCTGTGA";
    let pa = dispatch_tool(
        "primer_analyze",
        &json!({
            "sense": "ATGAGCACTGAAAGCATGATCC",
            "antisense": "TCACAGGGCAATGATCCCAAAG",
            "template": template
        }),
    );
    assert!(pa.ok);
    let pad = pa.data.unwrap();
    assert_eq!(pad["mode"], "pair");
    assert_eq!(pad["pair"]["product_length"], template.len());
    assert!(pad["pair"]["ta_opt_c"].as_f64().unwrap() > 40.0);
}

#[test]
fn cli_primer_search_and_export_whiteboard() {
    let template = "ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAGACAGGGGGGCCCCAGGGCTCCAGGCGGTGCTTGTTCCTCAGCCTCTTCTCCTTCCTGATCGTGGCAGGCGCCACCACGCTCTTCTGCCTGCTGCACTTTGGAGTGATCGGCCCCCAGAGGGAAGAGTTCCCCAGGGACCTCTCTCTAATCAGCCCTCTGGCCCAGGCAGTCAGATCATCTTCTCGAACCCCGAGTGACAAGCCTGTAGCCCATGTTGTAGCAAACCCTCAAGCTGAGGGGCAGCTCCAGTGGCTGAACCGCCGGGCCAATGCCCTCCTGGCCAATGGCGTGGAGCTGAGAGATAACCAGCTGGTGGTGCCATCAGAGGGCCTGTACCTCATCTACTCCCAGGTCCTCTTCAAGGGCCAAGGCTGCCCCTCCACCCATGTGCTCCTCACCCACACCATCAGCCGCATCGCCGTCTCCTACCAGACCAAGGTCAACCTCCTCTCTGCCATCAAGAGCCCCTGCCAGAGGGAGACCCCAGAGGGGGCTGAGGCCAAGCCCTGGTATGAGCCCATCTATCTGGGAGGGGTCTTCCAGCTGGAGAAGGGTGACCGACTCAGCGCTGAGATCAATCGGCCCGACTATCTCGACTTTGCCGAGTCTGGGCAGGTCTACTTTGGGATCATTGCCCTGTGA";
    let wb_path = temp_file("search_export", "md");
    let res = dispatch_tool(
        "primer_search",
        &json!({
            "template": template,
            "product_min": 150,
            "product_max": 600,
            "len_min": 18,
            "len_max": 22,
            "mode": "auto",
            "top": 5,
            "export_whiteboard": wb_path.to_string_lossy()
        }),
    );
    assert!(res.ok);
    let d = res.data.unwrap();
    assert!(d["total_pairs_found"].as_u64().unwrap() > 0);
    assert!(wb_path.exists());

    // Inspect the exported Markdown whiteboard via CLI
    let insp = dispatch_tool(
        "whiteboard_inspect",
        &json!({"file": wb_path.to_string_lossy()}),
    );
    assert!(insp.ok);
    let id = insp.data.unwrap();
    assert_eq!(id["card_count"], 4);
    assert_eq!(id["edge_count"], 3);
    let _ = std::fs::remove_file(&wb_path);
}

#[test]
fn cli_scan_enzymes_and_motifs() {
    let seq = "ATGGAATTCGCTAGCGATCGGATCCAAGCTTTATAAATAA";
    let enz = dispatch_tool(
        "scan_enzymes",
        &json!({"seq": seq, "names": "EcoRI,BamHI,HindIII", "include_non_cutters": true}),
    );
    assert!(enz.ok);
    let ed = enz.data.unwrap();
    assert_eq!(ed["enzymes_scanned"], 3);
    assert_eq!(ed["cutter_count"], 3);

    let mot = dispatch_tool("scan_motifs", &json!({"seq": seq}));
    assert!(mot.ok);
    assert!(mot.data.unwrap()["motifs_scanned"].as_u64().unwrap() > 0);
}

#[test]
fn cli_whiteboard_full_crud_audit_and_db_sync() {
    let wb_path = temp_file("board", "md");
    let db_path = temp_file("primers", "json");
    let wb_str = wb_path.to_string_lossy().to_string();
    let db_str = db_path.to_string_lossy().to_string();

    // 1. Create empty board
    let c = dispatch_tool(
        "whiteboard_create",
        &json!({"file": wb_str, "title": "AI Assay Board"}),
    );
    assert!(c.ok);

    // 2. Add two primers with --auto-ta
    let p1 = dispatch_tool(
        "whiteboard_add_card",
        &json!({
            "file": wb_str,
            "kind": "primer",
            "title": "GeneX_F",
            "seq": "ATGAGCACTGAAAGCATGATCC",
            "strand": "sense",
            "purpose": "PCR-F",
            "auto_ta": true
        }),
    );
    assert!(p1.ok);
    let id1 = p1.data.unwrap()["card"]["id"].as_str().unwrap().to_string();

    let p2 = dispatch_tool(
        "whiteboard_add_card",
        &json!({
            "file": wb_str,
            "kind": "primer",
            "title": "GeneX_R",
            "seq": "TCACAGGGCAATGATCCCAAAG",
            "strand": "antisense",
            "purpose": "PCR-R",
            "auto_ta": true
        }),
    );
    assert!(p2.ok);
    let id2 = p2.data.unwrap()["card"]["id"].as_str().unwrap().to_string();

    // 3. Link primers by title
    let lk = dispatch_tool(
        "whiteboard_link",
        &json!({"file": wb_str, "from": "GeneX_F", "to": "GeneX_R", "label": "PCR pair"}),
    );
    assert!(lk.ok);

    // 4. Transform a slice [0, 4) of card 1 with RC and revert with RC
    let tr1 = dispatch_tool(
        "whiteboard_transform_card",
        &json!({"file": wb_str, "id": id1, "op": "rc", "start": 0, "end": 4}),
    );
    assert!(tr1.ok);
    let tr2 = dispatch_tool(
        "whiteboard_transform_card",
        &json!({"file": wb_str, "id": id1, "op": "rc", "start": 0, "end": 4}),
    );
    assert!(tr2.ok);
    assert_eq!(
        tr2.data.unwrap()["after_sequence"],
        "ATGAGCACTGAAAGCATGATCC"
    );

    // 5. Audit board (dual Tm + Zuker MFE + cross-dimer)
    let audit = dispatch_tool("whiteboard_audit", &json!({"file": wb_str}));
    assert!(audit.ok);
    let ad = audit.data.unwrap();
    assert_eq!(ad["primer_count"], 2);
    assert_eq!(ad["linked_pair_count"], 1);

    // 6. Auto-layout
    let lay = dispatch_tool("whiteboard_layout", &json!({"file": wb_str}));
    assert!(lay.ok);

    // 7. Import whiteboard primers into sandboxed Primer Database
    let imp = dispatch_tool(
        "db_import_whiteboard",
        &json!({"file": wb_str, "db_file": db_str, "set": "AI_Run_1"}),
    );
    assert!(imp.ok);
    assert_eq!(imp.data.unwrap()["imported_count"], 2);

    // Re-importing same primers deduplicates cleanly
    let imp2 = dispatch_tool(
        "db_import_whiteboard",
        &json!({"file": wb_str, "db_file": db_str, "set": "AI_Run_1"}),
    );
    assert!(imp2.ok);
    assert_eq!(imp2.data.as_ref().unwrap()["imported_count"], 0);
    assert_eq!(imp2.data.as_ref().unwrap()["skipped_duplicates"], 2);

    // List & remove from DB
    let lst = dispatch_tool("db_list", &json!({"db_file": db_str, "set": "AI_Run_1"}));
    assert!(lst.ok);
    assert_eq!(lst.data.unwrap()["sets"][0]["primer_count"], 2);

    let rm = dispatch_tool(
        "db_remove",
        &json!({"db_file": db_str, "set": "AI_Run_1", "name": "GeneX_R"}),
    );
    assert!(rm.ok);
    assert_eq!(rm.data.unwrap()["remaining_primers"], 1);

    // 8. Unlink and remove card
    let ul = dispatch_tool(
        "whiteboard_unlink",
        &json!({"file": wb_str, "from": id1, "to": id2}),
    );
    assert!(ul.ok);
    let rmc = dispatch_tool("whiteboard_remove_card", &json!({"file": wb_str, "id": id2}));
    assert!(rmc.ok);
    assert_eq!(rmc.data.unwrap()["card_count"], 1);

    let _ = std::fs::remove_file(&wb_path);
    let _ = std::fs::remove_file(&db_path);
}

#[test]
fn cli_json_override_batch_and_mcp_protocol() {
    // Direct --json payload + deterministic error exit codes
    let ok_res = run_cli(&s_args(&[
        "primer",
        "tm",
        "--json",
        r#"{"seq":"ATGAGCACTGAAAGCATGATCC","na_mm":50}"#,
    ]));
    assert_eq!(ok_res.exit_code, EXIT_OK);

    let bad_arg = run_cli(&s_args(&["seq", "transform", "--seq", "12345", "--op", "rc"]));
    assert_eq!(bad_arg.exit_code, EXIT_INVALID_ARG);
    assert!(!bad_arg.envelope.ok);

    let not_found = run_cli(&s_args(&[
        "whiteboard",
        "inspect",
        "--file",
        "/nonexistent/primerman_missing_board.md",
    ]));
    assert_eq!(not_found.exit_code, EXIT_NOT_FOUND);

    // Streaming NDJSON batch processing
    let batch_in = r#"
{"id": "job1", "command": "seq_transform", "args": {"seq": "ATGC", "op": "rc"}}
{"id": "job2", "argv": ["primer", "tm", "--seq", "ATGAGCACTGAAAGCATGATCC"]}
{"id": "job3", "command": "nonexistent_cmd", "args": {}}
"#;
    let batch_out = process_batch_ndjson(batch_in);
    assert_eq!(batch_out.len(), 3);
    assert_eq!(batch_out[0]["id"], "job1");
    assert_eq!(batch_out[0]["ok"], true);
    assert_eq!(batch_out[0]["data"]["output"], "GCAT");
    assert_eq!(batch_out[1]["ok"], true);
    assert_eq!(batch_out[2]["ok"], false);

    // Built-in MCP JSON-RPC 2.0 server dispatcher
    let init_resp = handle_mcp_jsonrpc_message(&json!({
        "jsonrpc": "2.0",
        "id": 1,
        "method": "initialize",
        "params": {}
    }))
    .unwrap();
    assert_eq!(init_resp["result"]["serverInfo"]["name"], "primerMAN");

    // Notification returns None
    assert!(handle_mcp_jsonrpc_message(&json!({
        "jsonrpc": "2.0",
        "method": "notifications/initialized"
    }))
    .is_none());

    let list_resp = handle_mcp_jsonrpc_message(&json!({
        "jsonrpc": "2.0",
        "id": 2,
        "method": "tools/list"
    }))
    .unwrap();
    assert!(list_resp["result"]["tools"].as_array().unwrap().len() >= 24);

    let call_resp = handle_mcp_jsonrpc_message(&json!({
        "jsonrpc": "2.0",
        "id": 3,
        "method": "tools/call",
        "params": {
            "name": "seq_transform",
            "arguments": {"seq": "ATGCTA", "op": "rc"}
        }
    }))
    .unwrap();
    assert_eq!(call_resp["result"]["isError"], false);
    let inner_text = call_resp["result"]["content"][0]["text"].as_str().unwrap();
    let parsed_inner: Value = serde_json::from_str(inner_text).unwrap();
    assert_eq!(parsed_inner["ok"], true);
    assert_eq!(parsed_inner["data"]["output"], "TAGCAT");

    let unknown_method = handle_mcp_jsonrpc_message(&json!({
        "jsonrpc": "2.0",
        "id": 4,
        "method": "unknown/method"
    }))
    .unwrap();
    assert_eq!(unknown_method["error"]["code"], -32601);
}

#[test]
fn cli_freeform_md_inspect_annotate_and_insert_rc() {
    let md_path = std::env::temp_dir().join(format!(
        "primerman_freeform_cli_test_{}.md",
        std::process::id()
    ));
    let initial = "# PCR 笔记\n\n正向引物：ATGAGCACTGAAAGCATGATCC\n\n```dna\nATGCGATTCGGACTGACC\n```\n";
    std::fs::write(&md_path, initial).unwrap();
    let md_str = md_path.to_str().unwrap();

    // 1. Annotate target primer with purple highlight & note
    let ann_res = run_cli(&s_args(&[
        "md",
        "annotate",
        "--file",
        md_str,
        "--target",
        "ATGAGCACTGAAAGCATGATCC",
        "--color",
        "purple",
        "--note",
        "TNF_Fwd_1 Ta 58C",
    ]));
    assert!(ann_res.envelope.ok);
    let ann_data = ann_res.envelope.data.unwrap();
    assert_eq!(ann_data["annotation_count"], 1);

    // 2. Insert reverse complement directly below the fenced sequence
    let rc_res = run_cli(&s_args(&[
        "md",
        "insert-rc",
        "--file",
        md_str,
        "--seq",
        "ATGCGATTCGGACTGACC",
        "--include-comp",
        "true",
    ]));
    assert!(rc_res.envelope.ok);
    let rc_data = rc_res.envelope.data.unwrap();
    assert_eq!(rc_data["rc_seq"], "GGTCAGTCCGAATCGCAT");

    // 3. Inspect updated freeform .md without converting to cards
    let insp_res = run_cli(&s_args(&["md", "inspect", md_str]));
    assert!(insp_res.envelope.ok);
    let insp = insp_res.envelope.data.unwrap();
    assert_eq!(insp["is_card_whiteboard"], false);
    assert_eq!(insp["annotation_count"], 1);
    assert_eq!(insp["annotations"][0]["color"], "purple");
    assert_eq!(
        insp["annotations"][0]["dna"]["rc_seq"],
        "GGATCATGCTTTCAGTGCTCAT"
    );
    assert_eq!(insp["dna_block_count"], 1);
    assert_eq!(insp["dna_blocks"][0]["rc_seq"], "GGTCAGTCCGAATCGCAT");

    let saved = std::fs::read_to_string(&md_path).unwrap();
    assert!(saved.contains("==ATGAGCACTGAAAGCATGATCC==<!-- @note(purple): TNF_Fwd_1 Ta 58C -->"));
    assert!(saved.contains("# 5'->3' RC:   GGTCAGTCCGAATCGCAT"));

    let _ = std::fs::remove_file(&md_path);
}

#[test]
fn cli_plasmid_and_cloning_tools_end_to_end() {
    // 1. Verify full 36-tool catalog across schema & MCP tools/list
    let schema_res = run_cli(&s_args(&["schema"]));
    assert_eq!(schema_res.exit_code, EXIT_OK);
    let schema_data = schema_res.envelope.data.unwrap();
    assert_eq!(schema_data["tool_count"].as_u64().unwrap(), 45);

    let mcp_list = handle_mcp_jsonrpc_message(&json!({
        "jsonrpc": "2.0",
        "id": 99,
        "method": "tools/list"
    }))
    .unwrap();
    assert_eq!(mcp_list["result"]["tools"].as_array().unwrap().len(), 45);

    // 2. Inspect & convert example plasmid (.gb -> .dna -> inspect)
    let tmp_gb = std::env::temp_dir().join(format!("pm_cli_test_{}.gb", std::process::id()));
    let tmp_dna = std::env::temp_dir().join(format!("pm_cli_test_{}.dna", std::process::id()));
    let tmp_svg = std::env::temp_dir().join(format!("pm_cli_test_{}.svg", std::process::id()));
    let demo = primerman::model::plasmid::PlasmidDoc::demo_plasmid();
    primerman::bio::plasmid_io::save_plasmid_to_file(&demo, &tmp_gb).unwrap();

    let insp = run_cli(&s_args(&[
        "plasmid",
        "inspect",
        tmp_gb.to_str().unwrap(),
        "--svg-out",
        tmp_svg.to_str().unwrap(),
    ]));
    assert!(insp.envelope.ok);
    let insp_d = insp.envelope.data.unwrap();
    assert_eq!(insp_d["length_bp"].as_u64().unwrap() as usize, demo.len());
    assert!(insp_d["unique_cutter_count"].as_u64().unwrap() >= 5);
    assert!(tmp_svg.exists());

    let conv = run_cli(&s_args(&[
        "plasmid",
        "convert",
        "--file",
        tmp_gb.to_str().unwrap(),
        "--out",
        tmp_dna.to_str().unwrap(),
    ]));
    assert!(conv.envelope.ok);
    assert!(tmp_dna.exists());

    // 3. Auto-annotate raw DNA sequence via CLI
    let ann = dispatch_tool(
        "plasmid_annotate",
        &json!({
            "seq": demo.sequence,
            "name": "RawPlasmid",
            "circular": true,
            "min_identity": 0.90,
            "detect_orfs": true
        }),
    );
    assert!(ann.ok);
    let ann_d = ann.data.unwrap();
    assert!(ann_d["added_library_features"].as_u64().unwrap() >= 4);

    // 4. Digest gel simulation + SVG export
    let gel_svg = std::env::temp_dir().join(format!("pm_cli_gel_{}.svg", std::process::id()));
    let dig = run_cli(&s_args(&[
        "clone",
        "digest-gel",
        "--file",
        tmp_dna.to_str().unwrap(),
        "--enzymes",
        "EcoRI,XhoI",
        "--svg-out",
        gel_svg.to_str().unwrap(),
    ]));
    assert!(dig.envelope.ok);
    let dig_d = dig.envelope.data.unwrap();
    assert_eq!(dig_d["fragment_count"], 2);
    assert!(gel_svg.exists());

    // 5. Golden Gate primer design + assembly
    let gg = dispatch_tool(
        "clone_golden_gate",
        &json!({
            "enzyme": "BsaI",
            "mode": "design_primers",
            "parts": [
                {
                    "name": "Backbone",
                    "sequence": "CTGAAAGGAGGAACTATATCCGGATTGGCGAATGGGACGCGCCCTGTAGCGGCGCATTAAGCGCGGCGGGTGTGGTGGTTACGCGCAGCGTGACCGCTACACTTGCCAGCGCCCTAGCGCCCGCTCCTTTCGCTTTCTTCCCTTCCTTTCTCGCCACGTTCGCCGGCTTTCCCCGTCAAGCTCTAAATCGGGGG",
                    "is_backbone": true
                },
                {
                    "name": "Insert",
                    "sequence": "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGTAA",
                    "is_backbone": false
                }
            ]
        }),
    );
    assert!(gg.ok);
    let gg_d = gg.data.unwrap();
    assert_eq!(gg_d["primers"].as_array().unwrap().len(), 2);

    // 6. Gibson Assembly primer design
    let gib = dispatch_tool(
        "clone_gibson",
        &json!({
            "mode": "design_primers",
            "overlap_bp": 24,
            "fragments": [
                {
                    "name": "Vector",
                    "sequence": "CTGAAAGGAGGAACTATATCCGGATTGGCGAATGGGACGCGCCCTGTAGCGGCGCATTAAGCGCGGCGGGTGTGGTGGTTACGCGCAGCGTGACCGCTACACTTGCCAGCGCCCTAGCGCCCGCTCCTTTCGCTTTCTTCCCTTCCTTTCTCGCCACGTTCGCCGGCTTTCCCCGTCAAGCTCTAAATCGGGGG"
                },
                {
                    "name": "Insert",
                    "sequence": "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGTAA"
                }
            ]
        }),
    );
    assert!(gib.ok);
    let gib_d = gib.data.unwrap();
    assert_eq!(gib_d["primers"].as_array().unwrap().len(), 2);
    assert_eq!(gib_d["junctions"].as_array().unwrap().len(), 2);

    // 7. Gateway BP + LR recombination chain
    let entr_path = std::env::temp_dir().join(format!("pm_cli_entr_{}.dna", std::process::id()));
    let bp = dispatch_tool(
        "clone_gateway",
        &json!({
            "mode": "bp",
            "insert_seq": primerman::bio::cloning::demo_gateway_insert(),
            "out": entr_path.to_str().unwrap()
        }),
    );
    assert!(bp.ok);
    assert!(entr_path.exists());

    let lr = dispatch_tool(
        "clone_gateway",
        &json!({
            "mode": "lr",
            "entry_file": entr_path.to_str().unwrap()
        }),
    );
    assert!(lr.ok);
    assert!(lr.data.unwrap()["product_plasmid"]["length_bp"].as_u64().unwrap() > 200);

    let _ = std::fs::remove_file(&tmp_gb);
    let _ = std::fs::remove_file(&tmp_dna);
    let _ = std::fs::remove_file(&tmp_svg);
    let _ = std::fs::remove_file(&gel_svg);
    let _ = std::fs::remove_file(&entr_path);
}

#[test]
fn cli_v044_new_tools_end_to_end() {
    use primerman::model::plasmid::PlasmidDoc;

    // 1. Verify all 9 new tools exist in schema
    let schema = dispatch_tool("schema", &json!({}));
    assert!(schema.ok);
    let sd = schema.data.unwrap();
    assert_eq!(sd["tool_count"].as_u64().unwrap(), 45);
    let names: Vec<&str> = sd["tools"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|t| t["name"].as_str())
        .collect();
    for required in [
        "ko_design",
        "mut_design",
        "mut_preview_cds",
        "plasmid_dual_insert",
        "plasmid_pull_to_whiteboard",
        "whiteboard_search",
        "db_export_whiteboard",
        "genome_extract",
        "trace_align",
    ] {
        assert!(names.contains(&required), "missing CLI tool: {}", required);
    }

    // 2. ko_design on built-in PH-1 FG2G33560
    let ko = dispatch_tool("ko_design", &json!({ "gene": "FG2G33560", "marker": "HTK" }));
    assert!(ko.ok, "ko_design failed: {:?}", ko.error);
    let kod = ko.data.unwrap();
    assert_eq!(kod["gene"], "FG2G33560");
    assert!(kod["primers"]["1F"]["seq_full"].as_str().unwrap().len() >= 18);

    // 2b. ko_design with custom cassette_seq auto-deriving 2R/3F tails and insert_len
    let cassette = "ATGGGTACCACTCTTGACGACACGGCTTACCGGTACCGCACCAGTGTCCCGGGGGACGCC\
                    GAGGCCATCGAGGCACTGGATGGGTCCTTCACCACCGACACCGTCTTCCGCGTCACCGCC\
                    ACCGGGGACGGCTTCACCCTGCGGGAGGTGCCGGTGGACCCGCCCCTGACCAAGGTGTTC\
                    CCCGACGACGAATCGGACGACGAATCGGACGACGGGGAGGACGGCGACCCGGACTCCCGG";
    let expected_2r = primerman::ko::thermo::rc("ATGGGTACCACTCTTGACGACACGGC");
    let expected_3f = "GGGAGGACGGCGACCCGGACTCCCGG";
    let ko_custom = dispatch_tool(
        "ko_design",
        &json!({
            "gene": "FG2G33560",
            "marker": "NAT_CLI",
            "cassette_seq": cassette,
            "overlap_len": 26
        }),
    );
    assert!(ko_custom.ok, "ko_design custom cassette failed: {:?}", ko_custom.error);
    let kcd = ko_custom.data.unwrap();
    assert_eq!(kcd["marker"], "NAT_CLI");
    assert_eq!(kcd["insert_len"], 240);
    assert_eq!(kcd["amplicon_lengths"]["insert_len"], 240);
    assert!(kcd["primers"]["2R"]["seq_full"]
        .as_str()
        .unwrap()
        .starts_with(&expected_2r));
    assert!(kcd["primers"]["3F"]["seq_full"]
        .as_str()
        .unwrap()
        .starts_with(expected_3f));

    // 3. mut_preview_cds with codon + target AA recommendation
    let prev = dispatch_tool(
        "mut_preview_cds",
        &json!({ "gene": "FG2G33560", "codon_pos": 42, "target_aa": "K" }),
    );
    assert!(prev.ok, "mut_preview_cds failed: {:?}", prev.error);
    let pd = prev.data.unwrap();
    assert_eq!(pd["codon_info"]["codon_pos"], 42);
    assert_eq!(pd["codon_info"]["target_aa1"], "K");
    assert!(pd["codon_info"]["best_codon"].as_str().unwrap().len() == 3);

    // 4. mut_design with direct amino acid mutation (aa42>K)
    let md = dispatch_tool(
        "mut_design",
        &json!({ "gene": "FG2G33560", "muts": "aa42>K" }),
    );
    assert!(md.ok, "mut_design failed: {:?}", md.error);
    let mdd = md.data.unwrap();
    assert_eq!(mdd["mut_protein_all"].as_str().unwrap().chars().nth(41), Some('K'));
    assert!(mdd["items"][0]["seq_comparison"]["codons"].as_array().unwrap().len() >= 5);

    // 5. plasmid_dual_insert (EcoRI..HindIII -> recombinant + Insert-F/R)
    let demo_p = PlasmidDoc::demo_plasmid();
    let vec_file = temp_file("vec", "dna");
    let rec_file = temp_file("rec", "gb");
    primerman::bio::plasmid_io::save_plasmid_to_file(&demo_p, &vec_file).unwrap();
    let insert_seq = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAG";
    let di = dispatch_tool(
        "plasmid_dual_insert",
        &json!({
            "file": vec_file.to_str().unwrap(),
            "site1_enzyme": "EcoRI",
            "site2_enzyme": "HindIII",
            "insert_name": "TestGOI",
            "insert_seq": insert_seq,
            "homology_arm_bp": 20,
            "out": rec_file.to_str().unwrap()
        }),
    );
    assert!(di.ok, "plasmid_dual_insert failed: {:?}", di.error);
    let did = di.data.unwrap();
    assert_eq!(did["insert_pair"]["fwd"]["homology_len"], 20);
    assert_eq!(did["insert_pair"]["rev"]["homology_len"], 20);
    assert!(rec_file.exists());

    // 6. plasmid_pull_to_whiteboard + whiteboard_search
    let wb_file = temp_file("wb", "md");
    let pull = dispatch_tool(
        "plasmid_pull_to_whiteboard",
        &json!({
            "file": rec_file.to_str().unwrap(),
            "feature_name": "TestGOI",
            "whiteboard_file": wb_file.to_str().unwrap()
        }),
    );
    assert!(pull.ok, "plasmid_pull_to_whiteboard failed: {:?}", pull.error);
    let seq_card_id = pull.data.unwrap()["card_id"].as_str().unwrap().to_string();

    let srch = dispatch_tool(
        "whiteboard_search",
        &json!({ "file": wb_file.to_str().unwrap(), "query": "GAGCAAGG", "search_rc": true }),
    );
    assert!(srch.ok, "whiteboard_search failed: {:?}", srch.error);
    let srd = srch.data.unwrap();
    assert_eq!(srd["match_count"], 1);
    assert_eq!(srd["matches"][0]["hits"][0]["start_1based"], 6);

    // 7. db_add -> db_export_whiteboard -> whiteboard_link triggers auto_pcr_summary
    let db_file = temp_file("db", "json");
    let f_seq = format!("GAATTC{}", &insert_seq[..22]);
    let r_seq = primerman::model::iupac::reverse_complement(&insert_seq[insert_seq.len() - 22..]);
    assert!(dispatch_tool(
        "db_add",
        &json!({ "db_file": db_file.to_str().unwrap(), "name": "GOI_F", "strand": "sense", "seq": f_seq })
    ).ok);
    assert!(dispatch_tool(
        "db_add",
        &json!({ "db_file": db_file.to_str().unwrap(), "name": "GOI_R", "strand": "antisense", "seq": r_seq })
    ).ok);
    let exp = dispatch_tool(
        "db_export_whiteboard",
        &json!({ "db_file": db_file.to_str().unwrap(), "file": wb_file.to_str().unwrap() }),
    );
    assert!(exp.ok, "db_export_whiteboard failed: {:?}", exp.error);
    let exp_d = exp.data.unwrap();
    assert_eq!(exp_d["added"], 2);
    let pid_f = exp_d["exported"][0]["card_id"].as_str().unwrap().to_string();
    let pid_r = exp_d["exported"][1]["card_id"].as_str().unwrap().to_string();

    let l1 = dispatch_tool(
        "whiteboard_link",
        &json!({ "file": wb_file.to_str().unwrap(), "from": pid_f, "to": seq_card_id, "label": "F" }),
    );
    assert!(l1.ok);
    assert!(l1.data.unwrap().get("auto_pcr_summary").is_none());

    let l2 = dispatch_tool(
        "whiteboard_link",
        &json!({ "file": wb_file.to_str().unwrap(), "from": pid_r, "to": seq_card_id, "label": "R" }),
    );
    assert!(l2.ok);
    let l2d = l2.data.unwrap();
    assert_eq!(
        l2d["auto_pcr_summary"]["product_len_bp"].as_u64(),
        Some((insert_seq.len() + 6) as u64)
    );

    // 8. genome_extract on built-in PH-1
    let gext = dispatch_tool(
        "genome_extract",
        &json!({ "gene": "FG2G33560", "flank_up": 100, "flank_down": 100 }),
    );
    assert!(gext.ok, "genome_extract failed: {:?}", gext.error);
    assert!(gext.data.unwrap()["length_bp"].as_u64().unwrap() > 200);

    // 9. trace_align using minimal synthetic ABIF chromatogram
    let ref_seq = "AAACCCGGGTTTATGCCGGCTAAACCCGGGTTT";
    let read_bases = b"CCGGGTTTATGCGGGCTAAACCC";
    let ab1_file = temp_file("trace", "ab1");
    let mut dir = Vec::new();
    let mut payload = Vec::new();
    let base_off = 128usize;
    let push_entry = |dir: &mut Vec<u8>, payload: &mut Vec<u8>, tag: &[u8; 4], num: u32, data: &[u8]| {
        dir.extend_from_slice(tag);
        dir.extend_from_slice(&num.to_be_bytes());
        dir.extend_from_slice(&2u16.to_be_bytes());
        dir.extend_from_slice(&1u16.to_be_bytes());
        dir.extend_from_slice(&(data.len() as u32).to_be_bytes());
        dir.extend_from_slice(&(data.len() as u32).to_be_bytes());
        if data.len() <= 4 {
            let mut inline = [0u8; 4];
            inline[..data.len()].copy_from_slice(data);
            dir.extend_from_slice(&inline);
        } else {
            let off = (base_off + payload.len()) as u32;
            payload.extend_from_slice(data);
            dir.extend_from_slice(&off.to_be_bytes());
        }
        dir.extend_from_slice(&0u32.to_be_bytes());
    };
    let step = 10usize;
    let n_samp = (read_bases.len() + 2) * step;
    let mut ch = [vec![5u16; n_samp], vec![5u16; n_samp], vec![5u16; n_samp], vec![5u16; n_samp]];
    let mut ploc = Vec::new();
    for (i, &b) in read_bases.iter().enumerate() {
        let pos = (i + 1) * step;
        ploc.push(pos as u16);
        let ci = match b { b'G' => 0, b'A' => 1, b'T' => 2, _ => 3 };
        ch[ci][pos] = 900;
    }
    let quals = vec![40u8; read_bases.len()];
    let cbytes: Vec<Vec<u8>> = ch.iter().map(|v| v.iter().flat_map(|x| x.to_be_bytes()).collect()).collect();
    let pbytes: Vec<u8> = ploc.iter().flat_map(|x| x.to_be_bytes()).collect();
    push_entry(&mut dir, &mut payload, b"FWO_", 1, b"GATC");
    push_entry(&mut dir, &mut payload, b"DATA", 9, &cbytes[0]);
    push_entry(&mut dir, &mut payload, b"DATA", 10, &cbytes[1]);
    push_entry(&mut dir, &mut payload, b"DATA", 11, &cbytes[2]);
    push_entry(&mut dir, &mut payload, b"DATA", 12, &cbytes[3]);
    push_entry(&mut dir, &mut payload, b"PBAS", 2, read_bases);
    push_entry(&mut dir, &mut payload, b"PLOC", 2, &pbytes);
    push_entry(&mut dir, &mut payload, b"PCON", 2, &quals);
    let dir_off = (base_off + payload.len()) as u32;
    let mut buf = vec![0u8; base_off];
    buf[0..4].copy_from_slice(b"ABIF");
    buf[4..6].copy_from_slice(&101u16.to_be_bytes());
    buf[18..22].copy_from_slice(&8u32.to_be_bytes());
    buf[26..30].copy_from_slice(&dir_off.to_be_bytes());
    buf.extend_from_slice(&payload);
    buf.extend_from_slice(&dir);
    std::fs::write(&ab1_file, &buf).unwrap();

    let tr = dispatch_tool(
        "trace_align",
        &json!({ "ab1_file": ab1_file.to_str().unwrap(), "ref_seq": ref_seq, "frame": 1 }),
    );
    assert!(tr.ok, "trace_align failed: {:?}", tr.error);
    let trd = tr.data.unwrap();
    assert_eq!(trd["diff_count"], 1);
    assert_eq!(trd["diffs"][0]["kind"], "SNP");

    let _ = std::fs::remove_file(&vec_file);
    let _ = std::fs::remove_file(&rec_file);
    let _ = std::fs::remove_file(&wb_file);
    let _ = std::fs::remove_file(&db_file);
    let _ = std::fs::remove_file(&ab1_file);
}


