use crate::bio::auto_annotate::{
    auto_annotate_plasmid, load_custom_feature_templates, AutoAnnotateOptions,
};
use crate::bio::cloning::{
    demo_gateway_pdest, demo_gateway_pdonr, design_gateway_attb_primers, design_gibson_assembly,
    design_golden_gate_primers, export_gel_svg, gel_relative_migration, lookup_type_iis,
    simulate_digest, simulate_gateway_bp, simulate_gateway_lr, simulate_gibson_direct_overlaps,
    simulate_golden_gate, simulate_ligation, GelLadder, GibsonFragment, GoldenGatePart,
};
use crate::bio::io::{open_sequence_file, LoadedFile};
use crate::bio::motif_scan::analyze_motifs;
use crate::bio::oligo_tools::{
    calc_oligo_tm, compute_planar_fold_layout, export_fold_svg, fold_dna_mfe_zuker,
    two_primer_complementarity,
};
use crate::bio::plasmid_io::{
    export_plasmid_svg, load_plasmid_from_file, load_plasmid_from_str, save_plasmid_to_file,
    to_genbank, to_primerman_dna_json,
};
use crate::bio::restriction::analyze_restriction_sites;
use crate::bio::search::{
    compute_t_ave, has_3_dinuc_repeats, max_homopolymer_run, run_primer_search, SearchProgress,
};
use crate::bio::structure::{
    analyze_primer, analyze_primer_pair, find_dimers, find_next_binding_site,
};
use crate::bio::thermo::{calc_optical_activity, gc_clamp_5prime};
use crate::cli::schema::{mcp_tools_list, openai_tools_schema, tool_catalog};
use crate::cli::CliError;
use crate::model::codon::{load_embedded_codon_tables, translate_dna};
use crate::model::database::{DatabasePrimer, PrimerDatabaseSet, PrimerDatabaseStore};
use crate::model::enzyme::load_embedded_enzymes;
use crate::model::iupac::{degeneracy_factor, gc_percent, reverse_complement, sanitize_dna};
use crate::model::md_note::{
    annotate_first_match, extract_annotations, extract_dna_blocks, insert_rc_below_query,
    is_card_whiteboard_markdown, HighlightColor,
};
use crate::model::motif::load_embedded_motifs;
use crate::model::oligo::OligoTmParams;
use crate::model::plasmid::{PlasmidDoc, Topology};
use crate::model::preferences::Preferences;
use crate::model::primer::{PrimerAnalysis, PrimerPairAnalysis, PrimerStrand, SecondaryStructure};
use crate::model::search_params::{
    ManualSearchParams, SearchCriteria, SearchFor, SearchMode, SearchType, Stringency,
};
use crate::model::sequence::SeqType;
use crate::model::whiteboard::{
    compute_live_metrics, replace_char_range, slice_char_range, transform_dna_fragment,
    CardAnnotation, CardColor, CardKind, SeqTransformOp, WhiteboardCard, WhiteboardDoc,
};
use serde_json::{json, Value};
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::atomic::AtomicBool;
use std::sync::{Arc, Mutex};

// ---------------------------------------------------------------------------
// Argument & Input Helpers
// ---------------------------------------------------------------------------

fn round2(v: f64) -> f64 {
    if v.is_finite() {
        (v * 100.0).round() / 100.0
    } else {
        0.0
    }
}

fn round3(v: f64) -> f64 {
    if v.is_finite() {
        (v * 1000.0).round() / 1000.0
    } else {
        0.0
    }
}

fn arg_str(args: &Value, key: &str) -> Option<String> {
    args.get(key).and_then(|v| match v {
        Value::String(s) => Some(s.clone()),
        Value::Number(n) => Some(n.to_string()),
        Value::Bool(b) => Some(b.to_string()),
        _ => None,
    })
}

fn req_str(args: &Value, key: &str) -> Result<String, CliError> {
    arg_str(args, key)
        .filter(|s| !s.trim().is_empty())
        .ok_or_else(|| {
            CliError::invalid_arg(
                format!("Missing required parameter '{}'", key),
                Some(&format!("Provide --{} <value> or include \"{}\" in --json.", key.replace('_', "-"), key)),
            )
        })
}

fn arg_opt_f64(args: &Value, key: &str) -> Option<f64> {
    args.get(key).and_then(|v| match v {
        Value::Number(n) => n.as_f64(),
        Value::String(s) => s.trim().parse::<f64>().ok(),
        _ => None,
    })
}

fn arg_f64(args: &Value, key: &str, default: f64) -> f64 {
    arg_opt_f64(args, key).unwrap_or(default)
}

fn arg_opt_i64(args: &Value, key: &str) -> Option<i64> {
    args.get(key).and_then(|v| match v {
        Value::Number(n) => n.as_i64().or_else(|| n.as_f64().map(|f| f as i64)),
        Value::String(s) => s.trim().parse::<i64>().ok(),
        _ => None,
    })
}

fn arg_i64(args: &Value, key: &str, default: i64) -> i64 {
    arg_opt_i64(args, key).unwrap_or(default)
}

fn arg_opt_usize(args: &Value, key: &str) -> Option<usize> {
    arg_opt_i64(args, key).and_then(|n| if n >= 0 { Some(n as usize) } else { None })
}

fn arg_usize(args: &Value, key: &str, default: usize) -> usize {
    arg_opt_usize(args, key).unwrap_or(default)
}

fn arg_bool(args: &Value, key: &str, default: bool) -> bool {
    args.get(key)
        .and_then(|v| match v {
            Value::Bool(b) => Some(*b),
            Value::String(s) => match s.trim().to_ascii_lowercase().as_str() {
                "true" | "1" | "yes" => Some(true),
                "false" | "0" | "no" => Some(false),
                _ => None,
            },
            Value::Number(n) => n.as_i64().map(|x| x != 0),
            _ => None,
        })
        .unwrap_or(default)
}

fn strip_fasta_headers(raw: &str) -> String {
    if raw.trim_start().starts_with('>') {
        raw.lines()
            .filter(|l| !l.trim_start().starts_with('>'))
            .collect::<Vec<_>>()
            .join("")
    } else {
        raw.to_string()
    }
}

fn load_dna_input(
    args: &Value,
    seq_key: &str,
    file_key: &str,
) -> Result<(String, Option<String>), CliError> {
    if let Some(raw_seq) = arg_str(args, seq_key) {
        let raw = if raw_seq.trim() == "-" {
            let mut buf = String::new();
            std::io::stdin()
                .read_to_string(&mut buf)
                .map_err(|e| CliError::io(format!("Failed to read sequence from stdin: {}", e)))?;
            buf
        } else {
            raw_seq
        };
        let cleaned = sanitize_dna(&strip_fasta_headers(&raw));
        if cleaned.is_empty() {
            return Err(CliError::invalid_arg(
                format!("Parameter '{}' contains no valid IUPAC DNA bases.", seq_key),
                Some("Provide A/C/G/T/U or IUPAC degenerate DNA characters."),
            ));
        }
        return Ok((cleaned, None));
    }

    if let Some(path_str) = arg_str(args, file_key) {
        let path = Path::new(&path_str);
        if !path.exists() {
            return Err(CliError::not_found(
                format!("Sequence file not found: '{}'", path_str),
                None,
            ));
        }
        let loaded = open_sequence_file(path, 1, SeqType::Dna).map_err(CliError::io)?;
        let (seq, name) = match loaded {
            LoadedFile::Document(doc) => {
                let raw = if !doc.original_seq.is_empty() {
                    doc.original_seq
                } else if let Some(aln) = doc.alignment {
                    aln.majority_consensus().replace('-', "")
                } else {
                    String::new()
                };
                (sanitize_dna(&raw), Some(doc.name))
            }
            LoadedFile::NeedsImportWizard {
                raw_lines,
                suggested_name,
                ..
            } => {
                let joined = raw_lines
                    .into_iter()
                    .filter(|l| !l.trim_start().starts_with('>'))
                    .collect::<Vec<_>>()
                    .join("");
                (sanitize_dna(&joined), Some(suggested_name))
            }
        };
        if seq.is_empty() {
            return Err(CliError::invalid_arg(
                format!("File '{}' yielded no valid DNA bases.", path_str),
                None,
            ));
        }
        return Ok((seq, name));
    }

    Err(CliError::invalid_arg(
        format!(
            "Missing sequence input: provide '{}' or '{}'.",
            seq_key, file_key
        ),
        Some(&format!(
            "Pass --{} <DNA> or --{} <path>.",
            seq_key.replace('_', "-"),
            file_key.replace('_', "-")
        )),
    ))
}

fn build_prefs(args: &Value) -> Preferences {
    let mut prefs = Preferences::default();
    if let Some(v) = arg_opt_f64(args, "na_mm") {
        prefs.monovalent_ion_mm = v.max(0.1);
    }
    if let Some(v) = arg_opt_f64(args, "mg_mm") {
        prefs.free_mg_mm = v.max(0.0);
    }
    if let Some(v) = arg_opt_f64(args, "primer_conc_pm") {
        prefs.nucleic_acid_conc_pm = v.max(1.0);
    }
    if let Some(v) = arg_opt_f64(args, "temp_c") {
        prefs.free_energy_temp_c = v;
    }
    prefs
}

fn parse_transform_op(raw: &str) -> Result<SeqTransformOp, CliError> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "rc" | "reverse_complement" | "reverse-complement" | "revcomp" => {
            Ok(SeqTransformOp::ReverseComplement)
        }
        "comp" | "complement" => Ok(SeqTransformOp::Complement),
        "rev" | "reverse" => Ok(SeqTransformOp::Reverse),
        "clean" | "upper" | "uppercase" | "sanitize" => Ok(SeqTransformOp::UppercaseClean),
        other => Err(CliError::invalid_arg(
            format!("Unsupported transform op '{}'", other),
            Some("Use one of: rc, comp, rev, clean."),
        )),
    }
}

fn parse_strand_opt(raw: Option<String>) -> Result<Option<PrimerStrand>, CliError> {
    let Some(s) = raw else {
        return Ok(None);
    };
    match s.trim().to_ascii_lowercase().as_str() {
        "sense" | "f" | "fwd" | "forward" | "+" => Ok(Some(PrimerStrand::Sense)),
        "antisense" | "anti-sense" | "anti_sense" | "r" | "rev" | "reverse" | "-" => {
            Ok(Some(PrimerStrand::AntiSense))
        }
        other => Err(CliError::invalid_arg(
            format!("Invalid strand '{}'", other),
            Some("Use 'sense' or 'antisense'."),
        )),
    }
}

fn fold_risk_label(min_dg_kcal: f64) -> &'static str {
    if min_dg_kcal <= -6.0 {
        "high"
    } else if min_dg_kcal <= -3.0 {
        "moderate"
    } else {
        "low"
    }
}

fn serialize_structure(s: &SecondaryStructure) -> Value {
    json!({
        "kind": s.kind.label(),
        "dg_kcal": round2(s.dg),
        "is_3prime": s.is_3prime,
        "bonds_3prime": s.bonds_3prime,
        "total_bonds": s.total_bonds,
        "longest_run": s.longest_run,
        "position": s.position,
        "source_name": s.source_name,
        "diagram": s.diagram_lines,
    })
}

fn serialize_primer_analysis(pa: &PrimerAnalysis, prefs: &Preferences) -> Value {
    let live = compute_live_metrics(&pa.sequence, prefs);
    let fold = fold_dna_mfe_zuker(&pa.sequence);
    let (span_start, span_end) = pa.template_span();
    json!({
        "sequence": pa.sequence,
        "strand": pa.strand.label(),
        "pos_0based": pa.pos_0based,
        "seq_no": pa.seq_no,
        "template_span_1based": [span_start + 1, span_end + 1],
        "length": pa.length,
        "rating": round2(pa.rating),
        "tm_breslauer_c": round2(pa.tm),
        "tm_santalucia_c": live.tm_santalucia.map(round2),
        "gc_percent": round2(pa.gc_percent),
        "gc_clamp_5prime": pa.gc_clamp_5prime,
        "degeneracy": pa.degeneracy,
        "stability_5prime_kcal": round2(pa.stability_5prime),
        "stability_3prime_kcal": round2(pa.stability_3prime),
        "zuker_mfe_dg_kcal": round2(fold.min_dg_kcal),
        "zuker_dot_bracket": fold.dot_bracket,
        "worst_hairpin_dg_kcal": round2(pa.worst_hairpin_dg()),
        "worst_dimer_dg_kcal": round2(pa.worst_dimer_dg()),
        "worst_false_priming_dg_kcal": round2(pa.worst_false_priming_dg()),
        "optical": {
            "mw_g_mol": round2(pa.optical.mw),
            "eps_260": round2(pa.optical.eps_260),
            "nmol_per_od": round3(pa.optical.nmol_per_od),
            "ug_per_od": round3(pa.optical.ug_per_od),
        },
        "hairpin_count": pa.hairpins.len(),
        "dimer_count": pa.dimers.len(),
        "false_priming_count": pa.false_primings.len(),
        "top_hairpin": pa.hairpins.first().map(serialize_structure),
        "top_dimer": pa.dimers.first().map(serialize_structure),
        "top_false_priming": pa.false_primings.first().map(serialize_structure),
    })
}

fn serialize_pair_analysis(pair: &PrimerPairAnalysis, prefs: &Preferences) -> Value {
    json!({
        "pair_rating": round2(pair.pair_rating),
        "product_length": pair.product_length,
        "product_tm_c": round2(pair.product_tm),
        "ta_opt_c": round2(pair.ta_opt),
        "tm_diff_c": round2((pair.sense.tm - pair.antisense.tm).abs()),
        "worst_cross_dimer_dg_kcal": round2(pair.worst_cross_dimer_dg()),
        "cross_dimer_count": pair.cross_dimers.len(),
        "top_cross_dimer": pair.cross_dimers.first().map(serialize_structure),
        "sense": serialize_primer_analysis(&pair.sense, prefs),
        "antisense": serialize_primer_analysis(&pair.antisense, prefs),
    })
}

fn resolve_card_id(doc: &WhiteboardDoc, query: &str) -> Option<String> {
    let q = query.trim();
    if let Some(c) = doc.card_by_id(q) {
        return Some(c.id.clone());
    }
    doc.cards
        .iter()
        .find(|c| c.id.eq_ignore_ascii_case(q) || c.title.trim().eq_ignore_ascii_case(q))
        .map(|c| c.id.clone())
}

fn serialize_card(card: &WhiteboardCard, prefs: &Preferences) -> Value {
    let live = if !card.sequence.trim().is_empty() {
        let m = compute_live_metrics(&card.sequence, prefs);
        Some(json!({
            "clean_seq": m.clean_seq,
            "length": m.length,
            "gc_percent": round2(m.gc_percent),
            "tm_breslauer_c": round2(m.tm_breslauer),
            "tm_santalucia_c": m.tm_santalucia.map(round2),
            "suggested_ta_c": m.suggested_ta_c().map(round2),
            "gc_clamp_5prime": m.gc_clamp_5p,
            "degeneracy": m.degeneracy,
        }))
    } else {
        None
    };

    json!({
        "id": card.id,
        "kind": card.kind.as_str(),
        "title": card.title,
        "x": round2(card.x as f64),
        "y": round2(card.y as f64),
        "width": round2(card.width as f64),
        "height": round2(card.height as f64),
        "color": card.color_tag.as_str(),
        "strand": card.strand.map(|s| s.label()),
        "sequence": card.sequence,
        "annotation": {
            "purpose": card.annotation.purpose,
            "annealing_temp": card.annotation.annealing_temp,
            "mutation_note": card.annotation.mutation_note,
        },
        "body": card.body,
        "live_metrics": live,
    })
}

fn load_db_store(args: &Value) -> Result<(PrimerDatabaseStore, PathBuf), CliError> {
    if let Some(custom) = arg_str(args, "db_file") {
        let path = PathBuf::from(&custom);
        if path.exists() {
            let text = std::fs::read_to_string(&path).map_err(|e| {
                CliError::io(format!("Failed to read primer database '{}': {}", custom, e))
            })?;
            let mut store: PrimerDatabaseStore = serde_json::from_str(&text).map_err(|e| {
                CliError::invalid_arg(
                    format!("Corrupt primer database JSON '{}': {}", custom, e),
                    None,
                )
            })?;
            if store.sets.is_empty() {
                store = PrimerDatabaseStore::default();
            }
            return Ok((store, path));
        }
        return Ok((PrimerDatabaseStore::default(), path));
    }
    Ok((PrimerDatabaseStore::load(), PrimerDatabaseStore::store_path()))
}

fn save_db_store(store: &PrimerDatabaseStore, path: &Path) -> Result<(), CliError> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| {
                CliError::io(format!(
                    "Failed to create directory for primer database '{}': {}",
                    path.display(),
                    e
                ))
            })?;
        }
    }
    let text = serde_json::to_string_pretty(store)
        .map_err(|e| CliError::runtime(format!("Failed to serialize primer database: {}", e)))?;
    std::fs::write(path, text).map_err(|e| {
        CliError::io(format!(
            "Failed to write primer database '{}': {}",
            path.display(),
            e
        ))
    })
}

// ---------------------------------------------------------------------------
// 1. Schema Discovery
// ---------------------------------------------------------------------------

pub fn handle_schema(args: &Value) -> Result<Value, CliError> {
    let fmt = arg_str(args, "schema_format")
        .or_else(|| arg_str(args, "target"))
        .unwrap_or_else(|| "primerman".to_string())
        .to_ascii_lowercase();

    match fmt.as_str() {
        "openai" => Ok(json!({
            "format": "openai",
            "tool_count": tool_catalog().len(),
            "tools": openai_tools_schema(),
        })),
        "mcp" => {
            let tools = mcp_tools_list();
            Ok(json!({
                "format": "mcp",
                "protocol_version": "2024-11-05",
                "tool_count": tools.len(),
                "tools": tools,
            }))
        }
        "primerman" | "json" | "default" => {
            let tools = tool_catalog();
            Ok(json!({
                "format": "primerman",
                "tool_count": tools.len(),
                "tools": tools,
            }))
        }
        other => Err(CliError::invalid_arg(
            format!("Unknown schema target '{}'", other),
            Some("Use --format json | openai | mcp."),
        )),
    }
}

// ---------------------------------------------------------------------------
// 2. Sequence Operations (`seq_*`)
// ---------------------------------------------------------------------------

pub fn handle_seq_transform(args: &Value) -> Result<Value, CliError> {
    let (input_clean, source_name) = load_dna_input(args, "seq", "seq_file")?;
    let op_str = arg_str(args, "op").unwrap_or_else(|| "rc".to_string());
    let op = parse_transform_op(&op_str)?;
    let output = transform_dna_fragment(&input_clean, op);
    let gc = gc_percent(&output);
    Ok(json!({
        "op": op_str.to_ascii_lowercase(),
        "source_name": source_name,
        "input_length": input_clean.len(),
        "output": output,
        "length": output.len(),
        "gc_percent": round2(gc),
    }))
}

pub fn handle_seq_info(args: &Value) -> Result<Value, CliError> {
    let (seq, source_name) = load_dna_input(args, "seq", "seq_file")?;
    let mut a = 0usize;
    let mut c = 0usize;
    let mut g = 0usize;
    let mut t = 0usize;
    let mut deg = 0usize;
    for b in seq.bytes() {
        match b {
            b'A' => a += 1,
            b'C' => c += 1,
            b'G' => g += 1,
            b'T' | b'U' => t += 1,
            _ => deg += 1,
        }
    }
    let opt = calc_optical_activity(&seq);
    Ok(json!({
        "source_name": source_name,
        "length": seq.len(),
        "counts": { "A": a, "C": c, "G": g, "T": t, "degenerate": deg },
        "gc_percent": round2(gc_percent(&seq)),
        "gc_clamp_5prime": gc_clamp_5prime(&seq),
        "degeneracy_factor": degeneracy_factor(&seq),
        "max_homopolymer_run": max_homopolymer_run(&seq),
        "has_3_dinuc_repeats": has_3_dinuc_repeats(&seq),
        "optical": {
            "mw_g_mol": round2(opt.mw),
            "mw_kda": round3(opt.mw / 1000.0),
            "eps_260": round2(opt.eps_260),
            "nmol_per_od": round3(opt.nmol_per_od),
            "ug_per_od": round3(opt.ug_per_od),
        }
    }))
}

pub fn handle_seq_translate(args: &Value) -> Result<Value, CliError> {
    let (seq, source_name) = load_dna_input(args, "seq", "seq_file")?;
    let frame_raw = arg_i64(args, "frame", 1);
    if !matches!(frame_raw, 1 | 2 | 3 | -1 | -2 | -3) {
        return Err(CliError::invalid_arg(
            format!("Invalid reading frame '{}'", frame_raw),
            Some("Valid reading frames are: 1, 2, 3, -1, -2, -3."),
        ));
    }
    let tables = load_embedded_codon_tables();
    let table_idx = arg_usize(args, "table", 0);
    let Some(table) = tables.get(table_idx) else {
        return Err(CliError::invalid_arg(
            format!(
                "Codon table index {} out of range (0..{})",
                table_idx,
                tables.len().saturating_sub(1)
            ),
            None,
        ));
    };
    let protein = translate_dna(&seq, table, frame_raw as i8);
    let stop_count = protein.chars().filter(|&ch| ch == '*').count();
    Ok(json!({
        "source_name": source_name,
        "dna_length": seq.len(),
        "frame": frame_raw,
        "codon_table_index": table_idx,
        "codon_table_name": table.name,
        "protein": protein,
        "aa_length": protein.len(),
        "stop_codon_count": stop_count,
    }))
}

pub fn handle_seq_extract(args: &Value) -> Result<Value, CliError> {
    let (seq, source_name) = load_dna_input(args, "seq", "seq_file")?;
    let start_1 = arg_opt_usize(args, "start").ok_or_else(|| {
        CliError::invalid_arg("Missing required 1-based parameter 'start'", None)
    })?;
    let end_1 = arg_opt_usize(args, "end").ok_or_else(|| {
        CliError::invalid_arg("Missing required 1-based parameter 'end'", None)
    })?;
    if start_1 == 0 || end_1 == 0 || start_1 > end_1 || end_1 > seq.len() {
        return Err(CliError::invalid_arg(
            format!(
                "Invalid 1-based interval [{}, {}] for sequence of length {}",
                start_1,
                end_1,
                seq.len()
            ),
            Some("Require 1 <= start <= end <= sequence_length."),
        ));
    }
    let rc_flag = arg_bool(args, "rc", false);
    let sub = &seq[start_1 - 1..end_1];
    let output = if rc_flag {
        reverse_complement(sub)
    } else {
        sub.to_string()
    };
    Ok(json!({
        "source_name": source_name,
        "start_1based": start_1,
        "end_1based": end_1,
        "reverse_complement": rc_flag,
        "length": output.len(),
        "gc_percent": round2(gc_percent(&output)),
        "sequence": output,
    }))
}

// ---------------------------------------------------------------------------
// 3. Primer & Oligo Engines (`primer_*`)
// ---------------------------------------------------------------------------

pub fn handle_primer_tm(args: &Value) -> Result<Value, CliError> {
    let (seq, source_name) = load_dna_input(args, "seq", "seq_file")?;
    let prefs = build_prefs(args);
    let live = compute_live_metrics(&seq, &prefs);
    let oligo_params = OligoTmParams {
        dna_conc_nm: arg_f64(args, "dna_conc_nm", 50.0).max(0.1),
        salt_mm: prefs.monovalent_ion_mm,
        ..Default::default()
    };
    let oligo = calc_oligo_tm(&seq, &oligo_params);
    let opt = calc_optical_activity(&seq);
    Ok(json!({
        "source_name": source_name,
        "seq": live.clean_seq,
        "length": live.length,
        "gc_percent": round2(live.gc_percent),
        "tm_breslauer_c": round2(live.tm_breslauer),
        "tm_santalucia_c": live.tm_santalucia.map(round2),
        "oligo_thermo_tm_c": round2(oligo.thermo_tm),
        "oligo_hyb_tm_c": round2(oligo.hyb_tm),
        "oligo_wallace_tm_c": round2(oligo.gc_at_tm),
        "suggested_ta_c": live.suggested_ta_c().map(round2),
        "gc_clamp_5prime": live.gc_clamp_5p,
        "degeneracy": live.degeneracy,
        "conditions": {
            "na_mm": prefs.monovalent_ion_mm,
            "mg_mm": prefs.free_mg_mm,
            "total_na_eq_mm": round2(prefs.total_na_eq_mm()),
            "primer_conc_pm": prefs.nucleic_acid_conc_pm,
            "dna_conc_nm": oligo_params.dna_conc_nm,
            "temp_c": prefs.free_energy_temp_c,
        },
        "optical": {
            "mw_g_mol": round2(opt.mw),
            "mw_kda": round3(oligo.mw_kda),
            "eps_260": round2(opt.eps_260),
            "nmol_per_od": round3(opt.nmol_per_od),
            "ug_per_od": round3(opt.ug_per_od),
        }
    }))
}

pub fn handle_primer_fold(args: &Value) -> Result<Value, CliError> {
    let (seq, source_name) = load_dna_input(args, "seq", "seq_file")?;
    let truncated = seq.len() > 200;
    let fold = fold_dna_mfe_zuker(&seq);
    let risk = fold_risk_label(fold.min_dg_kcal);

    let mut svg_saved: Option<String> = None;
    if let Some(svg_path) = arg_str(args, "svg_out") {
        let layout = compute_planar_fold_layout(&fold.seq, &fold.pairs);
        let svg = export_fold_svg(&fold, &layout);
        std::fs::write(&svg_path, svg).map_err(|e| {
            CliError::io(format!("Failed to write SVG '{}': {}", svg_path, e))
        })?;
        svg_saved = Some(svg_path);
    }

    Ok(json!({
        "source_name": source_name,
        "seq": fold.seq,
        "length": fold.seq.len(),
        "truncated_to_200nt": truncated,
        "min_dg_kcal": round2(fold.min_dg_kcal),
        "dot_bracket": fold.dot_bracket,
        "pair_count": fold.pairs.len(),
        "pairs_0based": fold.pairs,
        "risk": risk,
        "svg_out": svg_saved,
    }))
}

pub fn handle_primer_dimer(args: &Value) -> Result<Value, CliError> {
    let raw1 = req_str(args, "seq1")?;
    let seq1 = sanitize_dna(&raw1);
    if seq1.len() < 3 {
        return Err(CliError::invalid_arg(
            "seq1 must contain at least 3 valid DNA bases.",
            None,
        ));
    }
    let (seq2, is_self) = match arg_str(args, "seq2").filter(|s| !s.trim().is_empty()) {
        Some(raw2) => {
            let s2 = sanitize_dna(&raw2);
            if s2.len() < 3 {
                return Err(CliError::invalid_arg(
                    "seq2 must contain at least 3 valid DNA bases.",
                    None,
                ));
            }
            (s2, false)
        }
        None => (seq1.clone(), true),
    };
    let temp_c = arg_f64(args, "temp_c", 25.0);

    let comp = two_primer_complementarity(&seq1, &seq2, temp_c);
    let dimers = find_dimers(&seq1, &seq2, is_self, temp_c);
    let worst = dimers.first();
    let has_3p_block = dimers.iter().any(|d| d.is_3prime);

    Ok(json!({
        "mode": if is_self { "self_dimer" } else { "cross_dimer" },
        "seq1": seq1,
        "seq2": seq2,
        "temp_c": temp_c,
        "max_continuous_bp": comp.max_cont_len,
        "continuous_dg_kcal": round2(comp.cont_dg),
        "continuous_diagram": comp.cont_diagram,
        "max_discontinuous_bp": comp.max_discont_len,
        "discontinuous_diagram": comp.discont_diagram,
        "has_3prime_blocking_dimer": has_3p_block,
        "worst_dimer_dg_kcal": round2(worst.map(|d| d.dg).unwrap_or(0.0)),
        "dimer_hit_count": dimers.len(),
        "top_dimers": dimers.iter().take(5).map(serialize_structure).collect::<Vec<_>>(),
    }))
}

fn locate_primer_pos(
    primer_seq: &str,
    strand: PrimerStrand,
    template: &str,
    temp_c: f64,
) -> usize {
    if template.is_empty() || primer_seq.is_empty() {
        return 0;
    }
    match strand {
        PrimerStrand::Sense => {
            if let Some(pos) = template.find(primer_seq) {
                return pos;
            }
        }
        PrimerStrand::AntiSense => {
            let rc = reverse_complement(primer_seq);
            if let Some(pos) = template.find(&rc) {
                return pos + rc.len().saturating_sub(1);
            }
        }
    }
    find_next_binding_site(primer_seq, 0, strand, template, temp_c).unwrap_or(0)
}

pub fn handle_primer_analyze(args: &Value) -> Result<Value, CliError> {
    let raw_sense = req_str(args, "sense")?;
    let sense_seq = sanitize_dna(&raw_sense);
    if sense_seq.len() < 4 {
        return Err(CliError::invalid_arg(
            "Parameter 'sense' must contain at least 4 valid DNA bases.",
            None,
        ));
    }
    let antisense_seq = arg_str(args, "antisense")
        .map(|s| sanitize_dna(&s))
        .filter(|s| !s.is_empty());

    let (template, template_name) = if args.get("template").is_some()
        || args.get("template_file").is_some()
    {
        let (t, name) = load_dna_input(args, "template", "template_file")?;
        (t, name)
    } else {
        (String::new(), None)
    };

    let prefs = build_prefs(args);
    let sense_pos = locate_primer_pos(&sense_seq, PrimerStrand::Sense, &template, prefs.free_energy_temp_c);
    let sense_analysis = analyze_primer(
        &sense_seq,
        PrimerStrand::Sense,
        sense_pos,
        &template,
        1,
        &[],
        &prefs,
    );

    if let Some(anti_seq) = antisense_seq {
        if anti_seq.len() < 4 {
            return Err(CliError::invalid_arg(
                "Parameter 'antisense' must contain at least 4 valid DNA bases.",
                None,
            ));
        }
        let anti_pos = locate_primer_pos(
            &anti_seq,
            PrimerStrand::AntiSense,
            &template,
            prefs.free_energy_temp_c,
        );
        let anti_analysis = analyze_primer(
            &anti_seq,
            PrimerStrand::AntiSense,
            anti_pos,
            &template,
            1,
            &[],
            &prefs,
        );
        let pair = analyze_primer_pair(sense_analysis, anti_analysis, &template, &prefs);
        let include_md = arg_bool(args, "include_md", false);
        let md_out_arg = arg_str(args, "md_out");
        let mut interactive_md: Option<String> = None;
        let mut md_out_written: Option<String> = None;
        if include_md || md_out_arg.is_some() {
            let title = template_name
                .clone()
                .unwrap_or_else(|| "PCR_Analyze".to_string());
            let spec = crate::model::primer_map::build_pcr_primer_map(
                &title,
                &template,
                1,
                &pair,
                &[],
            );
            let md = spec.to_markdown();
            if let Some(md_path) = md_out_arg {
                std::fs::write(&md_path, &md)
                    .map_err(|e| CliError::io(format!("Failed writing md_out {}: {}", md_path, e)))?;
                md_out_written = Some(md_path);
            }
            if include_md {
                interactive_md = Some(md);
            }
        }
        Ok(json!({
            "mode": "pair",
            "template_name": template_name,
            "template_length": template.len(),
            "pair": serialize_pair_analysis(&pair, &prefs),
            "md_out": md_out_written,
            "interactive_md": interactive_md,
        }))
    } else {
        Ok(json!({
            "mode": "single",
            "template_name": template_name,
            "template_length": template.len(),
            "primer": serialize_primer_analysis(&sense_analysis, &prefs),
        }))
    }
}

pub fn handle_primer_search(args: &Value) -> Result<Value, CliError> {
    let (template, template_name) = load_dna_input(args, "template", "template_file")?;
    let prefs = build_prefs(args);
    let t_len = template.len();

    let len_min = arg_usize(args, "len_min", 18).clamp(10, 70);
    let len_max = arg_usize(args, "len_max", 24).clamp(len_min, 70);
    let product_min = arg_usize(args, "product_min", 100.min(t_len.saturating_sub(1)).max(len_min * 2));
    let product_max = arg_usize(args, "product_max", 1000.min(t_len)).max(product_min);
    let top = arg_usize(args, "top", 10).clamp(1, 200);

    let mode_str = arg_str(args, "mode")
        .unwrap_or_else(|| "auto".to_string())
        .to_ascii_lowercase();
    let search_mode = match mode_str.as_str() {
        "auto" | "automatic" => SearchMode::Automatic,
        "manual" => SearchMode::Manual,
        other => {
            return Err(CliError::invalid_arg(
                format!("Invalid search mode '{}'", other),
                Some("Use 'auto' or 'manual'."),
            ))
        }
    };

    let strg_str = arg_str(args, "stringency")
        .unwrap_or_else(|| "high".to_string())
        .to_ascii_lowercase();
    let stringency = match strg_str.as_str() {
        "very-high" | "very_high" | "veryhigh" => Stringency::VeryHigh,
        "high" => Stringency::High,
        "medium" | "med" => Stringency::Medium,
        "low" => Stringency::Low,
        other => {
            return Err(CliError::invalid_arg(
                format!("Invalid stringency '{}'", other),
                Some("Use very-high, high, medium, or low."),
            ))
        }
    };

    let stype_str = arg_str(args, "search_type")
        .unwrap_or_else(|| "pairs".to_string())
        .to_ascii_lowercase();
    let search_type = match stype_str.as_str() {
        "pairs" | "pair" | "primer_pairs" => SearchType::PrimerPairs,
        "sense" | "forward" | "fwd" => SearchType::SenseOnly,
        "antisense" | "anti-sense" | "reverse" | "rev" => SearchType::AntiSenseOnly,
        "both" | "both_single" => SearchType::BothSingle,
        other => {
            return Err(CliError::invalid_arg(
                format!("Invalid search_type '{}'", other),
                Some("Use pairs, sense, antisense, or both."),
            ))
        }
    };

    let avg_len = (len_min + len_max) / 2;
    let t_ave = compute_t_ave(&template, 0, t_len.saturating_sub(1), avg_len, &prefs);
    let manual_params = ManualSearchParams::preset(SearchFor::PcrPrimers, stringency, t_ave);

    let criteria = SearchCriteria {
        search_for: SearchFor::PcrPrimers,
        search_type,
        search_mode,
        sense_from_seq_no: 1,
        sense_to_seq_no: t_len as i32,
        antisense_from_seq_no: 1,
        antisense_to_seq_no: t_len as i32,
        product_min,
        product_max,
        primer_len_min: len_min,
        primer_len_max: len_max,
        manual_params,
        extra_false_priming_doc_ids: Vec::new(),
    };

    let cancel = AtomicBool::new(false);
    let progress = Arc::new(Mutex::new(SearchProgress::default()));
    let results = run_primer_search(
        &template,
        1,
        &criteria,
        &prefs,
        None,
        None,
        &[],
        &cancel,
        &progress,
    );

    let mut exported_wb: Option<String> = None;
    if let Some(wb_path) = arg_str(args, "export_whiteboard") {
        let title = template_name
            .clone()
            .unwrap_or_else(|| "AI_Primer_Design".to_string());
        let mut doc = WhiteboardDoc::empty(format!("{} - Primer Design", title));
        doc.description = format!(
            "Generated by primerman-cli primer search ({} bp template).",
            t_len
        );
        let mut seq_card = WhiteboardCard::new(
            "c1".to_string(),
            CardKind::Sequence,
            title.clone(),
            440.0,
            60.0,
        );
        seq_card.sequence = template.clone();
        seq_card.body = format!("Template sequence ({} bp).", t_len);
        doc.cards.push(seq_card);

        if let Some(best) = results.pairs.first() {
            let mut f_card = WhiteboardCard::new(
                "c2".to_string(),
                CardKind::Primer,
                format!("{}_F1", title),
                50.0,
                60.0,
            );
            f_card.strand = Some(PrimerStrand::Sense);
            f_card.sequence = best.sense.sequence.clone();
            f_card.annotation = CardAnnotation {
                purpose: format!("PCR-F (Rating {:.1})", best.sense.rating),
                annealing_temp: format!("{:.1} °C", best.ta_opt),
                mutation_note: String::new(),
            };
            doc.cards.push(f_card);

            let mut r_card = WhiteboardCard::new(
                "c3".to_string(),
                CardKind::Primer,
                format!("{}_R1", title),
                50.0,
                320.0,
            );
            r_card.strand = Some(PrimerStrand::AntiSense);
            r_card.color_tag = CardColor::Purple;
            r_card.sequence = best.antisense.sequence.clone();
            r_card.annotation = CardAnnotation {
                purpose: format!("PCR-R (Rating {:.1})", best.antisense.rating),
                annealing_temp: format!("{:.1} °C", best.ta_opt),
                mutation_note: String::new(),
            };
            doc.cards.push(r_card);

            let mut note = WhiteboardCard::new(
                "c4".to_string(),
                CardKind::Note,
                "PCR Summary".to_string(),
                440.0,
                330.0,
            );
            note.body = format!(
                "- Product: {} bp (Tm {:.1} °C)\n- Optimal Ta: {:.1} °C\n- Pair Rating: {:.1}",
                best.product_length, best.product_tm, best.ta_opt, best.pair_rating
            );
            doc.cards.push(note);

            doc.add_edge("c2".to_string(), "c1".to_string(), "5' Sense".to_string());
            doc.add_edge(
                "c3".to_string(),
                "c1".to_string(),
                "3' Anti-sense".to_string(),
            );
            doc.add_edge(
                "c2".to_string(),
                "c3".to_string(),
                format!("PCR pair ({} bp)", best.product_length),
            );
        }

        doc.save_to_file(Path::new(&wb_path))
            .map_err(CliError::io)?;
        exported_wb = Some(wb_path);
    }

    let include_md = arg_bool(args, "include_md", false);
    let md_out_arg = arg_str(args, "md_out");
    let mut md_out_written: Option<String> = None;
    let mut interactive_md: Option<String> = None;
    if include_md || md_out_arg.is_some() {
        if let Some(best) = results.pairs.first() {
            let title = template_name
                .clone()
                .unwrap_or_else(|| "PCR_Design".to_string());
            let spec = crate::model::primer_map::build_pcr_primer_map(
                &title,
                &template,
                1,
                best,
                &[],
            );
            let md = spec.to_markdown();
            if let Some(md_path) = md_out_arg {
                std::fs::write(&md_path, &md)
                    .map_err(|e| CliError::io(format!("Failed writing md_out {}: {}", md_path, e)))?;
                md_out_written = Some(md_path);
            }
            if include_md {
                interactive_md = Some(md);
            }
        }
    }

    let pairs_json: Vec<Value> = results
        .pairs
        .iter()
        .take(top)
        .map(|p| serialize_pair_analysis(p, &prefs))
        .collect();
    let sense_json: Vec<Value> = results
        .sense_primers
        .iter()
        .take(top)
        .map(|p| serialize_primer_analysis(p, &prefs))
        .collect();
    let anti_json: Vec<Value> = results
        .antisense_primers
        .iter()
        .take(top)
        .map(|p| serialize_primer_analysis(p, &prefs))
        .collect();

    Ok(json!({
        "template_name": template_name,
        "template_length": t_len,
        "search_type": search_type.label(),
        "used_stringency": results.used_stringency.map(|s| s.label()),
        "total_pairs_found": results.pairs.len(),
        "total_sense_found": results.sense_primers.len(),
        "total_antisense_found": results.antisense_primers.len(),
        "pairs": pairs_json,
        "sense_primers": sense_json,
        "antisense_primers": anti_json,
        "exported_whiteboard": exported_wb,
        "md_out": md_out_written,
        "interactive_md": interactive_md,
    }))
}

// ---------------------------------------------------------------------------
// 4. Restriction Enzyme & Biological Motif Scanning (`scan_*`)
// ---------------------------------------------------------------------------

pub fn handle_scan_enzymes(args: &Value) -> Result<Value, CliError> {
    let (seq, source_name) = load_dna_input(args, "seq", "seq_file")?;
    let mut enzymes = load_embedded_enzymes();

    let name_filter: Option<Vec<String>> = arg_str(args, "names").map(|raw| {
        raw.split(',')
            .map(|s| s.trim().to_ascii_lowercase())
            .filter(|s| !s.is_empty())
            .collect()
    });

    for enz in &mut enzymes {
        enz.selected = match &name_filter {
            Some(list) => list.iter().any(|n| n == &enz.name.to_ascii_lowercase()),
            None => true,
        };
    }

    let max_cuts = arg_usize(args, "max_cuts", 0);
    let include_non_cutters = arg_bool(args, "include_non_cutters", false);
    let res = analyze_restriction_sites(&seq, 1, &enzymes);

    let hits: Vec<Value> = res
        .hits
        .iter()
        .filter(|h| max_cuts == 0 || h.sites.len() <= max_cuts)
        .map(|h| {
            let sites: Vec<Value> = h
                .sites
                .iter()
                .map(|s| {
                    json!({
                        "pos_1based": s.pos_0based + 1,
                        "seq_no": s.seq_no,
                        "cut_pos_seq_no": s.cut_pos_seq_no,
                        "strand": if s.strand_sense { "+" } else { "-" },
                        "matched_seq": s.matched_seq,
                    })
                })
                .collect();
            json!({
                "name": h.enzyme.name,
                "recognition_seq": h.enzyme.recognition_seq,
                "site_raw": h.enzyme.site_raw,
                "overhang": h.enzyme.overhang_type.label(),
                "overhang_seq": h.enzyme.overhang_seq,
                "cut_count": h.sites.len(),
                "truncated_at_50": h.truncated_at_50,
                "sites": sites,
            })
        })
        .collect();

    let non_cutters: Option<Vec<String>> = if include_non_cutters {
        Some(res.non_cutters.iter().map(|e| e.name.clone()).collect())
    } else {
        None
    };

    Ok(json!({
        "source_name": source_name,
        "sequence_length": seq.len(),
        "enzymes_scanned": enzymes.iter().filter(|e| e.selected).count(),
        "cutter_count": hits.len(),
        "non_cutter_count": res.non_cutters.len(),
        "hits": hits,
        "non_cutters": non_cutters,
    }))
}

pub fn handle_scan_motifs(args: &Value) -> Result<Value, CliError> {
    let (seq, source_name) = load_dna_input(args, "seq", "seq_file")?;
    let mut motifs = load_embedded_motifs();
    let name_filter: Option<Vec<String>> = arg_str(args, "names").map(|raw| {
        raw.split(',')
            .map(|s| s.trim().to_ascii_lowercase())
            .filter(|s| !s.is_empty())
            .collect()
    });
    for m in &mut motifs {
        m.selected = match &name_filter {
            Some(list) => list.iter().any(|n| m.name.to_ascii_lowercase().contains(n)),
            None => true,
        };
    }

    let res = analyze_motifs(&seq, 1, &motifs);
    let hits: Vec<Value> = res
        .hits
        .iter()
        .map(|h| {
            let sites: Vec<Value> = h
                .sites
                .iter()
                .map(|s| {
                    json!({
                        "pos_1based": s.pos_0based + 1,
                        "seq_no": s.seq_no,
                        "strand": if s.strand_sense { "+" } else { "-" },
                        "matched_seq": s.matched_seq,
                    })
                })
                .collect();
            json!({
                "name": h.motif.name,
                "pattern": h.motif.pattern,
                "description": h.motif.description,
                "hit_count": h.sites.len(),
                "truncated_at_50": h.truncated_at_50,
                "sites": sites,
            })
        })
        .collect();

    Ok(json!({
        "source_name": source_name,
        "sequence_length": seq.len(),
        "motifs_scanned": motifs.iter().filter(|m| m.selected).count(),
        "matched_motif_count": hits.len(),
        "hits": hits,
    }))
}

// ---------------------------------------------------------------------------
// 5. Bidirectional Markdown Whiteboard Operations (`whiteboard_*`)
// ---------------------------------------------------------------------------

pub fn handle_whiteboard_inspect(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let path = Path::new(&file);
    if !path.exists() {
        return Err(CliError::not_found(
            format!("Whiteboard Markdown file not found: '{}'", file),
            None,
        ));
    }
    let doc = WhiteboardDoc::load_from_file(path).map_err(CliError::io)?;
    let prefs = build_prefs(args);

    let cards: Vec<Value> = doc.cards.iter().map(|c| serialize_card(c, &prefs)).collect();
    let edges: Vec<Value> = doc
        .edges
        .iter()
        .map(|e| {
            json!({
                "from": e.from_id,
                "to": e.to_id,
                "label": e.label,
            })
        })
        .collect();

    Ok(json!({
        "file": file,
        "title": doc.title,
        "description": doc.description,
        "pan": [round2(doc.pan[0] as f64), round2(doc.pan[1] as f64)],
        "zoom": round2(doc.zoom as f64),
        "card_count": doc.cards.len(),
        "edge_count": doc.edges.len(),
        "cards": cards,
        "edges": edges,
    }))
}

pub fn handle_whiteboard_create(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let demo = arg_bool(args, "demo", false);
    let mut doc = if demo {
        WhiteboardDoc::demo_board()
    } else {
        let title = arg_str(args, "title").unwrap_or_else(|| "primerMAN Whiteboard".to_string());
        let mut d = WhiteboardDoc::empty(title);
        if let Some(desc) = arg_str(args, "description") {
            d.description = desc;
        }
        d
    };
    if let Some(title) = arg_str(args, "title") {
        if !title.trim().is_empty() {
            doc.title = title;
        }
    }
    if let Some(desc) = arg_str(args, "description") {
        doc.description = desc;
    }

    let path = Path::new(&file);
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| {
                CliError::io(format!("Failed to create parent directory: {}", e))
            })?;
        }
    }
    doc.save_to_file(path).map_err(CliError::io)?;

    Ok(json!({
        "file": file,
        "title": doc.title,
        "demo": demo,
        "card_count": doc.cards.len(),
        "edge_count": doc.edges.len(),
    }))
}

pub fn handle_whiteboard_add_card(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let title = req_str(args, "title")?;
    let path = Path::new(&file);
    if !path.exists() {
        return Err(CliError::not_found(
            format!("Whiteboard file not found: '{}'", file),
            Some("Create it first with `whiteboard create --file <path>`."),
        ));
    }
    let mut doc = WhiteboardDoc::load_from_file(path).map_err(CliError::io)?;
    let prefs = build_prefs(args);

    let kind_raw = arg_str(args, "kind").unwrap_or_else(|| "primer".to_string());
    let kind = CardKind::from_str_loose(&kind_raw).ok_or_else(|| {
        CliError::invalid_arg(
            format!("Unknown card kind '{}'", kind_raw),
            Some("Use sequence, primer, or note."),
        )
    })?;

    let id = doc.alloc_card_id();
    let idx = doc.cards.len();
    let default_x = 60.0 + ((idx % 3) as f32) * 390.0;
    let default_y = 60.0 + ((idx / 3) as f32) * 280.0;
    let x = arg_opt_f64(args, "x").map(|v| v as f32).unwrap_or(default_x);
    let y = arg_opt_f64(args, "y").map(|v| v as f32).unwrap_or(default_y);

    let mut card = WhiteboardCard::new(id, kind, title, x, y);
    if let Some(color_s) = arg_str(args, "color") {
        card.color_tag = CardColor::from_str_loose(&color_s);
    }
    if let Some(strand) = parse_strand_opt(arg_str(args, "strand"))? {
        card.strand = Some(strand);
    }
    if let Some(seq) = arg_str(args, "seq") {
        card.sequence = sanitize_dna(&seq);
    }
    if let Some(purpose) = arg_str(args, "purpose") {
        card.annotation.purpose = purpose;
    }
    if let Some(ta) = arg_str(args, "ta") {
        card.annotation.annealing_temp = ta;
    }
    if arg_bool(args, "auto_ta", false)
        && card.annotation.annealing_temp.trim().is_empty()
        && !card.sequence.is_empty()
    {
        if let Some(ta_c) = compute_live_metrics(&card.sequence, &prefs).suggested_ta_c() {
            card.annotation.annealing_temp = format!("{:.1} °C", ta_c);
        }
    }
    if let Some(mutation) = arg_str(args, "mutation") {
        card.annotation.mutation_note = mutation;
    }
    if let Some(body) = arg_str(args, "body") {
        card.body = body;
    }

    let card_json = serialize_card(&card, &prefs);
    doc.cards.push(card);
    doc.save_to_file(path).map_err(CliError::io)?;

    Ok(json!({
        "file": file,
        "card_count": doc.cards.len(),
        "card": card_json,
    }))
}

pub fn handle_whiteboard_update_card(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let target = req_str(args, "id")?;
    let path = Path::new(&file);
    if !path.exists() {
        return Err(CliError::not_found(
            format!("Whiteboard file not found: '{}'", file),
            None,
        ));
    }
    let mut doc = WhiteboardDoc::load_from_file(path).map_err(CliError::io)?;
    let prefs = build_prefs(args);
    let Some(card_id) = resolve_card_id(&doc, &target) else {
        return Err(CliError::not_found(
            format!("Card '{}' not found in '{}'", target, file),
            None,
        ));
    };

    let strand_opt = parse_strand_opt(arg_str(args, "strand"))?;
    let auto_ta = arg_bool(args, "auto_ta", false);

    let card_json = {
        let card = doc.card_by_id_mut(&card_id).unwrap();
        if let Some(t) = arg_str(args, "title") {
            card.title = t;
        }
        if let Some(s) = arg_str(args, "seq") {
            card.sequence = sanitize_dna(&s);
        }
        if let Some(st) = strand_opt {
            card.strand = Some(st);
        }
        if let Some(p) = arg_str(args, "purpose") {
            card.annotation.purpose = p;
        }
        if let Some(ta) = arg_str(args, "ta") {
            card.annotation.annealing_temp = ta;
        }
        if auto_ta && !card.sequence.is_empty() {
            if let Some(ta_c) = compute_live_metrics(&card.sequence, &prefs).suggested_ta_c() {
                card.annotation.annealing_temp = format!("{:.1} °C", ta_c);
            }
        }
        if let Some(m) = arg_str(args, "mutation") {
            card.annotation.mutation_note = m;
        }
        if let Some(b) = arg_str(args, "body") {
            card.body = b;
        }
        if let Some(c) = arg_str(args, "color") {
            card.color_tag = CardColor::from_str_loose(&c);
        }
        if let Some(x) = arg_opt_f64(args, "x") {
            card.x = x as f32;
        }
        if let Some(y) = arg_opt_f64(args, "y") {
            card.y = y as f32;
        }
        serialize_card(card, &prefs)
    };

    doc.save_to_file(path).map_err(CliError::io)?;
    Ok(json!({
        "file": file,
        "card": card_json,
    }))
}

pub fn handle_whiteboard_transform_card(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let target = req_str(args, "id")?;
    let op_str = arg_str(args, "op").unwrap_or_else(|| "rc".to_string());
    let op = parse_transform_op(&op_str)?;

    let path = Path::new(&file);
    if !path.exists() {
        return Err(CliError::not_found(
            format!("Whiteboard file not found: '{}'", file),
            None,
        ));
    }
    let mut doc = WhiteboardDoc::load_from_file(path).map_err(CliError::io)?;
    let prefs = build_prefs(args);
    let Some(card_id) = resolve_card_id(&doc, &target) else {
        return Err(CliError::not_found(
            format!("Card '{}' not found in '{}'", target, file),
            None,
        ));
    };

    let start_opt = arg_opt_usize(args, "start");
    let end_opt = arg_opt_usize(args, "end");

    let (before_seq, after_seq, card_json) = {
        let card = doc.card_by_id_mut(&card_id).unwrap();
        let before = card.sequence.clone();
        if let (Some(s), Some(e)) = (start_opt, end_opt) {
            let total_chars = before.chars().count();
            if s >= e || e > total_chars {
                return Err(CliError::invalid_arg(
                    format!(
                        "Invalid 0-based slice [{}, {}) for sequence length {}",
                        s, e, total_chars
                    ),
                    None,
                ));
            }
            let frag = slice_char_range(&before, s, e);
            let repl = transform_dna_fragment(&frag, op);
            card.sequence = replace_char_range(&before, s, e, &repl);
        } else {
            card.sequence = transform_dna_fragment(&before, op);
        }
        let after = card.sequence.clone();
        (before, after, serialize_card(card, &prefs))
    };

    doc.save_to_file(path).map_err(CliError::io)?;
    Ok(json!({
        "file": file,
        "id": card_id,
        "op": op_str.to_ascii_lowercase(),
        "before_sequence": before_seq,
        "after_sequence": after_seq,
        "card": card_json,
    }))
}

pub fn handle_whiteboard_remove_card(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let target = req_str(args, "id")?;
    let path = Path::new(&file);
    if !path.exists() {
        return Err(CliError::not_found(
            format!("Whiteboard file not found: '{}'", file),
            None,
        ));
    }
    let mut doc = WhiteboardDoc::load_from_file(path).map_err(CliError::io)?;
    let Some(card_id) = resolve_card_id(&doc, &target) else {
        return Err(CliError::not_found(
            format!("Card '{}' not found in '{}'", target, file),
            None,
        ));
    };
    doc.remove_card(&card_id);
    doc.save_to_file(path).map_err(CliError::io)?;
    Ok(json!({
        "file": file,
        "removed_id": card_id,
        "card_count": doc.cards.len(),
        "edge_count": doc.edges.len(),
    }))
}

pub fn handle_whiteboard_link(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let from_raw = req_str(args, "from")?;
    let to_raw = req_str(args, "to")?;
    let label = arg_str(args, "label").unwrap_or_default();

    let path = Path::new(&file);
    if !path.exists() {
        return Err(CliError::not_found(
            format!("Whiteboard file not found: '{}'", file),
            None,
        ));
    }
    let mut doc = WhiteboardDoc::load_from_file(path).map_err(CliError::io)?;
    let Some(from_id) = resolve_card_id(&doc, &from_raw) else {
        return Err(CliError::not_found(
            format!("Source card '{}' not found", from_raw),
            None,
        ));
    };
    let Some(to_id) = resolve_card_id(&doc, &to_raw) else {
        return Err(CliError::not_found(
            format!("Target card '{}' not found", to_raw),
            None,
        ));
    };
    if !doc.add_edge(from_id.clone(), to_id.clone(), label.clone()) {
        return Err(CliError::invalid_arg(
            "Cannot create self-loop edge between a card and itself.",
            None,
        ));
    }
    let prefs = build_prefs(args);
    let from_kind = doc.card_by_id(&from_id).map(|c| c.kind);
    let to_kind = doc.card_by_id(&to_id).map(|c| c.kind);
    let seq_id_opt = match (from_kind, to_kind) {
        (Some(CardKind::Sequence), Some(CardKind::Primer)) => Some(from_id.clone()),
        (Some(CardKind::Primer), Some(CardKind::Sequence)) => Some(to_id.clone()),
        _ => None,
    };
    let auto_pcr_summary = seq_id_opt.and_then(|sid| {
        doc.sync_pcr_summary_for_sequence(&sid, &prefs).map(|s| {
            json!({
                "seq_card_id": s.seq_card_id,
                "primer_a_id": s.primer_a_id,
                "primer_b_id": s.primer_b_id,
                "summary_card_id": s.summary_card_id,
                "product_len_bp": s.product_len,
                "ta_recommended_c": round2(s.ta_recommended_c),
                "tm_a_c": round2(s.tm_a_c),
                "tm_b_c": round2(s.tm_b_c),
            })
        })
    });
    doc.save_to_file(path).map_err(CliError::io)?;
    let mut payload = json!({
        "file": file,
        "edge": { "from": from_id, "to": to_id, "label": label.trim() },
        "card_count": doc.cards.len(),
        "edge_count": doc.edges.len(),
    });
    if let Some(sum) = auto_pcr_summary {
        payload["auto_pcr_summary"] = sum;
    }
    Ok(payload)
}

pub fn handle_whiteboard_unlink(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let from_raw = req_str(args, "from")?;
    let to_raw = req_str(args, "to")?;

    let path = Path::new(&file);
    if !path.exists() {
        return Err(CliError::not_found(
            format!("Whiteboard file not found: '{}'", file),
            None,
        ));
    }
    let mut doc = WhiteboardDoc::load_from_file(path).map_err(CliError::io)?;
    let from_id = resolve_card_id(&doc, &from_raw).unwrap_or(from_raw);
    let to_id = resolve_card_id(&doc, &to_raw).unwrap_or(to_raw);
    let before = doc.edges.len();
    doc.edges
        .retain(|e| !(e.from_id == from_id && e.to_id == to_id));
    let removed = before.saturating_sub(doc.edges.len());
    if removed == 0 {
        return Err(CliError::not_found(
            format!("Edge {} -> {} not found", from_id, to_id),
            None,
        ));
    }
    doc.save_to_file(path).map_err(CliError::io)?;
    Ok(json!({
        "file": file,
        "removed_edges": removed,
        "edge_count": doc.edges.len(),
    }))
}

pub fn handle_whiteboard_layout(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let path = Path::new(&file);
    if !path.exists() {
        return Err(CliError::not_found(
            format!("Whiteboard file not found: '{}'", file),
            None,
        ));
    }
    let mut doc = WhiteboardDoc::load_from_file(path).map_err(CliError::io)?;
    doc.auto_layout();
    doc.save_to_file(path).map_err(CliError::io)?;

    let positions: Vec<Value> = doc
        .cards
        .iter()
        .map(|c| {
            json!({
                "id": c.id,
                "title": c.title,
                "x": round2(c.x as f64),
                "y": round2(c.y as f64),
            })
        })
        .collect();
    Ok(json!({
        "file": file,
        "card_count": doc.cards.len(),
        "positions": positions,
    }))
}

pub fn handle_whiteboard_audit(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let path = Path::new(&file);
    if !path.exists() {
        return Err(CliError::not_found(
            format!("Whiteboard file not found: '{}'", file),
            None,
        ));
    }
    let doc = WhiteboardDoc::load_from_file(path).map_err(CliError::io)?;
    let prefs = build_prefs(args);
    let hairpin_dg_limit = arg_f64(args, "hairpin_dg_limit", -3.0);
    let dimer_dg_limit = arg_f64(args, "dimer_dg_limit", -5.0);
    let max_tm_diff = arg_f64(args, "max_tm_diff", 5.0);

    let mut primer_reports = Vec::new();
    let mut warnings: Vec<Value> = Vec::new();
    let mut has_fail = false;

    for card in &doc.cards {
        if card.kind != CardKind::Primer {
            continue;
        }
        let clean = sanitize_dna(&card.sequence);
        if clean.is_empty() {
            has_fail = true;
            warnings.push(json!({
                "severity": "fail",
                "target": card.id,
                "title": card.title,
                "message": "Primer card has an empty DNA sequence."
            }));
            primer_reports.push(json!({
                "id": card.id,
                "title": card.title,
                "status": "fail",
                "length": 0,
            }));
            continue;
        }

        let live = compute_live_metrics(&clean, &prefs);
        let fold = fold_dna_mfe_zuker(&clean);
        let homopoly = max_homopolymer_run(&clean);
        let mut card_issues: Vec<String> = Vec::new();
        let mut card_fail = false;

        if live.length < 15 || live.length > 35 {
            card_issues.push(format!(
                "Primer length {} nt is outside typical 15-35 nt range.",
                live.length
            ));
        }
        if live.gc_percent < 35.0 || live.gc_percent > 65.0 {
            card_issues.push(format!(
                "GC% ({:.1}%) is outside recommended 35%-65% window.",
                live.gc_percent
            ));
        }
        if fold.min_dg_kcal <= hairpin_dg_limit {
            let sev = if fold.min_dg_kcal <= -6.0 {
                card_fail = true;
                has_fail = true;
                "fail"
            } else {
                "warn"
            };
            let msg = format!(
                "Zuker MFE 2D fold ΔG = {:.2} kcal/mol <= {:.2} kcal/mol ({}).",
                fold.min_dg_kcal, hairpin_dg_limit, fold.dot_bracket
            );
            card_issues.push(msg.clone());
            warnings.push(json!({
                "severity": sev,
                "target": card.id,
                "title": card.title,
                "message": msg,
            }));
        }
        if homopoly >= 5 {
            card_issues.push(format!("Homopolymer run of {} identical bases.", homopoly));
        }

        // Push non-fold issues as warnings
        for msg in &card_issues {
            if !msg.starts_with("Zuker MFE") {
                warnings.push(json!({
                    "severity": "warn",
                    "target": card.id,
                    "title": card.title,
                    "message": msg,
                }));
            }
        }

        let card_status = if card_fail {
            "fail"
        } else if !card_issues.is_empty() {
            "warn"
        } else {
            "pass"
        };

        primer_reports.push(json!({
            "id": card.id,
            "title": card.title,
            "strand": card.strand.map(|s| s.label()),
            "sequence": clean,
            "length": live.length,
            "gc_percent": round2(live.gc_percent),
            "tm_breslauer_c": round2(live.tm_breslauer),
            "tm_santalucia_c": live.tm_santalucia.map(round2),
            "suggested_ta_c": live.suggested_ta_c().map(round2),
            "zuker_mfe_dg_kcal": round2(fold.min_dg_kcal),
            "zuker_dot_bracket": fold.dot_bracket,
            "max_homopolymer_run": homopoly,
            "status": card_status,
            "issues": card_issues,
        }));
    }

    // Check every edge connecting two Primer cards for cross-dimers and ΔTm
    let mut pair_reports = Vec::new();
    for edge in &doc.edges {
        let Some(c1) = doc.card_by_id(&edge.from_id) else {
            continue;
        };
        let Some(c2) = doc.card_by_id(&edge.to_id) else {
            continue;
        };
        if c1.kind != CardKind::Primer || c2.kind != CardKind::Primer {
            continue;
        }
        let s1 = sanitize_dna(&c1.sequence);
        let s2 = sanitize_dna(&c2.sequence);
        if s1.len() < 3 || s2.len() < 3 {
            continue;
        }
        let m1 = compute_live_metrics(&s1, &prefs);
        let m2 = compute_live_metrics(&s2, &prefs);
        let tm1 = m1.tm_santalucia.unwrap_or(m1.tm_breslauer);
        let tm2 = m2.tm_santalucia.unwrap_or(m2.tm_breslauer);
        let tm_diff = (tm1 - tm2).abs();
        let comp = two_primer_complementarity(&s1, &s2, prefs.free_energy_temp_c);
        let dimers = find_dimers(&s1, &s2, false, prefs.free_energy_temp_c);
        let has_3p = dimers.iter().any(|d| d.is_3prime);
        let worst_dg = comp.cont_dg.min(dimers.first().map(|d| d.dg).unwrap_or(0.0));

        let mut pair_issues = Vec::new();
        let mut pair_fail = false;
        if tm_diff > max_tm_diff {
            let msg = format!(
                "Linked pair {} <-> {}: |ΔTm| = {:.2} °C exceeds {:.2} °C.",
                c1.title, c2.title, tm_diff, max_tm_diff
            );
            pair_issues.push(msg.clone());
            warnings.push(json!({
                "severity": "warn",
                "target": format!("{}->{}", c1.id, c2.id),
                "message": msg,
            }));
        }
        if worst_dg <= dimer_dg_limit || has_3p {
            let sev = if has_3p && worst_dg <= dimer_dg_limit {
                pair_fail = true;
                has_fail = true;
                "fail"
            } else {
                "warn"
            };
            let msg = format!(
                "Linked pair {} <-> {}: cross-dimer ΔG = {:.2} kcal/mol (max {} bp, 3'-blocking={}).",
                c1.title, c2.title, worst_dg, comp.max_cont_len, has_3p
            );
            pair_issues.push(msg.clone());
            warnings.push(json!({
                "severity": sev,
                "target": format!("{}->{}", c1.id, c2.id),
                "message": msg,
            }));
        }

        let pair_status = if pair_fail {
            "fail"
        } else if !pair_issues.is_empty() {
            "warn"
        } else {
            "pass"
        };

        pair_reports.push(json!({
            "from": c1.id,
            "from_title": c1.title,
            "to": c2.id,
            "to_title": c2.title,
            "edge_label": edge.label,
            "tm_diff_c": round2(tm_diff),
            "max_continuous_bp": comp.max_cont_len,
            "worst_cross_dimer_dg_kcal": round2(worst_dg),
            "has_3prime_blocking_dimer": has_3p,
            "status": pair_status,
            "issues": pair_issues,
        }));
    }

    let overall_status = if has_fail {
        "fail"
    } else if !warnings.is_empty() {
        "warn"
    } else {
        "pass"
    };

    Ok(json!({
        "file": file,
        "title": doc.title,
        "status": overall_status,
        "thresholds": {
            "hairpin_dg_limit_kcal": hairpin_dg_limit,
            "dimer_dg_limit_kcal": dimer_dg_limit,
            "max_tm_diff_c": max_tm_diff,
        },
        "card_count": doc.cards.len(),
        "primer_count": primer_reports.len(),
        "linked_pair_count": pair_reports.len(),
        "warning_count": warnings.len(),
        "primers": primer_reports,
        "linked_pairs": pair_reports,
        "warnings": warnings,
    }))
}

// ---------------------------------------------------------------------------
// 6. Primer Database Operations (`db_*`)
// ---------------------------------------------------------------------------

pub fn handle_db_list(args: &Value) -> Result<Value, CliError> {
    let (store, path) = load_db_store(args)?;
    let prefs = build_prefs(args);
    let set_filter = arg_str(args, "set").map(|s| s.to_ascii_lowercase());

    let sets: Vec<Value> = store
        .sets
        .iter()
        .enumerate()
        .filter(|(_, s)| match &set_filter {
            Some(f) => s.name.to_ascii_lowercase() == *f,
            None => true,
        })
        .map(|(idx, s)| {
            let primers: Vec<Value> = s
                .primers
                .iter()
                .map(|p| {
                    let m = compute_live_metrics(&p.sequence, &prefs);
                    json!({
                        "name": p.name,
                        "strand": p.strand.label(),
                        "seq_no": p.seq_no,
                        "sequence": p.sequence,
                        "length": m.length,
                        "gc_percent": round2(m.gc_percent),
                        "tm_breslauer_c": round2(m.tm_breslauer),
                        "tm_santalucia_c": m.tm_santalucia.map(round2),
                        "notes": p.notes,
                        "purification": p.purification,
                    })
                })
                .collect();
            json!({
                "name": s.name,
                "active": idx == store.active_idx,
                "primer_count": primers.len(),
                "primers": primers,
            })
        })
        .collect();

    Ok(json!({
        "db_file": path.display().to_string(),
        "set_count": sets.len(),
        "sets": sets,
    }))
}

fn find_or_create_set_idx(store: &mut PrimerDatabaseStore, set_name: Option<String>) -> usize {
    if let Some(name) = set_name.filter(|s| !s.trim().is_empty()) {
        if let Some(pos) = store
            .sets
            .iter()
            .position(|s| s.name.eq_ignore_ascii_case(name.trim()))
        {
            return pos;
        }
        store.sets.push(PrimerDatabaseSet {
            name: name.trim().to_string(),
            primers: Vec::new(),
        });
        store.sets.len() - 1
    } else {
        store.active_idx.min(store.sets.len().saturating_sub(1))
    }
}

pub fn handle_db_add(args: &Value) -> Result<Value, CliError> {
    let name = req_str(args, "name")?;
    let raw_seq = req_str(args, "seq")?;
    let seq = sanitize_dna(&raw_seq);
    if seq.is_empty() {
        return Err(CliError::invalid_arg(
            "Parameter 'seq' contains no valid DNA bases.",
            None,
        ));
    }
    let strand = parse_strand_opt(arg_str(args, "strand"))?.unwrap_or(PrimerStrand::Sense);
    let notes = arg_str(args, "notes").unwrap_or_default();
    let purification = arg_str(args, "purification").unwrap_or_else(|| "Desalted".to_string());

    let (mut store, path) = load_db_store(args)?;
    let set_idx = find_or_create_set_idx(&mut store, arg_str(args, "set"));
    let target_set = &mut store.sets[set_idx];
    let set_name = target_set.name.clone();

    let already_exists = target_set
        .primers
        .iter()
        .any(|p| p.name.eq_ignore_ascii_case(&name) && p.sequence.eq_ignore_ascii_case(&seq));

    if !already_exists {
        target_set.primers.push(DatabasePrimer {
            name: name.clone(),
            strand,
            seq_no: 1,
            sequence: seq.clone(),
            notes: notes.clone(),
            purification: purification.clone(),
        });
        save_db_store(&store, &path)?;
    }

    Ok(json!({
        "db_file": path.display().to_string(),
        "set": set_name,
        "added": !already_exists,
        "duplicate_skipped": already_exists,
        "primer": {
            "name": name,
            "strand": strand.label(),
            "sequence": seq,
            "length": seq.len(),
            "notes": notes,
            "purification": purification,
        }
    }))
}

pub fn handle_db_remove(args: &Value) -> Result<Value, CliError> {
    let name = req_str(args, "name")?;
    let (mut store, path) = load_db_store(args)?;
    let set_idx = if let Some(s_name) = arg_str(args, "set").filter(|s| !s.trim().is_empty()) {
        store
            .sets
            .iter()
            .position(|s| s.name.eq_ignore_ascii_case(s_name.trim()))
            .ok_or_else(|| CliError::not_found(format!("Database set '{}' not found", s_name), None))?
    } else {
        store.active_idx.min(store.sets.len().saturating_sub(1))
    };

    let target_set = &mut store.sets[set_idx];
    let set_name = target_set.name.clone();
    let before = target_set.primers.len();
    target_set
        .primers
        .retain(|p| !p.name.eq_ignore_ascii_case(&name));
    let removed = before.saturating_sub(target_set.primers.len());
    if removed == 0 {
        return Err(CliError::not_found(
            format!("Primer '{}' not found in set '{}'", name, set_name),
            None,
        ));
    }
    let remaining = target_set.primers.len();
    save_db_store(&store, &path)?;

    Ok(json!({
        "db_file": path.display().to_string(),
        "set": set_name,
        "removed_count": removed,
        "remaining_primers": remaining,
    }))
}

pub fn handle_db_import_whiteboard(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let wb_path = Path::new(&file);
    if !wb_path.exists() {
        return Err(CliError::not_found(
            format!("Whiteboard file not found: '{}'", file),
            None,
        ));
    }
    let doc = WhiteboardDoc::load_from_file(wb_path).map_err(CliError::io)?;
    let (mut store, db_path) = load_db_store(args)?;
    let set_idx = find_or_create_set_idx(&mut store, arg_str(args, "set"));
    let target_set = &mut store.sets[set_idx];
    let set_name = target_set.name.clone();

    let mut imported = 0usize;
    let mut skipped_duplicates = 0usize;
    let mut imported_names = Vec::new();

    for card in &doc.cards {
        if card.kind != CardKind::Primer {
            continue;
        }
        let seq = sanitize_dna(&card.sequence);
        if seq.is_empty() {
            continue;
        }
        let exists = target_set.primers.iter().any(|p| {
            p.name.eq_ignore_ascii_case(&card.title) && p.sequence.eq_ignore_ascii_case(&seq)
        });
        if exists {
            skipped_duplicates += 1;
            continue;
        }
        target_set.primers.push(DatabasePrimer {
            name: card.title.clone(),
            strand: card.strand.unwrap_or(PrimerStrand::Sense),
            seq_no: 1,
            sequence: seq,
            notes: card.annotation.format_db_notes(&card.body),
            purification: "Desalted".to_string(),
        });
        imported_names.push(card.title.clone());
        imported += 1;
    }

    if imported > 0 {
        save_db_store(&store, &db_path)?;
    }

    Ok(json!({
        "file": file,
        "db_file": db_path.display().to_string(),
        "set": set_name,
        "imported_count": imported,
        "skipped_duplicates": skipped_duplicates,
        "imported_primers": imported_names,
    }))
}

// ---------------------------------------------------------------------------
// Freeform Markdown Note Commands (Non-Card .md Highlighting & Below-Seq RC)
// ---------------------------------------------------------------------------

fn read_freeform_md_input(args: &Value) -> Result<(String, Option<String>), CliError> {
    if let Some(md) = arg_str(args, "markdown") {
        return Ok((md, None));
    }
    if let Some(file) = arg_str(args, "file") {
        let p = Path::new(&file);
        if !p.exists() {
            return Err(CliError::not_found(
                format!("Markdown file not found: '{}'", file),
                None,
            ));
        }
        let raw = std::fs::read_to_string(p)
            .map_err(|e| CliError::io(format!("Failed to read '{}': {}", file, e)))?;
        return Ok((raw, Some(file)));
    }
    Err(CliError::invalid_arg(
        "Provide either --file <path.md> or --markdown <text>.",
        None,
    ))
}

pub fn handle_md_inspect(args: &Value) -> Result<Value, CliError> {
    let (raw, file_opt) = read_freeform_md_input(args)?;
    let prefs = Preferences::default();
    let anns = extract_annotations(&raw);
    let dna_blocks = extract_dna_blocks(&raw);

    let ann_json: Vec<Value> = anns
        .iter()
        .map(|a| {
            let mut obj = json!({
                "index": a.index,
                "text": a.text,
                "color": a.color.as_str(),
                "note": a.note,
                "line_no": a.line_no,
                "char_start": a.char_start,
                "char_end": a.char_end,
                "is_dna": a.is_dna,
            });
            if a.is_dna {
                let clean = sanitize_dna(&a.text);
                let rc = reverse_complement(&clean);
                let m = compute_live_metrics(&clean, &prefs);
                obj["dna"] = json!({
                    "clean_seq": clean,
                    "rc_seq": rc,
                    "length": m.length,
                    "gc_percent": round2(m.gc_percent),
                    "tm_breslauer_c": round2(m.tm_breslauer),
                    "tm_santalucia_c": m.tm_santalucia.map(round2),
                });
            }
            obj
        })
        .collect();

    let blocks_json: Vec<Value> = dna_blocks
        .iter()
        .map(|b| {
            let m = compute_live_metrics(&b.clean_seq, &prefs);
            json!({
                "block_index": b.block_index,
                "lang": b.lang,
                "start_line": b.start_line,
                "end_line": b.end_line,
                "clean_seq": b.clean_seq,
                "comp_seq": b.comp_seq,
                "rc_seq": b.rc_seq,
                "length": m.length,
                "gc_percent": round2(m.gc_percent),
                "tm_breslauer_c": round2(m.tm_breslauer),
                "tm_santalucia_c": m.tm_santalucia.map(round2),
            })
        })
        .collect();

    Ok(json!({
        "file": file_opt,
        "is_card_whiteboard": is_card_whiteboard_markdown(&raw),
        "line_count": raw.lines().count(),
        "annotation_count": ann_json.len(),
        "dna_block_count": blocks_json.len(),
        "annotations": ann_json,
        "dna_blocks": blocks_json,
    }))
}

pub fn handle_md_annotate(args: &Value) -> Result<Value, CliError> {
    let (raw, file_opt) = read_freeform_md_input(args)?;
    let target = arg_str(args, "target")
        .ok_or_else(|| CliError::invalid_arg("Missing required --target substring", None))?;
    let color = arg_str(args, "color")
        .map(|s| HighlightColor::from_str_loose(&s))
        .unwrap_or(HighlightColor::Yellow);
    let note = arg_str(args, "note").unwrap_or_default();

    let updated = annotate_first_match(&raw, &target, color, &note)
        .map_err(|e| CliError::not_found(e, None))?;

    let out_path = arg_str(args, "out").or(file_opt);
    if let Some(ref p) = out_path {
        std::fs::write(p, &updated)
            .map_err(|e| CliError::io(format!("Failed to write '{}': {}", p, e)))?;
    }

    let anns = extract_annotations(&updated);
    Ok(json!({
        "file": out_path,
        "target": target,
        "color": color.as_str(),
        "note": note,
        "annotation_count": anns.len(),
        "markdown": if out_path.is_none() { Value::String(updated) } else { Value::Null },
    }))
}

pub fn handle_md_insert_rc(args: &Value) -> Result<Value, CliError> {
    let (raw, file_opt) = read_freeform_md_input(args)?;
    let seq = arg_str(args, "seq")
        .ok_or_else(|| CliError::invalid_arg("Missing required --seq DNA fragment", None))?;
    let include_comp = arg_bool(args, "include_comp", false);
    let prefs = Preferences::default();

    let (updated, rc) = insert_rc_below_query(&raw, &seq, include_comp, &prefs)
        .map_err(|e| CliError::not_found(e, None))?;

    let out_path = arg_str(args, "out").or(file_opt);
    if let Some(ref p) = out_path {
        std::fs::write(p, &updated)
            .map_err(|e| CliError::io(format!("Failed to write '{}': {}", p, e)))?;
    }

    let clean = sanitize_dna(&seq);
    let m = compute_live_metrics(&clean, &prefs);
    Ok(json!({
        "file": out_path,
        "query_seq": clean,
        "rc_seq": rc,
        "include_comp": include_comp,
        "length": m.length,
        "gc_percent": round2(m.gc_percent),
        "tm_breslauer_c": round2(m.tm_breslauer),
        "tm_santalucia_c": m.tm_santalucia.map(round2),
        "markdown": if out_path.is_none() { Value::String(updated) } else { Value::Null },
    }))
}

// ---------------------------------------------------------------------------
// Plasmid Map & Molecular Cloning Handlers (8 AI Tools)
// ---------------------------------------------------------------------------

fn load_plasmid_arg(
    args: &Value,
    file_key: &str,
    seq_key: &str,
    default_name: &str,
    default_circular: bool,
) -> Result<(PlasmidDoc, Option<String>), CliError> {
    if let Some(fp) = arg_str(args, file_key) {
        let p = Path::new(&fp);
        if !p.exists() {
            return Err(CliError::not_found(
                format!("Plasmid file not found: '{}'", fp),
                None,
            ));
        }
        let doc = load_plasmid_from_file(p).map_err(CliError::io)?;
        return Ok((doc, Some(fp)));
    }
    if let Some(raw) = arg_str(args, seq_key) {
        let trimmed = raw.trim();
        if trimmed.starts_with("LOCUS") || trimmed.starts_with('{') || trimmed.starts_with('>') {
            let name = arg_str(args, "name").unwrap_or_else(|| default_name.to_string());
            let doc = load_plasmid_from_str(trimmed, &name).map_err(CliError::runtime)?;
            return Ok((doc, None));
        }
        let clean = sanitize_dna(trimmed);
        if clean.is_empty() {
            return Err(CliError::invalid_arg(
                format!("Parameter '{}' contains no valid DNA bases.", seq_key),
                None,
            ));
        }
        let name = arg_str(args, "name").unwrap_or_else(|| default_name.to_string());
        let topo = if arg_bool(args, "circular", default_circular) {
            Topology::Circular
        } else {
            Topology::Linear
        };
        return Ok((PlasmidDoc::new(name, clean, topo), None));
    }
    Err(CliError::invalid_arg(
        format!("Provide either --{} or --{}", file_key.replace('_', "-"), seq_key.replace('_', "-")),
        None,
    ))
}

fn parse_string_list_arg(args: &Value, key: &str) -> Vec<String> {
    match args.get(key) {
        Some(Value::Array(arr)) => arr
            .iter()
            .filter_map(|v| v.as_str().map(|s| s.trim().to_string()))
            .filter(|s| !s.is_empty())
            .collect(),
        Some(Value::String(s)) => s
            .split([',', ';', ' '])
            .map(|x| x.trim().to_string())
            .filter(|x| !x.is_empty())
            .collect(),
        _ => Vec::new(),
    }
}

fn select_enzymes_by_names(names: &[String]) -> Result<Vec<crate::model::enzyme::RestrictionEnzyme>, CliError> {
    let all = load_embedded_enzymes();
    let mut selected = Vec::new();
    let mut missing = Vec::new();
    for raw in names {
        let q = raw.trim();
        if let Some(e) = all.iter().find(|e| e.name.eq_ignore_ascii_case(q)) {
            let mut ec = e.clone();
            ec.selected = true;
            selected.push(ec);
        } else {
            missing.push(q.to_string());
        }
    }
    if !missing.is_empty() {
        return Err(CliError::not_found(
            format!("Unknown restriction enzyme(s): {}", missing.join(", ")),
            Some("Check exact enzyme names (e.g. EcoRI, BamHI, HindIII, XhoI, KpnI, NotI, SacI, SalI)."),
        ));
    }
    if selected.is_empty() {
        return Err(CliError::invalid_arg(
            "At least one restriction enzyme name must be specified.",
            Some("Example: --enzymes EcoRI,BamHI"),
        ));
    }
    Ok(selected)
}

fn plasmid_summary_json(doc: &PlasmidDoc) -> Value {
    let len = doc.len();
    let feats: Vec<Value> = doc
        .features
        .iter()
        .map(|f| {
            json!({
                "id": f.id,
                "name": f.name,
                "kind": f.kind.genbank_key(),
                "start_1based": f.start_1based,
                "end_1based": f.end_1based,
                "length_bp": f.len_bp(len),
                "strand": if f.strand == crate::model::plasmid::FeatureStrand::Forward { "+" } else { "-" },
                "wraps_origin": f.wraps_origin(),
                "note": f.note,
            })
        })
        .collect();
    json!({
        "name": doc.name,
        "description": doc.description,
        "topology": if doc.topology == Topology::Circular { "circular" } else { "linear" },
        "length_bp": len,
        "gc_percent": round2(gc_percent(&doc.sequence)),
        "feature_count": doc.features.len(),
        "primer_count": doc.primers.len(),
        "features": feats,
    })
}

pub fn handle_plasmid_inspect(args: &Value) -> Result<Value, CliError> {
    let (doc, file_opt) = load_plasmid_arg(args, "file", "seq", "Plasmid", true)?;
    let max_cuts = arg_usize(args, "max_cuts", 1);

    let mut all_enz = load_embedded_enzymes();
    for e in &mut all_enz {
        e.selected = true;
    }
    let cuts = analyze_restriction_sites(&doc.sequence, 1, &all_enz);
    let unique_count = cuts.hits.iter().filter(|h| h.sites.len() == 1).count();
    let sites_json: Vec<Value> = cuts
        .hits
        .iter()
        .filter(|h| max_cuts == 0 || h.sites.len() <= max_cuts)
        .take(120)
        .map(|h| {
            let pos: Vec<i32> = h.sites.iter().map(|s| s.cut_pos_seq_no).collect();
            json!({
                "enzyme": h.enzyme.name,
                "site": h.enzyme.site_raw,
                "cut_count": h.sites.len(),
                "positions_1based": pos,
            })
        })
        .collect();

    let svg_out = arg_str(args, "svg_out");
    if let Some(ref out_p) = svg_out {
        let force_linear = arg_str(args, "svg_mode")
            .map(|s| s.eq_ignore_ascii_case("linear"))
            .unwrap_or(false);
        let svg = export_plasmid_svg(&doc, Some(&cuts), max_cuts, force_linear);
        std::fs::write(out_p, svg)
            .map_err(|e| CliError::io(format!("Failed to write SVG '{}': {}", out_p, e)))?;
    }

    let mut out = plasmid_summary_json(&doc);
    if let Value::Object(ref mut m) = out {
        m.insert("file".to_string(), json!(file_opt));
        m.insert("unique_cutter_count".to_string(), json!(unique_count));
        m.insert("total_cutting_enzymes".to_string(), json!(cuts.hits.len()));
        m.insert("restriction_sites".to_string(), json!(sites_json));
        if let Some(ref p) = svg_out {
            m.insert("svg_out".to_string(), json!(p));
        }
    }
    Ok(out)
}

pub fn handle_plasmid_annotate(args: &Value) -> Result<Value, CliError> {
    let (mut doc, file_opt) = load_plasmid_arg(args, "file", "seq", "Plasmid", true)?;
    let opts = AutoAnnotateOptions {
        min_identity: arg_f64(args, "min_identity", 0.90),
        use_builtin_library: true,
        detect_orfs: arg_bool(args, "detect_orfs", true),
        min_orf_aa: arg_usize(args, "min_orf_aa", 100),
        deduplicate_existing: true,
    };
    let custom_templates = if let Some(db_path) = arg_str(args, "custom_db") {
        load_custom_feature_templates(Path::new(&db_path)).map_err(CliError::io)?
    } else {
        Vec::new()
    };

    let report = auto_annotate_plasmid(&mut doc, &opts, &custom_templates);

    let out_path = arg_str(args, "out");
    if let Some(ref op) = out_path {
        save_plasmid_to_file(&doc, Path::new(op)).map_err(CliError::io)?;
    }

    Ok(json!({
        "file": file_opt,
        "out": out_path,
        "added_library_features": report.added_library_features,
        "added_orf_features": report.added_orf_features,
        "skipped_duplicates": report.skipped_duplicates,
        "added_names": report.added_names,
        "plasmid": plasmid_summary_json(&doc),
    }))
}

pub fn handle_plasmid_convert(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let p = Path::new(&file);
    if !p.exists() {
        return Err(CliError::not_found(format!("Plasmid file not found: '{}'", file), None));
    }
    let doc = load_plasmid_from_file(p).map_err(CliError::io)?;
    let out_path = arg_str(args, "out");
    let target_fmt = arg_str(args, "to")
        .map(|s| s.to_ascii_lowercase())
        .or_else(|| {
            out_path.as_ref().and_then(|op| {
                Path::new(op)
                    .extension()
                    .and_then(|e| e.to_str())
                    .map(|e| e.to_ascii_lowercase())
            })
        })
        .unwrap_or_else(|| "gb".to_string());

    let content = match target_fmt.as_str() {
        "gb" | "gbk" | "gbff" | "genbank" => to_genbank(&doc),
        "dna" | "pmdna" | "json" => to_primerman_dna_json(&doc).map_err(CliError::runtime)?,
        "fasta" | "fa" | "fas" => {
            let mut s = format!(">{}\n", doc.name);
            for chunk in doc.sequence.as_bytes().chunks(70) {
                s.push_str(std::str::from_utf8(chunk).unwrap_or(""));
                s.push('\n');
            }
            s
        }
        "svg" | "svg_circular" | "svg-circular" => {
            let mut all_enz = load_embedded_enzymes();
            for e in &mut all_enz {
                e.selected = true;
            }
            let cuts = analyze_restriction_sites(&doc.sequence, 1, &all_enz);
            export_plasmid_svg(&doc, Some(&cuts), 1, false)
        }
        "svg_linear" | "svg-linear" => {
            let mut all_enz = load_embedded_enzymes();
            for e in &mut all_enz {
                e.selected = true;
            }
            let cuts = analyze_restriction_sites(&doc.sequence, 1, &all_enz);
            export_plasmid_svg(&doc, Some(&cuts), 1, true)
        }
        other => {
            return Err(CliError::invalid_arg(
                format!("Unsupported target format '{}'", other),
                Some("Use gb, dna, fasta, svg_circular, or svg_linear."),
            ));
        }
    };

    if let Some(ref op) = out_path {
        std::fs::write(op, &content)
            .map_err(|e| CliError::io(format!("Failed to write '{}': {}", op, e)))?;
    }

    Ok(json!({
        "input": file,
        "out": out_path,
        "format": target_fmt,
        "name": doc.name,
        "length_bp": doc.len(),
        "feature_count": doc.features.len(),
        "bytes_written": content.len(),
        "content": if out_path.is_none() { Value::String(content) } else { Value::Null },
    }))
}

pub fn handle_clone_digest_gel(args: &Value) -> Result<Value, CliError> {
    let (doc, file_opt) = load_plasmid_arg(args, "file", "seq", "Plasmid", true)?;
    let enz_names = parse_string_list_arg(args, "enzymes");
    let enzymes = select_enzymes_by_names(&enz_names)?;
    let agarose_pct = arg_f64(args, "agarose_pct", 1.0) as f32;
    let ladder = match arg_str(args, "ladder")
        .unwrap_or_else(|| "1kb_plus".to_string())
        .to_ascii_lowercase()
        .as_str()
    {
        "1kb" | "onekb" => GelLadder::OneKb,
        "100bp" | "hundredbp" => GelLadder::HundredBp,
        _ => GelLadder::OneKbPlus,
    };

    let digest = simulate_digest(&doc, &enzymes);
    let mut sorted_sizes: Vec<usize> = digest.fragments.iter().map(|f| f.length).collect();
    sorted_sizes.sort_unstable_by(|a, b| b.cmp(a));

    let frags_json: Vec<Value> = digest
        .fragments
        .iter()
        .map(|f| {
            json!({
                "index": f.index,
                "length_bp": f.length,
                "start_1based": f.start_1based,
                "end_1based": f.end_1based,
                "left_enzyme": f.left_end.enzyme_name,
                "left_overhang_5to3": f.left_end.overhang_5to3,
                "right_enzyme": f.right_end.enzyme_name,
                "right_overhang_5to3": f.right_end.overhang_5to3,
                "relative_migration": round3(gel_relative_migration(f.length, agarose_pct) as f64),
                "feature_count": f.features.len(),
            })
        })
        .collect();

    let svg_out = arg_str(args, "svg_out");
    if let Some(ref op) = svg_out {
        let lane_label = format!(
            "{} ({})",
            doc.name,
            enz_names.join("+")
        );
        let lanes = vec![(lane_label, sorted_sizes.clone())];
        let svg = export_gel_svg(&lanes, ladder, agarose_pct);
        std::fs::write(op, svg)
            .map_err(|e| CliError::io(format!("Failed to write gel SVG '{}': {}", op, e)))?;
    }

    Ok(json!({
        "file": file_opt,
        "name": doc.name,
        "topology": if doc.topology == Topology::Circular { "circular" } else { "linear" },
        "length_bp": doc.len(),
        "enzymes": enz_names,
        "total_cuts": digest.cut_events.len(),
        "fragment_count": digest.fragments.len(),
        "fragment_sizes_bp": sorted_sizes,
        "agarose_pct": round2(agarose_pct as f64),
        "ladder": ladder.label(),
        "fragments": frags_json,
        "svg_out": svg_out,
    }))
}

pub fn handle_clone_ligate(args: &Value) -> Result<Value, CliError> {
    let (vec_doc, _) = load_plasmid_arg(args, "vector_file", "vector_seq", "Vector", true)?;
    let (ins_doc, _) = load_plasmid_arg(args, "insert_file", "insert_seq", "Insert", false)?;

    let vec_enz_names = parse_string_list_arg(args, "vector_enzymes");
    let ins_enz_names = {
        let v = parse_string_list_arg(args, "insert_enzymes");
        if v.is_empty() {
            vec_enz_names.clone()
        } else {
            v
        }
    };

    let vec_enzymes = select_enzymes_by_names(&vec_enz_names)?;
    let ins_enzymes = select_enzymes_by_names(&ins_enz_names)?;

    let vec_digest = simulate_digest(&vec_doc, &vec_enzymes);
    let ins_digest = simulate_digest(&ins_doc, &ins_enzymes);

    let vec_frag = vec_digest
        .fragments
        .iter()
        .max_by_key(|f| f.length)
        .ok_or_else(|| CliError::runtime("Vector digest produced no fragments."))?;
    let ins_frag = ins_digest
        .fragments
        .iter()
        .max_by_key(|f| f.length)
        .ok_or_else(|| CliError::runtime("Insert digest produced no fragments."))?;

    let prod_name = arg_str(args, "product_name").unwrap_or_else(|| "Recombinant_Ligation".to_string());
    let lig = simulate_ligation(vec_frag, ins_frag, &prod_name).map_err(CliError::runtime)?;

    let out_path = arg_str(args, "out");
    if let (Some(ref op), Some(top)) = (&out_path, lig.products.first()) {
        save_plasmid_to_file(&top.plasmid, Path::new(op)).map_err(CliError::io)?;
    }

    let products_json: Vec<Value> = lig
        .products
        .iter()
        .map(|p| {
            json!({
                "name": p.plasmid.name,
                "label": p.label,
                "orientation": p.orientation,
                "length_bp": p.plasmid.len(),
                "left_junction": p.left_junction,
                "right_junction": p.right_junction,
                "has_isocaudomer_scar": p.has_isocaudomer_scar,
                "feature_count": p.plasmid.features.len(),
            })
        })
        .collect();

    Ok(json!({
        "directional": lig.directional,
        "vector_fragment_bp": vec_frag.length,
        "insert_fragment_bp": ins_frag.length,
        "product_count": lig.products.len(),
        "products": products_json,
        "warnings": lig.warnings,
        "out": out_path,
    }))
}

pub fn handle_clone_golden_gate(args: &Value) -> Result<Value, CliError> {
    let enz_name = arg_str(args, "enzyme").unwrap_or_else(|| "BsaI".to_string());
    let enz = lookup_type_iis(&enz_name);
    let mode = arg_str(args, "mode")
        .unwrap_or_else(|| "design_primers".to_string())
        .to_ascii_lowercase();
    let target_tm = arg_f64(args, "target_tm_c", 60.0);
    let prod_name = arg_str(args, "product_name").unwrap_or_else(|| "GoldenGate_Construct".to_string());
    let prefs = build_prefs(args);

    let parts_val = args
        .get("parts")
        .and_then(|v| v.as_array())
        .ok_or_else(|| {
            CliError::invalid_arg(
                "Missing required `parts` array.",
                Some("Pass --json '{\"enzyme\":\"BsaI\",\"parts\":[{\"name\":\"Backbone\",\"sequence\":\"...\",\"is_backbone\":true},{\"name\":\"Insert\",\"sequence\":\"...\"}]}'"),
            )
        })?;
    if parts_val.len() < 2 {
        return Err(CliError::invalid_arg(
            "Golden Gate requires at least 2 parts.",
            None,
        ));
    }

    let mut parts: Vec<GoldenGatePart> = Vec::new();
    for (idx, item) in parts_val.iter().enumerate() {
        let name = item
            .get("name")
            .and_then(|v| v.as_str())
            .map(|s| s.to_string())
            .unwrap_or_else(|| format!("Part_{}", idx + 1));
        let is_backbone = item
            .get("is_backbone")
            .or_else(|| item.get("is_vector_backbone"))
            .and_then(|v| v.as_bool())
            .unwrap_or(idx == 0);
        let (seq, feats) = if let Some(fp) = item.get("file").and_then(|v| v.as_str()) {
            let d = load_plasmid_from_file(Path::new(fp)).map_err(CliError::io)?;
            (d.sequence, d.features)
        } else if let Some(s) = item.get("sequence").and_then(|v| v.as_str()) {
            (sanitize_dna(s), Vec::new())
        } else {
            return Err(CliError::invalid_arg(
                format!("Part '{}' must provide either `sequence` or `file`.", name),
                None,
            ));
        };
        parts.push(GoldenGatePart {
            name,
            sequence: seq,
            is_vector_backbone: is_backbone,
            features: feats,
        });
    }

    let custom_ov = parse_string_list_arg(args, "overhangs");
    let default_ov4 = [
        "GGAG", "TACT", "AATG", "GCTT", "CGCT", "TGCC", "ACTG", "CCAT", "GATG", "TTCG",
    ];
    let default_ov3 = ["GAG", "ACT", "ATG", "CTT", "GCT", "GCC", "CTG", "CAT"];

    let mut designed_primers = Vec::new();
    let sim_parts = if mode == "design_primers" {
        let k = parts.len();
        let mut ovs: Vec<String> = Vec::with_capacity(k);
        for i in 0..k {
            if let Some(c) = custom_ov.get(i) {
                ovs.push(sanitize_dna(c));
            } else if enz.overhang_len() == 3 {
                ovs.push(default_ov3[i % default_ov3.len()].to_string());
            } else {
                ovs.push(default_ov4[i % default_ov4.len()].to_string());
            }
        }
        let mut prepared = Vec::with_capacity(k);
        for (i, p) in parts.iter().enumerate() {
            let left_ov = &ovs[i];
            let right_ov = &ovs[(i + 1) % k];
            let pr = design_golden_gate_primers(
                &p.name,
                &p.sequence,
                enz,
                left_ov,
                right_ov,
                target_tm,
                &prefs,
            )
            .map_err(CliError::runtime)?;
            prepared.push(GoldenGatePart {
                name: p.name.clone(),
                sequence: pr.amplicon_with_sites.clone(),
                is_vector_backbone: false,
                features: p.features.clone(),
            });
            designed_primers.push(json!({
                "part": pr.part_name,
                "left_overhang": pr.left_overhang,
                "right_overhang": pr.right_overhang,
                "fwd_primer": pr.fwd_primer,
                "fwd_len": pr.fwd_total_len,
                "fwd_binding_tm_c": round2(pr.fwd_binding_tm_c),
                "rev_primer": pr.rev_primer,
                "rev_len": pr.rev_total_len,
                "rev_binding_tm_c": round2(pr.rev_binding_tm_c),
            }));
        }
        prepared
    } else {
        parts
    };

    let res = simulate_golden_gate(&sim_parts, enz, &prod_name).map_err(CliError::runtime)?;
    let out_path = arg_str(args, "out");
    if let Some(ref op) = out_path {
        save_plasmid_to_file(&res.assembled_plasmid, Path::new(op)).map_err(CliError::io)?;
    }

    Ok(json!({
        "enzyme": res.enzyme_name,
        "mode": mode,
        "junctions": res.junctions,
        "primers": designed_primers,
        "warnings": res.warnings,
        "out": out_path,
        "assembled_plasmid": plasmid_summary_json(&res.assembled_plasmid),
    }))
}

pub fn handle_clone_gibson(args: &Value) -> Result<Value, CliError> {
    let mode = arg_str(args, "mode")
        .unwrap_or_else(|| "design_primers".to_string())
        .to_ascii_lowercase();
    let overlap_bp = arg_usize(args, "overlap_bp", 24);
    let target_tm = arg_f64(args, "target_tm_c", 60.0);
    let circular = arg_bool(args, "circular", true);
    let prod_name = arg_str(args, "product_name").unwrap_or_else(|| "Gibson_Construct".to_string());
    let prefs = build_prefs(args);

    let frags_val = args
        .get("fragments")
        .and_then(|v| v.as_array())
        .ok_or_else(|| {
            CliError::invalid_arg(
                "Missing required `fragments` array.",
                Some("Pass --json '{\"fragments\":[{\"name\":\"Vector\",\"sequence\":\"...\"},{\"name\":\"Insert\",\"sequence\":\"...\"}]}'"),
            )
        })?;
    let mut frags = Vec::new();
    for (idx, item) in frags_val.iter().enumerate() {
        let name = item
            .get("name")
            .and_then(|v| v.as_str())
            .map(|s| s.to_string())
            .unwrap_or_else(|| format!("Fragment_{}", idx + 1));
        let (seq, feats) = if let Some(fp) = item.get("file").and_then(|v| v.as_str()) {
            let d = load_plasmid_from_file(Path::new(fp)).map_err(CliError::io)?;
            (d.sequence, d.features)
        } else if let Some(s) = item.get("sequence").and_then(|v| v.as_str()) {
            (sanitize_dna(s), Vec::new())
        } else {
            return Err(CliError::invalid_arg(
                format!("Fragment '{}' must provide either `sequence` or `file`.", name),
                None,
            ));
        };
        frags.push(GibsonFragment {
            name,
            sequence: seq,
            features: feats,
        });
    }

    let res = if mode == "direct_overlaps" {
        simulate_gibson_direct_overlaps(&frags, overlap_bp, circular, &prod_name, &prefs)
            .map_err(CliError::runtime)?
    } else {
        design_gibson_assembly(&frags, overlap_bp, target_tm, circular, &prod_name, &prefs)
            .map_err(CliError::runtime)?
    };

    let out_path = arg_str(args, "out");
    if let Some(ref op) = out_path {
        save_plasmid_to_file(&res.assembled_plasmid, Path::new(op)).map_err(CliError::io)?;
    }

    let primers_json: Vec<Value> = res
        .primers
        .iter()
        .map(|p| {
            json!({
                "fragment": p.fragment_name,
                "fwd_name": p.fwd_name,
                "fwd_tail_5p": p.fwd_tail_5p,
                "fwd_anneal_3p": p.fwd_anneal_3p,
                "fwd_full": p.fwd_full,
                "fwd_anneal_tm_c": round2(p.fwd_anneal_tm_c),
                "fwd_hairpin_dg_kcal": round2(p.fwd_hairpin_dg),
                "rev_name": p.rev_name,
                "rev_tail_5p": p.rev_tail_5p,
                "rev_anneal_3p": p.rev_anneal_3p,
                "rev_full": p.rev_full,
                "rev_anneal_tm_c": round2(p.rev_anneal_tm_c),
                "rev_hairpin_dg_kcal": round2(p.rev_hairpin_dg),
            })
        })
        .collect();

    let junc_json: Vec<Value> = res
        .junctions
        .iter()
        .map(|j| {
            json!({
                "from": j.from_fragment,
                "to": j.to_fragment,
                "overlap_len": j.overlap_len,
                "overlap_tm_c": round2(j.overlap_tm_c),
                "overlap_gc_percent": round2(j.overlap_gc_percent),
                "hairpin_dg_kcal": round2(j.hairpin_dg),
                "overlap_seq": j.overlap_seq,
            })
        })
        .collect();

    Ok(json!({
        "mode": mode,
        "circular": circular,
        "primers": primers_json,
        "junctions": junc_json,
        "warnings": res.warnings,
        "out": out_path,
        "assembled_plasmid": plasmid_summary_json(&res.assembled_plasmid),
    }))
}

pub fn handle_clone_gateway(args: &Value) -> Result<Value, CliError> {
    let mode = arg_str(args, "mode")
        .unwrap_or_else(|| "bp".to_string())
        .to_ascii_lowercase();
    let add_kozak = arg_bool(args, "add_kozak", true);
    let target_tm = arg_f64(args, "target_tm_c", 60.0);
    let prod_name = arg_str(args, "product_name").unwrap_or_else(|| "Gateway_Clone".to_string());
    let prefs = build_prefs(args);

    match mode.as_str() {
        "design_primers" => {
            let (ins_doc, _) = load_plasmid_arg(args, "insert_file", "insert_seq", "Insert", false)?;
            let pr = design_gateway_attb_primers(
                &ins_doc.name,
                &ins_doc.sequence,
                add_kozak,
                target_tm,
                &prefs,
            )
            .map_err(CliError::runtime)?;
            Ok(json!({
                "mode": "design_primers",
                "insert_name": pr.insert_name,
                "fwd_attb1_primer": pr.fwd_attb1_primer,
                "fwd_anneal_tm_c": round2(pr.fwd_anneal_tm_c),
                "rev_attb2_primer": pr.rev_attb2_primer,
                "rev_anneal_tm_c": round2(pr.rev_anneal_tm_c),
                "attb_flanked_pcr_product_bp": pr.attb_flanked_pcr_product.len(),
                "attb_flanked_pcr_product": pr.attb_flanked_pcr_product,
            }))
        }
        "bp" => {
            let (ins_doc, _) = load_plasmid_arg(args, "insert_file", "insert_seq", "Insert", false)?;
            let donor_doc = if args.get("donor_file").is_some() || args.get("donor_seq").is_some() {
                load_plasmid_arg(args, "donor_file", "donor_seq", "pDONR", true)?.0
            } else {
                demo_gateway_pdonr()
            };
            // If raw insert lacks attB sites, auto-flank with attB1/attB2 primers first
            let (attb_seq, designed_primers) = if ins_doc.sequence.contains("ACAAGTTTGTACAAAAAAGCAGGCT") {
                (ins_doc.sequence.clone(), Value::Null)
            } else {
                let pr = design_gateway_attb_primers(
                    &ins_doc.name,
                    &ins_doc.sequence,
                    add_kozak,
                    target_tm,
                    &prefs,
                )
                .map_err(CliError::runtime)?;
                let pj = json!({
                    "fwd_attb1_primer": pr.fwd_attb1_primer,
                    "fwd_anneal_tm_c": round2(pr.fwd_anneal_tm_c),
                    "rev_attb2_primer": pr.rev_attb2_primer,
                    "rev_anneal_tm_c": round2(pr.rev_anneal_tm_c),
                });
                (pr.attb_flanked_pcr_product, pj)
            };

            let res = simulate_gateway_bp(&attb_seq, &donor_doc, &prod_name).map_err(CliError::runtime)?;
            let out_path = arg_str(args, "out");
            if let Some(ref op) = out_path {
                save_plasmid_to_file(&res.product_plasmid, Path::new(op)).map_err(CliError::io)?;
            }
            Ok(json!({
                "mode": "bp",
                "recombination_summary": res.recombination_summary,
                "byproduct_length_bp": res.byproduct_plasmid.len(),
                "designed_attb_primers": designed_primers,
                "warnings": res.warnings,
                "out": out_path,
                "product_plasmid": plasmid_summary_json(&res.product_plasmid),
            }))
        }
        "lr" => {
            let (entry_doc, _) = load_plasmid_arg(args, "entry_file", "entry_seq", "pENTR", true)?;
            let dest_doc = if args.get("dest_file").is_some() || args.get("dest_seq").is_some() {
                load_plasmid_arg(args, "dest_file", "dest_seq", "pDEST", true)?.0
            } else {
                demo_gateway_pdest()
            };
            let res = simulate_gateway_lr(&entry_doc, &dest_doc, &prod_name).map_err(CliError::runtime)?;
            let out_path = arg_str(args, "out");
            if let Some(ref op) = out_path {
                save_plasmid_to_file(&res.product_plasmid, Path::new(op)).map_err(CliError::io)?;
            }
            Ok(json!({
                "mode": "lr",
                "recombination_summary": res.recombination_summary,
                "byproduct_length_bp": res.byproduct_plasmid.len(),
                "warnings": res.warnings,
                "out": out_path,
                "product_plasmid": plasmid_summary_json(&res.product_plasmid),
            }))
        }
        other => Err(CliError::invalid_arg(
            format!("Unsupported Gateway mode '{}'", other),
            Some("Use mode: design_primers, bp, or lr."),
        )),
    }
}

// ---------------------------------------------------------------------------
// 9. Knockout, Point Mutation, Dual-Site Insert, Search, Genome & Trace CLI
// ---------------------------------------------------------------------------

fn resolve_ko_dataset_and_cfg(
    args: &Value,
) -> Result<(crate::ko::config::Config, crate::ko::genome::GenomeDataset, crate::ko::thermo::ThermoCalc), CliError> {
    let app_dir = crate::ko::discover_app_dir();
    let cfg = crate::ko::config::Config::load_from_dir(&app_dir).unwrap_or_default();
    let fa = arg_str(args, "genome_fa")
        .map(PathBuf::from)
        .unwrap_or_else(|| app_dir.join("data").join("genome.fa.gz"));
    let ann = arg_str(args, "genome_ann")
        .map(PathBuf::from)
        .unwrap_or_else(|| app_dir.join("data").join("ann.gff3.gz"));
    if !fa.exists() {
        return Err(CliError::not_found(
            format!("Genome FASTA not found: '{}'", fa.display()),
            Some("Pass --genome-fa <path> or run from an installation with data/genome.fa.gz."),
        ));
    }
    if !ann.exists() {
        return Err(CliError::not_found(
            format!("Genome annotation not found: '{}'", ann.display()),
            Some("Pass --genome-ann <path> or run from an installation with data/ann.gff3.gz."),
        ));
    }
    let backend = match arg_str(args, "backend")
        .unwrap_or_else(|| "primerman".to_string())
        .to_ascii_lowercase()
        .as_str()
    {
        "santalucia" | "sl" => crate::ko::thermo::ThermoBackend::SantaLucia,
        _ => crate::ko::thermo::ThermoBackend::PrimerMan,
    };
    let thermo = crate::ko::thermo::ThermoCalc::new(backend);
    let ds = crate::ko::genome::GenomeDataset::load(&fa, &ann)
        .map_err(|e| CliError::io(format!("Failed to load genome dataset: {}", e)))?;
    Ok((cfg, ds, thermo))
}

pub fn handle_ko_design(args: &Value) -> Result<Value, CliError> {
    let gene_raw = req_str(args, "gene")?;
    let mut marker = arg_str(args, "marker").unwrap_or_else(|| "HTK".to_string());
    let ignore_vec = parse_string_list_arg(args, "ignore_tx");
    let ignore_set: std::collections::HashSet<String> = ignore_vec.into_iter().collect();
    let (mut cfg, ds, thermo) = resolve_ko_dataset_and_cfg(args)?;

    let explicit_insert_len = args
        .get("insert_len")
        .and_then(Value::as_u64)
        .filter(|&n| n > 0)
        .map(|n| n as usize);
    if let Some(cassette_seq) = arg_str(args, "cassette_seq").filter(|s| !s.trim().is_empty()) {
        let ov = args
            .get("overlap_len")
            .and_then(Value::as_u64)
            .unwrap_or(26) as usize;
        let (t2r, t3f, derived_len) =
            crate::ko::config::derive_marker_tails_from_cassette(&cassette_seq, ov)
                .map_err(|e| CliError::invalid_arg(e.to_string(), None))?;
        if crate::ko::config::is_builtin_marker(&marker) {
            marker = "CUSTOM".to_string();
        }
        let ins_len = explicit_insert_len.unwrap_or(derived_len);
        cfg.upsert_custom_marker(&marker, "CLI custom cassette", &t2r, &t3f, Some(ins_len))
            .map_err(|e| CliError::invalid_arg(e.to_string(), None))?;
    } else if let (Some(t2r), Some(t3f)) = (arg_str(args, "tail_2r"), arg_str(args, "tail_3f")) {
        if crate::ko::config::is_builtin_marker(&marker) {
            marker = "CUSTOM".to_string();
        }
        cfg.upsert_custom_marker(&marker, "CLI custom tails", &t2r, &t3f, explicit_insert_len)
            .map_err(|e| CliError::invalid_arg(e.to_string(), None))?;
    }

    let gid = ds.resolve(&gene_raw).ok_or_else(|| {
        CliError::not_found(
            format!("Gene '{}' not found in annotation.", gene_raw),
            None,
        )
    })?;
    let g = &ds.genes[&gid];
    let outcome = match crate::ko::engine::design_gene(&ds, g, &cfg, &thermo, &gid, Some(&marker), &ignore_set) {
        Ok(r) => crate::ko::engine::DesignOutcome::Ok(r),
        Err(e) => crate::ko::engine::DesignOutcome::Failed(crate::ko::engine::FailedDesign {
            gene: gid.clone(),
            miss: false,
            error: e.message,
            seqid: g.seqid.clone(),
            start: g.start,
            end: g.end,
            strand: g.strand.to_string(),
            gene_len: g.end - g.start + 1,
            marker: marker.clone(),
            neighbors: Vec::new(),
            poly_info: None,
            lnc_info: None,
            ignored_tx: Vec::new(),
            unknown_ignore: Vec::new(),
            fail_info: Some(e.info),
        }),
    };

    let csv_out = arg_str(args, "csv_out");
    if let Some(ref p) = csv_out {
        let bytes = crate::ko::export::export_ko_csv(std::slice::from_ref(&outcome))
            .map_err(|e| CliError::runtime(e.to_string()))?;
        std::fs::write(p, bytes).map_err(|e| CliError::io(e.to_string()))?;
    }
    let xlsx_out = arg_str(args, "xlsx_out");
    if let Some(ref p) = xlsx_out {
        let meta = crate::ko::engine::meta(&cfg, &thermo, None);
        let bytes = crate::ko::export::export_ko_xlsx(std::slice::from_ref(&outcome), &meta)
            .map_err(|e| CliError::runtime(e.to_string()))?;
        std::fs::write(p, bytes).map_err(|e| CliError::io(e.to_string()))?;
    }
    let svg_out = arg_str(args, "svg_out");
    if let Some(ref p) = svg_out {
        let svg = crate::ko::schematic::build_outcome_svg(&outcome);
        std::fs::write(p, svg).map_err(|e| CliError::io(e.to_string()))?;
    }

    match outcome {
        crate::ko::engine::DesignOutcome::Ok(r) => {
            let mut primers_json = serde_json::Map::new();
            for key in crate::ko::engine::PRIMER_ORDER {
                if let Some(p) = r.primers.get(key) {
                    primers_json.insert(
                        key.to_string(),
                        json!({
                            "name": format!("{}_{}", r.gene, key),
                            "seq_full": p.full_seq(),
                            "seq_specific": p.seq,
                            "tail": p.tail,
                            "len": p.full_seq().len(),
                            "strand": if p.forward { "+" } else { "-" },
                            "g_start": p.g_start,
                            "g_end": p.g_end,
                            "tm_c": round2(p.tm),
                            "gc_percent": round2(p.gc),
                            "hairpin_dg": round2(p.hp),
                            "homodimer_dg": round2(p.hd),
                            "candidate_count": r.candidates.get(key).map(|v| v.len()).unwrap_or(0),
                        }),
                    );
                }
            }
            let include_md = arg_bool(args, "include_md", false);
            let md_out_arg = arg_str(args, "md_out");
            let mut md_out: Option<String> = None;
            let mut interactive_md: Option<String> = None;
            if include_md || md_out_arg.is_some() {
                let spec = crate::model::primer_map::build_ko_primer_map(&r, Some(&ds));
                let md = spec.to_markdown();
                if let Some(path) = md_out_arg {
                    std::fs::write(&path, &md)
                        .map_err(|e| CliError::io(format!("Failed writing md_out {}: {}", path, e)))?;
                    md_out = Some(path);
                }
                if include_md {
                    interactive_md = Some(md);
                }
            }
            Ok(json!({
                "ok": true,
                "gene": r.gene,
                "seqid": r.seqid,
                "start": r.start,
                "end": r.end,
                "strand": r.strand,
                "marker": r.marker,
                "insert_len": r.insert_len,
                "amplicon_lengths": {
                    "p1_len": r.p1_len,
                    "p2_len": r.p2_len,
                    "p56_len": r.p56_len,
                    "p78_len": r.p78_len,
                    "wt_len": r.wt_len,
                    "ko_len": r.ko_len,
                    "insert_len": r.insert_len,
                },
                "primers": primers_json,
                "warnings": r.warnings,
                "csv_out": csv_out,
                "xlsx_out": xlsx_out,
                "svg_out": svg_out,
                "md_out": md_out,
                "interactive_md": interactive_md,
            }))
        }
        crate::ko::engine::DesignOutcome::Failed(f) => Err(CliError::runtime(format!(
            "KO primer design failed for {}: {}",
            f.gene, f.error
        ))),
    }
}

pub fn handle_mut_design(args: &Value) -> Result<Value, CliError> {
    let muts_raw = req_str(args, "muts")?;
    let cds_inline = arg_str(args, "cds");
    let cds_file = arg_str(args, "cds_file");
    let tx_opt = arg_str(args, "tx");

    let res = if cds_inline.is_some() || cds_file.is_some() {
        let raw = if let Some(c) = cds_inline {
            c
        } else {
            let p = cds_file.unwrap();
            std::fs::read_to_string(&p)
                .map_err(|e| CliError::io(format!("Failed to read '{}': {}", p, e)))?
        };
        let backend = match arg_str(args, "backend")
            .unwrap_or_else(|| "primerman".to_string())
            .to_ascii_lowercase()
            .as_str()
        {
            "santalucia" | "sl" => crate::ko::thermo::ThermoBackend::SantaLucia,
            _ => crate::ko::thermo::ThermoBackend::PrimerMan,
        };
        let thermo = crate::ko::thermo::ThermoCalc::new(backend);
        let name = arg_str(args, "name").unwrap_or_else(|| "CustomCDS".to_string());
        let tx = tx_opt.unwrap_or_else(|| format!("{}_CDS", name));
        crate::ko::mut_primer::design_mutations_from_cds(&name, &tx, &raw, &muts_raw, &thermo)
            .map_err(|e| CliError::runtime(e.to_string()))?
    } else {
        let gene = req_str(args, "gene")?;
        let (cfg, ds, thermo) = resolve_ko_dataset_and_cfg(args)?;
        crate::ko::mut_primer::design_mutations(
            &ds,
            &cfg,
            &thermo,
            &gene,
            &muts_raw,
            tx_opt.as_deref(),
            None,
        )
        .map_err(|e| CliError::runtime(e.to_string()))?
    };

    let csv_out = arg_str(args, "csv_out");
    if let Some(ref p) = csv_out {
        let bytes = crate::ko::export::export_mut_csv(&res)
            .map_err(|e| CliError::runtime(e.to_string()))?;
        std::fs::write(p, bytes).map_err(|e| CliError::io(e.to_string()))?;
    }
    let xlsx_out = arg_str(args, "xlsx_out");
    if let Some(ref p) = xlsx_out {
        let bytes = crate::ko::export::export_mut_xlsx(&res)
            .map_err(|e| CliError::runtime(e.to_string()))?;
        std::fs::write(p, bytes).map_err(|e| CliError::io(e.to_string()))?;
    }

    let items_json: Vec<Value> = res
        .items
        .iter()
        .map(|it| {
            json!({
                "idx": it.idx,
                "mut_tag": it.mut_tag,
                "pos": it.pos,
                "wt": it.wt,
                "mut_base": it.mut_base,
                "aa": it.aa,
                "splice_dist": it.splice_dist,
                "name_f": it.name_f,
                "name_r": it.name_r,
                "pair": it.pair,
                "candidate_count": it.candidates.len(),
                "left_len": it.left_len,
                "right_len": it.right_len,
                "full_len": it.full_len,
                "ta_left": it.ta_left,
                "ta_right": it.ta_right,
                "notes": it.notes,
                "seq_comparison": it.seq_comparison,
            })
        })
        .collect();

    let include_md = arg_bool(args, "include_md", false);
    let md_out_arg = arg_str(args, "md_out");
    let mut md_out: Option<String> = None;
    let mut interactive_md: Option<String> = None;
    if include_md || md_out_arg.is_some() {
        let ds_opt = resolve_ko_dataset_and_cfg(args).ok().map(|(_, d, _)| d);
        if let Some(spec) =
            crate::model::primer_map::build_mut_primer_map(&res, 0, ds_opt.as_ref())
        {
            let md = spec.to_markdown();
            if let Some(path) = md_out_arg {
                std::fs::write(&path, &md)
                    .map_err(|e| CliError::io(format!("Failed writing md_out {}: {}", path, e)))?;
                md_out = Some(path);
            }
            if include_md {
                interactive_md = Some(md);
            }
        }
    }

    Ok(json!({
        "gene": res.gene,
        "tx": res.tx,
        "chrom": res.chrom,
        "strand": res.strand,
        "cds_len": res.cds_len,
        "wt_protein": res.wt_protein,
        "mut_protein_all": res.mut_protein_all,
        "global_notes": res.global_notes,
        "items": items_json,
        "csv_out": csv_out,
        "xlsx_out": xlsx_out,
        "md_out": md_out,
        "interactive_md": interactive_md,
    }))
}

pub fn handle_mut_preview_cds(args: &Value) -> Result<Value, CliError> {
    let gene = req_str(args, "gene")?;
    let tx_opt = arg_str(args, "tx");
    let (_, ds, _) = resolve_ko_dataset_and_cfg(args)?;
    let (prev, tx_list) =
        crate::ko::mut_primer::load_transcript_cds_preview(&ds, &gene, tx_opt.as_deref())
            .map_err(|e| CliError::not_found(e.to_string(), None))?;

    let mut payload = json!({
        "gene": prev.gene,
        "tx": prev.tx,
        "chrom": prev.chrom,
        "strand": prev.strand,
        "cds_len": prev.cds_seq.len(),
        "protein_len": prev.protein_1letter.chars().count(),
        "wt_protein": prev.protein_1letter,
        "cds_seq": prev.cds_seq,
        "tx_list": tx_list,
    });

    if let Some(codon_pos_v) = args.get("codon_pos").and_then(|v| v.as_u64()) {
        let codon_pos = codon_pos_v as usize;
        let bytes = prev.cds_seq.as_bytes();
        let total = bytes.len() / 3;
        if codon_pos < 1 || codon_pos > total {
            return Err(CliError::invalid_arg(
                format!("codon_pos {} out of range (1..={})", codon_pos, total),
                None,
            ));
        }
        let s = (codon_pos - 1) * 3;
        let wt_c = String::from_utf8_lossy(&bytes[s..s + 3]).to_ascii_uppercase();
        let wt_a1 = crate::ko::mut_primer::codon_aa1(&wt_c);
        let wt_a3 = crate::ko::mut_primer::codon_aa3(&wt_c);
        let mut info = json!({
            "codon_pos": codon_pos,
            "wt_codon": wt_c,
            "wt_aa1": wt_a1.to_string(),
            "wt_aa3": wt_a3,
            "wt_property": crate::ko::mut_primer::aa_property_zh(wt_a1),
        });
        if let Some(tgt_raw) = arg_str(args, "target_aa") {
            let tgt_a1 = crate::ko::mut_primer::aa_token_to_aa1(&tgt_raw).ok_or_else(|| {
                CliError::invalid_arg(format!("Unknown target amino acid '{}'", tgt_raw), None)
            })?;
            let syn = crate::ko::mut_primer::codons_for_aa1(tgt_a1);
            let best = crate::ko::mut_primer::choose_best_codon_for_aa(&wt_c, tgt_a1);
            info["target_aa1"] = json!(tgt_a1.to_string());
            info["target_aa3"] = json!(crate::ko::mut_primer::aa_info_by_1(tgt_a1).map(|x| x.1).unwrap_or("?"));
            info["best_codon"] = json!(best.map(|(c, _)| c));
            info["base_changes"] = json!(best.map(|(_, d)| d));
            info["synonymous_codons"] = json!(syn);
        }
        payload["codon_info"] = info;
    }

    Ok(payload)
}

fn find_first_enzyme_cut0(doc: &PlasmidDoc, enzyme_name: &str) -> Result<usize, CliError> {
    let enz = select_enzymes_by_names(&[enzyme_name.to_string()])?;
    let res = analyze_restriction_sites(&doc.sequence, 1, &enz);
    res.hits
        .first()
        .and_then(|h| h.sites.first())
        .map(|s| s.pos_0based)
        .ok_or_else(|| {
            CliError::not_found(
                format!("Enzyme '{}' has no cut site on '{}'.", enzyme_name, doc.name),
                None,
            )
        })
}

pub fn handle_plasmid_dual_insert(args: &Value) -> Result<Value, CliError> {
    let (vec_doc, _) = load_plasmid_arg(args, "file", "seq", "Vector", true)?;
    let s1_name = arg_str(args, "site1_enzyme").unwrap_or_else(|| "Site1".to_string());
    let s2_name = arg_str(args, "site2_enzyme").unwrap_or_else(|| "Site2".to_string());
    let s1_cut0 = if let Some(p1) = args.get("site1_pos").and_then(|v| v.as_u64()) {
        (p1 as usize).saturating_sub(1)
    } else if let Some(nm) = arg_str(args, "site1_enzyme") {
        find_first_enzyme_cut0(&vec_doc, &nm)?
    } else {
        return Err(CliError::invalid_arg(
            "Provide --site1-enzyme or --site1-pos.",
            None,
        ));
    };
    let s2_cut0 = if let Some(p2) = args.get("site2_pos").and_then(|v| v.as_u64()) {
        (p2 as usize).saturating_sub(1)
    } else if let Some(nm) = arg_str(args, "site2_enzyme") {
        find_first_enzyme_cut0(&vec_doc, &nm)?
    } else {
        return Err(CliError::invalid_arg(
            "Provide --site2-enzyme or --site2-pos.",
            None,
        ));
    };

    let insert_raw = if let Some(s) = arg_str(args, "insert_seq") {
        s
    } else if let Some(fp) = arg_str(args, "insert_file") {
        let p = Path::new(&fp);
        load_plasmid_from_file(p)
            .map(|d| d.sequence)
            .or_else(|_| std::fs::read_to_string(p).map_err(|e| e.to_string()))
            .map_err(CliError::io)?
    } else {
        return Err(CliError::invalid_arg(
            "Provide --insert-seq or --insert-file.",
            None,
        ));
    };

    let insert_name = arg_str(args, "insert_name").unwrap_or_else(|| "Insert_GOI".to_string());
    let replace_shorter = arg_bool(args, "replace_shorter", true);
    let insert_revcomp = arg_bool(args, "insert_revcomp", false);
    let arm_len = arg_usize(args, "homology_arm_bp", 20);
    let target_tm = arg_f64(args, "target_tm_c", 60.0);
    let prefs = build_prefs(args);

    let res = crate::bio::cloning::insert_between_restriction_sites(
        &vec_doc,
        &s1_name,
        s1_cut0,
        &s2_name,
        s2_cut0,
        replace_shorter,
        &insert_name,
        &insert_raw,
        insert_revcomp,
        crate::model::plasmid::FeatureKind::Cds,
        arm_len,
        target_tm,
        &prefs,
    )
    .map_err(CliError::runtime)?;

    let out_path = arg_str(args, "out");
    if let Some(ref op) = out_path {
        save_plasmid_to_file(&res.recombinant_plasmid, Path::new(op)).map_err(CliError::io)?;
    }
    let svg_out = arg_str(args, "svg_out");
    if let Some(ref sp) = svg_out {
        let all_en = load_embedded_enzymes();
        let cuts = analyze_restriction_sites(&res.recombinant_plasmid.sequence, 1, &all_en);
        let svg = export_plasmid_svg(&res.recombinant_plasmid, Some(&cuts), 1, false);
        std::fs::write(sp, svg).map_err(|e| CliError::io(e.to_string()))?;
    }

    Ok(json!({
        "recombinant_plasmid": plasmid_summary_json(&res.recombinant_plasmid),
        "site1": { "enzyme": res.site1_enzyme, "pos_1based": res.site1_pos_1based },
        "site2": { "enzyme": res.site2_enzyme, "pos_1based": res.site2_pos_1based },
        "removed_vector_len": res.removed_vector_len,
        "retained_backbone_len": res.retained_backbone_len,
        "insert_len": res.insert_len,
        "insert_start_1based": res.insert_start_1based,
        "insert_end_1based": res.insert_end_1based,
        "left_junction_seq": res.left_junction_seq,
        "right_junction_seq": res.right_junction_seq,
        "insert_pair": res.insert_pair,
        "warnings": res.warnings,
        "out": out_path,
        "svg_out": svg_out,
    }))
}

pub fn handle_plasmid_pull_to_whiteboard(args: &Value) -> Result<Value, CliError> {
    let (doc, _) = load_plasmid_arg(args, "file", "seq", "Plasmid", true)?;
    let wb_file = req_str(args, "whiteboard_file")?;
    let revcomp = arg_bool(args, "revcomp", false);
    let to_md_note = arg_bool(args, "to_md_note", false);

    let (label, mut extracted, range_desc) = if let Some(fname) = arg_str(args, "feature_name") {
        let feat = doc
            .features
            .iter()
            .find(|f| f.name.eq_ignore_ascii_case(&fname))
            .ok_or_else(|| {
                CliError::not_found(format!("Feature '{}' not found on '{}'.", fname, doc.name), None)
            })?;
        (
            format!("{}_{}", doc.name, feat.name),
            doc.extract_feature_seq(feat),
            format!("{}..{}", feat.start_1based, feat.end_1based),
        )
    } else if let (Some(e1), Some(e2)) = (arg_str(args, "site1_enzyme"), arg_str(args, "site2_enzyme")) {
        let c1 = find_first_enzyme_cut0(&doc, &e1)? + 1;
        let c2 = find_first_enzyme_cut0(&doc, &e2)? + 1;
        (
            format!("{}_{}_{}", doc.name, e1, e2),
            doc.slice_circular_1based(c1, c2),
            format!("{}..{}", c1, c2),
        )
    } else if let (Some(s1), Some(e1)) = (
        args.get("start").and_then(|v| v.as_u64()),
        args.get("end").and_then(|v| v.as_u64()),
    ) {
        (
            format!("{}_{}_{}", doc.name, s1, e1),
            doc.slice_circular_1based(s1 as usize, e1 as usize),
            format!("{}..{}", s1, e1),
        )
    } else {
        return Err(CliError::invalid_arg(
            "Provide --start/--end, --feature-name, or --site1-enzyme/--site2-enzyme.",
            None,
        ));
    };

    if revcomp {
        extracted = reverse_complement(&extracted);
    }
    if extracted.is_empty() {
        return Err(CliError::runtime("Extracted sequence is empty."));
    }
    let card_title = arg_str(args, "card_title").unwrap_or(label);
    let note = format!(
        "Pulled from {} ({} bp, GC {:.1}%{})",
        doc.name,
        range_desc,
        gc_percent(&extracted),
        if revcomp { ", revcomp" } else { "" }
    );
    let wb_path = Path::new(&wb_file);

    if to_md_note {
        let mut raw = if wb_path.exists() {
            std::fs::read_to_string(wb_path).map_err(|e| CliError::io(e.to_string()))?
        } else {
            String::new()
        };
        raw.push_str(&format!("\n\n### {}\n\n{}\n\n```dna\n{}\n```\n", card_title, note, extracted));
        std::fs::write(wb_path, raw).map_err(|e| CliError::io(e.to_string()))?;
        return Ok(json!({
            "whiteboard_file": wb_file,
            "mode": "markdown_note",
            "title": card_title,
            "range": range_desc,
            "length_bp": extracted.len(),
            "gc_percent": round2(gc_percent(&extracted)),
            "sequence": extracted,
        }));
    }

    let mut wb_doc = if wb_path.exists() {
        WhiteboardDoc::load_from_file(wb_path).map_err(CliError::io)?
    } else {
        WhiteboardDoc::empty(
            wb_path
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("Whiteboard"),
        )
    };
    let y = wb_doc
        .cards
        .iter()
        .map(|c| c.y + c.height)
        .fold(40.0_f32, f32::max)
        + if wb_doc.cards.is_empty() { 0.0 } else { 36.0 };
    let cid = wb_doc.alloc_card_id();
    let mut card = WhiteboardCard::new(cid.clone(), CardKind::Sequence, card_title.clone(), 40.0, y);
    card.color_tag = CardColor::Green;
    card.sequence = extracted.clone();
    card.annotation = CardAnnotation {
        purpose: note.clone(),
        annealing_temp: String::new(),
        mutation_note: String::new(),
    };
    card.body = note;
    wb_doc.cards.push(card);
    wb_doc.save_to_file(wb_path).map_err(CliError::io)?;

    Ok(json!({
        "whiteboard_file": wb_file,
        "mode": "card_canvas",
        "card_id": cid,
        "title": card_title,
        "range": range_desc,
        "length_bp": extracted.len(),
        "gc_percent": round2(gc_percent(&extracted)),
        "sequence": extracted,
    }))
}

pub fn handle_whiteboard_search(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let query = req_str(args, "query")?;
    let max_mm = arg_usize(args, "max_mismatches", 0).min(5);
    let search_rc = arg_bool(args, "search_rc", true);
    let p = Path::new(&file);
    if !p.exists() {
        return Err(CliError::not_found(format!("File not found: '{}'", file), None));
    }
    let raw = std::fs::read_to_string(p).map_err(|e| CliError::io(e.to_string()))?;
    if is_card_whiteboard_markdown(&raw) {
        let doc = WhiteboardDoc::from_markdown(&raw);
        let matches =
            crate::model::whiteboard::search_whiteboard_cards(&doc, &query, max_mm, search_rc);
        let total_hits: usize = matches.iter().map(|m| m.hits.len()).sum();
        let list: Vec<Value> = matches
            .into_iter()
            .map(|m| {
                json!({
                    "card_id": m.card_id,
                    "card_title": m.card_title,
                    "card_kind": m.card_kind.as_str(),
                    "seq_len": m.seq_len,
                    "hits": m.hits,
                })
            })
            .collect();
        Ok(json!({
            "file": file,
            "mode": "card_canvas",
            "query": sanitize_dna(&query),
            "max_mismatches": max_mm,
            "search_rc": search_rc,
            "match_count": list.len(),
            "total_hits": total_hits,
            "matches": list,
        }))
    } else {
        let matches =
            crate::model::whiteboard::search_markdown_dna_blocks(&raw, &query, max_mm, search_rc);
        let total_hits: usize = matches.iter().map(|m| m.hits.len()).sum();
        let list: Vec<Value> = matches
            .into_iter()
            .map(|m| {
                json!({
                    "block_idx": m.block_idx,
                    "label": m.label,
                    "seq_len": m.seq_len,
                    "hits": m.hits,
                })
            })
            .collect();
        Ok(json!({
            "file": file,
            "mode": "markdown_note",
            "query": sanitize_dna(&query),
            "max_mismatches": max_mm,
            "search_rc": search_rc,
            "match_count": list.len(),
            "total_hits": total_hits,
            "matches": list,
        }))
    }
}

pub fn handle_db_export_whiteboard(args: &Value) -> Result<Value, CliError> {
    let file = req_str(args, "file")?;
    let (store, db_path) = load_db_store(args)?;
    let set_idx = if let Some(sname) = arg_str(args, "set") {
        store
            .sets
            .iter()
            .position(|s| s.name.eq_ignore_ascii_case(&sname))
            .ok_or_else(|| CliError::not_found(format!("DB set '{}' not found.", sname), None))?
    } else {
        store.active_idx.min(store.sets.len().saturating_sub(1))
    };
    let set = &store.sets[set_idx];
    let filter_names = parse_string_list_arg(args, "names");

    let wb_path = Path::new(&file);
    let mut doc = if wb_path.exists() {
        WhiteboardDoc::load_from_file(wb_path).map_err(CliError::io)?
    } else {
        WhiteboardDoc::empty(
            wb_path
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("Whiteboard"),
        )
    };

    let base_y = doc
        .cards
        .iter()
        .map(|c| c.y + c.height)
        .fold(40.0_f32, f32::max)
        + if doc.cards.is_empty() { 0.0 } else { 40.0 };
    let tm_params = OligoTmParams::default();
    let mut added = 0usize;
    let mut skipped = 0usize;
    let mut exported = Vec::new();

    for p in &set.primers {
        if !filter_names.is_empty()
            && !filter_names.iter().any(|n| n.eq_ignore_ascii_case(&p.name))
        {
            continue;
        }
        let dup = doc.cards.iter().any(|c| {
            c.kind == CardKind::Primer
                && c.title.eq_ignore_ascii_case(&p.name)
                && c.sequence.eq_ignore_ascii_case(&p.sequence)
        });
        if dup {
            skipped += 1;
            continue;
        }
        let col = added % 3;
        let row = added / 3;
        let id = doc.alloc_card_id();
        let tm_r = calc_oligo_tm(&p.sequence, &tm_params);
        let mut card = WhiteboardCard::new(
            id.clone(),
            CardKind::Primer,
            p.name.clone(),
            40.0 + col as f32 * 360.0,
            base_y + row as f32 * 255.0,
        );
        card.strand = Some(p.strand);
        card.color_tag = if p.strand == PrimerStrand::Sense {
            CardColor::Blue
        } else {
            CardColor::Purple
        };
        card.sequence = p.sequence.clone();
        card.annotation = CardAnnotation {
            purpose: if p.notes.trim().is_empty() {
                format!("From DB: {}", set.name)
            } else {
                p.notes.clone()
            },
            annealing_temp: format!("{:.1} °C", tm_r.thermo_tm),
            mutation_note: String::new(),
        };
        card.body = format!(
            "DB: {} | {} nt | GC {:.1}% | Tm {:.1}°C",
            set.name,
            p.sequence.len(),
            tm_r.gc_pct,
            tm_r.thermo_tm
        );
        exported.push(json!({ "card_id": id, "name": p.name }));
        doc.cards.push(card);
        added += 1;
    }

    doc.save_to_file(wb_path).map_err(CliError::io)?;
    Ok(json!({
        "file": file,
        "db_file": db_path.display().to_string(),
        "set": set.name,
        "added": added,
        "skipped": skipped,
        "exported": exported,
    }))
}

pub fn handle_genome_extract(args: &Value) -> Result<Value, CliError> {
    let app_dir = crate::ko::discover_app_dir();
    let fa = arg_str(args, "fasta")
        .map(PathBuf::from)
        .unwrap_or_else(|| app_dir.join("data").join("genome.fa.gz"));
    let ann = arg_str(args, "ann")
        .map(PathBuf::from)
        .unwrap_or_else(|| app_dir.join("data").join("ann.gff3.gz"));
    let flank_up = arg_usize(args, "flank_up", 0) as i64;
    let flank_down = arg_usize(args, "flank_down", 0) as i64;
    let revcomp = arg_bool(args, "revcomp", false);

    if !fa.exists() {
        return Err(CliError::not_found(format!("FASTA not found: '{}'", fa.display()), None));
    }
    let ds = if ann.exists() {
        crate::ko::genome::GenomeDataset::load(&fa, &ann)
            .map_err(|e| CliError::io(e.to_string()))?
    } else {
        return Err(CliError::not_found(
            format!("Annotation file not found: '{}'", ann.display()),
            Some("Provide --ann <path.gff3/.gtf>."),
        ));
    };

    let (chrom, raw_start, raw_end, resolved_gene) = if let Some(g_raw) = arg_str(args, "gene") {
        let gid = ds
            .resolve(&g_raw)
            .ok_or_else(|| CliError::not_found(format!("Gene '{}' not found.", g_raw), None))?;
        let g = &ds.genes[&gid];
        (g.seqid.clone(), g.start, g.end, Some(gid))
    } else {
        let ch = req_str(args, "chrom")?;
        let s = args
            .get("start")
            .and_then(|v| v.as_i64())
            .ok_or_else(|| CliError::invalid_arg("Provide --start (1-based).", None))?;
        let e = args
            .get("end")
            .and_then(|v| v.as_i64())
            .ok_or_else(|| CliError::invalid_arg("Provide --end (1-based).", None))?;
        (ch, s, e, None)
    };

    let bytes = ds.seqs.get(&chrom).ok_or_else(|| {
        CliError::not_found(format!("Chromosome '{}' not found in FASTA.", chrom), None)
    })?;
    let total = bytes.len() as i64;
    let s1 = (raw_start.min(raw_end) - flank_up).clamp(1, total);
    let e1 = (raw_start.max(raw_end) + flank_down).clamp(s1, total);
    let mut seq = String::from_utf8_lossy(&bytes[(s1 - 1) as usize..e1 as usize]).to_ascii_uppercase();
    if revcomp {
        seq = reverse_complement(&seq);
    }

    let include_md = arg_bool(args, "include_md", false);
    let md_out_arg = arg_str(args, "md_out");
    let mut md_out: Option<String> = None;
    let mut interactive_md: Option<String> = None;
    if include_md || md_out_arg.is_some() {
        let mut features = Vec::new();
        if let Some(ref gid) = resolved_gene {
            if let Some(g) = ds.genes.get(gid) {
                features.push(crate::model::primer_map::MapFeature {
                    name: g.id.clone(),
                    kind: "gene".to_string(),
                    start_1: g.start.max(1) as usize,
                    end_1: g.end.max(g.start).max(1) as usize,
                    strand: g.strand,
                    color: Some("#16a34a".to_string()),
                    note: "Extracted target gene".to_string(),
                });
                if let Some(exons) = g.exon_sets.first() {
                    for (ei, &(es, ee)) in exons.iter().enumerate() {
                        features.push(crate::model::primer_map::MapFeature {
                            name: format!("{} Exon {}", g.id, ei + 1),
                            kind: "exon".to_string(),
                            start_1: es.max(1) as usize,
                            end_1: ee.max(es).max(1) as usize,
                            strand: g.strand,
                            color: Some("#059669".to_string()),
                            note: String::new(),
                        });
                    }
                }
            }
        }
        let fwd_seq = String::from_utf8_lossy(&bytes[(s1 - 1) as usize..e1 as usize])
            .to_ascii_uppercase();
        let capped = if fwd_seq.len() > crate::model::primer_map::MAX_EMBEDDED_REF_BP {
            fwd_seq[..crate::model::primer_map::MAX_EMBEDDED_REF_BP].to_string()
        } else {
            fwd_seq
        };
        let spec = crate::model::primer_map::PrimerMapSpec {
            title: resolved_gene
                .as_deref()
                .map(|g| format!("Genome Extract: {g} ({chrom}:{s1}..{e1})"))
                .unwrap_or_else(|| format!("Genome Extract: {chrom}:{s1}..{e1}")),
            subtitle: format!("{} bp extracted (flanks -{flank_up}/+{flank_down})", seq.len()),
            kind: "browser".to_string(),
            chrom: chrom.clone(),
            start_1: s1.max(1) as usize,
            end_1: e1.max(s1).max(1) as usize,
            strand: if revcomp { '-' } else { '+' },
            ref_seq: capped,
            warnings: Vec::new(),
            features,
            primers: Vec::new(),
            amplicons: Vec::new(),
        };
        let md = spec.to_markdown();
        if let Some(path) = md_out_arg {
            std::fs::write(&path, &md)
                .map_err(|e| CliError::io(format!("Failed writing md_out {}: {}", path, e)))?;
            md_out = Some(path);
        }
        if include_md {
            interactive_md = Some(md);
        }
    }

    Ok(json!({
        "chrom": chrom,
        "gene": resolved_gene,
        "start_1based": s1,
        "end_1based": e1,
        "revcomp": revcomp,
        "length_bp": seq.len(),
        "gc_percent": round2(gc_percent(&seq)),
        "sequence": seq,
        "md_out": md_out,
        "interactive_md": interactive_md,
    }))
}

pub fn handle_trace_align(args: &Value) -> Result<Value, CliError> {
    let ab1_file = req_str(args, "ab1_file")?;
    let het_ratio = arg_f64(args, "het_ratio", 0.35) as f32;
    let frame = args.get("frame").and_then(|v| v.as_u64()).map(|n| n as usize);

    let ref_seq = if let Some(s) = arg_str(args, "ref_seq") {
        sanitize_dna(&s)
    } else if let Some(rf) = arg_str(args, "ref_file") {
        let p = Path::new(&rf);
        load_plasmid_from_file(p)
            .map(|d| d.sequence)
            .or_else(|_| std::fs::read_to_string(p).map(|t| sanitize_dna(&t)).map_err(|e| e.to_string()))
            .map_err(CliError::io)?
    } else {
        return Err(CliError::invalid_arg(
            "Provide --ref-seq or --ref-file.",
            None,
        ));
    };

    let track = crate::genome_browser::parsers::load_ab1(Path::new(&ab1_file), 1)
        .map_err(CliError::io)?;
    let trace = match track.data {
        crate::genome_browser::TrackData::Ab1(t) => t,
        _ => return Err(CliError::runtime("Loaded file is not an AB1 chromatogram.")),
    };

    let tables = load_embedded_codon_tables();
    let aln = crate::bio::trace_align::align_ab1_to_reference(
        1,
        &trace,
        &ref_seq,
        het_ratio,
        frame,
        &tables[0],
    )
    .map_err(CliError::runtime)?;

    let diffs: Vec<Value> = aln
        .diffs
        .iter()
        .map(|d| {
            json!({
                "kind": d.kind.code(),
                "ref_pos_1": d.ref_pos_1,
                "read_pos_1": d.read_pos_1,
                "ref_base": d.ref_base,
                "read_base": d.read_base,
                "quality": d.quality,
                "het_secondary": d.het_secondary.map(|(b, r)| json!({ "base": b.to_string(), "ratio": round2(r as f64) })),
                "aa_change": d.aa_change,
            })
        })
        .collect();

    Ok(json!({
        "ab1_file": ab1_file,
        "trace_name": aln.name,
        "is_reverse": aln.is_reverse,
        "ref_start_1based": aln.ref_start_1,
        "ref_end_1based": aln.ref_end_1,
        "aligned_len": aln.aligned_len,
        "matches": aln.matches,
        "identity_pct": round2(aln.identity_pct as f64),
        "avg_quality": round2(aln.avg_quality as f64),
        "diff_count": diffs.len(),
        "het_peak_count": aln.het_peaks.len(),
        "diffs": diffs,
    }))
}


