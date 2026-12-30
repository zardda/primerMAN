pub mod handlers;
pub mod schema;

use serde::{Deserialize, Serialize};
use serde_json::{json, Map, Value};
use std::io::{self, BufRead, Read, Write};

pub const CLI_SCHEMA_VERSION: &str = "1.0";

pub const EXIT_OK: i32 = 0;
pub const EXIT_RUNTIME_ERR: i32 = 1;
pub const EXIT_INVALID_ARG: i32 = 2;
pub const EXIT_IO_ERR: i32 = 3;
pub const EXIT_NOT_FOUND: i32 = 4;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    Json,
    Compact,
    Text,
    Markdown,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CliError {
    pub code: String,
    pub message: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub hint: Option<String>,
    #[serde(skip)]
    pub exit_code: i32,
}

impl CliError {
    pub fn invalid_arg(msg: impl Into<String>, hint: Option<&str>) -> Self {
        Self {
            code: "INVALID_ARGUMENT".to_string(),
            message: msg.into(),
            hint: hint.map(|s| s.to_string()),
            exit_code: EXIT_INVALID_ARG,
        }
    }

    pub fn io(msg: impl Into<String>) -> Self {
        Self {
            code: "IO_ERROR".to_string(),
            message: msg.into(),
            hint: None,
            exit_code: EXIT_IO_ERR,
        }
    }

    pub fn not_found(msg: impl Into<String>, hint: Option<&str>) -> Self {
        Self {
            code: "NOT_FOUND".to_string(),
            message: msg.into(),
            hint: hint.map(|s| s.to_string()),
            exit_code: EXIT_NOT_FOUND,
        }
    }

    pub fn runtime(msg: impl Into<String>) -> Self {
        Self {
            code: "RUNTIME_ERROR".to_string(),
            message: msg.into(),
            hint: None,
            exit_code: EXIT_RUNTIME_ERR,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CliEnvelope {
    pub ok: bool,
    pub schema_version: String,
    pub command: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub data: Option<Value>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error: Option<CliError>,
}

impl CliEnvelope {
    pub fn ok(command: impl Into<String>, data: Value) -> Self {
        Self {
            ok: true,
            schema_version: CLI_SCHEMA_VERSION.to_string(),
            command: command.into(),
            data: Some(data),
            error: None,
        }
    }

    pub fn err(command: impl Into<String>, err: CliError) -> Self {
        Self {
            ok: false,
            schema_version: CLI_SCHEMA_VERSION.to_string(),
            command: command.into(),
            data: None,
            error: Some(err),
        }
    }

    pub fn exit_code(&self) -> i32 {
        if self.ok {
            EXIT_OK
        } else {
            self.error
                .as_ref()
                .map(|e| e.exit_code)
                .unwrap_or(EXIT_RUNTIME_ERR)
        }
    }
}

#[derive(Debug, Clone)]
pub struct CliOutcome {
    pub envelope: CliEnvelope,
    pub format: OutputFormat,
    pub exit_code: i32,
}

impl CliOutcome {
    pub fn render(&self) -> String {
        match self.format {
            OutputFormat::Json => {
                serde_json::to_string_pretty(&self.envelope).unwrap_or_else(|_| "{}".to_string())
            }
            OutputFormat::Compact => {
                serde_json::to_string(&self.envelope).unwrap_or_else(|_| "{}".to_string())
            }
            OutputFormat::Text => render_text_summary(&self.envelope),
            OutputFormat::Markdown => {
                if self.envelope.ok {
                    if let Some(md) = self
                        .envelope
                        .data
                        .as_ref()
                        .and_then(|d| d.get("interactive_md"))
                        .and_then(|v| v.as_str())
                    {
                        return md.to_string();
                    }
                }
                render_text_summary(&self.envelope)
            }
        }
    }
}

/// Entry point for `primerman-cli` and headless CLI invocations of `primerMAN`.
pub fn run_cli_from_env() -> i32 {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().map(|s| s.as_str()) == Some("mcp") {
        return run_mcp_stdio_server();
    }
    if args.first().map(|s| s.as_str()) == Some("batch") {
        return run_batch_cli(&args[1..]);
    }
    let outcome = run_cli(&args);
    println!("{}", outcome.render());
    outcome.exit_code
}

/// Pure programmatic CLI invocation (zero process spawning; ideal for tests and embeddings).
pub fn run_cli(args: &[String]) -> CliOutcome {
    let mut format = OutputFormat::Json;
    let mut positional: Vec<String> = Vec::new();
    let mut flags: Map<String, Value> = Map::new();
    let mut json_override: Option<String> = None;
    let mut json_file: Option<String> = None;
    let mut show_help = false;
    let mut show_version = false;

    let mut i = 0usize;
    while i < args.len() {
        let tok = &args[i];
        if tok == "-h" || tok == "--help" {
            show_help = true;
            i += 1;
            continue;
        }
        if tok == "-V" || tok == "--version" {
            show_version = true;
            i += 1;
            continue;
        }
        if tok == "--compact" {
            format = OutputFormat::Compact;
            i += 1;
            continue;
        }
        if let Some(rest) = tok.strip_prefix("--") {
            let (raw_key, explicit_val) = match rest.split_once('=') {
                Some((k, v)) => (k, Some(v.to_string())),
                None => (rest, None),
            };
            let key = raw_key.replace('-', "_");
            if key == "format" {
                let val = if let Some(v) = explicit_val {
                    v
                } else if i + 1 < args.len() {
                    i += 1;
                    args[i].clone()
                } else {
                    return CliOutcome {
                        envelope: CliEnvelope::err(
                            "cli",
                            CliError::invalid_arg(
                                "Missing value for --format",
                                Some("Use --format json | compact | text"),
                            ),
                        ),
                        format,
                        exit_code: EXIT_INVALID_ARG,
                    };
                };
                match val.to_ascii_lowercase().as_str() {
                    "json" | "pretty" => format = OutputFormat::Json,
                    "compact" | "jsonl" => format = OutputFormat::Compact,
                    "text" | "human" => format = OutputFormat::Text,
                    "md" | "markdown" => format = OutputFormat::Markdown,
                    // Allow `--format openai|mcp` to pass through to `schema` subcommand
                    "openai" | "mcp" => {
                        flags.insert("schema_format".to_string(), Value::String(val));
                    }
                    other => {
                        return CliOutcome {
                            envelope: CliEnvelope::err(
                                "cli",
                                CliError::invalid_arg(
                                    format!("Unsupported --format '{}'", other),
                                    Some("Use json, compact, text, md (or openai/mcp for `schema`)."),
                                ),
                            ),
                            format,
                            exit_code: EXIT_INVALID_ARG,
                        };
                    }
                }
                i += 1;
                continue;
            }
            if key == "json" {
                let val = if let Some(v) = explicit_val {
                    v
                } else if i + 1 < args.len() {
                    i += 1;
                    args[i].clone()
                } else {
                    return CliOutcome {
                        envelope: CliEnvelope::err(
                            "cli",
                            CliError::invalid_arg("Missing JSON payload after --json", None),
                        ),
                        format,
                        exit_code: EXIT_INVALID_ARG,
                    };
                };
                json_override = Some(val);
                i += 1;
                continue;
            }
            if key == "json_file" {
                let val = if let Some(v) = explicit_val {
                    v
                } else if i + 1 < args.len() {
                    i += 1;
                    args[i].clone()
                } else {
                    return CliOutcome {
                        envelope: CliEnvelope::err(
                            "cli",
                            CliError::invalid_arg("Missing path after --json-file", None),
                        ),
                        format,
                        exit_code: EXIT_INVALID_ARG,
                    };
                };
                json_file = Some(val);
                i += 1;
                continue;
            }

            // General flag parsing: boolean if no following value or next token starts with "--"
            let val = if let Some(v) = explicit_val {
                parse_cli_scalar(&v)
            } else if i + 1 < args.len() && !looks_like_flag(&args[i + 1]) {
                i += 1;
                parse_cli_scalar(&args[i])
            } else {
                Value::Bool(true)
            };
            flags.insert(key, val);
            i += 1;
            continue;
        }
        positional.push(tok.clone());
        i += 1;
    }

    if show_version {
        let env = CliEnvelope::ok(
            "version",
            json!({
                "name": "primerMAN",
                "binary": "primerman-cli",
                "version": env!("CARGO_PKG_VERSION"),
                "schema_version": CLI_SCHEMA_VERSION,
                "modes": ["cli", "batch", "mcp"]
            }),
        );
        return CliOutcome {
            exit_code: env.exit_code(),
            envelope: env,
            format,
        };
    }

    if show_help || positional.is_empty() {
        let env = CliEnvelope::ok("help", build_help_payload(&positional));
        return CliOutcome {
            exit_code: env.exit_code(),
            envelope: env,
            format,
        };
    }

    // Merge optional --json / --json-file payload into flags (CLI flags take precedence if both supplied)
    let mut merged = Map::new();
    if let Some(jf) = json_file {
        let text = match std::fs::read_to_string(&jf) {
            Ok(t) => t,
            Err(e) => {
                let env = CliEnvelope::err(
                    positional.join("."),
                    CliError::io(format!("Failed to read --json-file '{}': {}", jf, e)),
                );
                return CliOutcome {
                    exit_code: env.exit_code(),
                    envelope: env,
                    format,
                };
            }
        };
        match serde_json::from_str::<Value>(&text) {
            Ok(Value::Object(obj)) => {
                for (k, v) in obj {
                    merged.insert(k.replace('-', "_"), v);
                }
            }
            Ok(_) => {
                let env = CliEnvelope::err(
                    positional.join("."),
                    CliError::invalid_arg("--json-file must contain a JSON object", None),
                );
                return CliOutcome {
                    exit_code: env.exit_code(),
                    envelope: env,
                    format,
                };
            }
            Err(e) => {
                let env = CliEnvelope::err(
                    positional.join("."),
                    CliError::invalid_arg(format!("Invalid JSON in --json-file: {}", e), None),
                );
                return CliOutcome {
                    exit_code: env.exit_code(),
                    envelope: env,
                    format,
                };
            }
        }
    }
    if let Some(raw_json) = json_override {
        match serde_json::from_str::<Value>(&raw_json) {
            Ok(Value::Object(obj)) => {
                for (k, v) in obj {
                    merged.insert(k.replace('-', "_"), v);
                }
            }
            Ok(_) => {
                let env = CliEnvelope::err(
                    positional.join("."),
                    CliError::invalid_arg("--json must be a JSON object", None),
                );
                return CliOutcome {
                    exit_code: env.exit_code(),
                    envelope: env,
                    format,
                };
            }
            Err(e) => {
                let env = CliEnvelope::err(
                    positional.join("."),
                    CliError::invalid_arg(format!("Invalid JSON in --json: {}", e), None),
                );
                return CliOutcome {
                    exit_code: env.exit_code(),
                    envelope: env,
                    format,
                };
            }
        }
    }
    for (k, v) in flags {
        merged.insert(k, v);
    }
    if format == OutputFormat::Markdown {
        merged.entry("include_md".to_string()).or_insert(Value::Bool(true));
    }

    // Resolve command name: supports `schema`, `primer tm`, `primer_tm`, or `primer.tm`
    let (tool_name, extra_pos) = resolve_command_name(&positional);
    if !extra_pos.is_empty() && !merged.contains_key("seq") && !merged.contains_key("file") {
        // Allow convenient single positional argument (file for whiteboard/md/plasmid/clone, seq otherwise)
        if tool_name.starts_with("whiteboard_")
            || tool_name.starts_with("md_")
            || tool_name.starts_with("plasmid_")
            || tool_name.starts_with("clone_")
        {
            merged.insert("file".to_string(), Value::String(extra_pos[0].clone()));
        } else {
            merged.insert("seq".to_string(), Value::String(extra_pos[0].clone()));
        }
    }

    let env = dispatch_tool(&tool_name, &Value::Object(merged));
    CliOutcome {
        exit_code: env.exit_code(),
        envelope: env,
        format,
    }
}

/// Direct JSON tool dispatcher used by CLI, NDJSON `batch`, and `mcp` JSON-RPC server.
pub fn dispatch_tool(tool_name: &str, args: &Value) -> CliEnvelope {
    let norm = tool_name.trim().replace(['.', '-'], "_").to_ascii_lowercase();
    let res = match norm.as_str() {
        "schema" => handlers::handle_schema(args),
        "seq_transform" => handlers::handle_seq_transform(args),
        "seq_info" => handlers::handle_seq_info(args),
        "seq_translate" => handlers::handle_seq_translate(args),
        "seq_extract" => handlers::handle_seq_extract(args),
        "primer_tm" | "oligo_tm" => handlers::handle_primer_tm(args),
        "primer_fold" | "oligo_fold" => handlers::handle_primer_fold(args),
        "primer_dimer" | "oligo_dimer" => handlers::handle_primer_dimer(args),
        "primer_analyze" => handlers::handle_primer_analyze(args),
        "primer_search" => handlers::handle_primer_search(args),
        "scan_enzymes" => handlers::handle_scan_enzymes(args),
        "scan_motifs" => handlers::handle_scan_motifs(args),
        "whiteboard_inspect" => handlers::handle_whiteboard_inspect(args),
        "whiteboard_create" => handlers::handle_whiteboard_create(args),
        "whiteboard_add_card" => handlers::handle_whiteboard_add_card(args),
        "whiteboard_update_card" => handlers::handle_whiteboard_update_card(args),
        "whiteboard_transform_card" => handlers::handle_whiteboard_transform_card(args),
        "whiteboard_remove_card" => handlers::handle_whiteboard_remove_card(args),
        "whiteboard_link" => handlers::handle_whiteboard_link(args),
        "whiteboard_unlink" => handlers::handle_whiteboard_unlink(args),
        "whiteboard_layout" => handlers::handle_whiteboard_layout(args),
        "whiteboard_audit" => handlers::handle_whiteboard_audit(args),
        "whiteboard_search" => handlers::handle_whiteboard_search(args),
        "db_list" => handlers::handle_db_list(args),
        "db_add" => handlers::handle_db_add(args),
        "db_remove" => handlers::handle_db_remove(args),
        "db_import_whiteboard" => handlers::handle_db_import_whiteboard(args),
        "db_export_whiteboard" => handlers::handle_db_export_whiteboard(args),
        "md_inspect" => handlers::handle_md_inspect(args),
        "md_annotate" => handlers::handle_md_annotate(args),
        "md_insert_rc" => handlers::handle_md_insert_rc(args),
        "plasmid_inspect" => handlers::handle_plasmid_inspect(args),
        "plasmid_annotate" => handlers::handle_plasmid_annotate(args),
        "plasmid_convert" => handlers::handle_plasmid_convert(args),
        "plasmid_dual_insert" => handlers::handle_plasmid_dual_insert(args),
        "plasmid_pull_to_whiteboard" | "plasmid_pull_whiteboard" => {
            handlers::handle_plasmid_pull_to_whiteboard(args)
        }
        "clone_digest_gel" => handlers::handle_clone_digest_gel(args),
        "clone_ligate" => handlers::handle_clone_ligate(args),
        "clone_golden_gate" => handlers::handle_clone_golden_gate(args),
        "clone_gibson" => handlers::handle_clone_gibson(args),
        "clone_gateway" => handlers::handle_clone_gateway(args),
        "ko_design" => handlers::handle_ko_design(args),
        "mut_design" => handlers::handle_mut_design(args),
        "mut_preview_cds" => handlers::handle_mut_preview_cds(args),
        "genome_extract" => handlers::handle_genome_extract(args),
        "trace_align" => handlers::handle_trace_align(args),
        _ => Err(CliError::invalid_arg(
            format!("Unknown command/tool '{}'", tool_name),
            Some("Run `primerman-cli schema` to list all available AI-callable commands."),
        )),
    };

    match res {
        Ok(data) => CliEnvelope::ok(norm, data),
        Err(err) => CliEnvelope::err(norm, err),
    }
}

/// Process newline-delimited JSON (NDJSON) requests for high-throughput AI batch pipelines.
/// Each input line is either:
/// - `{"id": "1", "command": "primer_tm", "args": {"seq": "ATG..."}}`
/// - `{"id": "2", "argv": ["primer", "tm", "--seq", "ATG..."]}`
pub fn process_batch_ndjson(input: &str) -> Vec<Value> {
    let mut outputs = Vec::new();
    for (idx, raw_line) in input.lines().enumerate() {
        let line = raw_line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let parsed: Result<Value, _> = serde_json::from_str(line);
        match parsed {
            Ok(Value::Object(obj)) => {
                let req_id = obj
                    .get("id")
                    .cloned()
                    .unwrap_or_else(|| Value::Number((idx + 1).into()));
                let env = if let Some(Value::Array(argv_vals)) = obj.get("argv") {
                    let argv: Vec<String> = argv_vals
                        .iter()
                        .filter_map(|v| v.as_str().map(|s| s.to_string()))
                        .collect();
                    run_cli(&argv).envelope
                } else if let Some(cmd) = obj
                    .get("command")
                    .or_else(|| obj.get("tool"))
                    .and_then(|v| v.as_str())
                {
                    let args_val = obj
                        .get("args")
                        .or_else(|| obj.get("arguments"))
                        .cloned()
                        .unwrap_or_else(|| Value::Object(Map::new()));
                    dispatch_tool(cmd, &args_val)
                } else {
                    CliEnvelope::err(
                        "batch",
                        CliError::invalid_arg(
                            "Batch request must include `command` (or `tool`) or `argv`.",
                            None,
                        ),
                    )
                };
                outputs.push(json!({
                    "id": req_id,
                    "ok": env.ok,
                    "command": env.command,
                    "data": env.data,
                    "error": env.error,
                }));
            }
            Ok(_) => {
                outputs.push(json!({
                    "id": idx + 1,
                    "ok": false,
                    "command": "batch",
                    "error": CliError::invalid_arg("Each NDJSON line must be a JSON object", None),
                }));
            }
            Err(e) => {
                outputs.push(json!({
                    "id": idx + 1,
                    "ok": false,
                    "command": "batch",
                    "error": CliError::invalid_arg(format!("Invalid JSON on line {}: {}", idx + 1, e), None),
                }));
            }
        }
    }
    outputs
}

fn run_batch_cli(rest: &[String]) -> i32 {
    let mut input_file: Option<String> = None;
    let mut i = 0usize;
    while i < rest.len() {
        if rest[i] == "--input" && i + 1 < rest.len() {
            input_file = Some(rest[i + 1].clone());
            i += 2;
        } else if let Some(p) = rest[i].strip_prefix("--input=") {
            input_file = Some(p.to_string());
            i += 1;
        } else {
            i += 1;
        }
    }

    let raw = if let Some(path) = input_file {
        match std::fs::read_to_string(&path) {
            Ok(s) => s,
            Err(e) => {
                let env = CliEnvelope::err(
                    "batch",
                    CliError::io(format!("Failed to read batch input '{}': {}", path, e)),
                );
                println!("{}", serde_json::to_string(&env).unwrap_or_default());
                return EXIT_IO_ERR;
            }
        }
    } else {
        let mut buf = String::new();
        if let Err(e) = io::stdin().read_to_string(&mut buf) {
            let env = CliEnvelope::err("batch", CliError::io(format!("stdin read failed: {}", e)));
            println!("{}", serde_json::to_string(&env).unwrap_or_default());
            return EXIT_IO_ERR;
        }
        buf
    };

    let mut any_err = false;
    let stdout = io::stdout();
    let mut out = stdout.lock();
    for item in process_batch_ndjson(&raw) {
        if item.get("ok").and_then(|v| v.as_bool()) == Some(false) {
            any_err = true;
        }
        let _ = writeln!(out, "{}", serde_json::to_string(&item).unwrap_or_default());
    }
    if any_err {
        EXIT_RUNTIME_ERR
    } else {
        EXIT_OK
    }
}

/// Handle a single MCP (Model Context Protocol) JSON-RPC 2.0 message line.
/// Returns `None` for notifications that require no reply.
pub fn handle_mcp_jsonrpc_message(msg: &Value) -> Option<Value> {
    let method = msg.get("method").and_then(|v| v.as_str()).unwrap_or("");
    let id = msg.get("id").cloned();

    // JSON-RPC notifications have no `id`
    if method.starts_with("notifications/") || id.is_none() {
        return None;
    }
    let id_val = id.unwrap();

    match method {
        "initialize" => Some(json!({
            "jsonrpc": "2.0",
            "id": id_val,
            "result": {
                "protocolVersion": "2024-11-05",
                "capabilities": {
                    "tools": {}
                },
                "serverInfo": {
                    "name": "primerMAN",
                    "version": env!("CARGO_PKG_VERSION")
                }
            }
        })),
        "ping" => Some(json!({
            "jsonrpc": "2.0",
            "id": id_val,
            "result": {}
        })),
        "tools/list" => Some(json!({
            "jsonrpc": "2.0",
            "id": id_val,
            "result": {
                "tools": schema::mcp_tools_list()
            }
        })),
        "tools/call" => {
            let params = msg.get("params").cloned().unwrap_or(Value::Null);
            let name = params
                .get("name")
                .and_then(|v| v.as_str())
                .unwrap_or("");
            let args = params
                .get("arguments")
                .cloned()
                .unwrap_or_else(|| Value::Object(Map::new()));
            let env = dispatch_tool(name, &args);
            let text = serde_json::to_string_pretty(&env).unwrap_or_else(|_| "{}".to_string());
            Some(json!({
                "jsonrpc": "2.0",
                "id": id_val,
                "result": {
                    "content": [{
                        "type": "text",
                        "text": text
                    }],
                    "isError": !env.ok
                }
            }))
        }
        other => Some(json!({
            "jsonrpc": "2.0",
            "id": id_val,
            "error": {
                "code": -32601,
                "message": format!("Method not found: {}", other)
            }
        })),
    }
}

/// Built-in zero-dependency MCP stdio server (line-delimited JSON-RPC 2.0).
fn run_mcp_stdio_server() -> i32 {
    let stdin = io::stdin();
    let stdout = io::stdout();
    let mut out = stdout.lock();

    for line_res in stdin.lock().lines() {
        let Ok(line) = line_res else {
            break;
        };
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        match serde_json::from_str::<Value>(trimmed) {
            Ok(msg) => {
                if let Some(reply) = handle_mcp_jsonrpc_message(&msg) {
                    if writeln!(out, "{}", serde_json::to_string(&reply).unwrap_or_default())
                        .is_err()
                    {
                        break;
                    }
                    let _ = out.flush();
                }
            }
            Err(e) => {
                let err_resp = json!({
                    "jsonrpc": "2.0",
                    "id": Value::Null,
                    "error": {
                        "code": -32700,
                        "message": format!("Parse error: {}", e)
                    }
                });
                let _ = writeln!(
                    out,
                    "{}",
                    serde_json::to_string(&err_resp).unwrap_or_default()
                );
                let _ = out.flush();
            }
        }
    }
    EXIT_OK
}

fn looks_like_flag(tok: &str) -> bool {
    if tok == "-" {
        return false; // '-' denotes stdin
    }
    if tok.starts_with("--") {
        return true;
    }
    // Negative numbers like -1, -3.5 are values, not flags
    if tok.starts_with('-') && tok.len() >= 2 {
        let second = tok.as_bytes()[1];
        if second.is_ascii_digit() {
            return false;
        }
        return true;
    }
    false
}

fn parse_cli_scalar(s: &str) -> Value {
    if s.eq_ignore_ascii_case("true") {
        return Value::Bool(true);
    }
    if s.eq_ignore_ascii_case("false") {
        return Value::Bool(false);
    }
    if let Ok(n) = s.parse::<i64>() {
        return Value::Number(n.into());
    }
    if let Ok(f) = s.parse::<f64>() {
        if let Some(num) = serde_json::Number::from_f64(f) {
            return Value::Number(num);
        }
    }
    Value::String(s.to_string())
}

fn resolve_command_name(pos: &[String]) -> (String, Vec<String>) {
    if pos.is_empty() {
        return ("help".to_string(), Vec::new());
    }
    let first = pos[0].to_ascii_lowercase();
    if first == "schema" || first.contains('_') || first.contains('.') {
        return (first, pos[1..].to_vec());
    }
    if pos.len() >= 2
        && matches!(
            first.as_str(),
            "seq"
                | "primer"
                | "oligo"
                | "scan"
                | "whiteboard"
                | "db"
                | "md"
                | "plasmid"
                | "clone"
                | "ko"
                | "mut"
                | "genome"
                | "trace"
        )
    {
        let combined = format!("{}_{}", first, pos[1].replace('-', "_").to_ascii_lowercase());
        return (combined, pos[2..].to_vec());
    }
    (first, pos[1..].to_vec())
}

fn build_help_payload(topic: &[String]) -> Value {
    let catalog = schema::tool_catalog();
    if !topic.is_empty() {
        let prefix = topic.join(" ").to_ascii_lowercase();
        let filtered: Vec<Value> = catalog
            .into_iter()
            .filter(|t| {
                let cli = t["cli"].as_str().unwrap_or("");
                let name = t["name"].as_str().unwrap_or("");
                cli.starts_with(&prefix) || name.starts_with(&prefix.replace(' ', "_"))
            })
            .collect();
        return json!({
            "usage": "primerman-cli <command> [flags | --json '<json>'] [--format json|compact|text]",
            "topic": topic.join(" "),
            "commands": filtered,
        });
    }
    let summary: Vec<Value> = catalog
        .iter()
        .map(|t| {
            json!({
                "cli": t["cli"],
                "tool_name": t["name"],
                "description": t["description"],
            })
        })
        .collect();
    json!({
        "name": "primerman-cli",
        "version": env!("CARGO_PKG_VERSION"),
        "usage": "primerman-cli <group> <subcommand> [options | --json '{...}'] [--format json|compact|text|md]",
        "special_modes": [
            "primerman-cli schema [--format json|openai|mcp]   # Machine-readable AI tool schemas",
            "primerman-cli batch [--input jobs.jsonl]          # Streaming NDJSON batch runner",
            "primerman-cli mcp                                 # Model Context Protocol (MCP) stdio JSON-RPC 2.0 server"
        ],
        "exit_codes": {
            "0": "OK",
            "1": "RUNTIME_ERROR",
            "2": "INVALID_ARGUMENT",
            "3": "IO_ERROR",
            "4": "NOT_FOUND"
        },
        "commands": summary,
    })
}

fn render_text_summary(env: &CliEnvelope) -> String {
    if !env.ok {
        if let Some(e) = &env.error {
            let mut s = format!("ERROR [{}] ({}): {}", e.code, env.command, e.message);
            if let Some(h) = &e.hint {
                s.push_str(&format!("\nHint: {}", h));
            }
            return s;
        }
        return format!("ERROR ({})", env.command);
    }
    let Some(data) = &env.data else {
        return format!("OK ({})", env.command);
    };
    match env.command.as_str() {
        "primer_tm" => format!(
            "Length: {} bp | GC: {:.1}% | Tm(Breslauer): {:.2} °C | Tm(SantaLucia): {} | Suggested Ta: {}",
            data["length"].as_u64().unwrap_or(0),
            data["gc_percent"].as_f64().unwrap_or(0.0),
            data["tm_breslauer_c"].as_f64().unwrap_or(0.0),
            data["tm_santalucia_c"]
                .as_f64()
                .map(|v| format!("{:.2} °C", v))
                .unwrap_or_else(|| "N/A".to_string()),
            data["suggested_ta_c"]
                .as_f64()
                .map(|v| format!("{:.1} °C", v))
                .unwrap_or_else(|| "N/A".to_string()),
        ),
        "primer_fold" => format!(
            "Zuker MFE ΔG: {:.2} kcal/mol | Pairs: {} | Risk: {}\n5'-{}-3'\n   {}",
            data["min_dg_kcal"].as_f64().unwrap_or(0.0),
            data["pair_count"].as_u64().unwrap_or(0),
            data["risk"].as_str().unwrap_or("unknown"),
            data["seq"].as_str().unwrap_or(""),
            data["dot_bracket"].as_str().unwrap_or(""),
        ),
        "seq_transform" => format!(
            "{} ({} bp, GC {:.1}%)",
            data["output"].as_str().unwrap_or(""),
            data["length"].as_u64().unwrap_or(0),
            data["gc_percent"].as_f64().unwrap_or(0.0),
        ),
        "whiteboard_audit" => format!(
            "Whiteboard '{}' | Status: {} | Cards: {} | Primers: {} | Linked Pairs: {} | Warnings: {}",
            data["title"].as_str().unwrap_or(""),
            data["status"].as_str().unwrap_or(""),
            data["card_count"].as_u64().unwrap_or(0),
            data["primer_count"].as_u64().unwrap_or(0),
            data["linked_pair_count"].as_u64().unwrap_or(0),
            data["warning_count"].as_u64().unwrap_or(0),
        ),
        "plasmid_inspect" => format!(
            "Plasmid '{}' [{}] {} bp | GC {:.1}% | Features: {} | Unique Cutters: {}",
            data["name"].as_str().unwrap_or(""),
            data["topology"].as_str().unwrap_or(""),
            data["length_bp"].as_u64().unwrap_or(0),
            data["gc_percent"].as_f64().unwrap_or(0.0),
            data["feature_count"].as_u64().unwrap_or(0),
            data["unique_cutter_count"].as_u64().unwrap_or(0),
        ),
        "clone_digest_gel" => format!(
            "Digest '{}' ({} bp, {}) | Enzymes: {} | Fragments: {}",
            data["name"].as_str().unwrap_or(""),
            data["length_bp"].as_u64().unwrap_or(0),
            data["topology"].as_str().unwrap_or(""),
            data["enzymes"]
                .as_array()
                .map(|a| a.iter().filter_map(|v| v.as_str()).collect::<Vec<_>>().join("+"))
                .unwrap_or_default(),
            data["fragment_sizes_bp"]
                .as_array()
                .map(|a| a.iter().filter_map(|v| v.as_u64().map(|n| format!("{} bp", n))).collect::<Vec<_>>().join(", "))
                .unwrap_or_default(),
        ),
        _ => serde_json::to_string_pretty(data).unwrap_or_else(|_| "{}".to_string()),
    }
}
