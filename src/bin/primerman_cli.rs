//! `primerman-cli` — Dedicated console-subsystem AI-friendly CLI & MCP stdio server for primerMAN.
//!
//! Separated from `primerMAN` (`windows_subsystem = "windows"`) so stdout/stderr
//! piping, NDJSON batch streams, and MCP JSON-RPC 2.0 stdio transport work reliably
//! on Windows, macOS, and Linux.

fn main() {
    let code = primerman::cli::run_cli_from_env();
    std::process::exit(code);
}
