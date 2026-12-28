#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use primerman::ui::app::PrimerManApp;

fn main() -> eframe::Result<()> {
    // Allow headless CLI/MCP invocation directly via `primerMAN <subcommand> ...`
    // (on Windows release builds, prefer `primerman-cli` for attached console stdout/stdin).
    if std::env::args_os().len() > 1 {
        let code = primerman::cli::run_cli_from_env();
        std::process::exit(code);
    }

    let options = eframe::NativeOptions {
        viewport: eframe::egui::ViewportBuilder::default()
            .with_inner_size([1280.0, 820.0])
            .with_min_inner_size([960.0, 640.0])
            .with_title("primerMAN"),
        ..Default::default()
    };

    eframe::run_native(
        "primerMAN",
        options,
        Box::new(|cc| Ok(Box::new(PrimerManApp::new(cc)))),
    )
}
