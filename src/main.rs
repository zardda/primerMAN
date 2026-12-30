#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use primerman::ui::app::PrimerManApp;
use std::io::Read;
use std::sync::Arc;

fn load_window_icon() -> Option<Arc<eframe::egui::IconData>> {
    const ICON_GZ: &[u8] = include_bytes!("../assets/icon_128.rgba.gz");
    let mut decoder = flate2::read::GzDecoder::new(ICON_GZ);
    let mut rgba = Vec::with_capacity(128 * 128 * 4);
    decoder.read_to_end(&mut rgba).ok()?;
    if rgba.len() != 128 * 128 * 4 {
        return None;
    }
    Some(Arc::new(eframe::egui::IconData {
        rgba,
        width: 128,
        height: 128,
    }))
}

fn main() -> eframe::Result<()> {
    // Allow headless CLI/MCP invocation directly via `primerMAN <subcommand> ...`
    // (on Windows release builds, prefer `primerman-cli` for attached console stdout/stdin).
    if std::env::args_os().len() > 1 {
        let code = primerman::cli::run_cli_from_env();
        std::process::exit(code);
    }

    let mut viewport = eframe::egui::ViewportBuilder::default()
        .with_inner_size([1280.0, 820.0])
        .with_min_inner_size([960.0, 640.0])
        .with_title("primerMAN");
    if let Some(icon) = load_window_icon() {
        viewport = viewport.with_icon(icon);
    }

    let options = eframe::NativeOptions {
        viewport,
        ..Default::default()
    };

    eframe::run_native(
        "primerMAN",
        options,
        Box::new(|cc| Ok(Box::new(PrimerManApp::new(cc)))),
    )
}
