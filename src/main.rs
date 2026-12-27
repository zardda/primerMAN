#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use primerman::ui::app::PrimerManApp;

fn main() -> eframe::Result<()> {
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
