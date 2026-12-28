pub mod align_ui;
pub mod app;
pub mod browser_ui;
pub mod cloning_ui;
pub mod database_ui;
pub mod dialogs;
pub mod oligo_ui;
pub mod enzyme_ui;
pub mod seq_manager;
pub mod graphs;
pub mod ko_ui;
pub mod motif_ui;
pub mod multiplex;
pub mod plasmid_ui;
pub mod primer_edit;
pub mod primer_main;
pub mod primer_search;
pub mod reports;
pub mod trace_align_ui;
pub mod whiteboard_ui;

use eframe::egui;

fn read_first_existing(paths: &[&str]) -> Option<Vec<u8>> {
    for path in paths {
        if let Ok(bytes) = std::fs::read(path) {
            return Some(bytes);
        }
    }
    None
}

/// Configure crisp CJK + monospace fonts from platform system font directories.
pub fn configure_fonts(ctx: &egui::Context) {
    let mut fonts = egui::FontDefinitions::default();

    let cjk_candidates = [
        r"C:\Windows\Fonts\msyh.ttc",
        r"C:\Windows\Fonts\simhei.ttf",
        "/System/Library/Fonts/PingFang.ttc",
        "/System/Library/Fonts/STHeiti Medium.ttc",
        "/System/Library/Fonts/Hiragino Sans GB.ttc",
        "/System/Library/Fonts/Supplemental/Songti.ttc",
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc",
    ];
    let mono_candidates = [
        r"C:\Windows\Fonts\consola.ttf",
        "/System/Library/Fonts/Menlo.ttc",
        "/System/Library/Fonts/Monaco.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
    ];

    if let Some(bytes) = read_first_existing(&cjk_candidates) {
        fonts
            .font_data
            .insert("cjk".to_owned(), egui::FontData::from_owned(bytes).into());
        fonts
            .families
            .entry(egui::FontFamily::Proportional)
            .or_default()
            .insert(0, "cjk".to_owned());
        fonts
            .families
            .entry(egui::FontFamily::Monospace)
            .or_default()
            .push("cjk".to_owned());
    }

    if let Some(bytes) = read_first_existing(&mono_candidates) {
        fonts
            .font_data
            .insert("mono_sys".to_owned(), egui::FontData::from_owned(bytes).into());
        fonts
            .families
            .entry(egui::FontFamily::Monospace)
            .or_default()
            .insert(0, "mono_sys".to_owned());
    }

    ctx.set_fonts(fonts);
}

pub fn base_color(ch: char, dark: bool) -> egui::Color32 {
    match ch.to_ascii_uppercase() {
        'A' => {
            if dark {
                egui::Color32::from_rgb(100, 220, 130)
            } else {
                egui::Color32::from_rgb(20, 130, 50)
            }
        }
        'T' | 'U' => {
            if dark {
                egui::Color32::from_rgb(255, 120, 110)
            } else {
                egui::Color32::from_rgb(185, 35, 35)
            }
        }
        'G' => {
            if dark {
                egui::Color32::from_rgb(245, 200, 80)
            } else {
                egui::Color32::from_rgb(175, 115, 0)
            }
        }
        'C' => {
            if dark {
                egui::Color32::from_rgb(100, 175, 255)
            } else {
                egui::Color32::from_rgb(20, 80, 195)
            }
        }
        '-' => egui::Color32::GRAY,
        _ => {
            if dark {
                egui::Color32::from_rgb(210, 140, 250)
            } else {
                egui::Color32::from_rgb(120, 40, 165)
            }
        }
    }
}

pub fn dg_badge_color(dg: f64, is_3prime: bool) -> egui::Color32 {
    if dg == 0.0 {
        egui::Color32::from_rgb(40, 150, 75)
    } else if is_3prime || dg <= -7.0 {
        egui::Color32::from_rgb(205, 50, 45)
    } else {
        egui::Color32::from_rgb(205, 135, 15)
    }
}

pub fn tr(zh: bool, en: &'static str, cn: &'static str) -> &'static str {
    if zh { cn } else { en }
}
