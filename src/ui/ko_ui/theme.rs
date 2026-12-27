use egui::{Color32, CornerRadius, Margin, Shadow, Stroke, Visuals};

// Morandi navy light palette (matching v2.0 design language)
pub const NAVY: Color32 = Color32::from_rgb(0x1F, 0x3A, 0x5F);
pub const NAVY_HOVER: Color32 = Color32::from_rgb(0x2B, 0x4E, 0x7C);
pub const NAVY_SUB: Color32 = Color32::from_rgb(0x27, 0x4D, 0x78);

pub const CANVAS_LIGHT: Color32 = Color32::from_rgb(0xF4, 0xF6, 0xF9);
pub const CARD_LIGHT: Color32 = Color32::WHITE;
pub const BORDER_LIGHT: Color32 = Color32::from_rgb(0xDC, 0xE3, 0xEA);
pub const TEXT_LIGHT: Color32 = Color32::from_rgb(0x1D, 0x21, 0x29);
pub const MUTED_LIGHT: Color32 = Color32::from_rgb(0x6B, 0x7C, 0x86);
pub const CODE_BG_LIGHT: Color32 = Color32::from_rgb(0xF8, 0xFA, 0xFC);
pub const CODE_ERR_BG_LIGHT: Color32 = Color32::from_rgb(0xFD, 0xF6, 0xF6);
pub const CODE_ERR_BORDER_LIGHT: Color32 = Color32::from_rgb(0xF0, 0xD8, 0xD9);
pub const CODE_ERR_TEXT_LIGHT: Color32 = Color32::from_rgb(0x8F, 0x2D, 0x32);

pub const CANVAS_DARK: Color32 = Color32::from_rgb(0x14, 0x1A, 0x22);
pub const CARD_DARK: Color32 = Color32::from_rgb(0x1C, 0x24, 0x2F);
pub const BORDER_DARK: Color32 = Color32::from_rgb(0x2F, 0x3B, 0x4A);
pub const TEXT_DARK: Color32 = Color32::from_rgb(0xE6, 0xEC, 0xF2);
pub const MUTED_DARK: Color32 = Color32::from_rgb(0x94, 0xA3, 0xB2);
pub const CODE_BG_DARK: Color32 = Color32::from_rgb(0x15, 0x1C, 0x25);
pub const CODE_ERR_BG_DARK: Color32 = Color32::from_rgb(0x2F, 0x1E, 0x21);
pub const CODE_ERR_BORDER_DARK: Color32 = Color32::from_rgb(0x5B, 0x2D, 0x33);
pub const CODE_ERR_TEXT_DARK: Color32 = Color32::from_rgb(0xF2, 0xA2, 0xA7);

pub const DANGER_FG: Color32 = Color32::from_rgb(0xB4, 0x23, 0x2A);
pub const DANGER_BORDER: Color32 = Color32::from_rgb(0xED, 0xC4, 0xC6);
pub const DANGER_BG_HOVER: Color32 = Color32::from_rgb(0xFD, 0xF3, 0xF3);

// Chip palettes (light / dark aware)
pub const OK_BG: Color32 = Color32::from_rgb(0xE8, 0xF5, 0xEC);
pub const OK_FG: Color32 = Color32::from_rgb(0x1F, 0x7A, 0x3F);

pub const WARN_BG: Color32 = Color32::from_rgb(0xFD, 0xF2, 0xE3);
pub const WARN_FG: Color32 = Color32::from_rgb(0x9A, 0x64, 0x14);

pub const BAD_BG: Color32 = Color32::from_rgb(0xFD, 0xEC, 0xEC);
pub const BAD_FG: Color32 = Color32::from_rgb(0xB4, 0x23, 0x2A);

pub const MK_BG: Color32 = Color32::from_rgb(0xE9, 0xEE, 0xF4);
pub const MK_FG: Color32 = Color32::from_rgb(0x28, 0x45, 0x5F);

pub const POLY_BG: Color32 = Color32::from_rgb(0xEF, 0xEA, 0xF8);
pub const POLY_FG: Color32 = Color32::from_rgb(0x5A, 0x43, 0x80);

pub const IGN_BG: Color32 = Color32::from_rgb(0xED, 0xF1, 0xF5);
pub const IGN_FG: Color32 = Color32::from_rgb(0x55, 0x63, 0x70);

pub const NOTICE_BG_LIGHT: Color32 = Color32::from_rgb(0xFF, 0xF8, 0xE6);
pub const NOTICE_BORDER_LIGHT: Color32 = Color32::from_rgb(0xF0, 0xDC, 0xA8);
pub const NOTICE_FG_LIGHT: Color32 = Color32::from_rgb(0x7A, 0x5C, 0x11);

pub const NOTICE_BG_DARK: Color32 = Color32::from_rgb(0x33, 0x2B, 0x18);
pub const NOTICE_BORDER_DARK: Color32 = Color32::from_rgb(0x66, 0x54, 0x28);
pub const NOTICE_FG_DARK: Color32 = Color32::from_rgb(0xF3, 0xD5, 0x8D);

#[allow(dead_code)]
pub fn apply_theme(ctx: &egui::Context, dark: bool) {
    let mut visuals = if dark {
        Visuals::dark()
    } else {
        Visuals::light()
    };

    if dark {
        visuals.panel_fill = CANVAS_DARK;
        visuals.window_fill = CARD_DARK;
        visuals.extreme_bg_color = CODE_BG_DARK;
        visuals.override_text_color = Some(TEXT_DARK);
        visuals.widgets.noninteractive.bg_stroke = Stroke::new(1.0_f32, BORDER_DARK);
        visuals.widgets.inactive.bg_fill = Color32::from_rgb(0x27, 0x32, 0x40);
        visuals.widgets.inactive.weak_bg_fill = Color32::from_rgb(0x27, 0x32, 0x40);
        visuals.widgets.inactive.bg_stroke = Stroke::new(1.0_f32, BORDER_DARK);
        visuals.widgets.hovered.bg_fill = Color32::from_rgb(0x32, 0x40, 0x52);
        visuals.widgets.hovered.weak_bg_fill = Color32::from_rgb(0x32, 0x40, 0x52);
        visuals.selection.bg_fill = Color32::from_rgb(0x2D, 0x52, 0x82);
        visuals.selection.stroke = Stroke::new(1.0_f32, Color32::WHITE);
    } else {
        visuals.panel_fill = CANVAS_LIGHT;
        visuals.window_fill = CARD_LIGHT;
        visuals.extreme_bg_color = CARD_LIGHT;
        visuals.override_text_color = Some(TEXT_LIGHT);
        visuals.widgets.noninteractive.bg_stroke = Stroke::new(1.0_f32, BORDER_LIGHT);
        visuals.widgets.inactive.bg_fill = Color32::from_rgb(0xEE, 0xF1, 0xF5);
        visuals.widgets.inactive.weak_bg_fill = Color32::from_rgb(0xEE, 0xF1, 0xF5);
        visuals.widgets.inactive.bg_stroke = Stroke::new(1.0_f32, Color32::from_rgb(0xD6, 0xDB, 0xE1));
        visuals.widgets.hovered.bg_fill = Color32::from_rgb(0xE2, 0xE7, 0xEE);
        visuals.widgets.hovered.weak_bg_fill = Color32::from_rgb(0xE2, 0xE7, 0xEE);
        visuals.widgets.active.bg_fill = Color32::from_rgb(0xD6, 0xDF, 0xEA);
        visuals.selection.bg_fill = Color32::from_rgb(0xC8, 0xDA, 0xEE);
        visuals.selection.stroke = Stroke::new(1.0_f32, NAVY);
    }

    let r = CornerRadius::same(7);
    visuals.widgets.inactive.corner_radius = r;
    visuals.widgets.hovered.corner_radius = r;
    visuals.widgets.active.corner_radius = r;
    visuals.widgets.open.corner_radius = r;
    visuals.window_corner_radius = CornerRadius::same(12);
    visuals.window_shadow = Shadow {
        offset: [0, 8],
        blur: 24,
        spread: 0,
        color: Color32::from_black_alpha(if dark { 110 } else { 38 }),
    };

    ctx.set_visuals(visuals);

    let mut style = (*ctx.style()).clone();
    style.spacing.item_spacing = egui::vec2(8.0, 6.0);
    style.spacing.button_padding = egui::vec2(12.0, 6.5);
    style.spacing.text_edit_width = 240.0;
    ctx.set_style(style);
}

pub fn muted_color(dark: bool) -> Color32 {
    if dark { MUTED_DARK } else { MUTED_LIGHT }
}

pub fn border_color(dark: bool) -> Color32 {
    if dark { BORDER_DARK } else { BORDER_LIGHT }
}

pub fn card_frame(dark: bool) -> egui::Frame {
    egui::Frame::new()
        .fill(if dark { CARD_DARK } else { CARD_LIGHT })
        .stroke(Stroke::new(1.0_f32, border_color(dark)))
        .corner_radius(CornerRadius::same(11))
        .inner_margin(Margin::symmetric(18, 15))
        .shadow(Shadow {
            offset: [0, 2],
            blur: 8,
            spread: 0,
            color: Color32::from_black_alpha(if dark { 40 } else { 12 }),
        })
}

pub fn code_frame(dark: bool, is_error: bool) -> egui::Frame {
    let (fill, stroke) = match (dark, is_error) {
        (false, false) => (CODE_BG_LIGHT, BORDER_LIGHT),
        (false, true) => (CODE_ERR_BG_LIGHT, CODE_ERR_BORDER_LIGHT),
        (true, false) => (CODE_BG_DARK, BORDER_DARK),
        (true, true) => (CODE_ERR_BG_DARK, CODE_ERR_BORDER_DARK),
    };
    egui::Frame::new()
        .fill(fill)
        .stroke(Stroke::new(1.0_f32, stroke))
        .corner_radius(CornerRadius::same(8))
        .inner_margin(Margin::symmetric(14, 11))
}

pub fn chip(ui: &mut egui::Ui, text: &str, bg: Color32, fg: Color32) {
    egui::Frame::new()
        .fill(bg)
        .corner_radius(CornerRadius::same(12))
        .inner_margin(Margin::symmetric(8, 2))
        .show(ui, |ui| {
            ui.label(
                egui::RichText::new(text)
                    .size(11.5)
                    .strong()
                    .color(fg),
            );
        });
}

pub fn primary_btn(ui: &mut egui::Ui, label: &str, enabled: bool) -> egui::Response {
    let btn = egui::Button::new(
        egui::RichText::new(label)
            .size(13.5)
            .strong()
            .color(if enabled {
                Color32::WHITE
            } else {
                Color32::from_rgb(0xE8, 0xEC, 0xF0)
            }),
    )
    .fill(if enabled {
        NAVY
    } else {
        Color32::from_rgb(0xA9, 0xB4, 0xC2)
    })
    .stroke(Stroke::NONE)
    .corner_radius(CornerRadius::same(8))
    .min_size(egui::vec2(88.0, 34.0));
    ui.add_enabled(enabled, btn)
}

pub fn ghost_btn(ui: &mut egui::Ui, label: &str, enabled: bool, dark: bool) -> egui::Response {
    let (bg, fg, border) = if dark {
        (
            Color32::from_rgb(0x27, 0x32, 0x40),
            if enabled { TEXT_DARK } else { MUTED_DARK },
            BORDER_DARK,
        )
    } else {
        (
            Color32::from_rgb(0xEE, 0xF1, 0xF5),
            if enabled {
                Color32::from_rgb(0x3D, 0x4B, 0x5C)
            } else {
                Color32::from_rgb(0xA9, 0xB4, 0xC2)
            },
            Color32::from_rgb(0xDC, 0xE2, 0xE8),
        )
    };
    let btn = egui::Button::new(egui::RichText::new(label).size(13.0).strong().color(fg))
        .fill(bg)
        .stroke(Stroke::new(1.0_f32, border))
        .corner_radius(CornerRadius::same(8))
        .min_size(egui::vec2(0.0, 34.0));
    ui.add_enabled(enabled, btn)
}

pub fn mini_btn(ui: &mut egui::Ui, label: &str, dark: bool) -> egui::Response {
    let (bg, fg, border) = if dark {
        (
            Color32::from_rgb(0x2A, 0x36, 0x45),
            TEXT_DARK,
            BORDER_DARK,
        )
    } else {
        (
            Color32::from_rgb(0xEE, 0xF1, 0xF5),
            Color32::from_rgb(0x3D, 0x4B, 0x5C),
            Color32::from_rgb(0xDC, 0xE2, 0xE8),
        )
    };
    ui.add(
        egui::Button::new(egui::RichText::new(label).size(12.0).strong().color(fg))
            .fill(bg)
            .stroke(Stroke::new(1.0_f32, border))
            .corner_radius(CornerRadius::same(6))
            .min_size(egui::vec2(0.0, 26.0)),
    )
}

pub fn danger_btn(ui: &mut egui::Ui, label: &str, dark: bool) -> egui::Response {
    let bg = if dark {
        Color32::from_rgb(0x2C, 0x1D, 0x20)
    } else {
        Color32::WHITE
    };
    let fg = if dark {
        Color32::from_rgb(0xF3, 0x9B, 0xA0)
    } else {
        DANGER_FG
    };
    let border = if dark {
        Color32::from_rgb(0x6E, 0x31, 0x38)
    } else {
        DANGER_BORDER
    };
    ui.add(
        egui::Button::new(egui::RichText::new(label).size(13.0).strong().color(fg))
            .fill(bg)
            .stroke(Stroke::new(1.0_f32, border))
            .corner_radius(CornerRadius::same(8))
            .min_size(egui::vec2(0.0, 34.0)),
    )
}
