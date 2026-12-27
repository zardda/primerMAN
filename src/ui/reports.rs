use crate::bio::thermo::{calc_hybridization_time, internal_stability_5mers};
use crate::model::primer::PrimerStrand;
use crate::ui::app::PrimerManApp;
use crate::ui::{dg_badge_color, tr};
use eframe::egui;

pub fn draw_windows(app: &mut PrimerManApp, ctx: &egui::Context) {
    let zh = app.is_zh();

    // 1. Secondary Structure Full Report Window
    if app.show_structure_report {
        let mut open = app.show_structure_report;
        let title = app.structure_report_title.clone();
        egui::Window::new(format!("{} Report", title))
            .open(&mut open)
            .default_size([620.0, 400.0])
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label(format!("{} structures (sorted by stability)", app.structure_report_items.len()));
                    if ui.button(tr(zh, "Export Pair Report...", "导出完整引物报告...")).clicked() {
                        if let (Some(doc), Some(pair)) = (app.active_doc(), app.current_pair.as_ref()) {
                            if let Some(p) = rfd::FileDialog::new()
                                .set_file_name("primer_report.txt")
                                .add_filter("Text", &["txt"])
                                .save_file()
                            {
                                let txt = crate::platform::mod_exports::format_primer_pair_report(doc, pair);
                                let _ = std::fs::write(&p, txt);
                            }
                        }
                    }
                });
                ui.separator();
                egui::ScrollArea::vertical().show(ui, |ui| {
                    if app.structure_report_items.is_empty() {
                        ui.label(tr(zh, "No secondary structures found.", "未发现二级结构。"));
                    }
                    for (i, s) in app.structure_report_items.iter().enumerate() {
                        ui.group(|ui| {
                            ui.colored_label(
                                dg_badge_color(s.dg, s.is_3prime),
                                format!(
                                    "#{}  ΔG = {:.2} kcal/mol  |  Total bonds: {}  {}",
                                    i + 1,
                                    s.dg,
                                    s.total_bonds,
                                    if s.is_3prime { "⚠ 3' end blocking (-1.0 kcal/mol penalty applied)" } else { "" }
                                ),
                            );
                            for line in &s.diagram_lines {
                                ui.label(egui::RichText::new(line).monospace().size(12.5));
                            }
                        });
                    }
                });
            });
        app.show_structure_report = open;
    }

    // 2. Optical Activity Window
    if app.show_optical_activity {
        let mut open = app.show_optical_activity;
        egui::Window::new(tr(zh, "Optical Activity & Molecular Weight", "光活性与分子量报告"))
            .open(&mut open)
            .resizable(false)
            .show(ctx, |ui| {
                if let Some(pair) = &app.current_pair {
                    egui::Grid::new("opt_act_grid").striped(true).spacing([18.0, 6.0]).show(ui, |ui| {
                        for h in ["Primer", "Length", "MW (g/mol)", "ε260 (L/mol·cm)", "nmol / OD260", "µg / OD260"] {
                            ui.label(egui::RichText::new(h).strong());
                        }
                        ui.end_row();
                        for (label, p) in [("Sense", &pair.sense), ("Anti-sense", &pair.antisense)] {
                            ui.label(label);
                            ui.label(format!("{} bp", p.length));
                            ui.label(format!("{:.1}", p.optical.mw));
                            ui.label(format!("{:.0}", p.optical.eps_260));
                            ui.label(format!("{:.2}", p.optical.nmol_per_od));
                            ui.label(format!("{:.2}", p.optical.ug_per_od));
                            ui.end_row();
                        }
                    });
                } else {
                    ui.label(tr(zh, "No active primer pair.", "当前无选中引物对。"));
                }
            });
        app.show_optical_activity = open;
    }

    // 3. Hybridization Time Calculator
    if app.show_hyb_time {
        let mut open = app.show_hyb_time;
        egui::Window::new(tr(zh, "Hybridization Time", "杂交时间计算"))
            .open(&mut open)
            .resizable(false)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label(tr(zh, "Oligo Length (bp):", "引物长度 (bp):"));
                    ui.add(egui::DragValue::new(&mut app.hyb_len).range(5..=5000));
                });
                ui.horizontal(|ui| {
                    ui.label(tr(zh, "Concentration (nM):", "浓度 (nM):"));
                    ui.add(egui::DragValue::new(&mut app.hyb_conc_nm).range(0.01..=1_000_000.0).speed(10.0));
                });
                let (t_half, t_90) = calc_hybridization_time(app.hyb_len, app.hyb_conc_nm);
                ui.separator();
                ui.label(format!("t₁/₂ (50% hybridized): {:.2} s ({:.3} min)", t_half, t_half / 60.0));
                ui.label(format!("t₉₀ (90% hybridized): {:.2} s ({:.3} min)", t_90, t_90 / 60.0));
            });
        app.show_hyb_time = open;
    }

    // 4. Primer Internal Stability Graph (5-mer ΔG)
    if app.show_primer_stability {
        let mut open = app.show_primer_stability;
        egui::Window::new(tr(zh, "Internal Stability (5-mer ΔG)", "引物内部稳定性曲线 (5-mer ΔG)"))
            .open(&mut open)
            .default_size([560.0, 280.0])
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.selectable_value(&mut app.primer_stability_strand, PrimerStrand::Sense, "Sense");
                    ui.selectable_value(&mut app.primer_stability_strand, PrimerStrand::AntiSense, "Anti-sense");
                });
                if let Some(pair) = &app.current_pair {
                    let p = match app.primer_stability_strand {
                        PrimerStrand::Sense => &pair.sense,
                        PrimerStrand::AntiSense => &pair.antisense,
                    };
                    let vals = internal_stability_5mers(&p.sequence, app.prefs.free_energy_temp_c);
                    draw_pentamer_plot(ui, &p.sequence, &vals, app.prefs.dark_mode);
                }
            });
        app.show_primer_stability = open;
    }
}

fn draw_pentamer_plot(ui: &mut egui::Ui, seq: &str, vals: &[f64], dark: bool) {
    if vals.is_empty() {
        ui.label("Primer must be at least 5 bp long.");
        return;
    }
    let (rect, resp) = ui.allocate_exact_size(egui::vec2(ui.available_width().max(320.0), 190.0), egui::Sense::hover());
    let painter = ui.painter_at(rect);
    let bg = if dark { egui::Color32::from_gray(24) } else { egui::Color32::WHITE };
    painter.rect_filled(rect, 4.0, bg);
    painter.rect_stroke(rect, 4.0, egui::Stroke::new(1.0_f32, egui::Color32::GRAY), egui::StrokeKind::Inside);

    let pad_l = 48.0;
    let pad_r = 16.0;
    let pad_t = 18.0;
    let pad_b = 28.0;
    let plot_w = rect.width() - pad_l - pad_r;
    let plot_h = rect.height() - pad_t - pad_b;
    let min_v = vals.iter().copied().fold(f64::INFINITY, f64::min).min(-12.0) - 1.0;
    let max_v = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max).max(-2.0) + 1.0;
    let span = (max_v - min_v).max(1.0);

    let to_xy = |i: usize, v: f64| -> egui::Pos2 {
        let tx = if vals.len() <= 1 { 0.5 } else { i as f32 / (vals.len() - 1) as f32 };
        let ty = ((v - min_v) / span) as f32;
        egui::pos2(rect.left() + pad_l + tx * plot_w, rect.top() + pad_t + (1.0 - ty) * plot_h)
    };

    // Grid lines
    for step in 0..=4 {
        let v = min_v + (span * step as f64 / 4.0);
        let y = to_xy(0, v).y;
        painter.line_segment([egui::pos2(rect.left() + pad_l, y), egui::pos2(rect.right() - pad_r, y)], egui::Stroke::new(0.5_f32, egui::Color32::from_gray(190)));
        painter.text(egui::pos2(rect.left() + pad_l - 6.0, y), egui::Align2::RIGHT_CENTER, format!("{:.1}", v), egui::FontId::monospace(10.0), egui::Color32::GRAY);
    }

    let pts: Vec<egui::Pos2> = vals.iter().enumerate().map(|(i, &v)| to_xy(i, v)).collect();
    painter.add(egui::Shape::line(pts.clone(), egui::Stroke::new(2.2_f32, egui::Color32::from_rgb(35, 115, 215))));
    for &pt in &pts {
        painter.circle_filled(pt, 3.0, egui::Color32::from_rgb(35, 115, 215));
    }

    painter.text(egui::pos2(rect.left() + pad_l, rect.bottom() - 10.0), egui::Align2::LEFT_CENTER, "5'", egui::FontId::monospace(11.0), egui::Color32::GRAY);
    painter.text(egui::pos2(rect.right() - pad_r, rect.bottom() - 10.0), egui::Align2::RIGHT_CENTER, "3'", egui::FontId::monospace(11.0), egui::Color32::GRAY);

    // Snapping crosshair readout
    if let Some(hp) = resp.hover_pos() {
        let t = ((hp.x - (rect.left() + pad_l)) / plot_w).clamp(0.0, 1.0);
        let idx = (t * (vals.len() - 1) as f32).round() as usize;
        let pt = pts[idx];
        painter.line_segment([egui::pos2(pt.x, rect.top() + pad_t), egui::pos2(pt.x, rect.bottom() - pad_b)], egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(205, 50, 45)));
        painter.circle_filled(pt, 4.5, egui::Color32::from_rgb(205, 50, 45));
        let pent = &seq[idx..idx + 5];
        painter.text(
            egui::pos2(rect.left() + pad_l + 6.0, rect.top() + 8.0),
            egui::Align2::LEFT_CENTER,
            format!("Pos {}..{}: {}  ΔG = {:.2} kcal/mol", idx + 1, idx + 5, pent, vals[idx]),
            egui::FontId::monospace(11.5),
            egui::Color32::from_rgb(205, 50, 45),
        );
    }
}
