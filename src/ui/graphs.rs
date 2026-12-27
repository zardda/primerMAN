use crate::bio::thermo::{calc_primer_tm, internal_stability_5mers};
use crate::model::iupac::{gc_percent, seq_number_at};
use crate::ui::app::{GraphKind, PrimerManApp};
use crate::ui::tr;
use eframe::egui;

pub fn draw_windows(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_seq_graph {
        return;
    }
    let zh = app.is_zh();
    let mut open = app.show_seq_graph;
    let mut clicked_pos: Option<usize> = None;

    egui::Window::new(tr(zh, "Graphical Sequence Analysis", "全序列热力学曲线图"))
        .open(&mut open)
        .default_size([740.0, 360.0])
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.selectable_value(&mut app.seq_graph_kind, GraphKind::MeltingTemp, "Melting Temp (Tm)");
                ui.selectable_value(&mut app.seq_graph_kind, GraphKind::GcPercent, "GC%");
                ui.selectable_value(&mut app.seq_graph_kind, GraphKind::InternalStability, "Internal Stability (5-mer ΔG)");
            });
            ui.separator();

            let Some(doc) = app.active_doc() else {
                ui.label("No sequence loaded.");
                return;
            };
            let Some(dna) = doc.active_dna() else {
                ui.label("Active sequence must be DNA.");
                return;
            };

            let win_len = app.prefs.default_primer_length.clamp(5, 70);
            let (values, unit, color) = match app.seq_graph_kind {
                GraphKind::MeltingTemp => {
                    let v: Vec<f64> = if dna.len() >= win_len {
                        (0..=dna.len() - win_len)
                            .map(|i| calc_primer_tm(&dna[i..i + win_len], &app.prefs))
                            .collect()
                    } else {
                        Vec::new()
                    };
                    (v, "°C", egui::Color32::from_rgb(35, 110, 225))
                }
                GraphKind::GcPercent => {
                    let v: Vec<f64> = if dna.len() >= win_len {
                        (0..=dna.len() - win_len)
                            .map(|i| gc_percent(&dna[i..i + win_len]))
                            .collect()
                    } else {
                        Vec::new()
                    };
                    (v, "%", egui::Color32::from_rgb(35, 155, 85))
                }
                GraphKind::InternalStability => {
                    let v = internal_stability_5mers(&dna, app.prefs.free_energy_temp_c);
                    (v, "kcal/mol", egui::Color32::from_rgb(165, 65, 195))
                }
            };

            if values.is_empty() {
                ui.label("Sequence too short for selected graph window.");
                return;
            }

            let desired = egui::vec2(ui.available_width().max(400.0), 250.0);
            let (rect, resp) = ui.allocate_exact_size(desired, egui::Sense::click_and_drag());
            let painter = ui.painter_at(rect);
            painter.rect_filled(rect, 4.0, if app.prefs.dark_mode { egui::Color32::from_gray(22) } else { egui::Color32::WHITE });
            painter.rect_stroke(rect, 4.0, egui::Stroke::new(1.0_f32, egui::Color32::GRAY), egui::StrokeKind::Inside);

            let pad_l = 52.0;
            let pad_r = 16.0;
            let pad_t = 26.0;
            let pad_b = 26.0;
            let pw = rect.width() - pad_l - pad_r;
            let ph = rect.height() - pad_t - pad_b;
            let min_v = values.iter().copied().fold(f64::INFINITY, f64::min) - 1.0;
            let max_v = values.iter().copied().fold(f64::NEG_INFINITY, f64::max) + 1.0;
            let span = (max_v - min_v).max(1.0);

            for g in 0..=4 {
                let gv = min_v + span * (g as f64 / 4.0);
                let y = rect.top() + pad_t + (1.0 - (gv - min_v) / span) as f32 * ph;
                painter.line_segment([egui::pos2(rect.left() + pad_l, y), egui::pos2(rect.right() - pad_r, y)], egui::Stroke::new(0.5_f32, egui::Color32::from_gray(190)));
                painter.text(egui::pos2(rect.left() + pad_l - 6.0, y), egui::Align2::RIGHT_CENTER, format!("{:.1}", gv), egui::FontId::monospace(10.0), egui::Color32::GRAY);
            }

            // Downsample cleanly if sequence is large
            let max_pts = pw.max(200.0) as usize;
            let step = (values.len() / max_pts).max(1);
            let mut pts = Vec::with_capacity(max_pts + 2);
            let mut i = 0usize;
            while i < values.len() {
                let tx = i as f32 / (values.len().saturating_sub(1).max(1)) as f32;
                let ty = ((values[i] - min_v) / span) as f32;
                pts.push(egui::pos2(rect.left() + pad_l + tx * pw, rect.top() + pad_t + (1.0 - ty) * ph));
                i += step;
            }
            painter.add(egui::Shape::line(pts, egui::Stroke::new(1.5_f32, color)));

            if let Some(hp) = resp.hover_pos() {
                let t = ((hp.x - (rect.left() + pad_l)) / pw).clamp(0.0, 1.0);
                let idx = (t * (values.len() - 1) as f32).round() as usize;
                let x = rect.left() + pad_l + t * pw;
                let ty = ((values[idx] - min_v) / span) as f32;
                let y = rect.top() + pad_t + (1.0 - ty) as f32 * ph;
                painter.line_segment([egui::pos2(x, rect.top() + pad_t), egui::pos2(x, rect.bottom() - pad_b)], egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(205, 50, 45)));
                painter.circle_filled(egui::pos2(x, y), 4.0, egui::Color32::from_rgb(205, 50, 45));
                let sn = seq_number_at(doc.start_5p, idx);
                let seg_len = if app.seq_graph_kind == GraphKind::InternalStability { 5 } else { win_len };
                let frag = &dna[idx..(idx + seg_len).min(dna.len())];
                painter.text(
                    egui::pos2(rect.left() + pad_l + 6.0, rect.top() + 12.0),
                    egui::Align2::LEFT_CENTER,
                    format!("Pos {}: {:.2} {}  ({})", sn, values[idx], unit, frag),
                    egui::FontId::monospace(11.5),
                    egui::Color32::from_rgb(205, 50, 45),
                );
                if resp.clicked() {
                    clicked_pos = Some(idx);
                }
            }
            ui.label(tr(zh, "Tip: Click anywhere on the curve to select a primer at that position.", "提示：点击曲线任意位置即可在主界面选中该处引物。"));
        });

    app.show_seq_graph = open;
    if let Some(pos) = clicked_pos {
        app.direct_select_scroll_base = pos.saturating_sub(20);
        app.select_primer_at(pos, app.direct_select_strand);
    }
}
