use crate::bio::structure::find_dimers;
use crate::model::iupac::sanitize_dna;
use crate::model::primer::PrimerStrand;
use crate::ui::app::{MultiplexPrimerEntry, PrimerManApp};
use crate::ui::{dg_badge_color, tr};
use eframe::egui;

pub fn draw(app: &mut PrimerManApp, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    let seq_len = app
        .active_doc()
        .map(|d| d.active_seq().len())
        .unwrap_or(1000)
        .max(1);

    ui.horizontal_wrapped(|ui| {
        if ui.button(tr(zh, "Sync from Search Results", "从搜索结果同步")).clicked() {
            app.sync_multiplex_from_search();
        }
        ui.separator();
        ui.label(tr(zh, "Add Primer:", "手动添加引物:"));
        ui.add(egui::TextEdit::singleline(&mut app.multiplex_new_name).desired_width(65.0));
        ui.selectable_value(&mut app.multiplex_new_strand, PrimerStrand::Sense, "S");
        ui.selectable_value(&mut app.multiplex_new_strand, PrimerStrand::AntiSense, "AS");
        ui.add(egui::DragValue::new(&mut app.multiplex_new_seq_no).prefix("Pos "));
        ui.add(egui::TextEdit::singleline(&mut app.multiplex_new_seq).desired_width(170.0).hint_text("5'->3' DNA"));
        if ui.button(tr(zh, "Add", "添加")).clicked() {
            let s = sanitize_dna(&app.multiplex_new_seq);
            if s.len() >= 6 {
                app.multiplex_pool.push(MultiplexPrimerEntry {
                    name: app.multiplex_new_name.clone(),
                    strand: app.multiplex_new_strand,
                    seq_no: app.multiplex_new_seq_no,
                    sequence: s,
                    selected: true,
                });
                app.multiplex_new_seq.clear();
            } else {
                app.set_status("Enter at least 6 DNA bases for multiplex primer.", true);
            }
        }
    });

    ui.separator();

    // Top overview bar showing all pool primers + zoom window
    let ov_size = egui::vec2(ui.available_width(), 54.0);
    let (ov_rect, ov_resp) = ui.allocate_exact_size(ov_size, egui::Sense::click_and_drag());
    let op = ui.painter_at(ov_rect);
    op.rect_filled(ov_rect, 4.0, if app.prefs.dark_mode { egui::Color32::from_gray(30) } else { egui::Color32::from_gray(244) });
    let mid_y = ov_rect.center().y;
    op.line_segment(
        [egui::pos2(ov_rect.left() + 8.0, mid_y), egui::pos2(ov_rect.right() - 8.0, mid_y)],
        egui::Stroke::new(2.0_f32, egui::Color32::GRAY),
    );
    for entry in &app.multiplex_pool {
        let t = (entry.seq_no.max(1) as f32 / seq_len as f32).clamp(0.0, 1.0);
        let x = ov_rect.left() + 8.0 + t * (ov_rect.width() - 16.0);
        let col = if entry.strand == PrimerStrand::Sense {
            egui::Color32::from_rgb(35, 110, 225)
        } else {
            egui::Color32::from_rgb(210, 55, 50)
        };
        let y0 = if entry.strand == PrimerStrand::Sense { mid_y - 16.0 } else { mid_y };
        let y1 = if entry.strand == PrimerStrand::Sense { mid_y } else { mid_y + 16.0 };
        let w = if entry.selected { 2.5_f32 } else { 1.0_f32 };
        op.line_segment([egui::pos2(x, y0), egui::pos2(x, y1)], egui::Stroke::new(w, col));
    }
    let zx0 = ov_rect.left() + 8.0 + app.multiplex_zoom_start * (ov_rect.width() - 16.0);
    let zx1 = ov_rect.left() + 8.0 + (app.multiplex_zoom_start + app.multiplex_zoom_span).min(1.0) * (ov_rect.width() - 16.0);
    let zrect = egui::Rect::from_min_max(egui::pos2(zx0, ov_rect.top() + 3.0), egui::pos2(zx1, ov_rect.bottom() - 3.0));
    op.rect_stroke(zrect, 2.0, egui::Stroke::new(2.0_f32, egui::Color32::from_rgb(40, 140, 80)), egui::StrokeKind::Inside);

    if ov_resp.dragged() || ov_resp.clicked() {
        if let Some(p) = ov_resp.interact_pointer_pos() {
            let t = ((p.x - (ov_rect.left() + 8.0)) / (ov_rect.width() - 16.0)).clamp(0.0, 1.0);
            app.multiplex_zoom_start = (t - app.multiplex_zoom_span * 0.5).clamp(0.0, 1.0 - app.multiplex_zoom_span);
        }
    }

    ui.horizontal(|ui| {
        ui.label(tr(zh, "Zoom window:", "放大窗口位置:"));
        ui.add(egui::Slider::new(&mut app.multiplex_zoom_start, 0.0..=(1.0 - app.multiplex_zoom_span)).show_value(false));
        ui.label(tr(zh, "Span:", "跨度:"));
        ui.add(egui::Slider::new(&mut app.multiplex_zoom_span, 0.05..=1.0).show_value(false));
    });

    // Magnified triangle selector (hollow = unselected, filled = selected; click to toggle!)
    let mag_size = egui::vec2(ui.available_width(), 92.0);
    let (mag_rect, mag_resp) = ui.allocate_exact_size(mag_size, egui::Sense::click());
    let mp = ui.painter_at(mag_rect);
    mp.rect_filled(mag_rect, 4.0, if app.prefs.dark_mode { egui::Color32::from_gray(24) } else { egui::Color32::WHITE });
    mp.rect_stroke(mag_rect, 4.0, egui::Stroke::new(1.0_f32, egui::Color32::GRAY), egui::StrokeKind::Inside);
    let mmid = mag_rect.center().y;
    mp.line_segment([egui::pos2(mag_rect.left() + 10.0, mmid), egui::pos2(mag_rect.right() - 10.0, mmid)], egui::Stroke::new(2.0_f32, egui::Color32::GRAY));

    let click_pos = if mag_resp.clicked() { mag_resp.interact_pointer_pos() } else { None };
    let z0 = app.multiplex_zoom_start;
    let z1 = (z0 + app.multiplex_zoom_span).min(1.0);

    for entry in &mut app.multiplex_pool {
        let t = (entry.seq_no.max(1) as f32 / seq_len as f32).clamp(0.0, 1.0);
        if t < z0 || t > z1 {
            continue;
        }
        let local_t = (t - z0) / (z1 - z0).max(0.001);
        let x = mag_rect.left() + 16.0 + local_t * (mag_rect.width() - 32.0);
        let (pts, col, hit_rect) = if entry.strand == PrimerStrand::Sense {
            (
                vec![egui::pos2(x - 7.0, mmid - 26.0), egui::pos2(x - 7.0, mmid - 6.0), egui::pos2(x + 9.0, mmid - 16.0)],
                egui::Color32::from_rgb(35, 110, 225),
                egui::Rect::from_center_size(egui::pos2(x, mmid - 16.0), egui::vec2(22.0, 26.0)),
            )
        } else {
            (
                vec![egui::pos2(x + 7.0, mmid + 26.0), egui::pos2(x + 7.0, mmid + 6.0), egui::pos2(x - 9.0, mmid + 16.0)],
                egui::Color32::from_rgb(210, 55, 50),
                egui::Rect::from_center_size(egui::pos2(x, mmid + 16.0), egui::vec2(22.0, 26.0)),
            )
        };
        if let Some(cp) = click_pos {
            if hit_rect.contains(cp) {
                entry.selected = !entry.selected;
            }
        }
        let fill = if entry.selected { col } else { egui::Color32::TRANSPARENT };
        mp.add(egui::Shape::convex_polygon(pts, fill, egui::Stroke::new(2.0_f32, col)));
        mp.text(
            egui::pos2(x, if entry.strand == PrimerStrand::Sense { mmid - 36.0 } else { mmid + 36.0 }),
            egui::Align2::CENTER_CENTER,
            &entry.name,
            egui::FontId::monospace(9.5),
            col,
        );
    }

    ui.separator();

    // Bottom split: Selected primers table + live pairwise Cross-Dimers
    ui.columns(2, |cols| {
        cols[0].label(egui::RichText::new(tr(zh, "Selected Primers Pool", "引物池（勾选参与多重交叉检验）")).strong());
        let mut remove_idx = None;
        egui::ScrollArea::vertical().id_salt("mp_table_scroll").show(&mut cols[0], |ui| {
            egui::Grid::new("mp_pool_grid").striped(true).spacing([8.0, 4.0]).show(ui, |ui| {
                for h in ["Use", "Name", "Strand", "Pos", "Len", "Seq", ""] {
                    ui.label(egui::RichText::new(h).strong());
                }
                ui.end_row();
                for (i, e) in app.multiplex_pool.iter_mut().enumerate() {
                    ui.checkbox(&mut e.selected, "");
                    ui.label(&e.name);
                    ui.label(e.strand.label());
                    ui.label(format!("{}", e.seq_no));
                    ui.label(format!("{}", e.sequence.len()));
                    ui.label(egui::RichText::new(&e.sequence).monospace().size(11.0));
                    if ui.small_button("✕").clicked() {
                        remove_idx = Some(i);
                    }
                    ui.end_row();
                }
            });
        });
        if let Some(i) = remove_idx {
            app.multiplex_pool.remove(i);
        }

        cols[1].label(egui::RichText::new(tr(zh, "Live Pairwise Cross-Dimer Analysis", "实时交叉二聚体检验")).strong());
        let chosen: Vec<&MultiplexPrimerEntry> = app.multiplex_pool.iter().filter(|e| e.selected).collect();
        egui::ScrollArea::vertical().id_salt("mp_cross_scroll").show(&mut cols[1], |ui| {
            let mut any_cd = false;
            for i in 0..chosen.len() {
                for j in i + 1..chosen.len() {
                    let cds = find_dimers(&chosen[i].sequence, &chosen[j].sequence, false, app.prefs.free_energy_temp_c);
                    if let Some(best) = cds.first() {
                        any_cd = true;
                        ui.group(|ui| {
                            ui.colored_label(
                                dg_badge_color(best.dg, best.is_3prime),
                                format!(
                                    "{} × {}  |  ΔG = {:.2} kcal/mol  {}",
                                    chosen[i].name,
                                    chosen[j].name,
                                    best.dg,
                                    if best.is_3prime { "⚠ 3' end" } else { "" }
                                ),
                            );
                            for l in &best.diagram_lines {
                                ui.label(egui::RichText::new(l).monospace().size(11.5));
                            }
                        });
                    }
                }
            }
            if !any_cd {
                ui.colored_label(
                    egui::Color32::from_rgb(40, 150, 75),
                    tr(zh, "No Cross Dimers Found among selected primers.", "当前所选引物之间未发现交叉二聚体。"),
                );
            }
        });
    });
}
