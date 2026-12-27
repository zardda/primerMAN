use crate::bio::motif_scan::analyze_motifs;
use crate::model::iupac::seq_number_at;
use crate::model::motif::BioMotif;
use crate::ui::app::{EnzymeViewTab, PrimerManApp};
use crate::ui::tr;
use eframe::egui;

pub fn draw(app: &mut PrimerManApp, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    ui.horizontal_wrapped(|ui| {
        if ui.button(egui::RichText::new(tr(zh, "▶ Analyze Motifs", "▶ 分析模体位点")).strong()).clicked() {
            if let Some(doc) = app.active_doc() {
                if let Some(dna) = doc.active_dna() {
                    let res = analyze_motifs(&dna, doc.start_5p, &app.motifs);
                    let cnt = res.hits.len();
                    let abs = res.absent.len();
                    app.motif_result = Some(res);
                    app.set_status(format!("Motif analysis: {} found, {} absent", cnt, abs), false);
                } else {
                    app.set_status("Selected sequence must be DNA for Motif analysis.", true);
                }
            }
        }
        if ui.button(tr(zh, "Add Motif...", "新增模体...")).clicked() {
            app.motif_edit_idx = None;
            app.motif_edit_name = "NewMotif".to_string();
            app.motif_edit_pattern = "TATAAT".to_string();
            app.motif_edit_desc.clear();
            app.show_motif_editor = true;
        }
        if ui.button(tr(zh, "Export CSV", "导出 CSV")).clicked() {
            if let Some(res) = &app.motif_result {
                if let Some(p) = rfd::FileDialog::new()
                    .set_file_name("motif_sites.csv")
                    .add_filter("CSV", &["csv"])
                    .save_file()
                {
                    if let Err(e) = crate::platform::mod_exports::export_motif_csv(res, &p) {
                        app.set_status(e, true);
                    } else {
                        app.set_status(format!("Exported {}", p.display()), false);
                    }
                }
            }
        }
        ui.separator();
        ui.label(format!(
            "{}: {} / {}",
            tr(zh, "Selected", "已选"),
            app.motifs.iter().filter(|m| m.selected).count(),
            app.motifs.len()
        ));
    });

    ui.separator();

    ui.columns(3, |cols| {
        cols[0].horizontal(|ui| {
            ui.label(tr(zh, "All Motifs:", "全部模体:"));
            ui.add(egui::TextEdit::singleline(&mut app.motif_search_query).desired_width(120.0).hint_text("Search..."));
        });
        let q = app.motif_search_query.trim().to_ascii_lowercase();
        let all_idx: Vec<usize> = app
            .motifs
            .iter()
            .enumerate()
            .filter(|(_, m)| !m.selected && (q.is_empty() || m.name.to_ascii_lowercase().contains(&q) || m.pattern.to_ascii_lowercase().contains(&q)))
            .map(|(i, _)| i)
            .collect();
        egui::ScrollArea::vertical().id_salt("mot_all").max_height(150.0).show(&mut cols[0], |ui| {
            for idx in all_idx {
                let lbl = format!("{:<12} {}", app.motifs[idx].name, app.motifs[idx].pattern);
                let sel = app.motif_selected_all.contains(&idx);
                let resp = ui.selectable_label(sel, egui::RichText::new(lbl).monospace().size(12.0));
                if resp.double_clicked() {
                    app.motifs[idx].selected = true;
                } else if resp.clicked() {
                    let ctrl = ui.input(|i| i.modifiers.ctrl || i.modifiers.mac_cmd);
                    if !ctrl {
                        app.motif_selected_all.clear();
                    }
                    if !app.motif_selected_all.contains(&idx) {
                        app.motif_selected_all.push(idx);
                    }
                    app.motif_last_all_click = Some(idx);
                }
            }
        });

        cols[1].vertical_centered(|ui| {
            ui.add_space(22.0);
            if ui.button(tr(zh, "Add ▶", "添加 ▶")).clicked() {
                for idx in app.motif_selected_all.drain(..) {
                    if let Some(m) = app.motifs.get_mut(idx) {
                        m.selected = true;
                    }
                }
            }
            if ui.button(tr(zh, "◀ Remove", "◀ 移除")).clicked() {
                for idx in app.motif_selected_cur.drain(..) {
                    if let Some(m) = app.motifs.get_mut(idx) {
                        m.selected = false;
                    }
                }
            }
            if ui.button(tr(zh, "Select All", "全选")).clicked() {
                for m in &mut app.motifs {
                    m.selected = true;
                }
            }
            if ui.button(tr(zh, "Clear All", "清空")).clicked() {
                for m in &mut app.motifs {
                    m.selected = false;
                }
            }
            if ui.button(tr(zh, "Edit Selected", "编辑选中")).clicked() {
                if let Some(&idx) = app.motif_selected_cur.first().or(app.motif_selected_all.first()) {
                    let m = &app.motifs[idx];
                    app.motif_edit_idx = Some(idx);
                    app.motif_edit_name = m.name.clone();
                    app.motif_edit_pattern = m.pattern.clone();
                    app.motif_edit_desc = m.description.clone();
                    app.show_motif_editor = true;
                }
            }
        });

        cols[2].label(tr(zh, "Selected Motifs:", "已选模体:"));
        let cur_idx: Vec<usize> = app
            .motifs
            .iter()
            .enumerate()
            .filter(|(_, m)| m.selected)
            .map(|(i, _)| i)
            .collect();
        egui::ScrollArea::vertical().id_salt("mot_cur").max_height(150.0).show(&mut cols[2], |ui| {
            for idx in cur_idx {
                let lbl = format!("{:<12} {}", app.motifs[idx].name, app.motifs[idx].pattern);
                let sel = app.motif_selected_cur.contains(&idx);
                let resp = ui.selectable_label(sel, egui::RichText::new(lbl).monospace().size(12.0));
                if resp.double_clicked() {
                    app.motifs[idx].selected = false;
                } else if resp.clicked() {
                    let ctrl = ui.input(|i| i.modifiers.ctrl || i.modifiers.mac_cmd);
                    if !ctrl {
                        app.motif_selected_cur.clear();
                    }
                    if !app.motif_selected_cur.contains(&idx) {
                        app.motif_selected_cur.push(idx);
                    }
                    app.motif_last_cur_click = Some(idx);
                }
            }
        });
    });

    ui.separator();

    ui.horizontal(|ui| {
        ui.selectable_value(&mut app.motif_view_tab, EnzymeViewTab::Table, "Table");
        ui.selectable_value(&mut app.motif_view_tab, EnzymeViewTab::Sequence, "Sequence");
        ui.selectable_value(&mut app.motif_view_tab, EnzymeViewTab::Map, "Map");
        ui.selectable_value(&mut app.motif_view_tab, EnzymeViewTab::NonCutters, "Motifs Absent");
        ui.separator();
        ui.label(tr(zh, "Max Sites:", "最多位点数:"));
        for (val, lbl) in [(0, "All"), (1, "1"), (2, "2"), (3, "3"), (4, "≤4")] {
            ui.selectable_value(&mut app.motif_max_sites, val, lbl);
        }
    });

    let Some(res) = app.motif_result.clone() else {
        ui.label(tr(zh, "Click 'Analyze Motifs' to scan the active DNA sequence.", "点击“分析模体位点”开始扫描。"));
        return;
    };

    let filtered: Vec<_> = res
        .hits
        .iter()
        .filter(|h| app.motif_max_sites == 0 || h.sites.len() <= app.motif_max_sites)
        .collect();

    egui::ScrollArea::both().auto_shrink([false, false]).show(ui, |ui| match app.motif_view_tab {
        EnzymeViewTab::Table => {
            egui::Grid::new("mot_res_grid").striped(true).spacing([12.0, 4.0]).show(ui, |ui| {
                for h in ["Motif", "Pattern", "Count", "Positions", "Description"] {
                    ui.label(egui::RichText::new(h).strong());
                }
                ui.end_row();
                for hit in filtered {
                    ui.label(&hit.motif.name);
                    ui.label(egui::RichText::new(&hit.motif.pattern).monospace());
                    ui.label(if hit.truncated_at_50 { "50+ (cap)".to_string() } else { hit.sites.len().to_string() });
                    let pos_s: Vec<String> = hit
                        .sites
                        .iter()
                        .map(|s| format!("{}{}", s.seq_no, if s.strand_sense { "+" } else { "-" }))
                        .collect();
                    ui.label(egui::RichText::new(pos_s.join(", ")).monospace());
                    ui.label(&hit.motif.description);
                    ui.end_row();
                }
            });
        }
        EnzymeViewTab::Sequence => {
            if let Some(doc) = app.active_doc() {
                if let Some(dna) = doc.active_dna() {
                    let per_line = 70usize;
                    let mut pos = 0usize;
                    while pos < dna.len() {
                        let end = (pos + per_line).min(dna.len());
                        let labels: Vec<String> = filtered
                            .iter()
                            .flat_map(|h| {
                                h.sites.iter().filter(move |s| s.pos_0based >= pos && s.pos_0based < end).map(move |s| format!("{}({})", h.motif.name, s.seq_no))
                            })
                            .collect();
                        if !labels.is_empty() {
                            ui.colored_label(
                                egui::Color32::from_rgb(130, 55, 175),
                                egui::RichText::new(format!("       {}", labels.join("  "))).monospace().size(11.0),
                            );
                        }
                        ui.label(egui::RichText::new(format!("{:>6} {}", seq_number_at(doc.start_5p, pos), &dna[pos..end])).monospace());
                        pos += per_line;
                    }
                }
            }
        }
        EnzymeViewTab::Map => {
            let seq_len = app.active_doc().map(|d| d.active_seq().len()).unwrap_or(1).max(1);
            let h = (40.0 + filtered.len() as f32 * 20.0).max(180.0);
            let (rect, _) = ui.allocate_exact_size(egui::vec2(ui.available_width().max(500.0), h), egui::Sense::hover());
            let p = ui.painter_at(rect);
            p.rect_filled(rect, 4.0, if app.prefs.dark_mode { egui::Color32::from_gray(24) } else { egui::Color32::WHITE });
            let x0 = rect.left() + 100.0;
            let x1 = rect.right() - 20.0;
            p.line_segment([egui::pos2(x0, rect.top() + 22.0), egui::pos2(x1, rect.top() + 22.0)], egui::Stroke::new(3.0_f32, egui::Color32::GRAY));
            for (row, hit) in filtered.iter().enumerate() {
                let y = rect.top() + 36.0 + row as f32 * 20.0;
                p.text(egui::pos2(rect.left() + 8.0, y), egui::Align2::LEFT_CENTER, &hit.motif.name, egui::FontId::monospace(11.0), if app.prefs.dark_mode { egui::Color32::WHITE } else { egui::Color32::BLACK });
                p.line_segment([egui::pos2(x0, y), egui::pos2(x1, y)], egui::Stroke::new(0.6_f32, egui::Color32::from_gray(190)));
                for s in &hit.sites {
                    let sx = x0 + (s.pos_0based as f32 / seq_len as f32) * (x1 - x0);
                    p.line_segment([egui::pos2(sx, y - 6.0), egui::pos2(sx, y + 6.0)], egui::Stroke::new(1.8_f32, egui::Color32::from_rgb(140, 60, 190)));
                }
            }
        }
        EnzymeViewTab::NonCutters => {
            if res.absent.is_empty() {
                ui.label(tr(zh, "All selected motifs are present.", "所有已选模体均存在。"));
            } else {
                ui.horizontal_wrapped(|ui| {
                    for m in &res.absent {
                        ui.label(egui::RichText::new(format!("{} ({})", m.name, m.pattern)).monospace());
                    }
                });
            }
        }
    });
}

pub fn draw_dialogs(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_motif_editor {
        return;
    }
    let mut open = app.show_motif_editor;
    let mut close_now = false;
    let title = if app.motif_edit_idx.is_some() { "Edit Motif" } else { "Add Motif" };
    egui::Window::new(title).open(&mut open).resizable(false).show(ctx, |ui| {
        ui.horizontal(|ui| {
            ui.label("Name:");
            ui.text_edit_singleline(&mut app.motif_edit_name);
        });
        ui.horizontal(|ui| {
            ui.label("Pattern:");
            ui.text_edit_singleline(&mut app.motif_edit_pattern);
        });
        ui.label("Description:");
        ui.add(egui::TextEdit::multiline(&mut app.motif_edit_desc).desired_rows(2));
        ui.horizontal(|ui| {
            if ui.button("Save").clicked() && !app.motif_edit_name.trim().is_empty() {
                let m = BioMotif {
                    name: app.motif_edit_name.trim().to_string(),
                    pattern: app.motif_edit_pattern.trim().to_ascii_uppercase(),
                    description: app.motif_edit_desc.trim().to_string(),
                    selected: true,
                };
                if let Some(idx) = app.motif_edit_idx {
                    app.motifs[idx] = m;
                } else {
                    app.motifs.push(m);
                }
                close_now = true;
            }
            if let Some(idx) = app.motif_edit_idx {
                if ui.button("Delete").clicked() {
                    app.motifs.remove(idx);
                    app.motif_selected_all.clear();
                    app.motif_selected_cur.clear();
                    close_now = true;
                }
            }
        });
    });
    app.show_motif_editor = open && !close_now;
}
