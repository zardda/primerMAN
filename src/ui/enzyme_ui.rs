use crate::bio::restriction::analyze_restriction_sites;
use crate::model::enzyme::OverhangType;
use crate::model::iupac::seq_number_at;
use crate::ui::app::{EnzymeViewTab, PrimerManApp};
use crate::ui::tr;
use eframe::egui;

pub fn draw(app: &mut PrimerManApp, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    ui.horizontal_wrapped(|ui| {
        if ui.button(egui::RichText::new(tr(zh, "▶ Analyze Sites", "▶ 分析酶切位点")).strong()).clicked() {
            if let Some(doc) = app.active_doc() {
                if let Some(dna) = doc.active_dna() {
                    let res = analyze_restriction_sites(&dna, doc.start_5p, &app.enzymes);
                    let cnt = res.hits.len();
                    let nc = res.non_cutters.len();
                    app.enzyme_result = Some(res);
                    app.set_status(format!("Restriction analysis: {} cutters, {} non-cutters", cnt, nc), false);
                } else {
                    app.set_status("Selected sequence must be DNA for Enzyme analysis.", true);
                }
            }
        }
        if ui.button(tr(zh, "Filter Enzymes...", "筛选内切酶...")).clicked() {
            app.show_enzyme_filter = true;
        }
        if ui.button(tr(zh, "Add Enzyme...", "新增酶...")).clicked() {
            app.enzyme_edit_idx = None;
            app.enzyme_edit_name = "NewEnzI".to_string();
            app.enzyme_edit_site = "G^AATTC".to_string();
            app.enzyme_edit_heat = false;
            app.show_enzyme_editor = true;
        }
        if ui.button(tr(zh, "Export CSV", "导出 CSV")).clicked() {
            if let Some(res) = &app.enzyme_result {
                if let Some(p) = rfd::FileDialog::new()
                    .set_file_name("restriction_sites.csv")
                    .add_filter("CSV", &["csv"])
                    .save_file()
                {
                    if let Err(e) = crate::platform::mod_exports::export_restriction_csv(res, &p) {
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
            app.enzymes.iter().filter(|e| e.selected).count(),
            app.enzymes.len()
        ));
    });

    ui.separator();

    // Dual-list selector
    ui.columns(3, |cols| {
        cols[0].horizontal(|ui| {
            ui.label(tr(zh, "All Enzymes:", "全部酶:"));
            ui.add(egui::TextEdit::singleline(&mut app.enzyme_search_query).desired_width(120.0).hint_text("Search..."));
        });
        let q = app.enzyme_search_query.trim().to_ascii_lowercase();
        let all_indices: Vec<usize> = app
            .enzymes
            .iter()
            .enumerate()
            .filter(|(_, e)| !e.selected && (q.is_empty() || e.name.to_ascii_lowercase().contains(&q) || e.site_raw.to_ascii_lowercase().contains(&q)))
            .map(|(i, _)| i)
            .collect();

        egui::ScrollArea::vertical().id_salt("enz_all_list").max_height(150.0).show(&mut cols[0], |ui| {
            for idx in all_indices {
                let lbl = format!("{:<12} {}", app.enzymes[idx].name, app.enzymes[idx].site_raw);
                let sel = app.enzyme_selected_all.contains(&idx);
                let resp = ui.selectable_label(sel, egui::RichText::new(lbl).monospace().size(12.0));
                if resp.double_clicked() {
                    app.enzymes[idx].selected = true;
                } else if resp.clicked() {
                    let ctrl = ui.input(|i| i.modifiers.ctrl || i.modifiers.mac_cmd);
                    if !ctrl {
                        app.enzyme_selected_all.clear();
                    }
                    if !app.enzyme_selected_all.contains(&idx) {
                        app.enzyme_selected_all.push(idx);
                    }
                    app.enzyme_last_all_click = Some(idx);
                }
            }
        });

        // Middle transfer buttons
        cols[1].vertical_centered(|ui| {
            ui.add_space(22.0);
            if ui.button(tr(zh, "Add ▶", "添加 ▶")).clicked() {
                for idx in app.enzyme_selected_all.drain(..) {
                    if let Some(e) = app.enzymes.get_mut(idx) {
                        e.selected = true;
                    }
                }
            }
            if ui.button(tr(zh, "◀ Remove", "◀ 移除")).clicked() {
                for idx in app.enzyme_selected_cur.drain(..) {
                    if let Some(e) = app.enzymes.get_mut(idx) {
                        e.selected = false;
                    }
                }
            }
            if ui.button(tr(zh, "Select All", "全选")).clicked() {
                for e in &mut app.enzymes {
                    e.selected = true;
                }
            }
            if ui.button(tr(zh, "Clear All", "清空")).clicked() {
                for e in &mut app.enzymes {
                    e.selected = false;
                }
            }
            if ui.button(tr(zh, "Edit Selected", "编辑选中")).clicked() {
                if let Some(&idx) = app.enzyme_selected_all.first().or(app.enzyme_selected_cur.first()) {
                    let e = &app.enzymes[idx];
                    app.enzyme_edit_idx = Some(idx);
                    app.enzyme_edit_name = e.name.clone();
                    app.enzyme_edit_site = e.site_raw.clone();
                    app.enzyme_edit_heat = e.heat_inactivated;
                    app.show_enzyme_editor = true;
                }
            }
        });

        cols[2].label(tr(zh, "Selected Enzymes:", "已选分析酶:"));
        let cur_indices: Vec<usize> = app
            .enzymes
            .iter()
            .enumerate()
            .filter(|(_, e)| e.selected)
            .map(|(i, _)| i)
            .collect();
        egui::ScrollArea::vertical().id_salt("enz_cur_list").max_height(150.0).show(&mut cols[2], |ui| {
            for idx in cur_indices {
                let lbl = format!("{:<12} {}", app.enzymes[idx].name, app.enzymes[idx].site_raw);
                let sel = app.enzyme_selected_cur.contains(&idx);
                let resp = ui.selectable_label(sel, egui::RichText::new(lbl).monospace().size(12.0));
                if resp.double_clicked() {
                    app.enzymes[idx].selected = false;
                } else if resp.clicked() {
                    let ctrl = ui.input(|i| i.modifiers.ctrl || i.modifiers.mac_cmd);
                    if !ctrl {
                        app.enzyme_selected_cur.clear();
                    }
                    if !app.enzyme_selected_cur.contains(&idx) {
                        app.enzyme_selected_cur.push(idx);
                    }
                    app.enzyme_last_cur_click = Some(idx);
                }
            }
        });
    });

    ui.separator();

    // Results tabs
    ui.horizontal(|ui| {
        ui.selectable_value(&mut app.enzyme_view_tab, EnzymeViewTab::Table, "Table");
        ui.selectable_value(&mut app.enzyme_view_tab, EnzymeViewTab::Sequence, "Sequence");
        ui.selectable_value(&mut app.enzyme_view_tab, EnzymeViewTab::Map, "Map");
        ui.selectable_value(&mut app.enzyme_view_tab, EnzymeViewTab::NonCutters, "Non-cutters");
        ui.separator();
        ui.label(tr(zh, "Max Cuts:", "最多切点数:"));
        for (val, lbl) in [(0, "All"), (1, "1"), (2, "2"), (3, "3"), (4, "≤4")] {
            ui.selectable_value(&mut app.enzyme_max_cuts, val, lbl);
        }
    });

    let Some(res) = app.enzyme_result.clone() else {
        ui.label(tr(zh, "Click 'Analyze Sites' to scan the active DNA sequence.", "点击“分析酶切位点”开始扫描当前 DNA 序列。"));
        return;
    };

    let filtered_hits: Vec<_> = res
        .hits
        .iter()
        .filter(|h| app.enzyme_max_cuts == 0 || h.sites.len() <= app.enzyme_max_cuts)
        .collect();

    egui::ScrollArea::both().auto_shrink([false, false]).show(ui, |ui| {
        match app.enzyme_view_tab {
            EnzymeViewTab::Table => {
                egui::Grid::new("enz_res_grid").striped(true).spacing([14.0, 4.0]).show(ui, |ui| {
                    for h in ["Enzyme", "Recognition Site", "Overhang", "Cuts", "Cut Positions (5' Seq No)"] {
                        ui.label(egui::RichText::new(h).strong());
                    }
                    ui.end_row();
                    for hit in filtered_hits {
                        ui.label(&hit.enzyme.name);
                        ui.label(egui::RichText::new(&hit.enzyme.site_raw).monospace());
                        ui.label(format!("{} {}", hit.enzyme.overhang_type.label(), hit.enzyme.overhang_seq));
                        let cnt_s = if hit.truncated_at_50 {
                            "50+ (cap)".to_string()
                        } else {
                            hit.sites.len().to_string()
                        };
                        ui.label(cnt_s);
                        let pos_s: Vec<String> = hit
                            .sites
                            .iter()
                            .map(|s| format!("{}{}", s.cut_pos_seq_no, if s.strand_sense { "" } else { "'" }))
                            .collect();
                        ui.label(egui::RichText::new(pos_s.join(", ")).monospace());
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
                            let mut labels: Vec<String> = Vec::new();
                            for hit in &filtered_hits {
                                for s in &hit.sites {
                                    if s.pos_0based >= pos && s.pos_0based < end {
                                        labels.push(format!("{}({})", hit.enzyme.name, s.cut_pos_seq_no));
                                    }
                                }
                            }
                            if !labels.is_empty() {
                                ui.colored_label(
                                    egui::Color32::from_rgb(35, 110, 210),
                                    egui::RichText::new(format!("       {}", labels.join("  "))).monospace().size(11.0),
                                );
                            }
                            ui.label(
                                egui::RichText::new(format!("{:>6} {}", seq_number_at(doc.start_5p, pos), &dna[pos..end]))
                                    .monospace(),
                            );
                            pos += per_line;
                        }
                    }
                }
            }
            EnzymeViewTab::Map => {
                let seq_len = app.active_doc().map(|d| d.active_seq().len()).unwrap_or(1).max(1);
                let map_h = (40.0 + filtered_hits.len() as f32 * 20.0).max(180.0);
                let (rect, _) = ui.allocate_exact_size(egui::vec2(ui.available_width().max(500.0), map_h), egui::Sense::hover());
                let p = ui.painter_at(rect);
                p.rect_filled(rect, 4.0, if app.prefs.dark_mode { egui::Color32::from_gray(24) } else { egui::Color32::WHITE });
                let x0 = rect.left() + 100.0;
                let x1 = rect.right() - 20.0;
                let map_x = |pos0: usize| x0 + (pos0 as f32 / seq_len as f32) * (x1 - x0);
                p.line_segment([egui::pos2(x0, rect.top() + 22.0), egui::pos2(x1, rect.top() + 22.0)], egui::Stroke::new(3.0_f32, egui::Color32::GRAY));
                p.text(egui::pos2(x0, rect.top() + 10.0), egui::Align2::LEFT_CENTER, "1", egui::FontId::monospace(10.0), egui::Color32::GRAY);
                p.text(egui::pos2(x1, rect.top() + 10.0), egui::Align2::RIGHT_CENTER, format!("{} bp", seq_len), egui::FontId::monospace(10.0), egui::Color32::GRAY);

                for (row, hit) in filtered_hits.iter().enumerate() {
                    let y = rect.top() + 36.0 + row as f32 * 20.0;
                    p.text(egui::pos2(rect.left() + 8.0, y), egui::Align2::LEFT_CENTER, &hit.enzyme.name, egui::FontId::monospace(11.0), if app.prefs.dark_mode { egui::Color32::WHITE } else { egui::Color32::BLACK });
                    p.line_segment([egui::pos2(x0, y), egui::pos2(x1, y)], egui::Stroke::new(0.6_f32, egui::Color32::from_gray(190)));
                    for s in &hit.sites {
                        let sx = map_x(s.pos_0based);
                        p.line_segment([egui::pos2(sx, y - 6.0), egui::pos2(sx, y + 6.0)], egui::Stroke::new(1.8_f32, egui::Color32::from_rgb(205, 50, 45)));
                    }
                }
            }
            EnzymeViewTab::NonCutters => {
                if res.non_cutters.is_empty() {
                    ui.label(tr(zh, "There are no non-cutters in the selected set.", "当前酶集中没有非切割酶。"));
                } else {
                    ui.label(format!("{} non-cutting enzymes:", res.non_cutters.len()));
                    ui.horizontal_wrapped(|ui| {
                        for e in &res.non_cutters {
                            ui.label(egui::RichText::new(format!("{} ({})", e.name, e.site_raw)).monospace());
                        }
                    });
                }
            }
        }
    });
}

pub fn draw_dialogs(app: &mut PrimerManApp, ctx: &egui::Context) {
    let zh = app.is_zh();
    if app.show_enzyme_filter {
        let mut open = app.show_enzyme_filter;
        egui::Window::new(tr(zh, "Filter Enzymes", "内切酶筛选器"))
            .open(&mut open)
            .resizable(false)
            .show(ctx, |ui| {
                ui.label(tr(zh, "Recognition Site Length (bp):", "识别位点长度 (bp):"));
                ui.horizontal_wrapped(|ui| {
                    for l in 4..=13 {
                        ui.checkbox(&mut app.enzyme_filter.lengths[l], format!("{}", l));
                    }
                });
                ui.separator();
                ui.label(tr(zh, "Overhang Type:", "粘性末端类型:"));
                ui.horizontal(|ui| {
                    ui.checkbox(&mut app.enzyme_filter.allow_blunt, "Blunt");
                    ui.checkbox(&mut app.enzyme_filter.allow_5prime, "5' overhang");
                    ui.checkbox(&mut app.enzyme_filter.allow_3prime, "3' overhang");
                });
                ui.horizontal(|ui| {
                    ui.label(tr(zh, "Overhang Seq:", "突出端序列:"));
                    ui.add(egui::TextEdit::singleline(&mut app.enzyme_filter.overhang_seq_pattern).desired_width(100.0));
                });
                ui.checkbox(&mut app.enzyme_filter.heat_inactivated_only, tr(zh, "Heat inactivated only", "仅热失活酶"));
                ui.separator();
                if ui.button(tr(zh, "Apply Filter to Selected Set", "应用筛选到当前酶集")).clicked() {
                    let mut count = 0usize;
                    for e in &mut app.enzymes {
                        e.selected = app.enzyme_filter.matches(e);
                        if e.selected {
                            count += 1;
                        }
                    }
                    app.set_status(format!("Filter matched {} enzymes.", count), false);
                }
            });
        app.show_enzyme_filter = open;
    }

    if app.show_enzyme_editor {
        let mut open = app.show_enzyme_editor;
        let mut close_now = false;
        let title = if app.enzyme_edit_idx.is_some() { "Edit Enzyme" } else { "Add Enzyme" };
        egui::Window::new(title).open(&mut open).resizable(false).show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label("Name:");
                ui.text_edit_singleline(&mut app.enzyme_edit_name);
            });
            ui.horizontal(|ui| {
                ui.label("Site (use ^ for cut):");
                ui.text_edit_singleline(&mut app.enzyme_edit_site);
            });
            ui.checkbox(&mut app.enzyme_edit_heat, "Heat inactivated");
            let preview = crate::model::enzyme::RestrictionEnzyme::from_raw(
                app.enzyme_edit_name.clone(),
                app.enzyme_edit_site.clone(),
                app.enzyme_edit_heat,
                true,
            );
            ui.label(format!(
                "Derived: {} ({}) | Overhang: {:?} {}",
                preview.recognition_seq, preview.site_len, preview.overhang_type, preview.overhang_seq
            ));
            let _ = OverhangType::Blunt;
            ui.horizontal(|ui| {
                if ui.button("Save").clicked() && !app.enzyme_edit_name.trim().is_empty() {
                    if let Some(idx) = app.enzyme_edit_idx {
                        app.enzymes[idx] = preview;
                    } else {
                        app.enzymes.push(preview);
                    }
                    close_now = true;
                }
                if let Some(idx) = app.enzyme_edit_idx {
                    if ui.button("Delete").clicked() {
                        app.enzymes.remove(idx);
                        app.enzyme_selected_all.clear();
                        app.enzyme_selected_cur.clear();
                        close_now = true;
                    }
                }
            });
        });
        app.show_enzyme_editor = open && !close_now;
    }
}
