use crate::bio::oligo_tools::{
    calc_oligo_tm, complementarity_with_dna, fold_dna_mfe_zuker, run_mispriming_analysis,
    two_primer_complementarity,
};
use crate::model::database::{DatabasePrimer, OrderOligoRow};
use crate::model::iupac::sanitize_dna;
use crate::model::oligo::OligoRecord;
use crate::model::primer::PrimerStrand;
use crate::model::whiteboard::{CardAnnotation, CardColor, CardKind, WhiteboardCard};
use crate::ui::app::{PrimerManApp, WorkspaceTab};
use crate::ui::oligo_ui::OligoSubTab;
use crate::ui::whiteboard_ui::WhiteboardViewMode;
use crate::ui::tr;
use eframe::egui;

fn send_db_primers_to_whiteboard(app: &mut PrimerManApp, indices: &[usize], jump: bool) {
    let set_name = app.db_store.active_set().name.clone();
    let primers: Vec<DatabasePrimer> = indices
        .iter()
        .filter_map(|&i| app.db_store.active_set().primers.get(i).cloned())
        .collect();
    if primers.is_empty() {
        return;
    }

    let tm_params = app.oligo_tools.tm_params.clone();
    let base_y = app
        .whiteboard
        .doc
        .cards
        .iter()
        .map(|c| c.y + c.height)
        .fold(40.0_f32, f32::max)
        + if app.whiteboard.doc.cards.is_empty() { 0.0 } else { 40.0 };

    let cols = 3usize;
    let mut added = 0usize;
    let mut skipped = 0usize;
    let mut first_id: Option<String> = None;

    for p in primers {
        let dup = app.whiteboard.doc.cards.iter().any(|c| {
            c.kind == CardKind::Primer
                && c.title == p.name
                && c.sequence.eq_ignore_ascii_case(&p.sequence)
        });
        if dup {
            skipped += 1;
            continue;
        }
        let col = added % cols;
        let row = added / cols;
        let x = 40.0 + (col as f32) * 360.0;
        let y = base_y + (row as f32) * 255.0;
        let id = app.whiteboard.doc.alloc_card_id();
        let tm_r = calc_oligo_tm(&p.sequence, &tm_params);
        let mut card = WhiteboardCard::new(id.clone(), CardKind::Primer, p.name.clone(), x, y);
        card.strand = Some(p.strand);
        card.color_tag = if p.strand == PrimerStrand::Sense {
            CardColor::Blue
        } else {
            CardColor::Purple
        };
        card.sequence = p.sequence.clone();
        card.annotation = CardAnnotation {
            purpose: if p.notes.trim().is_empty() {
                format!("From DB: {}", set_name)
            } else {
                p.notes.clone()
            },
            annealing_temp: format!("{:.1} °C", tm_r.thermo_tm),
            mutation_note: String::new(),
        };
        card.body = format!(
            "DB: {} | {} nt | GC {:.1}% | Tm {:.1}°C | {}",
            set_name,
            p.sequence.len(),
            tm_r.gc_pct,
            tm_r.thermo_tm,
            p.purification
        );
        if first_id.is_none() {
            first_id = Some(id);
        }
        app.whiteboard.doc.cards.push(card);
        added += 1;
    }

    if added > 0 {
        app.whiteboard.doc.dirty = true;
        if let Some(fid) = first_id {
            app.whiteboard.selected_card_id = Some(fid);
        }
    }
    if jump {
        app.whiteboard.view_mode = WhiteboardViewMode::Canvas;
        app.active_tab = WorkspaceTab::Whiteboard;
    }
    let msg = if skipped > 0 {
        format!(
            "已导入 {} 条引物到白板画布（跳过 {} 条重复）",
            added, skipped
        )
    } else {
        format!("已导入 {} 条引物到白板画布", added)
    };
    app.set_status(msg, false);
}

fn send_db_primer_to_oligo_tools(
    app: &mut PrimerManApp,
    idx: usize,
    target_tab: OligoSubTab,
) {
    let primers = &app.db_store.active_set().primers;
    let Some(p) = primers.get(idx).cloned() else {
        return;
    };
    // Pick a smart opposite-strand partner for pairwise checks (adjacent first, then first match)
    let partner = [idx.checked_add(1), idx.checked_sub(1)]
        .into_iter()
        .flatten()
        .find_map(|pi| primers.get(pi).filter(|x| x.strand != p.strand))
        .or_else(|| primers.iter().find(|x| x.strand != p.strand))
        .cloned();

    app.oligo_tools.primer1 = p.sequence.clone();
    if let Some(p2) = partner {
        app.oligo_tools.primer2 = p2.sequence;
    }

    let tm_res = calc_oligo_tm(&p.sequence, &app.oligo_tools.tm_params);
    let thermo_tm = tm_res.thermo_tm;
    let hyb_tm = tm_res.hyb_tm;
    let wallace_tm = tm_res.gc_at_tm;
    app.oligo_tools.tm_result = Some(tm_res);

    let active_dna = app.active_doc().and_then(|d| d.active_dna());
    let summary = match target_tab {
        OligoSubTab::MeltingTemp => format!(
            "已载入 '{}' 进行三算法 Tm 鉴定 (Thermo {:.1}°C / Hyb {:.1}°C / GC+AT {:.1}°C)",
            p.name, thermo_tm, hyb_tm, wallace_tm
        ),
        OligoSubTab::SelfComp => {
            let mfe = fold_dna_mfe_zuker(&p.sequence);
            let dg = mfe.min_dg_kcal;
            app.oligo_tools.mfe_result = Some(mfe);
            app.oligo_tools.fold_zoom = 1.0;
            app.oligo_tools.fold_pan = egui::Vec2::ZERO;
            app.oligo_tools.fold_rotation_deg = 0.0;
            app.oligo_tools.fold_arc_mode = false;
            format!("已载入 '{}' 进行 Zuker MFE 2D 折叠鉴定 (ΔG = {:.2} kcal/mol)", p.name, dg)
        }
        OligoSubTab::Complementarity => {
            let two = two_primer_complementarity(
                &p.sequence,
                &app.oligo_tools.primer2,
                app.prefs.free_energy_temp_c,
            );
            let dg = two.cont_dg;
            app.oligo_tools.two_primer_res = Some(two);
            if let Some(dna) = &active_dna {
                app.oligo_tools.dna_comp_hits =
                    complementarity_with_dna(&p.sequence, dna, app.oligo_tools.dna_comp_min_len);
            }
            format!("已载入 '{}' 进行双引物/模板互补分析 (连续 ΔG = {:.2} kcal/mol)", p.name, dg)
        }
        OligoSubTab::Mispriming => {
            if let Some(dna) = &active_dna {
                let hits = run_mispriming_analysis(
                    &p.sequence,
                    dna,
                    &app.oligo_tools.mispriming_params,
                );
                let n = hits.len();
                app.oligo_tools.mispriming_hits = hits;
                format!("已载入 '{}' 进行错配引发分析，命中 {} 个位点", p.name, n)
            } else {
                format!("已载入 '{}' 进行错配引发分析（请先在序列管理打开模板 DNA）", p.name)
            }
        }
        _ => format!("已载入 '{}' 到引物分析工具", p.name),
    };

    app.oligo_tools.sub_tab = target_tab;
    app.active_tab = WorkspaceTab::OligoTools;
    app.set_status(summary, false);
}

pub fn draw(app: &mut PrimerManApp, ui: &mut egui::Ui) {
    let zh = app.is_zh();

    // Database set selector & management
    ui.horizontal_wrapped(|ui| {
        ui.label(egui::RichText::new(tr(zh, "Database:", "数据库:")).strong());
        let names: Vec<String> = app.db_store.sets.iter().map(|s| s.name.clone()).collect();
        let cur_name = names.get(app.db_store.active_idx).cloned().unwrap_or_default();
        egui::ComboBox::from_id_salt("db_set_combo")
            .selected_text(cur_name)
            .show_ui(ui, |ui| {
                for (i, n) in names.iter().enumerate() {
                    if ui.selectable_value(&mut app.db_store.active_idx, i, n).clicked() {
                        app.db_selected_primer_idx = None;
                    }
                }
            });
        ui.add(egui::TextEdit::singleline(&mut app.db_new_set_name).desired_width(110.0).hint_text("New DB name"));
        if ui.button(tr(zh, "Add DB", "新建库")).clicked() {
            let n = app.db_new_set_name.clone();
            match app.db_store.add_set(n) {
                Ok(()) => {
                    app.db_new_set_name.clear();
                    let _ = app.db_store.save();
                }
                Err(e) => app.set_status(e, true),
            }
        }
        if ui.button(tr(zh, "Delete DB", "删库")).clicked() {
            if let Err(e) = app.db_store.delete_active_set() {
                app.set_status(e, true);
            } else {
                let _ = app.db_store.save();
            }
        }
        if ui.button(tr(zh, "Save DB", "保存库")).clicked() {
            match app.db_store.save() {
                Ok(()) => app.set_status("Primer database saved.", false),
                Err(e) => app.set_status(e, true),
            }
        }
    });

    ui.horizontal_wrapped(|ui| {
        if ui.button(tr(zh, "+ Add Primer", "+ 添加引物")).clicked() {
            app.db_editing_idx = None;
            app.db_add_name = format!("P{}", app.db_store.active_set().primers.len() + 1);
            app.db_add_seq.clear();
            app.db_add_notes.clear();
            app.show_db_add_dialog = true;
        }
        if ui.button(tr(zh, "Get Marked from Search", "导入搜索结果中已勾选引物")).clicked() {
            let marked: Vec<_> = app
                .search_results
                .pairs
                .iter()
                .filter(|p| p.marked)
                .cloned()
                .collect();
            let set = app.db_store.active_set_mut();
            let mut count = 0usize;
            for p in marked {
                for (prefix, pr) in [("S", &p.sense), ("AS", &p.antisense)] {
                    if !set.primers.iter().any(|x| x.sequence == pr.sequence) {
                        set.primers.push(DatabasePrimer {
                            name: format!("{}_{}", prefix, pr.seq_no),
                            strand: pr.strand,
                            seq_no: pr.seq_no,
                            sequence: pr.sequence.clone(),
                            notes: format!("Pair {}bp Ta {:.1}C", p.product_length, p.ta_opt),
                            purification: "Desalt".to_string(),
                        });
                        count += 1;
                    }
                }
            }
            let _ = app.db_store.save();
            app.set_status(format!("Imported {} primers from marked search pairs.", count), false);
        }
        if ui.button(tr(zh, "Export Current Pair", "存入当前引物对")).clicked() {
            if let Some(pair) = app.current_pair.clone() {
                let set = app.db_store.active_set_mut();
                for (prefix, pr) in [("S", &pair.sense), ("AS", &pair.antisense)] {
                    if !set.primers.iter().any(|x| x.sequence == pr.sequence) {
                        set.primers.push(DatabasePrimer {
                            name: format!("{}_{}", prefix, pr.seq_no),
                            strand: pr.strand,
                            seq_no: pr.seq_no,
                            sequence: pr.sequence.clone(),
                            notes: "From current pair".to_string(),
                            purification: "Desalt".to_string(),
                        });
                    }
                }
                let _ = app.db_store.save();
                app.set_status("Saved current pair into primer database.", false);
            }
        }
        if ui.button(tr(zh, "Load Selected into Main", "载入选中引物到主视图")).clicked() {
            if let Some(idx) = app.db_selected_primer_idx {
                if let Some(p) = app.db_store.active_set().primers.get(idx).cloned() {
                    if let Some(doc) = app.active_doc() {
                        if let Some(dna) = doc.active_dna() {
                            let pos0 = crate::model::iupac::idx_from_seq_number(doc.start_5p, p.seq_no, dna.len()).unwrap_or(0);
                            let extras = app.extra_false_priming_templates();
                            let analysis = crate::bio::structure::analyze_primer(&p.sequence, p.strand, pos0, &dna, doc.start_5p, &extras, &app.prefs);
                            if let Some(pair) = app.current_pair.take() {
                                app.current_pair = Some(match p.strand {
                                    PrimerStrand::Sense => crate::bio::structure::analyze_primer_pair(analysis, pair.antisense, &dna, &app.prefs),
                                    PrimerStrand::AntiSense => crate::bio::structure::analyze_primer_pair(pair.sense, analysis, &dna, &app.prefs),
                                });
                            }
                            app.set_status(format!("Loaded '{}' into Primer window.", p.name), false);
                        }
                    }
                }
            }
        }
        if ui.button(egui::RichText::new(tr(zh, "📦 Order Primers (Synthesis Form)...", "📦 生成合成订购单...")).strong()).clicked() {
            app.order_form.oligos = app
                .db_store
                .active_set()
                .primers
                .iter()
                .map(|p| OrderOligoRow {
                    name: p.name.clone(),
                    sequence: p.sequence.clone(),
                    purification: p.purification.clone(),
                    scale: "25 nmol".to_string(),
                })
                .collect();
            app.show_order_form = true;
        }
    });

    // One-click bridge row from Primer Database into Oligo Analysis Tools
    ui.horizontal_wrapped(|ui| {
        ui.label(egui::RichText::new(tr(zh, "One-click Analysis:", "一键鉴定:")).strong());
        let has_primers = !app.db_store.active_set().primers.is_empty();
        let target_idx = app.db_selected_primer_idx.unwrap_or(0);
        if ui
            .add_enabled(
                has_primers,
                egui::Button::new(tr(zh, "🌡 Analyze Tm (3 Methods)", "🌡 退火温度 (Tm) 鉴定")),
            )
            .on_hover_text(tr(
                zh,
                "Send selected primer (or first primer) to 3-method Tm calculator",
                "将选中引物（默认首条）一键发送到三算法 Tm 鉴定",
            ))
            .clicked()
        {
            send_db_primer_to_oligo_tools(app, target_idx, OligoSubTab::MeltingTemp);
        }
        if ui
            .add_enabled(
                has_primers,
                egui::Button::new(tr(zh, "🧬 2D Fold (MFE)", "🧬 2D 折叠鉴定")),
            )
            .on_hover_text(tr(
                zh,
                "Send selected primer to Zuker MFE 2D stem-loop folding",
                "将选中引物一键发送到 Zuker MFE 2D 茎环折叠",
            ))
            .clicked()
        {
            send_db_primer_to_oligo_tools(app, target_idx, OligoSubTab::SelfComp);
        }
        if ui
            .add_enabled(
                has_primers,
                egui::Button::new(tr(zh, "🔗 Complementarity", "🔗 双引物/模板互补")),
            )
            .on_hover_text(tr(
                zh,
                "Auto-pair opposite-strand partner and analyze complementarity",
                "自动匹配异链配对引物并执行互补分析",
            ))
            .clicked()
        {
            send_db_primer_to_oligo_tools(app, target_idx, OligoSubTab::Complementarity);
        }
        if ui
            .add_enabled(
                has_primers,
                egui::Button::new(tr(zh, "🎯 Mispriming", "🎯 错配引发鉴定")),
            )
            .on_hover_text(tr(
                zh,
                "Analyze 3'-weighted mispriming against active DNA sequence",
                "针对当前打开的模板 DNA 执行 3' 加权错配引发鉴定",
            ))
            .clicked()
        {
            send_db_primer_to_oligo_tools(app, target_idx, OligoSubTab::Mispriming);
        }
        if ui
            .add_enabled(
                has_primers,
                egui::Button::new(tr(zh, "📥 Sync All to Oligo DB (.ODB)", "📥 批量导入引物分析库 (.ODB)")),
            )
            .on_hover_text(tr(
                zh,
                "Import all primers from this set into the Oligo Analysis Database (.ODB), skipping duplicates",
                "将当前库全部引物去重导入到引物分析库 (.ODB) 并自动计算长度/GC%/Tm",
            ))
            .clicked()
        {
            let src_name = app.db_store.active_set().name.clone();
            let list = app.db_store.active_set().primers.clone();
            let mut added = 0usize;
            for p in list {
                let exists = app
                    .oligo_tools
                    .oligo_db
                    .records
                    .iter()
                    .any(|r| r.name == p.name && r.seq.eq_ignore_ascii_case(&p.sequence));
                if !exists {
                    app.oligo_tools.oligo_db.records.push(OligoRecord::new(
                        p.name,
                        src_name.clone(),
                        p.notes,
                        p.sequence,
                    ));
                    added += 1;
                }
            }
            app.oligo_tools.sub_tab = OligoSubTab::OligoDb;
            app.active_tab = WorkspaceTab::OligoTools;
            app.set_status(
                format!(
                    "已批量导入 {} 条引物到引物分析库 (.ODB)（自动计算长度 / GC% / Tm）",
                    added
                ),
                false,
            );
        }
        if ui
            .add_enabled(
                has_primers,
                egui::Button::new(tr(zh, "📌 Selected -> Whiteboard", "📌 选中导入白板")),
            )
            .on_hover_text(tr(
                zh,
                "Send selected primer (or first primer) to Whiteboard Canvas as a Primer card",
                "将当前选中引物（默认首条）导入白板画布作为引物卡片",
            ))
            .clicked()
        {
            send_db_primers_to_whiteboard(app, &[target_idx], true);
        }
        if ui
            .add_enabled(
                has_primers,
                egui::Button::new(tr(zh, "📌 All -> Whiteboard", "📌 整组导入白板")),
            )
            .on_hover_text(tr(
                zh,
                "Send all primers in this database set to Whiteboard Canvas",
                "将当前引物库全部引物去重导入白板画布",
            ))
            .clicked()
        {
            let all_idx: Vec<usize> = (0..app.db_store.active_set().primers.len()).collect();
            send_db_primers_to_whiteboard(app, &all_idx, true);
        }
    });

    ui.separator();

    let mut del_idx = None;
    let mut edit_idx = None;
    let mut analyze_req: Option<(usize, OligoSubTab)> = None;
    let mut set_p2_idx: Option<usize> = None;
    let mut wb_idx: Option<usize> = None;
    let tm_params_snap = app.oligo_tools.tm_params.clone();
    egui::ScrollArea::both().auto_shrink([false, false]).show(ui, |ui| {
        let primers = &app.db_store.active_set().primers;
        if primers.is_empty() {
            ui.label(tr(zh, "There are no primers in this database yet.", "当前数据库中暂无引物。"));
            return;
        }
        egui::Grid::new("db_grid").striped(true).spacing([12.0, 5.0]).show(ui, |ui| {
            for h in [
                "Name",
                "Strand",
                "Seq No",
                "Len",
                "GC%",
                "Tm (°C)",
                "Purification",
                "Sequence (5'→3')",
                "Notes",
                "Actions",
            ] {
                ui.label(egui::RichText::new(h).strong());
            }
            ui.end_row();
            for (i, p) in primers.iter().enumerate() {
                let sel = app.db_selected_primer_idx == Some(i);
                let tm_r = calc_oligo_tm(&p.sequence, &tm_params_snap);
                if ui.selectable_label(sel, &p.name).clicked() {
                    app.db_selected_primer_idx = Some(i);
                }
                ui.label(p.strand.label());
                ui.label(format!("{}", p.seq_no));
                ui.label(format!("{} bp", p.sequence.len()));
                ui.label(format!("{:.1}%", tm_r.gc_pct));
                ui.label(format!("{:.1}", tm_r.thermo_tm));
                ui.label(&p.purification);
                ui.label(egui::RichText::new(&p.sequence).monospace());
                ui.label(&p.notes);
                ui.horizontal(|ui| {
                    if ui.small_button("Tm").on_hover_text("三算法 Tm 鉴定").clicked() {
                        analyze_req = Some((i, OligoSubTab::MeltingTemp));
                    }
                    if ui.small_button("2D").on_hover_text("Zuker MFE 2D 折叠鉴定").clicked() {
                        analyze_req = Some((i, OligoSubTab::SelfComp));
                    }
                    if ui.small_button(tr(zh, "Comp", "互补")).on_hover_text("双引物/模板互补分析").clicked() {
                        analyze_req = Some((i, OligoSubTab::Complementarity));
                    }
                    if ui.small_button(tr(zh, "Misp", "错配")).on_hover_text("3' 加权错配引发分析").clicked() {
                        analyze_req = Some((i, OligoSubTab::Mispriming));
                    }
                    if ui.small_button("→P2").on_hover_text("设为引物 2（用于双引物互补）").clicked() {
                        set_p2_idx = Some(i);
                    }
                    if ui
                        .small_button(tr(zh, "WB", "白板"))
                        .on_hover_text(tr(zh, "Send primer to Whiteboard Canvas", "将该条引物导入白板画布"))
                        .clicked()
                    {
                        wb_idx = Some(i);
                    }
                    if ui.small_button("Edit").clicked() {
                        edit_idx = Some(i);
                    }
                    if ui.small_button("Delete").clicked() {
                        del_idx = Some(i);
                    }
                });
                ui.end_row();
            }
        });
    });

    if let Some((i, tab)) = analyze_req {
        app.db_selected_primer_idx = Some(i);
        send_db_primer_to_oligo_tools(app, i, tab);
    }
    if let Some(i) = set_p2_idx {
        if let Some(p) = app.db_store.active_set().primers.get(i).cloned() {
            app.oligo_tools.primer2 = p.sequence;
            app.set_status(format!("已将 '{}' 设为引物 2（用于双引物互补）", p.name), false);
        }
    }
    if let Some(i) = wb_idx {
        app.db_selected_primer_idx = Some(i);
        send_db_primers_to_whiteboard(app, &[i], true);
    }

    if let Some(i) = edit_idx {
        let p = app.db_store.active_set().primers[i].clone();
        app.db_editing_idx = Some(i);
        app.db_add_name = p.name;
        app.db_add_strand = p.strand;
        app.db_add_seq_no = p.seq_no;
        app.db_add_seq = p.sequence;
        app.db_add_notes = p.notes;
        app.show_db_add_dialog = true;
    }
    if let Some(i) = del_idx {
        app.db_store.active_set_mut().primers.remove(i);
        app.db_selected_primer_idx = None;
        let _ = app.db_store.save();
    }
}

pub fn draw_dialogs(app: &mut PrimerManApp, ctx: &egui::Context) {
    let zh = app.is_zh();
    if app.show_db_add_dialog {
        let mut open = app.show_db_add_dialog;
        let mut close_now = false;
        let mut save_requested = false;
        let mut validation_err = None;
        let is_editing = app.db_editing_idx.is_some();
        let title = if is_editing {
            tr(zh, "Edit Database Primer", "编辑引物库条目")
        } else {
            tr(zh, "Save Single Primer to Database", "保存单条引物到引物库")
        };
        let mut saved_notice: Option<(String, String)> = None;

        egui::Window::new(title)
            .open(&mut open)
            .resizable(false)
            .default_width(440.0)
            .show(ctx, |ui| {
                egui::Grid::new("db_add_grid")
                    .num_columns(2)
                    .spacing([10.0, 7.0])
                    .show(ui, |ui| {
                        if !is_editing && !app.db_store.sets.is_empty() {
                            ui.label(tr(zh, "Target Set:", "目标引物库:"));
                            let cur_idx = app
                                .db_store
                                .active_idx
                                .min(app.db_store.sets.len().saturating_sub(1));
                            let cur_label = format!(
                                "{} ({})",
                                app.db_store.sets[cur_idx].name,
                                app.db_store.sets[cur_idx].primers.len()
                            );
                            egui::ComboBox::from_id_salt("db_add_target_set_cb")
                                .selected_text(cur_label)
                                .width(260.0)
                                .show_ui(ui, |ui| {
                                    for (si, set) in app.db_store.sets.iter().enumerate() {
                                        let lbl = format!("{} ({})", set.name, set.primers.len());
                                        ui.selectable_value(&mut app.db_store.active_idx, si, lbl);
                                    }
                                });
                            ui.end_row();
                        }

                        ui.label(tr(zh, "Custom Name:", "自定义名称:"));
                        let name_resp = ui.add(
                            egui::TextEdit::singleline(&mut app.db_add_name)
                                .desired_width(260.0)
                                .hint_text(tr(zh, "e.g. GeneA_F1", "例如 GeneA_F1")),
                        );
                        if name_resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)) {
                            save_requested = true;
                        }
                        ui.end_row();

                        ui.label(tr(zh, "Strand:", "链方向:"));
                        ui.horizontal(|ui| {
                            ui.radio_value(
                                &mut app.db_add_strand,
                                PrimerStrand::Sense,
                                tr(zh, "Sense (5'→3')", "正义链 (Sense)"),
                            );
                            ui.radio_value(
                                &mut app.db_add_strand,
                                PrimerStrand::AntiSense,
                                tr(zh, "Anti-sense", "反义链 (Anti-sense)"),
                            );
                        });
                        ui.end_row();

                        ui.label(tr(zh, "Seq No:", "位置:"));
                        ui.add(egui::DragValue::new(&mut app.db_add_seq_no));
                        ui.end_row();

                        ui.label(tr(zh, "Sequence (5'→3'):", "引物序列 (5'→3'):"));
                        ui.vertical(|ui| {
                            ui.add(
                                egui::TextEdit::singleline(&mut app.db_add_seq)
                                    .desired_width(340.0)
                                    .font(egui::TextStyle::Monospace),
                            );
                            let clean_preview = sanitize_dna(&app.db_add_seq);
                            if !clean_preview.is_empty() {
                                let gc = crate::model::iupac::gc_percent(&clean_preview);
                                ui.label(
                                    egui::RichText::new(format!(
                                        "{} nt · GC {:.1}%",
                                        clean_preview.len(),
                                        gc
                                    ))
                                    .size(11.0)
                                    .weak(),
                                );
                            }
                        });
                        ui.end_row();

                        ui.label(tr(zh, "Notes:", "备注:"));
                        ui.add(
                            egui::TextEdit::singleline(&mut app.db_add_notes)
                                .desired_width(340.0),
                        );
                        ui.end_row();
                    });

                let clean_name = app.db_add_name.trim().to_string();
                let clean_seq = sanitize_dna(&app.db_add_seq);
                if clean_name.is_empty() {
                    validation_err = Some(tr(zh, "Please enter a primer name.", "请输入引物名称。"));
                } else if clean_seq.is_empty() {
                    validation_err = Some(tr(zh, "Please enter a valid DNA sequence.", "请输入有效的 DNA 引物序列。"));
                }
                if let Some(msg) = validation_err {
                    ui.add_space(4.0);
                    ui.colored_label(egui::Color32::from_rgb(200, 55, 50), msg);
                }

                ui.add_space(8.0);
                ui.separator();
                ui.horizontal(|ui| {
                    let can_save = !clean_name.is_empty() && !clean_seq.is_empty();
                    if ui
                        .add_enabled(
                            can_save,
                            egui::Button::new(
                                egui::RichText::new(tr(zh, "Save", "保存入库")).strong(),
                            ),
                        )
                        .clicked()
                    {
                        save_requested = true;
                    }
                    if ui.button(tr(zh, "Cancel", "取消")).clicked() {
                        close_now = true;
                    }
                });

                if save_requested && !clean_name.is_empty() && !clean_seq.is_empty() {
                    let entry = DatabasePrimer {
                        name: clean_name.clone(),
                        strand: app.db_add_strand,
                        seq_no: app.db_add_seq_no,
                        sequence: clean_seq,
                        notes: app.db_add_notes.clone(),
                        purification: "Desalt".to_string(),
                    };
                    if let Some(i) = app.db_editing_idx {
                        app.db_store.active_set_mut().primers[i] = entry;
                    } else {
                        app.db_store.active_set_mut().primers.push(entry);
                    }
                    let set_name = app.db_store.active_set().name.clone();
                    let _ = app.db_store.save();
                    saved_notice = Some((clean_name, set_name));
                    close_now = true;
                }
            });

        if let Some((saved_name, set_name)) = saved_notice {
            let msg = if zh {
                format!("已将引物 '{}' 存入引物库 '{}'", saved_name, set_name)
            } else {
                format!("Saved primer '{}' to database '{}'", saved_name, set_name)
            };
            app.set_status(msg, false);
        }
        app.show_db_add_dialog = open && !close_now;
        if !app.show_db_add_dialog {
            app.db_editing_idx = None;
        }
    }

    if app.show_order_form {
        let mut open = app.show_order_form;
        egui::Window::new(tr(zh, "Synthesis Order Form", "引物合成订购单"))
            .open(&mut open)
            .default_size([720.0, 520.0])
            .show(ctx, |ui| {
                ui.columns(2, |cols| {
                    cols[0].label(egui::RichText::new("SHIP TO").strong());
                    cols[0].add(egui::TextEdit::multiline(&mut app.order_form.ship_to_address).desired_rows(3));
                    cols[0].horizontal(|ui| { ui.label("Phone:"); ui.text_edit_singleline(&mut app.order_form.ship_phone); });
                    cols[0].horizontal(|ui| { ui.label("Fax:"); ui.text_edit_singleline(&mut app.order_form.ship_fax); });
                    cols[0].horizontal(|ui| { ui.label("Email:"); ui.text_edit_singleline(&mut app.order_form.ship_email); });

                    cols[1].label(egui::RichText::new("BILL TO").strong());
                    cols[1].add(egui::TextEdit::multiline(&mut app.order_form.bill_to_address).desired_rows(3));
                    cols[1].horizontal(|ui| { ui.label("Phone:"); ui.text_edit_singleline(&mut app.order_form.bill_phone); });
                    cols[1].horizontal(|ui| { ui.label("Email:"); ui.text_edit_singleline(&mut app.order_form.bill_email); });
                    cols[1].horizontal(|ui| { ui.label("Account:"); ui.text_edit_singleline(&mut app.order_form.account_no); });
                });
                ui.separator();
                ui.label(egui::RichText::new("Oligos to Synthesize:").strong());
                egui::ScrollArea::vertical().max_height(160.0).show(ui, |ui| {
                    egui::Grid::new("ord_oligos_grid").striped(true).spacing([10.0, 4.0]).show(ui, |ui| {
                        for h in ["Name", "Len", "Scale", "Purification", "Sequence (5'→3')"] {
                            ui.label(egui::RichText::new(h).strong());
                        }
                        ui.end_row();
                        for o in &mut app.order_form.oligos {
                            ui.text_edit_singleline(&mut o.name);
                            ui.label(format!("{}", o.sequence.len()));
                            ui.add(egui::TextEdit::singleline(&mut o.scale).desired_width(70.0));
                            ui.add(egui::TextEdit::singleline(&mut o.purification).desired_width(80.0));
                            ui.label(egui::RichText::new(&o.sequence).monospace());
                            ui.end_row();
                        }
                    });
                });
                ui.label("Remarks:");
                ui.add(egui::TextEdit::multiline(&mut app.order_form.remarks).desired_rows(2).desired_width(f32::INFINITY));
                ui.horizontal(|ui| {
                    if ui.button(tr(zh, "Export Order TXT", "导出订购单 TXT")).clicked() {
                        if let Some(p) = rfd::FileDialog::new()
                            .set_file_name("primer_order_form.txt")
                            .add_filter("Text", &["txt"])
                            .save_file()
                        {
                            if let Err(e) = crate::platform::mod_exports::export_order_form_txt(&app.order_form, &p) {
                                app.set_status(e, true);
                            } else {
                                app.set_status(format!("Exported {}", p.display()), false);
                            }
                        }
                    }
                    if ui.button(tr(zh, "Save Form JSON", "保存模板 JSON")).clicked() {
                        if let Some(p) = rfd::FileDialog::new()
                            .set_file_name("order_form.json")
                            .add_filter("JSON", &["json"])
                            .save_file()
                        {
                            if let Ok(json) = serde_json::to_string_pretty(&app.order_form) {
                                let _ = std::fs::write(&p, json);
                                app.set_status(format!("Saved {}", p.display()), false);
                            }
                        }
                    }
                });
            });
        app.show_order_form = open;
    }
}
