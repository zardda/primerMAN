use crate::bio::search::compute_t_ave;
use crate::model::iupac::idx_from_seq_number;
use crate::model::search_params::{
    ManualSearchParams, SearchFor, SearchMode, SearchType, Stringency,
};
use crate::ui::app::PrimerManApp;
use crate::ui::tr;
use eframe::egui;

pub fn draw_dialogs(app: &mut PrimerManApp, ctx: &egui::Context) {
    draw_search_criteria(app, ctx);
    draw_search_params(app, ctx);
    draw_search_progress(app, ctx);
    draw_search_results(app, ctx);
}

fn draw_search_criteria(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_search_criteria {
        return;
    }
    let zh = app.is_zh();
    let mut open = app.show_search_criteria;
    let mut start_search = false;
    let mut open_params = false;

    egui::Window::new(tr(zh, "Search Criteria", "搜索条件"))
        .open(&mut open)
        .resizable(false)
        .default_width(480.0)
        .show(ctx, |ui| {
            egui::Grid::new("search_crit_grid")
                .num_columns(2)
                .spacing([12.0, 8.0])
                .show(ui, |ui| {
                    ui.label(tr(zh, "Search For:", "设计用途:"));
                    ui.horizontal(|ui| {
                        ui.radio_value(&mut app.search_criteria.search_for, SearchFor::PcrPrimers, "PCR Primers");
                        ui.radio_value(&mut app.search_criteria.search_for, SearchFor::SequencingPrimers, "Sequencing");
                        ui.radio_value(&mut app.search_criteria.search_for, SearchFor::HybridizationProbes, "Hyb. Probes");
                    });
                    ui.end_row();

                    ui.label(tr(zh, "Search Type:", "搜索类型:"));
                    egui::ComboBox::from_id_salt("search_type_cb")
                        .selected_text(app.search_criteria.search_type.label())
                        .show_ui(ui, |ui| {
                            for st in [
                                SearchType::PrimerPairs,
                                SearchType::SenseOnly,
                                SearchType::AntiSenseOnly,
                                SearchType::BothSingle,
                                SearchType::CompatibleWithSense,
                                SearchType::CompatibleWithAntiSense,
                            ] {
                                ui.selectable_value(&mut app.search_criteria.search_type, st, st.label());
                            }
                        });
                    ui.end_row();

                    ui.label(tr(zh, "Sense Range:", "正义链范围:"));
                    ui.horizontal(|ui| {
                        ui.add(egui::DragValue::new(&mut app.search_criteria.sense_from_seq_no).prefix("From "));
                        ui.add(egui::DragValue::new(&mut app.search_criteria.sense_to_seq_no).prefix("To "));
                    });
                    ui.end_row();

                    ui.label(tr(zh, "Anti-sense Range:", "反义链范围:"));
                    ui.horizontal(|ui| {
                        ui.add(egui::DragValue::new(&mut app.search_criteria.antisense_from_seq_no).prefix("From "));
                        ui.add(egui::DragValue::new(&mut app.search_criteria.antisense_to_seq_no).prefix("To "));
                    });
                    ui.end_row();

                    ui.label(tr(zh, "PCR Product Size:", "PCR 产物长度:"));
                    ui.horizontal(|ui| {
                        ui.add(egui::DragValue::new(&mut app.search_criteria.product_min).range(20..=50000).suffix(" bp"));
                        ui.label("—");
                        ui.add(egui::DragValue::new(&mut app.search_criteria.product_max).range(20..=50000).suffix(" bp"));
                    });
                    ui.end_row();

                    ui.label(tr(zh, "Primer Length:", "引物长度:"));
                    ui.horizontal(|ui| {
                        ui.add(egui::DragValue::new(&mut app.search_criteria.primer_len_min).range(10..=70).suffix(" bp"));
                        ui.label("—");
                        ui.add(egui::DragValue::new(&mut app.search_criteria.primer_len_max).range(10..=70).suffix(" bp"));
                    });
                    ui.end_row();

                    ui.label(tr(zh, "Search Mode:", "搜索模式:"));
                    ui.horizontal(|ui| {
                        ui.radio_value(&mut app.search_criteria.search_mode, SearchMode::Automatic, tr(zh, "Automatic", "自动"));
                        ui.radio_value(&mut app.search_criteria.search_mode, SearchMode::Manual, tr(zh, "Manual", "手动"));
                    });
                    ui.end_row();
                });

            ui.separator();
            ui.horizontal(|ui| {
                if ui.button(tr(zh, "Search Parameters...", "高级参数...")).clicked() {
                    open_params = true;
                }
                if ui.button(egui::RichText::new(tr(zh, "Start Search", "开始搜索")).strong()).clicked() {
                    start_search = true;
                }
            });
        });

    app.show_search_criteria = open;
    if open_params {
        app.show_search_params = true;
    }
    if start_search {
        app.start_primer_search();
    }
}

fn draw_search_params(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_search_params {
        return;
    }
    let zh = app.is_zh();
    let mut open = app.show_search_params;
    let mut run_now = false;

    let t_ave = app
        .active_doc()
        .and_then(|d| {
            let dna = d.active_dna()?;
            let s = idx_from_seq_number(d.start_5p, app.search_criteria.sense_from_seq_no, dna.len()).unwrap_or(0);
            let e = idx_from_seq_number(d.start_5p, app.search_criteria.sense_to_seq_no, dna.len()).unwrap_or(dna.len().saturating_sub(1));
            let avg = (app.search_criteria.primer_len_min + app.search_criteria.primer_len_max) / 2;
            Some(compute_t_ave(&dna, s, e, avg, &app.prefs))
        })
        .unwrap_or(59.5);

    egui::Window::new(tr(zh, "Search Parameters", "搜索参数设置"))
        .open(&mut open)
        .default_width(540.0)
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label(format!("{} (Tave = {:.1} °C):", tr(zh, "Stringency Presets", "严格度预设"), t_ave));
                for st in Stringency::ALL {
                    if ui.button(st.label()).clicked() {
                        app.search_criteria.manual_params =
                            ManualSearchParams::preset(app.search_criteria.search_for, st, t_ave);
                        app.search_criteria.search_mode = SearchMode::Manual;
                    }
                }
            });
            ui.separator();

            let p = &mut app.search_criteria.manual_params;
            egui::Grid::new("manual_params_grid").spacing([10.0, 5.0]).show(ui, |ui| {
                ui.checkbox(&mut p.use_tm, "Tm (°C):");
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.tm_min).speed(0.5));
                    ui.label("—");
                    ui.add(egui::DragValue::new(&mut p.tm_max).speed(0.5));
                    ui.label("Max ΔTm:");
                    ui.add(egui::DragValue::new(&mut p.max_tm_diff).speed(0.5));
                });
                ui.end_row();

                ui.checkbox(&mut p.use_gc, "GC (%):");
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.gc_min).speed(0.5));
                    ui.label("—");
                    ui.add(egui::DragValue::new(&mut p.gc_max).speed(0.5));
                });
                ui.end_row();

                ui.checkbox(&mut p.use_degeneracy, tr(zh, "Degeneracy:", "简并度:"));
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.max_degenerate_pct).suffix("%"));
                    ui.label("3'6bp:");
                    ui.add(egui::DragValue::new(&mut p.max_degenerate_3prime_6).range(0..=6));
                    ui.checkbox(&mut p.reject_last2_3prime_degenerate, tr(zh, "Reject last 2 3'", "禁用3'末2位"));
                });
                ui.end_row();

                ui.checkbox(&mut p.use_3prime_stability, tr(zh, "3' End Stability:", "3'端稳定性:"));
                ui.add(egui::DragValue::new(&mut p.min_3prime_dg).speed(0.2).suffix(" kcal/mol"));
                ui.end_row();

                ui.checkbox(&mut p.use_gc_clamp, tr(zh, "5' GC Clamp:", "5'端 GC 夹:"));
                ui.add(egui::DragValue::new(&mut p.min_5prime_gc_clamp).range(0..=5).suffix(" G/C"));
                ui.end_row();

                ui.checkbox(&mut p.use_repeats_runs, tr(zh, "Repeats/Runs:", "重复/连续碱基:"));
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.max_single_base_run).range(2..=12).prefix("Max run "));
                    ui.checkbox(&mut p.reject_3_dinuc_repeats, tr(zh, "Reject 3x dinuc", "禁用3次二核苷酸重复"));
                });
                ui.end_row();

                ui.checkbox(&mut p.use_hairpin, "Hairpin ΔG ≥");
                ui.add(egui::DragValue::new(&mut p.max_hairpin_dg).speed(0.2).suffix(" kcal/mol"));
                ui.end_row();

                ui.checkbox(&mut p.use_dimer, "Dimer / Cross ΔG ≥");
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.max_dimer_dg).speed(0.2).prefix("Self "));
                    ui.add(egui::DragValue::new(&mut p.max_cross_dimer_dg).speed(0.2).prefix("Cross "));
                });
                ui.end_row();

                ui.checkbox(&mut p.use_false_priming, tr(zh, "False Priming:", "错误引发:"));
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.false_priming_3prime_bonds).range(2..=20).prefix("3' bonds "));
                    ui.add(egui::DragValue::new(&mut p.false_priming_total_bonds).range(4..=40).prefix("Total "));
                    ui.add(egui::DragValue::new(&mut p.max_false_priming_dg).speed(0.5).prefix("ΔG≥ "));
                });
                ui.end_row();
            });

            // Cross-homology check sequences
            let active_id = app.active_doc().map(|d| d.id);
            let other_docs: Vec<(u64, String)> = app
                .docs
                .iter()
                .filter(|d| Some(d.id) != active_id && d.active_seq_type() == crate::model::sequence::SeqType::Dna)
                .map(|d| (d.id, d.name.clone()))
                .collect();
            if !other_docs.is_empty() {
                ui.separator();
                ui.label(tr(zh, "Exclude False Priming Against Other Open Sequences:", "跨序列错误引发筛查:"));
                for (id, name) in other_docs {
                    let mut checked = app.search_criteria.extra_false_priming_doc_ids.contains(&id);
                    if ui.checkbox(&mut checked, name).changed() {
                        if checked {
                            app.search_criteria.extra_false_priming_doc_ids.push(id);
                        } else {
                            app.search_criteria.extra_false_priming_doc_ids.retain(|&x| x != id);
                        }
                    }
                }
            }

            ui.separator();
            if ui.button(egui::RichText::new(tr(zh, "Start Search Now", "立即搜索")).strong()).clicked() {
                run_now = true;
            }
        });

    app.show_search_params = open;
    if run_now {
        app.start_primer_search();
    }
}

fn draw_search_progress(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_search_progress {
        return;
    }
    let zh = app.is_zh();
    let prog = app.search_progress.lock().map(|p| p.clone()).unwrap_or_default();
    let mut open = app.show_search_progress;
    let mut open_results = false;

    egui::Window::new(tr(zh, "Search Progress", "搜索进度"))
        .open(&mut open)
        .resizable(false)
        .default_width(360.0)
        .show(ctx, |ui| {
            ui.label(&prog.status);
            let frac = if prog.finished {
                1.0
            } else if prog.total_positions > 0 {
                (prog.scanned as f32 / prog.total_positions as f32).clamp(0.0, 0.99)
            } else {
                0.0
            };
            ui.add(egui::ProgressBar::new(frac).animate(prog.running));
            ui.label(format!(
                "Stringency: {} | Sense: {} | Anti-sense: {} | Pairs: {}",
                prog.active_stringency.label(),
                prog.sense_found,
                prog.antisense_found,
                prog.pairs_found
            ));
            if let Some(err) = &prog.error {
                ui.colored_label(egui::Color32::from_rgb(205, 50, 45), err);
            }
            ui.horizontal(|ui| {
                if prog.running {
                    if ui.button(tr(zh, "Cancel", "取消")).clicked() {
                        app.search_cancel.store(true, std::sync::atomic::Ordering::SeqCst);
                    }
                } else if ui.button(egui::RichText::new(tr(zh, "View Results", "查看结果")).strong()).clicked() {
                    open_results = true;
                }
            });
        });

    app.show_search_progress = open;
    if open_results {
        app.show_search_progress = false;
        app.show_search_results = true;
    }
}

fn draw_search_results(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_search_results {
        return;
    }
    let zh = app.is_zh();
    let mut open = app.show_search_results;
    let mut chosen_pair: Option<crate::model::primer::PrimerPairAnalysis> = None;
    let mut chosen_single: Option<(usize, crate::model::primer::PrimerStrand)> = None;
    let mut save_single: Option<(String, crate::model::primer::PrimerStrand, i32, String, String)> = None;
    let doc_prefix = app
        .active_doc()
        .map(|d| d.name.trim().replace(' ', "_"))
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "Primer".to_string());

    egui::Window::new(tr(zh, "Search Results", "引物搜索结果"))
        .open(&mut open)
        .default_size([860.0, 420.0])
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.selectable_value(
                    &mut app.search_results_tab,
                    0,
                    format!("Primer Pairs ({})", app.search_results.pairs.len()),
                );
                ui.selectable_value(
                    &mut app.search_results_tab,
                    1,
                    format!("Sense Primers ({})", app.search_results.sense_primers.len()),
                );
                ui.selectable_value(
                    &mut app.search_results_tab,
                    2,
                    format!("Anti-sense Primers ({})", app.search_results.antisense_primers.len()),
                );
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.button(tr(zh, "Export CSV", "导出 CSV")).clicked() {
                        if let Some(p) = rfd::FileDialog::new()
                            .set_file_name("primer_search_results.csv")
                            .add_filter("CSV", &["csv"])
                            .save_file()
                        {
                            if let Err(e) = crate::platform::mod_exports::export_search_results_csv(&app.search_results, &p) {
                                app.set_status(e, true);
                            } else {
                                app.set_status(format!("Exported {}", p.display()), false);
                            }
                        }
                    }
                    if ui.button(tr(zh, "Send to Multiplex", "送至多重/巢式")).clicked() {
                        app.sync_multiplex_from_search();
                        app.active_tab = crate::ui::app::WorkspaceTab::Multiplex;
                    }
                });
            });
            ui.separator();

            egui::ScrollArea::both().auto_shrink([false, false]).show(ui, |ui| {
                match app.search_results_tab {
                    0 => {
                        if app.search_results.pairs.is_empty() {
                            ui.label(tr(zh, "No primer pairs found.", "未找到符合条件的引物对。"));
                        } else {
                            egui::Grid::new("res_pairs_grid").striped(true).spacing([10.0, 4.0]).show(ui, |ui| {
                                for h in ["Mark", "Rating", "Size", "Ta Opt", "Cross ΔG", "S Pos", "S Tm", "AS Pos", "AS Tm", "Sense (5'→3')", "Anti-sense (5'→3')"] {
                                    ui.label(egui::RichText::new(h).strong());
                                }
                                ui.end_row();
                                for pair in &mut app.search_results.pairs {
                                    ui.checkbox(&mut pair.marked, "");
                                    if ui.selectable_label(false, format!("{:.1}", pair.pair_rating)).clicked() {
                                        chosen_pair = Some(pair.clone());
                                    }
                                    ui.label(format!("{} bp", pair.product_length));
                                    ui.label(format!("{:.1}", pair.ta_opt));
                                    ui.label(format!("{:.1}", pair.worst_cross_dimer_dg()));
                                    ui.label(format!("{}", pair.sense.seq_no));
                                    ui.label(format!("{:.1}", pair.sense.tm));
                                    ui.label(format!("{}", pair.antisense.seq_no));
                                    ui.label(format!("{:.1}", pair.antisense.tm));
                                    if ui.selectable_label(false, egui::RichText::new(&pair.sense.sequence).monospace()).clicked() {
                                        chosen_pair = Some(pair.clone());
                                    }
                                    if ui.selectable_label(false, egui::RichText::new(&pair.antisense.sequence).monospace()).clicked() {
                                        chosen_pair = Some(pair.clone());
                                    }
                                    ui.end_row();
                                }
                            });
                        }
                    }
                    tab => {
                        let list = if tab == 1 {
                            &app.search_results.sense_primers
                        } else {
                            &app.search_results.antisense_primers
                        };
                        let strand_tag = if tab == 1 { "F" } else { "R" };
                        egui::Grid::new("res_single_grid").striped(true).spacing([12.0, 4.0]).show(ui, |ui| {
                            for h in ["Rating", "Pos", "Len", "Tm (°C)", "GC%", "Degen", "Hairpin", "Dimer", "Sequence (5'→3')", tr(zh, "Action", "操作")] {
                                ui.label(egui::RichText::new(h).strong());
                            }
                            ui.end_row();
                            for p in list {
                                if ui.selectable_label(false, format!("{:.1}", p.rating)).clicked() {
                                    chosen_single = Some((p.pos_0based, p.strand));
                                }
                                ui.label(format!("{}", p.seq_no));
                                ui.label(format!("{}", p.length));
                                ui.label(format!("{:.1}", p.tm));
                                ui.label(format!("{:.1}%", p.gc_percent));
                                ui.label(format!("{}", p.degeneracy));
                                ui.label(format!("{:.1}", p.worst_hairpin_dg()));
                                ui.label(format!("{:.1}", p.worst_dimer_dg()));
                                ui.label(egui::RichText::new(&p.sequence).monospace());
                                if ui
                                    .small_button(tr(zh, "💾 Save…", "💾 入库…"))
                                    .on_hover_text(tr(zh, "Save this single primer to Primer DB with a custom name", "自定义名称存入引物库"))
                                    .clicked()
                                {
                                    save_single = Some((
                                        format!("{}_{}_{}", doc_prefix, strand_tag, p.seq_no),
                                        p.strand,
                                        p.seq_no,
                                        p.sequence.clone(),
                                        format!("Tm {:.1}°C, GC {:.1}%, Rating {:.1}", p.tm, p.gc_percent, p.rating),
                                    ));
                                }
                                ui.end_row();
                            }
                        });
                    }
                }
            });
        });

    app.show_search_results = open;
    if let Some(pair) = chosen_pair {
        app.current_pair = Some(pair);
    }
    if let Some((pos, strand)) = chosen_single {
        app.select_primer_at(pos, strand);
    }
    if let Some((name, strand, seq_no, seq, notes)) = save_single {
        app.open_save_single_primer_dialog(name, strand, seq_no, seq, notes);
    }
}
