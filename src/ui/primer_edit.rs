use crate::bio::restriction::analyze_restriction_sites;
use crate::bio::structure::{analyze_primer, find_next_binding_site};
use crate::model::codon::translate_dna;
use crate::model::iupac::{idx_from_seq_number, sanitize_dna};
use crate::model::primer::PrimerStrand;
use crate::ui::app::{PasteModalState, PasteMode, PrimerManApp};
use crate::ui::{dg_badge_color, tr};
use eframe::egui;

pub fn open_for_current(app: &mut PrimerManApp, strand: PrimerStrand) {
    let pair = match &app.current_pair {
        Some(p) => p,
        None => {
            app.set_status("Select a primer first before editing.", true);
            return;
        }
    };
    let p = match strand {
        PrimerStrand::Sense => &pair.sense,
        PrimerStrand::AntiSense => &pair.antisense,
    };
    let orig_enz = app
        .active_doc()
        .and_then(|_| Some(analyze_restriction_sites(&p.sequence, 1, &app.enzymes)));
    app.edit_primer = crate::ui::app::EditPrimerState {
        open: true,
        strand,
        seq_text: p.sequence.clone(),
        pos_seq_no: p.seq_no,
        analysis: Some(p.clone()),
        enzyme_result: orig_enz.clone(),
        orig_enzyme_result: orig_enz,
        dirty: false,
    };
}

pub fn draw_window(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.edit_primer.open {
        return;
    }
    let zh = app.is_zh();
    let mut open = app.edit_primer.open;
    let mut do_analyze = false;
    let mut do_prime = false;
    let mut do_apply = false;
    let mut do_save_db = false;
    let mut open_paste = false;

    egui::Window::new(tr(zh, "Edit Primer (Site-Directed Mutagenesis)", "编辑引物（定点突变分析）"))
        .open(&mut open)
        .default_size([640.0, 480.0])
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label(tr(zh, "Strand:", "链:"));
                ui.colored_label(
                    if app.edit_primer.strand == PrimerStrand::Sense {
                        egui::Color32::from_rgb(30, 105, 220)
                    } else {
                        egui::Color32::from_rgb(205, 50, 45)
                    },
                    app.edit_primer.strand.label(),
                );
                ui.label(tr(zh, "5' Seq No:", "起始位置:"));
                ui.add(egui::DragValue::new(&mut app.edit_primer.pos_seq_no));
                if ui.button(tr(zh, "Paste Special...", "选择性粘贴...")).clicked() {
                    open_paste = true;
                }
            });

            ui.label(tr(zh, "Primer Sequence (5' → 3', max 70 bp):", "引物序列 (5'→3'，最长 70 bp):"));
            let resp = ui.add(
                egui::TextEdit::singleline(&mut app.edit_primer.seq_text)
                    .desired_width(f32::INFINITY)
                    .font(egui::TextStyle::Monospace),
            );
            if resp.changed() {
                app.edit_primer.seq_text = sanitize_dna(&app.edit_primer.seq_text);
                if app.edit_primer.seq_text.len() > 70 {
                    app.edit_primer.seq_text.truncate(70);
                }
                app.edit_primer.dirty = true;
            }

            // Inline amino acid translation row
            if let Some(table) = app.codon_tables.first() {
                let prot = translate_dna(&app.edit_primer.seq_text, table, 1);
                let spaced: String = prot.chars().map(|c| format!(" {} ", c)).collect();
                ui.horizontal(|ui| {
                    ui.label(tr(zh, "Translation (frame +1):", "氨基酸翻译 (+1):"));
                    ui.label(egui::RichText::new(spaced).monospace().strong());
                });
                ui.horizontal(|ui| {
                    ui.label(tr(zh, "Replace codon index (1-based):", "按氨基酸突变替换:"));
                    for aa in ['A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y'] {
                        if ui.small_button(aa.to_string()).on_hover_text(format!("Append degenerate codon for {}", aa)).clicked() {
                            let c = table.consensus_for_aa(aa);
                            if app.edit_primer.seq_text.len() + c.len() <= 70 {
                                app.edit_primer.seq_text.push_str(&c);
                                app.edit_primer.dirty = true;
                            }
                        }
                    }
                });
            }

            ui.horizontal(|ui| {
                if ui
                    .add_enabled(
                        app.edit_primer.seq_text.len() >= 5,
                        egui::Button::new(egui::RichText::new(tr(zh, "Analyze", "分析")).strong()),
                    )
                    .clicked()
                {
                    do_analyze = true;
                }
                if ui.button(tr(zh, "Prime (Next Binding Site)", "查找最佳结合位点")).clicked() {
                    do_prime = true;
                }
                if ui.button(tr(zh, "Apply to Main", "应用到主界面")).clicked() {
                    do_apply = true;
                }
                let can_save_db = !sanitize_dna(&app.edit_primer.seq_text).is_empty();
                if ui
                    .add_enabled(
                        can_save_db,
                        egui::Button::new(tr(zh, "💾 Save to Primer DB…", "💾 命名存入引物库…")),
                    )
                    .clicked()
                {
                    do_save_db = true;
                }
            });

            ui.separator();

            if let Some(a) = &app.edit_primer.analysis {
                ui.horizontal_wrapped(|ui| {
                    ui.label(format!("Rating: {:.1}", a.rating));
                    ui.label(format!("Len: {} bp", a.length));
                    ui.label(format!("Tm: {:.1} °C", a.tm));
                    ui.label(format!("GC%: {:.1}%", a.gc_percent));
                    ui.label(format!("Degen: {}", a.degeneracy));
                    ui.colored_label(
                        dg_badge_color(a.worst_hairpin_dg(), false),
                        format!("Hairpin: {:.2}", a.worst_hairpin_dg()),
                    );
                    ui.colored_label(
                        dg_badge_color(a.worst_dimer_dg(), false),
                        format!("Dimer: {:.2}", a.worst_dimer_dg()),
                    );
                    ui.colored_label(
                        dg_badge_color(a.worst_false_priming_dg(), false),
                        format!("FalseP: {:.2}", a.worst_false_priming_dg()),
                    );
                });
            }

            ui.separator();
            ui.label(egui::RichText::new(tr(zh, "Restriction Sites on Edited Primer", "突变引物限制性酶切位点变化")).strong());
            egui::ScrollArea::vertical().max_height(210.0).show(ui, |ui| {
                if let Some(res) = &app.edit_primer.enzyme_result {
                    if res.hits.is_empty() {
                        ui.label(tr(zh, "No restriction sites found in selected enzyme set.", "在当前酶集中未检测到酶切位点。"));
                    } else {
                        let orig_names: std::collections::HashSet<&str> = app
                            .edit_primer
                            .orig_enzyme_result
                            .as_ref()
                            .map(|o| o.hits.iter().map(|h| h.enzyme.name.as_str()).collect())
                            .unwrap_or_default();
                        for hit in &res.hits {
                            let is_new = !orig_names.contains(hit.enzyme.name.as_str());
                            let pos_s: Vec<String> =
                                hit.sites.iter().map(|s| s.cut_pos_seq_no.to_string()).collect();
                            let txt = format!(
                                "{}{:<12} {:<12} pos: {}",
                                if is_new { "★ NEW " } else { "      " },
                                hit.enzyme.name,
                                hit.enzyme.site_raw,
                                pos_s.join(", ")
                            );
                            if is_new {
                                ui.colored_label(egui::Color32::from_rgb(35, 145, 65), egui::RichText::new(txt).monospace());
                            } else {
                                ui.label(egui::RichText::new(txt).monospace());
                            }
                        }
                    }
                }
            });
        });

    app.edit_primer.open = open;

    if open_paste {
        app.paste_modal = Some(PasteModalState {
            open: true,
            raw_text: String::new(),
            mode: PasteMode::AsIs,
            target_edit_primer: true,
        });
    }

    if do_analyze || do_apply {
        if let Some(doc) = app.active_doc() {
            if let Some(dna) = doc.active_dna() {
                let start_5p = doc.start_5p;
                let pos0 = idx_from_seq_number(start_5p, app.edit_primer.pos_seq_no, dna.len())
                    .unwrap_or(0);
                let extras = app.extra_false_priming_templates();
                let a = analyze_primer(
                    &app.edit_primer.seq_text,
                    app.edit_primer.strand,
                    pos0,
                    &dna,
                    start_5p,
                    &extras,
                    &app.prefs,
                );
                let enz_res = analyze_restriction_sites(&a.sequence, 1, &app.enzymes);
                app.edit_primer.analysis = Some(a.clone());
                app.edit_primer.enzyme_result = Some(enz_res);
                app.edit_primer.dirty = false;

                if do_apply {
                    let pair = match app.current_pair.take() {
                        Some(ex) => match app.edit_primer.strand {
                            PrimerStrand::Sense => crate::bio::structure::analyze_primer_pair(a, ex.antisense, &dna, &app.prefs),
                            PrimerStrand::AntiSense => crate::bio::structure::analyze_primer_pair(ex.sense, a, &dna, &app.prefs),
                        },
                        None => return,
                    };
                    app.current_pair = Some(pair);
                    app.set_status("Applied edited primer to main view.", false);
                }
            }
        }
    }

    if do_save_db {
        let seq = sanitize_dna(&app.edit_primer.seq_text);
        if !seq.is_empty() {
            let prefix = app
                .active_doc()
                .map(|d| d.name.trim().replace(' ', "_"))
                .filter(|s| !s.is_empty())
                .unwrap_or_else(|| "Primer".to_string());
            let tag = match app.edit_primer.strand {
                PrimerStrand::Sense => "S",
                PrimerStrand::AntiSense => "AS",
            };
            let notes = app
                .edit_primer
                .analysis
                .as_ref()
                .map(|a| format!("Tm {:.1}°C, GC {:.1}%, Rating {:.1}", a.tm, a.gc_percent, a.rating))
                .unwrap_or_else(|| "Saved from Edit Primer".to_string());
            let default_name = format!("{}_{}_{}", prefix, tag, app.edit_primer.pos_seq_no);
            app.open_save_single_primer_dialog(
                default_name,
                app.edit_primer.strand,
                app.edit_primer.pos_seq_no,
                seq,
                notes,
            );
        }
    }

    if do_prime {
        if let Some(doc) = app.active_doc() {
            if let Some(dna) = doc.active_dna() {
                let pos0 = idx_from_seq_number(doc.start_5p, app.edit_primer.pos_seq_no, dna.len())
                    .unwrap_or(0);
                if let Some(next_pos) = find_next_binding_site(
                    &app.edit_primer.seq_text,
                    pos0,
                    app.edit_primer.strand,
                    &dna,
                    app.prefs.free_energy_temp_c,
                ) {
                    app.edit_primer.pos_seq_no = crate::model::iupac::seq_number_at(doc.start_5p, next_pos);
                    app.set_status(format!("Moved to binding site {}", app.edit_primer.pos_seq_no), false);
                } else {
                    app.set_status("No alternate equal or stronger binding site found.", false);
                }
            }
        }
    }
}
