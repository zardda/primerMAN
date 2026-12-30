use crate::model::iupac::{complement_seq, seq_number_at};
use crate::model::sequence::{ActiveSeqKind, SeqType, StrandView};
use crate::ui::app::{GraphKind, PasteModalState, PasteMode, PrimerManApp};
use crate::ui::{base_color, tr};
use eframe::egui;

pub fn draw(app: &mut PrimerManApp, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    let dark = app.prefs.dark_mode;

    if app.docs.is_empty() {
        ui.centered_and_justified(|ui| {
            ui.label(tr(zh, "No sequence open. Use File → Open or New.", "未打开序列，请点击 文件 → 打开 或 新建。"));
        });
        return;
    }

    // Toolbar
    ui.horizontal_wrapped(|ui| {
        if ui.button(tr(zh, "Open", "打开")).clicked() {
            app.open_file_dialog(SeqType::Dna);
        }
        if ui.button(tr(zh, "Save", "保存")).clicked() {
            app.save_active_dialog(false);
        }
        ui.separator();
        ui.toggle_value(&mut app.show_header, tr(zh, "Header", "头部信息"));
        ui.label(tr(zh, "5' Seq No:", "5'起始编号:"));
        let resp = ui.add(egui::TextEdit::singleline(&mut app.start_5p_text).desired_width(55.0));
        if resp.lost_focus() {
            if let Ok(v) = app.start_5p_text.trim().parse::<i32>() {
                if v == 0 {
                    app.set_status("Sequence number 0 is not valid. Base numbering goes from -1 to 1.", true);
                    app.start_5p_text = "1".to_string();
                } else if let Some(d) = app.active_doc_mut() {
                    d.start_5p = v;
                    let len = d.active_seq().len();
                    app.sync_search_range_to_active_doc(len, v);
                    app.reanalyze_current_pair();
                }
            }
        }
        ui.separator();
        ui.label(tr(zh, "Group:", "分组:"));
        ui.selectable_value(&mut app.base_grouping, 3, "3");
        ui.selectable_value(&mut app.base_grouping, 10, "10");
        ui.separator();
        ui.selectable_value(&mut app.strand_view, StrandView::Sense, "S");
        ui.selectable_value(&mut app.strand_view, StrandView::AntiSense, "A");
        ui.selectable_value(&mut app.strand_view, StrandView::DsDna, "dsDNA");
        ui.separator();

        // Active Sequence Selector (Original / Translated DNA / Translated Protein)
        let (has_tdna, has_tprot, active_kind, orig_type) = {
            let d = &app.docs[app.active_doc_idx];
            (
                d.translated_dna.is_some(),
                d.translated_protein.is_some(),
                d.active_kind,
                d.seq_type,
            )
        };
        let mut new_kind = active_kind;
        egui::ComboBox::from_id_salt("active_seq_kind")
            .selected_text(match active_kind {
                ActiveSeqKind::Original => tr(zh, "Original", "原始序列"),
                ActiveSeqKind::TranslatedDna => tr(zh, "Translated DNA", "翻译 DNA"),
                ActiveSeqKind::TranslatedProtein => tr(zh, "Translated Protein", "翻译蛋白"),
            })
            .show_ui(ui, |ui| {
                ui.selectable_value(&mut new_kind, ActiveSeqKind::Original, tr(zh, "Original", "原始序列"));
                if has_tdna {
                    ui.selectable_value(&mut new_kind, ActiveSeqKind::TranslatedDna, tr(zh, "Translated DNA", "翻译 DNA"));
                }
                if has_tprot {
                    ui.selectable_value(&mut new_kind, ActiveSeqKind::TranslatedProtein, tr(zh, "Translated Protein", "翻译蛋白"));
                }
            });
        if new_kind != active_kind {
            app.docs[app.active_doc_idx].active_kind = new_kind;
            app.init_default_primer_pair();
        }

        if ui.button(tr(zh, "To Protein", "翻译为蛋白")).clicked() {
            app.translate_to_protein = true;
            app.show_translate_dialog = true;
        }
        if ui.button(tr(zh, "To DNA", "反译为DNA")).clicked() {
            app.translate_to_protein = false;
            app.show_translate_dialog = true;
        }
        if ui.button(tr(zh, "Codon Table", "密码子表")).clicked() {
            app.show_codon_editor = true;
            app.codon_editor_name_buf = app
                .codon_tables
                .get(app.codon_editor_table_idx)
                .map(|t| t.name.clone())
                .unwrap_or_default();
        }
        ui.menu_button(tr(zh, "📈 Graphs ▾", "📈 曲线图 ▾"), |ui| {
            if ui
                .button(tr(zh, "Melting Temp (Tm)", "解链温度曲线 (Tm)"))
                .clicked()
            {
                app.seq_graph_kind = GraphKind::MeltingTemp;
                app.show_seq_graph = true;
                ui.close_menu();
            }
            if ui.button("GC%").clicked() {
                app.seq_graph_kind = GraphKind::GcPercent;
                app.show_seq_graph = true;
                ui.close_menu();
            }
            if ui
                .button(tr(zh, "Internal Stability (5-mer ΔG)", "内部稳定性 (5-mer ΔG)"))
                .clicked()
            {
                app.seq_graph_kind = GraphKind::InternalStability;
                app.show_seq_graph = true;
                ui.close_menu();
            }
        });
        ui.menu_button(tr(zh, "📊 Reports ▾", "📊 报告 ▾"), |ui| {
            if ui
                .button(tr(zh, "Optical Activity & MW", "光活性与分子量"))
                .clicked()
            {
                app.show_optical_activity = true;
                ui.close_menu();
            }
            if ui
                .button(tr(zh, "Hybridization Time", "杂交时间计算"))
                .clicked()
            {
                app.show_hyb_time = true;
                ui.close_menu();
            }
            if ui
                .button(tr(zh, "Internal Stability (Primer)", "引物内部稳定性"))
                .clicked()
            {
                app.show_primer_stability = true;
                ui.close_menu();
            }
        });
        if ui.button(tr(zh, "Paste Special", "选择性粘贴")).clicked() {
            let clip = ui.input(|_| String::new());
            app.paste_modal = Some(PasteModalState {
                open: true,
                raw_text: clip,
                mode: PasteMode::AsIs,
                target_edit_primer: false,
            });
        }
        let speaking = app.speaker.is_speaking();
        let sp_lbl = if speaking {
            tr(zh, "⏹ Stop Voice", "⏹ 停止朗读")
        } else {
            tr(zh, "🔊 Speak", "🔊 朗读序列")
        };
        if ui.button(sp_lbl).clicked() {
            if speaking {
                app.speaker.stop();
            } else {
                let seq = app.docs[app.active_doc_idx].active_seq().to_string();
                let preview: String = seq.chars().take(120).collect();
                if let Err(e) = app.speaker.speak_sequence(&preview, &app.prefs.waves_dir) {
                    app.set_status(e, true);
                }
            }
        }
        ui.checkbox(&mut app.speak_while_typing, tr(zh, "Key Voice", "键入语音"));
        let _ = orig_type;
    });

    // Find & Go To row
    ui.horizontal(|ui| {
        ui.label(tr(zh, "Find:", "查找:"));
        ui.add(egui::TextEdit::singleline(&mut app.find_query).desired_width(180.0));
        if ui.button(tr(zh, "Find Next", "查找下一个")).clicked() && !app.find_query.is_empty() {
            let q = app.find_query.trim().to_ascii_uppercase();
            let seq = app.docs[app.active_doc_idx].active_seq().to_ascii_uppercase();
            let start = (app.find_cursor + 1).min(seq.len());
            let found = seq[start..]
                .find(&q)
                .map(|p| start + p)
                .or_else(|| seq.find(&q));
            if let Some(pos) = found {
                app.find_cursor = pos;
                let seq_no = seq_number_at(app.docs[app.active_doc_idx].start_5p, pos);
                app.set_status(format!("Found '{}' at position {}", q, seq_no), false);
            } else {
                app.set_status(format!("Pattern '{}' not found.", q), true);
            }
        }
        ui.separator();
        ui.label(tr(zh, "Go To:", "跳转位置:"));
        ui.add(egui::TextEdit::singleline(&mut app.goto_pos_text).desired_width(70.0));
        if ui.button(tr(zh, "Go", "跳转")).clicked() {
            if let Ok(sn) = app.goto_pos_text.trim().parse::<i32>() {
                let d = &app.docs[app.active_doc_idx];
                if let Some(idx) = crate::model::iupac::idx_from_seq_number(d.start_5p, sn, d.active_seq().len()) {
                    app.find_cursor = idx;
                    app.align_cursor_col = idx;
                    app.set_status(format!("Jumped to Seq No {}", sn), false);
                } else {
                    app.set_status("Position out of range (note: 0 is invalid).", true);
                }
            }
        }
    });

    ui.separator();

    // Header area
    if app.show_header {
        let mut hdr = app.docs[app.active_doc_idx].header.clone();
        egui::CollapsingHeader::new(tr(zh, "Sequence Header", "序列头部信息"))
            .default_open(true)
            .show(ui, |ui| {
                if ui
                    .add(
                        egui::TextEdit::multiline(&mut hdr)
                            .desired_rows(2)
                            .desired_width(f32::INFINITY)
                            .font(egui::TextStyle::Monospace),
                    )
                    .changed()
                {
                    app.docs[app.active_doc_idx].header = hdr;
                    app.docs[app.active_doc_idx].dirty = true;
                }
            });
    }

    // If Alignment document -> dedicated alignment editor with gap insert/delete & live consensus
    let is_aln = app.docs[app.active_doc_idx].is_alignment();
    if is_aln {
        draw_alignment_view(app, ui, zh, dark);
        return;
    }

    // Standard single DNA/Protein formatted view + direct editable box
    let doc_idx = app.active_doc_idx;
    let start_5p = app.docs[doc_idx].start_5p;
    let seq_type = app.docs[doc_idx].active_seq_type();
    let active_seq = app.docs[doc_idx].active_seq().to_string();
    let group = app.base_grouping;
    let strand_view = app.strand_view;
    let find_q = app.find_query.trim().to_ascii_uppercase();
    let find_pos = app.find_cursor;

    egui::ScrollArea::both().auto_shrink([false, false]).show(ui, |ui| {
        let per_line = 60usize;
        let line_len = active_seq.len();
        if line_len > 0 {
            let mut row = 0usize;
            while row < line_len {
                let end = (row + per_line).min(line_len);
                let chunk = &active_seq[row..end];
                let num = seq_number_at(start_5p, row);

                ui.horizontal(|ui| {
                    ui.label(
                        egui::RichText::new(format!("{:>6} ", num))
                            .monospace()
                            .color(egui::Color32::GRAY),
                    );
                    if seq_type == SeqType::Dna {
                        let show_sense = strand_view != StrandView::AntiSense;
                        let show_anti = strand_view != StrandView::Sense;
                        ui.vertical(|ui| {
                            ui.spacing_mut().item_spacing.y = 1.0;
                            if show_sense {
                                render_colored_grouped_line(ui, chunk, group, row, find_pos, &find_q, dark, false);
                            }
                            if show_anti {
                                let comp = complement_seq(chunk);
                                render_colored_grouped_line(ui, &comp, group, row, find_pos, &find_q, dark, true);
                            }
                        });
                    } else {
                        render_colored_grouped_line(ui, chunk, group, row, find_pos, &find_q, dark, false);
                    }
                });
                ui.add_space(4.0);
                row += per_line;
            }
        }

        ui.separator();
        ui.label(tr(zh, "Direct Sequence Editor (edits update DNA/Protein immediately):", "直接编辑序列（实时同步更新）:"));
        let mut editable = active_seq.clone();
        let resp = ui.add(
            egui::TextEdit::multiline(&mut editable)
                .desired_rows(5)
                .desired_width(f32::INFINITY)
                .font(egui::TextStyle::Monospace),
        );
        if resp.changed() {
            let cleaned = if seq_type == SeqType::Dna {
                crate::model::iupac::sanitize_dna(&editable)
            } else {
                crate::model::iupac::sanitize_protein(&editable)
            };
            if app.speak_while_typing && cleaned.len() > active_seq.len() {
                if let Some(last) = cleaned.chars().last() {
                    app.speaker.speak_letter(last, &app.prefs.waves_dir);
                }
            }
            let d = &mut app.docs[doc_idx];
            match d.active_kind {
                ActiveSeqKind::Original => d.original_seq = cleaned,
                ActiveSeqKind::TranslatedDna => d.translated_dna = Some(cleaned),
                ActiveSeqKind::TranslatedProtein => d.translated_protein = Some(cleaned),
            }
            d.dirty = true;
            app.enzyme_result = None;
            app.motif_result = None;
        }
    });
}

#[allow(clippy::too_many_arguments)]
fn render_colored_grouped_line(
    ui: &mut egui::Ui,
    chunk: &str,
    group: usize,
    row_offset: usize,
    find_pos: usize,
    find_q: &str,
    dark: bool,
    dim_complement: bool,
) {
    let mut job = egui::text::LayoutJob::default();
    let font_id = egui::FontId::monospace(14.0);
    for (i, ch) in chunk.chars().enumerate() {
        if i > 0 && i % group == 0 {
            job.append(
                " ",
                0.0,
                egui::TextFormat {
                    font_id: font_id.clone(),
                    ..Default::default()
                },
            );
        }
        let abs_idx = row_offset + i;
        let is_hit = !find_q.is_empty() && abs_idx >= find_pos && abs_idx < find_pos + find_q.len();
        let mut color = base_color(ch, dark);
        if dim_complement {
            color = color.gamma_multiply(0.75);
        }
        let bg = if is_hit {
            egui::Color32::from_rgba_unmultiplied(255, 220, 40, 140)
        } else {
            egui::Color32::TRANSPARENT
        };
        job.append(
            &ch.to_string(),
            0.0,
            egui::TextFormat {
                font_id: font_id.clone(),
                color,
                background: bg,
                ..Default::default()
            },
        );
    }
    ui.label(job);
}

fn draw_alignment_view(app: &mut PrimerManApp, ui: &mut egui::Ui, zh: bool, dark: bool) {
    let doc_idx = app.active_doc_idx;
    let (entry_names, bias_idx, show_min) = {
        let aln = app.docs[doc_idx].alignment.as_ref().unwrap();
        (
            aln.entries.iter().map(|e| e.name.clone()).collect::<Vec<_>>(),
            aln.bias_index,
            aln.show_minority,
        )
    };

    ui.horizontal_wrapped(|ui| {
        ui.label(tr(zh, "Bias Majority by:", "多数一致序列偏置参考:"));
        let mut new_bias = bias_idx;
        egui::ComboBox::from_id_salt("bias_seq_combo")
            .selected_text(entry_names.get(bias_idx).cloned().unwrap_or_default())
            .show_ui(ui, |ui| {
                for (i, n) in entry_names.iter().enumerate() {
                    ui.selectable_value(&mut new_bias, i, n);
                }
            });
        let mut new_min = show_min;
        ui.checkbox(&mut new_min, tr(zh, "Show Minority Consensus", "显示少数一致序列"));
        if new_bias != bias_idx || new_min != show_min {
            if let Some(aln) = &mut app.docs[doc_idx].alignment {
                aln.bias_index = new_bias;
                aln.show_minority = new_min;
            }
            app.docs[doc_idx].refresh_consensus_seq();
            app.init_default_primer_pair();
        }
        ui.separator();
        ui.label(format!(
            "{} [row={}, col={}]",
            tr(zh, "Edit Gap (Space=insert, Del=remove):", "空位编辑 (空格插入/Del删除):"),
            app.align_cursor_row + 1,
            app.align_cursor_col + 1
        ));
        if ui.button("+ Gap").clicked() {
            if let Some(aln) = &mut app.docs[doc_idx].alignment {
                aln.insert_gap(app.align_cursor_row, app.align_cursor_col);
            }
            app.docs[doc_idx].refresh_consensus_seq();
        }
        if ui.button("- Gap").clicked() {
            if let Some(aln) = &mut app.docs[doc_idx].alignment {
                aln.delete_gap(app.align_cursor_row, app.align_cursor_col);
            }
            app.docs[doc_idx].refresh_consensus_seq();
        }
    });

    // Keyboard gap editing inside alignment view
    let insert_gap_key = ui.input(|i| i.key_pressed(egui::Key::Space));
    let del_gap_key = ui.input(|i| i.key_pressed(egui::Key::Delete));
    if !ui.ctx().wants_keyboard_input() {
        if insert_gap_key {
            if let Some(aln) = &mut app.docs[doc_idx].alignment {
                aln.insert_gap(app.align_cursor_row, app.align_cursor_col);
            }
            app.docs[doc_idx].refresh_consensus_seq();
        } else if del_gap_key {
            if let Some(aln) = &mut app.docs[doc_idx].alignment {
                aln.delete_gap(app.align_cursor_row, app.align_cursor_col);
            }
            app.docs[doc_idx].refresh_consensus_seq();
        }
    }

    let aln = app.docs[doc_idx].alignment.as_ref().unwrap().clone();
    let maj = aln.majority_consensus();
    let min = aln.minority_consensus();
    let total_len = aln.max_len();
    let per_line = 70usize;

    egui::ScrollArea::both().auto_shrink([false, false]).show(ui, |ui| {
        let mut col = 0usize;
        while col < total_len {
            let end = (col + per_line).min(total_len);
            ui.label(
                egui::RichText::new(format!("          {:>5} .. {:<5}", col + 1, end))
                    .monospace()
                    .color(egui::Color32::GRAY),
            );
            for (r, entry) in aln.entries.iter().enumerate() {
                let slice = &entry.seq[col.min(entry.seq.len())..end.min(entry.seq.len())];
                let maj_slice = &maj[col.min(maj.len())..end.min(maj.len())];
                ui.horizontal(|ui| {
                    let lbl = format!("{:<10}", entry.name);
                    if ui
                        .selectable_label(r == app.align_cursor_row, egui::RichText::new(lbl).monospace())
                        .clicked()
                    {
                        app.align_cursor_row = r;
                        app.align_cursor_col = col;
                    }
                    let mut job = egui::text::LayoutJob::default();
                    let fid = egui::FontId::monospace(13.0);
                    for (k, ch) in slice.chars().enumerate() {
                        let mch = maj_slice.as_bytes().get(k).copied().unwrap_or(b'-') as char;
                        let mismatch = ch != mch && ch != '-';
                        let bg = if mismatch {
                            egui::Color32::from_rgba_unmultiplied(240, 100, 90, 95)
                        } else {
                            egui::Color32::TRANSPARENT
                        };
                        job.append(
                            &ch.to_string(),
                            0.0,
                            egui::TextFormat {
                                font_id: fid.clone(),
                                color: base_color(ch, dark),
                                background: bg,
                                ..Default::default()
                            },
                        );
                    }
                    ui.label(job);
                });
            }
            // Majority row
            let maj_slice = &maj[col.min(maj.len())..end.min(maj.len())];
            ui.horizontal(|ui| {
                ui.label(
                    egui::RichText::new(format!("{:<10}", "Majority"))
                        .monospace()
                        .strong()
                        .color(egui::Color32::from_rgb(30, 100, 200)),
                );
                ui.label(egui::RichText::new(maj_slice).monospace().strong());
            });
            if show_min {
                let min_slice = &min[col.min(min.len())..end.min(min.len())];
                ui.horizontal(|ui| {
                    ui.label(
                        egui::RichText::new(format!("{:<10}", "Minority"))
                            .monospace()
                            .color(egui::Color32::from_rgb(160, 70, 180)),
                    );
                    ui.label(egui::RichText::new(min_slice).monospace());
                });
            }
            ui.add_space(8.0);
            col += per_line;
        }
    });
}
