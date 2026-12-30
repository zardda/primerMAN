use crate::bio::io::finish_import_wizard;
use crate::model::codon::{back_translate_protein, translate_dna, CodonTable};
use crate::model::iupac::{complement_seq, reverse_complement, reverse_seq, sanitize_dna, sanitize_protein, AMINO_ACID_TABLE, IUPAC_TABLE};
use crate::model::sequence::{ActiveSeqKind, SeqType, SequenceDocument};
use crate::ui::app::{PasteMode, PrimerManApp};
use crate::ui::tr;
use eframe::egui;

pub fn draw_all(app: &mut PrimerManApp, ctx: &egui::Context) {
    draw_new_seq(app, ctx);
    draw_preferences(app, ctx);
    draw_rating_params(app, ctx);
    draw_degenerate_bases(app, ctx);
    draw_amino_acids(app, ctx);
    draw_translate_dialog(app, ctx);
    draw_codon_editor(app, ctx);
    draw_import_wizard(app, ctx);
    draw_paste_modal(app, ctx);
    draw_about(app, ctx);
}

fn draw_new_seq(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_new_seq_dialog {
        return;
    }
    let zh = app.is_zh();
    let mut open = app.show_new_seq_dialog;
    let mut create = false;
    egui::Window::new(tr(zh, "New Sequence", "新建序列"))
        .open(&mut open)
        .default_size([480.0, 260.0])
        .show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label(tr(zh, "Name:", "名称:"));
                ui.text_edit_singleline(&mut app.new_seq_name);
                ui.radio_value(&mut app.new_seq_type, SeqType::Dna, "DNA");
                ui.radio_value(&mut app.new_seq_type, SeqType::Protein, "Protein");
            });
            ui.add(egui::TextEdit::multiline(&mut app.new_seq_buffer).desired_rows(8).desired_width(f32::INFINITY).font(egui::TextStyle::Monospace));
            if ui.button(tr(zh, "Create", "创建")).clicked() {
                create = true;
            }
        });
    app.show_new_seq_dialog = open && !create;
    if create {
        let id = app.alloc_doc_id();
        let doc = if app.new_seq_type == SeqType::Protein {
            SequenceDocument::new_protein(id, app.new_seq_name.clone(), String::new(), app.new_seq_buffer.clone())
        } else {
            SequenceDocument::new_dna(id, app.new_seq_name.clone(), String::new(), app.new_seq_buffer.clone())
        };
        app.push_document(doc);
        app.set_status("Created new sequence.", false);
    }
}

fn draw_preferences(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_preferences {
        return;
    }
    let zh = app.is_zh();
    let mut open = app.show_preferences;
    let mut open_rating = false;
    let mut save_reanalyze = false;

    egui::Window::new(tr(zh, "Preferences", "首选项"))
        .open(&mut open)
        .resizable(false)
        .show(ctx, |ui| {
            egui::Grid::new("prefs_grid").spacing([12.0, 6.0]).show(ui, |ui| {
                ui.label(tr(zh, "Default Primer Length:", "默认引物长度:"));
                ui.add(egui::DragValue::new(&mut app.prefs.default_primer_length).range(1..=70).suffix(" bp"));
                ui.end_row();
                ui.label(tr(zh, "Max Pairs Searched:", "最大搜索引物对数:"));
                ui.add(egui::DragValue::new(&mut app.prefs.max_pairs_searched).range(10..=1000));
                ui.end_row();
                ui.label(tr(zh, "Nucleic Acid Conc (pM):", "核酸浓度 (pM):"));
                ui.add(egui::DragValue::new(&mut app.prefs.nucleic_acid_conc_pm).range(1.0..=1_000_000.0).speed(5.0));
                ui.end_row();
                ui.label(tr(zh, "Monovalent Ion Conc (mM):", "单价阳离子浓度 (mM):"));
                ui.add(egui::DragValue::new(&mut app.prefs.monovalent_ion_mm).range(0.0..=2000.0).speed(1.0));
                ui.end_row();
                ui.label(tr(zh, "Free [Mg2+] Conc (mM):", "游离 Mg2+ 浓度 (mM):"));
                ui.add(egui::DragValue::new(&mut app.prefs.free_mg_mm).range(0.0..=100.0).speed(0.1));
                ui.end_row();
                ui.label(tr(zh, "Total [Na+] Equivalent:", "总 [Na+] 等效浓度:"));
                ui.label(egui::RichText::new(format!("{:.2} mM", app.prefs.total_na_eq_mm())).strong());
                ui.end_row();
                ui.label(tr(zh, "Free Energy Temp (°C):", "自由能计算温度 (°C):"));
                ui.add(egui::DragValue::new(&mut app.prefs.free_energy_temp_c).range(0.0..=100.0).speed(0.5));
                ui.end_row();
                ui.label(tr(zh, "External data dir:", "外部数据目录:"));
                ui.text_edit_singleline(&mut app.prefs.data_dir);
                ui.end_row();
                ui.label("Voice waves dir:");
                ui.text_edit_singleline(&mut app.prefs.waves_dir);
                ui.end_row();
            });
            ui.separator();
            ui.horizontal(|ui| {
                if ui.button(tr(zh, "Rating Parameters...", "评分权重参数...")).clicked() {
                    open_rating = true;
                }
                if ui.button(egui::RichText::new(tr(zh, "Apply & Save", "应用并保存")).strong()).clicked() {
                    save_reanalyze = true;
                }
            });
        });

    app.show_preferences = open;
    if open_rating {
        app.show_rating_params = true;
    }
    if save_reanalyze {
        let _ = app.prefs.save();
        app.reanalyze_current_pair();
        app.set_status("Preferences saved and current pair re-analyzed.", false);
    }
}

fn draw_rating_params(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_rating_params {
        return;
    }
    let zh = app.is_zh();
    let mut open = app.show_rating_params;
    egui::Window::new(tr(zh, "Rating Parameters", "评分权重参数"))
        .open(&mut open)
        .resizable(false)
        .show(ctx, |ui| {
            ui.label("Single = 100 - (|ΔG_dimer|·wD + |ΔG_hairpin|·wH + |ΔG_fp|·wF)");
            ui.label("Pair = Avg(S,AS) - |ΔTm|·wTm - |ΔG_cross|·wCD");
            ui.separator();
            let w = &mut app.prefs.rating_weights;
            egui::Grid::new("rw_grid").spacing([10.0, 5.0]).show(ui, |ui| {
                ui.label("Self Dimer weight:"); ui.add(egui::DragValue::new(&mut w.dimer).speed(0.1)); ui.end_row();
                ui.label("Hairpin weight:"); ui.add(egui::DragValue::new(&mut w.hairpin).speed(0.1)); ui.end_row();
                ui.label("False Priming weight:"); ui.add(egui::DragValue::new(&mut w.false_priming).speed(0.1)); ui.end_row();
                ui.label("ΔTm penalty weight:"); ui.add(egui::DragValue::new(&mut w.tm_diff).speed(0.1)); ui.end_row();
                ui.label("Cross Dimer weight:"); ui.add(egui::DragValue::new(&mut w.cross_dimer).speed(0.1)); ui.end_row();
            });
            if ui.button("Apply").clicked() {
                let _ = app.prefs.save();
                app.reanalyze_current_pair();
            }
        });
    app.show_rating_params = open;
}

fn draw_degenerate_bases(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_degenerate_bases {
        return;
    }
    let mut open = app.show_degenerate_bases;
    egui::Window::new("Degenerate Bases (Appendix B)").open(&mut open).resizable(false).show(ctx, |ui| {
        egui::Grid::new("iupac_tbl").striped(true).spacing([14.0, 4.0]).show(ui, |ui| {
            for h in ["Code", "Bases", "Degeneracy", "Meaning"] {
                ui.label(egui::RichText::new(h).strong());
            }
            ui.end_row();
            for row in IUPAC_TABLE {
                ui.label(egui::RichText::new(row.code.to_string()).monospace().strong());
                ui.label(egui::RichText::new(row.bases).monospace());
                ui.label(format!("{}", row.degeneracy));
                ui.label(row.meaning);
                ui.end_row();
            }
        });
    });
    app.show_degenerate_bases = open;
}

fn draw_amino_acids(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_amino_acids {
        return;
    }
    let mut open = app.show_amino_acids;
    egui::Window::new("Amino Acid Symbols (Appendix C)").open(&mut open).show(ctx, |ui| {
        egui::ScrollArea::vertical().max_height(380.0).show(ui, |ui| {
            egui::Grid::new("aa_tbl").striped(true).spacing([14.0, 4.0]).show(ui, |ui| {
                for h in ["1-letter", "3-letter", "Name", "Category"] {
                    ui.label(egui::RichText::new(h).strong());
                }
                ui.end_row();
                for a in AMINO_ACID_TABLE {
                    ui.label(egui::RichText::new(a.one.to_string()).monospace().strong());
                    ui.label(a.three);
                    ui.label(a.name);
                    ui.label(a.category);
                    ui.end_row();
                }
            });
        });
    });
    app.show_amino_acids = open;
}

fn draw_translate_dialog(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_translate_dialog {
        return;
    }
    let zh = app.is_zh();
    let mut open = app.show_translate_dialog;
    let mut run = false;
    let title = if app.translate_to_protein {
        tr(zh, "Translate DNA → Protein", "翻译 DNA → 蛋白")
    } else {
        tr(zh, "Back-translate Protein → DNA", "反向翻译 蛋白 → DNA")
    };
    egui::Window::new(title).open(&mut open).resizable(false).show(ctx, |ui| {
        ui.horizontal(|ui| {
            ui.label(tr(zh, "Codon Table:", "密码子表:"));
            let cur_name = app.codon_tables.get(app.translate_table_idx).map(|t| t.name.clone()).unwrap_or_default();
            egui::ComboBox::from_id_salt("trans_codon_cb")
                .selected_text(cur_name)
                .show_ui(ui, |ui| {
                    for (i, t) in app.codon_tables.iter().enumerate() {
                        ui.selectable_value(&mut app.translate_table_idx, i, &t.name);
                    }
                });
        });
        if app.translate_to_protein {
            ui.horizontal(|ui| {
                ui.label(tr(zh, "Reading Frame:", "阅读框:"));
                for f in [1i8, 2, 3, -1, -2, -3] {
                    ui.selectable_value(&mut app.translate_frame, f, format!("{:+}", f));
                }
            });
        }
        if ui.button(tr(zh, "Translate", "执行翻译")).clicked() {
            run = true;
        }
    });
    app.show_translate_dialog = open && !run;
    if run {
        let to_protein = app.translate_to_protein;
        let frame = app.translate_frame;
        let tbl_idx = app.translate_table_idx;
        let tbl = app.codon_tables[tbl_idx].clone();
        let mut status: Option<(String, bool)> = None;
        let mut refresh_pair = false;
        if let Some(doc) = app.active_doc_mut() {
            if to_protein {
                if let Some(dna) = doc.active_dna() {
                    let prot = translate_dna(&dna, &tbl, frame);
                    doc.translated_protein = Some(prot);
                    doc.active_kind = ActiveSeqKind::TranslatedProtein;
                    doc.reading_frame = frame;
                    doc.codon_table_idx = tbl_idx;
                    status = Some((
                        format!("Translated to Protein ({}, frame {:+}).", tbl.name, frame),
                        false,
                    ));
                } else {
                    status = Some((
                        "Active sequence must be DNA to translate to Protein.".to_string(),
                        true,
                    ));
                }
            } else if doc.active_seq_type() == SeqType::Protein {
                let dna = back_translate_protein(doc.active_seq(), &tbl);
                doc.translated_dna = Some(dna);
                doc.active_kind = ActiveSeqKind::TranslatedDna;
                doc.codon_table_idx = tbl_idx;
                refresh_pair = true;
                status = Some((
                    format!("Back-translated to degenerate DNA ({}).", tbl.name),
                    false,
                ));
            } else {
                status = Some((
                    "Active sequence must be Protein to back-translate to DNA.".to_string(),
                    true,
                ));
            }
        }
        if refresh_pair {
            app.init_default_primer_pair();
        }
        if let Some((msg, is_err)) = status {
            app.set_status(msg, is_err);
        }
    }
}

fn draw_codon_editor(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_codon_editor {
        return;
    }
    let mut open = app.show_codon_editor;
    egui::Window::new("Edit Codon Table").open(&mut open).default_size([620.0, 440.0]).show(ctx, |ui| {
        ui.horizontal(|ui| {
            let names: Vec<String> = app.codon_tables.iter().map(|t| t.name.clone()).collect();
            let cur_name = names.get(app.codon_editor_table_idx).cloned().unwrap_or_default();
            egui::ComboBox::from_id_salt("codon_edit_cb")
                .selected_text(cur_name)
                .show_ui(ui, |ui| {
                    for (i, n) in names.iter().enumerate() {
                        if ui.selectable_value(&mut app.codon_editor_table_idx, i, n).clicked() {
                            app.codon_editor_name_buf = n.clone();
                        }
                    }
                });
            if ui.button("New Table").clicked() {
                let mut cloned: CodonTable = app.codon_tables[0].clone();
                cloned.is_standard = false;
                cloned.name = format!("New Organism {}", app.codon_tables.len());
                app.codon_editor_name_buf = cloned.name.clone();
                app.codon_tables.push(cloned);
                app.codon_editor_table_idx = app.codon_tables.len() - 1;
            }
            let is_std = app.codon_tables[app.codon_editor_table_idx].is_standard;
            if ui.add_enabled(!is_std, egui::Button::new("Delete")).clicked() {
                app.codon_tables.remove(app.codon_editor_table_idx);
                app.codon_editor_table_idx = 0;
            }
        });
        let is_std = app.codon_tables[app.codon_editor_table_idx].is_standard;
        if !is_std {
            ui.horizontal(|ui| {
                ui.label("Name:");
                if ui.text_edit_singleline(&mut app.codon_editor_name_buf).changed() {
                    app.codon_tables[app.codon_editor_table_idx].name = app.codon_editor_name_buf.clone();
                }
                ui.separator();
                ui.label("Move codon:");
                ui.add(egui::TextEdit::singleline(&mut app.codon_editor_move_codon).desired_width(48.0));
                ui.label("→ AA:");
                let mut aa_s = app.codon_editor_target_aa.to_string();
                if ui.add(egui::TextEdit::singleline(&mut aa_s).desired_width(28.0)).changed() {
                    if let Some(c) = aa_s.chars().next() {
                        app.codon_editor_target_aa = c.to_ascii_uppercase();
                    }
                }
                if ui.button("Move").clicked() {
                    let c = app.codon_editor_move_codon.clone();
                    let t = app.codon_editor_target_aa;
                    app.codon_tables[app.codon_editor_table_idx].move_codon(&c, t);
                }
            });
        } else {
            ui.colored_label(egui::Color32::GRAY, "The Standard codon table is read-only. Click 'New Table' to customize.");
        }
        ui.separator();
        egui::ScrollArea::vertical().max_height(310.0).show(ui, |ui| {
            let tbl = &app.codon_tables[app.codon_editor_table_idx];
            egui::Grid::new("codon_slots_grid").striped(true).spacing([14.0, 4.0]).show(ui, |ui| {
                for h in ["AA", "Consensus", "Codons"] {
                    ui.label(egui::RichText::new(h).strong());
                }
                ui.end_row();
                for slot in &tbl.slots {
                    ui.label(egui::RichText::new(slot.aa.to_string()).monospace().strong());
                    ui.label(egui::RichText::new(&slot.consensus).monospace());
                    ui.label(egui::RichText::new(slot.codons.join("  ")).monospace());
                    ui.end_row();
                }
            });
        });
    });
    app.show_codon_editor = open;
}

fn draw_import_wizard(app: &mut PrimerManApp, ctx: &egui::Context) {
    let Some(mut wiz) = app.import_wizard.take() else {
        return;
    };
    let mut chosen_line: Option<usize> = None;
    let mut open = wiz.open;
    egui::Window::new("Import Sequence Wizard (double-click first sequence line)")
        .open(&mut open)
        .default_size([620.0, 380.0])
        .show(ctx, |ui| {
            ui.label("Everything above the selected line becomes the Header; everything from it onward is parsed as sequence.");
            egui::ScrollArea::vertical().max_height(300.0).show(ui, |ui| {
                for (i, line) in wiz.raw_lines.iter().enumerate() {
                    let resp = ui.selectable_label(false, egui::RichText::new(format!("{:>4}: {}", i + 1, line)).monospace().size(12.0));
                    if resp.double_clicked() {
                        chosen_line = Some(i);
                    }
                }
            });
        });
    if let Some(line_idx) = chosen_line {
        let id = app.alloc_doc_id();
        let doc = finish_import_wizard(id, wiz.suggested_name, wiz.file_path, &wiz.raw_lines, line_idx, wiz.expected_type);
        app.push_document(doc);
        app.set_status("Imported sequence via wizard.", false);
    } else if open {
        wiz.open = true;
        app.import_wizard = Some(wiz);
    }
}

fn draw_paste_modal(app: &mut PrimerManApp, ctx: &egui::Context) {
    let Some(mut pm) = app.paste_modal.take() else {
        return;
    };
    let mut open = pm.open;
    let mut apply = false;
    egui::Window::new("Paste Sequence Mode").open(&mut open).default_width(440.0).show(ctx, |ui| {
        ui.label("Paste DNA/oligo text below and choose transformation:");
        ui.add(egui::TextEdit::multiline(&mut pm.raw_text).desired_rows(4).desired_width(f32::INFINITY).font(egui::TextStyle::Monospace));
        ui.horizontal(|ui| {
            ui.radio_value(&mut pm.mode, PasteMode::AsIs, "As Is");
            ui.radio_value(&mut pm.mode, PasteMode::Reversed, "Reversed");
            ui.radio_value(&mut pm.mode, PasteMode::Complemented, "Complemented");
            ui.radio_value(&mut pm.mode, PasteMode::ReverseComplemented, "Reverse Complemented");
        });
        if ui.button("Apply Paste").clicked() {
            apply = true;
        }
    });
    if apply {
        let clean = sanitize_dna(&pm.raw_text);
        let transformed = match pm.mode {
            PasteMode::AsIs => clean,
            PasteMode::Reversed => reverse_seq(&clean),
            PasteMode::Complemented => complement_seq(&clean),
            PasteMode::ReverseComplemented => reverse_complement(&clean),
        };
        if pm.target_edit_primer {
            app.edit_primer.seq_text = transformed.chars().take(70).collect();
            app.edit_primer.dirty = true;
        } else if let Some(doc) = app.active_doc_mut() {
            if doc.active_seq_type() == SeqType::Protein {
                doc.original_seq.push_str(&sanitize_protein(&pm.raw_text));
            } else {
                doc.original_seq.push_str(&transformed);
            }
            doc.dirty = true;
        }
    } else if open {
        pm.open = true;
        app.paste_modal = Some(pm);
    }
}

fn draw_about(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.show_about {
        return;
    }
    let zh = app.is_zh();
    let mut open = app.show_about;
    egui::Window::new(tr(zh, "About primerMAN", "关于 primerMAN"))
        .open(&mut open)
        .resizable(true)
        .default_width(580.0)
        .show(ctx, |ui| {
            egui::ScrollArea::vertical()
                .id_salt("about_primerman_scroll")
                .max_height(520.0)
                .show(ui, |ui| {
                    ui.heading(concat!("primerMAN v", env!("CARGO_PKG_VERSION")));
                    ui.label(tr(
                        zh,
                        "Open-source pure-Rust + egui/eframe molecular biology workbench (MIT License; see exclusions below).",
                        "基于纯 Rust 与 egui/eframe 构建的开源分子生物学与引物设计工作台（代码采用 MIT 许可证，第三方数据详见下文排除说明）。",
                    ));
                    ui.add_space(4.0);
                    ui.label(tr(
                        zh,
                        "Workflows: Primer Design & Search · Oligo Analysis & Zuker MFE 2D Folding · Split-Marker Knockout (1F–8R) & Point Mutation Card-Flow · Multi-Track Genome Browser · Sanger .ab1 Trace Alignment · Plasmid Map & Auto-Annotation · Molecular Cloning Workbench (Digest/Gel, Golden Gate, Gibson, Gateway) · Freeform Markdown Note & Whiteboard (.md) · primerman-cli (45 AI tools + MCP server).",
                        "主要模块：引物设计与检索 · 寡核苷酸分析与 Zuker MFE 二维折叠 · 敲除/点突变卡片流程（1F–8R / Mut-F/Mut-R）· 多轨基因组浏览 · Sanger .ab1 测序峰图比对 · 质粒图谱与自动注释 · 分子克隆工作台（酶切电泳模拟、Golden Gate、Gibson、Gateway）· 自由 Markdown 笔记与引物白板 (.md) · primerman-cli（45 项 AI 工具 + MCP 服务）。",
                    ));

                    ui.separator();
                    ui.label(egui::RichText::new(tr(zh, "Loaded Libraries & Engines", "内置数据库与算法引擎")).strong());
                    ui.label(format!(
                        "{}: {}  |  {}: {}  |  {}: {}",
                        tr(zh, "Restriction Enzymes", "限制性内切酶"),
                        app.enzymes.len(),
                        tr(zh, "Biological Motifs", "生物模体"),
                        app.motifs.len(),
                        tr(zh, "Codon Tables", "密码子表"),
                        app.codon_tables.len()
                    ));
                    ui.label(tr(
                        zh,
                        "Thermodynamics: Breslauer (1986), SantaLucia (1998), Freier/Rychlik Tm, Wetmur Product Tm.",
                        "热力学模型：Breslauer (1986)、SantaLucia (1998)、Freier/Rychlik Tm、Wetmur 产物 Tm。",
                    ));
                    ui.label(tr(
                        zh,
                        "Secondary Structures: Hairpin (Groebe & Uhlenbeck), Dimer, Cross Dimer, False Priming, Zuker MFE 2D Folding.",
                        "二级结构：发夹（Groebe & Uhlenbeck）、二聚体、交叉二聚体、错配引发、Zuker MFE 二维折叠。",
                    ));
                    ui.label(tr(
                        zh,
                        "Genome & Trace Alignment: FASTA/GTF/GFF3/BED/bedGraph/WIG/VCF/SAM/AB1 viewer, Gotoh affine-gap semi-global alignment, heterozygous double-peak detection & AA change annotation.",
                        "基因组与峰图比对：FASTA/GTF/GFF3/BED/bedGraph/WIG/VCF/SAM/AB1 多轨浏览，Gotoh 仿射空位半全局比对，杂合双峰检测与氨基酸突变注释。",
                    ));

                    ui.separator();
                    ui.label(egui::RichText::new(tr(zh, "Links, Attribution & Data Sources", "代码仓库、上游归属与数据来源")).strong());
                    egui::Grid::new("about_links_grid")
                        .num_columns(2)
                        .spacing([12.0, 5.0])
                        .show(ui, |ui| {
                            ui.label(tr(zh, "Source Repository:", "代码仓库："));
                            ui.hyperlink_to(
                                "https://github.com/zardda/primerMAN",
                                "https://github.com/zardda/primerMAN",
                            );
                            ui.end_row();

                            ui.label(tr(zh, "Citation:", "引用说明："));
                            ui.horizontal_wrapped(|ui| {
                                ui.label(tr(
                                    zh,
                                    "If you use primerMAN in your research or publications, please cite",
                                    "如您在科研或论文中使用了本软件，请引用本仓库：",
                                ));
                                ui.hyperlink_to(
                                    "https://github.com/zardda/primerMAN",
                                    "https://github.com/zardda/primerMAN",
                                );
                            });
                            ui.end_row();

                            ui.label(tr(zh, "Releases & Installers:", "版本发布与下载："));
                            ui.hyperlink_to(
                                "https://github.com/zardda/primerMAN/releases",
                                "https://github.com/zardda/primerMAN/releases",
                            );
                            ui.end_row();

                            ui.label(tr(zh, "Issues & Feedback:", "问题反馈："));
                            ui.hyperlink_to(
                                "https://github.com/zardda/primerMAN/issues",
                                "https://github.com/zardda/primerMAN/issues",
                            );
                            ui.end_row();

                            ui.label(tr(zh, "Split-Marker Upstream (MIT):", "敲除/突变上游 (MIT)："));
                            ui.vertical(|ui| {
                                ui.horizontal_wrapped(|ui| {
                                    ui.hyperlink_to(
                                        "HaidonKing/fg-knockout-primer-designer",
                                        "https://github.com/HaidonKing/fg-knockout-primer-designer",
                                    );
                                    ui.label("— Copyright (c) 2026 HaidonKing (MIT)");
                                });
                                ui.horizontal_wrapped(|ui| {
                                    ui.label(tr(zh, "via", "经由"));
                                    ui.hyperlink_to(
                                        "zardda/primer-designer",
                                        "https://github.com/zardda/primer-designer",
                                    );
                                    ui.label("(Goswami, 2012)");
                                });
                            });
                            ui.end_row();

                            ui.label(tr(zh, "Built-in PH-1 Genome:", "内置禾谷镰孢 PH-1："));
                            ui.vertical(|ui| {
                                ui.hyperlink_to(
                                    "NWAFU FgBase YL 1.0 (http://fgbase.wheatscab.com/)",
                                    "http://fgbase.wheatscab.com/",
                                );
                                ui.label(
                                    egui::RichText::new(tr(
                                        zh,
                                        "Lu et al., 2022 — NOT covered by MIT License; see data/README.md",
                                        "Lu et al., 2022 — 不适用本软件 MIT 许可，详见 data/README.md",
                                    ))
                                    .size(10.8)
                                    .color(egui::Color32::GRAY),
                                );
                            });
                            ui.end_row();
                        });

                    ui.separator();
                    ui.label(
                        egui::RichText::new(tr(
                            zh,
                            "License Scope, Notices & Takedown Policy",
                            "开源许可范围、声明与通知移除说明",
                        ))
                        .strong(),
                    );
                    ui.label(
                        egui::RichText::new(tr(
                            zh,
                            "primerMAN software source code is licensed under the MIT License (Copyright (c) 2026 zardda). Derivative MIT portions in src/ko/, src/ui/ko_ui/, and config.json.example retain Copyright (c) 2026 HaidonKing. Full license texts for all statically linked Rust crates and embedded default fonts (including Ubuntu Font License 1.0, SIL OFL-1.1, Hack/Bitstream Vera, Apache-2.0, BSD-3-Clause, Unicode-3.0, and MIT) are bundled in THIRD_PARTY_LICENSES.txt and summarized in THIRD_PARTY_NOTICES.md.",
                            "primerMAN 源代码基于 MIT 许可证开源（Copyright (c) 2026 zardda）。其中 src/ko/、src/ui/ko_ui/ 及 config.json.example 衍生自 HaidonKing/fg-knockout-primer-designer，保留 Copyright (c) 2026 HaidonKing 的 MIT 版权声明。所有静态链接 Rust 依赖及内嵌默认字体（含 Ubuntu Font License 1.0、SIL OFL-1.1、Hack/Bitstream Vera、Apache-2.0、BSD-3-Clause、Unicode-3.0、MIT）的完整许可正文均随安装包附带于 THIRD_PARTY_LICENSES.txt 与 THIRD_PARTY_NOTICES.md。",
                        ))
                        .size(11.3),
                    );
                    ui.add_space(4.0);
                    ui.label(
                        egui::RichText::new(
                            "Third-Party Data Exclusion: Bundled Fusarium graminearum PH-1 genome and annotation files under data/ (NWAFU FgBase YL 1.0, Lu et al., 2022) are NOT public-domain and are NOT covered by this MIT License. All rights and redistribution terms belong to Northwest A&F University / FgBase (see data/README.md).",
                        )
                        .size(11.0)
                        .color(egui::Color32::GRAY),
                    );
                    ui.add_space(3.0);
                    ui.label(
                        egui::RichText::new(
                            "Notice & Takedown: If any rightsholder believes that any portion of this repository, software, or bundled dataset infringes their copyright, trademark, database rights, or other intellectual property rights, please open an issue at https://github.com/zardda/primerMAN/issues. Verified items will be promptly attributed, modified, or removed.",
                        )
                        .size(11.0)
                        .color(egui::Color32::GRAY),
                    );
                });
        });
    app.show_about = open;
}
