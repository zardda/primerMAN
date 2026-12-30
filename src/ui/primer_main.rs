use crate::model::iupac::{complement_base, seq_number_at};
use crate::model::primer::{PrimerStrand, SecondaryStructureKind};
use crate::ui::app::{GraphKind, PrimerManApp, WorkspaceTab};
use crate::ui::{dg_badge_color, tr};
use eframe::egui;

pub fn draw(app: &mut PrimerManApp, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    let Some(doc) = app.active_doc() else {
        ui.label(tr(zh, "No sequence loaded.", "未加载序列。"));
        return;
    };
    let Some(dna) = doc.active_dna() else {
        ui.colored_label(
            egui::Color32::from_rgb(200, 60, 50),
            tr(
                zh,
                "Selected sequence must be DNA for Primer Design. Translate or open a DNA sequence.",
                "引物设计需要 DNA 序列，请打开 DNA 序列或切换回原始/翻译 DNA。",
            ),
        );
        return;
    };
    let start_5p = doc.start_5p;

    // Action bar
    ui.horizontal_wrapped(|ui| {
        if ui
            .button(egui::RichText::new(tr(zh, "🔍 Search", "🔍 搜索引物")).strong())
            .clicked()
        {
            app.show_search_criteria = true;
        }
        if ui.button(tr(zh, "📋 Search Results", "📋 搜索结果")).clicked() {
            app.show_search_results = true;
        }
        if ui.button(tr(zh, "✏ Edit Primer", "✏ 编辑引物")).clicked() {
            crate::ui::primer_edit::open_for_current(app, app.direct_select_strand);
        }
        if ui.button(tr(zh, "⋈ Multiplex/Nested", "⋈ 多重/巢式")).clicked() {
            app.sync_multiplex_from_search();
            app.active_tab = WorkspaceTab::Multiplex;
        }
        if ui.button(tr(zh, "💾 Save to DB", "💾 存入引物库(对)")).clicked() {
            if let Some(pair) = app.current_pair.clone() {
                let set = app.db_store.active_set_mut();
                let sn = format!("S_{}", pair.sense.seq_no);
                let an = format!("AS_{}", pair.antisense.seq_no);
                if !set.primers.iter().any(|p| p.sequence == pair.sense.sequence) {
                    set.primers.push(crate::model::database::DatabasePrimer {
                        name: sn,
                        strand: PrimerStrand::Sense,
                        seq_no: pair.sense.seq_no,
                        sequence: pair.sense.sequence,
                        notes: "Saved from Primer main view".to_string(),
                        purification: "Desalt".to_string(),
                    });
                }
                if !set.primers.iter().any(|p| p.sequence == pair.antisense.sequence) {
                    set.primers.push(crate::model::database::DatabasePrimer {
                        name: an,
                        strand: PrimerStrand::AntiSense,
                        seq_no: pair.antisense.seq_no,
                        sequence: pair.antisense.sequence,
                        notes: "Saved from Primer main view".to_string(),
                        purification: "Desalt".to_string(),
                    });
                }
                let _ = app.db_store.save();
                app.set_status(tr(zh, "Saved current primer pair to database.", "已将当前引物对存入引物库。"), false);
            }
        }
        let has_pair = app.current_pair.is_some();
        let doc_prefix = app
            .active_doc()
            .map(|d| d.name.trim().replace(' ', "_"))
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| "Primer".to_string());
        if ui
            .add_enabled(has_pair, egui::Button::new(tr(zh, "💾 Save Sense…", "💾 存正义…")))
            .on_hover_text(tr(zh, "Save single Sense primer to database with custom name", "自定义名称将正义链单条引物存入引物库"))
            .clicked()
        {
            if let Some(pair) = app.current_pair.clone() {
                let p = pair.sense;
                app.open_save_single_primer_dialog(
                    format!("{}_F_{}", doc_prefix, p.seq_no),
                    PrimerStrand::Sense,
                    p.seq_no,
                    p.sequence,
                    format!("Tm {:.1}°C, GC {:.1}%, Rating {:.1}", p.tm, p.gc_percent, p.rating),
                );
            }
        }
        if ui
            .add_enabled(has_pair, egui::Button::new(tr(zh, "💾 Save Anti-sense…", "💾 存反义…")))
            .on_hover_text(tr(zh, "Save single Anti-sense primer to database with custom name", "自定义名称将反义链单条引物存入引物库"))
            .clicked()
        {
            if let Some(pair) = app.current_pair.clone() {
                let p = pair.antisense;
                app.open_save_single_primer_dialog(
                    format!("{}_R_{}", doc_prefix, p.seq_no),
                    PrimerStrand::AntiSense,
                    p.seq_no,
                    p.sequence,
                    format!("Tm {:.1}°C, GC {:.1}%, Rating {:.1}", p.tm, p.gc_percent, p.rating),
                );
            }
        }
        if ui
            .add_enabled(has_pair, egui::Button::new(tr(zh, "📄 Interactive MD", "📄 交互式 MD")))
            .on_hover_text(tr(
                zh,
                "Generate an interactive Markdown primer-feature map and open in Whiteboard preview",
                "生成可点击查看引物与上下游序列的交互式 Markdown (.md) 图谱并在白板预览",
            ))
            .clicked()
        {
            if let Some(pair) = app.current_pair.clone() {
                let pfeats = if app.plasmid_map.doc.len() == dna.len() {
                    app.plasmid_map.doc.features.as_slice()
                } else {
                    &[]
                };
                let spec = crate::model::primer_map::build_pcr_primer_map(
                    &doc_prefix,
                    &dna,
                    start_5p,
                    &pair,
                    pfeats,
                );
                app.whiteboard.open_interactive_md_doc(spec.to_markdown(), false);
                app.active_tab = WorkspaceTab::Whiteboard;
                app.set_status(
                    tr(
                        zh,
                        "Generated interactive Markdown primer map in Whiteboard.",
                        "已生成交互式引物 Markdown 图谱并打开白板预览。",
                    ),
                    false,
                );
            }
        }
        ui.separator();
        ui.label(tr(zh, "Direct Select:", "直接点选链:"));
        ui.selectable_value(&mut app.direct_select_strand, PrimerStrand::Sense, egui::RichText::new("Sense (5'→3')").color(egui::Color32::from_rgb(30, 100, 210)));
        ui.selectable_value(&mut app.direct_select_strand, PrimerStrand::AntiSense, egui::RichText::new("Anti-sense").color(egui::Color32::from_rgb(200, 50, 45)));
        ui.label(tr(zh, "Len:", "长度:"));
        if ui
            .add(egui::DragValue::new(&mut app.prefs.default_primer_length).range(10..=70))
            .changed()
        {
            let _ = app.prefs.save();
        }
        ui.separator();
        if ui.button(tr(zh, "Tm Graph", "Tm 曲线")).clicked() {
            app.seq_graph_kind = GraphKind::MeltingTemp;
            app.show_seq_graph = true;
        }
        if ui.button(tr(zh, "GC% Graph", "GC% 曲线")).clicked() {
            app.seq_graph_kind = GraphKind::GcPercent;
            app.show_seq_graph = true;
        }
        if ui.button(tr(zh, "ΔG Graph", "ΔG 曲线")).clicked() {
            app.seq_graph_kind = GraphKind::InternalStability;
            app.show_seq_graph = true;
        }
        if ui.button(tr(zh, "Optical Activity", "光活性")).clicked() {
            app.show_optical_activity = true;
        }
        if ui.button(tr(zh, "Hyb Time", "杂交时间")).clicked() {
            app.show_hyb_time = true;
        }
    });

    ui.separator();

    // 1. Direct Select interactive sequence canvas
    let total_len = dna.len();
    let visible_bases = 110usize.min(total_len.max(1));
    let max_scroll = total_len.saturating_sub(visible_bases);
    app.direct_select_scroll_base = app.direct_select_scroll_base.min(max_scroll);

    ui.group(|ui| {
        ui.horizontal(|ui| {
            ui.label(
                egui::RichText::new(tr(
                    zh,
                    "Direct Select Box (click sequence to place primer on selected strand)",
                    "直接选点区（点击序列任意位置即可在当前链选取引物）",
                ))
                .strong(),
            );
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui.button(">>").clicked() {
                    app.direct_select_scroll_base = (app.direct_select_scroll_base + 50).min(max_scroll);
                }
                if ui.button("<<").clicked() {
                    app.direct_select_scroll_base = app.direct_select_scroll_base.saturating_sub(50);
                }
                ui.add(
                    egui::Slider::new(&mut app.direct_select_scroll_base, 0..=max_scroll)
                        .show_value(false)
                        .text(tr(zh, "Scroll", "滚动")),
                );
            });
        });

        let desired = egui::vec2(ui.available_width(), 94.0);
        let (rect, response) = ui.allocate_exact_size(desired, egui::Sense::click());
        if response.hovered() {
            ui.ctx().set_cursor_icon(egui::CursorIcon::Crosshair);
        }
        let painter = ui.painter_at(rect);
        let bg = if app.prefs.dark_mode {
            egui::Color32::from_rgb(28, 32, 38)
        } else {
            egui::Color32::from_rgb(248, 250, 253)
        };
        painter.rect_filled(rect, 4.0, bg);
        painter.rect_stroke(rect, 4.0, egui::Stroke::new(1.0_f32, egui::Color32::GRAY), egui::StrokeKind::Inside);

        let pad_x = 12.0;
        let char_w = ((rect.width() - pad_x * 2.0) / visible_bases as f32).max(5.5);
        let start_idx = app.direct_select_scroll_base;
        let end_idx = (start_idx + visible_bases).min(total_len);
        let fid = egui::FontId::monospace((char_w * 1.15).clamp(8.5, 13.0));

        // Highlight Sense & Anti-sense spans
        if let Some(pair) = &app.current_pair {
            let (s0, s1) = pair.sense.template_span();
            let (a0, a1) = pair.antisense.template_span();
            for (p0, p1, color, y_off, tag) in [
                (s0, s1, egui::Color32::from_rgb(30, 110, 225), 24.0, "5'→3' Sense"),
                (a0, a1, egui::Color32::from_rgb(210, 55, 50), 58.0, "3'←5' Anti"),
            ] {
                if p1 >= start_idx && p0 < end_idx {
                    let vis0 = p0.max(start_idx) - start_idx;
                    let vis1 = (p1.min(end_idx - 1) - start_idx) + 1;
                    let x0 = rect.left() + pad_x + vis0 as f32 * char_w;
                    let x1 = rect.left() + pad_x + vis1 as f32 * char_w;
                    let hl = egui::Rect::from_min_max(
                        egui::pos2(x0, rect.top() + y_off),
                        egui::pos2(x1, rect.top() + y_off + 20.0),
                    );
                    painter.rect_filled(hl, 3.0, color.gamma_multiply(0.28));
                    painter.rect_stroke(hl, 3.0, egui::Stroke::new(1.5_f32, color), egui::StrokeKind::Inside);
                    painter.text(
                        egui::pos2(x0 + 2.0, hl.top() - 10.0),
                        egui::Align2::LEFT_BOTTOM,
                        tag,
                        egui::FontId::proportional(9.5),
                        color,
                    );
                }
            }
        }

        // Ruler + Sense + Anti-sense text
        let bytes = dna.as_bytes();
        let text_col = if app.prefs.dark_mode { egui::Color32::WHITE } else { egui::Color32::BLACK };
        for (i, idx) in (start_idx..end_idx).enumerate() {
            let x = rect.left() + pad_x + i as f32 * char_w;
            let sn = seq_number_at(start_5p, idx);
            if sn % 10 == 0 || i == 0 {
                painter.text(
                    egui::pos2(x, rect.top() + 12.0),
                    egui::Align2::LEFT_CENTER,
                    format!("{}", sn),
                    egui::FontId::monospace(9.5),
                    egui::Color32::GRAY,
                );
                painter.line_segment(
                    [egui::pos2(x, rect.top() + 18.0), egui::pos2(x, rect.top() + 24.0)],
                    egui::Stroke::new(1.0_f32, egui::Color32::GRAY),
                );
            }
            let base = bytes[idx] as char;
            painter.text(
                egui::pos2(x + char_w * 0.5, rect.top() + 34.0),
                egui::Align2::CENTER_CENTER,
                base.to_string(),
                fid.clone(),
                text_col,
            );
            painter.text(
                egui::pos2(x + char_w * 0.5, rect.top() + 68.0),
                egui::Align2::CENTER_CENTER,
                complement_base(base).to_string(),
                fid.clone(),
                text_col.gamma_multiply(0.75),
            );
        }

        if response.clicked() {
            if let Some(pos) = response.interact_pointer_pos() {
                let rel_x = (pos.x - (rect.left() + pad_x)).max(0.0);
                let col_idx = (rel_x / char_w) as usize;
                let clicked_idx = (start_idx + col_idx).min(total_len.saturating_sub(1));
                app.select_primer_at(clicked_idx, app.direct_select_strand);
            }
        }

        // PCR Product Schematic Overview Bar
        let bar_h = 22.0;
        let (bar_rect, _) = ui.allocate_exact_size(egui::vec2(ui.available_width(), bar_h), egui::Sense::hover());
        let bp = ui.painter_at(bar_rect);
        let mid_y = bar_rect.center().y;
        bp.line_segment(
            [egui::pos2(bar_rect.left() + 8.0, mid_y), egui::pos2(bar_rect.right() - 8.0, mid_y)],
            egui::Stroke::new(3.0_f32, egui::Color32::from_gray(160)),
        );
        let map_x = |idx: usize| -> f32 {
            let t = idx as f32 / total_len.max(1) as f32;
            bar_rect.left() + 8.0 + t * (bar_rect.width() - 16.0)
        };
        if let Some(pair) = &app.current_pair {
            let (s0, s1) = pair.sense.template_span();
            let (a0, a1) = pair.antisense.template_span();
            if a1 >= s0 {
                let amp = egui::Rect::from_min_max(
                    egui::pos2(map_x(s0), mid_y - 6.0),
                    egui::pos2(map_x(a1).max(map_x(s0) + 4.0), mid_y + 6.0),
                );
                bp.rect_filled(amp, 3.0, egui::Color32::from_rgb(55, 165, 100).gamma_multiply(0.55));
                bp.text(
                    amp.center(),
                    egui::Align2::CENTER_CENTER,
                    format!("{} bp", pair.product_length),
                    egui::FontId::proportional(10.5),
                    egui::Color32::WHITE,
                );
            }
            bp.rect_filled(
                egui::Rect::from_min_max(egui::pos2(map_x(s0), mid_y - 8.0), egui::pos2(map_x(s1) + 2.0, mid_y)),
                2.0,
                egui::Color32::from_rgb(30, 110, 225),
            );
            bp.rect_filled(
                egui::Rect::from_min_max(egui::pos2(map_x(a0), mid_y), egui::pos2(map_x(a1) + 2.0, mid_y + 8.0)),
                2.0,
                egui::Color32::from_rgb(210, 55, 50),
            );
        }
    });

    ui.add_space(6.0);

    // 2. Table of Properties
    let Some(pair) = app.current_pair.clone() else {
        ui.label(tr(zh, "Click the sequence above or run Search to analyze primers.", "请在上方点击序列或运行搜索以分析引物。"));
        return;
    };

    let mut save_single_req: Option<(String, PrimerStrand, i32, String, String)> = None;
    let doc_prefix_tbl = app
        .active_doc()
        .map(|d| d.name.trim().replace(' ', "_"))
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "Primer".to_string());

    ui.group(|ui| {
        ui.label(egui::RichText::new(tr(zh, "Table of Properties", "引物属性表")).strong());
        egui::Grid::new("primer_props_grid")
            .striped(true)
            .spacing([18.0, 6.0])
            .show(ui, |ui| {
                for h in [
                    tr(zh, "Primer", "引物"),
                    tr(zh, "Rating", "评分"),
                    tr(zh, "Seq No", "位置"),
                    tr(zh, "Length", "长度"),
                    "Tm (°C)",
                    "GC%",
                    tr(zh, "Degeneracy", "简并度"),
                    "µg/OD",
                    "Ta Opt (°C)",
                    tr(zh, "Sequence (5'→3')", "序列 (5'→3')"),
                    tr(zh, "Action", "操作"),
                ] {
                    ui.label(egui::RichText::new(h).strong());
                }
                ui.end_row();

                for (name, p, strand, tag, col) in [
                    ("Sense", &pair.sense, PrimerStrand::Sense, "F", egui::Color32::from_rgb(30, 105, 220)),
                    ("Anti-sense", &pair.antisense, PrimerStrand::AntiSense, "R", egui::Color32::from_rgb(205, 50, 45)),
                ] {
                    ui.colored_label(col, name);
                    ui.label(egui::RichText::new(format!("{:.1}", p.rating)).strong());
                    ui.label(format!("{}", p.seq_no));
                    ui.label(format!("{} bp", p.length));
                    ui.label(format!("{:.1}", p.tm));
                    ui.label(format!("{:.1}%", p.gc_percent));
                    ui.label(format!("{}", p.degeneracy));
                    ui.label(format!("{:.1}", p.optical.ug_per_od));
                    ui.label("-");
                    ui.label(egui::RichText::new(&p.sequence).monospace());
                    if ui
                        .small_button(tr(zh, "💾 Save…", "💾 命名入库…"))
                        .on_hover_text(tr(zh, "Send this single primer to Primer DB with a custom name", "自定义名称将此单条引物存入引物库"))
                        .clicked()
                    {
                        save_single_req = Some((
                            format!("{}_{}_{}", doc_prefix_tbl, tag, p.seq_no),
                            strand,
                            p.seq_no,
                            p.sequence.clone(),
                            format!("Tm {:.1}°C, GC {:.1}%, Rating {:.1}", p.tm, p.gc_percent, p.rating),
                        ));
                    }
                    ui.end_row();
                }

                ui.label(egui::RichText::new(tr(zh, "Pair / Product", "引物对 / 产物")).strong());
                ui.label(egui::RichText::new(format!("{:.1}", pair.pair_rating)).strong());
                ui.label(format!("{}..{}", pair.sense.seq_no, pair.antisense.seq_no));
                ui.label(format!("{} bp", pair.product_length));
                ui.label(format!("{:.1}", pair.product_tm));
                ui.label("-");
                ui.label("-");
                ui.label("-");
                ui.label(egui::RichText::new(format!("{:.1} °C", pair.ta_opt)).strong());
                ui.label(format!(
                    "ΔTm = {:.1} °C",
                    (pair.sense.tm - pair.antisense.tm).abs()
                ));
                ui.label("-");
                ui.end_row();
            });
    });
    if let Some((name, strand, seq_no, seq, notes)) = save_single_req {
        app.open_save_single_primer_dialog(name, strand, seq_no, seq, notes);
    }

    ui.add_space(6.0);

    // 3. Secondary Structures Matrix + Live Diagram Viewer
    ui.group(|ui| {
        ui.columns(2, |cols| {
            cols[0].label(egui::RichText::new(tr(zh, "Secondary Structures Matrix", "二级结构分析矩阵")).strong());
            egui::Grid::new("sec_struct_matrix")
                .spacing([8.0, 6.0])
                .show(&mut cols[0], |ui| {
                    ui.label("");
                    ui.label(egui::RichText::new("Hairpin").strong());
                    ui.label(egui::RichText::new("Dimer").strong());
                    ui.label(egui::RichText::new("False Priming").strong());
                    ui.end_row();

                    for (label, strand, p) in [
                        ("Sense", PrimerStrand::Sense, &pair.sense),
                        ("Anti-sense", PrimerStrand::AntiSense, &pair.antisense),
                    ] {
                        ui.label(label);
                        for (kind, list) in [
                            (SecondaryStructureKind::Hairpin, &p.hairpins),
                            (SecondaryStructureKind::SelfDimer, &p.dimers),
                            (SecondaryStructureKind::FalsePriming, &p.false_primings),
                        ] {
                            let dg = list.first().map(|s| s.dg).unwrap_or(0.0);
                            let is3 = list.first().map(|s| s.is_3prime).unwrap_or(false);
                            let txt = if list.is_empty() {
                                "None".to_string()
                            } else {
                                format!("{:.1} ({})", dg, list.len())
                            };
                            let selected = !app.show_cross_dimer_in_box
                                && app.selected_structure_btn == (strand, kind);
                            let btn = egui::Button::new(
                                egui::RichText::new(txt).color(dg_badge_color(dg, is3)).strong(),
                            )
                            .selected(selected)
                            .min_size(egui::vec2(105.0, 26.0));
                            if ui.add(btn).clicked() {
                                app.show_cross_dimer_in_box = false;
                                app.selected_structure_btn = (strand, kind);
                            }
                        }
                        ui.end_row();
                    }

                    ui.label("Pair");
                    let cd_dg = pair.worst_cross_dimer_dg();
                    let cd_3p = pair.cross_dimers.first().map(|s| s.is_3prime).unwrap_or(false);
                    let cd_txt = if pair.cross_dimers.is_empty() {
                        "Cross Dimer: None".to_string()
                    } else {
                        format!("Cross Dimer: {:.1} ({})", cd_dg, pair.cross_dimers.len())
                    };
                    if ui
                        .add(
                            egui::Button::new(
                                egui::RichText::new(cd_txt)
                                    .color(dg_badge_color(cd_dg, cd_3p))
                                    .strong(),
                            )
                            .selected(app.show_cross_dimer_in_box),
                        )
                        .clicked()
                    {
                        app.show_cross_dimer_in_box = true;
                    }
                    ui.end_row();
                });

            // Right column: most stable structure viewer + Full Report button
            let (title, items) = if app.show_cross_dimer_in_box {
                ("Cross Dimers (Pair)".to_string(), pair.cross_dimers.clone())
            } else {
                let (strand, kind) = app.selected_structure_btn;
                let p = match strand {
                    PrimerStrand::Sense => &pair.sense,
                    PrimerStrand::AntiSense => &pair.antisense,
                };
                let list = match kind {
                    SecondaryStructureKind::Hairpin => p.hairpins.clone(),
                    SecondaryStructureKind::SelfDimer => p.dimers.clone(),
                    SecondaryStructureKind::FalsePriming => p.false_primings.clone(),
                    SecondaryStructureKind::CrossDimer => pair.cross_dimers.clone(),
                };
                (format!("{} - {}", strand.label(), kind.label()), list)
            };

            cols[1].horizontal(|ui| {
                ui.label(egui::RichText::new(&title).strong());
                if ui.button(tr(zh, "Full Report...", "完整报告...")).clicked() {
                    app.open_structure_report(title.clone(), items.clone());
                }
                if ui.button(tr(zh, "Primer Stability", "引物稳定性图")).clicked() {
                    app.primer_stability_strand = app.selected_structure_btn.0;
                    app.show_primer_stability = true;
                }
            });

            if let Some(best) = items.first() {
                cols[1].colored_label(
                    dg_badge_color(best.dg, best.is_3prime),
                    format!(
                        "ΔG = {:.2} kcal/mol  |  Bonds: {}  {}",
                        best.dg,
                        best.total_bonds,
                        if best.is_3prime { "⚠ 3' end!" } else { "" }
                    ),
                );
                egui::Frame::group(cols[1].style()).show(&mut cols[1], |ui| {
                    for line in &best.diagram_lines {
                        ui.label(egui::RichText::new(line).monospace().size(13.0));
                    }
                });
            } else {
                cols[1].colored_label(
                    egui::Color32::from_rgb(40, 150, 75),
                    tr(
                        zh,
                        "No stable secondary structure found (≥ 3 consecutive bonds, ΔG < 0).",
                        "未检测到稳定二级结构（要求 ≥ 3 个连续碱基配对且 ΔG < 0）。",
                    ),
                );
            }
        });
    });
}
