use crate::ko::mut_primer::{MutItem, MutResult, TxSummary};
use crate::model::primer::PrimerStrand;
use crate::ui::ko_ui::card_flow::{
    draw_canvas_toolbar, draw_dna_protein_comparison_panel, draw_dot_grid, draw_flow_card,
    draw_flow_edge, draw_primer_card_menu, CardCanvasState, DbPrimerOption, FlowAccent, FlowEdge,
    PrimerMenuAction,
};
use crate::ui::ko_ui::theme::{self, BAD_FG, IGN_BG, IGN_FG, MK_BG, MK_FG, NAVY, OK_BG, OK_FG};
use egui::{
    text::{LayoutJob, TextFormat},
    Color32, CornerRadius, FontId, Margin, Pos2, RichText, Sense, Stroke, TextureHandle,
    TextureOptions, Vec2,
};

pub struct MutCardState {
    pub result: MutResult,
    pub svg_rgba: Option<(u32, u32, Vec<u8>)>,
    pub texture: Option<TextureHandle>,
}

impl MutCardState {
    pub fn refresh_svg_texture(&mut self) {
        self.svg_rgba = crate::ko::svg_render::render_svg_to_rgba(&self.result.svg, 2.0).ok();
        self.texture = None;
    }

    pub fn ensure_texture(&mut self, ctx: &egui::Context) -> Option<&TextureHandle> {
        if self.texture.is_none() {
            if let Some((w, h, rgba)) = self.svg_rgba.take() {
                let img = egui::ColorImage::from_rgba_premultiplied([w as usize, h as usize], &rgba);
                self.texture = Some(ctx.load_texture(
                    format!("mut_svg_{}", self.result.gene),
                    img,
                    TextureOptions::LINEAR,
                ));
            }
        }
        self.texture.as_ref()
    }
}

pub enum MutAction {
    LoadTx(String),
    RunMutate {
        gid: String,
        muts: String,
        tx: String,
    },
    ExportXlsx,
    ExportCsv,
    CopySeqs,
    CopyText(String, String),
    Clear,
    SaveSvg {
        filename: String,
        svg: String,
    },
    SavePng {
        filename: String,
        svg: String,
    },
    SendToDatabase {
        gene: String,
        primers: Vec<(String, String)>,
    },
    SendCdsToManager {
        name: String,
        chrom: String,
        segs: Vec<[i64; 2]>,
        strand: String,
        desc: String,
    },
    SendMutCdsToManager {
        name: String,
        seq: String,
        desc: String,
    },
    SendGenomicToManager {
        name: String,
        chrom: String,
        start: i64,
        end: i64,
        strand: String,
        desc: String,
    },
    ZoomSvg {
        title: String,
        texture: TextureHandle,
    },
    SelectCandidatePair {
        item_idx: usize,
        cand_idx: usize,
    },
    SelectDbOuter {
        is_7f: bool,
        name: String,
        seq: String,
        tm: f64,
    },
    PrimerMenu(PrimerMenuAction),
    ExportGraphToWhiteboard {
        item_idx: usize,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MutViewMode {
    CardFlow,
    ClassicTable,
}

impl Default for MutViewMode {
    fn default() -> Self {
        Self::CardFlow
    }
}

pub struct MutTabState {
    pub gene_input: String,
    pub last_loaded_gene: String,
    pub selected_tx: String,
    pub tx_list: Vec<TxSummary>,
    pub muts_input: String,
    pub status: String,
    pub busy: bool,
    pub card: Option<MutCardState>,
    pub active_site_idx: usize,
    pub view_mode: MutViewMode,
    pub show_full_seq_diff: bool,
    pub canvas: CardCanvasState,
}

impl Default for MutTabState {
    fn default() -> Self {
        Self {
            gene_input: String::new(),
            last_loaded_gene: String::new(),
            selected_tx: String::new(),
            tx_list: Vec::new(),
            muts_input: String::new(),
            status: String::new(),
            busy: false,
            card: None,
            active_site_idx: 0,
            view_mode: MutViewMode::CardFlow,
            show_full_seq_diff: false,
            canvas: CardCanvasState::default(),
        }
    }
}

const MUT_EXAMPLES: [(&str, &str, &str); 4] = [
    ("① 标准正链：FG2G33560 · 125C>G", "FG2G33560", "125C>G"),
    ("② 简写识别WT：FG1G15140 · 250G", "FG1G15140", "250G"),
    ("③ 负链含内含子：FG1G00280 · 300C>T", "FG1G00280", "300C>T"),
    ("④ 多位点单点：FG2G33560 · 125C>G, 300C>T", "FG2G33560", "125C>G, 300C>T"),
];

fn mut_default_layout(canvas: &mut CardCanvasState, key: &str) {
    canvas.layout_key = key.to_string();
    canvas.positions.clear();
    canvas.positions.insert("7F".to_string(), Pos2::new(14.0, 18.0));
    canvas.positions.insert("MutR".to_string(), Pos2::new(294.0, 18.0));
    canvas.positions.insert("MutF".to_string(), Pos2::new(594.0, 18.0));
    canvas.positions.insert("8R".to_string(), Pos2::new(894.0, 18.0));
    canvas.positions.insert("site".to_string(), Pos2::new(64.0, 294.0));
    canvas.positions.insert("oepcr".to_string(), Pos2::new(554.0, 294.0));
}

fn marked_seq_job(seq: &str, idx1: usize, dark: bool) -> LayoutJob {
    let mut job = LayoutJob::default();
    let base_fg = if dark {
        theme::TEXT_DARK
    } else {
        Color32::from_rgb(0x26, 0x33, 0x3F)
    };
    let normal_fmt = TextFormat {
        font_id: FontId::monospace(11.6),
        color: base_fg,
        ..Default::default()
    };
    let hi_fmt = TextFormat {
        font_id: FontId::monospace(12.2),
        color: if dark {
            Color32::from_rgb(0xFF, 0x8C, 0x91)
        } else {
            BAD_FG
        },
        background: if dark {
            Color32::from_rgb(0x4D, 0x20, 0x24)
        } else {
            Color32::from_rgb(0xFD, 0xEC, 0xEC)
        },
        ..Default::default()
    };

    let bytes = seq.as_bytes();
    let pos = idx1.saturating_sub(1).min(bytes.len());
    if pos > 0 {
        let prefix: String = bytes[..pos].iter().map(|b| b.to_ascii_lowercase() as char).collect();
        job.append(&prefix, 0.0, normal_fmt.clone());
    }
    if pos < bytes.len() {
        let ch = (bytes[pos].to_ascii_uppercase() as char).to_string();
        job.append(&ch, 0.0, hi_fmt);
    }
    if pos + 1 < bytes.len() {
        let suffix: String = bytes[pos + 1..]
            .iter()
            .map(|b| b.to_ascii_lowercase() as char)
            .collect();
        job.append(&suffix, 0.0, normal_fmt);
    }
    job
}

impl MutTabState {
    pub fn clear_results(&mut self) {
        self.card = None;
        self.tx_list.clear();
        self.selected_tx.clear();
        self.last_loaded_gene.clear();
        self.active_site_idx = 0;
        self.canvas.layout_key.clear();
    }

    pub fn set_tx_list(&mut self, list: Vec<TxSummary>, selected: &str) {
        self.tx_list = list;
        if !selected.is_empty() && self.tx_list.iter().any(|x| x.tx == selected) {
            self.selected_tx = selected.to_string();
        } else if let Some(first) = self.tx_list.first() {
            self.selected_tx = first.tx.clone();
        } else {
            self.selected_tx.clear();
        }
    }

    pub fn render(
        &mut self,
        ctx: &egui::Context,
        ui: &mut egui::Ui,
        sample_gene: Option<&str>,
        db_primers: &[DbPrimerOption],
        dark: bool,
    ) -> Vec<MutAction> {
        let mut actions = Vec::new();
        let muted = theme::muted_color(dark);

        theme::card_frame(dark).show(ui, |ui| {
            let avail = ui.available_width();
            let wide = avail >= 680.0;

            let render_gene_col = |state: &mut MutTabState, ui: &mut egui::Ui, actions: &mut Vec<MutAction>| {
                ui.label(RichText::new("基因号").size(13.5).strong());
                ui.horizontal(|ui| {
                    let hint = sample_gene
                        .map(|s| format!("例如：{}", s))
                        .unwrap_or_else(|| "例如：FG2G33560".to_string());
                    let resp = ui.add(
                        egui::TextEdit::singleline(&mut state.gene_input)
                            .hint_text(hint)
                            .desired_width((ui.available_width() - 88.0).max(120.0))
                            .font(egui::FontId::monospace(14.0))
                            .margin(Margin::symmetric(10, 7)),
                    );
                    if resp.lost_focus() {
                        let g = state.gene_input.trim().to_string();
                        if !g.is_empty() && g != state.last_loaded_gene {
                            state.last_loaded_gene = g.clone();
                            actions.push(MutAction::LoadTx(g));
                        }
                    }
                    if theme::mini_btn(ui, "刷新转录本", dark).clicked() {
                        let g = state.gene_input.trim().to_string();
                        if !g.is_empty() {
                            state.last_loaded_gene = g.clone();
                            actions.push(MutAction::LoadTx(g));
                        }
                    }
                });
            };

            let render_tx_col = |state: &mut MutTabState, ui: &mut egui::Ui| {
                ui.label(RichText::new("转录本（默认自动选最长 CDS）").size(13.5).strong());
                let cur_label = if state.tx_list.is_empty() {
                    "自动选择最长 CDS 转录本".to_string()
                } else {
                    state
                        .tx_list
                        .iter()
                        .enumerate()
                        .find(|(_, x)| x.tx == state.selected_tx)
                        .map(|(i, x)| {
                            format!(
                                "{}（CDS {} bp · {} 外显子{}）",
                                x.tx,
                                x.cds_len,
                                x.n_exons,
                                if i == 0 { " · 默认最长" } else { "" }
                            )
                        })
                        .unwrap_or_else(|| "自动选择最长 CDS 转录本".to_string())
                };
                egui::ComboBox::from_id_salt("mut_tx_combo")
                    .selected_text(cur_label)
                    .width(ui.available_width().max(160.0))
                    .show_ui(ui, |ui| {
                        if state.tx_list.is_empty() {
                            ui.selectable_value(
                                &mut state.selected_tx,
                                String::new(),
                                "自动选择最长 CDS 转录本",
                            );
                        } else {
                            for (i, x) in state.tx_list.iter().enumerate() {
                                let lbl = format!(
                                    "{}（CDS {} bp · {} 外显子{}）",
                                    x.tx,
                                    x.cds_len,
                                    x.n_exons,
                                    if i == 0 { " · 默认最长" } else { "" }
                                );
                                ui.selectable_value(&mut state.selected_tx, x.tx.clone(), lbl);
                            }
                        }
                    });
            };

            if wide {
                ui.columns(2, |cols| {
                    render_gene_col(self, &mut cols[0], &mut actions);
                    render_tx_col(self, &mut cols[1]);
                });
            } else {
                render_gene_col(self, ui, &mut actions);
                ui.add_space(6.0);
                render_tx_col(self, ui);
            }

            ui.add_space(10.0);
            ui.label(
                RichText::new("CDS 点突变位点（第几位碱基，单点突变；多个用逗号/空格分隔，各自独立出一对 Mut-F / Mut-R）")
                    .size(13.0)
                    .strong(),
            );
            let m_resp = ui.add_sized(
                [ui.available_width(), 36.0],
                egui::TextEdit::singleline(&mut self.muts_input)
                    .hint_text("例如：125C>G 或简写 125G（多个：125C>G, 300C>T）")
                    .font(egui::FontId::monospace(14.0))
                    .margin(Margin::symmetric(10, 8)),
            );
            if m_resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)) && !self.busy {
                actions.push(MutAction::RunMutate {
                    gid: self.gene_input.clone(),
                    muts: self.muts_input.clone(),
                    tx: self.selected_tx.clone(),
                });
            }

            ui.add_space(6.0);
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new("输入例子（点击填入）：").size(12.0).color(muted).strong());
                for (label, g, m) in MUT_EXAMPLES {
                    let pill = egui::Button::new(
                        RichText::new(label)
                            .size(11.8)
                            .color(if dark {
                                theme::TEXT_DARK
                            } else {
                                Color32::from_rgb(0x2B, 0x4C, 0x6F)
                            }),
                    )
                    .fill(if dark {
                        Color32::from_rgb(0x23, 0x2F, 0x3D)
                    } else {
                        Color32::from_rgb(0xF0, 0xF4, 0xF8)
                    })
                    .stroke(Stroke::new(
                        1.0_f32,
                        if dark {
                            theme::BORDER_DARK
                        } else {
                            Color32::from_rgb(0xD4, 0xDD, 0xE6)
                        },
                    ))
                    .corner_radius(CornerRadius::same(14))
                    .min_size(egui::vec2(0.0, 24.0));
                    if ui.add(pill).clicked() {
                        self.gene_input = g.to_string();
                        self.muts_input = m.to_string();
                        self.last_loaded_gene = g.to_string();
                        self.tx_list.clear();
                        self.selected_tx.clear();
                        self.status = format!("已填入例子：{} · {}（点击「生成点突变引物」）", g, m);
                        actions.push(MutAction::LoadTx(g.to_string()));
                    }
                }
            });

            ui.add_space(4.0);
            ui.label(
                RichText::new(
                    "采用等长重叠（完全反向互补）方案，构建突变片段时扩增 7F–Mut-R 与 Mut-F–8R；支持卡片连线排版、候选引物下拉切换与 DNA/蛋白实时对照。",
                )
                .size(12.0)
                .color(muted),
            );

            ui.add_space(10.0);
            let has_res = self.card.is_some();
            ui.horizontal_wrapped(|ui| {
                if theme::primary_btn(ui, "生成点突变引物", !self.busy).clicked() {
                    actions.push(MutAction::RunMutate {
                        gid: self.gene_input.clone(),
                        muts: self.muts_input.clone(),
                        tx: self.selected_tx.clone(),
                    });
                }
                if theme::ghost_btn(ui, "导出 Excel", has_res && !self.busy, dark).clicked() {
                    actions.push(MutAction::ExportXlsx);
                }
                if theme::ghost_btn(ui, "导出 CSV", has_res && !self.busy, dark).clicked() {
                    actions.push(MutAction::ExportCsv);
                }
                if theme::ghost_btn(ui, "复制 Mut 引物序列", has_res && !self.busy, dark).clicked() {
                    actions.push(MutAction::CopySeqs);
                }
                if theme::ghost_btn(ui, "清空", !self.busy, dark).clicked() {
                    actions.push(MutAction::Clear);
                }
            });

            if self.busy || !self.status.is_empty() {
                ui.add_space(6.0);
                ui.horizontal(|ui| {
                    if self.busy {
                        ui.add(egui::Spinner::new().size(15.0));
                    }
                    ui.label(RichText::new(&self.status).size(13.0).color(if dark {
                        theme::TEXT_DARK
                    } else {
                        Color32::from_rgb(0x4B, 0x5B, 0x6E)
                    }));
                });
            }
        });

        // Results area
        if self.card.is_some() {
            let item_tags: Vec<(String, String)> = self
                .card
                .as_ref()
                .unwrap()
                .result
                .items
                .iter()
                .map(|it| (it.mut_tag.clone(), it.aa.label.clone()))
                .collect();
            if self.active_site_idx >= item_tags.len() {
                self.active_site_idx = 0;
            }

            ui.add_space(10.0);
            ui.horizontal_wrapped(|ui| {
                if !item_tags.is_empty() {
                    ui.label(RichText::new("突变位点：").size(12.5).strong().color(muted));
                    for (si, (tag, aa_lbl)) in item_tags.iter().enumerate() {
                        let short_aa: String = aa_lbl.chars().take(18).collect();
                        let lbl = format!("#{} {} ({})", si + 1, tag, short_aa);
                        if ui.selectable_label(self.active_site_idx == si, lbl).clicked() {
                            self.active_site_idx = si;
                        }
                    }
                }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    ui.selectable_value(
                        &mut self.view_mode,
                        MutViewMode::ClassicTable,
                        "📄 经典表格与报告",
                    );
                    ui.selectable_value(
                        &mut self.view_mode,
                        MutViewMode::CardFlow,
                        "🗂 卡片连线画布",
                    );
                });
            });

            // Always show the prominent DNA & Protein Comparison Panel above the canvas/table
            if let Some(card) = &self.card {
                if let Some(item) = card.result.items.get(self.active_site_idx) {
                    ui.add_space(6.0);
                    draw_dna_protein_comparison_panel(
                        ui,
                        &card.result,
                        item,
                        &mut self.show_full_seq_diff,
                        dark,
                    );
                }
            }

            match self.view_mode {
                MutViewMode::CardFlow => {
                    self.render_card_flow(ctx, ui, db_primers, dark, &mut actions);
                }
                MutViewMode::ClassicTable => {
                    if let Some(card) = &mut self.card {
                        ui.add_space(8.0);
                        render_classic_mut_card(ctx, ui, card, dark, &mut actions);
                    }
                }
            }
        }

        actions
    }

    fn render_card_flow(
        &mut self,
        ctx: &egui::Context,
        ui: &mut egui::Ui,
        db_primers: &[DbPrimerOption],
        dark: bool,
        actions: &mut Vec<MutAction>,
    ) {
        let Some(card) = &mut self.card else {
            return;
        };
        let r = card.result.clone();
        let item_idx = self.active_site_idx.min(r.items.len().saturating_sub(1));
        let Some(item) = r.items.get(item_idx).cloned() else {
            return;
        };
        let tex_opt = card.ensure_texture(ctx).cloned();

        let layout_key = format!("mut_{}_{}_{}", r.gene, r.tx, item.idx);
        if self.canvas.layout_key != layout_key {
            mut_default_layout(&mut self.canvas, &layout_key);
        }

        ui.add_space(8.0);
        let mut auto_layout = false;
        let mut export_wb = false;
        draw_canvas_toolbar(
            ui,
            &mut self.canvas,
            &format!(
                "🗂 {} ({}) · {} 点突变重叠延伸卡片连线图",
                r.gene, r.tx, item.mut_tag
            ),
            dark,
            &mut auto_layout,
            &mut export_wb,
        );
        if auto_layout {
            mut_default_layout(&mut self.canvas, &layout_key);
        }
        if export_wb {
            actions.push(MutAction::ExportGraphToWhiteboard { item_idx });
        }

        ui.add_space(4.0);
        let canvas_w = ui.available_width().max(640.0);
        let canvas_h = 520.0_f32;
        let (canvas_rect, bg_resp) =
            ui.allocate_exact_size(Vec2::new(canvas_w, canvas_h), Sense::drag());

        if bg_resp.dragged() && self.canvas.dragging_card.is_none() {
            self.canvas.pan += bg_resp.drag_delta();
        }

        let painter = ui.painter_at(canvas_rect);
        draw_dot_grid(&painter, canvas_rect, self.canvas.pan, self.canvas.zoom, dark);

        // Pre-seed default sizes
        self.canvas
            .sizes
            .entry("7F".to_string())
            .or_insert(Vec2::new(260.0, 224.0));
        self.canvas
            .sizes
            .entry("MutR".to_string())
            .or_insert(Vec2::new(280.0, 232.0));
        self.canvas
            .sizes
            .entry("MutF".to_string())
            .or_insert(Vec2::new(280.0, 232.0));
        self.canvas
            .sizes
            .entry("8R".to_string())
            .or_insert(Vec2::new(260.0, 224.0));
        self.canvas
            .sizes
            .entry("site".to_string())
            .or_insert(Vec2::new(450.0, 192.0));
        self.canvas
            .sizes
            .entry("oepcr".to_string())
            .or_insert(Vec2::new(560.0, 192.0));

        let edges = build_mut_flow_edges(&item);
        for e in &edges {
            let src_r = self
                .canvas
                .card_screen_rect(canvas_rect.min, &e.from, Vec2::new(270.0, 220.0));
            let dst_r = self
                .canvas
                .card_screen_rect(canvas_rect.min, &e.to, Vec2::new(270.0, 220.0));
            draw_flow_edge(&painter, src_r, dst_r, e, dark);
        }

        let active_cand_idx = item
            .candidates
            .iter()
            .position(|c| c.seq_f.eq_ignore_ascii_case(&item.pair.seq_f));

        // 1. Card 7F (Outer Forward)
        {
            let f7 = r.f7.clone();
            let badge = f7
                .as_ref()
                .map(|x| format!("{} nt · {:.1}°C", x.seq.len(), x.tm))
                .unwrap_or_else(|| "未自动获取".to_string());
            let mut menu_actions = Vec::new();
            draw_flow_card(
                ui,
                canvas_rect,
                &mut self.canvas,
                "7F",
                "7F · 上游外侧正向",
                &badge,
                FlowAccent::Green,
                260.0,
                224.0,
                dark,
                |ui| {
                    let muted = theme::muted_color(dark);
                    let cur_lbl = f7
                        .as_ref()
                        .map(|x| format!("{} ({:.1}°C)", x.name, x.tm))
                        .unwrap_or_else(|| "从引物库选择 7F…".to_string());
                    ui.horizontal(|ui| {
                        ui.label(RichText::new("选引物:").size(11.0).color(muted));
                        egui::ComboBox::from_id_salt(("mut_7f_combo", &r.gene, item.idx))
                            .selected_text(RichText::new(cur_lbl).size(11.2))
                            .width(190.0)
                            .show_ui(ui, |ui| {
                                if db_primers.is_empty() {
                                    ui.label(RichText::new("引物库暂无引物").size(11.0).color(muted));
                                } else {
                                    ui.label(
                                        RichText::new("从引物库替换 7F")
                                            .size(10.8)
                                            .color(muted)
                                            .strong(),
                                    );
                                    for dbp in db_primers {
                                        let lbl = format!(
                                            "📚 {} ({}nt · {:.1}°C)",
                                            dbp.name,
                                            dbp.sequence.len(),
                                            dbp.tm_est
                                        );
                                        let is_cur = f7
                                            .as_ref()
                                            .map_or(false, |x| x.seq.eq_ignore_ascii_case(&dbp.sequence));
                                        if ui.selectable_label(is_cur, lbl).clicked() && !is_cur {
                                            actions.push(MutAction::SelectDbOuter {
                                                is_7f: true,
                                                name: dbp.name.clone(),
                                                seq: dbp.sequence.clone(),
                                                tm: dbp.tm_est,
                                            });
                                        }
                                    }
                                }
                            });
                    });
                    ui.add_space(4.0);
                    if let Some(ref f7r) = f7 {
                        egui::Frame::new()
                            .fill(if dark {
                                Color32::from_rgb(20, 24, 32)
                            } else {
                                Color32::from_rgb(246, 249, 253)
                            })
                            .stroke(Stroke::new(1.0_f32, theme::border_color(dark)))
                            .corner_radius(CornerRadius::same(6))
                            .inner_margin(Margin::symmetric(6, 4))
                            .show(ui, |ui| {
                                egui::ScrollArea::horizontal()
                                    .id_salt(("mut_7f_seq", item.idx))
                                    .auto_shrink([false, true])
                                    .show(ui, |ui| {
                                        ui.add(
                                            egui::Label::new(
                                                RichText::new(&f7r.seq).monospace().size(11.3),
                                            )
                                            .selectable(true)
                                            .wrap_mode(egui::TextWrapMode::Extend),
                                        );
                                    });
                            });
                        ui.add_space(3.0);
                        ui.label(
                            RichText::new(format!(
                                "Tm {:.1}°C · 坐标 {}–{}",
                                f7r.tm, f7r.g_start, f7r.g_end
                            ))
                            .size(10.8)
                            .color(muted),
                        );
                        if let Some(ta) = item.ta_left {
                            ui.label(
                                RichText::new(format!("与 {} 建议 Ta ≈ {:.1}°C", item.name_r, ta))
                                    .size(10.8)
                                    .color(muted),
                            );
                        }
                        ui.add_space(4.0);
                        ui.separator();
                        ui.add_space(2.0);
                        draw_primer_card_menu(
                            ui,
                            &format!("{}_{}", r.gene, f7r.name),
                            &f7r.seq,
                            None,
                            PrimerStrand::Sense,
                            Some(item.pair.seq_r.clone()),
                            &format!("Mut {} outer 7F", r.gene),
                            dark,
                            &mut menu_actions,
                        );
                    } else {
                        ui.label(
                            RichText::new("未自动获取 7F，可通过上方下拉从引物库指定。")
                                .size(11.2)
                                .color(muted),
                        );
                    }
                },
            );
            for ma in menu_actions {
                actions.push(MutAction::PrimerMenu(ma));
            }
        }

        // 2. Card Mut-R (Overlap Reverse Primer)
        {
            let p = &item.pair;
            let badge = format!("{} nt · WT {:.1}°C", p.len, p.tm_wt_r);
            let mut menu_actions = Vec::new();
            draw_flow_card(
                ui,
                canvas_rect,
                &mut self.canvas,
                "MutR",
                &format!("{} · 突变反向 (与 7F 配对)", item.name_r),
                &badge,
                FlowAccent::Red,
                280.0,
                232.0,
                dark,
                |ui| {
                    let muted = theme::muted_color(dark);
                    draw_mut_candidate_combo(
                        ui,
                        ("mut_r_cand_combo", &r.gene, item.idx),
                        &item,
                        active_cand_idx,
                        item_idx,
                        dark,
                        actions,
                    );
                    ui.add_space(3.0);
                    egui::Frame::new()
                        .fill(if dark {
                            Color32::from_rgb(20, 24, 32)
                        } else {
                            Color32::from_rgb(246, 249, 253)
                        })
                        .stroke(Stroke::new(1.0_f32, theme::border_color(dark)))
                        .corner_radius(CornerRadius::same(6))
                        .inner_margin(Margin::symmetric(6, 4))
                        .show(ui, |ui| {
                            egui::ScrollArea::horizontal()
                                .id_salt(("mut_r_seq_box", item.idx))
                                .auto_shrink([false, true])
                                .show(ui, |ui| {
                                    ui.add(
                                        egui::Label::new(marked_seq_job(&p.seq_r, p.mut_idx_r, dark))
                                            .selectable(true)
                                            .wrap_mode(egui::TextWrapMode::Extend),
                                    );
                                });
                        });
                    ui.add_space(3.0);
                    ui.label(
                        RichText::new(format!(
                            "WT Tm {:.1}°C · 全长 {:.1}°C · GC {:.1}%",
                            p.tm_wt_r, p.tm_full, p.gc
                        ))
                        .size(10.8)
                        .color(muted),
                    );
                    ui.label(
                        RichText::new(format!(
                            "翼长 {}/{} nt · HP {:.2} · HD {:.2}",
                            p.left_len, p.right_len, p.hp, p.hd
                        ))
                        .size(10.6)
                        .color(muted),
                    );
                    ui.add_space(4.0);
                    ui.separator();
                    ui.add_space(2.0);
                    draw_primer_card_menu(
                        ui,
                        &format!("{}_{}", r.gene, item.name_r),
                        &p.seq_r,
                        None,
                        PrimerStrand::AntiSense,
                        r.f7.as_ref().map(|x| x.seq.clone()).or_else(|| Some(p.seq_f.clone())),
                        &format!("{} {} ({})", r.gene, item.mut_tag, item.aa.label),
                        dark,
                        &mut menu_actions,
                    );
                },
            );
            for ma in menu_actions {
                actions.push(MutAction::PrimerMenu(ma));
            }
        }

        // 3. Card Mut-F (Overlap Forward Primer)
        {
            let p = &item.pair;
            let badge = format!("{} nt · WT {:.1}°C", p.len, p.tm_wt_f);
            let mut menu_actions = Vec::new();
            draw_flow_card(
                ui,
                canvas_rect,
                &mut self.canvas,
                "MutF",
                &format!("{} · 突变正向 (与 8R 配对)", item.name_f),
                &badge,
                FlowAccent::Red,
                280.0,
                232.0,
                dark,
                |ui| {
                    let muted = theme::muted_color(dark);
                    draw_mut_candidate_combo(
                        ui,
                        ("mut_f_cand_combo", &r.gene, item.idx),
                        &item,
                        active_cand_idx,
                        item_idx,
                        dark,
                        actions,
                    );
                    ui.add_space(3.0);
                    egui::Frame::new()
                        .fill(if dark {
                            Color32::from_rgb(20, 24, 32)
                        } else {
                            Color32::from_rgb(246, 249, 253)
                        })
                        .stroke(Stroke::new(1.0_f32, theme::border_color(dark)))
                        .corner_radius(CornerRadius::same(6))
                        .inner_margin(Margin::symmetric(6, 4))
                        .show(ui, |ui| {
                            egui::ScrollArea::horizontal()
                                .id_salt(("mut_f_seq_box", item.idx))
                                .auto_shrink([false, true])
                                .show(ui, |ui| {
                                    ui.add(
                                        egui::Label::new(marked_seq_job(&p.seq_f, p.mut_idx_f, dark))
                                            .selectable(true)
                                            .wrap_mode(egui::TextWrapMode::Extend),
                                    );
                                });
                        });
                    ui.add_space(3.0);
                    ui.label(
                        RichText::new(format!(
                            "WT Tm {:.1}°C · 全长 {:.1}°C · GC {:.1}%",
                            p.tm_wt_f, p.tm_full, p.gc
                        ))
                        .size(10.8)
                        .color(muted),
                    );
                    ui.label(
                        RichText::new(format!(
                            "翼长 {}/{} nt · HP {:.2} · HD {:.2}",
                            p.left_len, p.right_len, p.hp, p.hd
                        ))
                        .size(10.6)
                        .color(muted),
                    );
                    ui.add_space(4.0);
                    ui.separator();
                    ui.add_space(2.0);
                    draw_primer_card_menu(
                        ui,
                        &format!("{}_{}", r.gene, item.name_f),
                        &p.seq_f,
                        None,
                        PrimerStrand::Sense,
                        r.r8.as_ref().map(|x| x.seq.clone()).or_else(|| Some(p.seq_r.clone())),
                        &format!("{} {} ({})", r.gene, item.mut_tag, item.aa.label),
                        dark,
                        &mut menu_actions,
                    );
                },
            );
            for ma in menu_actions {
                actions.push(MutAction::PrimerMenu(ma));
            }
        }

        // 4. Card 8R (Outer Reverse)
        {
            let r8 = r.r8.clone();
            let badge = r8
                .as_ref()
                .map(|x| format!("{} nt · {:.1}°C", x.seq.len(), x.tm))
                .unwrap_or_else(|| "未自动获取".to_string());
            let mut menu_actions = Vec::new();
            draw_flow_card(
                ui,
                canvas_rect,
                &mut self.canvas,
                "8R",
                "8R · 下游外侧反向",
                &badge,
                FlowAccent::Blue,
                260.0,
                224.0,
                dark,
                |ui| {
                    let muted = theme::muted_color(dark);
                    let cur_lbl = r8
                        .as_ref()
                        .map(|x| format!("{} ({:.1}°C)", x.name, x.tm))
                        .unwrap_or_else(|| "从引物库选择 8R…".to_string());
                    ui.horizontal(|ui| {
                        ui.label(RichText::new("选引物:").size(11.0).color(muted));
                        egui::ComboBox::from_id_salt(("mut_8r_combo", &r.gene, item.idx))
                            .selected_text(RichText::new(cur_lbl).size(11.2))
                            .width(190.0)
                            .show_ui(ui, |ui| {
                                if db_primers.is_empty() {
                                    ui.label(RichText::new("引物库暂无引物").size(11.0).color(muted));
                                } else {
                                    ui.label(
                                        RichText::new("从引物库替换 8R")
                                            .size(10.8)
                                            .color(muted)
                                            .strong(),
                                    );
                                    for dbp in db_primers {
                                        let lbl = format!(
                                            "📚 {} ({}nt · {:.1}°C)",
                                            dbp.name,
                                            dbp.sequence.len(),
                                            dbp.tm_est
                                        );
                                        let is_cur = r8
                                            .as_ref()
                                            .map_or(false, |x| x.seq.eq_ignore_ascii_case(&dbp.sequence));
                                        if ui.selectable_label(is_cur, lbl).clicked() && !is_cur {
                                            actions.push(MutAction::SelectDbOuter {
                                                is_7f: false,
                                                name: dbp.name.clone(),
                                                seq: dbp.sequence.clone(),
                                                tm: dbp.tm_est,
                                            });
                                        }
                                    }
                                }
                            });
                    });
                    ui.add_space(4.0);
                    if let Some(ref r8r) = r8 {
                        egui::Frame::new()
                            .fill(if dark {
                                Color32::from_rgb(20, 24, 32)
                            } else {
                                Color32::from_rgb(246, 249, 253)
                            })
                            .stroke(Stroke::new(1.0_f32, theme::border_color(dark)))
                            .corner_radius(CornerRadius::same(6))
                            .inner_margin(Margin::symmetric(6, 4))
                            .show(ui, |ui| {
                                egui::ScrollArea::horizontal()
                                    .id_salt(("mut_8r_seq", item.idx))
                                    .auto_shrink([false, true])
                                    .show(ui, |ui| {
                                        ui.add(
                                            egui::Label::new(
                                                RichText::new(&r8r.seq).monospace().size(11.3),
                                            )
                                            .selectable(true)
                                            .wrap_mode(egui::TextWrapMode::Extend),
                                        );
                                    });
                            });
                        ui.add_space(3.0);
                        ui.label(
                            RichText::new(format!(
                                "Tm {:.1}°C · 坐标 {}–{}",
                                r8r.tm, r8r.g_start, r8r.g_end
                            ))
                            .size(10.8)
                            .color(muted),
                        );
                        if let Some(ta) = item.ta_right {
                            ui.label(
                                RichText::new(format!("与 {} 建议 Ta ≈ {:.1}°C", item.name_f, ta))
                                    .size(10.8)
                                    .color(muted),
                            );
                        }
                        ui.add_space(4.0);
                        ui.separator();
                        ui.add_space(2.0);
                        draw_primer_card_menu(
                            ui,
                            &format!("{}_{}", r.gene, r8r.name),
                            &r8r.seq,
                            None,
                            PrimerStrand::AntiSense,
                            Some(item.pair.seq_f.clone()),
                            &format!("Mut {} outer 8R", r.gene),
                            dark,
                            &mut menu_actions,
                        );
                    } else {
                        ui.label(
                            RichText::new("未自动获取 8R，可通过上方下拉从引物库指定。")
                                .size(11.2)
                                .color(muted),
                        );
                    }
                },
            );
            for ma in menu_actions {
                actions.push(MutAction::PrimerMenu(ma));
            }
        }

        // 5. Card Site Summary (DNA & Protein Digest)
        draw_flow_card(
            ui,
            canvas_rect,
            &mut self.canvas,
            "site",
            &format!("🧬 突变位点 DNA / 蛋白对照 · {}", item.mut_tag),
            &item.aa.kind,
            FlowAccent::Purple,
            450.0,
            192.0,
            dark,
            |ui| {
                let muted = theme::muted_color(dark);
                ui.label(
                    RichText::new(format!(
                        "DNA 密码子：{} (WT)  →  {} (Mut)  [CDS 第 {} nt · 基因组 {}:{}]",
                        item.aa.wt_codon, item.aa.mut_codon, item.pos, r.chrom, item.g_pos
                    ))
                    .size(11.6)
                    .monospace()
                    .strong(),
                );
                ui.label(
                    RichText::new(format!(
                        "蛋白变化：{} (第 {} 位密码子) · 距剪接边界 {} bp",
                        item.aa.label, item.aa.codon_pos, item.splice_dist
                    ))
                    .size(11.6),
                );
                if let Some(comp) = &item.seq_comparison {
                    ui.label(
                        RichText::new(format!(
                            "理化性质：{} → {}",
                            comp.wt_prop, comp.mut_prop
                        ))
                        .size(11.2)
                        .color(muted),
                    );
                }
                if !item.notes.is_empty() {
                    ui.label(
                        RichText::new(format!("提示：{}", item.notes.join("；")))
                            .size(10.8)
                            .color(muted),
                    );
                }
                ui.add_space(5.0);
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing = Vec2::new(4.0, 3.0);
                    if ui.small_button("🧬 发送 WT CDS 到序列管理").clicked() {
                        actions.push(MutAction::SendCdsToManager {
                            name: format!("{}_{}_WT_CDS", r.gene, r.tx),
                            chrom: r.chrom.clone(),
                            segs: r.segs.clone(),
                            strand: r.strand.clone(),
                            desc: format!("{} ({}) WT CDS", r.gene, r.tx),
                        });
                    }
                    if !r.mut_cds_all.is_empty() && ui.small_button("🧬 发送突变 CDS 到序列管理").clicked() {
                        actions.push(MutAction::SendMutCdsToManager {
                            name: format!("{}_{}_MUT_CDS", r.gene, r.tx),
                            seq: r.mut_cds_all.clone(),
                            desc: format!("{} ({}) Mutated CDS ({})", r.gene, r.tx, item.mut_tag),
                        });
                    }
                    if ui.small_button("🧬 基因组全长→序列管理").clicked() {
                        actions.push(MutAction::SendGenomicToManager {
                            name: format!("{}_genomic", r.gene),
                            chrom: r.chrom.clone(),
                            start: r.start,
                            end: r.end,
                            strand: r.strand.clone(),
                            desc: format!("{} genomic {}:{}-{} ({})", r.gene, r.chrom, r.start, r.end, r.strand),
                        });
                    }
                });
            },
        );

        // 6. Card OE-PCR Assembly Result
        draw_flow_card(
            ui,
            canvas_rect,
            &mut self.canvas,
            "oepcr",
            "🧪 重叠延伸 PCR (OE-PCR) 产物与操作",
            &item
                .full_len
                .map(|l| format!("全长 {} bp", l))
                .unwrap_or_else(|| "等长重叠".to_string()),
            FlowAccent::Teal,
            560.0,
            192.0,
            dark,
            |ui| {
                let muted = theme::muted_color(dark);
                ui.horizontal_wrapped(|ui| {
                    if let Some(ll) = item.left_len {
                        theme::chip(
                            ui,
                            &format!(
                                "左片段 7F–{}: {} bp (Ta {:.1}°C)",
                                item.name_r,
                                ll,
                                item.ta_left.unwrap_or(58.0)
                            ),
                            OK_BG,
                            OK_FG,
                        );
                    }
                    if let Some(rl) = item.right_len {
                        theme::chip(
                            ui,
                            &format!(
                                "右片段 {}–8R: {} bp (Ta {:.1}°C)",
                                item.name_f,
                                rl,
                                item.ta_right.unwrap_or(58.0)
                            ),
                            MK_BG,
                            MK_FG,
                        );
                    }
                    theme::chip(
                        ui,
                        &format!("重叠区: {} nt · Tm {:.1}°C", item.pair.len, item.pair.tm_full),
                        IGN_BG,
                        IGN_FG,
                    );
                });
                if let (Some(dl), Some(dr)) = (item.dtm_left, item.dtm_right) {
                    ui.label(
                        RichText::new(format!(
                            "退火温差：左臂 ΔTm {:+.1}°C · 右臂 ΔTm {:+.1}°C · 融合产物 7F–8R = {} bp",
                            dl,
                            dr,
                            item.full_len.unwrap_or(0)
                        ))
                        .size(11.3)
                        .color(muted),
                    );
                }
                ui.add_space(6.0);
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing = Vec2::new(4.5, 3.5);
                    if ui.small_button("📥 全部引物导入引物库").clicked() {
                        let mut primers = Vec::new();
                        if let Some(ref f7r) = r.f7 {
                            primers.push((format!("{}_{}", r.gene, f7r.name), f7r.seq.clone()));
                        }
                        for it in &r.items {
                            primers.push((format!("{}_{}", r.gene, it.name_f), it.pair.seq_f.clone()));
                            primers.push((format!("{}_{}", r.gene, it.name_r), it.pair.seq_r.clone()));
                        }
                        if let Some(ref r8r) = r.r8 {
                            primers.push((format!("{}_{}", r.gene, r8r.name), r8r.seq.clone()));
                        }
                        actions.push(MutAction::SendToDatabase {
                            gene: r.gene.clone(),
                            primers,
                        });
                    }
                    if let Some(tex) = &tex_opt {
                        if ui.small_button("🔍 放大模式图").clicked() {
                            actions.push(MutAction::ZoomSvg {
                                title: format!("{} 点突变模式图", r.gene),
                                texture: tex.clone(),
                            });
                        }
                    }
                    if ui.small_button("📋 复制报告").clicked() {
                        actions.push(MutAction::CopyText(
                            r.text.clone(),
                            format!("已复制 {} 点突变报告", r.gene),
                        ));
                    }
                    if !r.svg.is_empty() {
                        if ui.small_button("💾 存 SVG").clicked() {
                            actions.push(MutAction::SaveSvg {
                                filename: format!("{}_点突变_模式图.svg", r.gene),
                                svg: r.svg.clone(),
                            });
                        }
                        if ui.small_button("🖼 存 PNG").clicked() {
                            actions.push(MutAction::SavePng {
                                filename: format!("{}_点突变_模式图.png", r.gene),
                                svg: r.svg.clone(),
                            });
                        }
                    }
                });
            },
        );

        // Collapsible classic table & schematic below
        ui.add_space(8.0);
        egui::CollapsingHeader::new(
            RichText::new(format!("📊 展开 {} 点突变模式图、引物总表与文本报告", r.gene))
                .size(12.5)
                .strong(),
        )
        .id_salt(("mut_detail_collapse", &r.gene))
        .default_open(false)
        .show(ui, |ui| {
            if let Some(card) = &mut self.card {
                render_classic_mut_card(ctx, ui, card, dark, actions);
            }
        });
    }
}

fn draw_mut_candidate_combo(
    ui: &mut egui::Ui,
    id_salt: impl std::hash::Hash,
    item: &MutItem,
    active_cand_idx: Option<usize>,
    item_idx: usize,
    dark: bool,
    actions: &mut Vec<MutAction>,
) {
    let muted = theme::muted_color(dark);
    let sel_lbl = match active_cand_idx {
        Some(0) => format!("#1 ★最优 · {}nt ({}+1+{})", item.pair.len, item.pair.left_len, item.pair.right_len),
        Some(ci) => format!("#{} 候选 · {}nt ({}+1+{})", ci + 1, item.pair.len, item.pair.left_len, item.pair.right_len),
        None => format!("当前 · {}nt", item.pair.len),
    };
    ui.horizontal(|ui| {
        ui.label(RichText::new("选方案:").size(11.0).color(muted));
        egui::ComboBox::from_id_salt(id_salt)
            .selected_text(RichText::new(sel_lbl).size(11.0))
            .width(205.0)
            .show_ui(ui, |ui| {
                ui.label(
                    RichText::new(format!(
                        "等长重叠候选对 ({} 组，F/R 联动切换)",
                        item.candidates.len()
                    ))
                    .size(10.8)
                    .color(muted)
                    .strong(),
                );
                for (ci, cand) in item.candidates.iter().enumerate() {
                    let rank = if ci == 0 {
                        "#1 ★最优".to_string()
                    } else {
                        format!("#{} 候选", ci + 1)
                    };
                    let lbl = format!(
                        "{} | {}nt ({}+1+{}) WT {:.1}/{:.1}°C 全长 {:.1}°C",
                        rank,
                        cand.len,
                        cand.left_len,
                        cand.right_len,
                        cand.tm_wt_f,
                        cand.tm_wt_r,
                        cand.tm_full
                    );
                    let is_cur = active_cand_idx == Some(ci);
                    if ui.selectable_label(is_cur, lbl).clicked() && !is_cur {
                        actions.push(MutAction::SelectCandidatePair {
                            item_idx,
                            cand_idx: ci,
                        });
                    }
                }
            });
    });
}

fn build_mut_flow_edges(item: &MutItem) -> Vec<FlowEdge> {
    let mut edges = vec![
        FlowEdge {
            from: "7F".to_string(),
            to: "MutR".to_string(),
            label: item
                .left_len
                .map(|l| format!("左片段: {} bp", l))
                .unwrap_or_else(|| "左臂 PCR".to_string()),
            sublabel: item
                .ta_left
                .map(|t| format!("Ta {:.1}°C", t))
                .unwrap_or_default(),
            color: Color32::from_rgb(35, 155, 95),
            bidirectional: false,
            dashed: false,
        },
        FlowEdge {
            from: "MutR".to_string(),
            to: "MutF".to_string(),
            label: format!("重叠 {} nt", item.pair.len),
            sublabel: format!("Tm {:.1}°C", item.pair.tm_full),
            color: Color32::from_rgb(205, 62, 58),
            bidirectional: true,
            dashed: false,
        },
        FlowEdge {
            from: "MutF".to_string(),
            to: "8R".to_string(),
            label: item
                .right_len
                .map(|l| format!("右片段: {} bp", l))
                .unwrap_or_else(|| "右臂 PCR".to_string()),
            sublabel: item
                .ta_right
                .map(|t| format!("Ta {:.1}°C", t))
                .unwrap_or_default(),
            color: Color32::from_rgb(45, 120, 225),
            bidirectional: false,
            dashed: false,
        },
        FlowEdge {
            from: "site".to_string(),
            to: "MutF".to_string(),
            label: format!("引入 {}", item.mut_tag),
            sublabel: String::new(),
            color: Color32::from_rgb(138, 84, 210),
            bidirectional: false,
            dashed: true,
        },
        FlowEdge {
            from: "MutR".to_string(),
            to: "oepcr".to_string(),
            label: "左臂融合".to_string(),
            sublabel: String::new(),
            color: Color32::from_rgb(26, 146, 158),
            bidirectional: false,
            dashed: true,
        },
        FlowEdge {
            from: "MutF".to_string(),
            to: "oepcr".to_string(),
            label: "右臂融合".to_string(),
            sublabel: String::new(),
            color: Color32::from_rgb(26, 146, 158),
            bidirectional: false,
            dashed: true,
        },
    ];
    if let Some(full) = item.full_len {
        edges.push(FlowEdge {
            from: "site".to_string(),
            to: "oepcr".to_string(),
            label: format!("全长回补 {} bp", full),
            sublabel: String::new(),
            color: Color32::from_rgb(215, 140, 25),
            bidirectional: false,
            dashed: false,
        });
    }
    edges
}

fn render_classic_mut_card(
    ctx: &egui::Context,
    ui: &mut egui::Ui,
    card: &mut MutCardState,
    dark: bool,
    actions: &mut Vec<MutAction>,
) {
    let muted = theme::muted_color(dark);
    theme::card_frame(dark).show(ui, |ui| {
        let gene_name = card.result.gene.clone();
        ui.horizontal_wrapped(|ui| {
            let r = &card.result;
            ui.label(
                RichText::new(format!("{} · 回补点突变", r.gene))
                    .size(16.0)
                    .strong()
                    .color(if dark { Color32::WHITE } else { NAVY }),
            );
            theme::chip(ui, "等长重叠", OK_BG, OK_FG);
            theme::chip(ui, &r.tx, MK_BG, MK_FG);
            theme::chip(ui, &format!("{} 个位点", r.items.len()), IGN_BG, IGN_FG);

            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if !r.svg.is_empty() {
                    if theme::mini_btn(ui, "存 PNG", dark).clicked() {
                        actions.push(MutAction::SavePng {
                            filename: format!("{}_点突变_模式图.png", r.gene),
                            svg: r.svg.clone(),
                        });
                    }
                    if theme::mini_btn(ui, "存 SVG", dark).clicked() {
                        actions.push(MutAction::SaveSvg {
                            filename: format!("{}_点突变_模式图.svg", r.gene),
                            svg: r.svg.clone(),
                        });
                    }
                }
                if theme::mini_btn(ui, "复制报告", dark).clicked() {
                    actions.push(MutAction::CopyText(
                        r.text.clone(),
                        format!("已复制 {} 点突变报告", r.gene),
                    ));
                }
                if theme::mini_btn(ui, "导入引物库", dark).clicked() {
                    let mut primers = Vec::new();
                    for item in &r.items {
                        primers.push((
                            format!("{}_{}", r.gene, item.name_f),
                            item.pair.seq_f.clone(),
                        ));
                        primers.push((
                            format!("{}_{}", r.gene, item.name_r),
                            item.pair.seq_r.clone(),
                        ));
                    }
                    actions.push(MutAction::SendToDatabase {
                        gene: r.gene.clone(),
                        primers,
                    });
                }
                if theme::mini_btn(ui, "发送 CDS 到序列管理", dark).clicked() {
                    actions.push(MutAction::SendCdsToManager {
                        name: format!("{}_{}_CDS", r.gene, r.tx),
                        chrom: r.chrom.clone(),
                        segs: r.segs.clone(),
                        strand: r.strand.clone(),
                        desc: format!(
                            "{} ({}) spliced CDS {}:{}-{} ({})",
                            r.gene, r.tx, r.chrom, r.start, r.end, r.strand
                        ),
                    });
                }
                if theme::mini_btn(ui, "发送基因到序列管理", dark).clicked() {
                    actions.push(MutAction::SendGenomicToManager {
                        name: format!("{}_genomic", r.gene),
                        chrom: r.chrom.clone(),
                        start: r.start,
                        end: r.end,
                        strand: r.strand.clone(),
                        desc: format!(
                            "{} genomic {}:{}-{} ({})",
                            r.gene, r.chrom, r.start, r.end, r.strand
                        ),
                    });
                }
            });
        });

        ui.add_space(6.0);
        ui.separator();

        if let Some(tex) = card.ensure_texture(ctx) {
            let size = tex.size_vec2();
            let display_w = ui.available_width().clamp(200.0, 1120.0);
            let display_h = if size.x > 0.0 {
                display_w * (size.y / size.x)
            } else {
                220.0
            };
            ui.add_space(6.0);
            let resp = ui
                .add(
                    egui::Image::new((tex.id(), egui::vec2(display_w, display_h)))
                        .corner_radius(CornerRadius::same(6))
                        .sense(egui::Sense::click()),
                )
                .on_hover_text("点击放大查看模式图");
            if resp.clicked() {
                actions.push(MutAction::ZoomSvg {
                    title: format!("{} 点突变模式图", gene_name),
                    texture: tex.clone(),
                });
            }
            ui.add_space(8.0);
        }

        // Styled table
        let r = &card.result;
        egui::ScrollArea::horizontal()
            .id_salt("mut_tbl_scroll")
            .auto_shrink([false, true])
            .show(ui, |ui| {
                egui::Grid::new("mut_tbl_grid")
                    .striped(true)
                    .spacing([14.0, 8.0])
                    .min_col_width(56.0)
                    .show(ui, |ui| {
                        let headers = [
                            "引物",
                            "突变 / 蛋白变化",
                            "序列（红字为突变位点）",
                            "长度 / 重叠",
                            "结合WT Tm / 全长Tm",
                            "预计片段 / 建议Ta",
                        ];
                        for h in headers {
                            ui.label(
                                RichText::new(h)
                                    .size(12.3)
                                    .strong()
                                    .color(if dark {
                                        theme::TEXT_DARK
                                    } else {
                                        Color32::from_rgb(0x33, 0x40, 0x4D)
                                    }),
                            );
                        }
                        ui.end_row();

                        for it in &r.items {
                            let p = &it.pair;
                            ui.label(RichText::new(&it.name_f).strong().size(12.5));
                            ui.vertical(|ui| {
                                ui.label(RichText::new(&it.mut_tag).size(12.2));
                                ui.label(RichText::new(&it.aa.label).size(11.3).color(muted));
                            });
                            ui.add(
                                egui::Label::new(marked_seq_job(&p.seq_f, p.mut_idx_f, dark))
                                    .selectable(true),
                            );
                            ui.label(RichText::new(format!("{} / {} nt", p.len, p.len)).size(12.2));
                            ui.vertical(|ui| {
                                ui.label(RichText::new(format!("{:.1}℃", p.tm_wt_f)).strong().size(12.2));
                                ui.label(
                                    RichText::new(format!("全长 {:.1}℃", p.tm_full))
                                        .size(11.3)
                                        .color(muted),
                                );
                            });
                            if let Some(rl) = it.right_len {
                                ui.vertical(|ui| {
                                    ui.label(
                                        RichText::new(format!("{}–8R {} bp", it.name_f, rl))
                                            .size(12.2),
                                    );
                                    if let Some(ta) = it.ta_right {
                                        ui.label(
                                            RichText::new(format!("Ta ≈ {:.1}℃", ta))
                                                .size(11.3)
                                                .color(muted),
                                        );
                                    }
                                });
                            } else {
                                ui.label("—");
                            }
                            ui.end_row();

                            ui.label(RichText::new(&it.name_r).strong().size(12.5));
                            ui.label(RichText::new("反向互补").size(11.6).color(muted));
                            ui.add(
                                egui::Label::new(marked_seq_job(&p.seq_r, p.mut_idx_r, dark))
                                    .selectable(true),
                            );
                            ui.label(RichText::new(format!("{} / {} nt", p.len, p.len)).size(12.2));
                            ui.vertical(|ui| {
                                ui.label(RichText::new(format!("{:.1}℃", p.tm_wt_r)).strong().size(12.2));
                                ui.label(
                                    RichText::new(format!(
                                        "全长 {:.1}℃ · GC {:.1}%",
                                        p.tm_full, p.gc
                                    ))
                                    .size(11.3)
                                    .color(muted),
                                );
                            });
                            if let Some(ll) = it.left_len {
                                ui.vertical(|ui| {
                                    ui.label(
                                        RichText::new(format!("7F–{} {} bp", it.name_r, ll))
                                            .size(12.2),
                                    );
                                    if let Some(ta) = it.ta_left {
                                        ui.label(
                                            RichText::new(format!("Ta ≈ {:.1}℃", ta))
                                                .size(11.3)
                                                .color(muted),
                                        );
                                    }
                                });
                            } else {
                                ui.label("—");
                            }
                            ui.end_row();
                        }
                    });
            });

        ui.add_space(10.0);
        theme::code_frame(dark, false).show(ui, |ui| {
            egui::ScrollArea::horizontal()
                .id_salt("mut_txt_scroll")
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    ui.add(
                        egui::Label::new(
                            RichText::new(&r.text)
                                .monospace()
                                .size(12.2)
                                .color(if dark {
                                    theme::TEXT_DARK
                                } else {
                                    Color32::from_rgb(0x26, 0x33, 0x3F)
                                }),
                        )
                        .selectable(true)
                        .wrap_mode(egui::TextWrapMode::Extend),
                    );
                });
        });
    });
}
