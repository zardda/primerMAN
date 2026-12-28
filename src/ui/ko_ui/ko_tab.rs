use crate::ko::config::MarkerInfo;
use crate::ko::engine::{DesignOutcome, DesignResult, Primer, PRIMER_ORDER};
use crate::ko::genome::LncInfo;
use crate::ko::report::verdict;
use crate::ko::schematic::build_outcome_svg;
use crate::model::primer::PrimerStrand;
use crate::ui::ko_ui::card_flow::{
    draw_canvas_toolbar, draw_dot_grid, draw_flow_card, draw_flow_edge, draw_primer_card_menu,
    CardCanvasState, DbPrimerOption, FlowAccent, FlowEdge, PrimerMenuAction,
};
use crate::ui::ko_ui::theme::{
    self, BAD_BG, BAD_FG, CODE_ERR_TEXT_DARK, CODE_ERR_TEXT_LIGHT, IGN_BG, IGN_FG, MK_BG, MK_FG,
    NAVY, OK_BG, OK_FG, POLY_BG, POLY_FG, WARN_BG, WARN_FG,
};
use egui::{
    text::{LayoutJob, TextFormat},
    Color32, CornerRadius, FontId, Margin, Pos2, RichText, Sense, Stroke, TextureHandle,
    TextureOptions, Vec2,
};
use std::collections::HashSet;

pub struct KoCardState {
    pub gene: String,
    pub failed: bool,
    pub miss: bool,
    pub marker: String,
    pub tag: Option<String>,
    pub poly: bool,
    pub has_lnc: bool,
    pub lnc_info: Option<LncInfo>,
    pub ignored_tx: Vec<String>,
    pub seqs: Vec<String>,
    pub svg: String,
    pub svg_rgba: Option<(u32, u32, Vec<u8>)>,
    pub texture: Option<TextureHandle>,
    pub outcome: DesignOutcome,
}

impl KoCardState {
    pub fn from_outcome(o: DesignOutcome) -> Self {
        let svg = build_outcome_svg(&o);
        match &o {
            DesignOutcome::Failed(f) => {
                let has_lnc = f
                    .lnc_info
                    .as_ref()
                    .map_or(false, |l| l.has_self || l.has_adj);
                Self {
                    gene: f.gene.clone(),
                    failed: true,
                    miss: f.miss,
                    marker: f.marker.clone(),
                    tag: None,
                    poly: f.poly_info.as_ref().map_or(false, |p| p.has_poly),
                    has_lnc,
                    lnc_info: if has_lnc { f.lnc_info.clone() } else { None },
                    ignored_tx: f.ignored_tx.clone(),
                    seqs: Vec::new(),
                    svg,
                    svg_rgba: None,
                    texture: None,
                    outcome: o,
                }
            }
            DesignOutcome::Ok(r) => {
                let has_lnc = r
                    .lnc_info
                    .as_ref()
                    .map_or(false, |l| l.has_self || l.has_adj);
                let seqs = PRIMER_ORDER
                    .iter()
                    .map(|k| r.primers[*k].seq.clone())
                    .collect();
                Self {
                    gene: r.gene.clone(),
                    failed: false,
                    miss: false,
                    marker: r.marker.clone(),
                    tag: Some(verdict(r).0.to_string()),
                    poly: r.poly_info.has_poly,
                    has_lnc,
                    lnc_info: if has_lnc { r.lnc_info.clone() } else { None },
                    ignored_tx: r.ignored_tx.clone(),
                    seqs,
                    svg,
                    svg_rgba: None,
                    texture: None,
                    outcome: o,
                }
            }
        }
    }

    pub fn refresh_from_outcome(&mut self) {
        self.svg = build_outcome_svg(&self.outcome);
        self.svg_rgba = crate::ko::svg_render::render_svg_to_rgba(&self.svg, 2.0).ok();
        self.texture = None;
        if let DesignOutcome::Ok(r) = &self.outcome {
            self.seqs = PRIMER_ORDER
                .iter()
                .filter_map(|k| r.primers.get(*k).map(|p| p.seq.clone()))
                .collect();
            self.tag = Some(verdict(r).0.to_string());
        }
    }

    pub fn ensure_texture(&mut self, ctx: &egui::Context) -> Option<&TextureHandle> {
        if self.texture.is_none() {
            if let Some((w, h, rgba)) = self.svg_rgba.take() {
                let img = egui::ColorImage::from_rgba_premultiplied([w as usize, h as usize], &rgba);
                self.texture = Some(ctx.load_texture(
                    format!("ko_svg_{}", self.gene),
                    img,
                    TextureOptions::LINEAR,
                ));
            }
        }
        self.texture.as_ref()
    }
}

#[derive(Default)]
pub struct LncModalState {
    pub open: bool,
    pub hits: Vec<LncInfo>,
    pub url: String,
    pub pending_gids: String,
    pub checked: HashSet<String>,
    pub all_known: HashSet<String>,
    pub manual_input: String,
}

impl LncModalState {
    pub fn show_hits(&mut self, hits: Vec<LncInfo>, url: String, gids: String, prefill: &str) {
        self.hits = hits;
        self.url = url;
        self.pending_gids = gids;
        self.checked.clear();
        self.all_known.clear();

        let cur_set: HashSet<String> = prefill
            .split(|c: char| c.is_whitespace() || matches!(c, ',' | ';' | '，' | '；'))
            .filter(|s| !s.is_empty())
            .map(|s| s.to_ascii_uppercase())
            .collect();

        for h in &self.hits {
            for x in &h.self_lnc {
                self.all_known.insert(x.tx.to_ascii_uppercase());
                if x.ignored || cur_set.contains(&x.tx.to_ascii_uppercase()) {
                    self.checked.insert(x.tx.clone());
                }
            }
            for x in &h.adj_lnc {
                self.all_known.insert(x.tx.to_ascii_uppercase());
                if x.ignored || cur_set.contains(&x.tx.to_ascii_uppercase()) {
                    self.checked.insert(x.tx.clone());
                }
            }
        }

        if prefill.trim().is_empty() {
            self.sync_input_from_checks();
        } else {
            self.manual_input = prefill.to_string();
        }
        self.open = true;
    }

    pub fn sync_input_from_checks(&mut self) {
        let manual_extra: Vec<String> = self
            .manual_input
            .split(|c: char| c.is_whitespace() || matches!(c, ',' | ';' | '，' | '；'))
            .filter(|s| !s.is_empty() && !self.all_known.contains(&s.to_ascii_uppercase()))
            .map(|s| s.to_string())
            .collect();

        let mut merged: Vec<String> = Vec::new();
        let mut seen: HashSet<String> = HashSet::new();
        for tx in &self.checked {
            let up = tx.to_ascii_uppercase();
            if seen.insert(up) {
                merged.push(tx.clone());
            }
        }
        for m in manual_extra {
            let up = m.to_ascii_uppercase();
            if seen.insert(up) {
                merged.push(m);
            }
        }
        self.manual_input = merged.join(" ");
    }
}

pub enum KoAction {
    RunDesign {
        gids: String,
        prompt_lnc: bool,
        ignore_tx: String,
    },
    ExportXlsx,
    ExportCsv,
    CopyAllSeqs,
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
    OpenLncModal {
        info: LncInfo,
    },
    SendToDatabase {
        gene: String,
        primers: Vec<(String, String)>,
    },
    SendSeqToManager {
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
    SelectCandidate {
        gene_idx: usize,
        slot: String,
        cand_idx: usize,
    },
    SelectDbPrimer {
        gene_idx: usize,
        slot: String,
        db_name: String,
        db_seq: String,
    },
    PrimerMenu(PrimerMenuAction),
    ExportGraphToWhiteboard {
        gene_idx: usize,
    },
}

pub struct KoTabState {
    pub gids_input: String,
    pub selected_marker: String,
    pub last_ignore: String,
    pub status: String,
    pub busy: bool,
    pub cards: Vec<KoCardState>,
    pub active_gene_idx: usize,
    pub canvas: CardCanvasState,
    pub lnc_modal: LncModalState,
}

impl Default for KoTabState {
    fn default() -> Self {
        Self {
            gids_input: String::new(),
            selected_marker: String::new(),
            last_ignore: String::new(),
            status: String::new(),
            busy: false,
            cards: Vec::new(),
            active_gene_idx: 0,
            canvas: CardCanvasState::default(),
            lnc_modal: LncModalState::default(),
        }
    }
}

fn ko_default_layout(canvas: &mut CardCanvasState, key: &str) {
    canvas.layout_key = key.to_string();
    canvas.positions.clear();
    canvas.positions.insert("target".to_string(), Pos2::new(340.0, 14.0));
    canvas.positions.insert("1F".to_string(), Pos2::new(14.0, 198.0));
    canvas.positions.insert("2R".to_string(), Pos2::new(294.0, 198.0));
    canvas.positions.insert("3F".to_string(), Pos2::new(574.0, 198.0));
    canvas.positions.insert("4R".to_string(), Pos2::new(854.0, 198.0));
    canvas.positions.insert("5F".to_string(), Pos2::new(14.0, 466.0));
    canvas.positions.insert("6R".to_string(), Pos2::new(294.0, 466.0));
    canvas.positions.insert("7F".to_string(), Pos2::new(574.0, 466.0));
    canvas.positions.insert("8R".to_string(), Pos2::new(854.0, 466.0));
    canvas.positions.insert("primer_table".to_string(), Pos2::new(14.0, 720.0));
    canvas.positions.insert("fragment_sizes".to_string(), Pos2::new(674.0, 720.0));
}

fn slot_role_meta(slot: &str) -> (&'static str, FlowAccent, PrimerStrand, &'static str) {
    match slot {
        "1F" => ("上游臂正向", FlowAccent::Green, PrimerStrand::Sense, "2R"),
        "2R" => ("上游臂反向 + 接头", FlowAccent::Purple, PrimerStrand::AntiSense, "1F"),
        "3F" => ("下游臂正向 + 接头", FlowAccent::Purple, PrimerStrand::Sense, "4R"),
        "4R" => ("下游臂反向", FlowAccent::Blue, PrimerStrand::AntiSense, "3F"),
        "5F" => ("基因内检正向", FlowAccent::Amber, PrimerStrand::Sense, "6R"),
        "6R" => ("基因内检反向", FlowAccent::Amber, PrimerStrand::AntiSense, "5F"),
        "7F" => ("外侧验证/回补正向", FlowAccent::Teal, PrimerStrand::Sense, "8R"),
        "8R" => ("外侧验证/回补反向", FlowAccent::Teal, PrimerStrand::AntiSense, "7F"),
        _ => ("引物", FlowAccent::Blue, PrimerStrand::Sense, ""),
    }
}

fn format_primer_seq_job(p: &Primer, dark: bool) -> LayoutJob {
    let mut job = LayoutJob::default();
    let tail_fmt = TextFormat {
        font_id: FontId::monospace(11.3),
        color: if dark {
            Color32::from_rgb(198, 152, 255)
        } else {
            Color32::from_rgb(120, 52, 188)
        },
        background: if dark {
            Color32::from_rgb(50, 32, 74)
        } else {
            Color32::from_rgb(242, 234, 255)
        },
        ..Default::default()
    };
    let spec_fmt = TextFormat {
        font_id: FontId::monospace(11.3),
        color: if dark {
            theme::TEXT_DARK
        } else {
            Color32::from_rgb(28, 40, 54)
        },
        ..Default::default()
    };
    if let Some(tail) = &p.tail {
        if !tail.is_empty() {
            job.append(&tail.to_ascii_lowercase(), 0.0, tail_fmt);
        }
    }
    job.append(&p.seq.to_ascii_uppercase(), 0.0, spec_fmt);
    job
}

impl KoTabState {
    pub fn ok_count(&self) -> usize {
        self.cards.iter().filter(|c| !c.failed && !c.miss).count()
    }

    pub fn clear_results(&mut self) {
        self.cards.clear();
        self.active_gene_idx = 0;
        self.canvas.layout_key.clear();
    }

    pub fn render(
        &mut self,
        ctx: &egui::Context,
        ui: &mut egui::Ui,
        markers: &[MarkerInfo],
        sample_genes: &[String],
        db_primers: &[DbPrimerOption],
        dark: bool,
    ) -> Vec<KoAction> {
        let mut actions = Vec::new();
        let muted = theme::muted_color(dark);

        // Input card
        theme::card_frame(dark).show(ui, |ui| {
            ui.label(RichText::new("基因号（可一次输多个，用空格或逗号分隔）").size(13.5).strong());
            ui.add_space(2.0);
            let placeholder = if !sample_genes.is_empty() {
                format!("例如：{}", sample_genes.iter().take(2).cloned().collect::<Vec<_>>().join(" "))
            } else {
                "例如：FG2G33560 FG1G15140".to_string()
            };
            let input_resp = ui.add_sized(
                [ui.available_width(), 36.0],
                egui::TextEdit::singleline(&mut self.gids_input)
                    .hint_text(placeholder)
                    .font(egui::FontId::monospace(14.5))
                    .margin(Margin::symmetric(10, 8)),
            );
            if input_resp.lost_focus()
                && ui.input(|i| i.key_pressed(egui::Key::Enter))
                && !self.busy
                && !self.selected_marker.is_empty()
            {
                self.last_ignore.clear();
                actions.push(KoAction::RunDesign {
                    gids: self.gids_input.clone(),
                    prompt_lnc: true,
                    ignore_tx: String::new(),
                });
            }

            let hint = if !sample_genes.is_empty() {
                format!(
                    "示例基因：{}。支持基因 ID 或别名编号。首次生成需载入基因组，之后每个基因毫秒级完成。",
                    sample_genes.join(" / ")
                )
            } else {
                "支持基因 ID 或别名编号。首次生成需载入基因组，之后每个基因毫秒级完成。".to_string()
            };
            ui.label(RichText::new(hint).size(12.0).color(muted));

            ui.add_space(10.0);
            ui.label(
                RichText::new("筛选标记盒（先选一项，「生成引物」才会亮）")
                    .size(13.5)
                    .strong(),
            );
            ui.add_space(2.0);

            ui.horizontal_wrapped(|ui| {
                let avail = ui.available_width();
                let count = markers.len().max(1);
                let gap = 10.0;
                let card_w = ((avail - gap * (count as f32 - 1.0)) / count as f32)
                    .clamp(210.0, 360.0);
                for mk in markers {
                    let selected = self.selected_marker == mk.id;
                    let title = if mk.label.is_empty() {
                        mk.id.clone()
                    } else {
                        format!("{} · {}", mk.id, mk.label)
                    };
                    let sub = format!(
                        "2R 5′ +{} nt   ·   3F 5′ +{} nt",
                        mk.tail_2r_len, mk.tail_3f_len
                    );
                    let (bg, border, title_fg) = if selected {
                        (
                            if dark {
                                Color32::from_rgb(0x21, 0x35, 0x4E)
                            } else {
                                Color32::from_rgb(0xEE, 0xF3, 0xF9)
                            },
                            if dark {
                                Color32::from_rgb(0x5C, 0x8A, 0xBF)
                            } else {
                                NAVY
                            },
                            if dark { Color32::WHITE } else { NAVY },
                        )
                    } else {
                        (
                            if dark {
                                Color32::from_rgb(0x21, 0x2A, 0x36)
                            } else {
                                Color32::WHITE
                            },
                            theme::border_color(dark),
                            if dark {
                                theme::TEXT_DARK
                            } else {
                                Color32::from_rgb(0x33, 0x40, 0x4D)
                            },
                        )
                    };
                    let (rect, resp) =
                        ui.allocate_exact_size(egui::vec2(card_w, 56.0), egui::Sense::click());
                    let bg_draw = if resp.hovered() && !selected {
                        if dark {
                            Color32::from_rgb(0x27, 0x32, 0x40)
                        } else {
                            Color32::from_rgb(0xF7, 0xFA, 0xFC)
                        }
                    } else {
                        bg
                    };
                    let stroke_w = if selected { 1.8_f32 } else { 1.2_f32 };
                    let stroke_c = if resp.hovered() && !selected {
                        Color32::from_rgb(0x9D, 0xB0, 0xC6)
                    } else {
                        border
                    };
                    ui.painter().rect(
                        rect,
                        CornerRadius::same(9),
                        bg_draw,
                        Stroke::new(stroke_w, stroke_c),
                        egui::StrokeKind::Inside,
                    );
                    ui.painter().text(
                        egui::pos2(rect.left() + 14.0, rect.top() + 19.0),
                        egui::Align2::LEFT_CENTER,
                        title,
                        egui::FontId::proportional(14.0),
                        title_fg,
                    );
                    ui.painter().text(
                        egui::pos2(rect.left() + 14.0, rect.top() + 39.0),
                        egui::Align2::LEFT_CENTER,
                        sub,
                        egui::FontId::proportional(12.0),
                        muted,
                    );
                    if resp.clicked() {
                        self.selected_marker = mk.id.clone();
                        self.status = format!("已选择 {} 标记盒", mk.id);
                    }
                }
            });

            ui.add_space(10.0);
            let ok_n = self.ok_count();
            let can_go = !self.busy && !self.selected_marker.is_empty();
            ui.horizontal_wrapped(|ui| {
                if theme::primary_btn(ui, "生成引物", can_go).clicked() {
                    self.last_ignore.clear();
                    actions.push(KoAction::RunDesign {
                        gids: self.gids_input.clone(),
                        prompt_lnc: true,
                        ignore_tx: String::new(),
                    });
                }
                if theme::ghost_btn(ui, "导出 Excel", ok_n > 0 && !self.busy, dark).clicked() {
                    actions.push(KoAction::ExportXlsx);
                }
                if theme::ghost_btn(ui, "导出 CSV", ok_n > 0 && !self.busy, dark).clicked() {
                    actions.push(KoAction::ExportCsv);
                }
                if theme::ghost_btn(ui, "复制全部引物序列", ok_n > 0 && !self.busy, dark).clicked() {
                    actions.push(KoAction::CopyAllSeqs);
                }
                if theme::ghost_btn(ui, "清空", !self.busy, dark).clicked() {
                    actions.push(KoAction::Clear);
                }
            });

            if self.busy || !self.status.is_empty() {
                ui.add_space(6.0);
                ui.horizontal(|ui| {
                    if self.busy {
                        ui.add(egui::Spinner::new().size(15.0));
                    }
                    ui.label(
                        RichText::new(&self.status)
                            .size(13.0)
                            .color(if dark {
                                theme::TEXT_DARK
                            } else {
                                Color32::from_rgb(0x4B, 0x5B, 0x6E)
                            }),
                    );
                });
            }
        });

        // Result selector (unified connected card flow + primer position schematic)
        if !self.cards.is_empty() {
            if self.active_gene_idx >= self.cards.len() {
                self.active_gene_idx = 0;
            }
            ui.add_space(10.0);
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new("设计结果：").size(12.5).strong().color(muted));
                for (gi, c) in self.cards.iter().enumerate() {
                    let status_dot = if c.failed || c.miss { "✖" } else { "●" };
                    let lbl = format!("{} {}", status_dot, c.gene);
                    if ui.selectable_label(self.active_gene_idx == gi, lbl).clicked() {
                        self.active_gene_idx = gi;
                    }
                }
            });

            let gene_idx = self.active_gene_idx;
            let is_ok = matches!(self.cards[gene_idx].outcome, DesignOutcome::Ok(_));
            if is_ok {
                self.render_card_flow_for_gene(
                    ctx,
                    ui,
                    gene_idx,
                    db_primers,
                    dark,
                    &mut actions,
                );
            } else {
                render_schematic_only_card(ctx, ui, &mut self.cards[gene_idx], dark, &mut actions);
            }
        }

        // lncRNA confirmation modal
        self.render_lnc_modal(ctx, dark, &mut actions);

        actions
    }

    fn render_card_flow_for_gene(
        &mut self,
        ctx: &egui::Context,
        ui: &mut egui::Ui,
        gene_idx: usize,
        db_primers: &[DbPrimerOption],
        dark: bool,
        actions: &mut Vec<KoAction>,
    ) {
        let card = &mut self.cards[gene_idx];
        let DesignOutcome::Ok(r_snap) = card.outcome.clone() else {
            return;
        };

        let layout_key = format!("ko_{}_{}", r_snap.gene, r_snap.marker);
        if self.canvas.layout_key != layout_key {
            ko_default_layout(&mut self.canvas, &layout_key);
        }

        // Top toolbar for connected card canvas
        ui.add_space(6.0);
        let mut auto_layout = false;
        let mut export_wb = false;
        draw_canvas_toolbar(
            ui,
            &mut self.canvas,
            &format!("🗂 {} Split-Marker 敲除引物卡片连线图", r_snap.gene),
            dark,
            &mut auto_layout,
            &mut export_wb,
        );
        if auto_layout {
            ko_default_layout(&mut self.canvas, &layout_key);
        }
        if export_wb {
            actions.push(KoAction::ExportGraphToWhiteboard { gene_idx });
        }

        ui.add_space(4.0);
        let canvas_w = ui.available_width().max(640.0);
        let canvas_h = 990.0_f32;
        let (canvas_rect, bg_resp) =
            ui.allocate_exact_size(Vec2::new(canvas_w, canvas_h), Sense::drag());

        // Pan canvas when dragging empty background
        if bg_resp.dragged() && self.canvas.dragging_card.is_none() {
            self.canvas.pan += bg_resp.drag_delta();
        }

        // 1. Background dot grid
        let painter = ui.painter_at(canvas_rect);
        draw_dot_grid(&painter, canvas_rect, self.canvas.pan, self.canvas.zoom, dark);

        // 2. Define connected workflow edges with live product lengths & dimer ΔG
        let edges = build_ko_flow_edges(&r_snap);

        // Pre-populate card sizes for first-frame edge anchor accuracy
        self.canvas
            .sizes
            .entry("target".to_string())
            .or_insert(Vec2::new(450.0, 146.0));
        for &slot in &PRIMER_ORDER {
            self.canvas
                .sizes
                .entry(slot.to_string())
                .or_insert(Vec2::new(264.0, 224.0));
        }
        self.canvas
            .sizes
            .entry("primer_table".to_string())
            .or_insert(Vec2::new(640.0, 250.0));
        self.canvas
            .sizes
            .entry("fragment_sizes".to_string())
            .or_insert(Vec2::new(444.0, 250.0));

        // Draw edges beneath cards
        for e in &edges {
            let src_r = self
                .canvas
                .card_screen_rect(canvas_rect.min, &e.from, Vec2::new(264.0, 224.0));
            let dst_r = self
                .canvas
                .card_screen_rect(canvas_rect.min, &e.to, Vec2::new(264.0, 224.0));
            draw_flow_edge(&painter, src_r, dst_r, e, dark);
        }

        // 3. Target Gene & Selection Marker Card (center top)
        let card_tag = card.tag.clone().unwrap_or_else(|| "可用".to_string());
        let has_lnc = card.has_lnc;
        let lnc_info_opt = card.lnc_info.clone();
        let svg_str = card.svg.clone();
        let tex_opt = card.ensure_texture(ctx).cloned();

        draw_flow_card(
            ui,
            canvas_rect,
            &mut self.canvas,
            "target",
            &format!("🎯 目标基因 {} · 标记盒 {}", r_snap.gene, r_snap.marker),
            &card_tag,
            FlowAccent::Navy,
            450.0,
            146.0,
            dark,
            |ui| {
                let muted = theme::muted_color(dark);
                ui.horizontal_wrapped(|ui| {
                    ui.label(
                        RichText::new(format!(
                            "{}:{}-{} ({}) · 基因长度 {} bp",
                            r_snap.seqid, r_snap.start, r_snap.end, r_snap.strand, r_snap.gene_len
                        ))
                        .size(11.5)
                        .monospace(),
                    );
                });
                ui.horizontal_wrapped(|ui| {
                    theme::chip(
                        ui,
                        &format!("P1: {} bp", r_snap.p1_len),
                        OK_BG,
                        OK_FG,
                    );
                    theme::chip(
                        ui,
                        &format!("P2: {} bp", r_snap.p2_len),
                        MK_BG,
                        MK_FG,
                    );
                    theme::chip(
                        ui,
                        &format!("5F-6R: {} bp", r_snap.p56_len),
                        WARN_BG,
                        WARN_FG,
                    );
                    theme::chip(
                        ui,
                        &format!("WT/KO: {}/{} bp ({:+} bp)", r_snap.wt_len, r_snap.ko_len, r_snap.delta_len),
                        IGN_BG,
                        IGN_FG,
                    );
                });
                ui.add_space(4.0);
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing = Vec2::new(4.0, 3.0);
                    if ui.small_button("📥 全部导入引物库").clicked() {
                        let primers = PRIMER_ORDER
                            .iter()
                            .filter_map(|k| {
                                r_snap
                                    .primers
                                    .get(*k)
                                    .map(|p| (format!("{}_{}", r_snap.gene, k), p.full_seq().to_string()))
                            })
                            .collect();
                        actions.push(KoAction::SendToDatabase {
                            gene: r_snap.gene.clone(),
                            primers,
                        });
                    }
                    if ui.small_button("🧬 基因→序列管理").clicked() {
                        actions.push(KoAction::SendSeqToManager {
                            name: r_snap.gene.clone(),
                            chrom: r_snap.seqid.clone(),
                            start: r_snap.start,
                            end: r_snap.end,
                            strand: r_snap.strand.clone(),
                            desc: format!(
                                "{}:{}-{} ({})",
                                r_snap.seqid, r_snap.start, r_snap.end, r_snap.strand
                            ),
                        });
                    }
                    if let Some(tex) = &tex_opt {
                        if ui.small_button("🔍 放大位置图").clicked() {
                            actions.push(KoAction::ZoomSvg {
                                title: format!("{} 引物位置图示", r_snap.gene),
                                texture: tex.clone(),
                            });
                        }
                    }
                    if !svg_str.is_empty() && ui.small_button("💾 SVG").clicked() {
                        actions.push(KoAction::SaveSvg {
                            filename: format!("{}_引物位置图.svg", r_snap.gene),
                            svg: svg_str.clone(),
                        });
                    }
                    if has_lnc {
                        if let Some(info) = lnc_info_opt.clone() {
                            if ui.small_button("⚠ 忽略lncRNA").clicked() {
                                actions.push(KoAction::OpenLncModal { info });
                            }
                        }
                    }
                });
                if !r_snap.warnings.is_empty() {
                    ui.label(
                        RichText::new(format!(
                            "⚠ {} 条设计提示（悬停查看详情）",
                            r_snap.warnings.len()
                        ))
                        .size(10.8)
                        .color(muted),
                    )
                    .on_hover_text(r_snap.warnings.join("\n"));
                }
            },
        );

        // 4. All 8 Primer Cards (1F .. 8R) with Candidate + DB Dropdown & Primer Action Menu
        for &slot in &PRIMER_ORDER {
            let Some(p) = r_snap.primers.get(slot) else {
                continue;
            };
            let (role_label, accent, strand, partner_slot) = slot_role_meta(slot);
            let partner_seq = r_snap
                .primers
                .get(partner_slot)
                .map(|pp| pp.full_seq().to_string());
            let cands = r_snap.candidates.get(slot).cloned().unwrap_or_default();
            let active_cand_idx = cands
                .iter()
                .position(|c| c.seq.eq_ignore_ascii_case(&p.seq));

            let badge = format!("{} nt · {:.1}°C", p.full_seq().len(), p.tm);
            let primer_full_name = format!("{}_{}", r_snap.gene, slot);
            let mut menu_actions = Vec::new();

            draw_flow_card(
                ui,
                canvas_rect,
                &mut self.canvas,
                slot,
                &format!("{} · {}", slot, role_label),
                &badge,
                accent,
                264.0,
                224.0,
                dark,
                |ui| {
                    let muted = theme::muted_color(dark);

                    // Dropdown selector: top-N engine candidates + Primer Database stock primers
                    let selected_label = match active_cand_idx {
                        Some(0) => format!("#1 最优 · {:.1}°C · {}nt", p.tm, p.len),
                        Some(idx) => format!("#{} 候选 · {:.1}°C · {}nt", idx + 1, p.tm, p.len),
                        None => format!("自定义/库 · {:.1}°C · {}nt", p.tm, p.len),
                    };
                    ui.horizontal(|ui| {
                        ui.label(RichText::new("选引物:").size(11.0).color(muted));
                        egui::ComboBox::from_id_salt(("ko_slot_combo", &r_snap.gene, slot))
                            .selected_text(RichText::new(selected_label).size(11.2))
                            .width(196.0)
                            .show_ui(ui, |ui| {
                                ui.label(
                                    RichText::new(format!("算法候选 ({} 条)", cands.len()))
                                        .size(10.8)
                                        .color(muted)
                                        .strong(),
                                );
                                for (ci, cand) in cands.iter().enumerate() {
                                    let rank = if ci == 0 {
                                        "#1 ★最优".to_string()
                                    } else {
                                        format!("#{} 候选", ci + 1)
                                    };
                                    let lbl = format!(
                                        "{} | {}nt Tm {:.1}°C GC {:.0}% HP {:.1}",
                                        rank, cand.len, cand.tm, cand.gc, cand.hp
                                    );
                                    let is_cur = active_cand_idx == Some(ci);
                                    if ui.selectable_label(is_cur, lbl).clicked() && !is_cur {
                                        actions.push(KoAction::SelectCandidate {
                                            gene_idx,
                                            slot: slot.to_string(),
                                            cand_idx: ci,
                                        });
                                    }
                                }
                                if !db_primers.is_empty() {
                                    ui.separator();
                                    ui.label(
                                        RichText::new(format!("引物库 ({} 条)", db_primers.len()))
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
                                        let is_cur = p.seq.eq_ignore_ascii_case(&dbp.sequence);
                                        if ui.selectable_label(is_cur, lbl).clicked() && !is_cur {
                                            actions.push(KoAction::SelectDbPrimer {
                                                gene_idx,
                                                slot: slot.to_string(),
                                                db_name: dbp.name.clone(),
                                                db_seq: dbp.sequence.clone(),
                                            });
                                        }
                                    }
                                }
                            });
                    });

                    ui.add_space(3.0);

                    // Sequence box (tail purple + specific normal)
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
                                .id_salt(("ko_seq_box", &r_snap.gene, slot))
                                .auto_shrink([false, true])
                                .show(ui, |ui| {
                                    ui.add(
                                        egui::Label::new(format_primer_seq_job(p, dark))
                                            .selectable(true)
                                            .wrap_mode(egui::TextWrapMode::Extend),
                                    );
                                });
                        });

                    ui.add_space(3.0);

                    // Compact metrics strip
                    let spec_txt = p
                        .spec
                        .map(|n| format!("命中:{}", n))
                        .unwrap_or_else(|| "命中:-".to_string());
                    ui.label(
                        RichText::new(format!(
                            "GC {:.1}% · HP {:.1} · HD {:.1} · {}",
                            p.gc, p.hp, p.hd, spec_txt
                        ))
                        .size(10.8)
                        .color(muted),
                    );
                    if p.g_start > 0 {
                        ui.label(
                            RichText::new(format!(
                                "{}:{}–{} ({})",
                                p.chrom,
                                p.g_start,
                                p.g_end,
                                if p.forward { "+" } else { "-" }
                            ))
                            .size(10.5)
                            .monospace()
                            .color(muted),
                        );
                    }

                    ui.add_space(4.0);
                    ui.separator();
                    ui.add_space(2.0);

                    // Primer Database-style action bar & menu inside the card
                    let note = format!(
                        "KO {} {} ({} | Tm {:.1}C)",
                        r_snap.gene, slot, r_snap.marker, p.tm
                    );
                    draw_primer_card_menu(
                        ui,
                        &primer_full_name,
                        p.full_seq(),
                        Some(&p.seq),
                        strand,
                        partner_seq,
                        &note,
                        dark,
                        &mut menu_actions,
                    );
                },
            );

            for ma in menu_actions {
                actions.push(KoAction::PrimerMenu(ma));
            }
        }

        // 5. All Primers Table Card (copy-ready for Excel / ordering / Primer-BLAST)
        draw_flow_card(
            ui,
            canvas_rect,
            &mut self.canvas,
            "primer_table",
            "📋 所有引物表格（方便粘贴）",
            "8 条引物 · 1F–8R",
            FlowAccent::Blue,
            640.0,
            250.0,
            dark,
            |ui| {
                let muted = theme::muted_color(dark);
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing = Vec2::new(5.0, 3.0);
                    if ui.small_button("📋 复制完整表格 (TSV 粘Excel)").clicked() {
                        let mut lines = vec![
                            "引物名称\t槽位\t完整序列(5'->3')\t长度(nt)\tTm(°C)\tGC(%)\t特异序列(无接头)".to_string(),
                        ];
                        for &slot in &PRIMER_ORDER {
                            if let Some(p) = r_snap.primers.get(slot) {
                                lines.push(format!(
                                    "{}_{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{}",
                                    r_snap.gene,
                                    slot,
                                    slot,
                                    p.full_seq(),
                                    p.full_seq().len(),
                                    p.tm,
                                    p.gc,
                                    p.seq
                                ));
                            }
                        }
                        actions.push(KoAction::CopyText(
                            lines.join("\n"),
                            format!("已复制 {} 全部 8 条引物表格（可直接粘贴到 Excel）", r_snap.gene),
                        ));
                    }
                    if ui.small_button("📋 复制全长序列(含接头)").clicked() {
                        let seqs: Vec<String> = PRIMER_ORDER
                            .iter()
                            .filter_map(|k| r_snap.primers.get(*k).map(|p| p.full_seq().to_string()))
                            .collect();
                        actions.push(KoAction::CopyText(
                            seqs.join("\n"),
                            format!("已复制 {} 8 条全长引物序列（含 2R/3F 融合接头）", r_snap.gene),
                        ));
                    }
                    if ui.small_button("📋 复制特异序列(无接头)").clicked() {
                        let seqs: Vec<String> = PRIMER_ORDER
                            .iter()
                            .filter_map(|k| r_snap.primers.get(*k).map(|p| p.seq.clone()))
                            .collect();
                        actions.push(KoAction::CopyText(
                            seqs.join("\n"),
                            format!("已复制 {} 8 条特异引物序列（可直接粘进 Primer-BLAST）", r_snap.gene),
                        ));
                    }
                });
                ui.add_space(4.0);
                egui::ScrollArea::both()
                    .id_salt(("ko_primer_table_scroll", &r_snap.gene))
                    .max_height(185.0)
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        egui::Grid::new(("ko_primer_table_grid", &r_snap.gene))
                            .striped(true)
                            .spacing(Vec2::new(8.0, 3.0))
                            .show(ui, |ui| {
                                ui.label(RichText::new("引物").size(10.8).strong().color(muted));
                                ui.label(RichText::new("完整序列 (5'→3')").size(10.8).strong().color(muted));
                                ui.label(RichText::new("长度").size(10.8).strong().color(muted));
                                ui.label(RichText::new("Tm").size(10.8).strong().color(muted));
                                ui.label(RichText::new("GC%").size(10.8).strong().color(muted));
                                ui.end_row();

                                for &slot in &PRIMER_ORDER {
                                    if let Some(p) = r_snap.primers.get(slot) {
                                        ui.add(
                                            egui::Label::new(
                                                RichText::new(format!("{}_{}", r_snap.gene, slot))
                                                    .monospace()
                                                    .size(10.8)
                                                    .strong(),
                                            )
                                            .selectable(true),
                                        );
                                        ui.add(
                                            egui::Label::new(format_primer_seq_job(p, dark))
                                                .selectable(true)
                                                .wrap_mode(egui::TextWrapMode::Extend),
                                        );
                                        ui.label(
                                            RichText::new(format!("{} nt", p.full_seq().len()))
                                                .monospace()
                                                .size(10.6),
                                        );
                                        ui.label(
                                            RichText::new(format!("{:.1}°C", p.tm))
                                                .monospace()
                                                .size(10.6),
                                        );
                                        ui.label(
                                            RichText::new(format!("{:.1}%", p.gc))
                                                .monospace()
                                                .size(10.6),
                                        );
                                        ui.end_row();
                                    }
                                }
                            });
                    });
            },
        );

        // 6. Fragment Sizes Card (live amplicon & WT vs KO verification band sizes)
        draw_flow_card(
            ui,
            canvas_rect,
            &mut self.canvas,
            "fragment_sizes",
            "📏 预期片段大小",
            &format!("Δ {:+} bp", r_snap.delta_len),
            FlowAccent::Teal,
            444.0,
            250.0,
            dark,
            |ui| {
                let muted = theme::muted_color(dark);
                ui.horizontal_wrapped(|ui| {
                    if ui.small_button("📋 复制片段大小表 (TSV)").clicked() {
                        let tsv = format!(
                            "片段\t引物对\t预期长度(bp)\t说明\n\
                             上游同源臂 P1\t1F-2R\t{}\t二聚体 ΔG {:.2} kcal/mol\n\
                             下游同源臂 P2\t3F-4R\t{}\t二聚体 ΔG {:.2} kcal/mol\n\
                             基因内部验证\t5F-6R\t{}\t二聚体 ΔG {:.2} kcal/mol\n\
                             外侧验证 WT\t7F-8R\t{}\t野生型对照\n\
                             外侧验证 KO\t7F-8R\t{}\tWT/KO 差值 {:+} bp\n\
                             筛选标记盒 ({})\t插入片段\t{}\t替换原基因 {} bp",
                            r_snap.p1_len,
                            r_snap.het12,
                            r_snap.p2_len,
                            r_snap.het34,
                            r_snap.p56_len,
                            r_snap.het56,
                            r_snap.wt_len,
                            r_snap.ko_len,
                            r_snap.delta_len,
                            r_snap.marker,
                            r_snap.insert_len,
                            r_snap.gene_len
                        );
                        actions.push(KoAction::CopyText(
                            tsv,
                            format!("已复制 {} 预期片段大小表 (TSV)", r_snap.gene),
                        ));
                    }
                });
                ui.add_space(4.0);
                egui::Grid::new(("ko_frag_sizes_grid", &r_snap.gene))
                    .striped(true)
                    .spacing(Vec2::new(10.0, 4.0))
                    .show(ui, |ui| {
                        ui.label(RichText::new("PCR 片段 / 区间").size(10.8).strong().color(muted));
                        ui.label(RichText::new("预期大小").size(10.8).strong().color(muted));
                        ui.label(RichText::new("备注").size(10.8).strong().color(muted));
                        ui.end_row();

                        let rows: [(&str, String, String, Color32); 6] = [
                            (
                                "上游臂 P1 (1F–2R)",
                                format!("{} bp", r_snap.p1_len),
                                format!("异二聚体 {:.1}", r_snap.het12),
                                if dark { Color32::from_rgb(112, 224, 156) } else { OK_FG },
                            ),
                            (
                                "下游臂 P2 (3F–4R)",
                                format!("{} bp", r_snap.p2_len),
                                format!("异二聚体 {:.1}", r_snap.het34),
                                if dark { Color32::from_rgb(122, 186, 250) } else { NAVY },
                            ),
                            (
                                "基因内检 (5F–6R)",
                                format!("{} bp", r_snap.p56_len),
                                format!("异二聚体 {:.1}", r_snap.het56),
                                if dark { Color32::from_rgb(248, 200, 112) } else { WARN_FG },
                            ),
                            (
                                "外检 WT (7F–8R)",
                                format!("{} bp", r_snap.wt_len),
                                "野生型条带".to_string(),
                                if dark { Color32::from_rgb(188, 210, 232) } else { Color32::from_rgb(44, 62, 82) },
                            ),
                            (
                                "外检 KO (7F–8R)",
                                format!("{} bp", r_snap.ko_len),
                                format!("差值 Δ {:+} bp", r_snap.delta_len),
                                if r_snap.delta_len.abs() >= 300 {
                                    if dark { Color32::from_rgb(112, 224, 156) } else { OK_FG }
                                } else {
                                    if dark { Color32::from_rgb(248, 178, 92) } else { WARN_FG }
                                },
                            ),
                            (
                                "标记盒替换区间",
                                format!("{} bp", r_snap.insert_len),
                                format!("{} · 原基因 {} bp", r_snap.marker, r_snap.gene_len),
                                muted,
                            ),
                        ];

                        for (label, size_s, note_s, col) in rows {
                            ui.label(RichText::new(label).size(11.0).strong());
                            ui.add(
                                egui::Label::new(
                                    RichText::new(size_s).monospace().size(11.2).strong().color(col),
                                )
                                .selectable(true),
                            );
                            ui.label(RichText::new(note_s).size(10.6).color(muted));
                            ui.end_row();
                        }
                    });

                ui.add_space(5.0);
                // Compact visual bar comparing WT vs KO gel band separation
                let max_bp = r_snap.wt_len.max(r_snap.ko_len).max(1) as f32;
                let bar_w = 240.0_f32;
                let wt_w = (r_snap.wt_len as f32 / max_bp * bar_w).max(8.0);
                let ko_w = (r_snap.ko_len as f32 / max_bp * bar_w).max(8.0);
                ui.horizontal(|ui| {
                    ui.label(RichText::new("WT").size(10.2).monospace().color(muted));
                    let (r1, _) = ui.allocate_exact_size(Vec2::new(wt_w, 8.0), Sense::hover());
                    ui.painter().rect_filled(r1, CornerRadius::same(3), Color32::from_rgb(76, 138, 214));
                    ui.label(RichText::new(format!("{} bp", r_snap.wt_len)).size(10.2).monospace().color(muted));
                });
                ui.horizontal(|ui| {
                    ui.label(RichText::new("KO").size(10.2).monospace().color(muted));
                    let (r2, _) = ui.allocate_exact_size(Vec2::new(ko_w, 8.0), Sense::hover());
                    ui.painter().rect_filled(
                        r2,
                        CornerRadius::same(3),
                        if r_snap.delta_len.abs() >= 300 {
                            Color32::from_rgb(42, 168, 108)
                        } else {
                            Color32::from_rgb(225, 146, 42)
                        },
                    );
                    ui.label(
                        RichText::new(format!("{} bp (Δ {:+} bp)", r_snap.ko_len, r_snap.delta_len))
                            .size(10.2)
                            .monospace()
                            .color(muted),
                    );
                });
            },
        );

        // Show ONLY the Primer Position Schematic Diagram beneath the canvas (no 5-section text report)
        ui.add_space(8.0);
        render_schematic_only_card(ctx, ui, &mut self.cards[gene_idx], dark, actions);
    }

    fn render_lnc_modal(&mut self, ctx: &egui::Context, dark: bool, actions: &mut Vec<KoAction>) {
        if !self.lnc_modal.open {
            return;
        }
        let mut open = self.lnc_modal.open;
        let mut close_cancel = false;
        let mut skip_design = false;
        let mut apply_design = false;
        let url_display = if self.lnc_modal.url.is_empty() {
            crate::ko::config::WHEATSCAB_URL.to_string()
        } else {
            self.lnc_modal.url.clone()
        };

        egui::Window::new("检测到 lncRNA 标记异构体 / 相邻转录本")
            .open(&mut open)
            .collapsible(false)
            .resizable(true)
            .default_width(640.0)
            .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
            .show(ctx, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.label("请先前往");
                    ui.hyperlink_to(&url_display, &url_display);
                    ui.label(
                        "核实基因结构。勾选或手动输入需要忽略的转录本 ID，系统将跳过它们重新设计。",
                    );
                });
                ui.add_space(8.0);

                let mut changed = false;
                egui::ScrollArea::vertical()
                    .max_height(300.0)
                    .show(ui, |ui| {
                        for h in &self.lnc_modal.hits {
                            theme::code_frame(dark, false).show(ui, |ui| {
                                ui.label(RichText::new(&h.gene).strong().size(13.5));
                                for x in &h.self_lnc {
                                    let mut is_chk = self.lnc_modal.checked.contains(&x.tx);
                                    let kind = if x.all_lnc {
                                        "本基因全lncRNA"
                                    } else {
                                        "本基因异构体"
                                    };
                                    let ext = if x.extends_bp > 0 {
                                        format!(" 延伸边界 {} bp", x.extends_bp)
                                    } else {
                                        String::new()
                                    };
                                    let text = format!(
                                        "[{}] {}  {}–{} ({}){}",
                                        kind, x.tx, x.start, x.end, x.strand, ext
                                    );
                                    if ui.checkbox(&mut is_chk, text).changed() {
                                        if is_chk {
                                            self.lnc_modal.checked.insert(x.tx.clone());
                                        } else {
                                            self.lnc_modal.checked.remove(&x.tx);
                                        }
                                        changed = true;
                                    }
                                }
                                for x in &h.adj_lnc {
                                    let mut is_chk = self.lnc_modal.checked.contains(&x.tx);
                                    let text = format!(
                                        "[邻基因 {}] {}  {}–{} ({})",
                                        x.relation, x.tx, x.start, x.end, x.strand
                                    );
                                    if ui.checkbox(&mut is_chk, text).changed() {
                                        if is_chk {
                                            self.lnc_modal.checked.insert(x.tx.clone());
                                        } else {
                                            self.lnc_modal.checked.remove(&x.tx);
                                        }
                                        changed = true;
                                    }
                                }
                            });
                            ui.add_space(6.0);
                        }
                    });

                if changed {
                    self.lnc_modal.sync_input_from_checks();
                }

                ui.add_space(6.0);
                ui.label(
                    RichText::new("要忽略的转录本 ID（也可直接输邻基因号，空格/逗号/换行分隔）：")
                        .size(12.5),
                );
                ui.add_sized(
                    [ui.available_width(), 56.0],
                    egui::TextEdit::multiline(&mut self.lnc_modal.manual_input)
                        .hint_text("例如：FG3G07710T0 FG1G00440T4")
                        .font(egui::FontId::monospace(12.5)),
                );

                ui.add_space(10.0);
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if theme::primary_btn(ui, "应用忽略并设计", true).clicked() {
                        apply_design = true;
                    }
                    if theme::ghost_btn(ui, "不忽略，直接设计", true, dark).clicked() {
                        skip_design = true;
                    }
                    if theme::ghost_btn(ui, "取消", true, dark).clicked() {
                        close_cancel = true;
                    }
                });
            });

        if !open || close_cancel {
            self.lnc_modal.open = false;
            self.status = "已取消设计".to_string();
        } else if skip_design {
            self.lnc_modal.open = false;
            self.last_ignore.clear();
            actions.push(KoAction::RunDesign {
                gids: self.lnc_modal.pending_gids.clone(),
                prompt_lnc: false,
                ignore_tx: String::new(),
            });
        } else if apply_design {
            let ign = self.lnc_modal.manual_input.trim().to_string();
            self.lnc_modal.open = false;
            self.last_ignore = ign.clone();
            actions.push(KoAction::RunDesign {
                gids: self.lnc_modal.pending_gids.clone(),
                prompt_lnc: false,
                ignore_tx: ign,
            });
        }
    }
}

fn build_ko_flow_edges(r: &DesignResult) -> Vec<FlowEdge> {
    vec![
        FlowEdge {
            from: "1F".to_string(),
            to: "2R".to_string(),
            label: format!("P1: {} bp", r.p1_len),
            sublabel: format!("ΔG {:.1}", r.het12),
            color: Color32::from_rgb(35, 155, 95),
            bidirectional: false,
            dashed: false,
        },
        FlowEdge {
            from: "2R".to_string(),
            to: "target".to_string(),
            label: format!("5' 融合 ({})", r.marker),
            sublabel: String::new(),
            color: Color32::from_rgb(138, 84, 210),
            bidirectional: false,
            dashed: true,
        },
        FlowEdge {
            from: "target".to_string(),
            to: "3F".to_string(),
            label: format!("5' 融合 ({})", r.marker),
            sublabel: String::new(),
            color: Color32::from_rgb(138, 84, 210),
            bidirectional: false,
            dashed: true,
        },
        FlowEdge {
            from: "3F".to_string(),
            to: "4R".to_string(),
            label: format!("P2: {} bp", r.p2_len),
            sublabel: format!("ΔG {:.1}", r.het34),
            color: Color32::from_rgb(45, 120, 225),
            bidirectional: false,
            dashed: false,
        },
        FlowEdge {
            from: "5F".to_string(),
            to: "6R".to_string(),
            label: format!("内检: {} bp", r.p56_len),
            sublabel: format!("ΔG {:.1}", r.het56),
            color: Color32::from_rgb(215, 140, 25),
            bidirectional: false,
            dashed: false,
        },
        FlowEdge {
            from: "7F".to_string(),
            to: "8R".to_string(),
            label: format!("WT {} / KO {} bp", r.wt_len, r.ko_len),
            sublabel: format!("Δ {:+} bp", r.delta_len),
            color: Color32::from_rgb(26, 146, 158),
            bidirectional: false,
            dashed: false,
        },
    ]
}

fn render_schematic_only_card(
    ctx: &egui::Context,
    ui: &mut egui::Ui,
    card: &mut KoCardState,
    dark: bool,
    actions: &mut Vec<KoAction>,
) {
    theme::card_frame(dark).show(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.label(
                RichText::new(format!("📊 {} 引物位置图示", card.gene))
                    .size(15.0)
                    .strong()
                    .color(if dark { Color32::WHITE } else { NAVY }),
            );
            let (bg, fg, lbl) = if card.miss {
                (BAD_BG, BAD_FG, "未找到")
            } else if card.failed {
                (BAD_BG, BAD_FG, "自动设计失败")
            } else if card
                .tag
                .as_deref()
                .map_or(false, |t| t.starts_with("需人工确认"))
            {
                (WARN_BG, WARN_FG, "需人工确认")
            } else if card
                .tag
                .as_deref()
                .map_or(false, |t| t.starts_with("可用·"))
            {
                (OK_BG, OK_FG, "可用（看一眼提示）")
            } else {
                (OK_BG, OK_FG, "可用")
            };
            theme::chip(ui, lbl, bg, fg);
            if !card.marker.is_empty() {
                theme::chip(ui, &card.marker, MK_BG, MK_FG);
            }
            if card.poly {
                theme::chip(ui, "疑似顺反子", POLY_BG, POLY_FG);
            }
            if !card.ignored_tx.is_empty() {
                theme::chip(
                    ui,
                    &format!("已忽略 {} 个转录本", card.ignored_tx.len()),
                    IGN_BG,
                    IGN_FG,
                );
            }

            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let suffix = if card.failed {
                    "_失败原因位置图"
                } else {
                    "_引物位置图"
                };
                if !card.svg.is_empty() {
                    if theme::mini_btn(ui, "存 PNG", dark).clicked() {
                        actions.push(KoAction::SavePng {
                            filename: format!("{}{}.png", card.gene, suffix),
                            svg: card.svg.clone(),
                        });
                    }
                    if theme::mini_btn(ui, "存 SVG", dark).clicked() {
                        actions.push(KoAction::SaveSvg {
                            filename: format!("{}{}.svg", card.gene, suffix),
                            svg: card.svg.clone(),
                        });
                    }
                }
                if !card.failed {
                    if let DesignOutcome::Ok(r) = &card.outcome {
                        if theme::mini_btn(ui, "导入引物库", dark).clicked() {
                            let primers = PRIMER_ORDER
                                .iter()
                                .filter_map(|k| {
                                    r.primers
                                        .get(*k)
                                        .map(|p| (format!("{}_{}", r.gene, k), p.full_seq().to_string()))
                                })
                                .collect();
                            actions.push(KoAction::SendToDatabase {
                                gene: r.gene.clone(),
                                primers,
                            });
                        }
                        if theme::mini_btn(ui, "发送基因到序列管理", dark).clicked() {
                            actions.push(KoAction::SendSeqToManager {
                                name: r.gene.clone(),
                                chrom: r.seqid.clone(),
                                start: r.start,
                                end: r.end,
                                strand: r.strand.clone(),
                                desc: format!("{}:{}-{} ({})", r.seqid, r.start, r.end, r.strand),
                            });
                        }
                        if let (Some(f7), Some(r8)) = (r.primers.get("7F"), r.primers.get("8R")) {
                            if f7.g_start > 0 && r8.g_start > 0 {
                                if theme::mini_btn(ui, "发送 7F-8R 到序列管理", dark).clicked() {
                                    let s = f7.g_start.min(r8.g_start);
                                    let e = f7.g_end.max(r8.g_end);
                                    actions.push(KoAction::SendSeqToManager {
                                        name: format!("{}_7F_8R", r.gene),
                                        chrom: r.seqid.clone(),
                                        start: s,
                                        end: e,
                                        strand: r.strand.clone(),
                                        desc: format!(
                                            "{} 7F-8R amplicon {}:{}-{} ({})",
                                            r.gene, r.seqid, s, e, r.strand
                                        ),
                                    });
                                }
                            }
                        }
                    }
                }
                if card.has_lnc {
                    if let Some(info) = card.lnc_info.clone() {
                        if theme::mini_btn(ui, "忽略 lncRNA", dark).clicked() {
                            actions.push(KoAction::OpenLncModal { info });
                        }
                    }
                }
            });
        });

        ui.add_space(6.0);
        ui.separator();

        let gene_name = card.gene.clone();
        if let Some(tex) = card.ensure_texture(ctx) {
            let size = tex.size_vec2();
            let max_w = ui.available_width().max(200.0);
            let display_w = max_w.min(1120.0);
            let display_h = if size.x > 0.0 {
                display_w * (size.y / size.x)
            } else {
                220.0
            };
            ui.add_space(6.0);
            let img_resp = ui
                .add(
                    egui::Image::new((tex.id(), egui::vec2(display_w, display_h)))
                        .corner_radius(CornerRadius::same(6))
                        .sense(egui::Sense::click()),
                )
                .on_hover_text("点击放大查看引物位置图示");
            if img_resp.clicked() {
                actions.push(KoAction::ZoomSvg {
                    title: format!("{} 引物位置图示", gene_name),
                    texture: tex.clone(),
                });
            }
            ui.add_space(4.0);
        }

        // Only show a compact failure reason if automatic design failed or gene was not found
        if card.failed || card.miss {
            if let DesignOutcome::Failed(f) = &card.outcome {
                theme::code_frame(dark, true).show(ui, |ui| {
                    let err_color = if dark {
                        CODE_ERR_TEXT_DARK
                    } else {
                        CODE_ERR_TEXT_LIGHT
                    };
                    ui.label(
                        RichText::new(format!("失败原因：{}", f.error))
                            .size(12.2)
                            .color(err_color),
                    );
                });
            }
        }
    });
}
