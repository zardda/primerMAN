use crate::ko::config::MarkerInfo;
use crate::ko::engine::{DesignOutcome, PRIMER_ORDER};
use crate::ko::genome::LncInfo;
use crate::ko::report::{render_text, verdict};
use crate::ko::schematic::build_outcome_svg;
use crate::ui::ko_ui::theme::{
    self, BAD_BG, BAD_FG, CODE_ERR_TEXT_DARK, CODE_ERR_TEXT_LIGHT, IGN_BG, IGN_FG, MK_BG, MK_FG,
    NAVY, OK_BG, OK_FG, POLY_BG, POLY_FG, WARN_BG, WARN_FG,
};
use egui::{Color32, CornerRadius, Margin, RichText, Stroke, TextureHandle, TextureOptions};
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
    pub text: String,
    pub svg: String,
    pub svg_rgba: Option<(u32, u32, Vec<u8>)>,
    pub texture: Option<TextureHandle>,
    pub outcome: DesignOutcome,
}

impl KoCardState {
    pub fn from_outcome(o: DesignOutcome) -> Self {
        let svg = build_outcome_svg(&o);
        let text = render_text(&o);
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
                    text,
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
                    text,
                    svg,
                    svg_rgba: None,
                    texture: None,
                    outcome: o,
                }
            }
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
    FoldReview {
        name: String,
        seq: String,
        partner_seq: Option<String>,
    },
    ZoomSvg {
        title: String,
        texture: TextureHandle,
    },
}

pub struct KoTabState {
    pub gids_input: String,
    pub selected_marker: String,
    pub last_ignore: String,
    pub status: String,
    pub busy: bool,
    pub cards: Vec<KoCardState>,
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
            lnc_modal: LncModalState::default(),
        }
    }
}

impl KoTabState {
    pub fn ok_count(&self) -> usize {
        self.cards.iter().filter(|c| !c.failed && !c.miss).count()
    }

    pub fn clear_results(&mut self) {
        self.cards.clear();
    }

    pub fn render(
        &mut self,
        ctx: &egui::Context,
        ui: &mut egui::Ui,
        markers: &[MarkerInfo],
        sample_genes: &[String],
        warn_banner: &str,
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

        // Warning notice banner
        if !warn_banner.is_empty() && !self.cards.is_empty() {
            ui.add_space(8.0);
            egui::Frame::new()
                .fill(if dark {
                    theme::NOTICE_BG_DARK
                } else {
                    theme::NOTICE_BG_LIGHT
                })
                .stroke(Stroke::new(
                    1.0_f32,
                    if dark {
                        theme::NOTICE_BORDER_DARK
                    } else {
                        theme::NOTICE_BORDER_LIGHT
                    },
                ))
                .corner_radius(CornerRadius::same(9))
                .inner_margin(Margin::symmetric(14, 10))
                .show(ui, |ui| {
                    ui.label(RichText::new(warn_banner).size(12.5).color(if dark {
                        theme::NOTICE_FG_DARK
                    } else {
                        theme::NOTICE_FG_LIGHT
                    }));
                });
        }

        // Result cards
        for card in &mut self.cards {
            ui.add_space(12.0);
            theme::card_frame(dark).show(ui, |ui| {
                // Header row
                ui.horizontal_wrapped(|ui| {
                    ui.label(
                        RichText::new(&card.gene)
                            .size(16.0)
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
                            "_失败原因模式图"
                        } else {
                            "_模式图"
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
                        if theme::mini_btn(ui, "复制报告", dark).clicked() {
                            actions.push(KoAction::CopyText(
                                card.text.clone(),
                                format!("已复制 {} 报告文本", card.gene),
                            ));
                        }
                        if !card.failed {
                            if let crate::ko::engine::DesignOutcome::Ok(r) = &card.outcome {
                                if theme::mini_btn(ui, "导入引物库", dark).clicked() {
                                    let primers = PRIMER_ORDER
                                        .iter()
                                        .map(|k| {
                                            (
                                                format!("{}_{}", r.gene, k),
                                                r.primers[*k].seq.clone(),
                                            )
                                        })
                                        .collect();
                                    actions.push(KoAction::SendToDatabase {
                                        gene: r.gene.clone(),
                                        primers,
                                    });
                                }
                                if theme::mini_btn(ui, "发送基因到序列管理", dark)
                                    .on_hover_text("将目标基因 5'→3' 序列发送到「序列管理」")
                                    .clicked()
                                {
                                    actions.push(KoAction::SendSeqToManager {
                                        name: r.gene.clone(),
                                        chrom: r.seqid.clone(),
                                        start: r.start,
                                        end: r.end,
                                        strand: r.strand.clone(),
                                        desc: format!(
                                            "{}:{}-{} ({})",
                                            r.seqid, r.start, r.end, r.strand
                                        ),
                                    });
                                }
                                if let (Some(f7), Some(r8)) =
                                    (r.primers.get("7F"), r.primers.get("8R"))
                                {
                                    if f7.g_start > 0 && r8.g_start > 0 {
                                        if theme::mini_btn(ui, "发送 7F-8R 到序列管理", dark)
                                            .on_hover_text("将 7F–8R 全长扩增区间发送到「序列管理」")
                                            .clicked()
                                        {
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

                // One-click 2D fold review bar for all 8 primers (1F-8R)
                if !card.failed {
                    if let crate::ko::engine::DesignOutcome::Ok(r) = &card.outcome {
                        ui.add_space(4.0);
                        ui.horizontal_wrapped(|ui| {
                            ui.label(
                                RichText::new("2D 折叠复核：")
                                    .size(12.0)
                                    .color(theme::muted_color(dark))
                                    .strong(),
                            );
                            let partner_of = |k: &str| -> Option<&str> {
                                match k {
                                    "1F" => Some("2R"),
                                    "2R" => Some("1F"),
                                    "3F" => Some("4R"),
                                    "4R" => Some("3F"),
                                    "5F" => Some("6R"),
                                    "6R" => Some("5F"),
                                    "7F" => Some("8R"),
                                    "8R" => Some("7F"),
                                    _ => None,
                                }
                            };
                            for &k in &PRIMER_ORDER {
                                if let Some(p) = r.primers.get(k) {
                                    let btn = theme::mini_btn(ui, k, dark).on_hover_text(format!(
                                        "{}_{}: {}\nTm = {:.1}°C · 点击载入 Zuker MFE 2D 折叠图",
                                        r.gene, k, p.seq, p.tm
                                    ));
                                    if btn.clicked() {
                                        let partner_seq = partner_of(k)
                                            .and_then(|pk| r.primers.get(pk))
                                            .map(|pp| pp.seq.clone());
                                        actions.push(KoAction::FoldReview {
                                            name: format!("{}_{}", r.gene, k),
                                            seq: p.seq.clone(),
                                            partner_seq,
                                        });
                                    }
                                }
                            }
                        });
                    }
                }

                // Schematic preview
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
                        .on_hover_text("点击放大查看模式图");
                    if img_resp.clicked() {
                        actions.push(KoAction::ZoomSvg {
                            title: format!("{} 位置模式图", gene_name),
                            texture: tex.clone(),
                        });
                    }
                    ui.add_space(6.0);
                }

                // 5-section selectable text report
                theme::code_frame(dark, card.failed).show(ui, |ui| {
                    let text_color = if card.failed {
                        if dark {
                            CODE_ERR_TEXT_DARK
                        } else {
                            CODE_ERR_TEXT_LIGHT
                        }
                    } else if dark {
                        theme::TEXT_DARK
                    } else {
                        Color32::from_rgb(0x26, 0x33, 0x3F)
                    };
                    egui::ScrollArea::horizontal()
                        .id_salt(format!("ko_txt_{}", card.gene))
                        .auto_shrink([false, true])
                        .show(ui, |ui| {
                            ui.add(
                                egui::Label::new(
                                    RichText::new(&card.text)
                                        .monospace()
                                        .size(12.2)
                                        .color(text_color),
                                )
                                .selectable(true)
                                .wrap_mode(egui::TextWrapMode::Extend),
                            );
                        });
                });
            });
        }

        // lncRNA confirmation modal
        if self.lnc_modal.open {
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

        actions
    }
}
