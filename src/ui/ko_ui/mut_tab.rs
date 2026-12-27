use crate::ko::mut_primer::{MutResult, TxSummary};
use crate::ui::ko_ui::theme::{self, BAD_FG, IGN_BG, IGN_FG, MK_BG, MK_FG, NAVY, OK_BG, OK_FG};
use egui::{
    text::{LayoutJob, TextFormat},
    Color32, CornerRadius, FontId, Margin, RichText, Stroke, TextureHandle, TextureOptions,
};

pub struct MutCardState {
    pub result: MutResult,
    pub svg_rgba: Option<(u32, u32, Vec<u8>)>,
    pub texture: Option<TextureHandle>,
}

impl MutCardState {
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
    SendGenomicToManager {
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

#[derive(Default)]
pub struct MutTabState {
    pub gene_input: String,
    pub last_loaded_gene: String,
    pub selected_tx: String,
    pub tx_list: Vec<TxSummary>,
    pub muts_input: String,
    pub status: String,
    pub busy: bool,
    pub card: Option<MutCardState>,
}

const MUT_EXAMPLES: [(&str, &str, &str); 4] = [
    ("① 标准正链：FG2G33560 · 125C>G", "FG2G33560", "125C>G"),
    ("② 简写识别WT：FG1G15140 · 250G", "FG1G15140", "250G"),
    ("③ 负链含内含子：FG1G00280 · 300C>T", "FG1G00280", "300C>T"),
    ("④ 多位点单点：FG2G33560 · 125C>G, 300C>T", "FG2G33560", "125C>G, 300C>T"),
];

fn marked_seq_job(seq: &str, idx1: usize, dark: bool) -> LayoutJob {
    let mut job = LayoutJob::default();
    let base_fg = if dark {
        theme::TEXT_DARK
    } else {
        Color32::from_rgb(0x26, 0x33, 0x3F)
    };
    let normal_fmt = TextFormat {
        font_id: FontId::monospace(12.0),
        color: base_fg,
        ..Default::default()
    };
    let hi_fmt = TextFormat {
        font_id: FontId::monospace(12.5),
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
                    "采用等长重叠（完全反向互补）方案，构建突变片段时扩增 7F–Mut-R 与 Mut-F–8R；引物翼区严格沿基因组 DNA（含内含子）延伸，并自动估算产物长度。",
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

        // Result card
        if let Some(card) = &mut self.card {
            ui.add_space(12.0);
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
                        if theme::mini_btn(ui, "发送 CDS 到序列管理", dark)
                            .on_hover_text("将剪接后的 CDS 5'→3' 序列发送到「序列管理」")
                            .clicked()
                        {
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
                        if theme::mini_btn(ui, "发送基因到序列管理", dark)
                            .on_hover_text("将目标基因全长（含内含子）发送到「序列管理」")
                            .clicked()
                        {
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

                // One-click 2D fold review bar for all mutation primers
                ui.add_space(4.0);
                ui.horizontal_wrapped(|ui| {
                    ui.label(
                        RichText::new("2D 折叠复核：")
                            .size(12.0)
                            .color(theme::muted_color(dark))
                            .strong(),
                    );
                    for item in &card.result.items {
                        if theme::mini_btn(ui, &item.name_f, dark)
                            .on_hover_text(format!(
                                "{}_{}: {}\nTm = {:.1}°C · 点击载入 Zuker MFE 2D 折叠图",
                                card.result.gene, item.name_f, item.pair.seq_f, item.pair.tm_full
                            ))
                            .clicked()
                        {
                            actions.push(MutAction::FoldReview {
                                name: format!("{}_{}", card.result.gene, item.name_f),
                                seq: item.pair.seq_f.clone(),
                                partner_seq: Some(item.pair.seq_r.clone()),
                            });
                        }
                        if theme::mini_btn(ui, &item.name_r, dark)
                            .on_hover_text(format!(
                                "{}_{}: {}\nTm = {:.1}°C · 点击载入 Zuker MFE 2D 折叠图",
                                card.result.gene, item.name_r, item.pair.seq_r, item.pair.tm_full
                            ))
                            .clicked()
                        {
                            actions.push(MutAction::FoldReview {
                                name: format!("{}_{}", card.result.gene, item.name_r),
                                seq: item.pair.seq_r.clone(),
                                partner_seq: Some(item.pair.seq_f.clone()),
                            });
                        }
                    }
                });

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
                                    // Forward row
                                    ui.label(RichText::new(&it.name_f).strong().size(12.5));
                                    ui.vertical(|ui| {
                                        ui.label(RichText::new(&it.mut_tag).size(12.2));
                                        ui.label(RichText::new(&it.aa.label).size(11.3).color(muted));
                                    });
                                    ui.add(
                                        egui::Label::new(marked_seq_job(
                                            &p.seq_f,
                                            p.mut_idx_f,
                                            dark,
                                        ))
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

                                    // Reverse row
                                    ui.label(RichText::new(&it.name_r).strong().size(12.5));
                                    ui.label(RichText::new("反向互补").size(11.6).color(muted));
                                    ui.add(
                                        egui::Label::new(marked_seq_job(
                                            &p.seq_r,
                                            p.mut_idx_r,
                                            dark,
                                        ))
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

        actions
    }
}
