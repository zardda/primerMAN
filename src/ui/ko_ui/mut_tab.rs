use crate::bio::oligo_tools::calc_oligo_tm;
use crate::ko::mut_primer::{
    aa_info_by_1, aa_property_zh, choose_best_codon_for_aa, codon_aa1, codon_aa3, codons_for_aa1,
    sanitize_cds_input, translate_cds_1letter, MutItem, MutResult, TranscriptCdsPreview,
    TxSummary, ALL_AMINO_ACIDS,
};
use crate::model::iupac::{gc_percent, reverse_complement};
use crate::model::oligo::OligoTmParams;
use crate::model::primer::PrimerStrand;
use crate::ui::ko_ui::card_flow::{
    draw_canvas_toolbar, draw_dna_protein_comparison_panel, draw_dot_grid, draw_flow_card,
    draw_flow_edge, draw_primer_card_menu, CardCanvasState, DbPrimerOption, FlowAccent, FlowEdge,
    PrimerMenuAction,
};
use crate::ui::ko_ui::theme::{self, BAD_BG, BAD_FG, IGN_BG, IGN_FG, MK_BG, MK_FG, NAVY, OK_BG, OK_FG, WARN_BG, WARN_FG};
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
    LoadTranscriptPreview {
        id: String,
        tx: String,
    },
    LoadActiveSeqAsTranscript,
    RunMutate {
        gid: String,
        muts: String,
        tx: String,
    },
    RunMutateCustomCds {
        name: String,
        tx: String,
        cds: String,
        muts: String,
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
pub enum TxClickMode {
    PullPrimer,
    PickMutSite,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ManualPullDirection {
    Forward,
    RevComp,
    OverlapPair,
}

#[derive(Debug, Clone)]
pub struct ManualPulledPrimer {
    pub name: String,
    pub direction: String,
    pub strand: PrimerStrand,
    pub start_1based: usize,
    pub end_1based: usize,
    pub seq: String,
    pub mut_note: String,
    pub tm_thermo: f64,
    pub gc: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MutPickMode {
    AminoAcid,
    SingleBase,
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
    pub show_full_seq_diff: bool,
    pub canvas: CardCanvasState,

    // Direct Transcript DNA/Protein Viewer & Manual Primer Pulling state
    pub transcript_preview: Option<TranscriptCdsPreview>,
    pub show_custom_cds_box: bool,
    pub custom_cds_name: String,
    pub custom_cds_input: String,
    pub tx_page_codon: usize,
    pub tx_jump_buf: String,
    pub tx_show_comp: bool,
    pub tx_click_mode: TxClickMode,
    pub pull_start_1based: usize,
    pub pull_end_1based: usize,
    pub pull_anchor_waiting_end: bool,
    pub pull_dir: ManualPullDirection,
    pub selected_mut_pos: Option<usize>,
    pub selected_mut_base: char,
    pub mut_pick_mode: MutPickMode,
    pub aa_prop_filter: usize,
    pub selected_target_aa: char,
    pub selected_target_codon: String,
    pub manual_primers: Vec<ManualPulledPrimer>,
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
            show_full_seq_diff: false,
            canvas: CardCanvasState::default(),
            transcript_preview: None,
            show_custom_cds_box: false,
            custom_cds_name: "Custom_Transcript".to_string(),
            custom_cds_input: String::new(),
            tx_page_codon: 0,
            tx_jump_buf: String::new(),
            tx_show_comp: true,
            tx_click_mode: TxClickMode::PullPrimer,
            pull_start_1based: 1,
            pull_end_1based: 24,
            pull_anchor_waiting_end: false,
            pull_dir: ManualPullDirection::Forward,
            selected_mut_pos: None,
            selected_mut_base: 'G',
            mut_pick_mode: MutPickMode::AminoAcid,
            aa_prop_filter: 0,
            selected_target_aa: 'A',
            selected_target_codon: String::new(),
            manual_primers: Vec::new(),
        }
    }
}

const MUT_EXAMPLES: [(&str, &str, &str); 5] = [
    ("① 标准正链：FG2G33560 · 125C>G", "FG2G33560", "125C>G"),
    ("② 氨基酸突变：FG2G33560 · aa42>K", "FG2G33560", "aa42>K"),
    ("③ 简写识别WT：FG1G15140 · 250G", "FG1G15140", "250G"),
    ("④ 负链含内含子：FG1G00280 · 300C>T", "FG1G00280", "300C>T"),
    ("⑤ 多位点混合：FG2G33560 · 125C>G, aa100>A", "FG2G33560", "125C>G, aa100>A"),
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

fn comp_dna_char(b: u8) -> char {
    match b.to_ascii_uppercase() {
        b'A' => 'T',
        b'T' | b'U' => 'A',
        b'C' => 'G',
        b'G' => 'C',
        _ => 'N',
    }
}

fn marked_seq_job(seq: &str, idx1: usize, span_len: usize, dark: bool) -> LayoutJob {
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
    let span_end = (pos + span_len.max(1)).min(bytes.len());
    if pos > 0 {
        let prefix: String = bytes[..pos].iter().map(|b| b.to_ascii_lowercase() as char).collect();
        job.append(&prefix, 0.0, normal_fmt.clone());
    }
    if pos < span_end {
        let hi: String = bytes[pos..span_end]
            .iter()
            .map(|b| b.to_ascii_uppercase() as char)
            .collect();
        job.append(&hi, 0.0, hi_fmt);
    }
    if span_end < bytes.len() {
        let suffix: String = bytes[span_end..]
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
        self.transcript_preview = None;
        self.manual_primers.clear();
        self.selected_mut_pos = None;
        self.tx_page_codon = 0;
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

    pub fn set_transcript_preview(&mut self, preview: TranscriptCdsPreview) {
        let len = preview.cds_seq.len();
        self.tx_page_codon = 0;
        self.pull_start_1based = 1;
        self.pull_end_1based = 24.min(len.max(1));
        self.pull_anchor_waiting_end = false;
        if let Some(mp) = self.selected_mut_pos {
            if mp == 0 || mp > len {
                self.selected_mut_pos = None;
            }
        }
        self.transcript_preview = Some(preview);
    }

    pub fn load_custom_cds_preview(&mut self, name: String, raw_seq: &str) -> Result<String, String> {
        let clean = sanitize_cds_input(raw_seq);
        if clean.len() < 9 {
            return Err(format!(
                "序列过短（仅 {} bp 有效碱基），请粘贴至少 9 bp 的转录本 CDS 序列",
                clean.len()
            ));
        }
        let gname = if name.trim().is_empty() {
            "Custom_Transcript".to_string()
        } else {
            name.trim().to_string()
        };
        let tx_name = format!("{}_CDS", gname);
        let bytes = clean.as_bytes();
        let prot = translate_cds_1letter(bytes);
        let preview = TranscriptCdsPreview {
            gene: gname.clone(),
            tx: tx_name.clone(),
            chrom: "CustomCDS".to_string(),
            strand: "+".to_string(),
            start: 1,
            end: clean.len() as i64,
            cds_seq: clean.clone(),
            protein_1letter: prot.clone(),
            is_atg: bytes.starts_with(b"ATG"),
            mod3_ok: bytes.len() % 3 == 0,
            from_custom_cds: true,
        };
        self.set_transcript_preview(preview);
        self.custom_cds_name = gname.clone();
        self.custom_cds_input = clean.clone();
        Ok(format!(
            "已加载转录本 {}（{} bp · {} aa），可在下方对照页面直接点击碱基手动拉引物或自动生成点突变引物",
            tx_name,
            clean.len(),
            prot.len()
        ))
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
                ui.label(RichText::new("基因号 / 转录本 ID（输入后直接加载 DNA 与蛋白对照）").size(13.2).strong());
                ui.horizontal(|ui| {
                    let hint = sample_gene
                        .map(|s| format!("例如：{} 或 {}T1", s, s))
                        .unwrap_or_else(|| "例如：FG2G33560 或 FG2G33560T1".to_string());
                    let resp = ui.add(
                        egui::TextEdit::singleline(&mut state.gene_input)
                            .hint_text(hint)
                            .desired_width((ui.available_width() - 122.0).max(120.0))
                            .font(egui::FontId::monospace(14.0))
                            .margin(Margin::symmetric(10, 7)),
                    );
                    let enter_pressed =
                        resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                    if resp.lost_focus() || enter_pressed {
                        let g = state.gene_input.trim().to_string();
                        if !g.is_empty() && (g != state.last_loaded_gene || enter_pressed) {
                            state.last_loaded_gene = g.clone();
                            actions.push(MutAction::LoadTranscriptPreview {
                                id: g,
                                tx: String::new(),
                            });
                        }
                    }
                    if theme::mini_btn(ui, "🧬 加载转录本对照", dark).clicked() {
                        let g = state.gene_input.trim().to_string();
                        if !g.is_empty() {
                            state.last_loaded_gene = g.clone();
                            actions.push(MutAction::LoadTranscriptPreview {
                                id: g,
                                tx: state.selected_tx.clone(),
                            });
                        }
                    }
                });
            };

            let render_tx_col = |state: &mut MutTabState, ui: &mut egui::Ui, actions: &mut Vec<MutAction>| {
                ui.label(RichText::new("转录本（默认自动选最长 CDS，切换即时刷新对照）").size(13.2).strong());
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
                let prev_tx = state.selected_tx.clone();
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
                if state.selected_tx != prev_tx && !state.selected_tx.is_empty() {
                    let g = if !state.gene_input.trim().is_empty() {
                        state.gene_input.trim().to_string()
                    } else {
                        state.last_loaded_gene.clone()
                    };
                    if !g.is_empty() {
                        actions.push(MutAction::LoadTranscriptPreview {
                            id: g,
                            tx: state.selected_tx.clone(),
                        });
                    }
                }
            };

            if wide {
                ui.columns(2, |cols| {
                    render_gene_col(self, &mut cols[0], &mut actions);
                    render_tx_col(self, &mut cols[1], &mut actions);
                });
            } else {
                render_gene_col(self, ui, &mut actions);
                ui.add_space(6.0);
                render_tx_col(self, ui, &mut actions);
            }

            // Custom Transcript CDS direct paste / import bar
            ui.add_space(6.0);
            ui.horizontal_wrapped(|ui| {
                let arrow = if self.show_custom_cds_box { "▾" } else { "▸" };
                if ui
                    .selectable_label(
                        self.show_custom_cds_box,
                        RichText::new(format!("{} 📝 直接粘贴转录本 CDS 序列（无需基因组）", arrow))
                            .size(12.2)
                            .strong(),
                    )
                    .clicked()
                {
                    self.show_custom_cds_box = !self.show_custom_cds_box;
                }
                if theme::mini_btn(ui, "📥 从序列管理导入当前序列", dark).clicked() {
                    actions.push(MutAction::LoadActiveSeqAsTranscript);
                }
            });

            if self.show_custom_cds_box {
                ui.add_space(4.0);
                egui::Frame::new()
                    .fill(if dark {
                        Color32::from_rgb(24, 30, 40)
                    } else {
                        Color32::from_rgb(246, 249, 253)
                    })
                    .stroke(Stroke::new(1.0_f32, theme::border_color(dark)))
                    .corner_radius(CornerRadius::same(7))
                    .inner_margin(Margin::same(8))
                    .show(ui, |ui| {
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("转录本名称:").size(12.0).strong());
                            ui.add(
                                egui::TextEdit::singleline(&mut self.custom_cds_name)
                                    .desired_width(190.0)
                                    .font(FontId::monospace(12.5)),
                            );
                            if theme::mini_btn(ui, "🧬 解析并显示 DNA/蛋白对照", dark).clicked() {
                                let name = self.custom_cds_name.clone();
                                let raw = self.custom_cds_input.clone();
                                match self.load_custom_cds_preview(name, &raw) {
                                    Ok(msg) => self.status = msg,
                                    Err(err) => self.status = err,
                                }
                            }
                            if theme::mini_btn(ui, "载入示例 CDS", dark).clicked() {
                                let demo = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACATGAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTCGAGGGCGACACCCTGGTGAACCGCATCGAGCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTGGGGCACAAGCTGGAGTACAACTACAACAGCCACAACGTCTATATCATGGCCGACAAGCAGAAGAACGGCATCAAGGTGAACTTCAAGATCCGCCACAACATCGAGGACGGCAGCGTGCAGCTCGCCGACCACTACCAGCAGAACACCCCCATCGGCGACGGCCCCGTGCTGCTGCCCGACAACCACTACCTGAGCACCCAGTCCGCCCTGAGCAAAGACCCCAACGAGAAGCGCGATCACATGGTCCTGCTGGAGTTCGTGACCGCCGCCGGGATCACTCTCGGCATGGACGAGCTGTACAAGTAA";
                                self.custom_cds_name = "EGFP_CDS".to_string();
                                self.custom_cds_input = demo.to_string();
                                if let Ok(msg) = self.load_custom_cds_preview("EGFP_CDS".to_string(), demo) {
                                    self.status = msg;
                                }
                            }
                        });
                        ui.add_space(4.0);
                        ui.add_sized(
                            [ui.available_width(), 68.0],
                            egui::TextEdit::multiline(&mut self.custom_cds_input)
                                .hint_text("在此粘贴转录本 CDS 序列（支持纯 DNA/RNA 或 FASTA 格式，如 >MyGene\\nATGGTG...）")
                                .font(FontId::monospace(12.0)),
                        );
                    });
            }

            ui.add_space(10.0);
            ui.label(
                RichText::new("点突变位点（支持核苷酸 SNP 或直接输入氨基酸突变；也可在下方列表直接选氨基酸类型）")
                    .size(13.0)
                    .strong(),
            );
            let m_resp = ui.add_sized(
                [ui.available_width(), 36.0],
                egui::TextEdit::singleline(&mut self.muts_input)
                    .hint_text("例如：125C>G、125G 或氨基酸突变 p.Ala42Lys / A42K / Q50* / aa42>K（多个用逗号分隔）")
                    .font(egui::FontId::monospace(14.0))
                    .margin(Margin::symmetric(10, 8)),
            );

            let trigger_auto_mutate = |state: &MutTabState, actions: &mut Vec<MutAction>| {
                if let Some(prev) = &state.transcript_preview {
                    if prev.from_custom_cds
                        && (state.gene_input.trim().is_empty()
                            || state.gene_input.trim().eq_ignore_ascii_case(&prev.gene))
                    {
                        actions.push(MutAction::RunMutateCustomCds {
                            name: prev.gene.clone(),
                            tx: prev.tx.clone(),
                            cds: prev.cds_seq.clone(),
                            muts: state.muts_input.clone(),
                        });
                        return;
                    }
                }
                actions.push(MutAction::RunMutate {
                    gid: state.gene_input.clone(),
                    muts: state.muts_input.clone(),
                    tx: state.selected_tx.clone(),
                });
            };

            if m_resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)) && !self.busy {
                trigger_auto_mutate(self, &mut actions);
            }

            ui.add_space(6.0);
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new("输入例子（点击填入并预览转录本）：").size(12.0).color(muted).strong());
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
                        self.status = format!("已填入例子：{} · {}，正在加载转录本 DNA/蛋白对照…", g, m);
                        actions.push(MutAction::LoadTranscriptPreview {
                            id: g.to_string(),
                            tx: String::new(),
                        });
                    }
                }
            });

            ui.add_space(4.0);
            ui.label(
                RichText::new(
                    "输入基因/转录本号或粘贴 CDS 后即刻展示 DNA 与蛋白逐密码子对照：可直接点击序列手动拉引物，或点击「自动生成点突变引物」输出等长重叠引物卡片连线图。",
                )
                .size(12.0)
                .color(muted),
            );

            ui.add_space(10.0);
            let has_res = self.card.is_some();
            ui.horizontal_wrapped(|ui| {
                if theme::primary_btn(ui, "⚡ 自动生成点突变引物", !self.busy).clicked() {
                    trigger_auto_mutate(self, &mut actions);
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

        // Interactive Transcript DNA & Protein Alignment Viewer (Manual Primer Pulling + Auto Design)
        if self.transcript_preview.is_some() {
            ui.add_space(10.0);
            self.render_transcript_viewer(ui, dark, &mut actions);
        }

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
            if !item_tags.is_empty() {
                ui.horizontal_wrapped(|ui| {
                    ui.label(RichText::new("突变位点：").size(12.5).strong().color(muted));
                    for (si, (tag, aa_lbl)) in item_tags.iter().enumerate() {
                        let short_aa: String = aa_lbl.chars().take(18).collect();
                        let lbl = format!("#{} {} ({})", si + 1, tag, short_aa);
                        if ui.selectable_label(self.active_site_idx == si, lbl).clicked() {
                            self.active_site_idx = si;
                        }
                    }
                });
            }

            // Always show the prominent DNA & Protein Comparison Panel above the canvas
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

            self.render_card_flow(ctx, ui, db_primers, dark, &mut actions);
        }

        actions
    }

    fn render_card_flow(
        &mut self,
        _ctx: &egui::Context,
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
                                        egui::Label::new(marked_seq_job(&p.seq_r, p.mut_idx_r, p.mut_span_len, dark))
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
                                        egui::Label::new(marked_seq_job(&p.seq_f, p.mut_idx_f, p.mut_span_len, dark))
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
                });
            },
        );
    }

    fn render_transcript_viewer(
        &mut self,
        ui: &mut egui::Ui,
        dark: bool,
        actions: &mut Vec<MutAction>,
    ) {
        let Some(prev) = self.transcript_preview.clone() else {
            return;
        };
        let cds_bytes = prev.cds_seq.as_bytes();
        let cds_len = cds_bytes.len();
        if cds_len == 0 {
            return;
        }
        let total_codons = (cds_len + 2) / 3;
        let aa_len = prev.protein_1letter.chars().count();
        let muted = theme::muted_color(dark);

        // Clamp manual pull range to CDS bounds
        self.pull_start_1based = self.pull_start_1based.clamp(1, cds_len);
        self.pull_end_1based = self.pull_end_1based.clamp(self.pull_start_1based, cds_len);

        let codons_per_page: usize = 60; // 180 bp per page (3 rows × 20 codons)
        let max_page_codon = total_codons.saturating_sub(1) / codons_per_page * codons_per_page;
        if self.tx_page_codon > max_page_codon {
            self.tx_page_codon = max_page_codon;
        }
        let page_codon_start = self.tx_page_codon;
        let page_codon_end = (page_codon_start + codons_per_page).min(total_codons);
        let page_bp_start = page_codon_start * 3 + 1;
        let page_bp_end = (page_codon_end * 3).min(cds_len);

        theme::card_frame(dark).show(ui, |ui| {
            // 1. Header bar: Transcript summary + click mode + display toggles
            ui.horizontal_wrapped(|ui| {
                ui.label(
                    RichText::new("🧬 转录本 DNA & 蛋白逐密码子对照视图")
                        .size(14.5)
                        .strong()
                        .color(if dark { Color32::WHITE } else { NAVY }),
                );
                theme::chip(
                    ui,
                    &format!("{} · {}", prev.gene, prev.tx),
                    MK_BG,
                    MK_FG,
                );
                theme::chip(
                    ui,
                    &format!("CDS {} bp · 蛋白 {} aa", cds_len, aa_len),
                    OK_BG,
                    OK_FG,
                );
                if prev.from_custom_cds {
                    theme::chip(ui, "直接输入 CDS", IGN_BG, IGN_FG);
                } else {
                    theme::chip(
                        ui,
                        &format!("{}:{}-{} ({})", prev.chrom, prev.start, prev.end, prev.strand),
                        IGN_BG,
                        IGN_FG,
                    );
                }
                if !prev.is_atg {
                    theme::chip(ui, "非 ATG 起始", WARN_BG, WARN_FG);
                }
                if !prev.mod3_ok {
                    theme::chip(ui, "长度非 3 倍数", WARN_BG, WARN_FG);
                }

                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if theme::mini_btn(ui, "🧬 WT CDS→序列管理", dark).clicked() {
                        actions.push(MutAction::SendMutCdsToManager {
                            name: format!("{}_{}_WT_CDS", prev.gene, prev.tx),
                            seq: prev.cds_seq.clone(),
                            desc: format!("{} ({}) WT CDS ({} bp)", prev.gene, prev.tx, cds_len),
                        });
                    }
                    ui.checkbox(&mut self.tx_show_comp, "互补链 3'←5'");
                });
            });

            ui.add_space(6.0);

            // 2. Click mode & pagination controls
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new("点击序列行为：").size(12.0).color(muted).strong());
                ui.selectable_value(
                    &mut self.tx_click_mode,
                    TxClickMode::PullPrimer,
                    "✋ 手动拉引物（两次点击设起止）",
                );
                ui.selectable_value(
                    &mut self.tx_click_mode,
                    TxClickMode::PickMutSite,
                    "🎯 点击选点突变位点",
                );

                ui.separator();

                if ui.small_button("⏮").on_hover_text("首页").clicked() {
                    self.tx_page_codon = 0;
                }
                if ui.small_button("◀ 上页").clicked() {
                    self.tx_page_codon = self.tx_page_codon.saturating_sub(codons_per_page);
                }
                ui.label(
                    RichText::new(format!(
                        "aa {}–{} / {}  (bp {}–{})",
                        page_codon_start + 1,
                        page_codon_end,
                        total_codons,
                        page_bp_start,
                        page_bp_end
                    ))
                    .size(11.8)
                    .monospace()
                    .color(muted),
                );
                if ui.small_button("下页 ▶").clicked() {
                    self.tx_page_codon = (self.tx_page_codon + codons_per_page).min(max_page_codon);
                }
                if ui.small_button("⏭").on_hover_text("末页").clicked() {
                    self.tx_page_codon = max_page_codon;
                }

                ui.separator();
                ui.add(
                    egui::TextEdit::singleline(&mut self.tx_jump_buf)
                        .desired_width(64.0)
                        .hint_text("位置")
                        .font(FontId::monospace(11.5)),
                );
                if ui.small_button("跳 bp").clicked() {
                    if let Ok(bp) = self.tx_jump_buf.trim().parse::<usize>() {
                        let c = bp.saturating_sub(1) / 3;
                        self.tx_page_codon = (c / codons_per_page * codons_per_page).min(max_page_codon);
                    }
                }
                if ui.small_button("跳 aa").clicked() {
                    if let Ok(aa_pos) = self.tx_jump_buf.trim().parse::<usize>() {
                        let c = aa_pos.saturating_sub(1);
                        self.tx_page_codon = (c / codons_per_page * codons_per_page).min(max_page_codon);
                    }
                }
            });

            if self.tx_click_mode == TxClickMode::PullPrimer {
                let hint = if self.pull_anchor_waiting_end {
                    format!(
                        "已选起点 bp {}，请点击第二个碱基确定引物终点（当前默认范围 {}–{} bp，{} nt）",
                        self.pull_start_1based,
                        self.pull_start_1based,
                        self.pull_end_1based,
                        self.pull_end_1based.saturating_sub(self.pull_start_1based) + 1
                    )
                } else {
                    "提示：点击任意碱基开始拉取手动引物，再次点击另一碱基确定终止位点；也可以用下方微调按钮精准增减 5'/3' 碱基。".to_string()
                };
                ui.label(RichText::new(hint).size(11.5).color(muted));
            } else {
                ui.label(
                    RichText::new("提示：点击任意碱基设为点突变位点，下方将即时预览氨基酸改变并支持一键填入/自动生成点突变引物。")
                        .size(11.5)
                        .color(muted),
                );
            }

            ui.add_space(6.0);

            // 3. Codon-aligned interactive DNA / Complement / Protein rows (20 codons = 60 bp per row)
            let row_bg = if dark {
                Color32::from_rgb(18, 22, 29)
            } else {
                Color32::from_rgb(248, 250, 253)
            };
            let sel_bg = if dark {
                Color32::from_rgb(35, 78, 126)
            } else {
                Color32::from_rgb(207, 231, 255)
            };
            let mut_bg = if dark {
                Color32::from_rgb(168, 42, 42)
            } else {
                Color32::from_rgb(235, 68, 68)
            };

            egui::Frame::new()
                .fill(row_bg)
                .stroke(Stroke::new(1.0_f32, theme::border_color(dark)))
                .corner_radius(CornerRadius::same(8))
                .inner_margin(Margin::symmetric(10, 8))
                .show(ui, |ui| {
                    egui::ScrollArea::horizontal()
                        .id_salt(("tx_codon_viewer_scroll", &prev.gene, &prev.tx))
                        .auto_shrink([false, true])
                        .show(ui, |ui| {
                            let codons_per_row: usize = 20;
                            let mut row_c = page_codon_start;
                            while row_c < page_codon_end {
                                let row_end = (row_c + codons_per_row).min(page_codon_end);
                                let bp_lo = row_c * 3 + 1;
                                let bp_hi = (row_end * 3).min(cds_len);

                                ui.horizontal(|ui| {
                                    ui.spacing_mut().item_spacing = Vec2::new(4.0, 2.0);
                                    // Row coordinate gutter
                                    ui.vertical(|ui| {
                                        ui.set_min_width(66.0);
                                        ui.label(
                                            RichText::new(format!("aa {}", row_c + 1))
                                                .size(10.0)
                                                .monospace()
                                                .color(muted),
                                        );
                                        ui.label(
                                            RichText::new(format!("5' {:>4}", bp_lo))
                                                .size(10.5)
                                                .monospace()
                                                .strong()
                                                .color(if dark {
                                                    Color32::from_rgb(138, 184, 232)
                                                } else {
                                                    NAVY
                                                }),
                                        );
                                        if self.tx_show_comp {
                                            ui.label(
                                                RichText::new(format!("3' {:>4}", bp_hi))
                                                    .size(10.0)
                                                    .monospace()
                                                    .color(muted),
                                            );
                                        }
                                        ui.label(
                                            RichText::new("蛋白")
                                                .size(10.0)
                                                .color(muted),
                                        );
                                    });

                                    // Codon columns
                                    for c_idx in row_c..row_end {
                                        let c_bp0 = c_idx * 3;
                                        let c_bp_end = (c_bp0 + 3).min(cds_len);
                                        let codon_slice = &cds_bytes[c_bp0..c_bp_end];
                                        let codon_str = String::from_utf8_lossy(codon_slice);
                                        let aa1 = if codon_slice.len() == 3 {
                                            codon_aa1(&codon_str)
                                        } else {
                                            '?'
                                        };
                                        let aa3 = if codon_slice.len() == 3 {
                                            codon_aa3(&codon_str)
                                        } else {
                                            "..."
                                        };

                                        // Check if selected mutation is inside this codon
                                        let mut_in_codon = self.selected_mut_pos.and_then(|mp| {
                                            if mp >= c_bp0 + 1 && mp <= c_bp_end && codon_slice.len() == 3 {
                                                let mut mb = codon_slice.to_vec();
                                                mb[mp - (c_bp0 + 1)] = self.selected_mut_base as u8;
                                                let ms = String::from_utf8_lossy(&mb).into_owned();
                                                let maa1 = codon_aa1(&ms);
                                                let maa3 = codon_aa3(&ms);
                                                Some((mp, ms, maa1, maa3))
                                            } else {
                                                None
                                            }
                                        });

                                        ui.vertical(|ui| {
                                            ui.spacing_mut().item_spacing = Vec2::new(1.0, 1.5);
                                            // Codon ruler every 5 codons (or codon 1 or mutated)
                                            let ruler_txt = if mut_in_codon.is_some()
                                                || c_idx == 0
                                                || (c_idx + 1) % 5 == 0
                                            {
                                                format!("{:>3}", c_idx + 1)
                                            } else {
                                                "   ".to_string()
                                            };
                                            ui.label(
                                                RichText::new(ruler_txt)
                                                    .size(9.5)
                                                    .monospace()
                                                    .color(if mut_in_codon.is_some() {
                                                        Color32::from_rgb(235, 82, 82)
                                                    } else {
                                                        muted
                                                    }),
                                            );

                                            // 3 clickable DNA bases (5'->3')
                                            ui.horizontal(|ui| {
                                                ui.spacing_mut().item_spacing = Vec2::new(1.0, 0.0);
                                                for k in 0..codon_slice.len() {
                                                    let bp_1 = c_bp0 + k + 1;
                                                    let wt_ch = codon_slice[k] as char;
                                                    let is_mut = self.selected_mut_pos == Some(bp_1);
                                                    let in_pull = bp_1 >= self.pull_start_1based
                                                        && bp_1 <= self.pull_end_1based;
                                                    let cell_bg = if is_mut {
                                                        mut_bg
                                                    } else if in_pull {
                                                        sel_bg
                                                    } else {
                                                        Color32::TRANSPARENT
                                                    };
                                                    let cell_fg = if is_mut {
                                                        Color32::WHITE
                                                    } else if in_pull {
                                                        if dark {
                                                            Color32::WHITE
                                                        } else {
                                                            Color32::from_rgb(12, 46, 92)
                                                        }
                                                    } else {
                                                        match wt_ch {
                                                            'A' => if dark { Color32::from_rgb(118, 214, 134) } else { Color32::from_rgb(28, 128, 56) },
                                                            'T' => if dark { Color32::from_rgb(245, 136, 136) } else { Color32::from_rgb(186, 42, 42) },
                                                            'G' => if dark { Color32::from_rgb(240, 198, 102) } else { Color32::from_rgb(168, 108, 12) },
                                                            'C' => if dark { Color32::from_rgb(122, 184, 248) } else { Color32::from_rgb(26, 96, 186) },
                                                            _ => muted,
                                                        }
                                                    };
                                                    let (rect, resp) = ui.allocate_exact_size(
                                                        Vec2::new(12.5, 16.0),
                                                        Sense::click(),
                                                    );
                                                    let draw_bg = if resp.hovered() && !is_mut {
                                                        if dark {
                                                            Color32::from_rgb(56, 72, 92)
                                                        } else {
                                                            Color32::from_rgb(225, 236, 248)
                                                        }
                                                    } else {
                                                        cell_bg
                                                    };
                                                    if draw_bg != Color32::TRANSPARENT {
                                                        ui.painter().rect_filled(
                                                            rect,
                                                            CornerRadius::same(2),
                                                            draw_bg,
                                                        );
                                                    }
                                                    let disp_ch = if is_mut {
                                                        self.selected_mut_base
                                                    } else {
                                                        wt_ch
                                                    };
                                                    ui.painter().text(
                                                        rect.center(),
                                                        egui::Align2::CENTER_CENTER,
                                                        disp_ch.to_string(),
                                                        FontId::monospace(11.8),
                                                        cell_fg,
                                                    );
                                                    let tip = format!(
                                                        "CDS 第 {} 位：WT {} · 密码子 #{} ({} → {} / {})",
                                                        bp_1, wt_ch, c_idx + 1, codon_str, aa3, aa1
                                                    );
                                                    if resp.on_hover_text(tip).clicked() {
                                                        match self.tx_click_mode {
                                                            TxClickMode::PullPrimer => {
                                                                if !self.pull_anchor_waiting_end {
                                                                    self.pull_start_1based = bp_1;
                                                                    self.pull_end_1based = (bp_1 + 23).min(cds_len);
                                                                    self.pull_anchor_waiting_end = true;
                                                                } else {
                                                                    let a = self.pull_start_1based;
                                                                    self.pull_start_1based = a.min(bp_1);
                                                                    self.pull_end_1based = a.max(bp_1);
                                                                    self.pull_anchor_waiting_end = false;
                                                                }
                                                            }
                                                            TxClickMode::PickMutSite => {
                                                                self.selected_mut_pos = Some(bp_1);
                                                                if self.selected_mut_base == wt_ch {
                                                                    self.selected_mut_base = match wt_ch {
                                                                        'A' => 'G',
                                                                        'G' => 'A',
                                                                        'C' => 'T',
                                                                        _ => 'C',
                                                                    };
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            });

                                            // Optional complement strand (3'<-5')
                                            if self.tx_show_comp {
                                                let comp_s: String = codon_slice
                                                    .iter()
                                                    .map(|&b| comp_dna_char(b))
                                                    .collect();
                                                ui.label(
                                                    RichText::new(comp_s)
                                                        .size(10.5)
                                                        .monospace()
                                                        .color(muted),
                                                );
                                            }

                                            // Protein label under codon
                                            let (aa_txt, aa_col) = if let Some((_, _, maa1, maa3)) = &mut_in_codon {
                                                let col = if *maa1 == aa1 {
                                                    if dark {
                                                        Color32::from_rgb(130, 210, 150)
                                                    } else {
                                                        OK_FG
                                                    }
                                                } else {
                                                    Color32::from_rgb(235, 78, 78)
                                                };
                                                let lbl = if *maa1 == aa1 {
                                                    format!("{}=", aa3)
                                                } else {
                                                    format!("{}→{}", aa1, maa3)
                                                };
                                                (lbl, col)
                                            } else {
                                                let col = if aa1 == 'M' {
                                                    if dark {
                                                        Color32::from_rgb(112, 224, 146)
                                                    } else {
                                                        OK_FG
                                                    }
                                                } else if aa1 == '*' {
                                                    Color32::from_rgb(225, 76, 76)
                                                } else if dark {
                                                    Color32::from_rgb(198, 214, 232)
                                                } else {
                                                    Color32::from_rgb(44, 62, 82)
                                                };
                                                (format!("{}", aa3), col)
                                            };
                                            ui.label(
                                                RichText::new(aa_txt)
                                                    .size(10.5)
                                                    .monospace()
                                                    .strong()
                                                    .color(aa_col),
                                            )
                                            .on_hover_text(format!(
                                                "密码子 #{} ({})：{} ({}) · {}",
                                                c_idx + 1,
                                                codon_str,
                                                aa3,
                                                aa1,
                                                aa_property_zh(aa1)
                                            ));
                                        });
                                    }
                                });
                                ui.add_space(6.0);
                                row_c = row_end;
                            }
                        });
                });

            ui.add_space(8.0);

            // 4. Synchronized Manual Primer Pulling & Point-Mutation Quick Controls
            let panel_bg = if dark {
                Color32::from_rgb(24, 30, 40)
            } else {
                Color32::from_rgb(244, 248, 253)
            };

            // 4A. Manual Primer Pulling Bar
            egui::Frame::new()
                .fill(panel_bg)
                .stroke(Stroke::new(1.0_f32, theme::border_color(dark)))
                .corner_radius(CornerRadius::same(8))
                .inner_margin(Margin::symmetric(10, 8))
                .show(ui, |ui| {
                    ui.horizontal_wrapped(|ui| {
                        ui.label(
                            RichText::new("✋ 手动拉引物工作台")
                                .size(12.8)
                                .strong()
                                .color(if dark { Color32::WHITE } else { NAVY }),
                        );
                        ui.label(RichText::new("起始 bp:").size(11.5).color(muted));
                        ui.add(
                            egui::DragValue::new(&mut self.pull_start_1based)
                                .range(1..=cds_len)
                                .speed(1.0),
                        );
                        ui.label(RichText::new("终止 bp:").size(11.5).color(muted));
                        ui.add(
                            egui::DragValue::new(&mut self.pull_end_1based)
                                .range(1..=cds_len)
                                .speed(1.0),
                        );
                        if self.pull_end_1based < self.pull_start_1based {
                            self.pull_end_1based = self.pull_start_1based;
                        }

                        // Quick 5'/3' nudge buttons
                        if ui.small_button("5' -1").clicked() {
                            self.pull_start_1based = self.pull_start_1based.saturating_sub(1).max(1);
                        }
                        if ui.small_button("5' +1").clicked() && self.pull_start_1based < self.pull_end_1based {
                            self.pull_start_1based += 1;
                        }
                        if ui.small_button("3' -1").clicked() && self.pull_end_1based > self.pull_start_1based {
                            self.pull_end_1based -= 1;
                        }
                        if ui.small_button("3' +1").clicked() {
                            self.pull_end_1based = (self.pull_end_1based + 1).min(cds_len);
                        }

                        ui.separator();
                        ui.selectable_value(
                            &mut self.pull_dir,
                            ManualPullDirection::Forward,
                            "正向 (5'→3')",
                        );
                        ui.selectable_value(
                            &mut self.pull_dir,
                            ManualPullDirection::RevComp,
                            "反向互补 (5'→3')",
                        );
                        ui.selectable_value(
                            &mut self.pull_dir,
                            ManualPullDirection::OverlapPair,
                            "等长重叠一对 (F+R)",
                        );
                    });

                    // Build pulled sequence (automatically incorporates selected point mutation if inside range)
                    let mut raw_slice: Vec<u8> =
                        cds_bytes[self.pull_start_1based - 1..self.pull_end_1based].to_vec();
                    let mut mut_note = String::new();
                    if let Some(mp) = self.selected_mut_pos {
                        if mp >= self.pull_start_1based && mp <= self.pull_end_1based {
                            let wt_ch = cds_bytes[mp - 1] as char;
                            if self.selected_mut_base != wt_ch {
                                raw_slice[mp - self.pull_start_1based] = self.selected_mut_base as u8;
                                mut_note = format!("含点突变 {}{}>{}", mp, wt_ch, self.selected_mut_base);
                            }
                        }
                    }
                    let sense_seq = String::from_utf8_lossy(&raw_slice).into_owned();
                    let rc_seq = reverse_complement(&sense_seq);
                    let primary_seq = match self.pull_dir {
                        ManualPullDirection::Forward | ManualPullDirection::OverlapPair => sense_seq.clone(),
                        ManualPullDirection::RevComp => rc_seq.clone(),
                    };
                    let tm_res = calc_oligo_tm(&primary_seq, &OligoTmParams::default());
                    let gc = gc_percent(&primary_seq);
                    let end3: String = primary_seq
                        .chars()
                        .rev()
                        .take(3)
                        .collect::<Vec<_>>()
                        .into_iter()
                        .rev()
                        .collect();

                    ui.add_space(4.0);
                    ui.horizontal_wrapped(|ui| {
                        let lbl_prefix = match self.pull_dir {
                            ManualPullDirection::Forward => "正向 5'→3':",
                            ManualPullDirection::RevComp => "反向 5'→3':",
                            ManualPullDirection::OverlapPair => "正向 F 5'→3':",
                        };
                        ui.label(RichText::new(lbl_prefix).size(11.5).strong().color(muted));
                        ui.add(
                            egui::Label::new(
                                RichText::new(&primary_seq)
                                    .monospace()
                                    .size(12.2)
                                    .strong()
                                    .color(if dark { Color32::WHITE } else { NAVY }),
                            )
                            .selectable(true),
                        );
                    });
                    if self.pull_dir == ManualPullDirection::OverlapPair {
                        ui.horizontal_wrapped(|ui| {
                            ui.label(RichText::new("反向 R 5'→3':").size(11.5).strong().color(muted));
                            ui.add(
                                egui::Label::new(
                                    RichText::new(&rc_seq)
                                        .monospace()
                                        .size(12.2)
                                        .color(if dark { theme::TEXT_DARK } else { Color32::from_rgb(35, 52, 72) }),
                                )
                                .selectable(true),
                            );
                        });
                    }

                    ui.add_space(3.0);
                    ui.horizontal_wrapped(|ui| {
                        theme::chip(
                            ui,
                            &format!("长度 {} nt", primary_seq.len()),
                            OK_BG,
                            OK_FG,
                        );
                        theme::chip(
                            ui,
                            &format!("Tm {:.1}°C", tm_res.thermo_tm),
                            MK_BG,
                            MK_FG,
                        );
                        theme::chip(
                            ui,
                            &format!("GC {:.1}%", gc),
                            IGN_BG,
                            IGN_FG,
                        );
                        theme::chip(
                            ui,
                            &format!("3'端: {}", end3),
                            if end3.ends_with('G') || end3.ends_with('C') {
                                OK_BG
                            } else {
                                WARN_BG
                            },
                            if end3.ends_with('G') || end3.ends_with('C') {
                                OK_FG
                            } else {
                                WARN_FG
                            },
                        );
                        if !mut_note.is_empty() {
                            theme::chip(ui, &mut_note, BAD_BG, BAD_FG);
                        }

                        ui.separator();
                        if theme::mini_btn(ui, "➕ 添加到手动引物列表", dark).clicked() {
                            let s1 = self.pull_start_1based;
                            let e1 = self.pull_end_1based;
                            match self.pull_dir {
                                ManualPullDirection::Forward => {
                                    self.manual_primers.push(ManualPulledPrimer {
                                        name: format!("{}_M{}_{}F", prev.gene, s1, e1),
                                        direction: "正向 F".to_string(),
                                        strand: PrimerStrand::Sense,
                                        start_1based: s1,
                                        end_1based: e1,
                                        seq: sense_seq.clone(),
                                        mut_note: mut_note.clone(),
                                        tm_thermo: tm_res.thermo_tm,
                                        gc,
                                    });
                                }
                                ManualPullDirection::RevComp => {
                                    self.manual_primers.push(ManualPulledPrimer {
                                        name: format!("{}_M{}_{}R", prev.gene, s1, e1),
                                        direction: "反向 R".to_string(),
                                        strand: PrimerStrand::AntiSense,
                                        start_1based: s1,
                                        end_1based: e1,
                                        seq: rc_seq.clone(),
                                        mut_note: mut_note.clone(),
                                        tm_thermo: tm_res.thermo_tm,
                                        gc,
                                    });
                                }
                                ManualPullDirection::OverlapPair => {
                                    let tm_r = calc_oligo_tm(&rc_seq, &OligoTmParams::default()).thermo_tm;
                                    self.manual_primers.push(ManualPulledPrimer {
                                        name: format!("{}_M{}_{}F", prev.gene, s1, e1),
                                        direction: "重叠 F".to_string(),
                                        strand: PrimerStrand::Sense,
                                        start_1based: s1,
                                        end_1based: e1,
                                        seq: sense_seq.clone(),
                                        mut_note: mut_note.clone(),
                                        tm_thermo: tm_res.thermo_tm,
                                        gc,
                                    });
                                    self.manual_primers.push(ManualPulledPrimer {
                                        name: format!("{}_M{}_{}R", prev.gene, s1, e1),
                                        direction: "重叠 R".to_string(),
                                        strand: PrimerStrand::AntiSense,
                                        start_1based: s1,
                                        end_1based: e1,
                                        seq: rc_seq.clone(),
                                        mut_note: mut_note.clone(),
                                        tm_thermo: tm_r,
                                        gc,
                                    });
                                }
                            }
                            self.status = format!(
                                "已手动拉取 {}–{} bp 引物（当前列表共 {} 条）",
                                s1,
                                e1,
                                self.manual_primers.len()
                            );
                        }
                        if theme::mini_btn(ui, "📥 直接入引物库", dark).clicked() {
                            let s1 = self.pull_start_1based;
                            let e1 = self.pull_end_1based;
                            let batch = match self.pull_dir {
                                ManualPullDirection::Forward => {
                                    vec![(format!("{}_M{}_{}F", prev.gene, s1, e1), sense_seq.clone())]
                                }
                                ManualPullDirection::RevComp => {
                                    vec![(format!("{}_M{}_{}R", prev.gene, s1, e1), rc_seq.clone())]
                                }
                                ManualPullDirection::OverlapPair => vec![
                                    (format!("{}_M{}_{}F", prev.gene, s1, e1), sense_seq.clone()),
                                    (format!("{}_M{}_{}R", prev.gene, s1, e1), rc_seq.clone()),
                                ],
                            };
                            actions.push(MutAction::SendToDatabase {
                                gene: prev.gene.clone(),
                                primers: batch,
                            });
                        }
                        if theme::mini_btn(ui, "✏️ 命名入库…", dark)
                            .on_hover_text("自定义引物名称并存入引物库 (Primer DB)")
                            .clicked()
                        {
                            let s1 = self.pull_start_1based;
                            let e1 = self.pull_end_1based;
                            let (def_name, strand, seq) = match self.pull_dir {
                                ManualPullDirection::Forward => (
                                    format!("{}_M{}_{}F", prev.gene, s1, e1),
                                    PrimerStrand::Sense,
                                    sense_seq.clone(),
                                ),
                                ManualPullDirection::RevComp => (
                                    format!("{}_M{}_{}R", prev.gene, s1, e1),
                                    PrimerStrand::AntiSense,
                                    rc_seq.clone(),
                                ),
                                ManualPullDirection::OverlapPair => (
                                    format!("{}_M{}_{}F", prev.gene, s1, e1),
                                    PrimerStrand::Sense,
                                    sense_seq.clone(),
                                ),
                            };
                            actions.push(MutAction::PrimerMenu(
                                PrimerMenuAction::SaveToPrimerDbCustom {
                                    name: def_name,
                                    strand,
                                    seq,
                                    notes: format!(
                                        "Manual {} ({}–{} bp) {}",
                                        prev.tx, s1, e1, mut_note
                                    ),
                                },
                            ));
                        }
                        if theme::mini_btn(ui, "📋 复制", dark).clicked() {
                            let clip = if self.pull_dir == ManualPullDirection::OverlapPair {
                                format!("{}\n{}", sense_seq, rc_seq)
                            } else {
                                primary_seq.clone()
                            };
                            actions.push(MutAction::CopyText(
                                clip,
                                format!("已复制手动拉取引物 ({}–{} bp)", self.pull_start_1based, self.pull_end_1based),
                            ));
                        }
                    });
                });

            ui.add_space(6.0);

            // 4B. Point-Mutation Quick Picker & 1-Click Auto-Generate
            egui::Frame::new()
                .fill(panel_bg)
                .stroke(Stroke::new(1.0_f32, theme::border_color(dark)))
                .corner_radius(CornerRadius::same(8))
                .inner_margin(Margin::symmetric(10, 8))
                .show(ui, |ui| {
                    ui.horizontal_wrapped(|ui| {
                        ui.label(
                            RichText::new("🎯 选中点突变位点 & 自动生成")
                                .size(12.8)
                                .strong()
                                .color(if dark { Color32::WHITE } else { NAVY }),
                        );
                        ui.selectable_value(
                            &mut self.mut_pick_mode,
                            MutPickMode::AminoAcid,
                            "🧬 按氨基酸突变（列表选择）",
                        );
                        ui.selectable_value(
                            &mut self.mut_pick_mode,
                            MutPickMode::SingleBase,
                            "🔤 按单个碱基 (A/C/G/T)",
                        );
                        if self.mut_pick_mode == MutPickMode::AminoAcid && total_codons > 0 {
                            let mut cur_codon_1 = self
                                .selected_mut_pos
                                .map(|p| ((p.saturating_sub(1)) / 3 + 1).clamp(1, total_codons))
                                .unwrap_or(1);
                            ui.separator();
                            ui.label(RichText::new("氨基酸位点 #").size(11.4).color(muted));
                            if ui
                                .add(egui::DragValue::new(&mut cur_codon_1).range(1..=total_codons))
                                .changed()
                            {
                                self.selected_mut_pos = Some((cur_codon_1 - 1) * 3 + 1);
                                self.selected_target_codon.clear();
                            }
                        }
                    });

                    ui.add_space(4.0);
                    match self.mut_pick_mode {
                        MutPickMode::AminoAcid => {
                            let mp = self
                                .selected_mut_pos
                                .filter(|&p| p >= 1 && p <= cds_len)
                                .unwrap_or(1);
                            let c_idx = ((mp - 1) / 3).min(total_codons.saturating_sub(1));
                            let codon_pos = c_idx + 1;
                            let c_start = c_idx * 3;
                            if c_start + 3 <= cds_len {
                                let wt_c = String::from_utf8_lossy(&cds_bytes[c_start..c_start + 3])
                                    .to_ascii_uppercase();
                                let wt_aa1 = codon_aa1(&wt_c);
                                let wt_aa3 = codon_aa3(&wt_c);
                                let wt_zh = aa_info_by_1(wt_aa1).map(|x| x.2).unwrap_or("未知");
                                let wt_prop = aa_property_zh(wt_aa1);

                                // Category filter pills
                                let cats: [(usize, &str, &str); 6] = [
                                    (0, "全部", ""),
                                    (1, "疏水/非极性", "疏水/非极性"),
                                    (2, "极性不带电", "极性不带电"),
                                    (3, "碱性(正电)", "碱性(正电)"),
                                    (4, "酸性(负电)", "酸性(负电)"),
                                    (5, "终止密码子", "终止密码子"),
                                ];
                                ui.horizontal_wrapped(|ui| {
                                    theme::chip(
                                        ui,
                                        &format!(
                                            "当前 #{}: {} ({} · {}) · {} [{}]",
                                            codon_pos, wt_aa3, wt_aa1, wt_zh, wt_c, wt_prop
                                        ),
                                        OK_BG,
                                        OK_FG,
                                    );
                                    ui.label(RichText::new("筛选类型:").size(11.2).color(muted));
                                    for (cid, label, _) in cats {
                                        if ui
                                            .selectable_label(self.aa_prop_filter == cid, label)
                                            .clicked()
                                        {
                                            self.aa_prop_filter = cid;
                                            self.selected_target_codon.clear();
                                        }
                                    }
                                });

                                let prop_name = cats[self.aa_prop_filter.min(5)].2;
                                let filtered_aas: Vec<(char, &'static str, &'static str, &'static str)> =
                                    ALL_AMINO_ACIDS
                                        .iter()
                                        .copied()
                                        .filter(|&(a1, _, _, prop)| {
                                            a1 != wt_aa1 && (prop_name.is_empty() || prop == prop_name)
                                        })
                                        .collect();

                                if !filtered_aas.iter().any(|x| x.0 == self.selected_target_aa) {
                                    if let Some(first) = filtered_aas.first() {
                                        self.selected_target_aa = first.0;
                                        self.selected_target_codon.clear();
                                    }
                                }

                                let tgt_info = aa_info_by_1(self.selected_target_aa)
                                    .unwrap_or(('A', "Ala", "丙氨酸", "疏水/非极性"));
                                let best_pair = choose_best_codon_for_aa(&wt_c, tgt_info.0);
                                let syn_codons = codons_for_aa1(tgt_info.0);
                                let chosen_codon = if !self.selected_target_codon.is_empty()
                                    && syn_codons.contains(&self.selected_target_codon.as_str())
                                {
                                    self.selected_target_codon.clone()
                                } else {
                                    best_pair
                                        .map(|(c, _)| c.to_string())
                                        .unwrap_or_else(|| wt_c.clone())
                                };
                                let wb = wt_c.as_bytes();
                                let cb = chosen_codon.as_bytes();
                                let n_changes = (0..3).filter(|&i| wb[i] != cb[i]).count();

                                ui.horizontal_wrapped(|ui| {
                                    ui.label(RichText::new("目标氨基酸:").size(11.5).color(muted));
                                    let sel_lbl = format!(
                                        "{} ({}) · {} [{}] · {} ({}bp)",
                                        tgt_info.1,
                                        tgt_info.0,
                                        tgt_info.2,
                                        tgt_info.3,
                                        chosen_codon,
                                        n_changes
                                    );
                                    egui::ComboBox::from_id_salt("mut_target_aa_cb")
                                        .selected_text(sel_lbl)
                                        .width(280.0)
                                        .show_ui(ui, |ui| {
                                            for &(a1, a3, zh_n, prop) in &filtered_aas {
                                                let hint_c = choose_best_codon_for_aa(&wt_c, a1)
                                                    .map(|(c, d)| format!("{} ({}bp)", c, d))
                                                    .unwrap_or_default();
                                                let lbl = format!(
                                                    "{} ({}) · {} [{}] — {}",
                                                    a3, a1, zh_n, prop, hint_c
                                                );
                                                if ui
                                                    .selectable_value(
                                                        &mut self.selected_target_aa,
                                                        a1,
                                                        lbl,
                                                    )
                                                    .clicked()
                                                {
                                                    self.selected_target_codon.clear();
                                                }
                                            }
                                        });

                                    ui.label(RichText::new("密码子:").size(11.5).color(muted));
                                    egui::ComboBox::from_id_salt("mut_target_codon_cb")
                                        .selected_text(format!("{} ({}bp)", chosen_codon, n_changes))
                                        .width(120.0)
                                        .show_ui(ui, |ui| {
                                            for &c in syn_codons {
                                                let c_b = c.as_bytes();
                                                let hd = (0..3).filter(|&i| wb[i] != c_b[i]).count();
                                                let tag = if best_pair.map(|(bc, _)| bc) == Some(c) {
                                                    format!("{} ★ ({}bp)", c, hd)
                                                } else {
                                                    format!("{} ({}bp)", c, hd)
                                                };
                                                if ui
                                                    .selectable_label(chosen_codon == c, tag)
                                                    .clicked()
                                                {
                                                    self.selected_target_codon = c.to_string();
                                                }
                                            }
                                        });

                                    ui.label(
                                        RichText::new(format!(
                                            "p.{}{}{} ({}→{} · {} bp) [{}→{}]",
                                            wt_aa3,
                                            codon_pos,
                                            tgt_info.1,
                                            wt_c,
                                            chosen_codon,
                                            n_changes,
                                            wt_prop,
                                            tgt_info.3
                                        ))
                                        .size(11.5)
                                        .strong()
                                        .color(if dark {
                                            Color32::from_rgb(248, 194, 130)
                                        } else {
                                            Color32::from_rgb(156, 74, 14)
                                        }),
                                    );

                                    let mut_tag = format!(
                                        "p.{}{}{}({})",
                                        wt_aa3, codon_pos, tgt_info.1, chosen_codon
                                    );
                                    if theme::mini_btn(ui, "➕ 填入位点框", dark).clicked() {
                                        if self.muts_input.trim().is_empty() {
                                            self.muts_input = mut_tag.clone();
                                        } else if !self.muts_input.contains(&mut_tag) {
                                            self.muts_input =
                                                format!("{}, {}", self.muts_input.trim(), mut_tag);
                                        }
                                    }
                                    if theme::mini_btn(ui, "⚡ 一键自动生成引物", dark).clicked()
                                        && !self.busy
                                    {
                                        self.muts_input = mut_tag.clone();
                                        if prev.from_custom_cds {
                                            actions.push(MutAction::RunMutateCustomCds {
                                                name: prev.gene.clone(),
                                                tx: prev.tx.clone(),
                                                cds: prev.cds_seq.clone(),
                                                muts: mut_tag,
                                            });
                                        } else {
                                            actions.push(MutAction::RunMutate {
                                                gid: prev.gene.clone(),
                                                muts: mut_tag,
                                                tx: prev.tx.clone(),
                                            });
                                        }
                                    }
                                });
                            }
                        }
                        MutPickMode::SingleBase => {
                            ui.horizontal_wrapped(|ui| {
                                if let Some(mp) =
                                    self.selected_mut_pos.filter(|&p| p >= 1 && p <= cds_len)
                                {
                                    let wt_ch = cds_bytes[mp - 1] as char;
                                    let c_idx = (mp - 1) / 3;
                                    let c_off = (mp - 1) % 3;
                                    let c_start = c_idx * 3;
                                    let mut aa_preview = String::new();
                                    if c_start + 3 <= cds_len {
                                        let wt_c =
                                            String::from_utf8_lossy(&cds_bytes[c_start..c_start + 3])
                                                .into_owned();
                                        let mut mb = cds_bytes[c_start..c_start + 3].to_vec();
                                        mb[c_off] = self.selected_mut_base as u8;
                                        let mut_c = String::from_utf8_lossy(&mb).into_owned();
                                        let waa3 = codon_aa3(&wt_c);
                                        let maa3 = codon_aa3(&mut_c);
                                        let waa1 = codon_aa1(&wt_c);
                                        let maa1 = codon_aa1(&mut_c);
                                        aa_preview = format!(
                                            "aa #{} : {} ({}) → {} ({}) [{}→{}]",
                                            c_idx + 1,
                                            waa3,
                                            wt_c,
                                            maa3,
                                            mut_c,
                                            aa_property_zh(waa1),
                                            aa_property_zh(maa1)
                                        );
                                    }

                                    theme::chip(
                                        ui,
                                        &format!("c.{}{}>{}", mp, wt_ch, self.selected_mut_base),
                                        BAD_BG,
                                        BAD_FG,
                                    );
                                    ui.label(RichText::new("突变为:").size(11.5).color(muted));
                                    for b in ['A', 'C', 'G', 'T'] {
                                        let enabled = b != wt_ch;
                                        let selected = self.selected_mut_base == b;
                                        ui.add_enabled_ui(enabled, |ui| {
                                            if ui
                                                .selectable_label(
                                                    selected,
                                                    RichText::new(b.to_string()).monospace().strong(),
                                                )
                                                .clicked()
                                            {
                                                self.selected_mut_base = b;
                                            }
                                        });
                                    }
                                    if !aa_preview.is_empty() {
                                        ui.label(RichText::new(aa_preview).size(11.5).strong().color(
                                            if dark {
                                                Color32::from_rgb(248, 194, 130)
                                            } else {
                                                Color32::from_rgb(156, 74, 14)
                                            },
                                        ));
                                    }

                                    let mut_tag =
                                        format!("{}{}>{}", mp, wt_ch, self.selected_mut_base);
                                    if theme::mini_btn(ui, "➕ 填入位点框", dark).clicked() {
                                        if self.muts_input.trim().is_empty() {
                                            self.muts_input = mut_tag.clone();
                                        } else if !self.muts_input.contains(&mut_tag) {
                                            self.muts_input = format!(
                                                "{}, {}",
                                                self.muts_input.trim(),
                                                mut_tag
                                            );
                                        }
                                    }
                                    if theme::mini_btn(ui, "⚡ 一键自动生成引物", dark).clicked()
                                        && !self.busy
                                    {
                                        self.muts_input = mut_tag.clone();
                                        if prev.from_custom_cds {
                                            actions.push(MutAction::RunMutateCustomCds {
                                                name: prev.gene.clone(),
                                                tx: prev.tx.clone(),
                                                cds: prev.cds_seq.clone(),
                                                muts: mut_tag,
                                            });
                                        } else {
                                            actions.push(MutAction::RunMutate {
                                                gid: prev.gene.clone(),
                                                muts: mut_tag,
                                                tx: prev.tx.clone(),
                                            });
                                        }
                                    }
                                } else {
                                    ui.label(
                                        RichText::new("切换到「🎯 点击选点突变位点」并在上方序列点击任意碱基，即可实时对照密码子/氨基酸变化并一键自动生成引物。")
                                            .size(11.5)
                                            .color(muted),
                                    );
                                }
                            });
                        }
                    }
                });

            // 5. Manually Pulled Primers List (with Primer DB Action Menus)
            if !self.manual_primers.is_empty() {
                ui.add_space(8.0);
                ui.horizontal_wrapped(|ui| {
                    ui.label(
                        RichText::new(format!(
                            "📋 已手动拉取引物 ({} 条，支持引物库同款菜单操作)",
                            self.manual_primers.len()
                        ))
                        .size(12.5)
                        .strong(),
                    );
                    if theme::mini_btn(ui, "📥 全部导入引物库", dark).clicked() {
                        let batch = self
                            .manual_primers
                            .iter()
                            .map(|mp| (mp.name.clone(), mp.seq.clone()))
                            .collect();
                        actions.push(MutAction::SendToDatabase {
                            gene: prev.gene.clone(),
                            primers: batch,
                        });
                    }
                    if theme::mini_btn(ui, "📋 复制全部(TSV)", dark).clicked() {
                        let mut lines = vec!["Name\tDirection\tRange_bp\tSequence_5to3\tLen\tTm_C\tGC_pct\tNote".to_string()];
                        for mp in &self.manual_primers {
                            lines.push(format!(
                                "{}\t{}\t{}-{}\t{}\t{}\t{:.1}\t{:.1}\t{}",
                                mp.name,
                                mp.direction,
                                mp.start_1based,
                                mp.end_1based,
                                mp.seq,
                                mp.seq.len(),
                                mp.tm_thermo,
                                mp.gc,
                                mp.mut_note
                            ));
                        }
                        actions.push(MutAction::CopyText(
                            lines.join("\n"),
                            format!("已复制 {} 条手动拉取引物表(TSV)", self.manual_primers.len()),
                        ));
                    }
                    if theme::mini_btn(ui, "清空列表", dark).clicked() {
                        self.manual_primers.clear();
                    }
                });

                ui.add_space(4.0);
                let mut remove_idx: Option<usize> = None;
                let mut menu_actions = Vec::new();
                for (mi, mp) in self.manual_primers.iter().enumerate() {
                    egui::Frame::new()
                        .fill(row_bg)
                        .stroke(Stroke::new(1.0_f32, theme::border_color(dark)))
                        .corner_radius(CornerRadius::same(6))
                        .inner_margin(Margin::symmetric(8, 5))
                        .show(ui, |ui| {
                            ui.horizontal_wrapped(|ui| {
                                ui.label(RichText::new(&mp.name).strong().size(11.8));
                                theme::chip(ui, &mp.direction, MK_BG, MK_FG);
                                ui.label(
                                    RichText::new(format!(
                                        "{}–{} bp · {} nt · Tm {:.1}°C · GC {:.1}%",
                                        mp.start_1based,
                                        mp.end_1based,
                                        mp.seq.len(),
                                        mp.tm_thermo,
                                        mp.gc
                                    ))
                                    .size(11.0)
                                    .color(muted),
                                );
                                if !mp.mut_note.is_empty() {
                                    theme::chip(ui, &mp.mut_note, BAD_BG, BAD_FG);
                                }
                                ui.add(
                                    egui::Label::new(RichText::new(&mp.seq).monospace().size(11.5))
                                        .selectable(true),
                                );
                                ui.push_id(("manual_primer_menu", mi), |ui| {
                                    draw_primer_card_menu(
                                        ui,
                                        &mp.name,
                                        &mp.seq,
                                        None,
                                        mp.strand,
                                        None,
                                        &format!(
                                            "Manual {} ({}–{} bp) {}",
                                            prev.tx, mp.start_1based, mp.end_1based, mp.mut_note
                                        ),
                                        dark,
                                        &mut menu_actions,
                                    );
                                });
                                if ui.small_button("✕").on_hover_text("移出列表").clicked() {
                                    remove_idx = Some(mi);
                                }
                            });
                        });
                    ui.add_space(3.0);
                }
                if let Some(ri) = remove_idx {
                    if ri < self.manual_primers.len() {
                        self.manual_primers.remove(ri);
                    }
                }
                for ma in menu_actions {
                    actions.push(MutAction::PrimerMenu(ma));
                }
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


