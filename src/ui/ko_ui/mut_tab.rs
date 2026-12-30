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
    draw_flow_edge_with_ports, draw_primer_card_menu, CardCanvasState, DbPrimerOption, FlowAccent,
    FlowEdge, PortEdge, PrimerMenuAction,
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

/// Summary metrics for one paired set of point-mutation primers
/// (`7F+Mut-R`, `Mut-R+Mut-F`, `Mut-F+8R`, or `7F+8R`).
#[derive(Debug, Clone)]
pub struct MutPairSummary {
    pub node_id: &'static str,
    pub slot_a: String,
    pub slot_b: String,
    pub title: String,
    pub role_short: &'static str,
    pub accent: FlowAccent,
    pub list_port_y: f32,
    pub amplicon_bp: Option<i64>,
    pub is_overlap_len: bool,
    pub tm_a: Option<f64>,
    pub tm_b: Option<f64>,
    pub delta_tm: Option<f64>,
    pub suggested_ta: Option<f64>,
    pub seq_a: Option<String>,
    pub seq_b: Option<String>,
    pub detail_line_1: String,
    pub detail_line_2: String,
    pub warn_note: Option<String>,
}

/// Compute structured paired-primer summaries for a point mutation site.
pub fn compute_mut_pair_summaries(r: &MutResult, item: &MutItem) -> Vec<MutPairSummary> {
    let p = &item.pair;
    let f7_tm = r.f7.as_ref().map(|x| x.tm);
    let r8_tm = r.r8.as_ref().map(|x| x.tm);
    let f7_seq = r.f7.as_ref().map(|x| x.seq.clone());
    let r8_seq = r.r8.as_ref().map(|x| x.seq.clone());
    let f7_name = r
        .f7
        .as_ref()
        .map(|x| x.name.clone())
        .unwrap_or_else(|| "7F".to_string());
    let r8_name = r
        .r8
        .as_ref()
        .map(|x| x.name.clone())
        .unwrap_or_else(|| "8R".to_string());

    // 1. Left arm: 7F + Mut-R
    let left_d1 = match item.left_len {
        Some(ll) => format!(
            "左臂 PCR 产物 {} bp · 建议退火 Ta {:.1}°C",
            ll,
            item.ta_left.unwrap_or(58.0)
        ),
        None => "左臂片段长度需外侧 7F 坐标（可在列表从引物库指定 7F）".to_string(),
    };
    let left_d2 = match &r.f7 {
        Some(f7r) => format!(
            "7F 坐标 {}–{} · {} 翼长 {}/{} nt",
            f7r.g_start, f7r.g_end, item.name_r, p.left_len, p.right_len
        ),
        None => format!("{} 结合 WT Tm {:.1}°C · 全长 Tm {:.1}°C", item.name_r, p.tm_wt_r, p.tm_full),
    };
    let left_warn = if r.f7.is_none() {
        Some("未自动获取 7F，请在左侧列表中从引物库选定".to_string())
    } else if item.dtm_left.map_or(false, |d| d.abs() > 5.0) {
        Some(format!(
            "7F 与 {} 退火温差 ΔTm {:+.1}°C 偏大，建议切换候选方案",
            item.name_r,
            item.dtm_left.unwrap_or(0.0)
        ))
    } else {
        None
    };

    // 2. Overlap pair: Mut-R + Mut-F
    let ov_dtm = (p.tm_wt_f - p.tm_wt_r).abs();
    let ov_d1 = format!(
        "DNA 密码子: {} → {} (CDS {} nt) · 蛋白: {}",
        item.aa.wt_codon, item.aa.mut_codon, item.pos, item.aa.label
    );
    let ov_d2 = format!(
        "等长重叠 {} nt ({}+1+{}) · GC {:.1}% · HP {:.2} · HD {:.2} · 距剪接 {} bp",
        p.len, p.left_len, p.right_len, p.gc, p.hp, p.hd, item.splice_dist
    );
    let ov_warn = if !item.notes.is_empty() {
        Some(item.notes.join("；"))
    } else if item.splice_dist > 0 && item.splice_dist <= 15 {
        Some(format!("突变位点距外显子剪接边界仅 {} bp，注意跨内含子影响", item.splice_dist))
    } else {
        None
    };

    // 3. Right arm: Mut-F + 8R
    let right_d1 = match item.right_len {
        Some(rl) => format!(
            "右臂 PCR 产物 {} bp · 建议退火 Ta {:.1}°C",
            rl,
            item.ta_right.unwrap_or(58.0)
        ),
        None => "右臂片段长度需外侧 8R 坐标（可在列表从引物库指定 8R）".to_string(),
    };
    let right_d2 = match &r.r8 {
        Some(r8r) => format!(
            "8R 坐标 {}–{} · {} 翼长 {}/{} nt",
            r8r.g_start, r8r.g_end, item.name_f, p.left_len, p.right_len
        ),
        None => format!("{} 结合 WT Tm {:.1}°C · 全长 Tm {:.1}°C", item.name_f, p.tm_wt_f, p.tm_full),
    };
    let right_warn = if r.r8.is_none() {
        Some("未自动获取 8R，请在左侧列表中从引物库选定".to_string())
    } else if item.dtm_right.map_or(false, |d| d.abs() > 5.0) {
        Some(format!(
            "{} 与 8R 退火温差 ΔTm {:+.1}°C 偏大，建议切换候选方案",
            item.name_f,
            item.dtm_right.unwrap_or(0.0)
        ))
    } else {
        None
    };

    // 4. Full OE-PCR fusion: 7F + 8R
    let full_dtm = match (f7_tm, r8_tm) {
        (Some(a), Some(b)) => Some((a - b).abs()),
        _ => None,
    };
    let full_ta = match (f7_tm, r8_tm) {
        (Some(a), Some(b)) => Some((a.min(b) - 3.0).clamp(48.0, 68.0)),
        _ => None,
    };
    let prop_text = item
        .seq_comparison
        .as_ref()
        .map(|c| format!("{} → {}", c.wt_prop, c.mut_prop))
        .unwrap_or_else(|| item.aa.kind.clone());
    let full_d1 = format!(
        "左臂 {} bp + 右臂 {} bp → OE-PCR 融合全长 {} bp (重叠 {} nt)",
        item.left_len
            .map(|v| v.to_string())
            .unwrap_or_else(|| "—".into()),
        item.right_len
            .map(|v| v.to_string())
            .unwrap_or_else(|| "—".into()),
        item.full_len
            .map(|v| v.to_string())
            .unwrap_or_else(|| "—".into()),
        p.len
    );
    let full_d2 = format!(
        "突变类型: {} · 理化性质: {} · CDS {} bp",
        item.aa.kind, prop_text, r.cds_len
    );
    let full_warn = if r.f7.is_none() || r.r8.is_none() {
        Some("缺少外侧 7F 或 8R（自定义 CDS 模式可在引物列表中指定）".to_string())
    } else {
        None
    };

    vec![
        MutPairSummary {
            node_id: "mut_pair_left",
            slot_a: f7_name.clone(),
            slot_b: item.name_r.clone(),
            title: format!("{} + {} 总结 · 左臂扩增", f7_name, item.name_r),
            role_short: "左臂 PCR",
            accent: FlowAccent::Green,
            list_port_y: 0.20,
            amplicon_bp: item.left_len,
            is_overlap_len: false,
            tm_a: f7_tm,
            tm_b: Some(p.tm_wt_r),
            delta_tm: item.dtm_left,
            suggested_ta: item.ta_left,
            seq_a: f7_seq.clone(),
            seq_b: Some(p.seq_r.clone()),
            detail_line_1: left_d1,
            detail_line_2: left_d2,
            warn_note: left_warn,
        },
        MutPairSummary {
            node_id: "mut_pair_overlap",
            slot_a: item.name_r.clone(),
            slot_b: item.name_f.clone(),
            title: format!("{} + {} 总结 · 重叠突变对", item.name_r, item.name_f),
            role_short: "等长重叠",
            accent: FlowAccent::Red,
            list_port_y: 0.43,
            amplicon_bp: Some(p.len as i64),
            is_overlap_len: true,
            tm_a: Some(p.tm_wt_r),
            tm_b: Some(p.tm_wt_f),
            delta_tm: Some(ov_dtm),
            suggested_ta: Some(p.tm_full),
            seq_a: Some(p.seq_r.clone()),
            seq_b: Some(p.seq_f.clone()),
            detail_line_1: ov_d1,
            detail_line_2: ov_d2,
            warn_note: ov_warn,
        },
        MutPairSummary {
            node_id: "mut_pair_right",
            slot_a: item.name_f.clone(),
            slot_b: r8_name.clone(),
            title: format!("{} + {} 总结 · 右臂扩增", item.name_f, r8_name),
            role_short: "右臂 PCR",
            accent: FlowAccent::Blue,
            list_port_y: 0.66,
            amplicon_bp: item.right_len,
            is_overlap_len: false,
            tm_a: Some(p.tm_wt_f),
            tm_b: r8_tm,
            delta_tm: item.dtm_right,
            suggested_ta: item.ta_right,
            seq_a: Some(p.seq_f.clone()),
            seq_b: r8_seq.clone(),
            detail_line_1: right_d1,
            detail_line_2: right_d2,
            warn_note: right_warn,
        },
        MutPairSummary {
            node_id: "mut_pair_full",
            slot_a: f7_name.clone(),
            slot_b: r8_name.clone(),
            title: format!("{} + {} 总结 · OE-PCR 融合全长", f7_name, r8_name),
            role_short: "全长融合",
            accent: FlowAccent::Teal,
            list_port_y: 0.88,
            amplicon_bp: item.full_len,
            is_overlap_len: false,
            tm_a: f7_tm,
            tm_b: r8_tm,
            delta_tm: full_dtm,
            suggested_ta: full_ta,
            seq_a: f7_seq,
            seq_b: r8_seq,
            detail_line_1: full_d1,
            detail_line_2: full_d2,
            warn_note: full_warn,
        },
    ]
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
    ExportInteractiveMd {
        item_idx: usize,
    },
    SendToGenomeBrowser {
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
    pub auto_sync_md: bool,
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
            auto_sync_md: false,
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
    canvas.sizes.clear();
    canvas.dragging_card = None;
    canvas.resizing_card = None;
    // Column 1: Upstream option nodes (gene/transcript/CDS input + mutation site & controls)
    canvas
        .positions
        .insert("mut_upstream_tx".to_string(), Pos2::new(12.0, 14.0));
    canvas
        .positions
        .insert("mut_upstream_spec".to_string(), Pos2::new(12.0, 362.0));
    // Column 2: Unified point-mutation primer list node (7F / Mut-R / Mut-F / 8R)
    canvas
        .positions
        .insert("mut_primer_list".to_string(), Pos2::new(384.0, 14.0));
    // Column 3: 4 paired-primer summary nodes (one per PCR / overlap pair)
    canvas
        .positions
        .insert("mut_pair_left".to_string(), Pos2::new(908.0, 14.0));
    canvas
        .positions
        .insert("mut_pair_overlap".to_string(), Pos2::new(908.0, 198.0));
    canvas
        .positions
        .insert("mut_pair_right".to_string(), Pos2::new(908.0, 382.0));
    canvas
        .positions
        .insert("mut_pair_full".to_string(), Pos2::new(908.0, 566.0));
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
        _ctx: &egui::Context,
        ui: &mut egui::Ui,
        sample_gene: Option<&str>,
        db_primers: &[DbPrimerOption],
        dark: bool,
    ) -> Vec<MutAction> {
        let mut actions = Vec::new();
        let muted = theme::muted_color(dark);

        // ===== SECTION 1 (TOP): Interactive Transcript DNA & Protein Viewer + Manual Primer Pulling =====
        if self.transcript_preview.is_some() {
            self.render_transcript_viewer(ui, dark, &mut actions);
        }

        // ===== SECTION 2 (MIDDLE): Multi-Site Switcher & DNA/Protein Comparison Panel =====
        if let Some(card) = &self.card {
            if self.active_site_idx >= card.result.items.len() {
                self.active_site_idx = 0;
            }
        } else {
            self.active_site_idx = 0;
        }
        if let Some(ref card) = self.card {
            if card.result.items.len() > 1 {
                ui.add_space(8.0);
                ui.horizontal_wrapped(|ui| {
                    ui.label(RichText::new("切换突变位点：").size(12.0).strong().color(muted));
                    for (si, it) in card.result.items.iter().enumerate() {
                        let short_aa: String = it.aa.label.chars().take(18).collect();
                        let lbl = format!("#{} {} ({})", si + 1, it.mut_tag, short_aa);
                        if ui.selectable_label(self.active_site_idx == si, lbl).clicked() {
                            self.active_site_idx = si;
                        }
                    }
                });
            }
        }
        if let Some(ref card) = self.card {
            if let Some(item) = card.result.items.get(self.active_site_idx).cloned() {
                let res_snap = card.result.clone();
                ui.add_space(10.0);
                draw_dna_protein_comparison_panel(
                    ui,
                    &res_snap,
                    &item,
                    &mut self.show_full_seq_diff,
                    dark,
                );
            }
        }

        // ===== SECTION 3 (BOTTOM): Point Mutation Node Card Workspace =====
        if self.transcript_preview.is_some() || self.card.is_some() {
            ui.add_space(10.0);
        }
        let item_idx = self.active_site_idx;

        let active_r: Option<MutResult> = self.card.as_ref().map(|c| c.result.clone());
        let active_item: Option<MutItem> = active_r
            .as_ref()
            .and_then(|r| r.items.get(item_idx).cloned());
        let tx_preview_meta = self.transcript_preview.as_ref().map(|p| {
            (
                p.gene.clone(),
                p.tx.clone(),
                p.cds_seq.len(),
                p.protein_1letter.chars().count(),
                p.from_custom_cds,
                p.is_atg,
                p.mod3_ok,
            )
        });
        let manual_count = self.manual_primers.len();

        let layout_key = "mut_node_workspace_v2";
        if self.canvas.layout_key != layout_key {
            mut_default_layout(&mut self.canvas, layout_key);
        }

        // Top canvas toolbar
        let toolbar_title = match (&active_r, &active_item) {
            (Some(r), Some(it)) => format!(
                "🧩 点突变引物卡片节点工作台 · {} ({}) · {}",
                r.gene, r.tx, it.mut_tag
            ),
            _ => "🧩 点突变引物卡片节点工作台（上游选项 → 引物列表 → 成对引物总结）".to_string(),
        };
        let mut auto_layout = false;
        let mut export_wb = false;
        let mut export_md = false;
        let mut send_browser = false;
        draw_canvas_toolbar(
            ui,
            &mut self.canvas,
            &toolbar_title,
            dark,
            &mut auto_layout,
            &mut export_wb,
            &mut export_md,
            &mut send_browser,
            &mut self.auto_sync_md,
        );
        if auto_layout {
            mut_default_layout(&mut self.canvas, layout_key);
        }
        if export_wb {
            if active_item.is_some() {
                actions.push(MutAction::ExportGraphToWhiteboard { item_idx });
            } else {
                self.status = "请先生成点突变引物，再导出连线卡片到白板 (.md)".to_string();
            }
        }
        if export_md {
            if active_item.is_some() {
                actions.push(MutAction::ExportInteractiveMd { item_idx });
            } else {
                self.status = "请先生成点突变引物，再生成交互式 MD 图谱".to_string();
            }
        }
        if send_browser {
            if active_item.is_some() {
                actions.push(MutAction::SendToGenomeBrowser { item_idx });
            } else {
                self.status = "请先生成点突变引物，再置入基因组浏览器".to_string();
            }
        }

        ui.add_space(4.0);
        let canvas_w = ui.available_width().max(760.0);
        let canvas_h = 770.0_f32;
        let (canvas_rect, bg_resp) =
            ui.allocate_exact_size(Vec2::new(canvas_w, canvas_h), Sense::drag());

        if bg_resp.dragged()
            && self.canvas.dragging_card.is_none()
            && self.canvas.resizing_card.is_none()
        {
            self.canvas.pan += bg_resp.drag_delta();
        }

        let painter = ui.painter_at(canvas_rect);
        draw_dot_grid(&painter, canvas_rect, self.canvas.pan, self.canvas.zoom, dark);

        // Pre-seed default node sizes so port anchors align accurately on frame 1
        let node_defaults: [(&str, Vec2); 7] = [
            ("mut_upstream_tx", Vec2::new(326.0, 334.0)),
            ("mut_upstream_spec", Vec2::new(326.0, 380.0)),
            ("mut_primer_list", Vec2::new(478.0, 728.0)),
            ("mut_pair_left", Vec2::new(336.0, 172.0)),
            ("mut_pair_overlap", Vec2::new(336.0, 172.0)),
            ("mut_pair_right", Vec2::new(336.0, 172.0)),
            ("mut_pair_full", Vec2::new(336.0, 176.0)),
        ];
        for (nid, sz) in node_defaults {
            self.canvas.sizes.entry(nid.to_string()).or_insert(sz);
        }

        let pair_summaries: Vec<MutPairSummary> = match (&active_r, &active_item) {
            (Some(r), Some(it)) => compute_mut_pair_summaries(r, it),
            _ => Vec::new(),
        };

        // Draw directed edges with circular port sockets beneath cards
        let edges = build_mut_node_edges(
            active_r.as_ref(),
            active_item.as_ref(),
            tx_preview_meta.as_ref().map(|t| (t.0.as_str(), t.1.as_str(), t.2)),
            &self.gene_input,
            &self.muts_input,
            &pair_summaries,
        );
        for pe in &edges {
            let src_r = self
                .canvas
                .card_screen_rect(canvas_rect.min, &pe.edge.from, Vec2::new(348.0, 180.0));
            let dst_r = self
                .canvas
                .card_screen_rect(canvas_rect.min, &pe.edge.to, Vec2::new(348.0, 180.0));
            draw_flow_edge_with_ports(
                &painter,
                src_r,
                dst_r,
                &pe.edge,
                pe.src_y_frac,
                pe.dst_y_frac,
                dark,
            );
        }

        // ===== NODE 1: Upstream Target Gene / Transcript / Custom CDS Card =====
        let mut parse_custom_cds: Option<(String, String)> = None;
        let mut load_demo_cds = false;
        {
            let canvas = &mut self.canvas;
            let gene_input = &mut self.gene_input;
            let last_loaded_gene = &mut self.last_loaded_gene;
            let selected_tx = &mut self.selected_tx;
            let tx_list = &self.tx_list;
            let show_custom_cds_box = &mut self.show_custom_cds_box;
            let custom_cds_name = &mut self.custom_cds_name;
            let custom_cds_input = &mut self.custom_cds_input;

            let tx_badge = if let Some((_, ref tx, cds_len, aa_len, is_custom, _, _)) = tx_preview_meta {
                if is_custom {
                    format!("自定义 {}bp/{}aa", cds_len, aa_len)
                } else {
                    format!("{} · {}bp", tx, cds_len)
                }
            } else if !tx_list.is_empty() {
                format!("{} 个转录本", tx_list.len())
            } else {
                "输入基因/CDS".to_string()
            };

            draw_flow_card(
                ui,
                canvas_rect,
                canvas,
                "mut_upstream_tx",
                "🧬 上游选项 · 基因 / 转录本 / CDS",
                &tx_badge,
                FlowAccent::Blue,
                326.0,
                334.0,
                dark,
                |ui| {
                    let muted = theme::muted_color(dark);
                    ui.label(
                        RichText::new("基因号或转录本 ID（回车或点击载入 DNA/蛋白对照）")
                            .size(11.3)
                            .strong(),
                    );
                    let hint = sample_gene
                        .map(|s| format!("例如：{} 或 {}T1", s, s))
                        .unwrap_or_else(|| "例如：FG2G33560 或 FG2G33560T1".to_string());
                    ui.horizontal(|ui| {
                        let resp = ui.add(
                            egui::TextEdit::singleline(gene_input)
                                .hint_text(hint)
                                .desired_width((ui.available_width() - 88.0).max(120.0))
                                .font(FontId::monospace(12.2))
                                .margin(Margin::symmetric(7, 5)),
                        );
                        let enter_pressed =
                            resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                        if resp.lost_focus() || enter_pressed {
                            let g = gene_input.trim().to_string();
                            if !g.is_empty() && (g != *last_loaded_gene || enter_pressed) {
                                *last_loaded_gene = g.clone();
                                actions.push(MutAction::LoadTranscriptPreview {
                                    id: g,
                                    tx: String::new(),
                                });
                            }
                        }
                        if theme::mini_btn(ui, "🧬 载入对照", dark).clicked() {
                            let g = gene_input.trim().to_string();
                            if !g.is_empty() {
                                *last_loaded_gene = g.clone();
                                actions.push(MutAction::LoadTranscriptPreview {
                                    id: g,
                                    tx: selected_tx.clone(),
                                });
                            }
                        }
                    });

                    ui.add_space(5.0);
                    ui.label(
                        RichText::new("转录本选择（默认最长 CDS，切换即刷新）")
                            .size(11.0)
                            .color(muted)
                            .strong(),
                    );
                    let cur_label = if tx_list.is_empty() {
                        "自动选择最长 CDS 转录本".to_string()
                    } else {
                        tx_list
                            .iter()
                            .enumerate()
                            .find(|(_, x)| x.tx == *selected_tx)
                            .map(|(i, x)| {
                                format!(
                                    "{} ({} bp · {} 外显子{})",
                                    x.tx,
                                    x.cds_len,
                                    x.n_exons,
                                    if i == 0 { " ★" } else { "" }
                                )
                            })
                            .unwrap_or_else(|| "自动选择最长 CDS 转录本".to_string())
                    };
                    let prev_tx = selected_tx.clone();
                    egui::ComboBox::from_id_salt("mut_node_tx_combo")
                        .selected_text(RichText::new(cur_label).size(11.2))
                        .width(ui.available_width().max(180.0))
                        .show_ui(ui, |ui| {
                            if tx_list.is_empty() {
                                ui.selectable_value(
                                    selected_tx,
                                    String::new(),
                                    "自动选择最长 CDS 转录本",
                                );
                            } else {
                                for (i, x) in tx_list.iter().enumerate() {
                                    let lbl = format!(
                                        "{}（CDS {} bp · {} 外显子{}）",
                                        x.tx,
                                        x.cds_len,
                                        x.n_exons,
                                        if i == 0 { " · 默认最长" } else { "" }
                                    );
                                    ui.selectable_value(selected_tx, x.tx.clone(), lbl);
                                }
                            }
                        });
                    if *selected_tx != prev_tx && !selected_tx.is_empty() {
                        let g = if !gene_input.trim().is_empty() {
                            gene_input.trim().to_string()
                        } else {
                            last_loaded_gene.clone()
                        };
                        if !g.is_empty() {
                            actions.push(MutAction::LoadTranscriptPreview {
                                id: g,
                                tx: selected_tx.clone(),
                            });
                        }
                    }

                    ui.add_space(6.0);
                    ui.separator();
                    ui.add_space(4.0);

                    // Direct custom CDS sequence interface
                    ui.horizontal_wrapped(|ui| {
                        ui.spacing_mut().item_spacing = Vec2::new(4.0, 3.0);
                        let arrow = if *show_custom_cds_box { "▾" } else { "▸" };
                        if ui
                            .selectable_label(
                                *show_custom_cds_box,
                                RichText::new(format!("{} 📝 自定义 CDS 接口", arrow))
                                    .size(11.2)
                                    .strong(),
                            )
                            .clicked()
                        {
                            *show_custom_cds_box = !*show_custom_cds_box;
                        }
                        if ui.small_button("📥 序列管理导入").clicked() {
                            actions.push(MutAction::LoadActiveSeqAsTranscript);
                        }
                        if ui.small_button("EGFP 示例").clicked() {
                            load_demo_cds = true;
                        }
                    });

                    if *show_custom_cds_box {
                        ui.add_space(3.0);
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("名称:").size(10.8).color(muted));
                            ui.add(
                                egui::TextEdit::singleline(custom_cds_name)
                                    .desired_width(135.0)
                                    .font(FontId::monospace(11.2)),
                            );
                            if ui.small_button("🧬 解析对照").clicked() {
                                parse_custom_cds = Some((
                                    custom_cds_name.clone(),
                                    custom_cds_input.clone(),
                                ));
                            }
                        });
                        ui.add_space(2.0);
                        ui.add_sized(
                            [ui.available_width(), 54.0],
                            egui::TextEdit::multiline(custom_cds_input)
                                .hint_text("粘贴任意转录本 CDS 序列（DNA/RNA/FASTA）")
                                .font(FontId::monospace(10.8)),
                        );
                    }

                    if let Some((ref g, ref tx, cds_len, aa_len, is_custom, is_atg, mod3_ok)) =
                        tx_preview_meta
                    {
                        ui.add_space(5.0);
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = Vec2::new(4.0, 2.0);
                            theme::chip(
                                ui,
                                &format!("{} · {} bp / {} aa", if is_custom { g } else { tx }, cds_len, aa_len),
                                OK_BG,
                                OK_FG,
                            );
                            if !is_atg {
                                theme::chip(ui, "非ATG", WARN_BG, WARN_FG);
                            }
                            if !mod3_ok {
                                theme::chip(ui, "非3倍数", WARN_BG, WARN_FG);
                            }
                        });
                    }
                },
            );
        }

        if load_demo_cds {
            let demo = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACATGAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTCGAGGGCGACACCCTGGTGAACCGCATCGAGCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTGGGGCACAAGCTGGAGTACAACTACAACAGCCACAACGTCTATATCATGGCCGACAAGCAGAAGAACGGCATCAAGGTGAACTTCAAGATCCGCCACAACATCGAGGACGGCAGCGTGCAGCTCGCCGACCACTACCAGCAGAACACCCCCATCGGCGACGGCCCCGTGCTGCTGCCCGACAACCACTACCTGAGCACCCAGTCCGCCCTGAGCAAAGACCCCAACGAGAAGCGCGATCACATGGTCCTGCTGGAGTTCGTGACCGCCGCCGGGATCACTCTCGGCATGGACGAGCTGTACAAGTAA";
            self.custom_cds_name = "EGFP_CDS".to_string();
            self.custom_cds_input = demo.to_string();
            self.show_custom_cds_box = true;
            match self.load_custom_cds_preview("EGFP_CDS".to_string(), demo) {
                Ok(msg) => self.status = msg,
                Err(err) => self.status = err,
            }
        }
        if let Some((name, raw)) = parse_custom_cds {
            match self.load_custom_cds_preview(name, &raw) {
                Ok(msg) => self.status = msg,
                Err(err) => self.status = err,
            }
        }

        // ===== NODE 2: Upstream Mutation Spec & Execution Control Card =====
        let mut trigger_run = false;
        let mut clicked_example: Option<(&'static str, &'static str)> = None;
        {
            let canvas = &mut self.canvas;
            let muts_input = &mut self.muts_input;
            let busy = self.busy;
            let status = &self.status;
            let has_res = active_r.is_some();
            let site_count = active_r.as_ref().map(|r| r.items.len()).unwrap_or(0);
            let spec_badge = if busy {
                "计算中…".to_string()
            } else if site_count > 0 {
                format!("已生成 {} 位点", site_count)
            } else {
                "配置位点".to_string()
            };

            draw_flow_card(
                ui,
                canvas_rect,
                canvas,
                "mut_upstream_spec",
                "🎯 上游选项 · 突变位点与操作",
                &spec_badge,
                FlowAccent::Purple,
                326.0,
                380.0,
                dark,
                |ui| {
                    let muted = theme::muted_color(dark);
                    ui.label(
                        RichText::new("点突变位点（支持 SNP 或氨基酸突变，逗号分隔）")
                            .size(11.3)
                            .strong(),
                    );
                    let m_resp = ui.add_sized(
                        [ui.available_width(), 32.0],
                        egui::TextEdit::singleline(muts_input)
                            .hint_text("125C>G、125G 或 p.Ala42Lys / A42K / aa42>K")
                            .font(FontId::monospace(12.2))
                            .margin(Margin::symmetric(8, 6)),
                    );
                    if m_resp.lost_focus()
                        && ui.input(|i| i.key_pressed(egui::Key::Enter))
                        && !busy
                    {
                        trigger_run = true;
                    }

                    ui.add_space(5.0);
                    ui.label(RichText::new("快速示例（点击填入并载入对照）：").size(10.6).color(muted));
                    ui.horizontal_wrapped(|ui| {
                        ui.spacing_mut().item_spacing = Vec2::new(4.0, 3.0);
                        for (label, g, m) in MUT_EXAMPLES {
                            let short: String = label.chars().take(16).collect();
                            if ui
                                .small_button(RichText::new(short).size(10.4))
                                .on_hover_text(label)
                                .clicked()
                            {
                                clicked_example = Some((g, m));
                            }
                        }
                    });

                    ui.add_space(6.0);
                    ui.horizontal_wrapped(|ui| {
                        ui.spacing_mut().item_spacing = Vec2::new(5.0, 4.0);
                        if theme::primary_btn(ui, "⚡ 生成点突变引物", !busy).clicked() {
                            trigger_run = true;
                        }
                        if theme::ghost_btn(ui, "Excel", has_res && !busy, dark).clicked() {
                            actions.push(MutAction::ExportXlsx);
                        }
                        if theme::ghost_btn(ui, "CSV", has_res && !busy, dark).clicked() {
                            actions.push(MutAction::ExportCsv);
                        }
                        if theme::ghost_btn(ui, "复制 Mut", has_res && !busy, dark).clicked() {
                            actions.push(MutAction::CopySeqs);
                        }
                        if theme::ghost_btn(ui, "清空", !busy, dark).clicked() {
                            actions.push(MutAction::Clear);
                        }
                    });

                    if let Some(ref r_snap) = active_r {
                        ui.add_space(6.0);
                        ui.separator();
                        ui.add_space(4.0);
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = Vec2::new(4.0, 3.0);
                            if ui.small_button("🧬 WT CDS→序列管理").clicked() {
                                if r_snap.chrom == "CustomCDS" && !r_snap.wt_cds.is_empty() {
                                    actions.push(MutAction::SendMutCdsToManager {
                                        name: format!("{}_{}_WT_CDS", r_snap.gene, r_snap.tx),
                                        seq: r_snap.wt_cds.clone(),
                                        desc: format!("{} ({}) WT CDS", r_snap.gene, r_snap.tx),
                                    });
                                } else {
                                    actions.push(MutAction::SendCdsToManager {
                                        name: format!("{}_{}_WT_CDS", r_snap.gene, r_snap.tx),
                                        chrom: r_snap.chrom.clone(),
                                        segs: r_snap.segs.clone(),
                                        strand: r_snap.strand.clone(),
                                        desc: format!("{} ({}) WT CDS", r_snap.gene, r_snap.tx),
                                    });
                                }
                            }
                            if !r_snap.mut_cds_all.is_empty()
                                && ui.small_button("🧬 Mut CDS→序列管理").clicked()
                            {
                                let tag = active_item
                                    .as_ref()
                                    .map(|x| x.mut_tag.as_str())
                                    .unwrap_or("mut");
                                actions.push(MutAction::SendMutCdsToManager {
                                    name: format!("{}_{}_MUT_CDS", r_snap.gene, r_snap.tx),
                                    seq: r_snap.mut_cds_all.clone(),
                                    desc: format!("{} ({}) Mutated CDS ({})", r_snap.gene, r_snap.tx, tag),
                                });
                            }
                            if r_snap.chrom != "CustomCDS"
                                && ui.small_button("🧬 基因组→序列管理").clicked()
                            {
                                actions.push(MutAction::SendGenomicToManager {
                                    name: format!("{}_genomic", r_snap.gene),
                                    chrom: r_snap.chrom.clone(),
                                    start: r_snap.start,
                                    end: r_snap.end,
                                    strand: r_snap.strand.clone(),
                                    desc: format!(
                                        "{} genomic {}:{}-{} ({})",
                                        r_snap.gene, r_snap.chrom, r_snap.start, r_snap.end, r_snap.strand
                                    ),
                                });
                            }
                        });
                    }

                    if busy || !status.is_empty() {
                        ui.add_space(5.0);
                        ui.horizontal_wrapped(|ui| {
                            if busy {
                                ui.add(egui::Spinner::new().size(13.0));
                            }
                            ui.label(
                                RichText::new(status)
                                    .size(10.8)
                                    .color(if dark { theme::TEXT_DARK } else { Color32::from_rgb(0x4B, 0x5B, 0x6E) }),
                            );
                        });
                    }
                },
            );
        }

        if let Some((g, m)) = clicked_example {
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

        if trigger_run {
            let use_custom = self.transcript_preview.as_ref().and_then(|prev| {
                if prev.from_custom_cds
                    && (self.gene_input.trim().is_empty()
                        || self.gene_input.trim().eq_ignore_ascii_case(&prev.gene))
                {
                    Some((prev.gene.clone(), prev.tx.clone(), prev.cds_seq.clone()))
                } else {
                    None
                }
            });
            if let Some((name, tx, cds)) = use_custom {
                actions.push(MutAction::RunMutateCustomCds {
                    name,
                    tx,
                    cds,
                    muts: self.muts_input.clone(),
                });
            } else {
                actions.push(MutAction::RunMutate {
                    gid: self.gene_input.clone(),
                    muts: self.muts_input.clone(),
                    tx: self.selected_tx.clone(),
                });
            }
        }

        // ===== NODE 3: Unified Point-Mutation Primer List Node (7F / Mut-R / Mut-F / 8R) =====
        {
            let mut list_menu_actions: Vec<PrimerMenuAction> = Vec::new();
            let list_title = match (&active_r, &active_item) {
                (Some(r), Some(it)) => {
                    format!("📋 {} · {} 点突变引物列表（4 条核心引物）", r.gene, it.mut_tag)
                }
                _ => "📋 点突变引物列表（7F / Mut-R / Mut-F / 8R）".to_string(),
            };
            let list_badge = match &active_item {
                Some(it) => format!("重叠 {} nt · {}", it.pair.len, it.aa.kind),
                None => "等待生成".to_string(),
            };

            draw_flow_card(
                ui,
                canvas_rect,
                &mut self.canvas,
                "mut_primer_list",
                &list_title,
                &list_badge,
                FlowAccent::Teal,
                478.0,
                728.0,
                dark,
                |ui| {
                    let muted = theme::muted_color(dark);
                    if let (Some(ref r_snap), Some(ref it)) = (&active_r, &active_item) {
                        let p = &it.pair;
                        let active_cand_idx = it
                            .candidates
                            .iter()
                            .position(|c| c.seq_f.eq_ignore_ascii_case(&p.seq_f));

                        // Top action strip
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = Vec2::new(4.0, 3.0);
                            if ui.small_button("📋 复制引物表(TSV)").clicked() {
                                let mut lines = vec![
                                    "Primer\tRole\tSequence_5to3\tLen\tTm_C".to_string(),
                                ];
                                if let Some(ref f7) = r_snap.f7 {
                                    lines.push(format!(
                                        "{}_{}\tOuter-7F\t{}\t{}\t{:.1}",
                                        r_snap.gene, f7.name, f7.seq, f7.seq.len(), f7.tm
                                    ));
                                }
                                lines.push(format!(
                                    "{}_{}\tMut-R ({})\t{}\t{}\t{:.1}",
                                    r_snap.gene, it.name_r, it.mut_tag, p.seq_r, p.len, p.tm_wt_r
                                ));
                                lines.push(format!(
                                    "{}_{}\tMut-F ({})\t{}\t{}\t{:.1}",
                                    r_snap.gene, it.name_f, it.mut_tag, p.seq_f, p.len, p.tm_wt_f
                                ));
                                if let Some(ref r8) = r_snap.r8 {
                                    lines.push(format!(
                                        "{}_{}\tOuter-8R\t{}\t{}\t{:.1}",
                                        r_snap.gene, r8.name, r8.seq, r8.seq.len(), r8.tm
                                    ));
                                }
                                actions.push(MutAction::CopyText(
                                    lines.join("\n"),
                                    format!("已复制 {} ({}) 点突变引物表(TSV)", r_snap.gene, it.mut_tag),
                                ));
                            }
                            if ui.small_button("📥 全部导入引物库").clicked() {
                                let mut primers = Vec::new();
                                if let Some(ref f7r) = r_snap.f7 {
                                    primers.push((format!("{}_{}", r_snap.gene, f7r.name), f7r.seq.clone()));
                                }
                                for item_all in &r_snap.items {
                                    primers.push((
                                        format!("{}_{}", r_snap.gene, item_all.name_f),
                                        item_all.pair.seq_f.clone(),
                                    ));
                                    primers.push((
                                        format!("{}_{}", r_snap.gene, item_all.name_r),
                                        item_all.pair.seq_r.clone(),
                                    ));
                                }
                                if let Some(ref r8r) = r_snap.r8 {
                                    primers.push((format!("{}_{}", r_snap.gene, r8r.name), r8r.seq.clone()));
                                }
                                actions.push(MutAction::SendToDatabase {
                                    gene: r_snap.gene.clone(),
                                    primers,
                                });
                            }
                            if manual_count > 0 {
                                theme::chip(
                                    ui,
                                    &format!("+{} 条手动拉取", manual_count),
                                    IGN_BG,
                                    IGN_FG,
                                );
                            }
                        });

                        ui.add_space(4.0);
                        ui.separator();
                        ui.add_space(4.0);

                        let row_bg = if dark {
                            Color32::from_rgb(24, 30, 40)
                        } else {
                            Color32::from_rgb(247, 250, 254)
                        };
                        let border_col = theme::border_color(dark);

                        egui::ScrollArea::vertical()
                            .id_salt(("mut_primer_list_scroll", &r_snap.gene, it.idx))
                            .max_height((ui.available_height() - 6.0).max(90.0))
                            .auto_shrink([false, false])
                            .show(ui, |ui| {
                                // ---- Row 1: Outer 7F ----
                                egui::Frame::new()
                                    .fill(row_bg)
                                    .stroke(Stroke::new(1.0_f32, border_col))
                                    .corner_radius(CornerRadius::same(7))
                                    .inner_margin(Margin::symmetric(8, 6))
                                    .show(ui, |ui| {
                                        ui.horizontal(|ui| {
                                            theme::chip(ui, "1 · 7F", OK_BG, OK_FG);
                                            ui.label(RichText::new("上游外侧正向 (与 Mut-R 配对)").size(11.2).strong());
                                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                                let cur_lbl = r_snap
                                                    .f7
                                                    .as_ref()
                                                    .map(|x| format!("{} ({:.1}°C)", x.name, x.tm))
                                                    .unwrap_or_else(|| "从引物库选 7F…".to_string());
                                                egui::ComboBox::from_id_salt(("mut_list_7f_combo", &r_snap.gene, it.idx))
                                                    .selected_text(RichText::new(cur_lbl).size(10.8))
                                                    .width(155.0)
                                                    .show_ui(ui, |ui| {
                                                        if db_primers.is_empty() {
                                                            ui.label(RichText::new("引物库暂无引物").size(10.8).color(muted));
                                                        } else {
                                                            for dbp in db_primers {
                                                                let lbl = format!("📚 {} ({}nt · {:.1}°C)", dbp.name, dbp.sequence.len(), dbp.tm_est);
                                                                let is_cur = r_snap.f7.as_ref().map_or(false, |x| x.seq.eq_ignore_ascii_case(&dbp.sequence));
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
                                        });
                                        if let Some(ref f7r) = r_snap.f7 {
                                            ui.add_space(3.0);
                                            egui::ScrollArea::horizontal()
                                                .id_salt(("mut_list_7f_seq", it.idx))
                                                .auto_shrink([false, true])
                                                .show(ui, |ui| {
                                                    ui.add(
                                                        egui::Label::new(RichText::new(&f7r.seq).monospace().size(11.3))
                                                            .selectable(true)
                                                            .wrap_mode(egui::TextWrapMode::Extend),
                                                    );
                                                });
                                            ui.horizontal_wrapped(|ui| {
                                                ui.label(
                                                    RichText::new(format!(
                                                        "{} nt · Tm {:.1}°C · 坐标 {}–{}",
                                                        f7r.seq.len(), f7r.tm, f7r.g_start, f7r.g_end
                                                    ))
                                                    .size(10.5)
                                                    .color(muted),
                                                );
                                                ui.push_id(("mut_list_menu_7f", it.idx), |ui| {
                                                    draw_primer_card_menu(
                                                        ui,
                                                        &format!("{}_{}", r_snap.gene, f7r.name),
                                                        &f7r.seq,
                                                        None,
                                                        PrimerStrand::Sense,
                                                        Some(p.seq_r.clone()),
                                                        &format!("Mut {} outer 7F", r_snap.gene),
                                                        dark,
                                                        &mut list_menu_actions,
                                                    );
                                                });
                                            });
                                        } else {
                                            ui.label(
                                                RichText::new("未自动获取 7F（自定义 CDS 模式无基因组外侧臂，可从右上角引物库指定）")
                                                    .size(10.6)
                                                    .color(muted),
                                            );
                                        }
                                    });

                                ui.add_space(6.0);

                                // ---- Row 2: Mut-R ----
                                egui::Frame::new()
                                    .fill(row_bg)
                                    .stroke(Stroke::new(1.0_f32, Color32::from_rgb(205, 62, 58).linear_multiply(0.45)))
                                    .corner_radius(CornerRadius::same(7))
                                    .inner_margin(Margin::symmetric(8, 6))
                                    .show(ui, |ui| {
                                        ui.horizontal(|ui| {
                                            theme::chip(ui, &format!("2 · {}", it.name_r), BAD_BG, BAD_FG);
                                            ui.label(RichText::new("突变反向 (左臂下游 · 与 Mut-F 重叠)").size(11.2).strong());
                                        });
                                        ui.add_space(2.0);
                                        draw_mut_candidate_combo(
                                            ui,
                                            ("mut_list_r_cand", &r_snap.gene, it.idx),
                                            it,
                                            active_cand_idx,
                                            item_idx,
                                            dark,
                                            &mut actions,
                                        );
                                        ui.add_space(3.0);
                                        egui::ScrollArea::horizontal()
                                            .id_salt(("mut_list_r_seq", it.idx))
                                            .auto_shrink([false, true])
                                            .show(ui, |ui| {
                                                ui.add(
                                                    egui::Label::new(marked_seq_job(&p.seq_r, p.mut_idx_r, p.mut_span_len, dark))
                                                        .selectable(true)
                                                        .wrap_mode(egui::TextWrapMode::Extend),
                                                );
                                            });
                                        ui.horizontal_wrapped(|ui| {
                                            ui.label(
                                                RichText::new(format!(
                                                    "{} nt · WT Tm {:.1}°C · 全长 {:.1}°C · GC {:.1}% · 翼 {}/{}",
                                                    p.len, p.tm_wt_r, p.tm_full, p.gc, p.left_len, p.right_len
                                                ))
                                                .size(10.5)
                                                .color(muted),
                                            );
                                            ui.push_id(("mut_list_menu_r", it.idx), |ui| {
                                                draw_primer_card_menu(
                                                    ui,
                                                    &format!("{}_{}", r_snap.gene, it.name_r),
                                                    &p.seq_r,
                                                    None,
                                                    PrimerStrand::AntiSense,
                                                    r_snap.f7.as_ref().map(|x| x.seq.clone()).or_else(|| Some(p.seq_f.clone())),
                                                    &format!("{} {} ({})", r_snap.gene, it.mut_tag, it.aa.label),
                                                    dark,
                                                    &mut list_menu_actions,
                                                );
                                            });
                                        });
                                    });

                                ui.add_space(6.0);

                                // ---- Row 3: Mut-F ----
                                egui::Frame::new()
                                    .fill(row_bg)
                                    .stroke(Stroke::new(1.0_f32, Color32::from_rgb(205, 62, 58).linear_multiply(0.45)))
                                    .corner_radius(CornerRadius::same(7))
                                    .inner_margin(Margin::symmetric(8, 6))
                                    .show(ui, |ui| {
                                        ui.horizontal(|ui| {
                                            theme::chip(ui, &format!("3 · {}", it.name_f), BAD_BG, BAD_FG);
                                            ui.label(RichText::new("突变正向 (右臂上游 · 与 8R 配对)").size(11.2).strong());
                                        });
                                        ui.add_space(2.0);
                                        draw_mut_candidate_combo(
                                            ui,
                                            ("mut_list_f_cand", &r_snap.gene, it.idx),
                                            it,
                                            active_cand_idx,
                                            item_idx,
                                            dark,
                                            &mut actions,
                                        );
                                        ui.add_space(3.0);
                                        egui::ScrollArea::horizontal()
                                            .id_salt(("mut_list_f_seq", it.idx))
                                            .auto_shrink([false, true])
                                            .show(ui, |ui| {
                                                ui.add(
                                                    egui::Label::new(marked_seq_job(&p.seq_f, p.mut_idx_f, p.mut_span_len, dark))
                                                        .selectable(true)
                                                        .wrap_mode(egui::TextWrapMode::Extend),
                                                );
                                            });
                                        ui.horizontal_wrapped(|ui| {
                                            ui.label(
                                                RichText::new(format!(
                                                    "{} nt · WT Tm {:.1}°C · 全长 {:.1}°C · GC {:.1}% · HP {:.1} / HD {:.1}",
                                                    p.len, p.tm_wt_f, p.tm_full, p.gc, p.hp, p.hd
                                                ))
                                                .size(10.5)
                                                .color(muted),
                                            );
                                            ui.push_id(("mut_list_menu_f", it.idx), |ui| {
                                                draw_primer_card_menu(
                                                    ui,
                                                    &format!("{}_{}", r_snap.gene, it.name_f),
                                                    &p.seq_f,
                                                    None,
                                                    PrimerStrand::Sense,
                                                    r_snap.r8.as_ref().map(|x| x.seq.clone()).or_else(|| Some(p.seq_r.clone())),
                                                    &format!("{} {} ({})", r_snap.gene, it.mut_tag, it.aa.label),
                                                    dark,
                                                    &mut list_menu_actions,
                                                );
                                            });
                                        });
                                    });

                                ui.add_space(6.0);

                                // ---- Row 4: Outer 8R ----
                                egui::Frame::new()
                                    .fill(row_bg)
                                    .stroke(Stroke::new(1.0_f32, border_col))
                                    .corner_radius(CornerRadius::same(7))
                                    .inner_margin(Margin::symmetric(8, 6))
                                    .show(ui, |ui| {
                                        ui.horizontal(|ui| {
                                            theme::chip(ui, "4 · 8R", MK_BG, MK_FG);
                                            ui.label(RichText::new("下游外侧反向 (与 Mut-F / 7F 配对)").size(11.2).strong());
                                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                                let cur_lbl = r_snap
                                                    .r8
                                                    .as_ref()
                                                    .map(|x| format!("{} ({:.1}°C)", x.name, x.tm))
                                                    .unwrap_or_else(|| "从引物库选 8R…".to_string());
                                                egui::ComboBox::from_id_salt(("mut_list_8r_combo", &r_snap.gene, it.idx))
                                                    .selected_text(RichText::new(cur_lbl).size(10.8))
                                                    .width(155.0)
                                                    .show_ui(ui, |ui| {
                                                        if db_primers.is_empty() {
                                                            ui.label(RichText::new("引物库暂无引物").size(10.8).color(muted));
                                                        } else {
                                                            for dbp in db_primers {
                                                                let lbl = format!("📚 {} ({}nt · {:.1}°C)", dbp.name, dbp.sequence.len(), dbp.tm_est);
                                                                let is_cur = r_snap.r8.as_ref().map_or(false, |x| x.seq.eq_ignore_ascii_case(&dbp.sequence));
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
                                        });
                                        if let Some(ref r8r) = r_snap.r8 {
                                            ui.add_space(3.0);
                                            egui::ScrollArea::horizontal()
                                                .id_salt(("mut_list_8r_seq", it.idx))
                                                .auto_shrink([false, true])
                                                .show(ui, |ui| {
                                                    ui.add(
                                                        egui::Label::new(RichText::new(&r8r.seq).monospace().size(11.3))
                                                            .selectable(true)
                                                            .wrap_mode(egui::TextWrapMode::Extend),
                                                    );
                                                });
                                            ui.horizontal_wrapped(|ui| {
                                                ui.label(
                                                    RichText::new(format!(
                                                        "{} nt · Tm {:.1}°C · 坐标 {}–{}",
                                                        r8r.seq.len(), r8r.tm, r8r.g_start, r8r.g_end
                                                    ))
                                                    .size(10.5)
                                                    .color(muted),
                                                );
                                                ui.push_id(("mut_list_menu_8r", it.idx), |ui| {
                                                    draw_primer_card_menu(
                                                        ui,
                                                        &format!("{}_{}", r_snap.gene, r8r.name),
                                                        &r8r.seq,
                                                        None,
                                                        PrimerStrand::AntiSense,
                                                        Some(p.seq_f.clone()),
                                                        &format!("Mut {} outer 8R", r_snap.gene),
                                                        dark,
                                                        &mut list_menu_actions,
                                                    );
                                                });
                                            });
                                        } else {
                                            ui.label(
                                                RichText::new("未自动获取 8R（自定义 CDS 模式无基因组外侧臂，可从右上角引物库指定）")
                                                    .size(10.6)
                                                    .color(muted),
                                            );
                                        }
                                    });
                            });
                    } else {
                        ui.add_space(16.0);
                        ui.label(
                            RichText::new("在左侧上游节点输入基因/转录本号（或自定义 CDS 序列）与点突变位点，点击「⚡ 生成点突变引物」后：")
                                .size(12.0)
                                .strong(),
                        );
                        ui.add_space(8.0);
                        for line in [
                            "1. 本节点将生成统一的 4 条点突变核心引物列表（7F / Mut-R / Mut-F / 8R），红色高亮突变碱基。",
                            "2. 支持直接切换等长重叠候选方案，或从引物库替换外侧 7F / 8R 引物。",
                            "3. 右侧 4 个成对总结节点将通过连线分别汇总：左臂 (7F+Mut-R)、重叠区 (Mut-R+Mut-F)、右臂 (Mut-F+8R) 与全长 OE-PCR (7F+8R)。",
                            "4. 页面上方展示 DNA/蛋白逐密码子对照与手动拉引物工作台，本卡片节点工作台固定位于页面最下方。",
                        ] {
                            ui.label(RichText::new(line).size(11.3).color(muted));
                            ui.add_space(3.0);
                        }
                    }
                },
            );
            for ma in list_menu_actions {
                actions.push(MutAction::PrimerMenu(ma));
            }
        }

        // ===== NODES 4–7: 4 Paired-Primer Summary Nodes =====
        let empty_pair_specs: [(&str, &str, FlowAccent, f32); 4] = [
            ("mut_pair_left", "🔗 7F + Mut-R 总结 · 左臂扩增", FlowAccent::Green, 172.0),
            ("mut_pair_overlap", "🔗 Mut-R + Mut-F 总结 · 重叠突变对", FlowAccent::Red, 172.0),
            ("mut_pair_right", "🔗 Mut-F + 8R 总结 · 右臂扩增", FlowAccent::Blue, 172.0),
            ("mut_pair_full", "🔗 7F + 8R 总结 · OE-PCR 融合全长", FlowAccent::Teal, 176.0),
        ];

        if let (Some(ref r_snap), Some(ref it)) = (&active_r, &active_item) {
            let mut pair_menu_actions: Vec<PrimerMenuAction> = Vec::new();
            for ps in &pair_summaries {
                let card_h = if ps.node_id == "mut_pair_full" { 176.0 } else { 172.0 };
                let badge = match (ps.amplicon_bp, ps.is_overlap_len) {
                    (Some(v), true) => format!("重叠 {} nt", v),
                    (Some(v), false) => format!("{} bp", v),
                    (None, _) => ps.role_short.to_string(),
                };
                let seq_a_opt = ps.seq_a.clone();
                let seq_b_opt = ps.seq_b.clone();

                draw_flow_card(
                    ui,
                    canvas_rect,
                    &mut self.canvas,
                    ps.node_id,
                    &format!("🔗 {}", ps.title),
                    &badge,
                    ps.accent,
                    336.0,
                    card_h,
                    dark,
                    |ui| {
                        let muted = theme::muted_color(dark);
                        // Row 1: Key chips
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = Vec2::new(4.0, 2.0);
                            match (ps.amplicon_bp, ps.is_overlap_len) {
                                (Some(v), true) => {
                                    theme::chip(ui, &format!("重叠区 {} nt", v), BAD_BG, BAD_FG);
                                }
                                (Some(v), false) => {
                                    theme::chip(ui, &format!("产物 {} bp", v), OK_BG, OK_FG);
                                }
                                (None, _) => {
                                    theme::chip(ui, "待定外侧引物", WARN_BG, WARN_FG);
                                }
                            }
                            if let Some(ta) = ps.suggested_ta {
                                let lbl = if ps.is_overlap_len {
                                    format!("全长 Tm {:.1}°C", ta)
                                } else {
                                    format!("建议 Ta {:.1}°C", ta)
                                };
                                theme::chip(ui, &lbl, MK_BG, MK_FG);
                            }
                            if let Some(dtm) = ps.delta_tm {
                                let hi_warn = dtm.abs() > 5.0;
                                theme::chip(
                                    ui,
                                    &format!("ΔTm {:+.1}°C", dtm),
                                    if hi_warn { WARN_BG } else { IGN_BG },
                                    if hi_warn { WARN_FG } else { IGN_FG },
                                );
                            }
                        });

                        // Row 2: Tm comparison
                        let tm_a_s = ps
                            .tm_a
                            .map(|v| format!("{:.1}°C", v))
                            .unwrap_or_else(|| "—".into());
                        let tm_b_s = ps
                            .tm_b
                            .map(|v| format!("{:.1}°C", v))
                            .unwrap_or_else(|| "—".into());
                        ui.label(
                            RichText::new(format!(
                                "Tm: {} {} / {} {}",
                                ps.slot_a, tm_a_s, ps.slot_b, tm_b_s
                            ))
                            .size(10.6)
                            .monospace()
                            .color(muted),
                        );

                        // Row 3 & 4: Pair details
                        ui.label(RichText::new(&ps.detail_line_1).size(10.6));
                        ui.label(RichText::new(&ps.detail_line_2).size(10.4).color(muted));

                        if let Some(ref w) = ps.warn_note {
                            ui.label(RichText::new(format!("⚠ {}", w)).size(10.1).color(WARN_FG));
                        }

                        // Row 5: Pair actions
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = Vec2::new(4.0, 2.0);
                            if let (Some(ref sa), Some(ref sb)) = (&seq_a_opt, &seq_b_opt) {
                                if ui
                                    .small_button(format!("📋 复制 {}+{}", ps.slot_a, ps.slot_b))
                                    .clicked()
                                {
                                    let tsv = format!(
                                        "{}_{}\t{}\n{}_{}\t{}",
                                        r_snap.gene, ps.slot_a, sa, r_snap.gene, ps.slot_b, sb
                                    );
                                    actions.push(MutAction::CopyText(
                                        tsv,
                                        format!("已复制 {} 引物对 {} + {}", r_snap.gene, ps.slot_a, ps.slot_b),
                                    ));
                                }
                                if ui.small_button("🔗 双引物互补").clicked() {
                                    pair_menu_actions.push(PrimerMenuAction::Complementarity {
                                        name: format!("{}_{}+{}", r_snap.gene, ps.slot_a, ps.slot_b),
                                        seq: sa.clone(),
                                        partner_seq: Some(sb.clone()),
                                    });
                                }
                            }
                            if ps.node_id == "mut_pair_full" && !r_snap.mut_cds_all.is_empty() {
                                if ui.small_button("🧬 Mut CDS→序列管理").clicked() {
                                    actions.push(MutAction::SendMutCdsToManager {
                                        name: format!("{}_{}_MUT_CDS", r_snap.gene, r_snap.tx),
                                        seq: r_snap.mut_cds_all.clone(),
                                        desc: format!("{} ({}) Mutated CDS ({})", r_snap.gene, r_snap.tx, it.mut_tag),
                                    });
                                }
                            }
                        });
                    },
                );
            }
            for ma in pair_menu_actions {
                actions.push(MutAction::PrimerMenu(ma));
            }
        } else {
            for (nid, title, accent, h) in empty_pair_specs {
                draw_flow_card(
                    ui,
                    canvas_rect,
                    &mut self.canvas,
                    nid,
                    title,
                    "待生成",
                    accent,
                    336.0,
                    h,
                    dark,
                    |ui| {
                        let muted = theme::muted_color(dark);
                        ui.label(
                            RichText::new("生成点突变引物后，自动汇总该对引物的产物/重叠长度、Tm、ΔTm、建议退火温度及密码子变化。")
                                .size(11.0)
                                .color(muted),
                        );
                    },
                );
            }
        }

        actions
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

fn build_mut_node_edges(
    active_r: Option<&MutResult>,
    active_item: Option<&MutItem>,
    tx_preview: Option<(&str, &str, usize)>,
    gene_input: &str,
    muts_input: &str,
    pair_summaries: &[MutPairSummary],
) -> Vec<PortEdge> {
    let mut edges = Vec::new();

    // Upstream 1: Gene / Transcript / Custom CDS -> Primer List
    let tx_lbl = if let Some(r) = active_r {
        format!("{} ({})", r.gene, r.tx)
    } else if let Some((g, tx, _)) = tx_preview {
        if g == tx { g.to_string() } else { format!("{} ({})", g, tx) }
    } else if !gene_input.trim().is_empty() {
        gene_input.trim().to_string()
    } else {
        "目标转录本".to_string()
    };
    let tx_sub = if let Some(r) = active_r {
        format!("CDS {} bp", r.cds_len)
    } else if let Some((_, _, len)) = tx_preview {
        format!("CDS {} bp", len)
    } else {
        "输入基因/CDS".to_string()
    };
    edges.push(PortEdge {
        edge: FlowEdge {
            from: "mut_upstream_tx".to_string(),
            to: "mut_primer_list".to_string(),
            label: tx_lbl,
            sublabel: tx_sub,
            color: Color32::from_rgb(45, 120, 225),
            bidirectional: false,
            dashed: active_r.is_none(),
        },
        src_y_frac: 0.50,
        dst_y_frac: 0.26,
    });

    // Upstream 2: Mutation Spec -> Primer List
    let spec_lbl = if let Some(it) = active_item {
        format!("引入 {}", it.mut_tag)
    } else if !muts_input.trim().is_empty() {
        let short: String = muts_input.trim().chars().take(18).collect();
        format!("位点 {}", short)
    } else {
        "点突变位点".to_string()
    };
    let spec_sub = if let Some(it) = active_item {
        let short_aa: String = it.aa.label.chars().take(18).collect();
        short_aa
    } else {
        "SNP / 氨基酸".to_string()
    };
    edges.push(PortEdge {
        edge: FlowEdge {
            from: "mut_upstream_spec".to_string(),
            to: "mut_primer_list".to_string(),
            label: spec_lbl,
            sublabel: spec_sub,
            color: Color32::from_rgb(138, 84, 210),
            bidirectional: false,
            dashed: active_item.is_none(),
        },
        src_y_frac: 0.50,
        dst_y_frac: 0.72,
    });

    // Downstream: Primer List -> 4 Paired-Primer Summary Nodes
    if !pair_summaries.is_empty() {
        for ps in pair_summaries {
            let color = ps.accent.palette(false).0;
            let sub = match (ps.amplicon_bp, ps.is_overlap_len) {
                (Some(v), true) => format!("重叠 {} nt", v),
                (Some(v), false) => format!("{} bp", v),
                (None, _) => ps.role_short.to_string(),
            };
            edges.push(PortEdge {
                edge: FlowEdge {
                    from: "mut_primer_list".to_string(),
                    to: ps.node_id.to_string(),
                    label: format!("{}+{}", ps.slot_a, ps.slot_b),
                    sublabel: sub,
                    color,
                    bidirectional: ps.is_overlap_len,
                    dashed: false,
                },
                src_y_frac: ps.list_port_y,
                dst_y_frac: 0.50,
            });
        }
    } else {
        let placeholder_edges = [
            ("mut_pair_left", "7F+Mut-R", "左臂 PCR", Color32::from_rgb(35, 155, 95), 0.20),
            ("mut_pair_overlap", "Mut-R+Mut-F", "等长重叠", Color32::from_rgb(205, 62, 58), 0.43),
            ("mut_pair_right", "Mut-F+8R", "右臂 PCR", Color32::from_rgb(45, 120, 225), 0.66),
            ("mut_pair_full", "7F+8R", "全长融合", Color32::from_rgb(26, 146, 158), 0.88),
        ];
        for (to_id, lbl, sub, col, y_frac) in placeholder_edges {
            edges.push(PortEdge {
                edge: FlowEdge {
                    from: "mut_primer_list".to_string(),
                    to: to_id.to_string(),
                    label: lbl.to_string(),
                    sublabel: sub.to_string(),
                    color: col,
                    bidirectional: to_id == "mut_pair_overlap",
                    dashed: true,
                },
                src_y_frac: y_frac,
                dst_y_frac: 0.50,
            });
        }
    }

    edges
}
