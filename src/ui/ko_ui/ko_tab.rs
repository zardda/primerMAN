use crate::ko::config::{derive_marker_tails_from_cassette, sanitize_marker_seq, MarkerInfo};
use crate::ko::engine::{DesignOutcome, DesignResult, Primer, PRIMER_ORDER};
use crate::ko::genome::LncInfo;
use crate::ko::report::verdict;
use crate::ko::schematic::build_outcome_svg;
use crate::model::primer::PrimerStrand;
use crate::ui::ko_ui::card_flow::{
    draw_canvas_toolbar, draw_dot_grid, draw_flow_card, draw_flow_edge_with_ports,
    draw_primer_card_menu, CardCanvasState, DbPrimerOption, FlowAccent, FlowEdge, PortEdge,
    PrimerMenuAction,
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
    pub map_spec: Option<crate::model::primer_map::PrimerMapSpec>,
    pub map_ui: crate::ui::whiteboard_ui::PrimerMapUiState,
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
                    map_spec: None,
                    map_ui: crate::ui::whiteboard_ui::PrimerMapUiState::default(),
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
                let map_spec = Some(crate::model::primer_map::build_ko_primer_map(r, None));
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
                    map_spec,
                    map_ui: crate::ui::whiteboard_ui::PrimerMapUiState::default(),
                    outcome: o,
                }
            }
        }
    }

    pub fn rebuild_map_spec(&mut self, ds: Option<&crate::ko::genome::GenomeDataset>) {
        if let DesignOutcome::Ok(r) = &self.outcome {
            self.map_spec = Some(crate::model::primer_map::build_ko_primer_map(r, ds));
            self.map_ui.selected_primer = None;
            self.map_ui.selected_feature = None;
            self.map_ui.selected_amplicon = None;
        } else {
            self.map_spec = None;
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

/// Summary metrics for one paired set of knockout primers (`1F+2R`, `3F+4R`, `5F+6R`, or `7F+8R`).
#[derive(Debug, Clone)]
pub struct KoPairSummary {
    pub node_id: &'static str,
    pub slot_a: &'static str,
    pub slot_b: &'static str,
    pub title: &'static str,
    pub role_short: &'static str,
    pub accent: FlowAccent,
    pub list_port_y: f32,
    pub amplicon_bp: i64,
    pub alt_amplicon_bp: Option<i64>,
    pub delta_bp: Option<i64>,
    pub tm_a: f64,
    pub tm_b: f64,
    pub delta_tm: f64,
    pub suggested_ta: f64,
    pub heterodimer_dg: f64,
    pub cross_run3: usize,
    pub detail_line_1: String,
    pub detail_line_2: String,
    pub warn_note: Option<String>,
}

/// Compute structured pair summaries for all 4 knockout primer pairs (`1F+2R`, `3F+4R`, `5F+6R`, `7F+8R`).
pub fn compute_ko_pair_summaries(r: &DesignResult) -> Vec<KoPairSummary> {
    let find_cross = |a: &str, b: &str| -> (f64, usize) {
        r.cross
            .iter()
            .find(|c| (c.a == a && c.b == b) || (c.a == b && c.b == a))
            .map(|c| (c.dg, c.run3))
            .unwrap_or((0.0, 0))
    };

    let build_pair = |node_id: &'static str,
                      slot_a: &'static str,
                      slot_b: &'static str,
                      title: &'static str,
                      role_short: &'static str,
                      accent: FlowAccent,
                      list_port_y: f32,
                      amplicon_bp: i64,
                      alt_amplicon_bp: Option<i64>,
                      delta_bp: Option<i64>,
                      explicit_het: Option<f64>,
                      detail_line_1: String,
                      detail_line_2: String,
                      warn_note: Option<String>|
     -> KoPairSummary {
        let pa = r.primers.get(slot_a);
        let pb = r.primers.get(slot_b);
        let tm_a = pa.map(|p| p.tm).unwrap_or(0.0);
        let tm_b = pb.map(|p| p.tm).unwrap_or(0.0);
        let delta_tm = (tm_a - tm_b).abs();
        let suggested_ta = (tm_a.min(tm_b) - 3.0).clamp(48.0, 68.0);
        let (cross_dg, cross_run3) = find_cross(slot_a, slot_b);
        let heterodimer_dg = explicit_het.unwrap_or(cross_dg);
        KoPairSummary {
            node_id,
            slot_a,
            slot_b,
            title,
            role_short,
            accent,
            list_port_y,
            amplicon_bp,
            alt_amplicon_bp,
            delta_bp,
            tm_a,
            tm_b,
            delta_tm,
            suggested_ta,
            heterodimer_dg,
            cross_run3,
            detail_line_1,
            detail_line_2,
            warn_note,
        }
    };

    let r2_tail_len = r
        .primers
        .get("2R")
        .and_then(|p| p.tail.as_ref())
        .map(|t| t.len())
        .unwrap_or(r.tails.0.len());
    let f3_tail_len = r
        .primers
        .get("3F")
        .and_then(|p| p.tail.as_ref())
        .map(|t| t.len())
        .unwrap_or(r.tails.1.len());

    let p12_d1 = format!(
        "2R 5' 融合接头 ({}, +{} nt) · 接头ΔTm {:+.1}°C · HP {:.1}",
        r.marker, r2_tail_len, r.tail.dtm_2r, r.tail.hp_2r
    );
    let p12_d2 = if r.keep_2r > 0 {
        format!("2R 伸入基因 5' 端保留 {} bp · 档位 {} bp", r.keep_2r, r.margin2_tier)
    } else {
        format!("2R 距起始位点上游 {} bp · 档位 {} bp", r.margin_2r, r.margin2_tier)
    };
    let p12_warn = if r.keep_2r > 0 {
        Some(format!("2R 保留 {} bp 目标基因 5' 序列", r.keep_2r))
    } else {
        None
    };

    let p34_d1 = format!(
        "3F 5' 融合接头 ({}, +{} nt) · 接头ΔTm {:+.1}°C · HP {:.1}",
        r.marker, f3_tail_len, r.tail.dtm_3f, r.tail.hp_3f
    );
    let p34_d2 = if r.keep_3f > 0 {
        format!("3F 伸入基因 3' 端保留 {} bp · 档位 {} bp", r.keep_3f, r.margin3_tier)
    } else {
        format!("3F 距终止位点下游 {} bp · 档位 {} bp", r.margin_3f, r.margin3_tier)
    };
    let p34_warn = if r.keep_3f > 0 {
        Some(format!("3F 保留 {} bp 目标基因 3' 序列", r.keep_3f))
    } else {
        None
    };

    let s5 = r.primers.get("5F").and_then(|p| p.spec);
    let s6 = r.primers.get("6R").and_then(|p| p.spec);
    let p56_d1 = format!("WT 阳性条带 {} bp · KO 突变体预期无条带（缺失验证）", r.p56_len);
    let p56_d2 = format!(
        "基因组特异命中: 5F={} / 6R={}",
        s5.map(|v| v.to_string()).unwrap_or_else(|| "-".into()),
        s6.map(|v| v.to_string()).unwrap_or_else(|| "-".into())
    );

    let p78_d1 = format!(
        "WT {} bp → KO {} bp (差值 Δ {:+} bp)",
        r.wt_len, r.ko_len, r.delta_len
    );
    let p78_d2 = format!(
        "标记盒 {} 替换插入 {} bp（原基因 {} bp）",
        r.marker, r.insert_len, r.gene_len
    );
    let p78_warn = if r.delta_len.abs() < 300 {
        Some(format!("WT/KO 差值仅 {:+} bp，建议结合 5F–6R 无带共同判定", r.delta_len))
    } else {
        None
    };

    vec![
        build_pair(
            "pair_12",
            "1F",
            "2R",
            "1F + 2R 总结 · 上游同源臂 P1",
            "上游臂 P1",
            FlowAccent::Green,
            0.20,
            r.p1_len,
            None,
            None,
            Some(r.het12),
            p12_d1,
            p12_d2,
            p12_warn,
        ),
        build_pair(
            "pair_34",
            "3F",
            "4R",
            "3F + 4R 总结 · 下游同源臂 P2",
            "下游臂 P2",
            FlowAccent::Blue,
            0.43,
            r.p2_len,
            None,
            None,
            Some(r.het34),
            p34_d1,
            p34_d2,
            p34_warn,
        ),
        build_pair(
            "pair_56",
            "5F",
            "6R",
            "5F + 6R 总结 · 基因内部验证",
            "基因内检",
            FlowAccent::Amber,
            0.66,
            r.p56_len,
            None,
            None,
            Some(r.het56),
            p56_d1,
            p56_d2,
            None,
        ),
        build_pair(
            "pair_78",
            "7F",
            "8R",
            "7F + 8R 总结 · 外侧全长验证",
            "外侧验证",
            FlowAccent::Teal,
            0.88,
            r.wt_len,
            Some(r.ko_len),
            Some(r.delta_len),
            None,
            p78_d1,
            p78_d2,
            p78_warn,
        ),
    ]
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CustomMarkerInputMode {
    FromFullCassette,
    DirectTails,
}

pub struct CustomMarkerModalState {
    pub open: bool,
    pub mode: CustomMarkerInputMode,
    pub id_input: String,
    pub label_input: String,
    pub cassette_seq: String,
    pub overlap_len: usize,
    pub tail_2r_input: String,
    pub tail_3f_input: String,
    pub insert_len_input: usize,
    pub error_msg: String,
}

impl Default for CustomMarkerModalState {
    fn default() -> Self {
        Self {
            open: false,
            mode: CustomMarkerInputMode::FromFullCassette,
            id_input: String::new(),
            label_input: String::new(),
            cassette_seq: String::new(),
            overlap_len: 26,
            tail_2r_input: String::new(),
            tail_3f_input: String::new(),
            insert_len_input: 1200,
            error_msg: String::new(),
        }
    }
}

impl CustomMarkerModalState {
    pub fn open_empty(&mut self) {
        self.open = true;
        self.mode = CustomMarkerInputMode::FromFullCassette;
        self.id_input.clear();
        self.label_input.clear();
        self.cassette_seq.clear();
        self.tail_2r_input.clear();
        self.tail_3f_input.clear();
        self.insert_len_input = 1200;
        self.error_msg.clear();
    }

    pub fn prefill_from_sequence(&mut self, name: &str, raw_seq: &str) {
        let clean = sanitize_marker_seq(raw_seq);
        self.open = true;
        self.mode = CustomMarkerInputMode::FromFullCassette;
        if self.id_input.trim().is_empty() {
            let short: String = name
                .chars()
                .filter(|c| c.is_ascii_alphanumeric() || *c == '_' || *c == '-')
                .take(18)
                .collect();
            self.id_input = if short.is_empty() {
                "CUSTOM_SEQ".to_string()
            } else {
                short
            };
        }
        if self.label_input.trim().is_empty() {
            self.label_input = name.to_string();
        }
        self.cassette_seq = clean.clone();
        if let Ok((t2r, t3f, len)) = derive_marker_tails_from_cassette(&clean, self.overlap_len) {
            self.tail_2r_input = t2r;
            self.tail_3f_input = t3f;
            self.insert_len_input = len;
            self.error_msg.clear();
        }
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
    AddCustomMarker {
        id: String,
        label: String,
        tail_2r: String,
        tail_3f: String,
        insert_len: usize,
    },
    DeleteCustomMarker {
        id: String,
    },
    ImportActiveSeqForMarker,
    PrimerMenu(PrimerMenuAction),
    ExportGraphToWhiteboard {
        gene_idx: usize,
    },
    ExportInteractiveMd {
        gene_idx: usize,
    },
    AppendInteractiveMd {
        gene_idx: usize,
    },
    SaveInteractiveMdFile {
        gene_idx: usize,
    },
    SendRawSeqToManager {
        name: String,
        desc: String,
        seq: String,
    },
    SendToGenomeBrowser {
        gene_idx: usize,
    },
}

pub struct KoTabState {
    pub gids_input: String,
    pub selected_marker: String,
    pub last_ignore: String,
    pub status: String,
    pub busy: bool,
    pub auto_sync_md: bool,
    pub cards: Vec<KoCardState>,
    pub active_gene_idx: usize,
    pub canvas: CardCanvasState,
    pub lnc_modal: LncModalState,
    pub custom_marker_modal: CustomMarkerModalState,
}

impl Default for KoTabState {
    fn default() -> Self {
        Self {
            gids_input: String::new(),
            selected_marker: "HTK".to_string(),
            last_ignore: String::new(),
            status: String::new(),
            busy: false,
            cards: Vec::new(),
            active_gene_idx: 0,
            canvas: CardCanvasState::default(),
            lnc_modal: LncModalState::default(),
            custom_marker_modal: CustomMarkerModalState::default(),
            auto_sync_md: false,
        }
    }
}

fn ko_default_layout(canvas: &mut CardCanvasState, key: &str) {
    canvas.layout_key = key.to_string();
    canvas.positions.clear();
    canvas.sizes.clear();
    canvas.dragging_card = None;
    canvas.resizing_card = None;
    // Column 1: Upstream option nodes (target gene + marker/custom sequence interface)
    canvas
        .positions
        .insert("upstream_gene".to_string(), Pos2::new(12.0, 14.0));
    canvas
        .positions
        .insert("upstream_marker".to_string(), Pos2::new(12.0, 302.0));
    // Column 2: Unified 8-primer list node (1F–8R grouped into 4 pairs)
    canvas
        .positions
        .insert("primer_list".to_string(), Pos2::new(378.0, 14.0));
    // Column 3: 4 paired-primer summary nodes (one per primer pair)
    canvas
        .positions
        .insert("pair_12".to_string(), Pos2::new(902.0, 14.0));
    canvas
        .positions
        .insert("pair_34".to_string(), Pos2::new(902.0, 198.0));
    canvas
        .positions
        .insert("pair_56".to_string(), Pos2::new(902.0, 382.0));
    canvas
        .positions
        .insert("pair_78".to_string(), Pos2::new(902.0, 566.0));
}

fn slot_role_meta(slot: &str) -> (&'static str, FlowAccent, PrimerStrand, &'static str) {
    match slot {
        "1F" => ("上游臂正向", FlowAccent::Green, PrimerStrand::Sense, "2R"),
        "2R" => ("上游臂反向 + 接头", FlowAccent::Green, PrimerStrand::AntiSense, "1F"),
        "3F" => ("下游臂正向 + 接头", FlowAccent::Blue, PrimerStrand::Sense, "4R"),
        "4R" => ("下游臂反向", FlowAccent::Blue, PrimerStrand::AntiSense, "3F"),
        "5F" => ("基因内检正向", FlowAccent::Amber, PrimerStrand::Sense, "6R"),
        "6R" => ("基因内检反向", FlowAccent::Amber, PrimerStrand::AntiSense, "5F"),
        "7F" => ("外侧验证正向", FlowAccent::Teal, PrimerStrand::Sense, "8R"),
        "8R" => ("外侧验证反向", FlowAccent::Teal, PrimerStrand::AntiSense, "7F"),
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

        // Ensure a valid marker is selected by default (preferring built-in HTK)
        if !markers.iter().any(|m| m.id == self.selected_marker) {
            if let Some(first) = markers.first() {
                self.selected_marker = first.id.clone();
            }
        }
        if !self.cards.is_empty() && self.active_gene_idx >= self.cards.len() {
            self.active_gene_idx = 0;
        }

        // Snapshot active gene outcome (if any) so canvas nodes stay live both before & after design
        let active_idx = self.active_gene_idx;
        let active_ok: Option<DesignResult> = self.cards.get(active_idx).and_then(|c| match &c.outcome {
            DesignOutcome::Ok(r) => Some(r.clone()),
            _ => None,
        });
        let active_fail_msg: Option<(String, String)> =
            self.cards.get(active_idx).and_then(|c| match &c.outcome {
                DesignOutcome::Failed(f) => Some((f.gene.clone(), f.error.clone())),
                _ => None,
            });
        let active_lnc_info: Option<LncInfo> = self
            .cards
            .get(active_idx)
            .and_then(|c| if c.has_lnc { c.lnc_info.clone() } else { None });
        let active_card_tag: Option<String> = self.cards.get(active_idx).and_then(|c| c.tag.clone());
        let active_tex: Option<TextureHandle> = self
            .cards
            .get_mut(active_idx)
            .and_then(|c| c.ensure_texture(ctx).cloned());

        let layout_key = "ko_node_workspace_v2";
        if self.canvas.layout_key != layout_key {
            ko_default_layout(&mut self.canvas, layout_key);
        }

        // Canvas top toolbar
        let toolbar_title = match &active_ok {
            Some(r) => format!(
                "🧩 敲除引物卡片节点工作台 · {} ({})",
                r.gene, r.marker
            ),
            None => "🧩 敲除引物卡片节点工作台（上游选项 → 8条引物列表 → 成对引物总结）".to_string(),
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
            ko_default_layout(&mut self.canvas, layout_key);
        }
        if export_wb {
            if active_ok.is_some() {
                actions.push(KoAction::ExportGraphToWhiteboard {
                    gene_idx: active_idx,
                });
            } else {
                self.status = "请先生成引物，再导出连线卡片到白板 (.md)".to_string();
            }
        }
        if export_md {
            if active_ok.is_some() {
                actions.push(KoAction::ExportInteractiveMd {
                    gene_idx: active_idx,
                });
            } else {
                self.status = "请先生成敲除引物，再生成交互式 MD 图谱".to_string();
            }
        }
        if send_browser {
            if active_ok.is_some() {
                actions.push(KoAction::SendToGenomeBrowser {
                    gene_idx: active_idx,
                });
            } else {
                self.status = "请先生成敲除引物，再置入基因组浏览器".to_string();
            }
        }

        // Compact multi-gene result switcher bar when >1 genes designed
        if self.cards.len() > 1 {
            ui.add_space(4.0);
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new("切换设计结果基因：").size(12.0).strong().color(muted));
                for (gi, c) in self.cards.iter().enumerate() {
                    let dot = if c.failed || c.miss { "✖" } else { "●" };
                    let lbl = format!("{} {} ({})", dot, c.gene, c.marker);
                    if ui.selectable_label(self.active_gene_idx == gi, lbl).clicked() {
                        self.active_gene_idx = gi;
                    }
                }
            });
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

        // Pre-seed node sizes so edge port anchors align accurately from frame 1
        let node_defaults: [(&str, Vec2); 7] = [
            ("upstream_gene", Vec2::new(320.0, 274.0)),
            ("upstream_marker", Vec2::new(320.0, 440.0)),
            ("primer_list", Vec2::new(478.0, 728.0)),
            ("pair_12", Vec2::new(336.0, 172.0)),
            ("pair_34", Vec2::new(336.0, 172.0)),
            ("pair_56", Vec2::new(336.0, 172.0)),
            ("pair_78", Vec2::new(336.0, 176.0)),
        ];
        for (nid, sz) in node_defaults {
            self.canvas.sizes.entry(nid.to_string()).or_insert(sz);
        }

        let pair_summaries: Vec<KoPairSummary> = active_ok
            .as_ref()
            .map(compute_ko_pair_summaries)
            .unwrap_or_default();

        // Draw directed node edges beneath cards
        let edges = build_ko_node_edges(
            active_ok.as_ref(),
            &self.selected_marker,
            markers,
            &pair_summaries,
        );
        for pe in &edges {
            let src_r = self
                .canvas
                .card_screen_rect(canvas_rect.min, &pe.edge.from, Vec2::new(340.0, 180.0));
            let dst_r = self
                .canvas
                .card_screen_rect(canvas_rect.min, &pe.edge.to, Vec2::new(340.0, 180.0));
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

        // ===== NODE 1: Upstream Target Gene & Design Control Card =====
        let ok_n = self.ok_count();
        let busy = self.busy;
        let can_go = !busy && !self.selected_marker.is_empty();
        let active_marker_clone = self.selected_marker.clone();
        let gene_badge = match &active_ok {
            Some(r) => format!("{} · {}", r.gene, active_card_tag.as_deref().unwrap_or("可用")),
            None => "上游输入".to_string(),
        };

        {
            let canvas = &mut self.canvas;
            let gids_input = &mut self.gids_input;
            let last_ignore = &mut self.last_ignore;
            let status = &self.status;

            draw_flow_card(
                ui,
                canvas_rect,
                canvas,
                "upstream_gene",
                "🎯 上游选项卡 · 目标基因",
                &gene_badge,
                FlowAccent::Navy,
                320.0,
                274.0,
                dark,
                |ui| {
                    let muted = theme::muted_color(dark);
                    ui.label(
                        RichText::new("基因号（支持多个，空格/逗号分隔）")
                            .size(11.6)
                            .strong(),
                    );
                    let placeholder = if !sample_genes.is_empty() {
                        format!(
                            "例如：{}",
                            sample_genes
                                .iter()
                                .take(2)
                                .cloned()
                                .collect::<Vec<_>>()
                                .join(" ")
                        )
                    } else {
                        "例如：FG2G33560 FG1G15140".to_string()
                    };
                    let resp = ui.add_sized(
                        [ui.available_width(), 30.0],
                        egui::TextEdit::singleline(gids_input)
                            .hint_text(placeholder)
                            .font(FontId::monospace(13.0))
                            .margin(Margin::symmetric(8, 6)),
                    );
                    if resp.lost_focus()
                        && ui.input(|i| i.key_pressed(egui::Key::Enter))
                        && can_go
                    {
                        last_ignore.clear();
                        actions.push(KoAction::RunDesign {
                            gids: gids_input.clone(),
                            prompt_lnc: true,
                            ignore_tx: String::new(),
                        });
                    }

                    if !sample_genes.is_empty() {
                        ui.add_space(3.0);
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = Vec2::new(4.0, 2.0);
                            ui.label(RichText::new("示例:").size(10.8).color(muted));
                            for sg in sample_genes.iter().take(3) {
                                if ui.small_button(RichText::new(sg).monospace().size(10.6)).clicked() {
                                    *gids_input = sg.clone();
                                }
                            }
                        });
                    }

                    ui.add_space(6.0);
                    ui.horizontal_wrapped(|ui| {
                        ui.spacing_mut().item_spacing = Vec2::new(5.0, 4.0);
                        if theme::primary_btn(
                            ui,
                            &format!("⚡ 生成 8 条引物 ({})", active_marker_clone),
                            can_go,
                        )
                        .clicked()
                        {
                            last_ignore.clear();
                            actions.push(KoAction::RunDesign {
                                gids: gids_input.clone(),
                                prompt_lnc: true,
                                ignore_tx: String::new(),
                            });
                        }
                    });

                    ui.add_space(4.0);
                    ui.horizontal_wrapped(|ui| {
                        ui.spacing_mut().item_spacing = Vec2::new(4.0, 3.0);
                        if ui
                            .add_enabled(ok_n > 0 && !busy, egui::Button::new(RichText::new("导出 Excel").size(11.0)))
                            .clicked()
                        {
                            actions.push(KoAction::ExportXlsx);
                        }
                        if ui
                            .add_enabled(ok_n > 0 && !busy, egui::Button::new(RichText::new("导出 CSV").size(11.0)))
                            .clicked()
                        {
                            actions.push(KoAction::ExportCsv);
                        }
                        if ui
                            .add_enabled(ok_n > 0 && !busy, egui::Button::new(RichText::new("复制全部").size(11.0)))
                            .clicked()
                        {
                            actions.push(KoAction::CopyAllSeqs);
                        }
                        if ui
                            .add_enabled(!busy, egui::Button::new(RichText::new("清空").size(11.0)))
                            .clicked()
                        {
                            actions.push(KoAction::Clear);
                        }
                    });

                    ui.add_space(4.0);
                    if let Some(ref r) = active_ok {
                        ui.separator();
                        ui.label(
                            RichText::new(format!(
                                "位点：{}:{}-{} ({}) · {} bp",
                                r.seqid, r.start, r.end, r.strand, r.gene_len
                            ))
                            .size(10.8)
                            .monospace()
                            .color(muted),
                        );
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = Vec2::new(4.0, 2.0);
                            if let Some(ref info) = active_lnc_info {
                                if ui.small_button("⚠ 忽略 lncRNA").clicked() {
                                    actions.push(KoAction::OpenLncModal { info: info.clone() });
                                }
                            }
                            if !r.warnings.is_empty() {
                                ui.label(
                                    RichText::new(format!("⚠ {} 条提示", r.warnings.len()))
                                        .size(10.6)
                                        .color(WARN_FG),
                                )
                                .on_hover_text(r.warnings.join("\n"));
                            }
                        });
                    }

                    if busy || !status.is_empty() {
                        ui.add_space(2.0);
                        ui.horizontal(|ui| {
                            if busy {
                                ui.add(egui::Spinner::new().size(13.0));
                            }
                            ui.label(
                                RichText::new(status)
                                    .size(10.8)
                                    .color(if dark {
                                        theme::TEXT_DARK
                                    } else {
                                        Color32::from_rgb(0x4B, 0x5B, 0x6E)
                                    }),
                            );
                        });
                    }
                },
            );
        }

        // ===== NODE 2: Upstream Selection Marker / Custom Sequence Interface Card =====
        let mut open_custom_marker_modal = false;
        let marker_badge = markers
            .iter()
            .find(|m| m.id == self.selected_marker)
            .map(|m| format!("{} · {} bp", m.id, m.insert_len))
            .unwrap_or_else(|| "未选择".to_string());

        {
            let canvas = &mut self.canvas;
            let selected_marker = &mut self.selected_marker;
            let status = &mut self.status;

            draw_flow_card(
                ui,
                canvas_rect,
                canvas,
                "upstream_marker",
                "🧬 上游选项卡 · 标记盒 / 其他序列接口",
                &marker_badge,
                FlowAccent::Purple,
                320.0,
                440.0,
                dark,
                |ui| {
                    let muted = theme::muted_color(dark);
                    ui.label(
                        RichText::new("内置 HTK / G418，或接入任意抗性/标签/自定义序列：")
                            .size(11.0)
                            .color(muted),
                    );
                    ui.add_space(4.0);

                    egui::ScrollArea::vertical()
                        .id_salt("ko_marker_node_list_scroll")
                        .max_height((ui.available_height() - 112.0).max(84.0))
                        .auto_shrink([false, false])
                        .show(ui, |ui| {
                            for mk in markers {
                                let is_sel = *selected_marker == mk.id;
                                let tile_bg = if is_sel {
                                    if dark {
                                        Color32::from_rgb(48, 36, 74)
                                    } else {
                                        Color32::from_rgb(241, 234, 255)
                                    }
                                } else if dark {
                                    Color32::from_rgb(24, 29, 38)
                                } else {
                                    Color32::from_rgb(249, 250, 253)
                                };
                                let border_col = if is_sel {
                                    Color32::from_rgb(138, 84, 210)
                                } else {
                                    theme::border_color(dark)
                                };

                                egui::Frame::new()
                                    .fill(tile_bg)
                                    .stroke(Stroke::new(if is_sel { 1.6_f32 } else { 1.0_f32 }, border_col))
                                    .corner_radius(CornerRadius::same(7))
                                    .inner_margin(Margin::symmetric(8, 5))
                                    .show(ui, |ui| {
                                        ui.horizontal(|ui| {
                                            let title = if mk.label.is_empty() {
                                                mk.id.clone()
                                            } else {
                                                format!("{} · {}", mk.id, mk.label)
                                            };
                                            if ui
                                                .selectable_label(
                                                    is_sel,
                                                    RichText::new(title).size(12.2).strong(),
                                                )
                                                .clicked()
                                            {
                                                *selected_marker = mk.id.clone();
                                                *status = format!("已切换筛选标记盒：{}", mk.id);
                                            }
                                            ui.with_layout(
                                                egui::Layout::right_to_left(egui::Align::Center),
                                                |ui| {
                                                    if !mk.is_builtin {
                                                        if ui
                                                            .small_button("✕")
                                                            .on_hover_text("删除此自定义序列")
                                                            .clicked()
                                                        {
                                                            actions.push(KoAction::DeleteCustomMarker {
                                                                id: mk.id.clone(),
                                                            });
                                                        }
                                                        theme::chip(ui, "自定义", WARN_BG, WARN_FG);
                                                    } else {
                                                        theme::chip(ui, "内置", MK_BG, MK_FG);
                                                    }
                                                },
                                            );
                                        });
                                        ui.label(
                                            RichText::new(format!(
                                                "2R 5' +{} nt · 3F 5' +{} nt · 插入 {} bp",
                                                mk.tail_2r_len, mk.tail_3f_len, mk.insert_len
                                            ))
                                            .size(10.5)
                                            .monospace()
                                            .color(muted),
                                        );
                                    });
                                ui.add_space(4.0);
                            }
                        });

                    ui.add_space(4.0);
                    ui.horizontal_wrapped(|ui| {
                        ui.spacing_mut().item_spacing = Vec2::new(5.0, 3.0);
                        if theme::mini_btn(ui, "➕ 添加自定义序列 / 标记盒…", dark).clicked() {
                            open_custom_marker_modal = true;
                        }
                        if theme::mini_btn(ui, "📥 从序列管理导入", dark)
                            .on_hover_text("将「序列管理」当前打开的 DNA 序列作为插入标记盒自动截取 2R/3F 融合接头")
                            .clicked()
                        {
                            actions.push(KoAction::ImportActiveSeqForMarker);
                        }
                    });

                    // Live readout of selected marker 5' tails
                    if let Some(mk) = markers.iter().find(|m| m.id == *selected_marker) {
                        ui.add_space(5.0);
                        ui.separator();
                        ui.label(
                            RichText::new(format!("当前连接接头 ({})：", mk.id))
                                .size(10.8)
                                .strong()
                                .color(muted),
                        );
                        ui.add(
                            egui::Label::new(
                                RichText::new(format!("2R 5': {}", mk.tail_2r))
                                    .monospace()
                                    .size(10.2)
                                    .color(if dark {
                                        Color32::from_rgb(198, 152, 255)
                                    } else {
                                        Color32::from_rgb(120, 52, 188)
                                    }),
                            )
                            .selectable(true),
                        );
                        ui.add(
                            egui::Label::new(
                                RichText::new(format!("3F 5': {}", mk.tail_3f))
                                    .monospace()
                                    .size(10.2)
                                    .color(if dark {
                                        Color32::from_rgb(198, 152, 255)
                                    } else {
                                        Color32::from_rgb(120, 52, 188)
                                    }),
                            )
                            .selectable(true),
                        );
                    }
                },
            );
        }

        if open_custom_marker_modal {
            self.custom_marker_modal.open_empty();
        }

        // ===== NODE 3: Unified 8-Primer List Node (1F–8R grouped by 4 pairs) =====
        let list_badge = match &active_ok {
            Some(r) => format!("8 条引物 · {} · {}", r.gene, r.marker),
            None => "等待生成 · 1F–8R".to_string(),
        };

        {
            let canvas = &mut self.canvas;
            let mut menu_actions = Vec::new();

            draw_flow_card(
                ui,
                canvas_rect,
                canvas,
                "primer_list",
                "📋 8 条敲除引物列表节点 (1F–8R)",
                &list_badge,
                FlowAccent::Blue,
                478.0,
                728.0,
                dark,
                |ui| {
                    let muted = theme::muted_color(dark);

                    if let Some(ref r_snap) = active_ok {
                        // Top batch-copy / import toolbar inside the 8-primer list node
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = Vec2::new(4.0, 3.0);
                            if ui.small_button("📋 复制表格(TSV)").clicked() {
                                let mut lines = vec![
                                    "引物名称\t槽位\t配对组\t完整序列(5'->3')\t长度(nt)\tTm(°C)\tGC(%)\t特异序列(无接头)".to_string(),
                                ];
                                for &slot in &PRIMER_ORDER {
                                    if let Some(p) = r_snap.primers.get(slot) {
                                        let grp = match slot {
                                            "1F" | "2R" => "P1(1F+2R)",
                                            "3F" | "4R" => "P2(3F+4R)",
                                            "5F" | "6R" => "内检(5F+6R)",
                                            _ => "外检(7F+8R)",
                                        };
                                        lines.push(format!(
                                            "{}_{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\t{}",
                                            r_snap.gene,
                                            slot,
                                            slot,
                                            grp,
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
                            if ui.small_button("📋 复制全长").clicked() {
                                let seqs: Vec<String> = PRIMER_ORDER
                                    .iter()
                                    .filter_map(|k| r_snap.primers.get(*k).map(|p| p.full_seq().to_string()))
                                    .collect();
                                actions.push(KoAction::CopyText(
                                    seqs.join("\n"),
                                    format!("已复制 {} 8 条全长引物序列（含 2R/3F 融合接头）", r_snap.gene),
                                ));
                            }
                            if ui.small_button("📋 复制特异区").clicked() {
                                let seqs: Vec<String> = PRIMER_ORDER
                                    .iter()
                                    .filter_map(|k| r_snap.primers.get(*k).map(|p| p.seq.clone()))
                                    .collect();
                                actions.push(KoAction::CopyText(
                                    seqs.join("\n"),
                                    format!("已复制 {} 8 条特异引物序列（可直接粘进 Primer-BLAST）", r_snap.gene),
                                ));
                            }
                            if ui.small_button("📥 全部入库").clicked() {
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
                            if let Some(ref tex) = active_tex {
                                if ui.small_button("🔍 放大位置图").clicked() {
                                    actions.push(KoAction::ZoomSvg {
                                        title: format!("{} 8 条敲除引物位置图示", r_snap.gene),
                                        texture: tex.clone(),
                                    });
                                }
                            }
                        });

                        ui.add_space(4.0);
                        ui.separator();
                        ui.add_space(3.0);

                        // 8 primers grouped cleanly into 4 color-coded pairs matching the 4 summary nodes
                        let pair_groups: [(&str, &str, &str, FlowAccent); 4] = [
                            ("1F", "2R", "配对 1 · 上游同源臂 P1 (1F + 2R) →", FlowAccent::Green),
                            ("3F", "4R", "配对 2 · 下游同源臂 P2 (3F + 4R) →", FlowAccent::Blue),
                            ("5F", "6R", "配对 3 · 基因内部验证 (5F + 6R) →", FlowAccent::Amber),
                            ("7F", "8R", "配对 4 · 外侧全长验证 (7F + 8R) →", FlowAccent::Teal),
                        ];

                        egui::ScrollArea::vertical()
                            .id_salt(("ko_8_primer_list_scroll", &r_snap.gene))
                            .max_height((ui.available_height() - 6.0).max(90.0))
                            .auto_shrink([false, false])
                            .show(ui, |ui| {
                                for (sa, sb, group_title, accent) in pair_groups {
                                    let (accent_col, group_hdr_bg, _) = accent.palette(dark);
                                    egui::Frame::new()
                                        .fill(if dark {
                                            Color32::from_rgb(23, 28, 36)
                                        } else {
                                            Color32::from_rgb(248, 250, 253)
                                        })
                                        .stroke(Stroke::new(1.1_f32, accent_col.linear_multiply(0.75)))
                                        .corner_radius(CornerRadius::same(7))
                                        .inner_margin(Margin::symmetric(7, 5))
                                        .show(ui, |ui| {
                                            // Pair header strip
                                            egui::Frame::new()
                                                .fill(group_hdr_bg)
                                                .corner_radius(CornerRadius::same(4))
                                                .inner_margin(Margin::symmetric(6, 2))
                                                .show(ui, |ui| {
                                                    ui.horizontal(|ui| {
                                                        ui.label(
                                                            RichText::new(group_title)
                                                                .size(11.0)
                                                                .strong()
                                                                .color(accent_col),
                                                        );
                                                    });
                                                });
                                            ui.add_space(3.0);

                                            for slot in [sa, sb] {
                                                let Some(p) = r_snap.primers.get(slot) else {
                                                    continue;
                                                };
                                                let (role_lbl, _, strand, partner_slot) = slot_role_meta(slot);
                                                let partner_seq = r_snap
                                                    .primers
                                                    .get(partner_slot)
                                                    .map(|pp| pp.full_seq().to_string());
                                                let cands = r_snap
                                                    .candidates
                                                    .get(slot)
                                                    .cloned()
                                                    .unwrap_or_default();
                                                let active_cand_idx = cands
                                                    .iter()
                                                    .position(|c| c.seq.eq_ignore_ascii_case(&p.seq));
                                                let selected_label = match active_cand_idx {
                                                    Some(0) => format!("#1 ★ · {:.1}°C", p.tm),
                                                    Some(ci) => format!("#{} · {:.1}°C", ci + 1, p.tm),
                                                    None => format!("自定义 · {:.1}°C", p.tm),
                                                };

                                                // Row top: slot chip + role + candidate/DB dropdown + quick stats
                                                ui.horizontal_wrapped(|ui| {
                                                    ui.spacing_mut().item_spacing = Vec2::new(5.0, 2.0);
                                                    theme::chip(
                                                        ui,
                                                        slot,
                                                        group_hdr_bg,
                                                        accent_col,
                                                    );
                                                    ui.label(
                                                        RichText::new(role_lbl)
                                                            .size(10.6)
                                                            .color(muted),
                                                    );
                                                    egui::ComboBox::from_id_salt((
                                                        "ko_list_slot_combo",
                                                        &r_snap.gene,
                                                        slot,
                                                    ))
                                                    .selected_text(RichText::new(selected_label).size(10.6))
                                                    .width(126.0)
                                                    .show_ui(ui, |ui| {
                                                        ui.label(
                                                            RichText::new(format!("算法候选 ({} 条)", cands.len()))
                                                                .size(10.6)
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
                                                                    gene_idx: active_idx,
                                                                    slot: slot.to_string(),
                                                                    cand_idx: ci,
                                                                });
                                                            }
                                                        }
                                                        if !db_primers.is_empty() {
                                                            ui.separator();
                                                            ui.label(
                                                                RichText::new(format!("引物库 ({} 条)", db_primers.len()))
                                                                    .size(10.6)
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
                                                                        gene_idx: active_idx,
                                                                        slot: slot.to_string(),
                                                                        db_name: dbp.name.clone(),
                                                                        db_seq: dbp.sequence.clone(),
                                                                    });
                                                                }
                                                            }
                                                        }
                                                    });

                                                    let spec_s = p
                                                        .spec
                                                        .map(|n| format!("命中{}", n))
                                                        .unwrap_or_else(|| "命中-".into());
                                                    ui.label(
                                                        RichText::new(format!(
                                                            "{}nt · GC {:.0}% · HP {:.1} · {}",
                                                            p.full_seq().len(),
                                                            p.gc,
                                                            p.hp,
                                                            spec_s
                                                        ))
                                                        .size(10.3)
                                                        .monospace()
                                                        .color(muted),
                                                    );
                                                });

                                                // Sequence strip (purple 5' marker tail + specific seq)
                                                egui::ScrollArea::horizontal()
                                                    .id_salt(("ko_list_seq", &r_snap.gene, slot))
                                                    .auto_shrink([false, true])
                                                    .show(ui, |ui| {
                                                        ui.add(
                                                            egui::Label::new(format_primer_seq_job(p, dark))
                                                                .selectable(true)
                                                                .wrap_mode(egui::TextWrapMode::Extend),
                                                        );
                                                    });

                                                // Primer DB action menu
                                                let primer_full_name = format!("{}_{}", r_snap.gene, slot);
                                                let note = format!(
                                                    "KO {} {} ({} | Tm {:.1}C)",
                                                    r_snap.gene, slot, r_snap.marker, p.tm
                                                );
                                                ui.push_id(("ko_list_menu", &r_snap.gene, slot), |ui| {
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
                                                });

                                                if slot == sa {
                                                    ui.add_space(2.0);
                                                    ui.separator();
                                                    ui.add_space(2.0);
                                                }
                                            }
                                        });
                                    ui.add_space(5.0);
                                }
                            });
                    } else if let Some((fgene, ferr)) = &active_fail_msg {
                        ui.label(
                            RichText::new(format!("✖ {} 自动设计失败", fgene))
                                .size(13.0)
                                .strong()
                                .color(BAD_FG),
                        );
                        ui.add_space(4.0);
                        theme::code_frame(dark, true).show(ui, |ui| {
                            ui.label(
                                RichText::new(ferr)
                                    .monospace()
                                    .size(11.5)
                                    .color(if dark {
                                        CODE_ERR_TEXT_DARK
                                    } else {
                                        CODE_ERR_TEXT_LIGHT
                                    }),
                            );
                        });
                    } else {
                        // Clean structural placeholder showing all 8 slots grouped into 4 pairs
                        ui.label(
                            RichText::new("在左侧「目标基因」输入基因号并选择「标记盒 / 自定义序列」后点击生成，此处将自动输出全部 8 条敲除引物并与右侧 4 个成对总结节点实时联动：")
                                .size(11.5)
                                .color(muted),
                        );
                        ui.add_space(8.0);
                        let placeholder_pairs = [
                            ("1F", "2R (+5'融合接头)", "配对 1 · 上游同源臂 P1", FlowAccent::Green),
                            ("3F (+5'融合接头)", "4R", "配对 2 · 下游同源臂 P2", FlowAccent::Blue),
                            ("5F", "6R", "配对 3 · 基因内部验证", FlowAccent::Amber),
                            ("7F", "8R", "配对 4 · 外侧全长验证 (WT/KO)", FlowAccent::Teal),
                        ];
                        for (a, b, grp, accent) in placeholder_pairs {
                            let (acol, abg, _) = accent.palette(dark);
                            egui::Frame::new()
                                .fill(if dark {
                                    Color32::from_rgb(24, 29, 38)
                                } else {
                                    Color32::from_rgb(248, 250, 253)
                                })
                                .stroke(Stroke::new(1.0_f32, acol.linear_multiply(0.65)))
                                .corner_radius(CornerRadius::same(7))
                                .inner_margin(Margin::symmetric(10, 8))
                                .show(ui, |ui| {
                                    ui.label(RichText::new(grp).size(11.6).strong().color(acol));
                                    ui.add_space(4.0);
                                    ui.horizontal_wrapped(|ui| {
                                        theme::chip(ui, a, abg, acol);
                                        ui.label(RichText::new("＋").size(11.5).color(muted));
                                        theme::chip(ui, b, abg, acol);
                                        ui.label(RichText::new("→ 连接右侧成对总结节点").size(10.8).color(muted));
                                    });
                                });
                            ui.add_space(8.0);
                        }
                    }
                },
            );

            for ma in menu_actions {
                actions.push(KoAction::PrimerMenu(ma));
            }
        }

        // ===== NODES 4–7: Four Paired-Primer Summary Nodes (1F+2R, 3F+4R, 5F+6R, 7F+8R) =====
        let empty_pair_specs: [(&str, &str, FlowAccent, f32); 4] = [
            ("pair_12", "🔗 1F + 2R 总结 · 上游同源臂 P1", FlowAccent::Green, 172.0),
            ("pair_34", "🔗 3F + 4R 总结 · 下游同源臂 P2", FlowAccent::Blue, 172.0),
            ("pair_56", "🔗 5F + 6R 总结 · 基因内部验证", FlowAccent::Amber, 172.0),
            ("pair_78", "🔗 7F + 8R 总结 · 外侧全长验证", FlowAccent::Teal, 176.0),
        ];

        if let Some(ref r_snap) = active_ok {
            let mut pair_menu_actions = Vec::new();
            for ps in &pair_summaries {
                let badge = if let Some(d) = ps.delta_bp {
                    format!("Δ {:+} bp", d)
                } else {
                    format!("{} bp", ps.amplicon_bp)
                };
                let card_h = if ps.node_id == "pair_78" { 176.0 } else { 172.0 };
                let seq_a = r_snap
                    .primers
                    .get(ps.slot_a)
                    .map(|p| p.full_seq().to_string())
                    .unwrap_or_default();
                let seq_b = r_snap
                    .primers
                    .get(ps.slot_b)
                    .map(|p| p.full_seq().to_string())
                    .unwrap_or_default();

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
                        // Row 1: Key metrics chips
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = Vec2::new(4.0, 2.0);
                            if let Some(ko_bp) = ps.alt_amplicon_bp {
                                theme::chip(
                                    ui,
                                    &format!("WT {} / KO {} bp", ps.amplicon_bp, ko_bp),
                                    if ps.delta_bp.unwrap_or(0).abs() >= 300 {
                                        OK_BG
                                    } else {
                                        WARN_BG
                                    },
                                    if ps.delta_bp.unwrap_or(0).abs() >= 300 {
                                        OK_FG
                                    } else {
                                        WARN_FG
                                    },
                                );
                            } else {
                                theme::chip(
                                    ui,
                                    &format!("产物 {} bp", ps.amplicon_bp),
                                    OK_BG,
                                    OK_FG,
                                );
                            }
                            theme::chip(
                                ui,
                                &format!("建议 Ta {:.1}°C", ps.suggested_ta),
                                MK_BG,
                                MK_FG,
                            );
                            theme::chip(
                                ui,
                                &format!("异二聚 {:.1}", ps.heterodimer_dg),
                                if ps.heterodimer_dg <= -6.0 { WARN_BG } else { IGN_BG },
                                if ps.heterodimer_dg <= -6.0 { WARN_FG } else { IGN_FG },
                            );
                        });

                        // Row 2: Tm comparison & 3' complementarity
                        ui.label(
                            RichText::new(format!(
                                "Tm: {} {:.1}°C / {} {:.1}°C (ΔTm {:.1}°C) · 3'互补 {} bp",
                                ps.slot_a, ps.tm_a, ps.slot_b, ps.tm_b, ps.delta_tm, ps.cross_run3
                            ))
                            .size(10.6)
                            .monospace()
                            .color(muted),
                        );

                        // Row 3 & 4: Pair-specific details
                        ui.label(RichText::new(&ps.detail_line_1).size(10.6));
                        ui.label(RichText::new(&ps.detail_line_2).size(10.4).color(muted));

                        if let Some(ref w) = ps.warn_note {
                            ui.label(RichText::new(format!("⚠ {}", w)).size(10.2).color(WARN_FG));
                        }

                        // Row 5: Pair actions
                        ui.horizontal_wrapped(|ui| {
                            ui.spacing_mut().item_spacing = Vec2::new(4.0, 2.0);
                            if ui
                                .small_button(format!("📋 复制 {}+{}", ps.slot_a, ps.slot_b))
                                .clicked()
                            {
                                let tsv = format!(
                                    "{}_{}\t{}\n{}_{}\t{}",
                                    r_snap.gene, ps.slot_a, seq_a, r_snap.gene, ps.slot_b, seq_b
                                );
                                actions.push(KoAction::CopyText(
                                    tsv,
                                    format!("已复制 {} 引物对 {} + {}", r_snap.gene, ps.slot_a, ps.slot_b),
                                ));
                            }
                            if ui.small_button("🔗 双引物互补").clicked() {
                                pair_menu_actions.push(PrimerMenuAction::Complementarity {
                                    name: format!("{}_{}+{}", r_snap.gene, ps.slot_a, ps.slot_b),
                                    seq: seq_a.clone(),
                                    partner_seq: Some(seq_b.clone()),
                                });
                            }
                            if ps.node_id == "pair_78" {
                                if let (Some(f7), Some(r8)) =
                                    (r_snap.primers.get("7F"), r_snap.primers.get("8R"))
                                {
                                    if f7.g_start > 0 && r8.g_start > 0
                                        && ui.small_button("🧬 7F-8R→序列管理").clicked()
                                    {
                                        let s = f7.g_start.min(r8.g_start);
                                        let e = f7.g_end.max(r8.g_end);
                                        actions.push(KoAction::SendSeqToManager {
                                            name: format!("{}_7F_8R", r_snap.gene),
                                            chrom: r_snap.seqid.clone(),
                                            start: s,
                                            end: e,
                                            strand: r_snap.strand.clone(),
                                            desc: format!(
                                                "{} 7F-8R amplicon {}:{}-{} ({})",
                                                r_snap.gene, r_snap.seqid, s, e, r_snap.strand
                                            ),
                                        });
                                    }
                                }
                            }
                        });
                    },
                );
            }
            for ma in pair_menu_actions {
                actions.push(KoAction::PrimerMenu(ma));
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
                            RichText::new("生成 8 条引物后，此处自动总结该引物对的：")
                                .size(11.0)
                                .color(muted),
                        );
                        ui.label(
                            RichText::new("• 预期产物大小 (WT / KO 差值)\n• 双引物 Tm / ΔTm / 建议退火温度 Ta\n• 异二聚体 ΔG / 3'互补 / 融合接头状态")
                                .size(10.6)
                                .color(muted),
                        );
                    },
                );
            }
        }

        // ===== RETAINED 8-PRIMER VISUALIZATION PAGE (Interactive MD Map for Ok, SVG Diagnostics for Failed) =====
        if !self.cards.is_empty() {
            ui.add_space(10.0);
            render_schematic_only_card(
                ctx,
                ui,
                &mut self.cards[active_idx],
                active_idx,
                dark,
                &mut actions,
            );
        }

        // Custom Marker / Sequence Interface Modal
        self.render_custom_marker_modal(ctx, dark, &mut actions);

        // lncRNA confirmation modal
        self.render_lnc_modal(ctx, dark, &mut actions);

        actions
    }

    fn render_custom_marker_modal(
        &mut self,
        ctx: &egui::Context,
        dark: bool,
        actions: &mut Vec<KoAction>,
    ) {
        if !self.custom_marker_modal.open {
            return;
        }
        let mut open = self.custom_marker_modal.open;
        let mut close_now = false;
        let mut do_save = false;
        let muted = theme::muted_color(dark);

        egui::Window::new("➕ 添加其他类型插入序列 / 筛选标记盒接口")
            .open(&mut open)
            .collapsible(false)
            .resizable(true)
            .default_width(640.0)
            .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
            .show(ctx, |ui| {
                ui.label(
                    RichText::new(
                        "支持接入任意抗性基因（如 NAT、BAR、NEO、URA3）、荧光蛋白融合标签（GFP/mCherry）或自定义插入 DNA 序列。内置 HTK 与 G418 将始终保留。",
                    )
                    .size(12.0)
                    .color(muted),
                );
                ui.add_space(6.0);

                ui.horizontal(|ui| {
                    ui.label(RichText::new("接入模式：").size(12.2).strong());
                    ui.selectable_value(
                        &mut self.custom_marker_modal.mode,
                        CustomMarkerInputMode::FromFullCassette,
                        "🧬 粘贴完整插入序列（自动截取 2R/3F 融合接头）",
                    );
                    ui.selectable_value(
                        &mut self.custom_marker_modal.mode,
                        CustomMarkerInputMode::DirectTails,
                        "✏️ 直接指定 2R / 3F 接头序列",
                    );
                });

                ui.add_space(6.0);
                egui::Grid::new("custom_marker_meta_grid")
                    .num_columns(4)
                    .spacing([8.0, 6.0])
                    .show(ui, |ui| {
                        ui.label(RichText::new("标记盒 ID*:").size(12.0).strong());
                        ui.add(
                            egui::TextEdit::singleline(&mut self.custom_marker_modal.id_input)
                                .hint_text("如 NAT / BAR / GFP")
                                .desired_width(160.0)
                                .font(FontId::monospace(12.5)),
                        );
                        ui.label(RichText::new("中文/类型说明:").size(12.0).strong());
                        ui.add(
                            egui::TextEdit::singleline(&mut self.custom_marker_modal.label_input)
                                .hint_text("如 诺尔丝菌素 / 荧光标签")
                                .desired_width(200.0),
                        );
                        ui.end_row();
                    });

                ui.add_space(6.0);
                match self.custom_marker_modal.mode {
                    CustomMarkerInputMode::FromFullCassette => {
                        ui.horizontal_wrapped(|ui| {
                            ui.label(RichText::new("融合接头重叠长度:").size(12.0));
                            ui.add(
                                egui::DragValue::new(&mut self.custom_marker_modal.overlap_len)
                                    .range(15..=40)
                                    .suffix(" nt"),
                            );
                            if theme::mini_btn(ui, "📥 从「序列管理」载入当前序列", dark).clicked() {
                                actions.push(KoAction::ImportActiveSeqForMarker);
                            }
                        });
                        ui.add_space(4.0);
                        ui.add_sized(
                            [ui.available_width(), 108.0],
                            egui::TextEdit::multiline(&mut self.custom_marker_modal.cassette_seq)
                                .hint_text("粘贴完整的 5'→3' 插入序列（支持 FASTA 格式）。系统将自动计算：\n• 2R 5' 接头 = 序列 5' 端的反向互补\n• 3F 5' 接头 = 序列 3' 端正向\n• 插入片段长度 = 完整序列长度 (bp)")
                                .font(FontId::monospace(11.8)),
                        );
                        ui.add_space(4.0);
                        match derive_marker_tails_from_cassette(
                            &self.custom_marker_modal.cassette_seq,
                            self.custom_marker_modal.overlap_len,
                        ) {
                            Ok((t2r, t3f, len)) => {
                                self.custom_marker_modal.tail_2r_input = t2r.clone();
                                self.custom_marker_modal.tail_3f_input = t3f.clone();
                                self.custom_marker_modal.insert_len_input = len;
                                theme::code_frame(dark, false).show(ui, |ui| {
                                    ui.label(
                                        RichText::new(format!(
                                            "✓ 已自动解析完整序列：{} bp（将用于精确估算 KO 产物长度）",
                                            len
                                        ))
                                        .size(11.5)
                                        .strong()
                                        .color(OK_FG),
                                    );
                                    ui.label(
                                        RichText::new(format!("2R 5' 接头 ({} nt): {}", t2r.len(), t2r))
                                            .monospace()
                                            .size(11.2),
                                    );
                                    ui.label(
                                        RichText::new(format!("3F 5' 接头 ({} nt): {}", t3f.len(), t3f))
                                            .monospace()
                                            .size(11.2),
                                    );
                                });
                            }
                            Err(e) => {
                                self.custom_marker_modal.tail_2r_input.clear();
                                self.custom_marker_modal.tail_3f_input.clear();
                                if !self.custom_marker_modal.cassette_seq.trim().is_empty() {
                                    ui.label(
                                        RichText::new(format!("提示：{}", e))
                                            .size(11.2)
                                            .color(WARN_FG),
                                    );
                                }
                            }
                        }
                    }
                    CustomMarkerInputMode::DirectTails => {
                        ui.label(RichText::new("2R 5' 融合接头序列 (5'→3'，至少 12 nt):").size(12.0));
                        ui.add_sized(
                            [ui.available_width(), 28.0],
                            egui::TextEdit::singleline(&mut self.custom_marker_modal.tail_2r_input)
                                .hint_text("例如：TTGACCTCCACTAGCTCCAGCCAAGCC")
                                .font(FontId::monospace(12.2)),
                        );
                        ui.add_space(4.0);
                        ui.label(RichText::new("3F 5' 融合接头序列 (5'→3'，至少 12 nt):").size(12.0));
                        ui.add_sized(
                            [ui.available_width(), 28.0],
                            egui::TextEdit::singleline(&mut self.custom_marker_modal.tail_3f_input)
                                .hint_text("例如：CGTCCGCAATGTGTTATTAAGTCGAC")
                                .font(FontId::monospace(12.2)),
                        );
                        ui.add_space(4.0);
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("预期插入片段总长度:").size(12.0));
                            ui.add(
                                egui::DragValue::new(&mut self.custom_marker_modal.insert_len_input)
                                    .range(100..=30000)
                                    .speed(10.0)
                                    .suffix(" bp"),
                            );
                        });
                    }
                }

                if !self.custom_marker_modal.error_msg.is_empty() {
                    ui.add_space(4.0);
                    ui.label(
                        RichText::new(&self.custom_marker_modal.error_msg)
                            .size(11.8)
                            .color(BAD_FG),
                    );
                }

                ui.add_space(10.0);
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if theme::primary_btn(ui, "💾 保存并启用该标记盒", true).clicked() {
                        do_save = true;
                    }
                    if theme::ghost_btn(ui, "取消", true, dark).clicked() {
                        close_now = true;
                    }
                });
            });

        if !open || close_now {
            self.custom_marker_modal.open = false;
        } else if do_save {
            let id = self.custom_marker_modal.id_input.trim().to_string();
            let label = self.custom_marker_modal.label_input.trim().to_string();
            if id.is_empty() {
                self.custom_marker_modal.error_msg = "请先填写自定义序列/标记盒 ID".to_string();
            } else {
                let derived = match self.custom_marker_modal.mode {
                    CustomMarkerInputMode::FromFullCassette => derive_marker_tails_from_cassette(
                        &self.custom_marker_modal.cassette_seq,
                        self.custom_marker_modal.overlap_len,
                    )
                    .map_err(|e| e.to_string()),
                    CustomMarkerInputMode::DirectTails => {
                        let t2r = sanitize_marker_seq(&self.custom_marker_modal.tail_2r_input);
                        let t3f = sanitize_marker_seq(&self.custom_marker_modal.tail_3f_input);
                        let ins_len = self.custom_marker_modal.insert_len_input.max(100);
                        if t2r.len() < 12 || t3f.len() < 12 {
                            Err(format!(
                                "2R 与 3F 融合接头均需至少 12 nt DNA 碱基（当前 2R={} nt，3F={} nt）",
                                t2r.len(),
                                t3f.len()
                            ))
                        } else {
                            Ok((t2r, t3f, ins_len))
                        }
                    }
                };
                match derived {
                    Ok((t2r, t3f, ins_len)) => {
                        self.custom_marker_modal.error_msg.clear();
                        self.custom_marker_modal.open = false;
                        actions.push(KoAction::AddCustomMarker {
                            id,
                            label,
                            tail_2r: t2r,
                            tail_3f: t3f,
                            insert_len: ins_len,
                        });
                    }
                    Err(err) => {
                        self.custom_marker_modal.error_msg = err;
                    }
                }
            }
        }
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

fn build_ko_node_edges(
    r_opt: Option<&DesignResult>,
    selected_marker: &str,
    markers: &[MarkerInfo],
    pairs: &[KoPairSummary],
) -> Vec<PortEdge> {
    let mut out = Vec::new();

    // Upstream 1: Target Gene -> 8-Primer List
    let gene_lbl = match r_opt {
        Some(r) => format!("目标基因 {}", r.gene),
        None => "目标基因输入".to_string(),
    };
    let gene_sub = match r_opt {
        Some(r) => format!("{} bp", r.gene_len),
        None => "1F–8R".to_string(),
    };
    out.push(PortEdge::new(
        FlowEdge {
            from: "upstream_gene".to_string(),
            to: "primer_list".to_string(),
            label: gene_lbl,
            sublabel: gene_sub,
            color: Color32::from_rgb(44, 78, 122),
            bidirectional: false,
            dashed: false,
        },
        0.48,
        0.24,
    ));

    // Upstream 2: Selection Marker / Custom Sequence -> 8-Primer List
    let mk_info = markers.iter().find(|m| m.id == selected_marker);
    let mk_lbl = if let Some(r) = r_opt {
        format!("标记盒 {}", r.marker)
    } else if !selected_marker.is_empty() {
        format!("标记盒 {}", selected_marker)
    } else {
        "筛选标记盒".to_string()
    };
    let mk_sub = mk_info
        .map(|m| format!("2R/3F接头 · {} bp", m.insert_len))
        .unwrap_or_else(|| "2R/3F接头".to_string());
    out.push(PortEdge::new(
        FlowEdge {
            from: "upstream_marker".to_string(),
            to: "primer_list".to_string(),
            label: mk_lbl,
            sublabel: mk_sub,
            color: Color32::from_rgb(138, 84, 210),
            bidirectional: false,
            dashed: true,
        },
        0.42,
        0.68,
    ));

    // Downstream: Each of the 4 primer pairs in the 8-primer list -> its dedicated Pair Summary node
    if !pairs.is_empty() {
        for ps in pairs {
            let col = ps.accent.palette(false).0;
            let (lbl, sub) = if let Some(d) = ps.delta_bp {
                (
                    format!("{}+{} · WT/KO", ps.slot_a, ps.slot_b),
                    format!("Δ {:+} bp", d),
                )
            } else {
                (
                    format!("{}+{} · {} bp", ps.slot_a, ps.slot_b, ps.amplicon_bp),
                    format!("Ta {:.1}°C", ps.suggested_ta),
                )
            };
            out.push(PortEdge::new(
                FlowEdge {
                    from: "primer_list".to_string(),
                    to: ps.node_id.to_string(),
                    label: lbl,
                    sublabel: sub,
                    color: col,
                    bidirectional: false,
                    dashed: false,
                },
                ps.list_port_y,
                0.50,
            ));
        }
    } else {
        let defaults: [(&str, &str, Color32, f32); 4] = [
            ("pair_12", "1F + 2R (P1)", Color32::from_rgb(35, 155, 95), 0.20),
            ("pair_34", "3F + 4R (P2)", Color32::from_rgb(45, 120, 225), 0.43),
            ("pair_56", "5F + 6R (内检)", Color32::from_rgb(215, 140, 25), 0.66),
            ("pair_78", "7F + 8R (外检)", Color32::from_rgb(26, 146, 158), 0.88),
        ];
        for (dst, lbl, col, py) in defaults {
            out.push(PortEdge::new(
                FlowEdge {
                    from: "primer_list".to_string(),
                    to: dst.to_string(),
                    label: lbl.to_string(),
                    sublabel: String::new(),
                    color: col,
                    bidirectional: false,
                    dashed: true,
                },
                py,
                0.50,
            ));
        }
    }

    out
}

fn render_schematic_only_card(
    ctx: &egui::Context,
    ui: &mut egui::Ui,
    card: &mut KoCardState,
    gene_idx: usize,
    dark: bool,
    actions: &mut Vec<KoAction>,
) {
    theme::card_frame(dark).show(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            let heading = if !card.failed && !card.miss {
                format!("🗺 {} 交互式引物位置图（可点击查看序列 · 同 MD 图谱）", card.gene)
            } else {
                format!("📊 {} 失败原因位置图", card.gene)
            };
            ui.label(
                RichText::new(heading)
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
                if !card.failed && !card.miss {
                    if theme::mini_btn(ui, "💾 导出 .md", dark).clicked() {
                        actions.push(KoAction::SaveInteractiveMdFile { gene_idx });
                    }
                    if theme::mini_btn(ui, "➕ 追加到白板 MD", dark).clicked() {
                        actions.push(KoAction::AppendInteractiveMd { gene_idx });
                    }
                    let send_md_btn = egui::Button::new(
                        RichText::new("📄 发送到白板 MD")
                            .size(11.6)
                            .strong()
                            .color(Color32::WHITE),
                    )
                    .fill(if dark {
                        Color32::from_rgb(37, 99, 235)
                    } else {
                        Color32::from_rgb(29, 78, 216)
                    })
                    .corner_radius(CornerRadius::same(6));
                    if ui.add(send_md_btn).clicked() {
                        actions.push(KoAction::ExportInteractiveMd { gene_idx });
                    }
                }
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

        if !card.failed && !card.miss {
            if card.map_spec.is_none() {
                if let DesignOutcome::Ok(r) = &card.outcome {
                    card.map_spec = Some(crate::model::primer_map::build_ko_primer_map(r, None));
                }
            }
            if let Some(spec) = &card.map_spec {
                ui.add_space(6.0);
                let mut embed_actions = Vec::new();
                crate::ui::whiteboard_ui::render_primer_map_interactive(
                    ui,
                    10_000 + gene_idx,
                    spec,
                    &mut card.map_ui,
                    dark,
                    true,
                    &mut embed_actions,
                );
                for ea in embed_actions {
                    match ea {
                        crate::ui::whiteboard_ui::PrimerMapEmbedAction::CopyText(text, toast) => {
                            actions.push(KoAction::CopyText(text, toast));
                        }
                        crate::ui::whiteboard_ui::PrimerMapEmbedAction::SendToZukerFold {
                            name,
                            seq,
                        } => {
                            actions.push(KoAction::PrimerMenu(PrimerMenuAction::Fold2D {
                                name,
                                seq,
                                partner_seq: None,
                            }));
                        }
                        crate::ui::whiteboard_ui::PrimerMapEmbedAction::SendToSeqManager {
                            name,
                            desc,
                            seq,
                        } => {
                            actions.push(KoAction::SendRawSeqToManager { name, desc, seq });
                        }
                    }
                }
                ui.add_space(4.0);
            }
        } else {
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
                    .on_hover_text("点击放大查看失败原因位置图示");
                if img_resp.clicked() {
                    actions.push(KoAction::ZoomSvg {
                        title: format!("{} 失败原因位置图示", gene_name),
                        texture: tex.clone(),
                    });
                }
                ui.add_space(4.0);
            }
        }

        if card.failed || card.miss {
            if let DesignOutcome::Failed(f) = &card.outcome {
                theme::code_frame(dark, true).show(ui, |ui| {
                    ui.label(
                        RichText::new(&f.error)
                            .monospace()
                            .size(12.2)
                            .color(if dark {
                                CODE_ERR_TEXT_DARK
                            } else {
                                CODE_ERR_TEXT_LIGHT
                            }),
                    );
                });
            }
        }
    });
}
