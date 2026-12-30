use crate::genome_browser::parsers::{load_fasta, load_gtf_or_gff3, load_track_auto};
use crate::genome_browser::{
    extract_sequence_with_flanks, format_fasta_wrapped, parse_locus, AnnotationTrack,
    BrowserGenome, DataTrack, ExtractedSequence, FlankExtractOptions, PrimerTrackFeature,
    RegionOfInterest, TrackData,
};
use crate::model::codon::{load_embedded_codon_tables, CodonTable};
use crate::model::iupac::{complement_base, gc_percent};
use crate::model::sequence::SequenceDocument;
use crate::ui::app::{PrimerManApp, WorkspaceTab};
use crate::ui::{base_color, tr};
use eframe::egui;
use std::path::PathBuf;
use std::sync::mpsc;

const GUTTER_W: f32 = 148.0;
const RULER_H: f32 = 44.0;

enum BrowserBgEvent {
    GenomeLoaded(Result<BrowserGenome, String>),
    AnnotationLoaded(Result<AnnotationTrack, String>),
    BuiltinLoaded {
        genome: Result<BrowserGenome, String>,
        ann: Result<AnnotationTrack, String>,
    },
    TrackLoaded(Result<DataTrack, String>),
}

#[derive(Debug, Clone)]
enum BrowserContextMenu {
    Selection {
        chrom: String,
        start: usize,
        end: usize,
    },
    Feature {
        label: String,
        chrom: String,
        start: usize,
        end: usize,
        strand: char,
        gene_id: Option<String>,
    },
    Roi {
        roi_id: u64,
    },
}

struct HitFeature {
    rect: egui::Rect,
    label: String,
    chrom: String,
    start: usize,
    end: usize,
    strand: char,
    gene_id: Option<String>,
}

struct HitRoi {
    rect: egui::Rect,
    roi_id: u64,
}

#[derive(Default)]
pub struct FlankModalState {
    pub open: bool,
    pub label: String,
    pub chrom: String,
    pub core_start: usize,
    pub core_end: usize,
    pub strand: char,
    pub opts: FlankExtractOptions,
    pub cached_result: Option<ExtractedSequence>,
}

pub struct GenomeBrowserState {
    pub genome: Option<BrowserGenome>,
    pub annotation: Option<AnnotationTrack>,
    pub tracks: Vec<DataTrack>,
    pub rois: Vec<RegionOfInterest>,
    next_track_id: u64,
    next_roi_id: u64,

    // Viewport
    pub active_chrom: String,
    pub view_start: f64,
    pub view_end: f64,
    pub seq_strand_minus: bool,
    pub show_translation: bool,
    pub using_builtin_ph1: bool,
    std_codon_table: CodonTable,

    // UI controls
    pub locus_input: String,
    pub status_msg: String,
    pub busy: bool,

    // Selection & context menu
    drag_select_anchor: Option<usize>,
    pub selection: Option<(String, usize, usize)>,
    pub selected_primer_info: Option<PrimerTrackFeature>,
    context_menu: Option<BrowserContextMenu>,
    context_pos: egui::Pos2,

    // Flank extractor modal
    pub flank_modal: FlankModalState,

    // AB1 chromatogram viewer
    pub active_ab1_id: Option<u64>,
    pub ab1_scroll_x: f32,
    pub ab1_zoom_x: f32,
    pub ab1_zoom_y: f32,

    tx: mpsc::Sender<BrowserBgEvent>,
    rx: mpsc::Receiver<BrowserBgEvent>,
}

impl Default for GenomeBrowserState {
    fn default() -> Self {
        let (tx, rx) = mpsc::channel();
        let tables = load_embedded_codon_tables();
        let std_tbl = tables.into_iter().next().expect("standard codon table missing");
        Self {
            genome: None,
            annotation: None,
            tracks: Vec::new(),
            rois: Vec::new(),
            next_track_id: 1,
            next_roi_id: 1,
            active_chrom: String::new(),
            view_start: 1.0,
            view_end: 5000.0,
            seq_strand_minus: false,
            show_translation: false,
            using_builtin_ph1: false,
            std_codon_table: std_tbl,
            locus_input: String::new(),
            status_msg: String::new(),
            busy: false,
            drag_select_anchor: None,
            selection: None,
            selected_primer_info: None,
            context_menu: None,
            context_pos: egui::Pos2::ZERO,
            flank_modal: FlankModalState::default(),
            active_ab1_id: None,
            ab1_scroll_x: 0.0,
            ab1_zoom_x: 2.0,
            ab1_zoom_y: 1.0,
            tx,
            rx,
        }
    }
}

impl GenomeBrowserState {
    /// Ensure the Genome Browser has the given KO `GenomeDataset` loaded (genome + gene annotations).
    pub fn ensure_genome_from_ko_dataset(
        &mut self,
        ds: &crate::ko::genome::GenomeDataset,
        profile_name: &str,
        chrom_hint: &str,
    ) {
        let already_has = self
            .genome
            .as_ref()
            .map(|g| g.chroms.contains_key(chrom_hint))
            .unwrap_or(false);
        if already_has {
            return;
        }
        let mut chrom_order: Vec<String> = ds.seqs.keys().cloned().collect();
        chrom_order.sort();
        let mut by_chrom: std::collections::HashMap<String, Vec<crate::genome_browser::GeneFeature>> =
            std::collections::HashMap::new();
        for g in ds.genes.values() {
            by_chrom
                .entry(g.seqid.clone())
                .or_default()
                .push(crate::genome_browser::GeneFeature {
                    id: g.id.clone(),
                    name: g.id.clone(),
                    chrom: g.seqid.clone(),
                    start: g.start.max(1) as usize,
                    end: g.end.max(g.start).max(1) as usize,
                    strand: g.strand,
                    feature_type: "gene".to_string(),
                    exons: g
                        .exon_sets
                        .first()
                        .map(|v| {
                            v.iter()
                                .map(|&(s, e)| (s.max(1) as usize, e.max(s).max(1) as usize))
                                .collect()
                        })
                        .unwrap_or_default(),
                    cds: g
                        .cds
                        .iter()
                        .map(|&(s, e)| (s.max(1) as usize, e.max(s).max(1) as usize))
                        .collect(),
                });
        }
        let mut ann = AnnotationTrack {
            name: format!("{profile_name} Annotation"),
            by_chrom,
            max_len_by_chrom: std::collections::HashMap::new(),
            id_index: std::collections::HashMap::new(),
        };
        ann.finalize();
        self.genome = Some(BrowserGenome {
            name: profile_name.to_string(),
            chrom_order,
            chroms: ds.seqs.clone(),
        });
        self.annotation = Some(ann);
        self.active_chrom = chrom_hint.to_string();
    }

    /// Overlay (or replace by name) a primer track and jump the viewport cleanly to `[focus_start, focus_end]`.
    pub fn push_primer_track(
        &mut self,
        track_name: String,
        chrom: String,
        primers: Vec<PrimerTrackFeature>,
        focus_start: usize,
        focus_end: usize,
    ) {
        let mut by_chrom: std::collections::HashMap<String, Vec<PrimerTrackFeature>> =
            std::collections::HashMap::new();
        for p in primers {
            by_chrom.entry(p.chrom.clone()).or_default().push(p);
        }
        if let Some(existing) = self.tracks.iter_mut().find(|t| t.name == track_name) {
            existing.data = TrackData::Primers { by_chrom };
            existing.visible = true;
            existing.height = 68.0;
        } else {
            let id = self.next_track_id;
            self.next_track_id += 1;
            self.tracks.push(DataTrack {
                id,
                name: track_name.clone(),
                format_label: "PRIMER".to_string(),
                visible: true,
                color: [37, 99, 235],
                height: 68.0,
                data: TrackData::Primers { by_chrom },
            });
        }
        self.selected_primer_info = None;
        self.jump_to_range(&chrom, focus_start.max(1), focus_end.max(focus_start + 10));
        self.status_msg = format!("Loaded primer track '{track_name}' at {chrom}:{focus_start}-{focus_end}");
    }

    pub fn poll_events(&mut self) {
        while let Ok(ev) = self.rx.try_recv() {
            self.busy = false;
            match ev {
                BrowserBgEvent::GenomeLoaded(Ok(g)) => {
                    let msg = format!(
                        "Loaded genome '{}' ({} contigs).",
                        g.name,
                        g.chrom_order.len()
                    );
                    self.set_genome(g);
                    self.using_builtin_ph1 = false;
                    self.status_msg = msg;
                }
                BrowserBgEvent::GenomeLoaded(Err(e)) => {
                    self.status_msg = format!("FASTA load error: {}", e);
                }
                BrowserBgEvent::AnnotationLoaded(Ok(ann)) => {
                    let msg = format!(
                        "Loaded annotation '{}' ({} features).",
                        ann.name,
                        ann.total_features()
                    );
                    self.annotation = Some(ann);
                    self.status_msg = msg;
                }
                BrowserBgEvent::AnnotationLoaded(Err(e)) => {
                    self.status_msg = format!("Annotation load error: {}", e);
                }
                BrowserBgEvent::BuiltinLoaded { genome, ann } => {
                    let mut parts = Vec::new();
                    match genome {
                        Ok(g) => {
                            parts.push(format!("{} ({} contigs)", g.name, g.chrom_order.len()));
                            self.set_genome(g);
                            self.using_builtin_ph1 = true;
                        }
                        Err(e) => parts.push(format!("FASTA error: {}", e)),
                    }
                    match ann {
                        Ok(a) => {
                            parts.push(format!("{} ({} features)", a.name, a.total_features()));
                            self.annotation = Some(a);
                        }
                        Err(e) => parts.push(format!("GFF3 error: {}", e)),
                    }
                    // Focus on FG2G33560 if present so users see a rich locus right away
                    if let Some(feat) = self
                        .annotation
                        .as_ref()
                        .and_then(|a| a.find_gene("FG2G33560"))
                        .cloned()
                    {
                        self.jump_to_range(&feat.chrom, feat.start.saturating_sub(1500), feat.end + 1500);
                    }
                    self.status_msg = format!("Built-in PH-1 loaded: {}", parts.join(" · "));
                }
                BrowserBgEvent::TrackLoaded(Ok(track)) => {
                    let msg = format!(
                        "Loaded {} track '{}'.",
                        track.format_label, track.name
                    );
                    if matches!(track.data, TrackData::Ab1(_)) {
                        self.active_ab1_id = Some(track.id);
                    }
                    self.tracks.push(track);
                    self.status_msg = msg;
                }
                BrowserBgEvent::TrackLoaded(Err(e)) => {
                    self.status_msg = format!("Track/Trace load error: {}", e);
                }
            }
        }
    }

    fn set_genome(&mut self, g: BrowserGenome) {
        if let Some(first) = g.chrom_order.first().cloned() {
            let len = g.chrom_len(&first);
            self.active_chrom = first.clone();
            self.view_start = 1.0;
            self.view_end = (len as f64).min(10_000.0).max(20.0);
            self.locus_input = format!("{}:1-{}", first, self.view_end as usize);
        }
        self.selection = None;
        self.genome = Some(g);
    }

    fn current_chrom_len(&self) -> usize {
        if let Some(g) = &self.genome {
            let l = g.chrom_len(&self.active_chrom);
            if l > 0 {
                return l;
            }
        }
        100_000
    }

    fn clamp_view(&mut self) {
        let len = self.current_chrom_len() as f64;
        let min_span = 20.0_f64.min(len);
        let mut span = (self.view_end - self.view_start).clamp(min_span, len);
        if self.view_start < 1.0 {
            self.view_start = 1.0;
            self.view_end = (1.0 + span).min(len);
        }
        if self.view_end > len {
            self.view_end = len;
            self.view_start = (len - span).max(1.0);
        }
        span = self.view_end - self.view_start;
        if span < min_span {
            self.view_end = (self.view_start + min_span).min(len);
        }
    }

    pub fn jump_to_range(&mut self, chrom: &str, start_1: usize, end_1: usize) {
        if let Some(g) = &self.genome {
            if let Some(matched) = g.chrom_order.iter().find(|c| c.eq_ignore_ascii_case(chrom)) {
                self.active_chrom = matched.clone();
            } else {
                self.active_chrom = chrom.to_string();
            }
        } else {
            self.active_chrom = chrom.to_string();
        }
        let len = self.current_chrom_len().max(1);
        let s = start_1.max(1).min(len);
        let e = end_1.max(s + 1).min(len);
        self.view_start = s as f64;
        self.view_end = e as f64;
        self.clamp_view();
        self.locus_input = format!(
            "{}:{}-{}",
            self.active_chrom, self.view_start as usize, self.view_end as usize
        );
    }

    fn zoom_factor(&mut self, factor: f64, anchor_bp: f64) {
        let len = self.current_chrom_len() as f64;
        let cur_span = (self.view_end - self.view_start).max(1.0);
        let frac = ((anchor_bp - self.view_start) / cur_span).clamp(0.0, 1.0);
        let new_span = (cur_span * factor).clamp(20.0_f64.min(len), len);
        self.view_start = anchor_bp - frac * new_span;
        self.view_end = self.view_start + new_span;
        self.clamp_view();
        self.locus_input = format!(
            "{}:{}-{}",
            self.active_chrom, self.view_start as usize, self.view_end as usize
        );
    }

    fn spawn_load_builtin(&mut self, ctx: &egui::Context) {
        let app_dir = crate::ko::discover_app_dir();
        let fa = app_dir.join("data").join("genome.fa.gz");
        let ann = app_dir.join("data").join("ann.gff3.gz");
        if !fa.exists() || !ann.exists() {
            self.status_msg = format!(
                "Built-in PH-1 files not found in {}",
                app_dir.join("data").display()
            );
            return;
        }
        self.busy = true;
        self.status_msg = "Loading built-in Fusarium graminearum PH-1 genome & GFF3…".to_string();
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let genome = load_fasta(&fa);
            let ann = load_gtf_or_gff3(&ann);
            let _ = tx.send(BrowserBgEvent::BuiltinLoaded { genome, ann });
            ctx.request_repaint();
        });
    }

    fn spawn_load_fasta(&mut self, ctx: &egui::Context, path: PathBuf) {
        self.busy = true;
        self.status_msg = format!("Loading FASTA: {}…", path.display());
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let _ = tx.send(BrowserBgEvent::GenomeLoaded(load_fasta(&path)));
            ctx.request_repaint();
        });
    }

    fn spawn_load_annotation(&mut self, ctx: &egui::Context, path: PathBuf) {
        self.busy = true;
        self.status_msg = format!("Loading annotation: {}…", path.display());
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let _ = tx.send(BrowserBgEvent::AnnotationLoaded(load_gtf_or_gff3(&path)));
            ctx.request_repaint();
        });
    }

    fn spawn_load_track(&mut self, ctx: &egui::Context, path: PathBuf) {
        let id = self.next_track_id;
        self.next_track_id += 1;
        self.busy = true;
        self.status_msg = format!("Loading track/trace: {}…", path.display());
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let _ = tx.send(BrowserBgEvent::TrackLoaded(load_track_auto(&path, id)));
            ctx.request_repaint();
        });
    }

    fn open_flank_modal(
        &mut self,
        label: String,
        chrom: String,
        core_start: usize,
        core_end: usize,
        strand: char,
        upstream_bp: usize,
        downstream_bp: usize,
        force_revcomp: bool,
    ) {
        self.flank_modal = FlankModalState {
            open: true,
            label,
            chrom,
            core_start,
            core_end,
            strand,
            opts: FlankExtractOptions {
                upstream_bp,
                downstream_bp,
                strand_aware: strand == '-',
                soft_mask: true,
                force_revcomp,
            },
            cached_result: None,
        };
        self.recompute_flank_preview();
    }

    fn recompute_flank_preview(&mut self) {
        if let Some(g) = &self.genome {
            let fm = &mut self.flank_modal;
            match extract_sequence_with_flanks(
                g,
                &fm.label,
                &fm.chrom,
                fm.core_start,
                fm.core_end,
                fm.strand,
                &fm.opts,
            ) {
                Ok(ext) => fm.cached_result = Some(ext),
                Err(e) => {
                    self.status_msg = e;
                    fm.cached_result = None;
                }
            }
        }
    }

    fn navigate_locus_or_gene(&mut self) {
        let q = self.locus_input.trim().to_string();
        if q.is_empty() {
            return;
        }
        if let Some(g) = &self.genome {
            if let Some((chrom, s, e)) = parse_locus(&q, g) {
                self.jump_to_range(&chrom, s, e);
                self.status_msg = format!("Jumped to {}:{}-{}", chrom, s, e);
                return;
            }
        }
        if let Some(feat) = self
            .annotation
            .as_ref()
            .and_then(|a| a.find_gene(&q))
            .cloned()
        {
            let pad = ((feat.end.saturating_sub(feat.start)) / 2).max(500).min(2000);
            self.jump_to_range(&feat.chrom, feat.start.saturating_sub(pad), feat.end + pad);
            self.status_msg = format!(
                "Jumped to {} ({}:{}-{}, {})",
                feat.name, feat.chrom, feat.start, feat.end, feat.strand
            );
            return;
        }
        self.status_msg = format!("Locus or gene '{}' not found.", q);
    }
}

fn save_fasta_dialog(header: &str, seq: &str, suggested_name: &str) -> Option<String> {
    let safe_name: String = suggested_name
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.') {
                c
            } else {
                '_'
            }
        })
        .collect();
    let path = rfd::FileDialog::new()
        .set_file_name(&format!("{}.fasta", safe_name))
        .add_filter("FASTA", &["fasta", "fa", "fna"])
        .save_file()?;
    let fasta = format_fasta_wrapped(header, seq, 80);
    match std::fs::write(&path, fasta) {
        Ok(()) => Some(format!("Saved FASTA to {}", path.display())),
        Err(e) => Some(format!("Failed to save FASTA: {}", e)),
    }
}

fn send_seq_to_primer_design(app: &mut PrimerManApp, name: String, header: String, seq: String) {
    let clean = seq.to_ascii_uppercase();
    let id = app.alloc_doc_id();
    let doc = SequenceDocument::new_dna(id, name.clone(), header, clean);
    app.push_document(doc);
    app.active_tab = WorkspaceTab::Primer;
    app.set_status(
        format!("Sent '{}' ({} bp) to Primer Design.", name, seq.len()),
        false,
    );
}

fn fmt_bp(bp: usize) -> String {
    let s = bp.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, ch) in s.chars().rev().enumerate() {
        if i > 0 && i % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    out.chars().rev().collect()
}

pub fn draw(app: &mut PrimerManApp, ctx: &egui::Context, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    let dark = app.prefs.dark_mode;

    // --- Row 1: File loading toolbar ---
    ui.group(|ui| {
        ui.horizontal_wrapped(|ui| {
            if ui
                .button(tr(zh, "📦 Load Built-in PH-1", "📦 载入内置 PH-1 基因组"))
                .clicked()
                && !app.browser_state.busy
            {
                app.browser_state.spawn_load_builtin(ctx);
            }
            if ui
                .button(tr(zh, "📂 Load FASTA…", "📂 加载 FASTA…"))
                .clicked()
                && !app.browser_state.busy
            {
                if let Some(p) = rfd::FileDialog::new()
                    .add_filter("FASTA", &["fa", "fasta", "fna", "gz"])
                    .pick_file()
                {
                    app.browser_state.spawn_load_fasta(ctx, p);
                }
            }
            if ui
                .button(tr(zh, "🧬 Load GTF / GFF3…", "🧬 加载 GTF / GFF3…"))
                .clicked()
                && !app.browser_state.busy
            {
                if let Some(p) = rfd::FileDialog::new()
                    .add_filter("GTF / GFF3", &["gtf", "gff", "gff3", "gz"])
                    .pick_file()
                {
                    app.browser_state.spawn_load_annotation(ctx, p);
                }
            }
            if ui
                .button(tr(zh, "➕ Add Track / Trace…", "➕ 添加 Track / Trace…"))
                .clicked()
                && !app.browser_state.busy
            {
                if let Some(p) = rfd::FileDialog::new()
                    .add_filter(
                        "Tracks & Traces",
                        &["bed", "bedgraph", "bdg", "bg", "wig", "vcf", "sam", "ab1", "abi", "gz"],
                    )
                    .pick_file()
                {
                    app.browser_state.spawn_load_track(ctx, p);
                }
            }
            if ui
                .add_enabled(
                    app.browser_state.genome.is_some(),
                    egui::Button::new(tr(zh, "🚩 Mark ROI", "🚩 标记 ROI")),
                )
                .clicked()
            {
                let (chrom, s, e) = if let Some((c, s, e)) = app.browser_state.selection.clone() {
                    (c, s, e)
                } else {
                    let span = (app.browser_state.view_end - app.browser_state.view_start).max(10.0);
                    let s = (app.browser_state.view_start + span * 0.4) as usize;
                    let e = (app.browser_state.view_start + span * 0.6) as usize;
                    (app.browser_state.active_chrom.clone(), s.max(1), e.max(s + 1))
                };
                let id = app.browser_state.next_roi_id;
                app.browser_state.next_roi_id += 1;
                app.browser_state.rois.push(RegionOfInterest {
                    id,
                    name: format!("ROI_{}", id),
                    chrom: chrom.clone(),
                    start: s,
                    end: e,
                    strand: '+',
                });
                app.browser_state.status_msg = format!("Added ROI_{} at {}:{}-{}", id, chrom, s, e);
            }
            if app.browser_state.busy {
                ui.spinner();
            }
            if app.browser_state.using_builtin_ph1 {
                ui.separator();
                ui.label(
                    egui::RichText::new(tr(zh, "Genome source:", "基因组来源："))
                        .size(11.5)
                        .color(egui::Color32::GRAY),
                );
                ui.hyperlink_to(
                    egui::RichText::new("FgBase YL 1.0 (wheatscab.com)").size(11.5),
                    "http://fgbase.wheatscab.com/",
                )
                .on_hover_text(tr(
                    zh,
                    "Built-in Fusarium graminearum PH-1 (NWAFU FgBase YL 1.0, Lu et al., 2022) — excluded from MIT License; see data/README.md",
                    "内置禾谷镰孢 PH-1（NWAFU FgBase YL 1.0，Lu et al., 2022）— 不适用 MIT 许可，详见 data/README.md",
                ));
            }
            if app.browser_state.genome.is_some()
                && ui
                    .button(tr(zh, "📄 → Interactive MD", "📄 置入交互式 MD"))
                    .on_hover_text(tr(
                        zh,
                        "Send current selection (or viewport) with genes & overlaid primers to an interactive Markdown map",
                        "将当前选区（或视野）的基因特征与叠加引物一键生成可点击交互式 MD 文档",
                    ))
                    .clicked()
            {
                let (chrom, s, e) = if let Some((sc, ss, se)) = app.browser_state.selection.clone() {
                    (sc, ss, se)
                } else {
                    (
                        app.browser_state.active_chrom.clone(),
                        app.browser_state.view_start.max(1.0) as usize,
                        app.browser_state.view_end.max(1.0) as usize,
                    )
                };
                let spec = crate::model::primer_map::build_browser_primer_map(
                    &chrom,
                    s,
                    e,
                    app.browser_state.genome.as_ref(),
                    app.browser_state.annotation.as_ref(),
                    &app.browser_state.tracks,
                );
                app.whiteboard.open_interactive_md_doc(spec.to_markdown(), false);
                app.active_tab = WorkspaceTab::Whiteboard;
                app.set_status(
                    format!("Sent browser snapshot ({chrom}:{s}..{e}) to interactive Markdown map."),
                    false,
                );
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.label(
                    egui::RichText::new(&app.browser_state.status_msg)
                        .size(11.5)
                        .color(if dark {
                            egui::Color32::from_rgb(170, 200, 235)
                        } else {
                            egui::Color32::from_rgb(45, 80, 120)
                        }),
                );
            });
        });

        // --- Row 2: Navigation Bar ---
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            let chroms = app
                .browser_state
                .genome
                .as_ref()
                .map(|g| g.chrom_order.clone())
                .unwrap_or_default();
            if !chroms.is_empty() {
                let mut sel_c = app.browser_state.active_chrom.clone();
                egui::ComboBox::from_id_salt("browser_chrom_combo")
                    .selected_text(&sel_c)
                    .width(120.0)
                    .show_ui(ui, |ui| {
                        for c in &chroms {
                            ui.selectable_value(&mut sel_c, c.clone(), c);
                        }
                    });
                if sel_c != app.browser_state.active_chrom {
                    let len = app
                        .browser_state
                        .genome
                        .as_ref()
                        .map(|g| g.chrom_len(&sel_c))
                        .unwrap_or(10_000);
                    app.browser_state.jump_to_range(&sel_c, 1, len.min(10_000));
                }
            }
            let locus_resp = ui.add(
                egui::TextEdit::singleline(&mut app.browser_state.locus_input)
                    .desired_width(210.0)
                    .hint_text(tr(zh, "chr:start-end or gene ID", "chr:start-end 或基因号"))
                    .font(egui::TextStyle::Monospace),
            );
            if locus_resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)) {
                app.browser_state.navigate_locus_or_gene();
            }
            if ui.button("Go").clicked() {
                app.browser_state.navigate_locus_or_gene();
            }

            ui.separator();
            let mid = (app.browser_state.view_start + app.browser_state.view_end) * 0.5;
            if ui.button("◀").on_hover_text("Pan left").clicked() {
                let shift = (app.browser_state.view_end - app.browser_state.view_start) * 0.25;
                app.browser_state.view_start -= shift;
                app.browser_state.view_end -= shift;
                app.browser_state.clamp_view();
            }
            if ui.button("▶").on_hover_text("Pan right").clicked() {
                let shift = (app.browser_state.view_end - app.browser_state.view_start) * 0.25;
                app.browser_state.view_start += shift;
                app.browser_state.view_end += shift;
                app.browser_state.clamp_view();
            }
            if ui.button("+2×").on_hover_text("Zoom in").clicked() {
                app.browser_state.zoom_factor(0.5, mid);
            }
            if ui.button("-2×").on_hover_text("Zoom out").clicked() {
                app.browser_state.zoom_factor(2.0, mid);
            }
            if ui.button("200 bp").clicked() {
                let s = (mid - 100.0).max(1.0) as usize;
                let e = (s + 200).max(s + 1);
                let c = app.browser_state.active_chrom.clone();
                app.browser_state.jump_to_range(&c, s, e);
            }
            if ui.button("2 kb").clicked() {
                let s = (mid - 1000.0).max(1.0) as usize;
                let c = app.browser_state.active_chrom.clone();
                app.browser_state.jump_to_range(&c, s, s + 2000);
            }
            if ui.button("20 kb").clicked() {
                let s = (mid - 10_000.0).max(1.0) as usize;
                let c = app.browser_state.active_chrom.clone();
                app.browser_state.jump_to_range(&c, s, s + 20_000);
            }
            if ui.button(tr(zh, "Whole", "全染色体")).clicked() {
                let len = app.browser_state.current_chrom_len();
                let c = app.browser_state.active_chrom.clone();
                app.browser_state.jump_to_range(&c, 1, len);
            }

            ui.separator();
            let strand_lbl = if app.browser_state.seq_strand_minus {
                "Seq: −"
            } else {
                "Seq: +"
            };
            if ui
                .button(strand_lbl)
                .on_hover_text(tr(zh, "Toggle sequence strand", "切换序列正负链显示"))
                .clicked()
            {
                app.browser_state.seq_strand_minus = !app.browser_state.seq_strand_minus;
            }
            ui.checkbox(
                &mut app.browser_state.show_translation,
                tr(zh, "AA (3-frame)", "三框翻译"),
            );

            ui.separator();
            if let Some((sc, ss, se)) = app.browser_state.selection.clone() {
                ui.label(
                    egui::RichText::new(format!(
                        "{}:{}-{} ({} bp)",
                        sc,
                        fmt_bp(ss),
                        fmt_bp(se),
                        fmt_bp(se.saturating_sub(ss) + 1)
                    ))
                    .strong()
                    .color(egui::Color32::from_rgb(35, 110, 210)),
                );
                if ui.small_button(tr(zh, "Clear", "清除选区")).clicked() {
                    app.browser_state.selection = None;
                }
            } else {
                ui.label(
                    egui::RichText::new(tr(
                        zh,
                        "Tip: Shift+Drag to select & right-click to download FASTA",
                        "提示：Shift+左键拖拽选区 → 右键下载 FASTA",
                    ))
                    .size(11.5)
                    .color(egui::Color32::GRAY),
                );
            }
        });
    });

    // --- Compact Track Strip (toggle visibility / delete) ---
    if !app.browser_state.tracks.is_empty() {
        ui.horizontal_wrapped(|ui| {
            ui.label(
                egui::RichText::new(tr(zh, "Loaded Tracks:", "已加载轨道:")).strong().size(12.0),
            );
            let mut remove_idx: Option<usize> = None;
            for (idx, trk) in app.browser_state.tracks.iter_mut().enumerate() {
                ui.group(|ui| {
                    ui.horizontal(|ui| {
                        let is_ab1 = matches!(trk.data, TrackData::Ab1(_));
                        if !is_ab1 {
                            ui.checkbox(&mut trk.visible, "");
                        }
                        ui.label(
                            egui::RichText::new(format!("[{}] {}", trk.format_label, trk.name))
                                .size(11.5),
                        );
                        if is_ab1 {
                            if ui.small_button(tr(zh, "View", "查看峰图")).clicked() {
                                app.browser_state.active_ab1_id = Some(trk.id);
                            }
                        }
                        if ui.small_button("×").on_hover_text("Remove track").clicked() {
                            remove_idx = Some(idx);
                        }
                    });
                });
            }
            if let Some(i) = remove_idx {
                let removed = app.browser_state.tracks.remove(i);
                if app.browser_state.active_ab1_id == Some(removed.id) {
                    app.browser_state.active_ab1_id = app
                        .browser_state
                        .tracks
                        .iter()
                        .find(|t| matches!(t.data, TrackData::Ab1(_)))
                        .map(|t| t.id);
                }
            }
        });
    }

    // --- Empty Welcome State (only if no genome AND no AB1 trace loaded) ---
    let has_ab1 = app
        .browser_state
        .tracks
        .iter()
        .any(|t| matches!(t.data, TrackData::Ab1(_)));

    if app.browser_state.genome.is_none() && app.browser_state.annotation.is_none() && !has_ab1 {
        ui.add_space(32.0);
        ui.vertical_centered(|ui| {
            ui.heading(tr(
                zh,
                "Multi-Track Genome Browser & Trace Viewer",
                "多轨基因组浏览与峰图查看器",
            ));
            ui.add_space(8.0);
            ui.label(tr(
                zh,
                "Load a FASTA genome + GTF/GFF3 annotation, or open BED / bedGraph / WIG / VCF / SAM / Sanger .ab1 files.",
                "请加载 FASTA 基因组与 GTF/GFF3 注释，或直接打开 BED / bedGraph / WIG / VCF / SAM / Sanger .ab1 测序峰图。",
            ));
            ui.add_space(14.0);
            if ui
                .button(
                    egui::RichText::new(tr(
                        zh,
                        "📦 Load Built-in PH-1 Genome + GFF3 (Quick Demo)",
                        "📦 一键载入内置 PH-1 基因组与 GFF3 注释（快速体验）",
                    ))
                    .size(14.0)
                    .strong(),
                )
                .clicked()
                && !app.browser_state.busy
            {
                app.browser_state.spawn_load_builtin(ctx);
            }
            ui.add_space(6.0);
            ui.horizontal(|ui| {
                ui.label(
                    egui::RichText::new(tr(
                        zh,
                        "Built-in PH-1 genome source:",
                        "内置禾谷镰孢 PH-1 基因组来源：",
                    ))
                    .size(11.5)
                    .color(egui::Color32::GRAY),
                );
                ui.hyperlink_to(
                    egui::RichText::new("NWAFU FgBase YL 1.0 (fgbase.wheatscab.com)").size(11.5),
                    "http://fgbase.wheatscab.com/",
                );
            });
            ui.add_space(10.0);
            ui.label(
                egui::RichText::new(tr(
                    zh,
                    "Interactions: Scroll = Zoom · Left-Drag = Pan · Shift+Click = Zoom 2× · Shift+Drag = Select Sequence · Right-Click = Extract/Download FASTA",
                    "交互说明：滚轮缩放 · 左键拖拽平移 · Shift+单击放大 2× · Shift+左键拖拽拉选序列 · 右键菜单下载/提取上下游 FASTA",
                ))
                .size(12.0)
                .color(egui::Color32::GRAY),
            );
        });
        return;
    }

    // --- Selected Overlaid Primer Detail Strip ---
    if let Some(pf) = app.browser_state.selected_primer_info.clone() {
        let strip_bg = if dark {
            egui::Color32::from_rgb(20, 28, 42)
        } else {
            egui::Color32::from_rgb(239, 246, 255)
        };
        let strip_border = if dark {
            egui::Color32::from_rgb(59, 130, 246)
        } else {
            egui::Color32::from_rgb(147, 197, 253)
        };
        egui::Frame::new()
            .fill(strip_bg)
            .stroke(egui::Stroke::new(1.0_f32, strip_border))
            .corner_radius(egui::CornerRadius::same(6))
            .inner_margin(egui::Margin::symmetric(10, 6))
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.label(egui::RichText::new(format!("🎯 {}", pf.name)).strong());
                    ui.label(
                        egui::RichText::new(format!(
                            "{}:{}..{} ({}) | {} nt | Tm {:.1}°C | GC {:.1}%",
                            pf.chrom, pf.start, pf.end, pf.strand, pf.seq_full.len(), pf.tm_c, pf.gc_pct
                        ))
                        .small()
                        .monospace(),
                    );
                    if ui.small_button(tr(zh, "Copy Full", "复制全长")).clicked() {
                        ctx.copy_text(pf.seq_full.clone());
                        app.browser_state.status_msg = format!("Copied {}", pf.name);
                    }
                    if pf.tail.is_some() && ui.small_button(tr(zh, "Copy Core", "复制特异区")).clicked() {
                        ctx.copy_text(pf.seq_core.clone());
                        app.browser_state.status_msg = format!("Copied {} core", pf.name);
                    }
                    if ui.small_button(tr(zh, "Copy RC", "复制反向互补")).clicked() {
                        ctx.copy_text(crate::model::iupac::reverse_complement(&pf.seq_full));
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.small_button("✕").clicked() {
                            app.browser_state.selected_primer_info = None;
                        }
                    });
                });
                let tail_len = pf.tail.as_ref().map(|t| t.len()).unwrap_or(0);
                let mut job = egui::text::LayoutJob::default();
                for (i, ch) in pf.seq_full.chars().enumerate() {
                    let col = if i < tail_len {
                        egui::Color32::from_rgb(147, 51, 234)
                    } else {
                        crate::ui::base_color(ch, dark)
                    };
                    job.append(
                        &ch.to_string(),
                        0.0,
                        egui::TextFormat {
                            font_id: egui::FontId::monospace(12.0),
                            color: col,
                            ..Default::default()
                        },
                    );
                }
                ui.label(job);
            });
    }

    // --- Main Multi-Track Genomic Canvas ---
    if app.browser_state.genome.is_some() || app.browser_state.annotation.is_some() {
        let ab1_panel_h = if has_ab1 { 235.0 } else { 0.0 };
        let canvas_max_h = (ui.available_height() - ab1_panel_h - 8.0).max(200.0);
        egui::ScrollArea::vertical()
            .id_salt("browser_tracks_scroll")
            .max_height(canvas_max_h)
            .auto_shrink([false, false])
            .show(ui, |ui| {
                draw_genomic_canvas(app, ctx, ui, dark, zh);
            });
    }

    // --- Sanger .ab1 Chromatogram Viewer Panel ---
    if has_ab1 {
        ui.separator();
        draw_ab1_panel(app, ui, dark, zh);
    }

    // --- Right-click Context Menu Popup ---
    draw_context_menu(app, ctx, zh);
}

fn draw_genomic_canvas(
    app: &mut PrimerManApp,
    ctx: &egui::Context,
    ui: &mut egui::Ui,
    dark: bool,
    zh: bool,
) {
    let chrom = app.browser_state.active_chrom.clone();
    let v_start = app.browser_state.view_start;
    let v_end = app.browser_state.view_end.max(v_start + 1.0);
    let span = (v_end - v_start).max(1.0);

    // Pre-compute track heights
    let seq_h = if app.browser_state.show_translation {
        80.0_f32
    } else {
        48.0_f32
    };
    let ann_h = if app.browser_state.annotation.is_some() {
        150.0_f32
    } else {
        0.0_f32
    };
    let data_track_heights: Vec<(usize, f32)> = app
        .browser_state
        .tracks
        .iter()
        .enumerate()
        .filter(|(_, t)| t.visible && !matches!(t.data, TrackData::Ab1(_)))
        .map(|(i, t)| (i, t.height))
        .collect();
    let total_h = RULER_H + seq_h + ann_h + data_track_heights.iter().map(|(_, h)| *h).sum::<f32>() + 12.0;

    let avail_w = ui.available_width().max(GUTTER_W + 200.0);
    let (full_rect, resp) = ui.allocate_exact_size(
        egui::vec2(avail_w, total_h),
        egui::Sense::click_and_drag(),
    );
    let plot_x0 = full_rect.left() + GUTTER_W;
    let plot_w = (full_rect.width() - GUTTER_W - 6.0).max(100.0);

    let bp_to_x = |bp: f64| -> f32 {
        plot_x0 + (((bp - v_start) / span) as f32) * plot_w
    };
    let x_to_bp = |x: f32| -> f64 {
        v_start + (((x - plot_x0) / plot_w).clamp(0.0, 1.0) as f64) * span
    };

    let bg_color = if dark {
        egui::Color32::from_rgb(24, 28, 34)
    } else {
        egui::Color32::WHITE
    };
    let gutter_bg = if dark {
        egui::Color32::from_rgb(33, 38, 46)
    } else {
        egui::Color32::from_rgb(242, 245, 249)
    };
    let sep_col = if dark {
        egui::Color32::from_rgb(56, 64, 76)
    } else {
        egui::Color32::from_rgb(212, 220, 229)
    };
    let text_col = if dark {
        egui::Color32::from_rgb(228, 234, 242)
    } else {
        egui::Color32::from_rgb(32, 42, 54)
    };

    let painter = ui.painter_at(full_rect);
    painter.rect_filled(full_rect, 0.0, bg_color);
    painter.rect_filled(
        egui::Rect::from_min_max(full_rect.min, egui::pos2(plot_x0, full_rect.max.y)),
        0.0,
        gutter_bg,
    );
    painter.line_segment(
        [egui::pos2(plot_x0, full_rect.min.y), egui::pos2(plot_x0, full_rect.max.y)],
        egui::Stroke::new(1.0_f32, sep_col),
    );

    let mut hit_features: Vec<HitFeature> = Vec::new();
    let mut hit_rois: Vec<HitRoi> = Vec::new();
    let mut hover_tip: Option<String> = None;
    let pointer_pos = ui.input(|i| i.pointer.hover_pos());

    let mut y = full_rect.top();

    // === 1. RULER & ROI TRACK ===
    let ruler_rect = egui::Rect::from_min_size(egui::pos2(plot_x0, y), egui::vec2(plot_w, RULER_H));
    painter.text(
        egui::pos2(full_rect.left() + 8.0, y + 10.0),
        egui::Align2::LEFT_TOP,
        format!("{} ({})", chrom, fmt_bp(span.round() as usize)),
        egui::FontId::proportional(11.5),
        text_col,
    );
    painter.text(
        egui::pos2(full_rect.left() + 8.0, y + 26.0),
        egui::Align2::LEFT_TOP,
        tr(zh, "Ruler / ROIs", "标尺 / ROI"),
        egui::FontId::proportional(10.5),
        egui::Color32::GRAY,
    );
    // Nice tick interval
    let target_step = span / 8.0;
    let pow10 = 10.0_f64.powf(target_step.max(1.0).log10().floor());
    let norm = target_step / pow10;
    let step = if norm < 2.0 {
        pow10
    } else if norm < 5.0 {
        2.0 * pow10
    } else {
        5.0 * pow10
    }
    .max(1.0);
    let mut tick = (v_start / step).ceil() * step;
    while tick <= v_end {
        let tx = bp_to_x(tick);
        painter.line_segment(
            [egui::pos2(tx, y + RULER_H - 10.0), egui::pos2(tx, y + RULER_H)],
            egui::Stroke::new(1.0_f32, text_col),
        );
        painter.line_segment(
            [egui::pos2(tx, y + RULER_H), egui::pos2(tx, full_rect.max.y)],
            egui::Stroke::new(
                0.5_f32,
                if dark {
                    egui::Color32::from_rgba_unmultiplied(120, 130, 145, 40)
                } else {
                    egui::Color32::from_rgba_unmultiplied(180, 190, 205, 70)
                },
            ),
        );
        painter.text(
            egui::pos2(tx + 3.0, y + RULER_H - 16.0),
            egui::Align2::LEFT_CENTER,
            fmt_bp(tick.round() as usize),
            egui::FontId::monospace(10.0),
            text_col,
        );
        tick += step;
    }

    // Persistent red ROI bars
    for roi in &app.browser_state.rois {
        if !roi.chrom.eq_ignore_ascii_case(&chrom) {
            continue;
        }
        if (roi.end as f64) < v_start || (roi.start as f64) > v_end {
            continue;
        }
        let x0 = bp_to_x(roi.start as f64).max(plot_x0);
        let x1 = bp_to_x((roi.end + 1) as f64).min(plot_x0 + plot_w).max(x0 + 6.0);
        let r_rect = egui::Rect::from_min_max(egui::pos2(x0, y + 3.0), egui::pos2(x1, y + 17.0));
        painter.rect_filled(r_rect, 2.0, egui::Color32::from_rgb(212, 48, 48));
        painter.text(
            egui::pos2(x0 + 4.0, r_rect.center().y),
            egui::Align2::LEFT_CENTER,
            &roi.name,
            egui::FontId::proportional(10.0),
            egui::Color32::WHITE,
        );
        // Subtle vertical guides across tracks
        painter.line_segment(
            [egui::pos2(x0, r_rect.max.y), egui::pos2(x0, full_rect.max.y)],
            egui::Stroke::new(1.0_f32, egui::Color32::from_rgba_unmultiplied(212, 48, 48, 95)),
        );
        painter.line_segment(
            [egui::pos2(x1, r_rect.max.y), egui::pos2(x1, full_rect.max.y)],
            egui::Stroke::new(1.0_f32, egui::Color32::from_rgba_unmultiplied(212, 48, 48, 95)),
        );
        if let Some(p) = pointer_pos {
            if r_rect.contains(p) {
                hover_tip = Some(format!(
                    "ROI: {} ({}:{}-{}, {} bp) — Right-click to download",
                    roi.name,
                    roi.chrom,
                    fmt_bp(roi.start),
                    fmt_bp(roi.end),
                    fmt_bp(roi.end.saturating_sub(roi.start) + 1)
                ));
            }
        }
        hit_rois.push(HitRoi {
            rect: r_rect,
            roi_id: roi.id,
        });
    }
    let _ = ruler_rect;
    y += RULER_H;
    painter.line_segment(
        [egui::pos2(full_rect.left(), y), egui::pos2(full_rect.right(), y)],
        egui::Stroke::new(1.0_f32, sep_col),
    );

    // === 2. REFERENCE SEQUENCE TRACK ===
    painter.text(
        egui::pos2(full_rect.left() + 8.0, y + 10.0),
        egui::Align2::LEFT_TOP,
        tr(zh, "Reference Seq", "参考序列"),
        egui::FontId::proportional(11.5),
        text_col,
    );
    painter.text(
        egui::pos2(full_rect.left() + 8.0, y + 26.0),
        egui::Align2::LEFT_TOP,
        if app.browser_state.seq_strand_minus {
            "Strand: − (comp)"
        } else {
            "Strand: +"
        },
        egui::FontId::proportional(10.0),
        egui::Color32::GRAY,
    );
    if let Some(genome) = &app.browser_state.genome {
        let s1 = (v_start.floor() as usize).max(1);
        let e1 = (v_end.ceil() as usize).max(s1);
        if span <= 240.0 {
            if let Some(seq_str) = genome.slice_1based(&chrom, s1, e1) {
                let bp_w = plot_w / (span as f32);
                for (i, ch) in seq_str.chars().enumerate() {
                    let bp = s1 + i;
                    let draw_ch = if app.browser_state.seq_strand_minus {
                        complement_base(ch)
                    } else {
                        ch
                    };
                    let bx0 = bp_to_x(bp as f64);
                    let bx1 = bx0 + bp_w;
                    let col = base_color(draw_ch, dark);
                    let box_rect = egui::Rect::from_min_max(
                        egui::pos2(bx0, y + 6.0),
                        egui::pos2(bx1.max(bx0 + 1.0), y + 36.0),
                    );
                    painter.rect_filled(
                        box_rect,
                        0.0,
                        egui::Color32::from_rgba_unmultiplied(col.r(), col.g(), col.b(), if dark { 75 } else { 52 }),
                    );
                    if bp_w >= 6.5 {
                        painter.text(
                            box_rect.center(),
                            egui::Align2::CENTER_CENTER,
                            draw_ch.to_string(),
                            egui::FontId::monospace((bp_w * 0.85).clamp(8.0, 14.0)),
                            col,
                        );
                    }
                }
                // Optional 3-frame translation strip
                if app.browser_state.show_translation {
                    let bytes = seq_str.as_bytes();
                    for frame in 0..3usize {
                        let fy = y + 40.0 + frame as f32 * 12.0;
                        let mut i = frame;
                        while i + 3 <= bytes.len() {
                            if let Ok(cod) = std::str::from_utf8(&bytes[i..i + 3]) {
                                let aa = app.browser_state.std_codon_table.lookup_codon(cod);
                                let cx0 = bp_to_x((s1 + i) as f64);
                                let cx1 = bp_to_x((s1 + i + 3) as f64);
                                let crect = egui::Rect::from_min_max(
                                    egui::pos2(cx0, fy),
                                    egui::pos2(cx1 - 1.0, fy + 11.0),
                                );
                                let fill = if aa == 'M' {
                                    egui::Color32::from_rgb(55, 165, 85)
                                } else if aa == '*' {
                                    egui::Color32::from_rgb(205, 65, 65)
                                } else if (i / 3) % 2 == 0 {
                                    egui::Color32::from_rgb(120, 145, 175)
                                } else {
                                    egui::Color32::from_rgb(95, 118, 145)
                                };
                                painter.rect_filled(crect, 1.0, fill);
                                if cx1 - cx0 >= 8.0 {
                                    painter.text(
                                        crect.center(),
                                        egui::Align2::CENTER_CENTER,
                                        aa.to_string(),
                                        egui::FontId::monospace(9.5),
                                        egui::Color32::WHITE,
                                    );
                                }
                            }
                            i += 3;
                        }
                    }
                }
            }
        } else {
            // Zoomed-out GC% heatmap bar
            let cols = (plot_w as usize).clamp(32, 600);
            let col_w = plot_w / cols as f32;
            if let Some(cseq) = genome.chroms.get(&chrom) {
                let clen = cseq.len();
                for c in 0..cols {
                    let b0 = ((v_start + (c as f64 / cols as f64) * span) as usize).clamp(1, clen);
                    let b1 = ((v_start + ((c + 1) as f64 / cols as f64) * span) as usize).clamp(b0, clen);
                    let step_s = ((b1 - b0) / 16).max(1);
                    let mut gc = 0usize;
                    let mut tot = 0usize;
                    let mut p = b0 - 1;
                    while p < b1 && p < clen {
                        let base = cseq[p];
                        if base == b'G' || base == b'C' {
                            gc += 1;
                        }
                        tot += 1;
                        p += step_s;
                    }
                    let frac = if tot > 0 { gc as f32 / tot as f32 } else { 0.5 };
                    let r = ((1.0 - frac) * 200.0 + 35.0) as u8;
                    let g = (frac * 150.0 + 60.0) as u8;
                    let b = (frac * 210.0 + 30.0) as u8;
                    let x0 = plot_x0 + c as f32 * col_w;
                    painter.rect_filled(
                        egui::Rect::from_min_max(
                            egui::pos2(x0, y + 10.0),
                            egui::pos2(x0 + col_w + 0.5, y + 26.0),
                        ),
                        0.0,
                        egui::Color32::from_rgb(r, g, b),
                    );
                }
            }
            painter.text(
                egui::pos2(plot_x0 + 8.0, y + 36.0),
                egui::Align2::LEFT_CENTER,
                tr(
                    zh,
                    "GC% overview — zoom in to ≤240 bp for single bases",
                    "GC% 概览 — 放大至 ≤240 bp 显示单碱基",
                ),
                egui::FontId::proportional(10.0),
                egui::Color32::GRAY,
            );
        }
    }
    y += seq_h;
    painter.line_segment(
        [egui::pos2(full_rect.left(), y), egui::pos2(full_rect.right(), y)],
        egui::Stroke::new(1.0_f32, sep_col),
    );

    // === 3. GTF / GFF3 ANNOTATION TRACK ===
    if let Some(ann) = &app.browser_state.annotation {
        painter.text(
            egui::pos2(full_rect.left() + 8.0, y + 10.0),
            egui::Align2::LEFT_TOP,
            &ann.name,
            egui::FontId::proportional(11.0),
            text_col,
        );
        painter.text(
            egui::pos2(full_rect.left() + 8.0, y + 26.0),
            egui::Align2::LEFT_TOP,
            format!("{} features", ann.total_features()),
            egui::FontId::proportional(10.0),
            egui::Color32::GRAY,
        );

        let vis = ann.query_visible(&chrom, v_start.floor() as usize, v_end.ceil() as usize);
        let mut row_ends: Vec<f32> = Vec::new();
        let max_rows = 5usize;
        let row_h = 26.0_f32;
        let base_col = if dark {
            egui::Color32::from_rgb(95, 165, 240)
        } else {
            egui::Color32::from_rgb(35, 95, 168)
        };
        let cds_col = if dark {
            egui::Color32::from_rgb(70, 145, 225)
        } else {
            egui::Color32::from_rgb(24, 72, 138)
        };

        for feat in vis {
            if (feat.end as f64) < v_start || (feat.start as f64) > v_end {
                continue;
            }
            let x0 = bp_to_x(feat.start as f64).max(plot_x0);
            let x1 = bp_to_x((feat.end + 1) as f64).min(plot_x0 + plot_w).max(x0 + 2.0);
            let label_est = (feat.name.len() as f32) * 6.5 + 8.0;
            let occ_end = x1.max(x0 + label_est);
            let mut row = None;
            for (r_idx, r_end) in row_ends.iter_mut().enumerate() {
                if *r_end + 8.0 <= x0 {
                    *r_end = occ_end;
                    row = Some(r_idx);
                    break;
                }
            }
            let row = match row {
                Some(r) => r,
                None if row_ends.len() < max_rows => {
                    row_ends.push(occ_end);
                    row_ends.len() - 1
                }
                None => continue,
            };
            let cy = y + 14.0 + (row as f32) * row_h;
            let hit_rect = egui::Rect::from_min_max(
                egui::pos2(x0, cy - 8.0),
                egui::pos2(x1.max(x0 + 6.0), cy + 16.0),
            );
            // Backbone intron line
            painter.line_segment(
                [egui::pos2(x0, cy), egui::pos2(x1, cy)],
                egui::Stroke::new(1.5_f32, base_col),
            );
            // Directional chevrons
            if x1 - x0 >= 36.0 && (feat.strand == '+' || feat.strand == '-') {
                let mut cx = x0 + 18.0;
                let dir = if feat.strand == '+' { 1.0 } else { -1.0 };
                while cx < x1 - 12.0 {
                    painter.line_segment(
                        [egui::pos2(cx - 3.0 * dir, cy - 3.0), egui::pos2(cx, cy)],
                        egui::Stroke::new(1.0_f32, base_col),
                    );
                    painter.line_segment(
                        [egui::pos2(cx - 3.0 * dir, cy + 3.0), egui::pos2(cx, cy)],
                        egui::Stroke::new(1.0_f32, base_col),
                    );
                    cx += 28.0;
                }
            }
            // Exons (medium height)
            if feat.exons.is_empty() && feat.cds.is_empty() {
                painter.rect_filled(
                    egui::Rect::from_min_max(egui::pos2(x0, cy - 5.0), egui::pos2(x1, cy + 5.0)),
                    1.0,
                    base_col,
                );
            } else {
                for &(es, ee) in &feat.exons {
                    let ex0 = bp_to_x(es as f64).max(plot_x0);
                    let ex1 = bp_to_x((ee + 1) as f64).min(plot_x0 + plot_w).max(ex0 + 1.5);
                    painter.rect_filled(
                        egui::Rect::from_min_max(egui::pos2(ex0, cy - 4.0), egui::pos2(ex1, cy + 4.0)),
                        1.0,
                        base_col,
                    );
                }
                for &(cs, ce) in &feat.cds {
                    let cx0 = bp_to_x(cs as f64).max(plot_x0);
                    let cx1 = bp_to_x((ce + 1) as f64).min(plot_x0 + plot_w).max(cx0 + 1.5);
                    painter.rect_filled(
                        egui::Rect::from_min_max(egui::pos2(cx0, cy - 6.5), egui::pos2(cx1, cy + 6.5)),
                        1.0,
                        cds_col,
                    );
                }
            }
            painter.text(
                egui::pos2(x0, cy + 8.0),
                egui::Align2::LEFT_TOP,
                &feat.name,
                egui::FontId::proportional(10.0),
                text_col,
            );

            if let Some(p) = pointer_pos {
                if hit_rect.contains(p) {
                    hover_tip = Some(format!(
                        "{} (ID: {}) | {} | {}:{}-{} ({} bp) | {} exons, {} CDS\nRight-click to extract with flanks / send to Primer or KO",
                        feat.name,
                        feat.id,
                        feat.strand,
                        feat.chrom,
                        fmt_bp(feat.start),
                        fmt_bp(feat.end),
                        fmt_bp(feat.end.saturating_sub(feat.start) + 1),
                        feat.exons.len(),
                        feat.cds.len()
                    ));
                }
            }

            hit_features.push(HitFeature {
                rect: hit_rect,
                label: feat.name.clone(),
                chrom: feat.chrom.clone(),
                start: feat.start,
                end: feat.end,
                strand: feat.strand,
                gene_id: Some(feat.id.clone()),
            });
        }
        y += ann_h;
        painter.line_segment(
            [egui::pos2(full_rect.left(), y), egui::pos2(full_rect.right(), y)],
            egui::Stroke::new(1.0_f32, sep_col),
        );
    }

    // === 4. DATA TRACKS (BED / Signal / VCF / SAM) ===
    for (idx, th) in data_track_heights {
        let trk = &app.browser_state.tracks[idx];
        let track_col = egui::Color32::from_rgb(trk.color[0], trk.color[1], trk.color[2]);
        painter.text(
            egui::pos2(full_rect.left() + 8.0, y + 8.0),
            egui::Align2::LEFT_TOP,
            &trk.name,
            egui::FontId::proportional(10.5),
            text_col,
        );
        painter.text(
            egui::pos2(full_rect.left() + 8.0, y + 23.0),
            egui::Align2::LEFT_TOP,
            &trk.format_label,
            egui::FontId::proportional(9.5),
            track_col,
        );

        match &trk.data {
            TrackData::Bed { by_chrom, max_len } => {
                if let Some(list) = by_chrom.get(&chrom) {
                    let ml = max_len.get(&chrom).copied().unwrap_or(0);
                    let lo = (v_start.floor() as usize).saturating_sub(ml);
                    let sidx = list.partition_point(|f| f.start < lo);
                    let eidx = list.partition_point(|f| f.start <= v_end.ceil() as usize);
                    let mut row_ends: Vec<f32> = Vec::new();
                    for bf in &list[sidx..eidx] {
                        if (bf.end as f64) < v_start || (bf.start as f64) > v_end {
                            continue;
                        }
                        let x0 = bp_to_x(bf.start as f64).max(plot_x0);
                        let x1 = bp_to_x((bf.end + 1) as f64).min(plot_x0 + plot_w).max(x0 + 2.0);
                        let row = row_ends
                            .iter_mut()
                            .enumerate()
                            .find(|(_, re)| **re + 4.0 <= x0)
                            .map(|(ri, re)| {
                                *re = x1;
                                ri
                            })
                            .unwrap_or_else(|| {
                                row_ends.push(x1);
                                row_ends.len() - 1
                            });
                        if row >= 4 {
                            continue;
                        }
                        let ry = y + 8.0 + row as f32 * 20.0;
                        let col = bf
                            .rgb
                            .map(|c| egui::Color32::from_rgb(c[0], c[1], c[2]))
                            .unwrap_or(track_col);
                        let rect = egui::Rect::from_min_max(egui::pos2(x0, ry), egui::pos2(x1, ry + 12.0));
                        if bf.blocks.is_empty() {
                            painter.rect_filled(rect, 1.5, col);
                        } else {
                            painter.line_segment(
                                [egui::pos2(x0, ry + 6.0), egui::pos2(x1, ry + 6.0)],
                                egui::Stroke::new(1.5_f32, col),
                            );
                            for &(bs, be) in &bf.blocks {
                                let bx0 = bp_to_x(bs as f64).max(plot_x0);
                                let bx1 = bp_to_x((be + 1) as f64).min(plot_x0 + plot_w).max(bx0 + 1.5);
                                painter.rect_filled(
                                    egui::Rect::from_min_max(egui::pos2(bx0, ry), egui::pos2(bx1, ry + 12.0)),
                                    1.0,
                                    col,
                                );
                            }
                        }
                        if !bf.name.is_empty() && x1 - x0 >= 28.0 {
                            painter.text(
                                egui::pos2(x0 + 3.0, ry + 6.0),
                                egui::Align2::LEFT_CENTER,
                                &bf.name,
                                egui::FontId::proportional(9.0),
                                egui::Color32::WHITE,
                            );
                        }
                        if let Some(p) = pointer_pos {
                            if rect.contains(p) {
                                hover_tip = Some(format!(
                                    "BED: {} | {}:{}-{} ({}) | score {:.1}",
                                    bf.name, bf.chrom, fmt_bp(bf.start), fmt_bp(bf.end), bf.strand, bf.score
                                ));
                            }
                        }
                        hit_features.push(HitFeature {
                            rect,
                            label: if bf.name.is_empty() {
                                format!("{}:{}-{}", bf.chrom, bf.start, bf.end)
                            } else {
                                bf.name.clone()
                            },
                            chrom: bf.chrom.clone(),
                            start: bf.start,
                            end: bf.end,
                            strand: bf.strand,
                            gene_id: None,
                        });
                    }
                }
            }
            TrackData::Signal {
                by_chrom,
                max_len,
                global_min,
                global_max,
            } => {
                let vmin = *global_min;
                let vmax = (*global_max).max(vmin + 1e-6);
                painter.text(
                    egui::pos2(full_rect.left() + 8.0, y + 40.0),
                    egui::Align2::LEFT_TOP,
                    format!("[{:.1} .. {:.1}]", vmin, vmax),
                    egui::FontId::monospace(9.0),
                    egui::Color32::GRAY,
                );
                let top_y = y + 8.0;
                let bot_y = y + th - 8.0;
                let zero_y = bot_y - ((0.0 - vmin) / (vmax - vmin)).clamp(0.0, 1.0) * (bot_y - top_y);
                painter.line_segment(
                    [egui::pos2(plot_x0, zero_y), egui::pos2(plot_x0 + plot_w, zero_y)],
                    egui::Stroke::new(0.8_f32, sep_col),
                );
                if let Some(list) = by_chrom.get(&chrom) {
                    let ml = max_len.get(&chrom).copied().unwrap_or(0);
                    let lo = (v_start.floor() as usize).saturating_sub(ml);
                    let sidx = list.partition_point(|b| b.start < lo);
                    let eidx = list.partition_point(|b| b.start <= v_end.ceil() as usize);
                    let n_cols = (plot_w as usize).clamp(1, 900);
                    let mut col_max = vec![f32::NEG_INFINITY; n_cols];
                    for bin in &list[sidx..eidx] {
                        if (bin.end as f64) < v_start || (bin.start as f64) > v_end {
                            continue;
                        }
                        let c0 = (((bp_to_x(bin.start as f64) - plot_x0) / plot_w) * n_cols as f32)
                            .clamp(0.0, (n_cols - 1) as f32) as usize;
                        let c1 = (((bp_to_x((bin.end + 1) as f64) - plot_x0) / plot_w) * n_cols as f32)
                            .clamp(c0 as f32, (n_cols - 1) as f32) as usize;
                        for cm in &mut col_max[c0..=c1] {
                            if bin.value > *cm {
                                *cm = bin.value;
                            }
                        }
                    }
                    let col_w = plot_w / n_cols as f32;
                    for (ci, &val) in col_max.iter().enumerate() {
                        if !val.is_finite() {
                            continue;
                        }
                        let frac = ((val - vmin) / (vmax - vmin)).clamp(0.0, 1.0);
                        let vy = bot_y - frac * (bot_y - top_y);
                        let x0 = plot_x0 + ci as f32 * col_w;
                        painter.rect_filled(
                            egui::Rect::from_min_max(
                                egui::pos2(x0, vy.min(zero_y)),
                                egui::pos2(x0 + col_w + 0.5, vy.max(zero_y)),
                            ),
                            0.0,
                            track_col,
                        );
                    }
                    if let Some(p) = pointer_pos {
                        if p.x >= plot_x0 && p.x <= plot_x0 + plot_w && p.y >= y && p.y <= y + th {
                            let ci = (((p.x - plot_x0) / plot_w) * n_cols as f32)
                                .clamp(0.0, (n_cols - 1) as f32) as usize;
                            if col_max[ci].is_finite() {
                                hover_tip = Some(format!(
                                    "{} @ {}: value = {:.3}",
                                    trk.name,
                                    fmt_bp(x_to_bp(p.x).round() as usize),
                                    col_max[ci]
                                ));
                            }
                        }
                    }
                }
            }
            TrackData::Vcf { by_chrom } => {
                if let Some(list) = by_chrom.get(&chrom) {
                    let sidx = list.partition_point(|v| v.pos < v_start.floor() as usize);
                    let eidx = list.partition_point(|v| v.pos <= v_end.ceil() as usize);
                    for var in &list[sidx..eidx] {
                        let vx = bp_to_x(var.pos as f64);
                        let is_indel = var.ref_allele.len() != var.alt_allele.len();
                        let vcol = if is_indel {
                            egui::Color32::from_rgb(205, 130, 25)
                        } else {
                            track_col
                        };
                        let vrect = egui::Rect::from_min_max(
                            egui::pos2(vx - 2.0, y + 8.0),
                            egui::pos2(vx + 2.0, y + th - 8.0),
                        );
                        painter.rect_filled(vrect, 1.0, vcol);
                        if let Some(p) = pointer_pos {
                            if vrect.expand(3.0).contains(p) {
                                hover_tip = Some(format!(
                                    "VCF: {}:{} {} ({} → {}) QUAL={} FILTER={}",
                                    var.chrom,
                                    fmt_bp(var.pos),
                                    var.id,
                                    var.ref_allele,
                                    var.alt_allele,
                                    var.qual,
                                    var.filter
                                ));
                            }
                        }
                    }
                }
            }
            TrackData::Sam { by_chrom, max_len } => {
                if let Some(list) = by_chrom.get(&chrom) {
                    let ml = max_len.get(&chrom).copied().unwrap_or(0);
                    let lo = (v_start.floor() as usize).saturating_sub(ml);
                    let sidx = list.partition_point(|r| r.start < lo);
                    let eidx = list.partition_point(|r| r.start <= v_end.ceil() as usize);
                    // Mini coverage strip at top
                    let cov_cols = 200usize;
                    let mut cov = vec![0u32; cov_cols];
                    for r in &list[sidx..eidx] {
                        if (r.end as f64) < v_start || (r.start as f64) > v_end {
                            continue;
                        }
                        let c0 = (((bp_to_x(r.start as f64) - plot_x0) / plot_w) * cov_cols as f32)
                            .clamp(0.0, (cov_cols - 1) as f32) as usize;
                        let c1 = (((bp_to_x((r.end + 1) as f64) - plot_x0) / plot_w) * cov_cols as f32)
                            .clamp(c0 as f32, (cov_cols - 1) as f32) as usize;
                        for c in &mut cov[c0..=c1] {
                            *c += 1;
                        }
                    }
                    let max_cov = cov.iter().copied().max().unwrap_or(1).max(1) as f32;
                    let cw = plot_w / cov_cols as f32;
                    for (ci, &cv) in cov.iter().enumerate() {
                        if cv == 0 {
                            continue;
                        }
                        let h = (cv as f32 / max_cov) * 20.0;
                        painter.rect_filled(
                            egui::Rect::from_min_max(
                                egui::pos2(plot_x0 + ci as f32 * cw, y + 24.0 - h),
                                egui::pos2(plot_x0 + (ci + 1) as f32 * cw, y + 24.0),
                            ),
                            0.0,
                            egui::Color32::from_rgb(130, 145, 165),
                        );
                    }
                    // Stacked read rectangles
                    let mut row_ends: Vec<f32> = Vec::new();
                    for r in &list[sidx..eidx] {
                        if (r.end as f64) < v_start || (r.start as f64) > v_end {
                            continue;
                        }
                        let x0 = bp_to_x(r.start as f64).max(plot_x0);
                        let x1 = bp_to_x((r.end + 1) as f64).min(plot_x0 + plot_w).max(x0 + 2.0);
                        let row = row_ends
                            .iter_mut()
                            .enumerate()
                            .find(|(_, re)| **re + 2.0 <= x0)
                            .map(|(ri, re)| {
                                *re = x1;
                                ri
                            })
                            .unwrap_or_else(|| {
                                row_ends.push(x1);
                                row_ends.len() - 1
                            });
                        let ry = y + 28.0 + row as f32 * 9.0;
                        if ry + 7.0 > y + th - 2.0 {
                            continue;
                        }
                        let rcol = if r.reverse {
                            egui::Color32::from_rgb(215, 115, 105)
                        } else {
                            egui::Color32::from_rgb(100, 145, 215)
                        };
                        let rrect = egui::Rect::from_min_max(egui::pos2(x0, ry), egui::pos2(x1, ry + 7.0));
                        painter.rect_filled(rrect, 1.0, rcol);
                        if let Some(p) = pointer_pos {
                            if rrect.contains(p) {
                                hover_tip = Some(format!(
                                    "SAM: {} | {} | MAPQ={} | CIGAR={} | {}-{}",
                                    r.qname,
                                    if r.reverse { "-" } else { "+" },
                                    r.mapq,
                                    r.cigar,
                                    fmt_bp(r.start),
                                    fmt_bp(r.end)
                                ));
                            }
                        }
                    }
                }
            }
            TrackData::Primers { by_chrom } => {
                if let Some(list) = by_chrom.get(&chrom) {
                    let clicked_pos = if resp.clicked() {
                        resp.interact_pointer_pos()
                    } else {
                        None
                    };
                    let mut lane_idx = 0usize;
                    for pf in list {
                        if (pf.end as f64) < v_start || (pf.start as f64) > v_end {
                            continue;
                        }
                        let x0 = bp_to_x(pf.start as f64).max(plot_x0);
                        let x1 = bp_to_x((pf.end + 1) as f64).min(plot_x0 + plot_w);
                        let (lx, rx) = if x1 - x0 < 18.0 {
                            let mid = (x0 + x1) * 0.5;
                            ((mid - 9.0).max(plot_x0), (mid + 9.0).min(plot_x0 + plot_w))
                        } else {
                            (x0, x1)
                        };
                        let py = y + 22.0 + ((lane_idx % 2) as f32) * 26.0;
                        lane_idx += 1;
                        let col = if pf.strand == '+' {
                            egui::Color32::from_rgb(37, 99, 235)
                        } else {
                            egui::Color32::from_rgb(234, 88, 12)
                        };
                        let body = if pf.strand == '+' {
                            egui::Rect::from_min_max(
                                egui::pos2(lx, py - 4.0),
                                egui::pos2((rx - 6.0).max(lx + 2.0), py + 4.0),
                            )
                        } else {
                            egui::Rect::from_min_max(
                                egui::pos2((lx + 6.0).min(rx - 2.0), py - 4.0),
                                egui::pos2(rx, py + 4.0),
                            )
                        };
                        let head = if pf.strand == '+' {
                            vec![
                                egui::pos2(rx, py),
                                egui::pos2((rx - 7.0).max(lx), py - 6.5),
                                egui::pos2((rx - 7.0).max(lx), py + 6.5),
                            ]
                        } else {
                            vec![
                                egui::pos2(lx, py),
                                egui::pos2((lx + 7.0).min(rx), py - 6.5),
                                egui::pos2((lx + 7.0).min(rx), py + 6.5),
                            ]
                        };
                        painter.rect_filled(body, egui::CornerRadius::same(2), col);
                        painter.add(egui::Shape::convex_polygon(head, col, egui::Stroke::NONE));
                        if pf.tail.is_some() {
                            let trect = if pf.strand == '+' {
                                egui::Rect::from_min_max(
                                    egui::pos2((lx - 8.0).max(plot_x0), py - 3.5),
                                    egui::pos2(lx, py + 3.5),
                                )
                            } else {
                                egui::Rect::from_min_max(
                                    egui::pos2(rx, py - 3.5),
                                    egui::pos2((rx + 8.0).min(plot_x0 + plot_w), py + 3.5),
                                )
                            };
                            painter.rect_filled(
                                trect,
                                egui::CornerRadius::same(2),
                                egui::Color32::from_rgb(147, 51, 234),
                            );
                        }
                        let is_sel = app
                            .browser_state
                            .selected_primer_info
                            .as_ref()
                            .map(|s| s.name == pf.name && s.start == pf.start)
                            .unwrap_or(false);
                        let hit = egui::Rect::from_min_max(
                            egui::pos2(lx - 4.0, py - 9.0),
                            egui::pos2(rx + 4.0, py + 9.0),
                        );
                        if is_sel {
                            painter.rect_stroke(
                                hit,
                                egui::CornerRadius::same(3),
                                egui::Stroke::new(1.8_f32, egui::Color32::from_rgb(250, 204, 21)),
                                egui::StrokeKind::Outside,
                            );
                        }
                        let short = pf.name.rsplit('_').next().unwrap_or(&pf.name);
                        painter.text(
                            egui::pos2((lx + rx) * 0.5, py - 9.0),
                            egui::Align2::CENTER_BOTTOM,
                            short,
                            egui::FontId::monospace(9.5),
                            if dark {
                                egui::Color32::from_rgb(226, 232, 240)
                            } else {
                                egui::Color32::from_rgb(30, 41, 59)
                            },
                        );
                        if let Some(pos) = ui.input(|i| i.pointer.hover_pos()) {
                            if hit.contains(pos) {
                                hover_tip = Some(format!(
                                    "{} ({})\n{}:{}..{} | {} nt | Tm {:.1}°C | GC {:.1}%\n(Click to view sequence)",
                                    pf.name,
                                    pf.strand,
                                    pf.chrom,
                                    pf.start,
                                    pf.end,
                                    pf.seq_full.len(),
                                    pf.tm_c,
                                    pf.gc_pct
                                ));
                            }
                        }
                        if let Some(cp) = clicked_pos {
                            if hit.contains(cp) {
                                app.browser_state.selected_primer_info = Some(pf.clone());
                            }
                        }
                    }
                }
            }
            TrackData::Ab1(_) => {}
        }
        y += th;
        painter.line_segment(
            [egui::pos2(full_rect.left(), y), egui::pos2(full_rect.right(), y)],
            egui::Stroke::new(1.0_f32, sep_col),
        );
    }

    // === 5. BLUE SELECTION OVERLAY (Shift + Left-Drag) ===
    let mut sel_rect_opt: Option<egui::Rect> = None;
    if let Some((sc, ss, se)) = &app.browser_state.selection {
        if sc.eq_ignore_ascii_case(&chrom) && (*se as f64) >= v_start && (*ss as f64) <= v_end {
            let x0 = bp_to_x(*ss as f64).max(plot_x0);
            let x1 = bp_to_x((*se + 1) as f64).min(plot_x0 + plot_w).max(x0 + 2.0);
            let srect = egui::Rect::from_min_max(
                egui::pos2(x0, full_rect.top() + RULER_H),
                egui::pos2(x1, full_rect.bottom()),
            );
            painter.rect_filled(
                srect,
                0.0,
                egui::Color32::from_rgba_unmultiplied(45, 130, 235, 65),
            );
            painter.rect_stroke(
                srect,
                0.0,
                egui::Stroke::new(1.5_f32, egui::Color32::from_rgb(35, 110, 220)),
                egui::StrokeKind::Inside,
            );
            let badge = format!(
                "{}:{}-{} ({} bp)",
                sc,
                fmt_bp(*ss),
                fmt_bp(*se),
                fmt_bp(se.saturating_sub(*ss) + 1)
            );
            painter.text(
                egui::pos2((x0 + x1) * 0.5, full_rect.top() + RULER_H + 12.0),
                egui::Align2::CENTER_CENTER,
                badge,
                egui::FontId::proportional(11.0),
                egui::Color32::from_rgb(20, 75, 165),
            );
            sel_rect_opt = Some(srect);
        }
    }

    // --- Hover Tooltip ---
    if let Some(tip) = hover_tip {
        resp.clone().on_hover_text(tip);
    }

    // --- Mouse Interaction (Scroll zoom, Pan, Shift+Click zoom, Shift+Drag select, Right-click menus) ---
    let shift_down = ui.input(|i| i.modifiers.shift);
    let len = app.browser_state.current_chrom_len().max(1);

    if resp.hovered() {
        let scroll_y = ui.input(|i| i.smooth_scroll_delta.y);
        if scroll_y.abs() > 1.0 {
            if let Some(p) = pointer_pos {
                if p.x >= plot_x0 {
                    let anchor = x_to_bp(p.x);
                    let factor = if scroll_y > 0.0 { 0.8 } else { 1.25 };
                    app.browser_state.zoom_factor(factor, anchor);
                }
            }
        }
    }

    if resp.drag_started_by(egui::PointerButton::Primary) {
        if let Some(p) = resp.interact_pointer_pos() {
            if p.x >= plot_x0 && shift_down {
                let bp = (x_to_bp(p.x).round() as usize).clamp(1, len);
                app.browser_state.drag_select_anchor = Some(bp);
                app.browser_state.selection = Some((chrom.clone(), bp, bp));
            }
        }
    }

    if resp.dragged_by(egui::PointerButton::Primary) {
        if let Some(anchor) = app.browser_state.drag_select_anchor {
            if let Some(p) = pointer_pos {
                let cur = (x_to_bp(p.x).round() as usize).clamp(1, len);
                let s = anchor.min(cur);
                let e = anchor.max(cur);
                app.browser_state.selection = Some((chrom.clone(), s, e));
            }
        } else {
            let dx = resp.drag_delta().x;
            if dx.abs() > 0.2 {
                let bp_delta = (dx / plot_w) as f64 * span;
                app.browser_state.view_start -= bp_delta;
                app.browser_state.view_end -= bp_delta;
                app.browser_state.clamp_view();
                app.browser_state.locus_input = format!(
                    "{}:{}-{}",
                    app.browser_state.active_chrom,
                    app.browser_state.view_start as usize,
                    app.browser_state.view_end as usize
                );
            }
        }
    }

    if resp.drag_stopped_by(egui::PointerButton::Primary) {
        app.browser_state.drag_select_anchor = None;
    }

    if resp.clicked_by(egui::PointerButton::Primary) && shift_down {
        if let Some(p) = resp.interact_pointer_pos() {
            if p.x >= plot_x0 {
                let anchor = x_to_bp(p.x);
                app.browser_state.zoom_factor(0.5, anchor);
            }
        }
    }

    if resp.clicked_by(egui::PointerButton::Secondary) {
        if let Some(p) = resp.interact_pointer_pos() {
            let mut target: Option<BrowserContextMenu> = None;
            // Priority 1: ROI red bar
            for hr in hit_rois.iter().rev() {
                if hr.rect.contains(p) {
                    target = Some(BrowserContextMenu::Roi { roi_id: hr.roi_id });
                    break;
                }
            }
            // Priority 2: Active blue selection
            if target.is_none() {
                if let (Some(sr), Some((sc, ss, se))) =
                    (sel_rect_opt, app.browser_state.selection.clone())
                {
                    if sr.contains(p) {
                        target = Some(BrowserContextMenu::Selection {
                            chrom: sc,
                            start: ss,
                            end: se,
                        });
                    }
                }
            }
            // Priority 3: Feature (GTF/GFF3 gene or BED)
            if target.is_none() {
                for hf in hit_features.iter().rev() {
                    if hf.rect.contains(p) {
                        target = Some(BrowserContextMenu::Feature {
                            label: hf.label.clone(),
                            chrom: hf.chrom.clone(),
                            start: hf.start,
                            end: hf.end,
                            strand: hf.strand,
                            gene_id: hf.gene_id.clone(),
                        });
                        break;
                    }
                }
            }
            if target.is_some() {
                app.browser_state.context_menu = target;
                app.browser_state.context_pos = p;
            }
        }
    }
    let _ = ctx;
}

fn draw_context_menu(app: &mut PrimerManApp, ctx: &egui::Context, zh: bool) {
    let Some(menu) = app.browser_state.context_menu.clone() else {
        return;
    };
    let pos = app.browser_state.context_pos;
    let mut close = false;

    let area_resp = egui::Area::new(egui::Id::new("browser_context_menu_area"))
        .fixed_pos(pos)
        .order(egui::Order::Foreground)
        .show(ctx, |ui| {
            egui::Frame::menu(ui.style()).show(ui, |ui| {
                ui.set_min_width(235.0);
                match menu {
                    BrowserContextMenu::Selection { chrom, start, end } => {
                        let strand = if app.browser_state.seq_strand_minus { '-' } else { '+' };
                        let len = end.saturating_sub(start) + 1;
                        ui.label(
                            egui::RichText::new(format!("{}:{}-{} ({} bp)", chrom, start, end, len))
                                .strong()
                                .size(11.0),
                        );
                        ui.separator();
                        if ui.button(tr(zh, "Download Selected Sequence (FASTA)…", "下载选区序列 (FASTA)…")).clicked() {
                            if let Some(g) = &app.browser_state.genome {
                                let opts = FlankExtractOptions {
                                    strand_aware: false,
                                    soft_mask: false,
                                    force_revcomp: app.browser_state.seq_strand_minus,
                                    ..Default::default()
                                };
                                if let Ok(ext) = extract_sequence_with_flanks(g, "", &chrom, start, end, strand, &opts) {
                                    if let Some(msg) = save_fasta_dialog(&ext.header, &ext.sequence, &format!("{}_{}_{}", chrom, start, end)) {
                                        app.browser_state.status_msg = msg;
                                    }
                                }
                            }
                            close = true;
                        }
                        if ui.button(tr(zh, "Extract / Preview with Flanks…", "提取/预览上下游扩展序列…")).clicked() {
                            app.browser_state.open_flank_modal(
                                format!("{}:{}-{}", chrom, start, end),
                                chrom.clone(),
                                start,
                                end,
                                strand,
                                0,
                                0,
                                app.browser_state.seq_strand_minus,
                            );
                            close = true;
                        }
                        if ui.button(tr(zh, "Copy Selected Sequence", "复制选区序列")).clicked() {
                            if let Some(g) = &app.browser_state.genome {
                                let opts = FlankExtractOptions {
                                    strand_aware: false,
                                    soft_mask: false,
                                    force_revcomp: app.browser_state.seq_strand_minus,
                                    ..Default::default()
                                };
                                if let Ok(ext) = extract_sequence_with_flanks(g, "", &chrom, start, end, strand, &opts) {
                                    ctx.copy_text(ext.sequence);
                                    app.browser_state.status_msg = format!("Copied {} bp to clipboard.", len);
                                }
                            }
                            close = true;
                        }
                        if ui.button(tr(zh, "Send to Primer Design", "发送到引物设计")).clicked() {
                            if let Some(g) = &app.browser_state.genome {
                                let opts = FlankExtractOptions {
                                    strand_aware: false,
                                    soft_mask: false,
                                    force_revcomp: app.browser_state.seq_strand_minus,
                                    ..Default::default()
                                };
                                if let Ok(ext) = extract_sequence_with_flanks(g, "", &chrom, start, end, strand, &opts) {
                                    send_seq_to_primer_design(app, format!("{}_{}_{}", chrom, start, end), ext.header, ext.sequence);
                                }
                            }
                            close = true;
                        }
                        if ui.button(tr(zh, "Send to Interactive MD Map", "一键置入交互式 MD 文档")).clicked() {
                            let spec = crate::model::primer_map::build_browser_primer_map(
                                &chrom,
                                start,
                                end,
                                app.browser_state.genome.as_ref(),
                                app.browser_state.annotation.as_ref(),
                                &app.browser_state.tracks,
                            );
                            app.whiteboard.open_interactive_md_doc(spec.to_markdown(), false);
                            app.active_tab = WorkspaceTab::Whiteboard;
                            app.set_status(
                                format!("Sent selection ({chrom}:{start}..{end}) to interactive Markdown map."),
                                false,
                            );
                            close = true;
                        }
                        if ui.button(tr(zh, "Save as Region of Interest (ROI)", "保存为 ROI 标记区域")).clicked() {
                            let id = app.browser_state.next_roi_id;
                            app.browser_state.next_roi_id += 1;
                            app.browser_state.rois.push(RegionOfInterest {
                                id,
                                name: format!("ROI_{}", id),
                                chrom,
                                start,
                                end,
                                strand,
                            });
                            close = true;
                        }
                        if ui.button(tr(zh, "Clear Selection", "清除选区")).clicked() {
                            app.browser_state.selection = None;
                            close = true;
                        }
                    }
                    BrowserContextMenu::Feature { label, chrom, start, end, strand, gene_id } => {
                        ui.label(egui::RichText::new(format!("{} ({})", label, strand)).strong().size(11.0));
                        ui.separator();
                        if ui.button(tr(zh, "Copy / Extract Sequence with Flanks…", "提取带上下游扩展序列…")).clicked() {
                            app.browser_state.open_flank_modal(label.clone(), chrom.clone(), start, end, strand, 1000, 1000, false);
                            close = true;
                        }
                        if ui.button(tr(zh, "Download Feature Sequence (FASTA)…", "下载 Feature 序列 (FASTA)…")).clicked() {
                            if let Some(g) = &app.browser_state.genome {
                                let opts = FlankExtractOptions {
                                    strand_aware: strand == '-',
                                    soft_mask: false,
                                    ..Default::default()
                                };
                                if let Ok(ext) = extract_sequence_with_flanks(g, &label, &chrom, start, end, strand, &opts) {
                                    if let Some(msg) = save_fasta_dialog(&ext.header, &ext.sequence, &label) {
                                        app.browser_state.status_msg = msg;
                                    }
                                }
                            }
                            close = true;
                        }
                        if ui.button(tr(zh, "Send to Primer Design", "发送到引物设计")).clicked() {
                            if let Some(g) = &app.browser_state.genome {
                                let opts = FlankExtractOptions {
                                    strand_aware: strand == '-',
                                    soft_mask: false,
                                    ..Default::default()
                                };
                                if let Ok(ext) = extract_sequence_with_flanks(g, &label, &chrom, start, end, strand, &opts) {
                                    send_seq_to_primer_design(app, label, ext.header, ext.sequence);
                                }
                            }
                            close = true;
                        }
                        if let Some(gid) = gene_id {
                            if ui.button(tr(zh, "Send to Knockout (1F-8R)", "发送到敲除引物设计 (1F-8R)")).clicked() {
                                app.ko_state.prefill_gene_for_knockout(&gid);
                                app.active_tab = WorkspaceTab::Knockout;
                                close = true;
                            }
                        }
                    }
                    BrowserContextMenu::Roi { roi_id } => {
                        let roi_opt = app.browser_state.rois.iter().find(|r| r.id == roi_id).cloned();
                        if let Some(roi) = roi_opt {
                            ui.label(egui::RichText::new(&roi.name).strong().size(11.0));
                            ui.separator();
                            if ui.button(tr(zh, "Download Sequence (FASTA)…", "下载 ROI 序列 (FASTA)…")).clicked() {
                                if let Some(g) = &app.browser_state.genome {
                                    let opts = FlankExtractOptions {
                                        strand_aware: false,
                                        soft_mask: false,
                                        ..Default::default()
                                    };
                                    if let Ok(ext) = extract_sequence_with_flanks(g, &roi.name, &roi.chrom, roi.start, roi.end, roi.strand, &opts) {
                                        if let Some(msg) = save_fasta_dialog(&ext.header, &ext.sequence, &roi.name) {
                                            app.browser_state.status_msg = msg;
                                        }
                                    }
                                }
                                close = true;
                            }
                            if ui.button(tr(zh, "Extract Sequence with Flanks…", "提取 ROI 上下游扩展序列…")).clicked() {
                                app.browser_state.open_flank_modal(roi.name.clone(), roi.chrom.clone(), roi.start, roi.end, roi.strand, 500, 500, false);
                                close = true;
                            }
                            if ui.button(tr(zh, "Copy Sequence", "复制 ROI 序列")).clicked() {
                                if let Some(g) = &app.browser_state.genome {
                                    if let Some(s) = g.slice_1based(&roi.chrom, roi.start, roi.end) {
                                        ctx.copy_text(s);
                                        app.browser_state.status_msg = format!("Copied ROI '{}' to clipboard.", roi.name);
                                    }
                                }
                                close = true;
                            }
                            if ui.button(tr(zh, "Delete ROI", "删除 ROI")).clicked() {
                                app.browser_state.rois.retain(|r| r.id != roi_id);
                                close = true;
                            }
                        } else {
                            close = true;
                        }
                    }
                }
            });
        });

    if !close && (ctx.input(|i| i.key_pressed(egui::Key::Escape)) || area_resp.response.clicked_elsewhere()) {
        close = true;
    }
    if close {
        app.browser_state.context_menu = None;
    }
}

fn draw_ab1_panel(app: &mut PrimerManApp, ui: &mut egui::Ui, dark: bool, zh: bool) {
    let ab1_list: Vec<(u64, String)> = app
        .browser_state
        .tracks
        .iter()
        .filter_map(|t| {
            if matches!(t.data, TrackData::Ab1(_)) {
                Some((t.id, t.name.clone()))
            } else {
                None
            }
        })
        .collect();
    if ab1_list.is_empty() {
        return;
    }
    let active_id = app
        .browser_state
        .active_ab1_id
        .filter(|id| ab1_list.iter().any(|(x, _)| x == id))
        .unwrap_or(ab1_list[0].0);
    app.browser_state.active_ab1_id = Some(active_id);

    ui.horizontal_wrapped(|ui| {
        ui.label(egui::RichText::new(tr(zh, "Sanger Trace (.ab1):", "Sanger 测序峰图 (.ab1):")).strong());
        for (id, name) in &ab1_list {
            ui.selectable_value(&mut app.browser_state.active_ab1_id, Some(*id), name);
        }
        ui.separator();
        ui.label("X:");
        ui.add(egui::Slider::new(&mut app.browser_state.ab1_zoom_x, 0.5..=8.0).show_value(false));
        ui.label("Y:");
        ui.add(egui::Slider::new(&mut app.browser_state.ab1_zoom_y, 0.4..=4.0).show_value(false));
        let trace_clone = app.browser_state.tracks.iter().find(|t| t.id == active_id).and_then(|t| {
            if let TrackData::Ab1(tr) = &t.data {
                Some(tr.clone())
            } else {
                None
            }
        });
        if let Some(ab1) = trace_clone {
            if ui.button(tr(zh, "Copy Seq", "复制序列")).clicked() {
                ui.ctx().copy_text(ab1.bases.clone());
                app.browser_state.status_msg = format!("Copied {} bases from {}.", ab1.bases.len(), ab1.name);
            }
            if ui.button(tr(zh, "Save FASTA…", "保存 FASTA…")).clicked() {
                if let Some(msg) = save_fasta_dialog(&ab1.name, &ab1.bases, &ab1.name) {
                    app.browser_state.status_msg = msg;
                }
            }
            if ui.button(tr(zh, "→ Primer Design", "→ 发送到引物设计")).clicked() {
                send_seq_to_primer_design(app, ab1.name.clone(), format!("Sanger AB1 trace {}", ab1.name), ab1.bases);
                return;
            }
            if ui.button(tr(zh, "→ Align to Reference", "→ 参照序列峰图对照")).clicked() {
                if app.trace_align.ref_seq.is_empty() {
                    if let Some(doc) = app.active_doc().cloned() {
                        if doc.seq_type == crate::model::sequence::SeqType::Dna
                            && !doc.original_seq.is_empty()
                        {
                            app.trace_align
                                .set_reference(doc.name.clone(), doc.original_seq.clone());
                        }
                    }
                }
                let trace_name = ab1.name.clone();
                app.trace_align.add_ab1_trace(ab1);
                if !app.trace_align.ref_seq.is_empty() {
                    app.trace_align.realign_all();
                } else {
                    app.trace_align.status_msg = format!(
                        "Loaded '{}'. Select or load a Reference DNA sequence to align.",
                        trace_name
                    );
                }
                app.active_tab = crate::ui::app::WorkspaceTab::TraceAlign;
                return;
            }
        }
    });

    let Some(trace) = app.browser_state.tracks.iter().find(|t| t.id == active_id).and_then(|t| {
        if let TrackData::Ab1(tr) = &t.data {
            Some(tr)
        } else {
            None
        }
    }) else {
        return;
    };

    let n_samples = trace.channels.iter().map(|c| c.len()).max().unwrap_or(0);
    let max_val = trace
        .channels
        .iter()
        .flat_map(|c| c.iter())
        .copied()
        .max()
        .unwrap_or(1)
        .max(1) as f32;
    let total_w = ((n_samples as f32) * app.browser_state.ab1_zoom_x).max(ui.available_width());
    let panel_h = 172.0_f32;

    egui::ScrollArea::horizontal()
        .id_salt("ab1_trace_scroll")
        .auto_shrink([false, true])
        .show(ui, |ui| {
            let (rect, resp) = ui.allocate_exact_size(egui::vec2(total_w, panel_h), egui::Sense::hover());
            let painter = ui.painter_at(rect);
            painter.rect_filled(
                rect,
                3.0,
                if dark {
                    egui::Color32::from_rgb(20, 24, 30)
                } else {
                    egui::Color32::WHITE
                },
            );
            let curve_top = rect.top() + 36.0;
            let curve_bot = rect.bottom() - 8.0;
            let curve_h = (curve_bot - curve_top).max(40.0);
            let x_step = app.browser_state.ab1_zoom_x;

            // Quality bars + Base calls at peak locations
            let base_bytes = trace.bases.as_bytes();
            for (i, &ploc) in trace.peak_locs.iter().enumerate() {
                let px = rect.left() + (ploc as f32) * x_step;
                if let Some(&q) = trace.qualities.get(i) {
                    let qh = (q as f32 / 60.0).clamp(0.0, 1.0) * 16.0;
                    let qcol = if q >= 30 {
                        egui::Color32::from_rgb(65, 165, 95)
                    } else if q >= 20 {
                        egui::Color32::from_rgb(220, 175, 55)
                    } else {
                        egui::Color32::from_rgb(215, 75, 65)
                    };
                    painter.rect_filled(
                        egui::Rect::from_min_max(
                            egui::pos2(px - 2.0, rect.top() + 18.0 - qh),
                            egui::pos2(px + 2.0, rect.top() + 18.0),
                        ),
                        0.0,
                        qcol,
                    );
                }
                if let Some(&bb) = base_bytes.get(i) {
                    let ch = bb as char;
                    painter.text(
                        egui::pos2(px, rect.top() + 26.0),
                        egui::Align2::CENTER_CENTER,
                        ch.to_string(),
                        egui::FontId::monospace(10.5),
                        base_color(ch, dark),
                    );
                }
            }

            // 4-color dye trace curves
            let vis_min_x = ui.clip_rect().left() - 20.0;
            let vis_max_x = ui.clip_rect().right() + 20.0;
            for ch_idx in 0..4usize {
                let samples = &trace.channels[ch_idx];
                if samples.len() < 2 {
                    continue;
                }
                let col = base_color(trace.base_order[ch_idx], dark);
                let i0 = ((vis_min_x - rect.left()) / x_step).floor().max(0.0) as usize;
                let i1 = ((vis_max_x - rect.left()) / x_step)
                    .ceil()
                    .clamp(0.0, (samples.len() - 1) as f32) as usize;
                if i1 <= i0 {
                    continue;
                }
                let mut pts = Vec::with_capacity(i1 - i0 + 1);
                for s in i0..=i1 {
                    let px = rect.left() + (s as f32) * x_step;
                    let norm = ((samples[s] as f32) / max_val * app.browser_state.ab1_zoom_y).clamp(0.0, 1.0);
                    let py = curve_bot - norm * curve_h;
                    pts.push(egui::pos2(px, py));
                }
                painter.add(egui::Shape::line(pts, egui::Stroke::new(1.3_f32, col)));
            }

            // Hover readout
            if let Some(p) = ui.input(|i| i.pointer.hover_pos()) {
                if rect.contains(p) {
                    let sample_pos = (p.x - rect.left()) / x_step;
                    if let Some((bi, &pl)) = trace
                        .peak_locs
                        .iter()
                        .enumerate()
                        .min_by_key(|(_, pl)| ((**pl as f32 - sample_pos).abs() * 10.0) as i32)
                    {
                        if (pl as f32 - sample_pos).abs() <= 8.0 {
                            let ch = base_bytes.get(bi).copied().unwrap_or(b'N') as char;
                            let q = trace.qualities.get(bi).copied().unwrap_or(0);
                            resp.on_hover_text(format!("Base #{} : {}  |  Q = {}  |  Peak @ {}", bi + 1, ch, q, pl));
                        }
                    }
                }
            }
        });
}

pub fn draw_modals(app: &mut PrimerManApp, ctx: &egui::Context) {
    if !app.browser_state.flank_modal.open {
        return;
    }
    let zh = app.is_zh();
    let mut open = app.browser_state.flank_modal.open;
    let mut dirty = false;
    let mut send_to_primer: Option<(String, String, String)> = None;

    egui::Window::new(tr(
        zh,
        "Extract Sequence with Flanking Regions",
        "提取带上下游扩展的序列",
    ))
    .open(&mut open)
    .default_size([680.0, 440.0])
    .resizable(true)
    .show(ctx, |ui| {
        let fm = &mut app.browser_state.flank_modal;
        ui.label(
            egui::RichText::new(format!(
                "{} — {}:{}-{} (strand {})",
                fm.label,
                fm.chrom,
                fmt_bp(fm.core_start),
                fmt_bp(fm.core_end),
                fm.strand
            ))
            .strong(),
        );
        ui.separator();

        ui.horizontal_wrapped(|ui| {
            ui.label(tr(zh, "Upstream (5') bp:", "上游 (5') 扩展 bp:"));
            if ui
                .add(egui::DragValue::new(&mut fm.opts.upstream_bp).range(0..=50_000).speed(50.0))
                .changed()
            {
                dirty = true;
            }
            for preset in [0usize, 500, 1000, 2000] {
                if ui.small_button(format!("{}", preset)).clicked() {
                    fm.opts.upstream_bp = preset;
                    dirty = true;
                }
            }
        });
        ui.horizontal_wrapped(|ui| {
            ui.label(tr(zh, "Downstream (3') bp:", "下游 (3') 扩展 bp:"));
            if ui
                .add(egui::DragValue::new(&mut fm.opts.downstream_bp).range(0..=50_000).speed(50.0))
                .changed()
            {
                dirty = true;
            }
            for preset in [0usize, 500, 1000, 2000] {
                if ui.small_button(format!("{}", preset)).clicked() {
                    fm.opts.downstream_bp = preset;
                    dirty = true;
                }
            }
        });
        ui.horizontal_wrapped(|ui| {
            if ui
                .checkbox(
                    &mut fm.opts.strand_aware,
                    tr(zh, "Strand-aware (5'→3', auto rev-comp on '-' strand)", "链方向感知 (负链自动反向互补为 5'→3')"),
                )
                .changed()
            {
                dirty = true;
            }
            if ui
                .checkbox(
                    &mut fm.opts.soft_mask,
                    tr(zh, "Soft-mask flanks (lowercase flanks, UPPERCASE core)", "软遮蔽 (上下游小写，核心大写)"),
                )
                .changed()
            {
                dirty = true;
            }
            if ui
                .checkbox(
                    &mut fm.opts.force_revcomp,
                    tr(zh, "Reverse Complement", "额外反向互补"),
                )
                .changed()
            {
                dirty = true;
            }
        });

        if dirty {
            // Recompute after releasing borrow below
        } else if let Some(ext) = &fm.cached_result {
            if ext.clamped_left || ext.clamped_right {
                ui.colored_label(
                    egui::Color32::from_rgb(205, 120, 20),
                    tr(
                        zh,
                        "Note: requested flanking region reached chromosome boundary and was safely clamped.",
                        "提示：上下游扩展触及染色体边界，已自动安全截断。",
                    ),
                );
            }
            ui.label(
                egui::RichText::new(format!(
                    ">{}  |  GC: {:.1}%",
                    ext.header,
                    gc_percent(&ext.sequence.to_ascii_uppercase())
                ))
                .size(11.0)
                .color(egui::Color32::GRAY),
            );
            ui.separator();
            let mut preview = ext.sequence.clone();
            egui::ScrollArea::vertical()
                .max_height(210.0)
                .show(ui, |ui| {
                    ui.add(
                        egui::TextEdit::multiline(&mut preview)
                            .desired_width(f32::INFINITY)
                            .font(egui::TextStyle::Monospace)
                            .interactive(false),
                    );
                });
            ui.separator();
            ui.horizontal(|ui| {
                if ui.button(tr(zh, "Copy Sequence", "复制序列")).clicked() {
                    ctx.copy_text(ext.sequence.clone());
                    app.browser_state.status_msg = format!("Copied {} bp.", ext.sequence.len());
                }
                if ui.button(tr(zh, "Save FASTA…", "保存 FASTA…")).clicked() {
                    if let Some(msg) = save_fasta_dialog(&ext.header, &ext.sequence, &fm.label) {
                        app.browser_state.status_msg = msg;
                    }
                }
                if ui.button(tr(zh, "Send to Primer Design", "发送到引物设计")).clicked() {
                    send_to_primer = Some((
                        fm.label.clone(),
                        ext.header.clone(),
                        ext.sequence.clone(),
                    ));
                }
            });
        }
    });

    if dirty {
        app.browser_state.recompute_flank_preview();
    }
    if let Some((name, header, seq)) = send_to_primer {
        send_seq_to_primer_design(app, name, header, seq);
        open = false;
    }
    app.browser_state.flank_modal.open = open;
}
