//! Sanger `.ab1` chromatogram vs reference sequence alignment UI.

use crate::bio::trace_align::{
    align_ab1_to_reference, format_diff_report_csv, format_diff_report_txt, AlignedTrace,
    TraceDiffKind,
};
use crate::genome_browser::parsers::{load_ab1, load_fasta};
use crate::genome_browser::{Ab1Trace, TrackData};
use crate::model::codon::{load_embedded_codon_tables, CodonTable};
use crate::model::iupac::{aa_info, sanitize_dna};
use crate::model::sequence::SeqType;
use crate::ui::app::PrimerManApp;
use crate::ui::{base_color, tr};
use eframe::egui;

const GUTTER_W: f32 = 178.0;
const REF_HEADER_BASE_H: f32 = 46.0;
const REF_AA_RIBBON_H: f32 = 22.0;
const BASE_STRIP_H: f32 = 24.0;
const QUAL_STRIP_H: f32 = 16.0;

#[derive(Clone)]
struct FlattenedDiffRow {
    trace_name: String,
    is_reverse: bool,
    ref_pos_1: usize,
    read_pos_1: Option<usize>,
    kind: TraceDiffKind,
    ref_base: String,
    read_base: String,
    quality: Option<u8>,
    het_secondary: Option<(char, f32)>,
    aa_change: Option<String>,
}

pub struct TraceAlignState {
    pub ref_name: String,
    pub ref_seq: String,
    pub raw_traces: Vec<(u64, Ab1Trace)>,
    pub aligned: Vec<AlignedTrace>,
    pub next_id: u64,

    pub het_ratio_threshold: f32,
    pub show_het_peaks: bool,
    pub show_quality_bars: bool,
    /// 0 = Off, 1..=3 = reading frame +1/+2/+3.
    pub translation_frame: usize,
    pub col_width: f32,
    pub trace_height: f32,
    pub amp_scale: f32,

    pub focus_ref_pos_1: Option<usize>,
    pub pending_scroll_x: Option<f32>,
    pub last_viewport_w: f32,
    pub selected_diff_idx: Option<usize>,
    pub status_msg: String,
    pub std_codon_table: CodonTable,
}

impl Default for TraceAlignState {
    fn default() -> Self {
        let tables = load_embedded_codon_tables();
        let std_codon_table = tables
            .into_iter()
            .next()
            .expect("embedded genetic code table must exist");
        Self {
            ref_name: String::new(),
            ref_seq: String::new(),
            raw_traces: Vec::new(),
            aligned: Vec::new(),
            next_id: 1,
            het_ratio_threshold: 0.30,
            show_het_peaks: true,
            show_quality_bars: true,
            translation_frame: 0,
            col_width: 15.0,
            trace_height: 115.0,
            amp_scale: 1.0,
            focus_ref_pos_1: None,
            pending_scroll_x: None,
            last_viewport_w: 800.0,
            selected_diff_idx: None,
            status_msg: String::new(),
            std_codon_table,
        }
    }
}

impl TraceAlignState {
    pub fn set_reference(&mut self, name: String, seq: String) {
        self.ref_name = name;
        self.ref_seq = sanitize_dna(&seq);
        self.focus_ref_pos_1 = None;
        self.selected_diff_idx = None;
        self.pending_scroll_x = Some(0.0);
        if !self.raw_traces.is_empty() && !self.ref_seq.is_empty() {
            self.realign_all();
        }
    }

    pub fn add_ab1_trace(&mut self, trace: Ab1Trace) -> u64 {
        let id = self.next_id;
        self.next_id += 1;
        self.raw_traces.push((id, trace));
        id
    }

    pub fn remove_trace(&mut self, id: u64) {
        self.raw_traces.retain(|(x, _)| *x != id);
        self.aligned.retain(|a| a.id != id);
        self.selected_diff_idx = None;
    }

    pub fn realign_all(&mut self) {
        if self.ref_seq.is_empty() {
            self.aligned.clear();
            self.status_msg = "Please select or load a Reference DNA sequence first.".to_string();
            return;
        }
        let prev_vis: std::collections::HashMap<u64, bool> = self
            .aligned
            .iter()
            .map(|a| (a.id, a.visible))
            .collect();
        let frame_opt = if (1..=3).contains(&self.translation_frame) {
            Some(self.translation_frame)
        } else {
            None
        };

        let mut new_aligned = Vec::with_capacity(self.raw_traces.len());
        let mut errors = Vec::new();
        for (id, trace) in &self.raw_traces {
            match align_ab1_to_reference(
                *id,
                trace,
                &self.ref_seq,
                self.het_ratio_threshold,
                frame_opt,
                &self.std_codon_table,
            ) {
                Ok(mut aln) => {
                    if let Some(&v) = prev_vis.get(id) {
                        aln.visible = v;
                    }
                    new_aligned.push(aln);
                }
                Err(e) => errors.push(format!("{}: {}", trace.name, e)),
            }
        }
        let diff_total: usize = new_aligned.iter().map(|a| a.diffs.len()).sum();
        self.aligned = new_aligned;
        if errors.is_empty() {
            self.status_msg = format!(
                "Aligned {} trace(s) to '{}' ({} bp) — {} difference(s) found.",
                self.aligned.len(),
                self.ref_name,
                self.ref_seq.len(),
                diff_total
            );
        } else {
            self.status_msg = format!(
                "Aligned {} trace(s); errors: {}",
                self.aligned.len(),
                errors.join(" | ")
            );
        }
    }

    pub fn jump_to_ref_pos(&mut self, ref_pos_1: usize) {
        self.focus_ref_pos_1 = Some(ref_pos_1);
        let x = (ref_pos_1.saturating_sub(1) as f32) * self.col_width;
        let target = (x - self.last_viewport_w * 0.45).max(0.0);
        self.pending_scroll_x = Some(target);
    }
}

fn channel_color(base: char, dark: bool) -> egui::Color32 {
    match base.to_ascii_uppercase() {
        'A' => {
            if dark {
                egui::Color32::from_rgb(76, 224, 118)
            } else {
                egui::Color32::from_rgb(16, 148, 56)
            }
        }
        'T' | 'U' => {
            if dark {
                egui::Color32::from_rgb(255, 102, 92)
            } else {
                egui::Color32::from_rgb(212, 36, 36)
            }
        }
        'G' => {
            if dark {
                egui::Color32::from_rgb(245, 200, 72)
            } else {
                egui::Color32::from_rgb(40, 42, 46)
            }
        }
        'C' => {
            if dark {
                egui::Color32::from_rgb(86, 174, 255)
            } else {
                egui::Color32::from_rgb(24, 92, 214)
            }
        }
        _ => egui::Color32::GRAY,
    }
}

fn collect_visible_diffs(aligned: &[AlignedTrace], include_het: bool) -> Vec<FlattenedDiffRow> {
    let mut rows = Vec::new();
    for t in aligned {
        if !t.visible {
            continue;
        }
        for d in &t.diffs {
            if !include_het && d.kind == TraceDiffKind::HetDoublePeak {
                continue;
            }
            rows.push(FlattenedDiffRow {
                trace_name: t.name.clone(),
                is_reverse: t.is_reverse,
                ref_pos_1: d.ref_pos_1,
                read_pos_1: d.read_pos_1,
                kind: d.kind,
                ref_base: d.ref_base.clone(),
                read_base: d.read_base.clone(),
                quality: d.quality,
                het_secondary: d.het_secondary,
                aa_change: d.aa_change.clone(),
            });
        }
    }
    rows.sort_by_key(|r| (r.ref_pos_1, r.trace_name.clone(), r.read_pos_1.unwrap_or(0)));
    rows
}

fn load_ab1_files_dialog(state: &mut TraceAlignState) {
    if let Some(paths) = rfd::FileDialog::new()
        .add_filter("Sanger Trace (*.ab1, *.abi)", &["ab1", "abi"])
        .add_filter("All Files", &["*"])
        .pick_files()
    {
        let mut loaded = 0usize;
        let mut errs = Vec::new();
        for p in paths {
            let tmp_id = state.next_id;
            match load_ab1(&p, tmp_id) {
                Ok(track) => {
                    if let TrackData::Ab1(ab1) = track.data {
                        state.add_ab1_trace(ab1);
                        loaded += 1;
                    }
                }
                Err(e) => errs.push(format!("{}: {}", p.display(), e)),
            }
        }
        if loaded > 0 && !state.ref_seq.is_empty() {
            state.realign_all();
        } else if !errs.is_empty() {
            state.status_msg = errs.join(" | ");
        } else if loaded > 0 {
            state.status_msg = format!(
                "Loaded {} .ab1 trace(s). Select or load a Reference DNA sequence to align.",
                loaded
            );
        }
    }
}

fn load_ref_fasta_dialog(state: &mut TraceAlignState) {
    if let Some(path) = rfd::FileDialog::new()
        .add_filter("FASTA (*.fa, *.fasta, *.fna, *.fas)", &["fa", "fasta", "fna", "fas", "txt"])
        .add_filter("All Files", &["*"])
        .pick_file()
    {
        match load_fasta(&path) {
            Ok(genome) => {
                if let Some(chrom) = genome.chrom_order.first() {
                    if let Some(bytes) = genome.chroms.get(chrom) {
                        let seq = String::from_utf8_lossy(bytes).to_string();
                        state.set_reference(chrom.clone(), seq);
                    }
                } else {
                    state.status_msg = "FASTA file contained no sequences.".to_string();
                }
            }
            Err(e) => state.status_msg = format!("Failed to load FASTA: {}", e),
        }
    }
}

pub fn draw(app: &mut PrimerManApp, _ctx: &egui::Context, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    let dark = app.prefs.dark_mode;

    let dna_docs: Vec<(String, String)> = app
        .docs
        .iter()
        .filter(|d| d.seq_type == SeqType::Dna && !d.original_seq.is_empty())
        .map(|d| (d.name.clone(), d.original_seq.clone()))
        .collect();

    // Auto-select active doc as reference ONLY if user clicks or has empty ref when adding traces
    let mut need_realign = false;

    // --- Toolbar Row 1 ---
    ui.horizontal_wrapped(|ui| {
        ui.label(egui::RichText::new(tr(zh, "Reference:", "参照序列:")).strong());
        let selected_label = if app.trace_align.ref_name.is_empty() {
            tr(zh, "(None selected)", "（未选择）").to_string()
        } else {
            format!(
                "{} ({} bp)",
                app.trace_align.ref_name,
                app.trace_align.ref_seq.len()
            )
        };
        egui::ComboBox::from_id_salt("trace_align_ref_combo")
            .selected_text(selected_label)
            .width(210.0)
            .show_ui(ui, |ui| {
                for (name, seq) in &dna_docs {
                    let clean_len = sanitize_dna(seq).len();
                    let label = format!("{} ({} bp)", name, clean_len);
                    let is_sel = app.trace_align.ref_name == *name;
                    if ui.selectable_label(is_sel, label).clicked() {
                        app.trace_align.set_reference(name.clone(), seq.clone());
                    }
                }
            });

        if ui
            .button(tr(zh, "📂 Load Ref FASTA…", "📂 加载参照 FASTA…"))
            .clicked()
        {
            load_ref_fasta_dialog(&mut app.trace_align);
        }

        if ui
            .button(tr(zh, "➕ Add .ab1 Traces…", "➕ 添加 .ab1 峰图（可多选）…"))
            .clicked()
        {
            load_ab1_files_dialog(&mut app.trace_align);
        }

        if ui
            .add_enabled(
                !app.trace_align.ref_seq.is_empty() && !app.trace_align.raw_traces.is_empty(),
                egui::Button::new(tr(zh, "🔄 Re-align", "🔄 重新比对")),
            )
            .clicked()
        {
            need_realign = true;
        }

        ui.separator();

        if ui
            .add_enabled(
                !app.trace_align.aligned.is_empty(),
                egui::Button::new(tr(zh, "💾 Export Diff CSV", "💾 导出差异 CSV")),
            )
            .clicked()
        {
            if let Some(path) = rfd::FileDialog::new()
                .set_file_name(format!("{}_trace_diffs.csv", app.trace_align.ref_name))
                .add_filter("CSV (*.csv)", &["csv"])
                .save_file()
            {
                let csv = format_diff_report_csv(&app.trace_align.ref_name, &app.trace_align.aligned);
                match std::fs::write(&path, csv) {
                    Ok(()) => {
                        app.trace_align.status_msg =
                            format!("Exported CSV report to {}", path.display());
                    }
                    Err(e) => {
                        app.trace_align.status_msg = format!("Failed to save CSV: {}", e);
                    }
                }
            }
        }

        if ui
            .add_enabled(
                !app.trace_align.aligned.is_empty(),
                egui::Button::new(tr(zh, "📄 Export TXT", "📄 导出 TXT")),
            )
            .clicked()
        {
            if let Some(path) = rfd::FileDialog::new()
                .set_file_name(format!("{}_trace_diffs.txt", app.trace_align.ref_name))
                .add_filter("Text (*.txt)", &["txt"])
                .save_file()
            {
                let txt = format_diff_report_txt(&app.trace_align.ref_name, &app.trace_align.aligned);
                match std::fs::write(&path, txt) {
                    Ok(()) => {
                        app.trace_align.status_msg =
                            format!("Exported TXT report to {}", path.display());
                    }
                    Err(e) => {
                        app.trace_align.status_msg = format!("Failed to save TXT: {}", e);
                    }
                }
            }
        }
    });

    // --- Toolbar Row 2 ---
    let diff_rows = collect_visible_diffs(&app.trace_align.aligned, app.trace_align.show_het_peaks);
    ui.horizontal_wrapped(|ui| {
        ui.label(tr(zh, "Het ratio:", "杂合峰阈值:"));
        let het_resp = ui.add(
            egui::Slider::new(&mut app.trace_align.het_ratio_threshold, 0.15..=0.75)
                .fixed_decimals(2),
        );
        if het_resp.drag_stopped() || het_resp.lost_focus() {
            need_realign = true;
        }

        ui.separator();
        ui.label(tr(zh, "Frame:", "翻译框:"));
        let frame_lbl = match app.trace_align.translation_frame {
            1 => "+1",
            2 => "+2",
            3 => "+3",
            _ => tr(zh, "Off", "关闭"),
        };
        egui::ComboBox::from_id_salt("trace_align_frame_combo")
            .selected_text(frame_lbl)
            .width(68.0)
            .show_ui(ui, |ui| {
                if ui
                    .selectable_value(
                        &mut app.trace_align.translation_frame,
                        0,
                        tr(zh, "Off", "关闭"),
                    )
                    .clicked()
                {
                    need_realign = true;
                }
                for f in 1..=3 {
                    if ui
                        .selectable_value(
                            &mut app.trace_align.translation_frame,
                            f,
                            format!("+{}", f),
                        )
                        .clicked()
                    {
                        need_realign = true;
                    }
                }
            });

        ui.separator();
        ui.label(tr(zh, "Zoom X:", "横向缩放:"));
        ui.add(
            egui::Slider::new(&mut app.trace_align.col_width, 8.0..=28.0)
                .suffix(" px/bp")
                .fixed_decimals(1),
        );
        ui.label(tr(zh, "Peak Y:", "峰高:"));
        ui.add(
            egui::Slider::new(&mut app.trace_align.amp_scale, 0.4..=3.5)
                .suffix("×")
                .fixed_decimals(2),
        );

        ui.separator();
        ui.checkbox(
            &mut app.trace_align.show_quality_bars,
            tr(zh, "Quality", "质量分"),
        );
        ui.checkbox(
            &mut app.trace_align.show_het_peaks,
            tr(zh, "Het Peaks", "杂合双峰"),
        );

        ui.separator();
        let has_diffs = !diff_rows.is_empty();
        if ui
            .add_enabled(
                has_diffs,
                egui::Button::new(tr(zh, "⏮ Prev Diff", "⏮ 上一个差异")),
            )
            .clicked()
        {
            let next_idx = match app.trace_align.selected_diff_idx {
                Some(i) if i > 0 => i - 1,
                _ => diff_rows.len() - 1,
            };
            app.trace_align.selected_diff_idx = Some(next_idx);
            app.trace_align.jump_to_ref_pos(diff_rows[next_idx].ref_pos_1);
        }
        if ui
            .add_enabled(
                has_diffs,
                egui::Button::new(tr(zh, "⏭ Next Diff", "⏭ 下一个差异")),
            )
            .clicked()
        {
            let next_idx = match app.trace_align.selected_diff_idx {
                Some(i) if i + 1 < diff_rows.len() => i + 1,
                _ => 0,
            };
            app.trace_align.selected_diff_idx = Some(next_idx);
            app.trace_align.jump_to_ref_pos(diff_rows[next_idx].ref_pos_1);
        }
    });

    if need_realign && !app.trace_align.ref_seq.is_empty() && !app.trace_align.raw_traces.is_empty() {
        app.trace_align.realign_all();
    }

    if !app.trace_align.status_msg.is_empty() {
        ui.label(
            egui::RichText::new(&app.trace_align.status_msg)
                .size(11.5)
                .color(if dark {
                    egui::Color32::from_rgb(155, 200, 245)
                } else {
                    egui::Color32::from_rgb(35, 90, 155)
                }),
        );
    }
    ui.separator();

    // --- Empty Onboarding State ---
    if app.trace_align.ref_seq.is_empty() || app.trace_align.raw_traces.is_empty() {
        ui.vertical_centered(|ui| {
            ui.add_space(48.0);
            ui.heading(tr(
                zh,
                "Sanger Trace vs Reference Alignment",
                "Sanger 测序峰图与参照序列对照",
            ));
            ui.add_space(8.0);
            ui.label(tr(
                zh,
                "1) Pick or load a Reference DNA sequence   2) Add one or more .ab1 / .abi trace files\nAuto-orients FWD/RC reads, anchors every peak directly beneath its aligned base, detects heterozygous double peaks, and annotates amino acid changes.",
                "1) 选择或加载参照 DNA 序列   2) 添加一个或多个 .ab1 / .abi 测序峰图\n自动识别正反向（含峰图与通道翻转），逐峰精确锚定对齐，支持杂合双峰检测与氨基酸突变注释。",
            ));
            ui.add_space(16.0);
            ui.horizontal(|ui| {
                ui.add_space((ui.available_width() * 0.5 - 220.0).max(0.0));
                if app.trace_align.ref_seq.is_empty() {
                    if let Some(doc) = app.active_doc().cloned() {
                        if doc.seq_type == SeqType::Dna && !doc.original_seq.is_empty() {
                            if ui
                                .button(tr(
                                    zh,
                                    "Use Active Sequence Manager Doc as Reference",
                                    "使用当前序列管理文档作为参照",
                                ))
                                .clicked()
                            {
                                app.trace_align
                                    .set_reference(doc.name.clone(), doc.original_seq.clone());
                            }
                        }
                    }
                }
                if ui
                    .button(tr(zh, "➕ Load .ab1 Trace(s)…", "➕ 加载 .ab1 峰图…"))
                    .clicked()
                {
                    load_ab1_files_dialog(&mut app.trace_align);
                }
            });
            ui.add_space(10.0);
            ui.label(
                egui::RichText::new(format!(
                    "{}: {} | {}: {}",
                    tr(zh, "Reference", "当前参照"),
                    if app.trace_align.ref_name.is_empty() {
                        "—"
                    } else {
                        &app.trace_align.ref_name
                    },
                    tr(zh, "Loaded Traces", "已加载峰图"),
                    app.trace_align.raw_traces.len()
                ))
                .color(egui::Color32::GRAY),
            );
        });
        return;
    }

    // --- Split View: Top Synchronized Trace Canvas + Bottom Clickable Diff Table ---
    let diff_panel_h = 190.0_f32;
    let canvas_avail_h = (ui.available_height() - diff_panel_h - 14.0).max(200.0);

    let ref_header_h = if (1..=3).contains(&app.trace_align.translation_frame) {
        REF_HEADER_BASE_H + REF_AA_RIBBON_H
    } else {
        REF_HEADER_BASE_H
    };
    let band_h = BASE_STRIP_H
        + if app.trace_align.show_quality_bars {
            QUAL_STRIP_H
        } else {
            0.0
        }
        + app.trace_align.trace_height
        + 8.0;

    let visible_indices: Vec<usize> = app
        .trace_align
        .aligned
        .iter()
        .enumerate()
        .filter(|(_, a)| a.visible)
        .map(|(i, _)| i)
        .collect();

    let mut remove_id: Option<u64> = None;

    egui::ScrollArea::vertical()
        .id_salt("trace_align_vert_scroll")
        .max_height(canvas_avail_h)
        .auto_shrink([false, false])
        .show(ui, |ui| {
            let total_rows_h = ref_header_h + (visible_indices.len().max(1) as f32) * band_h + 12.0;
            let _ = total_rows_h;
            ui.horizontal_top(|ui| {
                // --- Fixed Left Gutter ---
                ui.vertical(|ui| {
                    ui.set_width(GUTTER_W);
                    ui.set_min_width(GUTTER_W);
                    let gutter_bg = if dark {
                        egui::Color32::from_rgb(33, 38, 46)
                    } else {
                        egui::Color32::from_rgb(242, 245, 249)
                    };

                    // Reference header card
                    let (r_rect, _) = ui.allocate_exact_size(
                        egui::vec2(GUTTER_W, ref_header_h),
                        egui::Sense::hover(),
                    );
                    ui.painter().rect_filled(r_rect, 2.0, gutter_bg);
                    ui.painter().text(
                        egui::pos2(r_rect.left() + 8.0, r_rect.top() + 8.0),
                        egui::Align2::LEFT_TOP,
                        tr(zh, "REFERENCE", "参照序列"),
                        egui::FontId::proportional(10.5),
                        egui::Color32::GRAY,
                    );
                    let ref_short: String = app.trace_align.ref_name.chars().take(18).collect();
                    ui.painter().text(
                        egui::pos2(r_rect.left() + 8.0, r_rect.top() + 23.0),
                        egui::Align2::LEFT_TOP,
                        format!("{} ({} bp)", ref_short, app.trace_align.ref_seq.len()),
                        egui::FontId::proportional(11.5),
                        if dark {
                            egui::Color32::from_rgb(230, 236, 244)
                        } else {
                            egui::Color32::from_rgb(30, 40, 52)
                        },
                    );
                    if (1..=3).contains(&app.trace_align.translation_frame) {
                        ui.painter().text(
                            egui::pos2(r_rect.left() + 8.0, r_rect.top() + REF_HEADER_BASE_H + 3.0),
                            egui::Align2::LEFT_TOP,
                            format!("AA Frame +{}", app.trace_align.translation_frame),
                            egui::FontId::proportional(10.0),
                            if dark {
                                egui::Color32::from_rgb(165, 200, 240)
                            } else {
                                egui::Color32::from_rgb(45, 95, 160)
                            },
                        );
                    }

                    // Per-trace gutter cards (show all traces so hidden ones can be re-enabled)
                    for idx in 0..app.trace_align.aligned.len() {
                        let card_h = if app.trace_align.aligned[idx].visible {
                            band_h
                        } else {
                            34.0
                        };
                        let (c_rect, _) = ui.allocate_exact_size(
                            egui::vec2(GUTTER_W, card_h),
                            egui::Sense::hover(),
                        );
                        ui.painter().rect_filled(
                            c_rect,
                            2.0,
                            if dark {
                                egui::Color32::from_rgb(28, 33, 40)
                            } else {
                                egui::Color32::from_rgb(246, 248, 251)
                            },
                        );
                        ui.painter().line_segment(
                            [c_rect.left_top(), c_rect.right_top()],
                            egui::Stroke::new(
                                1.0_f32,
                                if dark {
                                    egui::Color32::from_rgb(56, 64, 76)
                                } else {
                                    egui::Color32::from_rgb(212, 220, 229)
                                },
                            ),
                        );

                        let mut child_ui = ui.new_child(
                            egui::UiBuilder::new()
                                .max_rect(c_rect.shrink(5.0))
                                .layout(egui::Layout::top_down(egui::Align::LEFT)),
                        );
                        let t = &mut app.trace_align.aligned[idx];
                        let t_id = t.id;
                        child_ui.horizontal(|ui| {
                            ui.checkbox(&mut t.visible, "");
                            let short: String = t.name.chars().take(12).collect();
                            ui.label(egui::RichText::new(short).strong().size(11.5))
                                .on_hover_text(&t.name);
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if ui
                                    .small_button("×")
                                    .on_hover_text(tr(zh, "Remove trace", "移除此峰图"))
                                    .clicked()
                                {
                                    remove_id = Some(t_id);
                                }
                            });
                        });
                        if t.visible {
                            let orient_lbl = if t.is_reverse { "RC (−)" } else { "FWD (+)" };
                            let orient_col = if t.is_reverse {
                                egui::Color32::from_rgb(215, 130, 35)
                            } else {
                                egui::Color32::from_rgb(40, 155, 85)
                            };
                            child_ui.label(
                                egui::RichText::new(format!(
                                    "{}  •  {}-{}",
                                    orient_lbl, t.ref_start_1, t.ref_end_1
                                ))
                                .size(10.5)
                                .color(orient_col),
                            );
                            child_ui.label(
                                egui::RichText::new(format!(
                                    "Id: {:.1}%  |  Q: {:.0}",
                                    t.identity_pct, t.avg_quality
                                ))
                                .size(10.5)
                                .color(egui::Color32::GRAY),
                            );
                            let diff_col = if t.diffs.is_empty() {
                                egui::Color32::from_rgb(40, 155, 85)
                            } else {
                                egui::Color32::from_rgb(215, 70, 55)
                            };
                            child_ui.label(
                                egui::RichText::new(format!(
                                    "{}: {}",
                                    tr(zh, "Diffs", "差异数"),
                                    t.diffs.len()
                                ))
                                .size(10.5)
                                .color(diff_col),
                            );
                        }
                    }
                });

                // --- Right Horizontally Scrollable Chromatogram Canvas ---
                let avail_w = ui.available_width().max(240.0);
                app.trace_align.last_viewport_w = avail_w;

                let col_w = app.trace_align.col_width;
                let ref_len = app.trace_align.ref_seq.len();
                let canvas_w = ((ref_len as f32) * col_w + 40.0).max(avail_w);
                let total_h = ref_header_h + (visible_indices.len() as f32) * band_h + 12.0;

                let mut hscroll = egui::ScrollArea::horizontal()
                    .id_salt("trace_align_horiz_scroll")
                    .auto_shrink([false, false]);
                if let Some(sx) = app.trace_align.pending_scroll_x.take() {
                    hscroll = hscroll.horizontal_scroll_offset(sx);
                }

                hscroll.show(ui, |ui| {
                    let (rect, resp) = ui.allocate_exact_size(
                        egui::vec2(canvas_w, total_h),
                        egui::Sense::hover(),
                    );
                    let clip = ui.clip_rect().intersect(rect);
                    let painter = ui.painter_at(clip);

                    let bg = if dark {
                        egui::Color32::from_rgb(20, 24, 30)
                    } else {
                        egui::Color32::WHITE
                    };
                    let sep_col = if dark {
                        egui::Color32::from_rgb(56, 64, 76)
                    } else {
                        egui::Color32::from_rgb(212, 220, 229)
                    };
                    let grid_col = if dark {
                        egui::Color32::from_rgba_unmultiplied(120, 130, 145, 32)
                    } else {
                        egui::Color32::from_rgba_unmultiplied(180, 190, 205, 65)
                    };
                    let text_col = if dark {
                        egui::Color32::from_rgb(225, 232, 240)
                    } else {
                        egui::Color32::from_rgb(30, 40, 52)
                    };

                    painter.rect_filled(clip, 0.0, bg);

                    // Compute visible column range [vis_s0..=vis_e0] (0-based)
                    let x0 = rect.left();
                    let vis_s0 = (((clip.left() - x0) / col_w).floor() as isize - 2)
                        .max(0) as usize;
                    let vis_e0 = (((clip.right() - x0) / col_w).ceil() as isize + 2)
                        .max(0)
                        .min(ref_len.saturating_sub(1) as isize) as usize;

                    // Column focus highlight
                    if let Some(fpos) = app.trace_align.focus_ref_pos_1 {
                        if fpos >= 1 && fpos <= ref_len {
                            let fx = x0 + ((fpos - 1) as f32) * col_w;
                            painter.rect_filled(
                                egui::Rect::from_min_max(
                                    egui::pos2(fx, rect.top()),
                                    egui::pos2(fx + col_w, rect.bottom()),
                                ),
                                0.0,
                                if dark {
                                    egui::Color32::from_rgba_unmultiplied(60, 175, 235, 36)
                                } else {
                                    egui::Color32::from_rgba_unmultiplied(45, 145, 230, 32)
                                },
                            );
                        }
                    }

                    // Reference ruler + bases
                    let ref_bytes = app.trace_align.ref_seq.as_bytes();
                    let font_size = (col_w * 0.78).clamp(8.5, 13.0);
                    let base_font = egui::FontId::monospace(font_size);

                    for c0 in vis_s0..=vis_e0 {
                        let cx = x0 + (c0 as f32) * col_w;
                        let pos1 = c0 + 1;
                        if pos1 == 1 || pos1 % 10 == 0 {
                            painter.line_segment(
                                [
                                    egui::pos2(cx + col_w * 0.5, rect.top() + 14.0),
                                    egui::pos2(cx + col_w * 0.5, rect.bottom()),
                                ],
                                egui::Stroke::new(0.6_f32, grid_col),
                            );
                            painter.text(
                                egui::pos2(cx + col_w * 0.5, rect.top() + 3.0),
                                egui::Align2::CENTER_TOP,
                                pos1.to_string(),
                                egui::FontId::monospace(9.5),
                                egui::Color32::GRAY,
                            );
                        }
                        if let Some(&rb) = ref_bytes.get(c0) {
                            let ch = rb as char;
                            painter.text(
                                egui::pos2(cx + col_w * 0.5, rect.top() + 31.0),
                                egui::Align2::CENTER_CENTER,
                                ch.to_string(),
                                base_font.clone(),
                                base_color(ch, dark),
                            );
                        }
                    }

                    // Optional Reference Amino Acid Ribbon
                    if (1..=3).contains(&app.trace_align.translation_frame) {
                        let f0 = app.trace_align.translation_frame - 1;
                        let ry = rect.top() + REF_HEADER_BASE_H;
                        let first_codon = vis_s0.saturating_sub(f0) / 3;
                        let last_codon = vis_e0.saturating_sub(f0) / 3 + 1;
                        for ci in first_codon..=last_codon {
                            let start0 = f0 + ci * 3;
                            if start0 + 3 > ref_len {
                                break;
                            }
                            let Ok(codon_str) =
                                std::str::from_utf8(&ref_bytes[start0..start0 + 3])
                            else {
                                continue;
                            };
                            let aa = app.trace_align.std_codon_table.lookup_codon(codon_str);
                            let label = if col_w >= 12.0 {
                                if aa == '*' {
                                    "Ter".to_string()
                                } else if let Some(info) = aa_info(aa) {
                                    info.three.to_string()
                                } else {
                                    aa.to_string()
                                }
                            } else {
                                aa.to_string()
                            };
                            let ax0 = x0 + (start0 as f32) * col_w + 1.0;
                            let ax1 = x0 + ((start0 + 3) as f32) * col_w - 1.0;
                            let pill_col = if aa == '*' {
                                if dark {
                                    egui::Color32::from_rgb(130, 42, 42)
                                } else {
                                    egui::Color32::from_rgb(248, 210, 210)
                                }
                            } else if ci % 2 == 0 {
                                if dark {
                                    egui::Color32::from_rgb(44, 62, 86)
                                } else {
                                    egui::Color32::from_rgb(218, 232, 248)
                                }
                            } else if dark {
                                egui::Color32::from_rgb(38, 50, 68)
                            } else {
                                egui::Color32::from_rgb(235, 242, 250)
                            };
                            let aa_rect = egui::Rect::from_min_max(
                                egui::pos2(ax0, ry + 2.0),
                                egui::pos2(ax1, ry + REF_AA_RIBBON_H - 2.0),
                            );
                            painter.rect_filled(aa_rect, 3.0, pill_col);
                            painter.text(
                                aa_rect.center(),
                                egui::Align2::CENTER_CENTER,
                                label,
                                egui::FontId::monospace(9.5),
                                text_col,
                            );
                        }
                    }

                    let mut y = rect.top() + ref_header_h;
                    let mut hover_tip: Option<String> = None;
                    let pointer_pos = ui.input(|i| i.pointer.hover_pos());

                    // --- Draw each visible AlignedTrace band ---
                    for &t_idx in &visible_indices {
                        let t = &app.trace_align.aligned[t_idx];
                        painter.line_segment(
                            [egui::pos2(clip.left(), y), egui::pos2(clip.right(), y)],
                            egui::Stroke::new(1.0_f32, sep_col),
                        );

                        let strip_top = y + 2.0;
                        let qual_top = strip_top + BASE_STRIP_H;
                        let trace_top = qual_top
                            + if app.trace_align.show_quality_bars {
                                QUAL_STRIP_H
                            } else {
                                0.0
                            };
                        let trace_bot = trace_top + app.trace_align.trace_height;
                        let trace_h = (trace_bot - trace_top - 4.0).max(30.0);

                        let trace_ref_s0 = t.ref_start_1.saturating_sub(1);
                        let trace_ref_e0 = t.ref_end_1.saturating_sub(1);

                        // Peak-anchored 4-color chromatogram waveform
                        let global_max = t
                            .oriented_trace
                            .channels
                            .iter()
                            .flat_map(|c| c.iter().copied())
                            .max()
                            .unwrap_or(1)
                            .max(1) as f32;

                        // Collect anchored (read_idx, peak_sample, x_center) in visible window (+1 neighbor on each side)
                        let anc_s0 = trace_ref_s0.max(vis_s0.saturating_sub(2));
                        let anc_e0 = trace_ref_e0.min(vis_e0 + 2);
                        let mut anchors: Vec<(usize, usize, f32)> = Vec::new();
                        if anc_s0 <= anc_e0 {
                            for c0 in anc_s0..=anc_e0 {
                                let ref_pos_1 = c0 + 1;
                                let off = ref_pos_1.saturating_sub(t.ref_start_1);
                                if let Some(Some(ri)) = t.ref_to_read.get(off) {
                                    if let Some(&ploc) = t.oriented_trace.peak_locs.get(*ri) {
                                        let cx = x0 + (c0 as f32) * col_w + col_w * 0.5;
                                        anchors.push((*ri, ploc as usize, cx));
                                    }
                                }
                            }
                        }

                        if anchors.len() >= 2 {
                            let base_y = trace_bot - 3.0;
                            let scale_y = (trace_h / global_max) * app.trace_align.amp_scale;
                            for ch in 0..4 {
                                let samples = &t.oriented_trace.channels[ch];
                                if samples.is_empty() {
                                    continue;
                                }
                                let col = channel_color(t.oriented_trace.base_order[ch], dark);
                                let stroke = egui::Stroke::new(1.25_f32, col);
                                let mut pts: Vec<egui::Pos2> = Vec::with_capacity(anchors.len() * 10);

                                for win in anchors.windows(2) {
                                    let (_, s_a, x_a) = win[0];
                                    let (_, s_b, x_b) = win[1];
                                    if s_b <= s_a {
                                        let v = samples.get(s_a).copied().unwrap_or(0) as f32;
                                        let py = (base_y - v * scale_y).max(trace_top);
                                        pts.push(egui::pos2(x_a, py));
                                        continue;
                                    }
                                    let sa_c = s_a.min(samples.len() - 1);
                                    let sb_c = s_b.min(samples.len() - 1);
                                    let span_s = (sb_c - sa_c).max(1) as f32;
                                    // Sub-sample only if super dense
                                    let step = if (sb_c - sa_c) > 64 { 2 } else { 1 };
                                    let mut s = sa_c;
                                    while s <= sb_c {
                                        let frac = (s - sa_c) as f32 / span_s;
                                        let px = x_a + frac * (x_b - x_a);
                                        let v = samples[s] as f32;
                                        let py = (base_y - v * scale_y).max(trace_top);
                                        pts.push(egui::pos2(px, py));
                                        if s == sb_c {
                                            break;
                                        }
                                        s = (s + step).min(sb_c);
                                    }
                                }
                                if pts.len() >= 2 {
                                    painter.add(egui::Shape::line(pts, stroke));
                                }
                            }
                        }

                        // Aligned base calls, diffs, quality bars, and insertion markers
                        let read_bytes = t.oriented_trace.bases.as_bytes();
                        for c0 in vis_s0.max(trace_ref_s0)..=vis_e0.min(trace_ref_e0) {
                            let ref_pos_1 = c0 + 1;
                            let off = ref_pos_1.saturating_sub(t.ref_start_1);
                            let Some(entry) = t.ref_to_read.get(off) else {
                                continue;
                            };
                            let cx = x0 + (c0 as f32) * col_w;
                            let cell_rect = egui::Rect::from_min_max(
                                egui::pos2(cx, strip_top),
                                egui::pos2(cx + col_w, strip_top + BASE_STRIP_H - 2.0),
                            );
                            let r_ch = ref_bytes.get(c0).copied().unwrap_or(b'N') as char;

                            match *entry {
                                Some(ri) => {
                                    let q_ch = read_bytes
                                        .get(ri)
                                        .copied()
                                        .unwrap_or(b'N')
                                        .to_ascii_uppercase()
                                        as char;
                                    let qual = t.oriented_trace.qualities.get(ri).copied();
                                    let is_mismatch = q_ch != r_ch.to_ascii_uppercase();
                                    let het = if app.trace_align.show_het_peaks {
                                        t.het_peaks.get(&ri)
                                    } else {
                                        None
                                    };

                                    if is_mismatch {
                                        painter.rect_filled(
                                            cell_rect,
                                            2.0,
                                            egui::Color32::from_rgb(208, 46, 42),
                                        );
                                        painter.text(
                                            cell_rect.center(),
                                            egui::Align2::CENTER_CENTER,
                                            q_ch.to_string(),
                                            base_font.clone(),
                                            egui::Color32::WHITE,
                                        );
                                    } else if let Some(h) = het {
                                        painter.rect_filled(
                                            cell_rect,
                                            2.0,
                                            egui::Color32::from_rgb(225, 152, 24),
                                        );
                                        let lbl = if col_w >= 18.0 {
                                            format!("{}/{}", h.primary_base, h.secondary_base)
                                        } else {
                                            q_ch.to_string()
                                        };
                                        painter.text(
                                            cell_rect.center(),
                                            egui::Align2::CENTER_CENTER,
                                            lbl,
                                            egui::FontId::monospace(
                                                (font_size * 0.85).max(8.0),
                                            ),
                                            egui::Color32::from_rgb(30, 20, 4),
                                        );
                                    } else {
                                        painter.text(
                                            cell_rect.center(),
                                            egui::Align2::CENTER_CENTER,
                                            q_ch.to_string(),
                                            base_font.clone(),
                                            base_color(q_ch, dark),
                                        );
                                    }

                                    // Quality bar
                                    if app.trace_align.show_quality_bars {
                                        if let Some(q) = qual {
                                            let frac = (q as f32 / 60.0).clamp(0.05, 1.0);
                                            let qh = frac * (QUAL_STRIP_H - 3.0);
                                            let qcol = if q >= 30 {
                                                egui::Color32::from_rgb(65, 170, 95)
                                            } else if q >= 20 {
                                                egui::Color32::from_rgb(225, 175, 45)
                                            } else {
                                                egui::Color32::from_rgb(218, 70, 62)
                                            };
                                            painter.rect_filled(
                                                egui::Rect::from_min_max(
                                                    egui::pos2(cx + 2.0, qual_top + QUAL_STRIP_H - 2.0 - qh),
                                                    egui::pos2(cx + col_w - 2.0, qual_top + QUAL_STRIP_H - 2.0),
                                                ),
                                                1.0,
                                                qcol,
                                            );
                                        }
                                    }

                                    // Hover tooltip
                                    if let Some(p) = pointer_pos {
                                        let col_full = egui::Rect::from_min_max(
                                            egui::pos2(cx, strip_top),
                                            egui::pos2(cx + col_w, trace_bot),
                                        );
                                        if col_full.contains(p) {
                                            let mut tip = format!(
                                                "{} ({})\nRef {}: {}   |   Read {}: {}\nPhred Q: {}",
                                                t.name,
                                                if t.is_reverse { "RC -" } else { "FWD +" },
                                                ref_pos_1,
                                                r_ch,
                                                ri + 1,
                                                q_ch,
                                                qual.map(|v| v.to_string())
                                                    .unwrap_or_else(|| "-".to_string())
                                            );
                                            if let Some(h) = het {
                                                tip.push_str(&format!(
                                                    "\nHet Double Peak: {}/{} ({:.0}%)",
                                                    h.primary_base,
                                                    h.secondary_base,
                                                    h.ratio * 100.0
                                                ));
                                            }
                                            if let Some(d) = t.diffs.iter().find(|d| {
                                                d.ref_pos_1 == ref_pos_1
                                                    && d.aa_change.is_some()
                                            }) {
                                                if let Some(aa) = &d.aa_change {
                                                    tip.push_str(&format!("\nAA: {}", aa));
                                                }
                                            }
                                            hover_tip = Some(tip);
                                        }
                                    }
                                }
                                None => {
                                    // Deletion relative to reference
                                    painter.rect_filled(
                                        cell_rect,
                                        2.0,
                                        egui::Color32::from_rgb(185, 38, 38),
                                    );
                                    painter.text(
                                        cell_rect.center(),
                                        egui::Align2::CENTER_CENTER,
                                        "-",
                                        base_font.clone(),
                                        egui::Color32::WHITE,
                                    );
                                    if let Some(p) = pointer_pos {
                                        if cell_rect.contains(p) {
                                            hover_tip = Some(format!(
                                                "{}\nDELETION at Ref {} (missing {})",
                                                t.name, ref_pos_1, r_ch
                                            ));
                                        }
                                    }
                                }
                            }

                            // Insertion marker immediately after this reference position
                            if let Some(ins_indices) = t.insertions_after.get(&ref_pos_1) {
                                if !ins_indices.is_empty() {
                                    let ix = cx + col_w;
                                    let pill = egui::Rect::from_center_size(
                                        egui::pos2(ix, strip_top + BASE_STRIP_H * 0.5),
                                        egui::vec2(16.0, 14.0),
                                    );
                                    painter.rect_filled(
                                        pill,
                                        3.0,
                                        egui::Color32::from_rgb(138, 62, 205),
                                    );
                                    painter.text(
                                        pill.center(),
                                        egui::Align2::CENTER_CENTER,
                                        format!("+{}", ins_indices.len()),
                                        egui::FontId::monospace(8.5),
                                        egui::Color32::WHITE,
                                    );
                                    if let Some(p) = pointer_pos {
                                        if pill.contains(p) {
                                            let ins_seq: String = ins_indices
                                                .iter()
                                                .filter_map(|&qi| {
                                                    read_bytes.get(qi).map(|&b| b as char)
                                                })
                                                .collect();
                                            hover_tip = Some(format!(
                                                "{}\nINSERTION after Ref {}: +{}",
                                                t.name, ref_pos_1, ins_seq
                                            ));
                                        }
                                    }
                                }
                            }
                        }

                        y += band_h;
                    }

                    if let Some(tip) = hover_tip {
                        resp.on_hover_text(tip);
                    }
                });
            });
        });

    if let Some(id) = remove_id {
        app.trace_align.remove_trace(id);
    }

    // --- Bottom Clickable Diff Summary Table ---
    ui.separator();
    ui.horizontal(|ui| {
        ui.label(
            egui::RichText::new(format!(
                "{} ({})",
                tr(zh, "Differences & Mutations", "差异与突变位点清单"),
                diff_rows.len()
            ))
            .strong(),
        );
        ui.label(
            egui::RichText::new(tr(
                zh,
                "Click any row to jump to exact chromatogram peak",
                "点击任意行可定位至对应测序峰尖",
            ))
            .size(11.0)
            .color(egui::Color32::GRAY),
        );
    });

    if diff_rows.is_empty() {
        ui.add_space(6.0);
        ui.label(
            egui::RichText::new(tr(
                zh,
                "No mismatches, indels, or heterozygous double peaks detected across visible traces.",
                "当前可见峰图未检测到错配、插入/缺失或杂合双峰。",
            ))
            .color(egui::Color32::from_rgb(40, 155, 85)),
        );
        return;
    }

    egui::ScrollArea::vertical()
        .id_salt("trace_align_diff_table_scroll")
        .max_height((ui.available_height() - 4.0).max(80.0))
        .auto_shrink([false, false])
        .show(ui, |ui| {
            egui::Grid::new("trace_align_diff_grid")
                .striped(true)
                .spacing([12.0, 4.0])
                .show(ui, |ui| {
                    for h in [
                        tr(zh, "Trace", "峰图"),
                        tr(zh, "Orient", "方向"),
                        tr(zh, "Type", "类型"),
                        tr(zh, "Ref Pos", "参照位点"),
                        tr(zh, "Read Pos", "读长位点"),
                        tr(zh, "Ref → Read", "碱基变化"),
                        tr(zh, "Q", "质量分"),
                        tr(zh, "Het", "杂合峰"),
                        tr(zh, "AA Change", "氨基酸变化"),
                    ] {
                        ui.label(egui::RichText::new(h).strong().size(11.5));
                    }
                    ui.end_row();

                    for (idx, row) in diff_rows.iter().enumerate() {
                        let is_sel = app.trace_align.selected_diff_idx == Some(idx);
                        let kind_col = match row.kind {
                            TraceDiffKind::Mismatch => egui::Color32::from_rgb(215, 58, 52),
                            TraceDiffKind::Deletion => egui::Color32::from_rgb(190, 45, 45),
                            TraceDiffKind::Insertion => egui::Color32::from_rgb(142, 65, 208),
                            TraceDiffKind::HetDoublePeak => egui::Color32::from_rgb(215, 142, 24),
                        };

                        let t_resp = ui.selectable_label(is_sel, &row.trace_name);
                        let mut clicked = t_resp.clicked();
                        ui.label(if row.is_reverse { "RC (−)" } else { "FWD (+)" });
                        ui.label(
                            egui::RichText::new(row.kind.label(zh))
                                .color(kind_col)
                                .strong(),
                        );
                        if ui
                            .selectable_label(is_sel, row.ref_pos_1.to_string())
                            .clicked()
                        {
                            clicked = true;
                        }
                        ui.label(
                            row.read_pos_1
                                .map(|p| p.to_string())
                                .unwrap_or_else(|| "-".to_string()),
                        );
                        ui.label(
                            egui::RichText::new(format!("{} → {}", row.ref_base, row.read_base))
                                .monospace(),
                        );
                        ui.label(
                            row.quality
                                .map(|q| q.to_string())
                                .unwrap_or_else(|| "-".to_string()),
                        );
                        ui.label(
                            row.het_secondary
                                .map(|(b, r)| format!("{} ({:.0}%)", b, r * 100.0))
                                .unwrap_or_else(|| "-".to_string()),
                        );
                        ui.label(row.aa_change.as_deref().unwrap_or("-"));
                        ui.end_row();

                        if clicked {
                            app.trace_align.selected_diff_idx = Some(idx);
                            app.trace_align.jump_to_ref_pos(row.ref_pos_1);
                        }
                    }
                });
        });
}
