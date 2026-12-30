use crate::bio::oligo_tools::{calc_oligo_tm, fold_dna_mfe_zuker, two_primer_complementarity};
use crate::bio::restriction::analyze_restriction_sites;
use crate::bio::structure::{analyze_primer, analyze_primer_pair, find_next_binding_site};
use crate::model::database::DatabasePrimer;
use crate::model::iupac::{complement_seq, reverse_complement, sanitize_dna};
use crate::model::md_note::{
    apply_highlight_annotation, demo_freeform_markdown, extract_annotations,
    extract_primary_dna_from_block, extract_selected_dna_for_manager, insert_rc_below_query,
    insert_rc_below_range, is_card_whiteboard_markdown, looks_like_dna_fragment,
    parse_markdown_blocks, remove_annotation_by_index, strip_highlight_in_range, HighlightColor,
    InlineSpan, MdBlock,
};
use crate::model::primer::PrimerStrand;
use crate::model::sequence::SequenceDocument;
use crate::model::whiteboard::{
    compute_live_metrics, replace_char_range, search_dna_subsequence, search_markdown_dna_blocks,
    search_whiteboard_cards, slice_char_range, transform_dna_fragment, CardColor, CardKind,
    LiveOligoMetrics, SeqSearchHit, SeqTransformOp, WhiteboardCard, WhiteboardDoc,
};
use crate::ui::app::{EditPrimerState, PrimerManApp, WorkspaceTab};
use crate::ui::oligo_ui::OligoSubTab;
use crate::ui::{base_color, tr};
use eframe::egui;
use std::path::PathBuf;

/// Workspace mode inside the Whiteboard (`.md`) tab:
/// - `Document`: normal freeform Markdown writing & rich preview (no forced cards), with highlight
///   annotations and below-sequence reverse complement display.
/// - `Canvas`: draggable card whiteboard canvas (`egui::Painter`) with edges and card inspector.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WhiteboardViewMode {
    Document,
    Canvas,
}

/// Pane layout inside Freeform Markdown Document mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DocPaneLayout {
    Split,
    EditOnly,
    PreviewOnly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ActiveTextField {
    Sequence,
    Body,
}

#[derive(Debug, Clone)]
enum DragMode {
    None,
    PanCanvas,
    MoveCard { card_id: String },
    ResizeCard { card_id: String },
    ConnectFrom { from_id: String },
}

#[derive(Debug, Clone)]
pub struct PrimerMapUiState {
    pub zoom: f32,
    pub pan_frac: f32,
    pub selected_primer: Option<usize>,
    pub selected_feature: Option<usize>,
    pub selected_amplicon: Option<usize>,
}

impl Default for PrimerMapUiState {
    fn default() -> Self {
        Self {
            zoom: 1.0,
            pan_frac: 0.0,
            selected_primer: None,
            selected_feature: None,
            selected_amplicon: None,
        }
    }
}

pub struct WhiteboardState {
    // Mode & Freeform Markdown Document state
    pub view_mode: WhiteboardViewMode,
    pub doc_layout: DocPaneLayout,
    pub freeform_md: String,
    pub freeform_path: Option<PathBuf>,
    pub freeform_dirty: bool,
    pub freeform_sel_range: Option<(usize, usize)>,
    pub active_highlight_color: HighlightColor,
    pub pending_note_text: String,
    pub show_rc_below_in_preview: bool,
    pub show_comp_strand_in_preview: bool,
    pub show_annotations_drawer: bool,
    pub active_annotation_index: Option<usize>,

    // Card Canvas Whiteboard state
    pub doc: WhiteboardDoc,
    pub selected_card_id: Option<String>,
    pub connect_mode: bool,
    pub connect_source_id: Option<String>,
    pub new_edge_label: String,
    pub snap_to_grid: bool,
    pub show_grid: bool,
    pub show_inspector: bool,
    pub show_raw_md_window: bool,
    pub raw_md_buffer: String,
    // Sequence search across cards and Markdown DNA blocks
    pub seq_search_query: String,
    pub seq_search_max_mm: usize,
    pub seq_search_rc: bool,
    pub seq_search_dim_nonmatches: bool,
    // Remember last non-empty text selection inside the inspector so button clicks keep the selection
    pub primer_map_ui: std::collections::HashMap<usize, PrimerMapUiState>,
    last_sel_card_id: Option<String>,
    last_sel_field: ActiveTextField,
    last_sel_range: Option<(usize, usize)>,
    drag_mode: DragMode,
}

impl Default for WhiteboardState {
    fn default() -> Self {
        let doc = WhiteboardDoc::demo_board();
        let first_id = doc.cards.first().map(|c| c.id.clone());
        Self {
            view_mode: WhiteboardViewMode::Document,
            doc_layout: DocPaneLayout::Split,
            freeform_md: demo_freeform_markdown(),
            freeform_path: None,
            freeform_dirty: false,
            freeform_sel_range: None,
            active_highlight_color: HighlightColor::Yellow,
            pending_note_text: String::new(),
            show_rc_below_in_preview: true,
            show_comp_strand_in_preview: true,
            show_annotations_drawer: true,
            active_annotation_index: None,
            doc,
            selected_card_id: first_id,
            connect_mode: false,
            connect_source_id: None,
            new_edge_label: String::new(),
            snap_to_grid: true,
            show_grid: true,
            show_inspector: true,
            show_raw_md_window: false,
            raw_md_buffer: String::new(),
            seq_search_query: String::new(),
            seq_search_max_mm: 0,
            seq_search_rc: true,
            seq_search_dim_nonmatches: false,
            primer_map_ui: std::collections::HashMap::new(),
            last_sel_card_id: None,
            last_sel_field: ActiveTextField::Sequence,
            last_sel_range: None,
            drag_mode: DragMode::None,
        }
    }
}

impl WhiteboardState {
    pub fn open_interactive_md_doc(&mut self, md_text: String, append: bool) {
        if append && !self.freeform_md.trim().is_empty() {
            self.freeform_md.push_str("\n\n---\n\n");
            self.freeform_md.push_str(&md_text);
        } else {
            self.freeform_md = md_text;
            self.primer_map_ui.clear();
        }
        self.view_mode = WhiteboardViewMode::Document;
        self.doc_layout = DocPaneLayout::Split;
        self.freeform_dirty = true;
    }

    pub fn clear_document(&mut self) {
        self.freeform_md.clear();
        self.freeform_path = None;
        self.freeform_dirty = true;
        self.freeform_sel_range = None;
        self.pending_note_text.clear();
        self.active_annotation_index = None;
        self.primer_map_ui.clear();
    }

    pub fn clear_canvas(&mut self) {
        self.doc.cards.clear();
        self.doc.edges.clear();
        self.doc.pan = [0.0, 0.0];
        self.doc.zoom = 1.0;
        self.doc.dirty = true;
        self.selected_card_id = None;
        self.connect_mode = false;
        self.connect_source_id = None;
        self.last_sel_card_id = None;
        self.last_sel_range = None;
        self.drag_mode = DragMode::None;
        self.seq_search_query.clear();
        if self.show_raw_md_window {
            self.raw_md_buffer = self.doc.to_markdown();
        }
    }

    pub fn open_md_dialog(&mut self) -> Option<Result<String, String>> {
        let path = rfd::FileDialog::new()
            .add_filter("Markdown (*.md)", &["md", "markdown"])
            .add_filter("All Files", &["*"])
            .pick_file()?;
        let raw = match std::fs::read_to_string(&path) {
            Ok(s) => s,
            Err(e) => {
                return Some(Err(format!(
                    "Failed to read '{}': {}",
                    path.display(),
                    e
                )));
            }
        };

        if is_card_whiteboard_markdown(&raw) {
            let mut doc = WhiteboardDoc::from_markdown(&raw);
            doc.file_path = Some(path.clone());
            doc.dirty = false;
            let count = doc.cards.len();
            let first_id = doc.cards.first().map(|c| c.id.clone());
            self.doc = doc;
            self.selected_card_id = first_id;
            self.connect_source_id = None;
            self.last_sel_range = None;
            self.raw_md_buffer = self.doc.to_markdown();
            self.view_mode = WhiteboardViewMode::Canvas;
            Some(Ok(format!(
                "Loaded card whiteboard '{}' ({} cards)",
                path.display(),
                count
            )))
        } else {
            let line_count = raw.lines().count();
            self.freeform_md = raw;
            self.freeform_path = Some(path.clone());
            self.freeform_dirty = false;
            self.freeform_sel_range = None;
            self.active_annotation_index = None;
            self.view_mode = WhiteboardViewMode::Document;
            Some(Ok(format!(
                "Loaded freeform Markdown '{}' ({} lines)",
                path.display(),
                line_count
            )))
        }
    }

    pub fn save_md_dialog(&mut self, save_as: bool) -> Option<Result<String, String>> {
        match self.view_mode {
            WhiteboardViewMode::Document => {
                let target = if !save_as {
                    self.freeform_path.clone()
                } else {
                    None
                };
                let path = target.or_else(|| {
                    rfd::FileDialog::new()
                        .set_file_name("research_notes.md")
                        .add_filter("Markdown (*.md)", &["md"])
                        .save_file()
                })?;
                match std::fs::write(&path, &self.freeform_md) {
                    Ok(()) => {
                        self.freeform_path = Some(path.clone());
                        self.freeform_dirty = false;
                        Some(Ok(format!("Saved Markdown note to {}", path.display())))
                    }
                    Err(e) => Some(Err(format!("Failed to write '{}': {}", path.display(), e))),
                }
            }
            WhiteboardViewMode::Canvas => {
                let target = if !save_as {
                    self.doc.file_path.clone()
                } else {
                    None
                };
                let path = target.or_else(|| {
                    let base = self
                        .doc
                        .title
                        .chars()
                        .map(|c| {
                            if c.is_alphanumeric() || c == '_' || c == '-' {
                                c
                            } else {
                                '_'
                            }
                        })
                        .collect::<String>();
                    let fname = if base.is_empty() {
                        "whiteboard.md".to_string()
                    } else {
                        format!("{}.md", base)
                    };
                    rfd::FileDialog::new()
                        .set_file_name(fname)
                        .add_filter("Markdown Whiteboard (*.md)", &["md"])
                        .save_file()
                })?;
                match self.doc.save_to_file(&path) {
                    Ok(()) => {
                        self.raw_md_buffer = self.doc.to_markdown();
                        Some(Ok(format!("Saved Markdown whiteboard to {}", path.display())))
                    }
                    Err(e) => Some(Err(e)),
                }
            }
        }
    }

    pub fn clear_selection_memory(&mut self) {
        self.last_sel_range = None;
        self.last_sel_card_id = None;
    }
}

enum WhiteboardAction {
    OpenMd,
    SaveMd(bool),
    ImportActiveSeq,
    ImportCurrentPair,
    SendToPrimerDesign {
        name: String,
        seq: String,
        strand: PrimerStrand,
        is_template: bool,
    },
    SendToZukerFold {
        name: String,
        seq: String,
        partner_seq: Option<String>,
    },
    SendToSeqManager {
        name: String,
        desc: String,
        seq: String,
    },
    SendToPrimerDb {
        name: String,
        strand: PrimerStrand,
        seq: String,
        notes: String,
        jump_to_db: bool,
    },
    CopyText(String, String),
    Status(String, bool),
}

pub fn draw(app: &mut PrimerManApp, ctx: &egui::Context, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    let dark = app.prefs.dark_mode;
    let prefs_snapshot = app.prefs.clone();
    let mut actions: Vec<WhiteboardAction> = Vec::new();

    // -----------------------------------------------------------------------
    // Top Toolbar (Mode Switcher + Shared File Actions + Mode-Specific Controls)
    // -----------------------------------------------------------------------
    ui.horizontal_wrapped(|ui| {
        // Primary Mode Switcher: Freeform Markdown Document vs Draggable Card Canvas
        if ui
            .selectable_label(
                app.whiteboard.view_mode == WhiteboardViewMode::Document,
                egui::RichText::new(tr(zh, "📄 Markdown Note", "📄 自由 Markdown 文档")).strong(),
            )
            .on_hover_text(tr(
                zh,
                "Write and read normal plain-text .md directly (no forced cards), with highlight annotations & reverse complement displayed below sequences",
                "像 Obsidian / VS Code 一样正常书写与预览纯文本 .md（不强制生成卡片），支持加亮批注与在序列下方显示反向互补",
            ))
            .clicked()
        {
            app.whiteboard.view_mode = WhiteboardViewMode::Document;
        }
        if ui
            .selectable_label(
                app.whiteboard.view_mode == WhiteboardViewMode::Canvas,
                egui::RichText::new(tr(zh, "🗂 Card Canvas", "🗂 卡片白板画布")).strong(),
            )
            .on_hover_text(tr(
                zh,
                "Visual draggable cards & edges whiteboard canvas",
                "可视化自由拖拽序列/引物卡片与连线白板画布",
            ))
            .clicked()
        {
            app.whiteboard.view_mode = WhiteboardViewMode::Canvas;
        }

        ui.separator();

        if ui
            .button(egui::RichText::new(tr(zh, "📂 Open .md...", "📂 打开 .md...")).strong())
            .clicked()
        {
            actions.push(WhiteboardAction::OpenMd);
        }
        let is_dirty = match app.whiteboard.view_mode {
            WhiteboardViewMode::Document => app.whiteboard.freeform_dirty,
            WhiteboardViewMode::Canvas => app.whiteboard.doc.dirty,
        };
        let save_lbl = if is_dirty {
            tr(zh, "💾 Save .md *", "💾 保存 .md *")
        } else {
            tr(zh, "💾 Save .md", "💾 保存 .md")
        };
        if ui.button(save_lbl).clicked() {
            actions.push(WhiteboardAction::SaveMd(false));
        }
        if ui
            .button(tr(zh, "Save As .md...", "另存为 .md..."))
            .clicked()
        {
            actions.push(WhiteboardAction::SaveMd(true));
        }

        ui.separator();

        match app.whiteboard.view_mode {
            WhiteboardViewMode::Document => {
                // Pane layout selector
                if ui
                    .selectable_label(
                        app.whiteboard.doc_layout == DocPaneLayout::EditOnly,
                        tr(zh, "✏ Edit", "✏ 仅编辑"),
                    )
                    .clicked()
                {
                    app.whiteboard.doc_layout = DocPaneLayout::EditOnly;
                }
                if ui
                    .selectable_label(
                        app.whiteboard.doc_layout == DocPaneLayout::Split,
                        tr(zh, "◫ Split", "◫ 分屏预览"),
                    )
                    .clicked()
                {
                    app.whiteboard.doc_layout = DocPaneLayout::Split;
                }
                if ui
                    .selectable_label(
                        app.whiteboard.doc_layout == DocPaneLayout::PreviewOnly,
                        tr(zh, "👁 Preview", "👁 仅预览"),
                    )
                    .clicked()
                {
                    app.whiteboard.doc_layout = DocPaneLayout::PreviewOnly;
                }

                ui.separator();

                if ui
                    .button(tr(zh, "📥 Insert Active Seq", "📥 插入当前序列"))
                    .on_hover_text(tr(
                        zh,
                        "Append the active Sequence Manager DNA sequence as a ```dna block",
                        "将当前活动序列以 ```dna 代码块插入到 Markdown 文档中",
                    ))
                    .clicked()
                {
                    actions.push(WhiteboardAction::ImportActiveSeq);
                }
                let doc_pair_btn_label = match &app.current_pair {
                    Some(p) if p.product_length > 0 => format!(
                        "{} ({} bp)",
                        tr(zh, "📥 Insert Primer Pair", "📥 插入当前引物对"),
                        p.product_length
                    ),
                    _ => tr(zh, "📥 Insert Primer Pair", "📥 插入当前引物对").to_string(),
                };
                if ui
                    .button(doc_pair_btn_label)
                    .on_hover_text(tr(
                        zh,
                        "Append the active Primer Design pair, product size (bp), and amplicon into the Markdown note",
                        "将当前引物设计的正反向引物、产物大小 (bp) 及扩增产物插入到 Markdown 文档中",
                    ))
                    .clicked()
                {
                    actions.push(WhiteboardAction::ImportCurrentPair);
                }

                ui.separator();

                ui.checkbox(
                    &mut app.whiteboard.show_rc_below_in_preview,
                    tr(zh, "Show RC Below", "下方显示反向互补"),
                );
                if app.whiteboard.show_rc_below_in_preview {
                    ui.checkbox(
                        &mut app.whiteboard.show_comp_strand_in_preview,
                        tr(zh, "3'←5' Comp", "显示 3'←5' 互补链"),
                    );
                }
                ui.checkbox(
                    &mut app.whiteboard.show_annotations_drawer,
                    tr(zh, "Annotations", "批注列表"),
                );

                ui.separator();

                if ui
                    .small_button(tr(zh, "⇄ To Cards", "⇄ 转为卡片画布"))
                    .on_hover_text(tr(
                        zh,
                        "Optional: parse current Markdown sections into draggable cards on the Canvas tab",
                        "可选：将当前 Markdown 分节解析到卡片画布（原自由文档保持不变）",
                    ))
                    .clicked()
                {
                    let parsed = WhiteboardDoc::from_markdown(&app.whiteboard.freeform_md);
                    let cnt = parsed.cards.len();
                    let first_id = parsed.cards.first().map(|c| c.id.clone());
                    app.whiteboard.doc = parsed;
                    app.whiteboard.selected_card_id = first_id;
                    app.whiteboard.view_mode = WhiteboardViewMode::Canvas;
                    actions.push(WhiteboardAction::Status(
                        format!(
                            "{} ({} cards)",
                            tr(
                                zh,
                                "Converted Markdown sections to Card Canvas",
                                "已将 Markdown 分节转换为卡片画布"
                            ),
                            cnt
                        ),
                        false,
                    ));
                }

                ui.separator();

                let clear_col = if dark {
                    egui::Color32::from_rgb(248, 113, 113)
                } else {
                    egui::Color32::from_rgb(220, 38, 38)
                };
                if ui
                    .button(
                        egui::RichText::new(tr(zh, "🗑 Clear Doc", "🗑 一键清空文档"))
                            .color(clear_col)
                            .strong(),
                    )
                    .on_hover_text(tr(
                        zh,
                        "Clear all content in the Markdown document editor",
                        "一键清空自由 Markdown 文档中的全部内容",
                    ))
                    .clicked()
                {
                    app.whiteboard.clear_document();
                    actions.push(WhiteboardAction::Status(
                        tr(zh, "Cleared Markdown document", "已清空 Markdown 文档").to_string(),
                        false,
                    ));
                }
            }
            WhiteboardViewMode::Canvas => {
                if ui
                    .selectable_label(
                        app.whiteboard.show_raw_md_window,
                        tr(zh, "📝 Live .md", "📝 源码 .md"),
                    )
                    .on_hover_text(tr(
                        zh,
                        "View or directly edit raw card-board Markdown (Obsidian / VS Code compatible)",
                        "查看或直接编辑卡片白板对应的标准 Markdown 文本",
                    ))
                    .clicked()
                {
                    app.whiteboard.show_raw_md_window = !app.whiteboard.show_raw_md_window;
                    if app.whiteboard.show_raw_md_window {
                        app.whiteboard.raw_md_buffer = app.whiteboard.doc.to_markdown();
                    }
                }

                ui.separator();

                if ui
                    .button(tr(zh, "+ 🧬 Sequence", "+ 🧬 序列卡"))
                    .clicked()
                {
                    spawn_new_card(&mut app.whiteboard, CardKind::Sequence, zh);
                }
                if ui
                    .button(tr(zh, "+ 🎯 Primer", "+ 🎯 引物卡"))
                    .clicked()
                {
                    spawn_new_card(&mut app.whiteboard, CardKind::Primer, zh);
                }
                if ui.button(tr(zh, "+ 📝 Note", "+ 📝 便签")).clicked() {
                    spawn_new_card(&mut app.whiteboard, CardKind::Note, zh);
                }
                if ui
                    .button(tr(zh, "📥 From Active Seq", "📥 导入当前序列"))
                    .on_hover_text(tr(
                        zh,
                        "Add the active Sequence Manager document as a Sequence card",
                        "将当前打开的序列文档添加为画布序列卡片",
                    ))
                    .clicked()
                {
                    actions.push(WhiteboardAction::ImportActiveSeq);
                }
                let canvas_pair_btn_label = match &app.current_pair {
                    Some(p) if p.product_length > 0 => format!(
                        "{} ({} bp)",
                        tr(zh, "📥 From Primer Pair", "📥 导入当前引物对"),
                        p.product_length
                    ),
                    _ => tr(zh, "📥 From Primer Pair", "📥 导入当前引物对").to_string(),
                };
                if ui
                    .button(canvas_pair_btn_label)
                    .on_hover_text(tr(
                        zh,
                        "Import the current Primer Design pair as linked Primer cards + Amplicon card showing product size (bp)",
                        "将当前引物设计的正反向引物导入为连线引物卡片，并生成显示产物大小 (bp) 的扩增产物卡片",
                    ))
                    .clicked()
                {
                    actions.push(WhiteboardAction::ImportCurrentPair);
                }

                ui.separator();

                let connect_btn = ui.selectable_label(
                    app.whiteboard.connect_mode,
                    egui::RichText::new(tr(zh, "🔗 Connect", "🔗 连线模式")).strong(),
                );
                if connect_btn.clicked() {
                    app.whiteboard.connect_mode = !app.whiteboard.connect_mode;
                    app.whiteboard.connect_source_id = None;
                }
                if app.whiteboard.connect_mode {
                    ui.label(tr(zh, "Label:", "连线标签:"));
                    ui.add(
                        egui::TextEdit::singleline(&mut app.whiteboard.new_edge_label)
                            .desired_width(92.0)
                            .hint_text(tr(zh, "e.g. amplifies", "如: 扩增/突变")),
                    );
                }

                if ui
                    .button(tr(zh, "⊞ Auto Layout", "⊞ 自动排布"))
                    .clicked()
                {
                    app.whiteboard.doc.auto_layout();
                    app.whiteboard.doc.pan = [0.0, 0.0];
                    app.whiteboard.doc.zoom = 1.0;
                }
                if ui
                    .button(tr(zh, "🎯 Reset View", "🎯 重置视图"))
                    .clicked()
                {
                    app.whiteboard.doc.pan = [0.0, 0.0];
                    app.whiteboard.doc.zoom = 1.0;
                }
                if ui.button("−").clicked() {
                    app.whiteboard.doc.zoom = (app.whiteboard.doc.zoom / 1.15).clamp(0.35, 2.2);
                }
                ui.label(format!("{:.0}%", app.whiteboard.doc.zoom * 100.0));
                if ui.button("+").clicked() {
                    app.whiteboard.doc.zoom = (app.whiteboard.doc.zoom * 1.15).clamp(0.35, 2.2);
                }
                ui.checkbox(
                    &mut app.whiteboard.snap_to_grid,
                    tr(zh, "Snap", "网格吸附"),
                );
                ui.checkbox(
                    &mut app.whiteboard.show_inspector,
                    tr(zh, "Inspector", "属性/快捷操作面板"),
                );

                ui.separator();

                let clear_col = if dark {
                    egui::Color32::from_rgb(248, 113, 113)
                } else {
                    egui::Color32::from_rgb(220, 38, 38)
                };
                if ui
                    .button(
                        egui::RichText::new(tr(zh, "🗑 Clear Board", "🗑 一键清空画布"))
                            .color(clear_col)
                            .strong(),
                    )
                    .on_hover_text(tr(
                        zh,
                        "Clear all cards and connections from the canvas",
                        "一键清空画布上的所有卡片与连线",
                    ))
                    .clicked()
                {
                    app.whiteboard.clear_canvas();
                    actions.push(WhiteboardAction::Status(
                        tr(
                            zh,
                            "Cleared all cards and connections",
                            "已清空画布上的所有卡片与连线",
                        )
                        .to_string(),
                        false,
                    ));
                }
            }
        }
    });

    match app.whiteboard.view_mode {
        WhiteboardViewMode::Document => {
            draw_freeform_document_mode(
                &mut app.whiteboard,
                &prefs_snapshot,
                ui,
                dark,
                zh,
                &mut actions,
            );
        }
        WhiteboardViewMode::Canvas => {
            // Secondary compact board-title & file-path strip
            ui.horizontal(|ui| {
                ui.label(egui::RichText::new(tr(zh, "Board:", "白板标题:")).small());
                if ui
                    .add(
                        egui::TextEdit::singleline(&mut app.whiteboard.doc.title)
                            .desired_width(220.0),
                    )
                    .changed()
                {
                    app.whiteboard.doc.dirty = true;
                }
                if let Some(p) = &app.whiteboard.doc.file_path {
                    ui.label(
                        egui::RichText::new(format!("{}", p.display()))
                            .small()
                            .color(egui::Color32::GRAY),
                    );
                } else {
                    ui.label(
                        egui::RichText::new(tr(
                            zh,
                            "(Unsaved — standard .md readable in Obsidian / VS Code / Notepad)",
                            "（未保存 — 标准 .md 格式，可用 Obsidian / VS Code / 记事本直接读写）",
                        ))
                        .small()
                        .color(egui::Color32::GRAY),
                    );
                }
                if app.whiteboard.connect_mode {
                    ui.separator();
                    let tip = if let Some(src) = &app.whiteboard.connect_source_id {
                        format!(
                            "{} [{}]",
                            tr(
                                zh,
                                "Click target card to finish link from",
                                "请点击目标卡片完成连线，起点:"
                            ),
                            src
                        )
                    } else {
                        tr(
                            zh,
                            "Click source card to start an edge (right-click to cancel)",
                            "请点击起点卡片开始连线（右键取消）",
                        )
                        .to_string()
                    };
                    ui.colored_label(egui::Color32::from_rgb(210, 120, 20), tip);
                }
            });

            ui.separator();

            // Sequence search bar across all cards for screening
            let total_avail_for_pan = ui.available_size();
            let est_inspector_w = if app.whiteboard.show_inspector && total_avail_for_pan.x > 680.0 {
                380.0_f32
            } else if app.whiteboard.show_inspector {
                (total_avail_for_pan.x * 0.42).max(260.0)
            } else {
                0.0
            };
            let est_canvas_w = (total_avail_for_pan.x - est_inspector_w - if est_inspector_w > 0.0 { 10.0 } else { 0.0 }).max(240.0);
            let est_canvas_h = (total_avail_for_pan.y - 36.0).max(320.0);
            draw_canvas_seq_search_bar(
                &mut app.whiteboard,
                ui,
                egui::vec2(est_canvas_w, est_canvas_h),
                zh,
            );

            ui.separator();

            // -----------------------------------------------------------------------
            // Split Canvas (Left/Center) + Inspector (Right)
            // -----------------------------------------------------------------------
            let total_avail = ui.available_size();
            let inspector_w = if app.whiteboard.show_inspector && total_avail.x > 680.0 {
                380.0_f32
            } else if app.whiteboard.show_inspector {
                (total_avail.x * 0.42).max(260.0)
            } else {
                0.0
            };
            let canvas_w =
                (total_avail.x - inspector_w - if inspector_w > 0.0 { 10.0 } else { 0.0 })
                    .max(240.0);
            let canvas_h = total_avail.y.max(360.0);

            ui.horizontal_top(|ui| {
                // Left: Native egui::Painter Infinite Canvas
                draw_canvas(
                    &mut app.whiteboard,
                    &prefs_snapshot,
                    ui,
                    egui::vec2(canvas_w, canvas_h),
                    dark,
                    zh,
                    &mut actions,
                );

                // Right: Selected Card Inspector & Quick Actions
                if inspector_w > 0.0 {
                    ui.separator();
                    ui.allocate_ui_with_layout(
                        egui::vec2(inspector_w - 6.0, canvas_h),
                        egui::Layout::top_down(egui::Align::LEFT),
                        |ui| {
                            egui::ScrollArea::vertical()
                                .id_salt("whiteboard_inspector_scroll")
                                .auto_shrink([false, false])
                                .show(ui, |ui| {
                                    draw_inspector(
                                        &mut app.whiteboard,
                                        &prefs_snapshot,
                                        ui,
                                        zh,
                                        &mut actions,
                                    );
                                });
                        },
                    );
                }
            });

            // Live Raw Markdown bidirectional editor window
            draw_raw_md_window(&mut app.whiteboard, ctx, zh, &mut actions);
        }
    }

    // Execute cross-module actions cleanly outside UI borrow scopes
    for act in actions {
        execute_action(app, ctx, act, zh);
    }
}

// ---------------------------------------------------------------------------
// Native egui::Painter Canvas Renderer & Interaction
// ---------------------------------------------------------------------------

fn maybe_trigger_auto_pcr_summary(
    wb: &mut WhiteboardState,
    from_id: &str,
    to_id: &str,
    prefs: &crate::model::preferences::Preferences,
    actions: &mut Vec<WhiteboardAction>,
) {
    let from_kind = wb.doc.card_by_id(from_id).map(|c| c.kind);
    let to_kind = wb.doc.card_by_id(to_id).map(|c| c.kind);
    let seq_id = match (from_kind, to_kind) {
        (Some(CardKind::Sequence), Some(CardKind::Primer)) => Some(from_id.to_string()),
        (Some(CardKind::Primer), Some(CardKind::Sequence)) => Some(to_id.to_string()),
        _ => None,
    };
    if let Some(sid) = seq_id {
        if let Some(sum) = wb.doc.sync_pcr_summary_for_sequence(&sid, prefs) {
            let msg = match sum.product_len {
                Some(plen) => format!(
                    "已自动生成/更新 PCR 总结卡片：产物 {} bp · 推荐退火温度 Ta {:.1} °C",
                    plen, sum.ta_recommended_c
                ),
                None => format!(
                    "已自动生成/更新 PCR 总结卡片：推荐退火温度 Ta {:.1} °C（未匹配到相对链有效扩增区）",
                    sum.ta_recommended_c
                ),
            };
            actions.push(WhiteboardAction::Status(msg, false));
        }
    }
}

fn draw_canvas(
    wb: &mut WhiteboardState,
    prefs: &crate::model::preferences::Preferences,
    ui: &mut egui::Ui,
    size: egui::Vec2,
    dark: bool,
    zh: bool,
    actions: &mut Vec<WhiteboardAction>,
) {
    let (rect, resp) = ui.allocate_exact_size(size, egui::Sense::click_and_drag());
    let origin = rect.min;

    let world_to_screen = |wx: f32, wy: f32, pan_v: egui::Vec2, z: f32| -> egui::Pos2 {
        egui::pos2(origin.x + pan_v.x + wx * z, origin.y + pan_v.y + wy * z)
    };
    let screen_to_world = |sp: egui::Pos2, pan_v: egui::Vec2, z: f32| -> egui::Pos2 {
        egui::pos2((sp.x - origin.x - pan_v.x) / z, (sp.y - origin.y - pan_v.y) / z)
    };

    // Scroll-wheel zoom anchored at mouse cursor
    if resp.hovered() {
        let scroll_y = ui.input(|i| i.raw_scroll_delta.y);
        if scroll_y.abs() > 0.1 {
            let old_z = wb.doc.zoom;
            let factor = (1.0 + scroll_y * 0.0014).clamp(0.84, 1.18);
            let new_z = (old_z * factor).clamp(0.35, 2.2);
            if let Some(hp) = resp.hover_pos() {
                let w_before = screen_to_world(hp, egui::vec2(wb.doc.pan[0], wb.doc.pan[1]), old_z);
                wb.doc.zoom = new_z;
                wb.doc.pan[0] = hp.x - origin.x - w_before.x * new_z;
                wb.doc.pan[1] = hp.y - origin.y - w_before.y * new_z;
            } else {
                wb.doc.zoom = new_z;
            }
        }
    }

    let zoom = wb.doc.zoom.clamp(0.35, 2.2);
    let pan = egui::vec2(wb.doc.pan[0], wb.doc.pan[1]);

    // Hit-test cards top-to-bottom (last drawn = top-most)
    let hit_card = |sp: egui::Pos2, cards: &[WhiteboardCard]| -> Option<(usize, bool, bool)> {
        let wp = screen_to_world(sp, pan, zoom);
        for i in (0..cards.len()).rev() {
            let c = &cards[i];
            let r = egui::Rect::from_min_size(egui::pos2(c.x, c.y), egui::vec2(c.width, c.height));
            // Check right-edge port handle (slightly outside right edge too)
            let port_center = egui::pos2(r.right(), r.center().y);
            let on_port = wp.distance(port_center) <= (11.0 / zoom).max(9.0);
            if on_port {
                return Some((i, false, true));
            }
            if r.contains(wp) {
                let resize_sz = (18.0 / zoom).max(14.0);
                let resize_rect = egui::Rect::from_min_max(
                    egui::pos2(r.right() - resize_sz, r.bottom() - resize_sz),
                    r.max,
                );
                return Some((i, resize_rect.contains(wp), false));
            }
        }
        None
    };

    // Cancel connect mode on right-click or Escape
    if resp.secondary_clicked() || ui.input(|i| i.key_pressed(egui::Key::Escape)) {
        wb.connect_source_id = None;
        wb.connect_mode = false;
        wb.drag_mode = DragMode::None;
    }

    // Click handling (select card or complete connection)
    if resp.clicked() {
        if let Some(pos) = resp.interact_pointer_pos() {
            if let Some((idx, _, _)) = hit_card(pos, &wb.doc.cards) {
                let clicked_id = wb.doc.cards[idx].id.clone();
                if wb.connect_mode {
                    if let Some(src_id) = wb.connect_source_id.take() {
                        if src_id != clicked_id {
                            let lbl = wb.new_edge_label.clone();
                            if wb.doc.add_edge(src_id.clone(), clicked_id.clone(), lbl) {
                                maybe_trigger_auto_pcr_summary(wb, &src_id, &clicked_id, prefs, actions);
                            }
                        }
                    } else {
                        wb.connect_source_id = Some(clicked_id.clone());
                    }
                }
                wb.selected_card_id = Some(clicked_id);
                // Bring selected card to front
                if idx + 1 < wb.doc.cards.len() {
                    let c = wb.doc.cards.remove(idx);
                    wb.doc.cards.push(c);
                }
            } else {
                if wb.connect_mode {
                    wb.connect_source_id = None;
                }
            }
        }
    }

    // Drag start
    if resp.drag_started() {
        let middle = ui.input(|i| i.pointer.button_down(egui::PointerButton::Middle));
        if middle {
            wb.drag_mode = DragMode::PanCanvas;
        } else if let Some(pos) = resp.interact_pointer_pos() {
            if let Some((idx, on_resize, on_port)) = hit_card(pos, &wb.doc.cards) {
                let cid = wb.doc.cards[idx].id.clone();
                wb.selected_card_id = Some(cid.clone());
                if on_port {
                    wb.drag_mode = DragMode::ConnectFrom { from_id: cid };
                } else if on_resize {
                    wb.drag_mode = DragMode::ResizeCard { card_id: cid };
                } else if !wb.connect_mode {
                    if idx + 1 < wb.doc.cards.len() {
                        let c = wb.doc.cards.remove(idx);
                        wb.doc.cards.push(c);
                    }
                    wb.drag_mode = DragMode::MoveCard { card_id: cid };
                } else {
                    wb.drag_mode = DragMode::ConnectFrom { from_id: cid };
                }
            } else {
                wb.drag_mode = DragMode::PanCanvas;
            }
        }
    }

    // Drag update
    if resp.dragged() {
        let delta = resp.drag_delta();
        match wb.drag_mode.clone() {
            DragMode::PanCanvas => {
                wb.doc.pan[0] += delta.x;
                wb.doc.pan[1] += delta.y;
            }
            DragMode::MoveCard { card_id } => {
                let mut moved = false;
                if let Some(c) = wb.doc.card_by_id_mut(&card_id) {
                    c.x += delta.x / zoom;
                    c.y += delta.y / zoom;
                    moved = true;
                }
                if moved {
                    wb.doc.dirty = true;
                }
            }
            DragMode::ResizeCard { card_id } => {
                let mut resized = false;
                if let Some(c) = wb.doc.card_by_id_mut(&card_id) {
                    c.width = (c.width + delta.x / zoom).clamp(210.0, 900.0);
                    c.height = (c.height + delta.y / zoom).clamp(125.0, 720.0);
                    resized = true;
                }
                if resized {
                    wb.doc.dirty = true;
                }
            }
            DragMode::ConnectFrom { .. } | DragMode::None => {}
        }
    }

    // Drag end (snap to grid or finalize rubber-band edge)
    if resp.drag_stopped() {
        match wb.drag_mode.clone() {
            DragMode::MoveCard { card_id } if wb.snap_to_grid => {
                if let Some(c) = wb.doc.card_by_id_mut(&card_id) {
                    c.x = (c.x / 10.0).round() * 10.0;
                    c.y = (c.y / 10.0).round() * 10.0;
                }
            }
            DragMode::ConnectFrom { from_id } => {
                if let Some(pos) = resp.interact_pointer_pos().or_else(|| resp.hover_pos()) {
                    if let Some((idx, _, _)) = hit_card(pos, &wb.doc.cards) {
                        let to_id = wb.doc.cards[idx].id.clone();
                        let lbl = wb.new_edge_label.clone();
                        if wb.doc.add_edge(from_id.clone(), to_id.clone(), lbl) {
                            maybe_trigger_auto_pcr_summary(wb, &from_id, &to_id, prefs, actions);
                        }
                    }
                }
            }
            _ => {}
        }
        wb.drag_mode = DragMode::None;
    }

    // -----------------------------------------------------------------------
    // Painting via egui::Painter
    // -----------------------------------------------------------------------
    let painter = ui.painter_at(rect);
    let bg = if dark {
        egui::Color32::from_rgb(22, 25, 31)
    } else {
        egui::Color32::from_rgb(246, 248, 251)
    };
    let border_col = if dark {
        egui::Color32::from_rgb(60, 66, 78)
    } else {
        egui::Color32::from_rgb(205, 212, 222)
    };
    painter.rect_filled(rect, 4.0, bg);
    painter.rect_stroke(
        rect,
        4.0,
        egui::Stroke::new(1.0_f32, border_col),
        egui::StrokeKind::Inside,
    );

    // Background dot/line grid
    if wb.show_grid {
        let step_world = 40.0_f32;
        let step_px = step_world * zoom;
        if step_px >= 12.0 {
            let grid_col = if dark {
                egui::Color32::from_rgba_unmultiplied(120, 130, 150, 28)
            } else {
                egui::Color32::from_rgba_unmultiplied(120, 135, 160, 38)
            };
            let start_x = ((pan.x % step_px) + step_px) % step_px;
            let start_y = ((pan.y % step_px) + step_px) % step_px;
            let mut x = rect.left() + start_x;
            while x < rect.right() {
                painter.line_segment(
                    [egui::pos2(x, rect.top()), egui::pos2(x, rect.bottom())],
                    egui::Stroke::new(1.0_f32, grid_col),
                );
                x += step_px;
            }
            let mut y = rect.top() + start_y;
            while y < rect.bottom() {
                painter.line_segment(
                    [egui::pos2(rect.left(), y), egui::pos2(rect.right(), y)],
                    egui::Stroke::new(1.0_f32, grid_col),
                );
                y += step_px;
            }
        }
    }

    // Draw Edges (smooth cubic Bezier curves + arrowheads + label pills)
    let edge_col = if dark {
        egui::Color32::from_rgb(130, 165, 220)
    } else {
        egui::Color32::from_rgb(75, 110, 165)
    };
    let edge_label_bg = if dark {
        egui::Color32::from_rgba_unmultiplied(30, 36, 48, 225)
    } else {
        egui::Color32::from_rgba_unmultiplied(255, 255, 255, 235)
    };
    let edge_label_fg = if dark {
        egui::Color32::from_rgb(215, 225, 240)
    } else {
        egui::Color32::from_rgb(45, 58, 78)
    };

    for edge in &wb.doc.edges {
        let Some(src) = wb.doc.card_by_id(&edge.from_id) else {
            continue;
        };
        let Some(dst) = wb.doc.card_by_id(&edge.to_id) else {
            continue;
        };
        let r_src = egui::Rect::from_min_size(
            world_to_screen(src.x, src.y, pan, zoom),
            egui::vec2(src.width * zoom, src.height * zoom),
        );
        let r_dst = egui::Rect::from_min_size(
            world_to_screen(dst.x, dst.y, pan, zoom),
            egui::vec2(dst.width * zoom, dst.height * zoom),
        );
        let (p0, c0, c1, p1) = best_bezier_anchors(r_src, r_dst);
        let highlight = wb.selected_card_id.as_deref() == Some(edge.from_id.as_str())
            || wb.selected_card_id.as_deref() == Some(edge.to_id.as_str());
        let stroke_w = if highlight { 2.4_f32 } else { 1.6_f32 };
        let col = if highlight {
            egui::Color32::from_rgb(65, 145, 245)
        } else {
            edge_col
        };
        draw_bezier_arrow(&painter, p0, c0, c1, p1, col, stroke_w);

        if !edge.label.is_empty() && zoom >= 0.45 {
            let mid = eval_cubic(p0, c0, c1, p1, 0.5);
            let font_sz = (11.0 * zoom).clamp(9.0, 13.0);
            let est_w = (edge.label.chars().count() as f32 * font_sz * 0.62 + 12.0).max(36.0);
            let pill = egui::Rect::from_center_size(mid, egui::vec2(est_w, font_sz + 8.0));
            painter.rect_filled(pill, 4.0, edge_label_bg);
            painter.rect_stroke(
                pill,
                4.0,
                egui::Stroke::new(1.0_f32, col),
                egui::StrokeKind::Inside,
            );
            painter.text(
                mid,
                egui::Align2::CENTER_CENTER,
                &edge.label,
                egui::FontId::proportional(font_sz),
                edge_label_fg,
            );
        }
    }

    // Rubber-band edge preview while dragging from a port or in Connect Mode
    let preview_src_id = match &wb.drag_mode {
        DragMode::ConnectFrom { from_id } => Some(from_id.as_str()),
        _ => wb.connect_source_id.as_deref(),
    };
    if let (Some(src_id), Some(hp)) = (preview_src_id, resp.hover_pos()) {
        if let Some(src) = wb.doc.card_by_id(src_id) {
            let r_src = egui::Rect::from_min_size(
                world_to_screen(src.x, src.y, pan, zoom),
                egui::vec2(src.width * zoom, src.height * zoom),
            );
            let p0 = egui::pos2(r_src.right(), r_src.center().y);
            let dist = ((hp.x - p0.x).abs() * 0.4).max(35.0);
            let c0 = egui::pos2(p0.x + dist, p0.y);
            let c1 = egui::pos2(hp.x - dist, hp.y);
            draw_bezier_arrow(
                &painter,
                p0,
                c0,
                c1,
                hp,
                egui::Color32::from_rgb(235, 145, 30),
                2.0,
            );
        }
    }

    // Draw Cards (with optional sequence-search match highlight / dim)
    let search_q = sanitize_dna(&wb.seq_search_query);
    let search_matches: std::collections::HashMap<String, Vec<SeqSearchHit>> = if !search_q.is_empty() {
        search_whiteboard_cards(&wb.doc, &search_q, wb.seq_search_max_mm, wb.seq_search_rc)
            .into_iter()
            .map(|m| (m.card_id, m.hits))
            .collect()
    } else {
        std::collections::HashMap::new()
    };
    let search_active = !search_q.is_empty();

    for card in &wb.doc.cards {
        let card_rect = egui::Rect::from_min_size(
            world_to_screen(card.x, card.y, pan, zoom),
            egui::vec2(card.width * zoom, card.height * zoom),
        );
        if !card_rect.intersects(rect.expand(40.0)) {
            continue;
        }
        let is_selected = wb.selected_card_id.as_deref() == Some(card.id.as_str());
        let card_hits: &[SeqSearchHit] = search_matches
            .get(&card.id)
            .map(|v| v.as_slice())
            .unwrap_or(&[]);
        let hit_cnt = if card_hits.is_empty() {
            None
        } else {
            Some(card_hits.len())
        };
        let dimmed = search_active && wb.seq_search_dim_nonmatches && hit_cnt.is_none();
        draw_card_on_canvas(
            &painter,
            card,
            card_rect,
            zoom,
            is_selected,
            dark,
            prefs,
            card_hits,
        );
        if let Some(cnt) = hit_cnt {
            let hl_col = egui::Color32::from_rgb(245, 158, 11);
            let r_rad = (8.0 * zoom).clamp(4.0, 12.0);
            painter.rect_stroke(
                card_rect.expand(2.5),
                r_rad,
                egui::Stroke::new(3.0_f32, hl_col),
                egui::StrokeKind::Outside,
            );
            let badge = format!("🔍 {}", cnt);
            let b_rect = egui::Rect::from_min_size(
                egui::pos2(card_rect.right() - 52.0 * zoom.clamp(0.7, 1.2), card_rect.top() - 10.0),
                egui::vec2(48.0 * zoom.clamp(0.7, 1.2), 18.0),
            );
            painter.rect_filled(b_rect, egui::CornerRadius::same(9), hl_col);
            painter.text(
                b_rect.center(),
                egui::Align2::CENTER_CENTER,
                badge,
                egui::FontId::proportional(10.5),
                egui::Color32::from_rgb(24, 24, 27),
            );
        } else if dimmed {
            let overlay = if dark {
                egui::Color32::from_rgba_unmultiplied(15, 18, 24, 155)
            } else {
                egui::Color32::from_rgba_unmultiplied(245, 247, 250, 165)
            };
            let r_rad = (8.0 * zoom).clamp(4.0, 12.0);
            painter.rect_filled(card_rect, r_rad, overlay);
        }
    }

    // Bottom-left canvas hint bar
    let hint = tr(
        zh,
        "Drag empty area: pan | Scroll: zoom | Drag card: move | Drag right dot: connect | Corner ↘: resize",
        "拖拽空白处平移 | 滚轮缩放 | 拖拽卡片移动 | 拖右侧圆点连线 | 右下角缩放大小",
    );
    painter.text(
        egui::pos2(rect.left() + 10.0, rect.bottom() - 10.0),
        egui::Align2::LEFT_BOTTOM,
        hint,
        egui::FontId::proportional(11.0),
        egui::Color32::GRAY,
    );
}

fn draw_card_on_canvas(
    painter: &egui::Painter,
    card: &WhiteboardCard,
    card_rect: egui::Rect,
    zoom: f32,
    is_selected: bool,
    dark: bool,
    prefs: &crate::model::preferences::Preferences,
    search_hits: &[SeqSearchHit],
) {
    let (accent, header_bg, card_bg) = card_palette(card, dark);

    // Subtle drop shadow
    let shadow_rect = card_rect.translate(egui::vec2(3.0, 4.0));
    painter.rect_filled(
        shadow_rect,
        8.0 * zoom.clamp(0.6, 1.3),
        egui::Color32::from_rgba_unmultiplied(0, 0, 0, if dark { 75 } else { 28 }),
    );

    let radius = (8.0 * zoom).clamp(4.0, 12.0);
    painter.rect_filled(card_rect, radius, card_bg);

    // Header band
    let header_h = (28.0 * zoom).clamp(18.0, 36.0);
    let header_rect = egui::Rect::from_min_size(card_rect.min, egui::vec2(card_rect.width(), header_h));
    painter.rect_filled(header_rect, radius, header_bg);
    // Flatten bottom edge of header band
    let flat_strip = egui::Rect::from_min_max(
        egui::pos2(header_rect.left(), header_rect.bottom() - radius.min(header_h * 0.45)),
        header_rect.max,
    );
    painter.rect_filled(flat_strip, 0.0, header_bg);

    // Card border (thicker glowing border when selected)
    let stroke = if is_selected {
        egui::Stroke::new(2.4_f32, accent)
    } else {
        egui::Stroke::new(
            1.1_f32,
            if dark {
                egui::Color32::from_rgb(72, 80, 96)
            } else {
                egui::Color32::from_rgb(195, 204, 218)
            },
        )
    };
    painter.rect_stroke(card_rect, radius, stroke, egui::StrokeKind::Inside);

    // Clip inner text to card rect
    let inner_painter = painter.with_clip_rect(card_rect.shrink(3.0));
    let title_font = egui::FontId::proportional((13.0 * zoom).clamp(9.0, 17.0));
    let badge_text = match card.kind {
        CardKind::Sequence => "[DNA]",
        CardKind::Primer => "[Primer]",
        CardKind::Note => "[Note]",
    };
    let strand_suffix = match card.strand {
        Some(PrimerStrand::Sense) => " 5'→3'",
        Some(PrimerStrand::AntiSense) => " Rev",
        None => "",
    };
    let header_label = format!("{} {}{}", badge_text, card.title, strand_suffix);
    let header_fg = if dark {
        egui::Color32::from_rgb(240, 244, 250)
    } else {
        egui::Color32::from_rgb(20, 28, 42)
    };
    inner_painter.text(
        egui::pos2(header_rect.left() + 8.0 * zoom, header_rect.center().y),
        egui::Align2::LEFT_CENTER,
        truncate_chars(&header_label, 42),
        title_font,
        header_fg,
    );

    let mut cur_y = header_rect.bottom() + 6.0 * zoom;
    let pad_x = 8.0 * zoom;
    let body_fg = if dark {
        egui::Color32::from_rgb(218, 224, 234)
    } else {
        egui::Color32::from_rgb(35, 42, 54)
    };
    let muted_fg = if dark {
        egui::Color32::from_rgb(155, 165, 182)
    } else {
        egui::Color32::from_rgb(95, 108, 126)
    };

    // Live Metrics strip for cards with DNA sequence
    let clean_seq = sanitize_dna(&card.sequence);
    if !clean_seq.is_empty() && zoom >= 0.45 {
        let m = compute_live_metrics(&clean_seq, prefs);
        let tm_s_str = m
            .tm_santalucia
            .map(|t| format!("{:.1}°C", t))
            .unwrap_or_else(|| "N/A".to_string());
        let metrics_line = format!(
            "{} bp | GC {:.1}% | Tm B:{:.1}°C / S:{}",
            m.length, m.gc_percent, m.tm_breslauer, tm_s_str
        );
        let m_font = egui::FontId::monospace((10.5 * zoom).clamp(8.0, 13.5));
        inner_painter.text(
            egui::pos2(card_rect.left() + pad_x, cur_y),
            egui::Align2::LEFT_TOP,
            metrics_line,
            m_font,
            accent,
        );
        cur_y += (15.0 * zoom).max(11.0);

        // Syntax-colored DNA sequence preview box (up to 3 wrapped lines)
        let seq_font_sz = (11.5 * zoom).clamp(8.0, 14.5);
        let char_w = (seq_font_sz * 0.62).max(5.0);
        let max_chars_per_line = (((card_rect.width() - pad_x * 2.0) / char_w) as usize).clamp(12, 64);
        let max_lines = if card.kind == CardKind::Sequence { 4 } else { 2 };
        let seq_chars: Vec<char> = clean_seq.chars().collect();
        let line_h = (seq_font_sz + 3.0).max(10.0);
        let shown_lines = ((seq_chars.len() + max_chars_per_line - 1) / max_chars_per_line).min(max_lines);
        let box_h = shown_lines as f32 * line_h + 6.0 * zoom;
        let seq_box = egui::Rect::from_min_size(
            egui::pos2(card_rect.left() + pad_x * 0.8, cur_y),
            egui::vec2((card_rect.width() - pad_x * 1.6).max(20.0), box_h),
        );
        let seq_bg = if dark {
            egui::Color32::from_rgb(16, 19, 24)
        } else {
            egui::Color32::from_rgb(249, 251, 254)
        };
        inner_painter.rect_filled(seq_box, 4.0, seq_bg);
        inner_painter.rect_stroke(
            seq_box,
            4.0,
            egui::Stroke::new(0.8_f32, muted_fg),
            egui::StrokeKind::Inside,
        );

        let mono_font = egui::FontId::monospace(seq_font_sz);
        let cap_chars = shown_lines * max_chars_per_line;
        // Build match highlight mask across full sequence
        let mut hit_mask = vec![false; seq_chars.len()];
        for h in search_hits {
            let s0 = h.start_1based.saturating_sub(1).min(seq_chars.len());
            let e0 = h.end_1based.min(seq_chars.len());
            for flag in &mut hit_mask[s0..e0] {
                *flag = true;
            }
        }
        // If first match lies beyond initial preview window, shift preview window to show it
        let view_offset = if let Some(first_hit) = search_hits.first() {
            let fh0 = first_hit.start_1based.saturating_sub(1);
            if fh0 >= cap_chars && seq_chars.len() > cap_chars {
                fh0.saturating_sub(6).min(seq_chars.len().saturating_sub(cap_chars))
            } else {
                0
            }
        } else {
            0
        };
        let hl_bg = if dark {
            egui::Color32::from_rgb(194, 128, 10)
        } else {
            egui::Color32::from_rgb(253, 224, 71)
        };
        let hl_fg = if dark {
            egui::Color32::WHITE
        } else {
            egui::Color32::from_rgb(15, 23, 42)
        };
        for row in 0..shown_lines {
            let start = (view_offset + row * max_chars_per_line).min(seq_chars.len());
            let end = (start + max_chars_per_line).min(seq_chars.len());
            let y_line = seq_box.top() + 3.0 * zoom + row as f32 * line_h;
            for (col, &ch) in seq_chars[start..end].iter().enumerate() {
                let abs_idx = start + col;
                let gx = seq_box.left() + 4.0 + col as f32 * char_w;
                let is_hit = hit_mask.get(abs_idx).copied().unwrap_or(false);
                if is_hit {
                    let hrect = egui::Rect::from_min_size(
                        egui::pos2(gx - 0.5, y_line - 0.5),
                        egui::vec2(char_w + 0.5, line_h - 0.5),
                    );
                    inner_painter.rect_filled(hrect, 1.5, hl_bg);
                }
                inner_painter.text(
                    egui::pos2(gx, y_line),
                    egui::Align2::LEFT_TOP,
                    ch.to_string(),
                    mono_font.clone(),
                    if is_hit { hl_fg } else { base_color(ch, dark) },
                );
            }
        }
        cur_y = seq_box.bottom() + 5.0 * zoom;
    }

    // Structured annotation pills (Purpose / Ta / Mutation)
    if !card.annotation.is_empty() && cur_y + 12.0 < card_rect.bottom() {
        let ann_font = egui::FontId::proportional((10.5 * zoom).clamp(8.0, 13.0));
        let mut tags = Vec::new();
        if !card.annotation.purpose.trim().is_empty() {
            tags.push(format!("用途/Role: {}", card.annotation.purpose.trim()));
        }
        if !card.annotation.annealing_temp.trim().is_empty() {
            tags.push(format!("Ta: {}", card.annotation.annealing_temp.trim()));
        }
        if !card.annotation.mutation_note.trim().is_empty() {
            tags.push(format!("Mut: {}", card.annotation.mutation_note.trim()));
        }
        let max_w_chars = ((card_rect.width() / (6.5 * zoom.max(0.5))) as usize).clamp(18, 60);
        for tag in tags {
            if cur_y + 12.0 > card_rect.bottom() {
                break;
            }
            inner_painter.text(
                egui::pos2(card_rect.left() + pad_x, cur_y),
                egui::Align2::LEFT_TOP,
                truncate_chars(&tag, max_w_chars),
                ann_font.clone(),
                muted_fg,
            );
            cur_y += (14.0 * zoom).max(10.0);
        }
    }

    // Body note preview lines
    if !card.body.trim().is_empty() && cur_y + 12.0 < card_rect.bottom() {
        let body_font = egui::FontId::proportional((11.0 * zoom).clamp(8.5, 13.5));
        let max_w_chars = ((card_rect.width() / (7.0 * zoom.max(0.5))) as usize).clamp(18, 56);
        for line in card.body.lines() {
            if cur_y + 12.0 > card_rect.bottom() {
                break;
            }
            inner_painter.text(
                egui::pos2(card_rect.left() + pad_x, cur_y),
                egui::Align2::LEFT_TOP,
                truncate_chars(line.trim(), max_w_chars),
                body_font.clone(),
                body_fg,
            );
            cur_y += (14.5 * zoom).max(10.5);
        }
    }

    // Right-edge connection port dot
    let port_pos = egui::pos2(card_rect.right(), card_rect.center().y);
    painter.circle_filled(port_pos, (5.0 * zoom).clamp(3.5, 6.5), accent);
    painter.circle_stroke(
        port_pos,
        (5.0 * zoom).clamp(3.5, 6.5),
        egui::Stroke::new(1.2_f32, card_bg),
    );

    // Bottom-right resize grip indicator
    let grip = (10.0 * zoom).clamp(6.0, 12.0);
    let grip_col = muted_fg;
    painter.line_segment(
        [
            egui::pos2(card_rect.right() - grip, card_rect.bottom() - 3.0),
            egui::pos2(card_rect.right() - 3.0, card_rect.bottom() - grip),
        ],
        egui::Stroke::new(1.2_f32, grip_col),
    );
    painter.line_segment(
        [
            egui::pos2(card_rect.right() - grip * 0.55, card_rect.bottom() - 3.0),
            egui::pos2(card_rect.right() - 3.0, card_rect.bottom() - grip * 0.55),
        ],
        egui::Stroke::new(1.2_f32, grip_col),
    );
}

// ---------------------------------------------------------------------------
// Right Inspector Panel: Live Metrics, Selection-Aware Quick Ops & Send-To
// ---------------------------------------------------------------------------

fn draw_inspector(
    wb: &mut WhiteboardState,
    prefs: &crate::model::preferences::Preferences,
    ui: &mut egui::Ui,
    zh: bool,
    actions: &mut Vec<WhiteboardAction>,
) {
    let Some(sel_id) = wb.selected_card_id.clone() else {
        ui.heading(tr(zh, "Card Inspector", "卡片属性与快捷操作"));
        ui.label(tr(
            zh,
            "Click any card on the canvas to inspect, annotate, transform sequences, or send to primerMAN tools.",
            "点击画布上的任意卡片以编辑序列、批注、实时查看 Tm 或一键发送到 primerMAN 工具模块。",
        ));
        return;
    };

    if wb.doc.card_by_id(&sel_id).is_none() {
        wb.selected_card_id = wb.doc.cards.first().map(|c| c.id.clone());
        return;
    }

    // Reset stored selection if user switched cards
    if wb.last_sel_card_id.as_deref() != Some(sel_id.as_str()) {
        wb.last_sel_card_id = Some(sel_id.clone());
        wb.last_sel_range = None;
    }

    // Show live sequence search hits inside the selected card if active
    let active_q = sanitize_dna(&wb.seq_search_query);
    if !active_q.is_empty() {
        let matches = search_whiteboard_cards(&wb.doc, &active_q, wb.seq_search_max_mm, wb.seq_search_rc);
        if let Some(m) = matches.into_iter().find(|x| x.card_id == sel_id) {
            let summary: Vec<String> = m
                .hits
                .iter()
                .take(6)
                .map(|h| {
                    let s = if h.strand == PrimerStrand::Sense { "+" } else { "-" };
                    if h.mismatches == 0 {
                        format!("{}{}..{}", s, h.start_1based, h.end_1based)
                    } else {
                        format!("{}{}..{}({}mm)", s, h.start_1based, h.end_1based, h.mismatches)
                    }
                })
                .collect();
            egui::Frame::new()
                .fill(egui::Color32::from_rgba_unmultiplied(245, 158, 11, 36))
                .stroke(egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(245, 158, 11)))
                .corner_radius(egui::CornerRadius::same(5))
                .inner_margin(egui::Margin::symmetric(6, 4))
                .show(ui, |ui| {
                    ui.label(
                        egui::RichText::new(format!(
                            "🔍 当前搜索命中 {} 处：{}{}",
                            m.hits.len(),
                            summary.join(", "),
                            if m.hits.len() > 6 { " …" } else { "" }
                        ))
                        .small()
                        .strong(),
                    );
                    if let Some(card) = wb.doc.card_by_id(&sel_id) {
                        let cseq = sanitize_dna(&card.sequence);
                        if !cseq.is_empty() {
                            egui::ScrollArea::vertical()
                                .id_salt(("wb_insp_hit_seq", &sel_id))
                                .max_height(84.0)
                                .show(ui, |ui| {
                                    ui.add(
                                        egui::Label::new(build_highlighted_dna_job(
                                            &cseq,
                                            &m.hits,
                                            prefs.dark_mode,
                                            11.5,
                                        ))
                                        .selectable(true)
                                        .wrap(),
                                    );
                                });
                        }
                    }
                });
            ui.add_space(4.0);
        }
    }

    // Collect partner/other card metadata for edge management before mutating selected card
    let other_cards: Vec<(String, String, CardKind, String)> = wb
        .doc
        .cards
        .iter()
        .filter(|c| c.id != sel_id)
        .map(|c| (c.id.clone(), c.title.clone(), c.kind, c.sequence.clone()))
        .collect();
    let linked_partner_primer: Option<String> = wb
        .doc
        .edges
        .iter()
        .find_map(|e| {
            let other_id = if e.from_id == sel_id {
                Some(&e.to_id)
            } else if e.to_id == sel_id {
                Some(&e.from_id)
            } else {
                None
            }?;
            let c = wb.doc.card_by_id(other_id)?;
            if c.kind == CardKind::Primer && !sanitize_dna(&c.sequence).is_empty() {
                Some(sanitize_dna(&c.sequence))
            } else {
                None
            }
        });

    let mut delete_this_card = false;
    let mut duplicate_this_card = false;
    let mut extract_primer_fragment: Option<String> = None;
    let mut mark_dirty = false;

    {
        let card = wb.doc.card_by_id_mut(&sel_id).unwrap();

        ui.horizontal(|ui| {
            ui.heading(tr(zh, "Card Inspector", "卡片编辑与快捷操作"));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui
                    .button(egui::RichText::new("🗑").color(egui::Color32::from_rgb(205, 55, 50)))
                    .on_hover_text(tr(zh, "Delete card", "删除此卡片"))
                    .clicked()
                {
                    delete_this_card = true;
                }
                if ui
                    .button("⧉")
                    .on_hover_text(tr(zh, "Duplicate card", "复制卡片"))
                    .clicked()
                {
                    duplicate_this_card = true;
                }
            });
        });

        ui.horizontal(|ui| {
            ui.label(tr(zh, "Title:", "标题:"));
            if ui
                .add(egui::TextEdit::singleline(&mut card.title).desired_width(f32::INFINITY))
                .changed()
            {
                mark_dirty = true;
            }
        });

        ui.horizontal_wrapped(|ui| {
            ui.label(tr(zh, "Type:", "类型:"));
            for k in [CardKind::Sequence, CardKind::Primer, CardKind::Note] {
                if ui.selectable_value(&mut card.kind, k, k.label(zh)).changed() {
                    if k == CardKind::Primer && card.strand.is_none() {
                        card.strand = Some(PrimerStrand::Sense);
                    }
                    mark_dirty = true;
                }
            }
        });

        ui.horizontal_wrapped(|ui| {
            ui.label(tr(zh, "Color:", "色标:"));
            for &col_tag in CardColor::ALL {
                let sw = color_swatch(col_tag);
                let sel = card.color_tag == col_tag;
                let txt = if sel { "●" } else { "○" };
                if ui
                    .selectable_label(sel, egui::RichText::new(txt).color(sw).strong())
                    .on_hover_text(col_tag.as_str())
                    .clicked()
                {
                    card.color_tag = col_tag;
                    mark_dirty = true;
                }
            }
            if card.kind == CardKind::Primer {
                ui.separator();
                let mut is_rev = card.strand == Some(PrimerStrand::AntiSense);
                if ui
                    .selectable_value(&mut is_rev, false, "Sense")
                    .changed()
                    || ui
                        .selectable_value(&mut is_rev, true, "Anti-sense")
                        .changed()
                {
                    card.strand = Some(if is_rev {
                        PrimerStrand::AntiSense
                    } else {
                        PrimerStrand::Sense
                    });
                    mark_dirty = true;
                }
            }
        });

        ui.separator();

        // Sequence Editor (shown for Sequence/Primer, or optional for Note if non-empty)
        let show_seq_editor = card.kind != CardKind::Note || !card.sequence.is_empty();
        if show_seq_editor {
            ui.label(
                egui::RichText::new(tr(
                    zh,
                    "DNA / Primer Sequence (highlight any fragment for targeted quick actions):",
                    "DNA / 引物序列（鼠标划选任意片段即可针对选区执行快捷操作）：",
                ))
                .small()
                .strong(),
            );
            let seq_out = egui::TextEdit::multiline(&mut card.sequence)
                .desired_rows(if card.kind == CardKind::Sequence { 5 } else { 3 })
                .desired_width(f32::INFINITY)
                .font(egui::TextStyle::Monospace)
                .hint_text(tr(zh, "Paste 5'→3' DNA / primer sequence...", "粘贴 5'→3' DNA 或引物序列..."))
                .show(ui);
            if seq_out.response.changed() {
                mark_dirty = true;
            }
            if let Some(cr) = seq_out.cursor_range {
                let range = cr.as_sorted_char_range();
                let (a, b) = (range.start, range.end);
                if a < b {
                    wb.last_sel_field = ActiveTextField::Sequence;
                    wb.last_sel_range = Some((a, b));
                } else if seq_out.response.has_focus() && wb.last_sel_field == ActiveTextField::Sequence {
                    wb.last_sel_range = None;
                }
            }
        }

        // Determine active target sequence (highlighted fragment if any, else full card.sequence)
        let active_selection: Option<(ActiveTextField, usize, usize, String)> =
            wb.last_sel_range.and_then(|(a, b)| {
                let src_text = match wb.last_sel_field {
                    ActiveTextField::Sequence => &card.sequence,
                    ActiveTextField::Body => &card.body,
                };
                let frag = slice_char_range(src_text, a, b);
                if frag.is_empty() {
                    None
                } else {
                    Some((wb.last_sel_field, a, b, frag))
                }
            });

        let target_raw = active_selection
            .as_ref()
            .map(|(_, _, _, s)| s.as_str())
            .unwrap_or(card.sequence.as_str());
        let metrics: LiveOligoMetrics = compute_live_metrics(target_raw, prefs);

        // Live Thermodynamic & Composition HUD
        ui.group(|ui| {
            ui.horizontal(|ui| {
                let scope_lbl = if let Some((fld, a, b, _)) = &active_selection {
                    let fname = match fld {
                        ActiveTextField::Sequence => tr(zh, "Selected Seq", "已选序列片段"),
                        ActiveTextField::Body => tr(zh, "Selected Note", "已选便签片段"),
                    };
                    format!("{} [{}..{}]", fname, a + 1, b)
                } else {
                    tr(zh, "Full Card Sequence (Live)", "整条序列实时指标").to_string()
                };
                ui.label(egui::RichText::new(scope_lbl).small().strong());
                if active_selection.is_some() {
                    if ui
                        .small_button(tr(zh, "Clear Sel", "清除选区"))
                        .clicked()
                    {
                        wb.last_sel_range = None;
                    }
                }
            });

            if metrics.length == 0 {
                ui.label(
                    egui::RichText::new(tr(
                        zh,
                        "Enter a DNA sequence or highlight a DNA snippet to view Length, GC%, and Breslauer / SantaLucia Tm.",
                        "输入序列或划选 DNA 片段，立即显示 长度、GC%、Breslauer / SantaLucia Tm。",
                    ))
                    .small()
                    .color(egui::Color32::GRAY),
                );
            } else {
                let tm_s_text = metrics
                    .tm_santalucia
                    .map(|t| format!("{:.2} °C", t))
                    .unwrap_or_else(|| tr(zh, "N/A (IUPAC)", "N/A (含简并碱基)").to_string());
                egui::Grid::new("wb_live_metrics_grid")
                    .num_columns(2)
                    .spacing([12.0, 3.0])
                    .show(ui, |ui| {
                        ui.label(tr(zh, "Length / GC%:", "长度 / GC%:"));
                        ui.label(
                            egui::RichText::new(format!(
                                "{} bp  |  {:.1}%  (5' GC: {})",
                                metrics.length, metrics.gc_percent, metrics.gc_clamp_5p
                            ))
                            .monospace()
                            .strong(),
                        );
                        ui.end_row();

                        ui.label("Tm (Breslauer 1986):");
                        ui.label(
                            egui::RichText::new(format!("{:.2} °C", metrics.tm_breslauer))
                                .monospace()
                                .color(egui::Color32::from_rgb(35, 115, 225)),
                        );
                        ui.end_row();

                        ui.label("Tm (SantaLucia 1998):");
                        ui.label(
                            egui::RichText::new(tm_s_text)
                                .monospace()
                                .color(egui::Color32::from_rgb(30, 145, 85)),
                        );
                        ui.end_row();

                        if metrics.degeneracy > 1 {
                            ui.label(tr(zh, "Degeneracy:", "简并度:"));
                            ui.label(
                                egui::RichText::new(format!("{}x", metrics.degeneracy))
                                    .monospace()
                                    .color(egui::Color32::from_rgb(200, 120, 20)),
                            );
                            ui.end_row();
                        }
                    });
            }
        });

        // One-Click Sequence Quick Transforms
        ui.label(
            egui::RichText::new(tr(zh, "Quick Sequence Operations:", "一键序列操作（作用于选区或全序列）:"))
                .small()
                .strong(),
        );
        ui.horizontal_wrapped(|ui| {
            let apply_op = |card: &mut WhiteboardCard,
                            sel: &Option<(ActiveTextField, usize, usize, String)>,
                            op: SeqTransformOp,
                            dirty: &mut bool| {
                if let Some((fld, a, b, frag)) = sel {
                    let out = transform_dna_fragment(frag, op);
                    match fld {
                        ActiveTextField::Sequence => {
                            card.sequence = replace_char_range(&card.sequence, *a, *b, &out);
                        }
                        ActiveTextField::Body => {
                            card.body = replace_char_range(&card.body, *a, *b, &out);
                        }
                    }
                    *dirty = true;
                } else if !card.sequence.is_empty() {
                    card.sequence = transform_dna_fragment(&card.sequence, op);
                    *dirty = true;
                }
            };

            let has_dna = metrics.length > 0;
            if ui
                .add_enabled(has_dna, egui::Button::new(tr(zh, "⇄ RC", "⇄ 反向互补 (RC)")))
                .clicked()
            {
                apply_op(card, &active_selection, SeqTransformOp::ReverseComplement, &mut mark_dirty);
            }
            if ui
                .add_enabled(has_dna, egui::Button::new(tr(zh, "⇅ Comp", "⇅ 互补")))
                .clicked()
            {
                apply_op(card, &active_selection, SeqTransformOp::Complement, &mut mark_dirty);
            }
            if ui
                .add_enabled(has_dna, egui::Button::new(tr(zh, "◀ Rev", "◀ 反向")))
                .clicked()
            {
                apply_op(card, &active_selection, SeqTransformOp::Reverse, &mut mark_dirty);
            }
            if ui
                .add_enabled(has_dna, egui::Button::new(tr(zh, "Aa Clean", "Aa 大写清理")))
                .clicked()
            {
                apply_op(card, &active_selection, SeqTransformOp::UppercaseClean, &mut mark_dirty);
            }
            if ui
                .add_enabled(has_dna, egui::Button::new(tr(zh, "📋 Copy", "📋 复制")))
                .clicked()
            {
                actions.push(WhiteboardAction::CopyText(
                    metrics.clean_seq.clone(),
                    format!("Copied {} bp to clipboard.", metrics.length),
                ));
            }
            if active_selection.is_some() && has_dna {
                if ui
                    .button(tr(zh, "➕ Extract Primer Card", "➕ 提取选区为引物卡"))
                    .clicked()
                {
                    extract_primer_fragment = Some(metrics.clean_seq.clone());
                }
            }
        });

        ui.separator();

        // One-Click Send To primerMAN Core Engines
        ui.label(
            egui::RichText::new(tr(zh, "Send to primerMAN Modules:", "一键发送到 primerMAN 引擎:"))
                .small()
                .strong(),
        );
        let can_send = metrics.length >= 2;
        let inferred_strand = card.strand.unwrap_or_else(|| {
            let lower = card.title.to_ascii_lowercase();
            if lower.ends_with('r') || lower.contains("rev") || lower.contains("anti") {
                PrimerStrand::AntiSense
            } else {
                PrimerStrand::Sense
            }
        });
        ui.horizontal_wrapped(|ui| {
            if ui
                .add_enabled(
                    can_send,
                    egui::Button::new(tr(zh, "🎯 Primer Design", "🎯 引物设计")),
                )
                .on_hover_text(tr(
                    zh,
                    "Load primer into Primer Design / Edit Primer (or load >70 bp sequence as design template)",
                    "发送到「引物设计」（短序列载入引物分析/编辑；>70 bp 序列载入为设计模板）",
                ))
                .clicked()
            {
                let is_tmpl =
                    (card.kind == CardKind::Sequence && active_selection.is_none()) || metrics.length > 70;
                actions.push(WhiteboardAction::SendToPrimerDesign {
                    name: card.title.clone(),
                    seq: metrics.clean_seq.clone(),
                    strand: inferred_strand,
                    is_template: is_tmpl,
                });
            }

            if ui
                .add_enabled(
                    can_send,
                    egui::Button::new(tr(zh, "🧬 Zuker MFE 2D Fold", "🧬 Zuker MFE 二维折叠")),
                )
                .on_hover_text(tr(
                    zh,
                    "Open in Oligo Tools -> Zuker MFE 2D secondary structure folding review",
                    "发送到「引物工具 -> Zuker MFE 二维折叠」进行发夹/二级结构复核",
                ))
                .clicked()
            {
                actions.push(WhiteboardAction::SendToZukerFold {
                    name: card.title.clone(),
                    seq: metrics.clean_seq.clone(),
                    partner_seq: linked_partner_primer.clone(),
                });
            }

            if ui
                .add_enabled(
                    can_send,
                    egui::Button::new(tr(zh, "📋 Sequence Manager", "📋 序列管理")),
                )
                .clicked()
            {
                actions.push(WhiteboardAction::SendToSeqManager {
                    name: card.title.clone(),
                    desc: card.annotation.format_db_notes(&card.body),
                    seq: metrics.clean_seq.clone(),
                });
            }

            if ui
                .add_enabled(
                    can_send,
                    egui::Button::new(tr(zh, "🗄 Primer Database", "🗄 引物数据库")),
                )
                .clicked()
            {
                actions.push(WhiteboardAction::SendToPrimerDb {
                    name: card.title.clone(),
                    strand: inferred_strand,
                    seq: metrics.clean_seq.clone(),
                    notes: card.annotation.format_db_notes(&card.body),
                    jump_to_db: false,
                });
            }
        });

        ui.separator();

        // One-Click Primer Annotations (Purpose / Ta / Mutation Site)
        ui.label(
            egui::RichText::new(tr(
                zh,
                "Primer Annotations (saved as standard Markdown bullets):",
                "引物批注（同步写入标准 Markdown 列表）:",
            ))
            .small()
            .strong(),
        );

        ui.horizontal_wrapped(|ui| {
            ui.label(egui::RichText::new(tr(zh, "Quick Role:", "快捷用途:")).small());
            for preset in ["PCR-F", "PCR-R", "KO-1F", "Mut-F", "Seq-Verify"] {
                if ui.small_button(preset).clicked() {
                    card.annotation.purpose = preset.to_string();
                    if preset.ends_with("-R") {
                        card.strand = Some(PrimerStrand::AntiSense);
                    } else if preset.ends_with("-F") {
                        card.strand = Some(PrimerStrand::Sense);
                    }
                    mark_dirty = true;
                }
            }
        });

        egui::Grid::new("wb_annot_grid")
            .num_columns(2)
            .spacing([6.0, 4.0])
            .show(ui, |ui| {
                ui.label(tr(zh, "Purpose:", "用途:"));
                if ui
                    .add(
                        egui::TextEdit::singleline(&mut card.annotation.purpose)
                            .desired_width(235.0)
                            .hint_text(tr(zh, "e.g. Upstream flank 1F", "如: 上游同源臂 1F / 测序验证")),
                    )
                    .changed()
                {
                    mark_dirty = true;
                }
                ui.end_row();

                ui.label(tr(zh, "Ta (°C):", "退火温度:"));
                ui.horizontal(|ui| {
                    if ui
                        .add(
                            egui::TextEdit::singleline(&mut card.annotation.annealing_temp)
                                .desired_width(135.0)
                                .hint_text("e.g. 60.0 °C"),
                        )
                        .changed()
                    {
                        mark_dirty = true;
                    }
                    if let Some(ta) = metrics.suggested_ta_c() {
                        if ui
                            .small_button(format!("⚡ {:.1}°C", ta))
                            .on_hover_text(tr(
                                zh,
                                "Auto-fill recommended annealing temperature from live Tm",
                                "根据当前实时 Tm 一键填入建议退火温度",
                            ))
                            .clicked()
                        {
                            card.annotation.annealing_temp = format!("{:.1} °C", ta);
                            mark_dirty = true;
                        }
                    }
                });
                ui.end_row();

                ui.label(tr(zh, "Mutation:", "突变位点:"));
                ui.horizontal(|ui| {
                    if ui
                        .add(
                            egui::TextEdit::singleline(&mut card.annotation.mutation_note)
                                .desired_width(185.0)
                                .hint_text(tr(zh, "e.g. c.123G>A (p.R41Q)", "如: c.123G>A (Arg41Gln)")),
                        )
                        .changed()
                    {
                        mark_dirty = true;
                    }
                    if ui
                        .small_button("✎")
                        .on_hover_text(tr(
                            zh,
                            "Insert mutation annotation template",
                            "一键插入突变位点标注模板",
                        ))
                        .clicked()
                    {
                        if card.annotation.mutation_note.trim().is_empty() {
                            card.annotation.mutation_note = "c.123G>A (p.Arg41Gln)".to_string();
                            mark_dirty = true;
                        }
                    }
                });
                ui.end_row();
            });

        ui.add_space(4.0);
        ui.label(
            egui::RichText::new(tr(
                zh,
                "Markdown Notes (supports highlighting DNA snippets too):",
                "Markdown 批注正文（划选其中序列片段同样支持快捷计算与发送）:",
            ))
            .small()
            .strong(),
        );
        let body_out = egui::TextEdit::multiline(&mut card.body)
            .desired_rows(5)
            .desired_width(f32::INFINITY)
            .hint_text(tr(
                zh,
                "Write notes, observations, or [[Other Card]] links...",
                "输入实验记录、退火梯度或 [[其他卡片标题]] 链接...",
            ))
            .show(ui);
        if body_out.response.changed() {
            mark_dirty = true;
        }
        if let Some(cr) = body_out.cursor_range {
            let range = cr.as_sorted_char_range();
            let (a, b) = (range.start, range.end);
            if a < b {
                wb.last_sel_field = ActiveTextField::Body;
                wb.last_sel_range = Some((a, b));
            } else if body_out.response.has_focus() && wb.last_sel_field == ActiveTextField::Body {
                wb.last_sel_range = None;
            }
        }
    }
    if mark_dirty {
        wb.doc.dirty = true;
    }

    // Connected Edges Section
    ui.separator();
    ui.label(
        egui::RichText::new(tr(zh, "Card Connections:", "卡片连线管理:"))
            .small()
            .strong(),
    );
    let mut remove_edge_idx: Option<usize> = None;
    for (ei, edge) in wb.doc.edges.iter_mut().enumerate() {
        if edge.from_id != sel_id && edge.to_id != sel_id {
            continue;
        }
        let dir = if edge.from_id == sel_id {
            format!("→ {}", edge.to_id)
        } else {
            format!("← {}", edge.from_id)
        };
        ui.horizontal(|ui| {
            ui.label(egui::RichText::new(dir).monospace().small());
            if ui
                .add(
                    egui::TextEdit::singleline(&mut edge.label)
                        .desired_width(140.0)
                        .hint_text(tr(zh, "label", "标签")),
                )
                .changed()
            {
                wb.doc.dirty = true;
            }
            if ui.small_button("✕").clicked() {
                remove_edge_idx = Some(ei);
            }
        });
    }
    if let Some(ei) = remove_edge_idx {
        wb.doc.edges.remove(ei);
        wb.doc.dirty = true;
    }

    if !other_cards.is_empty() {
        let mut linked_target: Option<String> = None;
        ui.horizontal(|ui| {
            ui.label(egui::RichText::new(tr(zh, "Link to:", "连接到:")).small());
            egui::ComboBox::from_id_salt("wb_quick_link_combo")
                .selected_text(tr(zh, "Choose target...", "选择目标卡片..."))
                .show_ui(ui, |ui| {
                    for (oid, otitle, _, _) in &other_cards {
                        if ui.selectable_label(false, format!("{} ({})", otitle, oid)).clicked() {
                            let lbl = wb.new_edge_label.clone();
                            if wb.doc.add_edge(sel_id.clone(), oid.clone(), lbl) {
                                linked_target = Some(oid.clone());
                            }
                        }
                    }
                });
        });
        if let Some(tid) = linked_target {
            maybe_trigger_auto_pcr_summary(wb, &sel_id, &tid, prefs, actions);
        }
    }

    // Handle deferred card mutations
    if let Some(frag) = extract_primer_fragment {
        if let Some(src) = wb.doc.card_by_id(&sel_id).cloned() {
            let new_id = wb.doc.alloc_card_id();
            let mut pcard = WhiteboardCard::new(
                new_id.clone(),
                CardKind::Primer,
                format!("{}_primer", src.title),
                src.x + src.width + 45.0,
                src.y,
            );
            pcard.sequence = frag;
            pcard.annotation.purpose = format!("Extracted from {}", src.title);
            wb.doc.cards.push(pcard);
            wb.doc.add_edge(new_id.clone(), sel_id.clone(), "extracted".to_string());
            wb.selected_card_id = Some(new_id);
            wb.last_sel_range = None;
            actions.push(WhiteboardAction::Status(
                tr(
                    zh,
                    "Extracted selected fragment into a linked Primer card.",
                    "已将选中片段提取为新的引物卡片并建立连线。",
                )
                .to_string(),
                false,
            ));
        }
    }

    if duplicate_this_card {
        if let Some(mut copy) = wb.doc.card_by_id(&sel_id).cloned() {
            let new_id = wb.doc.alloc_card_id();
            copy.id = new_id.clone();
            copy.title = format!("{} (copy)", copy.title);
            copy.x += 32.0;
            copy.y += 32.0;
            wb.doc.cards.push(copy);
            wb.doc.dirty = true;
            wb.selected_card_id = Some(new_id);
        }
    }

    if delete_this_card {
        wb.doc.remove_card(&sel_id);
        wb.selected_card_id = wb.doc.cards.last().map(|c| c.id.clone());
        wb.clear_selection_memory();
    }
}

fn draw_raw_md_window(
    wb: &mut WhiteboardState,
    ctx: &egui::Context,
    zh: bool,
    actions: &mut Vec<WhiteboardAction>,
) {
    if !wb.show_raw_md_window {
        return;
    }
    let mut open = wb.show_raw_md_window;
    egui::Window::new(tr(
        zh,
        "Bidirectional Markdown (.md) Source",
        "双向同步 Markdown (.md) 源码",
    ))
    .open(&mut open)
    .default_size([620.0, 520.0])
    .show(ctx, |ui| {
        ui.horizontal_wrapped(|ui| {
            if ui
                .button(egui::RichText::new(tr(zh, "↻ Refresh from Canvas", "↻ 从画布刷新 .md")).strong())
                .clicked()
            {
                wb.raw_md_buffer = wb.doc.to_markdown();
            }
            if ui
                .button(egui::RichText::new(tr(zh, "⬅ Apply Markdown to Canvas", "⬅ 应用 .md 到画布")).strong())
                .clicked()
            {
                let old_path = wb.doc.file_path.clone();
                let mut parsed = WhiteboardDoc::from_markdown(&wb.raw_md_buffer);
                parsed.file_path = old_path;
                parsed.dirty = true;
                let count = parsed.cards.len();
                let first_id = parsed.cards.first().map(|c| c.id.clone());
                wb.doc = parsed;
                if wb
                    .selected_card_id
                    .as_deref()
                    .and_then(|id| wb.doc.card_by_id(id))
                    .is_none()
                {
                    wb.selected_card_id = first_id;
                }
                actions.push(WhiteboardAction::Status(
                    format!("Applied Markdown to whiteboard ({} cards).", count),
                    false,
                ));
            }
            if ui.button(tr(zh, "📋 Copy .md", "📋 复制 .md")).clicked() {
                actions.push(WhiteboardAction::CopyText(
                    wb.raw_md_buffer.clone(),
                    "Copied Markdown whiteboard text to clipboard.".to_string(),
                ));
            }
        });
        ui.separator();
        egui::ScrollArea::vertical()
            .id_salt("wb_raw_md_scroll")
            .show(ui, |ui| {
                ui.add(
                    egui::TextEdit::multiline(&mut wb.raw_md_buffer)
                        .desired_rows(26)
                        .desired_width(f32::INFINITY)
                        .font(egui::TextStyle::Monospace),
                );
            });
    });
    wb.show_raw_md_window = open;
}

// ---------------------------------------------------------------------------
// Cross-Module Action Execution
// ---------------------------------------------------------------------------

fn execute_action(app: &mut PrimerManApp, ctx: &egui::Context, action: WhiteboardAction, zh: bool) {
    match action {
        WhiteboardAction::OpenMd => {
            if let Some(res) = app.whiteboard.open_md_dialog() {
                match res {
                    Ok(msg) => app.set_status(msg, false),
                    Err(e) => app.set_status(e, true),
                }
            }
        }
        WhiteboardAction::SaveMd(save_as) => {
            if let Some(res) = app.whiteboard.save_md_dialog(save_as) {
                match res {
                    Ok(msg) => app.set_status(msg, false),
                    Err(e) => app.set_status(e, true),
                }
            }
        }
        WhiteboardAction::ImportActiveSeq => {
            if let Some(doc) = app.active_doc().cloned() {
                if let Some(dna) = doc.active_dna() {
                    match app.whiteboard.view_mode {
                        WhiteboardViewMode::Document => {
                            let rc = reverse_complement(&dna);
                            if !app.whiteboard.freeform_md.is_empty()
                                && !app.whiteboard.freeform_md.ends_with('\n')
                            {
                                app.whiteboard.freeform_md.push('\n');
                            }
                            app.whiteboard.freeform_md.push_str(&format!(
                                "\n### 序列：{}\n\n```dna\n{}\n# 5'->3' RC: {}\n```\n",
                                doc.name, dna, rc
                            ));
                            app.whiteboard.freeform_dirty = true;
                            app.set_status(
                                format!(
                                    "{} '{}' ({} bp)",
                                    tr(zh, "Inserted sequence into Markdown note:", "已将序列插入 Markdown 文档:"),
                                    doc.name,
                                    dna.len()
                                ),
                                false,
                            );
                        }
                        WhiteboardViewMode::Canvas => {
                            let id = app.whiteboard.doc.alloc_card_id();
                            let offset = (app.whiteboard.doc.cards.len() as f32 * 28.0) % 240.0;
                            let mut card = WhiteboardCard::new(
                                id.clone(),
                                CardKind::Sequence,
                                doc.name.clone(),
                                80.0 + offset,
                                80.0 + offset,
                            );
                            card.sequence = dna;
                            card.body = doc.header;
                            app.whiteboard.doc.cards.push(card);
                            app.whiteboard.doc.dirty = true;
                            app.whiteboard.selected_card_id = Some(id);
                            app.set_status(
                                format!("Imported '{}' into Whiteboard.", doc.name),
                                false,
                            );
                        }
                    }
                } else {
                    app.set_status(
                        tr(
                            zh,
                            "Active document is not DNA.",
                            "当前活动文档不是 DNA 序列。",
                        ),
                        true,
                    );
                }
            }
        }
        WhiteboardAction::ImportCurrentPair => {
            if let Some(pair) = app.current_pair.clone() {
                let tpl_name = app
                    .active_doc()
                    .map(|d| d.name.clone())
                    .unwrap_or_else(|| "Template".to_string());
                let (s_start, s_end) = pair.sense.template_span();
                let (a_start, a_end) = pair.antisense.template_span();
                let amplicon_seq: String = app
                    .active_doc()
                    .and_then(|d| d.active_dna())
                    .and_then(|dna| {
                        let lo = s_start.min(a_start);
                        let hi = s_end.max(a_end);
                        if lo <= hi && hi < dna.len() {
                            Some(dna[lo..=hi].to_string())
                        } else {
                            None
                        }
                    })
                    .unwrap_or_default();
                let effective_len = if pair.product_length > 0 {
                    pair.product_length
                } else {
                    amplicon_seq.len()
                };
                let amp_metrics = if !amplicon_seq.is_empty() {
                    Some(compute_live_metrics(&amplicon_seq, &app.prefs))
                } else {
                    None
                };
                let range_label = format!("{}..{}", pair.sense.seq_no, pair.antisense.seq_no);

                match app.whiteboard.view_mode {
                    WhiteboardViewMode::Document => {
                        let s_rc = reverse_complement(&pair.sense.sequence);
                        let a_rc = reverse_complement(&pair.antisense.sequence);
                        if !app.whiteboard.freeform_md.is_empty()
                            && !app.whiteboard.freeform_md.ends_with('\n')
                        {
                            app.whiteboard.freeform_md.push('\n');
                        }
                        let amp_gc_str = amp_metrics
                            .map(|m| format!(" | 产物 GC: {:.1}%", m.gc_percent))
                            .unwrap_or_default();
                        let amp_block = if !amplicon_seq.is_empty() {
                            if amplicon_seq.len() <= 4000 {
                                format!(
                                    "\n#### 扩增产物序列（{} bp | 模板: {} | 位置: {}）\n```dna\n{}\n```\n",
                                    effective_len, tpl_name, range_label, amplicon_seq
                                )
                            } else {
                                format!(
                                    "\n> **扩增产物摘要**: {} bp（序列较长，仅展示 5'/3' 末端各 30 bp：`{}...{}`）\n",
                                    effective_len,
                                    &amplicon_seq[..30],
                                    &amplicon_seq[amplicon_seq.len() - 30..]
                                )
                            }
                        } else {
                            String::new()
                        };
                        app.whiteboard.freeform_md.push_str(&format!(
                            "\n### 引物对记录 — 产物大小: {} bp（模板: {} | {}）\n\n\
                             > **PCR 产物大小**: **{} bp** | **退火温度 Ta**: {:.1} °C | **产物 Tm**: {:.1} °C{} | **评分**: {:.1}\n\n\
                             - 正向引物 Sense_{} ({} nt, Tm {:.1} °C): =={}==<!-- @note(yellow): Sense 引物 | 产物大小: {} bp ({}) | Ta {:.1} °C -->\n\
                             > **5'→3' 反向互补 (RC)**: `{}`\n\
                             - 反向引物 AntiSense_{} ({} nt, Tm {:.1} °C): =={}==<!-- @note(purple): Anti-sense 引物 | 产物大小: {} bp ({}) | Ta {:.1} °C -->\n\
                             > **5'→3' 反向互补 (RC)**: `{}`\n{}",
                            effective_len,
                            tpl_name,
                            range_label,
                            effective_len,
                            pair.ta_opt,
                            pair.product_tm,
                            amp_gc_str,
                            pair.pair_rating,
                            pair.sense.seq_no,
                            pair.sense.length,
                            pair.sense.tm,
                            pair.sense.sequence,
                            effective_len,
                            range_label,
                            pair.ta_opt,
                            s_rc,
                            pair.antisense.seq_no,
                            pair.antisense.length,
                            pair.antisense.tm,
                            pair.antisense.sequence,
                            effective_len,
                            range_label,
                            pair.ta_opt,
                            a_rc,
                            amp_block,
                        ));
                        app.whiteboard.freeform_dirty = true;
                        app.set_status(
                            format!(
                                "{} ({} bp, Ta {:.1} °C)",
                                tr(
                                    zh,
                                    "Inserted primer pair & product size into Markdown note",
                                    "已将当前引物对及产物大小插入 Markdown 文档"
                                ),
                                effective_len,
                                pair.ta_opt
                            ),
                            false,
                        );
                    }
                    WhiteboardViewMode::Canvas => {
                        let offset = (app.whiteboard.doc.cards.len() as f32 * 24.0) % 180.0;
                        let sid = app.whiteboard.doc.alloc_card_id();
                        let mut scard = WhiteboardCard::new(
                            sid.clone(),
                            CardKind::Primer,
                            format!("Sense_{} ({} bp)", pair.sense.seq_no, effective_len),
                            60.0 + offset,
                            60.0 + offset,
                        );
                        scard.strand = Some(PrimerStrand::Sense);
                        scard.sequence = pair.sense.sequence.clone();
                        scard.annotation.purpose = format!(
                            "Sense 引物 | 产物大小: {} bp ({})",
                            effective_len, range_label
                        );
                        scard.annotation.annealing_temp = format!("{:.1} °C", pair.ta_opt);
                        scard.body = format!(
                            "模板: {}\n产物大小: {} bp | 产物 Tm: {:.1} °C | 范围: {}",
                            tpl_name, effective_len, pair.product_tm, range_label
                        );
                        app.whiteboard.doc.cards.push(scard);

                        let aid = app.whiteboard.doc.alloc_card_id();
                        let mut acard = WhiteboardCard::new(
                            aid.clone(),
                            CardKind::Primer,
                            format!("AntiSense_{} ({} bp)", pair.antisense.seq_no, effective_len),
                            430.0 + offset,
                            60.0 + offset,
                        );
                        acard.strand = Some(PrimerStrand::AntiSense);
                        acard.color_tag = CardColor::Purple;
                        acard.sequence = pair.antisense.sequence.clone();
                        acard.annotation.purpose = format!(
                            "Anti-sense 引物 | 产物大小: {} bp ({})",
                            effective_len, range_label
                        );
                        acard.annotation.annealing_temp = format!("{:.1} °C", pair.ta_opt);
                        acard.body = format!(
                            "模板: {}\n产物大小: {} bp | 产物 Tm: {:.1} °C | 范围: {}",
                            tpl_name, effective_len, pair.product_tm, range_label
                        );
                        app.whiteboard.doc.cards.push(acard);

                        // Spawn 3rd linked Amplicon sequence card displaying extracted PCR product & live metrics
                        let ampid = app.whiteboard.doc.alloc_card_id();
                        let mut amp_card = WhiteboardCard::new(
                            ampid.clone(),
                            CardKind::Sequence,
                            format!("扩增产物 {} bp ({})", effective_len, tpl_name),
                            230.0 + offset,
                            330.0 + offset,
                        );
                        amp_card.color_tag = CardColor::Green;
                        amp_card.sequence = amplicon_seq.clone();
                        amp_card.annotation.purpose = format!(
                            "PCR Amplicon | 产物大小: {} bp ({})",
                            effective_len, range_label
                        );
                        amp_card.annotation.annealing_temp = format!("{:.1} °C", pair.ta_opt);
                        let gc_info = amp_metrics
                            .map(|m| format!(" | GC: {:.1}%", m.gc_percent))
                            .unwrap_or_default();
                        amp_card.body = format!(
                            "模板: {} ({})\n预期产物大小: {} bp | 产物 Tm: {:.1} °C{} | 退火温度 Ta: {:.1} °C\n引物对: Sense_{} + AntiSense_{}",
                            tpl_name,
                            range_label,
                            effective_len,
                            pair.product_tm,
                            gc_info,
                            pair.ta_opt,
                            pair.sense.seq_no,
                            pair.antisense.seq_no,
                        );
                        app.whiteboard.doc.cards.push(amp_card);

                        app.whiteboard.doc.add_edge(
                            sid.clone(),
                            aid.clone(),
                            format!("产物 {} bp | Ta {:.1}°C", effective_len, pair.ta_opt),
                        );
                        app.whiteboard.doc.add_edge(
                            sid.clone(),
                            ampid.clone(),
                            format!("5' 正向扩增 ({} bp)", effective_len),
                        );
                        app.whiteboard.doc.add_edge(
                            aid,
                            ampid,
                            format!("3' 反向扩增 ({} bp)", effective_len),
                        );
                        app.whiteboard.selected_card_id = Some(sid);
                        app.set_status(
                            format!(
                                "{} ({} bp, Ta {:.1} °C)",
                                tr(
                                    zh,
                                    "Imported primer pair + Amplicon card into Whiteboard",
                                    "已将引物对及扩增产物卡片导入白板并自动连线"
                                ),
                                effective_len,
                                pair.ta_opt
                            ),
                            false,
                        );
                    }
                }
            } else {
                app.set_status(
                    tr(
                        zh,
                        "No active primer pair to import.",
                        "当前引物设计模块暂无已选引物对。",
                    ),
                    true,
                );
            }
        }
        WhiteboardAction::SendToPrimerDesign {
            name,
            seq,
            strand,
            is_template,
        } => {
            if is_template {
                let doc = SequenceDocument::new_dna(
                    app.alloc_doc_id(),
                    name.clone(),
                    "Imported from Whiteboard (.md)".to_string(),
                    seq,
                );
                app.push_document(doc);
                app.active_tab = WorkspaceTab::Primer;
                app.set_status(
                    format!(
                        "{}: {}",
                        tr(zh, "Loaded template in Primer Design", "已载入模板到「引物设计」"),
                        name
                    ),
                    false,
                );
            } else {
                // Analyze primer against active DNA template (if available) and open in Primer Design + Edit Primer
                let mut trimmed = seq;
                if trimmed.len() > 70 {
                    trimmed.truncate(70);
                }
                let (template_dna, start_5p) = app
                    .active_doc()
                    .and_then(|d| d.active_dna().map(|s| (s, d.start_5p)))
                    .unwrap_or_else(|| (trimmed.clone(), 1));
                let pos_0based = find_next_binding_site(
                    &trimmed,
                    0,
                    strand,
                    &template_dna,
                    app.prefs.free_energy_temp_c,
                )
                .unwrap_or(0);
                let extras = app.extra_false_priming_templates();
                let pa = analyze_primer(
                    &trimmed,
                    strand,
                    pos_0based,
                    &template_dna,
                    start_5p,
                    &extras,
                    &app.prefs,
                );

                // Update active primer pair if one exists
                if let Some(existing) = app.current_pair.take() {
                    let updated = match strand {
                        PrimerStrand::Sense => {
                            analyze_primer_pair(pa.clone(), existing.antisense, &template_dna, &app.prefs)
                        }
                        PrimerStrand::AntiSense => {
                            analyze_primer_pair(existing.sense, pa.clone(), &template_dna, &app.prefs)
                        }
                    };
                    app.current_pair = Some(updated);
                }

                let orig_enz = Some(analyze_restriction_sites(&pa.sequence, 1, &app.enzymes));
                app.edit_primer = EditPrimerState {
                    open: true,
                    strand,
                    seq_text: pa.sequence.clone(),
                    pos_seq_no: pa.seq_no,
                    analysis: Some(pa),
                    enzyme_result: orig_enz.clone(),
                    orig_enzyme_result: orig_enz,
                    dirty: false,
                };
                app.active_tab = WorkspaceTab::Primer;
                app.set_status(
                    format!(
                        "{}: {}",
                        tr(zh, "Sent primer to Primer Design", "已发送引物到「引物设计」"),
                        name
                    ),
                    false,
                );
            }
        }
        WhiteboardAction::SendToZukerFold {
            name,
            seq,
            partner_seq,
        } => {
            app.oligo_tools.primer1 = seq.clone();
            if let Some(p2) = partner_seq {
                app.oligo_tools.primer2 = p2;
            }
            let mfe = fold_dna_mfe_zuker(&seq);
            let dg = mfe.min_dg_kcal;
            app.oligo_tools.mfe_result = Some(mfe);
            app.oligo_tools.tm_result = Some(calc_oligo_tm(&seq, &app.oligo_tools.tm_params));
            app.oligo_tools.two_primer_res = Some(two_primer_complementarity(
                &seq,
                &app.oligo_tools.primer2,
                app.prefs.free_energy_temp_c,
            ));
            app.oligo_tools.fold_zoom = 1.0;
            app.oligo_tools.fold_pan = egui::Vec2::ZERO;
            app.oligo_tools.fold_rotation_deg = 0.0;
            app.oligo_tools.fold_arc_mode = false;
            app.oligo_tools.sub_tab = OligoSubTab::SelfComp;
            app.active_tab = WorkspaceTab::OligoTools;
            app.set_status(
                format!(
                    "{} {} (Zuker MFE ΔG = {:.2} kcal/mol)",
                    tr(zh, "Loaded for 2D folding review:", "已载入 Zuker MFE 二维折叠复核:"),
                    name,
                    dg
                ),
                false,
            );
        }
        WhiteboardAction::SendToSeqManager { name, desc, seq } => {
            let len = seq.len();
            let doc = SequenceDocument::new_dna(app.alloc_doc_id(), name.clone(), desc, seq);
            app.push_document(doc);
            app.active_tab = WorkspaceTab::SequenceManager;
            app.set_status(
                format!(
                    "{} {} ({} bp)",
                    tr(zh, "Sent to Sequence Manager:", "已发送到「序列管理」:"),
                    name,
                    len
                ),
                false,
            );
        }
        WhiteboardAction::SendToPrimerDb {
            name,
            strand,
            seq,
            notes,
            jump_to_db,
        } => {
            let set = app.db_store.active_set_mut();
            let dup = set
                .primers
                .iter()
                .any(|p| p.name == name && p.sequence == seq);
            if !dup {
                set.primers.push(DatabasePrimer {
                    name: name.clone(),
                    strand,
                    seq_no: 0,
                    sequence: seq,
                    notes,
                    purification: "Desalted".to_string(),
                });
                let _ = app.db_store.save();
            }
            if jump_to_db {
                app.active_tab = WorkspaceTab::Database;
            }
            app.set_status(
                format!(
                    "{}: {}",
                    tr(zh, "Saved to Primer Database", "已保存到「引物数据库」"),
                    name
                ),
                false,
            );
        }
        WhiteboardAction::CopyText(txt, msg) => {
            ctx.copy_text(txt);
            app.set_status(msg, false);
        }
        WhiteboardAction::Status(msg, is_err) => {
            app.set_status(msg, is_err);
        }
    }
}

// ---------------------------------------------------------------------------
// Visual & Geometry Helpers
// ---------------------------------------------------------------------------

fn spawn_new_card(wb: &mut WhiteboardState, kind: CardKind, zh: bool) {
    let id = wb.doc.alloc_card_id();
    let idx = wb.doc.cards.len();
    let title = match kind {
        CardKind::Sequence => format!("{}_{}", tr(zh, "Sequence", "序列"), idx + 1),
        CardKind::Primer => format!("{}_{}", tr(zh, "Primer", "引物"), idx + 1),
        CardKind::Note => format!("{}_{}", tr(zh, "Note", "便签"), idx + 1),
    };
    let z = wb.doc.zoom.max(0.35);
    let x = (-wb.doc.pan[0] / z) + 60.0 + ((idx % 5) as f32) * 36.0;
    let y = (-wb.doc.pan[1] / z) + 60.0 + ((idx % 4) as f32) * 32.0;
    let card = WhiteboardCard::new(id.clone(), kind, title, x, y);
    wb.doc.cards.push(card);
    wb.doc.dirty = true;
    wb.selected_card_id = Some(id);
    wb.clear_selection_memory();
}

fn color_swatch(c: CardColor) -> egui::Color32 {
    match c {
        CardColor::Default => egui::Color32::from_rgb(120, 130, 145),
        CardColor::Blue => egui::Color32::from_rgb(45, 120, 225),
        CardColor::Green => egui::Color32::from_rgb(35, 155, 95),
        CardColor::Amber => egui::Color32::from_rgb(215, 145, 25),
        CardColor::Red => egui::Color32::from_rgb(210, 60, 55),
        CardColor::Purple => egui::Color32::from_rgb(145, 85, 215),
    }
}

fn card_palette(card: &WhiteboardCard, dark: bool) -> (egui::Color32, egui::Color32, egui::Color32) {
    let effective = match card.color_tag {
        CardColor::Default => match card.kind {
            CardKind::Sequence => CardColor::Green,
            CardKind::Primer => CardColor::Blue,
            CardKind::Note => CardColor::Amber,
        },
        other => other,
    };
    let accent = color_swatch(effective);
    let header_bg = if dark {
        match effective {
            CardColor::Blue => egui::Color32::from_rgb(30, 52, 86),
            CardColor::Green => egui::Color32::from_rgb(24, 62, 48),
            CardColor::Amber => egui::Color32::from_rgb(76, 56, 22),
            CardColor::Red => egui::Color32::from_rgb(80, 32, 34),
            CardColor::Purple => egui::Color32::from_rgb(56, 36, 82),
            CardColor::Default => egui::Color32::from_rgb(44, 50, 62),
        }
    } else {
        match effective {
            CardColor::Blue => egui::Color32::from_rgb(222, 236, 255),
            CardColor::Green => egui::Color32::from_rgb(218, 245, 232),
            CardColor::Amber => egui::Color32::from_rgb(255, 243, 210),
            CardColor::Red => egui::Color32::from_rgb(254, 226, 226),
            CardColor::Purple => egui::Color32::from_rgb(238, 226, 255),
            CardColor::Default => egui::Color32::from_rgb(232, 236, 242),
        }
    };
    let card_bg = if dark {
        egui::Color32::from_rgb(31, 35, 44)
    } else if card.kind == CardKind::Note && effective == CardColor::Amber {
        egui::Color32::from_rgb(255, 252, 240)
    } else {
        egui::Color32::WHITE
    };
    (accent, header_bg, card_bg)
}

fn best_bezier_anchors(
    src: egui::Rect,
    dst: egui::Rect,
) -> (egui::Pos2, egui::Pos2, egui::Pos2, egui::Pos2) {
    let sc = src.center();
    let dc = dst.center();
    let dx = dc.x - sc.x;
    let dy = dc.y - sc.y;

    if dx.abs() >= dy.abs() {
        if dx >= 0.0 {
            let p0 = egui::pos2(src.right(), sc.y);
            let p1 = egui::pos2(dst.left(), dc.y);
            let k = ((p1.x - p0.x).abs() * 0.45).clamp(32.0, 140.0);
            (p0, egui::pos2(p0.x + k, p0.y), egui::pos2(p1.x - k, p1.y), p1)
        } else {
            let p0 = egui::pos2(src.left(), sc.y);
            let p1 = egui::pos2(dst.right(), dc.y);
            let k = ((p1.x - p0.x).abs() * 0.45).clamp(32.0, 140.0);
            (p0, egui::pos2(p0.x - k, p0.y), egui::pos2(p1.x + k, p1.y), p1)
        }
    } else if dy >= 0.0 {
        let p0 = egui::pos2(sc.x, src.bottom());
        let p1 = egui::pos2(dc.x, dst.top());
        let k = ((p1.y - p0.y).abs() * 0.45).clamp(32.0, 140.0);
        (p0, egui::pos2(p0.x, p0.y + k), egui::pos2(p1.x, p1.y - k), p1)
    } else {
        let p0 = egui::pos2(sc.x, src.top());
        let p1 = egui::pos2(dc.x, dst.bottom());
        let k = ((p1.y - p0.y).abs() * 0.45).clamp(32.0, 140.0);
        (p0, egui::pos2(p0.x, p0.y - k), egui::pos2(p1.x, p1.y + k), p1)
    }
}

fn eval_cubic(p0: egui::Pos2, c0: egui::Pos2, c1: egui::Pos2, p1: egui::Pos2, t: f32) -> egui::Pos2 {
    let u = 1.0 - t;
    let uu = u * u;
    let tt = t * t;
    let uuu = uu * u;
    let ttt = tt * t;
    let x = uuu * p0.x + 3.0 * uu * t * c0.x + 3.0 * u * tt * c1.x + ttt * p1.x;
    let y = uuu * p0.y + 3.0 * uu * t * c0.y + 3.0 * u * tt * c1.y + ttt * p1.y;
    egui::pos2(x, y)
}

fn draw_bezier_arrow(
    painter: &egui::Painter,
    p0: egui::Pos2,
    c0: egui::Pos2,
    c1: egui::Pos2,
    p1: egui::Pos2,
    color: egui::Color32,
    stroke_w: f32,
) {
    let steps = 24usize;
    let pts: Vec<egui::Pos2> = (0..=steps)
        .map(|i| eval_cubic(p0, c0, c1, p1, i as f32 / steps as f32))
        .collect();
    painter.add(egui::Shape::line(pts.clone(), egui::Stroke::new(stroke_w, color)));

    if pts.len() >= 2 {
        let tip = pts[pts.len() - 1];
        let prev = pts[pts.len() - 2];
        let dir = (tip - prev).normalized();
        if dir.length_sq() > 0.001 {
            let perp = egui::vec2(-dir.y, dir.x);
            let head_len = 10.0_f32;
            let head_half_w = 5.0_f32;
            let base = tip - dir * head_len;
            let tri = vec![tip, base + perp * head_half_w, base - perp * head_half_w];
            painter.add(egui::Shape::convex_polygon(
                tri,
                color,
                egui::Stroke::NONE,
            ));
        }
    }
}

fn draw_canvas_seq_search_bar(
    wb: &mut WhiteboardState,
    ui: &mut egui::Ui,
    canvas_size: egui::Vec2,
    zh: bool,
) {
    let mut focus_card: Option<(String, f32, f32, f32, f32)> = None;
    ui.horizontal_wrapped(|ui| {
        ui.label(egui::RichText::new(tr(zh, "🔍 Seq Search:", "🔍 序列搜索:")).small().strong());
        if ui
            .add(
                egui::TextEdit::singleline(&mut wb.seq_search_query)
                    .desired_width(210.0)
                    .font(egui::TextStyle::Monospace)
                    .hint_text(tr(zh, "DNA/primer/IUPAC motif...", "输入 DNA / 引物 / IUPAC 基序...")),
            )
            .changed()
        {
            // Live search updates immediately
        }
        ui.label(egui::RichText::new(tr(zh, "MM≤", "错配≤")).small());
        ui.add(egui::DragValue::new(&mut wb.seq_search_max_mm).range(0..=3));
        ui.checkbox(&mut wb.seq_search_rc, tr(zh, "Incl. RC", "含反向互补"));
        ui.checkbox(
            &mut wb.seq_search_dim_nonmatches,
            tr(zh, "Highlight only", "淡化未命中"),
        );
        if !wb.seq_search_query.is_empty() && ui.small_button(tr(zh, "Clear", "清空")).clicked() {
            wb.seq_search_query.clear();
        }

        let clean_q = sanitize_dna(&wb.seq_search_query);
        if !clean_q.is_empty() {
            let matches = search_whiteboard_cards(
                &wb.doc,
                &clean_q,
                wb.seq_search_max_mm,
                wb.seq_search_rc,
            );
            let total_hits: usize = matches.iter().map(|m| m.hits.len()).sum();
            if matches.is_empty() {
                ui.colored_label(
                    egui::Color32::from_rgb(200, 65, 60),
                    tr(zh, "No matches", "未找到匹配"),
                );
            } else {
                ui.colored_label(
                    egui::Color32::from_rgb(35, 148, 88),
                    format!(
                        "{} {} / {} {}",
                        matches.len(),
                        tr(zh, "cards", "张卡片"),
                        total_hits,
                        tr(zh, "hits", "处命中"),
                    ),
                );
                egui::ScrollArea::horizontal()
                    .id_salt("wb_canvas_search_chips")
                    .max_width((ui.available_width() - 8.0).max(180.0))
                    .show(ui, |ui| {
                        ui.horizontal(|ui| {
                            for m in &matches {
                                let preview_pos = m
                                    .hits
                                    .iter()
                                    .take(2)
                                    .map(|h| {
                                        format!(
                                            "{}{}",
                                            if h.strand == PrimerStrand::Sense { "+" } else { "-" },
                                            h.start_1based
                                        )
                                    })
                                    .collect::<Vec<_>>()
                                    .join(",");
                                let chip_lbl = format!(
                                    "{} ({}·{})",
                                    truncate_chars(&m.card_title, 18),
                                    m.hits.len(),
                                    preview_pos
                                );
                                if ui
                                    .small_button(chip_lbl)
                                    .on_hover_text(tr(
                                        zh,
                                        "Click to select and center on this card",
                                        "点击选中并定位到该卡片",
                                    ))
                                    .clicked()
                                {
                                    if let Some(c) = wb.doc.card_by_id(&m.card_id) {
                                        focus_card = Some((c.id.clone(), c.x, c.y, c.width, c.height));
                                    }
                                }
                            }
                        });
                    });
            }
        }
    });

    if let Some((cid, x, y, w, h)) = focus_card {
        let z = wb.doc.zoom.clamp(0.35, 2.2);
        wb.doc.pan[0] = canvas_size.x * 0.5 - (x + w * 0.5) * z;
        wb.doc.pan[1] = canvas_size.y * 0.5 - (y + h * 0.5) * z;
        wb.selected_card_id = Some(cid);
    }
}

fn draw_doc_seq_search_bar(wb: &mut WhiteboardState, ui: &mut egui::Ui, zh: bool) {
    ui.horizontal_wrapped(|ui| {
        ui.label(egui::RichText::new(tr(zh, "🔍 Seq Search:", "🔍 序列搜索:")).small().strong());
        ui.add(
            egui::TextEdit::singleline(&mut wb.seq_search_query)
                .desired_width(210.0)
                .font(egui::TextStyle::Monospace)
                .hint_text(tr(zh, "DNA/primer/IUPAC motif...", "搜索 Markdown 内 DNA 块 / 序列...")),
        );
        ui.label(egui::RichText::new(tr(zh, "MM≤", "错配≤")).small());
        ui.add(egui::DragValue::new(&mut wb.seq_search_max_mm).range(0..=3));
        ui.checkbox(&mut wb.seq_search_rc, tr(zh, "Incl. RC", "含反向互补"));
        if !wb.seq_search_query.is_empty() && ui.small_button(tr(zh, "Clear", "清空")).clicked() {
            wb.seq_search_query.clear();
        }
        let clean_q = sanitize_dna(&wb.seq_search_query);
        if !clean_q.is_empty() {
            let matches = search_markdown_dna_blocks(
                &wb.freeform_md,
                &clean_q,
                wb.seq_search_max_mm,
                wb.seq_search_rc,
            );
            let total_hits: usize = matches.iter().map(|m| m.hits.len()).sum();
            if matches.is_empty() {
                ui.colored_label(
                    egui::Color32::from_rgb(200, 65, 60),
                    tr(zh, "No DNA block matches", "未找到匹配 DNA 块"),
                );
            } else {
                ui.colored_label(
                    egui::Color32::from_rgb(35, 148, 88),
                    format!(
                        "{} {} / {} {}",
                        matches.len(),
                        tr(zh, "blocks", "个序列块"),
                        total_hits,
                        tr(zh, "hits", "处命中"),
                    ),
                );
                for m in matches.iter().take(6) {
                    let pos_txt = m
                        .hits
                        .iter()
                        .take(3)
                        .map(|h| {
                            format!(
                                "{}{}..{}",
                                if h.strand == PrimerStrand::Sense { "+" } else { "-" },
                                h.start_1based,
                                h.end_1based
                            )
                        })
                        .collect::<Vec<_>>()
                        .join(", ");
                    ui.label(
                        egui::RichText::new(format!("[{}: {}]", m.label, pos_txt))
                            .monospace()
                            .small(),
                    );
                }
            }
        }
    });
}

fn truncate_chars(s: &str, max_chars: usize) -> String {
    let mut it = s.chars();
    let taken: String = it.by_ref().take(max_chars).collect();
    if it.next().is_some() {
        format!("{}…", taken)
    } else {
        taken
    }
}

// ---------------------------------------------------------------------------
// Freeform Markdown Document Mode (Normal .md Writing, Highlighting & RC Below)
// ---------------------------------------------------------------------------

enum DocEditOp {
    InsertRcByQuery { seq: String, include_comp: bool },
    RemoveAnnotation(usize),
    UpdatePrimerMapUi {
        block_index: usize,
        state: PrimerMapUiState,
    },
}

fn highlight_palette(
    c: HighlightColor,
    dark: bool,
) -> (egui::Color32, egui::Color32, egui::Color32) {
    // Returns (swatch_accent, bg_fill, fg_text)
    match c {
        HighlightColor::Yellow => (
            egui::Color32::from_rgb(228, 175, 28),
            if dark {
                egui::Color32::from_rgb(92, 74, 22)
            } else {
                egui::Color32::from_rgb(255, 243, 176)
            },
            if dark {
                egui::Color32::from_rgb(255, 246, 205)
            } else {
                egui::Color32::from_rgb(56, 42, 4)
            },
        ),
        HighlightColor::Green => (
            egui::Color32::from_rgb(46, 168, 102),
            if dark {
                egui::Color32::from_rgb(24, 78, 52)
            } else {
                egui::Color32::from_rgb(212, 247, 226)
            },
            if dark {
                egui::Color32::from_rgb(210, 250, 226)
            } else {
                egui::Color32::from_rgb(14, 62, 36)
            },
        ),
        HighlightColor::Blue => (
            egui::Color32::from_rgb(52, 132, 232),
            if dark {
                egui::Color32::from_rgb(26, 62, 104)
            } else {
                egui::Color32::from_rgb(214, 234, 255)
            },
            if dark {
                egui::Color32::from_rgb(216, 236, 255)
            } else {
                egui::Color32::from_rgb(16, 48, 92)
            },
        ),
        HighlightColor::Red => (
            egui::Color32::from_rgb(220, 74, 72),
            if dark {
                egui::Color32::from_rgb(98, 34, 36)
            } else {
                egui::Color32::from_rgb(255, 220, 220)
            },
            if dark {
                egui::Color32::from_rgb(255, 224, 224)
            } else {
                egui::Color32::from_rgb(98, 18, 18)
            },
        ),
        HighlightColor::Purple => (
            egui::Color32::from_rgb(154, 92, 224),
            if dark {
                egui::Color32::from_rgb(68, 38, 98)
            } else {
                egui::Color32::from_rgb(236, 220, 255)
            },
            if dark {
                egui::Color32::from_rgb(236, 222, 255)
            } else {
                egui::Color32::from_rgb(64, 22, 104)
            },
        ),
    }
}

fn build_highlighted_dna_job(
    seq: &str,
    hits: &[SeqSearchHit],
    dark: bool,
    font_size: f32,
) -> egui::text::LayoutJob {
    let mut job = egui::text::LayoutJob::default();
    let font = egui::FontId::monospace(font_size);
    let chars: Vec<char> = seq.chars().collect();
    let mut mask = vec![false; chars.len()];
    for h in hits {
        let s0 = h.start_1based.saturating_sub(1).min(chars.len());
        let e0 = h.end_1based.min(chars.len());
        for flag in &mut mask[s0..e0] {
            *flag = true;
        }
    }
    let hl_bg = if dark {
        egui::Color32::from_rgb(180, 118, 12)
    } else {
        egui::Color32::from_rgb(253, 224, 71)
    };
    let hl_fg = if dark {
        egui::Color32::WHITE
    } else {
        egui::Color32::from_rgb(15, 23, 42)
    };
    for (idx, &ch) in chars.iter().enumerate() {
        let is_hit = mask[idx];
        let color = if is_hit {
            hl_fg
        } else if ch.is_ascii_alphabetic() {
            base_color(ch.to_ascii_uppercase(), dark)
        } else if dark {
            egui::Color32::from_rgb(185, 195, 210)
        } else {
            egui::Color32::from_rgb(95, 105, 120)
        };
        let mut buf = [0u8; 4];
        let s = ch.encode_utf8(&mut buf);
        job.append(
            s,
            0.0,
            egui::TextFormat {
                font_id: font.clone(),
                color,
                background: if is_hit {
                    hl_bg
                } else {
                    egui::Color32::TRANSPARENT
                },
                ..Default::default()
            },
        );
    }
    job
}

fn build_colored_dna_job(seq: &str, dark: bool, font_size: f32) -> egui::text::LayoutJob {
    let mut job = egui::text::LayoutJob::default();
    let font = egui::FontId::monospace(font_size);
    for ch in seq.chars() {
        let color = if ch.is_ascii_alphabetic() {
            base_color(ch.to_ascii_uppercase(), dark)
        } else if dark {
            egui::Color32::from_rgb(185, 195, 210)
        } else {
            egui::Color32::from_rgb(95, 105, 120)
        };
        let mut buf = [0u8; 4];
        let s = ch.encode_utf8(&mut buf);
        job.append(
            s,
            0.0,
            egui::TextFormat {
                font_id: font.clone(),
                color,
                ..Default::default()
            },
        );
    }
    job
}

fn build_spans_layout_job(
    spans: &[InlineSpan],
    dark: bool,
    font_size: f32,
    bold_base: bool,
) -> egui::text::LayoutJob {
    let mut job = egui::text::LayoutJob::default();
    let base_fg = if dark {
        egui::Color32::from_rgb(228, 234, 244)
    } else {
        egui::Color32::from_rgb(32, 40, 52)
    };
    let code_bg = if dark {
        egui::Color32::from_rgb(44, 52, 66)
    } else {
        egui::Color32::from_rgb(236, 240, 246)
    };
    let code_fg = if dark {
        egui::Color32::from_rgb(138, 212, 255)
    } else {
        egui::Color32::from_rgb(20, 88, 152)
    };

    for sp in spans {
        match sp {
            InlineSpan::Plain(t) => {
                job.append(
                    t,
                    0.0,
                    egui::TextFormat {
                        font_id: egui::FontId::proportional(if bold_base {
                            font_size + 0.5
                        } else {
                            font_size
                        }),
                        color: base_fg,
                        ..Default::default()
                    },
                );
            }
            InlineSpan::Bold(t) => {
                job.append(
                    t,
                    0.0,
                    egui::TextFormat {
                        font_id: egui::FontId::proportional(font_size + 0.8),
                        color: if dark {
                            egui::Color32::WHITE
                        } else {
                            egui::Color32::from_rgb(16, 22, 32)
                        },
                        ..Default::default()
                    },
                );
            }
            InlineSpan::Italic(t) => {
                job.append(
                    t,
                    0.0,
                    egui::TextFormat {
                        font_id: egui::FontId::proportional(font_size),
                        color: if dark {
                            egui::Color32::from_rgb(186, 198, 218)
                        } else {
                            egui::Color32::from_rgb(76, 86, 102)
                        },
                        italics: true,
                        ..Default::default()
                    },
                );
            }
            InlineSpan::Code(t) => {
                job.append(
                    &format!(" {} ", t),
                    0.0,
                    egui::TextFormat {
                        font_id: egui::FontId::monospace((font_size - 1.0).max(11.0)),
                        color: code_fg,
                        background: code_bg,
                        ..Default::default()
                    },
                );
            }
            InlineSpan::Highlight {
                text,
                color,
                note,
                index,
            } => {
                let (accent, bg, fg) = highlight_palette(*color, dark);
                let is_dna = looks_like_dna_fragment(text);
                job.append(
                    &format!(" {} ", text),
                    0.0,
                    egui::TextFormat {
                        font_id: if is_dna {
                            egui::FontId::monospace((font_size - 0.5).max(11.5))
                        } else {
                            egui::FontId::proportional(font_size)
                        },
                        color: fg,
                        background: bg,
                        ..Default::default()
                    },
                );
                let badge = if let Some(n) = note {
                    format!(" [#{} {}] ", index, truncate_chars(n, 28))
                } else {
                    format!(" [#{}] ", index)
                };
                job.append(
                    &badge,
                    0.0,
                    egui::TextFormat {
                        font_id: egui::FontId::proportional((font_size - 2.5).max(10.0)),
                        color: accent,
                        ..Default::default()
                    },
                );
            }
        }
    }
    job
}

fn draw_freeform_document_mode(
    wb: &mut WhiteboardState,
    prefs: &crate::model::preferences::Preferences,
    ui: &mut egui::Ui,
    dark: bool,
    zh: bool,
    actions: &mut Vec<WhiteboardAction>,
) {
    // -----------------------------------------------------------------------
    // Secondary Bar: Highlight Color, Annotation Note, Reverse Complement Below & Quick Snippets
    // -----------------------------------------------------------------------
    ui.horizontal_wrapped(|ui| {
        ui.label(egui::RichText::new(tr(zh, "Highlight:", "加亮色:")).small().strong());
        for &hc in HighlightColor::ALL {
            let (accent, bg, fg) = highlight_palette(hc, dark);
            let selected = wb.active_highlight_color == hc;
            let btn = egui::Button::new(
                egui::RichText::new(format!("● {}", hc.label(zh)))
                    .small()
                    .color(if selected { fg } else { accent }),
            )
            .fill(if selected { bg } else { egui::Color32::TRANSPARENT })
            .stroke(egui::Stroke::new(
                if selected { 1.5_f32 } else { 1.0_f32 },
                accent,
            ));
            if ui.add(btn).clicked() {
                wb.active_highlight_color = hc;
            }
        }

        ui.add(
            egui::TextEdit::singleline(&mut wb.pending_note_text)
                .desired_width(185.0)
                .hint_text(tr(
                    zh,
                    "Annotation note (optional)...",
                    "批注说明（可选，如 Ta 58°C / 突变）...",
                )),
        );

        let has_sel = wb
            .freeform_sel_range
            .map(|(s, e)| s != e)
            .unwrap_or(false);
        let selected_dna_pkg = wb.freeform_sel_range.and_then(|(s, e)| {
            extract_selected_dna_for_manager(&wb.freeform_md, s, e, &wb.pending_note_text)
        });
        let has_dna_sel = selected_dna_pkg.is_some();

        if ui
            .add_enabled(
                has_sel,
                egui::Button::new(
                    egui::RichText::new(tr(zh, "🖍 Highlight & Note", "🖍 加亮批注")).strong(),
                ),
            )
            .on_hover_text(tr(
                zh,
                "Wrap selected Markdown text in ==text==<!-- @note(color): ... --> (Obsidian compatible)",
                "为选中的文本添加标准 Markdown 加亮批注 ==文本==<!-- @note(颜色): 说明 -->",
            ))
            .clicked()
        {
            if let Some((s, e)) = wb.freeform_sel_range {
                let updated = apply_highlight_annotation(
                    &wb.freeform_md,
                    s,
                    e,
                    wb.active_highlight_color,
                    &wb.pending_note_text,
                );
                if updated != wb.freeform_md {
                    wb.freeform_md = updated;
                    wb.freeform_dirty = true;
                    wb.pending_note_text.clear();
                    wb.freeform_sel_range = None;
                    actions.push(WhiteboardAction::Status(
                        tr(zh, "Applied highlight annotation.", "已添加加亮批注。").to_string(),
                        false,
                    ));
                }
            }
        }

        if ui
            .add_enabled(
                has_sel,
                egui::Button::new(tr(zh, "🧹 Unhighlight", "🧹 去加亮")),
            )
            .clicked()
        {
            if let Some((s, e)) = wb.freeform_sel_range {
                let updated = strip_highlight_in_range(&wb.freeform_md, s, e);
                if updated != wb.freeform_md {
                    wb.freeform_md = updated;
                    wb.freeform_dirty = true;
                    wb.freeform_sel_range = None;
                    actions.push(WhiteboardAction::Status(
                        tr(zh, "Removed highlight in selection.", "已移除选中区域的加亮标记。")
                            .to_string(),
                        false,
                    ));
                }
            }
        }

        ui.separator();

        if ui
            .add_enabled(
                has_sel,
                egui::Button::new(
                    egui::RichText::new(tr(zh, "🔁 RC Below ↓", "🔁 反向互补 ↓（下方插入）"))
                        .strong(),
                ),
            )
            .on_hover_text(tr(
                zh,
                "Compute 5'->3' reverse complement of selected DNA and insert directly below (keeps original sequence)",
                "计算选中序列的 5'→3' 反向互补并直接插入到原序列下方（保留原序列不覆盖）",
            ))
            .clicked()
        {
            if let Some((s, e)) = wb.freeform_sel_range {
                match insert_rc_below_range(&wb.freeform_md, s, e, false, prefs) {
                    Ok((updated, rc)) => {
                        wb.freeform_md = updated;
                        wb.freeform_dirty = true;
                        actions.push(WhiteboardAction::Status(
                            format!(
                                "{}: {} ({} bp)",
                                tr(zh, "Inserted RC below", "已在下方插入反向互补"),
                                truncate_chars(&rc, 28),
                                rc.len()
                            ),
                            false,
                        ));
                    }
                    Err(err) => actions.push(WhiteboardAction::Status(err, true)),
                }
            }
        }

        if ui
            .add_enabled(
                has_sel,
                egui::Button::new(tr(zh, "🧬 Comp+RC ↓", "🧬 互补+RC ↓")),
            )
            .on_hover_text(tr(
                zh,
                "Insert aligned 3'<-5' complement AND 5'->3' reverse complement directly below",
                "在原序列下方同时插入 3'←5' 互补链与 5'→3' 反向互补序列",
            ))
            .clicked()
        {
            if let Some((s, e)) = wb.freeform_sel_range {
                match insert_rc_below_range(&wb.freeform_md, s, e, true, prefs) {
                    Ok((updated, rc)) => {
                        wb.freeform_md = updated;
                        wb.freeform_dirty = true;
                        actions.push(WhiteboardAction::Status(
                            format!(
                                "{}: {} ({} bp)",
                                tr(
                                    zh,
                                    "Inserted Comp + RC below",
                                    "已在下方插入互补链与反向互补"
                                ),
                                truncate_chars(&rc, 24),
                                rc.len()
                            ),
                            false,
                        ));
                    }
                    Err(err) => actions.push(WhiteboardAction::Status(err, true)),
                }
            }
        }

        if ui
            .add_enabled(
                has_sel,
                egui::Button::new(tr(zh, "⇄ In-place RC", "⇄ 原地RC")),
            )
            .on_hover_text(tr(
                zh,
                "Replace selected DNA in place with its reverse complement",
                "将选中的 DNA 片段原地替换为反向互补序列",
            ))
            .clicked()
        {
            if let Some((s, e)) = wb.freeform_sel_range {
                let frag = slice_char_range(&wb.freeform_md, s, e);
                let rc = transform_dna_fragment(&frag, SeqTransformOp::ReverseComplement);
                if !rc.is_empty() {
                    wb.freeform_md = replace_char_range(&wb.freeform_md, s, e, &rc);
                    wb.freeform_dirty = true;
                    wb.freeform_sel_range = Some((s, s + rc.chars().count()));
                    actions.push(WhiteboardAction::Status(
                        tr(
                            zh,
                            "Replaced selection with Reverse Complement.",
                            "已将选中序列原地替换为反向互补。",
                        )
                        .to_string(),
                        false,
                    ));
                }
            }
        }

        if ui
            .add_enabled(
                has_dna_sel,
                egui::Button::new(
                    egui::RichText::new(tr(zh, "📁 Send to Seq Manager", "📁 发送到序列管理"))
                        .strong(),
                ),
            )
            .on_hover_text(tr(
                zh,
                "Send the selected DNA sequence directly to the Sequence Manager module (uses note input or nearest heading as name)",
                "将选中的 DNA 序列直接发送到「序列管理」模块（优先以批注栏文字或最近标题命名）",
            ))
            .clicked()
        {
            if let Some((name, seq, desc)) = selected_dna_pkg {
                actions.push(WhiteboardAction::SendToSeqManager { name, desc, seq });
            }
        }

        ui.separator();

        if ui.small_button("+ H2").clicked() {
            if !wb.freeform_md.is_empty() && !wb.freeform_md.ends_with('\n') {
                wb.freeform_md.push('\n');
            }
            wb.freeform_md.push_str("\n## 新章节\n\n");
            wb.freeform_dirty = true;
        }
        if ui
            .small_button(tr(zh, "+ DNA Block", "+ DNA块"))
            .clicked()
        {
            if !wb.freeform_md.is_empty() && !wb.freeform_md.ends_with('\n') {
                wb.freeform_md.push('\n');
            }
            wb.freeform_md
                .push_str("\n```dna\nATGAGCACTGAAAGCATGATCC\n```\n");
            wb.freeform_dirty = true;
        }
        if ui
            .small_button(tr(zh, "New Blank", "清空新建"))
            .clicked()
        {
            wb.freeform_md = "# 实验笔记\n\n".to_string();
            wb.freeform_path = None;
            wb.freeform_dirty = true;
            wb.freeform_sel_range = None;
            wb.active_annotation_index = None;
        }
        if ui.small_button(tr(zh, "Demo", "示例")).clicked() {
            wb.freeform_md = demo_freeform_markdown();
            wb.freeform_path = None;
            wb.freeform_dirty = false;
            wb.freeform_sel_range = None;
            wb.active_annotation_index = None;
        }
    });

    // File path & document stats strip
    ui.horizontal(|ui| {
        if let Some(p) = &wb.freeform_path {
            ui.label(
                egui::RichText::new(format!("📄 {}", p.display()))
                    .small()
                    .color(egui::Color32::GRAY),
            );
        } else {
            ui.label(
                egui::RichText::new(tr(
                    zh,
                    "📄 Unsaved freeform .md (pure Markdown, zero forced card metadata — Obsidian / VS Code compatible)",
                    "📄 未保存自由 Markdown 文档（纯文本 .md，不生成卡片注释，兼容 Obsidian / VS Code / 记事本）",
                ))
                .small()
                .color(egui::Color32::GRAY),
            );
        }
        ui.separator();
        let line_cnt = wb.freeform_md.lines().count();
        let ann_cnt = extract_annotations(&wb.freeform_md).len();
        ui.label(
            egui::RichText::new(format!(
                "{} {} · {} {}",
                line_cnt,
                tr(zh, "lines", "行"),
                ann_cnt,
                tr(zh, "highlights", "处批注"),
            ))
            .small()
            .color(egui::Color32::GRAY),
        );
    });

    ui.separator();

    draw_doc_seq_search_bar(wb, ui, zh);

    ui.separator();

    // -----------------------------------------------------------------------
    // Main Document Split Area: Editor | Rich Preview | Optional Annotations Drawer
    // -----------------------------------------------------------------------
    let total_avail = ui.available_size();
    let total_h = total_avail.y.max(360.0);
    let drawer_w = if wb.show_annotations_drawer && total_avail.x > 840.0 {
        265.0_f32
    } else {
        0.0
    };
    let main_w = (total_avail.x - drawer_w - if drawer_w > 0.0 { 10.0 } else { 0.0 }).max(320.0);

    let mut deferred_edits: Vec<DocEditOp> = Vec::new();

    ui.horizontal_top(|ui| {
        match wb.doc_layout {
            DocPaneLayout::EditOnly => {
                draw_freeform_editor(wb, prefs, ui, egui::vec2(main_w, total_h), dark, zh, actions);
            }
            DocPaneLayout::PreviewOnly => {
                draw_freeform_preview(
                    wb,
                    prefs,
                    ui,
                    egui::vec2(main_w, total_h),
                    dark,
                    zh,
                    actions,
                    &mut deferred_edits,
                );
            }
            DocPaneLayout::Split => {
                let editor_w = (main_w * 0.47).max(220.0);
                let preview_w = (main_w - editor_w - 10.0).max(220.0);
                draw_freeform_editor(
                    wb,
                    prefs,
                    ui,
                    egui::vec2(editor_w, total_h),
                    dark,
                    zh,
                    actions,
                );
                ui.separator();
                draw_freeform_preview(
                    wb,
                    prefs,
                    ui,
                    egui::vec2(preview_w, total_h),
                    dark,
                    zh,
                    actions,
                    &mut deferred_edits,
                );
            }
        }

        if drawer_w > 0.0 {
            ui.separator();
            draw_annotations_drawer(
                wb,
                prefs,
                ui,
                egui::vec2(drawer_w - 6.0, total_h),
                dark,
                zh,
                actions,
                &mut deferred_edits,
            );
        }
    });

    // Apply deferred Markdown edits cleanly outside preview/drawer borrows
    for edit in deferred_edits {
        match edit {
            DocEditOp::InsertRcByQuery { seq, include_comp } => {
                match insert_rc_below_query(&wb.freeform_md, &seq, include_comp, prefs) {
                    Ok((updated, rc)) => {
                        wb.freeform_md = updated;
                        wb.freeform_dirty = true;
                        actions.push(WhiteboardAction::Status(
                            format!(
                                "{}: {} ({} bp)",
                                tr(zh, "Inserted RC into .md below sequence", "已将反向互补写入 .md 序列下方"),
                                truncate_chars(&rc, 28),
                                rc.len()
                            ),
                            false,
                        ));
                    }
                    Err(e) => actions.push(WhiteboardAction::Status(e, true)),
                }
            }
            DocEditOp::UpdatePrimerMapUi { block_index, state } => {
                wb.primer_map_ui.insert(block_index, state);
            }
            DocEditOp::RemoveAnnotation(idx) => {
                let updated = remove_annotation_by_index(&wb.freeform_md, idx);
                if updated != wb.freeform_md {
                    wb.freeform_md = updated;
                    wb.freeform_dirty = true;
                    if wb.active_annotation_index == Some(idx) {
                        wb.active_annotation_index = None;
                    }
                    actions.push(WhiteboardAction::Status(
                        format!(
                            "{} #{}",
                            tr(zh, "Removed highlight annotation", "已移除加亮批注"),
                            idx
                        ),
                        false,
                    ));
                }
            }
        }
    }
}

fn draw_freeform_editor(
    wb: &mut WhiteboardState,
    prefs: &crate::model::preferences::Preferences,
    ui: &mut egui::Ui,
    size: egui::Vec2,
    dark: bool,
    zh: bool,
    actions: &mut Vec<WhiteboardAction>,
) {
    // Check if there is a remembered DNA selection to reserve space for the live RC footer
    let selected_text = wb
        .freeform_sel_range
        .filter(|(s, e)| s != e)
        .map(|(s, e)| slice_char_range(&wb.freeform_md, s, e))
        .unwrap_or_default();
    let sel_dna = sanitize_dna(&selected_text);
    let show_dna_footer = sel_dna.len() >= 2;
    let footer_h = if show_dna_footer {
        if wb.show_comp_strand_in_preview {
            148.0_f32
        } else {
            126.0_f32
        }
    } else if !selected_text.is_empty() {
        44.0_f32
    } else {
        26.0_f32
    };
    let editor_h = (size.y - footer_h - 10.0).max(160.0);

    ui.allocate_ui_with_layout(
        size,
        egui::Layout::top_down(egui::Align::LEFT),
        |ui| {
            ui.horizontal(|ui| {
                ui.label(
                    egui::RichText::new(tr(zh, "✏ Markdown Editor", "✏ Markdown 编辑器"))
                        .small()
                        .strong(),
                );
                ui.label(
                    egui::RichText::new(tr(
                        zh,
                        "(Select DNA/text to Highlight, Insert RC Below, or Send to Sequence Manager)",
                        "（拖选文字或序列可加亮批注、下方插入反向互补或直接发送到「序列管理」）",
                    ))
                    .small()
                    .color(egui::Color32::GRAY),
                );
            });

            let mut ctx_send_seq: Option<(String, String, String)> = None;
            let mut ctx_insert_rc = false;
            let mut ctx_highlight = false;
            let mut ctx_copy_rc: Option<String> = None;

            egui::ScrollArea::vertical()
                .id_salt("wb_freeform_editor_scroll")
                .max_height(editor_h)
                .auto_shrink([false, false])
                .show(ui, |ui| {
                    let output = egui::TextEdit::multiline(&mut wb.freeform_md)
                        .id(egui::Id::new("wb_freeform_md_editor"))
                        .font(egui::TextStyle::Monospace)
                        .desired_width(f32::INFINITY)
                        .desired_rows(26)
                        .lock_focus(true)
                        .show(ui);
                    if output.response.changed() {
                        wb.freeform_dirty = true;
                    }
                    if let Some(cr) = output.cursor_range {
                        let r = cr.as_sorted_char_range();
                        if r.start != r.end {
                            wb.freeform_sel_range = Some((r.start, r.end));
                        }
                    }

                    let sel_for_menu = wb.freeform_sel_range.and_then(|(s, e)| {
                        extract_selected_dna_for_manager(
                            &wb.freeform_md,
                            s,
                            e,
                            &wb.pending_note_text,
                        )
                    });
                    let has_any_sel = wb
                        .freeform_sel_range
                        .map(|(s, e)| s != e)
                        .unwrap_or(false);

                    output.response.context_menu(|ui| {
                        if let Some((name, seq, desc)) = sel_for_menu.clone() {
                            let rc_seq = reverse_complement(&seq);
                            if ui
                                .button(format!(
                                    "📁 {} ({} bp)",
                                    tr(
                                        zh,
                                        "Send Selected DNA to Sequence Manager",
                                        "发送选中序列到「序列管理」"
                                    ),
                                    seq.len()
                                ))
                                .clicked()
                            {
                                ctx_send_seq = Some((name.clone(), desc.clone(), seq.clone()));
                                ui.close_menu();
                            }
                            if ui
                                .button(format!(
                                    "📁 {} ({} bp)",
                                    tr(
                                        zh,
                                        "Send Reverse Complement (RC) to Sequence Manager",
                                        "发送反向互补 (RC) 到「序列管理」"
                                    ),
                                    rc_seq.len()
                                ))
                                .clicked()
                            {
                                ctx_send_seq = Some((
                                    format!("{}_RC", name),
                                    format!("{} [5'->3' Reverse Complement]", desc),
                                    rc_seq.clone(),
                                ));
                                ui.close_menu();
                            }
                            ui.separator();
                            if ui
                                .button(tr(
                                    zh,
                                    "🔁 Insert Reverse Complement Below",
                                    "🔁 在下方插入反向互补",
                                ))
                                .clicked()
                            {
                                ctx_insert_rc = true;
                                ui.close_menu();
                            }
                            if ui
                                .button(tr(zh, "📋 Copy 5'->3' RC", "📋 复制 5'→3' 反向互补"))
                                .clicked()
                            {
                                ctx_copy_rc = Some(rc_seq);
                                ui.close_menu();
                            }
                        } else {
                            ui.label(
                                egui::RichText::new(tr(
                                    zh,
                                    "Select a DNA sequence (≥2 bp) to send to Sequence Manager",
                                    "拖选一段 DNA 序列（≥2 bp）后可直接发送到「序列管理」",
                                ))
                                .small()
                                .color(egui::Color32::GRAY),
                            );
                        }
                        if has_any_sel {
                            ui.separator();
                            if ui
                                .button(tr(zh, "🖍 Highlight & Annotate", "🖍 加亮批注选中文本"))
                                .clicked()
                            {
                                ctx_highlight = true;
                                ui.close_menu();
                            }
                        }
                    });
                });

            if let Some((name, desc, seq)) = ctx_send_seq {
                actions.push(WhiteboardAction::SendToSeqManager { name, desc, seq });
            }
            if let Some(rc_str) = ctx_copy_rc {
                actions.push(WhiteboardAction::CopyText(
                    rc_str.clone(),
                    format!("Copied 5'->3' RC ({} bp).", rc_str.len()),
                ));
            }
            if ctx_insert_rc {
                if let Some((s, e)) = wb.freeform_sel_range {
                    if let Ok((updated, _)) = insert_rc_below_range(
                        &wb.freeform_md,
                        s,
                        e,
                        wb.show_comp_strand_in_preview,
                        prefs,
                    ) {
                        wb.freeform_md = updated;
                        wb.freeform_dirty = true;
                        actions.push(WhiteboardAction::Status(
                            tr(
                                zh,
                                "Inserted reverse complement below selected line.",
                                "已在选中序列下方插入反向互补。",
                            )
                            .to_string(),
                            false,
                        ));
                    }
                }
            }
            if ctx_highlight {
                if let Some((s, e)) = wb.freeform_sel_range {
                    let updated = apply_highlight_annotation(
                        &wb.freeform_md,
                        s,
                        e,
                        wb.active_highlight_color,
                        &wb.pending_note_text,
                    );
                    if updated != wb.freeform_md {
                        wb.freeform_md = updated;
                        wb.freeform_dirty = true;
                        wb.pending_note_text.clear();
                        wb.freeform_sel_range = None;
                        actions.push(WhiteboardAction::Status(
                            tr(zh, "Applied highlight annotation.", "已添加加亮批注。").to_string(),
                            false,
                        ));
                    }
                }
            }

            ui.add_space(4.0);

            // Live Selection DNA + Below-Sequence Reverse Complement Footer
            if show_dna_footer {
                let comp = complement_seq(&sel_dna);
                let rc = reverse_complement(&sel_dna);
                let m = compute_live_metrics(&sel_dna, prefs);
                let smart_pkg = wb.freeform_sel_range.and_then(|(s, e)| {
                    extract_selected_dna_for_manager(
                        &wb.freeform_md,
                        s,
                        e,
                        &wb.pending_note_text,
                    )
                });
                let bg = if dark {
                    egui::Color32::from_rgb(26, 36, 48)
                } else {
                    egui::Color32::from_rgb(238, 247, 255)
                };
                let border = if dark {
                    egui::Color32::from_rgb(56, 98, 146)
                } else {
                    egui::Color32::from_rgb(140, 185, 232)
                };
                egui::Frame::new()
                    .fill(bg)
                    .stroke(egui::Stroke::new(1.0_f32, border))
                    .corner_radius(egui::CornerRadius::same(6))
                    .inner_margin(egui::Margin::symmetric(8, 6))
                    .show(ui, |ui| {
                        ui.horizontal_wrapped(|ui| {
                            ui.label(
                                egui::RichText::new(format!(
                                    "🧬 {} ({} bp | GC {:.1}% | {})",
                                    tr(zh, "Selected DNA", "选中序列实时解析"),
                                    m.length,
                                    m.gc_percent,
                                    match m.tm_santalucia {
                                        Some(sl) => format!(
                                            "Tm B:{:.1}°C / SL:{:.1}°C",
                                            m.tm_breslauer, sl
                                        ),
                                        None => format!("Tm B:{:.1}°C", m.tm_breslauer),
                                    }
                                ))
                                .small()
                                .strong(),
                            );
                        });
                        // Original 5'->3'
                        ui.horizontal(|ui| {
                            ui.label(
                                egui::RichText::new("5'→3' 原序列:")
                                    .small()
                                    .monospace()
                                    .color(egui::Color32::GRAY),
                            );
                            ui.label(build_colored_dna_job(&truncate_chars(&sel_dna, 72), dark, 11.5));
                        });
                        // Optional 3'<-5' Comp directly below
                        if wb.show_comp_strand_in_preview {
                            ui.horizontal(|ui| {
                                ui.label(
                                    egui::RichText::new("3'←5' 互补链:")
                                        .small()
                                        .monospace()
                                        .color(egui::Color32::GRAY),
                                );
                                ui.label(build_colored_dna_job(&truncate_chars(&comp, 72), dark, 11.5));
                            });
                        }
                        // 5'->3' Reverse Complement directly below!
                        ui.horizontal(|ui| {
                            ui.label(
                                egui::RichText::new("5'→3' 反向互补:")
                                    .small()
                                    .strong()
                                    .monospace()
                                    .color(if dark {
                                        egui::Color32::from_rgb(108, 224, 188)
                                    } else {
                                        egui::Color32::from_rgb(12, 132, 98)
                                    }),
                            );
                            ui.label(build_colored_dna_job(&truncate_chars(&rc, 72), dark, 11.5));
                        });

                        ui.horizontal_wrapped(|ui| {
                            if ui
                                .small_button(tr(zh, "↓ Insert RC Below", "↓ 写入RC到下方"))
                                .clicked()
                            {
                                if let Some((s, e)) = wb.freeform_sel_range {
                                    if let Ok((updated, _)) = insert_rc_below_range(
                                        &wb.freeform_md,
                                        s,
                                        e,
                                        wb.show_comp_strand_in_preview,
                                        prefs,
                                    ) {
                                        wb.freeform_md = updated;
                                        wb.freeform_dirty = true;
                                        actions.push(WhiteboardAction::Status(
                                            tr(
                                                zh,
                                                "Inserted reverse complement below selected line.",
                                                "已在选中序列下方插入反向互补。",
                                            )
                                            .to_string(),
                                            false,
                                        ));
                                    }
                                }
                            }
                            if ui.small_button(tr(zh, "📋 Copy RC", "📋 复制RC")).clicked() {
                                actions.push(WhiteboardAction::CopyText(
                                    rc.clone(),
                                    format!("Copied 5'->3' RC ({} bp).", rc.len()),
                                ));
                            }
                            if ui
                                .small_button(tr(zh, "📁 Send to Seq Manager", "📁 发送到序列管理"))
                                .on_hover_text(tr(
                                    zh,
                                    "Send selected DNA directly into Sequence Manager",
                                    "将当前选中的 DNA 序列直接发送到「序列管理」模块",
                                ))
                                .clicked()
                            {
                                let (name, seq, desc) = smart_pkg.clone().unwrap_or_else(|| {
                                    (
                                        format!("MD_Selection_{}bp", sel_dna.len()),
                                        sel_dna.clone(),
                                        "Selected from Markdown Note".to_string(),
                                    )
                                });
                                actions.push(WhiteboardAction::SendToSeqManager { name, desc, seq });
                            }
                            if ui
                                .small_button(tr(zh, "📁 Send RC to Seq Mgr", "📁 发送RC到序列管理"))
                                .on_hover_text(tr(
                                    zh,
                                    "Send 5'->3' Reverse Complement of selected DNA directly into Sequence Manager",
                                    "将选中序列的 5'→3' 反向互补直接发送到「序列管理」模块",
                                ))
                                .clicked()
                            {
                                let (base_name, _, base_desc) =
                                    smart_pkg.clone().unwrap_or_else(|| {
                                        (
                                            format!("MD_Selection_{}bp", sel_dna.len()),
                                            sel_dna.clone(),
                                            "Selected from Markdown Note".to_string(),
                                        )
                                    });
                                actions.push(WhiteboardAction::SendToSeqManager {
                                    name: format!("{}_RC", base_name),
                                    desc: format!("{} [5'->3' Reverse Complement]", base_desc),
                                    seq: rc.clone(),
                                });
                            }
                            if ui
                                .small_button(tr(zh, "🎯 Primer Design", "🎯 引物设计"))
                                .clicked()
                            {
                                let name = smart_pkg
                                    .as_ref()
                                    .map(|(n, _, _)| n.clone())
                                    .unwrap_or_else(|| "MD_Selection".to_string());
                                actions.push(WhiteboardAction::SendToPrimerDesign {
                                    name,
                                    seq: sel_dna.clone(),
                                    strand: PrimerStrand::Sense,
                                    is_template: sel_dna.len() > 70,
                                });
                            }
                            if ui
                                .small_button(tr(zh, "🌀 Zuker Fold", "🌀 Zuker折叠"))
                                .clicked()
                            {
                                actions.push(WhiteboardAction::SendToZukerFold {
                                    name: "MD_Selection".to_string(),
                                    seq: sel_dna.clone(),
                                    partner_seq: Some(rc.clone()),
                                });
                            }
                            if ui
                                .small_button(tr(zh, "💾 Primer DB", "💾 存入引物库"))
                                .clicked()
                            {
                                let name = smart_pkg
                                    .as_ref()
                                    .map(|(n, _, _)| n.clone())
                                    .unwrap_or_else(|| format!("MD_Primer_{}bp", sel_dna.len()));
                                actions.push(WhiteboardAction::SendToPrimerDb {
                                    name,
                                    strand: PrimerStrand::Sense,
                                    seq: sel_dna.clone(),
                                    notes: "Saved from Markdown Note".to_string(),
                                    jump_to_db: false,
                                });
                            }
                        });
                    });
            } else if !selected_text.is_empty() {
                ui.horizontal(|ui| {
                    ui.label(
                        egui::RichText::new(format!(
                            "✂ {}: \"{}\"",
                            tr(zh, "Selected", "已选中"),
                            truncate_chars(selected_text.trim(), 48)
                        ))
                        .small()
                        .color(egui::Color32::GRAY),
                    );
                });
            } else {
                ui.label(
                    egui::RichText::new(tr(
                        zh,
                        "Tip: Drag-select text to Highlight/Annotate, or select any DNA segment to preview RC below or send directly to Sequence Manager.",
                        "提示：拖选任意文本可一键加亮批注；拖选任意 DNA 序列将在下方实时显示反向互补，并可一键发送到「序列管理」模块。",
                    ))
                    .small()
                    .color(egui::Color32::GRAY),
                );
            }
        },
    );
}

#[allow(clippy::too_many_arguments)]
fn draw_freeform_preview(
    wb: &WhiteboardState,
    prefs: &crate::model::preferences::Preferences,
    ui: &mut egui::Ui,
    size: egui::Vec2,
    dark: bool,
    zh: bool,
    actions: &mut Vec<WhiteboardAction>,
    deferred_edits: &mut Vec<DocEditOp>,
) {
    let blocks = parse_markdown_blocks(&wb.freeform_md);
    ui.allocate_ui_with_layout(
        size,
        egui::Layout::top_down(egui::Align::LEFT),
        |ui| {
            ui.horizontal(|ui| {
                ui.label(
                    egui::RichText::new(tr(
                        zh,
                        "👁 Rich Preview (Highlights & Below-Sequence RC)",
                        "👁 实时渲染预览（加亮批注 + 序列下方反向互补）",
                    ))
                    .small()
                    .strong(),
                );
            });

            let panel_bg = if dark {
                egui::Color32::from_rgb(24, 27, 34)
            } else {
                egui::Color32::from_rgb(252, 253, 255)
            };
            let panel_border = if dark {
                egui::Color32::from_rgb(52, 58, 72)
            } else {
                egui::Color32::from_rgb(218, 224, 234)
            };

            egui::Frame::new()
                .fill(panel_bg)
                .stroke(egui::Stroke::new(1.0_f32, panel_border))
                .corner_radius(egui::CornerRadius::same(6))
                .inner_margin(egui::Margin::symmetric(12, 10))
                .show(ui, |ui| {
                    egui::ScrollArea::vertical()
                        .id_salt("wb_freeform_preview_scroll")
                        .max_height((size.y - 34.0).max(160.0))
                        .auto_shrink([false, false])
                        .show(ui, |ui| {
                            for block in &blocks {
                                draw_md_block(
                                    ui,
                                    block,
                                    wb,
                                    prefs,
                                    dark,
                                    zh,
                                    actions,
                                    deferred_edits,
                                    0,
                                );
                            }
                        });
                });
        },
    );
}

#[allow(clippy::too_many_arguments)]
fn draw_md_block(
    ui: &mut egui::Ui,
    block: &MdBlock,
    wb: &WhiteboardState,
    prefs: &crate::model::preferences::Preferences,
    dark: bool,
    zh: bool,
    actions: &mut Vec<WhiteboardAction>,
    deferred_edits: &mut Vec<DocEditOp>,
    salt_depth: usize,
) {
    match block {
                                    MdBlock::Heading { level, spans } => {
                                        let sz = match level {
                                            1 => 21.0,
                                            2 => 17.5,
                                            3 => 15.0,
                                            _ => 13.5,
                                        };
                                        ui.add_space(if *level <= 2 { 6.0 } else { 3.0 });
                                        ui.label(build_spans_layout_job(spans, dark, sz, true));
                                        if *level == 1 {
                                            ui.separator();
                                        }
                                    }
                                    MdBlock::Paragraph {
                                        spans,
                                        standalone_dna,
                                    } => {
                                        ui.label(build_spans_layout_job(spans, dark, 13.5, false));
                                        if wb.show_rc_below_in_preview {
                                            if let Some((clean, comp, rc)) = standalone_dna {
                                                draw_dna_rc_card(
                                                    ui,
                                                    "DNA",
                                                    clean,
                                                    comp,
                                                    rc,
                                                    false,
                                                    wb.show_comp_strand_in_preview,
                                                    &wb.seq_search_query,
                                                    wb.seq_search_max_mm,
                                                    wb.seq_search_rc,
                                                    prefs,
                                                    dark,
                                                    zh,
                                                    actions,
                                                    deferred_edits,
                                                );
                                            } else {
                                                draw_inline_highlighted_dna_rc(
                                                    ui,
                                                    spans,
                                                    wb.show_comp_strand_in_preview,
                                                    prefs,
                                                    dark,
                                                    zh,
                                                    actions,
                                                    deferred_edits,
                                                );
                                            }
                                        }
                                        ui.add_space(4.0);
                                    }
                                    MdBlock::BulletItem {
                                        indent,
                                        ordered_prefix,
                                        spans,
                                    } => {
                                        ui.horizontal_wrapped(|ui| {
                                            ui.add_space((*indent as f32) * 14.0 + 6.0);
                                            let marker =
                                                ordered_prefix.as_deref().unwrap_or("•");
                                            ui.label(
                                                egui::RichText::new(marker)
                                                    .strong()
                                                    .color(egui::Color32::from_rgb(90, 140, 210)),
                                            );
                                            ui.label(build_spans_layout_job(
                                                spans, dark, 13.5, false,
                                            ));
                                        });
                                        if wb.show_rc_below_in_preview {
                                            draw_inline_highlighted_dna_rc(
                                                ui,
                                                spans,
                                                wb.show_comp_strand_in_preview,
                                                prefs,
                                                dark,
                                                zh,
                                                actions,
                                                deferred_edits,
                                            );
                                        }
                                        ui.add_space(2.0);
                                    }
                                    MdBlock::Blockquote {
                                        spans,
                                        is_rc_callout,
                                    } => {
                                        let (bg, border) = if *is_rc_callout {
                                            if dark {
                                                (
                                                    egui::Color32::from_rgb(20, 46, 44),
                                                    egui::Color32::from_rgb(46, 168, 138),
                                                )
                                            } else {
                                                (
                                                    egui::Color32::from_rgb(232, 250, 244),
                                                    egui::Color32::from_rgb(38, 162, 128),
                                                )
                                            }
                                        } else if dark {
                                            (
                                                egui::Color32::from_rgb(34, 38, 48),
                                                egui::Color32::from_rgb(90, 102, 126),
                                            )
                                        } else {
                                            (
                                                egui::Color32::from_rgb(242, 245, 250),
                                                egui::Color32::from_rgb(165, 178, 200),
                                            )
                                        };
                                        egui::Frame::new()
                                            .fill(bg)
                                            .stroke(egui::Stroke::new(1.0_f32, border))
                                            .corner_radius(egui::CornerRadius::same(5))
                                            .inner_margin(egui::Margin::symmetric(8, 5))
                                            .show(ui, |ui| {
                                                ui.label(build_spans_layout_job(
                                                    spans, dark, 12.5, false,
                                                ));
                                            });
                                        ui.add_space(3.0);
                                    }
                                    MdBlock::CodeBlock {
                                        lang,
                                        content,
                                        is_dna,
                                        ..
                                    } => {
                                        if *is_dna {
                                            let clean = extract_primary_dna_from_block(content);
                                            if !clean.is_empty() {
                                                let comp = complement_seq(&clean);
                                                let rc = reverse_complement(&clean);
                                                let has_saved_rc = content.contains("5'->3' RC")
                                                    || content.contains("反向互补");
                                                let tag = if lang.is_empty() {
                                                    "DNA"
                                                } else {
                                                    lang.as_str()
                                                };
                                                if wb.show_rc_below_in_preview {
                                                    draw_dna_rc_card(
                                                        ui,
                                                        tag,
                                                        &clean,
                                                        &comp,
                                                        &rc,
                                                        has_saved_rc,
                                                        wb.show_comp_strand_in_preview,
                                                        &wb.seq_search_query,
                                                        wb.seq_search_max_mm,
                                                        wb.seq_search_rc,
                                                        prefs,
                                                        dark,
                                                        zh,
                                                        actions,
                                                        deferred_edits,
                                                    );
                                                } else {
                                                    draw_plain_code_card(ui, tag, content, dark);
                                                }
                                            } else {
                                                draw_plain_code_card(ui, lang, content, dark);
                                            }
                                        } else {
                                            draw_plain_code_card(ui, lang, content, dark);
                                        }
                                        ui.add_space(4.0);
                                    }
                                    MdBlock::PrimerMap { block_index, spec } => {
                                        let map_ui = wb
                                            .primer_map_ui
                                            .get(block_index)
                                            .cloned()
                                            .unwrap_or_default();
                                        draw_primer_map_card(
                                            ui,
                                            *block_index,
                                            spec,
                                            map_ui,
                                            dark,
                                            zh,
                                            actions,
                                            deferred_edits,
                                        );
                                        ui.add_space(6.0);
                                    }
                                    MdBlock::Details {
                                        id_index,
                                        summary,
                                        default_open,
                                        body_blocks,
                                    } => {
                                        let det_bg = if dark {
                                            egui::Color32::from_rgb(28, 34, 46)
                                        } else {
                                            egui::Color32::from_rgb(245, 248, 252)
                                        };
                                        let det_border = if dark {
                                            egui::Color32::from_rgb(56, 68, 90)
                                        } else {
                                            egui::Color32::from_rgb(208, 218, 232)
                                        };
                                        egui::Frame::new()
                                            .fill(det_bg)
                                            .stroke(egui::Stroke::new(1.0_f32, det_border))
                                            .corner_radius(egui::CornerRadius::same(6))
                                            .inner_margin(egui::Margin::symmetric(8, 5))
                                            .show(ui, |ui| {
                                                egui::CollapsingHeader::new(
                                                    egui::RichText::new(summary)
                                                        .size(12.5)
                                                        .strong(),
                                                )
                                                .id_salt(("wb_md_details", salt_depth, *id_index))
                                                .default_open(*default_open)
                                                .show(ui, |ui| {
                                                    for child in body_blocks {
                                                        draw_md_block(
                                                            ui,
                                                            child,
                                                            wb,
                                                            prefs,
                                                            dark,
                                                            zh,
                                                            actions,
                                                            deferred_edits,
                                                            salt_depth + 1,
                                                        );
                                                    }
                                                });
                                            });
                                        ui.add_space(4.0);
                                    }
                                    MdBlock::Table {
                                        id_index,
                                        headers,
                                        rows,
                                    } => {
                                        egui::ScrollArea::horizontal()
                                            .id_salt(("wb_md_tbl_scroll", salt_depth, *id_index))
                                            .show(ui, |ui| {
                                                egui::Grid::new(("wb_md_tbl", salt_depth, *id_index))
                                                    .striped(true)
                                                    .spacing([12.0, 4.0])
                                                    .show(ui, |ui| {
                                                        for h in headers {
                                                            ui.label(
                                                                egui::RichText::new(h)
                                                                    .size(11.8)
                                                                    .strong(),
                                                            );
                                                        }
                                                        ui.end_row();
                                                        for row in rows {
                                                            for cell in row {
                                                                ui.label(
                                                                    egui::RichText::new(cell)
                                                                        .size(11.5)
                                                                        .monospace(),
                                                                );
                                                            }
                                                            ui.end_row();
                                                        }
                                                    });
                                            });
                                        ui.add_space(5.0);
                                    }
                                    MdBlock::HorizontalRule => {
                                        ui.add_space(3.0);
                                        ui.separator();
                                        ui.add_space(3.0);
                                    }
                                }
}

#[allow(clippy::too_many_arguments)]
fn draw_inline_highlighted_dna_rc(
    ui: &mut egui::Ui,
    spans: &[InlineSpan],
    show_comp: bool,
    prefs: &crate::model::preferences::Preferences,
    dark: bool,
    zh: bool,
    actions: &mut Vec<WhiteboardAction>,
    deferred_edits: &mut Vec<DocEditOp>,
) {
    for sp in spans {
        if let InlineSpan::Highlight {
            text,
            color,
            index,
            ..
        } = sp
        {
            if looks_like_dna_fragment(text) {
                let clean = sanitize_dna(text);
                if clean.len() >= 6 {
                    let comp = complement_seq(&clean);
                    let rc = reverse_complement(&clean);
                    let m = compute_live_metrics(&clean, prefs);
                    let (accent, _, _) = highlight_palette(*color, dark);
                    let bg = if dark {
                        egui::Color32::from_rgb(24, 34, 42)
                    } else {
                        egui::Color32::from_rgb(242, 250, 248)
                    };
                    ui.horizontal(|ui| {
                        ui.add_space(16.0);
                        egui::Frame::new()
                            .fill(bg)
                            .stroke(egui::Stroke::new(1.0_f32, accent))
                            .corner_radius(egui::CornerRadius::same(5))
                            .inner_margin(egui::Margin::symmetric(8, 4))
                            .show(ui, |ui| {
                                ui.vertical(|ui| {
                                    if show_comp {
                                        ui.horizontal_wrapped(|ui| {
                                            ui.label(
                                                egui::RichText::new(format!(
                                                    "[#{}] 3'←5' 互补:",
                                                    index
                                                ))
                                                .small()
                                                .monospace()
                                                .color(egui::Color32::GRAY),
                                            );
                                            ui.label(build_colored_dna_job(&comp, dark, 11.0));
                                        });
                                    }
                                    ui.horizontal_wrapped(|ui| {
                                        ui.label(
                                            egui::RichText::new(format!(
                                                "[#{}] 5'→3' RC:",
                                                index
                                            ))
                                            .small()
                                            .strong()
                                            .monospace()
                                            .color(if dark {
                                                egui::Color32::from_rgb(104, 224, 184)
                                            } else {
                                                egui::Color32::from_rgb(14, 134, 98)
                                            }),
                                        );
                                        ui.label(build_colored_dna_job(&rc, dark, 11.5));
                                        ui.label(
                                            egui::RichText::new(format!(
                                                "({} bp | GC {:.1}% | Tm B:{:.1}°C)",
                                                m.length, m.gc_percent, m.tm_breslauer
                                            ))
                                            .small()
                                            .color(egui::Color32::GRAY),
                                        );
                                        if ui
                                            .small_button(tr(zh, "↓ Write RC", "↓ 写入RC"))
                                            .clicked()
                                        {
                                            deferred_edits.push(DocEditOp::InsertRcByQuery {
                                                seq: text.clone(),
                                                include_comp: show_comp,
                                            });
                                        }
                                        if ui.small_button("📋").on_hover_text(tr(zh, "Copy RC", "复制RC")).clicked() {
                                            actions.push(WhiteboardAction::CopyText(
                                                rc.clone(),
                                                format!("Copied RC of highlight #{} ({} bp).", index, rc.len()),
                                            ));
                                        }
                                        if ui
                                            .small_button(tr(zh, "📁 Seq Mgr", "📁 发送到序列管理"))
                                            .on_hover_text(tr(
                                                zh,
                                                "Send highlighted DNA sequence directly to Sequence Manager",
                                                "将此加亮 DNA 序列直接发送到「序列管理」模块",
                                            ))
                                            .clicked()
                                        {
                                            actions.push(WhiteboardAction::SendToSeqManager {
                                                name: format!("MD_Highlight_{}_{}bp", index, clean.len()),
                                                desc: format!("Highlighted DNA #{} from Markdown Note ({} bp)", index, clean.len()),
                                                seq: clean.clone(),
                                            });
                                        }
                                    });
                                });
                            });
                    });
                }
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn draw_dna_rc_card(
    ui: &mut egui::Ui,
    tag: &str,
    clean: &str,
    comp: &str,
    rc: &str,
    has_saved_rc: bool,
    show_comp: bool,
    search_query: &str,
    search_max_mm: usize,
    search_rc: bool,
    prefs: &crate::model::preferences::Preferences,
    dark: bool,
    zh: bool,
    actions: &mut Vec<WhiteboardAction>,
    deferred_edits: &mut Vec<DocEditOp>,
) {
    let m = compute_live_metrics(clean, prefs);
    let clean_q = sanitize_dna(search_query);
    let search_hits = if !clean_q.is_empty() {
        search_dna_subsequence(clean, &clean_q, search_max_mm, search_rc)
    } else {
        Vec::new()
    };
    let bg = if dark {
        egui::Color32::from_rgb(26, 32, 42)
    } else {
        egui::Color32::from_rgb(244, 249, 255)
    };
    let border = if dark {
        egui::Color32::from_rgb(56, 92, 132)
    } else {
        egui::Color32::from_rgb(164, 198, 232)
    };
    let rc_bg = if dark {
        egui::Color32::from_rgb(20, 44, 42)
    } else {
        egui::Color32::from_rgb(232, 249, 242)
    };

    egui::Frame::new()
        .fill(bg)
        .stroke(egui::Stroke::new(1.0_f32, border))
        .corner_radius(egui::CornerRadius::same(7))
        .inner_margin(egui::Margin::symmetric(10, 7))
        .show(ui, |ui| {
            // Header with live metrics & quick action bridges
            ui.horizontal_wrapped(|ui| {
                ui.label(
                    egui::RichText::new(format!("🧬 {}", tag.to_ascii_uppercase()))
                        .small()
                        .strong()
                        .color(if dark {
                            egui::Color32::from_rgb(112, 186, 255)
                        } else {
                            egui::Color32::from_rgb(22, 92, 178)
                        }),
                );
                let tm_txt = match m.tm_santalucia {
                    Some(sl) => format!("Tm B:{:.1}°C / SL:{:.1}°C", m.tm_breslauer, sl),
                    None => format!("Tm B:{:.1}°C", m.tm_breslauer),
                };
                ui.label(
                    egui::RichText::new(format!(
                        "{} bp · GC {:.1}% · {}",
                        m.length, m.gc_percent, tm_txt
                    ))
                    .small()
                    .color(egui::Color32::GRAY),
                );
                if !search_hits.is_empty() {
                    ui.label(
                        egui::RichText::new(format!("🔍 {} 处命中", search_hits.len()))
                            .small()
                            .strong()
                            .color(egui::Color32::from_rgb(217, 119, 6)),
                    );
                }
                if has_saved_rc {
                    ui.label(
                        egui::RichText::new(tr(zh, "[RC saved]", "[已写入RC]"))
                            .small()
                            .color(egui::Color32::from_rgb(46, 168, 102)),
                    );
                }
                if ui
                    .small_button(tr(zh, "↓ Write RC to .md", "↓ 写入RC到.md"))
                    .clicked()
                {
                    deferred_edits.push(DocEditOp::InsertRcByQuery {
                        seq: clean.to_string(),
                        include_comp: show_comp,
                    });
                }
                if ui.small_button(tr(zh, "📋 Copy RC", "📋 复制RC")).clicked() {
                    actions.push(WhiteboardAction::CopyText(
                        rc.to_string(),
                        format!("Copied 5'->3' RC ({} bp).", rc.len()),
                    ));
                }
                if ui.small_button(tr(zh, "🎯 Primer", "🎯 引物")).clicked() {
                    actions.push(WhiteboardAction::SendToPrimerDesign {
                        name: format!("MD_{}_{}bp", tag, clean.len()),
                        seq: clean.to_string(),
                        strand: PrimerStrand::Sense,
                        is_template: clean.len() > 70,
                    });
                }
                if ui.small_button(tr(zh, "🌀 Fold", "🌀 折叠")).clicked() {
                    actions.push(WhiteboardAction::SendToZukerFold {
                        name: format!("MD_{}_{}bp", tag, clean.len()),
                        seq: clean.to_string(),
                        partner_seq: Some(rc.to_string()),
                    });
                }
                if ui
                    .small_button(tr(zh, "📁 Send to Seq Mgr", "📁 发送到序列管理"))
                    .on_hover_text(tr(
                        zh,
                        "Send this DNA block directly to Sequence Manager",
                        "将此 DNA 序列直接发送到「序列管理」模块",
                    ))
                    .clicked()
                {
                    actions.push(WhiteboardAction::SendToSeqManager {
                        name: format!("MD_{}_{}bp", tag, clean.len()),
                        desc: "Sent from Markdown Note".to_string(),
                        seq: clean.to_string(),
                    });
                }
                if ui.small_button(tr(zh, "💾 DB", "💾 入库")).clicked() {
                    actions.push(WhiteboardAction::SendToPrimerDb {
                        name: format!("MD_{}_{}bp", tag, clean.len()),
                        strand: PrimerStrand::Sense,
                        seq: clean.to_string(),
                        notes: "Saved from Markdown Note".to_string(),
                        jump_to_db: false,
                    });
                }
            });

            ui.add_space(3.0);

            // Original 5' -> 3' strand
            ui.horizontal_wrapped(|ui| {
                ui.label(
                    egui::RichText::new("5'→3' 原序列  ")
                        .small()
                        .monospace()
                        .color(egui::Color32::GRAY),
                );
                ui.label(if !search_hits.is_empty() {
                    build_highlighted_dna_job(clean, &search_hits, dark, 12.0)
                } else {
                    build_colored_dna_job(clean, dark, 12.0)
                });
            });

            // Below-sequence aligned 3' <- 5' complement + 5' -> 3' reverse complement
            egui::Frame::new()
                .fill(rc_bg)
                .corner_radius(egui::CornerRadius::same(5))
                .inner_margin(egui::Margin::symmetric(8, 5))
                .show(ui, |ui| {
                    if show_comp {
                        ui.horizontal_wrapped(|ui| {
                            ui.label(
                                egui::RichText::new("3'←5' 互补链  ")
                                    .small()
                                    .monospace()
                                    .color(egui::Color32::GRAY),
                            );
                            ui.label(build_colored_dna_job(comp, dark, 12.0));
                        });
                    }
                    ui.horizontal_wrapped(|ui| {
                        ui.label(
                            egui::RichText::new("5'→3' 反向互补")
                                .small()
                                .strong()
                                .monospace()
                                .color(if dark {
                                    egui::Color32::from_rgb(104, 224, 184)
                                } else {
                                    egui::Color32::from_rgb(12, 134, 96)
                                }),
                        );
                        ui.label(build_colored_dna_job(rc, dark, 12.0));
                    });
                });
        });
}

fn draw_plain_code_card(ui: &mut egui::Ui, lang: &str, content: &str, dark: bool) {
    let bg = if dark {
        egui::Color32::from_rgb(30, 34, 42)
    } else {
        egui::Color32::from_rgb(242, 244, 248)
    };
    let border = if dark {
        egui::Color32::from_rgb(56, 62, 74)
    } else {
        egui::Color32::from_rgb(212, 218, 228)
    };
    egui::Frame::new()
        .fill(bg)
        .stroke(egui::Stroke::new(1.0_f32, border))
        .corner_radius(egui::CornerRadius::same(6))
        .inner_margin(egui::Margin::symmetric(10, 6))
        .show(ui, |ui| {
            if !lang.is_empty() {
                ui.label(
                    egui::RichText::new(lang)
                        .small()
                        .monospace()
                        .color(egui::Color32::GRAY),
                );
            }
            ui.label(egui::RichText::new(content).monospace().size(12.0));
        });
}

pub enum PrimerMapEmbedAction {
    CopyText(String, String),
    SendToZukerFold {
        name: String,
        seq: String,
    },
    SendToSeqManager {
        name: String,
        desc: String,
        seq: String,
    },
}

pub fn render_primer_map_interactive(
    ui: &mut egui::Ui,
    id_salt: usize,
    spec: &crate::model::primer_map::PrimerMapSpec,
    map_ui: &mut PrimerMapUiState,
    dark: bool,
    zh: bool,
    out: &mut Vec<PrimerMapEmbedAction>,
) {
    let card_bg = if dark {
        egui::Color32::from_rgb(20, 26, 36)
    } else {
        egui::Color32::from_rgb(248, 250, 253)
    };
    let card_border = if dark {
        egui::Color32::from_rgb(56, 72, 96)
    } else {
        egui::Color32::from_rgb(203, 213, 225)
    };
    let canvas_bg = if dark {
        egui::Color32::from_rgb(14, 18, 26)
    } else {
        egui::Color32::WHITE
    };

    egui::Frame::new()
        .fill(card_bg)
        .stroke(egui::Stroke::new(1.0_f32, card_border))
        .corner_radius(egui::CornerRadius::same(8))
        .inner_margin(egui::Margin::symmetric(10, 8))
        .show(ui, |ui| {
            // Header row
            ui.horizontal_wrapped(|ui| {
                ui.label(
                    egui::RichText::new(format!("🗺 {}", spec.title))
                        .strong()
                        .size(13.0),
                );
                ui.label(
                    egui::RichText::new(format!(
                        "{}:{}..{} ({} bp)",
                        spec.chrom,
                        spec.start_1,
                        spec.end_1,
                        spec.span_bp()
                    ))
                    .monospace()
                    .small()
                    .color(if dark {
                        egui::Color32::from_rgb(147, 197, 253)
                    } else {
                        egui::Color32::from_rgb(29, 78, 216)
                    }),
                );
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui.small_button(tr(zh, "Reset", "重置")).clicked() {
                        map_ui.zoom = 1.0;
                        map_ui.pan_frac = 0.0;
                    }
                    if ui.small_button("+").clicked() {
                        map_ui.zoom = (map_ui.zoom * 1.35).clamp(1.0, 16.0);
                    }
                    ui.label(
                        egui::RichText::new(format!("{:.0}%", map_ui.zoom * 100.0))
                            .small()
                            .monospace(),
                    );
                    if ui.small_button("−").clicked() {
                        map_ui.zoom = (map_ui.zoom / 1.35).clamp(1.0, 16.0);
                        let max_pan = (1.0 - 1.0 / map_ui.zoom).max(0.0);
                        map_ui.pan_frac = map_ui.pan_frac.clamp(0.0, max_pan);
                    }
                });
            });

            // Quick clickable primer chips
            if !spec.primers.is_empty() {
                ui.horizontal_wrapped(|ui| {
                    ui.label(
                        egui::RichText::new(tr(zh, "Primers:", "点击查看引物:"))
                            .small()
                            .color(egui::Color32::GRAY),
                    );
                    for (pi, p) in spec.primers.iter().enumerate() {
                        let sel = map_ui.selected_primer == Some(pi);
                        let short = p.name.rsplit('_').next().unwrap_or(&p.name);
                        let lbl = format!("{} ({})", short, p.strand);
                        if ui
                            .selectable_label(sel, egui::RichText::new(lbl).small().monospace())
                            .on_hover_text(format!(
                                "{} | {}..{} | Tm {:.1}°C | GC {:.1}%",
                                p.name, p.start_1, p.end_1, p.tm_c, p.gc_pct
                            ))
                            .clicked()
                        {
                            map_ui.selected_primer = if sel { None } else { Some(pi) };
                            map_ui.selected_feature = None;
                            map_ui.selected_amplicon = None;
                        }
                    }
                });
            }

            // Interactive vector map canvas
            let canvas_h = 205.0_f32;
            let canvas_w = ui.available_width().max(260.0);
            let (rect, response) = ui.allocate_exact_size(
                egui::vec2(canvas_w, canvas_h),
                egui::Sense::click_and_drag(),
            );
            let painter = ui.painter_at(rect);
            painter.rect_filled(rect, egui::CornerRadius::same(6), canvas_bg);
            painter.rect_stroke(
                rect,
                egui::CornerRadius::same(6),
                egui::Stroke::new(1.0_f32, card_border),
                egui::StrokeKind::Inside,
            );

            // Zoom & pan
            if response.hovered() {
                let scroll = ui.input(|i| i.raw_scroll_delta.y);
                if scroll.abs() > 0.1 {
                    let factor = if scroll > 0.0 { 1.15 } else { 1.0 / 1.15 };
                    map_ui.zoom = (map_ui.zoom * factor).clamp(1.0, 16.0);
                }
            }
            if response.dragged() && map_ui.zoom > 1.01 {
                let span_frac = 1.0 / map_ui.zoom;
                map_ui.pan_frac = (map_ui.pan_frac - response.drag_delta().x / rect.width() * span_frac)
                    .clamp(0.0, (1.0 - span_frac).max(0.0));
            }
            let vis_frac = (1.0 / map_ui.zoom.max(1.0)).clamp(0.04, 1.0);
            let max_pan = (1.0 - vis_frac).max(0.0);
            map_ui.pan_frac = map_ui.pan_frac.clamp(0.0, max_pan);

            let pad_x = 18.0_f32;
            let plot_x0 = rect.left() + pad_x;
            let plot_w = (rect.width() - pad_x * 2.0).max(80.0);
            let total_span = spec.span_bp() as f64;
            let vis_start_bp = spec.start_1 as f64 + map_ui.pan_frac as f64 * total_span;
            let vis_span_bp = (vis_frac as f64 * total_span).max(10.0);
            let bp_to_x = |bp: usize| -> f32 {
                plot_x0 + (((bp as f64 - vis_start_bp) / vis_span_bp) as f32) * plot_w
            };

            let ruler_y = rect.top() + 24.0;
            let feat_y = rect.top() + 58.0;
            let primer_y0 = rect.top() + 104.0;
            let primer_y1 = rect.top() + 132.0;
            let amp_y0 = rect.top() + 162.0;

            let ruler_col = if dark {
                egui::Color32::from_rgb(120, 134, 156)
            } else {
                egui::Color32::from_rgb(100, 116, 139)
            };
            painter.line_segment(
                [egui::pos2(plot_x0, ruler_y), egui::pos2(plot_x0 + plot_w, ruler_y)],
                egui::Stroke::new(1.0_f32, ruler_col),
            );
            let n_ticks = 5usize;
            for ti in 0..=n_ticks {
                let frac = ti as f64 / n_ticks as f64;
                let bp = (vis_start_bp + frac * vis_span_bp).round() as usize;
                let tx = plot_x0 + (frac as f32) * plot_w;
                painter.line_segment(
                    [egui::pos2(tx, ruler_y - 4.0), egui::pos2(tx, ruler_y + 3.0)],
                    egui::Stroke::new(1.0_f32, ruler_col),
                );
                let align = if ti == 0 {
                    egui::Align2::LEFT_BOTTOM
                } else if ti == n_ticks {
                    egui::Align2::RIGHT_BOTTOM
                } else {
                    egui::Align2::CENTER_BOTTOM
                };
                painter.text(
                    egui::pos2(tx, ruler_y - 5.0),
                    align,
                    format!("{bp}"),
                    egui::FontId::monospace(10.0),
                    ruler_col,
                );
            }

            // Track baseline
            painter.line_segment(
                [egui::pos2(plot_x0, feat_y + 10.0), egui::pos2(plot_x0 + plot_w, feat_y + 10.0)],
                egui::Stroke::new(2.0_f32, if dark { egui::Color32::from_rgb(71, 85, 105) } else { egui::Color32::from_rgb(203, 213, 225) }),
            );

            let pointer_pos = ui.input(|i| i.pointer.hover_pos());
            let clicked_pos = if response.clicked() {
                response.interact_pointer_pos()
            } else {
                None
            };
            let mut hover_tip: Option<String> = None;

            // Features track
            for (fi, f) in spec.features.iter().enumerate() {
                let x0 = bp_to_x(f.start_1).max(plot_x0);
                let x1 = bp_to_x(f.end_1).min(plot_x0 + plot_w).max(x0 + 4.0);
                if x1 < plot_x0 || x0 > plot_x0 + plot_w {
                    continue;
                }
                let (fh, fy_off, default_col) = match f.kind.as_str() {
                    "exon" => (18.0, 1.0, egui::Color32::from_rgb(5, 150, 105)),
                    "gene" => (12.0, 4.0, egui::Color32::from_rgb(22, 163, 74)),
                    "flank_up" => (8.0, 22.0, egui::Color32::from_rgb(2, 132, 199)),
                    "flank_down" => (8.0, 22.0, egui::Color32::from_rgb(13, 148, 136)),
                    "neighbor" => (14.0, -16.0, egui::Color32::from_rgb(217, 119, 6)),
                    "mutation" => (22.0, -2.0, egui::Color32::from_rgb(220, 38, 38)),
                    _ => (16.0, 2.0, egui::Color32::from_rgb(79, 70, 229)),
                };
                let frect = egui::Rect::from_min_max(
                    egui::pos2(x0, feat_y + fy_off),
                    egui::pos2(x1, feat_y + fy_off + fh),
                );
                let sel = map_ui.selected_feature == Some(fi);
                painter.rect_filled(frect, egui::CornerRadius::same(3), default_col);
                if sel {
                    painter.rect_stroke(
                        frect.expand(1.5),
                        egui::CornerRadius::same(4),
                        egui::Stroke::new(2.0_f32, egui::Color32::from_rgb(56, 189, 248)),
                        egui::StrokeKind::Outside,
                    );
                }
                if frect.width() >= 38.0 {
                    painter.text(
                        frect.center(),
                        egui::Align2::CENTER_CENTER,
                        &f.name,
                        egui::FontId::proportional(9.5),
                        egui::Color32::WHITE,
                    );
                }
                if let Some(pp) = pointer_pos {
                    if frect.contains(pp) {
                        hover_tip = Some(format!(
                            "{} [{}]\n{}..{} ({} bp, {})\n{}",
                            f.name,
                            f.kind,
                            f.start_1,
                            f.end_1,
                            f.end_1.saturating_sub(f.start_1) + 1,
                            f.strand,
                            f.note
                        ));
                    }
                }
                if let Some(cp) = clicked_pos {
                    if frect.contains(cp) {
                        map_ui.selected_feature = Some(fi);
                        map_ui.selected_primer = None;
                        map_ui.selected_amplicon = None;
                    }
                }
            }

            // Primers track (staggered 2 lanes)
            for (pi, p) in spec.primers.iter().enumerate() {
                let x0 = bp_to_x(p.start_1).max(plot_x0);
                let x1 = bp_to_x(p.end_1).min(plot_x0 + plot_w);
                let (lx, rx) = if x1 - x0 < 18.0 {
                    let mid = (x0 + x1) * 0.5;
                    ((mid - 9.0).max(plot_x0), (mid + 9.0).min(plot_x0 + plot_w))
                } else {
                    (x0, x1)
                };
                if rx < plot_x0 || lx > plot_x0 + plot_w {
                    continue;
                }
                let py = if pi % 2 == 0 { primer_y0 } else { primer_y1 };
                let col = if p.strand == '+' {
                    egui::Color32::from_rgb(37, 99, 235)
                } else {
                    egui::Color32::from_rgb(234, 88, 12)
                };
                let prect = egui::Rect::from_min_max(
                    egui::pos2(lx, py - 7.0),
                    egui::pos2(rx, py + 7.0),
                );
                let sel = map_ui.selected_primer == Some(pi);
                let tip_y = py;
                let (head_pts, body_rect) = if p.strand == '+' {
                    (
                        vec![
                            egui::pos2(rx, tip_y),
                            egui::pos2((rx - 7.0).max(lx), py - 6.0),
                            egui::pos2((rx - 7.0).max(lx), py + 6.0),
                        ],
                        egui::Rect::from_min_max(
                            egui::pos2(lx, py - 3.5),
                            egui::pos2((rx - 6.0).max(lx + 2.0), py + 3.5),
                        ),
                    )
                } else {
                    (
                        vec![
                            egui::pos2(lx, tip_y),
                            egui::pos2((lx + 7.0).min(rx), py - 6.0),
                            egui::pos2((lx + 7.0).min(rx), py + 6.0),
                        ],
                        egui::Rect::from_min_max(
                            egui::pos2((lx + 6.0).min(rx - 2.0), py - 3.5),
                            egui::pos2(rx, py + 3.5),
                        ),
                    )
                };
                painter.rect_filled(body_rect, egui::CornerRadius::same(2), col);
                painter.add(egui::Shape::convex_polygon(head_pts, col, egui::Stroke::NONE));
                if p.tail.is_some() {
                    let tail_rect = if p.strand == '+' {
                        egui::Rect::from_min_max(
                            egui::pos2((lx - 8.0).max(plot_x0), py - 3.0),
                            egui::pos2(lx, py + 3.0),
                        )
                    } else {
                        egui::Rect::from_min_max(
                            egui::pos2(rx, py - 3.0),
                            egui::pos2((rx + 8.0).min(plot_x0 + plot_w), py + 3.0),
                        )
                    };
                    painter.rect_filled(
                        tail_rect,
                        egui::CornerRadius::same(2),
                        egui::Color32::from_rgb(147, 51, 234),
                    );
                }
                if sel {
                    painter.rect_stroke(
                        prect.expand(2.0),
                        egui::CornerRadius::same(4),
                        egui::Stroke::new(2.0_f32, egui::Color32::from_rgb(250, 204, 21)),
                        egui::StrokeKind::Outside,
                    );
                }
                let short = p.name.rsplit('_').next().unwrap_or(&p.name);
                painter.text(
                    egui::pos2((lx + rx) * 0.5, py - 10.0),
                    egui::Align2::CENTER_BOTTOM,
                    short,
                    egui::FontId::monospace(9.5),
                    if dark { egui::Color32::from_rgb(226, 232, 240) } else { egui::Color32::from_rgb(30, 41, 59) },
                );

                let hit_rect = prect.expand2(egui::vec2(4.0, 5.0));
                if let Some(pp) = pointer_pos {
                    if hit_rect.contains(pp) {
                        hover_tip = Some(format!(
                            "{} ({})\n{}..{} | {} nt | Tm {:.1}°C | GC {:.1}%{}",
                            p.name,
                            p.strand,
                            p.start_1,
                            p.end_1,
                            p.seq_full.len(),
                            p.tm_c,
                            p.gc_pct,
                            if p.tail.is_some() { "\n(includes 5' tail)" } else { "" }
                        ));
                    }
                }
                if let Some(cp) = clicked_pos {
                    if hit_rect.contains(cp) {
                        map_ui.selected_primer = Some(pi);
                        map_ui.selected_feature = None;
                        map_ui.selected_amplicon = None;
                    }
                }
            }

            // Amplicons track
            for (ai, amp) in spec.amplicons.iter().take(4).enumerate() {
                let x0 = bp_to_x(amp.start_1).max(plot_x0);
                let x1 = bp_to_x(amp.end_1).min(plot_x0 + plot_w);
                if x1 - x0 < 6.0 {
                    continue;
                }
                let ay = amp_y0 + (ai as f32) * 11.0;
                if ay > rect.bottom() - 4.0 {
                    break;
                }
                let sel = map_ui.selected_amplicon == Some(ai);
                let acol = if sel {
                    egui::Color32::from_rgb(14, 165, 233)
                } else if dark {
                    egui::Color32::from_rgb(100, 116, 139)
                } else {
                    egui::Color32::from_rgb(71, 85, 105)
                };
                painter.line_segment(
                    [egui::pos2(x0, ay), egui::pos2(x1, ay)],
                    egui::Stroke::new(if sel { 2.4_f32 } else { 1.4_f32 }, acol),
                );
                painter.line_segment(
                    [egui::pos2(x0, ay - 3.0), egui::pos2(x0, ay + 3.0)],
                    egui::Stroke::new(1.4_f32, acol),
                );
                painter.line_segment(
                    [egui::pos2(x1, ay - 3.0), egui::pos2(x1, ay + 3.0)],
                    egui::Stroke::new(1.4_f32, acol),
                );
                painter.text(
                    egui::pos2((x0 + x1) * 0.5, ay - 2.0),
                    egui::Align2::CENTER_BOTTOM,
                    format!("{} · {} bp", amp.label, amp.length_bp),
                    egui::FontId::proportional(9.0),
                    acol,
                );
                let arect = egui::Rect::from_min_max(
                    egui::pos2(x0, ay - 6.0),
                    egui::pos2(x1, ay + 5.0),
                );
                if let Some(cp) = clicked_pos {
                    if arect.contains(cp) {
                        map_ui.selected_amplicon = Some(ai);
                        map_ui.selected_primer = None;
                        map_ui.selected_feature = None;
                    }
                }
            }

            if let Some(tip) = hover_tip {
                egui::show_tooltip_at_pointer(
                    ui.ctx(),
                    ui.layer_id(),
                    egui::Id::new(("pmap_tip", id_salt)),
                    |ui| {
                        ui.label(egui::RichText::new(tip).small().monospace());
                    },
                );
            }

            // Expanded sequence detail panel right inside the interactive map card
            if let Some(pi) = map_ui.selected_primer {
                if let Some(p) = spec.primers.get(pi) {
                    ui.add_space(6.0);
                    egui::Frame::new()
                        .fill(canvas_bg)
                        .stroke(egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(59, 130, 246)))
                        .corner_radius(egui::CornerRadius::same(6))
                        .inner_margin(egui::Margin::symmetric(10, 8))
                        .show(ui, |ui| {
                            ui.horizontal_wrapped(|ui| {
                                ui.label(egui::RichText::new(&p.name).strong().size(12.5));
                                ui.label(
                                    egui::RichText::new(format!(
                                        "{} | {}..{} | {} nt | Tm {:.1}°C | GC {:.1}% | HP {:.2} / HD {:.2}",
                                        p.strand, p.start_1, p.end_1, p.seq_full.len(), p.tm_c, p.gc_pct, p.hp_dg, p.hd_dg
                                    ))
                                    .small()
                                    .monospace(),
                                );
                                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                    if ui.small_button("✕").clicked() {
                                        map_ui.selected_primer = None;
                                    }
                                });
                            });
                            if !p.note.is_empty() {
                                ui.label(egui::RichText::new(&p.note).small().color(egui::Color32::GRAY));
                            }
                            // Colored 5'->3' sequence with distinct purple tail highlight
                            let tail_len = p.tail.as_ref().map(|t| t.len()).unwrap_or(0);
                            let mut job = egui::text::LayoutJob::default();
                            for (idx, ch) in p.seq_full.chars().enumerate() {
                                let col = if idx < tail_len {
                                    if dark { egui::Color32::from_rgb(216, 180, 254) } else { egui::Color32::from_rgb(126, 34, 206) }
                                } else {
                                    crate::ui::base_color(ch, dark)
                                };
                                job.append(
                                    &ch.to_string(),
                                    0.0,
                                    egui::TextFormat {
                                        font_id: egui::FontId::monospace(12.5),
                                        color: col,
                                        background: if idx < tail_len {
                                            if dark { egui::Color32::from_rgb(59, 30, 88) } else { egui::Color32::from_rgb(243, 232, 255) }
                                        } else {
                                            egui::Color32::TRANSPARENT
                                        },
                                        ..Default::default()
                                    },
                                );
                            }
                            ui.label(job);
                            if tail_len > 0 {
                                ui.label(
                                    egui::RichText::new(tr(
                                        zh,
                                        "Purple highlight = 5' adapter/overlap tail",
                                        "紫色底色 = 5' 接头 / 同源臂尾",
                                    ))
                                    .small()
                                    .color(egui::Color32::from_rgb(147, 51, 234)),
                                );
                            }
                            ui.horizontal_wrapped(|ui| {
                                if ui.small_button(tr(zh, "📋 Copy Full", "📋 复制完整序列")).clicked() {
                                    out.push(PrimerMapEmbedAction::CopyText(
                                        p.seq_full.clone(),
                                        format!("Copied {}", p.name),
                                    ));
                                }
                                if tail_len > 0 && ui.small_button(tr(zh, "📋 Copy Core", "📋 复制特异区")).clicked() {
                                    out.push(PrimerMapEmbedAction::CopyText(
                                        p.seq_core.clone(),
                                        format!("Copied {} core", p.name),
                                    ));
                                }
                                if ui.small_button(tr(zh, "📋 Copy RC", "📋 复制反向互补")).clicked() {
                                    let rc = crate::model::iupac::reverse_complement(&p.seq_full);
                                    out.push(PrimerMapEmbedAction::CopyText(
                                        rc,
                                        format!("Copied RC({})", p.name),
                                    ));
                                }
                                if ui.small_button(tr(zh, "🧪 → 2D Fold", "🧪 2D 折叠复核")).clicked() {
                                    out.push(PrimerMapEmbedAction::SendToZukerFold {
                                        name: p.name.clone(),
                                        seq: p.seq_full.clone(),
                                    });
                                }
                                if ui.small_button(tr(zh, "🧬 → Seq Manager", "🧬 送入序列管理")).clicked() {
                                    out.push(PrimerMapEmbedAction::SendToSeqManager {
                                        name: p.name.clone(),
                                        desc: format!("From interactive MD map ({}..{})", p.start_1, p.end_1),
                                        seq: p.seq_full.clone(),
                                    });
                                }
                            });
                        });
                }
            } else if let Some((title, s1, e1, note)) = map_ui
                .selected_feature
                .and_then(|fi| spec.features.get(fi))
                .map(|f| (format!("{} [{}]", f.name, f.kind), f.start_1, f.end_1, f.note.clone()))
                .or_else(|| {
                    map_ui
                        .selected_amplicon
                        .and_then(|ai| spec.amplicons.get(ai))
                        .map(|a| (format!("{} ({} bp)", a.label, a.length_bp), a.start_1, a.end_1, a.note.clone()))
                })
            {
                ui.add_space(6.0);
                egui::Frame::new()
                    .fill(canvas_bg)
                    .stroke(egui::Stroke::new(1.0_f32, egui::Color32::from_rgb(16, 185, 129)))
                    .corner_radius(egui::CornerRadius::same(6))
                    .inner_margin(egui::Margin::symmetric(10, 8))
                    .show(ui, |ui| {
                        ui.horizontal_wrapped(|ui| {
                            ui.label(egui::RichText::new(&title).strong().size(12.5));
                            ui.label(
                                egui::RichText::new(format!("{}..{} ({} bp)", s1, e1, e1.saturating_sub(s1) + 1))
                                    .small()
                                    .monospace(),
                            );
                            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                                if ui.small_button("✕").clicked() {
                                    map_ui.selected_feature = None;
                                    map_ui.selected_amplicon = None;
                                }
                            });
                        });
                        if !note.is_empty() {
                            ui.label(egui::RichText::new(&note).small().color(egui::Color32::GRAY));
                        }
                        if let Some(sub) = spec.slice_ref_1based(s1, e1) {
                            let shown_len = sub.len().min(2400);
                            let mut job = egui::text::LayoutJob::default();
                            for (i, ch) in sub[..shown_len].chars().enumerate() {
                                if i > 0 && i % 60 == 0 {
                                    job.append("\n", 0.0, egui::TextFormat::default());
                                }
                                let abs_bp = s1 + i;
                                let hit_primer = spec
                                    .primers
                                    .iter()
                                    .any(|pr| abs_bp >= pr.start_1 && abs_bp <= pr.end_1);
                                job.append(
                                    &ch.to_string(),
                                    0.0,
                                    egui::TextFormat {
                                        font_id: egui::FontId::monospace(11.5),
                                        color: crate::ui::base_color(ch, dark),
                                        background: if hit_primer {
                                            if dark { egui::Color32::from_rgb(92, 68, 16) } else { egui::Color32::from_rgb(254, 240, 138) }
                                        } else {
                                            egui::Color32::TRANSPARENT
                                        },
                                        ..Default::default()
                                    },
                                );
                            }
                            egui::ScrollArea::vertical()
                                .id_salt(("pmap_seq_scroll", id_salt))
                                .max_height(130.0)
                                .show(ui, |ui| {
                                    ui.label(job);
                                });
                            if sub.len() > shown_len {
                                ui.label(
                                    egui::RichText::new(format!("... (+{} bp truncated in preview)", sub.len() - shown_len))
                                        .small()
                                        .color(egui::Color32::GRAY),
                                );
                            }
                            ui.label(
                                egui::RichText::new(tr(
                                    zh,
                                    "Yellow highlight = primer binding site(s) overlapping this region",
                                    "黄色底色 = 落在该区间内的引物结合位点",
                                ))
                                .small()
                                .color(egui::Color32::from_rgb(180, 120, 10)),
                            );
                            ui.horizontal_wrapped(|ui| {
                                if ui.small_button(tr(zh, "📋 Copy Seq", "📋 复制序列")).clicked() {
                                    out.push(PrimerMapEmbedAction::CopyText(
                                        sub.clone(),
                                        format!("Copied {} ({} bp)", title, sub.len()),
                                    ));
                                }
                                if ui.small_button(tr(zh, "📋 Copy RC", "📋 复制反向互补")).clicked() {
                                    let rc = crate::model::iupac::reverse_complement(&sub);
                                    out.push(PrimerMapEmbedAction::CopyText(
                                        rc,
                                        format!("Copied RC({})", title),
                                    ));
                                }
                                if ui.small_button(tr(zh, "🧬 → Seq Manager", "🧬 送入序列管理")).clicked() {
                                    out.push(PrimerMapEmbedAction::SendToSeqManager {
                                        name: title.clone(),
                                        desc: format!("From interactive MD map {}..{}", s1, e1),
                                        seq: sub,
                                    });
                                }
                            });
                        } else {
                            ui.label(
                                egui::RichText::new(tr(
                                    zh,
                                    "No embedded reference sequence for this feature.",
                                    "该图谱块未内嵌此区间的参考序列。",
                                ))
                                .small()
                                .color(egui::Color32::GRAY),
                            );
                        }
                    });
            }
        });
}

#[allow(clippy::too_many_arguments)]
fn draw_primer_map_card(
    ui: &mut egui::Ui,
    block_index: usize,
    spec: &crate::model::primer_map::PrimerMapSpec,
    mut map_ui: PrimerMapUiState,
    dark: bool,
    zh: bool,
    actions: &mut Vec<WhiteboardAction>,
    deferred_edits: &mut Vec<DocEditOp>,
) {
    let orig_ui = map_ui.clone();
    let mut embed_actions = Vec::new();
    render_primer_map_interactive(ui, block_index, spec, &mut map_ui, dark, zh, &mut embed_actions);
    for ea in embed_actions {
        match ea {
            PrimerMapEmbedAction::CopyText(text, toast) => {
                actions.push(WhiteboardAction::CopyText(text, toast));
            }
            PrimerMapEmbedAction::SendToZukerFold { name, seq } => {
                actions.push(WhiteboardAction::SendToZukerFold {
                    name,
                    seq,
                    partner_seq: None,
                });
            }
            PrimerMapEmbedAction::SendToSeqManager { name, desc, seq } => {
                actions.push(WhiteboardAction::SendToSeqManager { name, desc, seq });
            }
        }
    }

    if map_ui.zoom != orig_ui.zoom
        || map_ui.pan_frac != orig_ui.pan_frac
        || map_ui.selected_primer != orig_ui.selected_primer
        || map_ui.selected_feature != orig_ui.selected_feature
        || map_ui.selected_amplicon != orig_ui.selected_amplicon
    {
        deferred_edits.push(DocEditOp::UpdatePrimerMapUi {
            block_index,
            state: map_ui,
        });
    }
}

fn draw_annotations_drawer(
    wb: &mut WhiteboardState,
    prefs: &crate::model::preferences::Preferences,
    ui: &mut egui::Ui,
    size: egui::Vec2,
    dark: bool,
    zh: bool,
    actions: &mut Vec<WhiteboardAction>,
    deferred_edits: &mut Vec<DocEditOp>,
) {
    let anns = extract_annotations(&wb.freeform_md);
    ui.allocate_ui_with_layout(
        size,
        egui::Layout::top_down(egui::Align::LEFT),
        |ui| {
            ui.label(
                egui::RichText::new(format!(
                    "🖍 {} ({})",
                    tr(zh, "Highlights & Notes", "加亮批注索引"),
                    anns.len()
                ))
                .small()
                .strong(),
            );
            ui.separator();

            egui::ScrollArea::vertical()
                .id_salt("wb_freeform_ann_drawer_scroll")
                .max_height((size.y - 32.0).max(160.0))
                .auto_shrink([false, false])
                .show(ui, |ui| {
                    if anns.is_empty() {
                        ui.label(
                            egui::RichText::new(tr(
                                zh,
                                "No highlights yet. Select any text in the editor and click 'Highlight & Note'.",
                                "暂无加亮批注。在左侧编辑器拖选文字或序列后点击「🖍 加亮批注」即可添加。",
                            ))
                            .small()
                            .color(egui::Color32::GRAY),
                        );
                        return;
                    }
                    for ann in &anns {
                        let (accent, bg, fg) = highlight_palette(ann.color, dark);
                        let is_active = wb.active_annotation_index == Some(ann.index);
                        let card_bg = if dark {
                            egui::Color32::from_rgb(30, 34, 42)
                        } else {
                            egui::Color32::WHITE
                        };
                        egui::Frame::new()
                            .fill(card_bg)
                            .stroke(egui::Stroke::new(if is_active { 1.8_f32 } else { 1.0_f32 }, accent))
                            .corner_radius(egui::CornerRadius::same(6))
                            .inner_margin(egui::Margin::symmetric(8, 6))
                            .show(ui, |ui| {
                                ui.horizontal(|ui| {
                                    egui::Frame::new()
                                        .fill(bg)
                                        .corner_radius(egui::CornerRadius::same(4))
                                        .inner_margin(egui::Margin::symmetric(5, 1))
                                        .show(ui, |ui| {
                                            ui.label(
                                                egui::RichText::new(format!(
                                                    "#{} {}",
                                                    ann.index,
                                                    ann.color.label(zh)
                                                ))
                                                .small()
                                                .strong()
                                                .color(fg),
                                            );
                                        });
                                    ui.label(
                                        egui::RichText::new(format!("L{}", ann.line_no))
                                            .small()
                                            .color(egui::Color32::GRAY),
                                    );
                                    if ui
                                        .small_button("🗑")
                                        .on_hover_text(tr(zh, "Remove highlight", "移除此加亮"))
                                        .clicked()
                                    {
                                        deferred_edits
                                            .push(DocEditOp::RemoveAnnotation(ann.index));
                                    }
                                });

                                if ui
                                    .selectable_label(
                                        is_active,
                                        egui::RichText::new(truncate_chars(&ann.text, 44))
                                            .monospace()
                                            .size(11.5),
                                    )
                                    .clicked()
                                {
                                    wb.active_annotation_index = Some(ann.index);
                                    wb.freeform_sel_range = Some((ann.char_start, ann.char_end));
                                }

                                if !ann.note.is_empty() {
                                    ui.label(
                                        egui::RichText::new(format!("💬 {}", ann.note))
                                            .small()
                                            .color(if dark {
                                                egui::Color32::from_rgb(205, 214, 228)
                                            } else {
                                                egui::Color32::from_rgb(56, 66, 82)
                                            }),
                                    );
                                }

                                if ann.is_dna {
                                    let clean = sanitize_dna(&ann.text);
                                    let rc = reverse_complement(&clean);
                                    let m = compute_live_metrics(&clean, prefs);
                                    ui.label(
                                        egui::RichText::new(format!(
                                            "5'→3' RC: {}",
                                            truncate_chars(&rc, 30)
                                        ))
                                        .small()
                                        .monospace()
                                        .color(if dark {
                                            egui::Color32::from_rgb(104, 224, 184)
                                        } else {
                                            egui::Color32::from_rgb(14, 134, 96)
                                        }),
                                    );
                                    ui.label(
                                        egui::RichText::new(format!(
                                            "{} bp | GC {:.1}% | Tm {:.1}°C",
                                            m.length, m.gc_percent, m.tm_breslauer
                                        ))
                                        .small()
                                        .color(egui::Color32::GRAY),
                                    );
                                    ui.horizontal_wrapped(|ui| {
                                        if ui
                                            .small_button(tr(zh, "↓ RC", "↓ 写入RC"))
                                            .clicked()
                                        {
                                            deferred_edits.push(DocEditOp::InsertRcByQuery {
                                                seq: ann.text.clone(),
                                                include_comp: wb.show_comp_strand_in_preview,
                                            });
                                        }
                                        if ui.small_button("📋 RC").clicked() {
                                            actions.push(WhiteboardAction::CopyText(
                                                rc.clone(),
                                                format!("Copied RC ({} bp).", rc.len()),
                                            ));
                                        }
                                        if ui
                                            .small_button(tr(zh, "📁 Seq", "📁 序列管理"))
                                            .on_hover_text(tr(
                                                zh,
                                                "Send highlighted DNA sequence directly to Sequence Manager",
                                                "将此加亮 DNA 序列直接发送到「序列管理」模块",
                                            ))
                                            .clicked()
                                        {
                                            let seq_name = if ann.note.trim().is_empty() {
                                                format!("MD_Note_{}_{}bp", ann.index, clean.len())
                                            } else {
                                                ann.note
                                                    .trim()
                                                    .split_whitespace()
                                                    .collect::<Vec<_>>()
                                                    .join("_")
                                                    .chars()
                                                    .take(30)
                                                    .collect()
                                            };
                                            actions.push(WhiteboardAction::SendToSeqManager {
                                                name: seq_name,
                                                desc: format!(
                                                    "Highlight #{} (L{}, {} bp){}",
                                                    ann.index,
                                                    ann.line_no,
                                                    clean.len(),
                                                    if ann.note.trim().is_empty() {
                                                        String::new()
                                                    } else {
                                                        format!(" — {}", ann.note.trim())
                                                    }
                                                ),
                                                seq: clean.clone(),
                                            });
                                        }
                                        if ui.small_button("🌀").on_hover_text("Zuker MFE").clicked() {
                                            actions.push(WhiteboardAction::SendToZukerFold {
                                                name: format!("Note_#{}", ann.index),
                                                seq: clean,
                                                partner_seq: Some(rc),
                                            });
                                        }
                                    });
                                }
                            });
                        ui.add_space(4.0);
                    }
                });
        },
    );
}

#[cfg(test)]
mod clear_tests {
    use super::*;

    #[test]
    fn clear_document_resets_editor_and_map_state() {
        let mut wb = WhiteboardState::default();
        wb.freeform_md = "# Test\nACGT".to_string();
        wb.freeform_path = Some(PathBuf::from("test.md"));
        wb.freeform_dirty = false;
        wb.freeform_sel_range = Some((0, 4));
        wb.pending_note_text = "note".to_string();
        wb.active_annotation_index = Some(1);
        wb.primer_map_ui.insert(0, PrimerMapUiState::default());

        wb.clear_document();

        assert!(wb.freeform_md.is_empty());
        assert!(wb.freeform_path.is_none());
        assert!(wb.freeform_dirty);
        assert!(wb.freeform_sel_range.is_none());
        assert!(wb.pending_note_text.is_empty());
        assert!(wb.active_annotation_index.is_none());
        assert!(wb.primer_map_ui.is_empty());
    }

    #[test]
    fn clear_canvas_resets_cards_edges_view_and_selection() {
        let mut wb = WhiteboardState::default();
        assert!(!wb.doc.cards.is_empty());
        wb.doc.pan = [120.0, -45.0];
        wb.doc.zoom = 1.75;
        wb.doc.dirty = false;
        wb.connect_mode = true;
        wb.connect_source_id = Some("c1".to_string());
        wb.seq_search_query = "ATGC".to_string();
        wb.show_raw_md_window = true;
        wb.raw_md_buffer = "stale".to_string();

        wb.clear_canvas();

        assert!(wb.doc.cards.is_empty());
        assert!(wb.doc.edges.is_empty());
        assert_eq!(wb.doc.pan, [0.0, 0.0]);
        assert!((wb.doc.zoom - 1.0).abs() < f32::EPSILON);
        assert!(wb.doc.dirty);
        assert!(wb.selected_card_id.is_none());
        assert!(!wb.connect_mode);
        assert!(wb.connect_source_id.is_none());
        assert!(wb.last_sel_card_id.is_none());
        assert!(wb.last_sel_range.is_none());
        assert!(wb.seq_search_query.is_empty());
        assert!(!wb.raw_md_buffer.contains("stale"));
    }
}

