use crate::bio::oligo_tools::{calc_oligo_tm, fold_dna_mfe_zuker, two_primer_complementarity};
use crate::bio::restriction::analyze_restriction_sites;
use crate::bio::structure::{analyze_primer, analyze_primer_pair, find_next_binding_site};
use crate::model::database::DatabasePrimer;
use crate::model::iupac::sanitize_dna;
use crate::model::primer::PrimerStrand;
use crate::model::sequence::SequenceDocument;
use crate::model::whiteboard::{
    compute_live_metrics, replace_char_range, slice_char_range, transform_dna_fragment, CardColor,
    CardKind, LiveOligoMetrics, SeqTransformOp, WhiteboardCard, WhiteboardDoc,
};
use crate::ui::app::{EditPrimerState, PrimerManApp, WorkspaceTab};
use crate::ui::oligo_ui::OligoSubTab;
use crate::ui::{base_color, tr};
use eframe::egui;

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

pub struct WhiteboardState {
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
    // Remember last non-empty text selection inside the inspector so button clicks keep the selection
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
            last_sel_card_id: None,
            last_sel_field: ActiveTextField::Sequence,
            last_sel_range: None,
            drag_mode: DragMode::None,
        }
    }
}

impl WhiteboardState {
    pub fn open_md_dialog(&mut self) -> Option<Result<String, String>> {
        let path = rfd::FileDialog::new()
            .add_filter("Markdown Whiteboard (*.md)", &["md", "markdown"])
            .add_filter("All Files", &["*"])
            .pick_file()?;
        match WhiteboardDoc::load_from_file(&path) {
            Ok(doc) => {
                let count = doc.cards.len();
                let first_id = doc.cards.first().map(|c| c.id.clone());
                self.doc = doc;
                self.selected_card_id = first_id;
                self.connect_source_id = None;
                self.last_sel_range = None;
                self.raw_md_buffer = self.doc.to_markdown();
                Some(Ok(format!(
                    "Loaded Markdown whiteboard '{}' ({} cards)",
                    path.display(),
                    count
                )))
            }
            Err(e) => Some(Err(e)),
        }
    }

    pub fn save_md_dialog(&mut self, save_as: bool) -> Option<Result<String, String>> {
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
    // Top Toolbar
    // -----------------------------------------------------------------------
    ui.horizontal_wrapped(|ui| {
        if ui
            .button(egui::RichText::new(tr(zh, "📂 Open .md...", "📂 打开 .md...")).strong())
            .clicked()
        {
            actions.push(WhiteboardAction::OpenMd);
        }
        let save_lbl = if app.whiteboard.doc.dirty {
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
        if ui
            .selectable_label(
                app.whiteboard.show_raw_md_window,
                tr(zh, "📝 Live .md", "📝 源码 .md"),
            )
            .on_hover_text(tr(
                zh,
                "View or directly edit raw Markdown (Obsidian / VS Code compatible)",
                "查看或直接编辑标准 Markdown 文本（兼容 Obsidian / VS Code / 记事本）",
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
        if ui
            .button(tr(zh, "📥 From Primer Pair", "📥 导入当前引物对"))
            .on_hover_text(tr(
                zh,
                "Import the current Primer Design pair as linked Primer cards",
                "将当前引物设计的正反向引物导入为连线引物卡片",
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
    });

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
    let canvas_w = (total_avail.x - inspector_w - if inspector_w > 0.0 { 10.0 } else { 0.0 }).max(240.0);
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

    // Execute cross-module actions cleanly outside UI borrow scopes
    for act in actions {
        execute_action(app, ctx, act, zh);
    }
}

// ---------------------------------------------------------------------------
// Native egui::Painter Canvas Renderer & Interaction
// ---------------------------------------------------------------------------

fn draw_canvas(
    wb: &mut WhiteboardState,
    prefs: &crate::model::preferences::Preferences,
    ui: &mut egui::Ui,
    size: egui::Vec2,
    dark: bool,
    zh: bool,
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
                            wb.doc.add_edge(src_id, clicked_id.clone(), lbl);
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
                        wb.doc.add_edge(from_id, to_id, lbl);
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

    // Draw Cards
    for card in &wb.doc.cards {
        let card_rect = egui::Rect::from_min_size(
            world_to_screen(card.x, card.y, pan, zoom),
            egui::vec2(card.width * zoom, card.height * zoom),
        );
        if !card_rect.intersects(rect.expand(40.0)) {
            continue;
        }
        let is_selected = wb.selected_card_id.as_deref() == Some(card.id.as_str());
        draw_card_on_canvas(
            &painter,
            card,
            card_rect,
            zoom,
            is_selected,
            dark,
            prefs,
        );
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
        for row in 0..shown_lines {
            let start = row * max_chars_per_line;
            let end = (start + max_chars_per_line).min(seq_chars.len());
            let y_line = seq_box.top() + 3.0 * zoom + row as f32 * line_h;
            for (col, &ch) in seq_chars[start..end].iter().enumerate() {
                inner_painter.text(
                    egui::pos2(seq_box.left() + 4.0 + col as f32 * char_w, y_line),
                    egui::Align2::LEFT_TOP,
                    ch.to_string(),
                    mono_font.clone(),
                    base_color(ch, dark),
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
        ui.horizontal(|ui| {
            ui.label(egui::RichText::new(tr(zh, "Link to:", "连接到:")).small());
            egui::ComboBox::from_id_salt("wb_quick_link_combo")
                .selected_text(tr(zh, "Choose target...", "选择目标卡片..."))
                .show_ui(ui, |ui| {
                    for (oid, otitle, _, _) in &other_cards {
                        if ui.selectable_label(false, format!("{} ({})", otitle, oid)).clicked() {
                            let lbl = wb.new_edge_label.clone();
                            wb.doc.add_edge(sel_id.clone(), oid.clone(), lbl);
                        }
                    }
                });
        });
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
                let offset = (app.whiteboard.doc.cards.len() as f32 * 24.0) % 180.0;
                let sid = app.whiteboard.doc.alloc_card_id();
                let mut scard = WhiteboardCard::new(
                    sid.clone(),
                    CardKind::Primer,
                    format!("Sense_{}", pair.sense.seq_no),
                    60.0 + offset,
                    60.0 + offset,
                );
                scard.strand = Some(PrimerStrand::Sense);
                scard.sequence = pair.sense.sequence.clone();
                scard.annotation.purpose = "Sense primer (from Primer Design)".to_string();
                scard.annotation.annealing_temp = format!("{:.1} °C", pair.ta_opt);
                app.whiteboard.doc.cards.push(scard);

                let aid = app.whiteboard.doc.alloc_card_id();
                let mut acard = WhiteboardCard::new(
                    aid.clone(),
                    CardKind::Primer,
                    format!("AntiSense_{}", pair.antisense.seq_no),
                    430.0 + offset,
                    60.0 + offset,
                );
                acard.strand = Some(PrimerStrand::AntiSense);
                acard.color_tag = CardColor::Purple;
                acard.sequence = pair.antisense.sequence.clone();
                acard.annotation.purpose = "Anti-sense primer (from Primer Design)".to_string();
                acard.annotation.annealing_temp = format!("{:.1} °C", pair.ta_opt);
                app.whiteboard.doc.cards.push(acard);

                app.whiteboard.doc.add_edge(
                    sid.clone(),
                    aid,
                    format!("{} bp | Ta {:.1}°C", pair.product_length, pair.ta_opt),
                );
                app.whiteboard.selected_card_id = Some(sid);
                app.set_status(
                    tr(
                        zh,
                        "Imported current primer pair into Whiteboard.",
                        "已将当前引物对导入白板并自动连线。",
                    ),
                    false,
                );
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

fn truncate_chars(s: &str, max_chars: usize) -> String {
    let mut it = s.chars();
    let taken: String = it.by_ref().take(max_chars).collect();
    if it.next().is_some() {
        format!("{}…", taken)
    } else {
        taken
    }
}
