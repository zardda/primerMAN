use crate::ko::mut_primer::{MutItem, MutResult, MutSeqComparison};
use crate::model::iupac::reverse_complement;
use crate::model::primer::PrimerStrand;
use crate::ui::ko_ui::theme;
use egui::{
    text::{LayoutJob, TextFormat},
    Align2, Color32, CornerRadius, FontId, Margin, Pos2, Rect, RichText, Sense, Shape, Stroke,
    StrokeKind, Vec2,
};
use std::collections::HashMap;

/// Lightweight snapshot of a primer in the active Primer Database for dropdown selection.
#[derive(Debug, Clone)]
pub struct DbPrimerOption {
    pub name: String,
    pub strand: PrimerStrand,
    pub sequence: String,
    pub notes: String,
    pub tm_est: f64,
}

/// Unified Primer-Database-style actions available directly inside every KO and Mutation card.
#[derive(Debug, Clone)]
pub enum PrimerMenuAction {
    AnalyzeTm {
        name: String,
        seq: String,
        partner_seq: Option<String>,
    },
    Fold2D {
        name: String,
        seq: String,
        partner_seq: Option<String>,
    },
    Complementarity {
        name: String,
        seq: String,
        partner_seq: Option<String>,
    },
    Mispriming {
        name: String,
        seq: String,
    },
    SetAsPrimer2 {
        name: String,
        seq: String,
    },
    SaveToPrimerDb {
        name: String,
        strand: PrimerStrand,
        seq: String,
        notes: String,
    },
    SaveToPrimerDbCustom {
        name: String,
        strand: PrimerStrand,
        seq: String,
        notes: String,
    },
    SaveToOligoDb {
        name: String,
        seq: String,
        notes: String,
    },
    AddToOrderForm {
        name: String,
        seq: String,
    },
    SendToWhiteboard {
        name: String,
        strand: PrimerStrand,
        seq: String,
        notes: String,
    },
    CopyText {
        text: String,
        toast: String,
    },
}

/// Visual accent palette for workflow cards (aligned with whiteboard card themes).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FlowAccent {
    Navy,
    Blue,
    Green,
    Amber,
    Red,
    Purple,
    Teal,
}

impl FlowAccent {
    pub fn palette(self, dark: bool) -> (Color32, Color32, Color32) {
        let accent = match self {
            Self::Navy => Color32::from_rgb(44, 78, 122),
            Self::Blue => Color32::from_rgb(45, 120, 225),
            Self::Green => Color32::from_rgb(35, 155, 95),
            Self::Amber => Color32::from_rgb(215, 140, 25),
            Self::Red => Color32::from_rgb(205, 62, 58),
            Self::Purple => Color32::from_rgb(138, 84, 210),
            Self::Teal => Color32::from_rgb(26, 146, 158),
        };
        let header_bg = if dark {
            match self {
                Self::Navy => Color32::from_rgb(28, 46, 72),
                Self::Blue => Color32::from_rgb(26, 48, 82),
                Self::Green => Color32::from_rgb(22, 58, 44),
                Self::Amber => Color32::from_rgb(72, 52, 20),
                Self::Red => Color32::from_rgb(78, 30, 34),
                Self::Purple => Color32::from_rgb(54, 34, 78),
                Self::Teal => Color32::from_rgb(20, 56, 62),
            }
        } else {
            match self {
                Self::Navy => Color32::from_rgb(226, 236, 248),
                Self::Blue => Color32::from_rgb(222, 236, 255),
                Self::Green => Color32::from_rgb(218, 245, 232),
                Self::Amber => Color32::from_rgb(255, 242, 210),
                Self::Red => Color32::from_rgb(254, 226, 226),
                Self::Purple => Color32::from_rgb(238, 226, 255),
                Self::Teal => Color32::from_rgb(216, 244, 246),
            }
        };
        let card_bg = if dark {
            Color32::from_rgb(30, 35, 44)
        } else {
            Color32::WHITE
        };
        (accent, header_bg, card_bg)
    }
}

/// Directed (or bidirectional) edge connecting two workflow cards on the canvas.
#[derive(Debug, Clone)]
pub struct FlowEdge {
    pub from: String,
    pub to: String,
    pub label: String,
    pub sublabel: String,
    pub color: Color32,
    pub bidirectional: bool,
    pub dashed: bool,
}

/// Directed edge with explicit vertical port anchor fractions (`0.0..=1.0`) on source and target nodes.
#[derive(Debug, Clone)]
pub struct PortEdge {
    pub edge: FlowEdge,
    pub src_y_frac: f32,
    pub dst_y_frac: f32,
}

impl PortEdge {
    pub fn new(edge: FlowEdge, src_y_frac: f32, dst_y_frac: f32) -> Self {
        Self {
            edge,
            src_y_frac: src_y_frac.clamp(0.08, 0.92),
            dst_y_frac: dst_y_frac.clamp(0.08, 0.92),
        }
    }
}

/// Persistent pan/zoom & draggable card position state for a whiteboard-style flow canvas.
#[derive(Debug, Clone)]
pub struct CardCanvasState {
    pub pan: Vec2,
    pub zoom: f32,
    pub positions: HashMap<String, Pos2>,
    pub sizes: HashMap<String, Vec2>,
    pub dragging_card: Option<String>,
    pub resizing_card: Option<String>,
    pub selected_card: Option<String>,
    pub layout_key: String,
}

impl Default for CardCanvasState {
    fn default() -> Self {
        Self {
            pan: Vec2::new(16.0, 14.0),
            zoom: 1.0,
            positions: HashMap::new(),
            sizes: HashMap::new(),
            dragging_card: None,
            resizing_card: None,
            selected_card: None,
            layout_key: String::new(),
        }
    }
}

impl CardCanvasState {
    pub fn reset_view(&mut self) {
        self.pan = Vec2::new(16.0, 14.0);
        self.zoom = 1.0;
    }

    pub fn card_world_size(&self, id: &str, default_size: Vec2) -> Vec2 {
        self.sizes.get(id).copied().unwrap_or(default_size)
    }

    pub fn world_to_screen(&self, canvas_origin: Pos2, world: Pos2) -> Pos2 {
        Pos2::new(
            canvas_origin.x + self.pan.x + world.x * self.zoom,
            canvas_origin.y + self.pan.y + world.y * self.zoom,
        )
    }

    pub fn card_screen_rect(&self, canvas_origin: Pos2, id: &str, default_size: Vec2) -> Rect {
        let world = self.positions.get(id).copied().unwrap_or(Pos2::ZERO);
        let sz = self.sizes.get(id).copied().unwrap_or(default_size);
        let min = self.world_to_screen(canvas_origin, world);
        Rect::from_min_size(min, sz * self.zoom)
    }
}

/// Draw subtle dot-grid background identical in feel to primerMAN's whiteboard canvas.
pub fn draw_dot_grid(painter: &egui::Painter, rect: Rect, pan: Vec2, zoom: f32, dark: bool) {
    let bg = if dark {
        Color32::from_rgb(20, 24, 31)
    } else {
        Color32::from_rgb(245, 248, 252)
    };
    painter.rect_filled(rect, CornerRadius::same(10), bg);
    painter.rect_stroke(
        rect,
        CornerRadius::same(10),
        Stroke::new(1.0_f32, theme::border_color(dark)),
        StrokeKind::Inside,
    );

    let step = (24.0 * zoom).clamp(16.0, 40.0);
    let dot_col = if dark {
        Color32::from_rgb(44, 52, 66)
    } else {
        Color32::from_rgb(208, 217, 228)
    };
    let start_x = rect.left() + (pan.x.rem_euclid(step));
    let start_y = rect.top() + (pan.y.rem_euclid(step));
    let mut y = start_y;
    while y < rect.bottom() {
        let mut x = start_x;
        while x < rect.right() {
            painter.circle_filled(Pos2::new(x, y), 1.25, dot_col);
            x += step;
        }
        y += step;
    }
}

fn best_bezier_anchors_with_ports(
    src: Rect,
    dst: Rect,
    src_y_frac: f32,
    dst_y_frac: f32,
) -> (Pos2, Pos2, Pos2, Pos2) {
    let sy = src.top() + src.height() * src_y_frac.clamp(0.08, 0.92);
    let dy_pos = dst.top() + dst.height() * dst_y_frac.clamp(0.08, 0.92);
    let sc = src.center();
    let dc = dst.center();
    let dx = dc.x - sc.x;
    let dy = dc.y - sc.y;

    let horiz_gap = if dx >= 0.0 {
        dst.left() - src.right()
    } else {
        src.left() - dst.right()
    };

    if horiz_gap > -24.0 || dx.abs() >= dy.abs() * 0.75 {
        if dx >= 0.0 {
            let p0 = Pos2::new(src.right(), sy);
            let p1 = Pos2::new(dst.left(), dy_pos);
            let k = ((p1.x - p0.x).abs() * 0.48).clamp(32.0, 125.0);
            (p0, Pos2::new(p0.x + k, p0.y), Pos2::new(p1.x - k, p1.y), p1)
        } else {
            let p0 = Pos2::new(src.left(), sy);
            let p1 = Pos2::new(dst.right(), dy_pos);
            let k = ((p1.x - p0.x).abs() * 0.48).clamp(32.0, 125.0);
            (p0, Pos2::new(p0.x - k, p0.y), Pos2::new(p1.x + k, p1.y), p1)
        }
    } else if dy >= 0.0 {
        let p0 = Pos2::new(sc.x, src.bottom());
        let p1 = Pos2::new(dc.x, dst.top());
        let k = ((p1.y - p0.y).abs() * 0.45).clamp(28.0, 110.0);
        (p0, Pos2::new(p0.x, p0.y + k), Pos2::new(p1.x, p1.y - k), p1)
    } else {
        let p0 = Pos2::new(sc.x, src.top());
        let p1 = Pos2::new(dc.x, dst.bottom());
        let k = ((p1.y - p0.y).abs() * 0.45).clamp(28.0, 110.0);
        (p0, Pos2::new(p0.x, p0.y - k), Pos2::new(p1.x, p1.y + k), p1)
    }
}

fn eval_cubic(p0: Pos2, c0: Pos2, c1: Pos2, p1: Pos2, t: f32) -> Pos2 {
    let u = 1.0 - t;
    let uu = u * u;
    let tt = t * t;
    let uuu = uu * u;
    let ttt = tt * t;
    Pos2::new(
        uuu * p0.x + 3.0 * uu * t * c0.x + 3.0 * u * tt * c1.x + ttt * p1.x,
        uuu * p0.y + 3.0 * uu * t * c0.y + 3.0 * u * tt * c1.y + ttt * p1.y,
    )
}

fn draw_arrowhead(painter: &egui::Painter, tip: Pos2, prev: Pos2, color: Color32) {
    let dir = (tip - prev).normalized();
    if dir.length_sq() > 0.001 {
        let perp = Vec2::new(-dir.y, dir.x);
        let base = tip - dir * 9.5;
        let tri = vec![tip, base + perp * 4.8, base - perp * 4.8];
        painter.add(Shape::convex_polygon(tri, color, Stroke::NONE));
    }
}

fn draw_port_socket(painter: &egui::Painter, pos: Pos2, color: Color32, dark: bool) {
    let rim = if dark {
        Color32::from_rgb(20, 24, 31)
    } else {
        Color32::WHITE
    };
    painter.circle_filled(pos, 5.2, rim);
    painter.circle_filled(pos, 3.6, color);
}

/// Draw a cubic Bézier connector with port sockets, arrowhead(s), and centered pill badge between two cards.
pub fn draw_flow_edge_with_ports(
    painter: &egui::Painter,
    src_rect: Rect,
    dst_rect: Rect,
    edge: &FlowEdge,
    src_y_frac: f32,
    dst_y_frac: f32,
    dark: bool,
) {
    let (p0, c0, c1, p1) = best_bezier_anchors_with_ports(src_rect, dst_rect, src_y_frac, dst_y_frac);
    let steps = 28usize;
    let pts: Vec<Pos2> = (0..=steps)
        .map(|i| eval_cubic(p0, c0, c1, p1, i as f32 / steps as f32))
        .collect();

    if edge.dashed {
        for seg in pts.chunks(2) {
            if seg.len() == 2 {
                painter.line_segment([seg[0], seg[1]], Stroke::new(2.0_f32, edge.color));
            }
        }
    } else {
        painter.add(Shape::line(pts.clone(), Stroke::new(2.2_f32, edge.color)));
    }

    draw_port_socket(painter, p0, edge.color, dark);
    draw_port_socket(painter, p1, edge.color, dark);

    if pts.len() >= 2 {
        draw_arrowhead(painter, pts[pts.len() - 1], pts[pts.len() - 2], edge.color);
        if edge.bidirectional {
            draw_arrowhead(painter, pts[0], pts[1], edge.color);
        }
    }

    // Midpoint pill badge
    if !edge.label.is_empty() {
        let mid = eval_cubic(p0, c0, c1, p1, 0.5);
        let text = if edge.sublabel.is_empty() {
            edge.label.clone()
        } else {
            format!("{} · {}", edge.label, edge.sublabel)
        };
        let galley = painter.layout_no_wrap(
            text,
            FontId::proportional(10.8),
            if dark {
                Color32::from_rgb(235, 240, 248)
            } else {
                Color32::from_rgb(26, 36, 48)
            },
        );
        let pad = Vec2::new(6.5, 2.5);
        let pill_rect = Rect::from_center_size(mid, galley.size() + pad * 2.0);
        let pill_bg = if dark {
            Color32::from_rgba_unmultiplied(24, 30, 40, 240)
        } else {
            Color32::from_rgba_unmultiplied(255, 255, 255, 244)
        };
        painter.rect_filled(pill_rect, CornerRadius::same(10), pill_bg);
        painter.rect_stroke(
            pill_rect,
            CornerRadius::same(10),
            Stroke::new(1.2_f32, edge.color),
            StrokeKind::Inside,
        );
        painter.galley(pill_rect.min + pad, galley, Color32::WHITE);
    }
}

/// Draw a cubic Bézier connector with arrowhead(s) and centered pill badge between two cards.
pub fn draw_flow_edge(
    painter: &egui::Painter,
    src_rect: Rect,
    dst_rect: Rect,
    edge: &FlowEdge,
    dark: bool,
) {
    draw_flow_edge_with_ports(painter, src_rect, dst_rect, edge, 0.5, 0.5, dark);
}

/// Render a draggable card on the connected card canvas with header bar, badge, and inner egui UI.
pub fn draw_flow_card(
    parent_ui: &mut egui::Ui,
    canvas_rect: Rect,
    canvas: &mut CardCanvasState,
    card_id: &str,
    title: &str,
    badge: &str,
    accent: FlowAccent,
    width: f32,
    height: f32,
    dark: bool,
    body_fn: impl FnOnce(&mut egui::Ui),
) {
    let default_sz = Vec2::new(width, height);
    let world_pos = canvas.positions.get(card_id).copied().unwrap_or(Pos2::ZERO);
    let world_sz = *canvas.sizes.entry(card_id.to_string()).or_insert(default_sz);
    let screen_min = canvas.world_to_screen(canvas_rect.min, world_pos);
    let screen_sz = world_sz * canvas.zoom;
    let card_rect = Rect::from_min_size(screen_min, screen_sz);

    // Skip drawing cards completely outside the canvas viewport for smooth panning
    if !card_rect.intersects(canvas_rect) {
        return;
    }

    let (accent_col, header_bg, card_bg) = accent.palette(dark);
    let is_selected = canvas.selected_card.as_deref() == Some(card_id);
    let painter = parent_ui.painter_at(canvas_rect);

    // Drop shadow
    let shadow_rect = card_rect.translate(Vec2::new(2.0, 3.0));
    painter.rect_filled(
        shadow_rect,
        CornerRadius::same(10),
        if dark {
            Color32::from_black_alpha(72)
        } else {
            Color32::from_black_alpha(20)
        },
    );

    // Card background & border
    painter.rect_filled(card_rect, CornerRadius::same(10), card_bg);

    // Header strip
    let header_h = 28.0_f32;
    let header_rect = Rect::from_min_size(card_rect.min, Vec2::new(card_rect.width(), header_h));
    painter.rect_filled(
        header_rect,
        CornerRadius {
            nw: 10,
            ne: 10,
            sw: 0,
            se: 0,
        },
        header_bg,
    );
    // Left accent stripe on header
    painter.rect_filled(
        Rect::from_min_size(header_rect.min, Vec2::new(5.0, header_h)),
        CornerRadius {
            nw: 10,
            ne: 0,
            sw: 0,
            se: 0,
        },
        accent_col,
    );

    // Drag interaction on header bar
    let drag_id = parent_ui.id().with(("flow_card_drag", card_id));
    let drag_resp = parent_ui.interact(header_rect.intersect(canvas_rect), drag_id, Sense::click_and_drag());
    if drag_resp.clicked() || drag_resp.drag_started() {
        canvas.selected_card = Some(card_id.to_string());
    }
    if drag_resp.dragged() && canvas.resizing_card.is_none() {
        canvas.dragging_card = Some(card_id.to_string());
        let delta = drag_resp.drag_delta() / canvas.zoom.max(0.35);
        let entry = canvas.positions.entry(card_id.to_string()).or_insert(world_pos);
        *entry += delta;
    } else if drag_resp.drag_stopped() && canvas.dragging_card.as_deref() == Some(card_id) {
        canvas.dragging_card = None;
    }
    if drag_resp.hovered() {
        parent_ui.ctx().set_cursor_icon(egui::CursorIcon::Grab);
    }

    // Header title & badge text
    let title_col = if dark {
        Color32::WHITE
    } else {
        Color32::from_rgb(24, 36, 52)
    };
    painter.text(
        Pos2::new(header_rect.left() + 12.0, header_rect.center().y),
        Align2::LEFT_CENTER,
        format!("⋮⋮ {}", title),
        FontId::proportional(12.5),
        title_col,
    );
    if !badge.is_empty() {
        let galley = painter.layout_no_wrap(badge.to_string(), FontId::proportional(10.5), accent_col);
        let badge_pad = Vec2::new(6.0, 2.0);
        let badge_sz = galley.size() + badge_pad * 2.0;
        let badge_rect = Rect::from_min_size(
            Pos2::new(
                header_rect.right() - badge_sz.x - 8.0,
                header_rect.center().y - badge_sz.y * 0.5,
            ),
            badge_sz,
        );
        painter.rect_filled(
            badge_rect,
            CornerRadius::same(8),
            if dark {
                Color32::from_rgba_unmultiplied(15, 20, 28, 190)
            } else {
                Color32::from_rgba_unmultiplied(255, 255, 255, 210)
            },
        );
        painter.galley(badge_rect.min + badge_pad, galley, accent_col);
    }

    // Card outer border (drawn on top of header seam)
    let border_stroke = if is_selected {
        Stroke::new(2.0_f32, accent_col)
    } else {
        Stroke::new(1.1_f32, theme::border_color(dark))
    };
    painter.rect_stroke(card_rect, CornerRadius::same(10), border_stroke, StrokeKind::Inside);

    // Body child UI clipped cleanly to card & canvas bounds
    let body_rect = Rect::from_min_max(
        Pos2::new(card_rect.left() + 8.0, header_rect.bottom() + 6.0),
        Pos2::new(card_rect.right() - 8.0, card_rect.bottom() - 8.0),
    );
    if body_rect.width() > 16.0 && body_rect.height() > 16.0 {
        let mut child_ui = parent_ui.new_child(
            egui::UiBuilder::new()
                .id_salt(("flow_card_body", card_id))
                .max_rect(body_rect)
                .layout(egui::Layout::top_down(egui::Align::LEFT)),
        );
        child_ui.set_clip_rect(body_rect.intersect(canvas_rect));
        body_fn(&mut child_ui);
    }

    // Resize interaction handles (bottom-right corner grip + right/bottom edges)
    let min_sz = Vec2::new(220.0, 110.0);
    let max_sz = Vec2::new(1100.0, 1200.0);
    let inv_zoom = 1.0 / canvas.zoom.max(0.35);
    let mut is_active_resize = false;

    // 1. Right edge handle (width only)
    let right_rect = Rect::from_min_max(
        Pos2::new(card_rect.right() - 6.0, header_rect.bottom()),
        Pos2::new(card_rect.right(), (card_rect.bottom() - 16.0).max(header_rect.bottom())),
    )
    .intersect(canvas_rect);
    if right_rect.width() > 0.0 && right_rect.height() > 4.0 {
        let r_id = parent_ui.id().with(("flow_card_resize_r", card_id));
        let r_resp = parent_ui.interact(right_rect, r_id, Sense::drag());
        if r_resp.hovered() || r_resp.dragged() {
            parent_ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeHorizontal);
        }
        if r_resp.dragged() {
            is_active_resize = true;
            canvas.resizing_card = Some(card_id.to_string());
            canvas.selected_card = Some(card_id.to_string());
            let sz_entry = canvas.sizes.entry(card_id.to_string()).or_insert(default_sz);
            sz_entry.x = (sz_entry.x + r_resp.drag_delta().x * inv_zoom).clamp(min_sz.x, max_sz.x);
        } else if r_resp.drag_stopped() && canvas.resizing_card.as_deref() == Some(card_id) {
            canvas.resizing_card = None;
        }
    }

    // 2. Bottom edge handle (height only)
    let bottom_rect = Rect::from_min_max(
        Pos2::new(card_rect.left() + 8.0, card_rect.bottom() - 6.0),
        Pos2::new((card_rect.right() - 16.0).max(card_rect.left() + 8.0), card_rect.bottom()),
    )
    .intersect(canvas_rect);
    if bottom_rect.width() > 4.0 && bottom_rect.height() > 0.0 {
        let b_id = parent_ui.id().with(("flow_card_resize_b", card_id));
        let b_resp = parent_ui.interact(bottom_rect, b_id, Sense::drag());
        if b_resp.hovered() || b_resp.dragged() {
            parent_ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeVertical);
        }
        if b_resp.dragged() {
            is_active_resize = true;
            canvas.resizing_card = Some(card_id.to_string());
            canvas.selected_card = Some(card_id.to_string());
            let sz_entry = canvas.sizes.entry(card_id.to_string()).or_insert(default_sz);
            sz_entry.y = (sz_entry.y + b_resp.drag_delta().y * inv_zoom).clamp(min_sz.y, max_sz.y);
        } else if b_resp.drag_stopped() && canvas.resizing_card.as_deref() == Some(card_id) {
            canvas.resizing_card = None;
        }
    }

    // 3. Bottom-right corner grip (width + height; double-click resets to default size)
    let corner_rect = Rect::from_min_max(
        card_rect.max - Vec2::splat(16.0),
        card_rect.max,
    );
    let corner_hit = corner_rect.intersect(canvas_rect);
    let mut corner_hot = is_active_resize || canvas.resizing_card.as_deref() == Some(card_id);
    if corner_hit.width() > 0.0 && corner_hit.height() > 0.0 {
        let c_id = parent_ui.id().with(("flow_card_resize_br", card_id));
        let c_resp = parent_ui
            .interact(corner_hit, c_id, Sense::click_and_drag())
            .on_hover_text("拖动调整卡片大小 · 双击恢复默认尺寸");
        if c_resp.hovered() || c_resp.dragged() {
            corner_hot = true;
            parent_ui.ctx().set_cursor_icon(egui::CursorIcon::ResizeNwSe);
        }
        if c_resp.double_clicked() {
            canvas.sizes.insert(card_id.to_string(), default_sz);
            canvas.resizing_card = None;
        } else if c_resp.dragged() {
            canvas.resizing_card = Some(card_id.to_string());
            canvas.selected_card = Some(card_id.to_string());
            let sz_entry = canvas.sizes.entry(card_id.to_string()).or_insert(default_sz);
            sz_entry.x = (sz_entry.x + c_resp.drag_delta().x * inv_zoom).clamp(min_sz.x, max_sz.x);
            sz_entry.y = (sz_entry.y + c_resp.drag_delta().y * inv_zoom).clamp(min_sz.y, max_sz.y);
        } else if c_resp.drag_stopped() && canvas.resizing_card.as_deref() == Some(card_id) {
            canvas.resizing_card = None;
        }
    }

    // Subtle 3-line diagonal grip indicator in bottom-right corner
    let grip_col = if corner_hot {
        accent_col
    } else if dark {
        Color32::from_rgba_unmultiplied(180, 194, 214, 120)
    } else {
        Color32::from_rgba_unmultiplied(90, 108, 130, 110)
    };
    let grip_painter = parent_ui.painter_at(canvas_rect);
    let br = card_rect.max - Vec2::splat(3.5);
    for d in [4.0_f32, 8.0_f32, 12.0_f32] {
        grip_painter.line_segment(
            [Pos2::new(br.x - d, br.y), Pos2::new(br.x, br.y - d)],
            Stroke::new(1.3_f32, grip_col),
        );
    }
}

/// Render the Primer-Database-style action bar & dropdown menu inside a primer card.
/// Provides 1-click quick pills (`Tm`, `2D`, `互补`, `错配`, `入库`) plus a full `⚙ 引物菜单 ▾`
/// mirroring every operation in `src/ui/database_ui.rs` + Whiteboard export.
pub fn draw_primer_card_menu(
    ui: &mut egui::Ui,
    primer_name: &str,
    full_seq: &str,
    specific_seq: Option<&str>,
    strand: PrimerStrand,
    partner_seq: Option<String>,
    notes: &str,
    dark: bool,
    out_actions: &mut Vec<PrimerMenuAction>,
) {
    let muted = theme::muted_color(dark);
    let seq_for_analysis = specific_seq.unwrap_or(full_seq);

    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = Vec2::new(3.5, 3.0);

        if ui
            .small_button(RichText::new("Tm").size(10.8))
            .on_hover_text("三算法 Tm 鉴定（同引物库）")
            .clicked()
        {
            out_actions.push(PrimerMenuAction::AnalyzeTm {
                name: primer_name.to_string(),
                seq: full_seq.to_string(),
                partner_seq: partner_seq.clone(),
            });
        }
        if ui
            .small_button(RichText::new("2D").size(10.8))
            .on_hover_text("Zuker MFE 2D 折叠鉴定（同引物库）")
            .clicked()
        {
            out_actions.push(PrimerMenuAction::Fold2D {
                name: primer_name.to_string(),
                seq: full_seq.to_string(),
                partner_seq: partner_seq.clone(),
            });
        }
        if ui
            .small_button(RichText::new("互补").size(10.8))
            .on_hover_text("自动配对异链引物执行双引物/模板互补分析")
            .clicked()
        {
            out_actions.push(PrimerMenuAction::Complementarity {
                name: primer_name.to_string(),
                seq: full_seq.to_string(),
                partner_seq: partner_seq.clone(),
            });
        }
        if ui
            .small_button(RichText::new("错配").size(10.8))
            .on_hover_text("3' 加权错配引发分析（针对当前序列）")
            .clicked()
        {
            out_actions.push(PrimerMenuAction::Mispriming {
                name: primer_name.to_string(),
                seq: seq_for_analysis.to_string(),
            });
        }
        if ui
            .small_button(RichText::new("入库").size(10.8))
            .on_hover_text("直接存入当前引物数据库 (Primer DB)")
            .clicked()
        {
            out_actions.push(PrimerMenuAction::SaveToPrimerDb {
                name: primer_name.to_string(),
                strand,
                seq: full_seq.to_string(),
                notes: notes.to_string(),
            });
        }
        if ui
            .small_button(RichText::new("命名入库").size(10.8))
            .on_hover_text("自定义引物名称并存入引物库 (Primer DB)")
            .clicked()
        {
            out_actions.push(PrimerMenuAction::SaveToPrimerDbCustom {
                name: primer_name.to_string(),
                strand,
                seq: full_seq.to_string(),
                notes: notes.to_string(),
            });
        }

        // Full Primer Menu dropdown mirroring Primer Database
        ui.menu_button(
            RichText::new("⚙ 引物菜单 ▾")
                .size(10.8)
                .strong()
                .color(if dark {
                    Color32::from_rgb(138, 192, 255)
                } else {
                    theme::NAVY
                }),
            |ui| {
                ui.set_min_width(190.0);
                ui.label(RichText::new("热力学与结构鉴定").size(11.0).color(muted).strong());
                if ui.button("🌡 退火温度 (Tm) 三算法鉴定").clicked() {
                    out_actions.push(PrimerMenuAction::AnalyzeTm {
                        name: primer_name.to_string(),
                        seq: full_seq.to_string(),
                        partner_seq: partner_seq.clone(),
                    });
                    ui.close_menu();
                }
                if ui.button("🧬 Zuker MFE 2D 茎环折叠").clicked() {
                    out_actions.push(PrimerMenuAction::Fold2D {
                        name: primer_name.to_string(),
                        seq: full_seq.to_string(),
                        partner_seq: partner_seq.clone(),
                    });
                    ui.close_menu();
                }
                if ui.button("🔗 双引物 / 模板互补分析").clicked() {
                    out_actions.push(PrimerMenuAction::Complementarity {
                        name: primer_name.to_string(),
                        seq: full_seq.to_string(),
                        partner_seq: partner_seq.clone(),
                    });
                    ui.close_menu();
                }
                if ui.button("🎯 3' 加权错配引发鉴定").clicked() {
                    out_actions.push(PrimerMenuAction::Mispriming {
                        name: primer_name.to_string(),
                        seq: seq_for_analysis.to_string(),
                    });
                    ui.close_menu();
                }
                if ui.button("→P2 设为引物 2（双引物互补）").clicked() {
                    out_actions.push(PrimerMenuAction::SetAsPrimer2 {
                        name: primer_name.to_string(),
                        seq: full_seq.to_string(),
                    });
                    ui.close_menu();
                }

                ui.separator();
                ui.label(RichText::new("引物库 / 订购 / 白板").size(11.0).color(muted).strong());
                if ui.button("📥 存入引物库 (Primer DB)").clicked() {
                    out_actions.push(PrimerMenuAction::SaveToPrimerDb {
                        name: primer_name.to_string(),
                        strand,
                        seq: full_seq.to_string(),
                        notes: notes.to_string(),
                    });
                    ui.close_menu();
                }
                if ui.button("✏️ 自定义命名存入引物库…").clicked() {
                    out_actions.push(PrimerMenuAction::SaveToPrimerDbCustom {
                        name: primer_name.to_string(),
                        strand,
                        seq: full_seq.to_string(),
                        notes: notes.to_string(),
                    });
                    ui.close_menu();
                }
                if ui.button("📥 导入引物分析库 (.ODB)").clicked() {
                    out_actions.push(PrimerMenuAction::SaveToOligoDb {
                        name: primer_name.to_string(),
                        seq: full_seq.to_string(),
                        notes: notes.to_string(),
                    });
                    ui.close_menu();
                }
                if ui.button("📦 加入合成订购单").clicked() {
                    out_actions.push(PrimerMenuAction::AddToOrderForm {
                        name: primer_name.to_string(),
                        seq: full_seq.to_string(),
                    });
                    ui.close_menu();
                }
                if ui.button("🗒 发送到白板 (.md)").clicked() {
                    out_actions.push(PrimerMenuAction::SendToWhiteboard {
                        name: primer_name.to_string(),
                        strand,
                        seq: full_seq.to_string(),
                        notes: notes.to_string(),
                    });
                    ui.close_menu();
                }

                ui.separator();
                ui.label(RichText::new("序列复制与变换").size(11.0).color(muted).strong());
                if ui.button("📋 复制全长序列 (5'→3')").clicked() {
                    out_actions.push(PrimerMenuAction::CopyText {
                        text: full_seq.to_string(),
                        toast: format!("已复制 {} 全长序列 ({} nt)", primer_name, full_seq.len()),
                    });
                    ui.close_menu();
                }
                if let Some(spec) = specific_seq {
                    if spec != full_seq && ui.button("📋 复制基因特异区 (无接头)").clicked() {
                        out_actions.push(PrimerMenuAction::CopyText {
                            text: spec.to_string(),
                            toast: format!("已复制 {} 特异结合区 ({} nt)", primer_name, spec.len()),
                        });
                        ui.close_menu();
                    }
                }
                if ui.button("🔄 复制反向互补序列 (RC)").clicked() {
                    let rc = reverse_complement(full_seq);
                    out_actions.push(PrimerMenuAction::CopyText {
                        text: rc,
                        toast: format!("已复制 {} 反向互补序列", primer_name),
                    });
                    ui.close_menu();
                }
            },
        );
    });
}

/// Draw the canvas toolbar (Pan/Zoom controls, Auto-Arrange, Export to Whiteboard .md).
#[allow(clippy::too_many_arguments)]
pub fn draw_canvas_toolbar(
    ui: &mut egui::Ui,
    canvas: &mut CardCanvasState,
    title: &str,
    dark: bool,
    on_auto_layout: &mut bool,
    on_export_whiteboard: &mut bool,
    on_interactive_md: &mut bool,
    on_send_browser: &mut bool,
    auto_sync_md: &mut bool,
) {
    let muted = theme::muted_color(dark);
    ui.horizontal_wrapped(|ui| {
        ui.label(
            RichText::new(title)
                .size(13.0)
                .strong()
                .color(if dark { Color32::WHITE } else { theme::NAVY }),
        );
        ui.label(
            RichText::new("（拖动标题栏移动 · 拖动右下角/边缘调节大小 · 拖动空白处平移）")
                .size(11.2)
                .color(muted),
        );
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            if theme::mini_btn(ui, "🗒 导出连线卡片", dark)
                .on_hover_text("将当前所有连线卡片及下拉所选引物一键导入「白板 (.md)」卡片画布")
                .clicked()
            {
                *on_export_whiteboard = true;
            }
            if theme::mini_btn(ui, "📐 自动排版", dark).clicked() {
                *on_auto_layout = true;
                canvas.reset_view();
            }
            if theme::mini_btn(ui, "100%", dark).clicked() {
                canvas.zoom = 1.0;
            }
            if theme::mini_btn(ui, "+", dark).clicked() {
                canvas.zoom = (canvas.zoom + 0.1).min(1.35);
            }
            ui.label(
                RichText::new(format!("{:.0}%", canvas.zoom * 100.0))
                    .size(11.5)
                    .monospace()
                    .color(muted),
            );
            if theme::mini_btn(ui, "−", dark).clicked() {
                canvas.zoom = (canvas.zoom - 0.1).max(0.75);
            }
        });
    });

    ui.add_space(3.0);
    ui.horizontal_wrapped(|ui| {
        ui.spacing_mut().item_spacing = Vec2::new(6.0, 4.0);
        if theme::mini_btn(ui, "📄 生成交互式 MD 图谱", dark)
            .on_hover_text("生成含上下游特征、基因外显子与引物位置的可点击交互式 .md 图谱并打开白板预览")
            .clicked()
        {
            *on_interactive_md = true;
        }
        if theme::mini_btn(ui, "🧭 一键置入基因组浏览器", dark)
            .on_hover_text("将当前设计的引物作为彩色叠加轨道一键置入基因组浏览器")
            .clicked()
        {
            *on_send_browser = true;
        }
        ui.checkbox(
            auto_sync_md,
            RichText::new("设计后自动同步到白板 MD").size(11.5).color(muted),
        );
    });
}

/// Interactive DNA & Protein WT vs. Mutant comparison view for Point Mutation.
/// Supports both codon-aligned local window (±5 codons) and full-length CDS/Protein diff.
pub fn draw_dna_protein_comparison_panel(
    ui: &mut egui::Ui,
    res: &MutResult,
    item: &MutItem,
    show_full_seq: &mut bool,
    dark: bool,
) {
    let muted = theme::muted_color(dark);
    let (badge_bg, badge_fg, kind_zh) = match item.aa.kind.as_str() {
        "synonymous" => (theme::OK_BG, theme::OK_FG, "同义突变 (Synonymous)"),
        "nonsense" => (theme::BAD_BG, theme::BAD_FG, "无义/提前终止 (Nonsense)"),
        "stop_loss" => (theme::WARN_BG, theme::WARN_FG, "终止密码子丢失 (Stop-Loss)"),
        "missense" => (theme::WARN_BG, theme::WARN_FG, "错义突变 (Missense)"),
        _ => (theme::IGN_BG, theme::IGN_FG, "位点变更"),
    };

    theme::card_frame(dark).show(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.label(
                RichText::new(format!("🧬 DNA 与 蛋白对照 · {} ({})", item.mut_tag, item.aa.label))
                    .size(13.8)
                    .strong()
                    .color(if dark { Color32::WHITE } else { theme::NAVY }),
            );
            theme::chip(ui, kind_zh, badge_bg, badge_fg);
            if let Some(comp) = &item.seq_comparison {
                if !comp.wt_prop.is_empty() && !comp.mut_prop.is_empty() {
                    let prop_lbl = if comp.wt_prop == comp.mut_prop {
                        format!("理化性质不变: {}", comp.wt_prop)
                    } else {
                        format!("理化性质: {} → {}", comp.wt_prop, comp.mut_prop)
                    };
                    theme::chip(ui, &prop_lbl, theme::MK_BG, theme::MK_FG);
                }
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui
                    .selectable_label(*show_full_seq, "📜 全长 CDS/蛋白对照")
                    .clicked()
                {
                    *show_full_seq = true;
                }
                if ui
                    .selectable_label(!*show_full_seq, "🔬 局部密码子对照")
                    .clicked()
                {
                    *show_full_seq = false;
                }
            });
        });

        ui.add_space(6.0);

        if !*show_full_seq {
            if let Some(comp) = &item.seq_comparison {
                draw_local_codon_comparison(ui, comp, item, dark);
            } else {
                ui.label(
                    RichText::new("（当前突变位点位于不完整密码子区域，仅显示摘要）")
                        .size(12.0)
                        .color(muted),
                );
            }
        } else {
            draw_full_cds_protein_diff(ui, res, dark);
        }
    });
}

fn draw_local_codon_comparison(
    ui: &mut egui::Ui,
    comp: &MutSeqComparison,
    item: &MutItem,
    dark: bool,
) {
    let muted = theme::muted_color(dark);
    let base_fg = if dark {
        theme::TEXT_DARK
    } else {
        Color32::from_rgb(32, 44, 58)
    };
    let wt_hi_bg = if dark {
        Color32::from_rgb(24, 68, 92)
    } else {
        Color32::from_rgb(214, 240, 255)
    };
    let wt_hi_fg = if dark {
        Color32::from_rgb(125, 218, 255)
    } else {
        Color32::from_rgb(12, 92, 148)
    };
    let mut_hi_bg = if dark {
        Color32::from_rgb(96, 30, 36)
    } else {
        Color32::from_rgb(254, 224, 224)
    };
    let mut_hi_fg = if dark {
        Color32::from_rgb(255, 138, 142)
    } else {
        Color32::from_rgb(176, 28, 34)
    };
    let aa_same_fg = if dark {
        Color32::from_rgb(112, 214, 152)
    } else {
        Color32::from_rgb(28, 128, 72)
    };
    let pf_bg = if dark {
        Color32::from_rgb(24, 62, 46)
    } else {
        Color32::from_rgb(219, 244, 229)
    };
    let pf_fg = if dark {
        Color32::from_rgb(126, 226, 168)
    } else {
        Color32::from_rgb(22, 108, 62)
    };
    let pr_bg = if dark {
        Color32::from_rgb(26, 52, 82)
    } else {
        Color32::from_rgb(222, 236, 255)
    };
    let pr_fg = if dark {
        Color32::from_rgb(138, 198, 255)
    } else {
        Color32::from_rgb(22, 84, 168)
    };
    let mm_bg = if dark {
        Color32::from_rgb(86, 60, 18)
    } else {
        Color32::from_rgb(255, 240, 198)
    };
    let mm_fg = if dark {
        Color32::from_rgb(255, 206, 112)
    } else {
        Color32::from_rgb(148, 86, 8)
    };
    let dim_fg = if dark {
        Color32::from_rgb(104, 116, 130)
    } else {
        Color32::from_rgb(150, 160, 174)
    };

    let p_start = if comp.primer_start_cds > 0 {
        comp.primer_start_cds
    } else {
        comp.window_start_cds
    };
    let p_end = if comp.primer_end_cds > 0 {
        comp.primer_end_cds
    } else {
        comp.window_end_cds
    };
    let p_len = if comp.primer_len > 0 {
        comp.primer_len
    } else {
        item.pair.len
    };

    ui.label(
        RichText::new(format!(
            "引物对应密码子范围：CDS {}–{} bp（密码子 #{}–#{} · 与 {} / {} {} nt 逐碱基对齐：5'左臂 {} + 突变 {} + 3'右臂 {}）",
            p_start,
            p_end,
            comp.codons.first().map(|c| c.codon_pos).unwrap_or(1),
            comp.codons.last().map(|c| c.codon_pos).unwrap_or(1),
            item.name_f,
            item.name_r,
            p_len,
            item.pair.left_len,
            item.pair.mut_span_len.max(1),
            item.pair.right_len,
        ))
        .size(11.5)
        .color(muted),
    );
    if !comp.primer_left_overhang.is_empty()
        || !comp.primer_right_overhang.is_empty()
        || comp.crosses_intron
    {
        let mut hints = Vec::new();
        if !comp.primer_left_overhang.is_empty() {
            hints.push(format!("5'端延伸至CDS前 {} nt ({})", comp.primer_left_overhang.len(), comp.primer_left_overhang));
        }
        if !comp.primer_right_overhang.is_empty() {
            hints.push(format!("3'端延伸至CDS后 {} nt ({})", comp.primer_right_overhang.len(), comp.primer_right_overhang));
        }
        if comp.crosses_intron {
            hints.push("琥珀色碱基=引物跨外显子-内含子边界（基因组序列与剪接CDS不同）".to_string());
        }
        ui.label(
            RichText::new(format!("⚠ {}", hints.join(" · ")))
                .size(11.2)
                .color(mm_fg),
        );
    }
    ui.add_space(4.0);

    egui::Frame::new()
        .fill(if dark {
            Color32::from_rgb(22, 27, 35)
        } else {
            Color32::from_rgb(248, 250, 253)
        })
        .stroke(Stroke::new(1.0_f32, theme::border_color(dark)))
        .corner_radius(CornerRadius::same(8))
        .inner_margin(Margin::symmetric(10, 8))
        .show(ui, |ui| {
            egui::ScrollArea::horizontal()
                .id_salt(("mut_local_codon_scroll", item.idx, p_len, item.pair.mut_idx_f))
                .auto_shrink([false, true])
                .show(ui, |ui| {
                    egui::Grid::new(("mut_codon_matrix", item.idx))
                        .spacing([8.0, 4.0])
                        .show(ui, |ui| {
                            // Row 1: Codon coordinate ruler
                            ui.label(RichText::new("密码子 / CDS").size(11.2).strong().color(muted));
                            for c in &comp.codons {
                                let txt = format!("#{} ({})", c.codon_pos, c.cds_start_1based);
                                let rt = if c.is_mutated {
                                    RichText::new(txt).monospace().size(11.0).strong().color(mut_hi_fg)
                                } else {
                                    RichText::new(txt).monospace().size(10.8).color(muted)
                                };
                                ui.label(rt);
                            }
                            ui.end_row();

                            // Row 2: WT DNA (3-nt codon blocks)
                            ui.label(RichText::new("WT  DNA 5'→3'").size(11.5).strong().color(wt_hi_fg));
                            for c in &comp.codons {
                                let mut job = LayoutJob::default();
                                for (k, ch) in c.wt_codon.chars().enumerate() {
                                    let in_primer = c.primer_f_bases[k].is_some();
                                    let fmt = if c.is_base_mutated(k) {
                                        TextFormat {
                                            font_id: FontId::monospace(13.0),
                                            color: wt_hi_fg,
                                            background: wt_hi_bg,
                                            ..Default::default()
                                        }
                                    } else {
                                        TextFormat {
                                            font_id: FontId::monospace(12.5),
                                            color: if in_primer { base_fg } else { dim_fg },
                                            ..Default::default()
                                        }
                                    };
                                    job.append(&ch.to_string(), 0.0, fmt);
                                }
                                ui.label(job);
                            }
                            ui.end_row();

                            // Row 3: Mut DNA (3-nt codon blocks)
                            ui.label(RichText::new("Mut DNA 5'→3'").size(11.5).strong().color(mut_hi_fg));
                            for c in &comp.codons {
                                let mut job = LayoutJob::default();
                                for (k, ch) in c.mut_codon.chars().enumerate() {
                                    let in_primer = c.primer_f_bases[k].is_some();
                                    let fmt = if c.is_base_mutated(k) {
                                        TextFormat {
                                            font_id: FontId::monospace(13.0),
                                            color: mut_hi_fg,
                                            background: mut_hi_bg,
                                            ..Default::default()
                                        }
                                    } else {
                                        TextFormat {
                                            font_id: FontId::monospace(12.5),
                                            color: if in_primer { base_fg } else { dim_fg },
                                            ..Default::default()
                                        }
                                    };
                                    job.append(&ch.to_string(), 0.0, fmt);
                                }
                                ui.label(job);
                            }
                            ui.end_row();

                            // Row 4: Mut-F (5'→3') aligned directly to codons
                            ui.label(
                                RichText::new(format!("{} 5'→3'", item.name_f))
                                    .size(11.5)
                                    .strong()
                                    .color(pf_fg),
                            );
                            for c in &comp.codons {
                                let mut job = LayoutJob::default();
                                for k in 0..3 {
                                    if let Some(ch) = c.primer_f_bases[k] {
                                        let (fg, bg) = if c.is_base_mutated(k) {
                                            (mut_hi_fg, mut_hi_bg)
                                        } else if c.primer_mismatch_cds[k] {
                                            (mm_fg, mm_bg)
                                        } else {
                                            (pf_fg, pf_bg)
                                        };
                                        job.append(
                                            &ch.to_string(),
                                            0.0,
                                            TextFormat {
                                                font_id: FontId::monospace(12.8),
                                                color: fg,
                                                background: bg,
                                                ..Default::default()
                                            },
                                        );
                                    } else {
                                        job.append(
                                            "·",
                                            0.0,
                                            TextFormat {
                                                font_id: FontId::monospace(12.5),
                                                color: dim_fg,
                                                ..Default::default()
                                            },
                                        );
                                    }
                                }
                                ui.label(job);
                            }
                            ui.end_row();

                            // Row 5: Pairing indicator
                            ui.label(RichText::new("引物配对").size(11.0).color(muted));
                            for c in &comp.codons {
                                let mut job = LayoutJob::default();
                                for k in 0..3 {
                                    if c.is_base_mutated(k) {
                                        job.append(
                                            "↓",
                                            0.0,
                                            TextFormat {
                                                font_id: FontId::monospace(12.5),
                                                color: mut_hi_fg,
                                                ..Default::default()
                                            },
                                        );
                                    } else if c.primer_f_bases[k].is_some() {
                                        job.append(
                                            if c.primer_mismatch_cds[k] { "!" } else { "|" },
                                            0.0,
                                            TextFormat {
                                                font_id: FontId::monospace(11.5),
                                                color: if c.primer_mismatch_cds[k] { mm_fg } else { pf_fg },
                                                ..Default::default()
                                            },
                                        );
                                    } else {
                                        job.append(
                                            " ",
                                            0.0,
                                            TextFormat {
                                                font_id: FontId::monospace(11.5),
                                                color: dim_fg,
                                                ..Default::default()
                                            },
                                        );
                                    }
                                }
                                ui.label(job);
                            }
                            ui.end_row();

                            // Row 6: Mut-R (3'←5' complement) aligned directly beneath Mut-F
                            ui.label(
                                RichText::new(format!("{} 3'←5'", item.name_r))
                                    .size(11.5)
                                    .strong()
                                    .color(pr_fg),
                            );
                            for c in &comp.codons {
                                let mut job = LayoutJob::default();
                                for k in 0..3 {
                                    if let Some(ch) = c.primer_r_comp_bases[k] {
                                        let (fg, bg) = if c.is_base_mutated(k) {
                                            (mut_hi_fg, mut_hi_bg)
                                        } else if c.primer_mismatch_cds[k] {
                                            (mm_fg, mm_bg)
                                        } else {
                                            (pr_fg, pr_bg)
                                        };
                                        job.append(
                                            &ch.to_string(),
                                            0.0,
                                            TextFormat {
                                                font_id: FontId::monospace(12.8),
                                                color: fg,
                                                background: bg,
                                                ..Default::default()
                                            },
                                        );
                                    } else {
                                        job.append(
                                            "·",
                                            0.0,
                                            TextFormat {
                                                font_id: FontId::monospace(12.5),
                                                color: dim_fg,
                                                ..Default::default()
                                            },
                                        );
                                    }
                                }
                                ui.label(job);
                            }
                            ui.end_row();

                            // Row 7: WT Protein
                            ui.label(RichText::new("WT  蛋白 (AA)").size(11.5).strong().color(wt_hi_fg));
                            for c in &comp.codons {
                                let lbl = format!("{}({})", c.wt_aa3, c.wt_aa1);
                                let rt = if c.is_mutated {
                                    RichText::new(lbl)
                                        .monospace()
                                        .size(12.0)
                                        .strong()
                                        .color(wt_hi_fg)
                                        .background_color(wt_hi_bg)
                                } else {
                                    RichText::new(lbl).monospace().size(11.5).color(base_fg)
                                };
                                ui.label(rt);
                            }
                            ui.end_row();

                            // Row 8: Mut Protein
                            ui.label(RichText::new("Mut 蛋白 (AA)").size(11.5).strong().color(mut_hi_fg));
                            for c in &comp.codons {
                                let lbl = format!("{}({})", c.mut_aa3, c.mut_aa1);
                                let rt = if c.is_mutated {
                                    if c.wt_aa1 == c.mut_aa1 {
                                        RichText::new(format!("{} =", lbl))
                                            .monospace()
                                            .size(12.0)
                                            .strong()
                                            .color(aa_same_fg)
                                    } else {
                                        RichText::new(lbl)
                                            .monospace()
                                            .size(12.0)
                                            .strong()
                                            .color(mut_hi_fg)
                                            .background_color(mut_hi_bg)
                                    }
                                } else {
                                    RichText::new(lbl).monospace().size(11.5).color(muted)
                                };
                                ui.label(rt);
                            }
                            ui.end_row();
                        });
                });

            ui.add_space(5.0);
            ui.horizontal_wrapped(|ui| {
                ui.label(
                    RichText::new(format!(
                        "合成方向 5'→3' · {}：",
                        item.name_f
                    ))
                    .size(11.0)
                    .strong()
                    .color(pf_fg),
                );
                ui.add(
                    egui::Label::new(
                        RichText::new(&item.pair.mark_f)
                            .monospace()
                            .size(11.2)
                            .color(base_fg),
                    )
                    .selectable(true),
                );
                ui.label(RichText::new(" | ").size(11.0).color(muted));
                ui.label(
                    RichText::new(format!(
                        "{} (反向互补)：",
                        item.name_r
                    ))
                    .size(11.0)
                    .strong()
                    .color(pr_fg),
                );
                ui.add(
                    egui::Label::new(
                        RichText::new(&item.pair.mark_r)
                            .monospace()
                            .size(11.2)
                            .color(base_fg),
                    )
                    .selectable(true),
                );
            });
        });
}

fn draw_full_cds_protein_diff(ui: &mut egui::Ui, res: &MutResult, dark: bool) {
    let muted = theme::muted_color(dark);
    let base_fg = if dark {
        theme::TEXT_DARK
    } else {
        Color32::from_rgb(32, 44, 58)
    };
    let mut_hi_bg = if dark {
        Color32::from_rgb(96, 30, 36)
    } else {
        Color32::from_rgb(254, 224, 224)
    };
    let mut_hi_fg = if dark {
        Color32::from_rgb(255, 138, 142)
    } else {
        Color32::from_rgb(176, 28, 34)
    };

    let dna_diffs = res
        .wt_cds
        .bytes()
        .zip(res.mut_cds_all.bytes())
        .filter(|(a, b)| a != b)
        .count();
    let aa_diffs = res
        .wt_protein
        .chars()
        .zip(res.mut_protein_all.chars())
        .filter(|(a, b)| a != b)
        .count();

    ui.label(
        RichText::new(format!(
            "全长汇总：CDS {} bp（{} 处碱基突变） · 蛋白 {} aa（{} 处氨基酸变化）",
            res.wt_cds.len(),
            dna_diffs,
            res.wt_protein.len(),
            aa_diffs
        ))
        .size(12.0)
        .color(muted),
    );
    ui.add_space(4.0);

    let render_diff_blocks = |ui: &mut egui::Ui,
                              id_tag: &str,
                              label_a: &str,
                              label_b: &str,
                              seq_a: &str,
                              seq_b: &str,
                              chunk: usize| {
        let a_chars: Vec<char> = seq_a.chars().collect();
        let b_chars: Vec<char> = seq_b.chars().collect();
        let n = a_chars.len().min(b_chars.len());
        egui::ScrollArea::vertical()
            .id_salt(id_tag)
            .max_height(155.0)
            .auto_shrink([false, true])
            .show(ui, |ui| {
                let mut offset = 0usize;
                while offset < n {
                    let end = (offset + chunk).min(n);
                    let mut job = LayoutJob::default();
                    let norm = TextFormat {
                        font_id: FontId::monospace(11.3),
                        color: base_fg,
                        ..Default::default()
                    };
                    let dim = TextFormat {
                        font_id: FontId::monospace(11.3),
                        color: muted,
                        ..Default::default()
                    };
                    let hi = TextFormat {
                        font_id: FontId::monospace(11.5),
                        color: mut_hi_fg,
                        background: mut_hi_bg,
                        ..Default::default()
                    };

                    job.append(&format!("{:<6} {:>5} ", label_a, offset + 1), 0.0, dim.clone());
                    for i in offset..end {
                        let ch = a_chars[i].to_string();
                        if a_chars[i] != b_chars[i] {
                            job.append(&ch, 0.0, hi.clone());
                        } else {
                            job.append(&ch, 0.0, norm.clone());
                        }
                    }
                    job.append(&format!(" {:>5}\n", end), 0.0, dim.clone());

                    job.append(&format!("{:<6} {:>5} ", "Diff", ""), 0.0, dim.clone());
                    for i in offset..end {
                        if a_chars[i] != b_chars[i] {
                            job.append("✕", 0.0, hi.clone());
                        } else {
                            job.append("|", 0.0, dim.clone());
                        }
                    }
                    job.append("\n", 0.0, dim.clone());

                    job.append(&format!("{:<6} {:>5} ", label_b, offset + 1), 0.0, dim.clone());
                    for i in offset..end {
                        let ch = b_chars[i].to_string();
                        if a_chars[i] != b_chars[i] {
                            job.append(&ch, 0.0, hi.clone());
                        } else {
                            job.append(&ch, 0.0, norm.clone());
                        }
                    }
                    job.append(&format!(" {:>5}", end), 0.0, dim);

                    ui.add(egui::Label::new(job).selectable(true));
                    ui.add_space(4.0);
                    offset = end;
                }
            });
    };

    ui.columns(2, |cols| {
        cols[0].label(RichText::new("🧬 全长 DNA (CDS) 野生型 vs 突变型").size(12.0).strong());
        theme::code_frame(dark, false).show(&mut cols[0], |ui| {
            render_diff_blocks(ui, "mut_full_dna_diff", "WT", "Mut", &res.wt_cds, &res.mut_cds_all, 45);
        });
        cols[1].label(RichText::new("🧪 全长 蛋白 (AA) 野生型 vs 突变型").size(12.0).strong());
        theme::code_frame(dark, false).show(&mut cols[1], |ui| {
            render_diff_blocks(
                ui,
                "mut_full_aa_diff",
                "WT",
                "Mut",
                &res.wt_protein,
                &res.mut_protein_all,
                45,
            );
        });
    });
}
