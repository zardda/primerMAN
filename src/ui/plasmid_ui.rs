use crate::bio::auto_annotate::{
    auto_annotate_plasmid, load_custom_feature_templates, AutoAnnotateOptions, FeatureTemplate,
};
use crate::bio::plasmid_io::{
    choose_tick_step, export_plasmid_svg_filtered, group_restriction_cuts,
    layout_circular_cut_labels, layout_linear_cut_labels, load_plasmid_from_file,
    save_plasmid_to_file, GroupedCutSite,
};
use crate::bio::restriction::{analyze_restriction_sites, RestrictionAnalysisResult};
use crate::model::enzyme::RestrictionEnzyme;
use crate::model::plasmid::{FeatureKind, FeatureStrand, PlasmidDoc, PlasmidFeature, Topology};
use crate::model::sequence::SequenceDocument;
use crate::ui::app::{PrimerManApp, WorkspaceTab};
use crate::ui::tr;
use eframe::egui;
use std::collections::HashSet;

const COMMON_CLONING_ENZYMES: [&str; 24] = [
    "EcoRI", "BamHI", "HindIII", "XhoI", "XbaI", "KpnI", "SacI", "SalI", "PstI", "SpeI", "NotI",
    "NcoI", "NdeI", "BglII", "EcoRV", "SmaI", "ApaI", "ClaI", "NheI", "AgeI", "AvrII", "BsaI",
    "BsmBI", "BbsI",
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MapViewMode {
    Circular,
    Linear,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnzymeDisplayFilter {
    UniqueOnly,
    MaxTwoCuts,
    CustomSelected,
    SelectedAll,
    None,
}

pub struct PlasmidMapState {
    pub doc: PlasmidDoc,
    pub view_mode: MapViewMode,
    pub zoom: f32,
    pub rotation_deg: f32,
    pub linear_pan_frac: f32,
    pub enzyme_filter: EnzymeDisplayFilter,
    pub custom_enzymes: HashSet<String>,
    pub enzyme_search: String,
    pub show_enzyme_picker: bool,
    pub show_feature_labels: bool,
    pub show_ruler_ticks: bool,
    pub selected_feature_idx: Option<usize>,
    pub cached_cuts: Option<RestrictionAnalysisResult>,
    pub cuts_dirty: bool,

    // Auto-annotation options & user-loaded custom feature templates
    pub auto_opts: AutoAnnotateOptions,
    pub custom_templates: Vec<FeatureTemplate>,
    pub last_annotate_summary: String,

    // New/Edit feature editor fields
    pub feat_name_buf: String,
    pub feat_kind_buf: FeatureKind,
    pub feat_start_buf: String,
    pub feat_end_buf: String,
    pub feat_strand_buf: FeatureStrand,
    pub feat_note_buf: String,
}

impl Default for PlasmidMapState {
    fn default() -> Self {
        Self {
            doc: PlasmidDoc::demo_plasmid(),
            view_mode: MapViewMode::Circular,
            zoom: 1.0,
            rotation_deg: 0.0,
            linear_pan_frac: 0.0,
            enzyme_filter: EnzymeDisplayFilter::UniqueOnly,
            custom_enzymes: HashSet::new(),
            enzyme_search: String::new(),
            show_enzyme_picker: true,
            show_feature_labels: true,
            show_ruler_ticks: true,
            selected_feature_idx: Some(0),
            cached_cuts: None,
            cuts_dirty: true,
            auto_opts: AutoAnnotateOptions::default(),
            custom_templates: Vec::new(),
            last_annotate_summary: String::new(),
            feat_name_buf: "New_Feature".to_string(),
            feat_kind_buf: FeatureKind::Cds,
            feat_start_buf: "1".to_string(),
            feat_end_buf: "300".to_string(),
            feat_strand_buf: FeatureStrand::Forward,
            feat_note_buf: String::new(),
        }
    }
}

impl PlasmidMapState {
    pub fn load_plasmid(&mut self, doc: PlasmidDoc) {
        self.view_mode = if doc.topology == Topology::Linear {
            MapViewMode::Linear
        } else {
            MapViewMode::Circular
        };
        self.doc = doc;
        self.selected_feature_idx = if self.doc.features.is_empty() {
            None
        } else {
            Some(0)
        };
        self.cuts_dirty = true;
        self.zoom = 1.0;
        self.rotation_deg = 0.0;
        self.linear_pan_frac = 0.0;
    }

    pub fn open_plasmid_dialog(&mut self) -> Option<Result<String, String>> {
        let path = rfd::FileDialog::new()
            .add_filter(
                "Plasmids & Sequences (*.gb, *.gbk, *.dna, *.pmdna, *.fasta)",
                &["gb", "gbk", "genbank", "dna", "pmdna", "json", "fasta", "fa"],
            )
            .add_filter("All Files", &["*"])
            .pick_file()?;
        match load_plasmid_from_file(&path) {
            Ok(doc) => {
                let msg = format!(
                    "Loaded plasmid '{}' ({} bp, {}, {} features)",
                    doc.name,
                    doc.len(),
                    doc.topology.as_genbank_str(),
                    doc.features.len()
                );
                self.load_plasmid(doc);
                Some(Ok(msg))
            }
            Err(e) => Some(Err(e)),
        }
    }

    pub fn save_plasmid_dialog(&mut self, as_dna_json: bool) -> Option<Result<String, String>> {
        let default_ext = if as_dna_json { "dna" } else { "gb" };
        let base_name = self
            .doc
            .name
            .chars()
            .map(|c| {
                if c.is_alphanumeric() || c == '_' || c == '-' {
                    c
                } else {
                    '_'
                }
            })
            .collect::<String>();
        let fname = if base_name.is_empty() {
            format!("plasmid.{}", default_ext)
        } else {
            format!("{}.{}", base_name, default_ext)
        };
        let dialog = if as_dna_json {
            rfd::FileDialog::new()
                .set_file_name(fname)
                .add_filter("primerMAN Plasmid JSON (*.dna, *.pmdna)", &["dna", "pmdna"])
                .add_filter("GenBank (*.gb, *.gbk)", &["gb", "gbk"])
        } else {
            rfd::FileDialog::new()
                .set_file_name(fname)
                .add_filter("GenBank (*.gb, *.gbk)", &["gb", "gbk"])
                .add_filter("primerMAN Plasmid JSON (*.dna, *.pmdna)", &["dna", "pmdna"])
        };
        let path = dialog.save_file()?;
        match save_plasmid_to_file(&self.doc, &path) {
            Ok(()) => {
                self.doc.file_path = Some(path.clone());
                self.doc.dirty = false;
                Some(Ok(format!("Saved plasmid to {}", path.display())))
            }
            Err(e) => Some(Err(e)),
        }
    }

    fn ensure_cuts(&mut self, enzymes: &[RestrictionEnzyme]) {
        if self.cuts_dirty || self.cached_cuts.is_none() {
            // Scan all enzymes in the catalog so the user can freely check/uncheck any cutter on the plasmid map
            let mut all_en: Vec<RestrictionEnzyme> = enzymes.to_vec();
            for e in &mut all_en {
                e.selected = true;
            }
            let res = analyze_restriction_sites(&self.doc.sequence, 1, &all_en);
            // Seed custom enzyme set with common cloning cutters on first load if empty
            if self.custom_enzymes.is_empty() {
                for hit in &res.hits {
                    if hit.sites.len() == 1
                        && COMMON_CLONING_ENZYMES
                            .iter()
                            .any(|&c| c.eq_ignore_ascii_case(&hit.enzyme.name))
                    {
                        self.custom_enzymes.insert(hit.enzyme.name.clone());
                    }
                }
            }
            self.cached_cuts = Some(res);
            self.cuts_dirty = false;
        }
    }

    fn sync_editor_from_selected(&mut self) {
        if let Some(idx) = self.selected_feature_idx {
            if let Some(f) = self.doc.features.get(idx) {
                self.feat_name_buf = f.name.clone();
                self.feat_kind_buf = f.kind;
                self.feat_start_buf = f.start_1based.to_string();
                self.feat_end_buf = f.end_1based.to_string();
                self.feat_strand_buf = f.strand;
                self.feat_note_buf = f.note.clone();
            }
        }
    }
}

enum PlasmidUiAction {
    OpenFile,
    SaveGenBank,
    SaveDnaJson,
    ExportSvg,
    ImportActiveSeq,
    LoadCustomDb,
    SendToSeqManager,
    SendToPrimerDesign,
    SendToCloningDigest,
    SendToWhiteboard,
    Status(String, bool),
}

pub fn draw(app: &mut PrimerManApp, _ctx: &egui::Context, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    let dark = app.prefs.dark_mode;
    app.plasmid_map.ensure_cuts(&app.enzymes);
    let mut actions: Vec<PlasmidUiAction> = Vec::new();

    // -----------------------------------------------------------------------
    // Top Toolbar
    // -----------------------------------------------------------------------
    ui.horizontal_wrapped(|ui| {
        if ui
            .button(egui::RichText::new(tr(zh, "📂 Open .gb/.dna...", "📂 打开 .gb/.dna...")).strong())
            .clicked()
        {
            actions.push(PlasmidUiAction::OpenFile);
        }
        if ui
            .button(tr(zh, "💾 Save GenBank (.gb)", "💾 保存 GenBank (.gb)"))
            .clicked()
        {
            actions.push(PlasmidUiAction::SaveGenBank);
        }
        if ui
            .button(tr(zh, "💾 Save .dna (JSON)", "💾 保存 .dna (JSON)"))
            .clicked()
        {
            actions.push(PlasmidUiAction::SaveDnaJson);
        }
        if ui
            .button(tr(zh, "🖼 Export SVG", "🖼 导出矢量 SVG"))
            .clicked()
        {
            actions.push(PlasmidUiAction::ExportSvg);
        }

        ui.separator();

        if ui
            .selectable_label(
                app.plasmid_map.view_mode == MapViewMode::Circular,
                egui::RichText::new(tr(zh, "⭕ Circular", "⭕ 环状图谱")).strong(),
            )
            .clicked()
        {
            app.plasmid_map.view_mode = MapViewMode::Circular;
        }
        if ui
            .selectable_label(
                app.plasmid_map.view_mode == MapViewMode::Linear,
                egui::RichText::new(tr(zh, "📏 Linear", "📏 线性图谱")).strong(),
            )
            .clicked()
        {
            app.plasmid_map.view_mode = MapViewMode::Linear;
        }

        ui.separator();

        let topo_lbl = app.plasmid_map.doc.topology.label(zh);
        if ui
            .button(format!("🔁 {}", topo_lbl))
            .on_hover_text(tr(
                zh,
                "Toggle molecule topology between Circular and Linear",
                "切换当前分子拓扑属性（环状 / 线性）",
            ))
            .clicked()
        {
            app.plasmid_map.doc.topology = match app.plasmid_map.doc.topology {
                Topology::Circular => Topology::Linear,
                Topology::Linear => Topology::Circular,
            };
            app.plasmid_map.doc.dirty = true;
        }

        if ui
            .button(egui::RichText::new(tr(zh, "✨ Auto-Annotate", "✨ 自动特征注释")).strong())
            .on_hover_text(tr(
                zh,
                "Scan against built-in standard plasmid library + ORF detector + custom DB",
                "使用内置标准元件库 + 自动 ORF 扫描 + 自定义特征库一键注释质粒特征",
            ))
            .clicked()
        {
            let opts = app.plasmid_map.auto_opts.clone();
            let extra = app.plasmid_map.custom_templates.clone();
            let rep = auto_annotate_plasmid(&mut app.plasmid_map.doc, &opts, &extra);
            let msg = format!(
                "{}: +{} {} / +{} ORF ({} {})",
                tr(zh, "Auto-Annotate", "自动注释完成"),
                rep.added_library_features,
                tr(zh, "library", "标准元件"),
                rep.added_orf_features,
                rep.skipped_duplicates,
                tr(zh, "duplicates skipped", "重复跳过"),
            );
            app.plasmid_map.last_annotate_summary = msg.clone();
            actions.push(PlasmidUiAction::Status(msg, false));
        }

        ui.separator();

        if ui
            .button(tr(zh, "📥 From Active Seq", "📥 导入当前序列"))
            .clicked()
        {
            actions.push(PlasmidUiAction::ImportActiveSeq);
        }
        if ui
            .small_button(tr(zh, "Demo pUC19-EGFP", "载入示例质粒"))
            .clicked()
        {
            app.plasmid_map.load_plasmid(PlasmidDoc::demo_plasmid());
            actions.push(PlasmidUiAction::Status(
                tr(zh, "Loaded pUC19-EGFP demo plasmid.", "已载入 pUC19-EGFP 示例质粒。").to_string(),
                false,
            ));
        }
    });

    // Secondary filter & bridge strip
    ui.horizontal_wrapped(|ui| {
        ui.label(egui::RichText::new(tr(zh, "Name:", "质粒名:")).small());
        if ui
            .add(egui::TextEdit::singleline(&mut app.plasmid_map.doc.name).desired_width(150.0))
            .changed()
        {
            app.plasmid_map.doc.dirty = true;
        }
        ui.label(
            egui::RichText::new(format!(
                "{} bp · GC {:.1}% · {} {}",
                app.plasmid_map.doc.len(),
                app.plasmid_map.doc.gc_percent(),
                app.plasmid_map.doc.features.len(),
                tr(zh, "features", "个特征"),
            ))
            .small()
            .color(egui::Color32::GRAY),
        );

        ui.separator();
        ui.label(egui::RichText::new(tr(zh, "Enzymes:", "酶切标尺:")).small());
        let custom_lbl = format!(
            "{} ({})",
            tr(zh, "Custom", "自选内切酶"),
            app.plasmid_map.custom_enzymes.len()
        );
        for (mode, lbl) in [
            (EnzymeDisplayFilter::UniqueOnly, tr(zh, "Unique (1x)", "单切点(1x)").to_string()),
            (EnzymeDisplayFilter::MaxTwoCuts, tr(zh, "≤2 Cuts", "≤2切点").to_string()),
            (EnzymeDisplayFilter::CustomSelected, custom_lbl),
            (EnzymeDisplayFilter::SelectedAll, tr(zh, "All Cutters", "全部切点").to_string()),
            (EnzymeDisplayFilter::None, tr(zh, "Hide", "隐藏").to_string()),
        ] {
            if ui
                .selectable_label(app.plasmid_map.enzyme_filter == mode, lbl)
                .clicked()
            {
                app.plasmid_map.enzyme_filter = mode;
                if mode == EnzymeDisplayFilter::CustomSelected {
                    app.plasmid_map.show_enzyme_picker = true;
                }
            }
        }
        if ui
            .small_button(tr(zh, "✂ Pick Enzymes", "✂ 勾选内切酶"))
            .on_hover_text(tr(
                zh,
                "Open or focus the custom restriction enzyme picker on the right",
                "在右侧面板展开/折叠自定义内切酶勾选列表",
            ))
            .clicked()
        {
            app.plasmid_map.show_enzyme_picker = !app.plasmid_map.show_enzyme_picker;
            if app.plasmid_map.show_enzyme_picker {
                app.plasmid_map.enzyme_filter = EnzymeDisplayFilter::CustomSelected;
            }
        }
        ui.checkbox(
            &mut app.plasmid_map.show_feature_labels,
            tr(zh, "Labels", "特征名"),
        );
        ui.checkbox(
            &mut app.plasmid_map.show_ruler_ticks,
            tr(zh, "Ruler", "标尺"),
        );

        ui.separator();
        if ui.small_button("−").clicked() {
            app.plasmid_map.zoom = (app.plasmid_map.zoom / 1.15).clamp(0.55, 3.0);
        }
        ui.label(format!("{:.0}%", app.plasmid_map.zoom * 100.0));
        if ui.small_button("+").clicked() {
            app.plasmid_map.zoom = (app.plasmid_map.zoom * 1.15).clamp(0.55, 3.0);
        }
        if ui.small_button(tr(zh, "Reset", "重置")).clicked() {
            app.plasmid_map.zoom = 1.0;
            app.plasmid_map.rotation_deg = 0.0;
            app.plasmid_map.linear_pan_frac = 0.0;
        }

        ui.separator();
        if ui.small_button(tr(zh, "🧬 -> Cloning", "🧬 送至分子克隆")).clicked() {
            actions.push(PlasmidUiAction::SendToCloningDigest);
        }
        if ui.small_button(tr(zh, "🎯 -> Primer", "🎯 引物设计")).clicked() {
            actions.push(PlasmidUiAction::SendToPrimerDesign);
        }
        if ui.small_button(tr(zh, "📁 -> SeqMgr", "📁 序列管理")).clicked() {
            actions.push(PlasmidUiAction::SendToSeqManager);
        }
        if ui.small_button(tr(zh, "🗒 -> Whiteboard", "🗒 发至白板")).clicked() {
            actions.push(PlasmidUiAction::SendToWhiteboard);
        }
    });

    ui.separator();

    // -----------------------------------------------------------------------
    // Split Canvas (Left) + Feature & Enzyme Inspector (Right)
    // -----------------------------------------------------------------------
    let avail = ui.available_size();
    let inspector_w = if avail.x > 820.0 { 365.0 } else { (avail.x * 0.40).max(255.0) };
    let map_w = (avail.x - inspector_w - 10.0).max(280.0);
    let map_h = avail.y.max(380.0);

    ui.horizontal_top(|ui| {
        match app.plasmid_map.view_mode {
            MapViewMode::Circular => {
                draw_circular_map(&mut app.plasmid_map, ui, egui::vec2(map_w, map_h), dark, zh);
            }
            MapViewMode::Linear => {
                draw_linear_map(&mut app.plasmid_map, ui, egui::vec2(map_w, map_h), dark, zh);
            }
        }

        ui.separator();

        ui.allocate_ui_with_layout(
            egui::vec2(inspector_w - 6.0, map_h),
            egui::Layout::top_down(egui::Align::LEFT),
            |ui| {
                egui::ScrollArea::vertical()
                    .id_salt("plasmid_inspector_scroll")
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        draw_plasmid_inspector(&mut app.plasmid_map, ui, dark, zh, &mut actions);
                    });
            },
        );
    });

    for act in actions {
        execute_plasmid_action(app, act, zh);
    }
}

fn collect_grouped_cuts(state: &PlasmidMapState) -> Vec<GroupedCutSite> {
    let Some(res) = &state.cached_cuts else {
        return Vec::new();
    };
    match state.enzyme_filter {
        EnzymeDisplayFilter::None => Vec::new(),
        EnzymeDisplayFilter::UniqueOnly => group_restriction_cuts(res, 1, None),
        EnzymeDisplayFilter::MaxTwoCuts => group_restriction_cuts(res, 2, None),
        EnzymeDisplayFilter::CustomSelected => {
            group_restriction_cuts(res, 0, Some(&state.custom_enzymes))
        }
        EnzymeDisplayFilter::SelectedAll => group_restriction_cuts(res, 0, None),
    }
}

fn draw_circular_map(
    state: &mut PlasmidMapState,
    ui: &mut egui::Ui,
    size: egui::Vec2,
    dark: bool,
    zh: bool,
) {
    let (rect, response) = ui.allocate_exact_size(size, egui::Sense::click_and_drag());
    let painter = ui.painter_at(rect);

    let bg = if dark {
        egui::Color32::from_rgb(18, 22, 30)
    } else {
        egui::Color32::from_rgb(250, 252, 255)
    };
    let border = if dark {
        egui::Color32::from_rgb(52, 60, 74)
    } else {
        egui::Color32::from_rgb(214, 222, 234)
    };
    painter.rect_filled(rect, egui::CornerRadius::same(6), bg);
    painter.rect_stroke(
        rect,
        egui::CornerRadius::same(6),
        egui::Stroke::new(1.0_f32, border),
        egui::StrokeKind::Inside,
    );

    // Mouse wheel zoom & drag to rotate
    if response.hovered() {
        let scroll = ui.input(|i| i.raw_scroll_delta.y);
        if scroll.abs() > 0.1 {
            let factor = if scroll > 0.0 { 1.08 } else { 1.0 / 1.08 };
            state.zoom = (state.zoom * factor).clamp(0.55, 3.0);
        }
    }
    if response.dragged() {
        state.rotation_deg = (state.rotation_deg + response.drag_delta().x * 0.45) % 360.0;
    }

    let n = state.doc.len();
    if n == 0 {
        painter.text(
            rect.center(),
            egui::Align2::CENTER_CENTER,
            tr(zh, "Empty DNA sequence", "当前无 DNA 序列"),
            egui::FontId::proportional(15.0),
            egui::Color32::GRAY,
        );
        return;
    }

    let center = rect.center();
    let base_r = (rect.width().min(rect.height()) * 0.27 * state.zoom).clamp(64.0, 280.0);
    let rot_rad = state.rotation_deg.to_radians();

    let backbone_col = if dark {
        egui::Color32::from_rgb(148, 163, 184)
    } else {
        egui::Color32::from_rgb(51, 65, 85)
    };
    painter.circle_stroke(center, base_r, egui::Stroke::new(2.8_f32, backbone_col));

    // Coordinate ruler ticks
    if state.show_ruler_ticks {
        let step = choose_tick_step(n);
        let tick_col = if dark {
            egui::Color32::from_rgb(120, 134, 156)
        } else {
            egui::Color32::from_rgb(100, 116, 139)
        };
        let mut pos = 0usize;
        while pos < n {
            let ang = (pos as f32 / n as f32) * std::f32::consts::TAU
                - std::f32::consts::FRAC_PI_2
                + rot_rad;
            let dir = egui::vec2(ang.cos(), ang.sin());
            let p1 = center + dir * (base_r - 7.0);
            let p2 = center + dir * (base_r + 2.0);
            painter.line_segment([p1, p2], egui::Stroke::new(1.1_f32, tick_col));
            let lp = center + dir * (base_r - 20.0);
            let lbl = if pos == 0 {
                "1".to_string()
            } else {
                format!("{}", pos)
            };
            painter.text(
                lp,
                egui::Align2::CENTER_CENTER,
                lbl,
                egui::FontId::monospace(9.5),
                tick_col,
            );
            pos += step;
        }
    }

    // Draw feature arrow arcs and detect click hits
    let click_pos = if response.clicked() {
        response.interact_pointer_pos()
    } else {
        None
    };
    let hover_pos = response.hover_pos();
    let mut hovered_tip: Option<String> = None;
    let mut newly_selected: Option<usize> = None;

    for (idx, f) in state.doc.features.iter().enumerate() {
        let flen = f.len_bp(n);
        if flen == 0 {
            continue;
        }
        let s0 = f.start_1based.saturating_sub(1) as f32;
        let a0 = (s0 / n as f32) * std::f32::consts::TAU - std::f32::consts::FRAC_PI_2 + rot_rad;
        let sweep = ((flen as f32) / n as f32) * std::f32::consts::TAU;
        let a1 = a0 + sweep;

        let lane = (idx % 3) as f32;
        let r = match f.strand {
            FeatureStrand::Reverse => (base_r - 16.0 - lane * 13.0).max(28.0),
            _ => base_r + 16.0 + lane * 13.0,
        };
        let col = egui::Color32::from_rgb(f.color[0], f.color[1], f.color[2]);
        let is_sel = state.selected_feature_idx == Some(idx);
        let stroke_w = if is_sel { 11.5_f32 } else { 8.5_f32 };

        // Sample polyline arc
        let segs = ((sweep.abs() * r / 6.0).ceil() as usize).clamp(4, 96);
        let mut pts = Vec::with_capacity(segs + 1);
        for k in 0..=segs {
            let t = k as f32 / segs as f32;
            let a = a0 + sweep * t;
            pts.push(center + egui::vec2(a.cos(), a.sin()) * r);
        }
        if is_sel {
            painter.add(egui::Shape::line(
                pts.clone(),
                egui::Stroke::new(
                    stroke_w + 3.0,
                    if dark {
                        egui::Color32::WHITE
                    } else {
                        egui::Color32::from_rgb(15, 23, 42)
                    },
                ),
            ));
        }
        painter.add(egui::Shape::line(pts.clone(), egui::Stroke::new(stroke_w, col)));

        // Directional arrowhead triangle
        if f.strand != FeatureStrand::None && sweep > 0.04 {
            let tip_a = if f.strand == FeatureStrand::Forward {
                a1
            } else {
                a0
            };
            let tang = if f.strand == FeatureStrand::Forward {
                egui::vec2(-tip_a.sin(), tip_a.cos())
            } else {
                egui::vec2(tip_a.sin(), -tip_a.cos())
            };
            let rad = egui::vec2(tip_a.cos(), tip_a.sin());
            let tip_pt = center + rad * r + tang * 4.0;
            let base_pt = center + rad * r - tang * 7.0;
            let tri = vec![tip_pt, base_pt + rad * 6.5, base_pt - rad * 6.5];
            painter.add(egui::Shape::convex_polygon(tri, col, egui::Stroke::NONE));
        }

        // Feature label
        if state.show_feature_labels {
            let mid_a = a0 + sweep * 0.5;
            let lbl_r = base_r + 56.0 + lane * 13.0;
            let dir = egui::vec2(mid_a.cos(), mid_a.sin());
            let lp = center + dir * lbl_r;
            let align = if dir.x >= 0.0 {
                egui::Align2::LEFT_CENTER
            } else {
                egui::Align2::RIGHT_CENTER
            };
            painter.text(
                lp,
                align,
                &f.name,
                egui::FontId::proportional(if is_sel { 12.0 } else { 10.8 }),
                col,
            );
        }

        // Hit-testing on arc points
        if let Some(hp) = hover_pos {
            if pts.iter().any(|p| p.distance(hp) <= 8.0) {
                hovered_tip = Some(format!(
                    "{} [{}]  {}..{} ({} bp, strand {})\n{}",
                    f.name,
                    f.kind.label(zh),
                    f.start_1based,
                    f.end_1based,
                    flen,
                    f.strand.symbol(),
                    f.note
                ));
            }
        }
        if let Some(cp) = click_pos {
            if pts.iter().any(|p| p.distance(cp) <= 9.0) {
                newly_selected = Some(idx);
            }
        }
    }

    if let Some(sel) = newly_selected {
        state.selected_feature_idx = Some(sel);
        state.sync_editor_from_selected();
    }

    // Restriction enzyme collision-free 2-column elbow callouts
    let grouped_cuts = collect_grouped_cuts(state);
    let cut_line_col = if dark {
        egui::Color32::from_rgb(115, 138, 166)
    } else {
        egui::Color32::from_rgb(138, 156, 178)
    };
    let cut_txt_col = if dark {
        egui::Color32::from_rgb(212, 230, 252)
    } else {
        egui::Color32::from_rgb(15, 23, 42)
    };
    let pill_bg = if dark {
        egui::Color32::from_rgba_unmultiplied(20, 26, 36, 220)
    } else {
        egui::Color32::from_rgba_unmultiplied(250, 252, 255, 228)
    };
    let elbow_r = (base_r + 68.0).min((rect.width() * 0.5 - 92.0).max(base_r + 22.0));
    let placements = layout_circular_cut_labels(
        &grouped_cuts,
        n,
        rot_rad as f64,
        center.x as f64,
        center.y as f64,
        base_r as f64,
        elbow_r as f64,
        14.5,
        (rect.top() + 18.0) as f64,
        (rect.bottom() - 18.0) as f64,
    );
    let font_id = egui::FontId::monospace(9.8);
    for pl in &placements {
        let p_anchor = egui::pos2(pl.anchor_x as f32, pl.anchor_y as f32);
        let p_elbow = egui::pos2(pl.elbow_x as f32, pl.elbow_y as f32);
        let max_lx = rect.right() - 68.0;
        let min_lx = rect.left() + 68.0;
        let lx = (pl.label_x as f32).clamp(min_lx, max_lx);
        let ly = (pl.label_y as f32).clamp(rect.top() + 12.0, rect.bottom() - 12.0);
        let p_tip = egui::pos2(lx, ly);

        painter.add(egui::Shape::line(
            vec![p_anchor, p_elbow, p_tip],
            egui::Stroke::new(0.95_f32, cut_line_col),
        ));
        painter.circle_filled(p_anchor, 2.0, cut_line_col);

        let align = if pl.on_right {
            egui::Align2::LEFT_CENTER
        } else {
            egui::Align2::RIGHT_CENTER
        };
        let txt_pos = p_tip + egui::vec2(if pl.on_right { 4.0 } else { -4.0 }, 0.0);
        let est_w = (pl.label.chars().count() as f32 * 5.9 + 6.0).min(160.0);
        let pill_rect = if pl.on_right {
            egui::Rect::from_min_size(
                egui::pos2(txt_pos.x - 2.0, txt_pos.y - 6.5),
                egui::vec2(est_w, 13.0),
            )
        } else {
            egui::Rect::from_min_size(
                egui::pos2(txt_pos.x - est_w + 2.0, txt_pos.y - 6.5),
                egui::vec2(est_w, 13.0),
            )
        };
        painter.rect_filled(pill_rect, egui::CornerRadius::same(3), pill_bg);
        painter.text(txt_pos, align, &pl.label, font_id.clone(), cut_txt_col);

        if let Some(hp) = hover_pos {
            if pill_rect.expand(2.0).contains(hp) || p_anchor.distance(hp) <= 6.0 {
                if let Some(site) = grouped_cuts.iter().find(|g| g.pos_0based == pl.pos_0based) {
                    hovered_tip = Some(format!(
                        "{} @ {} bp\n{}",
                        site.enzyme_names.join(", "),
                        site.pos_0based + 1,
                        tr(zh, "Restriction cut site", "限制性内切酶切点")
                    ));
                }
            }
        }
    }

    // Central title & metadata badge
    let title_col = if dark {
        egui::Color32::from_rgb(236, 242, 250)
    } else {
        egui::Color32::from_rgb(15, 23, 42)
    };
    painter.text(
        center + egui::vec2(0.0, -10.0),
        egui::Align2::CENTER_CENTER,
        &state.doc.name,
        egui::FontId::proportional(17.0),
        title_col,
    );
    painter.text(
        center + egui::vec2(0.0, 12.0),
        egui::Align2::CENTER_CENTER,
        format!("{} bp | GC {:.1}%", n, state.doc.gc_percent()),
        egui::FontId::proportional(12.0),
        egui::Color32::GRAY,
    );
    painter.text(
        center + egui::vec2(0.0, 28.0),
        egui::Align2::CENTER_CENTER,
        state.doc.topology.label(zh),
        egui::FontId::proportional(10.5),
        egui::Color32::GRAY,
    );

    if let Some(tip) = hovered_tip {
        response.on_hover_text(tip);
    }
}

fn draw_linear_map(
    state: &mut PlasmidMapState,
    ui: &mut egui::Ui,
    size: egui::Vec2,
    dark: bool,
    zh: bool,
) {
    let (rect, response) = ui.allocate_exact_size(size, egui::Sense::click_and_drag());
    let painter = ui.painter_at(rect);

    let bg = if dark {
        egui::Color32::from_rgb(18, 22, 30)
    } else {
        egui::Color32::from_rgb(250, 252, 255)
    };
    let border = if dark {
        egui::Color32::from_rgb(52, 60, 74)
    } else {
        egui::Color32::from_rgb(214, 222, 234)
    };
    painter.rect_filled(rect, egui::CornerRadius::same(6), bg);
    painter.rect_stroke(
        rect,
        egui::CornerRadius::same(6),
        egui::Stroke::new(1.0_f32, border),
        egui::StrokeKind::Inside,
    );

    if response.hovered() {
        let scroll = ui.input(|i| i.raw_scroll_delta.y);
        if scroll.abs() > 0.1 {
            let factor = if scroll > 0.0 { 1.12 } else { 1.0 / 1.12 };
            state.zoom = (state.zoom * factor).clamp(1.0, 8.0);
        }
    }
    if response.dragged() {
        let span = 1.0 / state.zoom.max(1.0);
        state.linear_pan_frac = (state.linear_pan_frac - response.drag_delta().x / rect.width() * span)
            .clamp(0.0, (1.0 - span).max(0.0));
    }

    let n = state.doc.len();
    if n == 0 {
        return;
    }

    let pad_x = 34.0_f32;
    let track_left = rect.left() + pad_x;
    let track_w = (rect.width() - pad_x * 2.0).max(100.0);
    let backbone_y = rect.top() + (rect.height() * 0.50).clamp(150.0, rect.height() - 150.0);

    let vis_span = (1.0 / state.zoom.max(1.0)).clamp(0.05, 1.0);
    let vis_start = state.linear_pan_frac.clamp(0.0, (1.0 - vis_span).max(0.0));
    let bp_to_x = |bp0: f32| -> f32 {
        let frac = (bp0 / n as f32 - vis_start) / vis_span;
        track_left + frac * track_w
    };

    // Backbone bar
    let backbone_col = if dark {
        egui::Color32::from_rgb(148, 163, 184)
    } else {
        egui::Color32::from_rgb(51, 65, 85)
    };
    painter.line_segment(
        [
            egui::pos2(track_left, backbone_y),
            egui::pos2(track_left + track_w, backbone_y),
        ],
        egui::Stroke::new(3.0_f32, backbone_col),
    );

    // Ruler ticks
    if state.show_ruler_ticks {
        let step = choose_tick_step(((n as f32) * vis_span) as usize);
        let mut pos = 0usize;
        while pos <= n {
            let x = bp_to_x(pos as f32);
            if x >= track_left - 2.0 && x <= track_left + track_w + 2.0 {
                painter.line_segment(
                    [
                        egui::pos2(x, backbone_y - 5.0),
                        egui::pos2(x, backbone_y + 8.0),
                    ],
                    egui::Stroke::new(1.0_f32, egui::Color32::GRAY),
                );
                painter.text(
                    egui::pos2(x, backbone_y + 18.0),
                    egui::Align2::CENTER_CENTER,
                    if pos == 0 {
                        "1".to_string()
                    } else {
                        format!("{}", pos)
                    },
                    egui::FontId::monospace(9.5),
                    egui::Color32::GRAY,
                );
            }
            pos += step;
        }
    }

    // Collision-free restriction cut callouts above backbone
    let grouped_cuts = collect_grouped_cuts(state);
    let visible_items: Vec<(usize, f64, String)> = grouped_cuts
        .iter()
        .filter_map(|g| {
            let x = bp_to_x(g.pos_0based as f32);
            if x >= track_left && x <= track_left + track_w {
                Some((g.pos_0based, x as f64, g.label.clone()))
            } else {
                None
            }
        })
        .collect();
    let placements = layout_linear_cut_labels(
        &visible_items,
        6.1,
        14.0,
        (rect.left() + 8.0) as f64,
        (rect.right() - 8.0) as f64,
        10,
    );
    let max_lane = placements.iter().map(|p| p.lane).max().unwrap_or(0);
    let avail_above = (backbone_y - rect.top() - 44.0).max(52.0);
    let lane_step = (avail_above / (max_lane + 1) as f32).clamp(13.5, 19.0);
    let cut_line_col = if dark {
        egui::Color32::from_rgb(120, 144, 174)
    } else {
        egui::Color32::from_rgb(136, 154, 178)
    };
    let cut_txt_col = if dark {
        egui::Color32::from_rgb(208, 226, 250)
    } else {
        egui::Color32::from_rgb(15, 23, 42)
    };
    let pill_bg = if dark {
        egui::Color32::from_rgba_unmultiplied(20, 26, 36, 224)
    } else {
        egui::Color32::from_rgba_unmultiplied(250, 252, 255, 232)
    };
    for pl in &placements {
        let cut_x = pl.cut_x as f32;
        let lbl_x = pl.label_x as f32;
        let lane_y = (backbone_y - 20.0 - (pl.lane as f32) * lane_step).max(rect.top() + 34.0);
        if (lbl_x - cut_x).abs() > 1.5 {
            painter.add(egui::Shape::line(
                vec![
                    egui::pos2(cut_x, backbone_y),
                    egui::pos2(cut_x, lane_y + 6.5),
                    egui::pos2(lbl_x, lane_y + 6.5),
                ],
                egui::Stroke::new(0.9_f32, cut_line_col),
            ));
        } else {
            painter.line_segment(
                [egui::pos2(cut_x, backbone_y), egui::pos2(cut_x, lane_y + 6.5)],
                egui::Stroke::new(0.9_f32, cut_line_col),
            );
        }
        painter.circle_filled(egui::pos2(cut_x, backbone_y), 2.0, cut_line_col);
        let est_w = pl.label.chars().count() as f32 * 5.9 + 6.0;
        let pill_rect = egui::Rect::from_center_size(
            egui::pos2(lbl_x, lane_y),
            egui::vec2(est_w, 12.5),
        );
        painter.rect_filled(pill_rect, egui::CornerRadius::same(3), pill_bg);
        painter.text(
            egui::pos2(lbl_x, lane_y),
            egui::Align2::CENTER_CENTER,
            &pl.label,
            egui::FontId::monospace(9.5),
            cut_txt_col,
        );
    }

    // Features below backbone
    let click_pos = if response.clicked() {
        response.interact_pointer_pos()
    } else {
        None
    };
    let mut newly_selected = None;

    for (idx, f) in state.doc.features.iter().enumerate() {
        let lane = (idx % 5) as f32;
        let y = backbone_y + 34.0 + lane * 28.0;
        let col = egui::Color32::from_rgb(f.color[0], f.color[1], f.color[2]);
        let is_sel = state.selected_feature_idx == Some(idx);

        let segments: Vec<(usize, usize)> = if f.wraps_origin() {
            vec![(f.start_1based, n), (1, f.end_1based)]
        } else {
            vec![(f.start_1based, f.end_1based)]
        };

        for (s1, e1) in segments {
            let x0 = bp_to_x(s1.saturating_sub(1) as f32).clamp(track_left, track_left + track_w);
            let x1 = bp_to_x(e1 as f32).clamp(track_left, track_left + track_w);
            if x1 <= x0 + 1.0 {
                continue;
            }
            let frect = egui::Rect::from_min_max(egui::pos2(x0, y), egui::pos2(x1.max(x0 + 4.0), y + 14.0));
            painter.rect_filled(frect, egui::CornerRadius::same(3), col);
            if is_sel {
                painter.rect_stroke(
                    frect,
                    egui::CornerRadius::same(3),
                    egui::Stroke::new(2.0_f32, egui::Color32::WHITE),
                    egui::StrokeKind::Outside,
                );
            }
            if state.show_feature_labels {
                painter.text(
                    egui::pos2(x0 + 2.0, y - 6.0),
                    egui::Align2::LEFT_CENTER,
                    format!("{} ({})", f.name, f.strand.symbol()),
                    egui::FontId::proportional(10.0),
                    col,
                );
            }
            if let Some(cp) = click_pos {
                if frect.expand(3.0).contains(cp) {
                    newly_selected = Some(idx);
                }
            }
        }
    }

    if let Some(sel) = newly_selected {
        state.selected_feature_idx = Some(sel);
        state.sync_editor_from_selected();
    }

    // Header
    painter.text(
        egui::pos2(rect.left() + 14.0, rect.top() + 16.0),
        egui::Align2::LEFT_CENTER,
        format!(
            "{}  ({} bp | GC {:.1}% | {})",
            state.doc.name,
            n,
            state.doc.gc_percent(),
            state.doc.topology.label(zh)
        ),
        egui::FontId::proportional(13.0),
        if dark {
            egui::Color32::from_rgb(230, 238, 248)
        } else {
            egui::Color32::from_rgb(15, 23, 42)
        },
    );
}

fn draw_plasmid_inspector(
    state: &mut PlasmidMapState,
    ui: &mut egui::Ui,
    dark: bool,
    zh: bool,
    actions: &mut Vec<PlasmidUiAction>,
) {
    // 0. Custom Restriction Enzyme Display Selector
    let header_title = format!(
        "✂ {} ({})",
        tr(zh, "Custom Restriction Enzymes", "自定义内切酶显示选择"),
        state.custom_enzymes.len()
    );
    let arrow = if state.show_enzyme_picker { "▾" } else { "▸" };
    if ui
        .selectable_label(
            state.show_enzyme_picker,
            egui::RichText::new(format!("{} {}", arrow, header_title)).strong(),
        )
        .clicked()
    {
        state.show_enzyme_picker = !state.show_enzyme_picker;
    }
    if state.show_enzyme_picker {
        egui::Frame::new()
            .fill(if dark {
                egui::Color32::from_rgb(24, 30, 40)
            } else {
                egui::Color32::from_rgb(246, 249, 253)
            })
            .corner_radius(egui::CornerRadius::same(6))
            .inner_margin(egui::Margin::same(6))
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.label(tr(zh, "Filter:", "搜索:"));
                    ui.add(
                        egui::TextEdit::singleline(&mut state.enzyme_search)
                            .hint_text(tr(
                                zh,
                                "EcoRI, BamHI, GAATTC...",
                                "酶名或识别序列如 EcoRI / GAATTC",
                            ))
                            .desired_width((ui.available_width() - 48.0).max(110.0)),
                    );
                    if !state.enzyme_search.is_empty() && ui.small_button("✖").clicked() {
                        state.enzyme_search.clear();
                    }
                });

                // Collect cutting enzymes sorted by cut count (1x first) then name
                let mut cutters: Vec<(String, String, usize, usize)> = state
                    .cached_cuts
                    .as_ref()
                    .map(|res| {
                        res.hits
                            .iter()
                            .filter(|h| !h.sites.is_empty())
                            .map(|h| {
                                (
                                    h.enzyme.name.clone(),
                                    h.enzyme.recognition_seq.clone(),
                                    h.sites.len(),
                                    h.sites[0].pos_0based + 1,
                                )
                            })
                            .collect()
                    })
                    .unwrap_or_default();
                cutters.sort_by(|a, b| a.2.cmp(&b.2).then_with(|| a.0.cmp(&b.0)));

                ui.horizontal_wrapped(|ui| {
                    if ui
                        .small_button(tr(zh, "⭐ Common 6bp", "⭐ 常用6碱基"))
                        .clicked()
                    {
                        state.custom_enzymes.clear();
                        for (name, _, _, _) in &cutters {
                            if COMMON_CLONING_ENZYMES
                                .iter()
                                .any(|&c| c.eq_ignore_ascii_case(name))
                            {
                                state.custom_enzymes.insert(name.clone());
                            }
                        }
                        state.enzyme_filter = EnzymeDisplayFilter::CustomSelected;
                    }
                    if ui.small_button(tr(zh, "1x Unique", "全部单切点")).clicked() {
                        state.custom_enzymes.clear();
                        for (name, _, cnt, _) in &cutters {
                            if *cnt == 1 {
                                state.custom_enzymes.insert(name.clone());
                            }
                        }
                        state.enzyme_filter = EnzymeDisplayFilter::CustomSelected;
                    }
                    if ui.small_button(tr(zh, "All Cutters", "全选切点")).clicked() {
                        state.custom_enzymes =
                            cutters.iter().map(|(n, _, _, _)| n.clone()).collect();
                        state.enzyme_filter = EnzymeDisplayFilter::CustomSelected;
                    }
                    if ui.small_button(tr(zh, "Clear", "清空")).clicked() {
                        state.custom_enzymes.clear();
                        state.enzyme_filter = EnzymeDisplayFilter::CustomSelected;
                    }
                });

                let q = state.enzyme_search.trim().to_ascii_lowercase();
                let filtered: Vec<&(String, String, usize, usize)> = cutters
                    .iter()
                    .filter(|(name, seq, _, _)| {
                        q.is_empty()
                            || name.to_ascii_lowercase().contains(&q)
                            || seq.to_ascii_lowercase().contains(&q)
                    })
                    .collect();

                ui.label(
                    egui::RichText::new(format!(
                        "{}: {} | {}: {}",
                        tr(zh, "Matching cutters", "匹配有切点酶"),
                        filtered.len(),
                        tr(zh, "Selected", "已勾选"),
                        state.custom_enzymes.len()
                    ))
                    .small()
                    .color(egui::Color32::GRAY),
                );

                egui::ScrollArea::vertical()
                    .id_salt("plasmid_enzyme_chk_scroll")
                    .max_height(165.0)
                    .auto_shrink([false, true])
                    .show(ui, |ui| {
                        for (name, seq, cnt, first_bp) in filtered {
                            let mut checked = state.custom_enzymes.contains(name);
                            let lbl = if *cnt == 1 {
                                format!("{} (1x · {} · {} bp)", name, seq, first_bp)
                            } else {
                                format!("{} ({}x · {})", name, cnt, seq)
                            };
                            if ui.checkbox(&mut checked, lbl).changed() {
                                if checked {
                                    state.custom_enzymes.insert(name.clone());
                                } else {
                                    state.custom_enzymes.remove(name);
                                }
                                state.enzyme_filter = EnzymeDisplayFilter::CustomSelected;
                            }
                        }
                    });
            });
    }

    ui.separator();

    // 1. Auto-Annotation Configuration Card
    egui::CollapsingHeader::new(
        egui::RichText::new(tr(zh, "✨ Auto-Annotation Settings", "✨ 自动特征注释配置")).strong(),
    )
    .default_open(true)
    .show(ui, |ui| {
        ui.checkbox(
            &mut state.auto_opts.use_builtin_library,
            tr(
                zh,
                "Built-in standard library (39 promoters/ori/resistance/tags/att)",
                "内置标准质粒元件库（启动子/Ori/抗性/报告/标签/att）",
            ),
        );
        ui.horizontal(|ui| {
            ui.label(tr(zh, "Min Identity:", "最低相似度:"));
            let mut pct = (state.auto_opts.min_identity * 100.0) as f32;
            if ui
                .add(egui::Slider::new(&mut pct, 80.0..=100.0).suffix("%"))
                .changed()
            {
                state.auto_opts.min_identity = (pct as f64) / 100.0;
            }
        });
        ui.horizontal(|ui| {
            ui.checkbox(
                &mut state.auto_opts.detect_orfs,
                tr(zh, "Detect ORFs >=", "检测 ORF >="),
            );
            ui.add(egui::DragValue::new(&mut state.auto_opts.min_orf_aa).range(30..=1000));
            ui.label("aa");
        });
        ui.horizontal(|ui| {
            if ui
                .small_button(tr(zh, "📂 Load Custom Feature DB...", "📂 导入自定义特征库..."))
                .clicked()
            {
                actions.push(PlasmidUiAction::LoadCustomDb);
            }
            if !state.custom_templates.is_empty() {
                ui.label(
                    egui::RichText::new(format!("+{} custom", state.custom_templates.len()))
                        .small()
                        .color(egui::Color32::from_rgb(42, 157, 143)),
                );
            }
        });
        if !state.last_annotate_summary.is_empty() {
            ui.label(
                egui::RichText::new(&state.last_annotate_summary)
                    .small()
                    .color(egui::Color32::from_rgb(42, 157, 143)),
            );
        }
    });

    ui.separator();

    // 2. Feature Editor (Add / Update / Delete)
    ui.label(
        egui::RichText::new(tr(zh, "🏷 Feature Editor", "🏷 特征注释编辑器")).strong(),
    );
    ui.horizontal(|ui| {
        ui.label(tr(zh, "Name:", "名称:"));
        ui.add(egui::TextEdit::singleline(&mut state.feat_name_buf).desired_width(140.0));
        egui::ComboBox::from_id_salt("plasmid_feat_kind_cb")
            .selected_text(state.feat_kind_buf.label(zh))
            .width(120.0)
            .show_ui(ui, |ui| {
                for &k in FeatureKind::ALL {
                    ui.selectable_value(&mut state.feat_kind_buf, k, k.label(zh));
                }
            });
    });
    ui.horizontal(|ui| {
        ui.label(tr(zh, "Start:", "起:"));
        ui.add(egui::TextEdit::singleline(&mut state.feat_start_buf).desired_width(58.0));
        ui.label(tr(zh, "End:", "止:"));
        ui.add(egui::TextEdit::singleline(&mut state.feat_end_buf).desired_width(58.0));
        ui.selectable_value(&mut state.feat_strand_buf, FeatureStrand::Forward, "+");
        ui.selectable_value(&mut state.feat_strand_buf, FeatureStrand::Reverse, "-");
        ui.selectable_value(&mut state.feat_strand_buf, FeatureStrand::None, ".");
    });
    ui.horizontal(|ui| {
        ui.label(tr(zh, "Note:", "备注:"));
        ui.add(egui::TextEdit::singleline(&mut state.feat_note_buf).desired_width(240.0));
    });
    ui.horizontal(|ui| {
        if ui
            .button(tr(zh, "+ Add Feature", "+ 新增特征"))
            .clicked()
        {
            let s = state.feat_start_buf.trim().parse::<usize>().unwrap_or(1).max(1);
            let e = state
                .feat_end_buf
                .trim()
                .parse::<usize>()
                .unwrap_or(state.doc.len().max(1))
                .max(1);
            let id = state.doc.alloc_feature_id();
            let mut f = PlasmidFeature::new(
                id,
                state.feat_name_buf.trim().to_string(),
                state.feat_kind_buf,
                s.min(state.doc.len().max(1)),
                e.min(state.doc.len().max(1)),
                state.feat_strand_buf,
            );
            f.note = state.feat_note_buf.clone();
            state.doc.features.push(f);
            state.doc.sort_features();
            state.doc.dirty = true;
        }
        let has_sel = state
            .selected_feature_idx
            .map(|i| i < state.doc.features.len())
            .unwrap_or(false);
        if ui
            .add_enabled(has_sel, egui::Button::new(tr(zh, "Update", "更新选中")))
            .clicked()
        {
            if let Some(idx) = state.selected_feature_idx {
                let max_bp = state.doc.len().max(1);
                if let Some(f) = state.doc.features.get_mut(idx) {
                    f.name = state.feat_name_buf.trim().to_string();
                    f.kind = state.feat_kind_buf;
                    f.color = state.feat_kind_buf.default_rgb();
                    f.start_1based = state.feat_start_buf.trim().parse::<usize>().unwrap_or(1).clamp(1, max_bp);
                    f.end_1based = state.feat_end_buf.trim().parse::<usize>().unwrap_or(max_bp).clamp(1, max_bp);
                    f.strand = state.feat_strand_buf;
                    f.note = state.feat_note_buf.clone();
                    state.doc.dirty = true;
                }
            }
        }
        if ui
            .add_enabled(has_sel, egui::Button::new(tr(zh, "🗑 Delete", "🗑 删除")))
            .clicked()
        {
            if let Some(idx) = state.selected_feature_idx {
                if idx < state.doc.features.len() {
                    state.doc.features.remove(idx);
                    state.selected_feature_idx = None;
                    state.doc.dirty = true;
                }
            }
        }
    });

    ui.separator();

    // 3. Feature List Table
    let n = state.doc.len();
    ui.label(
        egui::RichText::new(format!(
            "📋 {} ({})",
            tr(zh, "Features", "特征列表"),
            state.doc.features.len()
        ))
        .strong(),
    );
    let mut clicked_idx = None;
    for (idx, f) in state.doc.features.iter().enumerate() {
        let is_sel = state.selected_feature_idx == Some(idx);
        let col = egui::Color32::from_rgb(f.color[0], f.color[1], f.color[2]);
        let bg = if is_sel {
            if dark {
                egui::Color32::from_rgb(36, 48, 66)
            } else {
                egui::Color32::from_rgb(226, 239, 255)
            }
        } else {
            egui::Color32::TRANSPARENT
        };
        egui::Frame::new()
            .fill(bg)
            .corner_radius(egui::CornerRadius::same(4))
            .inner_margin(egui::Margin::symmetric(5, 3))
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.colored_label(col, "■");
                    if ui
                        .selectable_label(
                            is_sel,
                            format!(
                                "{} [{}] {}..{} ({} bp)",
                                f.name,
                                f.strand.symbol(),
                                f.start_1based,
                                f.end_1based,
                                f.len_bp(n)
                            ),
                        )
                        .clicked()
                    {
                        clicked_idx = Some(idx);
                    }
                });
                if !f.note.is_empty() && is_sel {
                    ui.label(
                        egui::RichText::new(&f.note)
                            .small()
                            .color(egui::Color32::GRAY),
                    );
                }
            });
    }
    if let Some(idx) = clicked_idx {
        state.selected_feature_idx = Some(idx);
        state.sync_editor_from_selected();
    }
}

fn execute_plasmid_action(app: &mut PrimerManApp, action: PlasmidUiAction, zh: bool) {
    match action {
        PlasmidUiAction::OpenFile => {
            if let Some(res) = app.plasmid_map.open_plasmid_dialog() {
                match res {
                    Ok(m) => app.set_status(m, false),
                    Err(e) => app.set_status(e, true),
                }
            }
        }
        PlasmidUiAction::SaveGenBank => {
            if let Some(res) = app.plasmid_map.save_plasmid_dialog(false) {
                match res {
                    Ok(m) => app.set_status(m, false),
                    Err(e) => app.set_status(e, true),
                }
            }
        }
        PlasmidUiAction::SaveDnaJson => {
            if let Some(res) = app.plasmid_map.save_plasmid_dialog(true) {
                match res {
                    Ok(m) => app.set_status(m, false),
                    Err(e) => app.set_status(e, true),
                }
            }
        }
        PlasmidUiAction::ExportSvg => {
            let empty_set: HashSet<String> = HashSet::new();
            let (max_cuts, allowed_opt) = match app.plasmid_map.enzyme_filter {
                EnzymeDisplayFilter::UniqueOnly => (1, None),
                EnzymeDisplayFilter::MaxTwoCuts => (2, None),
                EnzymeDisplayFilter::CustomSelected => (0, Some(&app.plasmid_map.custom_enzymes)),
                EnzymeDisplayFilter::SelectedAll => (0, None),
                EnzymeDisplayFilter::None => (0, Some(&empty_set)),
            };
            let force_linear = app.plasmid_map.view_mode == MapViewMode::Linear;
            let svg = export_plasmid_svg_filtered(
                &app.plasmid_map.doc,
                app.plasmid_map.cached_cuts.as_ref(),
                max_cuts,
                allowed_opt,
                force_linear,
            );
            if let Some(path) = rfd::FileDialog::new()
                .set_file_name(format!("{}_map.svg", app.plasmid_map.doc.name))
                .add_filter("SVG Vector Image (*.svg)", &["svg"])
                .save_file()
            {
                match std::fs::write(&path, svg) {
                    Ok(()) => app.set_status(format!("Exported plasmid map SVG to {}", path.display()), false),
                    Err(e) => app.set_status(format!("SVG export failed: {}", e), true),
                }
            }
        }
        PlasmidUiAction::ImportActiveSeq => {
            if let Some(doc) = app.active_doc().cloned() {
                if let Some(dna) = doc.active_dna() {
                    let mut pdoc = PlasmidDoc::new(doc.name.clone(), dna, Topology::Circular);
                    pdoc.description = doc.header;
                    app.plasmid_map.load_plasmid(pdoc);
                    app.set_status(
                        format!(
                            "{} '{}'",
                            tr(zh, "Loaded active sequence into Plasmid Map:", "已导入当前序列至质粒图谱:"),
                            doc.name
                        ),
                        false,
                    );
                } else {
                    app.set_status(tr(zh, "Active sequence is not DNA.", "当前序列不是 DNA。"), true);
                }
            }
        }
        PlasmidUiAction::LoadCustomDb => {
            if let Some(path) = rfd::FileDialog::new()
                .add_filter("Feature DB (*.gb, *.gbk, *.dna, *.fasta)", &["gb", "gbk", "dna", "pmdna", "fasta", "fa"])
                .pick_file()
            {
                match load_custom_feature_templates(&path) {
                    Ok(tmpls) => {
                        let cnt = tmpls.len();
                        app.plasmid_map.custom_templates.extend(tmpls);
                        app.set_status(format!("Loaded {} custom feature template(s).", cnt), false);
                    }
                    Err(e) => app.set_status(e, true),
                }
            }
        }
        PlasmidUiAction::SendToSeqManager => {
            let pdoc = app.plasmid_map.doc.clone();
            let sdoc = SequenceDocument::new_dna(
                app.alloc_doc_id(),
                pdoc.name.clone(),
                format!("{} | {} bp | {}", pdoc.description, pdoc.len(), pdoc.topology.as_genbank_str()),
                pdoc.sequence,
            );
            app.push_document(sdoc);
            app.active_tab = WorkspaceTab::SequenceManager;
            app.set_status(format!("Sent '{}' to Sequence Manager.", pdoc.name), false);
        }
        PlasmidUiAction::SendToPrimerDesign => {
            let pdoc = app.plasmid_map.doc.clone();
            let sdoc = SequenceDocument::new_dna(
                app.alloc_doc_id(),
                pdoc.name.clone(),
                pdoc.description,
                pdoc.sequence,
            );
            app.push_document(sdoc);
            app.active_tab = WorkspaceTab::Primer;
            app.set_status(format!("Loaded '{}' into Primer Design.", pdoc.name), false);
        }
        PlasmidUiAction::SendToCloningDigest => {
            app.cloning.load_vector_plasmid(app.plasmid_map.doc.clone());
            app.active_tab = WorkspaceTab::Cloning;
            app.set_status(
                tr(zh, "Sent plasmid to Molecular Cloning workbench.", "已将质粒发送至分子克隆工作台。"),
                false,
            );
        }
        PlasmidUiAction::SendToWhiteboard => {
            let pdoc = app.plasmid_map.doc.clone();
            let feat_lines: String = pdoc
                .features
                .iter()
                .map(|f| format!("- **{}** ({}) `{}..{}` ({} bp)", f.name, f.kind.label(zh), f.start_1based, f.end_1based, f.len_bp(pdoc.len())))
                .collect::<Vec<_>>()
                .join("\n");
            app.whiteboard.freeform_md.push_str(&format!(
                "\n\n## 质粒图谱快照：{} ({} bp | {})\n\n{}\n",
                pdoc.name,
                pdoc.len(),
                pdoc.topology.label(zh),
                feat_lines
            ));
            app.whiteboard.freeform_dirty = true;
            app.active_tab = WorkspaceTab::Whiteboard;
            app.set_status(format!("Sent '{}' feature summary to Whiteboard.", pdoc.name), false);
        }
        PlasmidUiAction::Status(msg, is_err) => app.set_status(msg, is_err),
    }
}
