use crate::bio::auto_annotate::{
    auto_annotate_plasmid, load_custom_feature_templates, AutoAnnotateOptions, FeatureTemplate,
};
use crate::bio::cloning::{
    insert_between_restriction_sites, DualSiteInsertionResult, JunctionHomologyPrimer,
};
use crate::bio::plasmid_io::{
    choose_tick_step, export_plasmid_svg_filtered, group_restriction_cuts,
    layout_circular_cut_labels, layout_linear_cut_labels, load_plasmid_from_file,
    save_plasmid_to_file, GroupedCutSite,
};
use crate::bio::restriction::{analyze_restriction_sites, RestrictionAnalysisResult};
use crate::model::database::DatabasePrimer;
use crate::model::enzyme::RestrictionEnzyme;
use crate::model::iupac::{gc_percent, reverse_complement, sanitize_dna};
use crate::model::plasmid::{FeatureKind, FeatureStrand, PlasmidDoc, PlasmidFeature, Topology};
use crate::model::preferences::Preferences;
use crate::model::primer::PrimerStrand;
use crate::model::sequence::SequenceDocument;
use crate::model::whiteboard::{CardAnnotation, CardColor, CardKind, WhiteboardCard};
use crate::ui::app::{PrimerManApp, WorkspaceTab};
use crate::ui::tr;
use crate::ui::whiteboard_ui::WhiteboardViewMode;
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PlasmidDragMode {
    SelectRange,
    RotateOrPan,
}

impl Default for PlasmidDragMode {
    fn default() -> Self {
        Self::SelectRange
    }
}

pub struct PlasmidMapState {
    pub doc: PlasmidDoc,
    pub view_mode: MapViewMode,
    pub zoom: f32,
    pub rotation_deg: f32,
    pub linear_pan_frac: f32,
    pub drag_mode: PlasmidDragMode,
    pub drag_anchor_bp: Option<usize>,
    pub drag_last_angle: Option<f32>,
    pub drag_accum_rad: f32,
    pub selected_range: Option<(usize, usize)>,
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

    // Pull sequence to Whiteboard for screening
    pub show_pull_panel: bool,
    pub pull_start_bp: usize,
    pub pull_end_bp: usize,
    pub pull_revcomp: bool,
    pub pull_name_buf: String,
    pub pull_jump_to_wb: bool,
    pub pull_highlight_on_map: bool,

    // Dual restriction-site insertion + two junction homology-arm primer pairs
    pub show_insert_panel: bool,
    pub insert_site1_idx: usize,
    pub insert_site2_idx: usize,
    pub insert_replace_shorter: bool,
    pub insert_name_buf: String,
    pub insert_kind_buf: FeatureKind,
    pub insert_seq_buf: String,
    pub insert_revcomp: bool,
    pub insert_arm_len: usize,
    pub insert_target_tm: f64,
    pub undo_plasmid: Option<PlasmidDoc>,
    pub last_insert_result: Option<DualSiteInsertionResult>,
}

impl Default for PlasmidMapState {
    fn default() -> Self {
        let doc = PlasmidDoc::demo_plasmid();
        let default_end = doc.len().min(300).max(1);
        Self {
            doc,
            view_mode: MapViewMode::Circular,
            zoom: 1.0,
            rotation_deg: 0.0,
            linear_pan_frac: 0.0,
            drag_mode: PlasmidDragMode::SelectRange,
            drag_anchor_bp: None,
            drag_last_angle: None,
            drag_accum_rad: 0.0,
            selected_range: None,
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
            show_pull_panel: true,
            pull_start_bp: 1,
            pull_end_bp: default_end,
            pull_revcomp: false,
            pull_name_buf: String::new(),
            pull_jump_to_wb: false,
            pull_highlight_on_map: true,
            show_insert_panel: true,
            insert_site1_idx: 0,
            insert_site2_idx: 1,
            insert_replace_shorter: true,
            insert_name_buf: "Insert_GOI".to_string(),
            insert_kind_buf: FeatureKind::Cds,
            insert_seq_buf: String::new(),
            insert_revcomp: false,
            insert_arm_len: 20,
            insert_target_tm: 60.0,
            undo_plasmid: None,
            last_insert_result: None,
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
        let n = doc.len().max(1);
        self.doc = doc;
        self.selected_feature_idx = if self.doc.features.is_empty() {
            None
        } else {
            Some(0)
        };
        self.cuts_dirty = true;
        self.zoom = 1.0;
        self.rotation_deg = 0.0;
        self.drag_anchor_bp = None;
        self.drag_last_angle = None;
        self.drag_accum_rad = 0.0;
        self.selected_range = None;
        self.linear_pan_frac = 0.0;
        self.pull_start_bp = 1;
        self.pull_end_bp = n.min(300).max(1);
        self.insert_site1_idx = 0;
        self.insert_site2_idx = 1;
        self.undo_plasmid = None;
        self.last_insert_result = None;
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
    SendSelectionToPrimerDesign {
        name: String,
        desc: String,
        seq: String,
    },
    PullRegionToWhiteboard {
        name: String,
        seq: String,
        note: String,
        to_md_note: bool,
        jump: bool,
    },
    ImportInsertFromSeqMgr,
    ImportInsertFromWhiteboard,
    ExecuteDualSiteInsert {
        site1_name: String,
        site1_cut0: usize,
        site2_name: String,
        site2_cut0: usize,
    },
    UndoDualSiteInsert,
    SaveSinglePrimerCustom {
        name: String,
        strand: PrimerStrand,
        seq: String,
        notes: String,
    },
    SaveAllInsertPrimersToDb,
    SendSinglePrimerToWhiteboard {
        name: String,
        strand: PrimerStrand,
        seq: String,
        notes: String,
    },
    SendInsertResultToWhiteboard,
    CopyText(String, String),
    Status(String, bool),
}

pub fn draw(app: &mut PrimerManApp, ctx: &egui::Context, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    let dark = app.prefs.dark_mode;
    let prefs_snapshot = app.prefs.clone();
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
        ui.selectable_value(
            &mut app.plasmid_map.drag_mode,
            PlasmidDragMode::SelectRange,
            tr(zh, "🖱 Select", "🖱 拖拉选区"),
        )
        .on_hover_text(tr(
            zh,
            "Left-drag to select DNA sequence (Alt or right-drag rotates/pans)",
            "左键拖拽直接选中 DNA 序列（Alt+左键 / 右键拖拽旋转或平移）",
        ));
        ui.selectable_value(
            &mut app.plasmid_map.drag_mode,
            PlasmidDragMode::RotateOrPan,
            tr(zh, "🔄 Rotate/Pan", "🔄 旋转/平移"),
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
        if ui
            .selectable_label(
                app.plasmid_map.show_pull_panel,
                tr(zh, "✂ Pull -> WB", "✂ 拉取→白板"),
            )
            .clicked()
        {
            app.plasmid_map.show_pull_panel = !app.plasmid_map.show_pull_panel;
        }
        if ui
            .selectable_label(
                app.plasmid_map.show_insert_panel,
                tr(zh, "🧬 Dual-Site Insert", "🧬 双酶切插入"),
            )
            .clicked()
        {
            app.plasmid_map.show_insert_panel = !app.plasmid_map.show_insert_panel;
        }
    });

    ui.separator();

    // Live selected sequence action bar (shown whenever a user drags a range on Circular/Linear map)
    if let Some((s1, e1)) = app.plasmid_map.selected_range {
        let sel_seq = app.plasmid_map.doc.slice_circular_1based(s1, e1);
        let sel_len = sel_seq.len();
        let wraps = s1 > e1 && app.plasmid_map.doc.topology == Topology::Circular;
        let metrics = crate::model::whiteboard::compute_live_metrics(&sel_seq, &prefs_snapshot);
        let bar_bg = if dark {
            egui::Color32::from_rgb(18, 30, 48)
        } else {
            egui::Color32::from_rgb(239, 246, 255)
        };
        let bar_border = if dark {
            egui::Color32::from_rgb(56, 189, 248)
        } else {
            egui::Color32::from_rgb(125, 211, 252)
        };
        egui::Frame::new()
            .fill(bar_bg)
            .stroke(egui::Stroke::new(1.0_f32, bar_border))
            .corner_radius(egui::CornerRadius::same(6))
            .inner_margin(egui::Margin::symmetric(10, 5))
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.label(
                        egui::RichText::new(format!(
                            "✂ {}{}..{} ({} bp · GC {:.1}%)",
                            if wraps { "↻ " } else { "" },
                            s1,
                            e1,
                            sel_len,
                            metrics.gc_percent
                        ))
                        .strong()
                        .monospace()
                        .size(12.0),
                    );
                    if (12..=60).contains(&sel_len) {
                        let sl_tm = metrics
                            .tm_santalucia
                            .map(|v| format!(" / SL {v:.1}°C"))
                            .unwrap_or_default();
                        ui.label(
                            egui::RichText::new(format!(
                                "Tm {:.1}°C{}",
                                metrics.tm_breslauer, sl_tm
                            ))
                            .small()
                            .monospace(),
                        );
                    }
                    if ui.small_button(tr(zh, "Copy", "复制")).clicked() {
                        ctx.copy_text(sel_seq.clone());
                        app.set_status(format!("Copied {}..{} ({sel_len} bp).", s1, e1), false);
                    }
                    if ui.small_button(tr(zh, "Copy RC", "复制 RC")).clicked() {
                        let rc = crate::model::iupac::reverse_complement(&sel_seq);
                        ctx.copy_text(rc);
                        app.set_status(format!("Copied RC({}..{}) ({sel_len} bp).", s1, e1), false);
                    }
                    if ui.small_button(tr(zh, "→ Primer Design", "🎯 送入引物设计")).clicked() {
                        actions.push(PlasmidUiAction::SendSelectionToPrimerDesign {
                            name: format!("{}_{}_{}", app.plasmid_map.doc.name, s1, e1),
                            desc: format!("Selected from {} ({}..{}, {} bp)", app.plasmid_map.doc.name, s1, e1, sel_len),
                            seq: sel_seq.clone(),
                        });
                    }
                    if ui.small_button(tr(zh, "→ Whiteboard", "🗒 拉取到白板")).clicked() {
                        actions.push(PlasmidUiAction::PullRegionToWhiteboard {
                            name: format!("{}_{}_{}", app.plasmid_map.doc.name, s1, e1),
                            seq: sel_seq.clone(),
                            note: format!("Pulled by drag-select from {} ({}..{}, {} bp)", app.plasmid_map.doc.name, s1, e1, sel_len),
                            to_md_note: false,
                            jump: true,
                        });
                    }
                    if ui.small_button(tr(zh, "Save Feature", "🏷 存为新特征")).clicked() {
                        app.plasmid_map.feat_name_buf = format!("Region_{s1}_{e1}");
                        app.plasmid_map.feat_start_buf = s1.to_string();
                        app.plasmid_map.feat_end_buf = e1.to_string();
                        app.set_status(
                            tr(zh, "Filled coordinates into Feature Editor on the right.", "已将选区坐标填入右侧特征编辑器。"),
                            false,
                        );
                    }
                    if ui.small_button("✕").clicked() {
                        app.plasmid_map.selected_range = None;
                        app.plasmid_map.drag_anchor_bp = None;
                        app.plasmid_map.drag_last_angle = None;
                    }
                });
            });
        ui.add_space(4.0);
    }

    // -----------------------------------------------------------------------
    // Split Canvas (Left) + Feature & Enzyme Inspector (Right)
    // -----------------------------------------------------------------------
    let avail = ui.available_size();
    let inspector_w = if avail.x > 900.0 { 410.0 } else { (avail.x * 0.42).max(270.0) };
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
                        draw_plasmid_inspector(
                            &mut app.plasmid_map,
                            &prefs_snapshot,
                            ui,
                            dark,
                            zh,
                            &mut actions,
                        );
                    });
            },
        );
    });

    for act in actions {
        execute_plasmid_action(app, ctx, act, zh);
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

    // Mouse wheel zoom + drag-to-select (default) OR Alt/right/Rotate-mode rotation
    if response.hovered() {
        let scroll = ui.input(|i| i.raw_scroll_delta.y);
        if scroll.abs() > 0.1 {
            let factor = if scroll > 0.0 { 1.08 } else { 1.0 / 1.08 };
            state.zoom = (state.zoom * factor).clamp(0.55, 3.0);
        }
        if ui.input(|i| i.key_pressed(egui::Key::Escape)) {
            state.selected_range = None;
            state.drag_anchor_bp = None;
            state.drag_last_angle = None;
        }
    }
    let force_rotate = state.drag_mode == PlasmidDragMode::RotateOrPan
        || ui.input(|i| i.modifiers.alt)
        || response.dragged_by(egui::PointerButton::Secondary)
        || response.dragged_by(egui::PointerButton::Middle);
    if force_rotate && response.dragged() {
        state.rotation_deg = (state.rotation_deg + response.drag_delta().x * 0.45) % 360.0;
    } else if state.drag_mode == PlasmidDragMode::SelectRange {
        let angle_to_bp = |ang: f32| -> usize {
            let norm = (ang + std::f32::consts::FRAC_PI_2 - rot_rad)
                .rem_euclid(std::f32::consts::TAU);
            let idx0 = ((norm / std::f32::consts::TAU) * n as f32).floor() as usize;
            (idx0 % n) + 1
        };
        if response.drag_started_by(egui::PointerButton::Primary) {
            if let Some(pp) = response.interact_pointer_pos() {
                let ang = (pp.y - center.y).atan2(pp.x - center.x);
                let bp = angle_to_bp(ang);
                state.drag_anchor_bp = Some(bp);
                state.drag_last_angle = Some(ang);
                state.drag_accum_rad = 0.0;
                state.selected_range = Some((bp, bp));
                state.pull_start_bp = bp;
                state.pull_end_bp = bp;
                state.pull_highlight_on_map = true;
            }
        } else if response.dragged_by(egui::PointerButton::Primary) {
            if let (Some(anchor), Some(last_ang), Some(pp)) = (
                state.drag_anchor_bp,
                state.drag_last_angle,
                response.interact_pointer_pos(),
            ) {
                let ang = (pp.y - center.y).atan2(pp.x - center.x);
                let mut da = ang - last_ang;
                while da > std::f32::consts::PI {
                    da -= std::f32::consts::TAU;
                }
                while da < -std::f32::consts::PI {
                    da += std::f32::consts::TAU;
                }
                state.drag_accum_rad += da;
                state.drag_last_angle = Some(ang);
                let cur_bp = angle_to_bp(ang);
                let (s, e) = if state.doc.topology == Topology::Circular {
                    if state.drag_accum_rad >= 0.0 {
                        (anchor, cur_bp)
                    } else {
                        (cur_bp, anchor)
                    }
                } else {
                    (anchor.min(cur_bp), anchor.max(cur_bp))
                };
                state.selected_range = Some((s, e));
                state.pull_start_bp = s;
                state.pull_end_bp = e;
                state.pull_highlight_on_map = true;
            }
        }
        if response.drag_stopped() {
            state.drag_anchor_bp = None;
            state.drag_last_angle = None;
        }
    }

    let backbone_col = if dark {
        egui::Color32::from_rgb(148, 163, 184)
    } else {
        egui::Color32::from_rgb(51, 65, 85)
    };
    painter.circle_stroke(center, base_r, egui::Stroke::new(2.8_f32, backbone_col));

    // Optional translucent highlight arc for the pull-to-Whiteboard coordinate range
    if state.pull_highlight_on_map && state.pull_start_bp >= 1 && state.pull_end_bp >= 1 {
        let s1 = state.pull_start_bp.clamp(1, n);
        let e1 = state.pull_end_bp.clamp(1, n);
        let len_bp = if s1 <= e1 {
            e1 - s1 + 1
        } else if state.doc.topology == Topology::Circular {
            (n - s1 + 1) + e1
        } else {
            0
        };
        if len_bp > 0 {
            let s0 = (s1 - 1) as f32;
            let a0 =
                (s0 / n as f32) * std::f32::consts::TAU - std::f32::consts::FRAC_PI_2 + rot_rad;
            let sweep = ((len_bp as f32) / n as f32) * std::f32::consts::TAU;
            let segs = ((sweep.abs() * base_r / 6.0).ceil() as usize).clamp(4, 96);
            let mut hpts = Vec::with_capacity(segs + 1);
            for k in 0..=segs {
                let a = a0 + sweep * (k as f32 / segs as f32);
                hpts.push(center + egui::vec2(a.cos(), a.sin()) * base_r);
            }
            painter.add(egui::Shape::line(
                hpts,
                egui::Stroke::new(
                    13.0_f32,
                    egui::Color32::from_rgba_unmultiplied(14, 165, 233, if dark { 72 } else { 58 }),
                ),
            ));
        }
    }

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
    let x_to_bp1 = |px: f32| -> usize {
        let frac = ((px - track_left) / track_w).clamp(0.0, 1.0);
        let bp0 = ((vis_start + frac * vis_span) * n as f32).floor() as usize;
        bp0.min(n.saturating_sub(1)) + 1
    };

    if response.hovered() {
        let scroll = ui.input(|i| i.raw_scroll_delta.y);
        if scroll.abs() > 0.1 {
            let factor = if scroll > 0.0 { 1.12 } else { 1.0 / 1.12 };
            state.zoom = (state.zoom * factor).clamp(1.0, 8.0);
        }
        if ui.input(|i| i.key_pressed(egui::Key::Escape)) {
            state.selected_range = None;
            state.drag_anchor_bp = None;
        }
    }
    let force_pan = state.drag_mode == PlasmidDragMode::RotateOrPan
        || ui.input(|i| i.modifiers.alt)
        || response.dragged_by(egui::PointerButton::Secondary)
        || response.dragged_by(egui::PointerButton::Middle);
    if force_pan && response.dragged() {
        let span = 1.0 / state.zoom.max(1.0);
        state.linear_pan_frac = (state.linear_pan_frac - response.drag_delta().x / rect.width() * span)
            .clamp(0.0, (1.0 - span).max(0.0));
    } else if state.drag_mode == PlasmidDragMode::SelectRange {
        if response.drag_started_by(egui::PointerButton::Primary) {
            if let Some(pp) = response.interact_pointer_pos() {
                let bp = x_to_bp1(pp.x);
                state.drag_anchor_bp = Some(bp);
                state.selected_range = Some((bp, bp));
                state.pull_start_bp = bp;
                state.pull_end_bp = bp;
                state.pull_highlight_on_map = true;
            }
        } else if response.dragged_by(egui::PointerButton::Primary) {
            if let (Some(anchor), Some(pp)) = (state.drag_anchor_bp, response.interact_pointer_pos()) {
                let cur_bp = x_to_bp1(pp.x);
                let (s, e) = (anchor.min(cur_bp), anchor.max(cur_bp));
                state.selected_range = Some((s, e));
                state.pull_start_bp = s;
                state.pull_end_bp = e;
                state.pull_highlight_on_map = true;
            }
        }
        if response.drag_stopped() {
            state.drag_anchor_bp = None;
        }
    }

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

    // Optional highlight band for pull-to-Whiteboard coordinate range
    if state.pull_highlight_on_map && state.pull_start_bp >= 1 && state.pull_end_bp >= 1 {
        let s1 = state.pull_start_bp.clamp(1, n);
        let e1 = state.pull_end_bp.clamp(1, n);
        let segs: Vec<(usize, usize)> = if s1 <= e1 {
            vec![(s1, e1)]
        } else if state.doc.topology == Topology::Circular {
            vec![(s1, n), (1, e1)]
        } else {
            Vec::new()
        };
        let fill = egui::Color32::from_rgba_unmultiplied(14, 165, 233, if dark { 72 } else { 52 });
        for (a, b) in segs {
            let x0 = bp_to_x(a.saturating_sub(1) as f32).clamp(track_left, track_left + track_w);
            let x1 = bp_to_x(b as f32).clamp(track_left, track_left + track_w);
            if x1 > x0 + 1.0 {
                let hrect = egui::Rect::from_min_max(
                    egui::pos2(x0, backbone_y - 9.0),
                    egui::pos2(x1, backbone_y + 9.0),
                );
                painter.rect_filled(hrect, egui::CornerRadius::same(2), fill);
            }
        }
    }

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

fn collect_insert_cut_options(state: &PlasmidMapState) -> Vec<(String, usize, usize)> {
    let mut out: Vec<(String, usize, usize)> = state
        .cached_cuts
        .as_ref()
        .map(|res| {
            let mut v = Vec::new();
            for h in &res.hits {
                let cnt = h.sites.len();
                if cnt == 0 || cnt > 4 {
                    continue;
                }
                for s in &h.sites {
                    v.push((h.enzyme.name.clone(), s.pos_0based, cnt));
                }
            }
            v
        })
        .unwrap_or_default();
    // Sort: common cloning unique cutters first, then 1x cutters, then by position
    out.sort_by(|a, b| {
        let ca = a.2 == 1 && COMMON_CLONING_ENZYMES.iter().any(|&c| c.eq_ignore_ascii_case(&a.0));
        let cb = b.2 == 1 && COMMON_CLONING_ENZYMES.iter().any(|&c| c.eq_ignore_ascii_case(&b.0));
        cb.cmp(&ca)
            .then_with(|| a.2.cmp(&b.2))
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.0.cmp(&b.0))
    });
    out
}

fn draw_junction_primer_row(
    ui: &mut egui::Ui,
    p: &JunctionHomologyPrimer,
    dark: bool,
    zh: bool,
    actions: &mut Vec<PlasmidUiAction>,
) {
    let arm_col = if dark {
        egui::Color32::from_rgb(255, 196, 112)
    } else {
        egui::Color32::from_rgb(176, 92, 12)
    };
    let core_col = if dark {
        egui::Color32::from_rgb(125, 224, 178)
    } else {
        egui::Color32::from_rgb(20, 120, 74)
    };
    ui.vertical(|ui| {
        ui.horizontal_wrapped(|ui| {
            ui.label(egui::RichText::new(&p.name).strong().size(11.6));
            ui.label(egui::RichText::new(&p.junction).small().color(egui::Color32::GRAY));
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui
                    .small_button(tr(zh, "WB", "白板"))
                    .on_hover_text(tr(zh, "Send primer to Whiteboard Canvas", "将该引物发送至白板画布"))
                    .clicked()
                {
                    actions.push(PlasmidUiAction::SendSinglePrimerToWhiteboard {
                        name: p.name.clone(),
                        strand: p.strand,
                        seq: p.full_seq.clone(),
                        notes: format!(
                            "{} | {} | Arm {} bp + Core {} bp | Core Tm {:.1}°C",
                            p.role, p.junction, p.homology_len, p.anneal_len, p.anneal_tm_c
                        ),
                    });
                }
                if ui
                    .small_button(tr(zh, "DB…", "命名入库…"))
                    .on_hover_text(tr(zh, "Save primer to Primer DB with custom name", "自定义名称存入引物库"))
                    .clicked()
                {
                    actions.push(PlasmidUiAction::SaveSinglePrimerCustom {
                        name: p.name.clone(),
                        strand: p.strand,
                        seq: p.full_seq.clone(),
                        notes: format!(
                            "{} | {} | Core Tm {:.1}°C, Full Tm {:.1}°C, GC {:.1}%",
                            p.role, p.junction, p.anneal_tm_c, p.full_tm_c, p.gc_percent
                        ),
                    });
                }
                if ui
                    .small_button("📋")
                    .on_hover_text(tr(zh, "Copy 5'→3' sequence", "复制 5'→3' 序列"))
                    .clicked()
                {
                    actions.push(PlasmidUiAction::CopyText(
                        p.full_seq.clone(),
                        format!("已复制 {} ({} nt)", p.name, p.full_seq.len()),
                    ));
                }
            });
        });

        let mut job = egui::text::LayoutJob::default();
        job.append(
            &p.homology_arm_5p,
            0.0,
            egui::TextFormat {
                font_id: egui::FontId::monospace(10.8),
                color: arm_col,
                ..Default::default()
            },
        );
        job.append(
            &p.anneal_core_3p,
            0.0,
            egui::TextFormat {
                font_id: egui::FontId::monospace(10.8),
                color: core_col,
                ..Default::default()
            },
        );
        ui.add(egui::Label::new(job).selectable(true).wrap());

        ui.label(
            egui::RichText::new(format!(
                "{} nt (臂{} + 核心{}) · 核心Tm {:.1}°C · 全长Tm {:.1}°C · GC {:.1}% · 发夹ΔG {:.1}",
                p.full_seq.len(),
                p.homology_len,
                p.anneal_len,
                p.anneal_tm_c,
                p.full_tm_c,
                p.gc_percent,
                p.hairpin_dg
            ))
            .size(10.2)
            .color(egui::Color32::GRAY),
        );
    });
}

fn draw_plasmid_inspector(
    state: &mut PlasmidMapState,
    _prefs: &Preferences,
    ui: &mut egui::Ui,
    dark: bool,
    zh: bool,
    actions: &mut Vec<PlasmidUiAction>,
) {
    let cut_options = collect_insert_cut_options(state);
    if !cut_options.is_empty() {
        state.insert_site1_idx = state.insert_site1_idx.min(cut_options.len() - 1);
        state.insert_site2_idx = state.insert_site2_idx.min(cut_options.len() - 1);
        if state.insert_site1_idx == state.insert_site2_idx && cut_options.len() > 1 {
            state.insert_site2_idx = (state.insert_site1_idx + 1) % cut_options.len();
        }
    }

    // Panel A: Pull Sequence Region from Plasmid to Whiteboard for Screening
    let pull_arrow = if state.show_pull_panel { "▾" } else { "▸" };
    if ui
        .selectable_label(
            state.show_pull_panel,
            egui::RichText::new(format!(
                "{} ✂ {}",
                pull_arrow,
                tr(zh, "Pull Region to Whiteboard (Screening)", "从质粒拉取序列至白板筛选")
            ))
            .strong(),
        )
        .clicked()
    {
        state.show_pull_panel = !state.show_pull_panel;
    }
    if state.show_pull_panel {
        let n = state.doc.len().max(1);
        state.pull_start_bp = state.pull_start_bp.clamp(1, n);
        state.pull_end_bp = state.pull_end_bp.clamp(1, n);
        egui::Frame::new()
            .fill(if dark {
                egui::Color32::from_rgb(20, 32, 42)
            } else {
                egui::Color32::from_rgb(240, 249, 255)
            })
            .stroke(egui::Stroke::new(
                1.0_f32,
                if dark {
                    egui::Color32::from_rgb(38, 86, 114)
                } else {
                    egui::Color32::from_rgb(186, 230, 253)
                },
            ))
            .corner_radius(egui::CornerRadius::same(6))
            .inner_margin(egui::Margin::same(6))
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.label(tr(zh, "Start:", "起:"));
                    ui.add(egui::DragValue::new(&mut state.pull_start_bp).range(1..=n));
                    ui.label(tr(zh, "End:", "止:"));
                    ui.add(egui::DragValue::new(&mut state.pull_end_bp).range(1..=n));
                    ui.checkbox(&mut state.pull_revcomp, tr(zh, "RevComp", "反向互补"));
                    ui.checkbox(&mut state.pull_highlight_on_map, tr(zh, "Highlight", "高亮"));
                });
                ui.horizontal_wrapped(|ui| {
                    ui.label(tr(zh, "Card Name:", "名称:"));
                    ui.add(
                        egui::TextEdit::singleline(&mut state.pull_name_buf)
                            .desired_width(140.0)
                            .hint_text(format!("{}_{}_{}", state.doc.name, state.pull_start_bp, state.pull_end_bp)),
                    );
                    if ui
                        .small_button(tr(zh, "📍 Selected Feat", "📍 取选中特征"))
                        .clicked()
                    {
                        if let Some(f) = state
                            .selected_feature_idx
                            .and_then(|i| state.doc.features.get(i))
                        {
                            state.pull_start_bp = f.start_1based.clamp(1, n);
                            state.pull_end_bp = f.end_1based.clamp(1, n);
                            state.pull_revcomp = f.strand == FeatureStrand::Reverse;
                            state.pull_name_buf = format!("{}_{}", state.doc.name, f.name);
                        }
                    }
                    if cut_options.len() >= 2
                        && ui
                            .small_button(tr(zh, "✂ Cut Interval", "✂ 取双酶切区间"))
                            .clicked()
                    {
                        let s1 = &cut_options[state.insert_site1_idx];
                        let s2 = &cut_options[state.insert_site2_idx];
                        state.pull_start_bp = (s1.1 + 1).clamp(1, n);
                        state.pull_end_bp = (s2.1 + 1).clamp(1, n);
                        state.pull_revcomp = false;
                        state.pull_name_buf = format!("{}_{}_{}", state.doc.name, s1.0, s2.0);
                    }
                });

                let mut pulled_seq =
                    state.doc.slice_circular_1based(state.pull_start_bp, state.pull_end_bp);
                if state.pull_revcomp {
                    pulled_seq = reverse_complement(&pulled_seq);
                }
                let gc = gc_percent(&pulled_seq);
                let preview = if pulled_seq.len() > 28 {
                    format!(
                        "5'-{}…{}-3'",
                        &pulled_seq[..14],
                        &pulled_seq[pulled_seq.len() - 10..]
                    )
                } else {
                    format!("5'-{}-3'", pulled_seq)
                };
                ui.label(
                    egui::RichText::new(format!(
                        "{} bp · GC {:.1}% · {}",
                        pulled_seq.len(),
                        gc,
                        preview
                    ))
                    .monospace()
                    .size(10.6)
                    .color(egui::Color32::GRAY),
                );
                ui.horizontal_wrapped(|ui| {
                    ui.checkbox(&mut state.pull_jump_to_wb, tr(zh, "Jump to WB", "跳转白板"));
                    let can_pull = !pulled_seq.is_empty();
                    let label_name = if state.pull_name_buf.trim().is_empty() {
                        format!(
                            "{}_{}_{}{}",
                            state.doc.name,
                            state.pull_start_bp,
                            state.pull_end_bp,
                            if state.pull_revcomp { "_rc" } else { "" }
                        )
                    } else {
                        state.pull_name_buf.trim().to_string()
                    };
                    let note = format!(
                        "Pulled from {} ({}..{} bp, {} bp, GC {:.1}%{})",
                        state.doc.name,
                        state.pull_start_bp,
                        state.pull_end_bp,
                        pulled_seq.len(),
                        gc,
                        if state.pull_revcomp { ", revcomp" } else { "" }
                    );
                    if ui
                        .add_enabled(
                            can_pull,
                            egui::Button::new(tr(zh, "📌 Pull to Canvas", "📌 拉取到白板画布")),
                        )
                        .clicked()
                    {
                        actions.push(PlasmidUiAction::PullRegionToWhiteboard {
                            name: label_name.clone(),
                            seq: pulled_seq.clone(),
                            note: note.clone(),
                            to_md_note: false,
                            jump: state.pull_jump_to_wb,
                        });
                    }
                    if ui
                        .add_enabled(
                            can_pull,
                            egui::Button::new(tr(zh, "📄 Append to Note", "📄 追加到白板笔记")),
                        )
                        .clicked()
                    {
                        actions.push(PlasmidUiAction::PullRegionToWhiteboard {
                            name: label_name,
                            seq: pulled_seq,
                            note,
                            to_md_note: true,
                            jump: state.pull_jump_to_wb,
                        });
                    }
                });
            });
    }

    ui.separator();

    // Panel B: Dual Restriction-Site Insertion + Map Update + Two Pairs of Junction Homology-Arm Primers
    let ins_arrow = if state.show_insert_panel { "▾" } else { "▸" };
    if ui
        .selectable_label(
            state.show_insert_panel,
            egui::RichText::new(format!(
                "{} 🧬 {}",
                ins_arrow,
                tr(
                    zh,
                    "Dual-Site Insert & Homology-Arm Primers",
                    "双酶切位点插入 & 连接处同源臂引物"
                )
            ))
            .strong(),
        )
        .clicked()
    {
        state.show_insert_panel = !state.show_insert_panel;
    }
    if state.show_insert_panel {
        egui::Frame::new()
            .fill(if dark {
                egui::Color32::from_rgb(24, 34, 28)
            } else {
                egui::Color32::from_rgb(242, 253, 246)
            })
            .stroke(egui::Stroke::new(
                1.0_f32,
                if dark {
                    egui::Color32::from_rgb(48, 96, 70)
                } else {
                    egui::Color32::from_rgb(187, 247, 208)
                },
            ))
            .corner_radius(egui::CornerRadius::same(6))
            .inner_margin(egui::Margin::same(6))
            .show(ui, |ui| {
                if cut_options.len() < 2 {
                    ui.colored_label(
                        egui::Color32::from_rgb(200, 90, 40),
                        tr(
                            zh,
                            "At least 2 restriction cut sites are required on the current plasmid.",
                            "当前质粒上需要至少检测到 2 个限制性酶切位点。",
                        ),
                    );
                } else {
                    let s1 = &cut_options[state.insert_site1_idx];
                    let s2 = &cut_options[state.insert_site2_idx];
                    ui.horizontal(|ui| {
                        ui.label(tr(zh, "Site 1:", "位点 1:"));
                        egui::ComboBox::from_id_salt("ins_site1_cb")
                            .selected_text(format!("{} @ {} ({}x)", s1.0, s1.1 + 1, s1.2))
                            .width(142.0)
                            .show_ui(ui, |ui| {
                                for (idx, (nm, pos0, cnt)) in cut_options.iter().enumerate() {
                                    ui.selectable_value(
                                        &mut state.insert_site1_idx,
                                        idx,
                                        format!("{} @ {} bp ({}x)", nm, pos0 + 1, cnt),
                                    );
                                }
                            });
                        ui.label(tr(zh, "Site 2:", "位点 2:"));
                        egui::ComboBox::from_id_salt("ins_site2_cb")
                            .selected_text(format!("{} @ {} ({}x)", s2.0, s2.1 + 1, s2.2))
                            .width(142.0)
                            .show_ui(ui, |ui| {
                                for (idx, (nm, pos0, cnt)) in cut_options.iter().enumerate() {
                                    ui.selectable_value(
                                        &mut state.insert_site2_idx,
                                        idx,
                                        format!("{} @ {} bp ({}x)", nm, pos0 + 1, cnt),
                                    );
                                }
                            });
                    });

                    let n = state.doc.len().max(1);
                    let a = cut_options[state.insert_site1_idx].1 % n;
                    let b = cut_options[state.insert_site2_idx].1 % n;
                    if state.doc.topology == Topology::Circular && a != b {
                        let len_ab = (b + n - a) % n;
                        let len_ba = n - len_ab;
                        let rem = if state.insert_replace_shorter {
                            len_ab.min(len_ba)
                        } else {
                            len_ab.max(len_ba)
                        };
                        let keep = n - rem;
                        ui.horizontal_wrapped(|ui| {
                            ui.radio_value(
                                &mut state.insert_replace_shorter,
                                true,
                                tr(zh, "Replace shorter arc", "替换较短片段"),
                            );
                            ui.radio_value(
                                &mut state.insert_replace_shorter,
                                false,
                                tr(zh, "Replace longer arc", "替换较长片段"),
                            );
                            ui.label(
                                egui::RichText::new(format!("切掉 {} bp · 保留 {} bp", rem, keep))
                                    .small()
                                    .color(egui::Color32::GRAY),
                            );
                        });
                    }

                    ui.horizontal(|ui| {
                        ui.label(tr(zh, "Insert:", "插入名:"));
                        ui.add(
                            egui::TextEdit::singleline(&mut state.insert_name_buf)
                                .desired_width(115.0),
                        );
                        egui::ComboBox::from_id_salt("ins_kind_cb")
                            .selected_text(state.insert_kind_buf.label(zh))
                            .width(115.0)
                            .show_ui(ui, |ui| {
                                for &k in FeatureKind::ALL {
                                    ui.selectable_value(&mut state.insert_kind_buf, k, k.label(zh));
                                }
                            });
                        ui.checkbox(&mut state.insert_revcomp, tr(zh, "RC", "反向"));
                    });
                    ui.horizontal_wrapped(|ui| {
                        ui.label(tr(zh, "Arm:", "同源臂:"));
                        ui.add(
                            egui::DragValue::new(&mut state.insert_arm_len)
                                .range(15..=35)
                                .suffix(" bp"),
                        );
                        ui.label(tr(zh, "Core Tm:", "核心Tm:"));
                        ui.add(
                            egui::DragValue::new(&mut state.insert_target_tm)
                                .range(52.0..=70.0)
                                .speed(0.5)
                                .suffix(" °C"),
                        );
                        if ui
                            .small_button(tr(zh, "📥 SeqMgr", "📥 取序列管理"))
                            .clicked()
                        {
                            actions.push(PlasmidUiAction::ImportInsertFromSeqMgr);
                        }
                        if ui
                            .small_button(tr(zh, "📥 WB Card", "📥 取白板选中卡"))
                            .clicked()
                        {
                            actions.push(PlasmidUiAction::ImportInsertFromWhiteboard);
                        }
                    });
                    ui.add(
                        egui::TextEdit::multiline(&mut state.insert_seq_buf)
                            .desired_rows(3)
                            .desired_width(f32::INFINITY)
                            .font(egui::TextStyle::Monospace)
                            .hint_text(tr(
                                zh,
                                "Paste DNA insert sequence (≥20 bp, A/C/G/T)...",
                                "粘贴待插入 DNA 序列（≥20 bp，自动过滤空白与数字）...",
                            )),
                    );
                    let clean_len = sanitize_dna(&state.insert_seq_buf).len();
                    ui.horizontal_wrapped(|ui| {
                        let s1_sel = &cut_options[state.insert_site1_idx];
                        let s2_sel = &cut_options[state.insert_site2_idx];
                        let can_exec = clean_len >= 20 && s1_sel.1 != s2_sel.1;
                        if ui
                            .add_enabled(
                                can_exec,
                                egui::Button::new(
                                    egui::RichText::new(tr(
                                        zh,
                                        "⚡ Insert, Update Map & Design Primers",
                                        "⚡ 插入序列、更新图谱并生成同源臂引物",
                                    ))
                                    .strong(),
                                ),
                            )
                            .clicked()
                        {
                            actions.push(PlasmidUiAction::ExecuteDualSiteInsert {
                                site1_name: s1_sel.0.clone(),
                                site1_cut0: s1_sel.1,
                                site2_name: s2_sel.0.clone(),
                                site2_cut0: s2_sel.1,
                            });
                        }
                        if state.undo_plasmid.is_some()
                            && ui.button(tr(zh, "↩ Undo", "↩ 撤销插入")).clicked()
                        {
                            actions.push(PlasmidUiAction::UndoDualSiteInsert);
                        }
                        ui.label(
                            egui::RichText::new(format!("{} bp", clean_len))
                                .small()
                                .color(if clean_len >= 20 {
                                    egui::Color32::from_rgb(42, 157, 143)
                                } else {
                                    egui::Color32::GRAY
                                }),
                        );
                    });
                }

                // Render generated junction homology-arm primer pairs
                if let Some(res) = state.last_insert_result.clone() {
                    ui.separator();
                    ui.label(
                        egui::RichText::new(format!(
                            "✅ {} ({} bp · 插入 {}..{} bp · 移除 {} bp)",
                            res.recombinant_plasmid.name,
                            res.recombinant_plasmid.len(),
                            res.insert_start_1based,
                            res.insert_end_1based,
                            res.removed_vector_len,
                        ))
                        .strong()
                        .size(11.4),
                    );
                    ui.label(
                        egui::RichText::new(format!(
                            "左连接处 ({} {}bp): {}",
                            res.site1_enzyme, res.site1_pos_1based, res.left_junction_seq
                        ))
                        .monospace()
                        .size(10.0)
                        .color(egui::Color32::GRAY),
                    );
                    ui.label(
                        egui::RichText::new(format!(
                            "右连接处 ({} {}bp): {}",
                            res.site2_enzyme, res.site2_pos_1based, res.right_junction_seq
                        ))
                        .monospace()
                        .size(10.0)
                        .color(egui::Color32::GRAY),
                    );
                    ui.label(
                        egui::RichText::new(tr(
                            zh,
                            "Color legend: amber = 5' homology arm | green = 3' annealing core",
                            "配色说明：琥珀色 = 5' 同源臂 | 绿色 = 3' 退火核心",
                        ))
                        .size(10.0)
                        .color(egui::Color32::GRAY),
                    );

                    ui.add_space(3.0);
                    ui.label(
                        egui::RichText::new(format!(
                            "{} (产物 {} bp)",
                            res.insert_pair.pair_label, res.insert_pair.amplicon_len
                        ))
                        .strong()
                        .size(11.2),
                    );
                    draw_junction_primer_row(ui, &res.insert_pair.fwd, dark, zh, actions);
                    draw_junction_primer_row(ui, &res.insert_pair.rev, dark, zh, actions);

                    for w in &res.warnings {
                        ui.colored_label(
                            egui::Color32::from_rgb(210, 125, 25),
                            egui::RichText::new(format!("⚠ {}", w)).size(10.4),
                        );
                    }

                    ui.add_space(4.0);
                    ui.horizontal_wrapped(|ui| {
                        if ui
                            .small_button(tr(zh, "📥 Save 2 Primers to DB", "📥 2条引物入引物库"))
                            .clicked()
                        {
                            actions.push(PlasmidUiAction::SaveAllInsertPrimersToDb);
                        }
                        if ui
                            .small_button(tr(
                                zh,
                                "📌 Send Primers + Map to WB",
                                "📌 引物+图谱导入白板",
                            ))
                            .clicked()
                        {
                            actions.push(PlasmidUiAction::SendInsertResultToWhiteboard);
                        }
                    });
                }
            });
    }

    ui.separator();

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
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui
                            .small_button("📌")
                            .on_hover_text(tr(
                                zh,
                                "Pull this feature sequence to Whiteboard Canvas",
                                "一键拉取该特征序列至白板画布",
                            ))
                            .clicked()
                        {
                            let fseq = state.doc.extract_feature_seq(f);
                            actions.push(PlasmidUiAction::PullRegionToWhiteboard {
                                name: format!("{}_{}", state.doc.name, f.name),
                                seq: fseq,
                                note: format!(
                                    "{} ({}) from {} {}..{} bp ({} strand)",
                                    f.name,
                                    f.kind.label(zh),
                                    state.doc.name,
                                    f.start_1based,
                                    f.end_1based,
                                    f.strand.symbol()
                                ),
                                to_md_note: false,
                                jump: state.pull_jump_to_wb,
                            });
                        }
                    });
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

fn execute_plasmid_action(
    app: &mut PrimerManApp,
    ctx: &egui::Context,
    action: PlasmidUiAction,
    zh: bool,
) {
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
        PlasmidUiAction::SendSelectionToPrimerDesign { name, desc, seq } => {
            let doc_id = app.alloc_doc_id();
            let doc = crate::model::sequence::SequenceDocument::new_dna(doc_id, name.clone(), desc, seq);
            app.push_document(doc);
            app.active_tab = WorkspaceTab::Primer;
            app.set_status(format!("Loaded selected region '{name}' into Primer Design."), false);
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
        PlasmidUiAction::PullRegionToWhiteboard {
            name,
            seq,
            note,
            to_md_note,
            jump,
        } => {
            if to_md_note {
                app.whiteboard.freeform_md.push_str(&format!(
                    "\n\n### {}\n\n{}\n\n```dna\n{}\n```\n",
                    name, note, seq
                ));
                app.whiteboard.freeform_dirty = true;
                if jump {
                    app.whiteboard.view_mode = WhiteboardViewMode::Document;
                    app.active_tab = WorkspaceTab::Whiteboard;
                }
                app.set_status(
                    format!("已将 '{}' ({} bp) 追加到白板 Markdown 笔记。", name, seq.len()),
                    false,
                );
            } else {
                let y = app
                    .whiteboard
                    .doc
                    .cards
                    .iter()
                    .map(|c| c.y + c.height)
                    .fold(40.0_f32, f32::max)
                    + if app.whiteboard.doc.cards.is_empty() { 0.0 } else { 36.0 };
                let id = app.whiteboard.doc.alloc_card_id();
                let mut card = WhiteboardCard::new(id.clone(), CardKind::Sequence, name.clone(), 40.0, y);
                card.color_tag = CardColor::Green;
                card.sequence = seq.clone();
                card.annotation = CardAnnotation {
                    purpose: note.clone(),
                    annealing_temp: String::new(),
                    mutation_note: String::new(),
                };
                card.body = note;
                app.whiteboard.doc.cards.push(card);
                app.whiteboard.doc.dirty = true;
                app.whiteboard.selected_card_id = Some(id);
                if jump {
                    app.whiteboard.view_mode = WhiteboardViewMode::Canvas;
                    app.active_tab = WorkspaceTab::Whiteboard;
                }
                app.set_status(
                    format!("已拉取 '{}' ({} bp) 到白板画布，可在白板中搜索筛选。", name, seq.len()),
                    false,
                );
            }
        }
        PlasmidUiAction::ImportInsertFromSeqMgr => {
            if let Some(doc) = app.active_doc().cloned() {
                if let Some(dna) = doc.active_dna() {
                    app.plasmid_map.insert_seq_buf = dna;
                    if !doc.name.trim().is_empty() {
                        app.plasmid_map.insert_name_buf = doc.name.clone();
                    }
                    app.set_status(
                        format!("已从序列管理载入待插入序列 '{}'。", doc.name),
                        false,
                    );
                } else {
                    app.set_status(tr(zh, "Active sequence is not DNA.", "当前序列不是 DNA。"), true);
                }
            }
        }
        PlasmidUiAction::ImportInsertFromWhiteboard => {
            let sel_card = app
                .whiteboard
                .selected_card_id
                .as_deref()
                .and_then(|id| app.whiteboard.doc.card_by_id(id))
                .cloned();
            if let Some(card) = sel_card {
                let seq = sanitize_dna(&card.sequence);
                if seq.len() >= 20 {
                    app.plasmid_map.insert_seq_buf = seq;
                    if !card.title.trim().is_empty() {
                        app.plasmid_map.insert_name_buf = card.title.clone();
                    }
                    app.set_status(
                        format!("已从白板选中卡片 '{}' 载入待插入序列。", card.title),
                        false,
                    );
                } else {
                    app.set_status("白板选中卡片中的有效 DNA 序列不足 20 bp。", true);
                }
            } else {
                app.set_status("请先在白板画布选中一张包含 DNA 序列的卡片。", true);
            }
        }
        PlasmidUiAction::ExecuteDualSiteInsert {
            site1_name,
            site1_cut0,
            site2_name,
            site2_cut0,
        } => {
            let prev_doc = app.plasmid_map.doc.clone();
            match insert_between_restriction_sites(
                &prev_doc,
                &site1_name,
                site1_cut0,
                &site2_name,
                site2_cut0,
                app.plasmid_map.insert_replace_shorter,
                &app.plasmid_map.insert_name_buf,
                &app.plasmid_map.insert_seq_buf,
                app.plasmid_map.insert_revcomp,
                app.plasmid_map.insert_kind_buf,
                app.plasmid_map.insert_arm_len,
                app.plasmid_map.insert_target_tm,
                &app.prefs,
            ) {
                Ok(res) => {
                    let msg = format!(
                        "已完成双酶切插入！图谱更新为 '{}' ({} bp)，已生成 1 对共 2 条连接处带同源臂引物。",
                        res.recombinant_plasmid.name,
                        res.recombinant_plasmid.len()
                    );
                    app.plasmid_map.undo_plasmid = Some(prev_doc);
                    app.plasmid_map.doc = res.recombinant_plasmid.clone();
                    app.plasmid_map.cuts_dirty = true;
                    app.plasmid_map.selected_feature_idx = app
                        .plasmid_map
                        .doc
                        .features
                        .iter()
                        .position(|f| f.start_1based == res.insert_start_1based);
                    app.plasmid_map.sync_editor_from_selected();
                    app.plasmid_map.pull_start_bp = res.insert_start_1based;
                    app.plasmid_map.pull_end_bp = res.insert_end_1based;
                    app.plasmid_map.last_insert_result = Some(res);
                    app.set_status(msg, false);
                }
                Err(e) => app.set_status(e, true),
            }
        }
        PlasmidUiAction::UndoDualSiteInsert => {
            if let Some(prev) = app.plasmid_map.undo_plasmid.take() {
                app.plasmid_map.doc = prev;
                app.plasmid_map.cuts_dirty = true;
                app.plasmid_map.last_insert_result = None;
                app.set_status("已撤销双酶切插入，恢复原质粒图谱。", false);
            }
        }
        PlasmidUiAction::SaveSinglePrimerCustom {
            name,
            strand,
            seq,
            notes,
        } => {
            app.open_save_single_primer_dialog(name, strand, 0, seq, notes);
        }
        PlasmidUiAction::SaveAllInsertPrimersToDb => {
            if let Some(res) = app.plasmid_map.last_insert_result.clone() {
                let all = [&res.insert_pair.fwd, &res.insert_pair.rev];
                let set = app.db_store.active_set_mut();
                let mut added = 0usize;
                for p in all {
                    let exists = set
                        .primers
                        .iter()
                        .any(|x| x.name == p.name && x.sequence.eq_ignore_ascii_case(&p.full_seq));
                    if !exists {
                        set.primers.push(DatabasePrimer {
                            name: p.name.clone(),
                            strand: p.strand,
                            seq_no: 0,
                            sequence: p.full_seq.clone(),
                            notes: format!(
                                "{} | {} | Core Tm {:.1}°C",
                                p.role, p.junction, p.anneal_tm_c
                            ),
                            purification: "Desalt".to_string(),
                        });
                        added += 1;
                    }
                }
                let _ = app.db_store.save();
                app.set_status(
                    format!("已将 {} 条同源臂连接引物存入引物库。", added),
                    false,
                );
            }
        }
        PlasmidUiAction::SendSinglePrimerToWhiteboard {
            name,
            strand,
            seq,
            notes,
        } => {
            let y = app
                .whiteboard
                .doc
                .cards
                .iter()
                .map(|c| c.y + c.height)
                .fold(40.0_f32, f32::max)
                + if app.whiteboard.doc.cards.is_empty() { 0.0 } else { 36.0 };
            let id = app.whiteboard.doc.alloc_card_id();
            let mut card = WhiteboardCard::new(id.clone(), CardKind::Primer, name.clone(), 40.0, y);
            card.strand = Some(strand);
            card.color_tag = if strand == PrimerStrand::Sense {
                CardColor::Blue
            } else {
                CardColor::Purple
            };
            card.sequence = seq;
            card.annotation = CardAnnotation {
                purpose: notes.clone(),
                annealing_temp: String::new(),
                mutation_note: String::new(),
            };
            card.body = notes;
            app.whiteboard.doc.cards.push(card);
            app.whiteboard.doc.dirty = true;
            app.whiteboard.selected_card_id = Some(id);
            app.set_status(format!("已将引物 '{}' 发送至白板画布。", name), false);
        }
        PlasmidUiAction::SendInsertResultToWhiteboard => {
            if let Some(res) = app.plasmid_map.last_insert_result.clone() {
                let base_y = app
                    .whiteboard
                    .doc
                    .cards
                    .iter()
                    .map(|c| c.y + c.height)
                    .fold(40.0_f32, f32::max)
                    + if app.whiteboard.doc.cards.is_empty() { 0.0 } else { 44.0 };
                let rec_id = app.whiteboard.doc.alloc_card_id();
                let mut rec_card = WhiteboardCard::new(
                    rec_id.clone(),
                    CardKind::Sequence,
                    res.recombinant_plasmid.name.clone(),
                    380.0,
                    base_y,
                );
                rec_card.width = 420.0;
                rec_card.color_tag = CardColor::Green;
                rec_card.sequence = res.recombinant_plasmid.sequence.clone();
                rec_card.body = format!(
                    "Recombinant {} bp | Insert {}..{} bp ({}..{})",
                    res.recombinant_plasmid.len(),
                    res.insert_start_1based,
                    res.insert_end_1based,
                    res.site1_enzyme,
                    res.site2_enzyme
                );
                app.whiteboard.doc.cards.push(rec_card);

                let all = [
                    (&res.insert_pair.fwd, 120.0_f32, base_y + 255.0, CardColor::Blue, "Insert-F"),
                    (&res.insert_pair.rev, 540.0_f32, base_y + 255.0, CardColor::Purple, "Insert-R"),
                ];
                for (p, x, y, col, edge_lbl) in all {
                    let pid = app.whiteboard.doc.alloc_card_id();
                    let mut pc = WhiteboardCard::new(pid.clone(), CardKind::Primer, p.name.clone(), x, y);
                    pc.strand = Some(p.strand);
                    pc.color_tag = col;
                    pc.sequence = p.full_seq.clone();
                    pc.annotation = CardAnnotation {
                        purpose: p.role.clone(),
                        annealing_temp: format!("{:.1} °C", p.anneal_tm_c),
                        mutation_note: p.junction.clone(),
                    };
                    pc.body = format!(
                        "Arm {} nt ({}) + Core {} nt | GC {:.1}%",
                        p.homology_len, p.homology_arm_5p, p.anneal_len, p.gc_percent
                    );
                    app.whiteboard.doc.cards.push(pc);
                    app.whiteboard
                        .doc
                        .add_edge(rec_id.clone(), pid, edge_lbl.to_string());
                }
                let _ = app.whiteboard.doc.sync_pcr_summary_for_sequence(&rec_id, &app.prefs);
                app.whiteboard.doc.dirty = true;
                app.whiteboard.selected_card_id = Some(rec_id);
                app.whiteboard.view_mode = WhiteboardViewMode::Canvas;
                app.active_tab = WorkspaceTab::Whiteboard;
                app.set_status(
                    format!(
                        "已将重组质粒 '{}' 及连接处同源臂引物对导入白板画布（已自动生成 PCR 总结卡片）。",
                        res.recombinant_plasmid.name
                    ),
                    false,
                );
            }
        }
        PlasmidUiAction::CopyText(txt, msg) => {
            ctx.copy_text(txt);
            app.set_status(msg, false);
        }
        PlasmidUiAction::Status(msg, is_err) => app.set_status(msg, is_err),
    }
}
