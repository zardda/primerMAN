use crate::bio::cloning::{
    demo_gateway_insert, demo_gateway_pdest, demo_gateway_pdonr, demo_gibson_parts,
    demo_golden_gate_parts, design_gateway_attb_primers, design_gibson_assembly,
    design_golden_gate_primers, export_gel_svg, gel_relative_migration, simulate_digest,
    simulate_gateway_bp, simulate_gateway_lr, simulate_gibson_direct_overlaps,
    simulate_golden_gate, simulate_ligation, DigestResult, GatewayAttBPrimers, GatewayResult,
    GelLadder, GibsonFragment, GibsonResult, GoldenGatePart, GoldenGatePrimerPair,
    GoldenGateResult, LigationResult, TYPE_IIS_ENZYMES,
};
use crate::model::database::DatabasePrimer;
use crate::model::enzyme::RestrictionEnzyme;
use crate::model::plasmid::{PlasmidDoc, Topology};
use crate::model::primer::PrimerStrand;
use crate::ui::app::{PrimerManApp, WorkspaceTab};
use crate::ui::tr;
use eframe::egui;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CloningSubTab {
    DigestGelAndLigation,
    GoldenGate,
    Gibson,
    Gateway,
}

pub struct CloningState {
    pub sub_tab: CloningSubTab,

    // 1. Digest Gel & Ligation state
    pub vector_doc: PlasmidDoc,
    pub insert_doc: PlasmidDoc,
    pub digest_enzyme_query: String,
    pub vector_digest_enzymes: Vec<String>,
    pub insert_digest_enzymes: Vec<String>,
    pub vector_digest_res: Option<DigestResult>,
    pub insert_digest_res: Option<DigestResult>,
    pub selected_vector_frag_idx: usize,
    pub selected_insert_frag_idx: usize,
    pub ligation_product_name: String,
    pub ligation_res: Option<LigationResult>,
    pub agarose_pct: f32,
    pub gel_ladder: GelLadder,

    // 2. Golden Gate state
    pub gg_enzyme_idx: usize,
    pub gg_parts: Vec<GoldenGatePart>,
    pub gg_product_name: String,
    pub gg_res: Option<GoldenGateResult>,
    pub gg_primer_part_name: String,
    pub gg_primer_insert_seq: String,
    pub gg_primer_left_ov: String,
    pub gg_primer_right_ov: String,
    pub gg_primer_target_tm: f64,
    pub gg_primer_res: Option<GoldenGatePrimerPair>,

    // 3. Gibson Assembly state
    pub gibson_parts: Vec<GibsonFragment>,
    pub gibson_overlap_len: usize,
    pub gibson_target_tm: f64,
    pub gibson_circular: bool,
    pub gibson_direct_overlap_mode: bool,
    pub gibson_product_name: String,
    pub gibson_res: Option<GibsonResult>,

    // 4. Gateway BP / LR state
    pub gw_insert_name: String,
    pub gw_insert_seq: String,
    pub gw_add_kozak: bool,
    pub gw_target_tm: f64,
    pub gw_attb_primers: Option<GatewayAttBPrimers>,
    pub gw_donor_doc: PlasmidDoc,
    pub gw_dest_doc: PlasmidDoc,
    pub gw_entry_name: String,
    pub gw_expr_name: String,
    pub gw_bp_res: Option<GatewayResult>,
    pub gw_lr_res: Option<GatewayResult>,

    pub last_error: String,
}

impl Default for CloningState {
    fn default() -> Self {
        let demo_vec = PlasmidDoc::demo_plasmid();
        // Demo insert flanked by EcoRI + XhoI for immediate ligation testing
        let demo_ins_seq = format!(
            "GCATGAATTC{}CTCGAGGCAT",
            "ATGGGCAGCAGCCATCATCATCATCATCACAGCAGCGGCCTGGTGCCGCGCGGCAGCCATATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTAA"
        );
        let demo_ins = PlasmidDoc::new("Demo_Insert_EcoRI_XhoI", demo_ins_seq, Topology::Linear);

        Self {
            sub_tab: CloningSubTab::DigestGelAndLigation,
            vector_doc: demo_vec,
            insert_doc: demo_ins,
            digest_enzyme_query: String::new(),
            vector_digest_enzymes: vec!["EcoRI".to_string(), "XhoI".to_string()],
            insert_digest_enzymes: vec!["EcoRI".to_string(), "XhoI".to_string()],
            vector_digest_res: None,
            insert_digest_res: None,
            selected_vector_frag_idx: 0,
            selected_insert_frag_idx: 0,
            ligation_product_name: "pRecombinant".to_string(),
            ligation_res: None,
            agarose_pct: 1.0,
            gel_ladder: GelLadder::OneKbPlus,
            gg_enzyme_idx: 0,
            gg_parts: demo_golden_gate_parts(),
            gg_product_name: "pGG_Assembled".to_string(),
            gg_res: None,
            gg_primer_part_name: "MyInsert".to_string(),
            gg_primer_insert_seq: demo_gateway_insert(),
            gg_primer_left_ov: "AATG".to_string(),
            gg_primer_right_ov: "GCTT".to_string(),
            gg_primer_target_tm: 60.0,
            gg_primer_res: None,
            gibson_parts: demo_gibson_parts(),
            gibson_overlap_len: 24,
            gibson_target_tm: 60.0,
            gibson_circular: true,
            gibson_direct_overlap_mode: false,
            gibson_product_name: "pGibson_Construct".to_string(),
            gibson_res: None,
            gw_insert_name: "EGFP_CDS".to_string(),
            gw_insert_seq: demo_gateway_insert(),
            gw_add_kozak: true,
            gw_target_tm: 60.0,
            gw_attb_primers: None,
            gw_donor_doc: demo_gateway_pdonr(),
            gw_dest_doc: demo_gateway_pdest(),
            gw_entry_name: "pENTR_EGFP".to_string(),
            gw_expr_name: "pEXPR_T7_EGFP".to_string(),
            gw_bp_res: None,
            gw_lr_res: None,
            last_error: String::new(),
        }
    }
}

impl CloningState {
    pub fn load_vector_plasmid(&mut self, doc: PlasmidDoc) {
        self.vector_doc = doc;
        self.vector_digest_res = None;
        self.ligation_res = None;
    }
}

enum CloningAction {
    OpenInPlasmidMap(PlasmidDoc),
    SavePrimersToDb(Vec<(String, PrimerStrand, String, String)>),
    ExportGelSvg,
    CopyText(String, String),
    Status(String, bool),
}

pub fn draw(app: &mut PrimerManApp, ctx: &egui::Context, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    let dark = app.prefs.dark_mode;
    let prefs_snap = app.prefs.clone();
    let enzymes_snap = app.enzymes.clone();
    let mut actions: Vec<CloningAction> = Vec::new();

    // Top sub-tab ribbon
    ui.horizontal_wrapped(|ui| {
        for (tab, lbl) in [
            (
                CloningSubTab::DigestGelAndLigation,
                tr(
                    zh,
                    "🧪 Digest Gel & Ligation",
                    "🧪 模拟酶切电泳与连接",
                ),
            ),
            (
                CloningSubTab::GoldenGate,
                tr(zh, "🧩 Golden Gate (Type IIS)", "🧩 Golden Gate 组装"),
            ),
            (
                CloningSubTab::Gibson,
                tr(zh, "🔗 Gibson Assembly", "🔗 Gibson 无缝组装"),
            ),
            (
                CloningSubTab::Gateway,
                tr(zh, "🔀 Gateway (BP / LR)", "🔀 Gateway (BP / LR)"),
            ),
        ] {
            if ui
                .selectable_label(
                    app.cloning.sub_tab == tab,
                    egui::RichText::new(lbl).strong(),
                )
                .clicked()
            {
                app.cloning.sub_tab = tab;
                app.cloning.last_error.clear();
            }
        }
        ui.separator();
        if ui
            .small_button(tr(
                zh,
                "📥 Pull Current Plasmid Map as Vector",
                "📥 从质粒图谱载入载体",
            ))
            .clicked()
        {
            let pdoc = app.plasmid_map.doc.clone();
            app.cloning.load_vector_plasmid(pdoc);
            actions.push(CloningAction::Status(
                tr(
                    zh,
                    "Loaded Plasmid Map construct as Cloning vector.",
                    "已从质粒图谱载入当前质粒作为载体。",
                )
                .to_string(),
                false,
            ));
        }
    });

    if !app.cloning.last_error.is_empty() {
        ui.colored_label(
            egui::Color32::from_rgb(220, 65, 60),
            format!("⚠ {}", app.cloning.last_error),
        );
    }
    ui.separator();

    match app.cloning.sub_tab {
        CloningSubTab::DigestGelAndLigation => draw_digest_and_ligation_tab(
            &mut app.cloning,
            &enzymes_snap,
            ui,
            dark,
            zh,
            &mut actions,
        ),
        CloningSubTab::GoldenGate => {
            draw_golden_gate_tab(&mut app.cloning, &prefs_snap, ui, dark, zh, &mut actions)
        }
        CloningSubTab::Gibson => {
            draw_gibson_tab(&mut app.cloning, &prefs_snap, ui, dark, zh, &mut actions)
        }
        CloningSubTab::Gateway => {
            draw_gateway_tab(&mut app.cloning, &prefs_snap, ui, dark, zh, &mut actions)
        }
    }

    for act in actions {
        match act {
            CloningAction::OpenInPlasmidMap(doc) => {
                let name = doc.name.clone();
                let len = doc.len();
                app.plasmid_map.load_plasmid(doc);
                app.active_tab = WorkspaceTab::PlasmidMap;
                app.set_status(
                    format!(
                        "{} '{}' ({} bp)",
                        tr(zh, "Opened recombinant construct in Plasmid Map:", "已在质粒图谱打开重组质粒:"),
                        name,
                        len
                    ),
                    false,
                );
            }
            CloningAction::SavePrimersToDb(items) => {
                let mut added = 0usize;
                let set = app.db_store.active_set_mut();
                for (name, strand, seq, notes) in items {
                    let dup = set
                        .primers
                        .iter()
                        .any(|p| p.name == name && p.sequence == seq);
                    if !dup {
                        set.primers.push(DatabasePrimer {
                            name,
                            strand,
                            seq_no: 0,
                            sequence: seq,
                            notes,
                            purification: "Desalted".to_string(),
                        });
                        added += 1;
                    }
                }
                let _ = app.db_store.save();
                app.set_status(
                    format!(
                        "{} {}",
                        tr(zh, "Saved cloning primers to Primer Database:", "已将克隆引物存入引物数据库:"),
                        added
                    ),
                    false,
                );
            }
            CloningAction::ExportGelSvg => {
                let lanes = build_gel_lanes(&app.cloning);
                let svg = export_gel_svg(&lanes, app.cloning.gel_ladder, app.cloning.agarose_pct);
                if let Some(path) = rfd::FileDialog::new()
                    .set_file_name("simulated_digest_gel.svg")
                    .add_filter("SVG Vector Image (*.svg)", &["svg"])
                    .save_file()
                {
                    match std::fs::write(&path, svg) {
                        Ok(()) => app.set_status(format!("Exported gel SVG to {}", path.display()), false),
                        Err(e) => app.set_status(format!("Failed to write SVG: {}", e), true),
                    }
                }
            }
            CloningAction::CopyText(txt, msg) => {
                ctx.copy_text(txt);
                app.set_status(msg, false);
            }
            CloningAction::Status(msg, err) => app.set_status(msg, err),
        }
    }
}

fn resolve_enzymes_by_names(all: &[RestrictionEnzyme], names: &[String]) -> Vec<RestrictionEnzyme> {
    names
        .iter()
        .filter_map(|n| {
            all.iter()
                .find(|e| e.name.eq_ignore_ascii_case(n.trim()))
                .cloned()
        })
        .collect()
}

fn build_gel_lanes(st: &CloningState) -> Vec<(String, Vec<usize>)> {
    let mut lanes = Vec::new();
    lanes.push((
        format!("Uncut ({})", st.vector_doc.len()),
        vec![st.vector_doc.len()],
    ));
    if let Some(ref vr) = st.vector_digest_res {
        let lbl = if vr.enzyme_names.is_empty() {
            "Vector".to_string()
        } else {
            format!("Vec: {}", vr.enzyme_names.join("+"))
        };
        lanes.push((lbl, vr.fragments.iter().map(|f| f.length).collect()));
    }
    if let Some(ref ir) = st.insert_digest_res {
        let lbl = format!("Ins: {}", ir.enzyme_names.join("+"));
        lanes.push((lbl, ir.fragments.iter().map(|f| f.length).collect()));
    }
    if let Some(ref lig) = st.ligation_res {
        if let Some(first) = lig.products.first() {
            lanes.push((
                format!("Ligated ({} bp)", first.plasmid.len()),
                vec![first.plasmid.len()],
            ));
        }
    }
    lanes
}

// ===========================================================================
// Sub-Tab 1: Simulated Digest Gel & Sticky/Blunt Ligation
// ===========================================================================

fn draw_digest_and_ligation_tab(
    st: &mut CloningState,
    all_enzymes: &[RestrictionEnzyme],
    ui: &mut egui::Ui,
    dark: bool,
    zh: bool,
    actions: &mut Vec<CloningAction>,
) {
    let avail = ui.available_size();
    let left_w = (avail.x * 0.50).clamp(320.0, 560.0);
    let gel_w = (avail.x - left_w - 12.0).max(260.0);
    let h = avail.y.max(380.0);

    ui.horizontal_top(|ui| {
        // Left: Digest setup, fragment selector & Ligation controls
        ui.allocate_ui_with_layout(
            egui::vec2(left_w, h),
            egui::Layout::top_down(egui::Align::LEFT),
            |ui| {
                egui::ScrollArea::vertical()
                    .id_salt("cloning_digest_left_scroll")
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        ui.label(
                            egui::RichText::new(tr(
                                zh,
                                "1. Vector & Insert Restriction Digest",
                                "1. 载体与插入片段多酶切设置",
                            ))
                            .strong(),
                        );

                        // Quick enzyme picker
                        ui.horizontal_wrapped(|ui| {
                            ui.label(tr(zh, "Common enzymes:", "常用内切酶:"));
                            for enz_name in [
                                "EcoRI", "BamHI", "HindIII", "XhoI", "XbaI", "SpeI", "SalI",
                                "PstI", "KpnI", "SacI", "NotI", "NcoI", "NdeI", "BglII", "EcoRV",
                                "SmaI",
                            ] {
                                let in_vec = st
                                    .vector_digest_enzymes
                                    .iter()
                                    .any(|e| e.eq_ignore_ascii_case(enz_name));
                                if ui.selectable_label(in_vec, enz_name).clicked() {
                                    if in_vec {
                                        st.vector_digest_enzymes
                                            .retain(|e| !e.eq_ignore_ascii_case(enz_name));
                                        st.insert_digest_enzymes
                                            .retain(|e| !e.eq_ignore_ascii_case(enz_name));
                                    } else {
                                        st.vector_digest_enzymes.push(enz_name.to_string());
                                        st.insert_digest_enzymes.push(enz_name.to_string());
                                    }
                                }
                            }
                        });

                        ui.horizontal(|ui| {
                            ui.label(tr(zh, "Vector:", "载体:"));
                            ui.label(
                                egui::RichText::new(format!(
                                    "{} ({} bp, {})",
                                    st.vector_doc.name,
                                    st.vector_doc.len(),
                                    st.vector_doc.topology.as_genbank_str()
                                ))
                                .monospace(),
                            );
                            if ui
                                .button(
                                    egui::RichText::new(tr(
                                        zh,
                                        "⚡ Run Digest & Gel",
                                        "⚡ 模拟酶切与电泳",
                                    ))
                                    .strong(),
                                )
                                .clicked()
                            {
                                let v_enz =
                                    resolve_enzymes_by_names(all_enzymes, &st.vector_digest_enzymes);
                                let i_enz =
                                    resolve_enzymes_by_names(all_enzymes, &st.insert_digest_enzymes);
                                st.vector_digest_res = Some(simulate_digest(&st.vector_doc, &v_enz));
                                st.insert_digest_res = Some(simulate_digest(&st.insert_doc, &i_enz));
                                st.selected_vector_frag_idx = 0;
                                st.selected_insert_frag_idx = 0;
                                st.ligation_res = None;
                                st.last_error.clear();
                            }
                        });

                        // Insert DNA box
                        ui.horizontal(|ui| {
                            ui.label(tr(zh, "Insert Name:", "插入片段名:"));
                            ui.add(
                                egui::TextEdit::singleline(&mut st.insert_doc.name)
                                    .desired_width(170.0),
                            );
                            ui.label(format!("({} bp)", st.insert_doc.len()));
                        });
                        egui::CollapsingHeader::new(tr(
                            zh,
                            "Edit Insert DNA Sequence",
                            "编辑插入片段 DNA 序列",
                        ))
                        .default_open(false)
                        .show(ui, |ui| {
                            ui.add(
                                egui::TextEdit::multiline(&mut st.insert_doc.sequence)
                                    .font(egui::TextStyle::Monospace)
                                    .desired_rows(3)
                                    .desired_width(f32::INFINITY),
                            );
                        });

                        ui.separator();

                        // Vector & Insert digested fragments tables
                        if let Some(ref vr) = st.vector_digest_res {
                            ui.label(
                                egui::RichText::new(format!(
                                    "✂ {} ({} {}):",
                                    tr(zh, "Vector Fragments", "载体酶切条带"),
                                    vr.fragments.len(),
                                    tr(zh, "bands", "条")
                                ))
                                .strong(),
                            );
                            for (idx, f) in vr.fragments.iter().enumerate() {
                                let sel = st.selected_vector_frag_idx == idx;
                                let lbl = format!(
                                    "#{}  {} bp  [{}..{}]  {}({}) — {}({})",
                                    f.index,
                                    f.length,
                                    f.start_1based,
                                    f.end_1based,
                                    f.left_end.enzyme_name,
                                    f.left_end.overhang_5to3,
                                    f.right_end.enzyme_name,
                                    f.right_end.overhang_5to3,
                                );
                                if ui
                                    .selectable_label(sel, egui::RichText::new(lbl).monospace().size(11.5))
                                    .clicked()
                                {
                                    st.selected_vector_frag_idx = idx;
                                }
                            }
                        }

                        if let Some(ref ir) = st.insert_digest_res {
                            ui.add_space(4.0);
                            ui.label(
                                egui::RichText::new(format!(
                                    "✂ {} ({} {}):",
                                    tr(zh, "Insert Fragments", "插入片段酶切条带"),
                                    ir.fragments.len(),
                                    tr(zh, "bands", "条")
                                ))
                                .strong(),
                            );
                            for (idx, f) in ir.fragments.iter().enumerate() {
                                let sel = st.selected_insert_frag_idx == idx;
                                let lbl = format!(
                                    "#{}  {} bp  [{}..{}]  {}({}) — {}({})",
                                    f.index,
                                    f.length,
                                    f.start_1based,
                                    f.end_1based,
                                    f.left_end.enzyme_name,
                                    f.left_end.overhang_5to3,
                                    f.right_end.enzyme_name,
                                    f.right_end.overhang_5to3,
                                );
                                if ui
                                    .selectable_label(sel, egui::RichText::new(lbl).monospace().size(11.5))
                                    .clicked()
                                {
                                    st.selected_insert_frag_idx = idx;
                                }
                            }
                        }

                        ui.separator();

                        // 2. Sticky/Blunt Ligation Simulator
                        ui.label(
                            egui::RichText::new(tr(
                                zh,
                                "2. Sticky / Blunt End Ligation Simulator",
                                "2. 粘末端 / 平末端连接模拟",
                            ))
                            .strong(),
                        );
                        ui.horizontal(|ui| {
                            ui.label(tr(zh, "Product Name:", "重组质粒名:"));
                            ui.add(
                                egui::TextEdit::singleline(&mut st.ligation_product_name)
                                    .desired_width(140.0),
                            );
                            let can_lig = st.vector_digest_res.is_some() && st.insert_digest_res.is_some();
                            if ui
                                .add_enabled(
                                    can_lig,
                                    egui::Button::new(
                                        egui::RichText::new(tr(zh, "🔗 Simulate Ligation", "🔗 模拟连接"))
                                            .strong(),
                                    ),
                                )
                                .clicked()
                            {
                                if let (Some(vr), Some(ir)) =
                                    (&st.vector_digest_res, &st.insert_digest_res)
                                {
                                    if let (Some(vf), Some(inf)) = (
                                        vr.fragments.get(st.selected_vector_frag_idx),
                                        ir.fragments.get(st.selected_insert_frag_idx),
                                    ) {
                                        match simulate_ligation(vf, inf, &st.ligation_product_name) {
                                            Ok(lres) => {
                                                st.last_error.clear();
                                                st.ligation_res = Some(lres);
                                            }
                                            Err(e) => {
                                                st.ligation_res = None;
                                                st.last_error = e;
                                            }
                                        }
                                    }
                                }
                            }
                        });

                        if let Some(ref lres) = st.ligation_res {
                            for w in &lres.warnings {
                                ui.colored_label(
                                    egui::Color32::from_rgb(218, 138, 22),
                                    format!("⚠ {}", w),
                                );
                            }
                            for prod in &lres.products {
                                egui::Frame::new()
                                    .fill(if dark {
                                        egui::Color32::from_rgb(24, 42, 38)
                                    } else {
                                        egui::Color32::from_rgb(234, 250, 244)
                                    })
                                    .corner_radius(egui::CornerRadius::same(5))
                                    .inner_margin(egui::Margin::symmetric(8, 5))
                                    .show(ui, |ui| {
                                        ui.horizontal_wrapped(|ui| {
                                            ui.label(egui::RichText::new(&prod.label).strong());
                                            if prod.has_isocaudomer_scar {
                                                ui.colored_label(
                                                    egui::Color32::from_rgb(210, 120, 20),
                                                    tr(zh, "[Isocaudomer Scar]", "[同尾酶疤痕]"),
                                                );
                                            }
                                            if ui
                                                .small_button(tr(
                                                    zh,
                                                    "🗺 Open in Plasmid Map",
                                                    "🗺 在质粒图谱查看",
                                                ))
                                                .clicked()
                                            {
                                                actions.push(CloningAction::OpenInPlasmidMap(
                                                    prod.plasmid.clone(),
                                                ));
                                            }
                                        });
                                        ui.label(
                                            egui::RichText::new(format!(
                                                "Junctions: {} | {} ({} features)",
                                                prod.left_junction,
                                                prod.right_junction,
                                                prod.plasmid.features.len()
                                            ))
                                            .small()
                                            .color(egui::Color32::GRAY),
                                        );
                                    });
                                ui.add_space(3.0);
                            }
                        }
                    });
            },
        );

        ui.separator();

        // Right: Realistic Dark-UV Simulated Agarose Gel Canvas
        ui.allocate_ui_with_layout(
            egui::vec2(gel_w, h),
            egui::Layout::top_down(egui::Align::LEFT),
            |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.label(
                        egui::RichText::new(tr(zh, "🧫 Simulated Digest Gel", "🧫 模拟琼脂糖电泳胶图"))
                            .strong(),
                    );
                    ui.add(
                        egui::Slider::new(&mut st.agarose_pct, 0.7..=2.5)
                            .fixed_decimals(1)
                            .suffix("% gel"),
                    );
                    egui::ComboBox::from_id_salt("gel_ladder_cb")
                        .selected_text(st.gel_ladder.label())
                        .width(155.0)
                        .show_ui(ui, |ui| {
                            ui.selectable_value(&mut st.gel_ladder, GelLadder::OneKbPlus, GelLadder::OneKbPlus.label());
                            ui.selectable_value(&mut st.gel_ladder, GelLadder::OneKb, GelLadder::OneKb.label());
                            ui.selectable_value(&mut st.gel_ladder, GelLadder::HundredBp, GelLadder::HundredBp.label());
                        });
                    if ui.small_button(tr(zh, "🖼 Export SVG", "🖼 导出胶图 SVG")).clicked() {
                        actions.push(CloningAction::ExportGelSvg);
                    }
                });

                let gel_size = egui::vec2(gel_w - 6.0, (h - 34.0).max(280.0));
                draw_simulated_gel_canvas(st, ui, gel_size);
            },
        );
    });
}

fn draw_simulated_gel_canvas(st: &CloningState, ui: &mut egui::Ui, size: egui::Vec2) {
    let (rect, response) = ui.allocate_exact_size(size, egui::Sense::hover());
    let painter = ui.painter_at(rect);

    // Dark UV transilluminator background
    painter.rect_filled(
        rect,
        egui::CornerRadius::same(8),
        egui::Color32::from_rgb(10, 16, 28),
    );
    painter.rect_stroke(
        rect,
        egui::CornerRadius::same(8),
        egui::Stroke::new(1.2_f32, egui::Color32::from_rgb(46, 62, 88)),
        egui::StrokeKind::Inside,
    );

    let lanes = build_gel_lanes(st);
    let total_lanes = lanes.len() + 1;
    let left_pad = 64.0_f32;
    let right_pad = 16.0_f32;
    let lane_w = ((rect.width() - left_pad - right_pad) / total_lanes.max(1) as f32).clamp(44.0, 120.0);
    let gel_top = rect.top() + 40.0;
    let gel_h = (rect.height() - 56.0).max(160.0);

    let hover_pos = response.hover_pos();
    let mut hover_tip: Option<String> = None;

    // Lane 0: DNA Ladder
    let l0_cx = rect.left() + left_pad + lane_w * 0.5;
    let well_w = (lane_w * 0.56).clamp(24.0, 52.0);
    painter.text(
        egui::pos2(l0_cx, rect.top() + 18.0),
        egui::Align2::CENTER_CENTER,
        "Marker",
        egui::FontId::proportional(11.0),
        egui::Color32::from_rgb(203, 213, 225),
    );
    painter.rect_filled(
        egui::Rect::from_center_size(egui::pos2(l0_cx, gel_top), egui::vec2(well_w, 6.0)),
        egui::CornerRadius::same(1),
        egui::Color32::from_rgb(30, 41, 59),
    );

    for &(bp, bright) in st.gel_ladder.bands() {
        let y = gel_top + gel_relative_migration(bp, st.agarose_pct) * gel_h;
        let thick = if bright { 3.8 } else { 2.2 };
        let col = if bright {
            egui::Color32::from_rgb(253, 224, 71)
        } else {
            egui::Color32::from_rgb(190, 204, 224)
        };
        let brect = egui::Rect::from_center_size(egui::pos2(l0_cx, y), egui::vec2(well_w, thick));
        painter.rect_filled(brect, egui::CornerRadius::same(1), col);
        painter.text(
            egui::pos2(l0_cx - well_w * 0.5 - 6.0, y),
            egui::Align2::RIGHT_CENTER,
            format!("{}", bp),
            egui::FontId::monospace(9.5),
            egui::Color32::from_rgb(148, 163, 184),
        );
    }

    // Sample lanes
    for (idx, (title, bands)) in lanes.iter().enumerate() {
        let cx = rect.left() + left_pad + (idx as f32 + 1.5) * lane_w;
        painter.text(
            egui::pos2(cx, rect.top() + 18.0),
            egui::Align2::CENTER_CENTER,
            title,
            egui::FontId::proportional(10.5),
            egui::Color32::from_rgb(226, 232, 240),
        );
        painter.rect_filled(
            egui::Rect::from_center_size(egui::pos2(cx, gel_top), egui::vec2(well_w, 6.0)),
            egui::CornerRadius::same(1),
            egui::Color32::from_rgb(30, 41, 59),
        );

        let max_bp = bands.iter().copied().max().unwrap_or(1000).max(1) as f32;
        for &bp in bands {
            let y = gel_top + gel_relative_migration(bp, st.agarose_pct) * gel_h;
            let mass_rel = ((bp as f32) / max_bp).sqrt().clamp(0.35, 1.0);
            let thick = 2.2 + mass_rel * 2.4;
            // Glow halo
            let glow_rect =
                egui::Rect::from_center_size(egui::pos2(cx, y), egui::vec2(well_w + 4.0, thick + 3.5));
            painter.rect_filled(
                glow_rect,
                egui::CornerRadius::same(3),
                egui::Color32::from_rgba_unmultiplied(56, 189, 248, (mass_rel * 70.0) as u8),
            );
            let brect = egui::Rect::from_center_size(egui::pos2(cx, y), egui::vec2(well_w, thick));
            painter.rect_filled(
                brect,
                egui::CornerRadius::same(1),
                egui::Color32::from_rgba_unmultiplied(
                    125,
                    220,
                    255,
                    (130.0 + mass_rel * 125.0) as u8,
                ),
            );
            if let Some(hp) = hover_pos {
                if glow_rect.expand(4.0).contains(hp) {
                    hover_tip = Some(format!("Lane: {}\nBand size: {} bp", title, bp));
                }
            }
        }
    }

    if let Some(tip) = hover_tip {
        response.on_hover_text(tip);
    }
}

// ===========================================================================
// Sub-Tab 2: Golden Gate Assembly (Type IIS) + Primer Designer
// ===========================================================================

fn draw_golden_gate_tab(
    st: &mut CloningState,
    prefs: &crate::model::preferences::Preferences,
    ui: &mut egui::Ui,
    dark: bool,
    zh: bool,
    actions: &mut Vec<CloningAction>,
) {
    egui::ScrollArea::vertical()
        .id_salt("cloning_gg_scroll")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.label(egui::RichText::new(tr(zh, "Type IIS Enzyme:", "Type IIS 内切酶:")).strong());
                let cur_enz = TYPE_IIS_ENZYMES[st.gg_enzyme_idx.min(TYPE_IIS_ENZYMES.len() - 1)];
                egui::ComboBox::from_id_salt("gg_enzyme_cb")
                    .selected_text(format!(
                        "{} ({} {}/{})",
                        cur_enz.name,
                        cur_enz.recognition,
                        cur_enz.cut_top_offset,
                        cur_enz.cut_bottom_offset
                    ))
                    .show_ui(ui, |ui| {
                        for (i, e) in TYPE_IIS_ENZYMES.iter().enumerate() {
                            ui.selectable_value(
                                &mut st.gg_enzyme_idx,
                                i,
                                format!("{} ({} {}/{})", e.name, e.recognition, e.cut_top_offset, e.cut_bottom_offset),
                            );
                        }
                    });

                ui.label(tr(zh, "Product:", "组装产物名:"));
                ui.add(egui::TextEdit::singleline(&mut st.gg_product_name).desired_width(140.0));

                if ui
                    .button(
                        egui::RichText::new(tr(zh, "⚡ Assemble Golden Gate", "⚡ 运行 Golden Gate 组装"))
                            .strong(),
                    )
                    .clicked()
                {
                    let enz = TYPE_IIS_ENZYMES[st.gg_enzyme_idx.min(TYPE_IIS_ENZYMES.len() - 1)];
                    match simulate_golden_gate(&st.gg_parts, enz, &st.gg_product_name) {
                        Ok(res) => {
                            st.last_error.clear();
                            st.gg_res = Some(res);
                        }
                        Err(e) => {
                            st.gg_res = None;
                            st.last_error = e;
                        }
                    }
                }
                if ui.small_button(tr(zh, "+ Add Part", "+ 添加片段")).clicked() {
                    let n = st.gg_parts.len();
                    st.gg_parts.push(GoldenGatePart {
                        name: format!("Part_{}", n),
                        sequence: String::new(),
                        is_vector_backbone: false,
                        features: Vec::new(),
                    });
                }
                if ui.small_button(tr(zh, "Load 3-Part Demo", "载入 3 片段示例")).clicked() {
                    st.gg_parts = demo_golden_gate_parts();
                    st.gg_enzyme_idx = 0;
                    st.gg_res = None;
                }
            });

            ui.add_space(4.0);

            let mut remove_idx = None;
            for (idx, part) in st.gg_parts.iter_mut().enumerate() {
                egui::Frame::new()
                    .fill(if dark {
                        egui::Color32::from_rgb(26, 30, 38)
                    } else {
                        egui::Color32::from_rgb(245, 248, 252)
                    })
                    .corner_radius(egui::CornerRadius::same(6))
                    .inner_margin(egui::Margin::symmetric(8, 6))
                    .show(ui, |ui| {
                        ui.horizontal(|ui| {
                            ui.label(format!("#{}", idx + 1));
                            ui.add(egui::TextEdit::singleline(&mut part.name).desired_width(150.0));
                            ui.checkbox(
                                &mut part.is_vector_backbone,
                                tr(zh, "Circular Acceptor Backbone", "环状受体载体"),
                            );
                            ui.label(format!("({} bp)", part.sequence.len()));
                            if idx >= 2 && ui.small_button("🗑").clicked() {
                                remove_idx = Some(idx);
                            }
                        });
                        ui.add(
                            egui::TextEdit::multiline(&mut part.sequence)
                                .font(egui::TextStyle::Monospace)
                                .desired_rows(2)
                                .desired_width(f32::INFINITY),
                        );
                    });
                ui.add_space(3.0);
            }
            if let Some(ri) = remove_idx {
                st.gg_parts.remove(ri);
            }

            if let Some(ref res) = st.gg_res {
                ui.separator();
                for w in &res.warnings {
                    ui.colored_label(egui::Color32::from_rgb(218, 138, 22), format!("⚠ {}", w));
                }
                ui.horizontal_wrapped(|ui| {
                    ui.label(
                        egui::RichText::new(format!(
                            "✅ {} ({} bp | {})",
                            res.assembled_plasmid.name,
                            res.assembled_plasmid.len(),
                            res.junctions.join(" ")
                        ))
                        .strong()
                        .color(egui::Color32::from_rgb(42, 157, 143)),
                    );
                    if ui
                        .button(tr(zh, "🗺 Open in Plasmid Map", "🗺 在质粒图谱打开"))
                        .clicked()
                    {
                        actions.push(CloningAction::OpenInPlasmidMap(
                            res.assembled_plasmid.clone(),
                        ));
                    }
                });
            }

            ui.separator();

            // Golden Gate Auto-Primer Designer
            ui.label(
                egui::RichText::new(tr(
                    zh,
                    "🎯 Golden Gate Overhang Primer Designer",
                    "🎯 Golden Gate 粘末端引物自动设计",
                ))
                .strong(),
            );
            ui.horizontal_wrapped(|ui| {
                ui.label(tr(zh, "Part:", "片段名:"));
                ui.add(egui::TextEdit::singleline(&mut st.gg_primer_part_name).desired_width(110.0));
                ui.label(tr(zh, "5' Overhang:", "左粘末端:"));
                ui.add(egui::TextEdit::singleline(&mut st.gg_primer_left_ov).desired_width(58.0));
                ui.label(tr(zh, "3' Overhang:", "右粘末端:"));
                ui.add(egui::TextEdit::singleline(&mut st.gg_primer_right_ov).desired_width(58.0));
                ui.label("Target Tm:");
                ui.add(egui::DragValue::new(&mut st.gg_primer_target_tm).range(50.0..=72.0).suffix(" °C"));
                if ui
                    .button(tr(zh, "Design Primers", "生成 Golden Gate 引物"))
                    .clicked()
                {
                    let enz = TYPE_IIS_ENZYMES[st.gg_enzyme_idx.min(TYPE_IIS_ENZYMES.len() - 1)];
                    match design_golden_gate_primers(
                        &st.gg_primer_part_name,
                        &st.gg_primer_insert_seq,
                        enz,
                        &st.gg_primer_left_ov,
                        &st.gg_primer_right_ov,
                        st.gg_primer_target_tm,
                        prefs,
                    ) {
                        Ok(pp) => {
                            st.last_error.clear();
                            st.gg_primer_res = Some(pp);
                        }
                        Err(e) => {
                            st.gg_primer_res = None;
                            st.last_error = e;
                        }
                    }
                }
            });
            ui.add(
                egui::TextEdit::multiline(&mut st.gg_primer_insert_seq)
                    .font(egui::TextStyle::Monospace)
                    .desired_rows(2)
                    .desired_width(f32::INFINITY),
            );
            if let Some(ref pp) = st.gg_primer_res {
                ui.label(
                    egui::RichText::new(format!(
                        "Fwd ({} nt, bind Tm {:.1}°C): {}",
                        pp.fwd_total_len, pp.fwd_binding_tm_c, pp.fwd_primer
                    ))
                    .monospace(),
                );
                ui.label(
                    egui::RichText::new(format!(
                        "Rev ({} nt, bind Tm {:.1}°C): {}",
                        pp.rev_total_len, pp.rev_binding_tm_c, pp.rev_primer
                    ))
                    .monospace(),
                );
                if ui
                    .small_button(tr(zh, "💾 Save Primers to DB", "💾 引物存入数据库"))
                    .clicked()
                {
                    actions.push(CloningAction::SavePrimersToDb(vec![
                        (
                            format!("{}_GG_F", pp.part_name),
                            PrimerStrand::Sense,
                            pp.fwd_primer.clone(),
                            format!("Golden Gate {} ({})", pp.enzyme_name, pp.left_overhang),
                        ),
                        (
                            format!("{}_GG_R", pp.part_name),
                            PrimerStrand::AntiSense,
                            pp.rev_primer.clone(),
                            format!("Golden Gate {} ({})", pp.enzyme_name, pp.right_overhang),
                        ),
                    ]));
                }
            }
        });
}

// ===========================================================================
// Sub-Tab 3: Gibson Assembly + Automatic Overlap Primer Designer
// ===========================================================================

fn draw_gibson_tab(
    st: &mut CloningState,
    prefs: &crate::model::preferences::Preferences,
    ui: &mut egui::Ui,
    dark: bool,
    zh: bool,
    actions: &mut Vec<CloningAction>,
) {
    egui::ScrollArea::vertical()
        .id_salt("cloning_gibson_scroll")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            ui.horizontal_wrapped(|ui| {
                ui.checkbox(
                    &mut st.gibson_circular,
                    tr(zh, "Circular Assembly", "环状组装"),
                );
                ui.checkbox(
                    &mut st.gibson_direct_overlap_mode,
                    tr(
                        zh,
                        "Fragments already carry overlaps (simulate only)",
                        "片段已自带同源臂（仅模拟拼接）",
                    ),
                );
                ui.label(tr(zh, "Overlap:", "重叠长度:"));
                ui.add(egui::DragValue::new(&mut st.gibson_overlap_len).range(15..=45).suffix(" bp"));
                ui.label(tr(zh, "Anneal Tm:", "退火 Tm:"));
                ui.add(egui::DragValue::new(&mut st.gibson_target_tm).range(50.0..=72.0).suffix(" °C"));
                ui.label(tr(zh, "Product:", "产物名:"));
                ui.add(egui::TextEdit::singleline(&mut st.gibson_product_name).desired_width(140.0));

                if ui
                    .button(
                        egui::RichText::new(tr(
                            zh,
                            "⚡ Run Gibson & Design Primers",
                            "⚡ 生成重叠引物并组装",
                        ))
                        .strong(),
                    )
                    .clicked()
                {
                    let r = if st.gibson_direct_overlap_mode {
                        simulate_gibson_direct_overlaps(
                            &st.gibson_parts,
                            st.gibson_overlap_len,
                            st.gibson_circular,
                            &st.gibson_product_name,
                            prefs,
                        )
                    } else {
                        design_gibson_assembly(
                            &st.gibson_parts,
                            st.gibson_overlap_len,
                            st.gibson_target_tm,
                            st.gibson_circular,
                            &st.gibson_product_name,
                            prefs,
                        )
                    };
                    match r {
                        Ok(res) => {
                            st.last_error.clear();
                            st.gibson_res = Some(res);
                        }
                        Err(e) => {
                            st.gibson_res = None;
                            st.last_error = e;
                        }
                    }
                }
                if ui.small_button(tr(zh, "+ Add Fragment", "+ 添加片段")).clicked() {
                    let n = st.gibson_parts.len() + 1;
                    st.gibson_parts.push(GibsonFragment {
                        name: format!("Fragment_{}", n),
                        sequence: String::new(),
                        features: Vec::new(),
                    });
                }
                if ui.small_button(tr(zh, "Load Demo", "载入示例")).clicked() {
                    st.gibson_parts = demo_gibson_parts();
                    st.gibson_res = None;
                }
            });

            ui.add_space(4.0);
            let mut rem_idx = None;
            for (i, frag) in st.gibson_parts.iter_mut().enumerate() {
                egui::Frame::new()
                    .fill(if dark {
                        egui::Color32::from_rgb(26, 30, 38)
                    } else {
                        egui::Color32::from_rgb(245, 248, 252)
                    })
                    .corner_radius(egui::CornerRadius::same(6))
                    .inner_margin(egui::Margin::symmetric(8, 6))
                    .show(ui, |ui| {
                        ui.horizontal(|ui| {
                            ui.label(format!("#{}", i + 1));
                            ui.add(egui::TextEdit::singleline(&mut frag.name).desired_width(160.0));
                            ui.label(format!("({} bp)", frag.sequence.len()));
                            if i >= 2 && ui.small_button("🗑").clicked() {
                                rem_idx = Some(i);
                            }
                        });
                        ui.add(
                            egui::TextEdit::multiline(&mut frag.sequence)
                                .font(egui::TextStyle::Monospace)
                                .desired_rows(2)
                                .desired_width(f32::INFINITY),
                        );
                    });
                ui.add_space(3.0);
            }
            if let Some(ri) = rem_idx {
                st.gibson_parts.remove(ri);
            }

            if let Some(ref res) = st.gibson_res {
                ui.separator();
                for w in &res.warnings {
                    ui.colored_label(egui::Color32::from_rgb(218, 138, 22), format!("⚠ {}", w));
                }
                ui.horizontal_wrapped(|ui| {
                    ui.label(
                        egui::RichText::new(format!(
                            "✅ {} ({} bp | {} junctions)",
                            res.assembled_plasmid.name,
                            res.assembled_plasmid.len(),
                            res.junctions.len()
                        ))
                        .strong()
                        .color(egui::Color32::from_rgb(42, 157, 143)),
                    );
                    if ui
                        .button(tr(zh, "🗺 Open in Plasmid Map", "🗺 在质粒图谱打开"))
                        .clicked()
                    {
                        actions.push(CloningAction::OpenInPlasmidMap(
                            res.assembled_plasmid.clone(),
                        ));
                    }
                    if !res.primers.is_empty()
                        && ui
                            .button(tr(zh, "💾 Save All Primers to DB", "💾 全部重叠引物入库"))
                            .clicked()
                    {
                        let mut batch = Vec::new();
                        for p in &res.primers {
                            batch.push((
                                p.fwd_name.clone(),
                                PrimerStrand::Sense,
                                p.fwd_full.clone(),
                                format!("Gibson overlap primer (anneal Tm {:.1}°C)", p.fwd_anneal_tm_c),
                            ));
                            batch.push((
                                p.rev_name.clone(),
                                PrimerStrand::AntiSense,
                                p.rev_full.clone(),
                                format!("Gibson overlap primer (anneal Tm {:.1}°C)", p.rev_anneal_tm_c),
                            ));
                        }
                        actions.push(CloningAction::SavePrimersToDb(batch));
                    }
                });

                // Junctions table
                for j in &res.junctions {
                    ui.label(
                        egui::RichText::new(format!(
                            "Junction {} → {}: {} ({} bp | Tm {:.1}°C | GC {:.1}% | ΔG {:.2} kcal/mol)",
                            j.from_fragment,
                            j.to_fragment,
                            j.overlap_seq,
                            j.overlap_len,
                            j.overlap_tm_c,
                            j.overlap_gc_percent,
                            j.hairpin_dg
                        ))
                        .small()
                        .monospace(),
                    );
                }

                // Generated overlap primers
                if !res.primers.is_empty() {
                    ui.add_space(4.0);
                    ui.label(
                        egui::RichText::new(tr(
                            zh,
                            "Generated Overlap Primers (5' homology tail + 3' annealing core):",
                            "自动生成的重叠引物（5' 同源臂 + 3' 退火核心）：",
                        ))
                        .strong(),
                    );
                    for p in &res.primers {
                        ui.label(
                            egui::RichText::new(format!(
                                "{}: [{}]{}  (anneal Tm {:.1}°C | ΔG {:.2})",
                                p.fwd_name, p.fwd_tail_5p, p.fwd_anneal_3p, p.fwd_anneal_tm_c, p.fwd_hairpin_dg
                            ))
                            .monospace()
                            .size(11.5),
                        );
                        ui.label(
                            egui::RichText::new(format!(
                                "{}: [{}]{}  (anneal Tm {:.1}°C | ΔG {:.2})",
                                p.rev_name, p.rev_tail_5p, p.rev_anneal_3p, p.rev_anneal_tm_c, p.rev_hairpin_dg
                            ))
                            .monospace()
                            .size(11.5),
                        );
                    }
                }
            }
        });
}

// ===========================================================================
// Sub-Tab 4: Gateway Cloning (BP & LR Recombination + attB Primer Design)
// ===========================================================================

fn draw_gateway_tab(
    st: &mut CloningState,
    prefs: &crate::model::preferences::Preferences,
    ui: &mut egui::Ui,
    dark: bool,
    zh: bool,
    actions: &mut Vec<CloningAction>,
) {
    egui::ScrollArea::vertical()
        .id_salt("cloning_gw_scroll")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            // Step 1: attB Primer Design
            ui.label(
                egui::RichText::new(tr(
                    zh,
                    "Step 1: Design attB1 / attB2 PCR Primers for Insert",
                    "步骤 1：为目标基因自动设计 attB1 / attB2 扩增引物",
                ))
                .strong(),
            );
            ui.horizontal_wrapped(|ui| {
                ui.label(tr(zh, "Insert:", "基因名:"));
                ui.add(egui::TextEdit::singleline(&mut st.gw_insert_name).desired_width(130.0));
                ui.checkbox(&mut st.gw_add_kozak, tr(zh, "Add Kozak (CCACC)", "附加 Kozak (CCACC)"));
                ui.label("Tm:");
                ui.add(egui::DragValue::new(&mut st.gw_target_tm).range(50.0..=70.0).suffix(" °C"));
                if ui
                    .button(tr(zh, "🎯 Generate attB Primers", "🎯 生成 attB1/attB2 引物"))
                    .clicked()
                {
                    match design_gateway_attb_primers(
                        &st.gw_insert_name,
                        &st.gw_insert_seq,
                        st.gw_add_kozak,
                        st.gw_target_tm,
                        prefs,
                    ) {
                        Ok(ap) => {
                            st.last_error.clear();
                            st.gw_attb_primers = Some(ap);
                        }
                        Err(e) => {
                            st.gw_attb_primers = None;
                            st.last_error = e;
                        }
                    }
                }
            });
            ui.add(
                egui::TextEdit::multiline(&mut st.gw_insert_seq)
                    .font(egui::TextStyle::Monospace)
                    .desired_rows(2)
                    .desired_width(f32::INFINITY),
            );
            if let Some(ref ap) = st.gw_attb_primers {
                ui.label(
                    egui::RichText::new(format!(
                        "attB1-Fwd ({} nt, Tm {:.1}°C): {}",
                        ap.fwd_attb1_primer.len(),
                        ap.fwd_anneal_tm_c,
                        ap.fwd_attb1_primer
                    ))
                    .monospace()
                    .size(11.5),
                );
                ui.label(
                    egui::RichText::new(format!(
                        "attB2-Rev ({} nt, Tm {:.1}°C): {}",
                        ap.rev_attb2_primer.len(),
                        ap.rev_anneal_tm_c,
                        ap.rev_attb2_primer
                    ))
                    .monospace()
                    .size(11.5),
                );
                ui.horizontal(|ui| {
                    if ui.small_button(tr(zh, "📋 Copy attB1-Fwd", "📋 复制 Fwd")).clicked() {
                        actions.push(CloningAction::CopyText(
                            ap.fwd_attb1_primer.clone(),
                            "Copied attB1 forward primer.".to_string(),
                        ));
                    }
                    if ui
                        .small_button(tr(zh, "💾 Save to Primer DB", "💾 存入引物数据库"))
                        .clicked()
                    {
                        actions.push(CloningAction::SavePrimersToDb(vec![
                            (
                                format!("{}_attB1_F", ap.insert_name),
                                PrimerStrand::Sense,
                                ap.fwd_attb1_primer.clone(),
                                "Gateway attB1 primer".to_string(),
                            ),
                            (
                                format!("{}_attB2_R", ap.insert_name),
                                PrimerStrand::AntiSense,
                                ap.rev_attb2_primer.clone(),
                                "Gateway attB2 primer".to_string(),
                            ),
                        ]));
                    }
                });
            }

            ui.separator();

            // Step 2: BP Reaction (attB-PCR x pDONR -> pENTR)
            ui.label(
                egui::RichText::new(tr(
                    zh,
                    "Step 2: BP Clonase Recombination (attB × pDONR [attP1/P2] → pENTR [attL1/L2])",
                    "步骤 2：BP 重组反应（attB 产物 × pDONR [attP1/P2] → 入门克隆 pENTR [attL1/L2]）",
                ))
                .strong(),
            );
            ui.horizontal_wrapped(|ui| {
                ui.label(format!(
                    "Donor: {} ({} bp)",
                    st.gw_donor_doc.name,
                    st.gw_donor_doc.len()
                ));
                ui.label(tr(zh, "Entry Clone:", "入门克隆名:"));
                ui.add(egui::TextEdit::singleline(&mut st.gw_entry_name).desired_width(140.0));
                if ui
                    .button(egui::RichText::new(tr(zh, "⚡ Run BP Reaction", "⚡ 模拟 BP 重组")).strong())
                    .clicked()
                {
                    // Auto-generate attB PCR product if user hasn't clicked Step 1 yet
                    let attb_prod = if let Some(ref ap) = st.gw_attb_primers {
                        ap.attb_flanked_pcr_product.clone()
                    } else {
                        match design_gateway_attb_primers(
                            &st.gw_insert_name,
                            &st.gw_insert_seq,
                            st.gw_add_kozak,
                            st.gw_target_tm,
                            prefs,
                        ) {
                            Ok(ap) => {
                                let seq = ap.attb_flanked_pcr_product.clone();
                                st.gw_attb_primers = Some(ap);
                                seq
                            }
                            Err(e) => {
                                st.last_error = e;
                                return;
                            }
                        }
                    };
                    match simulate_gateway_bp(&attb_prod, &st.gw_donor_doc, &st.gw_entry_name) {
                        Ok(res) => {
                            st.last_error.clear();
                            st.gw_bp_res = Some(res);
                        }
                        Err(e) => {
                            st.gw_bp_res = None;
                            st.last_error = e;
                        }
                    }
                }
            });

            if let Some(ref bp) = st.gw_bp_res {
                egui::Frame::new()
                    .fill(if dark {
                        egui::Color32::from_rgb(24, 42, 38)
                    } else {
                        egui::Color32::from_rgb(234, 250, 244)
                    })
                    .corner_radius(egui::CornerRadius::same(6))
                    .inner_margin(egui::Margin::symmetric(8, 5))
                    .show(ui, |ui| {
                        ui.label(&bp.recombination_summary);
                        if ui
                            .small_button(tr(zh, "🗺 View pENTR in Plasmid Map", "🗺 在质粒图谱查看 pENTR"))
                            .clicked()
                        {
                            actions.push(CloningAction::OpenInPlasmidMap(
                                bp.product_plasmid.clone(),
                            ));
                        }
                    });
            }

            ui.separator();

            // Step 3: LR Reaction (pENTR x pDEST -> Expression Clone)
            ui.label(
                egui::RichText::new(tr(
                    zh,
                    "Step 3: LR Clonase Recombination (pENTR [attL1/L2] × pDEST [attR1/R2] → Expression Clone [attB1/B2])",
                    "步骤 3：LR 重组反应（入门克隆 pENTR [attL1/L2] × 目的载体 pDEST [attR1/R2] → 表达质粒 [attB1/B2]）",
                ))
                .strong(),
            );
            ui.horizontal_wrapped(|ui| {
                ui.label(format!(
                    "Destination: {} ({} bp)",
                    st.gw_dest_doc.name,
                    st.gw_dest_doc.len()
                ));
                ui.label(tr(zh, "Expression Clone:", "表达质粒名:"));
                ui.add(egui::TextEdit::singleline(&mut st.gw_expr_name).desired_width(140.0));
                let has_entry = st.gw_bp_res.is_some();
                if ui
                    .add_enabled(
                        has_entry,
                        egui::Button::new(
                            egui::RichText::new(tr(zh, "⚡ Run LR Reaction", "⚡ 模拟 LR 重组"))
                                .strong(),
                        ),
                    )
                    .clicked()
                {
                    if let Some(ref bp) = st.gw_bp_res {
                        match simulate_gateway_lr(
                            &bp.product_plasmid,
                            &st.gw_dest_doc,
                            &st.gw_expr_name,
                        ) {
                            Ok(lr) => {
                                st.last_error.clear();
                                st.gw_lr_res = Some(lr);
                            }
                            Err(e) => {
                                st.gw_lr_res = None;
                                st.last_error = e;
                            }
                        }
                    }
                }
            });

            if let Some(ref lr) = st.gw_lr_res {
                egui::Frame::new()
                    .fill(if dark {
                        egui::Color32::from_rgb(24, 38, 52)
                    } else {
                        egui::Color32::from_rgb(232, 244, 255)
                    })
                    .corner_radius(egui::CornerRadius::same(6))
                    .inner_margin(egui::Margin::symmetric(8, 5))
                    .show(ui, |ui| {
                        ui.label(&lr.recombination_summary);
                        if ui
                            .small_button(tr(
                                zh,
                                "🗺 View Expression Clone in Plasmid Map",
                                "🗺 在质粒图谱查看表达质粒",
                            ))
                            .clicked()
                        {
                            actions.push(CloningAction::OpenInPlasmidMap(
                                lr.product_plasmid.clone(),
                            ));
                        }
                    });
            }
        });
}
