use crate::bio::oligo_tools::{
    calc_oligo_tm, complementarity_with_dna, compute_planar_fold_layout, pcr_step1_filter,
    pcr_step2_refine, export_fold_svg, fold_dna_mfe_zuker, run_mispriming_analysis,
    search_oligo_db_against_dna, sort_pcr_pairs, two_primer_complementarity,
};
use crate::bio::structure::{analyze_primer, analyze_primer_pair};
use crate::model::oligo::{
    DnaCompHit, PcrCandidate, PcrPair, PcrSortBy, PcrStep1Params,
    PcrStep2Params, RestrictionSiteFilter, OligoTmParams, OligoTmResult,
    HybridizationType, MfeFoldResult, MisprimingHit, MisprimingParams, OligoDatabase,
    OligoDbSearchHit, OligoRecord, TwoPrimerCompResult,
};
use crate::model::iupac::sanitize_dna;
use crate::model::primer::PrimerStrand;
use crate::ui::app::PrimerManApp;
use crate::ui::{base_color, tr};
use eframe::egui;

/// Built-in public-domain human TNF-alpha coding sequence (NCBI RefSeq NM_000594)
/// used as a ready-to-run demo template on all platforms.
pub const DEMO_TEMPLATE_SEQ: &str = "ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAGACAGGGGGGCCCCAGGGCTCCAGGCGGTGCTTGTTCCTCAGCCTCTTCTCCTTCCTGATCGTGGCAGGCGCCACCACGCTCTTCTGCCTGCTGCACTTTGGAGTGATCGGCCCCCAGAGGGAAGAGTTCCCCAGGGACCTCTCTCTAATCAGCCCTCTGGCCCAGGCAGTCAGATCATCTTCTCGAACCCCGAGTGACAAGCCTGTAGCCCATGTTGTAGCAAACCCTCAAGCTGAGGGGCAGCTCCAGTGGCTGAACCGCCGGGCCAATGCCCTCCTGGCCAATGGCGTGGAGCTGAGAGATAACCAGCTGGTGGTGCCATCAGAGGGCCTGTACCTCATCTACTCCCAGGTCCTCTTCAAGGGCCAAGGCTGCCCCTCCACCCATGTGCTCCTCACCCACACCATCAGCCGCATCGCCGTCTCCTACCAGACCAAGGTCAACCTCCTCTCTGCCATCAAGAGCCCCTGCCAGAGGGAGACCCCAGAGGGGGCTGAGGCCAAGCCCTGGTATGAGCCCATCTATCTGGGAGGGGTCTTCCAGCTGGAGAAGGGTGACCGACTCAGCGCTGAGATCAATCGGCCCGACTATCTCGACTTTGCCGAGTCTGGGCAGGTCTACTTTGGGATCATTGCCCTGTGA";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OligoSubTab {
    OligoDb,
    MeltingTemp,
    SelfComp,
    Complementarity,
    PcrWizard,
    Mispriming,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OdbSortCol {
    Name,
    Source,
    Length,
    Tm,
}

pub struct OligoToolsState {
    pub sub_tab: OligoSubTab,
    // Oligo Database
    pub oligo_db: OligoDatabase,
    pub odb_len_query: String,
    pub odb_sort_col: OdbSortCol,
    pub odb_selected_idx: Option<usize>,
    pub odb_edit_name: String,
    pub odb_edit_source: String,
    pub odb_edit_memo: String,
    pub odb_edit_seq: String,
    pub odb_search_max_mm: usize,
    pub odb_search_hits: Vec<OligoDbSearchHit>,
    // Loaded Primers (memory)
    pub primer1: String,
    pub primer2: String,
    // Melting Temperature
    pub tm_params: OligoTmParams,
    pub tm_result: Option<OligoTmResult>,
    // Self-complementarity (Zuker MFE)
    pub mfe_result: Option<MfeFoldResult>,
    pub fold_zoom: f32,
    pub fold_pan: egui::Vec2,
    pub fold_rotation_deg: f32,
    pub fold_show_numbers: bool,
    pub fold_show_text_in_graph: bool,
    pub fold_color_bases: bool,
    pub fold_arc_mode: bool,
    // DNA & Two-primer Complementarity
    pub dna_comp_min_len: usize,
    pub dna_comp_hits: Vec<DnaCompHit>,
    pub two_primer_res: Option<TwoPrimerCompResult>,
    // 3-Step PCR Wizard
    pub wizard_step: u8,
    pub step1_params: PcrStep1Params,
    pub step2_params: PcrStep2Params,
    pub step1_sense: Vec<PcrCandidate>,
    pub step1_anti: Vec<PcrCandidate>,
    pub step3_pairs: Vec<PcrPair>,
    pub selected_pair_idx: Option<usize>,
    pub sort_by: PcrSortBy,
    // Mispriming
    pub mispriming_params: MisprimingParams,
    pub mispriming_hits: Vec<MisprimingHit>,
}

impl Default for OligoToolsState {
    fn default() -> Self {
        let mut oligo_db = OligoDatabase::default();
        oligo_db.records.push(OligoRecord::new(
            "Demo_Fwd_1".to_string(),
            "Sample_TNF_CDS".to_string(),
            "Forward demo primer".to_string(),
            "ATGAGCACTGAAAGCATGATCC".to_string(),
        ));
        oligo_db.records.push(OligoRecord::new(
            "Demo_Rev_1".to_string(),
            "Sample_TNF_CDS".to_string(),
            "Reverse demo primer".to_string(),
            "TCACAGGGCAATGATCCCAAAG".to_string(),
        ));
        oligo_db.records.push(OligoRecord::new(
            "Demo_Probe_1".to_string(),
            "Sample_TNF_CDS".to_string(),
            "Internal demo probe".to_string(),
            "GCCTGTAGCCCATGTTGTAGCA".to_string(),
        ));
        let default_p1 = oligo_db.records[0].seq.clone();
        let default_p2 = oligo_db.records[1].seq.clone();
        let mut st = Self {
            sub_tab: OligoSubTab::OligoDb,
            oligo_db,
            odb_len_query: String::new(),
            odb_sort_col: OdbSortCol::Name,
            odb_selected_idx: None,
            odb_edit_name: String::new(),
            odb_edit_source: String::new(),
            odb_edit_memo: String::new(),
            odb_edit_seq: String::new(),
            odb_search_max_mm: 0,
            odb_search_hits: Vec::new(),
            primer1: default_p1,
            primer2: default_p2,
            tm_params: OligoTmParams::default(),
            tm_result: None,
            mfe_result: None,
            fold_zoom: 1.0,
            fold_pan: egui::Vec2::ZERO,
            fold_rotation_deg: 0.0,
            fold_show_numbers: true,
            fold_show_text_in_graph: true,
            fold_color_bases: true,
            fold_arc_mode: false,
            dna_comp_min_len: 10,
            dna_comp_hits: Vec::new(),
            two_primer_res: None,
            wizard_step: 1,
            step1_params: PcrStep1Params::default(),
            step2_params: PcrStep2Params::default(),
            step1_sense: Vec::new(),
            step1_anti: Vec::new(),
            step3_pairs: Vec::new(),
            selected_pair_idx: None,
            sort_by: PcrSortBy::ProductSize,
            mispriming_params: MisprimingParams::default(),
            mispriming_hits: Vec::new(),
        };
        st.tm_result = Some(calc_oligo_tm(&st.primer1, &st.tm_params));
        st
    }
}

pub fn draw(app: &mut PrimerManApp, ui: &mut egui::Ui) {
    let zh = app.is_zh();

    // Shared Loaded Primer bar
    ui.group(|ui| {
        ui.horizontal_wrapped(|ui| {
            ui.label(egui::RichText::new(tr(zh, "Primer 1 (5'→3'):", "引物 1 (5'→3'):")).strong());
            if ui
                .add(
                    egui::TextEdit::singleline(&mut app.oligo_tools.primer1)
                        .desired_width(240.0)
                        .font(egui::TextStyle::Monospace),
                )
                .changed()
            {
                app.oligo_tools.primer1 = sanitize_dna(&app.oligo_tools.primer1);
            }
            if ui.button(tr(zh, "← Current Sense", "← 取当前正义引物")).clicked() {
                if let Some(p) = &app.current_pair {
                    app.oligo_tools.primer1 = p.sense.sequence.clone();
                }
            }
            if ui
                .add_enabled(
                    !app.oligo_tools.primer1.trim().is_empty(),
                    egui::Button::new(tr(zh, "💾 Save to DB…", "💾 命名入库…")),
                )
                .on_hover_text(tr(zh, "Save Primer 1 to Primer DB with a custom name", "自定义名称将引物 1 存入引物库"))
                .clicked()
            {
                let seq = app.oligo_tools.primer1.clone();
                app.open_save_single_primer_dialog(
                    "Oligo_1",
                    PrimerStrand::Sense,
                    0,
                    seq,
                    "Saved from Oligo Tools (Primer 1)",
                );
            }
            ui.separator();
            ui.label(egui::RichText::new(tr(zh, "Primer 2 (5'→3'):", "引物 2 (5'→3'):")).strong());
            if ui
                .add(
                    egui::TextEdit::singleline(&mut app.oligo_tools.primer2)
                        .desired_width(240.0)
                        .font(egui::TextStyle::Monospace),
                )
                .changed()
            {
                app.oligo_tools.primer2 = sanitize_dna(&app.oligo_tools.primer2);
            }
            if ui.button(tr(zh, "← Current Anti-sense", "← 取当前反义引物")).clicked() {
                if let Some(p) = &app.current_pair {
                    app.oligo_tools.primer2 = p.antisense.sequence.clone();
                }
            }
            if ui
                .add_enabled(
                    !app.oligo_tools.primer2.trim().is_empty(),
                    egui::Button::new(tr(zh, "💾 Save to DB…", "💾 命名入库…")),
                )
                .on_hover_text(tr(zh, "Save Primer 2 to Primer DB with a custom name", "自定义名称将引物 2 存入引物库"))
                .clicked()
            {
                let seq = app.oligo_tools.primer2.clone();
                app.open_save_single_primer_dialog(
                    "Oligo_2",
                    PrimerStrand::AntiSense,
                    0,
                    seq,
                    "Saved from Oligo Tools (Primer 2)",
                );
            }
            if ui.button(tr(zh, "Load Demo Template", "载入示例模板")).clicked() {
                let id = app.alloc_doc_id();
                let doc = crate::model::sequence::SequenceDocument::new_dna(
                    id,
                    "Sample_TNF_CDS".to_string(),
                    "Human TNF-alpha coding sequence (NCBI RefSeq NM_000594)".to_string(),
                    DEMO_TEMPLATE_SEQ.to_string(),
                );
                let len = doc.active_seq().len().max(1);
                app.push_document(doc);
                app.oligo_tools.step1_params.sense_from = 1;
                app.oligo_tools.step1_params.sense_to = len;
                app.oligo_tools.step1_params.anti_from = 1;
                app.oligo_tools.step1_params.anti_to = len;
                app.set_status("Loaded built-in Sample_TNF_CDS demo template.", false);
            }
        });
    });

    // Oligo tool sub-tab selector
    ui.horizontal_wrapped(|ui| {
        for (tab, label) in [
            (OligoSubTab::OligoDb, tr(zh, "Oligo Database (.ODB)", "寡核苷酸数据库 (.ODB)")),
            (OligoSubTab::MeltingTemp, tr(zh, "Melting Temperature (3 Methods)", "Tm 三算法计算")),
            (OligoSubTab::SelfComp, tr(zh, "Self-Complementarity (MFE)", "自我互补 (Zuker MFE)")),
            (OligoSubTab::Complementarity, tr(zh, "DNA & Two-Primer Comp.", "模板与双引物互补")),
            (OligoSubTab::PcrWizard, tr(zh, "3-Step PCR Design", "三步法 PCR 设计")),
            (OligoSubTab::Mispriming, tr(zh, "Mispriming Analysis", "错配引发分析")),
        ] {
            ui.selectable_value(&mut app.oligo_tools.sub_tab, tab, egui::RichText::new(label).strong());
        }
    });
    ui.separator();

    match app.oligo_tools.sub_tab {
        OligoSubTab::OligoDb => draw_oligo_db(app, ui, zh),
        OligoSubTab::MeltingTemp => draw_melting_temp(app, ui, zh),
        OligoSubTab::SelfComp => draw_self_comp(app, ui, zh),
        OligoSubTab::Complementarity => draw_complementarity(app, ui, zh),
        OligoSubTab::PcrWizard => draw_pcr_wizard(app, ui, zh),
        OligoSubTab::Mispriming => draw_mispriming(app, ui, zh),
    }
}

// ---------------------------------------------------------------------------
// 1. Oligo Database (.ODB + // Text Import/Export + Search)
// ---------------------------------------------------------------------------

fn draw_oligo_db(app: &mut PrimerManApp, ui: &mut egui::Ui, zh: bool) {
    ui.horizontal_wrapped(|ui| {
        ui.label(format!(
            "DB: {} ({} records, updated {})",
            app.oligo_tools.oligo_db.name,
            app.oligo_tools.oligo_db.records.len(),
            app.oligo_tools.oligo_db.last_updated
        ));
        if ui.button(tr(zh, "Open .ODB...", "打开 .ODB...")).clicked() {
            if let Some(p) = rfd::FileDialog::new()
                .add_filter("Oligo Database (*.odb)", &["odb", "ODB"])
                .pick_file()
            {
                match OligoDatabase::load_odb(&p) {
                    Ok(db) => {
                        app.oligo_tools.oligo_db = db;
                        app.oligo_tools.odb_selected_idx = None;
                        app.set_status(format!("Loaded {}", p.display()), false);
                    }
                    Err(e) => app.set_status(e, true),
                }
            }
        }
        if ui.button(tr(zh, "Save .ODB...", "保存 .ODB...")).clicked() {
            if let Some(p) = rfd::FileDialog::new()
                .set_file_name(&app.oligo_tools.oligo_db.name)
                .add_filter("Oligo Database (*.odb)", &["odb"])
                .save_file()
            {
                if let Err(e) = app.oligo_tools.oligo_db.save_odb(&p) {
                    app.set_status(e, true);
                } else {
                    app.set_status(format!("Saved {}", p.display()), false);
                }
            }
        }
        if ui.button(tr(zh, "Import // Text...", "导入 // 文本...")).clicked() {
            if let Some(p) = rfd::FileDialog::new()
                .add_filter("Text", &["txt", "dat", "odb"])
                .pick_file()
            {
                if let Ok(txt) = std::fs::read_to_string(&p) {
                    let n = app.oligo_tools.oligo_db.import_text(&txt);
                    app.set_status(format!("Imported {} oligo records.", n), false);
                }
            }
        }
        if ui.button(tr(zh, "Export // Text...", "导出 // 文本...")).clicked() {
            if let Some(p) = rfd::FileDialog::new()
                .set_file_name("oligo_export.txt")
                .add_filter("Text", &["txt"])
                .save_file()
            {
                let txt = app.oligo_tools.oligo_db.export_text();
                if let Err(e) = std::fs::write(&p, txt) {
                    app.set_status(e.to_string(), true);
                } else {
                    app.set_status(format!("Exported {}", p.display()), false);
                }
            }
        }
    });

    ui.horizontal_wrapped(|ui| {
        ui.label(tr(zh, "Length filter (23, >23, <23):", "长度筛选 (23, >23, <23):"));
        ui.add(egui::TextEdit::singleline(&mut app.oligo_tools.odb_len_query).desired_width(80.0));
        ui.separator();
        ui.label(tr(zh, "Sort:", "排序:"));
        ui.selectable_value(&mut app.oligo_tools.odb_sort_col, OdbSortCol::Name, "Name");
        ui.selectable_value(&mut app.oligo_tools.odb_sort_col, OdbSortCol::Source, "Source");
        ui.selectable_value(&mut app.oligo_tools.odb_sort_col, OdbSortCol::Length, "Length");
        ui.selectable_value(&mut app.oligo_tools.odb_sort_col, OdbSortCol::Tm, "Tm");
        ui.separator();
        ui.label(tr(zh, "Max Mismatch:", "允许错配:"));
        ui.add(egui::DragValue::new(&mut app.oligo_tools.odb_search_max_mm).range(0..=5));
        if ui.button(tr(zh, "Search Current DNA", "搜当前序列")).clicked() {
            if let Some(doc) = app.active_doc() {
                if let Some(dna) = doc.active_dna() {
                    app.oligo_tools.odb_search_hits = search_oligo_db_against_dna(
                        &app.oligo_tools.oligo_db,
                        &[(doc.name.clone(), dna)],
                        app.oligo_tools.odb_search_max_mm,
                    );
                    app.set_status(
                        format!("Found {} oligo hits in current DNA.", app.oligo_tools.odb_search_hits.len()),
                        false,
                    );
                }
            }
        }
        if ui.button(tr(zh, "Search All Open DNA", "搜所有打开序列")).clicked() {
            let targets: Vec<(String, String)> = app
                .docs
                .iter()
                .filter_map(|d| d.active_dna().map(|s| (d.name.clone(), s)))
                .collect();
            app.oligo_tools.odb_search_hits = search_oligo_db_against_dna(
                &app.oligo_tools.oligo_db,
                &targets,
                app.oligo_tools.odb_search_max_mm,
            );
            app.set_status(
                format!("Found {} oligo hits across {} sequences.", app.oligo_tools.odb_search_hits.len(), targets.len()),
                false,
            );
        }
    });

    ui.separator();

    ui.columns(2, |cols| {
        // Left: Record Table
        let mut indices: Vec<usize> = app
            .oligo_tools
            .oligo_db
            .records
            .iter()
            .enumerate()
            .filter(|(_, r)| OligoDatabase::matches_length_query(r.length, &app.oligo_tools.odb_len_query))
            .map(|(i, _)| i)
            .collect();
        match app.oligo_tools.odb_sort_col {
            OdbSortCol::Name => indices.sort_by(|&a, &b| app.oligo_tools.oligo_db.records[a].name.cmp(&app.oligo_tools.oligo_db.records[b].name)),
            OdbSortCol::Source => indices.sort_by(|&a, &b| app.oligo_tools.oligo_db.records[a].source.cmp(&app.oligo_tools.oligo_db.records[b].source)),
            OdbSortCol::Length => indices.sort_by_key(|&i| app.oligo_tools.oligo_db.records[i].length),
            OdbSortCol::Tm => indices.sort_by(|&a, &b| {
                app.oligo_tools.oligo_db.records[b]
                    .tm
                    .partial_cmp(&app.oligo_tools.oligo_db.records[a].tm)
                    .unwrap_or(std::cmp::Ordering::Equal)
            }),
        }

        let mut pick_idx: Option<usize> = None;
        cols[0].label(egui::RichText::new(tr(zh, "Oligo Records", "记录列表")).strong());
        egui::ScrollArea::both().id_salt("odb_table_scroll").max_height(260.0).show(&mut cols[0], |ui| {
            egui::Grid::new("odb_records_grid").striped(true).spacing([10.0, 4.0]).show(ui, |ui| {
                for h in ["Name", "Len", "GC%", "Tm", "Source", "Sequence"] {
                    ui.label(egui::RichText::new(h).strong());
                }
                ui.end_row();
                for idx in indices {
                    let r = &app.oligo_tools.oligo_db.records[idx];
                    let sel = app.oligo_tools.odb_selected_idx == Some(idx);
                    if ui.selectable_label(sel, &r.name).clicked() {
                        pick_idx = Some(idx);
                    }
                    ui.label(format!("{}", r.length));
                    ui.label(format!("{:.1}%", r.gc_pct));
                    ui.label(format!("{:.1}", r.tm));
                    ui.label(&r.source);
                    ui.label(egui::RichText::new(&r.seq).monospace().size(11.0));
                    ui.end_row();
                }
            });
        });
        if let Some(idx) = pick_idx {
            let r = &app.oligo_tools.oligo_db.records[idx];
            app.oligo_tools.odb_selected_idx = Some(idx);
            app.oligo_tools.odb_edit_name = r.name.clone();
            app.oligo_tools.odb_edit_source = r.source.clone();
            app.oligo_tools.odb_edit_memo = r.memo.clone();
            app.oligo_tools.odb_edit_seq = r.seq.clone();
        }

        // Right: Record editor
        cols[1].label(egui::RichText::new(tr(zh, "Edit / Add Record", "编辑 / 新增记录")).strong());
        egui::Grid::new("odb_edit_grid").spacing([8.0, 5.0]).show(&mut cols[1], |ui| {
            ui.label("Name:"); ui.text_edit_singleline(&mut app.oligo_tools.odb_edit_name); ui.end_row();
            ui.label("Source:"); ui.text_edit_singleline(&mut app.oligo_tools.odb_edit_source); ui.end_row();
            ui.label("Memo:"); ui.text_edit_singleline(&mut app.oligo_tools.odb_edit_memo); ui.end_row();
            ui.label("Seq:"); ui.add(egui::TextEdit::singleline(&mut app.oligo_tools.odb_edit_seq).font(egui::TextStyle::Monospace)); ui.end_row();
        });
        cols[1].horizontal_wrapped(|ui| {
            if ui.button(tr(zh, "Save as New", "新增记录")).clicked() {
                if !app.oligo_tools.odb_edit_name.trim().is_empty() && !app.oligo_tools.odb_edit_seq.trim().is_empty() {
                    let rec = OligoRecord::new(
                        app.oligo_tools.odb_edit_name.clone(),
                        app.oligo_tools.odb_edit_source.clone(),
                        app.oligo_tools.odb_edit_memo.clone(),
                        app.oligo_tools.odb_edit_seq.clone(),
                    );
                    app.oligo_tools.oligo_db.records.push(rec);
                    app.oligo_tools.odb_selected_idx = Some(app.oligo_tools.oligo_db.records.len() - 1);
                }
            }
            if let Some(idx) = app.oligo_tools.odb_selected_idx {
                if ui.button(tr(zh, "Update Selected", "更新选中")).clicked() {
                    let rec = OligoRecord::new(
                        app.oligo_tools.odb_edit_name.clone(),
                        app.oligo_tools.odb_edit_source.clone(),
                        app.oligo_tools.odb_edit_memo.clone(),
                        app.oligo_tools.odb_edit_seq.clone(),
                    );
                    if let Some(slot) = app.oligo_tools.oligo_db.records.get_mut(idx) {
                        *slot = rec;
                    }
                }
                if ui.button(tr(zh, "Delete", "删除")).clicked() {
                    app.oligo_tools.oligo_db.records.remove(idx);
                    app.oligo_tools.odb_selected_idx = None;
                }
            }
            if ui.button(tr(zh, "Load → Primer 1", "载入为引物1")).clicked() {
                app.oligo_tools.primer1 = sanitize_dna(&app.oligo_tools.odb_edit_seq);
            }
            if ui.button(tr(zh, "Load → Primer 2", "载入为引物2")).clicked() {
                app.oligo_tools.primer2 = sanitize_dna(&app.oligo_tools.odb_edit_seq);
            }
        });
    });

    if !app.oligo_tools.odb_search_hits.is_empty() {
        ui.separator();
        ui.label(egui::RichText::new(tr(zh, "Oligo Database Search Hits", "数据库比对命中结果")).strong());
        egui::ScrollArea::vertical().id_salt("odb_hits_scroll").max_height(140.0).show(ui, |ui| {
            egui::Grid::new("odb_hits_grid").striped(true).spacing([12.0, 3.0]).show(ui, |ui| {
                for h in ["Oligo", "Target DNA", "Pos (1-based)", "Strand", "Len", "Mismatches", "Matched Seq"] {
                    ui.label(egui::RichText::new(h).strong());
                }
                ui.end_row();
                for hit in &app.oligo_tools.odb_search_hits {
                    ui.label(&hit.oligo_name);
                    ui.label(&hit.doc_name);
                    ui.label(format!("{}", hit.pos_1based));
                    ui.label(if hit.strand_plus { "+" } else { "-" });
                    ui.label(format!("{}", hit.match_len));
                    ui.label(format!("{}", hit.mismatches));
                    ui.label(egui::RichText::new(&hit.matched_seq).monospace());
                    ui.end_row();
                }
            });
        });
    }
}

// ---------------------------------------------------------------------------
// 2. Three-Method Melting Temperature Calculator
// ---------------------------------------------------------------------------

fn draw_melting_temp(app: &mut PrimerManApp, ui: &mut egui::Ui, zh: bool) {
    let mut recalc = false;
    {
        let p = &mut app.oligo_tools.tm_params;
        egui::Grid::new("oligo_tm_params").spacing([12.0, 6.0]).show(ui, |ui| {
            ui.label(tr(zh, "DNA Conc (nM):", "DNA 浓度 (nM):"));
            ui.add(egui::DragValue::new(&mut p.dna_conc_nm).range(0.1..=1_000_000.0).speed(5.0));
            ui.label(tr(zh, "Salt [Na+] (mM):", "盐浓度 [Na+] (mM):"));
            ui.add(egui::DragValue::new(&mut p.salt_mm).range(1.0..=5000.0).speed(5.0));
            ui.end_row();

            ui.label(tr(zh, "Hybridization Type:", "杂交类型:"));
            ui.horizontal(|ui| {
                ui.radio_value(&mut p.hyb_type, HybridizationType::DnaDna, "D:D");
                ui.radio_value(&mut p.hyb_type, HybridizationType::DnaRna, "D:R");
                ui.radio_value(&mut p.hyb_type, HybridizationType::RnaRna, "R:R");
            });
            ui.label(tr(zh, "Formamide (%):", "甲酰胺 (%):"));
            ui.add(egui::DragValue::new(&mut p.formamide_pct).range(0.0..=100.0).speed(1.0));
            ui.end_row();

            ui.label(tr(zh, "Mismatches (bp):", "错配数 (bp):"));
            ui.add(egui::DragValue::new(&mut p.mismatch_count).range(0..=50));
            ui.label("");
            if ui.button(egui::RichText::new(tr(zh, "Show Tm (Recalculate)", "计算 Tm")).strong()).clicked() {
                recalc = true;
            }
            ui.end_row();
        });
    }
    if recalc {
        app.oligo_tools.tm_result = Some(calc_oligo_tm(&app.oligo_tools.primer1, &app.oligo_tools.tm_params));
    }

    if let Some(res) = &app.oligo_tools.tm_result {
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            for (title, val, col) in [
                ("Thermo Tm (Breslauer)", format!("{:.1} °C", res.thermo_tm), egui::Color32::from_rgb(30, 105, 220)),
                ("Hybridization (%GC) Tm", format!("{:.1} °C", res.hyb_tm), egui::Color32::from_rgb(30, 150, 80)),
                ("GC+AT (Wallace) Tm", format!("{:.1} °C", res.gc_at_tm), egui::Color32::from_rgb(175, 105, 15)),
                ("MW (ssDNA)", format!("{:.2} kDa", res.mw_kda), egui::Color32::from_rgb(130, 60, 175)),
            ] {
                ui.group(|ui| {
                    ui.label(title);
                    ui.colored_label(col, egui::RichText::new(val).size(20.0).strong());
                });
            }
        });
        ui.separator();
        ui.label(egui::RichText::new(tr(zh, "Tm Report:", "Tm 文本报告:")).strong());
        let mut rep = res.report_text.clone();
        ui.add(
            egui::TextEdit::multiline(&mut rep)
                .desired_rows(9)
                .desired_width(f32::INFINITY)
                .font(egui::TextStyle::Monospace),
        );
        if ui.button(tr(zh, "Export Report TXT...", "导出报告 TXT...")).clicked() {
            if let Some(path) = rfd::FileDialog::new()
                .set_file_name("primer_tm_report.txt")
                .add_filter("Text", &["txt"])
                .save_file()
            {
                let _ = std::fs::write(path, &res.report_text);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// 3. Self-Complementarity (primerMAN-Style 2D Stem-Loop MFE Viewer)
// ---------------------------------------------------------------------------

fn draw_self_comp(app: &mut PrimerManApp, ui: &mut egui::Ui, zh: bool) {
    if app.oligo_tools.mfe_result.is_none() && app.oligo_tools.primer1.len() >= 5 {
        app.oligo_tools.mfe_result = Some(fold_dna_mfe_zuker(&app.oligo_tools.primer1));
    }

    ui.horizontal_wrapped(|ui| {
        if ui
            .button(egui::RichText::new(tr(zh, "▶ Fold Primer 1", "▶ 折叠引物1")).strong())
            .clicked()
        {
            let res = fold_dna_mfe_zuker(&app.oligo_tools.primer1);
            app.set_status(
                format!("Zuker MFE: ΔG = {:.2} kcal/mol ({} pairs)", res.min_dg_kcal, res.pairs.len()),
                false,
            );
            app.oligo_tools.mfe_result = Some(res);
            app.oligo_tools.fold_pan = egui::Vec2::ZERO;
            app.oligo_tools.fold_zoom = 1.0;
        }
        if ui.button(tr(zh, "Fold Primer 2", "折叠引物2")).clicked() {
            let res = fold_dna_mfe_zuker(&app.oligo_tools.primer2);
            app.set_status(
                format!("Zuker MFE: ΔG = {:.2} kcal/mol ({} pairs)", res.min_dg_kcal, res.pairs.len()),
                false,
            );
            app.oligo_tools.mfe_result = Some(res);
            app.oligo_tools.fold_pan = egui::Vec2::ZERO;
            app.oligo_tools.fold_zoom = 1.0;
        }
        ui.separator();
        ui.selectable_value(
            &mut app.oligo_tools.fold_arc_mode,
            false,
            tr(zh, "2D Stem-Loop", "2D 茎环图"),
        );
        ui.selectable_value(
            &mut app.oligo_tools.fold_arc_mode,
            true,
            tr(zh, "Arc View", "弧线视图"),
        );
        ui.separator();
        ui.checkbox(&mut app.oligo_tools.fold_show_numbers, tr(zh, "Numbers", "编号"));
        ui.checkbox(&mut app.oligo_tools.fold_show_text_in_graph, tr(zh, "Text in Graph", "图内显示序列"));
        ui.checkbox(&mut app.oligo_tools.fold_color_bases, tr(zh, "Color Bases", "碱基着色"));
        if ui.button(tr(zh, "Reset View", "重置视图")).clicked() {
            app.oligo_tools.fold_zoom = 1.0;
            app.oligo_tools.fold_pan = egui::Vec2::ZERO;
            app.oligo_tools.fold_rotation_deg = 0.0;
        }
        if ui.button(tr(zh, "Export SVG...", "导出 SVG...")).clicked() {
            if let Some(res) = &app.oligo_tools.mfe_result {
                if let Some(path) = rfd::FileDialog::new()
                    .set_file_name("primer_fold_2d.svg")
                    .add_filter("SVG Vector Graphic (*.svg)", &["svg"])
                    .save_file()
                {
                    let layout = compute_planar_fold_layout(&res.seq, &res.pairs);
                    let svg = export_fold_svg(res, &layout);
                    match std::fs::write(&path, svg) {
                        Ok(()) => app.set_status(format!("Exported {}", path.display()), false),
                        Err(e) => app.set_status(format!("Export failed: {}", e), true),
                    }
                }
            }
        }
    });

    if !app.oligo_tools.fold_arc_mode {
        ui.horizontal(|ui| {
            ui.label(tr(zh, "Zoom:", "缩放:"));
            ui.add(egui::Slider::new(&mut app.oligo_tools.fold_zoom, 0.4..=3.0).fixed_decimals(2));
            ui.label(tr(zh, "Rotate:", "旋转:"));
            ui.add(egui::Slider::new(&mut app.oligo_tools.fold_rotation_deg, 0.0..=360.0).suffix("°").fixed_decimals(0));
            ui.label(egui::RichText::new(tr(zh, "(Drag to pan, scroll wheel to zoom)", "(拖拽平移，滚轮缩放)")).small().color(egui::Color32::GRAY));
        });
    }

    let Some(res) = app.oligo_tools.mfe_result.clone() else {
        ui.label(tr(
            zh,
            "Click 'Fold Primer 1' to run Zuker-Stiegler + SantaLucia (1998) minimum free energy DNA folding.",
            "点击“折叠引物1”运行 Zuker-Stiegler + SantaLucia (1998) 最小自由能 DNA 折叠预测。",
        ));
        return;
    };

    let dark = app.prefs.dark_mode;
    let avail_h = ui.available_height().max(380.0);
    let desired = egui::vec2(ui.available_width().max(420.0), avail_h);
    let (rect, resp) = ui.allocate_exact_size(desired, egui::Sense::click_and_drag());

    // Handle pan & scroll-wheel zoom
    if !app.oligo_tools.fold_arc_mode {
        if resp.dragged() {
            app.oligo_tools.fold_pan += resp.drag_delta();
        }
        if resp.hovered() {
            let scroll_y = ui.input(|i| i.raw_scroll_delta.y);
            if scroll_y.abs() > 0.1 {
                let factor = (1.0 + scroll_y * 0.0015).clamp(0.85, 1.18);
                app.oligo_tools.fold_zoom = (app.oligo_tools.fold_zoom * factor).clamp(0.4, 3.0);
            }
        }
    }

    let painter = ui.painter_at(rect);
    let bg = if dark {
        egui::Color32::from_rgb(24, 27, 33)
    } else {
        egui::Color32::WHITE
    };
    let fg = if dark {
        egui::Color32::from_rgb(230, 234, 240)
    } else {
        egui::Color32::from_rgb(20, 24, 32)
    };
    painter.rect_filled(rect, 4.0, bg);
    painter.rect_stroke(
        rect,
        4.0,
        egui::Stroke::new(1.0_f32, egui::Color32::GRAY),
        egui::StrokeKind::Inside,
    );

    // primerMAN-style top-left header overlay inside graphic window
    let dg_col = if res.min_dg_kcal < -3.0 {
        egui::Color32::from_rgb(205, 50, 45)
    } else {
        egui::Color32::from_rgb(35, 145, 70)
    };
    painter.text(
        egui::pos2(rect.left() + 12.0, rect.top() + 14.0),
        egui::Align2::LEFT_CENTER,
        format!(
            "Self-Complementarity (DNA)  |  Length: {} bp  |  ΔG°₃₇ = {:.2} kcal/mol  |  Base pairs: {}",
            res.seq.len(),
            res.min_dg_kcal,
            res.pairs.len()
        ),
        egui::FontId::proportional(13.0),
        dg_col,
    );
    if app.oligo_tools.fold_show_text_in_graph {
        painter.text(
            egui::pos2(rect.left() + 12.0, rect.top() + 33.0),
            egui::Align2::LEFT_CENTER,
            format!("5'-{}-3'", res.seq),
            egui::FontId::monospace(12.0),
            fg,
        );
        painter.text(
            egui::pos2(rect.left() + 12.0, rect.top() + 48.0),
            egui::Align2::LEFT_CENTER,
            format!("   {}", res.dot_bracket),
            egui::FontId::monospace(12.0),
            egui::Color32::GRAY,
        );
    }

    if app.oligo_tools.fold_arc_mode {
        // Classic linear arc view (optional toggle)
        let n = res.seq.len().max(1);
        let pad_x = 28.0;
        let base_y = rect.bottom() - 40.0;
        let step_x = (rect.width() - pad_x * 2.0) / n as f32;
        let pos_x = |i: usize| rect.left() + pad_x + (i as f32 + 0.5) * step_x;
        let bytes = res.seq.as_bytes();
        for &(i, j) in &res.pairs {
            let xi = pos_x(i);
            let xj = pos_x(j);
            let mid_x = (xi + xj) * 0.5;
            let span = (xj - xi).abs();
            let height = (span * 0.45).min(rect.height() - 120.0).max(16.0);
            let pts: Vec<egui::Pos2> = (0..=28)
                .map(|t| {
                    let ang = std::f32::consts::PI * (t as f32 / 28.0);
                    egui::pos2(mid_x + ang.cos() * span * 0.5, base_y - 12.0 - ang.sin() * height)
                })
                .collect();
            let col = if (bytes[i] == b'G' && bytes[j] == b'C') || (bytes[i] == b'C' && bytes[j] == b'G') {
                egui::Color32::from_rgb(35, 110, 225)
            } else {
                egui::Color32::from_rgb(220, 80, 65)
            };
            painter.add(egui::Shape::line(pts, egui::Stroke::new(1.8_f32, col)));
        }
        let fid = egui::FontId::monospace((step_x * 0.9).clamp(8.5, 14.0));
        painter.line_segment(
            [egui::pos2(pos_x(0), base_y), egui::pos2(pos_x(n - 1), base_y)],
            egui::Stroke::new(1.0_f32, egui::Color32::from_gray(160)),
        );
        for (i, ch) in res.seq.chars().enumerate() {
            let col = if app.oligo_tools.fold_color_bases {
                base_color(ch, dark)
            } else {
                fg
            };
            painter.text(egui::pos2(pos_x(i), base_y + 12.0), egui::Align2::CENTER_CENTER, ch.to_string(), fid.clone(), col);
        }
        painter.text(egui::pos2(rect.left() + 8.0, base_y + 12.0), egui::Align2::LEFT_CENTER, "5'", egui::FontId::monospace(10.5), fg);
        painter.text(egui::pos2(rect.right() - 8.0, base_y + 12.0), egui::Align2::RIGHT_CENTER, "3'", egui::FontId::monospace(10.5), fg);
        return;
    }

    // primerMAN-Style 2D Planar Stem-Loop Layout
    let layout = compute_planar_fold_layout(&res.seq, &res.pairs);
    let n = res.seq.len();
    if n == 0 {
        return;
    }

    let top_reserve = if app.oligo_tools.fold_show_text_in_graph { 68.0 } else { 32.0 };
    let pad = 42.0;
    let draw_rect = egui::Rect::from_min_max(
        egui::pos2(rect.left() + pad, rect.top() + top_reserve),
        egui::pos2(rect.right() - pad, rect.bottom() - pad),
    );
    let lw = (layout.max_x - layout.min_x).max(40.0);
    let lh = (layout.max_y - layout.min_y).max(40.0);
    let fit_scale = (draw_rect.width() / lw)
        .min(draw_rect.height() / lh)
        .clamp(0.35, 2.2);
    let scale = fit_scale * app.oligo_tools.fold_zoom;
    let lcx = 0.5 * (layout.min_x + layout.max_x);
    let lcy = 0.5 * (layout.min_y + layout.max_y);
    let rad = app.oligo_tools.fold_rotation_deg.to_radians();
    let (sin_r, cos_r) = rad.sin_cos();
    let center_screen = draw_rect.center() + app.oligo_tools.fold_pan;

    let screen_pts: Vec<egui::Pos2> = layout
        .coords
        .iter()
        .map(|&(x, y)| {
            let rx = (x - lcx) * cos_r - (y - lcy) * sin_r;
            let ry = (x - lcx) * sin_r + (y - lcy) * cos_r;
            egui::pos2(center_screen.x + rx * scale, center_screen.y + ry * scale)
        })
        .collect();

    let mut partner = vec![None; n];
    for &(i, j) in &res.pairs {
        if i < n && j < n {
            partner[i] = Some(j);
            partner[j] = Some(i);
        }
    }

    let glyph_r = (9.0 * scale).clamp(6.0, 14.0);
    let font_px = (12.5 * scale).clamp(9.0, 18.0);
    let fid = egui::FontId::monospace(font_px);

    // 1. Phosphodiester backbone lines (trimmed at glyph radius) + 3' directional arrow
    let bb_col = if dark {
        egui::Color32::from_rgb(148, 163, 184)
    } else {
        egui::Color32::from_rgb(71, 85, 105)
    };
    for i in 0..n.saturating_sub(1) {
        let p1 = screen_pts[i];
        let p2 = screen_pts[i + 1];
        let v = p2 - p1;
        let len = v.length();
        if len > glyph_r * 2.0 {
            let u = v / len;
            let a = p1 + u * glyph_r;
            let b = p2 - u * glyph_r;
            painter.line_segment([a, b], egui::Stroke::new(1.3_f32, bb_col));
            if i + 2 == n {
                // Small arrowhead pointing toward 3' terminal base
                let perp = egui::vec2(-u.y, u.x);
                let tip = b;
                let left = tip - u * 5.0 + perp * 3.0;
                let right = tip - u * 5.0 - perp * 3.0;
                painter.add(egui::Shape::convex_polygon(vec![tip, left, right], bb_col, egui::Stroke::NONE));
            }
        }
    }

    // 2. Hydrogen bonds between paired bases (primerMAN classic style)
    let bytes = res.seq.as_bytes();
    for &(i, j) in &res.pairs {
        let p1 = screen_pts[i];
        let p2 = screen_pts[j];
        let v = p2 - p1;
        let len = v.length();
        if len <= glyph_r * 2.0 {
            continue;
        }
        let u = v / len;
        let perp = egui::vec2(-u.y, u.x);
        let a = p1 + u * (glyph_r + 1.5);
        let b = p2 - u * (glyph_r + 1.5);
        let (bi, bj) = (bytes[i], bytes[j]);
        if (bi == b'G' && bj == b'C') || (bi == b'C' && bj == b'G') {
            let col = if dark {
                egui::Color32::from_rgb(96, 165, 250)
            } else {
                egui::Color32::from_rgb(29, 78, 216)
            };
            let off = (2.1 * scale).clamp(1.4, 3.2);
            painter.line_segment([a + perp * off, b + perp * off], egui::Stroke::new(1.5_f32, col));
            painter.line_segment([a - perp * off, b - perp * off], egui::Stroke::new(1.5_f32, col));
        } else if (bi == b'G' && bj == b'T') || (bi == b'T' && bj == b'G') {
            let col = egui::Color32::from_rgb(217, 119, 6);
            painter.circle_filled(p1 + v * 0.5, (2.6 * scale).clamp(2.0, 4.0), col);
        } else {
            let col = if dark {
                egui::Color32::from_rgb(248, 113, 113)
            } else {
                egui::Color32::from_rgb(220, 38, 38)
            };
            painter.line_segment([a, b], egui::Stroke::new(1.6_f32, col));
        }
    }

    // Determine hovered base for interactive highlight
    let hovered_idx: Option<usize> = resp.hover_pos().and_then(|hp| {
        let mut best: Option<(usize, f32)> = None;
        for (i, &sp) in screen_pts.iter().enumerate() {
            let d = sp.distance(hp);
            if d <= (glyph_r + 6.0) && best.map(|(_, bd)| d < bd).unwrap_or(true) {
                best = Some((i, d));
            }
        }
        best.map(|(i, _)| i)
    });

    // 3. Base glyphs + 5'/3' end markers + index ticks
    for (i, ch) in res.seq.chars().enumerate() {
        let sp = screen_pts[i];
        let is_hovered = hovered_idx == Some(i)
            || hovered_idx.and_then(|h| partner[h]) == Some(i);
        painter.circle_filled(sp, glyph_r, bg);
        if is_hovered {
            let ring_col = egui::Color32::from_rgb(245, 158, 11);
            painter.circle_filled(sp, glyph_r + 2.5, ring_col.gamma_multiply(0.28));
            painter.circle_stroke(sp, glyph_r + 2.5, egui::Stroke::new(1.6_f32, ring_col));
        }
        let col = if app.oligo_tools.fold_color_bases {
            base_color(ch, dark)
        } else {
            fg
        };
        painter.text(sp, egui::Align2::CENTER_CENTER, ch.to_string(), fid.clone(), col);

        // Outward direction vector away from partner/center for clean labels
        let out_dir = if let Some(pj) = partner[i] {
            let v = sp - screen_pts[pj];
            if v.length() > 1e-3 { v / v.length() } else { egui::vec2(0.0, 1.0) }
        } else {
            let v = sp - center_screen;
            if v.length() > 1e-3 { v / v.length() } else { egui::vec2(0.0, 1.0) }
        };

        if i == 0 {
            let lbl_pos = sp + out_dir * (glyph_r + 12.0);
            painter.text(
                lbl_pos,
                egui::Align2::CENTER_CENTER,
                "5'",
                egui::FontId::monospace((11.5 * scale).clamp(10.0, 15.0)),
                fg,
            );
        } else if i + 1 == n {
            let lbl_pos = sp + out_dir * (glyph_r + 12.0);
            painter.text(
                lbl_pos,
                egui::Align2::CENTER_CENTER,
                "3'",
                egui::FontId::monospace((11.5 * scale).clamp(10.0, 15.0)),
                fg,
            );
        } else if app.oligo_tools.fold_show_numbers && (i + 1) % 5 == 0 {
            let tick_a = sp + out_dir * (glyph_r + 1.0);
            let tick_b = sp + out_dir * (glyph_r + 5.0);
            let lbl_pos = sp + out_dir * (glyph_r + 12.0);
            painter.line_segment([tick_a, tick_b], egui::Stroke::new(0.8_f32, egui::Color32::GRAY));
            painter.text(
                lbl_pos,
                egui::Align2::CENTER_CENTER,
                format!("{}", i + 1),
                egui::FontId::monospace((9.5 * scale).clamp(8.0, 12.0)),
                egui::Color32::GRAY,
            );
        }
    }

    // 4. Bottom legend + hover readout
    painter.text(
        egui::pos2(rect.right() - 12.0, rect.bottom() - 12.0),
        egui::Align2::RIGHT_CENTER,
        "═ G-C   ─ A-T   • G-T wobble",
        egui::FontId::monospace(10.5),
        egui::Color32::GRAY,
    );

    if let Some(hi) = hovered_idx {
        let ch = bytes[hi] as char;
        let info = if let Some(pj) = partner[hi] {
            let pch = bytes[pj] as char;
            let ptype = if (ch == 'G' && pch == 'C') || (ch == 'C' && pch == 'G') {
                "G≡C"
            } else if (ch == 'G' && pch == 'T') || (ch == 'T' && pch == 'G') {
                "G·T wobble"
            } else {
                "A=T"
            };
            format!("Base {} ({})  ↔  Base {} ({})  [{}]", hi + 1, ch, pj + 1, pch, ptype)
        } else {
            format!("Base {} ({})  [Unpaired]", hi + 1, ch)
        };
        painter.text(
            egui::pos2(rect.left() + 12.0, rect.bottom() - 12.0),
            egui::Align2::LEFT_CENTER,
            info,
            egui::FontId::monospace(11.5),
            egui::Color32::from_rgb(217, 119, 6),
        );
    }
}

// ---------------------------------------------------------------------------
// 4. Complementarity with DNA & Two-Primer Complementarity
// ---------------------------------------------------------------------------

fn draw_complementarity(app: &mut PrimerManApp, ui: &mut egui::Ui, zh: bool) {
    ui.columns(2, |cols| {
        cols[0].group(|ui| {
            ui.label(egui::RichText::new(tr(zh, "Complementarity with Current DNA (Ch. XIV.4)", "与当前模板 DNA 互补性")).strong());
            ui.horizontal(|ui| {
                ui.label(tr(zh, "Min continuous bp:", "最小连续配对:"));
                ui.add(egui::DragValue::new(&mut app.oligo_tools.dna_comp_min_len).range(4..=40));
                if ui.button(tr(zh, "▶ Scan Template", "▶ 扫描模板")).clicked() {
                    if let Some(doc) = app.active_doc() {
                        if let Some(dna) = doc.active_dna() {
                            app.oligo_tools.dna_comp_hits = complementarity_with_dna(
                                &app.oligo_tools.primer1,
                                &dna,
                                app.oligo_tools.dna_comp_min_len,
                            );
                        }
                    }
                }
            });
            ui.separator();
            if app.oligo_tools.dna_comp_hits.is_empty() {
                ui.label(tr(zh, "No continuous complementarity hits found.", "未检测到符合长度要求的连续互补位点。"));
            } else {
                for (i, h) in app.oligo_tools.dna_comp_hits.iter().enumerate() {
                    ui.label(egui::RichText::new(format!("#{} Continuous match: {} bp (Pos {}, Strand {})", i + 1, h.match_len, h.pos_1based, if h.strand_plus { "+" } else { "-" })).strong());
                    for l in &h.diagram_lines {
                        ui.label(egui::RichText::new(l).monospace().size(12.0));
                    }
                    ui.add_space(6.0);
                }
            }
        });

        cols[1].group(|ui| {
            ui.label(egui::RichText::new(tr(zh, "Two Primer Complementarity (Ch. XIV.5)", "双引物互补性分析")).strong());
            if ui.button(tr(zh, "▶ Analyze Primer 1 vs Primer 2", "▶ 分析引物1与引物2互补")).clicked() {
                app.oligo_tools.two_primer_res = Some(two_primer_complementarity(
                    &app.oligo_tools.primer1,
                    &app.oligo_tools.primer2,
                    app.prefs.free_energy_temp_c,
                ));
            }
            ui.separator();
            if let Some(res) = &app.oligo_tools.two_primer_res {
                ui.label(egui::RichText::new(format!("Max continuous: {} bp, ΔG = {:.2} kcal/mol", res.max_cont_len, res.cont_dg)).strong());
                for l in &res.cont_diagram {
                    ui.label(egui::RichText::new(l).monospace().size(12.0));
                }
                ui.add_space(8.0);
                ui.label(egui::RichText::new(format!("Max discontinuous: {} bp", res.max_discont_len)).strong());
                for l in &res.discont_diagram {
                    ui.label(egui::RichText::new(l).monospace().size(12.0));
                }
            }
        });
    });
}

// ---------------------------------------------------------------------------
// 5. 3-Step PCR Primer Design Wizard
// ---------------------------------------------------------------------------

fn draw_pcr_wizard(app: &mut PrimerManApp, ui: &mut egui::Ui, zh: bool) {
    ui.horizontal(|ui| {
        ui.selectable_value(&mut app.oligo_tools.wizard_step, 1, tr(zh, "Step 1: Filtration", "步骤 1：引物初筛"));
        ui.selectable_value(&mut app.oligo_tools.wizard_step, 2, tr(zh, "Step 2: Refinement", "步骤 2：配对精筛"));
        ui.selectable_value(&mut app.oligo_tools.wizard_step, 3, format!("{} ({})", tr(zh, "Step 3: Results", "步骤 3：最终结果"), app.oligo_tools.step3_pairs.len()));
    });
    ui.separator();

    match app.oligo_tools.wizard_step {
        1 => {
            let p = &mut app.oligo_tools.step1_params;
            egui::Grid::new("dm_pcr_s1_grid").spacing([12.0, 5.0]).show(ui, |ui| {
                ui.label(tr(zh, "Product Size (bp):", "产物长度 (bp):"));
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.product_min).range(30..=50000));
                    ui.label("—");
                    ui.add(egui::DragValue::new(&mut p.product_max).range(30..=50000));
                });
                ui.label(tr(zh, "Primer Length:", "引物长度:"));
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.len_min).range(10..=60));
                    ui.label("—");
                    ui.add(egui::DragValue::new(&mut p.len_max).range(10..=60));
                });
                ui.end_row();

                ui.label(tr(zh, "Sense Region:", "正义链区间:"));
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.sense_from).range(1..=100000));
                    ui.label("—");
                    ui.add(egui::DragValue::new(&mut p.sense_to).range(1..=100000));
                });
                ui.label(tr(zh, "Anti-sense Region:", "反义链区间:"));
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.anti_from).range(1..=100000));
                    ui.label("—");
                    ui.add(egui::DragValue::new(&mut p.anti_to).range(1..=100000));
                });
                ui.end_row();

                ui.label("Primer Tm (°C):");
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.tm_min).speed(0.5));
                    ui.label("—");
                    ui.add(egui::DragValue::new(&mut p.tm_max).speed(0.5));
                });
                ui.label("GC%:");
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.gc_min).speed(0.5));
                    ui.label("—");
                    ui.add(egui::DragValue::new(&mut p.gc_max).speed(0.5));
                });
                ui.end_row();

                ui.label("DNA Conc (nM) / Salt (mM):");
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.dna_conc_nm).speed(5.0));
                    ui.add(egui::DragValue::new(&mut p.salt_mm).speed(5.0));
                });
                ui.checkbox(&mut p.shortest_only, tr(zh, "Shortest primers only", "仅保留最短引物"));
                ui.end_row();

                ui.label("3' Dimer / PolyN / Hairpin / 3' Uniq:");
                ui.horizontal(|ui| {
                    ui.add(egui::DragValue::new(&mut p.max_3p_dimer).prefix("3'd≤"));
                    ui.add(egui::DragValue::new(&mut p.max_polyn).prefix("N≤"));
                    ui.add(egui::DragValue::new(&mut p.max_hairpin_bp).prefix("HP≤"));
                    ui.add(egui::DragValue::new(&mut p.unique_3p_len).prefix("Uniq:"));
                });
                ui.end_row();
            });

            ui.separator();
            ui.checkbox(&mut app.oligo_tools.step1_params.product_for_hybridization, tr(zh, "Product for hybridization (Southern blot probe)", "PCR 产物用作杂交探针 (Southern blot)"));
            if app.oligo_tools.step1_params.product_for_hybridization {
                let p = &mut app.oligo_tools.step1_params;
                ui.horizontal(|ui| {
                    ui.label("Tm:"); ui.add(egui::DragValue::new(&mut p.product_tm_min)); ui.label("-"); ui.add(egui::DragValue::new(&mut p.product_tm_max));
                    ui.label("GC%:"); ui.add(egui::DragValue::new(&mut p.product_gc_min)); ui.label("-"); ui.add(egui::DragValue::new(&mut p.product_gc_max));
                    ui.label("Salt mM:"); ui.add(egui::DragValue::new(&mut p.product_salt_mm));
                    ui.label("PolyN≤:"); ui.add(egui::DragValue::new(&mut p.product_max_polyn));
                });
            }

            if ui.button(egui::RichText::new(tr(zh, "Next (Run Step 1) →", "下一步（执行初筛）→")).strong()).clicked() {
                if let Some(doc) = app.active_doc() {
                    if let Some(dna) = doc.active_dna() {
                        let (s, a) = pcr_step1_filter(&dna, &app.oligo_tools.step1_params);
                        app.set_status(format!("Step 1 found {} sense, {} anti-sense candidates.", s.len(), a.len()), false);
                        app.oligo_tools.step1_sense = s;
                        app.oligo_tools.step1_anti = a;
                        app.oligo_tools.wizard_step = 2;
                    }
                }
            }
        }
        2 => {
            ui.label(format!(
                "Step 1 candidates: {} Sense, {} Anti-sense",
                app.oligo_tools.step1_sense.len(),
                app.oligo_tools.step1_anti.len()
            ));
            let s2 = &mut app.oligo_tools.step2_params;
            egui::Grid::new("dm_pcr_s2_grid").spacing([12.0, 5.0]).show(ui, |ui| {
                ui.label(tr(zh, "Max Primer-Primer Interaction:", "最大引物间连续互补碱基:"));
                ui.add(egui::DragValue::new(&mut s2.max_primer_interaction).range(1..=25));
                ui.end_row();
                ui.label(tr(zh, "Max Primer ΔTm (°C):", "最大 ΔTm (°C):"));
                ui.add(egui::DragValue::new(&mut s2.max_tm_diff).speed(0.2));
                ui.end_row();
                ui.checkbox(&mut s2.check_mispriming, tr(zh, "Mispriming analysis cutoff:", "错配引发分析阈值:"));
                ui.add(egui::DragValue::new(&mut s2.mispriming_cutoff).speed(2.0));
                ui.end_row();
                ui.label(tr(zh, "Restriction filter:", "酶切位点筛选:"));
                ui.horizontal(|ui| {
                    ui.radio_value(&mut s2.restriction_filter, RestrictionSiteFilter::Ignore, "Ignore");
                    ui.radio_value(&mut s2.restriction_filter, RestrictionSiteFilter::KeepWithSites, "With sites");
                    ui.radio_value(&mut s2.restriction_filter, RestrictionSiteFilter::KeepWithoutSites, "Without sites");
                });
                ui.end_row();
            });
            ui.horizontal(|ui| {
                if ui.button("← Back").clicked() {
                    app.oligo_tools.wizard_step = 1;
                }
                if ui.button(egui::RichText::new(tr(zh, "Next (Refine Pairs) →", "下一步（精筛配对）→")).strong()).clicked() {
                    if let Some(doc) = app.active_doc() {
                        if let Some(dna) = doc.active_dna() {
                            let pairs = pcr_step2_refine(
                                &dna,
                                &app.oligo_tools.step1_sense,
                                &app.oligo_tools.step1_anti,
                                &app.oligo_tools.step1_params,
                                &app.oligo_tools.step2_params,
                                &app.enzymes,
                                app.oligo_tools.sort_by,
                            );
                            app.set_status(format!("Step 2 produced {} primer pairs.", pairs.len()), false);
                            app.oligo_tools.step3_pairs = pairs;
                            app.oligo_tools.selected_pair_idx = if app.oligo_tools.step3_pairs.is_empty() { None } else { Some(0) };
                            app.oligo_tools.wizard_step = 3;
                        }
                    }
                }
            });
        }
        _ => {
            ui.horizontal(|ui| {
                ui.label(tr(zh, "Sort by:", "排序:"));
                let prev = app.oligo_tools.sort_by;
                ui.selectable_value(&mut app.oligo_tools.sort_by, PcrSortBy::Position, "Position");
                ui.selectable_value(&mut app.oligo_tools.sort_by, PcrSortBy::ProductSize, "Product Size");
                ui.selectable_value(&mut app.oligo_tools.sort_by, PcrSortBy::TmSum, "Tm Sum");
                ui.selectable_value(&mut app.oligo_tools.sort_by, PcrSortBy::TmDiff, "Tm Diff");
                ui.selectable_value(&mut app.oligo_tools.sort_by, PcrSortBy::MisprimingScore, "Mispriming");
                if prev != app.oligo_tools.sort_by {
                    sort_pcr_pairs(&mut app.oligo_tools.step3_pairs, app.oligo_tools.sort_by);
                }
                ui.separator();
                if ui.button(tr(zh, "Send Pair → Primer Design", "发送到引物设计")).clicked() {
                    if let Some(idx) = app.oligo_tools.selected_pair_idx {
                        if let (Some(pair), Some(doc)) = (app.oligo_tools.step3_pairs.get(idx).cloned(), app.active_doc()) {
                            if let Some(dna) = doc.active_dna() {
                                let extras = app.extra_false_priming_templates();
                                let sa = analyze_primer(&pair.sense.seq, PrimerStrand::Sense, pair.sense.pos_1based - 1, &dna, doc.start_5p, &extras, &app.prefs);
                                let aa = analyze_primer(&pair.antisense.seq, PrimerStrand::AntiSense, pair.antisense.pos_1based - 1, &dna, doc.start_5p, &extras, &app.prefs);
                                app.current_pair = Some(analyze_primer_pair(sa, aa, &dna, &app.prefs));
                                app.active_tab = crate::ui::app::WorkspaceTab::Primer;
                            }
                        }
                    }
                }
                if ui.button(tr(zh, "Save Pair → Oligo DB", "存入 Oligo 数据库")).clicked() {
                    if let Some(idx) = app.oligo_tools.selected_pair_idx {
                        if let Some(pair) = app.oligo_tools.step3_pairs.get(idx).cloned() {
                            app.oligo_tools.oligo_db.records.push(OligoRecord::new(
                                format!("S_{}", pair.sense.pos_1based),
                                "PCR Primer".to_string(),
                                format!("Size {}bp Tm {:.1}C", pair.product_size, pair.sense.tm),
                                pair.sense.seq,
                            ));
                            app.oligo_tools.oligo_db.records.push(OligoRecord::new(
                                format!("AS_{}", pair.antisense.pos_1based),
                                "PCR Primer".to_string(),
                                format!("Size {}bp Tm {:.1}C", pair.product_size, pair.antisense.tm),
                                pair.antisense.seq,
                            ));
                            app.set_status("Saved pair to Oligo DB.", false);
                        }
                    }
                }
            });

            egui::ScrollArea::both().auto_shrink([false, false]).show(ui, |ui| {
                egui::Grid::new("dm_pcr_s3_grid").striped(true).spacing([10.0, 4.0]).show(ui, |ui| {
                    for h in ["#", "Size", "Prod Tm", "ΔTm", "Inter.", "S Pos", "S Tm", "AS Pos", "AS Tm", "Sense (5'→3')", "Anti-sense (5'→3')"] {
                        ui.label(egui::RichText::new(h).strong());
                    }
                    ui.end_row();
                    for (i, pair) in app.oligo_tools.step3_pairs.iter().enumerate() {
                        let sel = app.oligo_tools.selected_pair_idx == Some(i);
                        if ui.selectable_label(sel, format!("{}", i + 1)).clicked() {
                            app.oligo_tools.selected_pair_idx = Some(i);
                        }
                        ui.label(format!("{} bp", pair.product_size));
                        ui.label(format!("{:.1}", pair.product_tm));
                        ui.label(format!("{:.1}", pair.tm_diff));
                        ui.label(format!("{}", pair.max_interaction));
                        ui.label(format!("{}", pair.sense.pos_1based));
                        ui.label(format!("{:.1}", pair.sense.tm));
                        ui.label(format!("{}", pair.antisense.pos_1based));
                        ui.label(format!("{:.1}", pair.antisense.tm));
                        ui.label(egui::RichText::new(&pair.sense.seq).monospace().size(11.0));
                        ui.label(egui::RichText::new(&pair.antisense.seq).monospace().size(11.0));
                        ui.end_row();
                    }
                });
            });
        }
    }
}

// ---------------------------------------------------------------------------
// 6. Weighted Mispriming Analysis (Ch. XIV.7)
// ---------------------------------------------------------------------------

fn draw_mispriming(app: &mut PrimerManApp, ui: &mut egui::Ui, zh: bool) {
    let mp = &mut app.oligo_tools.mispriming_params;
    egui::Grid::new("dm_mp_grid").spacing([12.0, 5.0]).show(ui, |ui| {
        ui.label("Score Match / Mismatch / G-T:");
        ui.horizontal(|ui| {
            ui.add(egui::DragValue::new(&mut mp.score_match).speed(0.5));
            ui.add(egui::DragValue::new(&mut mp.score_mismatch).speed(0.5));
            ui.add(egui::DragValue::new(&mut mp.score_gt).speed(0.5));
        });
        ui.label("3' Weight Len / Max Weight:");
        ui.horizontal(|ui| {
            ui.add(egui::DragValue::new(&mut mp.weight_3p_len).range(1..=30));
            ui.add(egui::DragValue::new(&mut mp.max_3p_weight).range(1.0..=50.0).speed(1.0));
        });
        ui.end_row();

        ui.label("Gap Open / Extend:");
        ui.horizontal(|ui| {
            ui.add(egui::DragValue::new(&mut mp.gap_open).speed(0.5));
            ui.add(egui::DragValue::new(&mut mp.gap_extend).speed(0.5));
        });
        ui.horizontal(|ui| {
            ui.checkbox(&mut mp.scan_both_strands, "Both strands");
            ui.checkbox(&mut mp.auto_cutoff, "Auto cutoff");
            if !mp.auto_cutoff {
                ui.add(egui::DragValue::new(&mut mp.cutoff_score).speed(2.0));
            }
        });
        ui.end_row();
    });

    ui.horizontal(|ui| {
        if ui.button(egui::RichText::new(tr(zh, "▶ Run Mispriming Analysis (Primer 1)", "▶ 运行错配引发分析（引物1）")).strong()).clicked() {
            if let Some(doc) = app.active_doc() {
                if let Some(dna) = doc.active_dna() {
                    app.oligo_tools.mispriming_hits = run_mispriming_analysis(&app.oligo_tools.primer1, &dna, &app.oligo_tools.mispriming_params);
                    app.set_status(format!("Mispriming analysis found {} sites.", app.oligo_tools.mispriming_hits.len()), false);
                }
            }
        }
    });
    ui.separator();

    egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
        if app.oligo_tools.mispriming_hits.is_empty() {
            ui.label(tr(zh, "No binding sites above cutoff.", "未发现高于阈值的结合位点。"));
        } else {
            for (i, h) in app.oligo_tools.mispriming_hits.iter().enumerate() {
                ui.group(|ui| {
                    ui.label(egui::RichText::new(format!(
                        "#{}  Score: {:.1} / {:.1} ({:.1}%)  |  Pos: {} ({})",
                        i + 1, h.score, h.max_possible_score, h.pct_max, h.pos_1based, if h.strand_plus { "+" } else { "-" }
                    )).strong());
                    for l in &h.diagram_lines {
                        ui.label(egui::RichText::new(l).monospace().size(12.0));
                    }
                });
            }
        }
    });
}
