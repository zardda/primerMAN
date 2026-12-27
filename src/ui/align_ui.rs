use crate::bio::align::{run_multiple_alignment, AlignSpeed};
use crate::model::sequence::SeqType;
use crate::ui::app::PrimerManApp;
use crate::ui::tr;
use eframe::egui;

pub fn draw(app: &mut PrimerManApp, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    let running = app.align_running.load(std::sync::atomic::Ordering::Relaxed);

    ui.heading(tr(zh, "Cross-Species Multiple Sequence Alignment", "跨物种多序列比对"));
    ui.label(tr(
        zh,
        "Select 2 or more open sequences (or load FASTA/SEQ files) to compute a multiple alignment and consensus sequence.",
        "选择 2 条或更多已打开序列进行渐进式多序列比对（纯 Rust 实现，可选调用原生 ClustalW）。",
    ));
    ui.separator();

    ui.columns(2, |cols| {
        cols[0].horizontal(|ui| {
            ui.label(egui::RichText::new(tr(zh, "Open Sequences:", "可选序列:")).strong());
            if ui.button(tr(zh, "Open File...", "导入文件...")).clicked() {
                app.open_file_dialog(SeqType::Dna);
            }
        });
        for doc in &app.docs {
            let mut checked = app.align_selected_doc_ids.contains(&doc.id);
            let lbl = format!("{} ({} bp/aa)", doc.name, doc.active_seq().len());
            if cols[0].checkbox(&mut checked, lbl).changed() {
                if checked {
                    app.align_selected_doc_ids.push(doc.id);
                } else {
                    app.align_selected_doc_ids.retain(|&x| x != doc.id);
                }
            }
        }
        if app.docs.iter().any(|d| d.is_alignment()) {
            cols[0].separator();
            cols[0].label(tr(
                zh,
                "Tip: You can also align directly from entries inside the active alignment:",
                "提示：也可直接对当前比对文档内已包含的物种序列重新比对：",
            ));
            if cols[0].button(tr(zh, "Re-align Active Alignment Entries", "重新比对当前比对文档中的序列")).clicked() {
                if let Some(doc) = app.active_doc() {
                    if let Some(aln) = &doc.alignment {
                        let seqs: Vec<(String, String)> = aln
                            .entries
                            .iter()
                            .map(|e| (e.name.clone(), e.seq.replace('-', "")))
                            .collect();
                        spawn_align(app, seqs, doc.seq_type);
                    }
                }
            }
        }

        // Alignment parameters
        cols[1].label(egui::RichText::new(tr(zh, "Alignment Parameters (ClustalW)", "比对参数 (ClustalW)")).strong());
        egui::Grid::new("align_params_grid").spacing([10.0, 5.0]).show(&mut cols[1], |ui| {
            ui.label(tr(zh, "Speed Mode:", "速度模式:"));
            ui.horizontal(|ui| {
                ui.radio_value(&mut app.align_params.speed, AlignSpeed::SlowAccurate, "Slow / Accurate");
                ui.radio_value(&mut app.align_params.speed, AlignSpeed::FastApproximate, "Fast / Approx.");
            });
            ui.end_row();
            ui.label("Pairwise Gap Open/Ext:");
            ui.horizontal(|ui| {
                ui.add(egui::DragValue::new(&mut app.align_params.pairwise_gap_open).speed(0.5));
                ui.add(egui::DragValue::new(&mut app.align_params.pairwise_gap_extend).speed(0.05));
            });
            ui.end_row();
            ui.label("Multiple Gap Open/Ext:");
            ui.horizontal(|ui| {
                ui.add(egui::DragValue::new(&mut app.align_params.multi_gap_open).speed(0.5));
                ui.add(egui::DragValue::new(&mut app.align_params.multi_gap_extend).speed(0.05));
            });
            ui.end_row();
            ui.label("K-tuple / Top Diags / Win:");
            ui.horizontal(|ui| {
                ui.add(egui::DragValue::new(&mut app.align_params.k_tuple).range(1..=4));
                ui.add(egui::DragValue::new(&mut app.align_params.top_diagonals).range(1..=20));
                ui.add(egui::DragValue::new(&mut app.align_params.window_size).range(1..=20));
            });
            ui.end_row();
            ui.label("Transition Weight (0-1):");
            ui.add(egui::Slider::new(&mut app.align_params.transition_weight, 0.0..=1.0));
            ui.end_row();
            ui.label("Delay Divergent (%):");
            ui.add(egui::Slider::new(&mut app.align_params.delay_divergent_pct, 0.0..=100.0));
            ui.end_row();
            ui.label("Engine:");
            ui.checkbox(&mut app.align_params.prefer_external_clustalw, "Prefer external Clustalw.exe");
            ui.end_row();
        });

        cols[1].add_space(10.0);
        if running {
            cols[1].horizontal(|ui| {
                ui.spinner();
                ui.label(tr(zh, "Alignment in progress...", "正在执行多序列比对..."));
            });
        } else if cols[1]
            .add_enabled(
                app.align_selected_doc_ids.len() >= 2,
                egui::Button::new(egui::RichText::new(tr(zh, "▶ Run Multiple Alignment", "▶ 运行多序列比对")).strong()),
            )
            .clicked()
        {
            let selected: Vec<(String, String)> = app
                .docs
                .iter()
                .filter(|d| app.align_selected_doc_ids.contains(&d.id))
                .map(|d| (d.name.clone(), d.active_seq().replace('-', "")))
                .collect();
            let st = app
                .docs
                .iter()
                .find(|d| app.align_selected_doc_ids.contains(&d.id))
                .map(|d| d.active_seq_type())
                .unwrap_or(SeqType::Dna);
            spawn_align(app, selected, st);
        }
        if let Some(sc) = app.align_last_score {
            cols[1].label(format!("Last alignment score: {:.1}", sc));
        }
    });
}

fn spawn_align(app: &mut PrimerManApp, seqs: Vec<(String, String)>, seq_type: SeqType) {
    let params = app.align_params.clone();
    let data_dir = app.prefs.data_dir.clone();
    let running = app.align_running.clone();
    let slot = app.align_pending.clone();
    running.store(true, std::sync::atomic::Ordering::SeqCst);
    std::thread::spawn(move || {
        let res = run_multiple_alignment(&seqs, seq_type, &params, &data_dir)
            .map(|(aln, score)| (aln, score, seq_type));
        if let Ok(mut s) = slot.lock() {
            *s = Some(res);
        }
    });
}
