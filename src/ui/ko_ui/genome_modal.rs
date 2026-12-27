use crate::ko::registry::GenomeProfile;
use crate::ui::ko_ui::theme::{self, DANGER_FG, IGN_BG, IGN_FG, NAVY, OK_BG, OK_FG};
use egui::{Color32, RichText};

pub enum GenomeAction {
    Select(String),
    Delete(String, String),
    AddLocal {
        name: String,
        description: String,
        genome_path: String,
        annotation_path: String,
        copy_to_data: bool,
        activate: bool,
    },
}

pub struct GenomeModalState {
    pub open: bool,
    pub name: String,
    pub description: String,
    pub genome_path: String,
    pub annotation_path: String,
    pub copy_to_data: bool,
    pub activate: bool,
    pub msg: String,
    pub msg_is_err: bool,
    pub busy: bool,
    pub pending_delete: Option<(String, String)>,
}

impl Default for GenomeModalState {
    fn default() -> Self {
        Self {
            open: false,
            name: String::new(),
            description: String::new(),
            genome_path: String::new(),
            annotation_path: String::new(),
            copy_to_data: false,
            activate: true,
            msg: String::new(),
            msg_is_err: false,
            busy: false,
            pending_delete: None,
        }
    }
}

pub fn fmt_profile_stat(p: &GenomeProfile) -> String {
    let Some(s) = p.stats.as_ref() else {
        return "切换后自动加载与校验".to_string();
    };
    let mb = s.total_bp as f64 / 1e6;
    format!(
        "{} 条染色体 · {:.1} Mb · {} 个基因 · {}",
        s.chrom_count, mb, s.gene_count, s.format
    )
}

impl GenomeModalState {
    pub fn set_msg(&mut self, msg: impl Into<String>, is_err: bool) {
        self.msg = msg.into();
        self.msg_is_err = is_err;
    }

    pub fn clear_form(&mut self) {
        self.name.clear();
        self.description.clear();
        self.genome_path.clear();
        self.annotation_path.clear();
    }

    pub fn render(
        &mut self,
        ctx: &egui::Context,
        active_id: &str,
        profiles: &[GenomeProfile],
        dark: bool,
    ) -> Vec<GenomeAction> {
        let mut actions = Vec::new();
        if !self.open {
            return actions;
        }

        let muted = theme::muted_color(dark);
        let mut open = self.open;
        let mut close_clicked = false;

        egui::Window::new("管理自定义基因组与注释文件")
            .open(&mut open)
            .collapsible(false)
            .resizable(true)
            .default_width(700.0)
            .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
            .show(ctx, |ui| {
                ui.label(
                    RichText::new(
                        "支持任意物种的 FASTA（.fa / .fasta / .fna / .gz）与注释文件（GFF3 / GTF / .gz）。添加后将自动校验染色体名称并建立区间索引。",
                    )
                    .size(12.2)
                    .color(muted),
                );
                ui.add_space(8.0);

                ui.label(RichText::new("已注册基因组").size(13.0).strong());
                egui::ScrollArea::vertical()
                    .id_salt("genome_list_scroll")
                    .max_height(210.0)
                    .show(ui, |ui| {
                        for p in profiles {
                            let is_active = p.id == active_id;
                            theme::code_frame(dark, false).show(ui, |ui| {
                                ui.horizontal(|ui| {
                                    ui.vertical(|ui| {
                                        ui.horizontal_wrapped(|ui| {
                                            ui.label(
                                                RichText::new(&p.name)
                                                    .size(13.2)
                                                    .strong()
                                                    .color(if dark {
                                                        Color32::WHITE
                                                    } else {
                                                        NAVY
                                                    }),
                                            );
                                            if is_active {
                                                theme::chip(ui, "当前", OK_BG, OK_FG);
                                            }
                                            if p.is_builtin {
                                                theme::chip(ui, "内置", IGN_BG, IGN_FG);
                                            }
                                        });
                                        let desc = if p.description.is_empty() {
                                            fmt_profile_stat(p)
                                        } else {
                                            format!("{} · {}", fmt_profile_stat(p), p.description)
                                        };
                                        ui.label(RichText::new(desc).size(11.6).color(muted));
                                        ui.label(
                                            RichText::new(format!(
                                                "FASTA: {}  |  注释: {}",
                                                p.genome_path, p.annotation_path
                                            ))
                                            .size(11.0)
                                            .color(muted),
                                        );
                                        if p.is_builtin {
                                            ui.horizontal(|ui| {
                                                ui.label(
                                                    RichText::new("基因组来源：")
                                                        .size(11.4)
                                                        .color(muted),
                                                );
                                                ui.hyperlink_to(
                                                    RichText::new("NWAFU FgBase YL 1.0 (fgbase.wheatscab.com)")
                                                        .size(11.4),
                                                    "http://fgbase.wheatscab.com/",
                                                );
                                            });
                                        }
                                    });

                                    ui.with_layout(
                                        egui::Layout::right_to_left(egui::Align::Center),
                                        |ui| {
                                            if !p.is_builtin {
                                                if ui
                                                    .add_enabled(
                                                        !self.busy,
                                                        egui::Button::new(
                                                            RichText::new("删除")
                                                                .size(12.0)
                                                                .strong()
                                                                .color(DANGER_FG),
                                                        )
                                                        .min_size(egui::vec2(52.0, 26.0)),
                                                    )
                                                    .clicked()
                                                {
                                                    self.pending_delete =
                                                        Some((p.id.clone(), p.name.clone()));
                                                }
                                            }
                                            if !is_active {
                                                if ui
                                                    .add_enabled(
                                                        !self.busy,
                                                        egui::Button::new(
                                                            RichText::new("切换")
                                                                .size(12.0)
                                                                .strong(),
                                                        )
                                                        .min_size(egui::vec2(52.0, 26.0)),
                                                    )
                                                    .clicked()
                                                {
                                                    actions.push(GenomeAction::Select(p.id.clone()));
                                                }
                                            }
                                        },
                                    );
                                });
                            });
                            ui.add_space(5.0);
                        }
                    });

                // Inline delete confirmation
                if let Some((del_id, del_name)) = self.pending_delete.clone() {
                    ui.add_space(4.0);
                    theme::code_frame(dark, true).show(ui, |ui| {
                        ui.horizontal_wrapped(|ui| {
                            ui.label(
                                RichText::new(format!(
                                    "确定删除自定义基因组「{}」？（若为复制的文件，其副本将被一并清理）",
                                    del_name
                                ))
                                .size(12.3),
                            );
                            if theme::danger_btn(ui, "确认删除", dark).clicked() {
                                self.pending_delete = None;
                                actions.push(GenomeAction::Delete(del_id, del_name));
                            }
                            if theme::ghost_btn(ui, "取消", true, dark).clicked() {
                                self.pending_delete = None;
                            }
                        });
                    });
                }

                ui.add_space(8.0);
                ui.separator();
                ui.add_space(4.0);
                ui.label(RichText::new("添加新基因组（本地路径 / 原生文件选择）").size(13.0).strong());
                ui.add_space(4.0);

                egui::Grid::new("genome_add_grid")
                    .num_columns(2)
                    .spacing([10.0, 7.0])
                    .show(ui, |ui| {
                        ui.label(RichText::new("基因组名称").size(12.5));
                        ui.add(
                            egui::TextEdit::singleline(&mut self.name)
                                .hint_text("例如：Fusarium oxysporum Fol4287")
                                .desired_width(480.0),
                        );
                        ui.end_row();

                        ui.label(RichText::new("备注说明（可选）").size(12.5));
                        ui.add(
                            egui::TextEdit::singleline(&mut self.description)
                                .hint_text("例如：本地参考基因组 / EnsemblFungi v59")
                                .desired_width(480.0),
                        );
                        ui.end_row();

                        ui.label(RichText::new("FASTA 文件").size(12.5));
                        ui.horizontal(|ui| {
                            ui.add(
                                egui::TextEdit::singleline(&mut self.genome_path)
                                    .hint_text(r"例如：D:\genomes\species.fa.gz")
                                    .desired_width(400.0),
                            );
                            if theme::mini_btn(ui, "浏览…", dark).clicked() {
                                if let Some(path) = rfd::FileDialog::new()
                                    .set_title("选择基因组 FASTA 文件")
                                    .add_filter("FASTA 序列", &["fa", "fasta", "fna", "fas", "gz"])
                                    .pick_file()
                                {
                                    self.genome_path = path.to_string_lossy().into_owned();
                                }
                            }
                        });
                        ui.end_row();

                        ui.label(RichText::new("注释文件 (GFF3/GTF)").size(12.5));
                        ui.horizontal(|ui| {
                            ui.add(
                                egui::TextEdit::singleline(&mut self.annotation_path)
                                    .hint_text(r"例如：D:\genomes\species.gff3.gz")
                                    .desired_width(400.0),
                            );
                            if theme::mini_btn(ui, "浏览…", dark).clicked() {
                                if let Some(path) = rfd::FileDialog::new()
                                    .set_title("选择注释文件（GFF3 / GTF）")
                                    .add_filter("注释文件", &["gff", "gff3", "gtf", "gz"])
                                    .pick_file()
                                {
                                    self.annotation_path = path.to_string_lossy().into_owned();
                                }
                            }
                        });
                        ui.end_row();
                    });

                ui.add_space(4.0);
                ui.checkbox(&mut self.copy_to_data, "复制到工具目录（data/custom/）");
                ui.checkbox(&mut self.activate, "添加后立即切换为当前基因组");

                ui.add_space(6.0);
                ui.horizontal(|ui| {
                    if theme::primary_btn(ui, "校验并添加", !self.busy).clicked() {
                        actions.push(GenomeAction::AddLocal {
                            name: self.name.trim().to_string(),
                            description: self.description.trim().to_string(),
                            genome_path: self.genome_path.trim().trim_matches('"').to_string(),
                            annotation_path: self
                                .annotation_path
                                .trim()
                                .trim_matches('"')
                                .to_string(),
                            copy_to_data: self.copy_to_data,
                            activate: self.activate,
                        });
                    }
                    if self.busy {
                        ui.add(egui::Spinner::new().size(15.0));
                    }
                    if !self.msg.is_empty() {
                        ui.label(RichText::new(&self.msg).size(12.3).color(if self.msg_is_err {
                            DANGER_FG
                        } else {
                            muted
                        }));
                    }
                });

                ui.add_space(6.0);
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if theme::ghost_btn(ui, "关闭", true, dark).clicked() {
                        close_clicked = true;
                    }
                });
            });

        if !open || close_clicked {
            self.open = false;
            self.pending_delete = None;
        }

        actions
    }
}
