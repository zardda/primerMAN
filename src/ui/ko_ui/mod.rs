pub mod genome_modal;
pub mod ko_tab;
pub mod mut_tab;
pub mod theme;

use crate::ko::config::{Config, MarkerInfo, WHEATSCAB_URL};
use crate::ko::discover_app_dir;
use crate::ko::engine::{design_many, meta, split_gids, DesignOutcome, MetaInfo};
use crate::ko::export::{export_ko_csv, export_ko_xlsx, export_mut_csv, export_mut_xlsx};
use crate::ko::genome::LncInfo;
use crate::ko::mut_primer::{design_mutations, list_cds_transcripts, MutResult, TxSummary};
use crate::ko::registry::{GenomeProfile, GenomeRegistry};
use crate::ko::svg_render;
use crate::ko::thermo::{ThermoBackend, ThermoCalc};
use crate::model::database::DatabasePrimer;
use crate::model::preferences::Preferences;
use crate::model::primer::PrimerStrand;
use crate::model::sequence::SequenceDocument;
use crate::ui::app::PrimerManApp;
use crate::ui::tr;
use eframe::egui;
use genome_modal::{fmt_profile_stat, GenomeAction, GenomeModalState};
use ko_tab::{KoAction, KoCardState, KoTabState};
use mut_tab::{MutAction, MutCardState, MutTabState};
use std::path::PathBuf;
use std::sync::{mpsc, Arc, RwLock};
use std::time::{Duration, Instant};

const SVG_PREVIEW_SCALE: f32 = 2.0;
const SVG_EXPORT_PNG_SCALE: f32 = 3.0;

enum BgEvent {
    KoNeedLnc {
        hits: Vec<LncInfo>,
        url: String,
        gids: String,
        ignore_tx: String,
    },
    KoDone {
        cards: Vec<KoCardState>,
        outcomes: Vec<DesignOutcome>,
        meta: MetaInfo,
        elapsed_s: f64,
    },
    KoErr(String),

    MutTxLoaded {
        gene: String,
        tx_list: Vec<TxSummary>,
    },
    MutDone {
        result: MutResult,
        svg_rgba: Option<(u32, u32, Vec<u8>)>,
        meta: MetaInfo,
        elapsed_s: f64,
    },
    MutErr(String),

    GenomeSwitched {
        profile: GenomeProfile,
        active_id: String,
        profiles: Vec<GenomeProfile>,
        meta: MetaInfo,
    },
    GenomeAdded {
        profile: GenomeProfile,
        active_id: String,
        profiles: Vec<GenomeProfile>,
        meta: MetaInfo,
        activated: bool,
    },
    GenomeDeleted {
        name: String,
        active_id: String,
        profiles: Vec<GenomeProfile>,
        meta: MetaInfo,
    },
    GenomeErr(String),

    Toast {
        msg: String,
        is_err: bool,
    },
}

struct ToastState {
    msg: String,
    is_err: bool,
    until: Instant,
}

struct ZoomModalState {
    title: String,
    texture: egui::TextureHandle,
}

pub struct KoModuleState {
    cfg: Arc<Config>,
    pub backend: ThermoBackend,
    thermo: Arc<ThermoCalc>,
    registry: Arc<RwLock<GenomeRegistry>>,
    markers: Vec<MarkerInfo>,
    active_id: String,
    profiles: Vec<GenomeProfile>,
    meta: MetaInfo,

    last_ko: Option<Vec<DesignOutcome>>,
    last_mut: Option<MutResult>,

    ko_tab: KoTabState,
    mut_tab: MutTabState,
    genome_modal: GenomeModalState,

    zoom_modal: Option<ZoomModalState>,
    toast: Option<ToastState>,

    tx: mpsc::Sender<BgEvent>,
    rx: mpsc::Receiver<BgEvent>,
}

impl Default for KoModuleState {
    fn default() -> Self {
        Self::new(&Preferences::default())
    }
}

impl KoModuleState {
    pub fn new(prefs: &Preferences) -> Self {
        let app_dir = discover_app_dir();
        let cfg = Arc::new(Config::load_from_dir(&app_dir).unwrap_or_default());
        let backend = ThermoBackend::PrimerMan;
        let thermo = Arc::new(ThermoCalc::new_with_prefs(backend, prefs.clone()));
        let reg = GenomeRegistry::open(&app_dir)
            .or_else(|_| GenomeRegistry::open(&Preferences::app_data_dir()))
            .expect("failed to initialize genome registry");

        let (active_id, profiles) = reg.list_profiles();
        let active_prof = profiles.iter().find(|p| p.id == active_id).cloned();
        let meta_info = meta(&cfg, &thermo, active_prof.as_ref());
        let markers = cfg.marker_list_json();
        let (tx, rx) = mpsc::channel();

        Self {
            cfg,
            backend,
            thermo,
            registry: Arc::new(RwLock::new(reg)),
            markers,
            active_id,
            profiles,
            meta: meta_info,
            last_ko: None,
            last_mut: None,
            ko_tab: KoTabState::default(),
            mut_tab: MutTabState::default(),
            genome_modal: GenomeModalState::default(),
            zoom_modal: None,
            toast: None,
            tx,
            rx,
        }
    }

    pub fn show_toast(&mut self, msg: impl Into<String>, is_err: bool) {
        self.toast = Some(ToastState {
            msg: msg.into(),
            is_err,
            until: Instant::now() + Duration::from_millis(2800),
        });
    }

    pub fn prefill_gene_for_knockout(&mut self, gene_id: &str) {
        self.ko_tab.gids_input = gene_id.to_string();
        self.ko_tab.status = format!("已从基因组浏览填入目标基因：{}（点击「生成敲除引物」开始设计）", gene_id);
    }

    pub fn extract_region(
        &self,
        chrom: &str,
        start: i64,
        end: i64,
        strand: &str,
    ) -> Result<String, String> {
        let ds = {
            let mut guard = self.registry.write().unwrap();
            guard
                .active_dataset()
                .map_err(|e| format!("Failed to load active genome dataset: {}", e))?
                .1
        };
        ds.extract_oriented_region(chrom, start, end, strand)
    }

    pub fn extract_cds(
        &self,
        chrom: &str,
        segs: &[[i64; 2]],
        strand: &str,
    ) -> Result<String, String> {
        let ds = {
            let mut guard = self.registry.write().unwrap();
            guard
                .active_dataset()
                .map_err(|e| format!("Failed to load active genome dataset: {}", e))?
                .1
        };
        ds.extract_spliced_cds(chrom, segs, strand)
    }

    fn active_profile(&self) -> Option<&GenomeProfile> {
        self.profiles.iter().find(|p| p.id == self.active_id)
    }

    fn sample_genes(&self) -> Vec<String> {
        self.active_profile()
            .and_then(|p| p.stats.as_ref())
            .map(|s| s.sample_genes.clone())
            .unwrap_or_default()
    }

    fn clear_for_genome_switch(&mut self) {
        self.last_ko = None;
        self.last_mut = None;
        self.ko_tab.clear_results();
        self.mut_tab.clear_results();
    }

    pub fn process_events(&mut self) {
        while let Ok(ev) = self.rx.try_recv() {
            match ev {
                BgEvent::KoNeedLnc {
                    hits,
                    url,
                    gids,
                    ignore_tx,
                } => {
                    self.ko_tab.busy = false;
                    self.ko_tab.status = "检测到 lncRNA 标记转录本/异构体，请在弹窗中确认。".to_string();
                    self.ko_tab.lnc_modal.show_hits(hits, url, gids, &ignore_tx);
                }
                BgEvent::KoDone {
                    cards,
                    outcomes,
                    meta,
                    elapsed_s,
                } => {
                    self.ko_tab.busy = false;
                    let total = cards.len();
                    let ok_n = cards.iter().filter(|c| !c.failed && !c.miss).count();
                    self.ko_tab.cards = cards;
                    self.meta = meta;
                    self.last_ko = if ok_n > 0 { Some(outcomes) } else { None };
                    if total == 0 {
                        self.ko_tab.status = "没有可显示的基因".to_string();
                    } else {
                        self.ko_tab.status = format!(
                            "完成：{} 个基因，成功 {} 个，用时 {:.1} 秒",
                            total, ok_n, elapsed_s
                        );
                    }
                }
                BgEvent::KoErr(msg) => {
                    self.ko_tab.busy = false;
                    self.ko_tab.status = format!("出错了：{}", msg);
                    self.show_toast(msg, true);
                }
                BgEvent::MutTxLoaded { gene, tx_list } => {
                    self.mut_tab.last_loaded_gene = gene;
                    self.mut_tab.set_tx_list(tx_list, "");
                }
                BgEvent::MutDone {
                    result,
                    svg_rgba,
                    meta,
                    elapsed_s,
                } => {
                    self.mut_tab.busy = false;
                    self.mut_tab.set_tx_list(result.tx_list.clone(), &result.tx);
                    self.mut_tab.last_loaded_gene = result.gene.clone();
                    self.mut_tab.status = format!(
                        "完成：{}（{}），生成 {} 对点突变引物，用时 {:.1} 秒",
                        result.gene,
                        result.tx,
                        result.items.len(),
                        elapsed_s
                    );
                    self.last_mut = Some(result.clone());
                    self.mut_tab.card = Some(MutCardState {
                        result,
                        svg_rgba,
                        texture: None,
                    });
                    self.meta = meta;
                }
                BgEvent::MutErr(msg) => {
                    self.mut_tab.busy = false;
                    self.mut_tab.status = format!("出错了：{}", msg);
                    self.show_toast(msg, true);
                }
                BgEvent::GenomeSwitched {
                    profile,
                    active_id,
                    profiles,
                    meta,
                } => {
                    self.genome_modal.busy = false;
                    self.clear_for_genome_switch();
                    self.active_id = active_id;
                    self.profiles = profiles;
                    self.meta = meta;
                    let msg = format!("已切换到基因组：{}", profile.name);
                    self.ko_tab.status = msg.clone();
                    self.genome_modal.set_msg(msg, false);
                    self.show_toast("已切换基因组", false);
                }
                BgEvent::GenomeAdded {
                    profile,
                    active_id,
                    profiles,
                    meta,
                    activated,
                } => {
                    self.genome_modal.busy = false;
                    if activated {
                        self.clear_for_genome_switch();
                    }
                    self.active_id = active_id;
                    self.profiles = profiles;
                    self.meta = meta;
                    self.genome_modal.clear_form();
                    self.genome_modal.set_msg(
                        format!("添加成功：{}（{}）", profile.name, fmt_profile_stat(&profile)),
                        false,
                    );
                    self.show_toast("自定义基因组已添加", false);
                }
                BgEvent::GenomeDeleted {
                    name,
                    active_id,
                    profiles,
                    meta,
                } => {
                    self.genome_modal.busy = false;
                    self.clear_for_genome_switch();
                    self.active_id = active_id;
                    self.profiles = profiles;
                    self.meta = meta;
                    self.genome_modal
                        .set_msg(format!("已删除基因组：{}", name), false);
                    self.show_toast("已删除基因组", false);
                }
                BgEvent::GenomeErr(msg) => {
                    self.genome_modal.busy = false;
                    self.genome_modal.set_msg(msg.clone(), true);
                    self.show_toast(msg, true);
                }
                BgEvent::Toast { msg, is_err } => {
                    self.show_toast(msg, is_err);
                }
            }
        }
    }

    fn spawn_ko_design(
        &mut self,
        ctx: &egui::Context,
        gids_raw: String,
        prompt_lnc: bool,
        ignore_tx: String,
        prefs: Preferences,
    ) {
        let gids = split_gids(&gids_raw);
        if gids.is_empty() {
            self.ko_tab.status = "请先输入基因号".to_string();
            return;
        }
        let marker = self.ko_tab.selected_marker.trim().to_string();
        if !self.cfg.markers.contains_key(&marker) {
            self.ko_tab.status = "请先选择筛选标记盒".to_string();
            return;
        }

        self.ko_tab.busy = true;
        self.ko_tab.status = format!(
            "正在使用 {} 设计，请稍候…（首次载入基因组需数秒）",
            self.backend.model_name()
        );

        let tx = self.tx.clone();
        let ctx = ctx.clone();
        let reg = self.registry.clone();
        let cfg = self.cfg.clone();
        let thermo = Arc::new(ThermoCalc::new_with_prefs(self.backend, prefs));
        self.thermo = thermo.clone();

        std::thread::spawn(move || {
            let t0 = Instant::now();
            let loaded = {
                let mut guard = reg.write().unwrap();
                guard.active_dataset()
            };
            let (profile, ds) = match loaded {
                Ok(pair) => pair,
                Err(e) => {
                    let _ = tx.send(BgEvent::KoErr(e.to_string()));
                    ctx.request_repaint();
                    return;
                }
            };

            if prompt_lnc {
                let hits = ds.inspect_lnc(&gids, &ignore_tx);
                if !hits.is_empty() {
                    let _ = tx.send(BgEvent::KoNeedLnc {
                        hits,
                        url: WHEATSCAB_URL.to_string(),
                        gids: gids_raw,
                        ignore_tx,
                    });
                    ctx.request_repaint();
                    return;
                }
            }

            match design_many(&ds, &cfg, &thermo, &gids, Some(&marker), &ignore_tx) {
                Ok(outcomes) => {
                    let mut cards = Vec::with_capacity(outcomes.len());
                    for o in &outcomes {
                        let mut c = KoCardState::from_outcome(o.clone());
                        if !c.svg.is_empty() {
                            c.svg_rgba = svg_render::render_svg_to_rgba(&c.svg, SVG_PREVIEW_SCALE).ok();
                        }
                        cards.push(c);
                    }
                    let m = meta(&cfg, &thermo, Some(&profile));
                    let _ = tx.send(BgEvent::KoDone {
                        cards,
                        outcomes,
                        meta: m,
                        elapsed_s: t0.elapsed().as_secs_f64(),
                    });
                }
                Err(e) => {
                    let _ = tx.send(BgEvent::KoErr(e.to_string()));
                }
            }
            ctx.request_repaint();
        });
    }

    fn spawn_load_mut_tx(&self, ctx: &egui::Context, gid_raw: String) {
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        let reg = self.registry.clone();
        std::thread::spawn(move || {
            let loaded = {
                let mut guard = reg.write().unwrap();
                guard.active_dataset()
            };
            if let Ok((_p, ds)) = loaded {
                if let Some(gid) = ds.resolve(&gid_raw) {
                    let list = list_cds_transcripts(&ds.genes[&gid]);
                    let _ = tx.send(BgEvent::MutTxLoaded {
                        gene: gid,
                        tx_list: list,
                    });
                    ctx.request_repaint();
                }
            }
        });
    }

    fn spawn_mutate(
        &mut self,
        ctx: &egui::Context,
        gid_raw: String,
        muts_raw: String,
        tx_sel: String,
        prefs: Preferences,
    ) {
        let gid_raw = gid_raw.trim().to_string();
        let muts_raw = muts_raw.trim().to_string();
        if gid_raw.is_empty() {
            self.mut_tab.status = "请先输入基因号".to_string();
            return;
        }
        if muts_raw.is_empty() {
            self.mut_tab.status = "请先输入 CDS 点突变位点（例如 125C>G）".to_string();
            return;
        }

        self.mut_tab.busy = true;
        self.mut_tab.status = format!(
            "正在使用 {} 计算点突变引物与 7F/8R 片段估算…",
            self.backend.model_name()
        );

        let last_ko = self.last_ko.clone();
        let tx_opt = if tx_sel.trim().is_empty() {
            None
        } else {
            Some(tx_sel.trim().to_string())
        };
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        let reg = self.registry.clone();
        let cfg = self.cfg.clone();
        let thermo = Arc::new(ThermoCalc::new_with_prefs(self.backend, prefs));
        self.thermo = thermo.clone();

        std::thread::spawn(move || {
            let t0 = Instant::now();
            let loaded = {
                let mut guard = reg.write().unwrap();
                guard.active_dataset()
            };
            let (profile, ds) = match loaded {
                Ok(pair) => pair,
                Err(e) => {
                    let _ = tx.send(BgEvent::MutErr(e.to_string()));
                    ctx.request_repaint();
                    return;
                }
            };
            let resolved = ds.resolve(&gid_raw);
            let outer = last_ko.as_ref().and_then(|list| {
                list.iter().find_map(|o| {
                    if let DesignOutcome::Ok(r) = o {
                        if Some(&r.gene) == resolved.as_ref() {
                            return Some(r.primers.clone());
                        }
                    }
                    None
                })
            });

            match design_mutations(
                &ds,
                &cfg,
                &thermo,
                &gid_raw,
                &muts_raw,
                tx_opt.as_deref(),
                outer.as_ref(),
            ) {
                Ok(res) => {
                    let svg_rgba = if !res.svg.is_empty() {
                        svg_render::render_svg_to_rgba(&res.svg, SVG_PREVIEW_SCALE).ok()
                    } else {
                        None
                    };
                    let m = meta(&cfg, &thermo, Some(&profile));
                    let _ = tx.send(BgEvent::MutDone {
                        result: res,
                        svg_rgba,
                        meta: m,
                        elapsed_s: t0.elapsed().as_secs_f64(),
                    });
                }
                Err(e) => {
                    let _ = tx.send(BgEvent::MutErr(e.to_string()));
                }
            }
            ctx.request_repaint();
        });
    }

    fn spawn_select_genome(&mut self, ctx: &egui::Context, id: String) {
        self.genome_modal.busy = true;
        self.genome_modal.set_msg("正在加载并切换基因组…", false);
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        let reg = self.registry.clone();
        let cfg = self.cfg.clone();
        let thermo = self.thermo.clone();

        std::thread::spawn(move || {
            let res = {
                let mut guard = reg.write().unwrap();
                match guard.select(&id) {
                    Ok((prof, _ds)) => {
                        let (aid, list) = guard.list_profiles();
                        Ok((prof, aid, list))
                    }
                    Err(e) => Err(e),
                }
            };
            match res {
                Ok((profile, active_id, profiles)) => {
                    let m = meta(&cfg, &thermo, Some(&profile));
                    let _ = tx.send(BgEvent::GenomeSwitched {
                        profile,
                        active_id,
                        profiles,
                        meta: m,
                    });
                }
                Err(e) => {
                    let _ = tx.send(BgEvent::GenomeErr(format!("切换失败：{}", e)));
                }
            }
            ctx.request_repaint();
        });
    }

    fn spawn_add_genome(
        &mut self,
        ctx: &egui::Context,
        name: String,
        description: String,
        genome_path: String,
        annotation_path: String,
        copy_to_data: bool,
        activate: bool,
    ) {
        if name.is_empty() || genome_path.is_empty() || annotation_path.is_empty() {
            self.genome_modal
                .set_msg("请填写基因组名称、FASTA 路径和注释文件路径", true);
            return;
        }
        self.genome_modal.busy = true;
        self.genome_modal
            .set_msg("正在校验本地文件并建立区间索引…", false);
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        let reg = self.registry.clone();
        let cfg = self.cfg.clone();
        let thermo = self.thermo.clone();

        std::thread::spawn(move || {
            let fa = PathBuf::from(genome_path);
            let ann = PathBuf::from(annotation_path);
            let res = {
                let mut guard = reg.write().unwrap();
                match guard.add_local(&name, &description, &fa, &ann, copy_to_data, activate) {
                    Ok((prof, _ds)) => {
                        let (aid, list) = guard.list_profiles();
                        let ap = list.iter().find(|p| p.id == aid).cloned();
                        Ok((prof, aid, list, ap))
                    }
                    Err(e) => Err(e),
                }
            };
            match res {
                Ok((profile, active_id, profiles, active_prof)) => {
                    let m = meta(&cfg, &thermo, active_prof.as_ref());
                    let _ = tx.send(BgEvent::GenomeAdded {
                        profile,
                        active_id,
                        profiles,
                        meta: m,
                        activated: activate,
                    });
                }
                Err(e) => {
                    let _ = tx.send(BgEvent::GenomeErr(format!("添加失败：{}", e)));
                }
            }
            ctx.request_repaint();
        });
    }

    fn spawn_delete_genome(&mut self, ctx: &egui::Context, id: String, name: String) {
        self.genome_modal.busy = true;
        self.genome_modal.set_msg("正在删除基因组…", false);
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        let reg = self.registry.clone();
        let cfg = self.cfg.clone();
        let thermo = self.thermo.clone();

        std::thread::spawn(move || {
            let res = {
                let mut guard = reg.write().unwrap();
                match guard.delete(&id) {
                    Ok(aid) => {
                        let (_, list) = guard.list_profiles();
                        let ap = list.iter().find(|p| p.id == aid).cloned();
                        Ok((aid, list, ap))
                    }
                    Err(e) => Err(e),
                }
            };
            match res {
                Ok((active_id, profiles, active_prof)) => {
                    let m = meta(&cfg, &thermo, active_prof.as_ref());
                    let _ = tx.send(BgEvent::GenomeDeleted {
                        name,
                        active_id,
                        profiles,
                        meta: m,
                    });
                }
                Err(e) => {
                    let _ = tx.send(BgEvent::GenomeErr(format!("删除失败：{}", e)));
                }
            }
            ctx.request_repaint();
        });
    }

    fn save_bytes_dialog(
        &self,
        ctx: &egui::Context,
        default_name: String,
        filter_name: &'static str,
        ext: &'static str,
        bytes: Vec<u8>,
    ) {
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            if let Some(path) = rfd::FileDialog::new()
                .set_file_name(&default_name)
                .add_filter(filter_name, &[ext])
                .save_file()
            {
                match std::fs::write(&path, &bytes) {
                    Ok(()) => {
                        let _ = tx.send(BgEvent::Toast {
                            msg: format!("已保存：{}", path.display()),
                            is_err: false,
                        });
                    }
                    Err(e) => {
                        let _ = tx.send(BgEvent::Toast {
                            msg: format!("保存失败：{}", e),
                            is_err: true,
                        });
                    }
                }
                ctx.request_repaint();
            }
        });
    }

    fn save_svg_as_png_dialog(&self, ctx: &egui::Context, default_name: String, svg: String) {
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let Some(path) = rfd::FileDialog::new()
                .set_file_name(&default_name)
                .add_filter("PNG 图片", &["png"])
                .save_file()
            else {
                return;
            };
            match svg_render::render_svg_to_png(&svg, SVG_EXPORT_PNG_SCALE)
                .and_then(|bytes| std::fs::write(&path, bytes).map_err(Into::into))
            {
                Ok(()) => {
                    let _ = tx.send(BgEvent::Toast {
                        msg: format!("已保存高清 PNG：{}", path.display()),
                        is_err: false,
                    });
                }
                Err(e) => {
                    let _ = tx.send(BgEvent::Toast {
                        msg: format!("PNG 导出失败：{}", e),
                        is_err: true,
                    });
                }
            }
            ctx.request_repaint();
        });
    }
}

fn draw_genome_bar(app: &mut PrimerManApp, ctx: &egui::Context, ui: &mut egui::Ui) {
    let zh = app.is_zh();
    let dark = app.prefs.dark_mode;
    let mut pending_switch: Option<String> = None;
    let mut pending_backend: Option<ThermoBackend> = None;

    theme::card_frame(dark).show(ui, |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.label(
                egui::RichText::new(tr(zh, "Active Genome:", "当前基因组"))
                    .size(12.8)
                    .strong()
                    .color(if dark { egui::Color32::WHITE } else { theme::NAVY }),
            );
            let cur_name = app
                .ko_state
                .active_profile()
                .map(|p| {
                    if p.is_builtin {
                        format!("{} ({})", p.name, tr(zh, "built-in", "内置"))
                    } else {
                        p.name.clone()
                    }
                })
                .unwrap_or_else(|| tr(zh, "No genome loaded", "未加载基因组").to_string());
            let mut selected_id = app.ko_state.active_id.clone();
            egui::ComboBox::from_id_salt("ko_genome_top_combo")
                .selected_text(cur_name)
                .width(340.0)
                .show_ui(ui, |ui| {
                    for p in &app.ko_state.profiles {
                        let lbl = if p.is_builtin {
                            format!("{} ({})", p.name, tr(zh, "built-in", "内置"))
                        } else {
                            p.name.clone()
                        };
                        ui.selectable_value(&mut selected_id, p.id.clone(), lbl);
                    }
                });
            if selected_id != app.ko_state.active_id && !app.ko_state.genome_modal.busy {
                pending_switch = Some(selected_id);
            }
            if let Some(prof) = app.ko_state.active_profile() {
                ui.label(
                    egui::RichText::new(fmt_profile_stat(prof))
                        .size(12.0)
                        .color(theme::muted_color(dark)),
                );
                if prof.is_builtin {
                    ui.label(
                        egui::RichText::new(tr(zh, "· Source:", "· 来源："))
                            .size(12.0)
                            .color(theme::muted_color(dark)),
                    );
                    ui.hyperlink_to(
                        egui::RichText::new("FgBase YL 1.0 (fgbase.wheatscab.com)").size(12.0),
                        "http://fgbase.wheatscab.com/",
                    )
                    .on_hover_text(tr(
                        zh,
                        "Built-in Fusarium graminearum PH-1 (NWAFU FgBase YL 1.0, Lu et al., 2022) — excluded from MIT License; see data/README.md",
                        "内置禾谷镰孢 PH-1（NWAFU FgBase YL 1.0，Lu et al., 2022）— 不适用 MIT 许可，详见 data/README.md",
                    ));
                }
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if theme::mini_btn(ui, tr(zh, "+ Manage Genomes", "+ 添加 / 管理基因组"), dark)
                    .clicked()
                {
                    app.ko_state.genome_modal.msg.clear();
                    app.ko_state.genome_modal.open = true;
                }
            });
        });

        ui.add_space(5.0);
        ui.separator();
        ui.add_space(4.0);

        ui.horizontal_wrapped(|ui| {
            ui.label(
                egui::RichText::new(tr(zh, "Thermo Engine:", "热力学引擎"))
                    .size(12.5)
                    .strong()
                    .color(if dark { egui::Color32::WHITE } else { theme::NAVY }),
            );
            let mut sel_backend = app.ko_state.backend;
            egui::ComboBox::from_id_salt("ko_thermo_engine_combo")
                .selected_text(sel_backend.label(zh))
                .width(330.0)
                .show_ui(ui, |ui| {
                    for b in [ThermoBackend::PrimerMan, ThermoBackend::SantaLucia] {
                        ui.selectable_value(&mut sel_backend, b, b.label(zh));
                    }
                });
            if sel_backend != app.ko_state.backend {
                pending_backend = Some(sel_backend);
            }
            if app.ko_state.backend == ThermoBackend::PrimerMan {
                ui.label(
                    egui::RichText::new(format!(
                        "[Na+]eq {:.1} mM · {:.0} pM · {:.1}°C",
                        app.prefs.total_na_eq_mm(),
                        app.prefs.nucleic_acid_conc_pm,
                        app.prefs.free_energy_temp_c
                    ))
                    .size(11.8)
                    .color(theme::muted_color(dark)),
                );
                if theme::mini_btn(ui, tr(zh, "Preferences…", "首选项…"), dark).clicked() {
                    app.show_preferences = true;
                }
            } else {
                ui.label(
                    egui::RichText::new("50.0 mM Na+ · 50 nM · 37.0°C")
                        .size(11.8)
                        .color(theme::muted_color(dark)),
                );
            }
        });
    });

    if let Some(backend) = pending_backend {
        app.ko_state.backend = backend;
        app.ko_state.thermo = Arc::new(ThermoCalc::new_with_prefs(backend, app.prefs.clone()));
        let active_prof = app.ko_state.active_profile().cloned();
        app.ko_state.meta = meta(&app.ko_state.cfg, &app.ko_state.thermo, active_prof.as_ref());
        let msg = if zh {
            format!("热力学引擎已切换为：{}", backend.label(true))
        } else {
            format!("Thermodynamic engine switched to: {}", backend.label(false))
        };
        app.ko_state.show_toast(msg.clone(), false);
        app.set_status(msg, false);
    }

    if let Some(id) = pending_switch {
        app.ko_state.spawn_select_genome(ctx, id);
    }
    ui.add_space(8.0);
}

fn open_2d_fold_review(
    app: &mut PrimerManApp,
    name: String,
    seq: String,
    partner_seq: Option<String>,
) {
    app.oligo_tools.primer1 = seq.clone();
    if let Some(p2) = partner_seq {
        app.oligo_tools.primer2 = p2;
    }
    let mfe = crate::bio::oligo_tools::fold_dna_mfe_zuker(&seq);
    let dg = mfe.min_dg_kcal;
    app.oligo_tools.mfe_result = Some(mfe);
    app.oligo_tools.tm_result = Some(crate::bio::oligo_tools::calc_oligo_tm(
        &seq,
        &app.oligo_tools.tm_params,
    ));
    app.oligo_tools.two_primer_res = Some(crate::bio::oligo_tools::two_primer_complementarity(
        &seq,
        &app.oligo_tools.primer2,
        app.prefs.free_energy_temp_c,
    ));
    app.oligo_tools.fold_zoom = 1.0;
    app.oligo_tools.fold_pan = egui::Vec2::ZERO;
    app.oligo_tools.fold_rotation_deg = 0.0;
    app.oligo_tools.fold_arc_mode = false;
    app.oligo_tools.sub_tab = crate::ui::oligo_ui::OligoSubTab::SelfComp;
    app.active_tab = crate::ui::app::WorkspaceTab::OligoTools;
    app.set_status(
        format!(
            "已载入 {} 进行 Zuker MFE 2D 折叠复核 (ΔG = {:.2} kcal/mol)",
            name, dg
        ),
        false,
    );
}

fn push_seq_to_manager(app: &mut PrimerManApp, name: String, desc: String, seq: String) {
    let len = seq.len();
    let doc = SequenceDocument::new_dna(app.alloc_doc_id(), name.clone(), desc, seq);
    app.push_document(doc);
    app.active_tab = crate::ui::app::WorkspaceTab::SequenceManager;
    let msg = format!("已发送 {} ({} bp) 到「序列管理」", name, len);
    app.ko_state.show_toast(msg.clone(), false);
    app.set_status(msg, false);
}

fn send_primers_to_db(app: &mut PrimerManApp, gene: &str, primers: Vec<(String, String)>, note: &str) {
    let count = primers.len();
    for (name, seq) in primers {
        let strand = if name.ends_with('R') {
            PrimerStrand::AntiSense
        } else {
            PrimerStrand::Sense
        };
        app.db_store.active_set_mut().primers.push(DatabasePrimer {
            name,
            strand,
            seq_no: 0,
            sequence: seq,
            notes: note.to_string(),
            purification: "Desalted".to_string(),
        });
    }
    let _ = app.db_store.save();
    let msg = format!("已导入 {} 条 {} 引物到当前引物数据库。", count, gene);
    app.ko_state.show_toast(msg.clone(), false);
    app.set_status(msg, false);
}

pub fn draw_knockout_tab(app: &mut PrimerManApp, ctx: &egui::Context, ui: &mut egui::Ui) {
    let dark = app.prefs.dark_mode;
    egui::ScrollArea::vertical()
        .id_salt("ko_tab_scroll")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            draw_genome_bar(app, ctx, ui);
            let samples = app.ko_state.sample_genes();
            let warn = app.ko_state.meta.warn.clone();
            let actions = app
                .ko_state
                .ko_tab
                .render(ctx, ui, &app.ko_state.markers, &samples, &warn, dark);

            for action in actions {
                match action {
                    KoAction::RunDesign {
                        gids,
                        prompt_lnc,
                        ignore_tx,
                    } => {
                        let prefs = app.prefs.clone();
                        app.ko_state
                            .spawn_ko_design(ctx, gids, prompt_lnc, ignore_tx, prefs);
                    }
                    KoAction::ExportXlsx => {
                        if let Some(res) = &app.ko_state.last_ko {
                            match export_ko_xlsx(res, &app.ko_state.meta) {
                                Ok(bytes) => app.ko_state.save_bytes_dialog(
                                    ctx,
                                    "ko_primers.xlsx".to_string(),
                                    "Excel 工作簿",
                                    "xlsx",
                                    bytes,
                                ),
                                Err(e) => app.ko_state.show_toast(format!("导出失败：{}", e), true),
                            }
                        }
                    }
                    KoAction::ExportCsv => {
                        if let Some(res) = &app.ko_state.last_ko {
                            match export_ko_csv(res) {
                                Ok(bytes) => app.ko_state.save_bytes_dialog(
                                    ctx,
                                    "ko_primers.csv".to_string(),
                                    "CSV 表格",
                                    "csv",
                                    bytes,
                                ),
                                Err(e) => app.ko_state.show_toast(format!("导出失败：{}", e), true),
                            }
                        }
                    }
                    KoAction::CopyAllSeqs => {
                        let mut lines = Vec::new();
                        for c in &app.ko_state.ko_tab.cards {
                            for s in &c.seqs {
                                lines.push(s.as_str());
                            }
                        }
                        if lines.is_empty() {
                            app.ko_state.show_toast("没有可复制的序列", true);
                        } else {
                            let count = lines.len();
                            ctx.copy_text(lines.join("\n"));
                            app.ko_state.show_toast(
                                format!("已复制 {} 条序列（不含接头，可直接粘进 Primer-BLAST）", count),
                                false,
                            );
                        }
                    }
                    KoAction::CopyText(text, msg) => {
                        ctx.copy_text(text);
                        app.ko_state.show_toast(msg, false);
                    }
                    KoAction::Clear => {
                        app.ko_state.ko_tab.gids_input.clear();
                        app.ko_state.ko_tab.clear_results();
                        app.ko_state.ko_tab.status.clear();
                        app.ko_state.last_ko = None;
                    }
                    KoAction::SaveSvg { filename, svg } => {
                        app.ko_state.save_bytes_dialog(
                            ctx,
                            filename,
                            "SVG 矢量图",
                            "svg",
                            svg.into_bytes(),
                        );
                    }
                    KoAction::SavePng { filename, svg } => {
                        app.ko_state.save_svg_as_png_dialog(ctx, filename, svg);
                    }
                    KoAction::OpenLncModal { info } => {
                        let gids = if app.ko_state.ko_tab.gids_input.trim().is_empty() {
                            info.gene.clone()
                        } else {
                            app.ko_state.ko_tab.gids_input.trim().to_string()
                        };
                        let prefill = app.ko_state.ko_tab.last_ignore.clone();
                        app.ko_state.ko_tab.lnc_modal.show_hits(
                            vec![info],
                            WHEATSCAB_URL.to_string(),
                            gids,
                            &prefill,
                        );
                    }
                    KoAction::SendToDatabase { gene, primers } => {
                        send_primers_to_db(app, &gene, primers, "Split-Marker Knockout (1F-8R)");
                    }
                    KoAction::SendSeqToManager {
                        name,
                        chrom,
                        start,
                        end,
                        strand,
                        desc,
                    } => match app.ko_state.extract_region(&chrom, start, end, &strand) {
                        Ok(seq) => push_seq_to_manager(app, name, desc, seq),
                        Err(e) => app.ko_state.show_toast(e, true),
                    },
                    KoAction::FoldReview {
                        name,
                        seq,
                        partner_seq,
                    } => {
                        open_2d_fold_review(app, name, seq, partner_seq);
                    }
                    KoAction::ZoomSvg { title, texture } => {
                        app.ko_state.zoom_modal = Some(ZoomModalState { title, texture });
                    }
                }
            }
            ui.add_space(10.0);
        });
}

pub fn draw_mutation_tab(app: &mut PrimerManApp, ctx: &egui::Context, ui: &mut egui::Ui) {
    let dark = app.prefs.dark_mode;
    egui::ScrollArea::vertical()
        .id_salt("mut_tab_scroll")
        .auto_shrink([false, false])
        .show(ui, |ui| {
            draw_genome_bar(app, ctx, ui);
            let samples = app.ko_state.sample_genes();
            let first_sample = samples.first().map(|s| s.as_str());
            let actions = app.ko_state.mut_tab.render(ctx, ui, first_sample, dark);

            for action in actions {
                match action {
                    MutAction::LoadTx(gid) => app.ko_state.spawn_load_mut_tx(ctx, gid),
                    MutAction::RunMutate { gid, muts, tx } => {
                        let prefs = app.prefs.clone();
                        app.ko_state.spawn_mutate(ctx, gid, muts, tx, prefs);
                    }
                    MutAction::ExportXlsx => {
                        if let Some(res) = &app.ko_state.last_mut {
                            match export_mut_xlsx(res) {
                                Ok(bytes) => app.ko_state.save_bytes_dialog(
                                    ctx,
                                    "mut_primers.xlsx".to_string(),
                                    "Excel 工作簿",
                                    "xlsx",
                                    bytes,
                                ),
                                Err(e) => app.ko_state.show_toast(format!("导出失败：{}", e), true),
                            }
                        }
                    }
                    MutAction::ExportCsv => {
                        if let Some(res) = &app.ko_state.last_mut {
                            match export_mut_csv(res) {
                                Ok(bytes) => app.ko_state.save_bytes_dialog(
                                    ctx,
                                    "mut_primers.csv".to_string(),
                                    "CSV 表格",
                                    "csv",
                                    bytes,
                                ),
                                Err(e) => app.ko_state.show_toast(format!("导出失败：{}", e), true),
                            }
                        }
                    }
                    MutAction::CopySeqs => {
                        if let Some(res) = &app.ko_state.last_mut {
                            let mut lines = Vec::new();
                            for it in &res.items {
                                lines.push(it.pair.seq_f.as_str());
                                lines.push(it.pair.seq_r.as_str());
                            }
                            let count = lines.len();
                            ctx.copy_text(lines.join("\n"));
                            app.ko_state.show_toast(
                                format!("已复制 {} 条 Mut-F / Mut-R 序列（纯大写）", count),
                                false,
                            );
                        }
                    }
                    MutAction::CopyText(text, msg) => {
                        ctx.copy_text(text);
                        app.ko_state.show_toast(msg, false);
                    }
                    MutAction::Clear => {
                        app.ko_state.mut_tab.gene_input.clear();
                        app.ko_state.mut_tab.muts_input.clear();
                        app.ko_state.mut_tab.clear_results();
                        app.ko_state.mut_tab.status.clear();
                        app.ko_state.last_mut = None;
                    }
                    MutAction::SaveSvg { filename, svg } => {
                        app.ko_state.save_bytes_dialog(
                            ctx,
                            filename,
                            "SVG 矢量图",
                            "svg",
                            svg.into_bytes(),
                        );
                    }
                    MutAction::SavePng { filename, svg } => {
                        app.ko_state.save_svg_as_png_dialog(ctx, filename, svg);
                    }
                    MutAction::SendToDatabase { gene, primers } => {
                        send_primers_to_db(app, &gene, primers, "Overlap-Extension Point Mutation");
                    }
                    MutAction::SendCdsToManager {
                        name,
                        chrom,
                        segs,
                        strand,
                        desc,
                    } => match app.ko_state.extract_cds(&chrom, &segs, &strand) {
                        Ok(seq) => push_seq_to_manager(app, name, desc, seq),
                        Err(e) => app.ko_state.show_toast(e, true),
                    },
                    MutAction::SendGenomicToManager {
                        name,
                        chrom,
                        start,
                        end,
                        strand,
                        desc,
                    } => match app.ko_state.extract_region(&chrom, start, end, &strand) {
                        Ok(seq) => push_seq_to_manager(app, name, desc, seq),
                        Err(e) => app.ko_state.show_toast(e, true),
                    },
                    MutAction::FoldReview {
                        name,
                        seq,
                        partner_seq,
                    } => {
                        open_2d_fold_review(app, name, seq, partner_seq);
                    }
                    MutAction::ZoomSvg { title, texture } => {
                        app.ko_state.zoom_modal = Some(ZoomModalState { title, texture });
                    }
                }
            }
            ui.add_space(10.0);
        });
}

pub fn draw_overlays(app: &mut PrimerManApp, ctx: &egui::Context) {
    let dark = app.prefs.dark_mode;

    // Genome manager modal
    let g_actions = app.ko_state.genome_modal.render(
        ctx,
        &app.ko_state.active_id,
        &app.ko_state.profiles,
        dark,
    );
    for action in g_actions {
        match action {
            GenomeAction::Select(id) => app.ko_state.spawn_select_genome(ctx, id),
            GenomeAction::Delete(id, name) => app.ko_state.spawn_delete_genome(ctx, id, name),
            GenomeAction::AddLocal {
                name,
                description,
                genome_path,
                annotation_path,
                copy_to_data,
                activate,
            } => app.ko_state.spawn_add_genome(
                ctx,
                name,
                description,
                genome_path,
                annotation_path,
                copy_to_data,
                activate,
            ),
        }
    }

    // Zoomed SVG preview modal
    if let Some(zoom) = &app.ko_state.zoom_modal {
        let mut open = true;
        let title = zoom.title.clone();
        let tex_id = zoom.texture.id();
        let tex_size = zoom.texture.size_vec2();
        egui::Window::new(title)
            .open(&mut open)
            .collapsible(false)
            .resizable(true)
            .default_size([1060.0, 420.0])
            .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
            .show(ctx, |ui| {
                egui::ScrollArea::both()
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        let w = ui.available_width().max(tex_size.x.min(1400.0));
                        let h = if tex_size.x > 0.0 {
                            w * (tex_size.y / tex_size.x)
                        } else {
                            360.0
                        };
                        ui.add(
                            egui::Image::new((tex_id, egui::vec2(w, h)))
                                .corner_radius(egui::CornerRadius::same(6)),
                        );
                    });
            });
        if !open {
            app.ko_state.zoom_modal = None;
        }
    }

    // Floating toast notification
    if let Some(toast) = &app.ko_state.toast {
        let now = Instant::now();
        if now >= toast.until {
            app.ko_state.toast = None;
        } else {
            let bg = if toast.is_err {
                theme::DANGER_FG
            } else {
                theme::NAVY
            };
            egui::Area::new(egui::Id::new("ko_toast_overlay"))
                .anchor(egui::Align2::CENTER_BOTTOM, [0.0, -56.0])
                .order(egui::Order::Foreground)
                .interactable(false)
                .show(ctx, |ui| {
                    egui::Frame::new()
                        .fill(bg)
                        .corner_radius(egui::CornerRadius::same(20))
                        .inner_margin(egui::Margin::symmetric(18, 9))
                        .shadow(egui::Shadow {
                            offset: [0, 4],
                            blur: 16,
                            spread: 0,
                            color: egui::Color32::from_black_alpha(70),
                        })
                        .show(ui, |ui| {
                            ui.label(
                                egui::RichText::new(&toast.msg)
                                    .size(13.0)
                                    .color(egui::Color32::WHITE),
                            );
                        });
                });
            ctx.request_repaint_after(Duration::from_millis(120));
        }
    }
}
