pub mod card_flow;
pub mod genome_modal;
pub mod ko_tab;
pub mod mut_tab;
pub mod theme;

use crate::bio::oligo_tools::{
    calc_oligo_tm, complementarity_with_dna, run_mispriming_analysis,
    two_primer_complementarity,
};
use crate::ko::config::{Config, MarkerInfo, WHEATSCAB_URL};
use crate::ko::discover_app_dir;
use crate::ko::engine::{
    design_many, meta, split_gids, DesignOutcome, DesignResult, MetaInfo, Primer,
};
use crate::ko::export::{export_ko_csv, export_ko_xlsx, export_mut_csv, export_mut_xlsx};
use crate::ko::genome::LncInfo;
use crate::ko::mut_primer::{
    design_mutations, design_mutations_from_cds, list_cds_transcripts, load_transcript_cds_preview,
    resolve_gene_or_transcript, MutResult, TranscriptCdsPreview, TxSummary,
};
use crate::ko::registry::{GenomeProfile, GenomeRegistry};
use crate::ko::svg_render;
use crate::ko::thermo::{ThermoBackend, ThermoCalc};
use crate::model::database::{DatabasePrimer, OrderOligoRow};
use crate::model::iupac::{gc_percent, sanitize_dna};
use crate::model::oligo::OligoRecord;
use crate::model::preferences::Preferences;
use crate::model::primer::PrimerStrand;
use crate::model::sequence::SequenceDocument;
use crate::model::whiteboard::{CardAnnotation, CardColor, CardKind, WhiteboardCard};
use crate::ui::app::{PrimerManApp, WorkspaceTab};
use crate::ui::oligo_ui::OligoSubTab;
use crate::ui::tr;
use crate::ui::whiteboard_ui::WhiteboardViewMode;
use card_flow::{DbPrimerOption, PrimerMenuAction};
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
    MutTranscriptLoaded {
        preview: TranscriptCdsPreview,
        tx_list: Vec<TxSummary>,
    },
    MutPreviewErr(String),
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
    pub pending_auto_md: Option<String>,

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
            pending_auto_md: None,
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
                    if self.ko_tab.auto_sync_md {
                        if let Some(DesignOutcome::Ok(r)) = outcomes.iter().find(|o| matches!(o, DesignOutcome::Ok(_))) {
                            let ds_opt = self.registry.write().ok().and_then(|mut g| g.active_dataset().ok().map(|(_, ds)| ds));
                            let spec = crate::model::primer_map::build_ko_primer_map(r, ds_opt.as_deref());
                            self.pending_auto_md = Some(spec.to_markdown());
                        }
                    }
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
                BgEvent::MutTranscriptLoaded { preview, tx_list } => {
                    self.mut_tab.busy = false;
                    self.mut_tab.last_loaded_gene = preview.gene.clone();
                    self.mut_tab.set_tx_list(tx_list, &preview.tx);
                    let msg = format!(
                        "已载入转录本 {} ({}) · CDS {} bp / 蛋白 {} aa（可在下方直接手动拉引物或点选点突变）",
                        preview.gene,
                        preview.tx,
                        preview.cds_seq.len(),
                        preview.protein_1letter.chars().count()
                    );
                    self.mut_tab.set_transcript_preview(preview);
                    self.mut_tab.status = msg;
                }
                BgEvent::MutPreviewErr(msg) => {
                    self.mut_tab.busy = false;
                    self.mut_tab.status = format!("转录本载入失败：{}", msg);
                    self.show_toast(msg, true);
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
                    if self.mut_tab.auto_sync_md && !result.items.is_empty() {
                        let ds_opt = self.registry.write().ok().and_then(|mut g| g.active_dataset().ok().map(|(_, ds)| ds));
                        if let Some(spec) = crate::model::primer_map::build_mut_primer_map(&result, 0, ds_opt.as_deref()) {
                            self.pending_auto_md = Some(spec.to_markdown());
                        }
                    }
                    if !result.wt_cds.is_empty() {
                        let is_custom = result.chrom == "CustomCDS";
                        let prev = TranscriptCdsPreview {
                            gene: result.gene.clone(),
                            tx: result.tx.clone(),
                            chrom: result.chrom.clone(),
                            strand: result.strand.clone(),
                            start: result.start,
                            end: result.end,
                            cds_seq: result.wt_cds.clone(),
                            protein_1letter: result.wt_protein.clone(),
                            is_atg: result.wt_cds.starts_with("ATG"),
                            mod3_ok: result.wt_cds.len() % 3 == 0,
                            from_custom_cds: is_custom,
                        };
                        self.mut_tab.set_transcript_preview(prev);
                    }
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
                        c.rebuild_map_spec(Some(&ds));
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
                if let Some((gid, _matched_tx)) = resolve_gene_or_transcript(&ds, &gid_raw) {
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

    fn spawn_load_mut_preview(&mut self, ctx: &egui::Context, id_raw: String, tx_sel: String) {
        let id_clean = id_raw.trim().to_string();
        if id_clean.is_empty() {
            self.mut_tab.status = "请先输入基因号或转录本号，或点击「📋 粘贴转录本 CDS」".to_string();
            return;
        }
        self.mut_tab.busy = true;
        self.mut_tab.status = format!("正在载入 {} 的转录本 DNA / 蛋白对照…", id_clean);
        let tx_opt = if tx_sel.trim().is_empty() {
            None
        } else {
            Some(tx_sel.trim().to_string())
        };
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        let reg = self.registry.clone();

        std::thread::spawn(move || {
            let loaded = {
                let mut guard = reg.write().unwrap();
                guard.active_dataset()
            };
            let (_profile, ds) = match loaded {
                Ok(pair) => pair,
                Err(e) => {
                    let _ = tx.send(BgEvent::MutPreviewErr(e.to_string()));
                    ctx.request_repaint();
                    return;
                }
            };
            match load_transcript_cds_preview(&ds, &id_clean, tx_opt.as_deref()) {
                Ok((preview, tx_list)) => {
                    let _ = tx.send(BgEvent::MutTranscriptLoaded { preview, tx_list });
                }
                Err(e) => {
                    let _ = tx.send(BgEvent::MutPreviewErr(e.to_string()));
                }
            }
            ctx.request_repaint();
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
            self.mut_tab.status = "请先输入基因号或转录本号".to_string();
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
            let resolved = resolve_gene_or_transcript(&ds, &gid_raw).map(|(g, _)| g);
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

    fn spawn_mutate_custom_cds(
        &mut self,
        ctx: &egui::Context,
        name: String,
        tx_label: String,
        cds: String,
        muts_raw: String,
        prefs: Preferences,
    ) {
        let muts_raw = muts_raw.trim().to_string();
        if muts_raw.is_empty() {
            self.mut_tab.status = "请先输入或点选 CDS 点突变位点（例如 125C>G）".to_string();
            return;
        }
        self.mut_tab.busy = true;
        self.mut_tab.status = format!(
            "正在使用 {} 基于输入转录本 CDS 自动生成点突变引物…",
            self.backend.model_name()
        );
        let tx = self.tx.clone();
        let ctx = ctx.clone();
        let cfg = self.cfg.clone();
        let active_prof = self.active_profile().cloned();
        let thermo = Arc::new(ThermoCalc::new_with_prefs(self.backend, prefs));
        self.thermo = thermo.clone();

        std::thread::spawn(move || {
            let t0 = Instant::now();
            match design_mutations_from_cds(&name, &tx_label, &cds, &muts_raw, &thermo) {
                Ok(res) => {
                    let svg_rgba = if !res.svg.is_empty() {
                        svg_render::render_svg_to_rgba(&res.svg, SVG_PREVIEW_SCALE).ok()
                    } else {
                        None
                    };
                    let m = meta(&cfg, &thermo, active_prof.as_ref());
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
    app.active_tab = WorkspaceTab::SequenceManager;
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

fn build_db_primer_options(app: &PrimerManApp) -> Vec<DbPrimerOption> {
    let tm_params = &app.oligo_tools.tm_params;
    app.db_store
        .active_set()
        .primers
        .iter()
        .map(|p| {
            let tm_est = calc_oligo_tm(&p.sequence, tm_params).thermo_tm;
            DbPrimerOption {
                name: p.name.clone(),
                strand: p.strand,
                sequence: p.sequence.clone(),
                notes: p.notes.clone(),
                tm_est,
            }
        })
        .collect()
}

fn primer_from_db_entry(
    slot: &str,
    db_name: &str,
    db_seq: &str,
    thermo: &ThermoCalc,
    r: &DesignResult,
) -> Primer {
    let seq = sanitize_dna(db_seq);
    let forward = slot.ends_with('F');
    let gc = gc_percent(&seq);
    let tm = thermo.tm(&seq);
    let hp = thermo.dhairpin(&seq);
    let hd = thermo.dhomodim(&seq);
    Primer {
        len: seq.len(),
        seq,
        seq_full: None,
        tail: None,
        p5: 0,
        p0: 0,
        p1: 0,
        forward,
        gc,
        tm,
        hp,
        hd,
        sc: 0.0,
        upen: 0.0,
        zone: format!("DB:{}", db_name),
        chrom: r.seqid.clone(),
        g_start: 0,
        g_end: 0,
        spec: None,
        utr: false,
        adj_utr_bp: 0,
        adj_utr_depth: 0,
        adj_utr_len: 0,
        other_gene: None,
        other_kind: String::new(),
        other_bp: 0,
        other_non_utr_bp: 0,
    }
}

fn handle_primer_menu_action(
    app: &mut PrimerManApp,
    ctx: &egui::Context,
    act: PrimerMenuAction,
) {
    match act {
        PrimerMenuAction::AnalyzeTm {
            name,
            seq,
            partner_seq,
        } => {
            app.oligo_tools.primer1 = seq.clone();
            if let Some(p2) = partner_seq {
                app.oligo_tools.primer2 = p2;
            }
            let tm_res = calc_oligo_tm(&seq, &app.oligo_tools.tm_params);
            let thermo_tm = tm_res.thermo_tm;
            let hyb_tm = tm_res.hyb_tm;
            let wallace_tm = tm_res.gc_at_tm;
            app.oligo_tools.tm_result = Some(tm_res);
            app.oligo_tools.sub_tab = OligoSubTab::MeltingTemp;
            app.active_tab = WorkspaceTab::OligoTools;
            let msg = format!(
                "已载入 '{}' 进行三算法 Tm 鉴定 (Thermo {:.1}°C / Hyb {:.1}°C / GC+AT {:.1}°C)",
                name, thermo_tm, hyb_tm, wallace_tm
            );
            app.ko_state.show_toast(msg.clone(), false);
            app.set_status(msg, false);
        }
        PrimerMenuAction::Fold2D {
            name,
            seq,
            partner_seq,
        } => {
            open_2d_fold_review(app, name, seq, partner_seq);
        }
        PrimerMenuAction::Complementarity {
            name,
            seq,
            partner_seq,
        } => {
            app.oligo_tools.primer1 = seq.clone();
            if let Some(p2) = partner_seq {
                app.oligo_tools.primer2 = p2;
            }
            app.oligo_tools.tm_result = Some(calc_oligo_tm(&seq, &app.oligo_tools.tm_params));
            let two = two_primer_complementarity(
                &seq,
                &app.oligo_tools.primer2,
                app.prefs.free_energy_temp_c,
            );
            let dg = two.cont_dg;
            app.oligo_tools.two_primer_res = Some(two);
            if let Some(dna) = app.active_doc().and_then(|d| d.active_dna()) {
                app.oligo_tools.dna_comp_hits =
                    complementarity_with_dna(&seq, &dna, app.oligo_tools.dna_comp_min_len);
            }
            app.oligo_tools.sub_tab = OligoSubTab::Complementarity;
            app.active_tab = WorkspaceTab::OligoTools;
            let msg = format!(
                "已载入 '{}' 进行双引物/模板互补分析 (连续 ΔG = {:.2} kcal/mol)",
                name, dg
            );
            app.ko_state.show_toast(msg.clone(), false);
            app.set_status(msg, false);
        }
        PrimerMenuAction::Mispriming { name, seq } => {
            app.oligo_tools.primer1 = seq.clone();
            app.oligo_tools.tm_result = Some(calc_oligo_tm(&seq, &app.oligo_tools.tm_params));
            let active_dna = app.active_doc().and_then(|d| d.active_dna());
            let msg = if let Some(dna) = &active_dna {
                let hits =
                    run_mispriming_analysis(&seq, dna, &app.oligo_tools.mispriming_params);
                let n = hits.len();
                app.oligo_tools.mispriming_hits = hits;
                format!("已载入 '{}' 进行错配引发分析，命中 {} 个位点", name, n)
            } else {
                format!(
                    "已载入 '{}' 进行错配引发分析（请先在「序列管理」打开模板 DNA）",
                    name
                )
            };
            app.oligo_tools.sub_tab = OligoSubTab::Mispriming;
            app.active_tab = WorkspaceTab::OligoTools;
            app.ko_state.show_toast(msg.clone(), false);
            app.set_status(msg, false);
        }
        PrimerMenuAction::SetAsPrimer2 { name, seq } => {
            app.oligo_tools.primer2 = seq;
            let msg = format!("已将 '{}' 设为引物 2（用于双引物互补）", name);
            app.ko_state.show_toast(msg.clone(), false);
            app.set_status(msg, false);
        }
        PrimerMenuAction::SaveToPrimerDb {
            name,
            strand,
            seq,
            notes,
        } => {
            let set = app.db_store.active_set_mut();
            let exists = set
                .primers
                .iter()
                .any(|p| p.name == name && p.sequence.eq_ignore_ascii_case(&seq));
            if !exists {
                set.primers.push(DatabasePrimer {
                    name: name.clone(),
                    strand,
                    seq_no: 0,
                    sequence: seq,
                    notes,
                    purification: "Desalt".to_string(),
                });
                let _ = app.db_store.save();
                let msg = format!("已将 '{}' 存入当前引物数据库", name);
                app.ko_state.show_toast(msg.clone(), false);
                app.set_status(msg, false);
            } else {
                let msg = format!("引物 '{}' 已存在于当前引物数据库中", name);
                app.ko_state.show_toast(msg.clone(), false);
                app.set_status(msg, false);
            }
        }
        PrimerMenuAction::SaveToPrimerDbCustom {
            name,
            strand,
            seq,
            notes,
        } => {
            app.open_save_single_primer_dialog(name, strand, 0, seq, notes);
        }
        PrimerMenuAction::SaveToOligoDb { name, seq, notes } => {
            let exists = app
                .oligo_tools
                .oligo_db
                .records
                .iter()
                .any(|r| r.name == name && r.seq.eq_ignore_ascii_case(&seq));
            if !exists {
                app.oligo_tools.oligo_db.records.push(OligoRecord::new(
                    name.clone(),
                    "KO/Mut".to_string(),
                    notes,
                    seq,
                ));
            }
            let msg = format!("已同步 '{}' 到引物分析库 (.ODB)", name);
            app.ko_state.show_toast(msg.clone(), false);
            app.set_status(msg, false);
        }
        PrimerMenuAction::AddToOrderForm { name, seq } => {
            if !app
                .order_form
                .oligos
                .iter()
                .any(|o| o.name == name && o.sequence.eq_ignore_ascii_case(&seq))
            {
                app.order_form.oligos.push(OrderOligoRow {
                    name: name.clone(),
                    sequence: seq,
                    purification: "Desalt".to_string(),
                    scale: "25 nmol".to_string(),
                });
            }
            app.show_order_form = true;
            let msg = format!("已将 '{}' 加入合成订购单", name);
            app.ko_state.show_toast(msg.clone(), false);
            app.set_status(msg, false);
        }
        PrimerMenuAction::SendToWhiteboard {
            name,
            strand,
            seq,
            notes,
        } => {
            let y_off = app
                .whiteboard
                .doc
                .cards
                .iter()
                .map(|c| c.y + c.height)
                .fold(40.0_f32, f32::max);
            let id = app.whiteboard.doc.alloc_card_id();
            let mut card = WhiteboardCard::new(id.clone(), CardKind::Primer, name.clone(), 60.0, y_off + 30.0);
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
            app.whiteboard.view_mode = WhiteboardViewMode::Canvas;
            app.active_tab = WorkspaceTab::Whiteboard;
            let msg = format!("已发送 '{}' 到白板画布 (.md)", name);
            app.ko_state.show_toast(msg.clone(), false);
            app.set_status(msg, false);
        }
        PrimerMenuAction::CopyText { text, toast } => {
            ctx.copy_text(text);
            app.ko_state.show_toast(toast, false);
        }
    }
}

fn export_ko_graph_to_whiteboard(app: &mut PrimerManApp, r: &DesignResult) {
    let base_y = if app.whiteboard.doc.cards.is_empty() {
        40.0_f32
    } else {
        app.whiteboard
            .doc
            .cards
            .iter()
            .map(|c| c.y + c.height)
            .fold(40.0_f32, f32::max)
            + 60.0
    };

    // Target summary card
    let tgt_id = app.whiteboard.doc.alloc_card_id();
    let mut tgt = WhiteboardCard::new(
        tgt_id.clone(),
        CardKind::Note,
        format!("KO Target: {} ({})", r.gene, r.marker),
        380.0,
        base_y,
    );
    tgt.width = 460.0;
    tgt.height = 185.0;
    tgt.color_tag = CardColor::Green;
    tgt.body = format!(
        "Locus: {}:{}-{} ({}, {} bp)\nMarker: {}\nP1 (1F-2R): {} bp | P2 (3F-4R): {} bp | 5F-6R: {} bp\n7F-8R WT: {} bp | KO: {} bp (Δ = {:+} bp)",
        r.seqid, r.start, r.end, r.strand, r.gene_len,
        r.marker, r.p1_len, r.p2_len, r.p56_len, r.wt_len, r.ko_len, r.delta_len
    );
    app.whiteboard.doc.cards.push(tgt);

    let layout: [(&str, f32, f32, CardColor, &str); 8] = [
        ("1F", 20.0, base_y + 225.0, CardColor::Blue, "上游同源臂正向 (P1-F)"),
        ("2R", 380.0, base_y + 225.0, CardColor::Blue, "上游同源臂反向+接头 (P1-R)"),
        ("3F", 740.0, base_y + 225.0, CardColor::Green, "下游同源臂正向+接头 (P2-F)"),
        ("4R", 1100.0, base_y + 225.0, CardColor::Green, "下游同源臂反向 (P2-R)"),
        ("5F", 20.0, base_y + 490.0, CardColor::Amber, "基因内部缺失验证正向 (5F)"),
        ("6R", 380.0, base_y + 490.0, CardColor::Amber, "基因内部缺失验证反向 (6R)"),
        ("7F", 740.0, base_y + 490.0, CardColor::Purple, "外侧全长验证正向 (7F)"),
        ("8R", 1100.0, base_y + 490.0, CardColor::Purple, "外侧全长验证反向 (8R)"),
    ];

    let mut slot_ids: std::collections::HashMap<&str, String> = std::collections::HashMap::new();
    for (slot, x, y, color, role) in layout {
        if let Some(p) = r.primers.get(slot) {
            let cid = app.whiteboard.doc.alloc_card_id();
            let mut card = WhiteboardCard::new(
                cid.clone(),
                CardKind::Primer,
                format!("{}_{}", r.gene, slot),
                x,
                y,
            );
            card.color_tag = color;
            card.strand = Some(if p.forward {
                PrimerStrand::Sense
            } else {
                PrimerStrand::AntiSense
            });
            card.sequence = p.full_seq().to_string();
            card.annotation = CardAnnotation {
                purpose: format!("{} [{}]", role, r.marker),
                annealing_temp: format!("{:.1} °C", p.tm),
                mutation_note: if let Some(ref t) = p.tail {
                    format!("5' tail ({} nt): {}", t.len(), t)
                } else {
                    String::new()
                },
            };
            card.body = format!(
                "{} | Tm {:.1}°C | GC {:.1}% | hp {:.2} | hd {:.2} | {}:{}-{}",
                slot, p.tm, p.gc, p.hp, p.hd, p.chrom, p.g_start, p.g_end
            );
            app.whiteboard.doc.cards.push(card);
            slot_ids.insert(slot, cid);
        }
    }

    let edge_specs = [
        ("1F", "2R", format!("P1 {} bp (ΔG {:.1})", r.p1_len, r.het12)),
        ("3F", "4R", format!("P2 {} bp (ΔG {:.1})", r.p2_len, r.het34)),
        ("2R", "3F", format!("Marker {}", r.marker)),
        ("5F", "6R", format!("内部验证 {} bp", r.p56_len)),
        ("7F", "8R", format!("WT {} / KO {} bp", r.wt_len, r.ko_len)),
    ];
    for (a, b, label) in edge_specs {
        if let (Some(fa), Some(fb)) = (slot_ids.get(a), slot_ids.get(b)) {
            app.whiteboard.doc.add_edge(fa.clone(), fb.clone(), label);
        }
    }
    for key in ["2R", "3F", "5F", "6R"] {
        if let Some(cid) = slot_ids.get(key) {
            app.whiteboard
                .doc
                .add_edge(tgt_id.clone(), cid.clone(), key.to_string());
        }
    }

    // 4 Paired-Primer Summary Cards (1F+2R, 3F+4R, 5F+6R, 7F+8R)
    let ko_pairs = ko_tab::compute_ko_pair_summaries(r);
    for (pi, ps) in ko_pairs.iter().enumerate() {
        let pid = app.whiteboard.doc.alloc_card_id();
        let px = 20.0 + (pi as f32) * 320.0;
        let mut pcard = WhiteboardCard::new(
            pid.clone(),
            CardKind::Note,
            ps.title.to_string(),
            px,
            base_y + 755.0,
        );
        pcard.width = 300.0;
        pcard.height = 195.0;
        pcard.color_tag = match ps.node_id {
            "pair_12" => CardColor::Green,
            "pair_34" => CardColor::Blue,
            "pair_56" => CardColor::Amber,
            _ => CardColor::Purple,
        };
        let amp_line = if let Some(ko_bp) = ps.alt_amplicon_bp {
            format!(
                "WT {} bp / KO {} bp (Δ {:+} bp)",
                ps.amplicon_bp,
                ko_bp,
                ps.delta_bp.unwrap_or(0)
            )
        } else {
            format!("产物 {} bp", ps.amplicon_bp)
        };
        pcard.body = format!(
            "{} | Ta {:.1}°C | 异二聚 ΔG {:.2}\nTm: {} {:.1}°C / {} {:.1}°C (ΔTm {:.1}°C)\n{}\n{}",
            amp_line,
            ps.suggested_ta,
            ps.heterodimer_dg,
            ps.slot_a,
            ps.tm_a,
            ps.slot_b,
            ps.tm_b,
            ps.delta_tm,
            ps.detail_line_1,
            ps.detail_line_2
        );
        app.whiteboard.doc.cards.push(pcard);
        if let Some(sa) = slot_ids.get(ps.slot_a) {
            app.whiteboard
                .doc
                .add_edge(sa.clone(), pid.clone(), ps.slot_a.to_string());
        }
        if let Some(sb) = slot_ids.get(ps.slot_b) {
            app.whiteboard
                .doc
                .add_edge(sb.clone(), pid.clone(), ps.slot_b.to_string());
        }
    }

    // All Primers Table Card (copy-ready Markdown table)
    let tbl_id = app.whiteboard.doc.alloc_card_id();
    let mut tbl_card = WhiteboardCard::new(
        tbl_id.clone(),
        CardKind::Note,
        format!("{} 所有引物表格 (1F-8R)", r.gene),
        20.0,
        base_y + 985.0,
    );
    tbl_card.width = 760.0;
    tbl_card.height = 240.0;
    tbl_card.color_tag = CardColor::Blue;
    let mut tbl_lines = vec![
        "| 引物 | 完整序列 (5'->3') | 长度 | Tm (°C) | GC% |".to_string(),
        "|---|---|---:|---:|---:|".to_string(),
    ];
    for slot in crate::ko::engine::PRIMER_ORDER {
        if let Some(p) = r.primers.get(slot) {
            tbl_lines.push(format!(
                "| {}_{} | {} | {} | {:.1} | {:.1} |",
                r.gene,
                slot,
                p.full_seq(),
                p.full_seq().len(),
                p.tm,
                p.gc
            ));
        }
    }
    tbl_card.body = tbl_lines.join("\n");
    app.whiteboard.doc.cards.push(tbl_card);

    // Fragment Sizes Card
    let frag_id = app.whiteboard.doc.alloc_card_id();
    let mut frag_card = WhiteboardCard::new(
        frag_id.clone(),
        CardKind::Note,
        format!("{} 预期片段大小 ({})", r.gene, r.marker),
        800.0,
        base_y + 985.0,
    );
    frag_card.width = 460.0;
    frag_card.height = 240.0;
    frag_card.color_tag = CardColor::Green;
    frag_card.body = format!(
        "- 上游同源臂 P1 (1F-2R): {} bp (二聚体 ΔG {:.2})\n- 下游同源臂 P2 (3F-4R): {} bp (二聚体 ΔG {:.2})\n- 基因内部验证 (5F-6R): {} bp (二聚体 ΔG {:.2})\n- 外侧验证 WT (7F-8R): {} bp\n- 外侧验证 KO (7F-8R): {} bp (WT/KO 差值 Δ = {:+} bp)\n- 筛选标记盒 {} 插入长度: {} bp (原基因 {} bp)",
        r.p1_len, r.het12, r.p2_len, r.het34, r.p56_len, r.het56,
        r.wt_len, r.ko_len, r.delta_len, r.marker, r.insert_len, r.gene_len
    );
    app.whiteboard.doc.cards.push(frag_card);

    app.whiteboard.doc.dirty = true;
    app.whiteboard.selected_card_id = Some(tgt_id);
    app.whiteboard.view_mode = WhiteboardViewMode::Canvas;
    app.active_tab = WorkspaceTab::Whiteboard;
    let msg = format!(
        "已将 {} 的敲除引物卡片连线图（含 4 组配对总结、引物总表与片段大小卡片）导出到「白板 (.md)」",
        r.gene
    );
    app.ko_state.show_toast(msg.clone(), false);
    app.set_status(msg, false);
}

fn export_mut_graph_to_whiteboard(app: &mut PrimerManApp, res: &MutResult, item_idx: usize) {
    let Some(it) = res.items.get(item_idx) else {
        return;
    };
    let base_y = if app.whiteboard.doc.cards.is_empty() {
        40.0_f32
    } else {
        app.whiteboard
            .doc
            .cards
            .iter()
            .map(|c| c.y + c.height)
            .fold(40.0_f32, f32::max)
            + 60.0
    };

    // Mutation & WT vs Mut DNA/Protein comparison note card
    let site_id = app.whiteboard.doc.alloc_card_id();
    let mut site_card = WhiteboardCard::new(
        site_id.clone(),
        CardKind::Note,
        format!("Point Mutation: {} {}", res.gene, it.mut_tag),
        380.0,
        base_y,
    );
    site_card.width = 480.0;
    site_card.height = 200.0;
    site_card.color_tag = CardColor::Red;
    let prop_note = it
        .seq_comparison
        .as_ref()
        .map(|cmp| format!("性质变化：{} → {}", cmp.wt_prop, cmp.mut_prop))
        .unwrap_or_default();
    site_card.body = format!(
        "Transcript: {} ({}:{}-{})\nDNA: {} (codon {}: {} → {})\nProtein: {} ({})\n{}\nOE-PCR: Left {} bp | Right {} bp | Full {} bp | Overlap {} bp",
        res.tx,
        res.chrom,
        res.start,
        res.end,
        it.mut_tag,
        it.aa.codon_pos,
        it.aa.wt_codon,
        it.aa.mut_codon,
        it.aa.label,
        it.aa.kind,
        prop_note,
        it.left_len.map(|v| v.to_string()).unwrap_or_else(|| "—".into()),
        it.right_len.map(|v| v.to_string()).unwrap_or_else(|| "—".into()),
        it.full_len.map(|v| v.to_string()).unwrap_or_else(|| "—".into()),
        it.pair.len,
    );
    app.whiteboard.doc.cards.push(site_card);

    let mut f7_id = None;
    if let Some(ref f7) = res.f7 {
        let id = app.whiteboard.doc.alloc_card_id();
        let mut c = WhiteboardCard::new(
            id.clone(),
            CardKind::Primer,
            format!("{}_{}", res.gene, f7.name),
            20.0,
            base_y + 235.0,
        );
        c.color_tag = CardColor::Blue;
        c.strand = Some(PrimerStrand::Sense);
        c.sequence = f7.seq.clone();
        c.annotation = CardAnnotation {
            purpose: "OE-PCR 外侧上游引物 (7F)".to_string(),
            annealing_temp: format!("{:.1} °C", f7.tm),
            mutation_note: it.mut_tag.clone(),
        };
        c.body = format!("Outer 7F | Tm {:.1}°C", f7.tm);
        app.whiteboard.doc.cards.push(c);
        f7_id = Some(id);
    }

    let mr_id = app.whiteboard.doc.alloc_card_id();
    let mut mr = WhiteboardCard::new(
        mr_id.clone(),
        CardKind::Primer,
        format!("{}_{}", res.gene, it.name_r),
        380.0,
        base_y + 235.0,
    );
    mr.color_tag = CardColor::Amber;
    mr.strand = Some(PrimerStrand::AntiSense);
    mr.sequence = it.pair.seq_r.clone();
    mr.annotation = CardAnnotation {
        purpose: "OE-PCR 左半段突变反向引物 (Mut-R)".to_string(),
        annealing_temp: it
            .ta_left
            .map(|v| format!("Ta {:.1} °C (WT Tm {:.1} °C)", v, it.pair.tm_wt_r))
            .unwrap_or_else(|| format!("WT Tm {:.1} °C", it.pair.tm_wt_r)),
        mutation_note: format!("{} ({})", it.mut_tag, it.aa.label),
    };
    mr.body = format!(
        "Mut-R ({} nt) | Marked: {} | GC {:.1}%",
        it.pair.len, it.pair.mark_r, it.pair.gc
    );
    app.whiteboard.doc.cards.push(mr);

    let mf_id = app.whiteboard.doc.alloc_card_id();
    let mut mf = WhiteboardCard::new(
        mf_id.clone(),
        CardKind::Primer,
        format!("{}_{}", res.gene, it.name_f),
        740.0,
        base_y + 235.0,
    );
    mf.color_tag = CardColor::Green;
    mf.strand = Some(PrimerStrand::Sense);
    mf.sequence = it.pair.seq_f.clone();
    mf.annotation = CardAnnotation {
        purpose: "OE-PCR 右半段突变正向引物 (Mut-F)".to_string(),
        annealing_temp: it
            .ta_right
            .map(|v| format!("Ta {:.1} °C (WT Tm {:.1} °C)", v, it.pair.tm_wt_f))
            .unwrap_or_else(|| format!("WT Tm {:.1} °C", it.pair.tm_wt_f)),
        mutation_note: format!("{} ({})", it.mut_tag, it.aa.label),
    };
    mf.body = format!(
        "Mut-F ({} nt) | Marked: {} | GC {:.1}%",
        it.pair.len, it.pair.mark_f, it.pair.gc
    );
    app.whiteboard.doc.cards.push(mf);

    let mut r8_id = None;
    if let Some(ref r8) = res.r8 {
        let id = app.whiteboard.doc.alloc_card_id();
        let mut c = WhiteboardCard::new(
            id.clone(),
            CardKind::Primer,
            format!("{}_{}", res.gene, r8.name),
            1100.0,
            base_y + 235.0,
        );
        c.color_tag = CardColor::Purple;
        c.strand = Some(PrimerStrand::AntiSense);
        c.sequence = r8.seq.clone();
        c.annotation = CardAnnotation {
            purpose: "OE-PCR 外侧下游引物 (8R)".to_string(),
            annealing_temp: format!("{:.1} °C", r8.tm),
            mutation_note: it.mut_tag.clone(),
        };
        c.body = format!("Outer 8R | Tm {:.1}°C", r8.tm);
        app.whiteboard.doc.cards.push(c);
        r8_id = Some(id);
    }

    // 4 Paired-Primer Summary Cards for Point Mutation
    let mut_pairs = mut_tab::compute_mut_pair_summaries(res, it);
    for (pi, ps) in mut_pairs.iter().enumerate() {
        let pid = app.whiteboard.doc.alloc_card_id();
        let px = 20.0 + (pi as f32) * 320.0;
        let mut pcard = WhiteboardCard::new(
            pid.clone(),
            CardKind::Note,
            ps.title.clone(),
            px,
            base_y + 495.0,
        );
        pcard.width = 300.0;
        pcard.height = 185.0;
        pcard.color_tag = match ps.node_id {
            "mut_pair_left" => CardColor::Green,
            "mut_pair_overlap" => CardColor::Red,
            "mut_pair_right" => CardColor::Blue,
            _ => CardColor::Purple,
        };
        let amp_line = match (ps.amplicon_bp, ps.is_overlap_len) {
            (Some(v), true) => format!("重叠区 {} nt", v),
            (Some(v), false) => format!("产物 {} bp", v),
            (None, _) => "产物长度待定".to_string(),
        };
        let ta_line = match (ps.suggested_ta, ps.is_overlap_len) {
            (Some(ta), true) => format!("全长 Tm {:.1}°C", ta),
            (Some(ta), false) => format!("建议 Ta {:.1}°C", ta),
            (None, _) => "Ta 待定".to_string(),
        };
        let tm_a_s = ps.tm_a.map(|v| format!("{:.1}°C", v)).unwrap_or_else(|| "—".into());
        let tm_b_s = ps.tm_b.map(|v| format!("{:.1}°C", v)).unwrap_or_else(|| "—".into());
        let dtm_s = ps.delta_tm.map(|v| format!("{:+.1}°C", v)).unwrap_or_else(|| "—".into());
        pcard.body = format!(
            "{} | {}\nTm: {} {} / {} {} (ΔTm {})\n{}\n{}",
            amp_line,
            ta_line,
            ps.slot_a,
            tm_a_s,
            ps.slot_b,
            tm_b_s,
            dtm_s,
            ps.detail_line_1,
            ps.detail_line_2
        );
        app.whiteboard.doc.cards.push(pcard);

        match ps.node_id {
            "mut_pair_left" => {
                if let Some(ref fid) = f7_id {
                    app.whiteboard.doc.add_edge(fid.clone(), pid.clone(), ps.slot_a.clone());
                }
                app.whiteboard.doc.add_edge(mr_id.clone(), pid.clone(), ps.slot_b.clone());
            }
            "mut_pair_overlap" => {
                app.whiteboard.doc.add_edge(mr_id.clone(), pid.clone(), ps.slot_a.clone());
                app.whiteboard.doc.add_edge(mf_id.clone(), pid.clone(), ps.slot_b.clone());
            }
            "mut_pair_right" => {
                app.whiteboard.doc.add_edge(mf_id.clone(), pid.clone(), ps.slot_a.clone());
                if let Some(ref rid) = r8_id {
                    app.whiteboard.doc.add_edge(rid.clone(), pid.clone(), ps.slot_b.clone());
                }
            }
            _ => {
                if let Some(ref fid) = f7_id {
                    app.whiteboard.doc.add_edge(fid.clone(), pid.clone(), ps.slot_a.clone());
                }
                if let Some(ref rid) = r8_id {
                    app.whiteboard.doc.add_edge(rid.clone(), pid.clone(), ps.slot_b.clone());
                }
            }
        }
    }

    if !res.mut_cds_all.is_empty() {
        let cds_id = app.whiteboard.doc.alloc_card_id();
        let mut cds_card = WhiteboardCard::new(
            cds_id.clone(),
            CardKind::Sequence,
            format!("{}_{}_Mut_CDS", res.gene, res.tx),
            380.0,
            base_y + 710.0,
        );
        cds_card.width = 480.0;
        cds_card.color_tag = CardColor::Green;
        cds_card.sequence = res.mut_cds_all.clone();
        cds_card.body = format!(
            "Mutated CDS ({} bp) | WT Protein: {} aa | Mut Protein: {} aa",
            res.mut_cds_all.len(),
            res.wt_protein.len(),
            res.mut_protein_all.len()
        );
        app.whiteboard.doc.cards.push(cds_card);
        app.whiteboard
            .doc
            .add_edge(site_id.clone(), cds_id, "Mut CDS".to_string());
    }

    if let Some(ref fid) = f7_id {
        let lbl = it
            .left_len
            .map(|v| format!("左半段 {} bp", v))
            .unwrap_or_else(|| "左半段".to_string());
        app.whiteboard.doc.add_edge(fid.clone(), mr_id.clone(), lbl);
    }
    app.whiteboard.doc.add_edge(
        mr_id.clone(),
        mf_id.clone(),
        format!("重叠 {} bp (Tm {:.1}°C)", it.pair.len, it.pair.tm_full),
    );
    if let Some(ref rid) = r8_id {
        let lbl = it
            .right_len
            .map(|v| format!("右半段 {} bp", v))
            .unwrap_or_else(|| "右半段".to_string());
        app.whiteboard.doc.add_edge(mf_id.clone(), rid.clone(), lbl);
    }
    if let (Some(fid), Some(rid)) = (f7_id, r8_id) {
        let lbl = it
            .full_len
            .map(|v| format!("OE-PCR 全长 {} bp", v))
            .unwrap_or_else(|| "OE-PCR 全长".to_string());
        app.whiteboard.doc.add_edge(fid, rid, lbl);
    }
    app.whiteboard
        .doc
        .add_edge(site_id.clone(), mr_id, "Mut-R".to_string());
    app.whiteboard
        .doc
        .add_edge(site_id.clone(), mf_id, "Mut-F".to_string());

    app.whiteboard.doc.dirty = true;
    app.whiteboard.selected_card_id = Some(site_id);
    app.whiteboard.view_mode = WhiteboardViewMode::Canvas;
    app.active_tab = WorkspaceTab::Whiteboard;
    let msg = format!(
        "已将 {} ({}) 的点突变引物卡片连线图（含 4 组配对总结）导出到「白板 (.md)」",
        res.gene, it.mut_tag
    );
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
            let db_primers = build_db_primer_options(app);
            let actions = app.ko_state.ko_tab.render(
                ctx,
                ui,
                &app.ko_state.markers,
                &samples,
                &db_primers,
                dark,
            );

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
                    KoAction::ZoomSvg { title, texture } => {
                        app.ko_state.zoom_modal = Some(ZoomModalState { title, texture });
                    }
                    KoAction::SelectCandidate {
                        gene_idx,
                        slot,
                        cand_idx,
                    } => {
                        let thermo = app.ko_state.thermo.clone();
                        let cfg = app.ko_state.cfg.clone();
                        let ds_opt = app
                            .ko_state
                            .registry
                            .write()
                            .ok()
                            .and_then(|mut g| g.active_dataset().ok().map(|(_, ds)| ds));
                        let mut updated_outcome = None;
                        let mut toast_msg = None;
                        if let Some(card) = app.ko_state.ko_tab.cards.get_mut(gene_idx) {
                            if let DesignOutcome::Ok(ref mut r) = card.outcome {
                                if let Some(chosen) = r
                                    .candidates
                                    .get(&slot)
                                    .and_then(|list| list.get(cand_idx))
                                    .cloned()
                                {
                                    let tm_val = chosen.tm;
                                    r.select_primer_slot(&slot, chosen, &thermo, &cfg);
                                    toast_msg = Some(format!(
                                        "已切换 {} 槽位 {} → 候选 #{} (Tm {:.1}°C)，产物与二聚体已重算",
                                        r.gene,
                                        slot,
                                        cand_idx + 1,
                                        tm_val
                                    ));
                                    card.refresh_from_outcome();
                                    card.rebuild_map_spec(ds_opt.as_deref());
                                    updated_outcome = Some(card.outcome.clone());
                                }
                            }
                        }
                        if let Some(out) = updated_outcome {
                            if let Some(ref mut list) = app.ko_state.last_ko {
                                if let Some(entry) = list.get_mut(gene_idx) {
                                    *entry = out;
                                }
                            }
                        }
                        if let Some(msg) = toast_msg {
                            app.ko_state.show_toast(msg.clone(), false);
                            app.set_status(msg, false);
                        }
                    }
                    KoAction::SelectDbPrimer {
                        gene_idx,
                        slot,
                        db_name,
                        db_seq,
                    } => {
                        let thermo = app.ko_state.thermo.clone();
                        let cfg = app.ko_state.cfg.clone();
                        let ds_opt = app
                            .ko_state
                            .registry
                            .write()
                            .ok()
                            .and_then(|mut g| g.active_dataset().ok().map(|(_, ds)| ds));
                        let mut updated_outcome = None;
                        let mut toast_msg = None;
                        if let Some(card) = app.ko_state.ko_tab.cards.get_mut(gene_idx) {
                            if let DesignOutcome::Ok(ref mut r) = card.outcome {
                                let chosen =
                                    primer_from_db_entry(&slot, &db_name, &db_seq, &thermo, r);
                                let tm_val = chosen.tm;
                                r.select_primer_slot(&slot, chosen, &thermo, &cfg);
                                toast_msg = Some(format!(
                                    "已从引物库替换 {} 槽位 {} ← {} (Tm {:.1}°C)",
                                    r.gene, slot, db_name, tm_val
                                ));
                                card.refresh_from_outcome();
                                card.rebuild_map_spec(ds_opt.as_deref());
                                updated_outcome = Some(card.outcome.clone());
                            }
                        }
                        if let Some(out) = updated_outcome {
                            if let Some(ref mut list) = app.ko_state.last_ko {
                                if let Some(entry) = list.get_mut(gene_idx) {
                                    *entry = out;
                                }
                            }
                        }
                        if let Some(msg) = toast_msg {
                            app.ko_state.show_toast(msg.clone(), false);
                            app.set_status(msg, false);
                        }
                    }
                    KoAction::AddCustomMarker {
                        id,
                        label,
                        tail_2r,
                        tail_3f,
                        insert_len,
                    } => {
                        let upsert_res = {
                            let cfg_mut = Arc::make_mut(&mut app.ko_state.cfg);
                            match cfg_mut.upsert_custom_marker(
                                &id,
                                &label,
                                &tail_2r,
                                &tail_3f,
                                Some(insert_len),
                            ) {
                                Ok(saved_id) => {
                                    let save_err = cfg_mut
                                        .save_markers_to_user_config()
                                        .err()
                                        .map(|e| e.to_string());
                                    Ok((saved_id, save_err))
                                }
                                Err(e) => Err(e.to_string()),
                            }
                        };
                        match upsert_res {
                            Ok((saved_id, save_err)) => {
                                app.ko_state.markers = app.ko_state.cfg.marker_list_json();
                                app.ko_state.ko_tab.selected_marker = saved_id.clone();
                                app.ko_state.ko_tab.custom_marker_modal.open = false;
                                app.ko_state.ko_tab.custom_marker_modal.error_msg.clear();
                                let msg = if let Some(err) = save_err {
                                    format!(
                                        "已注册自定义插入序列「{}」({} bp，本次会话有效；写入本地配置提示：{})",
                                        saved_id, insert_len, err
                                    )
                                } else {
                                    format!(
                                        "已添加并保存自定义插入序列「{}」({} bp)，已自动切换为当前上游序列",
                                        saved_id, insert_len
                                    )
                                };
                                app.ko_state.ko_tab.status = msg.clone();
                                app.ko_state.show_toast(msg.clone(), false);
                                app.set_status(msg, false);
                            }
                            Err(err) => {
                                app.ko_state.ko_tab.custom_marker_modal.error_msg = err.clone();
                                app.ko_state.show_toast(err, true);
                            }
                        }
                    }
                    KoAction::DeleteCustomMarker { id } => {
                        let remove_res = {
                            let cfg_mut = Arc::make_mut(&mut app.ko_state.cfg);
                            match cfg_mut.remove_custom_marker(&id) {
                                Ok(()) => {
                                    let save_err = cfg_mut
                                        .save_markers_to_user_config()
                                        .err()
                                        .map(|e| e.to_string());
                                    Ok(save_err)
                                }
                                Err(e) => Err(e.to_string()),
                            }
                        };
                        match remove_res {
                            Ok(save_err) => {
                                app.ko_state.markers = app.ko_state.cfg.marker_list_json();
                                if app.ko_state.ko_tab.selected_marker.eq_ignore_ascii_case(&id) {
                                    app.ko_state.ko_tab.selected_marker = "HTK".to_string();
                                }
                                let msg = if let Some(err) = save_err {
                                    format!(
                                        "已删除自定义插入序列「{}」（本次会话有效；写入本地配置提示：{}）",
                                        id, err
                                    )
                                } else {
                                    format!("已删除自定义插入序列「{}」", id)
                                };
                                app.ko_state.ko_tab.status = msg.clone();
                                app.ko_state.show_toast(msg.clone(), false);
                                app.set_status(msg, false);
                            }
                            Err(err) => {
                                app.ko_state.show_toast(err, true);
                            }
                        }
                    }
                    KoAction::ImportActiveSeqForMarker => {
                        if let Some(doc) = app.active_doc() {
                            let name = doc.name.clone();
                            let raw_seq = doc
                                .translated_dna
                                .clone()
                                .unwrap_or_else(|| doc.original_seq.clone());
                            app.ko_state
                                .ko_tab
                                .custom_marker_modal
                                .prefill_from_sequence(&name, &raw_seq);
                            let bp = app.ko_state.ko_tab.custom_marker_modal.cassette_seq.len();
                            let msg = format!(
                                "已从序列管理导入「{}」({} bp)，已自动推导 2R/3F 融合接头",
                                name, bp
                            );
                            app.ko_state.show_toast(msg.clone(), false);
                            app.set_status(msg, false);
                        } else {
                            let msg = "当前「序列管理」中没有打开的 DNA 序列，请先打开或直接粘贴插入序列"
                                .to_string();
                            app.ko_state.ko_tab.custom_marker_modal.error_msg = msg.clone();
                            app.ko_state.show_toast(msg, true);
                        }
                    }
                    KoAction::PrimerMenu(menu_act) => {
                        handle_primer_menu_action(app, ctx, menu_act);
                    }
                    KoAction::ExportGraphToWhiteboard { gene_idx } => {
                        let res_clone = app
                            .ko_state
                            .ko_tab
                            .cards
                            .get(gene_idx)
                            .and_then(|c| match &c.outcome {
                                DesignOutcome::Ok(r) => Some(r.clone()),
                                _ => None,
                            });
                        if let Some(r) = res_clone {
                            export_ko_graph_to_whiteboard(app, &r);
                        }
                    }
                    KoAction::ExportInteractiveMd { gene_idx } => {
                        let pair = app.ko_state.ko_tab.cards.get(gene_idx).and_then(|c| {
                            let cached = c.map_spec.as_ref().filter(|s| !s.ref_seq.is_empty()).cloned();
                            match &c.outcome {
                                DesignOutcome::Ok(r) => Some((r.clone(), cached)),
                                _ => None,
                            }
                        });
                        if let Some((r, cached)) = pair {
                            let spec = cached.unwrap_or_else(|| {
                                let ds_opt = app
                                    .ko_state
                                    .registry
                                    .write()
                                    .ok()
                                    .and_then(|mut g| g.active_dataset().ok().map(|(_, ds)| ds));
                                crate::model::primer_map::build_ko_primer_map(&r, ds_opt.as_deref())
                            });
                            app.whiteboard.open_interactive_md_doc(spec.to_markdown(), false);
                            app.active_tab = WorkspaceTab::Whiteboard;
                            app.ko_state.show_toast(
                                format!("已生成 {} 的可点击交互式 MD 图谱并打开白板", r.gene),
                                false,
                            );
                        }
                    }
                    KoAction::AppendInteractiveMd { gene_idx } => {
                        let pair = app.ko_state.ko_tab.cards.get(gene_idx).and_then(|c| {
                            let cached = c.map_spec.as_ref().filter(|s| !s.ref_seq.is_empty()).cloned();
                            match &c.outcome {
                                DesignOutcome::Ok(r) => Some((r.clone(), cached)),
                                _ => None,
                            }
                        });
                        if let Some((r, cached)) = pair {
                            let spec = cached.unwrap_or_else(|| {
                                let ds_opt = app
                                    .ko_state
                                    .registry
                                    .write()
                                    .ok()
                                    .and_then(|mut g| g.active_dataset().ok().map(|(_, ds)| ds));
                                crate::model::primer_map::build_ko_primer_map(&r, ds_opt.as_deref())
                            });
                            app.whiteboard.open_interactive_md_doc(spec.to_markdown(), true);
                            app.active_tab = WorkspaceTab::Whiteboard;
                            app.ko_state.show_toast(
                                format!("已将 {} 的交互式 MD 图谱追加到白板", r.gene),
                                false,
                            );
                        }
                    }
                    KoAction::SaveInteractiveMdFile { gene_idx } => {
                        let pair = app.ko_state.ko_tab.cards.get(gene_idx).and_then(|c| {
                            let cached = c.map_spec.as_ref().filter(|s| !s.ref_seq.is_empty()).cloned();
                            match &c.outcome {
                                DesignOutcome::Ok(r) => Some((r.clone(), cached)),
                                _ => None,
                            }
                        });
                        if let Some((r, cached)) = pair {
                            let spec = cached.unwrap_or_else(|| {
                                let ds_opt = app
                                    .ko_state
                                    .registry
                                    .write()
                                    .ok()
                                    .and_then(|mut g| g.active_dataset().ok().map(|(_, ds)| ds));
                                crate::model::primer_map::build_ko_primer_map(&r, ds_opt.as_deref())
                            });
                            app.ko_state.save_bytes_dialog(
                                ctx,
                                format!("{}_ko_primers.md", r.gene),
                                "Markdown 文档",
                                "md",
                                spec.to_markdown().into_bytes(),
                            );
                        }
                    }
                    KoAction::SendRawSeqToManager { name, desc, seq } => {
                        push_seq_to_manager(app, name, desc, seq);
                    }
                    KoAction::SendToGenomeBrowser { gene_idx } => {
                        let res_clone = app
                            .ko_state
                            .ko_tab
                            .cards
                            .get(gene_idx)
                            .and_then(|c| match &c.outcome {
                                DesignOutcome::Ok(r) => Some(r.clone()),
                                _ => None,
                            });
                        if let Some(r) = res_clone {
                            let prof_ds = app
                                .ko_state
                                .registry
                                .write()
                                .ok()
                                .and_then(|mut g| g.active_dataset().ok());
                            if let Some((prof, ds)) = prof_ds {
                                app.browser_state
                                    .ensure_genome_from_ko_dataset(&ds, &prof.name, &r.seqid);
                            }
                            let mut min_bp = r.start.max(1) as usize;
                            let mut max_bp = r.end.max(r.start).max(1) as usize;
                            let mut pfeats = Vec::new();
                            for slot in crate::ko::engine::PRIMER_ORDER {
                                if let Some(p) = r.primers.get(slot) {
                                    let s = p.g_start.max(1) as usize;
                                    let e = p.g_end.max(p.g_start).max(1) as usize;
                                    min_bp = min_bp.min(s);
                                    max_bp = max_bp.max(e);
                                    pfeats.push(crate::genome_browser::PrimerTrackFeature {
                                        name: format!("{}_{}", r.gene, slot),
                                        chrom: p.chrom.clone(),
                                        start: s,
                                        end: e,
                                        strand: if p.forward { '+' } else { '-' },
                                        seq_full: p.full_seq().to_string(),
                                        seq_core: p.seq.clone(),
                                        tail: p.tail.clone(),
                                        tm_c: p.tm,
                                        gc_pct: p.gc,
                                        group: format!("KO_{}", r.marker),
                                        note: p.zone.clone(),
                                    });
                                }
                            }
                            app.browser_state.push_primer_track(
                                format!("KO: {} ({})", r.gene, r.marker),
                                r.seqid.clone(),
                                pfeats,
                                min_bp.saturating_sub(300).max(1),
                                max_bp.saturating_add(300),
                            );
                            app.active_tab = WorkspaceTab::GenomeBrowser;
                            app.ko_state.show_toast(
                                format!("已将 {} 的 8 条敲除引物置入基因组浏览器", r.gene),
                                false,
                            );
                        }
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
            let db_primers = build_db_primer_options(app);
            let actions = app
                .ko_state
                .mut_tab
                .render(ctx, ui, first_sample, &db_primers, dark);

            for action in actions {
                match action {
                    MutAction::LoadTx(gid) => app.ko_state.spawn_load_mut_tx(ctx, gid),
                    MutAction::LoadTranscriptPreview { id, tx } => {
                        app.ko_state.spawn_load_mut_preview(ctx, id, tx);
                    }
                    MutAction::LoadActiveSeqAsTranscript => {
                        if let Some(doc) = app.active_doc() {
                            let name = doc.name.clone();
                            let raw_seq = doc
                                .translated_dna
                                .clone()
                                .unwrap_or_else(|| doc.original_seq.clone());
                            match app.ko_state.mut_tab.load_custom_cds_preview(name, &raw_seq) {
                                Ok(msg) => {
                                    app.ko_state.mut_tab.status = msg.clone();
                                    app.ko_state.show_toast(msg, false);
                                }
                                Err(err) => {
                                    app.ko_state.mut_tab.status = err.clone();
                                    app.ko_state.show_toast(err, true);
                                }
                            }
                        } else {
                            let msg = "当前「序列管理」中没有打开的 DNA 序列，请先打开或直接粘贴 CDS 序列".to_string();
                            app.ko_state.mut_tab.status = msg.clone();
                            app.ko_state.show_toast(msg, true);
                        }
                    }
                    MutAction::RunMutate { gid, muts, tx } => {
                        let prefs = app.prefs.clone();
                        app.ko_state.spawn_mutate(ctx, gid, muts, tx, prefs);
                    }
                    MutAction::RunMutateCustomCds {
                        name,
                        tx,
                        cds,
                        muts,
                    } => {
                        let prefs = app.prefs.clone();
                        app.ko_state
                            .spawn_mutate_custom_cds(ctx, name, tx, cds, muts, prefs);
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
                    MutAction::SendMutCdsToManager { name, seq, desc } => {
                        push_seq_to_manager(app, name, desc, seq);
                    }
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
                    MutAction::ZoomSvg { title, texture } => {
                        app.ko_state.zoom_modal = Some(ZoomModalState { title, texture });
                    }
                    MutAction::SelectCandidatePair { item_idx, cand_idx } => {
                        let mut updated = None;
                        let mut msg = None;
                        if let Some(ref mut card) = app.ko_state.mut_tab.card {
                            card.result.select_candidate_pair(item_idx, cand_idx);
                            card.refresh_svg_texture();
                            if let Some(it) = card.result.items.get(item_idx) {
                                msg = Some(format!(
                                    "已切换 {} 重叠引物对 → 候选 #{} ({} nt, 全长 Tm {:.1}°C)",
                                    it.mut_tag,
                                    cand_idx + 1,
                                    it.pair.len,
                                    it.pair.tm_full
                                ));
                            }
                            updated = Some(card.result.clone());
                        }
                        if let Some(res) = updated {
                            app.ko_state.last_mut = Some(res);
                        }
                        if let Some(m) = msg {
                            app.ko_state.show_toast(m.clone(), false);
                            app.set_status(m, false);
                        }
                    }
                    MutAction::SelectDbOuter {
                        is_7f,
                        name,
                        seq,
                        tm,
                    } => {
                        let slot_lbl = if is_7f { "7F" } else { "8R" };
                        let mut updated = None;
                        if let Some(ref mut card) = app.ko_state.mut_tab.card {
                            card.result
                                .set_custom_outer_primer(is_7f, name.clone(), seq, tm);
                            card.refresh_svg_texture();
                            updated = Some(card.result.clone());
                        }
                        if let Some(res) = updated {
                            app.ko_state.last_mut = Some(res);
                        }
                        let msg = format!(
                            "已从引物库替换外侧引物 {} ← {} (Tm {:.1}°C)，Ta/ΔTm 已重算",
                            slot_lbl, name, tm
                        );
                        app.ko_state.show_toast(msg.clone(), false);
                        app.set_status(msg, false);
                    }
                    MutAction::PrimerMenu(menu_act) => {
                        handle_primer_menu_action(app, ctx, menu_act);
                    }
                    MutAction::ExportGraphToWhiteboard { item_idx } => {
                        let res_clone = app
                            .ko_state
                            .mut_tab
                            .card
                            .as_ref()
                            .map(|c| c.result.clone());
                        if let Some(res) = res_clone {
                            export_mut_graph_to_whiteboard(app, &res, item_idx);
                        }
                    }
                    MutAction::ExportInteractiveMd { item_idx } => {
                        let res_clone = app
                            .ko_state
                            .mut_tab
                            .card
                            .as_ref()
                            .map(|c| c.result.clone());
                        if let Some(res) = res_clone {
                            let ds_opt = app
                                .ko_state
                                .registry
                                .write()
                                .ok()
                                .and_then(|mut g| g.active_dataset().ok().map(|(_, ds)| ds));
                            if let Some(spec) =
                                crate::model::primer_map::build_mut_primer_map(&res, item_idx, ds_opt.as_deref())
                            {
                                app.whiteboard.open_interactive_md_doc(spec.to_markdown(), false);
                                app.active_tab = WorkspaceTab::Whiteboard;
                                app.ko_state.show_toast(
                                    format!("已生成 {} 点突变交互式 MD 图谱并打开白板", res.gene),
                                    false,
                                );
                            }
                        }
                    }
                    MutAction::SendToGenomeBrowser { item_idx } => {
                        let res_clone = app
                            .ko_state
                            .mut_tab
                            .card
                            .as_ref()
                            .map(|c| c.result.clone());
                        if let Some(res) = res_clone {
                            if let Some(item) = res.items.get(item_idx) {
                                let prof_ds = app
                                    .ko_state
                                    .registry
                                    .write()
                                    .ok()
                                    .and_then(|mut g| g.active_dataset().ok());
                                if let Some((prof, ds)) = prof_ds {
                                    app.browser_state
                                        .ensure_genome_from_ko_dataset(&ds, &prof.name, &res.chrom);
                                }
                                let mut pfeats = Vec::new();
                                let mut min_bp = res.start.max(1) as usize;
                                let mut max_bp = res.end.max(res.start).max(1) as usize;
                                let f7 = item.f7.as_ref().or(res.f7.as_ref());
                                let r8 = item.r8.as_ref().or(res.r8.as_ref());
                                if let Some(p) = f7 {
                                    min_bp = min_bp.min(p.g_start.max(1) as usize);
                                    max_bp = max_bp.max(p.g_end.max(1) as usize);
                                    pfeats.push(crate::genome_browser::PrimerTrackFeature {
                                        name: p.name.clone(),
                                        chrom: res.chrom.clone(),
                                        start: p.g_start.max(1) as usize,
                                        end: p.g_end.max(p.g_start).max(1) as usize,
                                        strand: '+',
                                        seq_full: p.seq.clone(),
                                        seq_core: p.seq.clone(),
                                        tail: None,
                                        tm_c: p.tm,
                                        gc_pct: crate::model::iupac::gc_percent(&p.seq),
                                        group: "MUT_Outer".to_string(),
                                        note: "Outer 7F".to_string(),
                                    });
                                }
                                pfeats.push(crate::genome_browser::PrimerTrackFeature {
                                    name: item.name_f.clone(),
                                    chrom: res.chrom.clone(),
                                    start: item.pair.g_start.max(1) as usize,
                                    end: item.pair.g_end.max(item.pair.g_start).max(1) as usize,
                                    strand: '+',
                                    seq_full: item.pair.seq_f.clone(),
                                    seq_core: item.pair.seq_f.clone(),
                                    tail: None,
                                    tm_c: item.pair.tm_wt_f,
                                    gc_pct: item.pair.gc,
                                    group: "MUT".to_string(),
                                    note: item.mut_tag.clone(),
                                });
                                pfeats.push(crate::genome_browser::PrimerTrackFeature {
                                    name: item.name_r.clone(),
                                    chrom: res.chrom.clone(),
                                    start: item.pair.g_start.max(1) as usize,
                                    end: item.pair.g_end.max(item.pair.g_start).max(1) as usize,
                                    strand: '-',
                                    seq_full: item.pair.seq_r.clone(),
                                    seq_core: item.pair.seq_r.clone(),
                                    tail: None,
                                    tm_c: item.pair.tm_wt_r,
                                    gc_pct: crate::model::iupac::gc_percent(&item.pair.seq_r),
                                    group: "MUT".to_string(),
                                    note: item.mut_tag.clone(),
                                });
                                if let Some(p) = r8 {
                                    min_bp = min_bp.min(p.g_start.max(1) as usize);
                                    max_bp = max_bp.max(p.g_end.max(1) as usize);
                                    pfeats.push(crate::genome_browser::PrimerTrackFeature {
                                        name: p.name.clone(),
                                        chrom: res.chrom.clone(),
                                        start: p.g_start.max(1) as usize,
                                        end: p.g_end.max(p.g_start).max(1) as usize,
                                        strand: '-',
                                        seq_full: p.seq.clone(),
                                        seq_core: p.seq.clone(),
                                        tail: None,
                                        tm_c: p.tm,
                                        gc_pct: crate::model::iupac::gc_percent(&p.seq),
                                        group: "MUT_Outer".to_string(),
                                        note: "Outer 8R".to_string(),
                                    });
                                }
                                app.browser_state.push_primer_track(
                                    format!("MUT: {} {}", res.gene, item.mut_tag),
                                    res.chrom.clone(),
                                    pfeats,
                                    min_bp.saturating_sub(250).max(1),
                                    max_bp.saturating_add(250),
                                );
                                app.active_tab = WorkspaceTab::GenomeBrowser;
                                app.ko_state.show_toast(
                                    format!("已将 {} {} 点突变引物置入基因组浏览器", res.gene, item.mut_tag),
                                    false,
                                );
                            }
                        }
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
