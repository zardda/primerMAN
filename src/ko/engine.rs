use crate::ko::config::{Config, NEIGHBOR_WARN, VERSION, WHEATSCAB_URL};
use crate::ko::genome::{Gene, GenomeDataset, LncInfo, NeighborGene, PolyInfo};
use crate::ko::registry::GenomeProfile;
use crate::ko::thermo::{rc, rc_bytes, ThermoCalc};
use anyhow::Result;
use chrono::Local;
use indexmap::IndexMap;
use serde::{Deserialize, Serialize};
use std::collections::HashSet;
use std::fmt;

pub const PRIMER_ORDER: [&str; 8] = ["1F", "2R", "3F", "4R", "5F", "6R", "7F", "8R"];
pub const ROW_COLS: [&str; 17] = [
    "引物",
    "序列",
    "基因特异区",
    "接头",
    "标记盒",
    "长度",
    "方向",
    "染色体",
    "起始",
    "终止",
    "Tm",
    "GC",
    "发夹",
    "自二聚",
    "命中",
    "UTR",
    "跨基因",
];
pub const PROD_COLS: [&str; 2] = ["片段/产物", "长度(bp)"];

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Primer {
    pub seq: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub seq_full: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tail: Option<String>,
    pub p5: i64,
    pub p0: i64,
    pub p1: i64,
    #[serde(rename = "L")]
    pub len: usize,
    pub forward: bool,
    pub gc: f64,
    pub tm: f64,
    pub hp: f64,
    pub hd: f64,
    pub sc: f64,
    pub upen: f64,
    pub zone: String,
    pub chrom: String,
    pub g_start: i64,
    pub g_end: i64,
    pub spec: Option<usize>,
    pub utr: bool,
    pub adj_utr_bp: i64,
    pub adj_utr_depth: i64,
    pub adj_utr_len: i64,
    pub other_gene: Option<String>,
    pub other_kind: String,
    pub other_bp: i64,
    pub other_non_utr_bp: i64,
}

impl Primer {
    pub fn full_seq(&self) -> &str {
        self.seq_full.as_deref().unwrap_or(&self.seq)
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CrossDimer {
    pub a: String,
    pub b: String,
    pub dg: f64,
    pub td: f64,
    pub run3: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TailStats {
    #[serde(rename = "dTm_2R")]
    pub dtm_2r: f64,
    #[serde(rename = "dTm_3F")]
    pub dtm_3f: f64,
    #[serde(rename = "hp_2R")]
    pub hp_2r: f64,
    #[serde(rename = "hp_3F")]
    pub hp_3f: f64,
    #[serde(rename = "hd_2R")]
    pub hd_2r: f64,
    #[serde(rename = "hd_3F")]
    pub hd_3f: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OverlapFail {
    pub gene: String,
    pub ov_bp: i64,
    pub start: i64,
    pub end: i64,
    pub strand: String,
    pub is_lnc: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FailInfo {
    pub stage: String,
    pub side: Option<String>,
    pub nearest_free: Option<i64>,
    pub diag: String,
    pub margin_limit: usize,
    pub inside_max: usize,
    pub overlaps: Vec<OverlapFail>,
    pub lnc_blockers: Vec<String>,
    pub blocked_span: Option<[i64; 2]>,
}

impl FailInfo {
    pub fn simple(stage: &str) -> Self {
        Self {
            stage: stage.to_string(),
            side: None,
            nearest_free: None,
            diag: String::new(),
            margin_limit: 0,
            inside_max: 0,
            overlaps: Vec::new(),
            lnc_blockers: Vec::new(),
            blocked_span: None,
        }
    }
}

#[derive(Debug, Clone)]
pub struct DesignError {
    pub message: String,
    pub info: FailInfo,
}

impl fmt::Display for DesignError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.message)
    }
}

impl std::error::Error for DesignError {}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerRow {
    pub name: String,
    pub seq_full: String,
    pub seq_specific: String,
    pub tail_label: String,
    pub marker: String,
    pub len: usize,
    pub strand: String,
    pub chrom: String,
    pub g_start: i64,
    pub g_end: i64,
    pub tm: f64,
    pub gc: f64,
    pub hp: f64,
    pub hd: f64,
    pub spec: String,
    pub utr: String,
    pub cross_gene: String,
}

impl PrimerRow {
    pub fn as_cells(&self) -> Vec<String> {
        vec![
            self.name.clone(),
            self.seq_full.clone(),
            self.seq_specific.clone(),
            self.tail_label.clone(),
            self.marker.clone(),
            self.len.to_string(),
            self.strand.clone(),
            self.chrom.clone(),
            self.g_start.to_string(),
            self.g_end.to_string(),
            format!("{:.1}", self.tm),
            format!("{:.1}", self.gc),
            format!("{:.2}", self.hp),
            format!("{:.2}", self.hd),
            self.spec.clone(),
            self.utr.clone(),
            self.cross_gene.clone(),
        ]
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DesignResult {
    pub gene: String,
    pub seqid: String,
    pub start: i64,
    pub end: i64,
    pub strand: String,
    pub gene_len: i64,
    pub marker: String,
    pub primers: IndexMap<String, Primer>,
    pub margin2_tier: usize,
    pub margin3_tier: usize,
    pub p1_len: i64,
    pub p2_len: i64,
    pub p56_len: i64,
    pub p78_len: i64,
    pub het12: f64,
    pub het34: f64,
    pub het56: f64,
    pub tails: (String, String),
    pub tail: TailStats,
    pub cross: Vec<CrossDimer>,
    pub margin_2r: i64,
    pub margin_3f: i64,
    pub keep_2r: i64,
    pub keep_3f: i64,
    pub wt_len: i64,
    pub ko_len: i64,
    pub delta_len: i64,
    pub neighbors: Vec<NeighborGene>,
    pub poly_info: PolyInfo,
    pub lnc_info: Option<LncInfo>,
    pub ignored_tx: Vec<String>,
    pub unknown_ignore: Vec<String>,
    pub warnings: Vec<String>,
    pub rows: Vec<PrimerRow>,
    #[serde(default)]
    pub candidates: IndexMap<String, Vec<Primer>>,
    #[serde(default)]
    pub insert_len: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FailedDesign {
    pub gene: String,
    pub miss: bool,
    pub error: String,
    pub seqid: String,
    pub start: i64,
    pub end: i64,
    pub strand: String,
    pub gene_len: i64,
    pub marker: String,
    pub neighbors: Vec<NeighborGene>,
    pub poly_info: Option<PolyInfo>,
    pub lnc_info: Option<LncInfo>,
    pub ignored_tx: Vec<String>,
    pub unknown_ignore: Vec<String>,
    pub fail_info: Option<FailInfo>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum DesignOutcome {
    Ok(DesignResult),
    Failed(FailedDesign),
}

impl DesignOutcome {
    pub fn gene(&self) -> &str {
        match self {
            Self::Ok(r) => &r.gene,
            Self::Failed(f) => &f.gene,
        }
    }

    pub fn is_ok(&self) -> bool {
        matches!(self, Self::Ok(_))
    }

    pub fn as_ok(&self) -> Option<&DesignResult> {
        match self {
            Self::Ok(r) => Some(r),
            Self::Failed(_) => None,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MetaInfo {
    pub version: String,
    pub backend: String,
    pub source: String,
    pub backend_ver: String,
    pub warn: String,
    pub wheatscab_url: String,
    pub rules: String,
    pub date: String,
    pub genome: String,
    pub genome_id: String,
}

pub fn round_n(v: f64, digits: i32) -> f64 {
    let f = 10_f64.powi(digits);
    (v * f).round() / f
}

pub fn oriented(
    seqs: &std::collections::HashMap<String, Vec<u8>>,
    g: &Gene,
    up: i64,
    dn: i64,
) -> (Vec<u8>, i64, i64, i64, i64) {
    let ch = &seqs[&g.seqid];
    let ch_len = ch.len() as i64;
    let s = g.start;
    let e = g.end;
    let a = (s - 1 - up).max(0);
    let b = (e + dn).min(ch_len);
    let raw = &ch[a as usize..b as usize];
    if g.strand == '-' {
        let sub = rc_bytes(raw);
        let gstart = b - e;
        let gend = b - s + 1;
        (sub, gstart, gend, a, b)
    } else {
        let gstart = s - 1 - a;
        let gend = e - a;
        (raw.to_vec(), gstart, gend, a, b)
    }
}

#[inline]
pub fn gpos(p: i64, a: i64, b: i64, strand: char) -> i64 {
    if strand == '+' {
        a + 1 + p
    } else {
        b - p
    }
}

pub fn poly_ok(s: &[u8], cfg: &Config) -> bool {
    let poly = cfg.poly;
    if poly > 0 && s.len() >= poly {
        let mut run = 1usize;
        for i in 1..s.len() {
            if s[i] == s[i - 1] && matches!(s[i], b'A' | b'T' | b'G' | b'C') {
                run += 1;
                if run >= poly {
                    return false;
                }
            } else {
                run = 1;
            }
        }
    }
    let n = s.len();
    for u in 1..=3usize {
        if n >= u && n % u == 0 {
            let unit = &s[..u];
            if s.chunks(u).all(|c| c == unit) {
                return false;
            }
        }
    }
    true
}

fn has_triple_repeat(s: &[u8]) -> bool {
    s.windows(3).any(|w| w[0] == w[1] && w[1] == w[2])
}

fn gc_percent(s: &[u8]) -> f64 {
    if s.is_empty() {
        return 0.0;
    }
    let gc = s.iter().filter(|&&b| b == b'G' || b == b'C').count();
    100.0 * (gc as f64) / (s.len() as f64)
}

fn mk5(seq: &[u8], p5: i64, l: usize, forward: bool, thermo: &ThermoCalc) -> Option<Primer> {
    let seq_len = seq.len() as i64;
    let (p0, s_bytes) = if forward {
        let p0 = p5;
        if p0 < 0 || p0 + l as i64 > seq_len {
            return None;
        }
        (p0, seq[p0 as usize..(p0 + l as i64) as usize].to_vec())
    } else {
        let p0 = p5 - l as i64 + 1;
        if p0 < 0 || p5 + 1 > seq_len {
            return None;
        }
        let site = &seq[p0 as usize..(p5 + 1) as usize];
        (p0, rc_bytes(site))
    };
    if s_bytes.contains(&b'N') {
        return None;
    }
    let gc = gc_percent(&s_bytes);
    let s = String::from_utf8(s_bytes).ok()?;
    let tm = thermo.tm(&s);
    Some(Primer {
        seq: s,
        seq_full: None,
        tail: None,
        p5,
        p0,
        p1: p0 + l as i64 - 1,
        len: l,
        forward,
        gc,
        tm,
        hp: 0.0,
        hd: 0.0,
        sc: 0.0,
        upen: 0.0,
        zone: String::new(),
        chrom: String::new(),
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
    })
}

fn cheap_score(c: &Primer, cfg: &Config) -> f64 {
    let s = c.seq.as_bytes();
    let mut p = (c.tm - cfg.tm_target).abs() * cfg.w_tm
        + (c.gc - cfg.gc_target).abs() * cfg.w_gc
        + c.upen;
    if let Some(&last) = s.last() {
        if last == b'G' || last == b'C' {
            p += cfg.p_end_gc;
        }
    }
    let tail_start = s.len().saturating_sub(5);
    let tail_gc = s[tail_start..]
        .iter()
        .filter(|&&b| b == b'G' || b == b'C')
        .count();
    if tail_gc >= 4 {
        p += cfg.p_end_gc * 2.0;
    }
    if has_triple_repeat(s) {
        p += 1.0;
    }
    p
}

fn one_score(c: &Primer, cfg: &Config) -> f64 {
    let mut p = cheap_score(c, cfg);
    p += (-c.hp - 1.0).max(0.0) * cfg.w_hairpin;
    p += (-c.hd - 2.0).max(0.0) * cfg.w_homodimer;
    p
}

pub fn three_prime_run(a: &str, b: &str) -> usize {
    let ab = a.as_bytes();
    let bb = b.as_bytes();
    let m = ab.len().min(bb.len());
    for k in (2..=m).rev() {
        let a_tail = &ab[ab.len() - k..];
        let b_rc = rc_bytes(&bb[bb.len() - k..]);
        if a_tail == b_rc.as_slice() {
            return k;
        }
    }
    0
}

#[inline]
fn amp(a: &Primer, b: &Primer) -> i64 {
    b.p0 - a.p0 + 1
}

fn pair_penalty(a: &Primer, b: &Primer, thermo: &ThermoCalc) -> (f64, f64) {
    let mut pen = a.sc + b.sc;
    let h = thermo.dhetero(&a.seq, &b.seq);
    pen += 2.5 * (-h - 4.0).max(0.0);
    if three_prime_run(&a.seq, &b.seq) >= 4 {
        pen += 30.0;
    }
    (pen, h)
}

fn pool<F>(
    seq: &[u8],
    p5_lo: i64,
    p5_hi: i64,
    forward: bool,
    cfg: &Config,
    thermo: &ThermoCalc,
    keep: Option<usize>,
    check: &F,
) -> Vec<Primer>
where
    F: Fn(i64, i64) -> (bool, f64, String),
{
    let mut out = Vec::new();
    let lo = 0i64.max(p5_lo);
    let hi = (seq.len() as i64 - 1).min(p5_hi);
    if hi < lo {
        return out;
    }
    for l in cfg.len[0]..=cfg.len[1] {
        for p5 in lo..=hi {
            let Some(mut c) = mk5(seq, p5, l, forward, thermo) else {
                continue;
            };
            if c.gc < cfg.gc[0] || c.gc > cfg.gc[1] {
                continue;
            }
            if c.tm < cfg.tm[0] || c.tm > cfg.tm[1] {
                continue;
            }
            if !poly_ok(c.seq.as_bytes(), cfg) {
                continue;
            }
            let (rej, pen, info) = check(c.p0, c.p1);
            if rej {
                continue;
            }
            c.upen = pen;
            c.zone = info;
            c.sc = cheap_score(&c, cfg);
            out.push(c);
        }
    }
    out.sort_by(|a, b| a.sc.total_cmp(&b.sc));
    if let Some(k) = keep {
        out.truncate(k * cfg.pool_mult);
    }
    for c in &mut out {
        c.hp = thermo.dhairpin(&c.seq);
        c.hd = thermo.dhomodim(&c.seq);
        c.sc = one_score(c, cfg);
    }
    out.sort_by(|a, b| a.sc.total_cmp(&b.sc));
    if let Some(k) = keep {
        out.truncate(k);
    }
    out
}

fn pick_specific(cands: &[Primer], ds: &GenomeDataset, cfg: &Config) -> (Option<Primer>, usize) {
    if cands.is_empty() {
        return (None, 99);
    }
    let mut best: Option<Primer> = None;
    let mut bestn = 99usize;
    let limit = cfg.spec_tries.min(cands.len());
    for c in &cands[..limit] {
        let n = ds.spec_count(&c.seq);
        let mut cc = c.clone();
        cc.spec = Some(n);
        if n < bestn {
            bestn = n;
            best = Some(cc);
        }
        if n <= 1 {
            break;
        }
    }
    (best, bestn)
}

pub fn design_gene(
    ds: &GenomeDataset,
    g: &Gene,
    cfg: &Config,
    thermo: &ThermoCalc,
    gid: &str,
    marker: Option<&str>,
    ignore_tx: &HashSet<String>,
) -> std::result::Result<DesignResult, DesignError> {
    let marker = marker
        .filter(|s| !s.is_empty())
        .unwrap_or(&cfg.marker)
        .to_string();
    let (tail_2r, tail_3f) = cfg.marker_tails(&marker).map_err(|e| DesignError {
        message: e.to_string(),
        info: FailInfo::simple("marker"),
    })?;

    let (seq, gstart, gend, a, b) = oriented(&ds.seqs, g, 4000, 4000);
    let strand = g.strand;
    let n = gend - gstart;
    let chrom = g.seqid.clone();

    let utr_penalty = |utr_bp: i64, utr_depth: i64, l: usize| -> f64 {
        let frac = (utr_bp as f64) / (l.max(1) as f64);
        (cfg.p_utr + cfg.p_utr_frac * frac + cfg.p_utr_depth * (utr_depth as f64))
            .min(cfg.p_utr_cap)
    };

    let check_span = |l: i64, r: i64, strict: bool, side: Option<&str>| -> (bool, f64, String) {
        let g1 = gpos(l, a, b, strand);
        let g2 = gpos(r, a, b, strand);
        let (s, e) = if g1 <= g2 { (g1, g2) } else { (g2, g1) };
        let span_len = (e - s + 1).max(1) as usize;
        let ovs = ds.adj_overlaps(&chrom, s, e, gid, ignore_tx);
        let mut adj_pen = 0.0f64;
        let mut zone_tag = String::new();
        if !ovs.is_empty() {
            if strict && ovs.iter().any(|o| o.non_utr_bp > 0) {
                return (true, 0.0, String::new());
            }
            let top = &ovs[0];
            for o in &ovs {
                if o.non_utr_bp > 0 {
                    let frac = (o.non_utr_bp as f64) / (span_len as f64);
                    adj_pen += cfg.p_other * (0.5 + 0.5 * frac);
                } else if o.utr_bp > 0 {
                    adj_pen += utr_penalty(o.utr_bp, o.utr_depth, span_len);
                }
            }
            if top.non_utr_bp > 0 {
                zone_tag = format!("gene:{}:{}", top.gene, top.kind);
            } else {
                zone_tag = format!("UTR:{}:{}:{}", top.gene, top.utr_bp, top.utr_depth);
            }
        }
        if strict {
            if let Some(side_s) = side {
                let d = if side_s == "up" {
                    if strand == '+' {
                        g.start - e
                    } else {
                        s - g.end
                    }
                } else if strand == '+' {
                    s - g.end
                } else {
                    g.start - e
                };
                if d >= 0 {
                    return (false, adj_pen, zone_tag);
                }
                let depth = -d;
                let z = ds.self_zone(g, s, e);
                if z == "intron" {
                    return (true, 0.0, String::new());
                }
                let tag = if zone_tag.is_empty() {
                    format!("keep{}", depth)
                } else {
                    zone_tag
                };
                return (false, adj_pen + cfg.p_inside * (depth as f64), tag);
            }
        }
        (false, adj_pen, zone_tag)
    };

    let check_soft = |l: i64, r: i64| check_span(l, r, false, None);
    let check_up = |l: i64, r: i64| check_span(l, r, true, Some("up"));
    let check_dn = |l: i64, r: i64| check_span(l, r, true, Some("dn"));

    let margin_limit = *cfg.margin_tiers.last().unwrap_or(&1000);

    let nearest_free_far = |side: &str| -> Option<i64> {
        let (seq2, gs2, ge2, a2, b2) = oriented(&ds.seqs, g, 15000, 15000);
        let lim = margin_limit as i64 + 4;
        let l = 21i64;
        let step = 4i64;
        if side == "up" {
            let mut p5 = gs2 - lim;
            while p5 > 0 {
                let p0 = p5 - l + 1;
                if p0 >= 0 {
                    let x = gpos(p0, a2, b2, strand);
                    let y = gpos(p5, a2, b2, strand);
                    let (s2, e2) = (x.min(y), x.max(y));
                    if !ds
                        .adj_overlaps(&chrom, s2, e2, gid, ignore_tx)
                        .iter()
                        .any(|o| o.non_utr_bp > 0)
                    {
                        return Some(gs2 - p5);
                    }
                }
                p5 -= step;
            }
        } else {
            let mut p5 = ge2 + lim;
            while p5 < seq2.len() as i64 - 1 {
                let q1 = p5 + l - 1;
                if q1 < seq2.len() as i64 {
                    let x = gpos(p5, a2, b2, strand);
                    let y = gpos(q1, a2, b2, strand);
                    let (s2, e2) = (x.min(y), x.max(y));
                    if !ds
                        .adj_overlaps(&chrom, s2, e2, gid, ignore_tx)
                        .iter()
                        .any(|o| o.non_utr_bp > 0)
                    {
                        return Some(p5 - ge2);
                    }
                }
                p5 += step;
            }
        }
        None
    };

    let diagnose_pool = |p5_lo: i64, p5_hi: i64, forward: bool, check: &dyn Fn(i64, i64) -> (bool, f64, String)| -> String {
        if p5_hi < 0 || p5_lo >= seq.len() as i64 {
            return "窗口超出染色体末端边界".to_string();
        }
        let lo = 0i64.max(p5_lo);
        let hi = (seq.len() as i64 - 1).min(p5_hi);
        if hi < lo {
            return "窗口无效或被邻基因挤空".to_string();
        }
        let sub = &seq[lo as usize..=hi as usize];
        let n_cnt = sub.iter().filter(|&&x| x == b'N').count();
        let gc_cnt = sub.iter().filter(|&&x| x == b'G' || x == b'C').count();
        let n_frac = 100.0 * (n_cnt as f64) / (sub.len().max(1) as f64);
        let gc_all = 100.0 * (gc_cnt as f64) / ((sub.len().saturating_sub(n_cnt)).max(1) as f64);

        let mut total = 0usize;
        let mut gc_rej = 0usize;
        let mut tm_rej = 0usize;
        let mut poly_rej = 0usize;
        let mut adj_rej = 0usize;
        for l in cfg.len[0]..=cfg.len[1] {
            for p5 in lo..=hi {
                let Some(c) = mk5(&seq, p5, l, forward, thermo) else {
                    continue;
                };
                total += 1;
                if c.gc < cfg.gc[0] || c.gc > cfg.gc[1] {
                    gc_rej += 1;
                    continue;
                }
                if c.tm < cfg.tm[0] || c.tm > cfg.tm[1] {
                    tm_rej += 1;
                    continue;
                }
                if !poly_ok(c.seq.as_bytes(), cfg) {
                    poly_rej += 1;
                    continue;
                }
                if check(c.p0, c.p1).0 {
                    adj_rej += 1;
                }
            }
        }
        if total == 0 {
            return if n_frac >= 50.0 {
                format!("窗口内含 {:.0}% N 缺口", n_frac)
            } else {
                format!("窗口有效序列过短或含 N（N 占 {:.0}%）", n_frac)
            };
        }
        let counts = [
            ("gc", gc_rej),
            ("tm", tm_rej),
            ("poly", poly_rej),
            ("adj", adj_rej),
        ];
        let (dom_k, dom_v) = counts.into_iter().max_by_key(|x| x.1).unwrap();
        if (dom_v as f64) < (total as f64) * 0.5 {
            return format!(
                "多种约束叠加淘汰（GC {} / Tm {} / 连续碱基 {} / 邻基因 {}）",
                gc_rej, tm_rej, poly_rej, adj_rej
            );
        }
        match dom_k {
            "gc" => {
                let dir_s = if gc_all < cfg.gc[0] {
                    "过低"
                } else {
                    "过高"
                };
                format!(
                    "窗口 GC {:.1}%（{}，要求 {:.0}–{:.0}%；{}/{} 候选因此淘汰）",
                    gc_all, dir_s, cfg.gc[0], cfg.gc[1], dom_v, total
                )
            }
            "tm" => format!(
                "Tm 超出 {:.0}–{:.0}℃（{}/{} 候选因此淘汰）",
                cfg.tm[0], cfg.tm[1], dom_v, total
            ),
            "poly" => format!("低复杂度/连续同碱基过多（{}/{} 候选因此淘汰）", dom_v, total),
            "adj" => format!("均被邻基因非 UTR 主体占满（{}/{} 候选因此淘汰）", dom_v, total),
            _ => "窗口内无满足约束的候选".to_string(),
        }
    };

    let collect_fail_info = |stage: &str, side: Option<&str>, nearest: Option<i64>, diag: String| -> FailInfo {
        let mut ov_list = Vec::new();
        let mut lnc_blockers_set = HashSet::new();
        let mut seen = HashSet::new();
        let mm = margin_limit as i64;
        for entry in ds.hits_gene(&chrom, g.start - mm, g.end + mm, Some(gid)) {
            let z = &entry.2;
            if !seen.insert(z.as_str()) {
                continue;
            }
            let Some(eff) = ds.effective_gene(z, ignore_tx) else {
                continue;
            };
            let ov_bp = g.end.min(eff.end) - g.start.max(eff.start) + 1;
            if ov_bp > 0 {
                if eff.has_lnc {
                    lnc_blockers_set.insert(z.clone());
                }
                ov_list.push(OverlapFail {
                    gene: z.clone(),
                    ov_bp,
                    start: eff.start,
                    end: eff.end,
                    strand: eff.strand.to_string(),
                    is_lnc: eff.all_lnc,
                });
            }
        }
        ov_list.sort_by(|x, y| y.ov_bp.cmp(&x.ov_bp));
        let mut lnc_blockers: Vec<String> = lnc_blockers_set.into_iter().collect();
        lnc_blockers.sort();
        let blocked_span = match side {
            Some("up") | Some("dn") => {
                let sd = side.unwrap();
                let ins = cfg.inside_max as i64;
                if (sd == "up" && strand == '+') || (sd == "dn" && strand == '-') {
                    Some([1.max(g.start - mm), g.end.min(g.start + ins)])
                } else {
                    Some([g.start.max(g.end - ins), g.end + mm])
                }
            }
            _ if stage == "5F/6R" => Some([g.start, g.end]),
            _ => None,
        };
        FailInfo {
            stage: stage.to_string(),
            side: side.map(|s| s.to_string()),
            nearest_free: nearest,
            diag,
            margin_limit,
            inside_max: cfg.inside_max,
            overlaps: ov_list,
            lnc_blockers,
            blocked_span,
        }
    };

    let ov_note = |ov_list: &[OverlapFail]| -> String {
        if let Some(o) = ov_list.first() {
            let tag = if o.is_lnc { "（lncRNA）" } else { "" };
            format!("；目标基因与 {}{} 重叠 {} bp", o.gene, tag, o.ov_bp)
        } else {
            String::new()
        }
    };

    // ===== 2R / 1F =====
    let mut p2r = Vec::new();
    let mut margin2_tier = margin_limit;
    for &mm in &cfg.margin_tiers {
        p2r = pool(
            &seq,
            gstart - mm as i64,
            gstart + cfg.inside_max as i64,
            false,
            cfg,
            thermo,
            Some(cfg.top_k),
            &check_up,
        );
        if !p2r.is_empty() {
            margin2_tier = mm;
            break;
        }
    }
    if p2r.is_empty() {
        let q = nearest_free_far("up");
        let fi = collect_fail_info("2R", Some("up"), q, String::new());
        let d = q
            .map(|v| format!("约 −{} bp", v))
            .unwrap_or_else(|| "15 kb 内无".to_string());
        return Err(DesignError {
            message: format!(
                "2R 无候选：上游 {} bp 内（含基因内）均被邻基因非 UTR 主体占满，最近空位{}{}。",
                margin_limit,
                d,
                ov_note(&fi.overlaps)
            ),
            info: fi,
        });
    }

    let r2_min = p2r.iter().map(|c| c.p5).min().unwrap();
    let r2_max = p2r.iter().map(|c| c.p5).max().unwrap();
    let p1f = pool(
        &seq,
        r2_min - cfg.p1[1] as i64 + 1,
        r2_max - cfg.p1[0] as i64 + 1,
        true,
        cfg,
        thermo,
        Some(cfg.top_k_pair),
        &check_soft,
    );
    if p1f.is_empty() {
        let diag = diagnose_pool(
            r2_min - cfg.p1[1] as i64 + 1,
            r2_max - cfg.p1[0] as i64 + 1,
            true,
            &check_soft,
        );
        let fi = collect_fail_info("1F", Some("up"), None, diag.clone());
        return Err(DesignError {
            message: format!("1F 无候选：{}。", diag),
            info: fi,
        });
    }

    let mut best12: Option<(f64, usize, usize, i64, f64)> = None;
    for (xi, x) in p2r.iter().enumerate() {
        for (yi, y) in p1f.iter().enumerate() {
            let prod = amp(y, x);
            if prod < cfg.p1[0] as i64 || prod > cfg.p1[1] as i64 {
                continue;
            }
            let (pen, h) = pair_penalty(y, x, thermo);
            if best12.map_or(true, |b| pen < b.0) {
                best12 = Some((pen, yi, xi, prod, h));
            }
        }
    }
    let Some((_, f1_i, r2_i, mut p1_len, het12)) = best12 else {
        return Err(DesignError {
            message: format!(
                "1F/2R 无可行组合：候选引物无法满足 P1 产物长度（{}–{} bp）。",
                cfg.p1[0], cfg.p1[1]
            ),
            info: collect_fail_info("1F/2R", Some("up"), None, String::new()),
        });
    };
    let f1 = p1f[f1_i].clone();
    let mut r2 = p2r[r2_i].clone();
    let mut r2_cands = vec![r2.clone()];
    for (i, c) in p2r.iter().enumerate() {
        if i != r2_i {
            r2_cands.push(c.clone());
        }
    }
    let (r2b, _) = pick_specific(&r2_cands, ds, cfg);
    if let Some(cand) = r2b {
        let prod = amp(&f1, &cand);
        if prod >= cfg.p1[0] as i64 && prod <= cfg.p1[1] as i64 {
            r2 = cand;
            p1_len = prod;
        } else {
            r2.spec = Some(ds.spec_count(&r2.seq));
        }
    } else {
        r2.spec = Some(ds.spec_count(&r2.seq));
    }

    // ===== 3F / 4R =====
    let mut p3f = Vec::new();
    let mut margin3_tier = margin_limit;
    for &mm in &cfg.margin_tiers {
        p3f = pool(
            &seq,
            gend - cfg.inside_max as i64,
            gend + mm as i64,
            true,
            cfg,
            thermo,
            Some(cfg.top_k),
            &check_dn,
        );
        if !p3f.is_empty() {
            margin3_tier = mm;
            break;
        }
    }
    if p3f.is_empty() {
        let q = nearest_free_far("dn");
        let fi = collect_fail_info("3F", Some("dn"), q, String::new());
        let d = q
            .map(|v| format!("约 +{} bp", v))
            .unwrap_or_else(|| "15 kb 内无".to_string());
        return Err(DesignError {
            message: format!(
                "3F 无候选：下游 {} bp 内（含基因内）均被邻基因非 UTR 主体占满，最近空位{}{}。",
                margin_limit,
                d,
                ov_note(&fi.overlaps)
            ),
            info: fi,
        });
    }

    let f3_min = p3f.iter().map(|c| c.p5).min().unwrap();
    let f3_max = p3f.iter().map(|c| c.p5).max().unwrap();
    let p4r = pool(
        &seq,
        f3_min + cfg.p2[0] as i64 - 1,
        f3_max + cfg.p2[1] as i64 - 1,
        false,
        cfg,
        thermo,
        Some(cfg.top_k_pair),
        &check_soft,
    );
    if p4r.is_empty() {
        let diag = diagnose_pool(
            f3_min + cfg.p2[0] as i64 - 1,
            f3_max + cfg.p2[1] as i64 - 1,
            false,
            &check_soft,
        );
        let fi = collect_fail_info("4R", Some("dn"), None, diag.clone());
        return Err(DesignError {
            message: format!("4R 无候选：{}。", diag),
            info: fi,
        });
    }

    let mut best34: Option<(f64, usize, usize, i64, f64)> = None;
    for (xi, x) in p3f.iter().enumerate() {
        for (yi, y) in p4r.iter().enumerate() {
            let prod = amp(x, y);
            if prod < cfg.p2[0] as i64 || prod > cfg.p2[1] as i64 {
                continue;
            }
            let (pen, h) = pair_penalty(x, y, thermo);
            if best34.map_or(true, |b| pen < b.0) {
                best34 = Some((pen, xi, yi, prod, h));
            }
        }
    }
    let Some((_, f3_i, r4_i, mut p2_len, het34)) = best34 else {
        return Err(DesignError {
            message: format!(
                "3F/4R 无可行组合：候选引物无法满足 P2 产物长度（{}–{} bp）。",
                cfg.p2[0], cfg.p2[1]
            ),
            info: collect_fail_info("3F/4R", Some("dn"), None, String::new()),
        });
    };
    let mut f3 = p3f[f3_i].clone();
    let r4 = p4r[r4_i].clone();
    let mut f3_cands = vec![f3.clone()];
    for (i, c) in p3f.iter().enumerate() {
        if i != f3_i {
            f3_cands.push(c.clone());
        }
    }
    let (f3b, _) = pick_specific(&f3_cands, ds, cfg);
    if let Some(cand) = f3b {
        let prod = amp(&cand, &r4);
        if prod >= cfg.p2[0] as i64 && prod <= cfg.p2[1] as i64 {
            f3 = cand;
            p2_len = prod;
        } else {
            f3.spec = Some(ds.spec_count(&f3.seq));
        }
    } else {
        f3.spec = Some(ds.spec_count(&f3.seq));
    }

    // ===== 5F / 6R =====
    let mut lo = cfg.p56[0] as i64;
    let hi = (cfg.p56[1] as i64).min(n - 120);
    lo = lo.min(60.max(n / 2));
    if hi < 200 {
        return Err(DesignError {
            message: format!("基因过短（{} bp），放不下内部检测引物 5F/6R。", n),
            info: collect_fail_info("5F/6R", None, None, String::new()),
        });
    }
    let p5f = pool(
        &seq,
        gstart + 40,
        gend - hi - 20,
        true,
        cfg,
        thermo,
        Some(cfg.top_k_pair),
        &check_soft,
    );
    let p6r = pool(
        &seq,
        gstart + lo + 40,
        gend - 30,
        false,
        cfg,
        thermo,
        Some(cfg.top_k_pair),
        &check_soft,
    );
    if p5f.is_empty() || p6r.is_empty() {
        let diag = if p5f.is_empty() {
            diagnose_pool(gstart + 40, gend - hi - 20, true, &check_soft)
        } else {
            diagnose_pool(gstart + lo + 40, gend - 30, false, &check_soft)
        };
        let fi = collect_fail_info("5F/6R", None, None, diag.clone());
        return Err(DesignError {
            message: format!("5F/6R 无候选：{}。", diag),
            info: fi,
        });
    }
    let mut best56: Option<(f64, usize, usize, i64, f64)> = None;
    let lim5 = 36.min(p5f.len());
    let lim6 = 36.min(p6r.len());
    for xi in 0..lim5 {
        for yi in 0..lim6 {
            let prod = amp(&p5f[xi], &p6r[yi]);
            if prod < lo || prod > hi {
                continue;
            }
            let (pen, h) = pair_penalty(&p5f[xi], &p6r[yi], thermo);
            if best56.map_or(true, |b| pen < b.0) {
                best56 = Some((pen, xi, yi, prod, h));
            }
        }
    }
    if best56.is_none() {
        for (xi, x) in p5f.iter().enumerate() {
            for (yi, y) in p6r.iter().enumerate() {
                let prod = amp(x, y);
                if prod < lo || prod > hi {
                    continue;
                }
                let (pen, h) = pair_penalty(x, y, thermo);
                if best56.map_or(true, |b| pen < b.0) {
                    best56 = Some((pen, xi, yi, prod, h));
                }
            }
        }
    }
    let Some((_, f5_i, r6_i, p56_len, het56)) = best56 else {
        return Err(DesignError {
            message: format!(
                "5F/6R 无可行组合：候选引物无法满足内部产物长度（{}–{} bp）。",
                lo, hi
            ),
            info: collect_fail_info("5F/6R", None, None, String::new()),
        });
    };
    let f5 = p5f[f5_i].clone();
    let r6 = p6r[r6_i].clone();

    // ===== 7F / 8R =====
    let p7 = pool(
        &seq,
        f1.p5 - cfg.gap7[1] as i64,
        f1.p5 - cfg.gap7[0] as i64,
        true,
        cfg,
        thermo,
        Some(cfg.top_k),
        &check_soft,
    );
    let p8 = pool(
        &seq,
        r4.p5 + cfg.gap8[0] as i64,
        r4.p5 + cfg.gap8[1] as i64,
        false,
        cfg,
        thermo,
        Some(cfg.top_k),
        &check_soft,
    );
    if p7.is_empty() || p8.is_empty() {
        let diag = if p7.is_empty() {
            diagnose_pool(
                f1.p5 - cfg.gap7[1] as i64,
                f1.p5 - cfg.gap7[0] as i64,
                true,
                &check_soft,
            )
        } else {
            diagnose_pool(
                r4.p5 + cfg.gap8[0] as i64,
                r4.p5 + cfg.gap8[1] as i64,
                false,
                &check_soft,
            )
        };
        let fi = collect_fail_info("7F/8R", None, None, diag.clone());
        return Err(DesignError {
            message: format!("7F/8R 无候选：{}。", diag),
            info: fi,
        });
    }
    let mut best78: Option<(f64, usize, usize)> = None;
    for (xi, x) in p7.iter().enumerate() {
        for (yi, y) in p8.iter().enumerate() {
            let (pen, _) = pair_penalty(x, y, thermo);
            if best78.map_or(true, |b| pen < b.0) {
                best78 = Some((pen, xi, yi));
            }
        }
    }
    let (_, f7_i, r8_i) = best78.unwrap();
    let f7 = p7[f7_i].clone();
    let r8 = p8[r8_i].clone();
    let p78_len = amp(&f7, &r8);

    // ===== Tails =====
    let r2_full = format!("{}{}", tail_2r, r2.seq);
    let f3_full = format!("{}{}", tail_3f, f3.seq);
    let tail_stats = TailStats {
        dtm_2r: thermo.tm(&r2_full) - r2.tm,
        dtm_3f: thermo.tm(&f3_full) - f3.tm,
        hp_2r: thermo.dhairpin(&r2_full),
        hp_3f: thermo.dhairpin(&f3_full),
        hd_2r: thermo.dhomodim(&r2_full),
        hd_3f: thermo.dhomodim(&f3_full),
    };
    let mut r2 = r2;
    r2.seq_full = Some(r2_full);
    r2.tail = Some(tail_2r.clone());
    let mut f3 = f3;
    f3.seq_full = Some(f3_full);
    f3.tail = Some(tail_3f.clone());

    let mut primers: IndexMap<String, Primer> = IndexMap::new();
    primers.insert("1F".to_string(), f1);
    primers.insert("2R".to_string(), r2);
    primers.insert("3F".to_string(), f3);
    primers.insert("4R".to_string(), r4);
    primers.insert("5F".to_string(), f5);
    primers.insert("6R".to_string(), r6);
    primers.insert("7F".to_string(), f7);
    primers.insert("8R".to_string(), r8);

    // ===== Cross dimers =====
    let mut cross = Vec::with_capacity(28);
    for i in 0..PRIMER_ORDER.len() {
        for j in (i + 1)..PRIMER_ORDER.len() {
            let na = PRIMER_ORDER[i];
            let nb = PRIMER_ORDER[j];
            let pa = &primers[na];
            let pb = &primers[nb];
            cross.push(CrossDimer {
                a: na.to_string(),
                b: nb.to_string(),
                dg: thermo.dhetero(&pa.seq, &pb.seq),
                td: thermo.thetero(&pa.seq, &pb.seq),
                run3: three_prime_run(&pa.seq, &pb.seq),
            });
        }
    }

    // ===== Genomic coordinates & neighbor annotations =====
    for k in PRIMER_ORDER {
        let c = primers.get_mut(k).unwrap();
        c.chrom = chrom.clone();
        let g1 = gpos(c.p0, a, b, strand);
        let g2 = gpos(c.p0 + c.len as i64 - 1, a, b, strand);
        c.g_start = g1.min(g2);
        c.g_end = g1.max(g2);
        if c.spec.is_none() {
            c.spec = Some(ds.spec_count(&c.seq));
        }
        let ovs = ds.adj_overlaps(&chrom, c.g_start, c.g_end, gid, ignore_tx);
        c.utr = ovs.iter().any(|o| o.utr_bp > 0);
        c.adj_utr_bp = ovs.iter().map(|o| o.utr_bp).max().unwrap_or(0);
        c.adj_utr_depth = ovs.iter().map(|o| o.utr_depth).max().unwrap_or(0);
        c.adj_utr_len = ovs
            .iter()
            .filter(|o| o.utr_depth == c.adj_utr_depth)
            .map(|o| o.utr_len)
            .max()
            .unwrap_or(0);
        if let Some(top) = ovs.first() {
            c.other_gene = Some(top.gene.clone());
            c.other_kind = top.kind.clone();
            c.other_bp = top.ov_bp;
            c.other_non_utr_bp = top.non_utr_bp;
        }
    }

    let (margin_2r, margin_3f) = {
        let r2 = &primers["2R"];
        let f3 = &primers["3F"];
        if strand == '+' {
            (g.start - 1 - r2.g_end, f3.g_start - 1 - g.end)
        } else {
            (r2.g_start - 1 - g.end, g.start - 1 - f3.g_end)
        }
    };
    let keep_2r = (-margin_2r).max(0);
    let keep_3f = (-margin_3f).max(0);
    let wt_len = p78_len;
    let marker_ins_len = cfg.insert_len_for_marker(&marker);
    let ko_len = amp(&primers["7F"], &primers["2R"])
        + marker_ins_len as i64
        + amp(&primers["3F"], &primers["8R"]);
    let delta_len = ko_len - wt_len;

    // ===== Build per-slot top candidate pools (for interactive dropdown switching) =====
    let build_slot_cands = |winner: &Primer,
                            raw_pool: &[Primer],
                            tail_opt: Option<&str>|
     -> Vec<Primer> {
        let mut out: Vec<Primer> = Vec::new();
        let mut seen: HashSet<String> = HashSet::new();
        seen.insert(winner.seq.clone());
        out.push(winner.clone());
        for c in raw_pool {
            if out.len() >= 10 {
                break;
            }
            if !seen.insert(c.seq.clone()) {
                continue;
            }
            let mut cp = c.clone();
            cp.chrom = chrom.clone();
            let g1 = gpos(cp.p0, a, b, strand);
            let g2 = gpos(cp.p0 + cp.len as i64 - 1, a, b, strand);
            cp.g_start = g1.min(g2);
            cp.g_end = g1.max(g2);
            if let Some(t) = tail_opt {
                cp.seq_full = Some(format!("{}{}", t, cp.seq));
                cp.tail = Some(t.to_string());
            }
            out.push(cp);
        }
        out
    };

    let mut candidates: IndexMap<String, Vec<Primer>> = IndexMap::new();
    candidates.insert("1F".to_string(), build_slot_cands(&primers["1F"], &p1f, None));
    candidates.insert(
        "2R".to_string(),
        build_slot_cands(&primers["2R"], &p2r, Some(&tail_2r)),
    );
    candidates.insert(
        "3F".to_string(),
        build_slot_cands(&primers["3F"], &p3f, Some(&tail_3f)),
    );
    candidates.insert("4R".to_string(), build_slot_cands(&primers["4R"], &p4r, None));
    candidates.insert("5F".to_string(), build_slot_cands(&primers["5F"], &p5f, None));
    candidates.insert("6R".to_string(), build_slot_cands(&primers["6R"], &p6r, None));
    candidates.insert("7F".to_string(), build_slot_cands(&primers["7F"], &p7, None));
    candidates.insert("8R".to_string(), build_slot_cands(&primers["8R"], &p8, None));

    let neighbors = ds.neighbors(&chrom, g.start, g.end, gid, 5000, ignore_tx, Some(g));
    let poly_info = ds.polycistron_info(g, &neighbors);

    let mut result = DesignResult {
        gene: gid.to_string(),
        seqid: chrom,
        start: g.start,
        end: g.end,
        strand: strand.to_string(),
        gene_len: n,
        marker,
        primers,
        margin2_tier,
        margin3_tier,
        p1_len,
        p2_len,
        p56_len,
        p78_len,
        het12,
        het34,
        het56,
        tails: (tail_2r, tail_3f),
        tail: tail_stats,
        cross,
        margin_2r,
        margin_3f,
        keep_2r,
        keep_3f,
        wt_len,
        ko_len,
        delta_len,
        neighbors,
        poly_info,
        lnc_info: None,
        ignored_tx: Vec::new(),
        unknown_ignore: Vec::new(),
        warnings: Vec::new(),
        rows: Vec::new(),
        candidates,
        insert_len: marker_ins_len,
    };
    result.warnings = warnings_of(&result, cfg);
    result.rows = build_rows(&result);
    Ok(result)
}

impl DesignResult {
    /// Replace one primer slot (`"1F"`..`"8R"`) from candidate dropdown or Primer DB and
    /// recalculate amplicon sizes, heterodimers, cross-dimers, tail stats, warnings, and export rows.
    pub fn select_primer_slot(
        &mut self,
        slot: &str,
        mut chosen: Primer,
        thermo: &ThermoCalc,
        cfg: &Config,
    ) {
        if slot == "2R" && chosen.tail.is_none() && !self.tails.0.is_empty() {
            let t = self.tails.0.clone();
            if !chosen.seq.starts_with(&t) {
                chosen.seq_full = Some(format!("{}{}", t, chosen.seq));
                chosen.tail = Some(t);
            }
        } else if slot == "3F" && chosen.tail.is_none() && !self.tails.1.is_empty() {
            let t = self.tails.1.clone();
            if !chosen.seq.starts_with(&t) {
                chosen.seq_full = Some(format!("{}{}", t, chosen.seq));
                chosen.tail = Some(t);
            }
        }

        self.primers.insert(slot.to_string(), chosen);

        let calc_amp = |a: &Primer, b: &Primer| -> i64 {
            if a.g_start > 0 && b.g_start > 0 {
                let lo = a.g_start.min(b.g_start);
                let hi = a.g_end.max(b.g_end);
                (hi - lo + 1).max(0)
            } else if a.p5 != 0 || b.p5 != 0 {
                amp(a, b).max(0)
            } else {
                0
            }
        };

        if let (Some(f1), Some(r2)) = (self.primers.get("1F"), self.primers.get("2R")) {
            let l = calc_amp(f1, r2);
            if l > 0 {
                self.p1_len = l;
            }
            self.het12 = thermo.dhetero(&f1.seq, &r2.seq);
        }
        if let (Some(f3), Some(r4)) = (self.primers.get("3F"), self.primers.get("4R")) {
            let l = calc_amp(f3, r4);
            if l > 0 {
                self.p2_len = l;
            }
            self.het34 = thermo.dhetero(&f3.seq, &r4.seq);
        }
        if let (Some(f5), Some(r6)) = (self.primers.get("5F"), self.primers.get("6R")) {
            let l = calc_amp(f5, r6);
            if l > 0 {
                self.p56_len = l;
            }
            self.het56 = thermo.dhetero(&f5.seq, &r6.seq);
        }
        if let (Some(f7), Some(r8)) = (self.primers.get("7F"), self.primers.get("8R")) {
            let l = calc_amp(f7, r8);
            if l > 0 {
                self.p78_len = l;
                self.wt_len = l;
            }
        }

        if let (Some(r2), Some(f3)) = (self.primers.get("2R"), self.primers.get("3F")) {
            let r2_full = r2.full_seq();
            let f3_full = f3.full_seq();
            self.tail = TailStats {
                dtm_2r: thermo.tm(r2_full) - r2.tm,
                dtm_3f: thermo.tm(f3_full) - f3.tm,
                hp_2r: thermo.dhairpin(r2_full),
                hp_3f: thermo.dhairpin(f3_full),
                hd_2r: thermo.dhomodim(r2_full),
                hd_3f: thermo.dhomodim(f3_full),
            };
            if r2.g_start > 0 && f3.g_start > 0 {
                if self.strand == "+" {
                    self.margin_2r = self.start - 1 - r2.g_end;
                    self.margin_3f = f3.g_start - 1 - self.end;
                } else {
                    self.margin_2r = r2.g_start - 1 - self.end;
                    self.margin_3f = self.start - 1 - f3.g_end;
                }
                self.keep_2r = (-self.margin_2r).max(0);
                self.keep_3f = (-self.margin_3f).max(0);
            }
            if let (Some(f7), Some(r8)) = (self.primers.get("7F"), self.primers.get("8R")) {
                let left_a = calc_amp(f7, r2);
                let right_a = calc_amp(f3, r8);
                let ins = if self.insert_len > 0 {
                    self.insert_len as i64
                } else {
                    cfg.insert_len_for_marker(&self.marker) as i64
                };
                if left_a > 0 && right_a > 0 {
                    self.ko_len = left_a + ins + right_a;
                    self.delta_len = self.ko_len - self.wt_len;
                }
            }
        }

        self.cross.clear();
        for i in 0..PRIMER_ORDER.len() {
            for j in (i + 1)..PRIMER_ORDER.len() {
                let na = PRIMER_ORDER[i];
                let nb = PRIMER_ORDER[j];
                if let (Some(pa), Some(pb)) = (self.primers.get(na), self.primers.get(nb)) {
                    self.cross.push(CrossDimer {
                        a: na.to_string(),
                        b: nb.to_string(),
                        dg: thermo.dhetero(&pa.seq, &pb.seq),
                        td: thermo.thetero(&pa.seq, &pb.seq),
                        run3: three_prime_run(&pa.seq, &pb.seq),
                    });
                }
            }
        }

        self.warnings = warnings_of(self, cfg);
        self.rows = build_rows(self);
    }
}

pub fn warnings_of(r: &DesignResult, cfg: &Config) -> Vec<String> {
    let mut w = Vec::new();
    if r.poly_info.has_poly {
        w.push(r.poly_info.summary.clone());
    }
    if let Some(ref lnc) = r.lnc_info {
        if lnc.all_lnc {
            w.push(format!(
                "本基因全部转录本均标注为 lncRNA，建议先在 {} 核实功能注释。",
                WHEATSCAB_URL
            ));
        } else {
            let cnt = lnc.self_lnc.iter().filter(|x| !x.ignored).count();
            if cnt > 0 {
                w.push(format!(
                    "本基因含 {} 条 lncRNA 异构体（未忽略），可前往 {} 核实是否影响边界。",
                    cnt, WHEATSCAB_URL
                ));
            }
        }
    }

    let d = r.delta_len;
    let ins_used = if r.insert_len > 0 {
        r.insert_len
    } else {
        cfg.insert_len_for_marker(&r.marker)
    };
    if d.abs() < 300 {
        w.push(format!(
            "KO/WT 仅差 {:+} bp（按插入 {} bp 估算），请以 5F–6R 无带为主判据。",
            d, ins_used
        ));
    }
    if r.keep_2r > 0 || r.keep_3f > 0 {
        w.push(format!(
            "2R/3F 伸入目标基因内部：5′端保留 {} bp、3′端保留 {} bp，请核实是否含关键结构域。",
            r.keep_2r, r.keep_3f
        ));
    }
    if r.margin2_tier > 250 {
        w.push(format!(
            "2R 外推至 {} bp 档以避开邻基因，多删上游区段需确认。",
            r.margin2_tier
        ));
    }
    if r.margin3_tier > 250 {
        w.push(format!(
            "3F 外推至 {} bp 档以避开邻基因，多删下游区段需确认。",
            r.margin3_tier
        ));
    }

    let mut need_nb_warn = r.keep_2r > 0
        || r.keep_3f > 0
        || r.margin2_tier > 250
        || r.margin3_tier > 250
        || r.neighbors
            .iter()
            .any(|n| !n.me && !n.ignored && n.gap <= cfg.neighbor_warn_gap);

    for k in PRIMER_ORDER {
        let Some(c) = r.primers.get(k) else {
            continue;
        };
        let is_bound = k == "2R" || k == "3F";
        if let Some(ref og) = c.other_gene {
            let kd = match c.other_kind.as_str() {
                "CDS" => "CDS",
                "exon" => "外显子",
                "UTR" => "UTR",
                "intron" => "内含子",
                _ => "",
            };
            if is_bound {
                need_nb_warn = true;
                if c.other_non_utr_bp > 0 {
                    w.push(format!(
                        "{} 压在邻基因 {} 的{}（重叠 {} bp，★需重点确认）",
                        k, og, kd, c.other_bp
                    ));
                } else if c.utr {
                    w.push(format!(
                        "{} 涉及邻基因 {} 的 UTR（重叠 {} bp，深入约 {} bp）",
                        k, og, c.adj_utr_bp, c.adj_utr_depth
                    ));
                }
            } else if c.other_non_utr_bp > 0 {
                w.push(format!(
                    "{} 落在邻基因 {} 的{}（外侧扩增引物，不影响敲除边界）",
                    k, og, kd
                ));
            }
        } else if is_bound && c.utr {
            need_nb_warn = true;
            w.push(format!(
                "{} 落在邻基因 UTR 内（深入约 {} bp）",
                k, c.adj_utr_depth
            ));
        }
        if c.spec.unwrap_or(1) > 1 {
            w.push(format!(
                "{} 全基因组 ≤2 错配命中 {} 处，特异性存疑",
                k,
                c.spec.unwrap_or(0)
            ));
        }
        if c.hp <= -3.0 {
            w.push(format!("{} 发夹 ΔG={:.2} 偏强", k, c.hp));
        }
        if c.hd <= -8.0 {
            w.push(format!("{} 自二聚 ΔG={:.2} 偏强，建议 PAGE 纯化", k, c.hd));
        }
    }
    if need_nb_warn {
        w.push(NEIGHBOR_WARN.to_string());
    }
    for c in &r.cross {
        if c.run3 >= 4 {
            w.push(format!(
                "{}/{} 3′端互补 {} nt，须分开配管或重设",
                c.a, c.b, c.run3
            ));
        }
    }
    if r.wt_len > 5000 {
        w.push(format!(
            "7F–8R WT 产物 {} bp，需长片段高保真酶并延长延伸时间",
            r.wt_len
        ));
    }
    w
}

pub fn build_rows(r: &DesignResult) -> Vec<PrimerRow> {
    let mut out = Vec::with_capacity(8);
    for k in PRIMER_ORDER {
        let c = &r.primers[k];
        let tail = c.tail.as_deref().unwrap_or("");
        let is_bound = k == "2R" || k == "3F";
        let cross_gene = if let Some(ref og) = c.other_gene {
            if c.other_non_utr_bp > 0 {
                format!("{}/{}({}bp)", og, c.other_kind, c.other_bp)
            } else if is_bound && c.utr {
                format!("{}/UTR(深{}bp)", og, c.adj_utr_depth)
            } else {
                format!("{}/{}", og, c.other_kind)
            }
        } else {
            String::new()
        };
        let utr = if c.utr {
            if is_bound {
                format!("是(深{})", c.adj_utr_depth)
            } else {
                "是".to_string()
            }
        } else {
            String::new()
        };
        out.push(PrimerRow {
            name: k.to_string(),
            seq_full: c.full_seq().to_string(),
            seq_specific: c.seq.clone(),
            tail_label: if tail.is_empty() {
                String::new()
            } else {
                format!("{} ({} nt)", tail, tail.len())
            },
            marker: r.marker.clone(),
            len: c.len,
            strand: if c.forward { "+" } else { "-" }.to_string(),
            chrom: c.chrom.clone(),
            g_start: c.g_start,
            g_end: c.g_end,
            tm: round_n(c.tm, 1),
            gc: round_n(c.gc, 1),
            hp: round_n(c.hp, 2),
            hd: round_n(c.hd, 2),
            spec: c.spec.map(|s| s.to_string()).unwrap_or_default(),
            utr,
            cross_gene,
        });
    }
    out
}

pub fn products(r: &DesignResult) -> Vec<(&'static str, i64)> {
    vec![
        ("P1 1F-2R", r.p1_len),
        ("P2 3F-4R", r.p2_len),
        ("5F-6R", r.p56_len),
        ("7F-8R WT", r.wt_len),
    ]
}

pub fn design_many(
    ds: &GenomeDataset,
    cfg: &Config,
    thermo: &ThermoCalc,
    gids: &[String],
    marker: Option<&str>,
    ignore_tx: &str,
) -> Result<Vec<DesignOutcome>> {
    let mk = marker
        .filter(|s| !s.trim().is_empty())
        .unwrap_or(&cfg.marker);
    cfg.marker_tails(mk)?;
    let (ignore_set, unknown_ign) = ds.resolve_ignore(ignore_tx);
    let mut results = Vec::with_capacity(gids.len());

    for raw in gids {
        let Some(gid) = ds.resolve(raw) else {
            results.push(DesignOutcome::Failed(FailedDesign {
                gene: raw.trim().to_string(),
                miss: true,
                error: format!("未找到基因 {}（请检查编号，或改用别名编号）", raw.trim()),
                seqid: String::new(),
                start: 0,
                end: 0,
                strand: String::new(),
                gene_len: 0,
                marker: mk.to_string(),
                neighbors: Vec::new(),
                poly_info: None,
                lnc_info: None,
                ignored_tx: Vec::new(),
                unknown_ignore: Vec::new(),
                fail_info: None,
            }));
            continue;
        };
        let raw_g = &ds.genes[&gid];
        let raw_nb = ds.neighbors(&raw_g.seqid, raw_g.start, raw_g.end, &gid, 5000, &ignore_set, None);
        let lnc_i = ds.lnc_info_for_gene(raw_g, &raw_nb, &ignore_set);
        let eff_opt = ds.effective_gene(&gid, &ignore_set);
        let poly_i = ds.polycistron_info(eff_opt.as_ref().unwrap_or(raw_g), &raw_nb);
        let mut rel_ign: Vec<String> = ignore_set
            .iter()
            .filter(|t| {
                raw_nb.iter().any(|n| {
                    ds.genes
                        .get(&n.gene)
                        .map_or(false, |ng| ng.tx.iter().any(|nt| nt == *t))
                })
            })
            .cloned()
            .collect();
        rel_ign.sort();

        let ref_g = eff_opt.as_ref().unwrap_or(raw_g);
        let ref_start = ref_g.start;
        let ref_end = ref_g.end;
        let base_fail = |error: String, fi: FailInfo| FailedDesign {
            gene: gid.clone(),
            miss: false,
            error,
            seqid: raw_g.seqid.clone(),
            start: ref_start,
            end: ref_end,
            strand: raw_g.strand.to_string(),
            gene_len: ref_end - ref_start + 1,
            marker: mk.to_string(),
            neighbors: raw_nb.clone(),
            poly_info: Some(poly_i.clone()),
            lnc_info: Some(lnc_i.clone()),
            ignored_tx: rel_ign.clone(),
            unknown_ignore: unknown_ign.clone(),
            fail_info: Some(fi),
        };

        let Some(eff_g) = eff_opt else {
            results.push(DesignOutcome::Failed(base_fail(
                format!("目标基因 {} 的全部转录本均被忽略，无法设计；请取消忽略后重试。", gid),
                FailInfo::simple("all_ignored"),
            )));
            continue;
        };

        if !ds.seqs.contains_key(&eff_g.seqid) {
            results.push(DesignOutcome::Failed(base_fail(
                format!("基因组 FASTA 中不存在染色体/contig：{}", eff_g.seqid),
                FailInfo::simple("missing_contig"),
            )));
            continue;
        }

        match design_gene(ds, &eff_g, cfg, thermo, &gid, Some(mk), &ignore_set) {
            Ok(mut r) => {
                r.poly_info = ds.polycistron_info(&eff_g, &r.neighbors);
                r.lnc_info = Some(lnc_i);
                r.ignored_tx = rel_ign;
                r.unknown_ignore = unknown_ign.clone();
                r.warnings = warnings_of(&r, cfg);
                r.rows = build_rows(&r);
                results.push(DesignOutcome::Ok(r));
            }
            Err(e) => {
                results.push(DesignOutcome::Failed(base_fail(e.message, e.info)));
            }
        }
    }
    Ok(results)
}

pub fn meta(cfg: &Config, thermo: &ThermoCalc, profile: Option<&GenomeProfile>) -> MetaInfo {
    let backend = thermo.backend();
    let warn = String::new();
    let (genome_name, genome_id) = match profile {
        Some(p) => {
            if let Some(ref st) = p.stats {
                (
                    format!("{} ({} contigs, {} genes)", p.name, st.chrom_count, st.gene_count),
                    p.id.clone(),
                )
            } else {
                (p.name.clone(), p.id.clone())
            }
        }
        None => ("Custom genome".to_string(), "custom".to_string()),
    };
    MetaInfo {
        version: VERSION.to_string(),
        backend: backend.model_name().to_string(),
        source: backend.source_name().to_string(),
        backend_ver: backend.version().to_string(),
        warn,
        wheatscab_url: WHEATSCAB_URL.to_string(),
        rules: format!(
            "len {}-{} / GC {:.0}-{:.0}% / Tm {:.0}-{:.0}℃ / 2R-3F {}-{} bp / 邻基因UTR深入软避让",
            cfg.len[0], cfg.len[1], cfg.gc[0], cfg.gc[1], cfg.tm[0], cfg.tm[1], cfg.p1[0], cfg.p1[1]
        ),
        date: Local::now().format("%Y-%m-%d").to_string(),
        genome: genome_name,
        genome_id,
    }
}

pub fn split_gids(raw: &str) -> Vec<String> {
    raw.split(|c: char| c.is_whitespace() || matches!(c, ',' | '，' | ';' | '；'))
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|s| s.to_string())
        .collect()
}

pub fn rc_str(s: &str) -> String {
    rc(s)
}
