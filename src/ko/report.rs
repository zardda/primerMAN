use crate::ko::config::WHEATSCAB_URL;
use crate::ko::engine::{DesignOutcome, DesignResult, FailedDesign, Primer, PRIMER_ORDER};
use unicode_width::UnicodeWidthStr;

fn role_label(k: &str) -> &'static str {
    match k {
        "1F" => "P1 上游·正向",
        "2R" => "P1 上游·反向",
        "3F" => "P2 下游·正向",
        "4R" => "P2 下游·反向",
        "5F" => "基因内·正向",
        "6R" => "基因内·反向",
        "7F" => "最外·正向",
        "8R" => "最外·反向",
        _ => "",
    }
}

fn pad(s: &str, width: usize) -> String {
    let w = UnicodeWidthStr::width(s);
    let mut out = String::with_capacity(s.len() + width.saturating_sub(w));
    out.push_str(s);
    for _ in 0..width.saturating_sub(w) {
        out.push(' ');
    }
    out
}

pub fn verdict(r: &DesignResult) -> (&'static str, Vec<String>) {
    let mut hard = Vec::new();
    if r.poly_info.has_poly {
        hard.push("疑似顺反子/融合注释，请先核实结构".to_string());
    }
    if r.keep_2r > 0 || r.keep_3f > 0 {
        hard.push(format!(
            "2R/3F 伸入基因内部（保留 {} / {} bp）",
            r.keep_2r, r.keep_3f
        ));
    }
    let t = r.margin2_tier.max(r.margin3_tier);
    if t > 250 {
        hard.push(format!("臂位放宽至 {} bp 档", t));
    }
    let n_adj_utr = ["2R", "3F"]
        .iter()
        .filter(|&&k| r.primers.get(k).map_or(false, |p| p.utr))
        .count();
    if n_adj_utr > 0 {
        hard.push(format!("{} 条边界引物（2R/3F）涉及邻基因 UTR", n_adj_utr));
    }
    let n_multi = r
        .primers
        .values()
        .filter(|c| c.spec.map_or(false, |s| s > 1))
        .count();
    if n_multi > 0 {
        hard.push(format!("{} 条引物全基因组不止一处匹配", n_multi));
    }
    if !hard.is_empty() {
        return ("需人工确认", hard);
    }
    if !r.warnings.is_empty() {
        ("可用·请看一眼", Vec::new())
    } else {
        ("可用", Vec::new())
    }
}

fn bucket(ws: &[String]) -> (Vec<&str>, Vec<&str>) {
    let must_keys = [
        "伸入",
        "★",
        "顺反子",
        "RT-qPCR",
        "邻基因效应",
        "涉及邻基因",
        "lncRNA",
    ];
    let mut must = Vec::new();
    let mut note = Vec::new();
    for w in ws {
        if must_keys.iter().any(|k| w.contains(k)) {
            must.push(w.as_str());
        } else {
            note.push(w.as_str());
        }
    }
    (must, note)
}

fn rel_pos(r: &DesignResult, c: &Primer) -> String {
    let (s, e) = (c.g_start, c.g_end);
    let (gs, ge) = (r.start, r.end);
    let plus = r.strand == "+";
    if e < gs {
        return format!("{} {}", if plus { "上游" } else { "下游" }, gs - 1 - e);
    }
    if s > ge {
        return format!("{} {}", if plus { "下游" } else { "上游" }, s - 1 - ge);
    }
    if s >= gs && e <= ge {
        return format!("基因内 {}", if plus { s - gs } else { ge - e });
    }
    let depth = e.min(ge) - s.max(gs) + 1;
    if s < gs {
        format!("{}·伸入{}", if plus { "上游" } else { "下游" }, depth)
    } else {
        format!("{}·伸入{}", if plus { "下游" } else { "上游" }, depth)
    }
}

pub fn render_fail(f: &FailedDesign) -> String {
    if f.miss {
        return format!("【未找到】{}\n   {}\n", f.gene, f.error);
    }
    let w = 78usize;
    let bar = "=".repeat(w);
    let mut l = Vec::new();
    l.push(bar.clone());
    l.push(format!("【无法自动设计】{}", f.gene));
    if !f.seqid.is_empty() {
        let g_len = if f.gene_len > 0 {
            f.gene_len
        } else {
            f.end - f.start + 1
        };
        l.push(format!(
            "{}:{}-{}({})   基因长 {} bp",
            f.seqid, f.start, f.end, f.strand, g_len
        ));
    }
    l.push(bar);
    if let Some(ref poly) = f.poly_info {
        if poly.has_poly {
            l.push(format!("结构提示：{}", poly.summary));
        }
    }
    if !f.ignored_tx.is_empty() {
        l.push(format!("已忽略转录本：{}", f.ignored_tx.join("、")));
    }
    let fi = f.fail_info.as_ref();
    let stage = fi.map(|x| x.stage.as_str()).unwrap_or("");
    let stage_lbl = match stage {
        "2R" => "2R 上游落点",
        "3F" => "3F 下游落点",
        "1F" => "1F 候选",
        "4R" => "4R 候选",
        "5F/6R" => "内部 5F/6R",
        "7F/8R" => "外侧 7F/8R",
        _ => "设计失败",
    };
    l.push(format!("卡点：{}", stage_lbl));
    l.push(format!("   {}", f.error));
    let diag = fi.map(|x| x.diag.as_str()).unwrap_or("");
    if let Some(fi) = fi {
        if !fi.lnc_blockers.is_empty() {
            l.push(format!(
                "提示：阻挡区含 lncRNA（{}），请前往 {} 核实；确认无编码功能后可忽略该转录本重试。",
                fi.lnc_blockers.join("、"),
                WHEATSCAB_URL
            ));
        } else if !fi.overlaps.is_empty() {
            l.push("说明：目标基因与邻基因注释区间重叠（见上方模式图红框），敲除可能同时波及对方。".to_string());
        }
    }
    if diag.contains("GC") {
        l.push("建议：该区段 GC 含量极端（常见于端粒/亚端粒 AT 富集区），可适度放宽 config.json 的 gc/tm 或改人工设计".to_string());
    } else if diag.contains("Tm") {
        l.push("建议：该区段 Tm 难以落入设定区间，可适度放宽 config.json 的 tm 或改人工设计".to_string());
    } else if diag.contains("N 缺口") || diag.contains("染色体末端") {
        l.push("建议：受染色体末端或组装缺口限制，无法自动设计，需人工核查或更换靶点".to_string());
    } else {
        l.push("建议：① 放宽 margin 档位（config.json）  ② 人工确认边界/忽略误标 lncRNA  ③ 更换靶点".to_string());
    }
    l.push(String::new());
    l.join("\n")
}

pub fn render_ok(r: &DesignResult) -> String {
    let (vd, hard) = verdict(r);
    let w = 100usize;
    let bar = "=".repeat(w);
    let mut l = Vec::new();
    l.push(bar.clone());
    l.push(format!("【{}】{}", vd, r.gene));
    l.push(format!(
        "{}:{}-{}({})   基因长 {} bp   标记盒 {}",
        r.seqid, r.start, r.end, r.strand, r.gene_len, r.marker
    ));
    l.push(bar);
    if r.poly_info.has_poly {
        l.push(format!("● {}", r.poly_info.summary));
    }
    if !r.ignored_tx.is_empty() {
        l.push(format!("○ 已忽略转录本：{}", r.ignored_tx.join("、")));
    }
    if !hard.is_empty() {
        l.push("重点核对：".to_string());
        for x in &hard {
            l.push(format!("   ● {}", x));
        }
    }
    if r.poly_info.has_poly || !r.ignored_tx.is_empty() || !hard.is_empty() {
        l.push(String::new());
    }

    // 一、位置
    l.push("一、位置（5'→3' 转录方向）".to_string());
    l.push(format!(
        "   上游   7F — 1F ══════════ 2R      2R 距基因{} {} bp",
        if r.margin_2r >= 0 { "外" } else { "内" },
        r.margin_2r.abs()
    ));
    let keep_note = if r.keep_2r > 0 || r.keep_3f > 0 {
        format!("   保留 2R {} / 3F {} bp", r.keep_2r, r.keep_3f)
    } else {
        "   2R/3F 均未伸入".to_string()
    };
    l.push(format!(
        "   基因   ├──────── {} bp ────────┤{}",
        r.gene_len, keep_note
    ));
    l.push(format!(
        "   下游   3F ══════════ 4R — 8R      3F 距基因{} {} bp",
        if r.margin_3f >= 0 { "外" } else { "内" },
        r.margin_3f.abs()
    ));
    l.push("   内部   5F ───── 6R                 转化子筛查（KO 应无带）".to_string());
    l.push(String::new());

    // 二、引物
    l.push("二、引物（8 条基因特异区，5'→3'；2R/3F 下单全长见 Excel/CSV「序列」列）".to_string());
    l.push(format!(
        "{}{}{}{}{}{}{}备注",
        pad("名", 4),
        pad("作用", 14),
        pad("基因特异序列", 26),
        pad("位置", 14),
        pad("Tm", 6),
        pad("GC%", 6),
        pad("命中", 5)
    ));
    for k in PRIMER_ORDER {
        let c = &r.primers[k];
        let mut tag = Vec::new();
        if let Some(ref og) = c.other_gene {
            let kk = match c.other_kind.as_str() {
                "CDS" => "CDS",
                "exon" => "外显子",
                "UTR" => "UTR",
                "intron" => "内含子",
                _ => "",
            };
            if (k == "2R" || k == "3F") && c.other_non_utr_bp > 0 {
                tag.push(format!("落{}·{}({}bp)", og, kk, c.other_bp));
            } else if (k == "2R" || k == "3F") && c.utr {
                tag.push(format!("邻{}·UTR深{}bp", og, c.adj_utr_depth));
            } else {
                tag.push(format!("邻{}·{}", og, kk));
            }
        } else if (k == "2R" || k == "3F") && c.utr {
            tag.push(format!("UTR深{}bp", c.adj_utr_depth));
        }
        let spec_s = c.spec.map(|s| s.to_string()).unwrap_or_default();
        l.push(format!(
            "{}{}{}{}{}{}{}{}",
            pad(k, 4),
            pad(role_label(k), 14),
            pad(&c.seq, 26),
            pad(&rel_pos(r, c), 14),
            pad(&format!("{:.1}", c.tm), 6),
            pad(&format!("{:.1}", c.gc), 6),
            pad(&spec_s, 5),
            tag.join(" ")
        ));
    }
    l.push(format!(
        "   5′ 接头：{}（2R +{} nt / 3F +{} nt）",
        r.marker,
        r.tails.0.len(),
        r.tails.1.len()
    ));
    l.push(String::new());

    // 三、产物
    l.push("三、产物".to_string());
    l.push(format!(
        "   P1 1F–2R   {:5} bp     P2 3F–4R   {:5} bp     内部 5F–6R   {:5} bp",
        r.p1_len, r.p2_len, r.p56_len
    ));
    l.push(format!(
        "   外侧 7F–8R  WT {} bp   KO≈{} bp（Δ {:+} bp）",
        r.wt_len, r.ko_len, r.delta_len
    ));
    if r.wt_len > 3000 {
        l.push("   ⚠ WT >3 kb：需长片段高保真酶，适当延长延伸时间".to_string());
    }
    l.push(String::new());

    // 四、分装
    l.push("四、分装（每管仅加一对引物）".to_string());
    let mut danger = Vec::new();
    for (a, b) in [("1F", "2R"), ("3F", "4R"), ("5F", "6R"), ("7F", "8R")] {
        let Some(c) = r
            .cross
            .iter()
            .find(|x| (x.a == a && x.b == b) || (x.a == b && x.b == a))
        else {
            continue;
        };
        let bad = c.td >= 55.0 || c.run3 >= 4;
        if bad {
            danger.push(format!("{}+{}", a, b));
        }
        l.push(format!(
            "   {} + {}   ΔG {:+.2}   Td {:4.0}℃   {}",
            pad(a, 3),
            pad(b, 3),
            c.dg,
            c.td,
            if bad { "⚠ 分开加样" } else { "✓ 正常" }
        ));
    }
    let mut sorted_cross = r.cross.clone();
    sorted_cross.sort_by(|a, b| a.dg.total_cmp(&b.dg));
    let worst: Vec<String> = sorted_cross
        .iter()
        .take(2)
        .map(|c| format!("{}/{} {:+.2}", c.a, c.b, c.dg))
        .collect();
    let mut line = format!("   最差配对：{}", worst.join("、"));
    if !danger.is_empty() {
        line.push_str(&format!(
            "（{} 达警戒线，按上述 4 对分开配）",
            danger.join("、")
        ));
    } else {
        line.push_str("（均在安全线内）");
    }
    l.push(line);
    l.push(String::new());

    // 五、风险
    l.push("五、风险与提示".to_string());
    let (must, note) = bucket(&r.warnings);
    if must.is_empty() && note.is_empty() {
        l.push("   ✓ 未发现超阈值项".to_string());
    }
    for x in must {
        l.push(format!("   ● {}", x));
    }
    for x in note {
        l.push(format!("   ○ {}", x));
    }
    l.push(String::new());
    l.join("\n")
}

pub fn render_text(outcome: &DesignOutcome) -> String {
    match outcome {
        DesignOutcome::Ok(r) => render_ok(r),
        DesignOutcome::Failed(f) => render_fail(f),
    }
}
