use crate::ko::engine::{DesignOutcome, DesignResult, FailedDesign, PRIMER_ORDER};
use crate::ko::genome::NeighborGene;
use std::collections::HashSet;

const W_PX: i64 = 1000;
const H_PX: i64 = 310;
const H_FAIL: i64 = 358;
const X0: f64 = 72.0;
const X1: f64 = 928.0;
const Y_AXIS: f64 = 162.0;
const H_T: f64 = 26.0;
const H_N: f64 = 18.0;
const FONT: &str = "'Helvetica Neue',Helvetica,Arial,'PingFang SC','Hiragino Sans GB','Microsoft YaHei',sans-serif";

const C_TGT: &str = "#2C4457";
const C_TGT_T: &str = "#FFFFFF";
const C_NEI: &str = "#C8D3DA";
const C_NEI_T: &str = "#33434E";
const C_LNC: &str = "#E8E4F0";
const C_LNC_S: &str = "#7E7499";
const C_LNC_T: &str = "#544A6E";
const C_IGN: &str = "#F4F6F8";
const C_IGN_S: &str = "#AEB9C2";
const C_IGN_T: &str = "#8B98A3";
const C_BLK: &str = "#F7E5E5";
const C_UTR: &str = "#DCE7E3";
const C_FWD: &str = "#4A7F63";
const C_REV: &str = "#A9704A";
const C_INS: &str = "#9C4B4B";
const C_AXIS: &str = "#93A2AC";
const C_TICK: &str = "#5C6B75";
const C_TEXT: &str = "#1B2C34";
const C_DIM: &str = "#6B7C86";
const C_DASH: &str = "#BCC7CE";

pub fn html_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#x27;"),
            _ => out.push(ch),
        }
    }
    out
}

fn char_adv(ch: char) -> f64 {
    match ch {
        'A' => 667.0,
        'B' => 667.0,
        'C' => 722.0,
        'D' => 722.0,
        'E' => 667.0,
        'F' => 611.0,
        'G' => 778.0,
        'H' => 722.0,
        'I' => 278.0,
        'J' => 500.0,
        'K' => 667.0,
        'L' => 556.0,
        'M' => 833.0,
        'N' => 722.0,
        'O' => 778.0,
        'P' => 667.0,
        'Q' => 778.0,
        'R' => 722.0,
        'S' => 667.0,
        'T' => 611.0,
        'U' => 722.0,
        'V' => 667.0,
        'W' => 944.0,
        'X' => 667.0,
        'Y' => 667.0,
        'Z' => 611.0,
        ' ' | ',' | '.' | ':' => 278.0,
        '-' => 333.0,
        '–' => 556.0,
        '°' => 400.0,
        '%' => 889.0,
        '|' => 260.0,
        '±' | '−' => 584.0,
        '0'..='9' => 556.0,
        'a' | 'b' | 'd' | 'e' | 'g' | 'h' | 'n' | 'o' | 'p' | 'q' | 'u' => 556.0,
        'c' | 'k' | 's' | 'v' | 'x' | 'y' | 'z' => 500.0,
        'f' | 't' => 278.0,
        'i' | 'j' | 'l' => 222.0,
        'm' => 833.0,
        'r' => 333.0,
        'w' => 722.0,
        c if (c as u32) > 0x2E80 => 1000.0,
        _ => 556.0,
    }
}

pub fn text_width(text: &str, size: f64, bold: bool) -> f64 {
    let u: f64 = text.chars().map(char_adv).sum();
    u / 1000.0 * size * if bold { 1.06 } else { 1.0 }
}

fn fmt_kb(n: i64) -> String {
    if n >= 1000 {
        format!("{:.1} kb", n as f64 / 1000.0)
    } else {
        format!("{} bp", n)
    }
}

pub fn fmt_num(n: i64) -> String {
    let neg = n < 0;
    let s = n.unsigned_abs().to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3 + 1);
    if neg {
        out.push('-');
    }
    let len = s.len();
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (len - i) % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

fn fmt_pos(n: i64) -> String {
    if n >= 100_000 {
        let kb = (n as f64 / 1000.0).round() as i64;
        format!("{} kb", fmt_num(kb))
    } else if n >= 1000 {
        format!("{:.1} kb", n as f64 / 1000.0)
    } else {
        format!("{} bp", n)
    }
}

struct Band {
    rows: Vec<Vec<(f64, f64)>>,
}

impl Band {
    fn new(n: usize) -> Self {
        Self {
            rows: vec![Vec::new(); n],
        }
    }

    fn put(&mut self, a: f64, b: f64, pad: f64) -> usize {
        for (i, occ) in self.rows.iter_mut().enumerate() {
            if occ.iter().all(|&(x0, x1)| b + pad <= x0 || a >= x1 + pad) {
                occ.push((a, b));
                return i;
            }
        }
        let last = self.rows.len() - 1;
        self.rows[last].push((a, b));
        last
    }
}

fn gene_path(x1: f64, x2: f64, y: f64, h: f64, minus: bool) -> String {
    let yc = y + h / 2.0;
    let y2 = y + h;
    let w = (x2 - x1).max(14.0);
    let mut ah = (w * 0.42).max(7.0).min(14.0);
    if ah > w - 10.0 {
        ah = (w - 10.0).max(6.0);
    }
    let body = w - ah;
    let mut r = if body >= 8.0 {
        ((body - 2.0) / 2.0).min(4.0)
    } else {
        0.0
    };
    if r < 0.6 {
        r = 0.0;
    }
    if minus {
        let mut d = format!(
            "M{:.1} {:.1} L{:.1} {:.1} L{:.1} {:.1} ",
            x1 + ah, y, x1, yc, x1 + ah, y2
        );
        if r > 0.0 {
            d.push_str(&format!(
                "H{:.1} A{:.1} {:.1} 0 0 1 {:.1} {:.1} V{:.1} A{:.1} {:.1} 0 0 1 {:.1} {:.1} Z",
                x2 - r, r, r, x2, y2 - r, y + r, r, r, x2 - r, y
            ));
        } else {
            d.push_str(&format!("H{:.1} V{:.1} H{:.1} Z", x2, y, x1 + ah));
        }
        d
    } else {
        let mut d = format!(
            "M{:.1} {:.1} H{:.1} L{:.1} {:.1} L{:.1} {:.1} ",
            x1 + r, y, x2 - ah, x2, yc, x2 - ah, y2
        );
        if r > 0.0 {
            d.push_str(&format!(
                "H{:.1} A{:.1} {:.1} 0 0 1 {:.1} {:.1} V{:.1} A{:.1} {:.1} 0 0 1 {:.1} {:.1} Z",
                x1 + r, r, r, x1, y2 - r, y + r, r, r, x1 + r, y
            ));
        } else {
            d.push_str(&format!("H{:.1} V{:.1} Z", x1, y));
        }
        d
    }
}

fn arrow(x5: f64, y: f64, d: f64, col: &str, ln: f64) -> String {
    let xt = x5 + d * ln;
    format!(
        "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-width=\"2.6\" stroke-linecap=\"round\"/><polygon points=\"{:.1},{:.1} {:.1},{:.1} {:.1},{:.1}\" fill=\"{}\"/>",
        x5, y, xt - d * 3.5, y, col, xt, y, xt - d * 7.0, y - 4.6, xt - d * 7.0, y + 4.6, col
    )
}

fn draw_genes<F: Fn(i64) -> f64>(
    out: &mut String,
    genes: &[NeighborGene],
    lo: i64,
    hi: i64,
    x_fn: &F,
    y_axis: f64,
    blocker_set: &HashSet<&str>,
) {
    let mut above = Band::new(2);
    let mut placed_non_me: Vec<(f64, f64)> = Vec::new();

    // Neighbor UTR soft-avoidance bands
    for g in genes {
        if g.me || g.ignored {
            continue;
        }
        for &[us, ue] in &g.utr {
            let ux1 = x_fn(us.max(lo));
            let ux2 = x_fn(ue.min(hi));
            if ux2 - ux1 >= 1.5 {
                out.push_str(&format!(
                    "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"6\" rx=\"1.5\" fill=\"{}\" opacity=\"0.9\"/>",
                    ux1, y_axis - 3.0, ux2 - ux1, C_UTR
                ));
            }
        }
    }

    let mut ordered: Vec<&NeighborGene> = genes.iter().collect();
    ordered.sort_by(|a, b| {
        let ka = if a.me {
            1
        } else if !blocker_set.contains(a.gene.as_str()) {
            0
        } else {
            2
        };
        let kb = if b.me {
            1
        } else if !blocker_set.contains(b.gene.as_str()) {
            0
        } else {
            2
        };
        ka.cmp(&kb).then_with(|| a.start.cmp(&b.start))
    });
    let target = genes.iter().find(|g| g.me);

    for g in ordered {
        let mut x1 = x_fn(g.start.max(lo));
        let mut x2 = x_fn(g.end.min(hi));
        let w = (x2 - x1).max(14.0);
        if x2 - x1 < 14.0 {
            let cx0 = (x1 + x2) / 2.0;
            x1 = cx0 - 7.0;
            x2 = cx0 + 7.0;
        }
        let me = g.me;
        let ign = g.ignored;
        let is_lnc = g.is_lnc;
        let is_blk = !me && blocker_set.contains(g.gene.as_str()) && !ign;
        let h = if me { H_T } else { H_N };
        let mut y = y_axis - h / 2.0;

        let ov_tgt = !me
            && target.map_or(false, |t| g.end >= t.start && g.start <= t.end);
        if ov_tgt {
            y = if is_blk || is_lnc {
                y_axis - h - 18.0
            } else {
                y_axis + 16.0
            };
        } else if !me {
            for &(px1, px2) in &placed_non_me {
                if !(x2 <= px1 + 1.0 || x1 >= px2 - 1.0) {
                    y = if (y - (y_axis - h / 2.0)).abs() < 0.01 {
                        y_axis + 16.0
                    } else {
                        y_axis - h - 16.0
                    };
                    break;
                }
            }
            placed_non_me.push((x1, x2));
        }

        let (fill, stroke, sw, dash, tcol) = if me {
            (C_TGT, "#FFFFFF", 1.4, "", C_TGT_T)
        } else if ign {
            (C_IGN, C_IGN_S, 1.2, " stroke-dasharray=\"3 2.5\"", C_IGN_T)
        } else if is_blk {
            let ds = if is_lnc {
                " stroke-dasharray=\"4 2.5\""
            } else {
                ""
            };
            (C_BLK, C_INS, 1.5, ds, C_INS)
        } else if is_lnc {
            (C_LNC, C_LNC_S, 1.2, " stroke-dasharray=\"3.5 2.5\"", C_LNC_T)
        } else {
            (C_NEI, "#FFFFFF", 1.4, "", C_NEI_T)
        };

        let mut lbl_tip = g.gene.clone();
        if ign {
            lbl_tip.push_str("（已忽略）");
        } else if is_lnc {
            lbl_tip.push_str("（lncRNA）");
        } else if g.has_lnc {
            lbl_tip.push_str("（含 lncRNA 异构体）");
        }
        out.push_str(&format!(
            "<g><title>{}  {}–{} ({})</title>",
            html_escape(&lbl_tip),
            fmt_num(g.start),
            fmt_num(g.end),
            html_escape(&g.strand)
        ));
        out.push_str(&format!(
            "<path d=\"{}\" fill=\"{}\" stroke=\"{}\" stroke-width=\"{}\"{} stroke-linejoin=\"round\"/>",
            gene_path(x1, x2, y, h, g.strand == "-"),
            fill, stroke, sw, dash
        ));
        let mut name = g.gene.clone();
        if me {
            name.push_str(&format!("  {} bp", fmt_num(g.end - g.start + 1)));
        } else if ign {
            name.push_str(" (已忽略)");
        } else if is_lnc {
            name.push_str(" (lnc)");
        }
        let fs = if w >= text_width(&name, 11.5, me) + if me { 16.0 } else { 12.0 } {
            11.5
        } else {
            10.0
        };
        if !ign && w >= text_width(&name, fs, me) + if me { 12.0 } else { 8.0 } {
            let bold_attr = if me { " font-weight=\"700\"" } else { "" };
            out.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"{}\" text-anchor=\"middle\" fill=\"{}\"{}>{}</text>",
                (x1 + x2) / 2.0,
                y + h / 2.0 + 4.0,
                fs,
                tcol,
                bold_attr,
                html_escape(&name)
            ));
        } else {
            let cx = (x1 + x2) / 2.0;
            let wd = text_width(&name, if me { 10.5 } else { 10.0 }, me);
            let row = above.put(cx - wd / 2.0, cx + wd / 2.0, 10.0);
            let ly = if ov_tgt && y < y_axis {
                y - 6.0
            } else if ov_tgt {
                y + h + 13.0
            } else {
                143.0 - (row as f64) * 14.0
            };
            let color = if is_blk {
                C_INS
            } else if me {
                C_TEXT
            } else if ign {
                C_IGN_T
            } else if is_lnc {
                C_LNC_T
            } else {
                C_DIM
            };
            let bold_attr = if me || is_blk {
                " font-weight=\"700\""
            } else {
                ""
            };
            out.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"{}\" text-anchor=\"middle\" fill=\"{}\"{} stroke=\"#FFFFFF\" stroke-width=\"2.8\" paint-order=\"stroke\">{}</text>",
                cx,
                ly,
                if me { 10.5 } else { 10.0 },
                color,
                bold_attr,
                html_escape(&name)
            ));
        }
        out.push_str("</g>");
    }
}

fn wrap_text(text: &str, max_px: f64, size: f64) -> Vec<String> {
    let mut lines = Vec::new();
    let mut cur = String::new();
    for ch in text.chars() {
        if ch == '\n' {
            lines.push(std::mem::take(&mut cur));
            continue;
        }
        let mut next = cur.clone();
        next.push(ch);
        if text_width(&next, size, false) > max_px && !cur.is_empty() {
            lines.push(cur);
            cur = ch.to_string();
        } else {
            cur = next;
        }
    }
    if !cur.is_empty() {
        lines.push(cur);
    }
    lines
}

fn choose_tick_step(span: f64) -> i64 {
    for s in [250i64, 500, 1000, 2000, 2500, 5000, 10000] {
        if span / (s as f64) <= 7.0 {
            return s;
        }
    }
    10000
}

pub fn build_failed_svg(f: &FailedDesign, width: i64) -> String {
    let mut genes: Vec<NeighborGene> = f
        .neighbors
        .iter()
        .filter(|g| g.end >= f.start - 5200 && g.start <= f.end + 5200)
        .cloned()
        .collect();
    if !genes.iter().any(|g| g.me) {
        genes.push(NeighborGene {
            gene: f.gene.clone(),
            start: f.start,
            end: f.end,
            strand: f.strand.clone(),
            gap: 0,
            me: true,
            is_lnc: false,
            has_lnc: false,
            lnc_txs: Vec::new(),
            tx_count: 0,
            utr: Vec::new(),
            ignored: false,
            ignored_txs: Vec::new(),
        });
    }
    let fi = f.fail_info.as_ref();
    let stage = fi.map(|x| x.stage.as_str()).unwrap_or("");
    let overlaps = fi.map(|x| x.overlaps.as_slice()).unwrap_or(&[]);
    let blocker_set: HashSet<&str> = overlaps.iter().map(|o| o.gene.as_str()).collect();
    let blocked = fi.and_then(|x| x.blocked_span);

    let mut xs: Vec<i64> = genes.iter().map(|g| g.start).collect();
    let mut xe: Vec<i64> = genes.iter().map(|g| g.end).collect();
    if let Some([bs, be]) = blocked {
        xs.push(bs);
        xe.push(be);
    }
    let min_x = *xs.iter().min().unwrap_or(&1);
    let max_x = *xe.iter().max().unwrap_or(&1000);
    let pad = 170.max(((max_x - min_x) as f64 * 0.035) as i64);
    let lo = 1.max(min_x - pad);
    let hi = max_x + pad;
    let span = ((hi - lo) as f64).max(1.0);
    let x_fn = |v: i64| -> f64 {
        (X0 + (v - lo) as f64 / span * (X1 - X0)).clamp(X0 - 30.0, X1 + 30.0)
    };

    let h_px = (H_FAIL as f64 * width as f64 / W_PX as f64) as i64;
    let mut o = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {} {}\" width=\"{}\" height=\"{}\" role=\"img\" font-family=\"{}\" xml:space=\"preserve\"><rect width=\"{}\" height=\"{}\" fill=\"#FFFFFF\"/>",
        W_PX, H_FAIL, width, h_px, FONT, W_PX, H_FAIL
    );
    o.push_str(&format!(
        "<title>{} 无法自动设计原因模式图</title>",
        html_escape(&f.gene)
    ));
    o.push_str(&format!(
        "<text x=\"{}\" y=\"32\" font-size=\"16.5\" font-weight=\"700\" fill=\"{}\">{}</text>",
        X0, C_TEXT, html_escape(&f.gene)
    ));
    let nx = X0 + text_width(&f.gene, 16.5, true) + 12.0;
    let g_len = if f.gene_len > 0 {
        f.gene_len
    } else {
        f.end - f.start + 1
    };
    let meta = format!(
        "{}:{}–{} | {} | 基因 {} bp | 窗口 ±5 kb",
        html_escape(&f.seqid),
        fmt_num(f.start),
        fmt_num(f.end),
        if f.strand == "-" { "负链 −" } else { "正链 +" },
        fmt_num(g_len)
    );
    o.push_str(&format!(
        "<text x=\"{:.1}\" y=\"32\" font-size=\"11\" fill=\"{}\">{}</text>",
        nx, C_DIM, meta
    ));
    o.push_str(&format!(
        "<rect x=\"{}\" y=\"15\" width=\"94\" height=\"22\" rx=\"11\" fill=\"#FDECEC\" stroke=\"#EDC4C6\" stroke-width=\"1\"/><text x=\"{}\" y=\"30\" font-size=\"11\" font-weight=\"700\" fill=\"{}\" text-anchor=\"middle\">无法自动设计</text>",
        X1 - 94.0, X1 - 47.0, C_INS
    ));

    // Legend
    let lx = X1 - 392.0;
    o.push_str(&format!(
        "<rect x=\"{}\" y=\"47\" width=\"16\" height=\"11\" rx=\"2\" fill=\"{}\"/><text x=\"{}\" y=\"57\" font-size=\"11\" fill=\"{}\">目标基因</text>",
        lx, C_TGT, lx + 21.0, C_DIM
    ));
    o.push_str(&format!(
        "<rect x=\"{}\" y=\"47\" width=\"16\" height=\"11\" rx=\"2\" fill=\"{}\"/><text x=\"{}\" y=\"57\" font-size=\"11\" fill=\"{}\">相邻基因</text>",
        lx + 80.0, C_NEI, lx + 101.0, C_DIM
    ));
    o.push_str(&format!(
        "<rect x=\"{}\" y=\"47\" width=\"16\" height=\"11\" rx=\"2\" fill=\"{}\" stroke=\"{}\" stroke-dasharray=\"3 2\"/><text x=\"{}\" y=\"57\" font-size=\"11\" fill=\"{}\">lncRNA</text>",
        lx + 160.0, C_LNC, C_LNC_S, lx + 181.0, C_DIM
    ));
    o.push_str(&format!(
        "<rect x=\"{}\" y=\"47\" width=\"16\" height=\"11\" rx=\"2\" fill=\"{}\" stroke=\"{}\" stroke-dasharray=\"3 2\"/><text x=\"{}\" y=\"57\" font-size=\"11\" fill=\"{}\">阻挡/失败窗口</text>",
        lx + 236.0, C_BLK, C_INS, lx + 257.0, C_DIM
    ));

    if let Some([bs, be]) = blocked {
        if be > bs {
            let bx1 = x_fn(bs);
            let bx2 = x_fn(be);
            let bw = (bx2 - bx1).max(14.0);
            o.push_str(&format!(
                "<rect x=\"{:.1}\" y=\"{}\" width=\"{:.1}\" height=\"96\" rx=\"4\" fill=\"{}\" stroke=\"{}\" stroke-width=\"1.2\" stroke-dasharray=\"4 3\" opacity=\"0.72\"/>",
                bx1, Y_AXIS - 48.0, bw, C_BLK, C_INS
            ));
            let lbl = if matches!(stage, "2R" | "3F" | "5F/6R" | "1F" | "4R" | "7F/8R") {
                format!("{} 搜索区无可用位点", stage)
            } else {
                "受阻区域".to_string()
            };
            o.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{}\" font-size=\"10.5\" font-weight=\"700\" fill=\"{}\" text-anchor=\"middle\" stroke=\"#FFFFFF\" stroke-width=\"3\" paint-order=\"stroke\">{}</text>",
                bx1 + bw / 2.0, Y_AXIS - 56.0, C_INS, html_escape(&lbl)
            ));
        }
    }

    // Axis
    o.push_str(&format!(
        "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"2.2\"/>",
        X0 - 10.0, Y_AXIS, X1 + 10.0, Y_AXIS, C_AXIS
    ));
    let step = choose_tick_step(span);
    let mut t = (lo / step + 1) * step;
    while t < hi {
        let x = x_fn(t);
        o.push_str(&format!(
            "<line x1=\"{:.1}\" y1=\"{}\" x2=\"{:.1}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"1\" opacity=\".55\"/>",
            x, Y_AXIS - 6.0, x, Y_AXIS + 6.0, C_AXIS
        ));
        t += step;
    }
    o.push_str(&format!(
        "<text x=\"{}\" y=\"{}\" font-size=\"10.5\" fill=\"{}\">{}</text>",
        X0 - 10.0, Y_AXIS + 62.0, C_TICK, fmt_pos(lo)
    ));
    o.push_str(&format!(
        "<text x=\"{}\" y=\"{}\" font-size=\"10.5\" fill=\"{}\" text-anchor=\"end\">{}</text>",
        X1 + 10.0, Y_AXIS + 62.0, C_TICK, fmt_pos(hi)
    ));

    draw_genes(&mut o, &genes, lo, hi, &x_fn, Y_AXIS, &blocker_set);

    if let Some(o0) = overlaps.first() {
        let os = f.start.max(o0.start);
        let oe = f.end.min(o0.end);
        if oe >= os {
            let ox1 = x_fn(os);
            let ox2 = x_fn(oe);
            let mx = (ox1 + ox2) / 2.0;
            o.push_str(&format!(
                "<line x1=\"{:.1}\" y1=\"{}\" x2=\"{:.1}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"2\"/>",
                ox1, Y_AXIS + 50.0, ox2.max(ox1 + 4.0), Y_AXIS + 50.0, C_INS
            ));
            o.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{}\" font-size=\"10.5\" font-weight=\"700\" fill=\"{}\" text-anchor=\"middle\" stroke=\"#FFFFFF\" stroke-width=\"3\" paint-order=\"stroke\">与 {} 重叠 {} bp</text>",
                mx, Y_AXIS + 64.0, C_INS, html_escape(&o0.gene), o0.ov_bp
            ));
        }
    }

    if let Some(fi) = fi {
        if let (Some(nf), Some(side)) = (fi.nearest_free, fi.side.as_deref()) {
            if side == "up" || side == "dn" {
                let plus = f.strand == "+";
                let pos_nf = if (side == "up" && plus) || (side == "dn" && !plus) {
                    f.start - nf
                } else {
                    f.end + nf
                };
                let x_nf = x_fn(pos_nf);
                let sgn = if side == "up" { "−" } else { "+" };
                o.push_str(&format!(
                    "<line x1=\"{:.1}\" y1=\"{}\" x2=\"{:.1}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"1.3\" stroke-dasharray=\"3 2.5\"/><circle cx=\"{:.1}\" cy=\"{}\" r=\"3.5\" fill=\"{}\"/>",
                    x_nf, Y_AXIS - 34.0, x_nf, Y_AXIS + 34.0, C_FWD, x_nf, Y_AXIS, C_FWD
                ));
                let (anchor, dx) = if x_nf < W_PX as f64 - 190.0 {
                    ("start", 6.0)
                } else {
                    ("end", -6.0)
                };
                o.push_str(&format!(
                    "<text x=\"{:.1}\" y=\"{}\" font-size=\"10\" font-weight=\"600\" fill=\"{}\" text-anchor=\"{}\" stroke=\"#FFFFFF\" stroke-width=\"3\" paint-order=\"stroke\">最近空位约 {}{} bp</text>",
                    x_nf + dx, Y_AXIS - 36.0, C_FWD, anchor, sgn, fmt_num(nf)
                ));
            }
        }
    }

    // Bottom reason card
    let (bx, by, bw, bh) = (X0, 240.0, X1 - X0, 88.0);
    o.push_str(&format!(
        "<rect x=\"{}\" y=\"{}\" width=\"{}\" height=\"{}\" rx=\"8\" fill=\"#FCF6F6\" stroke=\"#ECD4D4\" stroke-width=\"1\"/><rect x=\"{}\" y=\"{}\" width=\"5\" height=\"{}\" rx=\"2.5\" fill=\"{}\"/>",
        bx, by, bw, bh, bx, by, bh, C_INS
    ));
    let ml = fi.map(|x| x.margin_limit).unwrap_or(1000);
    let head_line = match stage {
        "2R" => format!("卡点：2R 上游 {} bp 内无可用位点", ml),
        "3F" => format!("卡点：3F 下游 {} bp 内无可用位点", ml),
        "5F/6R" => "卡点：内部检测引物 5F/6R 无法放置".to_string(),
        "" => "卡点：自动设计未通过".to_string(),
        s => format!("卡点：{} 无可用候选", s),
    };
    o.push_str(&format!(
        "<text x=\"{}\" y=\"{}\" font-size=\"12\" font-weight=\"700\" fill=\"{}\">{}</text>",
        bx + 18.0, by + 22.0, C_INS, html_escape(&head_line)
    ));
    let why = format!("原因：{}", f.error);
    for (i, wl) in wrap_text(&why, bw - 34.0, 11.0).into_iter().take(2).enumerate() {
        o.push_str(&format!(
            "<text x=\"{}\" y=\"{}\" font-size=\"11\" fill=\"{}\">{}</text>",
            bx + 18.0,
            by + 44.0 + (i as f64) * 16.0,
            C_TEXT,
            html_escape(&wl)
        ));
    }
    let diag = fi.map(|x| x.diag.as_str()).unwrap_or("");
    let tip = if let Some(fi) = fi.filter(|x| !x.lnc_blockers.is_empty()) {
        let joined = fi.lnc_blockers.iter().take(3).cloned().collect::<Vec<_>>().join("、");
        format!("建议：阻挡基因含 lncRNA（{}），请到 wheatscab.com 核实后，在页面重新生成时勾选忽略该转录本。", joined)
    } else if diag.contains("GC") {
        "建议：该区段 GC 含量极端（常见于端粒/亚端粒 AT 富集区），可适度放宽 config.json 的 gc/tm 或改人工设计。".to_string()
    } else if diag.contains("Tm") {
        "建议：该区段 Tm 难以落入设定区间，可适度放宽 config.json 的 tm 或改人工设计。".to_string()
    } else if diag.contains("N 缺口") || diag.contains("染色体末端") {
        "建议：受染色体末端或组装缺口限制，无法自动设计，需人工核查或更换靶点。".to_string()
    } else if !overlaps.is_empty() {
        "建议：目标基因与邻基因注释区间重叠，无法在不影响对方的情况下自动设计，请人工判断边界或更换靶点。".to_string()
    } else {
        "建议：放宽 margin 上限（config.json 中的 margin_tiers），或改用人工设计 / 更换靶点。".to_string()
    };
    o.push_str(&format!(
        "<text x=\"{}\" y=\"{}\" font-size=\"10.5\" fill=\"{}\">{}</text>",
        bx + 18.0, by + 78.0, C_DIM, html_escape(&tip)
    ));

    // Scale bar
    let bar = if span > 6000.0 {
        1000
    } else if span > 2600.0 {
        500
    } else {
        250
    };
    let bpx = bar as f64 / span * (X1 - X0);
    o.push_str(&format!(
        "<line x1=\"{}\" y1=\"344\" x2=\"{:.1}\" y2=\"344\" stroke=\"{}\" stroke-width=\"2.2\"/><text x=\"{:.1}\" y=\"338\" font-size=\"10\" fill=\"{}\" text-anchor=\"middle\">{}</text><text x=\"{}\" y=\"344\" font-size=\"10\" fill=\"{}\" text-anchor=\"end\">虚线紫框 = lncRNA；浅灰虚线 = 已忽略转录本；红框 = 阻挡/重叠区</text></svg>",
        X0, X0 + bpx, C_TICK, X0 + bpx / 2.0, C_TICK, fmt_kb(bar), X1, C_TICK
    ));
    o
}

pub fn build_svg(r: &DesignResult, width: i64) -> String {
    let mut genes: Vec<NeighborGene> = r
        .neighbors
        .iter()
        .filter(|g| g.end >= r.start - 5200 && g.start <= r.end + 5200)
        .cloned()
        .collect();
    if !genes.iter().any(|g| g.me) {
        genes.push(NeighborGene {
            gene: r.gene.clone(),
            start: r.start,
            end: r.end,
            strand: r.strand.clone(),
            gap: 0,
            me: true,
            is_lnc: false,
            has_lnc: false,
            lnc_txs: Vec::new(),
            tx_count: 0,
            utr: Vec::new(),
            ignored: false,
            ignored_txs: Vec::new(),
        });
    }
    let mut xs: Vec<i64> = genes.iter().map(|g| g.start).collect();
    let mut xe: Vec<i64> = genes.iter().map(|g| g.end).collect();
    for c in r.primers.values() {
        xs.push(c.g_start);
        xe.push(c.g_end);
    }
    let min_x = *xs.iter().min().unwrap_or(&1);
    let max_x = *xe.iter().max().unwrap_or(&1000);
    let pad = 170.max(((max_x - min_x) as f64 * 0.035) as i64);
    let lo = 1.max(min_x - pad);
    let hi = max_x + pad;
    let span = ((hi - lo) as f64).max(1.0);
    let x_fn = |v: i64| -> f64 {
        (X0 + (v - lo) as f64 / span * (X1 - X0)).clamp(X0 - 30.0, X1 + 30.0)
    };

    let h_px = (H_PX as f64 * width as f64 / W_PX as f64) as i64;
    let mut o = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {} {}\" width=\"{}\" height=\"{}\" role=\"img\" font-family=\"{}\" xml:space=\"preserve\"><rect width=\"{}\" height=\"{}\" fill=\"#FFFFFF\"/>",
        W_PX, H_PX, width, h_px, FONT, W_PX, H_PX
    );
    o.push_str(&format!(
        "<title>{} 引物位置模式图</title>",
        html_escape(&r.gene)
    ));
    o.push_str(&format!(
        "<text x=\"{}\" y=\"32\" font-size=\"16.5\" font-weight=\"700\" fill=\"{}\">{}</text>",
        X0, C_TEXT, html_escape(&r.gene)
    ));
    let nx = X0 + text_width(&r.gene, 16.5, true) + 12.0;
    let meta = format!(
        "{}:{}–{} | {} | 基因 {} bp | 窗口 ±5 kb",
        html_escape(&r.seqid),
        fmt_num(r.start),
        fmt_num(r.end),
        if r.strand == "-" { "负链 −" } else { "正链 +" },
        fmt_num(r.gene_len)
    );
    o.push_str(&format!(
        "<text x=\"{:.1}\" y=\"32\" font-size=\"11\" fill=\"{}\">{}</text>",
        nx, C_DIM, meta
    ));

    // Legend
    let lx = X1 - 60.0 - 330.0;
    o.push_str(&format!(
        "<rect x=\"{}\" y=\"45\" width=\"16\" height=\"11\" rx=\"2\" fill=\"{}\"/><text x=\"{}\" y=\"55\" font-size=\"11\" fill=\"{}\">目标基因</text>",
        lx, C_TGT, lx + 21.0, C_DIM
    ));
    o.push_str(&format!(
        "<rect x=\"{}\" y=\"45\" width=\"16\" height=\"11\" rx=\"2\" fill=\"{}\"/><text x=\"{}\" y=\"55\" font-size=\"11\" fill=\"{}\">相邻基因</text>",
        lx + 82.0, C_NEI, lx + 103.0, C_DIM
    ));
    o.push_str(&arrow(lx + 178.0, 51.0, 1.0, C_FWD, 17.0));
    o.push_str(&format!(
        "<text x=\"{}\" y=\"55\" font-size=\"11\" fill=\"{}\">正向引物</text>",
        lx + 201.0, C_DIM
    ));
    o.push_str(&arrow(lx + 281.0, 51.0, -1.0, C_REV, 17.0));
    o.push_str(&format!(
        "<text x=\"{}\" y=\"55\" font-size=\"11\" fill=\"{}\">反向引物</text>",
        lx + 287.0, C_DIM
    ));

    // Axis
    o.push_str(&format!(
        "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"2.2\"/>",
        X0 - 10.0, Y_AXIS, X1 + 10.0, Y_AXIS, C_AXIS
    ));
    let step = choose_tick_step(span);
    let mut t = (lo / step + 1) * step;
    while t < hi {
        let x = x_fn(t);
        o.push_str(&format!(
            "<line x1=\"{:.1}\" y1=\"{}\" x2=\"{:.1}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"1\" opacity=\".55\"/>",
            x, Y_AXIS - 6.0, x, Y_AXIS + 6.0, C_AXIS
        ));
        t += step;
    }
    o.push_str(&format!(
        "<text x=\"{}\" y=\"{}\" font-size=\"10.5\" fill=\"{}\">{}</text>",
        X0 - 10.0, Y_AXIS + 30.0, C_TICK, fmt_pos(lo)
    ));
    o.push_str(&format!(
        "<text x=\"{}\" y=\"{}\" font-size=\"10.5\" fill=\"{}\" text-anchor=\"end\">{}</text>",
        X1 + 10.0, Y_AXIS + 30.0, C_TICK, fmt_pos(hi)
    ));

    let empty_blockers = HashSet::new();
    draw_genes(&mut o, &genes, lo, hi, &x_fn, Y_AXIS, &empty_blockers);

    // Intergenic gaps
    let mut gap_band = Band::new(1);
    for pair in genes.windows(2) {
        let (a, b) = (&pair[0], &pair[1]);
        let gap = b.start - a.end - 1;
        if gap <= 0 {
            continue;
        }
        let xa = x_fn(a.end);
        let xb = x_fn(b.start);
        if xb - xa < 52.0 {
            continue;
        }
        let gx = (xa + xb) / 2.0;
        let txt = if xb - xa >= 120.0 {
            format!("间隔 {}", fmt_kb(gap))
        } else {
            fmt_kb(gap)
        };
        if gap_band.put(gx - 30.0, gx + 30.0, 6.0) != 0 {
            continue;
        }
        o.push_str(&format!(
            "<line x1=\"{:.1}\" y1=\"181\" x2=\"{:.1}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"1\" stroke-dasharray=\"3.5 3.5\"/><text x=\"{:.1}\" y=\"192\" font-size=\"10\" text-anchor=\"middle\" fill=\"{}\" stroke=\"#FFFFFF\" stroke-width=\"3\" paint-order=\"stroke\">{}</text>",
            gx, gx, Y_AXIS + 5.0, C_DASH, gx, C_TICK, txt
        ));
    }

    // Primers
    let mut up = Band::new(2);
    let mut dn = Band::new(2);
    let plus = r.strand == "+";
    for k in PRIMER_ORDER {
        let c = &r.primers[k];
        let fwd = c.forward;
        let d = if plus { 1.0 } else { -1.0 } * if fwd { 1.0 } else { -1.0 };
        let x5 = x_fn(if fwd == plus { c.g_start } else { c.g_end });
        let ins = (k == "2R" && r.margin_2r < 0) || (k == "3F" && r.margin_3f < 0);
        let col = if ins {
            C_INS
        } else if fwd {
            C_FWD
        } else {
            C_REV
        };
        let twid = text_width(k, 11.5, true);
        let row = if fwd {
            up.put(x5 - twid / 2.0 - 8.0, x5 + twid / 2.0 + 16.0, 26.0)
        } else {
            dn.put(x5 - twid / 2.0 - 8.0, x5 + twid / 2.0 + 16.0, 26.0)
        };
        let ay = if fwd {
            124.0 - (row as f64) * 28.0
        } else {
            196.0 + (row as f64) * 26.0
        };
        o.push_str(&format!(
            "<g><title>{}  {}\n5′-{}-3′\n{}:{}–{}  Tm {:.1}℃  GC {:.1}%</title>",
            html_escape(k),
            html_escape(&r.gene),
            html_escape(c.full_seq()),
            html_escape(&r.seqid),
            fmt_num(c.g_start),
            fmt_num(c.g_end),
            c.tm,
            c.gc
        ));
        o.push_str(&arrow(x5, ay, d, col, 20.0));
        let ly = if fwd { ay - 12.0 } else { ay + 14.0 };
        o.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"11.5\" font-weight=\"700\" fill=\"{}\" text-anchor=\"middle\" stroke=\"#FFFFFF\" stroke-width=\"3\" paint-order=\"stroke\">{}</text>",
            x5, ly, col, k
        ));
        if ins {
            o.push_str(&format!(
                "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"4.2\" fill=\"{}\" stroke=\"#FFFFFF\" stroke-width=\"1.6\"/>",
                x5 + twid / 2.0 + 8.0, ly - 4.0, col
            ));
        }
        o.push_str("</g>");
    }

    // Scale bar
    let bar = if span > 6000.0 {
        1000
    } else if span > 2600.0 {
        500
    } else {
        250
    };
    let bpx = bar as f64 / span * (X1 - X0);
    o.push_str(&format!(
        "<line x1=\"{}\" y1=\"286\" x2=\"{:.1}\" y2=\"286\" stroke=\"{}\" stroke-width=\"2.2\"/><text x=\"{:.1}\" y=\"278\" font-size=\"10.5\" fill=\"{}\" text-anchor=\"middle\">{}</text><text x=\"{}\" y=\"286\" font-size=\"10.5\" fill=\"{}\" text-anchor=\"end\">箭头 = 引物延伸方向；箭头长度仅为示意，起点 = 引物 5′ 端；● = 伸入基因内部</text></svg>",
        X0, X0 + bpx, C_TICK, X0 + bpx / 2.0, C_TICK, fmt_kb(bar), X1, C_TICK
    ));
    o
}

pub fn build_outcome_svg(outcome: &DesignOutcome) -> String {
    match outcome {
        DesignOutcome::Ok(r) => build_svg(r, W_PX),
        DesignOutcome::Failed(f) => {
            if !f.miss && !f.seqid.is_empty() {
                build_failed_svg(f, W_PX)
            } else {
                String::new()
            }
        }
    }
}
