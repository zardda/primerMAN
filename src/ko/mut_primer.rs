use crate::ko::config::Config;
use crate::ko::engine::{design_gene, round_n, Primer};
use crate::ko::genome::{Gene, GenomeDataset};
use crate::ko::schematic::{fmt_num, html_escape};
use crate::ko::thermo::{rc, rc_bytes, ThermoCalc};
use anyhow::{bail, Result};
use indexmap::IndexMap;
use regex::Regex;
use serde::{Deserialize, Serialize};
use std::collections::HashSet;

pub const MUT_COLS: [&str; 22] = [
    "基因",
    "转录本",
    "引物",
    "突变",
    "蛋白变化",
    "序列",
    "突变标注",
    "长度",
    "重叠长度",
    "结合WT_Tm",
    "全长Tm",
    "配对ΔTm",
    "建议Ta",
    "GC%",
    "发夹",
    "自二聚",
    "方向",
    "染色体",
    "起始",
    "终止",
    "预期片段(bp)",
    "提示",
];

fn codon_aa(codon: &str) -> &'static str {
    match codon {
        "TTT" | "TTC" => "Phe",
        "TTA" | "TTG" | "CTT" | "CTC" | "CTA" | "CTG" => "Leu",
        "ATT" | "ATC" | "ATA" => "Ile",
        "ATG" => "Met",
        "GTT" | "GTC" | "GTA" | "GTG" => "Val",
        "TCT" | "TCC" | "TCA" | "TCG" | "AGT" | "AGC" => "Ser",
        "CCT" | "CCC" | "CCA" | "CCG" => "Pro",
        "ACT" | "ACC" | "ACA" | "ACG" => "Thr",
        "GCT" | "GCC" | "GCA" | "GCG" => "Ala",
        "TAT" | "TAC" => "Tyr",
        "TAA" | "TAG" | "TGA" => "*",
        "CAT" | "CAC" => "His",
        "CAA" | "CAG" => "Gln",
        "AAT" | "AAC" => "Asn",
        "AAA" | "AAG" => "Lys",
        "GAT" | "GAC" => "Asp",
        "GAA" | "GAG" => "Glu",
        "TGT" | "TGC" => "Cys",
        "TGG" => "Trp",
        "CGT" | "CGC" | "CGA" | "CGG" | "AGA" | "AGG" => "Arg",
        "GGT" | "GGC" | "GGA" | "GGG" => "Gly",
        _ => "?",
    }
}

pub fn codon_aa3(codon: &str) -> &'static str {
    match codon_aa(codon) {
        "*" => "Stop",
        x => x,
    }
}

pub fn codon_aa1(codon: &str) -> char {
    match codon {
        "TTT" | "TTC" => 'F',
        "TTA" | "TTG" | "CTT" | "CTC" | "CTA" | "CTG" => 'L',
        "ATT" | "ATC" | "ATA" => 'I',
        "ATG" => 'M',
        "GTT" | "GTC" | "GTA" | "GTG" => 'V',
        "TCT" | "TCC" | "TCA" | "TCG" | "AGT" | "AGC" => 'S',
        "CCT" | "CCC" | "CCA" | "CCG" => 'P',
        "ACT" | "ACC" | "ACA" | "ACG" => 'T',
        "GCT" | "GCC" | "GCA" | "GCG" => 'A',
        "TAT" | "TAC" => 'Y',
        "TAA" | "TAG" | "TGA" => '*',
        "CAT" | "CAC" => 'H',
        "CAA" | "CAG" => 'Q',
        "AAT" | "AAC" => 'N',
        "AAA" | "AAG" => 'K',
        "GAT" | "GAC" => 'D',
        "GAA" | "GAG" => 'E',
        "TGT" | "TGC" => 'C',
        "TGG" => 'W',
        "CGT" | "CGC" | "CGA" | "CGG" | "AGA" | "AGG" => 'R',
        "GGT" | "GGC" | "GGA" | "GGG" => 'G',
        _ => '?',
    }
}

pub fn aa_property_zh(aa1: char) -> &'static str {
    match aa1 {
        'A' | 'V' | 'I' | 'L' | 'M' | 'F' | 'W' | 'P' => "疏水/非极性",
        'G' | 'S' | 'T' | 'C' | 'Y' | 'N' | 'Q' => "极性不带电",
        'K' | 'R' | 'H' => "碱性(正电)",
        'D' | 'E' => "酸性(负电)",
        '*' => "终止密码子",
        _ => "未知",
    }
}

pub const ALL_AMINO_ACIDS: [(char, &str, &str, &str); 21] = [
    // Hydrophobic / Non-polar
    ('A', "Ala", "丙氨酸", "疏水/非极性"),
    ('V', "Val", "缬氨酸", "疏水/非极性"),
    ('L', "Leu", "亮氨酸", "疏水/非极性"),
    ('I', "Ile", "异亮氨酸", "疏水/非极性"),
    ('M', "Met", "甲硫氨酸", "疏水/非极性"),
    ('F', "Phe", "苯丙氨酸", "疏水/非极性"),
    ('W', "Trp", "色氨酸", "疏水/非极性"),
    ('P', "Pro", "脯氨酸", "疏水/非极性"),
    // Polar uncharged
    ('G', "Gly", "甘氨酸", "极性不带电"),
    ('S', "Ser", "丝氨酸", "极性不带电"),
    ('T', "Thr", "苏氨酸", "极性不带电"),
    ('C', "Cys", "半胱氨酸", "极性不带电"),
    ('Y', "Tyr", "酪氨酸", "极性不带电"),
    ('N', "Asn", "天冬酰胺", "极性不带电"),
    ('Q', "Gln", "谷氨酰胺", "极性不带电"),
    // Basic (positive)
    ('K', "Lys", "赖氨酸", "碱性(正电)"),
    ('R', "Arg", "精氨酸", "碱性(正电)"),
    ('H', "His", "组氨酸", "碱性(正电)"),
    // Acidic (negative)
    ('D', "Asp", "天冬氨酸", "酸性(负电)"),
    ('E', "Glu", "谷氨酸", "酸性(负电)"),
    // Stop
    ('*', "Stop", "终止密码子", "终止密码子"),
];

pub fn aa_info_by_1(aa1: char) -> Option<(char, &'static str, &'static str, &'static str)> {
    let u = aa1.to_ascii_uppercase();
    ALL_AMINO_ACIDS.iter().copied().find(|x| x.0 == u)
}

pub fn aa_token_to_aa1(tok: &str) -> Option<char> {
    let t = tok.trim();
    if t.is_empty() {
        return None;
    }
    if t == "*" {
        return Some('*');
    }
    let up = t.to_ascii_uppercase();
    if up == "STOP" || up == "TER" {
        return Some('*');
    }
    if up.len() == 1 {
        let ch = up.chars().next()?;
        return ALL_AMINO_ACIDS.iter().find(|x| x.0 == ch).map(|x| x.0);
    }
    if up.len() == 3 {
        return ALL_AMINO_ACIDS
            .iter()
            .find(|x| x.1.eq_ignore_ascii_case(t))
            .map(|x| x.0);
    }
    None
}

/// All synonymous codons for a given 1-letter amino acid (ordered by preferred eukaryotic usage).
pub fn codons_for_aa1(aa1: char) -> &'static [&'static str] {
    match aa1.to_ascii_uppercase() {
        'A' => &["GCC", "GCT", "GCA", "GCG"],
        'R' => &["CGC", "AGA", "CGT", "AGG", "CGG", "CGA"],
        'N' => &["AAC", "AAT"],
        'D' => &["GAC", "GAT"],
        'C' => &["TGC", "TGT"],
        'Q' => &["CAG", "CAA"],
        'E' => &["GAG", "GAA"],
        'G' => &["GGC", "GGT", "GGA", "GGG"],
        'H' => &["CAC", "CAT"],
        'I' => &["ATC", "ATT", "ATA"],
        'L' => &["CTG", "CTC", "CTT", "TTG", "TTA", "CTA"],
        'K' => &["AAG", "AAA"],
        'M' => &["ATG"],
        'F' => &["TTC", "TTT"],
        'P' => &["CCC", "CCT", "CCA", "CCG"],
        'S' => &["TCC", "TCT", "AGC", "AGT", "TCG", "TCA"],
        'T' => &["ACC", "ACT", "ACA", "ACG"],
        'W' => &["TGG"],
        'Y' => &["TAC", "TAT"],
        'V' => &["GTC", "GTG", "GTT", "GTA"],
        '*' => &["TAA", "TGA", "TAG"],
        _ => &[],
    }
}

/// Pick the synonymous codon for `target_aa1` requiring the fewest nucleotide changes from `wt_codon`
/// (excluding `wt_codon` itself), breaking ties by preferred codon order.
pub fn choose_best_codon_for_aa(wt_codon: &str, target_aa1: char) -> Option<(&'static str, usize)> {
    let wt = wt_codon.to_ascii_uppercase();
    let wb = wt.as_bytes();
    if wb.len() != 3 {
        return None;
    }
    let mut best: Option<(&'static str, usize)> = None;
    for &c in codons_for_aa1(target_aa1) {
        if c == wt {
            continue;
        }
        let cb = c.as_bytes();
        let hd = (0..3).filter(|&i| cb[i] != wb[i]).count();
        if best.map(|(_, bhd)| hd < bhd).unwrap_or(true) {
            best = Some((c, hd));
        }
    }
    best
}

pub fn translate_cds_1letter(cds: &[u8]) -> String {
    let mut out = String::with_capacity(cds.len() / 3);
    for chunk in cds.chunks_exact(3) {
        let c = String::from_utf8_lossy(chunk).to_ascii_uppercase();
        out.push(codon_aa1(&c));
    }
    out
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CodonComparison {
    pub codon_pos: usize,
    pub cds_start_1based: usize,
    pub wt_codon: String,
    pub mut_codon: String,
    pub wt_aa3: String,
    pub wt_aa1: char,
    pub mut_aa3: String,
    pub mut_aa1: char,
    pub is_mutated: bool,
    pub mut_offset_in_codon: Option<usize>,
    #[serde(default)]
    pub mut_offsets_in_codon: Vec<usize>,
    #[serde(default)]
    pub primer_f_bases: [Option<char>; 3],
    #[serde(default)]
    pub primer_r_comp_bases: [Option<char>; 3],
    #[serde(default)]
    pub primer_f_pos: [Option<usize>; 3],
    #[serde(default)]
    pub primer_mismatch_cds: [bool; 3],
}

impl CodonComparison {
    pub fn is_base_mutated(&self, offset: usize) -> bool {
        if !self.mut_offsets_in_codon.is_empty() {
            self.mut_offsets_in_codon.contains(&offset)
        } else {
            self.mut_offset_in_codon == Some(offset)
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MutSeqComparison {
    pub window_start_cds: usize,
    pub window_end_cds: usize,
    pub codons: Vec<CodonComparison>,
    pub wt_prop: String,
    pub mut_prop: String,
    #[serde(default)]
    pub primer_start_cds: usize,
    #[serde(default)]
    pub primer_end_cds: usize,
    #[serde(default)]
    pub primer_len: usize,
    #[serde(default)]
    pub primer_left_overhang: String,
    #[serde(default)]
    pub primer_right_overhang: String,
    #[serde(default)]
    pub crosses_intron: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TxSummary {
    pub tx: String,
    pub cds_len: i64,
    pub n_exons: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AaChange {
    pub codon_pos: usize,
    pub wt_codon: String,
    pub mut_codon: String,
    pub wt_aa: String,
    pub mut_aa: String,
    pub label: String,
    pub kind: String,
}

fn default_one() -> usize {
    1
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OverlapPair {
    pub seq_f: String,
    pub seq_r: String,
    pub left_len: usize,
    pub right_len: usize,
    pub g_start: i64,
    pub g_end: i64,
    #[serde(rename = "L")]
    pub len: usize,
    pub tm_full: f64,
    pub tm_wt_f: f64,
    pub tm_wt_r: f64,
    pub gc: f64,
    pub hp: f64,
    pub hd: f64,
    pub sc: f64,
    pub mark_f: String,
    pub mark_r: String,
    pub mut_idx_f: usize,
    pub mut_idx_r: usize,
    #[serde(default = "default_one")]
    pub mut_span_len: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OuterRef {
    pub name: String,
    pub seq: String,
    pub tm: f64,
    pub g_start: i64,
    pub g_end: i64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MutItem {
    pub idx: usize,
    pub name_f: String,
    pub name_r: String,
    pub pos: usize,
    pub wt: String,
    pub mut_base: String,
    pub mut_tag: String,
    pub g_pos: i64,
    pub aa: AaChange,
    pub splice_dist: i64,
    pub pair: OverlapPair,
    pub left_len: Option<i64>,
    pub right_len: Option<i64>,
    pub full_len: Option<i64>,
    pub dtm_left: Option<f64>,
    pub dtm_right: Option<f64>,
    pub ta_left: Option<f64>,
    pub ta_right: Option<f64>,
    pub f7: Option<OuterRef>,
    pub r8: Option<OuterRef>,
    pub notes: Vec<String>,
    #[serde(default)]
    pub candidates: Vec<OverlapPair>,
    #[serde(default)]
    pub seq_comparison: Option<MutSeqComparison>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MutResult {
    pub gene: String,
    pub tx: String,
    pub tx_list: Vec<TxSummary>,
    pub chrom: String,
    pub strand: String,
    pub start: i64,
    pub end: i64,
    pub cds_len: usize,
    pub segs: Vec<[i64; 2]>,
    pub global_notes: Vec<String>,
    pub items: Vec<MutItem>,
    pub f7: Option<OuterRef>,
    pub r8: Option<OuterRef>,
    pub svg: String,
    pub text: String,
    #[serde(default)]
    pub wt_cds: String,
    #[serde(default)]
    pub mut_cds_all: String,
    #[serde(default)]
    pub wt_protein: String,
    #[serde(default)]
    pub mut_protein_all: String,
}

pub fn list_cds_transcripts(g: &Gene) -> Vec<TxSummary> {
    let mut out = Vec::new();
    for tid in &g.tx {
        let Some(info) = g.tx_info.get(tid) else {
            continue;
        };
        if info.ttype.eq_ignore_ascii_case("lncrna") || info.cds.is_empty() {
            continue;
        }
        let cds_len: i64 = info.cds.iter().map(|&(s, e)| e - s + 1).sum();
        out.push(TxSummary {
            tx: tid.clone(),
            cds_len,
            n_exons: info.cds.len(),
        });
    }
    out.sort_by(|a, b| b.cds_len.cmp(&a.cds_len).then_with(|| a.tx.cmp(&b.tx)));
    out
}

struct CdsMap {
    chrom: String,
    strand: char,
    segs: Vec<(i64, i64)>,
    cds_seq: Vec<u8>,
    coords: Vec<i64>,
    is_atg: bool,
    mod3_ok: bool,
}

fn build_cds_map(ds: &GenomeDataset, g: &Gene, tid: &str) -> Result<CdsMap> {
    let Some(info) = g.tx_info.get(tid) else {
        bail!("转录本 {} 没有 CDS 注释", tid);
    };
    if info.cds.is_empty() {
        bail!("转录本 {} 没有 CDS 注释", tid);
    }
    let ch = ds
        .seqs
        .get(&g.seqid)
        .ok_or_else(|| anyhow::anyhow!("基因组 FASTA 中不存在 contig：{}", g.seqid))?;
    let mut segs = info.cds.clone();
    segs.sort_unstable();
    if g.strand == '-' {
        segs.reverse();
    }
    let mut cds_seq = Vec::new();
    let mut coords = Vec::new();
    for &(s, e) in &segs {
        let us = (s - 1).max(0) as usize;
        let ue = (e as usize).min(ch.len());
        if us >= ue {
            continue;
        }
        let slice = &ch[us..ue];
        if g.strand == '-' {
            cds_seq.extend_from_slice(&rc_bytes(slice));
            for p in (s..=e).rev() {
                coords.push(p);
            }
        } else {
            cds_seq.extend_from_slice(slice);
            for p in s..=e {
                coords.push(p);
            }
        }
    }
    let is_atg = cds_seq.starts_with(b"ATG");
    let mod3_ok = cds_seq.len() % 3 == 0;
    Ok(CdsMap {
        chrom: g.seqid.clone(),
        strand: g.strand,
        segs,
        cds_seq,
        coords,
        is_atg,
        mod3_ok,
    })
}

enum ParsedMut {
    BaseSub {
        pos: usize,
        wt: Option<char>,
        mut_base: char,
    },
    AaSub {
        codon_pos: usize,
        wt_aa1: Option<char>,
        target_aa1: char,
        forced_codon: Option<String>,
    },
}

struct ResolvedMut {
    pos: usize,
    span_len: usize,
    wt_subseq: String,
    mut_subseq: String,
    mut_tag: String,
    aa: AaChange,
}

fn parse_mutations(raw: &str) -> Result<Vec<ParsedMut>> {
    let re_base1 = Regex::new(r"^(\d+)([ACGTacgt])\s*(?:>|->|→|/)\s*([ACGTacgt])$").unwrap();
    let re_base2 = Regex::new(r"^(\d+)([ACGTacgt])$").unwrap();
    let re_aa_arrow = Regex::new(
        r"(?i)^(?:aa|codon)\s*(\d+)\s*(?:>|->|→|/)\s*([A-Za-z]{1,4}|\*)(?:\(([ACGTUacgtu]{3})\))?$",
    )
    .unwrap();
    let re_aa3 = Regex::new(
        r"(?i)^([A-Za-z]{3}|Stop|Ter|\*)(\d+)(?:>|->|→|/)?([A-Za-z]{3}|Stop|Ter|\*)(?:\(([ACGTUacgtu]{3})\))?$",
    )
    .unwrap();
    let re_aa1 = Regex::new(
        r"(?i)^([A-Za-z\*])(\d+)(?:>|->|→|/)?([A-Za-z\*])(?:\(([ACGTUacgtu]{3})\))?$",
    )
    .unwrap();

    let tokens: Vec<&str> = raw
        .split(|c: char| c.is_whitespace() || matches!(c, ',' | ';' | '，' | '；'))
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .collect();
    if tokens.is_empty() {
        bail!("请先输入 CDS 点突变位点或氨基酸突变（例如：125C>G、p.Ala42Lys、A42K 或 Q50*）");
    }
    let mut out = Vec::new();
    for tok in tokens {
        let is_p_prefix = tok.len() >= 2 && tok[..2].eq_ignore_ascii_case("p.");
        let t = if tok.len() >= 2
            && (tok[..2].eq_ignore_ascii_case("c.") || tok[..2].eq_ignore_ascii_case("p."))
        {
            &tok[2..]
        } else {
            tok
        };
        if !is_p_prefix {
            if let Some(cap) = re_base1.captures(t) {
                out.push(ParsedMut::BaseSub {
                    pos: cap[1].parse()?,
                    wt: Some(cap[2].to_ascii_uppercase().chars().next().unwrap()),
                    mut_base: cap[3].to_ascii_uppercase().chars().next().unwrap(),
                });
                continue;
            }
            if let Some(cap) = re_base2.captures(t) {
                out.push(ParsedMut::BaseSub {
                    pos: cap[1].parse()?,
                    wt: None,
                    mut_base: cap[2].to_ascii_uppercase().chars().next().unwrap(),
                });
                continue;
            }
        }
        if let Some(cap) = re_aa_arrow.captures(t) {
            let codon_pos: usize = cap[1].parse()?;
            let Some(target_aa1) = aa_token_to_aa1(&cap[2]) else {
                bail!("无法识别目标氨基酸「{}」", &cap[2]);
            };
            let forced_codon = cap
                .get(3)
                .map(|m| m.as_str().to_ascii_uppercase().replace('U', "T"));
            out.push(ParsedMut::AaSub {
                codon_pos,
                wt_aa1: None,
                target_aa1,
                forced_codon,
            });
            continue;
        }
        if let Some(cap) = re_aa3.captures(t) {
            let wt_aa1 = aa_token_to_aa1(&cap[1]);
            let target_aa1 = aa_token_to_aa1(&cap[3]);
            if let (Some(w), Some(tgt)) = (wt_aa1, target_aa1) {
                let codon_pos: usize = cap[2].parse()?;
                let forced_codon = cap
                    .get(4)
                    .map(|m| m.as_str().to_ascii_uppercase().replace('U', "T"));
                out.push(ParsedMut::AaSub {
                    codon_pos,
                    wt_aa1: Some(w),
                    target_aa1: tgt,
                    forced_codon,
                });
                continue;
            }
        }
        if let Some(cap) = re_aa1.captures(t) {
            let wt_aa1 = aa_token_to_aa1(&cap[1]);
            let target_aa1 = aa_token_to_aa1(&cap[3]);
            if let (Some(w), Some(tgt)) = (wt_aa1, target_aa1) {
                let codon_pos: usize = cap[2].parse()?;
                let forced_codon = cap
                    .get(4)
                    .map(|m| m.as_str().to_ascii_uppercase().replace('U', "T"));
                out.push(ParsedMut::AaSub {
                    codon_pos,
                    wt_aa1: Some(w),
                    target_aa1: tgt,
                    forced_codon,
                });
                continue;
            }
        }
        bail!(
            "无法识别突变格式「{}」（支持核苷酸如 125C>G / 125G，或氨基酸如 p.Ala42Lys / A42K / Q50* / p.Ala42Lys(AAG)）",
            tok
        );
    }
    Ok(out)
}

fn resolve_parsed_mut(cds_seq: &[u8], m: &ParsedMut, tx_name: &str) -> Result<ResolvedMut> {
    match m {
        ParsedMut::BaseSub { pos, wt, mut_base } => {
            let pos = *pos;
            if pos < 1 || pos > cds_seq.len() {
                bail!(
                    "突变位点 {} 超出 {} 的 CDS 长度范围（1–{} bp）",
                    pos,
                    tx_name,
                    cds_seq.len()
                );
            }
            let wt_base = cds_seq[pos - 1] as char;
            if let Some(expected_wt) = wt {
                if *expected_wt != wt_base {
                    bail!(
                        "第 {} 位参考碱基校验失败：{} 实际为 {}（你输入了 {}>{}），请核对序列或位点",
                        pos, tx_name, wt_base, expected_wt, mut_base
                    );
                }
            }
            if *mut_base == wt_base {
                bail!("第 {} 位原本就是 {}，没有发生突变", pos, wt_base);
            }
            let aa = aa_change(cds_seq, pos, *mut_base);
            Ok(ResolvedMut {
                pos,
                span_len: 1,
                wt_subseq: wt_base.to_string(),
                mut_subseq: mut_base.to_string(),
                mut_tag: format!("c.{}{}>{}", pos, wt_base, mut_base),
                aa,
            })
        }
        ParsedMut::AaSub {
            codon_pos,
            wt_aa1,
            target_aa1,
            forced_codon,
        } => {
            let total_codons = cds_seq.len() / 3;
            if *codon_pos < 1 || *codon_pos > total_codons {
                bail!(
                    "氨基酸位点 #{} 超出 {} 的蛋白长度范围（1–{} aa）",
                    codon_pos,
                    tx_name,
                    total_codons
                );
            }
            let c_start = (codon_pos - 1) * 3;
            let wt_codon = String::from_utf8_lossy(&cds_seq[c_start..c_start + 3]).to_ascii_uppercase();
            let actual_wt_aa1 = codon_aa1(&wt_codon);
            let actual_wt_aa3 = codon_aa3(&wt_codon);
            if let Some(expected) = wt_aa1 {
                if *expected != actual_wt_aa1 {
                    let exp3 = aa_info_by_1(*expected).map(|x| x.1).unwrap_or("?");
                    bail!(
                        "第 {} 位氨基酸校验失败：{} 实际为 {} ({}, {})（你输入了 {}），请核对转录本或位点",
                        codon_pos, tx_name, actual_wt_aa3, actual_wt_aa1, wt_codon, exp3
                    );
                }
            }
            let target_aa3 = aa_info_by_1(*target_aa1).map(|x| x.1).unwrap_or("?");
            let mut_codon = if let Some(fc) = forced_codon {
                if codon_aa1(fc) != *target_aa1 {
                    bail!(
                        "指定密码子 {} 编码 {}({})，与目标氨基酸 {}({}) 不一致",
                        fc,
                        codon_aa3(fc),
                        codon_aa1(fc),
                        target_aa3,
                        target_aa1
                    );
                }
                if *fc == wt_codon {
                    bail!("第 {} 位密码子原本就是 {}", codon_pos, wt_codon);
                }
                fc.clone()
            } else if *target_aa1 == actual_wt_aa1 {
                bail!(
                    "第 {} 位原本就是 {} ({}, {})，请选择不同的目标氨基酸（或指定同义密码子）",
                    codon_pos, actual_wt_aa3, actual_wt_aa1, wt_codon
                );
            } else {
                let Some((best, _)) = choose_best_codon_for_aa(&wt_codon, *target_aa1) else {
                    bail!("无法为目标氨基酸 {}({}) 选择替换密码子", target_aa3, target_aa1);
                };
                best.to_string()
            };

            let wb = wt_codon.as_bytes();
            let mb = mut_codon.as_bytes();
            let diffs: Vec<usize> = (0..3).filter(|&i| wb[i] != mb[i]).collect();
            let first = *diffs.first().unwrap_or(&0);
            let last = *diffs.last().unwrap_or(&first);
            let span_len = last - first + 1;
            let pos = c_start + first + 1;
            let wt_subseq = wt_codon[first..=last].to_string();
            let mut_subseq = mut_codon[first..=last].to_string();

            let wt_aa_lbl = codon_aa(&wt_codon);
            let mut_aa_lbl = codon_aa(&mut_codon);
            let (kind, label) = if wt_aa_lbl == mut_aa_lbl {
                (
                    "synonymous",
                    format!("p.{}{}=（{}→{}，同义替换）", wt_aa_lbl, codon_pos, wt_codon, mut_codon),
                )
            } else if mut_aa_lbl == "*" {
                (
                    "nonsense",
                    format!("p.{}{}*（{}→{}，无义/终止）", wt_aa_lbl, codon_pos, wt_codon, mut_codon),
                )
            } else if wt_aa_lbl == "*" {
                (
                    "stop_loss",
                    format!("p.*{}{}（{}→{}，终止密码子丢失）", codon_pos, mut_aa_lbl, wt_codon, mut_codon),
                )
            } else {
                (
                    "missense",
                    format!(
                        "p.{}{}{}（{}→{}，{} bp 替换）",
                        wt_aa_lbl, codon_pos, mut_aa_lbl, wt_codon, mut_codon, diffs.len()
                    ),
                )
            };

            let mut_tag = if span_len == 1 {
                format!("p.{}{}{} (c.{}{}>{})", actual_wt_aa3, codon_pos, target_aa3, pos, wt_subseq, mut_subseq)
            } else {
                format!(
                    "p.{}{}{} (c.{}_{}{}>{})",
                    actual_wt_aa3,
                    codon_pos,
                    target_aa3,
                    pos,
                    pos + span_len - 1,
                    wt_subseq,
                    mut_subseq
                )
            };

            Ok(ResolvedMut {
                pos,
                span_len,
                wt_subseq,
                mut_subseq,
                mut_tag,
                aa: AaChange {
                    codon_pos: *codon_pos,
                    wt_codon,
                    mut_codon,
                    wt_aa: wt_aa_lbl.to_string(),
                    mut_aa: mut_aa_lbl.to_string(),
                    label,
                    kind: kind.to_string(),
                },
            })
        }
    }
}

fn aa_change(cds_seq: &[u8], pos: usize, mut_base: char) -> AaChange {
    let c_idx = (pos - 1) / 3;
    let offset = (pos - 1) % 3;
    let c_start = c_idx * 3;
    if c_start + 3 > cds_seq.len() {
        return AaChange {
            codon_pos: c_idx + 1,
            wt_codon: String::new(),
            mut_codon: String::new(),
            wt_aa: String::new(),
            mut_aa: String::new(),
            label: "（CDS 末尾不完整密码子）".to_string(),
            kind: "partial".to_string(),
        };
    }
    let wt_c = String::from_utf8_lossy(&cds_seq[c_start..c_start + 3]).into_owned();
    let mut mut_bytes = wt_c.as_bytes().to_vec();
    mut_bytes[offset] = mut_base as u8;
    let mut_c = String::from_utf8(mut_bytes).unwrap();
    let wt_aa = codon_aa(&wt_c);
    let mut_aa = codon_aa(&mut_c);
    let (kind, label) = if wt_aa == mut_aa {
        (
            "synonymous",
            format!("p.{}{}=（{}→{}，同义突变）", wt_aa, c_idx + 1, wt_c, mut_c),
        )
    } else if mut_aa == "*" {
        (
            "nonsense",
            format!("p.{}{}*（{}→{}，无义/终止）", wt_aa, c_idx + 1, wt_c, mut_c),
        )
    } else if wt_aa == "*" {
        (
            "stop_loss",
            format!(
                "p.*{}{}（{}→{}，终止密码子丢失）",
                c_idx + 1, mut_aa, wt_c, mut_c
            ),
        )
    } else {
        (
            "missense",
            format!("p.{}{}{}（{}→{}）", wt_aa, c_idx + 1, mut_aa, wt_c, mut_c),
        )
    };
    AaChange {
        codon_pos: c_idx + 1,
        wt_codon: wt_c,
        mut_codon: mut_c,
        wt_aa: wt_aa.to_string(),
        mut_aa: mut_aa.to_string(),
        label,
        kind: kind.to_string(),
    }
}

fn highlight_span(seq: &str, idx: usize, span_len: usize) -> String {
    let end = (idx + span_len).min(seq.len());
    format!(
        "{}[{}]{}",
        seq[..idx].to_ascii_lowercase(),
        seq[idx..end].to_ascii_uppercase(),
        seq[end..].to_ascii_lowercase()
    )
}

fn splice_dist(segs: &[(i64, i64)], g_pos: i64) -> i64 {
    for &(s, e) in segs {
        if s <= g_pos && g_pos <= e {
            return (g_pos - s).min(e - g_pos);
        }
    }
    999
}

fn has_run_5(s: &str) -> bool {
    let b = s.as_bytes();
    b.windows(5)
        .any(|w| matches!(w[0], b'A' | b'C' | b'G' | b'T') && w.iter().all(|&x| x == w[0]))
}

fn build_mut_seq_comparison(
    cds_seq: &[u8],
    pos: usize,
    mut_subseq: &str,
    pair: &OverlapPair,
) -> Option<MutSeqComparison> {
    if pos == 0 || pos > cds_seq.len() || cds_seq.len() < 3 {
        return None;
    }
    let total_codons = cds_seq.len() / 3;
    let c_idx = (pos - 1) / 3;
    if c_idx >= total_codons {
        return None;
    }
    let mut_bytes_span: Vec<u8> = mut_subseq.bytes().map(|b| b.to_ascii_uppercase()).collect();
    let span_len = mut_bytes_span.len().max(1);

    let seq_f_bytes: Vec<u8> = pair.seq_f.bytes().map(|b| b.to_ascii_uppercase()).collect();
    let rev_r_bytes: Vec<u8> = pair
        .seq_r
        .bytes()
        .rev()
        .map(|b| b.to_ascii_uppercase())
        .collect();
    let primer_len = seq_f_bytes.len();
    // 0-based index of `pos` inside `pair.seq_f`
    let mut_idx_f0 = pair.left_len.min(primer_len.saturating_sub(1));

    let signed_start = pos as isize - mut_idx_f0 as isize;
    let signed_end = pos as isize + (primer_len.saturating_sub(1 + mut_idx_f0)) as isize;

    let mut primer_left_overhang = String::new();
    let mut primer_right_overhang = String::new();
    for (pi, &b) in seq_f_bytes.iter().enumerate() {
        let cds_p = pos as isize + (pi as isize - mut_idx_f0 as isize);
        if cds_p < 1 {
            primer_left_overhang.push(b as char);
        } else if cds_p > cds_seq.len() as isize {
            primer_right_overhang.push(b as char);
        }
    }

    let primer_start_cds = signed_start.max(1) as usize;
    let primer_end_cds = signed_end.min(cds_seq.len() as isize).max(1) as usize;

    let start_c = ((primer_start_cds - 1) / 3).min(c_idx);
    let end_c = (((primer_end_cds - 1) / 3) + 1)
        .max(c_idx + 1)
        .min(total_codons); // exclusive

    let mut codons = Vec::with_capacity(end_c.saturating_sub(start_c));
    let mut wt_prop = String::new();
    let mut mut_prop = String::new();
    let mut crosses_intron = false;

    for ci in start_c..end_c {
        let b0 = ci * 3;
        let wt_c = String::from_utf8_lossy(&cds_seq[b0..b0 + 3]).to_ascii_uppercase();
        let wb = wt_c.as_bytes();
        let mut mb = wb.to_vec();
        let mut mut_offsets_in_codon = Vec::new();
        for k in 0..3 {
            let cds_1 = b0 + k + 1;
            if cds_1 >= pos && cds_1 < pos + span_len {
                let nb = mut_bytes_span[cds_1 - pos];
                if nb != mb[k] {
                    mb[k] = nb;
                    mut_offsets_in_codon.push(k);
                }
            }
        }
        let is_mut = !mut_offsets_in_codon.is_empty() || ci == c_idx;
        let mut_c = String::from_utf8_lossy(&mb).into_owned();
        let mut_c_bytes = mut_c.as_bytes();
        let wt_aa3 = codon_aa(&wt_c).to_string();
        let wt_aa1 = codon_aa1(&wt_c);
        let mut_aa3 = codon_aa(&mut_c).to_string();
        let mut_aa1 = codon_aa1(&mut_c);
        if ci == c_idx {
            wt_prop = aa_property_zh(wt_aa1).to_string();
            mut_prop = aa_property_zh(mut_aa1).to_string();
        }

        let mut primer_f_bases = [None; 3];
        let mut primer_r_comp_bases = [None; 3];
        let mut primer_f_pos = [None; 3];
        let mut primer_mismatch_cds = [false; 3];

        for k in 0..3 {
            let cds_1 = b0 + k + 1;
            let p_idx = mut_idx_f0 as isize + (cds_1 as isize - pos as isize);
            if p_idx >= 0 && (p_idx as usize) < primer_len {
                let pi = p_idx as usize;
                let fb = seq_f_bytes[pi];
                primer_f_bases[k] = Some(fb as char);
                if let Some(&rb) = rev_r_bytes.get(pi) {
                    primer_r_comp_bases[k] = Some(rb as char);
                }
                primer_f_pos[k] = Some(pi + 1);
                if fb != mut_c_bytes[k] {
                    primer_mismatch_cds[k] = true;
                    crosses_intron = true;
                }
            }
        }

        codons.push(CodonComparison {
            codon_pos: ci + 1,
            cds_start_1based: b0 + 1,
            wt_codon: wt_c,
            mut_codon: mut_c,
            wt_aa3,
            wt_aa1,
            mut_aa3,
            mut_aa1,
            is_mutated: is_mut,
            mut_offset_in_codon: mut_offsets_in_codon.first().copied(),
            mut_offsets_in_codon,
            primer_f_bases,
            primer_r_comp_bases,
            primer_f_pos,
            primer_mismatch_cds,
        });
    }

    Some(MutSeqComparison {
        window_start_cds: start_c * 3 + 1,
        window_end_cds: end_c * 3,
        codons,
        wt_prop,
        mut_prop,
        primer_start_cds,
        primer_end_cds,
        primer_len,
        primer_left_overhang,
        primer_right_overhang,
        crosses_intron,
    })
}

fn pick_overlap_candidates(
    ch: &[u8],
    g_pos: i64,
    strand: char,
    mut_subseq: &str,
    thermo: &ThermoCalc,
    target_tm_f: f64,
    target_tm_r: f64,
) -> Result<(OverlapPair, Vec<OverlapPair>)> {
    let n_ch = ch.len() as i64;
    let span_len = mut_subseq.len().max(1);
    let mut all: Vec<OverlapPair> = Vec::new();

    for fl_l in 10..=21usize {
        for fl_r in 10..=21usize {
            if fl_l.abs_diff(fl_r) > 3 {
                continue;
            }
            let (gs, ge, wt_win_bytes) = if strand == '+' {
                let gs = g_pos - fl_l as i64;
                let ge = g_pos + (span_len as i64 - 1) + fl_r as i64;
                if gs < 1 || ge > n_ch {
                    continue;
                }
                (gs, ge, ch[(gs - 1) as usize..ge as usize].to_vec())
            } else {
                let gs = g_pos - (span_len as i64 - 1) - fl_r as i64;
                let ge = g_pos + fl_l as i64;
                if gs < 1 || ge > n_ch {
                    continue;
                }
                (gs, ge, rc_bytes(&ch[(gs - 1) as usize..ge as usize]))
            };
            if wt_win_bytes.contains(&b'N') {
                continue;
            }
            let wt_win = String::from_utf8(wt_win_bytes)?;
            let seq_f = format!(
                "{}{}{}",
                &wt_win[..fl_l],
                mut_subseq,
                &wt_win[fl_l + span_len..]
            );
            let seq_r = rc(&seq_f);
            let tm_f = thermo.tm(&seq_f);
            let wt_rc = rc(&wt_win);
            let tm_wt_f = thermo.thetero(&seq_f, &wt_rc);
            let tm_wt_r = thermo.thetero(&seq_r, &wt_win);
            let gc_cnt = seq_f.bytes().filter(|&b| b == b'G' || b == b'C').count();
            let gc = 100.0 * (gc_cnt as f64) / (seq_f.len() as f64);
            let hp = thermo.dhairpin(&seq_f);
            let hd = thermo.dhomodim(&seq_f);

            let df = tm_wt_f - (target_tm_f + 0.5);
            let dr = tm_wt_r - (target_tm_r + 0.5);
            let mut sc = df.abs() * 2.8 + dr.abs() * 2.8;
            if tm_wt_f < target_tm_f - 1.5 {
                sc += (target_tm_f - 1.5 - tm_wt_f) * 3.0;
            }
            if tm_wt_r < target_tm_r - 1.5 {
                sc += (target_tm_r - 1.5 - tm_wt_r) * 3.0;
            }
            sc += (fl_l.abs_diff(fl_r) as f64) * 1.4;
            sc += (11.0 - fl_l.min(fl_r) as f64).max(0.0) * 5.0;
            sc += (-hp - 2.0).max(0.0) * 3.0 + (-hd - 6.0).max(0.0) * 1.4;
            if has_run_5(&seq_f) {
                sc += 18.0;
            }
            for s_end in [&seq_f, &seq_r] {
                let b = s_end.as_bytes();
                if matches!(b.last(), Some(b'G' | b'C')) {
                    sc -= 1.0;
                }
                let t5 = b.len().saturating_sub(5);
                if b[t5..].iter().filter(|&&x| x == b'G' || x == b'C').count() >= 4 {
                    sc += 4.5;
                }
            }
            all.push(OverlapPair {
                mark_f: highlight_span(&seq_f, fl_l, span_len),
                mark_r: highlight_span(&seq_r, fl_r, span_len),
                len: seq_f.len(),
                seq_f,
                seq_r,
                left_len: fl_l,
                right_len: fl_r,
                g_start: gs,
                g_end: ge,
                tm_full: round_n(tm_f, 1),
                tm_wt_f: round_n(tm_wt_f, 1),
                tm_wt_r: round_n(tm_wt_r, 1),
                gc: round_n(gc, 1),
                hp: round_n(hp, 2),
                hd: round_n(hd, 2),
                sc,
                mut_idx_f: fl_l + 1,
                mut_idx_r: fl_r + 1,
                mut_span_len: span_len,
            });
        }
    }
    if all.is_empty() {
        bail!("突变位点附近序列含 N 或靠近染色体末端，无法设计等长重叠引物");
    }
    all.sort_by(|a, b| a.sc.partial_cmp(&b.sc).unwrap_or(std::cmp::Ordering::Equal));
    let mut seen = HashSet::new();
    let mut top = Vec::with_capacity(12);
    for cand in all {
        if seen.insert(cand.seq_f.clone()) {
            top.push(cand);
            if top.len() >= 12 {
                break;
            }
        }
    }
    let best = top[0].clone();
    Ok((best, top))
}

fn get_outer_78(
    ds: &GenomeDataset,
    g: &Gene,
    cfg: &Config,
    thermo: &ThermoCalc,
    gid: &str,
    outer_cache: Option<&IndexMap<String, Primer>>,
) -> (Option<OuterRef>, Option<OuterRef>, String) {
    if let Some(cache) = outer_cache {
        if let (Some(f7), Some(r8)) = (cache.get("7F"), cache.get("8R")) {
            return (
                Some(OuterRef {
                    name: "7F".to_string(),
                    seq: f7.seq.clone(),
                    tm: round_n(f7.tm, 1),
                    g_start: f7.g_start,
                    g_end: f7.g_end,
                }),
                Some(OuterRef {
                    name: "8R".to_string(),
                    seq: r8.seq.clone(),
                    tm: round_n(r8.tm, 1),
                    g_start: r8.g_start,
                    g_end: r8.g_end,
                }),
                String::new(),
            );
        }
    }
    match design_gene(ds, g, cfg, thermo, gid, Some(&cfg.marker), &HashSet::new()) {
        Ok(r) => {
            let f7 = &r.primers["7F"];
            let r8 = &r.primers["8R"];
            (
                Some(OuterRef {
                    name: "7F".to_string(),
                    seq: f7.seq.clone(),
                    tm: round_n(f7.tm, 1),
                    g_start: f7.g_start,
                    g_end: f7.g_end,
                }),
                Some(OuterRef {
                    name: "8R".to_string(),
                    seq: r8.seq.clone(),
                    tm: round_n(r8.tm, 1),
                    g_start: r8.g_start,
                    g_end: r8.g_end,
                }),
                String::new(),
            )
        }
        Err(e) => {
            let short = e.message.lines().next().unwrap_or("");
            let short_clip: String = short.chars().take(60).collect();
            (
                None,
                None,
                format!("未能自动获取 7F/8R（{}），仅输出 Mut-F / Mut-R", short_clip),
            )
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TranscriptCdsPreview {
    pub gene: String,
    pub tx: String,
    pub chrom: String,
    pub strand: String,
    pub start: i64,
    pub end: i64,
    pub cds_seq: String,
    pub protein_1letter: String,
    pub is_atg: bool,
    pub mod3_ok: bool,
    pub from_custom_cds: bool,
}

/// Resolve either a gene ID / alias OR a direct transcript ID (e.g. `FG2G33560T1`).
/// Returns `(gene_id, matched_transcript_opt)`.
pub fn resolve_gene_or_transcript(ds: &GenomeDataset, id_raw: &str) -> Option<(String, Option<String>)> {
    let q = id_raw.trim();
    if q.is_empty() {
        return None;
    }
    let q_up = q.to_ascii_uppercase();
    // Check exact transcript ID match first before returning a bare gene ID
    // (ds.resolve() strips transcript suffixes such as T0).
    if let Some(gid) = ds.resolve(q) {
        if let Some(g) = ds.genes.get(&gid) {
            if let Some(tid) = g.tx.iter().find(|t| t.to_ascii_uppercase() == q_up) {
                return Some((gid, Some(tid.clone())));
            }
        }
        return Some((gid, None));
    }
    for (gid, g) in &ds.genes {
        if let Some(tid) = g.tx.iter().find(|t| t.to_ascii_uppercase() == q_up) {
            return Some((gid.clone(), Some(tid.clone())));
        }
    }
    None
}

/// Load a transcript's spliced CDS and translated 1-letter protein directly from the active genome
/// for interactive DNA/protein alignment viewing and manual/automatic primer design.
pub fn load_transcript_cds_preview(
    ds: &GenomeDataset,
    id_raw: &str,
    tx_override: Option<&str>,
) -> Result<(TranscriptCdsPreview, Vec<TxSummary>)> {
    let Some((gid, resolved_tx)) = resolve_gene_or_transcript(ds, id_raw) else {
        bail!("未找到基因或转录本 {}（可输入基因号、转录本号，或直接粘贴 CDS 序列）", id_raw.trim());
    };
    let g = &ds.genes[&gid];
    let tx_list = list_cds_transcripts(g);
    if tx_list.is_empty() {
        bail!("基因 {} 没有非 lncRNA 的 CDS 编码注释", gid);
    }
    let chosen_tx = tx_override
        .filter(|t| !t.is_empty() && tx_list.iter().any(|x| x.tx == *t))
        .map(|s| s.to_string())
        .or_else(|| resolved_tx.filter(|t| tx_list.iter().any(|x| x.tx == *t)))
        .unwrap_or_else(|| tx_list[0].tx.clone());
    let cmap = build_cds_map(ds, g, &chosen_tx)?;
    let cds_seq = String::from_utf8_lossy(&cmap.cds_seq).to_ascii_uppercase();
    let protein_1letter = translate_cds_1letter(&cmap.cds_seq);
    Ok((
        TranscriptCdsPreview {
            gene: gid,
            tx: chosen_tx,
            chrom: cmap.chrom,
            strand: cmap.strand.to_string(),
            start: g.start,
            end: g.end,
            cds_seq,
            protein_1letter,
            is_atg: cmap.is_atg,
            mod3_ok: cmap.mod3_ok,
            from_custom_cds: false,
        },
        tx_list,
    ))
}

/// Strip FASTA header lines, whitespace, and digits, converting U->T and keeping A/C/G/T/N.
pub fn sanitize_cds_input(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for line in raw.lines() {
        let t = line.trim();
        if t.starts_with('>') {
            continue;
        }
        for b in t.bytes() {
            match b.to_ascii_uppercase() {
                b'A' | b'C' | b'G' | b'T' | b'N' => out.push(b.to_ascii_uppercase() as char),
                b'U' => out.push('T'),
                _ => {}
            }
        }
    }
    out
}

/// Design overlap-extension point mutation primers directly from a pasted or imported
/// transcript CDS sequence (no genome dataset required).
pub fn design_mutations_from_cds(
    name: &str,
    tx_label: &str,
    cds_raw: &str,
    muts_raw: &str,
    thermo: &ThermoCalc,
) -> Result<MutResult> {
    let cds_clean = sanitize_cds_input(cds_raw);
    if cds_clean.len() < 30 {
        bail!(
            "转录本 CDS 序列过短（当前 {} bp，至少需要 30 bp 才能设计重叠点突变引物）",
            cds_clean.len()
        );
    }
    let cds_bytes = cds_clean.as_bytes().to_vec();
    let muts = parse_mutations(muts_raw)?;
    let gene_name = if name.trim().is_empty() {
        "CustomCDS".to_string()
    } else {
        name.trim().to_string()
    };
    let chosen_tx = if tx_label.trim().is_empty() {
        format!("{}_CDS", gene_name)
    } else {
        tx_label.trim().to_string()
    };

    let mut global_notes = vec![
        "基于直接输入的转录本 CDS 序列设计等长重叠点突变引物（Mut-F / Mut-R）；如需外侧引物 7F/8R 可在卡片下拉菜单中从引物库指定".to_string(),
    ];
    if !cds_bytes.starts_with(b"ATG") {
        global_notes.push("提示：该转录本 CDS 不以 ATG 开头，请核实阅读框起始位置".to_string());
    }
    if cds_bytes.len() % 3 != 0 {
        global_notes.push(format!(
            "提示：CDS 长度（{} bp）非 3 的倍数，蛋白翻译结果仅供参考",
            cds_bytes.len()
        ));
    }

    let mut mut_cds_bytes = cds_bytes.clone();
    let mut items = Vec::with_capacity(muts.len());

    for (idx0, m) in muts.iter().enumerate() {
        let idx = idx0 + 1;
        let rm = resolve_parsed_mut(&cds_bytes, m, &chosen_tx)?;
        let pos = rm.pos;
        for (off, &b) in rm.mut_subseq.as_bytes().iter().enumerate() {
            mut_cds_bytes[pos - 1 + off] = b.to_ascii_uppercase();
        }
        let g_pos = pos as i64;
        let (pair, candidates) =
            pick_overlap_candidates(&cds_bytes, g_pos, '+', &rm.mut_subseq, thermo, 60.0, 60.0)?;
        let seq_comparison = build_mut_seq_comparison(&cds_bytes, pos, &rm.mut_subseq, &pair);

        let mut notes = Vec::new();
        if rm.aa.kind == "nonsense" {
            notes.push("产生提前终止密码子".to_string());
        }
        if rm.aa.kind == "synonymous" {
            notes.push("同义突变（不改变氨基酸）".to_string());
        }
        if pair.hp <= -4.0 {
            notes.push(format!("发夹 ΔG={:.2} 偏强，建议关注退火", pair.hp));
        }
        if pair.hd <= -9.0 {
            notes.push(format!("自二聚 ΔG={:.2} 偏强，建议 PAGE 纯化", pair.hd));
        }

        let name_f = if muts.len() > 1 {
            format!("Mut{}-F", idx)
        } else {
            "Mut-F".to_string()
        };
        let name_r = if muts.len() > 1 {
            format!("Mut{}-R", idx)
        } else {
            "Mut-R".to_string()
        };
        items.push(MutItem {
            idx,
            name_f,
            name_r,
            pos,
            wt: rm.wt_subseq,
            mut_base: rm.mut_subseq,
            mut_tag: rm.mut_tag,
            g_pos,
            aa: rm.aa,
            splice_dist: 999,
            pair,
            left_len: None,
            right_len: None,
            full_len: None,
            dtm_left: None,
            dtm_right: None,
            ta_left: None,
            ta_right: None,
            f7: None,
            r8: None,
            notes,
            candidates,
            seq_comparison,
        });
    }

    let wt_cds = cds_clean;
    let mut_cds_all = String::from_utf8_lossy(&mut_cds_bytes).to_ascii_uppercase();
    let wt_protein = translate_cds_1letter(&cds_bytes);
    let mut_protein_all = translate_cds_1letter(&mut_cds_bytes);
    let cds_len = cds_bytes.len();

    let mut res = MutResult {
        gene: gene_name,
        tx: chosen_tx.clone(),
        tx_list: vec![TxSummary {
            tx: chosen_tx,
            cds_len: cds_len as i64,
            n_exons: 1,
        }],
        chrom: "CustomCDS".to_string(),
        strand: "+".to_string(),
        start: 1,
        end: cds_len as i64,
        cds_len,
        segs: vec![[1, cds_len as i64]],
        global_notes,
        items,
        f7: None,
        r8: None,
        svg: String::new(),
        text: String::new(),
        wt_cds,
        mut_cds_all,
        wt_protein,
        mut_protein_all,
    };
    res.svg = build_mut_svg(&res, 1000);
    res.text = render_mut(&res);
    Ok(res)
}

pub fn design_mutations(
    ds: &GenomeDataset,
    cfg: &Config,
    thermo: &ThermoCalc,
    gid_raw: &str,
    muts_raw: &str,
    tx: Option<&str>,
    outer_78: Option<&IndexMap<String, Primer>>,
) -> Result<MutResult> {
    let Some((gid, resolved_tx)) = resolve_gene_or_transcript(ds, gid_raw) else {
        bail!("未找到基因或转录本 {}（请检查编号，或改用别名/直接粘贴 CDS）", gid_raw.trim());
    };
    let g = &ds.genes[&gid];
    let tx_list = list_cds_transcripts(g);
    if tx_list.is_empty() {
        bail!("基因 {} 没有非 lncRNA 的 CDS 编码注释，无法按 CDS 位点设计", gid);
    }
    let chosen_tx = tx
        .filter(|t| !t.is_empty() && tx_list.iter().any(|x| x.tx == *t))
        .map(|s| s.to_string())
        .or_else(|| resolved_tx.filter(|t| tx_list.iter().any(|x| x.tx == *t)))
        .unwrap_or_else(|| tx_list[0].tx.clone());
    let cmap = build_cds_map(ds, g, &chosen_tx)?;
    let ch = &ds.seqs[&cmap.chrom];
    let muts = parse_mutations(muts_raw)?;

    let (f7, r8, outer_note) = get_outer_78(ds, g, cfg, thermo, &gid, outer_78);
    let strand = cmap.strand;
    let mut global_notes = Vec::new();
    if tx_list.len() > 1 {
        global_notes.push(format!(
            "该基因有 {} 条 CDS 异构体，当前使用 {}（{} bp）",
            tx_list.len(),
            chosen_tx,
            cmap.cds_seq.len()
        ));
    }
    if !cmap.is_atg {
        global_notes.push("提示：该转录本 CDS 不以 ATG 开头，请核实注释起始位置".to_string());
    }
    if !cmap.mod3_ok {
        global_notes.push(format!(
            "提示：CDS 长度（{} bp）非 3 的倍数，蛋白翻译结果仅供参考",
            cmap.cds_seq.len()
        ));
    }
    if !outer_note.is_empty() {
        global_notes.push(outer_note);
    }

    let wt_cds = String::from_utf8_lossy(&cmap.cds_seq).to_ascii_uppercase();
    let mut mut_cds_bytes = cmap.cds_seq.clone();

    let mut items = Vec::with_capacity(muts.len());
    for (idx0, m) in muts.iter().enumerate() {
        let idx = idx0 + 1;
        let rm = resolve_parsed_mut(&cmap.cds_seq, m, &chosen_tx)?;
        let pos = rm.pos;
        if rm.span_len > 1 {
            let g0 = cmap.coords[pos - 1];
            let g_end = cmap.coords[pos - 1 + rm.span_len - 1];
            if (g_end - g0).abs() != (rm.span_len as i64 - 1) {
                bail!(
                    "氨基酸位点 #{} 的多碱基密码子跨越了内含子剪接边界，请改用「直接粘贴 CDS 序列」设计",
                    rm.aa.codon_pos
                );
            }
        }
        for (off, &b) in rm.mut_subseq.as_bytes().iter().enumerate() {
            mut_cds_bytes[pos - 1 + off] = b.to_ascii_uppercase();
        }
        let g_pos = cmap.coords[pos - 1];
        let tgt_f = r8.as_ref().map(|x| round_n(x.tm, 1)).unwrap_or(60.0);
        let tgt_r = f7.as_ref().map(|x| round_n(x.tm, 1)).unwrap_or(60.0);
        let (pair, candidates) =
            pick_overlap_candidates(ch, g_pos, strand, &rm.mut_subseq, thermo, tgt_f, tgt_r)?;
        let seq_comparison = build_mut_seq_comparison(&cmap.cds_seq, pos, &rm.mut_subseq, &pair);
        let sd = splice_dist(&cmap.segs, g_pos);
        let mut notes = Vec::new();
        if sd <= 5 {
            notes.push(format!(
                "距外显子–内含子边界仅 {} bp，引物已按基因组 DNA（含内含子）设计，请留意剪接影响",
                sd
            ));
        }
        if rm.aa.kind == "nonsense" {
            notes.push("产生提前终止密码子".to_string());
        }
        if rm.aa.kind == "synonymous" {
            notes.push("同义突变（不改变氨基酸）".to_string());
        }
        if pair.hp <= -4.0 {
            notes.push(format!("发夹 ΔG={:.2} 偏强，建议关注退火", pair.hp));
        }
        if pair.hd <= -9.0 {
            notes.push(format!("自二聚 ΔG={:.2} 偏强，建议 PAGE 纯化", pair.hd));
        }

        let (mut left_len, mut right_len, mut full_len) = (None, None, None);
        let (mut dtm_left, mut dtm_right, mut ta_left, mut ta_right) = (None, None, None, None);
        if let (Some(ref f7r), Some(ref r8r)) = (&f7, &r8) {
            let (f7_5, r8_5, mf_5, mr_5) = if strand == '+' {
                (f7r.g_start, r8r.g_end, pair.g_start, pair.g_end)
            } else {
                (f7r.g_end, r8r.g_start, pair.g_end, pair.g_start)
            };
            left_len = Some((mr_5 - f7_5).abs() + 1);
            right_len = Some((r8_5 - mf_5).abs() + 1);
            full_len = Some((r8_5 - f7_5).abs() + 1);
            let dl = round_n(pair.tm_wt_r - f7r.tm, 1);
            let dr = round_n(pair.tm_wt_f - r8r.tm, 1);
            dtm_left = Some(dl);
            dtm_right = Some(dr);
            ta_left = Some(round_n(f7r.tm.min(pair.tm_wt_r) - 2.5, 1));
            ta_right = Some(round_n(r8r.tm.min(pair.tm_wt_f) - 2.5, 1));
            if dl.abs() > 4.0 || dr.abs() > 4.0 {
                notes.push(format!(
                    "与 7F/8R 退火温差偏大（左 {:+.1}℃ / 右 {:+.1}℃），可按建议 Ta 分管或摸梯度",
                    dl, dr
                ));
            }
        }

        let name_f = if muts.len() > 1 {
            format!("Mut{}-F", idx)
        } else {
            "Mut-F".to_string()
        };
        let name_r = if muts.len() > 1 {
            format!("Mut{}-R", idx)
        } else {
            "Mut-R".to_string()
        };
        items.push(MutItem {
            idx,
            name_f,
            name_r,
            pos,
            wt: rm.wt_subseq,
            mut_base: rm.mut_subseq,
            mut_tag: rm.mut_tag,
            g_pos,
            aa: rm.aa,
            splice_dist: sd,
            pair,
            left_len,
            right_len,
            full_len,
            dtm_left,
            dtm_right,
            ta_left,
            ta_right,
            f7: f7.clone(),
            r8: r8.clone(),
            notes,
            candidates,
            seq_comparison,
        });
    }

    let mut_cds_all = String::from_utf8_lossy(&mut_cds_bytes).to_ascii_uppercase();
    let wt_protein = translate_cds_1letter(&cmap.cds_seq);
    let mut_protein_all = translate_cds_1letter(&mut_cds_bytes);

    let mut res = MutResult {
        gene: gid,
        tx: chosen_tx,
        tx_list,
        chrom: cmap.chrom,
        strand: strand.to_string(),
        start: g.start,
        end: g.end,
        cds_len: cmap.cds_seq.len(),
        segs: cmap.segs.into_iter().map(|(s, e)| [s, e]).collect(),
        global_notes,
        items,
        f7,
        r8,
        svg: String::new(),
        text: String::new(),
        wt_cds,
        mut_cds_all,
        wt_protein,
        mut_protein_all,
    };
    res.svg = build_mut_svg(&res, 1000);
    res.text = render_mut(&res);
    Ok(res)
}

impl MutResult {
    /// Switch the active overlap primer pair for mutation `item_idx` to candidate `cand_idx`
    /// and recalculate amplicon lengths, ΔTm, suggested Ta, SVG, and text report.
    pub fn select_candidate_pair(&mut self, item_idx: usize, cand_idx: usize) {
        let Some(item) = self.items.get_mut(item_idx) else {
            return;
        };
        let Some(cand) = item.candidates.get(cand_idx).cloned() else {
            return;
        };
        item.pair = cand;
        item.seq_comparison =
            build_mut_seq_comparison(self.wt_cds.as_bytes(), item.pos, &item.mut_base, &item.pair);
        self.recalc_item_outer_metrics(item_idx);
        self.svg = build_mut_svg(self, 1000);
        self.text = render_mut(self);
    }

    /// Replace outer 7F or 8R primer (e.g., chosen from Primer Database) and recalculate Ta/ΔTm.
    pub fn set_custom_outer_primer(&mut self, is_7f: bool, name: String, seq: String, tm: f64) {
        let target = if is_7f { &mut self.f7 } else { &mut self.r8 };
        let (gs, ge) = target
            .as_ref()
            .map(|x| (x.g_start, x.g_end))
            .unwrap_or((self.start, self.end));
        let updated = OuterRef {
            name,
            seq,
            tm: round_n(tm, 1),
            g_start: gs,
            g_end: ge,
        };
        *target = Some(updated);
        let n = self.items.len();
        for i in 0..n {
            self.items[i].f7 = self.f7.clone();
            self.items[i].r8 = self.r8.clone();
            self.recalc_item_outer_metrics(i);
        }
        self.svg = build_mut_svg(self, 1000);
        self.text = render_mut(self);
    }

    fn recalc_item_outer_metrics(&mut self, item_idx: usize) {
        let plus = self.strand == "+";
        let Some(item) = self.items.get_mut(item_idx) else {
            return;
        };
        if let (Some(ref f7r), Some(ref r8r)) = (&self.f7, &self.r8) {
            let (f7_5, r8_5, mf_5, mr_5) = if plus {
                (f7r.g_start, r8r.g_end, item.pair.g_start, item.pair.g_end)
            } else {
                (f7r.g_end, r8r.g_start, item.pair.g_end, item.pair.g_start)
            };
            if f7r.g_start > 0 && r8r.g_start > 0 && item.pair.g_start > 0 {
                item.left_len = Some((mr_5 - f7_5).abs() + 1);
                item.right_len = Some((r8_5 - mf_5).abs() + 1);
                item.full_len = Some((r8_5 - f7_5).abs() + 1);
            }
            let dl = round_n(item.pair.tm_wt_r - f7r.tm, 1);
            let dr = round_n(item.pair.tm_wt_f - r8r.tm, 1);
            item.dtm_left = Some(dl);
            item.dtm_right = Some(dr);
            item.ta_left = Some(round_n(f7r.tm.min(item.pair.tm_wt_r) - 2.5, 1));
            item.ta_right = Some(round_n(r8r.tm.min(item.pair.tm_wt_f) - 2.5, 1));
        }
    }
}

pub fn build_mut_svg(r: &MutResult, width: i64) -> String {
    let (w, h) = (1000.0_f64, 292.0_f64);
    let (x0, x1) = (72.0_f64, 928.0_f64);
    let y = 148.0_f64;
    let (c_tgt, c_fwd, c_rev, c_mut, c_axis, c_dim) = (
        "#2C4457", "#4A7F63", "#A9704A", "#9C4B4B", "#93A2AC", "#6B7C86",
    );
    let font = "'Helvetica Neue',Helvetica,Arial,'PingFang SC','Microsoft YaHei',sans-serif";

    let mut xs = vec![r.start, r.end];
    let mut xe = vec![r.start, r.end];
    if let (Some(ref f7), Some(ref r8)) = (&r.f7, &r.r8) {
        xs.extend([f7.g_start, r8.g_start]);
        xe.extend([f7.g_end, r8.g_end]);
    }
    for it in &r.items {
        xs.push(it.pair.g_start);
        xe.push(it.pair.g_end);
    }
    let min_x = *xs.iter().min().unwrap_or(&1);
    let max_x = *xe.iter().max().unwrap_or(&1000);
    let pad = 160.max(((max_x - min_x) as f64 * 0.05) as i64);
    let lo = 1.max(min_x - pad);
    let hi = max_x + pad;
    let span = ((hi - lo) as f64).max(1.0);
    let x_fn = |v: i64| -> f64 { x0 + (v - lo) as f64 / span * (x1 - x0) };

    let h_px = (h * width as f64 / w) as i64;
    let mut o = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 1000 292\" width=\"{}\" height=\"{}\" role=\"img\" font-family=\"{}\"><rect width=\"1000\" height=\"292\" fill=\"#FFFFFF\"/>",
        width, h_px, font
    );
    o.push_str(&format!("<title>{} 回补点突变模式图</title>", html_escape(&r.gene)));
    o.push_str(&format!(
        "<text x=\"{}\" y=\"32\" font-size=\"16.5\" font-weight=\"700\" fill=\"#1B2C34\">{} · 点突变回补</text>",
        x0, html_escape(&r.gene)
    ));
    o.push_str(&format!(
        "<text x=\"{}\" y=\"32\" font-size=\"11\" fill=\"{}\" text-anchor=\"end\">{} · {}:{}–{} ({}) · CDS {} bp</text>",
        x1,
        c_dim,
        html_escape(&r.tx),
        html_escape(&r.chrom),
        fmt_num(r.start),
        fmt_num(r.end),
        if r.strand == "-" { "负链 −" } else { "正链 +" },
        fmt_num(r.cds_len as i64)
    ));

    o.push_str(&format!(
        "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"2.2\"/><text x=\"{}\" y=\"{}\" font-size=\"10.5\" fill=\"#5C6B75\">{}</text><text x=\"{}\" y=\"{}\" font-size=\"10.5\" fill=\"#5C6B75\" text-anchor=\"end\">{}</text>",
        x0, y, x1, y, c_axis, x0, y + 32.0, fmt_num(lo), x1, y + 32.0, fmt_num(hi)
    ));

    o.push_str(&format!(
        "<line x1=\"{:.1}\" y1=\"{}\" x2=\"{:.1}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"4\" opacity=\".45\"/>",
        x_fn(r.start), y, x_fn(r.end), y, c_tgt
    ));
    for &[s, e] in &r.segs {
        let sx1 = x_fn(s);
        let sx2 = x_fn(e);
        o.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{}\" width=\"{:.1}\" height=\"22\" rx=\"3\" fill=\"{}\"/>",
            sx1, y - 11.0, (sx2 - sx1).max(3.0), c_tgt
        ));
    }

    let plus = r.strand == "+";
    fn push_arrow(o: &mut String, ax: f64, ay: f64, d: f64, col: &str, ln: f64) {
        let xt = ax + d * ln;
        o.push_str(&format!(
            "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-width=\"2.6\" stroke-linecap=\"round\"/><polygon points=\"{:.1},{:.1} {:.1},{:.1} {:.1},{:.1}\" fill=\"{}\"/>",
            ax, ay, xt - d * 3.0, ay, col, xt, ay, xt - d * 7.0, ay - 4.5, xt - d * 7.0, ay + 4.5, col
        ));
    }

    if let (Some(ref f7), Some(ref r8)) = (&r.f7, &r.r8) {
        let x7 = x_fn(if plus { f7.g_start } else { f7.g_end });
        let x8 = x_fn(if plus { r8.g_end } else { r8.g_start });
        let d7 = if plus { 1.0 } else { -1.0 };
        push_arrow(&mut o, x7, 102.0, d7, c_fwd, 20.0);
        o.push_str(&format!(
            "<text x=\"{:.1}\" y=\"90\" font-size=\"11.5\" font-weight=\"700\" fill=\"{}\" text-anchor=\"middle\">7F</text>",
            x7, c_fwd
        ));
        push_arrow(&mut o, x8, 198.0, -d7, c_rev, 20.0);
        o.push_str(&format!(
            "<text x=\"{:.1}\" y=\"218\" font-size=\"11.5\" font-weight=\"700\" fill=\"{}\" text-anchor=\"middle\">8R</text>",
            x8, c_rev
        ));
    }

    let d_fwd = if plus { 1.0 } else { -1.0 };
    for (i, it) in r.items.iter().enumerate() {
        let xm = x_fn(it.g_pos);
        o.push_str(&format!(
            "<line x1=\"{:.1}\" y1=\"122\" x2=\"{:.1}\" y2=\"176\" stroke=\"{}\" stroke-width=\"1.6\" stroke-dasharray=\"3 2.5\"/><circle cx=\"{:.1}\" cy=\"{}\" r=\"5\" fill=\"{}\" stroke=\"#FFFFFF\" stroke-width=\"1.8\"/>",
            xm, xm, c_mut, xm, y, c_mut
        ));
        let ly = 68.0 - ((i % 2) as f64) * 14.0;
        o.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"10.5\" font-weight=\"700\" fill=\"{}\" text-anchor=\"middle\" stroke=\"#FFFFFF\" stroke-width=\"3\" paint-order=\"stroke\">{}</text>",
            xm, ly, c_mut, html_escape(&it.mut_tag)
        ));
        push_arrow(&mut o, xm - d_fwd * 12.0, 102.0 + ((i % 2) as f64) * 14.0, d_fwd, c_fwd, 22.0);
        push_arrow(&mut o, xm + d_fwd * 12.0, 198.0 + ((i % 2) as f64) * 14.0, -d_fwd, c_rev, 22.0);
    }

    if r.items.len() == 1 {
        if let (Some(ref f7), Some(ref r8)) = (&r.f7, &r.r8) {
            let it0 = &r.items[0];
            if let (Some(ll), Some(rl)) = (it0.left_len, it0.right_len) {
                let x7 = x_fn(if plus { f7.g_start } else { f7.g_end });
                let x8 = x_fn(if plus { r8.g_end } else { r8.g_start });
                let xm = x_fn(it0.g_pos);
                o.push_str(&format!(
                    "<line x1=\"{:.1}\" y1=\"242\" x2=\"{:.1}\" y2=\"242\" stroke=\"{}\" stroke-width=\"3\" opacity=\".75\"/><text x=\"{:.1}\" y=\"258\" font-size=\"10.5\" fill=\"{}\" text-anchor=\"middle\">7F–{} ≈ {} bp</text>",
                    x7.min(xm), x7.max(xm), c_fwd, (x7 + xm) / 2.0, c_fwd, html_escape(&it0.name_r), fmt_num(ll)
                ));
                o.push_str(&format!(
                    "<line x1=\"{:.1}\" y1=\"248\" x2=\"{:.1}\" y2=\"248\" stroke=\"{}\" stroke-width=\"3\" opacity=\".75\"/><text x=\"{:.1}\" y=\"264\" font-size=\"10.5\" fill=\"{}\" text-anchor=\"middle\">{}–8R ≈ {} bp</text>",
                    xm.min(x8), xm.max(x8), c_rev, (xm + x8) / 2.0, c_rev, html_escape(&it0.name_f), fmt_num(rl)
                ));
            }
        }
    }

    o.push_str(&format!(
        "<text x=\"{}\" y=\"282\" font-size=\"10\" fill=\"{}\" text-anchor=\"end\">深藏青方块 = CDS 外显子；红点 = 点突变位点；Mut-F / Mut-R 等长完全反向互补（基因组 DNA 模板）</text></svg>",
        x1, c_dim
    ));
    o
}

pub fn render_mut(r: &MutResult) -> String {
    let bar = "=".repeat(96);
    let mut l = Vec::new();
    l.push(bar.clone());
    l.push(format!("【回补点突变 · 等长重叠】{}   转录本 {}", r.gene, r.tx));
    l.push(format!(
        "{}:{}-{}({})   CDS 长 {} bp   共 {} 个单点突变",
        r.chrom, r.start, r.end, r.strand, r.cds_len, r.items.len()
    ));
    l.push(bar);
    for n in &r.global_notes {
        l.push(format!("○ {}", n));
    }
    if !r.global_notes.is_empty() {
        l.push(String::new());
    }
    if let (Some(ref f7), Some(ref r8)) = (&r.f7, &r.r8) {
        l.push("外侧参考引物（可直接复用 1F–8R 设计的 7F / 8R）：".to_string());
        l.push(format!(
            "   7F  {}   Tm {:.1}℃   {}:{}-{}",
            f7.seq, f7.tm, r.chrom, f7.g_start, f7.g_end
        ));
        l.push(format!(
            "   8R  {}   Tm {:.1}℃   {}:{}-{}",
            r8.seq, r8.tm, r.chrom, r8.g_start, r8.g_end
        ));
        l.push(String::new());
    }
    for it in &r.items {
        let p = &it.pair;
        l.push(format!(
            "── #{}  {}   {}   (基因组 {}:{})",
            it.idx, it.mut_tag, it.aa.label, r.chrom, it.g_pos
        ));
        l.push(format!(
            "   {:7}  {}   长 {} nt  重叠 {} nt  结合WT Tm {:.1}℃  全长Tm {:.1}℃  GC {:.1}%",
            it.name_f, p.seq_f, p.len, p.len, p.tm_wt_f, p.tm_full, p.gc
        ));
        l.push(format!(
            "            标注：{}（第 {} 位突变）",
            p.mark_f, p.mut_idx_f
        ));
        l.push(format!(
            "   {:7}  {}   结合WT Tm {:.1}℃  （Mut-F 完全反向互补）",
            it.name_r, p.seq_r, p.tm_wt_r
        ));
        l.push(format!(
            "            标注：{}（第 {} 位突变）",
            p.mark_r, p.mut_idx_r
        ));
        l.push(format!("   发夹 ΔG {:.2}   自二聚 ΔG {:.2}", p.hp, p.hd));
        if let (Some(ll), Some(rl), Some(fl), Some(dl), Some(dr), Some(tl), Some(tr)) = (
            it.left_len,
            it.right_len,
            it.full_len,
            it.dtm_left,
            it.dtm_right,
            it.ta_left,
            it.ta_right,
        ) {
            l.push(format!(
                "   预计产物：7F–{} = {} bp（ΔTm {:+.1}℃, 建议Ta {:.1}℃） | {}–8R = {} bp（ΔTm {:+.1}℃, 建议Ta {:.1}℃） | 融合全长 = {} bp",
                it.name_r, ll, dl, tl, it.name_f, rl, dr, tr, fl
            ));
        }
        for n in &it.notes {
            l.push(format!("   ● {}", n));
        }
        l.push(String::new());
    }
    l.join("\n")
}

pub fn mut_rows(r: &MutResult) -> Vec<Vec<String>> {
    let mut out = Vec::new();
    if let (Some(ref f7), Some(ref r8)) = (&r.f7, &r.r8) {
        for p in [f7, r8] {
            out.push(vec![
                r.gene.clone(),
                r.tx.clone(),
                p.name.clone(),
                "外侧参考".to_string(),
                String::new(),
                p.seq.clone(),
                p.seq.clone(),
                p.seq.len().to_string(),
                String::new(),
                format!("{:.1}", p.tm),
                format!("{:.1}", p.tm),
                String::new(),
                String::new(),
                String::new(),
                String::new(),
                String::new(),
                if p.name == "7F" { "+" } else { "-" }.to_string(),
                r.chrom.clone(),
                p.g_start.to_string(),
                p.g_end.to_string(),
                String::new(),
                "复用 1F–8R 敲除设计".to_string(),
            ]);
        }
    }
    for it in &r.items {
        let p = &it.pair;
        let note = it.notes.join("；");
        out.push(vec![
            r.gene.clone(),
            r.tx.clone(),
            it.name_f.clone(),
            it.mut_tag.clone(),
            it.aa.label.clone(),
            p.seq_f.clone(),
            p.mark_f.clone(),
            p.len.to_string(),
            p.len.to_string(),
            format!("{:.1}", p.tm_wt_f),
            format!("{:.1}", p.tm_full),
            it.dtm_right.map(|v| format!("{:.1}", v)).unwrap_or_default(),
            it.ta_right.map(|v| format!("{:.1}", v)).unwrap_or_default(),
            format!("{:.1}", p.gc),
            format!("{:.2}", p.hp),
            format!("{:.2}", p.hd),
            if r.strand == "+" { "+" } else { "-" }.to_string(),
            r.chrom.clone(),
            p.g_start.to_string(),
            p.g_end.to_string(),
            it.right_len.map(|v| format!("右半段 {}", v)).unwrap_or_default(),
            note.clone(),
        ]);
        out.push(vec![
            r.gene.clone(),
            r.tx.clone(),
            it.name_r.clone(),
            it.mut_tag.clone(),
            it.aa.label.clone(),
            p.seq_r.clone(),
            p.mark_r.clone(),
            p.len.to_string(),
            p.len.to_string(),
            format!("{:.1}", p.tm_wt_r),
            format!("{:.1}", p.tm_full),
            it.dtm_left.map(|v| format!("{:.1}", v)).unwrap_or_default(),
            it.ta_left.map(|v| format!("{:.1}", v)).unwrap_or_default(),
            format!("{:.1}", p.gc),
            format!("{:.2}", p.hp),
            format!("{:.2}", p.hd),
            if r.strand == "+" { "-" } else { "+" }.to_string(),
            r.chrom.clone(),
            p.g_start.to_string(),
            p.g_end.to_string(),
            it.left_len.map(|v| format!("左半段 {}", v)).unwrap_or_default(),
            note,
        ]);
    }
    out
}
