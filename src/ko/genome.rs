use crate::ko::config::WHEATSCAB_URL;
use crate::ko::thermo::rc_bytes;
use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;
use memchr::memmem;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;
use std::sync::Mutex;

const EDGE: usize = 8;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TranscriptInfo {
    pub gene: String,
    pub start: i64,
    pub end: i64,
    pub strand: char,
    pub ttype: String,
    pub refs: Vec<String>,
    pub exons: Vec<(i64, i64)>,
    pub cds: Vec<(i64, i64)>,
    pub utr: Vec<(i64, i64)>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Gene {
    pub id: String,
    pub seqid: String,
    pub start: i64,
    pub end: i64,
    pub strand: char,
    pub tx: Vec<String>,
    pub tx_info: HashMap<String, TranscriptInfo>,
    pub exon_sets: Vec<Vec<(i64, i64)>>,
    pub alias: Vec<String>,
    pub utr: Vec<(i64, i64)>,
    pub cds: Vec<(i64, i64)>,
    pub lnc_txs: Vec<String>,
    pub has_lnc: bool,
    pub all_lnc: bool,
    pub ref_groups: HashMap<String, Vec<String>>,
}

#[derive(Debug, Clone)]
pub struct IntervalIndex {
    pub entries: Vec<(i64, i64, String)>,
    pub starts: Vec<i64>,
    pub max_len: i64,
}

impl IntervalIndex {
    fn from_entries(mut entries: Vec<(i64, i64, String)>) -> Self {
        entries.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)).then_with(|| a.2.cmp(&b.2)));
        let starts: Vec<i64> = entries.iter().map(|x| x.0).collect();
        let max_len = entries.iter().map(|x| x.1 - x.0).max().unwrap_or(0);
        Self {
            entries,
            starts,
            max_len,
        }
    }

    pub fn hits(&self, s: i64, e: i64, exclude: Option<&str>) -> Vec<&(i64, i64, String)> {
        let mut out = Vec::new();
        // bisect_right(starts, e) - 1
        let idx = self.starts.partition_point(|&x| x <= e);
        if idx == 0 {
            return out;
        }
        let mut k = idx - 1;
        let min_start = s - self.max_len;
        loop {
            let entry = &self.entries[k];
            if entry.0 < min_start {
                break;
            }
            if entry.1 >= s && exclude.map_or(true, |ex| entry.2 != ex) {
                out.push(entry);
            }
            if k == 0 {
                break;
            }
            k -= 1;
        }
        out
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DatasetStats {
    pub chrom_count: usize,
    pub total_bp: u64,
    pub gene_count: usize,
    pub utr_feat_count: usize,
    pub matched_chroms: usize,
    pub unmatched_ann_chroms: Vec<String>,
    pub sample_genes: Vec<String>,
    pub format: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AdjOverlap {
    pub gene: String,
    pub kind: String,
    pub ov_bp: i64,
    pub cds_bp: i64,
    pub utr_bp: i64,
    pub utr_depth: i64,
    pub utr_len: i64,
    pub non_utr_bp: i64,
    pub is_lnc: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct NeighborGene {
    pub gene: String,
    pub start: i64,
    pub end: i64,
    pub strand: String,
    pub gap: i64,
    pub me: bool,
    pub is_lnc: bool,
    pub has_lnc: bool,
    pub lnc_txs: Vec<String>,
    pub tx_count: usize,
    pub utr: Vec<[i64; 2]>,
    pub ignored: bool,
    pub ignored_txs: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PolyInfo {
    pub has_poly: bool,
    pub reasons: Vec<String>,
    pub summary: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LncSelfEntry {
    pub gene: String,
    pub tx: String,
    pub start: i64,
    pub end: i64,
    pub strand: String,
    pub extends_bp: i64,
    pub all_lnc: bool,
    pub ignored: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LncAdjEntry {
    pub gene: String,
    pub tx: String,
    pub start: i64,
    pub end: i64,
    pub strand: String,
    pub gap: i64,
    pub relation: String,
    pub is_lnc_gene: bool,
    pub ignored: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LncInfo {
    pub gene: String,
    pub has_self: bool,
    pub has_adj: bool,
    pub all_lnc: bool,
    pub self_lnc: Vec<LncSelfEntry>,
    pub adj_lnc: Vec<LncAdjEntry>,
    pub url: String,
}

pub struct GenomeDataset {
    pub seqs: HashMap<String, Vec<u8>>,
    pub genes: HashMap<String, Gene>,
    alias_lookup: HashMap<String, String>,
    tx_lookup: HashMap<String, String>,
    gene_idx: HashMap<String, IntervalIndex>,
    utr_idx: HashMap<String, IntervalIndex>,
    pub stats: DatasetStats,
    spec_cache: Mutex<HashMap<(String, usize), Vec<(String, i64, usize)>>>,
}

pub fn open_maybe_gzip(path: &Path) -> Result<Box<dyn BufRead>> {
    let mut f = File::open(path).with_context(|| format!("无法打开文件: {}", path.display()))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    // Re-open so stream starts at byte 0
    drop(f);
    let f = File::open(path)?;
    if n == 2 && magic == [0x1f, 0x8b] {
        let dec = MultiGzDecoder::new(f);
        Ok(Box::new(BufReader::with_capacity(128 * 1024, dec)))
    } else {
        Ok(Box::new(BufReader::with_capacity(128 * 1024, f)))
    }
}

pub fn load_genome(path: &Path) -> Result<HashMap<String, Vec<u8>>> {
    let mut reader = open_maybe_gzip(path)?;
    let mut seqs: HashMap<String, Vec<u8>> = HashMap::new();
    let mut cur_name: Option<String> = None;
    let mut buf: Vec<u8> = Vec::new();
    let mut line = String::new();

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .with_context(|| format!("读取基因组 FASTA 失败: {}", path.display()))?;
        if n == 0 {
            break;
        }
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(rest) = trimmed.strip_prefix('>') {
            if let Some(name) = cur_name.take() {
                seqs.insert(name, std::mem::take(&mut buf));
            }
            let first = rest.split_whitespace().next().unwrap_or("").to_string();
            if first.is_empty() {
                bail!("FASTA 文件存在空的序列标题行（>）");
            }
            cur_name = Some(first);
        } else {
            if cur_name.is_none() {
                bail!("不是有效的 FASTA 文件：序列数据出现在标题行 > 之前");
            }
            buf.reserve(trimmed.len());
            for b in trimmed.bytes() {
                if !b.is_ascii_whitespace() {
                    buf.push(b.to_ascii_uppercase());
                }
            }
        }
    }
    if let Some(name) = cur_name {
        seqs.insert(name, buf);
    }
    seqs.retain(|_, v| !v.is_empty());
    if seqs.is_empty() {
        bail!("FASTA 文件中未解析到任何有效序列: {}", path.display());
    }
    Ok(seqs)
}

pub fn merge_intervals(ivs: &[(i64, i64)]) -> Vec<(i64, i64)> {
    let mut arr: Vec<(i64, i64)> = ivs.iter().copied().filter(|&(s, e)| e >= s).collect();
    if arr.is_empty() {
        return arr;
    }
    arr.sort_unstable();
    let mut merged = Vec::with_capacity(arr.len());
    merged.push(arr[0]);
    for (s, e) in arr.into_iter().skip(1) {
        let last = merged.last_mut().unwrap();
        if s <= last.1 + 1 {
            if e > last.1 {
                last.1 = e;
            }
        } else {
            merged.push((s, e));
        }
    }
    merged
}

fn url_decode(s: &str) -> String {
    if !s.contains('%') {
        return s.to_string();
    }
    let bytes = s.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'%' && i + 2 < bytes.len() {
            if let (Some(h), Some(l)) = (hex_val(bytes[i + 1]), hex_val(bytes[i + 2])) {
                out.push((h << 4) | l);
                i += 3;
                continue;
            }
        }
        out.push(bytes[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

#[inline]
fn hex_val(b: u8) -> Option<u8> {
    match b {
        b'0'..=b'9' => Some(b - b'0'),
        b'a'..=b'f' => Some(b - b'a' + 10),
        b'A'..=b'F' => Some(b - b'A' + 10),
        _ => None,
    }
}

fn parse_gff3_attrs(attr_str: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for part in attr_str.split(';') {
        let p = part.trim();
        if p.is_empty() {
            continue;
        }
        if let Some((k, v)) = p.split_once('=') {
            let key = k.trim().to_string();
            let val = url_decode(v.trim());
            if !key.is_empty() && !val.is_empty() {
                out.push((key, val));
            }
        }
    }
    out
}

fn parse_gtf_attrs(attr_str: &str) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for part in attr_str.split(';') {
        let p = part.trim();
        if p.is_empty() {
            continue;
        }
        let Some(pos) = p.find(|c: char| c.is_ascii_whitespace()) else {
            continue;
        };
        let key = p[..pos].trim().to_string();
        let mut val = p[pos..].trim();
        if let Some(stripped) = val.strip_prefix('"').and_then(|s| s.strip_suffix('"')) {
            val = stripped;
        } else if let Some(stripped) = val.strip_prefix('\'').and_then(|s| s.strip_suffix('\'')) {
            val = stripped;
        }
        if !key.is_empty() && !val.is_empty() {
            out.push((key, val.to_string()));
        }
    }
    out
}

fn is_gtf_attr_line(attr_str: &str) -> bool {
    let t = attr_str.trim();
    if t.contains("gene_id \"") || t.contains("transcript_id \"") {
        return true;
    }
    // Heuristic: no '=' before first ';' or has quoted value with space separator
    if !t.contains('=') && t.contains('"') {
        return true;
    }
    false
}

fn attr_first<'a>(attrs: &'a [(String, String)], keys: &[&str]) -> Option<&'a str> {
    for key in keys {
        for (k, v) in attrs {
            if k == key {
                return Some(v.as_str());
            }
        }
    }
    None
}

fn attr_all<'a>(attrs: &'a [(String, String)], key: &str) -> Vec<&'a str> {
    attrs
        .iter()
        .filter(|(k, _)| k == key)
        .map(|(_, v)| v.as_str())
        .collect()
}

struct GeneMetaRecord {
    seqid: String,
    start: i64,
    end: i64,
    strand: char,
    aliases: Vec<String>,
    biotype: String,
}

struct PendingTx {
    tid: String,
    seqid: String,
    start: i64,
    end: i64,
    strand: char,
    ttype: String,
    gene_id_attr: Option<String>,
    parents: Vec<String>,
    refs: Vec<String>,
    gene_name: Option<String>,
}

struct ChildFeat {
    seqid: String,
    kind: ChildKind,
    start: i64,
    end: i64,
    strand: char,
    parents: Vec<String>,
    gtf_gene_id: Option<String>,
    gtf_tx_id: Option<String>,
    gtf_gene_name: Option<String>,
    gtf_biotype: Option<String>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ChildKind {
    Exon,
    Cds,
    Utr,
}

fn norm_strand(s: &str) -> char {
    match s.trim() {
        "+" => '+',
        "-" => '-',
        _ => '+',
    }
}

fn push_unique(vec: &mut Vec<String>, val: &str) {
    let v = val.trim();
    if !v.is_empty() && !vec.iter().any(|x| x == v) {
        vec.push(v.to_string());
    }
}

fn push_ref_groups(ref_groups: &mut HashMap<String, Vec<String>>, r: &str) {
    for pfx in ["FGSG_", "FGRAMPH1_", "FGRRES_"] {
        if r.starts_with(pfx) {
            let grp = ref_groups.entry(pfx.to_string()).or_default();
            push_unique(grp, r);
        }
    }
}

pub fn load_annotation(path: &Path) -> Result<(HashMap<String, Gene>, String)> {
    let mut reader = open_maybe_gzip(path)?;
    let mut line = String::new();
    let mut detected_gtf = false;
    let mut detected_gff3 = false;

    let mut gene_records: HashMap<String, GeneMetaRecord> = HashMap::new();
    let mut pending_txs: Vec<PendingTx> = Vec::new();
    let mut child_feats: Vec<ChildFeat> = Vec::new();
    let mut line_count = 0usize;

    loop {
        line.clear();
        let n = reader
            .read_line(&mut line)
            .with_context(|| format!("读取注释文件失败: {}", path.display()))?;
        if n == 0 {
            break;
        }
        if line.starts_with("##FASTA") {
            break;
        }
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let trimmed_end = line.trim_end_matches(&['\r', '\n'][..]);
        let fields: Vec<&str> = trimmed_end.split('\t').collect();
        if fields.len() < 9 {
            continue;
        }
        line_count += 1;
        let seqid = fields[0].trim();
        let ft = fields[2].trim();
        let Ok(start) = fields[3].trim().parse::<i64>() else {
            continue;
        };
        let Ok(end) = fields[4].trim().parse::<i64>() else {
            continue;
        };
        let (s, e) = if start <= end {
            (start, end)
        } else {
            (end, start)
        };
        let strand = norm_strand(fields[6]);
        let attr_raw = fields[8].trim();

        let is_gtf = if detected_gff3 {
            false
        } else if detected_gtf {
            true
        } else if is_gtf_attr_line(attr_raw) {
            detected_gtf = true;
            true
        } else {
            if attr_raw.contains('=') {
                detected_gff3 = true;
            }
            false
        };

        let attrs = if is_gtf {
            parse_gtf_attrs(attr_raw)
        } else {
            parse_gff3_attrs(attr_raw)
        };

        let ft_low = ft.to_ascii_lowercase();
        if ft_low == "gene" || ft_low == "pseudogene" || ft_low == "lncrna_gene" {
            let gid = attr_first(
                &attrs,
                &["ID", "gene_id", "locus_tag", "Name", "gene"],
            );
            if let Some(id) = gid {
                let mut aliases = Vec::new();
                for key in ["Name", "locus_tag", "gene", "old_locus_tag", "gene_name"] {
                    for v in attr_all(&attrs, key) {
                        if v != id {
                            push_unique(&mut aliases, v);
                        }
                    }
                }
                for v in attr_all(&attrs, "Alias") {
                    for part in v.split(',') {
                        let p = part.trim();
                        if !p.is_empty() && p != id {
                            push_unique(&mut aliases, p);
                        }
                    }
                }
                for v in attr_all(&attrs, "reference_id") {
                    push_unique(&mut aliases, v);
                }
                let biotype = attr_first(
                    &attrs,
                    &["gene_biotype", "biotype", "transcript_type", "transcript_biotype"],
                )
                .unwrap_or("")
                .to_string();
                let entry = gene_records.entry(id.to_string()).or_insert_with(|| GeneMetaRecord {
                    seqid: seqid.to_string(),
                    start: s,
                    end: e,
                    strand,
                    aliases: Vec::new(),
                    biotype: String::new(),
                });
                entry.start = entry.start.min(s);
                entry.end = entry.end.max(e);
                for al in aliases {
                    push_unique(&mut entry.aliases, &al);
                }
                if entry.biotype.is_empty() && !biotype.is_empty() {
                    entry.biotype = biotype;
                }
            }
        } else if matches!(
            ft_low.as_str(),
            "mrna" | "transcript" | "lnc_rna" | "lncrna" | "ncrna" | "primary_transcript"
        ) {
            let tid_opt = attr_first(&attrs, &["ID", "transcript_id"]);
            let gene_id_attr = attr_first(&attrs, &["gene_id", "locus_tag"]).map(|x| x.to_string());
            let parents: Vec<String> = attr_all(&attrs, "Parent")
                .into_iter()
                .flat_map(|p| p.split(','))
                .map(|x| x.trim().to_string())
                .filter(|x| !x.is_empty())
                .collect();
            let refs: Vec<String> = attr_all(&attrs, "reference_id")
                .into_iter()
                .map(|x| x.trim().to_string())
                .filter(|x| !x.is_empty())
                .collect();
            let gene_name = attr_first(&attrs, &["gene", "gene_name", "Name"])
                .map(|x| x.to_string());
            let mut ttype = attr_first(&attrs, &["transcript_type", "transcript_biotype", "biotype"])
                .unwrap_or("")
                .to_string();
            if ttype.is_empty() && (ft_low == "lnc_rna" || ft_low == "lncrna") {
                ttype = "lncRNA".to_string();
            }
            if let Some(tid) = tid_opt {
                if gene_id_attr.is_some() || !parents.is_empty() {
                    pending_txs.push(PendingTx {
                        tid: tid.to_string(),
                        seqid: seqid.to_string(),
                        start: s,
                        end: e,
                        strand,
                        ttype,
                        gene_id_attr,
                        parents,
                        refs,
                        gene_name,
                    });
                }
            }
        } else if ft_low == "exon" {
            let parents = attr_all(&attrs, "Parent")
                .into_iter()
                .flat_map(|p| p.split(','))
                .map(|x| x.trim().to_string())
                .filter(|x| !x.is_empty())
                .collect();
            child_feats.push(ChildFeat {
                seqid: seqid.to_string(),
                kind: ChildKind::Exon,
                start: s,
                end: e,
                strand,
                parents,
                gtf_gene_id: attr_first(&attrs, &["gene_id", "locus_tag"]).map(|x| x.to_string()),
                gtf_tx_id: attr_first(&attrs, &["transcript_id"]).map(|x| x.to_string()),
                gtf_gene_name: attr_first(&attrs, &["gene_name", "gene"]).map(|x| x.to_string()),
                gtf_biotype: attr_first(&attrs, &["transcript_biotype", "transcript_type", "gene_biotype"])
                    .map(|x| x.to_string()),
            });
        } else if ft_low == "cds" {
            let parents = attr_all(&attrs, "Parent")
                .into_iter()
                .flat_map(|p| p.split(','))
                .map(|x| x.trim().to_string())
                .filter(|x| !x.is_empty())
                .collect();
            child_feats.push(ChildFeat {
                seqid: seqid.to_string(),
                kind: ChildKind::Cds,
                start: s,
                end: e,
                strand,
                parents,
                gtf_gene_id: attr_first(&attrs, &["gene_id", "locus_tag"]).map(|x| x.to_string()),
                gtf_tx_id: attr_first(&attrs, &["transcript_id"]).map(|x| x.to_string()),
                gtf_gene_name: attr_first(&attrs, &["gene_name", "gene"]).map(|x| x.to_string()),
                gtf_biotype: attr_first(&attrs, &["transcript_biotype", "transcript_type", "gene_biotype"])
                    .map(|x| x.to_string()),
            });
        } else if matches!(
            ft_low.as_str(),
            "five_prime_utr" | "three_prime_utr" | "5utr" | "3utr" | "utr"
        ) {
            let parents = attr_all(&attrs, "Parent")
                .into_iter()
                .flat_map(|p| p.split(','))
                .map(|x| x.trim().to_string())
                .filter(|x| !x.is_empty())
                .collect();
            child_feats.push(ChildFeat {
                seqid: seqid.to_string(),
                kind: ChildKind::Utr,
                start: s,
                end: e,
                strand,
                parents,
                gtf_gene_id: attr_first(&attrs, &["gene_id", "locus_tag"]).map(|x| x.to_string()),
                gtf_tx_id: attr_first(&attrs, &["transcript_id"]).map(|x| x.to_string()),
                gtf_gene_name: attr_first(&attrs, &["gene_name", "gene"]).map(|x| x.to_string()),
                gtf_biotype: attr_first(&attrs, &["transcript_biotype", "transcript_type", "gene_biotype"])
                    .map(|x| x.to_string()),
            });
        }
    }

    if line_count == 0 {
        bail!("注释文件为空或格式不正确（需要 GFF3 或 GTF 9 列制表符格式）");
    }

    let format_name = if detected_gtf {
        "GTF".to_string()
    } else {
        "GFF3".to_string()
    };

    let mut genes: HashMap<String, Gene> = HashMap::new();
    let mut txs: HashMap<String, TranscriptInfo> = HashMap::new();
    let mut utr_by_tx: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
    let mut cds_by_tx: HashMap<String, Vec<(i64, i64)>> = HashMap::new();

    fn ensure_gene<'a>(
        genes: &'a mut HashMap<String, Gene>,
        gene_records: &HashMap<String, GeneMetaRecord>,
        gid: &str,
        seqid: &str,
        strand: char,
    ) -> &'a mut Gene {
        let g = genes.entry(gid.to_string()).or_insert_with(|| Gene {
            id: gid.to_string(),
            seqid: seqid.to_string(),
            start: i64::MAX / 2,
            end: 0,
            strand,
            tx: Vec::new(),
            tx_info: HashMap::new(),
            exon_sets: Vec::new(),
            alias: Vec::new(),
            utr: Vec::new(),
            cds: Vec::new(),
            lnc_txs: Vec::new(),
            has_lnc: false,
            all_lnc: false,
            ref_groups: HashMap::new(),
        });
        if let Some(meta) = gene_records.get(gid) {
            for al in &meta.aliases {
                push_unique(&mut g.alias, al);
                push_ref_groups(&mut g.ref_groups, al);
            }
        }
        g
    }

    // Pass 1: materialize explicit mRNA / transcript records
    for ptx in pending_txs {
        // Priority matches engine.py: gene_id attr first, then Parent
        let gid = ptx
            .gene_id_attr
            .clone()
            .or_else(|| ptx.parents.first().cloned());
        let Some(gid) = gid else {
            continue;
        };
        let mut ttype = ptx.ttype;
        if ttype.is_empty() {
            if let Some(meta) = gene_records.get(&gid) {
                if meta.biotype.eq_ignore_ascii_case("lncrna") {
                    ttype = "lncRNA".to_string();
                }
            }
        }
        let g = ensure_gene(&mut genes, &gene_records, &gid, &ptx.seqid, ptx.strand);
        g.start = g.start.min(ptx.start);
        g.end = g.end.max(ptx.end);
        for r in &ptx.refs {
            push_unique(&mut g.alias, r);
            push_ref_groups(&mut g.ref_groups, r);
        }
        if let Some(ref gn) = ptx.gene_name {
            if gn != &gid && gn != &ptx.tid {
                push_unique(&mut g.alias, gn);
            }
        }
        if !g.tx.iter().any(|t| t == &ptx.tid) {
            g.tx.push(ptx.tid.clone());
        }
        txs.insert(
            ptx.tid,
            TranscriptInfo {
                gene: gid,
                start: ptx.start,
                end: ptx.end,
                strand: ptx.strand,
                ttype,
                refs: ptx.refs,
                exons: Vec::new(),
                cds: Vec::new(),
                utr: Vec::new(),
            },
        );
    }

    // Pass 2: attach exon / CDS / UTR features (handling GTF & direct gene->CDS GFF3)
    for feat in child_feats {
        let mut targets: Vec<String> = Vec::new();
        if !feat.parents.is_empty() {
            for p in &feat.parents {
                if txs.contains_key(p) {
                    targets.push(p.clone());
                } else if gene_records.contains_key(p) || feat.gtf_gene_id.as_deref() == Some(p.as_str()) {
                    // Direct Parent=<gene_id> without mRNA (e.g., bacterial/NCBI GFF3)
                    let syn_tid = format!("{}.t1", p);
                    if !txs.contains_key(&syn_tid) {
                        let (g_start, g_end, g_strand, g_seqid, g_ttype) =
                            if let Some(meta) = gene_records.get(p) {
                                (
                                    meta.start.min(feat.start),
                                    meta.end.max(feat.end),
                                    meta.strand,
                                    meta.seqid.clone(),
                                    if meta.biotype.eq_ignore_ascii_case("lncrna") {
                                        "lncRNA".to_string()
                                    } else {
                                        String::new()
                                    },
                                )
                            } else {
                                (feat.start, feat.end, feat.strand, feat.seqid.clone(), String::new())
                            };
                        let g = ensure_gene(&mut genes, &gene_records, p, &g_seqid, g_strand);
                        g.start = g.start.min(g_start);
                        g.end = g.end.max(g_end);
                        if !g.tx.iter().any(|t| t == &syn_tid) {
                            g.tx.push(syn_tid.clone());
                        }
                        txs.insert(
                            syn_tid.clone(),
                            TranscriptInfo {
                                gene: p.clone(),
                                start: g_start,
                                end: g_end,
                                strand: g_strand,
                                ttype: g_ttype,
                                refs: Vec::new(),
                                exons: Vec::new(),
                                cds: Vec::new(),
                                utr: Vec::new(),
                            },
                        );
                    }
                    targets.push(syn_tid);
                }
            }
        } else if let (Some(gid), Some(tid)) = (feat.gtf_gene_id.as_deref(), feat.gtf_tx_id.as_deref()) {
            // GTF mode: create transcript on the fly if missing
            if !txs.contains_key(tid) {
                let g = ensure_gene(&mut genes, &gene_records, gid, &feat.seqid, feat.strand);
                g.start = g.start.min(feat.start);
                g.end = g.end.max(feat.end);
                if let Some(ref gn) = feat.gtf_gene_name {
                    if gn != gid {
                        push_unique(&mut g.alias, gn);
                    }
                }
                if !g.tx.iter().any(|t| t == tid) {
                    g.tx.push(tid.to_string());
                }
                let ttype = feat
                    .gtf_biotype
                    .clone()
                    .unwrap_or_default();
                txs.insert(
                    tid.to_string(),
                    TranscriptInfo {
                        gene: gid.to_string(),
                        start: feat.start,
                        end: feat.end,
                        strand: feat.strand,
                        ttype,
                        refs: Vec::new(),
                        exons: Vec::new(),
                        cds: Vec::new(),
                        utr: Vec::new(),
                    },
                );
            } else {
                if let Some(tx) = txs.get_mut(tid) {
                    tx.start = tx.start.min(feat.start);
                    tx.end = tx.end.max(feat.end);
                    if let Some(g) = genes.get_mut(&tx.gene) {
                        g.start = g.start.min(feat.start);
                        g.end = g.end.max(feat.end);
                    }
                }
            }
            targets.push(tid.to_string());
        } else if let Some(gid) = feat.gtf_gene_id.as_deref() {
            let syn_tid = format!("{}.t1", gid);
            if !txs.contains_key(&syn_tid) {
                let g = ensure_gene(&mut genes, &gene_records, gid, &feat.seqid, feat.strand);
                g.start = g.start.min(feat.start);
                g.end = g.end.max(feat.end);
                if !g.tx.iter().any(|t| t == &syn_tid) {
                    g.tx.push(syn_tid.clone());
                }
                txs.insert(
                    syn_tid.clone(),
                    TranscriptInfo {
                        gene: gid.to_string(),
                        start: feat.start,
                        end: feat.end,
                        strand: feat.strand,
                        ttype: feat.gtf_biotype.clone().unwrap_or_default(),
                        refs: Vec::new(),
                        exons: Vec::new(),
                        cds: Vec::new(),
                        utr: Vec::new(),
                    },
                );
            }
            targets.push(syn_tid);
        }

        let iv = (feat.start, feat.end);
        for tid in targets {
            match feat.kind {
                ChildKind::Exon => {
                    if let Some(tx) = txs.get_mut(&tid) {
                        tx.exons.push(iv);
                        tx.start = tx.start.min(iv.0);
                        tx.end = tx.end.max(iv.1);
                        if let Some(g) = genes.get_mut(&tx.gene) {
                            g.start = g.start.min(iv.0);
                            g.end = g.end.max(iv.1);
                        }
                    }
                }
                ChildKind::Cds => {
                    cds_by_tx.entry(tid.clone()).or_default().push(iv);
                    if let Some(tx) = txs.get_mut(&tid) {
                        tx.start = tx.start.min(iv.0);
                        tx.end = tx.end.max(iv.1);
                        if let Some(g) = genes.get_mut(&tx.gene) {
                            g.start = g.start.min(iv.0);
                            g.end = g.end.max(iv.1);
                        }
                    }
                }
                ChildKind::Utr => {
                    utr_by_tx.entry(tid.clone()).or_default().push(iv);
                }
            }
        }
    }

    // Finalize transcripts
    for (tid, tx) in txs.iter_mut() {
        tx.exons.sort_unstable();
        if let Some(cds_ivs) = cds_by_tx.get(tid) {
            tx.cds = merge_intervals(cds_ivs);
        }
        if let Some(utr_ivs) = utr_by_tx.get(tid) {
            tx.utr = merge_intervals(utr_ivs);
        }
        // Fallback: if a custom annotation has CDS but no explicit exon rows, mirror CDS as exons
        if tx.exons.is_empty() && !tx.cds.is_empty() {
            tx.exons = tx.cds.clone();
        }
    }

    // Finalize genes
    for g in genes.values_mut() {
        let mut us = Vec::new();
        let mut cs = Vec::new();
        let mut lnc_txs = Vec::new();
        let mut exon_sets = Vec::new();
        let mut tx_info = HashMap::new();
        for tid in &g.tx {
            if let Some(info) = txs.get(tid) {
                us.extend_from_slice(&info.utr);
                cs.extend_from_slice(&info.cds);
                exon_sets.push(info.exons.clone());
                if info.ttype.eq_ignore_ascii_case("lncrna") {
                    lnc_txs.push(tid.clone());
                }
                tx_info.insert(tid.clone(), info.clone());
            }
        }
        g.utr = merge_intervals(&us);
        g.cds = merge_intervals(&cs);
        g.exon_sets = exon_sets;
        g.all_lnc = !g.tx.is_empty() && lnc_txs.len() == g.tx.len();
        g.has_lnc = !lnc_txs.is_empty();
        g.lnc_txs = lnc_txs;
        g.tx_info = tx_info;
        for vals in g.ref_groups.values_mut() {
            vals.sort();
        }
    }

    if genes.is_empty() {
        bail!("注释文件中未解析到任何有效基因/转录本记录: {}", path.display());
    }

    Ok((genes, format_name))
}

impl GenomeDataset {
    pub fn load(genome_path: &Path, annotation_path: &Path) -> Result<Self> {
        let seqs = load_genome(genome_path)?;
        let (genes, format) = load_annotation(annotation_path)?;

        let mut ann_chroms: HashSet<String> = HashSet::new();
        for g in genes.values() {
            ann_chroms.insert(g.seqid.clone());
        }
        let mut unmatched: Vec<String> = ann_chroms
            .iter()
            .filter(|c| !seqs.contains_key(*c))
            .cloned()
            .collect();
        unmatched.sort();
        let matched_chroms = ann_chroms.len() - unmatched.len();

        if matched_chroms == 0 {
            let mut fa_sample: Vec<&str> = seqs.keys().map(|s| s.as_str()).collect();
            fa_sample.sort();
            fa_sample.truncate(5);
            let mut ann_sample: Vec<&str> = ann_chroms.iter().map(|s| s.as_str()).collect();
            ann_sample.sort();
            ann_sample.truncate(5);
            bail!(
                "基因组 FASTA 与注释文件的染色体/contig 名称完全不匹配！\nFASTA 示例：{}\n注释示例：{}",
                fa_sample.join(", "),
                ann_sample.join(", ")
            );
        }

        // Build interval indices (gene + utr)
        let mut gi: HashMap<String, Vec<(i64, i64, String)>> = HashMap::new();
        let mut ui: HashMap<String, Vec<(i64, i64, String)>> = HashMap::new();
        let mut alias_lookup: HashMap<String, String> = HashMap::new();
        let mut tx_lookup: HashMap<String, String> = HashMap::new();

        // Sort gene IDs for deterministic alias resolution
        let mut sorted_gids: Vec<&String> = genes.keys().collect();
        sorted_gids.sort();
        for gid in &sorted_gids {
            let g = &genes[*gid];
            gi.entry(g.seqid.clone())
                .or_default()
                .push((g.start, g.end, g.id.clone()));
            for &(us, ue) in &g.utr {
                ui.entry(g.seqid.clone())
                    .or_default()
                    .push((us, ue, g.id.clone()));
            }
            alias_lookup
                .entry(g.id.to_ascii_uppercase())
                .or_insert_with(|| g.id.clone());
            for al in &g.alias {
                alias_lookup
                    .entry(al.to_ascii_uppercase())
                    .or_insert_with(|| g.id.clone());
            }
            for tid in &g.tx {
                tx_lookup
                    .entry(tid.to_ascii_uppercase())
                    .or_insert_with(|| tid.clone());
            }
        }

        let gene_count = genes.len();
        let utr_feat_count: usize = ui.values().map(|v| v.len()).sum();
        let chrom_count = seqs.len();
        let total_bp: u64 = seqs.values().map(|v| v.len() as u64).sum();

        let gene_idx: HashMap<String, IntervalIndex> = gi
            .into_iter()
            .map(|(k, v)| (k, IntervalIndex::from_entries(v)))
            .collect();
        let utr_idx: HashMap<String, IntervalIndex> = ui
            .into_iter()
            .map(|(k, v)| (k, IntervalIndex::from_entries(v)))
            .collect();

        // Choose up to 5 sample genes (prefer recognizable PH-1 IDs if present)
        let mut sample_genes = Vec::new();
        for preferred in ["FG2G33560", "FG1G15140", "FG1G00280"] {
            if genes.contains_key(preferred) {
                sample_genes.push(preferred.to_string());
            }
        }
        if sample_genes.is_empty() {
            for gid in &sorted_gids {
                let g = &genes[*gid];
                if seqs.contains_key(&g.seqid) && !g.cds.is_empty() && (g.end - g.start) >= 600 {
                    sample_genes.push(g.id.clone());
                    if sample_genes.len() >= 5 {
                        break;
                    }
                }
            }
            if sample_genes.is_empty() {
                for gid in &sorted_gids {
                    let g = &genes[*gid];
                    if seqs.contains_key(&g.seqid) {
                        sample_genes.push(g.id.clone());
                        if sample_genes.len() >= 5 {
                            break;
                        }
                    }
                }
            }
        }

        Ok(Self {
            seqs,
            genes,
            alias_lookup,
            tx_lookup,
            gene_idx,
            utr_idx,
            stats: DatasetStats {
                chrom_count,
                total_bp,
                gene_count,
                utr_feat_count,
                matched_chroms,
                unmatched_ann_chroms: unmatched,
                sample_genes,
                format,
            },
            spec_cache: Mutex::new(HashMap::new()),
        })
    }

    pub fn resolve(&self, raw: &str) -> Option<String> {
        let g = raw.trim().replace(' ', "");
        if g.is_empty() {
            return None;
        }
        if self.genes.contains_key(&g) {
            return Some(g);
        }
        // Strip trailing T\d+ (matches engine.py re.sub(r"T\d+$", "", g))
        let g2 = strip_trailing_t_digits(&g);
        if self.genes.contains_key(g2) {
            return Some(g2.to_string());
        }
        let up = g.to_ascii_uppercase();
        if let Some(found) = self.alias_lookup.get(&up) {
            return Some(found.clone());
        }
        let up2 = g2.to_ascii_uppercase();
        if let Some(found) = self.alias_lookup.get(&up2) {
            return Some(found.clone());
        }
        None
    }

    pub fn resolve_ignore(&self, raw_ignore: &str) -> (HashSet<String>, Vec<String>) {
        let mut out = HashSet::new();
        let mut unknown = Vec::new();
        if raw_ignore.trim().is_empty() {
            return (out, unknown);
        }
        for tok in raw_ignore
            .split(|c: char| c.is_whitespace() || matches!(c, ',' | ';' | '，' | '；'))
            .map(str::trim)
            .filter(|s| !s.is_empty())
        {
            let up = tok.to_ascii_uppercase();
            if let Some(tid) = self.tx_lookup.get(&up) {
                out.insert(tid.clone());
                continue;
            }
            if let Some(gid) = self.resolve(tok) {
                if let Some(g) = self.genes.get(&gid) {
                    if !g.tx.is_empty() {
                        for t in &g.tx {
                            out.insert(t.clone());
                        }
                        continue;
                    }
                }
            }
            unknown.push(tok.to_string());
        }
        (out, unknown)
    }

    pub fn effective_gene(&self, gid: &str, ignore_tx: &HashSet<String>) -> Option<Gene> {
        let g = self.genes.get(gid)?;
        if ignore_tx.is_empty() || !g.tx.iter().any(|t| ignore_tx.contains(t)) {
            return Some(g.clone());
        }
        let kept: Vec<String> = g
            .tx
            .iter()
            .filter(|t| !ignore_tx.contains(*t) && g.tx_info.contains_key(*t))
            .cloned()
            .collect();
        if kept.is_empty() {
            return None;
        }
        let mut us = Vec::new();
        let mut cs = Vec::new();
        let mut es = Vec::new();
        let mut s_min = i64::MAX / 2;
        let mut e_max = 0i64;
        let mut lnc_txs = Vec::new();
        for t in &kept {
            let info = &g.tx_info[t];
            s_min = s_min.min(info.start);
            e_max = e_max.max(info.end);
            es.push(info.exons.clone());
            us.extend_from_slice(&info.utr);
            cs.extend_from_slice(&info.cds);
            if info.ttype.eq_ignore_ascii_case("lncrna") {
                lnc_txs.push(t.clone());
            }
        }
        Some(Gene {
            id: g.id.clone(),
            seqid: g.seqid.clone(),
            start: s_min,
            end: e_max,
            strand: g.strand,
            all_lnc: !kept.is_empty() && lnc_txs.len() == kept.len(),
            has_lnc: !lnc_txs.is_empty(),
            lnc_txs,
            tx: kept,
            tx_info: g.tx_info.clone(),
            exon_sets: es,
            alias: g.alias.clone(),
            utr: merge_intervals(&us),
            cds: merge_intervals(&cs),
            ref_groups: g.ref_groups.clone(),
        })
    }

    pub fn hits_gene(&self, chrom: &str, s: i64, e: i64, exclude: Option<&str>) -> Vec<&(i64, i64, String)> {
        self.gene_idx
            .get(chrom)
            .map(|idx| idx.hits(s, e, exclude))
            .unwrap_or_default()
    }

    pub fn hits_utr(&self, chrom: &str, s: i64, e: i64, exclude: Option<&str>) -> Vec<&(i64, i64, String)> {
        self.utr_idx
            .get(chrom)
            .map(|idx| idx.hits(s, e, exclude))
            .unwrap_or_default()
    }

    pub fn adj_overlaps(
        &self,
        chrom: &str,
        s: i64,
        e: i64,
        me: &str,
        ignore_tx: &HashSet<String>,
    ) -> Vec<AdjOverlap> {
        let mut out = Vec::new();
        let mut seen = HashSet::new();
        for entry in self.hits_gene(chrom, s, e, Some(me)) {
            let gid = &entry.2;
            if gid == me || !seen.insert(gid.as_str()) {
                continue;
            }
            let Some(g) = self.effective_gene(gid, ignore_tx) else {
                continue;
            };
            if e < g.start || s > g.end {
                continue;
            }
            let ov_bp = e.min(g.end) - s.max(g.start) + 1;
            let cds_bp = iv_overlap_bp(&g.cds, s, e);
            let (utr_bp, utr_depth, utr_len) = utr_depth_in_gene(&g, s, e);
            let non_utr_bp = (ov_bp - utr_bp).max(0);
            let ex_hit = g
                .exon_sets
                .iter()
                .flat_map(|es| es.iter())
                .any(|&(x, y)| y >= s && x <= e);
            let kind = if cds_bp > 0 {
                "CDS"
            } else if ex_hit && non_utr_bp > 0 {
                "exon"
            } else if utr_bp > 0 && non_utr_bp == 0 {
                "UTR"
            } else if ex_hit {
                "exon"
            } else {
                "intron"
            };
            out.push(AdjOverlap {
                gene: g.id,
                kind: kind.to_string(),
                ov_bp,
                cds_bp,
                utr_bp,
                utr_depth,
                utr_len,
                non_utr_bp,
                is_lnc: g.all_lnc,
            });
        }
        out.sort_by(|a, b| {
            let ka = if a.non_utr_bp > 0 { 0 } else { 1 };
            let kb = if b.non_utr_bp > 0 { 0 } else { 1 };
            ka.cmp(&kb)
                .then_with(|| b.utr_depth.cmp(&a.utr_depth))
                .then_with(|| b.ov_bp.cmp(&a.ov_bp))
        });
        out
    }

    pub fn self_zone(&self, target_gene: &Gene, s: i64, e: i64) -> &'static str {
        if s < target_gene.start || e > target_gene.end {
            return "outside";
        }
        for es in &target_gene.exon_sets {
            for &(x, y) in es {
                if x <= s && e <= y {
                    return "exon";
                }
            }
        }
        for &(x, y) in &target_gene.utr {
            if x <= s && e <= y {
                return "UTR";
            }
        }
        "intron"
    }

    pub fn region_genes(&self, chrom: &str, lo: i64, hi: i64) -> Vec<(String, i64, i64, char)> {
        let mut out = Vec::new();
        for entry in self.hits_gene(chrom, lo, hi, None) {
            let strand = self
                .genes
                .get(&entry.2)
                .map(|g| g.strand)
                .unwrap_or('.');
            out.push((entry.2.clone(), entry.0, entry.1, strand));
        }
        out
    }

    pub fn neighbors(
        &self,
        chrom: &str,
        start: i64,
        end: i64,
        me: &str,
        window: i64,
        ignore_tx: &HashSet<String>,
        target_gene: Option<&Gene>,
    ) -> Vec<NeighborGene> {
        let lo = 1.max(start - window);
        let hi = end + window;
        let mut out = Vec::new();
        for (gid, mut s, mut e, strand) in self.region_genes(chrom, lo, hi) {
            let raw_g = self.genes.get(&gid);
            let is_me = gid == me;
            let eff_owned: Option<Gene>;
            let (ignored, gap, use_g) = if is_me {
                eff_owned = if target_gene.is_none() {
                    self.effective_gene(&gid, ignore_tx)
                } else {
                    None
                };
                let eff = target_gene.or(eff_owned.as_ref()).or(raw_g);
                if let Some(ef) = eff {
                    s = ef.start;
                    e = ef.end;
                }
                (false, 0i64, eff)
            } else {
                eff_owned = self.effective_gene(&gid, ignore_tx);
                let ignored = eff_owned.is_none();
                if let Some(ref ef) = eff_owned {
                    s = ef.start;
                    e = ef.end;
                }
                let gap = if e < start {
                    start - e - 1
                } else if s > end {
                    s - end - 1
                } else {
                    -end.min(e) + start.max(s) - 1
                };
                (ignored, gap, eff_owned.as_ref().or(raw_g))
            };
            let ignored_txs: Vec<String> = raw_g
                .map(|rg| {
                    rg.tx
                        .iter()
                        .filter(|t| ignore_tx.contains(*t))
                        .cloned()
                        .collect()
                })
                .unwrap_or_default();
            let utr: Vec<[i64; 2]> = use_g
                .map(|ug| {
                    ug.utr
                        .iter()
                        .filter(|&&(us, ue)| ue >= lo && us <= hi)
                        .map(|&(us, ue)| [us, ue])
                        .collect()
                })
                .unwrap_or_default();
            out.push(NeighborGene {
                gene: gid,
                start: s,
                end: e,
                strand: strand.to_string(),
                gap,
                me: is_me,
                is_lnc: use_g.map(|u| u.all_lnc).unwrap_or(false),
                has_lnc: use_g.map(|u| u.has_lnc).unwrap_or(false),
                lnc_txs: raw_g.map(|rg| rg.lnc_txs.clone()).unwrap_or_default(),
                tx_count: raw_g.map(|rg| rg.tx.len()).unwrap_or(0),
                utr,
                ignored,
                ignored_txs,
            });
        }
        out.sort_by(|a, b| a.start.cmp(&b.start).then_with(|| a.end.cmp(&b.end)));
        out.truncate(40);
        out
    }

    pub fn polycistron_info(&self, g: &Gene, neighbors_list: &[NeighborGene]) -> PolyInfo {
        let mut reasons = Vec::new();
        for pfx in ["FGSG_", "FGRAMPH1_", "FGRRES_"] {
            if let Some(ids) = g.ref_groups.get(pfx) {
                if ids.len() > 1 {
                    reasons.push(format!("合并了多个参考基因（{}）", ids.join("、")));
                    break;
                }
            }
        }
        let mut coding: Vec<(i64, i64, &str)> = Vec::new();
        for t in &g.tx {
            if let Some(info) = g.tx_info.get(t) {
                if info.ttype.eq_ignore_ascii_case("lncrna") {
                    continue;
                }
                if !info.cds.is_empty() {
                    coding.push((info.cds[0].0, info.cds.last().unwrap().1, t.as_str()));
                }
            }
        }
        if coding.len() >= 2 {
            coding.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
            let mut max_e = coding[0].1;
            let mut prev_t = coding[0].2;
            for &(cs, ce, t) in coding.iter().skip(1) {
                if cs > max_e {
                    reasons.push(format!("包含 CDS 不重叠的编码转录本（{} 与 {}）", prev_t, t));
                    break;
                }
                if ce > max_e {
                    max_e = ce;
                    prev_t = t;
                }
            }
        }
        let strand_s = g.strand.to_string();
        let same_ov: Vec<String> = neighbors_list
            .iter()
            .filter(|n| !n.me && !n.ignored && !n.is_lnc && n.gap < 0 && n.strand == strand_s)
            .take(2)
            .map(|n| format!("{}（重叠 {} bp）", n.gene, -n.gap))
            .collect();
        if !same_ov.is_empty() {
            reasons.push(format!(
                "与同链邻基因 {} 重叠，可能存在共转录/顺反子",
                same_ov.join("、")
            ));
        }
        let summary = if reasons.is_empty() {
            String::new()
        } else {
            format!("疑似顺反子/融合结构：{}。", reasons.join("；"))
        };
        PolyInfo {
            has_poly: !reasons.is_empty(),
            reasons,
            summary,
        }
    }

    pub fn lnc_info_for_gene(
        &self,
        g: &Gene,
        neighbors_list: &[NeighborGene],
        ignore_tx: &HashSet<String>,
    ) -> LncInfo {
        let mut c_start: Option<i64> = None;
        let mut c_end: Option<i64> = None;
        for t in &g.tx {
            if let Some(info) = g.tx_info.get(t) {
                if !info.ttype.eq_ignore_ascii_case("lncrna") {
                    c_start = Some(c_start.map_or(info.start, |v| v.min(info.start)));
                    c_end = Some(c_end.map_or(info.end, |v| v.max(info.end)));
                }
            }
        }
        let mut self_lnc = Vec::new();
        for t in &g.lnc_txs {
            if let Some(info) = g.tx_info.get(t) {
                let ext = match (c_start, c_end) {
                    (Some(cs), Some(ce)) => (cs - info.start).max(0) + (info.end - ce).max(0),
                    _ => 0,
                };
                self_lnc.push(LncSelfEntry {
                    gene: g.id.clone(),
                    tx: t.clone(),
                    start: info.start,
                    end: info.end,
                    strand: info.strand.to_string(),
                    extends_bp: ext,
                    all_lnc: g.all_lnc,
                    ignored: ignore_tx.contains(t),
                });
            }
        }

        let mut adj_lnc = Vec::new();
        for n in neighbors_list {
            if n.me || n.lnc_txs.is_empty() {
                continue;
            }
            let Some(ng) = self.genes.get(&n.gene) else {
                continue;
            };
            for t in &n.lnc_txs {
                let Some(info) = ng.tx_info.get(t) else {
                    continue;
                };
                let (s, e) = (info.start, info.end);
                let (gap, rel) = if e < g.start {
                    let gp = g.start - e - 1;
                    let r = if g.strand == '+' {
                        format!("上游 {} bp", gp)
                    } else {
                        format!("下游 {} bp", gp)
                    };
                    (gp, r)
                } else if s > g.end {
                    let gp = s - g.end - 1;
                    let r = if g.strand == '+' {
                        format!("下游 {} bp", gp)
                    } else {
                        format!("上游 {} bp", gp)
                    };
                    (gp, r)
                } else {
                    let ov = g.end.min(e) - g.start.max(s) + 1;
                    (-ov, format!("重叠 {} bp", ov))
                };
                if gap > 1500 {
                    continue;
                }
                adj_lnc.push(LncAdjEntry {
                    gene: n.gene.clone(),
                    tx: t.clone(),
                    start: s,
                    end: e,
                    strand: info.strand.to_string(),
                    gap,
                    relation: rel,
                    is_lnc_gene: ng.all_lnc,
                    ignored: ignore_tx.contains(t),
                });
            }
        }
        adj_lnc.sort_by_key(|x| x.gap);
        LncInfo {
            gene: g.id.clone(),
            has_self: !self_lnc.is_empty(),
            has_adj: !adj_lnc.is_empty(),
            all_lnc: g.all_lnc,
            self_lnc,
            adj_lnc,
            url: WHEATSCAB_URL.to_string(),
        }
    }

    pub fn inspect_lnc(&self, gids: &[String], ignore_tx: &str) -> Vec<LncInfo> {
        let (ignore_set, _) = self.resolve_ignore(ignore_tx);
        let mut out = Vec::new();
        for raw in gids {
            let Some(gid) = self.resolve(raw) else {
                continue;
            };
            let g = &self.genes[&gid];
            let nb = self.neighbors(&g.seqid, g.start, g.end, &gid, 2000, &HashSet::new(), None);
            let info = self.lnc_info_for_gene(g, &nb, &ignore_set);
            let un_self = info.self_lnc.iter().any(|x| !x.ignored);
            let un_adj = info.adj_lnc.iter().any(|x| !x.ignored);
            if un_self || un_adj {
                out.push(info);
            }
        }
        out
    }

    pub fn specificity(&self, seq: &str, max_mm: usize) -> Vec<(String, i64, usize)> {
        let key = (seq.to_string(), max_mm);
        {
            let guard = self.spec_cache.lock().unwrap();
            if let Some(v) = guard.get(&key) {
                return v.clone();
            }
        }
        let s_bytes = seq.as_bytes();
        let r_bytes = rc_bytes(s_bytes);
        let l = s_bytes.len();
        if l < EDGE {
            return Vec::new();
        }
        let finder_f = memmem::Finder::new(&s_bytes[l - EDGE..]);
        let finder_r = memmem::Finder::new(&r_bytes[l - EDGE..]);

        let mut best: HashMap<(&str, i64), usize> = HashMap::new();
        for (chrom, g_bytes) in &self.seqs {
            scan_plus(s_bytes, g_bytes, max_mm, &finder_f, |pos, mm| {
                let entry = best.entry((chrom.as_str(), pos)).or_insert(mm);
                if mm < *entry {
                    *entry = mm;
                }
            });
            scan_plus(&r_bytes, g_bytes, max_mm, &finder_r, |pos, mm| {
                let entry = best.entry((chrom.as_str(), pos)).or_insert(mm);
                if mm < *entry {
                    *entry = mm;
                }
            });
        }
        let mut out: Vec<(String, i64, usize)> = best
            .into_iter()
            .map(|((c, p), m)| (c.to_string(), p, m))
            .collect();
        out.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)).then_with(|| a.2.cmp(&b.2)));

        let mut guard = self.spec_cache.lock().unwrap();
        if guard.len() > 5000 {
            guard.clear();
        }
        guard.insert(key, out.clone());
        out
    }

    pub fn spec_count(&self, seq: &str) -> usize {
        self.specificity(seq, 2).len()
    }

    /// Extract a 1-based inclusive genomic region oriented 5'->3' according to `strand`.
    pub fn extract_oriented_region(
        &self,
        chrom: &str,
        start_1: i64,
        end_1: i64,
        strand: &str,
    ) -> Result<String, String> {
        let seq = self
            .seqs
            .get(chrom)
            .ok_or_else(|| format!("Chromosome '{}' not found in active genome dataset.", chrom))?;
        if seq.is_empty() {
            return Err(format!("Chromosome '{}' is empty.", chrom));
        }
        let len = seq.len() as i64;
        let s = start_1.min(end_1).max(1).min(len) as usize;
        let e = start_1.max(end_1).max(s as i64).min(len) as usize;
        let raw = String::from_utf8_lossy(&seq[(s - 1)..e]).to_ascii_uppercase();
        if strand.trim() == "-" {
            Ok(crate::ko::thermo::rc(&raw))
        } else {
            Ok(raw)
        }
    }

    /// Extract and splice 1-based inclusive CDS exon segments oriented 5'->3' according to `strand`.
    pub fn extract_spliced_cds(
        &self,
        chrom: &str,
        segs: &[[i64; 2]],
        strand: &str,
    ) -> Result<String, String> {
        let seq = self
            .seqs
            .get(chrom)
            .ok_or_else(|| format!("Chromosome '{}' not found in active genome dataset.", chrom))?;
        if seq.is_empty() || segs.is_empty() {
            return Err("No CDS segments available to extract.".to_string());
        }
        let mut sorted: Vec<[i64; 2]> = segs.to_vec();
        sorted.sort_by_key(|pair| (pair[0].min(pair[1]), pair[0].max(pair[1])));
        let len = seq.len() as i64;
        let mut out = String::new();
        for seg in sorted {
            let s = seg[0].min(seg[1]).max(1).min(len) as usize;
            let e = seg[0].max(seg[1]).max(s as i64).min(len) as usize;
            out.push_str(&String::from_utf8_lossy(&seq[(s - 1)..e]).to_ascii_uppercase());
        }
        if strand.trim() == "-" {
            Ok(crate::ko::thermo::rc(&out))
        } else {
            Ok(out)
        }
    }
}

fn scan_plus<F: FnMut(i64, usize)>(
    seq: &[u8],
    g: &[u8],
    max_mm: usize,
    finder: &memmem::Finder<'_>,
    mut on_hit: F,
) {
    let l = seq.len();
    let offset = l - EDGE;
    for i in finder.find_iter(g) {
        if i >= offset {
            let w = i - offset;
            if w + l <= g.len() {
                let win = &g[w..w + l];
                let mut mm = 0usize;
                for (&a, &b) in win.iter().zip(seq.iter()) {
                    if a != b {
                        mm += 1;
                        if mm > max_mm {
                            break;
                        }
                    }
                }
                if mm <= max_mm {
                    on_hit((w + 1) as i64, mm);
                }
            }
        }
    }
}

fn iv_overlap_bp(ivs: &[(i64, i64)], s: i64, e: i64) -> i64 {
    let mut tot = 0i64;
    for &(x, y) in ivs {
        if y >= s && x <= e {
            tot += e.min(y) - s.max(x) + 1;
        }
    }
    tot
}

fn utr_depth_in_gene(g_other: &Gene, s: i64, e: i64) -> (i64, i64, i64) {
    let gs = g_other.start;
    let ge = g_other.end;
    let mut tot = 0i64;
    let mut max_d = 0i64;
    let mut max_len = 0i64;
    for &(us, ue) in &g_other.utr {
        if ue < s || us > e {
            continue;
        }
        let ov = e.min(ue) - s.max(us) + 1;
        tot += ov;
        let depth = if (us - gs).abs() <= (ge - ue).abs() {
            e.min(ue) - us + 1
        } else {
            ue - s.max(us) + 1
        };
        if depth > max_d {
            max_d = depth;
            max_len = ue - us + 1;
        }
    }
    (tot, max_d, max_len)
}

fn strip_trailing_t_digits(s: &str) -> &str {
    let bytes = s.as_bytes();
    let mut i = bytes.len();
    while i > 0 && bytes[i - 1].is_ascii_digit() {
        i -= 1;
    }
    if i < bytes.len() && i > 0 && bytes[i - 1] == b'T' {
        &s[..i - 1]
    } else {
        s
    }
}
