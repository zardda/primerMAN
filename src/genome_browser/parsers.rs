use crate::genome_browser::{
    Ab1Trace, AnnotationTrack, BedFeature, BrowserGenome, DataTrack, GeneFeature, SamRead,
    SignalBin, TrackData, VcfVariant,
};
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

/// Open a plain text or gzip-compressed file (detected by magic bytes `1f 8b` or `.gz` extension).
pub fn open_maybe_gz(path: &Path) -> Result<Box<dyn BufRead>, String> {
    let mut file =
        File::open(path).map_err(|e| format!("Failed to open {}: {}", path.display(), e))?;
    let mut magic = [0u8; 2];
    let n = file
        .read(&mut magic)
        .map_err(|e| format!("Failed to read {}: {}", path.display(), e))?;
    drop(file);

    let is_gz = (n == 2 && magic == [0x1f, 0x8b])
        || path
            .extension()
            .and_then(|e| e.to_str())
            .map(|e| e.eq_ignore_ascii_case("gz"))
            .unwrap_or(false);

    let file =
        File::open(path).map_err(|e| format!("Failed to reopen {}: {}", path.display(), e))?;
    if is_gz {
        Ok(Box::new(BufReader::with_capacity(
            1 << 16,
            MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 16, file)))
    }
}

pub fn load_fasta(path: &Path) -> Result<BrowserGenome, String> {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("genome.fa")
        .to_string();
    let reader = open_maybe_gz(path)?;
    parse_fasta_reader(reader, name)
}

pub fn parse_fasta_reader<R: BufRead>(mut reader: R, name: String) -> Result<BrowserGenome, String> {
    let mut chrom_order = Vec::new();
    let mut chroms: HashMap<String, Vec<u8>> = HashMap::new();
    let mut current_name: Option<String> = None;
    let mut current_seq: Vec<u8> = Vec::new();
    let mut line = String::new();

    while reader
        .read_line(&mut line)
        .map_err(|e| format!("FASTA read error: {}", e))?
        > 0
    {
        let t = line.trim();
        if t.is_empty() {
            line.clear();
            continue;
        }
        if let Some(rest) = t.strip_prefix('>') {
            if let Some(prev) = current_name.take() {
                chrom_order.push(prev.clone());
                chroms.insert(prev, std::mem::take(&mut current_seq));
            }
            let cid = rest.split_whitespace().next().unwrap_or("seq").to_string();
            current_name = Some(cid);
        } else if current_name.is_some() {
            for b in t.bytes() {
                if !b.is_ascii_whitespace() {
                    current_seq.push(b.to_ascii_uppercase());
                }
            }
        }
        line.clear();
    }

    if let Some(prev) = current_name {
        chrom_order.push(prev.clone());
        chroms.insert(prev, current_seq);
    }

    if chrom_order.is_empty() {
        return Err("No FASTA sequences found in file.".to_string());
    }

    Ok(BrowserGenome {
        name,
        chrom_order,
        chroms,
    })
}

fn parse_attr_map(attrs: &str, is_gtf: bool) -> HashMap<String, String> {
    let mut map = HashMap::new();
    if is_gtf {
        for part in attrs.split(';') {
            let p = part.trim();
            if p.is_empty() {
                continue;
            }
            if let Some((k, v)) = p.split_once(char::is_whitespace) {
                let val = v.trim().trim_matches('"').trim_matches('\'').to_string();
                if !val.is_empty() {
                    map.insert(k.trim().to_ascii_lowercase(), val);
                }
            }
        }
    } else {
        for part in attrs.split(';') {
            let p = part.trim();
            if p.is_empty() {
                continue;
            }
            if let Some((k, v)) = p.split_once('=') {
                let val = v.trim().replace("%3B", ";").replace("%2C", ",");
                if !val.is_empty() {
                    map.insert(k.trim().to_ascii_lowercase(), val);
                }
            }
        }
    }
    map
}

pub fn load_gtf_or_gff3(path: &Path) -> Result<AnnotationTrack, String> {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("annotation")
        .to_string();
    let lower = name.to_ascii_lowercase();
    let is_gtf_hint = lower.contains(".gtf");
    let reader = open_maybe_gz(path)?;
    parse_gtf_gff3_reader(reader, name, is_gtf_hint)
}

pub fn parse_gtf_gff3_reader<R: BufRead>(
    mut reader: R,
    name: String,
    is_gtf_hint: bool,
) -> Result<AnnotationTrack, String> {
    let mut genes: HashMap<String, GeneFeature> = HashMap::new();
    let mut tx_to_gene: HashMap<String, String> = HashMap::new();
    let mut line = String::new();
    let mut detected_gtf = is_gtf_hint;
    let mut format_checked = false;

    while reader
        .read_line(&mut line)
        .map_err(|e| format!("Annotation read error: {}", e))?
        > 0
    {
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            line.clear();
            continue;
        }
        if t == "##FASTA" {
            break;
        }
        let cols: Vec<&str> = t.split('\t').collect();
        if cols.len() < 9 {
            line.clear();
            continue;
        }
        let chrom = cols[0].trim();
        let ftype = cols[2].trim();
        let ftype_l = ftype.to_ascii_lowercase();
        let Ok(start) = cols[3].trim().parse::<usize>() else {
            line.clear();
            continue;
        };
        let Ok(end) = cols[4].trim().parse::<usize>() else {
            line.clear();
            continue;
        };
        let (s, e) = if start <= end {
            (start, end)
        } else {
            (end, start)
        };
        let strand = cols[6].trim().chars().next().unwrap_or('.');
        let attrs_raw = cols[8].trim();

        if !format_checked {
            format_checked = true;
            if attrs_raw.contains("gene_id ") || attrs_raw.contains("transcript_id ") {
                detected_gtf = true;
            } else if attrs_raw.contains("ID=") || attrs_raw.contains("Parent=") {
                detected_gtf = false;
            }
        }
        let attrs = parse_attr_map(attrs_raw, detected_gtf);

        if detected_gtf {
            let gid = attrs
                .get("gene_id")
                .or_else(|| attrs.get("transcript_id"))
                .cloned()
                .unwrap_or_default();
            if gid.is_empty() {
                line.clear();
                continue;
            }
            let gname = attrs
                .get("gene_name")
                .or_else(|| attrs.get("name"))
                .cloned()
                .unwrap_or_else(|| gid.clone());
            let entry = genes.entry(gid.clone()).or_insert_with(|| GeneFeature {
                id: gid,
                name: gname.clone(),
                chrom: chrom.to_string(),
                start: s,
                end: e,
                strand,
                feature_type: "gene".to_string(),
                exons: Vec::new(),
                cds: Vec::new(),
            });
            if entry.name == entry.id && gname != entry.id {
                entry.name = gname;
            }
            entry.start = entry.start.min(s);
            entry.end = entry.end.max(e);
            if ftype_l == "exon" {
                entry.exons.push((s, e));
            } else if ftype_l == "cds" {
                entry.cds.push((s, e));
            }
        } else {
            let id = attrs.get("id").cloned().unwrap_or_default();
            let parent_raw = attrs.get("parent").cloned().unwrap_or_default();
            let first_parent = parent_raw.split(',').next().unwrap_or("").trim().to_string();
            let gname = attrs
                .get("name")
                .or_else(|| attrs.get("gene"))
                .or_else(|| attrs.get("locus_tag"))
                .cloned()
                .unwrap_or_else(|| if !id.is_empty() { id.clone() } else { first_parent.clone() });

            match ftype_l.as_str() {
                "gene" | "pseudogene" | "ncrna_gene" => {
                    let key = if !id.is_empty() {
                        id.clone()
                    } else {
                        format!("{}:{}-{}", chrom, s, e)
                    };
                    let entry = genes.entry(key.clone()).or_insert_with(|| GeneFeature {
                        id: key,
                        name: gname,
                        chrom: chrom.to_string(),
                        start: s,
                        end: e,
                        strand,
                        feature_type: ftype.to_string(),
                        exons: Vec::new(),
                        cds: Vec::new(),
                    });
                    entry.start = entry.start.min(s);
                    entry.end = entry.end.max(e);
                }
                "mrna" | "transcript" | "lnc_rna" | "rrna" | "trna" | "snrna" | "snorna" => {
                    if !id.is_empty() {
                        let parent_gene = if !first_parent.is_empty() {
                            first_parent.clone()
                        } else {
                            id.clone()
                        };
                        tx_to_gene.insert(id.clone(), parent_gene.clone());
                        let entry = genes
                            .entry(parent_gene.clone())
                            .or_insert_with(|| GeneFeature {
                                id: parent_gene,
                                name: gname,
                                chrom: chrom.to_string(),
                                start: s,
                                end: e,
                                strand,
                                feature_type: ftype.to_string(),
                                exons: Vec::new(),
                                cds: Vec::new(),
                            });
                        entry.start = entry.start.min(s);
                        entry.end = entry.end.max(e);
                    }
                }
                "exon" | "cds" => {
                    let target = if !first_parent.is_empty() {
                        tx_to_gene
                            .get(&first_parent)
                            .cloned()
                            .unwrap_or_else(|| first_parent.clone())
                    } else if !id.is_empty() {
                        id.clone()
                    } else {
                        format!("{}:{}-{}", chrom, s, e)
                    };
                    let entry = genes.entry(target.clone()).or_insert_with(|| GeneFeature {
                        id: target,
                        name: gname,
                        chrom: chrom.to_string(),
                        start: s,
                        end: e,
                        strand,
                        feature_type: "gene".to_string(),
                        exons: Vec::new(),
                        cds: Vec::new(),
                    });
                    entry.start = entry.start.min(s);
                    entry.end = entry.end.max(e);
                    if ftype_l == "exon" {
                        entry.exons.push((s, e));
                    } else {
                        entry.cds.push((s, e));
                    }
                }
                _ => {}
            }
        }
        line.clear();
    }

    let mut by_chrom: HashMap<String, Vec<GeneFeature>> = HashMap::new();
    for feat in genes.into_values() {
        by_chrom.entry(feat.chrom.clone()).or_default().push(feat);
    }
    let mut track = AnnotationTrack {
        name,
        by_chrom,
        max_len_by_chrom: HashMap::new(),
        id_index: HashMap::new(),
    };
    track.finalize();
    Ok(track)
}

pub fn load_bed(path: &Path, id: u64) -> Result<DataTrack, String> {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("track.bed")
        .to_string();
    let reader = open_maybe_gz(path)?;
    parse_bed_reader(reader, id, name)
}

pub fn parse_bed_reader<R: BufRead>(
    mut reader: R,
    id: u64,
    name: String,
) -> Result<DataTrack, String> {
    let mut by_chrom: HashMap<String, Vec<BedFeature>> = HashMap::new();
    let mut line = String::new();
    while reader
        .read_line(&mut line)
        .map_err(|e| format!("BED read error: {}", e))?
        > 0
    {
        let t = line.trim();
        if t.is_empty()
            || t.starts_with('#')
            || t.starts_with("track ")
            || t.starts_with("browser ")
        {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = t.split('\t').collect();
        let cols = if cols.len() < 3 {
            t.split_whitespace().collect()
        } else {
            cols
        };
        if cols.len() < 3 {
            line.clear();
            continue;
        }
        let chrom = cols[0].to_string();
        let Ok(s0) = cols[1].parse::<usize>() else {
            line.clear();
            continue;
        };
        let Ok(e0) = cols[2].parse::<usize>() else {
            line.clear();
            continue;
        };
        let start = s0.saturating_add(1);
        let end = e0.max(start);
        let fname = cols.get(3).map(|s| s.to_string()).unwrap_or_default();
        let score = cols
            .get(4)
            .and_then(|s| s.parse::<f32>().ok())
            .unwrap_or(0.0);
        let strand = cols
            .get(5)
            .and_then(|s| s.chars().next())
            .unwrap_or('.');
        let rgb = cols.get(8).and_then(|s| {
            let parts: Vec<u8> = s.split(',').filter_map(|p| p.parse().ok()).collect();
            if parts.len() == 3 {
                Some([parts[0], parts[1], parts[2]])
            } else {
                None
            }
        });
        let mut blocks = Vec::new();
        if cols.len() >= 12 {
            let sizes: Vec<usize> = cols[10]
                .trim_end_matches(',')
                .split(',')
                .filter_map(|p| p.parse().ok())
                .collect();
            let starts: Vec<usize> = cols[11]
                .trim_end_matches(',')
                .split(',')
                .filter_map(|p| p.parse().ok())
                .collect();
            for (bsz, bst) in sizes.into_iter().zip(starts.into_iter()) {
                let b_start = start + bst;
                let b_end = b_start + bsz.saturating_sub(1);
                blocks.push((b_start, b_end));
            }
        }
        by_chrom.entry(chrom.clone()).or_default().push(BedFeature {
            chrom,
            start,
            end,
            name: fname,
            score,
            strand,
            blocks,
            rgb,
        });
        line.clear();
    }

    let mut max_len = HashMap::new();
    for (c, v) in by_chrom.iter_mut() {
        v.sort_by_key(|f| (f.start, f.end));
        let ml = v
            .iter()
            .map(|f| f.end.saturating_sub(f.start) + 1)
            .max()
            .unwrap_or(0);
        max_len.insert(c.clone(), ml);
    }

    Ok(DataTrack {
        id,
        name,
        format_label: "BED".to_string(),
        visible: true,
        color: [45, 115, 185],
        height: 92.0,
        data: TrackData::Bed { by_chrom, max_len },
    })
}

pub fn load_bedgraph(path: &Path, id: u64) -> Result<DataTrack, String> {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("track.bedGraph")
        .to_string();
    let reader = open_maybe_gz(path)?;
    parse_bedgraph_reader(reader, id, name)
}

pub fn parse_bedgraph_reader<R: BufRead>(
    mut reader: R,
    id: u64,
    name: String,
) -> Result<DataTrack, String> {
    let mut by_chrom: HashMap<String, Vec<SignalBin>> = HashMap::new();
    let mut gmin = f32::INFINITY;
    let mut gmax = f32::NEG_INFINITY;
    let mut line = String::new();

    while reader
        .read_line(&mut line)
        .map_err(|e| format!("bedGraph read error: {}", e))?
        > 0
    {
        let t = line.trim();
        if t.is_empty()
            || t.starts_with('#')
            || t.starts_with("track ")
            || t.starts_with("browser ")
        {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = t.split_whitespace().collect();
        if cols.len() < 4 {
            line.clear();
            continue;
        }
        let Ok(s0) = cols[1].parse::<usize>() else {
            line.clear();
            continue;
        };
        let Ok(e0) = cols[2].parse::<usize>() else {
            line.clear();
            continue;
        };
        let Ok(val) = cols[3].parse::<f32>() else {
            line.clear();
            continue;
        };
        if val.is_finite() {
            gmin = gmin.min(val);
            gmax = gmax.max(val);
        }
        let start = s0.saturating_add(1);
        let end = e0.max(start);
        by_chrom
            .entry(cols[0].to_string())
            .or_default()
            .push(SignalBin {
                start,
                end,
                value: val,
            });
        line.clear();
    }

    if !gmin.is_finite() {
        gmin = 0.0;
    }
    if !gmax.is_finite() {
        gmax = 1.0;
    }
    let mut max_len = HashMap::new();
    for (c, v) in by_chrom.iter_mut() {
        v.sort_by_key(|b| b.start);
        max_len.insert(
            c.clone(),
            v.iter()
                .map(|b| b.end.saturating_sub(b.start) + 1)
                .max()
                .unwrap_or(0),
        );
    }

    Ok(DataTrack {
        id,
        name,
        format_label: "bedGraph".to_string(),
        visible: true,
        color: [35, 130, 145],
        height: 82.0,
        data: TrackData::Signal {
            by_chrom,
            max_len,
            global_min: gmin.min(0.0),
            global_max: gmax.max(1e-6),
        },
    })
}

pub fn load_wig(path: &Path, id: u64) -> Result<DataTrack, String> {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("track.wig")
        .to_string();
    let reader = open_maybe_gz(path)?;
    parse_wig_reader(reader, id, name)
}

pub fn parse_wig_reader<R: BufRead>(
    mut reader: R,
    id: u64,
    name: String,
) -> Result<DataTrack, String> {
    let mut by_chrom: HashMap<String, Vec<SignalBin>> = HashMap::new();
    let mut gmin = f32::INFINITY;
    let mut gmax = f32::NEG_INFINITY;
    let mut cur_chrom = String::new();
    let mut is_fixed = false;
    let mut fixed_pos = 1usize;
    let mut fixed_step = 1usize;
    let mut span = 1usize;
    let mut line = String::new();

    while reader
        .read_line(&mut line)
        .map_err(|e| format!("WIG read error: {}", e))?
        > 0
    {
        let t = line.trim();
        if t.is_empty()
            || t.starts_with('#')
            || t.starts_with("track ")
            || t.starts_with("browser ")
        {
            line.clear();
            continue;
        }
        if t.starts_with("variableStep") || t.starts_with("fixedStep") {
            is_fixed = t.starts_with("fixedStep");
            span = 1;
            fixed_step = 1;
            fixed_pos = 1;
            for tok in t.split_whitespace().skip(1) {
                if let Some((k, v)) = tok.split_once('=') {
                    match k {
                        "chrom" => cur_chrom = v.to_string(),
                        "start" => fixed_pos = v.parse().unwrap_or(1),
                        "step" => fixed_step = v.parse().unwrap_or(1).max(1),
                        "span" => span = v.parse().unwrap_or(1).max(1),
                        _ => {}
                    }
                }
            }
            line.clear();
            continue;
        }
        if cur_chrom.is_empty() {
            line.clear();
            continue;
        }
        if is_fixed {
            if let Ok(val) = t.parse::<f32>() {
                if val.is_finite() {
                    gmin = gmin.min(val);
                    gmax = gmax.max(val);
                }
                by_chrom
                    .entry(cur_chrom.clone())
                    .or_default()
                    .push(SignalBin {
                        start: fixed_pos,
                        end: fixed_pos + span.saturating_sub(1),
                        value: val,
                    });
                fixed_pos = fixed_pos.saturating_add(fixed_step);
            }
        } else {
            let mut it = t.split_whitespace();
            if let (Some(p_s), Some(v_s)) = (it.next(), it.next()) {
                if let (Ok(pos), Ok(val)) = (p_s.parse::<usize>(), v_s.parse::<f32>()) {
                    if val.is_finite() {
                        gmin = gmin.min(val);
                        gmax = gmax.max(val);
                    }
                    by_chrom
                        .entry(cur_chrom.clone())
                        .or_default()
                        .push(SignalBin {
                            start: pos,
                            end: pos + span.saturating_sub(1),
                            value: val,
                        });
                }
            }
        }
        line.clear();
    }

    if !gmin.is_finite() {
        gmin = 0.0;
    }
    if !gmax.is_finite() {
        gmax = 1.0;
    }
    let mut max_len = HashMap::new();
    for (c, v) in by_chrom.iter_mut() {
        v.sort_by_key(|b| b.start);
        max_len.insert(
            c.clone(),
            v.iter()
                .map(|b| b.end.saturating_sub(b.start) + 1)
                .max()
                .unwrap_or(0),
        );
    }

    Ok(DataTrack {
        id,
        name,
        format_label: "WIG".to_string(),
        visible: true,
        color: [85, 110, 195],
        height: 82.0,
        data: TrackData::Signal {
            by_chrom,
            max_len,
            global_min: gmin.min(0.0),
            global_max: gmax.max(1e-6),
        },
    })
}

pub fn load_vcf(path: &Path, id: u64) -> Result<DataTrack, String> {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("variants.vcf")
        .to_string();
    let reader = open_maybe_gz(path)?;
    parse_vcf_reader(reader, id, name)
}

pub fn parse_vcf_reader<R: BufRead>(
    mut reader: R,
    id: u64,
    name: String,
) -> Result<DataTrack, String> {
    let mut by_chrom: HashMap<String, Vec<VcfVariant>> = HashMap::new();
    let mut line = String::new();
    while reader
        .read_line(&mut line)
        .map_err(|e| format!("VCF read error: {}", e))?
        > 0
    {
        let t = line.trim();
        if t.is_empty() || t.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = t.split('\t').collect();
        if cols.len() < 5 {
            line.clear();
            continue;
        }
        let Ok(pos) = cols[1].parse::<usize>() else {
            line.clear();
            continue;
        };
        let info = cols.get(7).copied().unwrap_or(".");
        let info_brief: String = info.chars().take(60).collect();
        by_chrom
            .entry(cols[0].to_string())
            .or_default()
            .push(VcfVariant {
                chrom: cols[0].to_string(),
                pos,
                id: cols[2].to_string(),
                ref_allele: cols[3].to_string(),
                alt_allele: cols[4].to_string(),
                qual: cols.get(5).copied().unwrap_or(".").to_string(),
                filter: cols.get(6).copied().unwrap_or(".").to_string(),
                info_brief,
            });
        line.clear();
    }

    for v in by_chrom.values_mut() {
        v.sort_by_key(|x| x.pos);
    }

    Ok(DataTrack {
        id,
        name,
        format_label: "VCF".to_string(),
        visible: true,
        color: [195, 70, 55],
        height: 48.0,
        data: TrackData::Vcf { by_chrom },
    })
}

fn cigar_ref_len(cigar: &str) -> usize {
    let mut total = 0usize;
    let mut num = 0usize;
    for ch in cigar.chars() {
        if let Some(d) = ch.to_digit(10) {
            num = num * 10 + d as usize;
        } else {
            if matches!(ch, 'M' | 'D' | 'N' | '=' | 'X') {
                total = total.saturating_add(num);
            }
            num = 0;
        }
    }
    total
}

pub fn load_sam(path: &Path, id: u64) -> Result<DataTrack, String> {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("reads.sam")
        .to_string();
    let reader = open_maybe_gz(path)?;
    parse_sam_reader(reader, id, name)
}

pub fn parse_sam_reader<R: BufRead>(
    mut reader: R,
    id: u64,
    name: String,
) -> Result<DataTrack, String> {
    let mut by_chrom: HashMap<String, Vec<SamRead>> = HashMap::new();
    let mut line = String::new();
    while reader
        .read_line(&mut line)
        .map_err(|e| format!("SAM read error: {}", e))?
        > 0
    {
        let t = line.trim();
        if t.is_empty() || t.starts_with('@') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = t.split('\t').collect();
        if cols.len() < 10 {
            line.clear();
            continue;
        }
        let Ok(flag) = cols[1].parse::<u32>() else {
            line.clear();
            continue;
        };
        if flag & 4 != 0 || cols[2] == "*" {
            line.clear();
            continue;
        }
        let Ok(start) = cols[3].parse::<usize>() else {
            line.clear();
            continue;
        };
        let mapq = cols[4].parse::<u8>().unwrap_or(0);
        let cigar = cols[5];
        let seq = cols[9];
        let rlen = cigar_ref_len(cigar).max(if seq == "*" { 1 } else { seq.len() });
        let end = start.saturating_add(rlen.saturating_sub(1));
        by_chrom
            .entry(cols[2].to_string())
            .or_default()
            .push(SamRead {
                qname: cols[0].to_string(),
                chrom: cols[2].to_string(),
                start,
                end,
                reverse: (flag & 16) != 0,
                mapq,
                cigar: cigar.to_string(),
                seq: if seq == "*" {
                    String::new()
                } else {
                    seq.to_string()
                },
            });
        line.clear();
    }

    let mut max_len = HashMap::new();
    for (c, v) in by_chrom.iter_mut() {
        v.sort_by_key(|r| (r.start, r.end));
        max_len.insert(
            c.clone(),
            v.iter()
                .map(|r| r.end.saturating_sub(r.start) + 1)
                .max()
                .unwrap_or(0),
        );
    }

    Ok(DataTrack {
        id,
        name,
        format_label: "SAM".to_string(),
        visible: true,
        color: [65, 125, 200],
        height: 120.0,
        data: TrackData::Sam { by_chrom, max_len },
    })
}

pub fn load_ab1(path: &Path, id: u64) -> Result<DataTrack, String> {
    let name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("trace.ab1")
        .to_string();
    let bytes =
        std::fs::read(path).map_err(|e| format!("Failed to read {}: {}", path.display(), e))?;
    let trace = parse_ab1_bytes(&bytes, name.clone())?;
    Ok(DataTrack {
        id,
        name,
        format_label: "AB1".to_string(),
        visible: true,
        color: [40, 155, 85],
        height: 160.0,
        data: TrackData::Ab1(trace),
    })
}

/// Minimal pure-Rust ABIF binary parser for Sanger chromatogram `.ab1` / `.abi` files.
pub fn parse_ab1_bytes(buf: &[u8], name: String) -> Result<Ab1Trace, String> {
    if buf.len() < 128 || &buf[0..4] != b"ABIF" {
        return Err("Invalid AB1 file: missing 'ABIF' magic header.".to_string());
    }
    let read_be_u32 = |off: usize| -> Result<u32, String> {
        if off + 4 > buf.len() {
            return Err("Unexpected EOF reading ABIF u32".to_string());
        }
        Ok(u32::from_be_bytes([
            buf[off],
            buf[off + 1],
            buf[off + 2],
            buf[off + 3],
        ]))
    };
    let read_be_i32 = |off: usize| -> Result<i32, String> {
        if off + 4 > buf.len() {
            return Err("Unexpected EOF reading ABIF i32".to_string());
        }
        Ok(i32::from_be_bytes([
            buf[off],
            buf[off + 1],
            buf[off + 2],
            buf[off + 3],
        ]))
    };

    // Root directory entry starts at offset 6 (28 bytes): tag(4), num(4), elem_type(2), elem_size(2),
    // num_elems(4), data_size(4), data_offset(4), data_handle(4)
    let dir_num_elems = read_be_u32(18)? as usize;
    let dir_offset = read_be_u32(26)? as usize;

    let mut base_order = ['G', 'A', 'T', 'C'];
    let mut channels: [Vec<u16>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
    let mut pbas_1 = String::new();
    let mut pbas_2 = String::new();
    let mut ploc_1 = Vec::new();
    let mut ploc_2 = Vec::new();
    let mut pcon_1 = Vec::new();
    let mut pcon_2 = Vec::new();

    for i in 0..dir_num_elems {
        let eo = dir_offset.saturating_add(i * 28);
        if eo + 28 > buf.len() {
            break;
        }
        let tag = &buf[eo..eo + 4];
        let tag_num = read_be_i32(eo + 4)?;
        let data_size = read_be_u32(eo + 16)? as usize;
        let data_slice: &[u8] = if data_size <= 4 {
            &buf[(eo + 20)..(eo + 20 + data_size)]
        } else {
            let off = read_be_u32(eo + 20)? as usize;
            if off.saturating_add(data_size) > buf.len() {
                continue;
            }
            &buf[off..(off + data_size)]
        };

        match (tag, tag_num) {
            (b"FWO_", 1) if data_slice.len() >= 4 => {
                base_order = [
                    (data_slice[0] as char).to_ascii_uppercase(),
                    (data_slice[1] as char).to_ascii_uppercase(),
                    (data_slice[2] as char).to_ascii_uppercase(),
                    (data_slice[3] as char).to_ascii_uppercase(),
                ];
            }
            (b"DATA", 9..=12) => {
                let idx = (tag_num - 9) as usize;
                let samples: Vec<u16> = data_slice
                    .chunks_exact(2)
                    .map(|c| i16::from_be_bytes([c[0], c[1]]).max(0) as u16)
                    .collect();
                channels[idx] = samples;
            }
            (b"PBAS", 1) => {
                pbas_1 = String::from_utf8_lossy(data_slice)
                    .chars()
                    .filter(|c| c.is_ascii_alphabetic())
                    .map(|c| c.to_ascii_uppercase())
                    .collect();
            }
            (b"PBAS", 2) => {
                pbas_2 = String::from_utf8_lossy(data_slice)
                    .chars()
                    .filter(|c| c.is_ascii_alphabetic())
                    .map(|c| c.to_ascii_uppercase())
                    .collect();
            }
            (b"PLOC", 1) => {
                ploc_1 = data_slice
                    .chunks_exact(2)
                    .map(|c| u16::from_be_bytes([c[0], c[1]]))
                    .collect();
            }
            (b"PLOC", 2) => {
                ploc_2 = data_slice
                    .chunks_exact(2)
                    .map(|c| u16::from_be_bytes([c[0], c[1]]))
                    .collect();
            }
            (b"PCON", 1) => pcon_1 = data_slice.to_vec(),
            (b"PCON", 2) => pcon_2 = data_slice.to_vec(),
            _ => {}
        }
    }

    let bases = if !pbas_2.is_empty() { pbas_2 } else { pbas_1 };
    let peak_locs = if !ploc_2.is_empty() { ploc_2 } else { ploc_1 };
    let qualities = if !pcon_2.is_empty() { pcon_2 } else { pcon_1 };

    if channels.iter().all(|c| c.is_empty()) {
        return Err("AB1 file does not contain processed trace channels (DATA 9-12).".to_string());
    }

    Ok(Ab1Trace {
        name,
        base_order,
        channels,
        bases,
        peak_locs,
        qualities,
    })
}

/// Dispatch track/trace loading based on filename extension (ignoring optional trailing `.gz`).
pub fn load_track_auto(path: &Path, id: u64) -> Result<DataTrack, String> {
    let fname = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    let base = fname.strip_suffix(".gz").unwrap_or(&fname);
    if base.ends_with(".bed") {
        load_bed(path, id)
    } else if base.ends_with(".bedgraph") || base.ends_with(".bdg") || base.ends_with(".bg") {
        load_bedgraph(path, id)
    } else if base.ends_with(".wig") || base.ends_with(".wiggle") {
        load_wig(path, id)
    } else if base.ends_with(".vcf") {
        load_vcf(path, id)
    } else if base.ends_with(".sam") {
        load_sam(path, id)
    } else if base.ends_with(".ab1") || base.ends_with(".abi") {
        load_ab1(path, id)
    } else {
        Err(format!(
            "Unsupported track/trace extension: '{}'. Supported: .bed, .bedGraph/.bdg, .wig, .vcf, .sam, .ab1/.abi (and .gz).",
            fname
        ))
    }
}
