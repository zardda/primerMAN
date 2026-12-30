use crate::genome_browser::{AnnotationTrack, BrowserGenome, DataTrack, TrackData};
use crate::ko::engine::{DesignResult, PRIMER_ORDER};
use crate::ko::genome::GenomeDataset;
use crate::ko::mut_primer::MutResult;
use crate::model::iupac::{gc_percent, reverse_complement, sanitize_dna};
use crate::model::plasmid::PlasmidFeature;
use crate::model::primer::{PrimerPairAnalysis, PrimerStrand};
use serde::{Deserialize, Serialize};

/// Cap embedded reference DNA slice size so Markdown files remain lightweight and responsive.
pub const MAX_EMBEDDED_REF_BP: usize = 25_000;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MapFeature {
    pub name: String,
    /// One of: "gene", "exon", "flank_up", "flank_down", "neighbor", "marker", "plasmid_feature", "mutation".
    pub kind: String,
    pub start_1: usize,
    pub end_1: usize,
    pub strand: char,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub color: Option<String>,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub note: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MapPrimer {
    pub name: String,
    pub start_1: usize,
    pub end_1: usize,
    pub strand: char,
    pub seq_full: String,
    pub seq_core: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tail: Option<String>,
    pub tm_c: f64,
    pub gc_pct: f64,
    #[serde(default)]
    pub hp_dg: f64,
    #[serde(default)]
    pub hd_dg: f64,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub note: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MapAmplicon {
    pub label: String,
    pub from_primer: String,
    pub to_primer: String,
    pub start_1: usize,
    pub end_1: usize,
    pub length_bp: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ta_c: Option<f64>,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub note: String,
}

/// Self-contained interactive primer & feature schematic embedded in standard Markdown via
/// a ```` ```primerman-map ```` fenced JSON block plus fallback `<details>` sequence sections.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PrimerMapSpec {
    pub title: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub subtitle: String,
    /// One of: "knockout", "mutation", "pcr", "browser".
    pub kind: String,
    pub chrom: String,
    pub start_1: usize,
    pub end_1: usize,
    #[serde(default = "default_plus")]
    pub strand: char,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub ref_seq: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
    #[serde(default)]
    pub features: Vec<MapFeature>,
    #[serde(default)]
    pub primers: Vec<MapPrimer>,
    #[serde(default)]
    pub amplicons: Vec<MapAmplicon>,
}

fn default_plus() -> char {
    '+'
}

impl PrimerMapSpec {
    pub fn span_bp(&self) -> usize {
        self.end_1.saturating_sub(self.start_1).saturating_add(1).max(1)
    }

    /// Extract a 1-based inclusive DNA slice `[s1, e1]` from `ref_seq` relative to `self.start_1`.
    pub fn slice_ref_1based(&self, s1: usize, e1: usize) -> Option<String> {
        if self.ref_seq.is_empty() {
            return None;
        }
        let lo = s1.min(e1).max(self.start_1);
        let hi = s1.max(e1).min(self.start_1 + self.ref_seq.len().saturating_sub(1));
        if lo > hi {
            return None;
        }
        let rel_s = lo.saturating_sub(self.start_1);
        let rel_e = (hi.saturating_sub(self.start_1) + 1).min(self.ref_seq.len());
        if rel_s >= rel_e {
            return None;
        }
        Some(self.ref_seq[rel_s..rel_e].to_string())
    }

    pub fn from_json(raw: &str) -> Result<Self, String> {
        serde_json::from_str::<Self>(raw.trim())
            .map_err(|e| format!("Invalid primerman-map JSON: {e}"))
    }

    pub fn to_json_compact(&self) -> String {
        serde_json::to_string(self).unwrap_or_else(|_| "{}".to_string())
    }

    /// Render a dual-purpose standard Markdown document:
    /// - Inside primerMAN Whiteboard Preview, ```` ```primerman-map ```` renders as a clickable vector map.
    /// - In Obsidian / VS Code / GitHub, the summary table and `<details>` blocks remain directly clickable.
    pub fn to_markdown(&self) -> String {
        let mut out = String::new();
        out.push_str(&format!("# {}\n\n", self.title));
        if !self.subtitle.trim().is_empty() {
            out.push_str(&format!("> {}\n\n", self.subtitle.trim()));
        }
        out.push_str(&format!(
            "- **Locus**: `{}:{}..{}` ({}, {} bp)\n",
            self.chrom,
            self.start_1,
            self.end_1,
            self.strand,
            self.span_bp()
        ));
        out.push_str(&format!(
            "- **Summary**: {} primer(s) · {} feature(s) · {} amplicon(s)\n",
            self.primers.len(),
            self.features.len(),
            self.amplicons.len()
        ));
        if !self.warnings.is_empty() {
            out.push_str("\n### Warnings\n");
            for w in &self.warnings {
                out.push_str(&format!("- {}\n", w));
            }
        }

        out.push_str("\n```primerman-map\n");
        out.push_str(&self.to_json_compact());
        out.push_str("\n```\n");

        if !self.primers.is_empty() {
            out.push_str("\n## Primers\n\n");
            out.push_str("| Primer | Strand | Len | Tm (°C) | GC% | Position | Sequence (5'→3') |\n");
            out.push_str("| :--- | :-: | :-: | :-: | :-: | :--- | :--- |\n");
            for p in &self.primers {
                out.push_str(&format!(
                    "| `{}` | `{}` | {} | {:.1} | {:.1}% | `{}..{}` | `{}` |\n",
                    p.name,
                    p.strand,
                    p.seq_full.len(),
                    p.tm_c,
                    p.gc_pct,
                    p.start_1,
                    p.end_1,
                    p.seq_full
                ));
            }
            out.push('\n');
            for p in &self.primers {
                out.push_str(&format!(
                    "<details><summary><b>{}</b> ({} | {}..{} | Tm {:.1} °C | GC {:.1}%)</summary>\n\n",
                    p.name, p.strand, p.start_1, p.end_1, p.tm_c, p.gc_pct
                ));
                if let Some(ref t) = p.tail {
                    out.push_str(&format!("- **5' Tail** ({} nt): `{}`\n", t.len(), t));
                    out.push_str(&format!("- **Specific Core** ({} nt): `{}`\n", p.seq_core.len(), p.seq_core));
                }
                if !p.note.is_empty() {
                    out.push_str(&format!("- **Note**: {}\n", p.note));
                }
                out.push_str(&format!(
                    "\n```dna\n{}\n```\n\n</details>\n\n",
                    wrap_seq(&p.seq_full, 80)
                ));
            }
        }

        if !self.amplicons.is_empty() {
            out.push_str("## Amplicons\n\n");
            out.push_str("| Amplicon | Pair | Span | Length (bp) | Ta (°C) | Note |\n");
            out.push_str("| :--- | :--- | :--- | :-: | :-: | :--- |\n");
            for a in &self.amplicons {
                let ta = a
                    .ta_c
                    .map(|v| format!("{v:.1}"))
                    .unwrap_or_else(|| "-".to_string());
                out.push_str(&format!(
                    "| {} | `{} / {}` | `{}..{}` | {} | {} | {} |\n",
                    a.label, a.from_primer, a.to_primer, a.start_1, a.end_1, a.length_bp, ta, a.note
                ));
            }
            out.push('\n');
        }

        if !self.features.is_empty() && !self.ref_seq.is_empty() {
            out.push_str("## Features & Flanking Sequences\n\n");
            for f in &self.features {
                if let Some(sub) = self.slice_ref_1based(f.start_1, f.end_1) {
                    let preview_len = sub.len();
                    let shown = if sub.len() > 2400 {
                        format!("{}\n... (truncated, total {} bp)", &sub[..2400], preview_len)
                    } else {
                        wrap_seq(&sub, 80)
                    };
                    out.push_str(&format!(
                        "<details><summary><b>{}</b> [{}] ({}..{}, {}, {} bp)</summary>\n\n```dna\n{}\n```\n\n</details>\n\n",
                        f.name, f.kind, f.start_1, f.end_1, f.strand, preview_len, shown
                    ));
                }
            }
        }

        out
    }
}

fn wrap_seq(seq: &str, width: usize) -> String {
    if seq.len() <= width || width == 0 {
        return seq.to_string();
    }
    let mut out = String::with_capacity(seq.len() + seq.len() / width + 2);
    for (i, ch) in seq.chars().enumerate() {
        if i > 0 && i % width == 0 {
            out.push('\n');
        }
        out.push(ch);
    }
    out
}

fn slice_dataset_region(
    ds: Option<&GenomeDataset>,
    chrom: &str,
    start_1: usize,
    end_1: usize,
) -> (usize, usize, String) {
    let Some(ds) = ds else {
        return (start_1, end_1, String::new());
    };
    let Some(bytes) = ds.seqs.get(chrom) else {
        return (start_1, end_1, String::new());
    };
    if bytes.is_empty() {
        return (start_1, end_1, String::new());
    }
    let s = start_1.max(1).min(bytes.len());
    let mut e = end_1.max(s).min(bytes.len());
    if e - s + 1 > MAX_EMBEDDED_REF_BP {
        e = s + MAX_EMBEDDED_REF_BP - 1;
    }
    let seq = String::from_utf8_lossy(&bytes[(s - 1)..e])
        .to_ascii_uppercase();
    (s, e, seq)
}

/// Build an interactive `PrimerMapSpec` for a Split-Marker Knockout (1F-8R) design result.
pub fn build_ko_primer_map(r: &DesignResult, ds: Option<&GenomeDataset>) -> PrimerMapSpec {
    let mut min_bp = r.start.max(1) as usize;
    let mut max_bp = r.end.max(r.start).max(1) as usize;
    for p in r.primers.values() {
        min_bp = min_bp.min(p.g_start.max(1) as usize);
        max_bp = max_bp.max(p.g_end.max(p.g_start).max(1) as usize);
    }
    let pad = 160usize;
    let win_s = min_bp.saturating_sub(pad).max(1);
    let win_e = max_bp.saturating_add(pad);
    let (start_1, end_1, ref_seq) = slice_dataset_region(ds, &r.seqid, win_s, win_e);

    let mut features = Vec::new();
    // Target gene body
    features.push(MapFeature {
        name: r.gene.clone(),
        kind: "gene".to_string(),
        start_1: r.start.max(1) as usize,
        end_1: r.end.max(r.start).max(1) as usize,
        strand: r.strand.chars().next().unwrap_or('+'),
        color: Some("#16a34a".to_string()),
        note: format!("Target gene ({} bp)", r.gene_len),
    });

    // Exon structure when dataset is available
    if let Some(ds) = ds {
        if let Some(g) = ds.genes.get(&r.gene) {
            if let Some(exons) = g.exon_sets.first() {
                for (ei, &(es, ee)) in exons.iter().enumerate() {
                    features.push(MapFeature {
                        name: format!("{} Exon {}", r.gene, ei + 1),
                        kind: "exon".to_string(),
                        start_1: es.max(1) as usize,
                        end_1: ee.max(es).max(1) as usize,
                        strand: g.strand,
                        color: Some("#059669".to_string()),
                        note: format!("{} bp", (ee - es).max(0) + 1),
                    });
                }
            }
        }
    }

    // Neighbor genes from DesignResult
    for nb in &r.neighbors {
        if nb.me {
            continue;
        }
        let ns = nb.start.max(1) as usize;
        let ne = nb.end.max(nb.start).max(1) as usize;
        if ne < start_1 || ns > end_1 {
            continue;
        }
        features.push(MapFeature {
            name: nb.gene.clone(),
            kind: "neighbor".to_string(),
            start_1: ns.max(start_1),
            end_1: ne.min(end_1),
            strand: nb.strand.chars().next().unwrap_or('.'),
            color: Some("#d97706".to_string()),
            note: if nb.is_lnc {
                format!("Neighbor lncRNA (gap {} bp)", nb.gap)
            } else {
                format!("Neighbor gene (gap {} bp)", nb.gap)
            },
        });
    }

    // Homology flanks derived from 1F..2R and 3F..4R
    if let (Some(p1), Some(p2)) = (r.primers.get("1F"), r.primers.get("2R")) {
        let s = p1.g_start.min(p2.g_start).max(1) as usize;
        let e = p1.g_end.max(p2.g_end).max(s as i64) as usize;
        features.push(MapFeature {
            name: "5' Homology Arm (P1)".to_string(),
            kind: "flank_up".to_string(),
            start_1: s,
            end_1: e,
            strand: '+',
            color: Some("#0284c7".to_string()),
            note: format!("1F-2R ({} bp)", r.p1_len),
        });
    }
    if let (Some(p3), Some(p4)) = (r.primers.get("3F"), r.primers.get("4R")) {
        let s = p3.g_start.min(p4.g_start).max(1) as usize;
        let e = p3.g_end.max(p4.g_end).max(s as i64) as usize;
        features.push(MapFeature {
            name: "3' Homology Arm (P2)".to_string(),
            kind: "flank_down".to_string(),
            start_1: s,
            end_1: e,
            strand: '+',
            color: Some("#0d9488".to_string()),
            note: format!("3F-4R ({} bp)", r.p2_len),
        });
    }

    // 8 primers
    let mut primers = Vec::new();
    for slot in PRIMER_ORDER {
        if let Some(p) = r.primers.get(slot) {
            let mut note_parts = vec![p.zone.clone()];
            if let Some(spec) = p.spec {
                if spec > 1 {
                    note_parts.push(format!("<=2mm hits: {spec}"));
                }
            }
            if p.utr {
                note_parts.push("UTR overlap".to_string());
            }
            primers.push(MapPrimer {
                name: format!("{}_{}", r.gene, slot),
                start_1: p.g_start.max(1) as usize,
                end_1: p.g_end.max(p.g_start).max(1) as usize,
                strand: if p.forward { '+' } else { '-' },
                seq_full: p.full_seq().to_string(),
                seq_core: p.seq.clone(),
                tail: p.tail.clone(),
                tm_c: p.tm,
                gc_pct: p.gc,
                hp_dg: p.hp,
                hd_dg: p.hd,
                note: note_parts.join(" | "),
            });
        }
    }

    // Amplicons
    let mut amplicons = Vec::new();
    let add_amp = |out: &mut Vec<MapAmplicon>,
                   label: &str,
                   a: &str,
                   b: &str,
                   len_bp: usize,
                   note: String| {
        if let (Some(pa), Some(pb)) = (r.primers.get(a), r.primers.get(b)) {
            let s = pa.g_start.min(pb.g_start).max(1) as usize;
            let e = pa.g_end.max(pb.g_end).max(s as i64) as usize;
            let ta = (pa.tm.min(pb.tm) - 3.0).clamp(45.0, 72.0);
            out.push(MapAmplicon {
                label: label.to_string(),
                from_primer: format!("{}_{}", r.gene, a),
                to_primer: format!("{}_{}", r.gene, b),
                start_1: s,
                end_1: e,
                length_bp: len_bp,
                ta_c: Some(ta),
                note,
            });
        }
    };
    add_amp(&mut amplicons, "P1 (1F-2R)", "1F", "2R", r.p1_len.max(0) as usize, "Upstream arm".to_string());
    add_amp(&mut amplicons, "P2 (3F-4R)", "3F", "4R", r.p2_len.max(0) as usize, "Downstream arm".to_string());
    add_amp(&mut amplicons, "Internal (5F-6R)", "5F", "6R", r.p56_len.max(0) as usize, "KO strain negative".to_string());
    add_amp(
        &mut amplicons,
        "Outer (7F-8R)",
        "7F",
        "8R",
        r.wt_len.max(0) as usize,
        format!("WT {} bp -> KO {} bp", r.wt_len, r.ko_len),
    );

    PrimerMapSpec {
        title: format!("KO Split-Marker Map: {} ({})", r.gene, r.marker),
        subtitle: format!(
            "Split-Marker 1F-8R design · WT {} bp -> KO {} bp (Δ {} bp)",
            r.wt_len, r.ko_len, r.delta_len
        ),
        kind: "knockout".to_string(),
        chrom: r.seqid.clone(),
        start_1,
        end_1,
        strand: r.strand.chars().next().unwrap_or('+'),
        ref_seq,
        warnings: r.warnings.clone(),
        features,
        primers,
        amplicons,
    }
}

/// Build an interactive `PrimerMapSpec` for a Point Mutation design item.
pub fn build_mut_primer_map(
    mres: &MutResult,
    item_idx: usize,
    ds: Option<&GenomeDataset>,
) -> Option<PrimerMapSpec> {
    let item = mres.items.get(item_idx)?;
    let use_genome = ds.and_then(|d| d.seqs.get(&mres.chrom)).is_some();

    let mut min_bp = if use_genome {
        mres.start.max(1) as usize
    } else {
        1
    };
    let mut max_bp = if use_genome {
        mres.end.max(mres.start).max(1) as usize
    } else {
        mres.cds_len.max(item.pair.g_end.max(1) as usize)
    };

    let f7 = item.f7.as_ref().or(mres.f7.as_ref());
    let r8 = item.r8.as_ref().or(mres.r8.as_ref());
    if let Some(p) = f7 {
        min_bp = min_bp.min(p.g_start.max(1) as usize);
        max_bp = max_bp.max(p.g_end.max(1) as usize);
    }
    if let Some(p) = r8 {
        min_bp = min_bp.min(p.g_start.max(1) as usize);
        max_bp = max_bp.max(p.g_end.max(1) as usize);
    }
    min_bp = min_bp.min(item.pair.g_start.max(1) as usize);
    max_bp = max_bp.max(item.pair.g_end.max(1) as usize);

    let (start_1, end_1, ref_seq) = if use_genome {
        let pad = 120usize;
        slice_dataset_region(ds, &mres.chrom, min_bp.saturating_sub(pad).max(1), max_bp + pad)
    } else {
        let seq = sanitize_dna(&mres.wt_cds);
        let e = seq.len().max(max_bp).max(1);
        (1, e, seq)
    };

    let mut features = Vec::new();
    features.push(MapFeature {
        name: format!("{} ({})", mres.gene, mres.tx),
        kind: "gene".to_string(),
        start_1: if use_genome { mres.start.max(1) as usize } else { 1 },
        end_1: if use_genome { mres.end.max(1) as usize } else { mres.cds_len.max(1) },
        strand: mres.strand.chars().next().unwrap_or('+'),
        color: Some("#16a34a".to_string()),
        note: format!("CDS {} bp", mres.cds_len),
    });

    if use_genome {
        for (ei, seg) in mres.segs.iter().enumerate() {
            features.push(MapFeature {
                name: format!("CDS Exon {}", ei + 1),
                kind: "exon".to_string(),
                start_1: seg[0].max(1) as usize,
                end_1: seg[1].max(seg[0]).max(1) as usize,
                strand: mres.strand.chars().next().unwrap_or('+'),
                color: Some("#059669".to_string()),
                note: String::new(),
            });
        }
    }

    let mut_gpos = item.g_pos.max(1) as usize;
    features.push(MapFeature {
        name: format!("{} ({})", item.mut_tag, item.aa.label),
        kind: "mutation".to_string(),
        start_1: mut_gpos,
        end_1: mut_gpos.saturating_add(item.pair.mut_span_len.saturating_sub(1)),
        strand: mres.strand.chars().next().unwrap_or('+'),
        color: Some("#dc2626".to_string()),
        note: format!("{} -> {}", item.aa.wt_codon, item.aa.mut_codon),
    });

    let mut primers = Vec::new();
    if let Some(p) = f7 {
        primers.push(MapPrimer {
            name: p.name.clone(),
            start_1: p.g_start.max(1) as usize,
            end_1: p.g_end.max(p.g_start).max(1) as usize,
            strand: '+',
            seq_full: p.seq.clone(),
            seq_core: p.seq.clone(),
            tail: None,
            tm_c: p.tm,
            gc_pct: gc_percent(&p.seq),
            hp_dg: 0.0,
            hd_dg: 0.0,
            note: "Outer forward primer".to_string(),
        });
    }
    primers.push(MapPrimer {
        name: item.name_f.clone(),
        start_1: item.pair.g_start.max(1) as usize,
        end_1: item.pair.g_end.max(item.pair.g_start).max(1) as usize,
        strand: '+',
        seq_full: item.pair.seq_f.clone(),
        seq_core: item.pair.seq_f.clone(),
        tail: None,
        tm_c: item.pair.tm_wt_f,
        gc_pct: item.pair.gc,
        hp_dg: item.pair.hp,
        hd_dg: item.pair.hd,
        note: format!("Mutation F (full Tm {:.1}°C, {})", item.pair.tm_full, item.mut_tag),
    });
    primers.push(MapPrimer {
        name: item.name_r.clone(),
        start_1: item.pair.g_start.max(1) as usize,
        end_1: item.pair.g_end.max(item.pair.g_start).max(1) as usize,
        strand: '-',
        seq_full: item.pair.seq_r.clone(),
        seq_core: item.pair.seq_r.clone(),
        tail: None,
        tm_c: item.pair.tm_wt_r,
        gc_pct: gc_percent(&item.pair.seq_r),
        hp_dg: item.pair.hp,
        hd_dg: item.pair.hd,
        note: format!("Mutation R (full Tm {:.1}°C, {})", item.pair.tm_full, item.mut_tag),
    });
    if let Some(p) = r8 {
        primers.push(MapPrimer {
            name: p.name.clone(),
            start_1: p.g_start.max(1) as usize,
            end_1: p.g_end.max(p.g_start).max(1) as usize,
            strand: '-',
            seq_full: p.seq.clone(),
            seq_core: p.seq.clone(),
            tail: None,
            tm_c: p.tm,
            gc_pct: gc_percent(&p.seq),
            hp_dg: 0.0,
            hd_dg: 0.0,
            note: "Outer reverse primer".to_string(),
        });
    }

    let mut amplicons = Vec::new();
    if let (Some(p7), Some(len)) = (f7, item.left_len) {
        amplicons.push(MapAmplicon {
            label: "Left Fragment".to_string(),
            from_primer: p7.name.clone(),
            to_primer: item.name_r.clone(),
            start_1: p7.g_start.min(item.pair.g_start).max(1) as usize,
            end_1: p7.g_end.max(item.pair.g_end).max(1) as usize,
            length_bp: len.max(0) as usize,
            ta_c: item.ta_left,
            note: "Overlap-extension left arm".to_string(),
        });
    }
    if let (Some(p8), Some(len)) = (r8, item.right_len) {
        amplicons.push(MapAmplicon {
            label: "Right Fragment".to_string(),
            from_primer: item.name_f.clone(),
            to_primer: p8.name.clone(),
            start_1: item.pair.g_start.min(p8.g_start).max(1) as usize,
            end_1: item.pair.g_end.max(p8.g_end).max(1) as usize,
            length_bp: len.max(0) as usize,
            ta_c: item.ta_right,
            note: "Overlap-extension right arm".to_string(),
        });
    }
    if let (Some(p7), Some(p8), Some(len)) = (f7, r8, item.full_len) {
        amplicons.push(MapAmplicon {
            label: "Full Assembly".to_string(),
            from_primer: p7.name.clone(),
            to_primer: p8.name.clone(),
            start_1: p7.g_start.min(p8.g_start).max(1) as usize,
            end_1: p7.g_end.max(p8.g_end).max(1) as usize,
            length_bp: len.max(0) as usize,
            ta_c: None,
            note: "SOE-PCR full-length mutant product".to_string(),
        });
    }

    let mut warnings = mres.global_notes.clone();
    warnings.extend(item.notes.clone());

    Some(PrimerMapSpec {
        title: format!("Point Mutation Map: {} {} ({})", mres.gene, item.mut_tag, item.aa.label),
        subtitle: format!(
            "Transcript {} · {} -> {} · Overlap {} bp",
            mres.tx, item.aa.wt_codon, item.aa.mut_codon, item.pair.len
        ),
        kind: "mutation".to_string(),
        chrom: mres.chrom.clone(),
        start_1,
        end_1,
        strand: mres.strand.chars().next().unwrap_or('+'),
        ref_seq,
        warnings,
        features,
        primers,
        amplicons,
    })
}

/// Build an interactive `PrimerMapSpec` for a standard PCR primer pair on a template sequence.
pub fn build_pcr_primer_map(
    doc_name: &str,
    template_dna: &str,
    _start_5p: i32,
    pair: &PrimerPairAnalysis,
    plasmid_features: &[PlasmidFeature],
) -> PrimerMapSpec {
    let clean = sanitize_dna(template_dna);
    let tlen = clean.len().max(1);
    let (fs, fe) = pair.sense.template_span();
    let (rs, re) = pair.antisense.template_span();
    let f_start_1 = fs + 1;
    let f_end_1 = (fe + 1).min(tlen);
    let r_start_1 = rs + 1;
    let r_end_1 = (re + 1).min(tlen);

    let (win_s, win_e, ref_seq) = if tlen <= MAX_EMBEDDED_REF_BP {
        (1, tlen, clean)
    } else {
        let pad = 600usize;
        let lo = f_start_1.min(r_start_1).saturating_sub(pad).max(1);
        let hi = f_end_1.max(r_end_1).saturating_add(pad).min(tlen);
        let s = lo;
        let e = hi.min(s + MAX_EMBEDDED_REF_BP - 1);
        (s, e, clean[(s - 1)..e].to_string())
    };

    let mut features = Vec::new();
    for pf in plasmid_features {
        let ps = pf.start_1based.min(pf.end_1based).max(1);
        let pe = pf.start_1based.max(pf.end_1based).min(tlen);
        if pe < win_s || ps > win_e {
            continue;
        }
        features.push(MapFeature {
            name: pf.name.clone(),
            kind: "plasmid_feature".to_string(),
            start_1: ps.max(win_s),
            end_1: pe.min(win_e),
            strand: pf.strand.symbol().chars().next().unwrap_or('.'),
            color: Some(pf.color_hex()),
            note: pf.kind.genbank_key().to_string(),
        });
    }

    let primers = vec![
        MapPrimer {
            name: format!("{}_F", doc_name),
            start_1: f_start_1,
            end_1: f_end_1,
            strand: '+',
            seq_full: pair.sense.sequence.clone(),
            seq_core: pair.sense.sequence.clone(),
            tail: None,
            tm_c: pair.sense.tm,
            gc_pct: pair.sense.gc_percent,
            hp_dg: pair.sense.worst_hairpin_dg(),
            hd_dg: pair.sense.worst_dimer_dg(),
            note: format!("Rating {:.1} | 3'ΔG {:.2}", pair.sense.rating, pair.sense.stability_3prime),
        },
        MapPrimer {
            name: format!("{}_R", doc_name),
            start_1: r_start_1,
            end_1: r_end_1,
            strand: '-',
            seq_full: pair.antisense.sequence.clone(),
            seq_core: pair.antisense.sequence.clone(),
            tail: None,
            tm_c: pair.antisense.tm,
            gc_pct: pair.antisense.gc_percent,
            hp_dg: pair.antisense.worst_hairpin_dg(),
            hd_dg: pair.antisense.worst_dimer_dg(),
            note: format!(
                "Rating {:.1} | 3'ΔG {:.2}",
                pair.antisense.rating, pair.antisense.stability_3prime
            ),
        },
    ];

    let amp_s = f_start_1.min(r_start_1);
    let amp_e = f_end_1.max(r_end_1);
    let amplicons = vec![MapAmplicon {
        label: format!("PCR Amplicon ({} bp)", pair.product_length),
        from_primer: format!("{}_F", doc_name),
        to_primer: format!("{}_R", doc_name),
        start_1: amp_s,
        end_1: amp_e,
        length_bp: pair.product_length,
        ta_c: Some(pair.ta_opt),
        note: format!("Product Tm {:.1}°C · Pair Rating {:.1}", pair.product_tm, pair.pair_rating),
    }];

    let _ = PrimerStrand::Sense;
    let _ = reverse_complement;

    PrimerMapSpec {
        title: format!("PCR Primer Map: {}", doc_name),
        subtitle: format!(
            "Amplicon {} bp · Optimal Ta {:.1} °C · Rating {:.1}/100",
            pair.product_length, pair.ta_opt, pair.pair_rating
        ),
        kind: "pcr".to_string(),
        chrom: doc_name.to_string(),
        start_1: win_s,
        end_1: win_e,
        strand: '+',
        ref_seq,
        warnings: Vec::new(),
        features,
        primers,
        amplicons,
    }
}

/// Build an interactive `PrimerMapSpec` directly from a Genome Browser viewport or selection.
pub fn build_browser_primer_map(
    chrom: &str,
    start_1: usize,
    end_1: usize,
    genome: Option<&BrowserGenome>,
    ann: Option<&AnnotationTrack>,
    tracks: &[DataTrack],
) -> PrimerMapSpec {
    let lo = start_1.min(end_1).max(1);
    let mut hi = start_1.max(end_1).max(lo);
    if hi - lo + 1 > MAX_EMBEDDED_REF_BP {
        hi = lo + MAX_EMBEDDED_REF_BP - 1;
    }
    let ref_seq = genome
        .and_then(|g| g.slice_1based(chrom, lo, hi))
        .map(|s| s.to_ascii_uppercase())
        .unwrap_or_default();

    let mut features = Vec::new();
    if let Some(a) = ann {
        for g in a.query_visible(chrom, lo, hi) {
            if g.end < lo || g.start > hi {
                continue;
            }
            features.push(MapFeature {
                name: g.name.clone(),
                kind: "gene".to_string(),
                start_1: g.start.max(lo),
                end_1: g.end.min(hi),
                strand: g.strand,
                color: Some("#16a34a".to_string()),
                note: g.feature_type.clone(),
            });
            for &(es, ee) in &g.exons {
                if ee < lo || es > hi {
                    continue;
                }
                features.push(MapFeature {
                    name: format!("{} exon", g.name),
                    kind: "exon".to_string(),
                    start_1: es.max(lo),
                    end_1: ee.min(hi),
                    strand: g.strand,
                    color: Some("#059669".to_string()),
                    note: String::new(),
                });
            }
        }
    }

    let mut primers = Vec::new();
    for trk in tracks {
        if !trk.visible {
            continue;
        }
        if let TrackData::Primers { by_chrom } = &trk.data {
            if let Some(list) = by_chrom.get(chrom) {
                for pf in list {
                    if pf.end < lo || pf.start > hi {
                        continue;
                    }
                    primers.push(MapPrimer {
                        name: pf.name.clone(),
                        start_1: pf.start,
                        end_1: pf.end,
                        strand: pf.strand,
                        seq_full: pf.seq_full.clone(),
                        seq_core: pf.seq_core.clone(),
                        tail: pf.tail.clone(),
                        tm_c: pf.tm_c,
                        gc_pct: pf.gc_pct,
                        hp_dg: 0.0,
                        hd_dg: 0.0,
                        note: pf.note.clone(),
                    });
                }
            }
        }
    }

    PrimerMapSpec {
        title: format!("Browser Snapshot: {}:{}..{}", chrom, lo, hi),
        subtitle: format!(
            "{} bp extracted · {} feature(s) · {} overlaid primer(s)",
            hi - lo + 1,
            features.len(),
            primers.len()
        ),
        kind: "browser".to_string(),
        chrom: chrom.to_string(),
        start_1: lo,
        end_1: hi,
        strand: '+',
        ref_seq,
        warnings: Vec::new(),
        features,
        primers,
        amplicons: Vec::new(),
    }
}
