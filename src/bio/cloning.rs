use crate::bio::oligo_tools::fold_dna_mfe_zuker;
use crate::model::enzyme::{OverhangType, RestrictionEnzyme};
use crate::model::iupac::{gc_percent, pattern_matches, reverse_complement, sanitize_dna};
use crate::model::plasmid::{FeatureKind, FeatureStrand, PlasmidDoc, PlasmidFeature, Topology};
use crate::model::preferences::Preferences;
use crate::model::whiteboard::compute_live_metrics;
use serde::{Deserialize, Serialize};

// ===========================================================================
// 1. Circular & Linear Multi-Enzyme Restriction Digest + Simulated Gel
// ===========================================================================

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CutEvent {
    pub enzyme_name: String,
    pub recognition_seq: String,
    pub site_start0: usize,
    pub cut_top0: usize,
    pub cut_bottom0: usize,
    pub overhang_type: OverhangType,
    pub overhang_seq: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DigestEnd {
    pub enzyme_name: String,
    pub overhang_type: OverhangType,
    /// Single-stranded overhang bases in 5'->3' orientation (empty for blunt/linear ends).
    pub overhang_5to3: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DigestFragment {
    pub index: usize,
    pub length: usize,
    pub start_1based: usize,
    pub end_1based: usize,
    pub left_end: DigestEnd,
    pub right_end: DigestEnd,
    pub sequence: String,
    pub features: Vec<PlasmidFeature>,
    pub gc_percent: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DigestResult {
    pub source_name: String,
    pub source_len: usize,
    pub topology: Topology,
    pub enzyme_names: Vec<String>,
    pub cut_events: Vec<CutEvent>,
    pub fragments: Vec<DigestFragment>,
    pub linearized: bool,
    pub uncut: bool,
}

/// Find all restriction enzyme cut events on a circular or linear DNA molecule.
pub fn find_digest_cuts(
    dna: &str,
    topology: Topology,
    enzymes: &[RestrictionEnzyme],
) -> Vec<CutEvent> {
    let seq = sanitize_dna(dna);
    let n = seq.len();
    if n == 0 {
        return Vec::new();
    }
    let doubled = if topology == Topology::Circular {
        format!("{}{}", seq, seq)
    } else {
        seq.clone()
    };
    let bytes = doubled.as_bytes();
    let mut events = Vec::new();

    for enz in enzymes {
        let pat = enz.recognition_seq.as_bytes();
        let plen = pat.len();
        if plen == 0 || plen > n {
            continue;
        }
        let max_start = if topology == Topology::Circular {
            n
        } else {
            n - plen + 1
        };
        let palindromic = enz.is_palindromic();
        let rc_pat_str = reverse_complement(&enz.recognition_seq);
        let rc_pat = rc_pat_str.as_bytes();

        for i in 0..max_start {
            let win = &bytes[i..i + plen];
            let fwd_match = win
                .iter()
                .zip(pat.iter())
                .all(|(&sb, &pb)| pattern_matches(sb, pb));
            if fwd_match {
                let cut_top0 = (i + enz.cut_top) % n;
                let cut_bottom0 = (i + enz.cut_bottom) % n;
                let ov_seq = extract_overhang_from_win(win, enz.cut_top, enz.cut_bottom);
                events.push(CutEvent {
                    enzyme_name: enz.name.clone(),
                    recognition_seq: enz.recognition_seq.clone(),
                    site_start0: i % n,
                    cut_top0,
                    cut_bottom0,
                    overhang_type: enz.overhang_type,
                    overhang_seq: ov_seq,
                });
            }
            if !palindromic {
                let rev_match = win
                    .iter()
                    .zip(rc_pat.iter())
                    .all(|(&sb, &pb)| pattern_matches(sb, pb));
                if rev_match {
                    let top_rel = plen.saturating_sub(enz.cut_bottom);
                    let bot_rel = plen.saturating_sub(enz.cut_top);
                    let cut_top0 = (i + top_rel) % n;
                    let cut_bottom0 = (i + bot_rel) % n;
                    let ov_seq = extract_overhang_from_win(win, top_rel, bot_rel);
                    events.push(CutEvent {
                        enzyme_name: enz.name.clone(),
                        recognition_seq: enz.recognition_seq.clone(),
                        site_start0: i % n,
                        cut_top0,
                        cut_bottom0,
                        overhang_type: enz.overhang_type,
                        overhang_seq: ov_seq,
                    });
                }
            }
        }
    }

    events.sort_by_key(|e| e.cut_top0);
    // Deduplicate identical cut coordinates from overlapping enzyme records
    let mut dedup: Vec<CutEvent> = Vec::new();
    for ev in events {
        if dedup
            .last()
            .map(|prev| prev.cut_top0 == ev.cut_top0 && prev.enzyme_name == ev.enzyme_name)
            .unwrap_or(false)
        {
            continue;
        }
        dedup.push(ev);
    }
    dedup
}

fn extract_overhang_from_win(win: &[u8], cut_top: usize, cut_bottom: usize) -> String {
    if cut_top == cut_bottom {
        return String::new();
    }
    let lo = cut_top.min(cut_bottom).min(win.len());
    let hi = cut_top.max(cut_bottom).min(win.len());
    let top_slice = String::from_utf8_lossy(&win[lo..hi]).to_string();
    if cut_top < cut_bottom {
        // 5' overhang on right fragment top strand is top_slice in 5'->3'
        top_slice
    } else {
        // 3' overhang: bottom strand is complementary, 5'->3' read of top overhang
        top_slice
    }
}

/// Simulate circular or linear restriction digestion of a `PlasmidDoc` with `enzymes`.
/// Preserves exact total base-pair conservation (`sum(fragment.length) == doc.len()`).
pub fn simulate_digest(doc: &PlasmidDoc, enzymes: &[RestrictionEnzyme]) -> DigestResult {
    let n = doc.len();
    let enzyme_names: Vec<String> = enzymes.iter().map(|e| e.name.clone()).collect();
    if n == 0 {
        return DigestResult {
            source_name: doc.name.clone(),
            source_len: 0,
            topology: doc.topology,
            enzyme_names,
            cut_events: Vec::new(),
            fragments: Vec::new(),
            linearized: false,
            uncut: true,
        };
    }

    let cut_events = find_digest_cuts(&doc.sequence, doc.topology, enzymes);
    if cut_events.is_empty() {
        let frag = DigestFragment {
            index: 1,
            length: n,
            start_1based: 1,
            end_1based: n,
            left_end: DigestEnd {
                enzyme_name: if doc.topology == Topology::Circular {
                    "Circular (Uncut)".to_string()
                } else {
                    "5' End".to_string()
                },
                overhang_type: OverhangType::Blunt,
                overhang_5to3: String::new(),
            },
            right_end: DigestEnd {
                enzyme_name: if doc.topology == Topology::Circular {
                    "Circular (Uncut)".to_string()
                } else {
                    "3' End".to_string()
                },
                overhang_type: OverhangType::Blunt,
                overhang_5to3: String::new(),
            },
            sequence: doc.sequence.clone(),
            features: doc.features.clone(),
            gc_percent: doc.gc_percent(),
        };
        return DigestResult {
            source_name: doc.name.clone(),
            source_len: n,
            topology: doc.topology,
            enzyme_names,
            cut_events,
            fragments: vec![frag],
            linearized: false,
            uncut: true,
        };
    }

    let mut fragments = Vec::new();
    match doc.topology {
        Topology::Circular => {
            let k = cut_events.len();
            for i in 0..k {
                let left_ev = &cut_events[i];
                let right_ev = &cut_events[(i + 1) % k];
                let s0 = left_ev.cut_top0;
                let e0 = right_ev.cut_top0;
                let flen = if k == 1 {
                    n
                } else if e0 > s0 {
                    e0 - s0
                } else {
                    (n - s0) + e0
                };
                if flen == 0 {
                    continue;
                }
                let fseq = if k == 1 {
                    format!("{}{}", &doc.sequence[s0..], &doc.sequence[..s0])
                } else {
                    doc.slice_circular_0based(s0, e0)
                };
                let remapped = doc.remap_features_in_slice(s0, flen, 0, flen, false);
                let end_1 = ((s0 + flen - 1) % n) + 1;
                fragments.push(DigestFragment {
                    index: fragments.len() + 1,
                    length: fseq.len(),
                    start_1based: s0 + 1,
                    end_1based: end_1,
                    left_end: DigestEnd {
                        enzyme_name: left_ev.enzyme_name.clone(),
                        overhang_type: left_ev.overhang_type,
                        overhang_5to3: left_ev.overhang_seq.clone(),
                    },
                    right_end: DigestEnd {
                        enzyme_name: right_ev.enzyme_name.clone(),
                        overhang_type: right_ev.overhang_type,
                        overhang_5to3: right_ev.overhang_seq.clone(),
                    },
                    gc_percent: gc_percent(&fseq),
                    sequence: fseq,
                    features: remapped,
                });
            }
        }
        Topology::Linear => {
            let mut boundaries: Vec<(usize, DigestEnd)> = Vec::new();
            boundaries.push((
                0,
                DigestEnd {
                    enzyme_name: "5' End".to_string(),
                    overhang_type: OverhangType::Blunt,
                    overhang_5to3: String::new(),
                },
            ));
            for ev in &cut_events {
                if ev.cut_top0 > 0 && ev.cut_top0 < n {
                    boundaries.push((
                        ev.cut_top0,
                        DigestEnd {
                            enzyme_name: ev.enzyme_name.clone(),
                            overhang_type: ev.overhang_type,
                            overhang_5to3: ev.overhang_seq.clone(),
                        },
                    ));
                }
            }
            boundaries.push((
                n,
                DigestEnd {
                    enzyme_name: "3' End".to_string(),
                    overhang_type: OverhangType::Blunt,
                    overhang_5to3: String::new(),
                },
            ));
            for w in boundaries.windows(2) {
                let (s0, ref left_end) = w[0];
                let (e0, ref right_end) = w[1];
                if e0 <= s0 {
                    continue;
                }
                let flen = e0 - s0;
                let fseq = doc.sequence[s0..e0].to_string();
                let remapped = doc.remap_features_in_slice(s0, flen, 0, flen, false);
                fragments.push(DigestFragment {
                    index: fragments.len() + 1,
                    length: flen,
                    start_1based: s0 + 1,
                    end_1based: e0,
                    left_end: left_end.clone(),
                    right_end: right_end.clone(),
                    gc_percent: gc_percent(&fseq),
                    sequence: fseq,
                    features: remapped,
                });
            }
        }
    }

    // Sort fragments largest-to-smallest (standard gel reading order) and re-index
    fragments.sort_by(|a, b| b.length.cmp(&a.length));
    for (idx, f) in fragments.iter_mut().enumerate() {
        f.index = idx + 1;
    }

    let linearized = doc.topology == Topology::Circular && cut_events.len() == 1;
    DigestResult {
        source_name: doc.name.clone(),
        source_len: n,
        topology: doc.topology,
        enzyme_names,
        cut_events,
        fragments,
        linearized,
        uncut: false,
    }
}

/// Standard agarose DNA ladders for Simulated Digest Gel.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum GelLadder {
    OneKbPlus,
    OneKb,
    HundredBp,
}

impl Default for GelLadder {
    fn default() -> Self {
        Self::OneKbPlus
    }
}

impl GelLadder {
    pub fn label(&self) -> &'static str {
        match self {
            Self::OneKbPlus => "1 kb Plus (100–10,000 bp)",
            Self::OneKb => "1 kb (250–10,000 bp)",
            Self::HundredBp => "100 bp (100–1,500 bp)",
        }
    }

    /// Returns `(band_bp, is_bright_reference_band)`.
    pub fn bands(&self) -> &'static [(usize, bool)] {
        match self {
            Self::OneKbPlus => &[
                (10000, false),
                (8000, false),
                (6000, false),
                (5000, false),
                (4000, false),
                (3000, true),
                (2000, false),
                (1500, false),
                (1000, true),
                (750, false),
                (500, true),
                (300, false),
                (200, false),
                (100, false),
            ],
            Self::OneKb => &[
                (10000, false),
                (8000, false),
                (6000, false),
                (5000, false),
                (4000, false),
                (3000, true),
                (2500, false),
                (2000, false),
                (1500, false),
                (1000, true),
                (750, false),
                (500, false),
                (250, false),
            ],
            Self::HundredBp => &[
                (1500, false),
                (1200, false),
                (1000, true),
                (900, false),
                (800, false),
                (700, false),
                (600, false),
                (500, true),
                (400, false),
                (300, false),
                (200, false),
                (100, false),
            ],
        }
    }
}

/// Compute normalized vertical migration fraction `y_frac in [0.06, 0.94]` (0 = well top, 1 = gel bottom)
/// using a Ferguson-inspired log-linear mobility curve modulated by agarose percentage (0.7%..2.5%).
pub fn gel_relative_migration(bp: usize, agarose_pct: f32) -> f32 {
    let bp_clamped = (bp.max(50) as f32).clamp(50.0, 25000.0);
    let gel = agarose_pct.clamp(0.6, 2.5);
    let log_bp = bp_clamped.log10();
    // Higher agarose % retards large fragments more strongly (steeper slope)
    let log_min = 1.85_f32; // ~70 bp
    let log_max = (4.35 - (gel - 1.0) * 0.25).clamp(3.6, 4.45);
    let norm = ((log_max - log_bp) / (log_max - log_min)).clamp(0.0, 1.0);
    // Slight sigmoidal compression near extreme ends for realistic gel spacing
    let curved = norm.powf(0.92 + (gel - 1.0) * 0.12);
    0.07 + curved * 0.85
}

/// Export a multi-lane Simulated Agarose Digest Gel as a crisp dark-UV SVG image.
pub fn export_gel_svg(
    lanes: &[(String, Vec<usize>)],
    ladder: GelLadder,
    agarose_pct: f32,
) -> String {
    let lane_w = 84.0_f32;
    let left_pad = 72.0_f32;
    let right_pad = 36.0_f32;
    let total_lanes = lanes.len() + 1;
    let w = (left_pad + total_lanes as f32 * lane_w + right_pad).max(380.0);
    let h = 480.0_f32;
    let gel_top = 56.0_f32;
    let gel_h = h - gel_top - 36.0;

    let mut svg = String::new();
    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.0}\" height=\"{:.0}\" viewBox=\"0 0 {:.0} {:.0}\">\n",
        w, h, w, h
    ));
    svg.push_str("<rect width=\"100%\" height=\"100%\" fill=\"#0b1120\"/>\n");
    svg.push_str(&format!(
        "<text x=\"16\" y=\"24\" font-family=\"sans-serif\" font-size=\"13\" font-weight=\"700\" fill=\"#e2e8f0\">Simulated Agarose Gel ({:.1}% TAE | {})</text>\n",
        agarose_pct,
        ladder.label()
    ));

    // Lane 0: DNA Ladder
    let lx0 = left_pad + lane_w * 0.5;
    svg.push_str(&format!(
        "<text x=\"{:.1}\" y=\"46\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#94a3b8\" text-anchor=\"middle\">Ladder</text>\n",
        lx0
    ));
    svg.push_str(&format!(
        "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"44\" height=\"6\" rx=\"1\" fill=\"#1e293b\" stroke=\"#475569\"/>\n",
        lx0 - 22.0,
        gel_top
    ));
    for &(bp, bright) in ladder.bands() {
        let y = gel_top + gel_relative_migration(bp, agarose_pct) * gel_h;
        let thick = if bright { 3.6 } else { 2.2 };
        let fill = if bright { "#fde047" } else { "#cbd5e1" };
        svg.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"44\" height=\"{:.1}\" rx=\"1\" fill=\"{}\" opacity=\"{:.2}\"/>\n",
            lx0 - 22.0,
            y - thick * 0.5,
            thick,
            fill,
            if bright { 0.95 } else { 0.72 }
        ));
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"9.5\" fill=\"#94a3b8\" text-anchor=\"end\">{}</text>\n",
            lx0 - 28.0,
            y + 3.0,
            bp
        ));
    }

    // Sample lanes
    for (idx, (title, bands)) in lanes.iter().enumerate() {
        let cx = left_pad + (idx as f32 + 1.5) * lane_w;
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"46\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#e2e8f0\" text-anchor=\"middle\">{}</text>\n",
            cx,
            title.replace('&', "&amp;").replace('<', "&lt;")
        ));
        svg.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"46\" height=\"6\" rx=\"1\" fill=\"#1e293b\" stroke=\"#475569\"/>\n",
            cx - 23.0,
            gel_top
        ));
        let max_bp = bands.iter().copied().max().unwrap_or(1000).max(1) as f32;
        for &bp in bands {
            let y = gel_top + gel_relative_migration(bp, agarose_pct) * gel_h;
            let mass_rel = ((bp as f32) / max_bp).sqrt().clamp(0.35, 1.0);
            let thick = 2.0 + mass_rel * 2.4;
            svg.push_str(&format!(
                "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"46\" height=\"{:.1}\" rx=\"1.5\" fill=\"#38bdf8\" opacity=\"{:.2}\"/>\n",
                cx - 23.0,
                y - thick * 0.5,
                thick,
                0.45 + mass_rel * 0.55
            ));
        }
    }

    svg.push_str("</svg>\n");
    svg
}

// ===========================================================================
// 2. Sticky-End / Isocaudomer / Blunt Ligation Simulator
// ===========================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LigationProduct {
    pub label: String,
    pub orientation: String,
    pub left_junction: String,
    pub right_junction: String,
    pub has_isocaudomer_scar: bool,
    pub plasmid: PlasmidDoc,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LigationResult {
    pub products: Vec<LigationProduct>,
    pub warnings: Vec<String>,
    pub directional: bool,
}

/// Check whether two restriction ends can ligate (blunt-to-blunt, or matching 5'/3' overhangs).
pub fn ends_are_compatible(a: &DigestEnd, b: &DigestEnd) -> bool {
    if a.overhang_type == OverhangType::Blunt && b.overhang_type == OverhangType::Blunt {
        return true;
    }
    if a.overhang_type != b.overhang_type {
        return false;
    }
    if a.overhang_5to3.is_empty() || b.overhang_5to3.is_empty() {
        return false;
    }
    a.overhang_5to3.eq_ignore_ascii_case(&b.overhang_5to3)
}

/// Simulate circular ligation between a digested vector backbone fragment and a digested insert fragment.
/// Enumerates forward and reverse insert orientations, flags self-ligation and isocaudomer scars,
/// and remaps all features from both vector and insert onto each recombinant `PlasmidDoc`.
pub fn simulate_ligation(
    vector_frag: &DigestFragment,
    insert_frag: &DigestFragment,
    product_name: &str,
) -> Result<LigationResult, String> {
    let mut products = Vec::new();
    let mut warnings = Vec::new();

    if vector_frag.sequence.is_empty() || insert_frag.sequence.is_empty() {
        return Err("Vector and insert fragments must be non-empty.".to_string());
    }

    // Check vector self-ligation risk
    if ends_are_compatible(&vector_frag.left_end, &vector_frag.right_end) {
        warnings.push(format!(
            "Vector ends ({} / {}) are self-compatible — alkaline phosphatase (CIP/rSAP) treatment recommended to prevent self-ligation.",
            vector_frag.left_end.enzyme_name, vector_frag.right_end.enzyme_name
        ));
    }

    // 1. Forward insert orientation: vector.right -> insert.left AND insert.right -> vector.left
    let fwd_ok = ends_are_compatible(&vector_frag.right_end, &insert_frag.left_end)
        && ends_are_compatible(&insert_frag.right_end, &vector_frag.left_end);
    if fwd_ok {
        let total_len = vector_frag.sequence.len() + insert_frag.sequence.len();
        let combined_seq = format!("{}{}", vector_frag.sequence, insert_frag.sequence);
        let mut pdoc = PlasmidDoc::new(
            format!("{}_Fwd", product_name),
            combined_seq,
            Topology::Circular,
        );
        pdoc.description = format!(
            "Ligation recombinant (Forward): vector {} bp + insert {} bp",
            vector_frag.length, insert_frag.length
        );
        let mut feats = Vec::new();
        for f in &vector_frag.features {
            feats.push(f.clone());
        }
        let ins_offset = vector_frag.sequence.len();
        for f in &insert_frag.features {
            let mut cf = f.clone();
            cf.start_1based = ((ins_offset + f.start_1based.saturating_sub(1)) % total_len) + 1;
            cf.end_1based = ((ins_offset + f.end_1based.saturating_sub(1)) % total_len) + 1;
            feats.push(cf);
        }
        for (idx, f) in feats.iter_mut().enumerate() {
            f.id = format!("feat_{}", idx + 1);
        }
        pdoc.features = feats;
        pdoc.sort_features();

        let scar = !vector_frag
            .right_end
            .enzyme_name
            .eq_ignore_ascii_case(&insert_frag.left_end.enzyme_name)
            || !insert_frag
                .right_end
                .enzyme_name
                .eq_ignore_ascii_case(&vector_frag.left_end.enzyme_name);
        products.push(LigationProduct {
            label: format!("Forward Orientation ({} bp)", total_len),
            orientation: "Forward".to_string(),
            left_junction: format!(
                "{} + {} ({})",
                vector_frag.right_end.enzyme_name,
                insert_frag.left_end.enzyme_name,
                vector_frag.right_end.overhang_5to3
            ),
            right_junction: format!(
                "{} + {} ({})",
                insert_frag.right_end.enzyme_name,
                vector_frag.left_end.enzyme_name,
                vector_frag.left_end.overhang_5to3
            ),
            has_isocaudomer_scar: scar && vector_frag.right_end.overhang_type != OverhangType::Blunt,
            plasmid: pdoc,
        });
    }

    // 2. Reverse-complement insert orientation:
    // Flipping insert swaps its left/right ends and complements palindromic/non-palindromic overhangs
    let flipped_left = DigestEnd {
        enzyme_name: insert_frag.right_end.enzyme_name.clone(),
        overhang_type: insert_frag.right_end.overhang_type,
        overhang_5to3: reverse_complement(&insert_frag.right_end.overhang_5to3),
    };
    let flipped_right = DigestEnd {
        enzyme_name: insert_frag.left_end.enzyme_name.clone(),
        overhang_type: insert_frag.left_end.overhang_type,
        overhang_5to3: reverse_complement(&insert_frag.left_end.overhang_5to3),
    };
    let rev_ok = ends_are_compatible(&vector_frag.right_end, &flipped_left)
        && ends_are_compatible(&flipped_right, &vector_frag.left_end);
    if rev_ok {
        let rc_ins = reverse_complement(&insert_frag.sequence);
        let total_len = vector_frag.sequence.len() + rc_ins.len();
        let combined_seq = format!("{}{}", vector_frag.sequence, rc_ins);
        let mut pdoc = PlasmidDoc::new(
            format!("{}_Rev", product_name),
            combined_seq,
            Topology::Circular,
        );
        pdoc.description = format!(
            "Ligation recombinant (Reverse): vector {} bp + RC(insert) {} bp",
            vector_frag.length, insert_frag.length
        );
        let mut feats = Vec::new();
        for f in &vector_frag.features {
            feats.push(f.clone());
        }
        let ins_offset = vector_frag.sequence.len();
        let ins_len = insert_frag.sequence.len();
        for f in &insert_frag.features {
            let mut cf = f.clone();
            let new_start = ins_len.saturating_sub(f.end_1based) + 1;
            let new_end = ins_len.saturating_sub(f.start_1based) + 1;
            cf.start_1based = ((ins_offset + new_start - 1) % total_len) + 1;
            cf.end_1based = ((ins_offset + new_end - 1) % total_len) + 1;
            cf.strand = match f.strand {
                FeatureStrand::Forward => FeatureStrand::Reverse,
                FeatureStrand::Reverse => FeatureStrand::Forward,
                FeatureStrand::None => FeatureStrand::None,
            };
            feats.push(cf);
        }
        for (idx, f) in feats.iter_mut().enumerate() {
            f.id = format!("feat_{}", idx + 1);
        }
        pdoc.features = feats;
        pdoc.sort_features();

        let scar = !vector_frag
            .right_end
            .enzyme_name
            .eq_ignore_ascii_case(&flipped_left.enzyme_name)
            || !flipped_right
                .enzyme_name
                .eq_ignore_ascii_case(&vector_frag.left_end.enzyme_name);
        products.push(LigationProduct {
            label: format!("Reverse Orientation ({} bp)", total_len),
            orientation: "Reverse".to_string(),
            left_junction: format!(
                "{} + {} ({})",
                vector_frag.right_end.enzyme_name,
                flipped_left.enzyme_name,
                vector_frag.right_end.overhang_5to3
            ),
            right_junction: format!(
                "{} + {} ({})",
                flipped_right.enzyme_name,
                vector_frag.left_end.enzyme_name,
                vector_frag.left_end.overhang_5to3
            ),
            has_isocaudomer_scar: scar && vector_frag.right_end.overhang_type != OverhangType::Blunt,
            plasmid: pdoc,
        });
    }

    if products.is_empty() {
        return Err(format!(
            "Incompatible DNA ends: Vector ends ({}:{}, {}:{}) cannot ligate to Insert ends ({}:{}, {}:{}).",
            vector_frag.left_end.enzyme_name,
            vector_frag.left_end.overhang_5to3,
            vector_frag.right_end.enzyme_name,
            vector_frag.right_end.overhang_5to3,
            insert_frag.left_end.enzyme_name,
            insert_frag.left_end.overhang_5to3,
            insert_frag.right_end.enzyme_name,
            insert_frag.right_end.overhang_5to3,
        ));
    }

    let directional = products.len() == 1;
    if !directional {
        warnings.push(
            "Non-directional ligation: both Forward and Reverse insert orientations are compatible. Screen colonies by PCR or diagnostic digest.".to_string()
        );
    }

    Ok(LigationResult {
        products,
        warnings,
        directional,
    })
}

// ===========================================================================
// 3. Golden Gate Assembly (Type IIS) + Automatic Overhang Primer Designer
// ===========================================================================

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct TypeIisEnzyme {
    pub name: &'static str,
    pub recognition: &'static str,
    /// Bases downstream of 3' end of recognition site where top strand is cleaved.
    pub cut_top_offset: usize,
    /// Bases downstream of 3' end of recognition site where bottom strand is cleaved.
    pub cut_bottom_offset: usize,
}

impl TypeIisEnzyme {
    pub fn overhang_len(&self) -> usize {
        self.cut_bottom_offset.abs_diff(self.cut_top_offset)
    }
}

pub const TYPE_IIS_ENZYMES: &[TypeIisEnzyme] = &[
    TypeIisEnzyme {
        name: "BsaI",
        recognition: "GGTCTC",
        cut_top_offset: 1,
        cut_bottom_offset: 5,
    },
    TypeIisEnzyme {
        name: "BsmBI (Esp3I)",
        recognition: "CGTCTC",
        cut_top_offset: 1,
        cut_bottom_offset: 5,
    },
    TypeIisEnzyme {
        name: "BbsI (BpiI)",
        recognition: "GAAGAC",
        cut_top_offset: 2,
        cut_bottom_offset: 6,
    },
    TypeIisEnzyme {
        name: "SapI (LguI)",
        recognition: "GCTCTTC",
        cut_top_offset: 1,
        cut_bottom_offset: 4,
    },
    TypeIisEnzyme {
        name: "PaqCI (AarI)",
        recognition: "CACCTGC",
        cut_top_offset: 4,
        cut_bottom_offset: 8,
    },
];

pub fn lookup_type_iis(name: &str) -> TypeIisEnzyme {
    let q = name.trim().to_ascii_lowercase();
    for &e in TYPE_IIS_ENZYMES {
        if e.name.to_ascii_lowercase().starts_with(&q) || e.name.to_ascii_lowercase().contains(&q) {
            return e;
        }
    }
    TYPE_IIS_ENZYMES[0]
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GoldenGatePart {
    pub name: String,
    pub sequence: String,
    pub is_vector_backbone: bool,
    #[serde(default)]
    pub features: Vec<PlasmidFeature>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GoldenGateExcisedPart {
    pub name: String,
    pub left_overhang: String,
    pub right_overhang: String,
    /// Core sequence starting at the left overhang and ending just BEFORE the right overhang
    /// (so concatenating adjacent cores in a circle yields exact scarless assembly!).
    pub core_seq_without_right_ov: String,
    pub full_excised_len: usize,
    pub internal_site_positions: Vec<usize>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GoldenGatePrimerPair {
    pub part_name: String,
    pub enzyme_name: String,
    pub left_overhang: String,
    pub right_overhang: String,
    pub fwd_primer: String,
    pub rev_primer: String,
    pub fwd_binding_tm_c: f64,
    pub rev_binding_tm_c: f64,
    pub fwd_total_len: usize,
    pub rev_total_len: usize,
    pub amplicon_with_sites: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GoldenGateResult {
    pub enzyme_name: String,
    pub assembled_plasmid: PlasmidDoc,
    pub ordered_parts: Vec<GoldenGateExcisedPart>,
    pub junctions: Vec<String>,
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone)]
struct TypeIisCut {
    /// 0-based start of the 4-nt (or 3-nt) overhang on the top strand.
    ov_start0: usize,
    ov_seq: String,
    /// `true` if recognition site lies upstream (on forward strand, cutting downstream to the right);
    /// `false` if recognition site lies downstream (on reverse strand, cutting upstream to the left).
    fwd_site: bool,
    site_pos0: usize,
}

fn scan_type_iis_cuts(seq: &str, circular: bool, enz: TypeIisEnzyme) -> Vec<TypeIisCut> {
    let n = seq.len();
    let rlen = enz.recognition.len();
    let ov_len = enz.overhang_len();
    if n < rlen + enz.cut_bottom_offset + 1 {
        return Vec::new();
    }
    let buf = if circular {
        format!("{}{}", seq, seq)
    } else {
        seq.to_string()
    };
    let rc_rec = reverse_complement(enz.recognition);
    let max_start = if circular { n } else { n - rlen + 1 };
    let mut cuts = Vec::new();

    for i in 0..max_start {
        let win = &buf[i..i + rlen];
        if win == enz.recognition {
            let ov_s = i + rlen + enz.cut_top_offset;
            if circular || ov_s + ov_len <= n {
                let ov_seq = buf[ov_s..ov_s + ov_len].to_string();
                cuts.push(TypeIisCut {
                    ov_start0: ov_s % n,
                    ov_seq,
                    fwd_site: true,
                    site_pos0: i % n,
                });
            }
        }
        if win == rc_rec {
            // Reverse site cuts UPSTREAM of `i` by cut_top_offset..cut_bottom_offset
            let needed_back = enz.cut_bottom_offset;
            if circular {
                let ov_s_in_doubled = i + n - needed_back;
                let ov_seq = buf[ov_s_in_doubled..ov_s_in_doubled + ov_len].to_string();
                cuts.push(TypeIisCut {
                    ov_start0: ov_s_in_doubled % n,
                    ov_seq,
                    fwd_site: false,
                    site_pos0: i % n,
                });
            } else if i >= needed_back {
                let ov_s = i - needed_back;
                let ov_seq = buf[ov_s..ov_s + ov_len].to_string();
                cuts.push(TypeIisCut {
                    ov_start0: ov_s,
                    ov_seq,
                    fwd_site: false,
                    site_pos0: i,
                });
            }
        }
    }
    cuts.sort_by_key(|c| c.ov_start0);
    cuts
}

/// Simulate scarless Golden Gate Assembly across a Type IIS acceptor vector + 1..N inserts.
pub fn simulate_golden_gate(
    parts: &[GoldenGatePart],
    enz: TypeIisEnzyme,
    product_name: &str,
) -> Result<GoldenGateResult, String> {
    if parts.len() < 2 {
        return Err("Golden Gate assembly requires at least 2 parts (vector + >= 1 insert).".to_string());
    }
    let ov_len = enz.overhang_len();
    let mut warnings = Vec::new();
    let mut excised: Vec<(GoldenGateExcisedPart, Vec<PlasmidFeature>, usize, usize, String)> = Vec::new();

    for part in parts {
        let clean = sanitize_dna(&part.sequence);
        let n = clean.len();
        let cuts = scan_type_iis_cuts(&clean, part.is_vector_backbone, enz);
        if cuts.len() < 2 {
            return Err(format!(
                "Part '{}' has only {} {} recognition site(s); at least 2 inward/outward flanking sites are required.",
                part.name,
                cuts.len(),
                enz.name
            ));
        }

        // For inserts (linear): outer-most forward site (left) to outer-most reverse site (right)
        // For circular acceptor vector: keep the backbone segment OUTSIDE the dropout cassette
        // (from the forward-oriented site cutting rightwards into backbone left overhang, wrapping
        // around to the reverse-oriented site cutting leftwards into backbone right overhang).
        let (left_cut, right_cut, internal_sites) = if part.is_vector_backbone {
            let fwd_cut = cuts.iter().rev().find(|c| c.fwd_site);
            let rev_cut = cuts.iter().find(|c| !c.fwd_site);
            let (lc, rc) = match (fwd_cut, rev_cut) {
                (Some(f), Some(r)) => (f, r),
                _ => (&cuts[cuts.len() - 1], &cuts[0]),
            };
            // On circular vector, backbone goes from lc.ov_start0 wrapping around to rc.ov_start0 + ov_len
            let internals: Vec<usize> = cuts
                .iter()
                .filter(|c| c.site_pos0 != lc.site_pos0 && c.site_pos0 != rc.site_pos0)
                .map(|c| c.site_pos0 + 1)
                .collect();
            (lc, rc, internals)
        } else {
            let fwd_first = cuts.iter().find(|c| c.fwd_site).unwrap_or(&cuts[0]);
            let rev_last = cuts
                .iter()
                .rev()
                .find(|c| !c.fwd_site)
                .unwrap_or(&cuts[cuts.len() - 1]);
            let (lc, rc) = if fwd_first.ov_start0 < rev_last.ov_start0 {
                (fwd_first, rev_last)
            } else {
                (&cuts[0], &cuts[cuts.len() - 1])
            };
            let internals: Vec<usize> = cuts
                .iter()
                .filter(|c| {
                    c.site_pos0 != lc.site_pos0
                        && c.site_pos0 != rc.site_pos0
                        && c.ov_start0 > lc.ov_start0
                        && c.ov_start0 < rc.ov_start0
                })
                .map(|c| c.site_pos0 + 1)
                .collect();
            (lc, rc, internals)
        };

        if !internal_sites.is_empty() {
            warnings.push(format!(
                "Domestication warning: '{}' contains {} internal {} site(s) at bp {:?}. Introduce silent mutation(s) before wet-lab assembly.",
                part.name,
                internal_sites.len(),
                enz.name,
                internal_sites
            ));
        }

        let tmp_doc = PlasmidDoc::new(
            part.name.clone(),
            clean.clone(),
            if part.is_vector_backbone {
                Topology::Circular
            } else {
                Topology::Linear
            },
        );
        let core_len = if left_cut.ov_start0 < right_cut.ov_start0 {
            right_cut.ov_start0 - left_cut.ov_start0
        } else if part.is_vector_backbone {
            (n - left_cut.ov_start0) + right_cut.ov_start0
        } else {
            return Err(format!(
                "Could not orient {} cut sites on linear part '{}'.",
                enz.name, part.name
            ));
        };
        let core_seq = tmp_doc.slice_circular_0based(left_cut.ov_start0, right_cut.ov_start0);
        if left_cut.ov_seq == reverse_complement(&left_cut.ov_seq) {
            warnings.push(format!(
                "Palindromic overhang '{}' on '{}' may cause self-ligation / inverted multimers.",
                left_cut.ov_seq, part.name
            ));
        }

        let mut pdoc_with_feats = tmp_doc;
        pdoc_with_feats.features = part.features.clone();
        let remapped_local =
            pdoc_with_feats.remap_features_in_slice(left_cut.ov_start0, core_len, 0, core_len.max(1), false);

        excised.push((
            GoldenGateExcisedPart {
                name: part.name.clone(),
                left_overhang: left_cut.ov_seq.clone(),
                right_overhang: right_cut.ov_seq.clone(),
                core_seq_without_right_ov: core_seq,
                full_excised_len: core_len + ov_len,
                internal_site_positions: internal_sites,
            },
            remapped_local,
            left_cut.ov_start0,
            core_len,
            clean,
        ));
    }

    // Order excised parts into a closed overhang ring starting from index 0
    let mut used = vec![false; excised.len()];
    let mut chain: Vec<usize> = vec![0];
    used[0] = true;
    while chain.len() < excised.len() {
        let cur_right = &excised[*chain.last().unwrap()].0.right_overhang;
        let next = (0..excised.len())
            .find(|&i| !used[i] && excised[i].0.left_overhang == *cur_right);
        match next {
            Some(idx) => {
                used[idx] = true;
                chain.push(idx);
            }
            None => {
                return Err(format!(
                    "Golden Gate overhang chain broken after '{}' (right overhang '{}'): no remaining part starts with '{}'.",
                    excised[*chain.last().unwrap()].0.name,
                    cur_right,
                    cur_right
                ));
            }
        }
    }

    let first_left = &excised[chain[0]].0.left_overhang;
    let last_right = &excised[*chain.last().unwrap()].0.right_overhang;
    if first_left != last_right {
        return Err(format!(
            "Golden Gate circle does not close: last part '{}' ends with '{}', but first part '{}' starts with '{}'.",
            excised[*chain.last().unwrap()].0.name,
            last_right,
            excised[chain[0]].0.name,
            first_left
        ));
    }

    let mut assembled_seq = String::new();
    let mut ordered_parts = Vec::new();
    let mut junctions = Vec::new();
    let mut part_offsets = Vec::new();

    for &idx in &chain {
        let off = assembled_seq.len();
        part_offsets.push((idx, off));
        assembled_seq.push_str(&excised[idx].0.core_seq_without_right_ov);
        junctions.push(format!(
            "{} --[{}]-->",
            excised[idx].0.name, excised[idx].0.right_overhang
        ));
        ordered_parts.push(excised[idx].0.clone());
    }

    let total_len = assembled_seq.len();
    let mut pdoc = PlasmidDoc::new(product_name, assembled_seq, Topology::Circular);
    pdoc.description = format!(
        "Golden Gate ({}) scarless assembly of {} parts ({} bp)",
        enz.name,
        ordered_parts.len(),
        total_len
    );

    // Remap features and add part-span annotations if a part had no features
    let mut all_feats = Vec::new();
    for (idx, off) in part_offsets {
        let core_len = excised[idx].3;
        if excised[idx].1.is_empty() && core_len > 0 {
            let mut f = PlasmidFeature::new(
                format!("feat_{}", all_feats.len() + 1),
                excised[idx].0.name.clone(),
                FeatureKind::MiscFeature,
                off + 1,
                ((off + core_len - 1) % total_len) + 1,
                FeatureStrand::Forward,
            );
            f.note = format!(
                "Golden Gate part ({} overhangs: {} .. {})",
                enz.name, excised[idx].0.left_overhang, excised[idx].0.right_overhang
            );
            all_feats.push(f);
        } else {
            for f in &excised[idx].1 {
                let mut cf = f.clone();
                cf.start_1based = ((off + f.start_1based.saturating_sub(1)) % total_len) + 1;
                cf.end_1based = ((off + f.end_1based.saturating_sub(1)) % total_len) + 1;
                all_feats.push(cf);
            }
        }
    }
    for (i, f) in all_feats.iter_mut().enumerate() {
        f.id = format!("feat_{}", i + 1);
    }
    pdoc.features = all_feats;
    pdoc.sort_features();

    Ok(GoldenGateResult {
        enzyme_name: enz.name.to_string(),
        assembled_plasmid: pdoc,
        ordered_parts,
        junctions,
        warnings,
    })
}

/// Automatically design Golden Gate PCR primers for a raw insert sequence given desired
/// `left_overhang` and `right_overhang` (4 nt for BsaI/BsmBI/BbsI/PaqCI, 3 nt for SapI).
pub fn design_golden_gate_primers(
    part_name: &str,
    insert_seq: &str,
    enz: TypeIisEnzyme,
    left_overhang: &str,
    right_overhang: &str,
    target_tm_c: f64,
    prefs: &Preferences,
) -> Result<GoldenGatePrimerPair, String> {
    let clean = sanitize_dna(insert_seq);
    if clean.len() < 20 {
        return Err(format!("Insert '{}' must be at least 20 bp.", part_name));
    }
    let lo = sanitize_dna(left_overhang);
    let ro = sanitize_dna(right_overhang);
    let expected_ov = enz.overhang_len();
    if lo.len() != expected_ov || ro.len() != expected_ov {
        return Err(format!(
            "{} requires {}-nt overhangs (got '{}' and '{}').",
            enz.name, expected_ov, lo, ro
        ));
    }

    let fwd_bind = pick_annealing_core(&clean, target_tm_c, 18, 30, prefs);
    let rev_bind = pick_annealing_core(&reverse_complement(&clean), target_tm_c, 18, 30, prefs);

    let spacer = "A".repeat(enz.cut_top_offset);
    let clamp = "GCAT";
    let fwd_tail = format!("{}{}{}{}", clamp, enz.recognition, spacer, lo);
    let rev_tail = format!(
        "{}{}{}{}",
        clamp,
        enz.recognition,
        spacer,
        reverse_complement(&ro)
    );

    let fwd_primer = format!("{}{}", fwd_tail, fwd_bind);
    let rev_primer = format!("{}{}", rev_tail, rev_bind);
    let amplicon_with_sites = format!("{}{}{}", fwd_tail, clean, reverse_complement(&rev_tail));

    let fm = compute_live_metrics(&fwd_bind, prefs);
    let rm = compute_live_metrics(&rev_bind, prefs);

    Ok(GoldenGatePrimerPair {
        part_name: part_name.to_string(),
        enzyme_name: enz.name.to_string(),
        left_overhang: lo,
        right_overhang: ro,
        fwd_total_len: fwd_primer.len(),
        rev_total_len: rev_primer.len(),
        fwd_primer,
        rev_primer,
        fwd_binding_tm_c: fm.tm_santalucia.unwrap_or(fm.tm_breslauer),
        rev_binding_tm_c: rm.tm_santalucia.unwrap_or(rm.tm_breslauer),
        amplicon_with_sites,
    })
}

/// Built-in 3-part BsaI Golden Gate demonstration (Acceptor Vector + Promoter + EGFP CDS).
pub fn demo_golden_gate_parts() -> Vec<GoldenGatePart> {
    let demo = PlasmidDoc::demo_plasmid();
    // Create a clean BsaI-domesticated backbone fragment from the pUC ori + AmpR region (avoiding internal BsaI)
    let backbone_core = demo.sequence[1100..].replace("GGTCTC", "GGTCTG").replace("GAGACC", "CAGACC");
    // Circular acceptor vector with outward-facing BsaI sites flanking a short stuffer between CGCT and GGAG
    let vector_seq = format!(
        "GGAGTGAGACCCGATCGATCGATCGATCGGTCTCACGCT{}",
        backbone_core
    );
    let prom_insert = "GCATGGTCTCA\
        GGAG\
        TTTACACTTTATGCTTCCGGCTCGTATGTTGTGTGGAATTGTGAGCGGATAACAATTTCACACAGGAAACAGCT\
        AATG\
        TGAGACCATGC"
        .replace(' ', "");
    let cds_insert = "GCATGGTCTCA\
        AATG\
        ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTAA\
        CGCT\
        TGAGACCATGC"
        .replace(' ', "");

    vec![
        GoldenGatePart {
            name: "pGG_Acceptor".to_string(),
            sequence: vector_seq,
            is_vector_backbone: true,
            features: Vec::new(),
        },
        GoldenGatePart {
            name: "Part1_lacProm".to_string(),
            sequence: prom_insert,
            is_vector_backbone: false,
            features: Vec::new(),
        },
        GoldenGatePart {
            name: "Part2_EGFP_N".to_string(),
            sequence: cds_insert,
            is_vector_backbone: false,
            features: Vec::new(),
        },
    ]
}

// ===========================================================================
// 4. Gibson Assembly + Automatic Overlap Primer Designer
// ===========================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GibsonFragment {
    pub name: String,
    pub sequence: String,
    #[serde(default)]
    pub features: Vec<PlasmidFeature>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GibsonPrimerPair {
    pub fragment_name: String,
    pub fwd_name: String,
    pub fwd_tail_5p: String,
    pub fwd_anneal_3p: String,
    pub fwd_full: String,
    pub fwd_anneal_tm_c: f64,
    pub fwd_hairpin_dg: f64,
    pub rev_name: String,
    pub rev_tail_5p: String,
    pub rev_anneal_3p: String,
    pub rev_full: String,
    pub rev_anneal_tm_c: f64,
    pub rev_hairpin_dg: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GibsonJunction {
    pub from_fragment: String,
    pub to_fragment: String,
    pub overlap_seq: String,
    pub overlap_len: usize,
    pub overlap_tm_c: f64,
    pub overlap_gc_percent: f64,
    pub hairpin_dg: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GibsonResult {
    pub assembled_plasmid: PlasmidDoc,
    pub primers: Vec<GibsonPrimerPair>,
    pub junctions: Vec<GibsonJunction>,
    pub warnings: Vec<String>,
}

/// Design a multi-fragment circular or linear Gibson Assembly, automatically generating
/// overlap primers (5' homology tail + 3' template annealing core) for every fragment,
/// checking junction Tm and Zuker MFE secondary structure, and remapping features.
pub fn design_gibson_assembly(
    fragments: &[GibsonFragment],
    overlap_len: usize,
    target_anneal_tm_c: f64,
    circular: bool,
    product_name: &str,
    prefs: &Preferences,
) -> Result<GibsonResult, String> {
    if fragments.len() < 2 {
        return Err("Gibson Assembly requires at least 2 fragments.".to_string());
    }
    let ov = overlap_len.clamp(15, 45);
    let clean_frags: Vec<(String, String, Vec<PlasmidFeature>)> = fragments
        .iter()
        .map(|f| (f.name.clone(), sanitize_dna(&f.sequence), f.features.clone()))
        .collect();
    for (name, seq, _) in &clean_frags {
        if seq.len() < ov.max(24) {
            return Err(format!(
                "Fragment '{}' ({} bp) is shorter than the required minimum ({} bp).",
                name,
                seq.len(),
                ov.max(24)
            ));
        }
    }

    let k = clean_frags.len();
    let half_left = ov / 2;
    let half_right = ov - half_left;

    // Assemble seamless sequence and remap features
    let mut assembled_seq = String::new();
    let mut offsets = Vec::with_capacity(k);
    for (_, seq, _) in &clean_frags {
        offsets.push(assembled_seq.len());
        assembled_seq.push_str(seq);
    }
    let total_len = assembled_seq.len();

    let mut pdoc = PlasmidDoc::new(
        product_name,
        assembled_seq,
        if circular {
            Topology::Circular
        } else {
            Topology::Linear
        },
    );
    pdoc.description = format!(
        "Gibson Assembly ({} fragments, {} bp overlap, {})",
        k,
        ov,
        pdoc.topology.as_genbank_str()
    );

    let mut all_feats = Vec::new();
    for (idx, (name, seq, feats)) in clean_frags.iter().enumerate() {
        let off = offsets[idx];
        if feats.is_empty() {
            let mut f = PlasmidFeature::new(
                format!("feat_{}", all_feats.len() + 1),
                name.clone(),
                FeatureKind::MiscFeature,
                off + 1,
                off + seq.len(),
                FeatureStrand::Forward,
            );
            f.note = format!("Gibson fragment #{} ({} bp)", idx + 1, seq.len());
            all_feats.push(f);
        } else {
            for f in feats {
                let mut cf = f.clone();
                cf.start_1based = ((off + f.start_1based.saturating_sub(1)) % total_len) + 1;
                cf.end_1based = ((off + f.end_1based.saturating_sub(1)) % total_len) + 1;
                all_feats.push(cf);
            }
        }
    }
    for (i, f) in all_feats.iter_mut().enumerate() {
        f.id = format!("feat_{}", i + 1);
    }
    pdoc.features = all_feats;
    pdoc.sort_features();

    // Design Fwd/Rev overlap primers for each fragment and evaluate junctions
    let mut primers = Vec::with_capacity(k);
    let mut junctions = Vec::new();
    let mut warnings = Vec::new();

    for i in 0..k {
        let (ref name, ref seq, _) = clean_frags[i];
        let fwd_anneal = pick_annealing_core(seq, target_anneal_tm_c, 18, 30, prefs);
        let rev_anneal =
            pick_annealing_core(&reverse_complement(seq), target_anneal_tm_c, 18, 30, prefs);

        // Left junction tail (from end of previous fragment)
        let fwd_tail = if i > 0 || circular {
            let prev = &clean_frags[(i + k - 1) % k].1;
            prev[prev.len() - half_left..].to_string()
        } else {
            String::new()
        };

        // Right junction tail (reverse complement of start of next fragment)
        let rev_tail = if i + 1 < k || circular {
            let next = &clean_frags[(i + 1) % k].1;
            reverse_complement(&next[..half_right])
        } else {
            String::new()
        };

        let fwd_full = format!("{}{}", fwd_tail, fwd_anneal);
        let rev_full = format!("{}{}", rev_tail, rev_anneal);

        let fm = compute_live_metrics(&fwd_anneal, prefs);
        let rm = compute_live_metrics(&rev_anneal, prefs);
        let f_fold = fold_dna_mfe_zuker(&fwd_full);
        let r_fold = fold_dna_mfe_zuker(&rev_full);

        if f_fold.min_dg_kcal < -5.0 {
            warnings.push(format!(
                "Primer {}_Fwd has strong secondary structure (ΔG = {:.2} kcal/mol).",
                name, f_fold.min_dg_kcal
            ));
        }
        if r_fold.min_dg_kcal < -5.0 {
            warnings.push(format!(
                "Primer {}_Rev has strong secondary structure (ΔG = {:.2} kcal/mol).",
                name, r_fold.min_dg_kcal
            ));
        }

        primers.push(GibsonPrimerPair {
            fragment_name: name.clone(),
            fwd_name: format!("{}_Gibson_F", name),
            fwd_tail_5p: fwd_tail,
            fwd_anneal_3p: fwd_anneal,
            fwd_full,
            fwd_anneal_tm_c: fm.tm_santalucia.unwrap_or(fm.tm_breslauer),
            fwd_hairpin_dg: f_fold.min_dg_kcal,
            rev_name: format!("{}_Gibson_R", name),
            rev_tail_5p: rev_tail,
            rev_anneal_3p: rev_anneal,
            rev_full,
            rev_anneal_tm_c: rm.tm_santalucia.unwrap_or(rm.tm_breslauer),
            rev_hairpin_dg: r_fold.min_dg_kcal,
        });

        // Junction from fragment i -> next fragment
        if i + 1 < k || circular {
            let next_idx = (i + 1) % k;
            let next_seq = &clean_frags[next_idx].1;
            let ov_seq = format!("{}{}", &seq[seq.len() - half_left..], &next_seq[..half_right]);
            let om = compute_live_metrics(&ov_seq, prefs);
            let o_tm = om.tm_santalucia.unwrap_or(om.tm_breslauer);
            let o_fold = fold_dna_mfe_zuker(&ov_seq);
            if o_tm < 48.0 {
                warnings.push(format!(
                    "Junction {} -> {} overlap Tm is low ({:.1} °C); consider increasing overlap length to >= {} bp.",
                    name,
                    clean_frags[next_idx].0,
                    o_tm,
                    (ov + 6).min(40)
                ));
            }
            junctions.push(GibsonJunction {
                from_fragment: name.clone(),
                to_fragment: clean_frags[next_idx].0.clone(),
                overlap_len: ov_seq.len(),
                overlap_tm_c: o_tm,
                overlap_gc_percent: om.gc_percent,
                hairpin_dg: o_fold.min_dg_kcal,
                overlap_seq: ov_seq,
            });
        }
    }

    Ok(GibsonResult {
        assembled_plasmid: pdoc,
        primers,
        junctions,
        warnings,
    })
}

/// Simulate direct Gibson Assembly when input fragments ALREADY carry terminal homologies (>= `min_overlap` bp).
pub fn simulate_gibson_direct_overlaps(
    fragments: &[GibsonFragment],
    min_overlap: usize,
    circular: bool,
    product_name: &str,
    prefs: &Preferences,
) -> Result<GibsonResult, String> {
    if fragments.len() < 2 {
        return Err("Direct Gibson simulation requires at least 2 overlapping fragments.".to_string());
    }
    let min_ov = min_overlap.max(12);
    let clean_frags: Vec<(String, String)> = fragments
        .iter()
        .map(|f| (f.name.clone(), sanitize_dna(&f.sequence)))
        .collect();
    let k = clean_frags.len();

    let mut assembled = String::new();
    let mut junctions = Vec::new();
    let mut warnings = Vec::new();

    for i in 0..k {
        let (ref cur_name, ref cur_seq) = clean_frags[i];
        let trim_right = if i + 1 < k || circular {
            let (ref nxt_name, ref nxt_seq) = clean_frags[(i + 1) % k];
            let ov = find_terminal_overlap(cur_seq, nxt_seq, min_ov, 80).ok_or_else(|| {
                format!(
                    "No >= {} bp terminal overlap found between '{}' (3' end) and '{}' (5' end).",
                    min_ov, cur_name, nxt_name
                )
            })?;
            let ov_seq = cur_seq[cur_seq.len() - ov..].to_string();
            let om = compute_live_metrics(&ov_seq, prefs);
            let o_fold = fold_dna_mfe_zuker(&ov_seq);
            junctions.push(GibsonJunction {
                from_fragment: cur_name.clone(),
                to_fragment: nxt_name.clone(),
                overlap_len: ov,
                overlap_tm_c: om.tm_santalucia.unwrap_or(om.tm_breslauer),
                overlap_gc_percent: om.gc_percent,
                hairpin_dg: o_fold.min_dg_kcal,
                overlap_seq: ov_seq,
            });
            ov
        } else {
            0
        };
        assembled.push_str(&cur_seq[..cur_seq.len().saturating_sub(trim_right)]);
    }

    if assembled.is_empty() {
        return Err("Assembled Gibson sequence is empty.".to_string());
    }
    if junctions.iter().any(|j| j.overlap_tm_c < 48.0) {
        warnings.push("One or more terminal overlaps have Tm < 48 °C at 50 °C Gibson reaction temp.".to_string());
    }
    let mut pdoc = PlasmidDoc::new(
        product_name,
        assembled,
        if circular {
            Topology::Circular
        } else {
            Topology::Linear
        },
    );
    pdoc.description = format!("Direct Gibson overlap assembly of {} fragments", k);
    Ok(GibsonResult {
        assembled_plasmid: pdoc,
        primers: Vec::new(),
        junctions,
        warnings,
    })
}

fn find_terminal_overlap(left: &str, right: &str, min_ov: usize, max_ov: usize) -> Option<usize> {
    let hi = left.len().min(right.len()).min(max_ov);
    for len in (min_ov..=hi).rev() {
        if left[left.len() - len..] == right[..len] {
            return Some(len);
        }
    }
    None
}

pub fn demo_gibson_parts() -> Vec<GibsonFragment> {
    let demo = PlasmidDoc::demo_plasmid();
    let vec_backbone = demo.sequence[1020..].to_string();
    let egfp = demo.sequence[208..928].to_string();
    vec![
        GibsonFragment {
            name: "pUC_Backbone".to_string(),
            sequence: vec_backbone,
            features: Vec::new(),
        },
        GibsonFragment {
            name: "EGFP_Insert".to_string(),
            sequence: egfp,
            features: Vec::new(),
        },
    ]
}

// ===========================================================================
// 5. Gateway Cloning (BP & LR Recombination + Automatic attB Primer Design)
// ===========================================================================

pub const ATTB1_SEQ: &str = "ACAAGTTTGTACAAAAAAGCAGGCT";
pub const ATTB2_SEQ: &str = "ACCCAGCTTTCTTGTACAAAGTGGT";
pub const ATT_CORE1: &str = "TTTGTACAAAAAAGC";
pub const ATT_CORE2: &str = "GCTTTCTTGTACAAA";
pub const ATTP1_FULL: &str = "AAATAATGATTTTATTTTGACTGATAGTGACCTGTTCGTTGCAACAAATTGATGAGCAATGCTTTTTTATAATGCCAACTTTGTACAAAAAAGCTGAACGAGAAACGTAAAATGATATAAATATCAATATATTAAATTAGATTTTGCATAAAAAACAGACTACATAATACTGTAAAACACAACATATCCAGTCACTATG";
pub const ATTP2_FULL: &str = "CATAGTGACTGGATATGTTGTGTTTTACAGTATTATGTAGTCTGTTTTTTATGCAAAATCTAATTTAATATATTGATATTTATATCATTTTACGTTTCTCGTTCAGCTTTCTTGTACAAAGTTGGCATTATAAAAAAGCATTGCTCATCAATTTGTTGCAACGAACAGGTCACTATCAGTCAAAATAAAATCATTATTT";
pub const ATTL1_FULL: &str = "AAATAATGATTTTATTTTGACTGATAGTGACCTGTTCGTTGCAACAAATTGATGAGCAATGCTTTTTTATAATGCCAACTTTGTACAAAAAAGCAGGCT";
pub const ATTL2_FULL: &str = "ACCCAGCTTTCTTGTACAAAGTTGGCATTATAAAAAAGCATTGCTCATCAATTTGTTGCAACGAACAGGTCACTATCAGTCAAAATAAAATCATTATTT";
pub const ATTR1_FULL: &str = "ACAAGTTTGTACAAAAAAGCTGAACGAGAAACGTAAAATGATATAAATATCAATATATTAAATTAGATTTTGCATAAAAAACAGACTACATAATACTGTAAAACACAACATATCCAGTCACTATG";
pub const ATTR2_FULL: &str = "CATAGTGACTGGATATGTTGTGTTTTACAGTATTATGTAGTCTGTTTTTTATGCAAAATCTAATTTAATATATTGATATTTATATCATTTTACGTTTCTCGTTCAGCTTTCTTGTACAAAGTGGT";

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum GatewayReactionKind {
    Bp,
    Lr,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GatewayAttBPrimers {
    pub insert_name: String,
    pub fwd_attb1_primer: String,
    pub rev_attb2_primer: String,
    pub fwd_anneal_tm_c: f64,
    pub rev_anneal_tm_c: f64,
    pub attb_flanked_pcr_product: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GatewayResult {
    pub reaction: GatewayReactionKind,
    pub product_plasmid: PlasmidDoc,
    pub byproduct_plasmid: PlasmidDoc,
    pub recombination_summary: String,
    pub warnings: Vec<String>,
}

/// Design canonical Gateway `attB1` (Fwd) and `attB2` (Rev) tailed PCR primers for any insert/CDS.
pub fn design_gateway_attb_primers(
    insert_name: &str,
    insert_seq: &str,
    add_kozak: bool,
    target_tm_c: f64,
    prefs: &Preferences,
) -> Result<GatewayAttBPrimers, String> {
    let clean = sanitize_dna(insert_seq);
    if clean.len() < 18 {
        return Err("Insert sequence must be at least 18 bp.".to_string());
    }
    let fwd_bind = pick_annealing_core(&clean, target_tm_c, 18, 28, prefs);
    let rev_bind = pick_annealing_core(&reverse_complement(&clean), target_tm_c, 18, 28, prefs);

    let kozak = if add_kozak { "CCACC" } else { "" };
    let fwd_tail = format!("GGGG{}{}", ATTB1_SEQ, kozak);
    // Downstream attB2 on top strand is ATTB2_SEQ, so Rev primer carries RC(GGGG + RC... = GGGG + RC(ATTB2_SEQ))
    let rev_tail = format!("GGGG{}", reverse_complement(ATTB2_SEQ));

    let fwd_attb1_primer = format!("{}{}", fwd_tail, fwd_bind);
    let rev_attb2_primer = format!("{}{}", rev_tail, rev_bind);
    let attb_flanked_pcr_product =
        format!("{}{}{}", fwd_tail, clean, reverse_complement(&rev_tail));

    let fm = compute_live_metrics(&fwd_bind, prefs);
    let rm = compute_live_metrics(&rev_bind, prefs);

    Ok(GatewayAttBPrimers {
        insert_name: insert_name.to_string(),
        fwd_attb1_primer,
        rev_attb2_primer,
        fwd_anneal_tm_c: fm.tm_santalucia.unwrap_or(fm.tm_breslauer),
        rev_anneal_tm_c: rm.tm_santalucia.unwrap_or(rm.tm_breslauer),
        attb_flanked_pcr_product,
    })
}

/// Simulate a Gateway **BP Clonase** recombination (`attB1-Insert-attB2` × `pDONR (attP1-ccdB-attP2)`
/// → `pENTR (attL1-Insert-attL2)` + `attR1-ccdB-attR2` byproduct) at the exact 15-bp crossover cores.
pub fn simulate_gateway_bp(
    attb_insert_seq: &str,
    donor_vector: &PlasmidDoc,
    entry_name: &str,
) -> Result<GatewayResult, String> {
    let ins = sanitize_dna(attb_insert_seq);
    let don = sanitize_dna(&donor_vector.sequence);

    let (b1_pos, b2_pos) = locate_gateway_pair(&ins, ATTB1_SEQ, ATTB2_SEQ, ATT_CORE1, ATT_CORE2)
        .ok_or_else(|| {
            "Insert must contain both attB1 and attB2 sites (or use Auto-Design attB Primers first)."
                .to_string()
        })?;
    let (p1_pos, p2_pos) = locate_gateway_pair(&don, ATTP1_FULL, ATTP2_FULL, ATT_CORE1, ATT_CORE2)
        .ok_or_else(|| {
            format!(
                "Donor vector '{}' must contain both attP1 and attP2 recombination sites.",
                donor_vector.name
            )
        })?;

    recombine_gateway_cores(
        GatewayReactionKind::Bp,
        &ins,
        b1_pos,
        b2_pos,
        donor_vector,
        p1_pos,
        p2_pos,
        entry_name,
        "attL1",
        "attL2",
        "attR1",
        "attR2",
    )
}

/// Simulate a Gateway **LR Clonase** recombination (`pENTR (attL1-Insert-attL2)` × `pDEST (attR1-ccdB-attR2)`
/// → `Expression Clone (attB1-Insert-attB2)` + `attP1-ccdB-attP2` byproduct) at exact 15-bp cores.
pub fn simulate_gateway_lr(
    entry_clone: &PlasmidDoc,
    dest_vector: &PlasmidDoc,
    expr_name: &str,
) -> Result<GatewayResult, String> {
    let ent = sanitize_dna(&entry_clone.sequence);
    let dst = sanitize_dna(&dest_vector.sequence);

    let (l1_pos, l2_pos) = locate_gateway_pair(&ent, ATTL1_FULL, ATTL2_FULL, ATT_CORE1, ATT_CORE2)
        .ok_or_else(|| {
            format!(
                "Entry clone '{}' must contain both attL1 and attL2 sites.",
                entry_clone.name
            )
        })?;
    let (r1_pos, r2_pos) = locate_gateway_pair(&dst, ATTR1_FULL, ATTR2_FULL, ATT_CORE1, ATT_CORE2)
        .ok_or_else(|| {
            format!(
                "Destination vector '{}' must contain both attR1 and attR2 sites.",
                dest_vector.name
            )
        })?;

    recombine_gateway_cores(
        GatewayReactionKind::Lr,
        &ent,
        l1_pos,
        l2_pos,
        dest_vector,
        r1_pos,
        r2_pos,
        expr_name,
        "attB1",
        "attB2",
        "attP1",
        "attP2",
    )
}

/// Locate 0-based start coordinates of the 15-bp crossover core #1 and core #2 on `seq`.
fn locate_gateway_pair(
    seq: &str,
    full1: &str,
    full2: &str,
    core1: &str,
    core2: &str,
) -> Option<(usize, usize)> {
    let c1 = seq
        .find(full1)
        .and_then(|p| full1.find(core1).map(|rel| p + rel))
        .or_else(|| seq.find(core1))?;
    let c2 = seq
        .find(full2)
        .and_then(|p| full2.find(core2).map(|rel| p + rel))
        .or_else(|| seq.find(core2))?;
    if c1 != c2 {
        Some((c1, c2))
    } else {
        None
    }
}

#[allow(clippy::too_many_arguments)]
fn recombine_gateway_cores(
    reaction: GatewayReactionKind,
    insert_source: &str,
    ins_c1: usize,
    ins_c2: usize,
    acceptor: &PlasmidDoc,
    acc_c1: usize,
    acc_c2: usize,
    product_name: &str,
    prod_site1: &str,
    prod_site2: &str,
    byp_site1: &str,
    byp_site2: &str,
) -> Result<GatewayResult, String> {
    let n_acc = acceptor.len();
    let n_ins = insert_source.len();
    let core1_len = ATT_CORE1.len();
    let core2_len = ATT_CORE2.len();

    // Extract insert payload from start of core1 through end of core2
    let insert_payload = if ins_c1 < ins_c2 {
        insert_source[ins_c1..ins_c2 + core2_len].to_string()
    } else {
        format!(
            "{}{}",
            &insert_source[ins_c1..],
            &insert_source[..ins_c2 + core2_len]
        )
    };

    // Acceptor backbone outside the dropout cassette (from end of acc_c2 wrapping around to start of acc_c1)
    let backbone_start0 = (acc_c2 + core2_len) % n_acc;
    let backbone_len = if acc_c1 >= backbone_start0 {
        acc_c1 - backbone_start0
    } else {
        (n_acc - backbone_start0) + acc_c1
    };
    let acceptor_backbone = acceptor.slice_circular_0based(backbone_start0, acc_c1);

    // Acceptor dropout cassette (between acc_c1 and acc_c2 + core2_len)
    let dropout_end0 = (acc_c2 + core2_len) % n_acc;
    let acceptor_dropout = acceptor.slice_circular_0based(acc_c1, dropout_end0);

    // Build recombinant product: acceptor_backbone + insert_payload
    let prod_seq = format!("{}{}", acceptor_backbone, insert_payload);
    let prod_len = prod_seq.len();
    let mut prod_doc = PlasmidDoc::new(product_name, prod_seq, Topology::Circular);
    prod_doc.description = format!(
        "Gateway {:?} recombinant ({} + {} -> {}, {} bp)",
        reaction, acceptor.name, prod_site1, prod_site2, prod_len
    );

    let mut prod_feats =
        acceptor.remap_features_in_slice(backbone_start0, backbone_len, 0, prod_len, false);
    // Annotate newly formed att sites and insert payload
    let ins_start_1 = backbone_len + 1;
    let ins_end_1 = backbone_len + insert_payload.len();
    prod_feats.push(PlasmidFeature::new(
        "att_1",
        prod_site1,
        FeatureKind::AttSite,
        ins_start_1,
        (ins_start_1 + core1_len - 1).min(prod_len),
        FeatureStrand::Forward,
    ));
    if insert_payload.len() > core1_len + core2_len {
        let mut cf = PlasmidFeature::new(
            "gw_ins",
            "Gateway Insert",
            FeatureKind::Cds,
            ins_start_1 + core1_len,
            ins_end_1 - core2_len,
            FeatureStrand::Forward,
        );
        cf.note = format!(
            "Recombined via Gateway {:?} ({} bp)",
            reaction,
            insert_payload.len() - core1_len - core2_len
        );
        prod_feats.push(cf);
    }
    prod_feats.push(PlasmidFeature::new(
        "att_2",
        prod_site2,
        FeatureKind::AttSite,
        ins_end_1 - core2_len + 1,
        ins_end_1,
        FeatureStrand::Forward,
    ));
    for (i, f) in prod_feats.iter_mut().enumerate() {
        f.id = format!("feat_{}", i + 1);
    }
    prod_doc.features = prod_feats;
    prod_doc.sort_features();

    // Build byproduct molecule (ccdB dropout + flanking insert ends)
    let ins_flank = if ins_c1 < ins_c2 {
        format!("{}{}", &insert_source[ins_c2 + core2_len..], &insert_source[..ins_c1])
    } else {
        insert_source[ins_c2 + core2_len..ins_c1].to_string()
    };
    let byp_seq = format!("{}{}", ins_flank, acceptor_dropout);
    let byp_topo = if reaction == GatewayReactionKind::Lr {
        Topology::Circular
    } else {
        Topology::Linear
    };
    let mut byp_doc = PlasmidDoc::new(
        format!("{}_Byproduct", product_name),
        byp_seq,
        byp_topo,
    );
    byp_doc.description = format!(
        "Gateway {:?} byproduct carrying {}/{} (ccdB counter-selection cassette)",
        reaction, byp_site1, byp_site2
    );

    let summary = format!(
        "Gateway {:?} succeeded: recombined {} bp insert into '{}' -> '{}' ({} bp, {} + {}; byproduct {} bp with {}/{}).",
        reaction,
        n_ins.min(insert_payload.len()),
        acceptor.name,
        prod_doc.name,
        prod_len,
        prod_site1,
        prod_site2,
        byp_doc.len(),
        byp_site1,
        byp_site2
    );

    Ok(GatewayResult {
        reaction,
        product_plasmid: prod_doc,
        byproduct_plasmid: byp_doc,
        recombination_summary: summary,
        warnings: Vec::new(),
    })
}

/// Built-in canonical `pDONR221-demo` donor vector with `attP1 - ccdB/CmR stuffer - attP2` + KanR + pUC ori.
pub fn demo_gateway_pdonr() -> PlasmidDoc {
    let demo = PlasmidDoc::demo_plasmid();
    let backbone = &demo.sequence[1100..];
    let ccdb_stuffer = "ATGAGTTTCGCCACGAAGAAACTGAAAGACGTGCTGGGCCTGGAAATCAGCCTGACCCCGGAAATTGAAGCCCTGCTGGAAAGCTAA";
    let seq = format!("{}{}{}{}", ATTP1_FULL, ccdb_stuffer, ATTP2_FULL, backbone);
    let mut doc = PlasmidDoc::new("pDONR221_Demo", seq, Topology::Circular);
    doc.description = "Canonical Gateway Donor vector template (attP1 - ccdB - attP2)".to_string();
    let p1_end = ATTP1_FULL.len();
    let stuf_end = p1_end + ccdb_stuffer.len();
    let p2_end = stuf_end + ATTP2_FULL.len();
    doc.features = vec![
        PlasmidFeature::new("feat_1", "attP1", FeatureKind::AttSite, 1, p1_end, FeatureStrand::Forward),
        PlasmidFeature::new("feat_2", "ccdB cassette", FeatureKind::MiscFeature, p1_end + 1, stuf_end, FeatureStrand::Forward),
        PlasmidFeature::new("feat_3", "attP2", FeatureKind::AttSite, stuf_end + 1, p2_end, FeatureStrand::Forward),
    ];
    doc
}

/// Built-in canonical `pDEST-Expr-demo` destination vector with T7 promoter + `attR1 - ccdB - attR2` + T7 terminator.
pub fn demo_gateway_pdest() -> PlasmidDoc {
    let demo = PlasmidDoc::demo_plasmid();
    let backbone = &demo.sequence[1100..];
    let t7_prom = "TAATACGACTCACTATAGGGAGACCACAACGGTTTCCCTCTAGAAATAATTTTGTTTAACTTTAAGAAGGAGATATACATATG";
    let ccdb_stuffer = "ATGAGTTTCGCCACGAAGAAACTGAAAGACGTGCTGGGCCTGGAAATCAGCCTGACCCCGGAAATTGAAGCCCTGCTGGAAAGCTAA";
    let t7_term = "TAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG";
    let seq = format!(
        "{}{}{}{}{}{}",
        t7_prom, ATTR1_FULL, ccdb_stuffer, ATTR2_FULL, t7_term, backbone
    );
    let mut doc = PlasmidDoc::new("pDEST_T7_Demo", seq, Topology::Circular);
    doc.description = "Canonical Gateway Destination vector template (T7 - attR1 - ccdB - attR2 - T7 term)".to_string();
    let p_end = t7_prom.len();
    let r1_end = p_end + ATTR1_FULL.len();
    let stuf_end = r1_end + ccdb_stuffer.len();
    let r2_end = stuf_end + ATTR2_FULL.len();
    let t_end = r2_end + t7_term.len();
    doc.features = vec![
        PlasmidFeature::new("feat_1", "T7 promoter", FeatureKind::Promoter, 1, p_end, FeatureStrand::Forward),
        PlasmidFeature::new("feat_2", "attR1", FeatureKind::AttSite, p_end + 1, r1_end, FeatureStrand::Forward),
        PlasmidFeature::new("feat_3", "ccdB cassette", FeatureKind::MiscFeature, r1_end + 1, stuf_end, FeatureStrand::Forward),
        PlasmidFeature::new("feat_4", "attR2", FeatureKind::AttSite, stuf_end + 1, r2_end, FeatureStrand::Forward),
        PlasmidFeature::new("feat_5", "T7 terminator", FeatureKind::Terminator, r2_end + 1, t_end, FeatureStrand::Forward),
    ];
    doc
}

pub fn demo_gateway_insert() -> String {
    let demo = PlasmidDoc::demo_plasmid();
    demo.sequence[208..928].to_string()
}

// ===========================================================================
// Shared Primer Annealing-Core Picker (SantaLucia / Breslauer Tm)
// ===========================================================================

/// Pick a 5'-anchored template-binding core of length `[min_len, max_len]` whose Tm is closest
/// to `target_tm_c`, preferring a 3' G/C clamp when ties are close.
pub fn pick_annealing_core(
    template_5to3: &str,
    target_tm_c: f64,
    min_len: usize,
    max_len: usize,
    prefs: &Preferences,
) -> String {
    let n = template_5to3.len();
    if n <= min_len {
        return template_5to3.to_string();
    }
    let hi = max_len.min(n);
    let mut best_len = min_len;
    let mut best_score = f64::INFINITY;

    for len in min_len..=hi {
        let cand = &template_5to3[..len];
        let m = compute_live_metrics(cand, prefs);
        let tm = m.tm_santalucia.unwrap_or(m.tm_breslauer);
        let mut score = (tm - target_tm_c).abs();
        let last = cand.as_bytes().last().copied().unwrap_or(b'A');
        if last == b'G' || last == b'C' {
            score -= 0.4;
        }
        if score < best_score {
            best_score = score;
            best_len = len;
        }
    }
    template_5to3[..best_len].to_string()
}

// ===========================================================================
// 6. Dual Restriction-Site Insertion + Map Update + Two Junction Homology-Arm Primer Pairs
// ===========================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct JunctionHomologyPrimer {
    pub name: String,
    pub role: String,
    pub junction: String,
    pub strand: crate::model::primer::PrimerStrand,
    pub homology_arm_5p: String,
    pub anneal_core_3p: String,
    pub full_seq: String,
    pub homology_len: usize,
    pub anneal_len: usize,
    pub anneal_tm_c: f64,
    pub full_tm_c: f64,
    pub gc_percent: f64,
    pub hairpin_dg: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DualSiteInsertPair {
    pub pair_label: String,
    pub amplicon_len: usize,
    pub fwd: JunctionHomologyPrimer,
    pub rev: JunctionHomologyPrimer,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DualSiteInsertionResult {
    pub recombinant_plasmid: PlasmidDoc,
    pub site1_enzyme: String,
    pub site1_pos_1based: usize,
    pub site2_enzyme: String,
    pub site2_pos_1based: usize,
    pub removed_vector_len: usize,
    pub retained_backbone_len: usize,
    pub insert_len: usize,
    pub insert_start_1based: usize,
    pub insert_end_1based: usize,
    pub left_junction_seq: String,
    pub right_junction_seq: String,
    pub insert_pair: DualSiteInsertPair,
    pub warnings: Vec<String>,
}

fn make_junction_primer(
    name: String,
    role: String,
    junction: String,
    strand: crate::model::primer::PrimerStrand,
    homology_arm_5p: String,
    anneal_core_3p: String,
    prefs: &Preferences,
) -> JunctionHomologyPrimer {
    let full_seq = format!("{}{}", homology_arm_5p, anneal_core_3p);
    let am = compute_live_metrics(&anneal_core_3p, prefs);
    let fm = compute_live_metrics(&full_seq, prefs);
    let fold = fold_dna_mfe_zuker(&full_seq);
    let gc = gc_percent(&full_seq);
    JunctionHomologyPrimer {
        name,
        role,
        junction,
        strand,
        homology_len: homology_arm_5p.len(),
        anneal_len: anneal_core_3p.len(),
        homology_arm_5p,
        anneal_core_3p,
        full_seq,
        anneal_tm_c: am.tm_santalucia.unwrap_or(am.tm_breslauer),
        full_tm_c: fm.tm_santalucia.unwrap_or(fm.tm_breslauer),
        gc_percent: gc,
        hairpin_dg: fold.min_dg_kcal,
    }
}

/// Insert (or replace the arc between) two restriction cut sites on a circular or linear plasmid,
/// immediately updating the recombinant sequence and remapping features, and generating TWO pairs
/// of homology-arm primers spanning both left and right junctions:
/// - Pair 1 (`insert_pair`): `Insert-F` / `Insert-R` (anneal on insert, 5' tails homologous to vector ends)
/// - Pair 2 (`vector_pair`): `Vector-F` / `Vector-R` (anneal on vector backbone, 5' tails homologous to insert ends)
#[allow(clippy::too_many_arguments)]
pub fn insert_between_restriction_sites(
    vector: &PlasmidDoc,
    site1_enzyme: &str,
    site1_cut_top0: usize,
    site2_enzyme: &str,
    site2_cut_top0: usize,
    replace_shorter_arc: bool,
    insert_name: &str,
    insert_seq_raw: &str,
    insert_revcomp: bool,
    insert_kind: FeatureKind,
    homology_arm_len: usize,
    target_anneal_tm_c: f64,
    prefs: &Preferences,
) -> Result<DualSiteInsertionResult, String> {
    let n = vector.len();
    if n < 40 {
        return Err("Vector plasmid sequence must be at least 40 bp.".to_string());
    }
    let a = site1_cut_top0 % n;
    let b = site2_cut_top0 % n;
    if a == b {
        return Err("Please select two distinct restriction cut positions.".to_string());
    }
    let mut insert_seq = sanitize_dna(insert_seq_raw);
    if insert_revcomp {
        insert_seq = reverse_complement(&insert_seq);
    }
    if insert_seq.len() < 20 {
        return Err("Insert sequence must contain at least 20 valid DNA bases (A/C/G/T).".to_string());
    }

    let clean_insert_name = {
        let trimmed = insert_name.trim();
        if trimmed.is_empty() {
            "Insert".to_string()
        } else {
            trimmed.to_string()
        }
    };

    // Determine excised arc (start, end) and flanking enzyme labels
    let (excise_start, excise_end, left_enz, right_enz) = if vector.topology == Topology::Circular {
        let len_ab = (b + n - a) % n;
        let len_ba = n - len_ab;
        if (replace_shorter_arc && len_ab <= len_ba) || (!replace_shorter_arc && len_ab > len_ba) {
            (a, b, site1_enzyme.to_string(), site2_enzyme.to_string())
        } else {
            (b, a, site2_enzyme.to_string(), site1_enzyme.to_string())
        }
    } else if a < b {
        (a, b, site1_enzyme.to_string(), site2_enzyme.to_string())
    } else {
        (b, a, site2_enzyme.to_string(), site1_enzyme.to_string())
    };

    let (removed_vector_len, backbone_seq, left_vec_str, right_vec_str) =
        if vector.topology == Topology::Circular {
            let rem = (excise_end + n - excise_start) % n;
            let bb = vector.slice_circular_0based(excise_end, excise_start);
            (rem, bb, String::new(), String::new())
        } else {
            let lv = vector.sequence[..excise_start].to_string();
            let rv = vector.sequence[excise_end..].to_string();
            let bb = format!("{}{}", rv, lv);
            (excise_end - excise_start, bb, lv, rv)
        };

    if backbone_seq.len() < 20 {
        return Err(format!(
            "Retained vector backbone ({} bp) is too short (minimum 20 bp). Try switching which arc to replace.",
            backbone_seq.len()
        ));
    }

    // Build recombinant sequence and remap retained features
    let (recombinant_seq, insert_start_1based, insert_end_1based, mut remapped_feats) =
        if vector.topology == Topology::Linear {
            let rec_seq = format!("{}{}{}", left_vec_str, insert_seq, right_vec_str);
            let mut feats = vector.remap_features_in_slice(0, excise_start, 0, rec_seq.len(), false);
            feats.extend(vector.remap_features_in_slice(
                excise_end,
                right_vec_str.len(),
                excise_start + insert_seq.len(),
                rec_seq.len(),
                false,
            ));
            (
                rec_seq,
                excise_start + 1,
                excise_start + insert_seq.len(),
                feats,
            )
        } else if excise_start < excise_end {
            let lv = &vector.sequence[..excise_start];
            let rv = &vector.sequence[excise_end..];
            let rec_seq = format!("{}{}{}", lv, insert_seq, rv);
            let feats = vector.remap_features_in_slice(
                excise_end,
                backbone_seq.len(),
                excise_start + insert_seq.len(),
                rec_seq.len(),
                false,
            );
            (
                rec_seq,
                excise_start + 1,
                excise_start + insert_seq.len(),
                feats,
            )
        } else {
            // Circular excision wraps across position len -> 1
            let rec_seq = format!("{}{}", insert_seq, backbone_seq);
            let feats = vector.remap_features_in_slice(
                excise_end,
                backbone_seq.len(),
                insert_seq.len(),
                rec_seq.len(),
                false,
            );
            (rec_seq, 1, insert_seq.len(), feats)
        };

    let mut ins_feat = PlasmidFeature::new(
        "feat_new",
        clean_insert_name.clone(),
        insert_kind,
        insert_start_1based,
        insert_end_1based,
        if insert_revcomp {
            FeatureStrand::Reverse
        } else {
            FeatureStrand::Forward
        },
    );
    ins_feat.note = format!(
        "Inserted between {} ({} bp) and {} ({} bp){}",
        left_enz,
        excise_start + 1,
        right_enz,
        excise_end + 1,
        if insert_revcomp { " [revcomp]" } else { "" }
    );
    remapped_feats.push(ins_feat);

    for (i, f) in remapped_feats.iter_mut().enumerate() {
        f.id = format!("feat_{}", i + 1);
    }

    let safe_ins_slug: String = clean_insert_name
        .chars()
        .map(|c| if c.is_alphanumeric() || c == '_' || c == '-' { c } else { '_' })
        .collect();
    let mut rec_doc = PlasmidDoc::new(
        format!("{}_{}", vector.name, safe_ins_slug),
        recombinant_seq,
        vector.topology,
    );
    rec_doc.description = format!(
        "Dual-site insertion of {} ({} bp) between {} ({} bp) and {} ({} bp) into {}",
        clean_insert_name,
        insert_seq.len(),
        left_enz,
        excise_start + 1,
        right_enz,
        excise_end + 1,
        vector.name
    );
    rec_doc.features = remapped_feats;
    rec_doc.sort_features();
    rec_doc.dirty = true;

    // Generate two pairs of homology-arm junction primers
    let arm = homology_arm_len.clamp(15, 35);
    let mut warnings = Vec::new();

    let (vec_left_arm, vec_right_arm) = if vector.topology == Topology::Circular {
        let la = backbone_seq[backbone_seq.len().saturating_sub(arm)..].to_string();
        let ra = backbone_seq[..arm.min(backbone_seq.len())].to_string();
        (la, ra)
    } else {
        if left_vec_str.len() < arm {
            warnings.push(format!(
                "Linear vector left flank ({} bp) is shorter than homology arm ({} bp).",
                left_vec_str.len(),
                arm
            ));
        }
        if right_vec_str.len() < arm {
            warnings.push(format!(
                "Linear vector right flank ({} bp) is shorter than homology arm ({} bp).",
                right_vec_str.len(),
                arm
            ));
        }
        let la = left_vec_str[left_vec_str.len().saturating_sub(arm)..].to_string();
        let ra = right_vec_str[..arm.min(right_vec_str.len())].to_string();
        (la, ra)
    };

    let ins_left_arm = insert_seq[..arm.min(insert_seq.len())].to_string();
    let ins_right_arm = insert_seq[insert_seq.len().saturating_sub(arm)..].to_string();

    // Junction homology-arm primers for amplifying Insert with Vector flanking homology arms
    let ins_f_core = pick_annealing_core(&insert_seq, target_anneal_tm_c, 18, 30, prefs);
    let ins_r_core =
        pick_annealing_core(&reverse_complement(&insert_seq), target_anneal_tm_c, 18, 30, prefs);
    let ins_f = make_junction_primer(
        format!("{}_Ins_F", safe_ins_slug),
        "Insert-F (左连接处 · 带载体上游同源臂)".to_string(),
        format!("Left ({} @ {} bp)", left_enz, excise_start + 1),
        crate::model::primer::PrimerStrand::Sense,
        vec_left_arm.clone(),
        ins_f_core,
        prefs,
    );
    let ins_r = make_junction_primer(
        format!("{}_Ins_R", safe_ins_slug),
        "Insert-R (右连接处 · 带载体下游同源臂)".to_string(),
        format!("Right ({} @ {} bp)", right_enz, excise_end + 1),
        crate::model::primer::PrimerStrand::AntiSense,
        reverse_complement(&vec_right_arm),
        ins_r_core,
        prefs,
    );

    for p in [&ins_f, &ins_r] {
        if p.hairpin_dg < -5.0 {
            warnings.push(format!(
                "Primer {} has notable hairpin ΔG = {:.2} kcal/mol.",
                p.name, p.hairpin_dg
            ));
        }
    }

    let left_junction_seq = format!("{} | {}", vec_left_arm, ins_left_arm);
    let right_junction_seq = format!("{} | {}", ins_right_arm, vec_right_arm);

    let insert_pair = DualSiteInsertPair {
        pair_label: format!("连接处同源臂引物对 ({}_Ins_F / R)", safe_ins_slug),
        amplicon_len: vec_left_arm.len() + insert_seq.len() + vec_right_arm.len(),
        fwd: ins_f,
        rev: ins_r,
    };

    Ok(DualSiteInsertionResult {
        recombinant_plasmid: rec_doc,
        site1_enzyme: left_enz,
        site1_pos_1based: excise_start + 1,
        site2_enzyme: right_enz,
        site2_pos_1based: excise_end + 1,
        removed_vector_len,
        retained_backbone_len: backbone_seq.len(),
        insert_len: insert_seq.len(),
        insert_start_1based,
        insert_end_1based,
        left_junction_seq,
        right_junction_seq,
        insert_pair,
        warnings,
    })
}
