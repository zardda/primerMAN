use crate::bio::restriction::RestrictionAnalysisResult;
use crate::model::iupac::sanitize_dna;
use crate::model::plasmid::{FeatureKind, FeatureStrand, PlasmidDoc, PlasmidFeature, Topology};
use std::collections::{BTreeMap, HashSet};
use std::path::Path;

/// Parse a GenBank (`.gb` / `.gbk`) record into a full `PlasmidDoc` including topology,
/// header metadata, multi-line feature locations (`complement`, `join`, origin-wrap),
/// qualifiers (`/label`, `/gene`, `/product`, `/note`, `/ApEinfo_fwdcolor`), and `ORIGIN`.
pub fn parse_genbank_plasmid(text: &str, fallback_name: &str) -> Result<PlasmidDoc, String> {
    let normalized = text.replace("\r\n", "\n").replace('\r', "\n");
    let lines: Vec<&str> = normalized.lines().collect();

    let mut name = fallback_name.to_string();
    let mut accession = String::new();
    let mut description = String::new();
    let mut topology = Topology::Linear;
    let mut notes = String::new();
    let mut features: Vec<PlasmidFeature> = Vec::new();
    let mut seq = String::new();

    #[derive(PartialEq, Eq)]
    enum Section {
        Header,
        Features,
        Origin,
    }
    let mut section = Section::Header;

    let mut cur_key: Option<String> = None;
    let mut cur_loc_raw = String::new();
    let mut cur_quals: Vec<(String, String)> = Vec::new();
    let mut in_location = false;
    let mut feat_counter = 0usize;

    let flush_feature = |cur_key: &mut Option<String>,
                         cur_loc_raw: &mut String,
                         cur_quals: &mut Vec<(String, String)>,
                         features: &mut Vec<PlasmidFeature>,
                         feat_counter: &mut usize| {
        let Some(key) = cur_key.take() else {
            return;
        };
        let loc_str = std::mem::take(cur_loc_raw);
        let quals = std::mem::take(cur_quals);

        // Skip top-level `source` feature unless it carries useful notes
        if key.eq_ignore_ascii_case("source") {
            return;
        }

        if let Some((start, end, strand)) = parse_genbank_location(&loc_str) {
            *feat_counter += 1;
            let mut label = String::new();
            let mut note_parts = Vec::new();
            let mut custom_color: Option<[u8; 3]> = None;

            for (qk, qv) in &quals {
                match qk.as_str() {
                    "label" if label.is_empty() => label = qv.clone(),
                    "gene" if label.is_empty() => label = qv.clone(),
                    "product" if label.is_empty() => label = qv.clone(),
                    "standard_name" if label.is_empty() => label = qv.clone(),
                    "note" => note_parts.push(qv.clone()),
                    "ApEinfo_fwdcolor" | "ApEinfo_revcolor" | "color" => {
                        if custom_color.is_none() {
                            custom_color = PlasmidFeature::parse_hex_color(qv);
                        }
                    }
                    _ => {}
                }
            }
            if label.is_empty() {
                label = format!("{}_{}", key, *feat_counter);
            }
            let kind = FeatureKind::from_genbank_key_and_label(&key, &label);
            let mut f = PlasmidFeature::new(
                format!("feat_{}", *feat_counter),
                label,
                kind,
                start,
                end,
                strand,
            );
            if let Some(rgb) = custom_color {
                f.color = rgb;
            }
            f.note = note_parts.join("; ");
            f.qualifiers = quals;
            features.push(f);
        }
    };

    for line in &lines {
        let trimmed = line.trim();
        if trimmed == "//" {
            flush_feature(
                &mut cur_key,
                &mut cur_loc_raw,
                &mut cur_quals,
                &mut features,
                &mut feat_counter,
            );
            break;
        }

        if section == Section::Origin {
            for ch in trimmed.chars() {
                if ch.is_ascii_alphabetic() {
                    seq.push(ch.to_ascii_uppercase());
                }
            }
            continue;
        }

        if trimmed.starts_with("ORIGIN") {
            flush_feature(
                &mut cur_key,
                &mut cur_loc_raw,
                &mut cur_quals,
                &mut features,
                &mut feat_counter,
            );
            section = Section::Origin;
            continue;
        }

        if line.starts_with("FEATURES") {
            section = Section::Features;
            continue;
        }

        if section == Section::Header {
            if let Some(rest) = line.strip_prefix("LOCUS") {
                let parts: Vec<&str> = rest.split_whitespace().collect();
                if let Some(first) = parts.first() {
                    if !first.is_empty() {
                        name = (*first).to_string();
                    }
                }
                let lower = rest.to_ascii_lowercase();
                if lower.contains("circular") {
                    topology = Topology::Circular;
                } else if lower.contains("linear") {
                    topology = Topology::Linear;
                }
            } else if let Some(rest) = line.strip_prefix("DEFINITION") {
                description = rest.trim().to_string();
            } else if let Some(rest) = line.strip_prefix("ACCESSION") {
                accession = rest.split_whitespace().next().unwrap_or("").to_string();
            } else if let Some(rest) = line.strip_prefix("COMMENT") {
                if !notes.is_empty() {
                    notes.push('\n');
                }
                notes.push_str(rest.trim());
            } else if line.starts_with("            ") && !description.is_empty() && accession.is_empty() {
                description.push(' ');
                description.push_str(trimmed);
            }
            continue;
        }

        // Section::Features
        // Standard GenBank: feature key starts at col 5 (5 spaces) and is not preceded by 21 spaces
        let leading_spaces = line.len() - line.trim_start_matches(' ').len();
        if leading_spaces >= 2 && leading_spaces <= 15 && !trimmed.starts_with('/') {
            flush_feature(
                &mut cur_key,
                &mut cur_loc_raw,
                &mut cur_quals,
                &mut features,
                &mut feat_counter,
            );
            let mut parts = trimmed.splitn(2, char::is_whitespace);
            if let (Some(k), Some(loc)) = (parts.next(), parts.next()) {
                cur_key = Some(k.trim().to_string());
                cur_loc_raw = loc.trim().to_string();
                in_location = true;
            }
        } else if leading_spaces >= 16 && cur_key.is_some() {
            if let Some(after_slash) = trimmed.strip_prefix('/') {
                in_location = false;
                if let Some((qk, qv)) = after_slash.split_once('=') {
                    let clean_v = qv.trim().trim_matches('"').to_string();
                    cur_quals.push((qk.trim().to_string(), clean_v));
                } else {
                    cur_quals.push((after_slash.trim().to_string(), "true".to_string()));
                }
            } else if in_location {
                cur_loc_raw.push_str(trimmed);
            } else if let Some((_, last_v)) = cur_quals.last_mut() {
                let cont = trimmed.trim_end_matches('"');
                if !last_v.is_empty() && !cont.is_empty() {
                    last_v.push(' ');
                }
                last_v.push_str(cont);
            }
        }
    }

    let clean_seq = sanitize_dna(&seq);
    if clean_seq.is_empty() {
        return Err("GenBank record contains no DNA sequence in ORIGIN section.".to_string());
    }

    let mut doc = PlasmidDoc::new(name, clean_seq, topology);
    doc.accession = accession;
    doc.description = description;
    doc.notes = notes;
    doc.features = features;
    Ok(doc)
}

/// Parse GenBank feature location string, e.g.:
/// - `120..840`
/// - `complement(120..840)`
/// - `join(3200..3400,1..150)` -> origin-spanning `(3200, 150, Forward)`
/// - `complement(join(3200..3400,1..150))` -> origin-spanning `(3200, 150, Reverse)`
/// - `42` (single base)
fn parse_genbank_location(raw: &str) -> Option<(usize, usize, FeatureStrand)> {
    let mut s = raw.trim().replace(' ', "");
    let mut strand = FeatureStrand::Forward;

    if let Some(inner) = s
        .strip_prefix("complement(")
        .and_then(|x| x.strip_suffix(')'))
    {
        strand = FeatureStrand::Reverse;
        s = inner.to_string();
    }
    if let Some(inner) = s
        .strip_prefix("join(")
        .or_else(|| s.strip_prefix("order("))
        .and_then(|x| x.strip_suffix(')'))
    {
        s = inner.to_string();
    }

    let mut segments: Vec<(usize, usize)> = Vec::new();
    for seg in s.split(',') {
        let seg_clean = seg
            .trim()
            .trim_start_matches("complement(")
            .trim_end_matches(')');
        if let Some((a, b)) = seg_clean.split_once("..") {
            let start = parse_coord_digits(a)?;
            let end = parse_coord_digits(b)?;
            segments.push((start, end));
        } else if let Some((a, b)) = seg_clean.split_once('^') {
            let start = parse_coord_digits(a)?;
            let end = parse_coord_digits(b)?;
            segments.push((start, end));
        } else if let Some(single) = parse_coord_digits(seg_clean) {
            segments.push((single, single));
        }
    }

    if segments.is_empty() {
        return None;
    }
    let first_start = segments.first()?.0;
    let last_end = segments.last()?.1;
    Some((first_start, last_end, strand))
}

fn parse_coord_digits(s: &str) -> Option<usize> {
    let digits: String = s.chars().filter(|c| c.is_ascii_digit()).collect();
    if digits.is_empty() {
        return None;
    }
    digits.parse::<usize>().ok().filter(|&v| v > 0)
}

/// Serialize a `PlasmidDoc` into standard NCBI/ApE-compatible GenBank (`.gb`) text.
pub fn to_genbank(doc: &PlasmidDoc) -> String {
    let mut out = String::new();
    let locus_name: String = doc
        .name
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '_' || c == '-' {
                c
            } else {
                '_'
            }
        })
        .take(24)
        .collect();
    let locus = if locus_name.is_empty() {
        "Plasmid".to_string()
    } else {
        locus_name
    };
    let date_str = chrono::Local::now()
        .format("%d-%b-%Y")
        .to_string()
        .to_ascii_uppercase();

    out.push_str(&format!(
        "LOCUS       {:<20} {:>7} bp    DNA     {:<8} SYN {}\n",
        locus,
        doc.sequence.len(),
        doc.topology.as_genbank_str(),
        date_str
    ));
    let def = if doc.description.trim().is_empty() {
        format!("{} ({} bp, {}).", doc.name, doc.sequence.len(), doc.topology.as_genbank_str())
    } else {
        doc.description.replace('\n', " ")
    };
    out.push_str(&format!("DEFINITION  {}\n", def));
    let acc = if doc.accession.trim().is_empty() {
        locus.as_str()
    } else {
        doc.accession.trim()
    };
    out.push_str(&format!("ACCESSION   {}\n", acc));
    out.push_str(&format!("VERSION     {}\n", acc));
    out.push_str("KEYWORDS    .\n");
    out.push_str("SOURCE      synthetic DNA construct\n");
    out.push_str("  ORGANISM  synthetic DNA construct\n");
    if !doc.notes.trim().is_empty() {
        for (i, line) in doc.notes.lines().enumerate() {
            if i == 0 {
                out.push_str(&format!("COMMENT     {}\n", line));
            } else {
                out.push_str(&format!("            {}\n", line));
            }
        }
    }
    out.push_str("FEATURES             Location/Qualifiers\n");
    let seq_len = doc.sequence.len();
    if seq_len > 0 {
        out.push_str(&format!("     source          1..{}\n", seq_len));
        out.push_str("                     /mol_type=\"other DNA\"\n");
        out.push_str("                     /organism=\"synthetic DNA construct\"\n");
    }

    for f in &doc.features {
        if seq_len == 0 || f.start_1based == 0 || f.end_1based == 0 {
            continue;
        }
        let s = f.start_1based.min(seq_len);
        let e = f.end_1based.min(seq_len);
        let raw_loc = if s <= e {
            format!("{}..{}", s, e)
        } else {
            format!("join({}..{},1..{})", s, seq_len, e)
        };
        let loc = match f.strand {
            FeatureStrand::Reverse => format!("complement({})", raw_loc),
            _ => raw_loc,
        };
        out.push_str(&format!("     {:<15} {}\n", f.kind.genbank_key(), loc));
        out.push_str(&format!(
            "                     /label=\"{}\"\n",
            f.name.replace('"', "'")
        ));
        if !f.note.trim().is_empty() {
            out.push_str(&format!(
                "                     /note=\"{}\"\n",
                f.note.replace('"', "'").replace('\n', " ")
            ));
        }
        out.push_str(&format!(
            "                     /ApEinfo_fwdcolor=\"{}\"\n",
            f.color_hex()
        ));
        out.push_str(&format!(
            "                     /ApEinfo_revcolor=\"{}\"\n",
            f.color_hex()
        ));
    }

    out.push_str("ORIGIN\n");
    let lower = doc.sequence.to_ascii_lowercase();
    let bytes = lower.as_bytes();
    let mut idx = 0usize;
    while idx < bytes.len() {
        out.push_str(&format!("{:>9}", idx + 1));
        let line_end = (idx + 60).min(bytes.len());
        let mut c = idx;
        while c < line_end {
            let chunk_end = (c + 10).min(line_end);
            out.push(' ');
            out.push_str(&String::from_utf8_lossy(&bytes[c..chunk_end]));
            c = chunk_end;
        }
        out.push('\n');
        idx = line_end;
    }
    out.push_str("//\n");
    out
}

/// Serialize a `PlasmidDoc` to primerMAN native JSON plasmid format (`.dna` / `.pmdna`).
pub fn to_primerman_dna_json(doc: &PlasmidDoc) -> Result<String, String> {
    serde_json::to_string_pretty(doc).map_err(|e| format!("Failed to serialize plasmid JSON: {}", e))
}

/// Parse primerMAN native JSON plasmid format (`.dna` / `.pmdna`).
pub fn parse_primerman_dna_json(text: &str) -> Result<PlasmidDoc, String> {
    let mut doc: PlasmidDoc = serde_json::from_str(text)
        .map_err(|e| format!("Invalid primerMAN .dna JSON plasmid file: {}", e))?;
    doc.sequence = sanitize_dna(&doc.sequence);
    if doc.sequence.is_empty() {
        return Err("Plasmid JSON file contains an empty DNA sequence.".to_string());
    }
    Ok(doc)
}

/// Auto-detect and load a plasmid file from disk:
/// - GenBank (`.gb`, `.gbk`, `.genbank`, or starts with `LOCUS`)
/// - primerMAN native plasmid JSON (`.dna`, `.pmdna`, `.json`, or starts with `{`)
/// - FASTA (`.fa`, `.fasta`, `.fas`, or starts with `>`)
pub fn load_plasmid_from_file(path: &Path) -> Result<PlasmidDoc, String> {
    let bytes = std::fs::read(path)
        .map_err(|e| format!("Failed to read '{}': {}", path.display(), e))?;
    let text = String::from_utf8_lossy(&bytes).to_string();
    let stem = path
        .file_stem()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_else(|| "Plasmid".to_string());

    let mut doc = load_plasmid_from_str(&text, &stem)?;
    doc.file_path = Some(path.to_path_buf());
    doc.dirty = false;
    Ok(doc)
}

/// Auto-detect and parse plasmid text (GenBank, primerMAN `.dna` JSON, or FASTA).
pub fn load_plasmid_from_str(text: &str, fallback_name: &str) -> Result<PlasmidDoc, String> {
    let trimmed = text.trim_start();
    if trimmed.starts_with('{') {
        if let Ok(doc) = parse_primerman_dna_json(trimmed) {
            return Ok(doc);
        }
    }
    if trimmed.starts_with("LOCUS") && text.contains("ORIGIN") {
        return parse_genbank_plasmid(text, fallback_name);
    }
    if trimmed.starts_with('>') {
        let recs = crate::bio::io::parse_fasta(text);
        if let Some((hdr, seq)) = recs.into_iter().next() {
            let name = hdr
                .split_whitespace()
                .next()
                .filter(|s| !s.is_empty())
                .unwrap_or(fallback_name)
                .to_string();
            let mut doc = PlasmidDoc::new(name, seq, Topology::Circular);
            doc.description = hdr;
            return Ok(doc);
        }
    }
    let clean = sanitize_dna(text);
    if clean.len() >= 10 {
        return Ok(PlasmidDoc::new(fallback_name, clean, Topology::Circular));
    }
    Err("Unrecognized plasmid file format. Supported: GenBank (.gb/.gbk), primerMAN JSON (.dna/.pmdna), or FASTA.".to_string())
}

/// Save a `PlasmidDoc` to disk based on extension:
/// - `.gb` / `.gbk` / `.genbank` -> standard GenBank format
/// - `.dna` / `.pmdna` / `.json` -> primerMAN native JSON plasmid format
/// - `.fa` / `.fasta` -> standard FASTA
pub fn save_plasmid_to_file(doc: &PlasmidDoc, path: &Path) -> Result<(), String> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("gb")
        .to_ascii_lowercase();
    let content = match ext.as_str() {
        "dna" | "pmdna" | "json" => to_primerman_dna_json(doc)?,
        "fa" | "fasta" | "fas" => {
            let mut out = format!(
                ">{} | {} bp | {}\n",
                doc.name,
                doc.len(),
                doc.topology.as_genbank_str()
            );
            for chunk in doc.sequence.as_bytes().chunks(70) {
                out.push_str(&String::from_utf8_lossy(chunk));
                out.push('\n');
            }
            out
        }
        _ => to_genbank(doc),
    };
    std::fs::write(path, content)
        .map_err(|e| format!("Failed to write '{}': {}", path.display(), e))
}

fn xml_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GroupedCutSite {
    pub pos_0based: usize,
    pub enzyme_names: Vec<String>,
    pub label: String,
}

#[derive(Debug, Clone)]
pub struct CircularLabelPlacement {
    pub pos_0based: usize,
    pub label: String,
    pub on_right: bool,
    pub anchor_x: f64,
    pub anchor_y: f64,
    pub elbow_x: f64,
    pub elbow_y: f64,
    pub label_x: f64,
    pub label_y: f64,
}

#[derive(Debug, Clone)]
pub struct LinearLabelPlacement {
    pub pos_0based: usize,
    pub cut_x: f64,
    pub label_x: f64,
    pub lane: usize,
    pub label: String,
}

/// Filter restriction hits by either an explicit custom enzyme whitelist (`allowed_enzymes`)
/// or a cut-count cap (`max_cuts_per_enzyme`), then group enzymes cutting at the exact same
/// 0-based nucleotide coordinate so isoschizomers never stack on top of each other.
pub fn group_restriction_cuts(
    cuts: &RestrictionAnalysisResult,
    max_cuts_per_enzyme: usize,
    allowed_enzymes: Option<&HashSet<String>>,
) -> Vec<GroupedCutSite> {
    let mut by_pos: BTreeMap<usize, Vec<String>> = BTreeMap::new();
    for hit in &cuts.hits {
        if let Some(allowed) = allowed_enzymes {
            if !allowed.contains(&hit.enzyme.name) {
                continue;
            }
        } else if max_cuts_per_enzyme > 0 && hit.sites.len() > max_cuts_per_enzyme {
            continue;
        }
        for s in &hit.sites {
            let entry = by_pos.entry(s.pos_0based).or_default();
            if !entry.iter().any(|n| n == &hit.enzyme.name) {
                entry.push(hit.enzyme.name.clone());
            }
        }
    }

    by_pos
        .into_iter()
        .map(|(pos_0based, mut names)| {
            names.sort();
            let label = if names.len() <= 2 {
                format!("{} ({})", names.join(" / "), pos_0based + 1)
            } else {
                format!(
                    "{} / {} +{} ({})",
                    names[0],
                    names[1],
                    names.len() - 2,
                    pos_0based + 1
                )
            };
            GroupedCutSite {
                pos_0based,
                enzyme_names: names,
                label,
            }
        })
        .collect()
}

/// Compute collision-free two-sided (left/right) callout placements with elbow leader lines
/// around a circular plasmid map. Guarantees minimum vertical spacing `min_dy` between
/// adjacent labels on the same side when vertical budget allows.
#[allow(clippy::too_many_arguments)]
pub fn layout_circular_cut_labels(
    sites: &[GroupedCutSite],
    seq_len: usize,
    rot_rad: f64,
    cx: f64,
    cy: f64,
    base_r: f64,
    elbow_r: f64,
    min_dy: f64,
    min_y: f64,
    max_y: f64,
) -> Vec<CircularLabelPlacement> {
    if sites.is_empty() || seq_len == 0 {
        return Vec::new();
    }
    let n = seq_len as f64;
    let mut right_side: Vec<CircularLabelPlacement> = Vec::new();
    let mut left_side: Vec<CircularLabelPlacement> = Vec::new();

    for site in sites {
        let ang = (site.pos_0based as f64 / n) * std::f64::consts::TAU
            - std::f64::consts::FRAC_PI_2
            + rot_rad;
        let cos_a = ang.cos();
        let sin_a = ang.sin();
        let on_right = cos_a >= 0.0;
        let anchor_x = cx + (base_r + 2.0) * cos_a;
        let anchor_y = cy + (base_r + 2.0) * sin_a;
        let elbow_x = cx + elbow_r * cos_a;
        let elbow_y = cy + elbow_r * sin_a;

        let item = CircularLabelPlacement {
            pos_0based: site.pos_0based,
            label: site.label.clone(),
            on_right,
            anchor_x,
            anchor_y,
            elbow_x,
            elbow_y,
            label_x: elbow_x,
            label_y: elbow_y,
        };
        if on_right {
            right_side.push(item);
        } else {
            left_side.push(item);
        }
    }

    let relax_side = |items: &mut Vec<CircularLabelPlacement>, is_right: bool| {
        if items.is_empty() {
            return;
        }
        items.sort_by(|a, b| {
            a.elbow_y
                .partial_cmp(&b.elbow_y)
                .unwrap_or(std::cmp::Ordering::Equal)
        });

        let avail_h = (max_y - min_y).max(min_dy);
        let eff_dy = if items.len() > 1 {
            let needed = (items.len() - 1) as f64 * min_dy;
            if needed > avail_h {
                (avail_h / (items.len() - 1) as f64).max(8.5)
            } else {
                min_dy
            }
        } else {
            min_dy
        };

        // Forward pass: push overlapping labels downward
        items[0].label_y = items[0].elbow_y.clamp(min_y, max_y);
        for i in 1..items.len() {
            let prev_y = items[i - 1].label_y;
            items[i].label_y = items[i].elbow_y.max(prev_y + eff_dy);
        }

        // Backward pass: clamp bottom edge and push upward if needed
        let last_idx = items.len() - 1;
        if items[last_idx].label_y > max_y {
            items[last_idx].label_y = max_y;
            for i in (0..last_idx).rev() {
                let next_y = items[i + 1].label_y;
                if items[i].label_y > next_y - eff_dy {
                    items[i].label_y = next_y - eff_dy;
                }
            }
        }

        // If top got pushed above min_y, redistribute smoothly from min_y downward
        if items[0].label_y < min_y {
            items[0].label_y = min_y;
            for i in 1..items.len() {
                let prev_y = items[i - 1].label_y;
                if items[i].label_y < prev_y + eff_dy {
                    items[i].label_y = prev_y + eff_dy;
                }
            }
        }

        // Compute contour-hugging outer X coordinate so leader elbows stay clean
        let outer_r = elbow_r + 12.0;
        for it in items.iter_mut() {
            let dy = it.label_y - cy;
            let rad_dx = (outer_r * outer_r - dy * dy).max(0.0).sqrt();
            if is_right {
                let contour_x = cx + rad_dx.max(base_r * 0.28);
                it.label_x = contour_x.max(it.elbow_x + 10.0);
            } else {
                let contour_x = cx - rad_dx.max(base_r * 0.28);
                it.label_x = contour_x.min(it.elbow_x - 10.0);
            }
        }
    };

    relax_side(&mut right_side, true);
    relax_side(&mut left_side, false);

    right_side.extend(left_side);
    right_side
}

/// Pack restriction cut labels above a linear plasmid backbone into horizontal lanes
/// using greedy interval scheduling so no two labels in the same lane overlap.
pub fn layout_linear_cut_labels(
    items: &[(usize, f64, String)],
    char_w_px: f64,
    pad_px: f64,
    min_x: f64,
    max_x: f64,
    max_lanes: usize,
) -> Vec<LinearLabelPlacement> {
    let mut sorted: Vec<(usize, f64, String)> = items.to_vec();
    sorted.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));

    let mut lane_right_edges: Vec<f64> = Vec::new();
    let mut out = Vec::with_capacity(sorted.len());
    let cap = max_lanes.max(1);

    for (pos_0based, cut_x, label) in sorted {
        let est_w = (label.chars().count() as f64) * char_w_px + pad_px;
        let half_w = est_w * 0.5;
        let clamped_min = min_x + half_w;
        let clamped_max = (max_x - half_w).max(clamped_min);
        let mut label_x = cut_x.clamp(clamped_min, clamped_max);
        let mut left = label_x - half_w;
        let mut right = label_x + half_w;

        let mut chosen_lane: Option<usize> = None;
        for (li, edge) in lane_right_edges.iter().enumerate() {
            if *edge <= left {
                chosen_lane = Some(li);
                break;
            }
        }

        let lane = if let Some(li) = chosen_lane {
            lane_right_edges[li] = right;
            li
        } else if lane_right_edges.len() < cap {
            let li = lane_right_edges.len();
            lane_right_edges.push(right);
            li
        } else {
            // Pick the lane with the smallest occupied right edge and shift right if possible
            let (li, min_edge) = lane_right_edges
                .iter()
                .enumerate()
                .min_by(|a, b| a.1.partial_cmp(b.1).unwrap_or(std::cmp::Ordering::Equal))
                .map(|(i, &e)| (i, e))
                .unwrap_or((0, min_x));
            if left < min_edge {
                let shift = min_edge - left;
                label_x = (label_x + shift).min(clamped_max);
                left = label_x - half_w;
                right = label_x + half_w;
                let _ = left;
            }
            lane_right_edges[li] = lane_right_edges[li].max(right);
            li
        };

        out.push(LinearLabelPlacement {
            pos_0based,
            cut_x,
            label_x,
            lane,
            label,
        });
    }

    out
}

/// Export a publication-quality vector SVG of the plasmid map (circular or linear).
pub fn export_plasmid_svg(
    doc: &PlasmidDoc,
    cuts: Option<&RestrictionAnalysisResult>,
    max_cuts_per_enzyme: usize,
    force_linear: bool,
) -> String {
    export_plasmid_svg_filtered(doc, cuts, max_cuts_per_enzyme, None, force_linear)
}

/// Export a vector SVG of the plasmid map with optional explicit custom enzyme whitelist
/// and collision-free enzyme label callouts.
pub fn export_plasmid_svg_filtered(
    doc: &PlasmidDoc,
    cuts: Option<&RestrictionAnalysisResult>,
    max_cuts_per_enzyme: usize,
    allowed_enzymes: Option<&HashSet<String>>,
    force_linear: bool,
) -> String {
    let n = doc.len().max(1);
    if force_linear || doc.topology == Topology::Linear {
        export_linear_plasmid_svg(doc, cuts, max_cuts_per_enzyme, allowed_enzymes)
    } else {
        export_circular_plasmid_svg(doc, n, cuts, max_cuts_per_enzyme, allowed_enzymes)
    }
}

fn export_circular_plasmid_svg(
    doc: &PlasmidDoc,
    n: usize,
    cuts: Option<&RestrictionAnalysisResult>,
    max_cuts_per_enzyme: usize,
    allowed_enzymes: Option<&HashSet<String>>,
) -> String {
    let grouped = cuts
        .map(|res| group_restriction_cuts(res, max_cuts_per_enzyme, allowed_enzymes))
        .unwrap_or_default();

    let w = 960.0_f64;
    let est_side = (grouped.len() / 2 + 2) as f64;
    let h = (760.0_f64).max(est_side * 16.0 + 140.0);
    let cx = w * 0.5;
    let cy = h * 0.5;
    let base_r = 210.0_f64;

    let mut svg = String::new();
    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.0}\" height=\"{:.0}\" viewBox=\"0 0 {:.0} {:.0}\">\n",
        w, h, w, h
    ));
    svg.push_str("<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n");
    svg.push_str(&format!(
        "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"{:.1}\" fill=\"none\" stroke=\"#475569\" stroke-width=\"3\"/>\n",
        cx, cy, base_r
    ));

    // Coordinate ruler ticks
    let step = choose_tick_step(n);
    let mut pos = 0usize;
    while pos < n {
        let ang = (pos as f64 / n as f64) * std::f64::consts::TAU - std::f64::consts::FRAC_PI_2;
        let x1 = cx + (base_r - 8.0) * ang.cos();
        let y1 = cy + (base_r - 8.0) * ang.sin();
        let x2 = cx + (base_r + 2.0) * ang.cos();
        let y2 = cy + (base_r + 2.0) * ang.sin();
        let lx = cx + (base_r - 24.0) * ang.cos();
        let ly = cy + (base_r - 24.0) * ang.sin();
        svg.push_str(&format!(
            "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#64748b\" stroke-width=\"1.2\"/>\n",
            x1, y1, x2, y2
        ));
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#64748b\" text-anchor=\"middle\" dominant-baseline=\"middle\">{}</text>\n",
            lx,
            ly,
            if pos == 0 { 1 } else { pos }
        ));
        pos += step;
    }

    // Feature arcs
    for (idx, f) in doc.features.iter().enumerate() {
        let flen = f.len_bp(n);
        if flen == 0 {
            continue;
        }
        let s0 = (f.start_1based.saturating_sub(1)) as f64;
        let a0 = (s0 / n as f64) * std::f64::consts::TAU - std::f64::consts::FRAC_PI_2;
        let sweep = (flen as f64 / n as f64) * std::f64::consts::TAU;
        let a1 = a0 + sweep;
        let lane = (idx % 3) as f64;
        let r = match f.strand {
            FeatureStrand::Reverse => base_r - 16.0 - lane * 14.0,
            _ => base_r + 16.0 + lane * 14.0,
        };
        let x0 = cx + r * a0.cos();
        let y0 = cy + r * a0.sin();
        let x1 = cx + r * a1.cos();
        let y1 = cy + r * a1.sin();
        let large_arc = if sweep > std::f64::consts::PI { 1 } else { 0 };
        svg.push_str(&format!(
            "<path d=\"M {:.1} {:.1} A {:.1} {:.1} 0 {} 1 {:.1} {:.1}\" fill=\"none\" stroke=\"{}\" stroke-width=\"10\" stroke-linecap=\"butt\"/>\n",
            x0, y0, r, r, large_arc, x1, y1, f.color_hex()
        ));
        let mid_a = a0 + sweep * 0.5;
        let lbl_r = base_r + 58.0 + lane * 12.0;
        let tx = cx + lbl_r * mid_a.cos();
        let ty = cy + lbl_r * mid_a.sin();
        let anchor = if mid_a.cos() >= 0.0 { "start" } else { "end" };
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"11\" font-weight=\"600\" fill=\"{}\" text-anchor=\"{}\">{}</text>\n",
            tx, ty, f.color_hex(), anchor, xml_escape(&f.name)
        ));
    }

    // Collision-free restriction enzyme elbow callouts
    let placements = layout_circular_cut_labels(
        &grouped,
        n,
        0.0,
        cx,
        cy,
        base_r,
        base_r + 84.0,
        14.0,
        24.0,
        h - 24.0,
    );
    for pl in &placements {
        let anchor = if pl.on_right { "start" } else { "end" };
        let tx = pl.label_x + if pl.on_right { 4.0 } else { -4.0 };
        svg.push_str(&format!(
            "<polyline points=\"{:.1},{:.1} {:.1},{:.1} {:.1},{:.1}\" fill=\"none\" stroke=\"#94a3b8\" stroke-width=\"0.9\"/>\n",
            pl.anchor_x, pl.anchor_y, pl.elbow_x, pl.elbow_y, pl.label_x, pl.label_y
        ));
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"10\" fill=\"#0f172a\" text-anchor=\"{}\" dominant-baseline=\"middle\">{}</text>\n",
            tx,
            pl.label_y,
            anchor,
            xml_escape(&pl.label)
        ));
    }

    // Center title
    svg.push_str(&format!(
        "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"20\" font-weight=\"700\" fill=\"#0f172a\" text-anchor=\"middle\">{}</text>\n",
        cx, cy - 8.0, xml_escape(&doc.name)
    ));
    svg.push_str(&format!(
        "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"13\" fill=\"#475569\" text-anchor=\"middle\">{} bp | GC {:.1}% | Circular</text>\n",
        cx, cy + 16.0, doc.len(), doc.gc_percent()
    ));
    svg.push_str("</svg>\n");
    svg
}

fn export_linear_plasmid_svg(
    doc: &PlasmidDoc,
    cuts: Option<&RestrictionAnalysisResult>,
    max_cuts_per_enzyme: usize,
    allowed_enzymes: Option<&HashSet<String>>,
) -> String {
    let w = 980.0_f64;
    let pad_l = 52.0_f64;
    let pad_r = 52.0_f64;
    let track_w = w - pad_l - pad_r;
    let n = doc.len().max(1) as f64;

    let grouped = cuts
        .map(|res| group_restriction_cuts(res, max_cuts_per_enzyme, allowed_enzymes))
        .unwrap_or_default();
    let lin_items: Vec<(usize, f64, String)> = grouped
        .iter()
        .map(|g| {
            let x = pad_l + (g.pos_0based as f64 / n) * track_w;
            (g.pos_0based, x, g.label.clone())
        })
        .collect();
    let placements = layout_linear_cut_labels(&lin_items, 6.1, 12.0, 12.0, w - 12.0, 10);
    let max_lane = placements.iter().map(|p| p.lane).max().unwrap_or(0);
    let top_space = 72.0 + ((max_lane + 1) as f64) * 18.0;
    let backbone_y = top_space.max(150.0);
    let h = backbone_y + 180.0;

    let mut svg = String::new();
    svg.push_str(&format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.0}\" height=\"{:.0}\" viewBox=\"0 0 {:.0} {:.0}\">\n",
        w, h, w, h
    ));
    svg.push_str("<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n");
    svg.push_str(&format!(
        "<text x=\"{:.1}\" y=\"28\" font-family=\"sans-serif\" font-size=\"16\" font-weight=\"700\" fill=\"#0f172a\">{} ({} bp | GC {:.1}% | {})</text>\n",
        pad_l,
        xml_escape(&doc.name),
        doc.len(),
        doc.gc_percent(),
        doc.topology.as_genbank_str()
    ));
    svg.push_str(&format!(
        "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#334155\" stroke-width=\"3\"/>\n",
        pad_l, backbone_y, pad_l + track_w, backbone_y
    ));

    // Ruler ticks
    let step = choose_tick_step(doc.len().max(1));
    let mut pos = 0usize;
    while pos <= doc.len() {
        let x = pad_l + (pos as f64 / n) * track_w;
        svg.push_str(&format!(
            "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#64748b\" stroke-width=\"1\"/>\n",
            x, backbone_y - 5.0, x, backbone_y + 8.0
        ));
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#64748b\" text-anchor=\"middle\">{}</text>\n",
            x, backbone_y + 22.0, if pos == 0 { 1 } else { pos }
        ));
        pos += step;
    }

    // Features
    for (idx, f) in doc.features.iter().enumerate() {
        if f.wraps_origin() {
            continue;
        }
        let x0 = pad_l + ((f.start_1based.saturating_sub(1)) as f64 / n) * track_w;
        let x1 = pad_l + (f.end_1based as f64 / n) * track_w;
        let rw = (x1 - x0).max(4.0);
        let y = backbone_y + 36.0 + ((idx % 4) as f64) * 28.0;
        svg.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"14\" rx=\"3\" fill=\"{}\"/>\n",
            x0, y, rw, f.color_hex()
        ));
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"sans-serif\" font-size=\"10\" fill=\"#0f172a\">{}</text>\n",
            x0, y - 2.0, xml_escape(&f.name)
        ));
    }

    // Collision-free restriction sites above backbone
    for pl in &placements {
        let y_top = backbone_y - 22.0 - (pl.lane as f64) * 18.0;
        if (pl.label_x - pl.cut_x).abs() > 1.5 {
            svg.push_str(&format!(
                "<polyline points=\"{:.1},{:.1} {:.1},{:.1} {:.1},{:.1}\" fill=\"none\" stroke=\"#94a3b8\" stroke-width=\"0.9\"/>\n",
                pl.cut_x,
                backbone_y,
                pl.cut_x,
                y_top + 6.0,
                pl.label_x,
                y_top + 6.0
            ));
        } else {
            svg.push_str(&format!(
                "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#94a3b8\" stroke-width=\"0.9\"/>\n",
                pl.cut_x, backbone_y, pl.cut_x, y_top + 6.0
            ));
        }
        svg.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"9.5\" fill=\"#0f172a\" text-anchor=\"middle\">{}</text>\n",
            pl.label_x,
            y_top + 1.0,
            xml_escape(&pl.label)
        ));
    }

    svg.push_str("</svg>\n");
    svg
}

pub fn choose_tick_step(len_bp: usize) -> usize {
    if len_bp <= 500 {
        100
    } else if len_bp <= 2000 {
        250
    } else if len_bp <= 6000 {
        500
    } else if len_bp <= 15000 {
        1000
    } else if len_bp <= 40000 {
        2500
    } else {
        5000
    }
}
