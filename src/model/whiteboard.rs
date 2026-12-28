use crate::bio::thermo::{calc_primer_tm, gc_clamp_5prime};
use crate::ko::thermo::pure_thermo;
use crate::model::iupac::{
    complement_seq, degeneracy_factor, gc_percent, is_valid_dna_char, reverse_complement,
    reverse_seq, sanitize_dna,
};
use crate::model::preferences::Preferences;
use crate::model::primer::PrimerStrand;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CardKind {
    Sequence,
    Primer,
    Note,
}

impl CardKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Sequence => "sequence",
            Self::Primer => "primer",
            Self::Note => "note",
        }
    }

    pub fn heading_tag(&self) -> &'static str {
        match self {
            Self::Sequence => "Sequence",
            Self::Primer => "Primer",
            Self::Note => "Note",
        }
    }

    pub fn label(&self, zh: bool) -> &'static str {
        match self {
            Self::Sequence => {
                if zh {
                    "序列卡片"
                } else {
                    "Sequence"
                }
            }
            Self::Primer => {
                if zh {
                    "引物卡片"
                } else {
                    "Primer"
                }
            }
            Self::Note => {
                if zh {
                    "文字便签"
                } else {
                    "Sticky Note"
                }
            }
        }
    }

    pub fn default_size(&self) -> (f32, f32) {
        match self {
            Self::Sequence => (360.0, 230.0),
            Self::Primer => (330.0, 225.0),
            Self::Note => (280.0, 175.0),
        }
    }

    pub fn from_str_loose(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "sequence" | "seq" | "dna" | "template" | "序列" => Some(Self::Sequence),
            "primer" | "oligo" | "引物" => Some(Self::Primer),
            "note" | "memo" | "sticky" | "text" | "便签" | "笔记" => Some(Self::Note),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CardColor {
    Default,
    Blue,
    Green,
    Amber,
    Red,
    Purple,
}

impl Default for CardColor {
    fn default() -> Self {
        Self::Default
    }
}

impl CardColor {
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Default => "default",
            Self::Blue => "blue",
            Self::Green => "green",
            Self::Amber => "amber",
            Self::Red => "red",
            Self::Purple => "purple",
        }
    }

    pub fn from_str_loose(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "blue" => Self::Blue,
            "green" | "teal" => Self::Green,
            "amber" | "yellow" | "orange" => Self::Amber,
            "red" | "rose" => Self::Red,
            "purple" | "violet" => Self::Purple,
            _ => Self::Default,
        }
    }

    pub const ALL: &'static [CardColor] = &[
        CardColor::Default,
        CardColor::Blue,
        CardColor::Green,
        CardColor::Amber,
        CardColor::Red,
        CardColor::Purple,
    ];
}

#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CardAnnotation {
    /// Primer purpose / role (e.g. "KO-1F upstream flank", "PCR-F", "Seq verify").
    pub purpose: String,
    /// Annealing temperature note (e.g. "60.5 °C").
    pub annealing_temp: String,
    /// Mutation site description (e.g. "c.123G>A (p.R41Q)").
    pub mutation_note: String,
}

impl CardAnnotation {
    pub fn is_empty(&self) -> bool {
        self.purpose.trim().is_empty()
            && self.annealing_temp.trim().is_empty()
            && self.mutation_note.trim().is_empty()
    }

    /// Format structured annotations into a single concise string suitable for Primer Database notes.
    pub fn format_db_notes(&self, fallback_body: &str) -> String {
        let mut parts = Vec::new();
        if !self.purpose.trim().is_empty() {
            parts.push(format!("Purpose: {}", self.purpose.trim()));
        }
        if !self.annealing_temp.trim().is_empty() {
            parts.push(format!("Ta: {}", self.annealing_temp.trim()));
        }
        if !self.mutation_note.trim().is_empty() {
            parts.push(format!("Mutation: {}", self.mutation_note.trim()));
        }
        if parts.is_empty() {
            let first = fallback_body
                .lines()
                .map(str::trim)
                .find(|l| !l.is_empty())
                .unwrap_or("Imported from Whiteboard (.md)");
            first.chars().take(120).collect()
        } else {
            parts.join(" | ")
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WhiteboardCard {
    pub id: String,
    pub kind: CardKind,
    pub title: String,
    pub x: f32,
    pub y: f32,
    pub width: f32,
    pub height: f32,
    pub color_tag: CardColor,
    pub strand: Option<PrimerStrand>,
    pub sequence: String,
    pub annotation: CardAnnotation,
    pub body: String,
}

impl WhiteboardCard {
    pub fn new(id: String, kind: CardKind, title: String, x: f32, y: f32) -> Self {
        let (width, height) = kind.default_size();
        let color_tag = match kind {
            CardKind::Sequence => CardColor::Green,
            CardKind::Primer => CardColor::Blue,
            CardKind::Note => CardColor::Amber,
        };
        let strand = match kind {
            CardKind::Primer => Some(PrimerStrand::Sense),
            _ => None,
        };
        Self {
            id,
            kind,
            title,
            x,
            y,
            width,
            height,
            color_tag,
            strand,
            sequence: String::new(),
            annotation: CardAnnotation::default(),
            body: String::new(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct WhiteboardEdge {
    pub from_id: String,
    pub to_id: String,
    pub label: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WhiteboardDoc {
    pub title: String,
    pub description: String,
    pub pan: [f32; 2],
    pub zoom: f32,
    pub cards: Vec<WhiteboardCard>,
    pub edges: Vec<WhiteboardEdge>,
    #[serde(skip)]
    pub file_path: Option<PathBuf>,
    #[serde(skip)]
    pub dirty: bool,
}

impl Default for WhiteboardDoc {
    fn default() -> Self {
        Self::demo_board()
    }
}

impl WhiteboardDoc {
    pub fn empty(title: impl Into<String>) -> Self {
        Self {
            title: title.into(),
            description: String::new(),
            pan: [0.0, 0.0],
            zoom: 1.0,
            cards: Vec::new(),
            edges: Vec::new(),
            file_path: None,
            dirty: false,
        }
    }

    /// Ready-to-explore whiteboard preloaded with the built-in TNF-alpha CDS demo and primers.
    pub fn demo_board() -> Self {
        let mut seq_card = WhiteboardCard::new(
            "c1".to_string(),
            CardKind::Sequence,
            "Sample_TNF_CDS".to_string(),
            440.0,
            70.0,
        );
        seq_card.sequence = "ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAGACAGGGGGGCCCCAGGGCTCCAGGCGGTGCTTGTTCCTCAGCCTCTTCTCCTTCCTGATCGTGGCAGGCGCCACCACGCTCTTCTGCCTGCTGCACTTTGGAGTGATCGGCCCCCAGAGGGAAGAGTTCCCCAGGGACCTCTCTCTAATCAGCCCTCTGGCCCAGGCAGTCAGATCATCTTCTCGAACCCCGAGTGACAAGCCTGTAGCCCATGTTGTAGCAAACCCTCAAGCTGAGGGGCAGCTCCAGTGGCTGAACCGCCGGGCCAATGCCCTCCTGGCCAATGGCGTGGAGCTGAGAGATAACCAGCTGGTGGTGCCATCAGAGGGCCTGTACCTCATCTACTCCCAGGTCCTCTTCAAGGGCCAAGGCTGCCCCTCCACCCATGTGCTCCTCACCCACACCATCAGCCGCATCGCCGTCTCCTACCAGACCAAGGTCAACCTCCTCTCTGCCATCAAGAGCCCCTGCCAGAGGGAGACCCCAGAGGGGGCTGAGGCCAAGCCCTGGTATGAGCCCATCTATCTGGGAGGGGTCTTCCAGCTGGAGAAGGGTGACCGACTCAGCGCTGAGATCAATCGGCCCGACTATCTCGACTTTGCCGAGTCTGGGCAGGTCTACTTTGGGATCATTGCCCTGTGA".to_string();
        seq_card.body = "Human TNF-alpha CDS (NCBI RefSeq NM_000594).\nDrag cards freely, highlight any fragment in the inspector to calculate live Tm or extract a primer card.".to_string();

        let mut fwd = WhiteboardCard::new(
            "c2".to_string(),
            CardKind::Primer,
            "TNF_Fwd_1".to_string(),
            50.0,
            60.0,
        );
        fwd.strand = Some(PrimerStrand::Sense);
        fwd.sequence = "ATGAGCACTGAAAGCATGATCC".to_string();
        fwd.annotation = CardAnnotation {
            purpose: "PCR-F (CDS 5' amplification)".to_string(),
            annealing_temp: "58.0 °C".to_string(),
            mutation_note: "Wild-type start codon region".to_string(),
        };
        fwd.body = "Forward primer targeting 5' start of TNF CDS.".to_string();

        let mut rev = WhiteboardCard::new(
            "c3".to_string(),
            CardKind::Primer,
            "TNF_Rev_1".to_string(),
            50.0,
            325.0,
        );
        rev.strand = Some(PrimerStrand::AntiSense);
        rev.color_tag = CardColor::Purple;
        rev.sequence = "TCACAGGGCAATGATCCCAAAG".to_string();
        rev.annotation = CardAnnotation {
            purpose: "PCR-R (CDS 3' amplification)".to_string(),
            annealing_temp: "58.0 °C".to_string(),
            mutation_note: "Wild-type stop codon region".to_string(),
        };
        rev.body = "Reverse primer (5'→3') complementary to 3' end of TNF CDS.".to_string();

        let mut note = WhiteboardCard::new(
            "c4".to_string(),
            CardKind::Note,
            "PCR Protocol Notes".to_string(),
            440.0,
            340.0,
        );
        note.body = "- Expected amplicon: 702 bp\n- Recommended Ta gradient: 56 / 58 / 60 °C\n- Edit this file directly in Obsidian, VS Code, or Notepad (standard .md format).".to_string();

        Self {
            title: "primerMAN Whiteboard".to_string(),
            description: "Bidirectional Markdown (.md) sequence & primer design canvas.".to_string(),
            pan: [0.0, 0.0],
            zoom: 1.0,
            cards: vec![seq_card, fwd, rev, note],
            edges: vec![
                WhiteboardEdge {
                    from_id: "c2".to_string(),
                    to_id: "c1".to_string(),
                    label: "5' Sense".to_string(),
                },
                WhiteboardEdge {
                    from_id: "c3".to_string(),
                    to_id: "c1".to_string(),
                    label: "3' Anti-sense".to_string(),
                },
                WhiteboardEdge {
                    from_id: "c2".to_string(),
                    to_id: "c3".to_string(),
                    label: "PCR pair (702 bp)".to_string(),
                },
                WhiteboardEdge {
                    from_id: "c1".to_string(),
                    to_id: "c4".to_string(),
                    label: "protocol".to_string(),
                },
            ],
            file_path: None,
            dirty: false,
        }
    }

    pub fn alloc_card_id(&self) -> String {
        let used: HashSet<&str> = self.cards.iter().map(|c| c.id.as_str()).collect();
        let mut n = self.cards.len() + 1;
        loop {
            let cand = format!("c{}", n);
            if !used.contains(cand.as_str()) {
                return cand;
            }
            n += 1;
        }
    }

    pub fn card_by_id(&self, id: &str) -> Option<&WhiteboardCard> {
        self.cards.iter().find(|c| c.id == id)
    }

    pub fn card_by_id_mut(&mut self, id: &str) -> Option<&mut WhiteboardCard> {
        self.cards.iter_mut().find(|c| c.id == id)
    }

    pub fn add_edge(&mut self, from_id: String, to_id: String, label: String) -> bool {
        if from_id == to_id {
            return false;
        }
        if self.card_by_id(&from_id).is_none() || self.card_by_id(&to_id).is_none() {
            return false;
        }
        if let Some(existing) = self
            .edges
            .iter_mut()
            .find(|e| e.from_id == from_id && e.to_id == to_id)
        {
            if !label.trim().is_empty() {
                existing.label = label.trim().to_string();
            }
            self.dirty = true;
            return true;
        }
        self.edges.push(WhiteboardEdge {
            from_id,
            to_id,
            label: label.trim().to_string(),
        });
        self.dirty = true;
        true
    }

    pub fn remove_card(&mut self, id: &str) -> bool {
        let before = self.cards.len();
        self.cards.retain(|c| c.id != id);
        if self.cards.len() != before {
            self.edges.retain(|e| e.from_id != id && e.to_id != id);
            self.dirty = true;
            true
        } else {
            false
        }
    }

    /// Arrange all cards cleanly on a non-overlapping 3-column grid.
    pub fn auto_layout(&mut self) {
        let cols = 3usize;
        let col_w = 400.0_f32;
        let row_gap = 42.0_f32;
        let mut col_y = [50.0_f32; 3];
        for (i, card) in self.cards.iter_mut().enumerate() {
            let col = i % cols;
            card.x = 50.0 + col as f32 * col_w;
            card.y = col_y[col];
            col_y[col] += card.height.max(160.0) + row_gap;
        }
        self.dirty = true;
    }

    /// Serialize the whiteboard into clean, human-readable standard Markdown
    /// compatible with Obsidian, VS Code, GitHub, and plain text editors.
    pub fn to_markdown(&self) -> String {
        let mut out = String::new();
        let title = if self.title.trim().is_empty() {
            "primerMAN Whiteboard"
        } else {
            self.title.trim()
        };
        out.push_str(&format!("# {}\n", title));
        out.push_str(&format!(
            "<!-- primerman-board: pan={:.1},{:.1} zoom={:.2} -->\n",
            self.pan[0], self.pan[1], self.zoom
        ));

        let desc = self.description.trim();
        if !desc.is_empty() {
            out.push('\n');
            out.push_str(desc);
            out.push('\n');
        }

        for card in &self.cards {
            out.push('\n');
            let card_title = if card.title.trim().is_empty() {
                card.id.as_str()
            } else {
                card.title.trim()
            };
            out.push_str(&format!(
                "## [{}] {}\n",
                card.kind.heading_tag(),
                card_title
            ));

            let strand_attr = match card.strand {
                Some(PrimerStrand::Sense) => " strand=sense",
                Some(PrimerStrand::AntiSense) => " strand=antisense",
                None => "",
            };
            out.push_str(&format!(
                "<!-- primerman-card: id={} type={} x={:.1} y={:.1} w={:.1} h={:.1} color={}{} -->\n",
                sanitize_id_token(&card.id),
                card.kind.as_str(),
                card.x,
                card.y,
                card.width,
                card.height,
                card.color_tag.as_str(),
                strand_attr,
            ));

            if !card.annotation.is_empty() {
                if !card.annotation.purpose.trim().is_empty() {
                    out.push_str(&format!("- **Purpose**: {}\n", card.annotation.purpose.trim()));
                }
                if !card.annotation.annealing_temp.trim().is_empty() {
                    out.push_str(&format!(
                        "- **Ta**: {}\n",
                        card.annotation.annealing_temp.trim()
                    ));
                }
                if !card.annotation.mutation_note.trim().is_empty() {
                    out.push_str(&format!(
                        "- **Mutation**: {}\n",
                        card.annotation.mutation_note.trim()
                    ));
                }
            }

            let seq_trimmed = card.sequence.trim();
            if !seq_trimmed.is_empty() {
                out.push_str("\n```dna\n");
                if seq_trimmed.len() > 80 && !seq_trimmed.contains('\n') {
                    for chunk in seq_trimmed.as_bytes().chunks(80) {
                        if let Ok(s) = std::str::from_utf8(chunk) {
                            out.push_str(s);
                            out.push('\n');
                        }
                    }
                } else {
                    out.push_str(seq_trimmed);
                    out.push('\n');
                }
                out.push_str("```\n");
            }

            let body = card.body.trim();
            if !body.is_empty() {
                out.push('\n');
                out.push_str(body);
                out.push('\n');
            }
        }

        if !self.edges.is_empty() {
            out.push_str("\n<!-- primerman-links\n");
            for e in &self.edges {
                let f = sanitize_id_token(&e.from_id);
                let t = sanitize_id_token(&e.to_id);
                if e.label.trim().is_empty() {
                    out.push_str(&format!("{} -> {}\n", f, t));
                } else {
                    out.push_str(&format!("{} -> {} : {}\n", f, t, e.label.trim()));
                }
            }
            out.push_str("-->\n");
        }

        out
    }

    /// Parse any standard Markdown file (either exported by primerMAN or hand-edited in
    /// Obsidian / VS Code / Notepad) into a draggable `WhiteboardDoc`.
    pub fn from_markdown(raw: &str) -> Self {
        let normalized = raw
            .strip_prefix('\u{feff}')
            .unwrap_or(raw)
            .replace("\r\n", "\n")
            .replace('\r', "\n");

        let lines: Vec<&str> = normalized.lines().collect();
        let mut idx = 0usize;

        let mut doc = Self::empty("primerMAN Whiteboard");

        // Optional YAML frontmatter (common in Obsidian notes)
        if lines.first().map(|l| l.trim()) == Some("---") {
            idx = 1;
            while idx < lines.len() && lines[idx].trim() != "---" {
                let line = lines[idx].trim();
                if let Some(rest) = line.strip_prefix("title:") {
                    let t = rest.trim().trim_matches('"').trim_matches('\'');
                    if !t.is_empty() {
                        doc.title = t.to_string();
                    }
                }
                idx += 1;
            }
            if idx < lines.len() {
                idx += 1; // skip closing ---
            }
        }

        // First pass: split into preamble lines and `##` sections (code-fence aware),
        // also extracting any `<!-- primerman-links ... -->` blocks.
        struct RawSection {
            heading: String,
            lines: Vec<String>,
        }

        let mut preamble: Vec<String> = Vec::new();
        let mut sections: Vec<RawSection> = Vec::new();
        let mut raw_edges: Vec<(String, String, String)> = Vec::new();

        let mut in_fence = false;
        let mut fence_char = '`';
        let mut in_links_comment = false;

        while idx < lines.len() {
            let line = lines[idx];
            let trimmed = line.trim();

            if in_links_comment {
                if let Some(end_pos) = trimmed.find("-->") {
                    let before = trimmed[..end_pos].trim();
                    if let Some(edge) = parse_edge_line(before) {
                        raw_edges.push(edge);
                    }
                    in_links_comment = false;
                } else if let Some(edge) = parse_edge_line(trimmed) {
                    raw_edges.push(edge);
                }
                idx += 1;
                continue;
            }

            if !in_fence && trimmed.starts_with("<!--") && trimmed.contains("primerman-links") {
                if let Some(end_pos) = trimmed.find("-->") {
                    // Single-line links comment
                    if let Some(after_kw) = trimmed[..end_pos].split("primerman-links").nth(1) {
                        for piece in after_kw.split(';') {
                            if let Some(edge) = parse_edge_line(piece.trim()) {
                                raw_edges.push(edge);
                            }
                        }
                    }
                } else {
                    in_links_comment = true;
                }
                idx += 1;
                continue;
            }

            if trimmed.starts_with("```") || trimmed.starts_with("~~~") {
                let fc = trimmed.chars().next().unwrap_or('`');
                if !in_fence {
                    in_fence = true;
                    fence_char = fc;
                } else if fc == fence_char {
                    in_fence = false;
                }
            }

            if !in_fence {
                if let Some(h2) = trimmed.strip_prefix("## ") {
                    sections.push(RawSection {
                        heading: h2.trim().to_string(),
                        lines: Vec::new(),
                    });
                    idx += 1;
                    continue;
                }
            }

            if let Some(sec) = sections.last_mut() {
                sec.lines.push(line.to_string());
            } else {
                preamble.push(line.to_string());
            }
            idx += 1;
        }

        // Parse preamble (H1 title, board comment, description)
        let mut desc_lines: Vec<String> = Vec::new();
        let mut saw_h1 = false;
        for line in &preamble {
            let t = line.trim();
            if !saw_h1 {
                if let Some(h1) = t.strip_prefix("# ") {
                    if !h1.trim().is_empty() {
                        doc.title = h1.trim().to_string();
                    }
                    saw_h1 = true;
                    continue;
                }
            }
            if t.starts_with("<!--") && t.contains("primerman-board:") && t.ends_with("-->") {
                parse_board_meta(t, &mut doc.pan, &mut doc.zoom);
                continue;
            }
            desc_lines.push(line.clone());
        }
        doc.description = trim_blank_lines(&desc_lines).join("\n");

        // If a plain Markdown file has no `##` sections at all, turn the preamble into one Note/Sequence card
        if sections.is_empty() && !doc.description.trim().is_empty() {
            sections.push(RawSection {
                heading: doc.title.clone(),
                lines: doc.description.lines().map(|s| s.to_string()).collect(),
            });
            doc.description.clear();
        }

        // Parse each `##` section into a WhiteboardCard
        let mut used_ids: HashSet<String> = HashSet::new();
        let mut needs_layout: Vec<usize> = Vec::new();
        let mut wikilink_candidates: Vec<(String, String)> = Vec::new();

        for (sec_i, sec) in sections.into_iter().enumerate() {
            let (tag_kind, clean_title) = strip_heading_tag(&sec.heading);
            let mut meta_id: Option<String> = None;
            let mut meta_kind: Option<CardKind> = None;
            let mut meta_x: Option<f32> = None;
            let mut meta_y: Option<f32> = None;
            let mut meta_w: Option<f32> = None;
            let mut meta_h: Option<f32> = None;
            let mut meta_color: Option<CardColor> = None;
            let mut meta_strand: Option<PrimerStrand> = None;

            let mut annotation = CardAnnotation::default();
            let mut seq_block: Option<String> = None;
            let mut body_lines: Vec<String> = Vec::new();

            let mut li = 0usize;
            while li < sec.lines.len() {
                let line = &sec.lines[li];
                let t = line.trim();

                // Coordinate / metadata HTML comment
                if t.starts_with("<!--") && t.contains("primerman-card:") && t.ends_with("-->") {
                    parse_card_meta(
                        t,
                        &mut meta_id,
                        &mut meta_kind,
                        &mut meta_x,
                        &mut meta_y,
                        &mut meta_w,
                        &mut meta_h,
                        &mut meta_color,
                        &mut meta_strand,
                    );
                    li += 1;
                    continue;
                }

                // Fenced code block (DNA / Primer sequence or regular code)
                if t.starts_with("```") || t.starts_with("~~~") {
                    let fc = t.chars().next().unwrap_or('`');
                    let lang = t.trim_start_matches(fc).trim().to_ascii_lowercase();
                    li += 1;
                    let mut block_lines = Vec::new();
                    while li < sec.lines.len() {
                        let cl = sec.lines[li].trim();
                        if cl.starts_with(fc) && cl.chars().all(|c| c == fc) && cl.len() >= 3 {
                            li += 1;
                            break;
                        }
                        block_lines.push(sec.lines[li].clone());
                        li += 1;
                    }
                    let joined = block_lines.join("\n");
                    let is_seq_lang = matches!(
                        lang.as_str(),
                        "dna" | "primer" | "seq" | "sequence" | "fasta" | "oligo"
                    );
                    let looks_dna = looks_like_dna_block(&joined);
                    if seq_block.is_none() && (is_seq_lang || (lang.is_empty() && looks_dna)) {
                        // Strip FASTA header lines if user pasted FASTA inside code fence
                        let raw_joined: String = block_lines
                            .iter()
                            .filter(|l| !l.trim_start().starts_with('>'))
                            .map(|l| l.trim())
                            .collect::<Vec<_>>()
                            .join("");
                        let cleaned = sanitize_dna(&raw_joined);
                        seq_block = Some(if cleaned.is_empty() { raw_joined } else { cleaned });
                    } else {
                        // Preserve non-DNA fenced code blocks inside body
                        let fence_str: String = std::iter::repeat(fc).take(3).collect();
                        body_lines.push(format!("{}{}", fence_str, lang));
                        body_lines.extend(block_lines);
                        body_lines.push(fence_str);
                    }
                    continue;
                }

                // Structured annotation bullet lines
                if let Some((field, val)) = parse_annotation_bullet(t) {
                    match field {
                        AnnotField::Purpose => {
                            if annotation.purpose.is_empty() {
                                annotation.purpose = val;
                                li += 1;
                                continue;
                            }
                        }
                        AnnotField::Ta => {
                            if annotation.annealing_temp.is_empty() {
                                annotation.annealing_temp = val;
                                li += 1;
                                continue;
                            }
                        }
                        AnnotField::Mutation => {
                            if annotation.mutation_note.is_empty() {
                                annotation.mutation_note = val;
                                li += 1;
                                continue;
                            }
                        }
                    }
                }

                body_lines.push(line.clone());
                li += 1;
            }

            let sequence = seq_block.unwrap_or_default();
            let body = trim_blank_lines(&body_lines).join("\n");

            // Infer CardKind if not specified explicitly
            let kind = meta_kind.or(tag_kind).unwrap_or_else(|| {
                if !sequence.is_empty() {
                    let clean_len = sanitize_dna(&sequence).len();
                    let lower_title = clean_title.to_ascii_lowercase();
                    if clean_len <= 80
                        || lower_title.contains("primer")
                        || lower_title.contains("引物")
                        || lower_title.ends_with("_f")
                        || lower_title.ends_with("_r")
                        || !annotation.is_empty()
                    {
                        CardKind::Primer
                    } else {
                        CardKind::Sequence
                    }
                } else {
                    CardKind::Note
                }
            });

            // Allocate unique stable ID
            let mut id = meta_id
                .map(|s| sanitize_id_token(&s))
                .filter(|s| !s.is_empty())
                .unwrap_or_else(|| format!("c{}", sec_i + 1));
            if used_ids.contains(&id) {
                let mut suffix = 2usize;
                while used_ids.contains(&format!("{}_{}", id, suffix)) {
                    suffix += 1;
                }
                id = format!("{}_{}", id, suffix);
            }
            used_ids.insert(id.clone());

            let (def_w, def_h) = kind.default_size();
            let has_coords = meta_x.is_some() && meta_y.is_some();
            let mut card = WhiteboardCard::new(
                id.clone(),
                kind,
                clean_title,
                meta_x.unwrap_or(0.0),
                meta_y.unwrap_or(0.0),
            );
            card.width = meta_w.unwrap_or(def_w).clamp(200.0, 900.0);
            card.height = meta_h.unwrap_or(def_h).clamp(120.0, 720.0);
            if let Some(c) = meta_color {
                card.color_tag = c;
            }
            card.strand = meta_strand.or(match kind {
                CardKind::Primer => Some(PrimerStrand::Sense),
                _ => None,
            });
            card.sequence = sequence;
            card.annotation = annotation;
            card.body = body;

            // Collect Obsidian [[Target]] wikilinks from card body as optional edges
            for target in extract_wikilinks(&card.body) {
                wikilink_candidates.push((id.clone(), target));
            }

            if !has_coords {
                needs_layout.push(doc.cards.len());
            }
            doc.cards.push(card);
        }

        // Auto-place any hand-written cards that lacked coordinates
        if !needs_layout.is_empty() {
            let max_existing_y = doc
                .cards
                .iter()
                .enumerate()
                .filter(|(i, _)| !needs_layout.contains(i))
                .map(|(_, c)| c.y + c.height)
                .fold(0.0_f32, f32::max);
            let start_y = if max_existing_y > 0.0 {
                max_existing_y + 50.0
            } else {
                50.0
            };
            let cols = 3usize;
            let mut col_y = [start_y; 3];
            for (k, card_idx) in needs_layout.into_iter().enumerate() {
                let col = k % cols;
                let card = &mut doc.cards[card_idx];
                card.x = 50.0 + col as f32 * 400.0;
                card.y = col_y[col];
                col_y[col] += card.height + 42.0;
            }
        }

        // Resolve edges by ID or case-insensitive title (with or without tag prefix)
        let mut title_to_id: HashMap<String, String> = HashMap::new();
        for c in &doc.cards {
            title_to_id.insert(c.id.to_ascii_lowercase(), c.id.clone());
            title_to_id.insert(c.title.trim().to_ascii_lowercase(), c.id.clone());
        }

        for (from_raw, to_raw, label) in raw_edges {
            let f = resolve_card_ref(&title_to_id, &from_raw);
            let t = resolve_card_ref(&title_to_id, &to_raw);
            if let (Some(fid), Some(tid)) = (f, t) {
                doc.add_edge(fid, tid, label);
            }
        }

        for (from_id, target_title) in wikilink_candidates {
            if let Some(tid) = resolve_card_ref(&title_to_id, &target_title) {
                if !doc
                    .edges
                    .iter()
                    .any(|e| e.from_id == from_id && e.to_id == tid)
                {
                    doc.add_edge(from_id, tid, "ref".to_string());
                }
            }
        }

        doc.dirty = false;
        doc
    }

    pub fn load_from_file(path: &Path) -> Result<Self, String> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| format!("Failed to read Markdown whiteboard: {}", e))?;
        let mut doc = Self::from_markdown(&text);
        doc.file_path = Some(path.to_path_buf());
        doc.dirty = false;
        Ok(doc)
    }

    pub fn save_to_file(&mut self, path: &Path) -> Result<(), String> {
        let md = self.to_markdown();
        std::fs::write(path, md)
            .map_err(|e| format!("Failed to write Markdown whiteboard: {}", e))?;
        self.file_path = Some(path.to_path_buf());
        self.dirty = false;
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Quick Sequence Transforms & Live Thermodynamic Metrics
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeqTransformOp {
    ReverseComplement,
    Complement,
    Reverse,
    UppercaseClean,
}

/// Apply a one-click DNA transformation directly via primerMAN's `iupac` module.
pub fn transform_dna_fragment(input: &str, op: SeqTransformOp) -> String {
    let clean = sanitize_dna(input);
    match op {
        SeqTransformOp::ReverseComplement => reverse_complement(&clean),
        SeqTransformOp::Complement => complement_seq(&clean),
        SeqTransformOp::Reverse => reverse_seq(&clean),
        SeqTransformOp::UppercaseClean => clean,
    }
}

/// Safely extract a substring by character indices (UTF-8 safe for mixed CJK + ASCII text).
pub fn slice_char_range(text: &str, start_char: usize, end_char: usize) -> String {
    let lo = start_char.min(end_char);
    let hi = start_char.max(end_char);
    if lo == hi {
        return String::new();
    }
    text.chars().skip(lo).take(hi - lo).collect()
}

/// Safely replace a character-index span inside `text` with `replacement`.
pub fn replace_char_range(
    text: &str,
    start_char: usize,
    end_char: usize,
    replacement: &str,
) -> String {
    let lo = start_char.min(end_char);
    let hi = start_char.max(end_char);
    let prefix: String = text.chars().take(lo).collect();
    let suffix: String = text.chars().skip(hi).collect();
    format!("{}{}{}", prefix, replacement, suffix)
}

#[derive(Debug, Clone)]
pub struct LiveOligoMetrics {
    pub clean_seq: String,
    pub length: usize,
    pub gc_percent: f64,
    pub tm_breslauer: f64,
    /// `None` when length < 2 or sequence contains degenerate IUPAC bases unsupported by SantaLucia 4-base table.
    pub tm_santalucia: Option<f64>,
    pub gc_clamp_5p: usize,
    pub degeneracy: u64,
}

impl LiveOligoMetrics {
    /// Suggested PCR annealing temperature (~3 °C below SantaLucia Tm, falling back to Breslauer Tm).
    pub fn suggested_ta_c(&self) -> Option<f64> {
        if self.length < 8 {
            return None;
        }
        let base_tm = self.tm_santalucia.unwrap_or(self.tm_breslauer);
        if base_tm <= 0.0 || !base_tm.is_finite() {
            return None;
        }
        Some((base_tm - 3.0).clamp(42.0, 72.0))
    }
}

/// Compute real-time Length, GC%, Breslauer (1986) Tm, and SantaLucia (1998) Tm
/// directly via primerMAN's built-in pure-Rust thermodynamic engines.
pub fn compute_live_metrics(raw_seq: &str, prefs: &Preferences) -> LiveOligoMetrics {
    let clean_seq = sanitize_dna(raw_seq);
    let length = clean_seq.len();
    let gc = gc_percent(&clean_seq);
    let tm_breslauer = if length >= 2 {
        calc_primer_tm(&clean_seq, prefs)
    } else {
        0.0
    };
    let all_acgt = length >= 2
        && clean_seq
            .bytes()
            .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'));
    let tm_santalucia = if all_acgt {
        let na_mm = prefs.monovalent_ion_mm.max(1.0);
        let tm = pure_thermo::tm(&clean_seq, na_mm, 50e-9);
        if tm.is_finite() && tm > -50.0 {
            Some(tm)
        } else {
            None
        }
    } else {
        None
    };
    let gc_clamp_5p = gc_clamp_5prime(&clean_seq);
    let degeneracy = degeneracy_factor(&clean_seq);
    LiveOligoMetrics {
        clean_seq,
        length,
        gc_percent: gc,
        tm_breslauer,
        tm_santalucia,
        gc_clamp_5p,
        degeneracy,
    }
}

// ---------------------------------------------------------------------------
// Internal Markdown Parsing Helpers
// ---------------------------------------------------------------------------

enum AnnotField {
    Purpose,
    Ta,
    Mutation,
}

fn sanitize_id_token(s: &str) -> String {
    let cleaned: String = s
        .chars()
        .filter(|c| c.is_ascii_alphanumeric() || *c == '_' || *c == '-')
        .collect();
    if cleaned.is_empty() {
        "card".to_string()
    } else {
        cleaned
    }
}

fn resolve_card_ref(title_to_id: &HashMap<String, String>, raw: &str) -> Option<String> {
    let key = raw.trim().to_ascii_lowercase();
    if let Some(id) = title_to_id.get(&key) {
        return Some(id.clone());
    }
    let (_, stripped) = strip_heading_tag(raw);
    title_to_id.get(&stripped.trim().to_ascii_lowercase()).cloned()
}

fn classify_heading_prefix(tag: &str) -> Option<CardKind> {
    if let Some(k) = CardKind::from_str_loose(tag) {
        return Some(k);
    }
    match tag.trim().to_ascii_lowercase().as_str() {
        "模板序列" | "目标序列" | "参考序列" | "dna序列" | "dna 序列" => Some(CardKind::Sequence),
        "上游引物" | "下游引物" | "点突变引物" | "正向引物" | "反向引物" | "测序引物" => {
            Some(CardKind::Primer)
        }
        "实验备忘" | "实验备注" | "备注" | "笔记" | "文字便签" => Some(CardKind::Note),
        _ => None,
    }
}

fn strip_heading_tag(heading: &str) -> (Option<CardKind>, String) {
    let h = heading.trim();
    if let Some(rest) = h.strip_prefix('[') {
        if let Some(close) = rest.find(']') {
            let tag = &rest[..close];
            if let Some(kind) = classify_heading_prefix(tag) {
                let title = rest[close + 1..].trim();
                let final_title = if title.is_empty() {
                    h.to_string()
                } else {
                    title.to_string()
                };
                return (Some(kind), final_title);
            }
        }
    }
    if let Some((prefix, rest)) = h.split_once(':').or_else(|| h.split_once('：')) {
        if let Some(kind) = classify_heading_prefix(prefix) {
            let title = rest.trim();
            if !title.is_empty() {
                return (Some(kind), title.to_string());
            }
        }
    }
    (None, h.to_string())
}

fn parse_board_meta(comment: &str, pan: &mut [f32; 2], zoom: &mut f32) {
    let inner = comment
        .trim()
        .trim_start_matches("<!--")
        .trim_end_matches("-->")
        .trim();
    let Some(rest) = inner.strip_prefix("primerman-board:") else {
        return;
    };
    for tok in rest.split(|c: char| c.is_whitespace() || c == ';') {
        if tok.is_empty() {
            continue;
        }
        if let Some((k, v)) = tok.split_once('=') {
            match k {
                "pan" => {
                    if let Some((xs, ys)) = v.split_once(',') {
                        if let (Ok(x), Ok(y)) = (xs.parse::<f32>(), ys.parse::<f32>()) {
                            *pan = [x, y];
                        }
                    }
                }
                "pan_x" => {
                    if let Ok(x) = v.parse::<f32>() {
                        pan[0] = x;
                    }
                }
                "pan_y" => {
                    if let Ok(y) = v.parse::<f32>() {
                        pan[1] = y;
                    }
                }
                "zoom" => {
                    if let Ok(z) = v.parse::<f32>() {
                        *zoom = z.clamp(0.35, 2.5);
                    }
                }
                _ => {}
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn parse_card_meta(
    comment: &str,
    id: &mut Option<String>,
    kind: &mut Option<CardKind>,
    x: &mut Option<f32>,
    y: &mut Option<f32>,
    w: &mut Option<f32>,
    h: &mut Option<f32>,
    color: &mut Option<CardColor>,
    strand: &mut Option<PrimerStrand>,
) {
    let inner = comment
        .trim()
        .trim_start_matches("<!--")
        .trim_end_matches("-->")
        .trim();
    let Some(rest) = inner.strip_prefix("primerman-card:") else {
        return;
    };
    for tok in rest.split(|c: char| c.is_whitespace() || c == ';') {
        if tok.is_empty() {
            continue;
        }
        if let Some((k, v)) = tok.split_once('=') {
            match k {
                "id" => *id = Some(v.to_string()),
                "type" | "kind" => *kind = CardKind::from_str_loose(v),
                "x" => *x = v.parse::<f32>().ok(),
                "y" => *y = v.parse::<f32>().ok(),
                "w" | "width" => *w = v.parse::<f32>().ok(),
                "h" | "height" => *h = v.parse::<f32>().ok(),
                "color" => *color = Some(CardColor::from_str_loose(v)),
                "strand" => {
                    *strand = match v.to_ascii_lowercase().as_str() {
                        "sense" | "f" | "fwd" | "+" => Some(PrimerStrand::Sense),
                        "antisense" | "anti-sense" | "r" | "rev" | "-" => {
                            Some(PrimerStrand::AntiSense)
                        }
                        _ => None,
                    };
                }
                _ => {}
            }
        }
    }
}

fn parse_annotation_bullet(trimmed: &str) -> Option<(AnnotField, String)> {
    let rest = trimmed
        .strip_prefix("- ")
        .or_else(|| trimmed.strip_prefix("* "))?;
    let rest = rest.trim();
    // Split on ':' or '：'
    let (raw_key, raw_val) = rest
        .split_once(':')
        .or_else(|| rest.split_once('：'))?;
    let key = raw_key
        .trim()
        .trim_matches('*')
        .trim_matches('_')
        .trim()
        .to_ascii_lowercase();
    let val = raw_val.trim().to_string();
    match key.as_str() {
        "purpose"
        | "role"
        | "用途"
        | "引物用途"
        | "用途 / purpose"
        | "purpose / 用途" => Some((AnnotField::Purpose, val)),
        "ta"
        | "annealing"
        | "annealing temp"
        | "annealing temperature"
        | "退火温度"
        | "退火温度 / ta"
        | "ta / 退火温度" => Some((AnnotField::Ta, val)),
        "mutation"
        | "mutation site"
        | "mut"
        | "突变"
        | "突变位点"
        | "突变位点说明"
        | "突变位点 / mutation"
        | "mutation / 突变位点" => Some((AnnotField::Mutation, val)),
        _ => None,
    }
}

fn parse_edge_line(line: &str) -> Option<(String, String, String)> {
    let t = line.trim();
    if t.is_empty() || t.starts_with('#') {
        return None;
    }
    let (left, right) = t.split_once("->")?;
    let from = left.trim().to_string();
    let (to, label) = if let Some((to_part, lbl_part)) = right
        .split_once(':')
        .or_else(|| right.split_once('|'))
    {
        (to_part.trim().to_string(), lbl_part.trim().to_string())
    } else {
        (right.trim().to_string(), String::new())
    };
    if from.is_empty() || to.is_empty() {
        None
    } else {
        Some((from, to, label))
    }
}

fn looks_like_dna_block(text: &str) -> bool {
    let mut non_ws = 0usize;
    let mut dna_chars = 0usize;
    for line in text.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with('>') {
            continue;
        }
        for c in t.chars() {
            if c.is_ascii_whitespace() || c.is_ascii_digit() || c == '-' {
                continue;
            }
            non_ws += 1;
            if is_valid_dna_char(c) {
                dna_chars += 1;
            }
        }
    }
    non_ws >= 6 && (dna_chars as f64 / non_ws as f64) >= 0.85
}

fn extract_wikilinks(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut rest = text;
    while let Some(start) = rest.find("[[") {
        let after = &rest[start + 2..];
        if let Some(end) = after.find("]]") {
            let inner = &after[..end];
            let target = inner.split('|').next().unwrap_or(inner).trim();
            if !target.is_empty() {
                out.push(target.to_string());
            }
            rest = &after[end + 2..];
        } else {
            break;
        }
    }
    out
}

fn trim_blank_lines(lines: &[String]) -> Vec<String> {
    let start = lines.iter().position(|l| !l.trim().is_empty()).unwrap_or(lines.len());
    let end = lines
        .iter()
        .rposition(|l| !l.trim().is_empty())
        .map(|i| i + 1)
        .unwrap_or(start);
    lines[start..end].to_vec()
}

// ===========================================================================
// Sequence Search across Whiteboard Cards & Freeform Markdown DNA Blocks
// ===========================================================================

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SeqSearchHit {
    pub start_1based: usize,
    pub end_1based: usize,
    pub strand: PrimerStrand,
    pub mismatches: usize,
    pub matched_seq: String,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CardSearchMatch {
    pub card_id: String,
    pub card_title: String,
    pub card_kind: CardKind,
    pub seq_len: usize,
    pub hits: Vec<SeqSearchHit>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MdBlockSearchMatch {
    pub block_idx: usize,
    pub label: String,
    pub seq_len: usize,
    pub hits: Vec<SeqSearchHit>,
}

/// Search a DNA subsequence (supporting IUPAC degeneracy codes, optional mismatch tolerance,
/// and optional reverse-complement strand search) inside `target_dna`.
pub fn search_dna_subsequence(
    target_dna: &str,
    query_dna: &str,
    max_mismatches: usize,
    search_rc: bool,
) -> Vec<SeqSearchHit> {
    let target = sanitize_dna(target_dna);
    let query = sanitize_dna(query_dna);
    let qlen = query.len();
    if qlen == 0 || target.len() < qlen {
        return Vec::new();
    }
    let tb = target.as_bytes();
    let qb = query.as_bytes();
    let max_hits = 200usize;
    let mut hits = Vec::new();

    for i in 0..=(tb.len() - qlen) {
        let mut mm = 0usize;
        for k in 0..qlen {
            if !crate::model::iupac::pattern_matches(tb[i + k], qb[k]) {
                mm += 1;
                if mm > max_mismatches {
                    break;
                }
            }
        }
        if mm <= max_mismatches {
            hits.push(SeqSearchHit {
                start_1based: i + 1,
                end_1based: i + qlen,
                strand: PrimerStrand::Sense,
                mismatches: mm,
                matched_seq: target[i..i + qlen].to_string(),
            });
            if hits.len() >= max_hits {
                break;
            }
        }
    }

    if search_rc && hits.len() < max_hits {
        let rc_q = reverse_complement(&query);
        let rqb = rc_q.as_bytes();
        // Avoid duplicating identical hits if query is palindromic
        let is_pal = rc_q == query;
        if !is_pal {
            for i in 0..=(tb.len() - qlen) {
                let mut mm = 0usize;
                for k in 0..qlen {
                    if !crate::model::iupac::pattern_matches(tb[i + k], rqb[k]) {
                        mm += 1;
                        if mm > max_mismatches {
                            break;
                        }
                    }
                }
                if mm <= max_mismatches {
                    hits.push(SeqSearchHit {
                        start_1based: i + 1,
                        end_1based: i + qlen,
                        strand: PrimerStrand::AntiSense,
                        mismatches: mm,
                        matched_seq: target[i..i + qlen].to_string(),
                    });
                    if hits.len() >= max_hits {
                        break;
                    }
                }
            }
        }
    }

    hits.sort_by_key(|h| (h.mismatches, h.start_1based, h.strand == PrimerStrand::AntiSense));
    hits
}

/// Search DNA subsequence matches across all cards on a `WhiteboardDoc`.
pub fn search_whiteboard_cards(
    doc: &WhiteboardDoc,
    query_dna: &str,
    max_mismatches: usize,
    search_rc: bool,
) -> Vec<CardSearchMatch> {
    let q = sanitize_dna(query_dna);
    if q.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::new();
    for card in &doc.cards {
        let target = if !card.sequence.trim().is_empty() {
            sanitize_dna(&card.sequence)
        } else if looks_like_dna_block(&card.body) {
            sanitize_dna(&card.body)
        } else {
            String::new()
        };
        if target.len() < q.len() {
            continue;
        }
        let hits = search_dna_subsequence(&target, &q, max_mismatches, search_rc);
        if !hits.is_empty() {
            out.push(CardSearchMatch {
                card_id: card.id.clone(),
                card_title: card.title.clone(),
                card_kind: card.kind,
                seq_len: target.len(),
                hits,
            });
        }
    }
    out
}

/// Search DNA subsequence matches across all DNA code blocks and standalone DNA paragraphs in Markdown.
pub fn search_markdown_dna_blocks(
    md: &str,
    query_dna: &str,
    max_mismatches: usize,
    search_rc: bool,
) -> Vec<MdBlockSearchMatch> {
    let q = sanitize_dna(query_dna);
    if q.is_empty() {
        return Vec::new();
    }
    let blocks = crate::model::md_note::parse_markdown_blocks(md);
    let mut out = Vec::new();
    let mut seq_idx = 0usize;
    for blk in blocks {
        match blk {
            crate::model::md_note::MdBlock::CodeBlock {
                lang,
                content,
                is_dna,
                block_index,
            } => {
                if is_dna || crate::model::md_note::looks_like_dna_fragment(&content) {
                    let clean = crate::model::md_note::extract_primary_dna_from_block(&content);
                    if clean.len() >= q.len() {
                        let hits = search_dna_subsequence(&clean, &q, max_mismatches, search_rc);
                        if !hits.is_empty() {
                            let tag = if lang.trim().is_empty() {
                                "dna"
                            } else {
                                lang.trim()
                            };
                            out.push(MdBlockSearchMatch {
                                block_idx: block_index,
                                label: format!("Block #{} ({})", block_index + 1, tag),
                                seq_len: clean.len(),
                                hits,
                            });
                        }
                    }
                }
            }
            crate::model::md_note::MdBlock::Paragraph {
                standalone_dna: Some((clean, _, _)),
                ..
            } => {
                seq_idx += 1;
                if clean.len() >= q.len() {
                    let hits = search_dna_subsequence(&clean, &q, max_mismatches, search_rc);
                    if !hits.is_empty() {
                        out.push(MdBlockSearchMatch {
                            block_idx: 1000 + seq_idx,
                            label: format!("DNA 段落 #{}", seq_idx),
                            seq_len: clean.len(),
                            hits,
                        });
                    }
                }
            }
            _ => {}
        }
    }
    out
}

// ===========================================================================
// Automatic PCR Summary Card when 2 Primer Cards link to a Sequence Card
// ===========================================================================

#[derive(Debug, Clone, PartialEq)]
pub struct AutoPcrSummary {
    pub seq_card_id: String,
    pub primer_a_id: String,
    pub primer_b_id: String,
    pub summary_card_id: String,
    pub product_len: Option<usize>,
    pub ta_recommended_c: f64,
    pub tm_a_c: f64,
    pub tm_b_c: f64,
}

/// Locate a primer binding site on `template` (supporting exact match, <=2 mismatches,
/// and 3' annealing cores for tailed homology/restriction primers).
/// Returns `(start_1based, end_1based, strand, tail_5p_len, mismatches)`.
fn find_primer_binding_on_template(
    template: &str,
    primer: &str,
) -> Option<(usize, usize, PrimerStrand, usize, usize)> {
    let tpl = sanitize_dna(template);
    let pr = sanitize_dna(primer);
    if tpl.len() < 10 || pr.len() < 10 {
        return None;
    }

    // 1. Full-length exact match, then up to 2 mismatches
    for max_mm in [0usize, 2usize] {
        let hits = search_dna_subsequence(&tpl, &pr, max_mm, true);
        if let Some(h) = hits.first() {
            return Some((h.start_1based, h.end_1based, h.strand, 0, h.mismatches));
        }
    }

    // 2. 3'-anchored annealing core (for primers with 5' homology / enzyme tails)
    let min_core = 14usize;
    if pr.len() > min_core {
        for core_len in (min_core..pr.len()).rev() {
            let core = &pr[pr.len() - core_len..];
            let hits = search_dna_subsequence(&tpl, core, 0, true);
            if let Some(h) = hits.first() {
                return Some((
                    h.start_1based,
                    h.end_1based,
                    h.strand,
                    pr.len() - core_len,
                    0,
                ));
            }
        }
        for core_len in (16usize.min(pr.len())..pr.len()).rev() {
            let core = &pr[pr.len() - core_len..];
            let hits = search_dna_subsequence(&tpl, core, 1, true);
            if let Some(h) = hits.first() {
                return Some((
                    h.start_1based,
                    h.end_1based,
                    h.strand,
                    pr.len() - core_len,
                    h.mismatches,
                ));
            }
        }
    }

    None
}

impl WhiteboardDoc {
    /// When 2 or more `CardKind::Primer` cards are connected directly to `seq_card_id`
    /// (`CardKind::Sequence`), automatically create or update an Amber summary `CardKind::Note`
    /// card containing the recommended annealing temperature (Ta) and expected PCR product size (bp).
    pub fn sync_pcr_summary_for_sequence(
        &mut self,
        seq_card_id: &str,
        prefs: &Preferences,
    ) -> Option<AutoPcrSummary> {
        let seq_card = self.card_by_id(seq_card_id)?.clone();
        if seq_card.kind != CardKind::Sequence {
            return None;
        }
        let template = sanitize_dna(&seq_card.sequence);
        if template.len() < 20 {
            return None;
        }

        // Gather distinct connected Primer cards preserving edge connection order
        let mut connected_ids: Vec<String> = Vec::new();
        for e in &self.edges {
            let other = if e.from_id == seq_card_id {
                Some(&e.to_id)
            } else if e.to_id == seq_card_id {
                Some(&e.from_id)
            } else {
                None
            };
            if let Some(oid) = other {
                if !connected_ids.contains(oid) {
                    if let Some(c) = self.card_by_id(oid) {
                        if c.kind == CardKind::Primer && sanitize_dna(&c.sequence).len() >= 10 {
                            connected_ids.push(oid.clone());
                        }
                    }
                }
            }
        }
        if connected_ids.len() < 2 {
            return None;
        }

        // Evaluate binding sites for each connected primer
        let mut infos: Vec<(WhiteboardCard, String, Option<(usize, usize, PrimerStrand, usize, usize)>)> =
            Vec::with_capacity(connected_ids.len());
        for pid in &connected_ids {
            if let Some(pc) = self.card_by_id(pid).cloned() {
                let pseq = sanitize_dna(&pc.sequence);
                let bind = find_primer_binding_on_template(&template, &pseq);
                infos.push((pc, pseq, bind));
            }
        }

        // Prefer the most recently connected opposite-strand pair forming a valid amplicon
        let mut best_pair: Option<(usize, usize, usize, usize, usize, usize, usize)> = None;
        // (i_fwd, i_rev, s_f, e_r, tail_f, tail_r, product_len)
        for i in (0..infos.len()).rev() {
            for j in (0..infos.len()).rev() {
                if i == j {
                    continue;
                }
                if let (Some((sf, _ef, st_f, tf, _)), Some((_sr, er, st_r, tr, _))) =
                    (infos[i].2, infos[j].2)
                {
                    if st_f == PrimerStrand::Sense
                        && st_r == PrimerStrand::AntiSense
                        && sf <= er
                    {
                        let plen = (er - sf + 1) + tf + tr;
                        best_pair = Some((i, j, sf, er, tf, tr, plen));
                        break;
                    }
                }
            }
            if best_pair.is_some() {
                break;
            }
        }

        let (idx_a, idx_b, product_info) = if let Some((ifwd, irev, sf, er, tf, tr, plen)) = best_pair
        {
            (ifwd, irev, Some((sf, er, tf, tr, plen)))
        } else {
            (infos.len() - 2, infos.len() - 1, None)
        };

        let (card_a, seq_a, bind_a) = &infos[idx_a];
        let (card_b, seq_b, bind_b) = &infos[idx_b];

        // Compute Tm using template-annealing core when primer carries a 5' tail
        let core_a = match bind_a {
            Some((_, _, _, tail, _)) if *tail > 0 && *tail < seq_a.len() => &seq_a[*tail..],
            _ => seq_a.as_str(),
        };
        let core_b = match bind_b {
            Some((_, _, _, tail, _)) if *tail > 0 && *tail < seq_b.len() => &seq_b[*tail..],
            _ => seq_b.as_str(),
        };
        let ma = compute_live_metrics(core_a, prefs);
        let mb = compute_live_metrics(core_b, prefs);
        let tm_a = ma.tm_santalucia.unwrap_or(ma.tm_breslauer);
        let tm_b = mb.tm_santalucia.unwrap_or(mb.tm_breslauer);
        let ta_rec = tm_a.min(tm_b) - 3.0;
        let delta_tm = (tm_a - tm_b).abs();

        let (title, body, edge_lbl, product_len) = if let Some((sf, er, tf, tr, plen)) = product_info
        {
            let amp_gc = gc_percent(&template[sf - 1..er]);
            let tail_note = if tf > 0 || tr > 0 {
                format!("（含5'尾: F+{} nt / R+{} nt）", tf, tr)
            } else {
                String::new()
            };
            let title = format!(
                "📊 PCR 总结: {} ({} bp | Ta {:.1}°C)",
                seq_card.title, plen, ta_rec
            );
            let body = format!(
                "模板序列: {} ({} bp)\n片段大小: {} bp{}\n扩增区间: {}..{} bp (GC {:.1}%)\n推荐退火温度 (Ta): {:.1} °C  (ΔTm = {:.1} °C)\n\n引物 F: {} | {} nt | Tm {:.1} °C\n引物 R: {} | {} nt | Tm {:.1} °C",
                seq_card.title,
                template.len(),
                plen,
                tail_note,
                sf,
                er,
                amp_gc,
                ta_rec,
                delta_tm,
                card_a.title,
                seq_a.len(),
                tm_a,
                card_b.title,
                seq_b.len(),
                tm_b,
            );
            (
                title,
                body,
                format!("{} bp | Ta {:.1}°C", plen, ta_rec),
                Some(plen),
            )
        } else {
            let title = format!(
                "📊 PCR 总结: {} (Ta {:.1}°C)",
                seq_card.title, ta_rec
            );
            let body = format!(
                "模板序列: {} ({} bp)\n片段大小: 未匹配到相对链有效扩增区（请核对引物方向/序列）\n推荐退火温度 (Ta): {:.1} °C  (ΔTm = {:.1} °C)\n\n引物 A: {} | {} nt | Tm {:.1} °C\n引物 B: {} | {} nt | Tm {:.1} °C",
                seq_card.title,
                template.len(),
                ta_rec,
                delta_tm,
                card_a.title,
                seq_a.len(),
                tm_a,
                card_b.title,
                seq_b.len(),
                tm_b,
            );
            (title, body, format!("Ta {:.1}°C", ta_rec), None)
        };

        let marker = format!("[AutoPCR:{}]", seq_card_id);
        let summary_id = if let Some(existing) = self
            .cards
            .iter_mut()
            .find(|c| c.annotation.purpose.contains(&marker))
        {
            existing.title = title;
            existing.color_tag = CardColor::Amber;
            existing.annotation.purpose = format!("{} {} + {}", marker, card_a.title, card_b.title);
            existing.annotation.annealing_temp = format!("{:.1} °C", ta_rec);
            existing.body = body;
            existing.id.clone()
        } else {
            let sid = self.alloc_card_id();
            let mut sc = WhiteboardCard::new(
                sid.clone(),
                CardKind::Note,
                title,
                seq_card.x,
                seq_card.y + seq_card.height + 56.0,
            );
            sc.width = 390.0;
            sc.height = 225.0;
            sc.color_tag = CardColor::Amber;
            sc.annotation = CardAnnotation {
                purpose: format!("{} {} + {}", marker, card_a.title, card_b.title),
                annealing_temp: format!("{:.1} °C", ta_rec),
                mutation_note: String::new(),
            };
            sc.body = body;
            self.cards.push(sc);
            sid
        };

        // Ensure edges from sequence + both primers point to the summary card (updating labels)
        if let Some(e) = self
            .edges
            .iter_mut()
            .find(|e| e.from_id == seq_card_id && e.to_id == summary_id)
        {
            e.label = edge_lbl;
        } else {
            self.add_edge(seq_card_id.to_string(), summary_id.clone(), edge_lbl);
        }
        self.add_edge(card_a.id.clone(), summary_id.clone(), "F".to_string());
        self.add_edge(card_b.id.clone(), summary_id.clone(), "R".to_string());
        self.dirty = true;

        Some(AutoPcrSummary {
            seq_card_id: seq_card_id.to_string(),
            primer_a_id: card_a.id.clone(),
            primer_b_id: card_b.id.clone(),
            summary_card_id: summary_id,
            product_len,
            ta_recommended_c: ta_rec,
            tm_a_c: tm_a,
            tm_b_c: tm_b,
        })
    }
}
