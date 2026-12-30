use crate::model::iupac::{complement_seq, is_valid_dna_char, reverse_complement, sanitize_dna};
use crate::model::preferences::Preferences;
use crate::model::whiteboard::{compute_live_metrics, replace_char_range, slice_char_range};
use serde::{Deserialize, Serialize};

/// Highlight color palette for inline Markdown annotations (`==text==<!-- @note(color): ... -->`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum HighlightColor {
    Yellow,
    Green,
    Blue,
    Red,
    Purple,
}

impl Default for HighlightColor {
    fn default() -> Self {
        Self::Yellow
    }
}

impl HighlightColor {
    pub const ALL: &'static [HighlightColor] = &[
        HighlightColor::Yellow,
        HighlightColor::Green,
        HighlightColor::Blue,
        HighlightColor::Red,
        HighlightColor::Purple,
    ];

    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Yellow => "yellow",
            Self::Green => "green",
            Self::Blue => "blue",
            Self::Red => "red",
            Self::Purple => "purple",
        }
    }

    pub fn label(&self, zh: bool) -> &'static str {
        match self {
            Self::Yellow => {
                if zh {
                    "黄色"
                } else {
                    "Yellow"
                }
            }
            Self::Green => {
                if zh {
                    "绿色"
                } else {
                    "Green"
                }
            }
            Self::Blue => {
                if zh {
                    "蓝色"
                } else {
                    "Blue"
                }
            }
            Self::Red => {
                if zh {
                    "红色"
                } else {
                    "Red"
                }
            }
            Self::Purple => {
                if zh {
                    "紫色"
                } else {
                    "Purple"
                }
            }
        }
    }

    pub fn from_str_loose(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "green" | "teal" | "绿" | "绿色" => Self::Green,
            "blue" | "cyan" | "蓝" | "蓝色" => Self::Blue,
            "red" | "pink" | "rose" | "红" | "红色" => Self::Red,
            "purple" | "violet" | "紫" | "紫色" => Self::Purple,
            _ => Self::Yellow,
        }
    }
}

/// Inline formatted span parsed from a Markdown line.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum InlineSpan {
    Plain(String),
    Bold(String),
    Italic(String),
    Code(String),
    Highlight {
        text: String,
        color: HighlightColor,
        note: Option<String>,
        index: usize,
    },
}

/// Extracted highlight/annotation entry from a freeform Markdown document.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MdAnnotation {
    pub index: usize,
    pub text: String,
    pub color: HighlightColor,
    pub note: String,
    /// Character range `[char_start, char_end)` covering the entire syntax span in the source `.md`.
    pub char_start: usize,
    pub char_end: usize,
    pub line_no: usize,
    pub is_dna: bool,
}

/// Extracted fenced DNA/primer block from a freeform Markdown document.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct MdDnaBlock {
    pub block_index: usize,
    pub lang: String,
    pub raw_content: String,
    pub clean_seq: String,
    pub comp_seq: String,
    pub rc_seq: String,
    pub start_line: usize,
    pub end_line: usize,
}

/// Block-level AST element for native `egui` rich Markdown preview rendering.
#[derive(Debug, Clone, PartialEq)]
pub enum MdBlock {
    Heading {
        level: u8,
        spans: Vec<InlineSpan>,
    },
    Paragraph {
        spans: Vec<InlineSpan>,
        /// If the paragraph itself is a standalone DNA sequence (>= 8 bp), holds `(clean, comp, rc)`.
        standalone_dna: Option<(String, String, String)>,
    },
    BulletItem {
        indent: usize,
        ordered_prefix: Option<String>,
        spans: Vec<InlineSpan>,
    },
    Blockquote {
        spans: Vec<InlineSpan>,
        is_rc_callout: bool,
    },
    CodeBlock {
        lang: String,
        content: String,
        is_dna: bool,
        block_index: usize,
    },
    PrimerMap {
        block_index: usize,
        spec: crate::model::primer_map::PrimerMapSpec,
    },
    Details {
        id_index: usize,
        summary: String,
        default_open: bool,
        body_blocks: Vec<MdBlock>,
    },
    Table {
        id_index: usize,
        headers: Vec<String>,
        rows: Vec<Vec<String>>,
    },
    HorizontalRule,
}

/// Return `true` when raw Markdown contains primerMAN card-canvas metadata comments.
pub fn is_card_whiteboard_markdown(raw: &str) -> bool {
    raw.contains("<!-- primerman-card:") || raw.contains("<!-- primerman-board:")
}

/// Return `true` when `raw` looks like a DNA/primer nucleotide fragment (>= 6 bases, >= 85% IUPAC DNA).
pub fn looks_like_dna_fragment(raw: &str) -> bool {
    let mut non_ws = 0usize;
    let mut dna_chars = 0usize;
    for line in raw.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with('>') || t.starts_with('#') {
            continue;
        }
        // Strip common 5'- / -3' labels before checking nucleotide ratio
        let stripped = t
            .replace("5'-", "")
            .replace("-3'", "")
            .replace("3'-", "")
            .replace("-5'", "")
            .replace("5'", "")
            .replace("3'", "");
        for c in stripped.chars() {
            if c.is_ascii_whitespace() || c.is_ascii_digit() || matches!(c, '-' | '_' | '|' | ':') {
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

/// Extract clean DNA bases from a fenced DNA block, ignoring FASTA `>` headers and `#` RC comment tracks.
pub fn extract_primary_dna_from_block(raw: &str) -> String {
    let mut buf = String::new();
    for line in raw.lines() {
        let t = line.trim();
        if t.is_empty() || t.starts_with('>') || t.starts_with('#') {
            continue;
        }
        let upper_t = t.to_ascii_uppercase();
        if upper_t.starts_with("RC:")
            || upper_t.starts_with("RC ")
            || upper_t.starts_with("COMP:")
            || upper_t.starts_with("3'")
        {
            continue;
        }
        buf.push_str(t);
    }
    sanitize_dna(&buf)
}

/// Convert a 0-based Unicode scalar (`char`) index to a byte index in `s` (clamped safely to `s.len()`).
pub fn char_to_byte_idx(s: &str, char_idx: usize) -> usize {
    if char_idx == 0 {
        return 0;
    }
    s.char_indices()
        .nth(char_idx)
        .map(|(b, _)| b)
        .unwrap_or(s.len())
}

/// Convert a byte index in `s` to a 0-based `char` index.
pub fn byte_to_char_idx(s: &str, byte_idx: usize) -> usize {
    let clamped = byte_idx.min(s.len());
    s[..clamped].chars().count()
}

/// Parse trailing `<!-- @note(color): text -->` or `<!-- @note: text -->` directly after a highlight.
/// Returns `Some((color, note_text, bytes_consumed))`.
fn parse_trailing_note_comment(after: &str) -> Option<(HighlightColor, String, usize)> {
    // Allow optional single space before comment
    let lead_ws = after.len() - after.trim_start_matches(' ').len();
    let rest = &after[lead_ws..];
    if !rest.starts_with("<!--") {
        return None;
    }
    let close = rest.find("-->")?;
    let inner = rest[4..close].trim();
    let after_tag = inner
        .strip_prefix("@note")
        .or_else(|| inner.strip_prefix("@ann"))
        .or_else(|| inner.strip_prefix("note"))?;
    let mut color = HighlightColor::Yellow;
    let mut body = after_tag.trim();
    if let Some(paren_rest) = body.strip_prefix('(') {
        if let Some(close_p) = paren_rest.find(')') {
            color = HighlightColor::from_str_loose(&paren_rest[..close_p]);
            body = paren_rest[close_p + 1..].trim();
        }
    } else if let Some(br_rest) = body.strip_prefix('[') {
        if let Some(close_b) = br_rest.find(']') {
            color = HighlightColor::from_str_loose(&br_rest[..close_b]);
            body = br_rest[close_b + 1..].trim();
        }
    }
    let note_text = body
        .strip_prefix(':')
        .or_else(|| body.strip_prefix('：'))
        .unwrap_or(body)
        .trim()
        .to_string();
    Some((color, note_text, lead_ws + close + 3))
}

/// Parse `<mark ...>text</mark>` HTML highlight tags starting at index 0 of `slice`.
/// Returns `Some((inner_text, color, opt_note, bytes_consumed))`.
fn parse_mark_tag(slice: &str) -> Option<(String, HighlightColor, Option<String>, usize)> {
    if !slice.starts_with("<mark") {
        return None;
    }
    let open_end = slice.find('>')?;
    let attrs = &slice[5..open_end];
    let close_rel = slice[open_end + 1..].find("</mark>")?;
    let inner = slice[open_end + 1..open_end + 1 + close_rel].to_string();
    let consumed = open_end + 1 + close_rel + 7;

    let mut color = HighlightColor::Yellow;
    let mut note: Option<String> = None;

    if let Some(pos) = attrs.find("data-color=") {
        let val = &attrs[pos + 11..];
        let trimmed = val.trim_start_matches(['"', '\'']);
        let end = trimmed
            .find(['"', '\'', ' ', '>'])
            .unwrap_or(trimmed.len());
        color = HighlightColor::from_str_loose(&trimmed[..end]);
    }
    if let Some(pos) = attrs.find("title=") {
        let val = &attrs[pos + 6..];
        if let Some(q) = val.chars().next().filter(|&c| c == '"' || c == '\'') {
            if let Some(end) = val[1..].find(q) {
                let n = val[1..1 + end].trim().to_string();
                if !n.is_empty() {
                    note = Some(n);
                }
            }
        }
    }
    Some((inner, color, note, consumed))
}

/// Parse inline Markdown formatting including `==highlight==`, `==highlight==<!-- @note(color): ... -->`,
/// `<mark ...>...</mark>`, `` `code` ``, `**bold**`, and `*italic*`.
pub fn parse_inline_spans(line: &str, ann_counter: &mut usize) -> Vec<InlineSpan> {
    let mut spans = Vec::new();
    let mut plain_buf = String::new();
    let mut i = 0usize;
    let len = line.len();

    let flush_plain = |buf: &mut String, out: &mut Vec<InlineSpan>| {
        if !buf.is_empty() {
            out.push(InlineSpan::Plain(std::mem::take(buf)));
        }
    };

    while i < len {
        let rest = &line[i..];

        // 1. Highlight `==...==` + optional `<!-- @note(color): ... -->`
        if rest.starts_with("==") && rest.len() >= 5 {
            if let Some(rel_end) = rest[2..].find("==") {
                if rel_end > 0 {
                    flush_plain(&mut plain_buf, &mut spans);
                    let hl_text = rest[2..2 + rel_end].to_string();
                    let mut consumed = 2 + rel_end + 2;
                    let mut color = HighlightColor::Yellow;
                    let mut note = None;
                    if let Some((c, n, extra)) = parse_trailing_note_comment(&rest[consumed..]) {
                        color = c;
                        if !n.is_empty() {
                            note = Some(n);
                        }
                        consumed += extra;
                    }
                    *ann_counter += 1;
                    spans.push(InlineSpan::Highlight {
                        text: hl_text,
                        color,
                        note,
                        index: *ann_counter,
                    });
                    i += consumed;
                    continue;
                }
            }
        }

        // 2. HTML `<mark ...>...</mark>` highlight
        if rest.starts_with("<mark") {
            if let Some((hl_text, color, mut note, mut consumed)) = parse_mark_tag(rest) {
                flush_plain(&mut plain_buf, &mut spans);
                if note.is_none() {
                    if let Some((c2, n2, extra)) = parse_trailing_note_comment(&rest[consumed..]) {
                        let _ = c2;
                        if !n2.is_empty() {
                            note = Some(n2);
                        }
                        consumed += extra;
                    }
                }
                *ann_counter += 1;
                spans.push(InlineSpan::Highlight {
                    text: hl_text,
                    color,
                    note,
                    index: *ann_counter,
                });
                i += consumed;
                continue;
            }
        }

        // 3. Inline code `` `...` ``
        if rest.starts_with('`') {
            if let Some(rel_end) = rest[1..].find('`') {
                if rel_end > 0 {
                    flush_plain(&mut plain_buf, &mut spans);
                    spans.push(InlineSpan::Code(rest[1..1 + rel_end].to_string()));
                    i += 1 + rel_end + 1;
                    continue;
                }
            }
        }

        // 4. Bold `**...**`
        if rest.starts_with("**") && rest.len() >= 5 {
            if let Some(rel_end) = rest[2..].find("**") {
                if rel_end > 0 {
                    flush_plain(&mut plain_buf, &mut spans);
                    spans.push(InlineSpan::Bold(rest[2..2 + rel_end].to_string()));
                    i += 2 + rel_end + 2;
                    continue;
                }
            }
        }

        // 5. Italic `*...*` (single asterisk, not `**`)
        if rest.starts_with('*') && !rest.starts_with("**") && rest.len() >= 3 {
            if let Some(rel_end) = rest[1..].find('*') {
                if rel_end > 0 && !rest[1..1 + rel_end].starts_with(' ') {
                    flush_plain(&mut plain_buf, &mut spans);
                    spans.push(InlineSpan::Italic(rest[1..1 + rel_end].to_string()));
                    i += 1 + rel_end + 1;
                    continue;
                }
            }
        }

        // Default: advance one Unicode scalar char
        let ch = rest.chars().next().unwrap();
        plain_buf.push(ch);
        i += ch.len_utf8();
    }

    flush_plain(&mut plain_buf, &mut spans);
    spans
}

/// Extract all highlight annotations (`==...==` / `<mark>...</mark>`) across a Markdown document,
/// skipping fenced code blocks, with exact UTF-8 character ranges and 1-based line numbers.
pub fn extract_annotations(md: &str) -> Vec<MdAnnotation> {
    let mut out = Vec::new();
    let mut in_fence = false;
    let mut fence_char = '`';
    let mut line_byte_offset = 0usize;
    let mut line_no = 0usize;

    for raw_line in md.split_inclusive('\n') {
        line_no += 1;
        let line = raw_line.trim_end_matches(['\r', '\n']);
        let trimmed = line.trim();

        if trimmed.starts_with("```") || trimmed.starts_with("~~~") {
            let fc = trimmed.chars().next().unwrap_or('`');
            if !in_fence {
                in_fence = true;
                fence_char = fc;
            } else if fc == fence_char {
                in_fence = false;
            }
            line_byte_offset += raw_line.len();
            continue;
        }

        if !in_fence {
            let mut i = 0usize;
            while i < line.len() {
                let rest = &line[i..];
                if rest.starts_with("==") && rest.len() >= 5 {
                    if let Some(rel_end) = rest[2..].find("==") {
                        if rel_end > 0 {
                            let hl_text = rest[2..2 + rel_end].to_string();
                            let mut consumed = 2 + rel_end + 2;
                            let mut color = HighlightColor::Yellow;
                            let mut note = String::new();
                            if let Some((c, n, extra)) =
                                parse_trailing_note_comment(&rest[consumed..])
                            {
                                color = c;
                                note = n;
                                consumed += extra;
                            }
                            let abs_start = line_byte_offset + i;
                            let abs_end = abs_start + consumed;
                            let is_dna = looks_like_dna_fragment(&hl_text);
                            out.push(MdAnnotation {
                                index: out.len() + 1,
                                text: hl_text,
                                color,
                                note,
                                char_start: byte_to_char_idx(md, abs_start),
                                char_end: byte_to_char_idx(md, abs_end),
                                line_no,
                                is_dna,
                            });
                            i += consumed;
                            continue;
                        }
                    }
                }
                if rest.starts_with("<mark") {
                    if let Some((hl_text, color, opt_note, mut consumed)) = parse_mark_tag(rest) {
                        let mut note = opt_note.unwrap_or_default();
                        if note.is_empty() {
                            if let Some((_, n2, extra)) =
                                parse_trailing_note_comment(&rest[consumed..])
                            {
                                note = n2;
                                consumed += extra;
                            }
                        }
                        let abs_start = line_byte_offset + i;
                        let abs_end = abs_start + consumed;
                        let is_dna = looks_like_dna_fragment(&hl_text);
                        out.push(MdAnnotation {
                            index: out.len() + 1,
                            text: hl_text,
                            color,
                            note,
                            char_start: byte_to_char_idx(md, abs_start),
                            char_end: byte_to_char_idx(md, abs_end),
                            line_no,
                            is_dna,
                        });
                        i += consumed;
                        continue;
                    }
                }
                let ch = rest.chars().next().unwrap();
                i += ch.len_utf8();
            }
        }

        line_byte_offset += raw_line.len();
    }

    // Handle trailing text without trailing newline (split_inclusive handles non-empty last line automatically)
    out
}

/// Extract all DNA/primer fenced code blocks from a Markdown document along with computed Comp and RC.
pub fn extract_dna_blocks(md: &str) -> Vec<MdDnaBlock> {
    let lines: Vec<&str> = md.lines().collect();
    let mut blocks = Vec::new();
    let mut i = 0usize;
    let mut block_index = 0usize;

    while i < lines.len() {
        let t = lines[i].trim();
        if t.starts_with("```") || t.starts_with("~~~") {
            let fc = t.chars().next().unwrap_or('`');
            let lang = t.trim_start_matches(fc).trim().to_ascii_lowercase();
            let start_line = i + 1;
            i += 1;
            let mut content_lines = Vec::new();
            while i < lines.len() {
                let ct = lines[i].trim();
                if ct.starts_with(fc) && ct.chars().all(|c| c == fc) && ct.len() >= 3 {
                    break;
                }
                content_lines.push(lines[i]);
                i += 1;
            }
            let end_line = (i + 1).min(lines.len());
            let raw_content = content_lines.join("\n");
            let is_dna_lang = matches!(
                lang.as_str(),
                "dna" | "primer" | "seq" | "sequence" | "fasta" | "oligo"
            );
            let clean = extract_primary_dna_from_block(&raw_content);
            if !clean.is_empty() && (is_dna_lang || (lang.is_empty() && looks_like_dna_fragment(&raw_content))) {
                let comp_seq = complement_seq(&clean);
                let rc_seq = reverse_complement(&clean);
                blocks.push(MdDnaBlock {
                    block_index,
                    lang: if lang.is_empty() {
                        "dna".to_string()
                    } else {
                        lang
                    },
                    raw_content,
                    clean_seq: clean,
                    comp_seq,
                    rc_seq,
                    start_line,
                    end_line,
                });
                block_index += 1;
            }
        }
        i += 1;
    }

    blocks
}

/// Strip simple inline HTML tags (`<b>`, `<strong>`, `<i>`, `<code>`, etc.) while keeping text.
fn strip_simple_html_tags(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut in_tag = false;
    for ch in s.chars() {
        match ch {
            '<' => in_tag = true,
            '>' if in_tag => in_tag = false,
            _ if !in_tag => out.push(ch),
            _ => {}
        }
    }
    out.trim().to_string()
}

fn is_md_table_row(line: &str) -> bool {
    let t = line.trim();
    t.starts_with('|') && t.ends_with('|') && t.len() >= 3
}

fn is_md_table_separator(line: &str) -> bool {
    let t = line.trim();
    if !is_md_table_row(t) {
        return false;
    }
    let inner = t.trim_matches('|');
    if inner.trim().is_empty() {
        return false;
    }
    inner.split('|').all(|cell| {
        let c = cell.trim();
        !c.is_empty() && c.chars().all(|ch| matches!(ch, '-' | ':' | ' ')) && c.contains('-')
    })
}

fn parse_md_table_cells(line: &str) -> Vec<String> {
    let t = line.trim().trim_start_matches('|').trim_end_matches('|');
    t.split('|')
        .map(|cell| {
            let s = cell.trim();
            s.strip_prefix('`')
                .and_then(|r| r.strip_suffix('`'))
                .unwrap_or(s)
                .to_string()
        })
        .collect()
}

/// Parse a freeform Markdown document into block-level AST elements for native `egui` preview rendering.
pub fn parse_markdown_blocks(md: &str) -> Vec<MdBlock> {
    let normalized = md.replace("\r\n", "\n").replace('\r', "\n");
    let lines: Vec<&str> = normalized.lines().collect();
    let mut blocks = Vec::new();
    let mut ann_counter = 0usize;
    let mut dna_block_idx = 0usize;
    let mut details_idx = 0usize;
    let mut table_idx = 0usize;
    let mut i = 0usize;

    while i < lines.len() {
        let line = lines[i];
        let trimmed = line.trim();

        if trimmed.is_empty() {
            i += 1;
            continue;
        }

        // Skip standalone HTML comments (like board/card metadata comments if viewing a board in doc mode)
        if trimmed.starts_with("<!--") && trimmed.ends_with("-->") {
            i += 1;
            continue;
        }

        // Ignore stray orphaned closing </details> tags
        if trimmed.eq_ignore_ascii_case("</details>") {
            i += 1;
            continue;
        }

        // Native HTML collapsible block: `<details><summary>...</summary> ... </details>`
        let low = trimmed.to_ascii_lowercase();
        if low.starts_with("<details") {
            let default_open = low
                .split('>')
                .next()
                .map(|head| head.contains(" open"))
                .unwrap_or(false);
            let mut summary = String::new();
            let mut inner_lines: Vec<&str> = Vec::new();

            // Helper to extract <summary>...</summary> on the opening line
            let after_open = if let Some(gt) = trimmed.find('>') {
                &trimmed[gt + 1..]
            } else {
                ""
            };
            let mut found_close = false;
            if let Some(s_pos) = after_open.to_ascii_lowercase().find("<summary>") {
                let rest = &after_open[s_pos + 9..];
                if let Some(e_pos) = rest.to_ascii_lowercase().find("</summary>") {
                    summary = strip_simple_html_tags(&rest[..e_pos]);
                    let trailing = rest[e_pos + 10..].trim();
                    if let Some(d_end) = trailing.to_ascii_lowercase().find("</details>") {
                        let before = trailing[..d_end].trim();
                        if !before.is_empty() {
                            inner_lines.push(before);
                        }
                        found_close = true;
                    } else if !trailing.is_empty() {
                        inner_lines.push(trailing);
                    }
                }
            } else if !after_open.trim().is_empty() {
                inner_lines.push(after_open.trim());
            }

            i += 1;
            let mut in_fence = false;
            let mut fence_char = '`';
            while i < lines.len() && !found_close {
                let cur_raw = lines[i];
                let cur_t = cur_raw.trim();
                let cur_low = cur_t.to_ascii_lowercase();
                if cur_t.starts_with("```") || cur_t.starts_with("~~~") {
                    let fc = cur_t.chars().next().unwrap_or('`');
                    if !in_fence {
                        in_fence = true;
                        fence_char = fc;
                    } else if fc == fence_char {
                        in_fence = false;
                    }
                }
                if !in_fence && summary.is_empty() {
                    if let Some(s_pos) = cur_low.find("<summary>") {
                        let rest = &cur_t[s_pos + 9..];
                        if let Some(e_pos) = rest.to_ascii_lowercase().find("</summary>") {
                            summary = strip_simple_html_tags(&rest[..e_pos]);
                            let trailing = rest[e_pos + 10..].trim();
                            if !trailing.is_empty() {
                                inner_lines.push(trailing);
                            }
                            i += 1;
                            continue;
                        }
                    }
                }
                if !in_fence {
                    if let Some(d_end) = cur_low.find("</details>") {
                        let before = cur_raw[..d_end.min(cur_raw.len())].trim();
                        if !before.is_empty() {
                            inner_lines.push(before);
                        }
                        i += 1;
                        break;
                    }
                }
                inner_lines.push(cur_raw);
                i += 1;
            }
            if summary.is_empty() {
                summary = "Details".to_string();
            }
            let inner_md = inner_lines.join("\n");
            let body_blocks = parse_markdown_blocks(&inner_md);
            let cur_id = details_idx;
            details_idx += 1;
            blocks.push(MdBlock::Details {
                id_index: cur_id,
                summary,
                default_open,
                body_blocks,
            });
            continue;
        }

        // Markdown pipe table
        if is_md_table_row(trimmed)
            && i + 1 < lines.len()
            && is_md_table_separator(lines[i + 1])
        {
            let headers = parse_md_table_cells(trimmed);
            i += 2;
            let mut rows = Vec::new();
            while i < lines.len() && is_md_table_row(lines[i]) {
                rows.push(parse_md_table_cells(lines[i]));
                i += 1;
            }
            let cur_id = table_idx;
            table_idx += 1;
            blocks.push(MdBlock::Table {
                id_index: cur_id,
                headers,
                rows,
            });
            continue;
        }

        // Fenced code block
        if trimmed.starts_with("```") || trimmed.starts_with("~~~") {
            let fc = trimmed.chars().next().unwrap_or('`');
            let lang = trimmed.trim_start_matches(fc).trim().to_ascii_lowercase();
            i += 1;
            let mut body_lines = Vec::new();
            while i < lines.len() {
                let ct = lines[i].trim();
                if ct.starts_with(fc) && ct.chars().all(|c| c == fc) && ct.len() >= 3 {
                    i += 1;
                    break;
                }
                body_lines.push(lines[i]);
                i += 1;
            }
            let content = body_lines.join("\n");
            if lang == "primerman-map" {
                if let Ok(spec) = crate::model::primer_map::PrimerMapSpec::from_json(&content) {
                    let cur = dna_block_idx;
                    dna_block_idx += 1;
                    blocks.push(MdBlock::PrimerMap {
                        block_index: cur,
                        spec,
                    });
                    continue;
                }
            }
            let is_dna_lang = matches!(
                lang.as_str(),
                "dna" | "primer" | "seq" | "sequence" | "fasta" | "oligo"
            );
            let is_dna = is_dna_lang || (lang.is_empty() && looks_like_dna_fragment(&content));
            let bidx = if is_dna {
                let cur = dna_block_idx;
                dna_block_idx += 1;
                cur
            } else {
                0
            };
            blocks.push(MdBlock::CodeBlock {
                lang,
                content,
                is_dna,
                block_index: bidx,
            });
            continue;
        }

        // Horizontal rule
        if trimmed == "---" || trimmed == "***" || trimmed == "___" {
            blocks.push(MdBlock::HorizontalRule);
            i += 1;
            continue;
        }

        // Headings `#` .. `####`
        if let Some(h) = trimmed.strip_prefix("#### ") {
            blocks.push(MdBlock::Heading {
                level: 4,
                spans: parse_inline_spans(h.trim(), &mut ann_counter),
            });
            i += 1;
            continue;
        }
        if let Some(h) = trimmed.strip_prefix("### ") {
            blocks.push(MdBlock::Heading {
                level: 3,
                spans: parse_inline_spans(h.trim(), &mut ann_counter),
            });
            i += 1;
            continue;
        }
        if let Some(h) = trimmed.strip_prefix("## ") {
            blocks.push(MdBlock::Heading {
                level: 2,
                spans: parse_inline_spans(h.trim(), &mut ann_counter),
            });
            i += 1;
            continue;
        }
        if let Some(h) = trimmed.strip_prefix("# ") {
            blocks.push(MdBlock::Heading {
                level: 1,
                spans: parse_inline_spans(h.trim(), &mut ann_counter),
            });
            i += 1;
            continue;
        }

        // Blockquote `> ...`
        if let Some(q) = trimmed.strip_prefix('>') {
            let qtext = q.trim_start();
            let is_rc_callout = qtext.contains("RC") || qtext.contains("反向互补") || qtext.contains("互补");
            blocks.push(MdBlock::Blockquote {
                spans: parse_inline_spans(qtext, &mut ann_counter),
                is_rc_callout,
            });
            i += 1;
            continue;
        }

        // Unordered list `- ` / `* ` / `+ `
        let leading_spaces = line.len() - line.trim_start_matches([' ', '\t']).len();
        if let Some(item) = trimmed
            .strip_prefix("- ")
            .or_else(|| trimmed.strip_prefix("* "))
            .or_else(|| trimmed.strip_prefix("+ "))
        {
            blocks.push(MdBlock::BulletItem {
                indent: leading_spaces / 2,
                ordered_prefix: None,
                spans: parse_inline_spans(item.trim(), &mut ann_counter),
            });
            i += 1;
            continue;
        }

        // Ordered list `1. `
        if let Some((num_part, rest_part)) = trimmed.split_once(". ") {
            if !num_part.is_empty() && num_part.chars().all(|c| c.is_ascii_digit()) {
                blocks.push(MdBlock::BulletItem {
                    indent: leading_spaces / 2,
                    ordered_prefix: Some(format!("{}.", num_part)),
                    spans: parse_inline_spans(rest_part.trim(), &mut ann_counter),
                });
                i += 1;
                continue;
            }
        }

        // Regular paragraph (check if the whole line is a standalone DNA sequence >= 8 bp)
        let stripped_for_dna = trimmed.replace("==", "");
        let standalone_dna = if !stripped_for_dna.contains("<!--")
            && !stripped_for_dna.contains('`')
            && looks_like_dna_fragment(&stripped_for_dna)
        {
            let clean = sanitize_dna(&stripped_for_dna);
            if clean.len() >= 8 {
                Some((clean.clone(), complement_seq(&clean), reverse_complement(&clean)))
            } else {
                None
            }
        } else {
            None
        };

        blocks.push(MdBlock::Paragraph {
            spans: parse_inline_spans(trimmed, &mut ann_counter),
            standalone_dna,
        });
        i += 1;
    }

    blocks
}

// ---------------------------------------------------------------------------
// Document Editing Operations: Highlight/Annotate & Insert RC Below
// ---------------------------------------------------------------------------

/// Wrap character range `[start_char, end_char)` in standard Markdown highlight + optional note comment.
pub fn apply_highlight_annotation(
    md: &str,
    start_char: usize,
    end_char: usize,
    color: HighlightColor,
    note: &str,
) -> String {
    let lo = start_char.min(end_char);
    let hi = start_char.max(end_char);
    if lo == hi {
        return md.to_string();
    }
    let selected = slice_char_range(md, lo, hi);
    if selected.trim().is_empty() {
        return md.to_string();
    }
    // Strip any outer `==...==` so re-highlighting stays clean
    let core = selected
        .trim()
        .strip_prefix("==")
        .and_then(|s| s.strip_suffix("=="))
        .unwrap_or(&selected);
    let note_clean = note.trim().replace("-->", "->");

    let replacement = if note_clean.is_empty() && color == HighlightColor::Yellow {
        format!("=={}==", core)
    } else if note_clean.is_empty() {
        format!("=={}==<!-- @note({}) -->", core, color.as_str())
    } else {
        format!(
            "=={}==<!-- @note({}): {} -->",
            core,
            color.as_str(),
            note_clean
        )
    };
    replace_char_range(md, lo, hi, &replacement)
}

/// Remove highlight syntax (`==...==` and trailing `<!-- @note... -->`) inside `[start_char, end_char)`.
pub fn strip_highlight_in_range(md: &str, start_char: usize, end_char: usize) -> String {
    let lo = start_char.min(end_char);
    let hi = start_char.max(end_char);
    if lo == hi {
        return md.to_string();
    }
    let frag = slice_char_range(md, lo, hi);
    let mut cleaned = String::with_capacity(frag.len());
    let mut i = 0usize;
    while i < frag.len() {
        let rest = &frag[i..];
        if rest.starts_with("==") && rest.len() >= 5 {
            if let Some(rel_end) = rest[2..].find("==") {
                if rel_end > 0 {
                    cleaned.push_str(&rest[2..2 + rel_end]);
                    let mut consumed = 2 + rel_end + 2;
                    if let Some((_, _, extra)) = parse_trailing_note_comment(&rest[consumed..]) {
                        consumed += extra;
                    }
                    i += consumed;
                    continue;
                }
            }
        }
        if rest.starts_with("<mark") {
            if let Some((inner, _, _, mut consumed)) = parse_mark_tag(rest) {
                cleaned.push_str(&inner);
                if let Some((_, _, extra)) = parse_trailing_note_comment(&rest[consumed..]) {
                    consumed += extra;
                }
                i += consumed;
                continue;
            }
        }
        let ch = rest.chars().next().unwrap();
        cleaned.push(ch);
        i += ch.len_utf8();
    }
    replace_char_range(md, lo, hi, &cleaned)
}

/// Remove a specific annotation by its 1-based `index`, keeping its inner text intact.
pub fn remove_annotation_by_index(md: &str, ann_index: usize) -> String {
    let anns = extract_annotations(md);
    if let Some(target) = anns.into_iter().find(|a| a.index == ann_index) {
        replace_char_range(md, target.char_start, target.char_end, &target.text)
    } else {
        md.to_string()
    }
}

/// Return `true` if the given byte offset inside `md` lies inside a fenced code block.
fn is_byte_inside_fence(md: &str, target_byte: usize) -> bool {
    let clamped = target_byte.min(md.len());
    let mut in_fence = false;
    let mut fence_char = '`';
    let mut pos = 0usize;
    for raw_line in md.split_inclusive('\n') {
        if pos >= clamped {
            break;
        }
        let t = raw_line.trim();
        if t.starts_with("```") || t.starts_with("~~~") {
            let fc = t.chars().next().unwrap_or('`');
            if !in_fence {
                in_fence = true;
                fence_char = fc;
            } else if fc == fence_char {
                in_fence = false;
            }
        }
        pos += raw_line.len();
    }
    in_fence
}

/// Compute the reverse complement of the DNA sequence selected by `[start_char, end_char)` and
/// insert it **immediately on the line below** without altering the original sequence.
/// Returns `Ok((updated_markdown, rc_sequence))`.
pub fn insert_rc_below_range(
    md: &str,
    start_char: usize,
    end_char: usize,
    include_comp: bool,
    prefs: &Preferences,
) -> Result<(String, String), String> {
    let lo = start_char.min(end_char);
    let hi = start_char.max(end_char);
    if lo == hi {
        return Err("No sequence selected.".to_string());
    }
    let selected = slice_char_range(md, lo, hi);
    let clean = sanitize_dna(&selected);
    if clean.len() < 2 {
        return Err("Selected text contains fewer than 2 valid DNA bases.".to_string());
    }

    let rc = reverse_complement(&clean);
    let comp = complement_seq(&clean);
    let m = compute_live_metrics(&clean, prefs);
    let tm_summary = match m.tm_santalucia {
        Some(sl) => format!("Tm B:{:.1}°C / SL:{:.1}°C", m.tm_breslauer, sl),
        None => format!("Tm B:{:.1}°C", m.tm_breslauer),
    };

    let end_byte = char_to_byte_idx(md, hi);
    let start_byte = char_to_byte_idx(md, lo);
    let in_fence = is_byte_inside_fence(md, start_byte);

    // Find end of the line containing `end_byte`
    let insert_byte = match md[end_byte..].find('\n') {
        Some(rel) => end_byte + rel + 1,
        None => md.len(),
    };
    let needs_leading_nl = insert_byte == md.len() && !md.ends_with('\n') && !md.is_empty();

    let inserted_block = if in_fence {
        if include_comp {
            format!(
                "# 3'<-5' Comp: {}\n# 5'->3' RC:   {}  [{} bp | GC {:.1}% | {}]\n",
                comp, rc, m.length, m.gc_percent, tm_summary
            )
        } else {
            format!(
                "# 5'->3' RC: {}  [{} bp | GC {:.1}% | {}]\n",
                rc, m.length, m.gc_percent, tm_summary
            )
        }
    } else if include_comp {
        format!(
            "> **3'←5' 互补**: `{}`  \n> **5'→3' 反向互补 (RC)**: `{}` *({} bp | GC {:.1}% | {})*\n",
            comp, rc, m.length, m.gc_percent, tm_summary
        )
    } else {
        format!(
            "> **5'→3' 反向互补 (RC)**: `{}` *({} bp | GC {:.1}% | {})*\n",
            rc, m.length, m.gc_percent, tm_summary
        )
    };

    let mut out = String::with_capacity(md.len() + inserted_block.len() + 2);
    out.push_str(&md[..insert_byte]);
    if needs_leading_nl {
        out.push('\n');
    }
    out.push_str(&inserted_block);
    out.push_str(&md[insert_byte..]);
    Ok((out, rc))
}

/// Locate the first occurrence of `target` in `md` and apply a colored highlight + annotation.
pub fn annotate_first_match(
    md: &str,
    target: &str,
    color: HighlightColor,
    note: &str,
) -> Result<String, String> {
    if target.is_empty() {
        return Err("Target text cannot be empty.".to_string());
    }
    let Some(byte_pos) = md.find(target) else {
        return Err(format!("Target text '{}' not found in Markdown document.", target));
    };
    let start_char = byte_to_char_idx(md, byte_pos);
    let end_char = start_char + target.chars().count();
    Ok(apply_highlight_annotation(md, start_char, end_char, color, note))
}

/// Locate the first occurrence of `query_seq` in `md` and insert its reverse complement directly below.
pub fn insert_rc_below_query(
    md: &str,
    query_seq: &str,
    include_comp: bool,
    prefs: &Preferences,
) -> Result<(String, String), String> {
    let trimmed = query_seq.trim();
    if trimmed.is_empty() {
        return Err("Target sequence cannot be empty.".to_string());
    }
    // Try exact match first, then case-insensitive match
    let found_range = if let Some(b) = md.find(trimmed) {
        let s = byte_to_char_idx(md, b);
        Some((s, s + trimmed.chars().count()))
    } else {
        let upper_md = md.to_ascii_uppercase();
        let upper_q = trimmed.to_ascii_uppercase();
        upper_md.find(&upper_q).map(|b| {
            let s = byte_to_char_idx(md, b);
            (s, s + trimmed.chars().count())
        })
    };
    let Some((s, e)) = found_range else {
        return Err(format!("Sequence '{}' not found in Markdown document.", trimmed));
    };
    insert_rc_below_range(md, s, e, include_comp, prefs)
}

/// Derive a clean Sequence Manager document name from an optional user note hint or the
/// nearest preceding Markdown heading before `char_start`.
pub fn derive_selection_seq_name(
    md: &str,
    char_start: usize,
    note_hint: &str,
    seq_len: usize,
) -> String {
    let sanitize_name = |raw: &str, max_chars: usize| -> String {
        let cleaned: String = raw
            .trim()
            .chars()
            .map(|c| {
                if c.is_control() || matches!(c, '/' | '\\' | ':' | '*' | '?' | '"' | '<' | '>' | '|') {
                    '_'
                } else {
                    c
                }
            })
            .collect();
        let collapsed = cleaned.split_whitespace().collect::<Vec<_>>().join("_");
        collapsed.chars().take(max_chars).collect()
    };

    let hint_clean = sanitize_name(note_hint, 32);
    if !hint_clean.is_empty() {
        return hint_clean;
    }

    let prefix: String = md.chars().take(char_start).collect();
    let mut nearest_heading: Option<String> = None;
    for line in prefix.lines() {
        let t = line.trim();
        if t.starts_with('#') {
            let h = t.trim_start_matches('#').trim();
            if !h.is_empty() {
                nearest_heading = Some(h.to_string());
            }
        }
    }

    if let Some(h) = nearest_heading {
        let h_clean = sanitize_name(&h, 24);
        if !h_clean.is_empty() {
            return format!("{}_{}bp", h_clean, seq_len);
        }
    }

    format!("MD_Selection_{}bp", seq_len)
}

/// Extract a sanitized DNA sequence from a character range `[char_start, char_end)` in a
/// freeform Markdown document, returning `(name, clean_dna, description)` ready to send
/// directly into the Sequence Manager module. Returns `None` if fewer than 2 valid DNA bases
/// are selected.
pub fn extract_selected_dna_for_manager(
    md: &str,
    char_start: usize,
    char_end: usize,
    note_hint: &str,
) -> Option<(String, String, String)> {
    let (s, e) = if char_start <= char_end {
        (char_start, char_end)
    } else {
        (char_end, char_start)
    };
    if s == e {
        return None;
    }
    let frag = slice_char_range(md, s, e);
    let clean = sanitize_dna(&frag);
    if clean.len() < 2 {
        return None;
    }
    let line_no = md.chars().take(s).filter(|&c| c == '\n').count() + 1;
    let name = derive_selection_seq_name(md, s, note_hint, clean.len());
    let desc = if note_hint.trim().is_empty() {
        format!("Selected from Markdown Note (L{}, {} bp)", line_no, clean.len())
    } else {
        format!(
            "Selected from Markdown Note (L{}, {} bp) — {}",
            line_no,
            clean.len(),
            note_hint.trim()
        )
    };
    Some((name, clean, desc))
}

/// Built-in example of a normal, non-card Markdown research notebook demonstrating
/// freeform prose, highlight annotations, and DNA sequences with reverse complement displayed below.
pub fn demo_freeform_markdown() -> String {
    r#"# TNF-α PCR 与定点突变实验笔记

本文件为**标准纯文本 Markdown**（非卡片格式），可像 Obsidian / VS Code 一样自由书写实验记录、加亮批注，并自动在 DNA 序列下方显示反向互补（RC）序列。

## 1. 目标片段与引物设计记录

- 模板来源：Human TNF-α CDS (`NM_000594`)，预期扩增产物 **702 bp**
- 正向引物（5' 起始区）：==ATGAGCACTGAAAGCATGATCC==<!-- @note(yellow): 上游引物 TNF_Fwd_1，建议 Ta 58.0 °C -->
- 反向引物（3' 终止区）：==TCACAGGGCAATGATCCCAAAG==<!-- @note(purple): 下游引物 TNF_Rev_1，与 3' 端反向互补 -->
- 定点突变位点：将第 55 位 ==A==<!-- @note(red): 错义突变 c.55A>G (p.Lys19Glu) --> 突变为 `G`，构建 K19E 突变体。

## 2. 核心序列片段（预览区自动在下方显示 3'←5' 互补链与 5'→3' 反向互补）

```dna
ATGAGCACTGAAAGCATGATCCGGGACGTGGAGCTGGCCGAGGAGGCGCTCCCCAAGAAGACAGGGGGGCCCCAGGGCTCCAGGC
```

## 3. 退火温度与验证备忘

1. 建议梯度 PCR 退火温度：`56 °C / 58 °C / 60 °C`
2. 在左侧编辑器选中任意文字或序列，可一键 **🖍 加亮批注**、**🔁 反向互补 ↓（显示在下方）** 或 **📁 发送到序列管理**。
"#
    .to_string()
}
