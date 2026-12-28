use crate::model::iupac::{sanitize_dna, sanitize_dna_with_gaps, sanitize_protein};
use crate::model::sequence::{AlignedEntry, AlignmentData, SeqType, SequenceDocument};
use std::path::Path;

#[derive(Debug, Clone)]
pub enum LoadedFile {
    Document(SequenceDocument),
    NeedsImportWizard {
        suggested_name: String,
        file_path: std::path::PathBuf,
        raw_lines: Vec<String>,
        expected_type: SeqType,
    },
}

/// Auto-detect and parse ClustalW text `.aln`, FASTA, GenBank,
/// `.SEQ`, or primerMAN native JSON `.pmseq`. Unknown plain text triggers the Import Sequence Wizard.
pub fn open_sequence_file(path: &Path, doc_id: u64, expected_type: SeqType) -> Result<LoadedFile, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("Failed to read file: {}", e))?;
    let stem = path
        .file_stem()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_else(|| "Sequence".to_string());

    let text = String::from_utf8_lossy(&bytes).to_string();
    let trimmed = text.trim_start();

    // 1. Native JSON .pmseq or primerMAN .dna/.pmdna plasmid JSON
    if trimmed.starts_with('{') {
        if let Ok(mut doc) = serde_json::from_str::<SequenceDocument>(&text) {
            doc.id = doc_id;
            doc.file_path = Some(path.to_path_buf());
            doc.dirty = false;
            return Ok(LoadedFile::Document(doc));
        }
        if let Ok(pdoc) = crate::bio::plasmid_io::parse_primerman_dna_json(&text) {
            let hdr = format!(
                "{} | {} bp | {} | {} features",
                pdoc.description,
                pdoc.len(),
                pdoc.topology.as_genbank_str(),
                pdoc.features.len()
            );
            let mut doc = SequenceDocument::new_dna(doc_id, pdoc.name, hdr, pdoc.sequence);
            doc.file_path = Some(path.to_path_buf());
            doc.dirty = false;
            return Ok(LoadedFile::Document(doc));
        }
    }

    // 3. ClustalW text alignment
    if trimmed.starts_with("CLUSTAL") {
        let aln = parse_clustal_aln(&text)?;
        let mut doc = SequenceDocument::new_alignment(doc_id, stem, aln);
        doc.file_path = Some(path.to_path_buf());
        return Ok(LoadedFile::Document(doc));
    }

    // 4. FASTA (single or multi-FASTA)
    if trimmed.starts_with('>') {
        let records = parse_fasta(&text);
        if records.is_empty() {
            return Err("FASTA file contains no sequences.".to_string());
        }
        if records.len() > 1 {
            let entries: Vec<AlignedEntry> = records
                .into_iter()
                .map(|(h, s)| {
                    let name = h.split_whitespace().next().unwrap_or("Seq").to_string();
                    let seq = if expected_type == SeqType::Protein {
                        sanitize_protein(&s)
                    } else {
                        sanitize_dna_with_gaps(&s)
                    };
                    AlignedEntry { name, seq }
                })
                .collect();
            let mut doc = SequenceDocument::new_alignment(
                doc_id,
                stem,
                AlignmentData {
                    entries,
                    bias_index: 0,
                    show_minority: false,
                },
            );
            doc.seq_type = expected_type;
            doc.file_path = Some(path.to_path_buf());
            return Ok(LoadedFile::Document(doc));
        }
        let (header, body) = records.into_iter().next().unwrap();
        let name = header.split_whitespace().next().unwrap_or(&stem).to_string();
        let mut doc = if expected_type == SeqType::Protein {
            SequenceDocument::new_protein(doc_id, name, header, body)
        } else {
            SequenceDocument::new_dna(doc_id, name, header, body)
        };
        doc.file_path = Some(path.to_path_buf());
        return Ok(LoadedFile::Document(doc));
    }

    // 5. GenBank or SEQ ... ORIGIN ... // format
    if (trimmed.starts_with("LOCUS") || trimmed.starts_with("SEQ ")) && text.contains("ORIGIN") {
        let (header, seq_raw) = parse_genbank(&text);
        let mut doc = if expected_type == SeqType::Protein {
            SequenceDocument::new_protein(doc_id, stem, header, seq_raw)
        } else {
            SequenceDocument::new_dna(doc_id, stem, header, seq_raw)
        };
        doc.file_path = Some(path.to_path_buf());
        return Ok(LoadedFile::Document(doc));
    }

    // 5. Unknown text -> Import Sequence Wizard
    let raw_lines: Vec<String> = text.lines().map(|l| l.to_string()).collect();
    Ok(LoadedFile::NeedsImportWizard {
        suggested_name: stem,
        file_path: path.to_path_buf(),
        raw_lines,
        expected_type,
    })
}

/// Parse standard ClustalW `.aln` text alignment.
pub fn parse_clustal_aln(text: &str) -> Result<AlignmentData, String> {
    let mut order: Vec<String> = Vec::new();
    let mut map: std::collections::HashMap<String, String> = std::collections::HashMap::new();

    for line in text.lines().skip(1) {
        let trimmed = line.trim();
        if trimmed.is_empty()
            || trimmed.starts_with('*')
            || trimmed.starts_with(':')
            || trimmed.starts_with('.')
        {
            continue;
        }
        let parts: Vec<&str> = trimmed.split_whitespace().collect();
        if parts.len() >= 2 {
            let name = parts[0].to_string();
            let frag = parts[1].to_ascii_uppercase();
            if frag
                .bytes()
                .all(|b| b.is_ascii_alphabetic() || b == b'-' || b == b'.')
            {
                if !map.contains_key(&name) {
                    order.push(name.clone());
                }
                map.entry(name).or_default().push_str(&frag);
            }
        }
    }
    if order.is_empty() {
        return Err("No aligned sequences found in ClustalW file.".to_string());
    }
    let entries = order
        .into_iter()
        .map(|name| {
            let seq = map.remove(&name).unwrap_or_default();
            AlignedEntry { name, seq }
        })
        .collect();
    let mut aln = AlignmentData {
        entries,
        bias_index: 0,
        show_minority: false,
    };
    aln.normalize_lengths();
    Ok(aln)
}

pub fn parse_fasta(text: &str) -> Vec<(String, String)> {
    let mut records = Vec::new();
    let mut cur_header = String::new();
    let mut cur_seq = String::new();
    for line in text.lines() {
        let t = line.trim();
        if let Some(h) = t.strip_prefix('>') {
            if !cur_header.is_empty() || !cur_seq.is_empty() {
                records.push((cur_header, cur_seq));
            }
            cur_header = h.trim().to_string();
            cur_seq = String::new();
        } else if !t.is_empty() {
            cur_seq.push_str(t);
        }
    }
    if !cur_header.is_empty() || !cur_seq.is_empty() {
        records.push((cur_header, cur_seq));
    }
    records
}

pub fn parse_genbank(text: &str) -> (String, String) {
    let mut header = String::new();
    let mut seq = String::new();
    let mut in_origin = false;
    for line in text.lines() {
        let t = line.trim();
        if t.starts_with("ORIGIN") {
            in_origin = true;
            continue;
        }
        if t == "//" {
            break;
        }
        if in_origin {
            for ch in t.chars() {
                if ch.is_ascii_alphabetic() {
                    seq.push(ch.to_ascii_uppercase());
                }
            }
        } else {
            header.push_str(line);
            header.push('\n');
        }
    }
    (header.trim_end().to_string(), seq)
}

pub fn finish_import_wizard(
    doc_id: u64,
    name: String,
    file_path: std::path::PathBuf,
    raw_lines: &[String],
    first_seq_line_idx: usize,
    seq_type: SeqType,
) -> SequenceDocument {
    let header = raw_lines[..first_seq_line_idx.min(raw_lines.len())].join("\n");
    let body = raw_lines[first_seq_line_idx.min(raw_lines.len())..].join("");
    let mut doc = if seq_type == SeqType::Protein {
        SequenceDocument::new_protein(doc_id, name, header, sanitize_protein(&body))
    } else {
        SequenceDocument::new_dna(doc_id, name, header, sanitize_dna(&body))
    };
    doc.file_path = Some(file_path);
    doc
}

pub fn save_document(doc: &SequenceDocument, path: &Path) -> Result<(), String> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();
    if ext == "pmseq" || ext == "json" {
        let json = serde_json::to_string_pretty(doc).map_err(|e| e.to_string())?;
        std::fs::write(path, json).map_err(|e| format!("Failed to save file: {}", e))
    } else {
        let mut out = String::new();
        if let Some(aln) = &doc.alignment {
            for e in &aln.entries {
                out.push_str(&format!(">{}\n", e.name));
                for chunk in e.seq.as_bytes().chunks(70) {
                    out.push_str(&String::from_utf8_lossy(chunk));
                    out.push('\n');
                }
            }
        } else {
            let hdr = if doc.header.is_empty() {
                doc.name.as_str()
            } else {
                doc.header.lines().next().unwrap_or(&doc.name)
            };
            out.push_str(&format!(">{}\n", hdr));
            for chunk in doc.active_seq().as_bytes().chunks(70) {
                out.push_str(&String::from_utf8_lossy(chunk));
                out.push('\n');
            }
        }
        std::fs::write(path, out).map_err(|e| format!("Failed to save FASTA: {}", e))
    }
}
