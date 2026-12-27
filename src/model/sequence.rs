use crate::model::iupac::{mask_to_base, base_mask, sanitize_dna_with_gaps};
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SeqType {
    Dna,
    Protein,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum StrandView {
    Sense,
    AntiSense,
    DsDna,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ActiveSeqKind {
    Original,
    TranslatedDna,
    TranslatedProtein,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AlignedEntry {
    pub name: String,
    pub seq: String,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AlignmentData {
    pub entries: Vec<AlignedEntry>,
    pub bias_index: usize,
    pub show_minority: bool,
}

impl AlignmentData {
    pub fn max_len(&self) -> usize {
        self.entries.iter().map(|e| e.seq.len()).max().unwrap_or(0)
    }

    pub fn normalize_lengths(&mut self) {
        let m = self.max_len();
        for e in &mut self.entries {
            if e.seq.len() < m {
                e.seq.extend(std::iter::repeat('-').take(m - e.seq.len()));
            }
        }
        if self.bias_index >= self.entries.len() && !self.entries.is_empty() {
            self.bias_index = 0;
        }
    }

    /// Majority consensus: most frequent non-gap nucleotide at each column,
    /// tie-broken by the sequence at `bias_index`.
    pub fn majority_consensus(&self) -> String {
        let len = self.max_len();
        if self.entries.is_empty() || len == 0 {
            return String::new();
        }
        let mut out = String::with_capacity(len);
        let bias = self.bias_index.min(self.entries.len() - 1);
        for col in 0..len {
            let mut counts = [0u32; 4]; // A, C, G, T
            let mut total_nongap = 0u32;
            let mut other_mask = 0u8;
            for e in &self.entries {
                if let Some(&b) = e.seq.as_bytes().get(col) {
                    match b.to_ascii_uppercase() {
                        b'A' => {
                            counts[0] += 1;
                            total_nongap += 1;
                        }
                        b'C' => {
                            counts[1] += 1;
                            total_nongap += 1;
                        }
                        b'G' => {
                            counts[2] += 1;
                            total_nongap += 1;
                        }
                        b'T' | b'U' => {
                            counts[3] += 1;
                            total_nongap += 1;
                        }
                        b'-' | b'.' | b' ' => {}
                        x => {
                            let m = base_mask(x);
                            if m != 0 {
                                other_mask |= m;
                                total_nongap += 1;
                            }
                        }
                    }
                }
            }
            if total_nongap == 0 {
                out.push('-');
                continue;
            }
            let max_c = *counts.iter().max().unwrap_or(&0);
            if max_c == 0 {
                out.push(mask_to_base(other_mask));
                continue;
            }
            let winners: Vec<usize> = counts
                .iter()
                .enumerate()
                .filter(|(_, &c)| c == max_c)
                .map(|(i, _)| i)
                .collect();
            if winners.len() == 1 {
                out.push(['A', 'C', 'G', 'T'][winners[0]]);
            } else {
                // Tie-break using bias sequence
                let bias_b = self.entries[bias]
                    .seq
                    .as_bytes()
                    .get(col)
                    .copied()
                    .unwrap_or(b'-')
                    .to_ascii_uppercase();
                let bias_idx = match bias_b {
                    b'A' => Some(0),
                    b'C' => Some(1),
                    b'G' => Some(2),
                    b'T' | b'U' => Some(3),
                    _ => None,
                };
                if let Some(bi) = bias_idx {
                    if winners.contains(&bi) {
                        out.push(['A', 'C', 'G', 'T'][bi]);
                        continue;
                    }
                }
                let mut m = 0u8;
                for &w in &winners {
                    m |= [1u8, 2, 4, 8][w];
                }
                out.push(mask_to_base(m));
            }
        }
        out
    }

    /// Minority consensus: IUPAC degenerate union of all non-gap bases at each column
    /// (highlights where aligned species differ from one another).
    pub fn minority_consensus(&self) -> String {
        let len = self.max_len();
        if self.entries.is_empty() || len == 0 {
            return String::new();
        }
        let mut out = String::with_capacity(len);
        for col in 0..len {
            let mut m = 0u8;
            let mut has_gap = false;
            for e in &self.entries {
                match e.seq.as_bytes().get(col).copied().unwrap_or(b'-') {
                    b'-' | b'.' | b' ' => has_gap = true,
                    b => m |= base_mask(b),
                }
            }
            if m == 0 {
                out.push('-');
            } else if has_gap && m.count_ones() == 1 {
                out.push(mask_to_base(m).to_ascii_lowercase());
            } else {
                out.push(mask_to_base(m));
            }
        }
        out
    }

    /// Conservation score per column (0.0..=1.0).
    pub fn column_identity(&self, col: usize) -> f32 {
        if self.entries.is_empty() {
            return 0.0;
        }
        let mut counts = [0u32; 4];
        for e in &self.entries {
            if let Some(&b) = e.seq.as_bytes().get(col) {
                match b.to_ascii_uppercase() {
                    b'A' => counts[0] += 1,
                    b'C' => counts[1] += 1,
                    b'G' => counts[2] += 1,
                    b'T' | b'U' => counts[3] += 1,
                    _ => {}
                }
            }
        }
        let max_c = *counts.iter().max().unwrap_or(&0);
        max_c as f32 / self.entries.len() as f32
    }

    pub fn insert_gap(&mut self, row: usize, col: usize) {
        if let Some(entry) = self.entries.get_mut(row) {
            let idx = col.min(entry.seq.len());
            entry.seq.insert(idx, '-');
            self.normalize_lengths();
        }
    }

    pub fn delete_gap(&mut self, row: usize, col: usize) -> bool {
        if let Some(entry) = self.entries.get_mut(row) {
            if entry.seq.as_bytes().get(col) == Some(&b'-') {
                entry.seq.remove(col);
                self.normalize_lengths();
                return true;
            }
        }
        false
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SequenceDocument {
    pub id: u64,
    pub name: String,
    pub file_path: Option<PathBuf>,
    pub header: String,
    pub seq_type: SeqType,
    pub start_5p: i32,
    pub original_seq: String,
    pub translated_dna: Option<String>,
    pub translated_protein: Option<String>,
    pub active_kind: ActiveSeqKind,
    pub reading_frame: i8,
    pub codon_table_idx: usize,
    pub alignment: Option<AlignmentData>,
    pub dirty: bool,
}

impl SequenceDocument {
    pub fn new_dna(id: u64, name: String, header: String, seq: String) -> Self {
        Self {
            id,
            name,
            file_path: None,
            header,
            seq_type: SeqType::Dna,
            start_5p: 1,
            original_seq: sanitize_dna_with_gaps(&seq).replace('-', ""),
            translated_dna: None,
            translated_protein: None,
            active_kind: ActiveSeqKind::Original,
            reading_frame: 1,
            codon_table_idx: 0,
            alignment: None,
            dirty: false,
        }
    }

    pub fn new_protein(id: u64, name: String, header: String, seq: String) -> Self {
        Self {
            id,
            name,
            file_path: None,
            header,
            seq_type: SeqType::Protein,
            start_5p: 1,
            original_seq: crate::model::iupac::sanitize_protein(&seq),
            translated_dna: None,
            translated_protein: None,
            active_kind: ActiveSeqKind::Original,
            reading_frame: 1,
            codon_table_idx: 0,
            alignment: None,
            dirty: false,
        }
    }

    pub fn new_alignment(id: u64, name: String, mut alignment: AlignmentData) -> Self {
        alignment.normalize_lengths();
        let cons = alignment.majority_consensus();
        Self {
            id,
            name,
            file_path: None,
            header: format!("Multiple Sequence Alignment ({} sequences)", alignment.entries.len()),
            seq_type: SeqType::Dna,
            start_5p: 1,
            original_seq: cons.chars().filter(|&c| c != '-').collect(),
            translated_dna: None,
            translated_protein: None,
            active_kind: ActiveSeqKind::Original,
            reading_frame: 1,
            codon_table_idx: 0,
            alignment: Some(alignment),
            dirty: false,
        }
    }

    pub fn refresh_consensus_seq(&mut self) {
        if let Some(aln) = &self.alignment {
            let cons = if aln.show_minority {
                aln.minority_consensus()
            } else {
                aln.majority_consensus()
            };
            self.original_seq = cons
                .chars()
                .filter(|&c| c != '-')
                .map(|c| c.to_ascii_uppercase())
                .collect();
        }
    }

    pub fn active_seq(&self) -> &str {
        match self.active_kind {
            ActiveSeqKind::Original => &self.original_seq,
            ActiveSeqKind::TranslatedDna => self.translated_dna.as_deref().unwrap_or(&self.original_seq),
            ActiveSeqKind::TranslatedProtein => self
                .translated_protein
                .as_deref()
                .unwrap_or(&self.original_seq),
        }
    }

    pub fn active_seq_type(&self) -> SeqType {
        match self.active_kind {
            ActiveSeqKind::Original => self.seq_type,
            ActiveSeqKind::TranslatedDna => SeqType::Dna,
            ActiveSeqKind::TranslatedProtein => SeqType::Protein,
        }
    }

    /// Returns active ungapped DNA sequence suitable for Primer / Enzyme / Motif analysis.
    pub fn active_dna(&self) -> Option<String> {
        if self.active_seq_type() != SeqType::Dna {
            return None;
        }
        let s = self
            .active_seq()
            .chars()
            .filter(|&c| c != '-' && !c.is_whitespace())
            .map(|c| c.to_ascii_uppercase())
            .collect();
        Some(s)
    }

    /// Synchronized amino acid deletion: removes the corresponding codon from the paired DNA.
    pub fn delete_aa_synced(&mut self, aa_idx: usize) {
        match self.active_kind {
            ActiveSeqKind::TranslatedProtein => {
                if let Some(prot) = &mut self.translated_protein {
                    if aa_idx < prot.len() {
                        prot.remove(aa_idx);
                        // Also remove codon from translated DNA if present
                        if let Some(tdna) = &mut self.translated_dna {
                            let start = aa_idx * 3;
                            if start + 3 <= tdna.len() {
                                tdna.drain(start..start + 3);
                            }
                        }
                        self.dirty = true;
                    }
                }
            }
            ActiveSeqKind::Original if self.seq_type == SeqType::Protein => {
                if aa_idx < self.original_seq.len() {
                    self.original_seq.remove(aa_idx);
                    if let Some(tdna) = &mut self.translated_dna {
                        let start = aa_idx * 3;
                        if start + 3 <= tdna.len() {
                            tdna.drain(start..start + 3);
                        }
                    }
                    self.dirty = true;
                }
            }
            _ => {}
        }
    }

    pub fn is_alignment(&self) -> bool {
        self.alignment.is_some()
    }
}
