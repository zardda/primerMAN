use crate::model::iupac::{base_mask, mask_to_base, reverse_complement};
use serde::{Deserialize, Serialize};

pub const AA_ORDER: &[char] = &[
    'A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W',
    'Y', '*',
];

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CodonSlot {
    pub aa: char,
    pub consensus: String,
    pub codons: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CodonTable {
    pub name: String,
    pub is_standard: bool,
    pub slots: Vec<CodonSlot>,
}

impl CodonTable {
    pub fn recompute_consensus(&mut self) {
        for slot in &mut self.slots {
            slot.consensus = compute_consensus_codon(&slot.codons);
        }
    }

    pub fn lookup_codon(&self, codon: &str) -> char {
        let upper = codon.to_ascii_uppercase().replace('U', "T");
        if upper.len() != 3 {
            return 'X';
        }
        let masks = [
            base_mask(upper.as_bytes()[0]),
            base_mask(upper.as_bytes()[1]),
            base_mask(upper.as_bytes()[2]),
        ];
        if masks.iter().any(|&m| m == 0) {
            return '*';
        }
        // If concrete, exact lookup
        if masks.iter().all(|&m| m.count_ones() == 1) {
            for slot in &self.slots {
                if slot.codons.iter().any(|c| c.eq_ignore_ascii_case(&upper)) {
                    return slot.aa;
                }
            }
            return 'X';
        }
        // For ambiguous codon: check if all expanded codons map to the same AA
        let mut found: Option<char> = None;
        for c0 in crate::model::iupac::expand_base(upper.as_bytes()[0]) {
            for c1 in crate::model::iupac::expand_base(upper.as_bytes()[1]) {
                for c2 in crate::model::iupac::expand_base(upper.as_bytes()[2]) {
                    let triplet = [*c0, *c1, *c2];
                    let s = std::str::from_utf8(&triplet).unwrap_or("");
                    let aa = self
                        .slots
                        .iter()
                        .find(|sl| sl.codons.iter().any(|c| c.eq_ignore_ascii_case(s)))
                        .map(|sl| sl.aa)
                        .unwrap_or('?');
                    match found {
                        None => found = Some(aa),
                        Some(prev) if prev == aa => {}
                        Some(_) => return '*', // Use '*' for indeterminate translation
                    }
                }
            }
        }
        found.unwrap_or('*')
    }

    pub fn consensus_for_aa(&self, aa: char) -> String {
        let u = aa.to_ascii_uppercase();
        if let Some(slot) = self.slots.iter().find(|s| s.aa == u) {
            if !slot.consensus.is_empty() {
                return slot.consensus.clone();
            }
        }
        "NNN".to_string()
    }

    /// Move a codon from its current amino acid slot to `target_aa` and update both consensus codons.
    pub fn move_codon(&mut self, codon: &str, target_aa: char) -> bool {
        if self.is_standard {
            return false;
        }
        let target = target_aa.to_ascii_uppercase();
        let codon_u = codon.to_ascii_uppercase();
        let mut removed = false;
        for slot in &mut self.slots {
            if let Some(pos) = slot.codons.iter().position(|c| c.eq_ignore_ascii_case(&codon_u)) {
                if slot.aa == target {
                    return true;
                }
                slot.codons.remove(pos);
                removed = true;
                break;
            }
        }
        if !removed {
            return false;
        }
        if let Some(dest) = self.slots.iter_mut().find(|s| s.aa == target) {
            dest.codons.push(codon_u);
        }
        self.recompute_consensus();
        true
    }
}

pub fn compute_consensus_codon(codons: &[String]) -> String {
    if codons.is_empty() {
        return String::new();
    }
    let mut m = [0u8; 3];
    for c in codons {
        let b = c.as_bytes();
        if b.len() >= 3 {
            m[0] |= base_mask(b[0]);
            m[1] |= base_mask(b[1]);
            m[2] |= base_mask(b[2]);
        }
    }
    [mask_to_base(m[0]), mask_to_base(m[1]), mask_to_base(m[2])]
        .iter()
        .collect()
}

/// Translate DNA sequence in frame `+1, +2, +3, -1, -2, -3`.
pub fn translate_dna(dna: &str, table: &CodonTable, frame: i8) -> String {
    let cleaned: String = dna
        .chars()
        .filter(|&c| c != '-' && c != ' ' && c != '\r' && c != '\n')
        .map(|c| c.to_ascii_uppercase())
        .collect();
    let oriented = if frame < 0 {
        reverse_complement(&cleaned)
    } else {
        cleaned
    };
    let offset = (frame.unsigned_abs().clamp(1, 3) - 1) as usize;
    if offset >= oriented.len() {
        return String::new();
    }
    let bytes = &oriented.as_bytes()[offset..];
    let mut out = String::with_capacity(bytes.len() / 3);
    for chunk in bytes.chunks_exact(3) {
        if let Ok(s) = std::str::from_utf8(chunk) {
            out.push(table.lookup_codon(s));
        }
    }
    out
}

/// Back-translate a protein sequence into degenerate DNA using each amino acid's consensus codon.
pub fn back_translate_protein(protein: &str, table: &CodonTable) -> String {
    let mut out = String::with_capacity(protein.len() * 3);
    for ch in protein.chars() {
        let u = ch.to_ascii_uppercase();
        if u == '-' || u == ' ' || u == '\r' || u == '\n' {
            continue;
        }
        out.push_str(&table.consensus_for_aa(u));
    }
    out
}

/// Load the 8 embedded public-domain NCBI genetic code tables.
pub fn load_embedded_codon_tables() -> Vec<CodonTable> {
    const RAW: &str = include_str!("../../assets/codons.json");
    serde_json::from_str(RAW).expect("embedded codons.json must be valid")
}
