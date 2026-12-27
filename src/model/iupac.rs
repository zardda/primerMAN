/// IUPAC degenerate nucleotide definitions and standard amino acid table.

pub const MASK_A: u8 = 1;
pub const MASK_C: u8 = 2;
pub const MASK_G: u8 = 4;
pub const MASK_T: u8 = 8;

#[derive(Debug, Clone, Copy)]
pub struct IupacInfo {
    pub code: char,
    pub meaning: &'static str,
    pub bases: &'static str,
    pub degeneracy: u8,
}

pub const IUPAC_TABLE: &[IupacInfo] = &[
    IupacInfo { code: 'A', meaning: "Adenine", bases: "A", degeneracy: 1 },
    IupacInfo { code: 'C', meaning: "Cytosine", bases: "C", degeneracy: 1 },
    IupacInfo { code: 'G', meaning: "Guanine", bases: "G", degeneracy: 1 },
    IupacInfo { code: 'T', meaning: "Thymine", bases: "T", degeneracy: 1 },
    IupacInfo { code: 'U', meaning: "Uracil (treated as T)", bases: "T", degeneracy: 1 },
    IupacInfo { code: 'R', meaning: "Purine (A or G)", bases: "AG", degeneracy: 2 },
    IupacInfo { code: 'Y', meaning: "Pyrimidine (C or T)", bases: "CT", degeneracy: 2 },
    IupacInfo { code: 'M', meaning: "Amino (A or C)", bases: "AC", degeneracy: 2 },
    IupacInfo { code: 'K', meaning: "Keto (G or T)", bases: "GT", degeneracy: 2 },
    IupacInfo { code: 'S', meaning: "Strong (G or C)", bases: "GC", degeneracy: 2 },
    IupacInfo { code: 'W', meaning: "Weak (A or T)", bases: "AT", degeneracy: 2 },
    IupacInfo { code: 'H', meaning: "Not G (A, C, or T)", bases: "ACT", degeneracy: 3 },
    IupacInfo { code: 'B', meaning: "Not A (C, G, or T)", bases: "CGT", degeneracy: 3 },
    IupacInfo { code: 'V', meaning: "Not T (A, C, or G)", bases: "ACG", degeneracy: 3 },
    IupacInfo { code: 'D', meaning: "Not C (A, G, or T)", bases: "AGT", degeneracy: 3 },
    IupacInfo { code: 'N', meaning: "Any base (A, C, G, or T)", bases: "ACGT", degeneracy: 4 },
];

#[derive(Debug, Clone, Copy)]
pub struct AminoAcidInfo {
    pub one: char,
    pub three: &'static str,
    pub name: &'static str,
    pub category: &'static str,
}

pub const AMINO_ACID_TABLE: &[AminoAcidInfo] = &[
    AminoAcidInfo { one: 'A', three: "Ala", name: "Alanine", category: "Nonpolar" },
    AminoAcidInfo { one: 'C', three: "Cys", name: "Cysteine", category: "Polar uncharged" },
    AminoAcidInfo { one: 'D', three: "Asp", name: "Aspartic acid", category: "Acidic" },
    AminoAcidInfo { one: 'E', three: "Glu", name: "Glutamic acid", category: "Acidic" },
    AminoAcidInfo { one: 'F', three: "Phe", name: "Phenylalanine", category: "Aromatic" },
    AminoAcidInfo { one: 'G', three: "Gly", name: "Glycine", category: "Nonpolar" },
    AminoAcidInfo { one: 'H', three: "His", name: "Histidine", category: "Basic" },
    AminoAcidInfo { one: 'I', three: "Ile", name: "Isoleucine", category: "Nonpolar" },
    AminoAcidInfo { one: 'K', three: "Lys", name: "Lysine", category: "Basic" },
    AminoAcidInfo { one: 'L', three: "Leu", name: "Leucine", category: "Nonpolar" },
    AminoAcidInfo { one: 'M', three: "Met", name: "Methionine", category: "Nonpolar (Start)" },
    AminoAcidInfo { one: 'N', three: "Asn", name: "Asparagine", category: "Polar uncharged" },
    AminoAcidInfo { one: 'P', three: "Pro", name: "Proline", category: "Nonpolar" },
    AminoAcidInfo { one: 'Q', three: "Gln", name: "Glutamine", category: "Polar uncharged" },
    AminoAcidInfo { one: 'R', three: "Arg", name: "Arginine", category: "Basic" },
    AminoAcidInfo { one: 'S', three: "Ser", name: "Serine", category: "Polar uncharged" },
    AminoAcidInfo { one: 'T', three: "Thr", name: "Threonine", category: "Polar uncharged" },
    AminoAcidInfo { one: 'V', three: "Val", name: "Valine", category: "Nonpolar" },
    AminoAcidInfo { one: 'W', three: "Trp", name: "Tryptophan", category: "Aromatic" },
    AminoAcidInfo { one: 'Y', three: "Tyr", name: "Tyrosine", category: "Aromatic" },
    AminoAcidInfo { one: '*', three: "Ter", name: "Stop codon", category: "Stop" },
];

#[inline]
pub fn base_mask(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => MASK_A,
        b'C' => MASK_C,
        b'G' => MASK_G,
        b'T' | b'U' => MASK_T,
        b'R' => MASK_A | MASK_G,
        b'Y' => MASK_C | MASK_T,
        b'M' => MASK_A | MASK_C,
        b'K' => MASK_G | MASK_T,
        b'S' => MASK_G | MASK_C,
        b'W' => MASK_A | MASK_T,
        b'H' => MASK_A | MASK_C | MASK_T,
        b'B' => MASK_C | MASK_G | MASK_T,
        b'V' => MASK_A | MASK_C | MASK_G,
        b'D' => MASK_A | MASK_G | MASK_T,
        b'N' | b'X' => MASK_A | MASK_C | MASK_G | MASK_T,
        _ => 0,
    }
}

#[inline]
pub fn mask_to_base(mask: u8) -> char {
    match mask & 0x0F {
        MASK_A => 'A',
        MASK_C => 'C',
        MASK_G => 'G',
        MASK_T => 'T',
        x if x == (MASK_A | MASK_G) => 'R',
        x if x == (MASK_C | MASK_T) => 'Y',
        x if x == (MASK_A | MASK_C) => 'M',
        x if x == (MASK_G | MASK_T) => 'K',
        x if x == (MASK_G | MASK_C) => 'S',
        x if x == (MASK_A | MASK_T) => 'W',
        x if x == (MASK_A | MASK_C | MASK_T) => 'H',
        x if x == (MASK_C | MASK_G | MASK_T) => 'B',
        x if x == (MASK_A | MASK_C | MASK_G) => 'V',
        x if x == (MASK_A | MASK_G | MASK_T) => 'D',
        x if x == 0x0F => 'N',
        _ => '-',
    }
}

#[inline]
pub fn comp_mask(m: u8) -> u8 {
    let mut out = 0u8;
    if m & MASK_A != 0 {
        out |= MASK_T;
    }
    if m & MASK_T != 0 {
        out |= MASK_A;
    }
    if m & MASK_C != 0 {
        out |= MASK_G;
    }
    if m & MASK_G != 0 {
        out |= MASK_C;
    }
    out
}

#[inline]
pub fn complement_base(b: char) -> char {
    match b.to_ascii_uppercase() {
        'A' => 'T',
        'T' | 'U' => 'A',
        'C' => 'G',
        'G' => 'C',
        'R' => 'Y',
        'Y' => 'R',
        'M' => 'K',
        'K' => 'M',
        'S' => 'S',
        'W' => 'W',
        'H' => 'D',
        'D' => 'H',
        'B' => 'V',
        'V' => 'B',
        'N' => 'N',
        '-' => '-',
        _ => b,
    }
}

pub fn complement_seq(seq: &str) -> String {
    seq.chars().map(complement_base).collect()
}

pub fn reverse_seq(seq: &str) -> String {
    seq.chars().rev().collect()
}

pub fn reverse_complement(seq: &str) -> String {
    seq.chars().rev().map(complement_base).collect()
}

#[inline]
pub fn is_valid_dna_char(c: char) -> bool {
    base_mask(c as u8) != 0
}

#[inline]
pub fn is_valid_protein_char(c: char) -> bool {
    matches!(
        c.to_ascii_uppercase(),
        'A' | 'C'
            | 'D'
            | 'E'
            | 'F'
            | 'G'
            | 'H'
            | 'I'
            | 'K'
            | 'L'
            | 'M'
            | 'N'
            | 'P'
            | 'Q'
            | 'R'
            | 'S'
            | 'T'
            | 'V'
            | 'W'
            | 'Y'
            | '*'
            | 'X'
            | 'B'
            | 'Z'
    )
}

pub fn sanitize_dna(raw: &str) -> String {
    raw.chars()
        .filter_map(|c| {
            let u = c.to_ascii_uppercase();
            if u == 'U' {
                Some('T')
            } else if is_valid_dna_char(u) {
                Some(u)
            } else {
                None
            }
        })
        .collect()
}

pub fn sanitize_dna_with_gaps(raw: &str) -> String {
    raw.chars()
        .filter_map(|c| {
            let u = c.to_ascii_uppercase();
            if u == 'U' {
                Some('T')
            } else if u == '-' || u == '.' {
                Some('-')
            } else if is_valid_dna_char(u) {
                Some(u)
            } else {
                None
            }
        })
        .collect()
}

pub fn sanitize_protein(raw: &str) -> String {
    raw.chars()
        .filter_map(|c| {
            let u = c.to_ascii_uppercase();
            if is_valid_protein_char(u) {
                Some(u)
            } else {
                None
            }
        })
        .collect()
}

#[inline]
pub fn is_ambiguous(b: u8) -> bool {
    base_mask(b).count_ones() > 1
}

/// Watson-Crick complementary bond check supporting IUPAC ambiguity codes.
#[inline]
pub fn bases_complement_match(a: u8, b: u8) -> bool {
    let ma = base_mask(a);
    let mb = base_mask(b);
    ma != 0 && mb != 0 && (ma & comp_mask(mb)) != 0
}

/// Sequence vs IUPAC pattern match check (e.g., enzyme recognition sites & motifs).
#[inline]
pub fn pattern_matches(seq_base: u8, pat_base: u8) -> bool {
    let ms = base_mask(seq_base);
    let mp = base_mask(pat_base);
    ms != 0 && mp != 0 && (ms & mp) != 0
}

/// Total degeneracy product of a DNA oligo (capped at u64::MAX).
pub fn degeneracy_factor(seq: &str) -> u64 {
    seq.bytes().fold(1u64, |acc, b| {
        let count = base_mask(b).count_ones() as u64;
        if count == 0 {
            acc
        } else {
            acc.saturating_mul(count)
        }
    })
}

/// Fraction (0..=100) of degenerate bases in the oligo.
pub fn degenerate_percent(seq: &str) -> f64 {
    if seq.is_empty() {
        return 0.0;
    }
    let deg = seq.bytes().filter(|&b| is_ambiguous(b)).count();
    (deg as f64 / seq.len() as f64) * 100.0
}

/// Number of degenerate bases inside the last `window` bases at the 3' end.
pub fn degenerate_count_3prime(seq: &str, window: usize) -> usize {
    let start = seq.len().saturating_sub(window);
    seq.as_bytes()[start..]
        .iter()
        .filter(|&&b| is_ambiguous(b))
        .count()
}

/// Expand an IUPAC base into its concrete DNA nucleotides.
pub fn expand_base(b: u8) -> &'static [u8] {
    match b.to_ascii_uppercase() {
        b'A' => b"A",
        b'C' => b"C",
        b'G' => b"G",
        b'T' | b'U' => b"T",
        b'R' => b"AG",
        b'Y' => b"CT",
        b'M' => b"AC",
        b'K' => b"GT",
        b'S' => b"CG",
        b'W' => b"AT",
        b'H' => b"ACT",
        b'B' => b"CGT",
        b'V' => b"ACG",
        b'D' => b"AGT",
        b'N' | b'X' => b"ACGT",
        _ => b"",
    }
}

/// GC percentage (0..=100) averaging ambiguous bases accurately.
pub fn gc_percent(seq: &str) -> f64 {
    if seq.is_empty() {
        return 0.0;
    }
    let mut gc_sum = 0.0f64;
    let mut total = 0.0f64;
    for b in seq.bytes() {
        let m = base_mask(b);
        if m == 0 {
            continue;
        }
        let n = m.count_ones() as f64;
        let gc = (m & (MASK_G | MASK_C)).count_ones() as f64;
        gc_sum += gc / n;
        total += 1.0;
    }
    if total == 0.0 {
        0.0
    } else {
        (gc_sum / total) * 100.0
    }
}

/// Convert 0-based index into 5' sequence number, skipping 0 (-2, -1, 1, 2).
pub fn seq_number_at(start_5p: i32, idx: usize) -> i32 {
    let base = if start_5p == 0 { 1 } else { start_5p };
    let off = idx as i64;
    if base > 0 {
        (base as i64 + off).clamp(i32::MIN as i64, i32::MAX as i64) as i32
    } else {
        let raw = base as i64 + off;
        if raw >= 0 {
            (raw + 1).clamp(i32::MIN as i64, i32::MAX as i64) as i32
        } else {
            raw.clamp(i32::MIN as i64, i32::MAX as i64) as i32
        }
    }
}

/// Inverse of `seq_number_at`: returns None if `seq_no == 0` or out of bounds.
pub fn idx_from_seq_number(start_5p: i32, seq_no: i32, seq_len: usize) -> Option<usize> {
    if seq_no == 0 {
        return None;
    }
    let base = if start_5p == 0 { 1 } else { start_5p };
    let diff = if base > 0 {
        if seq_no < base {
            return None;
        }
        (seq_no as i64) - (base as i64)
    } else if seq_no < 0 {
        if seq_no < base {
            return None;
        }
        (seq_no as i64) - (base as i64)
    } else {
        (seq_no as i64) - (base as i64) - 1
    };
    if diff >= 0 && (diff as usize) < seq_len {
        Some(diff as usize)
    } else {
        None
    }
}

pub fn aa_info(one: char) -> Option<&'static AminoAcidInfo> {
    let u = one.to_ascii_uppercase();
    AMINO_ACID_TABLE.iter().find(|a| a.one == u)
}
