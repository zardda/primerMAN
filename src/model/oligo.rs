use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// Oligo Database record (7 fields compatible with dBASE III `.ODB` schema).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct OligoRecord {
    pub name: String,
    pub source: String,
    pub memo: String,
    pub length: usize,
    pub gc_pct: f64,
    pub tm: f64,
    pub seq: String,
}

impl OligoRecord {
    pub fn new(name: String, source: String, memo: String, seq: String) -> Self {
        let mut r = Self {
            name: truncate_ascii(&name, 20),
            source: truncate_ascii(&source, 70),
            memo: truncate_ascii(&memo, 70),
            length: 0,
            gc_pct: 0.0,
            tm: 0.0,
            seq: crate::model::iupac::sanitize_dna(&seq)
                .chars()
                .take(200)
                .collect(),
        };
        r.recompute_props();
        r
    }

    pub fn recompute_props(&mut self) {
        self.seq = crate::model::iupac::sanitize_dna(&self.seq)
            .chars()
            .take(200)
            .collect();
        self.length = self.seq.len();
        self.gc_pct = crate::model::iupac::gc_percent(&self.seq);
        if self.length >= 2 {
            // Oligo DB default conditions: 50 nM DNA and 50 mM Na+
            let params = OligoTmParams {
                dna_conc_nm: 50.0,
                salt_mm: 50.0,
                ..Default::default()
            };
            self.tm = crate::bio::oligo_tools::calc_oligo_tm(&self.seq, &params).hyb_tm;
        } else {
            self.tm = 0.0;
        }
    }
}

fn truncate_ascii(s: &str, max_chars: usize) -> String {
    s.trim().chars().take(max_chars).collect()
}

/// Oligo Database (dBASE III `.ODB` format).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OligoDatabase {
    pub name: String,
    pub file_path: Option<PathBuf>,
    pub last_updated: String,
    pub records: Vec<OligoRecord>,
}

impl Default for OligoDatabase {
    fn default() -> Self {
        Self {
            name: "Default.odb".to_string(),
            file_path: None,
            last_updated: chrono::Local::now().format("%Y-%m-%d").to_string(),
            records: Vec::new(),
        }
    }
}

const ODB_FIELDS: [(&str, usize); 7] = [
    ("NAME", 20),
    ("SOURCE", 70),
    ("MEMO", 70),
    ("LENGTH", 5),
    ("GC%", 5),
    ("TM", 6),
    ("SEQ", 200),
];

impl OligoDatabase {
    /// Load a dBASE III `.ODB` oligo database file.
    pub fn load_odb(path: &Path) -> Result<Self, String> {
        let bytes = std::fs::read(path).map_err(|e| format!("Failed to read ODB file: {}", e))?;
        let name = path
            .file_name()
            .map(|s| s.to_string_lossy().to_string())
            .unwrap_or_else(|| "oligo.odb".to_string());
        let mut db = Self::parse_odb_bytes(&bytes, name)?;
        db.file_path = Some(path.to_path_buf());
        Ok(db)
    }

    pub fn parse_odb_bytes(buf: &[u8], name: String) -> Result<Self, String> {
        if buf.len() < 33 {
            return Err("ODB file too short to be valid dBASE III.".to_string());
        }
        let ver = buf[0];
        if ver != 0x03 && ver != 0x83 {
            return Err(format!("Unsupported dBASE version byte: 0x{:02x}", ver));
        }
        let yy = buf[1] as i32;
        let year = if yy < 80 { 2000 + yy } else { 1900 + yy };
        let mm = buf[2];
        let dd = buf[3];
        let last_updated = format!("{:04}-{:02}-{:02}", year, mm, dd);

        let nrec = u32::from_le_bytes([buf[4], buf[5], buf[6], buf[7]]) as usize;
        let hdr_len = u16::from_le_bytes([buf[8], buf[9]]) as usize;
        let rec_len = u16::from_le_bytes([buf[10], buf[11]]) as usize;
        if hdr_len > buf.len() || rec_len < 2 {
            return Err("Corrupt ODB header dimensions.".to_string());
        }

        // Parse field descriptors
        let mut fields: Vec<(String, usize)> = Vec::new();
        let mut off = 32usize;
        while off + 32 <= hdr_len && buf[off] != 0x0D {
            let fname_end = buf[off..off + 11]
                .iter()
                .position(|&b| b == 0)
                .unwrap_or(11);
            let fname = String::from_utf8_lossy(&buf[off..off + fname_end])
                .trim()
                .to_ascii_uppercase();
            let flen = buf[off + 16] as usize;
            fields.push((fname, flen));
            off += 32;
        }
        if fields.is_empty() {
            return Err("ODB file defines no fields.".to_string());
        }

        let mut records = Vec::with_capacity(nrec);
        let mut pos = hdr_len;
        for _ in 0..nrec {
            if pos + rec_len > buf.len() {
                break;
            }
            let rec = &buf[pos..pos + rec_len];
            pos += rec_len;
            if rec[0] == b'*' {
                continue; // Deleted record marker
            }
            let mut c = 1usize;
            let mut r_name = String::new();
            let mut r_source = String::new();
            let mut r_memo = String::new();
            let mut r_len = 0usize;
            let mut r_gc = 0.0f64;
            let mut r_tm = 0.0f64;
            let mut r_seq = String::new();

            for (fname, flen) in &fields {
                if c + flen > rec.len() {
                    break;
                }
                let raw_slice = &rec[c..c + flen];
                let end = raw_slice.iter().position(|&b| b == 0).unwrap_or(raw_slice.len());
                let val = String::from_utf8_lossy(&raw_slice[..end]).trim().to_string();
                c += flen;
                match fname.as_str() {
                    "NAME" => r_name = val,
                    "SOURCE" => r_source = val,
                    "MEMO" => r_memo = val,
                    "LENGTH" => r_len = val.parse::<usize>().unwrap_or(0),
                    "GC%" => r_gc = val.parse::<f64>().unwrap_or(0.0),
                    "TM" => r_tm = val.parse::<f64>().unwrap_or(0.0),
                    "SEQ" => r_seq = val.to_ascii_uppercase(),
                    _ => {}
                }
            }
            if r_len == 0 {
                r_len = r_seq.len();
            }
            records.push(OligoRecord {
                name: r_name,
                source: r_source,
                memo: r_memo,
                length: r_len,
                gc_pct: r_gc,
                tm: r_tm,
                seq: r_seq,
            });
        }

        Ok(Self {
            name,
            file_path: None,
            last_updated,
            records,
        })
    }

    /// Serialize into dBASE III `.ODB` bytes.
    pub fn to_odb_bytes(&self) -> Vec<u8> {
        let hdr_len: u16 = 32 + (ODB_FIELDS.len() as u16) * 32 + 1;
        let rec_len: u16 = 1 + ODB_FIELDS.iter().map(|(_, l)| *l as u16).sum::<u16>();
        let nrec = self.records.len() as u32;

        let mut buf = Vec::with_capacity(hdr_len as usize + self.records.len() * rec_len as usize + 1);
        // 32-byte dBASE III header
        let mut hdr = [0u8; 32];
        hdr[0] = 0x03;
        let now = chrono::Local::now();
        hdr[1] = (now.format("%Y").to_string().parse::<i32>().unwrap_or(2026) - 1900)
            .clamp(0, 255) as u8;
        hdr[2] = now.format("%m").to_string().parse::<u8>().unwrap_or(1);
        hdr[3] = now.format("%d").to_string().parse::<u8>().unwrap_or(1);
        hdr[4..8].copy_from_slice(&nrec.to_le_bytes());
        hdr[8..10].copy_from_slice(&hdr_len.to_le_bytes());
        hdr[10..12].copy_from_slice(&rec_len.to_le_bytes());
        buf.extend_from_slice(&hdr);

        // Field descriptors
        for (fname, flen) in ODB_FIELDS {
            let mut fd = [0u8; 32];
            let nb = fname.as_bytes();
            fd[..nb.len().min(11)].copy_from_slice(&nb[..nb.len().min(11)]);
            fd[11] = b'C';
            fd[16] = flen as u8;
            buf.extend_from_slice(&fd);
        }
        buf.push(0x0D); // Header terminator

        let write_field = |out: &mut Vec<u8>, s: &str, width: usize| {
            let b = s.as_bytes();
            let copy_len = b.len().min(width);
            out.extend_from_slice(&b[..copy_len]);
            out.extend(std::iter::repeat(0u8).take(width - copy_len));
        };

        for r in &self.records {
            buf.push(b' '); // Active record marker
            write_field(&mut buf, &r.name, 20);
            write_field(&mut buf, &r.source, 70);
            write_field(&mut buf, &r.memo, 70);
            write_field(&mut buf, &format!("{}", r.length), 5);
            write_field(&mut buf, &format!("{:.1}", r.gc_pct), 5);
            write_field(&mut buf, &format!("{:.1}", r.tm), 6);
            write_field(&mut buf, &r.seq, 200);
        }
        buf.push(0x1A); // EOF marker
        buf
    }

    pub fn save_odb(&mut self, path: &Path) -> Result<(), String> {
        let bytes = self.to_odb_bytes();
        std::fs::write(path, bytes).map_err(|e| format!("Failed to save ODB: {}", e))?;
        self.file_path = Some(path.to_path_buf());
        self.last_updated = chrono::Local::now().format("%Y-%m-%d").to_string();
        if let Some(fname) = path.file_name() {
            self.name = fname.to_string_lossy().to_string();
        }
        Ok(())
    }

    /// Import records from `//` delimited text format.
    /// Returns the number of records imported.
    pub fn import_text(&mut self, text: &str) -> usize {
        let mut added = 0usize;
        for block in text.split("//") {
            let mut name = String::new();
            let mut source = String::new();
            let mut memo = String::new();
            let mut seq = String::new();
            for line in block.lines() {
                let t = line.trim();
                if t.is_empty() {
                    continue;
                }
                if let Some(v) = strip_field_ci(t, "NAME") {
                    name = v.to_string();
                } else if let Some(v) = strip_field_ci(t, "SOURCE") {
                    source = v.to_string();
                } else if let Some(v) = strip_field_ci(t, "MEMO") {
                    memo = v.to_string();
                } else if let Some(v) = strip_field_ci(t, "SEQ") {
                    seq = v.to_string();
                }
            }
            if !name.is_empty() && !seq.is_empty() {
                self.records.push(OligoRecord::new(name, source, memo, seq));
                added += 1;
            }
        }
        if added > 0 {
            self.last_updated = chrono::Local::now().format("%Y-%m-%d").to_string();
        }
        added
    }

    /// Export records into `//` text format.
    pub fn export_text(&self) -> String {
        let mut out = String::new();
        for r in &self.records {
            out.push_str(&format!(
                "//\nNAME {}\nSOURCE {}\nMEMO {}\nLENGTH {}\nGC% {:.1}\nTM {:.1}\nSEQ {}\n",
                r.name, r.source, r.memo, r.length, r.gc_pct, r.tm, r.seq
            ));
        }
        out
    }

    /// Filter records using length query syntax: `""` (all), `"23"`, `">23"`, `"<23"`.
    pub fn matches_length_query(len: usize, query: &str) -> bool {
        let q = query.trim();
        if q.is_empty() {
            return true;
        }
        if let Some(rest) = q.strip_prefix('>') {
            if let Ok(n) = rest.trim().parse::<usize>() {
                return len > n;
            }
        } else if let Some(rest) = q.strip_prefix('<') {
            if let Ok(n) = rest.trim().parse::<usize>() {
                return len < n;
            }
        } else if let Ok(n) = q.parse::<usize>() {
            return len == n;
        }
        true
    }
}

fn strip_field_ci<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    if line.len() > key.len()
        && line[..key.len()].eq_ignore_ascii_case(key)
        && line.as_bytes()[key.len()].is_ascii_whitespace()
    {
        Some(line[key.len()..].trim())
    } else {
        None
    }
}

// ---------------------------------------------------------------------------
// Oligo Analysis Parameter & Result Types
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum HybridizationType {
    DnaDna,
    DnaRna,
    RnaRna,
}

impl HybridizationType {
    pub fn code(&self) -> &'static str {
        match self {
            Self::DnaDna => "D:D",
            Self::DnaRna => "D:R",
            Self::RnaRna => "R:R",
        }
    }

    pub fn label(&self) -> &'static str {
        match self {
            Self::DnaDna => "DNA:DNA",
            Self::DnaRna => "DNA:RNA",
            Self::RnaRna => "RNA:RNA",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OligoTmParams {
    pub dna_conc_nm: f64,
    pub salt_mm: f64,
    pub hyb_type: HybridizationType,
    pub formamide_pct: f64,
    pub mismatch_count: usize,
}

impl Default for OligoTmParams {
    fn default() -> Self {
        Self {
            dna_conc_nm: 50.0,
            salt_mm: 50.0,
            hyb_type: HybridizationType::DnaDna,
            formamide_pct: 0.0,
            mismatch_count: 0,
        }
    }
}

#[derive(Debug, Clone)]
pub struct OligoTmResult {
    pub length: usize,
    pub count_a: usize,
    pub count_c: usize,
    pub count_g: usize,
    pub count_t: usize,
    pub count_other: usize,
    pub gc_pct: f64,
    pub mw_kda: f64,
    pub thermo_tm: f64,
    pub hyb_tm: f64,
    pub gc_at_tm: f64,
    pub report_text: String,
}

#[derive(Debug, Clone)]
pub struct MfeFoldResult {
    pub seq: String,
    pub dot_bracket: String,
    pub pairs: Vec<(usize, usize)>,
    pub min_dg_kcal: f64,
}

#[derive(Debug, Clone)]
pub struct DnaCompHit {
    pub match_len: usize,
    pub pos_1based: usize,
    pub strand_plus: bool,
    pub diagram_lines: Vec<String>,
}

#[derive(Debug, Clone)]
pub struct TwoPrimerCompResult {
    pub max_cont_len: usize,
    pub cont_dg: f64,
    pub cont_diagram: Vec<String>,
    pub max_discont_len: usize,
    pub discont_diagram: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MisprimingParams {
    pub score_match: f32,
    pub score_mismatch: f32,
    pub score_gt: f32,
    pub weight_3p_len: usize,
    pub max_3p_weight: f32,
    pub gap_open: f32,
    pub gap_extend: f32,
    pub scan_both_strands: bool,
    pub auto_cutoff: bool,
    pub cutoff_score: f32,
}

impl Default for MisprimingParams {
    fn default() -> Self {
        // Default 3'-weighted mispriming parameters
        Self {
            score_match: 2.0,
            score_mismatch: -2.0,
            score_gt: 1.0,
            weight_3p_len: 9,
            max_3p_weight: 10.0,
            gap_open: -2.0,
            gap_extend: -2.0,
            scan_both_strands: true,
            auto_cutoff: true,
            cutoff_score: 90.0,
        }
    }
}

#[derive(Debug, Clone)]
pub struct MisprimingHit {
    pub pos_1based: usize,
    pub strand_plus: bool,
    pub score: f32,
    pub max_possible_score: f32,
    pub pct_max: f32,
    pub diagram_lines: Vec<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum RestrictionSiteFilter {
    Ignore,
    KeepWithSites,
    KeepWithoutSites,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum PcrSortBy {
    Position,
    ProductSize,
    TmSum,
    TmDiff,
    MisprimingScore,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PcrStep1Params {
    pub product_min: usize,
    pub product_max: usize,
    pub sense_from: usize,
    pub sense_to: usize,
    pub anti_from: usize,
    pub anti_to: usize,
    pub len_min: usize,
    pub len_max: usize,
    pub tm_min: f64,
    pub tm_max: f64,
    pub gc_min: f64,
    pub gc_max: f64,
    pub dna_conc_nm: f64,
    pub salt_mm: f64,
    pub shortest_only: bool,
    // Disqualification parameters
    pub max_3p_dimer: usize,
    pub max_polyn: usize,
    pub max_hairpin_bp: usize,
    pub unique_3p_len: usize,
    // Southern blot / Hybridization product probe parameters
    pub product_for_hybridization: bool,
    pub product_tm_min: f64,
    pub product_tm_max: f64,
    pub product_gc_min: f64,
    pub product_gc_max: f64,
    pub product_salt_mm: f64,
    pub product_max_polyn: usize,
}

impl Default for PcrStep1Params {
    fn default() -> Self {
        Self {
            product_min: 400,
            product_max: 600,
            sense_from: 1,
            sense_to: 500,
            anti_from: 1,
            anti_to: 500,
            len_min: 18,
            len_max: 21,
            tm_min: 62.0,
            tm_max: 65.0,
            gc_min: 40.0,
            gc_max: 60.0,
            dna_conc_nm: 50.0,
            salt_mm: 50.0,
            shortest_only: false,
            max_3p_dimer: 3,
            max_polyn: 3,
            max_hairpin_bp: 3,
            unique_3p_len: 6,
            product_for_hybridization: false,
            product_tm_min: 70.0,
            product_tm_max: 90.0,
            product_gc_min: 40.0,
            product_gc_max: 70.0,
            product_salt_mm: 200.0,
            product_max_polyn: 8,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PcrStep2Params {
    pub max_primer_interaction: usize,
    pub max_tm_diff: f64,
    pub check_mispriming: bool,
    pub mispriming_cutoff: f32,
    pub restriction_filter: RestrictionSiteFilter,
}

impl Default for PcrStep2Params {
    fn default() -> Self {
        Self {
            max_primer_interaction: 7,
            max_tm_diff: 2.0,
            check_mispriming: false,
            mispriming_cutoff: 90.0,
            restriction_filter: RestrictionSiteFilter::Ignore,
        }
    }
}

#[derive(Debug, Clone)]
pub struct PcrCandidate {
    pub pos_1based: usize,
    pub strand_sense: bool,
    pub seq: String,
    pub length: usize,
    pub gc_pct: f64,
    pub tm: f64,
    pub mispriming_score: f32,
}

#[derive(Debug, Clone)]
pub struct PcrPair {
    pub sense: PcrCandidate,
    pub antisense: PcrCandidate,
    pub product_size: usize,
    pub product_tm: f64,
    pub product_gc: f64,
    pub max_interaction: usize,
    pub tm_diff: f64,
    pub max_mispriming_score: f32,
}

#[derive(Debug, Clone)]
pub struct OligoDbSearchHit {
    pub oligo_name: String,
    pub doc_name: String,
    pub pos_1based: usize,
    pub strand_plus: bool,
    pub match_len: usize,
    pub mismatches: usize,
    pub matched_seq: String,
}
