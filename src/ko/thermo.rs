use crate::bio::structure::{find_dimers, find_hairpins};
use crate::bio::thermo::{calc_duplex_dg, calc_primer_tm};
use crate::model::preferences::Preferences;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, VecDeque};
use std::sync::Mutex;

const CACHE_MAX: usize = 300_000;

#[inline]
pub fn comp_byte(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'N' => b'N',
        b'a' => b't',
        b't' => b'a',
        b'c' => b'g',
        b'g' => b'c',
        b'n' => b'n',
        other => other,
    }
}

pub fn rc_bytes(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| comp_byte(b)).collect()
}

pub fn rc(seq: &str) -> String {
    let out = rc_bytes(seq.as_bytes());
    String::from_utf8(out).unwrap_or_else(|_| {
        seq.chars()
            .rev()
            .map(|c| match c {
                'A' => 'T',
                'T' => 'A',
                'C' => 'G',
                'G' => 'C',
                'N' => 'N',
                'a' => 't',
                't' => 'a',
                'c' => 'g',
                'g' => 'c',
                'n' => 'n',
                other => other,
            })
            .collect()
    })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ThermoBackend {
    PrimerMan,
    SantaLucia,
}

impl Default for ThermoBackend {
    fn default() -> Self {
        Self::PrimerMan
    }
}

impl ThermoBackend {
    pub fn model_name(&self) -> &'static str {
        match self {
            Self::PrimerMan => "primerMAN",
            Self::SantaLucia => "SantaLucia",
        }
    }

    pub fn source_name(&self) -> &'static str {
        match self {
            Self::PrimerMan => "primerman-main",
            Self::SantaLucia => "santalucia-compat",
        }
    }

    pub fn version(&self) -> &'static str {
        match self {
            Self::PrimerMan => "Breslauer-1986 / Freier-Rychlik",
            Self::SantaLucia => "SantaLucia-1998",
        }
    }

    pub fn label(&self, zh: bool) -> &'static str {
        match self {
            Self::PrimerMan => {
                if zh {
                    "primerMAN 主引擎 (Breslauer 1986 + 首选项体系)"
                } else {
                    "primerMAN Main (Breslauer 1986 + Prefs)"
                }
            }
            Self::SantaLucia => {
                if zh {
                    "SantaLucia 1998 (原版兼容模式)"
                } else {
                    "SantaLucia 1998 (Compat Mode)"
                }
            }
        }
    }
}

struct BoundedMap<K, V> {
    map: HashMap<K, V>,
    order: VecDeque<K>,
    cap: usize,
}

impl<K: Eq + std::hash::Hash + Clone, V: Copy> BoundedMap<K, V> {
    fn new(cap: usize) -> Self {
        Self {
            map: HashMap::new(),
            order: VecDeque::new(),
            cap,
        }
    }

    fn get(&self, k: &K) -> Option<V> {
        self.map.get(k).copied()
    }

    fn insert(&mut self, k: K, v: V) {
        if self.map.contains_key(&k) {
            self.map.insert(k, v);
            return;
        }
        if self.map.len() >= self.cap {
            if let Some(old) = self.order.pop_front() {
                self.map.remove(&old);
            }
        }
        self.order.push_back(k.clone());
        self.map.insert(k, v);
    }
}

struct ThermoCache {
    tm: BoundedMap<String, f64>,
    hp: BoundedMap<String, f64>,
    hd: BoundedMap<String, f64>,
    he: BoundedMap<(String, String), (f64, f64)>,
}

impl ThermoCache {
    fn new() -> Self {
        let quarter = CACHE_MAX / 4;
        Self {
            tm: BoundedMap::new(quarter),
            hp: BoundedMap::new(quarter),
            hd: BoundedMap::new(quarter),
            he: BoundedMap::new(quarter),
        }
    }
}

/// Find the strongest ungapped duplex run (>= 3 bp) between `a` and `b` and estimate its Tm
/// using primerMAN's Breslauer (1986) + Freier/Rychlik salt-corrected Tm formula.
fn primerman_duplex_td(a: &str, b: &str, prefs: &Preferences) -> f64 {
    let ab = a.as_bytes();
    let rcb = rc_bytes(b.as_bytes());
    let la = ab.len() as isize;
    let lb = rcb.len() as isize;
    let min_run = 3isize;
    let mut best_dg = 0.0_f64;
    let mut best_len = 0usize;
    let mut best_range: Option<(usize, usize)> = None;

    for shift in -(lb - 1)..la {
        let i0 = 0.max(shift);
        let i1 = la.min(lb + shift);
        if (i1 - i0) < min_run {
            continue;
        }
        let mut start: Option<usize> = None;
        for i in i0..=i1 {
            let matched = i < i1
                && ab[i as usize].to_ascii_uppercase()
                    == rcb[(i - shift) as usize].to_ascii_uppercase();
            if matched && start.is_none() {
                start = Some(i as usize);
            } else if !matched {
                if let Some(s) = start.take() {
                    let e = i as usize;
                    let len = e - s;
                    if len >= min_run as usize {
                        if let Ok(seg) = std::str::from_utf8(&ab[s..e]) {
                            let dg = calc_duplex_dg(seg, prefs.free_energy_temp_c);
                            if best_range.is_none()
                                || dg < best_dg - 1e-9
                                || ((dg - best_dg).abs() <= 1e-9 && len > best_len)
                            {
                                best_dg = dg;
                                best_len = len;
                                best_range = Some((s, e));
                            }
                        }
                    }
                }
            }
        }
    }

    if let Some((s, e)) = best_range {
        if let Ok(seg) = std::str::from_utf8(&ab[s..e]) {
            return calc_primer_tm(seg, prefs);
        }
    }
    0.0
}

pub struct ThermoCalc {
    backend: ThermoBackend,
    prefs: Preferences,
    cache: Mutex<ThermoCache>,
}

impl ThermoCalc {
    pub fn new(backend: ThermoBackend) -> Self {
        Self::new_with_prefs(backend, Preferences::default())
    }

    pub fn new_with_prefs(backend: ThermoBackend, prefs: Preferences) -> Self {
        Self {
            backend,
            prefs,
            cache: Mutex::new(ThermoCache::new()),
        }
    }

    pub fn with_primerman_prefs(prefs: Preferences) -> Self {
        Self::new_with_prefs(ThermoBackend::PrimerMan, prefs)
    }

    pub fn backend(&self) -> ThermoBackend {
        self.backend
    }

    pub fn prefs(&self) -> &Preferences {
        &self.prefs
    }

    pub fn tm(&self, seq: &str) -> f64 {
        {
            let guard = self.cache.lock().unwrap();
            if let Some(v) = guard.tm.get(&seq.to_string()) {
                return v;
            }
        }
        let v = match self.backend {
            ThermoBackend::PrimerMan => calc_primer_tm(seq, &self.prefs),
            ThermoBackend::SantaLucia => pure_thermo::tm(seq, 50.0, 50e-9),
        };
        let mut guard = self.cache.lock().unwrap();
        guard.tm.insert(seq.to_string(), v);
        v
    }

    pub fn dhairpin(&self, seq: &str) -> f64 {
        {
            let guard = self.cache.lock().unwrap();
            if let Some(v) = guard.hp.get(&seq.to_string()) {
                return v;
            }
        }
        let v = match self.backend {
            ThermoBackend::PrimerMan => find_hairpins(seq, self.prefs.free_energy_temp_c)
                .first()
                .map(|s| s.dg)
                .unwrap_or(0.0),
            ThermoBackend::SantaLucia => pure_thermo::hairpin(seq, 50.0, 50e-9).0,
        };
        let mut guard = self.cache.lock().unwrap();
        guard.hp.insert(seq.to_string(), v);
        v
    }

    pub fn dhomodim(&self, seq: &str) -> f64 {
        {
            let guard = self.cache.lock().unwrap();
            if let Some(v) = guard.hd.get(&seq.to_string()) {
                return v;
            }
        }
        let v = match self.backend {
            ThermoBackend::PrimerMan => find_dimers(seq, seq, true, self.prefs.free_energy_temp_c)
                .first()
                .map(|s| s.dg)
                .unwrap_or(0.0),
            ThermoBackend::SantaLucia => pure_thermo::homodimer(seq, 50.0, 50e-9).0,
        };
        let mut guard = self.cache.lock().unwrap();
        guard.hd.insert(seq.to_string(), v);
        v
    }

    fn heterodimer_pair(&self, a: &str, b: &str) -> (f64, f64) {
        let (x, y) = if a <= b { (a, b) } else { (b, a) };
        let key = (x.to_string(), y.to_string());
        {
            let guard = self.cache.lock().unwrap();
            if let Some(v) = guard.he.get(&key) {
                return v;
            }
        }
        let v = match self.backend {
            ThermoBackend::PrimerMan => {
                let dg = find_dimers(x, y, false, self.prefs.free_energy_temp_c)
                    .first()
                    .map(|s| s.dg)
                    .unwrap_or(0.0);
                let td = primerman_duplex_td(x, y, &self.prefs);
                (dg, td)
            }
            ThermoBackend::SantaLucia => pure_thermo::heterodimer(x, y, 50.0, 50e-9),
        };
        let mut guard = self.cache.lock().unwrap();
        guard.he.insert(key, v);
        v
    }

    pub fn dhetero(&self, a: &str, b: &str) -> f64 {
        self.heterodimer_pair(a, b).0
    }

    pub fn thetero(&self, a: &str, b: &str) -> f64 {
        self.heterodimer_pair(a, b).1
    }
}

// ============================================================================
// Pure-Rust SantaLucia (1998) nearest-neighbor thermodynamics (SantaLucia 1998, exact parity with Python)
// ============================================================================
pub mod pure_thermo {
    use super::rc_bytes;

    const INIT_DH_GC: f64 = 0.2;
    const INIT_DH_AT: f64 = 2.2;
    const INIT_DS_GC: f64 = -5.7;
    const INIT_DS_AT: f64 = 6.9;
    const R_GAS: f64 = 1.987;

    #[inline]
    fn base_idx(b: u8) -> Option<usize> {
        match b {
            b'A' => Some(0),
            b'C' => Some(1),
            b'G' => Some(2),
            b'T' => Some(3),
            _ => None,
        }
    }

    #[inline]
    fn nn_dh_ds(a: u8, b: u8) -> Option<(f64, f64)> {
        let idx = base_idx(a)? * 4 + base_idx(b)?;
        // Order: A=0, C=1, G=2, T=3
        const TABLE: [(f64, f64); 16] = [
            (-7.9, -22.2),  // AA
            (-8.4, -22.4),  // AC
            (-7.8, -21.0),  // AG
            (-7.2, -20.4),  // AT
            (-8.5, -22.7),  // CA
            (-8.0, -19.9),  // CC
            (-10.6, -27.2), // CG
            (-7.8, -21.0),  // CT
            (-8.2, -22.2),  // GA
            (-9.8, -24.4),  // GC
            (-8.0, -19.9),  // GG
            (-8.4, -22.4),  // GT
            (-7.2, -21.3),  // TA
            (-8.2, -22.2),  // TC
            (-8.5, -22.7),  // TG
            (-7.9, -22.2),  // TT
        ];
        Some(TABLE[idx])
    }

    #[inline]
    fn loop_pen(n: usize) -> f64 {
        match n {
            0..=2 => 99.0,
            3 => 3.4,
            4 => 2.8,
            5 => 2.3,
            6 => 2.0,
            7 => 1.8,
            8 => 1.7,
            9 => 1.6,
            10..=30 => 1.6 + 0.35 * ((n as f64) / 9.0).ln() + 0.02 * ((n - 9) as f64),
            _ => {
                1.6 + 0.35 * (30.0_f64 / 9.0).ln()
                    + 0.02 * 21.0
                    + 0.5 * ((n as f64) / 30.0).ln()
            }
        }
    }

    #[inline]
    fn salt_ds(n_pairs: usize, na_mm: f64) -> f64 {
        0.368 * ((n_pairs as f64) - 1.0) * (na_mm / 1000.0).ln()
    }

    fn stem_thermo(arm: &[u8], na_mm: f64) -> (f64, f64, f64) {
        let mut dh = 0.0;
        let mut ds = 0.0;
        for w in arm.windows(2) {
            if let Some((h, s)) = nn_dh_ds(w[0], w[1]) {
                dh += h;
                ds += s;
            }
        }
        if arm[0] == b'G' || arm[0] == b'C' {
            dh += INIT_DH_GC;
            ds += INIT_DS_GC;
        } else {
            dh += INIT_DH_AT;
            ds += INIT_DS_AT;
        }
        let last = arm[arm.len() - 1];
        if last == b'G' || last == b'C' {
            dh += INIT_DH_GC;
            ds += INIT_DS_GC;
        } else {
            dh += INIT_DH_AT;
            ds += INIT_DS_AT;
        }
        ds += salt_ds(arm.len(), na_mm);
        let dg = dh - 310.15 * ds / 1000.0;
        (dg, dh, ds)
    }

    fn td(dh: f64, ds: f64, c_m: f64) -> f64 {
        let denom = ds / 1000.0 + R_GAS * c_m.ln() / 1000.0;
        if denom >= 0.0 {
            return 99.0;
        }
        dh / denom - 273.15
    }

    fn has_homopolymer(arm: &[u8], k: usize) -> bool {
        if arm.len() < k {
            return false;
        }
        for w in arm.windows(k) {
            let b = w[0];
            if matches!(b, b'A' | b'C' | b'G' | b'T') && w.iter().all(|&x| x == b) {
                return true;
            }
        }
        false
    }

    pub fn hairpin(seq: &str, na_mm: f64, _c_m: f64) -> (f64, f64, f64) {
        let s = seq.as_bytes();
        let n = s.len();
        let min_stem = 3usize;
        let min_loop = 3usize;
        let max_loop = 30usize;
        let mut best = (0.0_f64, 0.0_f64, 0.0_f64);
        if n <= 2 * min_loop {
            return best;
        }
        for p in 0..(n - 2 * min_loop) {
            let s_max = 9.min((n - p) / 2);
            if s_max < min_stem {
                continue;
            }
            for stem_len in min_stem..=s_max {
                let arm = &s[p..p + stem_len];
                if has_homopolymer(arm, 4) {
                    continue;
                }
                let rcar = rc_bytes(arm);
                let mut q = p + stem_len + min_loop;
                while q + stem_len <= n {
                    if &s[q..q + stem_len] == rcar.as_slice() {
                        let loop_len = q - (p + stem_len);
                        if loop_len > max_loop {
                            break;
                        }
                        let (mut dg, dh, ds) = stem_thermo(arm, na_mm);
                        dg += loop_pen(loop_len);
                        if dg < best.0 {
                            best = (dg, dh, ds);
                        }
                        break;
                    }
                    q += 1;
                }
            }
        }
        best
    }

    fn duplex(a: &[u8], b: &[u8], na_mm: f64, min_run: usize) -> (f64, f64, f64) {
        let rcb = rc_bytes(b);
        let la = a.len() as isize;
        let lb = rcb.len() as isize;
        let mut best = (0.0_f64, 0.0_f64, 0.0_f64);
        for shift in -(lb - 1)..la {
            let i0 = 0.max(shift);
            let i1 = la.min(lb + shift);
            if (i1 - i0) < min_run as isize {
                continue;
            }
            let mut st: Option<usize> = None;
            for i in i0..=i1 {
                let m = i < i1 && a[i as usize] == rcb[(i - shift) as usize];
                if m && st.is_none() {
                    st = Some(i as usize);
                } else if !m {
                    if let Some(start) = st.take() {
                        let end = i as usize;
                        if end - start >= min_run {
                            let (dg, dh, ds) = stem_thermo(&a[start..end], na_mm);
                            if dg < best.0 {
                                best = (dg, dh, ds);
                            }
                        }
                    }
                }
            }
        }
        best
    }

    pub fn homodimer(seq: &str, na_mm: f64, c_m: f64) -> (f64, f64) {
        let b = seq.as_bytes();
        let (mut dg, dh, mut ds) = duplex(b, b, na_mm, 3);
        if b == rc_bytes(b).as_slice() && ds != 0.0 {
            ds += 1.4;
            dg = dh - 310.15 * ds / 1000.0;
        }
        let t = if ds != 0.0 { td(dh, ds, c_m) } else { 0.0 };
        (dg, t)
    }

    pub fn heterodimer(a: &str, b: &str, na_mm: f64, c_m: f64) -> (f64, f64) {
        let (dg, dh, ds) = duplex(a.as_bytes(), b.as_bytes(), na_mm, 3);
        let t = if ds != 0.0 { td(dh, ds, c_m) } else { 0.0 };
        (dg, t)
    }

    pub fn tm(seq: &str, na_mm: f64, c_m: f64) -> f64 {
        let b = seq.as_bytes();
        if b.len() < 2 {
            return 0.0;
        }
        let mut dh = 0.0;
        let mut ds = 0.0;
        for w in b.windows(2) {
            let Some((h, s)) = nn_dh_ds(w[0], w[1]) else {
                return 0.0;
            };
            dh += h;
            ds += s;
        }
        ds += salt_ds(b.len(), na_mm);
        dh * 1000.0 / (ds + R_GAS * c_m.ln()) - 273.15
    }
}
