# Thermodynamic Formulas & Embedded Reference Data

[← Back to Documentation Hub](README.md)

---

## 1. Thermodynamic & Rating Formulas

Configure salt, concentration, temperature, and weights via `File → Preferences... (Ctrl+R)`.

- **Total `[Na+]` equivalent**:
  $$\text{Total }[\text{Na}^+] = \text{Monovalent (mM)} + 4\sqrt{\text{Mg}^{2+} (\text{mM}) \times 1000}$$
  Defaults: `Monovalent = 50.0 mM`, `Mg²⁺ = 1.5 mM` → `204.92 mM`.
- **Primer $T_m$**: Breslauer (1986) nearest-neighbor $\Delta H, \Delta S$ with Freier/Rychlik formula and salt correction. The `Primer` oligo tools and `Knockout (1F-8R)` compatibility switcher also support SantaLucia (1998) nearest-neighbor parameters and Allawi & SantaLucia G·T wobble parameters.
- **Product $T_m$**: Wetmur (1991) formula.
- **Optimum Annealing Temperature $T_{a,\text{opt}}$**:
  $$T_{a,\text{opt}} = 0.3 \cdot \min(T_{m,S}, T_{m,AS}) + 0.7 \cdot T_{m,\text{product}} - 25$$
- **Ratings**: Configurable neutral default weights (`dimer = 1.5`, `hairpin = 1.5`, `false_priming = 1.5`, `tm_diff = 1.5`, `cross_dimer = 1.5`).
- **3'-End Penalty**: Subtracts `1.0 kcal/mol` when a secondary structure blocks the 3' end with ≥ 3 consecutive bonds.

---

## 2. Embedded Open Reference Data (`assets/`)

| File | Contents | Notes |
| :--- | :--- | :--- |
| [`assets/codons.json`](../assets/codons.json) | 8 NCBI Genetic Code tables (1, 2, 3, 4, 5, 6, 9, 11) | Public-domain factual data |
| [`assets/enzymes.json`](../assets/enzymes.json) | 214 curated Type II restriction enzymes (recognition & cleavage sites) | No vendor catalog IDs or proprietary buffer text |
| [`assets/motifs.json`](../assets/motifs.json) | 67 curated textbook biological sequence motifs | Freshly written concise descriptions |

Optional runtime parsers support user-supplied `.ODB`, `.SEQ`, FASTA, GenBank (`.gb`/`.gbk`), primerMAN plasmid JSON (`.dna`/`.pmdna`), ClustalW `.aln`, `BED`/`bedGraph`/`WIG`/`VCF`/`SAM`, and Sanger `.ab1`/`.abi` files.

---

## 3. Third-Party Data Exclusion (`data/`)

The bundled *Fusarium graminearum* PH-1 files (`data/genome.fa.gz`, `data/ann.gff3.gz`) originate from **NWAFU FgBase `YL 1.0`** (released `2022-04-21`, Lu et al., 2022; <http://fgbase.wheatscab.com/> / <http://www.wheatscab.com/>).

- These files are **NOT** public-domain and are **NOT** covered by the repository's MIT License.
- See [`data/README.md`](../data/README.md) for citation and redistribution terms.
