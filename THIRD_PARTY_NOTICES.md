# Third-Party Notices and Attribution

This document records open-source dependencies, upstream MIT attributions,
third-party biological datasets, and published scientific algorithms used in
**primerMAN**.

Full verbatim license texts and copyright notices for **all** statically linked
Rust crates (453 packages / 415 unique crates in `Cargo.lock`) and embedded
default fonts are bundled in [`THIRD_PARTY_LICENSES.txt`](THIRD_PARTY_LICENSES.txt).

---

## 1. Upstream MIT-Licensed Code (`src/ko/`, `src/ui/ko_ui/`, `config.json.example`)

The Split-Marker knockout (`1F–8R`), overlap-extension point mutation
(`Mut-F`/`Mut-R`), and custom genome registry modules in `src/ko/`,
`src/ui/ko_ui/`, and `config.json.example` are pure-Rust ports and adaptations
derived from:

- [`HaidonKing/fg-knockout-primer-designer`](https://github.com/HaidonKing/fg-knockout-primer-designer)
  (via [`zardda/primer-designer`](https://github.com/zardda/primer-designer))

No GPL C code (`libprimer3`) is included, bundled, or linked in `primerMAN`.

Verbatim upstream copyright and MIT License notice:

```text
MIT License

Copyright (c) 2026 HaidonKing

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

---

## 2. Open-Source Rust Crates & Embedded Default Fonts

`primerMAN` links against the following direct dependencies declared in
`Cargo.toml` (exact transitive versions are recorded in `Cargo.lock` and full
license/notice texts are generated into `THIRD_PARTY_LICENSES.txt`):

| Crate | Version | License | Role |
| --- | --- | --- | --- |
| [`anyhow`](https://crates.io/crates/anyhow) | 1.x | MIT OR Apache-2.0 | Error handling for genome/knockout subsystem |
| [`eframe`](https://crates.io/crates/eframe) | 0.31.1 | MIT OR Apache-2.0 | Cross-platform desktop application shell |
| [`egui`](https://crates.io/crates/egui) | 0.31.1 | MIT OR Apache-2.0 | Immediate-mode GUI toolkit |
| [`flate2`](https://crates.io/crates/flate2) | 1.x | MIT OR Apache-2.0 | Gzip decompression for `.fa.gz` / `.gff3.gz` / `.gtf.gz` |
| [`indexmap`](https://crates.io/crates/indexmap) | 2.x | Apache-2.0 OR MIT | Order-preserving maps for markers and genes |
| [`memchr`](https://crates.io/crates/memchr) | 2.x | Unlicense OR MIT | Fast FASTA/GFF scanning |
| [`regex`](https://crates.io/crates/regex) | 1.x | MIT OR Apache-2.0 | Annotation and mutation specification parsing |
| [`resvg`](https://crates.io/crates/resvg) | 0.45 | Apache-2.0 OR MIT | High-DPI SVG schematic preview and PNG export (relicensed from MPL-2.0 in 0.45.0) |
| [`rust_xlsxwriter`](https://crates.io/crates/rust_xlsxwriter) | 0.80 | MIT OR Apache-2.0 | Excel `.xlsx` primer report export |
| [`serde`](https://crates.io/crates/serde) | 1.x | MIT OR Apache-2.0 | Serialization / deserialization framework |
| [`serde_json`](https://crates.io/crates/serde_json) | 1.x | MIT OR Apache-2.0 | JSON parser / writer for settings, DB, and assets |
| [`csv`](https://crates.io/crates/csv) | 1.x | Unlicense OR MIT | CSV report export |
| [`chrono`](https://crates.io/crates/chrono) | 0.4 | MIT OR Apache-2.0 | Date/time formatting for reports and exports |
| [`rfd`](https://crates.io/crates/rfd) | 0.18 | MIT | Native OS file open/save dialogs |
| [`unicode-width`](https://crates.io/crates/unicode-width) | 0.2 | MIT OR Apache-2.0 | Monospace column alignment in text reports |

Notable transitive components requiring binary notice distribution (full texts
included in [`THIRD_PARTY_LICENSES.txt`](THIRD_PARTY_LICENSES.txt)):

- **`epaint_default_fonts`**: embeds **Ubuntu-Light** (Ubuntu Font License 1.0),
  **NotoEmoji** (SIL Open Font License 1.1), **Hack** (MIT + Bitstream Vera),
  and **emoji-icon-font** (MIT).
- **Apache-2.0, BSD-3-Clause, Unicode-3.0, MIT, ISC, Zlib, BSL-1.0** transitive
  crates (e.g., `glutin`, `zopfli`, `khronos_api`, `codespan-reporting`,
  `gl_generator`, `tiny-skia`, `tiny-skia-path`, `moxcms`, `pxfm`, `icu_*`).

---

## 3. Embedded Reference Datasets & Third-Party Biological Data

### Open / Public-Domain Reference Assets (`assets/`)

- **`assets/codons.json`**: 8 standard public-domain NCBI Genetic Code tables
  (Translation Tables 1, 2, 3, 4, 5, 6, 9, and 11).
- **`assets/enzymes.json`**: 214 common Type II restriction enzyme recognition
  sequences and cleavage sites (factual biological data, with no proprietary
  vendor catalog metadata or buffer formulations).
- **`assets/motifs.json`**: 67 classic textbook biological sequence motifs with
  concise freshly written descriptions.
- **Built-in Demo Sequence (`Sample_TNF_CDS`)**: Public-domain human TNF-alpha
  coding sequence (`NCBI RefSeq NM_000594`).

### Third-Party Biological Data Excluded from MIT (`data/`)

- **`data/genome.fa.gz` and `data/ann.gff3.gz`**: *Fusarium graminearum* PH-1
  reference genome assembly and annotation (**NWAFU FgBase `YL 1.0`**, released
  `2022-04-21`, 6 contigs, 17,189 genes; Lu et al., 2022;
  <http://fgbase.wheatscab.com/> / <http://www.wheatscab.com/>).
- **Not Public-Domain / Excluded from MIT**: These files are **not** covered by
  `primerMAN`'s MIT License. All copyrights, database rights, citation
  requirements, and redistribution terms remain with Northwest A&F University
  (NWAFU) / FgBase. See [`data/README.md`](data/README.md) for full details.

---

## 4. Scientific Algorithms and Published Literature

The pure-Rust bioinformatics and thermodynamic algorithms implemented in
`src/bio/` are based on peer-reviewed scientific publications:

1. **Breslauer, K. J., Frank, R., Blöcker, H., & Marky, L. A. (1986).**
   *Predicting DNA duplex stability from the base sequence.*
   Proc. Natl. Acad. Sci. USA, 83(11), 3746–3750.
2. **Freier, S. M., et al. (1986).**
   *Improved free-energy parameters for predictions of RNA duplex stability.*
   Proc. Natl. Acad. Sci. USA, 83(24), 9373–9377.
3. **Groebe, D. R., & Uhlenbeck, O. C. (1988).**
   *Characterization of RNA hairpin loop stability.*
   Nucleic Acids Research, 16(24), 11725–11735.
4. **Rychlik, W., Spencer, W. J., & Rhoads, R. E. (1990).**
   *Optimization of the annealing temperature for DNA amplification in vitro.*
   Nucleic Acids Research, 18(21), 6409–6412.
5. **Wetmur, J. G. (1991).**
   *DNA probes: applications of the principles of nucleic acid hybridization.*
   Critical Reviews in Biochemistry and Molecular Biology, 26(3–4), 227–259.
6. **Zuker, M., & Stiegler, P. (1981).**
   *Optimal computer folding of large RNA sequences using thermodynamics and auxiliary information.*
   Nucleic Acids Research, 9(1), 133–148.
7. **SantaLucia, J. Jr. (1998).**
   *A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics.*
   Proc. Natl. Acad. Sci. USA, 95(4), 1460–1465.
8. **Allawi, H. T., & SantaLucia, J. Jr. (1997 / 1998).**
   *Thermodynamics and NMR of internal G·T mismatches in DNA*
   (Biochemistry, 36, 10581–10594) and related internal mismatch parameters.
9. **Goswami, R. S. (2012).**
   *Targeted gene replacement in fungi using a split-marker approach.*
   Methods in Molecular Biology, 835, 255–269. PMID: 22183659.
10. **Gotoh, O. (1982).**
    *An improved algorithm for matching biological sequences.*
    Journal of Molecular Biology, 162(3), 705–708.

---

## 5. License Scope, Attribution & Notice-and-Takedown

`primerMAN` is an independent open-source project licensed under the MIT
License (excluding third-party data under `data/` and transitive dependencies
governed by their own licenses). It is not affiliated with or endorsed by any
commercial bioinformatics software vendor. Standard open format parsers (FASTA,
GenBank, ClustalW text `.aln`, dBASE III `.ODB`, `SEQ`/`ORIGIN`, BED, bedGraph,
WIG, VCF, SAM, ABIF `.ab1`) are provided for interoperability.

If any rightsholder believes that any portion of this repository, documentation,
or bundled dataset infringes their copyright, trademark, database rights, or
other intellectual property rights, please open an issue at
<https://github.com/zardda/primerMAN/issues> and the material will be promptly
attributed, modified, or removed upon verification.
