# primerMAN

Open-source Rust + `egui`/`eframe` primer design and sequence analysis suite.

## Features

- **Sequence Manager (DNA, Protein & Alignment)**: Load/save DNA, Protein, FASTA, multi-FASTA, GenBank, `.SEQ` (`SEQ ... ORIGIN`), ClustalW text `.aln`, native JSON `.pmseq`, and unknown plain text via the double-click Import Sequence Wizard. Initializes with a built-in public-domain demo sequence (`Sample_TNF_CDS`, NCBI RefSeq `NM_000594`). Supports 3/10-base grouping, Sense/Anti-sense/dsDNA display, 5' sequence numbering (skipping `0`, matching `-1 → 1`), Find/Go To, synchronized Translation/Back-translation across 8 NCBI genetic code tables, interactive Codon Table Editor, alignment gap editing (`Space` insert / `Delete` remove), Majority/Minority consensus with bias sequence selection, Paste Special (As Is / Reversed / Complemented / Reverse Complemented), and optional Windows `winmm.dll` voice readback when a user supplies `<LETTER>.wav` files.
- **Primer Design & Analysis**: Interactive Direct Select sequence canvas (`egui::Painter`) with Sense/Anti-sense highlighting and PCR product schematic bar; live properties table (Rating, Seq No, Length, Tm, GC%, Degeneracy, µg/OD, Product Length/Tm, Ta Opt); Secondary Structures Matrix (Hairpin, Self-Dimer, False Priming, Cross Dimer) with bond diagrams (`|` consecutive, `:` non-contiguous) and Full Report export.
- **Automatic & Manual Primer Search**: Background worker thread with progress bar, cancellation, and Automatic stringency step-down (`Very High → High → Medium → Low`). Supports PCR Primers, Sequencing Primers, Hybridization Probes, Sense/Anti-sense/Pairs/Compatible searches, shortest-primer-first scanning, 3' stability, GC clamp, repeats/runs filtering, degeneracy rules, secondary structure ΔG limits, and cross-homology false priming checks against other open DNA sequences. Exports CSV.
- **Edit Primer (Site-Directed Mutagenesis)**: Inline amino acid translation and degenerate codon appending, Paste Special, `Analyze`, `Prime` (next equal/more stable binding site), and inline restriction site comparison highlighting newly created (`★ NEW`) sites.
- **Multiplex / Nested Primers**: Top overview bar with draggable zoom window, magnified triangle selector (hollow = unselected, filled = selected; click to toggle), manual primer addition, and live pairwise Cross-Dimer checks.
- **Restriction Enzyme Analysis**: **214** built-in Type II restriction enzymes (`assets/enzymes.json`), dual-list selector with search/multi-select/double-click, Enzyme Filter (site length 4–13, overhang type/sequence, heat inactivation), Add/Edit/Delete enzyme, and `Table` / `Sequence` / `Map` / `Non-cutters` views (capped at 50 sites per enzyme) with CSV export.
- **Motif Analysis**: **67** built-in biological sequence motifs (`assets/motifs.json`), dual-list selector, Add/Edit/Delete motif, and `Table` / `Sequence` / `Map` / `Motifs Absent` views with CSV export.
- **Cross-Species Multiple Sequence Alignment**: Pure-Rust progressive profile-profile aligner (with optional external `Clustalw.exe` fallback when installed in `data_dir`), Slow/Accurate & Fast/Approximate modes, and configurable gap/transition parameters.
- **Primer Database & Synthesis Order Form**: Multi-set persistent JSON primer database (`Get Marked from Search`, `Export Current Pair`, `Load Selected into Main`, live `GC%` / `Tm (°C)` columns, CRUD), with 1-click analysis bridges directly into the Oligo Analysis Tools (**3-method Tm / annealing temperature check**, **Zuker MFE 2D Fold**, **Two-primer / template complementarity**, **3'-weighted mispriming**, **`→P2`** partner selector, and **batch sync to `.ODB`**), plus editable Synthesis Order Form pre-populated from database primers with TXT/JSON export.
- **Reports & Graphs**: Whole-sequence interactive `Tm`, `GC%`, and `5-mer ΔG` plots with crosshair readout and click-to-select; primer 5-mer internal stability plot; Optical Activity & MW report; Hybridization Time calculator ($t_{1/2}$ and $t_{90}$).
- **Oligo Analysis Tools (`🧪 引物` / `🧪 Primer` tab)**:
  - **Oligo Database (`.ODB`)**: dBASE III `.ODB` reader/writer (pre-populated with 3 synthetic demo oligos), `//` text format import/export, length query (`23`, `>23`, `<23`), sorting, record editing (auto-recomputes length, GC%, Tm), and Oligo DB search against current or all open DNA sequences (supports mismatches).
  - **Melting Temperature (3 Methods)**: Thermodynamic $T_m$ (Breslauer 1986), Hybridization %GC $T_m$ (`DNA:DNA`, `DNA:RNA`, `RNA:RNA` with Formamide% and Mismatch count), and GC+AT Wallace rule, with full text report export.
  - **Self-Complementarity (Zuker MFE)**: Zuker-Stiegler DP DNA folding using SantaLucia (1998) nearest-neighbor + Allawi & SantaLucia G·T wobble parameters, dot-bracket output, interactive 2D planar stem-loop diagram, and SVG vector export.
  - **Complementarity with DNA & Two-Primer Complementarity**: Top 2 continuous template matches ($\ge$ 10 bp) on both strands, plus continuous ($\Delta G$) and discontinuous pairwise dimer checks.
  - **3-Step PCR Primer Design Wizard**: Step 1 filtration (3' dimer, PolyN, hairpin stem, 3' unique bases, optional Southern blot hybridization probe product criteria), Step 2 refinement (primer-primer interaction, $\Delta T_m$, optional mispriming cutoff & restriction site filter), Step 3 sorted results with 1-click transfer to main Primer view or Oligo DB.
  - **Weighted Mispriming Analysis**: 3'-weighted semi-global DP alignment (`Match`, `Mismatch`, `G-T wobble`, linear 3' weight ramp, affine gaps, auto/manual cutoff) scanning both strands.
- **Split-Marker Gene Knockout (`🧬 敲除引物` / `🧬 Knockout (1F-8R)` tab)**:
  - Pure-Rust port and adaptation of [`HaidonKing/fg-knockout-primer-designer`](https://github.com/HaidonKing/fg-knockout-primer-designer) (`Copyright (c) 2026 HaidonKing`, MIT License) via [`zardda/primer-designer`](https://github.com/zardda/primer-designer), inspired by Goswami (2012, *Methods Mol. Biol.* 835:255–269). No GPL C code (`libprimer3`) is included or linked.
  - Uses **`primerMAN`'s main thermodynamic engine by default** (Breslauer 1986 + live Preferences salt/$\text{Mg}^{2+}$/concentration/temperature + 3'-end penalty), with a live **Thermodynamic Engine Switcher** to toggle between **`primerMAN Main`** and **`SantaLucia 1998 (Compat Mode)`** for exact parity checks.
  - Designs complete `1F–8R` Split-Marker primer sets using flanking homology arms and configurable marker cassettes (`HTK`, `G418`, or custom markers via `config.json`), with whole-genome 8-mer exact seed specificity scanning, lncRNA isoform confirmation modal, SVG/PNG schematic export (`resvg`), Excel (`.xlsx`) / CSV export, 1-click **2D Fold Review** (Zuker MFE stem-loop diagram), 1-click **Send Gene / 7F–8R Sequence to Sequence Manager**, and 1-click transfer into `primerMAN`'s Primer Database.
- **Overlap-Extension Point Mutation (`🔬 点突变引物` / `🔬 Point Mutation` tab)**:
  - Designs equal-length overlapping reverse-complement point mutation primers (`Mut-F` / `Mut-R`) from CDS coordinates (e.g., `125C>G` or shorthand `125G`), automatically extending along genomic DNA (including introns), estimating `7F–Mut-R` / `Mut-F–8R` product sizes, exporting SVG/PNG/XLSX/CSV, with 1-click **2D Fold Review**, 1-click **Send Spliced CDS / Genomic Sequence to Sequence Manager**, and direct import into the Primer Database.
- **Custom Genome & Annotation Registry**:
  - Ships with the built-in *Fusarium graminearum* PH-1 reference genome (`data/genome.fa.gz`, `data/ann.gff3.gz`, 6 contigs, 17,189 genes — **NWAFU FgBase `YL 1.0`**, released `2022-04-21`, Lu et al., 2022; <http://fgbase.wheatscab.com/> / <http://www.wheatscab.com/>). **Note**: `data/` is third-party biological data excluded from the MIT License; see [`data/README.md`](data/README.md).
  - Supports adding, switching, and removing custom species using local FASTA (`.fa` / `.fasta` / `.fna` / `.gz`) and GFF3 / GTF (plain or `.gz`) files with automatic contig validation and interval indexing.
- **Multi-Track Genome Browser & Trace Viewer (`🧭 基因组浏览` / `🧭 Genome Browser` tab)**:
  - Load `FASTA` (plain or `.gz`), `GTF`/`GFF3` gene annotations, built-in PH-1 quick demo, and multi-format tracks/traces: **`BED` (3–12)**, **`bedGraph`**, **`WIG`** (`variableStep` & `fixedStep`), **`VCF`**, **`SAM`** (coverage strip + forward/reverse stacked reads), and **Sanger `.ab1`/`.abi` chromatogram traces** (4-color waveforms, base calls, Phred quality bars, X/Y zoom, copy/FASTA export, send to Primer Design, and 1-click **Align to Reference** bridge).
  - Interactive navigation: scroll-wheel zoom anchored at cursor, left-drag pan, `Shift + Click` 2× zoom, locus/gene jump (`chr:start-end` or gene ID), strand toggle (`+`/`−`), and 3-frame translation overlay.
  - **`Shift + Left-Drag` Sequence Selection & Right-Click Download**: drag across any track to highlight an interval, then right-click to download wrapped `.fasta`, extract with flanks, copy, send to Primer Design, or save as a persistent red **ROI** bar.
  - **Feature & ROI Right-Click Flank Extractor**: right-click any gene, BED feature, or red ROI bar to extract customizable 5' upstream / 3' downstream flanking sequences with strand-awareness (auto reverse-complement on `-` strand), soft-masking (lowercase flanks / UPPERCASE core), safe chromosome boundary clamping, live preview, clipboard copy, FASTA download, or direct jump to Primer Design / Knockout (`1F–8R`).
- **Sanger Trace vs Reference Alignment (`📈 峰图比对` / `📈 Trace Align` tab)**:
  - Pure-Rust **Sanger chromatogram vs reference alignment** against any Sequence Manager DNA document or loaded FASTA reference (supports multi-file `.ab1`/`.abi` import and 1-click bridge from Genome Browser `.ab1` panel).
  - **Auto orientation (`FWD (+)` / `RC (−)`)** with exact fluorescence channel inversion, `base_order` complementation, and peak coordinate reversal; k-mer diagonal windowing for long references; **semi-global Gotoh affine-gap alignment**.
  - **Peak-anchored 4-color waveforms** linearly mapped between consecutive anchored peaks so every peak apex sits dead-center directly beneath its aligned Reference/Read base (handling SNPs, deletions `-`, and insertions `+N`).
  - **Heterozygous double-peak detection** (configurable secondary/primary peak ratio threshold), optional **reading-frame `+1/+2/+3` amino acid ribbon & mutation annotation** (e.g., `p.Pro42Arg (CCG→CGG)`), Phred quality bars, **Prev/Next Diff navigation**, **clickable mutation summary table** jumping straight to the exact peak, and **CSV / TXT diff report export**.
- **Bidirectional Plain-Text Markdown Whiteboard (`🗒 白板 (.md)` / `🗒 Whiteboard (.md)` tab, `Ctrl+W`)**:
  - **Zero-dependency standard `.md` bidirectional read/write**: every whiteboard card maps to a standard Markdown `##` section (heading, `<!-- primerman-card: ... -->` coordinate/metadata comment, structured annotation bullets, fenced `dna` code block, freeform Markdown notes, plus `<!-- primerman-links ... -->` or `[[Wikilink]]` edges), readable and editable directly in Obsidian, VS Code, or Notepad and restorable as a draggable canvas in `primerMAN` (with a built-in live raw `.md` editor window and example [`examples/sample_whiteboard.md`](examples/sample_whiteboard.md)).
  - **Native `egui::Painter` interactive canvas**: free pan (middle-drag or background drag) and cursor-anchored scroll-wheel zoom, grid snapping, draggable and resizable **Sequence**, **Primer**, and **Text Note** cards, Bezier card-to-card edges with arrowheads and labels, auto-layout, and 1-click import from the active Sequence Manager document or current Primer Pair.
  - **1-click fragment & primer quick actions** (directly powered by `primerMAN`'s pure-Rust engines): Reverse Complement (`RC`), Complement, Reverse, Uppercase Clean on either the whole card or any highlighted text fragment; live **Length**, **GC%**, **Breslauer (1986) $T_m$**, **SantaLucia (1998) $T_m$**, GC clamp, and degeneracy; 1-click structured annotations (Purpose, Annealing Temperature $T_a$ with Auto-$T_a$, Mutation Site notes); and 1-click transfer to **Primer Design**, **Zuker MFE 2D Folding Review**, **Sequence Manager**, or **Primer Database**.
- **UI**: Bilingual `中文 / EN` toggle, Light / Dark theme toggle, Preferences & Rating Parameters dialogs, Degenerate Codes (IUPAC) & Amino Acid reference tables.

## Thermodynamic Formulas

- **Total `[Na+]` equivalent**: $\text{Monovalent (mM)} + 4\sqrt{\text{Mg}^{2+} (\text{mM}) \times 1000}$ (defaults: `50.0 mM`, `1.5 mM` → `204.92 mM`).
- **Primer $T_m$**: Breslauer (1986) nearest-neighbor $\Delta H, \Delta S$ with Freier/Rychlik formula and salt correction.
- **Product $T_m$**: Wetmur (1991) formula.
- **Optimum Annealing Temperature $T_{a,\text{opt}}$**: $0.3 \cdot \min(T_{m,S}, T_{m,AS}) + 0.7 \cdot T_{m,\text{product}} - 25$.
- **Ratings**: Single and Pair rating formulas using configurable neutral default weights (`dimer=1.5`, `hairpin=1.5`, `false_priming=1.5`, `tm_diff=1.5`, `cross_dimer=1.5`).
- **3'-End Penalty**: Subtract `1.0 kcal/mol` when a secondary structure blocks the 3' end with ≥ 3 consecutive bonds.

## Build & Run

```powershell
# Launch on Windows (builds release binary automatically if missing)
.\run.ps1

# Or run tests / release build manually
cargo test
cargo build --release
```

On Windows hosts using the `stable-x86_64-pc-windows-gnu` toolchain override, ensure MinGW-w64 binutils are on `PATH` before running `cargo`.

## Installers (Windows & macOS)

Installer packaging scripts and a GitHub Actions release workflow are provided:

- **Windows local self-extracting installer (`iexpress.exe`)**:
  ```powershell
  .\packaging\windows\build_local_installer.ps1
  # Produces: dist\primerMAN-0.3.3-windows-x64-setup.exe
  ```
  Installs to `%LOCALAPPDATA%\Programs\primerMAN`, creates Start Menu and Desktop shortcuts, and registers an entry in Windows Installed Apps / Uninstall.
- **Windows CI installer (Inno Setup)**: `packaging/windows/primerMAN.iss` (built automatically by `.github/workflows/release.yml` on `windows-latest`).
- **macOS Universal `.dmg` installer**: `packaging/macos/Info.plist` and `packaging/macos/build_dmg.sh` (built automatically by `.github/workflows/release.yml` on `macos-latest`, producing `primerMAN-0.3.3-macos-universal.dmg`).

User preferences and primer databases are stored in the OS app-data directory:
- **Windows**: `%APPDATA%\primerMAN\`
- **macOS**: `~/Library/Application Support/primerMAN/`
- **Linux**: `$XDG_CONFIG_HOME/primerMAN/` (or `~/.config/primerMAN/`)

## Embedded Open Reference Data

- `assets/codons.json`: 8 public-domain NCBI Genetic Code tables (1, 2, 3, 4, 5, 6, 9, 11).
- `assets/enzymes.json`: 214 curated Type II restriction enzyme recognition sequences and cleavage sites.
- `assets/motifs.json`: 67 curated textbook biological sequence motifs with freshly written descriptions.

Optional runtime parsers are included for importing user-supplied `.ODB`, `.SEQ`, FASTA, GenBank, and ClustalW `.aln` files.

## License, Third-Party Notices & Data Exclusions

- **Software License**: `primerMAN` source code is licensed under the [MIT License](LICENSE) (`Copyright (c) 2026 zardda`).
- **Upstream MIT Code**: `src/ko/`, `src/ui/ko_ui/`, and `config.json.example` include pure-Rust ports/adaptations derived from [`HaidonKing/fg-knockout-primer-designer`](https://github.com/HaidonKing/fg-knockout-primer-designer) (`Copyright (c) 2026 HaidonKing`, MIT License; full notice reproduced in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and [THIRD_PARTY_LICENSES.txt](THIRD_PARTY_LICENSES.txt)). No GPL C code (`libprimer3`) is included or linked.
- **Rust Dependencies & Embedded Fonts**: Verbatim copyright notices and full license texts for all statically linked crates in `Cargo.lock` and embedded default fonts (`epaint_default_fonts`: Ubuntu Font License 1.0, SIL OFL-1.1, Hack/Bitstream Vera, emoji-icon-font MIT) are bundled in [THIRD_PARTY_LICENSES.txt](THIRD_PARTY_LICENSES.txt) and summarized in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
- **Third-Party Data Exclusion (`data/`)**: The bundled *Fusarium graminearum* PH-1 files (`data/genome.fa.gz`, `data/ann.gff3.gz`, **NWAFU FgBase `YL 1.0`**, Lu et al., 2022, <http://fgbase.wheatscab.com/>) are **NOT** public-domain and are **NOT** covered by this MIT License. See [`data/README.md`](data/README.md) for citation and redistribution terms.
- **Notice & Takedown**: If any rightsholder believes that any portion of this repository, software, or bundled dataset infringes their copyright, trademark, database rights, or other intellectual property rights, please open a [GitHub Issue](https://github.com/zardda/primerMAN/issues) and the relevant material will be promptly attributed, modified, or removed upon verification.
