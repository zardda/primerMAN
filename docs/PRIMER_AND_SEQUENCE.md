# Sequence Manager & Primer Design Workspaces

This guide covers five Workspace Ribbon tabs: `Sequence Manager`, `Primer Design`, `Primer`, `Multiplex`, and `Database`.

[← Back to Documentation Hub](README.md)

---

## 1. `Sequence Manager`

Menu path: `Function → Sequence Manager` (`Ctrl+G`)

- **Built-in Demo & Formats**: Initializes with the public-domain demo sequence `Sample_TNF_CDS` (NCBI RefSeq `NM_000594`). Loads and saves DNA, Protein, FASTA, multi-FASTA, GenBank (`.gb`/`.gbk`), `.SEQ` (`SEQ ... ORIGIN`), ClustalW text `.aln`, and native JSON `.pmseq`. Unknown plain-text files open via the Import Sequence Wizard.
- **Display & Navigation**: 3-base or 10-base grouping, Sense / Anti-sense / dsDNA views, 5' sequence numbering (skipping `0`, `-1 → 1`), Find, and Go To position jump.
- **Translation & Codon Editor**: Synchronized translation and back-translation across 8 NCBI genetic code tables with an interactive Codon Table Editor.
- **Alignment Editing & Consensus**: Gap insertion (`Space`) / deletion (`Delete`), Majority / Minority consensus calculation, and bias sequence selection.
- **Paste Special & Optional Audio**: Paste Special supports As Is, Reversed, Complemented, and Reverse Complemented modes. On Windows, optional `winmm.dll` voice readback is supported when the user supplies `<LETTER>.wav` files.

---

## 2. `Primer Design`

Menu path: `Function → Primer Design` (`Ctrl+P`)

### 2.1 Direct Select Canvas & Secondary Structures Matrix
- Interactive `egui::Painter` Direct Select sequence canvas highlighting Sense and Anti-sense primers alongside a PCR product schematic bar.
- Live properties table: Rating, Seq No, Length, $T_m$, GC%, Degeneracy, µg/OD, Product Length/$T_m$, and optimum annealing temperature ($T_{a,\text{opt}}$).
- **Secondary Structures Matrix**: Hairpin, Self-Dimer, False Priming, and Cross Dimer bond diagrams (`|` consecutive, `:` non-contiguous) with full report export.
- **Interactive MD Export**: One-click **`Interactive MD`** button generates a clickable `primerman-map` Markdown document for the active primer pair and opens it in `Whiteboard (.md)`.

### 2.2 Automatic & Manual Primer Search
Menu path: `Function → Search Primers...`
- Runs on a background worker thread with progress bar and cancellation. Automatic mode steps down stringency (`Very High → High → Medium → Low`).
- Supports PCR Primers, Sequencing Primers, and Hybridization Probes in Sense, Anti-sense, Pairs, or Compatible search modes with shortest-primer-first scanning.
- Filters include 3' stability, GC clamp, repeats/runs, degeneracy rules, secondary structure $\Delta G$ limits, and cross-homology false priming checks against other open DNA documents. Exports CSV.

### 2.3 Edit Primer & Site-Directed Mutagenesis
Menu path: `Function → Edit Primer / Mutagenesis...`
- Inline amino acid translation, degenerate codon appending, Paste Special, `Analyze`, `Prime` (next equal/more stable binding site), and inline restriction site comparison highlighting newly created (`★ NEW`) sites.

---

## 3. `Primer` (Oligo Analysis Tools)

Menu path: `Function → Primer`

- **Oligo Database (`.ODB`)**: dBASE III `.ODB` reader/writer (pre-populated with 3 synthetic demo oligos), `//` text format import/export, length query (`23`, `>23`, `<23`), sorting, record editing (auto-recomputing length, GC%, and $T_m$), and mismatch-tolerant search against current or all open DNA sequences.
- **Melting Temperature (3 Methods)**: Thermodynamic $T_m$ (Breslauer 1986), Hybridization %GC $T_m$ (`DNA:DNA`, `DNA:RNA`, `RNA:RNA` with Formamide% and Mismatch count), and Wallace rule, with full text report export.
- **Self-Complementarity (Zuker MFE)**: Zuker-Stiegler DP DNA folding using SantaLucia (1998) nearest-neighbor + Allawi & SantaLucia G·T wobble parameters, dot-bracket output, interactive 2D planar stem-loop diagram, and SVG export.
- **Complementarity with DNA & Two-Primer Complementarity**: Top 2 continuous template matches ($\ge$ 10 bp) on both strands, plus continuous ($\Delta G$) and discontinuous pairwise dimer checks.
- **3-Step PCR Primer Design Wizard**: Step 1 filtration (3' dimer, PolyN, hairpin stem, 3' unique bases, optional hybridization probe product criteria), Step 2 refinement (primer-primer interaction, $\Delta T_m$, mispriming cutoff, restriction site filter), and Step 3 sorted results with one-click transfer to `Primer Design` or the Oligo DB.
- **Weighted Mispriming Analysis**: 3'-weighted semi-global DP alignment (`Match`, `Mismatch`, `G-T wobble`, linear 3' weight ramp, affine gaps, auto/manual cutoff) scanning both strands.

---

## 4. `Multiplex` / Nested

Menu path: `Function → Multiplex / Nested Primers`

- Top overview bar with draggable zoom window and magnified triangle primer selector (hollow = unselected, filled = selected; click to toggle).
- Supports manual primer addition, automatic sync from search results, and live pairwise Cross-Dimer evaluation.

---

## 5. `Database` (Primer Database & Synthesis Order Form)

Menu path: `Function → Primer Database`

- **Multi-Set Persistent JSON Database**: `Get Marked from Search`, `Export Current Pair`, `Load Selected into Main`, live `GC%` / `Tm (°C)` columns, and full CRUD.
- **Single-Primer Custom Save**: Design, Knockout, Point Mutation, and Plasmid views all allow saving any single primer with a custom name and target set directly to the Primer Database.
- **One-Click Analysis & Export Bridges**:
  - 3-method $T_m$ / annealing temperature check
  - Zuker MFE 2D Fold review
  - Two-primer / template complementarity (with `→P2` partner selector)
  - 3'-weighted mispriming analysis
  - Batch sync to `.ODB`
  - **One-click export to `Whiteboard (.md)`** as deduplicated Primer cards
- **Synthesis Order Form**: Editable order table pre-populated from database primers with TXT and JSON export.
