# Knockout & Point Mutation Workspaces (`v0.4.6`)

This guide covers the **`Knockout (1F-8R)`** and **`Point Mutation`** Workspace Ribbon tabs. The core algorithms are pure-Rust ports and adaptations derived from [`HaidonKing/fg-knockout-primer-designer`](https://github.com/HaidonKing/fg-knockout-primer-designer) (via [`zardda/primer-designer`](https://github.com/zardda/primer-designer), MIT License). **No GPL C code (`libprimer3`) is included or linked.**

[← Back to Documentation Hub](README.md)

---

## 1. `Knockout (1F-8R)`

Automates Split-Marker gene knockout primer design (`1F–8R`), inspired by Goswami (2012, *Methods Mol. Biol.* 835:255–269).

### 1.1 Resizable 3-Column Node Card Workspace
Opens directly on a draggable, zoomable 3-column connected node canvas with circular port sockets and directional Bezier edges:

1. **Left Column (Upstream Option Nodes)**
   - **Target Gene Node**: Accepts one or more gene IDs (space or comma separated), quick example pills, design trigger, Excel/CSV export, copy-all, clear, and lncRNA isoform prompt access.
   - **Marker / Custom Insertion Cassette Node**: Ships with built-in `HTK` (hygromycin) and `G418` (geneticin) markers, plus a custom sequence interface for arbitrary resistance genes, fluorescent tags, or DNA cassettes:
     - **Full Cassette Mode**: Paste a `5'→3'` DNA/FASTA sequence (multi-FASTA reads only the first record) or import the active `Sequence Manager` sequence to auto-derive the `2R` 5' tail (reverse complement of the 5' start), the `3F` 5' tail (3' end), and `insert_len` (requires length ≥ `2 × overlap_len`).
     - **Direct Tails Mode**: Specify explicit `2R`/`3F` fusion tails (≥ 12 nt) and expected cassette length. Custom markers are deduplicated case-insensitively and persisted to the user's `config.json`.
2. **Middle Column (Unified 8-Primer List Node)**
   - Groups `1F–8R` into 4 color-coded pairs (`1F+2R`, `3F+4R`, `5F+6R`, `7F+8R`), highlighting the 5' fusion tails on `2R`/`3F` in purple.
   - Each primer slot includes an **inline dropdown** to switch among top-10 ranked candidates or substitute any primer from the active **Primer Database** (live-recalculating amplicon lengths, heterodimers, cross-dimers, tail stats, warnings, schematic SVG, and exports).
   - Every slot integrates the **Primer Action Menu** (`Tm`, `2D` fold, complementarity, mispriming, save to Primer DB, sync to `.ODB`, send to Whiteboard, and copy full/specific/RC sequences).
   - Batch toolbar: copy Excel-ready TSV table, full sequences, specific binding sequences, send all to Primer DB, send gene sequence to `Sequence Manager`, and zoom the position schematic.
3. **Right Column (4 Paired-Primer Summary Nodes)**
   - Summarizes **`1F+2R` (upstream arm P1)**, **`3F+4R` (downstream arm P2)**, **`5F+6R` (internal verification)**, and **`7F+8R` (outer WT/KO/Δ verification)** with expected product sizes, suggested $T_a$, $T_m$ / $\Delta T_m$, heterodimer $\Delta G$, 3' complementarity, warnings, single-pair copy, pairwise complementarity check, and `7F-8R → Sequence Manager`.

### 1.2 Resizing & Canvas Navigation
- **Resize Any Card**: Drag the **bottom-right diagonal grip** (width + height), **right edge** (width), or **bottom edge** (height) within `220×110` to `1100×1200`. Inner scroll areas resize dynamically. **Double-click the bottom-right grip** to restore a card's default size.
- **Move, Pan & Zoom**: Drag card title bars to reposition; drag empty background to pan; use toolbar `− / + / 100%` to zoom (cards and port edges scale uniformly); click **Auto Layout** to reset all positions and sizes.

### 1.3 Thermodynamic Engine, Interactive MD Primer-Feature Map & Exports
- Uses **`primerMAN` Main Engine** by default (Breslauer 1986 + live Preferences salt/$\text{Mg}^{2+}$/concentration/temperature + 3'-end penalty), with a live switcher to **`SantaLucia 1998` (Compat Mode)**.
- **Persistent Interactive Bridge Toolbar**: Always-visible top toolbar row in both `Knockout (1F-8R)` and `Point Mutation` exposes **`Generate Interactive MD Map`**, **`Send to Genome Browser`**, and **`Auto-Sync to Whiteboard MD after design`**.
- **Live Interactive Bottom MD Primer-Feature Map**: On successful designs, the bottom visualization card replaces the static image with the interactive clickable MD map (`primerman-map` component shared with `Whiteboard (.md)`). Click any primer (`1F–8R`), homology arm, gene/exon, neighbor gene, or amplicon to expand its color-coded DNA sequence (purple 5' fusion tail, yellow primer-binding highlight) with one-click Copy Full / Copy Core / Copy RC, **2D Fold**, and **Send to Sequence Manager**. Switching any candidate or Primer Database slot immediately rebuilds the map with real genomic DNA. Failed designs continue to display the static diagnostic SVG/PNG schematic.
- **One-Click MD Interfaces**: The bottom map header provides **`Send to Whiteboard MD`** (replace & switch to Whiteboard), **`Append to Whiteboard MD`** (append separated by `---`), and **`Export .md`** (save standalone `<gene>_ko_primers.md`), alongside `Save SVG`, `Save PNG`, `Import to Primer DB`, and `Excel (.xlsx) / CSV` export.
- Includes whole-genome 8-mer exact seed specificity scanning, lncRNA isoform confirmation modal, and one-click export to **`Whiteboard (.md)`** card boards (4 paired summary cards, full primer table, and fragment sizes).

---

## 2. `Point Mutation`

Designs overlap-extension PCR (OE-PCR) point mutation and direct amino acid substitution primers. The redundant point-mutation schematic diagram is omitted, and the page is ordered cleanly from top to bottom across 3 sections:

### 2.1 Top Section: Interactive Transcript DNA & Protein Viewer + Manual Primer Pulling
- Enter a gene ID or transcript ID, import the active `Sequence Manager` sequence, or paste a custom CDS/FASTA directly (no genome required) to view paginated codon-aligned `5'→3'` DNA, optional `3'←5'` complement, and 1-letter / 3-letter protein sequences.
- **Manual Primer Pulling**: Two-click range selection with 5'/3' ±1 nt nudging, Forward / Reverse-Complement / Overlap F+R extraction (auto-incorporating the selected mutation), live $T_m$/GC%/3'-clamp readout, add-to-list, direct save, or custom-named save to the Primer Database.
- **Mutation Site Picker & Auto-Generation**:
  - **Direct Amino Acid Substitution (Categorized Dropdown)**: Filter target amino acids by physicochemical class (hydrophobic/nonpolar, polar uncharged, basic, acidic, stop codon); automatically recommends the minimum-base-change synonymous codon (1/2/3 bp) with manual codon selection.
  - **Single-Base SNP Picker**: Click any base and choose A/C/G/T to preview codon and amino acid physicochemical changes.
  - Text input accepts `125C>G`, `125G`, `p.Ala42Lys`, `A42K`, `Q50*`, `aa42>K`, `p.Ala42Lys(AAG)`, and comma-separated combinations.

### 2.2 Middle Section: Multi-Site Switcher & WT vs. Mutant Comparison Panel
- Displays a quick switcher bar when multiple mutation sites are designed.
- Shows a **local ±5-codon comparison matrix** (zero-shift aligned directly to the mutation primers, highlighting base diffs and amino acid property shifts) plus an expandable full-length CDS & protein diff view.

### 2.3 Bottom Section: Resizable 3-Column Point Mutation Node Card Workspace
- Uses the same resizable, zoomable 3-column connected node canvas anchored at the bottom of the page:
  - **Left Column**: Gene / Transcript / Custom CDS input node + Mutation spec & export control node (send `WT CDS`, `Mut CDS`, or genomic region to `Sequence Manager`).
  - **Middle Column**: Unified 4-primer core list node (`7F` / `Mut-R` / `Mut-F` / `8R`) with red mutation-base highlights, overlap candidate pair switching, Primer Database outer `7F`/`8R` overrides, and integrated Primer Action Menus.
  - **Right Column**: 4 paired-primer summary nodes (`7F+Mut-R` left arm, `Mut-R+Mut-F` overlap pair, `Mut-F+8R` right arm, and `7F+8R` full OE-PCR fusion) with amplicon/overlap sizes, $T_m$, $\Delta T_m$, suggested $T_a$, and codon changes.
- Supports one-click export to **`Whiteboard (.md)`** (all 4 paired summary cards include amplicon/overlap size, $T_a$, $T_m$, and `ΔTm`) plus **Excel (`.xlsx`) / CSV** export.
