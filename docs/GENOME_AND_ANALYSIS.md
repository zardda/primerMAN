# Genome Browser, Trace Alignment & Sequence Analysis

This guide covers five Workspace Ribbon tabs: `Genome Browser`, `Trace Align`, `Enzyme`, `Motif`, and `Align`.

[← Back to Documentation Hub](README.md)

---

## 1. `Genome Browser`

Interactive multi-track genome browser, region sequence extractor, and Sanger chromatogram viewer:

- **Built-in Reference & Custom Genome Registry**:
  - Ships with *Fusarium graminearum* PH-1 (`data/genome.fa.gz`, `data/ann.gff3.gz`, 6 contigs, 17,189 genes — **NWAFU FgBase `YL 1.0`**, released `2022-04-21`, Lu et al., 2022; <http://fgbase.wheatscab.com/> / <http://www.wheatscab.com/>). **Third-party biological data excluded from the MIT License**; see [`data/README.md`](../data/README.md).
  - Supports adding, switching, and removing custom species from local FASTA (`.fa`/`.fasta`/`.fna`/`.gz`) and GFF3/GTF (plain or `.gz`) files with automatic contig validation and interval indexing.
- **Supported Track & Trace Formats**:
  - `FASTA` (plain / `.gz`), `GTF` / `GFF3` gene annotations, `BED` (3–12), `bedGraph`, `WIG` (`variableStep` & `fixedStep`), `VCF`, `SAM` (coverage strip + forward/reverse stacked reads), and **Sanger `.ab1` / `.abi` chromatogram traces** (4-color waveforms, base calls, Phred quality bars, X/Y zoom, copy/FASTA export, send to `Primer Design`, and one-click bridge to `Trace Align`).
- **Interactive Navigation**:
  - Cursor-anchored scroll-wheel zoom, left-drag pan, `Shift + Click` 2× zoom, locus/gene jump (`chr:start-end` or gene ID), strand toggle (`+`/`−`), and 3-frame translation overlay.
- **`Shift + Left-Drag` Selection & Right-Click Download**:
  - Highlight any interval across tracks, then right-click to download wrapped `.fasta`, extract with flanks, copy, send to `Primer Design`, or save as a persistent red **ROI** bar.
- **Interactive Primer Overlay Track**: Receives primer sets pushed in one click from `Knockout (1F-8R)`, `Point Mutation`, or `Primer Design`, rendering clickable directional primer arrows with a live detail strip (coordinates, $T_m$, GC%, and sequence). Both the top toolbar and selection context menu provide **`Insert into Interactive MD`** to send the current view's features and primers into `Whiteboard (.md)`.
- **Feature & ROI Flank Extractor**:
  - Right-click any gene, BED feature, or ROI bar to extract customizable 5' upstream / 3' downstream flanking sequences with strand-awareness (auto reverse-complement on `−` strand), soft-masking (lowercase flanks / UPPERCASE core), safe chromosome boundary clamping, live preview, clipboard copy, FASTA download, or direct jump to `Primer Design` / `Knockout (1F-8R)`.

---

## 2. `Trace Align`

Pure-Rust Sanger chromatogram vs. reference alignment:

- **Input & References**: Align one or more `.ab1` / `.abi` files against any open `Sequence Manager` DNA document or loaded FASTA reference, or send a trace directly from `Genome Browser`.
- **Auto Orientation & Affine-Gap Alignment**: Automatically determines `FWD (+)` or `RC (−)` orientation (with exact fluorescence channel inversion, `base_order` complementation, and peak coordinate reversal), uses k-mer diagonal windowing for long references, and performs semi-global Gotoh affine-gap alignment.
- **Peak-Anchored 4-Color Waveforms**: Linearly maps waveform samples between consecutive anchored peaks so every peak apex sits dead-center directly underneath its aligned Reference/Read base (handling SNPs, deletions `-`, and insertions `+N`).
- **Variant & Double-Peak Calling**: Configurable heterozygous double-peak ratio threshold, optional reading-frame `+1/+2/+3` amino acid ribbon with mutation annotation (e.g., `p.Pro42Arg (CCG→CGG)`), Phred quality bars, Prev/Next Diff navigation, clickable mutation summary table jumping to the exact peak, and **CSV / TXT** diff report export.

---

## 3. `Enzyme`

Menu path: `Function → Restriction Enzymes` (`Ctrl+E`)

- Includes **214** built-in Type II restriction enzymes (`assets/enzymes.json`).
- Dual-list selector with search, multi-select, and double-click transfer.
- Enzyme Filter by recognition length (4–13 nt), overhang type/sequence, and heat inactivation, plus Add/Edit/Delete custom enzymes.
- Four views: `Table`, `Sequence`, `Map`, and `Non-cutters` (capped at 50 sites per enzyme), with CSV export.

---

## 4. `Motif`

Menu path: `Function → Motifs` (`Ctrl+M`)

- Includes **67** built-in textbook biological sequence motifs (`assets/motifs.json`).
- Dual-list selector with Add/Edit/Delete custom motifs, `Table` / `Sequence` / `Map` / `Motifs Absent` views, and CSV export.

---

## 5. `Align`

Menu path: `Function → Align Cross Species`

- Pure-Rust progressive profile-profile multiple sequence aligner (with optional external `Clustalw.exe` fallback when installed by the user in `data_dir`).
- Supports `Slow / Accurate` and `Fast / Approximate` modes and configurable gap/transition penalties. Completed alignments open automatically as a new document in `Sequence Manager`.
