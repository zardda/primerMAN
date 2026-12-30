# Plasmid Map, Molecular Cloning & Markdown Whiteboard

This guide covers three Workspace Ribbon tabs: `Plasmid Map`, `Cloning`, and `Whiteboard (.md)`.

[← Back to Documentation Hub](README.md)

---

## 1. `Plasmid Map`

Menu path: `Function → Plasmid Map` / `File → Open Plasmid Map (.gb / .dna)...`

- **Interactive Circular & Linear Maps**: Native `egui::Painter` rendering with directional feature arrows, concentric lane stacking, base-pair ruler ticks, zoom/rotation controls, click-to-select feature inspector, feature CRUD, and publication-ready **vector SVG export**.
- **Custom Enzyme Selector & Collision-Free Label Layout**: Searchable restriction enzyme picker covering all 214 built-in enzymes (with quick presets for common 6-cutters, unique cutters, select all, and clear). Isoschizomers at identical cut sites are grouped; circular maps use two-sided monotonic vertical relaxation with elbow leader lines and linear maps use greedy multi-lane interval packing consistently across both canvas and SVG export.
- **Dual Restriction-Site Insertion**: Insert any target DNA between two restriction sites on the plasmid to automatically update the map/features and generate homology-arm `Insert-F/R` primers right at the junctions (redundant vector backbone primers are omitted).
- **Drag-to-Select Sequence**: Defaults to **`Select Range`** mode so left-dragging on either Circular maps (including wrap-around across the `1 bp` origin) or Linear maps selects a DNA interval. Use `Alt`+left drag, right-drag, middle-drag, or switch to **`Rotate / Pan`** mode to rotate/pan; press `Esc` to clear. A live selection action bar displays coordinates, length, GC%, and $T_m$ with one-click Copy, Copy RC, `→ Primer Design`, `→ Whiteboard`, and `Save Feature`.
- **Pull to Whiteboard**: Pull coordinates, a named feature, or a dual-enzyme interval directly into `Whiteboard (.md)`.
- **Bidirectional I/O**: Clean-room GenBank (`.gb`/`.gbk`/`.gbff`) parser/serializer supporting `circular`/`linear` topology, `complement()`, and origin-wrapping `join()` features (see [`examples/sample_plasmid.gb`](../examples/sample_plasmid.gb)), plus primerMAN's open plasmid JSON format (`.dna`/`.pmdna`, `primerman-plasmid-v1` schema; see [`examples/sample_plasmid.dna`](../examples/sample_plasmid.dna)).
- **Pure-Rust Auto-Annotation**: Built-in library of 39 canonical promoters, replication origins, antibiotic resistance markers, reporters, tags, terminators, polyA signals, and recombination sites with mismatch-tolerant circular scanning, circular-aware ORF detection, custom GenBank/FASTA library import, and one-click bridges to `Sequence Manager`, `Enzyme`, and `Primer Design`.

---

## 2. `Cloning` (Molecular Cloning)

Menu path: `Function → Molecular Cloning`

- **Simulated Digest Gel & Ligation**: Circular/linear multi-enzyme restriction digest with exact overhang tracking, Ferguson-inspired agarose gel mobility simulation (`0.6%–2.5%` agarose, `1 kb Plus` / `1 kb` / `100 bp` ladders) rendered on a dark-UV canvas with **vector SVG gel export**, plus sticky-end, blunt-end, and isocaudomer ligation (orientation evaluation, self-ligation CIP/rSAP warnings, and feature remapping onto the recombinant plasmid).
- **Golden Gate Assembly (Type IIS)**: Supports `BsaI`, `BsmBI`, `Esp3I`, `BbsI`, `BpiI`, `SapI`, `LguI`, `PaqCI`, and `AarI` with exact external cleavage offsets, automatic flanking primer design (canonical 4-nt / 3-nt overhangs), internal-site domestication warnings, and scarless circular assembly simulation.
- **Gibson Assembly**: Automatic multi-fragment overlap PCR primer designer (5' homology tail + 3' template annealing core) with junction $T_m$ and **Zuker MFE** hairpin checks, plus direct pre-overlapping fragment assembly simulation.
- **Gateway Cloning (BP / LR)**: Automatic `attB1` / `attB2` PCR primer design (with optional Kozak consensus) and exact 15-bp core **BP** (`attB × pDONR → pENTR`) and **LR** (`pENTR × pDEST → Expression Clone`) recombination simulation with built-in demo `pDONR` / `pDEST` vectors and one-click export to `Primer Database` or `Plasmid Map`.

---

## 3. `Whiteboard (.md)`

Menu path: `Function → Markdown Whiteboard` (`Ctrl+W`) / `File → Open/Save Markdown Whiteboard (.md)...`

Zero-dependency bidirectional plain-text Markdown lab note and visual whiteboard. Opening a `.md` file automatically detects whether it is a freeform note or a card board:

### 3.1 Freeform Markdown Document Mode
- Plain-text `.md` notes with zero forced card metadata — 100% compatible with external Markdown editors (see [`examples/sample_freeform_note.md`](../examples/sample_freeform_note.md)). Supports Edit / Split / Preview layouts.
- **5-Color Inline Highlight Annotations**: `==text==<!-- @note(color): ... -->` paired with a live annotation index drawer.
- **Below-Sequence Reverse Complement Rendering & Insertion**: Displays `3'←5'` complement and `5'→3'` RC directly beneath fenced DNA blocks, standalone DNA lines, highlighted DNA fragments, and editor selections with live Length, GC%, and Breslauer + SantaLucia $T_m$. One-click insert appends RC below the original sequence without overwriting it.
- **Interactive Primer-Feature Maps (`primerman-map`)**: Embeds interactive vector maps generated from Knockout, Point Mutation, Primer Design, Genome Browser, or `primerman-cli` directly inside Markdown preview cards. Features zoom/pan ruler, staggered primer arrows with purple 5' tails, clickable chips/features/amplicons expanding color-coded DNA sequences (yellow primer-binding highlight), and one-click Copy / Copy Core / Copy RC / 2D Fold / Sequence Manager actions.
- **Native Collapsible `<details>` & Pipe Tables**: Renders `<details><summary>...</summary>...</details>` blocks as native collapsible headers and Markdown pipe tables as striped grids directly in preview.
- **Direct Send to Sequence Manager**: One-click transfer of selected DNA (or its RC) from the top bar, editor context menu, live selection footer, preview highlight cards, and annotation drawer.
- **One-Click `Clear Doc`**: Toolbar button clears the Markdown document body, file path, selection, annotation index, and embedded primer-map view state in a single click.

### 3.2 Card-Board Canvas Mode
- Every card maps bidirectionally to a standard Markdown `##` section (`<!-- primerman-card: ... -->`, structured annotation bullets, fenced `dna` block, and `<!-- primerman-links ... -->` / `[[Wikilink]]` edges; see [`examples/sample_whiteboard.md`](../examples/sample_whiteboard.md)).
- Interactive canvas with free pan, cursor-anchored scroll-wheel zoom, grid snapping, draggable and resizable **Sequence**, **Primer**, and **Text Note** cards, directional Bezier edges, auto-layout, and a one-click **`Clear Board`** toolbar button that removes all cards/edges and resets zoom, pan, selection, and search state.
- **Live Sequence Search with Highlighting**: Searches across cards and Markdown DNA blocks (IUPAC degenerate bases, mismatches, and reverse complement) with base-level match highlighting.
- **Automatic PCR Summary Card**: Linking two single Primer cards to the same Sequence card automatically generates a summary card displaying expected **amplicon size** and **suggested annealing temperature ($T_a$)** alongside $T_m$ and GC%.
- **One-Click Transforms & Bridges**: RC, Complement, Reverse, and Uppercase Clean on whole cards or selected fragments; live Length, GC%, Breslauer $T_m$, SantaLucia $T_m$, GC clamp, and degeneracy; structured annotations (Purpose, $T_a$, Mutation Site); and one-click transfer to `Primer Design`, Zuker MFE 2D Fold review, `Sequence Manager`, or `Primer Database`.
