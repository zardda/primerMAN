# Top Menu Bar Reference

This reference walks through the streamlined `primerMAN v0.4.6` Top Menu Bar (`src/ui/app.rs`), which keeps only **`File`**, **`Window`**, **`Databases`**, and **`Help`** (plus the right-aligned language & theme toggles), while preserving every sequence/primer control directly inside the workspace toolbars and global shortcuts.

[← Back to Documentation Hub](README.md)

---

## 1. `File`

| Menu Item | Shortcut | Description |
| :--- | :--- | :--- |
| **New DNA Sequence...** | — | Opens a dialog to create a new custom DNA sequence document. |
| **New Protein Sequence...** | — | Opens a dialog to create a new protein sequence document. |
| **Open DNA / Alignment...** | `Ctrl+O` | Imports `.fasta`, `.fa`, `.fas`, `.seq`, `.pro`, `.gb`, `.gbk`, `.dna`, `.pmdna`, `.aln`, `.pmseq`, or `.txt`. Unknown plain text launches the Import Sequence Wizard. Opening `.gb`/`.gbk`/`.dna`/`.pmdna` also loads the file into `Plasmid Map`. |
| **Open Protein Sequence...** | — | Opens a file as a protein sequence document. |
| **Save** | `Ctrl+S` | Saves the active sequence document (`.pmseq`). When `Whiteboard (.md)` is active, `Ctrl+S` saves the current Markdown whiteboard instead. |
| **Save As...** | — | Saves the active sequence document as `.pmseq` or `.fasta`. |
| **Open Plasmid Map (.gb / .dna)...** | — | Parses GenBank (`.gb`/`.gbk`/`.gbff`), primerMAN plasmid JSON (`.dna`/`.pmdna`), or FASTA and switches to [Plasmid Map](PLASMID_CLONING_WHITEBOARD.md#1-plasmid-map). |
| **Open Markdown Whiteboard (.md)...** | — | Opens a `.md` file, auto-detects Freeform Note vs. Card Board mode, and switches to [Whiteboard (.md)](PLASMID_CLONING_WHITEBOARD.md#3-whiteboard-md). |
| **Save Markdown Whiteboard (.md)...** | — | Writes the current whiteboard bidirectionally back to plain-text `.md`. |
| **Preferences...** | `Ctrl+R` | Configures monovalent salt, $\text{Mg}^{2+}$, primer concentration, temperature, and rating weights. See [THERMODYNAMICS_AND_DATA.md](THERMODYNAMICS_AND_DATA.md). |
| **Degenerate Bases** | `Ctrl+B` | Opens the IUPAC degenerate base reference dialog. |
| **Recent Files** | — | Lists recently opened files for one-click reloading. |

---

## 2. `Window`

Lists every currently open sequence or alignment document with its length (`bp` / `aa`). Clicking an entry switches the active document, updates the 5' start coordinate, clears stale enzyme/motif results, and re-initializes the default primer pair.

---

## 3. `Databases` (Related Databases)

Provides one-click access to the **Related Databases Overview** dialog, all built-in/bundled local databases, and commonly used online biological databases:

### 3.1 Built-in & Bundled Local Databases
- **NWAFU FgBase `YL 1.0`** (*Fusarium graminearum* PH-1, 6 contigs, 17,189 genes; Lu et al., 2022 — excluded from MIT License; see [`data/README.md`](../data/README.md))
- **Primer Database** — jumps directly to [Database](PRIMER_AND_SEQUENCE.md#5-database-primer-database--synthesis-order-form)
- **Oligo Database (`.ODB`)** — jumps directly to [Primer (Oligo Tools)](PRIMER_AND_SEQUENCE.md#3-primer-oligo-analysis-tools)
- **Restriction Enzymes (`214`)** — jumps directly to [Enzyme](GENOME_AND_ANALYSIS.md#3-enzyme)
- **Biological Motifs (`67`)** — jumps directly to [Motif](GENOME_AND_ANALYSIS.md#4-motif)
- **NCBI Genetic Codes (`8`)** — opens the interactive Codon Table Editor
- **Plasmid Standard Features (`39`)** — jumps directly to [Plasmid Map](PLASMID_CLONING_WHITEBOARD.md#1-plasmid-map)

### 3.2 Online Biological Databases & Tools
- **FgBase — Wheat Scab / *F. graminearum*** (`http://fgbase.wheatscab.com/`)
- **NCBI Nucleotide / GenBank / RefSeq** (`https://www.ncbi.nlm.nih.gov/nuccore/`)
- **NCBI Primer-BLAST** (`https://www.ncbi.nlm.nih.gov/tools/primer-blast/`)
- **NCBI BLASTn** (`https://blast.ncbi.nlm.nih.gov/Blast.cgi?PROGRAM=blastn`)
- **FungiDB (VEuPathDB)** (`https://fungidb.org/`)
- **Ensembl Fungi** (`https://fungi.ensembl.org/`)
- **Addgene Vector Database** (`https://www.addgene.org/vector-database/`)
- **UniProtKB** (`https://www.uniprot.org/`)
- **REBASE (Restriction Enzymes)** (`http://rebase.neb.com/rebase/rebase.html`)
- **PROSITE (Motifs & Domains)** (`https://prosite.expasy.org/`)

---

## 4. `Help`

| Menu Item | Description |
| :--- | :--- |
| **Related Databases...** | Opens the Related Databases overview modal. |
| **Degenerate Codes (IUPAC)** | Opens the IUPAC degenerate base table. |
| **Amino Acid Symbols (Standard)** | Opens the standard 1-letter / 3-letter amino acid reference table. |
| **GitHub Repository (zardda/primerMAN)** | Opens the project repository in the default browser. |
| **Releases & Downloads** | Opens GitHub Releases for Windows and macOS installers. |
| **Report Issue / Feedback** | Opens GitHub Issues for bug reports, feature requests, or rightsholder notices. |
| **Built-in PH-1 Genome Source (fg)** | Opens the source site for the bundled PH-1 genome (<http://www.wheatscab.com/>). |
| **About primerMAN** | Displays version details, citation notice, license notices, and third-party attributions. |

---

## 5. Language and Theme Toggles

Two global toggle buttons sit on the far right of the Top Menu Bar and persist automatically to the OS app-data directory:

- **`EN` / Chinese toggle**: Switches the UI between English and Chinese in real time.
- **Moon / Sun toggle**: Switches between Dark and Light themes.

---

## 6. Workspace Toolbar Controls & Global Shortcuts

All controls previously grouped under `View`, `Function`, `Translate`, `Report`, and `Graph` remain directly available in context without leaving the active workspace:

- **`Sequence Manager` toolbar**: Header toggle, `S` / `A` / `dsDNA` strand view, `3` / `10` grouping, `To Protein`, `To DNA`, **`Codon Table`**, **`Graphs ▾`** (`Tm`, `GC%`, `Internal Stability 5-mer ΔG`), and **`Reports ▾`** (`Optical Activity & MW`, `Hybridization Time`, `Internal Stability (Primer)`).
- **`Primer Design` toolbar**: `Search`, `Search Results`, `Edit Primer`, `Multiplex/Nested`, `Interactive MD`, `Tm Graph`, `GC% Graph`, **`ΔG Graph`**, `Optical Activity`, **`Hyb Time`**, and inline Hairpin / Dimer / Cross Dimer / False Priming / Internal Stability reports.
- **Workspace Ribbon**: All 15 tabs (`Sequence Manager`, `Primer Design`, `Primer`, `Knockout (1F-8R)`, `Point Mutation`, `Genome Browser`, `Trace Align`, `Enzyme`, `Motif`, `Align`, `Multiplex`, `Database`, `Plasmid Map`, `Cloning`, `Whiteboard (.md)`) remain one click away beneath the Top Menu Bar.
- **Global Keyboard Shortcuts**: `Ctrl+O`, `Ctrl+S`, `Ctrl+R`, `Ctrl+B`, `Ctrl+H`, `Ctrl+3`, `Ctrl+0`, `Ctrl+G`, `Ctrl+P`, `Ctrl+E`, `Ctrl+M`, and `Ctrl+W` all continue to work identically.
