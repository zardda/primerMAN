# Top Menu Bar Reference

This reference walks through every menu item in the `primerMAN` Top Menu Bar (`src/ui/app.rs`) from left to right, including shortcuts and links to the corresponding workspace guides.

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

## 2. `View`

Controls sequence display formatting:

| Menu Item | Shortcut | Description |
| :--- | :--- | :--- |
| **Show Header** | `Ctrl+H` | Toggles display of the sequence header metadata. |
| **Sense Strand** | — | Displays only the `5'→3'` sense strand. |
| **Anti-sense Strand** | — | Displays only the complementary anti-sense strand. |
| **dsDNA** | — | Displays both strands as double-stranded DNA. |
| **Group by 3** | `Ctrl+3` | Groups bases in triplets (codons). |
| **Group by 10** | `Ctrl+0` | Groups bases in blocks of 10. |

---

## 3. `Function`

Provides direct access to workspaces and core primer dialogs (also available from the Workspace Ribbon):

| Menu Item | Shortcut | Target Guide |
| :--- | :--- | :--- |
| **Sequence Manager** | `Ctrl+G` | [Sequence Manager](PRIMER_AND_SEQUENCE.md#1-sequence-manager) |
| **Primer Design** | `Ctrl+P` | [Primer Design](PRIMER_AND_SEQUENCE.md#2-primer-design) |
| **Primer** | — | [Oligo Analysis Tools](PRIMER_AND_SEQUENCE.md#3-primer-oligo-analysis-tools) |
| **Search Primers...** | — | Switches to `Primer Design` and opens the search criteria dialog ([details](PRIMER_AND_SEQUENCE.md#22-automatic--manual-primer-search)). |
| **Edit Primer / Mutagenesis...** | — | Opens the inline primer editor & restriction site comparison dialog ([details](PRIMER_AND_SEQUENCE.md#23-edit-primer--site-directed-mutagenesis)). |
| **Multiplex / Nested Primers** | — | Syncs search candidates into the pool and opens [Multiplex / Nested](PRIMER_AND_SEQUENCE.md#4-multiplex--nested). |
| **Primer Database** | — | [Primer Database & Synthesis Order Form](PRIMER_AND_SEQUENCE.md#5-database-primer-database--synthesis-order-form) |
| **Plasmid Map (Circular / Linear)** | — | [Plasmid Map](PLASMID_CLONING_WHITEBOARD.md#1-plasmid-map) |
| **Molecular Cloning (GG/Gibson/Gateway/Gel)** | — | [Molecular Cloning](PLASMID_CLONING_WHITEBOARD.md#2-cloning-molecular-cloning) |
| **Markdown Whiteboard** | `Ctrl+W` | [Whiteboard (.md)](PLASMID_CLONING_WHITEBOARD.md#3-whiteboard-md) |
| **Restriction Enzymes** | `Ctrl+E` | [Enzyme Analysis](GENOME_AND_ANALYSIS.md#3-enzyme) |
| **Motifs** | `Ctrl+M` | [Motif Analysis](GENOME_AND_ANALYSIS.md#4-motif) |
| **Align Cross Species** | — | [Multiple Sequence Alignment](GENOME_AND_ANALYSIS.md#5-align) |

> **Note**: `Knockout (1F-8R)`, `Point Mutation`, `Genome Browser`, and `Trace Align` are accessed directly from the Workspace Ribbon below the Top Menu Bar. See [KO_AND_MUTATION.md](KO_AND_MUTATION.md) and [GENOME_AND_ANALYSIS.md](GENOME_AND_ANALYSIS.md).

---

## 4. `Translate`

| Menu Item | Description |
| :--- | :--- |
| **To Protein...** | Translates the active DNA sequence into protein using any of the 8 embedded NCBI genetic code tables. |
| **To DNA (Back-translate)...** | Back-translates a protein sequence into (degenerate) DNA. |
| **Edit Codon Table...** | Opens the interactive editor for the 8 NCBI genetic code tables (1, 2, 3, 4, 5, 6, 9, 11). |

---

## 5. `Report`

| Menu Item | Description |
| :--- | :--- |
| **Optical Activity & MW** | Displays molecular weight and optical activity (OD) calculations. |
| **Hybridization Time** | Calculates hybridization $t_{1/2}$ and $t_{90}$. |
| **Internal Stability (Primer)** | Opens the 5-mer internal stability plot for the active primer. |
| **Sense Hairpin Report** | *(Shown when a primer pair is active)* Displays hairpin structures and bond diagrams. |
| **Sense Dimer Report** | Displays self-dimer structures and $\Delta G$. |
| **Cross Dimer Report** | Displays pairwise cross-dimer structures. |
| **Sense False Priming** | Displays false priming sites against the template and other open sequences. |

---

## 6. `Graph`

Opens interactive whole-sequence plots with crosshair readout and click-to-select positioning:

| Menu Item | Description |
| :--- | :--- |
| **Melting Temp (Tm)** | Sliding-window $T_m$ profile along the sequence. |
| **GC%** | Sliding-window GC content profile. |
| **Internal Stability (5-mer ΔG)** | Sliding-window 5-mer thermodynamic stability ($\Delta G$) profile. |

---

## 7. `Window`

Lists every currently open sequence or alignment document with its length (`bp` / `aa`). Clicking an entry switches the active document, updates the 5' start coordinate, clears stale enzyme/motif results, and re-initializes the default primer pair.

---

## 8. `Help`

| Menu Item | Description |
| :--- | :--- |
| **Degenerate Codes (IUPAC)** | Opens the IUPAC degenerate base table. |
| **Amino Acid Symbols (Standard)** | Opens the standard 1-letter / 3-letter amino acid reference table. |
| **GitHub Repository (zardda/primerMAN)** | Opens the project repository in the default browser. |
| **Releases & Downloads** | Opens GitHub Releases for Windows and macOS installers. |
| **Report Issue / Feedback** | Opens GitHub Issues for bug reports, feature requests, or rightsholder notices. |
| **Built-in PH-1 Genome Source (fg)** | Opens the source site for the bundled PH-1 genome (<http://www.wheatscab.com/>). |
| **About primerMAN** | Displays version details, license notices, and third-party attributions. |

---

## 9. Language and Theme Toggles

Two global toggle buttons sit on the far right of the Top Menu Bar and persist automatically to the OS app-data directory:

- **`EN` / Chinese toggle**: Switches the UI between English and Chinese in real time.
- **Moon / Sun toggle**: Switches between Dark and Light themes.
