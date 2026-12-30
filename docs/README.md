# primerMAN Documentation Hub (Organized by Menu Bar)

This documentation directory is organized following the `primerMAN v0.4.6` **Top Menu Bar (8 menus)** and **Workspace Ribbon (15 tabs)**, along with the `primerman-cli` / MCP automation guide and thermodynamic / dataset references.

[← Back to README](../README.md)

---

## 1. Top Menu Bar Navigation

| Menu | Summary | Guide |
| :--- | :--- | :--- |
| **`File`** | Create/open/save sequences, plasmid maps (`.gb`/`.dna`), Markdown whiteboards (`.md`), Preferences, Degenerate Bases, Recent Files | [MENU_BAR.md §1](MENU_BAR.md#1-file) |
| **`View`** | Toggle header, Sense / Anti-sense / dsDNA strand display, 3-base / 10-base grouping | [MENU_BAR.md §2](MENU_BAR.md#2-view) |
| **`Function`** | Quick navigation to sequence, primer design, oligo tools, multiplex, database, plasmid map, cloning, whiteboard, enzyme, motif, and alignment | [MENU_BAR.md §3](MENU_BAR.md#3-function) |
| **`Translate`** | DNA-to-protein translation, back-translation, and interactive editor for 8 NCBI genetic code tables | [MENU_BAR.md §4](MENU_BAR.md#4-translate) |
| **`Report`** | Optical Activity & MW, Hybridization Time, primer internal stability, and secondary structure reports | [MENU_BAR.md §5](MENU_BAR.md#5-report) |
| **`Graph`** | Interactive full-sequence Melting Temp ($T_m$), GC%, and 5-mer $\Delta G$ stability plots | [MENU_BAR.md §6](MENU_BAR.md#6-graph) |
| **`Window`** | Quick switcher across all open documents | [MENU_BAR.md §7](MENU_BAR.md#7-window) |
| **`Help`** | IUPAC degenerate codes, standard amino acid symbols, GitHub repository, Releases, Issues, built-in PH-1 genome source, and About dialog | [MENU_BAR.md §8](MENU_BAR.md#8-help) |
| **Top-Right Toggles** | UI language toggle (`EN` / Chinese) and Dark / Light theme switch | [MENU_BAR.md §9](MENU_BAR.md#9-language-and-theme-toggles) |

---

## 2. Workspace Ribbon Navigation

Directly beneath the Top Menu Bar sit 15 one-click workspace tabs:

| Workspace Tab | Group | Guide |
| :--- | :--- | :--- |
| `Sequence Manager` | Sequence & Primer Design | [PRIMER_AND_SEQUENCE.md §1](PRIMER_AND_SEQUENCE.md#1-sequence-manager) |
| `Primer Design` | Sequence & Primer Design | [PRIMER_AND_SEQUENCE.md §2](PRIMER_AND_SEQUENCE.md#2-primer-design) |
| `Primer` | Sequence & Primer Design | [PRIMER_AND_SEQUENCE.md §3](PRIMER_AND_SEQUENCE.md#3-primer-oligo-analysis-tools) |
| `Knockout (1F-8R)` | Knockout & Point Mutation | [KO_AND_MUTATION.md §1](KO_AND_MUTATION.md#1-knockout-1f-8r) |
| `Point Mutation` | Knockout & Point Mutation | [KO_AND_MUTATION.md §2](KO_AND_MUTATION.md#2-point-mutation) |
| `Genome Browser` | Genome & Sequence Analysis | [GENOME_AND_ANALYSIS.md §1](GENOME_AND_ANALYSIS.md#1-genome-browser) |
| `Trace Align` | Genome & Sequence Analysis | [GENOME_AND_ANALYSIS.md §2](GENOME_AND_ANALYSIS.md#2-trace-align) |
| `Enzyme` | Genome & Sequence Analysis | [GENOME_AND_ANALYSIS.md §3](GENOME_AND_ANALYSIS.md#3-enzyme) |
| `Motif` | Genome & Sequence Analysis | [GENOME_AND_ANALYSIS.md §4](GENOME_AND_ANALYSIS.md#4-motif) |
| `Align` | Genome & Sequence Analysis | [GENOME_AND_ANALYSIS.md §5](GENOME_AND_ANALYSIS.md#5-align) |
| `Multiplex` | Sequence & Primer Design | [PRIMER_AND_SEQUENCE.md §4](PRIMER_AND_SEQUENCE.md#4-multiplex--nested) |
| `Database` | Sequence & Primer Design | [PRIMER_AND_SEQUENCE.md §5](PRIMER_AND_SEQUENCE.md#5-database-primer-database--synthesis-order-form) |
| `Plasmid Map` | Plasmid, Cloning & Whiteboard | [PLASMID_CLONING_WHITEBOARD.md §1](PLASMID_CLONING_WHITEBOARD.md#1-plasmid-map) |
| `Cloning` | Plasmid, Cloning & Whiteboard | [PLASMID_CLONING_WHITEBOARD.md §2](PLASMID_CLONING_WHITEBOARD.md#2-cloning-molecular-cloning) |
| `Whiteboard (.md)` | Plasmid, Cloning & Whiteboard | [PLASMID_CLONING_WHITEBOARD.md §3](PLASMID_CLONING_WHITEBOARD.md#3-whiteboard-md) |

---

## 3. CLI, Algorithms & Reference Data

- **[AI_CLI_GUIDE.md](AI_CLI_GUIDE.md)**: `primerman-cli` command-line interface and built-in MCP JSON-RPC 2.0 stdio server (**45** AI-callable tools).
- **[THERMODYNAMICS_AND_DATA.md](THERMODYNAMICS_AND_DATA.md)**: Thermodynamic formulas, rating weights, embedded reference datasets (`assets/`), and third-party biological data exclusions (`data/`).

---

## 4. Global Keyboard Shortcuts

On macOS, `Ctrl` maps automatically to `Cmd`.

| Shortcut | Action | Menu |
| :--- | :--- | :--- |
| `Ctrl+O` | Open DNA / Alignment file | `File` |
| `Ctrl+S` | Save current document (saves `.md` whiteboard when on `Whiteboard (.md)`) | `File` |
| `Ctrl+R` | Open Preferences (salt, $\text{Mg}^{2+}$, rating weights) | `File` |
| `Ctrl+B` | Open Degenerate Bases table (IUPAC) | `File` / `Help` |
| `Ctrl+H` | Toggle sequence header visibility | `View` |
| `Ctrl+3` | Group bases by 3 | `View` |
| `Ctrl+0` | Group bases by 10 | `View` |
| `Ctrl+G` | Switch to `Sequence Manager` | `Function` |
| `Ctrl+P` | Switch to `Primer Design` | `Function` |
| `Ctrl+E` | Switch to `Enzyme` | `Function` |
| `Ctrl+M` | Switch to `Motif` | `Function` |
| `Ctrl+W` | Switch to `Whiteboard (.md)` | `Function` |

---

## 5. Citation

If you use **primerMAN** in your research, analysis, or publications, please cite the repository:

> zardda. (2026). *primerMAN: Open-Source Rust + egui Molecular Biology Primer Design and Sequence Analysis Suite*. GitHub. <https://github.com/zardda/primerMAN>
