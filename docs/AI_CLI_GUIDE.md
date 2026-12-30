# primerMAN AI-Agent CLI & MCP Guide (`primerman-cli`)

`primerman-cli` provides a zero-extra-dependency, pure-Rust **command-line interface and built-in MCP (Model Context Protocol) server** for AI agents and automated pipelines, exposing `primerMAN`'s bioinformatics engines, primer database, plasmid/cloning simulators, knockout/mutation designers, genome extractor, Sanger chromatogram aligner, and bidirectional plain-text Markdown (`.md`) whiteboards.

[← Back to Documentation Hub](README.md)

---

## 1. Key Design Highlights

1. **Deterministic Structured JSON Envelope**: Every command defaults to structured JSON (`ok`, `schema_version`, `command`, `data`, `error`), and also supports `--format compact` (single-line token-saving JSON), `--format text` (human summary), and **`--format md` / `--format markdown`** (interactive Markdown primer-feature map with ```` ```primerman-map ````, summary table, and collapsible `<details>` blocks) across `ko design`, `mut design`, `primer search`, `primer analyze`, and `genome extract`. Use **`--include-md`** to embed Markdown inside JSON output or **`--md-out <path.md>`** to write it directly to disk.
2. **Self-Describing Tool Catalog**: Run `primerman-cli schema --format json|openai|mcp` to export JSON Schema, OpenAI Function Calling, or MCP definitions for all **45 tools**.
3. **4 Invocation Modes**:
   - Standard flag mode: `primerman-cli primer tm --seq ATG...`
   - Direct JSON payload mode: `primerman-cli primer tm --json '{"seq":"ATG..."}'` or `--json-file payload.json`
   - Streaming NDJSON batch pipeline: `primerman-cli batch --input jobs.jsonl` (or stdin)
   - Built-in zero-dependency MCP stdio server: `primerman-cli mcp` (JSON-RPC 2.0 for Claude Desktop / Cursor / Windsurf / Cline, etc.)
4. **Dedicated Console-Subsystem Binary**: Release builds of `primerMAN.exe` on Windows use `windows_subsystem = "windows"` to hide the console window; the standalone `primerman-cli` binary uses the console subsystem so stdin/stdout/stderr piping works reliably on Windows, macOS, and Linux.
5. **Deterministic Exit Codes**:
   - `0`: `OK`
   - `1`: `RUNTIME_ERROR`
   - `2`: `INVALID_ARGUMENT` (includes actionable `hint`)
   - `3`: `IO_ERROR`
   - `4`: `NOT_FOUND`

---

## 2. Build & Test

```bash
# Build both GUI and AI CLI binaries
cargo build --release

# Build only the AI CLI binary
cargo build --release --bin primerman-cli

# Run integration tests covering CLI, whiteboard, plasmid, cloning, and KO/Mut
cargo test --test whiteboard_tests --test plasmid_tests --test cloning_tests --test ko_cardflow_tests --test cli_tests
```

---

## 3. Complete Catalog of 45 AI-Callable Tools

| Group | CLI Command | Tool Name | Description |
| :--- | :--- | :--- | :--- |
| **Schema** | `schema` | `schema` | Export all 45 tool definitions (`--format json\|openai\|mcp`). |
| **Sequence Ops** | `seq transform` | `seq_transform` | Reverse complement (`rc`), complement (`comp`), reverse (`rev`), or uppercase clean (`clean`). |
| | `seq info` | `seq_info` | Length, base composition, GC%, 5' GC clamp, degeneracy, MW, and OD optical activity. |
| | `seq translate` | `seq_translate` | 6-frame translation (`+1..+3 / -1..-3`) across 8 built-in NCBI codon tables. |
| | `seq extract` | `seq_extract` | Extract 1-based closed interval `[start, end]` with optional `--rc`. |
| **Primer Engine** | `primer tm` | `primer_tm` | Dual thermodynamic engines (Breslauer + SantaLucia), 3-method Oligo $T_m$, and suggested $T_a$. |
| | `primer fold` | `primer_fold` | Zuker-Stiegler MFE 2D folding ($\Delta G$, dot-bracket, risk level, optional `--svg-out`). |
| | `primer dimer` | `primer_dimer` | Self-dimer / cross-dimer checks (continuous/non-continuous matches, 3'-end blocking). |
| | `primer analyze` | `primer_analyze` | Full single-primer / pair scoring against template, hairpins, false priming, product $T_m$, and $T_{a,\text{opt}}$. |
| | `primer search` | `primer_search` | Automated/manual PCR primer design with optional `--export-whiteboard out.md`. |
| **Site Scanning** | `scan enzymes` | `scan_enzymes` | Scan 214 built-in Type II restriction enzymes (supports `--names` and `--max-cuts`). |
| | `scan motifs` | `scan_motifs` | Scan 67 built-in biological sequence motifs. |
| **Whiteboard** | `whiteboard inspect` | `whiteboard_inspect` | Parse a `.md` whiteboard to structured JSON with live $T_m$/GC% on Sequence and Primer cards. |
| | `whiteboard create` | `whiteboard_create` | Create an empty or demo TNF-alpha `.md` whiteboard (`--demo`). |
| | `whiteboard add-card` | `whiteboard_add_card` | Add a Sequence, Primer, or Note card (supports `--auto-ta`). |
| | `whiteboard update-card` | `whiteboard_update_card` | Update title, sequence, purpose/$T_a$/mutation annotations, color, strand, or position. |
| | `whiteboard transform-card` | `whiteboard_transform_card` | Apply RC/comp/rev/clean to a full card or `[start, end)` slice and write back to `.md`. |
| | `whiteboard remove-card` | `whiteboard_remove_card` | Remove a card and clean up connected edges. |
| | `whiteboard link` | `whiteboard_link` | Add/update a directed edge (auto-generates `auto_pcr_summary` when linking a second primer to a Sequence card). |
| | `whiteboard unlink` | `whiteboard_unlink` | Remove a directed edge. |
| | `whiteboard layout` | `whiteboard_layout` | Apply collision-free 3-column auto-layout and save `.md`. |
| | `whiteboard audit` | `whiteboard_audit` | Batch QC audit across all primers (dual $T_m$, Zuker MFE fold, pair dimer, `\|ΔTm\|` → `pass`/`warn`/`fail`). |
| **Primer DB** | `db list` | `db_list` | List primer sets and entries with live $T_m$/GC% (supports `--db-file` sandbox isolation). |
| | `db add` | `db_add` | Add a primer (auto-deduplicated by name + sequence). |
| | `db remove` | `db_remove` | Remove a primer by name. |
| | `db import-whiteboard` | `db_import_whiteboard` | Import all Primer cards and annotations from a `.md` whiteboard into the Primer Database. |
| **Freeform Markdown** | `md inspect` | `md_inspect` | Inspect plain `.md` lab notes (without forcing cards), extracting highlight annotations and DNA block RC/$T_m$. |
| | `md annotate` | `md_annotate` | Add 5-color inline highlight annotations `==text==<!-- @note(color): ... -->`. |
| | `md insert-rc` | `md_insert_rc` | Insert reverse complement directly below a target sequence in `.md` (optional `--include-comp`). |
| **Plasmid Map** | `plasmid inspect` | `plasmid_inspect` | Parse `.gb`/`.gbk`/`.dna`/`.pmdna`, reporting topology, GC%, features, unique cutters, and optional `--svg-out`. |
| | `plasmid annotate` | `plasmid_annotate` | Auto-annotate using 39 canonical standard features + circular ORF scan + optional custom library. |
| | `plasmid convert` | `plasmid_convert` | Convert between GenBank (`.gb`), primerMAN JSON (`.dna`/`.pmdna`), FASTA, and SVG maps. |
| **Molecular Cloning** | `clone digest-gel` | `clone_digest_gel` | Multi-enzyme digest (circular/linear) + agarose gel mobility simulation + dark-UV SVG export. |
| | `clone ligate` | `clone_ligate` | Sticky/blunt/isocaudomer ligation simulation with orientation analysis and feature remapping. |
| | `clone golden-gate` | `clone_golden_gate` | Type IIS Golden Gate (`BsaI`/`BsmBI`/`Esp3I`/`BbsI`/`SapI`/`PaqCI`/`AarI`) primer design and assembly simulation. |
| | `clone gibson` | `clone_gibson` | Gibson overlap primer design (junction $T_m$ + Zuker MFE check) and direct assembly simulation. |
| | `clone gateway` | `clone_gateway` | Gateway `attB1`/`attB2` primer design, BP (`pDONR→pENTR`), and LR (`pENTR×pDEST→Expression`) simulation. |
| **Knockout & Mutation** | `ko design` | `ko_design` | Split-Marker knockout primer design (`1F–8R`) using built-in PH-1 or custom FASTA/GFF3, optional custom insertion cassette (`cassette_seq`, `overlap_len`, `tail_2r`, `tail_3f`, `insert_len`), and CSV/XLSX/SVG export. |
| | `mut design` | `mut_design` | Overlap-extension point mutation primer design (SNPs & direct amino acid substitutions such as `p.Ala42Lys`, `A42K`, `aa42>K`) from gene or raw CDS, with optional CSV/XLSX export. |
| | `mut preview-cds` | `mut_preview_cds` | Transcript CDS/protein preview and optimal codon recommendation (`codon_pos`, `target_aa`). |
| **Plasmid & Whiteboard Extensions** | `plasmid dual-insert` | `plasmid_dual_insert` | Dual restriction-site plasmid insertion, feature update, `Insert-F/R` homology-arm primers, and optional `.gb`/`.dna`/`.svg` export. |
| | `plasmid pull-whiteboard` | `plasmid_pull_to_whiteboard` | Pull plasmid coordinates, feature, or dual-enzyme interval into a `.md` whiteboard card or freeform note. |
| | `whiteboard search` | `whiteboard_search` | Sequence search across whiteboard cards and Markdown DNA blocks (IUPAC, mismatches, and reverse complement). |
| | `db export-whiteboard` | `db_export_whiteboard` | Export selected or all Primer DB entries into a `.md` whiteboard as deduplicated Primer cards. |
| **Genome & Trace** | `genome extract` | `genome_extract` | Extract genomic interval by `chrom`+`start`/`end` or `gene` from built-in PH-1 or custom FASTA/GFF3 with flanks and optional RC. |
| | `trace align` | `trace_align` | Align Sanger `.ab1`/`.abi` chromatograms against a reference with auto orientation, SNPs/indels, AA changes, and het double-peak detection. |

---

## 4. Common AI Automation Workflows

### 4.1 Export OpenAI / MCP Tool Schemas

```bash
primerman-cli schema --format openai > primerman_openai_tools.json
primerman-cli schema --format mcp > primerman_mcp_tools.json
```

### 4.2 Design Primers → Export Whiteboard → Run QC Audit → Sync Primer DB

```bash
# 1. Search primers and export the best pair as a draggable .md whiteboard
primerman-cli primer search \
  --template-file target.fasta \
  --product-min 200 --product-max 800 \
  --export-whiteboard assay_board.md

# 2. Run thermodynamic, Zuker MFE 2D fold, and cross-dimer QC audit
primerman-cli whiteboard audit --file assay_board.md --hairpin-dg-limit -3.0 --dimer-dg-limit -5.0

# 3. Import approved primers into the database (supports isolated --db-file)
primerman-cli db import-whiteboard --file assay_board.md --set Project_A

# 4. Generate an interactive clickable Markdown primer-feature map for a KO gene
primerman-cli ko design --gene FG2G33580 --format md --md-out FG2G33580_ko_primers.md
```

### 4.3 Streaming NDJSON Batch Pipeline (Zero Per-Call Startup Overhead)

```bash
cat <<'EOF' | primerman-cli batch
{"id": "p1", "command": "primer_tm", "args": {"seq": "ATGAGCACTGAAAGCATGATCC"}}
{"id": "p2", "command": "primer_fold", "args": {"seq": "TCACAGGGCAATGATCCCAAAG"}}
{"id": "p3", "argv": ["primer", "dimer", "--seq1", "ATGAGCACTGAAAGCATGATCC", "--seq2", "TCACAGGGCAATGATCCCAAAG"]}
EOF
```

### 4.4 Connect as an MCP Server (Claude Desktop / Cursor / Windsurf)

Add the following entry to your MCP client configuration (e.g., `claude_desktop_config.json` or `.cursor/mcp.json`):

```json
{
  "mcpServers": {
    "primerman": {
      "command": "/absolute/path/to/primerman-cli",
      "args": ["mcp"]
    }
  }
}
```

Once connected, the AI assistant can invoke all **45** `primerMAN` tools directly against your freeform `.md` notes, card whiteboards, plasmid maps, genomes, Sanger traces, and primer databases.
