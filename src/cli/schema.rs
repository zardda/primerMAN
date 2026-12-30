use serde_json::{json, Value};

/// Return the canonical catalog of AI-callable primerMAN tools with JSON Schema
/// parameter definitions, descriptions, and CLI equivalents.
pub fn tool_catalog() -> Vec<Value> {
    vec![
        json!({
            "name": "seq_transform",
            "cli": "seq transform",
            "description": "Transform a DNA sequence or file via reverse complement (rc), complement (comp), reverse (rev), or uppercase IUPAC cleanup (clean).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "seq": { "type": "string", "description": "Raw DNA/primer sequence (use '-' to read stdin)." },
                    "seq_file": { "type": "string", "description": "Path to FASTA/GenBank/SEQ/pmseq/text file." },
                    "op": { "type": "string", "enum": ["rc", "comp", "rev", "clean"], "default": "rc", "description": "Sequence transformation operation." }
                },
                "required": ["op"]
            }
        }),
        json!({
            "name": "seq_info",
            "cli": "seq info",
            "description": "Compute DNA length, A/C/G/T/degenerate counts, GC%, 5' GC clamp, degeneracy factor, and optical activity (MW, eps260, nmol/OD, ug/OD).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "seq": { "type": "string", "description": "Raw DNA sequence." },
                    "seq_file": { "type": "string", "description": "Path to sequence file." }
                }
            }
        }),
        json!({
            "name": "seq_translate",
            "cli": "seq translate",
            "description": "Translate DNA into amino acids in reading frames +1/+2/+3/-1/-2/-3 using one of 8 embedded NCBI genetic code tables.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "seq": { "type": "string", "description": "Raw DNA sequence." },
                    "seq_file": { "type": "string", "description": "Path to sequence file." },
                    "frame": { "type": "integer", "enum": [1, 2, 3, -1, -2, -3], "default": 1, "description": "Reading frame (+1..+3 or -1..-3)." },
                    "table": { "type": "integer", "default": 0, "description": "0-based index into embedded NCBI codon tables (0 = Standard)." }
                }
            }
        }),
        json!({
            "name": "seq_extract",
            "cli": "seq extract",
            "description": "Extract a 1-based inclusive subsequence interval [start, end] from a DNA sequence or file, optionally reverse-complemented.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "seq": { "type": "string", "description": "Raw DNA sequence." },
                    "seq_file": { "type": "string", "description": "Path to sequence file." },
                    "start": { "type": "integer", "minimum": 1, "description": "1-based inclusive start coordinate." },
                    "end": { "type": "integer", "minimum": 1, "description": "1-based inclusive end coordinate." },
                    "rc": { "type": "boolean", "default": false, "description": "Return reverse complement of extracted interval." }
                },
                "required": ["start", "end"]
            }
        }),
        json!({
            "name": "primer_tm",
            "cli": "primer tm",
            "description": "Compute real-time primer metrics using primerMAN's dual thermodynamic engines: Breslauer (1986) Tm, SantaLucia (1998) Tm, 3-method Oligo Tm (Thermo / Hybridization %GC / Wallace), GC%, 5' GC clamp, degeneracy, and suggested annealing temperature (Ta).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "seq": { "type": "string", "description": "Primer DNA sequence (5'->3')." },
                    "seq_file": { "type": "string", "description": "Optional sequence file path." },
                    "na_mm": { "type": "number", "default": 50.0, "description": "Monovalent cation concentration [Na+/K+] in mM." },
                    "mg_mm": { "type": "number", "default": 1.5, "description": "Free Mg2+ concentration in mM." },
                    "primer_conc_pm": { "type": "number", "default": 50.0, "description": "Nucleic acid concentration in pM for Breslauer Tm." },
                    "dna_conc_nm": { "type": "number", "default": 50.0, "description": "Oligo concentration in nM for Oligo 3-method Tm." },
                    "temp_c": { "type": "number", "default": 25.0, "description": "Reference temperature (°C) for ΔG." }
                }
            }
        }),
        json!({
            "name": "primer_fold",
            "cli": "primer fold",
            "description": "Run Zuker-Stiegler MFE 2D DNA secondary structure folding (SantaLucia 1998 + G·T wobble) on a primer/oligo (<=200 nt), returning minimum free energy (kcal/mol), dot-bracket structure, base pairs, risk classification, and optional SVG export.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "seq": { "type": "string", "description": "Primer/oligo DNA sequence (5'->3')." },
                    "seq_file": { "type": "string", "description": "Optional sequence file path." },
                    "svg_out": { "type": "string", "description": "Optional output path to save the 2D planar stem-loop SVG diagram." }
                }
            }
        }),
        json!({
            "name": "primer_dimer",
            "cli": "primer dimer",
            "description": "Check pairwise complementarity, continuous/discontinuous cross-dimers, and 3'-end blocking risk between two primers (or self-dimer when seq2 is omitted).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "seq1": { "type": "string", "description": "First primer sequence (5'->3')." },
                    "seq2": { "type": "string", "description": "Second primer sequence (5'->3'); omit to test self-dimer." },
                    "temp_c": { "type": "number", "default": 25.0, "description": "Temperature (°C) for ΔG evaluation." }
                },
                "required": ["seq1"]
            }
        }),
        json!({
            "name": "primer_analyze",
            "cli": "primer analyze",
            "description": "Perform full primer or primer-pair analysis against a DNA template: rating, Tm, GC%, 3'/5' stability, optical activity, hairpins, self-dimers, false priming, cross-dimers, amplicon length/Tm, and optimal Ta.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "sense": { "type": "string", "description": "Forward / sense primer sequence (5'->3')." },
                    "antisense": { "type": "string", "description": "Optional reverse / anti-sense primer sequence (5'->3')." },
                    "template": { "type": "string", "description": "Optional template DNA sequence." },
                    "template_file": { "type": "string", "description": "Optional template FASTA/GenBank/pmseq file path." },
                    "na_mm": { "type": "number", "default": 50.0 },
                    "mg_mm": { "type": "number", "default": 1.5 },
                    "temp_c": { "type": "number", "default": 25.0 },
                    "md_out": { "type": "string", "description": "Optional .md path to write an interactive primer-feature map (for pair mode)." },
                    "include_md": { "type": "boolean", "default": false, "description": "Include rendered interactive Markdown in `interactive_md` (automatic with `--format md`)." }
                },
                "required": ["sense"]
            }
        }),
        json!({
            "name": "primer_search",
            "cli": "primer search",
            "description": "Run primerMAN's automatic or manual PCR/sequencing/probe primer search on a DNA template, returning top-ranked primer pairs or single primers and optionally exporting results into a bidirectional Markdown (.md) whiteboard.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "template": { "type": "string", "description": "Template DNA sequence." },
                    "template_file": { "type": "string", "description": "Path to template FASTA/GenBank/pmseq file." },
                    "product_min": { "type": "integer", "default": 100, "description": "Minimum PCR product length (bp)." },
                    "product_max": { "type": "integer", "default": 1000, "description": "Maximum PCR product length (bp)." },
                    "len_min": { "type": "integer", "default": 18, "description": "Minimum primer length (nt)." },
                    "len_max": { "type": "integer", "default": 24, "description": "Maximum primer length (nt)." },
                    "mode": { "type": "string", "enum": ["auto", "manual"], "default": "auto" },
                    "stringency": { "type": "string", "enum": ["very-high", "high", "medium", "low"], "default": "high" },
                    "search_type": { "type": "string", "enum": ["pairs", "sense", "antisense", "both"], "default": "pairs" },
                    "top": { "type": "integer", "default": 10, "description": "Maximum number of top results to return." },
                    "export_whiteboard": { "type": "string", "description": "Optional .md path to write top pair + template as a draggable Markdown whiteboard." },
                    "md_out": { "type": "string", "description": "Optional .md path to write an interactive clickable primer-feature map Markdown document." },
                    "include_md": { "type": "boolean", "default": false, "description": "Include rendered interactive Markdown in `interactive_md` (automatic with `--format md`)." }
                }
            }
        }),
        json!({
            "name": "scan_enzymes",
            "cli": "scan enzymes",
            "description": "Scan a DNA sequence against primerMAN's 214 built-in Type II restriction enzymes (optionally filtered by name list or maximum cut count).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "seq": { "type": "string", "description": "DNA sequence." },
                    "seq_file": { "type": "string", "description": "Path to DNA file." },
                    "names": { "type": "string", "description": "Comma-separated subset of enzyme names (e.g. EcoRI,BamHI,HindIII)." },
                    "max_cuts": { "type": "integer", "default": 0, "description": "Filter to enzymes cutting <= max_cuts times (0 = unlimited)." },
                    "include_non_cutters": { "type": "boolean", "default": false, "description": "Include list of non-cutting enzyme names." }
                }
            }
        }),
        json!({
            "name": "scan_motifs",
            "cli": "scan motifs",
            "description": "Scan a DNA sequence against primerMAN's 67 built-in biological sequence motifs.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "seq": { "type": "string", "description": "DNA sequence." },
                    "seq_file": { "type": "string", "description": "Path to DNA file." },
                    "names": { "type": "string", "description": "Optional comma-separated motif name filter." }
                }
            }
        }),
        json!({
            "name": "whiteboard_inspect",
            "cli": "whiteboard inspect",
            "description": "Parse a plain-text Markdown (.md) whiteboard file into structured JSON (cards, coordinates, annotations, edges) with live Breslauer & SantaLucia Tm, GC%, and length computed for every DNA/primer card.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Path to the .md whiteboard file." }
                },
                "required": ["file"]
            }
        }),
        json!({
            "name": "whiteboard_create",
            "cli": "whiteboard create",
            "description": "Create a new standard Markdown (.md) whiteboard file (empty or pre-populated with the built-in TNF-alpha demo board).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Destination .md file path." },
                    "title": { "type": "string", "default": "primerMAN Whiteboard" },
                    "description": { "type": "string", "default": "" },
                    "demo": { "type": "boolean", "default": false }
                },
                "required": ["file"]
            }
        }),
        json!({
            "name": "whiteboard_add_card",
            "cli": "whiteboard add-card",
            "description": "Add a Sequence, Primer, or Note card to a Markdown (.md) whiteboard and persist cleanly, with optional automatic Ta calculation.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Path to the .md whiteboard file." },
                    "kind": { "type": "string", "enum": ["sequence", "primer", "note"], "default": "primer" },
                    "title": { "type": "string", "description": "Card title." },
                    "seq": { "type": "string", "default": "", "description": "Optional DNA/primer sequence." },
                    "strand": { "type": "string", "enum": ["sense", "antisense"], "description": "Primer strand." },
                    "purpose": { "type": "string", "default": "" },
                    "ta": { "type": "string", "default": "" },
                    "auto_ta": { "type": "boolean", "default": false, "description": "Auto-populate Ta from live Tm if ta is empty." },
                    "mutation": { "type": "string", "default": "" },
                    "body": { "type": "string", "default": "" },
                    "color": { "type": "string", "enum": ["default", "blue", "green", "amber", "red", "purple"] },
                    "x": { "type": "number" },
                    "y": { "type": "number" }
                },
                "required": ["file", "title"]
            }
        }),
        json!({
            "name": "whiteboard_update_card",
            "cli": "whiteboard update-card",
            "description": "Update an existing card's title, sequence, annotations (purpose/ta/mutation), body, color, strand, or position inside a .md whiteboard.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Path to the .md whiteboard file." },
                    "id": { "type": "string", "description": "Target card ID (e.g. c1)." },
                    "title": { "type": "string" },
                    "seq": { "type": "string" },
                    "strand": { "type": "string", "enum": ["sense", "antisense"] },
                    "purpose": { "type": "string" },
                    "ta": { "type": "string" },
                    "auto_ta": { "type": "boolean", "default": false },
                    "mutation": { "type": "string" },
                    "body": { "type": "string" },
                    "color": { "type": "string", "enum": ["default", "blue", "green", "amber", "red", "purple"] },
                    "x": { "type": "number" },
                    "y": { "type": "number" }
                },
                "required": ["file", "id"]
            }
        }),
        json!({
            "name": "whiteboard_transform_card",
            "cli": "whiteboard transform-card",
            "description": "Apply RC / Complement / Reverse / Clean to a card's full sequence or a 0-based character slice [start, end) and save back to .md.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Path to the .md whiteboard file." },
                    "id": { "type": "string", "description": "Card ID." },
                    "op": { "type": "string", "enum": ["rc", "comp", "rev", "clean"], "default": "rc" },
                    "start": { "type": "integer", "minimum": 0, "description": "Optional 0-based inclusive start char index." },
                    "end": { "type": "integer", "minimum": 0, "description": "Optional 0-based exclusive end char index." }
                },
                "required": ["file", "id", "op"]
            }
        }),
        json!({
            "name": "whiteboard_remove_card",
            "cli": "whiteboard remove-card",
            "description": "Remove a card and its incident edges from a .md whiteboard file.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string" },
                    "id": { "type": "string" }
                },
                "required": ["file", "id"]
            }
        }),
        json!({
            "name": "whiteboard_link",
            "cli": "whiteboard link",
            "description": "Add or update a directed edge between two cards in a .md whiteboard.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string" },
                    "from": { "type": "string", "description": "Source card ID or title." },
                    "to": { "type": "string", "description": "Target card ID or title." },
                    "label": { "type": "string", "default": "" }
                },
                "required": ["file", "from", "to"]
            }
        }),
        json!({
            "name": "whiteboard_unlink",
            "cli": "whiteboard unlink",
            "description": "Remove a directed edge between two cards in a .md whiteboard.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string" },
                    "from": { "type": "string" },
                    "to": { "type": "string" }
                },
                "required": ["file", "from", "to"]
            }
        }),
        json!({
            "name": "whiteboard_layout",
            "cli": "whiteboard layout",
            "description": "Auto-arrange all cards on a non-overlapping 3-column grid and save the .md whiteboard.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string" }
                },
                "required": ["file"]
            }
        }),
        json!({
            "name": "whiteboard_audit",
            "cli": "whiteboard audit",
            "description": "Run an AI quality-control audit across an entire .md whiteboard: computes dual Tm (Breslauer/SantaLucia), Zuker MFE 2D fold ΔG on every primer card, and cross-dimer / ΔTm checks on every linked primer pair, returning structured warnings and pass/warn/fail verdicts.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Path to the .md whiteboard file." },
                    "hairpin_dg_limit": { "type": "number", "default": -3.0, "description": "Warn when Zuker MFE ΔG <= threshold (kcal/mol)." },
                    "dimer_dg_limit": { "type": "number", "default": -5.0, "description": "Warn when cross-dimer ΔG <= threshold (kcal/mol)." },
                    "max_tm_diff": { "type": "number", "default": 5.0, "description": "Warn when linked primer pair |ΔTm| > threshold (°C)." }
                },
                "required": ["file"]
            }
        }),
        json!({
            "name": "db_list",
            "cli": "db list",
            "description": "List primer database sets and primers with live computed length, GC%, and Breslauer/SantaLucia Tm.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "db_file": { "type": "string", "description": "Optional custom primer database JSON path (defaults to primerMAN app-data store)." },
                    "set": { "type": "string", "description": "Optional set name filter." }
                }
            }
        }),
        json!({
            "name": "db_add",
            "cli": "db add",
            "description": "Add a primer record to the primerMAN primer database (deduplicated by name+sequence).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "db_file": { "type": "string", "description": "Optional custom primer database JSON path." },
                    "set": { "type": "string", "description": "Target set name (created if absent; defaults to active set)." },
                    "name": { "type": "string" },
                    "seq": { "type": "string" },
                    "strand": { "type": "string", "enum": ["sense", "antisense"], "default": "sense" },
                    "notes": { "type": "string", "default": "" },
                    "purification": { "type": "string", "default": "Desalted" }
                },
                "required": ["name", "seq"]
            }
        }),
        json!({
            "name": "db_remove",
            "cli": "db remove",
            "description": "Remove a primer by name from a primer database set.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "db_file": { "type": "string" },
                    "set": { "type": "string" },
                    "name": { "type": "string" }
                },
                "required": ["name"]
            }
        }),
        json!({
            "name": "db_import_whiteboard",
            "cli": "db import-whiteboard",
            "description": "Import all Primer cards from a .md whiteboard into the primer database (deduplicated, carrying Purpose/Ta/Mutation notes).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Path to .md whiteboard file." },
                    "db_file": { "type": "string", "description": "Optional custom primer database JSON path." },
                    "set": { "type": "string", "description": "Optional target database set name." }
                },
                "required": ["file"]
            }
        }),
        json!({
            "name": "md_inspect",
            "cli": "md inspect",
            "description": "Inspect a normal freeform Markdown (.md) research note (without converting to cards): extracts all highlight annotations (==text==<!-- @note(color): ... -->) and fenced DNA blocks with computed 3'<-5' complement, 5'->3' reverse complement, GC%, and Breslauer/SantaLucia Tm.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Path to a .md file." },
                    "markdown": { "type": "string", "description": "Inline Markdown text (alternative to file)." }
                }
            }
        }),
        json!({
            "name": "md_annotate",
            "cli": "md annotate",
            "description": "Highlight and annotate a target substring or DNA sequence in a normal freeform Markdown (.md) note using Obsidian-compatible syntax ==text==<!-- @note(color): note -->.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Path to input .md file." },
                    "markdown": { "type": "string", "description": "Inline Markdown text (alternative to file)." },
                    "target": { "type": "string", "description": "Exact substring or sequence to highlight." },
                    "color": { "type": "string", "enum": ["yellow", "green", "blue", "red", "purple"], "default": "yellow" },
                    "note": { "type": "string", "default": "", "description": "Annotation comment attached to the highlight." },
                    "out": { "type": "string", "description": "Output .md path (defaults to overwriting --file when --file is given)." }
                },
                "required": ["target"]
            }
        }),
        json!({
            "name": "md_insert_rc",
            "cli": "md insert-rc",
            "description": "Compute the 5'->3' reverse complement (and optional 3'<-5' complement) of a DNA sequence inside a freeform Markdown (.md) note and insert it directly on the line below without modifying the original sequence.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Path to input .md file." },
                    "markdown": { "type": "string", "description": "Inline Markdown text (alternative to file)." },
                    "seq": { "type": "string", "description": "Target DNA sequence substring present in the Markdown document." },
                    "include_comp": { "type": "boolean", "default": false, "description": "Also insert aligned 3'<-5' complement line above the 5'->3' RC line." },
                    "out": { "type": "string", "description": "Output .md path (defaults to overwriting --file when --file is given)." }
                },
                "required": ["seq"]
            }
        }),
        json!({
            "name": "plasmid_inspect",
            "cli": "plasmid inspect",
            "description": "Inspect a plasmid file (.gb/.gbk GenBank, .dna/.pmdna primerMAN JSON, or FASTA) or inline DNA sequence: returns topology, length, GC%, feature annotations, primers, restriction enzyme cut summary (unique cutters), and optional circular/linear SVG map export.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Path to .gb/.gbk/.dna/.pmdna/.fasta file." },
                    "seq": { "type": "string", "description": "Inline DNA sequence (alternative to file)." },
                    "name": { "type": "string", "default": "Plasmid", "description": "Name when using inline --seq." },
                    "circular": { "type": "boolean", "default": true, "description": "Topology when using inline --seq." },
                    "max_cuts": { "type": "integer", "default": 1, "description": "Max cuts per enzyme included in restriction_sites summary (1 = unique cutters, 0 = all)." },
                    "svg_out": { "type": "string", "description": "Optional path to write SVG plasmid map." },
                    "svg_mode": { "type": "string", "enum": ["circular", "linear"], "default": "circular" }
                }
            }
        }),
        json!({
            "name": "plasmid_annotate",
            "cli": "plasmid annotate",
            "description": "Automatically annotate a plasmid or DNA sequence using primerMAN's built-in clean-room standard plasmid feature library (promoters, ori, selection markers, reporters, terminators, cloning/att sites) plus optional circular ORF detection and custom GenBank/FASTA feature databases.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Path to input .gb/.gbk/.dna/.pmdna/.fasta plasmid." },
                    "seq": { "type": "string", "description": "Inline DNA sequence (alternative to file)." },
                    "name": { "type": "string", "default": "Plasmid" },
                    "circular": { "type": "boolean", "default": true },
                    "min_identity": { "type": "number", "default": 0.90, "description": "Minimum fractional sequence identity (0.70-1.0)." },
                    "detect_orfs": { "type": "boolean", "default": true, "description": "Also annotate ORFs >= min_orf_aa amino acids." },
                    "min_orf_aa": { "type": "integer", "default": 100 },
                    "custom_db": { "type": "string", "description": "Optional path to custom GenBank or FASTA feature library." },
                    "out": { "type": "string", "description": "Optional output path (.gb/.gbk/.dna/.pmdna) to save annotated plasmid." }
                }
            }
        }),
        json!({
            "name": "plasmid_convert",
            "cli": "plasmid convert",
            "description": "Convert plasmid records bidirectionally between GenBank (.gb/.gbk), primerMAN native plasmid JSON (.dna/.pmdna), FASTA (.fasta), or standalone vector SVG maps (circular/linear).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Input plasmid path (.gb/.gbk/.dna/.pmdna/.fasta)." },
                    "out": { "type": "string", "description": "Output path (format inferred from extension or overridden by --to)." },
                    "to": { "type": "string", "enum": ["gb", "dna", "fasta", "svg_circular", "svg_linear"], "description": "Explicit target format." }
                },
                "required": ["file"]
            }
        }),
        json!({
            "name": "clone_digest_gel",
            "cli": "clone digest-gel",
            "description": "Simulate single or multi-enzyme restriction digestion (circular or linear) with exact overhang/fragment calculation, agarose gel relative migration (Ferguson-inspired), DNA ladder comparison, and optional dark-UV SVG gel image export.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Input plasmid/DNA file (.gb/.dna/.fasta)." },
                    "seq": { "type": "string", "description": "Inline DNA sequence (alternative to file)." },
                    "enzymes": { "type": "array", "items": { "type": "string" }, "description": "Restriction enzyme names (e.g. [\"EcoRI\", \"BamHI\"]). Also accepts comma-separated string via CLI flag." },
                    "circular": { "type": "boolean", "default": true },
                    "agarose_pct": { "type": "number", "default": 1.0, "description": "Agarose gel percentage (0.5 - 3.0%)." },
                    "ladder": { "type": "string", "enum": ["1kb_plus", "1kb", "100bp"], "default": "1kb_plus" },
                    "svg_out": { "type": "string", "description": "Optional path to save simulated dark-UV agarose gel SVG." }
                },
                "required": ["enzymes"]
            }
        }),
        json!({
            "name": "clone_ligate",
            "cli": "clone ligate",
            "description": "Simulate sticky-end, blunt-end, and isocaudomer DNA ligation between digested vector and insert (either from enzyme names or pre-digested sequences), evaluating directional vs non-directional orientations and self-ligation risk.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "vector_file": { "type": "string", "description": "Path to vector plasmid (.gb/.dna/.fasta)." },
                    "vector_seq": { "type": "string", "description": "Inline vector DNA sequence." },
                    "vector_enzymes": { "type": "array", "items": { "type": "string" }, "description": "Enzymes used to digest the vector." },
                    "insert_file": { "type": "string", "description": "Path to insert DNA/plasmid (.gb/.dna/.fasta)." },
                    "insert_seq": { "type": "string", "description": "Inline insert DNA sequence." },
                    "insert_enzymes": { "type": "array", "items": { "type": "string" }, "description": "Enzymes used to digest the insert (defaults to vector_enzymes)." },
                    "product_name": { "type": "string", "default": "Recombinant_Ligation" },
                    "out": { "type": "string", "description": "Optional path (.gb/.dna) to write the top recombinant plasmid." }
                }
            }
        }),
        json!({
            "name": "clone_golden_gate",
            "cli": "clone golden-gate",
            "description": "Type IIS Golden Gate assembly (BsaI, BsmBI, Esp3I, BbsI, BpiI, SapI, LguI, PaqCI, AarI): either simulate cleavage & scarless overhang-guided multi-part assembly (mode=simulate) or auto-design flanking Type IIS primers with canonical overhangs (mode=design_primers).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "enzyme": { "type": "string", "default": "BsaI", "description": "Type IIS enzyme name (BsaI, BsmBI, Esp3I, BbsI, BpiI, SapI, LguI, PaqCI, AarI)." },
                    "mode": { "type": "string", "enum": ["design_primers", "simulate"], "default": "design_primers" },
                    "parts": {
                        "type": "array",
                        "description": "Ordered DNA parts: [{\"name\": \"Backbone\", \"sequence\": \"...\", \"is_backbone\": true}, ...]",
                        "items": {
                            "type": "object",
                            "properties": {
                                "name": { "type": "string" },
                                "sequence": { "type": "string" },
                                "file": { "type": "string" },
                                "is_backbone": { "type": "boolean" }
                            }
                        }
                    },
                    "overhangs": { "type": "array", "items": { "type": "string" }, "description": "Optional custom junction overhangs (length matches enzyme overhang, e.g. 4 bp for BsaI)." },
                    "target_tm_c": { "type": "number", "default": 60.0 },
                    "product_name": { "type": "string", "default": "GoldenGate_Construct" },
                    "out": { "type": "string", "description": "Optional output path (.gb/.dna) for assembled plasmid." }
                },
                "required": ["parts"]
            }
        }),
        json!({
            "name": "clone_gibson",
            "cli": "clone gibson",
            "description": "Gibson Assembly workflow: auto-design overlap PCR primers with junction Tm and Zuker MFE hairpin checks (mode=design_primers), or directly assemble fragments carrying terminal homologies (mode=direct_overlaps).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "mode": { "type": "string", "enum": ["design_primers", "direct_overlaps"], "default": "design_primers" },
                    "fragments": {
                        "type": "array",
                        "description": "Ordered fragments: [{\"name\": \"Vector\", \"sequence\": \"...\"}, {\"name\": \"Insert\", \"sequence\": \"...\"}]",
                        "items": {
                            "type": "object",
                            "properties": {
                                "name": { "type": "string" },
                                "sequence": { "type": "string" },
                                "file": { "type": "string" }
                            }
                        }
                    },
                    "overlap_bp": { "type": "integer", "default": 24, "description": "Target overlap length in bp (15-60)." },
                    "target_tm_c": { "type": "number", "default": 60.0 },
                    "circular": { "type": "boolean", "default": true },
                    "product_name": { "type": "string", "default": "Gibson_Construct" },
                    "out": { "type": "string", "description": "Optional output path (.gb/.dna) for assembled plasmid." }
                },
                "required": ["fragments"]
            }
        }),
        json!({
            "name": "clone_gateway",
            "cli": "clone gateway",
            "description": "Gateway recombination cloning: design attB1/attB2 PCR primers (mode=design_primers), simulate BP reaction (attB x pDONR -> attL Entry clone, mode=bp), or simulate LR reaction (attL Entry x pDEST -> attB Expression clone, mode=lr).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "mode": { "type": "string", "enum": ["design_primers", "bp", "lr"], "default": "bp" },
                    "insert_seq": { "type": "string", "description": "CDS/ORF or attB-flanked insert sequence (or use --insert-file)." },
                    "insert_file": { "type": "string" },
                    "donor_seq": { "type": "string", "description": "pDONR vector sequence (optional; uses built-in demo pDONR if omitted in bp mode)." },
                    "donor_file": { "type": "string" },
                    "entry_seq": { "type": "string", "description": "Entry clone sequence with attL1/attL2 (for lr mode)." },
                    "entry_file": { "type": "string" },
                    "dest_seq": { "type": "string", "description": "pDEST expression vector with attR1/attR2 (optional; uses built-in demo pDEST if omitted in lr mode)." },
                    "dest_file": { "type": "string" },
                    "add_kozak": { "type": "boolean", "default": true },
                    "keep_stop": { "type": "boolean", "default": false },
                    "target_tm_c": { "type": "number", "default": 60.0 },
                    "product_name": { "type": "string", "default": "Gateway_Clone" },
                    "out": { "type": "string", "description": "Optional output path (.gb/.dna) for recombinant clone." }
                }
            }
        }),
        json!({
            "name": "ko_design",
            "cli": "ko design",
            "description": "Design Split-Marker gene knockout primers (1F-8R) using built-in FgBase PH-1 YL 1.0 or custom FASTA/GFF3 genome files, with optional CSV/XLSX/SVG export.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "gene": { "type": "string", "description": "Gene or transcript identifier (e.g. FG2G33560)." },
                    "marker": { "type": "string", "default": "HTK", "description": "Selection marker cassette name (e.g. HTK, G418, or a custom marker ID)." },
                    "cassette_seq": { "type": "string", "description": "Optional full 5'->3' insertion cassette DNA/FASTA sequence to automatically derive 2R/3F fusion tails." },
                    "overlap_len": { "type": "integer", "default": 26, "description": "Fusion tail overlap length (15-40 nt) when deriving tails from cassette_seq." },
                    "tail_2r": { "type": "string", "description": "Optional explicit 2R 5' fusion tail sequence (used with tail_3f when cassette_seq is omitted)." },
                    "tail_3f": { "type": "string", "description": "Optional explicit 3F 5' fusion tail sequence (used with tail_2r when cassette_seq is omitted)." },
                    "insert_len": { "type": "integer", "description": "Optional explicit insertion cassette length in bp for KO amplicon size estimation." },
                    "backend": { "type": "string", "enum": ["primerman", "santalucia"], "default": "primerman", "description": "Thermodynamic engine backend." },
                    "genome_fa": { "type": "string", "description": "Optional custom genome FASTA/FASTA.gz path." },
                    "genome_ann": { "type": "string", "description": "Optional custom GFF3/GTF annotation path." },
                    "ignore_tx": { "type": "array", "items": { "type": "string" }, "description": "Optional adjacent transcript IDs to ignore." },
                    "csv_out": { "type": "string", "description": "Optional CSV output path." },
                    "xlsx_out": { "type": "string", "description": "Optional Excel (.xlsx) output path." },
                    "svg_out": { "type": "string", "description": "Optional SVG schematic output path." },
                    "md_out": { "type": "string", "description": "Optional interactive clickable primer-feature map Markdown (.md) output path." },
                    "include_md": { "type": "boolean", "default": false, "description": "Include rendered interactive Markdown in `interactive_md` (automatic with `--format md`)." }
                },
                "required": ["gene"]
            }
        }),
        json!({
            "name": "mut_design",
            "cli": "mut design",
            "description": "Design overlap-extension point mutation primers (Mut-F/Mut-R) from a genome gene/transcript or raw CDS sequence. Supports nucleotide SNPs (125C>G, 125G) and direct amino acid substitutions (p.Ala42Lys, A42K, Q50*, aa42>K, p.Ala42Lys(AAG)), returning exact primer-to-codon alignments.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "muts": { "type": "string", "description": "Comma-separated nucleotide or amino acid mutations (e.g. '125C>G', 'p.Ala42Lys', 'aa42>K', 'D20*')." },
                    "gene": { "type": "string", "description": "Gene or transcript ID (uses built-in or custom genome)." },
                    "tx": { "type": "string", "description": "Optional transcript isoform ID." },
                    "cds": { "type": "string", "description": "Raw CDS/FASTA sequence (alternative to gene)." },
                    "cds_file": { "type": "string", "description": "Path to file containing CDS sequence." },
                    "name": { "type": "string", "default": "CustomCDS", "description": "Gene label when using --cds." },
                    "backend": { "type": "string", "enum": ["primerman", "santalucia"], "default": "primerman" },
                    "genome_fa": { "type": "string" },
                    "genome_ann": { "type": "string" },
                    "csv_out": { "type": "string" },
                    "xlsx_out": { "type": "string" },
                    "md_out": { "type": "string", "description": "Optional interactive clickable primer-feature map Markdown (.md) output path." },
                    "include_md": { "type": "boolean", "default": false, "description": "Include rendered interactive Markdown in `interactive_md` (automatic with `--format md`)." }
                },
                "required": ["muts"]
            }
        }),
        json!({
            "name": "mut_preview_cds",
            "cli": "mut preview-cds",
            "description": "Load transcript CDS & translated protein preview for a gene/transcript ID, optionally inspecting a specific 1-based codon and recommending the minimal-mismatch synonymous codon for a target amino acid.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "gene": { "type": "string", "description": "Gene or transcript ID (e.g. FG2G33560)." },
                    "tx": { "type": "string" },
                    "genome_fa": { "type": "string" },
                    "genome_ann": { "type": "string" },
                    "codon_pos": { "type": "integer", "minimum": 1, "description": "Optional 1-based amino acid/codon position to inspect." },
                    "target_aa": { "type": "string", "description": "Optional target amino acid (1-letter, 3-letter, or '*') to find optimal codon." }
                },
                "required": ["gene"]
            }
        }),
        json!({
            "name": "plasmid_dual_insert",
            "cli": "plasmid dual-insert",
            "description": "Insert (or replace the arc between) two restriction cut sites on a circular or linear plasmid, update the recombinant plasmid map & remapped features, and design the junction homology-arm insert primer pair (Insert-F / Insert-R).",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Vector plasmid file (.gb/.gbk/.dna/.pmdna/.fasta)." },
                    "seq": { "type": "string", "description": "Inline vector DNA sequence." },
                    "name": { "type": "string", "default": "Vector" },
                    "circular": { "type": "boolean", "default": true },
                    "site1_enzyme": { "type": "string", "description": "First restriction enzyme name (e.g. EcoRI)." },
                    "site2_enzyme": { "type": "string", "description": "Second restriction enzyme name (e.g. HindIII)." },
                    "site1_pos": { "type": "integer", "minimum": 1, "description": "Optional explicit 1-based cut coordinate for site 1." },
                    "site2_pos": { "type": "integer", "minimum": 1, "description": "Optional explicit 1-based cut coordinate for site 2." },
                    "insert_seq": { "type": "string", "description": "Inline DNA insert sequence (>=20 bp)." },
                    "insert_file": { "type": "string", "description": "Path to DNA insert file." },
                    "insert_name": { "type": "string", "default": "Insert_GOI" },
                    "replace_shorter": { "type": "boolean", "default": true },
                    "insert_revcomp": { "type": "boolean", "default": false },
                    "homology_arm_bp": { "type": "integer", "default": 20 },
                    "target_tm_c": { "type": "number", "default": 60.0 },
                    "out": { "type": "string", "description": "Optional output path (.gb/.dna) for recombinant plasmid." },
                    "svg_out": { "type": "string", "description": "Optional output path for recombinant plasmid SVG map." }
                }
            }
        }),
        json!({
            "name": "plasmid_pull_to_whiteboard",
            "cli": "plasmid pull-whiteboard",
            "description": "Pull a DNA region (by start/end coordinates, annotated feature name, or dual restriction enzyme interval) from a plasmid directly into a .md whiteboard canvas (Sequence card) or freeform Markdown note.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Vector plasmid file (.gb/.gbk/.dna/.pmdna/.fasta)." },
                    "seq": { "type": "string", "description": "Inline vector DNA sequence." },
                    "name": { "type": "string", "default": "Plasmid" },
                    "circular": { "type": "boolean", "default": true },
                    "whiteboard_file": { "type": "string", "description": "Target .md whiteboard or note path." },
                    "start": { "type": "integer", "minimum": 1, "description": "1-based start coordinate (circular wrap supported)." },
                    "end": { "type": "integer", "minimum": 1, "description": "1-based end coordinate." },
                    "feature_name": { "type": "string", "description": "Extract exact sequence of an annotated feature by name." },
                    "site1_enzyme": { "type": "string", "description": "First enzyme for dual-cut interval extraction." },
                    "site2_enzyme": { "type": "string", "description": "Second enzyme for dual-cut interval extraction." },
                    "revcomp": { "type": "boolean", "default": false },
                    "card_title": { "type": "string" },
                    "to_md_note": { "type": "boolean", "default": false, "description": "Append as ```dna block in freeform Markdown note instead of card canvas." }
                },
                "required": ["whiteboard_file"]
            }
        }),
        json!({
            "name": "whiteboard_search",
            "cli": "whiteboard search",
            "description": "Search a DNA subsequence / IUPAC motif across all cards in a .md whiteboard canvas or all DNA blocks in a freeform Markdown note, with optional mismatch tolerance and reverse-complement matching.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Path to .md whiteboard or Markdown note." },
                    "query": { "type": "string", "description": "DNA / primer / IUPAC query motif." },
                    "max_mismatches": { "type": "integer", "default": 0, "minimum": 0, "maximum": 5 },
                    "search_rc": { "type": "boolean", "default": true }
                },
                "required": ["file", "query"]
            }
        }),
        json!({
            "name": "db_export_whiteboard",
            "cli": "db export-whiteboard",
            "description": "Export selected or all primers from the primer database into a .md whiteboard canvas as deduplicated Primer cards with strand, GC%, Tm, and notes.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "file": { "type": "string", "description": "Target .md whiteboard file path (created if missing)." },
                    "db_file": { "type": "string", "description": "Optional custom primer database JSON path." },
                    "set": { "type": "string", "description": "Optional database set name." },
                    "names": { "type": "array", "items": { "type": "string" }, "description": "Optional subset of primer names to export." }
                },
                "required": ["file"]
            }
        }),
        json!({
            "name": "genome_extract",
            "cli": "genome extract",
            "description": "Extract a genomic DNA interval from built-in PH-1 or custom FASTA/FASTA.gz (+ optional GFF3/GTF annotation), by chromosome coordinates or gene ID, with optional upstream/downstream flanks and reverse complement.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "chrom": { "type": "string", "description": "Chromosome/contig ID (optional if gene is given)." },
                    "gene": { "type": "string", "description": "Gene/transcript ID to resolve coordinates from annotation." },
                    "start": { "type": "integer", "minimum": 1 },
                    "end": { "type": "integer", "minimum": 1 },
                    "flank_up": { "type": "integer", "default": 0 },
                    "flank_down": { "type": "integer", "default": 0 },
                    "revcomp": { "type": "boolean", "default": false },
                    "fasta": { "type": "string", "description": "Optional custom FASTA/FASTA.gz path." },
                    "ann": { "type": "string", "description": "Optional custom GFF3/GTF path." },
                    "md_out": { "type": "string", "description": "Optional interactive Markdown (.md) output path." },
                    "include_md": { "type": "boolean", "default": false, "description": "Include rendered interactive Markdown in `interactive_md` (automatic with `--format md`)." }
                }
            }
        }),
        json!({
            "name": "trace_align",
            "cli": "trace align",
            "description": "Align a Sanger .ab1 chromatogram trace against a reference DNA sequence (auto forward/reverse-complement orientation with peak reversal), returning identity %, SNPs/indels, amino acid changes, and heterozygous double-peak calls.",
            "input_schema": {
                "type": "object",
                "properties": {
                    "ab1_file": { "type": "string", "description": "Path to .ab1 / .abi chromatogram file." },
                    "ref_seq": { "type": "string", "description": "Inline reference DNA sequence." },
                    "ref_file": { "type": "string", "description": "Path to reference sequence file (FASTA/GenBank/text)." },
                    "het_ratio": { "type": "number", "default": 0.35, "description": "Secondary/primary peak ratio threshold for heterozygous double-peak detection." },
                    "frame": { "type": "integer", "enum": [1, 2, 3], "description": "Optional coding reading frame (+1/+2/+3) for amino acid change annotation." }
                },
                "required": ["ab1_file"]
            }
        }),
    ]
}

/// Convert the tool catalog into OpenAI / compatible Chat Completions `tools` array format.
pub fn openai_tools_schema() -> Value {
    let tools: Vec<Value> = tool_catalog()
        .into_iter()
        .map(|t| {
            json!({
                "type": "function",
                "function": {
                    "name": t["name"],
                    "description": t["description"],
                    "parameters": t["input_schema"]
                }
            })
        })
        .collect();
    Value::Array(tools)
}

/// Convert the tool catalog into Model Context Protocol (MCP) `tools/list` items (`inputSchema`).
pub fn mcp_tools_list() -> Vec<Value> {
    tool_catalog()
        .into_iter()
        .map(|t| {
            json!({
                "name": t["name"],
                "description": t["description"],
                "inputSchema": t["input_schema"]
            })
        })
        .collect()
}
