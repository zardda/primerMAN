# primerMAN

Open-source Rust + `egui`/`eframe` desktop suite for primer design, Split-Marker gene knockout, overlap-extension point mutation, plasmid mapping, molecular cloning, genome browsing, Sanger chromatogram alignment, and Markdown whiteboard note-taking — paired with the zero-dependency **`primerman-cli` / MCP** automation server (45 AI-callable tools).

**[Live Documentation Site](https://zardda.github.io/primerMAN/)** · **[Document Reader](https://zardda.github.io/primerMAN/#doc/README.md)** · **[Menu Bar Reference](https://zardda.github.io/primerMAN/#doc/MENU_BAR.md)** · **[Releases](https://github.com/zardda/primerMAN/releases)**

## Documentation (Organized by Menu Bar)

Feature guides are organized to follow the **Top Menu Bar** and **Workspace Ribbon**. Start at the **[Documentation Hub](docs/README.md)** or jump directly to a guide:

| Guide | Covered Menus / Tabs |
| :--- | :--- |
| **[docs/README.md](docs/README.md)** | Documentation index, menu bar overview, workspace tab map, and keyboard shortcuts |
| **[docs/MENU_BAR.md](docs/MENU_BAR.md)** | **Top Menu Bar**: `File` · `View` · `Function` · `Translate` · `Report` · `Graph` · `Window` · `Help` · Language & Theme toggles |
| **[docs/PRIMER_AND_SEQUENCE.md](docs/PRIMER_AND_SEQUENCE.md)** | `Sequence Manager` · `Primer Design` · `Primer` · `Multiplex` · `Database` |
| **[docs/KO_AND_MUTATION.md](docs/KO_AND_MUTATION.md)** | `Knockout (1F-8R)` · `Point Mutation` |
| **[docs/GENOME_AND_ANALYSIS.md](docs/GENOME_AND_ANALYSIS.md)** | `Genome Browser` · `Trace Align` · `Enzyme` · `Motif` · `Align` |
| **[docs/PLASMID_CLONING_WHITEBOARD.md](docs/PLASMID_CLONING_WHITEBOARD.md)** | `Plasmid Map` · `Cloning` · `Whiteboard (.md)` |
| **[docs/AI_CLI_GUIDE.md](docs/AI_CLI_GUIDE.md)** | **`primerman-cli`** & built-in MCP JSON-RPC 2.0 server (**45** AI-callable tools) |
| **[docs/THERMODYNAMICS_AND_DATA.md](docs/THERMODYNAMICS_AND_DATA.md)** | Thermodynamic formulas, rating weights, and embedded reference datasets (`assets/`, `data/`) |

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

- **Windows local self-extracting installer (`iexpress.exe`)**:
  ```powershell
  .\packaging\windows\build_local_installer.ps1
  # Produces: dist\primerMAN-0.4.6-windows-x64-setup.exe
  ```
  Installs both `primerMAN.exe` and `primerman-cli.exe` to `%LOCALAPPDATA%\Programs\primerMAN`, creates Start Menu and Desktop shortcuts, and registers an entry in Windows Installed Apps / Uninstall.
- **Windows CI installer (Inno Setup) & CLI archive**: `packaging/windows/primerMAN.iss` (built automatically by `.github/workflows/release.yml`, producing `primerMAN-0.4.6-windows-x64-setup.exe` and `primerman-cli-0.4.6-windows-x64.zip`).
- **macOS Universal `.dmg` installer & CLI archive**: `packaging/macos/Info.plist` and `packaging/macos/build_dmg.sh` (built automatically by `.github/workflows/release.yml`, producing `primerMAN-0.4.6-macos-universal.dmg` bundling both `primerMAN` and `primerman-cli`, plus `primerman-cli-0.4.6-macos-universal.tar.gz`).

User preferences and primer databases are stored in:
- **Windows**: `%APPDATA%\primerMAN\`
- **macOS**: `~/Library/Application Support/primerMAN/`
- **Linux**: `$XDG_CONFIG_HOME/primerMAN/` (or `~/.config/primerMAN/`)

## AI-Assisted Development

The extended modules for the bidirectional Markdown whiteboard/freeform note and interactive primer-feature maps (`src/model/whiteboard.rs`, `src/model/md_note.rs`, `src/model/primer_map.rs`, `src/ui/whiteboard_ui.rs`), zero-dependency AI-agent CLI & MCP server (`src/cli/`, `src/bin/primerman_cli.rs`, `docs/AI_CLI_GUIDE.md`), plasmid map & auto-annotation (`src/model/plasmid.rs`, `src/bio/plasmid_io.rs`, `src/bio/auto_annotate.rs`, `src/ui/plasmid_ui.rs`), molecular cloning suite (`src/bio/cloning.rs`, `src/ui/cloning_ui.rs`), and resizable connected node workspaces for knockout & point mutation (`src/ui/ko_ui/`, `src/ko/engine.rs`, `src/ko/mut_primer.rs`) were co-designed and implemented in clean-room pure Rust with the assistance of **Google Gemini (Co-Scientist Workbench AI)** with zero additional third-party crate dependencies.

## Citation

If you use **primerMAN** in your research, analysis, or publications, please cite this repository:

> zardda. (2026). *primerMAN: Open-Source Rust + egui Molecular Biology Primer Design and Sequence Analysis Suite*. GitHub. <https://github.com/zardda/primerMAN>

```bibtex
@software{primerman,
  author  = {zardda},
  title   = {primerMAN: Open-Source Rust + egui Molecular Biology Primer Design and Sequence Analysis Suite},
  year    = {2026},
  url     = {https://github.com/zardda/primerMAN}
}
```

When using the bundled *Fusarium graminearum* PH-1 dataset (`data/`), please also cite **NWAFU FgBase `YL 1.0`** (Lu et al., 2022, <http://fgbase.wheatscab.com/>). For Split-Marker gene knockout primer designs, please additionally cite Goswami (2012) and [`HaidonKing/fg-knockout-primer-designer`](https://github.com/HaidonKing/fg-knockout-primer-designer).

## License, Third-Party Notices & Data Exclusions

- **Software License**: `primerMAN` source code is licensed under the [MIT License](LICENSE) (`Copyright (c) 2026 zardda`).
- **Upstream MIT Code**: `src/ko/`, `src/ui/ko_ui/`, and `config.json.example` include pure-Rust ports/adaptations derived from [`HaidonKing/fg-knockout-primer-designer`](https://github.com/HaidonKing/fg-knockout-primer-designer) (`Copyright (c) 2026 HaidonKing`, MIT License; full notice reproduced in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and [THIRD_PARTY_LICENSES.txt](THIRD_PARTY_LICENSES.txt)). No GPL C code (`libprimer3`) is included or linked.
- **Rust Dependencies & Embedded Fonts**: Verbatim copyright notices and full license texts for all statically linked crates in `Cargo.lock` and embedded default fonts (`epaint_default_fonts`: Ubuntu Font License 1.0, SIL OFL-1.1, Hack/Bitstream Vera, emoji-icon-font MIT) are bundled in [THIRD_PARTY_LICENSES.txt](THIRD_PARTY_LICENSES.txt) and summarized in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
- **Third-Party Data Exclusion (`data/`)**: The bundled *Fusarium graminearum* PH-1 files (`data/genome.fa.gz`, `data/ann.gff3.gz`, **NWAFU FgBase `YL 1.0`**, Lu et al., 2022, <http://fgbase.wheatscab.com/>) are **NOT** public-domain and are **NOT** covered by this MIT License. See [`data/README.md`](data/README.md) for citation and redistribution terms.
- **Notice & Takedown**: If any rightsholder believes that any portion of this repository, software, or bundled dataset infringes their copyright, trademark, database rights, or other intellectual property rights, please open a [GitHub Issue](https://github.com/zardda/primerMAN/issues) and the relevant material will be promptly attributed, modified, or removed upon verification.
