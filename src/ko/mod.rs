pub mod config;
pub mod engine;
pub mod export;
pub mod genome;
pub mod mut_primer;
pub mod registry;
pub mod report;
pub mod schematic;
pub mod svg_render;
pub mod thermo;

use std::path::PathBuf;

/// Locate the application root directory containing `data/genome.fa.gz` and `data/ann.gff3.gz`.
/// Handles installed Windows layout, macOS `.app` bundle (`Contents/Resources/data`),
/// and running from `target/{debug,release}` inside a source checkout.
pub fn discover_app_dir() -> PathBuf {
    let exe_dir = std::env::current_exe()
        .ok()
        .and_then(|p| p.parent().map(|d| d.to_path_buf()));

    if let Some(dir) = &exe_dir {
        if dir.join("data").join("genome.fa.gz").exists() {
            return dir.clone();
        }
        let mac_res = dir.join("..").join("Resources");
        if mac_res.join("data").join("genome.fa.gz").exists() {
            return mac_res;
        }
    }

    if let Ok(cwd) = std::env::current_dir() {
        if cwd.join("data").join("genome.fa.gz").exists() {
            return cwd;
        }
    }

    if let Some(dir) = &exe_dir {
        if let Some(repo) = dir.parent().and_then(|p| p.parent()) {
            if repo.join("data").join("genome.fa.gz").exists() {
                return repo.to_path_buf();
            }
        }
        return dir.clone();
    }

    std::env::current_dir().unwrap_or_else(|_| PathBuf::from("."))
}
