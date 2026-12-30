use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

fn main() {
    println!("cargo:rerun-if-changed=assets/icon.ico");
    println!("cargo:rerun-if-changed=build.rs");

    let target_os = env::var("CARGO_CFG_TARGET_OS").unwrap_or_default();
    if target_os != "windows" {
        return;
    }

    let manifest_dir = match env::var("CARGO_MANIFEST_DIR") {
        Ok(d) => PathBuf::from(d),
        Err(_) => return,
    };
    let icon_path = manifest_dir.join("assets").join("icon.ico");
    if !icon_path.exists() {
        println!("cargo:warning=assets/icon.ico not found; skipping Windows executable icon");
        return;
    }

    let out_dir = match env::var("OUT_DIR") {
        Ok(d) => PathBuf::from(d),
        Err(_) => return,
    };
    let rc_path = out_dir.join("primerman.rc");
    let icon_rc_str = icon_path.to_string_lossy().replace('\\', "/");
    let rc_content = format!("1 ICON \"{}\"\n", icon_rc_str);
    if let Err(e) = fs::write(&rc_path, rc_content) {
        println!("cargo:warning=Failed to write primerman.rc: {}", e);
        return;
    }

    let target_env = env::var("CARGO_CFG_TARGET_ENV").unwrap_or_default();
    if target_env == "gnu" {
        let obj_path = out_dir.join("primerman_res.o");
        let candidates = ["windres", "x86_64-w64-mingw32-windres"];
        let mut compiled = false;
        for tool in candidates {
            if let Ok(status) = Command::new(tool)
                .arg(&rc_path)
                .arg("-O")
                .arg("coff")
                .arg("-o")
                .arg(&obj_path)
                .status()
            {
                if status.success() {
                    println!("cargo:rustc-link-arg-bin=primerMAN={}", obj_path.display());
                    compiled = true;
                    break;
                }
            }
        }
        if !compiled {
            println!("cargo:warning=windres not available; skipping Windows executable icon");
        }
    } else if target_env == "msvc" {
        let res_path = out_dir.join("primerman.res");
        let rc_exe = find_msvc_rc_exe();
        if let Some(rc_bin) = rc_exe {
            if let Ok(status) = Command::new(rc_bin)
                .arg("/nologo")
                .arg(format!("/fo{}", res_path.display()))
                .arg(&rc_path)
                .status()
            {
                if status.success() {
                    println!("cargo:rustc-link-arg-bin=primerMAN={}", res_path.display());
                } else {
                    println!("cargo:warning=rc.exe failed; skipping Windows executable icon");
                }
            }
        } else {
            println!("cargo:warning=rc.exe not found; skipping Windows executable icon");
        }
    }
}

fn find_msvc_rc_exe() -> Option<PathBuf> {
    if let Ok(status) = Command::new("rc.exe").arg("/?").output() {
        if status.status.success() || !status.stdout.is_empty() || !status.stderr.is_empty() {
            return Some(PathBuf::from("rc.exe"));
        }
    }
    let kits_bin = Path::new(r"C:\Program Files (x86)\Windows Kits\10\bin");
    let entries = fs::read_dir(kits_bin).ok()?;
    let mut versions: Vec<PathBuf> = entries
        .flatten()
        .map(|e| e.path().join("x64").join("rc.exe"))
        .filter(|p| p.is_file())
        .collect();
    versions.sort();
    versions.pop()
}
