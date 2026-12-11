//! `nr-run`: run, check and convert numerical-relativity run files.
//!
//! ```text
//! nr-run run [--out DIR] FILE...     run each file (nonlinear and/or linear code); resumable:
//!                                    finished runs are skipped, interrupted ones continue
//!                                    from their checkpoint (DIR/checkpoints/)
//! nr-run check FILE...               parse every file and report its grid;
//!                                    exits non-zero on any problem
//! ```
//!
//! It reads no run files of its own yet.
use std::path::{Path, PathBuf};
use std::process::ExitCode;

fn usage() -> ExitCode {
    eprintln!("usage: nr-run run [--out DIR] FILE... | nr-run check FILE... | nr-run convert FILE...");
    ExitCode::from(2)
}

fn read(path: &Path) -> Result<(), String> {
    std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Err(format!("{}: not a run file this program reads", path.display()))
}

fn name_of(path: &Path) -> String {
    path.file_stem().and_then(|s| s.to_str()).unwrap_or("run").to_string()
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(cmd) = args.first() else { return usage() };
    let mut out = PathBuf::from("results");
    let mut files = Vec::new();
    let mut it = args[1..].iter();
    while let Some(a) = it.next() {
        if a == "--out" {
            match it.next() {
                Some(d) => out = PathBuf::from(d),
                None => return usage(),
            }
        } else {
            files.push(PathBuf::from(a));
        }
    }
    if files.is_empty() {
        return usage();
    }
    // parse everything first: a bad file is found before hours of computing (review C5)
    let mut bad = Vec::new();
    for f in &files {
        match read(f) {
            Ok(()) => {}
            Err(e) => bad.push(e),
        }
    }
    for e in &bad {
        eprintln!("{e}");
    }
    match cmd.as_str() {
        "check" => {
            if bad.is_empty() { ExitCode::SUCCESS } else { ExitCode::FAILURE }
        }
        "convert" => {
            if bad.is_empty() { ExitCode::SUCCESS } else { ExitCode::FAILURE }
        }
        "run" => {
            if !bad.is_empty() {
                eprintln!("nothing run: fix the files above first");
                return ExitCode::FAILURE;
            }
            let failed: Vec<String> = Vec::new();
            if failed.is_empty() {
                ExitCode::SUCCESS
            } else {
                println!("== failed: {}", failed.join(", "));
                ExitCode::FAILURE
            }
        }
        _ => usage(),
    }
}
