//! The golden strings of checkpoint identity version 1 (0.10 step 1, C1.2; design `design_0.10_step1.md`, section 7,
//! test 4): for every format-2 run file under `benchmarks/runs` and `research/*/runs` and `verification/*/runs`, the frozen printers of
//! `checkpoint::identity_v1` give the strings 0.9 wrote into checkpoints, the run file's `Debug` form with the device
//! "cpu" and with "gpu" (both accepted on resume). Recorded at 0.9.2 + keep_density (main dd3e5ca) as SHA-256 per file in
//! `golden/identity_v1.txt`, from the types' `Debug` itself, so the record does not depend on the printers.
//!
//! A new or changed run file has no recorded string (it has no 0.9 checkpoints to resume): `ROEMER_GOLDEN_RECORD=1`
//! records the printers' own output. Since cleanup B6 the types' `Debug` is no longer the 0.9 form, so recording no
//! longer reads it; the recorded strings of the existing files must come out unchanged.

use numerical_relativity::run::checkpoint::identity_v1;
use numerical_relativity::run::checkpoint::sha256::{hex, sha256};
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("..")
}

fn run_files() -> Vec<PathBuf> {
    fn walk(d: &Path, out: &mut Vec<PathBuf>) {
        let Ok(rd) = std::fs::read_dir(d) else { return };
        for e in rd.flatten() {
            let p = e.path();
            if p.is_dir() {
                walk(&p, out);
            } else if p.extension().is_some_and(|x| x == "toml") {
                out.push(p);
            }
        }
    }
    let mut files = Vec::new();
    walk(&root().join("benchmarks/runs"), &mut files);
    for top in ["research", "verification"] {
        for s in std::fs::read_dir(root().join(top)).unwrap().flatten() {
            walk(&s.path().join("runs"), &mut files);
        }
    }
    // (generalized harmonic and scalar–Gauss–Bonnet run files have identities of their own, the run file's text)
    files.retain(|f| {
        let t = std::fs::read_to_string(f).unwrap();
        numerical_relativity::run::runfile::is_run_file(&t) && !numerical_relativity::spacetime::gh::runfile::is_gh(&t) && !numerical_relativity::spacetime::sgb::runfile::is_sgb(&t)
    });
    // a run file whose external data (the frontier reproduction's table, outside the repository) are missing can't be
    // parsed here, nor did it exist at 0.9: skipped with a note, as identity_v2_golden does
    files.retain(|f| match numerical_relativity::run::runfile::parse(&std::fs::read_to_string(f).unwrap()) {
        Err(e) if e.contains("No such file or directory") => {
            println!("{}: skipped, its data are not in the repository ({e})", f.display());
            false
        }
        // its start belongs to a program of its own (gpu/examples/stationary_trumpet.rs), so `roemer` keeps no identity of it
        Err(e) if e.contains("kind = \"stationary_trumpet\": not a kind") => {
            println!("{}: skipped, read by a program of its own ({e})", f.display());
            false
        }
        _ => true,
    });
    files.sort();
    files
}

fn record_path() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden/identity_v1.txt")
}

fn rel(f: &Path) -> String {
    f.strip_prefix(root()).unwrap().display().to_string()
}

#[test]
fn identity_v1_equals_the_0_9_strings_for_every_run_file() {
    let files = run_files();
    assert!(files.len() >= 40, "only {} run files found", files.len());
    let recording = std::env::var("ROEMER_GOLDEN_RECORD").is_ok_and(|v| v == "1");
    if recording {
        let mut out = String::from("# checkpoint identity v1: SHA-256 of the 0.9 strings (Debug form, device cpu, device gpu) per run file; solver/tests/identity_v1_golden.rs\n");
        for f in &files {
            let rf = numerical_relativity::run::runfile::parse(&std::fs::read_to_string(f).unwrap()).unwrap_or_else(|e| panic!("{}: {e}", f.display()));
            let [cpu, gpu] = identity_v1::forms(&rf);
            out += &format!("{} {} {}\n", rel(f), hex(&sha256(cpu.as_bytes())), hex(&sha256(gpu.as_bytes())));
        }
        std::fs::write(record_path(), out).unwrap();
    }
    let recorded = std::fs::read_to_string(record_path()).unwrap();
    let table: Vec<(&str, &str, &str)> = recorded
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let v: Vec<&str> = l.split(' ').collect();
            (v[0], v[1], v[2])
        })
        .collect();
    let (mut checked, mut missing, mut changed) = (0, Vec::new(), Vec::new());
    for f in &files {
        let name = rel(f);
        let rf = numerical_relativity::run::runfile::parse(&std::fs::read_to_string(f).unwrap()).unwrap_or_else(|e| panic!("{name}: {e}"));
        let [cpu, gpu] = identity_v1::forms(&rf);
        match table.iter().find(|(n, _, _)| *n == name) {
            None => missing.push(name),
            Some((_, c, g)) => {
                if hex(&sha256(cpu.as_bytes())) != *c || hex(&sha256(gpu.as_bytes())) != *g {
                    changed.push(format!("{name}: {cpu}"));
                }
                checked += 1;
            }
        }
    }
    println!("identity v1: {checked} run files give their 0.9 strings; {} without a record", missing.len());
    assert!(changed.is_empty(), "identity v1 differs from the 0.9 string:\n{}", changed.join("\n"));
    assert!(missing.is_empty(), "run files without a recorded 0.9 identity (record with ROEMER_GOLDEN_RECORD=1 while the types' Debug is that of 0.9):\n{}", missing.join("\n"));
    // every recorded file still exists (a renamed file would otherwise drop out unseen)
    for (n, _, _) in &table {
        assert!(root().join(n).exists(), "{n} is recorded but no longer exists: record again");
    }
}
