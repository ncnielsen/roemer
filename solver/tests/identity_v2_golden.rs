//! The golden strings of checkpoint identity version 2 (recorded before cleanup B6, which replaced the gauge's five
//! booleans with `Gauge { lapse, shift }`): for every format-2 run file under `benchmarks/runs` and `studies/*/runs`,
//! the identity's state and numerics texts, as SHA-256 per file in `golden/identity_v2.txt`. The record also holds
//! run files written here that use every gauge combination (lapse × shift, the formulations with damping, an `eta`
//! given with a shift that has none, the shift-weighted dissipation, the pre-collapsed lapse); for those it also
//! holds the version-1 strings, since the corpus has few gauges other than the default.
//!
//! Record with `ROEMER_GOLDEN_RECORD=1`; a type change must leave the record as it is (identities of existing runs
//! never change).

use numerical_relativity::checkpoint::sha256::{hex, sha256};
use numerical_relativity::checkpoint::{identity, identity_v1};
use numerical_relativity::runfile::RunFile;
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
    for s in std::fs::read_dir(root().join("studies")).unwrap().flatten() {
        walk(&s.path().join("runs"), &mut files);
    }
    files.retain(|f| numerical_relativity::runfile::is_format_2(&std::fs::read_to_string(f).unwrap()));
    files.sort();
    files
}

const BASE: &str = "format = 2\n[grid]\nspacing = 0.5\npoints = 25\nlevels = 2\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 0.5\nposition = [0.05, 0.05, 0.05]\n[evolution]\nt_end = 1.0\n";

/// Run files with every gauge combination: (name, the `[gauge]` lines, extra `[evolution]` lines).
fn gauges() -> Vec<(String, String, &'static str)> {
    let mut out = Vec::new();
    for lapse in ["1+log", "harmonic", "frozen"] {
        for shift in ["gamma-driver", "harmonic", "frozen"] {
            out.push((format!("gauge:{lapse}/{shift}"), format!("lapse = \"{lapse}\"\nshift = \"{shift}\"\n"), ""));
            out.push((format!("gauge:{lapse}/{shift}/eta"), format!("lapse = \"{lapse}\"\nshift = \"{shift}\"\neta = 0.7\nkappa1 = 0.1\nkappa2 = -0.25\n"), ""));
        }
    }
    for scheme in ["z4c", "ccz4", "z4cc"] {
        out.push((format!("gauge:{scheme}"), format!("scheme = \"{scheme}\"\nkappa1 = 0.05\nkappa2 = 0.3\neta = 1.5\n"), ""));
        out.push((format!("gauge:{scheme}/harmonic"), format!("scheme = \"{scheme}\"\nlapse = \"harmonic\"\nshift = \"harmonic\"\n"), ""));
    }
    out.push(("gauge:bssn".into(), "scheme = \"bssn\"\n".into(), ""));
    out.push(("gauge:bssn/frozen".into(), "scheme = \"bssn\"\nlapse = \"frozen\"\nshift = \"frozen\"\neta = 3.0\n".into(), ""));
    out.push(("gauge:pre-collapsed".into(), "initial_lapse = \"pre-collapsed\"\n".into(), ""));
    out.push(("gauge:ko-shift-weight".into(), "eta = 1.0\n".into(), "dissipation_shift_weight = \"8/3\"\n"));
    out.push(("gauge:ko-shift-weight/frozen".into(), "shift = \"frozen\"\n".into(), "dissipation_shift_weight = 1.5\n"));
    out
}

fn gauge_file(g: &str, ev: &str) -> RunFile {
    let text = BASE.replace("[evolution]\n", &format!("[gauge]\n{g}[evolution]\n{ev}"));
    numerical_relativity::runfile::parse(&text).unwrap_or_else(|e| panic!("{text}\n{e}"))
}

fn record_path() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/golden/identity_v2.txt")
}

fn h(s: &str) -> String {
    hex(&sha256(s.as_bytes()))
}

/// The record's line for a run file: v2 state, v2 numerics, and with `v1` the version-1 strings (cpu, gpu).
fn line(rf: &RunFile, v1: bool) -> String {
    let mut s = format!("{} {}", h(&identity::state(rf)), h(&identity::numerics(rf)));
    if v1 {
        let [c, g] = identity_v1::forms(rf);
        s += &format!(" {} {}", h(&c), h(&g));
    }
    s
}

fn current() -> Vec<(String, String)> {
    let mut out = Vec::new();
    for f in run_files() {
        let name = f.strip_prefix(root()).unwrap().display().to_string();
        let rf = numerical_relativity::runfile::parse(&std::fs::read_to_string(&f).unwrap()).unwrap_or_else(|e| panic!("{name}: {e}"));
        out.push((name, line(&rf, false)));
    }
    for (name, g, ev) in gauges() {
        out.push((name, line(&gauge_file(&g, ev), true)));
    }
    out
}

#[test]
fn identity_v2_is_unchanged_for_every_run_file_and_gauge() {
    let now = current();
    assert!(now.len() >= 60, "only {} entries", now.len());
    if std::env::var("ROEMER_GOLDEN_RECORD").is_ok_and(|v| v == "1") {
        let mut out = String::from("# checkpoint identity v2: SHA-256 of the state and numerics texts per run file (gauge:* also v1 cpu, gpu); solver/tests/identity_v2_golden.rs\n");
        for (n, l) in &now {
            out += &format!("{n} {l}\n");
        }
        std::fs::write(record_path(), out).unwrap();
    }
    let recorded = std::fs::read_to_string(record_path()).unwrap();
    let table: Vec<(&str, &str)> = recorded.lines().filter(|l| !l.starts_with('#')).map(|l| l.split_once(' ').unwrap()).collect();
    let (mut missing, mut changed) = (Vec::new(), Vec::new());
    for (n, l) in &now {
        match table.iter().find(|(m, _)| m == n) {
            None => missing.push(n.clone()),
            Some((_, r)) if r != l => changed.push(n.clone()),
            Some(_) => {}
        }
    }
    println!("identity v2: {} entries checked, {} without a record", now.len() - missing.len(), missing.len());
    assert!(changed.is_empty(), "the identity changed for:\n{}", changed.join("\n"));
    assert!(missing.is_empty(), "entries without a record (record with ROEMER_GOLDEN_RECORD=1):\n{}", missing.join("\n"));
    for (n, _) in &table {
        assert!(n.starts_with("gauge:") || root().join(n).exists(), "{n} is recorded but no longer exists: record again");
    }
}
