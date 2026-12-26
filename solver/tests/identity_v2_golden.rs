//! The golden strings of checkpoint identity version 2 (recorded before cleanup B6, which replaced the gauge's five
//! booleans with `Gauge { lapse, shift }`): for every format-2 run file under `benchmarks/runs` and `research/*/runs` and `verification/*/runs`,
//! the identity's state and numerics texts, as SHA-256 per file in `golden/identity_v2.txt`. The record also holds
//! run files written here that use every gauge combination (lapse × shift, the formulations with damping, an `eta`
//! given with a shift that has none, the shift-weighted dissipation, the pre-collapsed lapse); for those it also
//! holds the version-1 strings, since the corpus has few gauges other than the default. Before cleanup B7 (one
//! `FluidOptions`) run files of a star with the fluid's option combinations were added the same way (`fluid:*`), and with `kind = "fuka_hole"` those of a black hole from FUKA (`fuka_hole:*`).
//! Re-recorded once on purpose (0.10, `[fluid] prolongation = "mc"` the default of refined fluid runs, Breaking):
//! the refined star files without the key and the `fluid:*` files (two levels) now name `prolongation = "mc"`; with
//! the prolongation set to minmod every one of them gave the recorded hash before (checked when re-recording).
//!
//! Record with `ROEMER_GOLDEN_RECORD=1`; a type change must leave the record as it is (identities of existing runs
//! never change).

use numerical_relativity::run::checkpoint::sha256::{hex, sha256};
use numerical_relativity::run::checkpoint::{identity, identity_v1};
use numerical_relativity::run::runfile::RunFile;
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
    out.push(("gauge:algebraic-constraints".into(), "eta = 1.0\n".into(), "impose_algebraic_constraints = true\n"));
    out.push(("gauge:dissipation-weight".into(), "eta = 1.0\n".into(), "dissipation_weight = \"sqrt-chi\"\n"));
    out.push(("gauge:outer-edge".into(), "eta = 1.0\n".into(), "outer_edge = \"sommerfeld\"\n"));
    out.push(("gauge:join-order".into(), "eta = 1.0\n".into(), "join_order = 6\n"));
    out
}

const STAR: &str = "format = 2\n[grid]\nspacing = 1.0\npoints = 21\nlevels = 2\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nrho_atm = 1e-10\n[evolution]\nt_end = 1.0\n";

/// Run files with the fluid's option combinations (added before cleanup B7): (name, the `[fluid]` section with its
/// subsections; the star gives no k and gamma, so that an equation of state may be named).
fn fluids() -> Vec<(String, String)> {
    let mut out = Vec::new();
    for rec in ["mc", "wenoz", "ppm", "mp5"] {
        for riemann in ["hlle", "hllc"] {
            for pos in [false, true] {
                out.push((format!("fluid:{rec}/{riemann}/{pos}"), format!("[fluid]\nreconstruction = \"{rec}\"\nriemann = \"{riemann}\"\npositivity = {pos}\n")));
            }
        }
    }
    out.push(("fluid:excision".into(), "[fluid]\nexcision_lapse = 0.3\n".into()));
    out.push(("fluid:excision-off".into(), "[fluid]\nexcision_lapse = 0.0\n".into()));
    for fr in ["atmosphere", "keep_density"] {
        out.push((format!("fluid:atm/{fr}"), format!("[fluid.atmosphere]\nfailed_recovery = \"{fr}\"\n")));
        out.push((
            format!("fluid:atm/all/{fr}"),
            format!("[fluid.atmosphere]\nthreshold = 10\nreset_below = 1e-7\ncold_below = 1e-5\npressure_floor = 1e-20\nprofile = {{ r0 = 6.0, power = 2 }}\nfailed_recovery = \"{fr}\"\n"),
        ));
    }
    out.push(("fluid:atm/threshold".into(), "[fluid.atmosphere]\nthreshold = 1\n".into()));
    out.push(("fluid:atm/profile".into(), "[fluid.atmosphere]\nprofile = { r0 = 60.0, power = 3 }\n".into()));
    out.push(("fluid:eos/sly".into(), "[fluid]\neos = \"sly\"\ngamma_th = 1.8\nreconstruction = \"wenoz\"\n".into()));
    out.push(("fluid:eos/piecewise".into(), "[fluid]\nriemann = \"hllc\"\n[fluid.eos]\nkind = \"piecewise\"\nk0 = 100.0\ngammas = [2.0]\ndensities = []\n".into()));
    out.push(("fluid:mhd".into(), "[fluid]\nmhd = true\nb_max = 1e-4\n".into()));
    out.push(("fluid:mhd/all".into(), "[fluid]\nmhd = true\na_b = 0.5\np_cut = 0.04\nn_s = 1\nxi = 0.3\nw_max = 20\np_limits = false\na_outer = \"fixed\"\nreconstruction = \"ppm\"\n[fluid.atmosphere]\nfailed_recovery = \"atmosphere\"\n".into()));
    out.push(("fluid:mhd/gradient".into(), "[fluid]\nmhd = true\nb_max = 1e-4\na_outer = \"gradient\"\n".into()));
    out.push(("fluid:cowling".into(), "[fluid]\npositivity = true\n".into()));
    // (0.10: the refined fluid's prolongation; without the key "mc", named in the identity of these two-level files)
    for p in ["minmod", "mc"] {
        out.push((format!("fluid:prolongation/{p}"), format!("[fluid]\nprolongation = \"{p}\"\n")));
    }
    out
}

/// A black hole from FUKA (`kind = "fuka_hole"`): the keys left out and all given, with each initial gauge.
fn holes() -> Vec<(String, RunFile)> {
    let file = |id: &str, gauge: &str| {
        let text = format!("format = 3\n[grid]\nspacing = 0.1\npoints = 33\nlevels = 2\n[initial_data]\nkind = \"fuka_hole\"\nfile = \"hole.values\"\nhorizon_radius = 0.541624\n{id}{gauge}[evolution]\nt_end = 1.0\n");
        numerical_relativity::run::runfile::parse(&text).unwrap()
    };
    let all = "mass = 1.0\nspin = 0.84\nfilling_order = 3\n";
    let mut out = vec![("fuka_hole:defaults".into(), file("", "")), ("fuka_hole:every-key".into(), file(all, ""))];
    for g in ["from-data", "one", "pre-collapsed"] {
        out.push((format!("fuka_hole:gauge-{g}"), file("", &format!("[gauge]\ninitial = \"{g}\"\n"))));
    }
    out
}

fn fluid_file(name: &str, fl: &str) -> RunFile {
    let mut text = STAR.to_string();
    if name == "fluid:cowling" {
        text = text.replace("[evolution]\n", "[evolution]\ncowling = true\n");
    }
    text += fl;
    parse_both(&text)
}

fn gauge_file(g: &str, ev: &str) -> RunFile {
    let text = BASE.replace("[evolution]\n", &format!("[gauge]\n{g}[evolution]\n{ev}"));
    parse_both(&text)
}

/// A format-2 text parsed, and its upgrade to format 3 (cleanup B8) parsed too: the same run file (and so the same
/// identities).
fn parse_both(text: &str) -> RunFile {
    let rf = numerical_relativity::run::runfile::parse(text).unwrap_or_else(|e| panic!("{text}\n{e}"));
    let up = numerical_relativity::run::runfile::upgrade::upgrade_2_to_3(text).unwrap();
    assert!(up.notes.is_empty(), "{text}: {:?}", up.notes);
    let rf3 = match numerical_relativity::run::runfile::parse(&up.text) {
        Ok(rf3) => rf3,
        // (format 3 refuses `eta` without the Gamma driver, which format 2 keeps in the identity and does not use)
        Err(e) if e.contains("[gauge] eta has no effect") && rf.gauge.unused_eta.is_some() => return rf,
        Err(e) => panic!("{}\n{e}", up.text),
    };
    assert!(rf.gauge.unused_eta.is_none(), "format 3 accepts an unused eta:\n{}", up.text);
    assert_eq!(rf3, rf, "{text}\nupgraded:\n{}", up.text);
    assert_eq!(line(&rf3, true), line(&rf, true));
    rf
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
        // A run file whose external data (an EOS table, say) are not in the repository can't be parsed here:
        // skip it with a note (the frontier reproduction's table is 1.1 GB and lives outside the repository).
        let rf = match numerical_relativity::run::runfile::parse(&std::fs::read_to_string(&f).unwrap()) {
            Ok(rf) => rf,
            Err(e) if e.contains("No such file or directory") => {
                println!("{name}: skipped, its data are not in the repository ({e})");
                continue;
            }
            // its start belongs to a program of its own (gpu/examples/stationary_trumpet.rs)
            Err(e) if e.contains("kind = \"stationary_trumpet\": not a kind") => {
                println!("{name}: skipped, read by a program of its own ({e})");
                continue;
            }
            Err(e) => panic!("{name}: {e}"),
        };
        out.push((name, line(&rf, false)));
    }
    for (name, g, ev) in gauges() {
        out.push((name, line(&gauge_file(&g, ev), true)));
    }
    for (name, fl) in fluids() {
        out.push((name.clone(), line(&fluid_file(&name, &fl), true)));
    }
    out.extend(holes().iter().map(|(name, rf)| (name.clone(), line(rf, false))));
    out
}

#[test]
fn identity_v2_is_unchanged_for_every_run_file_and_gauge() {
    let now = current();
    assert!(now.len() >= 60, "only {} entries", now.len());
    if std::env::var("ROEMER_GOLDEN_RECORD").is_ok_and(|v| v == "1") {
        let mut out = String::from("# checkpoint identity v2: SHA-256 of the state and numerics texts per run file (gauge:* and fluid:* also v1 cpu, gpu); solver/tests/identity_v2_golden.rs\n");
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
        assert!(n.starts_with("gauge:") || n.starts_with("fluid:") || n.starts_with("fuka_hole:") || root().join(n).exists(), "{n} is recorded but no longer exists: record again");
    }
}
