//! The warning of a constraint damping too strong for the time step (`spacetime::damping`): what `roemer check` prints
//! (`RunFile::warnings`), and what a run logs, and why it stops, when the lapse it finds makes the damping too strong.

use numerical_relativity::run::runfile::{is_run_file, parse, RunFile};
use std::path::{Path, PathBuf};

fn toml_files(dir: &Path, out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let (p, name) = (e.path(), e.file_name().to_string_lossy().into_owned());
        if p.is_dir() {
            if !name.starts_with('.') && name != "target" && name != "node_modules" {
                toml_files(&p, out);
            }
        } else if name.ends_with(".toml") {
            out.push(p);
        }
    }
}

/// No run file of the repository gets the warning.
#[test]
fn no_run_file_of_the_repository_is_warned_about() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    if !root.join("benchmarks").is_dir() {
        println!("skipped: not in the repository");
        return;
    }
    let mut files = Vec::new();
    toml_files(&root, &mut files);
    let (mut read, mut unread, mut nearest) = (0, Vec::new(), (0.0, String::new()));
    for f in files {
        let Ok(text) = std::fs::read_to_string(&f) else { continue };
        if !is_run_file(&text) {
            continue;
        }
        match parse(&text) {
            Ok(rf) => {
                // (coarse black holes and horizons have warnings of their own: `coarse_hole_warnings.rs`, `coarse_horizons.rs`, `horizon_search_start.rs`)
                let (horizons, w): (Vec<_>, Vec<_>) = rf.warnings().into_iter().filter(|w| !w.contains("in our tests") && !w.contains("In our tests")).partition(|w| w.contains("] horizon: "));
                horizons.iter().for_each(|w| println!("{}: {w}", f.display()));
                assert!(w.is_empty(), "{}: {w:?}", f.display());
                read += 1;
                let p = &rf.gauge.params;
                let x = p.damping.fastest_rate(1.0) * rf.evolution.courant * rf.grid.spacing;
                if x > nearest.0 {
                    nearest = (x, f.display().to_string());
                }
            }
            // (a table that is not in the repository, or an extension's keys: its numbers from the text, with the defaults)
            Err(e) => {
                let t: toml::Table = text.parse().unwrap();
                let get = |path: &[&str], default: f64| {
                    let v = path[1..].iter().try_fold(t.get(path[0])?, |v, k| v.get(k));
                    v.and_then(|v| v.as_float().or(v.as_integer().map(|i| i as f64))).or(Some(default))
                };
                let kappa1 = get(&["evolution", "damping", "kappa1"], 0.02).unwrap_or(0.02).max(get(&["gauge", "kappa1"], 0.0).unwrap_or(0.0));
                let x = 2.0 * kappa1 * get(&["evolution", "courant"], 0.25).unwrap() * get(&["grid", "spacing"], 0.0).unwrap();
                assert!(x < 0.8 * 2.512, "{}: {x}", f.display());
                unread.push(format!("{}: rate x step {x:.3}; {e}", f.display()));
            }
        }
    }
    println!("{read} run files without a warning; the largest rate x step (lapse 1) is {:.3} ({}); {} not read here, judged by their numbers:", nearest.0, nearest.1, unread.len());
    unread.iter().for_each(|u| println!("  {u}"));
    assert!(read + unread.len() > 100, "only {read} run files read");
}

fn flat(kappa: &str) -> RunFile {
    parse(&format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 2.0\npoints = 17\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\n{kappa}\n")).unwrap()
}

/// `roemer check`: 2κ₁Δt against 0.8 of the integrator's limit, which is lower for stars.
#[test]
fn the_check_compares_with_the_integrator_of_the_run() {
    // Δt = 0.5: the warning starts at κ₁ = 2.228 (RK4) and 2.010 (RK3)
    assert!(flat("kappa1 = 2.2").warnings().is_empty());
    let w = flat("kappa1 = 2.3").warnings();
    assert!(w.len() == 1 && w[0].contains("kappa1 = 2.3") && w[0].contains("stable up to 2.785"), "{w:?}");
    assert_eq!(flat("kappa1 = 2.3\ndivide_by_lapse = true").warnings().len(), 1);
    let star = |k: f64, more: &str| parse(&format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 2.0\npoints = 17\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n{more}\n[evolution.damping]\nkappa1 = {k}\n")).unwrap();
    assert!(star(2.0, "").warnings().is_empty());
    assert!(star(2.1, "").warnings()[0].contains("stable up to 2.512"));
}

/// A universe whose lapse grows as its scale factor: Δt = 0.25 × 2π/12 = 0.131, α from 1 to 40.
fn universe(damping: &str) -> RunFile {
    parse(&format!(
        "format = 4\ndefaults = \"0.16\"\nsystem = \"cosmology\"\n[grid]\npoints = 12\nspacing = 0.5235987755982988\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"flrw\"\nh0 = 10.0\n[evolution]\nt_end = 4.0\nformulation = \"z4c\"\nhubble_courant = 0.05\n[evolution.damping]\n{damping}\n"
    ))
    .unwrap()
}

/// The run logs the warning once, then stops with the reason before its values stop being finite; with κ₁/α there is nothing to warn about and the run
/// reaches its end.
#[test]
fn a_run_whose_lapse_grows_warns_once_and_in_time() {
    let dir = std::env::temp_dir().join(format!("roemer_damping_{}", std::process::id()));
    let run = |name: &str, rf: &RunFile| {
        let mut lines = Vec::new();
        let r = numerical_relativity::run::runner::run(rf, name, &dir, &[], |l| lines.push(l.to_string()));
        (r.map_err(|e| e.to_string()), lines.into_iter().filter(|l| l.contains("constraint damping")).collect::<Vec<_>>())
    };
    let strong = universe("kappa1 = 1.0");
    assert_eq!(strong.warnings().len(), 1, "the check knows the universe's lapse");
    let (r, w) = run("strong", &strong);
    println!("{w:?}\n{r:?}");
    assert_eq!(w.len(), 1, "{w:?}");
    assert!(w[0].contains("divide_by_lapse = true"));
    let e = r.unwrap_err();
    assert!(e.contains("stopped at t = ") && e.contains("kappa1 = 1") && e.contains("stable up to 2.785"), "{e}");
    let result = numerical_relativity::run::output::RunOutput::read(&dir.join("strong.h5")).unwrap().attr("result").unwrap().to_string();
    assert!(e.contains(&result), "the output has the reason: {result}");
    let divided = universe("kappa1 = 1.0\ndivide_by_lapse = true");
    assert!(divided.warnings().is_empty());
    let (r, w) = run("divided", &divided);
    r.unwrap();
    assert!(w.is_empty(), "{w:?}");
    let _ = std::fs::remove_dir_all(&dir);
}
