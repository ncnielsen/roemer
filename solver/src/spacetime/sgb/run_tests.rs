//! A run file end to end, its resume, and the files that are refused.

use crate::run::runner::RunOptions;
use super::runfile::{is_sgb, parse};

const TEXT: &str = r#"format = 4
defaults = "0.16"
system = "scalar_gauss_bonnet"
[grid]
spacing = 0.4
points = 33
levels = 2
[scalar_gauss_bonnet]
lambda = 0.01
switch_off = [1.4, 1.9]
[initial_data]
kind = "kerr_schild"
mass = 1.0
[evolution]
t_end = 1.0
[[excision]]
body = 1
radius = 1.1
[[observe]]
kind = "horizon"
every = 0.5
[[observe]]
kind = "constraints"
name = "constraint"
every = 0.5
"#;

/// The run file with the other scheme of the scalar.
fn upwind() -> String {
    TEXT.replace("switch_off = [1.4, 1.9]", "scalar_scheme = \"upwind\"")
}

#[test]
fn a_run_file_runs() {
    assert!(is_sgb(TEXT) && !crate::spacetime::gh::runfile::is_gh(TEXT));
    let dir = std::env::temp_dir().join(format!("sgb_run_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    super::run::run(TEXT, "hair", &dir, &[], None, &RunOptions::default(), &mut |_| {}).unwrap();
    let o = crate::run::output::RunOutput::read(&dir.join("hair.h5")).unwrap();
    assert_eq!(o.attr("formulation"), Some("sgb"));
    assert!(o.attr("result").is_some_and(|r| r.starts_with("completed")), "{:?}", o.attr("result"));
    let h = &o.series("horizon").unwrap().rows;
    let last = h.last().unwrap();
    println!("horizon {last:?}, constraint {:?}", o.series("constraint").unwrap().rows);
    assert_eq!((h[0][1], h[0][2]), (1.0, 0.0), "found, and no scalar at the start");
    assert!(last[1] == 1.0 && (last[4] - 1.0).abs() < 0.01, "M_irr = {}", last[4]);
    // φ grows, and is of the order of λ
    assert!(last[2] > 1e-4 && last[2] < 0.02, "the scalar on the horizon: {}", last[2]);
    assert!(o.series("constraint").unwrap().rows.iter().all(|r| r[1].is_finite() && r[1] < 0.05));
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn bad_files_are_refused_with_a_reason() {
    let rf = parse(TEXT).unwrap();
    assert_eq!((rf.params.kappa, rf.dissipation, rf.shift_term), (-1.0, 0.5, true));
    for (a, b, why) in [
        ("switch_off = [1.4, 1.9]", "switch_off = [1.4, 2.1]", "the horizon"),
        ("switch_off = [1.4, 1.9]\n", "", "two radii"),
        ("switch_off = [1.4, 1.9]", "switch_off = [1.4, \"wide\", 1.9]", "a list of numbers"),
        ("switch_off = [1.4, 1.9]", "switch_off = [1.4, \"1.9\"]", "a list of numbers"),
        ("radius = 1.1", "radius = 2.5", "the horizon"),
        ("mass = 1.0", "mass = 1.0\nkerr_a = 1.0", "|kerr_a| < mass"),
        ("t_end = 1.0", "t_end = 1.0\n[evolution.damping]\nkappa = -1.0", "kappa = -1.0: use a number ≥ 0"),
        ("lambda = 0.01", "coupling = 0.01", "unknown key"),
        ("points = 33", "points = 32", "4k + 1"),
        ("kind = \"constraints\"", "kind = \"psi4\"", "psi4"),
        ("kind = \"kerr_schild\"", "kind = \"flat\"", "flat"),
    ] {
        assert!(TEXT.contains(a));
        let e = parse(&TEXT.replace(a, b)).unwrap_err();
        assert!(e.contains(why), "{b}: {e}");
    }
}

/// A run stopped half-way and started again from its checkpoint gives output computationally equivalent (identical to
/// the last bit) to the uninterrupted run's.
#[test]
fn a_stopped_run_resumes_bit_for_bit() {
    resumes("centred", TEXT);
}

/// The same with lopsided differences for the scalar.
#[test]
fn a_stopped_upwind_run_resumes_bit_for_bit() {
    resumes("upwind", &upwind());
}

fn resumes(tag: &str, text: &str) {
    let dir = std::env::temp_dir().join(format!("sgb_resume_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    super::run::run(text, "whole", &dir, &[], None, &RunOptions::default(), &mut |_| {}).unwrap();
    super::run::run(text, "parts", &dir, &[], None, &RunOptions::default().stop_after_steps(Some(5)), &mut |_| {}).unwrap();
    let mut log = Vec::new();
    super::run::run(text, "parts", &dir, &[], None, &RunOptions::default(), &mut |l| log.push(l.to_string())).unwrap();
    assert!(log.iter().any(|l| l.contains("resuming at step")), "{log:?}");
    let read = |n: &str| crate::run::output::RunOutput::read(&dir.join(format!("{n}.h5"))).unwrap();
    let (a, b) = (read("whole"), read("parts"));
    for s in ["horizon", "constraint"] {
        let (x, y) = (&a.series(s).unwrap().rows, &b.series(s).unwrap().rows);
        assert_eq!(x.len(), y.len(), "{s}");
        assert!(x.iter().flatten().zip(y.iter().flatten()).all(|(u, v)| u.to_bits() == v.to_bits()), "{s}: {x:?} {y:?}");
    }
    // another run file of the same name does not resume from it
    super::run::run(text, "other", &dir, &[], None, &RunOptions::default().stop_after_steps(Some(1)), &mut |_| {}).unwrap();
    let e = super::run::run(&text.replace("mass = 1.0", "mass = 1.01"), "other", &dir, &[], None, &RunOptions::default(), &mut |_| {}).unwrap_err();
    assert!(e.contains("a checkpoint of another run"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Every number of a file with a value that makes no sense is refused; the message names the key and the value.
#[test]
fn impossible_numbers_are_refused_by_name() {
    let text = TEXT.replace("mass = 1.0", "mass = 1.0\nkerr_a = 0.1").replace("t_end = 1.0", "t_end = 1.0\ncourant = 0.25\ndissipation = 1.0")
        + "[gauge]\na_tilde = 0.2\na_hat = 0.4\n[evolution.damping]\nkappa = 1.0\n[[observe]]\nkind = \"fields\"\nfields = [\"phi\"]\nplane = \"xy\"\nevery = 0.7\n";
    parse(&text).unwrap();
    let mut bad = Vec::new();
    for (line, values) in [
        ("spacing = 0.4", &["0", "-0.4", "nan", "inf"][..]),
        ("points = 33", &["33.5", "nan", "-33", "9", "32", "1e30"]),
        ("levels = 2", &["1.9", "0", "nan", "1e30"]),
        ("mass = 1.0", &["0", "-1", "nan", "inf"]),
        ("kerr_a = 0.1", &["1", "-2", "nan"]),
        ("t_end = 1.0", &["0", "-0.2", "nan", "inf"]),
        ("courant = 0.25", &["0", "-0.25", "5", "0.8", "nan"]),
        ("dissipation = 1.0", &["-3", "3.8", "nan"]),
        ("lambda = 0.01", &["nan", "inf"]),
        ("a_tilde = 0.2", &["-1", "nan", "inf"]),
        ("a_hat = 0.4", &["-1", "nan", "inf"]),
        ("kappa = 1.0", &["-1", "nan", "inf"]),
        ("radius = 1.1", &["0", "0.05", "2.5", "nan"]),
        ("every = 0.5", &["0", "-1", "nan", "inf"]),
        ("every = 0.7", &["0", "-1", "nan", "inf"]),
    ] {
        let key = line.split(' ').next().unwrap();
        for v in values {
            assert!(text.contains(line), "{line}");
            let shown = match *v { "nan" => "nan".to_string(), "1e30" => "1".into(), v => v.parse::<f64>().unwrap().to_string() };
            match parse(&text.replacen(line, &format!("{key} = {v}"), 1)) {
                Ok(_) => bad.push(format!("{key} = {v}: accepted")),
                Err(e) if !(e.contains(key) && e.contains(&shown)) => bad.push(format!("{key} = {v}: not named: {e}")),
                Err(_) => {}
            }
        }
    }
    for v in ["[nan, 1.9]", "[1.4, inf]", "[1.9, 1.4]"] {
        match parse(&text.replace("[1.4, 1.9]", v)) {
            Ok(_) => bad.push(format!("switch_off = {v}: accepted")),
            Err(e) => assert!(e.contains("switch_off"), "{e}"),
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    assert!(parse(&text.replace("points = 33", "points = 33.0")).unwrap_err().contains("whole number"));
}

/// Without the key a file means the centred scheme, as it did before the key existed; each scheme refuses what belongs to the other one, by name.
#[test]
fn the_scheme_of_the_scalar_in_a_run_file() {
    use super::grid::ScalarScheme::{Centred, Upwind};
    let old = parse(TEXT).unwrap();
    let said = parse(&TEXT.replace("switch_off", "scalar_scheme = \"centred\"\nswitch_off")).unwrap();
    assert_eq!((old.scalar_scheme, old.switch_off), (Centred, Some([1.4, 1.9])));
    assert_eq!((&said.identity, said.scalar_scheme), (&old.identity, Centred));
    let new = parse(&upwind()).unwrap();
    assert_eq!((new.scalar_scheme, new.switch_off), (Upwind, None));
    // the coupling is complete at every point
    let of = |rf| super::run::build(rf).unwrap().levels.iter().flatten().flat_map(|b| b.grid.raw().chunks(super::grid::NF).map(|u| u[super::grid::W]).collect::<Vec<_>>()).collect::<Vec<f64>>();
    assert!(of(&new).iter().all(|w| *w == 1.0) && of(&old).iter().any(|w| *w == 0.0));
    for (text, why) in [
        (TEXT.replace("switch_off", "scalar_scheme = \"upwind\"\nswitch_off"), "switch_off belongs to scalar_scheme = \"centred\" only"),
        (TEXT.replace("switch_off = [1.4, 1.9]", "scalar_scheme = \"centred\""), "switch_off is required"),
        (TEXT.replace("switch_off", "scalar_scheme = \"upwnd\"\nswitch_off"), "scalar_scheme = \"upwnd\""),
    ] {
        let e = parse(&text).unwrap_err();
        assert!(e.contains(why), "{e}");
    }
}

/// A checkpoint of one scheme is refused by a run with the other, by the name of the key; one from before the key counts as centred.
#[test]
fn a_run_does_not_go_on_with_the_other_scheme() {
    let dir = std::env::temp_dir().join(format!("sgb_schemes_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let run = |text: &str, name: &str, steps| super::run::run(text, name, &dir, &[], None, &RunOptions::default().stop_after_steps(steps), &mut |_| {});
    for (name, first, then) in [("a", TEXT.to_string(), upwind()), ("b", upwind(), TEXT.to_string())] {
        run(&first, name, Some(1)).unwrap();
        let e = run(&then, name, Some(1)).unwrap_err();
        assert!(e.contains("another run") && e.contains("scalar_scheme"), "{e}");
    }
    let _ = std::fs::remove_dir_all(&dir);
    let (centred, upwind) = (parse(TEXT).unwrap().identity, parse(&upwind()).unwrap().identity);
    let mut before = centred.clone();
    before.settings.retain(|(k, _)| !k.contains("scalar_scheme"));
    assert!(before.settings.len() + 1 == centred.settings.len());
    centred.may_resume(&before, "x").unwrap();
    assert!(upwind.may_resume(&before, "x").is_err() && upwind.may_branch(&centred).is_err());
}

/// The state and every row after a run on one thread and on four are the same to the last bit, with either scheme.
#[test]
fn one_and_four_threads_give_the_same_bits() {
    for text in [TEXT.to_string(), upwind()] {
        let rf = parse(&text).unwrap();
        let ended = [1, 4].map(|n| {
            rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap().install(|| {
                let mut s = super::run::SgbSystem::new(&rf, super::run::build(&rf).unwrap(), None);
                for _ in 0..3 {
                    s.tree.step_kernel_with(s.dt, &s.kernel, s.eps_ko, &|_, _| {});
                }
                s.tree.levels.iter().flatten().flat_map(|b| b.grid.raw().iter().map(|v| v.to_bits()).collect::<Vec<_>>()).collect::<Vec<u64>>()
            })
        });
        assert!(ended[0] == ended[1]);
    }
}
