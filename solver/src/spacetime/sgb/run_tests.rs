//! A run file end to end, its resume, and the files that are refused.

use super::runfile::{is_sgb, parse};

const TEXT: &str = r#"format = 3
[grid]
spacing = 0.4
points = 33
levels = 2
[initial_data]
kind = "kerr_schild"
mass = 1.0
[evolution]
formulation = "sgb"
t_end = 1.0
[evolution.sgb]
lambda = 0.01
[excision]
radius = 1.1
switch_off = [1.4, 1.9]
[[observe]]
kind = "horizon"
every = 0.5
[[observe]]
kind = "constraint"
every = 0.5
"#;

#[test]
fn a_run_file_runs() {
    assert!(is_sgb(TEXT) && !crate::spacetime::gh::runfile::is_gh(TEXT));
    let dir = std::env::temp_dir().join(format!("sgb_run_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    super::run::run(TEXT, "hair", &dir, &[], None, 30.0, &mut |_| {}).unwrap();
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
        ("radius = 1.1", "radius = 2.5", "the horizon"),
        ("mass = 1.0", "mass = 1.0\nspin = 1.0", "|spin| < mass"),
        ("lambda = 0.01", "lambda = 0.01\nkappa = 1.0", "kappa ≤ 0"),
        ("lambda = 0.01", "coupling = 0.01", "unknown key"),
        ("points = 33", "points = 32", "4k + 1"),
        ("kind = \"constraint\"", "kind = \"psi4\"", "psi4"),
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
    let text = TEXT;
    let dir = std::env::temp_dir().join(format!("sgb_resume_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    super::run::run(text, "whole", &dir, &[], None, 1e9, &mut |_| {}).unwrap();
    super::run::run_until(text, "parts", &dir, &[], None, 1e9, Some(5), &mut |_| {}).unwrap();
    let mut log = Vec::new();
    super::run::run(text, "parts", &dir, &[], None, 1e9, &mut |l| log.push(l.to_string())).unwrap();
    assert!(log.iter().any(|l| l.contains("resuming at step")), "{log:?}");
    let read = |n: &str| crate::run::output::RunOutput::read(&dir.join(format!("{n}.h5"))).unwrap();
    let (a, b) = (read("whole"), read("parts"));
    for s in ["horizon", "constraint"] {
        let (x, y) = (&a.series(s).unwrap().rows, &b.series(s).unwrap().rows);
        assert_eq!(x.len(), y.len(), "{s}");
        assert!(x.iter().flatten().zip(y.iter().flatten()).all(|(u, v)| u.to_bits() == v.to_bits()), "{s}: {x:?} {y:?}");
    }
    // another run file of the same name does not resume from it
    super::run::run_until(text, "other", &dir, &[], None, 1e9, Some(1), &mut |_| {}).unwrap();
    let e = super::run::run(&text.replace("mass = 1.0", "mass = 1.01"), "other", &dir, &[], None, 1e9, &mut |_| {}).unwrap_err();
    assert!(e.contains("another run file"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}
