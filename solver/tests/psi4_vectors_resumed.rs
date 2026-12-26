//! A run resumed from a checkpoint of before 0.15, whose Ψ₄ has angular vectors of unit length in the flat metric: the
//! rows it brings keep them, the rows written after the resume have vectors orthonormal in the grid's metric, and the output's attribute
//! `psi4_vectors` says from when (verification/soft-checks/plan_waves_formula.md, part 2).
//!
//! And its spheres keep the rings they had (12 for `psi4`, 2 l_max + 4 for `waves`, before 0.16), which the attributes
//! `<series>_rings` and the log say.
//!
//! `fixtures/psi4_flat_vectors.ckpt`: the run file `fixtures/psi4_flat_vectors.toml` (one black hole on one level, `waves` and
//! `psi4`), stopped after 4 of its 10 steps by commit 8dadf694, whose Ψ₄ is that of 0.14.

use numerical_relativity::analysis::psi4::{Psi4Vectors, PSI4_VECTORS};
use numerical_relativity::run::checkpoint::sha256::{hex, sha256};
use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runfile;
use numerical_relativity::run::runner::{run_with, RunOptions};
use std::path::{Path, PathBuf};

const NAME: &str = "psi4_flat_vectors";

/// SHA-256 of the resumed run's rows of `waves` and `psi4` ([`digest`]): the rows the checkpoint brings and those written after it.
const RESUMED: &str = "50289279bc23b32971733c131c9c01c3416492a69606be44a5d5e2fab5f10873";

/// Every row of `waves` and `psi4`, to the last bit.
fn digest(o: &RunOutput) -> String {
    let rows = ["waves", "psi4"].into_iter().flat_map(|s| &o.series(s).unwrap().rows);
    hex(&sha256(&rows.flatten().flat_map(|v| v.to_bits().to_le_bytes()).collect::<Vec<u8>>()))
}

fn fixture(ext: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join(format!("tests/fixtures/{NAME}.{ext}"))
}

fn run(text: &str, dir: &Path) -> (RunOutput, Vec<String>) {
    let mut log = Vec::new();
    run_with(&runfile::parse(text).unwrap(), NAME, dir, &[], &RunOptions::default(), |l| log.push(l.to_string())).unwrap();
    (RunOutput::read(&dir.join(format!("{NAME}.h5"))).unwrap(), log)
}

#[test]
fn a_run_resumed_from_flat_vectors_says_from_when() {
    let dir = std::env::temp_dir().join(format!("roemer_psi4_vectors_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let text = std::fs::read_to_string(fixture("toml")).unwrap();
    // (the straight run with the rings the checkpoint was written with, given by their key)
    let given = text.replace("kind = \"psi4\"", "kind = \"psi4\"\nn_theta = 12").replace("kind = \"waves\"", "kind = \"waves\"\nn_theta = 8");
    let (straight, _) = run(&given, &dir.join("straight"));
    assert_eq!(Psi4Vectors::of(&straight).unwrap(), Psi4Vectors::Orthonormal);

    let resumed = dir.join("resumed");
    std::fs::create_dir_all(resumed.join("checkpoints")).unwrap();
    std::fs::copy(fixture("ckpt"), resumed.join(format!("checkpoints/{NAME}.ckpt"))).unwrap();
    let (old, log) = run(&text, &resumed);
    assert_eq!((old.attr("psi4_rings"), old.attr("waves_rings")), (Some("12"), Some("8")));
    let said: Vec<_> = log.iter().filter(|l| l.contains("this run was begun with")).collect();
    assert!(said.len() == 2, "{said:#?}");
    let vectors = Psi4Vectors::of(&old).unwrap();
    println!("{PSI4_VECTORS} = {:?}", old.attr(PSI4_VECTORS));
    let Psi4Vectors::OrthonormalFrom(t0) = vectors else { panic!("{vectors}") };
    assert!((t0 - 0.4).abs() < 1e-12, "{t0}");

    assert_eq!(digest(&old), RESUMED, "the resumed run's rows changed");

    let (a, b) = (straight.series("waves").unwrap(), old.series("waves").unwrap());
    assert_eq!((&a.columns, a.rows.len()), (&b.columns, b.rows.len()));
    let (mut before, mut after, mut worst) = (0, 0, 0.0f64);
    for (x, y) in a.rows.iter().zip(&b.rows) {
        assert_eq!(x[0].to_bits(), y[0].to_bits());
        if x[0] >= t0 - 1e-9 {
            // the same spacetime up to the rounding of its start (the checkpoint began with Γ̃ = 0 on the outer two layers of its box, which
            // one-sided differences give only up to rounding: 1.4e-13 of the row's largest value, measured), and the same vectors
            let largest = x[1..].iter().fold(0.0f64, |m, v| m.max(v.abs()));
            let apart = x.iter().zip(y).fold(0.0f64, |m, (x, y)| m.max((x - y).abs()));
            assert!(apart <= 1e-12 * largest, "t = {}: {apart:e} apart, the largest value {largest:e}", x[0]);
            after += 1;
            continue;
        }
        before += 1;
        let largest = x[1..].iter().fold(0.0f64, |m, v| m.max(v.abs()));
        for ((c, x), y) in a.columns.iter().zip(x).zip(y).skip(1).filter(|((_, x), _)| x.abs() > 0.1 * largest) {
            let r: f64 = c[1..].split('_').next().unwrap().parse().unwrap();
            assert!((y / x).abs() > 1.5, "{c}: {y} is not from flat vectors ({x})");
            // the correction holds far out; at r = 2 of a hole of mass 1 it is good to a few per cent
            worst = worst.max((y * vectors.correction(0.0, r, 1.0) / x - 1.0).abs());
        }
    }
    println!("{before} rows with flat vectors, {after} from the resume on; corrected, they differ by at most {worst:.1e}");
    assert!(before == 4 && after == 7);
    assert!(worst < 0.05, "{worst}");

    // the energy summed before the resume is not corrected: it is in the later rows
    let e = |o: &RunOutput| o.series("psi4").unwrap().rows.last().unwrap()[3];
    assert!(e(&old) > e(&straight), "{} {}", e(&old), e(&straight));
    let _ = std::fs::remove_dir_all(&dir);
}
