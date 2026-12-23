//! Results do not depend on the number of threads: run files of the systems whose golden records are not compared at several
//! thread counts (magnetic fields, neutrinos, generalized harmonic, scalar–Gauss–Bonnet, cosmology), each run in a
//! rayon pool of one thread and in one of seven: every row of every series and the whole state at the end are identical in
//! every bit.

#[path = "common/equality.rs"]
mod equality;

use equality::*;
use numerical_relativity::run::runner::{run_with, RunOptions};
use std::path::Path;

const COUNTS: [usize; 2] = [1, 7];

/// `run` into a folder in a pool of each thread count; asserts that both ended the same and returns the first.
fn in_both_pools(tag: &str, run: impl Fn(&Path) + Sync) -> Ended {
    let dir = scratch(&format!("threads_{tag}"));
    // both at once: eight threads together
    let ended = std::thread::scope(|s| {
        COUNTS
            .map(|n| {
                let (run, d) = (&run, dir.join(n.to_string()));
                s.spawn(move || {
                    let t = std::time::Instant::now();
                    rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap().install(|| {
                        assert_eq!(rayon::current_num_threads(), n);
                        run(&d)
                    });
                    println!("{tag} on {n} thread(s): {:.1} s", t.elapsed().as_secs_f64());
                    Ended::read(&d)
                })
            })
            .map(|t| t.join().unwrap())
    });
    let c = assert_same(&format!("{tag}, {COUNTS:?} threads"), &ended[0], &ended[1]);
    println!("{tag}: {} rows and {} values of the state ({} not zero) identical on {COUNTS:?} threads", c.rows, c.values, c.nonzero);
    let _ = std::fs::remove_dir_all(&dir);
    ended.into_iter().next().unwrap()
}

/// A run file of the common runner, with `keep_last`, so that the state at the end is there to compare.
fn common(text: &str) -> impl Fn(&Path) + Sync {
    assert!(text.contains("keep_last = true"));
    let rf = numerical_relativity::run::runfile::parse(text).unwrap();
    move |d| run_with(&rf, NAME, d, &[], &RunOptions::default().checkpoint_minutes(1e9), |_| {}).unwrap()
}

/// A magnetised star on two levels, coupled to Z4c, the finer box following it.
#[test]
fn magnetic_fields() {
    let e = in_both_pools(
        "magnetic",
        common(
            r#"format = 3
[grid]
spacing = 1.0
points = 25
levels = 2
follow = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
[fluid]
mhd = true
b_max = 1e-4
n_s = 1
[evolution]
t_end = 1.0
[checkpoint]
keep_last = true
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "magnetic"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.5
r_out = 4.0
"#,
        ),
    );
    let m = e.rows("magnetic");
    assert!(m[0][1] > 0.0 && m.last().unwrap()[1] != m[0][1], "the field is there and evolves: {m:?}");
}

/// The M1 transport of a hot star on two levels, coupled to Z4c, from radiation in equilibrium.
#[test]
fn m1_neutrinos() {
    let dir = scratch("threads_m1_table");
    let e = in_both_pools("m1", common(&hot_star(&write_table(&dir), "scheme = \"m1\"\ninitial = \"equilibrium\"", "radii = [6.0, 9.0]")));
    assert!(e.state("m1.rad").iter().filter(|v| **v != 0.0).count() > 1000);
    assert!(e.rows("neutrinos").last().unwrap()[1] > 0.0);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Neutrino leakage of the same star.
#[test]
fn leakage() {
    let dir = scratch("threads_leakage_table");
    assert_leaks(&in_both_pools("leakage", common(&hot_star(&write_table(&dir), "scheme = \"leakage\"", ""))));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A moving, excised black hole in generalized harmonic form, its boxes following it.
fn generalized_harmonic(tag: &str, from_horizon: bool) {
    use numerical_relativity::spacetime::gh::run::run_until;
    let text = gh(from_horizon);
    in_both_pools(tag, |d| {
        // to the checkpoint of the last step, then the last observations
        run_until(&text, NAME, d, &[], None, 1e9, Some(STEPS), &mut |_| {}).unwrap();
        finish(d, || run_until(&text, NAME, d, &[], None, 1e9, None, &mut |_| {}).unwrap());
    });
}

#[test]
fn generalized_harmonic_with_one_sided_differences() {
    generalized_harmonic("gh", false);
}

#[test]
fn generalized_harmonic_with_excision_from_the_horizon() {
    generalized_harmonic("gh_from_horizon", true);
}

#[test]
fn scalar_gauss_bonnet() {
    use numerical_relativity::spacetime::sgb::run::run_until;
    let e = in_both_pools("sgb", |d| {
        run_until(SGB, NAME, d, &[], None, 1e9, Some(STEPS), &mut |_| {}).unwrap();
        finish(d, || run_until(SGB, NAME, d, &[], None, 1e9, None, &mut |_| {}).unwrap());
    });
    assert_scalar_grew(&e);
}

/// A curvature perturbation in a radiation fluid on a periodic grid, with the spectrum of the gravitational waves.
#[test]
fn cosmology() {
    let e = in_both_pools(
        "cosmology",
        common(
            r#"format = 3
[grid]
points = 14
spacing = 0.4487989505128276
boundary = "periodic"
[initial_data]
kind = "curvature_perturbation"
a_zeta = 1e-3
sigma = 0.3
k_star = 1.0
h0 = 5.0
seed = 4
[evolution]
t_end = 0.3
dissipation = 0.02
formulation = "z4c"
[checkpoint]
keep_last = true
[[observe]]
kind = "gw_spectrum"
every = 0.1
[[observe]]
kind = "flrw"
every = 0.05
[[observe]]
kind = "constraints"
every = 0.1
"#,
        ),
    );
    assert!(e.rows("gw_spectrum").last().unwrap()[1..].iter().any(|v| *v > 0.0));
}
