//! Results do not depend on the number of threads: run files of the systems whose golden records are not compared at several
//! thread counts (magnetic fields, neutrinos, generalized harmonic, scalar–Gauss–Bonnet, cosmology), each run in a
//! rayon pool of one thread and in one of seven: every row of every series and the whole state at the end are identical in
//! every bit. The measurements that no run of these makes are compared by themselves, on 1, 2, 3 and 7 threads. `parallel_sums.rs`
//! reads the sources for sums whose order depends on the threads.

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
            r#"format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 25
levels = 2
[grid.follow]
body = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.magnetic]
b_max = 1e-4
n_s = 1
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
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
    use numerical_relativity::spacetime::gh::run::run;
    let text = gh(from_horizon);
    in_both_pools(tag, |d| {
        // to the checkpoint of the last step, then the last observations
        run(&text, NAME, d, &[], None, &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(Some(STEPS)), &mut |_| {}).unwrap();
        finish(d, || run(&text, NAME, d, &[], None, &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(None), &mut |_| {}).unwrap());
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
    use numerical_relativity::spacetime::sgb::run::run;
    let e = in_both_pools("sgb", |d| {
        run(SGB, NAME, d, &[], None, &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(Some(STEPS)), &mut |_| {}).unwrap();
        finish(d, || run(SGB, NAME, d, &[], None, &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(None), &mut |_| {}).unwrap());
    });
    assert_scalar_grew(&e);
}

/// A curvature perturbation in a radiation fluid on a periodic grid, with the spectrum of the gravitational waves.
#[test]
fn cosmology() {
    let e = in_both_pools(
        "cosmology",
        common(
            r#"format = 4
defaults = "0.16"
system = "cosmology"
[grid]
points = 14
spacing = 0.4487989505128276
[boundary]
kind = "periodic"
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
[evolution.damping]
kappa1 = 0.02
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

/// `f` in pools of 1, 2, 3 and 7 threads, several times each: where the bits are not those of one thread.
fn other_bits(name: &str, f: impl Fn() -> Vec<f64> + Sync) -> Option<String> {
    let on = |n: usize| rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap().install(|| f().iter().map(|v| v.to_bits()).collect::<Vec<_>>());
    let one = on(1);
    assert!(one.iter().all(|&b| f64::from_bits(b).is_finite() && f64::from_bits(b) != 0.0), "{name}: nothing measured");
    let differ: Vec<_> = [1, 2, 3, 7].into_iter().flat_map(|n| (0..5).map(move |k| (n, k))).filter(|&(n, _)| on(n) != one).collect();
    (!differ.is_empty()).then(|| format!("{name}: other bits than on one thread in (threads, repeat) {differ:?}"))
}

fn assert_none(found: impl IntoIterator<Item = Option<String>>) {
    let found: Vec<_> = found.into_iter().flatten().collect();
    assert!(found.is_empty(), "{}", found.join("\n"));
}

/// A number in −1..1 without a pattern, for point `x` and field `f`.
fn rough(x: [f64; 3], f: usize) -> f64 {
    let v = (x[0] * 12.9898 + x[1] * 78.233 + x[2] * 37.719 + f as f64 * 4.581).sin() * 43758.5453;
    2.0 * (v - v.floor()) - 1.0
}

/// The norms of the light's constraints, over a ball and over all points.
#[test]
fn sums_of_the_maxwell_constraints() {
    use numerical_relativity::fields::maxwell::em_constraints;
    use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid, Z_B, Z_E};
    let n = 24;
    let mut g = Z4cGrid::new_with_maxwell(n, 0.5, Z4cBoundary::Periodic);
    g.fill_from_adm(|x| ([1.0 + 0.1 * rough(x, 0), 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    for p in 0..n * n * n {
        let (ix, iy, iz) = (p / (n * n), p / n % n, p % n);
        let (x, b) = (g.point(ix, iy, iz), g.index(ix, iy, iz));
        for i in 0..3 {
            g.raw_mut()[b + Z_E + i] = rough(x, 1 + i);
            g.raw_mut()[b + Z_B + i] = rough(x, 4 + i);
        }
    }
    assert_none([4.0, 1e9].map(|radius| {
        other_bits(&format!("em_constraints, radius {radius}"), || {
            let c = em_constraints(&g, [0.0; 3], radius);
            vec![c.points as f64, c.div_e_rms, c.div_e_max, c.div_b_rms, c.div_b_max, c.e_rms, c.e_max, c.b_rms, c.b_max]
        })
    }));
}

/// The norms and the energy of the linear fields.
#[test]
fn sums_of_the_linear_fields() {
    use numerical_relativity::spacetime::linear::*;
    assert_none([(LinearBoundary::Periodic, 25), (LinearBoundary::Sommerfeld, 25), (LinearBoundary::Periodic, 40), (LinearBoundary::Sommerfeld, 40)].into_iter().flat_map(|(boundary, n)| {
        let mut g = LinearGrid::new(n, 0.5, boundary);
        g.fill(|x| std::array::from_fn(|f| rough(x, f)));
        [
            other_bits(&format!("divergence_l2, {boundary:?}, {n} points"), || <[f64; 2]>::from(divergence_l2(&g)).to_vec()),
            other_bits(&format!("lorenz_constraint_l2, {boundary:?}, {n} points"), || vec![lorenz_constraint_l2(&g)]),
            other_bits(&format!("em_energy, {boundary:?}, {n} points"), || vec![em_energy(&g)]),
        ]
    }));
}

/// The Killing-defect term where the geometry is not axisymmetric.
#[test]
fn sums_of_the_killing_defect() {
    use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    let mut g = Z4cGrid::new(25, 0.5, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(|x| {
        let r = |f| 0.1 * rough(x, f);
        ([1.0 + r(0), r(1), r(2), 1.0 + r(3), r(4), 1.0 + r(5)], std::array::from_fn(|c| r(6 + c)), 1.0, [0.0; 3])
    });
    assert_none([other_bits("killing_defect_storage", || g.killing_defect_storage(&[2.0, 3.5, 5.0]))]);
}
