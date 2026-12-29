//! Criteria W3 and W4 of `spec_outer_edge_0.18.md` (as section 11 reads them): a Teukolsky wave (amplitude 10⁻⁶) that leaves the box [−4, 4]³, on 32 and 48 points, with
//! each condition at the outer edge.
//! - W3: the Hamiltonian constraint (root mean square in r ≤ 2.5) over the amplitude, largest for 5 ≤ t ≤ 9, at most 1.05 times the default's.
//! - W4: the error of Ψ₄ on the sphere r = 2.5 (root mean square over it, against the same reading of the exact wave on points twice as
//!   dense), largest over the run and largest for 5 ≤ t ≤ 9, both at most 1.2 times the default's.
//!
//! The gauge is frozen, the one in which the wave is exact; no damping and no dissipation, as in the solver's other tests of this wave.
//!
//! `cargo test --release -p roemer-core --test outer_edge_waves -- --ignored --nocapture`

use roemer_core::analysis::psi4::sample_psi4;
use roemer_core::analysis::sphere::SphereQuadrature;
use roemer_core::spacetime::z4c::{Gauge, Z4cParams};
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

#[path = "common/teukolsky.rs"]
mod teukolsky;
use teukolsky::teukolsky_h;

const AMPLITUDE: f64 = 1e-6;
const HALF: f64 = 4.0;

fn exact(t: f64) -> impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync {
    move |x| {
        let (h, d) = (teukolsky_h(AMPLITUDE, t, x, 0), teukolsky_h(AMPLITUDE, t, x, 1));
        ([1.0 + h[0], h[1], h[2], 1.0 + h[3], h[4], 1.0 + h[5]], d.map(|v| -0.5 * v), 1.0, [0.0; 3])
    }
}

fn grid(n: usize, t: f64) -> Z4cGrid {
    let mut g = Z4cGrid::new(n, 2.0 * HALF / (n - 1) as f64, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(exact(t));
    g
}

fn psi4(g: &Z4cGrid, sphere: &SphereQuadrature) -> Vec<[f64; 2]> {
    sample_psi4(&g.weyl_fields(), g.metric_fields(), g.n(), g.h(), sphere)
}

/// Largest constraint over the amplitude for 5 ≤ t ≤ 9; largest error of Ψ₄ over the amplitude in the whole run, and for 5 ≤ t ≤ 9.
fn leave(n: usize, edge: &[(&str, Option<f64>)]) -> Vec<[f64; 3]> {
    let sphere = SphereQuadrature::new(2.5, 12);
    let mut runs: Vec<_> = edge
        .iter()
        .map(|&(_, power)| {
            let mut g = grid(n, 0.0);
            g.set_radpower(power);
            (g, Z4cParams::default().with_damping(0.0, 0.0).with_gauge(Gauge::frozen()), [0.0f64; 3])
        })
        .collect();
    let dt = 0.25 * runs[0].0.h();
    let steps = (9.0 / dt).floor() as usize;
    for k in 1..=steps {
        let t = k as f64 * dt;
        let look = k % 4 == 0;
        let wave = look.then(|| psi4(&grid(2 * n - 1, t), &sphere));
        for (g, p, worst) in &mut runs {
            g.step_rk4(dt, p, 0.0);
            let Some(wave) = &wave else { continue };
            let square: f64 = psi4(g, &sphere).iter().zip(wave).map(|(a, b)| (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sum();
            let error = (square / wave.len() as f64).sqrt() / AMPLITUDE;
            worst[1] = worst[1].max(error);
            if t >= 5.0 {
                worst[0] = worst[0].max(g.constraints(2.5).hamiltonian_rms / AMPLITUDE);
                worst[2] = worst[2].max(error);
            }
            assert!(error.is_finite());
        }
    }
    runs.into_iter().map(|r| r.2).collect()
}

#[test]
#[ignore = "criteria W3 and W4: minutes"]
fn a_wave_leaves_the_box() {
    let edges = [("interior_rate", Some(1.0)), ("sommerfeld", None), ("fall_off = 3", Some(3.0))];
    let mut missed = Vec::new();
    for n in [32, 48] {
        let all = leave(n, &edges);
        let default = all[0];
        for ((name, _), v) in edges.iter().zip(&all) {
            println!("n = {n}, {name}: H/A {:.4} ({:.3} of the default's), error of Psi4/A {:.4e} ({:.3}), for t >= 5 {:.4e} ({:.3})", v[0], v[0] / default[0], v[1], v[1] / default[1], v[2], v[2] / default[2]);
            let judged = [("W3", v[0] <= 1.05 * default[0]), ("W4, whole run", v[1] <= 1.2 * default[1]), ("W4, t >= 5", v[2] <= 1.2 * default[2])];
            for (what, met) in judged {
                println!("  {what}: {}", if met { "met" } else { "MISSED" });
                if !met && *name == "fall_off = 3" {
                    missed.push(format!("{what}, n = {n}"));
                }
            }
        }
    }
    assert!(missed.is_empty(), "missed: {missed:?}");
}
