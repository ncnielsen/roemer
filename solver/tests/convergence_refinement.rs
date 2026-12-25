//! A regular mesh-refinement convergence test on an exact solution (D30; convergence audit of 19 Dec 2026, gap 6):
//! the moving feature of `refinement_tree::adaptive` (flat space in distorted coordinates, carried by a constant
//! frozen shift) passes through a fixed refined box: it starts with its centre just inside one face of the box, crosses
//! it and leaves through the opposite face (its tails cross both interfaces). The χ error against the exact solution is measured on both
//! levels (the coarse level outside the box, the fine level inside) when the feature is in the box and after it has
//! left; expected between 2 (the interface's time interpolation) and 4 (the interior): > 3 asymptotically (the ignored
//! three-grid test), > 2.5 asserted by the regular test at its pre-asymptotic spacings.
//!
//! The longer refinement tests (nested boxes, a moving box, two chains, adaptive regridding) stay `#[ignore]`d.
//!
//! `cargo test --release -p numerical-relativity --test convergence_refinement -- --nocapture`

use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::{Shift, Z4cParams, Z_CHI};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

/// The feature: x = y + f(y) e_x with f = A exp(−|y − y₀|²/w²), α = 1, K = 0, β = (v, 0, 0) frozen. The exact
/// solution is the initial metric carried along −β: χ(t, y) = (1 + ∂ₓf)^(−2/3) at y + v t e_x.
const AMP: f64 = 0.05;
const V: f64 = 1.0;
const Y0: [f64; 3] = [1.1, 0.05, -0.03];
/// The fine box's half-width (an even number of fine spacings, as the tree needs) and the end time: the feature (its
/// centre 0.1 inside the box's face at the start) crosses the box and leaves it by the opposite face, from x = 1.1 to
/// −1.1. The width w and the coarse level's half-width L0 are the run's: the feature stays more than 3.5 widths
/// from the outer boundary.
const L1: f64 = 1.2;
const T_END: f64 = 2.2;

fn bump_grad(y: [f64; 3], w: f64) -> [f64; 3] {
    let r2: f64 = (0..3).map(|a| (y[a] - Y0[a]).powi(2)).sum();
    let f = AMP * (-r2 / (w * w)).exp();
    std::array::from_fn(|a| -2.0 * (y[a] - Y0[a]) / (w * w) * f)
}

fn data(y: [f64; 3], w: f64) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
    let d = bump_grad(y, w);
    let g = [1.0 + 2.0 * d[0] + d[0] * d[0], d[1] + d[0] * d[1], d[2] + d[0] * d[2], 1.0 + d[1] * d[1], d[1] * d[2], 1.0 + d[2] * d[2]];
    (g, [0.0; 6], 1.0, [V, 0.0, 0.0])
}

fn chi_exact(t: f64, y: [f64; 3], w: f64) -> f64 {
    (1.0 + bump_grad([y[0] + V * t, y[1], y[2]], w)[0]).powf(-2.0 / 3.0)
}

/// The largest χ error on the coarse level outside the fine box (its boundary band of 3 points left out) and on the
/// fine level (all points), per level.
fn error(t: &RefinedTree, time: f64, w: f64) -> [f64; 2] {
    let mut e = [0.0f64; 2];
    for (l, level) in t.levels.iter().enumerate() {
        for nd in level {
            let g = &nd.grid;
            let n = g.n();
            let skip = if l == 0 { 3 } else { 0 };
            for i in skip..n - skip {
                for j in skip..n - skip {
                    for k in skip..n - skip {
                        let p = g.point(i, j, k);
                        let y = [p[0] + nd.origin[0], p[1] + nd.origin[1], p[2] + nd.origin[2]];
                        if l == 0 && (0..3).all(|a| y[a].abs() < L1 + 1e-9) {
                            continue;
                        }
                        let d = (g.get(i, j, k, Z_CHI) - chi_exact(time, y, w)).abs();
                        e[l] = if d.is_nan() { f64::INFINITY } else { e[l].max(d) };
                    }
                }
            }
        }
    }
    e
}

/// The run at coarse spacing h0 (fine h0/2): the errors (coarse, fine) when the feature is at the box's centre
/// (t = 1.1) and at the end (t = 2.2, the feature's centre 0.1 beyond the far face).
fn run(h0: f64, w: f64, l0: f64) -> ([f64; 2], [f64; 2]) {
    run_with(h0, w, l0, Z4cParams::default().with_shift(Shift::Frozen))
}

fn run_with(h0: f64, w: f64, l0: f64, params: Z4cParams) -> ([f64; 2], [f64; 2]) {
    let n0 = (l0 / h0).round() as usize * 2 + 1;
    let n1 = (L1 / (0.5 * h0)).round() as usize * 2 + 1;
    let mut t = RefinedTree::new(vec![vec![(Z4cGrid::new(n0, h0, Z4cBoundary::Sommerfeld), [0.0; 3])], vec![(Z4cGrid::new(n1, 0.5 * h0, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
    // the coarse boundary band is held at its initial values: flat to 10⁻⁵ (the feature stays more than 3.5 widths away)
    t.levels[0][0].grid.set_prescribed_boundary(true);
    t.fill_from_adm(|y| data(y, w));
    let dt = 0.25 * h0;
    let steps = (T_END / dt).round() as usize;
    let mut mid = [0.0; 2];
    for s in 1..=steps {
        t.step(dt, &params, 0.1);
        if s == steps / 2 {
            mid = error(&t, s as f64 * dt, w);
        }
    }
    (mid, error(&t, steps as f64 * dt, w))
}

fn orders(a: &([f64; 2], [f64; 2]), b: &([f64; 2], [f64; 2])) -> [f64; 4] {
    [(a.0[0] / b.0[0]).log2(), (a.0[1] / b.0[1]).log2(), (a.1[0] / b.1[0]).log2(), (a.1[1] / b.1[1]).log2()]
}

fn report(h: [f64; 2], a: &([f64; 2], [f64; 2]), b: &([f64; 2], [f64; 2])) -> [f64; 4] {
    let o = orders(a, b);
    println!(
        "moving feature through a refined box, h0 = {}/{}: chi error (coarse outside the box, fine) with the feature in the box ({:.3e}, {:.3e}) -> ({:.3e}, {:.3e}), orders ({:.2}, {:.2}); at the end ({:.3e}, {:.3e}) -> ({:.3e}, {:.3e}), orders ({:.2}, {:.2})",
        h[0], h[1], a.0[0], a.0[1], b.0[0], b.0[1], o[0], o[1], a.1[0], a.1[1], b.1[0], b.1[1], o[2], o[3]
    );
    o
}

/// The feature (w = 0.7, coarse half-width 3.6) through a fixed refined box at h0 = 0.4, 0.2 (172 s with 4 threads on
/// a machine under load 22, about a minute otherwise). Measured 19 Dec 2026, (coarse, fine): in the box (3.68, 2.83),
/// at the end (3.19, 2.60). These spacings are still pre-asymptotic on the fine level (w/h1 = 3.5); the asymptotic
/// order, > 3, is shown by the ignored three-grid test below (3.4–3.7 at h0 = 0.2/0.1). Asserted here: > 2.5 on both
/// levels, a regression guard at a cost the regular suite can carry, not the claim of order 3.
#[test]
fn moving_feature_through_a_refined_box_converges() {
    let clock = std::time::Instant::now();
    let (a, b) = (run(0.4, 0.7, 3.6), run(0.2, 0.7, 3.6));
    let o = report([0.4, 0.2], &a, &b);
    println!("({:.1} s)", clock.elapsed().as_secs_f64());
    assert!(o.iter().all(|&v| v > 2.5), "orders {o:?}");
}

/// The same with det γ̃ = 1 and tr Ã = 0 imposed after every step of each box (`spacetime::algebraic`), and the same bound.
#[test]
fn moving_feature_converges_with_the_algebraic_constraints_imposed() {
    let params = Z4cParams::default().with_shift(Shift::Frozen).with_impose_algebraic_constraints(true);
    let o = report([0.4, 0.2], &run_with(0.4, 0.7, 3.6, params), &run_with(0.2, 0.7, 3.6, params));
    assert!(o.iter().all(|&v| v > 2.5), "orders {o:?}");
}

/// The same with the dissipation times √χ (`spacetime::dissipation_weight`), and the same bound.
#[test]
fn moving_feature_converges_with_the_dissipation_weighted() {
    let params = Z4cParams::default().with_shift(Shift::Frozen).with_dissipation_weight(numerical_relativity::spacetime::z4c::DissipationWeight::SqrtChi);
    let o = report([0.4, 0.2], &run_with(0.4, 0.7, 3.6, params), &run_with(0.2, 0.7, 3.6, params));
    assert!(o.iter().all(|&v| v > 2.5), "orders {o:?}");
}

/// A narrower feature (w = 0.5, coarse half-width 3.2) at h0 = 0.4, 0.2, 0.1 (about 20 minutes on 4 threads under
/// load): 0.4/0.2 is pre-asymptotic; 0.2/0.1 measured (coarse, fine) in the box (3.39, 3.66), at the end (3.61, 3.38)
/// on 19 Dec 2026, so the feature crossing the interfaces converges at better than 3 although the band's time
/// interpolation is second order (its error is below the interior's at these spacings).
#[test]
#[ignore = "about 20 minutes on 4 threads; run with --ignored"]
fn moving_feature_through_a_refined_box_on_three_grids() {
    let r: Vec<_> = [0.4, 0.2, 0.1].iter().map(|&h| run(h, 0.5, 3.2)).collect();
    report([0.4, 0.2], &r[0], &r[1]);
    let o = report([0.2, 0.1], &r[1], &r[2]);
    assert!(o.iter().all(|&v| v > 3.0), "orders {o:?}");
}
