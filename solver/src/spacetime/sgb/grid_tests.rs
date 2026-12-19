//! The system on the grids against known answers (D30), and against the GH code where they must agree.

use super::equations::{second_time_derivatives, Jet, MghParams, M4};
use super::grid::*;
use crate::spacetime::gh::data::{GaugeWave, KerrSchild, Spacetime};
use crate::spacetime::gh::equations as gh;
use crate::spacetime::gh::{Excision, GhBoundary, GhGrid, GhParams};

fn orders(e: &[f64]) -> Vec<f64> {
    e.windows(2).map(|w| (w[0] / w[1]).log2()).collect()
}

/// S2: with λ = 0 and g̃ = ĝ = g the system is the generalized harmonic one: the same ∂_t² g_ab as
/// `gh::equations::rhs_point` on random states.
#[test]
fn without_the_coupling_it_is_the_gh_system() {
    let mut s = 77u64;
    let mut rnd = || {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (s >> 33) as f64 / (1u64 << 31) as f64 * 2.0 - 1.0
    };
    let mut worst = 0.0f64;
    for _ in 0..50 {
        let mut u: [f64; gh::NF] = std::array::from_fn(|_| 0.1 * rnd());
        u[0] -= 1.0;
        for k in [4, 7, 9] {
            u[k] += 1.0;
        }
        let mut d = gh::GhDerivs::default();
        d.dg.iter_mut().flatten().for_each(|v| *v = rnd());
        d.ddg.iter_mut().flatten().for_each(|v| *v = rnd());
        d.dq.iter_mut().flatten().for_each(|v| *v = rnd());
        d.dh.iter_mut().flatten().for_each(|v| *v = rnd());
        let full = |v: &[f64]| -> M4 { std::array::from_fn(|a| std::array::from_fn(|b| v[gh::SYM4[a][b]])) };
        let mut j = Jet { g: full(&u[..10]), dg: [[[0.0; 4]; 4]; 4], ddg: [[[[0.0; 4]; 4]; 4]; 4], dphi: [0.0; 4], ddphi: [[0.0; 4]; 4], hh: [u[20], u[21], u[22], u[23]], dh: [[0.0; 4]; 4] };
        j.dg[0] = full(&u[10..20]);
        for i in 0..3 {
            j.dg[i + 1] = full(&d.dg[i]);
            j.ddg[0][i + 1] = full(&d.dq[i]);
            j.ddg[i + 1][0] = full(&d.dq[i]);
            j.dh[i + 1] = d.dh[i];
            for k in 0..3 {
                j.ddg[i + 1][k + 1] = full(&d.ddg[gh::SYM3[i][k]]);
            }
        }
        let a = gh::rhs_point(&u, &d, &GhParams { gamma0: 0.9, ..Default::default() });
        let b = second_time_derivatives(&j, 0.0, 0.0, &MghParams { a_tilde: 0.0, a_hat: 0.0, kappa: -0.9, rho: 0.0 }).unwrap();
        for k in 0..10 {
            worst = worst.max((a[10 + k] - b[k]).abs() / (1.0 + a[10 + k].abs()));
        }
    }
    println!("worst relative difference from the GH right-hand side: {worst:.2e}");
    assert!(worst < 1e-12, "{worst}");
}

/// S4: the gauge wave (A = 0.1) for one period in the modified gauge (Ã, Â) = (0.2, 0.4), its H_a moving with it.
#[test]
fn gauge_wave_in_the_modified_gauge_converges_at_fourth_order() {
    let p = MghParams::default();
    let k = SgbKernel { lambda: 0.0, params: p, velocity: [1.0, 0.0, 0.0] };
    let st = GaugeWave { amplitude: 0.1 };
    let mut err = vec![];
    for n in [25usize, 50, 100] {
        let h = 1.0 / n as f64;
        let mut g = GhGrid::new_box([n, 1, 1], h).with_fields(flat());
        g.fill_with(|x, row| row.copy_from_slice(&fields(&st, 0.0, x, [0.0; 2], p.a_tilde)));
        assert!(g.raw().chunks(NF).any(|u| u[H..W].iter().any(|v| v.abs() > 1e-3)), "H_a is not trivial in this gauge");
        let steps = 4 * n;
        for _ in 0..steps {
            g.step_kernel_with(0.25 * h, &k, 0.0, |_, _| {});
        }
        err.push((0..n).map(|i| (g.at(i, 0, 0)[4] - st.metric(1.0, g.point(i, 0, 0))[4]).abs()).fold(0.0, f64::max));
    }
    let o = orders(&err);
    println!("gauge wave, modified gauge: errors {err:?}, orders {o:?}");
    assert!(o[1] > 3.7 && o[1] < 4.5, "{o:?}");
}

/// The excised Schwarzschild black hole with φ from `phi(r)`, the outer band fixed, to `t`.
fn black_hole(h: f64, half: f64, lambda: f64, t: f64, phi: &(dyn Fn(f64) -> f64 + Sync)) -> GhGrid {
    let params = MghParams { kappa: -1.0, ..Default::default() };
    let k = SgbKernel { lambda, params, velocity: [0.0; 3] };
    let st = KerrSchild::schwarzschild(1.0);
    let n = (2.0 * half / h).round() as usize + 1;
    let mut g = GhGrid::new(n, h, GhBoundary::Fixed, [0.0; 3]).with_fields(flat());
    g.fill_with(|x, row| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt().max(0.5);
        let y = if x.iter().all(|v| v.abs() < 0.3) { [0.5, 0.0, 0.0] } else { x }; // deep inside: never read
        row.copy_from_slice(&fields(&st, 0.0, y, [phi(r), 0.0], params.a_tilde));
    });
    g.set_copy_reach(3).unwrap();
    g.set_excision(Some(Excision { centre: [0.0; 3], radius: 1.5 })).unwrap();
    let steps = (t / (0.25 * h)).round() as usize;
    for _ in 0..steps {
        g.step_kernel_with(t / steps as f64, &k, 0.1, |_, _| {});
    }
    g
}

/// The RMS of φ/λ − (the static solution) over the points with r in (r_min, r_max).
fn scalar_error(g: &GhGrid, lambda: f64, r_min: f64, r_max: f64) -> f64 {
    let n = g.n();
    let (mut s, mut m) = (0.0, 0);
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let x = g.point(ix, iy, iz);
                let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                if r > r_min && r < r_max {
                    s += (g.at(ix, iy, iz)[PHI] / lambda - decoupled_scalar(1.0, 1.0, r)).powi(2);
                    m += 1;
                }
            }
        }
    }
    (s / m as f64).sqrt()
}

/// S5: the static scalar of an excised Schwarzschild black hole in the decoupling limit (λ = 10⁻⁴, whose back-reaction is
/// of order λ² = 10⁻⁸) stays for 5M, its error outside r = 2.5M falling at fourth order. The spacings keep the copied
/// points of simple excision (three beyond r = 1.5M, accurate to first order) at the horizon or inside it: at h = 0.4M
/// they reach r = 2.7M and no order shows. Counted from the horizon on, the order is 3.1.
#[test]
fn the_decoupled_scalar_stays_on_a_black_hole() {
    let lambda = 1e-4;
    let hs = [0.2, 0.4 / 3.0];
    let g: Vec<GhGrid> = hs.iter().map(|&h| black_hole(h, 4.0, lambda, 5.0, &|r| decoupled_scalar(lambda, 1.0, r))).collect();
    let e = [0, 1].map(|k| scalar_error(&g[k], lambda, 2.5, 3.4));
    let near = [0, 1].map(|k| scalar_error(&g[k], lambda, 2.0, 3.4));
    let order = |e: [f64; 2]| (e[0] / e[1]).ln() / (hs[0] / hs[1]).ln();
    println!("static scalar: errors of phi/lambda for r > 2.5 {:.3e} {:.3e}, order {:.2}; for r > 2 order {:.2}", e[0], e[1], order(e), order(near));
    assert!(order(e) > 3.5 && order(near) > 2.5, "{e:?} {near:?}");
}

/// The excised Schwarzschild black hole in the modified gauge (Ã, Â) = (0.2, 0.4) at h = 0.2M to t = 20M: the metric's
/// error stays bounded. With a copy reach of 2 (the GH code's) it grows as e^{0.85 t/M} from the points next to the
/// copied ones, which have no dissipation along some axis, and the run ends by t = 10M; Â alone is enough for that.
#[test]
fn an_excised_black_hole_is_stable_in_the_modified_gauge() {
    let err = |t: f64| {
        let g = black_hole(0.2, 4.0, 0.0, t, &|_| 0.0);
        let st = KerrSchild::schwarzschild(1.0);
        let n = g.n();
        (0..g.npts()).filter(|&p| g.active(p)).map(|p| {
            let m = st.metric(0.0, g.point(p / (n * n), (p / n) % n, p % n));
            (0..10).map(|c| (g.raw()[p * NF + c] - m[c]).abs()).fold(0.0, f64::max)
        }).fold(0.0, |a: f64, b| if b.is_nan() { f64::NAN } else { a.max(b) })
    };
    let (early, late) = (err(4.0), err(20.0));
    println!("largest error of g_ab: {early:.2e} at 4M, {late:.2e} at 20M");
    assert!(late < 1.5 * early, "{early} {late}");
}

