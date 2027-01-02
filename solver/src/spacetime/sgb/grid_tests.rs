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
    let k = SgbKernel { lambda: 0.0, params: p, velocity: [1.0, 0.0, 0.0], scalar: ScalarScheme::Centred };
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
fn black_hole(h: f64, half: f64, lambda: f64, t: f64, scalar: ScalarScheme, phi: &(dyn Fn(f64) -> f64 + Sync)) -> GhGrid {
    let params = MghParams { kappa: -1.0, ..Default::default() };
    let k = SgbKernel { lambda, params, velocity: [0.0; 3], scalar };
    let st = KerrSchild::schwarzschild(1.0);
    let n = (2.0 * half / h).round() as usize + 1;
    let mut g = GhGrid::new(n, h, GhBoundary::Fixed, [0.0; 3]).with_fields(flat());
    g.fill_with(|x, row| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt().max(0.5);
        let y = if x.iter().all(|v| v.abs() < 0.3) { [0.5, 0.0, 0.0] } else { x }; // deep inside: never read
        // ∂_t φ = 0, hence q = −β^r ∂_r φ with β^r = 2M/(r + 2M)
        let q = match scalar {
            ScalarScheme::Centred => 0.0,
            ScalarScheme::Upwind => -2.0 / (r + 2.0) * (phi(r + 1e-4) - phi(r - 1e-4)) / 2e-4,
        };
        row.copy_from_slice(&fields(&st, 0.0, y, [phi(r), q], params.a_tilde));
    });
    g.set_copy_reach(3).unwrap();
    g.set_excision(Some(Excision::sphere([0.0; 3], 1.5))).unwrap();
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
    the_scalar_stays(ScalarScheme::Centred, [0.2, 0.4 / 3.0]);
}

/// The same with lopsided differences along the shift, one spacing finer: at h = 0.2M, where the copied points reach 0.1M beyond
/// the horizon, the order is not there yet (3.4 from 0.2M to 0.133M).
#[test]
fn the_decoupled_scalar_stays_on_a_black_hole_upwind() {
    the_scalar_stays(ScalarScheme::Upwind, [0.4 / 3.0, 0.1]);
}

fn the_scalar_stays(scalar: ScalarScheme, hs: [f64; 2]) {
    let lambda = 1e-4;
    let g: Vec<GhGrid> = hs.iter().map(|&h| black_hole(h, 4.0, lambda, 5.0, scalar, &|r| decoupled_scalar(lambda, 1.0, r))).collect();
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
        let g = black_hole(0.2, 4.0, 0.0, t, ScalarScheme::Centred, &|_| 0.0);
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


const EPS: f64 = 0.01;
const AMP: f64 = 0.1;

/// A smooth, horizonless, periodic metric that is not a solution: flat space plus ε times a different travelling
/// wave in each of the ten components, depending on x, y and t. Only the initial data are taken from it.
struct Lumpy {
    eps: f64,
}

impl Spacetime for Lumpy {
    fn metric(&self, t: f64, x: [f64; 3]) -> [f64; 10] {
        let tau = 2.0 * std::f64::consts::PI;
        let mut g = [-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0];
        for (i, v) in g.iter_mut().enumerate() {
            let c = i as f64;
            let (kx, ky) = (1.0, if i % 2 == 0 { 1.0 } else { -1.0 });
            *v += self.eps * (0.5 + 0.05 * c) * (tau * (kx * x[0] - ky * x[1]) + 0.7 * c - 0.3 * tau * t).sin() * (tau * x[1] + 0.4 * c).cos();
        }
        g
    }
}

/// The lumpy metric with the scalar φ = A sin 2πx sin 2πy + ½A cos 2π(x + 2y), ∂_t φ = A cos 2π(x − y), in the
/// modified gauge on the periodic unit square (n × n points, one in z), evolved with coupling λ to `t`.
fn lumpy(n: usize, lambda: f64, t: f64, scalar: ScalarScheme) -> GhGrid {
    let p = MghParams::default();
    let k = SgbKernel { lambda, params: p, velocity: [0.0; 3], scalar };
    let st = Lumpy { eps: EPS };
    let a = AMP;
    let tau = 2.0 * std::f64::consts::PI;
    let h = 1.0 / n as f64;
    let mut g = GhGrid::new_box([n, n, 1], h).with_fields(flat());
    g.fill_with(|x, row| {
        let phi = a * (tau * x[0]).sin() * (tau * x[1]).sin() + 0.5 * a * (tau * (x[0] + 2.0 * x[1])).cos();
        row.copy_from_slice(&fields(&st, 0.0, x, [phi, a * (tau * (x[0] - x[1])).cos()], p.a_tilde));
        if scalar == ScalarScheme::Upwind {
            // q = ∂_t φ − β^i ∂_i φ
            let g: M4 = std::array::from_fn(|a| std::array::from_fn(|b| row[gh::SYM4[a][b]]));
            let gi = super::equations::inverse(&g).0;
            let wave = (tau * (x[0] + 2.0 * x[1])).sin();
            let dphi = [a * tau * ((tau * x[0]).cos() * (tau * x[1]).sin() - 0.5 * wave), a * tau * ((tau * x[0]).sin() * (tau * x[1]).cos() - wave)];
            row[DPHI] += (gi[0][1] * dphi[0] + gi[0][2] * dphi[1]) / gi[0][0];
        }
    });
    let steps = (t / (0.25 * h)).round() as usize;
    for _ in 0..steps {
        g.step_kernel_with(t / steps as f64, &k, 0.0, |_, _| {});
    }
    g
}

/// The largest |𝒢| and |φ| on a grid, 𝒢 with the second time derivatives the system gives.
fn largest_gauss_bonnet(g: &GhGrid, lambda: f64) -> (f64, f64) {
    let k = SgbKernel { lambda, params: MghParams::default(), velocity: [0.0; 3], scalar: ScalarScheme::Centred };
    let [nx, ny, _] = g.dims();
    let (mut gb, mut phi) = (0.0f64, 0.0f64);
    for ix in 0..nx {
        for iy in 0..ny {
            let u = g.at(ix, iy, 0);
            let d = g.point_derivs(ix, iy, 0, PHI + 1);
            let mut j = k.jet(u, &d);
            let x = second_time_derivatives(&j, lambda, 0.0, &k.params).unwrap();
            for (c, &(a, b)) in super::equations::PAIRS.iter().enumerate() {
                j.ddg[0][0][a][b] = x[c];
                j.ddg[0][0][b][a] = x[c];
            }
            j.ddphi[0][0] = x[10];
            gb = gb.max(super::equations::curvature(&j).gauss_bonnet().0.abs());
            phi = phi.max(u[PHI].abs());
        }
    }
    (gb, phi)
}

/// The largest difference of g_ab and φ between grid c and grid f with twice its points, at the coarse points, of
/// (c − c0) − (f − f0) when the grids without the coupling are given (the coupling's part of the solution).
fn coarse_difference(c: &GhGrid, f: &GhGrid, zero: Option<(&GhGrid, &GhGrid)>) -> f64 {
    let [n, _, _] = c.dims();
    let mut m = 0.0f64;
    for ix in 0..n {
        for iy in 0..n {
            let (a, b) = (c.at(ix, iy, 0), f.at(2 * ix, 2 * iy, 0));
            for k in 0..=PHI {
                let z = zero.map_or(0.0, |(c0, f0)| c0.at(ix, iy, 0)[k] - f0.at(2 * ix, 2 * iy, 0)[k]);
                let v = a[k] - b[k] - z;
                assert!(v.is_finite());
                m = m.max(v.abs());
            }
        }
    }
    m
}

/// D30, the coupling on: self-convergence of the full sGB system at λ = 0.002 L² (L = 1, the box) on a smooth,
/// horizonless, constraint-violating configuration: a 2D lumpy metric (ε = 0.01 in every component, depending on x,
/// y and t) with a scalar of amplitude 0.1, periodic, to t = 0.5 L, at n = 16, 32, 64 (h = L/16 to L/64). The data
/// exercise every coupling term: 𝒢 is nonzero (max |𝒢| ≈ 9 L⁻⁴ at t = 0: the curvature is not that of a plane wave,
/// whose invariants vanish) and drives φ, and the Gauss–Bonnet terms of the metric equation, linear in the curvature
/// times ∇∇φ, enter at order ε A λ. Weak coupling: λ|∇∇φ| ≈ 0.02. Two orders are measured from
/// Q = |u_h − u_{h/2}| / |u_{h/2} − u_{h/4}| → 2⁴, max over g_ab and φ at the coarse points: that of the solution, and
/// that of the coupling's part of it, u(λ) − u(0) (the same runs at λ = 0 subtracted), so that the order is the
/// coupled terms' own and not hidden behind the λ = 0 system's error.
#[test]
fn coupled_system_self_converges_at_fourth_order() {
    let lambda = 0.002;
    let (t, ns) = (0.5, [16usize, 32, 64]);
    let (gb, phi) = largest_gauss_bonnet(&lumpy(32, lambda, 0.0, ScalarScheme::Centred), lambda);
    let g: Vec<GhGrid> = ns.iter().map(|&n| lumpy(n, lambda, t, ScalarScheme::Centred)).collect();
    let g0: Vec<GhGrid> = ns.iter().map(|&n| lumpy(n, 0.0, t, ScalarScheme::Centred)).collect();
    let d = [coarse_difference(&g[0], &g[1], None), coarse_difference(&g[1], &g[2], None)];
    let dc = [coarse_difference(&g[0], &g[1], Some((&g0[0], &g0[1]))), coarse_difference(&g[1], &g[2], Some((&g0[1], &g0[2])))];
    let effect = g[2].raw().chunks(NF).zip(g0[2].raw().chunks(NF)).flat_map(|(x, y)| (0..=PHI).map(move |k| (x[k] - y[k]).abs())).fold(0.0, f64::max);
    let (order, order_c) = ((d[0] / d[1]).log2(), (dc[0] / dc[1]).log2());
    println!(
        "sGB coupled, lambda = {lambda}: max |G| = {gb:.3e}, max |phi| = {phi:.3e} at t = 0; solution: differences {:.3e} {:.3e}, Q = {:.2}, order {order:.2}; coupling's part u(lambda) - u(0): size {effect:.3e}, differences {:.3e} {:.3e}, Q = {:.2}, order {order_c:.2}",
        d[0], d[1], d[0] / d[1], dc[0], dc[1], dc[0] / dc[1]
    );
    assert!(gb > 1.0, "{gb}");
    assert!(effect > 50.0 * dc[1], "{effect} {dc:?}");
    assert!(order >= 3.5 && order_c >= 3.5, "{d:?} {dc:?}");
}

/// The coupled system with lopsided differences for the scalar, in the same metric, whose shift changes in space and time: it converges at fourth
/// order, and to the solution that the other scheme approaches. (A wrong or missing term of the conversion between ∂_t φ and q would leave a
/// difference that does not shrink.)
#[test]
fn both_schemes_of_the_scalar_approach_one_solution() {
    let (lambda, t) = (0.002, 0.5);
    let ns = [16usize, 32, 64];
    let [centred, upwind] = [ScalarScheme::Centred, ScalarScheme::Upwind].map(|s| ns.map(|n| lumpy(n, lambda, t, s)));
    let d = [coarse_difference(&upwind[0], &upwind[1], None), coarse_difference(&upwind[1], &upwind[2], None)];
    let between: Vec<f64> = centred.iter().zip(&upwind).map(|(a, b)| a.raw().chunks(NF).zip(b.raw().chunks(NF)).flat_map(|(x, y)| (0..=PHI).map(move |k| (x[k] - y[k]).abs())).fold(0.0, f64::max)).collect();
    let (order, apart) = ((d[0] / d[1]).log2(), orders(&between));
    println!("upwind: differences {d:?}, order {order:.2}; between the schemes {between:?}, orders {apart:.2?}");
    assert!(order >= 3.5 && apart.iter().all(|o| *o >= 3.5), "{d:?} {between:?}");
}
