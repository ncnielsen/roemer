//! The scalar with q = ∂_t φ − β^i ∂_i φ and lopsided differences ([`ScalarScheme::Upwind`]): its rates against known ones, what it
//! reads next to the excised sphere, and which way the differences lean. The criteria: `verification/scalar-quiet-inside-0.20/PLAN.md`.

use super::equations::{second_time_derivatives, Jet, MghParams, M4};
use super::grid::*;
use crate::spacetime::gh::data::{metric_derivatives, KerrSchild, Spacetime};
use crate::spacetime::gh::equations::SYM4;
use crate::spacetime::gh::stencils::{left, right};
use crate::spacetime::gh::{Excision, GhBoundary, GhGrid};
use crate::spacetime::gh::grid::PointKernel;

const K: [f64; 3] = [1.1, 0.7, -0.9];
const OMEGA: f64 = 1.3;

/// φ = cos(k·x − ωt): itself, and ∂_t φ.
fn wave(t: f64, x: [f64; 3]) -> [f64; 2] {
    let s = K[0] * x[0] + K[1] * x[1] + K[2] * x[2] - OMEGA * t;
    [s.cos(), OMEGA * s.sin()]
}

/// β^i of a known metric, from g_0i = γ_ij β^j.
fn shift(st: &dyn Spacetime, t: f64, x: [f64; 3]) -> [f64; 3] {
    let g = st.metric(t, x);
    let m: M4 = std::array::from_fn(|a| std::array::from_fn(|b| g[SYM4[a][b]]));
    let gi = super::equations::inverse(&m).0;
    std::array::from_fn(|i| -gi[0][i + 1] / gi[0][0])
}

/// The fields of the wave on the metric, with q.
fn with_wave(st: &dyn Spacetime, x: [f64; 3]) -> [f64; NF] {
    let [phi, p] = wave(0.0, x);
    let b = shift(st, 0.0, x);
    let s = (0..3).map(|i| b[i] * K[i]).sum::<f64>(); // β^i ∂_i φ = −s sin = −s p/ω
    fields(st, 0.0, x, [phi, p + s * p / OMEGA], MghParams::default().a_tilde)
}

/// df/ds at s = 0, of sixth order.
fn ddiff<const N: usize>(f: impl Fn(f64) -> [f64; N]) -> [f64; N] {
    let d = 1e-2;
    let v = [-3.0, -2.0, -1.0, 1.0, 2.0, 3.0].map(|k| f(k * d));
    std::array::from_fn(|i| (-v[0][i] + 9.0 * v[1][i] - 45.0 * v[2][i] + 45.0 * v[3][i] - 9.0 * v[4][i] + v[5][i]) / (60.0 * d))
}

fn moved(x: [f64; 3], i: usize, s: f64) -> [f64; 3] {
    let mut y = x;
    y[i] += s;
    y
}

/// ∂_t φ and ∂_t q of the wave at x without any grid: the point equations with the derivatives of the known metric and the known wave, and the
/// shift differenced in time by itself.
fn known_rates(st: &KerrSchild, k: &SgbKernel, x: [f64; 3]) -> [f64; 2] {
    let full = |v: &[f64]| -> M4 { std::array::from_fn(|a| std::array::from_fn(|b| v[SYM4[a][b]])) };
    let dg = metric_derivatives(st, 0.0, x);
    let u = with_wave(st, x);
    let [phi, p] = wave(0.0, x);
    let dphi = K.map(|k| -k * p / OMEGA);
    let dp = K.map(|k| k * OMEGA * phi);
    let mut j = Jet { g: full(&u[G..G + 10]), dg: dg.map(|d| full(&d)), ddg: [[[[0.0; 4]; 4]; 4]; 4], dphi: [p, dphi[0], dphi[1], dphi[2]], ddphi: [[0.0; 4]; 4], hh: std::array::from_fn(|a| u[H + a]), dh: [[0.0; 4]; 4] };
    for i in 0..3 {
        let second = [0, 1, 2, 3].map(|c| ddiff(|s| metric_derivatives(st, 0.0, moved(x, i, s))[c]));
        for c in 0..4 {
            j.ddg[i + 1][c] = full(&second[c]);
            j.ddg[c][i + 1] = j.ddg[i + 1][c];
        }
        j.ddphi[0][i + 1] = dp[i];
        j.ddphi[i + 1][0] = dp[i];
        for l in 0..3 {
            j.ddphi[i + 1][l + 1] = -K[i] * K[l] * phi;
        }
        j.dh[i + 1] = ddiff(|s| -> [f64; 4] { let v = with_wave(st, moved(x, i, s)); std::array::from_fn(|a| v[H + a]) });
        for a in 0..4 {
            j.dh[0][a] -= k.velocity[i] * j.dh[i + 1][a];
        }
    }
    let second = second_time_derivatives(&j, k.lambda, 0.0, &k.params).unwrap()[PHI];
    let (b, db) = (shift(st, 0.0, x), ddiff(|s| shift(st, s, x)));
    [p, second - (0..3).map(|i| db[i] * dphi[i] + b[i] * dp[i]).sum::<f64>()]
}

fn kernel(lambda: f64, velocity: [f64; 3]) -> SgbKernel {
    SgbKernel { lambda, params: MghParams { kappa: -1.0, ..Default::default() }, velocity, scalar: ScalarScheme::Upwind }
}

/// The RMS error of both rates.
fn rms(errors: &[[f64; 2]]) -> [f64; 2] {
    [0, 1].map(|k| (errors.iter().map(|e| e[k] * e[k]).sum::<f64>() / errors.len() as f64).sqrt())
}

/// T1: the rates of φ and q are of fourth order around a spinning hole that moves, so that the shift changes in time, without and with
/// the coupling.
#[test]
fn both_rates_are_of_fourth_order_around_a_moving_hole() {
    let st = KerrSchild { mass: 1.0, spin: 0.6, position: [0.0; 3], velocity: [0.2, 0.1, 0.05] };
    let directions = [[1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, 1.0], [0.6, 0.64, 0.48], [-0.48, 0.6, -0.64], [0.64, -0.48, -0.6]];
    let points: Vec<[f64; 3]> = [1.4, 1.9, 2.7, 4.0].iter().flat_map(|r| directions.map(|d| d.map(|v: f64| r * v))).collect();
    // the term with ∂_t β must matter here, or its sign would not be seen
    let moving = points.iter().map(|x| ddiff(|s| shift(&st, s, *x)).iter().map(|v| v.abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
    assert!(moving > 0.01, "{moving}");
    for lambda in [0.0, 0.05] {
        let k = kernel(lambda, st.velocity);
        let errors = [0.05, 0.025].map(|h| {
            let all: Vec<[f64; 2]> = points
                .iter()
                .map(|&x0| {
                    let mut g = GhGrid::new(11, h, GhBoundary::Fixed, x0).with_fields(flat());
                    g.fill_with(|x, row| row.copy_from_slice(&with_wave(&st, x)));
                    g.set_shift_term(true);
                    let rates = g.rhs_kernel(&k, 0.0);
                    let at = g.index(5, 5, 5) * NF;
                    let known = known_rates(&st, &k, x0);
                    [rates[at + PHI] - known[0], rates[at + DPHI] - known[1]]
                })
                .collect();
            rms(&all)
        });
        let order = [0, 1].map(|k| (errors[0][k] / errors[1][k]).log2());
        println!("lambda = {lambda}: rms errors of the rates of phi and q {errors:?}, orders {order:.2?}, largest d_t beta {moving:.2}");
        assert!(order.iter().all(|o| (3.7..=4.3).contains(o)), "{order:?}");
    }
}

/// The excised hole of spin 0.6 at rest with the wave.
fn excised(h: f64) -> (KerrSchild, GhGrid) {
    let st = KerrSchild { mass: 1.0, spin: 0.6, position: [0.0; 3], velocity: [0.0; 3] };
    let half = (1.05 / h).ceil() as usize + 8;
    let mut g = GhGrid::new(2 * half + 1, h, GhBoundary::Radiative, [0.0; 3]).with_fields(flat());
    g.fill_with(|x, row| {
        // (inside nothing evolved reads the data)
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        row.copy_from_slice(&if r > 0.95 { with_wave(&st, x) } else { with_wave(&st, [0.95, 0.0, 0.0]) });
    });
    g.set_copy_reach(3).unwrap();
    g.set_shift_term(true);
    g.set_excision(Some(Excision::sphere([0.0; 3], 1.05))).unwrap();
    (st, g)
}

/// T2: where a mixed difference reaches points beside the excised sphere, whose own stencils are one-sided, the rates are still of third order.
#[test]
fn rates_beside_the_copied_points_are_of_third_order() {
    let errors = [0.1, 0.05, 0.025].map(|h| {
        let (st, g) = excised(h);
        let k = kernel(0.0, [0.0; 3]);
        let codes = g.codes().unwrap();
        let n = g.n();
        let mut all = Vec::new();
        for p in (0..g.npts()).filter(|&p| g.active(p) && (0..3).all(|a| left(codes[p], a) == 3 && right(codes[p], a) == 3)) {
            let idx = [p / (n * n), (p / n) % n, p % n];
            if idx.iter().any(|&i| i < 3 || i + 3 >= n) {
                continue;
            }
            let step = [n * n, n, 1];
            let touches = [(0, 1), (0, 2), (1, 2)].iter().any(|&(a, b): &(usize, usize)| {
                [p - 2 * step[a], p - step[a], p + step[a], p + 2 * step[a]].iter().any(|&q| left(codes[q], b) < 2 || right(codes[q], b) < 2)
            });
            if touches {
                let mut row = [0.0; NF];
                k.rhs_along(g.at(idx[0], idx[1], idx[2]), &g.point_derivs(idx[0], idx[1], idx[2], PHI + 1), &g.along_shift(idx, &[PHI, DPHI]), &mut row);
                let known = known_rates(&st, &k, g.point(idx[0], idx[1], idx[2]));
                all.push([row[PHI] - known[0], row[DPHI] - known[1]]);
            }
        }
        println!("h = {h}: {} points, rms errors {:?}", all.len(), rms(&all));
        assert!(all.len() > 20);
        rms(&all)
    });
    for w in errors.windows(2) {
        println!("orders {:.2?}", [0, 1].map(|k| (w[0][k] / w[1][k]).log2()));
    }
    // (from the widest spacing to the finest: the points differ at each spacing, so that the order of one pair wanders)
    let order = [0, 1].map(|k| (errors[0][k] / errors[2][k]).log2() / 2.0);
    println!("from h = 0.1 to 0.025: orders {order:.2?}");
    assert!(order.iter().all(|&o| o >= 3.0), "{order:?}");
}

/// T3: no evolved point reads an excised one: with NaN there all its rates keep every bit.
#[test]
fn excised_points_are_never_read() {
    let (_, mut g) = excised(0.1);
    let k = kernel(0.05, [0.0; 3]);
    let before = g.rhs_kernel(&k, 0.5);
    let out: Vec<usize> = (0..g.npts()).filter(|&p| !g.active(p)).collect();
    for p in &out {
        g.raw_mut()[p * NF..(p + 1) * NF].fill(f64::NAN);
    }
    let after = g.rhs_kernel(&k, 0.5);
    let mut same = 0;
    for p in (0..g.npts()).filter(|&p| g.active(p)) {
        for f in p * NF..(p + 1) * NF {
            assert!(before[f].is_finite() && before[f].to_bits() == after[f].to_bits(), "point {p}, field {}", f - p * NF);
            same += 1;
        }
    }
    println!("{} points excised, {same} rates the same", out.len());
    assert!(out.len() > 1000);
}

/// T4: the differences lean to where the shift points, with the weights −3, −10, 18, −6, 1 over 12h; the second differences of φ carry
/// γ^ij alone, whatever the shift.
#[test]
fn the_differences_lean_along_the_shift() {
    let (n, h) = (12usize, 1.0 / 12.0); // 12h = 1
    let lean = |o: i64, sign: f64| match o * sign as i64 {
        -1 => -3.0 * sign,
        0 => -10.0 * sign,
        1 => 18.0 * sign,
        2 => -6.0 * sign,
        3 => sign,
        _ => 0.0,
    };
    for b in [[0.25, 0.5, -0.25], [-0.5, 0.25, 1.5]] {
        let b2: f64 = b.iter().map(|v| v * v).sum();
        for field in [PHI, DPHI] {
            let mut g = GhGrid::new_box([n; 3], h).with_fields(flat());
            g.fill_with(|_, row| {
                row.copy_from_slice(&flat());
                row[0] = -1.0 + b2;
                row[1..4].copy_from_slice(&b);
            });
            let one = g.index(6, 6, 6) * NF + field;
            g.raw_mut()[one] = 1.0;
            let rates = g.rhs_kernel(&SgbKernel { params: MghParams::default(), ..kernel(0.0, [0.0; 3]) }, 0.0);
            for a in 0..3 {
                for o in -5i64..=5 {
                    // the point that sees the 1 at the offset o along a
                    let mut i = [6i64; 3];
                    i[a] -= o;
                    let at = g.index(i[0] as usize, i[1] as usize, i[2] as usize) * NF;
                    let first: f64 = if o == 0 { (0..3).map(|c| b[c].abs() * -10.0).sum() } else { b[a] * lean(o, b[a].signum()) };
                    let second = match o.abs() {
                        0 => -90.0,
                        1 => 16.0,
                        2 => -1.0,
                        _ => 0.0,
                    } * 12.0;
                    let (of_phi, of_q) = (rates[at + PHI], rates[at + DPHI]);
                    if field == PHI {
                        assert_eq!(of_phi, first, "phi, axis {a}, offset {o}, shift {b:?}");
                        assert!((of_q - second).abs() < 1e-10, "second difference, axis {a}, offset {o}: {of_q} {second}");
                    } else {
                        assert!((of_q - first).abs() < 1e-12, "q, axis {a}, offset {o}: {of_q} {first}");
                        assert_eq!(of_phi, if o == 0 { 1.0 } else { 0.0 });
                    }
                }
            }
        }
    }
}

/// A grid whose points beside the excised sphere lack the three evolved points is refused with the reason.
#[test]
fn a_grid_without_the_points_is_refused() {
    let (_, mut g) = excised(0.1);
    assert!(g.admits_along_shift().is_ok());
    g.set_copy_reach(2).unwrap();
    assert!(g.admits_along_shift().unwrap_err().contains("copy reach of 3"));
    g.set_copy_reach(3).unwrap();
    g.set_copy_rhs(false).unwrap();
    assert!(g.admits_along_shift().is_err());
}
