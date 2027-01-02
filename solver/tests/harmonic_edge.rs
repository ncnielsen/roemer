//! The constraint-preserving outer edge of a generalized harmonic grid, as a limited option: part C of `verification/harmonic-edge/PLAN.md`.
//! C1 noise, C2 a violation of the constraints, C3 a wave, C4 the growth that the linear matrix has. The long ones are `ignored`.

use roemer_core::spacetime::gh::data::add_noise;
use roemer_core::spacetime::gh::equations::{G, Q};
use roemer_core::spacetime::gh::{GhBoundary, GhGrid, GhParams, NF};

#[path = "common/teukolsky.rs"]
mod teukolsky;
use teukolsky::teukolsky_h;

const AMPLITUDE: f64 = 1e-6;
const DISSIPATION: f64 = 0.1;
/// Constraint damping of 1/M in half widths of the cube, with the edge at 32M.
const DAMPING: f64 = 32.0;
const PRESERVING: GhBoundary = GhBoundary::ConstraintPreserving;

/// Flat space in coordinates that move with the shift β.
fn flat(beta: [f64; 3]) -> [f64; NF] {
    let mut u = [0.0; NF];
    u[G] = beta.iter().map(|b| b * b).sum::<f64>() - 1.0;
    u[G + 1..G + 4].copy_from_slice(&beta);
    [4, 7, 9].iter().for_each(|k| u[G + k] = 1.0);
    u
}

fn square(x: [f64; 3]) -> f64 {
    x.iter().map(|x| x * x).sum()
}

fn inside(x: [f64; 3]) -> bool {
    square(x) <= 2.5 * 2.5
}

/// √⟨Σ_ab (ψ_ab − exact)²⟩ over the points with `keep`.
fn error(g: &GhGrid, keep: impl Fn([f64; 3]) -> bool, exact: impl Fn([f64; 3]) -> [f64; NF]) -> f64 {
    let n = g.n();
    let (mut sum, mut points) = (0.0, 0usize);
    for p in 0..g.npts() {
        let at = [p / (n * n), (p / n) % n, p % n];
        let x = g.point(at[0], at[1], at[2]);
        if keep(x) {
            let (u, e) = (g.at(at[0], at[1], at[2]), exact(x));
            sum += (G..G + 10).map(|c| (u[c] - e[c]).powi(2)).sum::<f64>();
            points += 1;
        }
    }
    (sum / points as f64).sqrt()
}

/// Steps to `t_end` and gives `look` the grid at about every `every`, the start included.
fn run(g: &mut GhGrid, (gamma0, courant): (f64, f64), t_end: f64, every: f64, mut look: impl FnMut(f64, &GhGrid)) {
    let dt = courant * g.h();
    let (steps, gap) = ((t_end / dt).round() as usize, ((every / dt).round() as usize).max(1));
    let params = GhParams { gamma0, ..GhParams::default() };
    look(0.0, g);
    for k in 1..=steps {
        g.step_rk4(dt, &params, DISSIPATION);
        if k % gap == 0 || k == steps {
            look(k as f64 * dt, g);
        }
    }
}

/// The shift (0.3, 0.2, 0.1) of the linear matrix, made `size` long.
fn shift(size: f64) -> [f64; 3] {
    [0.3, 0.2, 0.1].map(|b: f64| b * size / 0.14f64.sqrt())
}

/// A cube [−1, 1]³ of `n` points a side with flat space in shifted coordinates, held at the edge, and noise of ±10⁻¹⁰.
fn noisy(n: usize, beta: [f64; 3]) -> GhGrid {
    let mut g = GhGrid::new(n, 2.0 / (n - 1) as f64, PRESERVING, [0.0; 3]);
    g.fill(|_| flat(beta));
    g.hold_edge();
    add_noise(g.raw_mut(), 1);
    g
}

/// C1: with damping and a shift of 0.06 noise does not grow from 10 to 40 crossings.
#[test]
#[ignore = "minutes on one thread"]
fn noise_does_not_grow_at_the_harmonic_edge() {
    let beta = shift(0.06);
    let mut g = noisy(21, beta);
    let mut worst = vec![0.0f64; 40];
    run(&mut g, (DAMPING, 0.08), 80.0, 0.1, |t, g| {
        let k = ((t / 2.0 - 1e-9).max(0.0) as usize).min(39);
        worst[k] = worst[k].max(error(g, |_| true, |_| flat(beta)));
    });
    println!("C1: largest error at 1, 10, 20, 30, 40 crossings {:.2e}, {:.2e}, {:.2e}, {:.2e}, {:.2e}", worst[0], worst[9], worst[19], worst[29], worst[39]);
    // (1e-14: the rounding of numbers near 1)
    assert!(worst[10..].iter().all(|w| *w <= worst[9].max(1e-14)), "C1 missed: {worst:?}");
}

/// C2: at most 5 % of a violation of the constraints is left after 10 half widths. The damping takes it away, not the edge: with little
/// damping most of it is still there.
#[test]
#[ignore = "minutes on one thread"]
fn damping_removes_a_violation_at_the_harmonic_edge() {
    let left = |gamma0: f64, courant: f64| {
        let n = 21;
        let h = 2.0 / (n - 1) as f64;
        let mut g = GhGrid::new(n, h, PRESERVING, [0.0; 3]);
        g.fill(|_| flat(shift(0.06)));
        g.hold_edge();
        g.fill(|x| {
            let mut u = flat(shift(0.06));
            let v = AMPLITUDE * (-square([x[0] - 0.125, x[1] - 0.075, x[2]]) / (0.3 * 0.3)).exp();
            u[Q] = v;
            u[Q + 4] = v;
            u
        });
        let params = GhParams { gamma0, ..GhParams::default() };
        let first = g.constraint_rms(&params, |_| true);
        let mut last = 0.0;
        run(&mut g, (gamma0, courant), 10.0, 0.5, |_, g| last = g.constraint_rms(&params, |_| true));
        last / first
    };
    let (damped, hardly) = (left(DAMPING, 0.08), left(0.01, 0.1));
    println!("C2: left after 10 half widths: {damped:.3e} with gamma0 = 1/M, {hardly:.3e} with almost none");
    assert!(damped <= 0.05, "C2 missed: {damped}");
}

/// C4: noise grows at the rate of the linear matrix where that has a growing mode: 11 points, γ₀ = 1, the shift (0.3, 0.2, 0.1), rate 0.02685
/// (`penalty.py 1 11 1 1`). A run file with so strong a shift is refused.
#[test]
#[ignore = "minutes on one thread"]
fn noise_grows_as_the_matrix_says() {
    let beta = [0.3, 0.2, 0.1];
    let mut g = noisy(11, beta);
    let mut seen = Vec::new();
    run(&mut g, (1.0, 0.1), 240.0, 40.0, |t, g| seen.push((t, error(g, |_| true, |_| flat(beta)))));
    let rates: Vec<f64> = seen.windows(2).skip(1).map(|w| (w[1].1 / w[0].1).ln() / (w[1].0 - w[0].0)).collect();
    println!("C4: {seen:?}, rates {rates:?}");
    let rate = rates[rates.len() - 1];
    assert!((rate / 0.02685 - 1.0).abs() <= 0.1, "C4 missed: {rate}");
}

/// The rates of a small random disturbance are those of the linear matrix, number by number: EDGE_MATRIX is a file of `penalty_hole.py vector`
/// (11 points, γ₀ = 1, the shift (0.3, 0.2, 0.1)): the disturbance of ψ and Q and the matrix times it, components first, as 64-bit floats.
#[test]
#[ignore = "needs a file of penalty_hole.py"]
fn the_rates_are_those_of_the_matrix() {
    const N: usize = 11;
    const SMALL: f64 = 1e-6;
    let bytes = std::fs::read(std::env::var("EDGE_MATRIX").unwrap()).unwrap();
    let values: Vec<f64> = bytes.chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect();
    let (z, want) = values.split_at(20 * N * N * N);
    let params = GhParams { gamma0: 1.0, ..GhParams::default() };
    let rates = |sign: f64| {
        let mut g = GhGrid::new(N, 0.2, PRESERVING, [0.0; 3]);
        g.fill(|_| flat([0.3, 0.2, 0.1]));
        g.hold_edge();
        for (p, u) in g.raw_mut().chunks_mut(NF).enumerate() {
            (0..20).for_each(|c| u[c] += sign * SMALL * z[c * N * N * N + p]);
        }
        g.rhs(&params, DISSIPATION)
    };
    let (up, down) = (rates(1.0), rates(-1.0));
    let (mut worst, mut largest) = (0.0f64, 0.0f64);
    for p in 0..N * N * N {
        for c in 0..20 {
            let have = (up[p * NF + c] - down[p * NF + c]) / (2.0 * SMALL);
            worst = worst.max((have - want[c * N * N * N + p]).abs());
            largest = largest.max(have.abs());
        }
    }
    println!("the matrix's rates: largest difference {worst:.1e} of {largest:.1e}");
    assert!(worst < 1e-6 * largest);
}

/// The quadrupole wave at a point; at the centre, where the formula is 0/0, from four points on the x axis (even in x, of degree 6).
fn wave(t: f64, x: [f64; 3]) -> [f64; NF] {
    let mut u = flat([0.0; 3]);
    let near = square(x) < 1e-12;
    for (at, order) in [(G, 0), (Q, 1)] {
        let h: [f64; 6] = if near {
            let f: [[f64; 6]; 4] = std::array::from_fn(|k| teukolsky_h(AMPLITUDE, t, [0.1 * (k + 1) as f64, 0.0, 0.0], order));
            std::array::from_fn(|c| (56.0 * f[0][c] - 28.0 * f[1][c] + 8.0 * f[2][c] - f[3][c]) / 35.0)
        } else {
            teukolsky_h(AMPLITUDE, t, x, order)
        };
        h.iter().zip([4, 5, 6, 7, 8, 9]).for_each(|(h, c)| u[at + c] += h);
    }
    u
}

/// C3: what the edge at ±4 does to a wave, the difference from a run with the edge at ±6 at the same points within r = 2.5 while 6 ≤ t ≤ 9, when
/// the wave's reflection is inside and nothing from the far edge is. A condition for a wave in one direction reflects a little of any other, so
/// this difference has a limit that is not zero; the order is that in which it goes to its limit.
#[test]
#[ignore = "long: for a machine with many threads"]
fn a_wave_leaves_the_harmonic_edge_to_second_order() {
    let times = [6.0, 7.0, 8.0, 9.0];
    // the differences at the points of the coarsest grid
    let difference = |fine: usize| -> Vec<f64> {
        let h = 1.0 / (3 * fine) as f64;
        let states = [4, 6].map(|half: usize| {
            let n = 2 * half * 3 * fine + 1;
            let mut g = GhGrid::new(n, h, PRESERVING, [0.0; 3]);
            g.fill(|x| wave(0.0, x));
            let mut kept = Vec::new();
            run(&mut g, (1.0, 0.1), 9.0, 1.0, |t, g| {
                if times.iter().all(|s| (s - t).abs() > 1e-6) {
                    return;
                }
                for p in 0..25 * 25 * 25 {
                    let at = [p / 625, (p / 25) % 25, p % 25].map(|i| ((half * 3 + i) as isize - 12) as usize * fine);
                    if inside(g.point(at[0], at[1], at[2])) {
                        kept.extend_from_slice(&g.at(at[0], at[1], at[2])[G..G + 10]);
                    }
                }
            });
            kept
        });
        states[0].iter().zip(&states[1]).map(|(a, b)| (a - b) / AMPLITUDE).collect()
    };
    let rms = |v: &[f64]| (v.iter().map(|v| v * v).sum::<f64>() / (v.len() / 10) as f64).sqrt();
    let apart = |a: &[f64], b: &[f64]| rms(&a.iter().zip(b).map(|(a, b)| a - b).collect::<Vec<_>>());
    let all = [1, 2, 4].map(difference);
    let order = (apart(&all[0], &all[1]) / apart(&all[1], &all[2])).log2();
    println!("C3: what the edge does, over the amplitude: {:.4e}, {:.4e}, {:.4e}; order {order:.2}", rms(&all[0]), rms(&all[1]), rms(&all[2]));
    assert!(order >= 1.8, "C3 missed: {order}");
}

/// The measures on small grids: a shifted flat space that is held stays, and the wave's value at the centre joins its neighbours'.
#[test]
fn the_measures_of_the_harmonic_edge() {
    let beta = shift(0.06);
    let mut g = GhGrid::new(13, 1.0 / 6.0, PRESERVING, [0.0; 3]);
    g.fill(|_| flat(beta));
    g.hold_edge();
    assert!((g.edge_shift() - 0.06).abs() < 1e-12);
    run(&mut g, (1.0, 0.1), 0.5, 0.5, |_, g| assert!(error(g, |_| true, |_| flat(beta)) < 1e-13));

    let (centre, near) = (wave(0.3, [0.0; 3]), wave(0.3, [0.02, 0.0, 0.0]));
    let size = (0..20).map(|c| (centre[c] - flat([0.0; 3])[c]).abs()).fold(0.0, f64::max);
    let step = (0..20).map(|c| (centre[c] - near[c]).abs()).fold(0.0, f64::max);
    assert!(step < 1e-2 * size, "{step:e} beside {size:e}");
}
