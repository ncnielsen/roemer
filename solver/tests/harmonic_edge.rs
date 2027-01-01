//! Checks N, W and V of `verification/harmonic-edge/PLAN.md`: noise, a gravitational wave and a constraint violation at the outer edge of
//! a generalized harmonic grid. The long ones are `ignored`; their commands are in `run.sh` there. Each prints the numbers of every edge in
//! [`EDGES`] and judges the constraint-preserving one.

use roemer_core::spacetime::gh::data::add_noise;
use roemer_core::spacetime::gh::equations::{G, H, Q};
use roemer_core::spacetime::gh::grid::EdgeWave;
use roemer_core::spacetime::gh::{GhBoundary, GhGrid, GhParams, NF};

#[path = "common/teukolsky.rs"]
mod teukolsky;
use teukolsky::teukolsky_h;

const AMPLITUDE: f64 = 1e-6;
const COURANT: f64 = 0.25;
const DISSIPATION: f64 = 0.1;
/// The edges that are compared. "new" is the constraint-preserving one with Ψ₀ for the wave's part, "metric" the same with the condition on
/// the metric, the other choice of check W.
const EDGES: [(&str, GhBoundary); 4] = [
    ("held", GhBoundary::Fixed),
    ("plain", GhBoundary::Radiative),
    ("new", GhBoundary::ConstraintPreserving),
    ("metric", GhBoundary::ConstraintPreserving),
];

fn grid(name: &str, edge: GhBoundary, n: usize, h: f64) -> GhGrid {
    let mut g = GhGrid::new(n, h, edge, [0.0; 3]);
    if name == "metric" {
        g.set_edge_wave(EdgeWave::Metric);
    }
    g
}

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
fn run(g: &mut GhGrid, gamma0: f64, t_end: f64, every: f64, mut look: impl FnMut(f64, &GhGrid)) {
    let dt = COURANT * g.h();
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

/// Noise of ±10⁻¹⁰ on flat space in [−1, 1]³: the largest error in each of the `crossings` crossings.
fn noise(n: usize, (name, edge): (&str, GhBoundary), beta: [f64; 3], gamma0: f64, crossings: usize) -> Vec<f64> {
    let mut g = grid(name, edge, n, 2.0 / (n - 1) as f64);
    g.fill(|_| flat(beta));
    if edge == GhBoundary::ConstraintPreserving {
        g.hold_edge(&GhParams { gamma0, ..GhParams::default() });
    }
    add_noise(g.raw_mut(), 1);
    let mut worst = vec![0.0f64; crossings];
    run(&mut g, gamma0, 2.0 * crossings as f64, 0.1, |t, g| {
        let k = ((t / 2.0 - 1e-9).max(0.0) as usize).min(crossings - 1);
        worst[k] = worst[k].max(error(g, |_| true, |_| flat(beta)));
    });
    worst
}

/// N1 and N2: the end over the value at 10 crossings, and the largest of the last quarter over that of the third.
fn growth(worst: &[f64]) -> (f64, f64) {
    let n = worst.len();
    let largest = |r: std::ops::Range<usize>| worst[r].iter().fold(0.0f64, |a, b| a.max(*b));
    (worst[n - 1] / worst[9], largest(3 * n / 4..n) / largest(n / 2..3 * n / 4))
}

/// One case of check N, printed; whether N1 and N2 are met.
fn judged_noise(n: usize, edge: (&str, GhBoundary), beta: [f64; 3], gamma0: f64) -> bool {
    let worst = noise(n, edge, beta, gamma0, 100);
    let (end, last) = growth(&worst);
    let good = end <= 10.0 && last <= 1.2;
    println!(
        "N {}, shift {beta:?}, gamma0 = {gamma0}, n = {n}: at 1, 10, 50, 100 crossings {:.2e}, {:.2e}, {:.2e}, {:.2e}; end/10 {end:.3} (at most 10), last/third quarter {last:.3} (at most 1.2)  {}",
        edge.0, worst[0], worst[9], worst[49], worst[99], if good { "met" } else { "MISSED" }
    );
    good
}

/// The four cases of check N on 17 points for the new edge alone.
#[test]
#[ignore = "long on one thread"]
fn noise_at_the_smallest_size() {
    let missed: Vec<String> = [[0.0; 3], [0.3, 0.2, 0.1]]
        .iter()
        .flat_map(|&beta| [0.0, 1.0].map(|gamma0| (beta, gamma0)))
        .filter(|&(beta, gamma0)| !judged_noise(17, ("new", GhBoundary::ConstraintPreserving), beta, gamma0))
        .map(|case| format!("{case:?}"))
        .collect();
    assert!(missed.is_empty(), "missed: {missed:?}");
}

#[test]
#[ignore = "long: for a machine with many threads (verification/harmonic-edge/run.sh tests)"]
fn noise_at_the_harmonic_edge() {
    let mut missed = Vec::new();
    for (name, edge) in EDGES {
        for beta in [[0.0; 3], [0.3, 0.2, 0.1]] {
            if edge == GhBoundary::Radiative && beta != [0.0; 3] {
                continue; // (it pulls the fields to flat space without a shift)
            }
            for gamma0 in [0.0, 1.0] {
                for n in [17, 25] {
                    let good = judged_noise(n, (name, edge), beta, gamma0);
                    if name == "new" && !good {
                        missed.push(format!("{beta:?} {gamma0} {n}"));
                    }
                }
            }
        }
    }
    assert!(missed.is_empty(), "missed: {missed:?}");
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

/// (E, C) over the amplitude: the largest for `from` ≤ t ≤ `to`.
fn wave_leaves(n: usize, (name, edge): (&str, GhBoundary), from: f64, to: f64) -> (f64, f64) {
    let mut g = grid(name, edge, n, 8.0 / (n - 1) as f64);
    g.fill(|x| wave(0.0, x));
    let params = GhParams::default();
    let (mut e, mut c) = (0.0f64, 0.0f64);
    run(&mut g, 0.0, to, 0.25, |t, g| {
        if t >= from - 1e-9 {
            e = e.max(error(g, inside, |x| wave(t, x)));
            c = c.max(g.constraint_rms(&params, inside));
        }
    });
    (e / AMPLITUDE, c / AMPLITUDE)
}

#[test]
#[ignore = "long: for a machine with many threads (verification/harmonic-edge/run.sh tests)"]
fn a_wave_leaves_the_harmonic_edge() {
    let sizes = [33, 49, 65];
    let found: Vec<(&str, Vec<(f64, f64)>)> = EDGES
        .iter()
        .map(|&(name, edge)| {
            let all: Vec<(f64, f64)> = sizes
                .iter()
                .map(|&n| {
                    let (e, c) = wave_leaves(n, (name, edge), 7.0, 12.0);
                    println!("W {name}, n = {n}: E {e:.4e}, C {c:.4e}");
                    (e, c)
                })
                .collect();
            println!("W {name}: C falls at order {:.2} from 49 to 65 points", (all[1].1 / all[2].1).ln() / (64.0f64 / 48.0).ln());
            (name, all)
        })
        .collect();
    let of = |name: &str| found.iter().find(|f| f.0 == name).map(|f| &f.1);
    let Some(new) = of("new") else { return };
    let (held, plain) = (of("held").unwrap(), of("plain").unwrap());
    let order = (new[1].1 / new[2].1).ln() / (64.0f64 / 48.0).ln();
    let metric = of("metric").unwrap();
    println!("the choice for the wave's part: {}", if new[2].0 < metric[2].0 / 1.1 { "Weyl scalar" } else { "metric" });
    let marks = [
        ("W1", order >= 3.0),
        ("W2", new[2].1 <= 0.2 * plain[2].1 && new[2].1 <= 0.2 * held[2].1),
        ("W3", new[2].0 <= plain[2].0 && new[2].0 <= 0.2 * held[2].0),
    ];
    marks.iter().for_each(|(m, good)| println!("{m} {}", if *good { "met" } else { "MISSED" }));
    assert!(marks.iter().all(|m| m.1), "{marks:?}");
}

/// A violation of the constraints: the largest C_a for `from` ≤ t ≤ `to` over its first value, over the points that every edge evolves.
fn violation(n: usize, (name, edge): (&str, GhBoundary), from: f64, to: f64) -> f64 {
    let h = 8.0 / (n - 1) as f64;
    let mut g = grid(name, edge, n, h);
    g.fill(|x| {
        let mut u = flat([0.0; 3]);
        let v = AMPLITUDE * (-square([x[0] - 0.5, x[1] - 0.3, x[2]]) / (0.7 * 0.7)).exp();
        u[Q] = v;
        u[Q + 4] = v;
        debug_assert!(u[H..].iter().all(|h| *h == 0.0));
        u
    });
    let params = GhParams::default();
    let keep = |x: [f64; 3]| x.iter().all(|x| x.abs() < 4.0 - 2.5 * h);
    let first = g.constraint_rms(&params, keep);
    let mut most = 0.0f64;
    run(&mut g, 0.0, to, 0.25, |t, g| {
        if t >= from - 1e-9 {
            most = most.max(g.constraint_rms(&params, keep));
        }
    });
    most / first
}

#[test]
#[ignore = "long: for a machine with many threads (verification/harmonic-edge/run.sh tests)"]
fn a_violation_meets_the_harmonic_edge() {
    let mut last = Vec::new();
    for (name, edge) in EDGES {
        for n in [33, 49] {
            let left = violation(n, (name, edge), 10.0, 16.0);
            println!("V {name}, n = {n}: C_a left {left:.4e} of its start");
            if n == 49 {
                last.push((name, left));
            }
        }
    }
    let of = |name: &str| last.iter().find(|l| l.0 == name).map(|l| l.1);
    let Some(new) = of("new") else { return };
    let marks = [("V1", new <= 0.1 * of("held").unwrap()), ("V2", new <= of("plain").unwrap())];
    marks.iter().for_each(|(m, good)| println!("{m} {}", if *good { "met" } else { "MISSED" }));
    assert!(marks.iter().all(|m| m.1), "{marks:?}");
}

/// The measures themselves, on small grids: a shifted flat space stays to the last bit, the centre's value joins its neighbours', the wave has
/// left by t = 7, and a start without violation has only the error of the differences.
#[test]
fn the_measures_of_the_harmonic_edge() {
    let beta = [0.3, 0.2, 0.1];
    let mut g = GhGrid::new(13, 1.0 / 6.0, GhBoundary::Fixed, [0.0; 3]);
    g.fill(|_| flat(beta));
    run(&mut g, 1.0, 0.5, 0.5, |_, g| assert!(error(g, |_| true, |_| flat(beta)) < 1e-14));

    let (centre, near) = (wave(0.3, [0.0; 3]), wave(0.3, [0.02, 0.0, 0.0]));
    let size = (G..H).map(|c| (centre[c] - flat([0.0; 3])[c]).abs()).fold(0.0, f64::max);
    let step = (G..H).map(|c| (centre[c] - near[c]).abs()).fold(0.0, f64::max);
    assert!(step < 1e-2 * size, "{step:e} beside {size:e}");

    let peak = |t: f64| {
        (0..25).map(|k| wave(t, [0.0, 0.0, 0.1 * k as f64 + 0.05])).map(|u| (u[G + 9] - 1.0).abs()).fold(0.0, f64::max)
    };
    assert!(peak(7.0) < 1e-3 * peak(0.3), "{:e} beside {:e}", peak(7.0), peak(0.3));

    let c = |n: usize| {
        let mut g = GhGrid::new(n, 8.0 / (n - 1) as f64, GhBoundary::Fixed, [0.0; 3]);
        g.fill(|x| wave(0.3, x));
        g.constraint_rms(&GhParams::default(), inside) / AMPLITUDE
    };
    let (coarse, fine) = (c(33), c(65));
    println!("C of the exact wave at t = 0.3, 33 and 65 points: {coarse:.3e}, {fine:.3e}, order {:.2}", (coarse / fine).log2());
    assert!((coarse / fine).log2() > 3.5);

    let worst = noise(13, ("held", GhBoundary::Fixed), [0.0; 3], 1.0, 2);
    assert!(worst[0] > 1e-11 && worst[1] < 1e-8, "{worst:?}");
    for name in ["new", "metric"] {
        let worst = noise(13, (name, GhBoundary::ConstraintPreserving), [0.3, 0.2, 0.1], 1.0, 2);
        println!("{name}: {worst:?}");
        assert!(worst[1] < 1e-8, "{name}: {worst:?}");
    }
}

/// Diagnostic: how fast noise grows, and where: EDGE_CASES = "name n gamma0 dissipation crossings shift;…".
#[test]
#[ignore = "diagnostic"]
fn growth_of_noise() {
    for case in std::env::var("EDGE_CASES").unwrap().split(';') {
        let w: Vec<&str> = case.split_whitespace().collect();
        let num = |k: usize| w[k].parse::<f64>().unwrap();
        let (name, n, gamma0, sigma, t_end, beta) = (w[0], num(1) as usize, num(2), num(3), 2.0 * num(4), [num(5), 0.0, 0.0]);
        let edge = EDGES.iter().find(|e| e.0 == name).unwrap().1;
        let params = GhParams { gamma0, ..GhParams::default() };
        let mut g = grid(name, edge, n, 2.0 / (n - 1) as f64);
        g.fill(|_| flat(beta));
        if edge == GhBoundary::ConstraintPreserving {
            g.hold_edge(&params);
        }
        add_noise(g.raw_mut(), 1);
        let dt = COURANT * g.h();
        let steps = (t_end / dt).round() as usize;
        let mut said = String::new();
        let mut before = 0.0f64;
        for k in 1..=steps {
            g.step_rk4(dt, &params, sigma);
            if k % (steps / 8) == 0 {
                let e = error(&g, |_| true, |_| flat(beta));
                said += &format!(" {e:.1e} ({:+.3})", (e / before).ln() / (dt * (steps / 8) as f64));
                before = e;
            }
        }
        let c = g.constraint_rms(&params, |_| true);
        println!("{case}: rms and rate{said}; constraint {c:.1e}");
        // by component, and by kind of place
        let (mut parts, mut places) = ([0.0f64; 10], [[0.0f64; 2]; 5]);
        for p in 0..g.npts() {
            let at = [p / (n * n), (p / n) % n, p % n];
            let u = g.at(at[0], at[1], at[2]);
            let all: [f64; 10] = std::array::from_fn(|c| (u[c] - flat(beta)[c]).powi(2));
            (0..10).for_each(|c| parts[c] += all[c]);
            let kind = if at.iter().all(|&i| i >= 3 && i + 3 < n) { 4 } else { at.iter().filter(|&&i| i == 0 || i + 1 == n).count() };
            places[kind][0] += all.iter().sum::<f64>();
            places[kind][1] += 1.0;
        }
        println!("   components {:?}", parts.map(|v| format!("{:.1e}", (v / g.npts() as f64).sqrt())));
        println!("   layers 2 and 3, faces, edges, corners, inside {:?}", places.map(|[v, k]| format!("{:.1e}", (v / k).sqrt())));
        // along the x axis and the diagonal: g_tt and g_xx
        let m = n / 2;
        for (c, what) in [(0, "tt"), (4, "xx"), (5, "xy")] {
            let line = |f: &dyn Fn(usize) -> [usize; 3]| (0..n).map(|i| f(i)).map(|i| format!("{:+.1e}", g.at(i[0], i[1], i[2])[c] - flat(beta)[c])).collect::<Vec<_>>().join(" ");
            println!("   {what} on the axis {}\n      on the diagonal {}", line(&|i| [i, m, m]), line(&|i| [i, i, i]));
        }
    }
}
