//! The metric at a face from four cells ([`Valencia::four_point`]) against the mean of two: its order on a smooth metric,
//! where it gives the mean, and the first blast wave of Martí & Müller in stretched coordinates, where the metric varies
//! and the exact solution is known.
use super::*;

/// A metric with every component other than zero, and its values at `x`.
fn wavy(x: f64) -> Metric {
    let g = [1.5 + 0.3 * x.sin(), 0.1 * (2.0 * x).cos(), 0.05 * x.sin(), 1.4 + 0.2 * x.cos(), 0.08 * (x + 1.0).sin(), 1.6 - 0.2 * (1.5 * x).sin()];
    Metric { g, gi: crate::spacetime::z4c::inverse(&g), sqrtg: crate::spacetime::z4c::det(&g).sqrt(), alpha: 0.8 + 0.1 * x.sin(), beta: [0.1 * x.cos(), 0.2 * x.sin(), 0.0], ..flat() }
}

fn values(m: &Metric) -> Vec<f64> {
    [&m.g[..], &m.gi[..], &[m.sqrtg, m.alpha], &m.beta[..]].concat()
}

fn short(v: &[f64]) -> String {
    v.iter().map(|v| format!("{v:.3e}")).collect::<Vec<_>>().join(" ")
}

/// The error at a face falls with the fourth power of the spacing, that of the mean with the second.
#[test]
fn four_points_are_of_fourth_order() {
    let error = |h: f64, four: bool| {
        let x = 0.7;
        let m = [-1.5, -0.5, 0.5, 1.5].map(|k| wavy(x + k * h));
        let f = if four { Valencia::four_point([&m[0], &m[1], &m[2], &m[3]]) } else { Valencia::mean(&m[1], &m[2]) };
        values(&f).iter().zip(values(&wavy(x))).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)
    };
    for (four, order) in [(true, 4.0), (false, 2.0)] {
        let e = [0.2, 0.1, 0.05].map(|h| error(h, four));
        let o = [(e[0] / e[1]).log2(), (e[1] / e[2]).log2()];
        println!("four points {four}: errors {}, orders {o:.2?}", short(&e));
        assert!((o[1] - order).abs() < 0.1, "{o:?}");
    }
}

/// On flat space four points give flat space to the last bit; where the cubic is no metric, and where a value is not a
/// number, they give the mean of two.
#[test]
fn four_points_give_the_mean_where_they_give_no_metric() {
    let same = |a: &Metric, b: &Metric| values(a).iter().zip(values(b)).all(|(x, y)| x.to_bits() == y.to_bits());
    let f = flat();
    assert!(same(&Valencia::four_point([&f; 4]), &f));
    // a lapse that falls to 0.01 within two cells: 9 · (0.01 + 0.01) − 2 < 0
    let low = |alpha: f64| Metric { alpha, ..flat() };
    let m = [low(1.0), low(0.01), low(0.01), low(1.0)];
    let four = |m: &[Metric; 4]| Valencia::four_point([&m[0], &m[1], &m[2], &m[3]]);
    assert!(same(&four(&m), &Valencia::mean(&m[1], &m[2])));
    // the same for chi
    let m = [conformal(1.0, 1.0), conformal(100.0, 1.0), conformal(100.0, 1.0), conformal(1.0, 1.0)];
    assert!(same(&four(&m), &Valencia::mean(&m[1], &m[2])));
    let m = [low(f64::NAN), low(1.0), low(0.9), low(1.0)];
    assert!(same(&four(&m), &Valencia::mean(&m[1], &m[2])));
}

/// Flat space in the coordinate x with X = x + 0.3 sin(4πx)/(4π): γ_xx = X'², between 0.49 and 1.69.
const A: f64 = 0.3;
const K: f64 = 4.0 * std::f64::consts::PI;
fn stretch(x: f64) -> (f64, f64, f64) {
    (x + A / K * (K * x).sin(), 1.0 + A * (K * x).cos(), -A * K * (K * x).sin())
}
fn stretched(x: f64) -> Metric {
    let (_, d, dd) = stretch(x);
    let g = [d * d, 0.0, 0.0, 1.0, 0.0, 1.0];
    let mut m = Metric { g, gi: [1.0 / (d * d), 0.0, 0.0, 1.0, 0.0, 1.0], sqrtg: d, ..flat() };
    m.dg[0][0] = 2.0 * d * dd;
    m
}

/// The mean absolute errors of ρ, v and p at t = 0.4.
fn errors(scheme: FluidScheme, n: usize) -> [f64; 3] {
    let (_, g, l, r) = problems()[2];
    let exact = Exact::new(g, l, r);
    let mut line = Line::new(g, scheme, n, 0.0, 1.0, false, |x| if x < 0.5 { [l.rho, 0.0, 0.0, 0.0, l.p] } else { [r.rho, 0.0, 0.0, 0.0, r.p] }).with_metric(0.0, stretched);
    line.run(0.4, 0.2);
    let mut e = [0.0; 3];
    for (i, q) in line.q.iter().enumerate() {
        let (x, d, _) = stretch((i as f64 + 0.5) * line.h);
        let s = exact.state((x - 0.5) / 0.4);
        for (e, (a, b)) in e.iter_mut().zip([(q[0], s.rho), (q[1] * d, s.v), (q[4], s.p)]) {
            *e += (a - b).abs() / n as f64;
        }
    }
    e
}

/// With four points a shock in a varying metric is at most 1.1 times as far from the exact solution as with the mean of
/// two (the criterion of verification/side-by-side/star-at-rest/balance/PLAN.md, check 5), and comes nearer with more cells.
fn blast_wave(schemes: impl IntoIterator<Item = FluidScheme>, cells: &[usize]) {
    let mut worst: f64 = 0.0;
    for s in schemes {
        let mut before = [f64::INFINITY; 3];
        for &n in cells {
            let (two, four) = (errors(s, n), errors(FluidScheme { face_metric: FaceMetric::FourPoint, ..s }, n));
            let ratio: [f64; 3] = std::array::from_fn(|k| four[k] / two[k]);
            println!("{:10} {n:3} cells: rho, v, p: two {}, four {}, ratio {ratio:.3?}", label(&s), short(&two), short(&four));
            worst = ratio.iter().fold(worst, |m, r| m.max(*r));
            assert!((0..3).all(|k| four[k] < before[k]), "{} {n}: {four:?} after {before:?}", label(&s));
            before = four;
        }
    }
    println!("the largest ratio: {worst:.4}");
    assert!(worst <= 1.1, "{worst}");
}

#[test]
fn a_blast_wave_in_stretched_coordinates() {
    let all = all_schemes();
    blast_wave([all[0], all[7]], &[100, 200, 400]);
}

/// Every scheme, up to 800 cells: two minutes on three threads.
#[test]
#[ignore = "slow; the table of verification/side-by-side/star-at-rest/balance/tube.txt"]
fn a_blast_wave_in_stretched_coordinates_with_every_scheme() {
    blast_wave(all_schemes(), &[200, 400, 800]);
}
