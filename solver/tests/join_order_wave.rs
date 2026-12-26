//! `[evolution] join_order` on a wave with a known solution that runs out through the join of two boxes: the linear quadrupole wave regular
//! at the origin (Teukolsky 1982), with the lapse and shift at rest, for which it solves the equations. Measured with 4 and with 6 points.
//!
//! `cargo test --release -p numerical-relativity --test join_order_wave -- --include-ignored --nocapture`

use numerical_relativity::cce::analytic::teukolsky_metric;
use numerical_relativity::mesh::join::JoinOrder;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::{Gauge, Z4cParams, Z_GT, Z_THETA};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

const AMP: f64 = 1e-6;
const TAU: f64 = 1.5;

/// The metric at time `t`, about a centre that is on no point of a grid of spacing `h` or 2 h (the formula is 0/0 there).
fn metric(t: f64, x: [f64; 3], h: f64) -> [f64; 6] {
    teukolsky_metric(AMP, TAU, t, x.map(|v| v + 0.5 * h), true).0
}

/// Largest and rms errors of the metric and of Θ (which is 0), over the largest |h_ij| there: in the finer box, in its outermost 6 points inside the
/// band, and in the coarser box round it out to 1.5 further.
#[derive(Debug, Default, Clone, Copy)]
struct Errors {
    metric: [f64; 2],
    theta: [f64; 2],
}

/// Two boxes of half-widths about 7.2 and 3.2, the finer with half of the spacing `h`, at each of the `times`; the wave's crest passes the join at about t = 3.
fn run(h: f64, join: JoinOrder, times: &[f64]) -> Vec<[Errors; 3]> {
    let half = |w: f64, h: f64| 4 * (w / (2.0 * h)).round() as usize + 1;
    let grid = |n, h| Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    let mut t = RefinedTree::new(vec![vec![(grid(half(7.2, h), h), [0.0; 3])], vec![(grid(half(3.2, 0.5 * h), 0.5 * h), [0.0; 3])]]).unwrap();
    t.set_join_order(join).unwrap();
    let hf = 0.5 * h;
    t.fill_from_adm(|x| {
        // K_ij = -1/2 d_t h_ij by differences of eighth order
        let (e, mut k) = (1e-3, [0.0; 6]);
        for (j, c) in [4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0].iter().enumerate() {
            let s = (j + 1) as f64 * e;
            let (p, m) = (metric(s, x, hf), metric(-s, x, hf));
            (0..6).for_each(|i| k[i] -= 0.5 * c * (p[i] - m[i]) / e);
        }
        (metric(0.0, x, hf), k, 1.0, [0.0; 3])
    });
    let params = Z4cParams::default().with_damping(0.0, 0.0).with_gauge(Gauge::frozen());
    let dt = 0.25 * h;
    let mut all = Vec::new();
    for time in times {
        while t.t < time - 0.5 * dt {
            t.step(dt, &params, 0.0);
        }
        all.push(errors(&t, hf));
    }
    all
}

fn errors(t: &RefinedTree, hf: f64) -> [Errors; 3] {
    let edge = t.levels[1][0].half_width();
    let mut out = [Errors::default(); 3];
    let mut count = [0usize; 3];
    let mut size = 0.0f64;
    for (l, node) in t.levels.iter().enumerate() {
        let (g, n) = (&node[0].grid, node[0].grid.n());
        for i in (0..n.pow(3)).map(|p| [p / (n * n), (p / n) % n, p % n]) {
            let x = g.point(i[0], i[1], i[2]);
            let far = x.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            let regions: &[usize] = match l {
                1 if far > edge - 2.5 * hf => continue,
                1 if far > edge - 8.5 * hf => &[0, 1],
                1 => &[0],
                _ if far <= edge || far > edge + 1.5 => continue,
                _ => &[2],
            };
            let want = metric(t.t, x, hf);
            size = (0..6).fold(size, |m, c| m.max((want[c] - [1.0, 0.0, 0.0, 1.0, 0.0, 1.0][c]).abs()));
            let e = (0..6).fold(0.0f64, |m, c| m.max((g.get(i[0], i[1], i[2], Z_GT + c) - want[c]).abs()));
            let th = g.get(i[0], i[1], i[2], Z_THETA).abs();
            for &r in regions {
                count[r] += 1;
                for (a, v) in [(&mut out[r].metric, e), (&mut out[r].theta, th)] {
                    a[0] = a[0].max(v);
                    a[1] += v * v;
                }
            }
        }
    }
    for (e, c) in out.iter_mut().zip(count) {
        for a in [&mut e.metric, &mut e.theta] {
            *a = [a[0] / size, (a[1] / c as f64).sqrt() / size];
        }
    }
    out
}

const REGIONS: [&str; 3] = ["the finer box", "its points next to the band", "the coarser box round it"];

fn show(h: f64, join: JoinOrder, t: f64, e: &[Errors; 3]) {
    for (name, e) in REGIONS.iter().zip(e) {
        println!("spacing {h}, {join:?}, t = {t}, {name}: metric largest {:.3e} rms {:.3e}; Theta largest {:.3e} rms {:.3e}", e.metric[0], e.metric[1], e.theta[0], e.theta[1]);
    }
}

/// Both orders follow the wave through the join; the orders differ there and hardly elsewhere.
#[test]
fn the_wave_leaves_through_the_join_with_both_orders() {
    let (h, t) = (0.4, 3.0);
    let all = [JoinOrder::Four, JoinOrder::Six].map(|j| run(h, j, &[t])[0]);
    [JoinOrder::Four, JoinOrder::Six].iter().zip(&all).for_each(|(j, e)| show(h, *j, t, e));
    for e in &all {
        assert!(e.iter().all(|e| e.metric[0] < 0.2 && e.metric[0] > 0.0));
    }
    assert_ne!(all[0][1].metric, all[1][1].metric);
}

/// The numbers at two spacings and two times, and the order at which they fall.
#[test]
#[ignore = "a measurement of some minutes"]
fn measure_the_wave_at_two_spacings() {
    let times = [3.0, 5.0];
    for join in [JoinOrder::Four, JoinOrder::Six] {
        let e = [0.4, 0.2].map(|h| run(h, join, &times));
        for (k, t) in times.iter().enumerate() {
            show(0.4, join, *t, &e[0][k]);
            show(0.2, join, *t, &e[1][k]);
            for (r, name) in REGIONS.iter().enumerate() {
                let rate = |a: [f64; 2], b: [f64; 2]| [(a[0] / b[0]).log2(), (a[1] / b[1]).log2()];
                let (a, b) = (&e[0][k][r], &e[1][k][r]);
                println!("{join:?}, t = {t}, {name}: falls as h^ metric {:.2?}, Theta {:.2?} (largest, rms)", rate(a.metric, b.metric), rate(a.theta, b.theta));
            }
        }
    }
}
