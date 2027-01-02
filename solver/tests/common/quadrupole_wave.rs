//! The linear quadrupole wave regular at the origin (Teukolsky 1982) through the join of two boxes, in Z4c with the lapse and shift at rest, for which it
//! solves the equations: for `tests/join_order_wave.rs` and `tests/join_edges_waves.rs`.
#![allow(dead_code)]

use roemer_core::cce::analytic::teukolsky_metric;
use roemer_core::mesh::join::{Edges, JoinOrder};
use roemer_core::mesh::grid::BAND;
use roemer_core::mesh::refinement_tree::RefinedTree;
use roemer_core::spacetime::z4c::{Gauge, Z4cParams, Z_GT, Z_THETA};
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

const AMP: f64 = 1e-6;
const TAU: f64 = 1.5;

/// The metric at time `t`, about a centre that is on no point of a grid of spacing `h` or 2 h (the formula is 0/0 there).
fn metric(t: f64, x: [f64; 3], h: f64) -> [f64; 6] {
    teukolsky_metric(AMP, TAU, t, x.map(|v| v + 0.5 * h), true).0
}

/// Largest and rms errors of the metric and of Θ (which is 0), over the largest |h_ij| there: in the finer box, in its outermost 6 points inside the
/// band, and in the coarser box round it out to 1.5 further.
#[derive(Debug, Default, Clone, Copy)]
pub struct Errors {
    pub metric: [f64; 2],
    pub theta: [f64; 2],
}

/// Two boxes of half-widths about 7.2 and 3.2, the finer with half of the spacing `h`, at each of the `times`; the wave's crest passes the join at about t = 3.
pub fn run(h: f64, join: JoinOrder, times: &[f64]) -> Vec<[Errors; 3]> {
    let mut t = boxes(h, 0.0);
    t.set_join_order(join).unwrap();
    let params = params();
    let dt = 0.25 * h;
    let mut all = Vec::new();
    for time in times {
        while t.t < time - 0.5 * dt {
            t.step(dt, &params, 0.0);
        }
        all.push(errors(&t, 0.5 * h));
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

fn params() -> Z4cParams {
    Z4cParams::default().with_damping(0.0, 0.0).with_gauge(Gauge::frozen())
}

/// The boxes of [`run`] with the wave at time `start`.
fn boxes(h: f64, start: f64) -> RefinedTree {
    let half = |w: f64, h: f64| 4 * (w / (2.0 * h)).round() as usize + 1;
    let grid = |n, h| Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    let mut t = RefinedTree::new(vec![vec![(grid(half(7.2, h), h), [0.0; 3])], vec![(grid(half(3.2, 0.5 * h), 0.5 * h), [0.0; 3])]]).unwrap();
    let hf = 0.5 * h;
    t.fill_from_adm(|x| {
        // K_ij = -1/2 d_t h_ij by differences of eighth order
        let (e, mut k) = (1e-3, [0.0; 6]);
        for (j, c) in [4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0].iter().enumerate() {
            let s = (j + 1) as f64 * e;
            let (p, m) = (metric(start + s, x, hf), metric(start - s, x, hf));
            (0..6).for_each(|i| k[i] -= 0.5 * c * (p[i] - m[i]) / e);
        }
        (metric(start, x, hf), k, 1.0, [0.0; 3])
    });
    t
}

/// The largest and the rms error of the metric at the join, over the largest |h_ij| there, the larger of those at the `times`: in the outermost six
/// points that the finer box computes itself, and in the six points of the coarser one that follow outside its face. The boxes are those of
/// [`run`], and the coarser one's state one step before the start is given.
pub fn at_the_join(h: f64, join: JoinOrder, edges: Edges, times: &[f64]) -> [f64; 2] {
    let (dt, hf) = (0.25 * h, 0.5 * h);
    let mut t = boxes(h, 0.0);
    t.set_join_order(join).unwrap();
    t.set_edges(edges).unwrap();
    let before = boxes(h, -dt).levels[0][0].grid.raw().to_vec();
    t.set_older(1, 0, Some(before));
    let mut worst = [0.0f64; 2];
    for time in times {
        while t.t < time - 0.5 * dt {
            t.step(dt, &params(), 0.0);
        }
        let (up, fine) = (&t.levels[0][0].grid, &t.levels[1][0].grid);
        let edge = t.levels[1][0].half_width();
        let (mut largest, mut squares, mut count, mut size) = (0.0f64, 0.0, 0usize, 0.0f64);
        for (g, finer) in [(fine, true), (up, false)] {
            let n = g.n();
            for i in (0..n.pow(3)).map(|p| [p / (n * n), (p / n) % n, p % n]) {
                let x = g.point(i[0], i[1], i[2]);
                let at = match finer {
                    true => (BAND..BAND + 6).contains(&i.iter().map(|&i| i.min(n - 1 - i)).min().unwrap()),
                    false => {
                        let out = x.iter().fold(0.0f64, |m, v| m.max(v.abs())) - edge;
                        out > 1e-9 && out < 6.5 * h
                    }
                };
                if !at {
                    continue;
                }
                let want = metric(t.t, x, hf);
                size = (0..6).fold(size, |m, c| m.max((want[c] - [1.0, 0.0, 0.0, 1.0, 0.0, 1.0][c]).abs()));
                let e = (0..6).fold(0.0f64, |m, c| m.max((g.get(i[0], i[1], i[2], Z_GT + c) - want[c]).abs()));
                largest = if e.is_nan() { f64::INFINITY } else { largest.max(e) };
                squares += e * e;
                count += 1;
            }
        }
        worst = [worst[0].max(largest / size), worst[1].max((squares / count as f64).sqrt() / size)];
    }
    worst
}
