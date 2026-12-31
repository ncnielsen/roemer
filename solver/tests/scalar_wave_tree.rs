//! A second kind of grid in the refinement boxes: the scalar wave equation u̇ = v, v̇ = ∇²u, two fields per point, written here as a program
//! outside the crate would write it. The boxes are those of the spacetime: they step, move, merge and are rebuilt.
//!
//! The error is measured against an exact plane wave, over all points of all boxes. What the boxes promise in time is the lowest order they
//! have (`mesh/nested.rs`): a parabola through three states of the parent, of order 3, once the parent's state one step earlier is known; a
//! straight line, of order 2, in the first step and in the first step after a box's parent has moved or merged. So the error must fall faster
//! than the third power of the spacing when the earlier states are given, and faster than the second when a run starts without them or its boxes move.

use rayon::prelude::*;
use roemer_core::mesh::grid::{BoxGrid, Equations, BAND};
use roemer_core::mesh::join::JoinOrder;
use roemer_core::mesh::tree::{RefineCriterion, RefinedTree, RegridSettings};

type V = [f64; 3];

#[derive(Clone)]
struct WaveGrid {
    n: usize,
    h: f64,
    origin: V,
    /// u and v at every point.
    data: Vec<f64>,
}

impl WaveGrid {
    fn new(n: usize, h: f64) -> Self {
        Self { n, h, origin: [0.0; 3], data: vec![0.0; 2 * n.pow(3)] }
    }

    /// The indices of point `p`, and its place in the coordinates of the run.
    fn point(&self, p: usize) -> ([usize; 3], V) {
        let i = [p / (self.n * self.n), (p / self.n) % self.n, p % self.n];
        (i, std::array::from_fn(|a| self.origin[a] + (i[a] as f64 - 0.5 * (self.n as f64 - 1.0)) * self.h))
    }

    fn in_band(&self, i: [usize; 3]) -> bool {
        i.iter().any(|&i| i < BAND || i >= self.n - BAND)
    }
}

impl BoxGrid for WaveGrid {
    fn n(&self) -> usize {
        self.n
    }
    fn h(&self) -> f64 {
        self.h
    }
    fn raw(&self) -> &[f64] {
        &self.data
    }
    fn raw_mut(&mut self) -> &mut [f64] {
        &mut self.data
    }
    fn empty_box(&self, n: usize, h: f64) -> Self {
        Self::new(n, h)
    }
    // (the rates are zero in the band of every box, the coarsest too)
    fn set_prescribed_boundary(&mut self, _on: bool) {}
    fn set_origin(&mut self, origin: V) {
        self.origin = origin;
    }
}

/// The wave equation during one step: the coarsest box's band is held at the exact wave.
struct Wave {
    start: f64,
    dt: f64,
}

const K: V = [1.1, -0.7, 0.4];

/// The exact plane wave (u, v).
fn exact(t: f64, x: V) -> [f64; 2] {
    let w = K.iter().map(|k| k * k).sum::<f64>().sqrt();
    let phase = K[0] * x[0] + K[1] * x[1] + K[2] * x[2] - w * t + 0.3;
    [phase.sin(), -w * phase.cos()]
}

impl Equations<WaveGrid> for Wave {
    fn rates(&self, g: &WaveGrid) -> Vec<f64> {
        let (n, u) = (g.n, &g.data);
        let mut out = vec![0.0; u.len()];
        out.par_chunks_mut(2).enumerate().for_each(|(p, r)| {
            if g.in_band(g.point(p).0) {
                return;
            }
            // fourth-order second differences along the three axes
            let along = |s: usize| {
                let at = |q: usize| u[2 * q];
                -(at(p - 2 * s) + at(p + 2 * s)) + 16.0 * (at(p - s) + at(p + s)) - 30.0 * at(p)
            };
            r[0] = u[2 * p + 1];
            r[1] = (along(n * n) + along(n) + along(1)) / (12.0 * g.h * g.h);
        });
        out
    }

    fn edge(&self, g: &mut WaveGrid, at: f64) {
        let mut data = std::mem::take(&mut g.data);
        data.par_chunks_mut(2).enumerate().for_each(|(p, u)| {
            let (i, x) = g.point(p);
            if g.in_band(i) {
                u.copy_from_slice(&exact(self.start + at * self.dt, x));
            }
        });
        g.data = data;
    }
}

fn fill(tree: &mut RefinedTree<WaveGrid>, f: impl Fn(V) -> [f64; 2]) {
    for b in tree.levels.iter_mut().flatten() {
        for p in 0..b.grid.n.pow(3) {
            let x = b.grid.point(p).1;
            b.grid.data[2 * p..2 * p + 2].copy_from_slice(&f(x));
        }
    }
}

/// The largest error of u over all points of all boxes.
fn error(tree: &RefinedTree<WaveGrid>, f: impl Fn(V) -> [f64; 2] + Copy) -> f64 {
    let of = |g: &WaveGrid| (0..g.n.pow(3)).map(|p| (g.data[2 * p] - f(g.point(p).1)[0]).abs()).fold(0.0, |m: f64, e| if e.is_nan() { f64::INFINITY } else { m.max(e) });
    tree.levels.iter().flatten().map(|b| of(&b.grid)).fold(0.0, f64::max)
}

/// The boxes at refinement `r` (spacings 1/r): half-width 8, two boxes of half-width 2 on level 1, in the first one of half-width 0.5.
fn boxes(r: usize) -> Vec<Vec<(WaveGrid, V)>> {
    let h = 0.5 / r as f64;
    let of = |half: f64, h: f64| WaveGrid::new((2.0 * half / h).round() as usize + 1, h);
    let (left, right) = ([-3.0, 0.0, 0.0], [2.5, 0.5, 0.0]);
    vec![vec![(of(8.0, h), [0.0; 3])], vec![(of(2.0, h / 2.0), left), (of(2.0, h / 2.0), right)], vec![(of(0.5, h / 4.0), left)]]
}

#[derive(Clone, Copy, Debug)]
enum Case {
    /// At rest, every box with its parent's state one step before the start; to t = 1.
    History,
    /// At rest, from the start alone; to t = 3.
    Start,
    /// The boxes follow two points that approach each other, until those of level 1 have merged; to t = 3.
    Moving,
}

/// The error at the end, at refinement `r`.
fn run(r: usize, case: Case) -> f64 {
    let mut tree = RefinedTree::new(boxes(r)).unwrap();
    fill(&mut tree, |x| exact(0.0, x));
    let dt = 0.125 / r as f64;
    if let Case::History = case {
        for l in 1..tree.levels.len() {
            for i in 0..tree.levels[l].len() {
                let parent = &tree.levels[l - 1][tree.levels[l][i].parent].grid;
                let before = -dt / (1 << (l - 1)) as f64;
                let state = (0..parent.n.pow(3)).flat_map(|p| exact(before, parent.point(p).1)).collect();
                tree.set_older(l, i, Some(state));
            }
        }
    }
    let end = if let Case::History = case { 1.0 } else { 3.0 };
    for k in 0..(end / dt).round() as usize {
        let start = tree.t;
        tree.step_with(dt, &Wave { start, dt });
        if matches!(case, Case::Moving) && (k + 1) % r == 0 {
            let way = 0.06 * ((k + 1) / r) as f64;
            tree.follow(1, &[[-3.0 + way, 0.0, 0.0], [2.5 - way, 0.5, 0.0]]).unwrap();
            assert!(tree.places_agree());
        }
    }
    assert!((tree.t - end).abs() < 1e-12);
    assert_eq!(tree.levels.iter().map(Vec::len).collect::<Vec<_>>(), if let Case::Moving = case { [1, 1, 1] } else { [1, 2, 1] });
    error(&tree, |x| exact(end, x))
}

fn converges(case: Case, order: f64) {
    let e = [1, 2, 3].map(|r| run(r, case));
    let rates = [(e[0] / e[1]).log2(), (e[1] / e[2]).ln() / 1.5f64.ln()];
    println!("{case:?}: errors {:.3e} {:.3e} {:.3e}, orders {:.2} {:.2}", e[0], e[1], e[2], rates[0], rates[1]);
    assert!(rates.iter().all(|&o| o > order), "{case:?}: {e:?}, orders {rates:?}, not above {order}");
}

#[test]
fn a_wave_converges_at_third_order_with_the_earlier_states() {
    converges(Case::History, 3.0);
}

#[test]
fn a_wave_converges_at_second_order_from_the_start_alone() {
    converges(Case::Start, 2.0);
}

#[test]
fn a_wave_converges_at_second_order_through_boxes_that_move_and_merge() {
    converges(Case::Moving, 2.0);
}

/// Boxes made anew take the parent's values between its points: cubic data stay exact with 4 points per axis, data of degree 5 with 6.
#[test]
fn moved_merged_and_rebuilt_boxes_keep_polynomials() {
    for (join, degree) in [(JoinOrder::Four, 3), (JoinOrder::Six, 5)] {
        let f = move |x: V| [x.iter().map(|x| 1.0 + (0.3 * x).powi(degree)).product::<f64>(), x[0]];
        let mut tree = RefinedTree::new(boxes(1)).unwrap();
        tree.set_join_order(join).unwrap();
        fill(&mut tree, f);
        assert!(tree.follow(1, &[[-2.5, 0.5, 0.0], [2.0, 0.0, 0.5]]).unwrap());
        assert_eq!(tree.levels[1].len(), 2);
        assert!(error(&tree, f) < 1e-12);
        assert!(tree.follow(1, &[[-2.0, 0.5, 0.0], [1.5, 0.0, 0.5]]).unwrap());
        assert_eq!(tree.levels[1].len(), 1);
        assert!(error(&tree, f) < 1e-12);
        // tags of a user around a point; this grid has no field for a criterion
        let near = |_: usize, x: V, _: f64| (x[0] - 2.0).abs() < 1.1 && x[1].abs() < 0.6 && x[2].abs() < 0.6;
        let s = RegridSettings { criterion: RefineCriterion::None, ..Default::default() };
        assert!(tree.regrid(&s, Some(&near)).unwrap().changed && tree.places_agree());
        assert!(tree.levels[1].iter().any(|b| b.contains([2.0, 0.0, 0.0])));
        assert!(error(&tree, f) < 1e-12);
        let e = tree.regrid(&RegridSettings::default(), None).unwrap_err().to_string();
        assert!(e.contains("2 fields per point") && e.contains("ChiGradient"), "{e}");
    }
}

/// Boxes with another number of fields do not go into one tree.
#[test]
fn boxes_that_differ_are_refused() {
    let mut layout = boxes(1);
    let other = &mut layout[1][0].0;
    other.data.extend(vec![0.0; other.n.pow(3)]);
    let e = RefinedTree::new(layout).err().unwrap().to_string();
    assert!(e.contains("level 1") && e.contains("3 fields per point") && e.contains("level 0 2 fields per point"), "{e}");
}
