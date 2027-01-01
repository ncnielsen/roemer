//! The scalar wave equation u̇ = v, v̇ = ∇²u as a second kind of grid in the refinement boxes, and an exact plane wave: for
//! `tests/scalar_wave_tree.rs` and `tests/join_edges_waves.rs`.
#![allow(dead_code)]

use rayon::prelude::*;
use roemer_core::mesh::grid::{BoxGrid, Equations, BAND};
use roemer_core::mesh::join::{Edges, JoinOrder};
use roemer_core::mesh::tree::RefinedTree;

pub type V = [f64; 3];

#[derive(Clone)]
pub struct WaveGrid {
    pub n: usize,
    h: f64,
    origin: V,
    /// u and v at every point.
    pub data: Vec<f64>,
}

impl WaveGrid {
    pub fn new(n: usize, h: f64) -> Self {
        Self { n, h, origin: [0.0; 3], data: vec![0.0; 2 * n.pow(3)] }
    }

    /// The indices of point `p`, and its place in the coordinates of the run.
    pub fn point(&self, p: usize) -> ([usize; 3], V) {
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
pub struct Wave {
    pub start: f64,
    pub dt: f64,
}

const K: V = [1.1, -0.7, 0.4];

/// The exact plane wave (u, v).
pub fn exact(t: f64, x: V) -> [f64; 2] {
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

pub fn fill(tree: &mut RefinedTree<WaveGrid>, f: impl Fn(V) -> [f64; 2]) {
    for b in tree.levels.iter_mut().flatten() {
        for p in 0..b.grid.n.pow(3) {
            let x = b.grid.point(p).1;
            b.grid.data[2 * p..2 * p + 2].copy_from_slice(&f(x));
        }
    }
}

/// The largest error of u over all points of all boxes.
pub fn error(tree: &RefinedTree<WaveGrid>, f: impl Fn(V) -> [f64; 2] + Copy) -> f64 {
    let of = |g: &WaveGrid| (0..g.n.pow(3)).map(|p| (g.data[2 * p] - f(g.point(p).1)[0]).abs()).fold(0.0, |m: f64, e| if e.is_nan() { f64::INFINITY } else { m.max(e) });
    tree.levels.iter().flatten().map(|b| of(&b.grid)).fold(0.0, f64::max)
}

/// The boxes at refinement `r` (spacings 1/r): half-width 8, two boxes of half-width 2 on level 1, in the first one of half-width 0.5.
pub fn boxes(r: usize) -> Vec<Vec<(WaveGrid, V)>> {
    let h = 0.5 / r as f64;
    let of = |half: f64, h: f64| WaveGrid::new((2.0 * half / h).round() as usize + 1, h);
    let (left, right) = ([-3.0, 0.0, 0.0], [2.5, 0.5, 0.0]);
    vec![vec![(of(8.0, h), [0.0; 3])], vec![(of(2.0, h / 2.0), left), (of(2.0, h / 2.0), right)], vec![(of(0.5, h / 4.0), left)]]
}

/// Every box gets its parent's exact state one step of the parent before the start, for a coarsest step `dt`.
pub fn give_history(tree: &mut RefinedTree<WaveGrid>, dt: f64) {
    for l in 1..tree.levels.len() {
        for i in 0..tree.levels[l].len() {
            let parent = &tree.levels[l - 1][tree.levels[l][i].parent].grid;
            let before = -dt / (1 << (l - 1)) as f64;
            let state = (0..parent.n.pow(3)).flat_map(|p| exact(before, parent.point(p).1)).collect();
            tree.set_older(l, i, Some(state));
        }
    }
}

/// The largest error of u at the joins at time `end`, at refinement `r`, every box at rest and with its parent's state one step before the start: in the
/// outermost six points that a box computes itself, and in the six points of its parent that follow outside its face.
pub fn at_the_join(r: usize, join: JoinOrder, edges: Edges, end: f64) -> f64 {
    let mut tree = RefinedTree::new(boxes(r)).unwrap();
    tree.set_join_order(join).unwrap();
    tree.set_edges(edges).unwrap();
    fill(&mut tree, |x| exact(0.0, x));
    let dt = 0.125 / r as f64;
    give_history(&mut tree, dt);
    for _ in 0..(end / dt).round() as usize {
        let start = tree.t;
        tree.step_with(dt, &Wave { start, dt });
    }
    let mut worst = 0.0f64;
    let mut take = |g: &WaveGrid, p: usize| {
        let e = (g.data[2 * p] - exact(tree.t, g.point(p).1)[0]).abs();
        worst = if e.is_nan() { f64::INFINITY } else { worst.max(e) };
    };
    for l in 1..tree.levels.len() {
        for b in &tree.levels[l] {
            let (g, up) = (&b.grid, &tree.levels[l - 1][b.parent].grid);
            for p in 0..g.n.pow(3) {
                let depth = g.point(p).0.iter().map(|&i| i.min(g.n - 1 - i)).min().unwrap();
                if (BAND..BAND + 6).contains(&depth) {
                    take(g, p);
                }
            }
            for p in 0..up.n.pow(3) {
                let x = up.point(p).1;
                let out = (0..3).map(|a| (x[a] - b.origin[a]).abs()).fold(0.0, f64::max) - b.half_width();
                if out > 1e-9 && out < 6.5 * up.h {
                    take(up, p);
                }
            }
        }
    }
    worst
}
