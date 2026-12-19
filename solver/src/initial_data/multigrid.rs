//! Multigrid V-cycle: the preconditioner of the Poisson solver ([`crate::initial_data::poisson`]).
//!
//! The Poisson solver runs conjugate gradients (CG) on A u = b with A = −∇₄², the
//! 4th-order Laplacian. Plain CG needs O(n) iterations on an n³ grid. Preconditioned CG
//! needs a symmetric positive-definite (SPD) approximation B ≈ A⁻¹; here B is one
//! multigrid V-cycle for the **2nd-order** 7-point operator A₂ = −∇₂² on the same grid.
//!
//! # Why this is a valid preconditioner
//!
//! - *B is SPD.* The cycle is symmetric: it starts from zero, the smoothing after the
//!   coarse-grid correction is the adjoint of the smoothing before it (red–black
//!   Gauss–Seidel, red then black before, black then red after), restriction is a
//!   multiple of the transpose of prolongation, and the coarsest grid is "solved" by a
//!   palindromic sequence of the same sweeps. Gauss–Seidel converges for the SPD A₂, so
//!   each level's cycle is SPD, recursively.
//! - *B is close to A⁻¹.* Per axis, the symbol of the 4th-order stencil is
//!   4 sin²(θ/2) + (4/3) sin⁴(θ/2), that of the 2nd-order one 4 sin²(θ/2): their ratio lies
//!   in [1, 4/3], so A₂ and A are spectrally equivalent and the condition number of BA is
//!   at most 4/3 times that of BA₂, independent of h.
//! - *The answer is still the 4th-order one.* CG's residual is the residual of A (the
//!   preconditioner only chooses the search directions), and the stopping test is on that
//!   residual, so the solution meets the same tolerance as with plain CG.
//!
//! # Grids
//!
//! Each level is a cube of `intervals + 1` nodes per axis spanning the same box; the
//! outermost nodes hold zero (homogeneous Dirichlet: the preconditioner acts on
//! corrections, which vanish on the boundary). The next level has ⌈intervals/2⌉
//! intervals, until at most [`COARSEST_INTERVALS`] remain. When `intervals` is even the
//! coarse nodes are every second fine node (the textbook case); when it is odd the coarse
//! spacing is slightly less than twice the fine one and the grids are not nested. Both
//! cases use the same transfer operators, so any grid size works (odd or even n, powers
//! of two or not) without padding; non-nested levels cost a few extra CG iterations, not
//! correctness, since B stays SPD either way.
//!
//! # Transfer operators
//!
//! - *Prolongation* P (coarse → fine): trilinear interpolation, applied one axis at a
//!   time. Along an axis, fine node i sits at coarse coordinate s = i·N_c/N_f between
//!   coarse nodes ⌊s⌋ and ⌊s⌋ + 1, weighted by linear interpolation.
//! - *Restriction* R (fine → coarse): R = (N_c/N_f)³ Pᵀ, the transpose scaled per axis by
//!   the ratio of spacings, so a smooth residual keeps its value (full weighting
//!   ¼, ½, ¼ when the grids are nested).
//!
//! # Smoother
//!
//! Red–black Gauss–Seidel on A₂ e = r: a node of colour c ((i + j + k) mod 2 = c) is set to
//! (h² r + Σ six neighbours)/6. Its neighbours all have the other colour, so every node of
//! one colour can be updated at once (in parallel, from a copy).

use rayon::prelude::*;

/// Red–black sweeps before (and, mirrored, after) each coarse-grid correction.
const SMOOTHING_SWEEPS: usize = 2;
/// Coarsen until a level has at most this many intervals per axis (≤ 3³ unknowns).
const COARSEST_INTERVALS: usize = 4;
/// Red–black sweeps on the coarsest level (then as many mirrored): close to an exact
/// solve on at most 3³ unknowns.
const COARSEST_SWEEPS: usize = 10;

/// The two colours of red–black Gauss–Seidel.
#[derive(Clone, Copy)]
enum Colour {
    Red,
    Black,
}

/// One grid of the hierarchy: `intervals + 1` nodes per axis, spacing `h`, stored
/// x-major like the solver's grids, `(i * m + j) * m + k` with m = intervals + 1.
struct Level {
    intervals: usize,
    h: f64,
}

impl Level {
    fn nodes(&self) -> usize {
        self.intervals + 1
    }

    fn is_interior(&self, i: usize) -> bool {
        i > 0 && i < self.intervals
    }

    /// Sum of the six neighbours of the interior node (i, j, k).
    fn neighbour_sum(&self, e: &[f64], i: usize, j: usize, k: usize) -> f64 {
        let m = self.nodes();
        let at = |i: usize, j: usize, k: usize| e[(i * m + j) * m + k];
        at(i - 1, j, k) + at(i + 1, j, k) + at(i, j - 1, k) + at(i, j + 1, k) + at(i, j, k - 1) + at(i, j, k + 1)
    }

    /// One half-sweep: update the interior nodes of `colour`, copy the others.
    fn relax(&self, e: &[f64], r: &[f64], colour: Colour) -> Vec<f64> {
        let m = self.nodes();
        let h2 = self.h * self.h;
        let parity = colour as usize;
        let mut out = vec![0.0; e.len()];
        out.par_chunks_mut(m * m).enumerate().for_each(|(i, slab)| {
            slab.copy_from_slice(&e[i * m * m..(i + 1) * m * m]);
            if !self.is_interior(i) {
                return;
            }
            for j in 1..self.intervals {
                // The nodes with (i + j + k) mod 2 = parity: every second k from the first.
                let first = 1 + (i + j + 1 + parity) % 2;
                for k in (first..self.intervals).step_by(2) {
                    let p = (i * m + j) * m + k;
                    slab[j * m + k] = (h2 * r[p] + self.neighbour_sum(e, i, j, k)) / 6.0;
                }
            }
        });
        out
    }

    /// r − A₂ e on the interior nodes, zero on the boundary.
    fn residual(&self, e: &[f64], r: &[f64]) -> Vec<f64> {
        let m = self.nodes();
        let inv_h2 = 1.0 / (self.h * self.h);
        let mut out = vec![0.0; e.len()];
        out.par_chunks_mut(m * m).enumerate().for_each(|(i, slab)| {
            if !self.is_interior(i) {
                return;
            }
            for j in 1..self.intervals {
                for k in 1..self.intervals {
                    let p = (i * m + j) * m + k;
                    slab[j * m + k] = r[p] - (6.0 * e[p] - self.neighbour_sum(e, i, j, k)) * inv_h2;
                }
            }
        });
        out
    }
}

/// A 1-D linear map between two lines of nodes: `rows[o]` lists the (input node,
/// weight) pairs that make output node `o`.
struct Transfer1d {
    rows: Vec<Vec<(usize, f64)>>,
}

impl Transfer1d {
    /// Linear interpolation from `coarse + 1` nodes to `fine + 1` nodes on the same line.
    fn interpolation(coarse: usize, fine: usize) -> Self {
        let rows = (0..=fine)
            .map(|i| {
                // Fine node i lies at coarse coordinate s = i·coarse/fine = j + t.
                let j = i * coarse / fine;
                let t = (i * coarse % fine) as f64 / fine as f64;
                if t == 0.0 { vec![(j, 1.0)] } else { vec![(j, 1.0 - t), (j + 1, t)] }
            })
            .collect();
        Self { rows }
    }

    /// `scale` times the transpose (for restriction), with `inputs` output rows.
    fn transpose(&self, inputs: usize, scale: f64) -> Self {
        let mut rows = vec![Vec::new(); inputs];
        for (o, row) in self.rows.iter().enumerate() {
            for &(i, w) in row {
                rows[i].push((o, scale * w));
            }
        }
        Self { rows }
    }

    /// Apply along `axis` of the 3-D array `src` of shape `dims`; returns the result
    /// and its shape. The array is viewed as [outer][axis][inner]: each output line of
    /// `inner` contiguous values is a weighted sum of input lines.
    fn apply_along(&self, src: &[f64], dims: [usize; 3], axis: usize) -> (Vec<f64>, [usize; 3]) {
        let inner: usize = dims[axis + 1..].iter().product();
        let (len_in, len_out) = (dims[axis], self.rows.len());
        let mut out_dims = dims;
        out_dims[axis] = len_out;
        let mut out = vec![0.0; out_dims.iter().product()];
        // Lines are short along the last axis (inner = 1): hand them out in batches.
        out.par_chunks_mut(inner).with_min_len(256).enumerate().for_each(|(line, values)| {
            let (outer, o) = (line / len_out, line % len_out);
            for &(i, w) in &self.rows[o] {
                let from = &src[(outer * len_in + i) * inner..][..inner];
                values.iter_mut().zip(from).for_each(|(v, f)| *v += w * f);
            }
        });
        (out, out_dims)
    }

    /// Apply along all three axes (a tensor-product transfer of a cube).
    fn apply_3d(&self, src: &[f64], nodes: usize) -> Vec<f64> {
        let (a, dims) = self.apply_along(src, [nodes; 3], 0);
        let (b, dims) = self.apply_along(&a, dims, 1);
        self.apply_along(&b, dims, 2).0
    }
}

/// One V-cycle for −∇₂² e = r with e = 0 on the boundary of a cube: the multigrid
/// preconditioner. Build once per grid with [`VCycle::new`], apply with [`VCycle::apply`].
pub struct VCycle {
    /// Finest first.
    levels: Vec<Level>,
    /// `prolong[l]`: level l + 1 → level l.
    prolong: Vec<Transfer1d>,
    /// `restrict[l]`: level l → level l + 1.
    restrict: Vec<Transfer1d>,
}

impl VCycle {
    /// Hierarchy for a cube of `intervals` intervals of spacing `h` per axis
    /// (`intervals + 1` nodes, the outer ones boundary).
    pub fn new(intervals: usize, h: f64) -> Self {
        assert!(intervals >= 2, "need at least one interior node");
        let length = intervals as f64 * h;
        let mut levels = vec![Level { intervals, h }];
        let (mut prolong, mut restrict) = (Vec::new(), Vec::new());
        while levels.last().unwrap().intervals > COARSEST_INTERVALS {
            let fine = levels.last().unwrap().intervals;
            let coarse = fine.div_ceil(2);
            let p = Transfer1d::interpolation(coarse, fine);
            restrict.push(p.transpose(coarse + 1, coarse as f64 / fine as f64));
            prolong.push(p);
            levels.push(Level { intervals: coarse, h: length / coarse as f64 });
        }
        Self { levels, prolong, restrict }
    }

    /// Nodes per axis of the finest level (the length of [`VCycle::apply`]'s arrays is its cube).
    pub fn nodes(&self) -> usize {
        self.levels[0].nodes()
    }

    /// Intervals per axis on each level, finest first.
    pub fn level_intervals(&self) -> Vec<usize> {
        self.levels.iter().map(|l| l.intervals).collect()
    }

    /// e ≈ A₂⁻¹ r: one V-cycle from e = 0. `r` holds all nodes of the finest level; its
    /// boundary values are ignored and e is zero there.
    pub fn apply(&self, r: &[f64]) -> Vec<f64> {
        assert_eq!(r.len(), self.nodes().pow(3));
        self.cycle(0, r)
    }

    fn cycle(&self, l: usize, r: &[f64]) -> Vec<f64> {
        let level = &self.levels[l];
        let mut e = vec![0.0; r.len()];
        let sweep = |e: Vec<f64>, first: Colour, second: Colour| {
            let e = level.relax(&e, r, first);
            level.relax(&e, r, second)
        };
        if l + 1 == self.levels.len() {
            for _ in 0..COARSEST_SWEEPS {
                e = sweep(e, Colour::Red, Colour::Black);
            }
            for _ in 0..COARSEST_SWEEPS {
                e = sweep(e, Colour::Black, Colour::Red);
            }
            return e;
        }
        for _ in 0..SMOOTHING_SWEEPS {
            e = sweep(e, Colour::Red, Colour::Black);
        }
        let coarse_r = self.restrict[l].apply_3d(&level.residual(&e, r), level.nodes());
        let coarse_e = self.cycle(l + 1, &coarse_r);
        let correction = self.prolong[l].apply_3d(&coarse_e, self.levels[l + 1].nodes());
        e.par_iter_mut().zip(&correction).for_each(|(e, c)| *e += c);
        for _ in 0..SMOOTHING_SWEEPS {
            e = sweep(e, Colour::Black, Colour::Red);
        }
        e
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Interpolation reproduces linear functions exactly, nested or not, and
    /// restriction is a scaled transpose with rows summing to ≈ 1 (an average).
    #[test]
    fn transfers_are_linear_and_adjoint() {
        for (coarse, fine) in [(4, 8), (8, 15), (24, 47)] {
            let p = Transfer1d::interpolation(coarse, fine);
            for (i, row) in p.rows.iter().enumerate() {
                let x: f64 = row.iter().map(|&(j, w)| w * j as f64 / coarse as f64).sum();
                assert!((x - i as f64 / fine as f64).abs() < 1e-14);
            }
            let r = p.transpose(coarse + 1, coarse as f64 / fine as f64);
            for row in &r.rows[1..coarse] {
                let s: f64 = row.iter().map(|&(_, w)| w).sum();
                assert!((s - 1.0).abs() < 0.1, "row sum {s}");
            }
        }
    }

    /// The cycle is symmetric: ⟨B x, y⟩ = ⟨x, B y⟩ (needed by preconditioned CG),
    /// and positive, ⟨B x, x⟩ > 0, on odd and even sizes.
    #[test]
    fn v_cycle_is_symmetric_positive() {
        for intervals in [12, 17] {
            let v = VCycle::new(intervals, 0.1);
            let m = v.nodes();
            let interior = |p: usize| {
                let (i, j, k) = (p / (m * m), (p / m) % m, p % m);
                [i, j, k].iter().all(|&c| c > 0 && c < intervals)
            };
            let x: Vec<f64> = (0..m * m * m).map(|p| if interior(p) { ((p * 7919) % 101) as f64 - 50.0 } else { 0.0 }).collect();
            let y: Vec<f64> = (0..m * m * m).map(|p| if interior(p) { ((p * 104729) % 89) as f64 - 44.0 } else { 0.0 }).collect();
            let (bx, by) = (v.apply(&x), v.apply(&y));
            let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
            let (xby, ybx) = (dot(&x, &by), dot(&y, &bx));
            assert!((xby - ybx).abs() < 1e-12 * xby.abs().max(ybx.abs()), "{xby} vs {ybx}");
            assert!(dot(&x, &bx) > 0.0);
        }
    }

}
