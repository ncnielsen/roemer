//! The algebraic constraints of the conformal decomposition, det γ̃ = 1 and tr Ã = γ̃^ij Ã_ij = 0, imposed after a time
//! step (run-file key `[evolution] impose_algebraic_constraints`, [`Z4cParams::impose_algebraic_constraints`]; off by default).
//!
//! The evolution equations keep both constraints exactly, the discretised ones to truncation error, and a violation
//! once made is never removed: tr Ã is then a constant of the motion and det γ̃ drifts with it, ∂_t ln det γ̃ = −2α tr Ã.
//! With violated constraints Z4c and BSSN are only weakly hyperbolic (Cao & Hilditch 2012, arXiv:1111.2177, App. A).
//!
//! What is done to a point, with d = det γ̃:
//! ```text
//!   γ̃_ij ← d^(−1/3) γ̃_ij
//!   Ã_ij ← Ã_ij − ⅓ γ̃_ij γ̃^kl Ã_kl
//! ```
//! χ, K̂ and everything else stay as they are: √γ = χ^(−3/2) and K = K̂ + 2Θ have evolution equations of their own, in
//! which d and tr Ã do not occur, so the error sits in d and tr Ã and is dropped with them. (Rescaling χ with γ̃, which
//! leaves γ_ij = γ̃_ij/χ unchanged, would move the drift into the volume element instead.)
//!
//! When: after each step of each box, once its boundary band is filled and before its children, its parent or the matter read
//! it. Not after each Runge–Kutta substep: the TVD RK3 of the fluids and the low-storage RK4 build later stages from the stages
//! themselves, and projected stages would lower the TVD RK3's order from 3 to 2 (test `convergence_algebraic`). The violation after a whole step is of the size of the step's
//! truncation error, so removing it keeps every integrator's order. The design is argued in
//! `verification/algebraic-constraints/PLAN.md`.
//!
//! The card's kernel `algebraic.cu` repeats these operations in this order, to the same bits.

use crate::spacetime::z4c::{det, Z4cParams, Z_AT, Z_GT};
use crate::spacetime::z4c_grid::Z4cGrid;
use rayon::prelude::*;

/// Newton iterations of [`inverse_cube_root`]: from y = 1 the relative error is below 10⁻¹³ after six for every d in [¼, 2),
/// and is squared by the next.
const ITERATIONS: usize = 8;

/// d^(−1/3) for a finite d > 0, by + − × ÷ alone, so that every card and processor gives the same bits (`cbrt` and `pow` differ
/// between libraries): d is brought into [¼, 2) by exact factors of 8, then y ← y (4 − d y³)/3 from y = 1.
pub fn inverse_cube_root(d: f64) -> f64 {
    let (mut d, mut scale) = (d, 1.0);
    while d >= 2.0 {
        d *= 0.125;
        scale *= 0.5;
    }
    while d < 0.25 {
        d *= 8.0;
        scale *= 2.0;
    }
    let mut y = 1.0;
    for _ in 0..ITERATIONS {
        y = y * (4.0 - d * (y * y * y)) / 3.0;
    }
    y * scale
}

/// γ̃^kl Ã_kl det γ̃: the trace with the cofactors of γ̃ (the trace itself where det γ̃ = 1).
fn trace_with_cofactors(g: &[f64; 6], a: &[f64]) -> f64 {
    let (xx, xy, xz, yy, yz, zz) = (g[0], g[1], g[2], g[3], g[4], g[5]);
    let diagonal = (yy * zz - yz * yz) * a[0] + (xx * zz - xz * xz) * a[3] + (xx * yy - xy * xy) * a[5];
    let mixed = (xz * yz - xy * zz) * a[1] + (xy * yz - xz * yy) * a[2] + (xy * xz - xx * yz) * a[4];
    diagonal + 2.0 * mixed
}

/// Impose both constraints on one point's fields `u` (at least the 22 of Z4c). A point whose det γ̃ is not a positive finite
/// number is left as it is: the state is broken, and what looks for that must still find it.
pub fn impose_at(u: &mut [f64]) {
    let mut g = [0.0; 6];
    g.copy_from_slice(&u[Z_GT..Z_GT + 6]);
    let d = det(&g);
    if !(d > 0.0 && d < f64::INFINITY) {
        return;
    }
    let w = inverse_cube_root(d);
    for c in 0..6 {
        g[c] *= w;
        u[Z_GT + c] = g[c];
    }
    let trace = trace_with_cofactors(&g, &u[Z_AT..Z_AT + 6]);
    for c in 0..6 {
        u[Z_AT + c] -= g[c] * trace / 3.0;
    }
}

/// The largest |det γ̃ − 1| and |tr Ã| of a grid ([`Z4cGrid::algebraic_violation`]).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct AlgebraicViolation {
    pub det: f64,
    pub trace: f64,
}

impl Z4cGrid {
    /// Impose det γ̃ = 1 and tr Ã = 0 at every point, the boundary band included ([`impose_at`]).
    pub fn impose_algebraic_constraints(&mut self) {
        const POINTS: usize = 512;
        let fields = self.fields_per_point();
        self.raw_mut().par_chunks_mut(POINTS * fields).for_each(|part| part.chunks_exact_mut(fields).for_each(impose_at));
    }

    /// The end of a time step: [`Self::impose_algebraic_constraints`] if `params` ask for it.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn end_step(&mut self, params: &Z4cParams) {
        if params.impose_algebraic_constraints {
            self.impose_algebraic_constraints();
        }
    }

    /// How far the grid is from det γ̃ = 1 and tr Ã = 0, over every point; NaN where a point is not finite.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn algebraic_violation(&self) -> AlgebraicViolation {
        let larger = |a: f64, b: f64| if a >= b || a.is_nan() { a } else { b };
        self.raw().chunks_exact(self.fields_per_point()).fold(AlgebraicViolation::default(), |worst, u| {
            let mut g = [0.0; 6];
            g.copy_from_slice(&u[Z_GT..Z_GT + 6]);
            let d = det(&g);
            AlgebraicViolation { det: larger((d - 1.0).abs(), worst.det), trace: larger((trace_with_cofactors(&g, &u[Z_AT..Z_AT + 6]) / d).abs(), worst.trace) }
        })
    }
}

#[cfg(test)]
#[path = "algebraic_tests.rs"]
mod tests;
