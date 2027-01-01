//! The generalized harmonic (GH) formulation and black-hole excision.
//!
//! # Which form, and why
//!
//! The second-order GH system with constraint damping, evolving g_ab and Q_ab = ∂_t g_ab with fourth-order finite
//! differences, RK4 and Kreiss–Oliger dissipation: Lindblom et al. 2006 (CQG 23, S447, gr-qc/0512093), Eq. (18), the
//! system of Gundlach et al. 2005 and Pretorius 2005 (gr-qc/0407110). It is chosen over the first-order reduction
//! of Lindblom et al. (fields ψ_ab, Π_ab, Φ_iab, their Eqs. B1–B3 / 35–37) because the scalar–Gauss–Bonnet theory
//! ([`crate::spacetime::sgb`]) is evolved in *modified* harmonic gauge (Kovács & Reall 2020, arXiv:2003.08398) exactly in this second-order
//! form by East & Ripley 2021 (PRD 103, 044040, arXiv:2011.03547): they evolve {g_ab, ∂_0 g_ab, φ, ∂_0 φ}
//! (Sec. III A), write the equations as A^cd_ab ∂_0² g_cd + … = F_ab (their Eq. 11) and solve the linear system at
//! every point; with the auxiliary metrics g̃^ab = ĝ^ab = g^ab their Eq. (A5) reduces to this system (their
//! Appendix C, Eq. C4, κ = −γ₀, ρ = 0). They note that a first-order version "would require introducing a new
//! evolution variable constrained to be equal to ∂_α g_ab" (Sec. IV A), and the Gauss–Bonnet terms contain second
//! derivatives of g (their (∂∂g)² terms), which a first-order system would carry as derivatives of Φ. So sGB
//! extends this code by replacing the scalar division by g^tt with the 10 × 10 (with φ: 11 × 11) solve of
//! A^cd_ab and adding F_ab: the fields, the stencils, excision and the refinement are unchanged.
//!
//! # Pieces
//!
//! - [`equations`]: the right-hand side at a point, the constraint C_a = H_a + Γ_a, the gauge source (stored
//!   H_a, frozen or advected, plus the damped-wave gauge of Lindblom & Szilágyi 2009), ADM data.
//! - [`grid::GhGrid`]: one grid (periodic; a radiative or fixed outer band; or a constraint-preserving edge), RK4, dissipation, excision; generic over
//!   the point right-hand side ([`grid::PointKernel`], GH is [`grid::GhKernel`]) and the field count, so that
//!   scalar–Gauss–Bonnet reuses the grids, refinement and excision.
//! - [`excision`]: the mask, simple excision (Alcubierre & Brügmann 2001) or one-sided stencils, the refilled shell.
//! - `edge`: the outer edge that lets no violation of the constraints in, at the outermost points of level 1.
//! - [`tree::GhTree`]: Berger–Oliger refinement with boxes that follow a target (the black hole).
//! - [`data`]: gauge wave, linear wave, robust stability, black holes at rest or boosted, in Kerr–Schild and in harmonic coordinates.
//! - [`testbeds`]: the Apples-with-Apples runs for GH.
//! - [`runfile`] and [`run`]: run files with `[evolution] formulation = "gh"` and an `[[excision]]` entry.
//!
//! The GPU port (`roemer_gpu::gh`) repeats [`equations::rhs_point`] and the grid's stencils operation
//! by operation: the results are computationally equivalent (identical to the last bit).

pub mod data;
mod edge;
pub mod equations;
pub mod excision;
pub mod grid;
pub mod run;
pub mod runfile;
pub mod stencils;
pub mod testbeds;
pub mod tree;

pub use equations::{GhParams, NF};
pub use excision::Excision;
pub use grid::{GhBoundary, GhGrid};

#[cfg(test)]
mod determinant_tests;
#[cfg(test)]
mod edge_tests;
#[cfg(test)]
mod harmonic_hole_tests;
#[cfg(test)]
mod rates_tests;
#[cfg(test)]
mod sixth_order_tests;
#[cfg(test)]
mod start_tests;
#[cfg(test)]
mod tests;
