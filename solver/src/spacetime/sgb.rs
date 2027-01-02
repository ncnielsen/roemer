//! Scalar–Gauss–Bonnet gravity in modified harmonic gauge.
//!
//! The formulation is Kovács & Reall 2020 (arXiv:2003.08398) as evolved by East & Ripley 2021 (PRD 103, 044040,
//! arXiv:2011.03547): the fields g_ab, ∂_t g_ab, φ, ∂_t φ, and at every point a linear system for ∂_t² g_ab and ∂_t² φ.
//!
//! - [`equations`]: the equations at a point, from the fields and their derivatives.
//! - [`linear`]: the 11 × 11 solve.
//! - [`horizon`]: the scalar averaged over the apparent horizon.
//! - [`grid`]: the fields, the two schemes of the scalar and the kernel on the grids, refinement and excision of [`crate::spacetime::gh`].
//! - [`runfile`] and [`run`]: run files with `system = "scalar_gauss_bonnet"`.

pub mod equations;
pub mod fields;
pub mod grid;
pub mod horizon;
pub mod linear;
pub mod run;
pub mod runfile;

#[cfg(test)]
mod tests;
#[cfg(test)]
mod grid_tests;
#[cfg(test)]
mod upwind_tests;
#[cfg(test)]
mod run_tests;
