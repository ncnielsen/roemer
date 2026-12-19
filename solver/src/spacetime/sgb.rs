//! Scalar–Gauss–Bonnet gravity in modified harmonic gauge (roadmap 5k, release 0.11).
//!
//! The formulation is Kovács & Reall 2020 (arXiv:2003.08398) as evolved by East & Ripley 2021 (PRD 103, 044040,
//! arXiv:2011.03547): the fields g_ab, ∂_t g_ab, φ, ∂_t φ, and at every point a linear system for ∂_t² g_ab and ∂_t² φ.
//!
//! - [`equations`]: the equations at a point, from the fields and their derivatives.
//! - [`linear`]: the 11 × 11 solve.
//! - [`horizon`]: the scalar averaged over the apparent horizon.
//! - [`grid`]: the fields and the kernel on the grids, refinement and excision of [`crate::spacetime::gh`].
//! - [`runfile`] and [`run`]: run files with `[evolution] formulation = "sgb"`.

pub mod equations;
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
mod run_tests;
