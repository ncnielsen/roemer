//! Initial data: black holes ([`punctures`]: Brill–Lindquist and Bowen–York; [`two_punctures`]: the spectral
//! solver), the extended conformal thin-sandwich equations for black holes and stars ([`xcts`]), boson stars
//! ([`boson_star`]), binary neutron stars imported from LORENE ([`lorene`]) and FUKA ([`fuka`]), the conformal
//! constraint solve for given electromagnetic fields ([`einstein_maxwell`]), and the elliptic solvers they use
//! ([`poisson`], [`multigrid`]).
//!
//! (TOV stars are set up by [`crate::hydro::fluid3d`].)

pub mod boson_star;
pub mod einstein_maxwell;
pub mod fuka;
pub mod lorene;
pub mod multigrid;
pub mod poisson;
pub mod punctures;
pub mod two_punctures;
pub mod xcts;

// The paths of 0.9 (`initial_data::solve_with_momentum`, ...), kept for one release: use `einstein_maxwell`.
#[doc(hidden)]
pub use einstein_maxwell::*;
