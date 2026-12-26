//! Initial data: black holes ([`punctures`]: Brill–Lindquist and Bowen–York; [`two_punctures`]: the spectral
//! solver), the extended conformal thin-sandwich equations for black holes and stars ([`xcts`]), boson stars
//! ([`boson_star`]), binary neutron stars imported from LORENE ([`lorene`]) and FUKA ([`fuka`]), a black hole from
//! FUKA ([`fuka_hole`]), the conformal constraint solve for given electromagnetic fields ([`einstein_maxwell`]), and the elliptic solvers they use
//! ([`poisson`], [`multigrid`]).
//!
//! (TOV stars are set up by [`crate::hydro::fluid3d`].)

pub mod boson_star;
pub mod punctures;
pub mod two_punctures;
pub mod xcts;
internals! {
    mod einstein_maxwell;
    mod fuka;
    mod fuka_hole;
    mod lorene;
    mod multigrid;
    mod poisson;
}
