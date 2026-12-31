//! The spacetime: the Z4c formulation and its relatives (CCZ4, Z4cc, BSSN), the gauge, the grid it is evolved on,
//! the outer boundary, how matter couples to it, and the linear partner of a run.
//!
//! - [`z4c`]: the variables, conversion from and to ADM, the formulation ([`z4c::Formulation`]), the gauge
//!   ([`z4c::Gauge`], [`z4c::Lapse`], [`z4c::Shift`]) and the upwind stencils.
//! - [`damping`]: the constraint damping of the Z4 formulations and the time step it allows.
//! - [`z4c_grid`]: [`z4c_grid::Z4cGrid`], Z4c on one grid (fourth-order finite differences, Kreiss–Oliger
//!   dissipation, Sommerfeld/NewRad boundaries), with the constraints and the ADM quantities.
//! - [`algebraic`]: the constraints det γ̃ = 1 and tr Ã = 0, imposed after every step as an option.
//! - [`matter`]: the [`matter::Matter`] trait through which gravity sees any matter, with the built-in Maxwell field
//!   and massless scalar field.
//! - [`boundary`]: outer boundary conditions; [`linear`]: Maxwell plus linearised gravity on flat space;
//!   [`testbeds`]: the "Apples with Apples" testbeds.
//! - [`gh`]: the generalized harmonic formulation and black-hole excision.
//! - [`sgb`]: scalar–Gauss–Bonnet gravity in modified harmonic gauge.
//! - [`cosmology`]: a radiation universe on a periodic box and the gravitational waves of its curvature
//!   perturbations (the FLRW exterior, [`cosmology::FlrwShell`], is *experimental*).
//! - [`hyperboloidal`]: the wave equation on slices that reach null infinity (*experimental*).

mod oplist;
pub(crate) mod real;
pub(crate) mod matter_rates;
pub(crate) mod weyl;
mod z4c_rates;
pub(crate) mod z4c_boxes;
pub mod hyperboloidal;
pub mod matter;
pub mod z4c;
pub mod z4c_grid;
internals! {
    mod algebraic;
    mod card;
    mod chi_floor;
    mod damping;
    mod dissipation_weight;
    mod testbeds;
    mod boundary;
    mod cosmology;
    mod gh;
    mod linear;
    mod sgb;
}
