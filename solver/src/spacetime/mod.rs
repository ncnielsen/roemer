//! The spacetime: the Z4c formulation and its relatives (CCZ4, Z4cc, BSSN), the gauge, the grid it is evolved on,
//! the outer boundary, how matter couples to it, and the linear partner of a run.
//!
//! - [`z4c`]: the variables, conversion from and to ADM, the formulation ([`z4c::Formulation`]), the gauge
//!   ([`z4c::Gauge`], [`z4c::Lapse`], [`z4c::Shift`]) and the upwind stencils.
//! - [`z4c_grid`]: [`z4c_grid::Z4cGrid`], Z4c on one grid (fourth-order finite differences, Kreiss–Oliger
//!   dissipation, Sommerfeld/NewRad boundaries), with the constraints and the ADM quantities.
//! - [`matter`]: the [`matter::Matter`] trait through which gravity sees any matter, with the built-in Maxwell field
//!   and massless scalar field.
//! - [`boundary`]: outer boundary conditions; [`linear`]: Maxwell plus linearised gravity on flat space;
//!   [`testbeds`]: the "Apples with Apples" testbeds.
//! - [`gh`]: the generalized harmonic formulation and black-hole excision (release 0.11).
//! - [`sgb`]: scalar–Gauss–Bonnet gravity in modified harmonic gauge (release 0.11).

pub mod boundary;
/// Cosmology in full GR: radiation, the FLRW gauge, Gaussian curvature perturbations and their induced
/// gravitational waves on a periodic box (roadmap 7g).
pub mod cosmology;
pub mod gh;
pub mod linear;
pub mod matter;
pub mod sgb;
pub mod testbeds;
pub mod z4c;
pub mod z4c_grid;
