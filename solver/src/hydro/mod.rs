//! Fluids: general-relativistic hydrodynamics in the Valencia formulation on one level ([`fluid3d`]) and on refined
//! grids ([`fluid_cells`], [`fluid_tree`]), set up from one [`fluid_options::FluidOptions`]; the numerics
//! ([`fluid_scheme`]), equations of state ([`eos`]), magnetic fields ([`mhd`]), neutrinos (leakage, [`neutrinos`];
//! two-moment transport, [`m1`]), tracer particles ([`tracers`]), the rest-mass budget ([`fluid_budget`]) and the
//! failure snapshot of a stopped run ([`failure`]). [`fluid`] is the 1D special-relativistic fluid of the
//! Riemann-problem tests.

pub mod eos;
pub mod failure;
pub mod fluid;
pub mod fluid3d;
pub mod fluid_budget;
pub mod fluid_cells;
pub mod fluid_options;
pub mod fluid_scheme;
pub mod fluid_tree;
pub mod m1;
pub mod mhd;
pub mod neutrinos;
mod prolong_fallback;
pub mod tracers;
