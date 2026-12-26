//! Fluids: general-relativistic hydrodynamics in the Valencia formulation on one level ([`fluid3d`]) and on refined
//! grids ([`fluid_cells`], [`fluid_tree`]), set up from one [`fluid_options::FluidOptions`]; the numerics
//! ([`fluid_scheme`]), equations of state ([`eos`]), magnetic fields ([`mhd`]), neutrinos (leakage, [`neutrinos`];
//! two-moment transport, [`m1`]), tracer particles ([`tracers`]), the rest-mass budget ([`fluid_budget`]) and the
//! failure snapshot of a stopped run ([`failure`]). [`fluid`] is the 1D special-relativistic fluid of the
//! Riemann-problem tests.

pub mod eos;
pub mod fluid3d;
pub mod fluid_options;
pub mod fluid_scheme;
pub mod fluid_tree;
internals! {
    mod failure;
    mod fluid;
    mod fluid_budget;
    mod fluid_cells;
    mod m1;
    mod mhd;
    mod neutrinos;
    mod tracers;
}
mod points_to_cells;
mod prolong_fallback;
