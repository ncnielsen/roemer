#![doc(html_logo_url = "https://numericalsolution.com/img/roemer/roemer-mark.svg", html_favicon_url = "https://numericalsolution.com/img/roemer/roemer-mark.ico")]
// (without the feature, internal functions that only other crates use look unused, and the documentation names internal modules)
#![cfg_attr(not(feature = "internals"), allow(dead_code, unused_imports, rustdoc::private_intra_doc_links))]
//! # Roemer
//!
//! Roemer is open numerical-relativity software in Rust; this crate, `roemer-core` (in code `numerical_relativity`), is its core (the
//! facade crate `roemer` re-exports it). The name honours Ole Rømer, who first measured the speed of light.
//!
//! Numerical relativity in Rust: the Einstein equations in the Z4c formulation (also CCZ4, Z4cc and BSSN; 1+log or
//! harmonic lapse, Gamma-driver or harmonic shift) with fixed, moving and adaptive mesh refinement, black holes and
//! neutron stars, the standard measurements, and run files that describe any of it.
//!
//! - **Evolution:** [`spacetime::z4c_grid::Z4cGrid`] (fourth-order finite differences, Kreiss–Oliger dissipation,
//!   Sommerfeld/NewRad boundaries); [`spacetime::linear`] is Maxwell plus linearised gravity, the linear partner of a run.
//! - **Mesh refinement:** [`mesh::refinement_tree`]: nested boxes, boxes that follow punctures or stars, one chain of
//!   boxes per object merged when they meet, and adaptive regridding from an error criterion.
//! - **Matter:** [`spacetime::matter::Matter`], with [`spacetime::matter::Maxwell`], a real scalar field and the complex scalar field of boson
//!   stars ([`fields::complex_scalar`], [`initial_data::boson_star`]) and the Proca field of Proca stars ([`fields::proca`]) built in. Your own matter (a scalar field, a fluid)
//!   is best written as a [`spacetime::matter::PointMatter`]: functions of a point, once for the processor and for cards.
//! - **Fluids:** general-relativistic hydrodynamics in the Valencia formulation on one level ([`hydro::fluid3d`]) and on
//!   refined grids ([`hydro::fluid_tree`]), set up from one [`hydro::fluid_options::FluidOptions`], with higher-order
//!   numerics ([`hydro::fluid_scheme`]), equations of state ([`hydro::eos`]: piecewise polytropes, tables), magnetic
//!   fields ([`hydro::mhd`]), neutrinos ([`hydro::neutrinos`], [`hydro::m1`]), the atmosphere, hydro-excision and tracer
//!   particles ([`hydro::tracers`]).
//! - **Initial data:** [`initial_data::punctures`] and [`initial_data::two_punctures`]: black holes (Brill–Lindquist, Bowen–York); [`initial_data::xcts`]:
//!   the extended conformal thin-sandwich equations for black holes and stars; TOV stars, boosted and superposed;
//!   binary neutron stars imported from LORENE ([`initial_data::lorene`]) and FUKA ([`initial_data::fuka`]);
//!   [`initial_data::einstein_maxwell`]: the conformal constraint solve for
//!   given electromagnetic fields.
//! - **Measuring:** apparent horizons with their spin and multipoles ([`analysis::horizon`]); Ψ₄ and its modes on spheres,
//!   radiated energy and angular momentum ([`analysis::psi4`], [`analysis::sphere`],
//!   [`analysis::waveforms`]); ADM mass and angular momentum and
//!   the Hamiltonian and momentum constraints (methods of [`spacetime::z4c_grid::Z4cGrid`]); 3D output
//!   ([`analysis::fields_output`]).
//! - **Running:** a run file ([`run::runfile`], TOML) run by [`run::runner`] (resumable from checkpoints; on the GPU through
//! `roemer-gpu`, results computationally equivalent (identical to the last bit) to the processor's), or
//! [`run::simulation::Simulation`]   advancing an [`run::simulation::Evolver`] with [`run::simulation::Observer`]s from
//! your own code.
//!
//! Units: G = c = 1 (Gaussian electromagnetic units).
//!
//! ## Names, and their Einstein Toolkit counterparts
//!
//! | Here | Meaning | Einstein Toolkit (McLachlan `ML_BSSN`/`ML_CCZ4`, `ADMBase`, `TmunuBase`) |
//! |---|---|---|
//! | χ (`Z_CHI`) | conformal factor (det γ)^(−1/3) | `phi` (a different function of det γ) |
//! | γ̃_ij (`Z_GT`) | conformal metric | `gt11 … gt33` |
//! | K̂ (`Z_KHAT`) | K − 2Θ | `trK` |
//! | Ã_ij (`Z_AT`) | trace-free conformal extrinsic curvature | `At11 … At33` |
//! | Θ (`Z_THETA`) | Z4 constraint variable | `Theta` (ML_CCZ4) |
//! | Γ̃^i (`Z_GAM`) | conformal connection | `Xt1 Xt2 Xt3` |
//! | α (`Z_ALPHA`), β^i (`Z_BETA`) | lapse, shift | `alp`, `betax …` (ADMBase); `alpha`, `beta1 …` (ML) |
//! | γ_ij, K_ij (derived) | physical metric, extrinsic curvature | `gxx … gzz`, `kxx … kzz` (ADMBase) |
//! | [`spacetime::matter::StressEnergy`] | ρ, S_i, S_ij, S | `eTtt eTtx … eTzz` (TmunuBase, the 4-tensor) |
//! | [`spacetime::z4c_grid::ConstraintReport`] | Hamiltonian, momentum constraints | `H`, `M1 M2 M3` |
//!
//!
//! ## The modules
//!
//! The crate is grouped into a few modules; [`prelude`] brings the common types
//! into scope with one `use numerical_relativity::prelude::*;`.
//!
//! | Module | What is in it |
//! |---|---|
//! | [`prelude`] | the common types in one import |
//! | [`error`] | the crate's [`Error`] and [`Result`] |
//! | [`run`] | run files ([`run::runfile`]) and running them ([`run::runner`]), the registry and extensions ([`run::registry`], [`run::extension`]), the output file ([`run::output`]), your own loop ([`run::simulation`]), observers of run files ([`run::Observer`]) |
//! | [`spacetime`] | the Z4c formulation and gauge ([`spacetime::z4c`]), the grid ([`spacetime::z4c_grid`]), matter coupling ([`spacetime::matter`]), hyperboloidal slices ([`spacetime::hyperboloidal`], *experimental*) |
//! | [`mesh`] | refinement boxes ([`mesh::refinement_tree`], adaptive regridding), fixed nested boxes ([`mesh::refinement`]) |
//! | [`hydro`] | fluids on one level and on boxes, equations of state |
//! | [`fields`] | Maxwell on a curved slice, the complex scalar field, the Proca field and Proca stars |
//! | [`initial_data`] | punctures, TwoPunctures, XCTS, boson stars |
//! | [`analysis`] | horizons, Ψ₄, spheres, waveforms |
//!
//! ## What is promised
//!
//! What this documentation shows without the feature `internals` is what programs are meant to build on. The feature opens the rest: the kernels, the run
//! loop, checkpoints, the imports of LORENE and FUKA, generalized harmonic and scalar–Gauss–Bonnet evolution (`spacetime::gh`, `spacetime::sgb`), cosmology, neutrinos and
//! magnetic fields (`hydro::neutrinos`, `hydro::m1`, `hydro::mhd`), extraction to null infinity (`cce`) and the testbeds. Those change without notice. All of them are
//! reached through run files without it.
//!
//! Parts marked *experimental* run but are not yet validated against their published references.

/// Modules without a promise: public with the feature `internals`, else for this crate alone.
macro_rules! internals {
    ($($(#[$a:meta])* mod $m:ident;)*) => { $(
        #[cfg(feature = "internals")]
        $(#[$a])*
        pub mod $m;
        #[cfg(not(feature = "internals"))]
        $(#[$a])*
        pub(crate) mod $m;
    )* };
}

pub mod analysis;
pub mod error;
pub mod fields;
pub mod hydro;
internals! {
    /// Cauchy-characteristic extraction: the worldtube observer and the characteristic evolution to null infinity.
    mod cce;
    mod convergence;
    mod flat;
}
pub mod initial_data;
pub mod mesh;
pub mod prelude;
pub mod run;
pub mod spacetime;

pub use error::{Error, Result};

/// The equations against answers from independent programs (`tools/reference-points`).
#[cfg(test)]
mod reference_points_tests;

/// The guide's Rust examples, compiled (and the light ones run) by `cargo test --doc`: the chapters whose examples
/// use this crate alone (those with the GPU crate are in `roemer-gpu`, the extension chapter in `roemer`).
#[cfg(doctest)]
mod guide_examples {
    #[doc = include_str!("../../docs/guide/src/black-holes.md")]
    mod black_holes {}
    #[doc = include_str!("../../docs/guide/src/boson-stars.md")]
    mod boson_stars {}
    #[doc = include_str!("../../docs/guide/src/proca-stars.md")]
    mod proca_stars {}
    #[doc = include_str!("../../docs/guide/src/hyperboloidal.md")]
    mod hyperboloidal {}
    #[doc = include_str!("../../docs/guide/src/initial-data.md")]
    mod initial_data {}
    #[doc = include_str!("../../docs/guide/src/library.md")]
    mod library {}
}
