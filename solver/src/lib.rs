#![doc(html_logo_url = "https://numericalsolution.com/img/roemer/roemer-mark.svg", html_favicon_url = "https://numericalsolution.com/img/roemer/roemer-mark.ico")]
//! # Roemer
//!
//! Roemer is open numerical-relativity software in Rust; this crate, `numerical-relativity`, is its core (the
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
//!   implements the trait; on the GPU it also supplies device functions (`numerical_relativity_gpu::GpuMatter`).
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
//!   `numerical-relativity-gpu`, bit for bit the processor's results), or [`run::simulation::Simulation`]
//!   advancing an [`run::simulation::Evolver`] with [`run::simulation::Observer`]s from your own code.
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
//! Not yet: one run across several GPUs. See <https://numericalsolution.com> for the roadmap.

//!
//! ## The modules
//!
//! The crate is grouped into a few modules (since 0.10, interface review B9); [`prelude`] brings the common types
//! into scope with one `use numerical_relativity::prelude::*;`.
//!
//! | Module | What is in it |
//! |---|---|
//! | [`spacetime`] | the Z4c formulation and gauge ([`spacetime::z4c`]), the grid ([`spacetime::z4c_grid`]), matter coupling ([`spacetime::matter`]), boundaries, linear partner, testbeds |
//! | [`mesh`] | refinement boxes ([`mesh::refinement_tree`], adaptive regridding), fixed nested boxes ([`mesh::refinement`]) |
//! | [`hydro`] | fluids on one level and on boxes, equations of state, MHD, neutrinos (leakage, M1), tracers, the rest-mass budget, failure snapshots |
//! | [`fields`] | Maxwell on a curved slice, the complex scalar field, the Proca field and Proca stars |
//! | [`initial_data`] | punctures, TwoPunctures, XCTS, boson stars, LORENE and FUKA imports, Einstein–Maxwell data, the Poisson and multigrid solvers |
//! | [`analysis`] | horizons, Ψ₄, spheres, waveforms, fluxes, wave-zone radiation, 3D output |
//! | [`run`] | the run loop, run files, the runner and its GPU-facing traits ([`run::runner::Backend`] and the steppers), the registry and extensions, checkpoints, the output file, [`run::simulation`] |
//! | [`error`] | the crate's [`Error`] |
//!
//! **The paths of 0.9 keep working for one release.** `numerical_relativity::z4c_grid::Z4cGrid` still names the same
//! type as `numerical_relativity::spacetime::z4c_grid::Z4cGrid`: every old top-level module is a deprecated alias of
//! its new place (hidden from these pages), and goes in 0.11. The four types whose names clashed were renamed, the old
//! names kept as deprecated aliases: `refinement_tree::Criterion` → [`mesh::refinement_tree::RefineCriterion`],
//! `tracers::Criterion` → [`hydro::tracers::UnboundCriterion`], `tracers::Sample` → [`hydro::tracers::TracerSample`],
//! `lorene::Sample` → [`initial_data::lorene::ImportedPoint`], `refinement_tree::Shift` →
//! [`mesh::refinement_tree::BoxMove`] (the gauge's [`spacetime::z4c::Shift`] keeps its name) and `xcts::ScalarField` →
//! [`initial_data::xcts::ScalarFn`] (the matter [`spacetime::matter::ScalarField`] keeps its name).
//!
//! | 0.9 path | 0.10 path |
//! |---|---|
//! | `z4c`, `z4c_grid`, `matter`, `boundary`, `linear`, `testbeds` | `spacetime::…` |
//! | `refinement_tree`, `refinement` | `mesh::…` |
//! | `fluid`, `fluid3d`, `fluid_cells`, `fluid_tree`, `fluid_scheme`, `fluid_options`, `fluid_budget`, `eos`, `mhd`, `m1`, `neutrinos`, `tracers`, `failure` | `hydro::…` |
//! | `maxwell`, `complex_scalar`, `proca` | `fields::…` |
//! | `punctures`, `two_punctures`, `xcts`, `boson_star`, `lorene`, `fuka`, `poisson`, `multigrid` | `initial_data::…` |
//! | `initial_data::solve_with_momentum` and the other items of 0.9's `initial_data` | `initial_data::einstein_maxwell::…` |
//! | `horizon`, `psi4`, `sphere`, `waveforms`, `flux`, `radiation`, `fields_output` | `analysis::…` |
//! | `runfile`, `runner`, `registry`, `checkpoint`, `simulation`, `output`, `extension` | `run::…` |

pub mod analysis;
pub mod error;
pub mod fields;
pub mod hydro;
/// Problems with known answers for the convergence tests (D26, D30): exact solutions shared by the processor's and
/// the GPU's tests.
pub mod convergence;
pub mod initial_data;
pub mod mesh;
pub mod prelude;
pub mod run;
pub mod spacetime;

pub use error::{Error, Result};

/// The 0.9 top-level modules, each a deprecated alias of its 0.10 place, kept for one release (interface review B9).
macro_rules! moved {
    ($($old:ident => $group:ident),* $(,)?) => {$(
        #[doc(hidden)]
        #[deprecated(since = "0.10.0", note = "moved into a module group (`spacetime`, `mesh`, `hydro`, `fields`, `initial_data`, `analysis` or `run`; interface review B9): see the crate's documentation; the old path goes in 0.11")]
        pub mod $old {
            pub use crate::$group::$old::*;
        }
    )*};
}

moved! {
    boundary => spacetime, linear => spacetime, matter => spacetime, testbeds => spacetime, z4c => spacetime,
    z4c_grid => spacetime,
    refinement => mesh, refinement_tree => mesh,
    eos => hydro, failure => hydro, fluid => hydro, fluid3d => hydro, fluid_budget => hydro, fluid_cells => hydro,
    fluid_options => hydro, fluid_scheme => hydro, fluid_tree => hydro, m1 => hydro, mhd => hydro, neutrinos => hydro,
    tracers => hydro,
    complex_scalar => fields, maxwell => fields, proca => fields,
    boson_star => initial_data, fuka => initial_data, lorene => initial_data, multigrid => initial_data,
    poisson => initial_data, punctures => initial_data, two_punctures => initial_data, xcts => initial_data,
    fields_output => analysis, flux => analysis, horizon => analysis, psi4 => analysis, radiation => analysis,
    sphere => analysis, waveforms => analysis,
    checkpoint => run, extension => run, output => run, registry => run, runfile => run, runner => run,
    simulation => run,
}

/// The guide's Rust examples, compiled (and the light ones run) by `cargo test --doc`: the chapters whose examples
/// use this crate alone (those with the GPU crate are in `numerical-relativity-gpu`, the extension chapter in `roemer`).
#[cfg(doctest)]
mod guide_examples {
    #[doc = include_str!("../../docs/guide/src/black-holes.md")]
    mod black_holes {}
    #[doc = include_str!("../../docs/guide/src/boson-stars.md")]
    mod boson_stars {}
    #[doc = include_str!("../../docs/guide/src/proca-stars.md")]
    mod proca_stars {}
    #[doc = include_str!("../../docs/guide/src/initial-data.md")]
    mod initial_data {}
    #[doc = include_str!("../../docs/guide/src/library.md")]
    mod library {}
}
