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
//! - **Evolution:** [`z4c_grid::Z4cGrid`] (fourth-order finite differences, Kreiss–Oliger dissipation,
//!   Sommerfeld/NewRad boundaries); [`linear`] is Maxwell plus linearised gravity, the linear partner of a run.
//! - **Mesh refinement:** [`refinement_tree`]: nested boxes, boxes that follow punctures or stars, one chain of
//!   boxes per object merged when they meet, and adaptive regridding from an error criterion.
//! - **Matter:** [`matter::Matter`], with [`matter::Maxwell`], a real scalar field and the complex scalar field of boson
//!   stars ([`complex_scalar`], [`boson_star`]) and the Proca field of Proca stars ([`proca`]) built in. Your own matter (a scalar field, a fluid)
//!   implements the trait; on the GPU it also supplies device functions (`numerical_relativity_gpu::GpuMatter`).
//! - **Fluids:** general-relativistic hydrodynamics in the Valencia formulation on one level ([`fluid3d`]) and on
//!   refined grids ([`fluid_tree`]), set up from one [`fluid_options::FluidOptions`], with higher-order numerics ([`fluid_scheme`]), piecewise-polytropic equations
//!   of state ([`eos`]), the atmosphere, hydro-excision and tracer particles ([`tracers`]).
//! - **Initial data:** [`punctures`] and [`two_punctures`]: black holes (Brill–Lindquist, Bowen–York); [`xcts`]:
//!   the extended conformal thin-sandwich equations for black holes and stars; TOV stars, boosted and superposed;
//!   binary neutron stars imported from LORENE ([`lorene`]); [`initial_data`]: the conformal constraint solve for
//!   given electromagnetic fields.
//! - **Measuring:** apparent horizons with their spin and multipoles ([`horizon`]); Ψ₄ and its modes on spheres,
//!   radiated energy and angular momentum ([`psi4`], [`sphere`], [`waveforms`]); ADM mass and angular momentum and
//!   the Hamiltonian and momentum constraints (methods of [`z4c_grid::Z4cGrid`]); 3D output ([`fields_output`]).
//! - **Running:** a run file ([`runfile`], TOML) run by [`runner`] (resumable from checkpoints; on the GPU through
//!   `numerical-relativity-gpu`, bit for bit the processor's results), or [`simulation::Simulation`] advancing an
//!   [`simulation::Evolver`] with [`simulation::Observer`]s from your own code.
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
//! | [`matter::StressEnergy`] | ρ, S_i, S_ij, S | `eTtt eTtx … eTzz` (TmunuBase, the 4-tensor) |
//! | [`z4c_grid::ConstraintReport`] | Hamiltonian, momentum constraints | `H`, `M1 M2 M3` |
//!
//! Not yet: magnetic fields and tabulated nuclear equations of state (planned for release 0.10), and one run across
//! several GPUs. See <https://numericalsolution.com> for the roadmap.


pub mod boundary;
/// The checkpoint container of 0.10 (not yet used by the runners).
pub mod checkpoint;
/// Boson stars (roadmap 5i): equilibrium solutions, boosted and superposed initial data for the complex scalar field.
pub mod boson_star;
/// A complex scalar field as built-in matter (roadmap 5i), its potentials and its Noether charge.
pub mod complex_scalar;
/// Equations of state: the Γ-law ideal gas and piecewise polytropes with a thermal part (roadmap 5e).
pub mod eos;
/// 3D output for ParaView and VisIt (XDMF + HDF5): the `fields` observer.
pub mod fields_output;
pub mod flux;
/// Relativistic perfect fluid, 1D special relativity: the Riemann-problem tests of the numerics.
pub mod fluid;
/// Relativistic perfect fluid on a curved slice (Valencia formulation), coupled to Z4c; TOV stars.
pub mod fluid3d;
pub mod fluid_budget;
pub mod fluid_cells;
/// The fluid's options: equation of state, atmosphere and numerical scheme in one value ([`fluid_options::FluidOptions`]).
pub mod fluid_options;
pub mod fluid_scheme;
pub mod fluid_tree;
/// Binary-neutron-star initial data imported from FUKA (evaluated by the external tool `fuka-export`; roadmap 0.10).
pub mod fuka;
/// The generalized harmonic formulation and black-hole excision (roadmap 7b, 2n; release 0.11).
pub mod gh;
pub mod horizon;
pub mod initial_data;
pub mod linear;
/// Binary-neutron-star initial data imported from LORENE (evaluated by the external tool `lorene-export`).
pub mod lorene;
pub mod m1;
pub mod matter;
pub mod output;
pub mod extension;
/// The failure snapshot of a stopped refined fluid run: the offending box's state, its parent's and the last fine steps'.
pub mod failure;
pub mod maxwell;
pub mod mhd;
pub mod multigrid;
pub mod neutrinos;
pub mod poisson;
/// A complex massive vector (Proca) field as built-in matter, its Noether charge, and Proca stars ([`proca::star`]).
pub mod proca;
pub mod psi4;
pub mod punctures;
pub mod radiation;
pub mod refinement;
pub mod refinement_tree;
pub mod waveforms;
pub mod registry;
pub mod runfile;
pub mod run;
pub mod runner;
/// Scalar–Gauss–Bonnet gravity in modified harmonic gauge (roadmap 5k): the equations at a point.
pub mod sgb;
pub mod simulation;
pub mod sphere;
pub mod testbeds;
/// Tracer particles carried by the fluid, with their histories (the `tracers` observer).
pub mod tracers;
pub mod two_punctures;
/// Initial data in the extended conformal thin-sandwich formulation: Newton–Krylov on the coupled system, punctures, matter.
pub mod xcts;
pub mod z4c;
pub mod z4c_grid;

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
