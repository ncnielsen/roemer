//! Matter coupled to the Z4c evolution.
//!
//! Gravity sees matter only through its stress-energy in the 3+1 split
//! (ρ, S_i, S_ij, S), the role the `TmunuBase` interface plays in the Einstein
//! Toolkit. A [`Matter`] brings its own evolved fields (stored after the Z4c fields
//! at every grid point), says how they source gravity, and how they evolve on the
//! curved slice. [`Maxwell`] is the built-in implementation; users implement the
//! trait for their own matter (a scalar field, a fluid, …).
//!
//! On the GPU, a matter model also supplies CUDA device functions (see the GPU
//! crate's `GpuMatter`), checked against this Rust implementation.

use crate::spacetime::matter_rates::listed::Listed;
pub use crate::spacetime::matter_rates::near::{Near, PointMatter};
use crate::spacetime::matter_rates::{Point, Slopes, Written};
pub use crate::spacetime::real::Real;
pub use crate::spacetime::z4c_rates::StressEnergy;

/// The most matter fields a model may have (stack buffers in the right-hand side).
pub const MAX_MATTER_FIELDS: usize = 32;

/// What matter sees at one grid point.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub struct MatterPoint<'a> {
    /// This matter's fields at the point, in the order of [`Matter::field_names`].
    pub fields: &'a [f64],
    /// Physical spatial metric γ_ij (xx, xy, xz, yy, yz, zz).
    pub gamma: [f64; 6],
    /// Lapse α.
    pub alpha: f64,
    /// Shift β^i.
    pub beta: [f64; 3],
    /// Trace of the extrinsic curvature, K = K̂ + 2Θ.
    pub ktr: f64,
    /// The point in the coordinates of the run, on every box of a refinement tree too.
    pub x: [f64; 3],
}

impl<'a> MatterPoint<'a> {
    /// A point of flat space at the origin (γ_ij = δ_ij, α = 1, β^i = 0, K = 0) with these matter fields: to try a model by hand, set the other fields after.
    pub fn flat(fields: &'a [f64]) -> Self {
        Self { fields, gamma: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0], alpha: 1.0, beta: [0.0; 3], ktr: 0.0, x: [0.0; 3] }
    }

    fn spacetime(&self) -> Point<f64> {
        Point { gamma: self.gamma, alpha: self.alpha, beta: self.beta, ktr: self.ktr }
    }
}

/// First derivatives at the point: of the geometry and of the matter fields.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub struct MatterDerivs<'a> {
    /// ∂_k γ_ij, index `[k][ij]`.
    pub dgamma: [[f64; 6]; 3],
    /// ∂_k α.
    pub dalpha: [f64; 3],
    /// ∂_k β^i, index `[k][i]`.
    pub dbeta: [[f64; 3]; 3],
    /// ∂_k of each matter field, index `[field][k]`.
    pub dfields: &'a [[f64; 3]],
}

impl<'a> MatterDerivs<'a> {
    /// The derivatives in flat space (those of the geometry are zero) with these of the matter fields.
    pub fn flat(dfields: &'a [[f64; 3]]) -> Self {
        Self { dgamma: [[0.0; 6]; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dfields }
    }
}

/// Matter coupled to gravity through its stress-energy.
pub trait Matter: Send + Sync {
    /// Short name (for run files, logs and checks).
    fn name(&self) -> &str;
    /// Names of the evolved matter fields; their number fixes the storage.
    fn field_names(&self) -> &[&'static str];
    /// ρ, S_i, S_ij and S at a point.
    fn stress_energy(&self, p: &MatterPoint) -> StressEnergy;
    /// Time derivatives of the matter fields at an interior point.
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]);
    /// Outer-boundary data of field `f`: its asymptotic value and wave speed for the
    /// radiative (Sommerfeld) condition. Default: falls off to 0 at the speed of light.
    fn radiative(&self, _f: usize) -> (f64, f64) {
        (0.0, 1.0)
    }
    /// The model as `Any`, for code that needs its concrete type (e.g. the GPU crate choosing a built-in model's
    /// device functions for a run file). Default: `None`.
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        None
    }
    /// Of a model whose equations are part of the list of operations of the spacetime's, as every [`PointMatter`]'s: which one it is. A model without it is
    /// asked at every point, with [`Matter::stress_energy`] and [`Matter::rhs`].
    #[doc(hidden)]
    fn written(&self) -> Option<Written> {
        None
    }
}

/// A model of point functions is a [`Matter`]. Its operations are what a grid asks for. The two functions of [`Matter`] give the same numbers as far as
/// a [`MatterPoint`] and [`MatterDerivs`] go: a derivative that they do not hold is not a number, and so is what is made from it.
impl<M: PointMatter> Matter for M {
    fn name(&self) -> &str {
        PointMatter::name(self)
    }
    fn field_names(&self) -> &[&'static str] {
        PointMatter::field_names(self)
    }
    fn stress_energy(&self, p: &MatterPoint) -> StressEnergy {
        const NONE: f64 = f64::NAN;
        let n = p.fields.len();
        let slopes = Slopes { dgamma: [[NONE; 6]; 3], dalpha: [NONE; 3], dbeta: [[NONE; 3]; 3] };
        PointMatter::stress_energy(self, &Near::new(&p.spacetime(), &slopes, p.fields, &[[NONE; 3]; MAX_MATTER_FIELDS][..n], &[[NONE; 6]; MAX_MATTER_FIELDS][..n]))
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        out.fill(0.0);
        let slopes = Slopes { dgamma: d.dgamma, dalpha: d.dalpha, dbeta: d.dbeta };
        self.rates(&Near::new(&p.spacetime(), &slopes, p.fields, d.dfields, &[[f64::NAN; 6]; MAX_MATTER_FIELDS][..p.fields.len()]), out);
    }
    fn radiative(&self, f: usize) -> (f64, f64) {
        PointMatter::radiative(self, f)
    }
    fn written(&self) -> Option<Written> {
        Some(Written::Listed(Listed::of(self)))
    }
}

/// The functions of [`Matter`] for the built-in models.
impl Written {
    /// [`Self::stress_energy`] for a [`Matter`].
    pub(crate) fn stress_energy_at(&self, p: &MatterPoint) -> StressEnergy {
        self.stress_energy(p.fields, &p.spacetime())
    }

    /// [`Self::rates`] for a [`Matter`].
    pub(crate) fn rates_at(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        self.rates(p.fields, d.dfields, &p.spacetime(), &Slopes { dgamma: d.dgamma, dalpha: d.dalpha, dbeta: d.dbeta }, out);
    }
}

/// The electromagnetic field: Maxwell's equations on the curved slice, no charges.
/// Fields: E^i then B^i (contravariant components).
#[derive(Debug, Clone, Copy, Default)]
pub struct Maxwell;

impl Matter for Maxwell {
    fn name(&self) -> &str {
        "maxwell"
    }
    fn field_names(&self) -> &[&'static str] {
        &["e_x", "e_y", "e_z", "b_x", "b_y", "b_z"]
    }
    fn stress_energy(&self, p: &MatterPoint) -> StressEnergy {
        Written::Maxwell.stress_energy_at(p)
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        Written::Maxwell.rates_at(p, d, out);
    }
    fn written(&self) -> Option<Written> {
        Some(Written::Maxwell)
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}

/// The electromagnetic field with divergence cleaning: Maxwell's equations
/// extended by two damped scalars Ψ (cleans D_iE^i) and φ (cleans D_iB^i), damping rate `kappa` (κ, in
/// units of 1/time; violations fall as e^{−κt/2}, see [`crate::fields::maxwell::cleaning_terms`] for the equations
/// and sources). Fields: E^i, B^i, then Ψ (`psi_e`) and φ (`phi_b`). The stress–energy is Maxwell's; with
/// Ψ = φ = 0 and constraint-satisfying data the solution is Maxwell's. An option: [`Maxwell`] stays the
/// default and is unchanged.
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
pub struct MaxwellCleaning {
    /// Damping rate κ ≥ 0.
    pub kappa: f64,
}

impl MaxwellCleaning {
    /// With the damping rate `kappa` ≥ 0.
    pub const fn new(kappa: f64) -> Self {
        Self { kappa }
    }
}

impl Matter for MaxwellCleaning {
    fn name(&self) -> &str {
        "maxwell-cleaning"
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
    fn field_names(&self) -> &[&'static str] {
        &["e_x", "e_y", "e_z", "b_x", "b_y", "b_z", "psi_e", "phi_b"]
    }
    fn stress_energy(&self, p: &MatterPoint) -> StressEnergy {
        Written::MaxwellCleaning { kappa: self.kappa }.stress_energy_at(p)
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        Written::MaxwellCleaning { kappa: self.kappa }.rates_at(p, d, out);
    }
    fn written(&self) -> Option<Written> {
        Some(Written::MaxwellCleaning { kappa: self.kappa })
    }
}

/// A massless scalar field, built in, first-order form: φ, Π = (∂_t φ − β^i ∂_i φ)/α,
/// Ψ_i = ∂_i φ, with fields `phi`, `pi`, `psi_x`, `psi_y`, `psi_z`:
///   ∂_t φ = α Π + β^i Ψ_i,  ∂_t Ψ_i = ∂_i(α Π + β^j Ψ_j),
///   ∂_t Π = β^i ∂_i Π + γ^{-1/2} ∂_i(α √γ γ^ij Ψ_j) + α K Π,
/// and T_μν = ∂_μφ ∂_νφ − ½ g_μν (∂φ)². On the GPU it runs with the CUDA of
/// its `numerical_relativity_gpu::GpuMatter::cuda_source`, which is computationally equivalent (identical to the last
/// bit) to this code.
pub struct ScalarField;

impl Matter for ScalarField {
    fn name(&self) -> &str {
        "scalar-field"
    }
    fn field_names(&self) -> &[&'static str] {
        &["phi", "pi", "psi_x", "psi_y", "psi_z"]
    }
    fn stress_energy(&self, p: &MatterPoint) -> StressEnergy {
        Written::ScalarField.stress_energy_at(p)
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        Written::ScalarField.rates_at(p, d, out);
    }
    fn written(&self) -> Option<Written> {
        Some(Written::ScalarField)
    }
}
