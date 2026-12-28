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

use crate::fields::maxwell::{cleaning_terms, em_matter, maxwell_rhs, MaxwellDerivs};
use crate::spacetime::z4c::Z4cMatter;

/// Stress-energy in the 3+1 split, as it sources the Z4c equations.
pub type StressEnergy = Z4cMatter;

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
        let e = [p.fields[0], p.fields[1], p.fields[2]];
        let b = [p.fields[3], p.fields[4], p.fields[5]];
        let (rho, s_i, s_ij, s) = em_matter(&e, &b, &p.gamma);
        StressEnergy { rho, s_i, s_ij, s }
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        let e = [p.fields[0], p.fields[1], p.fields[2]];
        let b = [p.fields[3], p.fields[4], p.fields[5]];
        let mut md = MaxwellDerivs { dgamma: d.dgamma, dalpha: d.dalpha, dbeta: d.dbeta, ..Default::default() };
        for k in 0..3 {
            for i in 0..3 {
                md.de[k][i] = d.dfields[i][k];
                md.db[k][i] = d.dfields[3 + i][k];
            }
        }
        let (edot, bdot) = maxwell_rhs(&e, &b, &p.gamma, p.ktr, p.alpha, &p.beta, &[0.0; 3], &md);
        out[..3].copy_from_slice(&edot);
        out[3..6].copy_from_slice(&bdot);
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
        Maxwell.stress_energy(p)
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        let e = [p.fields[0], p.fields[1], p.fields[2]];
        let b = [p.fields[3], p.fields[4], p.fields[5]];
        let mut md = MaxwellDerivs { dgamma: d.dgamma, dalpha: d.dalpha, dbeta: d.dbeta, ..Default::default() };
        for k in 0..3 {
            for i in 0..3 {
                md.de[k][i] = d.dfields[i][k];
                md.db[k][i] = d.dfields[3 + i][k];
            }
        }
        let (edot, bdot) = maxwell_rhs(&e, &b, &p.gamma, p.ktr, p.alpha, &p.beta, &[0.0; 3], &md);
        let (ge, gb, psidot, phidot) =
            cleaning_terms(&e, &b, p.fields[6], p.fields[7], &p.gamma, p.alpha, &p.beta, self.kappa, &md, &d.dfields[6], &d.dfields[7]);
        for i in 0..3 {
            out[i] = edot[i] + ge[i];
            out[3 + i] = bdot[i] + gb[i];
        }
        out[6] = psidot;
        out[7] = phidot;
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
fn sf_inverse(g: &[f64; 6]) -> ([f64; 6], f64) {
    let [xx, xy, xz, yy, yz, zz] = *g;
    let det = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
    ([(yy * zz - yz * yz) / det, (xz * yz - xy * zz) / det, (xy * yz - xz * yy) / det, (xx * zz - xz * xz) / det, (xy * xz - xx * yz) / det, (xx * yy - xy * xy) / det], det)
}
fn sf_sym(i: usize, j: usize) -> usize {
    [[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j]
}
impl Matter for ScalarField {
    fn name(&self) -> &str {
        "scalar-field"
    }
    fn field_names(&self) -> &[&'static str] {
        &["phi", "pi", "psi_x", "psi_y", "psi_z"]
    }
    fn stress_energy(&self, p: &MatterPoint) -> StressEnergy {
        let (gi, _) = sf_inverse(&p.gamma);
        let (pi, psi) = (p.fields[1], [p.fields[2], p.fields[3], p.fields[4]]);
        let mut psi2 = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                psi2 += gi[sf_sym(i, j)] * psi[i] * psi[j];
            }
        }
        let mut s_ij = [0.0; 6];
        for i in 0..3 {
            for j in i..3 {
                s_ij[sf_sym(i, j)] = psi[i] * psi[j] - 0.5 * p.gamma[sf_sym(i, j)] * (psi2 - pi * pi);
            }
        }
        StressEnergy { rho: 0.5 * (pi * pi + psi2), s_i: [-pi * psi[0], -pi * psi[1], -pi * psi[2]], s_ij, s: -0.5 * psi2 + 1.5 * pi * pi }
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        let (pi, psi) = (p.fields[1], [p.fields[2], p.fields[3], p.fields[4]]);
        let (gi, det) = sf_inverse(&p.gamma);
        let sqrtg = det.sqrt();
        let mut dgi = [[0.0; 6]; 3];
        let mut dsq = [0.0; 3];
        for k in 0..3 {
            for a in 0..3 {
                for b in a..3 {
                    let mut v = 0.0;
                    for c in 0..3 {
                        for e in 0..3 {
                            v -= gi[sf_sym(a, c)] * d.dgamma[k][sf_sym(c, e)] * gi[sf_sym(e, b)];
                        }
                    }
                    dgi[k][sf_sym(a, b)] = v;
                }
            }
            let mut tr = 0.0;
            for a in 0..3 {
                for b in 0..3 {
                    tr += gi[sf_sym(a, b)] * d.dgamma[k][sf_sym(a, b)];
                }
            }
            dsq[k] = 0.5 * sqrtg * tr;
        }
        let (dpi, dpsi) = (d.dfields[1], [d.dfields[2], d.dfields[3], d.dfields[4]]);
        out[0] = p.alpha * pi + p.beta[0] * psi[0] + p.beta[1] * psi[1] + p.beta[2] * psi[2];
        for i in 0..3 {
            let mut v = d.dalpha[i] * pi + p.alpha * dpi[i];
            for j in 0..3 {
                v += d.dbeta[i][j] * psi[j] + p.beta[j] * dpsi[j][i];
            }
            out[2 + i] = v;
        }
        let mut div = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                let g = gi[sf_sym(i, j)];
                div += (d.dalpha[i] * sqrtg * g + p.alpha * dsq[i] * g + p.alpha * sqrtg * dgi[i][sf_sym(i, j)]) * psi[j] + p.alpha * sqrtg * g * dpsi[j][i];
            }
        }
        out[1] = p.beta[0] * dpi[0] + p.beta[1] * dpi[1] + p.beta[2] * dpi[2] + div / sqrtg + p.alpha * p.ktr * pi;
    }
}
