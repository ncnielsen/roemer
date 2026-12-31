//! A complex massive vector field (Proca field) as built-in matter: the matter of Proca stars
//! ([`star`]). Self-contained: the field ([`ProcaField`]), its Noether charge, and the stars in the submodule.
//!
//! **Conventions** (Brito, Cardoso, Herdeiro & Radu 2016, arXiv:1508.05395, "Proca stars"): the action
//! S = ∫ √−g [R/(16π) − ¼ F_ab F̄^ab − ½ μ² A_a Ā^a] d⁴x with F = dA, G = c = ħ = 1; Proca's equations
//! ∇_a F^ab = μ² A^b imply the Lorenz condition ∇_a A^a = 0, and
//! T_ab = F_c(a F̄_b)^c − ¼ g_ab F_cd F̄^cd + μ² [A_(a Ā_b) − ½ g_ab A_c Ā^c].
//! Writing A = A_R + i A_I, this is two real Proca fields with the usual normalisation, each with
//! T_ab = F_ac F_b^c − ¼ g_ab F² + μ² (A_a A_b − ½ g_ab A²).
//!
//! **3+1 form** (Zilhão, Witek & Cardoso 2015, arXiv:1505.00797, eqs. 2.10–2.16, with the constraint-damping variable Z;
//! the same system as Sanchis-Gual et al. 2017, arXiv:1702.04532, eqs. 22–25). For each real part:
//! the scalar potential Φ = −n^a A_a, the vector potential a_i = γ^a_i A_a, the electric field
//! E_i = γ^a_i F_ab n^b, and Z:
//!   ∂_t a_i = −α (E_i + D_i Φ) − Φ D_i α + L_β a_i,
//!   ∂_t E^i = α (K E^i + D^i Z + μ² a^i + ε^ijk D_j B_k) − ε^ijk B_j D_k α + L_β E^i,
//!   ∂_t Φ  = −a^i D_i α + α (K Φ − D_i a^i − Z) + L_β Φ,
//!   ∂_t Z  = α (D_i E^i + μ² Φ − κ Z) + L_β Z,
//! with the magnetic field B^i = ε^ijk D_j a_k and the Gauss constraint D_i E^i + μ² Φ = 0, damped through Z at the
//! rate κ (Z = 0 is the original system). The matter interface gives first derivatives only (as for the scalar
//! fields, whose gradients are evolved), so the curl of a is evolved as well: b^i = [ijk] ∂_j a_k (the coordinate
//! curl, a density; B^i = b^i/√γ), with ∂_t b^i = [ijk] ∂_j W_k, W_k = ∂_t a_k − ∂_k(β^l a_l − αΦ)
//! = −α E_k − (β × b)_k. Its constraint b = curl a is kept like the scalar fields' Ψ = ∂φ. The term
//! α ε^ijk D_j B_k − ε^ijk B_j D_k α is written as (1/√γ) [ijk] ∂_j(α γ_kl b^l/√γ).
//!
//! **Sources** (each part, summed): ρ = ½(E² + B²) + ½ μ² (Φ² + a²), S_i = ε_ijk E^j B^k + μ² Φ a_i,
//! S_ij = −(E_i E_j + B_i B_j) + μ² a_i a_j + γ_ij [½(E² + B²) − ½ μ²(a² − Φ²)], S = ½(E² + B²) + μ²(3/2 Φ² − ½ a²)
//! (Sanchis-Gual et al. eqs. 27–30 with their 4πG = 1 scaling undone).
//!
//! **Noether charge** (Brito et al.): j^a = (i/2)(F̄^ab A_b − F^ab Ā_b) = F_I^ab A_Rb − F_R^ab A_Ib, and
//! Q = ∫ √−g j^t d³x = ∫ √γ (E_I^i a_Ri − E_R^i a_Ii) d³x, positive for a star A ∝ e^{−iωt}, ω > 0 (Brito et al.'s
//! convention; note the opposite sign of the exponent to the boson stars of [`crate::initial_data::boson_star`]).
//!
//! On the GPU the field runs with the CUDA of `roemer_gpu::proca`, which equals this code operation for
//! operation (computationally equivalent, identical to the last bit).

#![allow(clippy::needless_range_loop)] // index loops in the tensors' notation (and the CUDA's order)

use crate::spacetime::matter::{Matter, MatterDerivs, MatterPoint, StressEnergy};
pub use crate::spacetime::matter_rates::proca::{P_A, P_B, P_E, P_FIELDS, P_PHI, P_Z};
use crate::spacetime::matter_rates::Written;
use crate::mesh::refinement_tree::RefinedTree;
use crate::spacetime::z4c::{Z_CHI, Z4C_FIELDS};
use crate::spacetime::z4c_grid::{floored_chi, Z4cGrid};

pub mod star;

/// Field names: Φ (re, im), a_i (re x, y, z; im x, y, z), E^i (re, im), b^i (re, im), Z (re, im).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const FIELD_NAMES: [&str; 22] = [
    "phi_re", "phi_im", "a_re_x", "a_re_y", "a_re_z", "a_im_x", "a_im_y", "a_im_z", "e_re_x", "e_re_y", "e_re_z", "e_im_x", "e_im_y", "e_im_z", "b_re_x", "b_re_y", "b_re_z", "b_im_x", "b_im_y",
    "b_im_z", "z_re", "z_im",
];

/// The complex Proca field of mass `mu` with Gauss-constraint damping `kappa` (22 evolved fields per point, in the
/// order of [`FIELD_NAMES`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ProcaField {
    /// The field's mass μ (Proca stars: μ = 1, the unit of length 1/μ).
    pub mu: f64,
    /// The damping rate κ of the Gauss constraint (Zilhão et al. 2015 use κ = 1 in units of the black-hole mass).
    pub kappa: f64,
}

impl ProcaField {
    pub fn new(mu: f64, kappa: f64) -> Self {
        Self { mu, kappa }
    }
}

impl Matter for ProcaField {
    fn name(&self) -> &str {
        "proca-field"
    }
    fn field_names(&self) -> &[&'static str] {
        &FIELD_NAMES
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
    fn stress_energy(&self, p: &MatterPoint, _: &MatterDerivs) -> StressEnergy {
        Written::ProcaField { mu: self.mu, kappa: self.kappa }.stress_energy_at(p)
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        Written::ProcaField { mu: self.mu, kappa: self.kappa }.rates_at(p, d, out);
    }
    fn written(&self) -> Option<Written> {
        Some(Written::ProcaField { mu: self.mu, kappa: self.kappa })
    }
}

/// The Noether-charge density √γ (E_I^i a_Ri − E_R^i a_Ii) at a point of a grid whose matter is a [`ProcaField`]
/// (√γ = χ^{-3/2}, since det γ̃ = 1).
fn charge_density(row: &[f64]) -> f64 {
    let chi = floored_chi(row[Z_CHI]);
    let m = &row[Z4C_FIELDS..];
    let sqrtg = 1.0 / (chi * chi.sqrt());
    let mut s = 0.0;
    for i in 0..3 {
        s += m[P_E + 3 + i] * m[P_A + i] - m[P_E + i] * m[P_A + 3 + i];
    }
    sqrtg * s
}

/// |Φ| = √(Φ_R² + Φ_I²) at a point (for a star at rest, the central value is time independent).
fn abs_phi(row: &[f64]) -> f64 {
    let m = &row[Z4C_FIELDS..];
    (m[P_PHI] * m[P_PHI] + m[P_PHI + 1] * m[P_PHI + 1]).sqrt()
}

fn check_grid(g: &Z4cGrid) {
    assert!(g.matter().is_some_and(|m| m.name() == "proca-field"), "the grid's matter must be the Proca field");
}

/// The Noether charge Q = ∫ √γ (E_I^i a_Ri − E_R^i a_Ii) d³x on one grid (trapezoidal rule).
pub fn noether_charge(g: &Z4cGrid) -> f64 {
    check_grid(g);
    let (n, h, st) = (g.n(), g.h(), g.raw().len() / g.n().pow(3));
    let w = |i: usize| if i == 0 || i == n - 1 { 0.5 } else { 1.0 };
    let mut s = 0.0;
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let b = g.index(ix, iy, iz);
                s += w(ix) * w(iy) * w(iz) * charge_density(&g.raw()[b..b + st]);
            }
        }
    }
    s * h * h * h
}

/// The Noether charge on a hierarchy of boxes, each point weighted by the volume it owns and no finer box covers (the
/// weights of [`crate::fields::complex_scalar::noether_charge_tree`]).
pub fn noether_charge_tree(r: &RefinedTree) -> f64 {
    for node in r.levels.iter().flatten() {
        check_grid(&node.grid);
    }
    crate::fields::complex_scalar::volume_sum_tree(r, charge_density)
}

/// The largest |Φ| on the finest level (a star's central scalar potential).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn max_abs_phi_tree(r: &RefinedTree) -> f64 {
    let level = r.levels.last().unwrap();
    let mut m = 0.0f64;
    for node in level {
        let g = &node.grid;
        let st = g.raw().len() / g.n().pow(3);
        for row in g.raw().chunks(st) {
            m = m.max(abs_phi(row));
        }
    }
    m
}

/// The Gauss constraint D_i E^i + μ² Φ of both parts at the interior points of a grid (fourth-order centred
/// differences of √γ E^i), as the root mean square over the points within `r_out` of the grid's centre:
/// (re, im).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn gauss_constraint_rms(g: &Z4cGrid, mu: f64, r_out: f64) -> [f64; 2] {
    check_grid(g);
    let (n, h, st) = (g.n(), g.h(), g.raw().len() / g.n().pow(3));
    let raw = g.raw();
    let val = |ix: usize, iy: usize, iz: usize, c: usize, i: usize| -> f64 {
        let row = &raw[g.index(ix, iy, iz)..g.index(ix, iy, iz) + st];
        let chi = floored_chi(row[Z_CHI]);
        row[Z4C_FIELDS + P_E + 3 * c + i] / (chi * chi.sqrt())
    };
    let mut sum = [0.0; 2];
    let mut cnt = 0usize;
    for ix in 2..n - 2 {
        for iy in 2..n - 2 {
            for iz in 2..n - 2 {
                let x = g.point(ix, iy, iz);
                if (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt() > r_out {
                    continue;
                }
                let row = &raw[g.index(ix, iy, iz)..g.index(ix, iy, iz) + st];
                let chi = floored_chi(row[Z_CHI]);
                let sqrtg = 1.0 / (chi * chi.sqrt());
                for c in 0..2 {
                    let d4 = |m2: f64, m1: f64, p1: f64, p2: f64| (m2 - 8.0 * m1 + 8.0 * p1 - p2) / (12.0 * h);
                    let div = d4(val(ix - 2, iy, iz, c, 0), val(ix - 1, iy, iz, c, 0), val(ix + 1, iy, iz, c, 0), val(ix + 2, iy, iz, c, 0))
                        + d4(val(ix, iy - 2, iz, c, 1), val(ix, iy - 1, iz, c, 1), val(ix, iy + 1, iz, c, 1), val(ix, iy + 2, iz, c, 1))
                        + d4(val(ix, iy, iz - 2, c, 2), val(ix, iy, iz - 1, c, 2), val(ix, iy, iz + 1, c, 2), val(ix, iy, iz + 2, c, 2));
                    let gc = div / sqrtg + mu * mu * row[Z4C_FIELDS + P_PHI + c];
                    sum[c] += gc * gc;
                }
                cnt += 1;
            }
        }
    }
    [(sum[0] / cnt.max(1) as f64).sqrt(), (sum[1] / cnt.max(1) as f64).sqrt()]
}

#[cfg(test)]
mod tests;
