//! A complex scalar field as built-in matter: the matter of boson stars.
//!
//! **Conventions** (those of Liebling & Palenzuela, Living Rev. Relativ. 2023, eqs. (7)–(11), and of Helfer et al.
//! 2021, eqs. (1)–(4)): the action is S = ∫ √−g [R/(16π) − ½(g^ab ∇_a φ̄ ∇_b φ + V(|φ|²))] d⁴x with G = c = 1, so
//! that T_ab = ∇_(a φ̄ ∇_b) φ − ½ g_ab (g^cd ∇_c φ̄ ∇_d φ + V) (L&P eq. 10) and the Klein–Gordon equation is
//! ∇^a∇_a φ = V′ φ with V′ = dV/d|φ|² (L&P eq. 11). Writing φ = φ_R + iφ_I, this is two real fields each normalised
//! as the built-in real [`crate::spacetime::matter::ScalarField`] (T_ab = ∂_aφ ∂_bφ − ½ g_ab (∂φ)²), coupled through the potential.
//! Lengths are in units of 1/μ (μ = 1, the boson mass: ħ = 1), masses in M_Pl²/μ.
//!
//! The potentials V(|φ|²) (with μ = 1):
//! - mini: V = |φ|² (L&P eq. 12);
//! - self-interacting: V = |φ|² + ½ λ |φ|⁴ (L&P eq. 50, Colpi, Shapiro & Wasserman 1986; Λ = λ/(4π) in L&P's
//!   notation with G = μ = 1);
//! - solitonic: V = |φ|² (1 − 2|φ|²/σ₀²)² (Helfer et al. eq. 2; L&P eq. 52 writes the same potential with
//!   φ₀² = σ₀²/2).
//!
//! **Evolved fields** (first-order form, like the real field): φ_R, φ_I, Π_R, Π_I with Π = (∂_t φ − β^i ∂_i φ)/α
//! (= n^a ∇_a φ), and Ψ_i = ∂_i φ for each part:
//!   ∂_t φ = α Π + β^i Ψ_i,   ∂_t Ψ_i = ∂_i(α Π + β^j Ψ_j),
//!   ∂_t Π = β^i ∂_i Π + γ^{-1/2} ∂_i(α √γ γ^ij Ψ_j) + α K Π − α V′ φ.
//! (Helfer et al. use Π_H = −Π/2; L&P's eq. 21 uses Q = −Π.) Kreiss–Oliger dissipation and the radiative
//! boundary act on these fields as on every other (the grid's).
//!
//! **Noether charge** (boson number; L&P eqs. 13–15): J^a = g^ab (φ_I ∂_b φ_R − φ_R ∂_b φ_I), conserved, and
//! N = ∫ √−g J^t d³x = ∫ √γ (φ_R Π_I − φ_I Π_R) d³x, positive for a star φ = A(r) e^{iωt}, ω > 0
//! (the sign convention of L&P eq. 32 and Helfer et al. eq. 22).
//!
//! On the GPU the field runs with the CUDA of `roemer_gpu::complex_scalar`, which equals this code
//! operation for operation (computationally equivalent, identical to the last bit).

#![allow(clippy::needless_range_loop)] // index loops in the tensors' notation (and the CUDA's order)

use crate::spacetime::matter::{Matter, MatterDerivs, MatterPoint, StressEnergy};
pub use crate::spacetime::matter_rates::complex_scalar::{Potential, CS_FIELDS};
use crate::spacetime::matter_rates::Written;
use crate::mesh::refinement_tree::RefinedTree;
use crate::spacetime::z4c::{Z_CHI, Z4C_FIELDS};
use crate::spacetime::z4c_grid::{floored_chi, Z4cGrid};

/// The complex scalar field: 10 evolved fields per point, in the order of [`FIELD_NAMES`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ComplexScalarField {
    pub potential: Potential,
}

/// Field names: φ_R, φ_I, Π_R, Π_I, Ψ_R (x, y, z), Ψ_I (x, y, z).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const FIELD_NAMES: [&str; 10] = ["phi_re", "phi_im", "pi_re", "pi_im", "psi_re_x", "psi_re_y", "psi_re_z", "psi_im_x", "psi_im_y", "psi_im_z"];
/// Offsets of the fields among the matter fields.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const CS_PHI: usize = 0;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const CS_PI: usize = 2;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const CS_PSI: usize = 4;

impl ComplexScalarField {
    pub fn new(potential: Potential) -> Self {
        Self { potential }
    }
}

impl Matter for ComplexScalarField {
    fn name(&self) -> &str {
        "complex-scalar-field"
    }
    fn field_names(&self) -> &[&'static str] {
        &FIELD_NAMES
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
    fn stress_energy(&self, p: &MatterPoint, _: &MatterDerivs) -> StressEnergy {
        Written::ComplexScalarField(self.potential).stress_energy_at(p)
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        Written::ComplexScalarField(self.potential).rates_at(p, d, out);
    }
    fn written(&self) -> Option<Written> {
        Some(Written::ComplexScalarField(self.potential))
    }
}

/// The Noether-charge density √γ (φ_R Π_I − φ_I Π_R) at a point of a grid whose matter is a
/// [`ComplexScalarField`] (√γ = χ^{-3/2}, since det γ̃ = 1).
fn charge_density(row: &[f64]) -> f64 {
    let chi = floored_chi(row[Z_CHI]);
    let m = &row[Z4C_FIELDS..];
    let sqrtg = 1.0 / (chi * chi.sqrt());
    sqrtg * (m[CS_PHI] * m[CS_PI + 1] - m[CS_PHI + 1] * m[CS_PI])
}

fn check_grid(g: &Z4cGrid) {
    assert!(g.matter().is_some_and(|m| m.name() == "complex-scalar-field"), "the grid's matter must be the complex scalar field");
}

/// The Noether charge N = ∫ √γ (φ_R Π_I − φ_I Π_R) d³x on one grid (trapezoidal rule).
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

/// The Noether charge on a hierarchy of boxes: every box's points weighted by the volume they own and no finer box
/// covers (a finer box owns the cube reaching half of its spacing beyond its outermost points; a parent point on
/// the finer box's edge keeps the quarter of its cell outside it, per axis). The coarsest level uses the
/// trapezoidal rule at its outer faces.
pub fn noether_charge_tree(r: &RefinedTree) -> f64 {
    for node in r.levels.iter().flatten() {
        check_grid(&node.grid);
    }
    volume_sum_tree(r, charge_density)
}

/// ∫ density d³x over a hierarchy of boxes with the weights of [`noether_charge_tree`]; `density` maps a point's row
/// of fields (Z4c, then the matter's) to the integrand.
pub(crate) fn volume_sum_tree(r: &RefinedTree, density: fn(&[f64]) -> f64) -> f64 {
    let mut total = 0.0;
    for (l, level) in r.levels.iter().enumerate() {
        for node in level {
            let g = &node.grid;
            let (n, h, st) = (g.n(), g.h(), g.raw().len() / g.n().pow(3));
            let children: Vec<([f64; 3], f64)> = r.levels.get(l + 1).map(|c| c.iter().map(|cn| (cn.origin, cn.half_width())).collect()).unwrap_or_default();
            let edge = |i: usize| if l == 0 && (i == 0 || i == n - 1) { 0.5 } else { 1.0 };
            let mut s = 0.0;
            for ix in 0..n {
                for iy in 0..n {
                    for iz in 0..n {
                        let x = g.point(ix, iy, iz);
                        let gx = [x[0] + node.origin[0], x[1] + node.origin[1], x[2] + node.origin[2]];
                        let mut covered = 0.0f64;
                        for (c, hw) in &children {
                            let mut frac = 1.0;
                            for a in 0..3 {
                                let dd = (gx[a] - c[a]).abs();
                                frac *= if dd < hw - 1e-9 * h {
                                    1.0
                                } else if dd < hw + 1e-9 * h {
                                    0.75
                                } else {
                                    0.0
                                };
                            }
                            covered = covered.max(frac);
                        }
                        if covered >= 1.0 {
                            continue;
                        }
                        let b = g.index(ix, iy, iz);
                        s += edge(ix) * edge(iy) * edge(iz) * (1.0 - covered) * density(&g.raw()[b..b + st]);
                    }
                }
            }
            total += s * h * h * h;
        }
    }
    total
}

/// The largest |φ| on the finest level (a star's central amplitude).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn max_amplitude_tree(r: &RefinedTree) -> f64 {
    let level = r.levels.last().unwrap();
    let mut m = 0.0f64;
    for node in level {
        let g = &node.grid;
        let st = g.raw().len() / g.n().pow(3);
        for row in g.raw().chunks(st) {
            let f = &row[Z4C_FIELDS..];
            m = m.max((f[0] * f[0] + f[1] * f[1]).sqrt());
        }
    }
    m
}
