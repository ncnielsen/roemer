//! Initial data of a cosmological run (roadmap 7g): the growing-mode long-wavelength solution in constant-mean-
//! curvature slicing with normal threading, and the fluid from the constraints.
//!
//! The papers (Letter arXiv:2612.13329, SM Sec. I; companion arXiv:2612.13345, Sec. II.B) build the geometry from ζ(x)
//! with the long-wavelength solution of Shibata & Sasaki 1999 and Harada et al. 2015 and take the fluid from the
//! Hamiltonian and momentum constraints, "following the same prescription as" Ning, Cai, Wang & Yoo 2026
//! (arXiv:2608.13206), whose Eqs. 16–17 give it in BSSN variables (a_i = 1, H_i = H₀, ω = 1/3 here):
//! ```text
//!   f    = −⅔ e^{−2ζ} [∂²ζ + ½(∂ζ)²]                                                    (16a)
//!   p_ij = −e^{−2ζ} (∂_i∂_jζ − ⅓δ_ij ∂²ζ) + e^{−2ζ} (∂_iζ ∂_jζ − ⅓δ_ij (∂ζ)²)             (16b)
//!   χ    = e^{−2ζ} [1 + 2f/(3(1+ω)H²)]          = e^{−2ζ} (1 + f/(2H²))                  (17a)
//!   γ̃_ij = δ_ij − 4p_ij/((1+3ω)(5+3ω)H²)        = δ_ij − p_ij/(3H²)                      (17b)
//!   K    = −3H                                                                          (17c)
//!   Ã_ij = 2H p_ij/((5+3ω)H²)                   = p_ij/(3H)                              (17d)
//!   α    = 1 − (1+3ω) f/(3(1+ω)H²)              = 1 − f/(2H²),   β^i = 0                 (17e)
//! ```
//! with ∂² = δ^ij∂_i∂_j and (∂ζ)² = δ^ij ∂_iζ ∂_jζ. The lapse (17e) is that of cosmic time; with a_ref = 1 on the
//! initial slice it is also the conformal-time lapse α = a_ref α_cosmic. The derivatives of ζ are spectral (exact for
//! the lattice field). From these, γ_ij = γ̃_ij/χ and K_ij = (Ã_ij + γ̃_ij K/3)/χ are set (the Z4c variables then
//! follow from them, so det γ̃ = 1 and Ã_ij is trace-free to round-off; the truncation of Eqs. 17 at O(ε²) leaves
//! these at O(ε⁴) otherwise), Θ = 0, Γ̃^i = −∂_jγ̃^ij by fourth-order differences. The fluid is then "determined
//! algebraically from the Hamiltonian and momentum constraint equations" (arXiv:2608.13206, after Eq. 17):
//! E = [R + K² − K_ij K^ij]/(16π), S_i = [D_j K^j_i − D_i K]/(8π) by the fourth-order differences of the evolution,
//! densitized with √γ. ζ = 0 gives the homogeneous FLRW universe with E = 3H₀²/(8π).

#![allow(clippy::needless_range_loop)] // index loops over points and tensor components

use super::random_field::{zeta_field, zeta_modes, Lognormal};
use super::{CosmoEvolver, CosmoGauge, COSMO_FIELDS};
use crate::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

/// The long-wavelength data at one point (Eqs. 16–17 of arXiv:2608.13206 with ω = 1/3, a_i = 1): from ζ, ∂_iζ,
/// ∂_i∂_jζ and H → (γ_ij, K_ij, α).
pub fn long_wavelength(zeta: f64, dz: &[f64; 3], ddz: &[f64; 6], hubble: f64) -> ([f64; 6], [f64; 6], f64) {
    let e2 = (-2.0 * zeta).exp();
    let lap = ddz[0] + ddz[3] + ddz[5];
    let grad2 = dz[0] * dz[0] + dz[1] * dz[1] + dz[2] * dz[2];
    let f = -2.0 / 3.0 * e2 * (lap + 0.5 * grad2);
    let h2 = hubble * hubble;
    let mut pij = [0.0; 6];
    for (c, &(i, j)) in crate::spacetime::z4c::SYM6.iter().enumerate() {
        let delta = if i == j { 1.0 } else { 0.0 };
        pij[c] = -e2 * (ddz[c] - delta * lap / 3.0) + e2 * (dz[i] * dz[j] - delta * grad2 / 3.0);
    }
    let chi = e2 * (1.0 + f / (2.0 * h2));
    let ktr = -3.0 * hubble;
    let alpha = 1.0 - f / (2.0 * h2);
    let mut g = [0.0; 6];
    let mut k = [0.0; 6];
    for c in 0..6 {
        let delta = if [0, 3, 5].contains(&c) { 1.0 } else { 0.0 };
        let gt = delta - pij[c] / (3.0 * h2);
        let at = pij[c] / (3.0 * hubble);
        g[c] = gt / chi;
        k[c] = (at + gt * ktr / 3.0) / chi;
    }
    (g, k, alpha)
}

/// What a cosmological run starts from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurvatureSpec {
    /// The lognormal spectrum of ζ (A_ζ = 0: the homogeneous FLRW universe).
    pub spectrum: Lognormal,
    pub seed: u64,
}

/// A [`CosmoEvolver`] on n³ points of a box of side `length`, with the initial data of `spec` (None: FLRW).
pub fn build(n: usize, length: f64, spec: Option<&CurvatureSpec>, params: Z4cParams, eps_ko: f64, gauge: CosmoGauge) -> CosmoEvolver {
    let h = length / n as f64;
    let npts = n * n * n;
    let (zeta, d1, d2) = match spec {
        Some(s) if s.spectrum.amplitude > 0.0 => zeta_field(&zeta_modes(&s.spectrum, n, length, s.seed), n, length),
        _ => (vec![0.0; npts], vec![[0.0; 3]; npts], vec![[0.0; 6]; npts]),
    };
    let idx = |x: f64| ((x / h).round() as usize) % n;
    constrained(n, length, params, eps_ko, gauge, |x| {
        let p = (idx(x[0]) * n + idx(x[1])) * n + idx(x[2]);
        long_wavelength(zeta[p], &d1[p], &d2[p], gauge.h0)
    })
}

/// A [`CosmoEvolver`] on n³ points of a periodic box of side `length` with the geometry `adm(x)` = (γ_ij, K_ij, α)
/// (zero shift) on the initial slice τ_ini and the fluid from the constraints: E = √γ H/(16π), S_i = √γ M_i/(8π) with
/// the vacuum constraints of the evolution's fourth-order differences (so both constraints hold to round-off).
pub fn constrained(n: usize, length: f64, params: Z4cParams, eps_ko: f64, gauge: CosmoGauge, adm: impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64) + Sync) -> CosmoEvolver {
    let h = length / n as f64;
    let npts = n * n * n;
    let mut vac = Z4cGrid::new(n, h, Z4cBoundary::Periodic);
    vac.fill_from_adm(|x| {
        let (g, k, alpha) = adm(x);
        (g, k, alpha, [0.0; 3])
    });
    let cons = vac.periodic_constraint_vectors();
    let mut ev = CosmoEvolver::new(n, h, params, eps_ko, gauge);
    let src = vac.raw();
    let dst = ev.grid.raw_mut();
    let pi = std::f64::consts::PI;
    for p in 0..npts {
        let (b, bv) = (p * COSMO_FIELDS, p * Z4C_FIELDS);
        dst[b..b + Z4C_FIELDS].copy_from_slice(&src[bv..bv + Z4C_FIELDS]);
        let mut gt = [0.0; 6];
        gt.copy_from_slice(&src[bv + crate::spacetime::z4c::Z_GT..bv + crate::spacetime::z4c::Z_GT + 6]);
        let (_, _, sqrtg) = super::fluid::metric(src[bv + crate::spacetime::z4c::Z_CHI], &gt);
        let (ham, mom) = cons[p];
        dst[b + Z4C_FIELDS] = sqrtg * ham / (16.0 * pi);
        for i in 0..3 {
            dst[b + Z4C_FIELDS + 1 + i] = sqrtg * mom[i] / (8.0 * pi);
        }
    }
    ev
}

/// A compact curvature perturbation: ζ(r) = A exp(−r²/(2w²)) about the box's centre point ((n/2)Δx on each axis),
/// with its derivatives in closed form, in the long-wavelength geometry of [`long_wavelength`] and the fluid from the
/// constraints ([`constrained`]): the setting of a localized overdensity in a radiation universe, for the FLRW
/// exterior ([`super::FlrwShell`]). The Gaussian's tail at the box's faces is A exp(−(L/2)²/(2w²)).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bump {
    pub amplitude: f64,
    /// w, comoving.
    pub width: f64,
}

/// A [`CosmoEvolver`] with the compact perturbation `bump` ([`Bump`]).
pub fn bump(n: usize, length: f64, bump: &Bump, params: Z4cParams, eps_ko: f64, gauge: CosmoGauge) -> CosmoEvolver {
    let h = length / n as f64;
    let c = (n / 2) as f64 * h;
    let (amp, w2) = (bump.amplitude, bump.width * bump.width);
    constrained(n, length, params, eps_ko, gauge, |x| {
        let d = [x[0] - c, x[1] - c, x[2] - c];
        let zeta = amp * (-(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) / (2.0 * w2)).exp();
        let dz = d.map(|di| -zeta * di / w2);
        let mut ddz = [0.0; 6];
        for i in 0..3 {
            for j in i..3 {
                ddz[crate::spacetime::z4c::sym6(i, j)] = zeta * (d[i] * d[j] / (w2 * w2) - if i == j { 1.0 / w2 } else { 0.0 });
            }
        }
        long_wavelength(zeta, &dz, &ddz, gauge.h0)
    })
}
