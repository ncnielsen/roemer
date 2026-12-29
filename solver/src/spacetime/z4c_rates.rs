//! The equations of the Z4 family at one point and the difference formulas around it, written once over [`Real`]: with `f64` they
//! are the functions of [`super::z4c`], with [`Rec`] the list of operations that [`super::z4c_grid::Z4cGrid`] carries out
//! ([`RowRates`]).

use super::matter_rates::{seen_by_matter, Written};
use super::oplist::{OpList, Placed, Rec, Strides, Work};
use super::real::Real;
use super::z4c::*;
use std::f64::consts::PI;
use std::sync::{Arc, Mutex};

/// Stress-energy in the 3+1 split, as it sources the equations of the spacetime. Components of S_ij: xx, xy, xz, yy, yz, zz.
#[derive(Debug, Clone, Copy, Default)]
pub struct StressEnergy<T = f64> {
    /// Energy density ρ.
    pub rho: T,
    /// Momentum density S_i.
    pub s_i: [T; 3],
    /// Stress S_ij.
    pub s_ij: [T; 6],
    /// Its trace S = γ^ij S_ij.
    pub s: T,
}

pub(crate) use StressEnergy as Sources;

/// Numbers per point of [`Sources`].
pub const SOURCES: usize = 11;

impl<T: Real> Sources<T> {
    pub fn vacuum() -> Self {
        let z = T::c(0.0);
        Self { rho: z, s_i: [z; 3], s_ij: [z; 6], s: z }
    }
    /// With another source of matter beside it.
    pub(crate) fn and(self, o: &Self) -> Self {
        Self { rho: self.rho + o.rho, s_i: std::array::from_fn(|i| self.s_i[i] + o.s_i[i]), s_ij: std::array::from_fn(|c| self.s_ij[c] + o.s_ij[c]), s: self.s + o.s }
    }
    /// From the numbers of [`Self::numbers`].
    pub(crate) fn from_numbers(v: impl Fn(usize) -> T) -> Self {
        Self { rho: v(0), s_i: std::array::from_fn(|i| v(1 + i)), s_ij: std::array::from_fn(|c| v(4 + c)), s: v(10) }
    }
}

impl Sources<f64> {
    pub(crate) fn numbers(m: &Z4cMatter) -> [f64; SOURCES] {
        let ([x, y, z], [a, b, c, d, e, f]) = (m.s_i, m.s_ij);
        [m.rho, x, y, z, a, b, c, d, e, f, m.s]
    }
}

/// The shift condition ([`Shift`]).
#[derive(Clone, Copy)]
pub enum ShiftRates<T> {
    GammaDriver { eta: T, coefficient: DriverCoefficient },
    Harmonic,
    Frozen,
}

/// What the equations need of [`Z4cParams`]; the options are ordinary values, the numbers may be written down.
#[derive(Clone, Copy)]
pub struct RateParams<T> {
    pub formulation: Formulation,
    pub kappa1: T,
    pub kappa2: T,
    pub divide_by_lapse: bool,
    /// CCZ4's κ₃: written down as it is, not a number of the run, so that nothing is computed for κ₃ = 1.
    pub kappa3: f64,
    pub lapse: Lapse,
    pub shift: ShiftRates<T>,
    pub ricci_from_metric: bool,
}

impl RateParams<f64> {
    pub fn of(p: &Z4cParams) -> Self {
        Self::with_numbers(p, p.damping.kappa1, p.damping.kappa2, p.eta_or_default())
    }
}

impl<T: Real> RateParams<T> {
    /// The options of `p` with these numbers.
    fn with_numbers(p: &Z4cParams, kappa1: T, kappa2: T, eta: T) -> Self {
        let shift = match p.gauge.shift {
            Shift::GammaDriver { coefficient, .. } => ShiftRates::GammaDriver { eta, coefficient },
            Shift::Harmonic => ShiftRates::Harmonic,
            Shift::Frozen => ShiftRates::Frozen,
        };
        Self { formulation: p.formulation, kappa1, kappa2, divide_by_lapse: p.damping.divide_by_lapse, kappa3: if p.formulation == Formulation::Ccz4 { p.damping.kappa3 } else { 1.0 }, lapse: p.gauge.lapse, shift, ricci_from_metric: p.ricci_gamma_from_metric() }
    }

    /// How the equations multiply by the lapse: (the κ₁ inside a bracket that α multiplies, the factor of κ₁ in the
    /// other terms, the κ₁ of the terms outside the bracket). Plain damping: (κ₁, α, 0); divided by the lapse: (0, 1, κ₁).
    fn split(&self, kappa1: T, alpha: T) -> (T, T, T) {
        if self.divide_by_lapse { (T::c(0.0), T::c(1.0), kappa1) } else { (kappa1, alpha, T::c(0.0)) }
    }

    /// Whether field `f` is evolved.
    fn evolves(&self, f: usize) -> bool {
        match f {
            Z_ALPHA => self.lapse != Lapse::Frozen,
            Z_THETA => self.formulation != Formulation::Bssn,
            f if f >= Z_BETA => !matches!(self.shift, ShiftRates::Frozen),
            _ => true,
        }
    }
}

// ---------------------------------------------------------------- differences

/// ∂u along one axis, 4th order, centred; `u(k)` is the field k points away.
#[inline(always)]
pub fn d1<T: Real>(u: impl Fn(isize) -> T, h: T) -> T {
    let n = T::c;
    (-u(2) + n(8.0) * u(1) - n(8.0) * u(-1) + u(-2)) / (n(12.0) * h)
}

/// ∂²u along one axis, 4th order, centred.
#[inline(always)]
pub fn d2<T: Real>(u: impl Fn(isize) -> T, h: T) -> T {
    let n = T::c;
    (-u(2) + n(16.0) * u(1) - n(30.0) * u(0) + n(16.0) * u(-1) - u(-2)) / (n(12.0) * (h * h))
}

/// ∂_a∂_b u for two different axes, as the product of the two first derivatives; `u(i, j)` is the field i points away along a and j along b.
#[inline(always)]
pub fn d2_mixed<T: Real>(u: impl Fn(isize, isize) -> T, h: T) -> T {
    const W: [(isize, f64); 4] = [(-2, 1.0), (-1, -8.0), (1, 8.0), (2, -1.0)];
    let mut s = T::c(0.0);
    for (i, wi) in W {
        for (j, wj) in W {
            s += T::c(wi * wj) * u(i, j);
        }
    }
    s / (T::c(144.0) * (h * h))
}

/// h⁶ times the sixth difference (D₊D₋)³ u along one axis, for the dissipation.
#[inline(always)]
fn d6<T: Real>(u: impl Fn(isize) -> T) -> T {
    let n = T::c;
    u(3) - n(6.0) * u(2) + n(15.0) * u(1) - n(20.0) * u(0) + n(15.0) * u(-1) - n(6.0) * u(-2) + u(-3)
}

/// 4th-order upwind ("lopsided") advection derivative β ∂u along one axis.
///
/// `u(k)` returns the field k points away along the axis. For β > 0 the
/// stencil (−3u₋₁ − 10u₀ + 18u₁ − 6u₂ + u₃)/12h leans in the +direction;
/// for β < 0 it is mirrored. Exact for polynomials of degree ≤ 4; reach 3.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn advect_upwind4<T: Real>(u: impl Fn(isize) -> T, beta: T, h: T) -> T {
    let n = T::c;
    let ahead = -n(3.0) * u(-1) - n(10.0) * u(0) + n(18.0) * u(1) - n(6.0) * u(2) + u(3);
    let behind = -(-n(3.0) * u(1) - n(10.0) * u(0) + n(18.0) * u(-1) - n(6.0) * u(-2) + u(-3));
    beta * (T::choose(beta.ge(n(0.0)), ahead, behind) / (n(12.0) * h))
}

// ---------------------------------------------------------------- the equations

/// Ricci tensor R_ij of γ_ij = γ̃_ij/χ from the conformal variables:
/// R_ij = R̃_ij + R^χ_ij with
/// ```text
///   R̃_ij = −½ γ̃^lm ∂_l∂_m γ̃_ij + γ̃_k(i ∂_j) Γ̃^k + Γ̃^k Γ̃_(ij)k
///          + γ̃^lm (2 Γ̃^k_l(i Γ̃_j)km + Γ̃^k_im Γ̃_klj),
///   R^χ_ij = (1/2χ)(D̃_iD̃_jχ + γ̃_ij D̃^lD̃_lχ) − (1/4χ²)(∂_iχ ∂_jχ + 3 γ̃_ij γ̃^lm ∂_lχ ∂_mχ),
/// ```
/// where Γ̃_kij = γ̃_kl Γ̃^l_ij and D̃ is the covariant derivative of γ̃.
/// The second form follows from the conformal-transformation identity with
/// ψ⁴ = 1/χ. `dgam` are derivatives of the evolved Γ̃^i; `gam`, in the 3rd term, is the evolved
/// Γ̃^i or the one computed from γ̃ ([`RicciGamma`]); when the constraint Γ̃^i = γ̃^jk Γ̃^i_jk holds the result is the Ricci tensor of γ.
///
/// Arguments: `dchi[k]` = ∂_kχ, `ddchi[k*3+l]` = ∂_k∂_lχ, `dgt[k]` = ∂_k γ̃
/// (6 components), `ddgt[k*3+l]` = ∂_k∂_l γ̃, `dgam[j][i]` = ∂_j Γ̃^i.
#[allow(clippy::too_many_arguments)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn ricci_conformal<T: Real>(
    chi: T,
    dchi: &[T; 3],
    ddchi: &[T; 9],
    gt: &[T; 6],
    dgt: &[[T; 6]; 3],
    ddgt: &[[T; 6]; 9],
    gam: &[T; 3],
    dgam: &[[T; 3]; 3],
) -> [T; 6] {
    let n = T::c;
    let gi = inverse(gt);
    // Full 3×3 copies: the closures then index arrays instead of branching
    // through sym6 in the inner loops (same values, same arithmetic).
    let (gm, gim) = (full(gt), full(&gi));
    let dgm = [full(&dgt[0]), full(&dgt[1]), full(&dgt[2])];
    let g = |i: usize, j: usize| gm[3 * i + j];
    let ginv = |i: usize, j: usize| gim[3 * i + j];
    let dg = |k: usize, i: usize, j: usize| dgm[k][3 * i + j];
    // Γ̃_kij (first index lowered) and Γ̃^k_ij
    let mut c_low = [[[n(0.0); 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                c_low[k][i][j] = n(0.5) * (dg(i, k, j) + dg(j, k, i) - dg(k, i, j));
            }
        }
    }
    let mut c_up = [[[n(0.0); 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                c_up[k][i][j] = (0..3).map(|l| ginv(k, l) * c_low[l][i][j]).sum();
            }
        }
    }
    // Conformal covariant second derivative of χ
    let mut dd_chi = [[n(0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            dd_chi[i][j] = ddchi[i * 3 + j] - (0..3).map(|k| c_up[k][i][j] * dchi[k]).sum::<T>();
        }
    }
    let lap_chi: T = (0..3).map(|l| (0..3).map(|m| ginv(l, m) * dd_chi[l][m]).sum::<T>()).sum();
    let grad2: T = (0..3).map(|l| (0..3).map(|m| ginv(l, m) * dchi[l] * dchi[m]).sum::<T>()).sum();

    let mut out = [n(0.0); 6];
    for (c, &(i, j)) in SYM6.iter().enumerate() {
        let mut r = n(0.0);
        for l in 0..3 {
            for m in 0..3 {
                r -= n(0.5) * ginv(l, m) * ddgt[l * 3 + m][c];
            }
        }
        for k in 0..3 {
            r += n(0.5) * (g(k, i) * dgam[j][k] + g(k, j) * dgam[i][k]);
            r += gam[k] * n(0.5) * (c_low[i][j][k] + c_low[j][i][k]);
        }
        for l in 0..3 {
            for m in 0..3 {
                let mut s = n(0.0);
                for k in 0..3 {
                    s += c_up[k][l][i] * c_low[j][k][m] + c_up[k][l][j] * c_low[i][k][m];
                    s += c_up[k][i][m] * c_low[k][l][j];
                }
                r += ginv(l, m) * s;
            }
        }
        let r_chi = (dd_chi[i][j] + g(i, j) * lap_chi) / (n(2.0) * chi)
            - (dchi[i] * dchi[j] + n(3.0) * g(i, j) * grad2) / (n(4.0) * chi * chi);
        out[c] = r + r_chi;
    }
    out
}

/// The rates of the lapse and the shift, the same for every formulation (the slicing uses K̂), without the advection.
#[allow(clippy::too_many_arguments)]
fn gauge_rates<T: Real>(r: &mut [T; Z4C_FIELDS], chi: T, alpha: T, khat: T, gam: &[T; 3], beta: &[T; 3], dalpha: &[T; 3], dchi: &[T; 3], ginv: &[T; 9], p: &RateParams<T>) {
    let n = T::c;
    match p.lapse {
        Lapse::OnePlusLog => r[Z_ALPHA] = -n(2.0) * alpha * khat,
        Lapse::Harmonic => r[Z_ALPHA] = -alpha * alpha * khat,
        Lapse::Frozen => {}
    }
    match p.shift {
        // ∂_t β^i = β^j∂_jβ^i − α γ^ij ∂_jα + α² Γ^i, with γ^ij = χγ̃^ij and Γ^i = γ^jk Γ^i_jk = χΓ̃^i + ½γ̃^ij ∂_jχ
        ShiftRates::Harmonic => {
            for i in 0..3 {
                let (mut ga, mut gc) = (n(0.0), n(0.0));
                for j in 0..3 {
                    ga += ginv[3 * i + j] * dalpha[j];
                    gc += ginv[3 * i + j] * dchi[j];
                }
                r[Z_BETA + i] = -alpha * chi * ga + alpha * alpha * (chi * gam[i] + n(0.5) * gc);
            }
        }
        ShiftRates::GammaDriver { eta, coefficient } => {
            for i in 0..3 {
                r[Z_BETA + i] = match coefficient {
                    DriverCoefficient::One => gam[i] - eta * beta[i],
                    DriverCoefficient::ThreeQuarters => n(0.75) * gam[i] - eta * beta[i],
                };
            }
        }
        ShiftRates::Frozen => {}
    }
}

/// The right-hand side of the formulation of `p` ([`z4c_rhs`], [`z4_sc_rhs`] say what it is), with χ taken no smaller than `chi_floor`.
pub fn rates<T: Real>(u: &[T; Z4C_FIELDS], d: &Z4cDerivs<T>, adv: &[T; Z4C_FIELDS], m: &Sources<T>, p: &RateParams<T>, chi_floor: T) -> [T; Z4C_FIELDS] {
    match p.formulation {
        Formulation::Z4c | Formulation::Bssn => z4c_rates(u, d, adv, m, p, chi_floor),
        Formulation::Ccz4 => z4_sc_rates(u, d, adv, m, p, chi_floor, 0.0, 1.0),
        Formulation::Z4cc => z4_sc_rates(u, d, adv, m, p, chi_floor, 1.0, 1.0),
    }
}

/// Z4c, and BSSN: Θ = 0, κ₁ = 0 and Γ̃_d in the Ricci tensor.
fn z4c_rates<T: Real>(u: &[T; Z4C_FIELDS], d: &Z4cDerivs<T>, adv: &[T; Z4C_FIELDS], m: &Sources<T>, p: &RateParams<T>, chi_floor: T) -> [T; Z4C_FIELDS] {
    let n = T::c;
    let bssn = p.formulation == Formulation::Bssn;
    // the floor matters only next to a black-hole puncture, where χ = ψ⁻⁴ → 0 (and a
    // finite-difference undershoot could make it negative); above it nothing changes
    let chi = u[Z_CHI].max(chi_floor);
    let mut gt = [n(0.0); 6];
    let mut at = [n(0.0); 6];
    gt.copy_from_slice(&u[Z_GT..Z_GT + 6]);
    at.copy_from_slice(&u[Z_AT..Z_AT + 6]);
    let (khat, theta, alpha) = (u[Z_KHAT], if bssn { n(0.0) } else { u[Z_THETA] }, u[Z_ALPHA]);
    let (kappa1, dtheta) = if bssn { (n(0.0), [n(0.0); 3]) } else { (p.kappa1, d.dtheta) };
    // (with κ₁/α the product with the lapse is κ₁: `Damping::split`)
    let (k_in, k_alpha, k_out) = p.split(kappa1, alpha);
    let gam = [u[Z_GAM], u[Z_GAM + 1], u[Z_GAM + 2]];
    let beta = [u[Z_BETA], u[Z_BETA + 1], u[Z_BETA + 2]];
    let ktr = khat + n(2.0) * theta;
    let gi = inverse(&gt);
    // Full 3×3 copies (see ricci_conformal).
    let (gm, gim, am) = (full(&gt), full(&gi), full(&at));
    let dgm = [full(&d.dgt[0]), full(&d.dgt[1]), full(&d.dgt[2])];
    let g = |i: usize, j: usize| gm[3 * i + j];
    let ginv = |i: usize, j: usize| gim[3 * i + j];
    let a = |i: usize, j: usize| am[3 * i + j];
    let dg = |k: usize, i: usize, j: usize| dgm[k][3 * i + j];

    // Conformal Christoffels Γ̃^k_ij and Γ̃^i_d
    let mut cu = [[[n(0.0); 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                cu[k][i][j] = (0..3).map(|l| n(0.5) * ginv(k, l) * (dg(i, l, j) + dg(j, l, i) - dg(l, i, j))).sum();
            }
        }
    }
    let mut gam_d = [n(0.0); 3];
    for i in 0..3 {
        gam_d[i] = (0..3).map(|j| (0..3).map(|k| ginv(j, k) * cu[i][j][k]).sum::<T>()).sum();
    }
    // Physical Christoffels Γ^k_ij = Γ̃^k_ij − (1/2χ)(δ^k_i ∂_jχ + δ^k_j ∂_iχ − γ̃_ij γ̃^kl ∂_lχ)
    let dchi = d.dchi;
    let mut cphys = [[[n(0.0); 3]; 3]; 3];
    for k in 0..3 {
        let up: T = (0..3).map(|l| ginv(k, l) * dchi[l]).sum();
        for i in 0..3 {
            for j in 0..3 {
                let del = |x: usize, y: usize| if x == y { n(1.0) } else { n(0.0) };
                cphys[k][i][j] = cu[k][i][j] - (del(k, i) * dchi[j] + del(k, j) * dchi[i] - g(i, j) * up) / (n(2.0) * chi);
            }
        }
    }
    // D_iD_jα and its trace with γ^ij = χ γ̃^ij
    let mut ddal = [[n(0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            ddal[i][j] = d.ddalpha[i * 3 + j] - (0..3).map(|k| cphys[k][i][j] * d.dalpha[k]).sum::<T>();
        }
    }
    let lap_alpha: T = chi * (0..3).map(|i| (0..3).map(|j| ginv(i, j) * ddal[i][j]).sum::<T>()).sum::<T>();
    // Ã^ij, Ã^k_j, Ã_ij Ã^ij
    let mut a_up = [[n(0.0); 3]; 3];
    let mut a_mix = [[n(0.0); 3]; 3]; // Ã^k_j
    for i in 0..3 {
        for j in 0..3 {
            a_mix[i][j] = (0..3).map(|k| ginv(i, k) * a(k, j)).sum();
        }
    }
    for i in 0..3 {
        for j in 0..3 {
            a_up[i][j] = (0..3).map(|k| a_mix[i][k] * ginv(k, j)).sum();
        }
    }
    let aa: T = (0..3).map(|i| (0..3).map(|j| a(i, j) * a_up[i][j]).sum::<T>()).sum();
    // Ricci
    let ric = ricci_conformal(chi, &dchi, &d.ddchi, &gt, &d.dgt, &d.ddgt, if p.ricci_from_metric { &gam_d } else { &gam }, &d.dgam);
    let rscalar: T = chi * (0..3).map(|i| (0..3).map(|j| ginv(i, j) * ric[sym6(i, j)]).sum::<T>()).sum::<T>();
    let div_beta = d.dbeta[0][0] + d.dbeta[1][1] + d.dbeta[2][2];

    let mut r = [n(0.0); Z4C_FIELDS];
    r[Z_CHI] = n(2.0 / 3.0) * chi * (alpha * ktr - div_beta);
    // Trace-free part of X_ij = −D_iD_jα + α(R_ij − 8πS_ij)
    let mut x = [n(0.0); 6];
    for (c, &(i, j)) in SYM6.iter().enumerate() {
        x[c] = -ddal[i][j] + alpha * (ric[c] - n(8.0 * PI) * m.s_ij[c]);
    }
    let x_tr: T = (0..3).map(|i| (0..3).map(|j| ginv(i, j) * x[sym6(i, j)]).sum::<T>()).sum();
    for (c, &(i, j)) in SYM6.iter().enumerate() {
        let lie_g: T = (0..3).map(|k| g(i, k) * d.dbeta[j][k] + g(j, k) * d.dbeta[i][k]).sum();
        r[Z_GT + c] = -n(2.0) * alpha * a(i, j) + lie_g - n(2.0 / 3.0) * g(i, j) * div_beta;
        let aak: T = (0..3).map(|k| a(i, k) * a_mix[k][j]).sum();
        let lie_a: T = (0..3).map(|k| a(i, k) * d.dbeta[j][k] + a(j, k) * d.dbeta[i][k]).sum();
        r[Z_AT + c] = chi * (x[c] - g(i, j) * x_tr / n(3.0)) + alpha * (ktr * a(i, j) - n(2.0) * aak) + lie_a
            - n(2.0 / 3.0) * a(i, j) * div_beta;
    }
    r[Z_KHAT] = -lap_alpha + alpha * (aa + ktr * ktr / n(3.0)) + kappa1 * (n(1.0) - p.kappa2) * k_alpha * theta
        + n(4.0 * PI) * alpha * (m.s + m.rho);
    if !bssn {
        r[Z_THETA] = n(0.5) * alpha * (rscalar - aa + n(2.0 / 3.0) * ktr * ktr - n(2.0) * k_in * (n(2.0) + p.kappa2) * theta - n(16.0 * PI) * m.rho);
        if p.divide_by_lapse {
            r[Z_THETA] -= k_out * (n(2.0) + p.kappa2) * theta;
        }
    }
    for i in 0..3 {
        let mut v = n(0.0);
        for j in 0..3 {
            v -= n(2.0) * a_up[i][j] * d.dalpha[j];
            v += n(2.0) * alpha * (-n(1.5) * a_up[i][j] * dchi[j] / chi - ginv(i, j) * (n(2.0) * d.dkhat[j] + dtheta[j]) / n(3.0)
                - n(8.0 * PI) * ginv(i, j) * m.s_i[j]);
            for k in 0..3 {
                v += n(2.0) * alpha * cu[i][j][k] * a_up[j][k];
                v += ginv(j, k) * d.ddbeta[j * 3 + k][i] + ginv(i, j) * d.ddbeta[j * 3 + k][k] / n(3.0);
            }
        }
        v += n(2.0 / 3.0) * gam_d[i] * div_beta;
        v -= (0..3).map(|k| gam_d[k] * d.dbeta[k][i]).sum::<T>();
        v -= n(2.0) * k_alpha * kappa1 * (gam[i] - gam_d[i]);
        r[Z_GAM + i] = v;
    }
    gauge_rates(&mut r, chi, alpha, khat, &gam, &beta, &d.dalpha, &d.dchi, &gim, p);
    // (the lapse and the shift only when they are evolved; Θ is no variable of BSSN)
    for f in 0..Z4C_FIELDS {
        if p.evolves(f) {
            r[f] += adv[f];
        }
    }
    r
}

/// The (s, c) system of [`z4_sc_rhs`].
#[allow(clippy::needless_range_loop, clippy::too_many_arguments)]
pub fn z4_sc_rates<T: Real>(u: &[T; Z4C_FIELDS], d: &Z4cDerivs<T>, adv: &[T; Z4C_FIELDS], m: &Sources<T>, p: &RateParams<T>, chi_floor: T, s: f64, c: f64) -> [T; Z4C_FIELDS] {
    let n = T::c;
    let keeps_k = s == 0.0;
    let (s, c) = (n(s), n(c));
    let chi = u[Z_CHI].max(chi_floor);
    let mut gt = [n(0.0); 6];
    let mut at = [n(0.0); 6];
    gt.copy_from_slice(&u[Z_GT..Z_GT + 6]);
    at.copy_from_slice(&u[Z_AT..Z_AT + 6]);
    let (khat, theta, alpha) = (u[Z_KHAT], u[Z_THETA], u[Z_ALPHA]);
    let ghat = [u[Z_GAM], u[Z_GAM + 1], u[Z_GAM + 2]];
    let beta = [u[Z_BETA], u[Z_BETA + 1], u[Z_BETA + 2]];
    // the paper's K and its gradient
    let kd = khat + n(2.0) * (n(1.0) - s) * theta;
    let dkd: [T; 3] = std::array::from_fn(|j| d.dkhat[j] + n(2.0) * (n(1.0) - s) * d.dtheta[j]);
    let gi = inverse(&gt);
    let (gm, gim, am) = (full(&gt), full(&gi), full(&at));
    let g = |i: usize, j: usize| gm[3 * i + j];
    let ginv = |i: usize, j: usize| gim[3 * i + j];
    let a = |i: usize, j: usize| am[3 * i + j];
    let dgm = [full(&d.dgt[0]), full(&d.dgt[1]), full(&d.dgt[2])];
    let dg = |k: usize, i: usize, j: usize| dgm[k][3 * i + j];
    let ddg = |k: usize, l: usize, i: usize, j: usize| d.ddgt[k * 3 + l][sym6(i, j)];
    let (dchi, dal) = (d.dchi, d.dalpha);
    let ddchi = |i: usize, j: usize| d.ddchi[i * 3 + j];
    let ddal = |i: usize, j: usize| d.ddalpha[i * 3 + j];
    // Γ̃_kij = ½(∂_i γ̃_jk + ∂_j γ̃_ik − ∂_k γ̃_ij) (first index lowered), Γ̃^k_ij, Γ̃^i = γ̃^jk Γ̃^i_jk
    let mut cl = [[[n(0.0); 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                cl[k][i][j] = n(0.5) * (dg(i, j, k) + dg(j, i, k) - dg(k, i, j));
            }
        }
    }
    let mut cu = [[[n(0.0); 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                cu[k][i][j] = (0..3).map(|l| ginv(k, l) * cl[l][i][j]).sum();
            }
        }
    }
    let gtd: [T; 3] = std::array::from_fn(|i| (0..3).map(|j| (0..3).map(|k| ginv(j, k) * cu[i][j][k]).sum::<T>()).sum());
    let zt: [T; 3] = std::array::from_fn(|i| n(0.5) * (ghat[i] - gtd[i]));
    let gq = |q: T| -> [T; 3] { std::array::from_fn(|i| q * ghat[i] + (n(1.0) - q) * gtd[i]) };
    let (ghat_c, ghat_sc) = (gq(c), gq(s * c));
    // Γ̃ⁱ + 2κ₃ γ̃^ij Z_j, which the shift's first derivatives multiply in ∂_t Γ̂ⁱ (Γ̂ⁱ for κ₃ = 1)
    let gam_shift = if p.kappa3 == 1.0 { ghat_c } else { gq(c * n(p.kappa3)) };
    // R̂_ij = χ R_ij + (Z terms), the paper's eq. for R̂
    let lap_chi_part: T = (0..3).map(|k| (0..3).map(|l| ginv(k, l) * (ddchi(k, l) - n(1.5) * dchi[k] * dchi[l] / chi)).sum::<T>()).sum();
    let gc_dchi: T = (0..3).map(|k| ghat_c[k] * dchi[k]).sum();
    let mut rhat = [[n(0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut conf = n(0.0);
            for k in 0..3 {
                for l in 0..3 {
                    conf -= n(0.5) * ginv(k, l) * ddg(k, l, i, j);
                }
                conf += n(0.5) * (g(k, i) * d.dgam[j][k] + g(k, j) * d.dgam[i][k]);
                conf += n(0.5) * (cl[i][j][k] + cl[j][i][k]) * ghat_c[k];
            }
            for k in 0..3 {
                for l in 0..3 {
                    let mut t = n(0.0);
                    for mm in 0..3 {
                        t += cu[mm][k][i] * cl[mm][l][j] + cu[mm][k][i] * cl[j][mm][l] + cu[mm][k][j] * cl[i][mm][l];
                    }
                    conf += ginv(k, l) * t;
                }
            }
            let chi_part = n(0.5)
                * (ddchi(i, j) - n(0.5) * dchi[i] * dchi[j] / chi + g(i, j) * lap_chi_part
                    - (0..3).map(|k| cu[k][i][j] * dchi[k]).sum::<T>()
                    - g(i, j) * gc_dchi);
            rhat[i][j] = chi * conf + chi_part;
        }
    }
    let tr_rhat: T = (0..3).map(|i| (0..3).map(|j| ginv(i, j) * rhat[i][j]).sum::<T>()).sum();
    // Ã^k_j, Ã^ij, Ã_ij Ã^ij
    let mut a_mix = [[n(0.0); 3]; 3];
    let mut a_up = [[n(0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            a_mix[i][j] = (0..3).map(|k| ginv(i, k) * a(k, j)).sum();
        }
    }
    for i in 0..3 {
        for j in 0..3 {
            a_up[i][j] = (0..3).map(|k| a_mix[i][k] * ginv(k, j)).sum();
        }
    }
    let aa: T = (0..3).map(|i| (0..3).map(|j| a(i, j) * a_up[i][j]).sum::<T>()).sum();
    let div_beta = d.dbeta[0][0] + d.dbeta[1][1] + d.dbeta[2][2];
    let k2 = p.kappa2;
    // k1: inside the brackets that α multiplies; k_out: κ₁/α's own terms, already multiplied (`Damping::split`)
    let (k1, _, k_out) = p.split(p.kappa1, alpha);

    let mut r = [n(0.0); Z4C_FIELDS];
    r[Z_CHI] = n(2.0 / 3.0) * chi * (alpha * (kd + n(2.0) * s * theta) - div_beta);
    // Θ
    let zt_term: T = (0..3).map(|i| zt[i] * (alpha * dchi[i] - chi * dal[i])).sum();
    let mut dtheta = alpha
        * (kd * kd / n(3.0) - (n(1.0) - n(4.0 / 3.0) * s) * kd * theta - k1 * (n(2.0) + k2) * theta - n(2.0 / 3.0) * s * theta * theta - n(0.5) * aa + n(0.5) * tr_rhat)
        + zt_term
        - n(8.0 * PI) * alpha * m.rho;
    // the paper's K
    let damp_k_of = |k: T| if keeps_k { -n(3.0) * k * (n(1.0) + k2) } else { k * (n(1.0) - k2) };
    let damp_k = damp_k_of(k1);
    let zt_dchi: T = (0..3).map(|i| zt[i] * dchi[i]).sum();
    let mut lap = n(0.0);
    for i in 0..3 {
        lap += chi * ghat_sc[i] * dal[i];
        for j in 0..3 {
            lap += ginv(i, j) * (-chi * ddal(i, j) + n(0.5) * dchi[i] * dal[j] + alpha * (n(1.0) - s) * rhat[i][j]);
        }
    }
    let mut dk = alpha
        * ((n(1.0) - n(2.0 / 3.0) * s) * kd * kd - n(2.0) * (n(1.0) - n(5.0 / 3.0) * s) * kd * theta + damp_k * theta + n(4.0 / 3.0) * s * theta * theta + s * aa
            + n(2.0) * (n(1.0) - s) * c * zt_dchi)
        + lap
        + n(4.0 * PI) * alpha * (m.s + m.rho - n(4.0) * (n(1.0) - s) * m.rho);
    if p.divide_by_lapse {
        dtheta -= k_out * (n(2.0) + k2) * theta;
        dk += damp_k_of(k_out) * theta;
    }
    r[Z_THETA] = dtheta;
    r[Z_KHAT] = dk - n(2.0) * (n(1.0) - s) * dtheta;
    // γ̃ and Ã
    let mut x = [[n(0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let zc: T = (0..3).map(|k| zt[k] * (g(k, i) * dchi[j] + g(k, j) * dchi[i])).sum();
            x[i][j] = chi * (-ddal(i, j) + (0..3).map(|k| cu[k][i][j] * dal[k]).sum::<T>()) - n(0.5) * (dchi[i] * dal[j] + dchi[j] * dal[i])
                + c * alpha * zc
                + alpha * rhat[i][j]
                - n(8.0 * PI) * alpha * chi * m.s_ij[sym6(i, j)];
        }
    }
    let x_tr: T = (0..3).map(|i| (0..3).map(|j| ginv(i, j) * x[i][j]).sum::<T>()).sum();
    for (cc, &(i, j)) in SYM6.iter().enumerate() {
        let lie_g: T = (0..3).map(|k| g(i, k) * d.dbeta[j][k] + g(j, k) * d.dbeta[i][k]).sum();
        r[Z_GT + cc] = -n(2.0) * alpha * a(i, j) + lie_g - n(2.0 / 3.0) * g(i, j) * div_beta;
        let aak: T = (0..3).map(|k| a(i, k) * a_mix[k][j]).sum();
        let lie_a: T = (0..3).map(|k| a(i, k) * d.dbeta[j][k] + a(j, k) * d.dbeta[i][k]).sum();
        r[Z_AT + cc] = alpha * (-n(2.0) * aak + (kd - n(2.0) * (n(1.0) - s) * theta) * a(i, j)) + lie_a - n(2.0 / 3.0) * a(i, j) * div_beta
            + (x[i][j] - g(i, j) * x_tr / n(3.0));
    }
    // Γ̂
    for i in 0..3 {
        let mut v = n(0.0);
        for j in 0..3 {
            for k in 0..3 {
                v += n(2.0) * alpha * cu[i][j][k] * a_up[j][k];
                v += ginv(j, k) * d.ddbeta[j * 3 + k][i] + ginv(i, j) * d.ddbeta[j * 3 + k][k] / n(3.0);
            }
            v += n(2.0) * alpha * (-n(1.5) * a_up[i][j] * dchi[j] / chi + ginv(i, j) * ((n(1.0) - n(4.0 / 3.0) * s) * d.dtheta[j] - n(2.0 / 3.0) * dkd[j]));
            v -= n(2.0) * c * theta * ginv(i, j) * dal[j] + n(2.0) * a_up[i][j] * dal[j];
            v -= gam_shift[j] * d.dbeta[j][i];
        }
        v -= n(2.0) * alpha * c * (n(2.0 / 3.0) * kd + n(4.0 / 3.0) * s * theta + k1) * zt[i];
        if p.divide_by_lapse {
            v -= n(2.0) * c * k_out * zt[i];
        }
        v -= (0..3).map(|j| n(16.0 * PI) * alpha * ginv(i, j) * m.s_i[j]).sum::<T>();
        v += n(2.0 / 3.0) * gam_shift[i] * div_beta;
        r[Z_GAM + i] = v;
    }
    gauge_rates(&mut r, chi, alpha, khat, &ghat, &beta, &d.dalpha, &d.dchi, &gim, p);
    // (the lapse and the shift only when they are evolved; Θ is no variable of BSSN)
    for f in 0..Z4C_FIELDS {
        if p.evolves(f) {
            r[f] += adv[f];
        }
    }
    r
}

// ---------------------------------------------------------------- everything at an interior point

/// The dissipation a run asks for.
#[derive(Clone, Copy, PartialEq, Debug)]
enum Dissipation {
    None,
    Plain,
    /// The strength grows with the shift ([`Z4cParams::ko_shift_weight`]).
    WithShift,
}

/// The options that decide which operations are done; two runs with the same ones share a list.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Options {
    /// With its numbers set to 0.
    params: Z4cParams,
    dissipation: Dissipation,
    /// Whether the caller gives a stress-energy at each point.
    sources: bool,
    /// Fields after the spacetime's: those of `matter`, or fields whose rates the caller gives at each point, without the dissipation.
    others: usize,
    matter: Option<Written>,
}

impl Options {
    /// `sources`: the caller gives a stress-energy at each point. `others`: the number of fields after the spacetime's; the caller gives their rates,
    /// if they are not those of `matter`.
    pub fn new(p: &Z4cParams, eps_ko: f64, sources: bool, others: usize, matter: Option<Written>) -> Self {
        assert!(matter.is_none_or(|m| m.fields() == others), "{matter:?} has not {others} fields");
        let shift = match p.gauge.shift {
            Shift::GammaDriver { coefficient, .. } => Shift::GammaDriver { eta: 0.0, coefficient },
            s => s,
        };
        let dissipation = if p.ko_shift_weight != 0.0 {
            Dissipation::WithShift
        } else if eps_ko != 0.0 {
            Dissipation::Plain
        } else {
            Dissipation::None
        };
        let params = p.with_damping(0.0, 0.0).with_shift(shift).with_ko_shift_weight(0.0).with_impose_algebraic_constraints(false);
        Self { params, dissipation, sources, others, matter }
    }

    /// Fields after the spacetime's.
    pub fn others(&self) -> usize {
        self.others
    }

    /// Whether the stress-energy is given as such, not by a kind of matter with fields of its own: a fluid's.
    pub fn stress_given(&self) -> bool {
        self.sources && self.others == 0
    }

    /// The model that has a text of its own on a card, and the options of the spacetime's text, which is then given the model's numbers.
    pub fn apart(&self) -> Option<(Written, Self)> {
        let m = self.matter.filter(|m| m.apart_on_cards() && !self.sources)?;
        Some((m, Self { sources: true, matter: None, ..*self }))
    }

    /// Whether the caller has numbers to give at each point.
    pub fn has_inputs(&self) -> bool {
        self.sources || (self.others > 0 && self.matter.is_none())
    }
}

/// The numbers of a run that the operations use.
#[derive(Clone, Copy)]
pub struct Numbers<T> {
    pub h: T,
    pub eps_ko: T,
    pub ko_shift_weight: T,
    pub chi_floor: T,
    pub kappa1: T,
    pub kappa2: T,
    pub eta: T,
}

impl Numbers<f64> {
    const COUNT: usize = 7;
    fn list(&self) -> [f64; Self::COUNT] {
        [self.h, self.eps_ko, self.ko_shift_weight, self.chi_floor, self.kappa1, self.kappa2, self.eta]
    }
}

/// The stress-energy of a model at an interior point and the rates of its fields, without the dissipation; χ no smaller than `floor`, as in the spacetime's rates: next to a
/// puncture it can fall below 0, where γ̃/χ has no √γ.
fn matter_here<T: Real>(m: &Written, h: T, floor: T, at: &impl Fn(usize, [isize; 3]) -> T) -> (Sources<T>, Vec<T>) {
    let here = |f: usize| at(f, [0; 3]);
    let first = |k: usize, f: usize| d1(|s| at(f, std::array::from_fn(|b| if k == b { s } else { 0 })), h);
    let chi = T::choose(floor.gt(here(Z_CHI)), floor, here(Z_CHI));
    let (point, slopes) = seen_by_matter(here, first, chi);
    let fields = Z4C_FIELDS..Z4C_FIELDS + m.fields();
    let own: Vec<T> = fields.clone().map(here).collect();
    let near: Vec<[T; 3]> = fields.map(|f| std::array::from_fn(|k| first(k, f))).collect();
    let second = |f: usize, c: usize| {
        let (a, b) = SYM6[c];
        let near = |i: isize, j: isize| at(Z4C_FIELDS + f, std::array::from_fn(|e| if e == a { i } else if e == b { j } else { 0 }));
        if a == b { d2(|i| near(i, 0), h) } else { d2_mixed(near, h) }
    };
    m.sources_and_rates(&own, &near, second, &point, &slopes)
}

/// The rates at an interior point: `at(f, offset)` is a field near it, `sources` the stress-energy that the caller gives (beside that of the
/// options' own matter), `other(f)` the rate that the caller gives field f after the spacetime's, to which the dissipation is added.
pub fn interior<T: Real>(o: &Options, q: &Numbers<T>, at: impl Fn(usize, [isize; 3]) -> T, sources: &Sources<T>, other: impl Fn(usize) -> T) -> Vec<T> {
    let (n, h) = (T::c, q.h);
    let along = |f: usize, a: usize, k: isize| at(f, std::array::from_fn(|b| if a == b { k } else { 0 }));
    let across = |f: usize, a: usize, b: usize, i: isize, j: isize| at(f, std::array::from_fn(|c| if c == a { i } else if c == b { j } else { 0 }));
    let first = |k: usize, f: usize| d1(|s| along(f, k, s), h);
    // ∂_k∂_l of a field, for each pair once
    let second = |f: usize| -> [T; 9] {
        let v: [T; 6] = std::array::from_fn(|c| match SYM6[c] {
            (k, l) if k == l => d2(|s| along(f, k, s), h),
            (k, l) => d2_mixed(|i, j| across(f, k, l, i, j), h),
        });
        full(&v)
    };
    let u: [T; Z4C_FIELDS] = std::array::from_fn(|f| at(f, [0; 3]));
    let (ddgt, ddbeta): ([[T; 9]; 6], [[T; 9]; 3]) = (std::array::from_fn(|c| second(Z_GT + c)), std::array::from_fn(|i| second(Z_BETA + i)));
    let d = Z4cDerivs {
        dchi: std::array::from_fn(|k| first(k, Z_CHI)),
        ddchi: second(Z_CHI),
        dgt: std::array::from_fn(|k| std::array::from_fn(|c| first(k, Z_GT + c))),
        ddgt: std::array::from_fn(|kl| std::array::from_fn(|c| ddgt[c][kl])),
        dkhat: std::array::from_fn(|k| first(k, Z_KHAT)),
        dtheta: std::array::from_fn(|k| first(k, Z_THETA)),
        dgam: std::array::from_fn(|k| std::array::from_fn(|i| first(k, Z_GAM + i))),
        dalpha: std::array::from_fn(|k| first(k, Z_ALPHA)),
        ddalpha: second(Z_ALPHA),
        dbeta: std::array::from_fn(|k| std::array::from_fn(|i| first(k, Z_BETA + i))),
        ddbeta: std::array::from_fn(|kl| std::array::from_fn(|i| ddbeta[i][kl])),
    };
    let beta: [T; 3] = std::array::from_fn(|i| u[Z_BETA + i]);
    // no advection where the shift is zero
    let moving = T::or(T::or(beta[0].ne(n(0.0)), beta[1].ne(n(0.0))), beta[2].ne(n(0.0)));
    let adv: [T; Z4C_FIELDS] = std::array::from_fn(|f| T::choose(moving, (0..3).map(|k| advect_upwind4(|s| along(f, k, s), beta[k], h)).sum(), n(0.0)));
    let p = RateParams::with_numbers(&o.params, q.kappa1, q.kappa2, q.eta);
    let spacetime = |s: &Sources<T>| rates(&u, &d, &adv, s, &p, q.chi_floor).to_vec();
    let mut r = match &o.matter {
        None => {
            let mut r = spacetime(sources);
            r.extend((0..o.others).map(other));
            r
        }
        Some(m) => {
            let (stress, own) = matter_here(m, h, q.chi_floor, &at);
            let mut r = spacetime(&if o.sources { stress.and(sources) } else { stress });
            r.extend(own);
            r
        }
    };
    // Kreiss–Oliger dissipation, Σ_a σ_a h⁵ (D₊D₋)³_a / 64, of every field.
    // Its weight ([`DissipationWeight`]) is that of the whole σ; where it is zero nothing is added
    let weight = o.params.dissipation_weight.at(u[Z_CHI]);
    let add = |r: T, x: T| T::choose(weight.ne(n(0.0)), r + x, r);
    match o.dissipation {
        Dissipation::None => {}
        Dissipation::Plain => {
            let scale = q.eps_ko / (n(64.0) * h) * weight;
            for (f, r) in r.iter_mut().enumerate() {
                let mut s = n(0.0);
                for a in 0..3 {
                    s += d6(|k| along(f, a, k));
                }
                *r = add(*r, scale * s);
            }
        }
        // Carroll et al. 2026, arXiv:2612.25040, Eq. 45, per direction as their Sec. V.5.3 says for three dimensions:
        // σ_a = σ₀ + c_p |β^a| along axis a, with β of this stage
        Dissipation::WithShift => {
            let sig: [T; 3] = std::array::from_fn(|a| (q.eps_ko + q.ko_shift_weight * beta[a].abs()) * weight);
            for (f, r) in r.iter_mut().enumerate() {
                let mut s = n(0.0);
                for a in 0..3 {
                    s += sig[a] * d6(|k| along(f, a, k));
                }
                *r = add(*r, s / (n(64.0) * h));
            }
        }
    }
    r
}

/// [`interior`] written down for these options: the numbers are its parameters; its inputs are [`Sources::numbers`], if there are
/// sources, and after them the rates of the other fields, if the caller gives them.
pub fn write_down(o: &Options) -> OpList {
    OpList::record(|| {
        let p = Rec::param;
        let q = Numbers { h: p(0), eps_ko: p(1), ko_shift_weight: p(2), chi_floor: p(3), kappa1: p(4), kappa2: p(5), eta: p(6) };
        let sources = if o.sources { Sources::from_numbers(Rec::input) } else { Sources::vacuum() };
        interior(o, &q, Rec::field, &sources, |f| Rec::input(SOURCES + f))
    })
}

/// [`matter_here`] written down, as [`write_down`] for a caller that gives them takes its inputs; of the numbers only h and the floor of χ are used.
pub fn write_down_matter(m: &Written) -> OpList {
    OpList::record(|| {
        let (s, own) = matter_here(m, Rec::param(0), Rec::param(3), &Rec::field);
        let ([x, y, z], [a, b, c, d, e, f]) = (s.s_i, s.s_ij);
        [s.rho, x, y, z, a, b, c, d, e, f, s.s].into_iter().chain(own).collect()
    })
}

/// [`interior`] for rows of points.
pub struct RowRates {
    list: Arc<Placed>,
    numbers: [f64; Numbers::<f64>::COUNT],
}

impl RowRates {
    /// For fields in an array of this shape. The list is made when these options and this shape are first asked for (a few milliseconds), and
    /// kept.
    pub fn new(o: Options, q: &Numbers<f64>, strides: Strides) -> Self {
        /// So many lists are kept, some 200 kB each: more than the boxes of a run have shapes.
        const KEPT: usize = 32;
        type Kept = Vec<((Options, Strides), Arc<Placed>)>;
        static LISTS: Mutex<Kept> = Mutex::new(Vec::new());
        let mut lists = LISTS.lock().unwrap_or_else(|e| e.into_inner());
        let list = match lists.iter().find(|(have, _)| *have == (o, strides)) {
            Some((_, l)) => l.clone(),
            None => {
                let l = Arc::new(write_down(&o).place(strides));
                if lists.len() == KEPT {
                    lists.remove(0);
                }
                lists.push(((o, strides), l.clone()));
                l
            }
        };
        Self { list, numbers: q.list() }
    }

    /// The working numbers of one thread.
    pub fn prepare(&self) -> Work {
        self.list.prepare(&self.numbers)
    }

    /// The rates at `points` neighbours along z from `point` on, at most [`super::oplist::LANES`]; `input(k, i)` as in [`write_down`], at the i-th of
    /// them. Read them with [`Self::rate`].
    pub fn run(&self, fields: &mut [f64], point: usize, points: usize, work: &mut Work, input: impl Fn(usize, usize) -> f64) {
        self.list.run(fields, point, points, work, input);
    }

    /// The rates of field `f` after [`Self::run`].
    pub fn rate<'a>(&self, f: usize, fields: &'a [f64], point: usize, work: &'a Work) -> &'a [f64] {
        self.list.output(f, fields, point, work)
    }
}

#[cfg(test)]
#[path = "z4c_rates_tests.rs"]
mod tests;
