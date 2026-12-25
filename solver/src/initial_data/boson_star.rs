//! Boson stars: spherically symmetric equilibrium solutions of the Einstein–Klein–Gordon system for the
//! complex scalar field of [`crate::fields::complex_scalar`], boosted and superposed as 3D initial data.
//!
//! **Equilibrium** (Helfer et al. 2021, "Malaise and remedy of binary boson-star initial data", sec. 2.3; the same
//! system as Liebling & Palenzuela's eqs. 34–39). Polar-areal coordinates,
//! ds² = −e^{2Φ} dt² + (1 − 2m/r)^{-1} dr² + r² dΩ² (eq. 21), φ = A(r) e^{iωt} (eq. 22), G = μ = 1; with
//! X = (1 − 2m/r)^{-1/2} and η = A′/X:
//!   Φ′ = m/(r(r − 2m)) + 2πr X² (η² + ω² e^{−2Φ} A² − V),       (25; with L&P eq. 35: the radial pressure term carries X²)
//!   m′ = 2πr² (η² + ω² e^{−2Φ} A² + V),                          (26)
//!   A′ = X η,                                                       (27)
//!   η′ = −2η/r − η Φ′ + X (V′ − ω² e^{−2Φ}) A,                     (28)
//! with A(0) = A_ctr, m(0) = η(0) = 0 and A(∞) = 0 (eq. 29). For given A_ctr the frequency is found by shooting
//! (bisection on ω with Φ(0) = 0, then Φ shifted so that e^{2Φ} = 1 − 2M/r at the outer radius): the ground state has
//! no node. Where the shooting solutions separate, the field is continued by its asymptotic form (eq. 30),
//! A ∝ exp(−√(1 − ω² e^{−2Φ}) r)/r. Outputs: the ADM mass M = m(∞), the Noether charge (boson number)
//! N = 4π ∫ X r² ω A² e^{−Φ} dr (L&P eqs. 13–15), the areal radius r₉₉ holding 99 % of the mass, and the
//! compactness max m(r)/r (Helfer et al. Table 1) and M/r₉₉.
//!
//! **Isotropic coordinates** (Helfer et al. eqs. 31–34): R = f r with f′ = f (X − 1)/r, f(0) arbitrary, scaled so that
//! R(r_out) matches Schwarzschild (eq. 34); ψ² = r/R, the lapse e^Φ; ds² = −e^{2Φ} dt² + ψ⁴ (dR² + R² dΩ²).
//!
//! **Boost** (Helfer et al. sec. 2.4, eqs. 36–42): the rest-frame metric and field and their first derivatives,
//! Lorentz-transformed; a point of the initial slice t̃ = 0 corresponds to the rest-frame time t = −γ v·x̃.
//!
//! **Superposition** (Helfer et al. sec. 3): plain (eq. 43), γ_ij = γ^A_ij + γ^B_ij − δ_ij, or adjusted (eq. 45),
//! γ_ij = γ^A_ij + γ^B_ij − γ^B_ij(x_A), which restores each star's volume element at its centre; here the
//! subtracted constant is ½[γ^B_ij(x_A) + γ^A_ij(x_B)], equal to eq. 45's for the symmetric binaries Helfer et al.
//! consider (equal stars, v_A v_A = v_B v_B). K_ij = γ_m(i [K^A_j)n γ_A^nm + K^B_j)n γ_B^nm] and φ, Π, Ψ_i add.
//! A single star keeps its own lapse and shift; several stars start with α = (det γ)^{-1/6} (= √χ) and β = 0, as in
//! Helfer et al.

#![allow(clippy::needless_range_loop)] // index loops in the tensors' notation (and the CUDA's order)

mod relax;

use crate::fields::complex_scalar::{ComplexScalarField, Potential, CS_FIELDS};
use crate::mesh::refinement_tree::RefinedTree;
use crate::spacetime::z4c::Z4C_FIELDS;
use crate::spacetime::z4c_grid::Z4cGrid;
use std::f64::consts::PI;
use std::sync::Arc;

/// Options of the equilibrium solve.
#[derive(Debug, Clone, Copy)]
pub struct SolveOptions {
    /// Radial step of the fourth-order Runge–Kutta integration.
    pub dr: f64,
    /// Furthest radius the shooting integrates to.
    pub r_max: f64,
}

impl Default for SolveOptions {
    fn default() -> Self {
        Self { dr: 1e-3, r_max: 400.0 }
    }
}

/// A spherically symmetric equilibrium boson star (ground state).
#[derive(Debug, Clone)]
pub struct BosonStar {
    pub potential: Potential,
    /// Central amplitude A(0) of φ = A e^{iωt}.
    pub a_ctr: f64,
    /// Frequency ω (lapse → 1 at infinity), in units of μ.
    pub omega: f64,
    /// ADM mass M (units M_Pl²/μ).
    pub mass: f64,
    /// Noether charge (boson number) N (units M_Pl²/μ²).
    pub number: f64,
    /// Areal radius holding 99 % of the mass.
    pub r99: f64,
    /// max m(r)/r (Helfer et al.'s compactness).
    pub compactness: f64,
    /// Radius from which the field is its asymptotic form.
    pub r_match: f64,
    /// Polar-areal profile on r_k = k dr: [m, Φ, A, η, ln f].
    pub dr: f64,
    pub areal: Vec<[f64; 5]>,
    /// Isotropic tables on R_k = k d_iso: [A, dA/dR, α, dα/dR, ψ, dψ/dR].
    pub d_iso: f64,
    pub iso: Vec<[f64; 6]>,
    /// Decay rate of the field beyond the tables.
    kappa: f64,
}

fn rhs(r: f64, y: &[f64; 5], w2: f64, pot: &Potential) -> [f64; 5] {
    let (m, ph, a, eta) = (y[0], y[1], y[2], y[3]);
    let (v, dv) = pot.eval(a * a);
    let we = w2 * (-2.0 * ph).exp();
    if r == 0.0 {
        return [0.0, 0.0, 0.0, (dv - we) * a / 3.0, 0.0];
    }
    let x = 1.0 / (1.0 - 2.0 * m / r).sqrt();
    let dph = m / (r * (r - 2.0 * m)) + 2.0 * PI * r * x * x * (eta * eta + we * a * a - v);
    let dm = 2.0 * PI * r * r * (eta * eta + we * a * a + v);
    let da = x * eta;
    let deta = -2.0 * eta / r - eta * dph + x * (dv - we) * a;
    [dm, dph, da, deta, (x - 1.0) / r]
}

fn rk4(r: f64, y: &[f64; 5], h: f64, w2: f64, pot: &Potential) -> [f64; 5] {
    let add = |y: &[f64; 5], k: &[f64; 5], c: f64| -> [f64; 5] { std::array::from_fn(|i| y[i] + c * k[i]) };
    let k1 = rhs(r, y, w2, pot);
    let k2 = rhs(r + 0.5 * h, &add(y, &k1, 0.5 * h), w2, pot);
    let k3 = rhs(r + 0.5 * h, &add(y, &k2, 0.5 * h), w2, pot);
    let k4 = rhs(r + h, &add(y, &k3, h), w2, pot);
    std::array::from_fn(|i| y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]))
}

/// Integrate outward with Φ(0) = 0 and frequency `w`: +1 if A turns up (ω too low), −1 if A crosses zero or the
/// metric degenerates (ω too high); the profile up to the stop.
fn shoot(a_ctr: f64, w: f64, pot: &Potential, o: &SolveOptions) -> (i32, Vec<[f64; 5]>) {
    let mut y = [0.0, 0.0, a_ctr, 0.0, 0.0];
    let mut prof = vec![y];
    let n = (o.r_max / o.dr) as usize;
    for k in 0..n {
        let r = k as f64 * o.dr;
        y = rk4(r, &y, o.dr, w * w, pot);
        let r1 = r + o.dr;
        if y[2] < 0.0 {
            return (-1, prof);
        }
        // ω too low: the field grows without crossing zero, possibly until the metric degenerates (it may rise for
        // a while inside a solitonic star, so only a clear divergence counts)
        if !y.iter().all(|v| v.is_finite()) || 2.0 * y[0] >= r1 || y[2] > 1.5 * a_ctr || (y[3] > 0.0 && y[2] < 1e-3 * a_ctr) {
            return (1, prof);
        }
        prof.push(y);
    }
    (0, prof)
}

/// What shooting found: the frequency (Φ(0) = 0), the profile, and the index up to which it can be used.
struct Shot {
    w: f64,
    profile: Vec<[f64; 5]>,
    matched: usize,
}

/// A star whose field falls below this part of its central value before the shooting solutions separate is taken from shooting.
const REACHED: f64 = 1e-4;

/// Bisection on ω for the ground state of central amplitude `a_ctr`.
fn shooting(pot: &Potential, a_ctr: f64, o: &SolveOptions) -> Result<Shot, String> {
    let mut lo = 0.0;
    let mut hi = 1.0;
    let mut guard = 0;
    while shoot(a_ctr, hi, pot, o).0 != -1 {
        hi *= 2.0;
        guard += 1;
        if guard > 30 {
            return Err("no frequency bracket found".into());
        }
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        match shoot(a_ctr, mid, pot, o).0 {
            -1 => hi = mid,
            1 => lo = mid,
            _ => {
                lo = mid;
                break;
            }
        }
    }
    let (_, plo) = shoot(a_ctr, lo, pot, o);
    let (_, phi_) = shoot(a_ctr, hi, pot, o);
    // the radius where the two bracketing solutions separate: beyond it, the asymptotic form
    let mut km = plo.len().min(phi_.len()) - 1;
    for k in 1..plo.len().min(phi_.len()) {
        if (plo[k][2] - phi_[k][2]).abs() > 1e-6 * plo[k][2] {
            km = k;
            break;
        }
    }
    km = km.saturating_sub(km / 20).max(4);
    Ok(Shot { w: lo, profile: plo, matched: km })
}

/// Cubic Lagrange interpolation of `col(k)` on a uniform grid of spacing `d` (k ≥ 0), with parity `even` across 0.
fn lagrange(x: f64, d: f64, len: usize, even: bool, col: impl Fn(usize) -> f64) -> f64 {
    let s = x / d;
    let i0 = (s.floor() as i64 - 1).min(len as i64 - 4);
    let mut v = 0.0;
    for a in 0..4 {
        let ia = i0 + a;
        let mut w = 1.0;
        for b in 0..4 {
            if a != b {
                w *= (s - (i0 + b) as f64) / (a - b) as f64;
            }
        }
        let val = if ia >= 0 {
            col(ia as usize)
        } else if even {
            col((-ia) as usize)
        } else {
            -col((-ia) as usize)
        };
        v += w * val;
    }
    v
}

impl BosonStar {
    /// Solve for the ground state of central amplitude `a_ctr`. Several stars can share one central amplitude (solitonic potential, small σ₀): this is the
    /// first of [`BosonStar::solve_all`].
    ///
    /// Every star is solved a second time, by relaxation with twice the step, and returned only if frequency, mass and boson number agree to 10⁻⁵.
    /// An error is a [`crate::Error::InitialData`].
    pub fn solve(potential: Potential, a_ctr: f64, o: SolveOptions) -> crate::Result<Self> {
        Self::solve_s(potential, a_ctr, o, 1).map(|mut s| s.swap_remove(0)).map_err(|e| crate::Error::initial_data(format!("boson star of central amplitude {a_ctr}: {e}")))
    }

    /// All ground states of central amplitude `a_ctr` (at least one), in the order in which the family of stars reaches them from small amplitudes on.
    /// The family is followed until its central amplitude is 1.2 `a_ctr`; if that fails, the error says how far it got. With the other two potentials there
    /// is one star.
    pub fn solve_all(potential: Potential, a_ctr: f64, o: SolveOptions) -> crate::Result<Vec<Self>> {
        Self::solve_s(potential, a_ctr, o, usize::MAX).map_err(|e| crate::Error::initial_data(format!("boson star of central amplitude {a_ctr}: {e}")))
    }

    fn solve_s(potential: Potential, a_ctr: f64, o: SolveOptions, most: usize) -> Result<Vec<Self>, String> {
        if !(a_ctr > 0.0 && a_ctr.is_finite()) {
            return Err("the central amplitude must be positive".into());
        }
        if !(o.dr > 0.0 && o.dr <= 0.05) {
            return Err(format!("the radial step dr = {} must be positive and at most 0.05", o.dr));
        }
        if most == 1 || !matches!(potential, Potential::Solitonic { .. }) {
            // shooting is enough if it got into the field's tail; if it nearly did, relaxation starts from it
            if let Ok(mut s) = shooting(&potential, a_ctr, &o) {
                let reached = s.profile[s.matched][2] / a_ctr;
                s.profile.truncate(s.matched + 1);
                if reached < REACHED {
                    return Ok(vec![Self::checked(potential, a_ctr, o, s.w, s.profile)?]);
                }
                if reached < 0.05 {
                    if let Some(p) = relax::again(&potential, s.w, &s.profile, o.dr, o.dr) {
                        let (w, inner) = p.unrolled(&potential);
                        return Ok(vec![Self::checked(potential, a_ctr, o, w, inner)?]);
                    }
                }
            }
        }
        let found = relax::stars(&potential, a_ctr, &o, most)?;
        found
            .iter()
            .map(|p| {
                let (w, inner) = p.unrolled(&potential);
                Self::checked(potential, a_ctr, o, w, inner)
            })
            .collect()
    }

    /// The star, if solving it again by relaxation with twice the step gives the same one.
    fn checked(potential: Potential, a_ctr: f64, o: SolveOptions, w: f64, inner: Vec<[f64; 5]>) -> Result<Self, String> {
        let twice = SolveOptions { dr: 2.0 * o.dr, ..o };
        let Some(p) = relax::again(&potential, w, &inner, o.dr, twice.dr) else {
            return Err("no star was found: a second solution, by relaxation with twice the radial step, did not converge to a star without nodes. Try a smaller dr or another central amplitude".into());
        };
        let (w2, inner2) = p.unrolled(&potential);
        let other = Self::from_inner(potential, a_ctr, twice, w2, inner2)?;
        let star = Self::from_inner(potential, a_ctr, o, w, inner)?;
        let change = [(star.omega, other.omega), (star.mass, other.mass), (star.number, other.number)].iter().fold(0.0f64, |s, (a, b)| s.max((b / a - 1.0).abs()));
        if !(change < 1e-5) {
            return Err(format!("no star was found: with twice the radial step the solution changes by {change:.1e} of its value (allowed: 1e-5). Try a smaller dr or another central amplitude"));
        }
        Ok(star)
    }

    /// The star from its frequency and profile (Φ(0) = 0) up to where the field is small: the exponential tail, the outputs and the isotropic tables.
    fn from_inner(potential: Potential, a_ctr: f64, o: SolveOptions, w_c: f64, plo: Vec<[f64; 5]>) -> Result<Self, String> {
        let km = plo.len() - 1;
        let we_m = w_c * w_c * (-2.0 * plo[km][1]).exp();
        if we_m >= 1.0 {
            return Err(format!("ω² e^(−2Φ) = {we_m} ≥ 1 at the matching radius: no bound state"));
        }
        let kappa = (potential.eval(0.0).1 - we_m).sqrt();
        let r_m = km as f64 * o.dr;
        let a_m = plo[km][2];
        let tail = |r: f64| -> (f64, f64) {
            let a = a_m * r_m / r * (-kappa * (r - r_m)).exp();
            (a, -a * (1.0 / r + kappa))
        };
        // continue m, Φ, ln f with the asymptotic field out to where it is negligible
        let r_out = r_m + (40.0 / kappa).max(2.0 * r_m).min(o.r_max);
        let mut areal = plo.clone();
        let n_out = ((r_out - r_m) / o.dr).ceil() as usize;
        let mut y = plo[km];
        for k in 0..n_out {
            let r = r_m + k as f64 * o.dr;
            // RK4 on (m, Φ, ln f) with A, A′ given
            let f = |r: f64, y: &[f64; 5]| -> [f64; 5] {
                let (a, da) = tail(r);
                let x = 1.0 / (1.0 - 2.0 * y[0] / r).sqrt();
                let eta = da / x;
                let mut yy = *y;
                yy[2] = a;
                yy[3] = eta;
                let d = rhs(r, &yy, w_c * w_c, &potential);
                [d[0], d[1], 0.0, 0.0, d[4]]
            };
            let add = |y: &[f64; 5], k: &[f64; 5], c: f64| -> [f64; 5] { std::array::from_fn(|i| y[i] + c * k[i]) };
            let k1 = f(r, &y);
            let k2 = f(r + 0.5 * o.dr, &add(&y, &k1, 0.5 * o.dr));
            let k3 = f(r + 0.5 * o.dr, &add(&y, &k2, 0.5 * o.dr));
            let k4 = f(r + o.dr, &add(&y, &k3, o.dr));
            y = std::array::from_fn(|i| y[i] + o.dr / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
            let r1 = r + o.dr;
            let (a, da) = tail(r1);
            let x = 1.0 / (1.0 - 2.0 * y[0] / r1).sqrt();
            y[2] = a;
            y[3] = da / x;
            areal.push(y);
        }
        let last = areal.len() - 1;
        let r_end = last as f64 * o.dr;
        let mass = areal[last][0];
        // shift Φ to Schwarzschild at r_end; ω follows
        let c = 0.5 * (1.0 - 2.0 * mass / r_end).ln() - areal[last][1];
        for p in areal.iter_mut() {
            p[1] += c;
        }
        let omega = w_c * c.exp();
        // Noether charge (Simpson), r99, compactness
        let integrand = |k: usize| {
            let r = k as f64 * o.dr;
            let p = &areal[k];
            if r == 0.0 {
                return 0.0;
            }
            let x = 1.0 / (1.0 - 2.0 * p[0] / r).sqrt();
            4.0 * PI * x * r * r * omega * p[2] * p[2] * (-p[1]).exp()
        };
        let mut number = 0.0;
        let ne = if last.is_multiple_of(2) { last } else { last - 1 };
        for k in (0..ne).step_by(2) {
            number += o.dr / 3.0 * (integrand(k) + 4.0 * integrand(k + 1) + integrand(k + 2));
        }
        let mut r99 = r_end;
        for k in 1..=last {
            if areal[k][0] >= 0.99 * mass {
                let (m0, m1) = (areal[k - 1][0], areal[k][0]);
                r99 = (k as f64 - 1.0 + (0.99 * mass - m0) / (m1 - m0)) * o.dr;
                break;
            }
        }
        let compactness = (1..=last).map(|k| areal[k][0] / (k as f64 * o.dr)).fold(0.0f64, f64::max);
        // isotropic radius: R = s f r, f = exp(ln f), s from eq. 34 at r_end
        let rr = |k: usize| -> f64 { k as f64 * o.dr * areal[k][4].exp() };
        let r_ob = 0.5 * (r_end - mass) * (1.0 + (1.0 - mass * mass / ((r_end - mass) * (r_end - mass))).sqrt());
        let s = r_ob / rr(last);
        let d_iso = o.dr * s * areal[0][4].exp();
        let n_iso = (s * rr(last) / d_iso).floor() as usize;
        let mut iso = Vec::with_capacity(n_iso + 1);
        let mut k = 0usize;
        let col = |kk: usize, c: usize| areal[kk][c];
        for i in 0..=n_iso {
            let big_r = i as f64 * d_iso;
            while k + 1 < last && s * rr(k + 1) < big_r {
                k += 1;
            }
            // r with R(r) = big_r: secant between k and k + 1, then Newton on the interpolant
            let (r0, r1) = (k as f64 * o.dr, (k + 1) as f64 * o.dr);
            let (q0, q1) = (s * rr(k), s * rr(k + 1));
            let mut r = if q1 > q0 { r0 + (big_r - q0) / (q1 - q0) * (r1 - r0) } else { r0 };
            let rof = |r: f64| s * r * lagrange(r, o.dr, last + 1, true, |kk| col(kk, 4)).exp();
            for _ in 0..3 {
                let e = 1e-6 * o.dr;
                let d = (rof(r + e) - rof(r - e)) / (2.0 * e);
                r -= (rof(r) - big_r) / d;
            }
            let m = lagrange(r, o.dr, last + 1, false, |kk| col(kk, 0));
            let ph = lagrange(r, o.dr, last + 1, true, |kk| col(kk, 1));
            let a = lagrange(r, o.dr, last + 1, true, |kk| col(kk, 2));
            let eta = lagrange(r, o.dr, last + 1, false, |kk| col(kk, 3));
            let f = lagrange(r, o.dr, last + 1, true, |kk| col(kk, 4)).exp();
            let x = if r > 0.0 { 1.0 / (1.0 - 2.0 * m / r).sqrt() } else { 1.0 };
            let (v, _) = potential.eval(a * a);
            let we = omega * omega * (-2.0 * ph).exp();
            let dph_dr = if r > 0.0 { m / (r * (r - 2.0 * m)) + 2.0 * PI * r * x * x * (eta * eta + we * a * a - v) } else { 0.0 };
            let dr_dbig = 1.0 / (s * f * x);
            let alpha = ph.exp();
            let psi = if big_r > 0.0 { (r / big_r).sqrt() } else { 1.0 / (s * f).sqrt() };
            let dpsi = if big_r > 0.0 { -0.5 * (x - 1.0) / x * psi / big_r } else { 0.0 };
            iso.push([a, eta / (s * f), alpha, alpha * dph_dr * dr_dbig, psi, dpsi]);
        }
        Ok(Self { potential, a_ctr, omega, mass, number, r99, compactness, r_match: r_m, dr: o.dr, areal, d_iso, iso, kappa })
    }

    /// Isotropic profile at radius R: [A, dA/dR, α, dα/dR, ψ, dψ/dR]; Schwarzschild (and the field's exponential
    /// tail) beyond the tables.
    pub fn isotropic(&self, big_r: f64) -> [f64; 6] {
        let len = self.iso.len();
        let r_end = (len - 1) as f64 * self.d_iso;
        if big_r >= r_end - 2.0 * self.d_iso {
            let m = self.mass;
            let q = 1.0 + 0.5 * m / big_r;
            let p = 1.0 - 0.5 * m / big_r;
            let a_end = self.iso[len - 3][0];
            let r3 = (len - 3) as f64 * self.d_iso;
            let a = a_end * r3 / big_r * (-self.kappa * (big_r - r3)).exp();
            let dq = -0.5 * m / (big_r * big_r);
            return [a, -a * (1.0 / big_r + self.kappa), p / q, (-dq * q - p * dq) / (q * q), q, dq];
        }
        let even = [true, false, true, false, true, false];
        std::array::from_fn(|c| lagrange(big_r, self.d_iso, len, even[c], |k| self.iso[k][c]))
    }
}

/// One star of a configuration: an equilibrium solution placed at `position`, moving with `velocity`, with the phase
/// φ = A e^{i(ωt + phase)}.
#[derive(Debug, Clone)]
pub struct PlacedStar {
    pub star: Arc<BosonStar>,
    pub position: [f64; 3],
    pub velocity: [f64; 3],
    pub phase: f64,
}

/// ADM data and field of one star or a superposition at a point: γ_ij, K_ij, α, β^i, and the 10 matter fields
/// (φ_R, φ_I, Π_R, Π_I, Ψ_R, Ψ_I).
#[derive(Debug, Clone, Copy)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct PointData {
    pub gamma: [f64; 6],
    pub k: [f64; 6],
    pub alpha: f64,
    pub beta: [f64; 3],
    pub fields: [f64; CS_FIELDS],
}

const SYM: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
fn s6(i: usize, j: usize) -> usize {
    [[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j]
}
fn inv3(g: &[f64; 6]) -> [f64; 6] {
    let [xx, xy, xz, yy, yz, zz] = *g;
    let det = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
    [(yy * zz - yz * yz) / det, (xz * yz - xy * zz) / det, (xy * yz - xz * yy) / det, (xx * zz - xz * xz) / det, (xy * xz - xx * yz) / det, (xx * yy - xy * xy) / det]
}
fn det3(g: &[f64; 6]) -> f64 {
    let [xx, xy, xz, yy, yz, zz] = *g;
    xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz)
}

impl PlacedStar {
    /// The star's data at the point `x` of the slice t̃ = 0 (global coordinates).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn at(&self, x: [f64; 3]) -> PointData {
        let xt = [x[0] - self.position[0], x[1] - self.position[1], x[2] - self.position[2]];
        let u = self.velocity;
        let u2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
        // Λ^μ_ã = ∂x^μ/∂x̃^a (rest from boosted): the star moves with velocity u in the boosted frame
        let mut lam = [[0.0; 4]; 4];
        let gam = 1.0 / (1.0 - u2).sqrt();
        lam[0][0] = gam;
        for i in 0..3 {
            lam[0][i + 1] = -gam * u[i];
            lam[i + 1][0] = -gam * u[i];
            for j in 0..3 {
                lam[i + 1][j + 1] = if i == j { 1.0 } else { 0.0 } + if u2 > 0.0 { (gam - 1.0) * u[i] * u[j] / u2 } else { 0.0 };
            }
        }
        // rest-frame coordinates of the point (t̃ = 0)
        let t = lam[0][1] * xt[0] + lam[0][2] * xt[1] + lam[0][3] * xt[2];
        let xr: [f64; 3] = std::array::from_fn(|i| lam[i + 1][1] * xt[0] + lam[i + 1][2] * xt[1] + lam[i + 1][3] * xt[2]);
        let rr = (xr[0] * xr[0] + xr[1] * xr[1] + xr[2] * xr[2]).sqrt();
        let [a, da, al, dal, psi, dpsi] = self.star.isotropic(rr);
        let nhat: [f64; 3] = if rr > 0.0 { std::array::from_fn(|i| xr[i] / rr) } else { [0.0; 3] };
        // rest-frame metric and its derivatives ∂_λ g_μν (static: ∂_0 = 0)
        let psi4 = psi * psi * psi * psi;
        let mut g = [[0.0; 4]; 4];
        g[0][0] = -al * al;
        for i in 1..4 {
            g[i][i] = psi4;
        }
        let mut dg = [[[0.0; 4]; 4]; 4];
        for l in 1..4 {
            dg[l][0][0] = -2.0 * al * dal * nhat[l - 1];
            for i in 1..4 {
                dg[l][i][i] = 4.0 * psi * psi * psi * dpsi * nhat[l - 1];
            }
        }
        // the field and its derivatives
        let th = self.star.omega * t + self.phase;
        let (c, s) = (th.cos(), th.sin());
        let (pr, pi) = (a * c, a * s);
        let mut dpr = [0.0; 4];
        let mut dpi = [0.0; 4];
        dpr[0] = -self.star.omega * pi;
        dpi[0] = self.star.omega * pr;
        for l in 1..4 {
            dpr[l] = da * c * nhat[l - 1];
            dpi[l] = da * s * nhat[l - 1];
        }
        // boosted: G_ab = Λ^μ_a Λ^ν_b g_μν, ∂_c G_ab = Λ^λ_c Λ^μ_a Λ^ν_b ∂_λ g_μν
        let mut gb = [[0.0; 4]; 4];
        let mut dgb = [[[0.0; 4]; 4]; 4];
        // first contract the λ index, then μ, ν
        let mut t1 = [[[0.0; 4]; 4]; 4]; // [c][μ][ν]
        for cc in 0..4 {
            for m in 0..4 {
                for n in 0..4 {
                    let mut v = 0.0;
                    for l in 0..4 {
                        v += lam[l][cc] * dg[l][m][n];
                    }
                    t1[cc][m][n] = v;
                }
            }
        }
        for aa in 0..4 {
            for bb in 0..4 {
                let mut v = 0.0;
                for m in 0..4 {
                    for n in 0..4 {
                        v += lam[m][aa] * lam[n][bb] * g[m][n];
                    }
                }
                gb[aa][bb] = v;
                for cc in 0..4 {
                    let mut w = 0.0;
                    for m in 0..4 {
                        for n in 0..4 {
                            w += lam[m][aa] * lam[n][bb] * t1[cc][m][n];
                        }
                    }
                    dgb[cc][aa][bb] = w;
                }
            }
        }
        let dphr: [f64; 4] = std::array::from_fn(|aa| (0..4).map(|m| lam[m][aa] * dpr[m]).sum());
        let dphi: [f64; 4] = std::array::from_fn(|aa| (0..4).map(|m| lam[m][aa] * dpi[m]).sum());
        // 3+1
        let gamma: [f64; 6] = std::array::from_fn(|c| gb[SYM[c].0 + 1][SYM[c].1 + 1]);
        let gi = inv3(&gamma);
        let beta_low = [gb[0][1], gb[0][2], gb[0][3]];
        let beta: [f64; 3] = std::array::from_fn(|k| (0..3).map(|l| gi[s6(k, l)] * beta_low[l]).sum());
        let b2: f64 = (0..3).map(|k| beta[k] * beta_low[k]).sum();
        let alpha = (b2 - gb[0][0]).sqrt();
        let kk: [f64; 6] = std::array::from_fn(|c| {
            let (k, l) = SYM[c];
            let mut v = dgb[0][k + 1][l + 1];
            for m in 0..3 {
                v -= beta[m] * dgb[m + 1][k + 1][l + 1];
            }
            // γ_ml ∂_k β^m = ∂_k G_0l − β^m ∂_k G_lm, and the same with k ↔ l
            let mut dk = dgb[k + 1][0][l + 1];
            let mut dl = dgb[l + 1][0][k + 1];
            for m in 0..3 {
                dk -= beta[m] * dgb[k + 1][l + 1][m + 1];
                dl -= beta[m] * dgb[l + 1][k + 1][m + 1];
            }
            -(v - dk - dl) / (2.0 * alpha)
        });
        let psi_r = [dphr[1], dphr[2], dphr[3]];
        let psi_i = [dphi[1], dphi[2], dphi[3]];
        let pi_r = (dphr[0] - (0..3).map(|m| beta[m] * psi_r[m]).sum::<f64>()) / alpha;
        let pi_i = (dphi[0] - (0..3).map(|m| beta[m] * psi_i[m]).sum::<f64>()) / alpha;
        PointData { gamma, k: kk, alpha, beta, fields: [pr, pi, pi_r, pi_i, psi_r[0], psi_r[1], psi_r[2], psi_i[0], psi_i[1], psi_i[2]] }
    }
}

/// How several stars are superposed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Superposition {
    /// Helfer et al. eq. 43: γ = Σ γ_A − (n − 1) δ.
    Plain,
    /// Helfer et al. eq. 45 (two stars): γ = γ_A + γ_B − ½[γ_B(x_A) + γ_A(x_B)].
    Adjusted,
}

/// A configuration of boson stars: initial data at any point.
#[derive(Debug, Clone)]
pub struct BosonStarData {
    pub stars: Vec<PlacedStar>,
    pub superposition: Superposition,
    /// The constant metric subtracted in the superposition.
    background: [f64; 6],
}

impl BosonStarData {
    pub fn new(stars: Vec<PlacedStar>, superposition: Superposition) -> crate::Result<Self> {
        Self::new_s(stars, superposition).map_err(crate::Error::initial_data)
    }

    fn new_s(stars: Vec<PlacedStar>, superposition: Superposition) -> Result<Self, String> {
        if stars.is_empty() {
            return Err("boson stars: at least one star".into());
        }
        let n = stars.len() as f64;
        let mut background = [0.0; 6];
        match superposition {
            Superposition::Plain => {
                for c in [0, 3, 5] {
                    background[c] = n - 1.0;
                }
            }
            Superposition::Adjusted => {
                if stars.len() != 2 {
                    return Err(format!("boson stars: the adjusted superposition (Helfer et al. eq. 45) is for two stars, not {}", stars.len()));
                }
                let gb = stars[1].at(stars[0].position).gamma;
                let ga = stars[0].at(stars[1].position).gamma;
                for c in 0..6 {
                    background[c] = 0.5 * (ga[c] + gb[c]);
                }
            }
        }
        Ok(Self { stars, superposition, background })
    }

    /// The constant the metric tends to far away: Σ δ less the constant subtracted (δ for one star and for the plain superposition).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn far_metric(&self) -> [f64; 6] {
        let n = self.stars.len() as f64;
        std::array::from_fn(|c| if [0, 3, 5].contains(&c) { n - self.background[c] } else { -self.background[c] })
    }

    /// The data at a point (global coordinates).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn at(&self, x: [f64; 3]) -> PointData {
        if self.stars.len() == 1 {
            return self.stars[0].at(x);
        }
        let each: Vec<PointData> = self.stars.iter().map(|s| s.at(x)).collect();
        let mut gamma = [0.0; 6];
        for c in 0..6 {
            gamma[c] = each.iter().map(|d| d.gamma[c]).sum::<f64>() - self.background[c];
        }
        // K_ij = γ_m(i Σ_A K^A_j)n γ_A^nm
        let mut k = [0.0; 6];
        for d in &each {
            let gi = inv3(&d.gamma);
            // M_i^m = K^A_in γ_A^nm (mixed), then K_ij += ½(γ_mi M_j^m + γ_mj M_i^m)
            let mut mix = [[0.0; 3]; 3];
            for i in 0..3 {
                for m in 0..3 {
                    mix[i][m] = (0..3).map(|nn| d.k[s6(i, nn)] * gi[s6(nn, m)]).sum();
                }
            }
            for (c, &(i, j)) in SYM.iter().enumerate() {
                let mut v = 0.0;
                for m in 0..3 {
                    v += 0.5 * (gamma[s6(m, i)] * mix[j][m] + gamma[s6(m, j)] * mix[i][m]);
                }
                k[c] += v;
            }
        }
        let mut fields = [0.0; CS_FIELDS];
        for d in &each {
            for f in 0..CS_FIELDS {
                fields[f] += d.fields[f];
            }
        }
        let alpha = det3(&gamma).powf(-1.0 / 6.0);
        PointData { gamma, k, alpha, beta: [0.0; 3], fields }
    }

    /// Set grid `g` (local coordinates centred on `origin`) from the data; its matter must be the complex scalar
    /// field.
    pub fn fill_grid(&self, g: &mut Z4cGrid, origin: [f64; 3]) {
        assert!(g.matter().is_some_and(|m| m.name() == "complex-scalar-field"), "boson-star data need a grid with the complex scalar field");
        g.fill_from_adm(|x| {
            let d = self.at([x[0] + origin[0], x[1] + origin[1], x[2] + origin[2]]);
            (d.gamma, d.k, d.alpha, d.beta)
        });
        let n = g.n();
        let st = g.raw().len() / (n * n * n);
        let pts: Vec<(usize, [f64; 3])> = (0..n * n * n)
            .map(|p| {
                let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
                (g.index(ix, iy, iz), g.point(ix, iy, iz))
            })
            .collect();
        use rayon::prelude::*;
        let vals: Vec<[f64; CS_FIELDS]> = pts.par_iter().map(|(_, x)| self.at([x[0] + origin[0], x[1] + origin[1], x[2] + origin[2]]).fields).collect();
        let raw = g.raw_mut();
        for ((b, _), v) in pts.iter().zip(&vals) {
            raw[b + Z4C_FIELDS..b + st].copy_from_slice(v);
        }
    }

    /// Set every box of `r` from the data.
    pub fn fill_tree(&self, r: &mut RefinedTree) {
        for node in r.levels.iter_mut().flatten() {
            let o = node.origin;
            self.fill_grid(&mut node.grid, o);
        }
    }
}

/// The `[initial_data] kind = "boson_star"` section of a run file.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct BosonStarSpec {
    pub potential: Potential,
    pub superposition: Superposition,
    pub stars: Vec<StarSpec>,
    /// Radial step of the equilibrium solve.
    pub dr: f64,
}

/// One `[[initial_data.star]]` of a boson-star run.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct StarSpec {
    pub central_amplitude: f64,
    pub position: [f64; 3],
    pub velocity: [f64; 3],
    pub phase: f64,
}

impl BosonStarSpec {
    /// Solve the equilibrium stars (once per distinct amplitude) and place them.
    pub fn data(&self) -> Result<BosonStarData, String> {
        let mut solved: Vec<(f64, Arc<BosonStar>)> = Vec::new();
        let mut stars = Vec::new();
        for s in &self.stars {
            let star = match solved.iter().find(|(a, _)| *a == s.central_amplitude) {
                Some((_, st)) => st.clone(),
                None => {
                    let st = Arc::new(BosonStar::solve(self.potential, s.central_amplitude, SolveOptions { dr: self.dr, ..Default::default() })?);
                    solved.push((s.central_amplitude, st.clone()));
                    st
                }
            };
            stars.push(PlacedStar { star, position: s.position, velocity: s.velocity, phase: s.phase });
        }
        BosonStarData::new(stars, self.superposition).map_err(Into::into)
    }
}

/// The checks of a run file's `[initial_data]` values, with `[initial_data] ` left out of the messages (the
/// registry's parser puts `[initial_data] boson_star: ` in front).
fn no_prefix(e: String) -> String {
    e.strip_prefix("[initial_data] ").map(String::from).unwrap_or(e)
}

impl BosonStarSpec {
    /// The `[initial_data]` table of `kind = "boson_star"` (without `kind`), its values checked: the registry's
    /// [`crate::run::registry::InitialDataEntry`] has checked the keys and their types.
    pub fn from_table(id: &toml::Table) -> Result<Self, String> {
        use crate::run::runfile::{check_keys, num, text, vec3};
        let sec = "initial_data";
        let potential = match text(id, sec, "potential", "mini").map_err(no_prefix)? {
            "mini" => Potential::Mini,
            "self-interacting" => Potential::SelfInteracting { lambda: num(id, sec, "lambda", None).map_err(no_prefix)? },
            "solitonic" => {
                let sigma0 = num(id, sec, "sigma0", None).map_err(no_prefix)?;
                if sigma0 <= 0.0 {
                    return Err(format!("sigma0 = {sigma0}: use a positive value"));
                }
                Potential::Solitonic { sigma0 }
            }
            p => return Err(format!("potential = \"{p}\": use \"mini\", \"self-interacting\" (with lambda) or \"solitonic\" (with sigma0)")),
        };
        if (id.contains_key("lambda") && !matches!(potential, Potential::SelfInteracting { .. })) || (id.contains_key("sigma0") && !matches!(potential, Potential::Solitonic { .. })) {
            return Err("lambda goes with potential = \"self-interacting\", sigma0 with \"solitonic\"".into());
        }
        let list = match id.get("star") {
            Some(toml::Value::Array(a)) if !a.is_empty() => a,
            _ => return Err("kind = \"boson_star\" needs at least one [[initial_data.star]]".into()),
        };
        let mut stars = Vec::new();
        for (i, v) in list.iter().enumerate() {
            let sec = format!("initial_data.star {}", i + 1);
            let t = v.as_table().ok_or(format!("[[{sec}]] must be a table"))?;
            check_keys(t, &sec, &["central_amplitude", "position", "velocity", "phase"])?;
            let st = StarSpec { central_amplitude: num(t, &sec, "central_amplitude", None)?, position: vec3(t, &sec, "position")?, velocity: vec3(t, &sec, "velocity")?, phase: num(t, &sec, "phase", Some(0.0))? };
            if !(st.central_amplitude > 0.0) {
                return Err(format!("[[{sec}]] central_amplitude must be positive"));
            }
            if st.velocity.iter().map(|v| v * v).sum::<f64>() >= 0.81 {
                return Err(format!("[[{sec}]] velocity {:?}: use a speed below 0.9", st.velocity));
            }
            stars.push(st);
        }
        crate::run::runfile::checks::bodies(list, "star")?;
        let superposition = match text(id, sec, "superposition", if stars.len() == 2 { "adjusted" } else { "plain" }).map_err(no_prefix)? {
            "plain" => Superposition::Plain,
            "adjusted" if stars.len() == 2 => Superposition::Adjusted,
            "adjusted" => return Err(format!("superposition = \"adjusted\" (Helfer et al. 2021) is for two stars, not {}", stars.len())),
            s => return Err(format!("superposition = \"{s}\": use \"plain\" or \"adjusted\"")),
        };
        let dr = num(id, sec, "dr", Some(1e-3)).map_err(no_prefix)?;
        if !(dr > 0.0 && dr <= 0.05) {
            return Err(format!("dr = {dr}: the radial step of the equilibrium solve, 0 < dr ≤ 0.05"));
        }
        Ok(BosonStarSpec { potential, superposition, stars, dr })
    }
}

/// `kind = "boson_star"` as initial data of the registry ([`crate::run::registry::builtin`]): every box carries the
/// complex scalar field; the stars are solved once when the boxes are filled.
impl crate::run::registry::InitialData for BosonStarSpec {
    fn describe(&self) -> String {
        format!(
            "{} boson star(s), {} potential, {} superposition",
            self.stars.len(),
            self.potential.name(),
            if self.stars.len() == 1 { "no" } else if self.superposition == Superposition::Adjusted { "adjusted (Helfer et al. 2021)" } else { "plain" }
        )
    }
    fn matter(&self) -> Option<Arc<dyn crate::spacetime::matter::Matter>> {
        Some(Arc::new(ComplexScalarField::new(self.potential)))
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        self.stars.iter().map(|s| s.position).collect()
    }
    /// |φ|²: the stars are tracked by its centroid.
    fn tracking_density(&self, matter: &[f64]) -> Option<f64> {
        Some(matter[0] * matter[0] + matter[1] * matter[1])
    }
    /// Not δ for the adjusted superposition of two stars.
    fn far_metric(&self) -> Option<[f64; 6]> {
        if self.stars.len() < 2 || self.superposition != Superposition::Adjusted {
            return None;
        }
        self.data().ok().map(|d| d.far_metric())
    }
    fn fill_tree(&self, r: &mut RefinedTree, _cx: &crate::run::registry::FillCx) -> crate::Result<()> {
        self.data()?.fill_tree(r);
        Ok(())
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}

#[cfg(test)]
mod tests;
