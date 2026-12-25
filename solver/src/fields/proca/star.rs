//! Proca stars: spherically symmetric equilibrium solutions of the Einstein–(complex)–Proca system for the field of
//! [`crate::fields::proca`], boosted and superposed as 3D initial data.
//!
//! **Equilibrium** (Brito, Cardoso, Herdeiro & Radu 2016, arXiv:1508.05395). Polar-areal coordinates,
//! ds² = −σ² N dt² + dr²/N + r² dΩ², N = 1 − 2m/r, and the field A = e^{−iωt} [f(r) dt + i g(r) dr], μ = 1. In
//! their scaling (4πG = 1, the potentials multiplied by √(4πG)) Proca's equations and the Einstein equations read
//!   d/dr [r² (f′ − ωg)/σ] = r² f/(σN),    ωg − f′ = σ² N g/ω,
//!   m′ = r² [(f′ − ωg)²/(2σ²) + ½ (g² N + f²/(N σ²))],    σ′/σ = r (g² + f²/(N² σ²)).
//! With P = r²(f′ − ωg)/σ = −r² σ N g/ω this is the first-order system f′ = g (ω − σ²N/ω), P′ = r² f/(σN),
//! g = −ωP/(r²σN), and m, σ as above. At the centre (their expansion) f = f₀ + f₀(1 − ω²/σ₀²) r²/6,
//! P = f₀ r³/(3σ₀), m = f₀² r³/(6σ₀²), σ = σ₀ + f₀² r²/(2σ₀). For given f₀ (σ₀ = 1) the frequency is found by
//! shooting: the fundamental star has f with one node and g without (Brito et al.). Below its frequency f turns
//! back up (before or after its node), above it g changes sign; bisection between the two. Where the two bracketing
//! solutions separate, the fields are continued by their asymptotic form (Brito et al.: f, g ∝ e^{−√(1 − ω²) r}/r,
//! with the local frequency ω/(σ√N)), and m, σ integrated on. Then σ → σ/σ_∞, ω → ω/σ_∞, f → f/σ_∞
//! (σ(∞) = 1). The central scalar potential |Φ_c| = f(0)/α(0) = f₀ is gauge invariant: it labels the stars
//! (Sanchis-Gual et al. 2017 tabulate it). Outputs: the ADM mass M, the Noether charge
//! Q = (4π/ω) ∫ r² σ N g² dr (Brito et al.; physical units), r₉₉, the compactness max m/r.
//!
//! The library's fields are in physical units (G = 1): f and g are the scaled ones divided by √(4π); so is the
//! central potential [`ProcaStar::phi_c`]. Masses in M_Pl²/μ, lengths in 1/μ, as for boson stars.
//!
//! **Isotropic coordinates**: R = s F r with F′ = F (X − 1)/r, X = N^{−1/2} (as [`crate::initial_data::boson_star`]),
//! ψ² = r/R, α = σ √N, A_R = g dr/dR. **Boost**: the rest-frame metric, 4-potential and their derivatives
//! Lorentz-transformed (as for boson stars, Helfer et al. 2021 sec. 2.4), then Φ = −n^a A_a, a_i = A_i,
//! E_i = F_ib n^b, b^i = [ijk] ∂_j A_k, Z = 0.
//!
//! **Superposition**: γ = Σ γ_A − (n − 1) δ, K_ij as for boson stars, the fields added; α = (det γ)^{-1/6}, β = 0.

#![allow(clippy::needless_range_loop)]

use super::{ProcaField, P_FIELDS};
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

/// A spherically symmetric fundamental Proca star (μ = 1).
#[derive(Debug, Clone)]
pub struct ProcaStar {
    /// Central scalar potential |Φ_c| = f(0)/α(0) (physical units, G = 1; Brito et al.'s f(0) is √(4π) times it).
    pub phi_c: f64,
    /// Frequency ω (lapse → 1 at infinity), in units of μ.
    pub omega: f64,
    /// ADM mass M (units M_Pl²/μ).
    pub mass: f64,
    /// Noether charge Q (units M_Pl²/μ², so that μQ compares with M).
    pub charge: f64,
    /// Areal radius holding 99 % of the mass.
    pub r99: f64,
    /// max m(r)/r.
    pub compactness: f64,
    /// Radius from which the fields are their asymptotic form.
    pub r_match: f64,
    /// Polar-areal profile on r_k = k dr, σ(∞) = 1, physical fields: [m, σ, f, g, f′, g′, ln F].
    pub dr: f64,
    pub areal: Vec<[f64; 7]>,
    /// Isotropic tables on R_k = k d_iso: [f, df/dR, A_R, dA_R/dR, α, dα/dR, ψ, dψ/dR].
    pub d_iso: f64,
    pub iso: Vec<[f64; 8]>,
    /// Decay rate of the fields beyond the tables.
    kappa: f64,
}

/// The scaled system (4πG = 1) on y = [m, σ, f, P, ln F] at r > 0, frequency w.
fn rhs(r: f64, y: &[f64; 5], w: f64) -> [f64; 5] {
    let (m, s, f, p) = (y[0], y[1], y[2], y[3]);
    let n = 1.0 - 2.0 * m / r;
    let g = -w * p / (r * r * s * n);
    let fp = g * (w - s * s * n / w);
    let pp = r * r * f / (s * n);
    let e = (fp - w * g) / s;
    let mp = r * r * (0.5 * e * e + 0.5 * (g * g * n + f * f / (n * s * s)));
    let sp = s * r * (g * g + f * f / (n * n * s * s));
    [mp, sp, fp, pp, (1.0 / n.sqrt() - 1.0) / r]
}

fn rk4(r: f64, y: &[f64; 5], h: f64, w: f64) -> [f64; 5] {
    let add = |y: &[f64; 5], k: &[f64; 5], c: f64| -> [f64; 5] { std::array::from_fn(|i| y[i] + c * k[i]) };
    let k1 = rhs(r, y, w);
    let k2 = rhs(r + 0.5 * h, &add(y, &k1, 0.5 * h), w);
    let k3 = rhs(r + 0.5 * h, &add(y, &k2, 0.5 * h), w);
    let k4 = rhs(r + h, &add(y, &k3, h), w);
    std::array::from_fn(|i| y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]))
}

/// The state at r = h from the expansion at the centre (σ₀ = 1, ln F(0) = 0).
fn start(f0: f64, w: f64, h: f64) -> [f64; 5] {
    let h2 = h * h;
    [f0 * f0 * h2 * h / 6.0, 1.0 + 0.5 * f0 * f0 * h2, f0 + f0 * (1.0 - w * w) * h2 / 6.0, f0 * h2 * h / 3.0, f0 * f0 * h2 / 12.0]
}

/// Integrate outward from the centre with frequency `w` (σ₀ = 1): +1 if ω is too low (f turns back up: grows past
/// f₀ before its node, or returns to zero after it), −1 if too high (P, i.e. g, changes sign); 0 undecided at r_max.
/// The profile up to the decision (index k at r = k dr).
fn shoot(f0: f64, w: f64, o: &SolveOptions) -> (i32, Vec<[f64; 5]>) {
    let mut prof = vec![[0.0, 1.0, f0, 0.0, 0.0]];
    let mut y = start(f0, w, o.dr);
    prof.push(y);
    let n = (o.r_max / o.dr) as usize;
    let mut crossed = false;
    for k in 1..n {
        let r = k as f64 * o.dr;
        let yn = rk4(r, &y, o.dr, w);
        let r1 = r + o.dr;
        let degenerate = !yn.iter().all(|v| v.is_finite()) || 1.0 - 2.0 * yn[0] / r1 < 1e-3 || yn[1] <= 0.0;
        if !crossed {
            if yn[3] < 0.0 {
                return (-1, prof);
            }
            if yn[2] < 0.0 {
                crossed = true;
            } else if degenerate || yn[2] > 1.5 * f0 {
                return (1, prof);
            }
        } else {
            if yn[2] > 0.0 {
                return (1, prof);
            }
            if yn[3] < 0.0 || degenerate || yn[2] < -1.5 * f0 {
                return (-1, prof);
            }
        }
        y = yn;
        prof.push(y);
    }
    (0, prof)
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

const SQRT_4PI: f64 = 3.5449077018110318;

/// Shooting has found a star only if the scalar potential falls below this part of its central value before the bracketing solutions separate.
const REACHED: f64 = 1e-3;
/// Largest relative violation of the virial relation.
const VIRIAL: f64 = 1e-4;

/// Bisection between a frequency that is too low and one that is too high: the frequency, the profile, and the index up to which it can be used.
fn bisect(f0: f64, mut lo: f64, mut hi: f64, o: &SolveOptions) -> (f64, Vec<[f64; 5]>, usize) {
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        match shoot(f0, mid, o).0 {
            1 => lo = mid,
            -1 => hi = mid,
            _ => {
                lo = mid;
                break;
            }
        }
    }
    let (_, plo) = shoot(f0, lo, o);
    let (_, phi_) = shoot(f0, hi, o);
    // where the bracketing solutions separate (P is nodeless): beyond it, the asymptotic form
    let len = plo.len().min(phi_.len());
    let mut km = len - 1;
    for k in 1..len {
        if (plo[k][3] - phi_[k][3]).abs() > 1e-6 * plo[k][3].abs() {
            km = k;
            break;
        }
    }
    (lo, plo, km.saturating_sub(km / 20).max(4))
}

impl ProcaStar {
    /// Solve for the fundamental star of central scalar potential `phi_c` (physical units).
    /// An error is a [`crate::Error::InitialData`].
    pub fn solve(phi_c: f64, o: SolveOptions) -> crate::Result<Self> {
        Self::solve_s(phi_c, o).map_err(crate::Error::initial_data)
    }

    fn solve_s(phi_c: f64, o: SolveOptions) -> Result<Self, String> {
        if !(phi_c > 0.0 && phi_c.is_finite()) {
            return Err(format!("Proca star: central potential {phi_c} must be positive"));
        }
        let f0 = phi_c * SQRT_4PI;
        // bracket: scan upward from a low frequency to a change of the classification
        let mut lo = 0.3;
        if shoot(f0, lo, &o).0 != 1 {
            return Err(format!("Proca star: Φ_c = {phi_c}: no frequency bracket (low end)"));
        }
        let mut hi = lo;
        // steps of 1 % (the frequency in the gauge σ₀ = 1 is ω σ_∞/σ₀, large for compact stars)
        while hi < 1e3 {
            hi *= 1.01;
            if shoot(f0, hi, &o).0 == 1 {
                lo = hi;
                continue;
            }
            // The classification can also change where there is no star: far below its frequency the metric of a shooting solution can degenerate, which
            // reads as "too high". The solutions then separate where the field is still large, and the scan goes on.
            let (w, profile, km) = bisect(f0, lo, hi, &o);
            if profile[km][2].abs() < REACHED * f0 {
                let star = Self::from_inner(phi_c, o, w, profile, km)?;
                return star.checked();
            }
        }
        Err(format!("Proca star: Φ_c = {phi_c}: no star was found. Try a smaller dr or another central potential"))
    }

    /// The star, if it has the ground state's nodes (one of f, none of g) and fulfils the virial relation of Brito et al. 2016,
    /// ∫ r² σ [g² − f² (4N − 1)/(σ² N²) − (ωg − f′)²/σ²] dr = 0, which the shooting does not use.
    fn checked(self) -> Result<Self, String> {
        let virial = self.virial();
        let nodes = |c: usize| self.areal[1..].windows(2).filter(|w| w[0][c] * w[1][c] < 0.0).count();
        if !(virial < VIRIAL) || nodes(2) != 1 || nodes(3) != 0 {
            return Err(format!(
                "Proca star: Φ_c = {}: no star was found: the solution violates the virial relation by {virial:.1e} (allowed: {VIRIAL:.0e}), with {} nodes of the scalar and {} of the vector potential (a star has 1 and 0). \
                 Try a smaller dr or another central potential",
                self.phi_c,
                nodes(2),
                nodes(3)
            ));
        }
        Ok(self)
    }

    /// Violation of the virial relation, relative to the sum of its terms' magnitudes.
    fn virial(&self) -> f64 {
        let (mut sum, mut scale) = (0.0, 0.0);
        for (k, row) in self.areal.iter().enumerate().skip(1) {
            let r = k as f64 * self.dr;
            let [m, s, f, g, fp, _, _] = *row;
            let n = 1.0 - 2.0 * m / r;
            let a = g * g - f * f * (4.0 * n - 1.0) / (s * s * n * n);
            let b = (self.omega * g - fp) * (self.omega * g - fp) / (s * s);
            let simpson = if k % 2 == 1 { 4.0 } else { 2.0 };
            sum += simpson * r * r * s * (a - b);
            scale += simpson * r * r * s * (a.abs() + b);
        }
        (sum / scale).abs()
    }

    /// The star from its frequency and profile (σ(0) = 1) up to index `km`: the exponential tail, the outputs and the isotropic tables.
    fn from_inner(phi_c: f64, o: SolveOptions, w: f64, plo: Vec<[f64; 5]>, km: usize) -> Result<Self, String> {
        let r_m = km as f64 * o.dr;
        let ym = plo[km];
        let nm = 1.0 - 2.0 * ym[0] / r_m;
        let wloc2 = w * w / (ym[1] * ym[1] * nm);
        if wloc2 >= 1.0 {
            return Err(format!("Proca star: local frequency² {wloc2} ≥ 1 at the matching radius: no bound state"));
        }
        let kappa = (1.0 - wloc2).sqrt();
        let f_m = ym[2];
        let g_m = -w * ym[3] / (r_m * r_m * ym[1] * nm);
        let tail = |r: f64| -> f64 { r_m / r * (-kappa * (r - r_m)).exp() };
        // scaled profile: [m, σ, f, g, ln F] up to r_m, then the tail
        let mut prof: Vec<[f64; 5]> = Vec::with_capacity(km + 1);
        for (k, y) in plo[..=km].iter().enumerate() {
            let r = k as f64 * o.dr;
            let g = if k == 0 { 0.0 } else { -w * y[3] / (r * r * y[1] * (1.0 - 2.0 * y[0] / r)) };
            prof.push([y[0], y[1], y[2], g, y[4]]);
        }
        let r_out = r_m + (40.0 / kappa).max(2.0 * r_m).min(o.r_max);
        let n_out = ((r_out - r_m) / o.dr).ceil() as usize;
        let mut y = [ym[0], ym[1], ym[4]];
        // m, σ, ln F with the fields given
        let fm = |r: f64, y: &[f64; 3]| -> [f64; 3] {
            let t = tail(r);
            let (f, g) = (f_m * t, g_m * t);
            let fp = -f * (1.0 / r + kappa);
            let n = 1.0 - 2.0 * y[0] / r;
            let e = (fp - w * g) / y[1];
            [r * r * (0.5 * e * e + 0.5 * (g * g * n + f * f / (n * y[1] * y[1]))), y[1] * r * (g * g + f * f / (n * n * y[1] * y[1])), (1.0 / n.sqrt() - 1.0) / r]
        };
        for k in 0..n_out {
            let r = r_m + k as f64 * o.dr;
            let add = |y: &[f64; 3], k: &[f64; 3], c: f64| -> [f64; 3] { std::array::from_fn(|i| y[i] + c * k[i]) };
            let k1 = fm(r, &y);
            let k2 = fm(r + 0.5 * o.dr, &add(&y, &k1, 0.5 * o.dr));
            let k3 = fm(r + 0.5 * o.dr, &add(&y, &k2, 0.5 * o.dr));
            let k4 = fm(r + o.dr, &add(&y, &k3, o.dr));
            y = std::array::from_fn(|i| y[i] + o.dr / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
            let t = tail(r + o.dr);
            prof.push([y[0], y[1], f_m * t, g_m * t, y[2]]);
        }
        let last = prof.len() - 1;
        let r_end = last as f64 * o.dr;
        let mass = prof[last][0];
        let s_inf = prof[last][1];
        let omega = w / s_inf;
        // Noether charge (Simpson, scaled fields: Q = (1/w) ∫ r² σ N g² dr in the shooting gauge = physical Q)
        let integrand = |k: usize| {
            let r = k as f64 * o.dr;
            let p = &prof[k];
            if r == 0.0 {
                return 0.0;
            }
            r * r * p[1] * (1.0 - 2.0 * p[0] / r) * p[3] * p[3] / w
        };
        let mut charge = 0.0;
        let ne = if last.is_multiple_of(2) { last } else { last - 1 };
        for k in (0..ne).step_by(2) {
            charge += o.dr / 3.0 * (integrand(k) + 4.0 * integrand(k + 1) + integrand(k + 2));
        }
        let mut r99 = r_end;
        for k in 1..=last {
            if prof[k][0] >= 0.99 * mass {
                let (m0, m1) = (prof[k - 1][0], prof[k][0]);
                r99 = (k as f64 - 1.0 + (0.99 * mass - m0) / (m1 - m0)) * o.dr;
                break;
            }
        }
        let compactness = (1..=last).map(|k| prof[k][0] / (k as f64 * o.dr)).fold(0.0f64, f64::max);
        // normalised gauge, physical fields, with f′ and g′: [m, σ, f, g, f′, g′, ln F]
        let areal: Vec<[f64; 7]> = (0..=last)
            .map(|k| {
                let r = k as f64 * o.dr;
                let p = &prof[k];
                let (m, s, f, g) = (p[0], p[1] / s_inf, p[2] / s_inf / SQRT_4PI, p[3] / SQRT_4PI);
                let (fp, gp) = if k == 0 {
                    // g = g₁ r with g₁ = −f₀ ω/(3σ₀²) (all in the normalised gauge)
                    (0.0, -f * omega / (3.0 * s * s))
                } else if k > km {
                    (-f * (1.0 / r + kappa), -g * (1.0 / r + kappa))
                } else {
                    let n = 1.0 - 2.0 * m / r;
                    let fp = g * (omega - s * s * n / omega);
                    // physical units: m′ and σ′ carry 4π
                    let e = (fp - omega * g) / s;
                    let mp = 4.0 * PI * r * r * (0.5 * e * e + 0.5 * (g * g * n + f * f / (n * s * s)));
                    let sp = 4.0 * PI * s * r * (g * g + f * f / (n * n * s * s));
                    let np = -2.0 * mp / r + 2.0 * m / (r * r);
                    (fp, -omega * f / (s * s * n * n) - g * (2.0 / r + sp / s + np / n))
                };
                [m, s, f, g, fp, gp, p[4]]
            })
            .collect();
        // isotropic radius R = s F r, s from Schwarzschild at r_end
        let rr = |k: usize| -> f64 { k as f64 * o.dr * areal[k][6].exp() };
        let r_ob = 0.5 * (r_end - mass) * (1.0 + (1.0 - mass * mass / ((r_end - mass) * (r_end - mass))).sqrt());
        let sc = r_ob / rr(last);
        let d_iso = o.dr * sc * areal[0][6].exp();
        let n_iso = (sc * rr(last) / d_iso).floor() as usize;
        let mut iso = Vec::with_capacity(n_iso + 1);
        let mut k = 0usize;
        let col = |kk: usize, c: usize| areal[kk][c];
        let parity = [false, true, true, false, false, true, true];
        let at = |r: f64, c: usize| lagrange(r, o.dr, last + 1, parity[c], |kk| col(kk, c));
        for i in 0..=n_iso {
            let big_r = i as f64 * d_iso;
            while k + 1 < last && sc * rr(k + 1) < big_r {
                k += 1;
            }
            let (r0, r1) = (k as f64 * o.dr, (k + 1) as f64 * o.dr);
            let (q0, q1) = (sc * rr(k), sc * rr(k + 1));
            let mut r = if q1 > q0 { r0 + (big_r - q0) / (q1 - q0) * (r1 - r0) } else { r0 };
            let rof = |r: f64| sc * r * at(r, 6).exp();
            for _ in 0..3 {
                let e = 1e-6 * o.dr;
                let d = (rof(r + e) - rof(r - e)) / (2.0 * e);
                r -= (rof(r) - big_r) / d;
            }
            let (m, s, f, g, fp, gp, lnf) = (at(r, 0), at(r, 1), at(r, 2), at(r, 3), at(r, 4), at(r, 5), at(r, 6));
            let ff = lnf.exp();
            let (n, x) = if r > 0.0 { (1.0 - 2.0 * m / r, 1.0 / (1.0 - 2.0 * m / r).sqrt()) } else { (1.0, 1.0) };
            let dr_dbig = 1.0 / (sc * ff * x);
            let alpha = s * n.sqrt();
            let (dalpha_dr, a_r, da_r) = if r > 0.0 {
                let e = (fp - omega * g) / s;
                let mp = 4.0 * PI * r * r * (0.5 * e * e + 0.5 * (g * g * n + f * f / (n * s * s)));
                let sp = 4.0 * PI * s * r * (g * g + f * f / (n * n * s * s));
                let np = -2.0 * mp / r + 2.0 * m / (r * r);
                let xp = x * x * x * (mp / r - m / (r * r));
                (sp * n.sqrt() + s * np / (2.0 * n.sqrt()), g * dr_dbig, dr_dbig * dr_dbig * (gp - g * (x - 1.0) / r - g * xp / x))
            } else {
                (0.0, 0.0, gp * dr_dbig * dr_dbig)
            };
            let psi = if big_r > 0.0 { (r / big_r).sqrt() } else { 1.0 / (sc * ff).sqrt() };
            let dpsi = if big_r > 0.0 { -0.5 * (x - 1.0) / x * psi / big_r } else { 0.0 };
            iso.push([f, fp * dr_dbig, a_r, da_r, alpha, dalpha_dr * dr_dbig, psi, dpsi]);
        }
        Ok(Self { phi_c, omega, mass, charge, r99, compactness, r_match: r_m, dr: o.dr, areal, d_iso, iso, kappa })
    }

    /// The fundamental star of frequency `omega` on the branch that starts at the Newtonian limit (ω → 1): the first
    /// star with this frequency as the central potential grows from zero (ω falls monotonically along it to its
    /// minimum, past the maximum mass).
    /// An error is a [`crate::Error::InitialData`].
    pub fn with_frequency(omega: f64, o: SolveOptions) -> crate::Result<Self> {
        Self::with_frequency_s(omega, o).map_err(crate::Error::initial_data)
    }

    fn with_frequency_s(omega: f64, o: SolveOptions) -> Result<Self, String> {
        if !(omega > 0.0 && omega < 1.0) {
            return Err(format!("Proca star: frequency {omega} must lie in (0, 1)"));
        }
        let mut lo = 1e-3;
        let s_lo = Self::solve(lo, o)?;
        if s_lo.omega < omega {
            return Err(format!("Proca star: frequency {omega} is above that of Φ_c = {lo} ({})", s_lo.omega));
        }
        let mut hi = lo;
        loop {
            hi *= 1.25;
            if hi > 5.0 {
                return Err(format!("Proca star: no star of frequency {omega} on the first branch (its smallest frequency is about 0.814)"));
            }
            let s = Self::solve(hi, o)?;
            if s.omega < omega {
                break;
            }
            lo = hi;
        }
        let mut best = None;
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            let s = Self::solve(mid, o)?;
            if s.omega > omega {
                lo = mid;
            } else {
                hi = mid;
            }
            let done = (s.omega - omega).abs() < 1e-12 || hi - lo < 1e-14 * hi;
            best = Some(s);
            if done {
                break;
            }
        }
        match best {
            Some(s) if (s.omega - omega).abs() < 1e-9 => Ok(s),
            _ => Err(format!("Proca star: no star of frequency {omega} on the first branch (its smallest frequency is about 0.814)")),
        }
    }

    /// Isotropic profile at radius R: [f, df/dR, A_R, dA_R/dR, α, dα/dR, ψ, dψ/dR]; Schwarzschild (and the fields'
    /// exponential tails) beyond the tables.
    pub fn isotropic(&self, big_r: f64) -> [f64; 8] {
        let len = self.iso.len();
        let r_end = (len - 1) as f64 * self.d_iso;
        if big_r >= r_end - 2.0 * self.d_iso {
            let m = self.mass;
            let q = 1.0 + 0.5 * m / big_r;
            let p = 1.0 - 0.5 * m / big_r;
            let r3 = (len - 3) as f64 * self.d_iso;
            let t = r3 / big_r * (-self.kappa * (big_r - r3)).exp();
            let (f, ar) = (self.iso[len - 3][0] * t, self.iso[len - 3][2] * t);
            let dq = -0.5 * m / (big_r * big_r);
            let k = 1.0 / big_r + self.kappa;
            return [f, -f * k, ar, -ar * k, p / q, (-dq * q - p * dq) / (q * q), q, dq];
        }
        let even = [true, false, false, true, true, false, true, false];
        std::array::from_fn(|c| lagrange(big_r, self.d_iso, len, even[c], |k| self.iso[k][c]))
    }
}

/// One star of a configuration: an equilibrium solution placed at `position`, moving with `velocity`, with the phase
/// A = e^{−i(ωt + phase)} (f dt + i g dr).
#[derive(Debug, Clone)]
pub struct PlacedStar {
    pub star: Arc<ProcaStar>,
    pub position: [f64; 3],
    pub velocity: [f64; 3],
    pub phase: f64,
}

/// ADM data and field at a point: γ_ij, K_ij, α, β^i and the 22 Proca fields (in the order of
/// [`super::FIELD_NAMES`]).
#[derive(Debug, Clone, Copy)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct PointData {
    pub gamma: [f64; 6],
    pub k: [f64; 6],
    pub alpha: f64,
    pub beta: [f64; 3],
    pub fields: [f64; P_FIELDS],
}

const SYM: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
fn s6(i: usize, j: usize) -> usize {
    [[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j]
}
fn inv3(g: &[f64; 6]) -> [f64; 6] {
    super::pinv(g).0
}

impl PlacedStar {
    /// The star's data at the point `x` of the slice t̃ = 0 (global coordinates).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn at(&self, x: [f64; 3]) -> PointData {
        let xt = [x[0] - self.position[0], x[1] - self.position[1], x[2] - self.position[2]];
        let u = self.velocity;
        let u2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];
        // Λ^μ_ã = ∂x^μ/∂x̃^a (rest from boosted)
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
        let t = lam[0][1] * xt[0] + lam[0][2] * xt[1] + lam[0][3] * xt[2];
        let xr: [f64; 3] = std::array::from_fn(|i| lam[i + 1][1] * xt[0] + lam[i + 1][2] * xt[1] + lam[i + 1][3] * xt[2]);
        let rr = (xr[0] * xr[0] + xr[1] * xr[1] + xr[2] * xr[2]).sqrt();
        let [f, df, ar, dar, al, dal, psi, dpsi] = self.star.isotropic(rr);
        let nh: [f64; 3] = if rr > 0.0 { std::array::from_fn(|i| xr[i] / rr) } else { [0.0; 3] };
        // rest-frame metric and its derivatives
        let psi4 = psi * psi * psi * psi;
        let mut g = [[0.0; 4]; 4];
        g[0][0] = -al * al;
        for i in 1..4 {
            g[i][i] = psi4;
        }
        let mut dg = [[[0.0; 4]; 4]; 4];
        for l in 1..4 {
            dg[l][0][0] = -2.0 * al * dal * nh[l - 1];
            for i in 1..4 {
                dg[l][i][i] = 4.0 * psi * psi * psi * dpsi * nh[l - 1];
            }
        }
        // rest-frame 4-potential A[c][μ] and ∂_λ A_μ = dA[c][λ][μ], c = re, im
        let w = self.star.omega;
        let th = w * t + self.phase;
        let (cs, sn) = (th.cos(), th.sin());
        // ∂_j (A_R n_i) = D_ij
        let mut dij = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                dij[i][j] = if rr > 0.0 { dar * nh[i] * nh[j] + ar / rr * (if i == j { 1.0 } else { 0.0 } - nh[i] * nh[j]) } else if i == j { dar } else { 0.0 };
            }
        }
        let mut a = [[0.0; 4]; 2];
        let mut da = [[[0.0; 4]; 4]; 2];
        // re: A_t = f cos θ, A_i = A_R n_i sin θ; im: A_t = −f sin θ, A_i = A_R n_i cos θ
        let (ct, st) = ([cs, -sn], [sn, cs]);
        let (dct, dst) = ([-w * sn, -w * cs], [w * cs, -w * sn]);
        for c in 0..2 {
            a[c][0] = f * ct[c];
            da[c][0][0] = f * dct[c];
            for i in 0..3 {
                a[c][i + 1] = ar * nh[i] * st[c];
                da[c][0][i + 1] = ar * nh[i] * dst[c];
                da[c][i + 1][0] = df * nh[i] * ct[c];
                for j in 0..3 {
                    da[c][j + 1][i + 1] = dij[i][j] * st[c];
                }
            }
        }
        // boosted: G_ab = Λ^μ_a Λ^ν_b g_μν, ∂_c G_ab = Λ^λ_c Λ^μ_a Λ^ν_b ∂_λ g_μν
        let mut gb = [[0.0; 4]; 4];
        let mut dgb = [[[0.0; 4]; 4]; 4];
        let mut t1 = [[[0.0; 4]; 4]; 4];
        for cc in 0..4 {
            for m in 0..4 {
                for n in 0..4 {
                    t1[cc][m][n] = (0..4).map(|l| lam[l][cc] * dg[l][m][n]).sum();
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
                    let mut wv = 0.0;
                    for m in 0..4 {
                        for n in 0..4 {
                            wv += lam[m][aa] * lam[n][bb] * t1[cc][m][n];
                        }
                    }
                    dgb[cc][aa][bb] = wv;
                }
            }
        }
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
            let mut dk = dgb[k + 1][0][l + 1];
            let mut dl = dgb[l + 1][0][k + 1];
            for m in 0..3 {
                dk -= beta[m] * dgb[k + 1][l + 1][m + 1];
                dl -= beta[m] * dgb[l + 1][k + 1][m + 1];
            }
            -(v - dk - dl) / (2.0 * alpha)
        });
        let mut fields = [0.0; P_FIELDS];
        for c in 0..2 {
            let ab: [f64; 4] = std::array::from_fn(|aa| (0..4).map(|m| lam[m][aa] * a[c][m]).sum());
            let mut dab = [[0.0; 4]; 4];
            for cc in 0..4 {
                for aa in 0..4 {
                    let mut v = 0.0;
                    for l in 0..4 {
                        for m in 0..4 {
                            v += lam[l][cc] * lam[m][aa] * da[c][l][m];
                        }
                    }
                    dab[cc][aa] = v;
                }
            }
            let wf = |m: usize, n: usize| dab[m][n] - dab[n][m];
            fields[super::P_PHI + c] = -(ab[0] - (0..3).map(|i| beta[i] * ab[i + 1]).sum::<f64>()) / alpha;
            let el: [f64; 3] = std::array::from_fn(|i| (wf(i + 1, 0) - (0..3).map(|j| beta[j] * wf(i + 1, j + 1)).sum::<f64>()) / alpha);
            for i in 0..3 {
                fields[super::P_A + 3 * c + i] = ab[i + 1];
                fields[super::P_E + 3 * c + i] = (0..3).map(|j| gi[s6(i, j)] * el[j]).sum();
            }
            fields[super::P_B + 3 * c] = dab[2][3] - dab[3][2];
            fields[super::P_B + 3 * c + 1] = dab[3][1] - dab[1][3];
            fields[super::P_B + 3 * c + 2] = dab[1][2] - dab[2][1];
        }
        PointData { gamma, k: kk, alpha, beta, fields }
    }
}

/// A configuration of Proca stars: initial data at any point.
#[derive(Debug, Clone)]
pub struct ProcaStarData {
    pub stars: Vec<PlacedStar>,
}

impl ProcaStarData {
    pub fn new(stars: Vec<PlacedStar>) -> crate::Result<Self> {
        Self::new_s(stars).map_err(crate::Error::initial_data)
    }

    fn new_s(stars: Vec<PlacedStar>) -> Result<Self, String> {
        if stars.is_empty() {
            return Err("Proca stars: at least one star".into());
        }
        Ok(Self { stars })
    }

    /// The data at a point (global coordinates).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn at(&self, x: [f64; 3]) -> PointData {
        if self.stars.len() == 1 {
            return self.stars[0].at(x);
        }
        let each: Vec<PointData> = self.stars.iter().map(|s| s.at(x)).collect();
        let nb = each.len() as f64 - 1.0;
        let mut gamma = [0.0; 6];
        for c in 0..6 {
            gamma[c] = each.iter().map(|d| d.gamma[c]).sum::<f64>() - if matches!(c, 0 | 3 | 5) { nb } else { 0.0 };
        }
        let mut k = [0.0; 6];
        for d in &each {
            let gi = inv3(&d.gamma);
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
        let mut fields = [0.0; P_FIELDS];
        for d in &each {
            for f in 0..P_FIELDS {
                fields[f] += d.fields[f];
            }
        }
        let [xx, xy, xz, yy, yz, zz] = gamma;
        let det = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
        PointData { gamma, k, alpha: det.powf(-1.0 / 6.0), beta: [0.0; 3], fields }
    }

    /// Set grid `g` (local coordinates centred on `origin`) from the data; its matter must be the Proca field.
    pub fn fill_grid(&self, g: &mut Z4cGrid, origin: [f64; 3]) {
        assert!(g.matter().is_some_and(|m| m.name() == "proca-field"), "Proca-star data need a grid with the Proca field");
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
        let vals: Vec<[f64; P_FIELDS]> = pts.par_iter().map(|(_, x)| self.at([x[0] + origin[0], x[1] + origin[1], x[2] + origin[2]]).fields).collect();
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

/// How a star of a run file is chosen.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub enum StarChoice {
    /// By its central scalar potential |Φ_c| (physical units).
    CentralPotential(f64),
    /// By its frequency, on the branch from the Newtonian limit ([`ProcaStar::with_frequency`]).
    Frequency(f64),
}

/// One `[[initial_data.star]]` of a Proca-star run.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct StarSpec {
    pub choice: StarChoice,
    pub position: [f64; 3],
    pub velocity: [f64; 3],
    pub phase: f64,
}

/// The `[initial_data] kind = "proca_star"` section of a run file.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct ProcaStarSpec {
    pub stars: Vec<StarSpec>,
    /// Gauss-constraint damping κ of the evolution.
    pub kappa: f64,
    /// Radial step of the equilibrium solve.
    pub dr: f64,
}

impl ProcaStarSpec {
    /// Solve the equilibrium stars (once per distinct choice) and place them.
    pub fn data(&self) -> Result<ProcaStarData, String> {
        let mut solved: Vec<(StarChoice, Arc<ProcaStar>)> = Vec::new();
        let mut stars = Vec::new();
        let o = SolveOptions { dr: self.dr, ..Default::default() };
        for s in &self.stars {
            let star = match solved.iter().find(|(c, _)| *c == s.choice) {
                Some((_, st)) => st.clone(),
                None => {
                    let st = Arc::new(match s.choice {
                        StarChoice::CentralPotential(p) => ProcaStar::solve(p, o)?,
                        StarChoice::Frequency(w) => ProcaStar::with_frequency(w, o)?,
                    });
                    solved.push((s.choice, st.clone()));
                    st
                }
            };
            stars.push(PlacedStar { star, position: s.position, velocity: s.velocity, phase: s.phase });
        }
        ProcaStarData::new(stars).map_err(Into::into)
    }
}

/// See [`crate::initial_data::boson_star`]'s: `[initial_data] ` left out of the messages.
fn no_prefix(e: String) -> String {
    e.strip_prefix("[initial_data] ").map(String::from).unwrap_or(e)
}

impl ProcaStarSpec {
    /// The `[initial_data]` table of `kind = "proca_star"` (without `kind`), its values checked: the registry's
    /// [`crate::run::registry::InitialDataEntry`] has checked the keys and their types.
    pub fn from_table(id: &toml::Table) -> Result<Self, String> {
        use crate::run::runfile::{check_keys, num, vec3};
        let list = match id.get("star") {
            Some(toml::Value::Array(a)) if !a.is_empty() => a,
            _ => return Err("kind = \"proca_star\" needs at least one [[initial_data.star]]".into()),
        };
        let mut stars = Vec::new();
        for (i, v) in list.iter().enumerate() {
            let sec = format!("initial_data.star {}", i + 1);
            let t = v.as_table().ok_or(format!("[[{sec}]] must be a table"))?;
            check_keys(t, &sec, &["central_potential", "frequency", "position", "velocity", "phase"])?;
            let choice = match (t.contains_key("central_potential"), t.contains_key("frequency")) {
                (true, false) => {
                    let p = num(t, &sec, "central_potential", None)?;
                    if !(p > 0.0) {
                        return Err(format!("[[{sec}]] central_potential must be positive"));
                    }
                    StarChoice::CentralPotential(p)
                }
                (false, true) => {
                    let w = num(t, &sec, "frequency", None)?;
                    if !(w > 0.8 && w < 1.0) {
                        return Err(format!("[[{sec}]] frequency = {w}: fundamental Proca stars have 0.81 < ω < 1 (Brito et al. 2016); use 0.814 to 0.983"));
                    }
                    StarChoice::Frequency(w)
                }
                _ => return Err(format!("[[{sec}]] give one of central_potential and frequency")),
            };
            let st = StarSpec { choice, position: vec3(t, &sec, "position")?, velocity: vec3(t, &sec, "velocity")?, phase: num(t, &sec, "phase", Some(0.0))? };
            if st.velocity.iter().map(|v| v * v).sum::<f64>() >= 0.81 {
                return Err(format!("[[{sec}]] velocity {:?}: use a speed below 0.9", st.velocity));
            }
            stars.push(st);
        }
        crate::run::runfile::checks::bodies(list, "star")?;
        let kappa = num(id, "initial_data", "kappa", Some(1.0)).map_err(no_prefix)?;
        if !(kappa >= 0.0) {
            return Err(format!("kappa = {kappa}: the damping rate of the Gauss constraint, κ ≥ 0"));
        }
        let dr = num(id, "initial_data", "dr", Some(1e-3)).map_err(no_prefix)?;
        if !(dr > 0.0 && dr <= 0.05) {
            return Err(format!("dr = {dr}: the radial step of the equilibrium solve, 0 < dr ≤ 0.05"));
        }
        Ok(ProcaStarSpec { stars, kappa, dr })
    }
}

/// `kind = "proca_star"` as initial data of the registry ([`crate::run::registry::builtin`]): every box carries the Proca
/// field (μ = 1, damping κ); the stars are solved once when the boxes are filled.
impl crate::run::registry::InitialData for ProcaStarSpec {
    fn describe(&self) -> String {
        format!("{} Proca star(s) (plain superposition), Gauss-constraint damping κ = {}", self.stars.len(), self.kappa)
    }
    fn matter(&self) -> Option<Arc<dyn crate::spacetime::matter::Matter>> {
        Some(Arc::new(ProcaField::new(1.0, self.kappa)))
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        self.stars.iter().map(|s| s.position).collect()
    }
    fn fill_tree(&self, r: &mut RefinedTree, _cx: &crate::run::registry::FillCx) -> crate::Result<()> {
        self.data()?.fill_tree(r);
        Ok(())
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}
