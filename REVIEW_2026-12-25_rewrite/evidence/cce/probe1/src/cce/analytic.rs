//! Analytic spacetimes with known waveforms at null infinity, as worldtube data for the tests of the characteristic
//! evolution (the test set of Barkett et al. 2019, arXiv:1910.09677, Sec. VI, and Moxon et al. 2021,
//! arXiv:2110.08635, Sec. V):
//!
//! - [`schwarzschild`]: Schwarzschild in Kerr–Schild coordinates, optionally seen from a frame rotating with angular
//!   velocity Ω about z (SpECTRE's "rotating Schwarzschild" test): no radiation, but nontrivial U and the angular
//!   gauge transformation at null infinity; strain, news and Ψ₄ must vanish.
//! - [`kerr`]: Kerr in Kerr–Schild coordinates: stationary, so no news and a constant strain.
//! - [`teukolsky_outgoing`]: the outgoing even-parity ℓ = 2, m = 0 Teukolsky wave (Teukolsky 1982, Phys. Rev. D 26,
//!   745; Barkett et al. eqs. 142–144) with F(u) = A e^{−u²/τ²}; at null infinity h = r(h₊ − i h×) =
//!   ¾ sin²θ F⁽⁴⁾(u).
//! - [`linearized_bondi_sachs`]: the linearized Bondi–Sachs solution of Barkett et al. Sec. VI A (eqs. 136–140; after
//!   Bishop 2005, gr-qc/0412006, and Reisswig et al. 2007) with ℓ = 2, 3 modes, in the asymptotically flat form of
//!   the SpECTRE test (B_ℓ = 0, C_2b = 3C_2a/ν², C_3b = −3iC_3a/ν³); h = conj(lim r J).
//!
//! Each returns the 3+1 metric (γ_ij, α, β^i) as a function of (t, x) for [`super::worldtube::AnalyticWorldtube`].

use super::complex::{C64, I};
use super::swsh::swsh;
use super::worldtube::AdmFn;
use numerical_relativity::spacetime::z4c::{inverse, sym6};

/// The 3+1 split of a 4-metric g_μν (t, x, y, z).
pub fn adm_from_4metric(g: &[[f64; 4]; 4]) -> ([f64; 6], f64, [f64; 3]) {
    let gamma: [f64; 6] = [g[1][1], g[1][2], g[1][3], g[2][2], g[2][3], g[3][3]];
    let gi = inverse(&gamma);
    let beta_low = [g[0][1], g[0][2], g[0][3]];
    let beta: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| gi[sym6(i, j)] * beta_low[j]).sum());
    let bb: f64 = (0..3).map(|i| beta[i] * beta_low[i]).sum();
    let alpha = (bb - g[0][0]).sqrt();
    (gamma, alpha, beta)
}

/// Schwarzschild of mass `m` in Kerr–Schild coordinates, seen from coordinates rotating with angular velocity
/// `omega` about z (x = R_z(Ωt) X).
pub fn schwarzschild(m: f64, omega: f64) -> Box<AdmFn> {
    Box::new(move |t, x| {
        // the inertial position X = R_z(−Ωt) x and dX/dt
        let (c, s) = ((omega * t).cos(), (omega * t).sin());
        let xx = [c * x[0] + s * x[1], -s * x[0] + c * x[1], x[2]];
        let dxdt = [omega * (-s * x[0] + c * x[1]), omega * (-c * x[0] - s * x[1]), 0.0];
        let rot = [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]; // ∂X^i/∂x^j
        let r = (xx[0] * xx[0] + xx[1] * xx[1] + xx[2] * xx[2]).sqrt();
        let n = [xx[0] / r, xx[1] / r, xx[2] / r];
        let hh = 2.0 * m / r;
        // Kerr–Schild g = η + H l l, l = (1, n)
        let l4 = [1.0, n[0], n[1], n[2]];
        let mut g = [[0.0; 4]; 4];
        for a in 0..4 {
            for b in 0..4 {
                let eta = if a == b { if a == 0 { -1.0 } else { 1.0 } } else { 0.0 };
                g[a][b] = eta + hh * l4[a] * l4[b];
            }
        }
        // Λ^α_μ = ∂X^α/∂x^μ
        let mut lam = [[0.0; 4]; 4];
        lam[0][0] = 1.0;
        for i in 0..3 {
            lam[i + 1][0] = dxdt[i];
            for j in 0..3 {
                lam[i + 1][j + 1] = rot[i][j];
            }
        }
        let mut gp = [[0.0; 4]; 4];
        for mu in 0..4 {
            for nu in 0..4 {
                let mut v = 0.0;
                for a in 0..4 {
                    for b in 0..4 {
                        v += lam[a][mu] * lam[b][nu] * g[a][b];
                    }
                }
                gp[mu][nu] = v;
            }
        }
        adm_from_4metric(&gp)
    })
}

/// Kerr of mass `m` and spin `a` (along z) in Kerr–Schild coordinates: g = η + 2H l l with H = m r³/(r⁴ + a²z²),
/// l = (1, (rx + ay)/(r² + a²), (ry − ax)/(r² + a²), z/r) and r the Boyer–Lindquist radius
/// (r² = ½(ρ² − a²) + √(¼(ρ² − a²)² + a²z²)). Stationary, so there is no news and h at null infinity is constant
/// (SpECTRE's analytic `KerrSchild` worldtube).
pub fn kerr(m: f64, a: f64) -> Box<AdmFn> {
    Box::new(move |_t, x| {
        let rho2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        let b = 0.5 * (rho2 - a * a);
        let r2 = b + (b * b + a * a * x[2] * x[2]).sqrt();
        let r = r2.sqrt();
        let hh = m * r * r2 / (r2 * r2 + a * a * x[2] * x[2]);
        let l4 = [1.0, (r * x[0] + a * x[1]) / (r2 + a * a), (r * x[1] - a * x[0]) / (r2 + a * a), x[2] / r];
        let mut g = [[0.0; 4]; 4];
        for i in 0..4 {
            for j in 0..4 {
                let eta = if i == j { if i == 0 { -1.0 } else { 1.0 } } else { 0.0 };
                g[i][j] = eta + 2.0 * hh * l4[i] * l4[j];
            }
        }
        adm_from_4metric(&g)
    })
}

/// d^n/du^n of A e^{−u²/τ²}: A (−1)^n H_n(u/τ) e^{−(u/τ)²} / τ^n.
pub fn gaussian_derivative(amp: f64, tau: f64, u: f64, n: usize) -> f64 {
    let x = u / tau;
    let (mut h0, mut h1) = (1.0, 2.0 * x);
    let h = if n == 0 {
        1.0
    } else {
        for i in 1..n {
            (h0, h1) = (h1, 2.0 * x * h1 - 2.0 * i as f64 * h0);
        }
        h1
    };
    let sign = if n % 2 == 0 { 1.0 } else { -1.0 };
    amp * sign * h * (-x * x).exp() / tau.powi(n as i32)
}

/// The outgoing ℓ = 2, m = 0 Teukolsky wave with F(u) = `amp` e^{−u²/τ²}, α = 1, β = 0 (Barkett et al. eqs.
/// 142–144, in Cartesian components).
pub fn teukolsky_outgoing(amp: f64, tau: f64) -> Box<AdmFn> {
    Box::new(move |t, x| teukolsky_metric(amp, tau, t, x, false))
}

/// The Teukolsky wave regular at the origin, F⁽ᵏ⁾(t − r) − (−1)ᵏ F⁽ᵏ⁾(t + r) in place of F⁽ᵏ⁾(t − r) (Teukolsky 1982; the
/// form of the Cauchy code's test `teukolsky_wave_converges`): a pulse that leaves the origin; at null infinity only
/// the outgoing part arrives, h = ¾ sin²θ F⁽⁴⁾(u).
pub fn teukolsky_metric(amp: f64, tau: f64, t: f64, x: [f64; 3], regular: bool) -> ([f64; 6], f64, [f64; 3]) {
    {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let f: Vec<f64> = (0..5)
            .map(|k| {
                let out = gaussian_derivative(amp, tau, t - r, k);
                if regular {
                    out - if k % 2 == 0 { 1.0 } else { -1.0 } * gaussian_derivative(amp, tau, t + r, k)
                } else {
                    out
                }
            })
            .collect();
        let (r2, r3, r4, r5) = (r * r, r * r * r, r.powi(4), r.powi(5));
        let a = 3.0 * (f[2] / r3 + 3.0 * f[1] / r4 + 3.0 * f[0] / r5);
        let b = -(f[3] / r2 + 3.0 * f[2] / r3 + 6.0 * f[1] / r4 + 6.0 * f[0] / r5);
        let c = 0.25 * (f[4] / r + 2.0 * f[3] / r2 + 9.0 * f[2] / r3 + 21.0 * f[1] / r4 + 21.0 * f[0] / r5);
        let rho = (x[0] * x[0] + x[1] * x[1]).sqrt();
        let (st, ct) = (rho / r, x[2] / r);
        let (cp, sp) = if rho > 0.0 { (x[0] / rho, x[1] / rho) } else { (1.0, 0.0) };
        let er = [x[0] / r, x[1] / r, x[2] / r];
        let et = [ct * cp, ct * sp, -st];
        let ep = [-sp, cp, 0.0];
        let hrr = a * (2.0 - 3.0 * st * st);
        let hrt = b * (-3.0 * st * ct);
        let htt = 3.0 * c * st * st - a;
        let hpp = -3.0 * c * st * st + a * (3.0 * st * st - 1.0);
        let comp = |i: usize, j: usize| hrr * er[i] * er[j] + hrt * (er[i] * et[j] + et[i] * er[j]) + htt * et[i] * et[j] + hpp * ep[i] * ep[j];
        let g = [1.0 + comp(0, 0), comp(0, 1), comp(0, 2), 1.0 + comp(1, 1), comp(1, 2), 1.0 + comp(2, 2)];
        (g, 1.0, [0.0; 3])
    }
}

/// The strain at null infinity of [`teukolsky_outgoing`]: ¾ sin²θ F⁽⁴⁾(u).
pub fn teukolsky_strain(amp: f64, tau: f64, u: f64, theta: f64) -> C64 {
    C64::real(0.75 * theta.sin().powi(2) * gaussian_derivative(amp, tau, u, 4))
}

/// The linearized Bondi–Sachs solution: the radial factors J_ℓ, U_ℓ, W_ℓ (Barkett et al. eqs. 139–140 with B_ℓ = 0
/// and the asymptotic-flatness constraints C_2b = 3C_2a/ν², C_3b = −3iC_3a/ν³).
#[derive(Clone, Copy, Debug)]
pub struct LinearizedBondiSachs {
    pub c2a: C64,
    pub c3a: C64,
    pub nu: f64,
}

impl LinearizedBondiSachs {
    fn c2b(&self) -> C64 {
        self.c2a * (3.0 / (self.nu * self.nu))
    }
    fn c3b(&self) -> C64 {
        -I * self.c3a * (3.0 / self.nu.powi(3))
    }
    /// (J_2, U_2, W_2, J_3, U_3, W_3) at radius r.
    pub fn radial(&self, r: f64) -> [C64; 6] {
        let (nu, c2a, c2b, c3a, c3b) = (self.nu, self.c2a, self.c2b(), self.c3a, self.c3b());
        let j2 = c2a / (4.0 * r) - c2b / (12.0 * r.powi(3));
        let u2 = c2a / (2.0 * r * r) + I * c2b * nu / (3.0 * r.powi(3)) + c2b / (4.0 * r.powi(4));
        let w2 = -c2b * (nu * nu) / (r * r) + I * c2b * nu / r.powi(3) + c2b / (2.0 * r.powi(4));
        let j3 = c3a / (10.0 * r) - I * c3b * nu / (6.0 * r.powi(3)) - c3b / (4.0 * r.powi(4));
        let u3 = c3a / (2.0 * r * r) - c3b * (2.0 * nu * nu) / (3.0 * r.powi(3)) + I * c3b * (5.0 * nu) / (4.0 * r.powi(4)) + c3b / r.powi(5);
        let w3 = -I * c3b * (2.0 * nu.powi(3)) / (r * r) - I * c3b * (4.0 * nu * nu) / r.powi(3) + c3b * (5.0 * nu) / (2.0 * r.powi(4)) + c3b * 3.0 / r.powi(5);
        [j2, u2, w2, j3, u3, w3]
    }

    /// The Bondi scalars (J, U, W) at (u, r, θ, φ) (β = 0).
    pub fn bondi(&self, u: f64, r: f64, theta: f64, phi: f64) -> (C64, C64, f64) {
        let [j2, u2, w2, j3, u3, w3] = self.radial(r);
        let e = C64::cis(self.nu * u);
        let re = |x: C64| (x * e).re;
        let z2 = |s: i64| swsh(s, 2, 2, theta, phi) + swsh(s, 2, -2, theta, phi);
        let z3 = |s: i64| swsh(s, 3, 3, theta, phi) - swsh(s, 3, -3, theta, phi);
        let j = z2(2) * (12f64.sqrt() * re(j2)) + z3(2) * (60f64.sqrt() * re(j3));
        let uu = z2(1) * (3f64.sqrt() * re(u2)) + z3(1) * (6f64.sqrt() * re(u3));
        let w = (z2(0) * (re(w2) / 2f64.sqrt()) + z3(0) * (re(w3) / 2f64.sqrt())).re;
        (j, uu, w)
    }

    /// The strain at null infinity, conj(lim r J).
    pub fn strain(&self, u: f64, theta: f64, phi: f64) -> C64 {
        let e = C64::cis(self.nu * u);
        let z2 = swsh(2, 2, 2, theta, phi) + swsh(2, 2, -2, theta, phi);
        let z3 = swsh(2, 3, 3, theta, phi) - swsh(2, 3, -3, theta, phi);
        (z2 * (12f64.sqrt() * (self.c2a * 0.25 * e).re) + z3 * (60f64.sqrt() * (self.c3a * 0.1 * e).re)).conj()
    }
}

/// The 3+1 metric of a Bondi-form metric (β = 0) given by its scalars, in Cartesian coordinates with t = u + r.
pub fn linearized_bondi_sachs(sol: LinearizedBondiSachs) -> Box<AdmFn> {
    Box::new(move |t, x| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let rho = (x[0] * x[0] + x[1] * x[1]).sqrt();
        let (theta, phi) = (rho.atan2(x[2]), x[1].atan2(x[0]));
        let (st, ct, sp, cp) = (theta.sin(), theta.cos(), phi.sin(), phi.cos());
        let u = t - r;
        let (j, uu, w) = sol.bondi(u, r, theta, phi);
        let k = (1.0 + j.norm_sqr()).sqrt();
        // h_AB = ½(J q̄_A q̄_B + J̄ q_A q_B) + ½K(q_A q̄_B + q̄_A q_B), q_A = (−1, −i sin θ)
        let qd = [C64::real(-1.0), -I * st];
        let mut h = [[0.0; 2]; 2];
        for a in 0..2 {
            for b in 0..2 {
                h[a][b] = ((j * qd[a].conj() * qd[b].conj() + j.conj() * qd[a] * qd[b]) * 0.5 + (qd[a] * qd[b].conj() + qd[a].conj() * qd[b]) * (0.5 * k)).re;
            }
        }
        // U^A = (−Re U, −Im U / sin θ)
        let ua = [-uu.re, -uu.im / st];
        let hu: [f64; 2] = std::array::from_fn(|a| (0..2).map(|b| h[a][b] * ua[b]).sum());
        let huu: f64 = (0..2).map(|a| hu[a] * ua[a]).sum();
        // Bondi coordinates y = (u, r, θ, φ): g_uu, g_ur, g_uA, g_AB (β = 0, V/r = 1 + rW)
        let mut gb = [[0.0; 4]; 4];
        gb[0][0] = -(1.0 + r * w) + r * r * huu;
        gb[0][1] = -1.0;
        gb[1][0] = -1.0;
        for a in 0..2 {
            gb[0][a + 2] = -r * r * hu[a];
            gb[a + 2][0] = gb[0][a + 2];
            for b in 0..2 {
                gb[a + 2][b + 2] = r * r * h[a][b];
            }
        }
        // ∂y^a/∂(t, x, y, z)
        let n = [st * cp, st * sp, ct];
        let mut jac = [[0.0; 4]; 4];
        jac[0][0] = 1.0;
        for i in 0..3 {
            jac[0][i + 1] = -n[i];
            jac[1][i + 1] = n[i];
        }
        let dth = [ct * cp / r, ct * sp / r, -st / r];
        let dph = [-sp / (r * st), cp / (r * st), 0.0];
        for i in 0..3 {
            jac[2][i + 1] = dth[i];
            jac[3][i + 1] = dph[i];
        }
        let mut g = [[0.0; 4]; 4];
        for mu in 0..4 {
            for nu in 0..4 {
                let mut v = 0.0;
                for a in 0..4 {
                    for b in 0..4 {
                        v += gb[a][b] * jac[a][mu] * jac[b][nu];
                    }
                }
                g[mu][nu] = v;
            }
        }
        adm_from_4metric(&g)
    })
}
