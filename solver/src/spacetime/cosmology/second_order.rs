//! The realization-matched second-order reference (roadmap 7g): the induced tensor on the FLRW background.
//!
//! Letter arXiv:2612.13329, SM Sec. II (companion arXiv:2612.13345, Eqs. 24–26): in Newtonian gauge,
//! ds² = −a²(1 + 2Φ)dτ² + a²[(1 − 2Φ)δ_ij + h_ij]dx^i dx^j (S18), with ′ = d/dτ and ℋ = ℋ_ref = 1/τ,
//! ```text
//!   Φ″ + 4ℋΦ′ − ⅓∇²Φ = 0,      h″_ij + 2ℋh′_ij − ∇²h_ij = 2Σ_ij,                               (S19)
//!   Σ_ij = −4Φ ∂_i∂_jΦ − 2∂_iΦ ∂_jΦ + ℋ⁻² ∂_i(Φ′ + ℋΦ) ∂_j(Φ′ + ℋΦ),                           (S20)
//! ```
//! from Φ = 2ζ/3, Φ′ = 0, h_ij = h′_ij = 0 at τ_ini. As the papers do: the same lattice, fourth-order differences
//! (mixed second derivatives as products of the 1D stencils, as the Z4c grid), RK4 and time step as the full-GR run;
//! the unprojected h_ij is evolved and projected afterwards, the spectrum taken from h′_ij/a_ref with H_ref
//! ([`super::gw::spectrum`]).

use super::CosmoGauge;
use rayon::prelude::*;

/// Fields per point: Φ, Φ′, h_ij (6), h′_ij (6).
const NF: usize = 14;

/// The second-order evolution on an N³ periodic box.
#[derive(Clone)]
pub struct SecondOrder {
    pub n: usize,
    pub h: f64,
    pub tau: f64,
    pub gauge: CosmoGauge,
    /// NF values per point.
    pub data: Vec<f64>,
}

impl SecondOrder {
    /// From ζ at the N³ points of a box of side `length` (Φ = 2ζ/3, everything else zero) at τ_ini.
    pub fn new(zeta: &[f64], n: usize, length: f64, gauge: CosmoGauge) -> Self {
        let mut data = vec![0.0; n * n * n * NF];
        for (p, z) in zeta.iter().enumerate() {
            data[p * NF] = 2.0 * z / 3.0;
        }
        Self { n, h: length / n as f64, tau: gauge.tau_ini(), gauge, data }
    }

    fn rhs(&self, d: &[f64], tau: f64) -> Vec<f64> {
        let (n, h) = (self.n, self.h);
        let hc = self.gauge.conformal_hubble(tau);
        let idx = |i: [isize; 3]| -> usize {
            let w = |c: isize| c.rem_euclid(n as isize) as usize;
            (w(i[0]) * n + w(i[1])) * n + w(i[2])
        };
        // ψ = Φ′ + ℋΦ
        let psi: Vec<f64> = (0..n * n * n).map(|p| d[p * NF + 1] + hc * d[p * NF]).collect();
        let mut r = vec![0.0; d.len()];
        r.par_chunks_mut(NF).enumerate().for_each(|(p, row)| {
            let c = [(p / (n * n)) as isize, ((p / n) % n) as isize, (p % n) as isize];
            let at = |f: &dyn Fn(usize) -> f64, a: usize, k: isize, b: usize, l: isize| {
                let mut q = c;
                q[a] += k;
                q[b] += l;
                f(idx(q))
            };
            let d1 = |f: &dyn Fn(usize) -> f64, a: usize| (-at(f, a, 2, a, 0) + 8.0 * at(f, a, 1, a, 0) - 8.0 * at(f, a, -1, a, 0) + at(f, a, -2, a, 0)) / (12.0 * h);
            let d2 = |f: &dyn Fn(usize) -> f64, a: usize, b: usize| {
                if a == b {
                    (-at(f, a, 2, a, 0) + 16.0 * at(f, a, 1, a, 0) - 30.0 * f(p) + 16.0 * at(f, a, -1, a, 0) - at(f, a, -2, a, 0)) / (12.0 * h * h)
                } else {
                    let w = [(-2isize, 1.0), (-1, -8.0), (1, 8.0), (2, -1.0)];
                    let mut s = 0.0;
                    for (k, wk) in w {
                        for (l, wl) in w {
                            s += wk * wl * at(f, a, k, b, l);
                        }
                    }
                    s / (144.0 * h * h)
                }
            };
            let fld = |o: usize| move |q: usize| d[q * NF + o];
            let phi = fld(0);
            let lap = |o: usize| -> f64 {
                let f = fld(o);
                (0..3).map(|a| d2(&f, a, a)).sum()
            };
            let ps = |q: usize| psi[q];
            let dphi: [f64; 3] = std::array::from_fn(|a| d1(&phi, a));
            let dpsi: [f64; 3] = std::array::from_fn(|a| d1(&ps, a));
            row[0] = d[p * NF + 1];
            row[1] = -4.0 * hc * d[p * NF + 1] + lap(0) / 3.0;
            for (cc, &(i, j)) in crate::spacetime::z4c::SYM6.iter().enumerate() {
                let sigma = -4.0 * d[p * NF] * d2(&phi, i, j) - 2.0 * dphi[i] * dphi[j] + dpsi[i] * dpsi[j] / (hc * hc);
                row[2 + cc] = d[p * NF + 8 + cc];
                row[8 + cc] = -2.0 * hc * d[p * NF + 8 + cc] + lap(2 + cc) + 2.0 * sigma;
            }
        });
        r
    }

    /// One RK4 step.
    pub fn step(&mut self, dt: f64) {
        let tau = self.tau;
        let y = self.data.clone();
        let k1 = self.rhs(&y, tau);
        let st: Vec<f64> = y.iter().zip(&k1).map(|(a, k)| a + 0.5 * dt * k).collect();
        let k2 = self.rhs(&st, tau + 0.5 * dt);
        let st: Vec<f64> = y.iter().zip(&k2).map(|(a, k)| a + 0.5 * dt * k).collect();
        let k3 = self.rhs(&st, tau + 0.5 * dt);
        let st: Vec<f64> = y.iter().zip(&k3).map(|(a, k)| a + dt * k).collect();
        let k4 = self.rhs(&st, tau + dt);
        for i in 0..y.len() {
            self.data[i] = y[i] + dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
        self.tau = tau + dt;
    }

    /// Evolve to `tau_end` with the full-GR run's time step (C_CFL, C_H).
    pub fn evolve_to(&mut self, tau_end: f64, c_cfl: f64, c_h: f64) {
        while self.tau < tau_end - 1e-12 {
            let mut dt = self.gauge.time_step(c_cfl, self.h, c_h, self.tau);
            if self.tau + dt > tau_end {
                dt = tau_end - self.tau;
            }
            self.step(dt);
        }
    }

    /// The phase-averaged Ω_GW(k) ([`super::gw::spectrum_phase_averaged`]) of h′_ij/a_ref and h_ij/a_ref with H_ref.
    pub fn spectrum_phase_averaged(&self) -> Vec<super::gw::SpectrumBin> {
        let a = self.gauge.a_ref(self.tau);
        let npts = self.n * self.n * self.n;
        let d: Vec<[f64; 6]> = (0..npts).map(|p| std::array::from_fn(|c| self.data[p * NF + 8 + c] / a)).collect();
        let q: Vec<[f64; 6]> = (0..npts).map(|p| std::array::from_fn(|c| self.data[p * NF + 2 + c] / a)).collect();
        super::gw::spectrum_phase_averaged(&d, &q, self.n, self.h * self.n as f64, self.gauge.hubble(self.tau))
    }

    /// Ω_GW(k) of h′_ij/a_ref normalized by H_ref (SM Sec. III, after Eq. S30).
    pub fn spectrum(&self) -> Vec<super::gw::SpectrumBin> {
        let a = self.gauge.a_ref(self.tau);
        let d: Vec<[f64; 6]> = (0..self.n * self.n * self.n).map(|p| std::array::from_fn(|c| self.data[p * NF + 8 + c] / a)).collect();
        super::gw::spectrum(&d, self.n, self.h * self.n as f64, self.gauge.hubble(self.tau))
    }
}
