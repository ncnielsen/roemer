//! Cosmology in full general relativity (roadmap 7g, release 0.11): a radiation-dominated universe on a periodic
//! box, the scalar-induced gravitational waves of a Gaussian curvature perturbation, as in Ning, Zeng, Cai & Wang
//! 2026 (Letter arXiv:2612.13329 with its Supplemental Material; companion arXiv:2612.13345).
//!
//! - [`fluid`]: the ultra-relativistic perfect fluid p = ρ/3 (analytic recovery, WENO-Z5, HLLE), as a
//!   [`crate::matter::Matter`] on the Z4c grid plus its flux right-hand side.
//! - [`CosmoGauge`]: the FLRW reference a_ref = H₀τ, ℋ_ref = 1/τ, H_ref = 1/(H₀τ²) (Letter SM Eq. S17), the
//!   conformal-time 1+log lapse ∂_τα = ℋ_ref α − μ_L a_ref α (K − K_ref), K_ref = −3H_ref (Letter Eq. 2, SM Eq.
//!   S15; companion Eq. 18 with μ_L = 4), zero shift, and the time step Δτ = min(C_CFL Δx, C_H/ℋ_ref) (SM Eq. S16,
//!   companion Eq. 22; C_CFL = 0.25, C_H = 0.01).
//! - [`random_field`]: the Gaussian curvature perturbation ζ with the lognormal spectrum (Letter Eq. 1) on the
//!   lattice, by FFT (`rustfft`).
//! - [`initial`]: the growing-mode long-wavelength geometry in constant-mean-curvature slicing with normal
//!   threading, the fluid from the constraints (Ning, Cai, Wang & Yoo 2026, arXiv:2608.13206, Eqs. 16–17).
//! - [`gw`]: the gravitational-wave spectrum Ω_GW(k) (Letter Eqs. 3–4, SM Eqs. S21–S30; companion Eq. 42 for the
//!   Ã_ij variant).
//! - [`second_order`]: the realization-matched second-order reference (SM Eqs. S18–S20).
//! - [`CosmoEvolver`]: Z4c/BSSN coupled to the fluid with classical RK4 on the periodic grid; the GPU crate repeats
//!   every step bit for bit. Run files: `[initial_data] kind = "curvature_perturbation"` or `"flrw"` ([`run`]).
//!
//! Units G = c = 1; the coordinate time τ is conformal time in the homogeneous limit (where α = a_ref).

pub mod fluid;
pub mod gw;
pub mod initial;
pub mod random_field;
pub mod run;
pub mod second_order;
#[cfg(test)]
mod tests;

use crate::z4c::{Z4cParams, Z4C_FIELDS, Z_ALPHA, Z_KHAT, Z_THETA};
use crate::z4c_grid::{Z4cBoundary, Z4cGrid};
use fluid::{PeriodicLayout, Radiation, RAD_FIELDS};

/// Values per point of a cosmological grid: the 22 Z4c fields and the fluid's 4.
pub const COSMO_FIELDS: usize = Z4C_FIELDS + RAD_FIELDS;

/// The radiation-dominated FLRW reference and the conformal-time 1+log lapse (Letter Eq. 2, SM Eqs. S15–S17).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CosmoGauge {
    /// H₀: the Hubble rate at τ_ini = 1/H₀, where a_ref = 1.
    pub h0: f64,
    /// μ_L of the lapse condition (companion Eq. 18; the papers' baseline is 4).
    pub mu_l: f64,
}

impl CosmoGauge {
    /// τ_ini = 1/H₀ (SM Eq. S17).
    pub fn tau_ini(&self) -> f64 {
        1.0 / self.h0
    }
    /// a_ref(τ) = H₀τ.
    pub fn a_ref(&self, tau: f64) -> f64 {
        self.h0 * tau
    }
    /// The conformal Hubble rate ℋ_ref = 1/τ.
    pub fn conformal_hubble(&self, tau: f64) -> f64 {
        1.0 / tau
    }
    /// The Hubble rate H_ref = 1/(H₀τ²).
    pub fn hubble(&self, tau: f64) -> f64 {
        1.0 / (self.h0 * tau * tau)
    }
    /// K_ref = −3H_ref.
    pub fn k_ref(&self, tau: f64) -> f64 {
        -3.0 * self.hubble(tau)
    }
    /// The three numbers the lapse's right-hand side takes at time τ: (ℋ_ref, μ_L a_ref, K_ref); the right-hand
    /// side is then ℋ_ref α − (μ_L a_ref) α (K − K_ref) ([`lapse_rhs`]).
    pub fn lapse_coefficients(&self, tau: f64) -> [f64; 3] {
        [self.conformal_hubble(tau), self.mu_l * self.a_ref(tau), self.k_ref(tau)]
    }
    /// The time step at τ: Δτ = min(C_CFL Δx, C_H/ℋ_ref) (SM Eq. S16).
    pub fn time_step(&self, c_cfl: f64, h: f64, c_h: f64, tau: f64) -> f64 {
        (c_cfl * h).min(c_h / self.conformal_hubble(tau))
    }
    /// The homogeneous energy density of the reference, ρ_ref = 3H_ref²/(8π).
    pub fn rho_ref(&self, tau: f64) -> f64 {
        3.0 * self.hubble(tau).powi(2) / (8.0 * std::f64::consts::PI)
    }
}

/// ∂_τα = ℋ_ref α − μ_L a_ref α (K − K_ref) with `c` = [`CosmoGauge::lapse_coefficients`].
#[inline]
pub fn lapse_rhs(alpha: f64, ktr: f64, c: &[f64; 3]) -> f64 {
    c[0] * alpha - c[1] * alpha * (ktr - c[2])
}

/// The Z4c parameters of a cosmological run: the lapse and the shift are not evolved by the Z4c right-hand side (the
/// shift stays zero; [`CosmoEvolver`] adds the cosmological lapse), the formulation and damping as given.
pub fn cosmo_params(scheme: crate::z4c::Scheme, kappa1: f64, kappa2: f64) -> Z4cParams {
    Z4cParams { kappa1, kappa2, eta: 0.0, evolve_lapse: false, harmonic: false, evolve_shift: false, harmonic_shift: false, driver_unit: false, scheme }
}

/// A radiation-filled periodic universe evolved in full GR: Z4c (or BSSN, the papers' choice) with zero shift and
/// the cosmological lapse, coupled to the radiation fluid, classical RK4.
#[derive(Clone)]
pub struct CosmoEvolver {
    /// The spacetime and the fluid (22 + 4 values per point), periodic.
    pub grid: Z4cGrid,
    /// Coordinate (conformal) time τ.
    pub tau: f64,
    pub params: Z4cParams,
    /// Kreiss–Oliger dissipation of the spacetime (0: none, the papers' choice); the fluid takes none.
    pub eps_ko: f64,
    pub gauge: CosmoGauge,
    /// RK4 steps taken.
    pub steps: usize,
}

impl CosmoEvolver {
    /// An empty (zero) periodic box of n³ points with spacing h at τ = τ_ini.
    pub fn new(n: usize, h: f64, params: Z4cParams, eps_ko: f64, gauge: CosmoGauge) -> Self {
        assert!(!params.evolve_lapse && !params.evolve_shift, "the cosmological evolver sets the lapse itself and keeps the shift zero");
        let grid = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Periodic, std::sync::Arc::new(Radiation));
        Self { grid, tau: gauge.tau_ini(), params, eps_ko, gauge, steps: 0 }
    }

    pub fn layout(&self) -> PeriodicLayout {
        PeriodicLayout { dims: self.grid.dims(), h: self.grid.h() }
    }

    /// The full right-hand side of state `g` at time τ: the Z4c equations with the fluid's stress-energy, the
    /// cosmological lapse added to α's, and the fluid's flux form written over its rows.
    pub fn rhs_of(&self, g: &Z4cGrid, tau: f64) -> Vec<f64> {
        let mut r = g.rhs(&self.params, self.eps_ko);
        let lay = self.layout();
        let st = COSMO_FIELDS;
        fluid::fluid_rhs(&lay, g.raw(), st, g.raw(), st, Z4C_FIELDS, &mut r, st, Z4C_FIELDS);
        let c = self.gauge.lapse_coefficients(tau);
        let d = g.raw();
        for p in 0..lay.points() {
            let b = p * st;
            r[b + Z_ALPHA] += lapse_rhs(d[b + Z_ALPHA], d[b + Z_KHAT] + 2.0 * d[b + Z_THETA], &c);
        }
        r
    }

    /// One classical RK4 step of size dt (stage times τ, τ + dt/2, τ + dt/2, τ + dt), with the arithmetic of
    /// [`Z4cGrid::step_rk4`].
    pub fn step(&mut self, dt: f64) {
        let tau = self.tau;
        let mut acc = self.rhs_of(&self.grid, tau);
        let mut stage = self.grid.clone();
        let y = self.grid.raw();
        stage.raw_mut().iter_mut().zip(y).zip(&acc).for_each(|((s, y), k)| *s = y + 0.5 * dt * k);
        let k2 = self.rhs_of(&stage, tau + 0.5 * dt);
        acc.iter_mut().zip(&k2).for_each(|(a, k)| *a += 2.0 * k);
        stage.raw_mut().iter_mut().zip(y).zip(&k2).for_each(|((s, y), k)| *s = y + 0.5 * dt * k);
        let k3 = self.rhs_of(&stage, tau + 0.5 * dt);
        acc.iter_mut().zip(&k3).for_each(|(a, k)| *a += 2.0 * k);
        stage.raw_mut().iter_mut().zip(y).zip(&k3).for_each(|((s, y), k)| *s = y + dt * k);
        let k4 = self.rhs_of(&stage, tau + dt);
        acc.iter_mut().zip(&k4).for_each(|(a, k)| *a += k);
        self.grid.raw_mut().iter_mut().zip(&acc).for_each(|(v, a)| *v += dt / 6.0 * a);
        self.tau = tau + dt;
        self.steps += 1;
    }

    /// The time step at the current time (SM Eq. S16), not beyond `tau_end`.
    pub fn time_step(&self, c_cfl: f64, c_h: f64, tau_end: f64) -> f64 {
        let dt = self.gauge.time_step(c_cfl, self.grid.h(), c_h, self.tau);
        if self.tau + dt > tau_end { tau_end - self.tau } else { dt }
    }

    /// The primitive states (ρ, v^i) of every point.
    pub fn primitives(&self) -> Vec<fluid::RadPrim> {
        let d = self.grid.raw();
        (0..self.layout().points())
            .map(|p| {
                let b = p * COSMO_FIELDS;
                let mut gt = [0.0; 6];
                gt.copy_from_slice(&d[b + crate::z4c::Z_GT..b + crate::z4c::Z_GT + 6]);
                let (_, gi, sqrtg) = fluid::metric(d[b + crate::z4c::Z_CHI], &gt);
                fluid::con2prim(&d[b + Z4C_FIELDS..b + COSMO_FIELDS], &gi, sqrtg)
            })
            .collect()
    }
}

/// Something that evolves a [`CosmoEvolver`]'s state elsewhere (on the GPU), bit for bit as [`CosmoEvolver::step`].
pub trait CosmoStepper {
    /// One RK4 step of size dt from time τ.
    fn step(&mut self, dt: f64, tau: f64) -> Result<(), String>;
    /// Copy the state into `ev.grid` (time and step count are the caller's).
    fn download_into(&mut self, ev: &mut CosmoEvolver) -> Result<(), String>;
}

/// Makes a [`CosmoStepper`] for an evolver (`roemer`: `numerical_relativity_gpu::cosmology::cosmo_stepper`).
pub type CosmoStepperFactory = fn(&CosmoEvolver) -> Result<Box<dyn CosmoStepper>, String>;
