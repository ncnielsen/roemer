//! Cosmology in full general relativity: a radiation-dominated universe on a periodic
//! box, the scalar-induced gravitational waves of a Gaussian curvature perturbation, as in Ning, Zeng, Cai & Wang
//! 2026 (Letter arXiv:2612.13329 with its Supplemental Material; companion arXiv:2612.13345).
//!
//! - [`fluid`]: the ultra-relativistic perfect fluid p = ρ/3 (analytic recovery, WENO-Z5, HLLE), as a
//!   [`crate::spacetime::matter::Matter`] on the Z4c grid plus its flux right-hand side.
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
//! every step, computationally equivalent (identical to the last bit). Run files: `[initial_data] kind =
//! "curvature_perturbation"` or `"flrw"` ([`run`]).
//!
//! Units G = c = 1; the coordinate time τ is conformal time in the homogeneous limit (where α = a_ref).

pub mod background;
pub mod fields;
pub mod fluid;
pub mod gw;
pub mod initial;
pub mod piece;
pub mod random_field;
pub mod run;
pub mod second_order;
#[cfg(test)]
mod convergence;
#[cfg(test)]
mod tests;

use crate::mesh::step::{execute, BoxId, Boxes, Interval, Plan};
use crate::spacetime::z4c::{Damping, Formulation, Gauge, Lapse, Shift, Z4cParams, CHI_FLOOR, Z4C_FIELDS, Z_ALPHA, Z_KHAT, Z_THETA};
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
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
    /// The smallest χ the evolution uses at time τ, for the spacetime and the fluid: [`CHI_FLOOR`]/a_ref², a millionth of the
    /// homogeneous background's.
    pub fn chi_floor(&self, tau: f64) -> f64 {
        let a = self.a_ref(tau);
        CHI_FLOOR / (a * a)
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
pub fn cosmo_params(formulation: Formulation, kappa1: f64, kappa2: f64) -> Z4cParams {
    Z4cParams { formulation, damping: Damping { kappa1, kappa2, divide_by_lapse: false }, gauge: Gauge { lapse: Lapse::Frozen, shift: Shift::Frozen }, ..Z4cParams::default() }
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
    /// The FLRW exterior ([`FlrwShell`]): `Some(shell)` holds the outer `shell` layers of the box at the exact
    /// background at every stage; `None` (default): the periodic box.
    pub exterior: Option<FlrwShell>,
}

/// The FLRW exterior of a box (beyond the periodic box): the outer `layers` layers of points on every
/// face are held at the exact radiation-dominated background (a = H₀τ: α = a, χ = a⁻², γ̃ = δ, K̂ = K_ref, Ã = Θ =
/// Γ̃ = β = 0, Ẽ = a³ρ_ref, S̃ = 0) at every Runge–Kutta stage. With `layers` ≥ 3 (the reach of every stencil: the
/// fourth-order differences, the upwind advection, Kreiss–Oliger and WENO-Z5 with its flux difference) no interior
/// point reads across the box, so its periodic images are cut off: a compact perturbation evolves as in the infinite
/// FLRW universe until its signals reach the layers, where they are reflected (a Dirichlet condition). The run must
/// end before that: a perturbation of radius R in a box of half-side L/2 stays exact for a conformal time of about
/// L/2 − R − layers·Δx (the coordinate light speed is 1 in conformal time).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct FlrwShell {
    pub layers: usize,
}

impl FlrwShell {
    /// The exterior with three layers, the reach of the stencils.
    pub const STENCIL: FlrwShell = FlrwShell { layers: 3 };

    /// Set the layers of `data` (a box of n³ points, [`COSMO_FIELDS`] values each) to the background at τ.
    pub fn impose(&self, data: &mut [f64], n: usize, gauge: &CosmoGauge, tau: f64) {
        let a = gauge.a_ref(tau);
        let mut bg = [0.0; COSMO_FIELDS];
        bg[crate::spacetime::z4c::Z_CHI] = 1.0 / (a * a);
        for c in [0, 3, 5] {
            bg[crate::spacetime::z4c::Z_GT + c] = 1.0;
        }
        bg[Z_KHAT] = gauge.k_ref(tau);
        bg[Z_ALPHA] = a;
        bg[Z4C_FIELDS] = a * a * a * gauge.rho_ref(tau);
        let l = self.layers;
        let outer = |i: usize| i < l || i + l >= n;
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    if outer(ix) || outer(iy) || outer(iz) {
                        let b = ((ix * n + iy) * n + iz) * COSMO_FIELDS;
                        data[b..b + COSMO_FIELDS].copy_from_slice(&bg);
                    }
                }
            }
        }
    }
}

impl CosmoEvolver {
    /// An empty (zero) periodic box of n³ points with spacing h at τ = τ_ini.
    pub fn new(n: usize, h: f64, params: Z4cParams, eps_ko: f64, gauge: CosmoGauge) -> Self {
        assert!(params.gauge.lapse == Lapse::Frozen && params.gauge.shift == Shift::Frozen, "the cosmological evolver sets the lapse itself and keeps the shift zero");
        let grid = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Periodic, std::sync::Arc::new(Radiation));
        Self { grid, tau: gauge.tau_ini(), params, eps_ko, gauge, steps: 0, exterior: None }
    }

    pub fn layout(&self) -> PeriodicLayout {
        PeriodicLayout { dims: self.grid.dims(), h: self.grid.h() }
    }

    /// The full right-hand side of state `g` at time τ: the Z4c equations with the fluid's stress-energy, the
    /// cosmological lapse added to α's, and the fluid's flux form written over its rows.
    pub fn rhs_of(&self, g: &Z4cGrid, tau: f64) -> Vec<f64> {
        let floor = self.gauge.chi_floor(tau);
        let mut r = g.rhs_with_floor(&self.params, self.eps_ko, Some(floor));
        let lay = self.layout();
        let st = COSMO_FIELDS;
        fluid::fluid_rhs(&lay, g.raw(), st, g.raw(), st, Z4C_FIELDS, &mut r, st, Z4C_FIELDS, floor);
        let c = self.gauge.lapse_coefficients(tau);
        let d = g.raw();
        for p in 0..lay.points() {
            let b = p * st;
            r[b + Z_ALPHA] += lapse_rhs(d[b + Z_ALPHA], d[b + Z_KHAT] + 2.0 * d[b + Z_THETA], &c);
        }
        r
    }

    /// One classical RK4 step of size dt (stage times τ, τ + dt/2, τ + dt/2, τ + dt): the list of one box ([`crate::mesh::step`]).
    pub fn step(&mut self, dt: f64) {
        let tau = self.tau;
        execute(Plan::one_box(), dt, &mut Universe { ev: self, tau, dt, stage_tau: tau });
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
        let floor = self.gauge.chi_floor(self.tau);
        (0..self.layout().points())
            .map(|p| {
                let b = p * COSMO_FIELDS;
                let mut gt = [0.0; 6];
                gt.copy_from_slice(&d[b + crate::spacetime::z4c::Z_GT..b + crate::spacetime::z4c::Z_GT + 6]);
                let (_, gi, sqrtg) = fluid::metric(crate::spacetime::z4c_grid::at_least(d[b + crate::spacetime::z4c::Z_CHI], floor), &gt);
                fluid::con2prim(&d[b + Z4C_FIELDS..b + COSMO_FIELDS], &gi, sqrtg)
            })
            .collect()
    }
}

/// A universe in its step from `tau` by `dt`; `stage_tau`: the time of its values.
struct Universe<'a> {
    ev: &'a mut CosmoEvolver,
    tau: f64,
    dt: f64,
    stage_tau: f64,
}

impl Boxes for Universe<'_> {
    fn values(&mut self, _: BoxId) -> &mut [f64] {
        self.ev.grid.raw_mut()
    }
    fn rates(&self, _: BoxId) -> Vec<f64> {
        self.ev.rhs_of(&self.ev.grid, self.stage_tau)
    }
    fn edge(&mut self, at: f64) {
        self.stage_tau = self.tau + at * self.dt;
        if let Some(shell) = self.ev.exterior {
            let n = self.ev.grid.dims()[0];
            shell.impose(self.ev.grid.raw_mut(), n, &self.ev.gauge, self.stage_tau);
        }
    }
    fn finish(&mut self, _: BoxId) {
        self.ev.grid.end_step(&self.ev.params);
    }
    fn band(&mut self, _: BoxId, _: Interval, _: f64) {
        unreachable!("a universe is one box")
    }
    fn hand(&mut self, _: BoxId, _: Vec<f64>) {
        unreachable!("a universe is one box")
    }
    fn inject(&mut self, _: BoxId) {
        unreachable!("a universe is one box")
    }
}

/// Something that evolves a [`CosmoEvolver`]'s state elsewhere (on the GPU), computationally equivalent to
/// [`CosmoEvolver::step`].
pub trait CosmoStepper {
    /// One RK4 step of size dt from time τ.
    fn step(&mut self, dt: f64, tau: f64) -> Result<(), String>;
    /// Copy the state into `ev.grid` (time and step count are the caller's).
    fn download_into(&mut self, ev: &mut CosmoEvolver) -> Result<(), String>;
    /// What it evolves on, for the run's log (several cards).
    fn describe(&self) -> Option<String> {
        None
    }
}

/// Makes a [`CosmoStepper`] for an evolver (`roemer`: `numerical_relativity_gpu::cosmology::cosmo_stepper`).
pub type CosmoStepperFactory = fn(&CosmoEvolver) -> Result<Box<dyn CosmoStepper>, String>;
