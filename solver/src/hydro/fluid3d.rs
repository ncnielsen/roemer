//! Relativistic perfect fluid in 3D on a curved slice (coupled to Z4c by [`FluidZ4c`]): the Valencia
//! formulation on a *fixed* spacetime (Cowling approximation), and TOV stars as initial data.
//!
//! Conserved variables, densitized by √γ: D = √γ ρW, S_j = √γ ρhW² v_j, τ = √γ (ρhW² − p) − D, with
//! v^i the Eulerian velocity, W = 1/√(1 − v_i v^i), h = 1 + ε + p/ρ, p = (Γ − 1)ρε. Fluxes in direction a:
//! F^a = (D, S_j, τ)(αv^a − β^a) + √γ α p (0, δ^a_j, v^a); sources
//! S_{S_i} = √γ [−(τ + D)/√γ ∂_iα + (S_k/√γ) ∂_iβ^k + ½ α S^{jk} ∂_iγ_jk],
//! S_τ = √γ [α S^{jk} K_jk − (S^j/√γ) ∂_jα], with S^{jk} = ρhW² v^j v^k + p γ^{jk}.
//! Numerics as in [`crate::hydro::fluid`]: by default PLM reconstruction with the MC limiter of (ρ, v^i, p) along each
//! axis, the metric averaged to the faces, HLLE with the curved-space characteristic speeds, TVD RK3; WENO-Z, PPM,
//! MP5, HLLC and a positivity limiter as options ([`Fluid3d::scheme`], [`crate::hydro::fluid_scheme`]).
//! Outside the star an atmosphere: ρ ≥ ρ_atm, and cells at the floor are at rest.

#![allow(clippy::needless_range_loop)] // index loops follow the tensor notation

use crate::hydro::eos::Eos;
use crate::hydro::fluid_options::FluidOptions;
use crate::hydro::fluid_scheme::{FaceMetric, FluidScheme};
use crate::spacetime::z4c_grid::Z4cGrid;

/// The metric at one point, fixed in time (Cowling).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Metric {
    pub(crate) g: [f64; 6],
    pub(crate) gi: [f64; 6],
    pub(crate) sqrtg: f64,
    pub(crate) k: [f64; 6],
    pub(crate) alpha: f64,
    pub(crate) beta: [f64; 3],
    pub(crate) dalpha: [f64; 3],
    pub(crate) dbeta: [[f64; 3]; 3],
    pub(crate) dg: [[f64; 6]; 3],
}

pub(crate) const SYM: [[usize; 3]; 3] = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];

/// Below this lapse a failed primitive recovery is replaced by the cold recovery instead of stopping the run:
/// only the interior of a black hole formed by collapse gets there (at an apparent horizon the lapse of
/// 1+log slicing is about 0.3).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const COLLAPSED_LAPSE: f64 = 0.2;

/// The largest Lorentz factor the cold recovery gives (the fallback of a failed primitive recovery in a surface
/// layer, D below `cold_below`, or inside a collapse, α below [`COLLAPSED_LAPSE`]): IllinoisGRMHD's
/// `GAMMA_SPEED_LIMIT`, default 10 ("Maximum relativistic gamma factor … you'll likely have troubles far above 10",
/// its param.ccl; Etienne et al. 2015, Class. Quantum Grav. 32, 175009). Before, the recovered velocity was
/// S^i/(τ + D + p) whatever the speed: with |S| near τ + D and the Γ-law's p = (Γ − 1) D 10⁻⁶, W ≈ 740, and a
/// stress-energy D h W some 700 times the cell's energy.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const COLD_RECOVERY_MAX_LORENTZ: f64 = 10.0;

/// How the atmosphere is held (run-file keys `threshold`, `reset_below`, `cold_below`, `profile`, `pressure_floor` in
/// `[fluid.atmosphere]`). The default: `threshold` 100, the recovery's fallbacks at 10⁴ and
/// 10⁶ ρ_atm (tied to the floor), a uniform floor, a failed recovery reset to the atmosphere.
///
/// Why the options: the recovery's two fallbacks were tied to the floor, at 10⁴ and 10⁶ ρ_atm. The cells that need
/// them are those of a star's surface layer whose energy τ is smaller than their motion needs, τ < D(W − 1) with
/// W from |S|/(τ + D) (truncation error where the internal energy is a tiny part of the kinetic one): no pressure
/// fits. Their density is the star's, not the floor's: D up to 10⁻⁵ (1% of ρ_max) for the imported binary on a
/// coarse grid (h = 1). Lowering ρ_atm from 10⁻¹⁰ to 10⁻¹² shrinks the fallbacks' band below those densities, and
/// the run stops in its first step. With `reset_below` and `cold_below` the band is given as densities of
/// its own, independent of the floor.
///
/// What the established codes do (and what is taken from them): BAM resets a point to the atmosphere at rest, with
/// the cold equation of state, where ρ < f_thr ρ_atm, f_thr = 100 (Thierfelder, Bernuzzi & Brügmann 2011,
/// arXiv:1104.4751, sec. IV.C: the default threshold here); GR-Athena++ does the same with f_thr = 1 and
/// ρ_atm = 10⁻¹³ … 10⁻¹⁸ of the initial ρ_max, and also resets a cell whose recovery fails (Cook et al. 2023,
/// arXiv:2311.04989, sec. 3.5, eqs. 27–28; Daszuta & Cook 2024, arXiv:2406.05126, sec. 1.3). The radially
/// decreasing floor is the Einstein Toolkit's GRHydro `atmo_falloff_radius` and `atmo_falloff_power`: ρ_atm(r) =
/// ρ_atm (r₀/max(r, r₀))ⁿ, so that the far atmosphere of a large grid carries a negligible rest mass.
#[derive(Clone, Copy, PartialEq)]
pub struct Atmosphere {
    /// A cell whose D (undensitized) is at or below `threshold` ρ_atm(x) is reset to the atmosphere at rest
    /// (default 100).
    pub threshold: f64,
    /// A failed recovery with D below this density gives the atmosphere (default: 10⁴ ρ_atm(x)).
    pub reset_below: Option<f64>,
    /// A failed recovery with D below this density (and above `reset_below`) gives the cold recovery: D and S
    /// kept, the atmosphere's specific internal energy (Γ-law) or the cold pressure at ρ = D (default:
    /// 10⁶ ρ_atm(x)).
    pub cold_below: Option<f64>,
    /// The radial profile (r₀, n): ρ_atm(x) = ρ_atm (r₀/max(r, r₀))ⁿ, r the coordinate distance from the origin
    /// (on one level, from the grid's centre). None: the same floor everywhere.
    pub profile: Option<(f64, f64)>,
    /// The recovery's lowest pressure (the Newton iteration's floor; default 10⁻¹⁶, above the atmosphere's own
    /// pressure for floors below 10⁻¹⁰, so that cells near such a floor cannot be recovered and are reset).
    pub pressure_floor: Option<f64>,
    /// What a failed recovery with D below `reset_below` gives (`failed_recovery`): the atmosphere
    /// (default), or the cell corrected with its rest mass kept ([`FailedRecovery::KeepDensity`]).
    pub failed_recovery: FailedRecovery,
    /// The profile's lower bound (`rho_floor`, 0.10): ρ_atm(x) = max(ρ_atm (r₀/r)ⁿ, rho_floor) beyond r₀, as Wen et
    /// al. 2026 (arXiv:2605.30548, eq. 4: never below the table's lowest density). None: no bound (as before).
    pub rho_floor: Option<f64>,
    /// The atmosphere's temperature falling off with the profile (`temperature_power`, 0.10; a tabulated EOS):
    /// T_atm(x) = max(T_atm (r₀/r)^n_T, T_min) beyond r₀, T_min the table's lowest temperature (Wen et al. 2026,
    /// eq. 6, n_T = 0.4). None: T_atm everywhere (as before).
    pub temperature_power: Option<f64>,
    /// K of the atmosphere's cold pressure p = K ρ_atm^Γ for a Γ-law gas (`cold_k`). None: p = (Γ − 1) 10⁻⁶ ρ_atm. The
    /// other equations of state have a cold pressure of their own and do not use it. On the processor only
    /// ([`crate::hydro::fluid_options::FluidOptions::processor_only`]).
    pub cold_k: Option<f64>,
}

/// What a failed primitive recovery below `reset_below` gives (`[fluid.atmosphere] failed_recovery`).
///
/// Why: the CPU analogue of the merger benchmark (0.9.2's rest-mass budget, `budget_analogue_cpu.toml`, to t = 300)
/// lost 3.1·10⁻⁴ of its rest mass, 85 % of it in these resets: star-surface cells whose energy τ is smaller than
/// their motion needs (no pressure fits), each reset deleting its D. The codes we compare with keep D there.
/// RePrimAnd (Kastaun, Kalinani & Ciolfi 2021, PRD 103, 023018, arXiv:2005.01821) solves in μ = 1/(hW) with D and
/// S fixed and ε limited to the equation of state's range at ρ = D/W, so that a state with too little energy is
/// projected onto the valid one by recomputing the evolved variables from the corrected primitives: "only the
/// recomputed conserved energy τ changes, while S and D stay the same" (sec. III.A, the "typical harmless"
/// violation 2: star surfaces moving through vacuum); the velocity is kept below a limit by rescaling. GR-Athena++'s
/// PrimitiveSolver (Cook et al. 2023, arXiv:2311.04989, app. A) likewise resets only τ to its cold floor, "all
/// other variables left untouched", and resets W above W_max.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FailedRecovery {
    /// Reset to the atmosphere at rest (D deleted): the library's default (run files default to `"keep_density"`).
    #[default]
    Atmosphere,
    /// D kept; ε at its minimum (the cold recovery's pressure at ρ = D/W), the velocity from S and D,
    /// u = W v = |S|/(D h), its Lorentz factor at most [`COLD_RECOVERY_MAX_LORENTZ`]; at the end of the step S and
    /// τ are recomputed from these primitives (D exactly as it was), so the cell's energy rises to what its motion
    /// needs and its rest mass stays on the grid.
    KeepDensity,
}

impl FailedRecovery {
    /// The run-file name (`failed_recovery = "…"`).
    pub fn name(self) -> &'static str {
        match self {
            FailedRecovery::Atmosphere => "atmosphere",
            FailedRecovery::KeepDensity => "keep_density",
        }
    }

    /// The treatment of a run-file name.
    pub fn parse(s: &str) -> Option<Self> {
        [FailedRecovery::Atmosphere, FailedRecovery::KeepDensity].into_iter().find(|f| f.name() == s)
    }
}

/// The fixed-point iterations of the keep-density correction for h(ρ = D/W) (the cold enthalpy at a star's surface
/// differs from 1 by about 10⁻⁴, so the iteration converges by that factor per step; a fixed count, as on the GPU).
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const KEEP_DENSITY_ITERATIONS: usize = 3;

impl Default for Atmosphere {
    fn default() -> Self {
        Self { threshold: 100.0, reset_below: None, cold_below: None, profile: None, pressure_floor: None, failed_recovery: FailedRecovery::Atmosphere, rho_floor: None, temperature_power: None, cold_k: None }
    }
}

/// Written by hand: part of a run's checkpoint identity, `failed_recovery` printed only when not the default, so
/// that the identity of a run that does not set it does not name it.
impl std::fmt::Debug for Atmosphere {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut d = f.debug_struct("Atmosphere");
        d.field("threshold", &self.threshold).field("reset_below", &self.reset_below).field("cold_below", &self.cold_below).field("profile", &self.profile).field("pressure_floor", &self.pressure_floor);
        if self.failed_recovery != FailedRecovery::Atmosphere {
            d.field("failed_recovery", &self.failed_recovery);
        }
        // (0.10's bounds of the profile, only when given: the identities of files without them stay as they were)
        if let Some(f) = self.rho_floor {
            d.field("rho_floor", &f);
        }
        if let Some(n) = self.temperature_power {
            d.field("temperature_power", &n);
        }
        if let Some(k) = self.cold_k {
            d.field("cold_k", &k);
        }
        d.finish()
    }
}

impl Atmosphere {
    /// Whether this is the default ([`Atmosphere::default`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }

    /// The floor density at the point `x`, for the floor `rho_atm` (the GPU's `fl_atm_rho`, the same operations):
    /// beyond the profile's r₀ the fall-off, bounded below by `rho_floor` when given.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn rho_at(&self, rho_atm: f64, x: [f64; 3]) -> f64 {
        match self.profile {
            None => rho_atm,
            Some((r0, power)) => {
                let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                if r <= r0 {
                    rho_atm
                } else {
                    let v = rho_atm * crate::hydro::eos::pow(r0 / r, power);
                    match self.rho_floor {
                        Some(f) => v.max(f),
                        None => v,
                    }
                }
            }
        }
    }

    /// y = ln T (MeV) of the atmosphere at the point `x` for the equation of state `eos` (the GPU's `fc_atm_lt`, the
    /// same operations): the EOS's ([`Eos::atm_lt`]) without `temperature_power`; with it, beyond the profile's r₀,
    /// ln T_atm + n_T ln(r₀/r), at least the table's lowest ln T.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn lt_at(&self, eos: &Eos, x: [f64; 3]) -> f64 {
        let y = eos.atm_lt();
        match (self.temperature_power, self.profile, eos) {
            (Some(n), Some((r0, _)), Eos::Tabulated(t)) => {
                let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                if r <= r0 { y } else { (y + n * crate::hydro::eos::ln(r0 / r)).max(t.table.data[crate::hydro::eos::tabulated::H_Y0]) }
            }
            _ => y,
        }
    }

    /// The nine values of the GPU's `ATM_` parameters (gpu/src/fluid.cu): the threshold, the fallbacks' densities
    /// (−1: not given), the profile's r₀ (0: none) and power, the pressure floor (−1: not given), the failed
    /// recovery's treatment (0: atmosphere, 1: keep density), the profile's lower bound `rho_floor` and the
    /// temperature's power `temperature_power` (−1: not given).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn gpu_params(&self) -> [f64; 9] {
        let (r0, power) = self.profile.unwrap_or((0.0, 0.0));
        let keep = if self.failed_recovery == FailedRecovery::KeepDensity { 1.0 } else { 0.0 };
        [self.threshold, self.reset_below.unwrap_or(-1.0), self.cold_below.unwrap_or(-1.0), r0, power, self.pressure_floor.unwrap_or(-1.0), keep, self.rho_floor.unwrap_or(-1.0), self.temperature_power.unwrap_or(-1.0)]
    }

    /// The pointwise physics with the floor `rho` (the local ρ_atm(x)) and this treatment, the atmosphere at the
    /// EOS's temperature.
    pub(crate) fn valencia<'a>(&self, eos: &'a Eos, rho: f64) -> Valencia<'a> {
        self.valencia_lt(eos, rho, eos.atm_lt())
    }

    /// [`Atmosphere::valencia`] with the atmosphere's y = ln T `atm_lt` (the local T_atm(x), [`Atmosphere::lt_at`]).
    pub(crate) fn valencia_lt<'a>(&self, eos: &'a Eos, rho: f64, atm_lt: f64) -> Valencia<'a> {
        Valencia { eos, rho_atm: rho, threshold: self.threshold, reset_below: self.reset_below.unwrap_or(1e4 * rho), cold_below: self.cold_below.unwrap_or(1e6 * rho), p_min: self.pressure_floor.unwrap_or(1e-16), keep_density: self.failed_recovery == FailedRecovery::KeepDensity, ye: 0.0, ye_r: 0.0, lt: 0.0, lt_r: 0.0, atm_lt, cold_k: self.cold_k }
    }
}

/// The default of [`Fluid3d::excision_lapse`] in run files (`[fluid] excision_lapse`): hydro-excision
/// inside a black hole formed by collapse. Why: next to the puncture the metric changes by a factor of 10–40
/// between neighbouring points (√γ 450 against 17 000 in the h = 0.25 collapse at t = 54), and a primitive state
/// that is subluminal at its point becomes superluminal in the metric averaged to a face (v² = 9), so the face
/// flux is NaN and the run stops; the spacetime itself is still smooth there (lapse 0.04 at the centre).
/// What: where the lapse is below 0.2 the fluid is held at the atmosphere, as AthenaK does for neutron-star
/// mergers with Z4c (Fields et al. 2025, ApJS 276, 35, arXiv:2409.10384, sec. IV.7: "flooring
/// all fluid variables inside the region α < 0.20"). In a collapse the central lapse falls below 0.2 long before
/// an apparent horizon exists (t ≈ 37 against 55), so the runner also restricts it to the inside of the apparent
/// horizon found by the horizon observer ([`Fluid3d::excision_radius`]): the hydro-excision of Thierfelder,
/// Bernuzzi, Hilditch, Brügmann & Rezzolla 2011 (Phys. Rev. D 83, 064022, sec. II), who collapsed this same
/// unstable star and set the matter to the atmosphere "in a small region well inside the apparent horizon",
/// finding no difference outside it. Inside the horizon a failed recovery is also reset to the atmosphere, as
/// GR-Athena++ does everywhere (Daszuta & Cook 2024, arXiv:2406.05126, its atmosphere treatment): with the
/// excision acting from the horizon's first output (t = 41, h = 0.25), matter flowing into the excised core
/// failed to recover at t = 51.4 between the core and the horizon (D = 1.1e-4, lapse above 0.2).
pub const DEFAULT_EXCISION_LAPSE: f64 = 0.2;

/// Primitive variables (ρ, v^1, v^2, v^3, p) and conserved (D, S_1, S_2, S_3, τ).
pub type Prim5 = [f64; 5];
pub type Cons5 = [f64; 5];

/// A fluid on the points of a cubic grid, on the fixed metric of that grid.
pub struct Fluid3d {
    pub eos: Eos,
    pub n: usize,
    pub h: f64,
    pub rho_atm: f64,
    /// The atmosphere's treatment ([`Atmosphere`]).
    pub atm: Atmosphere,
    /// Hydro-excision: where the lapse is below this *and* the point lies within `excision_radius` of the
    /// grid centre, the fluid is held at the atmosphere (the recovery gives the atmosphere whatever the
    /// conserved variables, so the fluid there neither moves nor sources the spacetime); within the radius a
    /// failed recovery also gives the atmosphere instead of an error. 0 (the default of [`Fluid3d::new`]) turns
    /// it off; run files default to [`DEFAULT_EXCISION_LAPSE`].
    pub excision_lapse: f64,
    /// The radius of the excised region about the grid centre: the run-file runner sets it to the mean
    /// coordinate radius of the apparent horizon once one has been found, so that only the inside of a black
    /// hole is touched. 0 (the default): nothing is excised.
    pub excision_radius: f64,
    /// Whether the excision has acted (some point was held at the atmosphere or repaired) since this fluid
    /// was made.
    pub excised: bool,
    /// The numerics at the faces: reconstruction, Riemann solver, positivity limiter ([`crate::hydro::fluid_scheme`]);
    /// the default is MC–HLLE.
    pub scheme: FluidScheme,
    /// The prolongation of the refined fluid ([`crate::hydro::fluid_cells::Prolongation`]): kept with the options only, a
    /// fluid on one level has no coarse–fine interface.
    pub prolongation: crate::hydro::fluid_cells::Prolongation,
    /// Δt of the current Runge–Kutta step (the positivity limiter's Δt/Δx), set by the steps.
    pub(crate) stage_dt: f64,
    metric: Vec<Metric>,
    pub u: Vec<Cons5>,
    pub q: Vec<Prim5>,
}

pub(crate) fn lower(g: &[f64; 6], v: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| (0..3).map(|j| g[SYM[i][j]] * v[j]).sum())
}

impl Fluid3d {
    /// The fluid on the metric of `grid` (interior points; the outer 3 layers are left at the atmosphere) with the
    /// options `opts` (equation of state, atmosphere, scheme), primitives from `prim(x)`; below the local floor
    /// ρ_atm(x): the atmosphere.
    pub fn new(grid: &Z4cGrid, opts: FluidOptions, prim: impl Fn([f64; 3]) -> Prim5) -> Self {
        let FluidOptions { eos, rho_atm, atmosphere: atm, scheme, prolongation } = opts;
        let (n, h) = (grid.n(), grid.h());
        let metric = Self::metric_from(grid);
        let mut f = Self { eos, n, h, rho_atm, atm, excision_lapse: 0.0, excision_radius: 0.0, excised: false, scheme, prolongation, stage_dt: 0.0, metric, u: vec![[0.0; 5]; n * n * n], q: vec![[0.0; 5]; n * n * n] };
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let p = (ix * n + iy) * n + iz;
                    let mut q = prim(grid.point(ix, iy, iz));
                    let rho = f.rho_atm_at(p);
                    if q[0] < rho {
                        q = f.atm_at(p);
                    }
                    f.q[p] = q;
                    f.u[p] = f.to_cons(&f.metric[p], &q);
                }
            }
        }
        f
    }

    /// As [`Fluid3d::new`] with the default scheme; use [`Fluid3d::new`] with [`FluidOptions`] instead.
    #[deprecated(since = "0.10.0", note = "use Fluid3d::new(grid, FluidOptions::new(eos, rho_atm).with_atmosphere(atm), prim)")]
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn with_atmosphere(eos: impl Into<Eos>, grid: &Z4cGrid, rho_atm: f64, atm: Atmosphere, prim: impl Fn([f64; 3]) -> Prim5) -> Self {
        Self::new(grid, FluidOptions::new(eos, rho_atm).with_atmosphere(atm), prim)
    }

    /// The options this fluid was set up with (its equation of state, atmosphere and scheme as they are now).
    pub fn options(&self) -> FluidOptions {
        FluidOptions { eos: self.eos, rho_atm: self.rho_atm, atmosphere: self.atm, scheme: self.scheme, prolongation: self.prolongation }
    }

    /// The metric quantities the fluid needs at every point of `grid` (flat in the outer two
    /// layers, where the derivatives are not defined; the fluid there is atmosphere).
    fn metric_from(grid: &Z4cGrid) -> Vec<Metric> {
        let n = grid.n();
        let mut metric = Vec::with_capacity(n * n * n);
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let inner = |i: usize| i >= 2 && i + 2 < n;
                    let (g, k, dg) = if inner(ix) && inner(iy) && inner(iz) { grid.adm_with_derivatives(ix, iy, iz) } else { ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], [[0.0; 6]; 3]) };
                    let (alpha, dalpha, beta, dbeta) = if inner(ix) && inner(iy) && inner(iz) { grid.gauge_with_derivatives(ix, iy, iz) } else { (1.0, [0.0; 3], [0.0; 3], [[0.0; 3]; 3]) };
                    let gi = crate::spacetime::z4c::inverse(&g);
                    let sqrtg = crate::spacetime::z4c::det(&g).sqrt();
                    metric.push(Metric { g, gi, sqrtg, k, alpha, beta, dalpha, dbeta, dg });
                }
            }
        }
        metric
    }

    /// Take the metric from `grid` (its current state): for a spacetime that evolves with the fluid.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn refresh_metric(&mut self, grid: &Z4cGrid) {
        assert_eq!(grid.n(), self.n);
        self.metric = Self::metric_from(grid);
    }

    /// The fluid's stress-energy as seen by the Eulerian observer, at every point, from the current
    /// primitives: ρ = ρ₀hW² − p, S_i = ρ₀hW² v_i, S_ij = ρ₀hW² v_i v_j + p γ_ij, S = γ^ij S_ij.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn stress_energy(&self) -> Vec<crate::spacetime::z4c::Z4cMatter> {
        self.q
            .iter()
            .zip(&self.metric)
            .map(|(q, m)| {
                let v = [q[1], q[2], q[3]];
                let vl = lower(&m.g, v);
                let v2: f64 = (0..3).map(|i| v[i] * vl[i]).sum();
                let h = self.eos.enthalpy(q[0], q[4]);
                let e = q[0] * h / (1.0 - v2);
                let s_ij: [f64; 6] = std::array::from_fn(|c| {
                    let (i, j) = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)][c];
                    e * vl[i] * vl[j] + q[4] * m.g[c]
                });
                crate::spacetime::z4c::Z4cMatter { rho: e - q[4], s_i: [e * vl[0], e * vl[1], e * vl[2]], s_ij, s: e * v2 + 3.0 * q[4] }
            })
            .collect()
    }

    /// The pointwise physics (equation of state and atmosphere) shared with the cell-centred fluid.
    fn val(&self) -> Valencia<'_> {
        self.atm.valencia(&self.eos, self.rho_atm)
    }

    #[cfg(test)]
    fn atm_pressure(&self) -> f64 {
        self.val().atm_pressure()
    }

    /// The floor density ρ_atm(x) at point `p`.
    fn rho_atm_at(&self, p: usize) -> f64 {
        if self.atm.profile.is_none() { self.rho_atm } else { self.atm.rho_at(self.rho_atm, self.coords(p)) }
    }

    /// The atmosphere's primitives at point `p` (the local floor, at rest, its pressure).
    fn atm_at(&self, p: usize) -> Prim5 {
        let v = self.atm.valencia(&self.eos, self.rho_atm_at(p));
        [v.rho_atm, 0.0, 0.0, 0.0, v.atm_pressure()]
    }

    fn to_cons(&self, m: &Metric, q: &Prim5) -> Cons5 {
        self.val().to_cons(m, q)
    }

    fn source(&self, m: &Metric, q: &Prim5, u: &Cons5) -> Cons5 {
        self.val().source(m, q, u)
    }

    /// The coordinates of point `p` (as the GPU's `fl_inside` computes them).
    fn coords(&self, p: usize) -> [f64; 3] {
        let n = self.n;
        let c = (n - 1) as f64 / 2.0;
        [((p / (n * n)) as f64 - c) * self.h, (((p / n) % n) as f64 - c) * self.h, ((p % n) as f64 - c) * self.h]
    }

    /// Whether point `p` lies within `excision_radius` of the grid centre (inside the apparent horizon).
    fn inside_horizon(&self, p: usize) -> bool {
        let [x, y, z] = self.coords(p);
        x * x + y * y + z * z < self.excision_radius * self.excision_radius
    }

    /// The primitives at point `p` from `u`, the last primitives there as the guess. Hydro-excision inside the
    /// apparent horizon (`excision_radius`): the atmosphere where the lapse is below `excision_lapse`, and also
    /// where the recovery fails; elsewhere a failed recovery is an error, with the point and its lapse. The GPU's
    /// `fluid_to_prim` and `fluid_update_prim` make the same decisions.
    fn recover(&mut self, p: usize, u: &Cons5) -> Result<Prim5, String> {
        self.recover_path(p, u).map(|(q, _)| q)
    }

    /// [`Fluid3d::recover`], with the path of [`Valencia::to_prim_path`] (None for the excision).
    fn recover_path(&mut self, p: usize, u: &Cons5) -> Result<(Prim5, Option<crate::hydro::fluid_budget::Path>), String> {
        let val = self.atm.valencia(&self.eos, self.rho_atm_at(p));
        let atm = [val.rho_atm, 0.0, 0.0, 0.0, val.atm_pressure()];
        let inside = self.inside_horizon(p);
        if self.metric[p].alpha < self.excision_lapse && inside {
            self.excised = true;
            return Ok((atm, None));
        }
        match val.to_prim_path(&self.metric[p], u, &self.q[p]) {
            Ok(r) => Ok(r),
            Err(_) if inside => {
                self.excised = true;
                Ok((atm, None))
            }
            Err(e) => {
                let [x, y, z] = self.coords(p);
                Err(format!("{e}, at ({x:.3}, {y:.3}, {z:.3}), lapse {:.4}", self.metric[p].alpha))
            }
        }
    }

    fn idx(&self, ix: usize, iy: usize, iz: usize) -> usize {
        (ix * self.n + iy) * self.n + iz
    }

    /// d u/dt for the state `u` (interior points from 3 to n − 3; the rest stays fixed). Public for steppers outside this
    /// module (`examples/star_side_by_side.rs`).
    pub fn rhs(&mut self, u: &[Cons5]) -> Result<Vec<Cons5>, String> {
        let n = self.n;
        let total = n * n * n;
        let mut q = self.q.clone();
        for p in 0..total {
            q[p] = self.recover(p, &u[p])?;
        }
        self.q.clone_from(&q);
        let mut out = vec![[0.0; 5]; total];
        let (lo, hi) = (3, n - 3);
        let val = self.val();
        let scheme = self.scheme;
        let lin = scheme.reconstruction == crate::hydro::fluid_scheme::Reconstruction::Mc;
        let lambda = self.stage_dt / self.h;
        for axis in 0..3 {
            let step = |ix: usize, iy: usize, iz: usize, k: isize| -> usize {
                let mut c = [ix as isize, iy as isize, iz as isize];
                c[axis] += k;
                (c[0] as usize * n + c[1] as usize) * n + c[2] as usize
            };
            for ix in lo..hi {
                for iy in lo..hi {
                    for iz in lo..hi {
                        let p = self.idx(ix, iy, iz);
                        // fluxes through the faces at −½ and +½ along `axis`: cells off − 3 .. off + 2 about the face
                        // (MC: off − 2 .. off + 1)
                        let mut face = [[0.0; 5]; 2];
                        for (fi, off) in [(0usize, 0isize), (1, 1)] {
                            let idx: [usize; 6] = std::array::from_fn(|k| {
                                let k = if lin { (k as isize).clamp(1, 4) } else { k as isize };
                                step(ix, iy, iz, off - 3 + k)
                            });
                            let st: [Prim5; 6] = std::array::from_fn(|k| q[idx[k]]);
                            let (b, c) = (idx[2], idx[3]);
                            // the four points of a face, where none of them lies in the outer two layers, whose
                            // metric is not taken from the grid (metric_from)
                            let first = [ix, iy, iz][axis] + fi;
                            let mf = if scheme.face_metric == FaceMetric::FourPoint && first >= 4 && first + 3 < n {
                                Valencia::four_point([idx[1], b, c, idx[4]].map(|k| &self.metric[k]))
                            } else {
                                Valencia::mean(&self.metric[b], &self.metric[c])
                            };
                            face[fi] = val.face_flux(&scheme, &mf, &st, &u[b], &u[c], axis, lambda);
                        }
                        for v in 0..5 {
                            out[p][v] -= (face[1][v] - face[0][v]) / self.h;
                        }
                    }
                }
            }
        }
        for ix in lo..hi {
            for iy in lo..hi {
                for iz in lo..hi {
                    let p = self.idx(ix, iy, iz);
                    let s = self.source(&self.metric[p], &q[p], &u[p]);
                    for v in 0..5 {
                        out[p][v] += s[v];
                    }
                }
            }
        }
        Ok(out)
    }

    /// One TVD RK3 step.
    pub fn step(&mut self, dt: f64) -> crate::Result<()> {
        self.step_s(dt).map_err(crate::Error::numerics)
    }

    fn step_s(&mut self, dt: f64) -> Result<(), String> {
        self.stage_dt = dt;
        let lin = |a: &[Cons5], ca: f64, b: &[Cons5], cb: f64, k: &[Cons5], ck: f64| -> Vec<Cons5> {
            a.iter().zip(b).zip(k).map(|((a, b), k)| std::array::from_fn(|v| ca * a[v] + cb * b[v] + ck * k[v])).collect()
        };
        let u0 = self.u.clone();
        let k0 = self.rhs(&u0)?;
        let u1 = lin(&u0, 1.0, &u0, 0.0, &k0, dt);
        let k1 = self.rhs(&u1)?;
        let u2 = lin(&u0, 0.75, &u1, 0.25, &k1, 0.25 * dt);
        let k2 = self.rhs(&u2)?;
        self.u = lin(&u0, 1.0 / 3.0, &u2, 2.0 / 3.0, &k2, 2.0 / 3.0 * dt);
        self.update_primitives()
    }

    /// Primitives from the conserved variables; atmosphere cells made consistent.
    pub fn update_primitives(&mut self) -> Result<(), String> {
        for p in 0..self.u.len() {
            let u = self.u[p];
            let why;
            (self.q[p], why) = self.recover_path(p, &u)?;
            // keep atmosphere cells consistent
            if self.q[p][0] <= self.rho_atm_at(p) && self.q[p][1..4].iter().all(|v| *v == 0.0) {
                self.u[p] = self.to_cons(&self.metric[p], &self.q[p]);
            } else if why == Some(crate::hydro::fluid_budget::Path::ResetBelow) {
                // failed_recovery = "keep_density": S and τ from the corrected primitives, D as it was
                let c = self.to_cons(&self.metric[p], &self.q[p]);
                keep_density_projection(&mut self.u[p], &c);
            }
        }
        Ok(())
    }

    /// Total rest mass ∫ D d³x (D densitized).
    pub fn rest_mass(&self) -> f64 {
        self.u.iter().map(|u| u[0]).sum::<f64>() * self.h.powi(3)
    }

    /// Rest mass at coordinate radius above `r` (about the grid centre), e.g. outside a horizon.
    pub fn rest_mass_outside(&self, r: f64) -> f64 {
        let c = (self.n - 1) as f64 / 2.0;
        let mut m = 0.0;
        for ix in 0..self.n {
            for iy in 0..self.n {
                for iz in 0..self.n {
                    let (x, y, z) = ((ix as f64 - c) * self.h, (iy as f64 - c) * self.h, (iz as f64 - c) * self.h);
                    if x * x + y * y + z * z > r * r {
                        m += self.u[self.idx(ix, iy, iz)][0];
                    }
                }
            }
        }
        m * self.h.powi(3)
    }

    /// Central rest-mass density (the grid point nearest the origin).
    pub fn central_density(&self) -> f64 {
        let c = (self.n - 1) / 2;
        self.q[self.idx(c, c, c)][0]
    }
}

/// The keep-density projection ([`FailedRecovery::KeepDensity`]): the cell's S and τ from `c`, the conserved variables
/// of its corrected primitives, its D (`u[0]`) exactly as it was (so its rest mass is unchanged).
pub(crate) fn keep_density_projection(u: &mut Cons5, c: &Cons5) {
    u[1..5].copy_from_slice(&c[1..5]);
}

/// The pointwise Valencia physics of a fluid (its equation of state, [`Eos`], by reference: a piecewise polytrope's
/// table is a few hundred bytes) with an atmosphere: conserved ↔ primitive variables, fluxes
/// with their characteristic speeds, geometric sources. Shared by the vertex-centred [`Fluid3d`] and the
/// cell-centred fluid of refined runs ([`crate::hydro::fluid_cells`]), so both make the same decisions.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Valencia<'a> {
    pub(crate) eos: &'a Eos,
    /// The floor density (at the point: ρ_atm(x)).
    pub(crate) rho_atm: f64,
    /// [`Atmosphere`]'s threshold and the fallbacks' densities.
    pub(crate) threshold: f64,
    pub(crate) reset_below: f64,
    pub(crate) cold_below: f64,
    /// The recovery's lowest pressure.
    pub(crate) p_min: f64,
    /// A failed recovery below `reset_below` keeps D ([`FailedRecovery::KeepDensity`]) instead of the atmosphere.
    pub(crate) keep_density: bool,
    /// The electron fraction of the state the functions act on (a tabulated EOS's third variable; unused by the
    /// others), and of the right state of a face's Riemann problem ([`Valencia::hlle`], [`Valencia::hllc`]) or of
    /// the cell above the face (the positivity limiter).
    pub(crate) ye: f64,
    pub(crate) ye_r: f64,
    /// The same for y = ln T (MeV): a table's states carry their temperature ([`crate::hydro::fluid_cells`]).
    pub(crate) lt: f64,
    pub(crate) lt_r: f64,
    /// The atmosphere's y = ln T at the point (a table's; [`Atmosphere::lt_at`]): the temperature of the
    /// atmosphere's pressure and of the cold recovery.
    pub(crate) atm_lt: f64,
    /// [`Atmosphere::cold_k`].
    pub(crate) cold_k: Option<f64>,
}

impl<'a> Valencia<'a> {
    /// The physics with the floor `rho_atm` and the default treatment of the atmosphere.
    #[cfg(test)]
    pub(crate) fn new(eos: &'a Eos, rho_atm: f64) -> Self {
        Atmosphere::default().valencia(eos, rho_atm)
    }

    pub(crate) fn atm_pressure(&self) -> f64 {
        // with a K given: a Γ-law gas's polytropic pressure
        if let (Some(k), Eos::GammaLaw(g)) = (self.cold_k, self.eos) {
            return k * crate::hydro::eos::pow(self.rho_atm, g.gamma);
        }
        // a cold atmosphere: for the Γ-law the polytropic pressure of the floor density with K = 100 would be
        // arbitrary, so a tiny fixed specific internal energy; a piecewise polytrope's cold pressure
        self.eos.atm_pressure_lt(self.rho_atm, self.atm_lt)
    }

    /// The same physics for the state (Y_e, ln T) = (`ye`, `lt`) (left), and (`ye_r`, `lt_r`) (right).
    #[inline]
    pub(crate) fn with_state(self, ye: f64, lt: f64, ye_r: f64, lt_r: f64) -> Self {
        Self { ye, ye_r, lt, lt_r, ..self }
    }

    /// The physics of the right state (its Y_e and T as the state's).
    #[inline]
    pub(crate) fn right(self) -> Self {
        Self { ye: self.ye_r, lt: self.lt_r, ..self }
    }

    pub(crate) fn to_cons(self, m: &Metric, q: &Prim5) -> Cons5 {
        let v = [q[1], q[2], q[3]];
        let vl = lower(&m.g, v);
        let v2: f64 = (0..3).map(|i| v[i] * vl[i]).sum();
        let w2 = 1.0 / (1.0 - v2);
        let h = self.eos.enthalpy_t(q[0], q[4], self.ye, self.lt);
        let rhw2 = q[0] * h * w2;
        let d = q[0] * w2.sqrt();
        [m.sqrtg * d, m.sqrtg * rhw2 * vl[0], m.sqrtg * rhw2 * vl[1], m.sqrtg * rhw2 * vl[2], m.sqrtg * (rhw2 - q[4] - d)]
    }

    /// Primitives from conserved variables (undensitized and reduced to the 1D problem: the
    /// magnitude of S fixes |v|, its direction v_i). Below the floor: atmosphere.
    // (since 0.9.3 the steppers call to_prim_path; kept as the plain form the tests and the documentation use)
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn to_prim(self, m: &Metric, u: &Cons5, guess: &Prim5) -> Result<Prim5, String> {
        self.to_prim_path(m, u, guess).map(|(q, _)| q)
    }

    /// [`Valencia::to_prim`], with the path the recovery took ([`crate::hydro::fluid_budget::Path`]; None: the plain
    /// recovery, nothing changed): the same operations, so the same primitives.
    pub(crate) fn to_prim_path(self, m: &Metric, u: &Cons5, guess: &Prim5) -> Result<(Prim5, Option<crate::hydro::fluid_budget::Path>), String> {
        use crate::hydro::fluid_budget::Path;
        let s = [u[1] / m.sqrtg, u[2] / m.sqrtg, u[3] / m.sqrtg];
        let (d, tau) = (u[0] / m.sqrtg, u[4] / m.sqrtg);
        // a state that is not finite (NaN from a flux or source, or a metric that is not finite) has no primitives:
        // an error, never the atmosphere or the cold recovery's NaN primitives (which would reach the spacetime as
        // its source); the callers' resets (inside and near a horizon, covered cells) still apply
        if !(d.is_finite() && tau.is_finite() && s.iter().all(|v| v.is_finite())) {
            return Err(format!("con2prim: the conserved variables are not finite (D = {d:e}, tau = {tau:e}, sqrt(gamma) = {})", m.sqrtg));
        }
        // cells near the floor are atmosphere (a factor 100 of margin keeps the recovery away from
        // the round-off regime τ ≪ D)
        if d <= self.threshold * self.rho_atm || tau <= 0.0 {
            let why = if d <= self.threshold * self.rho_atm { Path::Floor } else { Path::TauNonPositive };
            return Ok(([self.rho_atm, 0.0, 0.0, 0.0, self.atm_pressure()], Some(why)));
        }
        let su: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| m.gi[SYM[i][j]] * s[j]).sum());
        let smag = (0..3).map(|i| s[i] * su[i]).sum::<f64>().sqrt();
        // a state whose momentum exceeds its energy (|S| ≥ τ + D: faster than light, from truncation
        // error at a violent surface) has no primitives: cap |S| just below the limit, keeping its direction
        let lim = (1.0 - 1e-10) * (tau + d);
        let (smag, su) = if smag > lim {
            let f = lim / smag;
            (lim, [su[0] * f, su[1] * f, su[2] * f])
        } else {
            (smag, su)
        };
        // the cold recovery's speed when it is capped (then v^i = S^i v/|S|, else S^i/(τ + D + p) as before)
        let mut capped: Option<f64> = None;
        let mut cold: Option<Path> = None;
        let q1 = match self.eos.to_prim_with_floor_y(&crate::hydro::fluid::Cons { d, s: smag, tau }, guess[4], self.p_min, self.ye) {
            Ok(q) => q,
            // at low density (the star's surface layer) a failed recovery is reset to atmosphere;
            // inside the matter it is an error
            // or, with failed_recovery = "keep_density", corrected with D kept (reported as ResetBelow: the cell's
            // S and τ are then recomputed from these primitives, CellFluid::update_primitives)
            Err(_) if d < self.reset_below && self.keep_density => {
                let (rho, v, p) = self.kept_density(d, smag);
                if rho < self.rho_atm {
                    return Ok(([self.rho_atm, 0.0, 0.0, 0.0, self.atm_pressure()], Some(Path::Floor)));
                }
                let f = if smag > 0.0 { v / smag } else { 0.0 };
                return Ok(([rho, su[0] * f, su[1] * f, su[2] * f, p], Some(Path::ResetBelow)));
            }
            Err(_) if d < self.reset_below => return Ok(([self.rho_atm, 0.0, 0.0, 0.0, self.atm_pressure()], Some(Path::ResetBelow))),
            // a thin surface layer (up to 10⁶ ρ_atm) can be left by truncation error with less energy
            // than its motion needs (negative internal energy): no pressure fits. Cold recovery: the
            // atmosphere's specific internal energy, density and velocity from D and S
            // the same inside a collapse, where the lapse has fallen below COLLAPSED_LAPSE (deep inside the
            // apparent horizon: what happens there cannot reach the outside)
            Err(_) if d < self.cold_below || m.alpha < COLLAPSED_LAPSE => {
                cold = Some(if d < self.cold_below { Path::Cold } else { Path::ColdCollapsed });
                let p = self.eos.cold_recovery_pressure_lt(d, self.ye, self.atm_lt);
                let e = tau + d + p;
                // the speed at most that of Lorentz factor COLD_RECOVERY_MAX_LORENTZ (IllinoisGRMHD's
                // GAMMA_SPEED_LIMIT), the velocity too: a state that failed with |S| near τ + D would otherwise move
                // with W of hundreds or more (|S|/(τ + D + p) with p = (Γ − 1) D 10⁻⁶), and its stress-energy
                // ρhW² = D h W would exceed the cell's energy τ + D that many times, next to a young black hole
                let vmax = (1.0 - 1.0 / (COLD_RECOVERY_MAX_LORENTZ * COLD_RECOVERY_MAX_LORENTZ)).sqrt();
                let v = (smag / e).min(vmax);
                if smag / e > vmax {
                    capped = Some(v);
                }
                crate::hydro::fluid::Prim { rho: d * (1.0 - v * v).sqrt(), v, p }
            }
            Err(e) => return Err(format!("con2prim at D = {d:e}: {e}")),
        };
        if q1.rho < self.rho_atm {
            return Ok(([self.rho_atm, 0.0, 0.0, 0.0, self.atm_pressure()], Some(Path::Floor)));
        }
        let why = cold;
        if let Some(v) = capped {
            let f = v / smag;
            return Ok(([q1.rho, su[0] * f, su[1] * f, su[2] * f, q1.p], why));
        }
        // v^i = S^i / (τ + D + p)
        let e = tau + d + q1.p;
        Ok(([q1.rho, su[0] / e, su[1] / e, su[2] / e, q1.p], why))
    }

    /// The keep-density correction of a failed recovery ([`FailedRecovery::KeepDensity`]) with conserved density `d`
    /// and momentum |S| = `smag`: (ρ, |v|, p) with ρ = D/W, ε at its minimum (p the cold recovery's pressure at ρ),
    /// u = W v = |S|/(D h) (S = ρ h W² v = D h W v, τ not used: it is what was too small), W at most
    /// [`COLD_RECOVERY_MAX_LORENTZ`]. The GPU's `fl_kept_density`, the same operations.
    ///
    /// With a tabulated EOS at the cell's Y_e (`self.ye`, so that D Y_e is kept with D): ε(ρ, T_atm, Y_e) and
    /// p(ρ, T_atm, Y_e), the atmosphere's temperature that the cold recovery takes ([`Eos::cold_recovery_enthalpy_y`],
    /// [`Eos::cold_recovery_pressure_y`]; T_atm is `[fluid.eos] atm_temperature`, clamped to the table, default
    /// 0.01 MeV); the cell's ln T is then T_atm's ([`crate::hydro::fluid_cells`]). For the others the same operations as
    /// before (their Y_e unused).
    pub(crate) fn kept_density(self, d: f64, smag: f64) -> (f64, f64, f64) {
        let wmax = COLD_RECOVERY_MAX_LORENTZ;
        let (eos, ye, lt) = (self.eos, self.ye, self.atm_lt);
        let pressure = |rho: f64| eos.cold_recovery_pressure_lt(rho, ye, lt);
        let enthalpy = |rho: f64| eos.cold_recovery_enthalpy_lt(rho, ye, lt);
        let mut h = enthalpy(d);
        for _ in 0..KEEP_DENSITY_ITERATIONS {
            let u = smag / (d * h);
            let w = (1.0 + u * u).sqrt().min(wmax);
            let rho = d / w;
            h = enthalpy(rho);
        }
        let mut u = smag / (d * h);
        let mut w = (1.0 + u * u).sqrt();
        if w > wmax {
            w = wmax;
            u = (wmax * wmax - 1.0).sqrt();
        }
        let rho = d / w;
        (rho, u / w, pressure(rho))
    }

    /// Whether [`Valencia::to_prim`] caps |S| for the state `u` (|S| ≥ τ + D above the floor, with τ > 0): the same
    /// operations, for the budget's `momentum_cap` count (the cap acts whatever follows it: mostly a failed recovery,
    /// since a capped state needs W of order 10⁵).
    pub(crate) fn momentum_capped(self, m: &Metric, u: &Cons5) -> bool {
        let s = [u[1] / m.sqrtg, u[2] / m.sqrtg, u[3] / m.sqrtg];
        let (d, tau) = (u[0] / m.sqrtg, u[4] / m.sqrtg);
        if !(d.is_finite() && tau.is_finite() && s.iter().all(|v| v.is_finite())) || d <= self.threshold * self.rho_atm || tau <= 0.0 {
            return false;
        }
        let su: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| m.gi[SYM[i][j]] * s[j]).sum());
        let smag = (0..3).map(|i| s[i] * su[i]).sum::<f64>().sqrt();
        smag > (1.0 - 1e-10) * (tau + d)
    }

    pub(crate) fn mean(a: &Metric, b: &Metric) -> Metric {
        let av = |x: f64, y: f64| 0.5 * (x + y);
        let g: [f64; 6] = std::array::from_fn(|c| av(a.g[c], b.g[c]));
        Metric {
            g,
            gi: crate::spacetime::z4c::inverse(&g),
            sqrtg: crate::spacetime::z4c::det(&g).sqrt(),
            k: std::array::from_fn(|c| av(a.k[c], b.k[c])),
            alpha: av(a.alpha, b.alpha),
            beta: std::array::from_fn(|i| av(a.beta[i], b.beta[i])),
            dalpha: [0.0; 3],
            dbeta: [[0.0; 3]; 3],
            dg: [[0.0; 6]; 3],
        }
    }

    /// The metric at a face from the four cells about it along its axis, two on each side
    /// ([`FaceMetric::FourPoint`](crate::hydro::fluid_scheme::FaceMetric::FourPoint)).
    ///
    /// The cubic through values at −3/2, −1/2, 1/2 and 3/2 spacings has the value (−f₋₁ + 9f₀ + 9f₁ − f₂)/16 in the middle
    /// (Lagrange), with the error −(3/128) h⁴ f⁗ of Taylor's series; the mean of two has (1/8) h² f″. It is taken of
    /// the quantities Z4c evolves, α, β^i, χ = (det γ)^(−1/3) and γ̃_ij = χ γ_ij. K_ij, which no flux uses, is the mean.
    ///
    /// Four points can overshoot, two cannot: where the result is no metric (α ≤ 0, χ ≤ 0 or γ̃ not positive
    /// definite) this is [`Valencia::mean`].
    pub(crate) fn four_point(m: [&Metric; 4]) -> Metric {
        let mean = Valencia::mean(m[1], m[2]);
        let mid = |f: [f64; 4]| (9.0 * (f[1] + f[2]) - (f[0] + f[3])) / 16.0;
        let chi: [f64; 4] = std::array::from_fn(|k| crate::hydro::eos::pow(m[k].sqrtg, -2.0 / 3.0));
        let (alpha, x) = (mid(m.map(|m| m.alpha)), mid(chi));
        let gt: [f64; 6] = std::array::from_fn(|c| mid(std::array::from_fn(|k| chi[k] * m[k].g[c])));
        let minor = gt[0] * gt[3] - gt[1] * gt[1];
        // (written so that a value that is not a number also gives the mean)
        if !(alpha > 0.0 && x > 0.0 && gt[0] > 0.0 && minor > 0.0 && crate::spacetime::z4c::det(&gt) > 0.0) {
            return mean;
        }
        let g = gt.map(|v| v / x);
        Metric { g, gi: crate::spacetime::z4c::inverse(&g), sqrtg: crate::spacetime::z4c::det(&g).sqrt(), alpha, beta: std::array::from_fn(|i| mid(m.map(|m| m.beta[i]))), ..mean }
    }

    /// Flux of the conserved variables through a face normal to axis `a`, and the speeds.
    pub(crate) fn flux(&self, m: &Metric, q: &Prim5, a: usize) -> (Cons5, f64, f64) {
        let u = self.to_cons(m, q);
        let v = [q[1], q[2], q[3]];
        let vt = m.alpha * v[a] - m.beta[a];
        let mut f = [u[0] * vt, u[1] * vt, u[2] * vt, u[3] * vt, u[4] * vt];
        f[1 + a] += m.sqrtg * m.alpha * q[4];
        f[4] += m.sqrtg * m.alpha * q[4] * v[a];
        // characteristic speeds (Font et al.)
        let vl = lower(&m.g, v);
        let v2: f64 = (0..3).map(|i| v[i] * vl[i]).sum::<f64>().min(1.0 - 1e-15);
        let (_, c2) = self.eos.enthalpy_cs2_t(q[0], q[4], self.ye, self.lt);
        let c2 = c2.min(1.0);
        let gaa = m.gi[SYM[a][a]];
        let root = (c2 * (1.0 - v2) * (gaa * (1.0 - v2 * c2) - v[a] * v[a] * (1.0 - c2))).max(0.0).sqrt();
        let den = 1.0 - v2 * c2;
        let lm = m.alpha / den * (v[a] * (1.0 - c2) - root) - m.beta[a];
        let lp = m.alpha / den * (v[a] * (1.0 - c2) + root) - m.beta[a];
        (f, lm, lp)
    }

    /// Geometric source terms at a point.
    pub(crate) fn source(&self, m: &Metric, q: &Prim5, u: &Cons5) -> Cons5 {
        let v = [q[1], q[2], q[3]];
        let vl = lower(&m.g, v);
        let v2: f64 = (0..3).map(|i| v[i] * vl[i]).sum();
        let w2 = 1.0 / (1.0 - v2);
        let h = self.eos.enthalpy_t(q[0], q[4], self.ye, self.lt);
        let rhw2 = q[0] * h * w2;
        let sup = |j: usize, k: usize| rhw2 * v[j] * v[k] + q[4] * m.gi[SYM[j][k]];
        let (d, tau) = (u[0] / m.sqrtg, u[4] / m.sqrtg);
        let s = [u[1] / m.sqrtg, u[2] / m.sqrtg, u[3] / m.sqrtg];
        let mut out = [0.0; 5];
        for i in 0..3 {
            let mut v = -(tau + d) * m.dalpha[i];
            for k in 0..3 {
                v += s[k] * m.dbeta[i][k];
            }
            for j in 0..3 {
                for k in 0..3 {
                    v += 0.5 * m.alpha * sup(j, k) * m.dg[i][SYM[j][k]];
                }
            }
            out[1 + i] = m.sqrtg * v;
        }
        let mut st = 0.0;
        for j in 0..3 {
            for k in 0..3 {
                st += m.alpha * sup(j, k) * m.k[SYM[j][k]];
            }
            let sj: f64 = (0..3).map(|k| m.gi[SYM[j][k]] * s[k]).sum();
            st -= sj * m.dalpha[j];
        }
        out[4] = m.sqrtg * st;
        out
    }

}

/// The fluid and Z4c evolved together: at every stage the fluid takes the metric
/// of the current Z4c state and Z4c takes the fluid's stress-energy as its source; both advance
/// with the same TVD RK3 step.
pub struct FluidZ4c {
    pub grid: Z4cGrid,
    pub fluid: Fluid3d,
    pub params: crate::spacetime::z4c::Z4cParams,
    pub eps_ko: f64,
}

impl FluidZ4c {
    fn rates(&mut self) -> Result<(Vec<f64>, Vec<Cons5>), String> {
        self.fluid.refresh_metric(&self.grid);
        let u = self.fluid.u.clone();
        let kf = self.fluid.rhs(&u)?;
        self.grid.set_source(Some(std::sync::Arc::new(self.fluid.stress_energy())));
        let kz = self.grid.rhs(&self.params, self.eps_ko);
        Ok((kz, kf))
    }

    /// One TVD RK3 step of both.
    pub fn step(&mut self, dt: f64) -> crate::Result<()> {
        self.step_s(dt).map_err(crate::Error::numerics)
    }

    fn step_s(&mut self, dt: f64) -> Result<(), String> {
        self.fluid.stage_dt = dt;
        let (z0, u0) = (self.grid.raw().to_vec(), self.fluid.u.clone());
        let comb = |a: f64, x: &[f64], b: f64, y: &[f64], c: f64, k: &[f64], out: &mut [f64]| {
            for i in 0..out.len() {
                out[i] = a * x[i] + b * y[i] + c * k[i];
            }
        };
        let combf = |a: f64, x: &[Cons5], b: f64, y: &[Cons5], c: f64, k: &[Cons5]| -> Vec<Cons5> {
            x.iter().zip(y).zip(k).map(|((x, y), k)| std::array::from_fn(|v| a * x[v] + b * y[v] + c * k[v])).collect()
        };
        let (kz, kf) = self.rates()?;
        comb(1.0, &z0, 0.0, &z0, dt, &kz, self.grid.raw_mut());
        self.fluid.u = combf(1.0, &u0, 0.0, &u0, dt, &kf);
        let (z1, u1) = (self.grid.raw().to_vec(), self.fluid.u.clone());
        let (kz, kf) = self.rates()?;
        comb(0.75, &z0, 0.25, &z1, 0.25 * dt, &kz, self.grid.raw_mut());
        self.fluid.u = combf(0.75, &u0, 0.25, &u1, 0.25 * dt, &kf);
        let (z2, u2) = (self.grid.raw().to_vec(), self.fluid.u.clone());
        let (kz, kf) = self.rates()?;
        comb(1.0 / 3.0, &z0, 2.0 / 3.0, &z2, 2.0 / 3.0 * dt, &kz, self.grid.raw_mut());
        self.fluid.u = combf(1.0 / 3.0, &u0, 2.0 / 3.0, &u2, 2.0 / 3.0 * dt, &kf);
        self.grid.end_step(&self.params);
        self.fluid.refresh_metric(&self.grid);
        self.fluid.update_primitives()
    }
}

/// A TOV star in isotropic coordinates, with a polytropic equation of state p = K ρ^Γ or a cold piecewise
/// polytrope ([`crate::hydro::eos::PiecewisePolytrope`]).
pub struct Tov {
    /// The single polytrope's K and Γ (for a piecewise polytrope: its first piece's).
    pub k: f64,
    pub gamma: f64,
    /// The cold piecewise polytrope, if the star has one ([`Tov::solve_cold`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub cold: Option<crate::hydro::eos::PiecewisePolytrope>,
    /// The tabulated EOS, if the star is its β-equilibrated cold slice ([`Tov::solve_table`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub table: Option<&'static crate::hydro::eos::tabulated::Table>,
    /// The isentropic slice of a table, if the star is hot ([`Tov::solve_isentrope`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub isentrope: Option<std::sync::Arc<crate::hydro::eos::isentrope::Isentrope>>,
    /// Areal radius, mass, potential ν (α = e^ν), pressure; on a fine radial grid to the surface.
    r: Vec<f64>,
    rbar: Vec<f64>,
    nu: Vec<f64>,
    p: Vec<f64>,
    pub mass: f64,
    pub radius: f64,
    pub radius_isotropic: f64,
    /// Rest (baryon) mass ∫ ρ √γ u^t α d³x = ∫ 4π r² ρ / √(1 − 2m/r) dr.
    pub rest_mass: f64,
}

impl Tov {
    /// Integrate the TOV equations from the centre with density `rho_c` (RK4 in areal radius),
    /// then the isotropic radius r̄: d ln r̄ / dr = 1/(r √(1 − 2m/r)), matched to Schwarzschild outside.
    ///
    /// Panics unless K, Γ − 1 and `rho_c` are positive: there is no such star (its mass was not a number).
    pub fn solve(k: f64, gamma: f64, rho_c: f64) -> Self {
        fn eos_e(p: f64, k: f64, gamma: f64) -> f64 {
            let rho = (p / k).powf(1.0 / gamma);
            rho + p / (gamma - 1.0) // total energy density e = ρ(1 + ε)
        }
        assert!(k > 0.0 && k.is_finite() && gamma > 1.0 && gamma.is_finite(), "a TOV star needs K > 0 and Gamma > 1 (K = {k}, Gamma = {gamma})");
        Self::central_density(rho_c, None);
        let p_c = k * rho_c.powf(gamma);
        Self::integrate(k, gamma, None, rho_c, p_c, |p| eos_e(p, k, gamma), |p| (p / k).powf(1.0 / gamma))
    }

    /// The star of a cold piecewise polytrope with central density `rho_c` (G = c = M_sun = 1).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn solve_cold(cold: &crate::hydro::eos::PiecewisePolytrope, rho_c: f64) -> Self {
        Self::central_density(rho_c, None);
        let p_c = cold.pressure(rho_c);
        Self::integrate(cold.k[0], cold.gamma[0], Some(*cold), rho_c, p_c, |p| cold.energy_density_of_p(p), |p| cold.rho_of_p(p))
    }

    /// The star of the equation of state `eos` (its cold part for a [`crate::hydro::eos::Eos::Hybrid`], the polytrope
    /// p = K ρ^Γ with the given `k` for the Γ-law) with central density `rho_c`. Panics unless `rho_c` is positive and, for
    /// a table, inside it: beyond its ends the table gives the pressure of its last density, another star's.
    pub fn solve_eos(eos: &crate::hydro::eos::Eos, k: f64, rho_c: f64) -> Self {
        match eos {
            crate::hydro::eos::Eos::GammaLaw(g) => Self::solve(k, g.gamma, rho_c),
            crate::hydro::eos::Eos::Hybrid(h) => Self::solve_cold(&h.cold, rho_c),
            crate::hydro::eos::Eos::Tabulated(t) => Self::solve_table(t.table, rho_c),
        }
    }

    /// The star of a tabulated EOS's cold slice in β-equilibrium (temperature T_cold, Y_e^β(ρ): see
    /// [`crate::hydro::eos::tabulated`]) with central density `rho_c`.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn solve_table(table: &'static crate::hydro::eos::tabulated::Table, rho_c: f64) -> Self {
        Self::central_density(rho_c, Some((table.ranges()[0], &table.source)));
        let p_c = table.cold_pressure(rho_c);
        let mut s = Self::integrate(0.0, 0.0, None, rho_c, p_c, |p| {
            let rho = table.cold_rho_of_p(p);
            rho * (1.0 + table.cold_eps(rho))
        }, |p| table.cold_rho_of_p(p));
        s.table = Some(table);
        s
    }

    /// The hot star of an isentropic slice of a table ([`crate::hydro::eos::isentrope`]: constant entropy and Y_e) with
    /// central density `rho_c`. The surface is where the density falls to `rho_surface` (the pressure to the slice's
    /// pressure there; below the slice's lowest density: its lowest density). A hot slice's pressure does not vanish
    /// within a table, so the surface is a choice. Radial step `dr` (the cold solvers' is 10⁻⁴; hot stars are hundreds
    /// of kilometres across).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn solve_isentrope(ise: std::sync::Arc<crate::hydro::eos::isentrope::Isentrope>, rho_c: f64, rho_surface: f64, dr: f64) -> Self {
        Self::central_density(rho_c, Some((ise.rho_range(), &ise.source)));
        let p_c = ise.pressure(rho_c);
        let p_stop = ise.pressure(rho_surface.max(ise.rho_range().0));
        let mut s = Self::integrate_to(0.0, 0.0, None, rho_c, p_c, |p| ise.energy_density_of_p(p), |p| ise.rho_of_p(p), dr, p_stop);
        s.isentrope = Some(ise);
        s
    }

    /// Refuse a central density that no star has, or that lies outside the table `within` (its range and name).
    fn central_density(rho_c: f64, within: Option<((f64, f64), &str)>) {
        assert!(rho_c > 0.0 && rho_c.is_finite(), "a TOV star needs a positive central density (rho_c = {rho_c})");
        if let Some(((lo, hi), name)) = within {
            // (a hair more, for densities converted from other units)
            assert!(rho_c >= lo * (1.0 - 1e-12) && rho_c <= hi * (1.0 + 1e-12), "the central density {rho_c:e} lies outside the table {name} ({lo:e} to {hi:e})");
        }
    }

    /// The total energy density ρ(1 + ε) at rest-mass density ρ and pressure p of the star (the matter of an XCTS
    /// solve).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn energy_density(&self, rho0: f64, p: f64) -> f64 {
        if let Some(ise) = &self.isentrope {
            return ise.energy_density(rho0);
        }
        if let Some(t) = self.table {
            return rho0 * (1.0 + t.cold_eps(rho0));
        }
        match &self.cold {
            None => rho0 + p / (self.gamma - 1.0),
            Some(c) => rho0 * (1.0 + c.cold(rho0).1),
        }
    }

    /// The equation of state in words.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn describe_eos(&self) -> String {
        if let Some(ise) = &self.isentrope {
            return format!("tabulated {} (isentropic slice s = {} kB/baryon, Ye = {})", ise.source, ise.s, ise.ye);
        }
        if let Some(t) = self.table {
            return format!("tabulated {} (cold slice T = {} MeV, beta-equilibrium)", t.source, t.t_cold);
        }
        match &self.cold {
            None => format!("K = {}, Gamma = {}", self.k, self.gamma),
            Some(c) => format!("piecewise polytrope ({} pieces)", c.n),
        }
    }

    /// The TOV integration with the total energy density e(p) and the rest-mass density ρ(p) of the cold EOS.
    fn integrate(k: f64, gamma: f64, cold: Option<crate::hydro::eos::PiecewisePolytrope>, rho_c: f64, p_c: f64, eos_e: impl Fn(f64) -> f64, rho_of: impl Fn(f64) -> f64) -> Self {
        Self::integrate_to(k, gamma, cold, rho_c, p_c, eos_e, rho_of, 1e-4, 0.0)
    }

    /// [`Tov::integrate`] with the radial step `dr`, ending where the pressure falls to `p_stop` (0: to zero or to
    /// 10⁻¹⁴ p_c, the cold stars').
    #[allow(clippy::too_many_arguments)]
    fn integrate_to(k: f64, gamma: f64, cold: Option<crate::hydro::eos::PiecewisePolytrope>, rho_c: f64, p_c: f64, eos_e: impl Fn(f64) -> f64, rho_of: impl Fn(f64) -> f64, dr: f64, p_stop: f64) -> Self {
        let rhs = |r: f64, y: [f64; 5]| -> [f64; 5] {
            // y = (m, p, ν, ln(r̄/r), rest mass); ln(r̄/r) rather than ln r̄, whose derivative 1/r is singular at
            // the centre (its first RK4 steps were off by 10⁻³, which put a kink into ψ⁴ at the central point)
            let (m, p) = (y[0], y[1].max(0.0));
            let e = eos_e(p);
            let dm = 4.0 * std::f64::consts::PI * r * r * e;
            let dnu = (m + 4.0 * std::f64::consts::PI * r * r * r * p) / (r * (r - 2.0 * m));
            let dp = -(e + p) * dnu;
            let dln = (1.0 / (1.0 - 2.0 * m / r).sqrt() - 1.0) / r;
            // rest mass: ∫ 4π r² ρ / √(1 − 2m/r) dr (each component integrates independently)
            let dm0 = 4.0 * std::f64::consts::PI * r * r * rho_of(p) / (1.0 - 2.0 * m / r).sqrt();
            [dm, dp, dnu, dln, dm0]
        };
        // start a little off the centre with the series m ≈ 4π e_c r³/3
        let r0 = dr;
        let e_c = eos_e(p_c);
        let mut y = [4.0 / 3.0 * std::f64::consts::PI * e_c * r0 * r0 * r0, p_c, 0.0, 0.0, 4.0 / 3.0 * std::f64::consts::PI * rho_c * r0 * r0 * r0];
        let mut r = r0;
        let (mut rs, mut rbs, mut nus, mut ps) = (vec![0.0], vec![0.0], vec![0.0], vec![p_c]);
        while y[1] > 1e-14 * p_c {
            let k1 = rhs(r, y);
            let y2: [f64; 5] = std::array::from_fn(|i| y[i] + 0.5 * dr * k1[i]);
            let k2 = rhs(r + 0.5 * dr, y2);
            let y3: [f64; 5] = std::array::from_fn(|i| y[i] + 0.5 * dr * k2[i]);
            let k3 = rhs(r + 0.5 * dr, y3);
            let y4: [f64; 5] = std::array::from_fn(|i| y[i] + dr * k3[i]);
            let k4 = rhs(r + dr, y4);
            let next: [f64; 5] = std::array::from_fn(|i| y[i] + dr / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
            if next[1] <= p_stop {
                break;
            }
            y = next;
            r += dr;
            rs.push(r);
            rbs.push(y[3]);
            nus.push(y[2]);
            ps.push(y[1]);
        }
        let (mass, radius) = (y[0], r);
        // match: outside, r̄ = (r − M + √(r² − 2Mr))/2 and e^{2ν} = 1 − 2M/r
        let rbar_s = 0.5 * (radius - mass + (radius * radius - 2.0 * mass * radius).sqrt());
        let shift_ln = (rbar_s / radius).ln() - y[3];
        let shift_nu = 0.5 * (1.0 - 2.0 * mass / radius).ln() - y[2];
        let rbar: Vec<f64> = rbs.iter().zip(&rs).map(|(l, r)| r * (l + shift_ln).exp()).collect();
        let nu: Vec<f64> = nus.iter().map(|v| v + shift_nu).collect();
        Self { k, gamma, cold, table: None, isentrope: None, r: rs, rbar, nu, p: ps, mass, radius, radius_isotropic: rbar_s, rest_mass: y[4] }
    }

    /// Tags for adaptive refinement: a matter model asks for finer boxes over its surface, the
    /// points within `width` of the isotropic radius (where the density falls to the atmosphere and the
    /// fluid's error is largest). The star is centred on the origin.
    pub fn surface_tags(&self, width: f64) -> impl crate::mesh::refinement_tree::RefinementTagger + use<> {
        let radius = self.radius_isotropic;
        move |_level: usize, x: [f64; 3], _h: f64| ((x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt() - radius).abs() <= width
    }

    /// ADM data (γ_ij, K_ij = 0, α, β = 0) and the primitives at isotropic position x.
    pub fn at(&self, x: [f64; 3]) -> (([f64; 6], [f64; 6], f64, [f64; 3]), Prim5) {
        let rb = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let (r, nu, p) = if rb >= self.radius_isotropic {
            // Schwarzschild in isotropic coordinates
            let psi = 1.0 + self.mass / (2.0 * rb);
            let r = rb * psi * psi;
            (r, 0.5 * (1.0 - 2.0 * self.mass / r).ln(), 0.0)
        } else {
            // interpolate the interior tables in r̄ (linear; the radial grid is fine)
            let i = self.rbar.partition_point(|&v| v < rb).clamp(1, self.rbar.len() - 1);
            let w = (rb - self.rbar[i - 1]) / (self.rbar[i] - self.rbar[i - 1]).max(1e-300);
            let lerp = |a: &[f64]| a[i - 1] + w * (a[i] - a[i - 1]);
            (lerp(&self.r), lerp(&self.nu), lerp(&self.p).max(0.0))
        };
        let psi4 = if rb > 0.0 { (r / rb).powi(2) } else { (self.r[1] / self.rbar[1]).powi(2) };
        let rho = match (&self.cold, self.table) {
            _ if self.isentrope.is_some() => if p > 0.0 { self.isentrope.as_ref().map_or(0.0, |i| i.rho_of_p(p)) } else { 0.0 },
            (_, Some(t)) => if p > 0.0 { t.cold_rho_of_p(p) } else { 0.0 },
            (None, None) => (p / self.k).powf(1.0 / self.gamma),
            (Some(c), None) => c.rho_of_p(p),
        };
        (([psi4, 0.0, 0.0, psi4, 0.0, psi4], [0.0; 6], nu.exp(), [0.0; 3]), [rho, 0.0, 0.0, 0.0, p])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hydro::eos::GammaLaw;
    use crate::spacetime::z4c_grid::Z4cBoundary;

    /// A central density that no star has, or that a table does not hold, is refused: the star's mass was not a number, or
    /// it was the star of the table's last density.
    #[test]
    fn a_central_density_that_no_star_has_is_refused() {
        use crate::hydro::eos::tabulated::{model::IdealModel, synthetic, Table};
        let said = |f: &(dyn Fn() + std::panic::RefUnwindSafe)| *std::panic::catch_unwind(f).unwrap_err().downcast::<String>().unwrap();
        for rho_c in [0.0, -1e-3, f64::NAN, f64::INFINITY] {
            assert!(said(&|| drop(Tov::solve(100.0, 2.0, rho_c))).contains("positive central density"), "{rho_c}");
        }
        assert!(said(&|| drop(Tov::solve(-1.0, 2.0, 1e-3))).contains("K > 0") && said(&|| drop(Tov::solve(100.0, 1.0, 1e-3))).contains("Gamma > 1"));
        let t: &'static Table = Box::leak(Box::new(synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [61, 5, 7], 1e-3)));
        assert!(said(&|| drop(Tov::solve_table(t, 0.02))).contains("outside the table"));
        assert!(Tov::solve_table(t, 1.28e-3).mass > 1.0);
    }

    /// The classic test star (K = 100, Γ = 2, ρ_c = 1.28e-3): gravitational mass ≈ 1.400 and areal
    /// radius ≈ 9.59 (in units G = c = M_sun = 1).
    #[test]
    fn tov_mass_and_radius() {
        let t = Tov::solve(100.0, 2.0, 1.28e-3);
        println!("TOV: M = {:.4}, R = {:.4} (areal), {:.4} (isotropic)", t.mass, t.radius, t.radius_isotropic);
        assert!((t.mass - 1.400).abs() < 0.005, "M = {}", t.mass);
        assert!((t.radius - 9.59).abs() < 0.05, "R = {}", t.radius);
    }

    /// The SLy star sequence against Read, Lackey, Owen & Friedman 2009 (PRD 79, 124032, Table III): the maximum mass
    /// and the areal radius of a 1.4 M_sun star of their four-parameter fit (SLy crust of their Table II, log p₁ =
    /// 34.384, Γ = 3.005, 2.988, 2.851). The table lists the tabulated SLy's M_max = 2.049 M_sun and R_1.4 = 11.736 km
    /// and the fit's differences, +0.02 % and −0.21 %: the fit's own values are 2.0494 M_sun and 11.711 km, which the
    /// TOV solve with our units (G = c = M_sun = 1) must give. The same for AP4 (APR4): 2.213 − 1.08 % and
    /// 11.428 km − 0.90 %.
    #[test]
    fn sly_mass_and_radius_match_read_et_al() {
        use crate::hydro::eos::{PiecewisePolytrope, READ_FITS, LENGTH_UNIT_CGS};
        for name in ["sly", "apr4"] {
            let eos = PiecewisePolytrope::builtin(name).unwrap();
            let f = READ_FITS.iter().find(|f| f.name == name).unwrap();
            let [m_tab, m_pc, r_tab, r_pc] = [f.m_max, f.m_max_fit_pc, f.r14_km, f.r14_fit_pc];
            let (m_fit, r_fit) = (m_tab * (1.0 + m_pc / 100.0), r_tab * (1.0 + r_pc / 100.0));
            let mass = |rc: f64| Tov::solve_cold(&eos, rc).mass;
            // the maximum mass: golden-section search in ln ρ_c
            let (mut a, mut b) = ((1e-3f64).ln(), (1e-2f64).ln());
            let g = 0.5 * (5f64.sqrt() - 1.0);
            for _ in 0..30 {
                let (c, d) = (b - g * (b - a), a + g * (b - a));
                if mass(c.exp()) > mass(d.exp()) { b = d } else { a = c }
            }
            let rc_max = (0.5 * (a + b)).exp();
            let m_max = mass(rc_max);
            // the 1.4 M_sun star: bisection on the stable branch
            let (mut lo, mut hi) = (1e-4f64, rc_max);
            for _ in 0..40 {
                let mid = (lo * hi).sqrt();
                if mass(mid) < 1.4 { lo = mid } else { hi = mid }
            }
            let t = Tov::solve_cold(&eos, (lo * hi).sqrt());
            let r_km = t.radius * LENGTH_UNIT_CGS / 1e5;
            println!(
                "{name}: M_max = {m_max:.4} M_sun at rho_c = {rc_max:.4e} ({:.3e} g/cm^3), Read et al. fit {m_fit:.4} ({:+.2} %); R(1.4) = {r_km:.3} km (M = {:.4}, rho_c = {:.4e}), fit {r_fit:.3} km ({:+.2} %)",
                rc_max * crate::hydro::eos::DENSITY_UNIT_CGS,
                100.0 * (m_max / m_fit - 1.0),
                t.mass,
                (lo * hi).sqrt(),
                100.0 * (r_km / r_fit - 1.0)
            );
            assert!((m_max / m_fit - 1.0).abs() < 0.002, "{name}: M_max {m_max} vs {m_fit}");
            assert!((r_km / r_fit - 1.0).abs() < 0.002, "{name}: R_1.4 {r_km} vs {r_fit}");
        }
    }

    /// The star on its own fixed spacetime (Cowling): it stays in equilibrium (central density within a
    /// few per cent at this coarse resolution) and the rest mass is conserved while no matter leaves.
    #[test]
    #[ignore = "a few minutes; run with --ignored"]
    fn tov_star_stays_in_equilibrium_in_cowling() {
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        let (n, h) = (49, 0.5);
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|x| tov.at(x).0);
        let eos = GammaLaw { gamma: 2.0 };
        let mut f = Fluid3d::new(&g, FluidOptions::new(eos, 1e-10), |x| tov.at(x).1);
        let (rho0, m0) = (f.central_density(), f.rest_mass());
        // the published rest mass of this star is 1.506 (Font et al. 2002); 1% at this coarse grid
        assert!((m0 / 1.506 - 1.0).abs() < 0.01, "rest mass {m0}");
        let dt = 0.25 * h;
        let mut maxdev = 0.0f64;
        for s in 1..=(20.0 / dt) as usize {
            f.step(dt).unwrap();
            if s % 8 == 0 {
                maxdev = maxdev.max((f.central_density() / rho0 - 1.0).abs());
            }
        }
        let m1 = f.rest_mass();
        println!("TOV Cowling to t = 20: max |ρ_c/ρ_c(0) − 1| = {maxdev:.3e}, rest mass {m0:.5} → {m1:.5}");
        assert!(maxdev < 0.05, "central density drifts by {maxdev}");
        assert!((m1 / m0 - 1.0).abs() < 1e-3, "rest mass {m0} → {m1}");
    }

    /// The star with its spacetime evolving (fluid and Z4c coupled): it stays in equilibrium, the
    /// lapse at the centre holds its TOV value, and the rest mass is conserved.
    #[test]
    #[ignore = "a few minutes; run with --ignored"]
    fn tov_star_stays_in_equilibrium_with_z4c() {
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        // the grid can be refined from outside for the convergence check: NR_TOV_N, NR_TOV_H
        let n: usize = std::env::var("NR_TOV_N").ok().and_then(|v| v.parse().ok()).unwrap_or(49);
        let h: f64 = std::env::var("NR_TOV_H").ok().and_then(|v| v.parse().ok()).unwrap_or(0.5);
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|x| tov.at(x).0);
        let eos = GammaLaw { gamma: 2.0 };
        let fluid = Fluid3d::new(&g, FluidOptions::new(eos, 1e-10), |x| tov.at(x).1);
        let c = (n - 1) / 2;
        let alpha0 = g.get(c, c, c, crate::spacetime::z4c::Z_ALPHA);
        let mut fz = FluidZ4c { grid: g, fluid, params: crate::spacetime::z4c::Z4cParams::default(), eps_ko: 0.1 };
        let (rho0, m0) = (fz.fluid.central_density(), fz.fluid.rest_mass());
        let dt = 0.25 * h;
        let (mut maxdev, mut maxda) = (0.0f64, 0.0f64);
        for s in 1..=(20.0 / dt) as usize {
            fz.step(dt).unwrap();
            if s % 8 == 0 {
                maxdev = maxdev.max((fz.fluid.central_density() / rho0 - 1.0).abs());
                maxda = maxda.max((fz.grid.get(c, c, c, crate::spacetime::z4c::Z_ALPHA) / alpha0 - 1.0).abs());
            }
        }
        let m1 = fz.fluid.rest_mass();
        println!("TOV with Z4c (n = {n}, h = {h}) to t = 20: max |ρ_c/ρ_c(0) − 1| = {maxdev:.3e}, max |α_c/α_c(0) − 1| = {maxda:.3e} (α_c(0) = {alpha0:.4}), rest mass {m0:.5} → {m1:.5}");
        assert!(maxdev < 0.05, "central density drifts by {maxdev}");
        assert!(maxda < 0.05, "central lapse drifts by {maxda}");
        assert!((m1 / m0 - 1.0).abs() < 1e-3, "rest mass {m0} → {m1}");
    }

    /// The unstable star U0 (ρ_c = 7.993e-3, central lapse 0.27) coupled to Z4c on a coarse grid, with the given
    /// excision lapse and radius.
    fn unstable_star(excision_lapse: f64, excision_radius: f64) -> FluidZ4c {
        let tov = Tov::solve(100.0, 2.0, 7.993e-3);
        let (n, h) = (25, 0.5);
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|x| tov.at(x).0);
        let mut fluid = Fluid3d::new(&g, FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1);
        fluid.excision_lapse = excision_lapse;
        fluid.excision_radius = excision_radius;
        FluidZ4c { grid: g, fluid, params: crate::spacetime::z4c::Z4cParams::default(), eps_ko: 0.1 }
    }

    /// Hydro-excision that never acts changes nothing, to the last bit: the star with a lapse everywhere above
    /// the threshold evolves exactly as with the excision off, and does not report it.
    #[test]
    fn excision_that_never_acts_changes_nothing() {
        let (mut a, mut b) = (unstable_star(0.0, 0.0), unstable_star(DEFAULT_EXCISION_LAPSE, 100.0));
        for _ in 0..4 {
            a.step(0.125).unwrap();
            b.step(0.125).unwrap();
        }
        let bits = |f: &FluidZ4c| f.fluid.u.iter().chain(&f.fluid.q).flatten().chain(f.grid.raw()).map(|v| v.to_bits()).collect::<Vec<_>>();
        assert!(!b.fluid.excised, "the lapse stays above 0.2 here");
        assert!(bits(&a) == bits(&b), "the excision changed a run in which it never acts");
    }

    /// Where the lapse is below the excision lapse within the excision radius the fluid is held at the
    /// atmosphere at rest (primitive and conserved variables), and the fluid reports that the excision acted;
    /// outside the radius it is not touched. Here the threshold 0.6 is put far above the star's central lapse
    /// (0.27) so that it acts at once, within a radius 0.8 (smaller than the region where the lapse is below 0.6).
    #[test]
    fn excision_holds_the_fluid_at_the_atmosphere_where_the_lapse_is_low() {
        let mut fz = unstable_star(0.6, 0.8);
        for _ in 0..4 {
            fz.step(0.125).unwrap();
        }
        assert!(fz.fluid.excised);
        let n = fz.grid.n();
        let atm = [1e-10, 0.0, 0.0, 0.0, fz.fluid.atm_pressure()];
        let (mut inside, mut low_lapse_outside) = (0, 0);
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let p = fz.fluid.idx(ix, iy, iz);
                    let x = fz.grid.point(ix, iy, iz);
                    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                    if fz.fluid.metric[p].alpha < 0.6 && r < 0.8 {
                        inside += 1;
                        assert_eq!(fz.fluid.q[p], atm, "at ({ix}, {iy}, {iz})");
                        assert!(fz.fluid.u[p][0] < 1e-8 && fz.fluid.u[p][1..4].iter().all(|s| *s == 0.0));
                    } else if fz.fluid.metric[p].alpha < 0.6 {
                        low_lapse_outside += 1;
                        assert!(fz.fluid.q[p][0] > 1e-6, "matter outside the radius was held at the atmosphere at ({ix}, {iy}, {iz})");
                    }
                }
            }
        }
        println!("excision at alpha < 0.6, r < 0.8: {inside} points held at the atmosphere; {low_lapse_outside} points with alpha < 0.6 outside r = 0.8 not held");
        assert!(inside > 0 && low_lapse_outside > 0);
    }

    /// Inside the excision radius a failed recovery is repaired to the atmosphere (here a NaN state at the centre,
    /// with the lapse above the excision lapse); outside it a failed recovery stays an error, which names the point.
    #[test]
    fn excision_repairs_failed_recoveries_inside_the_horizon_only() {
        let nan_at = |fz: &mut FluidZ4c, i: usize| {
            let n = fz.grid.n();
            let c = (n - 1) / 2;
            let p = fz.fluid.idx(c + i, c, c);
            fz.fluid.u[p] = [f64::NAN; 5];
        };
        let mut fz = unstable_star(0.1, 0.8);
        nan_at(&mut fz, 0);
        fz.step(0.125).unwrap();
        assert!(fz.fluid.excised);
        assert!(fz.fluid.u.iter().chain(&fz.fluid.q).flatten().all(|v| v.is_finite()));
        let mut fz = unstable_star(0.1, 0.8);
        nan_at(&mut fz, 2);
        let e = fz.step(0.125).unwrap_err();
        println!("{e}");
        assert!(e.contains("at (1.000, 0.000, 0.000), lapse"), "{e}");
    }

    /// The higher-order schemes (roadmap 5d) on the standard star, one level, Cowling (n = 41, h = 0.5, to t = 5):
    /// the largest |ρ_c(t)/ρ_c(0) − 1| and the rest mass, against the default MC–HLLE at the same resolution; with
    /// the positivity limiter D stays positive at every point and step (the star's surface and the atmosphere). The
    /// numbers are in the guide (fluids.md). About four minutes in release.
    #[test]
    #[ignore = "about four minutes; run with --ignored"]
    fn tov_star_with_the_higher_order_schemes() {
        use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        let (n, h, t_end) = (41, 0.5, 5.0);
        let run = |scheme: FluidScheme| {
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| tov.at(x).0);
            let mut f = Fluid3d::new(&g, FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_scheme(scheme), |x| tov.at(x).1);
            let (rho0, m0) = (f.central_density(), f.rest_mass());
            let dt = 0.25 * h;
            let (mut dev, mut dmin) = (0.0f64, f64::INFINITY);
            for _ in 0..(t_end / dt).round() as usize {
                f.step(dt).unwrap();
                dev = dev.max((f.central_density() / rho0 - 1.0).abs());
                dmin = dmin.min(f.u.iter().map(|u| u[0]).fold(f64::INFINITY, f64::min));
            }
            (dev, m0, f.rest_mass(), dmin)
        };
        let mut results = Vec::new();
        for (rec, riemann, pp) in [
            (Reconstruction::Mc, Riemann::Hlle, false),
            (Reconstruction::Mc, Riemann::Hllc, true),
            (Reconstruction::WenoZ, Riemann::Hllc, true),
            (Reconstruction::Ppm, Riemann::Hllc, true),
            (Reconstruction::Mp5, Riemann::Hllc, true),
        ] {
            let scheme = FluidScheme { reconstruction: rec, riemann, positivity: pp, ..FluidScheme::default() };
            let (dev, m0, m1, dmin) = run(scheme);
            println!("TOV Cowling, one level n = {n}, h = {h}, to t = {t_end}, {}+{}{}: max |ρ_c/ρ_c(0) − 1| = {dev:.3e}, rest mass {m0:.6} → {m1:.6} ({:.1e}), min D {dmin:.3e}", rec.name(), riemann.name(), if pp { "+pp" } else { "" }, m1 / m0 - 1.0);
            assert!(dev < 0.05 && (m1 / m0 - 1.0).abs() < 1e-3, "{dev} {m0} {m1}");
            if pp {
                assert!(dmin > 0.0, "D reached {dmin}");
            }
            results.push(dev);
        }
        // WENO-Z and MP5 keep the centre closer to equilibrium than MC at the same spacing
        assert!(results[2] < results[0] && results[4] < results[0], "{results:?}");
    }

    /// On flat space a 3D shock tube along x agrees with the 1D solver.
    #[test]
    fn flat_shock_tube_matches_one_dimension() {
        let (n, h) = (41, 0.025);
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
        let eos = GammaLaw { gamma: 5.0 / 3.0 };
        let left = |x: [f64; 3]| if x[0] < 0.0 { [10.0, 0.0, 0.0, 0.0, 13.33] } else { [1.0, 0.0, 0.0, 0.0, 1e-6] };
        let mut f = Fluid3d::new(&g, FluidOptions::new(eos, 1e-12), left);
        let dt = 0.25 * h;
        for _ in 0..40 {
            f.step(dt).unwrap();
        }
        let c = (n - 1) / 2;
        let mut one = crate::hydro::fluid::Fluid1d::new(eos, h, false, (0..n).map(|i| { let q = left(g.point(i, c, c)); crate::hydro::fluid::Prim { rho: q[0], v: q[1], p: q[4] } }).collect());
        for _ in 0..40 {
            one.step(dt).unwrap();
        }
        let mut diff = 0.0f64;
        for i in 8..n - 8 {
            diff = diff.max((f.q[f.idx(i, c, c)][0] - one.q[i].rho).abs() / 10.0);
        }
        println!("3D vs 1D shock tube: max relative density difference {diff:.2e}");
        assert!(diff < 1e-6, "{diff}");
    }

    /// The atmosphere's profile (GRHydro's fall-off): the floor itself within r₀, (r₀/r)ⁿ of it outside, about the
    /// origin; no profile: the floor everywhere. The default treatment is that of the releases before 0.9: the
    /// threshold 100 and the fallbacks at 10⁴ and 10⁶ ρ_atm.
    #[test]
    fn atmosphere_profile_and_defaults() {
        let a = Atmosphere { profile: Some((10.0, 3.0)), ..Atmosphere::default() };
        assert_eq!(a.rho_at(1e-12, [3.0, -4.0, 5.0]), 1e-12);
        assert_eq!(a.rho_at(1e-12, [0.0, 0.0, 10.0]), 1e-12);
        for (x, want) in [([20.0, 0.0, 0.0], 1e-12 / 8.0), ([0.0, -30.0, 40.0], 1e-12 / 125.0), ([1000.0, 0.0, 0.0], 1e-18)] {
            let got = a.rho_at(1e-12, x);
            assert!((got / want - 1.0).abs() < 1e-13, "{x:?}: {got:e} against {want:e}");
        }
        assert_eq!(Atmosphere::default().rho_at(1e-12, [1000.0, 0.0, 0.0]), 1e-12);
        let eos = Eos::from(GammaLaw { gamma: 2.0 });
        let v = Valencia::new(&eos, 1e-10);
        assert_eq!((v.threshold, v.reset_below, v.cold_below), (100.0, 1e4 * 1e-10, 1e6 * 1e-10));
        assert!(Atmosphere::default().is_default() && !a.is_default());
        assert_eq!(a.gpu_params(), [100.0, -1.0, -1.0, 10.0, 3.0, -1.0, 0.0, -1.0, -1.0]);
        // 0.10: the fall-off bounded below (Wen et al. 2026, eq. 4): unchanged until it reaches the floor, the floor
        // beyond; without a table the temperature is the EOS's everywhere
        let b = Atmosphere { rho_floor: Some(1e-15), temperature_power: Some(0.4), ..a };
        assert_eq!(b.rho_at(1e-12, [3.0, -4.0, 5.0]), 1e-12);
        assert_eq!(b.rho_at(1e-12, [20.0, 0.0, 0.0]), a.rho_at(1e-12, [20.0, 0.0, 0.0]));
        assert_eq!(b.rho_at(1e-12, [1000.0, 0.0, 0.0]), 1e-15);
        assert_eq!(b.lt_at(&eos, [1000.0, 0.0, 0.0]), eos.atm_lt());
        assert_eq!(b.gpu_params()[7..], [1e-15, 0.4]);
        assert!(format!("{b:?}").contains("rho_floor: 1e-15, temperature_power: 0.4") && !format!("{a:?}").contains("rho_floor"));
    }

    /// The paths of the rest-mass budget (`crate::hydro::fluid_budget::Path`) that `Valencia::to_prim_path` reports, with
    /// the benchmark's fallbacks, on flat space; the primitives are computationally equivalent (identical to the last
    /// bit) to those of `to_prim`.
    #[test]
    fn the_recovery_names_its_path() {
        use crate::hydro::fluid_budget::Path;
        let eos = Eos::from(GammaLaw { gamma: 2.0 });
        let flat = Metric { g: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0], gi: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0], sqrtg: 1.0, k: [0.0; 6], alpha: 1.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] };
        let collapsed = Metric { alpha: 0.1, ..flat };
        let atm = Atmosphere { reset_below: Some(1e-6), cold_below: Some(1e-4), ..Atmosphere::default() };
        let v = atm.valencia(&eos, 1e-10);
        let guess = [1e-3, 0.0, 0.0, 0.0, 1e-4];
        let bad = |d: f64| [d, 10.0 * d, 0.0, 0.0, d];
        let cases: Vec<(&str, Metric, Cons5, Option<Path>)> = vec![
            ("regular", flat, [1e-3, 1e-5, 0.0, 0.0, 1e-4], None),
            ("floor", flat, [1e-9, 0.0, 0.0, 0.0, 1e-12], Some(Path::Floor)),
            ("tau <= 0", flat, [1e-6, 0.0, 0.0, 0.0, -1e-6], Some(Path::TauNonPositive)),
            ("reset_below", flat, bad(5e-7), Some(Path::ResetBelow)),
            ("cold", flat, bad(5e-5), Some(Path::Cold)),
            ("cold, collapsed", collapsed, bad(1e-3), Some(Path::ColdCollapsed)),
        ];
        for (what, m, u, want) in cases {
            let (q, why) = v.to_prim_path(&m, &u, &guess).unwrap();
            assert_eq!(why, want, "{what}");
            assert_eq!(q.map(f64::to_bits), v.to_prim(&m, &u, &guess).unwrap().map(f64::to_bits), "{what}");
        }
        // |S| above τ + D is capped (and the recovery then fails: the capped state would need W of order 10⁵), so the
        // fallbacks act; the cap is counted apart (momentum_capped), also where the floor or τ ≤ 0 act first it is not
        assert!(v.momentum_capped(&flat, &bad(5e-5)) && v.momentum_capped(&flat, &bad(1e-3)));
        assert!(!v.momentum_capped(&flat, &[1e-3, 1e-5, 0.0, 0.0, 1e-4]) && !v.momentum_capped(&flat, &[1e-9, 1.0, 0.0, 0.0, 1e-12]) && !v.momentum_capped(&flat, &[1e-6, 1.0, 0.0, 0.0, -1e-6]));
        assert!(v.to_prim_path(&flat, &bad(1e-3), &guess).is_err());
    }

    /// `failed_recovery = "keep_density"` (0.9.3): a failed recovery below `reset_below` keeps D (ρ W = D), takes the
    /// cold pressure at ρ and the velocity from S and D (S recomputed from the primitives is the capped S), its
    /// Lorentz factor at most `COLD_RECOVERY_MAX_LORENTZ`; the projected state (S and τ from the primitives, D as it
    /// was) gives the same primitives again; τ is raised. Reported as `ResetBelow`; the
    /// default and the other paths are unchanged.
    #[test]
    fn keep_density_keeps_the_rest_mass_of_a_failed_recovery() {
        use crate::hydro::fluid_budget::Path;
        let flat = Metric { g: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0], gi: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0], sqrtg: 1.0, k: [0.0; 6], alpha: 1.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] };
        // a curved metric too (√γ ≠ 1, off-diagonal terms)
        let g = [1.3, 0.1, 0.0, 1.2, -0.05, 1.1];
        let curved = Metric { g, gi: crate::spacetime::z4c::inverse(&g), sqrtg: crate::spacetime::z4c::det(&g).sqrt(), ..flat };
        let guess = [1e-3, 0.0, 0.0, 0.0, 1e-4];
        for eos in [Eos::from(GammaLaw { gamma: 2.0 }), Eos::Hybrid(crate::hydro::eos::Hybrid { cold: crate::hydro::eos::PiecewisePolytrope::builtin("sly").unwrap(), gamma_th: 1.8 })] {
            let base = Atmosphere { reset_below: Some(1e-6), cold_below: Some(1e-4), ..Atmosphere::default() };
            let keep = Atmosphere { failed_recovery: FailedRecovery::KeepDensity, ..base };
            let (v0, v) = (base.valencia(&eos, 1e-10), keep.valencia(&eos, 1e-10));
            for m in [flat, curved] {
                let sg = m.sqrtg;
                // |S| ten times τ + D (capped to it: W about 2), along (1, 0.3, −0.2) (its size in the metric's norm)
                // and along (0.1, 1, 0.01)
                for dir in [[1.0, 0.3, -0.2], [0.1, 1.0, 0.01]] {
                    let (tau, f) = (5e-7, 10.0);
                    let d = 5e-7;
                    let n = (0..3).map(|i| (0..3).map(|j| dir[i] * m.gi[SYM[i][j]] * dir[j]).sum::<f64>()).sum::<f64>().sqrt();
                    let k = f * (tau + d) / n;
                    let u: Cons5 = [d, k * dir[0], k * dir[1], k * dir[2], tau].map(|x| x * sg);
                    assert_eq!(v0.to_prim_path(&m, &u, &guess).unwrap().1, Some(Path::ResetBelow));
                    let (q, why) = v.to_prim_path(&m, &u, &guess).unwrap();
                    assert_eq!(why, Some(Path::ResetBelow));
                    let c = v.to_cons(&m, &q);
                    let w = c[0] / sg / q[0];
                    assert!((c[0] / u[0] - 1.0).abs() < 1e-14, "D {:e} against {:e}", c[0], u[0]);
                    assert_eq!(q[4], eos.cold_recovery_pressure(q[0]));
                    // S from the primitives is the (capped) S, in size and direction
                    let lim = (1.0 - 1e-10) * (u[4] + u[0]) / sg;
                    let norm = |x: &Cons5, y: &Cons5| (0..3).map(|i| (0..3).map(|j| x[1 + i] / sg * m.gi[SYM[i][j]] * y[1 + j] / sg).sum::<f64>()).sum::<f64>();
                    let smag = norm(&c, &c).sqrt();
                    assert!((smag / lim - 1.0).abs() < 1e-10, "|S| {smag:e} against {lim:e}");
                    assert!((norm(&c, &u) / (smag * norm(&u, &u).sqrt()) - 1.0).abs() < 1e-12, "the direction of S");
                    assert!((w - 1.0) > 0.5 && w < COLD_RECOVERY_MAX_LORENTZ, "W = {w}");
                    assert!(c[4] > u[4], "τ raised: {:e} against {:e}", c[4], u[4]);
                    assert!(q[0] < d && q[0] > d / COLD_RECOVERY_MAX_LORENTZ * (1.0 - 1e-15));
                    // the projected state gives the same primitives again (by the plain recovery, or, where the
                    // Newton iteration's tolerance is below the round-off of ε at the cold minimum, the correction)
                    let mut proj = u;
                    keep_density_projection(&mut proj, &c);
                    assert_eq!(proj[0].to_bits(), u[0].to_bits());
                    let (q2, why2) = v.to_prim_path(&m, &proj, &q).unwrap();
                    assert!(why2.is_none() || why2 == Some(Path::ResetBelow), "{why2:?}");
                    for k in 0..5 {
                        let scale = if k == 0 || k == 4 { q[k].abs() } else { q[1..4].iter().map(|x| x.abs()).fold(0.0, f64::max) };
                        assert!((q2[k] - q[k]).abs() <= 1e-6 * scale, "{k}: {:e} against {:e}", q2[k], q[k]);
                    }
                }
                // a speed above the limit (|S| = 50 D: such a state recovers or meets the floor before it fails, so the
                // correction itself): W = 10
                let (rho, vv, p) = v.kept_density(5e-7, 2.5e-5);
                assert!((rho * COLD_RECOVERY_MAX_LORENTZ / 5e-7 - 1.0).abs() < 1e-15 && (vv - (99.0f64).sqrt() / 10.0).abs() < 1e-15);
                assert_eq!(p, eos.cold_recovery_pressure(rho));
                // the other paths are those of the default, bit for bit
                for u in [[1e-3, 1e-5, 0.0, 0.0, 1e-4], [1e-9, 0.0, 0.0, 0.0, 1e-12], [1e-6, 0.0, 0.0, 0.0, -1e-6], [5e-5, 5e-4, 0.0, 0.0, 5e-5]] {
                    let u: Cons5 = u.map(|x| x * sg);
                    let (a, b) = (v0.to_prim_path(&m, &u, &guess).unwrap(), v.to_prim_path(&m, &u, &guess).unwrap());
                    assert_eq!((a.0.map(f64::to_bits), a.1), (b.0.map(f64::to_bits), b.1));
                }
            }
        }
    }

    /// The recovery's decisions with the atmosphere's options, on flat space: D at or below threshold × ρ_atm gives
    /// the atmosphere at rest; a state whose energy is below what its motion needs (τ < D(W − 1), no pressure fits:
    /// the star-surface cells of the low-floor runs) gives the atmosphere below `reset_below`, the cold recovery
    /// (D and S kept) below `cold_below`, and an error above; a regular state recovers in every case. The pressure
    /// floor lets a cold cell just above the threshold be recovered.
    #[test]
    fn recovery_resets_and_falls_back_by_the_given_densities() {
        let eos = Eos::from(GammaLaw { gamma: 2.0 });
        let flat = Metric { g: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0], gi: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0], sqrtg: 1.0, k: [0.0; 6], alpha: 1.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] };
        let atm = Atmosphere { threshold: 1.0, reset_below: Some(1e-8), cold_below: Some(1e-5), profile: None, pressure_floor: Some(1e-24), ..Atmosphere::default() };
        let v = atm.valencia(&eos, 1e-14);
        let floor = [1e-14, 0.0, 0.0, 0.0, v.atm_pressure()];
        let guess = [1e-3, 0.0, 0.0, 0.0, 1e-4];
        // the threshold: D = 1e-14 is reset, D = 2e-14 at rest with some energy is kept (its pressure, 2e-20, below
        // the default pressure floor of the recovery: with that floor the same cell cannot be recovered and is reset)
        assert_eq!(v.to_prim(&flat, &[1e-14, 0.0, 0.0, 0.0, 1e-20], &guess).unwrap(), floor);
        let kept = v.to_prim(&flat, &[2e-14, 0.0, 0.0, 0.0, 2e-20], &guess).unwrap();
        assert!((kept[0] / 2e-14 - 1.0).abs() < 1e-12 && (kept[4] / 2e-20 - 1.0).abs() < 1e-10, "{kept:?}");
        let no_floor = Atmosphere { pressure_floor: None, ..atm }.valencia(&eos, 1e-14);
        assert_eq!(no_floor.to_prim(&flat, &[2e-14, 0.0, 0.0, 0.0, 2e-20], &guess).unwrap(), floor);
        // with the default threshold (100) the same cell is atmosphere
        assert_eq!(Valencia::new(&eos, 1e-14).to_prim(&flat, &[2e-14, 0.0, 0.0, 0.0, 2e-20], &guess).unwrap()[1..4], [0.0; 3]);
        // no pressure fits: v = 0.14 needs τ ≥ D(W − 1) ≈ 0.0099 D; this τ is 0.0095 D
        let bad = |d: f64| [d, 0.14 * 1.0095 * d, 0.0, 0.0, 0.0095 * d];
        assert_eq!(v.to_prim(&flat, &bad(1e-9), &guess).unwrap(), floor);
        let cold = v.to_prim(&flat, &bad(1e-6), &guess).unwrap();
        let w = 1.0 / (1.0 - (cold[1] * cold[1])).sqrt();
        assert!(cold[1] > 0.13 && cold[1] < 0.15 && (cold[0] * w / 1e-6 - 1.0).abs() < 1e-12, "cold recovery {cold:?}");
        assert!(v.to_prim(&flat, &bad(1e-4), &guess).is_err());
        // the defaults at this floor would stop the run there (10⁶ ρ_atm = 1e-8 < 1e-6): the failure of the low floors
        assert!(Valencia::new(&eos, 1e-14).to_prim(&flat, &bad(1e-6), &guess).is_err());
        // a regular state (ρ = 1e-6, v = 0.1, p = Kρ²) recovers with either treatment
        let q = [1e-6, 0.1, 0.0, 0.0, 100.0 * 1e-12];
        let u = v.to_cons(&flat, &q);
        for val in [v, Valencia::new(&eos, 1e-14)] {
            let r = val.to_prim(&flat, &u, &guess).unwrap();
            assert!((r[0] / q[0] - 1.0).abs() < 1e-10 && (r[1] - 0.1).abs() < 1e-12, "{r:?}");
        }
    }

    /// The low floor on one level: the standard star (K = 100, Γ = 2, ρ_c = 1.28e-3) boosted to v = 0.2 on a
    /// coarse grid, WENO-Z, HLLC and the positivity limiter, coupled to Z4c, with ρ_atm = 10⁻¹⁴ (10⁻¹¹ ρ_c) and the
    /// fallbacks at fixed densities runs, and the atmosphere with the profile holds less rest mass than the flat one.
    #[test]
    fn low_floor_runs_with_the_fallback_densities() {
        use crate::hydro::fluid_scheme::{Reconstruction, Riemann};
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        let (n, h) = (33, 0.5);
        let boost = |x: [f64; 3]| {
            let mut q = tov.at(x).1;
            if q[0] > 0.0 {
                q[1] = 0.2;
            }
            q
        };
        let run = |atm: Atmosphere| {
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| tov.at(x).0);
            let f = Fluid3d::new(&g, FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-14).with_atmosphere(atm).with_scheme(FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true, ..FluidScheme::default() }), boost);
            let mut fz = FluidZ4c { grid: g, fluid: f, params: crate::spacetime::z4c::Z4cParams::default(), eps_ko: 0.1 };
            let m0 = fz.fluid.rest_mass();
            for _ in 0..8 {
                fz.step(0.25 * h)?;
            }
            Ok::<_, String>((m0, fz.fluid.rest_mass()))
        };
        let atm = Atmosphere { reset_below: Some(1e-7), cold_below: Some(1e-5), ..Atmosphere::default() };
        let (m0, m1) = run(atm).unwrap();
        let (p0, p1) = run(Atmosphere { profile: Some((5.0, 3.0)), ..atm }).unwrap();
        println!("low floor 1e-14, one level: rest mass {m0:.10} → {m1:.10}; with the profile {p0:.10} → {p1:.10}");
        assert!((m1 / m0 - 1.0).abs() < 1e-3 && p0 < m0);
    }
}
