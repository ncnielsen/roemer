//! Relativistic perfect fluid in 3D on a curved slice (roadmap 5b-2, first part): the Valencia
//! formulation on a *fixed* spacetime (Cowling approximation), and TOV stars as initial data.
//!
//! Conserved variables, densitized by √γ: D = √γ ρW, S_j = √γ ρhW² v_j, τ = √γ (ρhW² − p) − D, with
//! v^i the Eulerian velocity, W = 1/√(1 − v_i v^i), h = 1 + ε + p/ρ, p = (Γ − 1)ρε. Fluxes in direction a:
//! F^a = (D, S_j, τ)(αv^a − β^a) + √γ α p (0, δ^a_j, v^a); sources
//! S_{S_i} = √γ [−(τ + D)/√γ ∂_iα + (S_k/√γ) ∂_iβ^k + ½ α S^{jk} ∂_iγ_jk],
//! S_τ = √γ [α S^{jk} K_jk − (S^j/√γ) ∂_jα], with S^{jk} = ρhW² v^j v^k + p γ^{jk}.
//! Numerics as in [`crate::fluid`]: by default PLM reconstruction with the MC limiter of (ρ, v^i, p) along each
//! axis, the metric averaged to the faces, HLLE with the curved-space characteristic speeds, TVD RK3; WENO-Z, PPM,
//! MP5, HLLC and a positivity limiter as options ([`Fluid3d::scheme`], [`crate::fluid_scheme`]).
//! Outside the star an atmosphere: ρ ≥ ρ_atm, and cells at the floor are at rest.

#![allow(clippy::needless_range_loop)] // index loops follow the tensor notation

use crate::eos::Eos;
use crate::fluid_scheme::FluidScheme;
use crate::z4c_grid::Z4cGrid;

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
pub const COLLAPSED_LAPSE: f64 = 0.2;

/// The default of [`Fluid3d::excision_lapse`] in run files (`[evolution] fluid_excision_lapse`): hydro-excision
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
    /// The numerics at the faces: reconstruction, Riemann solver, positivity limiter ([`crate::fluid_scheme`]);
    /// the default is the MC–HLLE scheme of the releases before 0.9.
    pub scheme: FluidScheme,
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
    /// The fluid on the metric of `grid` (interior points; the outer 3 layers are left at the
    /// atmosphere), with primitives from `prim(x)`.
    pub fn new(eos: impl Into<Eos>, grid: &Z4cGrid, rho_atm: f64, prim: impl Fn([f64; 3]) -> Prim5) -> Self {
        let eos = eos.into();
        let (n, h) = (grid.n(), grid.h());
        let metric = Self::metric_from(grid);
        let mut f = Self { eos, n, h, rho_atm, excision_lapse: 0.0, excision_radius: 0.0, excised: false, scheme: FluidScheme::default(), stage_dt: 0.0, metric, u: vec![[0.0; 5]; n * n * n], q: vec![[0.0; 5]; n * n * n] };
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let p = (ix * n + iy) * n + iz;
                    let mut q = prim(grid.point(ix, iy, iz));
                    if q[0] < rho_atm {
                        q = [rho_atm, 0.0, 0.0, 0.0, f.atm_pressure()];
                    }
                    f.q[p] = q;
                    f.u[p] = f.to_cons(&f.metric[p], &q);
                }
            }
        }
        f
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
                    let gi = crate::z4c::inverse(&g);
                    let sqrtg = crate::z4c::det(&g).sqrt();
                    metric.push(Metric { g, gi, sqrtg, k, alpha, beta, dalpha, dbeta, dg });
                }
            }
        }
        metric
    }

    /// Take the metric from `grid` (its current state): for a spacetime that evolves with the fluid.
    pub fn refresh_metric(&mut self, grid: &Z4cGrid) {
        assert_eq!(grid.n(), self.n);
        self.metric = Self::metric_from(grid);
    }

    /// The fluid's stress-energy as seen by the Eulerian observer, at every point, from the current
    /// primitives: ρ = ρ₀hW² − p, S_i = ρ₀hW² v_i, S_ij = ρ₀hW² v_i v_j + p γ_ij, S = γ^ij S_ij.
    pub fn stress_energy(&self) -> Vec<crate::z4c::Z4cMatter> {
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
                crate::z4c::Z4cMatter { rho: e - q[4], s_i: [e * vl[0], e * vl[1], e * vl[2]], s_ij, s: e * v2 + 3.0 * q[4] }
            })
            .collect()
    }

    /// The pointwise physics (equation of state and atmosphere) shared with the cell-centred fluid.
    fn val(&self) -> Valencia<'_> {
        Valencia { eos: &self.eos, rho_atm: self.rho_atm }
    }

    fn atm_pressure(&self) -> f64 {
        self.val().atm_pressure()
    }

    fn to_cons(&self, m: &Metric, q: &Prim5) -> Cons5 {
        self.val().to_cons(m, q)
    }

    fn to_prim(&self, m: &Metric, u: &Cons5, guess: &Prim5) -> Result<Prim5, String> {
        self.val().to_prim(m, u, guess)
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
        let atm = [self.rho_atm, 0.0, 0.0, 0.0, self.atm_pressure()];
        let inside = self.inside_horizon(p);
        if self.metric[p].alpha < self.excision_lapse && inside {
            self.excised = true;
            return Ok(atm);
        }
        match self.to_prim(&self.metric[p], u, &self.q[p]) {
            Ok(q) => Ok(q),
            Err(_) if inside => {
                self.excised = true;
                Ok(atm)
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

    /// d u/dt for the state `u` (interior points from 3 to n − 3; the rest stays fixed).
    fn rhs(&mut self, u: &[Cons5]) -> Result<Vec<Cons5>, String> {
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
        let lin = scheme.reconstruction == crate::fluid_scheme::Reconstruction::Mc;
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
                            face[fi] = val.face_flux(&scheme, &self.metric[b], &self.metric[c], &st, &u[b], &u[c], axis, lambda);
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
    pub fn step(&mut self, dt: f64) -> Result<(), String> {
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
    fn update_primitives(&mut self) -> Result<(), String> {
        for p in 0..self.u.len() {
            let u = self.u[p];
            self.q[p] = self.recover(p, &u)?;
            // keep atmosphere cells consistent
            if self.q[p][0] <= self.rho_atm && self.q[p][1..4].iter().all(|v| *v == 0.0) {
                self.u[p] = self.to_cons(&self.metric[p], &self.q[p]);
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

/// The pointwise Valencia physics of a fluid (its equation of state, [`Eos`], by reference: a piecewise polytrope's
/// table is a few hundred bytes) with an atmosphere: conserved ↔ primitive variables, fluxes
/// with their characteristic speeds, geometric sources. Shared by the vertex-centred [`Fluid3d`] and the
/// cell-centred fluid of refined runs ([`crate::fluid_cells`]), so both make the same decisions.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Valencia<'a> {
    pub(crate) eos: &'a Eos,
    pub(crate) rho_atm: f64,
}

impl Valencia<'_> {
    pub(crate) fn atm_pressure(&self) -> f64 {
        // a cold atmosphere: for the Γ-law the polytropic pressure of the floor density with K = 100 would be
        // arbitrary, so a tiny fixed specific internal energy; a piecewise polytrope's cold pressure
        self.eos.atm_pressure(self.rho_atm)
    }

    pub(crate) fn to_cons(self, m: &Metric, q: &Prim5) -> Cons5 {
        let v = [q[1], q[2], q[3]];
        let vl = lower(&m.g, v);
        let v2: f64 = (0..3).map(|i| v[i] * vl[i]).sum();
        let w2 = 1.0 / (1.0 - v2);
        let h = self.eos.enthalpy(q[0], q[4]);
        let rhw2 = q[0] * h * w2;
        let d = q[0] * w2.sqrt();
        [m.sqrtg * d, m.sqrtg * rhw2 * vl[0], m.sqrtg * rhw2 * vl[1], m.sqrtg * rhw2 * vl[2], m.sqrtg * (rhw2 - q[4] - d)]
    }

    /// Primitives from conserved variables (undensitized and reduced to the 1D problem: the
    /// magnitude of S fixes |v|, its direction v_i). Below the floor: atmosphere.
    pub(crate) fn to_prim(self, m: &Metric, u: &Cons5, guess: &Prim5) -> Result<Prim5, String> {
        let s = [u[1] / m.sqrtg, u[2] / m.sqrtg, u[3] / m.sqrtg];
        let (d, tau) = (u[0] / m.sqrtg, u[4] / m.sqrtg);
        // cells near the floor are atmosphere (a factor 100 of margin keeps the recovery away from
        // the round-off regime τ ≪ D)
        if d <= 100.0 * self.rho_atm || tau <= 0.0 {
            return Ok([self.rho_atm, 0.0, 0.0, 0.0, self.atm_pressure()]);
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
        let q1 = match self.eos.to_prim(&crate::fluid::Cons { d, s: smag, tau }, guess[4]) {
            Ok(q) => q,
            // at low density (the star's surface layer) a failed recovery is reset to atmosphere;
            // inside the matter it is an error
            Err(_) if d < 1e4 * self.rho_atm => return Ok([self.rho_atm, 0.0, 0.0, 0.0, self.atm_pressure()]),
            // a thin surface layer (up to 10⁶ ρ_atm) can be left by truncation error with less energy
            // than its motion needs (negative internal energy): no pressure fits. Cold recovery: the
            // atmosphere's specific internal energy, density and velocity from D and S
            // the same inside a collapse, where the lapse has fallen below COLLAPSED_LAPSE (deep inside the
            // apparent horizon: what happens there cannot reach the outside)
            Err(_) if d < 1e6 * self.rho_atm || m.alpha < COLLAPSED_LAPSE => {
                let p = self.eos.cold_recovery_pressure(d);
                let e = tau + d + p;
                let v = (smag / e).min(1.0 - 1e-10);
                crate::fluid::Prim { rho: d * (1.0 - v * v).sqrt(), v, p }
            }
            Err(e) => return Err(format!("con2prim at D = {d:e}: {e}")),
        };
        if q1.rho < self.rho_atm {
            return Ok([self.rho_atm, 0.0, 0.0, 0.0, self.atm_pressure()]);
        }
        // v^i = S^i / (τ + D + p)
        let e = tau + d + q1.p;
        Ok([q1.rho, su[0] / e, su[1] / e, su[2] / e, q1.p])
    }

    pub(crate) fn mean(a: &Metric, b: &Metric) -> Metric {
        let av = |x: f64, y: f64| 0.5 * (x + y);
        let g: [f64; 6] = std::array::from_fn(|c| av(a.g[c], b.g[c]));
        Metric {
            g,
            gi: crate::z4c::inverse(&g),
            sqrtg: crate::z4c::det(&g).sqrt(),
            k: std::array::from_fn(|c| av(a.k[c], b.k[c])),
            alpha: av(a.alpha, b.alpha),
            beta: std::array::from_fn(|i| av(a.beta[i], b.beta[i])),
            dalpha: [0.0; 3],
            dbeta: [[0.0; 3]; 3],
            dg: [[0.0; 6]; 3],
        }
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
        let h = self.eos.enthalpy(q[0], q[4]);
        let c2 = self.eos.cs2(q[0], q[4], h).min(1.0);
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
        let h = self.eos.enthalpy(q[0], q[4]);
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

/// The fluid and Z4c evolved together (roadmap 5b-2): at every stage the fluid takes the metric
/// of the current Z4c state and Z4c takes the fluid's stress-energy as its source; both advance
/// with the same TVD RK3 step.
pub struct FluidZ4c {
    pub grid: Z4cGrid,
    pub fluid: Fluid3d,
    pub params: crate::z4c::Z4cParams,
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
    pub fn step(&mut self, dt: f64) -> Result<(), String> {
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
        self.fluid.refresh_metric(&self.grid);
        self.fluid.update_primitives()
    }
}

/// A TOV star in isotropic coordinates, with a polytropic equation of state p = K ρ^Γ or a cold piecewise
/// polytrope ([`crate::eos::PiecewisePolytrope`]).
pub struct Tov {
    /// The single polytrope's K and Γ (for a piecewise polytrope: its first piece's).
    pub k: f64,
    pub gamma: f64,
    /// The cold piecewise polytrope, if the star has one ([`Tov::solve_cold`]).
    pub cold: Option<crate::eos::PiecewisePolytrope>,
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
    pub fn solve(k: f64, gamma: f64, rho_c: f64) -> Self {
        fn eos_e(p: f64, k: f64, gamma: f64) -> f64 {
            let rho = (p / k).powf(1.0 / gamma);
            rho + p / (gamma - 1.0) // total energy density e = ρ(1 + ε)
        }
        let p_c = k * rho_c.powf(gamma);
        Self::integrate(k, gamma, None, rho_c, p_c, |p| eos_e(p, k, gamma), |p| (p / k).powf(1.0 / gamma))
    }

    /// The star of a cold piecewise polytrope with central density `rho_c` (G = c = M_sun = 1).
    pub fn solve_cold(cold: &crate::eos::PiecewisePolytrope, rho_c: f64) -> Self {
        let p_c = cold.pressure(rho_c);
        Self::integrate(cold.k[0], cold.gamma[0], Some(*cold), rho_c, p_c, |p| cold.energy_density_of_p(p), |p| cold.rho_of_p(p))
    }

    /// The star of the equation of state `eos` (its cold part for a [`crate::eos::Eos::Hybrid`], the polytrope
    /// p = K ρ^Γ with the given `k` for the Γ-law) with central density `rho_c`.
    pub fn solve_eos(eos: &crate::eos::Eos, k: f64, rho_c: f64) -> Self {
        match eos {
            crate::eos::Eos::GammaLaw(g) => Self::solve(k, g.gamma, rho_c),
            crate::eos::Eos::Hybrid(h) => Self::solve_cold(&h.cold, rho_c),
        }
    }

    /// The total energy density ρ(1 + ε) at rest-mass density ρ and pressure p of the star (the matter of an XCTS
    /// solve).
    pub fn energy_density(&self, rho0: f64, p: f64) -> f64 {
        match &self.cold {
            None => rho0 + p / (self.gamma - 1.0),
            Some(c) => rho0 * (1.0 + c.cold(rho0).1),
        }
    }

    /// The equation of state in words.
    pub fn describe_eos(&self) -> String {
        match &self.cold {
            None => format!("K = {}, Gamma = {}", self.k, self.gamma),
            Some(c) => format!("piecewise polytrope ({} pieces)", c.n),
        }
    }

    /// The TOV integration with the total energy density e(p) and the rest-mass density ρ(p) of the cold EOS.
    fn integrate(k: f64, gamma: f64, cold: Option<crate::eos::PiecewisePolytrope>, rho_c: f64, p_c: f64, eos_e: impl Fn(f64) -> f64, rho_of: impl Fn(f64) -> f64) -> Self {
        let dr = 1e-4;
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
            if next[1] <= 0.0 {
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
        Self { k, gamma, cold, r: rs, rbar, nu, p: ps, mass, radius, radius_isotropic: rbar_s, rest_mass: y[4] }
    }

    /// Tags for adaptive refinement (roadmap 7f): a matter model asks for finer boxes over its surface, the
    /// points within `width` of the isotropic radius (where the density falls to the atmosphere and the
    /// fluid's error is largest). The star is centred on the origin.
    pub fn surface_tags(&self, width: f64) -> impl crate::refinement_tree::RefinementTagger + use<> {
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
        let rho = match &self.cold {
            None => (p / self.k).powf(1.0 / self.gamma),
            Some(c) => c.rho_of_p(p),
        };
        (([psi4, 0.0, 0.0, psi4, 0.0, psi4], [0.0; 6], nu.exp(), [0.0; 3]), [rho, 0.0, 0.0, 0.0, p])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fluid::GammaLaw;
    use crate::z4c_grid::Z4cBoundary;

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
        use crate::eos::{PiecewisePolytrope, READ_FITS, LENGTH_UNIT_CGS};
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
                rc_max * crate::eos::DENSITY_UNIT_CGS,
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
        let mut f = Fluid3d::new(eos, &g, 1e-10, |x| tov.at(x).1);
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
        let fluid = Fluid3d::new(eos, &g, 1e-10, |x| tov.at(x).1);
        let c = (n - 1) / 2;
        let alpha0 = g.get(c, c, c, crate::z4c::Z_ALPHA);
        let mut fz = FluidZ4c { grid: g, fluid, params: crate::z4c::Z4cParams::default(), eps_ko: 0.1 };
        let (rho0, m0) = (fz.fluid.central_density(), fz.fluid.rest_mass());
        let dt = 0.25 * h;
        let (mut maxdev, mut maxda) = (0.0f64, 0.0f64);
        for s in 1..=(20.0 / dt) as usize {
            fz.step(dt).unwrap();
            if s % 8 == 0 {
                maxdev = maxdev.max((fz.fluid.central_density() / rho0 - 1.0).abs());
                maxda = maxda.max((fz.grid.get(c, c, c, crate::z4c::Z_ALPHA) / alpha0 - 1.0).abs());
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
        let mut fluid = Fluid3d::new(GammaLaw { gamma: 2.0 }, &g, 1e-10, |x| tov.at(x).1);
        fluid.excision_lapse = excision_lapse;
        fluid.excision_radius = excision_radius;
        FluidZ4c { grid: g, fluid, params: crate::z4c::Z4cParams::default(), eps_ko: 0.1 }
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
        use crate::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        let (n, h, t_end) = (41, 0.5, 5.0);
        let run = |scheme: FluidScheme| {
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| tov.at(x).0);
            let mut f = Fluid3d::new(GammaLaw { gamma: 2.0 }, &g, 1e-10, |x| tov.at(x).1);
            f.scheme = scheme;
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
            let scheme = FluidScheme { reconstruction: rec, riemann, positivity: pp };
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
        let mut f = Fluid3d::new(eos, &g, 1e-12, left);
        let dt = 0.25 * h;
        for _ in 0..40 {
            f.step(dt).unwrap();
        }
        let c = (n - 1) / 2;
        let mut one = crate::fluid::Fluid1d::new(eos, h, false, (0..n).map(|i| { let q = left(g.point(i, c, c)); crate::fluid::Prim { rho: q[0], v: q[1], p: q[4] } }).collect());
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
}
