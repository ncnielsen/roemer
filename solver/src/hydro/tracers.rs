//! Tracer particles (roadmap 5l): massless markers carried by the fluid, whose histories (position, density,
//! specific internal energy, velocity, whether the matter they ride on is unbound) show where the matter of a star
//! goes: ejecta, mixing, the fall-back onto a remnant. The observer `kind = "tracers"` of run files.
//!
//! **Motion.** A tracer moves with the fluid's coordinate velocity dx^i/dt = α v^i − β^i, v^i the Eulerian
//! (Valencia) velocity of [`crate::hydro::fluid3d`] (the same combination that carries D through the faces: its flux is
//! D (αv^a − β^a)). Tracers are passive: they read the fluid and never act on it.
//!
//! **Interpolation.** Trilinear, from the 2 × 2 × 2 fluid values around the tracer (cell centres on refined runs,
//! points on one level) and, for α, β^i and γ_ij = γ̃_ij/χ, from the 2 × 2 × 2 spacetime points around it, on the
//! finest box whose *active* cells hold the whole stencil (on refined runs the boxes' ghost cells are left out:
//! they are only in step with their parent during its stages). Why linear and not 4th order: the fluid is
//! reconstructed piecewise linearly with a limiter (second order away from extrema, first order at shocks and at
//! the surface of a star), so a higher-order interpolant gains no accuracy there and overshoots at the surface (a
//! negative density or a spurious velocity in the atmosphere); a trilinear interpolant is a convex combination of
//! its eight values, so it cannot leave their range. It is also the order with which the cell-centred fluid
//! takes its metric from the points (the mean of the eight corners, [`crate::hydro::fluid_cells`]).
//!
//! **Time integration.** Heun's method (second-order Runge–Kutta) on the states at the evolution's own steps,
//! every `integrate_every` coarse steps (default 1), with Δ = `integrate_every` × dt:
//! k₁ = V(tₙ, xₙ), x* = xₙ + Δ k₁, k₂ = V(tₙ₊₁, x*), xₙ₊₁ = xₙ + Δ (k₁ + k₂)/2. Each tracer step needs only the
//! state at its own time (k₁ is kept from the step before), so no fields are stored or interpolated in time and
//! the stages of the fluid's Runge–Kutta scheme are not touched: tracers sit outside the evolution. The error is
//! second order in Δ; with `integrate_every` = k it grows as k² (measured in the tests: a circular flow,
//! 4.00 × per doubling of Δ).
//!
//! **Processor and graphics card.** The tracers are integrated on the processor, by the same code, from the
//! state at the tracer steps; a GPU run copies the state back at those steps (as it does for any observer), and
//! since the GPU's evolution equals the processor's bit for bit, so do the tracer histories. A coarser
//! `integrate_every` trades accuracy for fewer copies on the GPU; the histories still equal the processor run's
//! with the same run file.
//!
//! **Unbound matter.** Two criteria, both from the time component of the four-velocity
//! u_t = W (−α + β^i v_i) (W the Lorentz factor, v_i = γ_ij v^j), as reviewed by Foucart, Mösta, Ramirez, Wright,
//! Darbha & Kasen 2021 (Phys. Rev. D 104, 123010, arXiv:2109.00565, sec. II.A–B): the *geodesic* criterion
//! −u_t > 1 (eq. 1: matter on geodesics of a stationary, asymptotically flat spacetime, cold ejecta) and the
//! *Bernoulli* criterion −h u_t > h_∞ (eqs. 2–3, h = 1 + ε + p/ρ: h u_t is constant along the streamlines of a
//! steady flow, so thermal energy can still turn into motion). h_∞ is the enthalpy of the cold matter at low
//! density (ibid.: below 1 for nuclear tables with a binding energy). With the software's equations of state
//! ([`crate::hydro::eos::Eos`]) h_∞ = 1: the Γ-law gas has h → 1 as the matter expands and cools, and the hybrid piecewise
//! polytrope's cold part has ε_cold → a_0 = 0 and p_cold/ρ → 0 as ρ → 0 (its first piece's constant is 0 by
//! construction), so the same threshold −h u_t > 1 holds for both; ε is the equation of state's at the state's
//! (ρ, p), the thermal part included. The Bernoulli criterion is the default (`unbound = "bernoulli"`, "probably the
//! most broadly used criterion in current simulations", ibid.); it tends to overestimate the unbound mass and the
//! geodesic one to underestimate it, so both values are written for every tracer.
//!
//! **Leaving.** A tracer whose next position lies outside the grid (outside the active cells of level 0) is
//! flagged `status` = 1, one entering the excised region of a black hole (hydro-excision: inside the apparent
//! horizon where α < `[fluid] excision_lapse`) `status` = 2; either stops there, its last state repeated.

use crate::hydro::eos::Eos;
use crate::hydro::fluid3d::{lower, Fluid3d};
use crate::hydro::fluid_cells::GHOST;
use crate::hydro::fluid_tree::FluidTree;
use crate::run::output::RunOutput;
use crate::run::runfile::ObserveSpec;
use crate::spacetime::z4c::{Z_ALPHA, Z_BETA, Z_CHI, Z_GT};
use crate::spacetime::z4c_grid::Z4cGrid;

/// The fluid and spacetime at one place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TracerSample {
    pub rho: f64,
    /// Specific internal energy ε (the temperature proxy).
    pub eps: f64,
    pub p: f64,
    /// Eulerian velocity v^i.
    pub v: [f64; 3],
    pub alpha: f64,
    pub beta: [f64; 3],
    /// γ_ij (xx, xy, xz, yy, yz, zz).
    pub g: [f64; 6],
}

/// The 0.9 name of [`TracerSample`].
#[deprecated(since = "0.10.0", note = "renamed to `TracerSample` (interface review B9); the old name goes in 0.11")]
pub type Sample = TracerSample;

impl TracerSample {
    /// The coordinate velocity dx^i/dt = α v^i − β^i.
    pub fn coordinate_velocity(&self) -> [f64; 3] {
        std::array::from_fn(|a| self.alpha * self.v[a] - self.beta[a])
    }

    /// The Lorentz factor W = 1/√(1 − γ_ij v^i v^j).
    pub fn lorentz(&self) -> f64 {
        let vl = lower(&self.g, self.v);
        let v2: f64 = (0..3).map(|a| self.v[a] * vl[a]).sum();
        1.0 / (1.0 - v2).max(1e-300).sqrt()
    }

    /// −u_t = W (α − β^i v_i).
    pub fn minus_u_t(&self) -> f64 {
        let vl = lower(&self.g, self.v);
        let bv: f64 = (0..3).map(|a| self.beta[a] * vl[a]).sum();
        self.lorentz() * (self.alpha - bv)
    }

    /// The specific enthalpy h = 1 + ε + p/ρ.
    pub fn enthalpy(&self) -> f64 {
        1.0 + self.eps + self.p / self.rho
    }

    /// −h u_t.
    pub fn bernoulli(&self) -> f64 {
        self.enthalpy() * self.minus_u_t()
    }
}

/// The specific internal energy of the fluid's equation of state at (ρ, p) ([`Eos::eps`]; for the Γ-law
/// p/((Γ − 1)ρ) as before, bit for bit).
pub fn specific_energy(eos: &Eos, rho: f64, p: f64) -> f64 {
    eos.eps(rho, p)
}

/// What a tracer finds at a place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Probe {
    Fluid(TracerSample),
    /// Outside the grid (the stencil leaves the active cells of level 0).
    Outside,
    /// Inside the excised region of a black hole.
    Excised,
}

/// A cell of the composite grid with its rest mass (for placing tracers by mass).
#[derive(Clone, Copy, Debug)]
pub struct MassCell {
    pub centre: [f64; 3],
    pub h: f64,
    pub mass: f64,
}

/// A fluid the tracers can read: one level ([`PointFluid`]) or a refinement tree ([`FluidTree`]).
pub trait FluidField {
    fn probe(&self, x: [f64; 3]) -> Probe;
    /// The cells of the composite grid with ρ > `rho_min`, in a fixed order, with their rest mass ∫ D d³x.
    fn mass_cells(&self, rho_min: f64) -> Vec<MassCell>;
    fn rho_atm(&self) -> f64;
}

/// The trilinear combination of the values `f(corner)` at the eight corners (corner d: bit 2 along x, bit 1 along
/// y, bit 0 along z) with fractions `w` along each axis, in a fixed order.
fn trilinear<const K: usize>(w: [f64; 3], f: impl Fn(usize, usize, usize) -> [f64; K]) -> [f64; K] {
    let mut out = [0.0; K];
    for d in 0..8 {
        let (i, j, k) = (d >> 2, (d >> 1) & 1, d & 1);
        let c = (if i == 1 { w[0] } else { 1.0 - w[0] }) * (if j == 1 { w[1] } else { 1.0 - w[1] }) * (if k == 1 { w[2] } else { 1.0 - w[2] });
        let v = f(i, j, k);
        for m in 0..K {
            out[m] += c * v[m];
        }
    }
    out
}

/// Stencil of a coordinate s (in index units) on [lo, hi]: the lower index and the fraction; None outside.
fn stencil(s: f64, lo: usize, hi: usize) -> Option<(usize, f64)> {
    if !(s >= lo as f64 && s <= hi as f64) || hi <= lo {
        return None;
    }
    let i = (s.floor() as usize).min(hi - 1);
    Some((i, s - i as f64))
}

/// α, β^i, γ_ij at the corner (ix, iy, iz) of a Z4c grid.
fn metric_at(grid: &Z4cGrid, ix: usize, iy: usize, iz: usize) -> [f64; 10] {
    let chi = grid.get(ix, iy, iz, Z_CHI);
    let mut m = [0.0; 10];
    m[0] = grid.get(ix, iy, iz, Z_ALPHA);
    for a in 0..3 {
        m[1 + a] = grid.get(ix, iy, iz, Z_BETA + a);
    }
    for c in 0..6 {
        m[4 + c] = grid.get(ix, iy, iz, Z_GT + c) / chi;
    }
    m
}

fn sample_from(eos: &Eos, q: [f64; 5], m: [f64; 10]) -> TracerSample {
    TracerSample {
        rho: q[0],
        eps: specific_energy(eos, q[0], q[4]),
        p: q[4],
        v: [q[1], q[2], q[3]],
        alpha: m[0],
        beta: [m[1], m[2], m[3]],
        g: std::array::from_fn(|c| m[4 + c]),
    }
}

fn excised(x: [f64; 3], alpha: f64, lapse: f64, radius: f64, centre: [f64; 3]) -> bool {
    let d: f64 = (0..3).map(|a| (x[a] - centre[a]).powi(2)).sum();
    radius > 0.0 && alpha < lapse && d < radius * radius
}

/// The vertex-centred fluid of one level ([`Fluid3d`] on its [`Z4cGrid`], centred on the origin). The fluid is
/// evolved on the points 3 … n − 4 of each axis; tracers live between them.
pub struct PointFluid<'a> {
    pub grid: &'a Z4cGrid,
    pub fluid: &'a Fluid3d,
}

impl FluidField for PointFluid<'_> {
    fn probe(&self, x: [f64; 3]) -> Probe {
        let (n, h) = (self.grid.n(), self.grid.h());
        let c = (n - 1) as f64 / 2.0;
        let mut i0 = [0usize; 3];
        let mut w = [0.0; 3];
        for a in 0..3 {
            match stencil(x[a] / h + c, 3, n - 4) {
                Some((i, f)) => (i0[a], w[a]) = (i, f),
                None => return Probe::Outside,
            }
        }
        let q = trilinear(w, |i, j, k| self.fluid.q[((i0[0] + i) * n + i0[1] + j) * n + i0[2] + k]);
        let m = trilinear(w, |i, j, k| metric_at(self.grid, i0[0] + i, i0[1] + j, i0[2] + k));
        let f = self.fluid;
        if excised(x, m[0], f.excision_lapse, f.excision_radius, [0.0; 3]) {
            return Probe::Excised;
        }
        Probe::Fluid(sample_from(&f.eos, q, m))
    }

    fn mass_cells(&self, rho_min: f64) -> Vec<MassCell> {
        let (n, h) = (self.grid.n(), self.grid.h());
        let mut cells = Vec::new();
        for ix in 3..n - 3 {
            for iy in 3..n - 3 {
                for iz in 3..n - 3 {
                    let p = (ix * n + iy) * n + iz;
                    if self.fluid.q[p][0] > rho_min {
                        cells.push(MassCell { centre: self.grid.point(ix, iy, iz), h, mass: self.fluid.u[p][0] * h * h * h });
                    }
                }
            }
        }
        cells
    }

    fn rho_atm(&self) -> f64 {
        self.fluid.rho_atm
    }
}

impl FluidField for FluidTree {
    fn probe(&self, x: [f64; 3]) -> Probe {
        // the finest box whose active cells hold the stencil
        for l in (0..self.fluids.len()).rev() {
            for (b, f) in self.fluids[l].iter().enumerate() {
                let nc = f.nc;
                let mut i0 = [0usize; 3];
                let mut w = [0.0; 3];
                let mut inside = true;
                for a in 0..3 {
                    // cell-centre index coordinate: cell c has its centre at s = c
                    match stencil((x[a] - f.origin[a]) / f.h + 0.5 * nc as f64 - 0.5, GHOST, nc - 1 - GHOST) {
                        Some((i, fr)) => (i0[a], w[a]) = (i, fr),
                        None => inside = false,
                    }
                }
                if !inside {
                    continue;
                }
                let q = trilinear(w, |i, j, k| f.q[f.idx(i0[0] + i, i0[1] + j, i0[2] + k)]);
                // the points: point p lies at s = p − ½ in the cells' index coordinate
                let grid = &self.tree.levels[l][b].grid;
                let mut j0 = [0usize; 3];
                let mut wp = [0.0; 3];
                for a in 0..3 {
                    let s = i0[a] as f64 + w[a] + 0.5;
                    let (j, fr) = stencil(s, 0, grid.n() - 1).expect("the points span the cells");
                    (j0[a], wp[a]) = (j, fr);
                }
                let m = trilinear(wp, |i, j, k| metric_at(grid, j0[0] + i, j0[1] + j, j0[2] + k));
                if excised(x, m[0], f.excision_lapse, f.excision_radius, f.excision_centre) {
                    return Probe::Excised;
                }
                return Probe::Fluid(sample_from(&f.eos, q, m));
            }
        }
        Probe::Outside
    }

    fn mass_cells(&self, rho_min: f64) -> Vec<MassCell> {
        let cells = std::cell::RefCell::new(Vec::new());
        self.composite_sum(|f, q, vol| {
            if f.q[q][0] > rho_min {
                cells.borrow_mut().push(MassCell { centre: f.centre_of(q), h: f.h, mass: f.u[q][0] * vol });
            }
            0.0
        });
        cells.into_inner()
    }

    fn rho_atm(&self) -> f64 {
        self.fluids[0][0].rho_atm
    }
}

/// How the tracers are placed at t = 0.
#[derive(Clone, Debug, PartialEq)]
pub enum Placement {
    /// `count` tracers by rest-mass weight among the cells with ρ > `rho_min` (each stands for M/count).
    Mass { count: usize, rho_min: Option<f64> },
    /// A lattice of `points` per axis from `box_min` to `box_max` (ends included), optionally only where ρ > `rho_min`.
    Lattice { min: [f64; 3], max: [f64; 3], points: [usize; 3], rho_min: Option<f64> },
    /// Explicit positions.
    Positions(Vec<[f64; 3]>),
}

/// The unbound criterion.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum UnboundCriterion {
    /// −h u_t > 1.
    Bernoulli,
    /// −u_t > 1.
    Geodesic,
}

/// The 0.9 name of [`UnboundCriterion`].
#[deprecated(since = "0.10.0", note = "renamed to `UnboundCriterion` (interface review B9); the old name goes in 0.11")]
pub type Criterion = UnboundCriterion;

/// The settings of one `kind = "tracers"` observer.
#[derive(Clone, Debug, PartialEq)]
pub struct TracerSpec {
    pub placement: Placement,
    pub integrate_every: usize,
    pub criterion: UnboundCriterion,
}

const KEYS: [&str; 9] = ["placement", "count", "rho_min", "box_min", "box_max", "points", "positions", "integrate_every", "unbound"];

fn vec3(v: &toml::Value, what: &str) -> Result<[f64; 3], String> {
    let a = v.as_array().ok_or(format!("{what} must be [x, y, z]"))?;
    let x: Vec<f64> = a.iter().filter_map(|x| x.as_float().or(x.as_integer().map(|i| i as f64))).collect();
    if a.len() != 3 || x.len() != 3 {
        return Err(format!("{what} must be three numbers"));
    }
    Ok([x[0], x[1], x[2]])
}

impl TracerSpec {
    /// The settings from the observer's keys.
    pub fn parse(o: &ObserveSpec) -> Result<Self, String> {
        for k in o.keys.keys() {
            if !KEYS.contains(&k.as_str()) {
                return Err(format!("tracers: unknown key '{k}' (one of {})", KEYS.join(", ")));
            }
        }
        let num = |k: &str| -> Result<Option<f64>, String> {
            match o.keys.get(k) {
                None => Ok(None),
                Some(v) => v.as_float().or(v.as_integer().map(|i| i as f64)).map(Some).ok_or(format!("tracers: {k} must be a number")),
            }
        };
        let int = |k: &str| -> Result<Option<usize>, String> {
            match o.keys.get(k) {
                None => Ok(None),
                Some(v) => v.as_integer().filter(|&i| i >= 1).map(|i| Some(i as usize)).ok_or(format!("tracers: {k} must be a whole number ≥ 1")),
            }
        };
        let rho_min = num("rho_min")?;
        let given: Vec<&str> = ["count", "points", "positions"].into_iter().filter(|k| o.keys.contains_key(*k)).collect();
        let kind = match o.keys.get("placement") {
            Some(v) => v.as_str().ok_or("tracers: placement must be a string")?.to_string(),
            None => match given.as_slice() {
                ["count"] => "mass".into(),
                ["points"] => "lattice".into(),
                ["positions"] => "positions".into(),
                _ => return Err("tracers: give one of count (placed by rest mass), points with box_min and box_max (a lattice) or positions".into()),
            },
        };
        let placement = match kind.as_str() {
            "mass" => Placement::Mass { count: int("count")?.ok_or("tracers: placement = \"mass\" needs count")?, rho_min },
            "lattice" => {
                let points = match o.keys.get("points") {
                    Some(v) if v.is_integer() => [int("points")?.unwrap(); 3],
                    Some(v) => {
                        let p = vec3(v, "tracers: points")?;
                        if p.iter().any(|&x| x < 1.0 || x.fract() != 0.0) {
                            return Err("tracers: points must be whole numbers ≥ 1".into());
                        }
                        p.map(|x| x as usize)
                    }
                    None => return Err("tracers: placement = \"lattice\" needs points".into()),
                };
                let min = vec3(o.keys.get("box_min").ok_or("tracers: a lattice needs box_min")?, "tracers: box_min")?;
                let max = vec3(o.keys.get("box_max").ok_or("tracers: a lattice needs box_max")?, "tracers: box_max")?;
                Placement::Lattice { min, max, points, rho_min }
            }
            "positions" => {
                let a = o.keys.get("positions").and_then(|v| v.as_array()).ok_or("tracers: positions must be a list of [x, y, z]")?;
                if a.is_empty() {
                    return Err("tracers: positions is empty".into());
                }
                Placement::Positions(a.iter().map(|v| vec3(v, "tracers: each position")).collect::<Result<_, _>>()?)
            }
            other => return Err(format!("tracers: placement '{other}' (one of mass, lattice, positions)")),
        };
        let criterion = match o.keys.get("unbound").map(|v| v.as_str()) {
            None | Some(Some("bernoulli")) => UnboundCriterion::Bernoulli,
            Some(Some("geodesic")) => UnboundCriterion::Geodesic,
            _ => return Err("tracers: unbound must be \"bernoulli\" or \"geodesic\"".into()),
        };
        Ok(Self { placement, integrate_every: int("integrate_every")?.unwrap_or(1), criterion })
    }
}

/// A tracer's state: position, its coordinate velocity there (Heun's k₁), its last sample and status.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tracer {
    pub x: [f64; 3],
    pub k1: [f64; 3],
    pub last: TracerSample,
    /// 0 moving, 1 left the grid, 2 entered the excised region.
    pub status: u8,
}

/// Per-tracer series columns.
pub const COLUMNS: [&str; 13] = ["t", "x", "y", "z", "rho", "eps", "vx", "vy", "vz", "minus_u_t", "bernoulli", "unbound", "status"];
/// Summary series columns.
pub const SUMMARY: [&str; 6] = ["t", "moving", "left", "excised", "unbound", "unbound_mass"];

/// splitmix64: a fixed, portable sequence for the positions of tracers inside their cells.
fn splitmix(mut z: u64) -> u64 {
    z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn unit(z: u64) -> f64 {
    (z >> 11) as f64 / (1u64 << 53) as f64
}

/// One `kind = "tracers"` observer: its tracers and their output (series `<name>` and `<name>_0001` …).
#[derive(Clone, Debug)]
pub struct TracerObserver {
    pub name: String,
    pub spec: TracerSpec,
    pub tracers: Vec<Tracer>,
    /// The rest mass each tracer stands for (mass placement), else NaN.
    pub mass_per_tracer: f64,
    /// The evolution's (coarse) time step.
    pub dt: f64,
    /// Whether the tracers have been placed (at the first tracer step; restored from a checkpoint).
    pub placed: bool,
}

impl TracerObserver {
    /// The observer `o`, its series named `name`, on an evolution with (coarse) time step `dt`.
    pub fn new(o: &ObserveSpec, name: &str, dt: f64) -> Result<Self, String> {
        Ok(Self { name: name.to_string(), spec: TracerSpec::parse(o)?, tracers: Vec::new(), mass_per_tracer: f64::NAN, dt, placed: false })
    }

    /// Whether coarse step `s` is a tracer step.
    pub fn is_step(&self, s: usize) -> bool {
        s.is_multiple_of(self.spec.integrate_every)
    }

    /// The name of tracer k's series (k from 0).
    pub fn series_name(&self, k: usize) -> String {
        format!("{}_{:04}", self.name, k + 1)
    }

    /// The initial positions (and, for mass placement, the mass of each tracer).
    fn positions(&self, field: &dyn FluidField) -> Result<(Vec<[f64; 3]>, f64), String> {
        let floor = 100.0 * field.rho_atm();
        match &self.spec.placement {
            Placement::Positions(p) => Ok((p.clone(), f64::NAN)),
            Placement::Lattice { min, max, points, rho_min } => {
                let at = |a: usize, i: usize| if points[a] == 1 { 0.5 * (min[a] + max[a]) } else { min[a] + (max[a] - min[a]) * i as f64 / (points[a] - 1) as f64 };
                let mut p = Vec::new();
                for i in 0..points[0] {
                    for j in 0..points[1] {
                        for k in 0..points[2] {
                            let x = [at(0, i), at(1, j), at(2, k)];
                            let keep = match (rho_min, field.probe(x)) {
                                (None, _) => true,
                                (Some(r), Probe::Fluid(s)) => s.rho > *r,
                                _ => false,
                            };
                            if keep {
                                p.push(x);
                            }
                        }
                    }
                }
                if p.is_empty() {
                    return Err(format!("[{}] tracers: no lattice point has ρ above rho_min", self.name));
                }
                Ok((p, f64::NAN))
            }
            Placement::Mass { count, rho_min } => {
                // stratified by rest mass: the k-th tracer at the cumulative mass (k + ½) M/count, at a position
                // within its cell from a fixed sequence
                let cells = field.mass_cells(rho_min.unwrap_or(floor));
                let total: f64 = cells.iter().map(|c| c.mass).sum();
                if cells.is_empty() || total <= 0.0 {
                    return Err(format!("[{}] tracers: no matter above rho_min to place tracers in", self.name));
                }
                let mut p = Vec::with_capacity(*count);
                let (mut c, mut acc) = (0usize, cells[0].mass);
                for k in 0..*count {
                    let target = (k as f64 + 0.5) / *count as f64 * total;
                    while acc < target && c + 1 < cells.len() {
                        c += 1;
                        acc += cells[c].mass;
                    }
                    let cell = cells[c];
                    let z = splitmix(k as u64);
                    let (r0, r1, r2) = (unit(z), unit(splitmix(z)), unit(splitmix(splitmix(z))));
                    p.push([cell.centre[0] + (r0 - 0.5) * cell.h, cell.centre[1] + (r1 - 0.5) * cell.h, cell.centre[2] + (r2 - 0.5) * cell.h]);
                }
                Ok((p, total / *count as f64))
            }
        }
    }

    /// Place the tracers (at the run's first step) and declare the series.
    pub fn place(&mut self, field: &dyn FluidField, out: &mut RunOutput) -> Result<(), String> {
        let (pos, m) = self.positions(field)?;
        self.mass_per_tracer = m;
        self.tracers.clear();
        for (k, x) in pos.into_iter().enumerate() {
            match field.probe(x) {
                Probe::Fluid(s) => self.tracers.push(Tracer { x, k1: s.coordinate_velocity(), last: s, status: 0 }),
                _ => return Err(format!("[{}] tracers: tracer {} at {x:?} is not on the grid", self.name, k + 1)),
            }
        }
        self.placed = true;
        self.declare(out);
        let how = match &self.spec.placement {
            Placement::Mass { .. } => format!("placed by rest mass, {m:.6e} each"),
            Placement::Lattice { .. } => "on a lattice".to_string(),
            Placement::Positions(_) => "at given positions".to_string(),
        };
        out.set_attr(
            &format!("{}_tracers", self.name),
            &format!(
                "{} tracers {how}; Heun every {} step(s), trilinear interpolation; unbound: {}",
                self.tracers.len(),
                self.spec.integrate_every,
                match self.spec.criterion {
                    UnboundCriterion::Bernoulli => "-h u_t > 1 (Bernoulli)",
                    UnboundCriterion::Geodesic => "-u_t > 1 (geodesic)",
                }
            ),
        );
        Ok(())
    }

    /// Declare the observer's series in `out` (done when placed; for a run branched from a checkpoint with the
    /// tracers restored, into its fresh output).
    pub fn declare(&self, out: &mut RunOutput) {
        out.declare(&self.name, &SUMMARY);
        for k in 0..self.tracers.len() {
            out.declare(&self.series_name(k), &COLUMNS);
        }
    }

    /// One Heun step of length `dt` on the field at the new time.
    pub fn advance(&mut self, field: &dyn FluidField, dt: f64) {
        for tr in self.tracers.iter_mut().filter(|t| t.status == 0) {
            let xs: [f64; 3] = std::array::from_fn(|a| tr.x[a] + dt * tr.k1[a]);
            let k2 = match field.probe(xs) {
                Probe::Fluid(s) => s.coordinate_velocity(),
                Probe::Outside => {
                    tr.status = 1;
                    continue;
                }
                Probe::Excised => {
                    tr.status = 2;
                    continue;
                }
            };
            let xn: [f64; 3] = std::array::from_fn(|a| tr.x[a] + 0.5 * dt * (tr.k1[a] + k2[a]));
            match field.probe(xn) {
                Probe::Fluid(s) => {
                    tr.x = xn;
                    tr.k1 = s.coordinate_velocity();
                    tr.last = s;
                }
                Probe::Outside => tr.status = 1,
                Probe::Excised => tr.status = 2,
            }
        }
    }

    /// The excised region may grow over a tracer that has not moved: check where they are.
    fn check_excision(&mut self, field: &dyn FluidField) {
        for tr in self.tracers.iter_mut().filter(|t| t.status == 0) {
            if field.probe(tr.x) == Probe::Excised {
                tr.status = 2;
            }
        }
    }

    fn unbound(&self, s: &TracerSample) -> bool {
        match self.spec.criterion {
            UnboundCriterion::Bernoulli => s.bernoulli() > 1.0,
            UnboundCriterion::Geodesic => s.minus_u_t() > 1.0,
        }
    }

    /// Write one row per tracer and the summary at time `t`.
    pub fn write(&self, t: f64, out: &mut RunOutput) {
        let mut counts = [0usize; 4];
        for (k, tr) in self.tracers.iter().enumerate() {
            let s = &tr.last;
            let ub = self.unbound(s);
            counts[tr.status as usize] += 1;
            if ub && tr.status == 0 {
                counts[3] += 1;
            }
            let row = [t, tr.x[0], tr.x[1], tr.x[2], s.rho, s.eps, s.v[0], s.v[1], s.v[2], s.minus_u_t(), s.bernoulli(), if ub { 1.0 } else { 0.0 }, tr.status as f64];
            out.push(&self.series_name(k), &row);
        }
        out.push(&self.name, &[t, counts[0] as f64, counts[1] as f64, counts[2] as f64, counts[3] as f64, counts[3] as f64 * self.mass_per_tracer]);
    }

    /// The observer's work at coarse step `s` (time `t`): place the tracers at the first tracer step (step 0, or
    /// the first of a run branched from a checkpoint with new tracers), advance them at
    /// every tracer step, and write them when their output (`next`, every `every`) is due.
    pub fn at_step(&mut self, field: &dyn FluidField, s: usize, t: f64, next: &mut f64, every: f64, out: &mut RunOutput) -> Result<(), String> {
        if !self.is_step(s) {
            return Ok(());
        }
        if !self.placed {
            self.place(field, out)?;
        } else {
            self.advance(field, self.spec.integrate_every as f64 * self.dt);
            self.check_excision(field);
        }
        if t + 1e-9 >= *next {
            *next += every;
            self.write(t, out);
        }
        Ok(())
    }

    /// The state for a checkpoint.
    pub fn to_f64s(&self) -> Vec<f64> {
        let mut v = vec![self.mass_per_tracer, self.tracers.len() as f64];
        for tr in &self.tracers {
            let s = &tr.last;
            v.extend(tr.x);
            v.extend(tr.k1);
            v.extend([s.rho, s.eps, s.p]);
            v.extend(s.v);
            v.push(s.alpha);
            v.extend(s.beta);
            v.extend(s.g);
            v.push(tr.status as f64);
        }
        v
    }

    /// Restore the state of [`TracerObserver::to_f64s`].
    pub fn restore(&mut self, v: &[f64]) -> Result<(), String> {
        const PER: usize = 23;
        let n = *v.get(1).ok_or("checkpoint: tracers missing")? as usize;
        if v.len() != 2 + PER * n {
            return Err("checkpoint: tracer state has the wrong length".into());
        }
        self.mass_per_tracer = v[0];
        self.placed = true;
        self.tracers = v[2..]
            .chunks(PER)
            .map(|c| Tracer {
                x: [c[0], c[1], c[2]],
                k1: [c[3], c[4], c[5]],
                last: TracerSample { rho: c[6], eps: c[7], p: c[8], v: [c[9], c[10], c[11]], alpha: c[12], beta: [c[13], c[14], c[15]], g: std::array::from_fn(|i| c[16 + i]) },
                status: c[22] as u8,
            })
            .collect();
        Ok(())
    }
}

/// The tracer observers of a run (None for the other observers), named as their series.
pub fn observers(observe: &[ObserveSpec], names: &[String], dt: f64) -> Result<Vec<Option<TracerObserver>>, String> {
    observe
        .iter()
        .zip(names)
        .enumerate()
        .map(|(i, (o, n))| (o.kind == "tracers").then(|| TracerObserver::new(o, n, dt).map_err(|e| format!("[[observe {}]] {e}", i + 1))).transpose())
        .collect()
}

#[cfg(test)]
mod tests;
