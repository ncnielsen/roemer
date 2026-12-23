//! Running a simulation: an [`Evolver`] (a system on a backend) advanced in time, with
//! [`Observer`]s measuring it, and checkpoints for pausing and resuming.
//!
//! ```no_run
//! use numerical_relativity::run::simulation::{CpuZ4c, Gauge, Integrator, Simulation};
//! use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
//! let mut grid = Z4cGrid::new_with_maxwell(65, 0.2, Z4cBoundary::Sommerfeld);
//! grid.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
//! let evolver = CpuZ4c::new(grid, Gauge::default(), Integrator::Rk4, 0.1);
//! let mut sim = Simulation::new(Box::new(evolver), 2.0, 0.25);
//! sim.run(|line| println!("{line}")).unwrap();
//! ```
//!
//! The GPU evolvers (without and with RAM expansion) live in `numerical-relativity-gpu` and
//! implement the same trait.

use crate::spacetime::linear::{linear_step_rk4, z4c_image, GravitySource, LinearConfig, LinearGrid, OFF_B, OFF_E};
use crate::analysis::psi4::sample_psi4;
use crate::analysis::sphere::SphereQuadrature;
use crate::spacetime::z4c::Z4cParams;
use crate::spacetime::z4c_grid::{Z4cGrid, Z_B, Z_E};
use std::path::{Path, PathBuf};

/// Errors at the public boundary: the crate's [`crate::Error`], whose texts start `configuration: …`,
/// `unsupported: …`, `backend: …` ([`crate::Error::Device`]) or `checkpoint: …`.
pub use crate::error::{Error, Result};

/// A checkpoint error of a Simulation: `checkpoint: <m>`.
pub(crate) fn checkpoint_error(m: impl std::fmt::Display) -> Error {
    Error::checkpoint(format!("checkpoint: {m}"))
}

/// A backend error (the GPU driver, memory, kernel compilation): `backend: <m>`.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn backend_error(m: impl std::fmt::Display) -> Error {
    Error::device(format!("backend: {m}"))
}

/// The gauge types of [`crate::spacetime::z4c`] (the damping is [`crate::spacetime::z4c::Damping`]), re-exported here.
pub use crate::spacetime::z4c::{Gauge, Lapse, Shift};

/// Time integrator.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Integrator {
    /// Classical 4th-order Runge–Kutta.
    Rk4,
    /// The 5-stage 4th-order low-storage Runge–Kutta of Carpenter & Kennedy (half the memory).
    LowStorageRk4,
}

impl Integrator {
    /// What it can damp in one step.
    pub fn damping_limit(self) -> crate::spacetime::damping::DampingLimit {
        use crate::spacetime::damping::DampingLimit;
        match self {
            Integrator::Rk4 => DampingLimit::Rk4,
            Integrator::LowStorageRk4 => DampingLimit::LowStorageRk4,
        }
    }
}

/// Carpenter & Kennedy (1994), 5-stage 4th-order 2N-storage RK: du = A_i du + dt f(u); u += B_i du.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const LSRK_A: [f64; 5] = [
    0.0,
    -567301805773.0 / 1357537059087.0,
    -2404267990393.0 / 2016746695238.0,
    -3550918686646.0 / 2091501179385.0,
    -1275806237668.0 / 842570457699.0,
];
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const LSRK_B: [f64; 5] = [
    1432997174477.0 / 9575080441755.0,
    5161836677717.0 / 13612068292357.0,
    1720146321549.0 / 2090206949498.0,
    3134564353537.0 / 4481467310338.0,
    2277821191437.0 / 14882151754819.0,
];

/// A system evolved on a backend, seen by observers through a Z4c view of the geometry.
pub trait Evolver {
    /// Short description for logs.
    fn describe(&self) -> String;
    /// The geometry observers read (for the linear code: its Z4c image). Current after
    /// [`Self::before_observe`] on sample steps.
    fn host(&self) -> &Z4cGrid;
    /// Electric and magnetic field at a grid point (zero without electromagnetic matter).
    fn em(&self, ix: usize, iy: usize, iz: usize) -> ([f64; 3], [f64; 3]);
    /// Register a sphere that observers will sample Ψ₄ on (GPU backends sample on the card).
    fn register_sphere(&mut self, sphere: &SphereQuadrature) -> Result<()>;
    /// Prepare the step's observations: the Weyl fields always, the host view on sample steps.
    fn before_observe(&mut self, step: usize, sample_step: bool) -> Result<()>;
    /// Ψ₄ at the nodes of a registered sphere, after [`Self::before_observe`].
    fn psi4(&mut self, sphere: &SphereQuadrature) -> Result<Vec<[f64; 2]>>;
    /// The constraint damping it evolves with and its integrator's limit, for the warning of a damping too strong for the
    /// time step; `None` (default): not compared.
    fn damping(&self) -> Option<(crate::spacetime::damping::Damping, crate::spacetime::damping::DampingLimit)> {
        None
    }
    /// Advance by dt from time t.
    fn step(&mut self, t: f64, dt: f64) -> Result<()>;
    /// The evolved state for a checkpoint (downloaded from the GPU if needed).
    fn checkpoint_data(&mut self) -> Result<Vec<f64>>;
    /// Restore the evolved state from a checkpoint.
    fn restore(&mut self, data: &[f64]) -> Result<()>;
}

/// Identifies a sphere by its nodes (count and coordinates), so observers may register
/// copies of the spheres they sample.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn sphere_key(s: &SphereQuadrature) -> u64 {
    let mut k = s.nodes.len() as u64;
    for q in &s.nodes {
        for c in q.x {
            k = k.wrapping_mul(0x100000001b3).wrapping_add(c.to_bits());
        }
    }
    k
}

/// Measures the simulation; called on every step with a view of it.
pub trait Observer {
    /// Spheres this observer samples Ψ₄ on (registered with the evolver before the run;
    /// identified by their nodes, see [`sphere_key`]).
    fn spheres(&self) -> Vec<SphereQuadrature> {
        Vec::new()
    }
    /// One step's observation.
    fn observe(&mut self, view: &View, psi4: &mut dyn FnMut(&SphereQuadrature) -> Vec<[f64; 2]>);
    /// A progress line, logged every 50 steps.
    fn log_line(&self, _view: &View) -> Option<String> {
        None
    }
    /// State to store in a checkpoint, and to restore from it.
    fn checkpoint_state(&self) -> Vec<f64> {
        Vec::new()
    }
    fn restore(&mut self, _state: &[f64]) {}
}

/// What an observer sees at one step.
#[non_exhaustive]
pub struct View<'a> {
    pub grid: &'a Z4cGrid,
    pub em: &'a dyn Fn(usize, usize, usize) -> ([f64; 3], [f64; 3]),
    pub step: usize,
    pub steps: usize,
    pub t: f64,
    pub dt: f64,
    /// The host view is current (observers that need the full state measure only now).
    pub sample_step: bool,
}

/// Records the Hamiltonian and momentum constraints inside a sphere on sample steps
/// (see [`Z4cGrid::constraints`]): (t, H_rms, |M|_rms, (1/8π)∫√γ φ·M).
#[non_exhaustive]
pub struct ConstraintNorms {
    pub radius: f64,
    pub samples: Vec<[f64; 4]>,
}

impl ConstraintNorms {
    pub fn new(radius: f64) -> Self {
        Self { radius, samples: Vec::new() }
    }
}

impl Observer for ConstraintNorms {
    fn observe(&mut self, view: &View, _psi4: &mut dyn FnMut(&SphereQuadrature) -> Vec<[f64; 2]>) {
        if view.sample_step {
            let c = view.grid.constraints(self.radius);
            self.samples.push([view.t, c.hamiltonian_rms, c.momentum_rms, c.phi_momentum]);
        }
    }
    fn checkpoint_state(&self) -> Vec<f64> {
        self.samples.iter().flatten().copied().collect()
    }
    fn restore(&mut self, state: &[f64]) {
        self.samples = state.chunks_exact(4).map(|c| [c[0], c[1], c[2], c[3]]).collect();
    }
}

/// Z4c, plus any matter of the grid, on the CPU.
pub struct CpuZ4c {
    grid: Z4cGrid,
    params: Z4cParams,
    integrator: Integrator,
    eps_ko: f64,
    du: Vec<f64>,
    weyl: Vec<f64>,
}

impl CpuZ4c {
    /// `eps_ko`: Kreiss–Oliger dissipation strength. Z4c with the default damping and `gauge`; [`Self::from_params`] for
    /// every parameter.
    pub fn new(grid: Z4cGrid, gauge: Gauge, integrator: Integrator, eps_ko: f64) -> Self {
        Self::from_params(grid, Z4cParams::default().with_gauge(gauge), integrator, eps_ko)
    }

    /// As [`Self::new`] with the solver's parameter set.
    pub fn from_params(grid: Z4cGrid, params: Z4cParams, integrator: Integrator, eps_ko: f64) -> Self {
        Self { grid, params, integrator, eps_ko, du: Vec::new(), weyl: Vec::new() }
    }
}

impl Evolver for CpuZ4c {
    fn describe(&self) -> String {
        let m = self.grid.matter().map_or("vacuum".to_string(), |m| m.name().to_string());
        format!("Z4c + {m} on the CPU ({:?})", self.integrator)
    }
    fn host(&self) -> &Z4cGrid {
        &self.grid
    }
    fn em(&self, ix: usize, iy: usize, iz: usize) -> ([f64; 3], [f64; 3]) {
        if !self.grid.has_maxwell() {
            return ([0.0; 3], [0.0; 3]);
        }
        let g = &self.grid;
        ([0, 1, 2].map(|c| g.get(ix, iy, iz, Z_E + c)), [0, 1, 2].map(|c| g.get(ix, iy, iz, Z_B + c)))
    }
    fn register_sphere(&mut self, _sphere: &SphereQuadrature) -> Result<()> {
        Ok(())
    }
    fn before_observe(&mut self, _step: usize, _sample_step: bool) -> Result<()> {
        self.weyl = self.grid.weyl_fields();
        Ok(())
    }
    fn psi4(&mut self, sphere: &SphereQuadrature) -> Result<Vec<[f64; 2]>> {
        Ok(sample_psi4(&self.weyl, self.grid.metric_fields(), self.grid.n(), self.grid.h(), sphere))
    }
    fn damping(&self) -> Option<(crate::spacetime::damping::Damping, crate::spacetime::damping::DampingLimit)> {
        Some((self.params.damping, self.integrator.damping_limit()))
    }
    fn step(&mut self, _t: f64, dt: f64) -> Result<()> {
        match self.integrator {
            Integrator::Rk4 => self.grid.step_rk4(dt, &self.params, self.eps_ko),
            Integrator::LowStorageRk4 => {
                if self.du.len() != self.grid.raw().len() {
                    self.du = vec![0.0; self.grid.raw().len()];
                }
                for (a, b) in LSRK_A.iter().zip(LSRK_B.iter()) {
                    let r = self.grid.rhs(&self.params, self.eps_ko);
                    for (d, k) in self.du.iter_mut().zip(&r) {
                        *d = if *a == 0.0 { dt * k } else { a * *d + dt * k };
                    }
                    for (u, d) in self.grid.raw_mut().iter_mut().zip(&self.du) {
                        *u = *u + b * d;
                    }
                }
                self.grid.end_step(&self.params);
            }
        }
        Ok(())
    }
    fn checkpoint_data(&mut self) -> Result<Vec<f64>> {
        Ok(self.grid.raw().to_vec())
    }
    fn restore(&mut self, data: &[f64]) -> Result<()> {
        if data.len() != self.grid.raw().len() {
            return Err(checkpoint_error("grid size differs"));
        }
        self.grid.raw_mut().copy_from_slice(data);
        Ok(())
    }
}

/// Maxwell plus linearised gravity (Lorenz gauge) on the CPU, observed through its Z4c image.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct CpuLinear {
    lin: LinearGrid,
    eps_ko: f64,
    image: Z4cGrid,
    weyl: Vec<f64>,
}

impl CpuLinear {
    pub fn new(lin: LinearGrid, eps_ko: f64) -> Self {
        let image = z4c_image(&lin);
        Self { lin, eps_ko, image, weyl: Vec::new() }
    }
}

impl Evolver for CpuLinear {
    fn describe(&self) -> String {
        "linear Maxwell + gravity on the CPU (RK4)".into()
    }
    fn host(&self) -> &Z4cGrid {
        &self.image
    }
    fn em(&self, ix: usize, iy: usize, iz: usize) -> ([f64; 3], [f64; 3]) {
        let l = &self.lin;
        ([0, 1, 2].map(|c| l.get(ix, iy, iz, OFF_E + c)), [0, 1, 2].map(|c| l.get(ix, iy, iz, OFF_B + c)))
    }
    fn register_sphere(&mut self, _sphere: &SphereQuadrature) -> Result<()> {
        Ok(())
    }
    fn before_observe(&mut self, _step: usize, _sample_step: bool) -> Result<()> {
        self.image = z4c_image(&self.lin);
        self.weyl = self.image.weyl_fields();
        Ok(())
    }
    fn psi4(&mut self, sphere: &SphereQuadrature) -> Result<Vec<[f64; 2]>> {
        Ok(sample_psi4(&self.weyl, self.image.metric_fields(), self.image.n(), self.image.h(), sphere))
    }
    fn step(&mut self, t: f64, dt: f64) -> Result<()> {
        let cfg = LinearConfig { source: GravitySource::Electromagnetic, current: None, eps_ko: self.eps_ko };
        linear_step_rk4(&mut self.lin, t, dt, &cfg);
        Ok(())
    }
    fn checkpoint_data(&mut self) -> Result<Vec<f64>> {
        Ok(self.lin.raw().to_vec())
    }
    fn restore(&mut self, data: &[f64]) -> Result<()> {
        if data.len() != self.lin.raw().len() {
            return Err(checkpoint_error("grid size differs"));
        }
        self.lin.raw_mut().copy_from_slice(data);
        Ok(())
    }
}

/// Where and how often to save checkpoints.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct CheckpointConfig {
    pub path: PathBuf,
    pub minutes: f64,
    /// The run's full configuration (e.g. the run-file text): a checkpoint written under a
    /// different configuration is refused on resume.
    pub config: String,
    /// Extra numbers to keep with the checkpoint (e.g. results of the initial-data solve).
    pub meta: Vec<f64>,
}

impl CheckpointConfig {
    /// Save to `path` every `minutes`; `config` identifies the run. No extra numbers.
    pub fn new(path: impl Into<PathBuf>, minutes: f64, config: impl Into<String>) -> Self {
        Self { path: path.into(), minutes, config: config.into(), meta: Vec::new() }
    }

    /// With extra numbers to keep in the checkpoint.
    pub fn meta(mut self, meta: Vec<f64>) -> Self {
        self.meta = meta;
        self
    }
}

/// An evolver, observers, the time grid and checkpoints.
pub struct Simulation {
    evolver: Box<dyn Evolver>,
    observers: Vec<Box<dyn Observer>>,
    dt: f64,
    steps: usize,
    sample_every: usize,
    checkpoint: Option<CheckpointConfig>,
    first_step: usize,
    resumed_meta: Option<Vec<f64>>,
    /// The lineage of the checkpoint this run resumed from, with this resume added.
    lineage: Option<toml::Table>,
}

impl Simulation {
    /// Evolve to `t_end` with dt = `dt_factor`·h (the run takes round(t_end/dt) steps).
    pub fn new(evolver: Box<dyn Evolver>, t_end: f64, dt_factor: f64) -> Self {
        let h = evolver.host().h();
        let dt = dt_factor * h;
        let steps = (t_end / dt).round() as usize;
        Self { evolver, observers: Vec::new(), dt, steps, sample_every: 4, checkpoint: None, first_step: 0, resumed_meta: None, lineage: None }
    }

    /// Add an observer (observers are called in the order added).
    pub fn observe(&mut self, o: Box<dyn Observer>) -> &mut Self {
        self.observers.push(o);
        self
    }

    /// Full-state observations every `k` steps (and on the last step). Default 4.
    pub fn sample_every(&mut self, k: usize) -> &mut Self {
        self.sample_every = k.max(1);
        self
    }

    /// Save checkpoints; if one exists for this configuration, resume from it. Checkpoints are the container of
    /// [`crate::run::checkpoint`] (system `single_grid`); a version-3 checkpoint of roemer 0.9 is read
    /// ([`crate::run::checkpoint::legacy`]) and, at its first resume, kept as `<path>.v09`.
    pub fn checkpoint(&mut self, cfg: CheckpointConfig, log: &mut dyn FnMut(&str)) -> Result<&mut Self> {
        if let Some(op) = crate::run::resume::open(&cfg.path, None, true, log).map_err(checkpoint_error)? {
            use crate::run::resume::SavedIdentity;
            let config = match &op.identity {
                SavedIdentity::V1(t) | SavedIdentity::Config(t) => t.as_str(),
                SavedIdentity::V2(_) => return Err(checkpoint_error(format!("{}: a checkpoint of a run file, not of a Simulation", cfg.path.display()))),
            };
            if config != cfg.config {
                return Err(checkpoint_error(format!("{} was written by a different configuration", cfg.path.display())));
            }
            if op.clock.steps != self.steps {
                return Err(checkpoint_error("checkpoint from a run with a different number of steps"));
            }
            let data = op.f64s("grid.data").map_err(checkpoint_error)?;
            self.evolver.restore(data)?;
            let states: Vec<&[f64]> = (0..).map_while(|i| op.ck.section(&format!("observer/{i}/simulation")).and_then(|s| s.as_f64())).collect();
            if states.len() != self.observers.len() {
                return Err(checkpoint_error("observer count differs"));
            }
            for (o, st) in self.observers.iter_mut().zip(states) {
                o.restore(st);
            }
            self.first_step = op.clock.step;
            self.resumed_meta = Some(op.f64s("simulation.meta").map_err(checkpoint_error)?.to_vec());
            self.lineage = Some(crate::run::resume::resumed(&op, &[], self.first_step as f64 * self.dt));
            log(&format!("resumed from checkpoint at step {}/{}", self.first_step, self.steps));
        }
        self.checkpoint = Some(cfg);
        Ok(self)
    }

    /// The `meta` numbers of the checkpoint this run resumed from, if any.
    pub fn resumed_meta(&self) -> Option<&[f64]> {
        self.resumed_meta.as_deref()
    }

    pub fn dt(&self) -> f64 {
        self.dt
    }
    pub fn steps(&self) -> usize {
        self.steps
    }
    pub fn evolver(&self) -> &dyn Evolver {
        self.evolver.as_ref()
    }

    /// Run to the end. The checkpoint (if any) is kept: remove it with [`remove_checkpoint`]
    /// once the results are safely written (a kill in between then loses nothing).
    pub fn run(&mut self, log: impl FnMut(&str)) -> Result<()> {
        self.run_until(log, None).map(|_| ())
    }

    /// Run, stopping before step `halt_at` with a checkpoint written. Returns `false` if halted. Steps through the
    /// one run loop ([`crate::run::drive`]) with the system [`crate::run::systems::single_grid::SingleGrid`].
    pub fn run_until(&mut self, mut log: impl FnMut(&str), halt_at: Option<usize>) -> Result<bool> {
        use crate::run::systems::single_grid::{SimObserver, SingleGrid};
        use crate::run::{drive, CkSpec, Clock, DriveSpec, Ending, Env, ObserverSlot, SlotLayout, SystemKind};
        let mut spheres: Vec<SphereQuadrature> = Vec::new();
        for o in &self.observers {
            for s in o.spheres() {
                if !spheres.iter().any(|x| sphere_key(x) == sphere_key(&s)) {
                    let (n, h) = (self.evolver.host().n(), self.evolver.host().h());
                    let most = ((n - 1) as f64 / 2.0 - crate::spacetime::z4c_grid::PSI4_MARGIN) * h;
                    if s.radius > most + 1e-9 * h {
                        log(&format!(
                            "warning: Ψ₄ on the sphere of radius {} is wrong: nearer than {} cells to the grid's face there is no Ψ₄, and it is taken as zero; the largest radius here is {most}",
                            s.radius,
                            crate::spacetime::z4c_grid::PSI4_MARGIN
                        ));
                    }
                    self.evolver.register_sphere(&s)?;
                    spheres.push(s);
                }
            }
        }
        let (dt, steps) = (self.dt, self.steps);
        let ckpt = self.checkpoint.as_ref().map(|ck| {
            let mut id = toml::Table::new();
            id.insert("version".into(), toml::Value::Integer(2));
            id.insert("config".into(), toml::Value::String(ck.config.clone()));
            let lineage = self.lineage.clone().unwrap_or_else(|| crate::run::resume::started(&[]));
            CkSpec { path: ck.path.clone(), minutes: ck.minutes, header: crate::run::resume::header(SystemKind::SingleGrid, id, None, lineage, &[]), keep_last: false }
        });
        let meta = self.checkpoint.as_ref().map_or(Vec::new(), |c| c.meta.clone());
        let ck_path = self.checkpoint.as_ref().map_or(String::new(), |c| c.path.display().to_string());
        let mut sys = SingleGrid::new(&mut *self.evolver, spheres, self.sample_every, steps, meta, ck_path);
        let mut slots: Vec<ObserverSlot> = self
            .observers
            .iter_mut()
            .map(|o| ObserverSlot { kind: "simulation".into(), series: String::new(), every: 0.0, next: 0.0, layout: SlotLayout::StateOnly, obs: Box::new(SimObserver(o)) })
            .collect();
        let clock = Clock { t0: 0.0, dt, first: self.first_step, steps };
        let mut env = Env::new("simulation", None, clock, &mut log);
        let spec = DriveSpec { checkpoint: ckpt, stop_after: halt_at, output: None, t_end: steps as f64 * dt };
        match drive(&mut sys, &mut slots, &mut [], &mut env, &spec) {
            Ok(Ending::Completed | Ending::EndedByObserver) => Ok(true),
            Ok(Ending::Stopped) => Ok(false),
            Err(e) => Err(sys.error.take().unwrap_or_else(|| {
                let m = e.to_string();
                checkpoint_error(m.strip_prefix("checkpoint: ").unwrap_or(&m))
            })),
        }
    }

    /// The observers, for reading their results after the run.
    pub fn observers(&self) -> &[Box<dyn Observer>] {
        &self.observers
    }

    /// Take the observers out (to downcast and collect results).
    pub fn into_observers(self) -> Vec<Box<dyn Observer>> {
        self.observers
    }
}

/// Remove a checkpoint, its `.prev` and a leftover `.tmp` (call after the run's results are written).
pub fn remove_checkpoint(path: &Path) {
    crate::run::checkpoint::remove(path);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flat_grid(n: usize) -> crate::spacetime::z4c_grid::Z4cGrid {
        use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
        let mut g = Z4cGrid::new(n, 0.5, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
        g
    }

    fn sim(g: crate::spacetime::z4c_grid::Z4cGrid, path: &Path, log: &mut dyn FnMut(&str)) -> Simulation {
        let mut s = Simulation::new(Box::new(CpuZ4c::new(g, Gauge::default(), Integrator::Rk4, 0.0)), 1.0, 0.25);
        s.observe(Box::new(ConstraintNorms::new(1.5)));
        s.checkpoint(CheckpointConfig { path: path.to_path_buf(), minutes: 1e9, config: "cfg".into(), meta: vec![1.0] }, log).unwrap();
        s
    }

    /// Checkpoint rotation and guards (moved from an earlier runner; since 0.10 on the container of
    /// [`crate::run::checkpoint`]): the previous checkpoint kept, a damaged or missing current one replaced by it, a
    /// blown-up state refused with both good files kept.
    #[test]
    fn checkpoint_rotation_and_guards() {
        let dir = std::env::temp_dir().join(format!("ckpt_rot_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let path = dir.join("run.ckpt");
        let mut log = |l: &str| println!("{l}");
        let step_of = |p: &Path| crate::run::resume::open(p, None, false, &mut |_| {}).unwrap().unwrap().clock.step;
        assert!(!sim(flat_grid(13), &path, &mut log).run_until(&mut log, Some(3)).unwrap());
        let mut b = sim(flat_grid(13), &path, &mut log);
        assert_eq!(b.resumed_meta(), Some(&[1.0][..]));
        assert!(!b.run_until(&mut log, Some(6)).unwrap());
        assert_eq!(step_of(&path), 6);
        assert_eq!(step_of(&crate::run::checkpoint::prev_path(&path)), 3);
        // a damaged latest file: resume from .prev
        std::fs::write(&path, [0u8; 20]).unwrap();
        assert_eq!(step_of(&path), 3);
        // killed between the two renames: only .prev exists
        std::fs::remove_file(&path).unwrap();
        assert_eq!(step_of(&path), 3);
        remove_checkpoint(&path);
        assert!(!path.exists() && !crate::run::checkpoint::prev_path(&path).exists());
        // a blown-up state is refused and the good files stay
        assert!(!sim(flat_grid(13), &path, &mut log).run_until(&mut log, Some(3)).unwrap());
        let mut nan = flat_grid(13);
        nan.raw_mut()[5] = f64::NAN;
        let mut c = Simulation::new(Box::new(CpuZ4c::new(nan, Gauge::default(), Integrator::Rk4, 0.0)), 1.0, 0.25);
        let other = dir.join("nan.ckpt");
        c.checkpoint(CheckpointConfig { path: other.clone(), minutes: 1e9, config: "cfg".into(), meta: vec![] }, &mut log).unwrap();
        let err = c.run_until(&mut log, Some(2)).unwrap_err();
        assert!(err.to_string().contains("not finite"), "{err}");
        assert!(!other.exists());
        assert_eq!(step_of(&path), 3);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A resume under a different configuration is refused (review C3).
    #[test]
    fn checkpoint_refuses_a_different_configuration() {
        use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
        let dir = std::env::temp_dir().join(format!("ckpt_cfg_{}", std::process::id()));
        let path = dir.join("run.ckpt");
        let grid = || {
            let mut g = Z4cGrid::new(13, 0.5, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
            g
        };
        let mut log = |l: &str| println!("{l}");
        let mut a = Simulation::new(Box::new(CpuZ4c::new(grid(), Gauge::default(), Integrator::Rk4, 0.0)), 1.0, 0.25);
        a.checkpoint(CheckpointConfig { path: path.clone(), minutes: 1e9, config: "A".into(), meta: vec![] }, &mut log).unwrap();
        assert!(!a.run_until(&mut log, Some(2)).unwrap());
        let mut b = Simulation::new(Box::new(CpuZ4c::new(grid(), Gauge::default(), Integrator::Rk4, 0.0)), 1.0, 0.25);
        let r = b.checkpoint(CheckpointConfig { path: path.clone(), minutes: 1e9, config: "B".into(), meta: vec![] }, &mut log);
        assert!(matches!(r, Err(Error::Checkpoint { message: m }) if m.contains("different configuration")));
        let _ = std::fs::remove_dir_all(&dir);
    }
}
