//! `SingleGrid`: one grid behind an [`Evolver`] (the library's [`crate::run::simulation::Simulation`], on the processor
//! or a GPU backend). Its observers are Simulation's own ([`crate::run::simulation::Observer`]), each wrapped as an
//! observer of the loop that is due at every step; Ψ₄ is sampled on their spheres before they observe.
//!
//! Checkpoint sections: `grid.data` (the evolved state), `simulation.meta` (the caller's numbers),
//! `observer/<i>/simulation` (each observer's state). The configuration text is the identity (`[identity] config`).

use crate::run::checkpoint::{Checkpoint, Section};
use crate::run::observer::{ObserveCx, StepObserver};
use crate::run::system::{NanAtCheckpoint, Need, Policy, Progress, Restore, StepFailure, System, SystemKind, SystemView};
use crate::run::Env;
use crate::run::simulation::{sphere_key, Error, Evolver, View};
use crate::spacetime::chi_floor::FloorCount;
use crate::spacetime::damping::DampingLoad;
use crate::analysis::sphere::SphereQuadrature;

/// What Simulation's observers see: the evolver after `before_observe`, the Ψ₄ samples of the step.
#[derive(Clone, Copy)]
#[non_exhaustive]
pub struct GridView<'a> {
    pub evolver: &'a dyn Evolver,
    pub samples: &'a [(u64, Vec<[f64; 2]>)],
    pub step: usize,
    pub steps: usize,
    pub sample_step: bool,
}

/// The system.
pub struct SingleGrid<'e> {
    evolver: &'e mut dyn Evolver,
    spheres: Vec<SphereQuadrature>,
    samples: Vec<(u64, Vec<[f64; 2]>)>,
    sample_every: usize,
    steps: usize,
    step: usize,
    sample_step: bool,
    meta: Vec<f64>,
    /// The checkpoint's path (for the message of a refused checkpoint).
    ck_path: String,
    /// The evolver's error that stopped the run (returned as it is by Simulation).
    pub error: Option<Error>,
}

impl<'e> SingleGrid<'e> {
    pub fn new(evolver: &'e mut dyn Evolver, spheres: Vec<SphereQuadrature>, sample_every: usize, steps: usize, meta: Vec<f64>, ck_path: String) -> Self {
        Self { evolver, spheres, samples: Vec::new(), sample_every, steps, step: 0, sample_step: false, meta, ck_path, error: None }
    }

    fn keep<T>(&mut self, r: crate::run::simulation::Result<T>) -> Result<T, String> {
        r.map_err(|e| {
            let m = e.to_string();
            self.error = Some(e);
            m
        })
    }
}

impl System for SingleGrid<'_> {
    fn kind(&self) -> SystemKind {
        SystemKind::SingleGrid
    }
    fn policy(&self) -> Policy {
        Policy { nan_at_checkpoint: NanAtCheckpoint::Error, progress: Progress::Observers(50), timing: false, scan_observers: true, finish: false, closing_lines: false }
    }
    fn sync(&mut self, s: usize, _fresh: bool, _need: Need) -> Result<(), String> {
        self.step = s;
        self.sample_step = s % self.sample_every == 0 || s == self.steps;
        let r = self.evolver.before_observe(s, self.sample_step);
        self.keep(r)?;
        // Ψ₄ on every registered sphere first (GPU: sampled on the card), then the observers with a read-only view
        let mut samples = Vec::with_capacity(self.spheres.len());
        for i in 0..self.spheres.len() {
            let r = self.evolver.psi4(&self.spheres[i]);
            samples.push((sphere_key(&self.spheres[i]), self.keep(r)?));
        }
        self.samples = samples;
        Ok(())
    }
    fn quick_finite(&self) -> bool {
        true
    }
    fn damping_load(&self, dt: f64) -> Option<DampingLoad> {
        // (the host's view is up to date on sample steps only)
        let (damping, limit) = self.evolver.damping().filter(|_| self.sample_step)?;
        DampingLoad::of(damping, dt, limit, || self.evolver.host().largest_lapse())
    }
    fn chi_floor(&self) -> Option<FloorCount> {
        // (the host's view is up to date on sample steps only)
        self.sample_step.then(|| self.evolver.host().chi_floor())
    }
    fn non_finite(&self) -> Option<String> {
        // (the evolved state is downloaded and checked when it is saved)
        None
    }
    fn save(&mut self) -> Result<Vec<Section>, String> {
        let r = self.evolver.checkpoint_data();
        let data = self.keep(r)?;
        if !data.iter().all(|x| x.is_finite()) {
            return Err(format!("checkpoint: state not finite before step {}: checkpoint refused, {} and its .prev kept", self.step, self.ck_path));
        }
        Ok(vec![Section::f64("grid.data", 1, data), Section::f64("simulation.meta", 1, self.meta.clone())])
    }
    fn restore(&mut self, ck: &Checkpoint, _mode: Restore) -> crate::Result<()> {
        let data = ck.section("grid.data").and_then(|s| s.as_f64()).ok_or("checkpoint: no grid.data")?.to_vec();
        let r = self.evolver.restore(&data);
        self.keep(r).map_err(Into::into)
    }
    fn view(&self) -> SystemView<'_> {
        SystemView::Grid(GridView { evolver: &*self.evolver, samples: &self.samples, step: self.step, steps: self.steps, sample_step: self.sample_step })
    }
    fn step(&mut self, env: &mut Env) -> Result<(), StepFailure> {
        let r = self.evolver.step(env.t, env.clock.dt);
        self.keep(r).map_err(StepFailure::raw)
    }
}

/// One of Simulation's observers as an observer of the loop: due at every step.
pub struct SimObserver<'o>(pub &'o mut Box<dyn crate::run::simulation::Observer>);

fn with_view<R>(g: &GridView, t: f64, dt: f64, f: impl FnOnce(&View, &mut dyn FnMut(&SphereQuadrature) -> Vec<[f64; 2]>) -> R) -> R {
    let ev = g.evolver;
    let em = |ix, iy, iz| ev.em(ix, iy, iz);
    let view = View { grid: ev.host(), em: &em, step: g.step, steps: g.steps, t, dt, sample_step: g.sample_step };
    let samples = g.samples;
    let mut psi4 = |sph: &SphereQuadrature| {
        let key = sphere_key(sph);
        samples.iter().find(|(k, _)| *k == key).map(|(_, v)| v.clone()).expect("sphere not registered by this observer")
    };
    f(&view, &mut psi4)
}

impl StepObserver for SimObserver<'_> {
    fn is_due(&self, _next: f64, _t: f64, _s: usize) -> bool {
        true
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let SystemView::Grid(g) = cx.view else { unreachable!("a Simulation observer on another system") };
        let o = &mut self.0;
        with_view(&g, cx.t, cx.dt, |v, psi4| o.observe(v, psi4));
        Ok(None)
    }
    fn at_step(&mut self, _next: &mut f64, _every: f64, cx: &mut ObserveCx) -> crate::Result<bool> {
        self.observe(cx)?;
        Ok(true)
    }
    fn log_line(&self, cx: &ObserveCx) -> Option<String> {
        let SystemView::Grid(g) = cx.view else { unreachable!("a Simulation observer on another system") };
        with_view(&g, cx.t, cx.dt, |v, _| self.0.log_line(v))
    }
    fn save(&self) -> Vec<f64> {
        self.0.checkpoint_state()
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> crate::Result<()> {
        self.0.restore(v);
        Ok(())
    }
}
