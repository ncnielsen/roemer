//! What the loop evolves: the [`System`] trait and what it hands to observers and controllers.

use super::Env;
use crate::analysis::sampler::Sampler;
use crate::run::checkpoint::{Checkpoint, Section};

/// The kinds of system.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum SystemKind {
    /// Vacuum spacetime on refinement boxes (black holes): `RefinedTree`.
    VacuumTree,
    /// A star on one level: `FluidZ4c`.
    PointStar,
    /// Stars on refinement boxes: `FluidTree`.
    FluidTree,
    /// One grid behind an `Evolver` (the library's `Simulation`).
    SingleGrid,
    /// A radiation universe on a periodic box: `crate::spacetime::cosmology::run::CosmoSystem`.
    Cosmology,
    /// A system an extension provides.
    Ext(&'static str),
}

impl SystemKind {
    /// The name written in a checkpoint's header (`system = …`).
    pub fn name(&self) -> String {
        match self {
            SystemKind::VacuumTree => "vacuum_tree".into(),
            SystemKind::PointStar => "point_star".into(),
            SystemKind::FluidTree => "fluid_tree".into(),
            SystemKind::SingleGrid => "single_grid".into(),
            SystemKind::Cosmology => "cosmology".into(),
            SystemKind::Ext(n) => format!("ext:{n}"),
        }
    }
}

/// What an observer or a controller needs copied back from the GPU (nothing on the processor).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Need {
    Nothing,
    All,
    /// The boxes of one level.
    Level(usize),
    /// The shift (puncture tracking).
    Shift,
    /// D and ρ of every cell (the stars' centres of rest mass).
    Density,
}

impl Need {
    /// The union of two needs (the larger).
    pub fn or(self, other: Need) -> Need {
        match (self, other) {
            (Need::Nothing, x) | (x, Need::Nothing) => x,
            (a, b) if a == b => a,
            _ => Need::All,
        }
    }
}

/// A step or a controller that failed. The loop writes the output with the `result` attribute "failed at t = …: <the
/// error>", or `result` where it is given, and returns `error`.
#[derive(Clone, Debug, PartialEq)]
pub struct StepFailure {
    pub error: crate::Error,
    pub result: Option<String>,
    /// The box named by the failure, when the system knows it ([`crate::Error::offending_box`], not parsed from
    /// the message).
    pub offending_box: Option<(usize, usize)>,
}

impl StepFailure {
    /// An error, with the loop's text as `result`.
    pub fn raw(error: impl Into<crate::Error>) -> Self {
        let error = error.into();
        Self { offending_box: error.offending_box(), error, result: None }
    }

    /// An error with a text of its own for the output's `result` attribute.
    pub fn recorded(error: impl Into<crate::Error>, result: impl Into<String>) -> Self {
        let error = error.into();
        Self { offending_box: error.offending_box(), error, result: Some(result.into()) }
    }
}

impl From<String> for StepFailure {
    fn from(m: String) -> Self {
        Self::raw(m)
    }
}

impl From<crate::Error> for StepFailure {
    fn from(e: crate::Error) -> Self {
        Self::raw(e)
    }
}

/// How a checkpoint's state is taken over.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Restore {
    /// The same run continues.
    Resume,
    /// Another run file branches from the state; `same_step`: with the original's time step (else the time history
    /// is dropped and steps count from the checkpoint's time).
    Branch { same_step: bool },
}

/// What happens when the state is not finite at a checkpoint.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NanAtCheckpoint {
    /// Log, skip the checkpoint (the last good one stays) and carry on (the runners).
    Skip,
    /// Return an error (Simulation).
    Error,
}

/// The progress lines.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Progress {
    /// `<name>: t = … / t_end (… s)` every this many steps (the runners: 10).
    Runner(usize),
    /// The observers' own lines every this many steps (Simulation: 50).
    Observers(usize),
}

/// The behaviours that differ between the systems and are kept as they were (design section 0).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Policy {
    pub nan_at_checkpoint: NanAtCheckpoint,
    pub progress: Progress,
    /// Wall-clock time per phase in the log and the output's `timing` (vacuum runs).
    pub timing: bool,
    /// Also refuse a checkpoint whose observer states are not finite (Simulation).
    pub scan_observers: bool,
    /// At the end: the `result` attribute, the output written, the checkpoints removed, a closing log line (the
    /// runners; Simulation leaves this to its caller).
    pub finish: bool,
    /// The log lines at a stop and at the end (`== <name>: …`).
    pub closing_lines: bool,
}

/// What observers see.
#[derive(Clone, Copy)]
#[non_exhaustive]
pub enum SystemView<'a> {
    Tree(&'a super::systems::vacuum_tree::VacuumTree),
    Star(&'a super::systems::point_star::PointStar),
    FluidTree(&'a super::systems::fluid_tree::FluidTreeSystem),
    Grid(super::systems::single_grid::GridView<'a>),
    /// A system defined outside `run/` (the GH system of 0.11, `crate::spacetime::gh::run`): observers downcast it.
    Ext(&'a dyn std::any::Any),
    Cosmology(&'a crate::spacetime::cosmology::run::CosmoSystem),
}

impl<'a> SystemView<'a> {
    /// The system's boxes; `None` for a system whose observers are its own.
    pub(crate) fn sampler(&self) -> Option<Sampler<'a>> {
        match *self {
            SystemView::Tree(v) => Some(Sampler::of_tree(&v.r, v.grid_centre).with_holes(v.total_mass, v.far_metric)),
            SystemView::Star(v) => Some(Sampler::of_star(&v.fz)),
            SystemView::FluidTree(v) => Some(Sampler::of_stars(&v.ft, v.centre)),
            _ => None,
        }
    }

    /// [`Self::sampler`] of a system whose observers [`super::observers`] makes.
    pub(crate) fn boxes(&self) -> Sampler<'a> {
        self.sampler().expect("an observer of boxes on a system that has them")
    }

    /// The rest-mass budget's counters, of stars on refinement boxes.
    pub(crate) fn budget(&self) -> Option<crate::hydro::fluid_budget::FluidBudget> {
        match self {
            SystemView::FluidTree(v) => Some(v.budget()),
            _ => None,
        }
    }
}

/// The evolved system. The loop ([`super::drive::drive`]) calls these in a fixed order (see there).
pub trait System {
    fn kind(&self) -> SystemKind;
    fn policy(&self) -> Policy;
    /// Whether a run file with a later `t_end` can continue a kept checkpoint (`roemer run --from`).
    fn can_branch(&self) -> bool {
        true
    }
    /// The time of step `s` when the system's steps are not of one size (the cosmological Δτ grows with τ), else
    /// `None`: the clock's `t0 + s·dt`.
    fn time_at(&self, _s: usize) -> Option<f64> {
        None
    }
    /// Evolved elsewhere than in the processor objects (the GPU): those are brought up to date by [`Self::sync`].
    fn on_device(&self) -> bool {
        false
    }
    /// Before the first step, after any restore: e.g. make the GPU stepper from the processor objects.
    fn start(&mut self, _env: &mut Env) -> Result<(), String> {
        Ok(())
    }
    /// Bring the processor objects up to date for step `s`: everything when `fresh`, else what the per-step
    /// observers need (`need`). A no-op on the processor.
    fn sync(&mut self, s: usize, fresh: bool, need: Need) -> Result<(), String>;
    /// The per-step check (each system's own, as before).
    fn quick_finite(&self) -> bool;
    /// What the constraint damping asks of the time step from here (`dt`: the clock's), with the largest lapse of the
    /// processor's copy, which the loop has just brought up to date; `None` for a system without such damping.
    fn damping_load(&self, _dt: f64) -> Option<crate::spacetime::damping::DampingLoad> {
        None
    }
    /// The points at which the floor of χ acts, in the processor's copy that the loop has just brought up to date; `None`
    /// for a system without that floor in its evolution, or when the copy is not up to date.
    fn chi_floor(&self) -> Option<crate::spacetime::chi_floor::FloorCount> {
        None
    }
    /// Where the state a checkpoint holds is not finite: `Some(where)` (may be empty), else `None`.
    fn non_finite(&self) -> Option<String>;
    /// What is wrong with a state that is finite, but from which the run may not go on: then it ends with this reason, and no
    /// checkpoint holds that state. Asked of the processor's copy, which the loop has just brought up to date.
    fn refused_state(&self) -> Option<String> {
        None
    }
    /// Bring up to date what only a checkpoint before step `s` reads (after [`Self::sync`], before [`Self::non_finite`]).
    fn before_checkpoint(&mut self, _s: usize) -> Result<(), String> {
        Ok(())
    }
    /// The error (its message also the output's `result`) when [`Self::quick_finite`] fails, after anything the system records
    /// for it (a failure snapshot).
    fn on_non_finite(&mut self, env: &mut Env) -> crate::Error {
        crate::Error::numerics(format!("non-finite state at t = {}", env.t))
    }
    /// The checkpoint sections of the state (`tree.*`, `fluid.*`, `grid.*`).
    fn save(&mut self) -> Result<Vec<Section>, String>;
    /// Take the state over from a checkpoint (its own system's sections).
    fn restore(&mut self, ck: &Checkpoint, mode: Restore) -> crate::Result<()>;
    /// After [`Self::restore`] of the run's own checkpoint: the next step is `s`, at time `t` (for a system that keeps them itself).
    fn goes_on_at(&mut self, _s: usize, _t: f64) {}
    fn view(&self) -> SystemView<'_>;
    /// One step from `env.t` (and what belongs to it: notes in the output and the log).
    fn step(&mut self, env: &mut Env) -> Result<(), StepFailure>;
    /// At the end, before the `result` attribute.
    fn finish(&mut self, _env: &mut Env) {}
}
