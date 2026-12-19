//! One run loop for every system (0.10 step 1, phase 2; design `design_0.10_step1.md`, sections 1 and 2).
//!
//! - [`drive::drive`] is **the** loop: checkpoints, GPU synchronisation, observers, controllers, the finiteness
//!   checks, the output and the end of a run happen there, in one order, for every system.
//! - [`System`] is what it evolves: [`systems::single_grid`] (the library's [`crate::run::simulation::Simulation`]),
//!   [`systems::vacuum_tree`] (black holes on refinement boxes), [`systems::point_star`] (a star on one level) and
//!   [`systems::fluid_tree`] (stars on refinement boxes).
//! - [`Observer`]s measure (one per `[[observe]]`), [`Controller`]s act between steps (tracking, moving boxes,
//!   regridding, excision, counters). Both keep their state in named checkpoint sections.
//! - [`Clock`]: step `s` is at `t0 + s·dt`.
//! - Checkpoints are the 0.10 container ([`crate::run::checkpoint`]); checkpoints of 0.9 are read through
//!   [`crate::run::checkpoint::legacy`] ([`resume::open`]), and the first resume from one keeps a copy of it as
//!   `<name>.ckpt.v09` (0.9 cannot read the new format).
//!
//! The behaviours that differed between the 0.9 loops are kept as each system's [`Policy`].
//!
//! Since 0.10 (interface review B9) this module also holds everything else about running: run files
//! ([`runfile`], TOML), running one ([`runner`]), the extension registry ([`registry`], [`extension`]), checkpoints
//! ([`checkpoint`]), the output file ([`output`]) and the library's own loop for your code
//! ([`simulation::Simulation`] advancing an [`simulation::Evolver`]).

pub mod checkpoint;
pub mod clock;
pub mod controller;
pub mod drive;
pub mod extension;
pub mod observer;
pub mod output;
pub mod registry;
pub mod residency;
pub mod resume;
pub mod runfile;
pub mod runner;
pub mod simulation;
pub mod system;
pub mod systems;

pub use clock::Clock;
pub use controller::Controller;
pub use drive::{drive, CkSpec, DriveSpec, Ending};
pub use observer::{ObserveCx, Observer, ObserverSlot, Shared, SlotLayout};
pub use system::{Need, Policy, Restore, StepFailure, System, SystemKind, SystemView};

use crate::run::output::RunOutput;
use std::path::PathBuf;
use std::time::Instant;

/// What the loop, the system, the observers and the controllers share during a run.
pub struct Env<'a> {
    /// The run's name (log lines, file names).
    pub name: String,
    /// The output folder (failure snapshots, 3D output), if the run has one.
    pub out_dir: Option<PathBuf>,
    /// The run's output so far.
    pub out: RunOutput,
    pub shared: Shared,
    pub times: PhaseTimes,
    pub clock: Clock,
    /// The current step and its time.
    pub s: usize,
    pub t: f64,
    /// When the run (or its resume) started.
    pub start: Instant,
    log: &'a mut dyn FnMut(&str),
}

impl<'a> Env<'a> {
    pub fn new(name: &str, out_dir: Option<PathBuf>, clock: Clock, log: &'a mut dyn FnMut(&str)) -> Self {
        Self { name: name.to_string(), out_dir, out: RunOutput::new(), shared: Shared::default(), times: PhaseTimes::default(), clock, s: clock.first, t: clock.t(clock.first), start: Instant::now(), log }
    }

    /// A line in the run's log.
    pub fn log(&mut self, line: &str) {
        (self.log)(line)
    }

    /// The log, for code that takes a closure.
    pub fn logger(&mut self) -> &mut dyn FnMut(&str) {
        &mut *self.log
    }
}

/// Wall-clock time per phase of a run (roadmap 3v-a): reported in the log at the end and stored in the output as
/// the attribute `timing` (vacuum runs, [`Policy::timing`]), so that where the time goes is known before anything is
/// optimised. On the GPU the steps are asynchronous: their time is counted where the processor waits for them (a
/// download or the next launch), mostly under "evolution" and "download".
#[derive(Default)]
pub struct PhaseTimes(Vec<(String, f64)>);

impl PhaseTimes {
    /// Add the time since `since` to `phase`.
    pub fn add(&mut self, phase: &str, since: Instant) {
        let dt = since.elapsed().as_secs_f64();
        match self.0.iter_mut().find(|(p, _)| p == phase) {
            Some(e) => e.1 += dt,
            None => self.0.push((phase.to_string(), dt)),
        }
    }

    /// One entry per phase, largest first, with its share of `total` seconds.
    pub fn report(&self, total: f64) -> String {
        let mut v = self.0.clone();
        v.sort_by(|a, b| b.1.total_cmp(&a.1));
        let counted: f64 = v.iter().map(|e| e.1).sum();
        v.push(("other".into(), (total - counted).max(0.0)));
        v.iter().map(|(p, t)| format!("{p}: {t:.1} s ({:.1}%)", 100.0 * t / total.max(1e-9))).collect::<Vec<_>>().join("; ")
    }
}

/// The output attribute that lists the programs that resumed a run: the output (and its `version` and
/// `git_commit`) comes from the checkpoint, i.e. from the program that started the run.
pub const RESUMED_BY: &str = "resumed_by";

fn attr<'v>(attrs: &[(&str, &'v str)], k: &str) -> &'v str {
    attrs.iter().find(|(a, _)| *a == k).map_or("unknown", |(_, v)| *v)
}

/// The resuming program's entry: `version … (git …) at <UTC> from t = <t>`.
fn resume_entry(attrs: &[(&str, &str)], t: f64) -> String {
    format!("version {} (git {}) at {} from t = {t}", attr(attrs, "version"), attr(attrs, "git_commit"), utc_now())
}

/// On a resume: append the resuming program's `version` and `git_commit` (from `attrs`, as `roemer` passes them),
/// the time (UTC) and the run's time `t` to the output's [`RESUMED_BY`] ("; " between resumes).
pub fn note_resume(out: &mut RunOutput, attrs: &[(&str, &str)], t: f64) {
    let entry = resume_entry(attrs, t);
    let all = match out.attr(RESUMED_BY) {
        Some(v) if !v.is_empty() => format!("{v}; {entry}"),
        _ => entry,
    };
    out.set_attr(RESUMED_BY, &all);
}

/// The time now as "YYYY-MM-DD hh:mm:ss UTC" (civil date from the days since 1970, H. Hinnant's algorithm).
pub fn utc_now() -> String {
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs()) as i64;
    let (days, rem) = (secs.div_euclid(86_400), secs.rem_euclid(86_400));
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!("{y:04}-{m:02}-{d:02} {:02}:{:02}:{:02} UTC", rem / 3600, rem % 3600 / 60, rem % 60)
}
