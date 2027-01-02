//! One way to start, to continue and to branch a run, for every system.
//!
//! A system's `run` function builds the system, its observers and its controllers and says whose run it is ([`Whose`]);
//! [`Begin::run`] decides and does the rest:
//!
//! 1. a checkpoint of the run's own (`<name>.ckpt`, or its `.prev`): the run goes on from it ([`Begin::go_on`]), also when it
//!    is told to branch;
//! 2. else a checkpoint to branch from (`roemer run --from`): [`resume::branch`];
//! 3. else it starts, with the bodies' masses in the log.
//!
//! What a checkpoint holds is taken over in one order: the system, the observers, the controllers, the clock, the output.
//! The time of a step is computed from its number, never added up.

use super::lock::Lock;
use super::drive::{launch, CkSpec, DriveSpec, Ending};
use super::masses::Mass;
use super::output::RunOutput;
use super::resume::{self, Opened, SavedIdentity};
use super::system::{System, SystemKind};
use super::{Clock, Controller, Env, ObserverSlot, Restore};
use crate::run::checkpoint::identity::Identity;
use crate::run::runfile::RunFile;
use crate::run::runner::RunOptions;
use std::path::{Path, PathBuf};

/// The files of the run `name` in its folder, for this process alone while they are held.
#[derive(Debug)]
pub struct Files {
    /// `<out>/<name>.h5`.
    pub output: PathBuf,
    /// `<out>/checkpoints/<name>.ckpt`.
    pub checkpoint: PathBuf,
    /// On `<out>/checkpoints/<name>.lock`.
    pub lock: Lock,
}

impl Files {
    /// The paths; the folders are made. An error when another process computes this run.
    pub fn in_folder(out_dir: &Path, name: &str) -> crate::Result<Self> {
        std::fs::create_dir_all(out_dir).map_err(|e| crate::Error::io(out_dir.display(), &e))?;
        let ck_dir = out_dir.join("checkpoints");
        std::fs::create_dir_all(&ck_dir).map_err(|e| crate::Error::checkpoint(format!("{}: {e}", ck_dir.display())))?;
        let lock = Lock::take(&ck_dir.join(format!("{name}.lock")), name, out_dir)?;
        Ok(Self { lock, output: out_dir.join(format!("{name}.h5")), checkpoint: ck_dir.join(format!("{name}.ckpt")) })
    }
}

/// An output with the attributes the caller gives every run (version, commit, the run file).
pub fn output_with(attrs: &[(&str, &str)]) -> RunOutput {
    let mut out = RunOutput::new();
    for (k, v) in attrs {
        out.set_attr(k, v);
    }
    out
}

/// Whose run it is: what a checkpoint must agree with for the run to go on from it, and what its own checkpoints say.
pub enum Whose<'a> {
    /// A run file's, of any system. `full_text`: the file with its defaults written out, for the output; `branch_from`: the checkpoint
    /// of another run to branch from.
    File { identity: &'a Identity, full_text: &'a str, keep_last: bool, branch_from: Option<&'a Path> },
    /// A library [`crate::run::simulation::Simulation`]'s: the caller's text, the number of steps and of observers, the time step and the grid's spacing.
    Library { config: &'a str, steps: usize, observers: usize, dt: f64, spacing: f64 },
}

impl Whose<'_> {
    /// Refuse the checkpoint of another run.
    fn check(&self, op: &Opened, kind: SystemKind) -> crate::Result<()> {
        let refuse = |m: &str| Err(crate::Error::checkpoint(m));
        let at = op.path.display();
        match self {
            Self::File { identity, .. } => {
                op.check_system(kind)?;
                match &op.identity {
                    SavedIdentity::File(saved) => identity.may_resume(saved, &at.to_string()).map_err(crate::Error::checkpoint),
                    SavedIdentity::Config(_) => refuse(&format!("{at}: a checkpoint of a library Simulation, not of a run file")),
                }
            }
            Self::Library { config, steps, observers, dt, spacing } => match &op.identity {
                SavedIdentity::File(_) => refuse(&format!("{at}: a checkpoint of a run file, not of a Simulation")),
                SavedIdentity::Config(t) if t != config => refuse(&format!("{at} was written by a different configuration")),
                _ if op.clock.steps != *steps => refuse("checkpoint from a run with a different number of steps"),
                _ if (0..).take_while(|i| op.ck.section(&format!("observer/{i}/simulation")).is_some()).count() != *observers => refuse("observer count differs"),
                _ => {
                    // (older checkpoints do not hold the spacing)
                    let spacing_then = op.ck.header.get("identity").and_then(|i| i.get("spacing")).and_then(|v| v.as_str()).and_then(|s| u64::from_str_radix(s, 16).ok()).map(f64::from_bits);
                    for (what, then, now) in [("time step", op.clock.dt, *dt), ("spacing", spacing_then, *spacing)] {
                        if let Some(then) = then.filter(|x| x.to_bits() != now.to_bits()) {
                            return refuse(&format!("{at} was written with the {what} {then}, and this run has {now}: go on with the values of the checkpoint, or remove it to start again"));
                        }
                    }
                    Ok(())
                }
            },
        }
    }

    /// The header of its checkpoints.
    fn header(&self, kind: SystemKind, lineage: toml::Table, attrs: &[(&str, &str)]) -> toml::Table {
        match self {
            Self::File { identity, .. } => {
                let (id, inputs) = identity.to_header();
                resume::header(kind, id, Some(inputs), lineage, attrs)
            }
            Self::Library { config, spacing, .. } => {
                let mut id = toml::Table::new();
                id.insert("version".into(), crate::run::checkpoint::identity::VERSION.into());
                id.insert("config".into(), toml::Value::String(config.to_string()));
                id.insert("spacing".into(), toml::Value::String(format!("{:016x}", spacing.to_bits())));
                resume::header(kind, id, None, lineage, attrs)
            }
        }
    }
}

/// A run about to begin.
pub struct Begin<'a> {
    pub whose: Whose<'a>,
    /// The attributes the caller gives every run (its version and commit go into the checkpoints).
    pub attrs: &'a [(&'a str, &'a str)],
    /// Its output; `None`: the caller writes the results.
    pub output: Option<PathBuf>,
    /// Its checkpoint; `None`: none is written.
    pub checkpoint: Option<PathBuf>,
    pub checkpoint_minutes: f64,
    pub stop_after: Option<usize>,
    pub t_end: f64,
    /// The bodies' masses, said when the run starts.
    pub masses: &'a [Mass],
    /// The lock of its files, held until the run has ended.
    pub lock: Option<Lock>,
}

impl<'a> Begin<'a> {
    /// The run of a run file with the caller's options.
    pub fn of_file(rf: &'a RunFile, identity: &'a Identity, files: Files, attrs: &'a [(&'a str, &'a str)], opts: &'a RunOptions, masses: &'a [Mass]) -> Self {
        Self {
            whose: Whose::File { identity, full_text: &rf.full_text, keep_last: rf.evolution.keep_last_checkpoint, branch_from: opts.branch_from.as_deref() },
            attrs,
            output: Some(files.output),
            checkpoint: Some(files.checkpoint),
            checkpoint_minutes: opts.checkpoint_minutes.unwrap_or(rf.evolution.checkpoint_minutes),
            stop_after: opts.stop_after_steps,
            t_end: rf.evolution.t_end,
            masses,
            lock: Some(files.lock),
        }
    }

    /// Start the run, go on with it or branch it, and run it to its end. `env` holds the clock and the output of a run that
    /// starts.
    pub fn run<S: System + ?Sized>(self, sys: &mut S, slots: &mut [ObserverSlot], ctrls: &mut [Box<dyn Controller<S> + '_>], env: &mut Env) -> crate::Result<Ending> {
        if let Some(w) = self.lock.as_ref().and_then(|l| l.missing.as_deref()) {
            env.log(&format!("{}: {w}", env.name));
        }
        let lineage = match self.go_on(sys, slots, ctrls, env)? {
            Some((_, lineage)) => lineage,
            None => match &self.whose {
                Whose::File { identity, branch_from: Some(from), .. } => {
                    // (the steps count from the checkpoint's time when the time step differs)
                    let (t0, first, lineage) = resume::branch(from, identity, sys, slots, ctrls, env, self.attrs)?;
                    env.clock = self.clock(env.clock, t0, first);
                    lineage
                }
                _ => {
                    env.log_masses(self.masses);
                    resume::started(self.attrs)
                }
            },
        };
        self.launch(lineage, sys, slots, ctrls, env)
    }

    /// Go on from the run's own checkpoint: the checkpoint read and the lineage with this program; `None`: there is none.
    pub fn go_on<S: System + ?Sized>(&self, sys: &mut S, slots: &mut [ObserverSlot], ctrls: &mut [Box<dyn Controller<S> + '_>], env: &mut Env) -> crate::Result<Option<(Opened, toml::Table)>> {
        let Some(path) = &self.checkpoint else { return Ok(None) };
        let kind = sys.kind();
        let Some(op) = resume::open(path, env.logger())? else { return Ok(None) };
        self.whose.check(&op, kind)?;
        let first = op.clock.step;
        let clock = self.clock(env.clock, op.clock.t0.unwrap_or(0.0), first);
        if first > clock.steps {
            return Err(crate::Error::checkpoint(format!("{}: step {first} is beyond the run's {} steps", op.path.display(), clock.steps)));
        }
        resume::restore_all(&op, sys, slots, ctrls, env, Restore::Resume)?;
        env.clock = clock;
        let own = sys.time_at(first);
        let t = own.unwrap_or(clock.t(first));
        sys.goes_on_at(first, t);
        if self.output.is_some() {
            env.out = op.output()?;
            super::note_resume(&mut env.out, self.attrs, t);
        }
        let line = match &self.whose {
            Whose::Library { steps, .. } => format!("resumed from checkpoint at step {first}/{steps}"),
            _ => format!("{}: resuming at step {first} ({} = {t})", env.name, if own.is_some() { "τ" } else { "t" }),
        };
        env.log(&line);
        let lineage = resume::resumed(&op, self.attrs, t);
        Ok(Some((op, lineage)))
    }

    /// Run from `env.clock.first` on, with checkpoints of this `lineage`.
    pub fn launch<S: System + ?Sized>(self, lineage: toml::Table, sys: &mut S, slots: &mut [ObserverSlot], ctrls: &mut [Box<dyn Controller<S> + '_>], env: &mut Env) -> crate::Result<Ending> {
        let keep_last = matches!(&self.whose, Whose::File { keep_last: true, .. });
        let header = self.whose.header(sys.kind(), lineage, self.attrs);
        if let Whose::File { identity, full_text, .. } = &self.whose {
            env.out.set_attr("run_file_full", full_text);
            identity.note(&mut env.out);
        }
        let spec = DriveSpec {
            checkpoint: self.checkpoint.map(|path| CkSpec { path, minutes: self.checkpoint_minutes, header, keep_last }),
            stop_after: self.stop_after,
            output: self.output,
            t_end: self.t_end,
        };
        launch(sys, slots, ctrls, env, &spec)
    }

    /// The clock of a run that goes on at step `first` and whose step 0 is at `t0`: `clock`'s number of steps, unless `t0` is
    /// another (a branch with another time step).
    fn clock(&self, clock: Clock, t0: f64, first: usize) -> Clock {
        let steps = if t0 == clock.t0 { clock.steps } else { ((self.t_end - t0) / clock.dt).round() as usize };
        Clock { t0, dt: clock.dt, first, steps }
    }
}
