//! **The** run loop: every system steps through this one function.
//!
//! Each step `s` (time `t = clock.t(s)`), in this order:
//! 1. decide whether to stop or to checkpoint (`s > first`);
//! 2. [`System::sync`] (the GPU: everything on the first and last step, at a checkpoint or when an observer is
//!    due; otherwise what the per-step observers need);
//!    When everything is up to date, the constraint damping is compared with what the time step allows
//!    ([`System::damping_load`]): one warning in the log, at most once, near the integrator's limit; above the limit the run stops with
//!    that reason, after the observers, as at 8;
//!    When an observer is due, at the start and at the end the points where the floor of χ acts are counted ([`System::chi_floor`]):
//!    one line in the log and the attribute [`CHI_FLOOR_ATTR`] of the output, if any;
//! 3. a due checkpoint: if [`System::non_finite`], log and skip (or fail: [`Policy`]); else write it and the output,
//!    and return at a stop;
//! 4. [`Observer::every_step`] for every observer;
//! 5. the observers in order ([`Observer::at_step`]); then, if an observer asks to end the run
//!    ([`Observer::stop_request`]), the run ends cleanly: the end below with `result` = "stopped at t = …: <reason>";
//! 6. [`Controller::after_observe`] for the controllers in order;
//! 7. the progress line at the policy's cadence;
//! 8. on a synced step [`System::quick_finite`]; a failure records `result`, writes and fails;
//! 9. the output written every 300 s;
//! 10. [`System::step`] (not after the last step); a failure ends the run;
//! 11. [`Controller::after_step`] for the controllers in order.
//!
//! At the end (runners): `timing`, [`System::finish`], `result`, the output written, the checkpoints removed. A run
//! an observer ended goes through the same end ([`Ending::EndedByObserver`]). With [`CkSpec::keep_last`] a run that
//! completes writes a checkpoint at its last step (at the start of that step, as every checkpoint) and keeps it,
//! so that a branch with a later `t_end` (`roemer run --from`) continues it.

use crate::spacetime::chi_floor::{FloorRecord, CHI_FLOOR_ATTR};
use super::controller::Controller;
use super::observer::{ObserveCx, ObserverSlot};
use super::system::{NanAtCheckpoint, Need, Progress, StepFailure, System};
use super::Env;
use crate::run::checkpoint::{self, Checkpoint, Section};
use std::path::PathBuf;
use std::time::Instant;

/// Where and how often to checkpoint.
#[derive(Clone, Debug)]
pub struct CkSpec {
    pub path: PathBuf,
    pub minutes: f64,
    /// The header without `[clock]` (which the loop adds at each checkpoint).
    pub header: toml::Table,
    /// Keep a checkpoint of the last step when the run completes (run files: `[checkpoint] keep_last = true`);
    /// otherwise the checkpoints are removed at the end.
    pub keep_last: bool,
}

/// The loop's settings besides the system.
#[derive(Clone, Debug, Default)]
pub struct DriveSpec {
    pub checkpoint: Option<CkSpec>,
    /// Stop with a checkpoint before this step.
    pub stop_after: Option<usize>,
    /// The main output (`<out>/<name>.h5`), if the run writes one.
    pub output: Option<PathBuf>,
    /// `[evolution] t_end` for the progress line and the `result`.
    pub t_end: f64,
}

/// How [`drive`] ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ending {
    Completed,
    /// Stopped before `stop_after` with a checkpoint.
    Stopped,
    /// Ended early by an observer ([`super::Observer::stop_request`]), with the reason in the output's `result`
    /// and the output written (the checkpoint removed, as at the end of a completed run).
    EndedByObserver,
}

fn write_output(env: &Env, spec: &DriveSpec) -> crate::Result<()> {
    match &spec.output {
        Some(p) => env.out.write(p),
        None => Ok(()),
    }
}

/// End on a failure: record it if it asks to, and return its error.
fn fail(f: StepFailure, env: &mut Env, spec: &DriveSpec) -> crate::Error {
    if let Some(r) = &f.result {
        env.out.set_attr("result", r);
        if let Err(e) = write_output(env, spec) {
            return e;
        }
    }
    f.error
}

/// Write a checkpoint at step `s` (an error is a [`crate::Error::Checkpoint`]).
pub fn save_checkpoint<S: System + ?Sized>(sys: &mut S, slots: &[ObserverSlot], ctrls: &[Box<dyn Controller<S> + '_>], env: &Env, ck: &CkSpec, with_output: bool, s: usize) -> crate::Result<()> {
    save_checkpoint_s(sys, slots, ctrls, env, ck, with_output, s).map_err(crate::Error::checkpoint)
}

fn save_checkpoint_s<S: System + ?Sized>(sys: &mut S, slots: &[ObserverSlot], ctrls: &[Box<dyn Controller<S> + '_>], env: &Env, ck: &CkSpec, with_output: bool, s: usize) -> Result<(), String> {
    let mut header = ck.header.clone();
    let mut clock = env.clock.header(s);
    if let Some(t) = sys.time_at(s) {
        clock.insert("t".into(), toml::Value::String(format!("{:016x}", t.to_bits())));
    }
    header.insert("clock".into(), toml::Value::Table(clock));
    if let Some(toml::Value::Table(w)) = header.get_mut("writer") {
        w.insert("time_utc".into(), toml::Value::String(super::utc_now()));
    }
    let mut sections: Vec<Section> = sys.save()?;
    for (i, sl) in slots.iter().enumerate() {
        sections.push(Section::f64(sl.section_name(i), 1, sl.encode(&env.shared, i)));
    }
    for c in ctrls {
        sections.extend(c.save_with(sys, env));
    }
    if with_output {
        sections.push(Section::bytes("output", 1, env.out.to_bytes()?));
    }
    checkpoint::save(&Checkpoint { header, sections }, &ck.path).map_err(|e| e.to_string())
}

/// Run the system from `env.clock.first` to `env.clock.steps` (see the module's description).
pub fn drive<S: System + ?Sized>(sys: &mut S, slots: &mut [ObserverSlot], ctrls: &mut [Box<dyn Controller<S> + '_>], env: &mut Env, spec: &DriveSpec) -> crate::Result<Ending> {
    let policy = sys.policy();
    let clock = env.clock;
    let (first, steps) = (clock.first, clock.steps);
    let step_need = slots.iter().filter(|sl| sl.obs.has_every_step()).fold(Need::Nothing, |n, sl| n.or(sl.obs.needs()));
    let any_every_step = slots.iter().any(|sl| sl.obs.has_every_step());
    let (mut last_write, mut last_ck) = (Instant::now(), Instant::now());
    let mut last_kept = false;
    let mut damping_warned = false;
    // (a resumed run goes on with the record of its checkpoint's output)
    let mut floor = env.out.attr(CHI_FLOOR_ATTR).and_then(FloorRecord::parse);
    for s in first..=steps {
        let t = sys.time_at(s).unwrap_or_else(|| clock.t(s));
        env.t = t;
        env.s = s;
        // checkpoint at the start of a step (before its observations), so a resume repeats nothing
        let stop_now = spec.stop_after.is_some_and(|k| s == k && s > first);
        let keep_last = s == steps && spec.checkpoint.as_ref().is_some_and(|c| c.keep_last);
        let ck_due = s > first && spec.checkpoint.as_ref().is_some_and(|c| stop_now || keep_last || last_ck.elapsed().as_secs_f64() > 60.0 * c.minutes);
        if stop_now && spec.checkpoint.is_none() {
            return Ok(Ending::Stopped);
        }
        let observed = slots.iter().any(|sl| sl.obs.is_due(sl.next, t, s)) || s == 0 || s == steps;
        let fresh = !sys.on_device() || s == first || ck_due || observed;
        let t0 = Instant::now();
        sys.sync(s, fresh, step_need)?;
        if sys.on_device() {
            env.times.add("download", t0);
        }
        let load = if fresh { sys.damping_load(clock.dt) } else { None };
        if !damping_warned && let Some(w) = load.and_then(|l| l.warning()) {
            env.log(&format!("{}: t = {t}: {w}", env.name));
            damping_warned = true;
        }
        // the floor of χ, looked at with the observers only: never at a time that depends on the computer's speed
        if observed && let Some(c) = sys.chi_floor() {
            if floor.is_none() && let Some(w) = c.warning() {
                env.log(&format!("{}: t = {t}: {w}; counted in the output's attribute {CHI_FLOOR_ATTR}", env.name));
            }
            floor = FloorRecord::with(floor, t, &c);
            if let Some(r) = &floor {
                env.out.set_attr(CHI_FLOOR_ATTR, &r.text());
            }
        }
        // a state that is not finite is never written: the last good checkpoint stays (the check below then stops
        // the run)
        if ck_due {
            sys.before_checkpoint(s)?;
        }
        let ck_due = ck_due && {
            let mut bad = sys.non_finite();
            if bad.is_none() && policy.scan_observers {
                bad = slots.iter().enumerate().any(|(i, sl)| sl.encode(&env.shared, i).iter().any(|v| !v.is_finite())).then(String::new);
            }
            match (bad, policy.nan_at_checkpoint) {
                (None, _) => true,
                (Some(wh), NanAtCheckpoint::Skip) => {
                    let wh = if wh.is_empty() { wh } else { format!(" ({wh})") };
                    env.log(&format!("{}: t = {t}: the state is not finite{wh}: no checkpoint written (the last one is kept)", env.name));
                    false
                }
                (Some(_), NanAtCheckpoint::Error) => {
                    let p = spec.checkpoint.as_ref().map(|c| c.path.display().to_string()).unwrap_or_default();
                    return Err(crate::Error::checkpoint(format!("checkpoint: state not finite before step {s}: checkpoint refused, {p} and its .prev kept")));
                }
            }
        };
        if ck_due {
            let t0 = Instant::now();
            let ck = spec.checkpoint.as_ref().expect("due");
            save_checkpoint(sys, slots, ctrls, env, ck, spec.output.is_some(), s)?;
            write_output(env, spec)?;
            last_ck = Instant::now();
            last_kept = keep_last;
            env.times.add("checkpoints", t0);
            if policy.closing_lines {
                if stop_now {
                    env.log(&format!("== {}: stopped at step {s} with a checkpoint", env.name));
                }
            } else {
                env.log(&format!("checkpoint at step {s}"));
            }
            if stop_now {
                return Ok(Ending::Stopped);
            }
        }
        // the per-step work of observers (Ψ₄ accumulated for the energy integral)
        let t0 = Instant::now();
        {
            let view = sys.view();
            for (i, sl) in slots.iter_mut().enumerate() {
                if sl.obs.has_every_step() {
                    let mut cx = ObserveCx { view, t, s, dt: clock.dt, out: &mut env.out, shared: &mut env.shared, series: &sl.series, index: i };
                    sl.obs.every_step(&mut cx)?;
                }
            }
        }
        if any_every_step {
            env.times.add("psi4 flux", t0);
        }
        {
            let view = sys.view();
            for (i, sl) in slots.iter_mut().enumerate() {
                let t0 = Instant::now();
                let mut cx = ObserveCx { view, t, s, dt: clock.dt, out: &mut env.out, shared: &mut env.shared, series: &sl.series, index: i };
                if sl.obs.at_step(&mut sl.next, sl.every, &mut cx)? {
                    env.times.add(&format!("observer {}", sl.kind), t0);
                }
            }
        }
        // an observer that ends the run (a stop condition): the end of a completed run, with its reason as `result`
        if let Some((kind, why)) = slots.iter_mut().find_map(|sl| sl.obs.stop_request().map(|w| (sl.kind.clone(), w))) {
            let result = format!("stopped at t = {t}: {why}");
            env.log(&format!("{}: t = {t}: observer {kind} ends the run: {why}", env.name));
            finish(sys, env, spec, &result, Some(&result), false)?;
            return Ok(Ending::EndedByObserver);
        }
        for c in ctrls.iter_mut() {
            if let Err(f) = c.after_observe(sys, env) {
                return Err(fail(f, env, spec));
            }
        }
        match policy.progress {
            Progress::Runner(k) if s % k == 0 => {
                let note: String = ctrls.iter().map(|c| c.progress_note()).collect();
                let line = format!("{}: t = {t:.3} / {} ({:.0} s{note})", env.name, spec.t_end, env.start.elapsed().as_secs_f64());
                env.log(&line);
            }
            Progress::Observers(k) if s % k == 0 => {
                let view = sys.view();
                let mut lines = Vec::new();
                for (i, sl) in slots.iter_mut().enumerate() {
                    let cx = ObserveCx { view, t, s, dt: clock.dt, out: &mut env.out, shared: &mut env.shared, series: &sl.series, index: i };
                    lines.extend(sl.obs.log_line(&cx));
                }
                for l in lines {
                    env.log(&l);
                }
            }
            _ => {}
        }
        if fresh && !sys.quick_finite() {
            let e = sys.on_non_finite(env);
            env.out.set_attr("result", e.message());
            write_output(env, spec)?;
            return Err(e);
        }
        // a step that the constraint damping makes unstable is not taken: the run would end with values that are not finite
        // a little later, without a reason
        if s < steps && let Some(why) = load.and_then(|l| l.stop()) {
            let e = crate::Error::numerics(format!("stopped at t = {t}: {why}"));
            env.out.set_attr("result", e.message());
            write_output(env, spec)?;
            return Err(e);
        }
        if spec.output.is_some() && last_write.elapsed().as_secs() > 300 {
            let t0 = Instant::now();
            write_output(env, spec)?;
            last_write = Instant::now();
            env.times.add("output", t0);
        }
        if s < steps {
            let t0 = Instant::now();
            if let Err(f) = sys.step(env) {
                return Err(fail(f, env, spec));
            }
            env.times.add("evolution", t0);
            for c in ctrls.iter_mut() {
                if let Err(f) = c.after_step(sys, env) {
                    return Err(fail(f, env, spec));
                }
            }
        }
    }
    // a resume at the last step: the checkpoint it resumed from is that of the last step
    let last_kept = last_kept || (first == steps && spec.checkpoint.as_ref().is_some_and(|c| c.keep_last && c.path.exists()));
    // (a system with times of its own ends at t_end exactly)
    let beside = if sys.time_at(steps).is_some() { None } else { super::clock::end_beside(spec.t_end, clock.t0, clock.dt) };
    if let Some(end) = &beside {
        env.log(&format!("{}: ended at t = {end}", env.name));
    }
    finish(sys, env, spec, &format!("completed to t = {}", beside.unwrap_or(spec.t_end.to_string())), None, last_kept)?;
    Ok(Ending::Completed)
}

/// The end of a run (the runners, [`Policy::finish`]): `timing`, [`System::finish`], `result`, the output written,
/// the checkpoints removed (`keep`: all but the checkpoint of the last step, [`CkSpec::keep_last`]) and the closing
/// line (`stopped`: the reason an observer gave).
fn finish<S: System + ?Sized>(sys: &mut S, env: &mut Env, spec: &DriveSpec, result: &str, stopped: Option<&str>, keep: bool) -> crate::Result<()> {
    let policy = sys.policy();
    if policy.finish {
        if policy.timing {
            let timing = env.times.report(env.start.elapsed().as_secs_f64());
            env.log(&format!("{}: time per phase: {timing}", env.name));
            env.out.set_attr("timing", &timing);
        }
        sys.finish(env);
        env.out.set_attr("result", result);
        write_output(env, spec)?;
        // the results are on disk: the checkpoint is no longer needed, unless the last one is to be kept
        if let Some(ck) = &spec.checkpoint {
            if keep {
                let _ = std::fs::remove_file(checkpoint::prev_path(&ck.path));
                let _ = std::fs::remove_file(checkpoint::tmp_path(&ck.path));
                env.log(&format!("{}: the checkpoint at t = {} kept: {} (roemer run --from continues it)", env.name, env.t, ck.path.display()));
            } else {
                checkpoint::remove(&ck.path);
            }
        }
        if policy.closing_lines {
            let p = spec.output.as_ref().map(|p| p.display().to_string()).unwrap_or_default();
            match stopped {
                None => env.log(&format!("== {}: completed in {:.0} s, {p}", env.name, env.start.elapsed().as_secs_f64())),
                Some(why) => env.log(&format!("== {}: {why}, after {:.0} s, {p}", env.name, env.start.elapsed().as_secs_f64())),
            }
        }
    }
    Ok(())
}

/// Start the controllers and the system ([`Controller::start`], [`System::start`]), then [`drive`].
pub fn launch<S: System + ?Sized>(sys: &mut S, slots: &mut [ObserverSlot], ctrls: &mut [Box<dyn Controller<S> + '_>], env: &mut Env, spec: &DriveSpec) -> crate::Result<Ending> {
    for c in ctrls.iter_mut() {
        c.start(sys, env)?;
    }
    sys.start(env)?;
    env.start = Instant::now();
    drive(sys, slots, ctrls, env, spec)
}
