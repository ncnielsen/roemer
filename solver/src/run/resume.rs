//! Opening a checkpoint to go on from it or to branch from it, and the header the loop writes.

use super::clock::SavedClock;
use super::system::SystemKind;
use crate::error::ResultExt;
use crate::run::checkpoint::identity::{Identity, VERSION};
use crate::run::checkpoint::{self, Checkpoint, Source};
use std::path::{Path, PathBuf};

/// The identity a checkpoint holds.
#[derive(Clone, Debug, PartialEq)]
pub enum SavedIdentity {
    /// Of a run file.
    File(Identity),
    /// Of a Simulation: its configuration text.
    Config(String),
}

/// An opened checkpoint.
#[derive(Clone, Debug)]
pub struct Opened {
    pub ck: Checkpoint,
    pub identity: SavedIdentity,
    pub clock: SavedClock,
    /// The file read.
    pub path: PathBuf,
}

impl Opened {
    /// The `system` of its header.
    pub fn system(&self) -> Option<&str> {
        self.ck.header.get("system").and_then(|v| v.as_str())
    }

    /// The f64 values of section `name`.
    pub fn f64s(&self, name: &str) -> crate::Result<&[f64]> {
        self.ck.section(name).and_then(|s| s.as_f64()).ok_or_else(|| crate::Error::checkpoint(format!("{}: no section {name}", self.path.display())))
    }

    /// The run output it holds.
    pub fn output(&self) -> crate::Result<crate::run::output::RunOutput> {
        let b = self.ck.section("output").and_then(|s| s.as_bytes()).ok_or_else(|| crate::Error::checkpoint(format!("{}: no output section", self.path.display())))?;
        crate::run::output::RunOutput::from_bytes(b.to_vec()).map_err(crate::Error::checkpoint)
    }

    /// Check that it belongs to the system `kind`.
    pub fn check_system(&self, kind: SystemKind) -> crate::Result<()> {
        match self.system() {
            Some(s) if s == kind.name() => Ok(()),
            Some(s) => Err(crate::Error::checkpoint(format!("{}: a checkpoint of a {} run, not of a {} run", self.path.display(), s.replace('_', " "), kind.name().replace('_', " ")))),
            None => Err(crate::Error::checkpoint(format!("{}: the checkpoint names no system", self.path.display()))),
        }
    }
}

fn identity_of(header: &toml::Table, path: &Path) -> Result<SavedIdentity, String> {
    let id = header.get("identity").and_then(|v| v.as_table()).ok_or_else(|| format!("{}: the checkpoint has no [identity]", path.display()))?;
    match id.get("version").and_then(|v| v.as_integer()) {
        Some(VERSION) => {}
        Some(v) if v < VERSION => return Err(format!("{}: a checkpoint of roemer 0.16 or older, from which this program cannot go on: finish the run with that version, or remove the checkpoint to start again", path.display())),
        _ => return Err(format!("{}: a checkpoint that this program does not know (identity version {VERSION} is known)", path.display())),
    }
    match id.get("config").and_then(|v| v.as_str()) {
        Some(c) => Ok(SavedIdentity::Config(c.to_string())),
        None => Identity::from_header(id, header.get("inputs").and_then(|v| v.as_table())).map(SavedIdentity::File).map_err(|e| format!("{}: {e}", path.display())),
    }
}

/// Open the checkpoint at `path` (or its `.prev` when the current file is damaged or missing): `None` when there is none.
/// An error is a [`crate::Error::Checkpoint`].
pub fn open(path: &Path, log: &mut dyn FnMut(&str)) -> crate::Result<Option<Opened>> {
    let mut read = || -> Result<Option<Opened>, String> {
        let Some((ck, src)) = checkpoint::load(path, &|_| true, log).map_err(|e| e.to_string())? else { return Ok(None) };
        let path = if src == Source::Current { path.to_path_buf() } else { checkpoint::prev_path(path) };
        let identity = identity_of(&ck.header, &path)?;
        let clock = SavedClock::of(&ck.header).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(Some(Opened { ck, identity, clock, path }))
    };
    read().map_err(crate::Error::checkpoint)
}

fn get<'v>(attrs: &[(&str, &'v str)], k: &str) -> &'v str {
    attrs.iter().find(|(a, _)| *a == k).map_or("unknown", |(_, v)| *v)
}

/// The program writing: `{ version, git_commit, time_utc }` (`attrs` as `roemer` passes them, else this crate's version).
fn program(attrs: &[(&str, &str)]) -> toml::Table {
    let mut w = toml::Table::new();
    let v = attrs.iter().find(|(a, _)| *a == "version").map_or(env!("CARGO_PKG_VERSION"), |(_, v)| *v);
    w.insert("version".into(), toml::Value::String(v.into()));
    w.insert("git_commit".into(), toml::Value::String(get(attrs, "git_commit").into()));
    w.insert("time_utc".into(), toml::Value::String(super::utc_now()));
    w
}

/// The lineage of a run started here.
pub fn started(attrs: &[(&str, &str)]) -> toml::Table {
    let mut l = toml::Table::new();
    l.insert("started_by".into(), toml::Value::Table(program(attrs)));
    l
}

/// The lineage of a run resumed from `opened` at time `t`: the saved lineage with this program appended to `resumed_by`.
pub fn resumed(opened: &Opened, attrs: &[(&str, &str)], t: f64) -> toml::Table {
    let mut l = opened.ck.header.get("lineage").and_then(|v| v.as_table()).cloned().unwrap_or_default();
    let mut entry = program(attrs);
    entry.insert("t".into(), toml::Value::String(format!("{t:?}")));
    let list = l.entry("resumed_by").or_insert_with(|| toml::Value::Array(Vec::new()));
    if let toml::Value::Array(a) = list {
        a.push(toml::Value::Table(entry));
    }
    l
}

/// The lineage of a run branched from `opened` at step `step`, time `t`.
pub fn branched(opened: &Opened, attrs: &[(&str, &str)], t: f64, step: usize) -> toml::Table {
    let mut l = started(attrs);
    let mut b = toml::Table::new();
    b.insert("path".into(), toml::Value::String(std::fs::canonicalize(&opened.path).unwrap_or(opened.path.clone()).display().to_string()));
    if let Ok((d, _)) = checkpoint::sha256::sha256_file(&opened.path) {
        b.insert("sha256".into(), toml::Value::String(checkpoint::sha256::hex(&d)));
    }
    b.insert("t".into(), toml::Value::String(format!("{t:?}")));
    b.insert("step".into(), toml::Value::Integer(step as i64));
    let settings = match &opened.identity {
        SavedIdentity::File(i) => i.text(),
        SavedIdentity::Config(s) => s.clone(),
    };
    b.insert("settings".into(), toml::Value::String(settings));
    l.insert("branched_from".into(), toml::Value::Table(b));
    l
}

/// The header of a checkpoint (without `[clock]`, which the loop adds): format, system, writer, identity (and
/// inputs), lineage.
pub fn header(kind: SystemKind, identity: toml::Table, inputs: Option<toml::Table>, lineage: toml::Table, attrs: &[(&str, &str)]) -> toml::Table {
    let mut h = toml::Table::new();
    h.insert("checkpoint_format".into(), toml::Value::Integer(1));
    h.insert("system".into(), toml::Value::String(kind.name()));
    h.insert("writer".into(), toml::Value::Table(program(attrs)));
    h.insert("identity".into(), toml::Value::Table(identity));
    if let Some(i) = inputs {
        h.insert("inputs".into(), toml::Value::Table(i));
    }
    h.insert("lineage".into(), toml::Value::Table(lineage));
    h
}

/// Take a checkpoint over: the system's sections, each observer's (`observer/<i>/<kind>`) and each controller's.
pub fn restore_all<S: super::System + ?Sized>(op: &Opened, sys: &mut S, slots: &mut [super::ObserverSlot], ctrls: &mut [Box<dyn super::Controller<S> + '_>], env: &mut super::Env, mode: super::Restore) -> crate::Result<()> {
    restore_all_s(op, sys, slots, ctrls, env, mode).or_kind(crate::Error::checkpoint)
}

fn restore_all_s<S: super::System + ?Sized>(op: &Opened, sys: &mut S, slots: &mut [super::ObserverSlot], ctrls: &mut [Box<dyn super::Controller<S> + '_>], env: &mut super::Env, mode: super::Restore) -> crate::Result<()> {
    sys.restore(&op.ck, mode).map_err(|e| e.prefixed(op.path.display()))?;
    for (i, sl) in slots.iter_mut().enumerate() {
        let v = op.f64s(&sl.section_name(i)).map_err(|_| format!("{}: the observers differ from the run file's (no section {})", op.path.display(), sl.section_name(i)))?;
        sl.decode(v, &mut env.shared, i, mode, true)?;
    }
    for c in ctrls.iter_mut() {
        c.restore(&op.ck, sys, env, mode)?;
    }
    Ok(())
}

/// The original run of a branch: its time grid.
struct Original {
    dt: f64,
    t0: f64,
    step: usize,
}

/// Branch from `from` (`roemer run --from`): the state at the checkpoint's time with this run file's numerics
/// ([`Identity::may_branch`]). An observer unchanged at the same place continues (its next time, horizon radius and, with the same
/// time step, its tracers); the others start at the checkpoint's time; a changed horizon observer keeps the original's radius and
/// centre at its place (finding 1.13), and the controllers take their state over (the tracked positions, the excised
/// region). Returns the clock's (t0, first) and the lineage.
/// An error is a [`crate::Error::Checkpoint`].
#[allow(clippy::too_many_arguments)]
pub fn branch<S: super::System + ?Sized>(from: &Path, identity: &Identity, sys: &mut S, slots: &mut [super::ObserverSlot], ctrls: &mut [Box<dyn super::Controller<S> + '_>], env: &mut super::Env, attrs: &[(&str, &str)]) -> crate::Result<(f64, usize, toml::Table)> {
    branch_s(from, identity, sys, slots, ctrls, env, attrs).or_kind(crate::Error::checkpoint)
}

fn branch_s<S: super::System + ?Sized>(from: &Path, identity: &Identity, sys: &mut S, slots: &mut [super::ObserverSlot], ctrls: &mut [Box<dyn super::Controller<S> + '_>], env: &mut super::Env, attrs: &[(&str, &str)]) -> crate::Result<(f64, usize, toml::Table)> {
    use super::Restore;
    if !from.exists() {
        return Err(format!("--from {}: no such checkpoint", from.display()).into());
    }
    let op = open(from, env.logger())?.ok_or_else(|| format!("--from {}: cannot be read", from.display()))?;
    op.check_system(sys.kind())?;
    let SavedIdentity::File(saved) = &op.identity else {
        return Err(format!("--from {}: a checkpoint of a library Simulation", from.display()).into());
    };
    identity.may_branch(saved).map_err(|e| format!("{}: {e}", from.display()))?;
    let dt = op.clock.dt.ok_or("--from: the checkpoint's clock has no time step")?;
    let original = Original { dt, t0: op.clock.t0.unwrap_or(0.0), step: op.clock.step };
    let dt = env.clock.dt;
    let t_ck = original.t0 + original.step as f64 * original.dt;
    let same_step = original.dt.to_bits() == dt.to_bits();
    let (t0, first) = if same_step { (original.t0, original.step) } else { (t_ck, 0) };
    sys.restore(&op.ck, Restore::Branch { same_step }).map_err(|e| e.prefixed(from.display()))?;
    let mode = Restore::Branch { same_step };
    let saved_out = op.output()?;
    let saved_centres: Option<Vec<[f64; 3]>> = op.ck.section("controller/horizon_centres").and_then(|s| s.as_f64()).map(|v| v.chunks(3).map(|c| [c[0], c[1], c[2]]).collect());
    let mut kept = Vec::new();
    for (i, sl) in slots.iter_mut().enumerate() {
        let section = op.ck.section(&sl.section_name(i)).and_then(|s| s.as_f64());
        let tracer = sl.kind == "tracers";
        if identity.observers.get(i).is_some_and(|o| saved.observers.get(i) == Some(o)) && (!tracer || same_step) {
            let v = section.ok_or_else(|| format!("--from {}: no state of observer {}", from.display(), i + 1))?;
            sl.decode(v, &mut env.shared, i, mode, true)?;
            if let (Some(c), Some(h)) = (saved_centres.as_ref().and_then(|c| c.get(i)), env.shared.horizon_centre.get_mut(i)) {
                *h = *c;
            }
            sl.obs.on_branch_kept(&mut env.out);
            kept.push((i + 1).to_string());
        } else {
            if sl.every > 0.0 {
                // a new observer: its outputs at the multiples of `every` from the checkpoint's time on
                let mut n = 0.0;
                while n < t_ck - 1e-9 {
                    n += sl.every;
                }
                sl.next = n;
            }
            // a changed horizon observer keeps the original's horizon of the same kind at its place (finding 1.13):
            // its radius (the next search's start, and the excision) and its centre
            if sl.obs.carry_key().is_some() && op.ck.section(&format!("observer/{i}/{}", sl.kind)).is_some() {
                let v = section.expect("checked");
                if let (true, Some(r)) = (v.len() >= 2, env.shared.horizon_r.get_mut(i)) {
                    *r = v[1];
                }
                if let (Some(c), Some(h)) = (saved_centres.as_ref().and_then(|c| c.get(i)), env.shared.horizon_centre.get_mut(i)) {
                    *h = *c;
                }
            }
        }
    }
    // the stars' positions; the excised region always carries over (finding 1.13): the original's
    for c in ctrls.iter_mut() {
        c.restore(&op.ck, sys, env, mode)?;
    }
    let out = &mut env.out;
    out.set_attr("branch_from", &std::fs::canonicalize(from).unwrap_or(from.to_path_buf()).display().to_string());
    out.set_attr("branch_time", &format!("{t_ck}"));
    out.set_attr("branch_step", &format!("{} (of the original run, time step {})", original.step, original.dt));
    // the original's run file as roemer stored it in its output, else its identity
    out.set_attr("branch_original_run_file", saved_out.attr("run_file").unwrap_or(&saved.text()));
    for k in ["version", "git_commit"] {
        if let Some(v) = saved_out.attr(k) {
            out.set_attr(&format!("branch_original_{k}"), v);
        }
    }
    out.set_attr("branch_observers_continued", &kept.join(", "));
    // the horizons' centres and the excised radius as the original last found them, for people (the state itself
    // travels in the checkpoint's sections)
    for k in ["horizon_centres", "excision_radius"] {
        if let Some(v) = saved_out.attr(k) {
            out.set_attr(k, v);
        }
    }
    if !same_step {
        out.set_attr("branch_t0", &format!("{t0}"));
    }
    let lineage = branched(&op, attrs, t_ck, original.step);
    env.log(&format!(
        "{}: branched from {} at t = {t_ck}{}; observers continued: [{}]",
        env.name,
        from.display(),
        if same_step { String::new() } else { format!(" (time step {} → {dt}; steps counted from there)", original.dt) },
        kept.join(", ")
    ));
    Ok((t0, first, lineage))
}
