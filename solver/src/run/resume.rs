//! Opening a checkpoint to resume or branch from (the container of [`crate::run::checkpoint`], or a format of roemer 0.9 through
//! [`crate::run::checkpoint::legacy`]), and the header the loop writes.

use crate::error::ResultExt;
use super::clock::SavedClock;
use super::system::SystemKind;
use crate::run::checkpoint::identity::Identity;
use crate::run::checkpoint::legacy::{self, Format};
use crate::run::checkpoint::{self, Checkpoint, Source};
use crate::run::runfile::RunFile;
use std::path::{Path, PathBuf};

/// The identity a checkpoint holds.
#[derive(Clone, Debug, PartialEq)]
pub enum SavedIdentity {
    /// Version 1: the 0.9 text (a run file's frozen `Debug` form, or Simulation's configuration text).
    V1(String),
    /// Version 2 of a run file.
    V2(Identity),
    /// Version 2 of a Simulation: its configuration text.
    Config(String),
}

/// An opened checkpoint.
#[derive(Clone, Debug)]
pub struct Opened {
    pub ck: Checkpoint,
    /// The 0.9 format it was converted from, if any.
    pub legacy: Option<Format>,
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

/// `<path>.v09`: the copy of a 0.9 checkpoint kept at its first resume.
pub fn v09_path(path: &Path) -> PathBuf {
    let mut p = path.as_os_str().to_owned();
    p.push(".v09");
    p.into()
}

fn identity_of(header: &toml::Table, path: &Path) -> Result<SavedIdentity, String> {
    let id = header.get("identity").and_then(|v| v.as_table()).ok_or_else(|| format!("{}: the checkpoint has no [identity]", path.display()))?;
    match id.get("version").and_then(|v| v.as_integer()) {
        Some(1) => Ok(SavedIdentity::V1(id.get("text").and_then(|v| v.as_str()).unwrap_or_default().to_string())),
        Some(2) if id.contains_key("config") => Ok(SavedIdentity::Config(id.get("config").and_then(|v| v.as_str()).unwrap_or_default().to_string())),
        _ => Identity::from_header(id, header.get("inputs").and_then(|v| v.as_table())).map(SavedIdentity::V2).map_err(|e| format!("{}: {e}", path.display())),
    }
}

/// Open the checkpoint at `path` (or its `.prev` when the current file is damaged or missing): `None` when there is
/// none. A 0.9 checkpoint is converted ([`legacy::read`], which needs the run file `rf` for the runner formats);
/// with `keep_v09` a copy of it is kept as `<path>.v09` (once: an existing copy is left as it is).
/// An error is a [`crate::Error::Checkpoint`].
pub fn open(path: &Path, rf: Option<&RunFile>, keep_v09: bool, log: &mut dyn FnMut(&str)) -> crate::Result<Option<Opened>> {
    open_s(path, rf, keep_v09, log).map_err(crate::Error::checkpoint)
}

fn open_s(path: &Path, rf: Option<&RunFile>, keep_v09: bool, log: &mut dyn FnMut(&str)) -> Result<Option<Opened>, String> {
    let prev = checkpoint::prev_path(path);
    let file = if path.exists() {
        path.to_path_buf()
    } else if prev.exists() {
        prev.clone()
    } else {
        return Ok(None);
    };
    let magic = magic_of(&file)?;
    if let Some(op) = open_legacy(&file, &magic, rf)? {
        let v09 = v09_path(path);
        if keep_v09 && !v09.exists() {
            std::fs::copy(&file, &v09).map_err(|e| format!("{}: {e}", v09.display()))?;
            log(&format!("{}: a checkpoint in roemer 0.9's format ({}), converted as it is read; a copy is kept as {} for roemer 0.9, which cannot read the current format", file.display(), op.legacy.map_or("", |f| f.name()), v09.display()));
        }
        return Ok(Some(op));
    }
    if &magic != checkpoint::MAGIC && file != prev && prev.exists() {
        // neither the container nor a 0.9 format: damaged (e.g. cut short at its start); the previous file
        log(&format!("checkpoint damaged ({}: not a checkpoint); falling back to {}", file.display(), prev.display()));
        if let Some(op) = open_legacy(&prev, &magic_of(&prev)?, rf)? {
            return Ok(Some(op));
        }
        return opened(checkpoint::read(&prev, &|_| true).map_err(|e| e.to_string())?, prev).map(Some);
    }
    let (ck, src) = checkpoint::load(path, &|_| true, log).map_err(|e| e.to_string())?.ok_or_else(|| format!("{}: no checkpoint", path.display()))?;
    opened(ck, if src == Source::Current { path.to_path_buf() } else { prev }).map(Some)
}

/// The first eight bytes of a file (zeros where it has fewer).
fn magic_of(file: &Path) -> Result<[u8; 8], String> {
    use std::io::Read;
    let mut head = [0u8; 8];
    std::fs::File::open(file).and_then(|mut f| f.read(&mut head)).map_err(|e| format!("{}: {e}", file.display()))?;
    Ok(head)
}

/// The checkpoint in `file` if it begins as one of the 0.9 formats.
fn open_legacy(file: &Path, magic: &[u8; 8], rf: Option<&RunFile>) -> Result<Option<Opened>, String> {
    if magic == checkpoint::MAGIC || legacy::detect(magic).is_none() {
        return Ok(None);
    }
    let l = legacy::read_file(file, rf).map_err(|e| e.to_string())?;
    let clock = SavedClock::of(&l.checkpoint.header).map_err(|e| format!("{}: {e}", file.display()))?;
    Ok(Some(Opened { ck: l.checkpoint, legacy: Some(l.format), identity: SavedIdentity::V1(l.identity_v1), clock, path: file.to_path_buf() }))
}

fn opened(ck: Checkpoint, path: PathBuf) -> Result<Opened, String> {
    let identity = identity_of(&ck.header, &path)?;
    let clock = SavedClock::of(&ck.header).map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(Opened { ck, legacy: None, identity, clock, path })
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

/// The lineage of a run resumed from `opened` at time `t`: the saved lineage (a 0.9 checkpoint: its format as the
/// starter) with this program appended to `resumed_by`.
pub fn resumed(opened: &Opened, attrs: &[(&str, &str)], t: f64) -> toml::Table {
    let mut l = match opened.ck.header.get("lineage").and_then(|v| v.as_table()) {
        Some(l) => l.clone(),
        None => {
            let mut l = toml::Table::new();
            let mut s = toml::Table::new();
            s.insert("format".into(), toml::Value::String(opened.legacy.map_or("unknown", |f| f.name()).into()));
            l.insert("started_by".into(), toml::Value::Table(s));
            l
        }
    };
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
    let state = match &opened.identity {
        SavedIdentity::V2(i) => i.state.clone(),
        SavedIdentity::V1(s) | SavedIdentity::Config(s) => s.clone(),
    };
    b.insert("identity_state".into(), toml::Value::String(state));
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

/// The header of a run file's run: identity version 2 with its inputs (read: sizes, hashes, LORENE's Γ and K), and
/// the run file's version-1 text (`v1_text`, which a branch names when the original's output holds no run file;
/// for the 0.10 series, as version 1 itself).
pub fn run_file_header(kind: SystemKind, identity: &Identity, v1_text: Option<String>, lineage: toml::Table, attrs: &[(&str, &str)]) -> toml::Table {
    let (mut id, inp) = identity.to_header();
    if let Some(t) = v1_text {
        id.insert("v1_text".into(), toml::Value::String(t));
    }
    header(kind, id, Some(inp), lineage, attrs)
}

/// Check a resume: the saved identity against the run file's (version 2: everything equal, inputs included,
/// [`Identity::may_resume`]; version 1: one of the run file's 0.9 forms).
pub fn check_resume(opened: &Opened, rf: &RunFile, identity: &Identity) -> crate::Result<()> {
    check_resume_s(opened, rf, identity).map_err(crate::Error::checkpoint)
}

fn check_resume_s(opened: &Opened, rf: &RunFile, identity: &Identity) -> Result<(), String> {
    match &opened.identity {
        SavedIdentity::V2(saved) => identity.may_resume(saved).map_err(|e| format!("{}: {e}", opened.path.display())),
        SavedIdentity::V1(text) if crate::run::checkpoint::identity_v1::box_moved(text, rf) => {
            Err(format!("{}: {}; remove it to start again", opened.path.display(), crate::run::checkpoint::identity::BOX_MOVED))
        }
        SavedIdentity::V1(text) => {
            if crate::run::checkpoint::identity_v1::matches(text.as_bytes(), rf) {
                Ok(())
            } else {
                Err(format!("{}: written by a different run file; remove it to start again (or resume it with roemer 0.9.x, which wrote it)", opened.path.display()))
            }
        }
        SavedIdentity::Config(_) => Err(format!("{}: a checkpoint of a library Simulation, not of a run file", opened.path.display())),
    }
}

/// The identity a checkpoint at `path` (or its `.prev`) holds, from its header alone (the container's header, or a
/// 0.9 runner format's identity text after its magic): of the first of the two that can be read, as the resume takes
/// them; None when there is none (a resume then says why neither can be read).
pub fn peek_identity(path: &Path) -> Option<SavedIdentity> {
    identity_in(path).or_else(|| identity_in(&checkpoint::prev_path(path)))
}

fn identity_in(file: &Path) -> Option<SavedIdentity> {
    match head_in(file)? {
        Head::Container(header) => identity_of(&header, file).ok(),
        Head::Legacy(text) => Some(SavedIdentity::V1(text)),
    }
}

/// The header of the checkpoint at `path` (or its `.prev`) in the current container, as [`peek_identity`] finds it.
pub fn peek_header(path: &Path) -> Option<toml::Table> {
    let header = |p: &Path| if let Some(Head::Container(h)) = head_in(p) { Some(h) } else { None };
    header(path).or_else(|| header(&checkpoint::prev_path(path)))
}

/// What stands before the sections of a checkpoint: the container's header, or a 0.9 runner format's identity text.
enum Head {
    Container(toml::Table),
    Legacy(String),
}

fn head_in(file: &Path) -> Option<Head> {
    use std::io::Read;
    let mut f = std::fs::File::open(file).ok()?;
    let size = f.metadata().ok()?.len();
    let mut head = [0u8; 8];
    f.read_exact(&mut head).ok()?;
    let mut text = |skip: usize| -> Option<String> {
        let mut b = vec![0u8; skip + 8];
        f.read_exact(&mut b).ok()?;
        let n = u64::from_le_bytes(b[skip..].try_into().unwrap());
        if n > size {
            return None;
        }
        let mut t = vec![0u8; n as usize];
        f.read_exact(&mut t).ok()?;
        String::from_utf8(t).ok()
    };
    if &head == checkpoint::MAGIC {
        // u32 container version, u64 length, the TOML header
        return Some(Head::Container(text(4)?.parse().ok()?));
    }
    match legacy::detect(&head) {
        Some(Format::SimulationV3) | None => None,
        Some(_) => text(0).map(Head::Legacy),
    }
}

/// Two defaults of fluid runs have an alternative a checkpoint may have been started with: `[fluid.atmosphere]
/// failed_recovery` defaults to `"keep_density"` (the alternative `"atmosphere"`), and the refined fluid's `[fluid]
/// prolongation` to `"mc"` (the alternative `"minmod"`). A run file that does not give such a key and resumes its own
/// checkpoint started with the alternative continues with the alternative: for a checkpoint in roemer 0.9's format
/// (identity version 1, which always has the alternatives) or one whose identity (version 2) is that of the run file
/// with the alternative. Returns the run file with the treatment the checkpoint was started with and a note for the
/// log, or None (the run file as it is: no checkpoint, the keys given, not a fluid, or a checkpoint of the
/// defaults).
///
/// Likewise one or two punctures with a momentum or a spin and no `[initial_data] solver`, whose default is `"spectral"`: their checkpoint may have
/// been started with `"finite-difference"`.
pub fn as_started(rf: &RunFile, ck_path: &Path) -> Option<(RunFile, String)> {
    use crate::hydro::fluid3d::FailedRecovery;
    use crate::hydro::fluid_cells::Prolongation;
    if let Some(found) = punctures_as_started(rf, ck_path) {
        return Some(found);
    }
    if !rf.initial_data.is_star() {
        return None;
    }
    // the defaults this file takes that a checkpoint may have been started without
    let fr = !rf.evolution.failed_recovery_given && rf.evolution.atmosphere.failed_recovery != FailedRecovery::Atmosphere;
    let pr = !rf.evolution.prolongation_given && rf.evolution.prolongation != Prolongation::Minmod && crate::run::runner::refined_fluid_run(rf);
    if !fr && !pr {
        return None;
    }
    let with_old = |f: bool, p: bool| {
        let mut old = rf.clone();
        if f {
            old.evolution.atmosphere.failed_recovery = FailedRecovery::Atmosphere;
        }
        if p {
            old.evolution.prolongation = Prolongation::Minmod;
        }
        (old, f, p)
    };
    let ((old, f, p), from) = match peek_identity(ck_path)? {
        SavedIdentity::V1(_) => (with_old(fr, pr), "in roemer 0.9's format"),
        SavedIdentity::V2(saved) => {
            let now = crate::run::checkpoint::identity::numerics(rf);
            let found = [(fr, pr), (fr, false), (false, pr)].into_iter().filter(|&(f, p)| f || p).map(|(f, p)| with_old(f, p)).find(|(o, _, _)| {
                let n = crate::run::checkpoint::identity::numerics(o);
                n == saved.numerics && n != now
            })?;
            (found, "written under an earlier default")
        }
        SavedIdentity::Config(_) => return None,
    };
    let mut started = Vec::new();
    let mut now = Vec::new();
    if f {
        started.push("[fluid.atmosphere] failed_recovery = \"atmosphere\"");
        now.push("\"keep_density\"");
    }
    if p {
        started.push("[fluid] prolongation = \"minmod\"");
        now.push("\"mc\"");
    }
    let (it, keys, is) = if started.len() == 1 { ("it", "the key", "is") } else { ("them", "the keys", "are") };
    let note = format!(
        "{}: a checkpoint {from}, started with {}: the run continues with {it}; the run file does not give {keys}, whose default {is} {} (set it to say which)",
        ck_path.display(),
        started.join(" and "),
        now.join(" and ")
    );
    Some((old, note))
}

/// [`as_started`] for the solver of puncture data.
fn punctures_as_started(rf: &RunFile, ck_path: &Path) -> Option<(RunFile, String)> {
    use crate::run::runfile::{InitialDataSpec, PunctureSolver};
    let InitialDataSpec::Punctures(ps, PunctureSolver::Spectral(_)) = &rf.initial_data else { return None };
    if rf.puncture_solver_given {
        return None;
    }
    let old = RunFile { initial_data: InitialDataSpec::Punctures(ps.clone(), PunctureSolver::FiniteDifference), ..rf.clone() };
    let begun = match peek_identity(ck_path)? {
        SavedIdentity::V1(_) => true,
        SavedIdentity::V2(saved) => saved.state == crate::run::checkpoint::identity::state(&old),
        SavedIdentity::Config(_) => false,
    };
    begun.then(|| {
        let note = format!(
            "{}: a checkpoint started with [initial_data] solver = \"finite-difference\": the run continues from it; the run file does not give the key, whose default is \"spectral\" (set it to say which)",
            ck_path.display()
        );
        (old, note)
    })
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

/// The original run of a branch: its time grid and observers.
struct Original {
    dt: f64,
    t0: f64,
    step: usize,
    /// Each original observer's text (version 1 or 2, compared with the same version's text of this run file's).
    observers: Vec<String>,
    v1: bool,
}

impl Original {
    fn same_observer(&self, i: usize, o: &crate::run::runfile::ObserveSpec) -> bool {
        let mine = if self.v1 { crate::run::checkpoint::identity_v1::observe(o) } else { crate::run::checkpoint::identity::observer(o) };
        self.observers.get(i).is_some_and(|s| *s == mine)
    }
}

/// Branch from `from` (`roemer run --from`): the state at the checkpoint's time with this run file's numerics (the
/// state's identity equal: version 2 [`Identity::may_branch`], version 1 [`crate::run::checkpoint::identity_v1::check_branch`]).
/// An observer unchanged at the same place continues (its next time, horizon radius and, with the same time step,
/// its tracers); the others start at the checkpoint's time; a changed horizon observer keeps the original's radius and
/// centre at its place (finding 1.13), and the controllers take their state over (the tracked positions, the excised
/// region). Returns the clock's (t0, first) and the lineage.
/// An error is a [`crate::Error::Checkpoint`].
#[allow(clippy::too_many_arguments)]
pub fn branch<S: super::System + ?Sized>(kind: SystemKind, rf: &RunFile, from: &Path, identity: &Identity, sys: &mut S, slots: &mut [super::ObserverSlot], ctrls: &mut [Box<dyn super::Controller<S> + '_>], env: &mut super::Env, attrs: &[(&str, &str)]) -> crate::Result<(f64, usize, toml::Table)> {
    branch_s(kind, rf, from, identity, sys, slots, ctrls, env, attrs).or_kind(crate::Error::checkpoint)
}

#[allow(clippy::too_many_arguments)]
fn branch_s<S: super::System + ?Sized>(kind: SystemKind, rf: &RunFile, from: &Path, identity: &Identity, sys: &mut S, slots: &mut [super::ObserverSlot], ctrls: &mut [Box<dyn super::Controller<S> + '_>], env: &mut super::Env, attrs: &[(&str, &str)]) -> crate::Result<(f64, usize, toml::Table)> {
    use super::Restore;
    use crate::run::runfile::ObserveSpec;
    if !from.exists() {
        return Err(format!("--from {}: no such checkpoint", from.display()).into());
    }
    // a 0.9 checkpoint is read with the original's observers and time step (from its identity)
    let legacy_rf = match crate::run::checkpoint::legacy::detect(&std::fs::read(from).map_err(|e| format!("--from {}: {e}", from.display()))?) {
        Some(_) => {
            let bytes = std::fs::read(from).map_err(|e| format!("--from {}: {e}", from.display()))?;
            let n = u64::from_le_bytes(bytes.get(8..16).ok_or("--from: truncated")?.try_into().unwrap()) as usize;
            let id = String::from_utf8_lossy(bytes.get(16..16 + n).ok_or("--from: truncated")?).into_owned();
            let original = crate::run::checkpoint::identity_v1::check_branch(&id, rf).map_err(|e| format!("{}: {e}", from.display()))?;
            let mut o = rf.clone();
            o.evolution.courant = original.courant;
            o.observe = original.observe.iter().map(|t| ObserveSpec { kind: v1_kind(t), every: 0.0, keys: Default::default() }).collect();
            Some(o)
        }
        None => None,
    };
    let op = open(from, Some(legacy_rf.as_ref().unwrap_or(rf)), false, env.logger())?.ok_or_else(|| format!("--from {}: cannot be read", from.display()))?;
    op.check_system(kind)?;
    let (original, original_identity) = match &op.identity {
        SavedIdentity::V1(text) => {
            let o = crate::run::checkpoint::identity_v1::check_branch(text, rf).map_err(|e| format!("{}: {e}", from.display()))?;
            (Original { dt: o.courant * rf.grid.spacing, t0: op.clock.t0.unwrap_or(0.0), step: op.clock.step, observers: o.observe.clone(), v1: true }, text.clone())
        }
        SavedIdentity::V2(saved) => {
            identity.may_branch(saved).map_err(|e| format!("{}: {e}", from.display()))?;
            let dt = op.clock.dt.ok_or("--from: the checkpoint's clock has no time step")?;
            let text = op.ck.header.get("identity").and_then(|i| i.get("v1_text")).and_then(|v| v.as_str()).map_or_else(|| format!("{}{}", saved.state, saved.numerics), str::to_string);
            (Original { dt, t0: op.clock.t0.unwrap_or(0.0), step: op.clock.step, observers: saved.observers.clone(), v1: false }, text)
        }
        SavedIdentity::Config(_) => return Err(format!("--from {}: a checkpoint of a library Simulation", from.display()).into()),
    };
    let dt = env.clock.dt;
    let t_ck = original.t0 + original.step as f64 * original.dt;
    let same_step = original.dt.to_bits() == dt.to_bits();
    let (t0, first) = if same_step { (original.t0, original.step) } else { (t_ck, 0) };
    sys.restore(&op.ck, Restore::Branch { same_step }).map_err(|e| e.prefixed(from.display()))?;
    let mode = Restore::Branch { same_step };
    let saved_out = op.output()?;
    let saved_centres: Option<Vec<[f64; 3]>> = op.ck.section("controller/horizon_centres").and_then(|s| s.as_f64()).map(|v| v.chunks(3).map(|c| [c[0], c[1], c[2]]).collect());
    let mut kept = Vec::new();
    for (i, o) in rf.observe.iter().enumerate() {
        let sl = &mut slots[i];
        let section = op.ck.section(&sl.section_name(i)).and_then(|s| s.as_f64());
        let tracer = sl.kind == "tracers";
        if original.same_observer(i, o) && (!tracer || same_step) {
            let v = section.ok_or_else(|| format!("--from {}: no state of observer {}", from.display(), i + 1))?;
            sl.decode(v, &mut env.shared, i, mode, true)?;
            if let (Some(c), Some(h)) = (saved_centres.as_ref().and_then(|c| c.get(i)), env.shared.horizon_centre.get_mut(i)) {
                *h = *c;
            }
            sl.obs.on_branch_kept(&mut env.out);
            kept.push((i + 1).to_string());
        } else {
            if o.every > 0.0 {
                // a new observer: its outputs at the multiples of `every` from the checkpoint's time on
                let mut n = 0.0;
                while n < t_ck - 1e-9 {
                    n += o.every;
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
    // the stars' positions; the excised region always carries over (finding 1.13): the original's (a 0.9
    // checkpoint: its kept radius about the horizons' centroid)
    for c in ctrls.iter_mut() {
        c.restore(&op.ck, sys, env, mode)?;
    }
    let out = &mut env.out;
    out.set_attr("branch_from", &std::fs::canonicalize(from).unwrap_or(from.to_path_buf()).display().to_string());
    out.set_attr("branch_time", &format!("{t_ck}"));
    out.set_attr("branch_step", &format!("{} (of the original run, time step {})", original.step, original.dt));
    // the original's run file as roemer stored it in its output, else its identity
    out.set_attr("branch_original_run_file", saved_out.attr("run_file").unwrap_or(&original_identity));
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

/// The kind of an observer from its version-1 text (`ObserveSpec { kind: "…", … }`).
fn v1_kind(text: &str) -> String {
    text.split("kind: \"").nth(1).and_then(|r| r.split('"').next()).unwrap_or_default().to_string()
}

