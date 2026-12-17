//! Opening a checkpoint to resume or branch from (the 0.10 container, or a 0.9 format through
//! [`crate::checkpoint::legacy`]), and the header the loop writes.

use super::clock::SavedClock;
use super::system::SystemKind;
use crate::checkpoint::identity::Identity;
use crate::checkpoint::legacy::{self, Format};
use crate::checkpoint::{self, Checkpoint, Source};
use crate::runfile::RunFile;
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
    pub fn f64s(&self, name: &str) -> Result<&[f64], String> {
        self.ck.section(name).and_then(|s| s.as_f64()).ok_or_else(|| format!("{}: no section {name}", self.path.display()))
    }

    /// The run output it holds.
    pub fn output(&self) -> Result<crate::output::RunOutput, String> {
        let b = self.ck.section("output").and_then(|s| s.as_bytes()).ok_or_else(|| format!("{}: no output section", self.path.display()))?;
        crate::output::RunOutput::from_bytes(b.to_vec())
    }

    /// Check that it belongs to the system `kind`.
    pub fn check_system(&self, kind: SystemKind) -> Result<(), String> {
        match self.system() {
            Some(s) if s == kind.name() => Ok(()),
            Some(s) => Err(format!("{}: a checkpoint of a {} run, not of a {} run", self.path.display(), s.replace('_', " "), kind.name().replace('_', " "))),
            None => Err(format!("{}: the checkpoint names no system", self.path.display())),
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
pub fn open(path: &Path, rf: Option<&RunFile>, keep_v09: bool, log: &mut dyn FnMut(&str)) -> Result<Option<Opened>, String> {
    let prev = checkpoint::prev_path(path);
    let file = if path.exists() {
        path.to_path_buf()
    } else if prev.exists() {
        prev.clone()
    } else {
        return Ok(None);
    };
    let mut head = [0u8; 8];
    {
        use std::io::Read;
        let mut f = std::fs::File::open(&file).map_err(|e| format!("{}: {e}", file.display()))?;
        let _ = f.read(&mut head).map_err(|e| format!("{}: {e}", file.display()))?;
    }
    if &head != checkpoint::MAGIC
        && let Some(format) = legacy::detect(&head)
    {
        let l = legacy::read_file(&file, rf).map_err(|e| e.to_string())?;
        if keep_v09 {
            let v09 = v09_path(path);
            if !v09.exists() {
                std::fs::copy(&file, &v09).map_err(|e| format!("{}: {e}", v09.display()))?;
                log(&format!("{}: a checkpoint of release 0.9 ({}); a copy is kept as {} (0.9 cannot read the new format)", file.display(), format.name(), v09.display()));
            }
        }
        let clock = SavedClock::of(&l.checkpoint.header).map_err(|e| format!("{}: {e}", file.display()))?;
        return Ok(Some(Opened { ck: l.checkpoint, legacy: Some(format), identity: SavedIdentity::V1(l.identity_v1), clock, path: file }));
    }
    if &head != checkpoint::MAGIC && file != prev && prev.exists() {
        // neither the container nor a 0.9 format: damaged (e.g. cut short at its start); the previous file
        log(&format!("checkpoint damaged ({}: not a checkpoint); falling back to {}", file.display(), prev.display()));
        return open_prev(path, &prev, rf);
    }
    let (ck, src) = checkpoint::load(path, &|_| true, log).map_err(|e| e.to_string())?.ok_or_else(|| format!("{}: no checkpoint", path.display()))?;
    let used = if src == Source::Current { path.to_path_buf() } else { prev };
    let identity = identity_of(&ck.header, &used)?;
    let clock = SavedClock::of(&ck.header).map_err(|e| format!("{}: {e}", used.display()))?;
    Ok(Some(Opened { ck, legacy: None, identity, clock, path: used }))
}

/// [`open`] on the previous file only.
fn open_prev(path: &Path, prev: &Path, rf: Option<&RunFile>) -> Result<Option<Opened>, String> {
    let mut head = [0u8; 8];
    {
        use std::io::Read;
        let mut f = std::fs::File::open(prev).map_err(|e| format!("{}: {e}", prev.display()))?;
        let _ = f.read(&mut head).map_err(|e| format!("{}: {e}", prev.display()))?;
    }
    if &head != checkpoint::MAGIC && legacy::detect(&head).is_some() {
        let l = legacy::read_file(prev, rf).map_err(|e| e.to_string())?;
        let clock = SavedClock::of(&l.checkpoint.header).map_err(|e| format!("{}: {e}", prev.display()))?;
        let _ = path;
        return Ok(Some(Opened { legacy: Some(l.format), identity: SavedIdentity::V1(l.identity_v1), ck: l.checkpoint, clock, path: prev.to_path_buf() }));
    }
    let ck = checkpoint::read(prev, &|_| true).map_err(|e| e.to_string())?;
    let identity = identity_of(&ck.header, prev)?;
    let clock = SavedClock::of(&ck.header).map_err(|e| format!("{}: {e}", prev.display()))?;
    Ok(Some(Opened { ck, legacy: None, identity, clock, path: prev.to_path_buf() }))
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
pub fn check_resume(opened: &Opened, rf: &RunFile, identity: &Identity) -> Result<(), String> {
    match &opened.identity {
        SavedIdentity::V2(saved) => identity.may_resume(saved).map_err(|e| format!("{}: {e}", opened.path.display())),
        SavedIdentity::V1(text) => {
            if crate::checkpoint::identity_v1::matches(text.as_bytes(), rf) {
                Ok(())
            } else {
                Err(format!("{}: written by a different run file; remove it to start again (or resume with roemer 0.9.x)", opened.path.display()))
            }
        }
        SavedIdentity::Config(_) => Err(format!("{}: a checkpoint of a library Simulation, not of a run file", opened.path.display())),
    }
}

/// Take a checkpoint over: the system's sections, each observer's (`observer/<i>/<kind>`) and each controller's.
pub fn restore_all<S: super::System + ?Sized>(op: &Opened, sys: &mut S, slots: &mut [super::ObserverSlot], ctrls: &mut [Box<dyn super::Controller<S> + '_>], env: &mut super::Env, mode: super::Restore) -> Result<(), String> {
    sys.restore(&op.ck, mode).map_err(|e| format!("{}: {e}", op.path.display()))?;
    for (i, sl) in slots.iter_mut().enumerate() {
        let v = op.f64s(&sl.section_name(i)).map_err(|_| format!("{}: the observers differ from the run file's (no section {})", op.path.display(), sl.section_name(i)))?;
        sl.decode(v, &mut env.shared, i, mode, true)?;
    }
    for c in ctrls.iter_mut() {
        c.restore(&op.ck, sys, env, mode)?;
    }
    Ok(())
}
