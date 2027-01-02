//! Whose a checkpoint is: every setting of the run file with its value, defaults filled in, and what the files that it reads hold.
//!
//! The settings are lines `[table] key = value`, made from the table of keys ([`crate::run::registry::KeySpec`]) and not from a list of
//! their own, so a new key is part of the identity from the day it exists. Two files of one run give the same lines: comments, the
//! order, a default that is written out, and the place of an input file do not matter. `[device]` and `[checkpoint]` are not in it: they
//! say where a run is computed and what is kept, not what it is. A default that follows from other values stands as its rule.
//!
//! A key that is newer than a checkpoint is not in it: for such a one [`when_missing`] gives the value that the run had without it.
//!
//! - A run goes on ([`Identity::may_resume`]) when all is the same.
//! - It branches ([`Identity::may_branch`]) when what defines the evolved state and its layout is the same ([`of_the_state`]): numerics,
//!   the gauge's parameters, `t_end` and the observers may differ.
//!
//! Numbers are written in the shortest form that reads back to the same bits, texts with quotes and escapes.

use super::sha256::{hex, sha256_file};
use crate::run::runfile::RunFile;

/// The version written in the header's `[identity] version`.
pub const VERSION: i64 = 3;

/// The attributes of an output that say whose it is.
const SETTINGS: &str = "settings";
const INPUTS: &str = "inputs";

/// An external file a run reads, as it was when the identity was taken.
#[derive(Clone, Debug, PartialEq)]
pub struct Input {
    /// Where the run file names it (`"[initial_data] file"`).
    pub key: String,
    /// The path it was read from (for people: only the contents are compared).
    pub path: String,
    /// Its size in bytes.
    pub bytes: u64,
    /// Its SHA-256 (hexadecimal).
    pub sha256: String,
}

/// A run's identity.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Identity {
    /// `[table] key` and the value, in the order of the table of keys.
    pub settings: Vec<(String, String)>,
    /// One text per `[[observe]]`: its keys and values.
    pub observers: Vec<String>,
    pub inputs: Vec<Input>,
}

impl Identity {
    /// The identity of `rf` with its input files read.
    pub fn of(rf: &RunFile) -> crate::Result<Self> {
        rf.identity.clone().with_inputs(&rf.inputs)
    }

    /// With the sizes and hashes of `files`.
    pub fn with_inputs(mut self, files: &[crate::run::runfile::Input]) -> crate::Result<Self> {
        for f in files {
            let (digest, bytes) = sha256_file(std::path::Path::new(&f.path)).map_err(|e| crate::Error::io(format!("{} = {}", f.key, f.path), &e))?;
            self.inputs.push(Input { key: f.key.clone(), path: f.path.clone(), bytes, sha256: hex(&digest) });
        }
        Ok(self)
    }

    /// Whether the run may go on from the checkpoint at `at` with the identity `saved`. The error names what differs and what to do.
    pub fn may_resume(&self, saved: &Identity, at: &str) -> Result<(), String> {
        let mut found = self.different_settings(saved);
        let n = self.observers.len().max(saved.observers.len());
        found.extend((0..n).filter(|i| self.observers.get(*i) != saved.observers.get(*i)).map(|i| {
            let text = |o: &Identity| o.observers.get(i).cloned().unwrap_or("none".into());
            format!("[[observe {}]] was {{ {} }} and is {{ {} }}", i + 1, text(saved), text(self))
        }));
        found.extend(self.different_inputs(saved));
        if found.is_empty() {
            return Ok(());
        }
        let ways = if self.may_branch(saved).is_ok() {
            format!("To go on from it with the new values: roemer run --from {at} --out ANOTHER_FOLDER FILE. To start again: remove it")
        } else {
            "To start again: remove it, or give another folder with --out".into()
        };
        Err(format!("{at}: a checkpoint of another run: {}. {ways}", found.join("; ")))
    }

    /// Whether a run may branch from a checkpoint with the identity `saved`. The error names what differs.
    pub fn may_branch(&self, saved: &Identity) -> Result<(), String> {
        let mut found = Vec::new();
        for (key, now, then) in self.changes(saved) {
            if of_the_state(key, now, then) {
                found.push(change(key, now, then));
            }
        }
        found.extend(self.different_inputs(saved));
        if found.is_empty() {
            return Ok(());
        }
        Err(format!("cannot branch from this checkpoint: {}. A branch may change the numerics ([evolution], [fluid] within the same ghost cells, [fluid.atmosphere]), the gauge's parameters, the observers and t_end, not the grid, the data and the equations", found.join("; ")))
    }

    /// The settings that differ: the key, the value here and the value of `saved`.
    fn changes<'a>(&'a self, saved: &'a Identity) -> Vec<(&'a str, Option<&'a str>, Option<&'a str>)> {
        let of = |id: &'a Identity, key: &str| id.settings.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str());
        let mut all: Vec<_> = self.settings.iter().map(|(k, v)| (k.as_str(), Some(v.as_str()), of(saved, k))).collect();
        all.extend(saved.settings.iter().filter(|(k, _)| of(self, k).is_none()).map(|(k, v)| (k.as_str(), None, Some(v.as_str()))));
        all.retain(|(k, now, then)| now.or(when_missing(k)) != then.or(when_missing(k)));
        all
    }

    fn different_settings(&self, saved: &Identity) -> Vec<String> {
        self.changes(saved).into_iter().map(|(k, now, then)| change(k, now, then)).collect()
    }

    /// The input files whose contents differ, each named.
    fn different_inputs(&self, saved: &Identity) -> Vec<String> {
        let mut out = Vec::new();
        for n in &self.inputs {
            match saved.inputs.iter().find(|s| s.key == n.key) {
                None => out.push(format!("{} = {} was not read by the checkpoint's run", n.key, n.path)),
                Some(s) if s.sha256 != n.sha256 || s.bytes != n.bytes => {
                    out.push(format!("the file of {} holds something else: {} ({} bytes, SHA-256 {}) then, {} ({} bytes, SHA-256 {}) now", n.key, s.path, s.bytes, s.sha256, n.path, n.bytes, n.sha256))
                }
                _ => {}
            }
        }
        out.extend(saved.inputs.iter().filter(|s| !self.inputs.iter().any(|n| n.key == s.key)).map(|s| format!("{} = {} is not read by this run file", s.key, s.path)));
        out
    }

    /// The settings as text, one line each.
    pub fn text(&self) -> String {
        self.settings.iter().map(|(k, v)| format!("{k} = {v}\n")).collect()
    }

    /// The header tables: `[identity]` (version, settings, observers) and `[inputs]` (one table per file: key, path, bytes, sha256).
    pub fn to_header(&self) -> (toml::Table, toml::Table) {
        let mut id = toml::Table::new();
        id.insert("version".into(), VERSION.into());
        id.insert("settings".into(), self.text().into());
        id.insert("observers".into(), self.observers.clone().into());
        let mut inp = toml::Table::new();
        let files: Vec<toml::Value> = self
            .inputs
            .iter()
            .map(|i| {
                let mut t = toml::Table::new();
                t.insert("key".into(), i.key.clone().into());
                t.insert("path".into(), i.path.clone().into());
                t.insert("bytes".into(), toml::Value::Integer(i.bytes as i64));
                t.insert("sha256".into(), i.sha256.clone().into());
                t.into()
            })
            .collect();
        inp.insert("files".into(), files.into());
        (id, inp)
    }

    /// Write it into an output: the attributes `settings` and `inputs`, TOML of the header's tables.
    pub fn note(&self, out: &mut crate::run::output::RunOutput) {
        let (id, inputs) = self.to_header();
        out.set_attr(SETTINGS, &id.to_string());
        out.set_attr(INPUTS, &inputs.to_string());
    }

    /// The identity of the run that wrote `out`; `None`: it does not say (a run without a file, or of roemer 0.16 and older).
    pub fn noted(out: &crate::run::output::RunOutput) -> Option<Self> {
        let table = |k: &str| out.attr(k)?.parse::<toml::Table>().ok();
        Self::from_header(&table(SETTINGS)?, table(INPUTS).as_ref()).ok()
    }

    /// Whether both are of one run: the same settings, observers and contents of the input files.
    pub fn same_run(&self, other: &Identity) -> bool {
        self.changes(other).is_empty() && self.observers == other.observers && self.different_inputs(other).is_empty()
    }

    /// Read the tables [`to_header`](Self::to_header) wrote (their version is checked by [`crate::run::resume::open`]).
    pub fn from_header(id: &toml::Table, inp: Option<&toml::Table>) -> Result<Self, String> {
        let bad = |m: &str| format!("checkpoint identity: {m}");
        let settings = id.get("settings").and_then(|v| v.as_str()).ok_or_else(|| bad("no settings"))?;
        let settings = settings.lines().map(|l| l.split_once(" = ").map(|(k, v)| (k.to_string(), v.to_string())).ok_or_else(|| bad("a setting without a value"))).collect::<Result<_, _>>()?;
        let observers = id.get("observers").and_then(|v| v.as_array()).ok_or_else(|| bad("no observers"))?.iter().map(|v| v.as_str().map(str::to_string).ok_or_else(|| bad("an observer is not text"))).collect::<Result<_, _>>()?;
        let mut inputs = Vec::new();
        for t in inp.and_then(|t| t.get("files")).and_then(|v| v.as_array()).into_iter().flatten() {
            let s = |k: &str| t.get(k).and_then(|v| v.as_str()).map(str::to_string).ok_or_else(|| bad(&format!("an input has no {k}")));
            let bytes = t.get("bytes").and_then(|v| v.as_integer()).filter(|b| *b >= 0).ok_or_else(|| bad("an input has no bytes"))? as u64;
            inputs.push(Input { key: s("key")?, path: s("path")?, bytes, sha256: s("sha256")? });
        }
        Ok(Self { settings, observers, inputs })
    }
}

/// `[evolution] t_end was 5.0 and is 10.0`.
fn change(key: &str, now: Option<&str>, then: Option<&str>) -> String {
    format!("{key} was {} and is {}", then.unwrap_or("not there"), now.unwrap_or("not there"))
}

/// What a run does whose settings do not name `key`, where that is one of its values: the key came with a later version, or does not act with
/// the other settings.
fn when_missing(key: &str) -> Option<&'static str> {
    match key {
        "[boundary] fall_off" => Some("1.0"),
        "[gauge] fit_start" | "[evolution] join_refill" => Some("false"),
        "[evolution] join_uncopied" => Some("1"),
        "[evolution] difference_order" | "[evolution] join_order" => Some("4"),
        "[scalar_gauss_bonnet] scalar_scheme" => Some("\"centred\""),
        _ => None,
    }
}

/// Whether the setting `key` defines the evolved state and its layout, so that a branch must keep it: what is evolved, the grid, the data
/// and the tables of matter; not the numerics.
fn of_the_state(key: &str, now: Option<&str>, then: Option<&str>) -> bool {
    let (table, name) = key.strip_prefix('[').and_then(|k| k.split_once("] ")).unwrap_or(("", key));
    let block = table.trim_start_matches('[').split(['.', ' ']).next().unwrap_or_default();
    match (block, name) {
        ("evolution", _) => matches!(name, "formulation" | "cowling"),
        ("gauge", _) => matches!(name, "initial" | "source" | "fit_start"),
        ("boundary", "fall_off") => false,
        // (the two rules for waves that leave act on the rates; the others are part of the state)
        ("boundary", _) => [now, then].iter().any(|v| !matches!(v, Some("\"sommerfeld\"" | "\"interior_rate\""))),
        ("fluid", "reconstruction") => ghost_cells(now) != ghost_cells(then),
        // (a field that is there on one side only, and the shape it started with)
        ("fluid", _) if table == "fluid.magnetic" => now.is_none() || then.is_none() || matches!(name, "a_b" | "b_max" | "e_mag" | "p_cut" | "n_s"),
        ("fluid", _) => table == "fluid.eos",
        _ => true,
    }
}

/// The ghost cells of a `[fluid] reconstruction`.
fn ghost_cells(word: Option<&str>) -> Option<usize> {
    use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction};
    let reconstruction = Reconstruction::parse(word?.trim_matches('"'))?;
    Some(FluidScheme { reconstruction, ..Default::default() }.ghost())
}

/// A value as text: numbers exact, texts with quotes, lists and tables in order.
pub(crate) fn value(v: &toml::Value) -> String {
    match v {
        toml::Value::String(s) => format!("{s:?}"),
        toml::Value::Float(x) => format!("{x:?}"),
        toml::Value::Array(a) => format!("[{}]", a.iter().map(value).collect::<Vec<_>>().join(", ")),
        toml::Value::Table(t) => format!("{{ {} }}", t.iter().map(|(k, v)| format!("{k:?} = {}", value(v))).collect::<Vec<_>>().join(", ")),
        v => v.to_string(),
    }
}

#[cfg(test)]
mod tests;
