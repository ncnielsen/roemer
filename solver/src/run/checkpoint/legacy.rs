//! Readers of the checkpoint formats before 0.10 (0.10 step 1, C1.3; design `design_0.10_step1.md`, section 3,
//! "Migration"): NRCKPT02–05 (vacuum runs), NRCKFL01 (stars on one level), NRCKFT01 (refined fluid runs) and the
//! version-3 checkpoint of [`crate::run::simulation::Simulation`] (the pump), each turned into the in-memory
//! [`Checkpoint`] of the 0.10 container.
//!
//! **Not yet used by any runner**: C2 resumes old checkpoints through these readers (and keeps a copy of the old
//! file as `<name>.ckpt.v09`). The old formats carry no lengths for everything, so the runner formats need the run
//! file they belong to (its observers' kinds; for NRCKPT02/03 its levels' sizes; for NRCKFL01 its time step).
//!
//! ## What a converted checkpoint holds
//!
//! Header:
//! - `checkpoint_format = 1`, `system` = `"vacuum_tree"`, `"point_star"`, `"fluid_tree"` or `"single_grid"`;
//! - `[legacy] format` (the old magic, e.g. `"NRCKPT05"`);
//! - `[identity] version = 1`, `text` (the version-1 identity the old file holds: the run file's 0.9 `Debug` form,
//!   compared with [`super::identity_v1::forms`]; for Simulation v3 its configuration text);
//! - `[clock]`: `step` (the step to run next), `steps` (the run's number of steps), `t0`, `dt`, `t` as the hex of their
//!   f64 bits (`t` as the old file stored it, or `step × dt` for NRCKFL01; Simulation v3: `step`, `steps` only).
//!
//! Sections (all version 1):
//! - trees (vacuum, refined fluid): `tree.layout` (bytes: u64 levels; per level u64 boxes; per box u64 points per
//!   side, three f64 origin, u64 parent index; decoded by [`layout`]), `tree.fields` (every box's grid values, level by
//!   level, box by box), `tree.older` (the boxes' earlier states that exist, in the same order) and `tree.older.present`
//!   (bytes: 1 or 0 per box);
//! - one-level star: `grid.fields`;
//! - fluids: `fluid.u`, `fluid.q` (five per cell; refined: box by box);
//! - `controller/tracking` (the tracked punctures or stars, x y z each);
//! - refined fluid, lifted from the old output's attributes: `controller/excision` (the largest horizon radius,
//!   `excision_radius`), `controller/horizon_centres` (x y z per horizon observer, `horizon_centres`); the clock's `t0`
//!   from `branch_t0`;
//! - `observer/<i>/<kind>` per observer `i` (from 0), f64 (not scanned for finiteness):
//!   - vacuum: `next, guess, f, [m, flux (m values), energy if f = 1], c, [k, coefficients (k values) if c = 1],
//!     search, separation` (f, c: 0 or 1; search: 0 open, 1 below `separation`, 2 found);
//!   - star and refined fluid: `next, horizon_radius`, then a `tracers` observer's state;
//! - Simulation v3: `grid.data`, `simulation.meta`, `observer/<i>/simulation`;
//! - `output`: the run output so far (HDF5 bytes), as the old file held it (the lifted attributes still in it).

use super::{Checkpoint, Error, Result, Section};
use crate::run::runfile::RunFile;

/// The old formats.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Nrckpt02,
    Nrckpt03,
    Nrckpt04,
    Nrckpt05,
    Nrckfl01,
    Nrckft01,
    SimulationV3,
}

impl Format {
    /// The name written in the header's `[legacy] format`.
    pub fn name(self) -> &'static str {
        match self {
            Format::Nrckpt02 => "NRCKPT02",
            Format::Nrckpt03 => "NRCKPT03",
            Format::Nrckpt04 => "NRCKPT04",
            Format::Nrckpt05 => "NRCKPT05",
            Format::Nrckfl01 => "NRCKFL01",
            Format::Nrckft01 => "NRCKFT01",
            Format::SimulationV3 => "simulation-v3",
        }
    }
}

/// The magic of Simulation's version-3 checkpoints (an f64 header).
const SIMULATION_V3_MAGIC: f64 = 7.0723e7 + 3.0;

/// The format of an old checkpoint, from its first eight bytes (None: not one of them).
pub fn detect(bytes: &[u8]) -> Option<Format> {
    let head: &[u8; 8] = bytes.get(..8)?.try_into().ok()?;
    Some(match head {
        b"NRCKPT02" => Format::Nrckpt02,
        b"NRCKPT03" => Format::Nrckpt03,
        b"NRCKPT04" => Format::Nrckpt04,
        b"NRCKPT05" => Format::Nrckpt05,
        b"NRCKFL01" => Format::Nrckfl01,
        b"NRCKFT01" => Format::Nrckft01,
        _ if f64::from_le_bytes(*head) == SIMULATION_V3_MAGIC => Format::SimulationV3,
        _ => return None,
    })
}

/// A converted old checkpoint.
#[derive(Clone, Debug, PartialEq)]
pub struct Legacy {
    pub format: Format,
    /// The version-1 identity the old file holds (also in the header).
    pub identity_v1: String,
    pub checkpoint: Checkpoint,
}

/// Read the old checkpoint at `path` (see [`read`]).
pub fn read_file(path: &std::path::Path, rf: Option<&RunFile>) -> Result<Legacy> {
    let bytes = std::fs::read(path)?;
    read(&bytes, rf).map_err(|e| match e {
        Error::Corrupt(m) => Error::Corrupt(format!("{}: {m}", path.display())),
        Error::Refused(m) => Error::Refused(format!("{}: {m}", path.display())),
        e => e,
    })
}

/// Convert an old checkpoint. The runner formats need the run file they belong to (`rf`); Simulation v3 does not.
/// The identity is not compared here: the caller compares [`Legacy::identity_v1`] with
/// [`super::identity_v1::forms`].
pub fn read(bytes: &[u8], rf: Option<&RunFile>) -> Result<Legacy> {
    let format = detect(bytes).ok_or_else(|| Error::Refused("not a checkpoint of a release before 0.10 (unknown magic)".into()))?;
    if format == Format::SimulationV3 {
        return simulation_v3(bytes);
    }
    let rf = rf.ok_or_else(|| Error::Refused(format!("a {} checkpoint is read with its run file", format.name())))?;
    let mut r = Reader { b: bytes, at: 8 };
    let identity = String::from_utf8(r.bytes()?).map_err(|_| Error::Corrupt("the identity is not UTF-8".into()))?;
    let mut ck = match format {
        Format::Nrckfl01 => point_star(&mut r, rf)?,
        Format::Nrckft01 => fluid_tree(&mut r, rf)?,
        _ => vacuum(&mut r, rf, format)?,
    };
    if r.at != bytes.len() {
        return Err(Error::Corrupt(format!("{} bytes after the end of the {} checkpoint", bytes.len() - r.at, format.name())));
    }
    let mut legacy = toml::Table::new();
    legacy.insert("format".into(), toml::Value::String(format.name().into()));
    ck.header.insert("legacy".into(), toml::Value::Table(legacy));
    let mut id = toml::Table::new();
    id.insert("version".into(), toml::Value::Integer(1));
    id.insert("text".into(), toml::Value::String(identity.clone()));
    ck.header.insert("identity".into(), toml::Value::Table(id));
    Ok(Legacy { format, identity_v1: identity, checkpoint: ck })
}

/// The boxes of a `tree.layout` section: per level, per box (points per side, origin, parent index).
pub fn layout(section: &Section) -> Result<Vec<Vec<(usize, [f64; 3], usize)>>> {
    let b = section.as_bytes().ok_or_else(|| Error::Refused("tree.layout is not a bytes section".into()))?;
    let mut r = Reader { b, at: 0 };
    let mut out = Vec::new();
    for _ in 0..r.u64()? {
        let mut lv = Vec::new();
        for _ in 0..r.u64()? {
            let n = r.u64()? as usize;
            let o = [r.f64()?, r.f64()?, r.f64()?];
            lv.push((n, o, r.u64()? as usize));
        }
        out.push(lv);
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------------------------

/// Little-endian reading with lengths checked against the buffer.
struct Reader<'a> {
    b: &'a [u8],
    at: usize,
}

impl Reader<'_> {
    fn take(&mut self, n: usize) -> Result<&[u8]> {
        let end = self.at.checked_add(n).filter(|e| *e <= self.b.len()).ok_or_else(|| Error::Corrupt("the checkpoint is truncated".into()))?;
        let s = &self.b[self.at..end];
        self.at = end;
        Ok(s)
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn f64s(&mut self) -> Result<Vec<f64>> {
        let n = self.u64()? as usize;
        let b = self.take(n.checked_mul(8).ok_or_else(|| Error::Corrupt("a length overflows".into()))?)?;
        Ok(b.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
    }
    fn bytes(&mut self) -> Result<Vec<u8>> {
        let n = self.u64()? as usize;
        Ok(self.take(n)?.to_vec())
    }
    fn first(&mut self, what: &str) -> Result<f64> {
        self.f64s()?.first().copied().ok_or_else(|| Error::Corrupt(format!("{what}: an empty array")))
    }
}

/// The layout encoding of `tree.layout`.
pub fn encode_layout(layout: &[Vec<(usize, [f64; 3], usize)>]) -> Vec<u8> {
    let mut b = Vec::new();
    b.extend_from_slice(&(layout.len() as u64).to_le_bytes());
    for lv in layout {
        b.extend_from_slice(&(lv.len() as u64).to_le_bytes());
        for (n, o, p) in lv {
            b.extend_from_slice(&(*n as u64).to_le_bytes());
            for x in o {
                b.extend_from_slice(&x.to_le_bytes());
            }
            b.extend_from_slice(&(*p as u64).to_le_bytes());
        }
    }
    b
}

fn hex(x: f64) -> toml::Value {
    toml::Value::String(format!("{:016x}", x.to_bits()))
}

/// The header of a runner checkpoint: system and clock.
fn header(system: &str, step: usize, steps: usize, t0: f64, dt: f64, t: f64) -> toml::Table {
    let mut h = toml::Table::new();
    h.insert("checkpoint_format".into(), toml::Value::Integer(1));
    h.insert("system".into(), toml::Value::String(system.into()));
    let mut c = toml::Table::new();
    c.insert("step".into(), toml::Value::Integer(step as i64));
    c.insert("steps".into(), toml::Value::Integer(steps as i64));
    c.insert("t0".into(), hex(t0));
    c.insert("dt".into(), hex(dt));
    c.insert("t".into(), hex(t));
    h.insert("clock".into(), toml::Value::Table(c));
    h
}

/// The run's time step and number of steps from `t0` (as the 0.9 loops computed them).
fn time_grid(rf: &RunFile, t0: f64) -> (f64, usize) {
    let dt = rf.evolution.courant * rf.grid.spacing;
    (dt, ((rf.evolution.t_end - t0) / dt).round() as usize)
}

fn observer_name(i: usize, rf: &RunFile) -> String {
    format!("observer/{i}/{}", rf.observe[i].kind)
}

/// The tree's sections from per-box data: layout, fields, earlier states.
fn tree_sections(layout: &[Vec<(usize, [f64; 3], usize)>], fields: Vec<f64>, older: Vec<Option<Vec<f64>>>) -> Vec<Section> {
    let present = older.iter().map(|o| o.is_some() as u8).collect();
    vec![
        Section::bytes("tree.layout", 1, encode_layout(layout)),
        Section::f64("tree.fields", 1, fields),
        Section::f64("tree.older", 1, older.into_iter().flatten().flatten().collect()),
        Section::bytes("tree.older.present", 1, present),
    ]
}

/// NRCKPT02–05: vacuum trees (runner::save_checkpoint of 0.9).
fn vacuum(r: &mut Reader, rf: &RunFile, format: Format) -> Result<Checkpoint> {
    let (v5, v3) = (format == Format::Nrckpt05, format == Format::Nrckpt03);
    let v4 = v5 || format == Format::Nrckpt04;
    let step = r.u64()? as usize;
    let t = r.first("the time")?;
    let mut layout = Vec::new();
    let mut older = Vec::new();
    if v4 {
        for _ in 0..r.u64()? {
            let mut lv = Vec::new();
            for _ in 0..r.u64()? {
                let n = r.u64()? as usize;
                let o = r.f64s()?;
                if o.len() != 3 {
                    return Err(Error::Corrupt("a box origin is not three values".into()));
                }
                lv.push((n, [o[0], o[1], o[2]], r.u64()? as usize));
            }
            layout.push(lv);
        }
        for _ in 0..layout.iter().map(Vec::len).sum::<usize>() {
            older.push(if r.u64()? == 1 { Some(r.f64s()?) } else { None });
        }
    } else {
        // one box per level: the origins, then each level's earlier state; the sizes from the run file
        let o = r.f64s()?;
        if o.len() % 3 != 0 {
            return Err(Error::Corrupt("the origins are not triples".into()));
        }
        for (l, v) in o.chunks(3).enumerate() {
            layout.push(vec![(rf.grid.points_of_level(l), [v[0], v[1], v[2]], 0)]);
        }
        for _ in 0..layout.len() {
            older.push(if r.u64()? == 1 { Some(r.f64s()?) } else { None });
        }
    }
    let mut fields = Vec::new();
    for _ in 0..layout.iter().map(Vec::len).sum::<usize>() {
        fields.extend(r.f64s()?);
    }
    let tracked = r.f64s()?;
    let guesses = r.f64s()?;
    let next = r.f64s()?;
    let n_obs = rf.observe.len();
    if next.len() != n_obs || guesses.len() != n_obs {
        return Err(Error::Refused(format!("the checkpoint has {} observers, the run file {n_obs}", next.len())));
    }
    let mut obs: Vec<Vec<f64>> = (0..n_obs).map(|i| vec![next[i], guesses[i]]).collect();
    for o in obs.iter_mut() {
        if r.u64()? == 1 {
            let (v, e) = (r.f64s()?, r.first("a flux energy")?);
            o.extend([1.0, v.len() as f64]);
            o.extend(v);
            o.push(e);
        } else {
            o.push(0.0);
        }
    }
    for o in obs.iter_mut() {
        if v3 || v4 {
            if r.u64()? == 1 {
                let v = r.f64s()?;
                o.extend([1.0, v.len() as f64]);
                o.extend(v);
                continue;
            }
        }
        o.push(0.0);
    }
    for o in obs.iter_mut() {
        let (tag, sep) = if v5 {
            match r.u64()? {
                0 => (0.0, 0.0),
                1 => (1.0, r.first("a search separation")?),
                _ => (2.0, 0.0),
            }
        } else {
            (0.0, 0.0)
        };
        o.extend([tag, sep]);
    }
    let output = r.bytes()?;
    let (dt, steps) = time_grid(rf, 0.0);
    let mut sections = tree_sections(&layout, fields, older);
    sections.push(Section::f64("controller/tracking", 1, tracked));
    for (i, o) in obs.into_iter().enumerate() {
        sections.push(Section::f64(observer_name(i, rf), 1, o));
    }
    sections.push(Section::bytes("output", 1, output));
    Ok(Checkpoint { header: header("vacuum_tree", step, steps, 0.0, dt, t), sections })
}

/// The observer sections of a fluid run: `next, horizon_radius`, then each tracer observer's state, in order.
fn fluid_observers(rf: &RunFile, next: &[f64], horizon_r: &[f64], tracers: Vec<Vec<f64>>) -> Result<Vec<Section>> {
    let n_obs = rf.observe.len();
    if next.len() != n_obs || horizon_r.len() != n_obs {
        return Err(Error::Refused(format!("the checkpoint has {} observers, the run file {n_obs}", next.len())));
    }
    let tracer_obs = rf.observe.iter().filter(|o| o.kind == "tracers").count();
    if tracers.len() != tracer_obs {
        return Err(Error::Refused(format!("the checkpoint holds {} tracer states, the run file has {tracer_obs} tracer observers", tracers.len())));
    }
    let mut tracers = tracers.into_iter();
    Ok((0..n_obs)
        .map(|i| {
            let mut v = vec![next[i], horizon_r[i]];
            if rf.observe[i].kind == "tracers" {
                v.extend(tracers.next().expect("counted"));
            }
            Section::f64(observer_name(i, rf), 1, v)
        })
        .collect())
}

/// NRCKFL01: a star on one level (runner::run_fluid of 0.9).
fn point_star(r: &mut Reader, rf: &RunFile) -> Result<Checkpoint> {
    let step = r.u64()? as usize;
    let grid = r.f64s()?;
    let (u, q) = (r.f64s()?, r.f64s()?);
    let next = r.f64s()?;
    let output = r.bytes()?;
    // the horizon searches' last radii (since 0.5), then one state per tracer observer
    let horizon_r = if r.at < r.b.len() { r.f64s()? } else { vec![0.0; next.len()] };
    let mut tracers = Vec::new();
    while r.at < r.b.len() {
        tracers.push(r.f64s()?);
    }
    let (dt, steps) = time_grid(rf, 0.0);
    let mut sections = vec![Section::f64("grid.fields", 1, grid), Section::f64("fluid.u", 1, u), Section::f64("fluid.q", 1, q)];
    sections.extend(fluid_observers(rf, &next, &horizon_r, tracers)?);
    sections.push(Section::bytes("output", 1, output));
    Ok(Checkpoint { header: header("point_star", step, steps, 0.0, dt, step as f64 * dt), sections })
}

/// NRCKFT01: refined fluid runs (runner/refined_fluid.rs of 0.9).
fn fluid_tree(r: &mut Reader, rf: &RunFile) -> Result<Checkpoint> {
    let step = r.u64()? as usize;
    let t = r.first("the time")?;
    let (mut layout, mut fields, mut older, mut u, mut q) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for _ in 0..r.u64()? {
        let mut lv = Vec::new();
        for _ in 0..r.u64()? {
            let n = r.u64()? as usize;
            let o = r.f64s()?;
            if o.len() != 3 {
                return Err(Error::Corrupt("a box origin is not three values".into()));
            }
            lv.push((n, [o[0], o[1], o[2]], r.u64()? as usize));
            fields.extend(r.f64s()?);
            older.push(if r.u64()? == 1 { Some(r.f64s()?) } else { None });
            u.extend(r.f64s()?);
            q.extend(r.f64s()?);
        }
        layout.push(lv);
    }
    let tracked = r.f64s()?;
    let next = r.f64s()?;
    let horizon_r = r.f64s()?;
    let output = r.bytes()?;
    let mut tracers = Vec::new();
    while r.at < r.b.len() {
        tracers.push(r.f64s()?);
    }
    // the control state the 0.9 loop kept in output attributes
    let out = crate::run::output::RunOutput::from_bytes(output.clone()).map_err(|e| Error::Corrupt(format!("the run output: {e}")))?;
    let num = |k: &str| -> Result<Option<f64>> { out.attr(k).map(|v| v.trim().parse::<f64>().map_err(|_| Error::Corrupt(format!("attribute {k} = {v} is not a number")))).transpose() };
    let t0 = num("branch_t0")?.unwrap_or(0.0);
    let (dt, steps) = time_grid(rf, t0);
    let mut sections = tree_sections(&layout, fields, older);
    sections.push(Section::f64("fluid.u", 1, u));
    sections.push(Section::f64("fluid.q", 1, q));
    sections.push(Section::f64("controller/tracking", 1, tracked));
    if let Some(x) = num("excision_radius")? {
        sections.push(Section::f64("controller/excision", 1, vec![x]));
    }
    if let Some(v) = out.attr("horizon_centres") {
        let c: Vec<f64> = v.split(';').flat_map(|p| p.split_whitespace()).map(|w| w.parse::<f64>()).collect::<std::result::Result<_, _>>().map_err(|_| Error::Corrupt(format!("attribute horizon_centres = {v} is not numbers")))?;
        sections.push(Section::f64("controller/horizon_centres", 1, c));
    }
    sections.extend(fluid_observers(rf, &next, &horizon_r, tracers)?);
    sections.push(Section::bytes("output", 1, output));
    Ok(Checkpoint { header: header("fluid_tree", step, steps, t0, dt, t), sections })
}

/// Simulation's version 3 (simulation.rs of 0.9): an f64 header, the configuration text, the meta numbers, the
/// observers' states and the evolved data.
fn simulation_v3(bytes: &[u8]) -> Result<Legacy> {
    let corrupt = |m: &str| Error::Corrupt(format!("simulation checkpoint: {m}"));
    let f = |i: usize| -> Result<f64> { bytes.get(8 * i..8 * i + 8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).ok_or_else(|| corrupt("truncated")) };
    let count = |x: f64| -> Result<usize> { if x >= 0.0 && x.fract() == 0.0 && x < 1e15 { Ok(x as usize) } else { Err(corrupt("a count is not a whole number")) } };
    let (steps, next_step, ncfg, nmeta, nobs) = (count(f(1)?)?, count(f(2)?)?, count(f(3)?)?, count(f(4)?)?, count(f(5)?)?);
    let mut obs_len = Vec::with_capacity(nobs.min(1 << 16));
    for i in 0..nobs {
        obs_len.push(count(f(6 + i)?)?);
    }
    let ndata = count(f(6 + nobs)?)?;
    let head = 8 * (7 + nobs);
    let cfg = bytes.get(head..head + ncfg).ok_or_else(|| corrupt("truncated"))?;
    let config = String::from_utf8(cfg.to_vec()).map_err(|_| corrupt("the configuration is not UTF-8"))?;
    let rest = &bytes[head + ncfg..];
    let total = nmeta + obs_len.iter().sum::<usize>() + ndata;
    if rest.len() != 8 * total {
        return Err(corrupt(&format!("{} bytes of values, {} expected", rest.len(), 8 * total)));
    }
    let v: Vec<f64> = rest.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect();
    let mut sections = vec![Section::f64("simulation.meta", 1, v[..nmeta].to_vec())];
    let mut at = nmeta;
    for (i, l) in obs_len.into_iter().enumerate() {
        sections.push(Section::f64(format!("observer/{i}/simulation"), 1, v[at..at + l].to_vec()));
        at += l;
    }
    sections.insert(0, Section::f64("grid.data", 1, v[at..].to_vec()));
    let mut h = toml::Table::new();
    h.insert("checkpoint_format".into(), toml::Value::Integer(1));
    h.insert("system".into(), toml::Value::String("single_grid".into()));
    let mut c = toml::Table::new();
    c.insert("step".into(), toml::Value::Integer(next_step as i64));
    c.insert("steps".into(), toml::Value::Integer(steps as i64));
    h.insert("clock".into(), toml::Value::Table(c));
    let mut legacy = toml::Table::new();
    legacy.insert("format".into(), toml::Value::String(Format::SimulationV3.name().into()));
    h.insert("legacy".into(), toml::Value::Table(legacy));
    let mut id = toml::Table::new();
    id.insert("version".into(), toml::Value::Integer(1));
    id.insert("text".into(), toml::Value::String(config.clone()));
    h.insert("identity".into(), toml::Value::Table(id));
    Ok(Legacy { format: Format::SimulationV3, identity_v1: config, checkpoint: Checkpoint { header: h, sections } })
}

#[cfg(test)]
mod tests;
