//! What a system carries from one process to the next, each piece named once.
//!
//! A part of a system (`S`: a refinement tree, the fluid on it, a grid) lists its [`Saved`] pieces in the order of the
//! checkpoint. A piece is numbers of the state, reached where they lie ([`Saved::values`]), or a [`Saved::note`]: a
//! section with an encoding of its own (a layout, counters). Everything done with the whole state goes over that list:
//! [`save`], [`restore`] and [`first_non_finite`]. So numbers cannot be saved and then forgotten when they
//! are restored; a note can, since it is written and read by two functions, and [`lost`] finds it (the tests of every
//! system call it).
//!
//! Restoring has an order: what gives the state its shape (the layout of the boxes, which of them have an earlier
//! state) comes first and is the system's own; then [`restore`] fills the numbers; then follows what is computed from
//! them.

use crate::run::checkpoint::{Checkpoint, Payload, Section};
use std::borrow::Cow;

#[cfg(test)]
#[path = "state_tests.rs"]
mod tests;

/// Numbers that lie in a row in memory: plain, or a few per cell.
pub trait Flat {
    fn flat(&self) -> &[f64];
    fn flat_mut(&mut self) -> &mut [f64];
}

impl Flat for Vec<f64> {
    fn flat(&self) -> &[f64] {
        self
    }
    fn flat_mut(&mut self) -> &mut [f64] {
        self
    }
}

impl<const N: usize> Flat for Vec<[f64; N]> {
    fn flat(&self) -> &[f64] {
        self.as_flattened()
    }
    fn flat_mut(&mut self) -> &mut [f64] {
        self.as_flattened_mut()
    }
}

impl<const N: usize> Flat for [f64; N] {
    fn flat(&self) -> &[f64] {
        self
    }
    fn flat_mut(&mut self) -> &mut [f64] {
        self
    }
}

/// The pieces of a section: one per box (whose place says which), or one.
type Pieces<'a> = Vec<(Place, &'a [f64])>;
type PiecesMut<'a> = Vec<&'a mut [f64]>;

/// The box a piece lies in: level and number there; None for numbers of the whole system.
pub type Place = Option<(usize, usize)>;

enum What<S> {
    Values { get: Box<dyn for<'a> Fn(&'a S) -> Pieces<'a>>, get_mut: Box<dyn for<'a> Fn(&'a mut S) -> PiecesMut<'a>> },
    Note { write: Box<dyn Fn(&S) -> Option<Payload>>, read: Box<dyn Fn(&mut S, Option<&Payload>) -> Result<(), String>> },
}

/// A section of a checkpoint and where its contents lie in `S`.
pub struct Saved<S> {
    name: Cow<'static, str>,
    what: What<S>,
}

impl<S> Saved<S> {
    /// Numbers, in the pieces of `get`; `get_mut` gives the same pieces to be filled ([`values_of!`] writes both from one
    /// expression).
    pub fn values(name: impl Into<Cow<'static, str>>, get: impl for<'a> Fn(&'a S) -> Pieces<'a> + 'static, get_mut: impl for<'a> Fn(&'a mut S) -> PiecesMut<'a> + 'static) -> Self {
        Self { name: name.into(), what: What::Values { get: Box::new(get), get_mut: Box::new(get_mut) } }
    }

    /// A section with its own encoding: `write` gives None when there is nothing to say (no section), `read` gets None
    /// when a checkpoint has no such section.
    pub fn note(name: impl Into<Cow<'static, str>>, write: impl Fn(&S) -> Option<Payload> + 'static, read: impl Fn(&mut S, Option<&Payload>) -> Result<(), String> + 'static) -> Self {
        Self { name: name.into(), what: What::Note { write: Box::new(write), read: Box::new(read) } }
    }
}

/// The sections of `s`.
pub fn save<S>(s: &S, all: &[Saved<S>]) -> Vec<Section> {
    let mut out = Vec::new();
    for one in all {
        let payload = match &one.what {
            What::Values { get, .. } => {
                let pieces = get(s);
                let mut v = Vec::with_capacity(pieces.iter().map(|p| p.1.len()).sum());
                pieces.iter().for_each(|p| v.extend_from_slice(p.1));
                Some(Payload::F64(v))
            }
            What::Note { write, .. } => write(s),
        };
        out.extend(payload.map(|payload| Section { name: one.name.to_string(), version: 1, optional: false, payload }));
    }
    out
}

/// Fill `s`, which already has the shape of the checkpoint, from its sections. An error if one is missing or has another
/// size.
pub fn restore<S>(s: &mut S, all: &[Saved<S>], ck: &Checkpoint) -> Result<(), String> {
    for one in all {
        let section = ck.section(&one.name);
        match &one.what {
            What::Values { get_mut, .. } => {
                let v = section.and_then(|s| s.as_f64()).ok_or_else(|| format!("checkpoint: no section {}", one.name))?;
                let mut pieces = get_mut(s);
                let len: usize = pieces.iter().map(|p| p.len()).sum();
                if len != v.len() {
                    return Err(format!("checkpoint: {}: {} values where this run has {len}: grid or box sizes differ", one.name, v.len()));
                }
                let mut at = 0;
                for p in &mut pieces {
                    p.copy_from_slice(&v[at..at + p.len()]);
                    at += p.len();
                }
            }
            What::Note { read, .. } => read(s, section.map(|s| &s.payload))?,
        }
    }
    Ok(())
}

/// The first section with a number that is not finite, and the box.
pub fn first_non_finite<S>(s: &S, all: &[Saved<S>]) -> Option<(String, Place)> {
    all.iter().find_map(|one| match &one.what {
        What::Values { get, .. } => get(s).iter().find(|p| p.1.iter().any(|v| !v.is_finite())).map(|p| (one.name.to_string(), p.0)),
        What::Note { .. } => None,
    })
}

/// [`first_non_finite`] in words: `fluid.q of box (1, 0)`.
pub fn non_finite<S>(s: &S, all: &[Saved<S>]) -> Option<String> {
    first_non_finite(s, all).map(|(name, place)| match place {
        Some((l, i)) => format!("{name} of box ({l}, {i})"),
        None => name,
    })
}

/// Numbers from one expression for reading and for filling: `|t| boxes levels => n.grid raw` for the grid of every box,
/// `|t| grid raw` for one grid, `|t| fluid.u flat` for an array.
macro_rules! values_of {
    ($name:expr, $s:ty, |$t:ident| boxes $($levels:ident).+ => $f:ident . $grid:ident raw) => {
        $crate::run::state::Saved::values(
            $name,
            |$t: &$s| $crate::run::state::boxes(&$t.$($levels).+).map(|(at, $f)| (at, $f.$grid.raw())).collect(),
            |$t: &mut $s| $t.$($levels).+.iter_mut().flatten().map(|$f| $f.$grid.raw_mut()).collect(),
        )
    };
    ($name:expr, $s:ty, |$t:ident| $($grid:ident).+ raw) => {
        $crate::run::state::Saved::values($name, |$t: &$s| vec![(None, $t.$($grid).+.raw())], |$t: &mut $s| vec![$t.$($grid).+.raw_mut()])
    };
    ($name:expr, $s:ty, |$t:ident| $($field:ident).+ flat) => {
        $crate::run::state::Saved::values(
            $name,
            |$t: &$s| vec![(None, $crate::run::state::Flat::flat(&$t.$($field).+))],
            |$t: &mut $s| vec![$crate::run::state::Flat::flat_mut(&mut $t.$($field).+)],
        )
    };
}
pub(crate) use values_of;

/// Every box with its place, level by level.
pub fn boxes<T>(levels: &[Vec<T>]) -> impl Iterator<Item = (Place, &T)> {
    levels.iter().enumerate().flat_map(|(l, lv)| lv.iter().enumerate().map(move |(i, b)| (Some((l, i)), b)))
}

/// The sections that a restore loses. `saved` is what a system wrote; `again` restores a checkpoint of these sections
/// into a system that never had that state, and saves it again. Every number is given a value of its own first, so
/// that a section that is not taken over shows itself. Bytes, and the numbers named in `encoded`, have an encoding of
/// their own and stay as they are: they must already differ from `fresh`, what the other system writes before it
/// restores anything, or they are reported too, as the test could not tell whether they were lost.
#[cfg(any(test, feature = "internals"))]
pub fn lost(saved: &[Section], fresh: &[Section], encoded: &[&str], again: impl FnOnce(&[Section]) -> Vec<Section>) -> Vec<String> {
    let mut given = saved.to_vec();
    let mut x = 0.0;
    for s in &mut given {
        if let Payload::F64(v) = &mut s.payload
            && !encoded.contains(&s.name.as_str())
        {
            for v in v {
                x += 1.0;
                // (near 1, so that nothing computed from it overflows)
                *v = 1.0 + x * 1e-9;
            }
        }
    }
    let of = |all: &[Section], name: &str| all.iter().find(|s| s.name == name).map(|s| s.payload.clone());
    let got = again(&given);
    let mut out = Vec::new();
    for s in &given {
        if (matches!(s.payload, Payload::Bytes(_)) || encoded.contains(&s.name.as_str())) && of(fresh, &s.name).as_ref() == Some(&s.payload) {
            out.push(format!("{}: the same in a fresh system: change it before saving", s.name));
        }
        if of(&got, &s.name).as_ref() != Some(&s.payload) {
            out.push(format!("{}: saved, not restored", s.name));
        }
    }
    out.extend(got.iter().filter(|s| of(&given, &s.name).is_none()).map(|s| format!("{}: not in the checkpoint, but there after it", s.name)));
    out
}
