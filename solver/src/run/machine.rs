//! `[device] machine`: numbers of the cards, connections and computers of a run, given instead of measured. They decide how
//! boxes are cut and shared (the GPU crate's planner), never a result, and are no part of a run's identity.
//!
//! In the run file any of them can be set, the others are measured:
//! ```toml
//! [[device.machine.card]]     # the cards in their order, first those of the computer with the run
//! computer = 0                # 1: of the other computer
//! name = "NVIDIA GeForce RTX 4090"
//! free_memory_gb = 20.0       # what the run may take
//! launch_us = 83.0            # for every launch of a stage, beyond the time of its points
//! point_ns = 13.7             # per point and stage
//! halo_point_ns = 2.2         # per point of a border packed and unpacked
//! band_point_ns = 20.6        # per point of a box's outer band filled from its parent
//! outer_point_ns = 25.8       # at the outer boundary: more per point and stage of the groups of 32 threads that hold a boundary point
//! [[device.machine.link]]
//! between = [0, 1]            # two cards; or "cards": any two of one computer; or "computers"
//! delay_us = 40.0
//! gb_per_s = 15.0             # each way
//! [[device.machine.computer]]
//! free_memory_gb = 24.0       # of the processor
//! cores = 8                   # reported only, as is
//! threads = 16
//! [device.machine]
//! fields = 22                 # per point, for which the times were measured (22: vacuum); scaled for a run with others
//! ```
//! `machine = "FILE"` reads the same tables from a file (`[[card]]`, …), such as `roemer check --measure FILE` writes.

use crate::run::runfile::check_keys;
use crate::spacetime::z4c::Z4C_FIELDS;
use std::fmt::Write;

/// The numbers of a computer, a card and a link, as their keys; the values below are in this order.
pub const COMPUTER: [&str; 3] = ["free_memory_gb", "cores", "threads"];
pub const CARD: [&str; 6] = ["free_memory_gb", "launch_us", "point_ns", "halo_point_ns", "band_point_ns", "outer_point_ns"];
pub const LINK: [&str; 2] = ["delay_us", "gb_per_s"];
/// These may be 0.
const MAY_BE_ZERO: [&str; 3] = ["launch_us", "delay_us", "outer_point_ns"];

pub type Values<const N: usize> = [Option<f64>; N];

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Card {
    /// 0: the computer with the run.
    pub computer: usize,
    pub name: Option<String>,
    pub values: Values<6>,
    /// If the speeds were measured: how far the timings scattered, the middle one over the smallest.
    pub scatter: Option<f64>,
}

/// Which cards a link joins.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Between {
    Two(usize, usize),
    /// Any two of one computer.
    Cards,
    /// Any two of different computers: one cable, which they share.
    Computers,
}

/// Some or all numbers of a machine.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Machine {
    pub computers: Vec<Values<3>>,
    pub cards: Vec<Card>,
    pub links: Vec<(Between, Values<2>)>,
    /// How far the timings of large copies scattered, as [`Card::scatter`].
    pub link_scatter: Vec<(Between, f64)>,
    /// Fields per point for which the cards' times were measured, if not [`Z4C_FIELDS`].
    pub fields: Option<usize>,
}

impl Machine {
    /// From its tables; `section`: where they stand, for errors.
    pub fn parse(t: &toml::Table, section: &str) -> Result<Self, String> {
        check_keys(t, section, &["computer", "card", "link", "fields"])?;
        let tables = |key: &str| -> Result<Vec<&toml::Table>, String> {
            let Some(v) = t.get(key) else { return Ok(Vec::new()) };
            let all = v.as_array().and_then(|a| a.iter().map(|v| v.as_table()).collect::<Option<Vec<_>>>());
            all.ok_or_else(|| format!("[{section}] {key}: tables, [[{section}.{key}]]"))
        };
        let fields = |v: &toml::Value| v.as_integer().filter(|n| *n >= Z4C_FIELDS as i64).map(|n| n as usize).ok_or_else(|| format!("[{section}] fields: a whole number from {Z4C_FIELDS}"));
        let mut m = Self { fields: t.get("fields").map(fields).transpose()?, ..Self::default() };
        for t in tables("computer")? {
            check_keys(t, &format!("{section}.computer"), &COMPUTER)?;
            m.computers.push(values(t, &COMPUTER, section)?);
        }
        for t in tables("card")? {
            check_keys(t, &format!("{section}.card"), &[&["computer", "name", "scatter"][..], &CARD].concat())?;
            let computer = t.get("computer").map_or(Some(0), |v| v.as_integer().filter(|v| (0..=1).contains(v)));
            m.cards.push(Card {
                computer: computer.ok_or_else(|| format!("[{section}] card: computer = 0 (with the run) or 1 (the other one)"))? as usize,
                name: t.get("name").map(|v| v.as_str().map(str::to_string).ok_or_else(|| format!("[{section}] card: name is a text"))).transpose()?,
                values: values(t, &CARD, section)?,
                scatter: values(t, &["scatter"], section)?[0],
            });
        }
        for t in tables("link")? {
            check_keys(t, &format!("{section}.link"), &[&["between", "scatter"][..], &LINK].concat())?;
            let two = |a: &Vec<toml::Value>| match a.iter().map(|v| v.as_integer().and_then(|v| usize::try_from(v).ok())).collect::<Vec<_>>()[..] {
                [Some(a), Some(b)] if a != b => Some(Between::Two(a, b)),
                _ => None,
            };
            let between = match t.get("between") {
                Some(toml::Value::String(s)) if s == "cards" => Some(Between::Cards),
                Some(toml::Value::String(s)) if s == "computers" => Some(Between::Computers),
                Some(toml::Value::Array(a)) => two(a),
                _ => None,
            };
            let between = between.ok_or_else(|| format!("[{section}] link: between = \"cards\", \"computers\" or two different card numbers such as [0, 1]"))?;
            m.links.push((between, values(t, &LINK, section)?));
            m.link_scatter.extend(values(t, &["scatter"], section)?[0].map(|v| (between, v)));
        }
        Ok(m)
    }

    /// From a file's text; `name`: the file, for errors.
    pub fn from_text(text: &str, name: &str) -> Result<Self, String> {
        text.parse::<toml::Table>().map_err(|e| format!("{name}: {e}")).and_then(|t| Self::parse(&t, "machine").map_err(|e| format!("{name}: {e}")))
    }

    /// As [`Machine::from_text`] reads it, with every bit of the values.
    pub fn to_text(&self) -> String {
        let mut s = self.fields.map_or(String::new(), |n| format!("fields = {n}\n\n"));
        let numbers = |s: &mut String, keys: &[&str], v: &[Option<f64>]| {
            for (k, v) in keys.iter().zip(v) {
                _ = v.map(|v| writeln!(s, "{k} = {v:?}"));
            }
            s.push('\n');
        };
        for c in &self.computers {
            s += "[[computer]]\n";
            numbers(&mut s, &COMPUTER, c);
        }
        for c in &self.cards {
            _ = writeln!(s, "[[card]]\ncomputer = {}", c.computer);
            _ = c.name.as_ref().map(|n| writeln!(s, "name = {}", toml::Value::String(n.clone())));
            _ = c.scatter.map(|v| writeln!(s, "scatter = {v:?}"));
            numbers(&mut s, &CARD, &c.values);
        }
        for (between, v) in &self.links {
            let scatter = self.link_scatter.iter().find(|x| x.0 == *between);
            let between = match between {
                Between::Two(a, b) => format!("[{a}, {b}]"),
                Between::Cards => "\"cards\"".into(),
                Between::Computers => "\"computers\"".into(),
            };
            _ = writeln!(s, "[[link]]\nbetween = {between}");
            _ = scatter.map(|v| writeln!(s, "scatter = {:?}", v.1));
            numbers(&mut s, &LINK, v);
        }
        s
    }
}

fn values<const N: usize>(t: &toml::Table, keys: &[&str; N], section: &str) -> Result<Values<N>, String> {
    let mut all = [None; N];
    for (v, key) in all.iter_mut().zip(keys) {
        *v = t.get(*key).map(|x| {
            let x = x.as_float().or(x.as_integer().map(|i| i as f64)).filter(|x| x.is_finite() && (*x > 0.0 || *x == 0.0 && MAY_BE_ZERO.contains(key)));
            x.ok_or_else(|| format!("[{section}] {key}: a positive number"))
        }).transpose()?;
    }
    Ok(all)
}

/// `[device] machine`: the numbers themselves, or the file that has them.
#[derive(Clone, Debug, PartialEq)]
pub enum Given {
    Here(Machine),
    File(String),
}

impl Given {
    pub fn parse(v: &toml::Value) -> Result<Self, String> {
        match v {
            toml::Value::String(file) => Ok(Self::File(file.clone())),
            toml::Value::Table(t) => Machine::parse(t, "device.machine").map(Self::Here),
            _ => Err("[device] machine: the name of a file, or the tables [[device.machine.card]], [[device.machine.link]] and [[device.machine.computer]]".into()),
        }
    }

    /// The numbers, and where they come from in words. A file's name is relative to where roemer runs.
    pub fn read(&self) -> Result<(String, Machine), String> {
        match self {
            Self::Here(m) => Ok(("from the run file".into(), m.clone())),
            Self::File(f) => {
                let text = std::fs::read_to_string(f).map_err(|e| format!("[device] machine = \"{f}\": {e}"))?;
                Ok((format!("from {f}"), Machine::from_text(&text, f)?))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_set_is_read_as_it_was_written() {
        let m = Machine {
            computers: vec![[Some(20.1), Some(8.0), None], [None, None, Some(16.0)]],
            cards: vec![Card { computer: 0, name: Some("A \"card\"".into()), values: [Some(0.1 + 0.2), Some(0.0), Some(1.0 / 3.0), None, Some(20.6), Some(0.0)], scatter: Some(1.0 + 1.0 / 3.0) }, Card { computer: 1, ..Card::default() }],
            links: vec![(Between::Two(0, 1), [Some(1.5e-3), Some(15.0)]), (Between::Cards, [None, Some(3.0)]), (Between::Computers, [Some(120.0), None])],
            link_scatter: vec![(Between::Cards, 1.1)],
            fields: Some(44),
        };
        assert_eq!(Machine::from_text(&m.to_text(), "a file").unwrap(), m);
    }

    #[test]
    fn what_makes_no_sense_is_refused() {
        for (text, says) in [
            ("[[card]]\npoint_ns = -1", "point_ns: a positive number"),
            ("[[card]]\npoint_ns = 0", "point_ns: a positive number"),
            ("[[card]]\nspeed = 2", "unknown key 'speed'"),
            ("[[card]]\ncomputer = 2", "computer = 0"),
            ("fields = 3", "fields: a whole number from 22"),
            ("[[link]]\ndelay_us = 1", "between"),
            ("[[link]]\nbetween = [1, 1]", "between"),
            ("card = 3", "[[machine.card]]"),
            ("[[computer]]\nfree_memory_gb = nan", "a positive number"),
        ] {
            let e = Machine::from_text(text, "x.toml").unwrap_err();
            assert!(e.starts_with("x.toml: ") && e.contains(says), "{text}: {e}");
        }
        assert!(Given::parse(&toml::Value::Integer(3)).is_err());
        assert!(Given::File("/no/such/file".into()).read().unwrap_err().contains("/no/such/file"));
    }
}
