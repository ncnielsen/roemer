//! The keys of run files as data. A key is declared once, as a row ([`KeySpec`]): its name, type, unit, default, what values it may
//! have, when it counts, and a line of documentation. The rows of the program's own tables are in [`super::table`], those of a piece
//! with a build function beside it (as an extension's), and a [`Registry`] holds them all. From the rows come
//!
//! - the reader: [`File`] checks a whole file against a registry, and [`Keys`] hands out a table's values with their defaults;
//! - the refusals: unknown keys, wrong types, values out of range, keys that are missing, contradict others or have no effect;
//! - the guide's list of keys ([`reference`]).
//!
//! - the full file, with every default written out ([`File::full_text`]).
//!
//! What takes several values together (two bodies in one place, a box that must fit another) is checked where the values are used.

use super::{suggestion, KeyType, Registry};
use crate::run::checkpoint::identity::{value, Identity};
use std::path::Path;
use std::sync::OnceLock;
use toml::{Table, Value};

/// A version of the program whose defaults a file can take (`defaults = "0.17"`): the first two numbers.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Version(pub u32, pub u32);

impl Version {
    /// The first whose defaults this format knows.
    pub const OLDEST: Version = Version(0, 16);
    /// The last in which a default changed or a key came, up to this program's own version.
    pub const NEWEST: Version = Version(0, 18);

    /// Of `"0.17"` or `"0.17.1"`.
    pub(crate) fn parse(s: &str) -> Option<Self> {
        let n: Vec<u32> = s.split('.').map(|n| n.parse().ok()).collect::<Option<_>>()?;
        matches!(n.len(), 2 | 3).then(|| Self(n[0], n[1]))
    }
}

impl std::fmt::Display for Version {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}.{}", self.0, self.1)
    }
}

/// A repaired fault that changes numbers without a change in any key.
pub(crate) struct Repair {
    /// The version that repaired it.
    pub since: Version,
    /// The runs that it concerns.
    pub when: When,
    /// One sentence.
    pub say: &'static str,
}

/// Every repaired fault since [`Version::OLDEST`] that changes numbers.
pub(crate) const REPAIRS: &[Repair] = &[];

/// What a key is when the file does not give it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum Preset {
    /// Nothing: what the key is for is not done.
    Nothing,
    /// The file must give it.
    Required,
    Number(f64),
    Whole(usize),
    Flag(bool),
    Word(&'static str),
    /// [0, 0, 0].
    Zeros,
    /// It follows from other keys or the data, as these words say.
    Computed(&'static str),
}

/// The numbers a key may have.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Range {
    lo: f64,
    /// `lo` itself is not allowed.
    above: bool,
    hi: f64,
    /// `hi` itself is not allowed.
    below: bool,
    /// 0 is allowed too, below `lo`.
    or_zero: bool,
    /// 4k + 1 only (the points of a box that is refined or a refinement).
    four_k: bool,
    /// `inf` is allowed: no limit.
    endless: bool,
}

const ANY: Range = Range { lo: f64::NEG_INFINITY, above: false, hi: f64::INFINITY, below: false, or_zero: false, four_k: false, endless: false };

impl Range {
    fn holds(&self, v: f64) -> bool {
        let low = if self.above { v > self.lo } else { v >= self.lo };
        let high = if self.below { v < self.hi } else { v <= self.hi };
        (low && high && (!self.four_k || v.rem_euclid(4.0) == 1.0)) || (self.or_zero && v == 0.0)
    }

    /// The range in words, to follow "a number".
    fn words(&self) -> String {
        let low = self.lo.is_finite().then(|| format!("{} {}", if self.above { ">" } else { "≥" }, self.lo));
        let high = self.hi.is_finite().then(|| format!("{} {}", if self.below { "<" } else { "≤" }, self.hi));
        let mut s = match (low, high) {
            (Some(_), Some(_)) if !self.above && !self.below => format!(" from {} to {}", self.lo, self.hi),
            (Some(l), Some(h)) => format!(" {l} and {h}"),
            (Some(l), None) => format!(" {l}"),
            (None, Some(h)) => format!(" {h}"),
            (None, None) => String::new(),
        };
        if self.four_k {
            s += " of the form 4k + 1";
        }
        if self.or_zero {
            s += ", or 0";
        }
        if self.endless {
            s += ", or inf";
        }
        s
    }
}

/// A condition on the rest of the file. A path names a key from the top (`"grid.levels"`), or, with a point in front, in the key's own
/// table (`".plane"`); a key that is not given counts with its default.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) enum When {
    /// `system` is one of these words.
    System(&'static [&'static str]),
    /// The key is one of these words.
    Is(&'static str, &'static [&'static str]),
    Not(&'static str, &'static [&'static str]),
    /// The key is true.
    On(&'static str),
    Off(&'static str),
    NotZero(&'static str),
    Above(&'static str, f64),
    /// One of the keys is in the file.
    Given(&'static [&'static str]),
    Absent(&'static str),
    Any(&'static [When]),
    /// An observer of this kind is in the file.
    Observed(&'static str),
    /// A fluid evolved on the boxes of a tree.
    FluidOnBoxes,
    /// The run is no star on one level about the origin.
    NotPointStar,
    /// Two punctures or more.
    SeveralHoles,
    /// The constraint of the punctures is solved spectrally: `solver` says so, or, without it, one or two of them move or spin.
    SpectralSolve,
    /// The tracers are placed in one of these ways.
    Placed(&'static [&'static str]),
    /// The lapse and shift at the start are the file's to choose, always or in the place of the data's.
    StartIsChosen,
}

/// A condition of a key and what is said when it does not hold.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Need {
    when: When,
    say: &'static str,
    /// The default written out is allowed although the condition does not hold.
    but_default: bool,
}

pub(crate) const fn need(when: When, say: &'static str) -> Need {
    Need { when, say, but_default: false }
}
/// [`need`], where the default may be written out all the same.
pub(crate) const fn need_beyond_default(when: When, say: &'static str) -> Need {
    Need { when, say, but_default: true }
}

/// One key of a table: its name, type and a line of documentation, and what else is known of it.
///
/// ```
/// use roemer_core::run::registry::{KeySpec, KeyType};
/// const KEYS: &[KeySpec] = &[
///     KeySpec::new("amplitude", KeyType::Number).required().doc("A"),
///     KeySpec::new("width", KeyType::Number).above(0.0).or(1.0).unit("L").doc("w"),
/// ];
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct KeySpec {
    pub name: &'static str,
    pub ty: KeyType,
    pub doc: &'static str,
    pub(crate) unit: &'static str,
    pub(crate) preset: Preset,
    /// Its defaults before: up to which version (not included), and what it was; the oldest first.
    pub(crate) before: &'static [(Version, Preset)],
    /// The files that `before` concerns.
    pub(crate) concerns: Option<When>,
    /// A key with a default that a file must give all the same in this case.
    pub(crate) must: Option<When>,
    /// A table whose keys count also when the file leaves the whole table out.
    pub(crate) always: bool,
    pub(crate) range: Range,
    /// The words a text may be, or a number may be instead of a number; empty: any text, only numbers.
    pub(crate) words: &'static [&'static str],
    /// Why the values are limited so, for the message.
    pub(crate) why: &'static str,
    /// The keys of a table, or of each table of a list.
    pub(crate) keys: &'static [KeySpec],
    /// The key exists only where another key of its table is one of these words.
    pub(crate) only: Option<(&'static str, &'static [&'static str])>,
    /// Without these the key contradicts the file.
    pub(crate) needs: &'static [Need],
    /// Without these the key would change nothing.
    pub(crate) idle: &'static [Need],
}

// (no number of a row is NaN)
impl Eq for KeySpec {}

impl KeySpec {
    /// A key without documentation, that may be left out and may have any value of its type.
    pub const fn new(name: &'static str, ty: KeyType) -> Self {
        Self { name, ty, doc: "", unit: "", preset: Preset::Nothing, before: &[], concerns: None, must: None, always: false, range: ANY, words: &[], why: "", keys: &[], only: None, needs: &[], idle: &[] }
    }
    /// With its line of documentation.
    pub const fn doc(mut self, doc: &'static str) -> Self {
        self.doc = doc;
        self
    }
    /// Its unit, such as `"L"`.
    pub const fn unit(mut self, unit: &'static str) -> Self {
        self.unit = unit;
        self
    }
    /// A file must give it.
    pub const fn required(mut self) -> Self {
        self.preset = Preset::Required;
        self
    }
    /// Its default, a number.
    pub const fn or(mut self, v: f64) -> Self {
        self.preset = Preset::Number(v);
        self
    }
    /// Its default, a whole number.
    pub const fn or_whole(mut self, v: usize) -> Self {
        self.preset = Preset::Whole(v);
        self
    }
    /// Its default, true or false.
    pub const fn or_flag(mut self, v: bool) -> Self {
        self.preset = Preset::Flag(v);
        self
    }
    /// Its default, a word.
    pub const fn or_word(mut self, v: &'static str) -> Self {
        self.preset = Preset::Word(v);
        self
    }
    /// Its default, [0, 0, 0].
    pub const fn or_zeros(mut self) -> Self {
        self.preset = Preset::Zeros;
        self
    }
    /// Its default follows from other values, as `how` says.
    pub const fn or_computed(mut self, how: &'static str) -> Self {
        self.preset = Preset::Computed(how);
        self
    }
    /// Larger than `lo`.
    pub const fn above(mut self, lo: f64) -> Self {
        self.range.lo = lo;
        self.range.above = true;
        self
    }
    /// `lo` or larger.
    pub const fn from(mut self, lo: f64) -> Self {
        self.range.lo = lo;
        self.range.above = false;
        self
    }
    /// Smaller than `hi`.
    pub const fn below(mut self, hi: f64) -> Self {
        self.range.hi = hi;
        self.range.below = true;
        self
    }
    /// `hi` or smaller.
    pub const fn to(mut self, hi: f64) -> Self {
        self.range.hi = hi;
        self.range.below = false;
        self
    }
    /// One of these words; for a number: a number or one of them.
    pub const fn words(mut self, words: &'static [&'static str]) -> Self {
        self.words = words;
        self
    }
    /// The keys of a [`KeyType::Table`], or of each table of [`KeyType::Tables`]: they are then checked with the others.
    pub const fn keys(mut self, keys: &'static [KeySpec]) -> Self {
        self.keys = keys;
        self
    }
    /// Its defaults in older versions: up to which version (not included), and what it was; the oldest first. `concerns`: the files in
    /// which the two differ.
    pub(crate) const fn before(mut self, before: &'static [(Version, Preset)], concerns: When) -> Self {
        self.before = before;
        self.concerns = Some(concerns);
        self
    }
    /// A file must give it when `when` holds.
    pub(crate) const fn must(mut self, when: When) -> Self {
        self.must = Some(when);
        self
    }
    /// A table whose keys count also when the file leaves it out.
    pub(crate) const fn always(mut self) -> Self {
        self.always = true;
        self
    }
    pub(crate) const fn or_zero(mut self) -> Self {
        self.range.or_zero = true;
        self
    }
    pub(crate) const fn four_k(mut self) -> Self {
        self.range.four_k = true;
        self
    }
    pub(crate) const fn endless(mut self) -> Self {
        self.range.endless = true;
        self
    }
    pub(crate) const fn why(mut self, why: &'static str) -> Self {
        self.why = why;
        self
    }
    pub(crate) const fn only(mut self, key: &'static str, words: &'static [&'static str]) -> Self {
        self.only = Some((key, words));
        self
    }
    pub(crate) const fn needs(mut self, needs: &'static [Need]) -> Self {
        self.needs = needs;
        self
    }
    pub(crate) const fn idle(mut self, idle: &'static [Need]) -> Self {
        self.idle = idle;
        self
    }

    /// The values it may have, in words.
    pub(crate) fn allowed(&self) -> String {
        let quoted = || {
            let all: Vec<String> = self.words.iter().map(|w| format!("\"{w}\"")).collect();
            match all.split_last() {
                Some((last, rest)) if !rest.is_empty() => format!("{} or {last}", rest.join(", ")),
                _ => all.concat(),
            }
        };
        let or_words = if self.words.is_empty() { String::new() } else { format!(", or {}", quoted()) };
        match self.ty {
            KeyType::Text if !self.words.is_empty() => quoted(),
            KeyType::Texts if !self.words.is_empty() => format!("a list of {}", quoted()),
            KeyType::Number | KeyType::Integer => {
                let what = if self.ty == KeyType::Integer { "a whole number" } else { "a number" };
                let range = if self.ty == KeyType::Integer && self.range.lo < 0.0 { Range { lo: 0.0, ..self.range } } else { self.range };
                format!("{what}{}{or_words}", range.words())
            }
            KeyType::Numbers => format!("a list of numbers{}", self.range.words()),
            ty => ty.describe().to_string(),
        }
    }

    /// Whether `v` may stand here; the error follows the key's name.
    pub(crate) fn check(&self, v: &Value) -> Result<(), String> {
        let word = v.as_str().filter(|_| !self.words.is_empty());
        let why = if self.why.is_empty() { String::new() } else { format!(" ({})", self.why) };
        if let Some(w) = word {
            if self.words.contains(&w) {
                return Ok(());
            }
            if self.ty.admits(v) {
                return Err(format!(" = \"{w}\": use {}{}{why}", self.allowed(), suggestion(w, self.words.iter().copied())));
            }
        }
        if !self.ty.admits(v) {
            return Err(format!(" must be {} (got {v})", self.allowed()));
        }
        if self.ty == KeyType::Any {
            // (nothing would check the keys of a table in it)
            fn key_in(v: &Value) -> Option<&str> {
                match v {
                    Value::Table(t) => Some(t.keys().next().map_or("", |k| k)),
                    Value::Array(a) => a.iter().find_map(key_in),
                    _ => None,
                }
            }
            return key_in(v).map_or(Ok(()), |k| Err(format!(": unknown key '{k}' (the value may be anything but a table)")));
        }
        let mut numbers = Vec::new();
        fn collect(v: &Value, out: &mut Vec<f64>) {
            match v {
                Value::Array(a) => a.iter().for_each(|v| collect(v, out)),
                v => out.extend(number(v)),
            }
        }
        collect(v, &mut numbers);
        if numbers.iter().any(|x| !x.is_finite() && !(self.range.endless && *x == f64::INFINITY)) {
            return Err(format!(" = {v}: use {}", if v.is_array() { "finite numbers" } else { "a finite number" }));
        }
        if !matches!(self.ty, KeyType::Vec3 | KeyType::Vec3s) && numbers.iter().any(|x| !self.range.holds(*x)) {
            return Err(format!(" = {v}: use {}{why}", self.allowed()));
        }
        if let (KeyType::Texts, Value::Array(a)) = (self.ty, v)
            && let Some(w) = a.iter().filter_map(|w| w.as_str()).find(|w| !self.words.is_empty() && !self.words.contains(w))
        {
            return Err(format!(": '{w}' is not known{} (use {})", suggestion(w, self.words.iter().copied()), self.allowed()));
        }
        Ok(())
    }

    /// Its default in the version `v`.
    pub(crate) fn preset_in(&self, v: Version) -> Preset {
        self.before.iter().find(|(until, _)| v < *until).map_or(self.preset, |(_, p)| *p)
    }

    /// The default in the version `v` as a value, where it is one.
    pub(crate) fn preset_value(&self, v: Version) -> Option<Value> {
        Some(match self.preset_in(v) {
            Preset::Number(v) => Value::Float(v),
            Preset::Whole(v) => Value::Integer(v as i64),
            Preset::Flag(v) => Value::Boolean(v),
            Preset::Word(v) => Value::String(v.into()),
            Preset::Zeros => Value::Array(vec![Value::Float(0.0); 3]),
            _ => return None,
        })
    }

    /// `v` as the program reads it: the numbers of a number's key as such, also when they are written without a point.
    fn normal(&self, v: &Value) -> Value {
        let float = |v: &Value| number(v).map_or(v.clone(), Value::Float);
        let list = |v: &Value| v.as_array().map_or(v.clone(), |a| Value::Array(a.iter().map(float).collect()));
        match self.ty {
            KeyType::Number => float(v),
            KeyType::Numbers | KeyType::Vec3 => list(v),
            KeyType::Vec3s => v.as_array().map_or(v.clone(), |a| Value::Array(a.iter().map(list).collect())),
            _ => v.clone(),
        }
    }

    /// Whether `v` is the default written out.
    fn is_preset(&self, v: &Value, version: Version) -> bool {
        let numbers = |v: &Value| v.as_array().map(|a| a.iter().map(number).collect::<Vec<_>>());
        self.preset_value(version).is_some_and(|p| p == *v || (number(&p).is_some() && number(&p) == number(v)) || (p.is_array() && numbers(&p) == numbers(v)))
    }
}

fn number(v: &Value) -> Option<f64> {
    v.as_float().or(v.as_integer().map(|i| i as f64))
}

/// A condition in words, to follow "Only".
fn phrase(w: &When) -> String {
    let key = |path: &str| match path.strip_prefix('.') {
        Some(k) => format!("`{k}`"),
        None => match path.rsplit_once('.') {
            Some((table, k)) => format!("`[{table}] {k}`"),
            None => format!("`{path}`"),
        },
    };
    let list = |words: &[&str]| words.iter().map(|w| format!("`\"{w}\"`")).collect::<Vec<_>>().join(" or ");
    match w {
        When::System(words) => format!("with `system` = {}", list(words)),
        When::Is(p, words) => format!("with {} = {}", key(p), list(words)),
        When::Not(p, words) => format!("without {} = {}", key(p), list(words)),
        When::On(p) => format!("with {} = `true`", key(p)),
        When::Off(p) => format!("without {} = `true`", key(p)),
        When::NotZero(p) => format!("with {} other than 0", key(p)),
        When::Above(p, v) => format!("with {} above {v}", key(p)),
        When::Given(all) => format!("with {}", all.iter().map(|p| key(p)).collect::<Vec<_>>().join(" or ")),
        When::Absent(p) => format!("without {}", key(p)),
        When::Any(all) => all.iter().map(phrase).collect::<Vec<_>>().join(" or "),
        When::Observed(kind) => format!("with an `[[observe]]` of kind = `\"{kind}\"`"),
        When::FluidOnBoxes => "for a fluid on refined levels".into(),
        When::NotPointStar => "with refined levels, for a star".into(),
        When::SeveralHoles => "with two or more punctures".into(),
        When::SpectralSolve => "with the spectral solver".into(),
        When::Placed(ways) => format!("with {}", ways.iter().map(|w| format!("`{w}`")).collect::<Vec<_>>().join(" or ")),
        When::StartIsChosen => "for initial data whose lapse and shift are not fixed".into(),
    }
}

/// The tables in tables that the page has already.
pub(crate) type Seen = Vec<(String, &'static [KeySpec])>;

/// The rows of one table as a Markdown table, then those of the tables in it.
fn rows_reference(out: &mut String, seen: &mut Seen, title: &str, doc: &str, at: &str, rows: &'static [KeySpec]) {
    use std::fmt::Write;
    let _ = writeln!(out, "### {title}\n");
    if !doc.is_empty() {
        let mut c = doc.chars();
        let _ = writeln!(out, "{}{}.\n", c.next().map(|c| c.to_uppercase().to_string()).unwrap_or_default(), c.as_str());
    }
    if rows.is_empty() {
        let _ = writeln!(out, "No keys of its own.\n");
        return;
    }
    let _ = writeln!(out, "| Key | Value | Default | Unit | |\n|---|---|---|---|---|");
    for r in rows {
        let default = match r.preset {
            Preset::Nothing => "–".into(),
            Preset::Required => "required".into(),
            Preset::Computed(how) => how.into(),
            _ => r.preset_value(Version::NEWEST).map(|v| format!("`{}`", match r.preset {
                Preset::Zeros => "[0, 0, 0]".into(),
                Preset::Number(v) if v != 0.0 && v.abs() < 1e-3 => format!("{v:e}"),
                _ => v.to_string(),
            })).unwrap_or_default(),
        };
        let mut text = r.doc.to_string();
        if let Some((key, words)) = r.only {
            text += &format!(". Only {}", phrase(&When::Is(key, words)));
        }
        if let Some(w) = &r.must {
            text += &format!(". Required {}", phrase(w));
        }
        for (until, old) in r.before {
            let old = KeySpec { preset: *old, before: &[], ..*r };
            let was = match old.preset {
                Preset::Computed(how) => how.into(),
                _ => old.preset_value(Version::NEWEST).map(|v| format!("`{v}`")).unwrap_or("none".into()),
            };
            text += &format!(". With `defaults` before {until}: {was}");
        }
        let only: Vec<String> = r.needs.iter().chain(r.idle).map(|n| phrase(&n.when)).collect();
        if !only.is_empty() {
            text += &format!(". Only {}", only.join("; "));
        }
        let _ = writeln!(out, "| `{}` | {} | {default} | {} | {} |", r.name, r.allowed().replace('|', "\\|"), r.unit, text.replace('|', "\\|"));
    }
    out.push('\n');
    for r in rows.iter().filter(|r| !r.keys.is_empty()) {
        let below = format!("{at}.{}", r.name);
        let shown = if r.ty == KeyType::Tables { format!("`[[{below}]]`") } else { format!("`[{below}]`") };
        if seen.iter().any(|s| *s == (below.clone(), r.keys)) {
            let _ = writeln!(out, "{shown}: as above.\n");
        } else {
            seen.push((below.clone(), r.keys));
            rows_reference(out, seen, &shown, r.doc, &below, r.keys);
        }
    }
}

/// The keys of the first lines, in Markdown.
pub(crate) fn top_reference() -> String {
    let mut out = String::new();
    rows_reference(&mut out, &mut Vec::new(), "The first lines", "", "", TOP);
    out.replacen("### ", "## ", 1)
}

/// Every key of a registry's run files, in Markdown: the tables, then the kinds of initial data and of observers.
pub(crate) fn reference(reg: &Registry, seen: &mut Seen) -> String {
    let mut out = String::new();
    for e in reg.section_tables().into_iter().filter_map(|t| reg.section_entry(t)) {
        let title = if LISTS.contains(&e.table) { format!("`[[{}]]`", e.table) } else { format!("`[{}]`", e.table) };
        rows_reference(&mut out, seen, &title, e.doc, e.table, e.keys);
        if e.table == "initial_data" {
            for e in reg.initial_data_kinds().iter().filter_map(|k| reg.initial_data_entry(k)) {
                rows_reference(&mut out, seen, &format!("`[initial_data]` with `kind = \"{}\"`", e.kind), e.doc, "initial_data", e.keys);
            }
        }
        if e.table == "observe" {
            for e in reg.observer_kinds().iter().filter_map(|k| reg.observer_entry(k)) {
                rows_reference(&mut out, seen, &format!("`[[observe]]` with `kind = \"{}\"`", e.kind), e.doc, "observe", e.keys);
            }
        }
    }
    out
}

/// What a file says beside its tables that decides how they are read.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Reading<'a> {
    /// The version whose defaults hold.
    pub defaults: Version,
    /// Where the paths in the file count from.
    pub folder: &'a Path,
}

impl Default for Reading<'_> {
    fn default() -> Self {
        Self { defaults: Version::NEWEST, folder: Path::new("") }
    }
}

/// A table of a run file with its rows: checked by [`Self::read`], then asked for its values.
#[derive(Clone, Debug)]
pub(crate) struct Keys<'a> {
    t: &'a Table,
    /// Where the table stands (`"grid.chains"`; empty: the messages name only the key).
    at: String,
    /// Its number in a list of tables.
    number: Option<usize>,
    /// The kind, for the messages of a table whose keys depend on it.
    kind: &'a str,
    rows: [&'static [KeySpec]; 2],
    reading: Reading<'a>,
    /// Tables in this one that are read on their own.
    apart: Vec<&'a str>,
}

fn empty() -> &'static Table {
    static EMPTY: OnceLock<Table> = OnceLock::new();
    EMPTY.get_or_init(Table::new)
}

impl<'a> Keys<'a> {
    /// The table `t` at `at` (empty: the messages name the key alone), checked against `rows`: for a table that a reader has filled
    /// ([`Self::filled`]) or that comes from a program. Conditions on the rest of a file are not looked at.
    pub fn read(t: &'a Table, at: &str, rows: &'static [KeySpec]) -> Result<Self, String> {
        Self::read_with(t, at, [rows, &[]])
    }

    /// [`Self::read`] for a table with keys of two lists of rows.
    pub fn read_with(t: &'a Table, at: &str, rows: [&'static [KeySpec]; 2]) -> Result<Self, String> {
        let k = Self { t, at: at.into(), number: None, kind: "", rows, reading: Reading::default(), apart: Vec::new() };
        let mut found = Vec::new();
        k.problems(&mut found);
        k.missing(&mut found, &|r| r.needs.is_empty() && r.idle.is_empty());
        one_message(found).map_or(Ok(k), Err)
    }

    fn rows(&self) -> impl Iterator<Item = &'static KeySpec> + use<> {
        self.rows.into_iter().flatten()
    }

    /// The row's other key has one of the words it needs.
    fn has(&self, r: &KeySpec) -> bool {
        r.only.is_none_or(|(key, words)| {
            let given = self.t.get(key).and_then(|v| v.as_str());
            given.or(self.rows().find(|r| r.name == key).and_then(|r| if let Preset::Word(w) = r.preset_in(self.reading.defaults) { Some(w) } else { None })).is_some_and(|w| words.contains(&w))
        })
    }

    fn row(&self, key: &str) -> &'static KeySpec {
        let mut named = self.rows().filter(|r| r.name == key);
        let first = named.next().unwrap_or_else(|| panic!("no row for the key {key} of [{}]", self.at));
        std::iter::once(first).chain(named).find(|r| self.has(r)).unwrap_or(first)
    }

    /// The table's name in messages, with the space before what follows.
    fn head(&self) -> String {
        let kind = if self.kind.is_empty() { String::new() } else { format!("{}: ", self.kind) };
        match self.number {
            _ if self.at.is_empty() => kind,
            Some(n) => format!("[[{} {n}]] {kind}", self.at),
            None => format!("[{}] {kind}", self.at),
        }
    }

    /// What is wrong with its keys and their values, and with those of the tables in it.
    fn problems(&self, found: &mut Vec<String>) {
        // first the keys that decide which others the table has: a wrong word there would make the others look out of place
        let decides = |k: &str| self.rows().any(|r| r.only.is_some_and(|(key, _)| key == k));
        let (first, rest): (Vec<_>, Vec<_>) = self.t.iter().filter(|(k, _)| !self.apart.contains(&k.as_str())).partition(|(k, _)| decides(k));
        for (k, v) in &first {
            if let Some(Err(e)) = self.rows().find(|r| r.name == **k).map(|r| r.check(v)) {
                return found.push(format!("{}{k}{e}", self.head()));
            }
        }
        for (k, v) in rest {
            match self.rows().filter(|r| r.name == k).find(|r| self.has(r)) {
                Some(r) => found.extend(r.check(v).err().map(|e| format!("{}{k}{e}", self.head()))),
                None => found.extend(self.unknown(k)),
            }
        }
        self.below(false).iter().for_each(|b| b.problems(found));
    }

    /// The keys that are not there and must be, of those rows that `counts` takes; also in the tables in it.
    fn missing(&self, found: &mut Vec<String>, counts: &dyn Fn(&'static KeySpec) -> bool) {
        found.extend(self.rows().filter(|r| self.asks_for(r) && counts(r)).map(|r| self.missing_text(r)));
        self.below(false).iter().for_each(|b| b.missing(found, counts));
    }

    /// The key must be given and is not.
    fn asks_for(&self, r: &KeySpec) -> bool {
        r.preset_in(self.reading.defaults) == Preset::Required && self.has(r) && !self.t.contains_key(r.name)
    }

    fn missing_text(&self, r: &KeySpec) -> String {
        let doc = if r.doc.is_empty() { String::new() } else { format!(": {}", r.doc) };
        format!("{}{} is required{doc}", self.head(), r.name)
    }

    /// The message for a key that the table does not have; None when the key that decides is itself missing, which is said instead.
    fn unknown(&self, k: &str) -> Option<String> {
        if let Some((key, words)) = self.rows().find(|r| r.name == k).and_then(|r| r.only) {
            if self.rows().any(|r| r.name == key && self.asks_for(r)) {
                return None;
            }
            let words: Vec<String> = words.iter().map(|w| format!("\"{w}\"")).collect();
            return Some(format!("{}{k} belongs to {key} = {} only", self.head(), words.join(" or ")));
        }
        let names: Vec<&str> = self.rows().filter(|r| self.has(r)).map(|r| r.name).collect();
        let allowed = if names.is_empty() { "it has no keys".into() } else { format!("allowed: {}", names.join(", ")) };
        Some(format!("{}unknown key '{k}'{} ({allowed})", self.head(), suggestion(k, names.iter().copied())))
    }

    fn sub_at(&self, k: &str) -> String {
        if self.at.is_empty() { format!(".{k}") } else { format!("{}.{k}", self.at) }
    }

    /// The tables in this one whose keys are known; with `always` also those that count without being there.
    fn below(&self, always: bool) -> Vec<Keys<'a>> {
        let mut all = Vec::new();
        for row in self.rows().filter(|r| !r.keys.is_empty() && self.has(r)) {
            let one = |t, number| Keys { t, at: self.sub_at(row.name), number, kind: "", rows: [&[], row.keys], reading: self.reading, apart: Vec::new() };
            match self.t.get(row.name) {
                Some(Value::Table(t)) => all.push(one(t, None)),
                Some(Value::Array(a)) => all.extend(a.iter().enumerate().filter_map(|(i, v)| Some(one(v.as_table()?, Some(i + 1))))),
                None if always && row.always => all.push(one(empty(), None)),
                _ => {}
            }
        }
        all
    }

    /// The table as the program reads it: every default that is a value written out, numbers as numbers, paths from the working folder.
    /// `holds`: whether a key acts in this file.
    fn filled_if(&self, holds: &dyn Fn(&Keys<'a>, &KeySpec) -> bool) -> Table {
        let mut out = Table::new();
        for r in self.rows().filter(|r| self.has(r)) {
            let v = match self.t.get(r.name) {
                Some(Value::Table(_)) if !r.keys.is_empty() => Value::Table(self.sub(r.name).expect("a table").filled_if(holds)),
                Some(Value::Array(_)) if !r.keys.is_empty() => Value::Array(self.list(r.name).iter().map(|k| Value::Table(k.filled_if(holds))).collect()),
                Some(Value::String(s)) if r.ty == KeyType::File => Value::String(self.from_folder(s)),
                Some(v) => r.normal(v),
                None if !holds(self, r) => continue,
                None if r.always => Value::Table(self.sub_or_empty(r.name).filled_if(holds)),
                None => match r.preset_value(self.reading.defaults) {
                    Some(v) => v,
                    None => continue,
                },
            };
            out.insert(r.name.into(), v);
        }
        out
    }

    /// [`Self::filled_if`] for a table without conditions on the rest of the file.
    pub fn filled(&self) -> Table {
        self.filled_if(&|_, r| r.needs.is_empty() && r.idle.is_empty())
    }

    /// Whether the file gives the key.
    pub fn given(&self, key: &str) -> bool {
        self.t.contains_key(key)
    }
    pub fn table(&self) -> &'a Table {
        self.t
    }

    fn value(&self, key: &str) -> Option<&'a Value> {
        debug_assert!(self.rows().any(|r| r.name == key), "no row for the key {key} of [{}]", self.at);
        self.t.get(key)
    }

    fn preset(&self, key: &str) -> Preset {
        self.row(key).preset_in(self.reading.defaults)
    }

    fn no_default(&self, key: &str) -> ! {
        panic!("[{}] {key}: asked for without a value or a default", self.at)
    }

    pub fn opt_num(&self, key: &str) -> Option<f64> {
        self.value(key).and_then(number)
    }
    /// The number of a key whose default is `computed` where it is not one of its own.
    pub fn num_or(&self, key: &str, computed: impl FnOnce() -> f64) -> f64 {
        self.opt_num(key).unwrap_or_else(|| if let Preset::Number(v) = self.preset(key) { v } else { computed() })
    }
    pub fn num(&self, key: &str) -> f64 {
        self.opt_num(key).unwrap_or_else(|| match self.preset(key) {
            Preset::Number(v) => v,
            _ => self.no_default(key),
        })
    }
    pub fn opt_int(&self, key: &str) -> Option<usize> {
        self.value(key).and_then(|v| v.as_integer()).map(|i| i as usize)
    }
    pub fn int(&self, key: &str) -> usize {
        self.opt_int(key).unwrap_or_else(|| match self.preset(key) {
            Preset::Whole(v) => v,
            _ => self.no_default(key),
        })
    }
    pub fn opt_flag(&self, key: &str) -> Option<bool> {
        self.value(key).and_then(|v| v.as_bool())
    }
    pub fn flag(&self, key: &str) -> bool {
        self.opt_flag(key).unwrap_or_else(|| match self.preset(key) {
            Preset::Flag(v) => v,
            _ => self.no_default(key),
        })
    }
    pub fn opt_word(&self, key: &str) -> Option<&'a str> {
        self.value(key).and_then(|v| v.as_str())
    }
    /// Whether the constraint of `[initial_data]`'s punctures is solved spectrally: `solver` says so, or, without it, one or two of
    /// them move or spin.
    pub(crate) fn solved_spectrally(&self) -> bool {
        let holes = || self.value("puncture").and_then(|v| v.as_array()).map_or(&[][..], |v| v);
        let moves = |hole: &Value| ["momentum", "spin"].iter().any(|k| hole.get(k).and_then(|v| v.as_array()).is_some_and(|v| v.iter().any(|x| number(x) != Some(0.0))));
        self.opt_word("solver").map_or_else(|| holes().len() <= 2 && holes().iter().any(moves), |s| s == "spectral")
    }
    pub fn word(&self, key: &str) -> &'a str {
        self.opt_word(key).unwrap_or_else(|| match self.preset(key) {
            Preset::Word(v) => v,
            _ => self.no_default(key),
        })
    }
    /// The word of `key` as `parse` knows it (every word of the row must be known to it: checked by a test).
    pub fn choice<T>(&self, key: &str, parse: impl Fn(&str) -> Option<T>) -> T {
        let w = self.word(key);
        parse(w).unwrap_or_else(|| panic!("[{}] {key}: the word \"{w}\" of the table of keys is not known where it is used", self.at))
    }
    fn from_folder(&self, path: &str) -> String {
        self.reading.folder.join(path).display().to_string()
    }
    /// The path of a file that the run reads.
    pub fn opt_file(&self, key: &str) -> Option<String> {
        self.opt_word(key).map(|p| self.from_folder(p))
    }
    pub fn file(&self, key: &str) -> String {
        self.opt_file(key).unwrap_or_else(|| self.no_default(key))
    }
    pub fn opt_vec3(&self, key: &str) -> Option<[f64; 3]> {
        let a = self.value(key)?.as_array()?;
        Some(std::array::from_fn(|i| a.get(i).and_then(number).unwrap_or(f64::NAN)))
    }
    pub fn vec3(&self, key: &str) -> [f64; 3] {
        self.opt_vec3(key).unwrap_or_else(|| match self.preset(key) {
            Preset::Zeros => [0.0; 3],
            _ => self.no_default(key),
        })
    }
    pub fn numbers(&self, key: &str) -> Vec<f64> {
        self.value(key).and_then(|v| v.as_array()).map(|a| a.iter().filter_map(number).collect()).unwrap_or_default()
    }
    /// The words of a list; None when it is not given.
    pub fn words(&self, key: &str) -> Option<Vec<&'a str>> {
        self.value(key)?.as_array().map(|a| a.iter().filter_map(|w| w.as_str()).collect())
    }
    fn sub_of(&self, key: &str, t: &'a Table, number: Option<usize>) -> Keys<'a> {
        Keys { t, at: self.sub_at(key), number, kind: "", rows: [&[], self.row(key).keys], reading: self.reading, apart: Vec::new() }
    }
    /// The table `key` in this one; None when it is not given.
    pub fn sub(&self, key: &str) -> Option<Keys<'a>> {
        self.value(key)?.as_table().map(|t| self.sub_of(key, t, None))
    }
    /// The table `key` in this one, without a key when it is not given.
    pub fn sub_or_empty(&self, key: &str) -> Keys<'a> {
        self.sub(key).unwrap_or_else(|| self.sub_of(key, empty(), None))
    }
    /// The entries of the list of tables `key`; none when it is not given.
    pub fn list(&self, key: &str) -> Vec<Keys<'a>> {
        let all = self.value(key).and_then(|v| v.as_array()).into_iter().flatten().enumerate();
        all.filter_map(|(i, v)| Some(self.sub_of(key, v.as_table()?, Some(i + 1)))).collect()
    }
    /// The start of a message about this table.
    pub fn say(&self, text: impl std::fmt::Display) -> String {
        format!("{}{text}", self.head())
    }
}

/// Everything that is wrong as one message; None: nothing.
pub(crate) fn one_message(mut found: Vec<String>) -> Option<String> {
    let mut seen = std::collections::BTreeSet::new();
    found.retain(|m| seen.insert(m.clone()));
    match found.len() {
        0 | 1 => found.pop(),
        n => Some(format!("{n} errors:\n  {}", found.join("\n  "))),
    }
}

/// The lines before the first table.
pub(crate) const TOP: &[KeySpec] = &[
    KeySpec::new("format", KeyType::Integer).doc("how the file is written: 4").required(),
    KeySpec::new("defaults", KeyType::Text).doc("the version of the program whose defaults hold, such as \"0.18\"").required(),
    KeySpec::new("system", KeyType::Text)
        .doc("what is evolved")
        .required()
        .words(&["vacuum", "fluid", "complex_scalar", "proca", "cosmology", "scalar_gauss_bonnet"]),
];

/// The tables that every run file has.
const NEEDED: [&str; 3] = ["grid", "initial_data", "evolution"];
/// The tables of which a file has a list.
const LISTS: [&str; 2] = ["observe", "excision"];
/// The table with the extensions' tables.
pub(crate) const EXTENSION: &str = "extension";

/// The systems whose files have the table, if not all.
fn systems_with(table: &str) -> Option<&'static [&'static str]> {
    Some(match table {
        "fluid" | "neutrinos" => &["fluid"],
        "complex_scalar" => &["complex_scalar"],
        "scalar_gauss_bonnet" => &["scalar_gauss_bonnet"],
        _ => return None,
    })
}

/// A run file's tables, checked against a registry.
pub(crate) struct File<'a> {
    root: &'a Table,
    reg: &'a Registry,
    pub reading: Reading<'a>,
}

impl<'a> File<'a> {
    /// `root` with every table, key and value known to `reg`, none missing that is required, none that contradicts another, and none
    /// without effect. The error names everything that is wrong.
    pub fn read(root: &'a Table, folder: &'a Path, reg: &'a Registry) -> Result<Self, String> {
        let defaults = first_lines(root)?;
        let f = Self { root, reg, reading: Reading { defaults, folder } };
        let mut found = Vec::new();
        for (k, v) in root.iter().filter(|(k, _)| !TOP.iter().any(|r| r.name == *k)) {
            match (reg.section_entry(k), systems_with(k), v) {
                (_, Some(systems), _) if !systems.contains(&f.system()) => found.push(format!("[{k}] belongs to system = \"{}\", and this file has system = \"{}\"", systems.join("\" or \""), f.system())),
                (None, ..) if k == EXTENSION && v.is_table() => f.unknown_extensions(&mut found),
                (None, ..) if k == "excision" => found.push("[[excision]] belongs to system = \"scalar_gauss_bonnet\" and to [evolution] formulation = \"gh\"".into()),
                (None, ..) => found.push(reg.unknown_section(k)),
                (_, _, Value::Array(a)) if LISTS.contains(&k.as_str()) && a.iter().all(|o| o.is_table()) => {}
                _ if LISTS.contains(&k.as_str()) => found.push(format!("{k} must be [[{k}]] tables")),
                (_, _, Value::Table(_)) => {}
                _ => found.push(format!("[{k}] must be a table")),
            }
        }
        found.extend(NEEDED.iter().filter(|t| !root.contains_key(**t)).map(|t| format!("[{t}] is missing")));
        if found.is_empty() {
            f.kinds(&mut found);
        }
        if !found.is_empty() {
            return Err(one_message(found).expect("a message"));
        }
        let tables = f.tables(true);
        tables.iter().for_each(|t| t.problems(&mut found));
        // (what a wrong value makes of the rest of the file is not said: the conditions below read the values)
        if found.is_empty() {
            f.broken(|r| r.needs, &mut found);
            f.broken(|r| r.idle, &mut found);
        }
        f.each_table(|t| found.extend(t.rows().filter(|r| f.asks_for(t, r)).map(|r| t.missing_text(r))));
        one_message(found).map_or(Ok(f), Err)
    }

    /// The kinds of the initial data and observers, whether the system has them, and the observers' names.
    fn kinds(&self, found: &mut Vec<String>) {
        let id = self.section("initial_data");
        if let Some(kind) = id.t.get("kind").and_then(|k| k.as_str()) {
            match self.reg.initial_data_entry(kind) {
                None => found.push(self.reg.unknown_initial_data(kind)),
                Some(e) => {
                    let of = e.run_file_systems(id.given("star"));
                    if !of.contains(&self.system()) {
                        found.push(format!("[initial_data] kind = \"{kind}\"{} belongs to system = \"{}\", and this file has system = \"{}\"", if kind == "xcts" { if id.given("star") { " with a star" } else { " without a star" } } else { "" }, of.join("\" or \""), self.system()));
                    }
                }
            }
        }
        let observers = self.list("observe");
        let mut names: Vec<(&str, usize)> = Vec::new();
        for (i, o) in observers.iter().enumerate() {
            let kind = o.kind;
            if o.t.get("kind").is_some_and(|k| k.is_str()) && self.reg.observer_entry(kind).is_none() {
                found.push(format!("[[observe {}]] {}", i + 1, self.reg.unknown_observer(kind)));
                continue;
            }
            let given = o.t.get("name").and_then(|n| n.as_str());
            if given.is_none() && observers.iter().filter(|p| p.kind == kind).count() > 1 {
                found.push(o.say("name is required: there is more than one observer of this kind, and each writes a series of its own name"));
                continue;
            }
            if let Some(n) = given.filter(|n| n.is_empty() || !n.chars().all(|c| c.is_ascii_alphanumeric() || "_-.".contains(c))) {
                found.push(o.say(format!("name = \"{n}\": use letters, digits, '_', '-' and '.' (a series and its files get the name)")));
                continue;
            }
            let name = given.unwrap_or(kind);
            match names.iter().find(|(n, _)| *n == name) {
                Some((_, j)) => found.push(o.say(format!("the name \"{name}\" is that of [[observe {j}]] too: give one of them another name"))),
                None => names.push((name, i + 1)),
            }
        }
    }

    /// The tables of `[extension]` that no extension of the program has.
    fn unknown_extensions(&self, found: &mut Vec<String>) {
        let tables = self.reg.section_tables();
        for (name, v) in self.root[EXTENSION].as_table().into_iter().flatten() {
            let own = format!("{EXTENSION}.{name}");
            // (what stands in a table of the extension's name itself is checked with that table's keys)
            if !tables.iter().any(|t| *t == own) {
                let names: Vec<&str> = tables.iter().filter_map(|t| t.strip_prefix(&own)?.strip_prefix('.')).collect();
                let unknown = v.as_table().into_iter().flatten().filter(|(k, _)| !names.is_empty() && !names.contains(&k.as_str()));
                found.extend(unknown.map(|(k, _)| format!("[{own}] unknown key '{k}'{} (allowed: {})", suggestion(k, names.iter().copied()), names.join(", "))));
            }
            let has = self.reg.section_tables().iter().any(|t| *t == format!("{EXTENSION}.{name}") || t.starts_with(&format!("{EXTENSION}.{name}.")));
            if !v.is_table() {
                found.push(format!("[{EXTENSION}] {name} must be a table [{EXTENSION}.{name}]"));
            } else if !has {
                found.push(self.reg.no_extension(name, &format!("[{EXTENSION}.{name}]")));
            }
        }
    }

    /// The file has the table `name` (a path with points).
    pub fn has(&self, name: &str) -> bool {
        name.split('.').try_fold(self.root, |t, p| t.get(p)?.as_table()).is_some()
    }

    pub fn system(&self) -> &'a str {
        self.root.get("system").and_then(|s| s.as_str()).unwrap_or_default()
    }

    /// `[initial_data] kind`; empty when it is not given.
    pub fn kind(&self) -> &'a str {
        self.root.get("initial_data").and_then(|t| t.get("kind")).and_then(|k| k.as_str()).unwrap_or_default()
    }

    /// The table `name` (a path with points), without a key when it is not given.
    pub fn section(&self, name: &str) -> Keys<'a> {
        let t = name.split('.').try_fold(self.root, |t, p| t.get(p)?.as_table()).unwrap_or(empty());
        let rows = self.reg.section_entry(name).map_or(&[][..], |e| e.keys);
        let kind = if name == "initial_data" { self.kind() } else { "" };
        let of_kind = self.reg.initial_data_entry(kind).map_or(&[][..], |e| e.keys);
        // (a kind with a build function is named beside the key)
        let named = self.reg.initial_data_entry(kind).is_some_and(|e| e.build.is_some());
        let all = self.reg.section_tables();
        let apart = t.keys().map(String::as_str).filter(|k| all.iter().any(|a| a.strip_prefix(name).and_then(|r| r.strip_prefix('.')).is_some_and(|r| r == *k))).collect();
        Keys { t, at: name.into(), number: None, kind: if named { kind } else { "" }, rows: [rows, of_kind], reading: self.reading, apart }
    }

    /// The tables of a list, `[[observe]]` or `[[excision]]`.
    pub fn list(&self, name: &str) -> Vec<Keys<'a>> {
        let all = self.root.get(name).and_then(|v| v.as_array()).into_iter().flatten().enumerate();
        let common = self.reg.section_entry(name).map_or(&[][..], |e| e.keys);
        all.filter_map(|(i, v)| {
            let t = v.as_table()?;
            let kind = if name == "observe" { t.get("kind").and_then(|k| k.as_str()).unwrap_or_default() } else { "" };
            let own = self.reg.observer_entry(kind).map_or(&[][..], |e| e.keys);
            Some(Keys { t, at: name.into(), number: Some(i + 1), kind, rows: [common, own], reading: self.reading, apart: Vec::new() })
        })
        .collect()
    }

    /// Every table of the file, those in others not counted; with `always` also those whose keys count without being there.
    fn tables(&self, always: bool) -> Vec<Keys<'a>> {
        let counts = |name: &str| systems_with(name).is_none_or(|s| s.contains(&self.system())) && self.reg.section_entry(name).is_some_and(|e| !e.is_built());
        let names = self.reg.section_tables().into_iter().filter(|n| !LISTS.contains(n) && (self.has(n) || (always && counts(n))));
        names.map(|n| self.section(n)).chain(LISTS.iter().flat_map(|n| self.list(n))).collect()
    }

    /// Every table, also those in others and those whose keys count without being there.
    fn each_table(&self, mut f: impl FnMut(&Keys<'a>)) {
        let mut open = self.tables(true);
        open.reverse();
        while let Some(t) = open.pop() {
            f(&t);
            let below = t.below(true).into_iter().filter(|b| !b.t.is_empty() || self.acts(&t, t.row(b.at.rsplit('.').next().unwrap_or_default())));
            open.extend(below.collect::<Vec<_>>().into_iter().rev());
        }
    }

    /// The key would have an effect in this file.
    fn acts(&self, t: &Keys<'a>, r: &KeySpec) -> bool {
        r.needs.iter().chain(r.idle).all(|n| self.holds(&n.when, t))
    }

    /// The key must be given and is not.
    fn asks_for(&self, t: &Keys<'a>, r: &KeySpec) -> bool {
        (t.asks_for(r) || (r.must.is_some_and(|w| self.holds(&w, t)) && r.preset_value(self.reading.defaults).is_none() && t.has(r) && !t.given(r.name))) && self.acts(t, r)
    }

    /// The table filled with the defaults that act in this file ([`Keys::filled_if`]).
    pub fn filled(&self, t: &Keys<'a>) -> Table {
        t.filled_if(&|t, r| self.acts(t, r))
    }

    /// Every setting that acts, for the checkpoints: all tables but `[device]` and `[checkpoint]`, the observers apart; an input file is
    /// not named (its contents count, [`Self::inputs`]).
    pub fn identity(&self) -> Identity {
        let text = |t: &Keys<'a>| {
            let mut all = Vec::new();
            for r in t.rows().filter(|r| t.has(r) && self.acts(t, r) && r.keys.is_empty() && r.ty != KeyType::File) {
                let v = match (t.t.get(r.name), r.preset_in(self.reading.defaults)) {
                    (Some(v), _) => value(&r.normal(v)),
                    (None, _) if t.at == "observe" && r.name == "name" => format!("{:?}", t.kind),
                    (None, Preset::Computed(how)) => format!("the default ({how})"),
                    (None, _) => match r.preset_value(self.reading.defaults) {
                        Some(v) => value(&v),
                        None => continue,
                    },
                };
                all.push((r.name, v));
            }
            all
        };
        let mut id = Identity { settings: vec![("system".into(), format!("{:?}", self.system()))], ..Default::default() };
        self.each_table(|t| {
            if t.at == "observe" {
                id.observers.push(text(t).into_iter().map(|(k, v)| format!("{k} = {v}")).collect::<Vec<_>>().join(", "));
            } else if !t.at.starts_with("device") && t.at != "checkpoint" {
                id.settings.extend(text(t).into_iter().map(|(k, v)| (format!("{}{k}", t.head()), v)));
            }
        });
        id
    }

    /// The files the run reads, where they are named and where they are: not those of `[device]`.
    pub fn inputs(&self) -> Vec<(String, String)> {
        let mut all = Vec::new();
        self.each_table(|t| {
            if !t.at.starts_with("device") {
                all.extend(t.rows().filter(|r| r.ty == KeyType::File).filter_map(|r| Some((format!("{}{}", t.head(), r.name), t.opt_file(r.name)?))));
            }
        });
        all
    }

    /// A message for every key with a condition (of those that `which` takes from its row) that does not hold.
    fn broken(&self, which: fn(&KeySpec) -> &'static [Need], found: &mut Vec<String>) {
        let mut open = self.tables(false);
        open.reverse();
        while let Some(t) = open.pop() {
            for (k, v) in t.t.iter().filter(|(k, _)| !t.apart.contains(&k.as_str())) {
                let row = t.row(k);
                if let Some(n) = which(row).iter().find(|n| !(n.but_default && row.is_preset(v, self.reading.defaults)) && !self.holds(&n.when, &t)) {
                    found.push(if v.is_table() { t.sub_or_empty(k).say(n.say) } else { t.say(format!("{k} {}", n.say)) });
                }
            }
            open.extend(t.below(false).into_iter().rev());
        }
    }

    /// The value at `path`, or its default; `own`: the table a path with a point in front starts from.
    fn value(&self, path: &str, own: &Keys<'a>) -> Option<Value> {
        let (mut t, path) = match path.strip_prefix('.') {
            Some(p) => (own.clone(), p),
            None => {
                let (section, rest) = path.split_once('.')?;
                (self.section(section), rest)
            }
        };
        let mut parts = path.split('.').peekable();
        while let Some(p) = parts.next() {
            if parts.peek().is_some() {
                t = t.sub_or_empty(p);
                continue;
            }
            if let Some(v) = t.t.get(p) {
                return Some(v.clone());
            }
            return t.rows().filter(|r| r.name == p).find(|r| t.has(r)).and_then(|r| r.preset_value(self.reading.defaults));
        }
        None
    }

    fn given(&self, path: &str, own: &Keys<'a>) -> bool {
        if let Some(k) = path.strip_prefix('.') {
            return own.given(k);
        }
        let mut parts = path.split('.');
        let first = parts.next().and_then(|p| self.root.get(p));
        parts.try_fold(first, |v, p| v.map(|v| v.get(p))).flatten().is_some()
    }

    fn holds(&self, w: &When, own: &Keys<'a>) -> bool {
        let word = |path: &str| self.value(path, own);
        let is = |path: &str, words: &[&str]| word(path).is_some_and(|v| v.as_str().is_some_and(|v| words.contains(&v)));
        let on_boxes = || self.system() == "fluid" && (word("grid.levels").and_then(|v| v.as_integer()) > Some(1) || self.kind() == "stars" || self.given("fluid.magnetic", own) || is("fluid.eos.kind", &["tabulated"]));
        match w {
            When::System(words) => words.contains(&self.system()),
            When::Is(path, words) => is(path, words),
            When::Not(path, words) => !is(path, words),
            When::On(path) => word(path).and_then(|v| v.as_bool()) == Some(true),
            When::Off(path) => word(path).and_then(|v| v.as_bool()) != Some(true),
            // (a key without a number counts as one that is not 0)
            When::NotZero(path) => word(path).is_none_or(|v| number(&v) != Some(0.0)),
            When::Above(path, than) => word(path).and_then(|v| number(&v)).is_some_and(|v| v > *than),
            When::Given(paths) => paths.iter().any(|p| self.given(p, own)),
            When::Absent(path) => !self.given(path, own),
            When::Any(all) => all.iter().any(|w| self.holds(w, own)),
            When::Observed(kind) => self.list("observe").iter().any(|o| o.kind == *kind),
            When::FluidOnBoxes => on_boxes(),
            When::NotPointStar => self.system() != "fluid" || on_boxes(),
            When::SeveralHoles => self.section("initial_data").t.get("puncture").and_then(|p| p.as_array()).is_some_and(|p| p.len() >= 2),
            When::SpectralSolve => own.solved_spectrally(),
            When::Placed(ways) => ways.iter().any(|w| own.given(w)),
            When::StartIsChosen => self.reg.initial_data_entry(self.kind()).is_none_or(|e| e.start != super::Start::Own),
        }
    }

    /// The file with every default written out, as a run file: the same run. A default that follows from the data or other keys stands there
    /// as a comment.
    pub fn full_text(&self) -> String {
        let mut out = String::new();
        for r in TOP {
            out += &format!("{} = {}\n", r.name, self.root[r.name]);
        }
        for t in self.tables(true) {
            self.full_table(&t, &mut out);
        }
        out
    }

    fn full_table(&self, t: &Keys<'a>, out: &mut String) {
        let (mut lines, mut inside) = (Vec::new(), Vec::new());
        for r in t.rows().filter(|r| t.has(r)) {
            match t.t.get(r.name) {
                Some(v) if v.is_table() || (r.ty == KeyType::Tables && v.is_array()) => match r.keys.is_empty() {
                    true => lines.push(format!("{} = {v}", r.name)),
                    false if v.is_table() => inside.extend(t.sub(r.name)),
                    false => inside.extend(t.list(r.name)),
                },
                Some(v) => lines.push(format!("{} = {v}", r.name)),
                None if !self.acts(t, r) => {}
                None if r.always => inside.push(t.sub_or_empty(r.name)),
                None => match (r.preset_in(self.reading.defaults), r.preset_value(self.reading.defaults)) {
                    (Preset::Computed(how), _) => lines.push(format!("# {}: {how}", r.name)),
                    (_, Some(v)) => lines.push(format!("{} = {v}", r.name)),
                    _ => {}
                },
            }
        }
        if !lines.is_empty() || !t.t.is_empty() {
            *out += &match t.number {
                Some(_) => format!("\n[[{}]]\n", t.at),
                None => format!("\n[{}]\n", t.at),
            };
            lines.iter().for_each(|l| *out += &format!("{l}\n"));
        }
        inside.iter().for_each(|t| self.full_table(t, out));
    }

    /// Of `all`, the repairs that are newer than the file's `defaults` and concern it, one line each.
    pub(crate) fn repairs(&self, all: &[Repair]) -> Vec<String> {
        let own = self.section("evolution");
        let new = all.iter().filter(|r| r.since > self.reading.defaults && self.holds(&r.when, &own));
        new.map(|r| format!("repaired in {}, so that numbers differ from those of {}: {}", r.since, self.reading.defaults, r.say)).collect()
    }

    /// What has another default in a later version than the file's `defaults`, one line each: this file keeps the old one.
    pub fn later_defaults(&self) -> Vec<String> {
        let mut all = Vec::new();
        let shown = |r: &KeySpec, v: Version| match r.preset_in(v) {
            Preset::Computed(how) => how.to_string(),
            Preset::Nothing => "nothing".into(),
            Preset::Required => "that the key must be given".into(),
            _ => r.preset_value(v).map(|v| v.to_string()).unwrap_or_default(),
        };
        self.each_table(|t| {
            for r in t.rows().filter(|r| t.has(r) && !t.given(r.name) && self.acts(t, r)) {
                let (old, new) = (r.preset_in(self.reading.defaults), r.preset);
                if let (true, Some((since, _))) = (old != new && r.concerns.is_none_or(|w| self.holds(&w, t)), r.before.last()) {
                    all.push(format!("{}{}: since {since} the default is {}; this file keeps that of {} ({})", t.head(), r.name, shown(r, Version::NEWEST), self.reading.defaults, shown(r, self.reading.defaults)));
                }
            }
        });
        all
    }
}

/// The version of the defaults, from the lines before the first table, each checked.
fn first_lines(root: &Table) -> Result<Version, String> {
    let own: Table = root.iter().filter(|(k, _)| TOP.iter().any(|r| r.name == *k)).map(|(k, v)| (k.clone(), v.clone())).collect();
    Keys::read(&own, "", TOP)?;
    let given = own["defaults"].as_str().unwrap_or_default();
    match Version::parse(given) {
        None => Err(format!("defaults = \"{given}\": use a version of the program, such as \"{}\"", Version::NEWEST)),
        Some(v) if v < Version::OLDEST => Err(format!("defaults = \"{given}\": the oldest defaults of this format are those of {}", Version::OLDEST)),
        Some(v) if v > Version::NEWEST => Err(format!("defaults = \"{given}\": this program knows the defaults up to {}; use a later one, or name an older version", Version::NEWEST)),
        Some(v) => Ok(v),
    }
}
