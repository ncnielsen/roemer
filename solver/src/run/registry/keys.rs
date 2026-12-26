//! The keys of run files as data. A key is declared once, as a row ([`KeySpec`]): its name, type, unit, default, what values it may
//! have, when it counts, and a line of documentation. The rows of the program's own tables are in [`super::table`], those of a piece
//! with a build function beside it (as an extension's), and a [`Registry`] holds them all. From the rows come
//!
//! - the reader: [`File`] checks a whole file against a registry, and [`Keys`] hands out a table's values with their defaults;
//! - the refusals: unknown keys, wrong types, values out of range, keys that are missing, contradict others or have no effect;
//! - the guide's list of keys ([`reference`]).
//!
//! What takes several values together (two bodies in one place, a box that must fit another) is checked where the values are used.

use super::{suggestion, KeyType, Registry};
use crate::run::runfile::{upgrade, RunFile};
use std::sync::OnceLock;
use toml::{Table, Value};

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
    /// A whole number, also when it is written `17.0` (for [`KeyType::Number`]).
    whole: bool,
    /// `inf` is allowed: no limit.
    endless: bool,
}

const ANY: Range = Range { lo: f64::NEG_INFINITY, above: false, hi: f64::INFINITY, below: false, or_zero: false, four_k: false, whole: false, endless: false };

impl Range {
    fn holds(&self, v: f64) -> bool {
        let low = if self.above { v > self.lo } else { v >= self.lo };
        let high = if self.below { v < self.hi } else { v <= self.hi };
        (low && high && (!self.four_k || v.rem_euclid(4.0) == 1.0) && (!self.whole || v.fract() == 0.0)) || (self.or_zero && v == 0.0)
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
    /// The initial data have a fluid.
    Fluid,
    /// ... which is evolved on the boxes of a tree.
    FluidOnBoxes,
    /// The run is no star on one level about the origin.
    NotPointStar,
    NotCosmology,
    /// The observer looks for one horizon round two or more black holes.
    CommonHorizon,
    /// The tracers are placed in one of these ways.
    Placed(&'static [&'static str]),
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
/// use numerical_relativity::run::registry::{KeySpec, KeyType};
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
    /// (The one place of a default. Versions of defaults would be kept here.)
    pub(crate) preset: Preset,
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
        Self { name, ty, doc: "", unit: "", preset: Preset::Nothing, range: ANY, words: &[], why: "", keys: &[], only: None, needs: &[], idle: &[] }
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
    pub(crate) const fn or_zero(mut self) -> Self {
        self.range.or_zero = true;
        self
    }
    pub(crate) const fn four_k(mut self) -> Self {
        self.range.four_k = true;
        self
    }
    pub(crate) const fn whole(mut self) -> Self {
        self.range.whole = true;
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
            KeyType::TextOrFalse => format!("{} or false", quoted()),
            KeyType::TextOrTable if !self.words.is_empty() => format!("{}, or a table", quoted()),
            KeyType::Number | KeyType::Integer => {
                let what = if self.range.whole || self.ty == KeyType::Integer { "a whole number" } else { "a number" };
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
            return Ok(());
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

    /// The default as a value, where it is one.
    pub(crate) fn preset_value(&self) -> Option<Value> {
        Some(match self.preset {
            Preset::Number(v) => Value::Float(v),
            Preset::Whole(v) => Value::Integer(v as i64),
            Preset::Flag(v) => Value::Boolean(v),
            Preset::Word(v) => Value::String(v.into()),
            Preset::Zeros => Value::Array(vec![Value::Float(0.0); 3]),
            _ => return None,
        })
    }

    /// Whether `v` is the default written out.
    fn is_preset(&self, v: &Value) -> bool {
        let numbers = |v: &Value| v.as_array().map(|a| a.iter().map(number).collect::<Vec<_>>());
        self.preset_value().is_some_and(|p| p == *v || (number(&p).is_some() && number(&p) == number(v)) || (p.is_array() && numbers(&p) == numbers(v)))
    }
}

fn number(v: &Value) -> Option<f64> {
    v.as_float().or(v.as_integer().map(|i| i as f64))
}

/// A condition in words, to follow "Only".
fn phrase(w: &When) -> String {
    let key = |path: &str| match path.strip_prefix('.').or(path.strip_prefix("grid.adaptive.")).or(path.strip_prefix("evolution.damping.")) {
        Some(k) => format!("`{k}`"),
        None => match path.rsplit_once('.') {
            Some((table, k)) => format!("`[{table}] {k}`"),
            None => format!("`{path}`"),
        },
    };
    let list = |words: &[&str]| words.iter().map(|w| format!("`\"{w}\"`")).collect::<Vec<_>>().join(" or ");
    match w {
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
        When::Fluid => "with a fluid".into(),
        When::FluidOnBoxes => "for a fluid on refined levels".into(),
        When::NotPointStar => "with refined levels, for a star".into(),
        When::NotCosmology => "outside cosmological runs".into(),
        When::CommonHorizon => "for the common horizon of two or more black holes (without `puncture`)".into(),
        When::Placed(ways) => format!("for a placement {}", list(ways)),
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
            _ => r.preset_value().map(|v| format!("`{}`", match r.preset {
                Preset::Zeros => "[0, 0, 0]".into(),
                Preset::Number(v) if v != 0.0 && v.abs() < 1e-3 => format!("{v:e}"),
                _ => v.to_string(),
            })).unwrap_or_default(),
        };
        let mut text = r.doc.to_string();
        if let Some((key, words)) = r.only {
            text += &format!(". Only {}", phrase(&When::Is(key, words)));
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

/// Every key of a registry's run files, in Markdown: the tables, then the kinds of initial data and of observers.
pub(crate) fn reference(reg: &Registry, seen: &mut Seen) -> String {
    let mut out = String::new();
    for e in reg.section_tables().into_iter().filter_map(|t| reg.section_entry(t)) {
        let title = if e.table == "observe" { "`[[observe]]`".into() } else { format!("`[{}]`", e.table) };
        rows_reference(&mut out, seen, &title, e.doc, e.table, e.keys);
        if e.table == "initial_data" {
            for e in reg.initial_data_kinds().into_iter().filter_map(|k| reg.initial_data_entry(k)) {
                rows_reference(&mut out, seen, &format!("`[initial_data]` with `kind = \"{}\"`", e.kind), e.doc, "initial_data", e.keys);
            }
        }
        if e.table == "observe" {
            for e in reg.observer_kinds().into_iter().filter_map(|k| reg.observer_entry(k)) {
                rows_reference(&mut out, seen, &format!("`[[observe]]` with `kind = \"{}\"`", e.kind), e.doc, "observe", e.keys);
            }
        }
    }
    out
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
}

fn empty() -> &'static Table {
    static EMPTY: OnceLock<Table> = OnceLock::new();
    EMPTY.get_or_init(Table::new)
}

impl<'a> Keys<'a> {
    /// The table `t` at `at` (empty: the messages name the key alone), checked against `rows`.
    pub fn read(t: &'a Table, at: &str, rows: &'static [KeySpec]) -> Result<Self, String> {
        let k = Self::of(t, at, rows);
        k.check()?;
        Ok(k)
    }

    /// The table `t` at `at`, checked before.
    pub fn of(t: &'a Table, at: &str, rows: &'static [KeySpec]) -> Self {
        Self { t, at: at.into(), number: None, kind: "", rows: [&[], rows] }
    }

    /// An `[[observe]]` table of `kind`, named `sec` (`"observe 2"`) in messages.
    pub fn observer(t: &'a Table, sec: &str, kind: &'a str, rows: &'static [KeySpec]) -> Self {
        let (at, number) = sec.rsplit_once(' ').and_then(|(at, n)| Some((at, n.parse().ok()?))).map_or((sec, None), |(at, n)| (at, Some(n)));
        Self { t, at: at.into(), number, kind, rows: [super::table::OBSERVE, rows] }
    }

    fn rows(&self) -> impl Iterator<Item = &'static KeySpec> + use<> {
        self.rows.into_iter().flatten()
    }

    /// The row's other key has one of the words it needs.
    fn has(&self, r: &KeySpec) -> bool {
        r.only.is_none_or(|(key, words)| {
            let given = self.t.get(key).and_then(|v| v.as_str());
            given.or(self.rows().find(|r| r.name == key).and_then(|r| if let Preset::Word(w) = r.preset { Some(w) } else { None })).is_some_and(|w| words.contains(&w))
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

    /// Its keys, their values, the tables in it, and whether every key it must have is there.
    pub fn check(&self) -> Result<(), String> {
        // first the keys that decide which others the table has: a wrong word there would make the others look out of place
        let decides = |k: &str| self.rows().any(|r| r.only.is_some_and(|(key, _)| key == k));
        let (first, rest): (Vec<_>, Vec<_>) = self.t.iter().partition(|(k, _)| decides(k));
        for (k, v) in first.into_iter().chain(rest) {
            let row = self.rows().filter(|r| r.name == k).find(|r| self.has(r));
            let Some(row) = row else { return Err(self.unknown(k)) };
            row.check(v).map_err(|e| format!("{}{k}{e}", self.head()))?;
        }
        if let Some(r) = self.rows().find(|r| r.preset == Preset::Required && self.has(r) && !self.t.contains_key(r.name)) {
            return Err(self.missing(r));
        }
        self.below().iter().try_for_each(|b| b.check())
    }

    fn missing(&self, r: &KeySpec) -> String {
        let doc = if r.doc.is_empty() { String::new() } else { format!(": {}", r.doc) };
        format!("{}{} is required{doc}", self.head(), r.name)
    }

    fn unknown(&self, k: &str) -> String {
        if let Some((key, words)) = self.rows().find(|r| r.name == k).and_then(|r| r.only) {
            // the key that decides is itself missing
            if let Some(r) = self.rows().find(|r| r.name == key && r.preset == Preset::Required && !self.t.contains_key(key)) {
                return self.missing(r);
            }
            let words: Vec<String> = words.iter().map(|w| format!("\"{w}\"")).collect();
            return format!("{}{k} belongs to {key} = {} only", self.head(), words.join(" or "));
        }
        let names: Vec<&str> = self.rows().filter(|r| self.has(r)).map(|r| r.name).collect();
        let hint = upgrade::hint(&self.at, k);
        let near = if hint.is_empty() { suggestion(k, names.iter().copied()) } else { hint };
        format!("{}unknown key '{k}'{near} (allowed: {})", self.head(), names.join(", "))
    }

    /// The tables in this one whose keys are known.
    fn below(&self) -> Vec<Keys<'a>> {
        let mut all = Vec::new();
        for (k, v) in self.t {
            let Some(row) = self.rows().filter(|r| r.name == k && !r.keys.is_empty()).find(|r| self.has(r)) else { continue };
            let at = if self.at.is_empty() { format!(".{k}") } else { format!("{}.{k}", self.at) };
            let one = |t, number| Keys { t, at: at.clone(), number, kind: "", rows: [&[], row.keys] };
            match v {
                Value::Table(t) => all.push(one(t, None)),
                Value::Array(a) => all.extend(a.iter().enumerate().filter_map(|(i, v)| Some(one(v.as_table()?, Some(i + 1))))),
                _ => {}
            }
        }
        all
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

    fn no_default(&self, key: &str) -> ! {
        panic!("[{}] {key}: asked for without a value or a default", self.at)
    }

    pub fn opt_num(&self, key: &str) -> Option<f64> {
        self.value(key).and_then(number)
    }
    pub fn num(&self, key: &str) -> f64 {
        self.opt_num(key).unwrap_or_else(|| match self.row(key).preset {
            Preset::Number(v) => v,
            _ => self.no_default(key),
        })
    }
    /// A whole number (also one written `17.0`, where the row allows it).
    pub fn opt_int(&self, key: &str) -> Option<usize> {
        // (a whole number as it stands: beyond 2⁵³ a float would lose digits)
        self.value(key).and_then(|v| v.as_integer().map(|i| i as usize).or(v.as_float().map(|f| f as usize)))
    }
    pub fn int(&self, key: &str) -> usize {
        self.opt_int(key).unwrap_or_else(|| match self.row(key).preset {
            Preset::Whole(v) => v,
            _ => self.no_default(key),
        })
    }
    pub fn opt_flag(&self, key: &str) -> Option<bool> {
        self.value(key).and_then(|v| v.as_bool())
    }
    pub fn flag(&self, key: &str) -> bool {
        self.opt_flag(key).unwrap_or_else(|| match self.row(key).preset {
            Preset::Flag(v) => v,
            _ => self.no_default(key),
        })
    }
    pub fn opt_word(&self, key: &str) -> Option<&'a str> {
        self.value(key).and_then(|v| v.as_str())
    }
    pub fn word(&self, key: &str) -> &'a str {
        self.opt_word(key).unwrap_or_else(|| match self.row(key).preset {
            Preset::Word(v) => v,
            _ => self.no_default(key),
        })
    }
    /// The word of `key` as `parse` knows it (every word of the row must be known to it: checked by a test).
    pub fn choice<T>(&self, key: &str, parse: impl Fn(&str) -> Option<T>) -> T {
        let w = self.word(key);
        parse(w).unwrap_or_else(|| panic!("[{}] {key}: the word \"{w}\" of the table of keys is not known where it is used", self.at))
    }
    pub fn opt_vec3(&self, key: &str) -> Option<[f64; 3]> {
        let a = self.value(key)?.as_array()?;
        Some(std::array::from_fn(|i| a.get(i).and_then(number).unwrap_or(f64::NAN)))
    }
    pub fn vec3(&self, key: &str) -> [f64; 3] {
        self.opt_vec3(key).unwrap_or_else(|| match self.row(key).preset {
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
    /// The table `key` in this one; None when it is not given.
    pub fn sub(&self, key: &str) -> Option<Keys<'a>> {
        self.value(key)?.as_table().map(|t| Keys { t, at: format!("{}.{key}", self.at), number: None, kind: "", rows: [&[], self.row(key).keys] })
    }
    /// The table `key` in this one, without a key when it is not given.
    pub fn sub_or_empty(&self, key: &str) -> Keys<'a> {
        self.sub(key).unwrap_or_else(|| Keys { t: empty(), at: format!("{}.{key}", self.at), number: None, kind: "", rows: [&[], self.row(key).keys] })
    }
    /// The entries of the list of tables `key`; none when it is not given.
    pub fn list(&self, key: &str) -> Vec<Keys<'a>> {
        let all = self.value(key).and_then(|v| v.as_array()).into_iter().flatten().enumerate();
        all.filter_map(|(i, v)| Some(Keys { t: v.as_table()?, at: format!("{}.{key}", self.at), number: Some(i + 1), kind: "", rows: [&[], self.row(key).keys] })).collect()
    }
    /// The start of a message about this table.
    pub fn say(&self, text: impl std::fmt::Display) -> String {
        format!("{}{text}", self.head())
    }
}

/// The tables that every run file has.
const NEEDED: [&str; 3] = ["grid", "initial_data", "evolution"];

/// A run file's tables, checked against a registry.
pub(crate) struct File<'a> {
    root: &'a Table,
    reg: &'a Registry,
}

impl<'a> File<'a> {
    /// `root`, checked before.
    pub fn of(root: &'a Table, reg: &'a Registry) -> Self {
        Self { root, reg }
    }

    /// `root` with every table, key and value known to `reg`, none missing that is required, and none that contradicts another.
    pub fn read(root: &'a Table, reg: &'a Registry) -> Result<Self, String> {
        let f = Self::of(root, reg);
        for (k, v) in root {
            if k == "format" {
                continue;
            }
            if reg.section_entry(k).is_none() {
                return Err(reg.unknown_section(k));
            }
            match (k.as_str(), v) {
                ("observe", Value::Array(a)) if a.iter().all(|o| o.is_table()) => {}
                ("observe", _) => return Err("observe must be [[observe]] tables".into()),
                (_, Value::Table(_)) => {}
                _ => return Err(format!("[{k}] must be a table")),
            }
        }
        if let Some(t) = NEEDED.iter().find(|t| !root.contains_key(**t)) {
            return Err(format!("[{t}] is missing"));
        }
        let id = f.section("initial_data");
        if let Some(kind) = id.t.get("kind").and_then(|k| k.as_str())
            && reg.initial_data_entry(kind).is_none()
        {
            return Err(reg.unknown_initial_data(kind));
        }
        for o in f.observers() {
            let kind = o.opt_word("kind").unwrap_or_default();
            if o.given("kind") && reg.observer_entry(kind).is_none() {
                return Err(format!("[[observe {}]] {}", o.number.unwrap_or(0), reg.unknown_observer(kind)));
            }
        }
        f.tables().iter().try_for_each(|t| t.check())?;
        f.broken(|r| r.needs, None).into_iter().next().map_or(Ok(f), Err)
    }

    /// `[initial_data] kind`; empty when it is not given.
    pub fn kind(&self) -> &'a str {
        self.root.get("initial_data").and_then(|t| t.get("kind")).and_then(|k| k.as_str()).unwrap_or_default()
    }

    /// The table `name`, without a key when it is not given.
    pub fn section(&self, name: &str) -> Keys<'a> {
        let t = self.root.get(name).and_then(|t| t.as_table()).unwrap_or(empty());
        let rows = self.reg.section_entry(name).map_or(&[][..], |e| e.keys);
        let kind = if name == "initial_data" { self.kind() } else { "" };
        let of_kind = self.reg.initial_data_entry(kind).map_or(&[][..], |e| e.keys);
        // (a kind of the program's own is named by the key `kind` beside the others)
        let named = self.reg.initial_data_entry(kind).is_some_and(|e| e.build.is_some());
        Keys { t, at: name.into(), number: None, kind: if named { kind } else { "" }, rows: [rows, of_kind] }
    }

    /// The `[[observe]]` tables.
    pub fn observers(&self) -> Vec<Keys<'a>> {
        let all = self.root.get("observe").and_then(|v| v.as_array()).into_iter().flatten().enumerate();
        let common = self.reg.section_entry("observe").map_or(&[][..], |e| e.keys);
        all.filter_map(|(i, v)| {
            let t = v.as_table()?;
            let kind = t.get("kind").and_then(|k| k.as_str()).unwrap_or_default();
            Some(Keys { t, at: "observe".into(), number: Some(i + 1), kind, rows: [common, self.reg.observer_entry(kind).map_or(&[][..], |e| e.keys)] })
        })
        .collect()
    }

    /// Every table of the file, those in others not counted.
    fn tables(&self) -> Vec<Keys<'a>> {
        let sections = self.root.keys().filter(|k| !["format", "observe"].contains(&k.as_str())).map(|k| self.section(k));
        sections.chain(self.observers()).collect()
    }

    /// A message for every key of the file with no effect on its run `rf` (None: a system whose conditions need the file alone).
    pub fn without_effect(&self, rf: Option<&RunFile>) -> Vec<String> {
        self.broken(|r| r.idle, rf)
    }

    /// A message for every key with a condition (of those that `which` takes from its row) that does not hold.
    fn broken(&self, which: fn(&KeySpec) -> &'static [Need], rf: Option<&RunFile>) -> Vec<String> {
        let mut found = Vec::new();
        let mut open = self.tables();
        open.reverse();
        while let Some(t) = open.pop() {
            for (k, v) in t.t {
                let row = t.row(k);
                if let Some(n) = which(row).iter().find(|n| !(n.but_default && row.is_preset(v)) && !self.holds(&n.when, &t, rf)) {
                    found.push(t.say(format!("{k} {}", n.say)));
                }
            }
            open.extend(t.below().into_iter().rev());
        }
        found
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
            return t.rows().filter(|r| r.name == p).find(|r| t.has(r)).and_then(|r| r.preset_value());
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

    fn holds(&self, w: &When, own: &Keys<'a>, rf: Option<&RunFile>) -> bool {
        let word = |path: &str| self.value(path, own);
        let is = |path: &str, words: &[&str]| word(path).is_some_and(|v| v.as_str().is_some_and(|v| words.contains(&v)));
        let fluid = || is("initial_data.kind", &["tov", "stars", "lorene", "fuka"]) || (is("initial_data.kind", &["xcts"]) && self.given("initial_data.star", own));
        let run = || rf.expect("a condition of a run, asked with the run");
        match w {
            When::Is(path, words) => is(path, words),
            When::Not(path, words) => !is(path, words),
            When::On(path) => word(path).and_then(|v| v.as_bool()) == Some(true),
            When::Off(path) => word(path).and_then(|v| v.as_bool()) != Some(true),
            // (a word stands for a number that is not 0)
            When::NotZero(path) => word(path).is_some_and(|v| number(&v) != Some(0.0)),
            When::Above(path, than) => word(path).and_then(|v| number(&v)).is_some_and(|v| v > *than),
            When::Given(paths) => paths.iter().any(|p| self.given(p, own)),
            When::Absent(path) => !self.given(path, own),
            When::Any(all) => all.iter().any(|w| self.holds(w, own, rf)),
            When::Observed(kind) => self.observers().iter().any(|o| o.opt_word("kind") == Some(kind)),
            When::Fluid => fluid(),
            When::FluidOnBoxes => crate::run::runner::refined_fluid_run(run()) && run().initial_data.is_star(),
            When::NotPointStar => !run().initial_data.is_star() || crate::run::runner::refined_fluid_run(run()),
            When::NotCosmology => !crate::spacetime::cosmology::run::is_cosmological(run()),
            When::CommonHorizon => run().initial_data.puncture_positions().len() >= 2 && !own.given("puncture"),
            When::Placed(ways) => {
                // without the key `placement`: the one of these that is given
                let way = own.opt_word("placement").unwrap_or(if own.given("points") {
                    "lattice"
                } else if own.given("positions") {
                    "positions"
                } else {
                    "mass"
                });
                ways.contains(&way)
            }
        }
    }
}
