//! The numbers a run on several cards is planned with: of every card, every connection and every computer, each with its
//! source. They come from measurements ([`super::measure`]) and from what the user gives
//! ([`numerical_relativity::run::machine`]); nothing known about one card is taken for another.

use numerical_relativity::run::machine::{self as set, Between, Machine as Set};
use numerical_relativity::spacetime::z4c::Z4C_FIELDS;
use std::sync::Arc;

/// A number and where it comes from ("measured", "from the run file", …).
#[derive(Clone, Debug, PartialEq)]
pub struct Known {
    pub value: f64,
    pub source: Arc<str>,
}

/// One card of the run.
#[derive(Clone, Debug)]
pub struct CardNumbers {
    /// 0: the computer with the run.
    pub computer: usize,
    pub name: String,
    /// As [`set::CARD`].
    pub values: [Known; 6],
}

/// Every number of the run's machine, complete.
#[derive(Clone, Debug)]
pub struct Machine {
    /// Fields per point, for which the cards were timed and which travel.
    pub fields: usize,
    /// As [`set::COMPUTER`], where known.
    pub computers: Vec<[Option<Known>; 3]>,
    pub cards: Vec<CardNumbers>,
    /// Between every two cards, as [`set::LINK`]; one entry per pair [a][b], a < b.
    links: Vec<Vec<Option<[Known; 2]>>>,
    /// What there is to say against the numbers.
    pub(super) notes: Vec<String>,
}

/// Some numbers and their source.
#[derive(Clone, Debug)]
pub struct Layer {
    pub source: Arc<str>,
    pub set: Set,
}

impl Layer {
    pub fn new(source: &str, set: Set) -> Self {
        Self { source: source.into(), set }
    }

    fn known(&self, v: Option<f64>) -> Option<Known> {
        v.map(|value| Known { value, source: self.source.clone() })
    }

    /// Value `k` of card `c` for `fields` fields per point: a time per point is scaled if it was measured for others.
    fn card(&self, c: usize, k: usize, fields: usize) -> Option<Known> {
        let known = self.known(self.set.cards.get(c)?.values[k])?;
        let measured = self.set.fields.unwrap_or(Z4C_FIELDS);
        if fields == measured || !set::CARD[k].contains("point") {
            return Some(known);
        }
        Some(Known { value: known.value * fields as f64 / measured as f64, source: format!("{}, scaled from {measured} to {fields} fields", known.source).into() })
    }

    /// Of the link between cards `a` and `b`: for these two, or for any two like them.
    fn link(&self, a: usize, b: usize, kind: Between, value: usize) -> Option<Known> {
        let same = |t: &Between| *t == Between::Two(a, b) || *t == Between::Two(b, a);
        let own = self.set.links.iter().find(|(t, v)| same(t) && v[value].is_some());
        own.or_else(|| self.set.links.iter().find(|(t, v)| *t == kind && v[value].is_some())).and_then(|l| self.known(l.1[value]))
    }
}

fn first<T>(layers: &[Layer], f: impl Fn(&Layer) -> Option<T>) -> Option<T> {
    layers.iter().find_map(f)
}

impl Machine {
    /// The numbers of `cards` (computer and name of each), every one from the first of `layers` that has it; an error names one
    /// that none has.
    pub fn complete(fields: usize, cards: &[(usize, String)], layers: &[Layer]) -> Result<Self, String> {
        let missing = |what: String, key: &str| format!("the planner needs {key} of {what}, which is neither measured nor given in [device] machine");
        let mut all = Vec::new();
        for (c, (computer, name)) in cards.iter().enumerate() {
            let mut values = Vec::new();
            for (k, key) in set::CARD.iter().enumerate() {
                values.push(first(layers, |l| l.card(c, k, fields)).ok_or_else(|| missing(format!("card {c} ({name})"), key))?);
            }
            all.push(CardNumbers { computer: *computer, name: name.clone(), values: values.try_into().expect("every number") });
        }
        let mut links = vec![vec![None; cards.len()]; cards.len()];
        for a in 0..cards.len() {
            for b in a + 1..cards.len() {
                let kind = if cards[a].0 == cards[b].0 { Between::Cards } else { Between::Computers };
                let value = |k: usize| first(layers, |l| l.link(a, b, kind, k)).ok_or_else(|| missing(format!("the link between cards {a} and {b}"), set::LINK[k]));
                links[a][b] = Some([value(0)?, value(1)?]);
            }
        }
        let computers = cards.iter().map(|c| c.0 + 1).max().unwrap_or(1);
        let computers = (0..computers).map(|i| std::array::from_fn(|k| first(layers, |l| l.known(l.set.computers.get(i)?[k])))).collect();
        Ok(Self { fields, computers, cards: all, links, notes: Vec::new() })
    }

    /// The same with `notes` to say.
    pub(super) fn noted(self, notes: Vec<String>) -> Self {
        Self { notes, ..self }
    }

    /// The set saved with the program for its own tests and for plans without cards; see its text.
    pub fn saved() -> Layer {
        let text = include_str!("machine/rtx-4090.toml");
        Layer::new("assumed: the saved set rtx-4090", Set::from_text(text, "the saved set rtx-4090").expect("the program's own set"))
    }

    /// The speeds the program has saved for exactly the card model `name` (as the driver gives it) and `fields` fields; no free memory.
    pub fn saved_model(name: &str, fields: usize) -> Option<set::Card> {
        let saved = Self::saved().set;
        let mut card = saved.cards.into_iter().find(|c| c.name.as_deref() == Some(name) && saved.fields.unwrap_or(Z4C_FIELDS) == fields)?;
        card.values[0] = None;
        Some(card)
    }

    /// `cards` cards of that kind.
    pub fn of_saved(fields: usize, cards: usize) -> Self {
        let mut saved = Self::saved();
        saved.set.cards = vec![saved.set.cards[0].clone(); cards];
        let name = saved.set.cards.first().and_then(|c| c.name.clone()).unwrap_or_default();
        Self::complete(fields, &vec![(0, name); cards], &[saved]).expect("a complete set")
    }

    /// The set that gives these numbers again.
    pub fn as_set(&self) -> Set {
        let plain = |k: &Known| Some(k.value);
        let mut set = Set {
            computers: self.computers.iter().map(|c| c.each_ref().map(|k| k.as_ref().map(|k| k.value))).collect(),
            cards: self.cards.iter().map(|c| set::Card { computer: c.computer, name: Some(c.name.clone()), values: c.values.each_ref().map(plain), scatter: None }).collect(),
            fields: Some(self.fields),
            ..Set::default()
        };
        for (a, row) in self.links.iter().enumerate() {
            set.links.extend(row.iter().enumerate().filter_map(|(b, l)| Some((Between::Two(a, b), l.as_ref()?.each_ref().map(plain)))));
        }
        set
    }

    /// Bytes card `c` may take.
    pub fn free(&self, c: usize) -> f64 {
        self.cards[c].values[0].value * 1e9
    }

    /// Seconds for every launch of a stage, beyond the time of its points: a card with too few threads for all its processors idles.
    pub fn launch(&self, c: usize) -> f64 {
        self.cards[c].values[1].value * 1e-6
    }

    /// Seconds per point and stage.
    pub fn point(&self, c: usize) -> f64 {
        self.cards[c].values[2].value * 1e-9
    }

    /// Seconds per point packed and unpacked.
    pub fn halo(&self, c: usize) -> f64 {
        self.cards[c].values[3].value * 1e-9
    }

    /// Seconds per point of a band filled from the parent.
    pub fn band(&self, c: usize) -> f64 {
        self.cards[c].values[4].value * 1e-9
    }

    /// At the outer boundary, more seconds per point of the groups of threads that hold a boundary point ([`super::outer`]).
    pub fn outer(&self, c: usize) -> f64 {
        self.cards[c].values[5].value * 1e-9
    }

    /// The same machine for a box without an outer boundary (a periodic one).
    pub(super) fn without_boundary(&self) -> Self {
        let mut m = self.clone();
        m.cards.iter_mut().for_each(|c| c.values[5].value = 0.0);
        m
    }

    /// Bytes free in the memory of computer `i`'s processor, if known.
    pub fn free_ram(&self, i: usize) -> Option<f64> {
        self.computers.get(i)?[0].as_ref().map(|k| k.value * 1e9)
    }

    fn link(&self, a: usize, b: usize) -> &[Known; 2] {
        self.links[a.min(b)][a.max(b)].as_ref().expect("two different cards")
    }

    /// Seconds before the first byte from card `a` reaches card `b`, and bytes per second each way.
    pub fn between(&self, a: usize, b: usize) -> (f64, f64) {
        let [delay, bandwidth] = self.link(a, b);
        (delay.value * 1e-6, bandwidth.value * 1e9)
    }

    /// The same machine if nothing between cards took time.
    pub(super) fn with_instant_copies(&self) -> Self {
        let mut m = self.clone();
        for [delay, bandwidth] in m.links.iter_mut().flatten().flatten() {
            (delay.value, bandwidth.value) = (0.0, f64::MAX);
        }
        m
    }

    /// The cards' speeds, the fastest 1, by a block of 64³ points.
    pub fn speeds(&self) -> Vec<f64> {
        let time = |c| self.launch(c) + self.point(c) * 64f64.powi(3);
        let times: Vec<f64> = (0..self.cards.len()).map(time).collect();
        let fastest = times.iter().copied().fold(f64::INFINITY, f64::min);
        times.iter().map(|t| fastest / t).collect()
    }

    pub fn has_two_computers(&self) -> bool {
        self.computers.len() > 1
    }

    /// Card `c` in words.
    pub fn name(&self, c: usize) -> String {
        let other = if self.cards[c].computer == 0 { "" } else { ", the other computer" };
        format!("card {c} ({}{other})", self.cards[c].name)
    }

    /// Every number with its source, a line for each card, link and computer.
    pub fn describe(&self) -> Vec<String> {
        let mut lines: Vec<String> = (0..self.cards.len()).map(|c| format!("{}: {}", self.name(c), in_words(&self.cards[c].values.each_ref().map(Some), &["GB free", "µs per launch", "ns per point and stage", "ns per border point copied", "ns per band point", "ns more per point at the outer boundary"]))).collect();
        for (a, row) in self.links.iter().enumerate() {
            for (b, l) in row.iter().enumerate().filter_map(|(b, l)| Some((b, l.as_ref()?))) {
                let how = if self.cards[a].computer == self.cards[b].computer { "" } else { ", over the cable" };
                lines.push(format!("between cards {a} and {b}{how}: {}", in_words(&l.each_ref().map(Some), &["µs delay", "GB/s each way"])));
            }
        }
        for (i, c) in self.computers.iter().enumerate().filter(|(_, c)| c.iter().any(Option::is_some)) {
            lines.push(format!("{}: {}", computer(i), in_words(&c.each_ref().map(Option::as_ref), &["GB of processor memory free", "cores", "threads"])));
        }
        lines.extend(self.notes.iter().cloned());
        lines
    }

    /// These cards `1 / speeds` times slower than an RTX 4090.
    #[cfg(test)]
    pub fn of_speeds(speeds: &[f64]) -> Self {
        let mut m = Self::of_saved(Z4C_FIELDS, speeds.len());
        for (c, s) in m.cards.iter_mut().zip(speeds) {
            c.values[1..].iter_mut().for_each(|v| v.value /= s);
        }
        m
    }
}

pub(super) fn computer(i: usize) -> &'static str {
    if i == 0 { "the computer with the run" } else { "the other computer" }
}

/// The values with their units; one source at the end if they share it.
fn in_words(values: &[Option<&Known>], units: &[&str]) -> String {
    let known: Vec<_> = values.iter().zip(units).filter_map(|(k, u)| Some(((*k)?, u))).collect();
    let shared = known.windows(2).all(|w| w[0].0.source == w[1].0.source);
    let digits = |v: f64| if v >= 100.0 || v.fract() == 0.0 { format!("{v:.0}") } else if v >= 1.0 { format!("{v:.1}") } else if v >= 0.01 { format!("{v:.3}") } else { format!("{v:.1e}") };
    let each: Vec<String> = known.iter().map(|(k, u)| format!("{} {u}{}", digits(k.value), if shared { String::new() } else { format!(" ({})", k.source) })).collect();
    let end = if shared { known.first().map_or(String::new(), |k| format!(" ({})", k.0.source)) } else { String::new() };
    each.join(", ") + &end
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every number comes from the first set that has it, and an error names one that is missing.
    #[test]
    fn given_numbers_go_before_measured_ones() {
        let measured = Layer::new("measured", Machine::of_saved(22, 2).as_set());
        let given = Layer::new("from the run file", Set::from_text("[[card]]\n[[card]]\npoint_ns = 137\n[[link]]\nbetween = \"cards\"\ngb_per_s = 1.5\n[[computer]]\nfree_memory_gb = 8\n", "x").unwrap());
        let cards = [(0, "a".to_string()), (0, "b".to_string())];
        let m = Machine::complete(22, &cards, &[given.clone(), measured]).unwrap();
        assert_eq!((m.point(0), m.point(1)), (13.7 * 1e-9, 137.0 * 1e-9));
        assert_eq!(m.between(1, 0), (40.0 * 1e-6, 1.5e9));
        assert_eq!((m.free_ram(0), m.launch(1)), (Some(8e9), 83.0 * 1e-6));
        let lines = m.describe();
        println!("{}", lines.join("\n"));
        assert!(lines[1].contains("137 ns per point and stage (from the run file)") && lines[1].contains("83 µs per launch (measured)"), "{lines:?}");
        assert_eq!(Machine::complete(22, &cards, &[given]).unwrap_err(), "the planner needs free_memory_gb of card 0 (a), which is neither measured nor given in [device] machine");
    }
}
