//! A step in blocks carried out from the list of operations against the order written by hand: the same bits, how fast, the copies between
//! the cards, and the memory held. Everything that `plan_step_list_cards_0.17.md` asks of real cards (M1, M5, M6, M7), in one run of a few
//! minutes.
//!
//! `cargo run --release -p numerical-relativity-gpu --example step_list_cards -- [seconds per case, default 20] [quick] [cards=1,2,4]
//! [computers=ADDRESS:PORT] [case]`
//!
//! - AMD: with `--features hip`; `quick`: small grids, to try the program; `case`: a part of a case's name, to measure it alone.
//! - `cards`: how many cards to use, one number after the other; default: 1, and 2 and 4 if the computer has them.
//! - `computers`: also the cards of another computer, where `roemer assist --again` of the same commit listens; the binary's boxes only.

use numerical_relativity::mesh::refinement_tree::{FollowTarget, RefinedTree};
use numerical_relativity::run::cards::{Cards, Which};
use numerical_relativity::spacetime::cosmology::random_field::Lognormal;
use numerical_relativity::spacetime::cosmology::{cosmo_params, initial, CosmoGauge};
use numerical_relativity::spacetime::z4c::{Formulation, Z4cParams};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::multi::pair::Partner;
use numerical_relativity_gpu::multi::{BlockedPeriodic, BlockedTree, Copying, Options, Patience};
use numerical_relativity_gpu::{device, Gpu};
use std::io::Write;
use std::time::Instant;

type Res<T> = Result<T, String>;
const EPS: f64 = 0.1;
/// The largest ratio of the times allowed (M5, M6).
const LIMIT: f64 = 1.02;
/// Pairs of times, at least.
const PAIRS: usize = 16;

fn text(e: numerical_relativity::Error) -> String {
    e.to_string()
}

/// Blocks on cards that can step in both ways.
trait System {
    fn step(&mut self, dt: f64, by_hand: bool) -> Res<()>;
    /// Boxes that move between two steps.
    fn between(&mut self) -> Res<()> {
        Ok(())
    }
    /// One step whose copies between the cards of this computer are waited for one by one.
    fn copying(&mut self, dt: f64, by_hand: bool) -> Res<Copying>;
    fn values(&mut self) -> Res<Vec<f64>>;
    fn wait(&self) -> Res<()>;
    /// The bytes of all its arrays on each card of this computer.
    fn held(&self) -> Vec<u64>;
    /// Its blocks and their cards.
    fn cut(&self) -> String;
    fn describe(&self) -> String;
}

fn tree_step(b: &mut BlockedTree, dt: f64, by_hand: bool) -> Res<()> {
    let p = Z4cParams::default();
    if by_hand { b.step_by_hand(dt, &p, EPS) } else { b.step(dt, &p, EPS) }
}

struct Tree(BlockedTree, RefinedTree);
impl System for Tree {
    fn step(&mut self, dt: f64, by_hand: bool) -> Res<()> {
        tree_step(&mut self.0, dt, by_hand)
    }
    fn between(&mut self) -> Res<()> {
        let Some(from) = self.1.levels.iter().position(|l| l.len() > 1) else { return Ok(()) };
        let h = self.1.levels[from - 1][0].grid.h();
        let to: Vec<[f64; 3]> = self.1.levels.last().expect("levels").iter().map(|b| [b.origin[0] + h, b.origin[1] - h, b.origin[2]]).collect();
        match self.0.follow(&mut self.1, from, FollowTarget::Punctures(&to))? {
            true => Ok(()),
            false => Err("the boxes did not move".into()),
        }
    }
    fn copying(&mut self, dt: f64, by_hand: bool) -> Res<Copying> {
        self.0.copying(|b| tree_step(b, dt, by_hand))
    }
    fn values(&mut self) -> Res<Vec<f64>> {
        self.0.download_into(&mut self.1)?;
        let mut v = Vec::new();
        for (l, level) in self.1.levels.iter().enumerate() {
            for (i, b) in level.iter().enumerate() {
                v.extend_from_slice(b.grid.raw());
                v.extend(b.origin);
                v.extend_from_slice(self.1.older(l, i).unwrap_or(&[]));
            }
        }
        Ok(v)
    }
    fn wait(&self) -> Res<()> {
        self.0.synchronize()
    }
    fn held(&self) -> Vec<u64> {
        self.0.held()
    }
    fn cut(&self) -> String {
        format!("{:?}", self.0.plans())
    }
    fn describe(&self) -> String {
        self.0.describe()
    }
}

/// The box, and the values it has.
struct Universe(BlockedPeriodic, usize);
impl System for Universe {
    fn step(&mut self, dt: f64, by_hand: bool) -> Res<()> {
        if by_hand { self.0.step_by_hand(dt, 1.0) } else { self.0.step(dt, 1.0) }
    }
    fn copying(&mut self, dt: f64, by_hand: bool) -> Res<Copying> {
        self.0.copying(|b| if by_hand { b.step_by_hand(dt, 1.0) } else { b.step(dt, 1.0) })
    }
    fn values(&mut self) -> Res<Vec<f64>> {
        let mut v = vec![0.0; self.1];
        self.0.download(&mut v)?;
        Ok(v)
    }
    fn wait(&self) -> Res<()> {
        self.0.synchronize()
    }
    fn held(&self) -> Vec<u64> {
        self.0.held()
    }
    fn cut(&self) -> String {
        format!("{:?}", self.0.plan())
    }
    fn describe(&self) -> String {
        self.0.describe()
    }
}

/// Where the blocks go.
struct Where<'a> {
    cards: usize,
    computer: Option<&'a str>,
    quick: bool,
}

impl Where<'_> {
    fn open(&self) -> Res<Vec<Gpu>> {
        (0..self.cards).map(Gpu::open).collect()
    }

    fn options(&self) -> Options {
        Options { block_points: self.quick.then_some(16), ..Options::default() }
    }

    fn tree(&self, mut t: RefinedTree) -> Res<Box<dyn System>> {
        t.levels[0][0].grid.set_radpower(Some(1.0));
        t.fill_from_adm(pulse);
        let blocks = match self.computer {
            None => BlockedTree::new(&t, self.open()?, self.options())?,
            Some(at) => {
                let both = Cards { which: Which::Count(self.cards), computers: vec![at.into()], block_points: self.options().block_points, ..Cards::default() };
                Partner::call(&both, Patience::default(), &mut |_| ())?.tree(&t)?
            }
        };
        Ok(Box::new(Tree(blocks, t)))
    }
}

/// A smooth spacetime near flat space without symmetry.
fn pulse(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
    let r2a = (x[0] + 3.25).powi(2) + x[1] * x[1] + x[2] * x[2];
    let r2b = (x[0] - 3.25).powi(2) + x[1] * x[1] + 0.5 * x[2] * x[2];
    let a = 1.0 + 0.05 * (-r2a).exp() + 0.03 * (-r2b).exp();
    ([1.0 + 0.01 * (-r2a).exp(), 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], a, [0.02 * (-r2b).exp(), 0.01 * (-r2a).exp(), 0.0])
}

/// The boxes of a binary: common ones, then a chain around each of two objects.
fn binary(w: &Where) -> Res<Box<dyn System>> {
    let (common, chain, h, levels, from, x) = if w.quick { (33, 17, 0.8, 3, 1, 4.8) } else { (81, 45, 2.0, 7, 4, 3.25) };
    w.tree(RefinedTree::new(RefinedTree::puncture_layout(common, chain, h, levels, from, [0.0; 3], &[[-x, 0.0, 0.0], [x, 0.0, 0.0]])).map_err(text)?)
}

fn one_grid(w: &Where) -> Res<Box<dyn System>> {
    let n = if w.quick { 33 } else { 193 };
    w.tree(RefinedTree::new(vec![vec![(Z4cGrid::new(n, 16.0 / (n - 1) as f64, Z4cBoundary::Sommerfeld), [0.0; 3])]]).map_err(text)?)
}

fn universe(w: &Where) -> Res<Box<dyn System>> {
    let n = if w.quick { 24 } else { 160 };
    let spec = initial::CurvatureSpec { spectrum: Lognormal { amplitude: 0.05, width: 0.3, k_star: 2.0 }, seed: 11 };
    let ev = initial::build(n, 2.0 * std::f64::consts::PI, Some(&spec), cosmo_params(Formulation::Bssn, 0.02, 0.0), 0.02, CosmoGauge { h0: 10.0, mu_l: 4.0 });
    Ok(Box::new(Universe(BlockedPeriodic::cosmology(&ev, w.open()?, w.options())?, ev.grid.raw().len())))
}

struct Case {
    name: &'static str,
    make: fn(&Where) -> Res<Box<dyn System>>,
    /// The step of the comparison (full size, quick).
    dt: [f64; 2],
    /// Whether two computers can carry it out.
    on_two: bool,
}

/// What four steps in one of the two ways left, the boxes moved after the second.
struct Four {
    values: Vec<f64>,
    held: Vec<u64>,
    /// The driver's figure for each card.
    driver: Vec<i64>,
    cut: String,
}

fn free(cards: &[Gpu]) -> Res<Vec<i64>> {
    cards
        .iter()
        .map(|c| {
            c.ctx.default_stream().synchronize().map_err(|e| format!("{e:?}"))?;
            Ok(c.ctx.mem_get_info().map_err(|e| format!("{e:?}"))?.0 as i64)
        })
        .collect()
}

fn four_steps(c: &Case, w: &Where, by_hand: bool) -> Res<Four> {
    let cards = w.open()?;
    let before = free(&cards)?;
    let mut s = (c.make)(w)?;
    let (dt, cut) = (c.dt[w.quick as usize], s.cut());
    s.step(dt, by_hand)?;
    s.step(dt, by_hand)?;
    s.wait()?;
    let driver = before.iter().zip(free(&cards)?).map(|(b, a)| b - a).collect();
    let held = s.held();
    s.between()?;
    s.step(dt, by_hand)?;
    s.step(dt, by_hand)?;
    Ok(Four { values: s.values()?, held, driver, cut })
}

/// Seconds per step, over so many steps too short to change the state.
fn time(s: &mut dyn System, steps: usize, by_hand: bool) -> Res<f64> {
    s.wait()?;
    let t = Instant::now();
    for _ in 0..steps {
        s.step(1e-9, by_hand)?;
    }
    s.wait()?;
    Ok(t.elapsed().as_secs_f64() / steps as f64)
}

/// The median and the ends of its 95 % interval (from the binomial distribution: no assumption about how the values spread).
fn median(v: &[f64]) -> [f64; 3] {
    let mut v = v.to_vec();
    v.sort_by(f64::total_cmp);
    let n = v.len();
    let reach = (0.98 * (n as f64).sqrt()).ceil() as usize;
    let middle = 0.5 * (v[(n - 1) / 2] + v[n / 2]);
    [middle, v[(n / 2).saturating_sub(reach)], v[(n / 2 + reach).min(n - 1)]]
}

/// Both ways in turns on the same blocks.
struct Pairs {
    steps: usize,
    ratios: Vec<f64>,
    by_hand: Vec<f64>,
}

impl Pairs {
    fn new(s: &mut dyn System) -> Res<Self> {
        // both ways once, so that every buffer is there and every kernel has run
        for by_hand in [true, false, true, false] {
            time(s, 1, by_hand)?;
        }
        Ok(Self { steps: ((0.1 / time(s, 1, true)?).ceil() as usize).max(1), ratios: Vec::new(), by_hand: Vec::new() })
    }

    fn go_on(&mut self, s: &mut dyn System, seconds: f64) -> Res<()> {
        let (start, until) = (Instant::now(), self.ratios.len() + PAIRS);
        while self.ratios.len() < until || self.ratios.len() % 2 == 1 || start.elapsed().as_secs_f64() < seconds {
            // by hand first, then the list first, and so on
            let first = self.ratios.len().is_multiple_of(2);
            let one = time(s, self.steps, first)?;
            let two = time(s, self.steps, !first)?;
            let (hand, list) = if first { (one, two) } else { (two, one) };
            self.ratios.push(list / hand);
            self.by_hand.push(hand);
        }
        Ok(())
    }
}

/// What is not as the criteria ask.
#[derive(Default)]
struct Found {
    differ: usize,
    slow: Vec<String>,
    more: Vec<String>,
    copies: Vec<String>,
}

fn list(v: impl IntoIterator<Item = String>) -> String {
    v.into_iter().collect::<Vec<_>>().join(", ")
}

fn measure(c: &Case, w: &Where, seconds: f64, found: &mut Found) -> Res<()> {
    let name = format!("{}, {} card{}{}", c.name, w.cards, if w.cards == 1 { "" } else { "s" }, if w.computer.is_some() { " and those of the other computer" } else { "" });
    let (a, b) = (four_steps(c, w, true)?, four_steps(c, w, false)?);
    // (that something was computed)
    if a.values.len() != b.values.len() || !a.values.iter().all(|x| x.is_finite()) {
        return Err(format!("{name}: the comparison has {} and {} values, or some are not finite", a.values.len(), b.values.len()));
    }
    let wrong = a.values.iter().zip(&b.values).filter(|(a, b)| a.to_bits() != b.to_bits()).count();
    found.differ += wrong;
    println!("\n## {name}\n\n- values compared after four steps: {}, that differ: {wrong}", a.values.len());
    let (bytes, mb) = (|v: &[u64]| list(v.iter().map(u64::to_string)), |v: &[i64]| list(v.iter().map(|b| format!("{:.0}", *b as f64 / 1e6))));
    println!("- arrays on each card, bytes: by hand {}; from the list {}", bytes(&a.held), bytes(&b.held));
    println!("- driver's figure on each card, MB: by hand {}; from the list {}", mb(&a.driver), mb(&b.driver));
    if a.cut != b.cut {
        // (each time the cards are measured, and the boxes cut by those numbers)
        println!("- the two were cut differently: their bytes are not compared");
    } else if a.held.iter().zip(&b.held).any(|(a, b)| b > a) {
        found.more.push(name.clone());
    }
    drop((a, b));
    let mut s = (c.make)(w)?;
    println!("- {}", s.describe().replace('\n', "\n- "));
    let mut pairs = Pairs::new(&mut *s)?;
    pairs.go_on(&mut *s, seconds)?;
    let mut longer = "";
    let [_, low, high] = median(&pairs.ratios);
    if low <= LIMIT && LIMIT <= high {
        pairs.go_on(&mut *s, 3.0 * seconds)?;
        longer = " (measured longer, since the interval contained the limit)";
    }
    let [ratio, low, high] = median(&pairs.ratios);
    if ratio > LIMIT {
        found.slow.push(name.clone());
    }
    println!("- a step by hand: {:.2} ms; list/by hand: {ratio:.4}, 95 % interval {low:.4} to {high:.4}, {} pairs of {} steps{longer}", 1e3 * median(&pairs.by_hand)[0], pairs.ratios.len(), pairs.steps);
    if w.cards > 1 {
        // in turns, too
        let mut by = [Vec::new(), Vec::new()];
        for _ in 0..5 {
            for by_hand in [true, false] {
                by[by_hand as usize].push(s.copying(1e-9, by_hand)?);
            }
        }
        let [from_list, by_hand] = by.map(|v| (median(&v.iter().map(|c| c.seconds).collect::<Vec<_>>())[0], v[0].bytes, v[0].messages));
        let say = |(s, b, m): (f64, u64, usize)| format!("{:.3} ms for {m} messages of together {b} bytes ({:.1} GB/s)", 1e3 * s, b as f64 / s / 1e9);
        println!("- copies between this computer's cards in a step, each waited for: by hand {}; from the list {}", say(by_hand), say(from_list));
        if (from_list.1, from_list.2) != (by_hand.1, by_hand.2) {
            found.copies.push(name);
        }
    }
    std::io::stdout().flush().map_err(|e| e.to_string())
}

fn main() -> Res<()> {
    let begun = Instant::now();
    let (mut seconds, mut quick, mut cards, mut computer, mut only) = (20.0, false, None, None, None);
    for a in std::env::args().skip(1) {
        if a == "quick" {
            quick = true;
        } else if let Some(k) = a.strip_prefix("cards=") {
            cards = Some(k.split(',').map(|k| k.parse::<usize>().ok().filter(|k| *k > 0).ok_or(format!("cards: {k} is no number of cards"))).collect::<Res<Vec<_>>>()?);
        } else if let Some(at) = a.strip_prefix("computers=") {
            computer = Some(at.to_string());
        } else if let Ok(s) = a.parse() {
            seconds = s;
        } else {
            only = Some(a);
        }
    }
    let cases = [
        Case { name: "a binary's boxes", make: binary, dt: [0.25, 0.2], on_two: true },
        Case { name: "one grid", make: one_grid, dt: [0.02, 0.12], on_two: true },
        Case { name: "a universe with radiation", make: universe, dt: [1e-3, 1e-3], on_two: false },
    ];
    let cards = cards.unwrap_or_else(|| if computer.is_some() { vec![1] } else { [1, 2, 4].into_iter().filter(|k| Gpu::open(k - 1).is_ok()).collect() });
    println!("{}; whole steps in blocks, both ways in turns on the same blocks, {seconds} s per case and number of cards", device::BACKEND);
    let (mut found, mut ran) = (Found::default(), 0);
    for &cards in &cards {
        let w = Where { cards, computer: computer.as_deref(), quick };
        for c in cases.iter().filter(|c| only.as_ref().is_none_or(|o| c.name.contains(o.as_str())) && (c.on_two || w.computer.is_none())) {
            measure(c, &w, seconds, &mut found)?;
            ran += 1;
        }
    }
    if ran == 0 {
        return Err("nothing was measured: no card, or no case has that in its name".into());
    }
    let met = |wrong: &[String]| if wrong.is_empty() { "met".into() } else { format!("NOT met: {}", wrong.join("; ")) };
    println!("\nM1, no value differs: {}", if found.differ == 0 { "met".into() } else { format!("NOT met: {} values", found.differ) });
    println!("M5 and M6, the ratio of the times at most {LIMIT}: {}", met(&found.slow));
    println!("M7, not more bytes in the program's own arrays: {}", met(&found.more));
    println!("The same messages and bytes between the cards: {}", met(&found.copies));
    println!("{:.0} s in all", begun.elapsed().as_secs_f64());
    if found.differ > 0 { Err(format!("{} values differ", found.differ)) } else { Ok(()) }
}
