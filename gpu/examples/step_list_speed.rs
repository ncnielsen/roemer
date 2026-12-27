//! A step on one card carried out from the list of operations against the order written by hand: the same bits, how fast, and the memory held.
//! The deciding measurement of step 3 of `plan_rebuild_0.17.md`; its criteria (C1, C3, C4, C4b) are in `rebuild_step_list_card.md`. About five minutes on an RX 9070 XT.
//!
//! `cargo run --release -p numerical-relativity-gpu --example step_list_speed -- [seconds per case, default 20] [quick] [case]`
//! (AMD: with `--features hip`; `quick`: small grids, to try the program; `case`: a part of a case's name, to measure it alone)

use numerical_relativity::mesh::refinement::{nested_cubes, Refined};
use numerical_relativity::mesh::refinement_tree::{FollowTarget, RefinedTree};
use numerical_relativity::spacetime::gh::data::{self, KerrSchild};
use numerical_relativity::spacetime::gh::tree::GhTree;
use numerical_relativity::spacetime::gh::{Excision, GhBoundary, GhGrid, GhParams};
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::cosmology::GpuPeriodic;
use numerical_relativity_gpu::gh::{GpuGhGrid, GpuGhTree};
use numerical_relativity_gpu::{device, Gpu, GpuRefined, GpuRefinedTree, GpuZ4c, Storage};
use std::io::Write;
use std::time::Instant;

type Res<T> = Result<T, String>;
const EPS: f64 = 0.1;
/// The largest ratio of the times allowed (C3).
const LIMIT: f64 = 1.02;

fn text(e: numerical_relativity::Error) -> String {
    e.to_string()
}

/// Boxes on the card that can step in both ways.
trait System {
    fn step(&mut self, dt: f64, by_hand: bool) -> Res<()>;
    /// Something that happens between two steps of a run, such as boxes that move.
    fn between(&mut self) -> Res<()> {
        Ok(())
    }
    /// Every value it holds that the next step depends on.
    fn values(&mut self) -> Res<Vec<f64>>;
    fn wait(&self) -> Res<()>;
    /// The bytes of all arrays it holds on the card, added up from their lengths.
    fn held(&self) -> u64;
}

struct Tree(GpuRefinedTree, RefinedTree);
impl System for Tree {
    fn step(&mut self, dt: f64, by_hand: bool) -> Res<()> {
        let p = Z4cParams::default();
        if by_hand { self.0.step_by_hand(dt, &p, EPS) } else { self.0.step(dt, &p, EPS).map_err(text) }
    }
    fn between(&mut self) -> Res<()> {
        let from = self.1.levels.iter().position(|l| l.len() > 1).expect("two chains");
        let h = self.1.levels[from - 1][0].grid.h();
        let to: Vec<[f64; 3]> = self.1.levels.last().expect("levels").iter().map(|b| [b.origin[0] + h, b.origin[1] - h, b.origin[2]]).collect();
        match self.0.follow(&mut self.1, from, FollowTarget::Punctures(&to)).map_err(text)? {
            true => Ok(()),
            false => Err("the boxes did not move on the card".into()),
        }
    }
    fn values(&mut self) -> Res<Vec<f64>> {
        self.0.download_into(&mut self.1).map_err(text)?;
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
    fn held(&self) -> u64 {
        self.0.held()
    }
}

struct Nested(GpuRefined, Refined);
impl System for Nested {
    fn step(&mut self, dt: f64, by_hand: bool) -> Res<()> {
        let p = Z4cParams::default();
        if by_hand { self.0.step_by_hand(dt, &p, EPS) } else { self.0.step(dt, &p, EPS).map_err(text) }
    }
    fn values(&mut self) -> Res<Vec<f64>> {
        self.0.download_into(&mut self.1).map_err(text)?;
        Ok(self.1.levels.iter().flat_map(|g| g.raw()).copied().collect())
    }
    fn wait(&self) -> Res<()> {
        Ok(()) // (not timed; `values` waits)
    }
    fn held(&self) -> u64 {
        self.0.held()
    }
}

struct One(GpuZ4c, usize);
impl System for One {
    fn step(&mut self, dt: f64, by_hand: bool) -> Res<()> {
        let p = Z4cParams::default();
        if by_hand { self.0.step_by_hand(dt, &p, EPS) } else { self.0.step_rk4(dt, &p, EPS).map_err(text) }
    }
    fn values(&mut self) -> Res<Vec<f64>> {
        let mut v = vec![0.0; self.1];
        self.0.download_state(&mut v).map_err(text)?;
        Ok(v)
    }
    fn wait(&self) -> Res<()> {
        self.0.synchronize()
    }
    fn held(&self) -> u64 {
        self.0.held()
    }
}

struct Periodic(GpuPeriodic, usize);
impl System for Periodic {
    fn step(&mut self, dt: f64, by_hand: bool) -> Res<()> {
        if by_hand { self.0.step_by_hand(dt, 0.0) } else { self.0.step(dt, 0.0) }
    }
    fn values(&mut self) -> Res<Vec<f64>> {
        let mut v = vec![0.0; self.1];
        self.0.download(&mut v)?;
        Ok(v)
    }
    fn wait(&self) -> Res<()> {
        self.0.synchronize()
    }
    fn held(&self) -> u64 {
        self.0.held()
    }
}

struct Harmonic(GpuGhTree, GhTree);
impl System for Harmonic {
    fn step(&mut self, dt: f64, by_hand: bool) -> Res<()> {
        if by_hand { self.0.step_by_hand(dt) } else { self.0.step(dt) }
    }
    fn between(&mut self) -> Res<()> {
        self.0.download(&mut self.1)?;
        self.1.follow_target(1, [0.4, 0.0, 0.0])?;
        self.0.upload(&self.1)
    }
    fn values(&mut self) -> Res<Vec<f64>> {
        self.0.download(&mut self.1)?;
        let mut v = Vec::new();
        for b in self.1.levels.iter().flatten() {
            v.extend_from_slice(b.grid.raw());
            v.extend_from_slice(b.older().unwrap_or(&[]));
        }
        Ok(v)
    }
    fn wait(&self) -> Res<()> {
        self.0.synchronize()
    }
    fn held(&self) -> u64 {
        self.0.held()
    }
}

struct HarmonicGrid(GpuGhGrid, GhGrid);
impl System for HarmonicGrid {
    fn step(&mut self, dt: f64, by_hand: bool) -> Res<()> {
        if by_hand { self.0.step_by_hand(dt) } else { self.0.step(dt) }
    }
    fn values(&mut self) -> Res<Vec<f64>> {
        self.0.download(&mut self.1)?;
        Ok(self.1.raw().to_vec())
    }
    fn wait(&self) -> Res<()> {
        Ok(()) // (not timed; `values` waits)
    }
    fn held(&self) -> u64 {
        self.0.held()
    }
}

/// A smooth spacetime near flat space without symmetry.
fn pulse(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
    let r2a = (x[0] + 3.25).powi(2) + x[1] * x[1] + x[2] * x[2];
    let r2b = (x[0] - 3.25).powi(2) + x[1] * x[1] + 0.5 * x[2] * x[2];
    let a = 1.0 + 0.05 * (-r2a).exp() + 0.03 * (-r2b).exp();
    ([1.0 + 0.01 * (-r2a).exp(), 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], a, [0.02 * (-r2b).exp(), 0.01 * (-r2a).exp(), 0.0])
}

fn hole() -> KerrSchild {
    KerrSchild { mass: 1.0, spin: 0.0, position: [0.05, 0.0, 0.0], velocity: [0.1, 0.0, 0.0] }
}

/// The boxes of a binary: common ones, then a chain around each of two objects.
fn tree(quick: bool) -> Res<Box<dyn System>> {
    let (common, chain, h, levels, from, x) = if quick { (33, 17, 0.8, 3, 1, 4.8) } else { (81, 45, 2.0, 7, 4, 3.25) };
    let mut t = RefinedTree::new(RefinedTree::puncture_layout(common, chain, h, levels, from, [0.0; 3], &[[-x, 0.0, 0.0], [x, 0.0, 0.0]])).map_err(text)?;
    t.levels[0][0].grid.set_radpower(Some(1.0));
    t.fill_from_adm(pulse);
    Ok(Box::new(Tree(GpuRefinedTree::new(&t).map_err(text)?, t)))
}

fn nested(quick: bool) -> Res<Box<dyn System>> {
    let n = if quick { 25 } else { 65 };
    let mut levels = nested_cubes(n, 16.0 / (n - 1) as f64, 3);
    levels[0].set_radpower(Some(1.0));
    let mut r = Refined::new(levels);
    r.fill_from_adm(pulse);
    Ok(Box::new(Nested(GpuRefined::new(&r).map_err(text)?, r)))
}

fn one_grid(quick: bool) -> Res<Box<dyn System>> {
    let n = if quick { 33 } else { 161 };
    let mut g = Z4cGrid::new(n, 16.0 / (n - 1) as f64, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(pulse);
    let mut z = GpuZ4c::with_storage(n, g.h(), Z4C_FIELDS, g.raw(), Storage::Rk4).map_err(text)?;
    z.set_radpower(Some(1.0)).map_err(text)?;
    Ok(Box::new(One(z, g.raw().len())))
}

fn periodic(quick: bool) -> Res<Box<dyn System>> {
    let n = if quick { 24 } else { 128 };
    let mut g = Z4cGrid::new(n, 16.0 / n as f64, Z4cBoundary::Periodic);
    g.fill_from_adm(pulse);
    Ok(Box::new(Periodic(GpuPeriodic::of_grid(&g, Z4cParams::default(), EPS)?, g.raw().len())))
}

fn harmonic(quick: bool) -> Res<Box<dyn System>> {
    let (n, h) = if quick { (33, 0.8) } else { (81, 0.4) };
    let ks = hole();
    let mut t = GhTree::nested(n, h, 3, [0.0; 3], GhBoundary::Radiative)?;
    t.fill(|x| data::fields(&ks, 0.0, x));
    t.set_excision(Some(Excision::sphere(ks.position, 1.3)))?;
    let p = GhParams { gamma0: 0.5, velocity: ks.velocity, ..GhParams::default() };
    Ok(Box::new(Harmonic(GpuGhTree::new(&t, &p, EPS)?, t)))
}

fn harmonic_grid(quick: bool) -> Res<Box<dyn System>> {
    let (n, h) = if quick { (25, 0.3) } else { (65, 0.12) };
    let ks = hole();
    let mut g = GhGrid::new(n, h, GhBoundary::Radiative, [0.0; 3]);
    g.fill(|x| data::fields(&ks, 0.0, x));
    g.set_excision(Some(Excision::sphere(ks.position, 1.2)))?;
    let p = GhParams { gamma0: 1.0, mu_l: 0.2, mu_s: 0.3, exponent: 0.5, velocity: ks.velocity };
    Ok(Box::new(HarmonicGrid(GpuGhGrid::new(&g, &p, EPS)?, g)))
}

struct Case {
    name: &'static str,
    make: fn(bool) -> Res<Box<dyn System>>,
    /// The step of the comparison (full size, quick).
    dt: [f64; 2],
    timed: bool,
}

/// The bytes held on the card after two steps.
struct Held {
    /// From the driver's figure of the card's free memory.
    driver: i64,
    /// The arrays' own, added up.
    arrays: u64,
}

/// What the emulated card has given out to this program: its own exact count, to test the sum of the arrays.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn given_out() -> Option<u64> {
    Some(device::card_bytes(0).0)
}
#[cfg(not(all(feature = "emulate", not(feature = "hip"))))]
fn given_out() -> Option<u64> {
    None
}

/// Two steps in one of the two ways, and what they leave on the card.
fn two_steps(c: &Case, gpu: &Gpu, quick: bool, by_hand: bool) -> Res<(Box<dyn System>, Held)> {
    let free = || -> Res<i64> {
        gpu.ctx.default_stream().synchronize().map_err(|e| format!("{e:?}"))?;
        Ok(gpu.ctx.mem_get_info().map_err(|e| format!("{e:?}"))?.0 as i64)
    };
    let (before, given) = (free()?, given_out());
    let mut s = (c.make)(quick)?;
    let dt = c.dt[quick as usize];
    s.step(dt, by_hand)?;
    s.step(dt, by_hand)?;
    s.wait()?;
    let held = Held { driver: before - free()?, arrays: s.held() };
    if let (Some(before), Some(after)) = (given, given_out()) {
        if after - before != held.arrays {
            return Err(format!("{}: the arrays add up to {} bytes, the emulated card has given out {}", c.name, held.arrays, after - before));
        }
    }
    Ok((s, held))
}

/// Four steps in one of the two ways, with [`System::between`] after the second: every value, and what is held after the second.
fn four_steps(c: &Case, gpu: &Gpu, quick: bool, by_hand: bool) -> Res<(Vec<f64>, Held)> {
    let (mut s, held) = two_steps(c, gpu, quick, by_hand)?;
    let dt = c.dt[quick as usize];
    s.between()?;
    s.step(dt, by_hand)?;
    s.step(dt, by_hand)?;
    Ok((s.values()?, held))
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
fn median(mut v: Vec<f64>) -> [f64; 3] {
    v.sort_by(f64::total_cmp);
    let n = v.len();
    let reach = (0.98 * (n as f64).sqrt()).ceil() as usize;
    let middle = 0.5 * (v[(n - 1) / 2] + v[n / 2]);
    [middle, v[(n / 2).saturating_sub(reach)], v[(n / 2 + reach).min(n - 1)]]
}

fn main() -> Res<()> {
    let begun = Instant::now();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let quick = args.iter().any(|a| a == "quick");
    let seconds = args.iter().find_map(|a| a.parse::<f64>().ok()).unwrap_or(20.0);
    let only = args.iter().find(|a| *a != "quick" && a.parse::<f64>().is_err());
    let cases = [
        Case { name: "Z4c tree, two chains of boxes", make: tree, dt: [0.25, 0.2], timed: true },
        Case { name: "Z4c nested boxes", make: nested, dt: [0.06, 0.15], timed: false },
        Case { name: "Z4c, one grid", make: one_grid, dt: [0.025, 0.12], timed: true },
        Case { name: "Z4c, one periodic grid", make: periodic, dt: [0.03, 0.15], timed: true },
        Case { name: "harmonic tree with a black hole", make: harmonic, dt: [0.1, 0.2], timed: true },
        Case { name: "harmonic, one grid", make: harmonic_grid, dt: [0.03, 0.075], timed: false },
    ];
    let gpu = Gpu::open(0)?;
    println!("{}, {}; whole steps, both ways in turns on the same boxes, {seconds} s per case\n", device::card_name(&gpu.ctx).1, device::BACKEND);
    println!("| case | values compared | that differ | arrays by hand, bytes | from the list | driver's figure by hand, MB | from the list | the same, list first: by hand | from the list | step by hand, ms | ratio list/by hand | 95 % interval | pairs |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|");
    let (mut differ, mut slow, mut more, mut more_arrays, mut ran) = (0, Vec::new(), Vec::new(), Vec::new(), 0);
    for c in cases.iter().filter(|c| only.is_none_or(|o| c.name.contains(o.as_str()))) {
        ran += 1;
        let (a, held_by_hand) = four_steps(c, &gpu, quick, true)?;
        let (b, held) = four_steps(c, &gpu, quick, false)?;
        // (that something was computed)
        if a.len() != b.len() || !a.iter().all(|x| x.is_finite()) {
            return Err(format!("{}: the comparison has {} and {} values, or some are not finite", c.name, a.len(), b.len()));
        }
        let wrong = a.iter().zip(&b).filter(|(a, b)| a.to_bits() != b.to_bits()).count();
        differ += wrong;
        let values = a.len();
        // (a driver takes memory in blocks of up to 2 MB)
        if held.driver > held_by_hand.driver + (2 << 20) {
            more.push(c.name);
        }
        if held.arrays > held_by_hand.arrays {
            more_arrays.push(c.name);
        }
        drop((a, b));
        // (the driver's figure once more, the list first: does it depend on what ran before?)
        let list_first = two_steps(c, &gpu, quick, false)?.1.driver;
        let by_hand_second = two_steps(c, &gpu, quick, true)?.1.driver;
        let mb = |b: i64| b as f64 / 1e6;
        print!("| {} | {values} | {wrong} | {} | {} | {:.0} | {:.0} | {:.0} | {:.0} |", c.name, held_by_hand.arrays, held.arrays, mb(held_by_hand.driver), mb(held.driver), mb(by_hand_second), mb(list_first));
        std::io::stdout().flush().map_err(|e| e.to_string())?;
        if !c.timed {
            println!(" not timed | | | |");
            continue;
        }
        let mut s = (c.make)(quick)?;
        // both ways once, so that every buffer is there and every kernel has run
        for by_hand in [true, false, true, false] {
            time(&mut *s, 1, by_hand)?;
        }
        let steps = ((0.1 / time(&mut *s, 1, true)?).ceil() as usize).max(1);
        let (mut ratios, mut by_hand) = (Vec::new(), Vec::new());
        let start = Instant::now();
        while ratios.len() < 6 || ratios.len() % 2 == 1 || start.elapsed().as_secs_f64() < seconds {
            // by hand first, then the list first, and so on
            let first = ratios.len() % 2 == 0;
            let one = time(&mut *s, steps, first)?;
            let two = time(&mut *s, steps, !first)?;
            let (hand, list) = if first { (one, two) } else { (two, one) };
            ratios.push(list / hand);
            by_hand.push(hand);
        }
        let pairs = ratios.len();
        let [ratio, low, high] = median(ratios);
        if ratio > LIMIT {
            slow.push(c.name);
        }
        let unsure = if low <= LIMIT && LIMIT <= high { " (contains the limit: measure longer)" } else { "" };
        println!(" {:.2} | {ratio:.4} | {low:.4}–{high:.4}{unsure} | {pairs} |", 1e3 * median(by_hand)[0]);
    }
    if ran == 0 {
        return Err("no case has that in its name".into());
    }
    let met = |wrong: &[&str]| if wrong.is_empty() { "met".into() } else { format!("NOT met: {}", wrong.join("; ")) };
    println!("\nC1, no value differs: {}", if differ == 0 { "met".into() } else { format!("NOT met: {differ} values") });
    println!("C3, the ratio of the times at most {LIMIT}: {}", met(&slow));
    println!("C4, not more memory held by the driver's figure (first reading): {}", met(&more));
    println!("C4b, not more bytes in the program's own arrays: {}", met(&more_arrays));
    println!("{:.0} s in all", begun.elapsed().as_secs_f64());
    if differ > 0 { Err(format!("{differ} values differ")) } else { Ok(()) }
}
