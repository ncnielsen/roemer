//! How long a coarse step of a black-hole binary takes, phase by phase, on one card's tree and in blocks on one or more
//! cards: short segments from which `benchmarks/tools/decomposition_time.py` works out whole runs (`plan_multi_gpu.md`, 4a, 4m).
//!
//! ```sh
//! cargo run --release -p numerical-relativity-gpu --example decomposition_speed -- --layout R1 --phases all --out times.jsonl
//! ```
//!
//! | Option | Meaning |
//! |---|---|
//! | `--layout R1`, `A`, `B` | R1 at M/32; the same with 3 more levels; at M/64 with 2 more (`tiny`: to try the program) |
//! | `--phases all`, `0,2` | phases by their number of merged levels |
//! | `--paths one,blocks` | one card's tree; the tree in blocks (default: both, the first only with one card) |
//! | `--cards 1` | cards for the blocks |
//! | `--steps 3` | coarse steps; the first is not counted |
//! | `--no-parts` | without the further step in which every part is waited for |
//! | `--estimate` | print memory and calculated times only; needs no card |
//! | `--machine NUMBERS.toml` | with `--estimate`: calculated with these numbers (`[device] machine`), not the saved RTX 4090's |
//! | `--commit`, `--out` | noted in the results; the file they are added to (default: printed) |
//!
//! Every layout and path gives a line `"kind": "layout"` and, per level and card, lines `"kind": "level"`. One that does not
//! fit is refused before anything is allocated, with a line that says so. The data are two black holes at rest
//! (Brill–Lindquist) with a small constant shift: a speed measurement, not physics.

#[path = "shared/layouts.rs"]
mod layouts;

use layouts::{Layout, LAYOUTS};
use numerical_relativity::initial_data::punctures::{brill_lindquist, staggered, InitialLapse, Puncture};
use numerical_relativity::mesh::refinement_tree::{Cube, RefinedTree};
use numerical_relativity::run::machine::Machine as Set;
use numerical_relativity::run::runner::RefinedStepper;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::multi::layout::LevelPlan;
use numerical_relativity_gpu::multi::machine::{Layer, Machine};
use numerical_relativity_gpu::multi::parts::{blocked_step, loads, one_card_step, Clock, Load};
use numerical_relativity_gpu::multi::{memory, planner, run, BlockedTree, Options};
use numerical_relativity_gpu::{device, Gpu, GpuRefinedTree};
use std::io::Write;
use std::time::Instant;

type Res<T> = Result<T, String>;
const FIELDS: usize = 22;
/// Kreiss–Oliger dissipation and Courant factor: the defaults of a run file, as in R1.
const EPS: f64 = 0.1;
const COURANT: f64 = 0.25;
/// The tree on the processor.
fn tree(boxes: &[Vec<Cube>], holes: [[f64; 3]; 2]) -> Res<RefinedTree> {
    let grid = |c: &Cube| (Z4cGrid::new(c.n, c.h, Z4cBoundary::Sommerfeld), c.origin);
    let mut t = RefinedTree::new(boxes.iter().map(|l| l.iter().map(grid).collect()).collect())?;
    let sizes = |t: &RefinedTree| t.levels.iter().map(|l| l.iter().map(|b| b.grid.n()).collect::<Vec<_>>()).collect::<Vec<_>>();
    if sizes(&t) != boxes.iter().map(|l| l.iter().map(|c| c.n).collect::<Vec<_>>()).collect::<Vec<_>>() {
        return Err(format!("the boxes merged unasked: {:?}", sizes(&t)));
    }
    t.levels[0][0].grid.set_radpower(Some(1.0));
    let finest = boxes[boxes.len() - 1][0].h;
    let data = brill_lindquist(holes.iter().map(|&x| Puncture { mass: 0.5, position: staggered(x, finest) }).collect(), InitialLapse::PreCollapsed);
    // (a shift of exactly zero would skip the advection)
    t.fill_from_adm(|x| {
        let (g, k, lapse, _) = data(x);
        (g, k, lapse, [0.01, -0.01, 0.005])
    });
    Ok(t)
}

/// Bytes [`GpuRefinedTree`] holds once it has stepped: seven states per box (one of its parent's size) less the coarsest's,
/// the outer weights, and the coarsest level's faces (counted from the code).
fn one_card_bytes(plans: &[LevelPlan]) -> u64 {
    let mut values = FIELDS * 6 * (plans[0].boxes[0].n - 6).pow(2);
    for (l, p) in plans.iter().enumerate() {
        for b in &p.boxes {
            values += (6 * FIELDS + 1) * b.n.pow(3) + if l > 0 { FIELDS * plans[l - 1].boxes[b.parent].n.pow(3) } else { 0 };
        }
    }
    8 * values as u64
}

/// What this program holds on the processor: the tree, and a box twice while it is sent.
fn processor_bytes(plans: &[LevelPlan]) -> u64 {
    let points = plans.iter().flat_map(|p| &p.boxes).map(|b| b.n.pow(3));
    (8 * FIELDS * (points.clone().sum::<usize>() + 2 * points.max().unwrap_or(0))) as u64
}

/// A number of kB from a file of /proc, in bytes.
fn kernel_says(file: &str, key: &str) -> Option<u64> {
    let text = std::fs::read_to_string(file).ok()?;
    let line = text.lines().find_map(|l| l.strip_prefix(key)?.strip_prefix(':').map(String::from))?;
    Some(1024 * line.split_whitespace().next()?.parse::<u64>().ok()?)
}

fn gb(bytes: u64) -> String {
    format!("{:.2} GB", bytes as f64 / 1e9)
}

/// Why a path that needs `need` bytes on each card does not fit into `free` and the processor's memory; None if it does.
fn refusal(need: &[u64], free: &[u64], processor: u64, available: Option<u64>) -> Option<String> {
    // the driver hands out memory in pieces: 2 % and the kernels' code beside the arrays
    let with_margin = |n: u64| n + n / 50 + 100_000_000;
    if let Some(c) = (0..need.len()).find(|&c| with_margin(need[c]) > free[c]) {
        return Some(format!("it needs {} on card {c} and {} are free there", gb(with_margin(need[c])), gb(free[c])));
    }
    available.filter(|&a| processor + processor / 20 > a).map(|a| format!("it needs {} of the processor's memory and {} are available", gb(processor), gb(a)))
}

/// A tree that steps on cards.
trait Timed: RefinedStepper {
    fn wait(&self) -> Res<()>;
    /// How its levels are cut, with the numbers measured at its start (None: not in blocks).
    fn cut(&self) -> Option<(Vec<LevelPlan>, f64)> {
        None
    }
    /// A coarse step, every part waited for.
    fn in_parts(&mut self, clock: &mut Clock, dt: f64, p: &Z4cParams) -> Res<()>;
}

impl Timed for GpuRefinedTree {
    fn wait(&self) -> Res<()> {
        self.synchronize()
    }
    fn in_parts(&mut self, clock: &mut Clock, dt: f64, p: &Z4cParams) -> Res<()> {
        one_card_step(self, clock, dt, p, EPS)
    }
}

impl Timed for BlockedTree {
    fn wait(&self) -> Res<()> {
        self.synchronize()
    }
    fn cut(&self) -> Option<(Vec<LevelPlan>, f64)> {
        Some((self.plans(), self.predicted_step()))
    }
    fn in_parts(&mut self, clock: &mut Clock, dt: f64, p: &Z4cParams) -> Res<()> {
        blocked_step(self, clock, dt, p, EPS)
    }
}

/// What the steps of one path gave.
struct Measured {
    set_up: f64,
    steps: Vec<f64>,
    shift: f64,
    clock: Option<Clock>,
    /// Bytes the driver counts on each card since before the tree was made.
    held: Vec<u64>,
    /// Of the state after the steps, every bit of it; whether all of it is finite.
    digest: u64,
    finite: bool,
    cut: Option<(Vec<LevelPlan>, f64)>,
}

/// FNV-1a over the bits of every value.
fn digest(t: &RefinedTree) -> (u64, bool) {
    let mut d = (0xcbf29ce484222325u64, true);
    for v in t.levels.iter().flatten().flat_map(|b| b.grid.raw()) {
        d = ((d.0 ^ v.to_bits()).wrapping_mul(0x100000001b3), d.1 && v.is_finite());
    }
    d
}

fn measure<T: Timed>(make: impl FnOnce(&RefinedTree) -> Res<T>, t: &mut RefinedTree, dt: f64, steps: usize, parts: bool, cards: &[Gpu]) -> Res<Measured> {
    let p = Z4cParams::default();
    let e = |e: numerical_relativity::Error| e.to_string();
    let before = free(cards)?;
    let start = Instant::now();
    let mut g = make(t)?;
    g.wait()?;
    let set_up = start.elapsed().as_secs_f64();
    let mut seconds = Vec::new();
    for _ in 0..steps {
        let start = Instant::now();
        g.step(dt, &p, EPS).map_err(e)?;
        g.wait()?;
        seconds.push(start.elapsed().as_secs_f64());
    }
    let held = before.iter().zip(free(cards)?).map(|(b, a)| b.saturating_sub(a)).collect();
    // a run reads the shift after every coarse step, to move its boxes
    let start = Instant::now();
    g.download_shift(t).map_err(e)?;
    let shift = start.elapsed().as_secs_f64();
    for l in 0..t.levels.len() {
        g.download_level(l, t).map_err(e)?;
    }
    let (digest, finite) = digest(t);
    let (mut clock, cut) = (None, g.cut());
    if parts {
        g.wait()?;
        g.in_parts(clock.insert(Clock::default()), dt, &p)?;
    }
    Ok(Measured { set_up, steps: seconds, shift, clock, held, digest, finite, cut })
}

fn free(cards: &[Gpu]) -> Res<Vec<u64>> {
    cards.iter().map(|c| c.ctx.mem_get_info().map(|m| m.0 as u64).map_err(|e| format!("{e:?}"))).collect()
}

/// `"key": value` pairs as one JSON object.
#[derive(Default)]
struct Line(Vec<String>);

impl Line {
    fn raw(mut self, key: &str, value: impl std::fmt::Display) -> Self {
        self.0.push(format!("\"{key}\": {value}"));
        self
    }
    fn text(self, key: &str, value: &str) -> Self {
        let clean: String = value.chars().map(|c| if c == '"' || c == '\\' || c.is_control() { '\'' } else { c }).collect();
        self.raw(key, format!("\"{clean}\""))
    }
    fn list<T: std::fmt::Display>(self, key: &str, values: impl IntoIterator<Item = T>) -> Self {
        let all: Vec<String> = values.into_iter().map(|v| v.to_string()).collect();
        self.raw(key, format!("[{}]", all.join(", ")))
    }
    fn json(&self) -> String {
        format!("{{{}}}", self.0.join(", "))
    }
}

struct Args {
    layout: &'static Layout,
    phases: Vec<usize>,
    one: bool,
    blocks: bool,
    cards: usize,
    steps: usize,
    parts: bool,
    estimate: bool,
    machine: Option<String>,
    commit: String,
    out: Option<String>,
}

fn args(mut given: impl Iterator<Item = String>) -> Res<Args> {
    let mut a = Args { layout: &LAYOUTS[0], phases: Vec::new(), one: true, blocks: true, cards: 1, steps: 3, parts: true, estimate: false, machine: None, commit: "unknown".into(), out: None };
    let (mut phases, mut paths) = ("all".to_string(), None);
    while let Some(key) = given.next() {
        let mut value = || given.next().ok_or(format!("{key} needs a value"));
        let number = |v: String| v.parse::<usize>().map_err(|_| format!("{v} is not a number"));
        match key.as_str() {
            "--layout" => {
                let name = value()?;
                a.layout = LAYOUTS.iter().find(|l| l.name == name).ok_or(format!("no layout {name}: R1, A, B or tiny"))?;
            }
            "--phases" => phases = value()?,
            "--paths" => paths = Some(value()?),
            "--cards" => a.cards = number(value()?)?.max(1),
            "--steps" => a.steps = number(value()?)?,
            "--no-parts" => a.parts = false,
            "--estimate" => a.estimate = true,
            "--machine" => a.machine = Some(value()?),
            "--commit" => a.commit = value()?,
            "--out" => a.out = Some(value()?),
            _ => return Err(format!("unknown option {key} (see the head of gpu/examples/decomposition_speed.rs)")),
        }
    }
    if a.steps < 2 {
        return Err("--steps: at least 2, since the first is not counted".into());
    }
    a.phases = if phases == "all" { (0..a.layout.phases()).collect() } else { phases.split(',').map(|p| p.parse().map_err(|_| format!("--phases: {p}"))).collect::<Res<_>>()? };
    if let Some(p) = a.phases.iter().find(|p| **p >= a.layout.phases()) {
        return Err(format!("layout {} has the phases 0 to {}, not {p}", a.layout.name, a.layout.phases() - 1));
    }
    // (one card's tree says nothing about several)
    let paths = paths.unwrap_or(if a.cards == 1 { "one,blocks".into() } else { "blocks".into() });
    (a.one, a.blocks) = (paths.split(',').any(|p| p == "one"), paths.split(',').any(|p| p == "blocks"));
    if paths.split(',').any(|p| p != "one" && p != "blocks") {
        return Err(format!("--paths {paths}: one, blocks or one,blocks"));
    }
    Ok(a)
}

/// The lines of one layout and path.
struct Results<'a> {
    a: &'a Args,
    merged: usize,
    path: &'static str,
    names: &'a [String],
    plans: &'a [LevelPlan],
    loads: &'a [Vec<Load>],
    need: &'a [u64],
}

impl Results<'_> {
    fn head(&self, kind: &str) -> Line {
        let cards = if self.path == "blocks" { self.a.cards } else { 1 };
        Line::default().text("kind", kind).text("layout", self.a.layout.name).raw("merged", self.merged).text("path", self.path).raw("cards", cards)
    }

    fn not_run(&self, how: &str, why: &str) -> String {
        self.head("layout").text(how, why).list("memory_estimated", self.need).json()
    }

    fn lines(&self, m: &Measured) -> Vec<String> {
        let (h0, dt) = (self.a.layout.h0, COURANT * self.a.layout.h0);
        let names = self.names.iter().map(|n| format!("\"{}\"", n.replace(['"', '\\'], "'")));
        let points: usize = self.plans.iter().flat_map(|p| &p.boxes).map(|b| b.n.pow(3)).sum();
        let work: usize = self.plans.iter().enumerate().map(|(l, p)| p.boxes.iter().map(|b| b.n.pow(3)).sum::<usize>() << l).sum();
        let counted = m.steps[1..].iter().sum::<f64>() / (m.steps.len() - 1) as f64;
        let mut whole = self.head("layout").list("card_names", names).text("version", env!("CARGO_PKG_VERSION")).text("commit", &self.a.commit).text("backend", device::BACKEND);
        whole = whole.raw("spacing", h0).raw("finest", h0 / (1u64 << (self.plans.len() - 1)) as f64).raw("points", points).raw("point_steps", work).raw("coarse_step_M", dt);
        whole = whole.list("step_s", &m.steps).raw("counted_s", counted).raw("s_per_M", counted / dt).raw("ns_per_point_stage", 1e9 * counted / (4 * work) as f64);
        whole = whole.raw("set_up_s", m.set_up).raw("shift_download_s", m.shift).list("memory_estimated", self.need).list("memory_driver", &m.held);
        for (key, of) in [("processor_memory", "VmRSS"), ("processor_memory_peak", "VmHWM")] {
            whole = whole.raw(key, kernel_says("/proc/self/status", of).map_or("null".into(), |b| b.to_string()));
        }
        whole = whole.text("digest", &format!("{:016x}", m.digest)).raw("finite", m.finite);
        if let Some((_, predicted)) = &m.cut {
            whole = whole.raw("predicted_step_s", predicted);
        }
        let mut lines = vec![whole.json()];
        // (by the saved numbers of an RTX 4090; the prediction above by those measured)
        let calculated = planner::step(self.plans, &Machine::of_saved(FIELDS, if self.path == "blocks" { self.a.cards } else { 1 }));
        for (l, (plan, loads)) in self.plans.iter().zip(self.loads).enumerate() {
            for (card, load) in loads.iter().enumerate().take(if self.path == "blocks" { self.a.cards } else { 1 }) {
                let mut line = self.head("level").raw("card", card).raw("level", l).raw("spacing", plan.boxes[0].h).raw("steps", 1usize << l);
                line = line.list("boxes", plan.boxes.iter().map(|b| b.n)).raw("points", load.points);
                if self.path == "blocks" {
                    line = line.raw("blocks", load.blocks).raw("in_pieces", plan.in_pieces);
                    line = line.raw("halo_messages", load.halo_messages).raw("halo_bytes", load.halo_bytes).raw("parent_messages", load.parent_messages).raw("parent_bytes", load.parent_bytes);
                    line = line.raw("calculated_s", calculated[l].all());
                }
                if let Some(clock) = &m.clock {
                    let parts = clock.0.iter().filter(|p| p.level == l).fold(Line::default(), |line, p| line.raw(p.name, p.seconds));
                    line = line.raw("parts_s", parts.json());
                }
                lines.push(line.json());
            }
        }
        lines
    }
}

/// The numbers of a file for the first `cards` cards in it.
fn given(file: &str, cards: usize) -> Res<Machine> {
    let mut set = Set::from_text(&std::fs::read_to_string(file).map_err(|e| format!("{file}: {e}"))?, file)?;
    set.cards.truncate(cards);
    let names: Vec<(usize, String)> = set.cards.iter().map(|c| (c.computer, c.name.clone().unwrap_or_default())).collect();
    if names.len() < cards {
        return Err(format!("{file} has {} cards, not {cards}", names.len()));
    }
    Machine::complete(FIELDS, &names, &[Layer::new(file, set)])
}

fn main() -> Res<()> {
    let a = args(std::env::args().skip(1))?;
    let mut write = |line: String| -> Res<()> {
        match &a.out {
            Some(path) => std::fs::OpenOptions::new().create(true).append(true).open(path).and_then(|mut f| writeln!(f, "{line}")).map_err(|e| format!("{path}: {e}")),
            None => {
                println!("{line}");
                Ok(())
            }
        }
    };
    if !a.estimate && !device::available() {
        return Err(format!("no card for {} here (--estimate needs none)", device::BACKEND));
    }
    let cards = if a.estimate { Vec::new() } else { (0..a.cards).map(Gpu::open).collect::<Res<Vec<_>>>()? };
    let names: Vec<String> = cards.iter().map(|c| device::card_name(&c.ctx).1).collect();
    let given = a.machine.as_ref().map(|file| given(file, a.cards)).transpose()?;
    let dt = COURANT * a.layout.h0;
    let mut failed = false;
    for &merged in &a.phases {
        let (boxes, holes) = a.layout.boxes(merged);
        let plans = run::plan(&boxes, None, a.cards);
        let (one, blocks) = (vec![one_card_bytes(&plans)], memory::bytes(&plans, FIELDS, true, a.cards)?);
        let sizes: Vec<String> = plans.iter().map(|p| p.boxes.iter().map(|b| b.n.to_string()).collect::<Vec<_>>().join(" + ")).collect();
        println!("{} with {merged} merged levels: boxes of {} points per side", a.layout.name, sizes.join(", "));
        let step = planner::step_time(&plans, &Machine::of_saved(FIELDS, a.cards));
        println!("  calculated for blocks on {} RTX 4090: {step:.1} s per coarse step, {:.1} s per M", a.cards, step / dt);
        if let Some(m) = &given {
            let step: f64 = run::forecast(&boxes, m)?.seconds.iter().sum();
            println!("  calculated with {}: {step:.3} s per coarse step, {:.2} s per M", a.machine.as_deref().unwrap_or_default(), step / dt);
        }
        let need: Vec<String> = blocks.iter().map(|&b| gb(b)).collect();
        println!("  memory: {} for one card's tree, {} in blocks, {} on the processor", gb(one[0]), need.join(" + "), gb(processor_bytes(&plans)));
        if a.estimate {
            continue;
        }
        let load = loads(&plans, FIELDS, a.cards)?;
        let mut digests = Vec::new();
        for (path, need) in [("one", &one), ("blocks", &blocks)].into_iter().filter(|p| if p.0 == "one" { a.one } else { a.blocks }) {
            let results = Results { a: &a, merged, path, names: &names[..need.len()], plans: &plans, loads: &load, need };
            if let Some(why) = refusal(need, &free(&cards)?, processor_bytes(&plans), kernel_says("/proc/meminfo", "MemAvailable")) {
                println!("  {path}: refused, {why}");
                write(results.not_run("refused", &why))?;
                continue;
            }
            // (made again for each path: the first leaves its last state in it)
            let mut t = tree(&boxes, holes)?;
            let measured = if path == "one" {
                measure(|t| GpuRefinedTree::new(t).map_err(|e| e.to_string()), &mut t, dt, a.steps, a.parts, &cards[..1])
            } else {
                let make = |t: &RefinedTree| BlockedTree::new(t, (0..a.cards).map(Gpu::open).collect::<Res<Vec<_>>>()?, Options::default());
                measure(make, &mut t, dt, a.steps, a.parts, &cards)
            };
            match measured {
                Ok(m) => {
                    // (what was measured may be cut otherwise than what was calculated with the saved numbers)
                    let (plans, load) = match &m.cut {
                        Some((plans, _)) => (&plans[..], &loads(plans, FIELDS, a.cards)?),
                        None => (&plans[..], &load),
                    };
                    let results = Results { plans, loads: load, ..results };
                    let steps: Vec<String> = m.steps.iter().map(|s| format!("{s:.3}")).collect();
                    println!("  {path}: coarse steps of {} s (the first not counted), set up in {:.1} s{}", steps.join(", "), m.set_up, if m.finite { "" } else { "; NOT FINITE at the end" });
                    results.lines(&m).into_iter().try_for_each(&mut write)?;
                    digests.push(m.digest);
                }
                Err(why) => {
                    println!("  {path}: failed, {why}");
                    write(results.not_run("failed", &why))?;
                    failed = true;
                }
            }
        }
        if let [x, y] = digests[..] {
            println!("  the two paths' states are {}", if x == y { "identical in every bit" } else { "DIFFERENT" });
            failed |= x != y;
        }
    }
    if failed { Err("a layout failed or the two paths differ (see above)".into()) } else { Ok(()) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use layouts::COMMON;
    use numerical_relativity::mesh::refinement_tree::Cube;

    /// The boxes' sizes are those of `benchmarks/tools/domain_decomposition_model.py`, and the tree takes them as they are.
    #[test]
    fn boxes_are_those_of_the_calculation() {
        for (layout, merged_side) in LAYOUTS.iter().zip([97, 97, 193, 45]) {
            for merged in 0..layout.phases() {
                let (boxes, _) = layout.boxes(merged);
                let sides: Vec<Vec<usize>> = boxes.iter().map(|l| l.iter().map(|c| c.n).collect()).collect();
                let expected: Vec<Vec<usize>> = (0..layout.levels).map(|l| if l < COMMON { vec![layout.points] } else if l < COMMON + merged { vec![merged_side] } else { vec![layout.chain; 2] }).collect();
                assert_eq!(sides, expected, "{} with {merged} merged levels", layout.name);
            }
        }
        // each box lies in one of the level above, with the margin `RefinedTree::new` wants, on its grid, and meets no other
        for (layout, merged) in LAYOUTS.iter().flat_map(|l| (0..l.phases()).map(move |m| (l, m))) {
            for pair in layout.boxes(merged).0.windows(2) {
                for c in &pair[1] {
                    let d = |p: &Cube| -> [f64; 3] { std::array::from_fn(|a| c.origin[a] - p.origin[a]) };
                    let home = pair[0].iter().find(|p| d(p).iter().all(|x| x.abs() + c.half_width() <= p.half_width() - 4.0 * p.h + 1e-12));
                    let home = home.unwrap_or_else(|| panic!("{} with {merged} merged levels: {c:?} fits nowhere", layout.name));
                    assert!(d(home).iter().all(|x| (x / home.h).fract().abs() < 1e-9));
                }
                assert!(pair[1].len() == 1 || !pair[1][0].overlaps(&pair[1][1]));
            }
        }
        let tiny = &LAYOUTS[3];
        for merged in 0..tiny.phases() {
            let (boxes, holes) = tiny.boxes(merged);
            tree(&boxes, holes).unwrap();
        }
    }

    #[test]
    fn what_does_not_fit_is_refused() {
        let gb = 1_000_000_000;
        assert_eq!(refusal(&[10 * gb], &[24 * gb], gb, Some(8 * gb)), None);
        assert!(refusal(&[24 * gb], &[24 * gb], gb, None).unwrap().contains("24.58 GB on card 0"));
        assert!(refusal(&[gb], &[24 * gb], 9 * gb, Some(8 * gb)).unwrap().contains("processor"));
    }

    #[test]
    fn options() {
        let of = |s: &str| args(s.split_whitespace().map(String::from));
        let a = of("--layout A --phases 0,6 --cards 2").unwrap();
        assert_eq!((a.layout.name, a.phases, a.one, a.blocks, a.cards), ("A", vec![0, 6], false, true, 2));
        assert!(of("--layout B --phases 6").is_err() && of("--paths other").is_err() && of("--steps 1").is_err());
    }
}
