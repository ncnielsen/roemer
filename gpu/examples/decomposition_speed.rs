//! How long a coarse step of a black-hole binary, or of a single hole, takes, phase by phase, on one card's tree and in blocks on one or more
//! cards: short segments from which `benchmarks/tools/decomposition_time.py` works out whole runs (`plan_multi_gpu.md`, 4a, 4m).
//!
//! ```sh
//! cargo run --release -p numerical-relativity-gpu --example decomposition_speed -- --layout R1 --phases all --out times.jsonl
//! ```
//!
//! | Option | Meaning |
//! |---|---|
//! | `--layout R1`, `A`, `B` | R1 at M/32; the same with 3 more levels; at M/64 with 2 more (`tiny`: to try the program) |
//! | `--layout C2` | one hole at M/256 whose finest box holds the horizon at first (`C2tiny`: to try the program) |
//! | `--layout D` | a pair at M/256, each horizon in a finest box of its own until the boxes merge (`Dtiny`: to try the program) |
//! | `--phases all`, `0,2` | phases by their number of merged levels |
//! | `--paths one,blocks` | one card's tree; the tree in blocks (default: both, the first only with one card) |
//! | `--cards 1` | cards for the blocks |
//! | `--computers ADDRESS:PORT` | the blocks also on the cards of another computer, where `roemer assist` listens |
//! | `--horizon` | after the steps, what an output of a run costs: the state read back, the horizon found, its spin (both ways) |
//! | `--steps 3` | coarse steps; the first is not counted |
//! | `--copying` | with several cards a further step in which every copy between them is waited for: its seconds and bytes |
//! | `--no-parts` | without the further step in which every part is waited for |
//! | `--estimate` | print memory and calculated times only; needs no card |
//! | `--machine NUMBERS.toml` | with `--estimate`: calculated with these numbers (`[device] machine`), not the saved RTX 4090's |
//! | `--commit`, `--out` | noted in the results; the file they are added to (default: printed) |
//!
//! How the cards copy to each other: `ROEMER_CARD_COPIES` (`numerical_relativity_gpu::multi::Copies`), noted in the results.
//!
//! Every layout and path gives a line `"kind": "layout"` and, per level and card, lines `"kind": "level"`. One that does not
//! fit is refused before anything is allocated, with a line that says so. The data are two black holes at rest
//! (Brill–Lindquist) with a small constant shift: a speed measurement, not physics.

#[path = "shared/layouts.rs"]
mod layouts;

use layouts::{Layout, LAYOUTS};
use numerical_relativity::analysis::horizon::{find_horizon, horizon_akv, horizon_spin, HorizonSettings};
use numerical_relativity::initial_data::punctures::{brill_lindquist, staggered, InitialLapse, Puncture};
use numerical_relativity::mesh::refinement_tree::{Cube, RefinedTree};
use numerical_relativity::run::cards::{Cards, Which};
use numerical_relativity::run::machine::Machine as Set;
use numerical_relativity::run::runner::RefinedStepper;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::multi::layout::LevelPlan;
use numerical_relativity_gpu::multi::machine::{Layer, Machine};
use numerical_relativity_gpu::multi::parts::{blocked_step, loads, one_card_step, Clock, Load};
use numerical_relativity_gpu::multi::pair::Partner;
use numerical_relativity_gpu::multi::{memory, planner, run, BlockedTree, Copies, Copying, Options, Patience};
use numerical_relativity_gpu::{device, Gpu, GpuRefinedTree};
use std::io::Write;
use std::time::Instant;

type Res<T> = Result<T, String>;
const FIELDS: usize = 22;
/// Kreiss–Oliger dissipation and Courant factor: the defaults of a run file, as in R1.
const EPS: f64 = 0.1;
const COURANT: f64 = 0.25;
/// The tree on the processor.
fn tree(boxes: &[Vec<Cube>], holes: &[[f64; 3]]) -> Res<RefinedTree> {
    let grid = |c: &Cube| (Z4cGrid::new(c.n, c.h, Z4cBoundary::Sommerfeld), c.origin);
    let mut t = RefinedTree::new(boxes.iter().map(|l| l.iter().map(grid).collect()).collect())?;
    let sizes = |t: &RefinedTree| t.levels.iter().map(|l| l.iter().map(|b| b.grid.n()).collect::<Vec<_>>()).collect::<Vec<_>>();
    if sizes(&t) != boxes.iter().map(|l| l.iter().map(|c| c.n).collect::<Vec<_>>()).collect::<Vec<_>>() {
        return Err(format!("the boxes merged unasked: {:?}", sizes(&t)));
    }
    t.levels[0][0].grid.set_radpower(Some(1.0));
    let finest = boxes[boxes.len() - 1][0].h;
    let data = brill_lindquist(holes.iter().map(|&x| Puncture { mass: 1.0 / holes.len() as f64, position: staggered(x, finest) }).collect(), InitialLapse::PreCollapsed);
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
    /// The names of all its cards, those of another computer too (None: not in blocks).
    fn cards(&self) -> Option<Vec<String>> {
        None
    }
    /// What the run says of its cards and its plan.
    fn said(&self) -> String {
        String::new()
    }
    /// A coarse step whose copies between cards are timed (None: not in blocks).
    fn copying(&mut self, _dt: f64, _p: &Z4cParams) -> Res<Option<Copying>> {
        Ok(None)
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
    fn cards(&self) -> Option<Vec<String>> {
        Some(self.card_names())
    }
    fn said(&self) -> String {
        self.describe()
    }
    fn copying(&mut self, dt: f64, p: &Z4cParams) -> Res<Option<Copying>> {
        BlockedTree::copying(self, |b| b.step(dt, p, EPS).map_err(|e| e.to_string())).map(Some)
    }
    fn in_parts(&mut self, clock: &mut Clock, dt: f64, p: &Z4cParams) -> Res<()> {
        blocked_step(self, clock, dt, p, EPS)
    }
}

/// What an output with a horizon finder costs a run, in seconds (as its `horizon` observer: `run/systems/vacuum_tree.rs`).
struct Horizon {
    /// The whole state from the cards.
    read: f64,
    find: f64,
    /// The spin with the coordinates' rotations, and with the approximate Killing vector, with the multipoles.
    spin: f64,
    /// The level (from 0) and the spacing of the box it was found in: the finest that holds it.
    level: usize,
    spacing: f64,
    radius: f64,
    mass: f64,
    chi: f64,
}

/// The horizon of the first of `holes`, or the common one of two holes closer than 0.75 (they have one below about 0.77 at t = 0), in the
/// finest box that holds it, once the state has been read. None if none is found.
fn horizon(t: &RefinedTree, holes: &[[f64; 3]]) -> Option<Horizon> {
    let s = HorizonSettings { l_max: 6, n_theta: 14, tol: 1e-7, ..Default::default() };
    let common = holes.len() == 2 && holes[1][0] - holes[0][0] < 0.75;
    let centre = if common { std::array::from_fn(|a| (holes[0][a] + holes[1][a]) / 2.0) } else { holes[0] };
    // (its radius for one hole at t = 0, in these coordinates: half the mass)
    let r = if common { 0.5 } else { 0.5 / holes.len() as f64 };
    for (level, boxes) in t.levels.iter().enumerate().rev() {
        let Some(b) = boxes.iter().find(|b| b.contains(centre)) else { continue };
        let (h, at) = (b.grid.h(), std::array::from_fn(|a| centre[a] - b.origin[a]));
        if (b.grid.n() - 1) as f64 / 2.0 * h < 1.3 * r + 4.0 * h {
            continue;
        }
        let clock = Instant::now();
        let Some(found) = find_horizon(&b.grid, at, 1.3 * r, &s) else { continue };
        let find = clock.elapsed().as_secs_f64();
        let clock = Instant::now();
        let spin = horizon_spin(&b.grid, &found, s.n_theta)?;
        horizon_akv(&b.grid, &found, s.n_theta, s.l_max, 4)?;
        return Some(Horizon { read: 0.0, find, spin: clock.elapsed().as_secs_f64(), level, spacing: h, radius: found.mean_radius, mass: found.irreducible_mass, chi: spin.chi });
    }
    None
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
    cards: Option<Vec<String>>,
    said: String,
    /// The copies of a further step, and the seconds of all of it.
    copying: Option<(Copying, f64)>,
    horizon: Option<Horizon>,
}

/// FNV-1a over the bits of every value.
fn digest(t: &RefinedTree) -> (u64, bool) {
    let mut d = (0xcbf29ce484222325u64, true);
    for v in t.levels.iter().flatten().flat_map(|b| b.grid.raw()) {
        d = ((d.0 ^ v.to_bits()).wrapping_mul(0x100000001b3), d.1 && v.is_finite());
    }
    d
}

fn measure<T: Timed>(make: impl FnOnce(&RefinedTree) -> Res<T>, t: &mut RefinedTree, holes: &[[f64; 3]], a: &Args, parts: bool, cards: &[Gpu]) -> Res<Measured> {
    let (p, dt, steps) = (Z4cParams::default(), COURANT * a.layout.h0, a.steps);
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
    let horizon = if a.horizon {
        let start = Instant::now();
        g.download_state(t).map_err(e)?;
        let read = start.elapsed().as_secs_f64();
        // (the times of the steps are kept if there is none)
        let found = horizon(t, holes).map(|h| Horizon { read, ..h });
        if found.is_none() {
            println!("  no horizon found");
        }
        found
    } else {
        None
    };
    for l in 0..t.levels.len() {
        g.download_level(l, t).map_err(e)?;
    }
    let (digest, finite) = digest(t);
    let (mut clock, cut, names, said) = (None, g.cut(), g.cards(), g.said());
    let start = Instant::now();
    let copying = if a.copying { g.copying(dt, &p)?.map(|c| (c, start.elapsed().as_secs_f64())) } else { None };
    if parts {
        g.wait()?;
        g.in_parts(clock.insert(Clock::default()), dt, &p)?;
    }
    Ok(Measured { set_up, steps: seconds, shift, clock, held, digest, finite, cut, cards: names, said, copying, horizon })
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
    horizon: bool,
    copying: bool,
    /// Where `roemer assist` listens on another computer.
    computers: Option<String>,
    machine: Option<String>,
    commit: String,
    out: Option<String>,
}

fn args(mut given: impl Iterator<Item = String>) -> Res<Args> {
    let mut a = Args { layout: &LAYOUTS[0], phases: Vec::new(), one: true, blocks: true, cards: 1, steps: 3, parts: true, estimate: false, horizon: false, copying: false, computers: None, machine: None, commit: "unknown".into(), out: None };
    let (mut phases, mut paths) = ("all".to_string(), None);
    while let Some(key) = given.next() {
        let mut value = || given.next().ok_or(format!("{key} needs a value"));
        let number = |v: String| v.parse::<usize>().map_err(|_| format!("{v} is not a number"));
        match key.as_str() {
            "--layout" => {
                let name = value()?;
                a.layout = LAYOUTS.iter().find(|l| l.name == name).ok_or(format!("no layout {name}: {}", LAYOUTS.map(|l| l.name).join(", ")))?;
            }
            "--phases" => phases = value()?,
            "--paths" => paths = Some(value()?),
            "--cards" => a.cards = number(value()?)?.max(1),
            "--steps" => a.steps = number(value()?)?,
            "--no-parts" => a.parts = false,
            "--estimate" => a.estimate = true,
            "--horizon" => a.horizon = true,
            "--copying" => a.copying = true,
            "--computers" => a.computers = Some(value()?),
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
    if a.computers.is_some() {
        if a.estimate || paths.as_ref().is_some_and(|p| p != "blocks") {
            return Err("--computers: blocks only, and measured, not estimated".into());
        }
        // (the parts are timed on one computer only)
        a.parts = false;
    }
    // (one card's tree says nothing about several)
    let paths = paths.unwrap_or(if a.cards == 1 && a.computers.is_none() { "one,blocks".into() } else { "blocks".into() });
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
    /// Every card of the path, those of another computer too.
    names: &'a [String],
    plans: &'a [LevelPlan],
    loads: &'a [Vec<Load>],
    need: &'a [u64],
}

impl Results<'_> {
    fn head(&self, kind: &str) -> Line {
        let line = Line::default().text("kind", kind).text("layout", self.a.layout.name).raw("merged", self.merged).text("path", self.path).raw("cards", self.names.len());
        if self.a.computers.is_some() { line.raw("computers", 2) } else { line }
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
        if let Some(h) = &m.horizon {
            let line = Line::default().raw("read_s", h.read).raw("find_s", h.find).raw("spin_s", h.spin).raw("level", h.level).raw("spacing", h.spacing);
            whole = whole.raw("horizon", line.raw("radius", h.radius).raw("irreducible_mass", h.mass).raw("chi", h.chi).json());
        }
        whole = whole.text("digest", &format!("{:016x}", m.digest)).raw("finite", m.finite);
        whole = whole.text("copies", Copies::asked().map_or("unknown", Copies::name)).list("said", m.said.lines().map(|l| format!("\"{}\"", l.replace(['"', '\\'], "'"))));
        if let Some((c, step)) = &m.copying {
            whole = whole.raw("copying", Line::default().raw("seconds", c.seconds).raw("bytes", c.bytes).raw("messages", c.messages).raw("step_s", step).json());
        }
        if let Some((_, predicted)) = &m.cut {
            whole = whole.raw("predicted_step_s", predicted);
        }
        let mut lines = vec![whole.json()];
        // (by the saved numbers of an RTX 4090; the prediction above by those measured)
        let calculated = planner::step(self.plans, &Machine::of_saved(FIELDS, self.names.len()));
        for (l, (plan, loads)) in self.plans.iter().zip(self.loads).enumerate() {
            for (card, load) in loads.iter().enumerate().take(self.names.len()) {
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
        let alone = if a.computers.is_some() { " (this computer alone)" } else { "" };
        println!("  calculated for blocks on {} RTX 4090{alone}: {step:.1} s per coarse step, {:.1} s per M", a.cards, step / dt);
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
            // (with another computer the two work out together what fits)
            let on_each: &[u64] = if a.computers.is_some() { &[] } else { need };
            if let Some(why) = refusal(on_each, &free(&cards)?, processor_bytes(&plans), kernel_says("/proc/meminfo", "MemAvailable")) {
                println!("  {path}: refused, {why}");
                write(results.not_run("refused", &why))?;
                continue;
            }
            // (made again for each path: the first leaves its last state in it)
            let mut t = tree(&boxes, &holes)?;
            let measured = if path == "one" {
                measure(|t| GpuRefinedTree::new(t).map_err(|e| e.to_string()), &mut t, &holes, &a, a.parts, &cards[..1])
            } else if let Some(at) = &a.computers {
                let both = Cards { which: Which::Count(a.cards), computers: vec![at.clone()], ..Cards::default() };
                measure(|t| Partner::call(&both, Patience::default(), &mut |l| println!("  {l}"))?.tree(t, &Z4cParams::default(), EPS), &mut t, &holes, &a, false, &cards)
            } else {
                let make = |t: &RefinedTree| BlockedTree::new(t, (0..a.cards).map(Gpu::open).collect::<Res<Vec<_>>>()?, Options::default());
                measure(make, &mut t, &holes, &a, a.parts, &cards)
            };
            match measured {
                Ok(m) => {
                    // (what was measured may be cut otherwise than what was calculated with the saved numbers)
                    let names = m.cards.as_deref().unwrap_or(results.names);
                    let (plans, load, need) = match &m.cut {
                        Some((plans, _)) => (&plans[..], &loads(plans, FIELDS, names.len())?, &memory::bytes(plans, FIELDS, true, names.len())?),
                        None => (&plans[..], &load, need),
                    };
                    let results = Results { names, plans, loads: load, need, ..results };
                    let steps: Vec<String> = m.steps.iter().map(|s| format!("{s:.3}")).collect();
                    println!("  {path}: coarse steps of {} s (the first not counted), set up in {:.1} s{}", steps.join(", "), m.set_up, if m.finite { "" } else { "; NOT FINITE at the end" });
                    if let Some(h) = &m.horizon {
                        println!("  {path}: an output: state read in {:.2} s, horizon found in {:.2} s on level {} (radius {:.4}, mass {:.4}), its spin in {:.2} s", h.read, h.find, h.level, h.radius, h.mass, h.spin);
                    }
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
        for (layout, merged_side) in LAYOUTS.iter().filter(|l| l.sizes.is_empty()).zip([97, 97, 193, 45, 0, 0]) {
            for merged in 0..layout.phases() {
                let (boxes, _) = layout.boxes(merged);
                let sides: Vec<Vec<usize>> = boxes.iter().map(|l| l.iter().map(|c| c.n).collect()).collect();
                let expected: Vec<Vec<usize>> = (0..layout.levels).map(|l| if l < layout.from { vec![layout.points] } else if l < COMMON + merged { vec![merged_side] } else { vec![layout.chain; layout.holes] }).collect();
                assert_eq!(sides, expected, "{} with {merged} merged levels", layout.name);
            }
        }
        // D: boxes of different sizes
        let sides = |merged: usize| -> Vec<Vec<usize>> { LAYOUTS[6].boxes(merged).0.iter().map(|l| l.iter().map(|c| c.n).collect()).collect() };
        let trunk = || vec![vec![161]; 4];
        assert_eq!(sides(0), [trunk(), [89, 89, 117, 201, 353].map(|n| vec![n; 2]).to_vec()].concat());
        assert_eq!(sides(2), [trunk(), vec![vec![193], vec![193], vec![117; 2], vec![201; 2], vec![353; 2]]].concat());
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
        for (tiny, merged) in LAYOUTS.iter().filter(|l| l.name.ends_with("tiny")).flat_map(|l| (0..l.phases()).map(move |m| (l, m))) {
            let (boxes, holes) = tiny.boxes(merged);
            tree(&boxes, &holes).unwrap();
        }
    }

    /// C2: 109 million points, the finest spacing 1/256, and the finest box holds the horizon at t = 0 with room to grow to 1.3 times its radius.
    #[test]
    fn the_finest_box_of_the_single_hole_holds_its_horizon() {
        for (layout, points, finest) in [(&LAYOUTS[4], 108_951_785, 1.0 / 256.0), (&LAYOUTS[5], 261_397, 1.0 / 16.0)] {
            assert_eq!(layout.phases(), 1);
            let (boxes, holes) = layout.boxes(0);
            assert_eq!((boxes.iter().flatten().map(|b| b.n.pow(3)).sum::<usize>(), holes), (points, vec![[0.0; 3]]));
            let b = boxes[layout.levels - 1][0];
            assert_eq!(b.h, finest);
            assert!(1.3 * 0.5 + 4.0 * b.h < b.half_width());
        }
    }

    /// D: 127 to 138 million points until the boxes of level 6 merge, the finest spacing 1/256, and each finest box holds its hole's horizon at t = 0.
    #[test]
    fn the_finest_boxes_of_the_pair_hold_their_horizons() {
        let points = |merged: usize| LAYOUTS[6].boxes(merged).0.iter().flatten().map(|b| b.n.pow(3)).sum::<usize>();
        println!("{:?}", (0..6).map(points).collect::<Vec<_>>());
        assert!((126_000_000..128_000_000).contains(&points(0)) && (137_000_000..139_000_000).contains(&points(2)));
        for layout in &LAYOUTS[6..] {
            let (boxes, holes) = layout.boxes(0);
            for (b, x) in boxes[layout.levels - 1].iter().zip(&holes) {
                assert!(1.3 * 0.25 + 4.0 * b.h + (b.origin[0] - x[0]).abs() <= b.half_width() + 1e-12);
            }
        }
        assert_eq!(LAYOUTS[6].boxes(0).0[8][0].h, 1.0 / 256.0);
        let (boxes, holes) = LAYOUTS[7].boxes(0);
        let h = horizon(&tree(&boxes, &holes).unwrap(), &holes).unwrap();
        assert_eq!((h.level, h.spacing), (5, 1.0 / 16.0));
        assert!((h.mass / 0.5 - 1.0).abs() < 0.1, "{}", h.mass);
    }

    /// The horizon of a hole of mass 1 at rest at t = 0: radius 1/2, irreducible mass 1, no spin; found in the finest box.
    #[test]
    fn a_horizon_is_timed_where_it_is_found() {
        let (boxes, holes) = LAYOUTS[5].boxes(0);
        let h = horizon(&tree(&boxes, &holes).unwrap(), &holes).unwrap();
        assert_eq!((h.level, h.spacing), (4, 1.0 / 16.0));
        assert!((h.radius - 0.5).abs() < 0.02 && (h.mass - 1.0).abs() < 0.01 && h.chi.abs() < 1e-3, "{} {} {}", h.radius, h.mass, h.chi);
        // a pair: one of the two, and when they are close the common one
        let pair = &LAYOUTS[1];
        for (merged, mass) in [(0, 0.5), (pair.phases() - 1, 1.0)] {
            let (boxes, holes) = pair.boxes(merged);
            let h = horizon(&tree(&boxes, &holes).unwrap(), &holes).unwrap();
            println!("{merged} merged, holes {} apart: level {}, spacing {}, radius {}, mass {}", holes[1][0] - holes[0][0], h.level, h.spacing, h.radius, h.mass);
            assert!((h.mass / mass - 1.0).abs() < 0.1, "{merged}: {}", h.mass);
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
        let a = of("--layout C2 --computers 192.168.1.2:4040 --horizon").unwrap();
        assert_eq!((a.phases, a.one, a.blocks, a.parts, a.horizon), (vec![0], false, true, false, true));
        assert!(of("--computers 192.168.1.2:4040 --paths one").is_err() && of("--layout C2 --phases 1").is_err());
        assert!(of("--layout B --phases 6").is_err() && of("--paths other").is_err() && of("--steps 1").is_err());
    }
}
