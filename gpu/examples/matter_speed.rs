//! How long a step of a star run or of a cosmological run takes on one card and in blocks on several, from its run file; and whether the
//! states after the steps are the same in every bit. The black-hole binaries have a program of their own (`decomposition_speed`).
//!
//! ```sh
//! cargo run --release -p numerical-relativity-gpu --example matter_speed -- FILE.toml --ways one,1,2,4 --steps 3 --out times.jsonl
//! ```
//!
//! | Option | Meaning |
//! |---|---|
//! | `--ways one,1,2,4` | the ordinary run on one card (`one`), and blocks on so many cards, in this order |
//! | `--steps 3` | coarse steps; the first is not counted |
//! | `--estimate NUMBERS.toml` | print the calculated times and memory with these numbers (`[device] machine`); needs no card |
//! | `--copying` | a further step of the blocks in which every copy between cards is waited for: its seconds and bytes |
//! | `--commit`, `--out` | noted in the results; the file they are added to (default: printed) |
//!
//! One JSON line per way, as soon as it is known. The first way that runs is the one the others are compared with: every value of the
//! state, and where the first ones differ. A cosmological run starts from the file's universe with a smooth disturbance of every field
//! (`kind = "flrw"` is quick to make at 512³); a star run from the file's stars. A speed measurement, not physics.
//! How the cards copy to each other: `ROEMER_CARD_COPIES` (`numerical_relativity_gpu::multi::Copies`), noted in the results.
//! The exit code is 1 if a value differs, 2 if a way failed or did not fit.

use numerical_relativity::hydro::fluid_budget::FluidBudget;
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::mesh::refinement_tree::Cube;
use numerical_relativity::run::cards::Cards;
use numerical_relativity::run::machine::Machine as Set;
use numerical_relativity::run::runfile::{parse, RunFile};
use numerical_relativity::run::runner::{build_fluid_tree, RefinedFluidStepper};
use numerical_relativity::spacetime::cosmology::run::{initial_state, is_cosmological, CosmologySpec};
use numerical_relativity::spacetime::cosmology::{CosmoEvolver, CosmoStepper, COSMO_FIELDS};
use numerical_relativity::spacetime::z4c::Z4C_FIELDS;
use numerical_relativity_gpu::multi::machine::{Layer, Machine};
use numerical_relativity_gpu::multi::periodic::PeriodicPlan;
use numerical_relativity_gpu::multi::run::{cosmo_stepper, fluid_stepper, measure_universe};
use numerical_relativity_gpu::multi::{BlockedFluidTree, BlockedPeriodic, Copies, Options};
use numerical_relativity_gpu::{device, Gpu};
use std::io::Write;
use std::time::Instant;

type Res<T> = Result<T, String>;

/// How a run uses the cards.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Way {
    /// The ordinary run on one card.
    One,
    Blocks(usize),
}

impl Way {
    fn cards(self) -> usize {
        if let Way::Blocks(k) = self { k } else { 1 }
    }
    fn name(self) -> &'static str {
        if self == Way::One { "one" } else { "blocks" }
    }
}

struct Args {
    file: String,
    ways: Vec<Way>,
    steps: usize,
    estimate: Option<String>,
    copying: bool,
    commit: String,
    out: Option<String>,
}

fn args(mut given: impl Iterator<Item = String>) -> Res<Args> {
    let mut a = Args { file: String::new(), ways: vec![Way::One, Way::Blocks(1)], steps: 3, estimate: None, copying: false, commit: "unknown".into(), out: None };
    while let Some(key) = given.next() {
        let mut value = || given.next().ok_or(format!("{key} needs a value"));
        let way = |w: &str| if w == "one" { Ok(Way::One) } else { w.parse().ok().filter(|k| *k > 0).map(Way::Blocks).ok_or(format!("--ways: {w}")) };
        match key.as_str() {
            "--ways" => a.ways = value()?.split(',').map(way).collect::<Res<_>>()?,
            "--steps" => a.steps = value()?.parse().ok().filter(|s| *s >= 2).ok_or("--steps: at least 2, since the first is not counted")?,
            "--estimate" => a.estimate = Some(value()?),
            "--copying" => a.copying = true,
            "--commit" => a.commit = value()?,
            "--out" => a.out = Some(value()?),
            _ if !key.starts_with("--") && a.file.is_empty() => a.file = key,
            _ => return Err(format!("unknown option {key} (see the head of gpu/examples/matter_speed.rs)")),
        }
    }
    if a.file.is_empty() { Err("give a run file".into()) } else { Ok(a) }
}

/// Values of a state with a name: a field of a box.
type State = Vec<(String, Vec<f64>)>;

/// What a run is made of.
enum Start {
    Stars(Box<FluidTree>),
    Universe(Box<CosmoEvolver>),
}

/// A run on the cards.
enum Running {
    Stars(Box<dyn RefinedFluidStepper>),
    StarsInBlocks(Box<BlockedFluidTree>),
    Universe(Box<dyn CosmoStepper>, f64),
    UniverseInBlocks(Box<BlockedPeriodic>, f64),
}

/// Every field of a universe with a smooth disturbance of its own, so that no term of the equations is zero.
fn disturbed(mut ev: CosmoEvolver) -> CosmoEvolver {
    let (n, fields) = (ev.grid.dims()[0], COSMO_FIELDS);
    let k = 2.0 * std::f64::consts::PI / n as f64;
    let wave: Vec<Vec<f64>> = (0..fields).map(|f| (0..n).map(|i| (k * i as f64 * (1 + f % 3) as f64 + 0.7 * f as f64).sin()).collect()).collect();
    let threads = std::thread::available_parallelism().map_or(1, |t| t.get()).min(16);
    let planes = n.div_ceil(threads);
    std::thread::scope(|scope| {
        for (t, part) in ev.grid.raw_mut().chunks_mut(planes * n * n * fields).enumerate() {
            let wave = &wave;
            scope.spawn(move || {
                for (p, u) in part.chunks_exact_mut(fields).enumerate() {
                    let i = [t * planes + p / (n * n), p / n % n, p % n];
                    for (f, v) in u.iter_mut().enumerate() {
                        let w = 1e-3 * wave[f][i[0]] * wave[f][i[1]] * wave[f][i[2]];
                        // (the momentum of the fluid is small beside its energy)
                        *v = if *v == 0.0 { w * if f > Z4C_FIELDS { 1e-3 } else { 1.0 } } else { *v * (1.0 + w) };
                    }
                }
            });
        }
    });
    ev
}

impl Start {
    fn of(rf: &RunFile) -> Res<Self> {
        if is_cosmological(rf) {
            return Ok(Start::Universe(Box::new(disturbed(initial_state(rf, &CosmologySpec::of(rf)?)))));
        }
        build_fluid_tree(rf).map(|t| Start::Stars(Box::new(t))).map_err(|e| e.to_string())
    }

    fn on(&self, way: Way, rf: &RunFile) -> Res<Running> {
        let cards = || (0..way.cards()).map(Gpu::open).collect::<Res<Vec<_>>>();
        Ok(match (self, way) {
            (Start::Stars(t), Way::One) => {
                let mut rf = rf.clone();
                rf.device.cards = Cards::default();
                Running::Stars(fluid_stepper(t, &rf)?)
            }
            (Start::Stars(t), _) => Running::StarsInBlocks(Box::new(BlockedFluidTree::new(t, cards()?, Options::default())?)),
            (Start::Universe(ev), Way::One) => Running::Universe(cosmo_stepper(ev, &Cards::default())?, ev.tau),
            (Start::Universe(ev), _) => Running::UniverseInBlocks(Box::new(BlockedPeriodic::cosmology(ev, cards()?, Options::default())?), ev.tau),
        })
    }

    /// The state of `run`, which must have started from the same file; `self` is overwritten.
    fn state(&mut self, run: &mut Running) -> Res<State> {
        Ok(match (self, run) {
            (Start::Stars(t), run @ (Running::Stars(_) | Running::StarsInBlocks(_))) => {
                match run {
                    Running::Stars(s) => s.download_into(t),
                    Running::StarsInBlocks(s) => RefinedFluidStepper::download_into(&mut **s, t),
                    _ => Ok(()),
                }
                .map_err(|e| e.to_string())?;
                let mut all = Vec::new();
                for (l, (level, fluids)) in t.tree.levels.iter().zip(&t.fluids).enumerate() {
                    for (i, (b, f)) in level.iter().zip(fluids).enumerate() {
                        let mut add = |what: &str, v: Vec<f64>| if !v.is_empty() { all.push((format!("level {l}, box {i}, {what}"), v)) };
                        add("spacetime", b.grid.raw().to_vec());
                        add("conserved", f.u.iter().flatten().copied().collect());
                        add("primitive", f.q.iter().flatten().copied().collect());
                        add("electrons", f.dye.clone());
                        add("magnetic field", f.mag.clone());
                        add("radiation", f.rad.as_flattened().to_vec());
                    }
                }
                // (the ghost cells that fell back in the prolongation are counted on one card only, by design: `RefinedFluidStepper::counts_fall_back`)
                let budget = FluidBudget { fell_back: 0, parents_value: 0, ..t.budget.clone() };
                all.push(("budget".into(), budget.to_text().bytes().map(f64::from).collect()));
                all
            }
            (Start::Universe(ev), run) => {
                match run {
                    Running::Universe(s, _) => s.download_into(ev)?,
                    Running::UniverseInBlocks(s, _) => CosmoStepper::download_into(&mut **s, ev)?,
                    _ => return Err("a run of another kind".into()),
                }
                vec![("the box".into(), ev.grid.raw().to_vec())]
            }
            _ => return Err("a run of another kind".into()),
        })
    }

    fn step(&self, run: &mut Running, rf: &RunFile, hubble_courant: f64) -> Res<()> {
        match (self, run) {
            (_, Running::Stars(s)) => s.step(rf.evolution.courant * rf.grid.spacing).map_err(|e| e.to_string()),
            (_, Running::StarsInBlocks(s)) => RefinedFluidStepper::step(&mut **s, rf.evolution.courant * rf.grid.spacing).map_err(|e| e.to_string()),
            (Start::Universe(ev), run) => {
                let dt = |tau: f64| ev.gauge.time_step(rf.evolution.courant, ev.grid.h(), hubble_courant, tau);
                match run {
                    Running::Universe(s, tau) => {
                        let dt = dt(*tau);
                        s.step(dt, *tau)?;
                        *tau += dt;
                    }
                    Running::UniverseInBlocks(s, tau) => {
                        let dt = dt(*tau);
                        s.step(dt, *tau)?;
                        *tau += dt;
                    }
                    _ => return Err("a run of another kind".into()),
                }
                Ok(())
            }
            _ => Err("a run of another kind".into()),
        }
    }

    /// A step whose copies between cards are timed, as JSON (None: not in blocks).
    fn copying(&self, run: &mut Running, rf: &RunFile, hubble_courant: f64) -> Res<Option<String>> {
        let begun = Instant::now();
        let copying = match (self, run) {
            (_, Running::StarsInBlocks(s)) => s.copying(|s| RefinedFluidStepper::step(s, rf.evolution.courant * rf.grid.spacing).map_err(|e| e.to_string()))?,
            (Start::Universe(ev), Running::UniverseInBlocks(s, tau)) => {
                let dt = ev.gauge.time_step(rf.evolution.courant, ev.grid.h(), hubble_courant, *tau);
                s.copying(|s| s.step(dt, *tau))?
            }
            _ => return Ok(None),
        };
        Ok(Some(format!("{{\"seconds\": {}, \"bytes\": {}, \"messages\": {}, \"step_s\": {}}}", copying.seconds, copying.bytes, copying.messages, begun.elapsed().as_secs_f64())))
    }

    /// The boxes of each level.
    fn boxes(&self) -> Vec<Vec<Cube>> {
        match self {
            Start::Stars(t) => t.tree.levels.iter().map(|l| l.iter().map(|b| Cube { n: b.grid.n(), h: b.grid.h(), origin: b.origin }).collect()).collect(),
            Start::Universe(ev) => vec![vec![Cube { n: ev.grid.dims()[0], h: ev.grid.h(), origin: [0.0; 3] }]],
        }
    }
}

impl Running {
    fn describe(&self) -> String {
        match self {
            Running::Stars(s) => s.describe(),
            Running::Universe(s, _) => s.describe(),
            Running::StarsInBlocks(s) => Some(s.describe()),
            Running::UniverseInBlocks(s, _) => Some(s.describe()),
        }
        .unwrap_or_default()
    }

    /// Wait until the cards have finished. (Blocks have streams of their own, which only they can wait for.)
    fn wait(&self, cards: &[Gpu]) -> Res<()> {
        match self {
            Running::StarsInBlocks(s) => s.synchronize()?,
            Running::UniverseInBlocks(s, _) => s.synchronize()?,
            _ => {}
        }
        cards.iter().try_for_each(|c| c.stream.synchronize().map_err(|e| format!("{e:?}")))
    }
}

/// How many values differ in any bit, of how many, and the first of them.
fn differing(a: &State, b: &State) -> (usize, usize, String) {
    let (mut d, mut all, mut first) = (0, 0, String::new());
    for ((name, x), (other, y)) in a.iter().zip(b) {
        let same = name == other && x.len() == y.len();
        let here: Vec<usize> = if same { (0..x.len()).filter(|&i| x[i].to_bits() != y[i].to_bits()).take(1).collect() } else { vec![0] };
        if let (true, Some(&i)) = (first.is_empty(), here.first()) {
            first = if same { format!("{name}, value {i} of {}: {:e} and {:e}", x.len(), x[i], y[i]) } else { format!("{name} and {other}: not the same shape") };
        }
        d += if same { x.iter().zip(y).filter(|(a, b)| a.to_bits() != b.to_bits()).count() } else { x.len().max(y.len()) };
        all += x.len();
    }
    if a.len() != b.len() { (d.max(1), all, format!("{} and {} fields", a.len(), b.len())) } else { (d, all, first) }
}

/// FNV-1a over the bits of every value.
fn digest(s: &State) -> u64 {
    s.iter().flat_map(|x| &x.1).fold(0xcbf29ce484222325u64, |d, v| (d ^ v.to_bits()).wrapping_mul(0x100000001b3))
}

fn free(cards: &[Gpu]) -> Res<Vec<u64>> {
    cards.iter().map(|c| c.ctx.mem_get_info().map(|m| m.0 as u64).map_err(|e| format!("{e:?}"))).collect()
}

fn text(s: &str) -> String {
    format!("\"{}\"", s.chars().map(|c| if c == '"' || c == '\\' || c.is_control() { '\'' } else { c }).collect::<String>())
}

fn list<T: std::fmt::Debug>(v: &[T]) -> String {
    format!("{v:?}")
}

/// The planner's time of a step of a universe of `n` points per side on `k` cards with the numbers `set`, and the bytes on each.
fn predicted(n: usize, set: &Set, k: usize, source: &str) -> Res<(f64, Vec<u64>)> {
    let mut set = set.clone();
    let first = set.cards.first().ok_or("no card in the numbers")?.clone();
    set.cards.resize(k, first);
    set.cards.truncate(k);
    let names: Vec<(usize, String)> = set.cards.iter().map(|c| (c.computer, c.name.clone().unwrap_or_default())).collect();
    let m = Machine::complete(COSMO_FIELDS, &names, &[Layer::new(source, set)])?;
    let plan = PeriodicPlan::new(n, &Options::default(), &m)?;
    Ok((plan.seconds(&m), plan.bytes(COSMO_FIELDS, k)))
}

fn main() {
    std::process::exit(match run() {
        Ok(code) => code,
        Err(e) => {
            eprintln!("matter_speed: {e}");
            2
        }
    })
}

fn run() -> Res<i32> {
    let a = args(std::env::args().skip(1))?;
    let rf = parse(&std::fs::read_to_string(&a.file).map_err(|e| format!("{}: {e}", a.file))?).map_err(|e| e.to_string())?;
    let name = std::path::Path::new(&a.file).file_stem().map_or(a.file.clone(), |s| s.to_string_lossy().into_owned());
    let write = |line: String| -> Res<()> {
        match &a.out {
            Some(path) => std::fs::OpenOptions::new().create(true).append(true).open(path).and_then(|mut f| writeln!(f, "{line}")).map_err(|e| format!("{path}: {e}")),
            None => {
                println!("{line}");
                Ok(())
            }
        }
    };
    let universe = is_cosmological(&rf);
    let made = Instant::now();
    // (a universe has one box: nothing to make for an estimate)
    // (twice: the second takes the states that come back, and the first stays as it is for the next way; at the same time, since half of
    // the work is not shared among threads)
    let (start, end) = match (a.estimate.is_some(), universe) {
        (true, true) => (None, None),
        (true, false) => (Some(Start::of(&rf)?), None),
        (false, _) => std::thread::scope(|scope| {
            let end = scope.spawn(|| Start::of(&rf));
            let start = Start::of(&rf);
            Ok::<_, String>((Some(start?), Some(end.join().map_err(|_| "the second copy")??)))
        })?,
    };
    let made = made.elapsed().as_secs_f64();
    let boxes = start.as_ref().map_or_else(|| vec![vec![Cube { n: rf.grid.points, h: rf.grid.spacing, origin: [0.0; 3] }]], Start::boxes);
    let sizes: Vec<String> = boxes.iter().map(|l| l.iter().map(|b| b.n.to_string()).collect::<Vec<_>>().join(" + ")).collect();
    let work: usize = boxes.iter().enumerate().map(|(l, b)| b.iter().map(|c| c.n.pow(3)).sum::<usize>() << l).sum();
    println!("{name}: boxes of {} points per side, {work} points times steps, made in {:.1} s", sizes.join(", "), made);
    if let Some(file) = &a.estimate {
        let set = Set::from_text(&std::fs::read_to_string(file).map_err(|e| format!("{file}: {e}"))?, file)?;
        for way in &a.ways {
            if !universe {
                println!("  the planner calculates no times for stars");
                continue;
            }
            let (s, m) = predicted(rf.grid.points, &set, way.cards(), file)?;
            println!("  {} on {} card(s): {s:.3} s per step calculated, {} bytes on each", way.name(), way.cards(), list(&m));
        }
        return Ok(0);
    }
    let (start, mut end) = (start.ok_or("nothing to run")?, end.ok_or("nothing to run")?);
    if !device::available() {
        return Err(format!("no card for {} here", device::BACKEND));
    }
    let hubble = if universe { CosmologySpec::of(&rf)?.hubble_courant } else { 0.0 };
    let most = a.ways.iter().map(|w| w.cards()).max().unwrap_or(1);
    let cards = (0..most).map(Gpu::open).collect::<Res<Vec<_>>>()?;
    // (of the universe's own equations, with the shift that `disturbed` gives it; the planner knows no star)
    let numbers = match &start {
        Start::Universe(ev) => Some(measure_universe(&Cards { which: numerical_relativity::run::cards::Which::Count(most), ..Cards::default() }, &ev.params, ev.eps_ko, false)?.0),
        Start::Stars(_) => None,
    };
    let mut reference: Option<(Way, State)> = None;
    let mut code = 0;
    for &way in &a.ways {
        let head = format!("{{\"kind\": \"run\", \"file\": {}, \"way\": \"{}\", \"cards\": {}, \"card_names\": {}, \"commit\": {}", text(&name), way.name(), way.cards(), list(&cards.iter().map(|c| device::card_name(&c.ctx).1).collect::<Vec<_>>()), text(&a.commit));
        let plan = numbers.as_ref().map(|set| predicted(rf.grid.points, set, way.cards(), "measured")).transpose()?;
        let mut one_way = || -> Res<String> {
            let before = free(&cards)?;
            let set_up = Instant::now();
            let mut run = start.on(way, &rf)?;
            run.wait(&cards)?;
            let set_up = set_up.elapsed().as_secs_f64();
            println!("{}", run.describe());
            let mut seconds = Vec::new();
            for _ in 0..a.steps {
                let begun = Instant::now();
                start.step(&mut run, &rf, hubble)?;
                run.wait(&cards)?;
                seconds.push(begun.elapsed().as_secs_f64());
            }
            let held: Vec<u64> = before.iter().zip(free(&cards)?).map(|(b, a)| b.saturating_sub(a)).take(way.cards()).collect();
            let state = end.state(&mut run)?;
            let copying = if a.copying { start.copying(&mut run, &rf, hubble)? } else { None };
            let said: Vec<String> = run.describe().lines().map(text).collect();
            drop(run);
            let finite = state.iter().flat_map(|x| &x.1).all(|v| v.is_finite());
            let counted = seconds[1..].iter().sum::<f64>() / (seconds.len() - 1) as f64;
            let mut line = format!("{head}, \"points\": {}, \"point_steps\": {work}, \"set_up_s\": {set_up:.3}, \"step_s\": {}, \"counted_s\": {counted}", list(&boxes.iter().map(|l| l.iter().map(|c| c.n).collect::<Vec<_>>()).collect::<Vec<_>>()), list(&seconds));
            line += &format!(", \"ns_per_point_step\": {:.3}, \"memory_driver\": {}, \"finite\": {finite}, \"digest\": \"{:016x}\"", 1e9 * counted / work as f64, list(&held), digest(&state));
            line += &format!(", \"copies\": \"{}\", \"said\": [{}]", Copies::asked()?.name(), said.join(", "));
            if let Some(c) = copying {
                line += &format!(", \"copying\": {c}");
            }
            if let Some((s, m)) = &plan {
                line += &format!(", \"predicted_step_s\": {s}, \"memory_estimated\": {}", list(m));
            }
            println!("  {} on {} card(s): {counted:.4} s per step{}", way.name(), way.cards(), if finite { "" } else { "; NOT FINITE" });
            match &reference {
                None => reference = Some((way, state)),
                Some((with, first)) => {
                    let (d, all, at) = differing(first, &state);
                    println!("  against {} on {} card(s): {d} of {all} values differ{}{at}", with.name(), with.cards(), if d > 0 { "; the first: " } else { "" });
                    line += &format!(", \"against\": \"{} {}\", \"values\": {all}, \"differ\": {d}, \"first\": {}", with.name(), with.cards(), text(&at));
                    if d > 0 {
                        code = 1;
                    }
                }
            }
            Ok(line + "}")
        };
        let line = one_way();
        match line {
            Ok(line) => write(line)?,
            Err(why) => {
                println!("  {} on {} card(s): {why}", way.name(), way.cards());
                write(format!("{head}, \"failed\": {}}}", text(&why)))?;
                code = code.max(2 * i32::from(code == 0));
            }
        }
    }
    Ok(code)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn options_and_differences() {
        let of = |s: &str| args(s.split_whitespace().map(String::from));
        let a = of("a.toml --ways one,1,4 --steps 20").unwrap();
        assert_eq!((a.ways, a.steps), (vec![Way::One, Way::Blocks(1), Way::Blocks(4)], 20));
        assert!(of("--steps 3").is_err() && of("a.toml --ways two").is_err() && of("a.toml --steps 1").is_err());
        let state = |v: f64| vec![("a".to_string(), vec![1.0, v]), ("b".to_string(), vec![2.0])];
        assert_eq!(differing(&state(0.0), &state(0.0)).0, 0);
        let (d, all, at) = differing(&state(0.0), &state(-0.0));
        assert_eq!((d, all), (1, 3));
        assert!(at.starts_with("a, value 1 of 2"), "{at}");
    }
}
