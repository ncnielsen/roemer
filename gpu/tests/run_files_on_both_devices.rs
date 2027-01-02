//! Run files on the GPU against the processor where only the steppers, or no test, compared them: generalized harmonic and
//! scalar–Gauss–Bonnet files, a star of XCTS data, and a leaking star with RAM expansion. Compared in every bit: every row
//! of every series and the whole state at the end (the checkpoint of the last step), for the run on each device, and for the
//! run stopped on one and resumed on the other, both ways round. Without a device (and without `--features emulate`) the tests say
//! so and pass; with `NR_REQUIRE_GPU` set they fail.
//!
//! `cargo test --release -p roemer-gpu --features emulate --test run_files_on_both_devices`

#[path = "../../solver/tests/common/equality.rs"]
mod equality;

use equality::*;
use roemer_core::run::runfile::parse;
use roemer_core::run::runner::{run_with, RunOptions};
use roemer_core::spacetime::gh;
use roemer_core::spacetime::sgb;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

/// After how many steps the runs that change the device stop.
const STOP: usize = 3;

fn no_device(test: &str) -> bool {
    let none = !roemer_gpu::gpu_available();
    if none {
        println!("{test} skipped: no GPU device");
    }
    none
}

/// The GPU for GH and sGB run files, counting the steps it takes: a run that quietly stayed on the processor takes none.
#[derive(Default)]
struct Counting(Arc<AtomicUsize>);

struct CountingStepper(Box<dyn gh::run::GhStepper>, Arc<AtomicUsize>);

impl gh::run::GhStepper for CountingStepper {
    fn step(&mut self, dt: f64) -> Result<(), String> {
        self.1.fetch_add(1, Ordering::Relaxed);
        self.0.step(dt)
    }
    fn download(&mut self, tree: &mut gh::tree::GhTree) -> Result<(), String> {
        self.0.download(tree)
    }
    fn upload(&mut self, tree: &gh::tree::GhTree) -> Result<(), String> {
        self.0.upload(tree)
    }
}

impl gh::run::GhDevice for Counting {
    fn stepper(&self, tree: &gh::tree::GhTree, params: &gh::GhParams, eps_ko: f64) -> Result<Box<dyn gh::run::GhStepper>, String> {
        Ok(Box::new(CountingStepper(roemer_gpu::gh::GhGpu.stepper(tree, params, eps_ko)?, self.0.clone())))
    }
}

impl sgb::run::SgbDevice for Counting {
    fn stepper(&self, tree: &gh::tree::GhTree, kernel: &sgb::grid::SgbKernel, eps_ko: f64) -> Result<Box<dyn gh::run::GhStepper>, String> {
        Ok(Box::new(CountingStepper(roemer_gpu::sgb::SgbGpu.stepper(tree, kernel, eps_ko)?, self.0.clone())))
    }
}

/// One start of a GH or sGB run file in `dir` (from its checkpoint, if it has one), to before step `stop` or to the end;
/// returns the steps taken on the GPU and the log.
fn start(text: &str, dir: &Path, stop: Option<usize>) -> (usize, Vec<String>) {
    let steps = Arc::new(AtomicUsize::new(0));
    let mut log = Vec::new();
    let say = &mut |l: &str| log.push(l.to_string());
    let opts = RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(stop);
    if sgb::runfile::is_sgb(text) {
        sgb::run::run(text, NAME, dir, &[], Some(Arc::new(Counting(steps.clone()))), &opts, say).unwrap();
    } else {
        gh::run::run(text, NAME, dir, &[], Some(Arc::new(Counting(steps.clone()))), &opts, say).unwrap();
    }
    (steps.load(Ordering::Relaxed), log)
}

/// `text` straight on the processor and on the GPU, and stopped on one after [`STOP`] of the [`STEPS`] steps and resumed on the other: the
/// four end the same. Returns the processor's run and its state at the stop.
fn both_devices(tag: &str, text: &str) -> (Ended, Vec<roemer_core::run::checkpoint::Section>) {
    let base = scratch(tag);
    let gpu_text = on_gpu(text);
    let (cpu, gpu) = ((text, 0), (gpu_text.as_str(), 1));
    let mut stopped = Vec::new();
    let mut ended = Vec::new();
    for (name, first, then) in [("processor", cpu, cpu), ("GPU", gpu, gpu), ("processor, then GPU", cpu, gpu), ("GPU, then processor", gpu, cpu)] {
        let dir = base.join(name.replace(", ", "_").replace(' ', "_"));
        if first.1 != then.1 {
            let (n, _) = start(first.0, &dir, Some(STOP));
            assert_eq!(n, first.1 * STOP, "{tag}, {name}: steps on the GPU before the stop");
            stopped.push(sections(&dir));
            let (n, log) = start(then.0, &dir, Some(STEPS));
            assert_eq!(n, then.1 * (STEPS - STOP), "{tag}, {name}: steps on the GPU after the stop");
            assert!(log.iter().any(|l| l.contains(&format!("resuming at step {STOP} "))), "{tag}, {name}: {log:?}");
        } else {
            let (n, _) = start(first.0, &dir, Some(STEPS));
            assert_eq!(n, first.1 * STEPS, "{tag}, {name}: steps on the GPU");
        }
        // the last observations, from the checkpoint of the last step
        finish(&dir, || {
            start(then.0, &dir, None);
        });
        ended.push((name, Ended::read(&dir)));
    }
    let bad = state_differences(&stopped[0], &stopped[1], &mut Compared::default());
    assert!(bad.is_empty(), "{tag}: the state after {STOP} steps differs:\n  {}", bad.join("\n  "));
    let first = ended.remove(0).1;
    for (name, e) in &ended {
        let c = assert_same(&format!("{tag}: processor against {name}"), &first, e);
        println!("{tag}: {name}: {} rows and {} values of the state ({} not zero) equal the processor's", c.rows, c.values, c.nonzero);
    }
    let _ = std::fs::remove_dir_all(&base);
    (first, stopped.swap_remove(0))
}

/// A moving, excised black hole from a generalized harmonic run file, on three levels whose boxes follow it, with one-sided
/// differences or (`from_horizon`) simple excision set from the horizons found: the boxes and the sphere move before the
/// stop and after it.
fn gh_run_file(from_horizon: bool) {
    if no_device("GH run file") {
        return;
    }
    let text = gh(from_horizon);
    let (e, at_stop) = both_devices(if from_horizon { "gh_from_horizon" } else { "gh" }, &text);
    // where the boxes and the sphere were at the start, at the stop and at the end
    let tree = gh::run::build(&gh::runfile::parse(&text).unwrap()).unwrap();
    let origins = |layout: &[f64]| layout.chunks(6).map(|r| r[2]).collect::<Vec<_>>();
    let start: Vec<f64> = tree.levels.iter().map(|l| l[0].grid.origin[0]).collect();
    let (mid, end) = (origins(values(&at_stop, "gh.layout")), origins(e.state("gh.layout")));
    let spheres = [tree.excision().unwrap().centre[0], values(&at_stop, "gh.excision")[1], e.state("gh.excision")[1]];
    println!("GH (from_horizon = {from_horizon}): boxes at x = {start:?}, {mid:?}, {end:?}; the excised sphere at x = {spheres:?}");
    assert!(mid[1] > start[1], "the box of level 2 moved before the stop");
    assert!(end[2] > mid[2], "the box of level 3 moved after the stop");
    assert!(spheres[0] < spheres[1] && spheres[1] < spheres[2], "the excised sphere moved");
    assert!(e.rows("horizon").iter().all(|r| r[1] == 1.0), "a horizon at every search: {:?}", e.rows("horizon"));
}

#[test]
fn gh_run_file_with_following_boxes_and_one_sided_excision() {
    gh_run_file(false);
}

#[test]
fn gh_run_file_with_following_boxes_and_excision_from_the_horizon() {
    gh_run_file(true);
}

/// Holes at rest and at speed 0.1 with the harmonic source and a start fitted to it (`[gauge] fit_start`), on two levels.
#[test]
fn gh_run_file_with_a_fitted_start() {
    if no_device("GH fitted start") {
        return;
    }
    for (tag, speed) in [("gh_fitted_at_rest", 0.0), ("gh_fitted_moving", 0.1)] {
        let text = format!("format = 4\ndefaults = \"0.18\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.8\npoints = 33\nlevels = 2\n[grid.follow]\nbody = 1\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\nposition = [0.0, 0.0, 0.0]\nvelocity = [{speed}, 0.0, 0.0]\n[gauge]\nsource = \"harmonic\"\nfit_start = true\n[evolution]\nformulation = \"gh\"\nt_end = 1.0\n[[excision]]\nbody = 1\nradius = 1.5\n[[observe]]\nkind = \"constraints\"\nevery = 0.4\n");
        both_devices(tag, &text);
    }
}

/// The hole in harmonic coordinates, at rest and at speed 0.1, on two levels, with its error against the exact solution.
#[test]
fn gh_run_file_of_a_hole_in_harmonic_coordinates() {
    if no_device("GH harmonic hole") {
        return;
    }
    for (tag, speed) in [("gh_harmonic_at_rest", 0.0), ("gh_harmonic_moving", 0.1)] {
        let text = format!("format = 4\ndefaults = \"0.18\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.4\npoints = 33\nlevels = 2\n[grid.follow]\nbody = 1\n[initial_data]\nkind = \"harmonic_schwarzschild\"\nmass = 1.0\nposition = [0.0, 0.0, 0.0]\nvelocity = [{speed}, 0.0, 0.0]\n[evolution]\nformulation = \"gh\"\nt_end = 0.5\n[[excision]]\nbody = 1\nradius = 0.75\n[[observe]]\nkind = \"metric_error\"\nevery = 0.2\nr_min = 1.5\nr_max = 2.4\n");
        let e = both_devices(tag, &text).0;
        assert!(e.rows("metric_error").iter().all(|r| r[1] < 0.01 && r[3] > 1000.0), "{:?}", e.rows("metric_error"));
    }
}

/// A hole at rest with `[evolution] difference_order = 6` and `join_order = 6`, each alone and both on two levels, and the differences on one.
#[test]
fn gh_run_file_of_sixth_order() {
    if no_device("GH sixth order") {
        return;
    }
    let text = |grid: &str, keys: &str| {
        format!("format = 4\ndefaults = \"0.18\"\nsystem = \"vacuum\"\n[grid]\n{grid}[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\nposition = [0.03, 0.02, 0.01]\n[evolution]\nformulation = \"gh\"\n{keys}t_end = 0.25\ncourant = 0.25\n[[excision]]\nbody = 1\nradius = 1.0\n[[observe]]\nkind = \"metric_error\"\nevery = 0.1\nr_min = 2.0\nr_max = 2.5\n[[observe]]\nkind = \"constraints\"\nevery = 0.1\n")
    };
    let boxes = "spacing = 0.2\npoints = 41\nlevels = 2\n[grid.follow]\nbody = 1\n";
    // (the same five steps)
    let one = text("spacing = 0.1\npoints = 61\n", "difference_order = 6\n").replace("courant = 0.25", "courant = 0.5");
    let mut ends = Vec::new();
    for (tag, text) in [
        ("gh_fourth_order", text(boxes, "")),
        ("gh_sixth_order", text(boxes, "difference_order = 6\njoin_order = 6\n")),
        ("gh_sixth_order_differences", text(boxes, "difference_order = 6\n")),
        ("gh_sixth_order_joins", text(boxes, "join_order = 6\n")),
        ("gh_sixth_order_one_level", one),
    ] {
        let end = both_devices(tag, &text).0.rows("metric_error").last().unwrap().clone();
        assert!(end.iter().all(|v| v.is_finite()) && !ends.contains(&end), "{tag}: {end:?}");
        ends.push(end);
    }
}

/// The GPU for GH run files, with the state on the card changed after a step.
struct Spoiling {
    text: String,
    after: usize,
    spoil: fn(&mut gh::tree::GhTree),
}

struct SpoilingStepper {
    card: Box<dyn gh::run::GhStepper>,
    host: gh::tree::GhTree,
    steps: usize,
    after: usize,
    spoil: fn(&mut gh::tree::GhTree),
}

impl gh::run::GhDevice for Spoiling {
    fn stepper(&self, tree: &gh::tree::GhTree, params: &gh::GhParams, eps_ko: f64) -> Result<Box<dyn gh::run::GhStepper>, String> {
        let host = gh::run::build(&gh::runfile::parse(&self.text)?)?;
        Ok(Box::new(SpoilingStepper { card: roemer_gpu::gh::GhGpu.stepper(tree, params, eps_ko)?, host, steps: 0, after: self.after, spoil: self.spoil }))
    }
}

impl gh::run::GhStepper for SpoilingStepper {
    fn step(&mut self, dt: f64) -> Result<(), String> {
        self.card.step(dt)?;
        self.steps += 1;
        if self.steps == self.after {
            self.card.download(&mut self.host)?;
            (self.spoil)(&mut self.host);
            self.card.upload(&self.host)?;
        }
        Ok(())
    }
    fn download(&mut self, tree: &mut gh::tree::GhTree) -> Result<(), String> {
        self.card.download(tree)
    }
    fn upload(&mut self, tree: &gh::tree::GhTree) -> Result<(), String> {
        self.card.upload(tree)
    }
}

/// The spatial metric diag(xx, 1, 1), with lapse 1 and no shift, at point `p` of a box.
fn metric(g: &mut gh::GhGrid, p: usize, xx: f64) {
    g.raw_mut()[p * gh::NF..][..10].copy_from_slice(&[-1.0, 0.0, 0.0, 0.0, xx, 0.0, 0.0, 1.0, 0.0, 1.0]);
}

/// How a run on the card ends whose state is spoiled after step `after`.
fn spoiled(tag: &str, text: &str, after: usize, spoil: fn(&mut gh::tree::GhTree)) -> String {
    let dir = scratch(tag);
    let e = gh::run::run(&on_gpu(text), NAME, &dir, &[], Some(Arc::new(Spoiling { text: text.into(), after, spoil })), &RunOptions::default().checkpoint_minutes(1e9), &mut |_| {}).unwrap_err();
    println!("{tag}: {e}");
    let result = roemer_core::run::output::RunOutput::read(&dir.join(format!("{NAME}.h5"))).unwrap().attr("result").map(String::from);
    assert_eq!(result, Some(format!("failed at {}", e.message())));
    let _ = std::fs::remove_dir_all(&dir);
    e.message().to_string()
}

/// A determinant of the spatial metric that is not positive on the card ends the run where the loop next looks at the state: one point of the
/// second level, negative or zero, and a flat metric of the wrong signature, whose numbers all stay finite, in every gauge.
#[test]
fn a_determinant_that_is_not_positive_ends_a_harmonic_run() {
    if no_device("GH determinant") {
        return;
    }
    let hole = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\npoints = 29\nspacing = 0.4\nlevels = 2\n[initial_data]\nkind = \"kerr_schild\"\nmass = 1.0\nposition = [0.0, 0.0, 0.0]\n[evolution]\nformulation = \"gh\"\nt_end = 0.4\ncourant = 0.25\n[[excision]]\nbody = 1\nradius = 1.4\n[[observe]]\nkind = \"constraints\"\nevery = 0.2\n";
    fn at(t: &mut gh::tree::GhTree, xx: f64) {
        let g = &mut t.levels[1][0].grid;
        let p = g.index(24, 14, 5);
        metric(g, p, xx);
    }
    for (tag, value, spoil) in [("negative", "-2.5e-1", (|t| at(t, -0.25)) as fn(&mut gh::tree::GhTree)), ("zero", "0e0", |t| at(t, 0.0))] {
        let e = spoiled(tag, hole, 2, spoil);
        assert!(e.starts_with(&format!("t = 0.2: the determinant of the spatial metric is {value} at (")) && e.contains(") on level 2. "), "{tag}: {e}");
    }
    for (tag, gauge) in [("without_damped_wave", ""), ("shift_part", "[gauge]\nmu_s = 0.3\n"), ("logarithm", "[gauge]\nmu_l = 0.3\nmu_s = 0.3\n")] {
        let flat = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\npoints = 17\nspacing = 0.5\nlevels = 1\n[boundary]\nkind = \"fixed\"\n[initial_data]\nkind = \"flat\"\n{gauge}[evolution]\nformulation = \"gh\"\nt_end = 0.5\ncourant = 0.25\ndissipation = 0.1\n");
        let e = spoiled(tag, &flat, 1, |t| (0..t.levels[0][0].grid.npts()).for_each(|p| metric(&mut t.levels[0][0].grid, p, -1.0)));
        assert!(e.starts_with("t = 0.5: the determinant of the spatial metric is -1e0 at (") && e.contains("the first of 4913 such points"), "{tag}: {e}");
    }
}

/// A spinning hole with a scalar field that grows from zero, from a scalar–Gauss–Bonnet run file on two levels.
#[test]
fn sgb_run_file() {
    if no_device("sGB run file") {
        return;
    }
    assert_scalar_grew(&both_devices("sgb", SGB).0);
}

/// The same with lopsided differences for the scalar and the complete coupling down to the excised sphere.
#[test]
fn sgb_run_file_with_the_upwind_scalar() {
    if no_device("sGB run file, upwind scalar") {
        return;
    }
    let text = SGB.replace("switch_off = [1.3, 1.8]", "scalar_scheme = \"upwind\"");
    assert_ne!(text, SGB);
    assert_scalar_grew(&both_devices("sgb_upwind", &text).0);
}

/// `cpu`, a file of the common runner with `keep_last`, on the processor, and each of `gpu`'s texts of it on the GPU; the last of these also
/// stopped after `stop` steps on one device and resumed on the other. All end the same. The runs go side by side (most of a
/// table star's time is its serial TOV solution), each in a pool of one thread when `serial`. Returns the processor's run
/// and the logs of the GPU's straight ones.
fn common_file(tag: &str, cpu: &str, gpu: &[(&str, String)], stop: usize, serial: bool) -> (Ended, Vec<Vec<String>>) {
    assert!(cpu.contains("keep_last = true"));
    let base = scratch(tag);
    let go = |text: &str, dir: &Path, stop: Option<usize>| -> Vec<String> {
        let rf = parse(text).unwrap();
        let opts: RunOptions = roemer_gpu::gpu_options().checkpoint_minutes(1e9).stop_after_steps(stop);
        let run = || {
            let mut log = Vec::new();
            run_with(&rf, NAME, dir, &[], &opts, |l| log.push(l.to_string())).unwrap();
            log
        };
        if serial {
            rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap().install(run)
        } else {
            run()
        }
    };
    // name, the text it starts with and stops, the text it ends with
    let mut runs: Vec<(String, Option<&str>, &str)> = vec![("processor".into(), None, cpu)];
    for (name, text) in gpu {
        assert!(parse(text).unwrap().device.is_gpu());
        runs.push((name.to_string(), None, text));
    }
    let (name, text) = gpu.last().unwrap();
    runs.push((format!("processor, then {name}"), Some(cpu), text));
    runs.push((format!("{name}, then processor"), Some(text), cpu));
    let mut ended: Vec<(Ended, Vec<String>)> = std::thread::scope(|s| {
        let started: Vec<_> = runs
            .iter()
            .map(|(name, first, then)| {
                let (go, dir) = (&go, base.join(name.replace(", ", "_").replace(' ', "_")));
                s.spawn(move || {
                    if let Some(first) = first {
                        go(first, &dir, Some(stop));
                        assert!(checkpoint_path(&dir).exists());
                    }
                    let log = go(then, &dir, None);
                    let e = Ended::read(&dir);
                    assert_eq!(first.is_some(), e.output.attr(roemer_core::run::RESUMED_BY).is_some(), "{name}: resumed");
                    assert_eq!(first.is_some(), log.iter().any(|l| l.contains(&format!("resuming at step {stop} "))), "{name}: {log:?}");
                    (e, log)
                })
            })
            .collect();
        started.into_iter().map(|t| t.join().unwrap()).collect()
    });
    let first = ended.remove(0).0;
    for ((name, ..), (e, _)) in runs[1..].iter().zip(&ended) {
        let c = assert_same(&format!("{tag}: processor against {name}"), &first, e);
        println!("{tag}: {name}: {} rows and {} values of the state ({} not zero) equal the processor's", c.rows, c.values, c.nonzero);
    }
    let _ = std::fs::remove_dir_all(&base);
    (first, ended.into_iter().take(gpu.len()).map(|(_, log)| log).collect())
}

/// A star whose spacetime is solved by XCTS, coupled to Z4c. The data are solved on the processor for both, in a pool of one
/// thread, as the last bits of that solve have depended on the threads.
#[test]
fn xcts_star_run_file() {
    if no_device("XCTS star run file") {
        return;
    }
    let text = r#"format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.64
points = 33
[initial_data]
kind = "xcts"
[[initial_data.star]]
rho_c = 1.28e-3
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0
[evolution]
t_end = 0.96
[evolution.damping]
kappa1 = 0.02
[checkpoint]
keep_last = true
[[observe]]
kind = "fluid"
every = 0.16
[[observe]]
kind = "constraints"
every = 0.32
r_out = 6.0
"#;
    let (e, _) = common_file("xcts_star", text, &[("GPU", on_gpu(text))], STOP, true);
    assert!(e.output.attr("star").unwrap().contains("XCTS"));
    let rho = e.rows("fluid");
    assert!(rho.len() == 7 && rho[0][1] > 1e-3 && rho[6][1] != rho[0][1], "{rho:?}");
}

/// The `[device]` keys of a run with RAM expansion (the one place where these tests name them).
fn ram_expansion(budget_bytes: Option<u64>) -> String {
    let budget = budget_bytes.map_or(String::new(), |b| format!("memory_budget_gb = {:?}\n", b as f64 / 1e9));
    format!("ram_expansion = true\n{budget}")
}

/// A leaking hot star on two levels, coupled to Z4c: without RAM expansion, with it and every box on the card, and with every box in
/// host memory.
#[test]
fn leakage_with_ram_expansion() {
    use roemer_core::run::residency::{fluid_bytes, least_budget, plan, FluidPhysics};
    if no_device("leakage with RAM expansion") {
        return;
    }
    let dir = scratch("leakage_table");
    let text = hot_star(&write_table(&dir), "scheme = \"leakage\"", "");
    let ph = FluidPhysics { cowling: false, reflux: true, mhd: false, table: true, leakage: true, m1: false, fourth: false };
    let (bytes, shared) = fluid_bytes(&vec![vec![(17, 0)], vec![(17, 0)]], &ph);
    // (two boxes as large as each other need no less on the card when they live in host memory, so a budget below what
    // the plan needs; it then runs with the least it can)
    let least = least_budget(&bytes, shared) / 2;
    let p = plan(&bytes, shared, least);
    assert!(p.resident.iter().flatten().all(|r| !r) && p.to_card > 0, "every box in host memory: {}", p.describe());
    let on_card = on_gpu(&text);
    let files = [("without", on_card.clone()), ("pooled", on_card.clone() + &ram_expansion(None)), ("streamed", on_card + &ram_expansion(Some(least)))];
    let (e, logs) = common_file("leakage", &text, &files, 2, false);
    assert_leaks(&e);
    let plans: Vec<Vec<&String>> = logs.iter().map(|l| l.iter().filter(|l| l.contains("RAM expansion:")).collect()).collect();
    println!("leakage with RAM expansion: {plans:?}");
    assert!(plans[0].is_empty(), "without RAM expansion: {:?}", plans[0]);
    assert!(plans[1].iter().any(|l| l.contains("every box on the card")), "{:?}", plans[1]);
    assert!(plans[2].iter().any(|l| l.contains("levels 1–2 in host memory")), "{:?}", plans[2]);
    let _ = std::fs::remove_dir_all(&dir);
}

/// A moving star without a `track` observer, on each device, then continued (`roemer run --from`) by a file that has one: the
/// centre the continued run starts from is the one in the checkpoint, which the two devices must have written alike.
#[test]
fn a_branch_that_begins_to_track_a_star() {
    if no_device("a branch that begins to track") {
        return;
    }
    let base = scratch("begin_to_track");
    let text = r#"format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.5
points = 17
levels = 2
[initial_data]
kind = "stars"
[[initial_data.star]]
rho_c = 1.28e-3
position = [-1.0, 0.0, 0.0]
velocity = [0.4, 0.0, 0.0]
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[evolution]
t_end = 1.5
cowling = true
[checkpoint]
keep_last = true
[[observe]]
kind = "fluid"
every = 0.375
"#;
    let longer = text.replace("t_end = 1.5", "t_end = 2.25") + "[[observe]]\nkind = \"track\"\nevery = 0.375\n";
    let opts = roemer_gpu::gpu_options().checkpoint_minutes(1e9);
    let tracks = [("cpu", text.to_string()), ("gpu", on_gpu(text))].map(|(device, first)| {
        let (a, b) = (base.join(device), base.join(format!("{device}_continued")));
        run_with(&parse(&first).unwrap(), NAME, &a, &[], &opts, |_| {}).unwrap();
        // continued on the processor both times, so that only the checkpoint's writer differs
        let from = opts.clone().branch_from(Some(checkpoint_path(&a)));
        run_with(&parse(&longer).unwrap(), NAME, &b, &[], &from, |_| {}).unwrap();
        Ended::read(&b).rows("track").to_vec()
    });
    println!("the star's track continued from the processor's checkpoint {:?}, from the GPU's {:?}", tracks[0], tracks[1]);
    let _ = std::fs::remove_dir_all(&base);
    assert_eq!(tracks[0], tracks[1]);
    // the centre the branch starts from is where the star has gone (0.4 per unit from −1), not where it began
    assert!((tracks[0][0][1] + 0.4).abs() < 0.1, "{:?}", tracks[0][0]);
}
