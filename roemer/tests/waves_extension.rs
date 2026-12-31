//! The guide's second extension (`examples/waves.rs`): initial data, matter, an observer and a star, each named in ordinary run files. Every run is made on the
//! processor and, where there are cards or emulated ones, on one card whole and in 1, 2 and 4 blocks; each also stopped in the middle and resumed, on the same
//! device and on the processor. Every row of every series and the whole state at the end have the same bits. And what is refused, by name.
//!
//! `cargo test --release -p roemer -p roemer-gpu --features roemer-gpu/emulate --test waves_extension`
#![cfg(feature = "cli")]

#[path = "../../solver/tests/common/equality.rs"]
mod equality;
#[path = "../examples/waves.rs"]
#[allow(dead_code)]
mod example;

use equality::{assert_same, checkpoint_path, on_gpu, scratch, Ended, NAME};
use example::Waves;
use roemer::extension::*;
use roemer::hydro::fluid_budget::FluidBudget;
use roemer::run::runfile::{parse_in, parse_with};
use roemer::run::checkpoint::Payload;
use roemer::run::runner::{run_with, RunOptions};
use std::path::{Path, PathBuf};
use std::sync::Arc;

const RING: &str = r#"format = 4
defaults = "0.17"
system = "vacuum"
[grid]
spacing = 0.5
points = 25
levels = 2
centre = [0.5, 0.0, -0.25]
[extension.waves.massive_scalar]
mass = 0.4
[initial_data]
kind = "waves:ring_wave"
amplitude = 1e-2
radius = 2.0
width = 1.0
[gauge]
eta = 2.0
[evolution]
t_end = 0.5
[evolution.damping]
kappa1 = 0.02
[checkpoint]
keep_last = true
[[observe]]
kind = "waves:peak"
every = 0.125
z = 0.3
[[observe]]
kind = "watch:all"
every = 0.125
[[observe]]
kind = "constraints"
every = 0.25
"#;

const STAR: &str = r#"format = 4
defaults = "0.17"
system = "fluid"
[grid]
spacing = 2.0
points = 25
levels = 2
[initial_data]
kind = "waves:star"
rho_c = 1.28e-3
position = [0.75, 0.0, 0.0]
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 1.0
[evolution]
t_end = 2.0
[evolution.damping]
kappa1 = 0.02
[checkpoint]
keep_last = true
[[observe]]
kind = "track"
every = 0.5
[[observe]]
kind = "watch:all"
every = 0.5
[[observe]]
kind = "fluid"
every = 0.5
"#;

/// Uses everything that a view has, at every step too, and keeps a state.
#[derive(Default)]
struct All {
    steps: f64,
    largest: f64,
}

impl Observer for All {
    fn each_step(&self) -> bool {
        true
    }
    fn step(&mut self, _t: f64, view: &View) -> Result<()> {
        self.steps += 1.0;
        self.largest = self.largest.max(view.max(0, |p| p.k[0].abs()));
        Ok(())
    }
    fn observe(&mut self, t: f64, view: &View) -> Result<Option<Vec<f64>>> {
        let density = |p: &Point| (p.density + p.matter.iter().map(|f| f * f).sum::<f64>()) * p.sqrt_det();
        let (sphere, lapse) = view.sphere(4.5, 6, |p| p.lapse)?;
        let mean = sphere.project(&lapse, 0, 0)[0];
        let place = view.tracked().first().map_or(view.centre(), |x| *x);
        Ok(Some(vec![t, view.sum(1, density), view.total(density), mean, view.sample(place, |p| p.gamma[0])?, place[0], self.steps, self.largest]))
    }
    fn save(&self) -> Vec<f64> {
        vec![self.steps, self.largest]
    }
    fn restore(&mut self, v: &[f64]) -> Result<()> {
        let [steps, largest] = v.try_into().map_err(|_| "two numbers")?;
        *self = Self { steps, largest };
        Ok(())
    }
}

struct Watch;
impl Extension for Watch {
    fn name(&self) -> &'static str {
        "watch"
    }
    fn about(&self) -> &'static str {
        "test: everything that a view has"
    }
    fn register(&self, r: &mut Registry) -> Result<()> {
        const COLUMNS: [&str; 8] = ["t", "sum", "total", "lapse", "metric", "x", "steps", "largest"];
        r.observer(ObserverEntry::new("all", |_| Ok(BuiltObserver::new(COLUMNS, All::default()))).systems(&[SystemKind::VacuumTree, SystemKind::PointStar, SystemKind::FluidTree]))
    }
}

fn registry(exts: &[&dyn Extension]) -> Arc<Registry> {
    Arc::new(Registry::with(exts).unwrap())
}

fn run(text: &str, dir: &Path, stop: Option<usize>) {
    let reg = registry(&[&Waves, &Watch]);
    let rf = parse_with(text, &reg).unwrap();
    let options = if rf.device.is_gpu() { roemer_gpu::gpu_options() } else { RunOptions::default() };
    run_with(&rf, NAME, dir, &[], &options.registry(reg).stop_after_steps(stop), |_| {}).unwrap();
}

/// The run without the two counts of ghost cells that fell back in the `mc` prolongation: a run in blocks does not count them, and the section
/// `fluid.fall_back_uncounted` says from when they are missing.
fn without_fall_back(mut e: Ended) -> Ended {
    for s in e.sections.iter_mut().filter(|s| ["fluid.budget", "controller/budget"].contains(&s.name.as_str())) {
        let text = String::from_utf8(s.as_bytes().expect("text").to_vec()).unwrap();
        let (budget, rest) = text.split_once(" | ").map_or((&text[..], None), |(b, r)| (b, Some(r)));
        let mut b = FluidBudget::parse(budget).unwrap();
        (b.fell_back, b.parents_value) = (0, 0);
        s.payload = Payload::Bytes(rest.map_or(b.to_text(), |r| format!("{} | {r}", b.to_text())).into_bytes());
    }
    e.sections.retain(|s| s.name != "fluid.fall_back_uncounted");
    e
}

/// The runs of `file` against that on the processor; returns that one.
fn on_every_device(file: &str, what: &str, steps: usize) -> Ended {
    let dir = scratch(what);
    let cpu = dir.join("cpu");
    run(file, &cpu, None);
    let read = |dir: &Path| without_fall_back(Ended::read(dir));
    let expected = read(&cpu);
    let mut files = vec![("processor".to_string(), file.to_string())];
    if roemer_gpu::gpu_available() {
        files.push(("one card, whole".into(), on_gpu(file)));
        for blocks in [1, 2, 4] {
            if roemer_gpu::device::card_count() >= blocks {
                files.push((format!("{blocks} blocks"), on_gpu(file) + &format!("gpus = {blocks}\nblock_points = 8\n")));
            }
        }
    } else {
        println!("only the processor: no GPU device");
    }
    for (device, text) in &files {
        let whole = dir.join(format!("whole {device}"));
        run(text, &whole, None);
        println!("{what}, {device}: {:?}", assert_same(device, &expected, &read(&whole)));
        for (then, rest) in [(device, text.as_str()), (&files[0].0, file)] {
            let parts = dir.join(format!("{device} then {then}"));
            run(text, &parts, Some(steps / 2));
            assert!(checkpoint_path(&parts).exists());
            run(rest, &parts, None);
            assert_same(&format!("{device}, then {then}"), &expected, &read(&parts));
        }
    }
    std::fs::remove_dir_all(dir).unwrap();
    expected
}

#[test]
fn a_ring_of_waves_has_the_same_bits_everywhere() {
    let e = on_every_device(RING, "ring", 4);
    let (peak, all) = (e.rows("waves:peak"), e.rows("watch:all"));
    println!("{peak:?}\n{all:?}");
    assert_eq!((peak.len(), all.len()), (5, 5));
    assert!(peak.iter().chain(all).flatten().all(|v| v.is_finite()));
    // the ring lies on points of the grid: its amplitude, and on the axis A exp(−(R² + z²)/w²)
    assert!((peak[0][1] / 1e-2 - 1.0).abs() < 1e-2, "{}", peak[0][1]);
    let exact = 1e-2 * (-4.0f64 - 0.09).exp();
    assert!((peak[0][2] / exact - 1.0).abs() < 2e-2, "{} {exact}", peak[0][2]);
    // the step's work is done before the observation of the same time; the last row's is kept through the checkpoint
    assert!(all.windows(2).all(|w| w[1][6] == w[0][6] + 1.0) && all[4][7] > 0.0);
}

#[test]
fn a_star_has_the_same_bits_everywhere() {
    let e = on_every_device(STAR, "star", 4);
    let (all, track) = (e.rows("watch:all"), e.rows("track"));
    println!("{all:?}\n{track:?}");
    // its rest mass, 1.5 M_sun, on this coarse grid, and its place
    assert!(all.iter().all(|r| (r[2] - 1.506).abs() < 0.05), "{all:?}");
    assert!(track.iter().all(|r| (r[1] - 0.75).abs() < 0.05), "{track:?}");
}

/// The program's own kind `stars` with the same star gives the same spacetime, fluid and rows.
#[test]
fn the_star_is_that_of_the_program() {
    let dir = scratch("own_star");
    // (the program knows its own star's radius and finds the extension's in its density: so the place that the run follows is left out)
    let star = STAR.replace("[[observe]]\nkind = \"track\"\nevery = 0.5\n", "");
    assert_ne!(star, STAR);
    let own = star.replace("kind = \"waves:star\"\n", "kind = \"stars\"\n[[initial_data.star]]\nk = 100.0\n");
    let [a, b] = [("extension", star.as_str()), ("own", own.as_str())].map(|(name, text)| {
        run(text, &dir.join(name), None);
        let mut e = Ended::read(&dir.join(name));
        e.sections.retain(|s| s.name != "controller/tracking");
        e
    });
    println!("{:?}", assert_same("the program's own star", &a, &b));
    std::fs::remove_dir_all(dir).unwrap();
}

/// A file that the data read by themselves.
struct FromFile(PathBuf, f64);
impl InitialData for FromFile {
    fn describe(&self) -> String {
        "flat space with a number from a file".into()
    }
    fn inputs(&self) -> Vec<PathBuf> {
        vec![self.0.clone()]
    }
    fn prepare(&mut self, _: &RunInfo) -> Result<()> {
        let text = std::fs::read_to_string(&self.0).map_err(|e| e.to_string())?;
        self.1 = text.trim().parse().map_err(|_| "a number")?;
        Ok(())
    }
    fn at(&self, _: [f64; 3], p: &mut PointState) -> Result<()> {
        p.gamma = [self.1, 0.0, 0.0, self.1, 0.0, self.1];
        Ok(())
    }
}

/// Data that set what they must not, by the word of the run file.
struct Wrong(String);
impl InitialData for Wrong {
    fn describe(&self) -> String {
        "wrong".into()
    }
    fn at(&self, x: [f64; 3], p: &mut PointState) -> Result<()> {
        match self.0.as_str() {
            "lapse" => p.lapse = 0.5,
            "nan" if x[0] > 1.0 && x[1] == 0.0 => p.k[3] = f64::NAN,
            "metric" => p.gamma[0] = -1.0,
            "error" if x[2] >= 0.5 => return Err("nothing is known here".into()),
            _ => {}
        }
        Ok(())
    }
}

struct Others;
impl Extension for Others {
    fn name(&self) -> &'static str {
        "others"
    }
    fn about(&self) -> &'static str {
        ""
    }
    fn register(&self, r: &mut Registry) -> Result<()> {
        const INNER: &[KeySpec] = &[KeySpec::new("depth", KeyType::Number)];
        const PART: &[KeySpec] = &[KeySpec::new("size", KeyType::Number), KeySpec::new("inner", KeyType::Table).keys(INNER)];
        const KEYS: &[KeySpec] = &[KeySpec::new("how", KeyType::Text), KeySpec::new("free", KeyType::Any), KeySpec::new("part", KeyType::Tables).keys(PART)];
        r.initial_data(InitialDataEntry::new("wrong", |t| Ok(Box::new(Wrong(t.get("how").and_then(|v| v.as_str()).unwrap_or("").into())))).keys(KEYS))?;
        const NAMES: &[KeySpec] = &[KeySpec::new("list", KeyType::File).required()];
        r.initial_data(InitialDataEntry::new("from_file", |t| Ok(Box::new(FromFile(Path::new(t["list"].as_str().unwrap()).with_extension("number"), 0.0)))).keys(NAMES))
    }
}

fn others(keys: &str) -> String {
    let (head, rest) = RING.split_once("[extension.waves.massive_scalar]").unwrap();
    let gauge = &rest[rest.find("[gauge]").unwrap()..rest.find("[[observe]]").unwrap()];
    format!("{head}[initial_data]\n{keys}\n{gauge}")
}

#[test]
fn what_is_wrong_is_refused_by_its_name_and_place() {
    let reg = registry(&[&Waves, &Watch, &Others]);
    let dir = scratch("wrong");
    for (keys, says) in [
        ("how = \"right\"\nhoww = 1", "unknown key 'howw'"),
        ("[[initial_data.part]]\nsize = 1.0\n[[initial_data.part]]\nsiz = 1.0", "unknown key 'siz'"),
        ("[[initial_data.part]]\nsize = 1.0\n[initial_data.part.inner]\ndepht = 1.0", "unknown key 'depht'"),
        ("free = { any = 1 }", "free"),
        ("free = [1, { any = 1 }]", "free"),
    ] {
        let e = parse_with(&others(&format!("kind = \"others:wrong\"\n{keys}")), &reg).unwrap_err().to_string();
        assert!(e.contains(says), "{keys}\n{e}\n  expected: {says}");
    }
    for (keys, says) in [
        ("mass = 0.4\nmas = 0.4", "unknown key 'mas'"),
        ("mass = 0.4\n[extension.waves.masive_scalar]", "[extension.waves] unknown key 'masive_scalar'; did you mean 'massive_scalar'?"),
    ] {
        let e = parse_with(&RING.replace("mass = 0.4", keys), &reg).unwrap_err().to_string();
        assert!(e.contains(says), "{e}\n  expected: {says}");
    }
    let e = parse_with(&RING.replace("z = 0.3", "zz = 0.3"), &reg).unwrap_err().to_string();
    assert!(e.contains("unknown key 'zz'"), "{e}");
    let fails = |how: &str| {
        let rf = parse_with(&others(&format!("kind = \"others:wrong\"\nhow = \"{how}\"")), &reg).unwrap();
        run_with(&rf, how, &dir, &[], &RunOptions::default().registry(reg.clone()), |_| {})
    };
    fails("right").unwrap();
    for (how, says) in [("lapse", "Start::Own"), ("nan", "level 1, x = [1.5, 0.0, -6.25]: k = "), ("metric", "must be positive"), ("error", "level 1, x = [-5.5, -6.0, 0.75]: nothing is known here")] {
        let e = fails(how).unwrap_err().to_string();
        assert!(e.contains("[initial_data] others:wrong: level 1") && e.contains(says), "{e}\n  expected: {says}");
    }
    // a table whose keys are not listed is refused with the extension
    struct Loose;
    impl Extension for Loose {
        fn name(&self) -> &'static str {
            "loose"
        }
        fn about(&self) -> &'static str {
            ""
        }
        fn register(&self, r: &mut Registry) -> Result<()> {
            const KEYS: &[KeySpec] = &[KeySpec::new("part", KeyType::Tables)];
            r.initial_data(InitialDataEntry::new("loose", |_| Ok(Box::new(Wrong(String::new())))).keys(KEYS))
        }
    }
    let e = Registry::with(&[&Loose]).unwrap_err().to_string();
    assert!(e.contains("'part'") && e.contains("KeySpec::keys"), "{e}");
    std::fs::remove_dir_all(dir).unwrap();
}

/// The content of a file that the data name themselves belongs to the run: a checkpoint does not go on with another.
#[test]
fn a_file_that_the_data_read_belongs_to_the_run() {
    let reg = registry(&[&Others]);
    let dir = scratch("inputs");
    std::fs::write(dir.join("data.list"), "a list").unwrap();
    std::fs::write(dir.join("data.number"), "1.0").unwrap();
    let text = others("kind = \"others:from_file\"\nlist = \"data.list\"");
    let rf = parse_in(&text, &dir, &reg).unwrap();
    assert_eq!(rf.inputs.len(), 2, "{:?}", rf.inputs);
    let go = |stop| run_with(&rf, NAME, &dir.join("out"), &[], &RunOptions::default().registry(reg.clone()).stop_after_steps(stop), |_| {});
    go(Some(2)).unwrap();
    std::fs::write(dir.join("data.number"), "1.5").unwrap();
    let e = go(None).unwrap_err().to_string();
    assert!(e.contains("data.number"), "{e}");
    std::fs::write(dir.join("data.number"), "1.0").unwrap();
    go(None).unwrap();
    std::fs::remove_dir_all(dir).unwrap();
}

/// The guide shows the example as it is.
#[test]
fn the_guide_shows_this_example() {
    let guide = include_str!("../../docs/guide/src/extensions.md");
    assert!(guide.contains(include_str!("../examples/waves.rs")), "docs/guide/src/extensions.md does not hold roemer/examples/waves.rs word for word");
    // and its run files are right
    let reg = registry(&[&Waves]);
    let files: Vec<&str> = guide.split("```toml").skip(1).filter_map(|b| b.split("```").next()).filter(|b| b.contains("\"waves:")).collect();
    assert_eq!(files.len(), 2);
    files.iter().for_each(|f| assert!(parse_with(f, &reg).is_ok(), "{:?}\n{f}", parse_with(f, &reg).err()));
}
