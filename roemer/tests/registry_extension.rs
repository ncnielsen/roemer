//! The extension registry from outside the core crate (0.10 step 1, C3.3): a test extension registers a top-level
//! table that puts matter on the boxes (its own matter type, or the built-in `Maxwell`), an initial-data kind (a
//! toroidal electric field in flat space) and an observer (the field's energy and the divergence of E), and runs an
//! ordinary run file through `roemer`'s own program (`cli::main_with`): checked, run, stopped and resumed.
#![cfg(feature = "cli")]

use roemer::cli::{extensions_listing, main_with, Extension, Registry};
use roemer::spacetime::matter::{Matter, MatterDerivs, MatterPoint, Maxwell, StressEnergy};
use roemer::mesh::refinement_tree::RefinedTree;
use roemer::run::registry::{BuiltObserver, InitialData, InitialDataEntry, KeySpec, KeyType, ObserverArgs, Observer, ObserverEntry, Physics, PointState, SectionEntry, View};
use roemer::run::{ObserveCx, StepObserver, SystemView};
use roemer::spacetime::z4c_grid::{Z_B, Z_E};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::sync::Arc;

/// The test's own matter: Maxwell's equations, delegated to the built-in model (so both must give the same bits).
struct OwnLight;
impl Matter for OwnLight {
    fn name(&self) -> &str {
        "own-light"
    }
    fn field_names(&self) -> &[&'static str] {
        Maxwell.field_names()
    }
    fn stress_energy(&self, p: &MatterPoint, d: &MatterDerivs) -> StressEnergy {
        Maxwell.stress_energy(p, d)
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        Maxwell.rhs(p, d, out)
    }
}

/// `[extension.light_test.light] matter = "own" | "maxwell"`: the matter every box carries.
struct Light(bool);
impl Physics for Light {
    fn describe(&self) -> String {
        format!("electromagnetic field ({})", if self.0 { "the extension's own matter" } else { "Maxwell" })
    }
    fn matter(&self) -> Option<Arc<dyn Matter>> {
        Some(if self.0 { Arc::new(OwnLight) } else { Arc::new(Maxwell) })
    }
    fn setup_tree(&self, _r: &mut RefinedTree, _rf: &roemer::run::runfile::RunFile) -> roemer_core::Result<Option<String>> {
        Ok(Some(self.describe()))
    }
}
fn light(t: &toml::Table) -> roemer_core::Result<Box<dyn Physics>> {
    match t.get("matter").and_then(|v| v.as_str()).unwrap_or("maxwell") {
        "maxwell" => Ok(Box::new(Light(false))),
        "own" => Ok(Box::new(Light(true))),
        m => Err(format!("matter = \"{m}\": \"maxwell\" or \"own\"").into()),
    }
}

/// `kind = "toroidal_pulse"`: E = A exp(−r²/w²) (−y, x, 0) about `centre` (divergence-free), B = 0, flat space.
struct Pulse {
    amplitude: f64,
    width: f64,
    centre: [f64; 3],
}
impl InitialData for Pulse {
    fn describe(&self) -> String {
        format!("a toroidal electric field, A = {}, width {}", self.amplitude, self.width)
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        vec![self.centre]
    }
    fn at(&self, x: [f64; 3], p: &mut PointState) -> roemer_core::Result<()> {
        if p.matter.len() < 6 {
            return Err("the boxes carry no electromagnetic field: add an [extension.light_test.light] table".into());
        }
        // E^i and B^i are the first six fields of any matter of this test
        let (dx, dy, dz) = (x[0] - self.centre[0], x[1] - self.centre[1], x[2] - self.centre[2]);
        let f = self.amplitude * (-(dx * dx + dy * dy + dz * dz) / (self.width * self.width)).exp();
        p.matter[..2].copy_from_slice(&[-dy * f, dx * f]);
        Ok(())
    }
}
const PULSE_KEYS: &[KeySpec] = &[
    KeySpec::new("amplitude", KeyType::Number).doc("A"),
    KeySpec::new("width", KeyType::Number).doc("w"),
    KeySpec::new("centre", KeyType::Vec3).doc("centre of the field"),
];
fn pulse(t: &toml::Table) -> roemer_core::Result<Box<dyn InitialData>> {
    let num = |k: &str, d: f64| t.get(k).map_or(Some(d), |v| v.as_float().or(v.as_integer().map(|i| i as f64)));
    let (amplitude, width) = (num("amplitude", 1e-3).unwrap(), num("width", 1.0).unwrap());
    if width <= 0.0 {
        return Err(format!("width = {width}: use a positive width").into());
    }
    let centre = match t.get("centre").and_then(|v| v.as_array()) {
        Some(a) => [0, 1, 2].map(|i| a[i].as_float().or(a[i].as_integer().map(|x| x as f64)).unwrap()),
        None => [0.0; 3],
    };
    Ok(Box::new(Pulse { amplitude, width, centre }))
}

/// `kind = "em_budget"`: the field's energy U = ∫ (E² + B²)/8π on the coarsest box, and the RMS of div E inside
/// `radius`; its state (the number of rows so far) goes into the checkpoint. (An observer of the program's own kind: the divergence needs the grid.)
struct Budget {
    radius: f64,
    rows: f64,
}
impl StepObserver for Budget {
    fn observe(&mut self, cx: &mut ObserveCx) -> roemer_core::Result<Option<Vec<f64>>> {
        let SystemView::Tree(v) = cx.view else { return Err("em_budget observes refinement boxes".into()) };
        let g = &v.r.levels[0][0].grid;
        let [nx, ny, nz] = g.dims();
        let mut u = 0.0;
        for ix in 0..nx {
            for iy in 0..ny {
                for iz in 0..nz {
                    for c in 0..3 {
                        u += g.get(ix, iy, iz, Z_E + c).powi(2) + g.get(ix, iy, iz, Z_B + c).powi(2);
                    }
                }
            }
        }
        u *= g.h().powi(3) / (8.0 * std::f64::consts::PI);
        let c = roemer::fields::maxwell::em_constraints(g, [0.0; 3], self.radius);
        self.rows += 1.0;
        Ok(Some(vec![cx.t, u, c.div_e_rms, self.rows]))
    }
    fn save(&self) -> Vec<f64> {
        vec![self.rows]
    }
    fn restore(&mut self, v: &[f64], _mode: roemer::run::Restore) -> roemer_core::Result<()> {
        self.rows = *v.first().ok_or("em_budget: no state")?;
        Ok(())
    }
}
fn budget(a: &ObserverArgs) -> roemer_core::Result<BuiltObserver> {
    // the run's initial data are the extension's (the entry requires them); an observer could read their values
    if a.initial_data.is_none() {
        return Err("needs the extension's initial data".into());
    }
    let radius = a.spec.number("radius").unwrap_or(4.0);
    Ok(BuiltObserver::of_steps(["t", "U", "div_e_rms", "rows"], Budget { radius, rows: 0.0 }))
}

struct LightTest;
impl Extension for LightTest {
    fn name(&self) -> &'static str {
        "light_test"
    }
    fn about(&self) -> &'static str {
        "test: light on the boxes of an ordinary run"
    }
    fn register(&self, r: &mut Registry) -> roemer_core::Result<()> {
        const LIGHT_KEYS: &[KeySpec] = &[KeySpec::new("matter", KeyType::Text).doc("\"maxwell\" or \"own\"")];
        const BUDGET_KEYS: &[KeySpec] = &[KeySpec::new("radius", KeyType::Number).doc("the ball of the divergence")];
        r.section(SectionEntry::new("light", light).keys(LIGHT_KEYS).doc("electromagnetic field on every box"))?;
        r.initial_data(InitialDataEntry::new("toroidal_pulse", pulse).keys(PULSE_KEYS).doc("a weak toroidal electric field"))?;
        r.observer(ObserverEntry::new("em_budget", budget).keys(BUDGET_KEYS).requires(&["toroidal_pulse"]).doc("energy of the field, div E"))
    }
}

/// An extension that registers one kind twice.
struct Clash;
impl Extension for Clash {
    fn name(&self) -> &'static str {
        "clash"
    }
    fn about(&self) -> &'static str {
        ""
    }
    fn register(&self, r: &mut Registry) -> roemer_core::Result<()> {
        r.initial_data(InitialDataEntry::new("toroidal_pulse", pulse))?;
        r.initial_data(InitialDataEntry::new("toroidal_pulse", pulse))
    }
}

const FILE: &str = r#"format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.5
points = 25
levels = 2
[initial_data]
kind = "light_test:toroidal_pulse"
amplitude = 1e-3
width = 1.5
[extension.light_test.light]
matter = "MATTER"
[gauge]
lapse = "frozen"
shift = "frozen"
[evolution]
t_end = 1.5
courant = 0.25
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "light_test:em_budget"
every = 0.25
radius = 3.0
[[observe]]
kind = "constraints"
every = 0.5
"#;

fn scratch(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("registry_extension").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn write_file(dir: &Path, name: &str, matter: &str) -> PathBuf {
    let p = dir.join(format!("{name}.toml"));
    std::fs::write(&p, FILE.replace("MATTER", matter)).unwrap();
    p
}

fn roemer(args: &[&str], exts: &[&dyn Extension]) -> ExitCode {
    main_with(args.iter().map(|s| s.to_string()).collect(), exts)
}

fn series(out: &Path, name: &str, s: &str) -> Vec<Vec<f64>> {
    let o = roemer::run::output::RunOutput::read(&out.join(format!("{name}.h5"))).unwrap();
    o.series(s).unwrap_or_else(|| panic!("no series {s}")).rows.clone()
}

fn bits(rows: &[Vec<f64>]) -> Vec<Vec<u64>> {
    rows.iter().map(|r| r.iter().map(|v| v.to_bits()).collect()).collect()
}

#[test]
fn the_registry_lists_and_refuses() {
    let reg = Registry::with(&[&LightTest]).unwrap();
    let listing = extensions_listing(&[&LightTest], &reg);
    assert!(listing.starts_with("light_test: test: light on the boxes of an ordinary run\n"), "{listing}");
    assert!(listing.contains("  initial data kind \"light_test:toroidal_pulse\": a weak toroidal electric field (keys: amplitude, width, centre)"), "{listing}");
    assert!(listing.contains("  table [extension.light_test.light]: electromagnetic field on every box (keys: matter)"), "{listing}");
    assert!(listing.contains("  observer kind \"light_test:em_budget\": energy of the field, div E (keys: radius)"), "{listing}");
    // a kind registered twice names its extension, and the program refuses to start
    let e = Registry::with(&[&LightTest, &Clash]).unwrap_err();
    assert_eq!(e, "extension clash: initial data kind 'clash:toroidal_pulse' is registered twice: by clash and by clash");
    assert_eq!(roemer(&["extensions"], &[&LightTest, &Clash]), ExitCode::from(2));
    // without the extension the file is not read; with it, its pieces are checked
    let text = FILE.replace("MATTER", "own");
    let e = roemer::run::runfile::parse(&text).unwrap_err();
    assert!(e.contains("light_test") && e.contains("this program does not have"), "{e}");
    let rf = roemer::run::runfile::parse_with(&text, &reg).unwrap();
    let d = reg.describe(&rf);
    assert!(d.contains("; initial data: a toroidal electric field, A = 0.001, width 1.5; matter on every box: own-light (6 fields); [extension.light_test.light]: electromagnetic field (the extension's own matter)"), "{d}");
    // the memory counts the matter's six fields per point
    let vacuum = roemer::run::runner::memory_estimate_gb(&roemer::run::runfile::parse(&FILE.replace("light_test:toroidal_pulse\"\namplitude = 1e-3\nwidth = 1.5", "flat\"").replace("[extension.light_test.light]\nmatter = \"MATTER\"\n", "").replace("[[observe]]\nkind = \"light_test:em_budget\"\nevery = 0.25\nradius = 3.0\n", "")).unwrap());
    assert!((reg.memory_estimate_gb(&rf) / vacuum - 28.0 / 22.0).abs() < 1e-12);
    for (bad, msg) in [
        (text.replace("matter = \"own\"", "matter = \"plasma\""), "[extension.light_test.light] matter = \"plasma\": \"maxwell\" or \"own\""),
        (text.replace("matter = \"own\"", "mater = \"own\""), "[extension.light_test.light] unknown key 'mater'; did you mean 'matter'?"),
        (text.replace("width = 1.5", "width = -1.0"), "[initial_data] light_test:toroidal_pulse: width = -1: use a positive width"),
        (text.replace("kind = \"light_test:toroidal_pulse\"", "kind = \"light_test:toroidal_puls\""), "did you mean 'light_test:toroidal_pulse'?"),
        (text.replace("radius = 3.0", "radius = \"far\""), "[[observe 1]] light_test:em_budget: radius must be a number"),
        (text.replace("kind = \"light_test:toroidal_pulse\"\namplitude = 1e-3\nwidth = 1.5", "kind = \"flat\""), "[[observe 1]] light_test:em_budget: needs [initial_data] kind = \"light_test:toroidal_pulse\""),
        (text.replace("[evolution]\n", "[device]\nkind = \"gpu\"\n[evolution]\n"), "[device] kind = \"gpu\": the matter \"own-light\" of [extension.light_test.light] is a `Matter` with functions of its own, which run on the processor only"),
    ] {
        let e = roemer::run::runfile::parse_with(&bad, &reg).unwrap_err();
        assert!(e.contains(msg), "{e}\n  expected: {msg}");
    }
    // a table on a fluid run
    let star = "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 0.5\npoints = 25\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[extension.light_test.light]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
    assert!(roemer::run::runfile::parse_with(star, &reg).unwrap_err().contains("[extension.light_test.light] applies to vacuum_tree runs, and this file runs as point_star"));
}

/// Checked and run by `roemer` itself; the extension's own matter gives the built-in Maxwell's bits; a run stopped
/// and resumed gives the straight run's bits; the field's energy is kept.
#[test]
fn an_extension_runs_in_an_ordinary_file() {
    let dir = scratch("run");
    let exts: &[&dyn Extension] = &[&LightTest];
    let own = write_file(&dir, "own", "own");
    let maxwell = write_file(&dir, "maxwell", "maxwell");
    assert_eq!(roemer(&["check", "--data", own.to_str().unwrap()], exts), ExitCode::SUCCESS);
    // without the extension `roemer check` refuses the file
    assert_eq!(roemer(&["check", own.to_str().unwrap()], &[]), ExitCode::FAILURE);
    let out = dir.join("out");
    assert_eq!(roemer(&["run", "--out", out.to_str().unwrap(), own.to_str().unwrap(), maxwell.to_str().unwrap()], exts), ExitCode::SUCCESS);
    let o = roemer::run::output::RunOutput::read(&out.join("own.h5")).unwrap();
    assert_eq!(o.attr("result"), Some("completed to t = 1.5"));
    assert_eq!(o.attr("extension.light_test.light"), Some("electromagnetic field (the extension's own matter)"));
    let b = series(&out, "own", "light_test:em_budget");
    assert_eq!(b.len(), 7, "rows at t = 0, 0.25, …, 1.5");
    assert_eq!(b.last().unwrap()[3], 7.0);
    let (u0, u1) = (b[0][1], b.last().unwrap()[1]);
    println!("U: {u0:e} → {u1:e}; div E rms {:e} → {:e}", b[0][2], b.last().unwrap()[2]);
    assert!(u0 > 0.0 && (u1 / u0 - 1.0).abs() < 0.05, "the field's energy: {u0} → {u1}");
    assert!(b.iter().all(|r| r[2] < 1e-2 * 1e-3), "div E stays small");
    // the extension's matter is the built-in Maxwell's, bit for bit
    assert_eq!(bits(&b), bits(&series(&out, "maxwell", "light_test:em_budget")));
    assert_eq!(bits(&series(&out, "own", "constraints")), bits(&series(&out, "maxwell", "constraints")));
    // stopped after 3 steps and resumed: the straight run's bits, the observer's state carried
    let reg = Arc::new(Registry::with(exts).unwrap());
    let text = std::fs::read_to_string(&own).unwrap();
    let rf = roemer::run::runfile::parse_with(&text, &reg).unwrap();
    let split = dir.join("split");
    let opts = roemer::run::runner::RunOptions::default().registry(reg.clone());
    roemer::run::runner::run_with(&rf, "own", &split, &[], &opts.clone().stop_after_steps(Some(3)), |_| {}).unwrap();
    assert!(split.join("checkpoints/own.ckpt").exists());
    roemer::run::runner::run_with(&rf, "own", &split, &[], &opts, |_| {}).unwrap();
    assert_eq!(bits(&series(&split, "own", "light_test:em_budget")), bits(&b));
    assert_eq!(bits(&series(&split, "own", "constraints")), bits(&series(&out, "own", "constraints")));
    // the runner without the registry: the kind is the extension's
    let e = roemer::run::runner::run(&rf, "own", &dir.join("bare"), &[], |_| {}).unwrap_err();
    assert!(e.contains("needs the extension `light_test`"), "{e}");
}

/// Matter whose three fields grow at the rate x, y, z: what they hold tells the place that it is given.
struct Place;
impl Matter for Place {
    fn name(&self) -> &str {
        "place"
    }
    fn field_names(&self) -> &[&'static str] {
        &["x", "y", "z"]
    }
    fn stress_energy(&self, _: &MatterPoint, _: &MatterDerivs) -> StressEnergy {
        StressEnergy::default()
    }
    fn rhs(&self, p: &MatterPoint, _: &MatterDerivs, out: &mut [f64]) {
        out.copy_from_slice(&p.x);
    }
}
impl Physics for Place {
    fn describe(&self) -> String {
        "the place".into()
    }
    fn matter(&self) -> Option<Arc<dyn Matter>> {
        Some(Arc::new(Place))
    }
}

/// The largest difference between the fields and the time multiplied by the place in the run's coordinates, inside the boxes' bands.
struct Off;
impl Observer for Off {
    fn observe(&mut self, t: f64, view: &View) -> roemer_core::Result<Option<Vec<f64>>> {
        let (centre, mut off) = (view.centre(), 0.0f64);
        for l in 0..view.levels() {
            // (next to the edge the outer boundary comes in)
            let inside = 2.0 * view.spacing(l) + 1e-9;
            off = off.max(view.max(l, |p| {
                let near = (0..3).all(|a| (p.x[a] - centre[a]).abs() <= inside);
                if near { (0..3).map(|a| (p.matter[a] - t * p.x[a]).abs()).fold(0.0, f64::max) } else { 0.0 }
            }));
        }
        Ok(Some(vec![t, off]))
    }
}

struct PlaceTest;
impl Extension for PlaceTest {
    fn name(&self) -> &'static str {
        "place_test"
    }
    fn about(&self) -> &'static str {
        "test: the place that matter is given"
    }
    fn register(&self, r: &mut Registry) -> roemer_core::Result<()> {
        r.section(SectionEntry::new("place_test", |_| Ok(Box::new(Place))))?;
        r.observer(ObserverEntry::new("off", |_| Ok(BuiltObserver::new(["t", "off"], Off))))
    }
}

/// A run whose boxes are not about (0, 0, 0): its matter is given the run's coordinates, also when the run goes on from a checkpoint.
#[test]
fn matter_is_given_the_place_in_the_run() {
    let file = r#"format = 4
defaults = "0.17"
system = "vacuum"
[grid]
spacing = 0.5
points = 25
levels = 2
centre = [10.0, 0.0, -2.0]
[initial_data]
kind = "flat"
[extension.place_test]
[gauge]
lapse = "frozen"
shift = "frozen"
[evolution]
t_end = 0.5
courant = 0.25
dissipation = 0.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "place_test:off"
every = 0.125
"#;
    let dir = scratch("place");
    let reg = Arc::new(Registry::with(&[&PlaceTest]).unwrap());
    let rf = roemer::run::runfile::parse_with(file, &reg).unwrap();
    let opts = roemer::run::runner::RunOptions::default().registry(reg.clone());
    let run = |out: &str, opts: &roemer::run::runner::RunOptions| roemer::run::runner::run_with(&rf, "place", &dir.join(out), &[], opts, |_| {}).unwrap();
    run("straight", &opts);
    run("split", &opts.clone().stop_after_steps(Some(2)));
    assert!(dir.join("split/checkpoints/place.ckpt").exists());
    run("split", &opts);
    let [a, b] = ["straight", "split"].map(|out| series(&dir.join(out), "place", "place_test:off"));
    println!("{a:?}");
    assert_eq!(a.len(), 5);
    assert!(a.iter().all(|r| r[1] < 1e-13), "{a:?}");
    assert_eq!(bits(&a), bits(&b));
}

/// An extension with an older format of its own, which `roemer convert` rewrites as FILE.toml.
struct Older;

impl Extension for Older {
    fn name(&self) -> &'static str {
        "older"
    }
    fn about(&self) -> &'static str {
        "an older format"
    }
    fn claims(&self, text: &str) -> bool {
        text.starts_with("old ")
    }
    fn check(&self, _: &str, _: &str) -> roemer_core::Result<String> {
        Ok("an older file".into())
    }
    fn convert(&self, text: &str) -> Option<roemer_core::Result<String>> {
        Some(Ok(text.replace("old ", "new ")))
    }
}

/// `roemer convert` writes FILE.toml, but not over a file that it was given.
#[test]
fn convert_does_not_replace_what_it_reads() {
    let d = scratch("convert");
    let (par, toml) = (d.join("a.par"), d.join("b.toml"));
    std::fs::write(&par, "old 1").unwrap();
    std::fs::write(&toml, "old 2").unwrap();
    assert_eq!(roemer(&["convert", par.to_str().unwrap()], &[&Older]), ExitCode::SUCCESS);
    assert_eq!(std::fs::read_to_string(d.join("a.toml")).unwrap(), "new 1");
    assert_eq!(roemer(&["convert", toml.to_str().unwrap()], &[&Older]), ExitCode::FAILURE);
    assert_eq!(std::fs::read_to_string(&toml).unwrap(), "old 2");
}
