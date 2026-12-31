//! An extension outside Roemer's workspace, which uses every name of `roemer::extension` and implements every function of its traits. That it compiles and
//! runs shows that extensions of users still do.
//!
//! **It is not edited to make it compile.** If it breaks, an extension of somebody else breaks in the same way. Before version 1.0 a planned break may edit it, in the
//! same commit as the line under "Breaking" in the changelog that tells users what to do. From 1.0 on it stays as it is; what is new comes into a second crate.
//!
//! What it computes has no meaning. Each piece checks what it is given, so that a run fails when the software hands it something else.

use roemer::extension::*;
use std::any::Any;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Equal up to round-off.
fn same(what: &str, a: f64, b: f64) -> Result<()> {
    if (a - b).abs() <= 1e-12 * (1.0 + b.abs()) {
        Ok(())
    } else {
        Err(Error::numerics(format!("guard: {what} is {a:e} and should be {b:e}")))
    }
}

/// The field of the initial data.
fn bump(amplitude: f64, x: [f64; 3]) -> f64 {
    amplitude / (1.0 + x[0] * x[0] + 2.0 * x[1] * x[1] + 3.0 * x[2] * x[2])
}

// ---- matter as functions of a point, for the processor and for cards

struct Wave {
    mass: f64,
}

impl PointMatter for Wave {
    fn name(&self) -> &str {
        "guard-wave"
    }
    fn field_names(&self) -> &[&'static str] {
        &["phi", "pi"]
    }
    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        let (phi, pi, d) = (at.f(0), at.f(1), at.d(0));
        let half = T::c(0.5);
        let v = T::c(self.mass * self.mass) * phi * phi;
        let g = at.dot(&d, &d);
        let l = half * (pi * pi - g - v);
        at.stress_energy(half * (pi * pi + g + v), d.map(|d| pi * d), |a, b| d[a] * d[b] + at.gamma(a, b) * l)
    }
    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
        let (phi, pi, d) = (at.f(0), at.f(1), at.d(0));
        out[0] = at.along_shift(&d) - at.alpha * pi;
        out[1] = at.along_shift(&at.d(1)) + at.alpha * (at.k * pi - at.laplacian(0) + T::c(self.mass * self.mass) * phi) - at.dot(&at.dalpha, &d);
        // the rest of what a point has, in a sum that is zero
        let more = at.beta[0] + at.dbeta[0][1] + at.dd(0, 0, 1) + at.dgamma(0, 1, 2) + at.up(0, 0) + at.sqrt_det() + at.christoffel(0, 1, 1);
        let more = T::choose(more.abs().gt(T::c(1e300)), T::c(1.0), T::c(0.0)) * (more.exp().ln()).max(more).sqrt();
        out[1] += T::choose(more.ne(more), T::c(0.0), more);
    }
    fn radiative(&self, f: usize) -> (f64, f64) {
        assert!(f < 2);
        (0.0, 1.0)
    }
}

// ---- matter as functions of numbers, for the processor only

/// A field that stands still and weighs nothing.
struct Still;

impl Matter for Still {
    fn name(&self) -> &str {
        "guard-still"
    }
    fn field_names(&self) -> &[&'static str] {
        &["still"]
    }
    fn stress_energy(&self, p: &MatterPoint, d: &MatterDerivs) -> StressEnergy {
        let nothing = 0.0 * (p.fields[0] + p.gamma[0] + p.alpha + p.beta[0] + p.ktr + p.x[0] + d.dgamma[0][0] + d.dalpha[0] + d.dbeta[0][0] + d.dfields[0][0]);
        StressEnergy { rho: nothing, s_i: [0.0; 3], s_ij: [0.0; 6], s: 0.0 }
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        out[0] = self.stress_energy(p, d).rho;
    }
    fn radiative(&self, _f: usize) -> (f64, f64) {
        (0.0, 1.0)
    }
    fn as_any(&self) -> Option<&dyn Any> {
        Some(self)
    }
}

/// `[extension.guard.still]`: a table that brings this matter.
struct Table {
    name: String,
}

impl Physics for Table {
    fn describe(&self) -> String {
        format!("a field that stands still, called {}", self.name)
    }
    fn matter(&self) -> Option<Arc<dyn Matter>> {
        Some(Arc::new(Still))
    }
    fn as_any(&self) -> Option<&dyn Any> {
        Some(self)
    }
    fn check(&self, rf: &RunFile) -> Result<()> {
        if rf.observe.is_empty() {
            return Err(Error::run_file("[extension.guard.still] needs an observer"));
        }
        Ok(())
    }
}

// ---- initial data

/// `kind = "guard:bump"`: a field on flat space that is stretched a little.
struct Bump {
    amplitude: f64,
    centre: [f64; 3],
    table: PathBuf,
    /// Read from the table when the run begins.
    stretch: Option<f64>,
}

impl InitialData for Bump {
    fn describe(&self) -> String {
        format!("a bump of {} at {:?}", self.amplitude, self.centre)
    }
    fn inputs(&self) -> Vec<PathBuf> {
        vec![self.table.clone()]
    }
    fn prepare(&mut self, run: &RunInfo) -> Result<()> {
        if run.eos().is_some() || run.atmosphere_density().is_some() || run.rf.observe.is_empty() {
            return Err("guard: vacuum has no fluid, and this run file has observers".into());
        }
        let text = std::fs::read_to_string(&self.table).map_err(|e| Error::io(self.table.display(), &e))?;
        self.stretch = Some(text.trim().parse().map_err(|_| Error::initial_data("guard: the table holds one number"))?);
        Ok(())
    }
    fn at(&self, x: [f64; 3], p: &mut PointState) -> Result<()> {
        let s = self.stretch.ok_or("guard: asked before it was prepared")?;
        let y = [0, 1, 2].map(|a| x[a] - self.centre[a]);
        p.gamma = [s, 0.0, 0.0, s, 0.0, s];
        p.k = [0.0; 6];
        (p.lapse, p.shift) = (0.5, [0.0; 3]);
        p.matter[0] = bump(self.amplitude, y);
        Ok(())
    }
    fn matter(&self) -> Option<Arc<dyn Matter>> {
        None
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        vec![self.centre]
    }
    fn tracking_density(&self, matter: &[f64]) -> Option<f64> {
        Some(matter[0] * matter[0])
    }
    fn far_metric(&self) -> Option<[f64; 6]> {
        self.stretch.map(|s| [s, 0.0, 0.0, s, 0.0, s])
    }
    fn as_any(&self) -> Option<&dyn Any> {
        Some(self)
    }
}

/// `kind = "guard:ball"`: a ball of gas that is not in equilibrium.
struct Ball {
    rho: f64,
    radius: f64,
}

impl Ball {
    fn density(&self, x: [f64; 3]) -> f64 {
        self.rho * (1.0 - (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) / (self.radius * self.radius)).max(0.0)
    }
}

impl InitialData for Ball {
    fn describe(&self) -> String {
        format!("a ball of gas, density {}, radius {}", self.rho, self.radius)
    }
    fn prepare(&mut self, run: &RunInfo) -> Result<()> {
        if run.eos().is_none() || run.atmosphere_density() != Some(1e-10) {
            return Err("guard: the fluid of the run file is missing".into());
        }
        Ok(())
    }
    fn at(&self, x: [f64; 3], p: &mut PointState) -> Result<()> {
        p.density = self.density(x);
        p.pressure = 100.0 * p.density * p.density;
        p.velocity = [0.0; 3];
        Ok(())
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        vec![[0.0; 3]]
    }
}

// ---- observers

/// `kind = "guard:look"`: everything that a view has. At the start it compares with the initial data.
struct Look {
    amplitude: Option<f64>,
    centre: [f64; 3],
    steps: f64,
    last: Option<f64>,
    end: f64,
}

impl Look {
    fn build(a: &ObserverArgs) -> Result<BuiltObserver> {
        if a.series != a.spec.name || a.name.is_empty() || a.rf.observe.is_empty() || !a.out_dir.is_dir() {
            return Err(Error::config("guard: the observer's names or its folder are missing"));
        }
        let bump = a.initial_data.and_then(|d| d.as_any()).and_then(|d| d.downcast_ref::<Bump>());
        if (a.system == SystemKind::VacuumTree) != bump.is_some() {
            return Err(Error::config("guard: the observer does not get its own initial data"));
        }
        let look = Look { amplitude: bump.map(|b| b.amplitude), centre: bump.map_or([0.0; 3], |b| b.centre), steps: 0.0, last: None, end: a.number("end") };
        Ok(BuiltObserver::new(["t", "field", "steps", "volume"], look))
    }
}

impl Observer for Look {
    fn each_step(&self) -> bool {
        true
    }
    fn step(&mut self, t: f64, view: &View) -> Result<()> {
        self.steps += 1.0;
        self.last = Some(t);
        same("the time", t, (self.steps - 1.0) * view.dt())
    }
    fn observe(&mut self, t: f64, view: &View) -> Result<Option<Vec<f64>>> {
        let at = |p: &Point| p.matter.first().copied().unwrap_or(p.density);
        let here = view.sample(self.centre, at)?;
        let volume = view.total(|p| p.sqrt_det());
        if t == 0.0 {
            match self.amplitude {
                Some(a) => {
                    same("the field in the middle", here, a)?;
                    same("the lapse", view.sample(self.centre, |p| p.lapse)?, 0.5)?;
                    same("the metric", view.sample(self.centre, |p| p.gamma[0] + p.gamma[1])?, 1.25)?;
                    same("the largest place", view.max(0, |p| p.x[0].max(p.x[1]).max(p.x[2])), 0.5 * view.spacing(0) * 12.0)?;
                    let n = (12.0 * view.spacing(0)).powi(3) * 1.25f64.powf(1.5);
                    same("the volume", volume, n)?;
                    same("the volume of the level", view.sum(0, |p| p.sqrt_det()), n)?;
                    let (sphere, lapse) = view.sphere(1.5 * view.spacing(0), 4, |p| p.lapse + p.shift[0] + p.k[0])?;
                    if sphere.nodes.len() != lapse.len() {
                        return Err("guard: a value for each node of the sphere".into());
                    }
                    for v in lapse {
                        same("the lapse on the sphere", v, 0.5)?;
                    }
                }
                None => same("the pressure in the middle", view.sample([0.0; 3], |p| p.pressure + p.velocity[0])?, 100.0 * here * here)?,
            }
            if view.levels() != view.finest() + 1 || view.centre() != [0.0; 3] || view.tracked().len() > 1 {
                return Err("guard: the levels, the centre or the bodies are others".into());
            }
        }
        Ok(Some(vec![t, here, self.steps, volume]))
    }
    fn stop_request(&mut self) -> Option<String> {
        self.last.filter(|t| *t >= self.end).map(|_| "guard: the end that was asked for".into())
    }
    fn save(&self) -> Vec<f64> {
        vec![self.steps]
    }
    fn restore(&mut self, saved: &[f64]) -> Result<()> {
        self.steps = *saved.first().ok_or_else(|| Error::checkpoint("guard: one number"))?;
        Ok(())
    }
}

// ---- the keys and the extension

const WAVE: &[KeySpec] = &[KeySpec::new("mass", KeyType::Number).from(0.0).to(10.0).required().doc("m").unit("1/L")];
const TABLE: &[KeySpec] = &[KeySpec::new("name", KeyType::Text).or_word("still").words(&["still", "quiet"])];
const PART: &[KeySpec] = &[KeySpec::new("size", KeyType::Number).above(0.0).below(1.0)];
const BUMP: &[KeySpec] = &[
    KeySpec::new("amplitude", KeyType::Number).or(1e-3).doc("the field in the middle"),
    KeySpec::new("centre", KeyType::Vec3).or_zeros(),
    KeySpec::new("stretch", KeyType::File).required(),
    KeySpec::new("part", KeyType::Tables).keys(PART),
    KeySpec::new("one", KeyType::Table).keys(PART),
    KeySpec::new("count", KeyType::Integer).or_whole(2),
    KeySpec::new("flag", KeyType::Bool).or_flag(false),
    KeySpec::new("numbers", KeyType::Numbers).or_computed("none"),
    KeySpec::new("texts", KeyType::Texts),
];
const BALL: &[KeySpec] = &[KeySpec::new("rho", KeyType::Number).above(0.0).required(), KeySpec::new("radius", KeyType::Number).above(0.0).required()];
const LOOK: &[KeySpec] = &[KeySpec::new("end", KeyType::Number).or(1e9).doc("the time at which the run ends")];

fn bump_of(t: &toml::Table) -> Result<Box<dyn InitialData>> {
    if t["count"].as_integer() != Some(2) || t["flag"].as_bool() != Some(false) {
        return Err(Error::run_file("guard: the defaults are not in the table"));
    }
    let table = t["stretch"].as_str().ok_or("guard: no file")?.into();
    Ok(Box::new(Bump { amplitude: number(t, "amplitude"), centre: vec3(t, "centre"), table, stretch: None }))
}

pub struct Guard;

/// The first line of a run file that only this extension reads.
const OWN: &str = "# guard: a run file of its own";

impl Extension for Guard {
    fn name(&self) -> &'static str {
        "guard"
    }
    fn about(&self) -> &'static str {
        "a guard: that extensions go on compiling and running"
    }
    fn register(&self, r: &mut Registry) -> Result<()> {
        const BOTH: &[SystemKind] = &[SystemKind::VacuumTree, SystemKind::FluidTree];
        r.matter(MatterEntry::new("wave", |t| Ok(Arc::new(Wave { mass: number(t, "mass") }))).keys(WAVE).doc("a scalar field"))?;
        r.section(SectionEntry::new("still", |t| Ok(Box::new(Table { name: t["name"].as_str().unwrap_or("").into() }))).keys(TABLE).systems(&[SystemKind::VacuumTree]).doc("a field that stands still"))?;
        r.initial_data(InitialDataEntry::new("bump", bump_of).keys(BUMP).systems(&[SystemKind::VacuumTree]).start(Start::Own).doc("a bump of the field"))?;
        r.initial_data(InitialDataEntry::new("ball", |t| Ok(Box::new(Ball { rho: number(t, "rho"), radius: number(t, "radius") }))).keys(BALL).systems(&[SystemKind::FluidTree]).start(Start::Chosen))?;
        r.observer(ObserverEntry::new("look", Look::build).keys(LOOK).systems(BOTH).doc("everything that a view has"))?;
        r.observer(ObserverEntry::new("wave_only", Look::build).keys(LOOK).requires(&["bump", "[wave]"]))
    }
    fn claims(&self, text: &str) -> bool {
        text.starts_with(OWN)
    }
    fn check(&self, name: &str, _text: &str) -> Result<String> {
        Ok(format!("{name}: a file that is run by writing a line"))
    }
    fn run(&self, name: &str, _text: &str, out: &Path, log: &mut dyn FnMut(&str)) -> Result<()> {
        log("guard: running a file of its own");
        std::fs::create_dir_all(out).and_then(|_| std::fs::write(out.join(format!("{name}.txt")), "done\n")).map_err(|e| Error::io(out.display(), &e))
    }
    fn convert(&self, _text: &str) -> Option<Result<String>> {
        None
    }
    fn evolves_on_gpu(&self, _text: &str) -> bool {
        false
    }
    fn prepare(&self, _name: &str, _text: &str, _out: &Path) -> Option<Result<Box<dyn Any + Send>>> {
        None
    }
    fn run_prepared(&self, name: &str, text: &str, out: &Path, _prepared: Box<dyn Any + Send>, log: &mut dyn FnMut(&str)) -> Result<()> {
        self.run(name, text, out, log)
    }
}
