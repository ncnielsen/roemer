//! A hole without spin that starts on its stationary 1+log slice, for `verification/stationary-trumpet` (PLAN.md there).
//!
//!     stationary_trumpet run FILE.toml FOLDER     a run as `roemer run` does it: FOLDER/<name>.h5, checkpoints, resumed when started again
//!     stationary_trumpet check FILE.toml...       reads and describes run files, computes nothing
//!     stationary_trumpet accept                   the plan's criteria for the initial data (needs python3 with numpy)
//!
//! The run files are ordinary ones with one more kind of initial data:
//!
//!     [initial_data]
//!     kind = "stationary_trumpet:hole"
//!     position = [x, y, z]       # the hole, not on a point of the grid
//!     mass = 1.0                 # optional
//!     coordinates = "driver"     # the default: those in which the shift is at rest for the Gamma driver with eta = 1/mass; or "isotropic"
//!
//! Lapse and shift are the slice's own: `[gauge] initial` has no effect. The formulas are in `shared/trumpet.rs`.
//! Tests: `cargo test --release -p roemer-gpu --test stationary_trumpet` (that file takes in this one, so that `cargo test` runs them).
#[path = "shared/trumpet.rs"]
mod trumpet;

use roemer_core::run::extension::Extension;
use roemer_core::run::registry::{InitialData, InitialDataEntry, KeySpec, KeyType, PointState, Registry, RunInfo, Start};
use roemer_core::run::{runfile, runner};
use roemer_core::spacetime::z4c::{DriverCoefficient, Shift, Z4cParams, Z4C_FIELDS, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA};
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::path::Path;
use std::process::ExitCode;
use std::sync::Arc;
use trumpet::Trumpet;

/// The extension's name and that of its initial data: `kind = "stationary_trumpet:hole"`.
const NAME: &str = "stationary_trumpet";
const HOLE: &str = "hole";

/// The damping of the Gamma driver, times the mass, for which the coordinates `"driver"` are solved.
const ETA: f64 = 1.0;

struct Hole {
    /// Coordinates in which the shift is at rest too, or isotropic ones.
    driver: bool,
    mass: f64,
    position: [f64; 3],
    /// Solved before the first point.
    slice: Option<Trumpet>,
}

impl InitialData for Hole {
    fn describe(&self) -> String {
        format!("a hole of mass {} at {:?} on its stationary 1+log slice, with that slice's lapse and shift, in {}", self.mass, self.position, if self.driver { "the coordinates at rest for the Gamma driver" } else { "isotropic coordinates" })
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        vec![self.position]
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
    fn prepare(&mut self, run: &RunInfo) -> roemer_core::Result<()> {
        self.fits(run.rf)?;
        self.slice = Some(if self.driver { Trumpet::driver(ETA)? } else { Trumpet::isotropic() });
        Ok(())
    }
    fn at(&self, x: [f64; 3], p: &mut PointState) -> roemer_core::Result<()> {
        let slice = self.slice.as_ref().ok_or("the slice is not solved yet")?;
        (p.gamma, p.k, p.lapse, p.shift) = slice.adm(self.mass, std::array::from_fn(|a| x[a] - self.position[a])).ok_or(OFF_THE_SLICE)?;
        Ok(())
    }
}

impl Hole {
    /// The coordinates `"driver"` belong to one shift condition.
    fn fits(&self, rf: &runfile::RunFile) -> Result<(), String> {
        let shift = rf.gauge.params.gauge.shift;
        match shift {
            _ if !self.driver => Ok(()),
            Shift::GammaDriver { eta, coefficient: DriverCoefficient::ThreeQuarters } if (eta * self.mass - ETA).abs() < 1e-12 => Ok(()),
            _ => Err(format!("coordinates = \"driver\" are solved for the Gamma driver with eta = {} (1/mass), not for {shift:?}: change [gauge], or use coordinates = \"isotropic\"", ETA / self.mass)),
        }
    }
}

const OFF_THE_SLICE: &str = "a point lies on the hole, or farther from it than 10⁴ masses: move the hole by half a cell";

/// The slice of a hole at `position` (coordinates of the box) on every point of `g`.
fn fill(slice: &Trumpet, g: &mut Z4cGrid, mass: f64, position: [f64; 3]) -> Result<(), String> {
    g.fill_from_adm(|x| slice.adm(mass, std::array::from_fn(|a| x[a] - position[a])).unwrap_or(([f64::NAN; 6], [f64::NAN; 6], f64::NAN, [f64::NAN; 3])));
    match g.raw().iter().all(|v| v.is_finite()) {
        true => Ok(()),
        false => Err(OFF_THE_SLICE.into()),
    }
}

fn hole(t: &toml::Table) -> roemer_core::Result<Box<dyn InitialData>> {
    let number = |v: &toml::Value| v.as_float().or(v.as_integer().map(|i| i as f64));
    let mass = t.get("mass").map_or(Some(1.0), number).ok_or("mass: a number")?;
    if !(mass > 0.0 && mass.is_finite()) {
        return Err(format!("mass = {mass}: use a positive mass").into());
    }
    let p: Vec<f64> = t.get("position").and_then(|v| v.as_array()).ok_or("position = [x, y, z] is missing")?.iter().filter_map(number).collect();
    let driver = match t.get("coordinates").and_then(|v| v.as_str()).unwrap_or("driver") {
        "driver" => true,
        "isotropic" => false,
        c => return Err(format!("coordinates = \"{c}\": use \"driver\" or \"isotropic\"").into()),
    };
    Ok(Box::new(Hole { driver, mass, position: p.try_into().map_err(|_| "position: three numbers")?, slice: None }))
}

struct StationaryTrumpet;

impl Extension for StationaryTrumpet {
    fn name(&self) -> &'static str {
        NAME
    }
    fn about(&self) -> &'static str {
        "a hole that starts on its stationary 1+log slice"
    }
    fn register(&self, r: &mut Registry) -> roemer_core::Result<()> {
        const KEYS: &[KeySpec] = &[KeySpec::new("position", KeyType::Vec3).doc("the hole"), KeySpec::new("mass", KeyType::Number).doc("its mass (default 1)"), KeySpec::new("coordinates", KeyType::Text).doc("\"driver\" (default) or \"isotropic\"")];
        r.initial_data(InitialDataEntry::new(HOLE, hole).keys(KEYS).start(Start::Own).doc("a hole without spin on its stationary 1+log slice"))
    }
}

type Anything<T> = Result<T, Box<dyn std::error::Error>>;

/// The run file with the program's pieces, checked as `roemer check` does.
fn read(path: &Path) -> Anything<(runfile::RunFile, String, Arc<Registry>)> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let reg = Arc::new(Registry::with(&[&StationaryTrumpet])?);
    let rf = runfile::parse_with(&text, &reg)?;
    reg.validate(&rf)?;
    reg.check_layout(&rf)?;
    if let Some(d) = reg.initial_data_of(&rf)? {
        d.as_any().and_then(|a| a.downcast_ref::<Hole>()).map_or(Ok(()), |h| h.fits(&rf))?;
    }
    Ok((rf, text, reg))
}

/// The commit of the sources, for the output: `ROEMER_GIT_COMMIT` when it is set, else git's.
fn commit() -> String {
    let git = |args: &[&str]| {
        let o = std::process::Command::new("git").arg("-C").arg(env!("CARGO_MANIFEST_DIR")).args(args).output().ok().filter(|o| o.status.success())?;
        Some(String::from_utf8_lossy(&o.stdout).trim().to_string())
    };
    if let Some(c) = std::env::var("ROEMER_GIT_COMMIT").ok().filter(|c| !c.trim().is_empty()) {
        return c.trim().to_string();
    }
    let changed = git(&["status", "--porcelain", "--untracked-files=no"]).is_some_and(|s| !s.is_empty());
    git(&["rev-parse", "--short=12", "HEAD"]).map_or("unknown".into(), |c| if changed { c + "-modified" } else { c })
}

fn run(file: &Path, folder: &Path) -> Anything<()> {
    let (rf, text, reg) = read(file)?;
    let name = file.file_stem().and_then(|s| s.to_str()).ok_or("the run file needs a name")?;
    let (commit, format) = (commit(), runfile::format_of(&text).unwrap_or(runfile::FORMAT).to_string());
    let attrs = [("format", format.as_str()), ("version", env!("CARGO_PKG_VERSION")), ("git_commit", commit.as_str()), ("run_file", text.as_str())];
    let options = roemer_gpu::gpu_options().registry(reg);
    runner::run_with(&rf, name, folder, &attrs, &options, |line| println!("{line}"))?;
    Ok(())
}

fn check(files: &[String]) -> Anything<()> {
    for f in files {
        let (rf, _, reg) = read(Path::new(f)).map_err(|e| format!("{f}: {e}"))?;
        println!("{f}: {}", reg.describe(&rf));
    }
    Ok(())
}

/// What a Python program prints: one line of numbers for each of `values`.
fn python(program: &[&str], values: Vec<String>) -> Anything<Vec<Vec<f64>>> {
    let o = std::process::Command::new("python3").args(["-I", "-B"]).args(program).args(&values).output().map_err(|e| format!("python3: {e}"))?;
    if !o.status.success() {
        return Err(String::from_utf8_lossy(&o.stderr).into());
    }
    let lines = String::from_utf8(o.stdout)?.lines().map(|l| l.split(' ').map(|v| v.parse()).collect::<Result<Vec<f64>, _>>()).collect::<Result<Vec<_>, _>>()?;
    Ok(lines)
}

/// The driver's coordinates against the second solver at 200 radii from 10⁻⁴ to 200: the largest differences of R(r), of γ̃ along the radius and of
/// γ̃ across it.
fn against_the_second_solver(slice: &Trumpet) -> Anything<[f64; 3]> {
    let radii: Vec<f64> = (0..200).map(|i| 1.0001e-4 * 1.9998e6f64.powf(i as f64 / 199.0)).collect();
    let theirs = python(&[concat!(env!("CARGO_MANIFEST_DIR"), "/../verification/stationary-trumpet/exact_slice.py")], radii.iter().map(|r| format!("{r:e}")).collect())?;
    if theirs.len() != radii.len() {
        return Err("the second solver printed fewer lines".into());
    }
    let mut most = [0.0f64; 3];
    for (r, t) in radii.iter().zip(&theirs) {
        let p = slice.at(*r).ok_or("a radius outside the table")?;
        let parts = |areal: f64, q: f64| [areal, q.powf(4.0 / 3.0), q.powf(-2.0 / 3.0)];
        let (a, b) = (parts(p.areal, p.q), parts(t[1], t[2]));
        (0..3).for_each(|i| most[i] = most[i].max((a[i] - b[i]).abs()));
    }
    Ok(most)
}

/// Lapse and areal radius against the separate program of check 7 at the throat, on the horizon and at 50 isotropic radii from 0.01 to 300.
/// Returns the largest differences (α at the same R, R at the same α).
fn against_the_reference(slice: &Trumpet) -> Anything<(f64, f64)> {
    let mut mine = vec![(0.0, trumpet::throat()), (trumpet::far(2.0).0, 2.0)];
    for i in 0..50 {
        let p = slice.at(0.01 * 30000f64.powf(i as f64 / 49.0)).ok_or("a radius outside the table")?;
        mine.push((p.alpha, p.areal));
    }
    let code = "import sys\nsys.path.insert(0, sys.argv[1])\nimport trumpet\nfor p in sys.argv[2:]:\n    a, R = map(float, p.split(','))\n    print(repr(trumpet.lapse(R)) if a > 0 else 0.0, repr(trumpet.radius(a)))";
    let theirs = python(&["-c", code, concat!(env!("CARGO_MANIFEST_DIR"), "/../verification/new-checks-0.16b/reference")], mine.iter().map(|(a, r)| format!("{a:e},{r:e}")).collect())?;
    if theirs.len() != mine.len() {
        return Err("the reference printed fewer lines".into());
    }
    Ok(mine.iter().zip(&theirs).fold((0.0, 0.0), |m: (f64, f64), (p, q)| (m.0.max((p.0 - q[0]).abs()), m.1.max((p.1 - q[1]).abs()))))
}

/// The box and the spacing of the finest box of the run "low" (n = 65) and of the run "high" (n = 129); n = 193: the same box with M/64.
fn finest_box(slice: &Trumpet, n: usize) -> (Z4cGrid, [f64; 3]) {
    let h = 3.0 / (n - 1) as f64;
    let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    let position = [0.5 * h; 3];
    fill(slice, &mut g, 1.0, position).expect("the slice on the box");
    (g, position)
}

/// Hamiltonian and momentum constraint for r > 0.5M, away from the faces of the box: [largest |H|, largest |M|, rms H, rms |M|].
fn constraints(slice: &Trumpet, n: usize) -> [f64; 4] {
    let (g, position) = finest_box(slice, n);
    let (ham, mom) = g.constraint_fields(None);
    let (mut v, mut count) = ([0.0f64; 4], 0.0);
    for p in 0..n * n * n {
        let x = g.point(p / (n * n), (p / n) % n, p % n);
        // the same region for both spacings: |x| at most 1.25M
        let r = (0..3).map(|a| (x[a] - position[a]).powi(2)).sum::<f64>().sqrt();
        if r <= 0.5 || x.iter().any(|c| c.abs() > 1.25) {
            continue;
        }
        v[0] = v[0].max(ham[p].abs());
        v[1] = v[1].max(mom[p].abs());
        v[2] += ham[p] * ham[p];
        v[3] += mom[p] * mom[p];
        count += 1.0;
        assert!(ham[p].is_finite() && mom[p].is_finite(), "no constraint at {x:?}");
    }
    [v[0], v[1], (v[2] / count).sqrt(), (v[3] / count).sqrt()]
}

/// The rate of change of every kind of field from Roemer's own right-hand side (default Z4c and lapse, no dissipation), for r > 0.5M and |x| at most
/// 1.2M: (name, largest, rms).
fn rates(slice: &Trumpet, n: usize, shift: Shift) -> Vec<(&'static str, f64, f64)> {
    let (g, position) = finest_box(slice, n);
    let rate = g.rhs(&Z4cParams::default().with_shift(shift), 0.0);
    let inside: Vec<usize> = (0..n * n * n)
        .filter(|p| {
            let x = g.point(p / (n * n), (p / n) % n, p % n);
            (0..3).map(|a| (x[a] - position[a]).powi(2)).sum::<f64>().sqrt() > 0.5 && x.iter().all(|c| c.abs() <= 1.2)
        })
        .collect();
    [("chi", Z_CHI, 1), ("gt", Z_GT, 6), ("Khat", Z_KHAT, 1), ("At", Z_AT, 6), ("Theta", Z_THETA, 1), ("Gamma", Z_GAM, 3), ("lapse", Z_ALPHA, 1), ("shift", Z_BETA, 3)]
        .map(|(name, first, count)| {
            let values = inside.iter().flat_map(|p| &rate[p * Z4C_FIELDS + first..p * Z4C_FIELDS + first + count]);
            let (most, sum) = values.fold((0.0f64, 0.0), |(m, s), v| (m.max(v.abs()), s + v * v));
            (name, most, (sum / (inside.len() * count) as f64).sqrt())
        })
        .to_vec()
}

/// The plan's section "Initial data". Returns whether all three criteria are met.
fn accept() -> Anything<bool> {
    let slice = Trumpet::isotropic();
    let say = |ok: bool, text: String| {
        println!("{} {text}", if ok { "met   " } else { "MISSED" });
        ok
    };
    let falls = |text: &str, low: f64, high: f64| {
        let order = (low / high).log2();
        say(order >= 3.5, format!("{text} for r > 0.5M: {low:.3e} at M/21.33, {high:.3e} at M/42.67, order {order:.2}, wanted 3.5"))
    };
    let (lapse, areal) = against_the_reference(&slice)?;
    println!("Isotropic coordinates: throat at R = {:.8}M, lapse on the horizon {:.8}, K there {:.8}/M", trumpet::throat(), trumpet::far(2.0).0, slice.at(trumpet::horizon_radius()).unwrap().k());
    let mut all = say(lapse <= 1e-8 && areal <= 1e-8, format!("1. against the separate program at 52 places: lapse {lapse:.1e}, areal radius {areal:.1e}M, allowed 1e-8"));
    let r = trumpet::horizon_radius();
    all &= say((r - 0.8304).abs() < 5e-5, format!("2. the horizon at the isotropic radius {r:.8}M, the paper 0.8304M"));
    const NORMS: [&str; 4] = ["largest |H|", "largest |M|", "rms of H", "rms of |M|"];
    let (low, high) = (constraints(&slice, 65), constraints(&slice, 129));
    for (q, name) in NORMS.iter().enumerate() {
        all &= falls(&format!("3. {name}"), low[q], high[q]);
    }
    let slice = Trumpet::driver(ETA)?;
    let (mut a, mut b) = (0.5, 2.0);
    while b - a > 1e-12 {
        let m = 0.5 * (a + b);
        if slice.at(m).unwrap().areal < 2.0 { a = m } else { b = m }
    }
    println!("The driver's coordinates, eta = {ETA}/M: the horizon at r = {a:.8}M, q there {:.8}", slice.at(a).unwrap().q);
    let [areal, along, across] = against_the_second_solver(&slice)?;
    all &= say(areal <= 1e-8 && along <= 1e-8 && across <= 1e-8, format!("4. against the second solver at 200 radii to 200M: R(r) {areal:.1e}M, gamma~ along the radius {along:.1e}, across it {across:.1e}, allowed 1e-8"));
    let (low, high) = (constraints(&slice, 65), constraints(&slice, 129));
    for (q, name) in NORMS.iter().enumerate() {
        all &= falls(&format!("5. {name}"), low[q], high[q]);
    }
    // reported between M/21.33 and M/42.67, where the largest rate of At was missed; required between M/42.67 and M/64 (PLAN.md, its last section)
    let [low, high, finer] = [65, 129, 193].map(|n| rates(&slice, n, Shift::gamma_driver(ETA)));
    for ((l, h), f) in low.iter().zip(&high).zip(&finer) {
        let name = l.0;
        for (norm, l, h, f) in [("largest", l.1, h.1, f.1), ("rms", l.2, h.2, f.2)] {
            let (coarse, order) = ((l / h).log2(), (h / f).ln() / 1.5f64.ln());
            let text = format!("6. {norm} rate of change of {} for r > 0.5M: {l:.3e}, {h:.3e}, {f:.3e} at M/21.33, M/42.67, M/64; order {coarse:.2} (reported), then {order:.2}, wanted 3.5", name);
            all &= say(order >= 3.5, text);
        }
    }
    println!("{}", if all { "the initial data are accepted" } else { "the initial data are NOT accepted" });
    Ok(all)
}

fn main() -> ExitCode {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let done = match a.first().map(|s| s.as_str()) {
        Some("run") if a.len() == 3 => run(Path::new(&a[1]), Path::new(&a[2])).map(|()| true),
        Some("check") if a.len() > 1 => check(&a[1..]).map(|()| true),
        Some("accept") if a.len() == 1 => accept(),
        _ => {
            eprintln!("stationary_trumpet run FILE.toml FOLDER | check FILE.toml... | accept");
            return ExitCode::from(2);
        }
    };
    match done {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::from(1),
        Err(e) => {
            eprintln!("stationary_trumpet: {e}");
            ExitCode::from(3)
        }
    }
}

#[cfg(test)]
#[path = "shared/hole_shape.rs"]
mod hole_shape;

#[cfg(test)]
mod tests {
    use super::hole_shape::Shape;
    use super::*;
    use roemer_core::run::output::RunOutput;

    /// The equation, the crossing, the two forms where both hold, and the integral for ln(r/R) against the ordinary differential equation.
    #[test]
    fn the_slice_solves_its_equations() {
        let slice = Trumpet::isotropic();
        let mut last = 0.0;
        for i in 0..4000 {
            let r = 1e-3 * 1e6f64.powf(i as f64 / 3999.0);
            let p = slice.at(r).unwrap();
            let left = p.alpha * p.alpha - 1.0 + 2.0 / p.areal - p.b().powi(2);
            assert!(left.abs() < 1e-13, "r = {r}: {left:e}");
            assert!(p.alpha > last, "the lapse grows outwards, also through the crossing");
            last = p.alpha;
            // ∂_t α = 0 in the areal radius: β^R dα/dR = 2αK, with K from the shift
            let k = p.b_slope() + 2.0 * p.b() / p.areal;
            assert!((k - p.k()).abs() < 1e-12 * p.k().max(1e-3), "r = {r}: K = {k}, {}", p.k());
            if p.areal > 1.8 {
                assert!((r / p.areal - trumpet::ln_ratio(p.areal).exp()).abs() < 1e-12, "r = {r}");
            }
            // d ln r = dR/(αR), by differences
            let e = 1e-3;
            let at = |f: f64| slice.at(r * f64::exp(f * e)).unwrap();
            let d = (8.0 * (at(1.0).areal - at(-1.0).areal) - (at(2.0).areal - at(-2.0).areal)) / (12.0 * e);
            assert!((d / (p.alpha * p.areal) - 1.0).abs() < 1e-9 || r < 0.02, "r = {r}: {d}");
            let d = (8.0 * (at(1.0).alpha - at(-1.0).alpha) - (at(2.0).alpha - at(-2.0).alpha)) / (12.0 * e);
            assert!((d - p.slope * p.alpha * p.areal).abs() < 1e-10, "r = {r}: {d}");
        }
        for areal in [1.8, 1.9, 2.0] {
            let (a, d) = trumpet::far(areal);
            let (back, slope) = trumpet::near_crossing(a);
            assert!((back - areal).abs() < 1e-13 && (slope * d - 1.0).abs() < 1e-12, "R = {areal}: {back}, {}", slope * d);
        }
        // r = R − M far away
        let p = slice.at(5000.0).unwrap();
        assert!((p.areal - 5001.0).abs() < 1e-3, "{}", p.areal);
        // at the throat α ~ r^1.0915 (the paper, after its Eq. 58)
        let (x, y) = (slice.at(2e-4).unwrap().alpha, slice.at(4e-4).unwrap().alpha);
        assert!(((y / x).log2() - 1.0915).abs() < 1e-3, "{}", (y / x).log2());
    }

    #[test]
    fn the_initial_data_are_accepted() {
        if python(&["-c", "import numpy"], vec![]).is_err() {
            println!("skipped: the reference programs need python3 with numpy");
            return;
        }
        assert!(accept().unwrap());
    }

    /// Signs and factors in Roemer's conventions: from Roemer's own right-hand side, every field of the slice is at rest (its rate falls with the
    /// fourth order of the differences) for a fixed shift, and the lapse under 1+log slicing with advection.
    #[test]
    fn the_slice_is_at_rest_for_roemers_equations_except_the_shift() {
        let slice = Trumpet::isotropic();
        for shift in [Shift::Frozen, Shift::gamma_driver(1.0)] {
            for ((name, a, _), (_, b, _)) in rates(&slice, 65, shift).into_iter().zip(rates(&slice, 129, shift)).filter(|r| r.0.0 != "shift") {
                assert!(b < 1e-3 && (a / b).log2() > 3.0, "{name}: {a:e}, {b:e}");
            }
        }
    }

    /// In isotropic coordinates the shift is NOT at rest for Roemer's Gamma driver, ∂_t β^i = ¾Γ̃^i − ηβ^i + β^j ∂_j β^i: Γ̃^i = 0 here, so β^i would have to solve
    /// β^j ∂_j β^i = ηβ^i, which it does not. The rate is the exact one, β^r (dβ^r/dr − η) along the radius, at every spacing.
    /// (The driver with a second field and without advection, ∂_t β^i = ¾B^i, ∂_t B^i = ∂_t Γ̃^i − ηB^i, has B^i = 0 on this slice and leaves it at
    /// rest for every η. Roemer's is another equation, not that one integrated once with this start value.)
    #[test]
    fn the_isotropic_shift_is_not_at_rest_for_the_gamma_driver() {
        let slice = Trumpet::isotropic();
        for eta in [1.0, 2.0] {
            let (g, position) = finest_box(&slice, 129);
            let rate = g.rhs(&Z4cParams::default().with_shift(Shift::gamma_driver(eta)), 0.0);
            let (i, j) = (96, 64);
            let x: [f64; 3] = std::array::from_fn(|a| g.point(i, j, j)[a] - position[a]);
            let r = x.iter().map(|v| v * v).sum::<f64>().sqrt();
            let p = slice.at(r).unwrap();
            let shift = r * p.b() / p.areal;
            let gradient = p.b() / p.areal + p.alpha * p.areal * (p.b_slope() / p.areal - p.b() / p.areal.powi(2));
            let expected = shift * (gradient - eta) * x[0] / r;
            let found = rate[g.index(i, j, j) + Z_BETA];
            println!("eta = {eta}, r = {r:.3}: shift {shift:.4}, its rate {found:.5}, exact {expected:.5}");
            assert!((found - expected).abs() < 1e-4 && found.abs() > 0.1, "{found}, {expected}");
        }
    }

    /// The equation for the driver's coordinates, by differences of the products as they stand, and the two ends.
    #[test]
    fn the_driver_is_at_rest_in_its_coordinates() {
        let slice = Trumpet::driver(ETA).unwrap();
        for i in 0..2000 {
            let r = 0.01 * 2e4f64.powf(i as f64 / 1999.0);
            let e = 0.01;
            let at = |f: f64| slice.at(r * f64::exp(f * e)).unwrap();
            let d = |f: &dyn Fn(f64) -> f64| (45.0 * (f(1.0) - f(-1.0)) - 9.0 * (f(2.0) - f(-2.0)) + f(3.0) - f(-3.0)) / (60.0 * e);
            let p = at(0.0);
            assert!((d(&|f| at(f).areal) / (p.q * p.alpha * p.areal) - 1.0).abs() < 1e-9, "r = {r}: dR/dr");
            let shift = |f: f64| r * f64::exp(f * e) * at(f).b() / (at(f).areal * at(f).q);
            let connection = -(d(&|f| at(f).q.powf(-4.0 / 3.0)) + 2.0 * (p.q.powf(-4.0 / 3.0) - p.q.powf(2.0 / 3.0))) / r;
            let rest = 0.75 * connection - ETA * shift(0.0) + shift(0.0) * d(&shift) / r;
            assert!(rest.abs() < 1e-9 / r.min(1.0), "r = {r}: {rest:e}");
        }
        let (near, far) = (slice.at(1e-3).unwrap(), slice.at(5000.0).unwrap());
        assert!((near.q - 1.0).abs() < 1e-6 && (far.q - 1.0).abs() < 1e-3 && (far.areal / 5000.0 - 1.0).abs() < 1e-5, "{near:?}, {far:?}");
        // another damping or shift than the one solved for is refused
        let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../verification/stationary-trumpet/runs/smoke.toml")).unwrap();
        let file = std::env::temp_dir().join(format!("stationary_trumpet_{}.toml", std::process::id()));
        for (text, ok) in [(text.clone(), true), (text.replace("eta = 1.0", "eta = 0.5"), false), (text.replace("eta = 1.0", "shift = \"frozen\""), false), (text.replace("eta = 1.0", "eta = 0.5").replace("\"driver\"", "\"isotropic\""), true)] {
            std::fs::write(&file, &text).unwrap();
            assert_eq!(read(&file).is_ok(), ok, "{text}");
        }
        std::fs::remove_file(&file).unwrap();
    }

    /// The run files of the plan are read and checked, and have the plan's grids.
    #[test]
    fn the_run_files_are_right() {
        let folder = concat!(env!("CARGO_MANIFEST_DIR"), "/../verification/stationary-trumpet/runs");
        for (name, finest, edge) in [("low", 6.0 / 128.0, 192.0), ("medium", 4.0 / 128.0, 192.0), ("high", 3.0 / 128.0, 192.0), ("near-default", 6.0 / 128.0, 48.0), ("near-plain", 6.0 / 128.0, 48.0), ("coarse", 6.0 / 64.0, 192.0)] {
            let (rf, _, reg) = read(&Path::new(folder).join(format!("{name}.toml"))).unwrap_or_else(|e| panic!("{name}: {e}"));
            let g = &rf.grid;
            assert_eq!(g.spacing / (1u64 << (g.levels - 1)) as f64, finest, "{name}");
            assert_eq!(g.spacing * (g.points - 1) as f64 / 2.0, edge, "{name}");
            assert_eq!(reg.initial_data_of(&rf).unwrap().unwrap().positions(), vec![[0.5 * finest; 3]], "{name}");
            assert_eq!(rf.evolution.outer_edge.name(), if name == "near-plain" { "sommerfeld" } else { "interior_rate" }, "{name}");
        }
    }

    /// The largest |γ̃_xx − its exact value| on the axis y = z = 0 at the last output, from the horizon to `far`, and the time of that output: the
    /// measure of `verification/stationary-trumpet/judge.py`. A radius is taken from the finest box that has it, without the four points next to each
    /// face of a box.
    fn change_of_the_metric(folder: &Path, name: &str, hole: [f64; 3], far: f64) -> (f64, f64) {
        let o = RunOutput::read(&folder.join(format!("{name}.h5"))).unwrap();
        assert!(o.attr("result").is_some_and(|r| r.starts_with("completed")), "{name}: {:?}", o.attr("result"));
        let slice = Trumpet::driver(ETA).unwrap();
        let (mut low, mut high) = (0.5, 2.0);
        while high - low > 1e-12 {
            let m = 0.5 * (low + high);
            if slice.at(m).unwrap().areal < 2.0 { low = m } else { high = m }
        }
        let horizon = high;
        let last = o.series("fields").unwrap().rows.len() - 1;
        let t = o.series("fields").unwrap().rows[last][0];
        let file = hdf5_pure::File::open(folder.join(format!("{name}_fields/{last:06}.h5"))).unwrap();
        let blocks = o.series("fields_blocks").unwrap();
        let of = |b: &[f64], c: &str| b[blocks.columns.iter().position(|x| x == c).unwrap()];
        let mut mine: Vec<&Vec<f64>> = blocks.rows.iter().filter(|b| of(b, "output") as usize == last).collect();
        mine.sort_by(|a, b| of(b, "level").total_cmp(&of(a, "level")));
        let (mut worst, mut covered, mut points) = (0.0f64, 0.0f64, 0);
        for b in mine {
            let (nx, ny, h) = (of(b, "nx") as usize, of(b, "ny") as usize, of(b, "dx"));
            let row = (0..ny).find(|&j| (of(b, "y0") + j as f64 * h).abs() < 1e-9).expect("points with y = 0");
            assert!(of(b, "z0").abs() < 1e-9);
            let values = file.dataset(&format!("level{}_box{}/gt_xx", of(b, "level") as usize, of(b, "box") as usize)).unwrap().read_f64().unwrap();
            let mut reach = covered;
            for i in 4..nx - 4 {
                let x = of(b, "x0") + i as f64 * h;
                reach = reach.max(x.abs());
                let away = [x - hole[0], -hole[1], -hole[2]];
                let r = away.iter().map(|v| v * v).sum::<f64>().sqrt();
                if x.abs() <= covered || r < horizon || r > far {
                    continue;
                }
                let q = slice.at(r).unwrap().q;
                let exact = q.powf(-2.0 / 3.0) + (q.powf(4.0 / 3.0) - q.powf(-2.0 / 3.0)) * (away[0] / r).powi(2);
                let off = (values[row * nx + i] - exact).abs();
                assert!(off.is_finite(), "{name}: not finite at r = {r}");
                worst = worst.max(off);
                points += 1;
            }
            covered = reach;
        }
        assert!(points > 8, "{name}: only {points} points on the axis");
        (worst, t)
    }

    /// The criteria of `verification/stationary-trumpet/PLAN.md`: at most 0.12 %, the paper's own change, at the spacing of the run "low", and a change that
    /// falls with third order or better.
    const ALLOWED: f64 = 0.0012;
    const ORDER: f64 = 3.0;

    /// The published shape of the slice (Hannam et al. 2008) and the criteria of check 7 of `verification/new-checks-0.16b`: areal radius of the throat,
    /// lapse on the horizon, K there.
    const SHAPE: [(&str, f64, f64); 3] = [("throat", 1.31241, 0.01), ("lapse", 0.376179, 0.002), ("K", 0.066811, 0.01)];

    /// A short run on the processor: three boxes to 6M, spacings M/8 and M/10.7 on the finest, to 1.5M; the metric measured to 3M, which the outer edge
    /// has not reached. Both spacings are coarser than those of the comparisons.
    #[test]
    fn the_metric_keeps_its_shape_from_the_horizon_outwards() {
        let folder = std::env::temp_dir().join(format!("stationary_trumpet_short_{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        let low = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/../verification/stationary-trumpet/runs/low.toml")).unwrap();
        let change = |points: usize| {
            let clock = std::time::Instant::now();
            let spacing = 12.0 / (points - 1) as f64;
            let place = spacing / 8.0;
            let mut text = low.clone();
            for (from, to) in [
                ("spacing = 6.0", format!("spacing = {spacing}")),
                ("points = 65", format!("points = {points}")),
                ("levels = 8", "levels = 3".into()),
                ("[0.0234375, 0.0234375, 0.0234375]", format!("[{place}, {place}, {place}]")),
                ("t_end = 51.0", "t_end = 1.5".into()),
                ("kind = \"gpu\"", "kind = \"cpu\"".into()),
                ("every = 10.0", "every = 1.5".into()),
            ] {
                assert_eq!(text.matches(from).count(), 1, "{from}");
                text = text.replace(from, &to);
            }
            let name = format!("n{points}");
            let file = folder.join(format!("{name}.toml"));
            std::fs::write(&file, text).unwrap();
            run(&file, &folder).unwrap();
            let (off, t) = change_of_the_metric(&folder, &name, [place; 3], 3.0);
            println!("finest M/{:.1}, t = {t}M: largest change of the metric {:.5} % ({:.0} s)", 4.0 / spacing, 100.0 * off, clock.elapsed().as_secs_f64());
            assert!((t - 1.5).abs() < 1e-9);
            let h5 = folder.join(format!("{name}.h5"));
            let shape = Shape::of(&RunOutput::read(&h5).unwrap(), &h5, 1, [place; 3]).unwrap();
            let shape = [shape.throat, shape.lapse, shape.curvature];
            for ((what, published, _), v) in SHAPE.iter().zip(shape) {
                println!("  {what} {v:.6}, published {published} ({:+.3} %)", 100.0 * (v / published - 1.0));
            }
            (off, shape)
        };
        let ((coarse, _), (fine, shape)) = (change(25), change(33));
        for ((what, published, allowed), v) in SHAPE.iter().zip(shape) {
            assert!((v / published - 1.0).abs() <= *allowed, "{what}: {v}");
        }
        let order = (coarse / fine).ln() / (4.0f64 / 3.0).ln();
        println!("order {order:.2}");
        assert!(fine <= ALLOWED, "{fine}");
        assert!(order >= ORDER, "order {order}");
        std::fs::remove_dir_all(&folder).unwrap();
    }

    /// The comparison itself: its runs "low" and "high" to 50M, and its two criteria.
    #[test]
    #[ignore = "about 45 minutes on an RTX 4090"]
    fn the_metric_changes_no_more_than_the_papers_in_50_m() {
        assert!(roemer_gpu::gpu_available(), "this comparison needs a graphics card");
        let folder = std::env::temp_dir().join(format!("stationary_trumpet_long_{}", std::process::id()));
        let [low, high] = [("low", 0.0234375), ("high", 0.01171875)].map(|(name, place)| {
            run(Path::new(&format!("{}/../verification/stationary-trumpet/runs/{name}.toml", env!("CARGO_MANIFEST_DIR"))), &folder).unwrap();
            let (off, t) = change_of_the_metric(&folder, name, [place; 3], 100.0);
            println!("run {name}, t = {t}M: largest change of the metric {:.5} %", 100.0 * off);
            assert!(t >= 50.0);
            off
        });
        println!("order {:.2}", (low / high).log2());
        assert!(low <= ALLOWED, "{low}");
        assert!((low / high).log2() >= ORDER, "order {}", (low / high).log2());
        std::fs::remove_dir_all(&folder).unwrap();
    }
}
