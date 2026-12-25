//! A hole without spin that starts on its stationary 1+log slice, for `verification/stationary-trumpet` (PLAN.md there).
//!
//!     stationary_trumpet run FILE.toml FOLDER     a run as `roemer run` does it: FOLDER/<name>.h5, checkpoints, resumed when started again
//!     stationary_trumpet check FILE.toml...       reads and describes run files, computes nothing
//!     stationary_trumpet accept                   the plan's three criteria for the initial data (needs python3)
//!
//! The run files are ordinary ones with one more kind of initial data:
//!
//!     [initial_data]
//!     kind = "stationary_trumpet"
//!     position = [x, y, z]       # the hole, not on a point of the grid
//!     mass = 1.0                 # optional
//!
//! Lapse and shift are the slice's own: `[gauge] initial` has no effect. The formulas are in `shared/trumpet.rs`.
//! Tests: `cargo test --release -p numerical-relativity-gpu --example stationary_trumpet`.
#[path = "shared/trumpet.rs"]
mod trumpet;

use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::run::extension::Extension;
use numerical_relativity::run::registry::{FillCx, InitialData, InitialDataEntry, KeySpec, KeyType, Registry};
use numerical_relativity::run::{runfile, runner};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::path::Path;
use std::process::ExitCode;
use std::sync::Arc;
use trumpet::Trumpet;

const KIND: &str = "stationary_trumpet";

struct Hole {
    mass: f64,
    position: [f64; 3],
}

impl InitialData for Hole {
    fn describe(&self) -> String {
        format!("a hole of mass {} at {:?} on its stationary 1+log slice, with that slice's lapse and shift", self.mass, self.position)
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        vec![self.position]
    }
    fn fill_tree(&self, r: &mut RefinedTree, _cx: &FillCx) -> numerical_relativity::Result<()> {
        let slice = Trumpet::new();
        for (l, node) in r.levels.iter_mut().enumerate().flat_map(|(l, boxes)| boxes.iter_mut().map(move |b| (l, b))) {
            let o = node.origin;
            fill(&slice, &mut node.grid, self.mass, std::array::from_fn(|a| self.position[a] - o[a])).map_err(|e| format!("level {}: {e}", l + 1))?;
        }
        Ok(())
    }
}

/// The slice of a hole at `position` (coordinates of the box) on every point of `g`.
fn fill(slice: &Trumpet, g: &mut Z4cGrid, mass: f64, position: [f64; 3]) -> Result<(), String> {
    g.fill_from_adm(|x| slice.adm(mass, std::array::from_fn(|a| x[a] - position[a])).unwrap_or(([f64::NAN; 6], [f64::NAN; 6], f64::NAN, [f64::NAN; 3])));
    match g.raw().iter().all(|v| v.is_finite()) {
        true => Ok(()),
        false => Err("a point lies on the hole, or farther from it than 10⁴ masses: move the hole by half a cell".into()),
    }
}

fn hole(t: &toml::Table) -> numerical_relativity::Result<Box<dyn InitialData>> {
    let number = |v: &toml::Value| v.as_float().or(v.as_integer().map(|i| i as f64));
    let mass = t.get("mass").map_or(Some(1.0), number).ok_or("mass: a number")?;
    if !(mass > 0.0 && mass.is_finite()) {
        return Err(format!("mass = {mass}: use a positive mass").into());
    }
    let p: Vec<f64> = t.get("position").and_then(|v| v.as_array()).ok_or("position = [x, y, z] is missing")?.iter().filter_map(number).collect();
    Ok(Box::new(Hole { mass, position: p.try_into().map_err(|_| "position: three numbers")? }))
}

struct StationaryTrumpet;

impl Extension for StationaryTrumpet {
    fn name(&self) -> &'static str {
        "stationary-trumpet"
    }
    fn about(&self) -> &'static str {
        "a hole that starts on its stationary 1+log slice"
    }
    fn register(&self, r: &mut Registry) -> numerical_relativity::Result<()> {
        const KEYS: &[KeySpec] = &[KeySpec::new("position", KeyType::Vec3).doc("the hole"), KeySpec::new("mass", KeyType::Number).doc("its mass (default 1)")];
        r.initial_data(InitialDataEntry::new(KIND, hole).keys(KEYS).gpu(true).doc("a hole without spin on its stationary 1+log slice"))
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
    let options = numerical_relativity_gpu::gpu_options().registry(reg);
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

/// Lapse and areal radius against the separate program of check 7 at the throat, on the horizon and at 50 isotropic radii from 0.01 to 300.
/// Returns the largest differences (α at the same R, R at the same α).
fn against_the_reference(slice: &Trumpet) -> Anything<(f64, f64)> {
    let mut mine = vec![(0.0, trumpet::throat()), (trumpet::far(2.0).0, 2.0)];
    for i in 0..50 {
        let p = slice.at(0.01 * 30000f64.powf(i as f64 / 49.0)).ok_or("a radius outside the table")?;
        mine.push((p.alpha, p.areal));
    }
    let folder = concat!(env!("CARGO_MANIFEST_DIR"), "/../verification/new-checks-0.16b/reference");
    let code = "import sys\nsys.path.insert(0, sys.argv[1])\nimport trumpet\nfor p in sys.argv[2:]:\n    a, R = map(float, p.split(','))\n    print(repr(trumpet.lapse(R)) if a > 0 else 0.0, repr(trumpet.radius(a)))";
    let mut c = std::process::Command::new("python3");
    c.args(["-I", "-B", "-c", code, folder]).args(mine.iter().map(|(a, r)| format!("{a:e},{r:e}")));
    let o = c.output().map_err(|e| format!("python3: {e}"))?;
    if !o.status.success() {
        return Err(String::from_utf8_lossy(&o.stderr).into());
    }
    let theirs: Vec<(f64, f64)> = String::from_utf8(o.stdout)?
        .lines()
        .map(|l| l.split_once(' ').and_then(|(a, r)| Some((a.parse().ok()?, r.parse().ok()?))).ok_or("the reference printed something else"))
        .collect::<Result<_, _>>()?;
    if theirs.len() != mine.len() {
        return Err("the reference printed fewer lines".into());
    }
    Ok(mine.iter().zip(&theirs).fold((0.0, 0.0), |m: (f64, f64), (p, q)| (m.0.max((p.0 - q.0).abs()), m.1.max((p.1 - q.1).abs()))))
}

/// The box and the spacing of the finest box of the run "low" (n = 65) and of the run "high" (n = 129).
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

/// The plan's section "Initial data". Returns whether all three criteria are met.
fn accept() -> Anything<bool> {
    let slice = Trumpet::new();
    let say = |ok: bool, text: String| {
        println!("{} {text}", if ok { "met   " } else { "MISSED" });
        ok
    };
    let (lapse, areal) = against_the_reference(&slice)?;
    println!("throat at R = {:.8}M, lapse on the horizon {:.8}, K there {:.8}/M", trumpet::throat(), trumpet::far(2.0).0, slice.at(trumpet::horizon_radius()).unwrap().k());
    let mut all = say(lapse <= 1e-8 && areal <= 1e-8, format!("1. against the separate program at 52 places: lapse {lapse:.1e}, areal radius {areal:.1e}M, allowed 1e-8"));
    let r = trumpet::horizon_radius();
    all &= say((r - 0.8304).abs() < 5e-5, format!("2. the horizon at the isotropic radius {r:.8}M, the paper 0.8304M"));
    let (low, high) = (constraints(&slice, 65), constraints(&slice, 129));
    for (q, name) in ["largest |H|", "largest |M|", "rms of H", "rms of |M|"].iter().enumerate() {
        let order = (low[q] / high[q]).log2();
        all &= say(order >= 3.5, format!("3. {name} for r > 0.5M: {:.3e} at M/21.33, {:.3e} at M/42.67, order {order:.2}, wanted 3.5", low[q], high[q]));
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
mod tests {
    use super::*;
    use numerical_relativity::spacetime::z4c::{Gauge, Lapse, Shift, Z4cParams, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA, Z4C_FIELDS};

    /// The equation, the crossing, the two forms where both hold, and the integral for ln(r/R) against the ordinary differential equation.
    #[test]
    fn the_slice_solves_its_equations() {
        let slice = Trumpet::new();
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
        assert!(accept().unwrap());
    }

    /// The largest rate of change of every kind of field for r > 0.5M, away from the faces of the box.
    fn rates(slice: &Trumpet, n: usize, shift: Shift, gauge_of_shift: bool) -> Vec<(&'static str, f64)> {
        let (g, position) = finest_box(slice, n);
        let params = Z4cParams::default().with_gauge(Gauge { lapse: Lapse::OnePlusLog, shift });
        let rate = g.rhs(&params, 0.0);
        let kinds = [("chi", Z_CHI..Z_CHI + 1), ("gt", Z_GT..Z_GT + 6), ("Khat", Z_KHAT..Z_KHAT + 1), ("At", Z_AT..Z_AT + 6), ("Theta", Z_THETA..Z_THETA + 1), ("Gam", Z_GAM..Z_GAM + 3), ("alpha", Z_ALPHA..Z_ALPHA + 1), ("beta", Z_BETA..Z_BETA + 3)];
        kinds
            .iter()
            .filter(|(name, _)| gauge_of_shift || *name != "beta")
            .map(|(name, fields)| {
                let mut most = 0.0f64;
                for p in 0..n * n * n {
                    let x = g.point(p / (n * n), (p / n) % n, p % n);
                    let r = (0..3).map(|a| (x[a] - position[a]).powi(2)).sum::<f64>().sqrt();
                    if r > 0.5 && x.iter().all(|c| c.abs() <= 1.2) {
                        fields.clone().for_each(|f| most = most.max(rate[p * Z4C_FIELDS + f].abs()));
                    }
                }
                (*name, most)
            })
            .collect()
    }

    /// Signs and factors in Roemer's conventions: from Roemer's own right-hand side, every field of the slice is at rest (its rate falls with the
    /// fourth order of the differences) for a fixed shift, and the lapse under 1+log slicing with advection.
    #[test]
    fn the_slice_is_at_rest_for_roemers_equations_except_the_shift() {
        let slice = Trumpet::new();
        for shift in [Shift::Frozen, Shift::gamma_driver(1.0)] {
            let (low, high) = (rates(&slice, 65, shift, false), rates(&slice, 129, shift, false));
            for ((name, a), (_, b)) in low.iter().zip(&high) {
                println!("{shift:?} {name}: {a:.3e} {b:.3e} order {:.2}", (a / b).log2());
                assert!(*b < 1e-3 && (a / b).log2() > 3.0, "{name}: {a:e}, {b:e}");
            }
        }
    }

    /// The shift is NOT at rest for Roemer's Gamma driver, ∂_t β^i = ¾Γ̃^i − ηβ^i + β^j ∂_j β^i: Γ̃^i = 0 here, so β^i would have to solve
    /// β^j ∂_j β^i = ηβ^i, which it does not. The rate is the exact one, β^r (dβ^r/dr − η) along the radius, at every spacing.
    /// (The driver with a second field and without advection, ∂_t β^i = ¾B^i, ∂_t B^i = ∂_t Γ̃^i − ηB^i, has B^i = 0 on this slice and leaves it at
    /// rest for every η. Roemer's is another equation, not that one integrated once with this start value.)
    #[test]
    fn the_shift_is_not_at_rest_for_the_gamma_driver() {
        let slice = Trumpet::new();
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
            assert_eq!(rf.evolution.outer_edge.name(), if name == "near-plain" { "sommerfeld" } else { "interior-rate" }, "{name}");
        }
    }
}
