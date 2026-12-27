//! One short run per system of equations, from a run file that names only the grid, the initial data, the length of the run, what is
//! measured, and the keys without a default: everything else has its default, as in a user's first file. Other tests set their own
//! boundary, damping or gauge, and then a fault of the defaults goes unseen (a black hole at rest in the generalized harmonic system
//! lost 2 % of its mass within 15 M with the default boundary, while its tests, with a boundary of their own, passed). The solutions
//! stand still, or are known, so the results are judged by physics and not by recorded values. The bounds are two to five times what
//! these coarse grids give.

use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runner::{run_with, RunOptions};
use numerical_relativity::run::runfile;
use std::path::PathBuf;

enum System {
    /// the runner of the Z4 family, the fluids, the fields and the cosmology
    Common,
    Harmonic,
    GaussBonnet,
}

/// Runs the file and returns its output. No warning of the program may go unseen: they are printed.
fn run(system: System, name: &str, text: &str) -> RunOutput {
    let dir: PathBuf = std::env::temp_dir().join(format!("roemer_default_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let start = std::time::Instant::now();
    let mut log = |s: &str| println!("  {s}");
    match system {
        System::Common => {
            let file = runfile::parse(text).unwrap();
            run_with(&file, name, &dir, &[], &RunOptions::default(), &mut log).unwrap()
        }
        System::Harmonic => numerical_relativity::spacetime::gh::run::run(text, name, &dir, &[], None, &RunOptions::default(), &mut log).unwrap(),
        System::GaussBonnet => numerical_relativity::spacetime::sgb::run::run(text, name, &dir, &[], None, &RunOptions::default(), &mut log).unwrap(),
    }
    let out = RunOutput::read(&dir.join(format!("{name}.h5"))).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    println!("{name}: {:.1} s", start.elapsed().as_secs_f64());
    out
}

/// A column of a series; at least two rows, all finite.
fn column(out: &RunOutput, series: &str, name: &str) -> Vec<f64> {
    let s = out.series(series).unwrap_or_else(|| panic!("no series {series}"));
    let c = s.columns.iter().position(|c| c == name).unwrap_or_else(|| panic!("{series} has no column {name}: {:?}", s.columns));
    let v: Vec<f64> = s.rows.iter().map(|r| r[c]).collect();
    println!("  {series} {name}: {}", v.iter().map(|x| format!("{x:.5e}")).collect::<Vec<_>>().join(" "));
    assert!(v.len() > 1 && v.iter().all(|x| x.is_finite()), "{series} {name}: {v:?}");
    v
}

/// The largest departure of a column from `value`.
fn departure(v: &[f64], value: f64) -> f64 {
    v.iter().fold(0.0, |m, x| m.max((x - value).abs()))
}

fn largest(v: &[f64]) -> f64 {
    departure(v, 0.0)
}

const TIME: &str = "t_end = 0.4\n";
const DAMPING: &str = "[evolution.damping]\nkappa1 = 0.02\n";

/// A black hole at rest: the mass of its horizon stays that of the puncture, and the Hamiltonian constraint outside
/// stays small (the gauge starts with lapse 1 and moves fast on a grid of five cells per horizon radius).
fn puncture(name: &str, evolution: &str) {
    let out = run(
        System::Common,
        name,
        &format!(
            r#"format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.2
points = 25
levels = 2
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = 1.0
position = [0.05, 0.05, 0.05]
[gauge]
eta = 2.0
[evolution]
{evolution}[[observe]]
kind = "horizon"
every = 0.2
body = 1
r0 = 0.5
[[observe]]
kind = "constraints"
every = 0.2
level = 1
r_in = 1.2
"#
        ),
    );
    assert!(departure(&column(&out, "horizon", "M_irr"), 1.0) < 1.5e-3);
    assert!(largest(&column(&out, "constraints", "H_rms")) < 0.06);
}

#[test]
fn a_hole_at_rest_in_z4c() {
    puncture("z4c", &format!("{TIME}{DAMPING}"));
}

#[test]
fn a_hole_at_rest_in_ccz4() {
    puncture("ccz4", &format!("formulation = \"ccz4\"\n{TIME}{DAMPING}"));
}

#[test]
fn a_hole_at_rest_in_bssn() {
    puncture("bssn", &format!("formulation = \"bssn\"\n{TIME}"));
}

/// The hole's exact solution stands still: after 10 M the mass of its horizon has changed by less than 5e-4 and the gauge constraint stays
/// where the grid's error puts it.
#[test]
fn a_hole_at_rest_in_the_generalized_harmonic_system() {
    let out = run(
        System::Harmonic,
        "harmonic",
        r#"format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.4
points = 25
[initial_data]
kind = "kerr_schild"
mass = 1.0
position = [0.0, 0.0, 0.0]
[evolution]
formulation = "gh"
t_end = 10.0
[[excision]]
body = 1
radius = 1.5
[[observe]]
kind = "constraints"
every = 2.0
[[observe]]
kind = "horizon"
every = 2.0
"#,
    );
    let (m, c) = (column(&out, "horizon", "irreducible_mass"), column(&out, "constraints", "gh_constraint"));
    assert!(departure(&m, m[0]) < 5e-4, "{m:?}");
    assert!(largest(&c) < 1.5e-3, "{c:?}");
}

/// A hole of general relativity gains a scalar field; its mass stays, to second order in the coupling.
#[test]
fn a_hole_in_scalar_gauss_bonnet_gravity() {
    let out = run(
        System::GaussBonnet,
        "gauss_bonnet",
        r#"format = 4
defaults = "0.16"
system = "scalar_gauss_bonnet"
[grid]
spacing = 0.4
points = 25
[scalar_gauss_bonnet]
lambda = 0.05
switch_off = [1.5, 1.9]
[initial_data]
kind = "kerr_schild"
mass = 1.0
[evolution]
t_end = 2.0
[[excision]]
body = 1
radius = 1.1
[[observe]]
kind = "constraints"
name = "constraint"
every = 1.0
[[observe]]
kind = "horizon"
every = 1.0
"#,
    );
    let (m, phi) = (column(&out, "horizon", "irreducible_mass"), column(&out, "horizon", "phi"));
    assert!(departure(&m, 1.0) < 1e-2, "{m:?}");
    assert!(phi[0] == 0.0 && phi.windows(2).all(|w| w[1] > w[0]), "a positive coupling makes a positive scalar: {phi:?}");
    let c = column(&out, "constraint", "constraint");
    assert!(largest(&c) < 3.0 * c[0], "{c:?}");
}

const STAR: &str = r#"format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.25
points = 25
[initial_data]
kind = "tov"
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
t_end = 5.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 2.5
"#;

/// A star in equilibrium: nothing leaves it, and its centre changes by the error of a grid with eight cells across its radius.
fn star_at_rest(out: &RunOutput, density: f64) {
    let (mass, rho, lapse) = (column(out, "fluid", "rest_mass"), column(out, "fluid", "rho_c"), column(out, "fluid", "alpha_c"));
    assert!(departure(&mass, mass[0]) < 1e-4 * mass[0], "{mass:?}");
    assert!(departure(&rho, rho[0]) < density * rho[0], "{rho:?}");
    assert!(departure(&lapse, lapse[0]) < 0.03 * lapse[0], "{lapse:?}");
}

#[test]
fn a_neutron_star_at_rest() {
    star_at_rest(&run(System::Common, "star", STAR), 0.03);
}

/// With a weak field, on the cells' fluid: the field has no divergence.
#[test]
fn a_magnetised_star_at_rest() {
    let out = run(System::Common, "magnetised_star", &format!("{STAR}[[observe]]\nkind = \"magnetic\"\nevery = 2.5\n[fluid.magnetic]\nb_max = 1e-4\n"));
    star_at_rest(&out, 0.07);
    let (b, div) = (column(&out, "magnetic", "B_max"), column(&out, "magnetic", "divB_max"));
    assert!((b[0] / 1e-4 - 1.0).abs() < 1e-10 && largest(&b) < 1.1e-4, "{b:?}");
    assert!(largest(&div) < 1e-12 * 1e-4 / 1.25, "{div:?}");
}

/// The number of its particles is conserved and the field at its centre keeps its size.
#[test]
fn a_boson_star_at_rest() {
    let out = run(
        System::Common,
        "boson_star",
        r#"format = 4
defaults = "0.16"
system = "complex_scalar"
[grid]
spacing = 1.5
points = 25
[initial_data]
kind = "boson_star"
[[initial_data.star]]
central_amplitude = 0.05
position = [0.05, 0.05, 0.05]
[gauge]
eta = 2.0
[evolution]
t_end = 3.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "constraints"
every = 1.5
[[observe]]
kind = "noether"
every = 1.5
"#,
    );
    let (n, phi) = (column(&out, "noether", "N"), column(&out, "noether", "max_abs_phi"));
    assert!(departure(&n, n[0]) < 0.005 * n[0], "{n:?}");
    assert!(departure(&phi, phi[0]) < 0.06 * phi[0], "{phi:?}");
    assert!(largest(&column(&out, "constraints", "H_rms")) < 5e-4);
}

/// A homogeneous universe full of radiation, in conformal time: a = τ/τ₀ with τ₀ = 1/H₀, H = H₀/a², ρ = 3H²/8π.
#[test]
fn an_expanding_universe() {
    let out = run(
        System::Common,
        "universe",
        r#"format = 4
defaults = "0.16"
system = "cosmology"
[grid]
points = 10
spacing = 0.6283185307179586
[boundary]
kind = "periodic"
[initial_data]
kind = "flrw"
h0 = 5.0
[evolution]
t_end = 0.3
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "flrw"
every = 0.05
"#,
    );
    let (t, a, h, rho) = (column(&out, "flrw", "t"), column(&out, "flrw", "a_V"), column(&out, "flrw", "H_V"), column(&out, "flrw", "rho_V"));
    for i in 0..t.len() {
        let scale = 5.0 * t[i];
        let hubble = 5.0 / (scale * scale);
        let density = 3.0 * hubble * hubble / (8.0 * std::f64::consts::PI);
        assert!((a[i] / scale - 1.0).abs() < 1e-6 && (h[i] / hubble - 1.0).abs() < 1e-6 && (rho[i] / density - 1.0).abs() < 1e-6, "row {i}: a {}, H {}, rho {}", a[i], h[i], rho[i]);
    }
}
