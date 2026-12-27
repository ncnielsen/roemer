use crate::{gpu_available, verify_matter, GpuZ4c, Storage};
use numerical_relativity::initial_data::boson_star::{BosonStar, BosonStarData, PlacedStar, SolveOptions, Superposition};
use numerical_relativity::fields::complex_scalar::{ComplexScalarField, Potential};
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;

/// A boosted boson star of `potential` and amplitude `a`, off centre and with a phase, on a grid of n points (spacing
/// h): a curved, gauge-dynamic state (lapse, shift and K from the boost) with the field's ten components non-zero.
fn star_grid(potential: Potential, a: f64, n: usize, h: f64) -> Z4cGrid {
    let star = Arc::new(BosonStar::solve(potential, a, SolveOptions { dr: 2e-3, ..Default::default() }).unwrap());
    let data = BosonStarData::new(vec![PlacedStar { star, position: [0.4, -0.3, 0.2], velocity: [0.25, 0.1, -0.05], phase: 0.7 }], Superposition::Plain).unwrap();
    let mut g = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, Arc::new(ComplexScalarField::new(potential)));
    data.fill_grid(&mut g, [0.0; 3]);
    g.set_radpower(Some(1.0));
    g
}

fn potentials() -> [(Potential, f64); 3] {
    [(Potential::Mini, 0.07), (Potential::SelfInteracting { lambda: 40.0 }, 0.05), (Potential::Solitonic { sigma0: 0.2 }, 0.147)]
}

/// GF26: the complex scalar field's CUDA equals its Rust: the full right-hand side (Z4c and CCZ4 with the field's
/// sources, the field's own equations, the radiative boundary, Kreiss–Oliger) of a boosted boson star, for the mini,
/// self-interacting and solitonic potentials; every value computationally equivalent (identical to the last bit).
#[test]
fn gpu_complex_scalar_rhs_matches_cpu() {
    if !gpu_available() {
        println!("GF26 skipped: no GPU device");
        return;
    }
    for (pot, a) in potentials() {
        let g = star_grid(pot, a, 21, 0.6);
        for (label, p) in [("Z4c", Z4cParams::default()), ("CCZ4", Z4cParams::default().with_formulation(numerical_relativity::spacetime::z4c::Formulation::Ccz4).with_damping(0.1, 0.0))] {
            let (d, s) = verify_matter(&ComplexScalarField::new(pot), &g, &p, 0.1).unwrap();
            println!("GF26 {} ({label}): max |CPU − GPU| right-hand side = {d:.1e} (scale {s:.2e})", pot.name());
            assert_eq!(d, 0.0, "{} ({label}): the GPU right-hand side differs from the processor's", pot.name());
        }
    }
}

/// GF27: a boson star evolved with RK4 on the GPU is computationally equivalent to the processor's evolution, every value
/// after every step's worth of stages, for each potential; the grid's kernels are chosen from its matter
/// (`GpuZ4c::for_grid`).
#[test]
fn gpu_complex_scalar_evolution_matches_cpu() {
    if !gpu_available() {
        println!("GF27 skipped: no GPU device");
        return;
    }
    let p = Z4cParams::default();
    for (pot, a) in potentials() {
        let mut g = star_grid(pot, a, 21, 0.6);
        let mut gz = GpuZ4c::for_grid(&g, Storage::Rk4).unwrap();
        gz.set_radpower(g.radpower()).unwrap();
        let (dt, steps) = (0.25 * 0.6, 6);
        for _ in 0..steps {
            g.step_rk4(dt, &p, 0.1);
            gz.step_rk4(dt, &p, 0.1).unwrap();
        }
        let mut out = vec![0.0; g.raw().len()];
        gz.download_state(&mut out).unwrap();
        let nd = g.raw().iter().zip(&out).filter(|(x, y)| x.to_bits() != y.to_bits()).count();
        let n_charge = numerical_relativity::fields::complex_scalar::noether_charge(&g);
        println!("GF27 {}: {steps} RK4 steps, {nd} of {} values differ (N = {n_charge:.6})", pot.name(), out.len());
        assert_eq!(nd, 0, "{}: the GPU evolution differs from the processor's", pot.name());
    }
}

/// GR28: a boson-star run file on refined boxes (two levels, `[device] kind = "gpu"`) writes series computationally equivalent to the
/// processor's (the boson number, central amplitude, constraints and ADM mass), also when stopped and
/// resumed on the GPU.
#[test]
fn gpu_boson_star_run_file_matches_cpu() {
    use numerical_relativity::run::output::RunOutput;
    use numerical_relativity::run::runner::{run_with, RunOptions};
    if !gpu_available() {
        println!("GR28 skipped: no GPU device");
        return;
    }
    let text = r#"
format = 4
defaults = "0.16"
system = "complex_scalar"
[grid]
spacing = 0.8
points = 21
levels = 2
[complex_scalar]
potential = "mini"
[initial_data]
kind = "boson_star"
dr = 0.002
[[initial_data.star]]
central_amplitude = 0.07
position = [0.2, 0.0, 0.0]
velocity = [0.1, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 1.2
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "noether"
every = 0.4
[[observe]]
kind = "constraints"
every = 0.4
[[observe]]
kind = "adm"
every = 0.4
radius = 4.5
"#;
    let base = std::env::temp_dir().join(format!("nr_gpu_boson_{}", std::process::id()));
    let cpu_rf = numerical_relativity::run::runfile::parse(text).unwrap();
    let gpu_rf = numerical_relativity::run::runfile::parse(&text.replace("[evolution]\n", "[device]\nkind = \"gpu\"\n[evolution]\n")).unwrap();
    let opts = crate::gpu_options();
    let (dc, dg, dr) = (base.join("cpu"), base.join("gpu"), base.join("resume"));
    run_with(&cpu_rf, "bs", &dc, &[], &RunOptions::default(), |_| {}).unwrap();
    run_with(&gpu_rf, "bs", &dg, &[], &opts, |_| {}).unwrap();
    let stop = opts.clone().stop_after_steps(Some(3));
    run_with(&gpu_rf, "bs", &dr, &[], &stop, |_| {}).unwrap();
    run_with(&gpu_rf, "bs", &dr, &[], &opts, |_| {}).unwrap();
    let read = |d: &std::path::Path| RunOutput::read(&d.join("bs.h5")).unwrap();
    let (c, g, r) = (read(&dc), read(&dg), read(&dr));
    let bits = |x: &Vec<Vec<f64>>| x.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>();
    for s in ["noether", "constraints", "adm"] {
        let (sc, sg, sr) = (c.series(s).unwrap(), g.series(s).unwrap(), r.series(s).unwrap());
        println!("GR28 {s}: {} rows; GPU {}, resumed GPU {}; last row {:?}", sc.rows.len(), if bits(&sc.rows) == bits(&sg.rows) { "equals the processor" } else { "DIFFERS" }, if bits(&sc.rows) == bits(&sr.rows) { "equal" } else { "DIFFERENT" }, sc.rows.last());
        assert_eq!(bits(&sc.rows), bits(&sg.rows), "{s}: GPU run differs from the processor");
        assert_eq!(bits(&sc.rows), bits(&sr.rows), "{s}: resumed GPU run differs");
    }
    let _ = std::fs::remove_dir_all(&base);
}
