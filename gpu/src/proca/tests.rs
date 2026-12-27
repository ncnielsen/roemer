use crate::{gpu_available, verify_matter, GpuZ4c, Storage};
use numerical_relativity::fields::proca::star::{PlacedStar, ProcaStar, ProcaStarData, SolveOptions};
use numerical_relativity::fields::proca::{noether_charge, ProcaField};
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;

/// A boosted Proca star off centre and with a phase, on a grid of n points (spacing h), with some Gauss-constraint
/// damping variable switched on: a curved, gauge-dynamic state (lapse, shift and K from the boost) with all 22 of the
/// field's components non-zero.
fn star_grid(n: usize, h: f64, kappa: f64) -> Z4cGrid {
    let star = Arc::new(ProcaStar::solve(0.03, SolveOptions { dr: 2e-3, ..Default::default() }).unwrap());
    let data = ProcaStarData::new(vec![PlacedStar { star, position: [0.4, -0.3, 0.2], velocity: [0.25, 0.1, -0.05], phase: 0.7 }]).unwrap();
    let mut g = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, Arc::new(ProcaField::new(1.0, kappa)));
    data.fill_grid(&mut g, [0.0; 3]);
    // Z = 0 in the data: give it a smooth profile so that its terms are exercised
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let x = g.point(ix, iy, iz);
                let b = g.index(ix, iy, iz) + numerical_relativity::spacetime::z4c::Z4C_FIELDS;
                let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
                g.raw_mut()[b + 20] = 1e-3 * (-r2 / 8.0).exp();
                g.raw_mut()[b + 21] = -7e-4 * x[0] * (-r2 / 10.0).exp();
            }
        }
    }
    g.set_radpower(Some(1.0));
    g
}

/// GF29: the Proca field's CUDA equals its Rust: the full right-hand side (Z4c and CCZ4 with the field's sources, the
/// field's own equations, the radiative boundary, Kreiss–Oliger) of a boosted Proca star, with and without the
/// constraint damping; every value computationally equivalent (identical to the last bit).
#[test]
fn gpu_proca_rhs_matches_cpu() {
    if !gpu_available() {
        println!("GF29 skipped: no GPU device");
        return;
    }
    for kappa in [0.0, 1.0] {
        let g = star_grid(21, 0.6, kappa);
        for (label, p) in [("Z4c", Z4cParams::default()), ("CCZ4", Z4cParams::default().with_formulation(numerical_relativity::spacetime::z4c::Formulation::Ccz4).with_damping(0.1, 0.0))] {
            let (d, s) = verify_matter(&ProcaField::new(1.0, kappa), &g, &p, 0.1).unwrap();
            println!("GF29 κ = {kappa} ({label}): max |CPU − GPU| right-hand side = {d:.1e} (scale {s:.2e})");
            assert_eq!(d, 0.0, "κ = {kappa} ({label}): the GPU right-hand side differs from the processor's");
        }
    }
}

/// GF30: a Proca star evolved with RK4 on the GPU is computationally equivalent to the processor's evolution, every value
/// after six steps; the grid's kernels are chosen from its matter (`GpuZ4c::for_grid`).
#[test]
fn gpu_proca_evolution_matches_cpu() {
    if !gpu_available() {
        println!("GF30 skipped: no GPU device");
        return;
    }
    let p = Z4cParams::default();
    let mut g = star_grid(21, 0.6, 1.0);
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
    println!("GF30: {steps} RK4 steps, {nd} of {} values differ (Q = {:.6})", out.len(), noether_charge(&g));
    assert_eq!(nd, 0, "the GPU evolution differs from the processor's");
}

/// GR31: a Proca-star run file on refined boxes (two levels, `[device] kind = "gpu"`) writes series computationally equivalent to the
/// processor's (the Noether charge and central potential, the constraints), also when stopped and resumed
/// on the GPU.
#[test]
fn gpu_proca_star_run_file_matches_cpu() {
    use numerical_relativity::run::output::RunOutput;
    use numerical_relativity::run::runner::{run_with, RunOptions};
    if !gpu_available() {
        println!("GR31 skipped: no GPU device");
        return;
    }
    let text = r#"
format = 4
defaults = "0.16"
system = "proca"
[grid]
spacing = 0.8
points = 21
levels = 2
[initial_data]
kind = "proca_star"
dr = 0.002
[[initial_data.star]]
central_potential = 0.03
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
"#;
    let base = std::env::temp_dir().join(format!("nr_gpu_proca_{}", std::process::id()));
    let cpu_rf = numerical_relativity::run::runfile::parse(text).unwrap();
    let gpu_rf = numerical_relativity::run::runfile::parse(&text.replace("[evolution]\n", "[device]\nkind = \"gpu\"\n[evolution]\n")).unwrap();
    let opts = crate::gpu_options();
    let (dc, dg, dr) = (base.join("cpu"), base.join("gpu"), base.join("resume"));
    run_with(&cpu_rf, "ps", &dc, &[], &RunOptions::default(), |_| {}).unwrap();
    run_with(&gpu_rf, "ps", &dg, &[], &opts, |_| {}).unwrap();
    let stop = opts.clone().stop_after_steps(Some(3));
    run_with(&gpu_rf, "ps", &dr, &[], &stop, |_| {}).unwrap();
    run_with(&gpu_rf, "ps", &dr, &[], &opts, |_| {}).unwrap();
    let read = |d: &std::path::Path| RunOutput::read(&d.join("ps.h5")).unwrap();
    let (c, g, r) = (read(&dc), read(&dg), read(&dr));
    let bits = |x: &Vec<Vec<f64>>| x.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>();
    for s in ["noether", "constraints"] {
        let (sc, sg, sr) = (c.series(s).unwrap(), g.series(s).unwrap(), r.series(s).unwrap());
        println!("GR31 {s}: {} rows; GPU {}, resumed GPU {}; last row {:?}", sc.rows.len(), if bits(&sc.rows) == bits(&sg.rows) { "equals the processor" } else { "DIFFERS" }, if bits(&sc.rows) == bits(&sr.rows) { "equal" } else { "DIFFERENT" }, sc.rows.last());
        assert_eq!(bits(&sc.rows), bits(&sg.rows), "{s}: GPU run differs from the processor");
        assert_eq!(bits(&sc.rows), bits(&sr.rows), "{s}: resumed GPU run differs");
    }
    let _ = std::fs::remove_dir_all(&base);
}
