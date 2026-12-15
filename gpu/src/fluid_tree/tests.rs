use super::*;
use crate::gpu_available;
use numerical_relativity::fluid::GammaLaw;
use numerical_relativity::fluid3d::{Prim5, Tov};
use numerical_relativity::fluid_tree::stars::MovingStar;
use numerical_relativity::refinement_tree::{FollowTarget, RefinedTree};
use numerical_relativity::residency::{self, GpuMemory};
use numerical_relativity::z4c_grid::{Z4cBoundary, Z4cGrid};

type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);
const FLAT: Adm = ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]);

/// A tree of boxes (per level: points, spacing, centre), its spacetime from `adm` (as the processor's tests).
fn tree(boxes: &[Vec<(usize, f64, [f64; 3])>], adm: impl Fn([f64; 3]) -> Adm + Sync) -> RefinedTree {
    let mut t = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
    t.fill_from_adm(adm);
    t
}

/// The number of values of `a` and `b` whose bits differ (every box's spacetime, time history, conserved and
/// primitive variables), the number compared and the largest difference; panics when the layouts or times differ.
fn differing(a: &FluidTree, b: &FluidTree) -> (usize, usize, f64) {
    assert_eq!(a.tree.t.to_bits(), b.tree.t.to_bits(), "times differ");
    let (mut diff, mut total, mut max) = (0usize, 0usize, 0.0f64);
    let mut count = |u: &[f64], v: &[f64]| {
        assert_eq!(u.len(), v.len());
        total += u.len();
        for (x, y) in u.iter().zip(v) {
            if x.to_bits() != y.to_bits() {
                diff += 1;
                max = max.max((x - y).abs());
            }
        }
    };
    for l in 0..a.tree.levels.len() {
        assert_eq!(a.tree.levels[l].len(), b.tree.levels[l].len(), "level {l}: box counts differ");
        for i in 0..a.tree.levels[l].len() {
            let (x, y) = (&a.tree.levels[l][i], &b.tree.levels[l][i]);
            assert_eq!((x.origin, x.parent), (y.origin, y.parent), "box ({l}, {i}): positions differ");
            count(x.grid.raw(), y.grid.raw());
            assert_eq!(a.tree.older(l, i).is_some(), b.tree.older(l, i).is_some(), "box ({l}, {i}): time history");
            if let (Some(u), Some(v)) = (a.tree.older(l, i), b.tree.older(l, i)) {
                count(u, v);
            }
            let (f, g) = (&a.fluids[l][i], &b.fluids[l][i]);
            count(&flat(&f.u), &flat(&g.u));
            count(&flat(&f.q), &flat(&g.q));
        }
    }
    (diff, total, max)
}

/// Download the GPU state into `mirror` and assert that every value equals the processor's.
fn assert_equal(what: &str, cpu: &FluidTree, gpu: &GpuFluidTree, mirror: &mut FluidTree) -> usize {
    gpu.download_into(mirror).unwrap();
    let (diff, total, max) = differing(cpu, mirror);
    assert_eq!(diff, 0, "{what}: {diff} of {total} values differ (max |Δ| {max:.1e})");
    total
}

fn totals(f: &FluidTree) -> [f64; 5] {
    std::array::from_fn(|v| f.total(v))
}

/// GF6: a static TOV star (K = 100, Γ = 2, ρ_c = 1.28e-3) on three levels centred on it (h = 1, 0.5, 0.25), coupled
/// to Z4c and on its fixed spacetime (Cowling): after every coarse step every value of every box (spacetime, time
/// history, conserved and primitive variables) equals the processor's bit for bit.
#[test]
fn gpu_refined_tov_matches_cpu() {
    if !gpu_available() {
        println!("GF6 skipped: no GPU device");
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(25, 0.25, o)]];
    for cowling in [false, true] {
        let make = || FluidTree::new(tree(&boxes, |x| tov.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| tov.at(x).1, Z4cParams::default(), 0.1, cowling).unwrap();
        let (mut cpu, mut mirror) = (make(), make());
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..3 {
            cpu.step(0.25).unwrap();
            gpu.step(0.25).unwrap();
            total = assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
        }
        println!(
            "GF6 static TOV on 3 levels, {}, 3 coarse steps: 0 of {total} values differ; ρ_c {:.6e}, rest mass {:.6}",
            if cowling { "Cowling" } else { "coupled to Z4c" },
            cpu.density_at([0.0; 3]),
            cpu.rest_mass()
        );
    }
}

/// GF14: a SLy star (roadmap 5e: piecewise polytrope with the SLy crust, thermal part Γ_th = 1.75, ρ_c = 1.45e-3)
/// on two levels centred on it (h = 0.7, 0.35), coupled to Z4c and Cowling: every value equals the processor's after
/// every coarse step, so the refined fluid's module evaluates the hybrid equation of state (its table written by
/// `eos_set`), not the Γ-law.
#[test]
fn gpu_refined_sly_star_matches_cpu() {
    use numerical_relativity::eos::{Eos, Hybrid, PiecewisePolytrope};
    if !gpu_available() {
        println!("GF14 skipped: no GPU device");
        return;
    }
    let cold = PiecewisePolytrope::builtin("sly").unwrap();
    let tov = Tov::solve_cold(&cold, 1.45e-3);
    let eos = Eos::Hybrid(Hybrid { cold, gamma_th: 1.75 });
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 0.7, o)], vec![(25, 0.35, o)]];
    for cowling in [false, true] {
        let make = || FluidTree::new(tree(&boxes, |x| tov.at(x).0), eos, 1e-10, |x| tov.at(x).1, Z4cParams::default(), 0.1, cowling).unwrap();
        let (mut cpu, mut mirror) = (make(), make());
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..3 {
            cpu.step(0.175).unwrap();
            gpu.step(0.175).unwrap();
            total = assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
        }
        println!(
            "GF14 SLy star on 2 levels, {}, 3 coarse steps: 0 of {total} values differ; ρ_c {:.6e}, rest mass {:.6}",
            if cowling { "Cowling" } else { "coupled to Z4c" },
            cpu.density_at([0.0; 3]),
            cpu.rest_mass()
        );
    }
}

/// GF15: the atmosphere's options ([`numerical_relativity::fluid3d::Atmosphere`]: the threshold, the fallbacks'
/// densities and the radial profile) with a low floor (ρ_atm = 10⁻¹⁴, about 10⁻¹¹ ρ_c), WENO-Z, HLLC and the
/// positivity limiter: a boosted star (v = 0.2) on three levels coupled to Z4c, and the same star on one level
/// (the vertex-centred fluid, coupled). After every step every value equals the processor's bit for bit; the
/// profile lowers the far floor and acts (the processor's run without it differs).
#[test]
fn gpu_atmosphere_options_match_cpu() {
    use numerical_relativity::fluid3d::{Atmosphere, FluidZ4c};
    use numerical_relativity::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    if !gpu_available() {
        println!("GF15 skipped: no GPU device");
        return;
    }
    let scheme = FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true };
    let atm = Atmosphere { threshold: 1.0, reset_below: Some(1e-7), cold_below: Some(1e-5), profile: Some((4.0, 3.0)), pressure_floor: Some(1e-20) };
    let rho_atm = 1e-14;
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.3, 0.0, 0.0], velocity: [0.2, 0.0, 0.0] };
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(25, 0.25, o)]];
    let make = |a: Atmosphere| FluidTree::with_atmosphere(tree(&boxes, |x| star.at(x).0), GammaLaw { gamma: 2.0 }, rho_atm, a, |x| star.at(x).1, Z4cParams::default(), 0.1, false, scheme).unwrap();
    // the same without the profile (the default treatment fails at this floor: the processor's test
    // low_floor_needs_the_fallback_densities)
    let flat_floor = Atmosphere { profile: None, ..atm };
    let (mut cpu, mut mirror, mut plain) = (make(atm), make(atm), make(flat_floor));
    // the profile: the corner cell of level 0 (r ≈ 16.3) holds a floor (4/r)³ ρ_atm
    let corner = cpu.fluids[0][0].q[0][0];
    assert!(corner < 0.02 * rho_atm && corner > 0.0, "the far floor is {corner:e}");
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let mut total = 0;
    for step in 0..3 {
        cpu.step(0.25).unwrap();
        plain.step(0.25).unwrap();
        gpu.step(0.25).unwrap();
        total = assert_equal(&format!("refined, step {step}"), &cpu, &gpu, &mut mirror);
    }
    let (acted, _, _) = differing(&cpu, &plain);
    println!("GF15 boosted star on 3 levels, ρ_atm 1e-14 with a profile, threshold 1, fallbacks at 1e-7 and 1e-5, pressure floor 1e-20: 0 of {total} values differ over 3 coarse steps; the profile changes {acted} values; far floor {corner:.3e}");
    assert!(acted > 0, "the profile did not act");
    // one level, the vertex-centred fluid coupled to Z4c
    let (n, h) = (33, 0.5);
    let one = |a: Atmosphere| {
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|x| star.at(x).0);
        let mut f = numerical_relativity::fluid3d::Fluid3d::with_atmosphere(GammaLaw { gamma: 2.0 }, &g, rho_atm, a, |x| star.at(x).1);
        f.scheme = scheme;
        FluidZ4c { grid: g, fluid: f, params: Z4cParams::default(), eps_ko: 0.1 }
    };
    let (mut fz, mut fz0) = (one(atm), one(flat_floor));
    let mut gz = crate::fluid::GpuFluidZ4c::new(&fz).unwrap();
    let bits = |a: &[[f64; 5]], b: &[[f64; 5]]| a.iter().flatten().zip(b.iter().flatten()).filter(|(x, y)| x.to_bits() != y.to_bits()).count();
    for step in 0..4 {
        fz.step(0.25 * h).unwrap();
        fz0.step(0.25 * h).unwrap();
        gz.step(0.25 * h).unwrap();
        let (u, q) = gz.download_fluid().unwrap();
        let z = gz.download_z4c().unwrap();
        let dz = fz.grid.raw().iter().zip(&z).filter(|(a, b)| a.to_bits() != b.to_bits()).count();
        assert_eq!((bits(&fz.fluid.u, &u), bits(&fz.fluid.q, &q), dz), (0, 0, 0), "one level, step {step}");
    }
    let acted = bits(&fz.fluid.u, &fz0.fluid.u);
    println!("GF15 the same star on one level (33 points, h = 0.5), coupled: 0 values differ over 4 steps; the profile changes {acted} values");
    assert!(acted > 0, "the profile did not act on one level");
}

/// GF7: a boosted star (v = 0.2 along x, starting 0.3 from the boxes' centre) coupled to Z4c, the finer boxes
/// following its centre of rest mass (summed on the processor from the GPU's D and ρ, `download_density`): the
/// centres equal the processor's bit for bit, the finest box moves (through the processor: download, follow and
/// rebuild, upload), and after every coarse step every value of every box equals the processor's.
#[test]
fn gpu_refined_star_follows_and_matches_cpu() {
    if !gpu_available() {
        println!("GF7 skipped: no GPU device");
        return;
    }
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.3, 0.0, 0.0], velocity: [0.2, 0.0, 0.0] };
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(17, 0.25, o)]];
    let make = || FluidTree::new(tree(&boxes, |x| star.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| star.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
    let (mut cpu, mut mirror) = (make(), make());
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let mut centre = star.position;
    let (mut moves, mut total) = (0, 0);
    for step in 0..6 {
        cpu.step(0.25).unwrap();
        gpu.step(0.25).unwrap();
        let c = cpu.centre_of_mass(centre, 8.0, 1.28e-6).unwrap();
        gpu.download_density(&mut mirror).unwrap();
        let g = mirror.centre_of_mass(centre, 8.0, 1.28e-6).unwrap();
        assert_eq!(c.map(f64::to_bits), g.map(f64::to_bits), "step {step}: centres of rest mass differ");
        centre = c;
        let before = cpu.tree.levels[2][0].origin;
        cpu.follow_to(1, FollowTarget::Point(centre)).unwrap();
        RefinedFluidStepper::follow(&mut gpu, &mut mirror, 1, FollowTarget::Point(centre)).unwrap();
        moves += (cpu.tree.levels[2][0].origin != before) as usize;
        total = assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
    }
    println!("GF7 boosted star followed on the GPU: {moves} move(s) of the finest box (now at {:?}), centre {centre:.4?}; 0 of {total} values differ over 6 coarse steps", cpu.tree.levels[2][0].origin);
    assert!(moves >= 1, "the finest box did not move");
}

/// A blob of matter (radius 0.3) on a uniform background, everything moving with `v` (the processor's refluxing test).
fn blob(centre: [f64; 3], v: [f64; 3]) -> impl Fn([f64; 3]) -> Prim5 + Sync {
    move |x: [f64; 3]| {
        let r: f64 = (0..3).map(|a| (x[a] - centre[a]).powi(2)).sum::<f64>().sqrt();
        let bump = if r < 0.3 { 2.0 * (std::f64::consts::FRAC_PI_2 * r / 0.3).cos().powi(2) } else { 0.0 };
        [1.0 + bump, v[0], v[1], v[2], 1.0]
    }
}

/// GF8: refluxing on the GPU: a blob crossing the edge of a refined box in flat space (the processor's refluxing
/// test). With refluxing the conserved totals (D, S_i, τ over the composite grid) equal the processor's bit for bit
/// and stay what they were to round-off; without, they equal the processor's leaking ones; every value of every box
/// equals the processor's after every step, both ways.
#[test]
fn gpu_refluxing_matches_cpu() {
    if !gpu_available() {
        println!("GF8 skipped: no GPU device");
        return;
    }
    let boxes = vec![vec![(33, 0.1, [0.0; 3])], vec![(17, 0.05, [0.2, 0.0, 0.0])]];
    for reflux in [true, false] {
        let make = || {
            let mut f = FluidTree::new(tree(&boxes, |_| FLAT), GammaLaw { gamma: 5.0 / 3.0 }, 1e-10, blob([-0.4, 0.0, 0.0], [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
            f.reflux = reflux;
            f
        };
        let (mut cpu, mut mirror) = (make(), make());
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let t0 = totals(&cpu);
        for step in 0..16 {
            cpu.step(0.025).unwrap();
            gpu.step(0.025).unwrap();
            assert_equal(&format!("reflux {reflux}, step {step}"), &cpu, &gpu, &mut mirror);
            assert_eq!(totals(&cpu).map(f64::to_bits), totals(&mirror).map(f64::to_bits), "reflux {reflux}, step {step}: totals differ");
        }
        let t1 = totals(&mirror);
        let drift: [f64; 5] = std::array::from_fn(|v| ((t1[v] - t0[v]) / t0[v].abs().max(1e-3 * t0[0].abs())).abs());
        println!("GF8 blob across a box edge, refluxing {}: 16 steps, every value equal; relative change of (D, S_x, S_y, S_z, τ) {}", if reflux { "on" } else { "off" }, drift.map(|d| format!("{d:.2e}")).join(", "));
        assert!(mirror.fluids[1][0].q.iter().any(|q| q[0] > 1.5), "the blob has entered the box");
        if reflux {
            for v in [0, 1, 2, 4] {
                assert!(drift[v] < 1e-13, "component {v}: {:e}", drift[v]);
            }
        }
    }
}

/// GF9: hydro-excision on refined levels: the unstable star (ρ_c = 7.993e-3, central lapse 0.27) on two levels coupled
/// to Z4c, the excision lapse 0.6, its radius 0 at first (nothing excised), then 0.8 from the third step on (it acts):
/// both report that it acted at the same step, and every value equals the processor's after every step.
#[test]
fn gpu_refined_excision_matches_cpu() {
    if !gpu_available() {
        println!("GF9 skipped: no GPU device");
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 7.993e-3);
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 0.5, o)], vec![(25, 0.25, o)]];
    let make = || {
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
        f.set_excision(0.6, 0.0, o);
        f
    };
    let (mut cpu, mut mirror) = (make(), make());
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let mut total = 0;
    for step in 0..5 {
        if step == 2 {
            cpu.set_excision(0.6, 0.8, o);
            gpu.set_excision(0.6, 0.8, o);
        }
        cpu.step(0.125).unwrap();
        gpu.step(0.125).unwrap();
        assert_eq!(cpu.excised(), gpu.excised(), "step {step}: the excision flags differ");
        total = assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
    }
    assert!(cpu.excised());
    let held: usize = cpu.fluids.iter().flatten().map(|f| f.q.iter().filter(|q| q[0] == 1e-10).count()).sum();
    println!("GF9 excision on 2 levels, coupled: 0 of {total} values differ over 5 coarse steps; {held} cells at the atmosphere");
}

mod run_file_tests {
    use crate::gpu_available;
    use numerical_relativity::output::RunOutput;
    use numerical_relativity::runner::{run_with, RunOptions};
    use std::path::Path;

    fn bits(x: &[Vec<f64>]) -> Vec<u64> {
        x.iter().flatten().map(|v| v.to_bits()).collect()
    }

    /// Run `text` on the processor and on the GPU into `base`/cpu and `base`/gpu, and (with `stop`) on the GPU
    /// stopped after `stop` steps and resumed into `base`/resumed; assert that every series of `series` and every
    /// file of `files` is the same bit for bit.
    fn compare_runs(text: &str, base: &Path, series: &[&str], files: &[&str], stop: Option<usize>) -> RunOutput {
        compare_runs_with(text, "", base, series, files, stop)
    }

    /// [`compare_runs`] with `gpu_keys` added to the GPU runs' `[evolution]` section (out of core: `out_of_core`,
    /// `gpu_memory_budget_gb`).
    fn compare_runs_with(text: &str, gpu_keys: &str, base: &Path, series: &[&str], files: &[&str], stop: Option<usize>) -> RunOutput {
        let cpu_rf = numerical_relativity::runfile::parse(text).unwrap();
        let gpu_rf = numerical_relativity::runfile::parse(&text.replace("[evolution]", &format!("[evolution]\ndevice = \"gpu\"\n{gpu_keys}"))).unwrap();
        let opts = RunOptions { refined_fluid_gpu: Some(crate::fluid_tree_stepper), ..Default::default() };
        let (dc, dg, dr) = (base.join("cpu"), base.join("gpu"), base.join("resumed"));
        run_with(&cpu_rf, "star", &dc, &[], &RunOptions::default(), |_| {}).unwrap();
        run_with(&gpu_rf, "star", &dg, &[], &opts, |_| {}).unwrap();
        let mut dirs = vec![&dg];
        if let Some(k) = stop {
            run_with(&gpu_rf, "star", &dr, &[], &RunOptions { stop_after_steps: Some(k), checkpoint_minutes: 1e9, ..opts.clone() }, |_| {}).unwrap();
            assert!(dr.join("checkpoints/star.ckpt").exists());
            run_with(&gpu_rf, "star", &dr, &[], &opts, |_| {}).unwrap();
            dirs.push(&dr);
        }
        let c = RunOutput::read(&dc.join("star.h5")).unwrap();
        for d in dirs {
            let g = RunOutput::read(&d.join("star.h5")).unwrap();
            for s in series {
                let (sc, sg) = (c.series(s).unwrap(), g.series(s).unwrap());
                assert_eq!(bits(&sc.rows), bits(&sg.rows), "{s}: {} differs from the processor", d.display());
            }
            // every tracer series (roadmap 5l: per tracer and the summaries) too
            let tc: Vec<&str> = c.all_series().map(|(n, _)| n).filter(|n| n.starts_with("tracers")).collect();
            let tg: Vec<&str> = g.all_series().map(|(n, _)| n).filter(|n| n.starts_with("tracers")).collect();
            assert_eq!(tc, tg, "tracer series: {} has others than the processor", d.display());
            for s in tc {
                assert!(!c.series(s).unwrap().rows.is_empty(), "{s}: no rows");
                assert_eq!(bits(&c.series(s).unwrap().rows), bits(&g.series(s).unwrap().rows), "{s}: {} differs from the processor", d.display());
            }
            assert_eq!(c.attr("result"), g.attr("result"));
            assert_eq!(c.attr("fluid_excision"), g.attr("fluid_excision"));
            for f in files {
                assert_eq!(std::fs::read(dc.join(f)).unwrap(), std::fs::read(d.join(f)).unwrap(), "{f}: {} differs from the processor", d.display());
            }
        }
        c
    }

    /// GR11: refined fluid runs from run files with `device = "gpu"` write the same output as on the processor, bit
    /// for bit, also when stopped and resumed from a checkpoint on the GPU: a TOV star on two levels coupled to Z4c
    /// with the finer box following it (series and 3D output files), and two boosted stars with one chain of boxes
    /// each, Cowling, tracked. Both with tracers (roadmap 5l: integrated on the processor from the state copied back
    /// at their steps, every coarse step and every third), every tracer series compared.
    #[test]
    fn gpu_refined_star_run_file_matches_cpu() {
        if !gpu_available() {
            println!("GR11 skipped: no GPU device");
            return;
        }
        let base = std::env::temp_dir().join(format!("nr_gpu_refined_star_{}", std::process::id()));
        let follow = r#"
format = 2
[grid]
spacing = 1.0
points = 25
levels = 2
follow = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
[evolution]
t_end = 1.5
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.5
r_out = 4.0
[[observe]]
kind = "fields"
every = 0.75
fields = ["rho", "alpha", "H"]
[[observe]]
kind = "tracers"
every = 0.25
count = 12
[[observe]]
kind = "tracers"
every = 0.5
count = 8
integrate_every = 3
"#;
        let files = ["star_fields.xmf", "star_fields/000000.h5", "star_fields/000001.h5", "star_fields/000002.h5"];
        let o = compare_runs(follow, &base.join("follow"), &["fluid", "constraints"], &files, Some(3));
        let fl = o.series("fluid").unwrap();
        println!("GR11 refined star (2 levels, coupled, following, 20 tracers): GPU and resumed GPU equal the processor; ρ_c {:.6e} → {:.6e}", fl.rows[0][1], fl.rows.last().unwrap()[1]);
        let two = r#"
format = 2
[grid]
spacing = 1.0
points = 41
levels = 2
chains_from = 1
chain_points = 21
[initial_data]
kind = "stars"
[[initial_data.star]]
rho_c = 1.28e-3
position = [-10.0, 0.0, 0.0]
velocity = [0.0, 0.05, 0.0]
[[initial_data.star]]
rho_c = 1.28e-3
position = [10.0, 0.0, 0.0]
velocity = [0.0, -0.05, 0.0]
[evolution]
t_end = 1.0
cowling = true
[[observe]]
kind = "fluid"
every = 0.5
[[observe]]
kind = "track"
every = 0.5
[[observe]]
kind = "tracers"
every = 0.5
count = 10
"#;
        let o = compare_runs(two, &base.join("two"), &["fluid", "track"], &[], Some(2));
        println!("GR11 two stars with chains (Cowling, tracked, 10 tracers): GPU and resumed GPU equal the processor; tracked at t = 1: {:?}", o.series("track").unwrap().rows.last().unwrap());
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GR15: imported LORENE data on refined levels on the GPU (roadmaps 5g + 5f): a synthetic data set in
    /// lorene-export's format (a TOV star, K = 100, Γ = 2, with a made-up shift, extrinsic curvature and velocity)
    /// evaluated at the points and cell centres `nr-run lorene-points` writes for two fixed levels, coupled to Z4c,
    /// with tracers: the GPU run, straight and stopped and resumed, writes the processor's series bit for bit.
    #[test]
    fn gpu_refined_lorene_run_file_matches_cpu() {
        use numerical_relativity::lorene::{points_of, write_points, RawValues};
        if !gpu_available() {
            println!("GR15 skipped: no GPU device");
            return;
        }
        let base = std::env::temp_dir().join(format!("nr_gpu_refined_lorene_{}", std::process::id()));
        std::fs::create_dir_all(&base).unwrap();
        let values = base.join("values.bin");
        let text = format!(
            r#"
format = 2
[grid]
spacing = 1.0
points = 25
levels = 2
[initial_data]
kind = "lorene"
file = "{}"
[evolution]
t_end = 1.0
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.5
r_out = 4.0
[[observe]]
kind = "tracers"
every = 0.5
count = 8
"#,
            values.display()
        );
        let rf = numerical_relativity::runfile::parse(&text).unwrap();
        let pts = points_of(&rf).unwrap();
        let pp = base.join("points.bin");
        write_points(&pp, &pts).unwrap();
        let tov = numerical_relativity::fluid3d::Tov::solve(100.0, 2.0, 1.28e-3);
        RawValues::synthetic_tov(&pp, &tov).unwrap().write(&values).unwrap();
        let o = compare_runs(&text, &base.join("run"), &["fluid", "constraints"], &[], Some(2));
        let fl = o.series("fluid").unwrap();
        println!(
            "GR15 LORENE import (synthetic) on 2 levels, coupled, 8 tracers: GPU and resumed GPU equal the processor; rest mass {:.6} → {:.6}",
            fl.rows[0][3],
            fl.rows.last().unwrap()[3]
        );
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GR16: imported data with boxes that follow the stars on the GPU (roadmaps 5g + 5f): a synthetic binary in
    /// lorene-export's format (two TOV stars, K = 100, Γ = 2, at x = ∓9 moving with v_y = ±0.3, boosted and
    /// superposed), one chain of boxes per star about the run file's `[[initial_data.star_centre]]`, coupled to
    /// Z4c, tracked (the chains move a cell with the stars by t = 3), with Ψ₄'s modes and tracers: the GPU run,
    /// straight and stopped and resumed, writes the processor's series bit for bit.
    #[test]
    fn gpu_lorene_chains_follow_and_match_cpu() {
        use numerical_relativity::fluid_tree::stars::MovingStar;
        use numerical_relativity::lorene::{points_of, write_points, RawValues};
        if !gpu_available() {
            println!("GR16 skipped: no GPU device");
            return;
        }
        let base = std::env::temp_dir().join(format!("nr_gpu_lorene_chains_{}", std::process::id()));
        std::fs::create_dir_all(&base).unwrap();
        let values = base.join("values.bin");
        let text = format!(
            r#"
format = 2
[grid]
spacing = 1.0
points = 41
levels = 2
chains_from = 1
chain_points = 21
[initial_data]
kind = "lorene"
file = "{}"
[[initial_data.star_centre]]
position = [-9.0, 0.0, 0.0]
[[initial_data.star_centre]]
position = [9.0, 0.0, 0.0]
[evolution]
t_end = 3.0
[[observe]]
kind = "fluid"
every = 0.5
[[observe]]
kind = "track"
every = 0.5
[[observe]]
kind = "constraints"
every = 1.0
r_out = 4.0
[[observe]]
kind = "waves"
every = 1.0
radii = [15.0]
l_max = 2
[[observe]]
kind = "tracers"
every = 1.0
count = 8
"#,
            values.display()
        );
        let rf = numerical_relativity::runfile::parse(&text).unwrap();
        let pp = base.join("points.bin");
        write_points(&pp, &points_of(&rf).unwrap()).unwrap();
        let tov = || numerical_relativity::fluid3d::Tov::solve(100.0, 2.0, 1.28e-3);
        let stars = [MovingStar { tov: tov(), position: [-9.0, 0.0, 0.0], velocity: [0.0, 0.3, 0.0] }, MovingStar { tov: tov(), position: [9.0, 0.0, 0.0], velocity: [0.0, -0.3, 0.0] }];
        RawValues::synthetic_binary(&pp, &stars).unwrap().write(&values).unwrap();
        let o = compare_runs(&text, &base.join("run"), &["fluid", "track", "constraints", "waves"], &[], Some(5));
        let tr = o.series("track").unwrap().rows.last().unwrap().clone();
        println!("GR16 LORENE import (synthetic binary), chains following, coupled, waves, 8 tracers: GPU and resumed GPU equal the processor; tracked at t = 3: {tr:?}");
        assert!(tr[2] > 0.5 && tr[5] < -0.5, "the stars moved by more than half a coarse cell: {tr:?}");
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GR17's run file (the benchmark's combination, reduced) with its synthetic LORENE data written into `base`.
    fn benchmark_case(base: &Path) -> String {
        use numerical_relativity::fluid_tree::stars::MovingStar;
        use numerical_relativity::lorene::{points_of, write_points, RawValues};
        std::fs::create_dir_all(base).unwrap();
        let values = base.join("values.bin");
        let text = format!(
            r#"
format = 2
[grid]
spacing = 4.0
points = 37
levels = 4
chains_from = 3
common_points = 53
chain_points = 37
[initial_data]
kind = "lorene"
file = "{}"
rho_atm = 1e-10
initial_gauge = "lorene"
[[initial_data.star_centre]]
position = [-9.0, 0.0, 0.0]
[[initial_data.star_centre]]
position = [9.0, 0.0, 0.0]
[gauge]
kappa1 = 0.02
kappa2 = 0.0
[evolution]
t_end = 4.0
fluid_reconstruction = "wenoz"
fluid_riemann = "hllc"
fluid_positivity = true
fluid_excision_lapse = 0.2
[[observe]]
kind = "track"
every = 1.0
[[observe]]
kind = "fluid"
every = 1.0
[[observe]]
kind = "constraints"
every = 2.0
level = 3
[[observe]]
kind = "waves"
every = 1.0
radii = [30.0, 50.0]
l_max = 4
[[observe]]
kind = "horizon"
every = 2.0
r0 = 2.0
[[observe]]
kind = "tracers"
every = 2.0
count = 40
[[observe]]
kind = "fields"
every = 2.0
fields = ["rho", "alpha"]
plane = "xy"
"#,
            values.display()
        );
        let rf = numerical_relativity::runfile::parse(&text).unwrap();
        let pp = base.join("points.bin");
        write_points(&pp, &points_of(&rf).unwrap()).unwrap();
        let tov = || numerical_relativity::fluid3d::Tov::solve(100.0, 2.0, 1.28e-3);
        let stars = [MovingStar { tov: tov(), position: [-9.0, 0.0, 0.0], velocity: [0.0, 0.3, 0.0] }, MovingStar { tov: tov(), position: [9.0, 0.0, 0.0], velocity: [0.0, -0.3, 0.0] }];
        RawValues::synthetic_binary(&pp, &stars).unwrap().write(&values).unwrap();
        text
    }

    /// GR17: the benchmark's combination on a small layout (Study 4's run files, reduced): a synthetic binary in
    /// lorene-export's format, four levels with a common region of its own size (`common_points`) above one chain
    /// per star, WENO-Z, HLLC and the positivity limiter, the hydro-excision's threshold, and every observer of the
    /// benchmark (track, fluid, constraints on the common region, waves, horizon, tracers, the orbital plane): the
    /// GPU run, straight and stopped and resumed, writes the processor's output bit for bit.
    #[test]
    fn gpu_benchmark_combination_matches_cpu() {
        if !gpu_available() {
            println!("GR17 skipped: no GPU device");
            return;
        }
        let base = std::env::temp_dir().join(format!("nr_gpu_benchmark_combination_{}", std::process::id()));
        let text = benchmark_case(&base);
        let files = ["star_fields.xmf", "star_fields/000000.h5", "star_fields/000001.h5", "star_fields/000002.h5"];
        let o = compare_runs(&text, &base.join("run"), &["fluid", "track", "constraints", "waves", "horizon"], &files, Some(2));
        let fl = o.series("fluid").unwrap();
        println!("GR17 the benchmark's combination (common region, chains, WENO-Z/HLLC/limiter, every observer): GPU and resumed GPU equal the processor; rho_max {:.6e} -> {:.6e}", fl.rows[0][2], fl.rows.last().unwrap()[2]);
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GR20: the benchmark's combination out of core (roadmap 0.10): GR17's run file with `out_of_core = "auto"` and a
    /// `gpu_memory_budget_gb` so small that every box lives in host memory and is streamed through the card for each
    /// use (common region, chains, WENO-Z/HLLC/limiter, every observer, tracers): the GPU run, straight and stopped and
    /// resumed, writes the processor's output bit for bit; `nr-run check`'s description names the plan.
    #[test]
    fn gpu_out_of_core_benchmark_combination_matches_cpu() {
        use numerical_relativity::residency;
        if !gpu_available() {
            println!("GR20 skipped: no GPU device");
            return;
        }
        let base = std::env::temp_dir().join(format!("nr_gpu_ooc_benchmark_{}", std::process::id()));
        let text = benchmark_case(&base);
        let ft = numerical_relativity::runner::build_fluid_tree(&numerical_relativity::runfile::parse(&text).unwrap()).unwrap();
        let (bytes, shared) = crate::GpuFluidTree::bytes(&ft);
        let least = residency::least_budget(&bytes, shared);
        let keys = format!("out_of_core = \"auto\"\ngpu_memory_budget_gb = {:.9}", least as f64 / 1e9 + 1e-9);
        let gpu_text = text.replace("[evolution]", &format!("[evolution]\ndevice = \"gpu\"\n{keys}"));
        let d = numerical_relativity::runner::describe(&numerical_relativity::runfile::parse(&gpu_text).unwrap());
        println!("GR20 nr-run check: {d}");
        assert!(d.contains("out-of-core: levels 1–4 in host memory"), "{d}");
        let files = ["star_fields.xmf", "star_fields/000000.h5", "star_fields/000001.h5", "star_fields/000002.h5"];
        let o = compare_runs_with(&text, &keys, &base.join("run"), &["fluid", "track", "constraints", "waves", "horizon"], &files, Some(2));
        let fl = o.series("fluid").unwrap();
        println!("GR20 the benchmark's combination out of core (every box in host memory): GPU and resumed GPU equal the processor; rho_max {:.6e} -> {:.6e}", fl.rows[0][2], fl.rows.last().unwrap()[2]);
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GF10: a refined collapse to a black hole on the GPU (the processor's test 6, to t = 30: the horizon forms at
    /// t = 26, then the hydro-excision acts inside it): the fluid and horizon series and the excision note equal the
    /// processor's bit for bit. Several minutes for the processor's run.
    #[test]
    #[ignore = "several minutes (the processor's run); run with --include-ignored"]
    fn gpu_refined_collapse_matches_cpu() {
        if !gpu_available() {
            println!("GF10 skipped: no GPU device");
            return;
        }
        let text = r#"
format = 2
[grid]
spacing = 0.5
points = 25
levels = 3
[initial_data]
kind = "tov"
k = 100.0
gamma = 2.0
rho_c = 7.993e-3
rho_atm = 1e-10
velocity = -0.15
[evolution]
t_end = 30.0
[[observe]]
kind = "fluid"
every = 1.0
[[observe]]
kind = "horizon"
every = 1.0
r0 = 0.5
level = 2
"#;
        let base = std::env::temp_dir().join(format!("nr_gpu_refined_collapse_{}", std::process::id()));
        let o = compare_runs(text, &base, &["fluid", "horizon"], &[], None);
        let _ = std::fs::remove_dir_all(&base);
        let hz = &o.series("horizon").unwrap().rows;
        let first = hz.iter().find(|r| r[1].is_finite()).expect("a horizon forms");
        let note = o.attr("fluid_excision").expect("the excision acted");
        println!("GF10 refined collapse on the GPU equal to the processor: horizon first at t = {} (M_irr {:.5}); {note}", first[0], first[1]);
    }
}

/// GF12: every fluid scheme on refined boxes (the higher-order reconstructions with their 4 ghost layers): a static
/// TOV star on three levels (h = 1, 0.5, 0.25), on its fixed spacetime (Cowling) for every combination of
/// reconstruction, Riemann solver and positivity limiter, coupled to Z4c for one per reconstruction; and a boosted
/// star whose finest box follows it (the rebuild of a box's fluid with 4 ghost layers) with WENO-Z, HLLC and the
/// limiter. After every coarse step every value of every box equals the processor's bit for bit.
#[test]
fn gpu_refined_schemes_match_cpu() {
    if !gpu_available() {
        println!("GF12 skipped: no GPU device");
        return;
    }
    use crate::fluid::scheme_tests::{every_scheme, label};
    use numerical_relativity::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(25, 0.25, o)]];
    for scheme in every_scheme() {
        let coupled = scheme.riemann == Riemann::Hllc && scheme.positivity;
        for cowling in if coupled { vec![true, false] } else { vec![true] } {
            let make = || FluidTree::with_scheme(tree(&boxes, |x| tov.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| tov.at(x).1, Z4cParams::default(), 0.1, cowling, scheme).unwrap();
            let (mut cpu, mut mirror) = (make(), make());
            let mut gpu = GpuFluidTree::new(&mirror).unwrap();
            let mut total = 0;
            for step in 0..2 {
                cpu.step(0.25).unwrap();
                gpu.step(0.25).unwrap();
                total = assert_equal(&format!("{} step {step}", label(&scheme)), &cpu, &gpu, &mut mirror);
            }
            println!("GF12 {} static TOV on 3 levels, {}, 2 coarse steps: 0 of {total} values differ; ρ_c {:.6e}", label(&scheme), if cowling { "Cowling" } else { "coupled" }, cpu.density_at(o));
        }
    }
    // the boosted star, its finest box following it
    let scheme = FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true };
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.3, 0.0, 0.0], velocity: [0.2, 0.0, 0.0] };
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(21, 0.25, o)]];
    let make = || FluidTree::with_scheme(tree(&boxes, |x| star.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| star.at(x).1, Z4cParams::default(), 0.1, false, scheme).unwrap();
    let (mut cpu, mut mirror) = (make(), make());
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let mut centre = star.position;
    let (mut moves, mut total) = (0, 0);
    for step in 0..6 {
        cpu.step(0.25).unwrap();
        gpu.step(0.25).unwrap();
        let c = cpu.centre_of_mass(centre, 8.0, 1.28e-6).unwrap();
        gpu.download_density(&mut mirror).unwrap();
        let g = mirror.centre_of_mass(centre, 8.0, 1.28e-6).unwrap();
        assert_eq!(c.map(f64::to_bits), g.map(f64::to_bits), "step {step}: centres of rest mass differ");
        centre = c;
        let before = cpu.tree.levels[2][0].origin;
        cpu.follow_to(1, FollowTarget::Point(centre)).unwrap();
        RefinedFluidStepper::follow(&mut gpu, &mut mirror, 1, FollowTarget::Point(centre)).unwrap();
        moves += (cpu.tree.levels[2][0].origin != before) as usize;
        total = assert_equal(&format!("boosted, step {step}"), &cpu, &gpu, &mut mirror);
    }
    println!("GF12 {} boosted star followed: {moves} move(s) of the finest box, 0 of {total} values differ over 6 coarse steps", label(&scheme));
    assert!(moves >= 1, "the finest box did not move");
}

/// Budgets for out-of-core tests of `ft`: the least (every box in host memory, streamed through the card for each
/// use) and a mixed one (the finer boxes on the card, the coarse ones on the host).
fn test_budgets(ft: &FluidTree) -> (u64, u64) {
    let (bytes, shared) = GpuFluidTree::bytes(ft);
    crate::tiers::test_budgets(&bytes, shared)
}

/// The GPU trees of the out-of-core tests: in-core, and out of core with the least and the mixed budget.
fn three_trees(ft: &FluidTree) -> Vec<GpuFluidTree> {
    let (least, half) = test_budgets(ft);
    let mem = |b: u64| GpuMemory { out_of_core: true, budget: Some(b) };
    let gpus = vec![GpuFluidTree::new(ft).unwrap(), GpuFluidTree::with_memory(ft, mem(least)).unwrap(), GpuFluidTree::with_memory(ft, mem(half)).unwrap()];
    let on_card = |g: &GpuFluidTree| g.plan().unwrap().resident.iter().flatten().filter(|&&r| r).count();
    let boxes = ft.tree.levels.iter().map(|l| l.len()).sum::<usize>();
    assert!(gpus[0].plan().is_none());
    assert_eq!(on_card(&gpus[1]), 0, "least budget: every box in host memory");
    assert!(on_card(&gpus[2]) > 0 && on_card(&gpus[2]) < boxes, "mixed: some boxes on the card: {:?}", gpus[2].plan().unwrap().resident);
    gpus
}

/// The pools of the out-of-core trees kept to their limits and the coarse boxes were streamed.
fn check_tiers(what: &str, gpus: &[GpuFluidTree]) {
    for (k, g) in gpus.iter().enumerate().skip(1) {
        let st = g.tier_stats().unwrap();
        println!("{what} {} budget: {}", ["least", "mixed"][k - 1], RefinedFluidStepper::memory_report(g).unwrap());
        assert_eq!(st.over, 0, "the pool stayed within its limit");
        assert!(st.peak <= st.limit, "peak {} above the limit {}", st.peak, st.limit);
        assert!(st.to_device > 0 && st.to_host > 0, "boxes were streamed");
    }
}

/// GR19: the refined fluid out of core (roadmap 0.10): GF7's boosted star coupled to Z4c (with a fourth, coarser level,
/// so that a plan with some boxes on the card and some on the host exists for such small boxes), its finest box
/// following the star's centre of rest mass (summed from the GPU's D and ρ, a box in host memory read from there), and
/// GF6's static TOV star on its fixed spacetime (four levels too; Cowling: the cells' metric a persistent buffer of each box), each
/// evolved in-core and out of core with two forced budgets, the least (every box in host memory, streamed through
/// the card for each use: its step, its children's band and ghost cells, the restriction and refluxing into it) and
/// a mixed one (the finer boxes on the card); after every coarse step every value of every box of all three equals the
/// processor's bit for bit, also after a resume from the downloaded state (as from a checkpoint), and the pools keep
/// to their limits.
#[test]
fn gpu_out_of_core_fluid_tree_matches_in_core_and_cpu() {
    if !gpu_available() {
        println!("GR19 skipped: no GPU device");
        return;
    }
    // the boosted star, its finest box following
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.3, 0.0, 0.0], velocity: [0.2, 0.0, 0.0] };
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 2.0, o)], vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(17, 0.25, o)]];
    let make = || FluidTree::new(tree(&boxes, |x| star.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| star.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
    let mut cpu = make();
    let mut mirrors = [make(), make(), make()];
    let mut gpus = three_trees(&cpu);
    let budgets = test_budgets(&cpu);
    let mut centre = star.position;
    let (mut moves, mut total) = (0, 0);
    for step in 0..6 {
        cpu.step(0.25).unwrap();
        for g in gpus.iter_mut() {
            g.step(0.25).unwrap();
        }
        let c = cpu.centre_of_mass(centre, 8.0, 1.28e-6).unwrap();
        for (k, (g, m)) in gpus.iter_mut().zip(mirrors.iter_mut()).enumerate() {
            g.download_density(m).unwrap();
            let gc = m.centre_of_mass(centre, 8.0, 1.28e-6).unwrap();
            assert_eq!(c.map(f64::to_bits), gc.map(f64::to_bits), "step {step}, GPU tree {k}: centres of rest mass differ");
        }
        centre = c;
        let before = cpu.tree.levels[3][0].origin;
        cpu.follow_to(1, FollowTarget::Point(centre)).unwrap();
        for (g, m) in gpus.iter_mut().zip(mirrors.iter_mut()) {
            RefinedFluidStepper::follow(g, m, 1, FollowTarget::Point(centre)).unwrap();
        }
        moves += (cpu.tree.levels[3][0].origin != before) as usize;
        if step == 3 {
            // stop and resume: new GPU trees from the downloaded state, as a run resumed from its checkpoint
            for (k, (g, m)) in gpus.iter_mut().zip(mirrors.iter_mut()).enumerate().skip(1) {
                g.download_into(m).unwrap();
                let b = if k == 1 { budgets.0 } else { budgets.1 };
                *g = GpuFluidTree::with_memory(m, GpuMemory { out_of_core: true, budget: Some(b) }).unwrap();
            }
        }
        for (k, (g, m)) in gpus.iter().zip(mirrors.iter_mut()).enumerate() {
            total += assert_equal(&format!("step {step}, GPU tree {k}"), &cpu, g, m);
        }
    }
    assert!(moves >= 1, "the finest box did not move");
    check_tiers("GR19 boosted star", &gpus);
    println!("GR19 boosted star, coupled, followed ({moves} moves), in-core and out of core (least and mixed budgets, a resume): 0 of {total} values differ over 6 coarse steps");
    // the static star on its fixed spacetime
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let boxes = vec![vec![(25, 2.0, o)], vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(25, 0.25, o)]];
    let make = || FluidTree::new(tree(&boxes, |x| tov.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
    let cpu_c = {
        let mut c = make();
        let mut mirrors = [make(), make(), make()];
        let mut gpus = three_trees(&c);
        let mut total = 0;
        for step in 0..3 {
            c.step(0.25).unwrap();
            for (k, (g, m)) in gpus.iter_mut().zip(mirrors.iter_mut()).enumerate() {
                g.step(0.25).unwrap();
                total += assert_equal(&format!("Cowling step {step}, GPU tree {k}"), &c, g, m);
            }
        }
        check_tiers("GR19 Cowling", &gpus);
        println!("GR19 static TOV, Cowling, in-core and out of core: 0 of {total} values differ over 3 coarse steps");
        c
    };
    assert!(cpu_c.rest_mass() > 0.0);
}

/// One of the benchmark's layouts for GR22: its name, the full layout (points of the single boxes, of the common region
/// and of the chain boxes, the coarsest spacing), a reduced copy with the same levels for the emulation (per level:
/// points, spacing, centre), and the budgets (GB) to plan for.
struct Layout {
    name: &'static str,
    full: (usize, usize, usize, f64),
    reduced: Vec<Vec<(usize, f64, [f64; 3])>>,
    budgets: &'static [f64],
}

/// Eight levels: six single boxes of `p` points, a common region of `c`, two chain boxes of `k` at ±`d`.
fn eight_levels(p: usize, c: usize, k: usize, h0: f64, d: f64) -> Vec<Vec<(usize, f64, [f64; 3])>> {
    let o = [0.0; 3];
    let mut v: Vec<Vec<(usize, f64, [f64; 3])>> = (0..6).map(|l| vec![(p, h0 / (1u64 << l) as f64, o)]).collect();
    v.push(vec![(c, h0 / 64.0, o)]);
    v.push(vec![(k, h0 / 128.0, [-d, 0.0, 0.0]), (k, h0 / 128.0, [d, 0.0, 0.0])]);
    v
}

/// The bytes of a full eight-level layout's boxes (as `GpuFluidTree::bytes` counts them) and its shared work arrays.
fn full_bytes(p: usize, c: usize, k: usize) -> (Vec<Vec<residency::BoxBytes>>, u64) {
    let mut b: Vec<Vec<residency::BoxBytes>> = (0..6).map(|l| vec![residency::fluid_box(p, (l > 0).then_some(p), false, true, true)]).collect();
    b.push(vec![residency::fluid_box(c, Some(p), false, true, true)]);
    b.push(vec![residency::fluid_box(k, Some(c), false, true, false); 2]);
    let n = p.max(c).max(k);
    (b, residency::fluid_shared(n * n * n, (n - 1).pow(3)))
}

/// GR22 (a measurement; `--ignored`): what out-of-core costs for the benchmark's medium and fine layouts (n = 96: six
/// boxes of 65³, a common region of 113³, two chains of 81³; n = 128: 89³, 145³, 109³). For each budget the full
/// layout's plan is made; a reduced copy of the layout (the same eight levels, fewer points) runs in emulation with a
/// budget that gives the same plan, in-core and out of core, equal bit for bit; the bytes streamed in its second
/// coarse step, scaled by the ratio of the full layout's host memory to the reduced one's, give the full layout's
/// traffic per coarse step. The RTX 4090's time per coarse step is estimated at 68 ns per point and step (the study's
/// estimate, studies/neutron-star-merger/README.md) and the copies at 12 GB/s (PCIe 3 x16) and 25 GB/s (PCIe 4 x16),
/// not overlapped with the kernels.
#[test]
#[ignore]
fn gpu_out_of_core_benchmark_traffic() {
    if !gpu_available() {
        println!("GR22 skipped: no GPU device");
        return;
    }
    let layouts = [
        Layout { name: "medium (n = 96)", full: (65, 113, 81, 32.0), reduced: eight_levels(21, 25, 13, 32.0, 2.0), budgets: &[23.0, 8.0, 7.0] },
        Layout { name: "fine (n = 128)", full: (89, 145, 109, 24.0), reduced: eight_levels(29, 41, 29, 24.0, 3.0), budgets: &[23.0, 18.0, 16.0] },
    ];
    let matter = |d: f64| {
        move |x: [f64; 3]| -> Prim5 {
            let bump = |c: f64| {
                let r: f64 = ((x[0] - c).powi(2) + x[1] * x[1] + x[2] * x[2]).sqrt();
                if r < 1.0 { (std::f64::consts::FRAC_PI_2 * r).cos().powi(2) } else { 0.0 }
            };
            [1e-8 * (1.0 + 100.0 * (bump(-d) + bump(d))), 0.0, 0.0, 0.0, 1e-10]
        }
    };
    for lay in &layouts {
        let (p, c, k, h0) = lay.full;
        let (fb, fshared) = full_bytes(p, c, k);
        let d = lay.reduced[7][1].2[0];
        let make = || FluidTree::new(tree(&lay.reduced, |_| FLAT), GammaLaw { gamma: 2.0 }, 1e-10, matter(d), Z4cParams::default(), 0.1, false).unwrap();
        let reduced = make();
        let (rb, rshared) = GpuFluidTree::bytes(&reduced);
        let dt = 0.25 * h0;
        // the full layout's points times their steps per coarse step
        let point_steps: f64 = (0..8).map(|l| {
            let n = if l < 6 { p } else if l == 6 { c } else { k };
            (n * n * n) as f64 * (1u64 << l) as f64 * if l == 7 { 2.0 } else { 1.0 }
        }).sum();
        let t_step = point_steps * 68e-9;
        println!("GR22 {}: {:.0} M point-steps per coarse step (dt = {dt}), about {:.1} s on the RTX 4090 in-core; in-core {:.2} GB",
            lay.name, point_steps / 1e6, t_step, residency::plan(&fb, fshared, u64::MAX).in_core_bytes as f64 / 1e9);
        // in-core reference on the reduced layout
        let mut base = GpuFluidTree::new(&make()).unwrap();
        base.step(dt).unwrap();
        let t0 = std::time::Instant::now();
        base.step(dt).unwrap();
        let t_in = t0.elapsed().as_secs_f64();
        for &gb in lay.budgets {
            let full_plan = residency::plan(&fb, fshared, (gb * 1e9) as u64);
            if full_plan.all_resident() {
                println!("GR22 {} at {gb} GB: {}; nothing streams (the work arrays shared, every box on the card)", lay.name, full_plan.describe());
                continue;
            }
            // a budget for the reduced layout with the same boxes on the card
            let (least, full) = (residency::least_budget(&rb, rshared), residency::plan(&rb, rshared, u64::MAX).device_bytes);
            let Some(b) = (0..=4000u64).map(|j| least + (full - least) * j / 4000).find(|&b| residency::plan(&rb, rshared, b).resident == full_plan.resident) else {
                println!("GR22 {} at {gb} GB: {}; no reduced budget gives this plan", lay.name, full_plan.describe());
                continue;
            };
            let rplan = residency::plan(&rb, rshared, b);
            let mut g = GpuFluidTree::with_memory(&make(), GpuMemory { out_of_core: true, budget: Some(b) }).unwrap();
            g.step(dt).unwrap();
            let s1 = g.tier_stats().unwrap();
            let t0 = std::time::Instant::now();
            g.step(dt).unwrap();
            let t_ooc = t0.elapsed().as_secs_f64();
            let s2 = g.tier_stats().unwrap();
            // equal to the in-core run, bit for bit
            let (mut m1, mut m2) = (make(), make());
            base.download_into(&mut m1).unwrap();
            g.download_into(&mut m2).unwrap();
            let (diff, total, _) = differing(&m1, &m2);
            assert_eq!(diff, 0, "{}: out of core differs from in-core in {diff} of {total} values", lay.name);
            let scale = full_plan.host_bytes as f64 / rplan.host_bytes as f64;
            let (to_dev, to_host) = ((s2.to_device - s1.to_device) as f64 * scale, (s2.to_host - s1.to_host) as f64 * scale);
            let slow = |bw: f64| 1.0 + (to_dev + to_host) / bw / t_step;
            let per_m = to_host / dt;
            let per_hour = |bw: f64| to_host / (t_step + (to_dev + to_host) / bw) * 3600.0;
            println!(
                "GR22 {} at {gb} GB: {}\n      per coarse step {:.2} GB onto the card, {:.2} GB to host memory (reduced copy: {:.3} and {:.3} GB, x{scale:.1}); \
                 4090 slowdown x{:.3} (PCIe 3), x{:.3} (PCIe 4); host writes {:.3} GB per M, {:.0} GB per hour (PCIe 4); \
                 emulation: in-core {t_in:.1} s, out of core {t_ooc:.1} s per coarse step (x{:.2}); 0 of {total} values differ",
                lay.name,
                full_plan.describe(),
                to_dev / 1e9,
                to_host / 1e9,
                (s2.to_device - s1.to_device) as f64 / 1e9,
                (s2.to_host - s1.to_host) as f64 / 1e9,
                slow(12e9),
                slow(25e9),
                per_m / 1e9,
                per_hour(25e9) / 1e9,
                t_ooc / t_in
            );
        }
    }
}
