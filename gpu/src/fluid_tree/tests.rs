use super::*;
use crate::gpu_available;
use roemer_core::hydro::eos::GammaLaw;
use roemer_core::hydro::fluid3d::{Prim5, Tov};
use roemer_core::hydro::fluid_tree::stars::MovingStar;
use roemer_core::mesh::refinement_tree::{FollowTarget, RefinedTree};
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use roemer_core::hydro::fluid_options::{FluidOptions, Prolongation};

type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);
pub(crate) const FLAT: Adm = ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]);

/// A tree of boxes (per level: points, spacing, centre), its spacetime from `adm` (as the processor's tests).
pub(crate) fn tree(boxes: &[Vec<(usize, f64, [f64; 3])>], adm: impl Fn([f64; 3]) -> Adm + Sync) -> RefinedTree {
    let mut t = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
    t.fill_from_adm(adm);
    t
}

/// The number of values of `a` and `b` whose bits differ (every box's spacetime, time history, conserved and
/// primitive variables), the number compared and the largest difference; panics when the layouts or times differ.
pub(crate) fn differing(a: &FluidTree, b: &FluidTree) -> (usize, usize, f64) {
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
            count(f.u.as_flattened(), g.u.as_flattened());
            count(f.q.as_flattened(), g.q.as_flattened());
            // a tabulated EOS: D Y_e and Y_e (empty otherwise)
            count(&f.dye, &g.dye);
            count(&f.ye, &g.ye);
            count(&f.temp, &g.temp);
            // neutrino leakage: the optical depths (empty otherwise)
            count(&f.tau.iter().flatten().copied().collect::<Vec<_>>(), &g.tau.iter().flatten().copied().collect::<Vec<_>>());
            // M1: the radiation and χ (empty otherwise)
            count(&f.rad.iter().flatten().copied().collect::<Vec<_>>(), &g.rad.iter().flatten().copied().collect::<Vec<_>>());
            count(&f.chi.iter().flatten().copied().collect::<Vec<_>>(), &g.chi.iter().flatten().copied().collect::<Vec<_>>());
        }
    }
    count(&a.m1_left, &b.m1_left);
    assert_eq!(a.m1_fallbacks, b.m1_fallbacks, "M1 fallbacks");
    assert_eq!(a.m1_failures, b.m1_failures, "M1 failures");
    (diff, total, max)
}

/// Download the GPU state into `mirror` and assert that every value equals the processor's.
pub(crate) fn assert_equal(what: &str, cpu: &FluidTree, gpu: &GpuFluidTree, mirror: &mut FluidTree) -> usize {
    gpu.download_into(mirror).unwrap();
    let (diff, total, max) = differing(cpu, mirror);
    assert_eq!(diff, 0, "{what}: {diff} of {total} values differ (max |Δ| {max:.1e})");
    total
}

pub(crate) fn totals(f: &FluidTree) -> [f64; 5] {
    std::array::from_fn(|v| f.total(v))
}

/// GF6: a static TOV star (K = 100, Γ = 2, ρ_c = 1.28e-3) on three levels centred on it (h = 1, 0.5, 0.25), coupled
/// to Z4c and on its fixed spacetime (Cowling): after every coarse step every value of every box (spacetime, time
/// history, conserved and primitive variables) is computationally equivalent to the processor's (identical to the last bit).
#[test]
fn gpu_refined_tov_matches_cpu() {
    if !gpu_available() {
        println!("GF6 skipped: no GPU device");
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(25, 0.25, o)]];
    // (the prolongation of the releases before 0.10, and MC, the run files' default since 0.10: fc_ghosts' two modes)
    for (cowling, how) in [(false, Prolongation::Minmod), (true, Prolongation::Minmod), (false, Prolongation::Mc)] {
        let make = || FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_prolongation(how), |x| tov.at(x).1, Z4cParams::default(), 0.1, cowling).unwrap();
        let (mut cpu, mut mirror) = (make(), make());
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..3 {
            cpu.step(0.25).unwrap();
            gpu.step(0.25).unwrap();
            total = assert_equal(&format!("{how:?}, step {step}"), &cpu, &gpu, &mut mirror);
        }
        println!(
            "GF6 static TOV on 3 levels, {}, prolongation {}, 3 coarse steps: 0 of {total} values differ; ρ_c {:.6e}, rest mass {:.6}",
            if cowling { "Cowling" } else { "coupled to Z4c" },
            how.name(),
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
    use roemer_core::hydro::eos::{Eos, Hybrid, PiecewisePolytrope};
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
        let make = || FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(eos, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, cowling).unwrap();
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

/// GF15: the atmosphere's options ([`roemer_core::hydro::fluid3d::Atmosphere`]: the threshold, the fallbacks'
/// densities and the radial profile) with a low floor (ρ_atm = 10⁻¹⁴, about 10⁻¹¹ ρ_c), WENO-Z, HLLC and the
/// positivity limiter: a boosted star (v = 0.2) on three levels coupled to Z4c, and the same star on one level
/// (the vertex-centred fluid, coupled). After every step every value is computationally equivalent to the processor's; the
/// profile lowers the far floor and acts (the processor's run without it differs).
#[test]
fn gpu_atmosphere_options_match_cpu() {
    use roemer_core::hydro::fluid3d::{Atmosphere, FluidZ4c};
    use roemer_core::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    if !gpu_available() {
        println!("GF15 skipped: no GPU device");
        return;
    }
    let scheme = FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true };
    let atm = Atmosphere { threshold: 1.0, reset_below: Some(1e-7), cold_below: Some(1e-5), profile: Some((4.0, 3.0)), pressure_floor: Some(1e-20), ..Atmosphere::default() };
    let rho_atm = 1e-14;
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.3, 0.0, 0.0], velocity: [0.2, 0.0, 0.0] };
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(25, 0.25, o)]];
    let make = |a: Atmosphere| FluidTree::new(tree(&boxes, |x| star.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, rho_atm).with_atmosphere(a).with_scheme(scheme), |x| star.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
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
        let f = roemer_core::hydro::fluid3d::Fluid3d::new(&g, FluidOptions::new(GammaLaw { gamma: 2.0 }, rho_atm).with_atmosphere(a).with_scheme(scheme), |x| star.at(x).1);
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
/// centres are computationally equivalent to the processor's, the finest box moves (through the processor: download, follow and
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
    let make = || FluidTree::new(tree(&boxes, |x| star.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| star.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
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
pub(crate) fn blob(centre: [f64; 3], v: [f64; 3]) -> impl Fn([f64; 3]) -> Prim5 + Sync {
    move |x: [f64; 3]| {
        let r: f64 = (0..3).map(|a| (x[a] - centre[a]).powi(2)).sum::<f64>().sqrt();
        let bump = if r < 0.3 { 2.0 * (std::f64::consts::FRAC_PI_2 * r / 0.3).cos().powi(2) } else { 0.0 };
        [1.0 + bump, v[0], v[1], v[2], 1.0]
    }
}

/// GF8: refluxing on the GPU: a blob crossing the edge of a refined box in flat space (the processor's refluxing
/// test). With refluxing the conserved totals (D, S_i, τ over the composite grid) are computationally equivalent to the processor's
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
            let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob([-0.4, 0.0, 0.0], [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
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
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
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

pub(crate) mod run_file_tests {
    use crate::gpu_available;
    use roemer_core::run::output::RunOutput;
    use roemer_core::run::runner::{run_with, RunOptions};
    use std::path::Path;

    pub(crate) fn bits(x: &[Vec<f64>]) -> Vec<u64> {
        x.iter().flatten().map(|v| v.to_bits()).collect()
    }

    /// The log's lines of fall-backs and resets (`FluidTreeSystem::log_fall_back`).
    fn fall_back_lines(log: &[String]) -> Vec<String> {
        log.iter().filter(|l| l.contains(": since t = ") || l.contains(": fall-back to t = ")).cloned().collect()
    }

    /// Run `text` on the processor and on the GPU into `base`/cpu and `base`/gpu, and (with `stop`) on the GPU
    /// stopped after `stop` steps and resumed into `base`/resumed; assert that every series of `series` and every
    /// file of `files` is computationally equivalent.
    pub(crate) fn compare_runs(text: &str, base: &Path, series: &[&str], files: &[&str], stop: Option<usize>) -> RunOutput {
        let cpu_rf = roemer_core::run::runfile::parse(text).unwrap();
        let gpu_rf = roemer_core::run::runfile::parse(&format!("{text}\n[device]\nkind = \"gpu\"\n")).unwrap();
        let opts = crate::gpu_options();
        let (dc, dg, dr) = (base.join("cpu"), base.join("gpu"), base.join("resumed"));
        let mut logs = [Vec::new(), Vec::new(), Vec::new()];
        run_with(&cpu_rf, "star", &dc, &[], &RunOptions::default(), |l| logs[0].push(l.to_string())).unwrap();
        run_with(&gpu_rf, "star", &dg, &[], &opts, |l| logs[1].push(l.to_string())).unwrap();
        let mut dirs = vec![&dg];
        if let Some(k) = stop {
            run_with(&gpu_rf, "star", &dr, &[], &opts.clone().stop_after_steps(Some(k)).checkpoint_minutes(1e9), |l| logs[2].push(l.to_string())).unwrap();
            assert!(dr.join("checkpoints/star.ckpt").exists());
            run_with(&gpu_rf, "star", &dr, &[], &opts, |l| logs[2].push(l.to_string())).unwrap();
            dirs.push(&dr);
        }
        // the cells that fell back or were reset, counted alike and told at the same steps
        let told = fall_back_lines(&logs[0]);
        for l in &logs[1..=dirs.len()] {
            assert_eq!(told, fall_back_lines(l), "the log's fall-backs differ from the processor's");
        }
        std::fs::write(dc.join("fall_back.txt"), told.join("\n")).unwrap();
        println!("{}", told.join("\n"));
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

    /// A run stopped after `stop` steps on one device and resumed on the other (interface review A3: the checkpoint
    /// identity does not hold the device) writes output computationally equivalent to the processor's straight run, both ways round.
    fn cross_device_resume(text: &str, base: &Path, series: &[&str], stop: usize) {
        let cpu_rf = roemer_core::run::runfile::parse(text).unwrap();
        let gpu_rf = roemer_core::run::runfile::parse(&format!("{text}\n[device]\nkind = \"gpu\"\n")).unwrap();
        let opts = crate::gpu_options();
        let dc = base.join("cpu");
        run_with(&cpu_rf, "star", &dc, &[], &RunOptions::default(), |_| {}).unwrap();
        let c = RunOutput::read(&dc.join("star.h5")).unwrap();
        for (first, then, name) in [(&cpu_rf, &gpu_rf, "cpu_then_gpu"), (&gpu_rf, &cpu_rf, "gpu_then_cpu")] {
            let d = base.join(name);
            run_with(first, "star", &d, &[], &opts.clone().stop_after_steps(Some(stop)).checkpoint_minutes(1e9), |_| {}).unwrap();
            assert!(d.join("checkpoints/star.ckpt").exists());
            run_with(then, "star", &d, &[], &opts, |_| {}).unwrap();
            let r = RunOutput::read(&d.join("star.h5")).unwrap();
            for s in series {
                assert_eq!(bits(&c.series(s).unwrap().rows), bits(&r.series(s).unwrap().rows), "{s}: {name} differs from the processor's straight run");
            }
        }
    }

    /// GR11: refined fluid runs from run files with `[device] kind = "gpu"` write output computationally equivalent to the
    /// processor's, also when stopped and resumed from a checkpoint on the GPU: a TOV star on two levels coupled to Z4c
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
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 25
levels = 2
[grid.follow]
body = 1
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
t_end = 1.5
[evolution.damping]
kappa1 = 0.02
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
name = "tracers_4"
every = 0.25
count = 12
[[observe]]
kind = "tracers"
name = "tracers_5"
every = 0.5
count = 8
integrate_every_steps = 3
"#;
        let files = ["star_fields.xmf", "star_fields/000000.h5", "star_fields/000001.h5", "star_fields/000002.h5"];
        let o = compare_runs(follow, &base.join("follow"), &["fluid", "constraints"], &files, Some(3));
        let fl = o.series("fluid").unwrap();
        println!("GR11 refined star (2 levels, coupled, following, 20 tracers): GPU and resumed GPU equal the processor; ρ_c {:.6e} → {:.6e}", fl.rows[0][1], fl.rows.last().unwrap()[1]);
        let two = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 41
levels = 2
[grid.chains]
first_level = 2
points = 21
[initial_data]
kind = "stars"
[[initial_data.star]]
rho_c = 1.28e-3
position = [-10.0, 0.0, 0.0]
velocity = [0.0, 0.05, 0.0]
k = 100.0
[[initial_data.star]]
rho_c = 1.28e-3
position = [10.0, 0.0, 0.0]
velocity = [0.0, -0.05, 0.0]
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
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
        cross_device_resume(two, &base.join("two_cross"), &["fluid", "track"], 2);
        println!("GR11 two stars with chains (Cowling, tracked, 10 tracers): GPU and resumed GPU equal the processor; tracked at t = 1: {:?}", o.series("track").unwrap().rows.last().unwrap());
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GR-branch: a run branched from a checkpoint (`roemer run --from`) on the GPU. The checkpoint written on the
    /// processor at t = 0.75; the GPU branch with the same numerics writes rows from there on computationally
    /// equivalent to the processor's straight rows (the tracers restored); a GPU branch with dissipation 0.3 and Courant 0.2 from a checkpoint
    /// written on the GPU runs (its steps counted from the checkpoint's time).
    #[test]
    fn gpu_branch_from_a_checkpoint() {
        if !gpu_available() {
            println!("GR-branch skipped: no GPU device");
            return;
        }
        let text = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 25
levels = 2
[grid.follow]
body = 1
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
t_end = 1.5
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "tracers"
every = 0.25
count = 6
"#;
        let base = std::env::temp_dir().join(format!("nr_gpu_branch_{}", std::process::id()));
        let cpu_rf = roemer_core::run::runfile::parse(text).unwrap();
        let gpu_text = format!("{text}\n[device]\nkind = \"gpu\"\n");
        let gpu_rf = roemer_core::run::runfile::parse(&gpu_text).unwrap();
        let gpu = crate::gpu_options();
        let stop = |o: &RunOptions| o.clone().stop_after_steps(Some(3)).checkpoint_minutes(1e9);
        let (straight, cpu_stop, gpu_stop) = (base.join("straight"), base.join("cpu_stop"), base.join("gpu_stop"));
        run_with(&cpu_rf, "star", &straight, &[], &RunOptions::default(), |_| {}).unwrap();
        run_with(&cpu_rf, "star", &cpu_stop, &[], &stop(&RunOptions::default()), |_| {}).unwrap();
        // the device is not among the settings: a GPU run branches from the processor's checkpoint
        let same = base.join("same");
        run_with(&gpu_rf, "star", &same, &[], &gpu.clone().branch_from(Some(cpu_stop.join("checkpoints/star.ckpt"))), |_| {}).unwrap();
        let (a, b) = (RunOutput::read(&straight.join("star.h5")).unwrap(), RunOutput::read(&same.join("star.h5")).unwrap());
        let mut n = 0;
        for s in ["fluid", "tracers", "tracers_0003"] {
            let after: Vec<Vec<f64>> = a.series(s).unwrap().rows.iter().filter(|r| r[0] >= 0.75 - 1e-9).cloned().collect();
            assert_eq!(bits(&after), bits(&b.series(s).unwrap().rows), "{s}: the GPU branch differs from the straight run");
            n += after.len();
        }
        // a GPU checkpoint, branched on the GPU with other numerics
        run_with(&gpu_rf, "star", &gpu_stop, &[], &stop(&gpu), |_| {}).unwrap();
        let other = roemer_core::run::runfile::parse(&gpu_text.replace("t_end = 1.5", "t_end = 1.55\ndissipation = 0.3\ncourant = 0.2")).unwrap();
        let br = base.join("other");
        run_with(&other, "star", &br, &[], &gpu.clone().branch_from(Some(gpu_stop.join("checkpoints/star.ckpt"))), |_| {}).unwrap();
        let o = RunOutput::read(&br.join("star.h5")).unwrap();
        assert_eq!(o.attr("branch_t0"), Some("0.75"));
        let last = o.series("fluid").unwrap().rows.last().unwrap().clone();
        assert!(last[0] > 1.3 && last.iter().all(|v| v.is_finite()), "{last:?}");
        println!("GR-branch: {n} rows of the GPU branch equal the processor's straight run from t = 0.75; the GPU branch with dissipation 0.3, Courant 0.2 ran to t = {}", last[0]);
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GR15: imported LORENE data on refined levels on the GPU (roadmaps 5g + 5f): a synthetic data set in
    /// lorene-export's format (a TOV star, K = 100, Γ = 2, with a made-up shift, extrinsic curvature and velocity)
    /// evaluated at the points and cell centres `roemer lorene-points` writes for two fixed levels, coupled to Z4c,
    /// with tracers: the GPU run, straight and stopped and resumed, writes series computationally equivalent to the processor's.
    #[test]
    fn gpu_refined_lorene_run_file_matches_cpu() {
        use roemer_core::initial_data::lorene::{write_points, RawValues};
        use roemer_core::run::import_points::points_of;
        if !gpu_available() {
            println!("GR15 skipped: no GPU device");
            return;
        }
        let base = std::env::temp_dir().join(format!("nr_gpu_refined_lorene_{}", std::process::id()));
        std::fs::create_dir_all(&base).unwrap();
        let values = base.join("values.bin");
        let text = format!(
            r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 25
levels = 2
[initial_data]
kind = "lorene"
file = "{}"
[fluid.eos]
kind = "from_data"
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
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
        let rf = roemer_core::run::runfile::parse(&text).unwrap();
        let pts = points_of(&rf).unwrap();
        let pp = base.join("points.bin");
        write_points(&pp, &pts).unwrap();
        let tov = roemer_core::hydro::fluid3d::Tov::solve(100.0, 2.0, 1.28e-3);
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
    /// straight and stopped and resumed, writes series computationally equivalent to the processor's.
    #[test]
    fn gpu_lorene_chains_follow_and_match_cpu() {
        use roemer_core::hydro::fluid_tree::stars::MovingStar;
        use roemer_core::initial_data::lorene::{write_points, RawValues};
        use roemer_core::run::import_points::points_of;
        if !gpu_available() {
            println!("GR16 skipped: no GPU device");
            return;
        }
        let base = std::env::temp_dir().join(format!("nr_gpu_lorene_chains_{}", std::process::id()));
        std::fs::create_dir_all(&base).unwrap();
        let values = base.join("values.bin");
        let text = format!(
            r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 41
levels = 2
[grid.chains]
first_level = 2
points = 21
[initial_data]
kind = "lorene"
file = "{}"
[[initial_data.star_centre]]
position = [-9.0, 0.0, 0.0]
[[initial_data.star_centre]]
position = [9.0, 0.0, 0.0]
[fluid.eos]
kind = "from_data"
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0
[evolution]
t_end = 3.0
[evolution.damping]
kappa1 = 0.02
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
radii = [14.0]
l_max = 2
[[observe]]
kind = "tracers"
every = 1.0
count = 8
"#,
            values.display()
        );
        let rf = roemer_core::run::runfile::parse(&text).unwrap();
        let pp = base.join("points.bin");
        write_points(&pp, &points_of(&rf).unwrap()).unwrap();
        let tov = || roemer_core::hydro::fluid3d::Tov::solve(100.0, 2.0, 1.28e-3);
        let stars = [MovingStar { tov: tov(), position: [-9.0, 0.0, 0.0], velocity: [0.0, 0.3, 0.0] }, MovingStar { tov: tov(), position: [9.0, 0.0, 0.0], velocity: [0.0, -0.3, 0.0] }];
        RawValues::synthetic_binary(&pp, &stars).unwrap().write(&values).unwrap();
        let o = compare_runs(&text, &base.join("run"), &["fluid", "track", "constraints", "waves"], &[], Some(5));
        let tr = o.series("track").unwrap().rows.last().unwrap().clone();
        println!("GR16 LORENE import (synthetic binary), chains following, coupled, waves, 8 tracers: GPU and resumed GPU equal the processor; tracked at t = 3: {tr:?}");
        assert!(tr[2] > 0.5 && tr[5] < -0.5, "the stars moved by more than half a coarse cell: {tr:?}");
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GR32: FUKA's import on the GPU (0.10, `kind = "fuka"`, the registry's entry): a synthetic binary in
    /// fuka-export's format (two TOV stars of SLy with Γ_th = 1.8, at x = ∓9 moving with v_y = ±0.3, written in FUKA's
    /// units), the evolution's SLy in `[fluid]` checked against it, one chain of boxes per star about the run file's
    /// centres, coupled to Z4c, tracked: the GPU run, straight and stopped and resumed, writes series computationally
    /// equivalent to the processor's.
    #[test]
    fn gpu_fuka_chains_follow_and_match_cpu() {
        use roemer_core::hydro::fluid_tree::stars::MovingStar;
        use roemer_core::initial_data::fuka::{km_per_unit, RawFuka};
        use roemer_core::initial_data::lorene::write_points_in;
        use roemer_core::run::import_points::points_of;
        if !gpu_available() {
            println!("GR32 skipped: no GPU device");
            return;
        }
        let base = std::env::temp_dir().join(format!("nr_gpu_fuka_chains_{}", std::process::id()));
        std::fs::create_dir_all(&base).unwrap();
        let values = base.join("bns.values");
        let text = format!(
            r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 41
levels = 2
[grid.chains]
first_level = 2
points = 21
[initial_data]
kind = "fuka"
file = "{}"
[[initial_data.star_centre]]
position = [-9.0, 0.0, 0.0]
[[initial_data.star_centre]]
position = [9.0, 0.0, 0.0]
[fluid.eos]
kind = "piecewise"
name = "sly"
gamma_th = 1.8
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0
[evolution]
t_end = 2.0
[evolution.damping]
kappa1 = 0.02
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
"#,
            values.display()
        );
        let rf = roemer_core::run::runfile::parse(&text).unwrap();
        let pp = base.join("bns.points");
        write_points_in(&pp, &points_of(&rf).unwrap(), km_per_unit()).unwrap();
        let eos = roemer_core::hydro::eos::Eos::Hybrid(roemer_core::hydro::eos::Hybrid { cold: roemer_core::hydro::eos::PiecewisePolytrope::builtin("sly").unwrap(), gamma_th: 1.8 });
        let tov = || roemer_core::hydro::fluid3d::Tov::solve_eos(&eos, 0.0, 1.28e-3);
        let stars = [MovingStar { tov: tov(), position: [-9.0, 0.0, 0.0], velocity: [0.0, 0.3, 0.0] }, MovingStar { tov: tov(), position: [9.0, 0.0, 0.0], velocity: [0.0, -0.3, 0.0] }];
        RawFuka::synthetic_binary(&pp, &stars, &eos, "Cold_PWPoly").unwrap().write(&values).unwrap();
        let o = compare_runs(&text, &base.join("run"), &["fluid", "track", "constraints"], &[], Some(3));
        let tr = o.series("track").unwrap().rows.last().unwrap().clone();
        println!("GR32 FUKA import (synthetic SLy binary), chains following, coupled: GPU and resumed GPU equal the processor; tracked at t = 2: {tr:?}");
        assert!(o.attr("star").unwrap().contains("FUKA binary neutron star"));
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GR33's run file in `base`: a synthetic FUKA binary with a table, M1, the field set by `e_mag` and the
    /// bounded atmosphere, two levels with one chain box per star; the data files written there.
    fn frontier_run_file(base: &Path) -> String {
        use roemer_core::hydro::eos::tabulated::{model::IdealModel, synthetic};
        use roemer_core::hydro::fluid_tree::stars::MovingStar;
        use roemer_core::initial_data::fuka::{km_per_unit, RawFuka};
        use roemer_core::initial_data::lorene::write_points_in;
        use roemer_core::run::import_points::points_of;
        std::fs::create_dir_all(base).unwrap();
        let (values, table) = (base.join("bns.values"), base.join("synthetic_m1.h5"));
        let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 31, 21], 1e-3);
        t.set_composition(roemer_core::hydro::neutrinos::model_composition);
        t.write_stellarcollapse(&table, 0.0).unwrap();
        let text = format!(
            r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 41
levels = 2
[grid.chains]
first_level = 2
points = 21
[initial_data]
kind = "fuka"
file = "{}"
[[initial_data.star_centre]]
position = [-9.0, 0.0, 0.0]
[[initial_data.star_centre]]
position = [9.0, 0.0, 0.0]
[fluid.eos]
kind = "tabulated"
table = "{}"
cold_temperature_mev = 0.001
atm_temperature_mev = 0.01
[fluid.atmosphere]
rho_atm = 1e-10
profile = {{ r0 = 4.0, power = 6.0 }}
rho_floor = "table"
temperature_power = 1.5
[fluid.magnetic]
e_mag = 1e-6
[neutrinos]
scheme = "m1"
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "track"
every = 0.25
[[observe]]
kind = "magnetic"
every = 0.25
[[observe]]
kind = "neutrinos"
every = 0.25
radii = [12.0]
[[observe]]
kind = "constraints"
every = 0.5
r_out = 4.0
"#,
            values.display(),
            table.display()
        );
        let rf = roemer_core::run::runfile::parse(&text).unwrap();
        let eos = rf.initial_data.imported().unwrap().fuka.unwrap().eos.unwrap().build().unwrap();
        let pp = base.join("bns.points");
        write_points_in(&pp, &points_of(&rf).unwrap(), km_per_unit()).unwrap();
        let tov = || roemer_core::hydro::fluid3d::Tov::solve_eos(&eos, 0.0, 1.28e-3);
        let stars = [MovingStar { tov: tov(), position: [-9.0, 0.0, 0.0], velocity: [0.0, 0.3, 0.0] }, MovingStar { tov: tov(), position: [9.0, 0.0, 0.0], velocity: [0.0, -0.3, 0.0] }];
        RawFuka::synthetic_binary(&pp, &stars, &eos, "grhayl_eos_tabulated").unwrap().write(&values).unwrap();
        text
    }

    /// GR33: the frontier reproduction's combination (0.10; Wen et al. 2026's binary, reduced): FUKA's import with a
    /// table (a synthetic one with the neutrino rates' composition), the M1 transport, the magnetic field set by its
    /// energy (`e_mag`), and the paper's atmosphere: ρ_atm (r0/r)^6 bounded below by the table's lowest density
    /// (`rho_floor = "table"`, eq. 4) and T_atm falling off (`temperature_power`, eq. 6) to the table's lowest
    /// temperature, both reached inside the grid; one chain of boxes per star, coupled to Z4c, tracked. The GPU run,
    /// straight and stopped and resumed, writes series computationally equivalent to the processor's.
    #[test]
    fn gpu_frontier_combination_matches_cpu() {
        if !gpu_available() {
            println!("GR33 skipped: no GPU device");
            return;
        }
        let base = std::env::temp_dir().join(format!("nr_gpu_frontier_{}", std::process::id()));
        let text = frontier_run_file(&base);
        let o = compare_runs(&text, &base.join("run"), &["fluid", "track", "magnetic", "neutrinos", "constraints"], &[], Some(2));
        let (tr, mg, nu) = (o.series("track").unwrap().rows.last().unwrap().clone(), o.series("magnetic").unwrap().rows.clone(), o.series("neutrinos").unwrap().rows.last().unwrap().clone());
        println!(
            "GR33 FUKA binary with a table, M1, the field (e_mag) and the bounded atmosphere, chains following, coupled: GPU and resumed GPU equal the processor; tracked at t = 1: {tr:?}; E_mag {:.4e} -> {:.4e}; L through r = 12: {:.3e} {:.3e} {:.3e} erg/s",
            mg[0][1],
            mg.last().unwrap()[1],
            nu[1],
            nu[2],
            nu[3]
        );
        assert!(o.attr("star").unwrap().contains("FUKA binary neutron star"));
        assert!((mg[0][1] / 1e-6 - 1.0).abs() < 1e-6, "E_mag at the start {:e}", mg[0][1]);
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GR36 (roadmap 0.10): `[device] ram_expansion = true` from a run file: GR33's frontier combination (FUKA data
    /// with a table, M1, the field, chains following, coupled) on the GPU with every box on the card (the work arrays
    /// pooled) and every box in host memory (`memory_budget_gb`; stopped and resumed too), and a mixed plan when the
    /// layout has one: every series is computationally equivalent to the processor's, and the log names the plan.
    #[test]
    fn gpu_ram_expansion_run_file_matches_cpu() {
        use roemer_core::run::residency::{fluid_bytes, FluidPhysics};
        if !gpu_available() {
            println!("GR36 skipped: no GPU device");
            return;
        }
        let base = std::env::temp_dir().join(format!("nr_gpu_ram_expansion_{}", std::process::id()));
        let text = frontier_run_file(&base);
        let on_gpu = format!("{text}
[device]
kind = \"gpu\"
");
        assert!(on_gpu.contains("[device]\nkind = \"gpu\""), "{on_gpu}");
        let ph = FluidPhysics { cowling: false, reflux: true, mhd: true, table: true, leakage: false, m1: true, fourth: false };
        let (bytes, shared) = fluid_bytes(&vec![vec![(41, 0)], vec![(21, 0), (21, 0)]], &ph);
        // every box in host memory, and a mixed plan if this small layout has one (the chain boxes on the card)
        let least = roemer_core::run::residency::least_budget(&bytes, shared);
        let full = roemer_core::run::residency::plan(&bytes, shared, u64::MAX).device_bytes;
        let on = |b: u64| roemer_core::run::residency::plan(&bytes, shared, b).resident.iter().flatten().filter(|&&r| r).count();
        let mixed = (1..400u64).map(|k| full - (full - least) * k / 400).find(|&b| (1..3).contains(&on(b)));
        println!("GR36 budgets: every box on the card from {full} bytes, a mixed plan {mixed:?}, every box in host memory {least}");
        let cpu_rf = roemer_core::run::runfile::parse(&text).unwrap();
        let dc = base.join("cpu");
        run_with(&cpu_rf, "star", &dc, &[], &RunOptions::default(), |_| {}).unwrap();
        let c = RunOutput::read(&dc.join("star.h5")).unwrap();
        let series = ["fluid", "track", "magnetic", "neutrinos", "constraints"];
        for (k, budget) in [None, Some(least), mixed].into_iter().enumerate() {
            if k == 2 && budget.is_none() {
                break;
            }
            let keys = match budget {
                None => "ram_expansion = true".to_string(),
                Some(b) => format!("ram_expansion = true\nmemory_budget_gb = {:?}", b as f64 / 1e9),
            };
            let rf = roemer_core::run::runfile::parse(&on_gpu.replace("[device]\nkind = \"gpu\"", &format!("[device]\nkind = \"gpu\"\n{keys}"))).unwrap();
            assert!(rf.device.memory.ram_expansion);
            let opts = crate::gpu_options();
            let (dg, dr) = (base.join(format!("gpu{k}")), base.join(format!("resumed{k}")));
            let mut lines = Vec::new();
            run_with(&rf, "star", &dg, &[], &opts, |l| lines.push(l.to_string())).unwrap();
            let plan: Vec<&String> = lines.iter().filter(|l| l.contains("RAM expansion:")).collect();
            println!("GR36 budget {budget:?}: {plan:?}");
            assert!(plan.len() >= 2, "the log names the plan at the start and what was streamed at the end: {lines:?}");
            let mut dirs = vec![dg];
            if k == 1 {
                run_with(&rf, "star", &dr, &[], &opts.clone().stop_after_steps(Some(2)).checkpoint_minutes(1e9), |_| {}).unwrap();
                run_with(&rf, "star", &dr, &[], &opts, |_| {}).unwrap();
                dirs.push(dr);
            }
            for d in dirs {
                let g = RunOutput::read(&d.join("star.h5")).unwrap();
                for s in series {
                    assert_eq!(bits(&c.series(s).unwrap().rows), bits(&g.series(s).unwrap().rows), "{s}: {} differs from the processor", d.display());
                }
                assert_eq!(c.attr("result"), g.attr("result"));
            }
        }
        println!("GR36 the frontier combination with RAM expansion from a run file (every box on the card, every box in host memory and resumed{}): every series equals the processor's", if mixed.is_some() { ", a mixed plan" } else { "" });
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GR17: the benchmark's combination on a small layout (the binary neutron-star reproduction's run files, reduced): a synthetic binary in
    /// lorene-export's format, four levels with a common region of its own size (`common_points`) above one chain
    /// per star, WENO-Z, HLLC and the positivity limiter, the hydro-excision's threshold, and every observer of the
    /// benchmark (track, fluid, constraints on the common region, waves, horizon, tracers, the orbital plane): the
    /// GPU run, straight and stopped and resumed, writes output computationally equivalent to the processor's.
    #[test]
    fn gpu_benchmark_combination_matches_cpu() {
        use roemer_core::hydro::fluid_tree::stars::MovingStar;
        use roemer_core::initial_data::lorene::{write_points, RawValues};
        use roemer_core::run::import_points::points_of;
        if !gpu_available() {
            println!("GR17 skipped: no GPU device");
            return;
        }
        let base = std::env::temp_dir().join(format!("nr_gpu_benchmark_combination_{}", std::process::id()));
        std::fs::create_dir_all(&base).unwrap();
        let values = base.join("values.bin");
        let text = format!(
            r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 4.0
points = 37
levels = 4
[grid.chains]
first_level = 4
points = 37
common_points = 53
[initial_data]
kind = "lorene"
file = "{}"
[[initial_data.star_centre]]
position = [-9.0, 0.0, 0.0]
[[initial_data.star_centre]]
position = [9.0, 0.0, 0.0]
[gauge]
initial = "from_data"
eta = 2.0
[evolution]
t_end = 4.0
[evolution.damping]
kappa1 = 0.02
kappa2 = 0.0
[fluid]
reconstruction = "wenoz"
riemann = "hllc"
positivity = true
excision_lapse = 0.2
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.eos]
kind = "from_data"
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
radii = [30.0, 48.0]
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
        let rf = roemer_core::run::runfile::parse(&text).unwrap();
        let pp = base.join("points.bin");
        write_points(&pp, &points_of(&rf).unwrap()).unwrap();
        let tov = || roemer_core::hydro::fluid3d::Tov::solve(100.0, 2.0, 1.28e-3);
        let stars = [MovingStar { tov: tov(), position: [-9.0, 0.0, 0.0], velocity: [0.0, 0.3, 0.0] }, MovingStar { tov: tov(), position: [9.0, 0.0, 0.0], velocity: [0.0, -0.3, 0.0] }];
        RawValues::synthetic_binary(&pp, &stars).unwrap().write(&values).unwrap();
        let files = ["star_fields.xmf", "star_fields/000000.h5", "star_fields/000001.h5", "star_fields/000002.h5"];
        let o = compare_runs(&text, &base.join("run"), &["fluid", "track", "constraints", "waves", "horizon"], &files, Some(2));
        let fl = o.series("fluid").unwrap();
        println!("GR17 the benchmark's combination (common region, chains, WENO-Z/HLLC/limiter, every observer): GPU and resumed GPU equal the processor; rho_max {:.6e} -> {:.6e}", fl.rows[0][2], fl.rows.last().unwrap()[2]);
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GF34: GF10's star for its first coarse steps with the default prolongation: the ghost cells in which MC leaves no
    /// primitives fall back (solver::prolong_fallback; without that the first step stops on the processor). With a
    /// floor so low that the parent's value fails too, a faster star, a field that reaches the surface (the recovery
    /// with a field decides), WENO-Z with HLLC, the "atmosphere" treatment and a table (D Y_e falls back too): the GPU,
    /// straight, stopped and resumed, and with every box in host memory, is computationally equivalent to the processor's output.
    #[test]
    fn gpu_prolongation_fall_back_matches_cpu() {
        use roemer_core::hydro::eos::tabulated::{model::IdealModel, synthetic};
        use roemer_core::run::residency::{fluid_bytes, least_budget, FluidPhysics};
        if !gpu_available() {
            println!("GF34 skipped: no GPU device");
            return;
        }
        let base = std::env::temp_dir().join(format!("nr_gpu_fall_back_{}", std::process::id()));
        std::fs::create_dir_all(&base).unwrap();
        let table = base.join("synthetic.h5");
        synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 31, 21], 1e-3).write_stellarcollapse(&table, 0.0).unwrap();
        let star = |floor: &str, v: f64, eos: &str, rest: &str| {
            format!(
                r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.5
points = 25
levels = 3
[initial_data]
kind = "tov"
rho_c = 7.993e-3
radial_velocity = -{v:?}
{eos}
{rest}
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.25
r_out = 4.0
"#
            )
            .replace("[fluid.atmosphere]", &format!("[fluid.atmosphere]\nrho_atm = {floor}"))
        };
        let poly = "k = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0";
        let atmo = "[fluid.atmosphere]";
        let surface = "[fluid.magnetic]\nb_max = 1e-2\nn_s = 2\np_cut = 0.0\n[fluid.atmosphere]";
        let tabulated = format!("[fluid.eos]\nkind = \"tabulated\"\ntable = \"{}\"\ncold_temperature_mev = 0.001\natm_temperature_mev = 0.01\n[fluid.atmosphere]", table.display());
        let cases = [
            ("as GF10", star("1e-10", 0.15, poly, atmo)),
            ("floor 1e-12", star("1e-12", 0.15, poly, atmo)),
            ("v = 0.45", star("1e-10", 0.45, poly, atmo)),
            ("field at the surface", star("1e-10", 0.15, poly, surface)),
            ("WENO-Z, HLLC", star("1e-10", 0.15, poly, "[fluid]\nreconstruction = \"wenoz\"\nriemann = \"hllc\"\n[fluid.atmosphere]")),
            ("atmosphere", star("1e-10", 0.15, poly, "[fluid.atmosphere]\nfailed_recovery = \"atmosphere\"")),
            ("table", star("1e-10", 0.15, "", &tabulated)),
        ];
        let mut kept = false;
        for (k, (name, text)) in cases.iter().enumerate() {
            let dir = base.join(format!("{k}"));
            let o = compare_runs(text, &dir, &["fluid", "constraints"], &[], Some(1));
            // every box in host memory
            let ph = FluidPhysics { cowling: false, reflux: true, mhd: text.contains("[fluid.magnetic]"), table: text.contains("tabulated"), leakage: false, m1: false, fourth: text.contains("fourth_order") };
            let (bytes, shared) = fluid_bytes(&vec![vec![(25, 0)]; 3], &ph);
            let gb = least_budget(&bytes, shared) as f64 / 1e9;
            let on_gpu = format!("{text}
[device]
kind = \"gpu\"
");
            let rf = roemer_core::run::runfile::parse(&on_gpu.replace("[device]\nkind = \"gpu\"", &format!("[device]\nkind = \"gpu\"\nram_expansion = true\nmemory_budget_gb = {gb:?}"))).unwrap();
            assert!(rf.device.memory.ram_expansion);
            let mut log = Vec::new();
            run_with(&rf, "star", &dir.join("host"), &[], &crate::gpu_options(), |l| log.push(l.to_string())).unwrap();
            assert!(log.iter().any(|l| l.contains("RAM expansion:")), "{name}: nothing was streamed");
            let told = std::fs::read_to_string(dir.join("cpu/fall_back.txt")).unwrap();
            assert_eq!(told, fall_back_lines(&log).join("\n"), "{name}: the fall-backs with RAM expansion differ from the processor's");
            assert!(told.contains("ghost cells fell back to a lower order"), "{name}: {told}");
            kept |= !told.contains(" 0 to the parent's value");
            let h = RunOutput::read(&dir.join("host/star.h5")).unwrap();
            for s in ["fluid", "constraints"] {
                assert_eq!(bits(&o.series(s).unwrap().rows), bits(&h.series(s).unwrap().rows), "{name}: {s} with RAM expansion differs from the processor");
            }
            let rows = &o.series("fluid").unwrap().rows;
            println!("GF34 a moving star across a box edge, default prolongation, {name}: GPU, resumed and with RAM expansion, equal to the processor over {} rows; rho_max {:.6e} -> {:.6e}", rows.len(), rows[0][2], rows.last().unwrap()[2]);
        }
        assert!(kept, "no case keeps a parent's value");
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GF10: a refined collapse to a black hole on the GPU (the processor's test 6, to t = 30: the horizon forms at
    /// t = 26, then the hydro-excision acts inside it): the fluid and horizon series and the excision note are computationally
    /// equivalent to the processor's. Several minutes for the processor's run.
    #[test]
    #[ignore = "several minutes (the processor's run); run with --include-ignored"]
    fn gpu_refined_collapse_matches_cpu() {
        if !gpu_available() {
            println!("GF10 skipped: no GPU device");
            return;
        }
        let text = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.5
points = 25
levels = 3
[initial_data]
kind = "tov"
k = 100.0
rho_c = 7.993e-3
radial_velocity = -0.15
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[gauge]
eta = 2.0
[evolution]
t_end = 30.0
[evolution.damping]
kappa1 = 0.02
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
/// limiter. After every coarse step every value of every box is computationally equivalent to the processor's.
#[test]
fn gpu_refined_schemes_match_cpu() {
    if !gpu_available() {
        println!("GF12 skipped: no GPU device");
        return;
    }
    use crate::fluid::scheme_tests::{every_scheme, label};
    use roemer_core::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(25, 0.25, o)]];
    for scheme in every_scheme() {
        let coupled = scheme.riemann == Riemann::Hllc && scheme.positivity;
        for cowling in if coupled { vec![true, false] } else { vec![true] } {
            let make = || FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_scheme(scheme), |x| tov.at(x).1, Z4cParams::default(), 0.1, cowling).unwrap();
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
    let make = || FluidTree::new(tree(&boxes, |x| star.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_scheme(scheme), |x| star.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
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

/// GF16: a failed recovery in a covered cell on the GPU (the processor's test 7): the unstable star on two levels
/// coupled to Z4c with WENO-Z, HLLC and the limiter, a parent cell under the child's active cells made NaN. The
/// GPU resets it to the atmosphere as the processor does, counts the same resets, and every value of every box
/// equals the processor's after every step; a NaN in an uncovered cell stops both.
#[test]
fn gpu_covered_cell_reset_matches_cpu() {
    if !gpu_available() {
        println!("GF16 skipped: no GPU device");
        return;
    }
    use roemer_core::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    let scheme = FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true };
    let tov = Tov::solve(100.0, 2.0, 7.993e-3);
    let o = [0.0; 3];
    let boxes = vec![vec![(41, 0.5, o)], vec![(65, 0.25, o)]];
    let make = |cell: [usize; 3]| {
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_scheme(scheme), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
        let p = f.fluids[0][0].idx(cell[0], cell[1], cell[2]);
        f.fluids[0][0].u[p] = [f64::NAN; 5];
        f
    };
    let (mut cpu, mut mirror) = (make([20, 19, 21]), make([20, 19, 21]));
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let mut total = 0;
    for step in 0..3 {
        cpu.step(0.125).unwrap();
        gpu.step(0.125).unwrap();
        assert_eq!(cpu.covered_resets(), gpu.covered_resets(), "step {step}: the counts of covered resets differ");
        total = assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
    }
    assert!(cpu.covered_resets() > 0);
    println!("GF16 covered cell made NaN, 2 levels coupled: {} covered resets on both, 0 of {total} values differ over 3 coarse steps", cpu.covered_resets());
    let (mut cpu, mirror) = (make([3, 20, 20]), make([3, 20, 20]));
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let (a, b) = (cpu.step(0.125), gpu.step(0.125));
    assert!(a.is_err() && b.is_err(), "an uncovered NaN stops both: {a:?}, {b:?}");
}

/// GF17: a failed recovery in the strong field near a horizon on the GPU (the processor's
/// `a_failed_recovery_in_the_strong_field_is_reset_not_fatal`): the unstable star on two levels coupled to Z4c, the
/// excision on, an uncovered parent cell made unrecoverable (|S| far above τ + D). Within 1.2 times the excision
/// radius, and where √γ exceeds the threshold (lowered below 1 here), the GPU resets it as the processor does, counts
/// the same resets, and every value of every box equals the processor's after every step; beyond 1.2 R with the
/// default threshold it stops both.
#[test]
fn gpu_strong_field_reset_matches_cpu() {
    if !gpu_available() {
        println!("GF17 skipped: no GPU device");
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 7.993e-3);
    let o = [0.0; 3];
    let boxes = vec![vec![(41, 0.5, o)], vec![(65, 0.25, o)]];
    // cell (3, 20, 20) of level 0 at (−8.25, 0.25, 0.25), uncovered; the excision centre 1.25 from it
    let centre = [-9.5, 0.25, 0.25];
    let make = |radius: f64, strong: Option<f64>| {
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
        f.set_excision(0.2, radius, centre);
        if let Some(s) = strong {
            for b in f.fluids.iter_mut().flatten() {
                b.strong_sqrt_gamma = s;
            }
        }
        let p = f.fluids[0][0].idx(3, 20, 20);
        f.fluids[0][0].u[p] = [1e-3, 10.0, 0.0, 0.0, 1e-3];
        f
    };
    for (label, radius, strong) in [("within 1.2 R", 1.1, None), ("√γ above the threshold", 0.0, Some(0.5))] {
        let (mut cpu, mut mirror) = (make(radius, strong), make(radius, strong));
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..3 {
            cpu.step(0.125).unwrap();
            gpu.step(0.125).unwrap();
            assert_eq!(cpu.strong_field_resets(), gpu.strong_field_resets(), "{label}, step {step}: the counts of resets differ");
            total = assert_equal(&format!("{label}, step {step}"), &cpu, &gpu, &mut mirror);
        }
        assert!(cpu.strong_field_resets() > 0);
        println!("GF17 {label}: {} strong-field resets on both, 0 of {total} values differ over 3 coarse steps", cpu.strong_field_resets());
    }
    let (mut cpu, mirror) = (make(1.0, None), make(1.0, None));
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let (a, b) = (cpu.step(0.125), gpu.step(0.125));
    assert!(a.is_err() && b.is_err(), "beyond 1.2 R it stops both: {a:?}, {b:?}");
}

/// GF18: the treatment of a young black hole's neighbourhood and the failure ring on the GPU (roadmap 0.9): the unstable
/// unstable star of the unstable-star reproduction on three levels coupled to Z4c with the benchmark's gauge and dissipation, a cell of the finest
/// box given W = 10 toward the centre, so that it is faster than light in the metric averaged to the face with its
/// inner neighbour (the face's flux zero, `Valencia::face_flux` / `fl_face_flux`); the ring on. After every coarse
/// step every value is computationally equivalent to the processor's, and so are the ring's states (the finest box after each of
/// its last three fine steps, with their times) downloaded.
#[test]
fn gpu_superluminal_faces_and_failure_ring_match_cpu() {
    if !gpu_available() {
        println!("GF18 skipped: no GPU device");
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 7.993e-3);
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(25, 0.25, o)]];
    let make = || {
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default().with_shift(roemer_core::spacetime::z4c::Shift::gamma_driver(0.25)), 0.5, false).unwrap();
        f.ring = Some(roemer_core::hydro::failure::FailureRing::new(3));
        // cell (6, 12, 12) of the finest box at (−1.375, 0.125, 0.125), moving in +x with W = 10: ρ = 1e-4, p = 1e-6
        let b = &mut f.fluids[2][0];
        let (p, inner) = (b.idx(6, 12, 12), b.idx(7, 12, 12));
        let sg = b.sqrt_gamma(p);
        let gxx = sg.powf(2.0 / 3.0); // isotropic at t = 0: γ_ij = ψ⁴ δ_ij
        let (w, rho, pr) = (10.0f64, 1e-4, 1e-6);
        let vx = (1.0 - 1.0 / (w * w)).sqrt() / gxx.sqrt();
        let rhw2 = rho * (1.0 + 2.0 * pr / rho) * w * w;
        b.u[p] = [sg * rho * w, sg * rhw2 * gxx * vx, 0.0, 0.0, sg * (rhw2 - pr - rho * w)];
        let g_face = 0.5 * (gxx + b.sqrt_gamma(inner).powf(2.0 / 3.0));
        assert!(g_face * vx * vx > 1.0, "the face is not superluminal: v² = {}", g_face * vx * vx);
        f
    };
    let (mut cpu, mut mirror) = (make(), make());
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let mut total = 0;
    for step in 0..3 {
        cpu.step(0.25).unwrap();
        gpu.step(0.25).unwrap();
        total = assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
    }
    assert!(cpu.fluids.iter().flatten().all(|f| f.u.iter().flatten().all(|v| v.is_finite())));
    let a: Vec<_> = cpu.ring.as_ref().unwrap().entries.iter().cloned().collect();
    let b = gpu.failure_ring().unwrap();
    assert_eq!(a.len(), 3);
    assert_eq!(a.iter().map(|e| e.t).collect::<Vec<_>>(), b.iter().map(|e| e.t).collect::<Vec<_>>());
    for (x, y) in a.iter().zip(&b) {
        assert_eq!((x.level, x.index, x.origin, x.n, x.nc), (y.level, y.index, y.origin, y.n, y.nc));
        assert!(x.z.iter().zip(&y.z).all(|(p, q)| p.to_bits() == q.to_bits()), "ring spacetime at t = {}", x.t);
        assert!(x.u.iter().flatten().zip(y.u.iter().flatten()).all(|(p, q)| p.to_bits() == q.to_bits()), "ring fluid at t = {}", x.t);
    }
    println!("GF18 superluminal face and failure ring: 0 of {total} values differ over 3 coarse steps; ring times {:?} equal", a.iter().map(|e| e.t).collect::<Vec<_>>());
}

/// GF22: the rest-mass budget on the GPU (release 0.9.1, `roemer_core::hydro::fluid_budget`): the processor's
/// `the_rest_mass_budget_closes` scenario (every path forced: τ < 0, failures below `reset_below` and `cold_below`,
/// the cold recovery where α < 0.2, the cap on |S|, the excision, strong-field and covered resets, a zeroed face flux,
/// inflow through the outer boundary, the finest box moved after the second step), coupled and Cowling: after every
/// coarse step every value is computationally equivalent to the processor's, and so is the budget (every count and every sum).
/// Also with `failed_recovery = "keep_density"` (0.9.3: D kept, S and τ recomputed; its rest mass 0).
#[test]
fn gpu_rest_mass_budget_matches_cpu() {
    if !gpu_available() {
        println!("GF22 skipped: no GPU device");
        return;
    }
    use roemer_core::hydro::fluid3d::FailedRecovery;
    use roemer_core::hydro::fluid_budget::scenario;
    for (cowling, failed) in [(true, FailedRecovery::Atmosphere), (false, FailedRecovery::Atmosphere), (true, FailedRecovery::KeepDensity), (false, FailedRecovery::KeepDensity)] {
        let make = || {
            let mut f = scenario::tree_with(cowling, failed);
            scenario::force(&mut f);
            f
        };
        let (mut cpu, mut mirror) = (make(), make());
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..scenario::steps(cowling) {
            cpu.step(0.25).unwrap();
            gpu.step(0.25).unwrap();
            if step == 1 {
                let target = FollowTarget::Point([0.5, 0.0, 0.0]);
                assert!(cpu.follow_to(2, target).unwrap());
                assert!(RefinedFluidStepper::follow(&mut gpu, &mut mirror, 2, target).unwrap());
            }
            total = assert_equal(&format!("cowling {cowling}, step {step}"), &cpu, &gpu, &mut mirror);
            assert_eq!(gpu.budget().to_text(), cpu.budget.to_text(), "cowling {cowling}, step {step}: the budgets differ");
        }
        assert!(cpu.budget.cells.iter().all(|c| *c > 0) && cpu.budget.zero_fluxes > 0);
        if failed == FailedRecovery::KeepDensity {
            assert_eq!(cpu.budget.mass[roemer_core::hydro::fluid_budget::Path::ResetBelow as usize], 0.0);
        }
        println!("GF22 rest-mass budget ({failed:?}, cowling {cowling}): 0 of {total} values differ over {} coarse steps, the budgets equal: {}", scenario::steps(cowling), cpu.budget.summary());
    }
}

/// The cells that fall back in the prolongation are counted through a move of the boxes too (the cells a box gains are filled on the
/// processor, those of the steps on the GPU): GF34's star with every cell moving, on its fixed spacetime, the boxes moved after the first step.
#[test]
fn gpu_counts_the_fall_back_through_a_move_of_the_boxes() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let make = || {
        let tov = Tov::solve(100.0, 2.0, 7.993e-3);
        let grid = |h: f64| vec![(Z4cGrid::new(25, h, Z4cBoundary::Sommerfeld), [0.0; 3])];
        let mut t = RefinedTree::new(vec![grid(0.5), grid(0.25), grid(0.125)]).unwrap();
        t.fill_from_adm(|x| tov.at(x).0);
        let prim = |x: [f64; 3]| -> Prim5 {
            let mut q = tov.at(x).1;
            if q[0] > 1e-8 {
                q[1] = -0.3;
            }
            q
        };
        FluidTree::new(t, FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_prolongation(Prolongation::Mc), prim, Z4cParams::default(), 0.5, true).unwrap()
    };
    let (mut cpu, mut mirror) = (make(), make());
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let counts = |b: &roemer_core::hydro::fluid_budget::FluidBudget| (b.fell_back, b.parents_value);
    let mut seen = vec![(0, 0)];
    let target = FollowTarget::Point([-1.0, 0.0, 0.0]);
    for step in 0..2 {
        cpu.step(0.125).unwrap();
        gpu.step(0.125).unwrap();
        seen.push(counts(&cpu.budget));
        assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
        assert_eq!(gpu.budget().to_text(), cpu.budget.to_text(), "step {step}");
        if step == 0 {
            assert!(cpu.follow_to(1, target).unwrap());
            assert!(RefinedFluidStepper::follow(&mut gpu, &mut mirror, 1, target).unwrap());
            seen.push(counts(&cpu.budget));
            assert_eq!(gpu.budget().to_text(), cpu.budget.to_text(), "the move");
        }
    }
    println!("fell back, and with the parent's value: at the start, after a step, the move, a step: {seen:?}");
    assert!(seen.windows(2).all(|w| w[1].0 > w[0].0), "{seen:?}");
}

/// GF24: `failed_recovery = "keep_density"` (0.9.3) on one level (the vertex-centred fluid coupled to Z4c, a star
/// with the benchmark's fallbacks): points with |S| ten times τ + D at D = 5·10⁻⁷ near the star's surface fail to
/// recover; their D is kept and S and τ recomputed (the GPU's `fluid_update_prim`). After every step every value
/// is computationally equivalent to the processor's, and the treatment acted (the default's run differs).
#[test]
fn gpu_keep_density_matches_cpu_on_one_level() {
    use roemer_core::hydro::fluid3d::{Atmosphere, FailedRecovery, FluidZ4c};
    if !gpu_available() {
        println!("GF24 skipped: no GPU device");
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let (n, h) = (33, 1.0);
    let one = |failed: FailedRecovery| {
        let atm = Atmosphere { reset_below: Some(1e-6), cold_below: Some(1e-4), failed_recovery: failed, ..Atmosphere::default() };
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|x| tov.at(x).0);
        let mut f = roemer_core::hydro::fluid3d::Fluid3d::new(&g, FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_atmosphere(atm), |x| tov.at(x).1);
        // unrecoverable points (|S| ten times τ + D) at D = 5e-7, just outside the star (radius about 8: 10 points
        // from the centre)
        for (ix, iy, iz) in [(26usize, 16usize, 16usize), (16, 6, 16), (23, 23, 16)] {
            let p = (ix * n + iy) * n + iz;
            let d = 5e-7;
            // √γ from the atmosphere at rest there (D = √γ ρ)
            let sg = f.u[p][0] / f.q[p][0];
            assert!(f.q[p][1..4].iter().all(|v| *v == 0.0) && sg > 1.0);
            f.u[p] = [d, 10.0 * d * 2.0, 0.0, 0.0, d].map(|v| v * sg);
        }
        FluidZ4c { grid: g, fluid: f, params: Z4cParams::default(), eps_ko: 0.1 }
    };
    let (mut fz, mut fz0) = (one(FailedRecovery::KeepDensity), one(FailedRecovery::Atmosphere));
    let mut gz = crate::fluid::GpuFluidZ4c::new(&fz).unwrap();
    let bits = |a: &[[f64; 5]], b: &[[f64; 5]]| a.iter().flatten().zip(b.iter().flatten()).filter(|(x, y)| x.to_bits() != y.to_bits()).count();
    for step in 0..3 {
        fz.step(0.25 * h).unwrap();
        fz0.step(0.25 * h).unwrap();
        gz.step(0.25 * h).unwrap();
        let (u, q) = gz.download_fluid().unwrap();
        let z = gz.download_z4c().unwrap();
        let dz = fz.grid.raw().iter().zip(&z).filter(|(a, b)| a.to_bits() != b.to_bits()).count();
        assert_eq!((bits(&fz.fluid.u, &u), bits(&fz.fluid.q, &q), dz), (0, 0, 0), "step {step}");
    }
    let acted = bits(&fz.fluid.u, &fz0.fluid.u);
    let (m, m0) = (fz.fluid.rest_mass(), fz0.fluid.rest_mass());
    println!("GF24 keep_density on one level (33 points, h = 1), coupled: 0 values differ over 3 steps; it changes {acted} values; rest mass {m:.9e} against {m0:.9e} with the atmosphere");
    assert!(acted > 0 && m > m0, "keep_density did not act");
}

/// GF25: `failed_recovery = "keep_density"` with a tabulated EOS (0.10; the processor's
/// `keep_density_with_a_table_keeps_the_rest_mass_and_d_ye`): a table star on two levels with three cells of |S| ten
/// times τ + D below `reset_below` (Y_e 0.35) in the atmosphere, coupled and Cowling: after every coarse step every
/// value (D Y_e, Y_e and T included) and the budget are computationally equivalent to the processor's, `reset_below` removing no rest
/// mass. (With the table's recovery these cells are capped and meet the floor rather than fail; the correction's
/// arithmetic itself is checked for computational equivalence by GF13/GF16's values, `eos_cold_recovery_enthalpy`.)
#[test]
fn gpu_keep_density_with_a_table_matches_cpu() {
    if !gpu_available() {
        println!("GF25 skipped: no GPU device");
        return;
    }
    use roemer_core::hydro::fluid3d::FailedRecovery;
    use roemer_core::hydro::fluid_budget::{scenario, Path};
    for cowling in [true, false] {
        let make = || {
            let mut f = scenario::table_tree(cowling, FailedRecovery::KeepDensity);
            let cells = scenario::force_table(&mut f);
            (f, cells)
        };
        let ((mut cpu, cells), (mut mirror, _)) = (make(), make());
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..3 {
            cpu.step(0.25).unwrap();
            gpu.step(0.25).unwrap();
            total = assert_equal(&format!("cowling {cowling}, step {step}"), &cpu, &gpu, &mut mirror);
            assert_eq!(gpu.budget().to_text(), cpu.budget.to_text(), "cowling {cowling}, step {step}: the budgets differ");
        }
        let b = &cpu.budget;
        // (the table's recovery does not fail for these cells: capped, they meet the floor; see the processor's test)
        assert!(b.cells[Path::MomentumCap as usize] >= cells.len() as u64 && b.mass[Path::ResetBelow as usize] == 0.0, "{}", b.summary());
        println!("GF25 keep_density with a table (cowling {cowling}): 0 of {total} values differ over 3 coarse steps, the budgets equal: {}", b.summary());
    }
}

/// GF23: a copy of the failure ring that the card cannot make switches the ring off with a note instead of ending the
/// run (review 1.1): the step goes on, the ring is empty and stays off, and the note is given once.
#[test]
fn gpu_failure_ring_switches_off_when_a_copy_fails() {
    if !gpu_available() {
        println!("GF23 skipped: no GPU device");
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)]];
    let f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
    let mut gpu = GpuFluidTree::new(&f).unwrap();
    gpu.set_failure_ring(3);
    gpu.step(0.25).unwrap();
    assert_eq!(gpu.failure_ring().unwrap().len(), 2);
    gpu.fail_ring_copies = true;
    gpu.step(0.25).unwrap();
    assert!(gpu.failure_ring().unwrap().is_empty());
    let note = RefinedFluidStepper::take_note(&mut gpu).expect("a note");
    println!("GF23: {note}");
    assert!(note.contains("switched off"));
    gpu.fail_ring_copies = false;
    gpu.step(0.25).unwrap();
    assert!(gpu.failure_ring().unwrap().is_empty() && RefinedFluidStepper::take_note(&mut gpu).is_none());
}

/// GF17 (roadmap 0.10): a TOV star from a tabulated EOS (the synthetic table of GF16: cold polytrope K = 100, Γ = 2
/// with an ideal-gas thermal part, its β-equilibrium Y_e(ρ), the cold slice at 10⁻³ MeV) on two levels (h = 0.7,
/// 0.35), coupled to Z4c and Cowling: after every coarse step every value of every box, D Y_e, Y_e and T included,
/// is computationally equivalent to the processor's.
#[test]
fn gpu_refined_table_star_matches_cpu() {
    if !gpu_available() {
        println!("GF17 skipped: no GPU device");
        return;
    }
    let eos = crate::eos::tests::table_eos();
    let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 0.7, o)], vec![(25, 0.35, o)]];
    for cowling in [false, true] {
        let make = || FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(eos, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, cowling).unwrap();
        let (mut cpu, mut mirror) = (make(), make());
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..3 {
            cpu.step(0.175).unwrap();
            gpu.step(0.175).unwrap();
            total = assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
        }
        println!(
            "GF17 table star on 2 levels, {}, 3 coarse steps: 0 of {total} values differ (D Ye, Ye and T included); rho_c {:.6e}, integral of D Ye {:.6e}",
            if cowling { "Cowling" } else { "coupled to Z4c" },
            cpu.density_at([0.0; 3]),
            cpu.total_ye()
        );
    }
}

/// GF17 and GF21 with bound matter ([`crate::eos::tests::bound_eos`]: τ < 0 in the star's cold layers), without and with a magnetic field:
/// every value is computationally equivalent to the processor's, and no cell is reset for its energy.
#[test]
fn gpu_star_of_bound_matter_matches_cpu() {
    if !gpu_available() {
        println!("star of bound matter skipped: no GPU device");
        return;
    }
    let eos = crate::eos::tests::bound_eos();
    let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
    let (o, pc) = ([0.0; 3], tov.at([0.0; 3]).1[4]);
    let boxes = vec![vec![(25, 0.7, o)], vec![(25, 0.35, o)]];
    for field in [false, true] {
        let make = || {
            let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(eos, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
            if field {
                f.enable_mhd(roemer_core::hydro::mhd::MhdParams::new(1.5 / 0.175), star_field(pc, 4.0)).unwrap();
            }
            f
        };
        let (mut cpu, mut mirror) = (make(), make());
        let negative = cpu.fluids.iter().flatten().flat_map(|f| f.u.iter().zip(&f.q)).filter(|(u, q)| u[4] < 0.0 && q[0] > 1e-8).count();
        let m0 = cpu.rest_mass();
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..2 {
            cpu.step(0.175).unwrap();
            gpu.step(0.175).unwrap();
            total = match field {
                true => assert_equal_mhd(&format!("bound matter with a field, step {step}"), &cpu, &gpu, &mut mirror),
                false => assert_equal(&format!("bound matter, step {step}"), &cpu, &gpu, &mut mirror),
            };
        }
        let change = mirror.rest_mass() / m0 - 1.0;
        println!("star of bound matter, field {field}: {negative} cells with tau < 0; 0 of {total} values differ; rest mass change {change:.1e}");
        assert!(negative > 500 && change.abs() < 1e-4, "{negative}, {change:e}");
    }
}

/// GR23 (roadmap 0.10): Y_e advected across the edge of a refined box (flat space, the synthetic ideal-gas table of
/// `roemer_core::hydro::eos::tabulated::ideal_gas`, a blob with Y_e up to 0.45 in a background of 0.1, WENO-Z and
/// HLLC on one pass, MC and HLLE on the other), with refluxing: every value, D Y_e, Y_e and T included, equals the
/// processor's after every step, and so does ∫ D Y_e, which stays what it was to round-off.
#[test]
fn gpu_ye_refluxing_matches_cpu() {
    use roemer_core::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
    if !gpu_available() {
        println!("GR23 skipped: no GPU device");
        return;
    }
    // (the second with the MC prolongation: D Y_e's ghost cells through fc_ghosts' mode 1)
    for (scheme, how) in [(FluidScheme::default(), Prolongation::Minmod), (FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true }, Prolongation::Mc)] {
        let make = || ye_blob(scheme, how);
        let (mut cpu, mut mirror) = (make(), make());
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let y0 = cpu.total_ye();
        for step in 0..12 {
            cpu.step(0.025).unwrap();
            gpu.step(0.025).unwrap();
            assert_equal(&format!("{scheme:?}, step {step}"), &cpu, &gpu, &mut mirror);
            assert_eq!(cpu.total_ye().to_bits(), mirror.total_ye().to_bits(), "step {step}: integral of D Ye differs");
        }
        let drift = ((mirror.total_ye() - y0) / y0).abs();
        println!("GR23 Ye blob across a box edge ({} / {}): 12 steps, every value equal; relative change of the integral of D Ye {drift:.2e}", scheme.reconstruction.name(), scheme.riemann.name());
        assert!(mirror.fluids[1][0].ye.iter().any(|y| *y > 0.3), "the blob's Ye has entered the box");
        assert!(drift < 1e-13, "{drift:e}");
    }
}

/// Its start.
pub(crate) fn ye_blob(scheme: roemer_core::hydro::fluid_scheme::FluidScheme, how: Prolongation) -> FluidTree {
    let t: &'static roemer_core::hydro::eos::tabulated::Table = Box::leak(Box::new(roemer_core::hydro::eos::tabulated::ideal_gas(5.0 / 3.0, 1e-2, [61, 41, 13])));
    let eos = roemer_core::hydro::eos::Eos::Tabulated(roemer_core::hydro::eos::Tabulated::new(t, 1e-3, -1.0));
    let b = blob([-0.4, 0.0, 0.0], [0.4, 0.05, 0.0]);
    let prim = move |x: [f64; 3]| {
        let q = b(x);
        [1e-3 * q[0], q[1], q[2], q[3], 1e-4]
    };
    let ye = |x: [f64; 3]| {
        let r: f64 = (0..3).map(|a| (x[a] - [-0.4, 0.0, 0.0][a]).powi(2)).sum::<f64>().sqrt();
        0.1 + if r < 0.3 { 0.35 * (std::f64::consts::FRAC_PI_2 * r / 0.3).cos().powi(2) } else { 0.0 }
    };
    let n = if scheme.ghost() > 2 { 21 } else { 17 };
    let boxes = vec![vec![(33, 0.1, [0.0; 3])], vec![(n, 0.05, [0.2, 0.0, 0.0])]];
    let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(eos, 1e-10).with_scheme(scheme).with_prolongation(how), &prim, Z4cParams::default(), 0.1, true).unwrap();
    f.set_ye(ye).unwrap();
    f
}

/// A hot star with neutrino leakage (roadmap 0.10): a TOV star of the leakage tests' synthetic table (the ideal
/// model with the closed-form composition, `roemer_core::hydro::neutrinos::model_composition`) heated by raising
/// its pressure 10 % (T from the pressure), Y_e in the composition's β-equilibrium at each cell's ρ and T, the
/// optical depths swept to convergence; `boxes`
/// as in the other tests.
pub(crate) fn hot_leaking_star(boxes: &[Vec<(usize, f64, [f64; 3])>], cowling: bool, leakage: roemer_core::hydro::neutrinos::Leakage) -> FluidTree {
    let eos = crate::leakage::tests::leak_eos();
    let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
    // (Cowling with the MC prolongation: the optical depths' ghost cells through fc_ghosts' mode 1)
    let how = if cowling { Prolongation::Mc } else { Prolongation::Minmod };
    let mut f = FluidTree::new(
        tree(boxes, |x| tov.at(x).0),
        FluidOptions::new(eos, 1e-10).with_prolongation(how),
        |x| {
            let mut q = tov.at(x).1;
            q[4] *= 1.1;
            q
        },
        Z4cParams::default(),
        0.1,
        cowling,
    )
    .unwrap();
    // Y_e in β-equilibrium of the composition at each cell's density and temperature
    f.set_ye_with(|_, rho, lt| roemer_core::hydro::neutrinos::model_beta_ye(rho, lt.exp())).unwrap();
    f.enable_leakage(leakage).unwrap();
    f
}

/// GF23 (roadmap 0.10): neutrino leakage on one level: the hot star of `hot_leaking_star` on one box (h = 0.7),
/// coupled to Z4c and Cowling, two sweeps per step: after every step every value (spacetime, fluid, D Y_e, Y_e, T and
/// the six optical depths of every cell) is computationally equivalent to the processor's; and the luminosities computed from the
/// downloaded state equal the processor's.
#[test]
fn gpu_leakage_one_level_matches_cpu() {
    if !gpu_available() {
        println!("GF23 skipped: no GPU device");
        return;
    }
    let lk = roemer_core::hydro::neutrinos::Leakage { sweeps: 2, ..Default::default() };
    let boxes = vec![vec![(25, 0.7, [0.0; 3])]];
    for cowling in [false, true] {
        let (mut cpu, mut mirror) = (hot_leaking_star(&boxes, cowling, lk), hot_leaking_star(&boxes, cowling, lk));
        let ye0 = cpu.total_ye();
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..3 {
            cpu.step(0.175).unwrap();
            gpu.step(0.175).unwrap();
            total = assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
        }
        let (a, b) = (cpu.luminosities(false), mirror.luminosities(true));
        assert!(a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()), "luminosities {a:?} vs {b:?}");
        println!(
            "GF23 hot star with leakage, one level, {}, 3 steps: 0 of {total} values differ (optical depths included); L_nue, L_anue, L_nux = {:.4e}, {:.4e}, {:.4e} erg/s; integral of D Ye {:.6e} -> {:.6e}",
            if cowling { "Cowling" } else { "coupled to Z4c" },
            a[0],
            a[1],
            a[2],
            ye0,
            cpu.total_ye()
        );
        assert!(a[0] > 0.0 && a[1] > 0.0 && a[2] > 0.0);
    }
}

/// GR26 (roadmap 0.10): neutrino leakage on refined levels: the hot star of `hot_leaking_star` on two levels (h =
/// 0.7, 0.35; the fine box's ghost cells take the parent's optical depths, the parent cells under it the mean of
/// their children), coupled to Z4c and Cowling: every value, the optical depths included, equals the processor's
/// after every coarse step; with all processes off (zero rates) the run is computationally equivalent to the one without neutrinos.
#[test]
fn gpu_leakage_refined_matches_cpu() {
    if !gpu_available() {
        println!("GR26 skipped: no GPU device");
        return;
    }
    let lk = roemer_core::hydro::neutrinos::Leakage::default();
    let boxes = vec![vec![(25, 0.7, [0.0; 3])], vec![(25, 0.35, [0.0; 3])]];
    for cowling in [false, true] {
        let (mut cpu, mut mirror) = (hot_leaking_star(&boxes, cowling, lk), hot_leaking_star(&boxes, cowling, lk));
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..3 {
            cpu.step(0.175).unwrap();
            gpu.step(0.175).unwrap();
            total = assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
        }
        let l = cpu.luminosities(false);
        println!(
            "GR26 hot star with leakage on 2 levels, {}, 3 coarse steps: 0 of {total} values differ (optical depths included); L_nue, L_anue, L_nux = {:.4e}, {:.4e}, {:.4e} erg/s",
            if cowling { "Cowling" } else { "coupled to Z4c" },
            l[0],
            l[1],
            l[2]
        );
    }
    // zero rates: the GPU run with leakage switched on but every process off equals the GPU run without neutrinos
    let off = roemer_core::hydro::neutrinos::Leakage { beta: false, pair: false, plasmon: false, bremsstrahlung: false, ..Default::default() };
    let with = hot_leaking_star(&boxes, false, off);
    let mut without = hot_leaking_star(&boxes, false, off);
    without.leakage = None;
    for f in without.fluids.iter_mut().flatten() {
        f.tau.clear();
    }
    let (mut g1, mut g2) = (GpuFluidTree::new(&with).unwrap(), GpuFluidTree::new(&without).unwrap());
    let (mut m1, mut m2) = (hot_leaking_star(&boxes, false, off), hot_leaking_star(&boxes, false, off));
    for _ in 0..3 {
        g1.step(0.175).unwrap();
        g2.step(0.175).unwrap();
    }
    g1.download_into(&mut m1).unwrap();
    m2.leakage = None;
    for f in m2.fluids.iter_mut().flatten() {
        f.tau.clear();
    }
    g2.download_into(&mut m2).unwrap();
    for f in m1.fluids.iter_mut().flatten() {
        f.tau.clear();
    }
    let (diff, total, _) = differing(&m1, &m2);
    println!("GR26 zero rates on the GPU: {diff} of {total} values differ from the run without neutrinos");
    assert_eq!(diff, 0);
}

/// The hot star of `hot_leaking_star` with the M1 transport instead of leakage (radiation `initial`).
pub(crate) fn hot_m1_star(boxes: &[Vec<(usize, f64, [f64; 3])>], cowling: bool, m1: roemer_core::hydro::m1::M1) -> FluidTree {
    let eos = crate::leakage::tests::leak_eos();
    let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
    // (Cowling with the MC prolongation: the radiation's ghost cells through fc_ghosts' mode 1)
    let how = if cowling { Prolongation::Mc } else { Prolongation::Minmod };
    let mut f = FluidTree::new(
        tree(boxes, |x| tov.at(x).0),
        FluidOptions::new(eos, 1e-10).with_prolongation(how),
        |x| {
            let mut q = tov.at(x).1;
            q[4] *= 1.1;
            q
        },
        Z4cParams::default(),
        0.1,
        cowling,
    )
    .unwrap();
    f.set_ye_with(|_, rho, lt| roemer_core::hydro::neutrinos::model_beta_ye(rho, lt.exp())).unwrap();
    f.enable_m1(m1).unwrap();
    f
}

/// Both nucleons' final states in the beta processes (`nucleon_blocking = "both"`): the hot star on two levels, coupled to
/// Z4c, with leakage and with M1: every value equals the processor's after every coarse step, and Y_e is not that of a run
/// with one nucleon blocked.
#[test]
fn gpu_neutrinos_with_both_nucleons_blocked_match_cpu() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    use roemer_core::hydro::m1::{Initial, M1};
    use roemer_core::hydro::neutrinos::Leakage;
    let boxes = vec![vec![(25, 0.7, [0.0; 3])], vec![(25, 0.35, [0.0; 3])]];
    for m1 in [false, true] {
        let star = |both_nucleons: bool| {
            let rates = Leakage { both_nucleons, ..Default::default() };
            if m1 { hot_m1_star(&boxes, false, M1 { rates, initial: Initial::Equilibrium, ..Default::default() }) } else { hot_leaking_star(&boxes, false, rates) }
        };
        let (mut cpu, mut mirror, mut one) = (star(true), star(true), star(false));
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..2 {
            cpu.step(0.175).unwrap();
            gpu.step(0.175).unwrap();
            one.step(0.175).unwrap();
            total = assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
        }
        let other = cpu.fluids.iter().flatten().zip(one.fluids.iter().flatten()).flat_map(|(a, b)| a.ye.iter().zip(&b.ye)).filter(|(a, b)| a != b).count();
        println!("hot star, both nucleons blocked, {}, 2 levels, 2 coarse steps: 0 of {total} values differ; Y_e differs from the run with one in {other} cells", if m1 { "M1" } else { "leakage" });
        assert!(other > 0);
    }
}

/// GF25 (roadmap 0.10): the M1 transport on one level: the hot star on one box (h = 0.7), coupled to Z4c (the
/// radiation's stress-energy in the source) and Cowling, from radiation in equilibrium (Minerbo) and from none
/// (Eddington): after every step every value (spacetime, fluid, D Y_e, Y_e, T, the 15 radiation values and 3 χ of
/// every cell, the boundary's budget, the count of fallbacks) is computationally equivalent to the processor's; the luminosities
/// through a sphere computed from the downloaded state equal the processor's.
#[test]
fn gpu_m1_one_level_matches_cpu() {
    if !gpu_available() {
        println!("GF25 skipped: no GPU device");
        return;
    }
    use roemer_core::hydro::m1::{ClosureKind, Initial, M1};
    let boxes = vec![vec![(25, 0.7, [0.0; 3])]];
    for (cowling, m1) in [(false, M1 { initial: Initial::Equilibrium, ..Default::default() }), (true, M1 { closure: ClosureKind::Eddington, ..Default::default() })] {
        let (mut cpu, mut mirror) = (hot_m1_star(&boxes, cowling, m1), hot_m1_star(&boxes, cowling, m1));
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..3 {
            cpu.step(0.175).unwrap();
            gpu.step(0.175).unwrap();
            total = assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
        }
        let (a, b) = (cpu.m1_luminosities([0.0; 3], 6.0, 12, false), mirror.m1_luminosities([0.0; 3], 6.0, 12, true));
        assert!(a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()), "luminosities {a:?} vs {b:?}");
        println!(
            "GF25 hot star with M1, one level, {}, {:?} closure, {:?} radiation at the start, 3 steps: 0 of {total} values differ (radiation, chi, budget included); through r = 6: L_nue, L_anue, L_nux = {:.4e}, {:.4e}, {:.4e} erg/s; {} fallbacks",
            if cowling { "Cowling" } else { "coupled to Z4c" },
            m1.closure,
            m1.initial,
            a[0],
            a[1],
            a[2],
            cpu.m1_fallbacks
        );
    }
}

/// GR27 (roadmap 0.10): the M1 transport on refined levels: the hot star on two levels (h = 0.7, 0.35; the fine
/// box's ghost cells from the parent's radiation in time and space, the limits, the restriction of radiation and
/// χ, the refluxing of the radiation's fluxes), coupled to Z4c and Cowling: every value equals the processor's after
/// every coarse step; with all processes off (zero rates) the GPU run equals the GPU run without neutrinos.
#[test]
fn gpu_m1_refined_matches_cpu() {
    if !gpu_available() {
        println!("GR27 skipped: no GPU device");
        return;
    }
    use roemer_core::hydro::m1::{Initial, M1};
    let boxes = vec![vec![(25, 0.7, [0.0; 3])], vec![(25, 0.35, [0.0; 3])]];
    for (cowling, initial) in [(false, Initial::Zero), (true, Initial::Equilibrium)] {
        let m1 = M1 { initial, ..Default::default() };
        let (mut cpu, mut mirror) = (hot_m1_star(&boxes, cowling, m1), hot_m1_star(&boxes, cowling, m1));
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..3 {
            cpu.step(0.175).unwrap();
            gpu.step(0.175).unwrap();
            total = assert_equal(&format!("step {step}"), &cpu, &gpu, &mut mirror);
        }
        let c = cpu.conserved_with_radiation();
        println!(
            "GR27 hot star with M1 on 2 levels, {}, {initial:?} radiation at the start, 3 coarse steps: 0 of {total} values differ; radiation energy {:.4e} (fluid tau {:.4e}), left through the boundary {:.3e}",
            if cowling { "Cowling" } else { "coupled to Z4c" },
            cpu.radiation_total(1) + cpu.radiation_total(6) + cpu.radiation_total(11),
            c[0],
            cpu.m1_left[0]
        );
    }
    // zero rates: M1 on with every process off equals the GPU run without neutrinos
    let off = M1 { rates: roemer_core::hydro::neutrinos::Leakage { beta: false, pair: false, plasmon: false, bremsstrahlung: false, ..Default::default() }, ..Default::default() };
    let with = hot_m1_star(&boxes, false, off);
    let mut without = hot_m1_star(&boxes, false, off);
    without.m1 = None;
    for f in without.fluids.iter_mut().flatten() {
        f.rad.clear();
        f.chi.clear();
    }
    let (mut g1, mut g2) = (GpuFluidTree::new(&with).unwrap(), GpuFluidTree::new(&without).unwrap());
    let (mut m1a, mut m2) = (hot_m1_star(&boxes, false, off), hot_m1_star(&boxes, false, off));
    for _ in 0..3 {
        g1.step(0.175).unwrap();
        g2.step(0.175).unwrap();
    }
    g1.download_into(&mut m1a).unwrap();
    m2.m1 = None;
    for f in m2.fluids.iter_mut().flatten() {
        f.rad.clear();
        f.chi.clear();
    }
    g2.download_into(&mut m2).unwrap();
    for f in m1a.fluids.iter_mut().flatten() {
        f.rad.clear();
        f.chi.clear();
    }
    m1a.m1_left = [0.0; 5];
    let (diff, total, _) = differing(&m1a, &m2);
    println!("GR27 zero rates on the GPU: {diff} of {total} values differ from the run without neutrinos");
    assert_eq!(diff, 0);
}


/// The kernels of the refined fluid come from one list each (`kernel_set!`): every name appears once over the
/// module's two lists, so no two fields can share a kernel by a slip of the list (the slot collision of the
/// GRMHD + M1 merge, where hand-numbered slots had shifted).
#[test]
fn the_kernel_lists_name_each_kernel_once() {
    let all: Vec<&str> = Kernels::NAMES.iter().chain(MhdKernels::NAMES).copied().collect();
    let mut sorted = all.clone();
    sorted.sort_unstable();
    sorted.dedup();
    assert_eq!(sorted.len(), all.len(), "{all:?}");
}

/// Roadmap 0.10, the magnetic field on the GPU: `differing` with every box's magnetic state.
pub(crate) fn differing_mhd(a: &FluidTree, b: &FluidTree) -> (usize, usize, f64) {
    let (mut diff, mut total, mut max) = differing(a, b);
    for l in 0..a.fluids.len() {
        for i in 0..a.fluids[l].len() {
            let (u, v) = (&a.fluids[l][i].mag, &b.fluids[l][i].mag);
            assert_eq!(u.len(), v.len());
            total += u.len();
            for (x, y) in u.iter().zip(v) {
                if x.to_bits() != y.to_bits() {
                    diff += 1;
                    max = max.max((x - y).abs());
                }
            }
        }
    }
    (diff, total, max)
}

pub(crate) fn assert_equal_mhd(what: &str, cpu: &FluidTree, gpu: &GpuFluidTree, mirror: &mut FluidTree) -> usize {
    gpu.download_into(mirror).unwrap();
    let (diff, total, max) = differing_mhd(cpu, mirror);
    assert_eq!(diff, 0, "{what}: {diff} of {total} values differ (max |Δ| {max:.1e})");
    total
}

/// A compact twisted vector potential about `centre` (all three components; radius 0.35), as the processor's test.
pub(crate) fn twisted(centre: [f64; 3], a0: f64) -> impl Fn([f64; 3], f64) -> [f64; 3] + Sync {
    move |x: [f64; 3], _p: f64| {
        let d: [f64; 3] = std::array::from_fn(|a| x[a] - centre[a]);
        let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let w = if r < 0.35 { (std::f64::consts::FRAC_PI_2 * r / 0.35).cos().powi(3) } else { 0.0 };
        [a0 * w * (-d[1] + 0.3 * d[2]), a0 * w * (d[0] - 0.2 * d[2]), a0 * w * (0.5 + d[0] * d[1])]
    }
}

/// The poloidal field of a star at the origin (IllinoisGRMHD's, n_s = 1, P_cut 4% of `pc`), amplitude `a_b`.
pub(crate) fn star_field(pc: f64, a_b: f64) -> impl Fn([f64; 3], f64) -> [f64; 3] + Sync {
    move |x: [f64; 3], p: f64| {
        let (ax, ay) = roemer_core::hydro::mhd::star_potential(x, [0.0; 3], p, 0.04 * pc, 1.0, a_b);
        [ax, ay, 0.0]
    }
}

/// GF18: a magnetised blob (a twisted field with all three components) crossing the edge of a refined box in flat
/// space (Cowling, MC, HLLE): after every coarse step every value of both boxes (conserved and primitive variables,
/// A_i and Φ̃ on every edge and vertex) is computationally equivalent to the processor's.
#[test]
fn gpu_magnetised_blob_matches_cpu() {
    if !gpu_available() {
        println!("GF18 skipped: no GPU device");
        return;
    }
    let boxes = vec![vec![(33, 0.1, [0.0; 3])], vec![(17, 0.05, [0.2, 0.0, 0.0])]];
    let c0 = [-0.4, 0.0, 0.0];
    let blob = move |x: [f64; 3]| {
        let r: f64 = (0..3).map(|a| (x[a] - c0[a]).powi(2)).sum::<f64>().sqrt();
        let bump = if r < 0.3 { 2.0 * (std::f64::consts::FRAC_PI_2 * r / 0.3).cos().powi(2) } else { 0.0 };
        [1.0 + bump, 0.4, 0.05, 0.0, 1.0]
    };
    let make = || {
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob, Z4cParams::default(), 0.1, true).unwrap();
        f.enable_mhd(roemer_core::hydro::mhd::MhdParams::new(1.5 / 0.025), twisted(c0, 0.15)).unwrap();
        f
    };
    let (mut cpu, mut mirror) = (make(), make());
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let mut total = 0;
    for step in 0..6 {
        cpu.step(0.025).unwrap();
        gpu.step(0.025).unwrap();
        total = assert_equal_mhd(&format!("step {step}"), &cpu, &gpu, &mut mirror);
    }
    let (e, d, _, bmax) = cpu.magnetic_diagnostics();
    println!("GF18 magnetised blob crossing a refined box (Cowling, MC), 6 coarse steps: 0 of {total} values differ; E_mag {e:.4e}, max|div B| {d:.1e}, max|B| {bmax:.3}");
}

/// GF19: a magnetised TOV star (the field of IllinoisGRMHD's test, max b²/2p ≈ 10⁻³) on two levels coupled to Z4c,
/// with the paper's PPM reconstruction (Wen et al. 2026): after every coarse step every value (spacetime, time
/// history, fluid, magnetic state) is computationally equivalent to the processor's; with both extrapolating outer
/// boundaries of the vector potential.
#[test]
fn gpu_magnetised_tov_matches_cpu() {
    if !gpu_available() {
        println!("GF19 skipped: no GPU device");
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let pc = tov.at([0.0; 3]).1[4];
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)]];
    let scheme = roemer_core::hydro::fluid_scheme::FluidScheme { reconstruction: roemer_core::hydro::fluid_scheme::Reconstruction::Ppm, ..Default::default() };
    let make = |outer| {
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_scheme(scheme), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
        f.enable_mhd(roemer_core::hydro::mhd::MhdParams { outer, ..roemer_core::hydro::mhd::MhdParams::new(1.5 / 0.25) }, star_field(pc, 4.0)).unwrap();
        f
    };
    for outer in [roemer_core::hydro::mhd::OuterPotential::Extrapolate, roemer_core::hydro::mhd::OuterPotential::Gradient] {
        let (mut cpu, mut mirror) = (make(outer), make(outer));
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..3 {
            cpu.step(0.25).unwrap();
            gpu.step(0.25).unwrap();
            total = assert_equal_mhd(&format!("step {step}"), &cpu, &gpu, &mut mirror);
        }
        let (e, d, _, bmax) = cpu.magnetic_diagnostics();
        println!("GF19 magnetised TOV on 2 levels, coupled to Z4c, PPM, outer boundary {}, 3 coarse steps: 0 of {total} values differ; ρ_c {:.6e}, E_mag {e:.4e}, max|div B| {d:.1e}, max|B| {bmax:.3e}", outer.name(), cpu.density_at(o));
    }
}

/// GF20: the recovery and the faces in strong fields with the other options: a SLy star (piecewise polytrope with a
/// thermal part, roadmap 5e) with a field whose magnetic pressure reaches the gas pressure (b²/2p up to about 1),
/// on two levels, Cowling, WENO-Z with the positivity limiter; and the same with MP5 on one level: every value
/// is computationally equivalent to the processor's.
#[test]
fn gpu_strongly_magnetised_sly_star_matches_cpu() {
    if !gpu_available() {
        println!("GF20 skipped: no GPU device");
        return;
    }
    use roemer_core::hydro::eos::{Eos, Hybrid, PiecewisePolytrope};
    use roemer_core::hydro::fluid_scheme::{FluidScheme, Reconstruction};
    let cold = PiecewisePolytrope::builtin("sly").unwrap();
    let eos = Eos::Hybrid(Hybrid { cold, gamma_th: 1.75 });
    let tov = Tov::solve_eos(&eos, 0.0, 1.45e-3);
    let pc = tov.at([0.0; 3]).1[4];
    let o = [0.0; 3];
    for (boxes, rec, pos) in [(vec![vec![(25, 1.0, o)], vec![(25, 0.5, o)]], Reconstruction::WenoZ, true), (vec![vec![(33, 0.5, o)]], Reconstruction::Mp5, false)] {
        let scheme = FluidScheme { reconstruction: rec, positivity: pos, ..Default::default() };
        let make = |a_b: f64| {
            let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(eos, 1e-10).with_scheme(scheme), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
            f.enable_mhd(roemer_core::hydro::mhd::MhdParams::new(3.0), star_field(pc, a_b)).unwrap();
            f
        };
        // the amplitude for max b²/2p ≈ 1 (b² ∝ A_b²)
        let trial = make(1.0);
        let mut r = 0.0f64;
        for lv in &trial.fluids {
            for b in lv {
                for (q, bc) in b.q.iter().zip(&b.bc) {
                    if q[0] > 1e-6 {
                        r = r.max(0.5 * (bc[0] * bc[0] + bc[1] * bc[1] + bc[2] * bc[2]) / q[4]);
                    }
                }
            }
        }
        let a_b = (1.0 / r).sqrt();
        let (mut cpu, mut mirror) = (make(a_b), make(a_b));
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..2 {
            cpu.step(0.125).unwrap();
            gpu.step(0.125).unwrap();
            total = assert_equal_mhd(&format!("{rec:?} step {step}"), &cpu, &gpu, &mut mirror);
        }
        println!("GF20 SLy star with b²/2p up to 1, {} level(s), {rec:?}{}, Cowling, 2 coarse steps: 0 of {total} values differ", boxes.len(), if pos { " + positivity" } else { "" });
    }
}

/// GR24's run file.
pub(crate) const MAGNETISED_RUN: &str = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 1.0
points = 25
levels = 2
[grid.follow]
body = 1
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[gauge]
eta = 2.0
[evolution]
t_end = 1.5
[evolution.damping]
kappa1 = 0.02
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.magnetic]
b_max = 1e-4
n_s = 1
[[observe]]
kind = "fluid"
every = 0.25
[[observe]]
kind = "constraints"
every = 0.5
r_out = 4.0
[[observe]]
kind = "magnetic"
every = 0.25
"#;

/// GR24: a magnetised refined run from a run file with `[device] kind = "gpu"` (roadmap 0.10): a TOV star on two levels
/// coupled to Z4c, the finer box following it (the magnetic state carried through the boxes' moves, which run on
/// the processor between download and upload), `[fluid.magnetic]` with `b_max`, the `magnetic` observer: the GPU
/// run and the GPU run stopped with a checkpoint and resumed write output computationally equivalent to the processor's.
#[test]
fn gpu_magnetised_run_file_matches_cpu() {
    if !gpu_available() {
        println!("GR24 skipped: no GPU device");
        return;
    }
    let base = std::env::temp_dir().join(format!("nr_gpu_mhd_star_{}", std::process::id()));
    let text = MAGNETISED_RUN;
    let o = run_file_tests::compare_runs(text, &base, &["fluid", "constraints", "magnetic"], &[], Some(3));
    let m = &o.series("magnetic").unwrap().rows;
    println!(
        "GR24 magnetised refined star (2 levels, coupled, following): GPU and resumed GPU equal the processor; E_mag {:.6e} → {:.6e}, max|div B| ≤ {:.1e}",
        m[0][1],
        m.last().unwrap()[1],
        m.iter().fold(0.0f64, |a, r| a.max(r[2]))
    );
    std::fs::remove_dir_all(&base).ok();
}

/// GR24's run with the coupling of points and cells to fourth order.
#[test]
fn gpu_magnetised_run_file_with_the_coupling_to_fourth_order_matches_cpu() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let base = std::env::temp_dir().join(format!("nr_gpu_mhd_fourth_{}", std::process::id()));
    let text = MAGNETISED_RUN.replace("[fluid.eos]", "[fluid]\ncoupling = \"fourth_order\"\n[fluid.eos]");
    run_file_tests::compare_runs(&text, &base, &["fluid", "constraints", "magnetic"], &[], Some(3));
    std::fs::remove_dir_all(&base).ok();
}

/// GF21 (roadmap 0.10): the magnetic field with a tabulated EOS. A magnetised TOV star of the synthetic table of GF16
/// (the poloidal field, n_s = 1, P_cut 4%) on two levels coupled to Z4c with PPM; and a magnetised blob of the
/// ideal-gas table with a Y_e of its own crossing the edge of a refined box (flat space, WENO-Z with the positivity
/// limiter, refluxing): after every coarse step every value (spacetime, fluid, D Y_e, Y_e, T, A_i and Φ̃) is computationally
/// equivalent to the processor's.
#[test]
fn gpu_magnetised_table_matches_cpu() {
    if !gpu_available() {
        println!("GF21 skipped: no GPU device");
        return;
    }
    use roemer_core::hydro::fluid_scheme::{FluidScheme, Reconstruction};
    let eos = crate::eos::tests::table_eos();
    let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
    let pc = tov.at([0.0; 3]).1[4];
    let o = [0.0; 3];
    let boxes = vec![vec![(25, 0.7, o)], vec![(25, 0.35, o)]];
    let scheme = FluidScheme { reconstruction: Reconstruction::Ppm, ..Default::default() };
    let make = || {
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(eos, 1e-10).with_scheme(scheme), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
        f.enable_mhd(roemer_core::hydro::mhd::MhdParams::new(1.5 / 0.175), star_field(pc, 4.0)).unwrap();
        f
    };
    let (mut cpu, mut mirror) = (make(), make());
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let mut total = 0;
    for step in 0..3 {
        cpu.step(0.175).unwrap();
        gpu.step(0.175).unwrap();
        total = assert_equal_mhd(&format!("table star, step {step}"), &cpu, &gpu, &mut mirror);
    }
    let (e, d, _, _) = cpu.magnetic_diagnostics();
    println!("GF21 magnetised table star on 2 levels, coupled to Z4c, PPM, 3 coarse steps: 0 of {total} values differ; rho_c {:.6e}, E_mag {e:.4e}, max|div B| {d:.1e}", cpu.density_at(o));
    // the blob
    let t: &'static roemer_core::hydro::eos::tabulated::Table = Box::leak(Box::new(roemer_core::hydro::eos::tabulated::ideal_gas(5.0 / 3.0, 1e-2, [61, 41, 13])));
    let eos = roemer_core::hydro::eos::Eos::Tabulated(roemer_core::hydro::eos::Tabulated::new(t, 1e-3, -1.0));
    let c0 = [-0.4, 0.0, 0.0];
    let b = blob(c0, [0.4, 0.05, 0.0]);
    let prim = move |x: [f64; 3]| {
        let q = b(x);
        [1e-3 * q[0], q[1], q[2], q[3], 1e-4]
    };
    let ye = move |x: [f64; 3]| {
        let r: f64 = (0..3).map(|a| (x[a] - c0[a]).powi(2)).sum::<f64>().sqrt();
        0.1 + if r < 0.3 { 0.35 * (std::f64::consts::FRAC_PI_2 * r / 0.3).cos().powi(2) } else { 0.0 }
    };
    let scheme = FluidScheme { reconstruction: Reconstruction::WenoZ, positivity: true, ..Default::default() };
    let boxes = vec![vec![(33, 0.1, [0.0; 3])], vec![(21, 0.05, [0.2, 0.0, 0.0])]];
    let make = || {
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(eos, 1e-10).with_scheme(scheme), &prim, Z4cParams::default(), 0.1, true).unwrap();
        f.set_ye(ye).unwrap();
        f.enable_mhd(roemer_core::hydro::mhd::MhdParams::new(1.5 / 0.025), twisted(c0, 1.5e-3)).unwrap();
        f
    };
    let (mut cpu, mut mirror) = (make(), make());
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let y0 = cpu.total_ye();
    for step in 0..6 {
        cpu.step(0.025).unwrap();
        gpu.step(0.025).unwrap();
        total = assert_equal_mhd(&format!("Ye blob, step {step}"), &cpu, &gpu, &mut mirror);
    }
    let drift = ((mirror.total_ye() - y0) / y0).abs();
    println!("GF21 magnetised Ye blob across a box edge (WENO-Z + positivity), 6 steps: 0 of {total} values differ; relative change of the integral of D Ye {drift:.1e}");
    assert!(drift < 1e-13, "{drift:e}");
}

/// GRMHD and M1 together on the GPU (the scratch branch `try/grmhd-m1`, the first time the two 0.10 branches meet):
/// the hot star of the M1 tests with IllinoisGRMHD's poloidal field on two levels (h = 0.7, 0.35), coupled to Z4c,
/// radiation in equilibrium at the start: after every coarse step every value (spacetime, fluid, D Y_e, Y_e, T,
/// radiation, χ, A_i and Φ̃) is computationally equivalent to the processor's.
#[test]
fn gpu_magnetised_m1_star_matches_cpu() {
    if !gpu_available() {
        println!("magnetised M1 star skipped: no GPU device");
        return;
    }
    use roemer_core::hydro::m1::{Initial, M1};
    let boxes = vec![vec![(25, 0.7, [0.0; 3])], vec![(25, 0.35, [0.0; 3])]];
    let make = || {
        let eos = crate::leakage::tests::leak_eos();
        let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
        let pc = tov.at([0.0; 3]).1[4];
        let mut f = FluidTree::new(
            tree(&boxes, |x| tov.at(x).0),
            FluidOptions::new(eos, 1e-10),
            |x| {
                let mut q = tov.at(x).1;
                q[4] *= 1.1;
                q
            },
            Z4cParams::default(),
            0.1,
            false,
        )
        .unwrap();
        f.set_ye_with(|_, rho, lt| roemer_core::hydro::neutrinos::model_beta_ye(rho, lt.exp())).unwrap();
        f.enable_mhd(roemer_core::hydro::mhd::MhdParams::new(1.5 / 0.175), star_field(pc, 4.0)).unwrap();
        f.enable_m1(M1 { initial: Initial::Equilibrium, ..Default::default() }).unwrap();
        f
    };
    let (mut cpu, mut mirror) = (make(), make());
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let mut total = 0;
    for step in 0..3 {
        cpu.step(0.175).unwrap();
        gpu.step(0.175).unwrap();
        total = assert_equal_mhd(&format!("magnetised M1 star, step {step}"), &cpu, &gpu, &mut mirror);
    }
    let (e, d, _, _) = cpu.magnetic_diagnostics();
    println!("magnetised hot star with M1 on 2 levels, coupled, 3 coarse steps: 0 of {total} values differ; E_mag {e:.4e}, max|div B| {d:.1e}, {} fallbacks", cpu.m1_fallbacks);
}

/// Review 4.5 on the GPU: the neutrinos' τ ≥ 0 limits (M1's θ_E in `m1_update`, the leakage's semi-implicit cooling
/// in `lk_source`) on the fluid's part of τ, τ less the field's energy (`fl_tau_em`, from the cells' field of
/// `mh_cell_fields` on the step's metric). Hot matter in a flat box (17 cells of h = 0.1, ρ = 10⁻⁴, T = 10 MeV,
/// Cowling) with a uniform field of b²/(2p) = 10, the fluid's τ cut to 10⁻⁶ of itself (the processor's tests
/// `m1_exchange_leaves_the_magnetic_energy_alone` and `leakage_cooling_leaves_the_magnetic_energy_alone`: the limits
/// act there), M1 from no radiation and leakage: after a step every value is computationally equivalent to the processor's.
#[test]
fn gpu_neutrino_limits_leave_the_magnetic_energy_alone() {
    if !gpu_available() {
        println!("magnetised neutrino limits skipped: no GPU device");
        return;
    }
    use roemer_core::hydro::eos::Eos;
    use roemer_core::hydro::m1::{Initial, M1};
    for leak in [false, true] {
        let make = || {
            let eos = crate::leakage::tests::leak_eos();
            let Eos::Tabulated(t) = &eos else { unreachable!() };
            let p = t.table.pressure_at(1e-4, 10f64.ln(), t.table.cold_ye(1e-4));
            let mut f = FluidTree::new(tree(&[vec![(17, 0.1, [0.0; 3])]], |_| FLAT), FluidOptions::new(eos, 1e-10), move |_| [1e-4, 0.0, 0.0, 0.0, p], Z4cParams::default(), 0.1, true).unwrap();
            f.set_ye_with(|_, rho, lt| roemer_core::hydro::neutrinos::model_beta_ye(rho, lt.exp())).unwrap();
            let b0 = (20.0 * p).sqrt();
            f.enable_mhd(roemer_core::hydro::mhd::MhdParams::new(30.0), move |x: [f64; 3], _| [-0.5 * b0 * x[1], 0.5 * b0 * x[0], 0.0]).unwrap();
            if leak {
                f.enable_leakage(roemer_core::hydro::neutrinos::Leakage::default()).unwrap();
            } else {
                f.enable_m1(M1 { initial: Initial::Zero, ..Default::default() }).unwrap();
            }
            // the fluid's part of τ cut (at rest in flat space the field's part is B²/2)
            let b = &mut f.fluids[0][0];
            for p in 0..b.u.len() {
                let em = 0.5 * (b.bc[p][0] * b.bc[p][0] + b.bc[p][1] * b.bc[p][1] + b.bc[p][2] * b.bc[p][2]);
                b.u[p][4] = em + 1e-6 * (b.u[p][4] - em);
            }
            f
        };
        let (mut cpu, mut mirror) = (make(), make());
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        cpu.step(0.05).unwrap();
        gpu.step(0.05).unwrap();
        let total = assert_equal_mhd(if leak { "leakage" } else { "M1" }, &cpu, &gpu, &mut mirror);
        println!("magnetised hot box (b^2/2p = 10), fluid tau cut to 1e-6, {} , one step: 0 of {total} values differ", if leak { "leakage" } else { "M1" });
    }
}

/// Main's covered-cell and strong-field resets (16 Dec 2026) on the magnetised recovery, on the GPU (`mh_recover`:
/// the covered cells per box, the strong-field test with fluid_cells.cu's FP_STRONG, the counts in the recovery's
/// flags): a magnetised blob (twisted field, flat space, Cowling) on two levels with a NaN in a covered parent cell,
/// and on one level with a NaN just outside a horizon of radius 0.6 (within 1.2 R): after every step every value
/// is computationally equivalent to the processor's, and the counts of resets are equal (the processor's tests
/// `a_failed_magnetised_recovery_in_a_covered_cell_is_reset_not_fatal` and `..._in_the_strong_field_...`).
#[test]
fn gpu_magnetised_recovery_resets_match_cpu() {
    if !gpu_available() {
        println!("magnetised recovery resets skipped: no GPU device");
        return;
    }
    let field = |f: &mut FluidTree| f.enable_mhd(roemer_core::hydro::mhd::MhdParams::new(1.5 / 0.025), twisted([0.0; 3], 0.15)).unwrap();
    for covered in [true, false] {
        let boxes = if covered { vec![vec![(41, 0.1, [0.0; 3])], vec![(65, 0.05, [0.0; 3])]] } else { vec![vec![(41, 0.1, [0.0; 3])]] };
        let make = || {
            let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob([0.0; 3], [0.2, 0.1, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
            field(&mut f);
            if !covered {
                f.set_excision(0.2, 0.6, [0.0; 3]);
            }
            let p = if covered { f.fluids[0][0].idx(20, 19, 21) } else { f.fluids[0][0].idx(26, 20, 20) };
            f.fluids[0][0].u[p] = [f64::NAN; 5];
            f
        };
        let (mut cpu, mut mirror) = (make(), make());
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let mut total = 0;
        for step in 0..3 {
            cpu.step(0.025).unwrap();
            gpu.step(0.025).unwrap();
            total = assert_equal_mhd(&format!("step {step}"), &cpu, &gpu, &mut mirror);
        }
        let (c, g) = if covered { (cpu.covered_resets(), gpu.covered_resets()) } else { (cpu.strong_field_resets(), gpu.strong_field_resets()) };
        println!("magnetised {} reset, 3 steps: 0 of {total} values differ; resets {c} (GPU {g})", if covered { "covered-cell" } else { "strong-field" });
        assert!(c > 0);
        assert_eq!(c, g);
    }
}
/// The frontier reproduction's physics on a small tree with chains (roadmap 0.10, RAM expansion): a hot star with a tabulated
/// EOS (D Y_e, Y_e, T), the M1 radiation and a magnetic field, coupled to Z4c, on a coarse box, a common region and
/// two chain boxes of 13³ (h = 0.175) at x = ±2.1, which `chains_meet` moves toward each other until they merge.
pub(crate) fn frontier_tree() -> FluidTree {
    let mut f = hot_star(&[vec![(25, 0.7, [0.0; 3])], vec![(33, 0.35, [0.0; 3])], vec![(13, 0.175, [-2.1, 0.0, 0.0]), (13, 0.175, [2.1, 0.0, 0.0])]], Prolongation::default());
    let pc = Tov::solve_eos(&crate::leakage::tests::leak_eos(), 0.0, 1.28e-3).at([0.0; 3]).1[4];
    f.enable_mhd(roemer_core::hydro::mhd::MhdParams::new(1.5 / 0.175), star_field(pc, 4.0)).unwrap();
    f.enable_m1(roemer_core::hydro::m1::M1::default()).unwrap();
    f
}

/// Its star alone, in these boxes.
pub(crate) fn hot_star(boxes: &[Vec<(usize, f64, [f64; 3])>], prolongation: Prolongation) -> FluidTree {
    let eos = crate::leakage::tests::leak_eos();
    let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
    let mut f = FluidTree::new(
        tree(boxes, |x| tov.at(x).0),
        FluidOptions::new(eos, 1e-10).with_prolongation(prolongation),
        |x| {
            let mut q = tov.at(x).1;
            q[4] *= 1.1;
            q
        },
        Z4cParams::default(),
        0.1,
        false,
    )
    .unwrap();
    f.set_ye_with(|_, rho, lt| roemer_core::hydro::neutrinos::model_beta_ye(rho, lt.exp())).unwrap();
    f
}

/// The targets the chain boxes follow after coarse step `step`: points moving toward each other by one cell of the
/// common region per step, so that the boxes move, then merge.
fn chains_meet(step: usize) -> [[f64; 3]; 2] {
    let x = (2.1 - 0.35 * (step + 1) as f64).max(0.35);
    [[-x, 0.0, 0.0], [x, 0.0, 0.0]]
}

/// GR34 (roadmap 0.10): refinement trees with RAM expansion are computationally equivalent to the run without it. The frontier physics
/// (`frontier_tree`: table, M1, the field, coupled to Z4c) on three levels whose chain boxes move and merge
/// (through the processor: download, follow, upload, the plan made again for the new layout): the processor, the
/// GPU without RAM expansion, and with it, with every box on the card (the work arrays pooled), a mixed plan (the coarse
/// levels in pinned host memory) and every box in host memory: after every coarse step every value of every box
/// (spacetime, time history, fluid, D Y_e, Y_e, T, radiation, χ, the vector potential, the boundary's budget)
/// equals the processor's. The emulated card copies to and from pinned memory asynchronously and fills the pool's
/// buffers with NaN, so a value read before it was written, or read from a stale copy, shows.
#[test]
fn gpu_ram_expansion_frontier_physics_matches_cpu() {
    if !gpu_available() {
        println!("GR34 skipped: no GPU device");
        return;
    }
    let ft = frontier_tree();
    let (bytes, shared) = residency::fluid_bytes(&GpuFluidTree::layout(&ft), &GpuFluidTree::physics(&ft));
    let (least, mixed) = tiers::test_budgets(&bytes, shared);
    let budgets = [None, Some(u64::MAX / 2), Some(mixed), Some(least)];
    let mut cpu = frontier_tree();
    let mut runs: Vec<(GpuFluidTree, FluidTree)> = budgets
        .iter()
        .map(|b| {
            let mirror = frontier_tree();
            let mem = match b {
                None => GpuMemory::default(),
                Some(x) => GpuMemory { ram_expansion: true, budget: Some(*x) },
            };
            (GpuFluidTree::with_memory(&mirror, mem).unwrap(), mirror)
        })
        .collect();
    assert!(runs[0].0.plan().is_none() && runs[1].0.plan().unwrap().all_resident());
    let on = |p: &residency::Plan| p.resident.iter().flatten().filter(|&&r| r).count();
    let p = runs[2].0.plan().unwrap();
    assert!(on(p) > 0 && !p.all_resident(), "a mixed plan: {}", p.describe());
    assert_eq!(on(runs[3].0.plan().unwrap()), 0);
    let (mut merged, mut total) = (false, 0);
    for step in 0..5 {
        cpu.step(0.175).unwrap();
        let target = chains_meet(step);
        cpu.follow_to(2, FollowTarget::Punctures(&target)).unwrap();
        for (k, (gpu, mirror)) in runs.iter_mut().enumerate() {
            let before = gpu.tier_stats().map(|s| (s.to_device, s.to_host));
            gpu.step(0.175).unwrap();
            // what `roemer check` tells of the bytes (X5 of `plan_ram_expansion_1.0.md`; the first step has no earlier state of the parents)
            if let (Some(before), Some(now), true) = (before, gpu.tier_stats(), step > 0) {
                let p = gpu.plan().unwrap();
                let moved = (now.to_device - before.0, now.to_host - before.1);
                println!("GR34 step {step}, run {k}: {moved:?} bytes moved, {:?} told", (p.to_card, p.to_host));
                assert_eq!(moved, (p.to_card, p.to_host), "step {step}, run {k}: bytes moved and told");
            }
            RefinedFluidStepper::follow(gpu, mirror, 2, FollowTarget::Punctures(&target)).unwrap();
            total = assert_equal_mhd(&format!("step {step}, run {k}"), &cpu, gpu, mirror);
        }
        merged |= cpu.tree.levels[2].len() == 1;
    }
    assert!(merged, "the chain boxes did not merge: {:?}", cpu.tree.levels[2].iter().map(|nd| nd.origin).collect::<Vec<_>>());
    for (k, (gpu, _)) in runs.iter().enumerate().skip(1) {
        let st = gpu.tier_stats().unwrap();
        println!("GR34 run {k}: {}", gpu.memory_report(true).unwrap());
        if k == 1 {
            assert_eq!(st.to_device + st.to_host, 0, "every box on the card: nothing streamed");
        } else {
            assert!(st.to_device > 0 && st.to_host > 0);
        }
        assert_eq!(st.over, 0, "run {k}: a buffer beyond the plan's limit, the peak {} of {}", st.peak, st.limit);
    }
    println!("GR34 frontier physics (table, M1, field, coupled) on 3 levels, the chain boxes merged ({}³): without and with RAM expansion (all on the card, mixed, all in host memory) 0 of {total} values differ over 5 coarse steps", cpu.tree.levels[2][0].grid.n());
}

/// The bytes of a star's buffers whose length does not depend on its boxes, which the estimate leaves out: the parameters and counts, and what a run
/// without some physics (or a box that is not stepping) has in place of an array, the values of one cell.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
pub(super) fn small_buffers(g: &mut GpuFluidTree) -> u64 {
    // (at most the 45 face fluxes of the radiation of one cell)
    let one = |f: &CudaSlice<f64>| if f.len() <= 45 { 8 * f.len() as u64 } else { 0 };
    let mut all = 8 * (g.w.fp.len() + g.m1_left.len()) as u64 + 4 * (g.w.flag.len() + g.m1_fallbacks.len() + g.fallen.len()) as u64;
    all += g.m1.as_ref().map_or(0, |m| 8 * m.0.len() as u64) + g.leak.as_ref().map_or(0, |l| 8 * l.1.len() as u64);
    let w = &g.w;
    all += w.mhd.as_ref().map_or(0, |m| 8 * m.lim.len() as u64);
    all += [&w.stress, &w.kye, &w.faces_ye, &w.kap, &w.mo, &w.co, &w.rf, &w.star, &w.rad2].into_iter().chain(&w.lent).map(one).sum::<u64>();
    for b in g.boxes.iter_mut().flatten() {
        all += [&b.dye, &b.ye, &b.lt, &b.tau, &b.tau2, &b.rad, &b.chi].map(one).iter().sum::<u64>();
        all += b.work().into_iter().flatten().map(|f| one(f)).sum::<u64>();
    }
    all
}

/// GR35 (roadmap 0.10): the memory estimate of `roemer check` (`residency::fluid_box`, `fluid_shared`) is what the GPU
/// allocates: in emulation the bytes held by the frontier tree without RAM expansion, before and after its chain boxes merge,
/// equal the estimate plus the table and the small buffers ([`small_buffers`]), to the byte; with RAM expansion the peak stays within the
/// plan's estimate.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn fluid_memory_is_the_allocations() {
    memory_is_the_allocations("", frontier_tree);
}

/// The same with the coupling to fourth order.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn fluid_memory_to_fourth_order_is_the_allocations() {
    memory_is_the_allocations(", coupled to fourth order", || super::coupling_tests::to_fourth(frontier_tree()));
}

#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn memory_is_the_allocations(how: &str, make: fn() -> FluidTree) {
    use crate::emulate::{device_bytes, reset_device_peak};
    let ft = make();
    let ph = GpuFluidTree::physics(&ft);
    let table = match &ft.fluids[0][0].eos {
        roemer_core::hydro::eos::Eos::Tabulated(t) => 8 * t.table.data.len() as u64,
        _ => unreachable!(),
    };
    let estimate = |f: &FluidTree| {
        let (b, s) = residency::fluid_bytes(&GpuFluidTree::layout(f), &ph);
        residency::bytes_without_expansion(&b, s)
    };
    let held = |base: u64| device_bytes().0 - base;
    // without RAM expansion: every buffer, the windows and registers once each box has stepped
    let base = device_bytes().0;
    let mut mirror = make();
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    gpu.step(0.175).unwrap();
    let (got, want) = (held(base), estimate(&mirror) + table);
    println!("GR35{how} without RAM expansion, at the start: {got} bytes held, estimate {want} ({:+} bytes)", got as i64 - want as i64);
    assert_eq!(got, want + small_buffers(&mut gpu), "without RAM expansion, at the start: bytes held, estimate with the small buffers");
    let mut step = 0;
    while mirror.tree.levels[2].len() > 1 {
        RefinedFluidStepper::follow(&mut gpu, &mut mirror, 2, FollowTarget::Punctures(&chains_meet(step))).unwrap();
        step += 1;
    }
    gpu.step(0.175).unwrap();
    let (got, want) = (held(base), estimate(&mirror) + table);
    println!("GR35{how} without RAM expansion, after the merger ({}³): {got} bytes held, estimate {want} ({:+} bytes)", mirror.tree.levels[2][0].grid.n(), got as i64 - want as i64);
    assert_eq!(got, want + small_buffers(&mut gpu), "without RAM expansion, after the merger: bytes held, estimate with the small buffers");
    drop(gpu);
    // with RAM expansion and a mixed plan: the peak within the plan's estimate (and the table)
    let mirror = make();
    let (bytes, shared) = residency::fluid_bytes(&GpuFluidTree::layout(&mirror), &ph);
    let (_, mixed) = tiers::test_budgets(&bytes, shared);
    let base = device_bytes().0;
    reset_device_peak();
    let mut gpu = GpuFluidTree::with_memory(&mirror, GpuMemory { ram_expansion: true, budget: Some(mixed) }).unwrap();
    for _ in 0..2 {
        gpu.step(0.175).unwrap();
    }
    let peak = device_bytes().1 - base;
    let plan = gpu.plan().unwrap();
    println!("GR35{how} with RAM expansion, mixed plan: peak {peak} bytes, the plan's estimate {} with the table {table}; {}", plan.device_bytes, plan.describe());
    // (a box is made with its state on the card before it goes to the pool or the host: one box's state more, for a
    // moment, when boxes are made)
    let state = GpuFluidTree::layout(&mirror).iter().flatten().map(|b| Z4C_FIELDS * b.0.pow(3)).max().unwrap() as u64 * 8;
    assert!(peak <= plan.device_bytes + table + state, "with RAM expansion: peak {peak} bytes over the plan's {} (one box's state {state})", plan.device_bytes);
    assert_eq!(gpu.tier_stats().unwrap().over, 0);
}

/// What a checkpoint holds goes on with the same bits, also when boxes move and merge afterwards: they keep their parent's earlier state, and at
/// their new place they read more of it than the card had kept (`FBox::before`).
#[test]
fn a_star_goes_on_from_its_downloaded_state() {
    goes_on_from_its_downloaded_state(frontier_tree);
}

/// The same with the coupling to fourth order.
#[test]
fn a_star_coupled_to_fourth_order_goes_on_from_its_downloaded_state() {
    goes_on_from_its_downloaded_state(|| super::coupling_tests::to_fourth(frontier_tree()));
}

fn goes_on_from_its_downloaded_state(make: fn() -> FluidTree) {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let (mut cpu, mut mirror) = (make(), make());
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let mut merged = false;
    for step in 0..5 {
        gpu.step(0.175).unwrap();
        cpu.step(0.175).unwrap();
        gpu.download_into(&mut mirror).unwrap();
        assert!((1..3).all(|l| mirror.tree.older(l, 0).is_some_and(|o| o.len() == mirror.tree.levels[l - 1][0].grid.raw().len())), "a time history is not whole");
        // (another program goes on from here, and its boxes move at once)
        gpu = GpuFluidTree::new(&mirror).unwrap();
        let target = chains_meet(step);
        RefinedFluidStepper::follow(&mut gpu, &mut mirror, 2, FollowTarget::Punctures(&target)).unwrap();
        cpu.follow_to(2, FollowTarget::Punctures(&target)).unwrap();
        assert_equal_mhd(&format!("step {step}"), &cpu, &gpu, &mut mirror);
        merged |= cpu.tree.levels[2].len() == 1;
    }
    assert!(merged, "the chain boxes did not merge");
}

/// The boxes get their work arrays by an exchange of handles: a coarse step takes no memory once every box has stepped, and the fluid's boxes
/// hold what they held. A step that stops halfway leaves the arrays with a box, and the run goes on from another state with the processor's bits.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn work_arrays_go_from_box_to_box() {
    use crate::emulate::{buffers_taken, device_bytes};
    let (mut cpu, mut mirror) = (frontier_tree(), frontier_tree());
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    gpu.step(0.175).unwrap();
    cpu.step(0.175).unwrap();
    let before = (buffers_taken(), device_bytes().0);
    gpu.step(0.175).unwrap();
    cpu.step(0.175).unwrap();
    assert_eq!((buffers_taken(), device_bytes().0), before, "a step took memory");
    assert!(gpu.boxes.iter_mut().flatten().all(|b| b.work().into_iter().flatten().all(|f| f.len() == 1)), "a box kept work arrays");
    assert_equal_mhd("two steps", &cpu, &gpu, &mut mirror);
    // a lapse that is not finite on the finest level: the step stops after the coarser boxes have taken theirs
    let mut bad = frontier_tree();
    let (finest, n) = (bad.tree.levels.len() - 1, bad.tree.levels[bad.tree.levels.len() - 1][0].grid.n());
    let grid = &mut bad.tree.levels[finest][0].grid;
    let fields = grid.raw().len() / n.pow(3);
    grid.raw_mut()[((n / 2 * n + n / 2) * n + n / 2) * fields + roemer_core::spacetime::z4c::Z_ALPHA] = f64::NAN;
    bad.fluids[finest][0].refresh_metric(&bad.tree.levels[finest][0].grid);
    gpu.upload_from(&bad).unwrap();
    assert!(gpu.step(0.175).is_err(), "the step with a lapse that is not finite went on");
    gpu.upload_from(&cpu).unwrap();
    gpu.step(0.175).unwrap();
    cpu.step(0.175).unwrap();
    assert_equal_mhd("after a step that stopped", &cpu, &gpu, &mut mirror);
    assert_eq!(device_bytes().0, before.1, "the memory is not what it was before the step that stopped");
}

/// A magnetised star on a fixed spacetime whose lapse is NaN at a point inside the excised sphere: the processor and the card
/// both stop (`mh_recover` asks whether the cell's metric is finite, as `CellFluid::recover_path` and `fc_recover` do).
#[test]
fn gpu_magnetised_recovery_stops_at_a_metric_that_is_not_finite() {
    use roemer_core::spacetime::z4c::Z_ALPHA;
    if !gpu_available() {
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let make = || {
        let mut f = FluidTree::new(tree(&[vec![(25, 1.0, [0.0; 3])]], |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
        f.enable_mhd(roemer_core::hydro::mhd::MhdParams::new(1.5), star_field(tov.at([0.0; 3]).1[4], 4.0)).unwrap();
        f.set_excision(0.2, 3.0, [0.0; 3]);
        let n = f.tree.levels[0][0].grid.n();
        f.tree.levels[0][0].grid.raw_mut()[((n / 2 * n + n / 2) * n + n / 2) * Z4C_FIELDS + Z_ALPHA] = f64::NAN;
        f.fluids[0][0].refresh_metric(&f.tree.levels[0][0].grid);
        f
    };
    let (mut cpu, mut gpu) = (make(), GpuFluidTree::new(&make()).unwrap());
    let e = cpu.step(0.25).unwrap_err().to_string();
    assert!(e.contains("the spacetime is not finite"), "{e}");
    assert!(gpu.step(0.25).is_err(), "the processor stops ({e}), the card goes on");
}

/// The time of the ghost cells' fills and of a coarse step of stars on two levels (`plan_band_kernel.md`, marks B8
/// and B9): 65 and 97 points (small boxes when emulated, where only the digests mean anything), a magnetised star
/// (PPM, MC prolongation) and a hot star with M1. The fills are without the spacetime's band: with the minmod slopes
/// (the fill alone), with the MC slopes and their fall-back (which also takes the metric of every cell), and of the radiation.
#[test]
#[ignore = "a measurement: run it alone on an idle card"]
fn band_speed_stars() {
    if !gpu_available() {
        println!("band speed, stars: skipped, no GPU device");
        return;
    }
    use roemer_core::hydro::fluid_scheme::{FluidScheme, Reconstruction};
    use roemer_core::hydro::m1::{Initial, M1};
    let (n0, n1) = if cfg!(feature = "emulate") { (25, 25) } else { (65, 97) };
    let o = [0.0; 3];
    let h = 24.0 / (n0 - 1) as f64;
    let boxes = vec![vec![(n0, h, o)], vec![(n1, 0.5 * h, o)]];
    let magnetised = || {
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        let pc = tov.at(o).1[4];
        let scheme = FluidScheme { reconstruction: Reconstruction::Ppm, ..Default::default() };
        let options = FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_scheme(scheme).with_prolongation(Prolongation::Mc);
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), options, |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
        f.enable_mhd(roemer_core::hydro::mhd::MhdParams::new(1.5 / (0.25 * h)), star_field(pc, 4.0)).unwrap();
        f
    };
    let hot = || hot_m1_star(&boxes, false, M1 { initial: Initial::Equilibrium, ..Default::default() });
    for (name, mut f, m1) in [("magnetised", magnetised(), false), ("hot with M1", hot(), true)] {
        let mut gpu = GpuFluidTree::new(&f).unwrap();
        let s = gpu.stream();
        let dt = 0.25 * h;
        gpu.step(dt).unwrap();
        s.synchronize().unwrap();
        let clock = std::time::Instant::now();
        for _ in 0..4 {
            gpu.step(dt).unwrap();
        }
        s.synchronize().unwrap();
        let step = clock.elapsed().as_secs_f64() * 1e3 / 4.0;
        gpu.download_into(&mut f).unwrap();
        let mut digest = 0xcbf29ce484222325u64;
        let mut add = |v: &[f64]| v.iter().for_each(|x| digest = (digest ^ x.to_bits()).wrapping_mul(0x100000001b3));
        for (b, c) in f.tree.levels.iter().flatten().zip(f.fluids.iter().flatten()) {
            add(b.grid.raw());
            add(c.u.as_flattened());
            c.rad.iter().for_each(|r| add(r));
        }
        let mut time = |what: &mut dyn FnMut(&mut GpuFluidTree)| {
            let clock = std::time::Instant::now();
            for _ in 0..50 {
                what(&mut gpu);
            }
            s.synchronize().unwrap();
            clock.elapsed().as_secs_f64() * 1e3 / 50.0
        };
        let minmod = time(&mut |g| {
            g.prolong_mode = 0;
            g.fill_cells(1, 0, 0.5).unwrap();
        });
        let mc = time(&mut |g| {
            g.prolong_mode = 1;
            g.take_metric(1, 0).and_then(|_| g.fill_cells(1, 0, 0.5)).unwrap();
        });
        let rad = if m1 { time(&mut |g| g.fill_rad(1, 0, false, 0.5).unwrap()) } else { 0.0 };
        println!("band speed, star, {name}, {n0} and {n1} points: a coarse step {step:.2} ms; one fill of level 1: minmod {minmod:.3} ms, MC with its fall-back {mc:.3} ms, radiation {rad:.3} ms; digest {digest:016x}");
    }
}
