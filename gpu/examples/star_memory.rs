//! Stars on one card, for `star_memory.py`, which compares two builds of this program: the values after four steps, the card's memory,
//! and the time of a step. The deciding measurement of `plan_card_memory_0.17.md` (M1, M2, M3 and M5).
//!
//! `star_memory values CASE FILE [quick]`: four steps; every value goes into FILE, and one line tells the bytes that an emulated card has given out at the end and at most, the
//! driver's figure, and with RAM expansion the bytes copied to the card and back.
//! `star_memory time CASE [quick]`: for each line with a number of steps on its input, one with the seconds per step.
//! Cases: star, field, leakage, transport, fixed, grid, streamed. `quick`: small grids.

use numerical_relativity::hydro::eos::tabulated::{model::IdealModel, synthetic};
use numerical_relativity::hydro::eos::{Eos, GammaLaw, Tabulated};
use numerical_relativity::hydro::fluid3d::{Fluid3d, FluidZ4c, Tov};
use numerical_relativity::hydro::fluid_options::{FluidOptions, Prolongation};
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::hydro::m1::M1;
use numerical_relativity::hydro::mhd::{star_potential, MhdParams};
use numerical_relativity::hydro::neutrinos::{model_beta_ye, model_composition, Leakage};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::run::residency::GpuMemory;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::fluid::GpuFluidZ4c;
use numerical_relativity_gpu::fluid_tree::GpuFluidTree;
use numerical_relativity_gpu::Gpu;
use std::io::{BufRead, Write};
use std::time::Instant;

type Res<T> = Result<T, String>;

fn text(e: impl std::fmt::Display) -> String {
    e.to_string()
}

/// A step ends by reading the recovery's flags, so it has ended on the card too.
enum Star {
    Tree(Box<GpuFluidTree>, Box<FluidTree>),
    One(Box<GpuFluidZ4c>),
}

impl Star {
    fn step(&mut self, dt: f64) -> Res<()> {
        match self {
            Star::Tree(g, _) => g.step(dt),
            Star::One(g) => g.step(dt),
        }
        .map_err(text)
    }

    /// Every value that the next step depends on.
    fn values(&mut self) -> Res<Vec<f64>> {
        let mut v = Vec::new();
        match self {
            Star::Tree(g, f) => {
                g.download_into(f).map_err(text)?;
                for (l, level) in f.fluids.iter().enumerate() {
                    for (i, b) in level.iter().enumerate() {
                        v.extend_from_slice(f.tree.levels[l][i].grid.raw());
                        v.extend_from_slice(f.tree.older(l, i).unwrap_or(&[]));
                        for part in [b.u.as_flattened(), b.q.as_flattened(), &b.mag, &b.dye, &b.ye, &b.temp, b.tau.as_flattened(), b.rad.as_flattened(), b.chi.as_flattened()] {
                            v.extend_from_slice(part);
                        }
                    }
                }
                v.extend(f.m1_left);
                v.push(g.budget().outflow);
            }
            Star::One(g) => {
                v = g.download_z4c().map_err(text)?;
                let (u, q) = g.download_fluid().map_err(text)?;
                v.extend_from_slice(u.as_flattened());
                v.extend_from_slice(q.as_flattened());
            }
        }
        Ok(v)
    }
}

/// A star's coarse boxes, and one around each of two places in it.
fn on_boxes(case: &str, quick: bool) -> Res<Star> {
    let (n, middle, chain, h) = if quick { (25, 33, 13, 1.0) } else { (81, 81, 45, 0.4) };
    let (table, o, side) = (matches!(case, "leakage" | "transport" | "streamed"), [0.0; 3], 3.0);
    let boxes = [vec![(n, h, o)], vec![(middle, 0.5 * h, o)], vec![(chain, 0.25 * h, [-side, 0.0, 0.0]), (chain, 0.25 * h, [side, 0.0, 0.0])]];
    let eos = if table {
        let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 61, 25], 1e-3);
        t.set_composition(model_composition);
        Eos::Tabulated(Tabulated::new(Box::leak(Box::new(t)), 1e-3, -1.0))
    } else {
        GammaLaw { gamma: 2.0 }.into()
    };
    let tov = Tov::solve_eos(&eos, 100.0, 1.28e-3);
    let mut tree = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).map_err(text)?;
    tree.fill_from_adm(|x| tov.at(x).0);
    let prim = |x: [f64; 3]| {
        let mut q = tov.at(x).1;
        q[4] *= 1.1;
        q
    };
    let mut f = FluidTree::new(tree, FluidOptions::new(eos, 1e-10).with_prolongation(Prolongation::Mc), prim, Z4cParams::default(), 0.1, case == "fixed").map_err(text)?;
    if table {
        f.set_ye_with(|_, rho, lt| model_beta_ye(rho, lt.exp()))?;
    }
    if case == "field" {
        let pc = tov.at(o).1[4];
        let potential = move |x: [f64; 3], p: f64| {
            let (ax, ay) = star_potential(x, [0.0; 3], p, 0.04 * pc, 1.0, 4.0);
            [ax, ay, 0.0]
        };
        f.enable_mhd(MhdParams::new(6.0 / h), potential)?;
    }
    match case {
        "leakage" => drop(f.enable_leakage(Leakage::default())?),
        "transport" | "streamed" => f.enable_m1(M1::default())?,
        _ => {}
    }
    // (streamed: the least budget there is, so every box waits in the computer's main memory)
    let memory = GpuMemory { ram_expansion: case == "streamed", budget: Some(1) };
    Ok(Star::Tree(Box::new(GpuFluidTree::with_memory(&f, memory)?), Box::new(f)))
}

fn on_one_grid(quick: bool) -> Res<Star> {
    let n = if quick { 33 } else { 129 };
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let mut grid = Z4cGrid::new(n, 32.0 / (n - 1) as f64, Z4cBoundary::Sommerfeld);
    grid.fill_from_adm(|x| tov.at(x).0);
    let fluid = Fluid3d::new(&grid, FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1);
    let star = FluidZ4c { grid, fluid, params: Z4cParams::default(), eps_ko: 0.1 };
    Ok(Star::One(Box::new(GpuFluidZ4c::new(&star).map_err(text)?)))
}

/// What the emulated card has given out to this program, and the most so far (0 on a real one).
#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn given_out() -> (u64, u64) {
    numerical_relativity_gpu::device::card_bytes(0)
}
#[cfg(not(all(feature = "emulate", not(feature = "hip"))))]
fn given_out() -> (u64, u64) {
    (0, 0)
}

fn main() -> Res<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let quick = args.last().is_some_and(|a| a == "quick");
    let (what, case) = (args.first().ok_or("values or time?")?, args.get(1).ok_or("which case?")?);
    if !["star", "field", "leakage", "transport", "fixed", "grid", "streamed"].contains(&case.as_str()) {
        return Err(format!("no case {case}"));
    }
    let make = || if case == "grid" { on_one_grid(quick) } else { on_boxes(case, quick) };
    if what == "time" {
        let mut s = make()?;
        // (every buffer is there and every kernel has run)
        s.step(1e-9)?;
        for line in std::io::stdin().lock().lines() {
            let steps: usize = line.map_err(text)?.trim().parse().map_err(text)?;
            let t = Instant::now();
            // (too short to change the state)
            (0..steps).try_for_each(|_| s.step(1e-9))?;
            println!("{}", t.elapsed().as_secs_f64() / steps as f64);
            std::io::stdout().flush().map_err(text)?;
        }
        return Ok(());
    }
    let gpu = Gpu::open(0)?;
    let free = || -> Res<i64> {
        gpu.ctx.default_stream().synchronize().map_err(|e| format!("{e:?}"))?;
        Ok(gpu.ctx.mem_get_info().map_err(|e| format!("{e:?}"))?.0 as i64)
    };
    let (before, given) = (free()?, given_out().0);
    let mut s = make()?;
    let dt = if quick { 0.25 } else if case == "grid" { 0.06 } else { 0.1 };
    (0..4).try_for_each(|_| s.step(dt))?;
    let ((held, most), driver) = (given_out(), before - free()?);
    let streamed = match &s {
        Star::Tree(g, _) => g.tier_stats().map_or((0, 0), |t| (t.to_device, t.to_host)),
        Star::One(_) => (0, 0),
    };
    let v = s.values()?;
    if !v.iter().all(|x| x.is_finite()) {
        return Err("some values are not finite".into());
    }
    let bytes: Vec<u8> = v.iter().flat_map(|x| x.to_le_bytes()).collect();
    std::fs::write(args.get(2).ok_or("which file?")?, bytes).map_err(text)?;
    println!("{} {} {driver} {} {}", held - given, most - given, streamed.0, streamed.1);
    Ok(())
}
