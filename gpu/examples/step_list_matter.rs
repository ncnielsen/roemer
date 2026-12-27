//! A star's step on one card from the list of operations against the order written by hand: the same bits, how fast, and the memory held.
//! The deciding measurement of step 5 of `plan_rebuild_0.17.md`; its criteria (F2, F7, F8) are in `plan_step_list_matter_0.17.md`.
//!
//! `cargo run --release -p numerical-relativity-gpu --example step_list_matter -- [seconds per case, default 20] [quick] [case]`
//! (AMD: with `--features hip`; `quick`: small grids, to try the program; `case`: a part of a case's name, to measure it alone)

use numerical_relativity::hydro::eos::tabulated::{model::IdealModel, synthetic};
use numerical_relativity::hydro::eos::{Eos, GammaLaw, Tabulated};
use numerical_relativity::hydro::fluid3d::{Fluid3d, FluidZ4c, Tov};
use numerical_relativity::hydro::fluid_options::{FluidOptions, Prolongation};
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::hydro::m1::M1;
use numerical_relativity::hydro::mhd::{star_potential, MhdParams};
use numerical_relativity::hydro::neutrinos::{model_beta_ye, model_composition};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::fluid::GpuFluidZ4c;
use numerical_relativity_gpu::fluid_tree::GpuFluidTree;
use numerical_relativity_gpu::{device, Gpu};
use std::io::Write;
use std::time::Instant;

type Res<T> = Result<T, String>;
/// The largest ratio of the times allowed (F7).
const LIMIT: f64 = 1.02;

fn text(e: numerical_relativity::Error) -> String {
    e.to_string()
}

/// A star on the card that can step both ways. A step ends by reading the recovery's flags, so it has ended on the card too.
enum Star {
    Tree(Box<GpuFluidTree>, Box<FluidTree>),
    One(Box<GpuFluidZ4c>),
}

impl Star {
    fn step(&mut self, dt: f64, by_hand: bool) -> Res<()> {
        match (self, by_hand) {
            (Star::Tree(g, _), true) => g.step_by_hand(dt),
            (Star::Tree(g, _), false) => g.step(dt),
            (Star::One(g), true) => g.step_by_hand(dt),
            (Star::One(g), false) => g.step(dt),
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
                        for part in [b.u.as_flattened(), b.q.as_flattened(), &b.mag, &b.dye, &b.ye, &b.temp, b.rad.as_flattened(), b.chi.as_flattened()] {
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
fn on_boxes(quick: bool, table: bool, field: bool, transport: bool) -> Res<Star> {
    let (n, middle, chain, h) = if quick { (25, 33, 13, 1.0) } else { (81, 81, 45, 0.4) };
    let o = [0.0; 3];
    let side = 3.0;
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
    let mut f = FluidTree::new(tree, FluidOptions::new(eos, 1e-10).with_prolongation(Prolongation::Mc), prim, Z4cParams::default(), 0.1, false).map_err(text)?;
    if table {
        f.set_ye_with(|_, rho, lt| model_beta_ye(rho, lt.exp()))?;
    }
    if field {
        let pc = tov.at(o).1[4];
        let potential = move |x: [f64; 3], p: f64| {
            let (ax, ay) = star_potential(x, [0.0; 3], p, 0.04 * pc, 1.0, 4.0);
            [ax, ay, 0.0]
        };
        f.enable_mhd(MhdParams::new(6.0 / h), potential)?;
    }
    if transport {
        f.enable_m1(M1::default())?;
    }
    Ok(Star::Tree(Box::new(GpuFluidTree::new(&f).map_err(text)?), Box::new(f)))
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

struct Case {
    name: &'static str,
    make: fn(bool) -> Res<Star>,
    /// The step of the comparison (full size, quick).
    dt: [f64; 2],
}

/// What the emulated card has given out to this program.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn given_out() -> Option<u64> {
    Some(device::card_bytes(0).0)
}
#[cfg(not(all(feature = "emulate", not(feature = "hip"))))]
fn given_out() -> Option<u64> {
    None
}

/// Four steps one of the two ways: every value, the driver's figure of the memory taken, and the emulated card's.
fn four_steps(c: &Case, gpu: &Gpu, quick: bool, by_hand: bool) -> Res<(Vec<f64>, i64, Option<u64>)> {
    let free = || -> Res<i64> {
        gpu.ctx.default_stream().synchronize().map_err(|e| format!("{e:?}"))?;
        Ok(gpu.ctx.mem_get_info().map_err(|e| format!("{e:?}"))?.0 as i64)
    };
    let (before, given) = (free()?, given_out());
    let mut s = (c.make)(quick)?;
    for _ in 0..4 {
        s.step(c.dt[quick as usize], by_hand)?;
    }
    let (driver, given) = (before - free()?, given.zip(given_out()).map(|(a, b)| b - a));
    Ok((s.values()?, driver, given))
}

/// Seconds per step, over so many steps too short to change the state.
fn time(s: &mut Star, steps: usize, by_hand: bool) -> Res<f64> {
    let t = Instant::now();
    for _ in 0..steps {
        s.step(1e-9, by_hand)?;
    }
    Ok(t.elapsed().as_secs_f64() / steps as f64)
}

/// The median and the ends of its 95 % interval (from the binomial distribution: no assumption about how the values spread).
fn median(v: &[f64]) -> [f64; 3] {
    let mut v = v.to_vec();
    v.sort_by(f64::total_cmp);
    let n = v.len();
    let reach = (0.98 * (n as f64).sqrt()).ceil() as usize;
    let middle = 0.5 * (v[(n - 1) / 2] + v[n / 2]);
    [middle, v[(n / 2).saturating_sub(reach)], v[(n / 2 + reach).min(n - 1)]]
}

fn main() -> Res<()> {
    let begun = Instant::now();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let quick = args.iter().any(|a| a == "quick");
    let seconds = args.iter().find_map(|a| a.parse::<f64>().ok()).unwrap_or(20.0);
    let only = args.iter().find(|a| *a != "quick" && a.parse::<f64>().is_err());
    let cases = [
        Case { name: "star on boxes", make: |q| on_boxes(q, false, false, false), dt: [0.1, 0.25] },
        Case { name: "star with a magnetic field on boxes", make: |q| on_boxes(q, false, true, false), dt: [0.1, 0.25] },
        Case { name: "star with a table and transport of neutrinos on boxes", make: |q| on_boxes(q, true, false, true), dt: [0.1, 0.25] },
        Case { name: "star on one grid", make: on_one_grid, dt: [0.06, 0.25] },
    ];
    let gpu = Gpu::open(0)?;
    println!("{}, {}; whole steps, both ways in turns on the same boxes, {seconds} s per case\n", device::card_name(&gpu.ctx).1, device::BACKEND);
    println!("| case | values compared | that differ | driver's figure by hand, MB | from the list | given out by an emulated card, by hand and from the list, bytes | step by hand, ms | ratio list/by hand | 95 % interval | pairs |\n|---|---|---|---|---|---|---|---|---|---|");
    let (mut differ, mut slow, mut more, mut ran) = (0, Vec::new(), Vec::new(), 0);
    for c in cases.iter().filter(|c| only.is_none_or(|o| c.name.contains(o.as_str()))) {
        ran += 1;
        let (a, driver_by_hand, given_by_hand) = four_steps(c, &gpu, quick, true)?;
        let (b, driver, given) = four_steps(c, &gpu, quick, false)?;
        // (that something was computed)
        if a.len() != b.len() || !a.iter().all(|x| x.is_finite()) {
            return Err(format!("{}: the comparison has {} and {} values, or some are not finite", c.name, a.len(), b.len()));
        }
        let wrong = a.iter().zip(&b).filter(|(a, b)| a.to_bits() != b.to_bits()).count();
        differ += wrong;
        if given > given_by_hand {
            more.push(c.name);
        }
        let bytes = given_by_hand.zip(given).map_or("–".into(), |(a, b)| format!("{a}, {b}"));
        print!("| {} | {} | {wrong} | {:.0} | {:.0} | {bytes} |", c.name, a.len(), driver_by_hand as f64 / 1e6, driver as f64 / 1e6);
        std::io::stdout().flush().map_err(|e| e.to_string())?;
        drop((a, b));
        let mut s = (c.make)(quick)?;
        // both ways once, so that every buffer is there and every kernel has run
        for by_hand in [true, false, true, false] {
            time(&mut s, 1, by_hand)?;
        }
        let steps = ((0.1 / time(&mut s, 1, true)?).ceil() as usize).max(1);
        let (mut ratios, mut by_hand) = (Vec::new(), Vec::new());
        // if the interval contains the limit: once more, for three times as long
        for long in [1.0, 3.0] {
            let start = Instant::now();
            while ratios.len() < 16 || ratios.len() % 2 == 1 || start.elapsed().as_secs_f64() < long * seconds {
                // by hand first, then the list first, and so on
                let first = ratios.len() % 2 == 0;
                let one = time(&mut s, steps, first)?;
                let two = time(&mut s, steps, !first)?;
                let (hand, list) = if first { (one, two) } else { (two, one) };
                ratios.push(list / hand);
                by_hand.push(hand);
            }
            let [_, low, high] = median(&ratios);
            if !(low <= LIMIT && LIMIT <= high) {
                break;
            }
        }
        let [ratio, low, high] = median(&ratios);
        if ratio > LIMIT {
            slow.push(c.name);
        }
        println!(" {:.2} | {ratio:.4} | {low:.4}–{high:.4} | {} |", 1e3 * median(&by_hand)[0], ratios.len());
    }
    if ran == 0 {
        return Err("no case has that in its name".into());
    }
    let met = |wrong: &[&str]| if wrong.is_empty() { "met".into() } else { format!("NOT met: {}", wrong.join("; ")) };
    println!("\nF2, no value differs: {}", if differ == 0 { "met".into() } else { format!("NOT met: {differ} values") });
    println!("F7, the ratio of the times at most {LIMIT}: {}", met(&slow));
    if given_out().is_some() {
        println!("F8, not more bytes given out by the emulated card: {}", met(&more));
    }
    println!("{:.0} s in all", begun.elapsed().as_secs_f64());
    if differ > 0 { Err(format!("{differ} values differ")) } else { Ok(()) }
}
