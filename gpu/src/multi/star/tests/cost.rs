//! `plan_stars_many_gpus.md`, section 17 (F7): what a cell with matter costs on a card, in the work of a point: the number by which
//! the shares of a star may follow its matter ([`super::super::work_of_matter`]). One card, one box in one block.

use super::super::super::measure::{Timings, TRUSTED};
use super::*;
use std::time::Instant;

/// The equations whose cost is measured.
const SETS: [&str; 5] = ["(a) fluid, Γ-law", "(b) fluid with a table", "(c) magnetic field", "(d) leakage", "(e) M1"];
const PASSES: usize = 5;
const STEPS: usize = 5;
/// Seconds for all of it; the passes stop there.
const BUDGET: f64 = 780.0;

/// Where a box lies: far from the star, all of it in the star, round the whole star.
const PLACES: [(&str, f64, [f64; 3]); 3] = [("atmosphere", 4.0, [100.0, 0.0, 0.0]), ("matter", 4.0, CENTRE), ("whole star", 12.0, CENTRE)];

fn state(set: usize, n: usize, half: f64, origin: [f64; 3]) -> FluidTree {
    let h = 2.0 * half / (n - 1) as f64;
    let boxes = vec![vec![(n, h, origin)]];
    let polytrope = || {
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        FluidTree::new(tree(&boxes, |x| tov.at(x).0), gamma2(), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap()
    };
    match set {
        0 => polytrope(),
        1 => hot_star(&boxes, Prolongation::Minmod),
        2 => {
            let mut f = polytrope();
            // (the damping of Φ̃ as in the other tests: 1.5 per step)
            f.enable_mhd(MhdParams::new(1.5 / (COURANT * h)), star_field(Tov::solve(100.0, 2.0, 1.28e-3).at(CENTRE).1[4], 4.0)).unwrap();
            f
        }
        3 => hot_leaking_star(&boxes, false, Leakage::default()),
        _ => hot_m1_star(&boxes, false, M1 { initial: Initial::Equilibrium, ..Default::default() }),
    }
}

const COURANT: f64 = 0.25;

struct Timed {
    points: f64,
    /// The share of points whose cell has matter, and of those whose group of threads has a cell with some.
    matter: f64,
    groups: f64,
    /// Seconds of [`STEPS`] steps, one entry per pass. Every pass starts from the same state, so all do the same work.
    all: Timings,
}

impl Timed {
    /// Nanoseconds per point and step.
    fn ns(&self) -> f64 {
        1e9 * self.all.smallest() / STEPS as f64 / self.points
    }
}

#[test]
#[ignore = "a measurement on one card, at most 15 minutes; nothing else may run on it"]
fn cost_of_matter() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let sides: [usize; 2] = if EMULATED { [13, 17] } else { [65, 97] };
    let passes = if EMULATED { 2 } else { PASSES };
    let start = Instant::now();
    let mut missed = Vec::new();
    for (set, name) in SETS.iter().enumerate() {
        // (each set may use its part of the time, and what the ones before it left)
        let until = BUDGET * (set + 1) as f64 / SETS.len() as f64;
        let mut found: Vec<Vec<Timed>> = Vec::new();
        for n in sides {
            let made = Instant::now();
            let mut here: Vec<(FluidTree, Timed)> = PLACES.iter().map(|&(_, half, origin)| {
                let f = state(set, n, half, origin);
                let cells = f.fluids[0][0].q.iter().filter(|q| q[0] > f.fluids[0][0].rho_atm).count();
                let groups = matter_of(&f, 0, 1.0).cells[0].iter().filter(|m| **m).count();
                let points = (n as f64).powi(3);
                (f, Timed { points, matter: cells as f64 / points, groups: groups as f64 / points, all: Timings::default() })
            }).collect();
            let mut b = BlockedFluidTree::on(&here[0].0, vec![Gpu::open(0).unwrap()], Options::default(), LeftOut::Nothing).unwrap();
            println!("{name}, {n}³: the states and the kernels took {:.1} s", made.elapsed().as_secs_f64());
            for pass in 0..passes {
                if pass >= 3 && start.elapsed().as_secs_f64() > until {
                    println!("{name}, {n}³: stopped after {pass} passes, the time is up");
                    break;
                }
                for (f, timed) in &mut here {
                    let dt = COURANT * f.tree.levels[0][0].grid.h();
                    b.upload_from(f).unwrap();
                    b.step(dt).unwrap();
                    b.synchronize().unwrap();
                    let start = Instant::now();
                    (0..STEPS).for_each(|_| b.step(dt).unwrap());
                    b.synchronize().unwrap();
                    timed.all.0.push(start.elapsed().as_secs_f64());
                }
            }
            for ((place, ..), (_, t)) in PLACES.iter().zip(&here) {
                println!("{name}, {n}³, {place}: {:.1} % matter, {:.1} % in groups with matter, {:.2} ns per point and step, middle / smallest {:.3}, all in ms per step {:?}", 100.0 * t.matter, 100.0 * t.groups, t.ns(), t.all.scatter(), t.all.0.iter().map(|s| (1e5 * s / STEPS as f64).round() / 100.0).collect::<Vec<_>>());
            }
            found.push(here.into_iter().map(|x| x.1).collect());
        }
        let cost = |t: &[Timed]| (t[1].ns() / t[0].ns() - 1.0) / t[1].groups;
        let r = [cost(&found[0]), cost(&found[1])];
        // the largest and the smallest cost that the middle timings in place of the smallest would give
        let large = &found[1];
        let (without, with) = (large[0].ns(), large[1].ns());
        let bounds = [with / (without * large[0].all.scatter()), with * large[1].all.scatter() / without].map(|q| (q - 1.0) / large[1].groups);
        // a group of threads waits for its slowest, so the whole star costs what its groups with matter do; by its cells, as until 0.17,
        // the time comes out too short (plan_uneven_work_0.18.md, section 3)
        let whole = without * (1.0 + r[1] * large[2].groups);
        let off = whole / large[2].ns() - 1.0;
        let by_cells = without * (1.0 + r[1] * large[2].matter) / large[2].ns() - 1.0;
        println!("RESULT {name}: r = {:.2} (from {:.2} to {:.2} by the scatter), at {}³ {:.2}; the whole star with it: {whole:.2} ns, measured {:.2}, off by {:.1} % (by cells {:.1} %)", r[1], bounds[0], bounds[1], sides[0], r[0], large[2].ns(), 100.0 * off, 100.0 * by_cells);
        // F7-b to F7-d: a cost below 0.25 changes too little to be needed to a fifth
        let near = |a: f64, b: f64| (a - b).abs() <= 0.2 * b.abs().max(0.25);
        let scatter = found.iter().flatten().map(|t| t.all.scatter()).fold(1.0, f64::max);
        for (mark, met) in [("F7-b", scatter <= TRUSTED && bounds.iter().all(|v| near(*v, r[1]))), ("F7-c", near(r[0], r[1])), ("F7-d", off.abs() <= 0.15), ("U-f", !name.contains("M1") || off.abs() <= 0.5 * by_cells.abs())] {
            if !met {
                missed.push(format!("{mark} {name}"));
            }
        }
    }
    let minutes = start.elapsed().as_secs_f64() / 60.0;
    println!("{minutes:.1} minutes; marks missed: {}", if missed.is_empty() { "none".into() } else { missed.join(", ") });
    assert!(EMULATED || (missed.is_empty() && minutes <= 15.0), "marks missed (the numbers above stand): {missed:?}, {minutes:.1} minutes");
}
