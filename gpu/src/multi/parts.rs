//! Where the time of a coarse step goes: the parts of one card's tree and of the same tree in blocks, on the RTX 4090
//! (`plan_multi_gpu.md`, 4g). A measurement, not a test: it prints. In emulation it only shows that it runs.

use super::stage::{time_block, Equations, Numbers};
use super::tree::Patch;
use super::*;
use crate::refine_tree::parts::one_card_step;
use crate::{gpu_available, GpuRefinedTree, RkStage};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::Z4cParams;
use std::time::Instant;

/// Seconds and calls of each part.
#[derive(Default)]
pub(crate) struct Clock(Vec<(&'static str, f64, usize)>);

impl Clock {
    /// Do `f`, then `sync`, and add the time to `part`.
    pub fn time<T>(&mut self, part: &'static str, t: &mut T, f: impl FnOnce(&mut T) -> Result<(), String>, sync: impl Fn(&T) -> Result<(), String>) -> Result<(), String> {
        let start = Instant::now();
        f(t)?;
        sync(t)?;
        let seconds = start.elapsed().as_secs_f64();
        match self.0.iter_mut().find(|p| p.0 == part) {
            Some(p) => (p.1, p.2) = (p.1 + seconds, p.2 + 1),
            None => self.0.push((part, seconds, 1)),
        }
        Ok(())
    }

    fn print(&self, name: &str, whole: f64, steps: usize) {
        let sum: f64 = self.0.iter().map(|p| p.1).sum::<f64>() / steps as f64;
        println!("  {name}: {:.1} ms per coarse step; its parts, each waited for, together {:.1} ms:", 1e3 * whole, 1e3 * sum);
        for (part, s, calls) in &self.0 {
            println!("    {part:<30} {:>9.2} ms ({:>4.1} %), {} calls", 1e3 * s / steps as f64, 100.0 * s / steps as f64 / sum, calls / steps);
        }
    }
}

/// `BlockedTree::advance`, each part timed.
fn blocked_step(b: &mut BlockedTree, clock: &mut Clock, l: usize, dt: f64, p: &Z4cParams, s0: f64, ds: f64) -> Result<(), String> {
    let done = |b: &BlockedTree| b.synchronize();
    let finer = l + 1 < b.levels.len();
    if finer {
        clock.time("parent patches", b, |b| b.gather(l + 1, Patch::Older), done)?;
        b.keep_old(l);
    }
    for (k, (stage, c_out, c_acc, frac)) in [(RkStage::First, 0.5 * dt, 0.0, 0.5), (RkStage::Middle, 0.5 * dt, 2.0, 0.5), (RkStage::Middle, dt, 2.0, 1.0), (RkStage::Last, dt / 6.0, 1.0, 1.0)].into_iter().enumerate() {
        let numbers = Numbers { equations: Equations::new(p, 0.1), stage, c_out, c_acc };
        clock.time("halos", b, |b| b.send_halos(l, k).and_then(|_| b.receive_halos(l, k)), done)?;
        if finer && k == 0 {
            clock.time("parent patches", b, |b| b.gather(l + 1, Patch::Old).and_then(|_| b.fetch_patches(l + 1)), done)?;
        }
        clock.time("stages", b, |b| b.stage(l, k, false, false, &numbers).and_then(|_| b.stage(l, k, true, false, &numbers)), done)?;
        if l > 0 {
            clock.time("band from the parent", b, |b| b.fill_bands(l, k, s0 + frac * ds), done)?;
        }
    }
    clock.time("copies of whole states", b, |b| b.end_step(l), done)?;
    if finer {
        clock.time("parent patches", b, |b| b.gather(l + 1, Patch::New).and_then(|_| b.fetch_patches(l + 1)), done)?;
        for half in 0..2 {
            blocked_step(b, clock, l + 1, 0.5 * dt, p, 0.5 * half as f64, 0.5)?;
        }
        clock.time("restriction", b, |b| b.restrict(l + 1).and_then(|_| b.fetch_restricted(false)), done)?;
        b.levels[l + 1].has_older.fill(true);
    }
    Ok(())
}

pub(super) fn pulse(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
    let a = (-(x[0] * x[0] + x[1] * x[1] + 0.5 * x[2] * x[2]) / 9.0).exp();
    ([1.0 + 0.01 * a, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0 - 0.05 * a, [0.01 + 0.02 * a, -0.01, 0.005])
}

#[test]
#[ignore = "a measurement on a card, about 3 minutes; nothing else may run on it"]
fn parts_of_a_step() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let small = cfg!(all(feature = "emulate", not(feature = "hip")));
    let (sides, repeats, steps): (Vec<usize>, _, _) = if small { (vec![9, 12], 1, 1) } else { ((20..=40).chain([48, 49, 64, 96]).collect(), 200, 5) };
    // a small launch: which group size, and is there a jump where the groups outnumber the card's 128 processors?
    let card = Card::new(Gpu::open(0).unwrap(), &crate::default_z4c_source()).unwrap();
    println!("one block, ns per point and stage, in groups of 32, 64, 128 and 256 threads (as now: 128)");
    for side in sides {
        let ns = |threads| 1e9 * time_block(&card, 22, side, threads, repeats).unwrap() / side.pow(3) as f64;
        println!("  {side}³, {} groups of 128: {:.2} {:.2} {:.2} {:.2}", side.pow(3).div_ceil(128), ns(32), ns(64), ns(128), ns(256));
    }
    drop(card);
    let p = Z4cParams::default();
    let (common, chain, merged, levels) = if small { (49, 21, 25, 5) } else { (81, 45, 97, 7) };
    for (name, n, holes) in [("apart", chain, vec![[-3.25, 0.0, 0.0], [3.25, 0.0, 0.0]]), ("merged", merged, vec![[0.0; 3]])] {
        let mut t = RefinedTree::new(RefinedTree::puncture_layout(common, n, 2.0, levels, 4, [0.0; 3], &holes)).unwrap();
        t.levels[0][0].grid.set_radpower(Some(1.0));
        t.fill_from_adm(pulse);
        println!("R1's boxes {name}:");
        let mut one = GpuRefinedTree::new(&t).unwrap();
        one.step(1e-3, &p, 0.1).unwrap();
        one.synchronize().unwrap();
        let start = Instant::now();
        (0..steps).for_each(|_| one.step(1e-3, &p, 0.1).unwrap());
        one.synchronize().unwrap();
        let (whole, mut clock) = (start.elapsed().as_secs_f64() / steps as f64, Clock::default());
        (0..steps).for_each(|_| one_card_step(&mut one, &mut clock, 1e-3, &p).unwrap());
        clock.print("one card's tree", whole, steps);
        drop(one);
        for block_points in [None, Some(48)] {
            let mut b = BlockedTree::new(&t, vec![Gpu::open(0).unwrap()], Options { block_points, ..Options::default() }).unwrap();
            b.step(1e-3, &p, 0.1).unwrap();
            b.synchronize().unwrap();
            let start = Instant::now();
            (0..steps).for_each(|_| b.step(1e-3, &p, 0.1).unwrap());
            b.synchronize().unwrap();
            let (whole, mut clock) = (start.elapsed().as_secs_f64() / steps as f64, Clock::default());
            (0..steps).for_each(|_| blocked_step(&mut b, &mut clock, 0, 1e-3, &p, 0.0, 0.0).unwrap());
            clock.print(&block_points.map_or("whole boxes in the block kernels".into(), |n| format!("blocks of about {n}")), whole, steps);
        }
    }
}
