//! Where the time of a coarse step goes: the parts of one card's tree and of the same tree in blocks, each waited for, and
//! what travels between cards (`plan_multi_gpu.md`, 4g and 4m). For measurements (`examples/decomposition_speed.rs` and the
//! ignored test below), not part of the public interface.

use super::between::Between;
use super::layout::LevelPlan;
use super::route::Route;
use super::stage::{Equations, Numbers};
use super::tree::Patch;
use super::BlockedTree;
use crate::{GpuRefinedTree, RkStage};
use numerical_relativity::spacetime::z4c::Z4cParams;
use std::time::Instant;

/// One part of the steps of one level: its seconds and how often it was done.
#[derive(Clone, Debug)]
pub struct Part {
    pub level: usize,
    pub name: &'static str,
    pub seconds: f64,
    pub calls: usize,
}

/// Seconds and calls of each part.
#[derive(Default)]
pub struct Clock(pub Vec<Part>);

impl Clock {
    /// Do `f`, then `sync`, and add the time to `part` of `level`.
    pub fn time<T>(&mut self, level: usize, part: &'static str, t: &mut T, f: impl FnOnce(&mut T) -> Result<(), String>, sync: impl Fn(&T) -> Result<(), String>) -> Result<(), String> {
        let start = Instant::now();
        f(t)?;
        sync(t)?;
        let seconds = start.elapsed().as_secs_f64();
        match self.0.iter_mut().find(|p| (p.level, p.name) == (level, part)) {
            Some(p) => (p.seconds, p.calls) = (p.seconds + seconds, p.calls + 1),
            None => self.0.push(Part { level, name: part, seconds, calls: 1 }),
        }
        Ok(())
    }
}

/// `GpuRefinedTree::step`, each part timed. The tree must have been synchronised.
pub fn one_card_step(t: &mut GpuRefinedTree, clock: &mut Clock, dt: f64, p: &Z4cParams, eps_ko: f64) -> Result<(), String> {
    crate::refine_tree::parts::one_card_step(t, clock, dt, p, eps_ko)
}

/// `BlockedTree::step`, each part timed (on several cards: until the slowest has finished it). The tree must have been
/// synchronised.
pub fn blocked_step(b: &mut BlockedTree, clock: &mut Clock, dt: f64, p: &Z4cParams, eps_ko: f64) -> Result<(), String> {
    advance(b, clock, 0, dt, (p, eps_ko), 0.0, 0.0)
}

/// `BlockedTree::advance`, each part timed; what joins two levels counts for the finer one.
fn advance(b: &mut BlockedTree, clock: &mut Clock, l: usize, dt: f64, (p, eps_ko): (&Z4cParams, f64), s0: f64, ds: f64) -> Result<(), String> {
    const PATCHES: &str = "parent patches";
    let done = |b: &BlockedTree| b.synchronize();
    let finer = l + 1 < b.levels.len();
    if finer {
        clock.time(l + 1, PATCHES, b, |b| b.gather(l + 1, Patch::Older), done)?;
        b.keep_old(l);
    }
    for (k, (stage, c_out, c_acc, frac)) in [(RkStage::First, 0.5 * dt, 0.0, 0.5), (RkStage::Middle, 0.5 * dt, 2.0, 0.5), (RkStage::Middle, dt, 2.0, 1.0), (RkStage::Last, dt / 6.0, 1.0, 1.0)].into_iter().enumerate() {
        let numbers = Numbers { equations: Equations::new(p, eps_ko), stage, c_out, c_acc };
        clock.time(l, "halos packed and sent", b, |b| b.send_halos(l, k), done)?;
        clock.time(l, "stages, inner points", b, |b| b.stage(l, k, false, false, &numbers), done)?;
        clock.time(l, "halos unpacked", b, |b| b.receive_halos(l, k), done)?;
        if finer && k == 0 {
            clock.time(l + 1, PATCHES, b, |b| b.gather(l + 1, Patch::Old).and_then(|_| b.fetch_patches(l + 1)), done)?;
        }
        clock.time(l, "stages, border", b, |b| b.stage(l, k, true, false, &numbers), done)?;
        if l > 0 {
            clock.time(l, "band from the parent", b, |b| b.fill_bands(l, k, s0 + frac * ds), done)?;
        }
    }
    clock.time(l, "copies of whole states", b, |b| b.end_step(l, &Equations::new(p, eps_ko)), done)?;
    if finer {
        clock.time(l + 1, PATCHES, b, |b| b.gather(l + 1, Patch::New).and_then(|_| b.fetch_patches(l + 1)), done)?;
        for half in 0..2 {
            advance(b, clock, l + 1, 0.5 * dt, (p, eps_ko), 0.5 * half as f64, 0.5)?;
        }
        clock.time(l + 1, "restriction", b, |b| b.restrict(l + 1).and_then(|_| b.fetch_restricted(false)), done)?;
        b.levels[l + 1].has_older.fill(true);
    }
    Ok(())
}

/// What one card holds and sends of a level in one coarse step.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Load {
    pub blocks: usize,
    /// Points the card owns.
    pub points: usize,
    /// To other cards: halos within the level.
    pub halo_messages: usize,
    pub halo_bytes: u64,
    /// To other cards: between this level and the one above, both ways (in a step that does not follow a move).
    pub parent_messages: usize,
    pub parent_bytes: u64,
}

impl BlockedTree {
    /// How each level is cut.
    pub fn plans(&self) -> Vec<LevelPlan> {
        self.levels.iter().map(|l| l.plan.clone()).collect()
    }

    /// The name of every card of the run, those of another computer last.
    pub fn card_names(&self) -> Vec<String> {
        self.names.iter().map(|n| n.1.clone()).collect()
    }

    /// The load of every card, for every level.
    pub fn loads(&self) -> Result<Vec<Vec<Load>>, String> {
        loads(&self.plans(), self.nf, self.names.len())
    }
}

/// [`BlockedTree::loads`] of levels cut like this, with `nf` fields.
pub fn loads(plans: &[LevelPlan], nf: usize, cards: usize) -> Result<Vec<Vec<Load>>, String> {
    let mut all = Vec::new();
    for (l, plan) in plans.iter().enumerate() {
        let mut here = vec![Load::default(); cards];
        for s in &plan.spots {
            here[s.card].blocks += 1;
            here[s.card].points += s.own.points();
        }
        if cards > 1 {
            let bytes = |points: usize, times: usize| (8 * nf * points * times) as u64;
            // four stages in each of the level's steps
            for m in Route::new(&plan.halos(), &plan.cards(), &plan.cards(), cards).messages {
                here[m.from].halo_messages += 4 << l;
                here[m.from].halo_bytes += bytes(m.points, 4 << l);
            }
            if let Some(up) = l.checked_sub(1).map(|u| &plans[u]) {
                // in each of the parent's steps: its state before and after into the patches, one restriction
                let (between, own, above, steps) = (Between::new(plan, up)?, plan.cards(), up.cards(), 1 << (l - 1));
                let before = between.from_halos.as_ref().unwrap_or(&between.patches);
                let route = |copies: &[_], from: &[usize], to: &[usize]| Route::new(copies, from, to, cards).messages;
                let all = [route(before, &above, &own), route(&between.patches, &above, &own), route(&between.restriction, &own, &Between::targets(up))];
                for m in all.iter().flatten() {
                    here[m.from].parent_messages += steps;
                    here[m.from].parent_bytes += bytes(m.points, steps);
                }
            }
        }
        all.push(here);
    }
    Ok(all)
}

#[cfg(test)]
pub(super) mod tests {
    use super::super::stage::time_block;
    use super::super::*;
    use super::*;
    use crate::gpu_available;
    use numerical_relativity::mesh::refinement_tree::RefinedTree;

    impl Clock {
        /// The parts of all levels together.
        fn print(&self, name: &str, whole: f64, steps: usize) {
            let sum: f64 = self.0.iter().map(|p| p.seconds).sum::<f64>() / steps as f64;
            println!("  {name}: {:.1} ms per coarse step; its parts, each waited for, together {:.1} ms:", 1e3 * whole, 1e3 * sum);
            let mut parts: Vec<Part> = Vec::new();
            for p in &self.0 {
                match parts.iter_mut().find(|q| q.name == p.name) {
                    Some(q) => (q.seconds, q.calls) = (q.seconds + p.seconds, q.calls + p.calls),
                    None => parts.push(p.clone()),
                }
            }
            for Part { name, seconds, calls, .. } in parts {
                println!("    {name:<30} {:>9.2} ms ({:>4.1} %), {} calls", 1e3 * seconds / steps as f64, 100.0 * seconds / steps as f64 / sum, calls / steps);
            }
        }
    }

    pub(in crate::multi) fn pulse(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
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
            (0..steps).for_each(|_| one_card_step(&mut one, &mut clock, 1e-3, &p, 0.1).unwrap());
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
                (0..steps).for_each(|_| blocked_step(&mut b, &mut clock, 1e-3, &p, 0.1).unwrap());
                clock.print(&block_points.map_or("whole boxes in the block kernels".into(), |n| format!("blocks of about {n}")), whole, steps);
            }
        }
    }
}
