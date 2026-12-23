//! A coarse step of [`GpuRefinedTree`] with each part timed (`crate::multi::parts`).

use super::*;
use crate::multi::parts::Clock;
use crate::RkStage;

/// `GpuRefinedTree::step`, each part timed.
pub(crate) fn one_card_step(t: &mut GpuRefinedTree, clock: &mut Clock, dt: f64, p: &Z4cParams, eps_ko: f64) -> Result<(), String> {
    advance(t, clock, (0, 0), dt, (p, eps_ko), 0.0, 0.0)
}

fn advance(t: &mut GpuRefinedTree, clock: &mut Clock, (l, i): (usize, usize), dt: f64, (p, eps_ko): (&Z4cParams, f64), s0: f64, ds: f64) -> Result<(), String> {
    const COPIES: &str = "copies of whole states";
    // what joins two levels counts for the finer one
    let done = |t: &GpuRefinedTree| t.synchronize();
    let s = t.levels[l][i].z.gpu.stream.clone();
    let keep = |b: &mut GBox| s.memcpy_dtod(&b.z.u, &mut b.old).map_err(err);
    clock.time(l, COPIES, t, |t| keep(&mut t.levels[l][i]), done)?;
    for (stage, c_out, c_acc, frac) in [(RkStage::First, 0.5 * dt, 0.0, 0.5), (RkStage::Middle, 0.5 * dt, 2.0, 0.5), (RkStage::Middle, dt, 2.0, 1.0), (RkStage::Last, dt / 6.0, 1.0, 1.0)] {
        clock.time(l, "stages", t, |t| t.levels[l][i].z.rk4_stage(stage, c_out, c_acc, l == 0, p, eps_ko), done)?;
        if l > 0 {
            clock.time(l, "band from the parent", t, |t| t.fill(l, i, s0 + frac * ds), done)?;
        }
    }
    if p.impose_algebraic_constraints {
        clock.time(l, "algebraic constraints", t, |t| t.levels[l][i].z.end_step(p), done)?;
    }
    let children: Vec<usize> = t.levels.get(l + 1).map_or(Vec::new(), |f| (0..f.len()).filter(|&c| f[c].parent == i).collect());
    if children.is_empty() {
        return Ok(());
    }
    let after = |b: &mut GBox| s.memcpy_dtod(&b.z.u, &mut b.new).map_err(err);
    clock.time(l, COPIES, t, |t| after(&mut t.levels[l][i]), done)?;
    for c in children {
        for half in 0..2 {
            advance(t, clock, (l + 1, c), 0.5 * dt, (p, eps_ko), 0.5 * half as f64, 0.5)?;
        }
        let history = |t: &mut GpuRefinedTree| {
            let (up, here) = t.levels.split_at_mut(l + 1);
            here[0][c].has_older = true;
            s.memcpy_dtod(&up[l][i].old, here[0][c].older.as_mut().unwrap()).map_err(err)
        };
        clock.time(l + 1, COPIES, t, history, done)?;
        clock.time(l + 1, "restriction", t, |t| t.restrict(l, i, c), done)?;
    }
    Ok(())
}
