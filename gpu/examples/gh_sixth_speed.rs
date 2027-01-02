//! The time of a step of a generalized harmonic run on a graphics card with differences and joins of sixth order, over the same with fourth:
//! a black hole at rest on three nested boxes, both orders on the same numbers of points. Criterion C4 of
//! `verification/sixth-order-0.20/PLAN_BOXES.md`: at most 2.0, from at least 10 pairs of 129 points.
//!
//!     cargo run --release -p roemer-gpu --example gh_sixth_speed -- [points] [pairs]
//!
//! One tree is on the card at a time (about 9 GB with 129 points). The two orders of a pair follow each other, and the one that goes first
//! changes from pair to pair.
use roemer_core::mesh::join::JoinOrder;
use roemer_core::spacetime::gh::data::{self, KerrSchild};
use roemer_core::spacetime::gh::tree::GhTree;
use roemer_core::spacetime::gh::{Excision, GhBoundary, GhParams};
use roemer_gpu::gh::GpuGhTree;
use std::time::Instant;

/// What C4 allows.
const MOST: f64 = 2.0;
/// The shortest time that is measured, in seconds.
const SHORTEST: f64 = 2.0;

fn tree(points: usize, sixth: bool) -> Result<GhTree, String> {
    // the coarsest edge at 25.6M: 0.1M at the hole with 129 points
    let hole = KerrSchild { position: [0.03, 0.02, 0.01], ..KerrSchild::schwarzschild(1.0) };
    let mut t = GhTree::nested(points, 51.2 / (points - 1) as f64, 3, [0.0; 3], GhBoundary::Fixed)?;
    t.fill(|x| data::fields(&hole, 0.0, x));
    t.set_copy_reach(3)?;
    t.set_shift_term(true);
    if sixth {
        t.set_sixth_order(true)?;
        t.set_join_order(JoinOrder::Six)?;
    }
    t.set_excision(Some(Excision::sphere(hole.position, 1.5)))?;
    Ok(t)
}

/// Seconds per step of the coarsest box, after steps that are not counted.
fn seconds(tree: &GhTree) -> Result<f64, String> {
    let params = GhParams { gamma0: 1.0, ..GhParams::default() };
    let dt = 0.25 * tree.levels[0][0].grid.h();
    let mut card = GpuGhTree::new(tree, &params, 0.5)?;
    let mut steps = |count: usize| -> Result<f64, String> {
        let start = Instant::now();
        for _ in 0..count {
            card.step(dt)?;
        }
        card.synchronize()?;
        Ok(start.elapsed().as_secs_f64())
    };
    steps(2)?;
    let one = steps(1)?;
    let count = ((SHORTEST / one).ceil() as usize).clamp(1, 1000);
    Ok(steps(count)? / count as f64)
}

fn main() -> Result<(), String> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let number = |i: usize, default: usize| a.get(i).map_or(Ok(default), |s| s.parse().map_err(|e| format!("{s}: {e}")));
    let (points, pairs) = (number(0, 129)?, number(1, 12)?);
    if pairs == 0 {
        return Err("at least one pair".into());
    }
    let trees = [tree(points, false)?, tree(points, true)?];
    println!("# three levels of {points} points; seconds per step of the coarsest box");
    println!("# pair, fourth order, sixth order, ratio");
    let mut ratios = Vec::new();
    for pair in 0..pairs {
        let mut times = [0.0; 2];
        for k in [pair % 2, 1 - pair % 2] {
            times[k] = seconds(&trees[k])?;
        }
        ratios.push(times[1] / times[0]);
        println!("{} {:.5} {:.5} {:.3}", pair + 1, times[0], times[1], times[1] / times[0]);
    }
    ratios.sort_by(f64::total_cmp);
    let median = 0.5 * (ratios[(pairs - 1) / 2] + ratios[pairs / 2]);
    println!("# median {median:.3}, from {:.3} to {:.3}, {pairs} pairs", ratios[0], ratios[pairs - 1]);
    if points == 129 && pairs >= 10 {
        println!("# C4 (at most {MOST}): {}", if median <= MOST { "met" } else { "missed" });
    } else {
        println!("# not judged: C4 asks for 129 points and at least 10 pairs");
    }
    Ok(())
}
