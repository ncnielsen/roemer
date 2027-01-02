//! What a parent takes back from its boxes (`[evolution] join_uncopied`, `join_refill`) in blocks, on one card and on several: identical, in every bit, to one card with
//! whole boxes and to the processor. (Run files: `tests/join_edges_on_the_card.rs`; two computers: `tests/golden_computers.rs`.)

use super::*;
use roemer_core::mesh::join::{Edges, JoinOrder};

/// The order of the joins, the layers that are not copied, and whether the edges are filled again.
const CHOICES: [(JoinOrder, usize, bool); 6] = [(JoinOrder::Four, 0, true), (JoinOrder::Six, 0, true), (JoinOrder::Six, 1, true), (JoinOrder::Four, 0, false), (JoinOrder::Six, 0, false), (JoinOrder::Four, 2, false)];

fn with(mut t: RefinedTree, (join, uncopied, refill): (JoinOrder, usize, bool)) -> RefinedTree {
    let mut edges = Edges::default();
    (edges.uncopied, edges.refill) = (uncopied, refill);
    t.set_join_order(join).unwrap();
    t.set_edges(edges).unwrap();
    t
}

/// GM3's tree: two steps, a move of the boxes, and another step; compared after each, the time histories included. In emulation the halos and
/// patches that have not been filled are NaN.
#[test]
fn a_tree_with_other_edges_matches_one_card() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let params = Z4cParams::default();
    let points = [[-5.0, 0.0, 0.0], [6.2, 0.0, 0.0]];
    let target = FollowTarget::Punctures(&points);
    for (k, choice) in CHOICES.into_iter().enumerate() {
        // (every choice without matter, the first with it too)
        for (name, matter) in [("vacuum", None), ("Maxwell", Some(Arc::new(Maxwell) as Arc<dyn Matter>))].into_iter().take(if k == 0 { 2 } else { 1 }) {
            let start = || with(two_chains(matter.clone()), choice);
            let (mut cpu, mut plain, mut mirror) = (start(), two_chains(matter.clone()), start());
            plain.set_join_order(choice.0).unwrap();
            let mut one = GpuRefinedTree::new(&mirror).unwrap();
            let ways = [(1, about(8, 0), "blocks of about 8"), (1, about(41, 0), "whole boxes"), (3, about(8, 2), "blocks of about 8, scattered")];
            let mut blocks: Vec<_> = ways.into_iter().filter_map(|(cards, options, how)| Some((blocked_tree(&start(), cards, options)?, start(), cards, how))).collect();
            for step in 0..3 {
                if step == 2 {
                    cpu.follow(1, &points).unwrap();
                    plain.follow(1, &points).unwrap();
                    one.follow(&mut mirror, 1, target).unwrap();
                }
                cpu.step(0.2, &params, 0.1);
                plain.step(0.2, &params, 0.1);
                one.step(0.2, &params, 0.1).unwrap();
                one.download_into(&mut mirror).unwrap();
                assert_eq!(trees_differ(&cpu, &mirror).0, 0, "{choice:?}, {name}, step {step}: one card and the processor");
                for (b, out, cards, how) in &mut blocks {
                    if step == 2 {
                        assert!(b.follow(out, 1, target).unwrap());
                    }
                    b.step(0.2, &params, 0.1).unwrap();
                    b.download_into(out).unwrap();
                    assert_eq!(trees_differ(&cpu, out).0, 0, "{choice:?}, {name}, {cards} cards, {how}, step {step}");
                }
            }
            assert_ne!(cpu.levels[1][0].origin, start().levels[1][0].origin, "the boxes did not move");
            let (changed, total) = trees_differ(&cpu, &plain);
            assert!(changed > total / 50, "{choice:?}, {name}: only {changed} of {total} values changed");
            for (b, _, cards, how) in &blocks {
                let cards = *cards;
                println!("{choice:?}, {name}: {cards} cards, {how}: 0 of {total} values differ after each of 3 steps (the choice changed {changed})");
                // what `roemer check` tells is what the cards hold
                let plans: Vec<_> = b.levels.iter().map(|l| l.plan.clone()).collect();
                let (held, told) = (b.held(), memory::bytes(&plans, b.nf, true, cards).unwrap());
                let quick = memory::quick_bytes(&plans, b.nf, true, cards);
                if held.len() == cards {
                    // (a move leaves the mail as large as it was)
                    let near = |a: &[u64]| a.iter().zip(&held).all(|(a, h)| (*a as f64 / *h as f64 - 1.0).abs() < 0.01);
                    assert!(near(&told) && near(&quick), "{choice:?}, {name}, {how}: {held:?}, told {told:?}, quickly {quick:?}");
                }
            }
        }
    }
}
