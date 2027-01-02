//! A second kind of grid in the refinement boxes: the scalar wave equation u̇ = v, v̇ = ∇²u, two fields per point, written as a program
//! outside the crate would write it (`common/scalar_wave.rs`). The boxes are those of the spacetime: they step, move, merge and are rebuilt.
//!
//! The error is measured against an exact plane wave, over all points of all boxes. What the boxes promise in time is the lowest order they
//! have (`mesh/nested.rs`): a parabola through three states of the parent, of order 3, once the parent's state one step earlier is known; a
//! straight line, of order 2, in the first step and in the first step after a box's parent has moved or merged. So the error must fall faster
//! than the third power of the spacing when the earlier states are given, and faster than the second when a run starts without them or its boxes move.

#[path = "common/scalar_wave.rs"]
mod scalar_wave;

use roemer_core::mesh::join::JoinOrder;
use roemer_core::mesh::tree::{RefineCriterion, RefinedTree, RegridSettings};
use scalar_wave::{boxes, error, exact, fill, give_history, Wave, V};

#[derive(Clone, Copy, Debug)]
enum Case {
    /// At rest, every box with its parent's state one step before the start; to t = 1.
    History,
    /// At rest, from the start alone; to t = 3.
    Start,
    /// The boxes follow two points that approach each other, until those of level 1 have merged; to t = 3.
    Moving,
}

/// The error at the end, at refinement `r`.
fn run(r: usize, case: Case) -> f64 {
    let mut tree = RefinedTree::new(boxes(r)).unwrap();
    fill(&mut tree, |x| exact(0.0, x));
    let dt = 0.125 / r as f64;
    if let Case::History = case {
        give_history(&mut tree, dt);
    }
    let end = if let Case::History = case { 1.0 } else { 3.0 };
    for k in 0..(end / dt).round() as usize {
        let start = tree.t;
        tree.step_with(dt, &Wave { start, dt });
        if matches!(case, Case::Moving) && (k + 1) % r == 0 {
            let way = 0.06 * ((k + 1) / r) as f64;
            tree.follow(1, &[[-3.0 + way, 0.0, 0.0], [2.5 - way, 0.5, 0.0]]).unwrap();
            assert!(tree.places_agree());
        }
    }
    assert!((tree.t - end).abs() < 1e-12);
    assert_eq!(tree.levels.iter().map(Vec::len).collect::<Vec<_>>(), if let Case::Moving = case { [1, 1, 1] } else { [1, 2, 1] });
    error(&tree, |x| exact(end, x))
}

fn converges(case: Case, order: f64) {
    let e = [1, 2, 3].map(|r| run(r, case));
    let rates = [(e[0] / e[1]).log2(), (e[1] / e[2]).ln() / 1.5f64.ln()];
    println!("{case:?}: errors {:.3e} {:.3e} {:.3e}, orders {:.2} {:.2}", e[0], e[1], e[2], rates[0], rates[1]);
    assert!(rates.iter().all(|&o| o > order), "{case:?}: {e:?}, orders {rates:?}, not above {order}");
}

#[test]
fn a_wave_converges_at_third_order_with_the_earlier_states() {
    converges(Case::History, 3.0);
}

#[test]
fn a_wave_converges_at_second_order_from_the_start_alone() {
    converges(Case::Start, 2.0);
}

#[test]
fn a_wave_converges_at_second_order_through_boxes_that_move_and_merge() {
    converges(Case::Moving, 2.0);
}

/// Boxes made anew take the parent's values between its points: cubic data stay exact with 4 points per axis, data of degree 5 with 6.
#[test]
fn moved_merged_and_rebuilt_boxes_keep_polynomials() {
    for (join, degree) in [(JoinOrder::Four, 3), (JoinOrder::Six, 5)] {
        let f = move |x: V| [x.iter().map(|x| 1.0 + (0.3 * x).powi(degree)).product::<f64>(), x[0]];
        let mut tree = RefinedTree::new(boxes(1)).unwrap();
        tree.set_join_order(join).unwrap();
        fill(&mut tree, f);
        assert!(tree.follow(1, &[[-2.5, 0.5, 0.0], [2.0, 0.0, 0.5]]).unwrap());
        assert_eq!(tree.levels[1].len(), 2);
        assert!(error(&tree, f) < 1e-12);
        assert!(tree.follow(1, &[[-2.0, 0.5, 0.0], [1.5, 0.0, 0.5]]).unwrap());
        assert_eq!(tree.levels[1].len(), 1);
        assert!(error(&tree, f) < 1e-12);
        // tags of a user around a point; this grid has no field for a criterion
        let near = |_: usize, x: V, _: f64| (x[0] - 2.0).abs() < 1.1 && x[1].abs() < 0.6 && x[2].abs() < 0.6;
        let s = RegridSettings { criterion: RefineCriterion::None, ..Default::default() };
        assert!(tree.regrid(&s, Some(&near)).unwrap().changed && tree.places_agree());
        assert!(tree.levels[1].iter().any(|b| b.contains([2.0, 0.0, 0.0])));
        assert!(error(&tree, f) < 1e-12);
        let e = tree.regrid(&RegridSettings::default(), None).unwrap_err().to_string();
        assert!(e.contains("2 fields per point") && e.contains("ChiGradient"), "{e}");
    }
}

/// Boxes with another number of fields do not go into one tree.
#[test]
fn boxes_that_differ_are_refused() {
    let mut layout = boxes(1);
    let other = &mut layout[1][0].0;
    other.data.extend(vec![0.0; other.n.pow(3)]);
    let e = RefinedTree::new(layout).err().unwrap().to_string();
    assert!(e.contains("level 1") && e.contains("3 fields per point") && e.contains("level 0 2 fields per point"), "{e}");
}
