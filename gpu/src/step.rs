//! A time step on one card: the list of operations of [`roemer_core::mesh::step`], the same as the processor's, carried out by kernels.
//!
//! What a list says of the rates and of the next stage's values is one kernel on the card, so the two operations are joined: the first is noted,
//! the second starts the kernel. A list in which they do not follow each other is refused.

use crate::RkStage;
use roemer_core::mesh::step::{BoxId, Op, Plan, NODES, WEIGHTS};

type Done = Result<(), String>;

/// The boxes of a system on a card, as [`execute`] sees them. One grid needs nothing of what concerns parents.
pub(crate) trait CardBoxes {
    /// Keep the box's values before its step.
    fn begin(&mut self, _b: BoxId) -> Done {
        Ok(())
    }
    /// The rates of the values the box holds, those of `stage`, and from them the next stage's values, by the box's own step `dt`.
    fn stage(&mut self, b: BoxId, stage: usize, dt: f64) -> Done;
    /// What follows the last stage.
    fn finish(&mut self, b: BoxId) -> Done;
    /// Fill the band at the fraction `at` of the parent's step.
    fn band(&mut self, _b: BoxId, _parent: BoxId, _at: f64) -> Done {
        Err(ONE_GRID.into())
    }
    /// Keep the values after the step for the children's bands.
    fn keep(&mut self, _b: BoxId) -> Done {
        Err(ONE_GRID.into())
    }
    /// The parent's values before its step become the box's earlier ones.
    fn hand(&mut self, _b: BoxId, _parent: BoxId) -> Done {
        Err(ONE_GRID.into())
    }
    /// Copy the box's values to the common points of its parent.
    fn inject(&mut self, _b: BoxId, _parent: BoxId) -> Done {
        Err(ONE_GRID.into())
    }
    /// Fill the band from the values the parent has now.
    fn refill(&mut self, _b: BoxId, _parent: BoxId) -> Done {
        Err(ONE_GRID.into())
    }
    /// The children have caught up: what [`Self::keep`] kept is not needed any more.
    fn release(&mut self, _b: BoxId) -> Done {
        Ok(())
    }
}

const ONE_GRID: &str = "one grid has no parent and no children";

/// Carry out `plan` on `boxes`: one step of the coarsest box by `dt`.
pub(crate) fn execute(plan: &Plan, dt: f64, boxes: &mut impl CardBoxes) -> Done {
    let mut rates = None;
    plan.ops().iter().try_for_each(|op| carry_out(op, plan, dt, boxes, &mut rates))
}

/// Carry out one operation; `rates`: the box and stage whose rates the next operation must use.
pub(crate) fn carry_out(op: &Op, plan: &Plan, dt: f64, boxes: &mut impl CardBoxes, rates: &mut Option<(BoxId, usize)>) -> Done {
    let waiting = rates.take();
    let done = match *op {
        Op::Combine { b, stage } if waiting == Some((b, stage)) => boxes.stage(b, stage, dt * 0.5f64.powi(b.level as i32)),
        _ if waiting.is_some() || matches!(op, Op::Combine { .. }) => Err("on a card a stage's rates and the next values are one kernel: they must follow each other".into()),
        Op::Combine { .. } => unreachable!("either case above"),
        Op::Rates { b, stage } => {
            *rates = Some((b, stage));
            Ok(())
        }
        Op::Begin { b } => boxes.begin(b),
        Op::Band { b, at } => boxes.band(b, plan.parent(b), at),
        // the coarsest box's outer points are evolved with the others, or stay as they are
        Op::Edge { .. } => Ok(()),
        Op::Finish { b } => boxes.finish(b),
        Op::Keep { b } => boxes.keep(b),
        Op::Hand { b } => boxes.hand(b, plan.parent(b)),
        Op::Inject { b } => boxes.inject(b, plan.parent(b)),
        Op::Refill { b } => boxes.refill(b, plan.parent(b)),
        Op::Release { b } => boxes.release(b),
        _ => Err("this belongs to a star's step, which has an executor of its own".into()),
    };
    done.map_err(|e| format!("{op:?}: {e}"))
}

/// What the fused kernels of [`crate::GpuZ4c::rk4_stage`] take for `stage` of a step by `dt`: the kind, the factor of the rates in the new values, and
/// that of the rates in the sum.
pub(crate) fn fused(stage: usize, dt: f64) -> (RkStage, f64, f64) {
    match stage {
        0 => (RkStage::First, NODES[1] * dt, 0.0),
        s if s + 1 < WEIGHTS.len() => (RkStage::Middle, NODES[s + 1] * dt, WEIGHTS[s]),
        s => (RkStage::Last, dt / 6.0, WEIGHTS[s]),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Notes what is started.
    #[derive(Default)]
    struct Notes(Vec<String>);
    impl CardBoxes for Notes {
        fn stage(&mut self, b: BoxId, stage: usize, dt: f64) -> Done {
            self.0.push(format!("{}.{} {stage} {dt}", b.level, b.index));
            Ok(())
        }
        fn finish(&mut self, _b: BoxId) -> Done {
            Ok(())
        }
    }

    /// A star's list has operations that a vacuum's boxes do not know: refused at the first of them.
    #[test]
    fn a_stars_list_is_refused() {
        let star = Plan::of_matter(vec![vec![0]], Default::default());
        let told = execute(&star, 0.5, &mut Notes::default()).unwrap_err();
        assert!(told.contains("Enter") && told.contains("a star's step"), "{told}");
    }

    /// Rates and next values start one kernel; apart, with another operation between them or for different stages, they are refused.
    #[test]
    fn a_stage_is_one_kernel() {
        let mut notes = Notes::default();
        execute(Plan::one_box(), 0.5, &mut notes).unwrap();
        assert_eq!(notes.0, ["0.0 0 0.5", "0.0 1 0.5", "0.0 2 0.5", "0.0 3 0.5"]);
        let b = BoxId { level: 0, index: 0 };
        let (rates, combine) = (|stage| Op::Rates { b, stage }, |stage| Op::Combine { b, stage });
        for wrong in [vec![combine(0)], vec![rates(0), rates(0)], vec![rates(0), combine(1)], vec![rates(0), Op::Finish { b }], vec![rates(1), Op::Edge { b, at: 0.5 }, combine(1)]] {
            let (mut notes, mut waiting) = (Notes::default(), None);
            let done = wrong.iter().try_for_each(|op| carry_out(op, Plan::one_box(), 0.5, &mut notes, &mut waiting));
            assert!(done.unwrap_err().contains("one kernel") && notes.0.is_empty(), "{wrong:?}");
        }
    }
}
