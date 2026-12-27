//! A coarse step of [`GpuRefinedTree`] with each part timed (`crate::multi::parts`).

use super::*;
use crate::multi::parts::Clock;
use crate::step::carry_out;
use numerical_relativity::mesh::step::Op;

/// `GpuRefinedTree::step`, each operation of its list timed; what joins two levels counts for the finer one.
pub(crate) fn one_card_step(t: &mut GpuRefinedTree, clock: &mut Clock, dt: f64, p: &Z4cParams, eps_ko: f64) -> Result<(), String> {
    let plan = Plan::new(t.parents());
    let (mut boxes, mut rates) = (TreeStep { tree: t, params: p, eps_ko }, None);
    for op in plan.ops() {
        let part = match op {
            Op::Combine { .. } => Some("stages"),
            Op::Band { .. } => Some("band from the parent"),
            Op::Finish { .. } if p.impose_algebraic_constraints => Some("algebraic constraints"),
            Op::Keep { .. } | Op::Hand { .. } => Some("copies of whole states"),
            Op::Inject { .. } => Some("restriction"),
            Op::Begin { .. } | Op::Rates { .. } | Op::Edge { .. } | Op::Finish { .. } | Op::Release { .. } => None,
        };
        match part {
            Some(part) => clock.time(op.of().level, part, &mut boxes, |b| carry_out(op, &plan, dt, b, &mut rates), |b| b.tree.synchronize())?,
            None => carry_out(op, &plan, dt, &mut boxes, &mut rates)?,
        }
    }
    Ok(())
}
