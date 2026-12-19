//! The checkpoint sections of a refinement tree, shared by the vacuum and the fluid trees (the layout of
//! [`crate::run::checkpoint::legacy`], so that a 0.9 checkpoint and a 0.10 one restore the same way).
//!
//! `tree.layout` (bytes: per level per box the points per side, origin and parent, [`legacy::layout`]),
//! `tree.fields` (every box's values, level by level), `tree.older` (the boxes' earlier states that exist, same
//! order; each its parent's size), `tree.older.present` (bytes: 1 or 0 per box), `tree.time` (the tree's own time, `RefinedTree::t`; a 0.9
//! checkpoint keeps it as the clock's `t`).

use crate::run::checkpoint::legacy;
use crate::run::checkpoint::{Checkpoint, Section};
use crate::mesh::refinement_tree::RefinedTree;

/// The tree's sections.
pub fn save(r: &RefinedTree) -> Vec<Section> {
    let layout: Vec<Vec<(usize, [f64; 3], usize)>> = r.levels.iter().map(|lv| lv.iter().map(|n| (n.grid.n(), n.origin, n.parent)).collect()).collect();
    let mut fields = Vec::new();
    for n in r.levels.iter().flatten() {
        fields.extend_from_slice(n.grid.raw());
    }
    let mut older = Vec::new();
    let mut present = Vec::new();
    for (l, lv) in r.levels.iter().enumerate() {
        for i in 0..lv.len() {
            match r.older(l, i) {
                Some(v) => {
                    older.extend_from_slice(v);
                    present.push(1u8);
                }
                None => present.push(0),
            }
        }
    }
    vec![
        Section::bytes("tree.layout", 1, legacy::encode_layout(&layout)),
        Section::f64("tree.fields", 1, fields),
        Section::f64("tree.older", 1, older),
        Section::bytes("tree.older.present", 1, present),
        Section::f64("tree.time", 1, vec![r.t]),
    ]
}

fn f64s<'c>(ck: &'c Checkpoint, name: &str) -> Result<&'c [f64], String> {
    ck.section(name).and_then(|s| s.as_f64()).ok_or_else(|| format!("checkpoint: no section {name}"))
}

/// Restore the tree from `ck` (its layout, fields, earlier states and time; `clock_t`, the clock's `t`, when
/// there is no `tree.time`). `origins_only`: the 0.9 formats with one box per level (NRCKPT02, 03), whose boxes
/// are moved, not laid out again, as 0.9 did.
pub fn restore(ck: &Checkpoint, r: &mut RefinedTree, clock_t: Option<f64>, origins_only: bool) -> Result<(), String> {
    let layout = legacy::layout(ck.section("tree.layout").ok_or("checkpoint: no section tree.layout")?).map_err(|e| e.to_string())?;
    if origins_only {
        for (l, lv) in layout.iter().enumerate() {
            r.levels.get_mut(l).ok_or("checkpoint: the levels differ from the run file")?[0].origin = lv[0].1;
        }
    } else {
        r.set_layout(&layout)?;
    }
    let fields = f64s(ck, "tree.fields")?;
    let older = f64s(ck, "tree.older")?;
    let present = ck.section("tree.older.present").and_then(|s| s.as_bytes()).ok_or("checkpoint: no section tree.older.present")?;
    let boxes: usize = r.levels.iter().map(Vec::len).sum();
    if present.len() != boxes {
        return Err("checkpoint: the boxes differ from the layout".into());
    }
    let (mut at, mut at_old, mut k) = (0usize, 0usize, 0usize);
    for l in 0..r.levels.len() {
        for i in 0..r.levels[l].len() {
            let len = r.levels[l][i].grid.raw().len();
            let v = fields.get(at..at + len).ok_or("checkpoint: grid sizes differ")?;
            r.levels[l][i].grid.raw_mut().copy_from_slice(v);
            at += len;
            let o = if present[k] == 1 {
                // (a box's earlier state is its parent's state at the previous parent time)
                let len = if l == 0 { len } else { r.levels[l - 1].get(r.levels[l][i].parent).ok_or("checkpoint: a box's parent is missing")?.grid.raw().len() };
                let v = older.get(at_old..at_old + len).ok_or("checkpoint: the earlier states differ in size")?;
                at_old += len;
                Some(v.to_vec())
            } else {
                None
            };
            r.set_older(l, i, o);
            k += 1;
        }
    }
    if at != fields.len() || at_old != older.len() {
        return Err("checkpoint: grid sizes differ".into());
    }
    r.t = match ck.section("tree.time").and_then(|s| s.as_f64()) {
        Some(t) if t.len() == 1 => t[0],
        _ => clock_t.ok_or("checkpoint: no tree time")?,
    };
    Ok(())
}
