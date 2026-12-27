//! The checkpoint sections of a refinement tree, shared by the vacuum and the fluid trees.
//!
//! `tree.layout` (bytes: per level per box the points per side, origin and parent, [`layout_of`]),
//! `tree.fields` (every box's values, level by level), `tree.older` (the boxes' earlier states that exist, same
//! order; each its parent's size), `tree.older.present` (bytes: 1 or 0 per box), `tree.time` (the tree's own time, `RefinedTree::t`).

use crate::run::checkpoint::{Checkpoint, Payload, Section};
use crate::run::state::{self, boxes, values_of, Saved};
use crate::mesh::refinement_tree::RefinedTree;

/// The boxes of a layout: per level, per box (points per side, origin, parent index).
type Layout = Vec<Vec<(usize, [f64; 3], usize)>>;

/// Read a `tree.layout` section.
fn layout_of(section: &Section) -> Result<Layout, String> {
    let bytes = section.as_bytes().ok_or("tree.layout is not a bytes section")?;
    let mut words = bytes.chunks(8).map(|w| w.try_into().map(u64::from_le_bytes).ok());
    let mut next = || words.next().flatten().ok_or("tree.layout ends early".to_string());
    let mut out = Layout::new();
    for _ in 0..next()? {
        let mut level = Vec::new();
        for _ in 0..next()? {
            level.push((next()? as usize, [f64::from_bits(next()?), f64::from_bits(next()?), f64::from_bits(next()?)], next()? as usize));
        }
        out.push(level);
    }
    Ok(out)
}

/// Write a `tree.layout` section (little-endian, 8 bytes per number).
fn encode_layout(layout: &Layout) -> Vec<u8> {
    let mut b = (layout.len() as u64).to_le_bytes().to_vec();
    for level in layout {
        b.extend((level.len() as u64).to_le_bytes());
        for (n, origin, parent) in level {
            b.extend((*n as u64).to_le_bytes());
            origin.iter().for_each(|x| b.extend(x.to_le_bytes()));
            b.extend((*parent as u64).to_le_bytes());
        }
    }
    b
}

/// The tree's pieces, in the order of the checkpoint.
pub fn saved() -> Vec<Saved<RefinedTree>> {
    vec![
        // (the layout and which earlier states there are give the tree its shape: read before the rest, by [`shape`])
        Saved::note(
            "tree.layout",
            |r: &RefinedTree| Some(Payload::Bytes(encode_layout(&r.levels.iter().map(|lv| lv.iter().map(|n| (n.grid.n(), n.origin, n.parent)).collect()).collect::<Vec<Vec<_>>>()))),
            |_, _| Ok(()),
        ),
        values_of!("tree.fields", RefinedTree, |r| boxes levels => n.grid raw),
        Saved::values(
            "tree.older",
            |r: &RefinedTree| boxes(&r.levels).filter_map(|(at, n)| Some((at, n.older()?))).collect(),
            |r: &mut RefinedTree| r.levels.iter_mut().flatten().filter_map(|n| n.older_mut()).collect(),
        ),
        Saved::note("tree.older.present", |r: &RefinedTree| Some(Payload::Bytes(r.levels.iter().flatten().map(|n| n.older().is_some() as u8).collect())), |_, _| Ok(())),
        Saved::note(
            "tree.time",
            |r: &RefinedTree| Some(Payload::F64(vec![r.t])),
            |r, p| {
                if let Some(Payload::F64(t)) = p
                    && let [t] = t[..]
                {
                    r.t = t;
                }
                Ok(())
            },
        ),
    ]
}

/// The tree's sections.
pub fn save(r: &RefinedTree) -> Vec<Section> {
    state::save(r, &saved())
}

/// Give the tree the layout of `ck` and room for the earlier states it holds (see [`restore`]).
fn shape(ck: &Checkpoint, r: &mut RefinedTree, origins_only: bool) -> Result<(), String> {
    let layout = layout_of(ck.section("tree.layout").ok_or("checkpoint: no section tree.layout")?).map_err(|e| e.to_string())?;
    if origins_only {
        for (l, lv) in layout.iter().enumerate() {
            r.levels.get_mut(l).ok_or("checkpoint: the levels differ from the run file")?[0].origin = lv[0].1;
        }
    } else {
        r.set_layout(&layout)?;
    }
    let present = ck.section("tree.older.present").and_then(|s| s.as_bytes()).ok_or("checkpoint: no section tree.older.present")?;
    if present.len() != r.levels.iter().map(Vec::len).sum::<usize>() {
        return Err("checkpoint: the boxes differ from the layout".into());
    }
    let mut present = present.iter();
    for l in 0..r.levels.len() {
        for i in 0..r.levels[l].len() {
            // (a box's earlier state is its parent's state at the previous parent time)
            let of = if l == 0 { Some(&r.levels[0][i]) } else { r.levels[l - 1].get(r.levels[l][i].parent) };
            let older = match present.next() {
                Some(1) => Some(vec![0.0; of.ok_or("checkpoint: a box's parent is missing")?.grid.raw().len()]),
                _ => None,
            };
            r.set_older(l, i, older);
        }
    }
    Ok(())
}

/// Restore the tree from `ck` (its layout, fields, earlier states and time; `clock_t`, the clock's `t`, when
/// there is no `tree.time`). `origins_only`: the 0.9 formats with one box per level (NRCKPT02, 03), whose boxes
/// are moved, not laid out again, as 0.9 did.
pub fn restore(ck: &Checkpoint, r: &mut RefinedTree, clock_t: Option<f64>, origins_only: bool) -> Result<(), String> {
    shape(ck, r, origins_only)?;
    match clock_t {
        Some(t) => r.t = t,
        None if ck.section("tree.time").is_none() => return Err("checkpoint: no tree time".into()),
        None => {}
    }
    state::restore(r, &saved(), ck)
}

/// Forget the boxes' earlier states: in a branch with another time step they are a step of the original apart, and the
/// first step interpolates linearly in time, as after a regrid.
pub fn forget_older(r: &mut RefinedTree) {
    for l in 0..r.levels.len() {
        for i in 0..r.levels[l].len() {
            r.set_older(l, i, None);
        }
    }
}
