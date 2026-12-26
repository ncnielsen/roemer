//! Boxes that follow the punctures, merge and are regridded, as `crate::GpuRefinedTree` does it: a box that shifts by whole
//! parent cells moves on the cards (kept points copied between blocks, new layers interpolated from the parent); a
//! merge or a regrid goes through the processor's tree. The blocks move with their box: only what travels between
//! levels is worked out again.

use super::layout::Interpolation;
use super::bricks::{kept, Bricks};
use super::link::{Tag, What};
use super::pair::Order;
use super::route::{Copy, Post, Room};
use super::tree::{place, spoil, BlockedTree, FromParent};
use super::{err, LeftOut};
use crate::blocks;
use crate::device::PushKernelArg;
use numerical_relativity::mesh::refinement_tree::{BoxMove, FollowTarget, RefinedTree};
use numerical_relativity::run::runner::RefinedStepper;
use numerical_relativity::spacetime::z4c::{Z4cParams, Z_BETA};

impl BlockedTree {
    /// Whole-state transfers between the processor and the cards so far: (downloads, uploads).
    pub fn full_transfers(&self) -> (usize, usize) {
        self.transfers
    }

    /// Move the boxes of levels `from`.. toward `target` as `r.follow_to(from, target)` does. When boxes only shift, `r`
    /// gets the new layout only (its fields are stale); when some merge, everything goes through `r`. Returns
    /// whether anything moved.
    pub fn follow(&mut self, r: &mut RefinedTree, from: usize, target: FollowTarget) -> Result<bool, String> {
        let Some(shifts) = r.plan_follow(from, target) else {
            self.download_into(r)?;
            let changed = r.follow_to(from, target)?;
            self.upload_from(r)?;
            return Ok(changed);
        };
        r.move_layout(&shifts)?;
        let origins: Vec<Vec<[f64; 3]>> = r.levels.iter().map(|l| l.iter().map(|b| b.origin).collect()).collect();
        self.both(|| Order::Move { shifts: shifts.clone(), origins: origins.clone() }, |me| me.move_boxes(&shifts, &origins))?;
        Ok(!shifts.is_empty())
    }

    /// This computer's part of [`BlockedTree::follow`]: the boxes shift, and every box's centre is now at `origins`.
    pub(super) fn move_boxes(&mut self, shifts: &[BoxMove], origins: &[Vec<[f64; 3]>]) -> Result<(), String> {
        for (level, origins) in self.levels.iter_mut().zip(origins) {
            for (b, origin) in level.plan.boxes.iter_mut().zip(origins) {
                b.origin = *origin;
            }
        }
        // coarsest level first: a parent has moved before its children interpolate from it
        for l in 1..self.levels.len() {
            let here: Vec<BoxMove> = shifts.iter().filter(|s| s.level == l).copied().collect();
            let above = shifts.iter().any(|s| s.level + 1 == l);
            if !here.is_empty() {
                self.shift_boxes(l, &here)?;
            }
            if !here.is_empty() || above {
                // lists that a kernel may still read are replaced
                self.synchronize()?;
                let mut level = self.levels.remove(l);
                let joined = self.join_parent(&mut level, &self.levels[l - 1].plan, &format!("level {}", l + 1));
                self.levels.insert(l, level);
                joined?;
                // other points of the parents may now come from another card
                let (above, below) = self.levels.split_at_mut(l);
                above[l - 1].expect(&below[0].plan, l > 1);
            }
        }
        self.synchronize()?;
        self.fit_mail()
    }

    /// `RefinedTree::shift_box` for these boxes of level l, whose centres have already moved.
    fn shift_boxes(&mut self, l: usize, shifts: &[BoxMove]) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(l);
        let (up, (here, finer)) = (&above[l - 1], below.split_first_mut().expect("level l"));
        let what = format!("level {}, a box that moves", l + 1);
        let shift = |bx: usize| shifts.iter().find(|s| s.index == bx).map(|s| s.cells);
        // a point's old index, if the box held it
        let before = |i: [usize; 3], cells: [i64; 3], n: usize| -> Option<[usize; 3]> {
            let old: [i64; 3] = std::array::from_fn(|a| i[a] as i64 + 2 * cells[a]);
            old.iter().all(|&v| v >= 0 && (v as usize) < n).then(|| old.map(|v| v as usize))
        };
        let (mut stay, mut wanted, mut layers) = (Vec::new(), Vec::<Copy>::new(), Vec::new());
        // (`layers`: of this computer's blocks)
        let plan = &here.plan;
        for (b, s) in plan.spots.iter().enumerate() {
            let (n, parent) = (plan.boxes[s.bx].n, plan.boxes[s.bx].parent);
            let layer = match shift(s.bx) {
                Some(cells) => {
                    stay.extend(kept(plan, b, cells));
                    Interpolation::new(plan, &up.plan, s, true, |i| before(i, cells, n).is_none())?
                }
                None => None,
            };
            if let Some(ip) = &layer {
                wanted.extend(ip.copies(&up.plan, parent, b));
            }
            if self.cards.has(s.card) {
                let card = &self.cards[s.card];
                layers.push(layer.map(|ip| Ok::<_, String>((FromParent::new(card, &ip, &what)?, card.zeros(self.nf * ip.patch.points(), &what)?))).transpose()?);
            }
        }
        let own = plan.cards();
        let stay = Bricks::new(stay, &own, self.names.len());
        let parents = Post::new(&self.cards, self.names.len(), &wanted, &up.plan.cards(), &own, self.nf, &what)?;
        let slots: Vec<usize> = stay.mail.iter().zip(&parents.slots).map(|(a, b)| *a.max(b)).collect();
        // (every exchange since the last step has been waited for, or the mail is large enough)
        if self.mail.too_small(&slots, self.nf) {
            self.cards.iter().try_for_each(|c| c.synchronize())?;
            self.mail.fit(&self.cards, Room::Halos, &slots)?;
        }
        // the moved state is built in the first stage array
        for b in here.blocks.iter().filter(|b| shift(b.spot.bx).is_some()) {
            spoil(&self.cards[b.spot.card], &mut self.work[b.spot.card].stage_mut(0, b, self.nf));
        }
        stay.carry(&self.cards, &plan.spots, |b| here.block(b), &mut self.work, &mut self.mail, self.nf, Tag::new(What::Kept, l, 0), self.left_out)?;
        parents.send(&self.cards, &mut self.mail, Room::Halos, up.blocks.iter().map(|b| b.u.as_view()), Tag::new(What::Layers, l, 0), self.left_out)?;
        for (b, layer) in layers.iter_mut().enumerate() {
            if let Some((_, patch)) = layer {
                parents.deliver(&self.cards, &mut self.mail, Room::Halos, b, &mut patch.as_view_mut(), self.left_out)?;
            }
        }
        for (b, layer) in here.blocks.iter().zip(&layers) {
            let Some((from, patch)) = layer else { continue };
            if self.left_out == LeftOut::NewLayer {
                continue;
            }
            let (card, n) = (&self.cards[b.spot.card], plan.boxes[b.spot.bx].n as i32);
            let (m, nf, geometry) = (from.points as i32, self.nf as i32, [place(&b.spot.stored), place(&from.patch)]);
            let mut moved = self.work[b.spot.card].stage_mut(0, b, self.nf);
            let mut k = card.gpu.stream.launch_builder(card.new_layer.of(from.join));
            k.arg(&mut moved).arg(patch).arg(&from.at).arg(&from.base).arg(&from.weights).arg(&m).arg(&nf).arg(&n);
            for v in geometry.iter().flatten() {
                k.arg(v);
            }
            unsafe { k.launch(blocks(from.points * self.nf)) }.map_err(err)?;
        }
        for b in here.blocks.iter_mut().filter(|b| shift(b.spot.bx).is_some()) {
            let c = b.spot.card;
            let moved = self.work[c].stage(0, b, self.nf);
            self.cards[c].gpu.stream.memcpy_dtod(&moved, &mut b.u).map_err(err)?;
        }
        // the children's time history was their parent's at its old place
        if let Some(finer) = finer.first_mut()
            && self.left_out != LeftOut::KeptHistory
        {
            for (has, b) in finer.has_older.iter_mut().zip(&finer.plan.boxes) {
                *has &= shift(b.parent).is_none();
            }
        }
        // the mail and the patches of this move go: every copy out of them must be done
        self.synchronize()
    }
}

impl RefinedStepper for BlockedTree {
    fn describe(&self) -> Option<String> {
        Some(BlockedTree::describe(self))
    }
    fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> numerical_relativity::Result<()> {
        BlockedTree::step(self, dt, params, eps_ko).map_err(Into::into)
    }
    fn download_into(&mut self, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        BlockedTree::download_into(self, r).map_err(Into::into)
    }
    fn download_state(&mut self, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        BlockedTree::download_state(self, r).map_err(Into::into)
    }
    fn download_history(&mut self, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        BlockedTree::download_history(self, r).map_err(Into::into)
    }
    fn download_shift_near(&mut self, r: &mut RefinedTree, points: &[[f64; 3]]) -> numerical_relativity::Result<()> {
        BlockedTree::download_shift_near(self, r, points).map_err(Into::into)
    }
    fn download_level(&mut self, l: usize, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        for (i, node) in r.levels[l].iter_mut().enumerate() {
            self.download_box(l, i, false, 0..self.nf, node.grid.raw_mut())?;
        }
        Ok(())
    }
    fn download_shift(&mut self, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        for (l, level) in r.levels.iter_mut().enumerate() {
            for (i, node) in level.iter_mut().enumerate() {
                self.download_box(l, i, false, Z_BETA..Z_BETA + 3, node.grid.raw_mut())?;
            }
        }
        Ok(())
    }
    fn upload_from(&mut self, r: &RefinedTree) -> numerical_relativity::Result<()> {
        BlockedTree::upload_from(self, r).map_err(Into::into)
    }
    fn follow(&mut self, r: &mut RefinedTree, from: usize, target: FollowTarget) -> numerical_relativity::Result<bool> {
        BlockedTree::follow(self, r, from, target).map_err(Into::into)
    }
}
