//! Copies of whole bricks of points between blocks: the kept points of a box that moves. One launch per brick; a brick for
//! another card is packed, sent and unpacked as a dense one.

use super::cuts::Brick;
use super::layout::{LevelPlan, Spot};
use super::route::{Mail, Message, Room};
use super::here::Here;
use super::link::Tag;
use super::tree::{Block, Work};
use super::{err, Card, LeftOut};
use crate::blocks;
use crate::device::{CudaView, CudaViewMut, PushKernelArg};

/// A brick of block `from` (from its point `at`, the box's index) to block `to` (to its point `to_at`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BrickCopy {
    pub from: usize,
    pub at: [usize; 3],
    pub to: usize,
    pub to_at: [usize; 3],
    pub size: [usize; 3],
}

impl BrickCopy {
    pub fn points(&self) -> usize {
        self.size.iter().product()
    }
}

/// The points of block `to` that its box held before it moved by `cells` parent cells, from their old owners.
pub fn kept(plan: &LevelPlan, to: usize, cells: [i64; 3]) -> Vec<BrickCopy> {
    let s = &plan.spots[to];
    let old_owner = |(from, o): (usize, &Spot)| {
        if o.bx != s.bx {
            return None;
        }
        // on each axis: the new indices i of `s` whose old index i + 2 cells is `o`'s
        let axis = |a: usize| {
            let d = 2 * cells[a];
            let lo = (s.own.lo[a] as i64).max(o.own.lo[a] as i64 - d);
            (lo, (s.own.hi[a] as i64).min(o.own.hi[a] as i64 - d) - lo, lo + d)
        };
        let axes: [(i64, i64, i64); 3] = std::array::from_fn(axis);
        axes.iter().all(|x| x.1 > 0).then(|| BrickCopy { from, at: axes.map(|x| x.2 as usize), to, to_at: axes.map(|x| x.0 as usize), size: axes.map(|x| x.1 as usize) })
    };
    plan.spots.iter().enumerate().filter_map(old_owner).collect()
}

/// Where a brick lies in a buffer: its first point, the buffer's size on the last two axes and its points per field.
#[derive(Clone, Copy)]
pub(super) struct Place(i64, i32, i32, i64);

impl Place {
    /// From point `at` of a buffer that stores `stored`.
    pub fn stored(stored: &Brick, at: [usize; 3]) -> Self {
        let s = stored.size();
        Self(stored.index(at) as i64, s[1] as i32, s[2] as i32, stored.points() as i64)
    }

    /// Alone and dense, as in the mail.
    pub fn dense(size: [usize; 3]) -> Self {
        Self(0, size[1] as i32, size[2] as i32, size.iter().product::<usize>() as i64)
    }
}

/// Copy a brick of `size` points, `nf` fields, on its card.
pub(super) fn launch(card: &Card, to: &mut CudaViewMut<f64>, there: Place, from: &CudaView<f64>, here: Place, size: [usize; 3], nf: usize) -> Result<(), String> {
    let (p, nfi) = (size.map(|v| v as i32), nf as i32);
    let mut k = card.gpu.stream.launch_builder(&card.brick);
    k.arg(to).arg(from);
    for w in [&there, &here] {
        k.arg(&w.0).arg(&w.1).arg(&w.2).arg(&w.3);
    }
    k.arg(&p[0]).arg(&p[1]).arg(&p[2]).arg(&nfi);
    unsafe { k.launch(blocks(size.iter().product::<usize>() * nf)) }.map(|_| ()).map_err(err)
}

/// Bricks and their places in the mail (in points): sent bricks first, then received ones.
pub(super) struct Bricks {
    copies: Vec<BrickCopy>,
    /// Per copy: its slots in the sender's and the receiver's mail; None: it stays on its card.
    slots: Vec<Option<(usize, usize)>>,
    pub messages: Vec<Message>,
    /// Slots of each card's mail.
    pub mail: Vec<usize>,
}

impl Bricks {
    /// The route of `copies` between blocks on these cards.
    pub fn new(copies: Vec<BrickCopy>, card: &[usize], cards: usize) -> Self {
        let (mut mail, mut messages, mut slots) = (vec![0; cards], Vec::new(), vec![None; copies.len()]);
        let pair = |a: usize, b: usize| copies.iter().enumerate().filter(move |(_, c)| card[c.from] == a && card[c.to] == b);
        let pairs = (0..cards).flat_map(|a| (0..cards).filter(move |&b| b != a).map(move |b| (a, b)));
        for (a, b) in pairs {
            let points: usize = pair(a, b).map(|(_, c)| c.points()).sum();
            if points == 0 {
                continue;
            }
            let (mut out, mut in_) = (mail[a], mail[b]);
            messages.push(Message { from: a, to: b, from_slot: out, to_slot: in_, points });
            for (i, c) in pair(a, b) {
                slots[i] = Some((out, in_));
                (out, in_) = (out + c.points(), in_ + c.points());
            }
            (mail[a], mail[b]) = (out, in_);
        }
        Self { copies, slots, messages, mail }
    }

    /// Copy every brick from its block's state to its block's part of the first stage array. `spots`: of all blocks; `block`: those of
    /// this computer, by their place among all.
    #[allow(clippy::too_many_arguments)]
    pub fn carry<'a>(&self, cards: &Here<Card>, spots: &[Spot], block: impl Fn(usize) -> Option<&'a Block>, work: &mut Here<Work>, mail: &mut Mail, nf: usize, tag: Tag, left_out: LeftOut) -> Result<(), String> {
        let all = || self.copies.iter().zip(&self.slots).skip((left_out == LeftOut::Brick) as usize);
        let place = |b: usize, at| Place::stored(&spots[b].stored, at);
        let mailed = |first: usize, c: &BrickCopy| first * nf..(first + c.points()) * nf;
        mail.open(cards, Room::Halos, left_out)?;
        for (c, slot) in all() {
            let Some(from) = block(c.from) else { continue };
            let on = from.spot.card;
            let (card, u, here) = (&cards[on], from.u.as_view(), place(c.from, c.at));
            match slot {
                None => launch(card, &mut work[on].stage_mut(0, block(c.to).expect("a block of the same card"), nf), place(c.to, c.to_at), &u, here, c.size, nf)?,
                Some((out, _)) => launch(card, &mut mail.buffers_mut(Room::Halos)[on].slice_mut(mailed(*out, c)), Place::dense(c.size), &u, here, c.size, nf)?,
            }
        }
        mail.send(cards, Room::Halos, &self.messages, tag, left_out)?;
        cards.numbers().try_for_each(|c| mail.arrive(cards, Room::Halos, c, left_out))?;
        for (c, slot) in all() {
            let (Some((_, in_)), Some(to)) = (slot, block(c.to)) else { continue };
            let on = to.spot.card;
            launch(&cards[on], &mut work[on].stage_mut(0, to, nf), place(c.to, c.to_at), &mail.buffers(Room::Halos)[on].slice(mailed(*in_, c)), Place::dense(c.size), c.size, nf)?;
        }
        Ok(())
    }
}
