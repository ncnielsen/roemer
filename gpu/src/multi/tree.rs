//! [`BlockedTree`]: a vacuum refinement tree (or one grid) in blocks on several cards.

use super::cuts::Brick;
use super::layout::{BoxAt, Interpolation, LevelPlan, Options, Spot};
use super::route::{Copy, Mail, Post};
use super::stage::{Launch, Numbers};
use super::{bricks, err, Card, LeftOut};
use crate::device::{CudaSlice, CudaView, CudaViewMut, PushKernelArg};
use crate::refine_tree::band_weights;
use crate::{blocks, builtin_gpu_matter, default_z4c_source, newrad_weights, z4c_source, Gpu, RkStage};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS, Z_BETA};
use numerical_relativity::spacetime::z4c_grid::Z4cBoundary;
use std::cell::Cell;
use std::ops::Range;
use std::time::Instant;

/// Points of a block interpolated from its box's parent ([`Interpolation`]) on its card.
pub(super) struct FromParent {
    pub at: CudaSlice<i32>,
    pub points: usize,
    pub base: CudaSlice<i32>,
    pub weights: CudaSlice<f64>,
    pub patch: Brick,
}

impl FromParent {
    pub fn new(card: &Card, ip: &Interpolation, what: &str) -> Result<Self, String> {
        Ok(Self {
            at: card.indices(&ip.at, what)?,
            points: ip.at.len(),
            base: card.indices(&ip.base, what)?,
            weights: card.numbers(&ip.weights, what)?,
            patch: ip.patch,
        })
    }
}

/// A block's part of its box's band, and the parent states it is interpolated from, on a patch of the parent.
struct Band {
    from: FromParent,
    /// The parent before and after its step, and before its previous step.
    old: CudaSlice<f64>,
    new: CudaSlice<f64>,
    older: CudaSlice<f64>,
}

/// One block's states, field-major on its stored brick.
pub(super) struct Block {
    pub spot: Spot,
    /// The state (halos are filled before every stage).
    pub u: CudaSlice<f64>,
    /// The state before the box's last step, if the box has children (one value otherwise): their time history, and during a
    /// step its start state.
    old: CudaSlice<f64>,
    /// The points a stage computes, and those before each piece in the block's sums (and weights): the inner piece, if any, then
    /// the border ([`super::layout::Pieces`]).
    pieces: Vec<(Brick, usize)>,
    has_inner: bool,
    /// Its first point in its card's stage arrays and sums ([`Work`]).
    in_stage: usize,
    in_sums: usize,
    /// NewRad weights of the own points (one value without NewRad).
    w: CudaSlice<f64>,
    band: Option<Band>,
}

impl Block {
    /// The state `at` that a stage reads, to fill its halo.
    fn halo_of<'a>(&'a mut self, at: At, work: &'a mut [Work], nf: usize) -> CudaViewMut<'a, f64> {
        match at {
            At::State => self.u.as_view_mut(),
            At::Old => self.old.as_view_mut(),
            At::Stage(k) => work[self.spot.card].stage_mut(k, self, nf),
        }
    }
}

pub(super) struct Level {
    pub plan: LevelPlan,
    pub blocks: Vec<Block>,
    /// Per box: it has children; its time history (the parent's `old` before the parent's last step) means something.
    has_children: Vec<bool>,
    pub has_older: Vec<bool>,
    halos: Post,
    /// From and to the level above.
    patches: Option<Post>,
    restriction: Option<Post>,
}

/// The arrays that hold something only while a level steps (or its boxes move): once per card, as large as the level that
/// needs most, since the levels step one after another.
pub(super) struct Work {
    /// Stages between the start of a step and its end; the second for boxes without children.
    stage: [CudaSlice<f64>; 2],
    /// The sums of the right-hand sides, at the points the stages compute.
    sums: CudaSlice<f64>,
}

impl Work {
    fn range(b: &Block, nf: usize) -> Range<usize> {
        b.in_stage * nf..(b.in_stage + b.spot.stored.points()) * nf
    }

    pub fn stage(&self, k: usize, b: &Block, nf: usize) -> CudaView<'_, f64> {
        self.stage[k].slice(Self::range(b, nf))
    }

    /// Block b's part of stage array k.
    pub fn stage_mut(&mut self, k: usize, b: &Block, nf: usize) -> CudaViewMut<'_, f64> {
        self.stage[k].slice_mut(Self::range(b, nf))
    }
}

/// One of a block's states: its own two, or a stage array of its card.
#[derive(Clone, Copy, Debug, PartialEq)]
enum At {
    State,
    Old,
    Stage(usize),
}

/// What RK4 stage k (0 to 3) reads and writes; the start state stays where stage 0 reads it. A box with children keeps its
/// start state (their time history) and ends in its state; one without ends in the second stage array, and is copied back.
fn flow(children: bool, k: usize) -> (At, At) {
    let (start, second) = if children { (At::Old, At::State) } else { (At::State, At::Stage(1)) };
    [(start, At::Stage(0)), (At::Stage(0), second), (second, At::Stage(0)), (At::Stage(0), second)][k]
}

/// In emulation, what is not written to a state is NaN (on a card: whatever was there).
#[allow(unused_variables)]
pub(super) fn spoil(card: &Card, v: &mut CudaViewMut<f64>) {
    #[cfg(all(feature = "emulate", not(feature = "hip")))]
    card.gpu.stream.poison(v);
}

/// Which of the parent's states travels to the patches.
#[derive(Clone, Copy, Debug)]
pub(super) enum Patch {
    Older,
    Old,
    New,
}

/// A refinement tree in blocks on several cards; it steps as `RefinedTree::step`, computationally equivalent to it.
pub struct BlockedTree {
    pub t: f64,
    pub(super) nf: usize,
    newrad: bool,
    options: Options,
    /// Of the cards, the fastest 1.
    speeds: Vec<f64>,
    pub(super) cards: Vec<Card>,
    pub(super) levels: Vec<Level>,
    pub(super) work: Vec<Work>,
    pub(super) mail: Mail,
    /// Seconds spent waiting for the cards.
    pub(super) waited: Cell<f64>,
    /// Whole-state transfers so far: (downloads, uploads).
    pub(super) transfers: (usize, usize),
    pub(super) left_out: LeftOut,
}

impl BlockedTree {
    /// The tree `r` (fields, time, layout, time history) on `cards`.
    pub fn new(r: &RefinedTree, cards: Vec<Gpu>, options: Options) -> Result<Self, String> {
        Self::on(r, cards, options, None)
    }

    /// The same with the cards' `speeds` given (else: equal for cards of the same name, or timed).
    pub(super) fn on(r: &RefinedTree, cards: Vec<Gpu>, options: Options, speeds: Option<Vec<f64>>) -> Result<Self, String> {
        let g0 = &r.levels[0][0].grid;
        let nf = g0.raw().len() / g0.n().pow(3);
        let z4c = match g0.matter().and_then(builtin_gpu_matter) {
            Some(m) => z4c_source(&m.cuda_source(), m.field_names().len()),
            None if nf == Z4C_FIELDS || g0.has_maxwell() => default_z4c_source(),
            None => return Err("several cards evolve vacuum and the built-in fields; this run's matter is another".into()),
        };
        if g0.boundary() == Z4cBoundary::Periodic {
            return Err("several cards evolve a radiative grid; this one is periodic".into());
        }
        if cards.is_empty() {
            return Err("no card given".into());
        }
        let cards = cards.into_iter().map(|g| Card::new(g, &z4c)).collect::<Result<Vec<_>, _>>()?;
        let speeds = match speeds {
            Some(s) => s,
            None if cards.iter().all(|c| c.name == cards[0].name) => vec![1.0; cards.len()],
            None => super::stage::speeds(&cards, nf)?,
        };
        let mail = Mail::new(&cards, nf)?;
        let mut me = Self { t: 0.0, nf, newrad: g0.radpower().is_some(), options, speeds, cards, levels: Vec::new(), work: Vec::new(), mail, waited: Cell::new(0.0), transfers: (0, 0), left_out: LeftOut::Nothing };
        me.upload_from(r)?;
        Ok(me)
    }

    /// Replace everything by `r`'s state and layout.
    pub fn upload_from(&mut self, r: &RefinedTree) -> Result<(), String> {
        self.synchronize()?;
        self.levels.clear();
        self.work.clear();
        self.mail = Mail::new(&self.cards, self.nf)?;
        let mut plans: Vec<LevelPlan> = Vec::new();
        for level in &r.levels {
            let boxes: Vec<BoxAt> = level.iter().map(|b| BoxAt { n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect();
            plans.push(LevelPlan::new(boxes, !plans.is_empty(), &self.options, &self.speeds));
        }
        for (l, plan) in plans.iter().enumerate() {
            let level = self.new_level(r, l, plan, l.checked_sub(1).map(|up| &plans[up]))?;
            self.levels.push(level);
        }
        let most = |of: &dyn Fn(&Level, usize) -> usize, c: usize| self.nf * self.levels.iter().map(|l| of(l, c)).max().unwrap_or(0);
        let on = |l: &Level, c: usize, of: &dyn Fn(&Block) -> usize| l.blocks.iter().filter(|b| b.spot.card == c).map(of).sum::<usize>();
        let stored = |b: &Block| b.spot.stored.points();
        let work = |(c, card): (usize, &Card)| {
            let zeros = |len: usize| card.zeros(len.max(1), "the stages of a step");
            let childless = |l: &Level, c: usize| on(l, c, &|b| if l.has_children[b.spot.bx] { 0 } else { stored(b) });
            // (blocks without children come first in the stage arrays)
            Ok(Work { stage: [zeros(most(&|l, c| on(l, c, &stored), c))?, zeros(most(&childless, c))?], sums: zeros(most(&|l, c| on(l, c, &|b| b.pieces.iter().map(|p| p.0.points()).sum()), c))? })
        };
        self.work = self.cards.iter().enumerate().map(work).collect::<Result<_, String>>()?;
        self.fit_mail()?;
        self.t = r.t;
        self.transfers.1 += 1;
        Ok(())
    }

    fn new_level(&self, r: &RefinedTree, l: usize, plan: &LevelPlan, up: Option<&LevelPlan>) -> Result<Level, String> {
        let children = |i: usize| r.levels.get(l + 1).into_iter().flatten().enumerate().filter(move |(_, c)| c.parent == i).map(|(c, _)| c);
        let has_children: Vec<bool> = (0..plan.boxes.len()).map(|i| children(i).next().is_some()).collect();
        let grid = |i: usize| &r.levels[l][i].grid;
        let newrad = if l == 0 { grid(0).radpower().map(|pw| newrad_weights(grid(0).n(), grid(0).h(), pw)) } else { None };
        // the children's time history is this box's state one step ago
        let mut history = Vec::new();
        for i in 0..plan.boxes.len() {
            let mut all = children(i).filter_map(|c| r.older(l + 1, c));
            let first = all.next();
            if all.any(|o| first.is_some_and(|f| f.iter().zip(o).any(|(a, b)| a.to_bits() != b.to_bits()))) {
                return Err(format!("level {}: children of box {i} with different time histories", l + 1));
            }
            history.push(first);
        }
        let what = format!("level {}", l + 1);
        let mut blocks = Vec::new();
        let mut in_sums = vec![0; self.cards.len()];
        // in the stage arrays: per card, the boxes without children first
        let mut in_stage = vec![0; plan.spots.len()];
        let mut next = vec![0; self.cards.len()];
        for children in [false, true] {
            for (at, s) in in_stage.iter_mut().zip(&plan.spots).filter(|(_, s)| has_children[s.bx] == children) {
                *at = next[s.card];
                next[s.card] += s.stored.points();
            }
        }
        for (b, (s, &in_stage)) in plan.spots.iter().zip(&in_stage).enumerate() {
            let card = &self.cards[s.card];
            let n = plan.boxes[s.bx].n;
            let len = self.nf * s.stored.points();
            let cut = plan.pieces(b, l > 0);
            let mut points = 0;
            let mut pieces = Vec::new();
            for &p in cut.iter() {
                pieces.push((p, points));
                points += p.points();
            }
            let state = |raw: &[f64]| card.numbers(&block_state(raw, n, self.nf, s), &what);
            let weights: Vec<f64> = newrad.as_ref().map_or(vec![0.0], |w| pieces.iter().flat_map(|p| p.0.iter()).map(|i| w[(i[0] * n + i[1]) * n + i[2]]).collect());
            blocks.push(Block {
                spot: *s,
                u: state(grid(s.bx).raw())?,
                old: match history[s.bx] {
                    Some(o) => state(o)?,
                    None => card.zeros(if has_children[s.bx] { len } else { 1 }, &what)?,
                },
                pieces,
                has_inner: cut.inner.is_some(),
                in_stage,
                in_sums: in_sums[s.card],
                w: card.numbers(&weights, &what)?,
                band: None,
            });
            in_sums[s.card] += points;
        }
        let card = plan.cards();
        let mut level = Level {
            halos: Post::new(&self.cards, &plan.halos(), &card, &card, self.nf, &what)?,
            patches: None,
            restriction: None,
            has_children,
            has_older: (0..plan.boxes.len()).map(|i| r.older(l, i).is_some()).collect(),
            plan: plan.clone(),
            blocks,
        };
        if let Some(up) = up {
            self.join_parent(&mut level, up, &what)?;
        }
        Ok(level)
    }

    /// The band stencils and patches of `level`'s blocks in their parents, and the routes between the two levels
    /// (`what`: the level, for errors).
    pub(super) fn join_parent(&self, level: &mut Level, up: &LevelPlan, what: &str) -> Result<(), String> {
        // the old ones go first
        (level.patches, level.restriction) = (None, None);
        level.blocks.iter_mut().for_each(|b| b.band = None);
        let mut copies: Vec<Copy> = Vec::new();
        for (b, block) in level.blocks.iter_mut().enumerate() {
            let (bx, card) = (&level.plan.boxes[block.spot.bx], &self.cards[block.spot.card]);
            let interior = bx.interior();
            let found = Interpolation::new(&level.plan, up, &block.spot, false, |i| !interior.contains(i)).map_err(|e| format!("box at {:?}: {e}", bx.origin))?;
            let Some(ip) = found else { continue };
            copies.extend(ip.copies(up, bx.parent, b));
            let patch = || card.zeros(self.nf * ip.patch.points(), what);
            block.band = Some(Band { from: FromParent::new(card, &ip, what)?, old: patch()?, new: patch()?, older: patch()? });
        }
        let (own, above) = (level.plan.cards(), up.cards());
        level.patches = Some(Post::new(&self.cards, &copies, &above, &own, self.nf, what)?);
        level.restriction = Some(Post::new(&self.cards, &level.plan.restriction(up), &own, &above, self.nf, what)?);
        Ok(())
    }

    /// Room in the mail for the largest exchange of any level; the cards must have finished with it.
    pub(super) fn fit_mail(&mut self) -> Result<(), String> {
        let posts = |l: &Level, c: usize| [Some(&l.halos), l.patches.as_ref(), l.restriction.as_ref()].into_iter().flatten().map(|p| p.slots[c]).max().unwrap_or(0);
        let slots: Vec<usize> = (0..self.cards.len()).map(|c| self.levels.iter().map(|l| posts(l, c)).max().unwrap_or(0)).collect();
        self.mail.fit(&self.cards, &slots)
    }

    /// One step of the coarsest level by dt, as `RefinedTree::step`.
    pub fn step(&mut self, dt: f64, p: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        self.advance(0, dt, p, eps_ko, 0.0, 0.0)?;
        self.t += dt;
        Ok(())
    }

    /// `RefinedTree::advance` for every box of level l at once (boxes of a level only read their parents): one step by
    /// dt, starting at fraction s0 of the parent's step and ds of it long, then the finer levels' two half steps.
    fn advance(&mut self, l: usize, dt: f64, p: &Z4cParams, eps_ko: f64, s0: f64, ds: f64) -> Result<(), String> {
        use RkStage::{First, Last, Middle};
        let has_finer = l + 1 < self.levels.len();
        if has_finer {
            self.gather(l + 1, Patch::Older)?;
            self.keep_old(l);
            self.gather(l + 1, Patch::Old)?;
        }
        for (k, (stage, c_out, c_acc, frac)) in [(First, 0.5 * dt, 0.0, 0.5), (Middle, 0.5 * dt, 2.0, 0.5), (Middle, dt, 2.0, 1.0), (Last, dt / 6.0, 1.0, 1.0)].into_iter().enumerate() {
            let numbers = Numbers { p, eps_ko, stage, c_out, c_acc };
            self.send_halos(l, k)?;
            self.stage(l, k, false, &numbers)?;
            self.receive_halos(l, k)?;
            self.stage(l, k, true, &numbers)?;
            if l > 0 {
                self.fill_bands(l, k, s0 + frac * ds)?;
            }
        }
        self.end_step(l)?;
        if has_finer {
            if self.left_out != LeftOut::PatchAfter {
                self.gather(l + 1, Patch::New)?;
            }
            let restrict_after = if self.left_out == LeftOut::EarlyRestriction { 0 } else { 1 };
            for half in 0..2 {
                self.advance(l + 1, 0.5 * dt, p, eps_ko, 0.5 * half as f64, 0.5)?;
                if half == restrict_after {
                    self.restrict(l + 1)?;
                }
            }
            self.levels[l + 1].has_older.fill(true);
        }
        Ok(())
    }

    /// Keep the states of level l's boxes before their step, for their children; the step starts from there.
    pub(super) fn keep_old(&mut self, l: usize) {
        let Level { blocks, has_children, .. } = &mut self.levels[l];
        for b in blocks.iter_mut().filter(|b| has_children[b.spot.bx]) {
            std::mem::swap(&mut b.u, &mut b.old);
        }
    }

    /// The boxes without children end their step in the second stage array: back to their state.
    pub(super) fn end_step(&mut self, l: usize) -> Result<(), String> {
        let Level { blocks, has_children, .. } = &mut self.levels[l];
        for b in blocks.iter_mut().filter(|b| !has_children[b.spot.bx]) {
            let c = b.spot.card;
            let last = self.work[c].stage(1, b, self.nf);
            self.cards[c].gpu.stream.memcpy_dtod(&last, &mut b.u).map_err(err)?;
        }
        Ok(())
    }

    /// Send the halos of the states that stage k of level l reads, and fill those that come from the same card.
    pub(super) fn send_halos(&mut self, l: usize, k: usize) -> Result<(), String> {
        if self.left_out == LeftOut::Halos(l) {
            return Ok(());
        }
        let (Level { blocks, halos, has_children, .. }, work, nf) = (&mut self.levels[l], &mut self.work, self.nf);
        let read = blocks.iter().map(|b| match flow(has_children[b.spot.bx], k).0 {
            At::State => b.u.as_view(),
            At::Old => b.old.as_view(),
            At::Stage(k) => work[b.spot.card].stage(k, b, nf),
        });
        halos.send(&self.cards, &mut self.mail, read, self.left_out)?;
        for (i, b) in blocks.iter_mut().enumerate() {
            let state = flow(has_children[b.spot.bx], k).0;
            halos.deliver_near(&self.cards, &self.mail, i, &mut b.halo_of(state, work, nf))?;
        }
        Ok(())
    }

    /// Fill the halos that come from other cards.
    pub(super) fn receive_halos(&mut self, l: usize, k: usize) -> Result<(), String> {
        if self.left_out == LeftOut::Halos(l) {
            return Ok(());
        }
        let (Level { blocks, halos, has_children, .. }, work, nf) = (&mut self.levels[l], &mut self.work, self.nf);
        for (i, b) in blocks.iter_mut().enumerate() {
            let state = flow(has_children[b.spot.bx], k).0;
            halos.deliver_far(&self.cards, &mut self.mail, i, &mut b.halo_of(state, work, nf), self.left_out)?;
        }
        Ok(())
    }

    /// A state of level l − 1 into the patches of level l.
    pub(super) fn gather(&mut self, l: usize, which: Patch) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(l);
        let level = &mut below[0];
        if matches!(which, Patch::Older) && !level.has_older.contains(&true) {
            return Ok(());
        }
        let post = level.patches.as_ref().expect("a refined level");
        // (the start state of the step that begins has already become `old`)
        let now = matches!(which, Patch::New);
        post.send(&self.cards, &mut self.mail, above[l - 1].blocks.iter().map(|b| if now { b.u.as_view() } else { b.old.as_view() }), self.left_out)?;
        for (i, b) in level.blocks.iter_mut().enumerate() {
            let Some(band) = b.band.as_mut() else { continue };
            let patch = match which {
                Patch::Older => &mut band.older,
                Patch::Old => &mut band.old,
                Patch::New => &mut band.new,
            };
            post.deliver(&self.cards, &mut self.mail, i, &mut patch.as_view_mut(), self.left_out)?;
        }
        Ok(())
    }

    /// `Refined::restrict` of every box of level l into its parent.
    pub(super) fn restrict(&mut self, l: usize) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(l);
        let post = below[0].restriction.as_ref().expect("a refined level");
        post.send(&self.cards, &mut self.mail, below[0].blocks.iter().map(|b| b.u.as_view()), self.left_out)?;
        above[l - 1].blocks.iter_mut().enumerate().try_for_each(|(i, b)| post.deliver(&self.cards, &mut self.mail, i, &mut b.u.as_view_mut(), self.left_out))
    }

    /// `Refined::fill_band` of every box of level l at fraction s of the parent's step, in the states stage k wrote.
    pub(super) fn fill_bands(&mut self, l: usize, k: usize, s: f64) -> Result<(), String> {
        let Level { blocks: all, has_older, has_children, plan, .. } = &mut self.levels[l];
        for b in all.iter_mut() {
            let (c, written) = (b.spot.card, flow(has_children[b.spot.bx], k).1);
            let Some(band) = &b.band else { continue };
            let mut u = match written {
                At::Stage(k) => self.work[c].stage_mut(k, b, self.nf),
                _ => b.u.as_view_mut(),
            };
            let (old, new) = if self.left_out == LeftOut::PatchesExchanged { (&band.new, &band.old) } else { (&band.old, &band.new) };
            let has = has_older[b.spot.bx];
            let (w_older, w_old, w_new) = band_weights(has, s);
            let (has, m, nf, n) = (has as i32, band.from.points as i32, self.nf as i32, plan.boxes[b.spot.bx].n as i32);
            let card = &self.cards[c];
            let place = [place(&b.spot.stored), place(&band.from.patch)];
            let mut k = card.gpu.stream.launch_builder(&card.fill_band);
            k.arg(&mut u).arg(old).arg(new).arg(&band.older).arg(&band.from.at).arg(&band.from.base).arg(&band.from.weights);
            k.arg(&has).arg(&w_older).arg(&w_old).arg(&w_new).arg(&m).arg(&nf).arg(&n);
            for v in place.iter().flatten() {
                k.arg(v);
            }
            unsafe { k.launch(blocks(band.from.points * self.nf)) }.map_err(err)?;
        }
        Ok(())
    }

    /// Fused stage k of level l, with the arithmetic of `GpuZ4c::rk4_stage`; on a refined level at the interior points only.
    /// First the inner pieces of every block, then (`border`) the others.
    pub(super) fn stage(&mut self, l: usize, k: usize, border: bool, numbers: &Numbers) -> Result<(), String> {
        let (nf, newrad, early) = (self.nf, self.newrad, self.left_out == LeftOut::BorderEarly);
        let Level { plan, blocks, has_children, .. } = &mut self.levels[l];
        for b in blocks.iter_mut() {
            let (card, bx, children) = (&self.cards[b.spot.card], &plan.boxes[b.spot.bx], has_children[b.spot.bx]);
            let Work { stage: [first, second], sums } = &mut self.work[b.spot.card];
            let mine = Work::range(b, nf);
            // as in `flow`: what the stage reads, the step's start state, and what it writes
            let (y, second) = if children { (b.old.as_view(), b.u.as_view_mut()) } else { (b.u.as_view(), second.slice_mut(mine.clone())) };
            let first = first.slice_mut(mine);
            let (read, mut out) = if k.is_multiple_of(2) { (second, first) } else { (first, second) };
            let x = if k == 0 { &y } else { &read.as_view() };
            if !border {
                // only the pieces are written: an emulated halo or band read before it is filled is NaN
                spoil(card, &mut out);
            }
            let inner = if early { b.pieces.len() } else { b.has_inner as usize };
            for &(points, before) in if border { &b.pieces[inner..] } else { &b.pieces[..inner] } {
                let sums = &mut sums.slice_mut((b.in_sums + before) * nf..(b.in_sums + before + points.points()) * nf);
                let weights = if newrad && l == 0 { b.w.slice(before..before + points.points()) } else { b.w.as_view() };
                let launch = Launch { stored: &b.spot.stored, points: &points, bx, nf, newrad, threads: 128 };
                launch.run(card, numbers, x, &y, &mut out, sums, &weights)?;
            }
        }
        Ok(())
    }

    /// Wait until every card has finished.
    pub fn synchronize(&self) -> Result<(), String> {
        let t = Instant::now();
        let done = self.cards.iter().try_for_each(|c| c.synchronize());
        self.waited.set(self.waited.get() + t.elapsed().as_secs_f64());
        done
    }

    /// The `fields` of one state of box (l, i) from its blocks' own points, point-major as `Z4cGrid::raw`.
    pub(super) fn download_box(&self, l: usize, i: usize, of: impl Fn(&Block) -> &CudaSlice<f64>, fields: Range<usize>, out: &mut [f64]) -> Result<(), String> {
        let n = self.levels[l].plan.boxes[i].n;
        for b in self.levels[l].blocks.iter().filter(|b| b.spot.bx == i) {
            let npts = b.spot.stored.points();
            let v = self.cards[b.spot.card].gpu.stream.clone_dtoh(&of(b).slice(fields.start * npts..fields.end * npts)).map_err(err)?;
            for i in b.spot.own.iter() {
                let (p, q) = ((i[0] * n + i[1]) * n + i[2], b.spot.stored.index(i));
                for f in fields.clone() {
                    out[p * self.nf + f] = v[(f - fields.start) * npts + q];
                }
            }
        }
        Ok(())
    }

    /// Copy the state into `r` (fields, time, time history), which has the same layout.
    pub fn download_into(&mut self, r: &mut RefinedTree) -> Result<(), String> {
        self.download_state(r)?;
        self.download_history(r)
    }

    /// The same without the time history.
    pub fn download_state(&mut self, r: &mut RefinedTree) -> Result<(), String> {
        for l in 0..self.levels.len() {
            for i in 0..self.levels[l].plan.boxes.len() {
                self.download_box(l, i, |b| &b.u, 0..self.nf, r.levels[l][i].grid.raw_mut())?;
            }
        }
        r.t = self.t;
        self.transfers.0 += 1;
        Ok(())
    }

    /// The time histories into `r`.
    pub fn download_history(&mut self, r: &mut RefinedTree) -> Result<(), String> {
        for l in 1..self.levels.len() {
            for i in 0..self.levels[l].plan.boxes.len() {
                let older = if self.levels[l].has_older[i] {
                    let parent = self.levels[l].plan.boxes[i].parent;
                    let mut v = vec![0.0; self.nf * self.levels[l - 1].plan.boxes[parent].n.pow(3)];
                    self.download_box(l - 1, parent, |b| &b.old, 0..self.nf, &mut v)?;
                    Some(v)
                } else {
                    None
                };
                r.set_older(l, i, older);
            }
        }
        Ok(())
    }

    /// The shift at the points that `r.try_track` reads for each of `points`, into `r`.
    pub fn download_shift_near(&mut self, r: &mut RefinedTree, points: &[[f64; 3]]) -> Result<(), String> {
        const SHIFT: usize = 3;
        // in emulation, everything else is NaN: the run must not read it
        #[cfg(all(feature = "emulate", not(feature = "hip")))]
        r.levels.iter_mut().flatten().for_each(|b| b.grid.raw_mut().chunks_mut(self.nf).for_each(|v| v[Z_BETA..Z_BETA + SHIFT].fill(f64::NAN)));
        let (mut parts, mut slots) = (Vec::new(), vec![0; self.cards.len()]);
        for (l, i, lo) in points.iter().filter_map(|&x| r.stencil_at(x)) {
            let stencil = Brick { lo, hi: lo.map(|v| v + 4) };
            for (b, block) in self.levels[l].blocks.iter().enumerate().filter(|(_, b)| b.spot.bx == i) {
                let part = block.spot.own.common(&stencil);
                if part.points() > 0 {
                    parts.push((l, i, b, part, slots[block.spot.card]));
                    slots[block.spot.card] += part.points();
                }
            }
        }
        // through the mail, whose places here hold one value
        if self.mail.buffers.iter().zip(&slots).any(|(m, &s)| m.len() < SHIFT * s) {
            self.synchronize()?;
            self.mail.fit(&self.cards, &slots)?;
        }
        self.mail.open(&self.cards, self.left_out)?;
        for &(l, _, b, part, slot) in &parts {
            let (b, size) = (&self.levels[l].blocks[b], part.size());
            let (c, npts) = (b.spot.card, b.spot.stored.points());
            let to = &mut self.mail.buffers[c].slice_mut(SHIFT * slot..SHIFT * (slot + part.points()));
            bricks::launch(&self.cards[c], to, bricks::Place::dense(size), &b.u.slice(Z_BETA * npts..(Z_BETA + SHIFT) * npts), bricks::Place::stored(&b.spot.stored, part.lo), size, SHIFT)?;
        }
        let mut read = Vec::new();
        for ((card, mail), &s) in self.cards.iter().zip(&self.mail.buffers).zip(&slots) {
            read.push(if s > 0 { card.gpu.stream.clone_dtoh(&mail.slice(0..SHIFT * s)).map_err(err)? } else { Vec::new() });
        }
        for (l, i, b, part, slot) in parts {
            let v = &read[self.levels[l].blocks[b].spot.card][SHIFT * slot..];
            let g = &mut r.levels[l][i].grid;
            let n = g.n();
            for p in part.iter() {
                for f in 0..SHIFT {
                    g.raw_mut()[((p[0] * n + p[1]) * n + p[2]) * self.nf + Z_BETA + f] = v[f * part.points() + part.index(p)];
                }
            }
        }
        Ok(())
    }
}

impl Drop for BlockedTree {
    /// A card may still be copying from another card's mail.
    fn drop(&mut self) {
        let _ = self.synchronize();
    }
}

/// A brick as the kernels take it: its first point and its size.
pub(super) fn place(b: &Brick) -> [i32; 6] {
    let (lo, size) = (b.lo, b.size());
    std::array::from_fn(|k| if k < 3 { lo[k] } else { size[k - 3] } as i32)
}

/// A block's state from its box's (point-major, n points per side): field-major on the stored brick, its halo NaN
/// until the first exchange.
fn block_state(raw: &[f64], n: usize, nf: usize, s: &Spot) -> Vec<f64> {
    let npts = s.stored.points();
    let mut v = vec![f64::NAN; nf * npts];
    for i in s.own.iter() {
        let (p, q) = ((i[0] * n + i[1]) * n + i[2], s.stored.index(i));
        for f in 0..nf {
            v[f * npts + q] = raw[p * nf + f];
        }
    }
    v
}
