//! [`BlockedTree`]: a vacuum refinement tree (or one grid) in blocks on several cards.

use super::cuts::{along_curve, Assign, Brick};
use super::layout::{BoxAt, Interpolation, LevelPlan, Spot};
use super::route::{Copy, Post};
use super::{err, Card, LeftOut};
use crate::device::{CudaSlice, LaunchConfig, PushKernelArg};
use crate::refine_tree::band_weights;
use crate::{blocks, builtin_gpu_matter, default_z4c_source, gauge_flags, kernel_numbers, newrad_weights, z4c_source, Gpu, RkStage, BAND};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use numerical_relativity::spacetime::z4c_grid::Z4cBoundary;
use std::ops::Range;

/// How boxes are cut and spread.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// About this many points per side of a block; None: chosen ([`LevelPlan::block_points`]).
    pub block_points: Option<usize>,
    pub assign: Assign,
}

impl Default for Options {
    fn default() -> Self {
        Self { block_points: None, assign: along_curve }
    }
}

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
    /// The state (halos are filled before every stage), the next stage, the state at the step's start and the sum of
    /// the right-hand sides, as in `GpuZ4c::rk4_stage`.
    pub u: CudaSlice<f64>,
    pub r: CudaSlice<f64>,
    y0: CudaSlice<f64>,
    acc: CudaSlice<f64>,
    /// The state before the box's last step, if the box has children (one value otherwise): their time history.
    old: CudaSlice<f64>,
    /// NewRad weights of the own points (one value without NewRad).
    w: CudaSlice<f64>,
    band: Option<Band>,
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

impl Block {
    /// In emulation, what is not written to the next state is NaN (on a card: whatever was there).
    #[allow(unused_variables)]
    pub fn spoil_next(&mut self, card: &Card) {
        #[cfg(all(feature = "emulate", not(feature = "hip")))]
        card.gpu.stream.poison(&mut self.r);
    }
}

/// Which of the parent's states travels to the patches.
#[derive(Clone, Copy, Debug)]
enum Patch {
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
    pub(super) cards: Vec<Card>,
    pub(super) levels: Vec<Level>,
    /// Whole-state transfers so far: (downloads, uploads).
    pub(super) transfers: (usize, usize),
    pub(super) left_out: LeftOut,
}

impl BlockedTree {
    /// The tree `r` (fields, time, layout, time history) on `cards`.
    pub fn new(r: &RefinedTree, cards: Vec<Gpu>, options: Options) -> Result<Self, String> {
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
        let mut me = Self { t: 0.0, nf, newrad: g0.radpower().is_some(), options, cards, levels: Vec::new(), transfers: (0, 0), left_out: LeftOut::Nothing };
        me.upload_from(r)?;
        Ok(me)
    }

    /// Replace everything by `r`'s state and layout.
    pub fn upload_from(&mut self, r: &RefinedTree) -> Result<(), String> {
        self.synchronize()?;
        self.levels.clear();
        let mut plans: Vec<LevelPlan> = Vec::new();
        for level in &r.levels {
            let boxes: Vec<BoxAt> = level.iter().map(|b| BoxAt { n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect();
            plans.push(LevelPlan::new(boxes, self.options.block_points, self.options.assign, self.cards.len()));
        }
        for (l, plan) in plans.iter().enumerate() {
            let level = self.new_level(r, l, plan, l.checked_sub(1).map(|up| &plans[up]))?;
            self.levels.push(level);
        }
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
        for s in &plan.spots {
            let card = &self.cards[s.card];
            let n = plan.boxes[s.bx].n;
            let len = self.nf * s.stored.points();
            let zeros = |len: usize| card.zeros(len, &what);
            let state = |raw: &[f64]| card.numbers(&block_state(raw, n, self.nf, s), &what);
            let weights: Vec<f64> = newrad.as_ref().map_or(vec![0.0], |w| s.own.iter().map(|i| w[(i[0] * n + i[1]) * n + i[2]]).collect());
            blocks.push(Block {
                spot: *s,
                u: state(grid(s.bx).raw())?,
                r: zeros(len)?,
                y0: zeros(len)?,
                acc: zeros(len)?,
                old: match history[s.bx] {
                    Some(o) => state(o)?,
                    None => zeros(if has_children[s.bx] { len } else { 1 })?,
                },
                w: card.numbers(&weights, &what)?,
                band: None,
            });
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
        let mut copies: Vec<Copy> = Vec::new();
        for (b, block) in level.blocks.iter_mut().enumerate() {
            let (bx, card) = (&level.plan.boxes[block.spot.bx], &self.cards[block.spot.card]);
            let interior = bx.interior();
            let found = Interpolation::new(&level.plan, up, &block.spot, false, |i| !interior.contains(i)).map_err(|e| format!("box at {:?}: {e}", bx.origin))?;
            block.band = None;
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
            self.keep_old(l)?;
            self.gather(l + 1, Patch::Old)?;
        }
        for (stage, c_out, c_acc, frac) in [(First, 0.5 * dt, 0.0, 0.5), (Middle, 0.5 * dt, 2.0, 0.5), (Middle, dt, 2.0, 1.0), (Last, dt / 6.0, 1.0, 1.0)] {
            self.exchange_halos(l)?;
            for b in 0..self.levels[l].blocks.len() {
                self.stage(l, b, stage, c_out, c_acc, p, eps_ko)?;
            }
            if l > 0 {
                self.fill_bands(l, s0 + frac * ds)?;
            }
        }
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

    /// The states of level l's boxes before their step, for their children.
    fn keep_old(&mut self, l: usize) -> Result<(), String> {
        let Level { blocks, has_children, .. } = &mut self.levels[l];
        for b in blocks.iter_mut().filter(|b| has_children[b.spot.bx]) {
            self.cards[b.spot.card].gpu.stream.memcpy_dtod(&b.u, &mut b.old).map_err(err)?;
        }
        Ok(())
    }

    fn exchange_halos(&mut self, l: usize) -> Result<(), String> {
        if self.left_out == LeftOut::Halos(l) {
            return Ok(());
        }
        let Level { blocks, halos, .. } = &mut self.levels[l];
        halos.send(&self.cards, blocks.iter().map(|b| &b.u), self.left_out)?;
        halos.deliver(&self.cards, blocks.iter_mut().map(|b| Some(&mut b.u)))
    }

    /// A state of level l − 1 into the patches of level l.
    fn gather<'a>(&'a mut self, l: usize, which: Patch) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(l);
        let level = &mut below[0];
        if matches!(which, Patch::Older) && !level.has_older.contains(&true) {
            return Ok(());
        }
        let post = level.patches.as_mut().expect("a refined level");
        post.send(&self.cards, above[l - 1].blocks.iter().map(|b| if matches!(which, Patch::Older) { &b.old } else { &b.u }), self.left_out)?;
        let patch = |b: &'a mut Block| {
            let band = b.band.as_mut()?;
            Some(match which {
                Patch::Older => &mut band.older,
                Patch::Old => &mut band.old,
                Patch::New => &mut band.new,
            })
        };
        post.deliver(&self.cards, level.blocks.iter_mut().map(patch))
    }

    /// `Refined::restrict` of every box of level l into its parent.
    fn restrict(&mut self, l: usize) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(l);
        let post = below[0].restriction.as_mut().expect("a refined level");
        post.send(&self.cards, below[0].blocks.iter().map(|b| &b.u), self.left_out)?;
        post.deliver(&self.cards, above[l - 1].blocks.iter_mut().map(|b| Some(&mut b.u)))
    }

    /// `Refined::fill_band` of every box of level l at fraction s of the parent's step.
    fn fill_bands(&mut self, l: usize, s: f64) -> Result<(), String> {
        let Level { blocks: all, has_older, plan, .. } = &mut self.levels[l];
        for b in all.iter_mut() {
            let Some(band) = &b.band else { continue };
            let (old, new) = if self.left_out == LeftOut::PatchesExchanged { (&band.new, &band.old) } else { (&band.old, &band.new) };
            let has = has_older[b.spot.bx];
            let (w_older, w_old, w_new) = band_weights(has, s);
            let (has, m, nf, n) = (has as i32, band.from.points as i32, self.nf as i32, plan.boxes[b.spot.bx].n as i32);
            let card = &self.cards[b.spot.card];
            let mut k = card.gpu.stream.launch_builder(&card.fill_band);
            k.arg(&mut b.u).arg(old).arg(new).arg(&band.older).arg(&band.from.at).arg(&band.from.base).arg(&band.from.weights);
            k.arg(&has).arg(&w_older).arg(&w_old).arg(&w_new).arg(&m).arg(&nf).arg(&n);
            let place = [place(&b.spot.stored), place(&band.from.patch)];
            for v in place.iter().flatten() {
                k.arg(v);
            }
            unsafe { k.launch(blocks(band.from.points * self.nf)) }.map_err(err)?;
        }
        Ok(())
    }

    /// One fused stage of block b of level l, with the buffer swaps of `GpuZ4c::rk4_stage`; on a refined level at the
    /// interior points only.
    #[allow(clippy::too_many_arguments)]
    fn stage(&mut self, l: usize, b: usize, stage: RkStage, c_out: f64, c_acc: f64, p: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        let Level { plan, blocks, .. } = &mut self.levels[l];
        let b = &mut blocks[b];
        let (card, bx) = (&self.cards[b.spot.card], &plan.boxes[b.spot.bx]);
        let interior = b.spot.own.common(&bx.interior());
        let region = if l > 0 { interior } else { b.spot.own };
        let (n, band, nf) = (bx.n as i32, BAND as i32, self.nf as i32);
        let (flags, kn, newrad, st) = (gauge_flags(p), kernel_numbers(p), self.newrad as i32, stage as i32);
        // only the region is written: an emulated halo or band read before it is filled is NaN
        b.spoil_next(card);
        let y = if stage == RkStage::First { &b.u } else { &b.y0 };
        let mut k = card.gpu.stream.launch_builder(if region == interior { &card.stage_inner } else { &card.stage });
        k.arg(&b.u).arg(y).arg(&mut b.r).arg(&mut b.acc).arg(&b.w);
        let place = [place(&b.spot.stored), place(&region)];
        for v in place.iter().flatten() {
            k.arg(v);
        }
        k.arg(&n).arg(&band).arg(&nf).arg(&bx.h).arg(&eps_ko);
        k.arg(&kn[0]).arg(&kn[1]).arg(&kn[2]).arg(&kn[3]);
        k.arg(&flags[0]).arg(&flags[1]).arg(&flags[2]).arg(&newrad);
        k.arg(&st).arg(&c_out).arg(&c_acc);
        let cfg = LaunchConfig { grid_dim: (region.points().div_ceil(128) as u32, 1, 1), block_dim: (128, 1, 1), shared_mem_bytes: 0 };
        unsafe { k.launch(cfg) }.map_err(err)?;
        drop(k);
        if stage == RkStage::First {
            std::mem::swap(&mut b.u, &mut b.y0);
        }
        std::mem::swap(&mut b.u, &mut b.r);
        Ok(())
    }

    /// Wait until every card has finished.
    pub fn synchronize(&self) -> Result<(), String> {
        self.cards.iter().try_for_each(|c| c.gpu.stream.synchronize().map_err(err))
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
        for l in 0..self.levels.len() {
            for i in 0..self.levels[l].plan.boxes.len() {
                self.download_box(l, i, |b| &b.u, 0..self.nf, r.levels[l][i].grid.raw_mut())?;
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
        r.t = self.t;
        self.transfers.0 += 1;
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
