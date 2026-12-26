//! [`BlockedPeriodic`]: a periodic box (a cosmological run's universe) in blocks on several cards.
//!
//! Indices are those of the box padded by [`GHOST`] layers, as in [`crate::cosmology::GpuPeriodic`]: the points [3, n + 3) are cut
//! and owned, and every block stores 3 more on all sides. A halo beyond a face of the box holds the points of the opposite side,
//! so a block may be its own neighbour. A step needs no sum over the box: the cosmological lapse depends on time only.

use super::cuts::{Brick, HALO};
use super::here::Here;
use super::layout::{border, BoxAt, LevelPlan, Options, Pieces, Spot};
use super::link::{Tag, What};
use super::machine::{Layer, Machine};
use super::memory::Traffic;
use super::route::{Copy, Mail, Post, Room};
use super::tree::{place, spoil};
use super::{err, measure, planner, run, stage, Card, Copies, Copying, LeftOut};
use crate::cosmology::{block_source, GHOST};
use crate::device::{CudaFunction, CudaSlice, LaunchConfig, PushKernelArg};
use crate::{Gpu, RkStage};
use numerical_relativity::spacetime::cosmology::{CosmoEvolver, CosmoGauge, CosmoStepper, COSMO_FIELDS};
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};

const _: () = assert!(GHOST == HALO);

/// The kernels of a periodic box in blocks, for [`super::blocks_source`].
pub(crate) fn kernels_source() -> String {
    format!("{}\n{}", block_source(), include_str!("periodic.cu"))
}

/// Values of the primitive state (the fluid's density and velocity).
const PRIMITIVES: usize = 4;

/// The blocks of a periodic box.
#[derive(Clone, Debug)]
pub struct PeriodicPlan {
    /// Points per side of the box, without ghost layers.
    pub n: usize,
    /// The blocks, in indices of the padded box.
    pub spots: Vec<Spot>,
    /// Whether blocks next to another card's are computed in pieces.
    pub in_pieces: bool,
}

/// One of the 26 parts of a block's halo.
#[derive(Clone, Copy, Debug)]
pub struct Neighbour {
    /// Where it lies, per axis: below (-1), beside (0), above (1).
    pub direction: [i32; 3],
    pub halo: Brick,
    /// The block that owns its points, at the halo's indices plus `shift`.
    pub from: usize,
    pub shift: [i64; 3],
}

impl Neighbour {
    fn wraps(&self) -> bool {
        self.shift != [0; 3]
    }
}

impl PeriodicPlan {
    /// A box of `n` points per side, cut and spread over the cards of `m` as `options` say. The cuts are those the planner finds for a
    /// box that is not periodic: it leaves out the copies across the box's faces, in time and in memory.
    pub fn new(n: usize, options: &Options, m: &Machine) -> Result<Self, String> {
        if n < HALO {
            return Err(format!("a periodic box needs at least {HALO} points per side, not {n}"));
        }
        let (m, boxes) = (&m.without_boundary(), [vec![BoxAt { join: Default::default(), n, h: 1.0, origin: [0.0; 3], parent: 0 }]]);
        // (one that fits no card is refused by its own bytes)
        let mut levels = planner::plan(&boxes, options, m, false).map_or_else(|_| planner::quickest(&boxes, options, m), |p| p.levels);
        let plan: LevelPlan = levels.swap_remove(0);
        let padded = |s: &Spot| {
            let own = Brick { lo: s.own.lo.map(|v| v + GHOST), hi: s.own.hi.map(|v| v + GHOST) };
            Spot { own, stored: Brick { lo: own.lo.map(|v| v - HALO), hi: own.hi.map(|v| v + HALO) }, ..*s }
        };
        Ok(Self { n, spots: plan.spots.iter().map(padded).collect(), in_pieces: plan.in_pieces })
    }

    /// The parts of block `b`'s halo. Each lies in one block, since cuts go through the whole box and no block is thinner than
    /// the halo.
    pub fn neighbours(&self, b: usize) -> impl Iterator<Item = Neighbour> + '_ {
        let Spot { own, stored, .. } = self.spots[b];
        let (first, end, n) = (GHOST, self.n + GHOST, self.n as i64);
        let directions = (0..27).map(|k| [k / 9 - 1, k / 3 % 3 - 1, k % 3 - 1]).filter(|d| *d != [0; 3]);
        directions.map(move |direction| {
            let axis = |a: usize| match direction[a] {
                -1 => (stored.lo[a], own.lo[a], if own.lo[a] == first { n } else { 0 }),
                0 => (own.lo[a], own.hi[a], 0),
                _ => (own.hi[a], stored.hi[a], if own.hi[a] == end { -n } else { 0 }),
            };
            let axes: [_; 3] = std::array::from_fn(axis);
            let (halo, shift) = (Brick { lo: axes.map(|x| x.0), hi: axes.map(|x| x.1) }, axes.map(|x| x.2));
            let at = moved(halo.lo, shift);
            let from = self.spots.iter().position(|s| s.own.contains(at)).expect("every point has an owner");
            Neighbour { direction, halo, from, shift }
        })
    }

    /// Every halo point from its owner; without `wrapped`, only those that do not cross a face of the box.
    pub fn halos(&self, wrapped: bool) -> Vec<Copy> {
        let part = |b: usize, p: Neighbour| {
            let (to, from) = (self.spots[b].stored, self.spots[p.from].stored);
            p.halo.iter().map(move |i| Copy { from: p.from, at: from.index(moved(i, p.shift)), to: b, to_at: to.index(i) })
        };
        (0..self.spots.len()).flat_map(|b| self.neighbours(b).filter(|p| wrapped || !p.wraps()).flat_map(move |p| part(b, p))).collect()
    }

    /// What a stage of block `b` computes, before the mail from other cards is there and after it.
    pub fn work(&self, b: usize) -> BlockWork {
        let s = &self.spots[b];
        let cut = border(self.neighbours(b).filter(|p| self.spots[p.from].card != s.card).map(|p| p.direction));
        let pieces = Pieces::new(&s.own, s.own, cut, self.in_pieces);
        if pieces.inner.is_none() {
            return BlockWork { pieces, near: Vec::new(), far: vec![s.stored] };
        }
        // the halo layers behind the border slabs wait, the rest does not
        let (mut near, mut far) = (s.stored, Vec::new());
        for (a, [low, high]) in cut.into_iter().enumerate() {
            if low {
                let mut slab = near;
                (slab.hi[a], near.lo[a]) = (s.own.lo[a], s.own.lo[a]);
                far.push(slab);
            }
            if high {
                let mut slab = near;
                (slab.lo[a], near.hi[a]) = (s.own.hi[a], s.own.hi[a]);
                far.push(slab);
            }
        }
        BlockWork { pieces, near: vec![near], far }
    }

    /// Bytes on each of `cards` cards for `nf` fields: every array [`BlockedPeriodic`] allocates.
    pub fn bytes(&self, nf: usize, cards: usize) -> Vec<u64> {
        let (mut held, mut halos) = (vec![0; cards], Traffic::new(cards));
        for (b, s) in self.spots.iter().enumerate() {
            let stored = s.stored.points();
            held[s.card] += 8 * (nf * (STATES * stored + s.own.points()) + primitives(nf, stored));
            for p in self.neighbours(b) {
                halos.0[self.spots[p.from].card][s.card] += p.halo.points();
            }
        }
        held.iter().enumerate().map(|(c, h)| (h + halos.lists(c) + 8 * (nf * halos.slots(c)).max(1)) as u64).collect()
    }

    fn cards(&self) -> Vec<usize> {
        self.spots.iter().map(|s| s.card).collect()
    }
}

fn moved(i: [usize; 3], shift: [i64; 3]) -> [usize; 3] {
    std::array::from_fn(|a| (i[a] as i64 + shift[a]) as usize)
}

/// The primitive values of a block that stores so many points.
fn primitives(nf: usize, stored: usize) -> usize {
    if nf > Z4C_FIELDS { PRIMITIVES * stored } else { 1 }
}

/// A block's part of a stage.
#[derive(Clone, Debug)]
pub struct BlockWork {
    pub pieces: Pieces,
    /// Where the primitives are computed before the mail from other cards is there, and after it.
    pub near: Vec<Brick>,
    pub far: Vec<Brick>,
}

/// The states of a block: a step's start, and two between its stages; the last stage ends in the third.
const STATES: usize = 3;

/// One block, field-major on its stored brick.
struct Block {
    spot: Spot,
    states: [CudaSlice<f64>; STATES],
    /// The sums of the rates: piece after piece.
    sums: CudaSlice<f64>,
    q: CudaSlice<f64>,
    work: BlockWork,
}

/// Which state stage k reads.
const READ: [usize; 4] = [0, 1, 2, 1];

struct Kernels {
    stage: CudaFunction,
    primitives: CudaFunction,
}

/// A periodic box in blocks on several cards; it steps as [`crate::cosmology::GpuPeriodic`], computationally equivalent to it and to
/// the processor's `CosmoEvolver::step` (with the radiation fluid) or `Z4cGrid::step_rk4` (vacuum).
pub struct BlockedPeriodic {
    nf: usize,
    h: f64,
    params: Z4cParams,
    eps_ko: f64,
    /// The cosmological lapse.
    gauge: Option<CosmoGauge>,
    /// The numbers the blocks are planned with.
    machine: Machine,
    cards: Here<Card>,
    kernels: Vec<Kernels>,
    plan: PeriodicPlan,
    blocks: Vec<Block>,
    halos: Post,
    mail: Mail,
    left_out: LeftOut,
}

/// The equations and numbers of a periodic box.
#[derive(Clone, Copy)]
struct Problem {
    n: usize,
    h: f64,
    nf: usize,
    params: Z4cParams,
    eps_ko: f64,
    gauge: Option<CosmoGauge>,
}

impl BlockedPeriodic {
    /// A cosmological evolver's state on `cards`.
    pub fn cosmology(ev: &CosmoEvolver, cards: Vec<Gpu>, options: Options) -> Result<Self, String> {
        Self::on_cards(ev, cards, options, None)
    }

    /// The same with some numbers of the machine `given` (the others are measured).
    pub(super) fn on_cards(ev: &CosmoEvolver, cards: Vec<Gpu>, options: Options, given: Option<Layer>) -> Result<Self, String> {
        Self::cosmology_on(ev, cards, options, given, LeftOut::Nothing)
    }

    fn cosmology_on(ev: &CosmoEvolver, cards: Vec<Gpu>, options: Options, given: Option<Layer>, left_out: LeftOut) -> Result<Self, String> {
        if ev.exterior.is_some() {
            return Err("the GPU has no FLRW exterior yet (CosmoEvolver::exterior): run on the processor".into());
        }
        let problem = Problem { n: ev.grid.dims()[0], h: ev.grid.h(), nf: COSMO_FIELDS, params: ev.params, eps_ko: ev.eps_ko, gauge: Some(ev.gauge) };
        Self::on(problem, ev.grid.raw(), cards, options, given, left_out)
    }

    /// A vacuum periodic grid (22 fields per point) from point-major data of an n³ box.
    pub fn vacuum(n: usize, h: f64, data: &[f64], params: Z4cParams, eps_ko: f64, cards: Vec<Gpu>, options: Options) -> Result<Self, String> {
        Self::on(Problem { n, h, nf: Z4C_FIELDS, params, eps_ko, gauge: None }, data, cards, options, None, LeftOut::Nothing)
    }

    fn on(p: Problem, data: &[f64], cards: Vec<Gpu>, options: Options, given: Option<Layer>, left_out: LeftOut) -> Result<Self, String> {
        if cards.is_empty() {
            return Err("no card given".into());
        }
        let Problem { n, h, nf, params, eps_ko, gauge } = p;
        let wrong = if left_out == LeftOut::LapseFirst { "#define LAPSE_FIRST\n" } else { "" };
        let source = format!("{wrong}{}", kernels_source());
        let (mut all, mut kernels) = (Vec::new(), Vec::new());
        for gpu in cards {
            let (card, k) = Card::with(gpu, &source, &["cosmo_block_stage", "cosmo_block_prim"])?;
            all.push(card);
            kernels.push(Kernels { stage: k.get("cosmo_block_stage")?, primitives: k.get("cosmo_block_prim")? });
        }
        let names: Vec<_> = all.iter().map(|c| (c.number, c.name.clone())).collect();
        let cards = Card::together(0, all, Copies::asked()?);
        let machine = measure::machine(&cards, &names, nf, given, None)?;
        let plan = PeriodicPlan::new(n, &options, &machine)?;
        planner::check_cards(&plan.bytes(nf, names.len()), &machine)?;
        let what = "the periodic box";
        let on = plan.cards();
        let halos = Post::new(&cards, names.len(), &plan.halos(left_out != LeftOut::Wrapped), &on, &on, nf, what)?;
        let mut mail = Mail::new(&cards, nf, None)?;
        mail.fit(&cards, Room::Halos, &halos.slots)?;
        let block = |(b, s): (usize, &Spot)| {
            let (card, stored) = (&cards[s.card], s.stored.points());
            let zeros = |len| card.zeros(len, what);
            Ok(Block {
                spot: *s,
                states: [card.numbers(&block_state(data, n, nf, s), what)?, zeros(nf * stored)?, zeros(nf * stored)?],
                sums: zeros(nf * s.own.points())?,
                q: zeros(primitives(nf, stored))?,
                work: plan.work(b),
            })
        };
        let blocks = plan.spots.iter().enumerate().map(block).collect::<Result<_, String>>()?;
        Ok(Self { nf, h, params, eps_ko, gauge, machine, cards, kernels, plan, blocks, halos, mail, left_out })
    }

    /// One classical RK4 step from time τ, as `GpuPeriodic::step`.
    pub fn step(&mut self, dt: f64, tau: f64) -> Result<(), String> {
        use RkStage::{First, Last, Middle};
        let (equations, half) = (stage::Equations::new(&self.params, self.eps_ko), tau + 0.5 * dt);
        for (k, (stage, c_out, c_acc, tau)) in [(First, 0.5 * dt, 0.0, tau), (Middle, 0.5 * dt, 2.0, half), (Middle, dt, 2.0, half), (Last, dt / 6.0, 1.0, tau + dt)].into_iter().enumerate() {
            let numbers = stage::Numbers { equations, stage, c_out, c_acc };
            self.halos.send(&self.cards, &mut self.mail, Room::Halos, self.blocks.iter().map(|b| b.states[READ[k]].as_view()), Tag::new(What::Halos, 0, k), self.left_out)?;
            for (i, b) in self.blocks.iter_mut().enumerate() {
                self.halos.deliver_near(&self.cards, &self.mail, Room::Halos, i, &mut b.states[READ[k]].as_view_mut())?;
            }
            self.compute(k, false, &numbers, tau)?;
            for (i, b) in self.blocks.iter_mut().enumerate() {
                self.halos.deliver_far(&self.cards, &mut self.mail, Room::Halos, i, &mut b.states[READ[k]].as_view_mut(), self.left_out)?;
            }
            self.compute(k, true, &numbers, tau)?;
        }
        self.blocks.iter_mut().for_each(|b| b.states.swap(0, 2));
        self.blocks.iter_mut().try_for_each(|b| stage::end_step(&self.cards[b.spot.card], &equations, &mut b.states[0].as_view_mut(), &b.spot))
    }

    /// Stage k at time τ of every block: what needs nothing from another card, then (`late`) the rest.
    fn compute(&mut self, k: usize, late: bool, numbers: &stage::Numbers, tau: f64) -> Result<(), String> {
        let fluid = self.nf > Z4C_FIELDS;
        // (0: no cosmological floor of χ)
        let floor = self.gauge.map_or(0.0, |g| g.chi_floor(tau));
        for b in &mut self.blocks {
            let (card, kernels) = (&self.cards[b.spot.card], &self.kernels[b.spot.card]);
            let [start, first, second] = &mut b.states;
            let (read, out) = if k.is_multiple_of(2) { (second, first) } else { (first, second) };
            let x = if k == 0 { &*start } else { &*read };
            if !late {
                // an emulated halo or primitive read before it is there is NaN
                spoil(card, &mut out.as_view_mut());
                spoil(card, &mut b.q.as_view_mut());
            }
            let (near, far) = (&b.work.near[..], &b.work.far[..]);
            let bricks = match (late, self.left_out) {
                (false, LeftOut::BorderEarly) => [near, far].concat(),
                (false, _) => near.to_vec(),
                (true, LeftOut::BorderEarly | LeftOut::FarPrimitives) => Vec::new(),
                (true, _) => far.to_vec(),
            };
            let stored = place(&b.spot.stored);
            for brick in bricks.iter().filter(|_| fluid) {
                let points = place(brick);
                let mut l = card.gpu.stream.launch_builder(&kernels.primitives);
                l.arg(x).arg(&mut b.q);
                stored.iter().chain(&points).for_each(|v| {
                    l.arg(v);
                });
                l.arg(&floor);
                unsafe { l.launch(threads(brick)) }.map_err(err)?;
            }
            let mut before = 0;
            for (i, piece) in b.work.pieces.iter().enumerate() {
                let len = self.nf * piece.points();
                let sums = &mut b.sums.slice_mut(before..before + len);
                before += len;
                let is_late = !(i == 0 && b.work.pieces.inner.is_some()) && self.left_out != LeftOut::BorderEarly;
                if is_late != late {
                    continue;
                }
                let (points, n, nf) = (place(piece), (self.plan.n + 2 * GHOST) as i32, self.nf as i32);
                let stage::Equations { flags, numbers: kn, eps_ko, .. } = &numbers.equations;
                let (with_fluid, lapse, st) = (fluid as i32, self.gauge.is_some() as i32, numbers.stage as i32);
                let c = self.gauge.map_or([0.0; 3], |g| g.lapse_coefficients(tau));
                let mut l = card.gpu.stream.launch_builder(&kernels.stage);
                l.arg(x).arg(&*start).arg(&mut *out).arg(sums).arg(&b.q);
                stored.iter().chain(&points).for_each(|v| {
                    l.arg(v);
                });
                l.arg(&n).arg(&nf).arg(&self.h).arg(eps_ko);
                l.arg(&kn[0]).arg(&kn[1]).arg(&kn[2]).arg(&kn[3]);
                l.arg(&flags[0]).arg(&flags[1]).arg(&flags[2]);
                l.arg(&with_fluid).arg(&lapse).arg(&c[0]).arg(&c[1]).arg(&c[2]).arg(&floor);
                l.arg(&st).arg(&numbers.c_out).arg(&numbers.c_acc);
                unsafe { l.launch(threads(piece)) }.map_err(err)?;
            }
        }
        Ok(())
    }

    /// The state, point-major on the n³ box (as `Z4cGrid::raw`), from the blocks' own points.
    pub fn download(&self, out: &mut [f64]) -> Result<(), String> {
        for b in &self.blocks {
            let v = self.cards[b.spot.card].gpu.stream.clone_dtoh(&b.states[0].as_view()).map_err(err)?;
            each_value(self.plan.n, self.nf, &b.spot, |p, q| out[p] = v[q]);
        }
        Ok(())
    }

    /// The cards and the blocks on them, for the run's log; then the numbers they were planned with.
    pub fn describe(&self) -> String {
        let blocks = run::describe(self.cards.iter().map(|c| (c.number, &c.name[..], true)), std::iter::once(&self.plan.spots[..]));
        std::iter::once(blocks).chain(self.machine.describe()).collect::<Vec<_>>().join("\n")
    }

    /// The copies between the cards of this computer while `f` steps the run, each exchange waited for: for measurements, `f` is slower.
    pub fn copying(&mut self, f: impl FnOnce(&mut Self) -> Result<(), String>) -> Result<Copying, String> {
        self.mail.timed(true);
        let done = f(self);
        let copying = self.mail.timed(false);
        done.map(|_| copying)
    }

    /// Wait until every card has finished.
    pub fn synchronize(&self) -> Result<(), String> {
        self.cards.iter().try_for_each(|c| c.synchronize())
    }
}

impl CosmoStepper for BlockedPeriodic {
    fn step(&mut self, dt: f64, tau: f64) -> Result<(), String> {
        BlockedPeriodic::step(self, dt, tau)
    }
    fn download_into(&mut self, ev: &mut CosmoEvolver) -> Result<(), String> {
        self.download(ev.grid.raw_mut())
    }
    fn describe(&self) -> Option<String> {
        Some(BlockedPeriodic::describe(self))
    }
}

impl Drop for BlockedPeriodic {
    /// A card may still be copying from another card's mail.
    fn drop(&mut self) {
        let _ = self.synchronize();
    }
}

/// One thread per point of `b`.
fn threads(b: &Brick) -> LaunchConfig {
    const GROUP: usize = 128;
    LaunchConfig { grid_dim: (b.points().div_ceil(GROUP) as u32, 1, 1), block_dim: (GROUP as u32, 1, 1), shared_mem_bytes: 0 }
}

/// `f` of every value of the own points of `s`: its place in the box's point-major data and in the block's field-major storage.
fn each_value(n: usize, nf: usize, s: &Spot, mut f: impl FnMut(usize, usize)) {
    let npts = s.stored.points();
    for i in s.own.iter() {
        let (p, q) = (((i[0] - GHOST) * n + i[1] - GHOST) * n + i[2] - GHOST, s.stored.index(i));
        (0..nf).for_each(|v| f(p * nf + v, v * npts + q));
    }
}

/// A block's state from the box's point-major data, its halo NaN until the first exchange.
fn block_state(data: &[f64], n: usize, nf: usize, s: &Spot) -> Vec<f64> {
    let mut v = vec![f64::NAN; nf * s.stored.points()];
    each_value(n, nf, s, |p, q| v[q] = data[p]);
    v
}

#[cfg(test)]
mod tests;
