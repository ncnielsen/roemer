//! [`BlockedPeriodic`]: a periodic box (a cosmological run's universe) in blocks on several cards.
//!
//! Indices are those of the box padded by [`GHOST`] layers, as in [`crate::cosmology::GpuPeriodic`]: the points [3, n + 3) are cut
//! and owned, and every block stores 3 more on all sides. A halo beyond a face of the box holds the points of the opposite side,
//! so a block may be its own neighbour. A step needs no sum over the box: the cosmological lapse depends on time only. The cards may
//! be spread over two computers ([`super::pair`]).

use super::cuts::{Brick, HALO};
use super::here::Here;
use super::layout::{border, BoxAt, LevelPlan, Options, Pieces, Spot};
use super::link::{Link, Tag, What};
use super::machine::{Layer, Machine};
use super::memory::Traffic;
use super::pair::{self, Evolves, Order, Shared};
use super::route::{Copy, Mail, Post, Room, ROOMS};
use super::tree::{place, spoil, Shape};
use super::measure::Work;
use super::step::{Facts, Op, Plan};
use super::{err, measure, model, planner, run, stage, Card, Copies, Copying, LeftOut};
use crate::cosmology::{block_source, GHOST};
use crate::device::{CudaFunction, CudaSlice, CudaView, CudaViewMut, LaunchConfig, PushKernelArg};
use crate::{kernel_numbers, Gpu, RkStage};
use roemer_core::run::machine::Machine as Set;
use roemer_core::mesh::step::NODES;
use rayon::prelude::*;
use roemer_core::spacetime::cosmology::{CosmoEvolver, CosmoGauge, CosmoStepper, COSMO_FIELDS};
use roemer_core::spacetime::z4c::{Formulation, Z4cParams, Z4C_FIELDS, Z_BETA, Z_THETA};

use std::sync::LazyLock;

const _: () = assert!(GHOST == HALO);

/// The kernels of a periodic box in blocks, for [`super::blocks_source`].
pub(crate) fn kernels_source() -> String {
    format!("{}\n{}", block_source(), include_str!("periodic.cu"))
}

/// Whose memory it is, for errors.
const WHAT: &str = "the periodic box";

/// A block's state on its way between the computers.
const STATE: Tag = Tag { what: What::State, level: 0, stage: 0 };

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
        Self::cut(n, options, m).map(|p| Self::of(&p))
    }

    /// Those cuts, of the box without its ghost layers.
    fn cut(n: usize, options: &Options, m: &Machine) -> Result<LevelPlan, String> {
        if n < HALO {
            return Err(format!("a periodic box needs at least {HALO} points per side, not {n}"));
        }
        let (m, boxes) = (&m.without_boundary(), [vec![BoxAt { join: Default::default(), edges: Default::default(), n, h: 1.0, origin: [0.0; 3], parent: 0 }]]);
        // (one that fits no card is refused by its own bytes)
        let mut levels = planner::plan(&boxes, options, m, false).map_or_else(|_| planner::quickest(&boxes, options, m), |p| p.levels);
        Ok(levels.swap_remove(0))
    }

    /// The periodic box whose points `plan` cuts.
    fn of(plan: &LevelPlan) -> Self {
        let padded = |s: &Spot| {
            let own = Brick { lo: s.own.lo.map(|v| v + GHOST), hi: s.own.hi.map(|v| v + GHOST) };
            Spot { own, stored: Brick { lo: own.lo.map(|v| v - HALO), hi: own.hi.map(|v| v + HALO) }, ..*s }
        };
        Self { n: plan.boxes[0].n, spots: plan.spots.iter().map(padded).collect(), in_pieces: plan.in_pieces }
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
        // (the mail's rooms that it does not use hold one value each)
        held.iter().enumerate().map(|(c, h)| (h + halos.lists(c) + 8 * ((nf * halos.slots(c)).max(1) + ROOMS.len() - 1)) as u64).collect()
    }

    /// Bytes each computer's processor needs, if the one with the run holds `held`: that, and a block's state on its way in two copies; and
    /// the cable's buffers, if there is another computer, which needs no more.
    pub(super) fn processor_bytes(&self, m: &Machine, held: u64) -> Vec<u64> {
        let block = self.spots.iter().map(|s| s.stored.points()).max().unwrap_or(0);
        let sent = |b: usize| self.neighbours(b).filter(move |p| self.spots[p.from].card != self.spots[b].card).map(|p| p.halo.points()).sum::<usize>();
        planner::with_buffers(|| (0..self.spots.len()).map(sent).sum(), m, held + (2 * 8 * m.fields * block) as u64)
    }

    /// Seconds a step takes on the slowest card of `m`, whose numbers are those of a universe's own kernels ([`super::run::measure_universe`]).
    /// The copies across the faces of the box are in it, unlike in what the cuts are chosen by.
    pub fn seconds(&self, m: &Machine) -> f64 {
        let cards = m.cards.len();
        let (mut inner, mut border, mut halos) = (vec![0.0; cards], vec![0.0; cards], vec![vec![0; cards]; cards]);
        for (b, s) in self.spots.iter().enumerate() {
            let launch = |p: &Brick| m.launch(s.card) + m.point(s.card) * p.points() as f64;
            let pieces = self.work(b).pieces;
            inner[s.card] += pieces.inner.iter().map(launch).sum::<f64>();
            border[s.card] += pieces.border.iter().map(launch).sum::<f64>();
            self.neighbours(b).for_each(|p| halos[self.spots[p.from].card][s.card] += p.halo.points());
        }
        let travel = model::travel(&halos, m);
        let stage = |c: usize| {
            let copying = m.halo(c) * halos.iter().map(|from| from[c]).sum::<usize>() as f64;
            inner[c] + border[c] + copying + (travel[c] - inner[c]).max(0.0)
        };
        4.0 * (0..cards).map(stage).fold(0.0, f64::max)
    }

    /// The card of every block.
    pub(super) fn cards(&self) -> Vec<usize> {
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

/// The kernel beside a card's stages.
pub(super) struct Kernels {
    primitives: CudaFunction,
}

impl Kernels {
    /// `gpu` with the kernels of a universe in blocks.
    pub fn on(gpu: Gpu, source: &str) -> Result<(Card, Self), String> {
        let (card, k) = Card::with(gpu, source, &["cosmo_block_prim"])?;
        Ok((card, Self { primitives: k.get("cosmo_block_prim")? }))
    }

    /// The primitives at the points `brick` of a block that stores `stored` of the state `x`.
    pub fn primitives(&self, card: &Card, x: &CudaView<f64>, q: &mut CudaViewMut<f64>, stored: &Brick, brick: &Brick, floor: f64) -> Result<(), String> {
        let (stored, points) = (place(stored), place(brick));
        let mut l = card.gpu.stream.launch_builder(&self.primitives);
        l.arg(x).arg(q);
        stored.iter().chain(&points).for_each(|v| {
            l.arg(v);
        });
        l.arg(&floor);
        unsafe { l.launch(threads(brick)) }.map(|_| ()).map_err(err)
    }
}

/// A stage at the points `piece` of a block that stores `stored` of a box of `n` points per side.
pub(super) struct Launch<'a> {
    pub numbers: &'a stage::Numbers,
    pub stored: &'a Brick,
    pub piece: &'a Brick,
    pub n: usize,
    pub nf: usize,
    pub h: f64,
    /// The coefficients of the cosmological lapse, if the box has it.
    pub lapse: Option<[f64; 3]>,
    pub floor: f64,
}

impl Launch<'_> {
    /// From the stage state x, the step's start state y and the primitives q to `out`; `sums` holds the piece's points only.
    #[allow(clippy::too_many_arguments)]
    pub fn run(&self, card: &Card, x: &CudaView<f64>, y: &CudaView<f64>, out: &mut CudaViewMut<f64>, sums: &mut CudaViewMut<f64>, q: &CudaView<f64>) -> Result<(), String> {
        let (stored, points, n, nf) = (place(self.stored), place(self.piece), (self.n + 2 * GHOST) as i32, self.nf as i32);
        let stage::Equations { params, eps_ko } = &self.numbers.equations;
        let kn = kernel_numbers(params);
        let (with_fluid, lapse, st) = ((self.nf > Z4C_FIELDS) as i32, self.lapse.is_some() as i32, self.numbers.stage as i32);
        let c = self.lapse.unwrap_or([0.0; 3]);
        let stage = card.stages.get("cosmo_block_stage", params, *eps_ko, self.nf)?;
        let mut l = card.gpu.stream.launch_builder(&stage);
        l.arg(x).arg(y).arg(out).arg(sums).arg(q);
        stored.iter().chain(&points).for_each(|v| {
            l.arg(v);
        });
        l.arg(&n).arg(&nf).arg(&self.h).arg(eps_ko);
        l.arg(&kn[0]).arg(&kn[1]).arg(&kn[2]).arg(&kn[3]);
        l.arg(&with_fluid).arg(&lapse).arg(&c[0]).arg(&c[1]).arg(&c[2]).arg(&self.floor);
        l.arg(&st).arg(&self.numbers.c_out).arg(&self.numbers.c_acc);
        unsafe { l.launch(threads(self.piece)) }.map(|_| ()).map_err(err)
    }
}

/// What a periodic box is timed with.
#[derive(Clone, Copy, Debug)]
pub(super) struct Timed {
    pub equations: stage::Equations,
    /// With the cosmological lapse.
    pub lapse: bool,
    /// Whether the fields that a cosmological run leaves at 0, the shift and with BSSN Θ, are 0: without a shift the kernels skip the
    /// advection, and dividing a derivative that is exactly 0 takes a card longer.
    pub at_rest: bool,
}

impl Timed {
    /// A cosmological run with these parameters; `at_rest`: with the shift 0, as every run file has it.
    pub fn cosmology(params: &Z4cParams, eps_ko: f64, at_rest: bool) -> Self {
        Self { equations: stage::Equations::new(params, eps_ko), lapse: true, at_rest }
    }
}

/// A block of a periodic box to time stages with, the primitives of the computed points included.
pub(super) struct Sample<'a> {
    kernels: &'a Kernels,
    timed: Timed,
    nf: usize,
    points: Brick,
    stored: Brick,
    x: CudaSlice<f64>,
    out: CudaSlice<f64>,
    sums: CudaSlice<f64>,
    q: CudaSlice<f64>,
}

impl<'a> Sample<'a> {
    /// Bytes on the card of a block of `side` points per side.
    pub fn bytes(nf: usize, side: usize) -> usize {
        stage::Sample::bytes(nf, side) - 8 + 8 * primitives(nf, (side + 2 * HALO).pow(3))
    }

    pub fn new(card: &Card, kernels: &'a Kernels, timed: Timed, nf: usize, side: usize) -> Result<Self, String> {
        let (n, what) = (side + 2 * HALO, "the timing of the cards");
        let (stored, points, npts) = (Brick { lo: [0; 3], hi: [n; 3] }, Brick { lo: [HALO; 3], hi: [n - HALO; 3] }, n.pow(3));
        let mut state = stage::waves(nf, n);
        if nf > Z4C_FIELDS {
            // (a fluid with little momentum beside its energy)
            state[Z4C_FIELDS * npts..(Z4C_FIELDS + 1) * npts].iter_mut().for_each(|v| *v += 1.0);
        }
        if timed.at_rest {
            state[Z_BETA * npts..(Z_BETA + 3) * npts].fill(0.0);
            if timed.equations.params.formulation == Formulation::Bssn {
                state[Z_THETA * npts..(Z_THETA + 1) * npts].fill(0.0);
            }
        }
        let zeros = |len| card.zeros(len, what);
        let mut sample = Self { kernels, timed, nf, points, stored, x: card.numbers(&state, what)?, out: zeros(nf * npts)?, sums: zeros(nf * points.points())?, q: zeros(primitives(nf, npts))? };
        // (the fluxes read them in the halo too)
        sample.primitives(card, &stored)?;
        Ok(sample)
    }

    fn primitives(&mut self, card: &Card, points: &Brick) -> Result<(), String> {
        if self.nf == Z4C_FIELDS {
            return Ok(());
        }
        self.kernels.primitives(card, &self.x.as_view(), &mut self.q.as_view_mut(), &self.stored, points, FLOOR)
    }

    /// One stage of `side` points per side, or of the whole block.
    pub fn launch(&mut self, card: &Card, side: Option<usize>) -> Result<(), String> {
        let points = side.map_or(self.points, |s| Brick { lo: self.points.lo, hi: self.points.lo.map(|v| v + s) });
        self.primitives(card, &points)?;
        let numbers = stage::Numbers { equations: self.timed.equations, stage: RkStage::Middle, c_out: 1e-9, c_acc: 0.0 };
        let n = self.stored.size()[0] - 2 * GHOST;
        let launch = Launch { numbers: &numbers, stored: &self.stored, piece: &points, n, nf: self.nf, h: 0.1, lapse: self.timed.lapse.then_some([0.1, 0.4, -0.3]), floor: FLOOR };
        let x = self.x.as_view();
        launch.run(card, &x, &x, &mut self.out.as_view_mut(), &mut self.sums.as_view_mut(), &self.q.as_view())
    }
}

/// The floor of χ of a [`Sample`], far below its values.
const FLOOR: f64 = 1e-6;

/// What the expansion of the universe gives a stage. The computer with the run works it out for both: powers may round differently on
/// two processors.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct Background {
    /// The coefficients of the cosmological lapse.
    pub lapse: [f64; 3],
    /// The floor of χ; 0: none of its own.
    pub floor: f64,
}

/// A periodic box in blocks on several cards; it steps as [`crate::cosmology::GpuPeriodic`], computationally equivalent to it and to
/// the processor's `CosmoEvolver::step` (with the radiation fluid) or `Z4cGrid::step_rk4` (vacuum). The cards may be spread over two
/// computers: then each has a `BlockedPeriodic` with the whole plan and its own cards' blocks, as [`super::BlockedTree`].
pub struct BlockedPeriodic {
    nf: usize,
    h: f64,
    equations: stage::Equations,
    /// With the cosmological lapse; and what it follows (on the computer with the run).
    lapse: bool,
    gauge: Option<CosmoGauge>,
    /// The numbers the blocks are planned with (none on the second computer, which gets the plan).
    machine: Option<Machine>,
    /// The number and name of every card of the run.
    names: Vec<(usize, String)>,
    /// This computer's cards and blocks; the plan has all of them.
    cards: Here<Card>,
    kernels: Here<Kernels>,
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

/// `cards` with the kernels `source`, numbered from `first` in the run.
pub(super) fn ready(cards: Vec<Gpu>, source: &str, first: usize) -> Result<(Here<Card>, Here<Kernels>), String> {
    if cards.is_empty() {
        return Err("no card given".into());
    }
    let (cards, kernels): (Vec<_>, Vec<_>) = cards.into_iter().map(|g| Kernels::on(g, source)).collect::<Result<Vec<_>, _>>()?.into_iter().unzip();
    Ok((Card::together(first, cards, Copies::asked()?), Here::new(first, kernels)))
}

/// The numbers of `cards` of this computer for a cosmological run timed as `timed`, for `roemer check`.
pub(super) fn here(cards: Vec<Gpu>, timed: Timed) -> Result<Set, String> {
    let (cards, kernels) = ready(cards, &kernels_source(), 0)?;
    measure::this_computer(&cards, COSMO_FIELDS, &Work::Universe(kernels.each(), timed), true)
}

/// Bytes of the state of a box of `n` points per side on the processor.
pub(super) fn state_bytes(n: usize, nf: usize) -> u64 {
    (8 * nf * n.pow(3)) as u64
}

impl BlockedPeriodic {
    /// A cosmological evolver's state on `cards`.
    pub fn cosmology(ev: &CosmoEvolver, cards: Vec<Gpu>, options: Options) -> Result<Self, String> {
        Self::on_cards(ev, cards, options, None, None)
    }

    /// The same with some numbers of the machine `given` (the others are measured), and with the cards of another computer behind `link`
    /// (numbered after these).
    pub(super) fn on_cards(ev: &CosmoEvolver, cards: Vec<Gpu>, options: Options, given: Option<Layer>, link: Option<Link>) -> Result<Self, String> {
        Self::cosmology_on(ev, cards, options, given, link, LeftOut::Nothing)
    }

    fn cosmology_on(ev: &CosmoEvolver, cards: Vec<Gpu>, options: Options, given: Option<Layer>, link: Option<Link>, left_out: LeftOut) -> Result<Self, String> {
        if ev.exterior.is_some() {
            return Err("the GPU has no FLRW exterior yet (CosmoEvolver::exterior): run on the processor".into());
        }
        let problem = Problem { n: ev.grid.dims()[0], h: ev.grid.h(), nf: COSMO_FIELDS, params: ev.params, eps_ko: ev.eps_ko, gauge: Some(ev.gauge) };
        Self::on(problem, ev.grid.raw(), cards, options, given, link, left_out)
    }

    /// A vacuum periodic grid (22 fields per point) from point-major data of an n³ box.
    pub fn vacuum(n: usize, h: f64, data: &[f64], params: Z4cParams, eps_ko: f64, cards: Vec<Gpu>, options: Options) -> Result<Self, String> {
        Self::on(Problem { n, h, nf: Z4C_FIELDS, params, eps_ko, gauge: None }, data, cards, options, None, None, LeftOut::Nothing)
    }

    fn on(p: Problem, data: &[f64], cards: Vec<Gpu>, options: Options, given: Option<Layer>, link: Option<Link>, left_out: LeftOut) -> Result<Self, String> {
        let Problem { n, h, nf, params, eps_ko, gauge } = p;
        let wrong = if left_out == LeftOut::LapseFirst { "#define LAPSE_FIRST\n" } else { "" };
        let (cards, kernels) = ready(cards, &format!("{wrong}{}", kernels_source()), 0)?;
        let at_rest = data.par_chunks_exact(nf).all(|u| u[Z_BETA..Z_BETA + 3] == [0.0; 3]);
        let timed = Timed { lapse: gauge.is_some(), ..Timed::cosmology(&params, eps_ko, at_rest) };
        let mut names: Vec<_> = cards.iter().map(|c| (c.number, c.name.clone())).collect();
        let theirs = link.as_ref().map(|l| pair::invite(l, &names, nf, &Evolves::Periodic(timed))).transpose()?.unwrap_or_default();
        names.extend(theirs.iter().map(|c| (c.number, c.name.clone())));
        let machine = measure::machine_of(&cards, &names, nf, &Work::Universe(kernels.each(), timed), given, link.as_ref())?;
        let mut me = Self::empty(cards, kernels, names, nf, timed, link)?;
        (me.gauge, me.left_out) = (gauge, left_out);
        // (before anything is sent)
        let fits = |cut: LevelPlan| {
            let plan = PeriodicPlan::of(&cut);
            planner::check_cards(&plan.bytes(nf, me.names.len()), &machine)?;
            // (the state itself is there already)
            planner::check_processors(&plan.processor_bytes(&machine, 0), &machine).map(|_| cut)
        };
        let mut cut = me.told(PeriodicPlan::cut(n, &options, &machine).and_then(fits))?;
        cut.boxes[0].h = h;
        me.machine = Some(machine);
        let shape = Shape { t: 0.0, plans: vec![cut], has_older: vec![vec![false]] };
        me.both(|| Order::Build(shape.clone()), |me| me.build(&shape, Some(data)))?;
        Ok(me)
    }

    /// Without blocks yet.
    pub(super) fn empty(cards: Here<Card>, kernels: Here<Kernels>, names: Vec<(usize, String)>, nf: usize, timed: Timed, link: Option<Link>) -> Result<Self, String> {
        let (mail, halos) = (Mail::new(&cards, nf, link)?, Post::new(&cards, names.len(), &[], &[], &[], nf, WHAT)?);
        let plan = PeriodicPlan { n: 0, spots: Vec::new(), in_pieces: false };
        Ok(Self { nf, h: 0.0, equations: timed.equations, lapse: timed.lapse, gauge: None, machine: None, names, cards, kernels, plan, blocks: Vec::new(), halos, mail, left_out: LeftOut::Nothing })
    }

    /// The blocks of the one box of `shape`, with the state `data` of the run, or (none) with what comes over the link.
    fn build(&mut self, shape: &Shape, data: Option<&[f64]>) -> Result<(), String> {
        let [cut] = &shape.plans[..] else { return Err("a periodic box has one level".into()) };
        self.synchronize()?;
        self.blocks.clear();
        (self.h, self.plan) = (cut.boxes[0].h, PeriodicPlan::of(cut));
        let (plan, cards, nf, on) = (&self.plan, &self.cards, self.nf, self.plan.cards());
        self.halos = Post::new(cards, self.names.len(), &plan.halos(self.left_out != LeftOut::Wrapped), &on, &on, nf, WHAT)?;
        self.mail.fit(cards, Room::Halos, &self.halos.slots)?;
        for (b, s) in plan.spots.iter().enumerate() {
            let stored = s.stored.points();
            let made = data.map(|d| move || block_state(d, plan.n, nf, s));
            let Some(state) = pair::fill(cards, self.mail.link.as_ref(), s.card, STATE, nf * stored, WHAT, made)? else { continue };
            let zeros = |len| cards[s.card].zeros(len, WHAT);
            let states = [state, zeros(nf * stored)?, zeros(nf * stored)?];
            self.blocks.push(Block { spot: *s, states, sums: zeros(nf * s.own.points())?, q: zeros(primitives(nf, stored))?, work: plan.work(b) });
        }
        Ok(())
    }

    /// One classical RK4 step from time τ, as `GpuPeriodic::step`: the list of a step in blocks ([`super::step`]) for one level.
    pub fn step(&mut self, dt: f64, tau: f64) -> Result<(), String> {
        // (without the cosmological lapse: no floor of χ of its own)
        let at = |tau: f64| self.gauge.map_or(Background::default(), |g| Background { lapse: g.lapse_coefficients(tau), floor: g.chi_floor(tau) });
        let (equations, stages) = (self.equations, std::array::from_fn(|k| at(tau + NODES[k] * dt)));
        self.both(|| Order::StepOfUniverse { dt, equations, stages }, |me| me.whole_step(dt, &equations, &stages))
    }

    /// This computer's part of a step.
    fn whole_step(&mut self, dt: f64, equations: &stage::Equations, stages: &[Background; 4]) -> Result<(), String> {
        static ONE: LazyLock<Plan> = LazyLock::new(|| Plan::new(Facts { crossing: vec![false], earlier: vec![false], knows_last: vec![false], refill: false }).expect("one level"));
        ONE.ops().iter().try_for_each(|op| self.perform(op, dt, equations, stages))
    }

    /// Carry out one operation of a step by `dt`.
    fn perform(&mut self, op: &Op, dt: f64, equations: &stage::Equations, stages: &[Background; 4]) -> Result<(), String> {
        let mut compute = |stage: usize, late: bool| self.compute(stage, late, &stage::Numbers::of(*equations, stage, dt), &stages[stage]);
        match *op {
            Op::SendHalos { stage, .. } => self.send_halos(stage),
            Op::Inner { stage, .. } => compute(stage, false),
            Op::ReceiveHalos { stage, .. } => self.receive_halos(stage),
            Op::Border { stage, .. } => compute(stage, true),
            Op::Finish { .. } => self.end_step(equations),
            // (the start state stays where it is; there is no edge)
            Op::Begin { .. } | Op::Edge { .. } | Op::Release { .. } => Ok(()),
            _ => Err(format!("{op:?} of a periodic box, which has one level")),
        }
    }

    /// The halos of the state that stage k reads: sent, and filled from the same card.
    fn send_halos(&mut self, k: usize) -> Result<(), String> {
        self.halos.send(&self.cards, &mut self.mail, Room::Halos, self.blocks.iter().map(|b| b.states[READ[k]].as_view()), Tag::new(What::Halos, 0, k), self.left_out)?;
        for (i, b) in self.blocks.iter_mut().enumerate() {
            self.halos.deliver_near(&self.cards, &self.mail, Room::Halos, i, &mut b.states[READ[k]].as_view_mut())?;
        }
        Ok(())
    }

    /// Those from other cards.
    fn receive_halos(&mut self, k: usize) -> Result<(), String> {
        for (i, b) in self.blocks.iter_mut().enumerate() {
            self.halos.deliver_far(&self.cards, &mut self.mail, Room::Halos, i, &mut b.states[READ[k]].as_view_mut(), self.left_out)?;
        }
        Ok(())
    }

    fn end_step(&mut self, equations: &stage::Equations) -> Result<(), String> {
        self.blocks.iter_mut().for_each(|b| b.states.swap(0, 2));
        self.blocks.iter_mut().try_for_each(|b| stage::end_step(&self.cards[b.spot.card], equations, &mut b.states[0].as_view_mut(), &b.spot))
    }

    /// Stage k of every block: what needs nothing from another card, then (`late`) the rest.
    fn compute(&mut self, k: usize, late: bool, numbers: &stage::Numbers, at: &Background) -> Result<(), String> {
        let fluid = self.nf > Z4C_FIELDS;
        let (floor, lapse) = (at.floor, self.lapse.then_some(at.lapse));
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
            let bricks = if late { &b.work.far } else { &b.work.near };
            let left_out = late && self.left_out == LeftOut::FarPrimitives;
            for brick in bricks.iter().filter(|_| fluid && !left_out) {
                kernels.primitives(card, &x.as_view(), &mut b.q.as_view_mut(), &b.spot.stored, brick, floor)?;
            }
            let mut before = 0;
            for (i, piece) in b.work.pieces.iter().enumerate() {
                let len = self.nf * piece.points();
                let sums = &mut b.sums.slice_mut(before..before + len);
                before += len;
                let is_early = i == 0 && b.work.pieces.inner.is_some();
                if is_early == late {
                    continue;
                }
                let launch = Launch { numbers, stored: &b.spot.stored, piece, n: self.plan.n, nf: self.nf, h: self.h, lapse, floor };
                launch.run(card, &x.as_view(), &start.as_view(), &mut out.as_view_mut(), sums, &b.q.as_view())?;
            }
        }
        Ok(())
    }

    /// The state, point-major on the n³ box (as `Z4cGrid::raw`), from the blocks' own points.
    pub fn download(&mut self, out: &mut [f64]) -> Result<(), String> {
        let fields = 0..self.nf;
        self.both(|| Order::Give { level: 0, bx: 0, old: false, fields }, |me| me.collect(out))
    }

    fn collect(&self, out: &mut [f64]) -> Result<(), String> {
        let mut own = self.blocks.iter();
        for s in &self.plan.spots {
            let v = if self.cards.has(s.card) {
                self.cards[s.card].gpu.stream.clone_dtoh(&own.next().expect("a block here").states[0].as_view()).map_err(err)?
            } else {
                self.mail.link.as_ref().expect("a link").take_values(STATE, self.nf * s.stored.points())?
            };
            each_value(self.plan.n, self.nf, s, |p, q| out[p] = v[q]);
        }
        Ok(())
    }

    /// The second computer's part of [`BlockedPeriodic::download`].
    fn give(&self) -> Result<(), String> {
        let link = self.mail.link.as_ref().expect("a link");
        self.blocks.iter().try_for_each(|b| link.give(STATE, &self.cards[b.spot.card].gpu.stream, &b.states[0].as_view()))
    }

    /// The cards and the blocks on them, for the run's log; then the numbers they were planned with.
    pub fn describe(&self) -> String {
        let cards = self.names.iter().enumerate().map(|(c, (number, name))| (*number, &name[..], self.cards.has(c)));
        let blocks = run::describe(cards, std::iter::once(&self.plan.spots[..]));
        std::iter::once(blocks).chain(self.machine.iter().flat_map(Machine::describe)).collect::<Vec<_>>().join("\n")
    }

    /// The copies between the cards of this computer while `f` steps the run, each exchange waited for: for measurements, `f` is slower.
    pub fn copying(&mut self, f: impl FnOnce(&mut Self) -> Result<(), String>) -> Result<Copying, String> {
        self.mail.timed(true);
        let done = f(self);
        let copying = self.mail.timed(false);
        done.map(|_| copying)
    }

    /// How it is cut.
    pub fn plan(&self) -> &PeriodicPlan {
        &self.plan
    }

    /// The bytes of all arrays it holds on each card of this computer, added up from their lengths.
    pub fn held(&self) -> Vec<u64> {
        use super::bytes;
        let block = |b: &Block| b.states.iter().map(bytes).sum::<u64>() + bytes(&b.sums) + bytes(&b.q);
        self.cards.numbers().map(|c| self.blocks.iter().filter(|b| b.spot.card == c).map(block).sum::<u64>() + self.halos.held(c) + self.mail.held(c)).collect()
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

impl Shared for BlockedPeriodic {
    fn mail(&self) -> &Mail {
        &self.mail
    }

    fn mail_mut(&mut self) -> &mut Mail {
        &mut self.mail
    }

    fn wait(&self) -> Result<(), String> {
        self.synchronize()
    }

    fn obey(&mut self, order: Order) -> Result<(), String> {
        match order {
            Order::Build(shape) => self.build(&shape, None),
            Order::StepOfUniverse { dt, equations, stages } => self.whole_step(dt, &equations, &stages),
            Order::Give { .. } => self.give(),
            _ => Err(pair::NOT_FOR_THIS_RUN.into()),
        }
    }
}

impl Drop for BlockedPeriodic {
    fn drop(&mut self) {
        self.part();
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
pub(super) mod tests;
