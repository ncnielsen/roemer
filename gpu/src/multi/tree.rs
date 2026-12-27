//! [`BlockedTree`]: a refinement tree (or one grid) of vacuum or with a matter field, in blocks on several cards.

use super::between::Between;
use super::cuts::Brick;
use super::here::Here;
use super::layout::{BoxAt, Interpolation, LevelPlan, Options, Spot};
use super::link::{Link, Patience, Tag, What};
use super::pair::Order;
use super::route::{Mail, Post, Room, ROOMS};
use super::stage::{end_step, Equations, Launch, Numbers};
use super::step::{Facts, Op, Plan};
use super::machine::{Layer, Machine};
use super::{bricks, err, measure, pair, planner, Card, Copies, Copying, LeftOut};
use crate::device::{CudaSlice, CudaView, CudaViewMut, PushKernelArg};
use crate::refine_tree::{band_weights, one_matter};
use crate::{blocks, grid_source, newrad_weights, Gpu, GpuMatter, RkStage};
use numerical_relativity::mesh::join::JoinOrder;
use numerical_relativity::mesh::refinement_tree::{Node, RefinedTree};
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS, Z_BETA};
use numerical_relativity::spacetime::z4c_grid::Z4cBoundary;
use std::cell::Cell;
use std::net::TcpStream;
use std::ops::Range;
use std::time::Instant;

/// Points of a block interpolated from its box's parent ([`Interpolation`]) on its card.
pub(super) struct FromParent {
    pub at: CudaSlice<i32>,
    pub points: usize,
    pub base: CudaSlice<i32>,
    pub weights: CudaSlice<f64>,
    pub patch: Brick,
    pub join: JoinOrder,
}

impl FromParent {
    pub fn new(card: &Card, ip: &Interpolation, what: &str) -> Result<Self, String> {
        Ok(Self {
            at: card.indices(&ip.at, what)?,
            points: ip.at.len(),
            base: card.indices(&ip.base, what)?,
            weights: card.numbers(&ip.weights, what)?,
            patch: ip.patch,
            join: ip.join,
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

impl Band {
    fn patch_mut(&mut self, which: Patch) -> &mut CudaSlice<f64> {
        match which {
            Patch::Older => &mut self.older,
            Patch::Old => &mut self.old,
            Patch::New => &mut self.new,
        }
    }
}

/// One block's states, field-major on its stored brick.
pub(super) struct Block {
    pub spot: Spot,
    /// The state (halos are filled before every stage).
    pub u: CudaSlice<f64>,
    /// The state before the box's last step, if the box has children (one value otherwise): their time history, and during a
    /// step its start state.
    old: CudaSlice<f64>,
    /// The points a stage computes, in pieces.
    pieces: Parts,
    /// Its first point in its card's stage arrays and sums ([`Work`]).
    in_stage: usize,
    in_sums: usize,
    /// NewRad weights of the own points (one value without NewRad).
    w: CudaSlice<f64>,
    band: Option<Band>,
}

/// The pieces of a block ([`super::layout::Pieces`]) in the order in which they are computed, each with the points before it in the
/// block's sums (and weights).
struct Parts {
    all: Vec<(Brick, usize)>,
    /// How many need nothing from another card; and how many nothing but restricted points.
    inner: usize,
    near: usize,
}

impl Parts {
    fn new(plan: &LevelPlan, b: usize, refined: bool) -> Self {
        let (cut, mut points) = (plan.pieces(b, refined), 0);
        let place = |p: &Brick| {
            points += p.points();
            (*p, points - p.points())
        };
        let all = cut.iter().map(place).collect();
        let inner = cut.inner.is_some() as usize;
        Self { all, inner, near: inner + cut.restricted.is_some() as usize }
    }

    fn points(&self) -> usize {
        self.all.iter().map(|p| p.0.points()).sum()
    }
}

impl Block {
    /// The state `at` that a stage reads, to fill its halo.
    fn halo_of<'a>(&'a mut self, at: At, work: &'a mut Here<Work>, nf: usize) -> CudaViewMut<'a, f64> {
        match at {
            At::State => self.u.as_view_mut(),
            At::Old => self.old.as_view_mut(),
            At::Stage(k) => work[self.spot.card].stage_mut(k, self, nf),
        }
    }
}

/// The route by which state `which` of the parents comes ([`Level::patches`], [`Level::from_halos`]), and its room in the mail.
fn route_of<'a>(every: &'a Option<Post>, from_halos: &'a Option<Post>, which: Patch) -> (&'a Post, Room) {
    let every = every.as_ref().expect("a refined level");
    match which {
        Patch::Old => {
            let post = from_halos.as_ref().unwrap_or(every);
            (post, post.room(Room::Before))
        }
        _ => (every, every.room(Room::After)),
    }
}

pub(super) struct Level {
    pub plan: LevelPlan,
    /// This computer's blocks, in the plan's order; and for each block of the plan its place among them.
    pub blocks: Vec<Block>,
    here: Vec<Option<usize>>,
    /// Per box: it has children; its time history (the parent's `old` before the parent's last step) means something.
    has_children: Vec<bool>,
    pub has_older: Vec<bool>,
    halos: Post,
    /// From the level above: a state's patches, from the points' owners; and from filled halos, if that is another route.
    patches: Option<Post>,
    from_halos: Option<Post>,
    /// To the level above ([`Between::restriction`]).
    restriction: Option<Post>,
    /// Patches sent, but not yet fetched from other cards.
    on_the_way: Vec<Patch>,
    /// The patches `old` hold the parents' states before their last step.
    knows_last: bool,
}

impl Level {
    /// Block b of the plan, if it lives on this computer.
    pub fn block(&self, b: usize) -> Option<&Block> {
        self.here[b].map(|i| &self.blocks[i])
    }

    /// The pieces that fit what the next finer level now restricts into this one's blocks from other cards.
    pub fn expect(&mut self, finer: &LevelPlan, refined: bool) {
        self.plan.expect(finer);
        // (the coarsest level begins a step with everything there, and its weights lie as its pieces do)
        if !refined {
            return;
        }
        for (b, at) in self.here.iter().enumerate() {
            if let Some(i) = at {
                self.blocks[*i].pieces = Parts::new(&self.plan, b, refined);
            }
        }
    }
}

/// The boxes of a run and their blocks: all that a tree's layout says, without its values.
#[derive(Clone, Debug)]
pub(super) struct Shape {
    pub t: f64,
    pub plans: Vec<LevelPlan>,
    /// Per level and box: its time history means something.
    pub has_older: Vec<Vec<bool>>,
}

/// Where the values of new blocks come from.
#[derive(Clone, Copy)]
pub(super) enum Values<'a> {
    /// The run's tree, on this computer; it also sends the other computer's blocks.
    Tree(&'a RefinedTree),
    Link,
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

/// For [`LeftOut::MatterHalos`]: `fill` a state of `npts` points per field, then put its matter fields back as they were.
fn metric_only(card: &Card, npts: usize, u: &mut CudaViewMut<f64>, fill: impl FnOnce(&mut CudaViewMut<f64>) -> Result<(), String>) -> Result<(), String> {
    let matter = Z4C_FIELDS * npts..u.len();
    let mut kept = card.zeros(matter.len(), "a test")?;
    card.gpu.stream.memcpy_dtod(&u.slice(matter.clone()), &mut kept).map_err(err)?;
    fill(u)?;
    card.gpu.stream.memcpy_dtod(&kept, &mut u.slice_mut(matter)).map_err(err)?;
    // (`kept` goes)
    card.synchronize()
}

/// Components of the shift.
const SHIFT: usize = 3;
/// A 4³ stencil (`RefinedTree::stencil_at`): level, box, and its first point.
pub(super) type Stencil = (usize, usize, [usize; 3]);

/// Which of the parent's states travels to the patches.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Patch {
    Older,
    Old,
    New,
}

/// A refinement tree in blocks on several cards; it steps as `RefinedTree::step`, computationally equivalent to it. The cards may
/// be spread over two computers: then each has a `BlockedTree` with the whole plan and its own cards' blocks, and both take the
/// same steps ([`pair`]); all but the steps is asked of the one with the run.
pub struct BlockedTree {
    pub t: f64,
    pub(super) nf: usize,
    newrad: bool,
    options: Options,
    /// The numbers the blocks are planned with (none on the second computer, which gets the plan).
    pub(super) machine: Option<Machine>,
    /// Of the first plan: what the processors still needed.
    need: Vec<u64>,
    pub(super) planned: Option<planner::Plan>,
    /// This computer's cards.
    pub(super) cards: Here<Card>,
    /// The number and name of every card of the run.
    pub(super) names: Vec<(usize, String)>,
    pub(super) levels: Vec<Level>,
    pub(super) work: Here<Work>,
    pub(super) mail: Mail,
    /// What the last step did, in order.
    plan: Option<Plan>,
    /// ([`BlockedTree::step_by_hand`] only.) The level whose restriction is not yet fetched from other cards.
    restricting: Option<usize>,
    /// Seconds spent waiting for the cards.
    pub(super) waited: Cell<f64>,
    /// Whole-state transfers so far: (downloads, uploads).
    pub(super) transfers: (usize, usize),
    pub(super) left_out: LeftOut,
}

/// The number of fields and the kernel source of the run `r`, whose matter is built in or `given`.
fn kernels_of(r: &RefinedTree, given: Option<&dyn GpuMatter>) -> Result<(usize, String), String> {
    let g0 = &r.levels[0][0].grid;
    let nf = g0.raw().len() / g0.n().pow(3);
    if g0.boundary() == Z4cBoundary::Periodic {
        return Err("several cards evolve a radiative grid; this one is periodic".into());
    }
    one_matter(r, given)?;
    Ok((nf, grid_source(g0, given)?))
}

impl BlockedTree {
    /// The tree `r` (fields, time, layout, time history) on `cards`: vacuum, or a built-in matter model on its boxes (another is
    /// refused by its name).
    pub fn new(r: &RefinedTree, cards: Vec<Gpu>, options: Options) -> Result<Self, String> {
        Self::on(r, cards, options, None, None)
    }

    /// As [`BlockedTree::new`] for boxes with a matter model of your own, given with its device functions.
    pub fn with_matter(r: &RefinedTree, cards: Vec<Gpu>, options: Options, matter: &dyn GpuMatter) -> Result<Self, String> {
        Self::of(r, Some(matter), cards, options, None, None)
    }

    /// The same with the cards of a second computer too, which runs [`pair::assist`] at the other end of `socket`.
    pub fn on_two_computers(r: &RefinedTree, cards: Vec<Gpu>, options: Options, socket: TcpStream, patience: Patience) -> Result<Self, String> {
        let ctx = cards.first().ok_or("no card given")?.ctx.clone();
        let link = Link::new(socket, ctx, patience)?;
        pair::greet(&link)?;
        Self::on(r, cards, options, None, Some(link))
    }

    /// The same with some numbers of the machine `given` (the others are measured), and with the cards of another computer behind
    /// `link` (numbered after these).
    pub(super) fn on(r: &RefinedTree, cards: Vec<Gpu>, options: Options, given: Option<Layer>, link: Option<Link>) -> Result<Self, String> {
        Self::of(r, None, cards, options, given, link)
    }

    /// [`BlockedTree::on`] with a `matter` model of the caller's.
    pub(super) fn of(r: &RefinedTree, matter: Option<&dyn GpuMatter>, cards: Vec<Gpu>, options: Options, given: Option<Layer>, link: Option<Link>) -> Result<Self, String> {
        let (nf, z4c) = kernels_of(r, matter)?;
        let newrad = r.levels[0][0].grid.radpower().is_some();
        let cards = Self::ready(cards, &z4c, 0)?;
        let mut names: Vec<_> = cards.iter().map(|c| (c.number, c.name.clone())).collect();
        let theirs = link.as_ref().map(|l| pair::invite(l, &names, nf, newrad, &z4c)).transpose()?.unwrap_or_default();
        names.extend(theirs.iter().map(|c| (c.number, c.name.clone())));
        let machine = measure::machine(&cards, &names, nf, given, link.as_ref())?;
        let mut me = Self::empty(cards, names, nf, newrad, options, Some(machine), link)?;
        // the processors before anything is sent
        let plan = me.plan(r)?;
        let m = me.machine.as_ref().expect("measured");
        me.need = planner::processor_bytes(&plan, m, more_for(r, &plan, nf));
        planner::check_processors(&me.need, m)?;
        me.build_planned(r, plan)?;
        Ok(me)
    }

    /// `cards` with their kernels, numbered from `first` in the run.
    pub(super) fn ready(cards: Vec<Gpu>, z4c: &str, first: usize) -> Result<Here<Card>, String> {
        if cards.is_empty() {
            return Err("no card given".into());
        }
        Ok(Card::together(first, cards.into_iter().map(|g| Card::new(g, z4c)).collect::<Result<_, _>>()?, Copies::asked()?))
    }

    /// Without boxes yet.
    pub(super) fn empty(cards: Here<Card>, names: Vec<(usize, String)>, nf: usize, newrad: bool, options: Options, machine: Option<Machine>, link: Option<Link>) -> Result<Self, String> {
        let mail = Mail::new(&cards, nf, link)?;
        let work = Here::new(cards.numbers().start, Vec::new());
        Ok(Self { t: 0.0, nf, newrad, options, machine, need: Vec::new(), planned: None, cards, names, levels: Vec::new(), work, mail, plan: None, restricting: None, waited: Cell::new(0.0), transfers: (0, 0), left_out: LeftOut::Nothing })
    }

    /// Tell the other computer, if there is one, to do its part of `order`, then do this one's. If that fails, the other learns why.
    pub(super) fn both<T>(&mut self, order: impl FnOnce() -> Order, mine: impl FnOnce(&mut Self) -> Result<T, String>) -> Result<T, String> {
        if let Some(link) = &self.mail.link {
            link.say(super::link::Kind::Command, order().encode())?;
        }
        let done = mine(self);
        if let (Err(e), Some(link)) = (&done, &self.mail.link) {
            link.say_failed(e);
        }
        done
    }

    /// Replace everything by `r`'s state and layout.
    pub fn upload_from(&mut self, r: &RefinedTree) -> Result<(), String> {
        let plan = self.plan(r)?;
        self.build_planned(r, plan)
    }

    /// How `r`'s boxes are cut and shared.
    fn plan(&self, r: &RefinedTree) -> Result<planner::Plan, String> {
        let join = r.join_order();
        let level = |level: &Vec<_>| level.iter().map(|b: &Node| BoxAt { join, n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect();
        planner::plan(&r.levels.iter().map(level).collect::<Vec<_>>(), &self.options, self.machine.as_ref().expect("the computer with the run plans"), self.newrad)
    }

    fn build_planned(&mut self, r: &RefinedTree, plan: planner::Plan) -> Result<(), String> {
        let has_older = r.levels.iter().enumerate().map(|(l, level)| (0..level.len()).map(|i| r.older(l, i).is_some()).collect()).collect();
        let shape = Shape { t: r.t, plans: plan.levels.clone(), has_older };
        self.planned = Some(plan);
        self.both(|| Order::Build(shape.clone()), |me| me.build(&shape, Values::Tree(r)))
    }

    /// The numbers of the cards and connections, what the first plan is predicted to take, and what limits it.
    pub(super) fn describe_plan(&self) -> Vec<String> {
        let (Some(m), Some(plan)) = (&self.machine, &self.planned) else { return Vec::new() };
        m.describe().into_iter().chain(planner::describe(plan, m, &self.need)).collect()
    }

    /// Bytes each computer's processor still needed when the run was planned.
    #[cfg(all(test, feature = "emulate", not(feature = "hip")))]
    pub(super) fn processors_need(&self) -> &[u64] {
        &self.need
    }

    /// The predicted seconds of a step of the coarsest level (0 on the second computer).
    pub fn predicted_step(&self) -> f64 {
        let (Some(m), Some(plan)) = (&self.machine, &self.planned) else { return 0.0 };
        planner::step_time(&plan.levels, m)
    }

    /// Replace everything by the boxes of `shape`, with these values.
    pub(super) fn build(&mut self, shape: &Shape, values: Values) -> Result<(), String> {
        self.synchronize()?;
        self.levels.clear();
        self.work = Here::new(self.cards.numbers().start, Vec::new());
        // (the old mail goes before the new blocks come)
        self.mail = Mail::new(&self.cards, self.nf, self.mail.link.take())?;
        self.restricting = None;
        for l in 0..shape.plans.len() {
            let level = self.new_level(shape, l, values)?;
            self.levels.push(level);
            if l > 0 {
                let (above, below) = self.levels.split_at_mut(l);
                above[l - 1].expect(&below[0].plan, l > 1);
            }
        }
        let most = |of: &dyn Fn(&Level, usize) -> usize, c: usize| self.nf * self.levels.iter().map(|l| of(l, c)).max().unwrap_or(0);
        let on = |l: &Level, c: usize, of: &dyn Fn(&Block) -> usize| l.blocks.iter().filter(|b| b.spot.card == c).map(of).sum::<usize>();
        let stored = |b: &Block| b.spot.stored.points();
        let work = |c: usize| {
            let zeros = |len: usize| self.cards[c].zeros(len.max(1), "the stages of a step");
            let childless = |l: &Level, c: usize| on(l, c, &|b| if l.has_children[b.spot.bx] { 0 } else { stored(b) });
            // (blocks without children come first in the stage arrays)
            Ok::<_, String>(Work { stage: [zeros(most(&|l, c| on(l, c, &stored), c))?, zeros(most(&childless, c))?], sums: zeros(most(&|l, c| on(l, c, &|b| b.pieces.points()), c))? })
        };
        self.work = self.cards.try_map(work)?;
        self.fit_mail()?;
        self.t = shape.t;
        self.transfers.1 += 1;
        Ok(())
    }

    fn new_level(&self, shape: &Shape, l: usize, values: Values) -> Result<Level, String> {
        let plan = &shape.plans[l];
        let children = |i: usize| shape.plans.get(l + 1).into_iter().flat_map(|p| &p.boxes).enumerate().filter(move |(_, c)| c.parent == i).map(|(c, _)| c);
        let has_children: Vec<bool> = (0..plan.boxes.len()).map(|i| children(i).next().is_some()).collect();
        // the children's time history is this box's state one step ago
        let has_history: Vec<bool> = (0..plan.boxes.len()).map(|i| children(i).any(|c| shape.has_older[l + 1][c])).collect();
        let mut history = vec![None; plan.boxes.len()];
        if let Values::Tree(r) = values {
            for (i, history) in history.iter_mut().enumerate() {
                let mut all = children(i).filter_map(|c| r.older(l + 1, c));
                *history = all.next();
                if all.any(|o| history.is_some_and(|f| f.iter().zip(o).any(|(a, b)| a.to_bits() != b.to_bits()))) {
                    return Err(format!("level {}: children of box {i} with different time histories", l + 1));
                }
            }
        }
        let newrad = match values {
            Values::Tree(r) if l == 0 => r.levels[0][0].grid.radpower().map(|pw| newrad_weights(plan.boxes[0].n, plan.boxes[0].h, pw)),
            _ => None,
        };
        let what = format!("level {}", l + 1);
        // `len` values of a block of card c: made here, or come from the other computer
        let fill = |c: usize, tag: What, len: usize, make: &dyn Fn(&RefinedTree) -> Vec<f64>| -> Result<Option<CudaSlice<f64>>, String> {
            let (tag, link) = (Tag::new(tag, l, 0), || self.mail.link.as_ref().expect("a link"));
            match (values, self.cards.has(c)) {
                (Values::Tree(r), true) => self.cards[c].numbers(&make(r), &what).map(Some),
                (Values::Tree(r), false) => link().give_values(tag, &make(r)).map(|_| None),
                (Values::Link, true) => {
                    let mut v = self.cards[c].zeros(len, &what)?;
                    link().take(tag, &self.cards[c].gpu.stream, &mut v.as_view_mut())?;
                    Ok(Some(v))
                }
                (Values::Link, false) => Ok(None),
            }
        };
        let mut blocks = Vec::new();
        let mut here = Vec::new();
        let mut in_sums = vec![0; self.names.len()];
        // in the stage arrays: per card, the boxes without children first
        let mut in_stage = vec![0; plan.spots.len()];
        let mut next = vec![0; self.names.len()];
        for children in [false, true] {
            for (at, s) in in_stage.iter_mut().zip(&plan.spots).filter(|(_, s)| has_children[s.bx] == children) {
                *at = next[s.card];
                next[s.card] += s.stored.points();
            }
        }
        for (b, (s, &in_stage)) in plan.spots.iter().zip(&in_stage).enumerate() {
            let n = plan.boxes[s.bx].n;
            let len = self.nf * s.stored.points();
            let pieces = Parts::new(plan, b, l > 0);
            let points = pieces.points();
            let u = fill(s.card, What::State, len, &|r| block_state(r.levels[l][s.bx].grid.raw(), n, self.nf, s))?;
            let old = if has_history[s.bx] { fill(s.card, What::History, len, &|_| block_state(history[s.bx].expect("a time history"), n, self.nf, s))? } else { None };
            let w = if self.newrad && l == 0 {
                let weights = |_: &RefinedTree| pieces.all.iter().flat_map(|p| p.0.iter()).map(|i| newrad.as_ref().expect("weights")[(i[0] * n + i[1]) * n + i[2]]).collect();
                fill(s.card, What::Weights, points, &weights)?
            } else {
                None
            };
            let Some(u) = u else {
                here.push(None);
                continue;
            };
            let card = &self.cards[s.card];
            here.push(Some(blocks.len()));
            blocks.push(Block {
                spot: *s,
                u,
                old: match old {
                    Some(o) => o,
                    None => card.zeros(if has_children[s.bx] { len } else { 1 }, &what)?,
                },
                pieces,
                in_stage,
                in_sums: in_sums[s.card],
                w: match w {
                    Some(w) => w,
                    None => card.numbers(&vec![0.0], &what)?,
                },
                band: None,
            });
            in_sums[s.card] += points;
        }
        let card = plan.cards();
        let mut level = Level {
            halos: Post::new(&self.cards, self.names.len(), &plan.halos(), &card, &card, self.nf, &what)?,
            patches: None,
            from_halos: None,
            restriction: None,
            on_the_way: Vec::new(),
            knows_last: false,
            has_children,
            has_older: shape.has_older[l].clone(),
            plan: plan.clone(),
            blocks,
            here,
        };
        if let Some(up) = l.checked_sub(1) {
            self.join_parent(&mut level, &shape.plans[up], &what)?;
        }
        Ok(level)
    }

    /// The band stencils and patches of `level`'s blocks in their parents, and the routes between the two levels
    /// (`what`: the level, for errors).
    pub(super) fn join_parent(&self, level: &mut Level, up: &LevelPlan, what: &str) -> Result<(), String> {
        // the old ones go first
        (level.patches, level.from_halos, level.restriction) = (None, None, None);
        level.knows_last = false;
        level.blocks.iter_mut().for_each(|b| b.band = None);
        for (b, spot) in level.plan.spots.iter().enumerate() {
            let bx = &level.plan.boxes[spot.bx];
            let interior = bx.interior();
            let found = Interpolation::new(&level.plan, up, spot, false, |i| !interior.contains(i)).map_err(|e| format!("box at {:?}: {e}", bx.origin))?;
            let Some(ip) = found else { continue };
            let Some(block) = level.here[b].map(|i| &mut level.blocks[i]) else { continue };
            let card = &self.cards[spot.card];
            let patch = || card.zeros(self.nf * ip.patch.points(), what);
            block.band = Some(Band { from: FromParent::new(card, &ip, what)?, old: patch()?, new: patch()?, older: patch()? });
        }
        let (own, above) = (level.plan.cards(), up.cards());
        let between = Between::new(&level.plan, up)?;
        let post = |copies: &[_], from: &[usize], to: &[usize]| Post::new(&self.cards, self.names.len(), copies, from, to, self.nf, what);
        level.patches = Some(post(&between.patches, &above, &own)?);
        level.from_halos = between.from_halos.map(|c| post(&c, &above, &own)).transpose()?;
        level.restriction = Some(post(&between.restriction, &own, &Between::targets(up))?);
        Ok(())
    }

    /// Room in the mail for the largest exchanges of any level; the cards must have finished with it.
    pub(super) fn fit_mail(&mut self) -> Result<(), String> {
        let mut slots = [(); 4].map(|_| vec![0; self.names.len()]);
        let mut need = |post: &Post, room: Room| slots[room as usize].iter_mut().zip(&post.slots).for_each(|(a, b)| *a = (*a).max(*b));
        for l in &self.levels {
            need(&l.halos, Room::Halos);
            if let Some(restriction) = &l.restriction {
                need(restriction, restriction.room(Room::Restricted));
                [Patch::Old, Patch::New].map(|p| route_of(&l.patches, &l.from_halos, p)).into_iter().for_each(|(post, room)| need(post, room));
            }
        }
        ROOMS.into_iter().zip(&slots).try_for_each(|(room, slots)| self.mail.fit(&self.cards, room, slots))
    }

    /// One step of the coarsest level by dt, as `RefinedTree::step`.
    pub fn step(&mut self, dt: f64, p: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        let equations = Equations::new(p, eps_ko);
        self.both(|| Order::Step { dt, equations, by_hand: false }, |me| me.whole_step(dt, equations, false))
    }

    /// [`Self::step`] in the order written by hand, for the comparison of `examples/step_list_cards.rs` only.
    #[doc(hidden)]
    pub fn step_by_hand(&mut self, dt: f64, p: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        let equations = Equations::new(p, eps_ko);
        self.both(|| Order::Step { dt, equations, by_hand: true }, |me| me.whole_step(dt, equations, true))
    }

    /// This computer's part of [`BlockedTree::step`].
    pub(super) fn whole_step(&mut self, dt: f64, equations: Equations, by_hand: bool) -> Result<(), String> {
        if by_hand {
            self.advance(0, dt, equations, 0.0, 0.0)?;
            self.fetch_restricted(false)?;
        } else {
            let plan = self.planned_step()?;
            let done = plan.ops().iter().try_for_each(|op| self.perform(op, dt, equations));
            self.plan = Some(plan);
            done?;
        }
        self.t += dt;
        Ok(())
    }

    /// The list of the next step (it is put back after the step).
    pub(super) fn planned_step(&mut self) -> Result<Plan, String> {
        let of = |each: &dyn Fn(&Level) -> bool| self.levels.iter().map(each).collect();
        let facts = Facts {
            crossing: of(&|l| l.restriction.as_ref().is_some_and(Post::crosses)),
            earlier: of(&|l| l.patches.is_some() && l.has_older.contains(&true)),
            knows_last: of(&|l| l.knows_last),
        };
        Plan::kept(&mut self.plan, facts)?;
        Ok(self.plan.take().expect("just made"))
    }

    /// Carry out one operation of a step of the coarsest level by `dt`.
    pub(super) fn perform(&mut self, op: &Op, dt: f64, equations: Equations) -> Result<(), String> {
        let numbers = |level: usize, stage: usize| Numbers::of(equations, stage, dt * 0.5f64.powi(level as i32));
        match *op {
            Op::Begin { level } => self.keep_old(level),
            Op::Inner { level, stage, wait } => self.stage(level, stage, false, wait, &numbers(level, stage))?,
            Op::Border { level, stage, wait } => self.stage(level, stage, true, wait, &numbers(level, stage))?,
            Op::Band { level, stage, at } => self.fill_bands(level, stage, at)?,
            Op::Finish { level } => self.end_step(level, &equations)?,
            Op::Hand { level } => self.levels[level].has_older.fill(true),
            Op::Restrict { level } => self.send_restricted(level)?,
            Op::SendHalos { level, stage } => self.send_halos(level, stage)?,
            Op::ReceiveHalos { level, stage } => self.receive_halos(level, stage)?,
            Op::SwapPatches { level } => self.swap_patches(level),
            Op::SendPatches { level, which } => self.send_patches(level, which)?,
            Op::ReceivePatches { level, which } => self.deliver_patches(level, which, false)?,
            Op::ReceiveRestricted { level, started } => self.receive_restricted(level, started)?,
            Op::Mend { level } => self.mend_halos(level)?,
            // (the coarsest box's edge is computed with its stages; the states after the step stay where they are)
            Op::Edge { .. } | Op::Keep { .. } | Op::Release { .. } => {}
        }
        Ok(())
    }

    /// `RefinedTree::advance` for every box of level l at once (boxes of a level only read their parents): one step by
    /// dt, starting at fraction s0 of the parent's step and ds of it long, then the finer levels' two half steps.
    fn advance(&mut self, l: usize, dt: f64, equations: Equations, s0: f64, ds: f64) -> Result<(), String> {
        use RkStage::{First, Last, Middle};
        let has_finer = l + 1 < self.levels.len();
        if has_finer {
            self.gather(l + 1, Patch::Older)?;
            self.keep_old(l);
        }
        for (k, (stage, c_out, c_acc, frac)) in [(First, 0.5 * dt, 0.0, 0.5), (Middle, 0.5 * dt, 2.0, 0.5), (Middle, dt, 2.0, 1.0), (Last, dt / 6.0, 1.0, 1.0)].into_iter().enumerate() {
            let numbers = Numbers { equations, stage, c_out, c_acc };
            // at the start of a step: what the finer level restricted may still be on its way, as well as what the parents sent
            let missing = k == 0 && self.restricting == Some(l + 1);
            self.send_halos(l, k)?;
            self.stage(l, k, false, missing, &numbers)?;
            if k == 0 {
                self.fetch_patches(l)?;
            }
            if missing {
                self.fetch_restricted(true)?;
            }
            self.receive_halos(l, k)?;
            if missing {
                self.mend_halos(l)?;
            }
            if k == 0 && has_finer {
                self.gather(l + 1, Patch::Old)?;
            }
            self.stage(l, k, true, missing, &numbers)?;
            if l > 0 {
                self.fill_bands(l, k, s0 + frac * ds)?;
            }
        }
        self.end_step(l, &equations)?;
        if has_finer {
            if self.left_out != LeftOut::PatchAfter {
                self.gather(l + 1, Patch::New)?;
            }
            let restrict_after = if self.left_out == LeftOut::EarlyRestriction { 0 } else { 1 };
            for half in 0..2 {
                self.advance(l + 1, 0.5 * dt, equations, 0.5 * half as f64, 0.5)?;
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

    /// The boxes without children end their step in the second stage array: back to their state. Then what the equations ask for at the
    /// end of a step ([`end_step`]), before anything is sent from the new states.
    pub(super) fn end_step(&mut self, l: usize, equations: &Equations) -> Result<(), String> {
        let Level { blocks, has_children, .. } = &mut self.levels[l];
        for b in blocks.iter_mut().filter(|b| !has_children[b.spot.bx]) {
            let c = b.spot.card;
            let last = self.work[c].stage(1, b, self.nf);
            self.cards[c].gpu.stream.memcpy_dtod(&last, &mut b.u).map_err(err)?;
        }
        blocks.iter_mut().try_for_each(|b| end_step(&self.cards[b.spot.card], equations, &mut b.u.as_view_mut(), &b.spot))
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
        halos.send(&self.cards, &mut self.mail, Room::Halos, read, Tag::new(What::Halos, l, k), self.left_out)?;
        for (i, b) in blocks.iter_mut().enumerate() {
            let state = flow(has_children[b.spot.bx], k).0;
            let (card, npts) = (&self.cards[b.spot.card], b.spot.stored.points());
            let fill = |u: &mut CudaViewMut<f64>| halos.deliver_near(&self.cards, &self.mail, Room::Halos, i, u);
            if self.left_out == LeftOut::MatterHalos(l) { metric_only(card, npts, &mut b.halo_of(state, work, nf), fill)? } else { fill(&mut b.halo_of(state, work, nf))? }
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
            let (card, npts) = (&self.cards[b.spot.card], b.spot.stored.points());
            let mut fill = |u: &mut CudaViewMut<f64>| halos.deliver_far(&self.cards, &mut self.mail, Room::Halos, i, u, self.left_out);
            if self.left_out == LeftOut::MatterHalos(l) { metric_only(card, npts, &mut b.halo_of(state, work, nf), fill)? } else { fill(&mut b.halo_of(state, work, nf))? }
        }
        Ok(())
    }

    /// A state of level l − 1 into the patches of level l: sent, and filled from the same card; [`BlockedTree::fetch_patches`]
    /// does the rest. The state before their step (`Old`) is taken from filled halos too, so it is sent after the first exchange
    /// of that step. The state before last is there already as the last step's `Old`, unless the boxes are new or have moved.
    pub(super) fn gather(&mut self, l: usize, which: Patch) -> Result<(), String> {
        let level = &mut self.levels[l];
        if matches!(which, Patch::Older) {
            if !level.has_older.contains(&true) {
                return Ok(());
            }
            if level.knows_last {
                if self.left_out != LeftOut::PatchesStay {
                    self.swap_patches(l);
                }
                return Ok(());
            }
            // it takes the room in which the parents' own patches may still lie
            self.fetch_patches(l - 1)?;
        }
        self.send_patches(l, which)?;
        self.levels[l].on_the_way.push(which);
        if matches!(which, Patch::Older) { self.fetch_patches(l) } else { Ok(()) }
    }

    /// The patches of the parents' states before their last step are those that the last step had for the states before it.
    fn swap_patches(&mut self, l: usize) {
        for band in self.levels[l].blocks.iter_mut().filter_map(|b| b.band.as_mut()) {
            std::mem::swap(&mut band.old, &mut band.older);
        }
    }

    /// Send a state of level l − 1 to the patches of level l, and fill those that come from the same card.
    fn send_patches(&mut self, l: usize, which: Patch) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(l);
        let level = &mut below[0];
        // (whatever is not brought now is NaN in emulation)
        for b in level.blocks.iter_mut() {
            if let Some(band) = &mut b.band {
                spoil(&self.cards[b.spot.card], &mut band.patch_mut(which).as_view_mut());
            }
        }
        let (post, room) = route_of(&level.patches, &level.from_halos, which);
        // (the start state of the step that begins has already become `old`)
        let now = matches!(which, Patch::New);
        post.send(&self.cards, &mut self.mail, room, above[l - 1].blocks.iter().map(|b| if now { b.u.as_view() } else { b.old.as_view() }), Tag::new(What::Patches, l, which as usize), self.left_out)?;
        self.deliver_patches(l, which, true)?;
        self.levels[l].knows_last |= matches!(which, Patch::Old);
        Ok(())
    }

    /// The patches that come from the same card (`near`), or from others.
    fn deliver_patches(&mut self, l: usize, which: Patch, near: bool) -> Result<(), String> {
        let Level { blocks, patches, from_halos, .. } = &mut self.levels[l];
        let (post, room) = route_of(patches, from_halos, which);
        for (i, b) in blocks.iter_mut().enumerate() {
            let Some(band) = b.band.as_mut() else { continue };
            let patch = &mut band.patch_mut(which).as_view_mut();
            if near {
                post.deliver_near(&self.cards, &self.mail, room, i, patch)?;
            } else {
                post.deliver_far(&self.cards, &mut self.mail, room, i, patch, self.left_out)?;
            }
        }
        Ok(())
    }

    /// The patches of level l sent since its last step, from other cards.
    pub(super) fn fetch_patches(&mut self, l: usize) -> Result<(), String> {
        std::mem::take(&mut self.levels[l].on_the_way).into_iter().try_for_each(|which| self.deliver_patches(l, which, false))
    }

    /// `Refined::restrict` of every box of level l into its parent: sent, and done for blocks of the same card;
    /// [`BlockedTree::fetch_restricted`] does the rest.
    pub(super) fn restrict(&mut self, l: usize) -> Result<(), String> {
        // these points may be among those that the next finer level restricts
        self.fetch_restricted(false)?;
        self.send_restricted(l)?;
        self.restricting = self.levels[l].restriction.as_ref().is_some_and(Post::crosses).then_some(l);
        Ok(())
    }

    /// The points of level l into their parents: sent, and done for blocks of the same card.
    fn send_restricted(&mut self, l: usize) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(l);
        let post = below[0].restriction.as_ref().expect("a refined level");
        let room = post.room(Room::Restricted);
        post.send(&self.cards, &mut self.mail, room, below[0].blocks.iter().map(|b| b.u.as_view()), Tag::new(What::Restriction, l, 0), self.left_out)?;
        above[l - 1].blocks.iter_mut().enumerate().try_for_each(|(i, b)| post.deliver_near(&self.cards, &self.mail, room, i, &mut b.u.as_view_mut()))
    }

    /// What other cards restricted, if it has not been fetched: into the parents' states, or (`stepping`) into the start states of the
    /// step they have begun.
    pub(super) fn fetch_restricted(&mut self, stepping: bool) -> Result<(), String> {
        self.restricting.take().map_or(Ok(()), |l| self.receive_restricted(l, stepping))
    }

    /// The points of level l from other cards, into the parents' states or (`stepping`) their start states.
    fn receive_restricted(&mut self, l: usize, stepping: bool) -> Result<(), String> {
        #[cfg(test)]
        if !stepping {
            self.mail.did.push(super::route::Did::ReadsRestricted);
        }
        let (above, below) = self.levels.split_at_mut(l);
        let post = below[0].restriction.as_ref().expect("a refined level");
        for (i, b) in above[l - 1].blocks.iter_mut().enumerate() {
            let state = if stepping { &mut b.old } else { &mut b.u };
            post.deliver_far(&self.cards, &mut self.mail, Room::Restricted, i, &mut state.as_view_mut(), self.left_out)?;
        }
        if !stepping {
            // a card that got points for its halos only does not need them now, but they must not stay on the cable
            self.cards.numbers().try_for_each(|c| self.mail.arrive(&self.cards, Room::Restricted, c, self.left_out))?;
        }
        Ok(())
    }

    /// The restricted points of other cards into the halos of level l, which were sent before those had come.
    fn mend_halos(&mut self, l: usize) -> Result<(), String> {
        if self.left_out == LeftOut::Mending {
            return Ok(());
        }
        let (above, below) = self.levels.split_at_mut(l + 1);
        let (post, blocks) = (below[0].restriction.as_ref().expect("a refined level"), &mut above[l].blocks);
        let first = blocks.len();
        blocks.iter_mut().enumerate().try_for_each(|(i, b)| post.deliver(&self.cards, &mut self.mail, Room::Restricted, first + i, &mut b.old.as_view_mut(), self.left_out))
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
            launch_band(&self.cards[c], &mut u, [old, new, &band.older], &band.from, has_older[b.spot.bx], s, self.nf, plan.boxes[b.spot.bx].n, &b.spot.stored)?;
        }
        Ok(())
    }

    /// Fused stage k of level l, with the arithmetic of `GpuZ4c::rk4_stage`; on a refined level at the interior points only.
    /// First the inner pieces of every block (without those that read restricted points, if these are `missing`), then (`border`) the
    /// others.
    pub(super) fn stage(&mut self, l: usize, k: usize, border: bool, missing: bool, numbers: &Numbers) -> Result<(), String> {
        let (nf, newrad, left_out) = (self.nf, self.newrad, self.left_out);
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
            let first = match left_out {
                LeftOut::BorderEarly => b.pieces.all.len(),
                _ if missing && left_out != LeftOut::RestrictedEarly => b.pieces.inner,
                _ => b.pieces.near,
            };
            #[cfg(test)]
            if !border && b.pieces.inner > 0 {
                self.mail.did.push(super::route::Did::Inner { level: l, stage: k });
            }
            for &(points, before) in if border { &b.pieces.all[first..] } else { &b.pieces.all[..first] } {
                let sums = &mut sums.slice_mut((b.in_sums + before) * nf..(b.in_sums + before + points.points()) * nf);
                let weights = if newrad && l == 0 { b.w.slice(before..before + points.points()) } else { b.w.as_view() };
                let launch = Launch { stored: &b.spot.stored, points: &points, bx, nf, newrad, threads: 128 };
                launch.run(card, numbers, x, &y, &mut out, sums, &weights)?;
            }
        }
        Ok(())
    }

    /// The copies between the cards of this computer while `f` steps the run, each exchange waited for: for measurements, `f` is slower.
    pub fn copying(&mut self, f: impl FnOnce(&mut Self) -> Result<(), String>) -> Result<Copying, String> {
        self.mail.timed(true);
        let done = f(self);
        let copying = self.mail.timed(false);
        done.map(|_| copying)
    }

    /// The bytes of all arrays it holds on each card of this computer, added up from their lengths.
    pub fn held(&self) -> Vec<u64> {
        use crate::step::bytes;
        let block = |b: &Block| {
            let band = b.band.as_ref().map_or(0, |b| bytes(&b.from.at) + bytes(&b.from.base) + bytes(&b.from.weights) + bytes(&b.old) + bytes(&b.new) + bytes(&b.older));
            bytes(&b.u) + bytes(&b.old) + bytes(&b.w) + band
        };
        let on = |c: usize| {
            let level = |l: &Level| {
                let posts = [Some(&l.halos), l.patches.as_ref(), l.from_halos.as_ref(), l.restriction.as_ref()];
                l.blocks.iter().filter(|b| b.spot.card == c).map(block).sum::<u64>() + posts.into_iter().flatten().map(|p| p.held(c)).sum::<u64>()
            };
            let work = &self.work[c];
            self.levels.iter().map(level).sum::<u64>() + bytes(&work.stage[0]) + bytes(&work.stage[1]) + bytes(&work.sums) + self.mail.held(c)
        };
        self.cards.numbers().map(on).collect()
    }

    /// Wait until every card has finished.
    pub fn synchronize(&self) -> Result<(), String> {
        let t = Instant::now();
        let done = self.cards.iter().try_for_each(|c| c.synchronize());
        self.waited.set(self.waited.get() + t.elapsed().as_secs_f64());
        done
    }

    /// The `fields` of the state (or of the one before the last step, `old`) of box (l, i) from its blocks' own points, point-major
    /// as `Z4cGrid::raw`.
    pub(super) fn download_box(&mut self, l: usize, i: usize, old: bool, fields: Range<usize>, out: &mut [f64]) -> Result<(), String> {
        self.both(|| Order::Give { level: l, bx: i, old, fields: fields.clone() }, |me| me.collect_box(l, i, old, fields.clone(), out))
    }

    fn collect_box(&self, l: usize, i: usize, old: bool, fields: Range<usize>, out: &mut [f64]) -> Result<(), String> {
        let level = &self.levels[l];
        let n = level.plan.boxes[i].n;
        for (b, spot) in level.plan.spots.iter().enumerate().filter(|(_, s)| s.bx == i) {
            let npts = spot.stored.points();
            let v = match level.block(b) {
                Some(b) => self.cards[spot.card].gpu.stream.clone_dtoh(&(if old { &b.old } else { &b.u }).slice(fields.start * npts..fields.end * npts)).map_err(err)?,
                None => self.mail.link.as_ref().expect("a link").take_values(Tag::new(What::State, l, old as usize), fields.len() * npts)?,
            };
            for i in spot.own.iter() {
                let (p, q) = ((i[0] * n + i[1]) * n + i[2], spot.stored.index(i));
                for f in fields.clone() {
                    out[p * self.nf + f] = v[(f - fields.start) * npts + q];
                }
            }
        }
        Ok(())
    }

    /// The second computer's part of [`BlockedTree::download_box`].
    pub(super) fn give_box(&self, l: usize, i: usize, old: bool, fields: Range<usize>) -> Result<(), String> {
        for b in self.levels[l].blocks.iter().filter(|b| b.spot.bx == i) {
            let (npts, state) = (b.spot.stored.points(), if old { &b.old } else { &b.u });
            self.mail.link.as_ref().expect("a link").give(Tag::new(What::State, l, old as usize), &self.cards[b.spot.card].gpu.stream, &state.slice(fields.start * npts..fields.end * npts))?;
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
                self.download_box(l, i, false, 0..self.nf, r.levels[l][i].grid.raw_mut())?;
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
                    self.download_box(l - 1, parent, true, 0..self.nf, &mut v)?;
                    Some(v)
                } else {
                    None
                };
                r.set_older(l, i, older);
            }
        }
        Ok(())
    }

    /// The shift at the points that `r.shift_at` reads for each of `points`, into `r`.
    pub fn download_shift_near(&mut self, r: &mut RefinedTree, points: &[[f64; 3]]) -> Result<(), String> {
        // in emulation, everything else is NaN: the run must not read it
        #[cfg(all(feature = "emulate", not(feature = "hip")))]
        r.levels.iter_mut().flatten().for_each(|b| b.grid.raw_mut().chunks_mut(self.nf).for_each(|v| v[Z_BETA..Z_BETA + SHIFT].fill(f64::NAN)));
        let stencils: Vec<Stencil> = points.iter().filter_map(|&x| r.stencil_at(x)).collect();
        self.both(|| Order::Shift(stencils.clone()), |me| me.collect_shift(r, &stencils))
    }

    fn collect_shift(&mut self, r: &mut RefinedTree, stencils: &[Stencil]) -> Result<(), String> {
        let (parts, slots) = self.pack_shift(stencils)?;
        let mut read = Vec::new();
        for (c, &s) in slots.iter().enumerate() {
            read.push(match s {
                0 => Vec::new(),
                _ if self.cards.has(c) => self.cards[c].gpu.stream.clone_dtoh(&self.mail.buffers(Room::Halos)[c].slice(0..SHIFT * s)).map_err(err)?,
                _ => self.mail.link.as_ref().expect("a link").take_values(Tag::new(What::Shift, 0, 0), SHIFT * s)?,
            });
        }
        for (l, b, part, slot) in parts {
            let spot = &self.levels[l].plan.spots[b];
            let v = &read[spot.card][SHIFT * slot..];
            let g = &mut r.levels[l][spot.bx].grid;
            let n = g.n();
            for p in part.iter() {
                for f in 0..SHIFT {
                    g.raw_mut()[((p[0] * n + p[1]) * n + p[2]) * self.nf + Z_BETA + f] = v[f * part.points() + part.index(p)];
                }
            }
        }
        Ok(())
    }

    /// The second computer's part of [`BlockedTree::download_shift_near`].
    pub(super) fn give_shift(&mut self, stencils: &[Stencil]) -> Result<(), String> {
        let (_, slots) = self.pack_shift(stencils)?;
        for c in self.cards.numbers().filter(|&c| slots[c] > 0) {
            self.mail.link.as_ref().expect("a link").give(Tag::new(What::Shift, 0, 0), &self.cards[c].gpu.stream, &self.mail.buffers(Room::Halos)[c].slice(0..SHIFT * slots[c]))?;
        }
        Ok(())
    }

    /// The shift at these stencils into the mail, whose places here hold one value: per block with a part of one its level, its
    /// place in the plan, the part, and its first slot in its card's mail; and the slots of every card.
    #[allow(clippy::type_complexity)]
    fn pack_shift(&mut self, stencils: &[Stencil]) -> Result<(Vec<(usize, usize, Brick, usize)>, Vec<usize>), String> {
        let (mut parts, mut slots) = (Vec::new(), vec![0; self.names.len()]);
        for &(l, i, lo) in stencils {
            let stencil = Brick { lo, hi: lo.map(|v| v + 4) };
            for (b, spot) in self.levels[l].plan.spots.iter().enumerate().filter(|(_, s)| s.bx == i) {
                let part = spot.own.common(&stencil);
                if part.points() > 0 {
                    parts.push((l, b, part, slots[spot.card]));
                    slots[spot.card] += part.points();
                }
            }
        }
        if self.mail.too_small(&slots, SHIFT) {
            self.synchronize()?;
            self.mail.fit(&self.cards, Room::Halos, &slots)?;
        }
        self.mail.open(&self.cards, Room::Halos, self.left_out)?;
        for &(l, b, part, slot) in &parts {
            let Some(b) = self.levels[l].block(b) else { continue };
            let (c, npts, size) = (b.spot.card, b.spot.stored.points(), part.size());
            let to = &mut self.mail.buffers_mut(Room::Halos)[c].slice_mut(SHIFT * slot..SHIFT * (slot + part.points()));
            bricks::launch(&self.cards[c], to, bricks::Place::dense(size), &b.u.slice(Z_BETA * npts..(Z_BETA + SHIFT) * npts), bricks::Place::stored(&b.spot.stored, part.lo), size, SHIFT)?;
        }
        Ok((parts, slots))
    }
}

impl Drop for BlockedTree {
    /// A card may still be copying from another card's mail.
    fn drop(&mut self) {
        let _ = self.synchronize();
        if let Some(link) = &self.mail.link {
            let _ = link.say(super::link::Kind::Command, Order::End.encode());
        }
    }
}

/// Fill the points `from.at` of a block (stored brick `stored` of a box of `n` points per side) at fraction `s` of the parent's
/// step from its states `[old, new, older]` on the patch; `has`: `older` means something.
#[allow(clippy::too_many_arguments)]
pub(super) fn launch_band(card: &Card, u: &mut CudaViewMut<f64>, [old, new, older]: [&CudaSlice<f64>; 3], from: &FromParent, has: bool, s: f64, nf: usize, n: usize, stored: &Brick) -> Result<(), String> {
    let (w_older, w_old, w_new) = band_weights(has, s);
    let (has, m, fields, n) = (has as i32, from.points as i32, nf as i32, n as i32);
    let place = [place(stored), place(&from.patch)];
    let mut k = card.gpu.stream.launch_builder(card.fill_band.of(from.join));
    k.arg(u).arg(old).arg(new).arg(older).arg(&from.at).arg(&from.base).arg(&from.weights);
    k.arg(&has).arg(&w_older).arg(&w_old).arg(&w_new).arg(&m).arg(&fields).arg(&n);
    for v in place.iter().flatten() {
        k.arg(v);
    }
    unsafe { k.launch(blocks(from.points * nf)) }.map(|_| ()).map_err(err)
}

/// Bytes the processor needs for `r` beside what it holds: the time histories that do not exist yet, and a block on its way.
fn more_for(r: &RefinedTree, plan: &planner::Plan, nf: usize) -> u64 {
    let none = |(l, i, parent): (usize, usize, usize)| if r.older(l, i).is_some() { 0 } else { r.levels[l - 1][parent].grid.n().pow(3) };
    let histories: usize = (1..r.levels.len()).flat_map(|l| r.levels[l].iter().enumerate().map(move |(i, b)| (l, i, b.parent))).map(none).sum();
    (8 * nf * (histories + 2 * planner::largest_block(&plan.levels))) as u64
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
