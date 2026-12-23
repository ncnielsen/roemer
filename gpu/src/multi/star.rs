//! [`BlockedFluidTree`]: a star (the cell-centred fluid, coupled to Z4c or on a fixed spacetime, [`FluidTree`]) in blocks on several
//! cards, on one level or on a refinement tree.
//!
//! Boxes are cut along x and y at even points; along z they stay whole, so that every row of the rest-mass budget lies in one
//! block. A block owns the points [lo, hi) and the cells with the same indices (cell i lies between points i and i + 1). It
//! stores 3 points more on all sides, and a 4th above for the higher-order reconstructions, of which only the metric and the
//! lapse travel (the recovery in the outermost halo cell reads them); and every cell whose corners it stores.
//!
//! A stage computes in every block what [`crate::fluid_tree::GpuFluidTree`] computes in the box: the recovery also in the halo
//! cells, a face between two blocks twice. Only u and the spacetime travel. What is counted is counted by the owner; the
//! budget's and the outflow's sums are put together on the processor in the one-card order.
//!
//! The boxes of a level step together, each level on every card. A refined level takes its band and ghost cells from patches of
//! its parents, before and after their step; its corrections of the parents (the restriction, the refluxing) are formed where the
//! children are and applied where the parents are.

use super::cuts::{Brick, HALO};
use super::here::Here;
use super::layout::{BoxAt, Interpolation, Options, Spot};
use super::link::{Tag, What};
use super::route::{Copy, List, Mail, Parcel, Post, Slots};
use super::tree::{spoil, FromParent};
use super::{err, run, stage, Card, LeftOut};
use crate::device::{CudaFunction, CudaSlice, CudaView};
use crate::fluid::{failed_point, kernel_source, SourceFields};
use crate::fluid_tree::{kernel_set, FLUID_CELLS_SRC, MSZ, NF, VSZ};
use crate::{newrad_weights, z4c_source, Gpu, GpuMatter};
use launch::{at, On, Stage, MC};
use numerical_relativity::hydro::fluid_budget::{face_centre, stage_outflow, FluidBudget, PATHS};
use numerical_relativity::hydro::fluid_cells::Prolongation;
use numerical_relativity::hydro::fluid_tree::{cell_offset, FluidTree};
use numerical_relativity::spacetime::z4c::{Z4C_FIELDS, Z_ALPHA, Z_KHAT};
use plan::{cells, StarPlan, Upward};

mod launch;
mod plan;

/// Values per cell of the conserved and of the primitive variables.
const FLUID: usize = 5;
/// The states of a block: a step's start, and two between its stages; the last stage ends in the second. Between steps the first
/// is the state and the second the one before the step.
const STATES: usize = 3;
const BEFORE: usize = 1;
/// Which state stage k reads and which it writes.
const READ: [usize; 3] = [0, 1, 2];
const WRITE: [usize; 3] = [1, 2, 1];
/// The integers a recovery launch and the faces after it report ([`crate::fluid_tree`]'s `flag`), and the recovery launches of
/// a box's step: one per stage and one at its end (after the children's corrections: once more).
const FLAGS: usize = 7;
const RECOVERIES: usize = 4;

/// A brick of a box as `fluid_cells.cu` takes it ([`launch::at`]).
type At = [i32; 12];

/// One block: its spacetime field-major on the stored points, its fluid cell-major on the stored cells.
struct Block {
    spot: Spot,
    /// The stored and the owned cells.
    cells: Brick,
    own: Brick,
    /// The points a stage computes: its own, without the box's band on a refined level.
    region: Brick,
    at_cells: At,
    at_points: At,
    at_region: At,
    z: [CudaSlice<f64>; STATES],
    u: [CudaSlice<f64>; STATES],
    q: CudaSlice<f64>,
    met: CudaSlice<f64>,
    /// `FluidTree::covered_mask` and `FluidTree::composite_mask`.
    cov: CudaSlice<i32>,
    comp: CudaSlice<i32>,
    /// NewRad weights of the own points (one value without NewRad).
    w: CudaSlice<f64>,
    /// Its outer faces of the active region of level 0: their places among its face fluxes and in the card's [`Work::outer`].
    outer: Option<List>,
    /// Where its rows of the budget start in [`Work::rows`].
    rows: usize,
    /// The fluxes of its faces over the box's own step (with children), and over its parent's (on a refined level).
    own_flux: Option<CudaSlice<f64>>,
    up_flux: Option<CudaSlice<f64>>,
    band: Option<Band>,
    ghosts: Option<Ghosts>,
    /// For the parent's block: the means of eight children, the sums of four fine faces.
    means: Option<Sums>,
    sums: Option<Sums>,
    corrected: Option<Corrected>,
}

/// The block's part of the band, and the parent's spacetime on the patch it is interpolated from: before the parent's last step
/// but one, before its step and after it.
struct Band {
    from: FromParent,
    older: CudaSlice<f64>,
    old: CudaSlice<f64>,
    new: CudaSlice<f64>,
}

/// The parent's cells round the block's ghost cells, before and after the parent's step; `off`: the parent's cell that holds the
/// box's first.
struct Ghosts {
    patch: Brick,
    off: [usize; 3],
    old: CudaSlice<f64>,
    new: CudaSlice<f64>,
}

/// `count` sums of a block, which start at these places.
struct Sums {
    at: CudaSlice<i32>,
    count: usize,
    out: CudaSlice<f64>,
}

/// The cells a block corrects at a face beside its children, those faces, and the children's sums.
struct Corrected {
    cell: CudaSlice<i32>,
    face: CudaSlice<i32>,
    count: usize,
    sums: CudaSlice<f64>,
}

impl Block {
    fn points(&self) -> usize {
        self.spot.stored.points()
    }

    /// The results of `sums`, or anything (from a block without such cells nothing is packed).
    fn sums_or_u<'a>(&'a self, sums: &'a Option<Sums>) -> CudaView<'a, f64> {
        sums.as_ref().map_or(self.u[0].as_view(), |s| s.out.as_view())
    }
}

/// What the blocks of a card share: work arrays as large as its largest block needs, and what the processor reads after a step.
struct Work {
    vert: CudaSlice<f64>,
    faces: CudaSlice<f64>,
    k: CudaSlice<f64>,
    cs: CudaSlice<f64>,
    code: CudaSlice<i32>,
    dm: CudaSlice<f64>,
    /// `fluid_cells.cu`'s FP_ values.
    fp: CudaSlice<f64>,
    /// In place of the arrays of a tabulated equation of state.
    none: [CudaSlice<f64>; 4],
    /// The budget's rows of every block of the level that steps.
    rows: CudaSlice<f64>,
    /// The rest-mass flux through the outer faces on this card, stage after stage, and which faces those are.
    outer: CudaSlice<f64>,
    outer_at: Vec<usize>,
    /// [`FLAGS`] integers for each of the [`RECOVERIES`] of each box.
    flags: CudaSlice<i32>,
}

/// How large they must be.
#[derive(Clone, Copy, Default)]
struct Room {
    points: usize,
    cells: usize,
    rows: usize,
    boxes: usize,
}

kernel_set! {
    /// A card's kernels of the fluid, and its stage of the spacetime.
    struct Kernels {
        lin = "fluid_lin",
        vertex = "fc_vertex",
        metric = "fc_metric",
        to_prim = "fc_to_prim",
        update = "fc_update_prim",
        faces = "fc_faces",
        rhs = "fc_rhs",
        acc = "fc_acc",
        stress_cells = "fc_stress_cells",
        stress_points = "fc_stress_points",
        ghosts = "fc_ghosts",
        ghost_check = "fc_ghost_check",
        means = "star_means",
        face_sums = "star_face_sums",
        reflux = "star_reflux",
        budget_rows = "fc_budget_rows",
        eos_set = "eos_set",
    }
    extra {
        stage: CudaFunction,
    }
}

/// What every block needs to know of the run.
struct Problem {
    ghost: usize,
    gamma: f64,
    /// Reconstruction, Riemann solver, positivity, as [`crate::fluid_tree::GpuFluidTree`]'s `scheme`.
    scheme: (i32, i32, i32),
    /// `fc_ghosts`' mode.
    prolongation: i32,
    equations: stage::Equations,
    newrad: bool,
    /// The spacetime does not evolve (Cowling).
    fixed: bool,
    reflux: bool,
    rho_atm: f64,
    atm: [f64; 9],
    strong_sqrt_gamma: f64,
}

/// A level: its blocks, and what travels.
struct Level {
    plan: StarPlan,
    blocks: Vec<Block>,
    /// Per box: it has children; its time history means something; what its recoveries did in this step of level 0, and the first
    /// face with a zeroed flux.
    has_children: Vec<bool>,
    has_older: Vec<bool>,
    budget: Vec<FluidBudget>,
    zeroed: Vec<Option<usize>>,
    /// Between its blocks: u, then the spacetime ([`BlockedFluidTree::halos`]).
    halos: Parcel,
    /// On a refined level, from the parents: u, then the spacetime; and to them: the means, the spacetime, the sums.
    patches: Option<Parcel>,
    upward: Option<Parcel>,
}

/// A recovery that failed: when one card would have met it (its place in the order in which boxes step one after another), and the
/// error.
struct Failure {
    when: Vec<usize>,
    error: numerical_relativity::Error,
}

/// A star in blocks on several cards; it steps as [`crate::fluid_tree::GpuFluidTree`], computationally equivalent to it and to
/// `FluidTree::step`. Its boxes stay where they are.
pub struct BlockedFluidTree {
    pub t: f64,
    problem: Problem,
    cards: Here<Card>,
    kernels: Vec<Kernels>,
    levels: Vec<Level>,
    work: Vec<Work>,
    mail: Mail,
    excised: bool,
    resets: [u64; 2],
    budget: FluidBudget,
    /// The first in the one-card order that this step has met.
    failure: Option<Failure>,
    left_out: LeftOut,
}

/// Why a star cannot run on several cards.
fn refused(ft: &FluidTree) -> Option<&'static str> {
    let f = &ft.fluids[0][0];
    let not_yet = [
        (f.eos.is_tabulated(), "a tabulated equation of state"),
        (f.mhd.is_some(), "a magnetic field"),
        (ft.leakage.is_some() || ft.m1.is_some(), "neutrinos"),
    ];
    not_yet.iter().find(|x| x.0).map(|x| x.1)
}

/// The place of cell or point `i` in a box of `n` per side.
fn whole(i: [usize; 3], n: usize) -> usize {
    (i[0] * n + i[1]) * n + i[2]
}

/// A state of the spacetime of a box (its raw values, n points per side) on a brick, field-major with `nf` fields; NaN in those it
/// does not have.
fn on_brick(raw: &[f64], n: usize, brick: &Brick, nf: usize) -> Vec<f64> {
    let points = brick.points();
    let mut z = vec![f64::NAN; nf * points];
    for (q, i) in brick.iter().enumerate() {
        (0..Z4C_FIELDS).for_each(|v| z[v * points + q] = raw[whole(i, n) * Z4C_FIELDS + v]);
    }
    z
}

const WHAT: &str = "the star";

impl BlockedFluidTree {
    /// The state of `ft` on `cards`.
    pub fn new(ft: &FluidTree, cards: Vec<Gpu>, options: Options) -> Result<Self, String> {
        Self::on(ft, cards, options, LeftOut::Nothing)
    }

    fn on(ft: &FluidTree, cards: Vec<Gpu>, options: Options, left_out: LeftOut) -> Result<Self, String> {
        if let Some(what) = refused(ft) {
            return Err(format!("{what} does not run on several cards yet"));
        }
        if cards.is_empty() {
            return Err("no card given".into());
        }
        let (f, grid) = (&ft.fluids[0][0], &ft.tree.levels[0][0].grid);
        if let Some(f) = ft.fluids.iter().flatten().find(|f| 3 * f.nc.pow(3) > i32::MAX as usize) {
            return Err(format!("a box of {} points per side is too large: its faces are numbered with 32 bits", f.nc + 1));
        }
        let z4c = format!("{}\n{}", z4c_source(&SourceFields.cuda_source(), NF - Z4C_FIELDS), include_str!("star.cu"));
        let (mut all, mut kernels) = (Vec::new(), Vec::new());
        for gpu in cards {
            let (card, stage) = Card::with(gpu, &z4c, &["star_block_stage"])?;
            let k = Kernels::load(&card.gpu.load_named(&fluid_source(left_out), Kernels::NAMES)?, stage.get("star_block_stage")?)?;
            crate::eos::set_eos(&card.gpu, &k.eos_set, &f.eos)?;
            all.push(card);
            kernels.push(k);
        }
        let speeds = stage::measured(&all)?;
        let cards = Here::new(0, all);
        let problem = Problem {
            ghost: f.ghost(),
            gamma: f.eos.gamma_arg(),
            scheme: (f.scheme.reconstruction.code(), f.scheme.riemann.code(), f.scheme.positivity as i32),
            prolongation: (f.prolongation == Prolongation::Mc) as i32,
            equations: stage::Equations::new(&ft.params, ft.eps_ko),
            newrad: grid.radpower().is_some(),
            fixed: ft.cowling,
            reflux: ft.reflux,
            rho_atm: f.rho_atm,
            atm: f.atm.gpu_params(),
            strong_sqrt_gamma: f.strong_sqrt_gamma,
        };
        let above = HALO + (f.ghost() > HALO) as usize;
        let mut plans = Vec::new();
        for level in &ft.tree.levels {
            let boxes = level.iter().map(|b| BoxAt { n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect();
            let plan = match left_out {
                LeftOut::CutAlongZ => StarPlan::cut(boxes, above, |_| [1, 1, speeds.len()], 0, &options, &speeds),
                LeftOut::OddCut => StarPlan::cut(boxes, above, |_| [2, 1, 1], 1, &options, &speeds),
                _ => StarPlan::new(boxes, above, &options, &speeds),
            };
            if left_out != LeftOut::OddCut {
                plan.check()?;
            }
            plans.push(plan);
        }
        let resets = [ft.covered_resets(), ft.strong_field_resets()];
        let mail = Mail::new(&cards, 1, None)?;
        let mut me = Self { t: ft.tree.t, problem, cards, kernels, levels: Vec::new(), work: Vec::new(), mail, excised: ft.excised(), resets, budget: ft.budget.clone(), failure: None, left_out };
        me.upload(ft, plans, above)?;
        me.set_excision(f.excision_lapse, f.excision_radius, f.excision_centre)?;
        Ok(me)
    }

    /// The blocks of these plans with the state of `ft` (halos too), the work arrays of every card, and the mail.
    fn upload(&mut self, ft: &FluidTree, plans: Vec<StarPlan>, above: usize) -> Result<(), String> {
        let mut room = vec![Room { points: 1, cells: 1, rows: 1, boxes: 1 }; self.cards.numbers().end];
        let mut outer_at = vec![Vec::new(); room.len()];
        for (l, plan) in plans.iter().enumerate() {
            let boxes = ft.fluids[l].len();
            let kids = |i: usize| ft.tree.levels.get(l + 1).into_iter().flatten().enumerate().filter(move |c| c.1.parent == i).map(|c| c.0);
            let mut rows = vec![0; room.len()];
            let mut made = Vec::new();
            for spot in plan.spots() {
                let block = self.block(ft, l, plan, spot, kids(spot.bx).next().is_some(), rows[spot.card], &mut outer_at[spot.card])?;
                let r = &mut room[spot.card];
                rows[spot.card] += row_values(&block.own);
                *r = Room { points: r.points.max(block.points()), cells: r.cells.max(block.cells.points()), rows: r.rows.max(rows[spot.card]), boxes: r.boxes.max(boxes) };
                made.push(block);
            }
            let level = Level {
                blocks: made,
                has_children: (0..boxes).map(|i| kids(i).next().is_some()).collect(),
                has_older: (0..boxes).map(|i| !self.problem.fixed && ft.tree.older(l, i).is_some()).collect(),
                budget: vec![FluidBudget::default(); boxes],
                zeroed: vec![None; boxes],
                halos: self.halos(plan, above)?,
                patches: None,
                upward: None,
                plan: plan.clone(),
            };
            self.levels.push(level);
            if l > 0 {
                self.join_parents(ft, l)?;
            }
        }
        let share = |c: usize| {
            let (card, r, outer_at) = (&self.cards[c], room[c], std::mem::take(&mut outer_at[c]));
            let zeros = |len: usize| card.zeros(len.max(1), WHAT);
            Ok(Work {
                vert: zeros(VSZ * r.points)?,
                faces: zeros(3 * FLUID * r.cells)?,
                k: zeros(FLUID * r.cells)?,
                cs: zeros((NF - Z4C_FIELDS) * r.cells)?,
                code: card.indices(&vec![0; r.cells], WHAT)?,
                dm: zeros(r.cells)?,
                fp: zeros(17)?,
                none: [zeros(1)?, zeros(1)?, zeros(1)?, zeros(1)?],
                rows: zeros(r.rows)?,
                outer: zeros(STATES * outer_at.len())?,
                outer_at,
                flags: card.indices(&vec![0; FLAGS * RECOVERIES * r.boxes], WHAT)?,
            })
        };
        self.work = self.cards.numbers().map(share).collect::<Result<_, String>>()?;
        for l in 0..self.levels.len() {
            let level = &self.levels[l];
            for parcel in [Some(&level.halos), level.patches.as_ref(), level.upward.as_ref()].into_iter().flatten() {
                self.mail.fit(&self.cards, &parcel.slots)?;
            }
            if self.problem.fixed {
                // the metric, once
                self.each(l, |on, b| on.metric(b, 0))?;
            }
        }
        Ok(())
    }

    /// Block `spot` of level `l` with its state; `rows`: the card's rows of the budget before its own.
    #[allow(clippy::too_many_arguments)]
    fn block(&self, ft: &FluidTree, l: usize, plan: &StarPlan, spot: &Spot, has_children: bool, rows: usize, outer_at: &mut Vec<usize>) -> Result<Block, String> {
        let (p, card, stored, own) = (&self.problem, &self.cards[spot.card], cells(&spot.stored), plan.own_cells(spot));
        let (f, node) = (&ft.fluids[l][spot.bx], &ft.tree.levels[l][spot.bx]);
        let (n, nc, points, ncells) = (node.grid.n(), f.nc, spot.stored.points(), stored.points());
        let of_cells = |v: &[[f64; FLUID]]| stored.iter().flat_map(|i| v[whole(i, nc)]).collect::<Vec<f64>>();
        let mask = |m: &[bool]| stored.iter().map(|i| (!m.is_empty() && m[whole(i, nc)]) as i32).collect::<Vec<i32>>();
        let mut list = Slots::default();
        for (face, axis, i) in outer_faces(nc, p.ghost).filter(|x| l == 0 && own.contains(x.2)) {
            list.at.push((axis * ncells + stored.index(i)) as i32);
            list.slot.push(outer_at.len() as i32);
            outer_at.push(face);
        }
        let later = |len: usize| card.zeros(if p.fixed { 1 } else { len }, WHAT);
        let before = if has_children && !p.fixed { history(ft, l, spot.bx)?.map(|raw| on_brick(raw, n, &spot.stored, NF)) } else { None };
        let before = match before {
            Some(z) => card.numbers(&z, WHAT)?,
            None => later(NF * points)?,
        };
        let weights = node.grid.radpower().filter(|_| l == 0).map(|power| newrad_weights(n, node.grid.h(), power));
        let register = |on: bool| (on && p.reflux).then(|| card.zeros(3 * FLUID * ncells, WHAT)).transpose();
        let region = plan.points.region(spot, l > 0);
        Ok(Block {
            spot: *spot,
            cells: stored,
            own,
            region,
            at_cells: at(&stored, &own),
            at_points: at(&spot.stored, &spot.own),
            at_region: at(&spot.stored, &region),
            z: [card.numbers(&on_brick(node.grid.raw(), n, &spot.stored, NF), WHAT)?, before, later(NF * points)?],
            u: [card.numbers(&of_cells(&f.u), WHAT)?, card.zeros(FLUID * ncells, WHAT)?, card.zeros(FLUID * ncells, WHAT)?],
            q: card.numbers(&of_cells(&f.q), WHAT)?,
            met: card.zeros(MSZ * ncells, WHAT)?,
            cov: card.indices(&mask(&ft.covered_mask(l, spot.bx)), WHAT)?,
            comp: card.indices(&mask(&ft.composite_mask(l, spot.bx)), WHAT)?,
            w: card.numbers(&weights.map_or(vec![0.0], |w| spot.own.iter().map(|i| w[whole(i, n)]).collect()), WHAT)?,
            outer: List::new(card, &list, WHAT)?,
            rows,
            own_flux: register(has_children)?,
            up_flux: register(l > 0)?,
            band: None,
            ghosts: None,
            means: None,
            sums: None,
            corrected: None,
        })
    }

    /// `copies` of `nf` values each, from blocks of `from` to blocks of `to`.
    fn post(&self, copies: &[Copy], from: &StarPlan, to: &StarPlan, nf: usize) -> Result<Post, String> {
        Post::new(&self.cards, self.cards.numbers().end, copies, &from.points.cards(), &to.points.cards(), nf, WHAT)
    }

    /// The exchange within a level: u in the halo cells; the spacetime in the halo points, and of the 4th layer above χ and the
    /// conformal metric, and the lapse ([`fields`]).
    fn halos(&self, plan: &StarPlan, above: usize) -> Result<Parcel, String> {
        let post = |copies: &[Copy], nf| self.post(copies, plan, plan, nf);
        let mut routes = vec![post(&plan.halo_cells(), FLUID)?.of_points()];
        if !self.problem.fixed {
            let mut near = plan.halo_points(false);
            if self.left_out == LeftOut::ThirdLayer {
                near.retain(|c| {
                    let s = &plan.spots()[c.to];
                    let i = s.stored.at(c.to_at);
                    (0..3).all(|a| i[a] + HALO > s.own.lo[a] && i[a] < s.own.hi[a] + HALO - 1)
                });
            }
            routes.push(post(&near, Z4C_FIELDS)?);
            if above > HALO && self.left_out != LeftOut::FourthLayer {
                let fourth = plan.halo_points(true);
                routes.extend([post(&fourth, Z_KHAT)?, post(&fourth, 1)?]);
            }
        }
        Ok(Parcel::new(routes))
    }

    /// What the blocks of level `l` take from their parents and give to them.
    fn join_parents(&mut self, ft: &FluidTree, l: usize) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(l);
        let (up, level) = (&mut above[l - 1], &mut below[0]);
        let (plan, p) = (&level.plan, &self.problem);
        let offs: Vec<[usize; 3]> = plan.points.boxes.iter().zip(&ft.fluids[l]).map(|(b, f)| cell_offset(&ft.fluids[l - 1][b.parent], f)).collect();
        let (mut of_cells, mut of_points) = (Vec::new(), Vec::new());
        for (b, block) in level.blocks.iter_mut().enumerate() {
            let (spot, card) = (block.spot, &self.cards[block.spot.card]);
            let bx = &plan.points.boxes[spot.bx];
            if let Some(from) = plan.ghosts(&spot, offs[spot.bx], p.ghost) {
                of_cells.extend(from.needed.iter().map(|&i| up.plan.copy_cell(bx.parent, i, b, from.patch.index(i))));
                let patch = || card.zeros(FLUID * from.patch.points(), WHAT);
                block.ghosts = Some(Ghosts { patch: from.patch, off: offs[spot.bx], old: patch()?, new: patch()? });
            }
            if p.fixed {
                continue;
            }
            let interior = bx.interior();
            let found = Interpolation::new(&plan.points, &up.plan.points, &spot, false, |i| !interior.contains(i));
            if let Some(ip) = found.map_err(|e| format!("box at {:?}: {e}", bx.origin))? {
                of_points.extend(ip.copies(&up.plan.points, bx.parent, b));
                let patch = || card.zeros(Z4C_FIELDS * ip.patch.points(), WHAT);
                // (it becomes the older one when the parent's next step begins)
                let old = match ft.tree.older(l, spot.bx) {
                    Some(raw) => card.numbers(&on_brick(raw, up.plan.points.boxes[bx.parent].n, &ip.patch, Z4C_FIELDS), WHAT)?,
                    None => patch()?,
                };
                block.band = Some(Band { from: FromParent::new(card, &ip, WHAT)?, older: patch()?, old, new: patch()? });
            }
        }
        let Upward { children, fine, cell, face, means, sums } = plan.upward(&up.plan, &offs, p.ghost)?;
        let on = |spot: &Spot| &self.cards[spot.card];
        let sums_of = |spot: &Spot, places: Vec<i32>| -> Result<Option<Sums>, String> {
            let count = places.len();
            (count > 0).then(|| Ok(Sums { at: on(spot).indices(&places, WHAT)?, count, out: on(spot).zeros(FLUID * count, WHAT)? })).transpose()
        };
        for ((block, children), fine) in level.blocks.iter_mut().zip(children).zip(fine) {
            block.means = sums_of(&block.spot, children)?;
            if p.reflux {
                block.sums = sums_of(&block.spot, fine)?;
            }
        }
        for ((block, cell), face) in up.blocks.iter_mut().zip(cell).zip(face).filter(|((_, cell), _)| p.reflux && !cell.is_empty()) {
            let (card, count) = (on(&block.spot), cell.len());
            block.corrected = Some(Corrected { cell: card.indices(&cell, WHAT)?, face: card.indices(&face, WHAT)?, count, sums: card.zeros(FLUID * count, WHAT)? });
        }
        let (up, plan) = (above[l - 1].plan.clone(), below[0].plan.clone());
        let mut down = vec![self.post(&of_cells, &up, &plan, FLUID)?.of_points()];
        let mut back = vec![self.post(&means, &plan, &up, FLUID)?.of_points()];
        if !self.problem.fixed {
            down.push(self.post(&of_points, &up, &plan, Z4C_FIELDS)?);
            back.push(self.post(&plan.points.restriction(&up.points), &plan, &up, Z4C_FIELDS)?);
        }
        if self.problem.reflux {
            back.push(self.post(&sums, &plan, &up, FLUID)?.of_points());
        }
        let last = back.len() - 1;
        let back = match self.left_out {
            LeftOut::Means => Parcel::new(back).without_a_message(0),
            LeftOut::FaceSums => Parcel::new(back).without_a_message(last),
            _ => Parcel::new(back),
        };
        (self.levels[l].patches, self.levels[l].upward) = (Some(Parcel::new(down)), Some(back));
        Ok(())
    }

    /// The hydro-excision, as `FluidTree::set_excision`.
    pub fn set_excision(&mut self, lapse: f64, radius: f64, centre: [f64; 3]) -> Result<(), String> {
        let p = &self.problem;
        let fp = [&[p.gamma, p.rho_atm, lapse, radius], &centre[..], &p.atm, &[p.strong_sqrt_gamma]].concat();
        self.cards.iter().zip(&mut self.work).try_for_each(|(card, w)| card.gpu.stream.memcpy_htod(&fp, &mut w.fp).map_err(err))
    }

    /// `f` for block `b` of level `l`.
    fn with(&mut self, l: usize, b: usize, f: impl FnOnce(&mut On, &mut Block) -> Result<(), String>) -> Result<(), String> {
        let Level { plan, blocks, .. } = &mut self.levels[l];
        let block = &mut blocks[b];
        let c = block.spot.card;
        let mut on = On { card: &self.cards[c], f: &self.kernels[c], p: &self.problem, bx: &plan.points.boxes[block.spot.bx], refined: l > 0, w: &mut self.work[c] };
        f(&mut on, block)
    }

    /// `f` for every block of level `l`.
    fn each(&mut self, l: usize, mut f: impl FnMut(&mut On, &mut Block) -> Result<(), String>) -> Result<(), String> {
        (0..self.levels[l].blocks.len()).try_for_each(|b| self.with(l, b, &mut f))
    }

    /// One step of the coarsest level by `dt`, as `FluidTree::step`. A failed recovery is reported when the step is complete, as the
    /// one that one card meets first; what the blocks then hold is not what one card holds, whose other boxes have not stepped on.
    pub fn step(&mut self, dt: f64) -> numerical_relativity::Result<()> {
        self.failure = None;
        self.advance(0, dt, 0.0, 0.0, &mut Vec::new())?;
        if let Some(failure) = self.failure.take() {
            return Err(failure.error);
        }
        // the boxes' budgets into the run's, in (level, index) order
        for level in &mut self.levels {
            for (i, bx) in level.plan.points.boxes.iter().enumerate() {
                let nc = bx.n - 1;
                let mut of_box = std::mem::take(&mut level.budget[i]);
                of_box.first_zero_flux = level.zeroed[i].take().map(|face| {
                    let x = face_centre(nc, bx.h, bx.origin, face / nc.pow(3), face % nc.pow(3));
                    [self.t, x[0], x[1], x[2]]
                });
                self.budget.add(&of_box);
            }
        }
        self.t += dt;
        Ok(())
    }

    /// `FluidTree`'s `advance` for every box of level l at once: one step by dt from the fraction s0 of the parent's step, ds of it
    /// long, then the finer levels' two half steps and their corrections. `halves`: which half step of its parent's each refined
    /// level is in.
    fn advance(&mut self, l: usize, dt: f64, s0: f64, ds: f64, halves: &mut Vec<usize>) -> Result<(), String> {
        let has_finer = l + 1 < self.levels.len();
        if has_finer {
            self.take_from_parents(l + 1, false)?;
            self.each(l, |on, b| on.clear(&mut b.own_flux))?;
        }
        if l > 0 {
            // the parent may have been corrected since the ghost cells were last filled
            self.fill(l, None, s0)?;
        }
        // (a, b, c) of u <- a*u0 + b*u_stage + c*rate, the weight of its fluxes, and the fraction of the step it reaches
        let stages = [((1.0, 0.0, dt), dt / 6.0, 1.0), ((0.75, 0.25, 0.25 * dt), dt / 6.0, 0.5), ((1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0 * dt), 2.0 / 3.0 * dt, 1.0)];
        for (k, (sum, weight, frac)) in stages.into_iter().enumerate() {
            self.each(l, |on, b| on.stage(b, Stage { k, sum, weight, lambda: dt / on.bx.h }))?;
            if l > 0 {
                self.fill(l, Some(k), s0 + frac * ds)?;
            } else {
                self.exchange(l, 0..self.levels[l].halos.count(), WRITE[k])?;
            }
        }
        let left_out = self.left_out;
        self.each(l, |on, b| on.recover(b, false, left_out))?;
        self.collect(l, dt, false, halves)?;
        if has_finer {
            self.take_from_parents(l + 1, true)?;
            self.each(l + 1, |on, b| on.clear(&mut b.up_flux))?;
            for half in 0..2 {
                halves.push(half);
                self.advance(l + 1, 0.5 * dt, 0.5 * half as f64, 0.5, halves)?;
                halves.pop();
            }
            self.give_to_parents(l + 1)?;
            self.exchange(l, 0..self.levels[l].halos.count(), 0)?;
            let has_children = self.levels[l].has_children.clone();
            self.each(l, |on, b| if has_children[b.spot.bx] { on.recover(b, true, left_out) } else { Ok(()) })?;
            self.collect(l, dt, true, halves)?;
        }
        Ok(())
    }

    /// The states before a step of level l − 1, or `after` it, into the patches of level l.
    fn take_from_parents(&mut self, l: usize, after: bool) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(l);
        let Level { blocks, patches, .. } = &mut below[0];
        let parcel = patches.as_ref().expect("a refined level");
        if !after {
            blocks.iter_mut().filter_map(|b| b.band.as_mut()).for_each(|band| std::mem::swap(&mut band.older, &mut band.old));
        }
        let sources = |r: usize| above[l - 1].blocks.iter().map(move |b| part(r, b, 0));
        parcel.send(&self.cards, &mut self.mail, 0..parcel.count(), sources, Tag::new(What::Patches, l, after as usize), self.left_out)?;
        for (i, b) in blocks.iter_mut().enumerate() {
            let card = &self.cards[b.spot.card];
            let cells = b.ghosts.as_mut().map(|g| if after { &mut g.new } else { &mut g.old });
            let points = b.band.as_mut().map(|b| if after { &mut b.new } else { &mut b.old });
            for (r, patch) in [cells, points].into_iter().enumerate() {
                let Some(patch) = patch else { continue };
                spoil(card, &mut patch.as_view_mut());
                parcel.deliver(&self.cards, &mut self.mail, r, i, &mut patch.as_view_mut(), self.left_out)?;
            }
        }
        Ok(())
    }

    /// The band (after stage k) and the ghost cells of level l at the fraction `s` of the parents' step, then the halos: the points
    /// first, because the ghost cells' fall-back needs the metric there. Without a stage: at the start of a step.
    fn fill(&mut self, l: usize, stage: Option<usize>, s: f64) -> Result<(), String> {
        let (state, left_out) = (stage.map_or(0, |k| WRITE[k]), self.left_out);
        // (the stage or the recovery after this takes the metric computed here)
        let metric = !self.problem.fixed && self.problem.prolongation == MC;
        let early = metric && left_out == LeftOut::MetricEarly;
        let points = 1..self.levels[l].halos.count();
        if !self.problem.fixed && stage.is_some() {
            let has_older = self.levels[l].has_older.clone();
            self.each(l, |on, b| on.band(b, state, has_older[b.spot.bx], s))?;
            if early {
                self.each(l, |on, b| on.metric(b, state))?;
            }
            self.exchange(l, points, state)?;
        }
        if left_out == LeftOut::GhostsLate {
            self.exchange(l, 0..1, state)?;
        }
        self.each(l, |on, b| {
            if metric && !(early && stage.is_some()) {
                on.metric(b, state)?;
            }
            on.ghosts(b, state, s, left_out)?;
            if early {
                on.metric(b, state)?;
            }
            Ok(())
        })?;
        if left_out == LeftOut::GhostsLate {
            return Ok(());
        }
        self.exchange(l, 0..1, state)
    }

    /// The restriction and the refluxing of level l into its parents.
    fn give_to_parents(&mut self, l: usize) -> Result<(), String> {
        self.each(l, |on, b| on.gather(b))?;
        let fixed = self.problem.fixed;
        let (above, below) = self.levels.split_at_mut(l);
        let Level { blocks, upward, has_older, .. } = &mut below[0];
        let parcel = upward.as_ref().expect("a refined level");
        let sources = |r: usize| {
            blocks.iter().map(move |b| match (r, fixed) {
                (0, _) => b.sums_or_u(&b.means),
                (1, false) => b.z[0].slice(fields(1, b.points())),
                _ => b.sums_or_u(&b.sums),
            })
        };
        parcel.send(&self.cards, &mut self.mail, 0..parcel.count(), sources, Tag::new(What::Restriction, l, 0), self.left_out)?;
        for (i, b) in above[l - 1].blocks.iter_mut().enumerate() {
            let points = b.points();
            for r in 0..parcel.count() {
                let mut to = match (r, fixed) {
                    (0, _) => b.u[0].as_view_mut(),
                    (1, false) => b.z[0].slice_mut(fields(1, points)),
                    _ => match &mut b.corrected {
                        Some(c) => c.sums.as_view_mut(),
                        None => continue,
                    },
                };
                parcel.deliver(&self.cards, &mut self.mail, r, i, &mut to, self.left_out)?;
            }
        }
        if !fixed {
            has_older.fill(true);
        }
        self.each(l - 1, |on, b| on.reflux(b))
    }

    /// These routes of the exchange within level l, of state `k`, from the blocks that own the values.
    fn exchange(&mut self, l: usize, routes: std::ops::Range<usize>, k: usize) -> Result<(), String> {
        let Self { cards, levels, mail, left_out, .. } = self;
        let Level { blocks, halos, .. } = &mut levels[l];
        let sources = |r: usize| blocks.iter().map(move |b| part(r, b, k));
        halos.send(cards, mail, routes.clone(), sources, Tag::new(What::Halos, l, k), *left_out)?;
        for (i, b) in blocks.iter_mut().enumerate() {
            let points = b.points();
            for r in routes.clone() {
                let mut to = match r {
                    0 => b.u[k].as_view_mut(),
                    _ => b.z[k].slice_mut(fields(r, points)),
                };
                halos.deliver(cards, mail, r, i, &mut to, *left_out)?;
            }
        }
        Ok(())
    }

    /// What the cards report of level l's step by `dt` (`closing`: of the recovery after the children's corrections): the outflow
    /// of level 0, the interventions, a failed recovery. The sums run in the order of `fluid_budget::reduce_box` and
    /// `fluid_budget::boundary_rows`.
    fn collect(&mut self, l: usize, dt: f64, closing: bool, halves: &[usize]) -> Result<(), String> {
        let Level { plan, blocks, has_children, .. } = &self.levels[l];
        let boxes = &plan.points.boxes;
        let stepped: Vec<bool> = has_children.iter().map(|&children| children || !closing).collect();
        let outflow = l == 0 && !closing;
        let m = boxes[0].n - 1 - 2 * self.problem.ghost;
        let mut flux = vec![0.0; if outflow { STATES * 6 * m * m } else { 0 }];
        let mut rows: Vec<Vec<[f64; 2]>> = boxes.iter().zip(&stepped).map(|(b, &on)| vec![[0.0; 2]; if on { PATHS * (b.n - 1).pow(2) } else { 0 }]).collect();
        let mut flags = vec![[[0i32; FLAGS]; RECOVERIES]; boxes.len()];
        for (c, w) in self.work.iter_mut().enumerate() {
            let s = &self.cards[c].gpu.stream;
            if outflow {
                for (i, v) in s.clone_dtoh(&w.outer).map_err(err)?.chunks_exact(w.outer_at.len().max(1)).enumerate() {
                    w.outer_at.iter().zip(v).for_each(|(face, v)| flux[i * 6 * m * m + face] = *v);
                }
            }
            let mine = || blocks.iter().filter(|b| b.spot.card == c && stepped[b.spot.bx]);
            let len = mine().map(|b| b.rows + row_values(&b.own)).max().unwrap_or(0);
            let theirs = if len > 0 { s.clone_dtoh(&w.rows.slice(0..len)).map_err(err)? } else { Vec::new() };
            for b in mine() {
                let (lo, size, nc) = (b.own.lo, b.own.size(), boxes[b.spot.bx].n - 1);
                for (t, v) in theirs[b.rows..b.rows + row_values(&b.own)].chunks_exact(2).enumerate() {
                    let (path, i, j) = (t / (size[0] * size[1]), t / size[1] % size[0], t % size[1]);
                    let row = &mut rows[b.spot.bx][(path * nc + lo[0] + i) * nc + lo[1] + j];
                    (row[0], row[1]) = (row[0] + v[0], row[1] + v[1]);
                }
            }
            for (all, one) in flags.iter_mut().flatten().zip(s.clone_dtoh(&w.flags).map_err(err)?.chunks_exact(FLAGS)) {
                (1..5).for_each(|k| all[k] += one[k]);
                (5..FLAGS).for_each(|k| all[k] = all[k].max(one[k]));
            }
            s.memset_zeros(&mut w.flags).map_err(err)?;
        }
        if outflow {
            for (stage, weight) in [dt / 6.0, dt / 6.0, 2.0 / 3.0 * dt].into_iter().enumerate() {
                let sums: Vec<f64> = flux[stage * 6 * m * m..][..6 * m * m].chunks_exact(m).map(row_sum).collect();
                self.budget.outflow += stage_outflow(&sums, weight, boxes[0].h);
            }
        }
        for i in (0..stepped.len()).filter(|&i| stepped[i]) {
            self.count(l, i, &rows[i], &flags[i], closing, halves)?;
        }
        Ok(())
    }

    /// What box (l, i) reports, from its rows of the budget and the flags of its recoveries.
    fn count(&mut self, l: usize, i: usize, rows: &[[f64; 2]], flags: &[[i32; FLAGS]; RECOVERIES], closing: bool, halves: &[usize]) -> Result<(), String> {
        let count = |k: usize| flags.iter().map(|f| f[k] as u64).sum::<u64>();
        self.excised |= count(1) != 0;
        self.resets = [self.resets[0] + count(2), self.resets[1] + count(3)];
        if let Some(cell) = flags.iter().find_map(|f| failed_point(f[FLAGS - 1])) {
            let when = self.when(l, i, closing, halves);
            if self.failure.as_ref().is_none_or(|f| when < f.when) {
                self.failure = Some(Failure { when, error: numerical_relativity::Error::in_box(l, i, self.message(l, i, cell)?) });
            }
        }
        let level = &mut self.levels[l];
        let (h, nc, budget) = (level.plan.points.boxes[i].h, level.plan.points.boxes[i].n - 1, &mut level.budget[i]);
        for (path, rows) in rows.chunks_exact(nc * nc).enumerate() {
            let (mut mass, mut cells) = (0.0, 0);
            for plane in rows.chunks_exact(nc) {
                let (mut plane_mass, mut plane_count) = (0.0, 0.0);
                for [a, b] in plane {
                    plane_mass += a;
                    plane_count += b;
                }
                mass += plane_mass;
                cells += plane_count as u64;
            }
            budget.cells[path] += cells;
            budget.mass[path] += mass * (h * h * h);
        }
        budget.zero_fluxes += count(4);
        if let Some(first) = flags.iter().map(|f| f[5] as usize).max().filter(|f| *f != 0) {
            level.zeroed[i].get_or_insert(3 * nc.pow(3) - first);
        }
        Ok(())
    }

    /// The place of a box's step, or of its `closing` recovery, among all those of a step of level 0 on one card: a box steps, then
    /// its children one after another, two half steps each, then its closing recovery.
    fn when(&self, l: usize, i: usize, closing: bool, halves: &[usize]) -> Vec<usize> {
        let mut path = vec![i; l + 1];
        for k in (0..l).rev() {
            path[k] = self.levels[k + 1].plan.points.boxes[path[k + 1]].parent;
        }
        let mut when: Vec<usize> = path[1..].iter().zip(halves).flat_map(|(&bx, &half)| [1, bx, half]).collect();
        when.push(if closing { 2 } else { 0 });
        when
    }

    /// The message of a recovery that failed in this cell of box (l, i).
    fn message(&self, l: usize, i: usize, cell: usize) -> Result<String, String> {
        let level = &self.levels[l];
        let bx = &level.plan.points.boxes[i];
        let nc = bx.n - 1;
        let c = [cell / (nc * nc), cell / nc % nc, cell % nc];
        let b = level.blocks.iter().find(|b| b.spot.bx == i && b.own.contains(c)).expect("every cell has an owner");
        let (s, p) = (&self.cards[b.spot.card].gpu.stream, b.cells.index(c));
        let u = s.clone_dtoh(&b.u[0].slice(FLUID * p..FLUID * (p + 1))).map_err(err)?;
        let met = s.clone_dtoh(&b.met.slice(MSZ * p..MSZ * (p + 1))).map_err(err)?;
        Ok(crate::fluid_tree::failure(l, i, c, nc, bx.h, bx.origin, &u, &met))
    }

    /// State `k` of the spacetime of box (l, i), as `Z4cGrid::raw`.
    fn spacetime(&self, l: usize, i: usize, k: usize) -> Result<Vec<f64>, String> {
        let level = &self.levels[l];
        let n = level.plan.points.boxes[i].n;
        let mut raw = vec![0.0; Z4C_FIELDS * n.pow(3)];
        for b in level.blocks.iter().filter(|b| b.spot.bx == i) {
            let (z, points) = (self.cards[b.spot.card].gpu.stream.clone_dtoh(&b.z[k]).map_err(err)?, b.points());
            for i in b.spot.own.iter() {
                let (p, q) = (whole(i, n), b.spot.stored.index(i));
                (0..Z4C_FIELDS).for_each(|v| raw[p * Z4C_FIELDS + v] = z[v * points + q]);
            }
        }
        Ok(raw)
    }

    /// Copy the state into `ft`, which has the same boxes, as [`crate::fluid_tree::GpuFluidTree::download_into`].
    pub fn download_into(&self, ft: &mut FluidTree) -> Result<(), String> {
        for (l, level) in self.levels.iter().enumerate() {
            for (i, bx) in level.plan.points.boxes.iter().enumerate() {
                assert_eq!((ft.tree.levels[l][i].grid.n(), ft.tree.levels[l][i].origin), (bx.n, bx.origin), "box ({l}, {i}): the layouts differ");
                if !self.problem.fixed {
                    ft.tree.levels[l][i].grid.raw_mut().copy_from_slice(&self.spacetime(l, i, 0)?);
                }
                let older = if level.has_older[i] { Some(self.spacetime(l - 1, bx.parent, BEFORE)?) } else { None };
                ft.tree.set_older(l, i, older);
                ft.fluids[l][i].excised = self.excised;
            }
            for b in &level.blocks {
                let read = |v: &CudaSlice<f64>| self.cards[b.spot.card].gpu.stream.clone_dtoh(v).map_err(err);
                let (u, q, f) = (read(&b.u[0])?, read(&b.q)?, &mut ft.fluids[l][b.spot.bx]);
                for i in b.own.iter() {
                    let (p, at) = (whole(i, f.nc), FLUID * b.cells.index(i));
                    f.u[p].copy_from_slice(&u[at..at + FLUID]);
                    f.q[p].copy_from_slice(&q[at..at + FLUID]);
                }
            }
        }
        ft.tree.t = self.t;
        [ft.resets_covered, ft.resets_strong] = self.resets;
        ft.budget = self.budget.clone();
        Ok(())
    }

    /// Whether the excision has acted, as `FluidTree::excised`.
    pub fn excised(&self) -> bool {
        self.excised
    }

    /// The rest-mass budget since the start of the run, as `FluidTree::budget`.
    pub fn budget(&self) -> FluidBudget {
        self.budget.clone()
    }

    /// The cards and the blocks on them, for the run's log.
    pub fn describe(&self) -> String {
        run::describe(self.cards.iter().map(|c| (c.number, &c.name[..], true)), self.levels.iter().map(|l| l.plan.spots()))
    }
}

impl Drop for BlockedFluidTree {
    /// A card may still be copying from another card's mail.
    fn drop(&mut self) {
        let _ = self.cards.iter().try_for_each(|c| c.synchronize());
    }
}

/// `fluid_cells.cu` for blocks: where a kernel takes a brick, its numbers follow the box's size.
fn fluid_source(left_out: LeftOut) -> String {
    let brick = "sx sy sz mx my mz lx ly lz px py pz".replace(' ', ", int ");
    let cells = FLUID_CELLS_SRC.replace("BRICK int nc", &format!("int nc, int {brick}")).replace("BRICK int n,", &format!("int n, int {brick},"));
    let cells = cells.replace("PATCH int pnc", "int qx, int qy, int qz, int rx, int ry, int rz");
    // (the mistakes of the tests)
    let cells = match left_out {
        LeftOut::HalosCounted => cells.replace("&& FC_OWNED(p)", ""),
        LeftOut::HaloRecovery => cells.replace("#define FC_RECOVERED(p) true", "#define FC_RECOVERED(p) FC_OWNED(p)"),
        _ => cells,
    };
    format!("#define FLUID_BLOCKS\n{}\n{cells}\n{}", kernel_source(), include_str!("star_fluid.cu"))
}

/// The state of box (l, i) before its last step, which its children keep as their time history; None if they have none.
fn history(ft: &FluidTree, l: usize, i: usize) -> Result<Option<&[f64]>, String> {
    let mut all = (0..ft.tree.levels[l + 1].len()).filter(|&c| ft.tree.levels[l + 1][c].parent == i).filter_map(|c| ft.tree.older(l + 1, c));
    let first = all.next();
    match all.any(|o| first.is_some_and(|f| f.iter().zip(o).any(|(a, b)| a.to_bits() != b.to_bits()))) {
        true => Err(format!("level {}: children of box {i} with different time histories", l + 1)),
        false => Ok(first),
    }
}

/// What route r of the exchange sends of state `k` of `b` ([`BlockedFluidTree::route`]).
fn part(r: usize, b: &Block, k: usize) -> CudaView<'_, f64> {
    match r {
        0 => b.u[k].as_view(),
        _ => b.z[k].slice(fields(r, b.points())),
    }
}

/// The values of a spacetime of so many points that route r carries: all fields, χ and the conformal metric, or the lapse.
fn fields(r: usize, points: usize) -> std::ops::Range<usize> {
    match r {
        1 => 0..Z4C_FIELDS * points,
        2 => 0..Z_KHAT * points,
        _ => Z_ALPHA * points..(Z_ALPHA + 1) * points,
    }
}

/// Values of a block's rows of the budget: two for every path and column of its cells.
fn row_values(own: &Brick) -> usize {
    let s = own.size();
    2 * PATHS * s[0] * s[1]
}

/// The outer faces of the active cells of a box: the face's place in the order of `fluid_budget::boundary_rows`, its axis, and
/// the cell above it.
fn outer_faces(nc: usize, ghost: usize) -> impl Iterator<Item = (usize, usize, [usize; 3])> {
    let m = nc - 2 * ghost;
    (0..6 * m * m).map(move |face| {
        let (axis, side, i, j) = (face / (2 * m * m), face / (m * m) % 2, face / m % m, face % m);
        let mut c = [0; 3];
        c[axis] = if side == 0 { ghost } else { nc - ghost };
        c[(axis + 1) % 3] = ghost + i;
        c[(axis + 2) % 3] = ghost + j;
        (face, axis, c)
    })
}

/// The sum from +0.0, one after another.
fn row_sum(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |s, x| s + x)
}

#[cfg(test)]
mod tests;
