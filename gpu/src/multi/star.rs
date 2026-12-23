//! [`BlockedFluidTree`]: a star (the cell-centred fluid coupled to Z4c, [`FluidTree`]) on one level in blocks on several cards.
//!
//! The box is cut along x and y at even points; along z it stays whole, so that every row of the rest-mass budget lies in one
//! block. A block owns the points [lo, hi) and the cells with the same indices (cell i lies between points i and i + 1). It
//! stores 3 points more on all sides, and a 4th above for the higher-order reconstructions, of which only the metric and the
//! lapse travel (the recovery in the outermost halo cell reads them); and every cell whose corners it stores.
//!
//! A stage computes in every block what [`crate::fluid_tree::GpuFluidTree`] computes in the box: the recovery also in the halo
//! cells, a face between two blocks twice. Only u and the spacetime travel. What is counted is counted by the owner; the
//! budget's and the outflow's sums are put together on the processor in the one-card order.

use super::cuts::{Brick, Cuts, HALO};
use super::here::Here;
use super::layout::{Options, Spot};
use super::link::{Tag, What};
use super::route::{Copy, List, Mail, Major, Parcel, Post, Slots};
use super::tree::{place, spoil};
use super::{err, run, stage, Card, LeftOut};
use crate::device::{CudaFunction, CudaSlice, CudaView, PushKernelArg};
use crate::fluid::{failed_point, kernel_source, SourceFields};
use crate::fluid_tree::{kernel_set, FLUID_CELLS_SRC, MSZ, NF, VSZ};
use crate::{blocks, newrad_weights, z4c_source, Gpu, GpuMatter, BAND};
use numerical_relativity::hydro::fluid_budget::{face_centre, stage_outflow, FluidBudget, PATHS};
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::spacetime::z4c::{Z4C_FIELDS, Z_ALPHA, Z_KHAT};

/// Values per cell of the conserved and of the primitive variables.
const FLUID: usize = 5;
/// The states of a block: a step's start, and two between its stages; the last stage ends in the second.
const STATES: usize = 3;
/// Which state stage k reads and which it writes.
const READ: [usize; 3] = [0, 1, 2];
const WRITE: [usize; 3] = [1, 2, 1];
/// The integers a recovery launch and the faces after it report ([`crate::fluid_tree`]'s `flag`), and the recovery launches of
/// a step: one per stage and one at its end.
const FLAGS: usize = 7;
const RECOVERIES: usize = 4;

/// The blocks of a star's box.
#[derive(Clone, Debug)]
pub struct StarPlan {
    /// Points per side.
    pub n: usize,
    /// The blocks, in points.
    pub spots: Vec<Spot>,
    cuts: Cuts,
}

impl StarPlan {
    /// A box of `n` points per side with `above` layers of halo points above a block, cut into about `options.block_points` per
    /// side or, without them, into one block per card with the least surface.
    pub fn new(n: usize, above: usize, options: &Options, speeds: &[f64]) -> Self {
        let most = Cuts::most(n);
        let [x, y] = match options.block_points {
            Some(target) => [((n as f64 / target.max(1) as f64).round() as usize).clamp(1, most); 2],
            None => least_surface(speeds.len(), most),
        };
        Self::cut(n, above, [x, y, 1], options, speeds)
    }

    fn cut(n: usize, above: usize, pieces: [usize; 3], options: &Options, speeds: &[f64]) -> Self {
        let cuts = Cuts::at(pieces.map(|k| (0..=k).map(|i| if i == k { n } else { 2 * (i * n / (2 * k)) }).collect()));
        let own = cuts.blocks();
        let cards = (options.assign)(&own, speeds);
        let stored = |own: &Brick| Brick { lo: own.lo.map(|v| v.saturating_sub(HALO)), hi: own.hi.map(|v| (v + above).min(n)) };
        Self { n, spots: own.iter().zip(cards).map(|(own, card)| Spot { bx: 0, card, own: *own, stored: stored(own) }).collect(), cuts }
    }

    /// Every halo point from its owner: those within [`HALO`] of the block (`fourth`: the others).
    pub fn points(&self, fourth: bool) -> Vec<Copy> {
        self.halo(|s| s.stored, |s, i| (0..3).any(|a| i[a] >= s.own.hi[a] + HALO) == fourth)
    }

    /// Every halo cell from its owner.
    pub fn cells(&self) -> Vec<Copy> {
        self.halo(|s| cells(&s.stored), |_, _| true)
    }

    /// What `stored` of a block holds besides its own, where `wanted`.
    fn halo(&self, stored: impl Fn(&Spot) -> Brick, wanted: impl Fn(&Spot, [usize; 3]) -> bool) -> Vec<Copy> {
        let mut copies = Vec::new();
        for (to, s) in self.spots.iter().enumerate() {
            let here = stored(s);
            for i in here.iter().filter(|&i| !s.own.contains(i) && wanted(s, i)) {
                let from = self.cuts.owner(i);
                copies.push(Copy { from, at: stored(&self.spots[from]).index(i), to, to_at: here.index(i) });
            }
        }
        copies
    }
}

/// The cells between the points of `b`.
fn cells(b: &Brick) -> Brick {
    Brick { lo: b.lo, hi: b.hi.map(|v| v - 1) }
}

/// Pieces along x and y, at most `most` on each: as near to `cards` blocks as possible, then with the least surface.
fn least_surface(cards: usize, most: usize) -> [usize; 2] {
    let pairs = (1..=most).flat_map(|x| (1..=x).map(move |y| [x, y]));
    pairs.filter(|k| k[0] * k[1] <= cards).max_by_key(|k| (k[0] * k[1], std::cmp::Reverse(k[0] + k[1]))).expect("one block")
}

/// A brick of a box as `fluid_cells.cu` takes it with `FLUID_BLOCKS`: what is stored, then what is owned.
type At = [i32; 12];

fn at(stored: &Brick, own: &Brick) -> At {
    let v = [place(stored), place(own)].concat();
    v.try_into().expect("two bricks")
}

/// One block: its spacetime field-major on the stored points, its fluid cell-major on the stored cells.
struct Block {
    spot: Spot,
    /// The stored and the owned cells.
    cells: Brick,
    own: Brick,
    at_cells: At,
    at_points: At,
    z: [CudaSlice<f64>; STATES],
    u: [CudaSlice<f64>; STATES],
    q: CudaSlice<f64>,
    met: CudaSlice<f64>,
    /// `FluidTree::covered_mask` and `FluidTree::composite_mask`.
    cov: CudaSlice<i32>,
    comp: CudaSlice<i32>,
    /// NewRad weights of the own points (one value without NewRad).
    w: CudaSlice<f64>,
    /// Its outer faces of the active region: their places among its face fluxes and in the card's [`Work::outer`].
    outer: Option<List>,
    /// Where its rows of the budget start in [`Work::rows`].
    rows: usize,
}

impl Block {
    fn points(&self) -> usize {
        self.spot.stored.points()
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
    /// The budget's rows of every block.
    rows: CudaSlice<f64>,
    /// The rest-mass flux through the outer faces on this card, stage after stage, and which faces those are.
    outer: CudaSlice<f64>,
    outer_at: Vec<usize>,
    /// [`FLAGS`] integers for each of the step's [`RECOVERIES`].
    flags: CudaSlice<i32>,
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
        stress_cells = "fc_stress_cells",
        stress_points = "fc_stress_points",
        budget_rows = "fc_budget_rows",
        eos_set = "eos_set",
    }
    extra {
        stage: CudaFunction,
    }
}

/// What every block needs to know of the run.
struct Problem {
    n: usize,
    h: f64,
    origin: [f64; 3],
    ghost: usize,
    gamma: f64,
    /// Reconstruction, Riemann solver, positivity, as [`crate::fluid_tree::GpuFluidTree`]'s `scheme`.
    scheme: (i32, i32, i32),
    equations: stage::Equations,
    newrad: bool,
    rho_atm: f64,
    atm: [f64; 9],
    strong_sqrt_gamma: f64,
}

/// A star on one level in blocks on several cards; it steps as [`crate::fluid_tree::GpuFluidTree`], computationally equivalent
/// to it and to `FluidTree::step`.
pub struct BlockedFluidTree {
    pub t: f64,
    problem: Problem,
    cards: Here<Card>,
    kernels: Vec<Kernels>,
    plan: StarPlan,
    blocks: Vec<Block>,
    work: Vec<Work>,
    halos: Parcel,
    mail: Mail,
    excised: bool,
    resets: [u64; 2],
    budget: FluidBudget,
    left_out: LeftOut,
}

/// Why a star cannot run on several cards.
fn refused(ft: &FluidTree) -> Option<&'static str> {
    let f = &ft.fluids[0][0];
    let not_yet = [
        (ft.tree.levels.len() > 1, "a star on more than one level"),
        (ft.cowling, "a star on a fixed spacetime"),
        (f.eos.is_tabulated(), "a tabulated equation of state"),
        (f.mhd.is_some(), "a magnetic field"),
        (ft.leakage.is_some() || ft.m1.is_some(), "neutrinos"),
    ];
    not_yet.iter().find(|x| x.0).map(|x| x.1)
}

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
        let (f, node) = (&ft.fluids[0][0], &ft.tree.levels[0][0]);
        let (grid, n) = (&node.grid, node.grid.n());
        if 3 * f.nc.pow(3) > i32::MAX as usize {
            return Err(format!("a box of {n} points per side is too large: its faces are numbered with 32 bits"));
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
        let above = HALO + (f.ghost() > HALO) as usize;
        let mut plan = StarPlan::new(n, above, &options, &speeds);
        if left_out == LeftOut::CutAlongZ {
            plan = StarPlan::cut(n, above, [1, 1, speeds.len()], &options, &speeds);
        }
        let problem = Problem {
            n,
            h: grid.h(),
            origin: node.origin,
            ghost: f.ghost(),
            gamma: f.eos.gamma_arg(),
            scheme: (f.scheme.reconstruction.code(), f.scheme.riemann.code(), f.scheme.positivity as i32),
            equations: stage::Equations::new(&ft.params, ft.eps_ko),
            newrad: grid.radpower().is_some(),
            rho_atm: f.rho_atm,
            atm: f.atm.gpu_params(),
            strong_sqrt_gamma: f.strong_sqrt_gamma,
        };
        let halos = Self::route(&cards, &plan, above, left_out)?;
        let mut mail = Mail::new(&cards, 1, None)?;
        mail.fit(&cards, &halos.slots)?;
        let weights = grid.radpower().map(|power| newrad_weights(n, problem.h, power));
        let (blocks, work) = Self::upload(ft, &cards, &plan, &problem, weights.as_deref())?;
        let resets = [ft.covered_resets(), ft.strong_field_resets()];
        let mut me = Self { t: ft.tree.t, problem, cards, kernels, plan, blocks, work, halos, mail, excised: ft.excised(), resets, budget: ft.budget.clone(), left_out };
        me.set_excision(f.excision_lapse, f.excision_radius, f.excision_centre)?;
        Ok(me)
    }

    /// The exchange after a stage: u in the halo cells, the spacetime in the halo points, and of the 4th layer above χ and the
    /// conformal metric, and the lapse.
    fn route(cards: &Here<Card>, plan: &StarPlan, above: usize, left_out: LeftOut) -> Result<Parcel, String> {
        let on: Vec<usize> = plan.spots.iter().map(|s| s.card).collect();
        let post = |copies: Vec<Copy>, nf| Post::new(cards, cards.numbers().end, &copies, &on, &on, nf, "the star's halos");
        let mut near = plan.points(false);
        if left_out == LeftOut::ThirdLayer {
            near.retain(|c| {
                let s = &plan.spots[c.to];
                let i = s.stored.at(c.to_at);
                (0..3).all(|a| i[a] + HALO > s.own.lo[a] && i[a] < s.own.hi[a] + HALO - 1)
            });
        }
        let mut routes = vec![post(plan.cells(), FLUID)?.of_points(), post(near, Z4C_FIELDS)?];
        if above > HALO && left_out != LeftOut::FourthLayer {
            routes.extend([post(plan.points(true), Z_KHAT)?, post(plan.points(true), 1)?]);
        }
        Ok(Parcel::new(routes))
    }

    /// The blocks with the state of `ft` (halos too), and the work arrays of every card.
    fn upload(ft: &FluidTree, cards: &Here<Card>, plan: &StarPlan, p: &Problem, weights: Option<&[f64]>) -> Result<(Vec<Block>, Vec<Work>), String> {
        let what = "the star";
        let (f, raw) = (&ft.fluids[0][0], ft.tree.levels[0][0].grid.raw());
        let (n, nc) = (p.n, f.nc);
        let whole = |i: [usize; 3], n: usize| (i[0] * n + i[1]) * n + i[2];
        let (covered, composite) = (ft.covered_mask(0, 0), ft.composite_mask(0, 0));
        // per card: rows of the budget, outer faces, and the points and cells of its largest block
        let (mut rows, mut outer_at, mut most) = (vec![0; cards.numbers().end], vec![Vec::new(); cards.numbers().end], vec![[1; 2]; cards.numbers().end]);
        let mut made = Vec::new();
        for spot in &plan.spots {
            let (c, card, stored) = (spot.card, &cards[spot.card], cells(&spot.stored));
            let own = spot.own.common(&Brick { lo: [0; 3], hi: [nc; 3] });
            let (points, ncells) = (spot.stored.points(), stored.points());
            let mut z = vec![f64::NAN; NF * points];
            for (q, i) in spot.stored.iter().enumerate() {
                (0..Z4C_FIELDS).for_each(|v| z[v * points + q] = raw[whole(i, n) * Z4C_FIELDS + v]);
            }
            let of_cells = |v: &[[f64; FLUID]]| stored.iter().flat_map(|i| v[whole(i, nc)]).collect::<Vec<f64>>();
            let mask = |m: &[bool]| stored.iter().map(|i| (!m.is_empty() && m[whole(i, nc)]) as i32).collect::<Vec<i32>>();
            let mut list = Slots::default();
            for (face, axis, i) in outer_faces(nc, p.ghost).filter(|x| own.contains(x.2)) {
                list.at.push((axis * ncells + stored.index(i)) as i32);
                list.slot.push(outer_at[c].len() as i32);
                outer_at[c].push(face);
            }
            let states = |first: &Vec<f64>| Ok::<_, String>([card.numbers(first, what)?, card.zeros(first.len(), what)?, card.zeros(first.len(), what)?]);
            made.push(Block {
                spot: *spot,
                cells: stored,
                own,
                at_cells: at(&stored, &own),
                at_points: at(&spot.stored, &spot.own),
                z: states(&z)?,
                u: states(&of_cells(&f.u))?,
                q: card.numbers(&of_cells(&f.q), what)?,
                met: card.zeros(MSZ * ncells, what)?,
                cov: card.indices(&mask(&covered), what)?,
                comp: card.indices(&mask(&composite), what)?,
                w: card.numbers(&weights.map_or(vec![0.0], |w| spot.own.iter().map(|i| w[whole(i, n)]).collect()), what)?,
                outer: List::new(card, &list, what)?,
                rows: rows[c],
            });
            rows[c] += row_values(&own);
            most[c] = [most[c][0].max(points), most[c][1].max(ncells)];
        }
        let share = |c: usize| {
            let (card, [points, ncells], outer_at) = (&cards[c], most[c], std::mem::take(&mut outer_at[c]));
            let zeros = |len: usize| card.zeros(len.max(1), what);
            Ok(Work {
                vert: zeros(VSZ * points)?,
                faces: zeros(3 * FLUID * ncells)?,
                k: zeros(FLUID * ncells)?,
                cs: zeros((NF - Z4C_FIELDS) * ncells)?,
                code: card.indices(&vec![0; ncells], what)?,
                dm: zeros(ncells)?,
                fp: zeros(17)?,
                none: [zeros(1)?, zeros(1)?, zeros(1)?, zeros(1)?],
                rows: zeros(rows[c])?,
                outer: zeros(STATES * outer_at.len())?,
                outer_at,
                flags: card.indices(&vec![0; FLAGS * RECOVERIES], what)?,
            })
        };
        let work = cards.numbers().map(share).collect::<Result<_, String>>()?;
        Ok((made, work))
    }

    /// The hydro-excision, as `FluidTree::set_excision`.
    pub fn set_excision(&mut self, lapse: f64, radius: f64, centre: [f64; 3]) -> Result<(), String> {
        let p = &self.problem;
        let fp = [&[p.gamma, p.rho_atm, lapse, radius], &centre[..], &p.atm, &[p.strong_sqrt_gamma]].concat();
        self.cards.iter().zip(&mut self.work).try_for_each(|(card, w)| card.gpu.stream.memcpy_htod(&fp, &mut w.fp).map_err(err))
    }

    /// One step by `dt`, as `FluidTree::step`.
    pub fn step(&mut self, dt: f64) -> numerical_relativity::Result<()> {
        // (a, b, c) of u ← a·u0 + b·u_stage + c·rate
        let stages = [(1.0, 0.0, dt), (0.75, 0.25, 0.25 * dt), (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0 * dt)];
        for (k, sum) in stages.into_iter().enumerate() {
            for b in 0..self.blocks.len() {
                self.stage(b, k, sum, dt / self.problem.h)?;
            }
            self.exchange(k)?;
        }
        for b in 0..self.blocks.len() {
            self.finish(b)?;
        }
        self.collect(dt).map_err(|e| numerical_relativity::Error::in_box(0, 0, e))?;
        self.t += dt;
        Ok(())
    }

    /// The states written by stage k from the blocks that own them.
    fn exchange(&mut self, k: usize) -> Result<(), String> {
        let Self { cards, halos, mail, blocks, left_out, .. } = self;
        let sources = |r: usize| blocks.iter().map(move |b| part(r, b, WRITE[k]));
        halos.send(cards, mail, sources, Tag::new(What::Halos, 0, k), *left_out)?;
        for (i, b) in blocks.iter_mut().enumerate() {
            let points = b.points();
            for r in 0..halos.count() {
                let mut to = match r {
                    0 => b.u[WRITE[k]].as_view_mut(),
                    _ => b.z[WRITE[k]].slice_mut(fields(r, points)),
                };
                halos.deliver(cards, mail, r, i, &mut to, *left_out)?;
            }
        }
        Ok(())
    }

    /// Stage k of block b: out = c.0·(the step's start) + c.1·(the state it reads) + c.2·rate.
    fn stage(&mut self, b: usize, k: usize, c: (f64, f64, f64), lambda: f64) -> Result<(), String> {
        let (b, p) = (&mut self.blocks[b], &self.problem);
        let (card, w, f) = (&self.cards[b.spot.card], &mut self.work[b.spot.card], &self.kernels[b.spot.card]);
        let s = &card.gpu.stream;
        let (nc, ncells, ghost, src, tab) = ((p.n - 1) as i32, b.cells.points(), p.ghost as i32, Z4C_FIELDS as i32, 0);
        for v in [&mut b.z[WRITE[k]], &mut b.u[WRITE[k]], &mut w.faces, &mut w.k, &mut w.cs] {
            // what a launch leaves out is NaN in emulation
            spoil(card, &mut v.as_view_mut());
        }
        metric(card, f, p, b, w, READ[k])?;
        let [dye, ye, lt, faces_ye] = &mut w.none;
        let mut l = s.launch_builder(&f.to_prim);
        l.arg(&b.u[READ[k]]).arg(&mut b.q).arg(&b.met).arg(&nc);
        b.at_cells.iter().for_each(|v| {
            l.arg(v);
        });
        let mut flags = w.flags.slice_mut(FLAGS * k..FLAGS * (k + 1));
        l.arg(&p.h).arg(&p.origin[0]).arg(&p.origin[1]).arg(&p.origin[2]).arg(&w.fp).arg(&mut flags).arg(&b.cov);
        l.arg(&*dye).arg(&mut *ye).arg(&mut *lt).arg(&tab);
        unsafe { l.launch(blocks(ncells)) }.map_err(err)?;
        let mut l = s.launch_builder(&f.faces);
        l.arg(&b.u[READ[k]]).arg(&b.q).arg(&b.met).arg(&mut w.faces).arg(&nc);
        b.at_cells.iter().for_each(|v| {
            l.arg(v);
        });
        l.arg(&p.gamma).arg(&ghost).arg(&p.scheme.0).arg(&p.scheme.1).arg(&p.scheme.2).arg(&lambda).arg(&mut flags);
        l.arg(&*ye).arg(&*lt).arg(&mut *faces_ye).arg(&tab);
        unsafe { l.launch(blocks(3 * ncells)) }.map_err(err)?;
        if let Some(outer) = &b.outer {
            let (stage, faces) = (w.outer_at.len(), w.faces.slice(0..3 * FLUID * ncells));
            let to = &mut w.outer.slice_mut(stage * k..stage * (k + 1));
            outer.launch(&card.gpu, &card.pack, to, &faces, Major::Point.strides(faces.len(), FLUID), 1)?;
        }
        let mut l = s.launch_builder(&f.rhs);
        l.arg(&b.u[READ[k]]).arg(&b.q).arg(&b.met).arg(&w.faces).arg(&mut w.k).arg(&nc);
        b.at_cells.iter().for_each(|v| {
            l.arg(v);
        });
        l.arg(&p.h).arg(&p.gamma).arg(&ghost).arg(&*ye).arg(&*lt).arg(&*faces_ye).arg(&mut *dye).arg(&tab);
        unsafe { l.launch(blocks(ncells)) }.map_err(err)?;
        let mut l = s.launch_builder(&f.stress_cells);
        l.arg(&b.q).arg(&b.met).arg(&mut w.cs).arg(&nc);
        b.at_cells.iter().for_each(|v| {
            l.arg(v);
        });
        l.arg(&p.gamma).arg(&*ye).arg(&*lt).arg(&tab);
        unsafe { l.launch(blocks(ncells)) }.map_err(err)?;
        let mut l = s.launch_builder(&f.stress_points);
        l.arg(&w.cs).arg(&mut b.z[READ[k]]).arg(&nc);
        b.at_cells.iter().for_each(|v| {
            l.arg(v);
        });
        l.arg(&src);
        unsafe { l.launch(blocks(b.spot.stored.points())) }.map_err(err)?;
        let (start, x, out) = of_stage(&mut b.z, k);
        let (n, band, nf, newrad) = (p.n as i32, BAND as i32, NF as i32, p.newrad as i32);
        let stage::Equations { flags: gauge, numbers, eps_ko } = &p.equations;
        let mut l = s.launch_builder(&f.stage);
        l.arg(x).arg(start).arg(x).arg(out).arg(&b.w);
        b.at_points.iter().for_each(|v| {
            l.arg(v);
        });
        l.arg(&n).arg(&band).arg(&nf).arg(&p.h).arg(eps_ko);
        l.arg(&numbers[0]).arg(&numbers[1]).arg(&numbers[2]).arg(&numbers[3]);
        l.arg(&gauge[0]).arg(&gauge[1]).arg(&gauge[2]).arg(&newrad).arg(&c.0).arg(&c.1).arg(&c.2);
        unsafe { l.launch(blocks(b.spot.own.points())) }.map_err(err)?;
        let (start, x, out) = of_stage(&mut b.u, k);
        let len = (FLUID * ncells) as i64;
        let mut l = s.launch_builder(&f.lin);
        l.arg(out).arg(start).arg(&c.0).arg(x).arg(&c.1).arg(&w.k).arg(&c.2).arg(&len);
        unsafe { l.launch(blocks(FLUID * ncells)) }.map(|_| ()).map_err(err)
    }

    /// The end of the step in block b, as `CellFluid::update_primitives`: the recovery, and its rows of the budget.
    fn finish(&mut self, b: usize) -> Result<(), String> {
        let (b, p) = (&mut self.blocks[b], &self.problem);
        let (card, w, f) = (&self.cards[b.spot.card], &mut self.work[b.spot.card], &self.kernels[b.spot.card]);
        let (nc, ncells, tab) = ((p.n - 1) as i32, b.cells.points(), 0);
        b.z.swap(0, WRITE[2]);
        b.u.swap(0, WRITE[2]);
        metric(card, f, p, b, w, 0)?;
        let [dye, ye, lt, _] = &mut w.none;
        let mut l = card.gpu.stream.launch_builder(&f.update);
        l.arg(&mut b.u[0]).arg(&mut b.q).arg(&b.met).arg(&nc);
        b.at_cells.iter().for_each(|v| {
            l.arg(v);
        });
        let mut flags = w.flags.slice_mut(FLAGS * (RECOVERIES - 1)..FLAGS * RECOVERIES);
        l.arg(&p.h).arg(&p.origin[0]).arg(&p.origin[1]).arg(&p.origin[2]).arg(&w.fp).arg(&mut flags).arg(&b.cov);
        l.arg(&mut w.code).arg(&mut w.dm).arg(dye).arg(ye).arg(lt).arg(&tab);
        unsafe { l.launch(blocks(ncells)) }.map_err(err)?;
        let len = row_values(&b.own);
        let mut l = card.gpu.stream.launch_builder(&f.budget_rows);
        let mut rows = w.rows.slice_mut(b.rows..b.rows + len);
        l.arg(&w.code).arg(&w.dm).arg(&b.comp).arg(&mut rows).arg(&nc);
        b.at_cells.iter().for_each(|v| {
            l.arg(v);
        });
        unsafe { l.launch(blocks(len / 2)) }.map(|_| ()).map_err(err)
    }

    /// What the cards report of the step by `dt`: the outflow, the interventions, a failed recovery. The sums run in the order of
    /// `fluid_budget::reduce_box` and `fluid_budget::boundary_rows`.
    fn collect(&mut self, dt: f64) -> Result<(), String> {
        let Problem { n, h, origin, ghost, .. } = self.problem;
        let (nc, m) = (n - 1, n - 1 - 2 * ghost);
        let (mut flux, mut rows, mut flags) = (vec![0.0; STATES * 6 * m * m], vec![[0.0; 2]; PATHS * nc * nc], [[0i32; FLAGS]; RECOVERIES]);
        for (c, w) in self.work.iter_mut().enumerate() {
            let s = &self.cards[c].gpu.stream;
            for (i, v) in s.clone_dtoh(&w.outer).map_err(err)?.chunks_exact(w.outer_at.len().max(1)).enumerate() {
                w.outer_at.iter().zip(v).for_each(|(face, v)| flux[i * 6 * m * m + face] = *v);
            }
            let theirs = s.clone_dtoh(&w.rows).map_err(err)?;
            for b in self.blocks.iter().filter(|b| b.spot.card == c) {
                let (lo, size) = (b.own.lo, b.own.size());
                for (t, v) in theirs[b.rows..b.rows + row_values(&b.own)].chunks_exact(2).enumerate() {
                    let (path, i, j) = (t / (size[0] * size[1]), t / size[1] % size[0], t % size[1]);
                    let row = &mut rows[(path * nc + lo[0] + i) * nc + lo[1] + j];
                    (row[0], row[1]) = (row[0] + v[0], row[1] + v[1]);
                }
            }
            for (all, one) in flags.iter_mut().zip(s.clone_dtoh(&w.flags).map_err(err)?.chunks_exact(FLAGS)) {
                (1..5).for_each(|k| all[k] += one[k]);
                (5..FLAGS).for_each(|k| all[k] = all[k].max(one[k]));
            }
            s.memset_zeros(&mut w.flags).map_err(err)?;
        }
        for (stage, weight) in [dt / 6.0, dt / 6.0, 2.0 / 3.0 * dt].into_iter().enumerate() {
            let sums: Vec<f64> = flux[stage * 6 * m * m..][..6 * m * m].chunks_exact(m).map(row_sum).collect();
            self.budget.outflow += stage_outflow(&sums, weight, h);
        }
        let mut step = FluidBudget::default();
        for (path, rows) in rows.chunks_exact(nc * nc).enumerate() {
            let (mut mass, mut count) = (0.0, 0);
            for plane in rows.chunks_exact(nc) {
                let (mut plane_mass, mut plane_count) = (0.0, 0.0);
                for [a, b] in plane {
                    plane_mass += a;
                    plane_count += b;
                }
                mass += plane_mass;
                count += plane_count as u64;
            }
            step.cells[path] += count;
            step.mass[path] += mass * (h * h * h);
        }
        let count = |k: usize| flags.iter().map(|f| f[k] as u64).sum::<u64>();
        self.excised |= count(1) != 0;
        self.resets = [self.resets[0] + count(2), self.resets[1] + count(3)];
        if let Some(cell) = flags.iter().find_map(|f| failed_point(f[FLAGS - 1])) {
            return Err(self.failure(cell)?);
        }
        step.zero_fluxes = count(4);
        let cells = nc.pow(3);
        step.first_zero_flux = flags.iter().map(|f| f[5] as usize).max().filter(|f| *f != 0).map(|f| {
            let face = 3 * cells - f;
            let x = face_centre(nc, h, origin, face / cells, face % cells);
            [self.t, x[0], x[1], x[2]]
        });
        self.budget.add(&step);
        Ok(())
    }

    /// The message of a recovery that failed in this cell of the box.
    fn failure(&self, cell: usize) -> Result<String, String> {
        let nc = self.problem.n - 1;
        let i = [cell / (nc * nc), cell / nc % nc, cell % nc];
        let b = self.blocks.iter().find(|b| b.own.contains(i)).expect("every cell has an owner");
        let (s, p) = (&self.cards[b.spot.card].gpu.stream, b.cells.index(i));
        let u = s.clone_dtoh(&b.u[0].slice(FLUID * p..FLUID * (p + 1))).map_err(err)?;
        let met = s.clone_dtoh(&b.met.slice(MSZ * p..MSZ * (p + 1))).map_err(err)?;
        Ok(crate::fluid_tree::failure(0, 0, i, nc, self.problem.h, self.problem.origin, &u, &met))
    }

    /// Copy the state into `ft`, as [`crate::fluid_tree::GpuFluidTree::download_into`].
    pub fn download_into(&self, ft: &mut FluidTree) -> Result<(), String> {
        let n = self.problem.n;
        let nc = n - 1;
        for b in &self.blocks {
            let s = &self.cards[b.spot.card].gpu.stream;
            let read = |v: &CudaSlice<f64>| s.clone_dtoh(v).map_err(err);
            let (z, points, raw) = (read(&b.z[0])?, b.points(), ft.tree.levels[0][0].grid.raw_mut());
            for i in b.spot.own.iter() {
                let (p, q) = ((i[0] * n + i[1]) * n + i[2], b.spot.stored.index(i));
                (0..Z4C_FIELDS).for_each(|v| raw[p * Z4C_FIELDS + v] = z[v * points + q]);
            }
            let (u, q, f) = (read(&b.u[0])?, read(&b.q)?, &mut ft.fluids[0][0]);
            for i in b.own.iter() {
                let (p, at) = ((i[0] * nc + i[1]) * nc + i[2], FLUID * b.cells.index(i));
                f.u[p].copy_from_slice(&u[at..at + FLUID]);
                f.q[p].copy_from_slice(&q[at..at + FLUID]);
            }
        }
        ft.fluids[0][0].excised = self.excised;
        ft.tree.set_older(0, 0, None);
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
        run::describe(self.cards.iter().map(|c| (c.number, &c.name[..], true)), std::iter::once(&self.plan.spots[..]))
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
    // (the mistakes of the tests)
    let cells = match left_out {
        LeftOut::HalosCounted => cells.replace("&& FC_OWNED(p)", ""),
        LeftOut::HaloRecovery => cells.replace("#define FC_RECOVERED(p) true", "#define FC_RECOVERED(p) FC_OWNED(p)"),
        _ => cells,
    };
    format!("#define FLUID_BLOCKS\n{}\n{cells}", kernel_source())
}

/// The metric of a block's cells from its state `k`, as `CellFluid::metric_from`.
fn metric(card: &Card, f: &Kernels, p: &Problem, b: &mut Block, w: &mut Work, k: usize) -> Result<(), String> {
    let (n, nc) = (p.n as i32, (p.n - 1) as i32);
    spoil(card, &mut w.vert.as_view_mut());
    spoil(card, &mut b.met.as_view_mut());
    let mut l = card.gpu.stream.launch_builder(&f.vertex);
    l.arg(&b.z[k]).arg(&mut w.vert).arg(&n);
    b.at_points.iter().for_each(|v| {
        l.arg(v);
    });
    l.arg(&p.h);
    unsafe { l.launch(blocks(b.spot.stored.points())) }.map_err(err)?;
    let mut l = card.gpu.stream.launch_builder(&f.metric);
    l.arg(&w.vert).arg(&mut b.met).arg(&nc);
    b.at_cells.iter().for_each(|v| {
        l.arg(v);
    });
    unsafe { l.launch(blocks(b.cells.points())) }.map(|_| ()).map_err(err)
}

/// Of a block's states: the step's start, what stage k reads, and what it writes.
fn of_stage<T>(states: &mut [T; STATES], k: usize) -> (&T, &T, &mut T) {
    let [start, first, second] = states;
    match k {
        0 => (start, start, first),
        1 => (start, first, second),
        _ => (start, second, first),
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
