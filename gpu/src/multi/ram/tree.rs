//! [`SweptTree`]: a refinement tree (or one grid) without a fluid whose boxes wait in main memory or on the card and go through the card
//! in windows. It steps as [`crate::GpuRefinedTree`], computationally equivalent to it and to the processor.

use super::super::bricks::{self, Place};
use super::super::cuts::Brick;
use super::super::layout::BoxAt;
use super::super::stage::{Equations, Launch, Numbers};
use super::super::tree::{kernels_of, launch_band_at, BandAt};
use super::super::{bytes, err, Card};
use super::lane::{slab, Lane, Part, EVEN, START};
use super::plan::{Ask, BoxPlan, Face, Join, Plan, Takes};
use super::windows::{Planes, Window};
use super::{Fault, Moved};
use crate::algebraic::{impose, Region};
use crate::device::{CudaFunction, CudaSlice, PushKernelArg};
use crate::refine_tree::{restrict_offset, RESTRICT_FROM};
use crate::{blocks, newrad_weights, transpose_to_point_major, Gpu, Pinned};
use rayon::prelude::*;
use roemer_core::mesh::refinement_tree::{FollowTarget, RefinedTree};
use roemer_core::mesh::step::{BoxId, Op, Plan as Steps};
use roemer_core::run::runner::RefinedStepper;
use roemer_core::spacetime::z4c::{Z4cParams, Z_BETA};
use std::ops::Range;

/// Where a box's state waits, field-major.
enum Home {
    Ram(Pinned),
    Card(CudaSlice<f64>),
}

impl Home {
    fn new(card: &Card, on_card: bool, len: usize, what: &str) -> Result<Self, String> {
        if on_card { card.zeros(len, what).map(Self::Card) } else { Pinned::new(&card.gpu, len).map(Self::Ram) }
    }

    /// Fill it from point-major values. Nothing may be using it.
    fn fill(&mut self, card: &Card, nf: usize, values: &[f64]) -> Result<(), String> {
        let npts = values.len() / nf;
        let write = |out: &mut [f64]| out.par_chunks_mut(npts).enumerate().for_each(|(f, field)| field.iter_mut().enumerate().for_each(|(p, v)| *v = values[p * nf + f]));
        match self {
            Self::Ram(p) => write(p.as_mut()),
            Self::Card(c) => {
                let mut v = vec![0.0; values.len()];
                write(&mut v);
                card.gpu.stream.memcpy_htod(&v, c).map_err(err)?;
            }
        }
        Ok(())
    }

    /// Its values, point-major. Everything must have been computed and copied.
    fn read(&self, card: &Card, nf: usize, out: &mut [f64]) -> Result<(), String> {
        match self {
            Self::Ram(p) => transpose_to_point_major(p.as_ref(), nf, out),
            Self::Card(c) => transpose_to_point_major(&card.gpu.stream.clone_dtoh(c).map_err(err)?, nf, out),
        }
        Ok(())
    }

    fn held(&self) -> u64 {
        match self {
            Self::Ram(_) => 0,
            Self::Card(c) => bytes(c),
        }
    }
}

/// The parent's states on the brick that a part of the band reads.
struct Patch {
    face: Face,
    old: CudaSlice<f64>,
    new: CudaSlice<f64>,
    older: CudaSlice<f64>,
}

/// How a box takes its band from its parent.
struct Band {
    base: CudaSlice<i32>,
    weights: CudaSlice<f64>,
    /// The band's points in the stored planes of every window, for each stage; and which of them belong to window, stage and face.
    at: CudaSlice<i32>,
    lists: Vec<[Vec<Range<usize>>; 4]>,
    patches: Vec<Patch>,
}

impl Band {
    fn new(card: &Card, b: &BoxPlan, join: &Join, nf: usize, what: &str) -> Result<Self, String> {
        let (mut at, mut lists) = (Vec::new(), Vec::new());
        for w in &b.windows {
            let stored = slab(w.stored, b.at.n);
            lists.push(w.stages.map(|planes| {
                let part = |f: &Face| {
                    let first = at.len();
                    at.extend(f.points.common(&slab(planes, b.at.n)).iter().map(|i| stored.index(i) as i32));
                    first..at.len()
                };
                join.faces.iter().map(part).collect::<Vec<_>>()
            }));
        }
        let state = |f: &Face| card.zeros(nf * f.patch.points(), what);
        let patches = join.faces.iter().map(|f| Ok(Patch { face: *f, old: state(f)?, new: state(f)?, older: state(f)? })).collect::<Result<_, String>>()?;
        Ok(Self { base: card.indices(&join.base, what)?, weights: card.numbers(&join.weights, what)?, at: card.indices(&at, what)?, lists, patches })
    }

    fn held(&self) -> u64 {
        bytes(&self.base) + bytes(&self.weights) + bytes(&self.at) + self.patches.iter().map(|p| bytes(&p.old) + bytes(&p.new) + bytes(&p.older)).sum::<u64>()
    }
}

/// One box.
struct Swept {
    plan: BoxPlan,
    /// The state; for a box with children also the one before its last step.
    u: Home,
    old: Option<Home>,
    band: Option<Band>,
    /// The parent's state before its last step means something.
    has_older: bool,
}

/// A box's step, with the fraction of the parent's step of each of its four bands.
struct Step {
    at: [f64; 4],
    dt: f64,
    equations: Equations,
}

/// The tree. All that follows a step on the processor's side (moves, merges, observers) goes through the run's tree.
pub struct SweptTree {
    pub t: f64,
    nf: usize,
    newrad: bool,
    ask: Ask,
    card: Card,
    restrict: CudaFunction,
    /// The coarsest box's weights of the outer edge (without them one value).
    w: CudaSlice<f64>,
    takes: Takes,
    text: String,
    lane: Option<Lane>,
    levels: Vec<Vec<Swept>>,
    steps: Option<Steps>,
}

/// The boxes of `r`.
fn boxes(r: &RefinedTree) -> Vec<Vec<BoxAt>> {
    let join = r.join_order();
    r.levels.iter().map(|level| level.iter().map(|b| BoxAt { join, edges: Default::default(), n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect()).collect()
}

impl SweptTree {
    /// The tree `r` (fields, time, layout, time history) on the card `gpu`.
    pub fn new(r: &RefinedTree, gpu: Gpu, ask: Ask) -> Result<Self, String> {
        r.edges().only_default("with RAM expansion")?;
        let (nf, z4c) = kernels_of(r)?;
        let newrad = r.levels[0][0].grid.radpower().is_some();
        // (before the kernels are compiled)
        Plan::new(&boxes(r), nf, newrad, &ask)?;
        let (card, k) = Card::with(gpu, &z4c, &["rf_restrict"])?;
        let w = card.zeros(1, "the outer edge")?;
        let mut me = Self { t: r.t, nf, newrad, ask, restrict: k.get("rf_restrict")?, w, takes: Takes::default(), text: String::new(), lane: None, levels: Vec::new(), steps: None, card };
        me.build(r)?;
        Ok(me)
    }

    /// Replace everything by `r`'s state and layout.
    fn build(&mut self, r: &RefinedTree) -> Result<(), String> {
        self.synchronize()?;
        let moved = self.moved();
        // the old boxes go before the new ones come
        self.levels.clear();
        self.lane = None;
        let (card, nf) = (&self.card, self.nf);
        let plan = Plan::new(&boxes(r), nf, self.newrad, &self.ask)?;
        let mut lane = Lane::new(card, plan.sizes)?;
        lane.moved = moved;
        if let Some(power) = r.levels[0][0].grid.radpower() {
            let b = plan.levels[0][0].at;
            // (the old ones go first)
            self.w = card.zeros(1, "the outer edge")?;
            self.w = card.numbers(&newrad_weights(b.n, b.h, power), "the outer edge")?;
        }
        (self.takes, self.text, self.t) = (plan.takes, plan.describe(), r.t);
        for (l, level) in plan.levels.into_iter().enumerate() {
            let what = format!("level {}", l + 1);
            let mut here = Vec::new();
            for (i, b) in level.into_iter().enumerate() {
                let len = nf * b.at.n.pow(3);
                let mut u = Home::new(card, b.on_card, len, &what)?;
                u.fill(card, nf, r.levels[l][i].grid.raw())?;
                let older = r.older(l, i);
                let mut band = b.join.as_ref().map(|j| Band::new(card, &b, j, nf, &what)).transpose()?;
                if let (Some(band), Some(older)) = (&mut band, older) {
                    let np = r.levels[l - 1][b.at.parent].grid.n();
                    // (what is `old` now becomes the earlier state when the parent begins its step)
                    for p in &mut band.patches {
                        card.gpu.stream.memcpy_htod(&patch_of(older, np, nf, &p.face.patch), &mut p.old).map_err(err)?;
                    }
                }
                let mut old = b.children.then(|| Home::new(card, b.on_card, len, &what)).transpose()?;
                if let Some(old) = &mut old {
                    let mut all = r.levels[l + 1].iter().enumerate().filter(|(_, c)| c.parent == i).filter_map(|(c, _)| r.older(l + 1, c));
                    if let Some(history) = all.next() {
                        if all.any(|o| o.iter().zip(history).any(|(a, b)| a.to_bits() != b.to_bits())) {
                            return Err(format!("{what}: children of box {i} with different time histories"));
                        }
                        old.fill(card, nf, history)?;
                    }
                }
                here.push(Swept { u, old, band, has_older: older.is_some(), plan: b });
            }
            self.levels.push(here);
        }
        self.lane = Some(lane);
        self.synchronize()
    }

    pub(super) fn synchronize(&self) -> Result<(), String> {
        match &self.lane {
            Some(lane) => lane.synchronize(&self.card),
            None => self.card.synchronize(),
        }
    }

    /// What it takes, as `roemer check` tells it.
    pub fn takes(&self) -> Takes {
        self.takes
    }

    /// Bytes that its steps have moved so far.
    pub fn moved(&self) -> Moved {
        self.lane.as_ref().map_or_else(Moved::default, |l| l.moved)
    }

    /// Bytes of all its arrays on the card.
    pub fn held(&self) -> u64 {
        let one = |b: &Swept| b.u.held() + b.old.as_ref().map_or(0, Home::held) + b.band.as_ref().map_or(0, Band::held);
        bytes(&self.w) + self.lane.as_ref().map_or(0, Lane::held) + self.levels.iter().flatten().map(one).sum::<u64>()
    }

    #[cfg(test)]
    pub(super) fn fault(&mut self, fault: Fault) {
        self.lane.as_mut().expect("built").fault = fault;
    }

    /// One step of the coarsest level by `dt`, as `RefinedTree::step`.
    pub fn advance(&mut self, dt: f64, p: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        let equations = Equations::new(p, eps_ko);
        let parents = self.levels.iter().map(|l| l.iter().map(|b| b.plan.at.parent).collect()).collect();
        Steps::kept(&mut self.steps, parents);
        let steps = self.steps.take().expect("just made");
        let mut at = vec![[0.0; 4]; self.levels.len()];
        let mut stage = 0;
        let done = steps.ops().iter().try_for_each(|op| match *op {
            // a box goes through the card once per step, when the list has named all its stages
            Op::Rates { stage: k, .. } => {
                stage = k;
                Ok(())
            }
            Op::Band { b, at: s } => {
                at[b.level][stage] = s;
                Ok(())
            }
            Op::Finish { b } => self.sweep(b, &Step { at: at[b.level], dt: dt * 0.5f64.powi(b.level as i32), equations }),
            Op::Hand { b } => {
                self.levels[b.level][b.index].has_older = true;
                Ok(())
            }
            Op::Inject { b } => self.restrict(b),
            Op::Begin { .. } | Op::Combine { .. } | Op::Edge { .. } | Op::Keep { .. } | Op::Release { .. } => Ok(()),
            _ => Err(format!("{op:?} of a run without a fluid")),
        });
        self.steps = Some(steps);
        done?;
        self.synchronize()?;
        self.t += dt;
        Ok(())
    }

    /// One step of a box, all four stages, window by window.
    fn sweep(&mut self, id: BoxId, step: &Step) -> Result<(), String> {
        let (nf, card) = (self.nf, &self.card);
        let (above, below) = self.levels.split_at_mut(id.level + 1);
        let b = &mut above[id.level][id.index];
        let lane = self.lane.as_mut().expect("built");
        let mut children: Vec<&mut Band> = below.first_mut().into_iter().flatten().filter(|c| c.plan.at.parent == id.index).filter_map(|c| c.band.as_mut()).collect();
        for p in children.iter_mut().flat_map(|c| &mut c.patches) {
            std::mem::swap(&mut p.old, &mut p.older);
        }
        // a box with children keeps its state before the step
        if let Some(old) = &mut b.old {
            std::mem::swap(&mut b.u, old);
        }
        let (n, refined) = (b.plan.at.n, id.level > 0);
        let whole = Brick { lo: [0; 3], hi: [n; 3] };
        let inner = if refined { b.plan.at.interior() } else { whole };
        let outer = if refined { None } else { Some(&self.w).filter(|_| self.newrad) };
        let mut before: Option<&Window> = None;
        for (w, window) in b.plan.windows.iter().enumerate() {
            let stored = slab(window.stored, n);
            let (start, load) = (b.old.as_ref().unwrap_or(&b.u), slab(window.load, n));
            if let Home::Ram(home) = start {
                lane.bring(card, w, &[Part { home: home.as_ref(), of: n, first: window.load.lo, count: window.load.len() }], n, nf)?;
            }
            if let Some(before) = before {
                lane.shift(card, before, window, n, nf)?;
            }
            match start {
                Home::Ram(_) => {
                    lane.unpack(card, w, &stored, load, nf)?;
                    lane.taken(card, w)?;
                }
                Home::Card(home) => bricks::launch(card, &mut lane.arrays[START].as_view_mut(), Place::stored(&stored, load.lo), &home.as_view(), Place::stored(&whole, load.lo), load.size(), nf)?,
            }
            keep(card, lane, START, &stored, window.load, &mut children, nf, |p| &mut p.old)?;
            for (k, planes) in window.stages.iter().enumerate() {
                let points = inner.common(&slab(*planes, n));
                if points.points() > 0 {
                    let launch = Launch { stored: &stored, points: &points, bx: &b.plan.at, nf, newrad: self.newrad, threads: 128 };
                    let alone = b.plan.windows.len() == 1;
                    if k > 0 && !alone {
                        lane.sums(card, &stored, &points, nf, false)?;
                    }
                    let (x, y, mut out, mut sums) = lane.of_stage(k);
                    let plane = n * n;
                    let weights = outer.map_or_else(|| self.w.as_view(), |w| w.slice(planes.lo * plane..planes.hi * plane));
                    launch.run(card, &Numbers::of(step.equations, k, step.dt), &x, &y, &mut out, &mut sums, &weights)?;
                    if k < 3 && !alone {
                        lane.sums(card, &stored, &points, nf, true)?;
                    }
                }
                let Some(band) = &b.band else { continue };
                let exchanged = lane.fault == Fault::PatchesExchanged;
                let (.., mut out, _) = lane.of_stage(k);
                for (p, list) in band.patches.iter().zip(&band.lists[w][k]).filter(|(_, l)| !l.is_empty()) {
                    let (old, new) = if exchanged { (&p.new, &p.old) } else { (&p.old, &p.new) };
                    let from = BandAt { at: &band.at.slice(list.clone()), points: list.len(), base: &band.base, weights: &band.weights, patch: &p.face.patch, join: b.plan.at.join };
                    launch_band_at(card, &mut out, [old, new, &p.older], &from, b.has_older, step.at[k], nf, n, &stored)?;
                }
            }
            let save = slab(window.save(), n);
            if window.save().is_empty() {
                before = Some(window);
                continue;
            }
            if step.equations.params.impose_algebraic_constraints {
                let region = Region { first: stored.index(save.lo), across: [n, n], points: stored.points(), size: save.size() };
                impose(&card.gpu.stream, &card.impose, &mut lane.arrays[EVEN].as_view_mut(), region)?;
            }
            keep(card, lane, EVEN, &stored, window.save(), &mut children, nf, |p| &mut p.new)?;
            match &mut b.u {
                Home::Ram(home) => lane.send(card, w, &stored, save, home.as_mut(), &[(save.lo[0], save.size()[0])], n, nf)?,
                Home::Card(home) => bricks::launch(card, &mut home.as_view_mut(), Place::stored(&whole, save.lo), &lane.arrays[EVEN].as_view(), Place::stored(&stored, save.lo), save.size(), nf)?,
            }
            before = Some(window);
        }
        lane.through()
    }

    /// The parent of `id` takes the box's values at their common points.
    fn restrict(&mut self, id: BoxId) -> Result<(), String> {
        let (above, below) = self.levels.split_at_mut(id.level);
        let child = &below[0][id.index];
        let (c, m, nf) = (child.plan.at, child.plan.restricted(), self.nf);
        let parent = &mut above[id.level - 1][c.parent];
        let p = parent.plan.at;
        if m == 0 {
            return Ok(());
        }
        let off = restrict_offset(p.n, p.h, p.origin, c.n, c.origin);
        let card = &self.card;
        let launch = |to: &mut CudaSlice<f64>, from: &CudaSlice<f64>, np: usize, off: [i32; 3]| {
            let (np, nc, nfi, lo) = (np as i32, c.n as i32, nf as i32, RESTRICT_FROM as i32);
            let mut k = card.gpu.stream.launch_builder(&self.restrict);
            k.arg(to).arg(from).arg(&np).arg(&nc).arg(&nfi).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&lo);
            unsafe { k.launch(blocks(m.pow(3) * nf)) }.map(|_| ()).map_err(err)
        };
        // the first of the parent's points, and the parent's place of point (x, y) of the m³ that change
        let first = off.map(|o| (o + RESTRICT_FROM as i32 / 2) as usize);
        let row = |x: usize, y: usize| ((first[0] + x) * p.n + first[1] + y) * p.n + first[2];
        let lane = self.lane.as_mut().expect("built");
        match (&child.u, &mut parent.u) {
            (Home::Card(from), Home::Card(to)) => launch(to, from, p.n, off),
            (Home::Card(from), Home::Ram(to)) => {
                // alone in an m³ cube
                launch(&mut lane.restricted, from, m, [-(RESTRICT_FROM as i32) / 2; 3])?;
                let v = card.gpu.stream.clone_dtoh(&lane.restricted.slice(0..nf * m.pow(3))).map_err(err)?;
                lane.moved.to_host += 8 * v.len() as u64;
                lane.synchronize(card)?;
                to.as_mut().par_chunks_mut(p.n.pow(3)).zip(v.par_chunks(m.pow(3))).for_each(|(to, v)| {
                    v.chunks(m).enumerate().for_each(|(r, v)| to[row(r / m, r % m)..][..m].copy_from_slice(v));
                });
                Ok(())
            }
            (Home::Ram(from), Home::Ram(to)) => {
                lane.synchronize(card)?;
                let lo = RESTRICT_FROM;
                to.as_mut().par_chunks_mut(p.n.pow(3)).zip(from.as_ref().par_chunks(c.n.pow(3))).for_each(|(to, from)| {
                    for (x, y) in (0..m).flat_map(|x| (0..m).map(move |y| (x, y))) {
                        let from = &from[((lo + 2 * x) * c.n + lo + 2 * y) * c.n + lo..];
                        to[row(x, y)..][..m].iter_mut().zip(from.iter().step_by(2)).for_each(|(a, b)| *a = *b);
                    }
                });
                Ok(())
            }
            (Home::Ram(_), Home::Card(_)) => Err("a box in main memory with its parent on the card".into()),
        }
    }

    /// Box (l, i)'s state, or the one before its last step, point-major.
    fn read(&self, l: usize, i: usize, old: bool, out: &mut [f64]) -> Result<(), String> {
        let b = &self.levels[l][i];
        let home = if old { b.old.as_ref().ok_or("a box without children keeps no earlier state")? } else { &b.u };
        home.read(&self.card, self.nf, out)
    }
}

/// `planes` of the array `a` (stored on `stored`) into the patches of the box's children: the state that `which` chooses.
#[allow(clippy::too_many_arguments)]
fn keep(card: &Card, lane: &Lane, a: usize, stored: &Brick, planes: Planes, children: &mut [&mut Band], nf: usize, which: impl Fn(&mut Patch) -> &mut CudaSlice<f64>) -> Result<(), String> {
    for p in children.iter_mut().flat_map(|c| &mut c.patches) {
        let patch = p.face.patch;
        let part = Brick { lo: [planes.lo, 0, 0], hi: [planes.hi, usize::MAX, usize::MAX] }.common(&patch);
        if part.points() > 0 {
            bricks::launch(card, &mut which(p).as_view_mut(), Place::stored(&patch, part.lo), &lane.arrays[a].as_view(), Place::stored(stored, part.lo), part.size(), nf)?;
        }
    }
    Ok(())
}

/// The brick `patch` of a state of `n`³ points, point-major, as the card holds it.
fn patch_of(state: &[f64], n: usize, nf: usize, patch: &Brick) -> Vec<f64> {
    (0..nf).flat_map(|f| patch.iter().map(move |i| state[((i[0] * n + i[1]) * n + i[2]) * nf + f])).collect()
}

impl RefinedStepper for SweptTree {
    fn describe(&self) -> Option<String> {
        Some(self.text.clone())
    }
    fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> roemer_core::Result<()> {
        self.advance(dt, params, eps_ko).map_err(Into::into)
    }
    fn download_into(&mut self, r: &mut RefinedTree) -> roemer_core::Result<()> {
        self.download_state(r)?;
        self.download_history(r)
    }
    fn download_state(&mut self, r: &mut RefinedTree) -> roemer_core::Result<()> {
        for l in 0..self.levels.len() {
            self.download_level(l, r)?;
        }
        r.t = self.t;
        Ok(())
    }
    fn download_history(&mut self, r: &mut RefinedTree) -> roemer_core::Result<()> {
        self.synchronize()?;
        for l in 1..self.levels.len() {
            for i in 0..self.levels[l].len() {
                let (parent, has) = (self.levels[l][i].plan.at.parent, self.levels[l][i].has_older);
                let older = has.then(|| {
                    let mut v = vec![0.0; self.nf * self.levels[l - 1][parent].plan.at.n.pow(3)];
                    self.read(l - 1, parent, true, &mut v).map(|_| v)
                });
                r.set_older(l, i, older.transpose()?);
            }
        }
        Ok(())
    }
    fn download_level(&mut self, l: usize, r: &mut RefinedTree) -> roemer_core::Result<()> {
        self.synchronize()?;
        for (i, node) in r.levels[l].iter_mut().enumerate() {
            self.read(l, i, false, node.grid.raw_mut())?;
        }
        Ok(())
    }
    fn download_shift(&mut self, r: &mut RefinedTree) -> roemer_core::Result<()> {
        for l in 0..self.levels.len() {
            self.download_level(l, r)?;
        }
        Ok(())
    }
    fn download_shift_near(&mut self, r: &mut RefinedTree, points: &[[f64; 3]]) -> roemer_core::Result<()> {
        self.synchronize()?;
        let nf = self.nf;
        for (l, i, lo) in points.iter().filter_map(|&x| r.stencil_at(x)).collect::<Vec<_>>() {
            let b = &self.levels[l][i];
            let (n, npts) = (b.plan.at.n, b.plan.at.n.pow(3));
            let stencil = Brick { lo, hi: lo.map(|v| v + 4) };
            let raw = r.levels[l][i].grid.raw_mut();
            for (row, f) in (0..16).flat_map(|row| (Z_BETA..Z_BETA + 3).map(move |f| (row, f))) {
                let at = ((lo[0] + row / 4) * n + lo[1] + row % 4) * n + stencil.lo[2];
                let here = f * npts + at..f * npts + at + 4;
                let v = match &b.u {
                    Home::Ram(home) => home.as_ref()[here].to_vec(),
                    Home::Card(home) => self.card.gpu.stream.clone_dtoh(&home.slice(here)).map_err(err)?,
                };
                v.into_iter().enumerate().for_each(|(k, v)| raw[(at + k) * nf + f] = v);
            }
        }
        Ok(())
    }
    fn upload_from(&mut self, r: &RefinedTree) -> roemer_core::Result<()> {
        self.build(r).map_err(Into::into)
    }
    fn follow(&mut self, r: &mut RefinedTree, from: usize, target: FollowTarget) -> roemer_core::Result<bool> {
        // (nothing to do is the usual answer, and is seen without the state)
        if r.plan_follow(from, target).is_some_and(|shifts| shifts.is_empty()) {
            return Ok(false);
        }
        self.download_into(r)?;
        let changed = r.follow_to(from, target)?;
        self.build(r)?;
        Ok(changed)
    }
}

impl Drop for SweptTree {
    fn drop(&mut self) {
        // (main memory that a copy uses must not go before the copy is done)
        let _ = self.synchronize();
    }
}
