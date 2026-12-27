//! Mesh refinement with several boxes per level on the GPU: [`GpuRefinedTree`] evolves a
//! `numerical_relativity::mesh::refinement_tree::RefinedTree` on the graphics card, computationally equivalent to the processor
//! (identical to the last bit), with the kernels of [`crate::refine`].
//!
//! Every box is a [`GpuZ4c`] on one stream sharing the compiled Z4c kernels; the steps are those of
//! `RefinedTree::step` (Berger–Oliger RK4, each box's band filled from its parent at every stage, children
//! restricted into their parent after its step), in the same order.
//!
//! Moving boxes ([`GpuRefinedTree::follow`]): a box that shifts by whole parent cells is moved
//! on the GPU (kernel `rf_shift`: kept points copied, the new layers interpolated from the parent as
//! `RefinedTree::shift_box` does), and the processor tree gets only the new layout (`RefinedTree::move_layout`).
//! A follow in which boxes merge (rare: once per level when the black holes approach) still goes through
//! the processor objects: download, `RefinedTree::follow`, upload (the changed layout rebuilds the boxes).
//!
//! Adaptive refinement regrids through the processor as well (`RefinedStepper::regrid`'s default:
//! download, `RefinedTree::regrid`, upload when the layout changed), so the GPU is computationally equivalent to the
//! processor; stepping stays on the GPU.

use crate::device::{self, CudaFunction, CudaSlice, PushKernelArg};
use crate::cosmology::GpuPeriodic;
use crate::refine::{band_points, REFINE_SRC};
use crate::step::{bytes, bytes_of, execute, fused, CardBoxes};
use crate::{blocks, to_field_major, to_point_major, GpuMatter, GpuZ4c, Storage};
use numerical_relativity::mesh::refinement::RESTRICT_MARGIN;
use numerical_relativity::mesh::step::{BoxId, Plan};
use numerical_relativity::mesh::refinement_tree::{FollowTarget, RefinedTree, BoxMove};
use numerical_relativity::run::runner::RefinedStepper;
use numerical_relativity::mesh::join::JoinOrder;
use numerical_relativity::spacetime::z4c::Z4cParams;

const BAND: usize = 3;

pub(crate) mod parts;

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// The kernels are compiled once, for the root's matter: a box with another model is refused by name.
pub(crate) fn one_matter(r: &RefinedTree, given: Option<&dyn GpuMatter>) -> Result<(), String> {
    let root = crate::grid_source(&r.levels[0][0].grid, given)?;
    let name = |g: &numerical_relativity::spacetime::z4c_grid::Z4cGrid| g.matter().map_or("vacuum".to_string(), |m| format!("the matter '{}'", m.name()));
    for (l, boxes) in r.levels.iter().enumerate() {
        for (i, b) in boxes.iter().enumerate() {
            if crate::grid_source(&b.grid, given).ok().as_ref() != Some(&root) || b.grid.matter().is_some() != r.levels[0][0].grid.matter().is_some() {
                return Err(format!("level {l} box {i} has {}, the root {}, or other parameters of it: one tree has one matter model", name(&b.grid), name(&r.levels[0][0].grid)));
            }
        }
    }
    Ok(())
}

/// One box on the GPU with its work buffers (those of the RK4 step are the box's own, `GpuZ4c::rk4_stage`).
struct GBox {
    z: GpuZ4c,
    /// The states before and after its step ([`GpuRefinedTree::step_by_hand`] only).
    old: Option<CudaSlice<f64>>,
    new: Option<CudaSlice<f64>>,
    /// The parent's state at the previous parent time (sized as the parent), and whether there is one.
    older: Option<CudaSlice<f64>>,
    has_older: bool,
    /// Interpolation stencils of the band in the parent (base and weights per axis).
    stencil: Option<(CudaSlice<i32>, CudaSlice<f64>)>,
    origin: [f64; 3],
    parent: usize,
}

/// A refinement tree on the GPU.
pub struct GpuRefinedTree {
    levels: Vec<Vec<GBox>>,
    pub t: f64,
    /// How the bands and new layers are taken from the parents (the tree's), and the kernels for it.
    join: JoinOrder,
    f_fill: CudaFunction,
    f_restrict: CudaFunction,
    f_shift: CudaFunction,
    /// What the last step did, in order.
    plan: Option<Plan>,
    /// Whole-state transfers so far: (downloads, uploads), for tests and profiles.
    transfers: std::cell::Cell<(usize, usize)>,
}

impl GpuRefinedTree {
    /// The tree `r` (fields, time, layout, time history) on the GPU: vacuum, or a built-in matter model on its boxes
    /// ([`GpuZ4c::for_grid`]; another is refused by its name).
    pub fn new(r: &RefinedTree) -> numerical_relativity::Result<Self> {
        Self::new_s(r).map_err(numerical_relativity::Error::device)
    }

    fn new_s(r: &RefinedTree) -> Result<Self, String> {
        Self::with(r, None)
    }

    /// As [`Self::new`] for boxes with a matter model of your own, given with its device functions.
    pub fn with_matter(r: &RefinedTree, matter: &dyn GpuMatter) -> numerical_relativity::Result<Self> {
        Self::with_matter_s(r, matter).map_err(numerical_relativity::Error::device)
    }

    fn with_matter_s(r: &RefinedTree, matter: &dyn GpuMatter) -> Result<Self, String> {
        Self::with(r, Some(matter))
    }

    fn with(r: &RefinedTree, matter: Option<&dyn GpuMatter>) -> Result<Self, String> {
        let g0 = &r.levels[0][0].grid;
        one_matter(r, matter)?;
        let mut z0 = GpuZ4c::for_grid_with(g0, Storage::Rk4, matter)?;
        z0.set_radpower(g0.radpower())?;
        let [fill, shift] = ["rf_fill_band", "rf_shift"].map(|k| of_order(k, r.join_order()));
        let k = z0.gpu.load(REFINE_SRC, &[&fill, "rf_restrict", &shift])?;
        let b0 = Self::gbox(z0, None, [0.0; 3], 0)?;
        let mut me = Self {
            levels: vec![vec![b0]],
            t: 0.0,
            join: r.join_order(),
            f_fill: k[0].clone(),
            f_restrict: k[1].clone(),
            f_shift: k[2].clone(),
            plan: None,
            transfers: std::cell::Cell::new((0, 0)),
        };
        me.upload_from(r)?;
        Ok(me)
    }

    fn gbox(z: GpuZ4c, parent_size: Option<usize>, origin: [f64; 3], parent: usize) -> Result<GBox, String> {
        let s = z.gpu.stream.clone();
        Ok(GBox {
            old: None,
            new: None,
            older: match parent_size {
                Some(p) => Some(s.alloc_zeros::<f64>(p).map_err(err)?),
                None => None,
            },
            has_older: false,
            stencil: None,
            origin,
            parent,
            z,
        })
    }

    /// Replace the GPU state by `r`'s: fields, time, time history and layout (boxes created or dropped when
    /// it changed); the band stencils are recomputed.
    pub fn upload_from(&mut self, r: &RefinedTree) -> numerical_relativity::Result<()> {
        self.upload_from_s(r).map_err(numerical_relativity::Error::device)
    }

    fn upload_from_s(&mut self, r: &RefinedTree) -> Result<(), String> {
        if r.join_order() != self.join {
            return Err("the tree joins its boxes in another order than the one this evolver was made for".into());
        }
        // rebuild the levels ≥ 1 whose layout changed
        for l in 1..r.levels.len() {
            let same = self.levels.get(l).is_some_and(|lv| {
                lv.len() == r.levels[l].len()
                    && lv.iter().zip(&r.levels[l]).all(|(b, n)| {
                        // the time-history buffer is sized as the parent, which a regrid may have resized
                        let parent_len = r.levels[l - 1][n.parent].grid.raw().len();
                        b.z.n == n.grid.n() && b.parent == n.parent && b.older.as_ref().is_some_and(|o| o.len() == parent_len)
                    })
            });
            if !same {
                let mut boxes = Vec::new();
                for node in &r.levels[l] {
                    let g = &node.grid;
                    let z = self.levels[0][0].z.sibling(g.n(), g.h(), g.raw(), Storage::Rk4)?;
                    let p = &r.levels[l - 1][node.parent].grid;
                    boxes.push(Self::gbox(z, Some(p.raw().len()), node.origin, node.parent)?);
                }
                if l < self.levels.len() {
                    self.levels[l] = boxes;
                } else {
                    self.levels.push(boxes);
                }
            }
        }
        self.levels.truncate(r.levels.len());
        let s = self.levels[0][0].z.gpu.stream.clone();
        for (l, level) in r.levels.iter().enumerate() {
            for (i, node) in level.iter().enumerate() {
                let b = &mut self.levels[l][i];
                assert_eq!((b.z.n, b.z.h), (node.grid.n(), node.grid.h()));
                b.z.upload_state(node.grid.raw())?;
                b.origin = node.origin;
                b.parent = node.parent;
                b.has_older = false;
                if let Some(o) = r.older(l, i) {
                    let nf = b.z.nf;
                    s.memcpy_htod(&to_field_major(o, nf), b.older.as_mut().unwrap()).map_err(err)?;
                    b.has_older = true;
                }
            }
        }
        self.t = r.t;
        for l in 1..self.levels.len() {
            for i in 0..self.levels[l].len() {
                self.set_stencil(l, i, false)?;
            }
        }
        let (d, u) = self.transfers.get();
        self.transfers.set((d, u + 1));
        Ok(())
    }

    /// Compute box (l, i)'s interpolation stencils in its parent (per axis and index: `JoinOrder::stencil`
    /// of the point's offset from the parent's centre, as `Refined::fill_band` and `RefinedTree::shift_box`
    /// compute it) and upload them. Every band point must have one; with `all`, every point.
    fn set_stencil(&mut self, l: usize, i: usize, all: bool) -> Result<(), String> {
        let (n, h, origin, parent) = {
            let b = &self.levels[l][i];
            (b.z.n, b.z.h, b.origin, b.parent)
        };
        let (pn, ph, po) = {
            let p = &self.levels[l - 1][parent];
            (p.z.n, p.z.h, p.origin)
        };
        let st = band_stencil(&self.levels[l][i].z.gpu.stream, n, h, origin, pn, ph, po, all, self.join).map_err(|e| format!("level {l} box {i}: {e}"))?;
        self.levels[l][i].stencil = Some(st);
        Ok(())
    }

    /// Whole-state transfers between processor and GPU so far: (downloads with
    /// [`GpuRefinedTree::download_into`], uploads with [`GpuRefinedTree::upload_from`], the first in `new`).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn full_transfers(&self) -> (usize, usize) {
        self.transfers.get()
    }

    /// Move the boxes of levels `from`.. toward `target` as `r.follow_to(from, target)` does, computationally
    /// equivalent to it. When boxes only shift (the common case), the data moves on the GPU (`shift_box`) and
    /// `r` gets the new layout only (its fields are left stale; download before reading them). When boxes
    /// merge, everything goes through `r`: download, follow, upload. Returns whether anything moved.
    pub fn follow(&mut self, r: &mut RefinedTree, from: usize, target: FollowTarget) -> numerical_relativity::Result<bool> {
        self.follow_s(r, from, target).map_err(numerical_relativity::Error::device)
    }

    fn follow_s(&mut self, r: &mut RefinedTree, from: usize, target: FollowTarget) -> Result<bool, String> {
        let Some(shifts) = r.plan_follow(from, target) else {
            self.download_into(r)?;
            let changed = r.follow_to(from, target)?;
            self.upload_from(r)?;
            return Ok(changed);
        };
        r.move_layout(&shifts)?;
        for (b, node) in self.levels.iter_mut().flatten().zip(r.levels.iter().flatten()) {
            b.origin = node.origin;
        }
        for sh in &shifts {
            self.shift_box(sh)?;
        }
        Ok(!shifts.is_empty())
    }

    /// `RefinedTree::shift_box` on the GPU: box (l, i), whose centre has already moved by `cells` parent
    /// cells, keeps the values of the points it still covers (now 2·cells of its own cells lower) and fills
    /// the others from its parent's current state; its new stencils serve the interpolation here and the
    /// band from now on. Its children's time history is reset and their stencils recomputed (their offset
    /// from it changed). Shifts run in `plan_follow`'s order, so a parent has moved before its children
    /// interpolate from it, as on the processor.
    fn shift_box(&mut self, sh: &BoxMove) -> Result<(), String> {
        let (l, i) = (sh.level, sh.index);
        self.set_stencil(l, i, true)?;
        let (lo, hi) = self.levels.split_at_mut(l);
        let b = &mut hi[0][i];
        let p = &lo[l - 1][b.parent];
        let s = b.z.gpu.stream.clone();
        let (nc, nf, np) = (b.z.n as i32, b.z.nf as i32, p.z.n as i32);
        let cells: [i32; 3] = sh.cells.map(|v| v as i32);
        let len = Self::len(b);
        let (base, wt) = b.stencil.as_ref().unwrap();
        // the moved state is built in r (a work buffer of the RK step, free between steps), which then
        // becomes the state
        let mut k = s.launch_builder(&self.f_shift);
        k.arg(&mut b.z.r).arg(&b.z.u).arg(&p.z.u).arg(&nc).arg(&nf).arg(&np).arg(&cells[0]).arg(&cells[1]).arg(&cells[2]).arg(base).arg(wt);
        unsafe { k.launch(blocks(len)) }.map_err(err)?;
        std::mem::swap(&mut b.z.u, &mut b.z.r);
        let kids: Vec<usize> = match self.levels.get(l + 1) {
            Some(next) => (0..next.len()).filter(|&c| next[c].parent == i).collect(),
            None => Vec::new(),
        };
        for c in kids {
            self.levels[l + 1][c].has_older = false;
            self.set_stencil(l + 1, c, false)?;
        }
        Ok(())
    }

    /// Copy the GPU state into `r` (fields, time, time history); `r` must have the same layout.
    pub fn download_into(&self, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        self.download_into_s(r).map_err(numerical_relativity::Error::device)
    }

    fn download_into_s(&self, r: &mut RefinedTree) -> Result<(), String> {
        let (d, u) = self.transfers.get();
        self.transfers.set((d + 1, u));
        let s = &self.levels[0][0].z.gpu.stream;
        for (l, level) in self.levels.iter().enumerate() {
            for (i, b) in level.iter().enumerate() {
                b.z.download_state(r.levels[l][i].grid.raw_mut())?;
                let v = if b.has_older {
                    let v = s.clone_dtoh(b.older.as_ref().unwrap()).map_err(err)?;
                    Some(to_point_major(&v, self.levels[l - 1][b.parent].z.nf))
                } else {
                    None
                };
                r.set_older(l, i, v);
            }
        }
        r.t = self.t;
        Ok(())
    }

    fn len(b: &GBox) -> usize {
        b.z.nf * b.z.n * b.z.n * b.z.n
    }

    /// `Refined::fill_band` of box (l, i) from its parent's old/new (and older) states at fraction s (by hand).
    fn fill(&mut self, l: usize, i: usize, s: f64) -> Result<(), String> {
        let (lo, hi) = self.levels.split_at_mut(l);
        let c = &mut hi[0][i];
        let p = &lo[l - 1][c.parent];
        let older = (c.older.as_ref().unwrap(), c.has_older);
        fill_band(&self.f_fill, &mut c.z, p.old.as_ref().unwrap(), p.new.as_ref().unwrap(), older, p.z.n, c.stencil.as_ref().unwrap(), s)
    }

    /// `RefinedTree::rk4_box`: one RK4 step of box (l, i), its band refilled at every stage when l > 0.
    /// The stages are fused (`GpuZ4c::rk4_stage`): the root with its outer boundary band, finer boxes on
    /// the interior only, their band then filled.
    fn rk4_box(&mut self, l: usize, i: usize, dt: f64, params: &Z4cParams, eps_ko: f64, s0: f64, ds: f64) -> Result<(), String> {
        use crate::RkStage::{First, Last, Middle};
        let with_band = l == 0;
        let fill = |me: &mut Self, frac: f64| if l > 0 { me.fill(l, i, s0 + frac * ds).map_err(|e| format!("fill: {e}")) } else { Ok(()) };
        let stage = |me: &mut Self, st, c_out, c_acc| me.levels[l][i].z.rk4_stage(st, c_out, c_acc, with_band, params, eps_ko).map_err(|e| format!("stage: {e}"));
        stage(self, First, 0.5 * dt, 0.0)?;
        fill(self, 0.5)?;
        stage(self, Middle, 0.5 * dt, 2.0)?;
        fill(self, 0.5)?;
        stage(self, Middle, dt, 2.0)?;
        fill(self, 1.0)?;
        stage(self, Last, dt / 6.0, 1.0)?;
        fill(self, 1.0)?;
        self.levels[l][i].z.end_step(params)
    }

    /// `RefinedTree::advance`: box (l, i) and its subtree by dt.
    fn advance(&mut self, l: usize, i: usize, dt: f64, params: &Z4cParams, eps_ko: f64, s0: f64, ds: f64) -> Result<(), String> {
        let s = self.levels[l][i].z.gpu.stream.clone();
        {
            let b = &mut self.levels[l][i];
            copy_state(&b.z, &mut b.old)?;
        }
        self.rk4_box(l, i, dt, params, eps_ko, s0, ds).map_err(|e| format!("rk4 of box ({l}, {i}): {e}"))?;
        let kids: Vec<usize> = match self.levels.get(l + 1) {
            Some(next) => (0..next.len()).filter(|&c| next[c].parent == i).collect(),
            None => Vec::new(),
        };
        if kids.is_empty() {
            return Ok(());
        }
        {
            let b = &mut self.levels[l][i];
            copy_state(&b.z, &mut b.new)?;
        }
        for c in kids {
            for half in 0..2 {
                self.advance(l + 1, c, 0.5 * dt, params, eps_ko, 0.5 * half as f64, 0.5)?;
            }
            let (lo, hi) = self.levels.split_at_mut(l + 1);
            let (p, ch) = (&lo[l][i], &mut hi[0][c]);
            s.memcpy_dtod(p.old.as_ref().unwrap(), ch.older.as_mut().unwrap()).map_err(|e| format!("older of box ({}, {c}): {e:?}", l + 1))?;
            ch.has_older = true;
            self.restrict(l, i, c).map_err(|e| format!("restrict ({}, {c}) into ({l}, {i}): {e}", l + 1))?;
        }
        Ok(())
    }

    /// `Refined::restrict` of box (l + 1, c) into its parent (l, i).
    fn restrict(&mut self, l: usize, i: usize, c: usize) -> Result<(), String> {
        let (lo_l, hi_l) = self.levels.split_at_mut(l + 1);
        let (p, ch) = (&mut lo_l[l][i], &hi_l[0][c]);
        restrict_into(&self.f_restrict, &mut p.z, p.origin, &ch.z, ch.origin)
    }

    /// Wait until the card has finished.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn synchronize(&self) -> Result<(), String> {
        self.levels[0][0].z.synchronize()
    }

    /// One step of the coarsest level by dt, as `RefinedTree::step`.
    pub fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> numerical_relativity::Result<()> {
        self.step_s(dt, params, eps_ko).map_err(numerical_relativity::Error::device)
    }

    fn step_s(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        let mut plan = self.plan.take();
        execute(Plan::kept(&mut plan, self.parents()), dt, &mut TreeStep { tree: self, params, eps_ko })?;
        self.plan = plan;
        self.t += dt;
        Ok(())
    }

    /// Which box lies in which, as [`Plan`] takes it.
    fn parents(&self) -> Vec<Vec<usize>> {
        self.levels.iter().map(|l| l.iter().map(|b| b.parent).collect()).collect()
    }

    /// The bytes of its arrays on the card (every field named, as in [`GpuZ4c::held`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn held(&self) -> u64 {
        let Self { levels, t: _, join: _, f_fill: _, f_restrict: _, f_shift: _, plan: _, transfers: _ } = self;
        let one = |b: &GBox| {
            let GBox { z, old, new, older, has_older: _, stencil, origin: _, parent: _ } = b;
            z.held() + bytes_of([old, new, older]) + stencil.iter().map(|(base, wt)| bytes(base) + bytes(wt)).sum::<u64>()
        };
        levels.iter().flatten().map(one).sum()
    }

    /// [`Self::step`] in the order written by hand, for the comparison of `examples/step_list_speed.rs` only.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn step_by_hand(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        self.advance(0, 0, dt, params, eps_ko, 0.0, 0.0)?;
        self.t += dt;
        Ok(())
    }
}

/// Copy the state of `z` into `to`, allocated if it is not there yet.
pub(crate) fn copy_state(z: &GpuZ4c, to: &mut Option<CudaSlice<f64>>) -> Result<(), String> {
    let s = &z.gpu.stream;
    if to.is_none() {
        *to = Some(s.alloc_zeros::<f64>(z.nf * z.n * z.n * z.n).map_err(err)?);
    }
    s.memcpy_dtod(&z.u, to.as_mut().expect("allocated")).map_err(err)
}

/// The tree for [`execute`], with what the equations need.
struct TreeStep<'a> {
    tree: &'a mut GpuRefinedTree,
    params: &'a Z4cParams,
    eps_ko: f64,
}

impl TreeStep<'_> {
    /// The box and its parent.
    fn pair(&mut self, b: BoxId, p: BoxId) -> (&mut GBox, &mut GBox) {
        let (up, here) = self.tree.levels.split_at_mut(b.level);
        (&mut here[0][b.index], &mut up[p.level][p.index])
    }
}

/// The stages are fused (`GpuZ4c::rk4_stage`): the coarsest box with its outer points, finer boxes on the interior only, their band then filled.
/// While its children step, a box holds its state before the step in `y0`, where the first stage left it, and its state after the step in the memory
/// of the Runge–Kutta sum, which nothing needs until its next step.
impl CardBoxes for TreeStep<'_> {
    fn stage(&mut self, b: BoxId, stage: usize, dt: f64) -> Result<(), String> {
        let (kind, c_out, c_acc) = fused(stage, dt);
        self.tree.levels[b.level][b.index].z.rk4_stage(kind, c_out, c_acc, b.level == 0, self.params, self.eps_ko)
    }
    fn finish(&mut self, b: BoxId) -> Result<(), String> {
        self.tree.levels[b.level][b.index].z.end_step(self.params)
    }
    fn band(&mut self, b: BoxId, p: BoxId, at: f64) -> Result<(), String> {
        let f = self.tree.f_fill.clone();
        let (c, p) = self.pair(b, p);
        let older = (c.older.as_ref().ok_or(MISSING)?, c.has_older);
        fill_band(&f, &mut c.z, p.z.y0.as_ref().ok_or(MISSING)?, p.z.acc.as_ref().ok_or(MISSING)?, older, p.z.n, c.stencil.as_ref().ok_or(MISSING)?, at)
    }
    fn keep(&mut self, b: BoxId) -> Result<(), String> {
        self.tree.levels[b.level][b.index].z.keep_in_sum()
    }
    fn hand(&mut self, b: BoxId, p: BoxId) -> Result<(), String> {
        let (c, p) = self.pair(b, p);
        p.z.gpu.stream.memcpy_dtod(p.z.y0.as_ref().ok_or(MISSING)?, c.older.as_mut().ok_or(MISSING)?).map_err(err)?;
        c.has_older = true;
        Ok(())
    }
    fn inject(&mut self, b: BoxId, p: BoxId) -> Result<(), String> {
        let f = self.tree.f_restrict.clone();
        let (c, p) = self.pair(b, p);
        restrict_into(&f, &mut p.z, p.origin, &c.z, c.origin)
    }
}

pub(crate) const MISSING: &str = "a buffer of the box or of its parent is missing";

/// The kernel `name` (of `refine.cu` or `block.cu`) that interpolates from the parent in order `join`.
pub(crate) fn of_order(name: &str, join: JoinOrder) -> String {
    match join.points() {
        4 => name.to_string(),
        n => format!("{name}{n}"),
    }
}

/// Box (n points, spacing h, centre `origin`)'s interpolation stencils in its parent (pn points, spacing ph,
/// centre `porigin`), uploaded ([`stencil_values`]).
#[allow(clippy::too_many_arguments)]
pub(crate) fn band_stencil(s: &std::sync::Arc<device::CudaStream>, n: usize, h: f64, origin: [f64; 3], pn: usize, ph: f64, porigin: [f64; 3], all: bool, join: JoinOrder) -> Result<(CudaSlice<i32>, CudaSlice<f64>), String> {
    let (base, wt) = stencil_values(n, h, origin, pn, ph, porigin, all, join)?;
    Ok((s.clone_htod(&base).map_err(err)?, s.clone_htod(&wt).map_err(err)?))
}

/// The stencils of [`band_stencil`]: per axis and index the base and the `join.points()` weights of `JoinOrder::stencil` at the point's
/// offset from the parent's centre, as `Refined::fill_band` and `RefinedTree::shift_box` compute them. Every band
/// point must have one; with `all`, every point.
#[allow(clippy::too_many_arguments)]
pub(crate) fn stencil_values(n: usize, h: f64, origin: [f64; 3], pn: usize, ph: f64, porigin: [f64; 3], all: bool, join: JoinOrder) -> Result<(Vec<i32>, Vec<f64>), String> {
    let w = join.points();
    let off: [f64; 3] = std::array::from_fn(|a| origin[a] - porigin[a]);
    let coord = |k: usize| (k as f64 - (n - 1) as f64 / 2.0) * h;
    let mut base = vec![0i32; 3 * n];
    let mut wt = vec![0.0f64; 3 * n * w];
    for a in 0..3 {
        for k in 0..n {
            let x = coord(k) + off[a];
            if let Some((bs, weights)) = join.stencil(x, pn, ph) {
                base[a * n + k] = bs as i32;
                wt[(a * n + k) * w..][..w].copy_from_slice(&weights[..w]);
            } else if all || k < BAND || k >= n - BAND {
                return Err("point outside its parent".into());
            }
        }
    }
    Ok((base, wt))
}

/// The weights of the parent's states (older, before, after its step) at parent-step fraction s: quadratic in time
/// with an older state, else linear.
pub(crate) fn band_weights(has_older: bool, s: f64) -> (f64, f64, f64) {
    if has_older { (0.5 * s * (s - 1.0), 1.0 - s * s, 0.5 * s * (s + 1.0)) } else { (0.0, 1.0 - s, s) }
}

/// `Refined::fill_band` (kernel `rf_fill_band`): the band of `child` from its parent's states before and after
/// its step (`old`, `new`; `older`: the step before, and whether there is one), np points per side, at parent-step
/// fraction s, with the child's stencils.
#[allow(clippy::too_many_arguments)]
pub(crate) fn fill_band(f: &CudaFunction, child: &mut GpuZ4c, old: &CudaSlice<f64>, new: &CudaSlice<f64>, older: (&CudaSlice<f64>, bool), np: usize, stencil: &(CudaSlice<i32>, CudaSlice<f64>), s: f64) -> Result<(), String> {
    let (older, has) = older;
    let (w_older, w_old, w_new) = band_weights(has, s);
    let (nc, nf, band, np, has_i) = (child.n as i32, child.nf as i32, BAND as i32, np as i32, has as i32);
    let (base, wt) = stencil;
    let points = band_points([child.n; 3], BAND);
    let mut k = child.gpu.stream.launch_builder(f);
    k.arg(&mut child.u).arg(&nc).arg(&nf).arg(&band).arg(old).arg(new).arg(older).arg(&has_i).arg(&np);
    k.arg(&w_older).arg(&w_old).arg(&w_new).arg(base).arg(wt);
    unsafe { k.launch(blocks(child.nf * points)) }.map(|_| ()).map_err(err)
}

/// The first child index restricted (even, as `Refined::restrict` has it).
pub(crate) const RESTRICT_FROM: usize = RESTRICT_MARGIN + (RESTRICT_MARGIN % 2);

/// The parent index (np points, spacing `h`) that coincides with the child's index 0 (nc points), per axis.
pub(crate) fn restrict_offset(np: usize, h: f64, porigin: [f64; 3], nc: usize, corigin: [f64; 3]) -> [i32; 3] {
    std::array::from_fn(|a| {
        let d = corigin[a] - porigin[a];
        (((np - 1) / 2) as i64 + (d / h).round() as i64 - ((nc - 1) / 4) as i64) as i32
    })
}

/// `Refined::restrict` (kernel `rf_restrict`): the child's values at the parent's points inside the child's
/// interior copied into the parent (centres `porigin`, `corigin`).
pub(crate) fn restrict_into(f: &CudaFunction, p: &mut GpuZ4c, porigin: [f64; 3], ch: &GpuZ4c, corigin: [f64; 3]) -> Result<(), String> {
    let (np, nc) = (p.n, ch.n);
    let off = restrict_offset(np, p.h, porigin, nc, corigin);
    let lo = RESTRICT_FROM;
    // a box no wider than its margins has no interior to restrict (as on the processor)
    if nc <= 2 * lo {
        return Ok(());
    }
    let m = (nc - 2 * lo).div_ceil(2);
    let (npi, nci, nf, loi) = (np as i32, nc as i32, p.nf as i32, lo as i32);
    let mut k = p.gpu.stream.launch_builder(f);
    k.arg(&mut p.u).arg(&ch.u).arg(&npi).arg(&nci).arg(&nf).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&loi);
    unsafe { k.launch(blocks(m * m * m * p.nf)) }.map(|_| ()).map_err(err)
}

impl RefinedStepper for GpuRefinedTree {
    fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> numerical_relativity::Result<()> {
        GpuRefinedTree::step(self, dt, params, eps_ko).map_err(Into::into)
    }
    fn download_into(&mut self, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        GpuRefinedTree::download_into(self, r).map_err(Into::into)
    }
    fn download_level(&mut self, l: usize, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        for (i, b) in self.levels[l].iter().enumerate() {
            b.z.download_state(r.levels[l][i].grid.raw_mut())?;
        }
        Ok(())
    }
    fn download_shift(&mut self, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        use numerical_relativity::spacetime::z4c::Z_BETA;
        for (l, level) in self.levels.iter().enumerate() {
            for (i, b) in level.iter().enumerate() {
                let z = &b.z;
                let npts = z.n * z.n * z.n;
                let v = z.gpu.stream.clone_dtoh(&z.u.slice(Z_BETA * npts..(Z_BETA + 3) * npts)).map_err(err)?;
                let st = z.nf;
                let raw = r.levels[l][i].grid.raw_mut();
                for p in 0..npts {
                    for k in 0..3 {
                        raw[p * st + Z_BETA + k] = v[k * npts + p];
                    }
                }
            }
        }
        Ok(())
    }
    fn upload_from(&mut self, r: &RefinedTree) -> numerical_relativity::Result<()> {
        GpuRefinedTree::upload_from(self, r).map_err(Into::into)
    }
    fn follow(&mut self, r: &mut RefinedTree, from: usize, target: FollowTarget) -> numerical_relativity::Result<bool> {
        GpuRefinedTree::follow(self, r, from, target).map_err(Into::into)
    }
}

/// The GPU stepper of the run-file runner (`[device] kind = "gpu"` for punctures and flat runs, with
/// one box per level or chains of boxes; [`crate::GpuBackend`]); one periodic grid through [`PeriodicTree`].
pub(crate) fn tree_stepper(r: &RefinedTree) -> Result<Box<dyn RefinedStepper>, String> {
    if r.levels[0][0].grid.boundary() == numerical_relativity::spacetime::z4c_grid::Z4cBoundary::Periodic {
        return Ok(Box::new(PeriodicTree::new(r)?));
    }
    Ok(Box::new(GpuRefinedTree::new(r)?))
}

/// A tree that is one periodic grid ([`GpuPeriodic`]), as the runner's stepper.
struct PeriodicTree {
    g: GpuPeriodic,
    t: f64,
}

impl PeriodicTree {
    fn new(r: &RefinedTree) -> Result<Self, String> {
        if r.levels.len() != 1 || r.levels[0].len() != 1 {
            return Err("[grid] boundary = \"periodic\" is for one grid without refinement".into());
        }
        // (the runner gives the parameters with every step)
        Ok(Self { g: GpuPeriodic::of_grid(&r.levels[0][0].grid, Z4cParams::default(), 0.0)?, t: r.t })
    }
}

impl RefinedStepper for PeriodicTree {
    fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> numerical_relativity::Result<()> {
        self.g.set_params(*params, eps_ko);
        self.g.step(dt, self.t)?;
        self.t += dt;
        Ok(())
    }
    fn download_into(&mut self, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        self.download_level(0, r)?;
        r.set_older(0, 0, None);
        r.t = self.t;
        Ok(())
    }
    fn download_level(&mut self, l: usize, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        self.g.download(r.levels[l][0].grid.raw_mut()).map_err(Into::into)
    }
    fn download_shift(&mut self, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        // (the whole state: one small grid)
        self.download_level(0, r)
    }
    fn upload_from(&mut self, r: &RefinedTree) -> numerical_relativity::Result<()> {
        self.g.upload(r.levels[0][0].grid.raw())?;
        self.t = r.t;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gpu_available;
    use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

    fn pulse(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
        let r2a = (x[0] + 4.8) * (x[0] + 4.8) + x[1] * x[1] + x[2] * x[2];
        let r2b = (x[0] - 4.8) * (x[0] - 4.8) + x[1] * x[1] + 0.5 * x[2] * x[2];
        let a = 1.0 + 0.05 * (-r2a).exp() + 0.03 * (-r2b).exp();
        ([1.0 + 0.01 * (-r2a).exp(), 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], a, [0.02 * (-r2b).exp(), 0.0, 0.0])
    }

    /// GR4: two chains of boxes (one per "puncture") with an asymmetric pulse; the points approach, the
    /// boxes follow and merge (level 1 first, then level 2) through the processor objects, with steps in
    /// between. Every box is computationally equivalent to the processor tree's throughout.
    #[test]
    fn gpu_tree_matches_cpu() {
        if !gpu_available() {
            println!("GR4 skipped: no GPU device");
            return;
        }
        let params = Z4cParams::default();
        let p = [[-4.8, 0.0, 0.0], [4.8, 0.0, 0.0]];
        let make = || {
            let mut layout = RefinedTree::puncture_layout(29, 17, 0.8, 3, 1, [0.0; 3], &p);
            for (g, _) in layout[2].iter_mut() {
                *g = Z4cGrid::new(9, 0.2, Z4cBoundary::Sommerfeld);
            }
            let mut t = RefinedTree::new(layout).unwrap();
            t.levels[0][0].grid.set_radpower(Some(1.0));
            t.fill_from_adm(pulse);
            t
        };
        let mut cpu = make();
        let mut mirror = make();
        let mut gpu = GpuRefinedTree::new(&mirror).unwrap();
        let mut x = 4.8;
        let mut merges = 0;
        for step in 0..48 {
            cpu.step(0.2, &params, 0.1);
            gpu.step(0.2, &params, 0.1).unwrap();
            x -= 0.1;
            let pts = [[-x, 0.0, 0.0], [x, 0.0, 0.0]];
            if cpu.needs_follow(1, &pts) {
                let before = cpu.levels.iter().map(|l| l.len()).sum::<usize>();
                cpu.follow(1, &pts).unwrap();
                gpu.download_into(&mut mirror).unwrap();
                mirror.follow(1, &pts).unwrap();
                gpu.upload_from(&mirror).unwrap();
                merges += before - cpu.levels.iter().map(|l| l.len()).sum::<usize>();
            }
            gpu.download_into(&mut mirror).unwrap();
            let (mut diff, mut total) = (0usize, 0usize);
            for (a, b) in cpu.levels.iter().flatten().zip(mirror.levels.iter().flatten()) {
                assert_eq!(a.origin, b.origin, "step {step}: box positions differ");
                for (u, v) in a.grid.raw().iter().zip(b.grid.raw()) {
                    total += 1;
                    if u.to_bits() != v.to_bits() {
                        diff += 1;
                    }
                }
            }
            assert_eq!(diff, 0, "step {step}: {diff} of {total} values differ");
        }
        assert_eq!(merges, 2, "both levels merged");
        println!("GR4: two chains, followed and merged on the GPU: 0 values differ over 48 steps");
    }

    /// Two chains of boxes as in GR4, on the processor and on the GPU.
    fn two_chains() -> RefinedTree {
        let p = [[-4.8, 0.0, 0.0], [4.8, 0.0, 0.0]];
        let mut layout = RefinedTree::puncture_layout(29, 17, 0.8, 3, 1, [0.0; 3], &p);
        for (g, _) in layout[2].iter_mut() {
            *g = Z4cGrid::new(9, 0.2, Z4cBoundary::Sommerfeld);
        }
        let mut t = RefinedTree::new(layout).unwrap();
        t.levels[0][0].grid.set_radpower(Some(1.0));
        t.fill_from_adm(pulse);
        t
    }

    /// The number of values of `a` and `b` (every box, and every time history) whose bits differ; panics when
    /// the layouts differ.
    fn differing(a: &RefinedTree, b: &RefinedTree) -> (usize, usize) {
        let (mut diff, mut total) = (0usize, 0usize);
        let mut count = |u: &[f64], v: &[f64]| {
            assert_eq!(u.len(), v.len());
            total += u.len();
            diff += u.iter().zip(v).filter(|(x, y)| x.to_bits() != y.to_bits()).count();
        };
        for l in 0..a.levels.len() {
            assert_eq!(a.levels[l].len(), b.levels[l].len(), "level {l}: box counts differ");
            for i in 0..a.levels[l].len() {
                let (x, y) = (&a.levels[l][i], &b.levels[l][i]);
                assert_eq!((x.origin, x.parent), (y.origin, y.parent), "box ({l}, {i}): positions differ");
                count(x.grid.raw(), y.grid.raw());
                assert_eq!(a.older(l, i).is_some(), b.older(l, i).is_some(), "box ({l}, {i}): time history");
                if let (Some(u), Some(v)) = (a.older(l, i), b.older(l, i)) {
                    count(u, v);
                }
            }
        }
        (diff, total)
    }

    /// GR5: two chains whose "punctures" wander in all three directions (up to two cells per move, diagonal
    /// moves, no merge): every move runs on the GPU (`GpuRefinedTree::follow`, kernel `rf_shift`) with no whole-state
    /// transfer, and every box and time history is computationally equivalent to the processor tree's after every step.
    #[test]
    fn gpu_follow_moves_boxes_on_the_device() {
        if !gpu_available() {
            println!("GR5 skipped: no GPU device");
            return;
        }
        let params = Z4cParams::default();
        let mut cpu = two_chains();
        let mut mirror = two_chains();
        let mut gpu = GpuRefinedTree::new(&mirror).unwrap();
        let (mut moves, mut transfers) = (0, 0);
        for step in 0..40 {
            cpu.step(0.2, &params, 0.1);
            gpu.step(0.2, &params, 0.1).unwrap();
            // each point stays 4.0 or more from the plane x = 0 (no merge) and moves up to 0.5 per step
            let t = (step + 1) as f64;
            let a = [-4.4 - 0.4 * (0.3 * t).sin(), 1.6 * (0.3 * t).sin(), 0.8 * (0.25 * t).sin()];
            let pts = [a, [-a[0], -a[1], -a[2]]];
            let target = FollowTarget::Punctures(&pts);
            assert!(cpu.plan_follow(1, target).is_some(), "step {step}: boxes would merge");
            if cpu.needs_follow_to(1, target) {
                cpu.follow(1, &pts).unwrap();
                let before = gpu.full_transfers();
                assert!(gpu.follow(&mut mirror, 1, target).unwrap());
                let after = gpu.full_transfers();
                transfers += after.0 + after.1 - before.0 - before.1;
                moves += 1;
            }
            gpu.download_into(&mut mirror).unwrap();
            let (diff, total) = differing(&cpu, &mirror);
            assert_eq!(diff, 0, "step {step}: {diff} of {total} values differ");
        }
        assert!(moves >= 10, "only {moves} follows");
        assert_eq!(transfers, 0, "moving boxes on the GPU needs no whole-state transfer");
        println!("GR5: {moves} follows on the GPU without transfers: 0 values differ over 40 steps");
    }

    /// GR7: adaptive refinement (3d) on the GPU: a pulse whose tags (a user tagger, 7f) move across the grid
    /// and the χ/lapse criterion; every few steps the GPU state is regridded through the processor
    /// (`RefinedStepper::regrid`: download, `RefinedTree::regrid`, upload), boxes appear, move, split and merge,
    /// and every box and time history is computationally equivalent to the processor tree's after every step.
    #[test]
    fn gpu_adaptive_regrid_matches_cpu() {
        use numerical_relativity::mesh::refinement_tree::{RefineCriterion, RegridSettings};
        if !gpu_available() {
            println!("GR7 skipped: no GPU device");
            return;
        }
        let params = Z4cParams::default();
        let make = || {
            let layout = vec![
                vec![(Z4cGrid::new(33, 0.8, Z4cBoundary::Sommerfeld), [0.0; 3])],
                vec![(Z4cGrid::new(17, 0.4, Z4cBoundary::Sommerfeld), [0.0; 3])],
                vec![(Z4cGrid::new(17, 0.2, Z4cBoundary::Sommerfeld), [0.0; 3])],
            ];
            let mut t = RefinedTree::new(layout).unwrap();
            t.levels[0][0].grid.set_radpower(Some(1.0));
            t.fill_from_adm(pulse);
            t
        };
        let s = RegridSettings { from: 1, criterion: RefineCriterion::LapseGradient, threshold: 0.004, buffer: 1, ..Default::default() };
        // two tagged points that approach each other along x
        let pts = |step: usize| {
            let x = 4.0 - 0.15 * step as f64;
            [[-x, 0.3, 0.1], [x, -0.2, 0.0]]
        };
        let tag = |p: [[f64; 3]; 2]| move |_l: usize, x: [f64; 3], _h: f64| p.iter().any(|q| (0..3).all(|a| (x[a] - q[a]).abs() < 0.7));
        let mut cpu = make();
        let mut mirror = make();
        let mut gpu = GpuRefinedTree::new(&mirror).unwrap();
        let (mut regrids, mut changed, mut layouts) = (0, 0, std::collections::BTreeSet::new());
        for step in 0..32 {
            cpu.step(0.2, &params, 0.1);
            gpu.step(0.2, &params, 0.1).unwrap();
            if step % 2 == 1 {
                let tagger = tag(pts(step));
                let a = cpu.regrid(&s, Some(&tagger)).unwrap();
                let b = RefinedStepper::regrid(&mut gpu, &mut mirror, &mut |r: &mut RefinedTree| r.regrid(&s, Some(&tagger))).unwrap();
                assert_eq!(a, b, "step {step}: the regrids differ");
                regrids += 1;
                changed += a.changed as usize;
                layouts.insert(a.boxes.clone());
            }
            gpu.download_into(&mut mirror).unwrap();
            let (diff, total) = differing(&cpu, &mirror);
            assert_eq!(diff, 0, "step {step}: {diff} of {total} values differ");
        }
        assert!(changed >= 5, "only {changed} of {regrids} regrids changed the boxes");
        println!("GR7: {regrids} regrids ({changed} changed the boxes; layouts {layouts:?}): 0 values differ over 32 steps");
    }

    /// GR6: GR4 through `GpuRefinedTree::follow`: the boxes shift on the GPU and the two follows that merge
    /// boxes (level 1, then level 2) go through the processor; a whole-state download and upload only for
    /// those, and every value is computationally equivalent to the processor tree's throughout.
    #[test]
    fn gpu_follow_with_merges_matches_cpu() {
        if !gpu_available() {
            println!("GR6 skipped: no GPU device");
            return;
        }
        let params = Z4cParams::default();
        let mut cpu = two_chains();
        let mut mirror = two_chains();
        let mut gpu = GpuRefinedTree::new(&mirror).unwrap();
        let mut x = 4.8;
        let (mut on_device, mut through_processor, mut merges, mut transfers) = (0, 0, 0, (0, 0));
        for step in 0..48 {
            cpu.step(0.2, &params, 0.1);
            gpu.step(0.2, &params, 0.1).unwrap();
            x -= 0.1;
            let pts = [[-x, 0.0, 0.0], [x, 0.0, 0.0]];
            let target = FollowTarget::Punctures(&pts);
            if cpu.needs_follow_to(1, target) {
                let boxes = |t: &RefinedTree| t.levels.iter().map(|l| l.len()).sum::<usize>();
                let before = boxes(&cpu);
                match cpu.plan_follow(1, target) {
                    Some(_) => on_device += 1,
                    None => through_processor += 1,
                }
                cpu.follow(1, &pts).unwrap();
                let t0 = gpu.full_transfers();
                gpu.follow(&mut mirror, 1, target).unwrap();
                let t1 = gpu.full_transfers();
                transfers = (transfers.0 + t1.0 - t0.0, transfers.1 + t1.1 - t0.1);
                merges += before - boxes(&cpu);
            }
            gpu.download_into(&mut mirror).unwrap();
            let (diff, total) = differing(&cpu, &mirror);
            assert_eq!(diff, 0, "step {step}: {diff} of {total} values differ");
        }
        assert_eq!(merges, 2, "both levels merged");
        assert!(on_device >= 10, "only {on_device} follows on the GPU");
        assert_eq!(transfers, (through_processor, through_processor), "one download and upload per merging follow");
        println!("GR6: {on_device} follows on the GPU, {through_processor} with merges through the processor: 0 values differ over 48 steps");
    }

    /// GR11: electromagnetic fields on the tree. Two chains of boxes with Maxwell
    /// matter (`RefinedTree::puncture_layout_with`), a pulse in the metric and a field in every box; the boxes
    /// follow on the GPU, merge through the processor, and then regrid around a moving tag (new boxes, fields
    /// interpolated from their parents). Every value, the six field components included, is computationally equivalent to
    /// the processor tree's after every step.
    #[test]
    fn gpu_tree_maxwell_matches_cpu() {
        if !gpu_available() {
            println!("GR11 skipped: no GPU device");
            return;
        }
        tree_with_light_matches_cpu(std::sync::Arc::new(numerical_relativity::spacetime::matter::Maxwell));
    }

    /// GR11 with Maxwell plus divergence cleaning (S4's `MaxwellCleaning`, eight fields: its kernels come through
    /// `builtin_gpu_matter`).
    #[test]
    fn gpu_tree_maxwell_cleaning_matches_cpu() {
        if !gpu_available() {
            println!("GR11 (cleaning) skipped: no GPU device");
            return;
        }
        tree_with_light_matches_cpu(std::sync::Arc::new(numerical_relativity::spacetime::matter::MaxwellCleaning::new(1.0)));
    }

    fn tree_with_light_matches_cpu(m: std::sync::Arc<dyn numerical_relativity::spacetime::matter::Matter>) {
        use numerical_relativity::mesh::refinement_tree::{RefineCriterion, RegridSettings};
        let params = Z4cParams::default();
        let em = |x: [f64; 3]| {
            let g = 1e-2 * (-((x[0] - 1.0) * (x[0] - 1.0) + x[1] * x[1] + x[2] * x[2]) / 8.0).exp();
            ([-x[1] * g, x[0] * g, 0.3 * g], [0.2 * x[2] * g, 0.1 * g, -0.5 * x[0] * g])
        };
        let make = || {
            let p = [[-4.8, 0.0, 0.0], [4.8, 0.0, 0.0]];
            let mut layout = RefinedTree::puncture_layout_with(29, 17, 0.8, 3, 1, [0.0; 3], &p, Some(m.clone()));
            for (g, _) in layout[2].iter_mut() {
                *g = Z4cGrid::new_with_matter(9, 0.2, Z4cBoundary::Sommerfeld, m.clone());
            }
            let mut t = RefinedTree::new(layout).unwrap();
            t.levels[0][0].grid.set_radpower(Some(1.0));
            t.fill_from_adm(pulse);
            t.fill_em(em);
            t
        };
        let mut cpu = make();
        let mut mirror = make();
        let mut gpu = GpuRefinedTree::new(&mirror).unwrap();
        let s = RegridSettings { from: 1, criterion: RefineCriterion::LapseGradient, threshold: 0.004, buffer: 1, ..Default::default() };
        let mut x = 4.8;
        let (mut on_device, mut merges, mut regrids) = (0, 0, 0);
        for step in 0..60 {
            cpu.step(0.2, &params, 0.1);
            gpu.step(0.2, &params, 0.1).unwrap();
            if step < 46 {
                x -= 0.1;
                let pts = [[-x, 0.0, 0.0], [x, 0.0, 0.0]];
                let target = FollowTarget::Punctures(&pts);
                if cpu.needs_follow_to(1, target) {
                    let boxes = |t: &RefinedTree| t.levels.iter().map(|l| l.len()).sum::<usize>();
                    let before = boxes(&cpu);
                    on_device += cpu.plan_follow(1, target).is_some() as usize;
                    cpu.follow(1, &pts).unwrap();
                    gpu.follow(&mut mirror, 1, target).unwrap();
                    merges += before - boxes(&cpu);
                }
            } else if step % 2 == 1 {
                let q = 2.0 - 0.2 * (step - 46) as f64;
                let tagger = move |_l: usize, x: [f64; 3], _h: f64| (x[0] - q).abs() < 0.7 && (x[1] - 0.4).abs() < 0.7 && x[2].abs() < 0.7;
                let a = cpu.regrid(&s, Some(&tagger)).unwrap();
                let b = RefinedStepper::regrid(&mut gpu, &mut mirror, &mut |r: &mut RefinedTree| r.regrid(&s, Some(&tagger))).unwrap();
                assert_eq!(a, b, "step {step}: the regrids differ");
                regrids += a.changed as usize;
            }
            gpu.download_into(&mut mirror).unwrap();
            let st = numerical_relativity::spacetime::z4c::Z4C_FIELDS + m.field_names().len();
            assert!(mirror.levels.iter().flatten().all(|n| n.grid.has_maxwell() && n.grid.raw().len() == st * n.grid.n().pow(3)));
            let (diff, total) = differing(&cpu, &mirror);
            assert_eq!(diff, 0, "step {step}: {diff} of {total} values differ");
        }
        assert_eq!(merges, 2, "both levels merged");
        assert!(on_device >= 10 && regrids >= 2, "{on_device} follows on the GPU, {regrids} regrids that changed the boxes");
        println!("GR11: {} on the tree: {on_device} follows on the GPU, {merges} merges, {regrids} regrids: 0 values differ over 60 steps", m.name());
    }

    /// GR10 (roadmap 2g-b): GR6 with BSSN (`Formulation::Bssn`, the moving-puncture gauge): the boxes follow on the
    /// GPU, merge through the processor, and every value is computationally equivalent to the processor tree's after every step.
    #[test]
    fn gpu_tree_bssn_matches_cpu() {
        if !gpu_available() {
            println!("GR10 skipped: no GPU device");
            return;
        }
        let params = Z4cParams::default().with_formulation(numerical_relativity::spacetime::z4c::Formulation::Bssn);
        let mut cpu = two_chains();
        let mut mirror = two_chains();
        let mut gpu = GpuRefinedTree::new(&mirror).unwrap();
        let mut x = 4.8;
        let (mut on_device, mut through_processor, mut merges, mut transfers) = (0, 0, 0, (0, 0));
        for step in 0..48 {
            cpu.step(0.2, &params, 0.1);
            gpu.step(0.2, &params, 0.1).unwrap();
            x -= 0.1;
            let pts = [[-x, 0.0, 0.0], [x, 0.0, 0.0]];
            let target = FollowTarget::Punctures(&pts);
            if cpu.needs_follow_to(1, target) {
                let boxes = |t: &RefinedTree| t.levels.iter().map(|l| l.len()).sum::<usize>();
                let before = boxes(&cpu);
                match cpu.plan_follow(1, target) {
                    Some(_) => on_device += 1,
                    None => through_processor += 1,
                }
                cpu.follow(1, &pts).unwrap();
                let t0 = gpu.full_transfers();
                gpu.follow(&mut mirror, 1, target).unwrap();
                let t1 = gpu.full_transfers();
                transfers = (transfers.0 + t1.0 - t0.0, transfers.1 + t1.1 - t0.1);
                merges += before - boxes(&cpu);
            }
            gpu.download_into(&mut mirror).unwrap();
            let (diff, total) = differing(&cpu, &mirror);
            assert_eq!(diff, 0, "step {step}: {diff} of {total} values differ");
        }
        assert_eq!(merges, 2, "both levels merged");
        assert!(on_device >= 10, "only {on_device} follows on the GPU");
        assert_eq!(transfers, (through_processor, through_processor), "one download and upload per merging follow");
        println!("GR10: {on_device} follows on the GPU, {through_processor} with merges through the processor: 0 values differ over 48 steps");
    }

    /// GR11: the shift-weighted dissipation (`Z4cParams::ko_shift_weight` = 8/3, arXiv:2612.25040) on the refined
    /// tree: every box is computationally equivalent to the processor tree's after each of 16 steps, and the weight changes the
    /// result (the pulse has β ≠ 0).
    #[test]
    fn gpu_tree_shift_weighted_dissipation_matches_cpu() {
        if !gpu_available() {
            println!("GR11 skipped: no GPU device");
            return;
        }
        let params = Z4cParams::default().with_ko_shift_weight(8.0 / 3.0);
        let mut cpu = two_chains();
        let mut plain = two_chains();
        let mut mirror = two_chains();
        let mut gpu = GpuRefinedTree::new(&mirror).unwrap();
        for step in 0..16 {
            cpu.step(0.2, &params, 0.1);
            plain.step(0.2, &Z4cParams::default(), 0.1);
            gpu.step(0.2, &params, 0.1).unwrap();
            gpu.download_into(&mut mirror).unwrap();
            let (diff, total) = differing(&cpu, &mirror);
            assert_eq!(diff, 0, "step {step}: {diff} of {total} values differ");
        }
        let (changed, total) = differing(&cpu, &plain);
        println!("GR11: 0 values differ over 16 steps; the weight changed {changed} of {total} values");
        assert!(changed > total / 4, "the weight changed only {changed} of {total} values");
    }

    /// GR12: as GR11 with the constraint damping κ₁/α (`Damping::divide_by_lapse`), Z4c and CCZ4.
    #[test]
    fn gpu_tree_damping_divided_by_the_lapse_matches_cpu() {
        if !gpu_available() {
            println!("GR12 skipped: no GPU device");
            return;
        }
        for formulation in [numerical_relativity::spacetime::z4c::Formulation::Z4c, numerical_relativity::spacetime::z4c::Formulation::Ccz4] {
            let off = Z4cParams::default().with_formulation(formulation).with_damping(0.5, 0.0);
            let params = off.with_damping_divided_by_lapse(true);
            let (mut cpu, mut plain, mut mirror) = (two_chains(), two_chains(), two_chains());
            let mut gpu = GpuRefinedTree::new(&mirror).unwrap();
            for step in 0..8 {
                cpu.step(0.2, &params, 0.1);
                plain.step(0.2, &off, 0.1);
                gpu.step(0.2, &params, 0.1).unwrap();
                gpu.download_into(&mut mirror).unwrap();
                let (diff, total) = differing(&cpu, &mirror);
                assert_eq!(diff, 0, "{formulation:?}, step {step}: {diff} of {total} values differ");
            }
            let (changed, total) = differing(&cpu, &plain);
            println!("GR12 {formulation:?}: 0 values differ over 8 steps; the option changed {changed} of {total} values");
            assert!(changed > total / 4, "the option changed only {changed} of {total} values");
        }
    }

    /// GR13: as GR11 with the metric's Γ in Z4c's Ricci tensor (`Z4cParams::ricci_gamma`).
    #[test]
    fn gpu_tree_metrics_gamma_in_the_ricci_tensor_matches_cpu() {
        if !gpu_available() {
            println!("GR13 skipped: no GPU device");
            return;
        }
        let params = Z4cParams::default().with_ricci_gamma(numerical_relativity::spacetime::z4c::RicciGamma::FromMetric);
        let (mut cpu, mut plain, mut mirror) = (two_chains(), two_chains(), two_chains());
        let mut gpu = GpuRefinedTree::new(&mirror).unwrap();
        for step in 0..8 {
            cpu.step(0.2, &params, 0.1);
            plain.step(0.2, &Z4cParams::default(), 0.1);
            gpu.step(0.2, &params, 0.1).unwrap();
            gpu.download_into(&mut mirror).unwrap();
            let (diff, total) = differing(&cpu, &mirror);
            assert_eq!(diff, 0, "step {step}: {diff} of {total} values differ");
        }
        let (changed, total) = differing(&cpu, &plain);
        println!("GR13: 0 values differ over 8 steps; the option changed {changed} of {total} values");
        assert!(changed > total / 4, "the option changed only {changed} of {total} values");
    }

    /// The time of the bands' fills and of a coarse step (`plan_band_kernel.md`, marks B6, B7 and B9): R1 merged at
    /// M/32, 4 boxes of 81 points and 3 of 97 (small boxes when emulated, where only the digest means anything).
    /// The digest is of every value after 3 coarse steps.
    #[test]
    #[ignore = "a measurement: run it alone on an idle card"]
    fn band_speed_vacuum() {
        if !gpu_available() {
            println!("band speed, vacuum: skipped, no GPU device");
            return;
        }
        let (common, fine) = if cfg!(feature = "emulate") { (25, 33) } else { (81, 97) };
        let h = |l: usize| 160.0 / (common - 1) as f64 / (1 << l) as f64;
        let layout = (0..7).map(|l| vec![(Z4cGrid::new(if l < 4 { common } else { fine }, h(l), Z4cBoundary::Sommerfeld), [0.0; 3])]).collect();
        let mut t = RefinedTree::new(layout).unwrap();
        t.levels[0][0].grid.set_radpower(Some(1.0));
        t.fill_from_adm(pulse);
        let mut gpu = GpuRefinedTree::new(&t).unwrap();
        let (params, dt) = (Z4cParams::default(), 0.25 * h(0));
        let s = gpu.levels[0][0].z.gpu.stream.clone();
        gpu.step(dt, &params, 0.1).unwrap(); // (the time history of every box; the card at speed)
        s.synchronize().unwrap();
        let clock = std::time::Instant::now();
        for _ in 0..2 {
            gpu.step(dt, &params, 0.1).unwrap();
        }
        s.synchronize().unwrap();
        let step = clock.elapsed().as_secs_f64() * 1e3 / 2.0;
        gpu.download_into(&mut t).unwrap();
        let digest = t.levels.iter().flatten().flat_map(|b| b.grid.raw()).fold(0xcbf29ce484222325u64, |d, x| (d ^ x.to_bits()).wrapping_mul(0x100000001b3));
        // the fills of one coarse step: 4 stages of 2^l steps on level l
        let clock = std::time::Instant::now();
        let mut fills = 0;
        for l in 1..7 {
            for _ in 0..4 << l {
                let (b, parent) = (BoxId { level: l, index: 0 }, BoxId { level: l - 1, index: 0 });
                TreeStep { tree: &mut gpu, params: &params, eps_ko: 0.1 }.band(b, parent, 0.5).unwrap();
                fills += 1;
            }
        }
        s.synchronize().unwrap();
        let fill = clock.elapsed().as_secs_f64() * 1e3;
        println!("band speed, vacuum, 4 boxes of {common} and 3 of {fine} points: a coarse step {step:.1} ms, its {fills} fills {fill:.1} ms; digest {digest:016x}");
    }
}
