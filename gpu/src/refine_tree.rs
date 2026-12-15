//! Mesh refinement with several boxes per level on the GPU (roadmap 2i): [`GpuRefinedTree`] evolves a
//! `numerical_relativity::refinement_tree::RefinedTree` on the graphics card, equal to the processor bit for
//! bit, with the kernels of [`crate::refine`].
//!
//! Every box is a [`GpuZ4c`] on one stream sharing the compiled Z4c kernels; the steps are those of
//! `RefinedTree::step` (Berger–Oliger RK4, each box's band filled from its parent at every stage, children
//! restricted into their parent after its step), in the same order.
//!
//! Moving boxes ([`GpuRefinedTree::follow`], roadmap 3v-e): a box that shifts by whole parent cells is moved
//! on the GPU (kernel `rf_shift`: kept points copied, the new layers interpolated from the parent as
//! `RefinedTree::shift_box` does), and the processor tree gets only the new layout (`RefinedTree::move_layout`).
//! A follow in which boxes merge (rare: once per level when the black holes approach) still goes through
//! the processor objects: download, `RefinedTree::follow`, upload (the changed layout rebuilds the boxes).
//!
//! Adaptive refinement (roadmap 3d) regrids through the processor as well (`RefinedStepper::regrid`'s default:
//! download, `RefinedTree::regrid`, upload when the layout changed), so the GPU equals the processor bit for
//! bit; stepping stays on the GPU.
//!
//! Out-of-core ([`crate::tiers`], roadmap 0.10): with `[evolution] out_of_core = "auto"` a tree larger than the card's
//! memory keeps its coarse boxes in pinned host memory and streams them onto the card for their steps, for their
//! children's band filling and for the restriction into them; the Runge–Kutta work arrays are shared by all boxes.
//! The kernels and their order are those of the in-core tree, so the results are the same bit for bit.

use crate::device::{self, CudaFunction, CudaSlice, PushKernelArg};
use crate::refine::REFINE_SRC;
use crate::tiers::{self, Access, Kind, Slot, TierStats, Tiers};
use crate::{blocks, to_field_major, to_point_major, Gpu, GpuZ4c, Storage};
use numerical_relativity::refinement::RESTRICT_MARGIN;
use numerical_relativity::refinement_tree::{FollowTarget, RefinedTree, Shift};
use numerical_relativity::residency::{self, BoxBytes, GpuMemory};
use numerical_relativity::runner::RefinedStepper;
use numerical_relativity::sphere::axis_stencil;
use numerical_relativity::z4c::Z4cParams;
use Access::{Read, ReadWrite, Write};

const BAND: usize = 3;

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// The slots of a box (`GBox::field`): its state, its parent's earlier state (refined boxes), and its states before
/// and after its step (read by its children's bands).
const U: usize = 0;
const OLDER: usize = 1;
const OLD: usize = 2;
const NEW: usize = 3;
const SLOTS: usize = 4;

/// One box on the GPU with its work buffers (those of the RK4 step are the box's own, `GpuZ4c::rk4_stage`; out of
/// core they are lent from the pool for the step).
struct GBox {
    z: GpuZ4c,
    /// This box's state before and after its step (for its children's time interpolation).
    old: CudaSlice<f64>,
    new: CudaSlice<f64>,
    /// The parent's state at the previous parent time (sized as the parent), and whether there is one.
    older: Option<CudaSlice<f64>>,
    has_older: bool,
    /// Interpolation stencils of the band in the parent (base and weights per axis).
    stencil: Option<(CudaSlice<i32>, CudaSlice<f64>)>,
    origin: [f64; 3],
    parent: usize,
    /// Where the buffers U, OLDER, OLD, NEW are (in-core: on the card for good).
    slots: [Slot; SLOTS],
    /// Out of core: whether the box stays on the card.
    resident: bool,
}

impl GBox {
    /// Slot k's field and state.
    fn field(&mut self, k: usize) -> (&mut CudaSlice<f64>, &mut Slot) {
        let f = match k {
            U => &mut self.z.u,
            OLDER => self.older.as_mut().expect("a refined box"),
            OLD => &mut self.old,
            _ => &mut self.new,
        };
        (f, &mut self.slots[k])
    }
}

/// A refinement tree on the GPU.
pub struct GpuRefinedTree {
    levels: Vec<Vec<GBox>>,
    pub t: f64,
    f_fill: CudaFunction,
    f_restrict: CudaFunction,
    f_shift: CudaFunction,
    /// Whole-state transfers so far: (downloads, uploads), for tests and profiles.
    transfers: std::cell::Cell<(usize, usize)>,
    /// The tiers when the tree is out of core.
    tiers: Option<Tiers>,
}

impl GpuRefinedTree {
    /// The tree `r` (fields, time, layout, time history) on the GPU, in-core.
    pub fn new(r: &RefinedTree) -> Result<Self, String> {
        Self::with_memory(r, GpuMemory::default())
    }

    /// The tree `r` on the GPU, out of core when `mem` asks for it and the tree does not fit the budget.
    pub fn with_memory(r: &RefinedTree, mem: GpuMemory) -> Result<Self, String> {
        let g0 = &r.levels[0][0].grid;
        let mut z0 = GpuZ4c::new(g0.n(), g0.h(), g0.raw().len() / g0.n().pow(3), g0.raw())?;
        z0.set_radpower(g0.radpower())?;
        let k = z0.gpu.load(REFINE_SRC, &["rf_fill_band", "rf_restrict", "rf_shift"])?;
        let gpu = Gpu { ctx: z0.gpu.ctx.clone(), stream: z0.gpu.stream.clone() };
        let tiers = tiers::decide(&gpu, &mem, &Self::bytes(r, z0.nf, g0.radpower().is_some()), 0)?;
        let b0 = Self::gbox(z0, None, [0.0; 3], 0, tiers.is_some())?;
        let mut me = Self {
            levels: vec![vec![b0]],
            t: 0.0,
            f_fill: k[0].clone(),
            f_restrict: k[1].clone(),
            f_shift: k[2].clone(),
            transfers: std::cell::Cell::new((0, 0)),
            tiers,
        };
        me.adopt(0, 0)?;
        me.upload_from(r)?;
        Ok(me)
    }

    /// The bytes of `r`'s boxes on the card (`residency::z4c_box`), nf fields per point.
    pub(crate) fn bytes(r: &RefinedTree, nf: usize, newrad: bool) -> Vec<Vec<BoxBytes>> {
        (0..r.levels.len())
            .map(|l| {
                (0..r.levels[l].len())
                    .map(|i| {
                        let nd = &r.levels[l][i];
                        let parent = (l > 0).then(|| r.levels[l - 1][nd.parent].grid.n());
                        let kids = r.levels.get(l + 1).is_some_and(|next| next.iter().any(|c| c.parent == i));
                        residency::z4c_box(nd.grid.n(), nf, parent, kids, l == 0 && newrad)
                    })
                    .collect()
            })
            .collect()
    }

    /// A box around `z`; `small` (out of core): its window and time history only placeholders of one value, lent or
    /// brought when used.
    fn gbox(z: GpuZ4c, parent_size: Option<usize>, origin: [f64; 3], parent: usize, small: bool) -> Result<GBox, String> {
        let s = z.gpu.stream.clone();
        let size = z.nf * z.n * z.n * z.n;
        let len = |n: usize| if small { 1 } else { n };
        Ok(GBox {
            old: s.alloc_zeros::<f64>(len(size)).map_err(err)?,
            new: s.alloc_zeros::<f64>(len(size)).map_err(err)?,
            older: match parent_size {
                Some(p) => Some(s.alloc_zeros::<f64>(len(p)).map_err(err)?),
                None => None,
            },
            has_older: false,
            stencil: None,
            origin,
            parent,
            slots: [Slot::on_card(size, Kind::Persistent), Slot::on_card(parent_size.unwrap_or(0), Kind::Persistent), Slot::on_card(size, Kind::Window), Slot::on_card(size, Kind::Window)],
            resident: true,
            z,
        })
    }

    /// Out of core: a box just made hands its buffers to the pool's accounting; its work array goes back to the pool
    /// (lent again for its steps), and the slots made as placeholders are marked off the card.
    fn adopt(&mut self, l: usize, i: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.levels[l][i];
        t.adopt(b.z.r.len());
        t.take_back(&mut b.z.r)?;
        for k in 0..SLOTS {
            if b.slots[k].len == 0 {
                continue;
            }
            let (f, s) = b.field(k);
            t.adopt(f.len());
            if f.len() != s.len {
                s.on_device = false;
                s.forget();
            } else {
                // the state goes back to the pool too: the plan brings it back for a box on the card, and the upload
                // that follows writes it (so the boxes made in a row never hold the card at once)
                t.discard(f, s, false)?;
            }
        }
        t.trim(8 * b.slots[U].len as u64);
        Ok(())
    }

    /// Out of core: bring the slots of box (l, i) onto the card for the accesses listed.
    fn bring(&mut self, l: usize, i: usize, list: &[(usize, Access)]) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.levels[l][i];
        for &(k, a) in list {
            let (f, s) = b.field(k);
            t.bring(f, s, a)?;
        }
        Ok(())
    }

    /// Out of core: after an operation, a box off the card gives its slots back (changed values to the host).
    fn release(&mut self, l: usize, i: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let b = &mut self.levels[l][i];
        let resident = b.resident;
        for k in 0..SLOTS {
            if b.slots[k].len > 0 {
                let (f, s) = b.field(k);
                t.park(f, s, resident)?;
            }
        }
        Ok(())
    }

    /// Out of core: the end of the life of slots `ks` of box (l, i) (a window closes, a time history is dropped).
    fn discard(&mut self, l: usize, i: usize, ks: &[usize]) -> Result<(), String> {
        let b = &mut self.levels[l][i];
        let Some(t) = self.tiers.as_mut() else {
            for &k in ks {
                b.slots[k].forget();
            }
            return Ok(());
        };
        let resident = b.resident;
        for &k in ks {
            if b.slots[k].len > 0 {
                let (f, s) = b.field(k);
                t.discard(f, s, resident)?;
            }
        }
        Ok(())
    }

    /// Out of core: the RK4 work arrays of box (l, i) lent from the pool for its step (`take_back`: returned).
    fn lend_scratch(&mut self, l: usize, i: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let z = &mut self.levels[l][i].z;
        let len = z.nf * z.n * z.n * z.n;
        // as `GpuZ4c::rk4_stage` sizes them: the root (with its band) keeps the faces of the interior for NewRad
        let m = z.n - 2 * BAND;
        let face = if l == 0 && z.radpower.is_some() { z.nf * 6 * m * m } else { 1 };
        t.lend(&mut z.r, len)?;
        t.lend_into(&mut z.y0, len)?;
        t.lend_into(&mut z.acc, len)?;
        t.lend_into(&mut z.face, face)
    }

    fn take_back_scratch(&mut self, l: usize, i: usize) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let z = &mut self.levels[l][i].z;
        t.take_back(&mut z.r)?;
        t.take_back_opt(&mut z.y0);
        t.take_back_opt(&mut z.acc);
        t.take_back_opt(&mut z.face);
        Ok(())
    }

    /// Out of core: the plan for the current layout; boxes that change tier give their buffers back or take new
    /// ones (their values are replaced by the upload that follows).
    fn apply_plan(&mut self, r: &RefinedTree) -> Result<(), String> {
        let Some(t) = self.tiers.as_mut() else { return Ok(()) };
        let bytes = Self::bytes(r, self.levels[0][0].z.nf, self.levels[0][0].z.radpower.is_some());
        let plan = residency::plan(&bytes, 0, t.plan.budget);
        t.replan(plan, tiers::fixed_bytes(&bytes, 0));
        for l in 0..self.levels.len() {
            for i in 0..self.levels[l].len() {
                let resident = t.resident(l, i);
                let b = &mut self.levels[l][i];
                b.resident = resident;
                for k in [U, OLDER] {
                    if b.slots[k].len == 0 {
                        continue;
                    }
                    let (f, s) = b.field(k);
                    t.discard(f, s, resident)?;
                    if resident {
                        t.bring(f, s, Write)?;
                        s.forget();
                    }
                }
            }
        }
        Ok(())
    }

    /// What the tiers did so far (None in-core).
    pub fn tier_stats(&self) -> Option<TierStats> {
        self.tiers.as_ref().map(|t| t.stats)
    }

    /// The out-of-core plan (None in-core).
    pub fn plan(&self) -> Option<&residency::Plan> {
        self.tiers.as_ref().map(|t| &t.plan)
    }

    /// Replace the GPU state by `r`'s: fields, time, time history and layout (boxes created or dropped when
    /// it changed); the band stencils are recomputed.
    pub fn upload_from(&mut self, r: &RefinedTree) -> Result<(), String> {
        // boxes about to be rebuilt may own homes that a copy still uses (pinned copies are asynchronous)
        self.levels[0][0].z.gpu.stream.synchronize().map_err(|e| format!("{e:?}"))?;
        // rebuild the levels ≥ 1 whose layout changed
        for l in 1..r.levels.len() {
            let same = self.levels.get(l).is_some_and(|lv| {
                lv.len() == r.levels[l].len()
                    && lv.iter().zip(&r.levels[l]).all(|(b, n)| {
                        // the time-history buffer is sized as the parent, which a regrid may have resized
                        let parent_len = r.levels[l - 1][n.parent].grid.raw().len();
                        b.z.n == n.grid.n() && b.parent == n.parent && b.slots[OLDER].len == parent_len
                    })
            });
            if !same {
                if let (Some(t), Some(lv)) = (self.tiers.as_mut(), self.levels.get_mut(l)) {
                    // the old boxes' buffers back to the pool's accounting before they are dropped
                    for b in lv.iter_mut() {
                        for k in 0..SLOTS {
                            let (f, s) = b.field(k);
                            t.discard(f, s, false)?;
                        }
                    }
                }
                // the old boxes go before the new ones are made, so that both are never on the card at once
                if l < self.levels.len() {
                    self.levels[l].clear();
                }
                let mut boxes = Vec::new();
                let small = self.tiers.is_some();
                for node in &r.levels[l] {
                    let g = &node.grid;
                    let z = match self.tiers.as_mut() {
                        Some(t) => {
                            // out of core: room for the new state first; the RK4 work arrays are lent for each step
                            t.trim(8 * g.raw().len() as u64);
                            let mut z = self.levels[0][0].z.sibling(g.n(), g.h(), g.raw(), Storage::StateOnly)?;
                            z.storage = Storage::Rk4;
                            z
                        }
                        None => self.levels[0][0].z.sibling(g.n(), g.h(), g.raw(), Storage::Rk4)?,
                    };
                    let p = &r.levels[l - 1][node.parent].grid;
                    boxes.push(Self::gbox(z, Some(p.raw().len()), node.origin, node.parent, small)?);
                }
                if l < self.levels.len() {
                    self.levels[l] = boxes;
                } else {
                    self.levels.push(boxes);
                }
                for i in 0..self.levels[l].len() {
                    self.adopt(l, i)?;
                }
            }
        }
        if let Some(t) = self.tiers.as_mut() {
            for lv in self.levels.iter_mut().skip(r.levels.len()) {
                for b in lv.iter_mut() {
                    for k in 0..SLOTS {
                        let (f, s) = b.field(k);
                        t.discard(f, s, false)?;
                    }
                }
            }
        }
        self.levels.truncate(r.levels.len());
        self.apply_plan(r)?;
        let gpu = Gpu { ctx: self.levels[0][0].z.gpu.ctx.clone(), stream: self.levels[0][0].z.gpu.stream.clone() };
        let mut uploaded = 0;
        for (l, level) in r.levels.iter().enumerate() {
            for (i, node) in level.iter().enumerate() {
                let b = &mut self.levels[l][i];
                assert_eq!((b.z.n, b.z.h), (node.grid.n(), node.grid.h()));
                let nf = b.z.nf;
                let (f, s) = b.field(U);
                uploaded += s.write(&gpu, f, &to_field_major(node.grid.raw(), nf))?;
                b.origin = node.origin;
                b.parent = node.parent;
                b.has_older = false;
                if let Some(o) = r.older(l, i) {
                    let (f, s) = b.field(OLDER);
                    uploaded += s.write(&gpu, f, &to_field_major(o, nf))?;
                    b.has_older = true;
                } else if l > 0 {
                    b.slots[OLDER].forget();
                }
            }
        }
        if let Some(t) = self.tiers.as_mut() {
            t.stats.uploaded += uploaded;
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

    /// Compute box (l, i)'s interpolation stencils in its parent (per axis and index: `sphere::axis_stencil`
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
        let st = band_stencil(&self.levels[l][i].z.gpu.stream, n, h, origin, pn, ph, po, all).map_err(|e| format!("level {l} box {i}: {e}"))?;
        self.levels[l][i].stencil = Some(st);
        Ok(())
    }

    /// Whole-state transfers between processor and GPU so far: (downloads with
    /// [`GpuRefinedTree::download_into`], uploads with [`GpuRefinedTree::upload_from`], the first in `new`).
    pub fn full_transfers(&self) -> (usize, usize) {
        self.transfers.get()
    }

    /// Move the boxes of levels `from`.. toward `target` as `r.follow_to(from, target)` does, equal to it bit
    /// for bit. When boxes only shift (the common case), the data moves on the GPU ([`Self::shift_box`]) and
    /// `r` gets the new layout only (its fields are left stale; download before reading them). When boxes
    /// merge, everything goes through `r`: download, follow, upload. Returns whether anything moved.
    pub fn follow(&mut self, r: &mut RefinedTree, from: usize, target: FollowTarget) -> Result<bool, String> {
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
    fn shift_box(&mut self, sh: &Shift) -> Result<(), String> {
        let (l, i) = (sh.level, sh.index);
        self.set_stencil(l, i, true)?;
        let pi = self.levels[l][i].parent;
        self.bring(l, i, &[(U, ReadWrite)])?;
        self.bring(l - 1, pi, &[(U, Read)])?;
        if let Some(t) = self.tiers.as_mut() {
            let z = &mut self.levels[l][i].z;
            let len = z.nf * z.n * z.n * z.n;
            t.lend(&mut z.r, len)?;
        }
        {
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
        }
        if let Some(t) = self.tiers.as_mut() {
            t.take_back(&mut self.levels[l][i].z.r)?;
        }
        self.release(l - 1, pi)?;
        self.release(l, i)?;
        let kids: Vec<usize> = match self.levels.get(l + 1) {
            Some(next) => (0..next.len()).filter(|&c| next[c].parent == i).collect(),
            None => Vec::new(),
        };
        for c in kids {
            self.levels[l + 1][c].has_older = false;
            self.discard(l + 1, c, &[OLDER])?;
            self.set_stencil(l + 1, c, false)?;
        }
        Ok(())
    }

    /// Slot k's values of box (l, i), field-major, from the card or the host tier.
    fn read_slot(&self, l: usize, i: usize, k: usize) -> Result<Vec<f64>, String> {
        let b = &self.levels[l][i];
        let f = match k {
            U => &b.z.u,
            OLDER => b.older.as_ref().unwrap(),
            OLD => &b.old,
            _ => &b.new,
        };
        b.slots[k].read(&b.z.gpu, f)
    }

    /// Copy the GPU state into `r` (fields, time, time history); `r` must have the same layout.
    pub fn download_into(&self, r: &mut RefinedTree) -> Result<(), String> {
        let (d, u) = self.transfers.get();
        self.transfers.set((d + 1, u));
        for (l, level) in self.levels.iter().enumerate() {
            for (i, b) in level.iter().enumerate() {
                if b.slots[U].on_device {
                    b.z.download_state(r.levels[l][i].grid.raw_mut())?;
                } else {
                    r.levels[l][i].grid.raw_mut().copy_from_slice(&to_point_major(&self.read_slot(l, i, U)?, b.z.nf));
                }
                let v = if b.has_older { Some(to_point_major(&self.read_slot(l, i, OLDER)?, self.levels[l - 1][b.parent].z.nf)) } else { None };
                r.set_older(l, i, v);
            }
        }
        r.t = self.t;
        Ok(())
    }

    fn len(b: &GBox) -> usize {
        b.z.nf * b.z.n * b.z.n * b.z.n
    }

    /// `Refined::fill_band` of box (l, i) from its parent's old/new (and older) states at fraction s.
    fn fill(&mut self, l: usize, i: usize, s: f64) -> Result<(), String> {
        let (lo, hi) = self.levels.split_at_mut(l);
        let c = &mut hi[0][i];
        let p = &lo[l - 1][c.parent];
        let older = (c.older.as_ref().unwrap(), c.has_older);
        fill_band(&self.f_fill, &mut c.z, &p.old, &p.new, older, p.z.n, c.stencil.as_ref().unwrap(), s)
    }

    /// `RefinedTree::rk4_box`: one RK4 step of box (l, i), its band refilled at every stage when l > 0.
    /// The stages are fused (`GpuZ4c::rk4_stage`): the root with its outer boundary band, finer boxes on
    /// the interior only, their band then filled.
    #[allow(clippy::too_many_arguments)]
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
        fill(self, 1.0)
    }

    /// `RefinedTree::advance`: box (l, i) and its subtree by dt. Out of core, each part brings what it uses
    /// onto the card and gives it back after: the box's step (its state, time history and, with children, its
    /// states before and after the step; its parent's states for the band), then per child its two steps and the
    /// restriction into the box.
    #[allow(clippy::too_many_arguments)]
    fn advance(&mut self, l: usize, i: usize, dt: f64, params: &Z4cParams, eps_ko: f64, s0: f64, ds: f64) -> Result<(), String> {
        let s = self.levels[l][i].z.gpu.stream.clone();
        let kids: Vec<usize> = match self.levels.get(l + 1) {
            Some(next) => (0..next.len()).filter(|&c| next[c].parent == i).collect(),
            None => Vec::new(),
        };
        let has_kids = !kids.is_empty();
        // in-core every box keeps its state before the step; out of core only boxes with children (no one else reads it)
        let keep_old = self.tiers.is_none() || has_kids;
        let mut own = vec![(U, ReadWrite)];
        if self.levels[l][i].has_older {
            own.push((OLDER, Read));
        }
        if has_kids {
            own.extend([(OLD, Write), (NEW, Write)]);
        }
        self.bring(l, i, &own)?;
        let pi = self.levels[l][i].parent;
        if l > 0 {
            self.bring(l - 1, pi, &[(OLD, Read), (NEW, Read)])?;
        }
        self.lend_scratch(l, i)?;
        if keep_old {
            let b = &mut self.levels[l][i];
            s.memcpy_dtod(&b.z.u, &mut b.old).map_err(err)?;
        }
        self.rk4_box(l, i, dt, params, eps_ko, s0, ds).map_err(|e| format!("rk4 of box ({l}, {i}): {e}"))?;
        if has_kids {
            let b = &mut self.levels[l][i];
            s.memcpy_dtod(&b.z.u, &mut b.new).map_err(err)?;
        }
        self.take_back_scratch(l, i)?;
        if l > 0 {
            self.release(l - 1, pi)?;
        }
        self.release(l, i)?;
        if !has_kids {
            return Ok(());
        }
        for c in kids {
            for half in 0..2 {
                self.advance(l + 1, c, 0.5 * dt, params, eps_ko, 0.5 * half as f64, 0.5)?;
            }
            self.bring(l, i, &[(OLD, Read), (U, ReadWrite)])?;
            self.bring(l + 1, c, &[(OLDER, Write), (U, Read)])?;
            let (lo, hi) = self.levels.split_at_mut(l + 1);
            let (p, ch) = (&lo[l][i], &mut hi[0][c]);
            s.memcpy_dtod(&p.old, ch.older.as_mut().unwrap()).map_err(|e| format!("older of box ({}, {c}): {e:?}", l + 1))?;
            ch.has_older = true;
            self.restrict(l, i, c).map_err(|e| format!("restrict ({}, {c}) into ({l}, {i}): {e}", l + 1))?;
            self.release(l + 1, c)?;
            self.release(l, i)?;
        }
        // the window closes: the states before and after the step are not read again
        if self.tiers.is_some() {
            self.discard(l, i, &[OLD, NEW])?;
        }
        Ok(())
    }

    /// `Refined::restrict` of box (l + 1, c) into its parent (l, i).
    fn restrict(&mut self, l: usize, i: usize, c: usize) -> Result<(), String> {
        let (lo_l, hi_l) = self.levels.split_at_mut(l + 1);
        let (p, ch) = (&mut lo_l[l][i], &hi_l[0][c]);
        restrict_into(&self.f_restrict, &mut p.z, p.origin, &ch.z, ch.origin)
    }

    /// One step of the coarsest level by dt, as `RefinedTree::step`.
    pub fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        self.advance(0, 0, dt, params, eps_ko, 0.0, 0.0)?;
        self.t += dt;
        Ok(())
    }
}

/// Box (n points, spacing h, centre `origin`)'s interpolation stencils in its parent (pn points, spacing ph,
/// centre `porigin`), uploaded: per axis and index the base and weights of `sphere::axis_stencil` at the point's
/// offset from the parent's centre, as `Refined::fill_band` and `RefinedTree::shift_box` compute them. Every band
/// point must have one; with `all`, every point.
#[allow(clippy::too_many_arguments)]
pub(crate) fn band_stencil(s: &std::sync::Arc<device::CudaStream>, n: usize, h: f64, origin: [f64; 3], pn: usize, ph: f64, porigin: [f64; 3], all: bool) -> Result<(CudaSlice<i32>, CudaSlice<f64>), String> {
    let off: [f64; 3] = std::array::from_fn(|a| origin[a] - porigin[a]);
    let coord = |k: usize| (k as f64 - (n - 1) as f64 / 2.0) * h;
    let mut base = vec![0i32; 3 * n];
    let mut wt = vec![0.0f64; 3 * n * 4];
    for a in 0..3 {
        for k in 0..n {
            let x = coord(k) + off[a];
            if let Some((bs, w)) = axis_stencil(x, pn, ph) {
                base[a * n + k] = bs as i32;
                wt[(a * n + k) * 4..(a * n + k) * 4 + 4].copy_from_slice(&w);
            } else if all || k < BAND || k >= n - BAND {
                return Err("point outside its parent".into());
            }
        }
    }
    Ok((s.clone_htod(&base).map_err(err)?, s.clone_htod(&wt).map_err(err)?))
}

/// `Refined::fill_band` (kernel `rf_fill_band`): the band of `child` from its parent's states before and after
/// its step (`old`, `new`; `older`: the step before, and whether there is one), np points per side, at parent-step
/// fraction s, with the child's stencils.
#[allow(clippy::too_many_arguments)]
pub(crate) fn fill_band(f: &CudaFunction, child: &mut GpuZ4c, old: &CudaSlice<f64>, new: &CudaSlice<f64>, older: (&CudaSlice<f64>, bool), np: usize, stencil: &(CudaSlice<i32>, CudaSlice<f64>), s: f64) -> Result<(), String> {
    let (older, has) = older;
    let (w_older, w_old, w_new) = if has { (0.5 * s * (s - 1.0), 1.0 - s * s, 0.5 * s * (s + 1.0)) } else { (0.0, 1.0 - s, s) };
    let (nc, nf, band, np, has_i) = (child.n as i32, child.nf as i32, BAND as i32, np as i32, has as i32);
    let (base, wt) = stencil;
    let mut k = child.gpu.stream.launch_builder(f);
    k.arg(&mut child.u).arg(&nc).arg(&nf).arg(&band).arg(old).arg(new).arg(older).arg(&has_i).arg(&np);
    k.arg(&w_older).arg(&w_old).arg(&w_new).arg(base).arg(wt);
    unsafe { k.launch(blocks(child.nf * child.n * child.n * child.n)) }.map(|_| ()).map_err(err)
}

/// `Refined::restrict` (kernel `rf_restrict`): the child's values at the parent's points inside the child's
/// interior copied into the parent (centres `porigin`, `corigin`).
pub(crate) fn restrict_into(f: &CudaFunction, p: &mut GpuZ4c, porigin: [f64; 3], ch: &GpuZ4c, corigin: [f64; 3]) -> Result<(), String> {
    let (np, nc) = (p.n, ch.n);
    let off: [i32; 3] = std::array::from_fn(|a| {
        let d = corigin[a] - porigin[a];
        (((np - 1) / 2) as i64 + (d / p.h).round() as i64 - ((nc - 1) / 4) as i64) as i32
    });
    let lo = RESTRICT_MARGIN + (RESTRICT_MARGIN % 2);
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

impl Drop for GpuRefinedTree {
    /// Out of core: copies into the boxes' homes in pinned memory may still be in flight; they finish before the homes
    /// are freed.
    fn drop(&mut self) {
        if self.tiers.is_some() {
            let _ = self.levels[0][0].z.gpu.stream.synchronize();
        }
    }
}

impl RefinedStepper for GpuRefinedTree {
    fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        GpuRefinedTree::step(self, dt, params, eps_ko)
    }
    fn download_into(&mut self, r: &mut RefinedTree) -> Result<(), String> {
        GpuRefinedTree::download_into(self, r)
    }
    fn download_level(&mut self, l: usize, r: &mut RefinedTree) -> Result<(), String> {
        for (i, b) in self.levels[l].iter().enumerate() {
            if b.slots[U].on_device {
                b.z.download_state(r.levels[l][i].grid.raw_mut())?;
            } else {
                r.levels[l][i].grid.raw_mut().copy_from_slice(&to_point_major(&self.read_slot(l, i, U)?, b.z.nf));
            }
        }
        Ok(())
    }
    fn download_shift(&mut self, r: &mut RefinedTree) -> Result<(), String> {
        use numerical_relativity::z4c::Z_BETA;
        for (l, level) in self.levels.iter().enumerate() {
            for (i, b) in level.iter().enumerate() {
                let z = &b.z;
                let npts = z.n * z.n * z.n;
                let v = b.slots[U].read_range(&z.gpu, &z.u, Z_BETA * npts..(Z_BETA + 3) * npts)?;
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
    fn upload_from(&mut self, r: &RefinedTree) -> Result<(), String> {
        GpuRefinedTree::upload_from(self, r)
    }
    fn follow(&mut self, r: &mut RefinedTree, from: usize, target: FollowTarget) -> Result<bool, String> {
        GpuRefinedTree::follow(self, r, from, target)
    }
    fn memory_report(&self) -> Option<String> {
        self.tiers.as_ref().map(|t| tier_report(&t.plan, &t.stats))
    }
}

/// The plan and what the tiers did, for the run's log.
pub(crate) fn tier_report(plan: &residency::Plan, st: &TierStats) -> String {
    format!(
        "{}; streamed {:.2} GB onto the card and {:.2} GB back, {:.2} GB written to host memory in all; the pool's peak {:.2} GB of {:.2} GB",
        plan.describe(),
        st.to_device as f64 / 1e9,
        st.to_host as f64 / 1e9,
        st.host_writes() as f64 / 1e9,
        st.peak as f64 / 1e9,
        st.limit as f64 / 1e9
    )
}

/// The GPU stepper of the run-file runner (`[evolution] device = "gpu"` for punctures and flat runs, with
/// one box per level or chains of boxes), out of core when `mem` asks for it. Pass it as `RunOptions::refined_gpu`.
pub fn tree_stepper(r: &RefinedTree, mem: &GpuMemory) -> Result<Box<dyn RefinedStepper>, String> {
    Ok(Box::new(GpuRefinedTree::with_memory(r, *mem)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gpu_available;
    use numerical_relativity::z4c_grid::{Z4cBoundary, Z4cGrid};
    use numerical_relativity::residency::GpuMemory;

    fn pulse(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
        let r2a = (x[0] + 4.8) * (x[0] + 4.8) + x[1] * x[1] + x[2] * x[2];
        let r2b = (x[0] - 4.8) * (x[0] - 4.8) + x[1] * x[1] + 0.5 * x[2] * x[2];
        let a = 1.0 + 0.05 * (-r2a).exp() + 0.03 * (-r2b).exp();
        ([1.0 + 0.01 * (-r2a).exp(), 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], a, [0.02 * (-r2b).exp(), 0.0, 0.0])
    }

    /// GR4: two chains of boxes (one per "puncture") with an asymmetric pulse; the points approach, the
    /// boxes follow and merge (level 1 first, then level 2) through the processor objects, with steps in
    /// between. Every box equals the processor tree's bit for bit throughout.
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
    /// transfer, and every box and time history equals the processor tree's bit for bit after every step.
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
    /// and every box and time history equals the processor tree's bit for bit after every step.
    #[test]
    fn gpu_adaptive_regrid_matches_cpu() {
        use numerical_relativity::refinement_tree::{Criterion, RegridSettings};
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
        let s = RegridSettings { from: 1, criterion: Criterion::LapseGradient, threshold: 0.004, buffer: 1, ..Default::default() };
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
    /// those, and every value equals the processor tree's bit for bit throughout.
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
    /// Budgets for GR18 from the first layout: the least (every box in host memory, streamed through the card for
    /// each use) and one halfway to the need with every box on the card (the coarse boxes on the host, the finest on
    /// the card). After the merges the layouts are larger than either budget, and every box streams.
    fn test_budgets(t: &RefinedTree) -> (u64, u64) {
        let bytes = GpuRefinedTree::bytes(t, t.levels[0][0].grid.raw().len() / t.levels[0][0].grid.n().pow(3), true);
        let least = residency::least_budget(&bytes, 0);
        let full = residency::plan(&bytes, 0, u64::MAX).device_bytes;
        (least, least + (full - least) / 2)
    }

    /// GR18: out-of-core vacuum tree (roadmap 0.10): GR6's two chains (boxes following on the device, two merges
    /// through the processor) evolved in-core and out of core with two forced budgets, the least (every box in host
    /// memory, streamed through the card for each use) and one halfway (the finest boxes on the card, the coarse ones
    /// on the host); every box and time history of all three equals the processor tree's bit for bit after every step,
    /// the pool stays within its limit, and a resume from the downloaded state (as from a checkpoint) continues equal.
    #[test]
    fn gpu_out_of_core_tree_matches_in_core_and_cpu() {
        if !gpu_available() {
            println!("GR18 skipped: no GPU device");
            return;
        }
        let params = Z4cParams::default();
        let mut cpu = two_chains();
        let (least, half) = test_budgets(&cpu);
        let mem = |b: u64| GpuMemory { out_of_core: true, budget: Some(b) };
        let mut mirrors = [two_chains(), two_chains(), two_chains()];
        let mut gpus = [GpuRefinedTree::new(&mirrors[0]).unwrap(), GpuRefinedTree::with_memory(&mirrors[1], mem(least)).unwrap(), GpuRefinedTree::with_memory(&mirrors[2], mem(half)).unwrap()];
        assert!(gpus[0].plan().is_none());
        let on_card = |g: &GpuRefinedTree| g.plan().unwrap().resident.iter().flatten().filter(|&&r| r).count();
        assert_eq!(on_card(&gpus[1]), 0, "least budget: every box in host memory");
        let boxes = |t: &RefinedTree| t.levels.iter().map(|l| l.len()).sum::<usize>();
        assert!(on_card(&gpus[2]) > 0 && on_card(&gpus[2]) < boxes(&cpu), "halfway: some boxes on the card: {:?}", gpus[2].plan().unwrap().resident);
        println!("GR18 plans: least {:.2} MB: {}; halfway {:.2} MB: {}", least as f64 / 1e6, gpus[1].plan().unwrap().describe(), half as f64 / 1e6, gpus[2].plan().unwrap().describe());
        let mut x = 4.8;
        let (mut merges, mut total) = (0, 0);
        let mut before_merge = Vec::new();
        for step in 0..48 {
            cpu.step(0.2, &params, 0.1);
            for g in gpus.iter_mut() {
                g.step(0.2, &params, 0.1).unwrap();
            }
            x -= 0.1;
            let pts = [[-x, 0.0, 0.0], [x, 0.0, 0.0]];
            let target = FollowTarget::Punctures(&pts);
            if cpu.needs_follow_to(1, target) {
                let before = boxes(&cpu);
                if cpu.plan_follow(1, target).is_none() && merges == 0 {
                    before_merge = gpus[1..].iter().map(|g| g.tier_stats().unwrap()).collect();
                }
                cpu.follow(1, &pts).unwrap();
                for (g, m) in gpus.iter_mut().zip(mirrors.iter_mut()) {
                    g.follow(m, 1, target).unwrap();
                }
                merges += before - boxes(&cpu);
            }
            if step == 30 {
                // stop and resume: a new GPU tree from the downloaded state, as a run resumed from its checkpoint
                for (k, (g, m)) in gpus.iter_mut().zip(mirrors.iter_mut()).enumerate().skip(1) {
                    g.download_into(m).unwrap();
                    *g = GpuRefinedTree::with_memory(m, mem(if k == 1 { least } else { half })).unwrap();
                }
            }
            for (k, (g, m)) in gpus.iter().zip(mirrors.iter_mut()).enumerate() {
                g.download_into(m).unwrap();
                let (diff, n) = differing(&cpu, m);
                assert_eq!(diff, 0, "step {step}, GPU tree {k}: {diff} of {n} values differ");
                total += n;
            }
        }
        assert_eq!(merges, 2, "both levels merged");
        for (k, st) in before_merge.iter().enumerate() {
            // up to the first merge the layout is the one the budgets were made for: the pool kept to its limit
            println!("GR18 {} budget, before the first merge: {st:?}", ["least", "halfway"][k]);
            assert_eq!(st.over, 0, "the pool stayed within its limit");
            assert!(st.peak <= st.limit, "peak {} above the limit {}", st.peak, st.limit);
            assert!(st.to_device > 0 && st.to_host > 0, "boxes were streamed");
        }
        for (k, g) in gpus.iter().enumerate().skip(1) {
            println!("GR18 {} budget, at the end (merged boxes stream past the budget): {}", ["least", "halfway"][k - 1], g.memory_report().unwrap());
        }
        println!("GR18 out-of-core tree (least and halfway budgets), in-core and processor: 0 of {total} values differ over 48 steps with 2 merges and a resume");
    }
}
