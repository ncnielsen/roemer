//! The kernels of a star in one block: each function of [`On`] computes in a block what the function of the same purpose of
//! [`crate::fluid_tree::GpuFluidTree`] computes in its box.

use super::super::layout::BoxAt;
use super::super::route::Major;
use super::super::stage;
use super::super::tree::{place, spoil};
use super::super::{err, Card, LeftOut};
use super::{row_values, At, Block, Fluxes, Kernels, Problem, Work, FIELD, FLAGS, FLUID, READ, DEPTHS, FLOWING, RADIATION, RECOVERIES, SPECIES, STATES, WRITE};
use crate::device::PushKernelArg;
use crate::refine_tree::band_weights;
use crate::{blocks, BAND};
use roemer_core::hydro::mhd::OuterPotential;
use roemer_core::spacetime::z4c::Z4C_FIELDS;

/// `fc_ghosts`' modes: minmod slopes, MC slopes, the parent's value.
const MINMOD: i32 = 0;
pub(super) const MC: i32 = 1;
const PARENT: i32 = 2;

/// One stage of a step: which one, the sum it takes (a, b, c) of out = a*start + b*(the state it reads) + c*rate, the weight of
/// its fluxes in the registers, and dt/h.
#[derive(Clone, Copy)]
pub(super) struct Stage {
    pub k: usize,
    pub sum: (f64, f64, f64),
    pub weight: f64,
    pub lambda: f64,
}

/// A block's box and card.
pub(super) struct On<'a> {
    pub card: &'a Card,
    pub f: &'a Kernels,
    pub p: &'a Problem,
    pub bx: &'a BoxAt,
    pub refined: bool,
    /// Points per side of its box's parent.
    pub parent: usize,
    pub w: &'a mut Work,
}

/// The numbers of a brick as the next arguments of the launch.
macro_rules! brick {
    ($launch:ident, $at:expr) => {
        $at.iter().for_each(|v| {
            $launch.arg(v);
        })
    };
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

impl On<'_> {
    /// Cells per side of the box.
    fn nc(&self) -> i32 {
        self.bx.n as i32 - 1
    }

    /// The metric of the cells from state `k`, as `CellFluid::metric_from`.
    pub fn metric(&mut self, b: &mut Block, k: usize) -> Result<(), String> {
        let (n, nc, h, s) = (self.bx.n as i32, self.nc(), self.bx.h, &self.card.gpu.stream);
        spoil(self.card, &mut self.w.vert.as_view_mut());
        spoil(self.card, &mut b.met.as_view_mut());
        let mut l = s.launch_builder(&self.f.vertex);
        l.arg(&b.z[k]).arg(&mut self.w.vert).arg(&n);
        brick!(l, b.at_points);
        l.arg(&h);
        unsafe { l.launch(blocks(b.points())) }.map_err(err)?;
        let mut l = s.launch_builder(&self.f.metric);
        l.arg(&self.w.vert).arg(&mut b.met).arg(&nc);
        brick!(l, b.at_cells);
        unsafe { l.launch(blocks(b.cells.points())) }.map_err(err)?;
        if let Some(f) = &self.f.fourth {
            let mut l = s.launch_builder(&f.metric);
            l.arg(&self.w.vert).arg(&mut b.met).arg(&nc);
            brick!(l, b.at_cells);
            unsafe { l.launch(blocks(b.cells.points())) }.map_err(err)?;
        }
        let Some(f) = &self.f.points else { return Ok(()) };
        spoil(self.card, &mut b.vm.as_view_mut());
        let points = b.points();
        let mut l = s.launch_builder(f);
        l.arg(&self.w.vert).arg(&mut b.vm).arg(&n);
        brick!(l, b.at_points);
        unsafe { l.launch(blocks(points)) }.map(|_| ()).map_err(err)
    }

    /// With a magnetic field: the field at the faces and in the cells from state `k`, as `CellFluid::refresh_fields`.
    pub fn fields(&mut self, b: &Block, k: usize) -> Result<(), String> {
        let (Some(f), Some(w)) = (&self.f.field, &mut self.w.field) else { return Ok(()) };
        let (nc, h, s) = (self.bx.n as i32 - 1, self.bx.h, &self.card.gpu.stream);
        spoil(self.card, &mut w.bt.as_view_mut());
        spoil(self.card, &mut w.bc.as_view_mut());
        let mut l = s.launch_builder(&f.face_fields);
        l.arg(&b.mag[k]).arg(&mut w.bt).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&h);
        unsafe { l.launch(blocks(b.points())) }.map_err(err)?;
        let mut l = s.launch_builder(&f.cell_fields);
        l.arg(&w.bt).arg(&b.met).arg(&mut w.bc).arg(&nc);
        brick!(l, b.at_cells);
        unsafe { l.launch(blocks(b.cells.points())) }.map(|_| ()).map_err(err)
    }

    /// Before a stage or a step's last recovery: the metric, unless the spacetime is fixed or filling the ghost cells needed it
    /// already.
    fn current_metric(&mut self, b: &mut Block, k: usize) -> Result<(), String> {
        if self.p.fixed || (self.refined && self.p.prolongation == MC) {
            return Ok(());
        }
        self.metric(b, k)
    }

    /// Where recovery launch `k` of a step reports for box `bx`.
    fn flags(bx: usize, k: usize) -> std::ops::Range<usize> {
        let first = FLAGS * (bx * RECOVERIES + k);
        first..first + FLAGS
    }

    /// A stage: the rates of `GpuFluidTree::rates`, and the sums of its `rk3_box`.
    pub fn stage(&mut self, b: &mut Block, stage: Stage) -> Result<(), String> {
        let Stage { k, sum: c, weight, lambda } = stage;
        self.current_metric(b, READ[k])?;
        self.fields(b, READ[k])?;
        let (nc, h, o, p, f, card) = (self.nc(), self.bx.h, self.bx.origin, self.p, self.f, self.card);
        let (s, w) = (&card.gpu.stream, &mut *self.w);
        let (ncells, ghost, tab) = (b.cells.points(), p.ghost as i32, p.tab());
        for v in [&mut b.z[WRITE[k]], &mut b.u[WRITE[k]], &mut b.dye[WRITE[k]], &mut w.faces, &mut w.k, &mut w.faces_ye, &mut w.k_ye, &mut w.cs, &mut w.stress] {
            // what a launch leaves out is NaN in emulation
            spoil(card, &mut v.as_view_mut());
        }
        let mut flags = w.flags.slice_mut(Self::flags(b.spot.bx, k));
        let field = f.field.as_ref().zip(w.field.as_mut());
        if let Some((f, m)) = field {
            for v in [&mut b.mag[WRITE[k]], &mut m.fd, &mut m.g, &mut m.k] {
                spoil(card, &mut v.as_view_mut());
            }
            let mut l = s.launch_builder(&f.to_prim);
            l.arg(&b.u[READ[k]]).arg(&mut b.q).arg(&b.met).arg(&m.bc).arg(&nc);
            brick!(l, b.at_cells);
            l.arg(&h).arg(&o[0]).arg(&o[1]).arg(&o[2]).arg(&w.fp).arg(&mut flags);
            l.arg(&b.dye[READ[k]]).arg(&mut b.ye).arg(&mut b.lt).arg(&tab).arg(&m.lim).arg(&b.cov);
            unsafe { l.launch(blocks(ncells)) }.map_err(err)?;
            let mut l = s.launch_builder(&f.faces);
            l.arg(&b.u[READ[k]]).arg(&b.q).arg(&b.met).arg(&m.bc).arg(&m.bt).arg(&mut w.faces).arg(&mut m.fd).arg(&nc);
            brick!(l, b.at_cells);
            l.arg(&p.gamma).arg(&ghost).arg(&p.scheme.0).arg(&p.scheme.2).arg(&lambda);
            l.arg(&b.ye).arg(&b.lt).arg(&mut w.faces_ye).arg(&tab);
            if self.f.fourth.is_some() {
                l.arg(&b.vm);
            }
            unsafe { l.launch(blocks(3 * ncells)) }.map_err(err)?;
        } else {
            let mut l = s.launch_builder(&f.to_prim);
            l.arg(&b.u[READ[k]]).arg(&mut b.q).arg(&b.met).arg(&nc);
            brick!(l, b.at_cells);
            l.arg(&h).arg(&o[0]).arg(&o[1]).arg(&o[2]).arg(&w.fp).arg(&mut flags).arg(&b.cov);
            l.arg(&b.dye[READ[k]]).arg(&mut b.ye).arg(&mut b.lt).arg(&tab);
            unsafe { l.launch(blocks(ncells)) }.map_err(err)?;
            let mut l = s.launch_builder(&f.faces);
            l.arg(&b.u[READ[k]]).arg(&b.q).arg(&b.met).arg(&mut w.faces).arg(&nc);
            brick!(l, b.at_cells);
            l.arg(&p.gamma).arg(&ghost).arg(&p.scheme.0).arg(&p.scheme.1).arg(&p.scheme.2).arg(&lambda).arg(&mut flags);
            l.arg(&b.ye).arg(&b.lt).arg(&mut w.faces_ye).arg(&tab);
            if self.f.fourth.is_some() {
                l.arg(&b.vm);
            }
            unsafe { l.launch(blocks(3 * ncells)) }.map_err(err)?;
        }
        if let Some(outer) = &b.outer {
            let (all, faces) = (w.outer.len() / STATES, w.faces.slice(0..3 * FLUID * ncells));
            let to = &mut w.outer.slice_mut(all * k..all * (k + 1));
            outer.launch(&card.gpu, &card.pack, to, &faces, Major::Point.strides(faces.len(), FLUID), 1)?;
        }
        for Fluxes(registers) in [&mut b.own_flux, &mut b.up_flux].into_iter().flatten() {
            for (register, faces, nv) in registers.iter_mut().zip([&w.faces, &w.faces_ye]).zip([FLUID, 1]).map(|((r, f), nv)| (r, f, nv)).take(1 + p.table as usize) {
                let len = (3 * nv * ncells) as i64;
                let mut l = s.launch_builder(&f.acc);
                l.arg(register).arg(faces).arg(&weight).arg(&len);
                unsafe { l.launch(blocks(len as usize)) }.map_err(err)?;
            }
        }
        let mut l = s.launch_builder(f.field.as_ref().map_or(&f.rhs, |f| &f.rhs));
        l.arg(&b.u[READ[k]]).arg(&b.q).arg(&b.met);
        if let Some(m) = &w.field {
            l.arg(&m.bc);
        }
        l.arg(&w.faces).arg(&mut w.k).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&h).arg(&p.gamma).arg(&ghost).arg(&b.ye).arg(&b.lt).arg(&w.faces_ye).arg(&mut w.k_ye).arg(&tab);
        unsafe { l.launch(blocks(ncells)) }.map_err(err)?;
        self.field_rates(b, READ[k])?;
        let (s, w) = (&card.gpu.stream, &mut *self.w);
        if !p.fixed {
            let mut l = s.launch_builder(f.field.as_ref().map_or(&f.stress_cells, |f| &f.stress_cells));
            l.arg(&b.q).arg(&b.met);
            if let Some(m) = &w.field {
                l.arg(&m.bc);
            }
            l.arg(&mut w.cs).arg(&nc);
            brick!(l, b.at_cells);
            l.arg(&p.gamma).arg(&b.ye).arg(&b.lt).arg(&tab);
            unsafe { l.launch(blocks(ncells)) }.map_err(err)?;
        }
        if !p.fixed {
            self.radiation_stress(b)?;
            self.spacetime(b, k, c)?;
        }
        for (states, rate, nv) in [(&mut b.u, &self.w.k, FLUID), (&mut b.dye, &self.w.k_ye, 1)].into_iter().take(1 + p.table as usize) {
            let (start, x, out) = of_stage(states, k);
            let len = (nv * ncells) as i64;
            let mut l = s.launch_builder(&f.lin);
            l.arg(out).arg(start).arg(&c.0).arg(x).arg(&c.1).arg(rate).arg(&c.2).arg(&len);
            unsafe { l.launch(blocks(nv * ncells)) }.map_err(err)?;
        }
        let Some(m) = &self.w.field else { return Ok(()) };
        let len = b.mag[0].len() as i64;
        let (start, x, out) = of_stage(&mut b.mag, k);
        let mut l = s.launch_builder(&f.lin);
        l.arg(out).arg(start).arg(&c.0).arg(x).arg(&c.1).arg(&m.k).arg(&c.2).arg(&len);
        unsafe { l.launch(blocks(len as usize)) }.map_err(err)?;
        self.extrapolate(b, WRITE[k])
    }

    /// With a magnetic field: the rates of A (the electric fields at the edges and the gradient of the gauge's scalar) and of Φ̃, on
    /// state `k`, after its faces.
    fn field_rates(&mut self, b: &Block, k: usize) -> Result<(), String> {
        let (Some(f), Some(w), Some(params)) = (&self.f.field, &mut self.w.field, &self.p.field) else { return Ok(()) };
        let (nc, h, ghost, s, points) = (self.bx.n as i32 - 1, self.bx.h, self.p.ghost as i32, &self.card.gpu.stream, b.points());
        let mut l = s.launch_builder(&f.gauge);
        l.arg(&b.mag[k]).arg(&b.vm).arg(&mut w.g).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&ghost);
        unsafe { l.launch(blocks(points)) }.map_err(err)?;
        let mut l = s.launch_builder(&f.emf);
        l.arg(&w.fd).arg(&w.bt).arg(&b.vm).arg(&w.g).arg(&mut w.k).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&h).arg(&ghost).arg(&self.p.scheme.0);
        unsafe { l.launch(blocks(3 * points)) }.map_err(err)?;
        let mut l = s.launch_builder(&f.phi);
        l.arg(&b.mag[k]).arg(&b.vm).arg(&mut w.k).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&h).arg(&ghost).arg(&params.xi);
        unsafe { l.launch(blocks(points)) }.map(|_| ()).map_err(err)
    }

    /// The magnetic field in the outer layers of level 0, as `fluid_tree::extrapolate_mag`, in the block's own entries.
    fn extrapolate(&self, b: &mut Block, k: usize) -> Result<(), String> {
        let Some(f) = self.f.field.as_ref().filter(|_| !self.refined) else { return Ok(()) };
        let Some(outer) = self.p.field.map(|m| m.outer).filter(|&o| o != OuterPotential::Fixed) else { return Ok(()) };
        let gradient = (outer == OuterPotential::Gradient) as i32;
        let (nc, ghost, size) = (self.nc(), self.p.ghost as i32, b.spot.stored.size());
        for (m, side, axis) in (1..=ghost).flat_map(|m| (0..2i32).flat_map(move |side| (0..3i32).map(move |axis| (m, side, axis)))) {
            let across = b.points() / size[axis as usize];
            let mut l = self.card.gpu.stream.launch_builder(&f.extrapolate);
            l.arg(&mut b.mag[k]).arg(&nc);
            brick!(l, b.at_cells);
            l.arg(&ghost).arg(&m).arg(&side).arg(&axis).arg(&gradient);
            unsafe { l.launch(blocks(FIELD * across)) }.map_err(err)?;
        }
        Ok(())
    }

    /// The block's inactive entries of the magnetic field in state `k` from the parent at the fraction `at` of its step, as
    /// `FluidTree::fill_ghosts`.
    pub fn field_ghosts(&self, b: &mut Block, k: usize, at: f64, left_out: LeftOut) -> Result<(), String> {
        let (Some(f), Some(g)) = (&self.f.field, &b.field_ghosts) else { return Ok(()) };
        let (old, new) = if left_out == LeftOut::FieldPatches { (&g.new, &g.old) } else { (&g.old, &g.new) };
        let (nc, w_old, w_new, ghost, off, pnc) = (self.nc(), 1.0 - at, at, self.p.ghost as i32, g.off.map(|v| v as i32), self.parent as i32 - 1);
        let mut l = self.card.gpu.stream.launch_builder(&f.ghosts);
        l.arg(&mut b.mag[k]).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(old).arg(new);
        let patch = place(&g.patch);
        brick!(l, patch);
        l.arg(&pnc).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost);
        unsafe { l.launch(blocks(FIELD * b.spot.stored.points())) }.map(|_| ()).map_err(err)
    }

    /// The spacetime's part of stage k, at the points of the block that the box does not take from its parent.
    fn spacetime(&mut self, b: &mut Block, k: usize, c: (f64, f64, f64)) -> Result<(), String> {
        let (nc, h, p, f, s) = (self.nc(), self.bx.h, self.p, self.f, &self.card.gpu.stream);
        let points = b.points();
        let mut l = s.launch_builder(&f.stress_points);
        l.arg(&self.w.cs).arg(&mut self.w.stress).arg(&nc);
        brick!(l, b.at_cells);
        unsafe { l.launch(blocks(points)) }.map_err(err)?;
        if let Some(f) = &f.fourth {
            let o = self.bx.origin;
            let mut l = s.launch_builder(&f.stress);
            l.arg(&self.w.cs).arg(&mut self.w.stress).arg(&b.q).arg(&nc);
            brick!(l, b.at_cells);
            l.arg(&h).arg(&o[0]).arg(&o[1]).arg(&o[2]).arg(&self.w.fp);
            unsafe { l.launch(blocks(points)) }.map_err(err)?;
        }
        let (start, x, out) = of_stage(&mut b.z, k);
        let (n, band, nf, newrad) = (self.bx.n as i32, BAND as i32, Z4C_FIELDS as i32, (p.newrad && !self.refined) as i32);
        stage::reads_what_is_stored(&b.spot.stored, &b.region, self.bx.n, newrad != 0)?;
        let stage::Equations { params, eps_ko } = &p.equations;
        let numbers = crate::kernel_numbers(params);
        let stage = self.card.stages.get("star_block_stage", params, *eps_ko, Z4C_FIELDS)?;
        let mut l = s.launch_builder(&stage);
        l.arg(x).arg(&self.w.stress).arg(start).arg(x).arg(out).arg(&b.w);
        brick!(l, b.at_region);
        l.arg(&n).arg(&band).arg(&nf).arg(&h).arg(eps_ko);
        l.arg(&numbers[0]).arg(&numbers[1]).arg(&numbers[2]).arg(&numbers[3]);
        l.arg(&newrad).arg(&c.0).arg(&c.1).arg(&c.2);
        unsafe { l.launch(blocks(b.region.points())) }.map(|_| ()).map_err(err)
    }

    /// The end of a step, as `CellFluid::update_primitives`: the recovery, and the block's rows of the budget. `closing`: after the
    /// children's corrections, on the metric of the end of the box's own step.
    pub fn recover(&mut self, b: &mut Block, closing: bool, left_out: LeftOut) -> Result<(), String> {
        if !closing {
            b.z.swap(0, WRITE[2]);
            b.u.swap(0, WRITE[2]);
            b.dye.swap(0, WRITE[2]);
            b.mag.swap(0, WRITE[2]);
            self.current_metric(b, 0)?;
        } else if left_out == LeftOut::KeptMetric && !self.p.fixed {
            self.metric(b, 0)?;
        }
        self.fields(b, 0)?;
        let (nc, h, o, f, w) = (self.nc(), self.bx.h, self.bx.origin, self.f, &mut *self.w);
        let (s, ncells, tab) = (&self.card.gpu.stream, b.cells.points(), self.p.tab());
        let mut flags = w.flags.slice_mut(Self::flags(b.spot.bx, RECOVERIES - 1));
        if let (Some(f), Some(m)) = (&f.field, &w.field) {
            let mut l = s.launch_builder(&f.update);
            l.arg(&mut b.u[0]).arg(&mut b.q).arg(&b.met).arg(&m.bc).arg(&nc);
            brick!(l, b.at_cells);
            l.arg(&h).arg(&o[0]).arg(&o[1]).arg(&o[2]).arg(&w.fp).arg(&mut flags);
            l.arg(&mut b.dye[0]).arg(&mut b.ye).arg(&mut b.lt).arg(&tab).arg(&m.lim).arg(&b.cov);
            return unsafe { l.launch(blocks(ncells)) }.map(|_| ()).map_err(err);
        }
        let mut l = s.launch_builder(&f.update);
        l.arg(&mut b.u[0]).arg(&mut b.q).arg(&b.met).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&h).arg(&o[0]).arg(&o[1]).arg(&o[2]).arg(&w.fp).arg(&mut flags).arg(&b.cov);
        l.arg(&mut w.code).arg(&mut w.dm).arg(&mut b.dye[0]).arg(&mut b.ye).arg(&mut b.lt).arg(&tab);
        unsafe { l.launch(blocks(ncells)) }.map_err(err)?;
        let len = row_values(&b.own);
        let mut rows = w.rows.slice_mut(b.rows..b.rows + len);
        let mut l = s.launch_builder(&f.budget_rows);
        l.arg(&w.code).arg(&w.dm).arg(&b.comp).arg(&mut rows).arg(&nc);
        brick!(l, b.at_cells);
        unsafe { l.launch(blocks(len / 2)) }.map(|_| ()).map_err(err)
    }

    /// The box's band in state `k` of the spacetime from the parent at the fraction `at` of its step, as `Refined::fill_band`.
    pub fn band(&mut self, b: &mut Block, k: usize, has_older: bool, at: f64) -> Result<(), String> {
        let Some(band) = &b.band else { return Ok(()) };
        let (w_older, w_old, w_new) = band_weights(has_older, at);
        let (has, m, nf, n) = (has_older as i32, band.from.points as i32, Z4C_FIELDS as i32, self.bx.n as i32);
        let mut l = self.card.gpu.stream.launch_builder(self.card.fill_band.of(band.from.join));
        l.arg(&mut b.z[k]).arg(&band.old).arg(&band.new).arg(&band.older).arg(&band.from.at).arg(&band.from.base).arg(&band.from.weights);
        l.arg(&has).arg(&w_older).arg(&w_old).arg(&w_new).arg(&m).arg(&nf).arg(&n);
        let places = [place(&b.spot.stored), place(&band.from.patch)].concat();
        brick!(l, places);
        unsafe { l.launch(blocks(band.from.points * Z4C_FIELDS)) }.map(|_| ()).map_err(err)
    }

    /// The end of a step for state `k` of the spacetime, at the block's own points: before the exchange of the points and before the
    /// cells' metric is taken, which reads the halo too.
    pub fn end_step(&mut self, b: &mut Block, k: usize) -> Result<(), String> {
        if self.p.fixed {
            return Ok(());
        }
        stage::end_step(self.card, &self.p.equations, &mut b.z[k].as_view_mut(), &b.spot)
    }

    /// The block's ghost cells in state `k` of the fluid from the parent at the fraction `at` of its step, as
    /// `FluidTree::fill_ghosts`; with the MC slopes also its fall-back (`solver::prolong_fallback`), which reads the cells' metric.
    pub fn ghosts(&mut self, b: &mut Block, k: usize, at: f64, left_out: LeftOut) -> Result<(), String> {
        if b.ghosts.is_none() {
            return Ok(());
        }
        self.prolong(b, k, at, self.p.prolongation, 0, left_out)?;
        if self.p.prolongation != MC || left_out == LeftOut::FallBack {
            return Ok(());
        }
        self.fields(b, k)?;
        let (nc, h, o, ghost, tab) = (self.nc(), self.bx.h, self.bx.origin, self.p.ghost as i32, self.p.tab());
        for (bit, mode) in [(1, MINMOD), (2, PARENT), (4, MINMOD)] {
            let w = &mut *self.w;
            let mut l = self.card.gpu.stream.launch_builder(self.f.field.as_ref().map_or(&self.f.ghost_check, |f| &f.ghost_check));
            l.arg(&b.u[k]).arg(&b.q).arg(&b.met);
            if let Some(m) = &w.field {
                l.arg(&m.bc);
            }
            l.arg(&nc);
            brick!(l, b.at_cells);
            l.arg(&h).arg(&o[0]).arg(&o[1]).arg(&o[2]).arg(&w.fp).arg(&ghost).arg(&b.dye[k]).arg(&tab).arg(&mut w.code).arg(&bit);
            unsafe { l.launch(blocks(b.cells.points())) }.map_err(err)?;
            self.prolong(b, k, at, mode, bit, left_out)?;
        }
        Ok(())
    }

    /// `fc_ghosts`: the ghost cells (`bit` not 0: of the groups with this bit) with the slopes of `mode`.
    fn prolong(&mut self, b: &mut Block, k: usize, at: f64, mode: i32, bit: i32, left_out: LeftOut) -> Result<(), String> {
        let Some(g) = &b.ghosts else { return Ok(()) };
        let (old, new) = if left_out == LeftOut::PatchesExchanged { (&g.new, &g.old) } else { (&g.old, &g.new) };
        let (nc, w_old, w_new, ghost, off) = (self.nc(), 1.0 - at, at, self.p.ghost as i32, g.off.map(|v| v as i32));
        for (v, (to, nv)) in [(&mut b.u[k], FLUID as i32), (&mut b.dye[k], 1)].into_iter().enumerate().take(1 + self.p.table as usize) {
            let mut l = self.card.gpu.stream.launch_builder(&self.f.ghosts);
            l.arg(to).arg(&nc);
            brick!(l, b.at_cells);
            l.arg(&old[v]).arg(&new[v]);
            let patch = place(&g.patch);
            brick!(l, patch);
            l.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&nv).arg(&mode).arg(&self.w.code).arg(&bit);
            unsafe { l.launch(blocks(b.cells.points())) }.map_err(err)?;
        }
        Ok(())
    }

    /// What the block's cells and fluxes give to the parent: the means of eight children, the sums of four fine faces.
    pub fn gather(&self, b: &mut Block) -> Result<(), String> {
        let (s, ncells, [_, y, z]) = (&self.card.gpu.stream, b.cells.points() as i64, b.cells.size());
        let (x, y) = ((y * z) as i64, z as i64);
        let size = b.spot.stored.size();
        let up = [(size[1] * size[2]) as i64, size[2] as i64, 1, 0];
        let points = b.spot.stored.points();
        for (k, means) in b.field_means.iter_mut().enumerate() {
            let (Some(means), Some(f)) = (means, &self.f.field) else { continue };
            let m = means.count as i32;
            let field = b.mag[0].slice(k * points..(k + 1) * points);
            let mut l = s.launch_builder(&f.means);
            l.arg(&mut means.out).arg(&field).arg(&means.at).arg(&up[k]).arg(&m);
            unsafe { l.launch(blocks(means.count)) }.map_err(err)?;
        }
        for (v, nv) in self.values() {
            if let Some(means) = &mut b.means {
                let m = means.count as i32;
                let mut l = s.launch_builder(&self.f.means);
                l.arg(&mut means.out[v]).arg([&b.u[0], &b.dye[0], &b.neutrinos.rad[0], &b.neutrinos.tau[0], &b.neutrinos.chi][v]).arg(&means.at).arg(&x).arg(&y).arg(&m).arg(&nv);
                unsafe { l.launch(blocks(means.count)) }.map_err(err)?;
            }
            if let (Some(sums), Some(Fluxes(up)), true) = (&mut b.sums, &b.up_flux, v < FLOWING) {
                let m = sums.count as i32;
                let mut l = s.launch_builder(&self.f.face_sums);
                l.arg(&mut sums.out[v]).arg(&up[v]).arg(&sums.at).arg(&x).arg(&y).arg(&ncells).arg(&m).arg(&nv);
                unsafe { l.launch(blocks(sums.count)) }.map_err(err)?;
            }
        }
        Ok(())
    }

    /// Which of the [`super::QUANTITIES`] there are, and their values per cell.
    fn values(&self) -> impl Iterator<Item = (usize, i32)> {
        let (table, m1, leakage) = (self.p.table, self.p.m1.is_some(), self.p.leakage.is_some());
        let there = [true, table, m1, leakage, m1];
        [FLUID, 1, RADIATION, DEPTHS, SPECIES].map(|nv| nv as i32).into_iter().enumerate().filter(move |(v, _)| there[*v])
    }

    /// The refluxing of the block's cells beside its children's active regions, with the sums that came.
    pub fn reflux(&self, b: &mut Block) -> Result<(), String> {
        let (Some(c), Some(Fluxes(own))) = (&b.corrected, &b.own_flux) else { return Ok(()) };
        let (ncells, m, h) = (b.cells.points() as i64, c.count as i32, self.bx.h);
        for (v, nv) in self.values().filter(|(v, _)| *v < FLOWING) {
            let mut l = self.card.gpu.stream.launch_builder(&self.f.reflux);
            l.arg([&mut b.u[0], &mut b.dye[0], &mut b.neutrinos.rad[0]].into_iter().nth(v).expect("a quantity with fluxes")).arg(&own[v]).arg(&c.sums[v]).arg(&c.cell).arg(&c.face).arg(&ncells).arg(&m).arg(&h).arg(&nv);
            unsafe { l.launch(blocks(c.count)) }.map_err(err)?;
        }
        Ok(())
    }

    /// The registers start from zero.
    pub fn clear(&self, register: &mut Option<Fluxes>) -> Result<(), String> {
        register.iter_mut().flat_map(|Fluxes(r)| r).try_for_each(|r| self.card.gpu.stream.memset_zeros(r).map_err(err))
    }
}

pub(super) use brick;

/// A brick of a box as `fluid_cells.cu` takes it with `FLUID_BLOCKS`: what is stored, then what is owned.
pub(super) fn at(stored: &super::Brick, own: &super::Brick) -> At {
    let v = [place(stored), place(own)].concat();
    v.try_into().expect("two bricks")
}
