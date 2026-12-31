//! The neutrinos of a star in blocks: the leakage and the M1 transport before a box's step, as `GpuFluidTree`'s `leak_box` and
//! `m1_box`. The opacities, the closures and the coefficients are computed in the halo cells too; only the optical depths and the
//! radiation travel.

use super::launch::{brick, On};
use super::parts::Part;
use super::super::link::{Tag, What};
use super::{outer_faces, Block, BlockedFluidTree, Fluxes, DEPTHS, RADIATION};
use crate::blocks;
use crate::device::PushKernelArg;
use crate::multi::route::Major;
use crate::multi::tree::{place, spoil};
use crate::multi::{err, LeftOut};

/// The two states of the radiation in a step: the whole one and that of the half step.
const WHOLE: usize = 0;
const HALF: usize = 1;
/// Of the reports, which these are (0 and 1: the flags of a step and of its closing recovery).
const LEFT: usize = 2;
const FALL_BACKS: usize = 3;

impl On<'_> {
    /// The ghost cells' optical depths from the parent's.
    fn depth_ghosts(&self, b: &mut Block) -> Result<(), String> {
        let Some(g) = &b.ghosts else { return Ok(()) };
        let (nc, ghost, off, nv, mode, bit) = (self.bx.n as i32 - 1, self.p.ghost as i32, g.off.map(|v| v as i32), DEPTHS as i32, self.p.prolongation, 0i32);
        let (w_old, w_new, patch) = (1.0f64, 0.0f64, place(&g.patch));
        let mut l = self.card.gpu.stream.launch_builder(&self.f.ghosts);
        l.arg(&mut b.neutrinos.tau[0]).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&g.tau).arg(&g.tau);
        brick!(l, patch);
        l.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&nv).arg(&mode).arg(&self.w.code).arg(&bit);
        unsafe { l.launch(blocks(b.cells.points())) }.map(|_| ()).map_err(err)
    }

    /// A sweep of the optical depths.
    fn sweep(&mut self, b: &mut Block) -> Result<(), String> {
        let (Some(f), Some(w)) = (&self.f.neutrinos, &mut self.w.neutrinos) else { return Ok(()) };
        let (nc, h, ghost, s, cells) = (self.bx.n as i32 - 1, self.bx.h, self.p.ghost as i32, &self.card.gpu.stream, b.cells.points());
        spoil(self.card, &mut w.kap.as_view_mut());
        let [tau, next] = &mut b.neutrinos.tau;
        let mut l = s.launch_builder(&f.kappa);
        l.arg(&b.q).arg(&b.ye).arg(&b.lt).arg(&*tau).arg(&mut w.kap).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&w.constants);
        unsafe { l.launch(blocks(cells)) }.map_err(err)?;
        let mut l = s.launch_builder(&f.sweep);
        l.arg(&*tau).arg(&w.kap).arg(&b.met).arg(&mut *next).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&h).arg(&ghost);
        unsafe { l.launch(blocks(cells)) }.map_err(err)?;
        b.neutrinos.tau.swap(0, 1);
        Ok(())
    }

    /// The leakage's sources over `dt`.
    fn leak(&mut self, b: &mut Block, dt: f64) -> Result<(), String> {
        self.fields(b, 0)?;
        let (Some(f), Some(w)) = (&self.f.neutrinos, &self.w.neutrinos) else { return Ok(()) };
        let (nc, h, o, ghost, mag) = (self.bx.n as i32 - 1, self.bx.h, self.bx.origin, self.p.ghost as i32, self.w.field.is_some() as i32);
        let mut l = self.card.gpu.stream.launch_builder(&f.source);
        l.arg(&mut b.u[0]).arg(&mut b.dye[0]).arg(&b.q).arg(&b.ye).arg(&b.lt).arg(&b.neutrinos.tau[0]).arg(&b.met).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&h).arg(&o[0]).arg(&o[1]).arg(&o[2]).arg(&self.w.fp).arg(&w.constants).arg(&dt).arg(&ghost);
        l.arg(self.w.field.as_ref().map_or(&w.kap, |m| &m.bc)).arg(&mag);
        unsafe { l.launch(blocks(b.cells.points())) }.map(|_| ()).map_err(err)
    }

    /// The ghost cells of the radiation in `state`: on level 0 the outer boundary, else from the parent at the fraction `at` of its step.
    fn radiation_ghosts(&self, b: &mut Block, state: usize, at: f64, left_out: LeftOut) -> Result<(), String> {
        let Some(f) = &self.f.neutrinos else { return Ok(()) };
        let (nc, ghost, s, cells) = (self.bx.n as i32 - 1, self.p.ghost as i32, &self.card.gpu.stream, b.cells.points());
        if !self.refined {
            let mut l = s.launch_builder(&f.outflow);
            l.arg(&mut b.neutrinos.rad[state]).arg(&nc);
            brick!(l, b.at_cells);
            l.arg(&ghost);
            return unsafe { l.launch(blocks(cells)) }.map(|_| ()).map_err(err);
        }
        let Some(g) = &b.ghosts else { return Ok(()) };
        let [old, new] = &g.rad;
        let (old, new) = if left_out == LeftOut::RadiationPatches { (new, old) } else { (old, new) };
        let (w_old, w_new, off, patch) = (1.0 - at, at, g.off.map(|v| v as i32), place(&g.patch));
        let (nv, mode, bit) = (RADIATION as i32, self.p.prolongation, 0i32);
        let mut l = s.launch_builder(&self.f.ghosts);
        l.arg(&mut b.neutrinos.rad[state]).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(old).arg(new);
        brick!(l, patch);
        l.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&w_old).arg(&w_new).arg(&ghost).arg(&nv).arg(&mode).arg(&self.w.code).arg(&bit);
        unsafe { l.launch(blocks(cells)) }.map_err(err)?;
        let mut l = s.launch_builder(&f.limit_ghosts);
        l.arg(&mut b.neutrinos.rad[state]).arg(&b.met).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&ghost);
        unsafe { l.launch(blocks(cells)) }.map(|_| ()).map_err(err)
    }

    /// The closures of the radiation in `state`: the moments, or (`chi`) only χ.
    fn closures(&mut self, b: &mut Block, state: usize, chi: bool) -> Result<(), String> {
        let (Some(f), Some(w)) = (&self.f.neutrinos, &mut self.w.neutrinos) else { return Ok(()) };
        let (nc, eddington, moments, only_chi) = (self.bx.n as i32 - 1, self.p.m1.unwrap_or(false) as i32, !chi as i32, chi as i32);
        if !chi {
            spoil(self.card, &mut w.mo.as_view_mut());
        }
        let mut l = self.card.gpu.stream.launch_builder(&f.closures);
        l.arg(&b.neutrinos.rad[state]).arg(&b.q).arg(&b.met).arg(&mut w.mo).arg(&mut b.neutrinos.chi).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&eddington).arg(&moments).arg(&only_chi);
        unsafe { l.launch(blocks(b.cells.points())) }.map(|_| ()).map_err(err)
    }

    /// One of the two substeps of the radiation over a step of `dt`: from the whole step's start with the fluxes of `state`, into the
    /// state at the half step, or (from that one) into the new state, with the exchange with the fluid.
    fn radiation_substep(&mut self, b: &mut Block, state: usize, dt: f64) -> Result<(), String> {
        let last = state == HALF;
        self.closures(b, state, false)?;
        if last {
            self.fields(b, 0)?;
        }
        let (nc, h, o, ghost, mag) = (self.bx.n as i32 - 1, self.bx.h, self.bx.origin, self.p.ghost as i32, self.w.field.is_some() as i32);
        let (s, cells, all) = (&self.card.gpu.stream, b.cells.points(), &mut *self.w);
        let (Some(f), Some(w)) = (&self.f.neutrinos, &mut all.neutrinos) else { return Ok(()) };
        if !last {
            spoil(self.card, &mut b.neutrinos.co.as_view_mut());
            let mut l = s.launch_builder(&f.coefficients);
            l.arg(&b.neutrinos.rad[WHOLE]).arg(&w.mo).arg(&b.q).arg(&b.ye).arg(&b.lt).arg(&b.met).arg(&mut b.neutrinos.co).arg(&nc);
            brick!(l, b.at_cells);
            l.arg(&h).arg(&o[0]).arg(&o[1]).arg(&o[2]).arg(&all.fp).arg(&w.constants).arg(&dt);
            unsafe { l.launch(blocks(cells)) }.map_err(err)?;
        }
        spoil(self.card, &mut w.faces.as_view_mut());
        let mut l = s.launch_builder(&f.faces);
        l.arg(&b.neutrinos.rad[state]).arg(&w.mo).arg(&b.neutrinos.co).arg(&b.q).arg(&b.met).arg(&mut w.faces).arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&ghost).arg(&h);
        unsafe { l.launch(blocks(3 * cells)) }.map_err(err)?;
        let ([whole, half], step, exchange) = (&mut b.neutrinos.rad, if last { dt } else { 0.5 * dt }, last as i32);
        let mut l = s.launch_builder(&f.update);
        l.arg(&*whole);
        if last {
            l.arg(&*half).arg(&w.mo).arg(&w.faces).arg(&b.neutrinos.co).arg(&b.q).arg(&b.met).arg(&mut w.new);
        } else {
            l.arg(&*whole).arg(&w.mo).arg(&w.faces).arg(&b.neutrinos.co).arg(&b.q).arg(&b.met).arg(&mut *half);
        }
        l.arg(&nc);
        brick!(l, b.at_cells);
        l.arg(&ghost).arg(&h).arg(&step).arg(&w.constants).arg(&exchange).arg(&mut b.u[0]).arg(&mut b.dye[0]).arg(&mut w.counts);
        l.arg(all.field.as_ref().map_or(&w.kap, |m| &m.bc)).arg(&mag);
        unsafe { l.launch(blocks(cells)) }.map_err(err)?;
        if !last {
            return Ok(());
        }
        s.memcpy_dtod(&w.new.slice(0..RADIATION * cells), whole).map_err(err)?;
        for Fluxes(registers) in [&mut b.own_flux, &mut b.up_flux].into_iter().flatten() {
            let len = (3 * RADIATION * cells) as i64;
            let mut l = s.launch_builder(&self.f.acc);
            l.arg(&mut registers[2]).arg(&w.faces).arg(&dt).arg(&len);
            unsafe { l.launch(blocks(len as usize)) }.map_err(err)?;
        }
        if let Some(outer) = &b.outer {
            let faces = w.faces.slice(0..3 * RADIATION * cells);
            outer.launch(&self.card.gpu, &self.card.pack, &mut w.left.as_view_mut(), &faces, Major::Point.strides(faces.len(), RADIATION), RADIATION)?;
        }
        Ok(())
    }

    /// With M1: the radiation's stress-energy, added to the cells'.
    pub fn radiation_stress(&mut self, b: &Block) -> Result<(), String> {
        let Some(f) = self.f.neutrinos.as_ref().filter(|_| self.p.m1.is_some()) else { return Ok(()) };
        let nc = self.bx.n as i32 - 1;
        let mut l = self.card.gpu.stream.launch_builder(&f.stress_add);
        l.arg(&b.neutrinos.rad[WHOLE]).arg(&b.neutrinos.chi).arg(&b.q).arg(&b.met).arg(&mut self.w.cs).arg(&nc);
        brick!(l, b.at_cells);
        unsafe { l.launch(blocks(b.cells.points())) }.map(|_| ()).map_err(err)
    }
}

impl BlockedFluidTree {
    /// The neutrinos of level l at the start of its step by `dt`, which begins at the fraction `s0` of the parents' and is `ds` of it
    /// long; and what the next level needs of them.
    pub(super) fn neutrinos(&mut self, l: usize, dt: f64, s0: f64, ds: f64) -> Result<(), String> {
        let (left_out, has_finer) = (self.left_out, l + 1 < self.levels.len());
        if !self.problem.fixed {
            // (the spacetime may have been restricted from the children since the last recovery)
            self.each(l, |on, b| on.metric(b, 0))?;
        }
        if let Some(sweeps) = self.problem.leakage {
            self.each(l, |on, b| on.depth_ghosts(b))?;
            for sweep in 0..sweeps {
                if sweep == 0 || left_out != LeftOut::DepthsBetweenSweeps {
                    self.exchange(l, |p| p == Part::Depths, 0)?;
                }
                self.each(l, |on, b| on.sweep(b))?;
            }
            self.each(l, |on, b| on.leak(b, dt))?;
        }
        if has_finer {
            self.take_from_parents(l + 1, false, |p| p.of_neutrinos())?;
        }
        if self.problem.m1.is_some() {
            for (state, at) in [(WHOLE, s0), (HALF, s0 + 0.5 * ds)] {
                self.each(l, |on, b| on.radiation_ghosts(b, state, at, left_out))?;
                if state == WHOLE || left_out != LeftOut::HalfStepRadiation {
                    self.exchange(l, |p| p == Part::Radiation, state)?;
                }
                self.each(l, |on, b| on.radiation_substep(b, state, dt))?;
            }
            self.each(l, |on, b| on.radiation_ghosts(b, WHOLE, s0 + ds, left_out))?;
            self.exchange(l, |p| p == Part::Radiation, WHOLE)?;
            self.each(l, |on, b| on.closures(b, WHOLE, true))?;
        }
        if l == 0 && left_out != LeftOut::AfterSources {
            // (on a refined level they travel after its ghost cells are filled)
            self.exchange(l, Part::of_cells, 0)?;
        }
        Ok(())
    }

    /// After a step of level 0 by `dt`: what the radiation took through the outer boundary, added in the order of m1.cu's `m1_left`,
    /// and the fall-backs of all levels so far.
    pub(super) fn collect_left(&mut self, dt: f64) -> Result<(), String> {
        if self.problem.m1.is_none() {
            return Ok(());
        }
        let bx = &self.levels[0].plan.points.boxes[0];
        let (g, nc, area) = (self.problem.ghost, bx.n - 1, bx.h * bx.h);
        let m = nc - 2 * g;
        let mut fluxes = vec![[0.0; RADIATION]; 6 * m * m];
        let mut into = |c: usize, v: &[f64]| self.outer_at[c].iter().zip(v.chunks_exact(RADIATION)).for_each(|(face, v)| fluxes[*face].copy_from_slice(v));
        let (tag, leads) = (Tag::new(What::Report, 0, LEFT), self.leads());
        for c in 0..self.names.len() {
            let len = RADIATION * self.outer_at[c].len();
            let link = || self.mail.link.as_ref().expect("a link");
            match (self.cards.has(c), leads) {
                (true, _) => {
                    let w = self.work[c].neutrinos.as_ref().expect("a run with neutrinos");
                    let v = self.cards[c].gpu.stream.clone_dtoh(&w.left).map_err(err)?;
                    if leads { into(c, &v) } else { link().say_values(tag, &v[..len])? }
                }
                (false, true) => into(c, &link().hear_values(tag, len)?),
                (false, false) => {}
            }
        }
        if !leads {
            return Ok(());
        }
        let add = |left: &mut [f64; 5], face: usize| {
            let sign = [-1.0, 1.0][face / (m * m) % 2];
            let fx = fluxes[face].map(|f| dt * f);
            for species in fx.chunks_exact(5) {
                (0..4).for_each(|k| left[k] += sign * area * species[1 + k]);
            }
            left[4] += sign * area * (fx[0] - fx[5]);
        };
        if self.left_out == LeftOut::LeftPerBlock {
            let plan = &self.levels[0].plan;
            for own in plan.spots().iter().map(|s| plan.own_cells(s)) {
                let mut of_block = [0.0; 5];
                outer_faces(nc, g).filter(|f| own.contains(f.2)).for_each(|f| add(&mut of_block, f.0));
                self.left.iter_mut().zip(of_block).for_each(|(a, v)| *a += v);
            }
            return Ok(());
        }
        let active = || g..nc - g;
        for axis in 0..3 {
            // (cells in the order of their numbers, of which one coordinate is the face's)
            let along = |a: usize| -> Vec<usize> { if a == axis { vec![g, nc - g] } else { active().collect() } };
            for i in along(0) {
                for j in along(1) {
                    for k in along(2) {
                        let c = [i, j, k];
                        let side = (c[axis] != g) as usize;
                        add(&mut self.left, ((2 * axis + side) * m + c[(axis + 1) % 3] - g) * m + c[(axis + 2) % 3] - g);
                    }
                }
            }
        }
        Ok(())
    }

    /// At the end of a step: the fall-backs and failures of the radiation's implicit steps, counted on every card, and whether the failure
    /// ring goes on.
    pub(super) fn end_of_step(&mut self) -> Result<(), String> {
        let mut counts = [0.0; 2];
        for c in self.cards.numbers() {
            let (s, Some(neutrinos)) = (&self.cards[c].gpu.stream, &mut self.work[c].neutrinos) else { continue };
            let of_card = s.clone_dtoh(&neutrinos.counts).map_err(err)?;
            (0..2).for_each(|k| counts[k] += f64::from(of_card[k]));
            s.memset_zeros(&mut neutrinos.counts).map_err(err)?;
        }
        if let Some(link) = self.mail.link.as_ref().filter(|_| self.problem.neutrinos()) {
            let tag = Tag::new(What::Report, 0, FALL_BACKS);
            if self.leads() {
                link.hear_values(tag, 2)?.iter().zip(&mut counts).for_each(|(v, all)| *all += v);
            } else {
                link.say_values(tag, &counts)?;
            }
        }
        (0..2).for_each(|k| self.fallbacks[k] += counts[k] as usize);
        self.agree_on_the_ring()
    }
}
