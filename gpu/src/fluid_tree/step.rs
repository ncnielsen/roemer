//! A star's step on one card: the list of [`numerical_relativity::mesh::step::matter`] carried out on the boxes of a [`GpuFluidTree`], and
//! the order written by hand beside it as long as the two are compared. Both call the same functions.
//! With RAM expansion a box's arrays are on the card from `Enter` to `Leave`; a child's and its parent's while the parent takes from the child.

use super::*;
use numerical_relativity::mesh::step::matter::{Matter, Neutrinos};
use numerical_relativity::mesh::step::{BoxId, Op, Plan};
use numerical_relativity::Error;

/// Which boxes the arrays on the card belong to, with RAM expansion.
#[derive(Default)]
struct OnCard {
    /// The box in its own step.
    own: Option<BoxId>,
    /// The child its parent takes from.
    child: Option<BoxId>,
}

impl GpuFluidTree {
    /// The boxes and the physics that make the list of this star's step.
    fn facts(&self) -> (Vec<Vec<usize>>, Matter) {
        let neutrinos = match (&self.leak, &self.m1) {
            (Some(_), _) => Neutrinos::Leakage,
            (_, Some(_)) => Neutrinos::Transport,
            _ => Neutrinos::None,
        };
        (self.boxes.iter().map(|l| l.iter().map(|b| b.parent).collect()).collect(), Matter { spacetime: !self.cowling, neutrinos, corrected: self.reflux, metric_for_cells: self.prolong_mode == 1 })
    }

    /// The step of the coarsest box by `dt`, from the list.
    pub(super) fn step_by_list(&mut self, dt: f64) -> numerical_relativity::Result<()> {
        let (parents, matter) = self.facts();
        let mut slot = self.list.take();
        let plan = Plan::kept_matter(&mut slot, parents, matter);
        let mut on = OnCard::default();
        let done = plan.ops().iter().try_for_each(|op| {
            let b = op.of();
            self.carry_out(op, dt * 0.5f64.powi(b.level as i32), &mut on).map_err(|e| in_words(op, e))
        });
        self.list = slot;
        done
    }

    /// Carry out one operation; `dt`: the box's own step.
    fn carry_out(&mut self, op: &Op, dt: f64, on: &mut OnCard) -> Result<(), String> {
        let b = op.of();
        let (l, i) = (b.level, b.index);
        if matches!(op, Op::Hand { .. } | Op::Inject { .. } | Op::Average { .. } | Op::Correct { .. }) && on.child != Some(b) {
            self.couple(l, i)?;
            on.child = Some(b);
        }
        match *op {
            Op::Enter { .. } => {
                on.own = Some(b);
                self.enter(l, i)
            }
            Op::Sums { .. } => self.start_own(l, i),
            Op::Metric { .. } => self.take_metric(l, i),
            Op::Depths { .. } => self.fill_depths(l, i),
            Op::Leak { .. } => self.leak_box(l, i, dt),
            Op::HoldRadiation { .. } => self.hold_radiation(l, i),
            Op::RadiationGhosts { substep, at, .. } => self.fill_rad(l, i, substep == 1, at),
            Op::Radiation { substep: 0, .. } => self.first_substep(l, i, dt),
            Op::Radiation { .. } => self.second_substep(l, i, dt),
            Op::RadiationDone { .. } => self.close_radiation(l, i, dt),
            Op::Hold { .. } => self.hold(l, i),
            Op::Cells { at, .. } => self.fill_cells(l, i, at),
            Op::Begin { .. } => self.begin(l, i),
            Op::Rates { stage, .. } => {
                if stage > 0 {
                    self.keep_stage(l, i)?;
                }
                self.rates(l, i, dt)
            }
            Op::Fluxes { stage, .. } => self.add_fluxes(l, i, matter::flux_weight(stage, dt)),
            Op::Combine { stage, .. } => self.combine(l, i, stage, dt),
            Op::Band { at, .. } => self.band(l, i, at),
            Op::Edge { .. } => self.outer_field(),
            Op::Finish { .. } => self.end_spacetime(l, i),
            Op::Recover { .. } if on.own == Some(b) => self.update_primitives(l, i),
            Op::Recover { .. } => self.recover_again(l, i),
            Op::Record { .. } => self.keep_in_ring(l, i, dt),
            Op::Keep { .. } => self.keep(l, i),
            Op::Leave { .. } => {
                on.own = None;
                self.leave(l, i)
            }
            Op::Open { .. } => self.start_over(l, i),
            Op::Hand { .. } => self.hand(l, i),
            Op::Inject { .. } => self.inject(l, i),
            Op::Average { .. } => self.average(l, i),
            Op::Correct { .. } => self.correct(l, i),
            Op::Close { .. } => {
                on.child = None;
                self.close(l, i)
            }
            Op::Release { .. } => self.let_go(l, i),
        }
    }

    /// The step of box (l, i) and all that lies in it, in the order written by hand; s0, ds: its place in the parent's step.
    pub(super) fn advance(&mut self, l: usize, i: usize, dt: f64, s0: f64, ds: f64) -> numerical_relativity::Result<()> {
        let kids = self.children(l, i);
        self.enter(l, i)?;
        if self.reflux && !kids.is_empty() {
            self.start_own(l, i)?;
        }
        if self.leak.is_some() {
            let depths = if l > 0 { self.fill_depths(l, i) } else { Ok(()) };
            depths.and_then(|_| self.take_metric(l, i)).and_then(|_| self.leak_box(l, i, dt)).map_err(|e| Error::numerics_in(l, i, format!("box ({l}, {i}), leakage: {e}")))?;
        }
        if self.m1.is_some() {
            if !kids.is_empty() {
                self.hold_radiation(l, i)?;
            }
            self.m1_box(l, i, dt, s0, ds).map_err(|e| Error::numerics_in(l, i, format!("box ({l}, {i}), M1: {e}")))?;
        }
        if !kids.is_empty() {
            self.hold(l, i)?;
        }
        self.rk3_box(l, i, dt, s0, ds).map_err(|e| Error::in_box(l, i, e))?;
        if l + 1 == self.boxes.len() {
            self.keep_in_ring(l, i, dt)?;
        }
        if !kids.is_empty() {
            self.keep(l, i)?;
        }
        self.leave(l, i)?;
        for &c in &kids {
            self.start_over(l + 1, c)?;
            for half in 0..2 {
                self.advance(l + 1, c, 0.5 * dt, 0.5 * half as f64, 0.5)?;
            }
            self.couple(l + 1, c)?;
            if !self.cowling {
                self.hand(l + 1, c)?;
                self.inject(l + 1, c)?;
            }
            self.average(l + 1, c)?;
            if self.reflux {
                self.correct(l + 1, c)?;
            }
            self.close(l + 1, c)?;
        }
        if !kids.is_empty() {
            self.recover_again(l, i).map_err(|e| Error::in_box(l, i, e))?;
        }
        self.let_go(l, i).map_err(Into::into)
    }

    fn is_parent(&self, l: usize, i: usize) -> bool {
        self.boxes.get(l + 1).is_some_and(|next| next.iter().any(|b| b.parent == i))
    }

    /// The box's own step begins: it gets the work arrays, and with RAM expansion what it uses comes onto the card.
    fn enter(&mut self, l: usize, i: usize) -> Result<(), String> {
        if self.tiers.is_none() {
            return self.lend_work(l, i);
        }
        let (has_kids, pi) = (self.is_parent(l, i), self.boxes[l][i].parent);
        // the box's own step: its state (read and changed), the cells' metric (computed from the spacetime unless
        // Cowling), its time history, the registers over its parent's step; with children its states before and
        // after the step and its own registers (written); its parent's states before and after its step (and
        // optical depths) for the band and ghost cells
        let metric = if self.cowling { Read } else { Write };
        let mut own: Vec<(usize, Access)> = OWN_STEP.iter().map(|&k| (k, ReadWrite)).collect();
        own.extend([(MET, metric), (VM, metric), (ZOLDER, Read)]);
        if self.boxes[l][i].up_on {
            own.extend(UP_REGS.iter().map(|&k| (k, ReadWrite)));
        }
        if has_kids {
            own.extend(WINDOWS.iter().chain(&OWN_REGS).map(|&k| (k, Write)));
        }
        self.bring(l, i, &own)?;
        if l > 0 {
            let mut parent: Vec<(usize, Access)> = WINDOWS.iter().map(|&k| (k, Read)).collect();
            parent.push((TAU, Read));
            self.bring(l - 1, pi, &parent)?;
        }
        self.lend_work(l, i)
    }

    /// The box's own step is done, its arrays go back.
    fn leave(&mut self, l: usize, i: usize) -> Result<(), String> {
        self.return_work(l, i)?;
        if self.tiers.is_none() {
            return Ok(());
        }
        if l > 0 {
            self.release(l - 1, self.boxes[l][i].parent)?;
        }
        if !self.cowling && !self.is_parent(l, i) {
            // the evolving spacetime's cell metric ends with the step (not written to the host)
            self.discard(l, i, &[MET, VM])?;
        }
        self.release(l, i)
    }

    /// The registers of the box's own step start at zero.
    fn start_own(&mut self, l: usize, i: usize) -> Result<(), String> {
        let s = self.stream();
        let b = &mut self.boxes[l][i];
        let cells = b.cells();
        b.own_on = true;
        s.memset_zeros(ensure(&s, &mut b.own, 15 * cells)?).map_err(err)?;
        if self.tab {
            s.memset_zeros(ensure(&s, &mut b.own_ye, 3 * cells)?).map_err(err)?;
        }
        if self.m1.is_some() {
            s.memset_zeros(ensure(&s, &mut b.own_rad, 45 * cells)?).map_err(err)?;
        }
        Ok(())
    }

    /// The registers over the parent's step start at zero.
    fn start_over(&mut self, l: usize, i: usize) -> Result<(), String> {
        if !self.reflux {
            return Ok(());
        }
        // (on the card until the box's steps give them back)
        self.bring(l, i, &UP_REGS.map(|k| (k, Write)))?;
        let s = self.stream();
        let ch = &mut self.boxes[l][i];
        ch.up_on = true;
        let cells = ch.cells();
        let up = ensure(&s, &mut ch.up, 15 * cells)?;
        s.memset_zeros(up).map_err(err)?;
        if self.tab {
            let up = ensure(&s, &mut ch.up_ye, 3 * cells)?;
            s.memset_zeros(up).map_err(err)?;
        }
        if self.m1.is_some() {
            let up = ensure(&s, &mut ch.up_rad, 45 * cells)?;
            s.memset_zeros(up).map_err(err)?;
        }
        Ok(())
    }

    fn hold_radiation(&mut self, l: usize, i: usize) -> Result<(), String> {
        let s = self.stream();
        let b = &mut self.boxes[l][i];
        let cells = b.cells();
        s.memcpy_dtod(&b.rad, ensure(&s, &mut b.rad_old, 15 * cells)?).map_err(err)
    }

    /// The box's values before its step, for its children.
    fn hold(&mut self, l: usize, i: usize) -> Result<(), String> {
        let s = self.stream();
        let b = &mut self.boxes[l][i];
        let cells = b.cells();
        if let Some(sp) = b.space.as_mut() {
            let len = sp.z.u.len();
            s.memcpy_dtod(&sp.z.u, ensure(&s, &mut sp.old, len)?).map_err(err)?;
        }
        s.memcpy_dtod(&b.u, ensure(&s, &mut b.u_old, 5 * cells)?).map_err(err)?;
        if let Some(mb) = b.mag.as_mut() {
            let len = mb.mag.len();
            s.memcpy_dtod(&mb.mag, ensure(&s, &mut mb.m_old, len)?).map_err(err)?;
        }
        if self.tab {
            s.memcpy_dtod(&b.dye, ensure(&s, &mut b.y_old, cells)?).map_err(err)?;
        }
        Ok(())
    }

    /// The box's values after its step, for its children.
    fn keep(&mut self, l: usize, i: usize) -> Result<(), String> {
        let s = self.stream();
        let b = &mut self.boxes[l][i];
        if let Some(sp) = b.space.as_mut() {
            let len = sp.z.u.len();
            s.memcpy_dtod(&sp.z.u, ensure(&s, &mut sp.new, len)?).map_err(err)?;
        }
        let cells = b.cells();
        s.memcpy_dtod(&b.u, ensure(&s, &mut b.u_new, 5 * cells)?).map_err(err)?;
        if let Some(mb) = b.mag.as_mut() {
            let len = mb.mag.len();
            s.memcpy_dtod(&mb.mag, ensure(&s, &mut mb.m_new, len)?).map_err(err)?;
        }
        if self.tab {
            s.memcpy_dtod(&b.dye, ensure(&s, &mut b.y_new, cells)?).map_err(err)?;
        }
        if self.m1.is_some() {
            s.memcpy_dtod(&b.rad, ensure(&s, &mut b.rad_new, 15 * cells)?).map_err(err)?;
        }
        Ok(())
    }

    /// With RAM expansion: what the parent takes from box (l, c), and what of its own that changes, come onto the card.
    fn couple(&mut self, l: usize, c: usize) -> Result<(), String> {
        if self.tiers.is_none() {
            return Ok(());
        }
        let i = self.boxes[l][c].parent;
        // the restriction and refluxing: the parent's state changed, its state before the step and its
        // registers read; the child's state and registers read, its time history written
        let mut parent: Vec<(usize, Access)> = RESTRICTED.iter().map(|&k| (k, ReadWrite)).collect();
        parent.extend([(CHI, ReadWrite), (ZOLD, Read)]);
        parent.extend(OWN_REGS.iter().map(|&k| (k, Read)));
        self.bring(l - 1, i, &parent)?;
        let mut child: Vec<(usize, Access)> = RESTRICTED.iter().chain(&[CHI]).chain(&UP_REGS).map(|&k| (k, Read)).collect();
        child.push((ZOLDER, Write));
        self.bring(l, c, &child)?;
        Ok(())
    }

    /// The parent and box (l, c) in it.
    fn pair(boxes: &mut [Vec<FBox>], l: usize, c: usize) -> (&mut FBox, &mut FBox) {
        let (up, down) = boxes.split_at_mut(l);
        let ch = &mut down[0][c];
        (&mut up[l - 1][ch.parent], ch)
    }

    /// The parent's spacetime before its step, for the band one step later.
    fn hand(&mut self, l: usize, c: usize) -> Result<(), String> {
        let s = self.stream();
        let (p, ch) = Self::pair(&mut self.boxes, l, c);
        if let (Some(ps), Some(cs)) = (p.space.as_ref(), ch.space.as_mut()) {
            s.memcpy_dtod(ps.old.as_ref().unwrap(), cs.older.as_mut().unwrap()).map_err(err)?;
            cs.has_older = true;
        }
        Ok(())
    }

    /// The spacetime of box (l, c) at the common points into its parent.
    fn inject(&mut self, l: usize, c: usize) -> Result<(), String> {
        let (p, ch) = Self::pair(&mut self.boxes, l, c);
        if let (Some(ps), Some(cs), Some((_, f_restrict))) = (p.space.as_mut(), ch.space.as_ref(), self.k.band.as_ref()) {
            restrict_into(f_restrict, &mut ps.z, p.origin, &cs.z, ch.origin)?;
        }
        Ok(())
    }

    /// The means of the cells of box (l, c) into its parent.
    fn average(&mut self, l: usize, c: usize) -> Result<(), String> {
        let s = self.stream();
        let (p, ch) = Self::pair(&mut self.boxes, l, c);
        let (pnc, cnc, m, ghost) = (p.nc as i32, ch.nc as i32, ch.m as i32, ch.ghost as i32);
        let off = ch.off.map(|v| v as i32);
        let (nv5, nv1) = (5i32, 1i32);
        let mut kb = s.launch_builder(&self.k.restrict);
        kb.arg(&mut p.u).arg(&ch.u).arg(&pnc).arg(&cnc).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&ghost).arg(&nv5);
        unsafe { kb.launch(blocks(ch.m.pow(3))) }.map_err(err)?;
        if let (Some(mk), Some(pm), Some(cm)) = (self.k.mhd.as_ref(), p.mag.as_mut(), ch.mag.as_ref()) {
            let mut kb = s.launch_builder(&mk.restrict);
            kb.arg(&mut pm.mag).arg(&cm.mag).arg(&pnc).arg(&cnc).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&ghost);
            unsafe { kb.launch(blocks((ch.m + 1).pow(3))) }.map_err(err)?;
        }
        if self.tab {
            let mut kb = s.launch_builder(&self.k.restrict);
            kb.arg(&mut p.dye).arg(&ch.dye).arg(&pnc).arg(&cnc).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&ghost).arg(&nv1);
            unsafe { kb.launch(blocks(ch.m.pow(3))) }.map_err(err)?;
        }
        if self.leak.is_some() {
            let nv6 = 6i32;
            let mut kb = s.launch_builder(&self.k.restrict);
            kb.arg(&mut p.tau).arg(&ch.tau).arg(&pnc).arg(&cnc).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&ghost).arg(&nv6);
            unsafe { kb.launch(blocks(ch.m.pow(3))) }.map_err(err)?;
        }
        if self.m1.is_some() {
            for (pb, cb, nv) in [(&mut p.rad, &ch.rad, 15i32), (&mut p.chi, &ch.chi, 3i32)] {
                let mut kb = s.launch_builder(&self.k.restrict);
                kb.arg(pb).arg(cb).arg(&pnc).arg(&cnc).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&ghost).arg(&nv);
                unsafe { kb.launch(blocks(ch.m.pow(3))) }.map_err(err)?;
            }
        }
        Ok(())
    }

    /// The parent's cells beside box (l, c) corrected by the difference of the fluxes.
    fn correct(&mut self, l: usize, c: usize) -> Result<(), String> {
        let s = self.stream();
        let (p, ch) = Self::pair(&mut self.boxes, l, c);
        let (pnc, cnc, m, ghost) = (p.nc as i32, ch.nc as i32, ch.m as i32, ch.ghost as i32);
        let off = ch.off.map(|v| v as i32);
        let (nv5, nv1) = (5i32, 1i32);
        let hp = p.h;
        let mut kb = s.launch_builder(&self.k.reflux);
        kb.arg(&mut p.u).arg(p.own.as_ref().unwrap()).arg(ch.up.as_ref().unwrap()).arg(&pnc).arg(&cnc);
        kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&hp).arg(&ghost).arg(&nv5);
        unsafe { kb.launch(blocks(6 * ch.m * ch.m)) }.map_err(err)?;
        if self.tab {
            let mut kb = s.launch_builder(&self.k.reflux);
            kb.arg(&mut p.dye).arg(p.own_ye.as_ref().unwrap()).arg(ch.up_ye.as_ref().unwrap()).arg(&pnc).arg(&cnc);
            kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&hp).arg(&ghost).arg(&nv1);
            unsafe { kb.launch(blocks(6 * ch.m * ch.m)) }.map_err(err)?;
        }
        if self.m1.is_some() {
            let nv15 = 15i32;
            let mut kb = s.launch_builder(&self.k.reflux);
            kb.arg(&mut p.rad).arg(p.own_rad.as_ref().unwrap()).arg(ch.up_rad.as_ref().unwrap()).arg(&pnc).arg(&cnc);
            kb.arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&m).arg(&hp).arg(&ghost).arg(&nv15);
            unsafe { kb.launch(blocks(6 * ch.m * ch.m)) }.map_err(err)?;
        }
        Ok(())
    }

    /// The parent has taken all from box (l, c).
    fn close(&mut self, l: usize, c: usize) -> Result<(), String> {
        self.boxes[l][c].up_on = false;
        if self.tiers.is_none() {
            return Ok(());
        }
        self.discard(l, c, &UP_REGS)?;
        self.release(l, c)?;
        self.release(l - 1, self.boxes[l][c].parent)
    }

    /// The primitives after the children have changed the box.
    fn recover_again(&mut self, l: usize, i: usize) -> Result<(), String> {
        if self.tiers.is_none() {
            return self.update_primitives(l, i);
        }
        self.bring(l, i, &[(FU, ReadWrite), (FQ, ReadWrite), (MET, Read), (MAG, Read), (DYE, ReadWrite), (YE, ReadWrite), (LT, ReadWrite)])?;
        self.update_primitives(l, i)?;
        self.release(l, i)
    }

    /// Nothing remembered in the step is needed any more.
    fn let_go(&mut self, l: usize, i: usize) -> Result<(), String> {
        self.boxes[l][i].own_on = false;
        if self.tiers.is_none() || !self.is_parent(l, i) {
            return Ok(());
        }
        let mut ks: Vec<usize> = WINDOWS.iter().chain(&OWN_REGS).copied().collect();
        if !self.cowling {
            ks.extend([MET, VM]);
        }
        self.discard(l, i, &ks)
    }
}

/// A failure in `op`, told as the run's log tells it.
fn in_words(op: &Op, e: String) -> Error {
    let BoxId { level: l, index: i } = op.of();
    match op {
        Op::Depths { .. } | Op::Leak { .. } => Error::numerics_in(l, i, format!("box ({l}, {i}), leakage: {e}")),
        Op::RadiationGhosts { .. } | Op::Radiation { .. } | Op::RadiationDone { .. } => Error::numerics_in(l, i, format!("box ({l}, {i}), M1: {e}")),
        Op::Metric { .. } | Op::Cells { .. } | Op::Begin { .. } | Op::Rates { .. } | Op::Fluxes { .. } | Op::Combine { .. } | Op::Band { .. } | Op::Edge { .. } | Op::Finish { .. } | Op::Recover { .. } => Error::in_box(l, i, e),
        _ => e.into(),
    }
}

#[cfg(all(test, feature = "emulate", not(feature = "hip")))]
mod hand;
