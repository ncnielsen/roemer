//! [`SweptPeriodic`]: a periodic box (a universe, or a vacuum grid) that waits in main memory and goes through the card in windows. It
//! steps as [`crate::cosmology::GpuPeriodic`], computationally equivalent to it and to the processor.
//!
//! Along x the sweep goes on past the end of the box: plane x holds the points x mod n, and the first planes come a second time, from a copy
//! made before the step, since the new state is already over them by then. Across y and z the arrays have [`GHOST`] layers, filled from the
//! opposite side on the card.

use super::super::bricks::{self, Place};
use super::super::cuts::Brick;
use super::super::periodic::{kernels_source, Background, Kernels, Launch};
use super::super::stage::{Equations, Numbers};
use super::super::{bytes, Card};
use super::lane::{slab, Lane, Part, EVEN, ODD, START};
use super::plan::{Ask, PeriodicPlan, Takes};
use super::windows::{Planes, WRAP};
use super::{Fault, Moved};
use crate::algebraic::{impose, Region};
use crate::cosmology::GHOST;
use crate::device::{CudaSlice, CudaViewMut};
use crate::{transpose_to_point_major, Gpu, Pinned};
use rayon::prelude::*;
use roemer_core::mesh::refinement_tree::RefinedTree;
use roemer_core::mesh::step::NODES;
use roemer_core::run::runner::RefinedStepper;
use roemer_core::spacetime::cosmology::{CosmoEvolver, CosmoGauge, CosmoStepper, COSMO_FIELDS};
use roemer_core::spacetime::z4c::{Z4cParams, Z4C_FIELDS};

pub struct SweptPeriodic {
    /// The time, for the vacuum grid of a run file.
    pub t: f64,
    h: f64,
    nf: usize,
    equations: Equations,
    /// What the cosmological lapse follows; None: vacuum.
    gauge: Option<CosmoGauge>,
    card: Card,
    kernels: Kernels,
    plan: PeriodicPlan,
    lane: Lane,
    q: CudaSlice<f64>,
    /// The state, field-major; and its first planes before the step.
    u: Pinned,
    first: Pinned,
}

/// `planes` of the sweep as planes of a box of `n`: first plane, how many.
fn around(planes: Planes, n: usize) -> Vec<(usize, usize)> {
    let (mut parts, mut x) = (Vec::new(), planes.lo);
    while x < planes.hi {
        let count = (n - x % n).min(planes.hi - x);
        parts.push((x % n, count));
        x += count;
    }
    parts
}

impl SweptPeriodic {
    /// A universe.
    pub fn cosmology(ev: &CosmoEvolver, gpu: Gpu, ask: &Ask) -> Result<Self, String> {
        if ev.exterior.is_some() {
            return Err("the GPU has no FLRW exterior yet (CosmoEvolver::exterior): run on the processor".into());
        }
        Self::new(ev.grid.dims()[0], ev.grid.h(), COSMO_FIELDS, ev.grid.raw(), Equations::new(&ev.params, ev.eps_ko), Some(ev.gauge), gpu, ask)
    }

    /// The periodic vacuum grid that `r` is; it gets its equations with every step.
    pub fn vacuum(r: &RefinedTree, gpu: Gpu, ask: &Ask) -> Result<Self, String> {
        let g = &r.levels[0][0].grid;
        if r.levels.len() != 1 || r.levels[0].len() != 1 {
            return Err("[boundary] kind = \"periodic\" is for one grid without refinement".into());
        }
        if g.matter().is_some() {
            return Err(super::PERIODIC_MATTER.into());
        }
        let mut me = Self::new(g.n(), g.h(), Z4C_FIELDS, g.raw(), Equations::default(), None, gpu, ask)?;
        me.t = r.t;
        Ok(me)
    }

    #[allow(clippy::too_many_arguments)]
    fn new(n: usize, h: f64, nf: usize, data: &[f64], equations: Equations, gauge: Option<CosmoGauge>, gpu: Gpu, ask: &Ask) -> Result<Self, String> {
        if n < GHOST {
            return Err(format!("a periodic box needs at least {GHOST} points per side, not {n}"));
        }
        let plan = PeriodicPlan::new(n, nf, ask)?;
        let (card, kernels) = Kernels::on(gpu, &kernels_source())?;
        let (lane, q) = (Lane::new(&card, plan.sizes)?, card.zeros(plan.primitives, "the primitives")?);
        let (u, first) = (Pinned::new(&card.gpu, nf * n.pow(3))?, Pinned::new(&card.gpu, nf * WRAP * n * n)?);
        let mut me = Self { t: 0.0, h, nf, equations, gauge, card, kernels, plan, lane, q, u, first };
        me.fill(data);
        Ok(me)
    }

    fn fill(&mut self, data: &[f64]) {
        let nf = self.nf;
        self.u.as_mut().par_chunks_mut(self.plan.n.pow(3)).enumerate().for_each(|(f, field)| field.iter_mut().enumerate().for_each(|(p, v)| *v = data[p * nf + f]));
    }

    /// What it takes, as `roemer check` tells it.
    pub fn takes(&self) -> Takes {
        self.plan.takes
    }

    /// Bytes that its steps have moved so far.
    pub fn moved(&self) -> Moved {
        self.lane.moved
    }

    /// Bytes of all its arrays on the card.
    pub fn held(&self) -> u64 {
        self.lane.held() + bytes(&self.q)
    }

    #[cfg(test)]
    pub(super) fn fault(&mut self, fault: Fault) {
        self.lane.fault = fault;
    }

    /// One classical RK4 step from time τ, as `GpuPeriodic::step`.
    pub fn advance(&mut self, dt: f64, tau: f64) -> Result<(), String> {
        let (n, nf, width, fluid) = (self.plan.n, self.nf, self.plan.n + 2 * GHOST, self.nf > Z4C_FIELDS);
        let Self { card, kernels, plan, lane, q, u, first, gauge, equations, h, .. } = self;
        let at = |tau: f64| gauge.map_or(Background::default(), |g| Background { lapse: g.lapse_coefficients(tau), floor: g.chi_floor(tau) });
        // (the last step has been waited for)
        first.as_mut().par_chunks_mut(WRAP * n * n).zip(u.as_ref().par_chunks(n.pow(3))).for_each(|(first, u)| {
            first.chunks_mut(n * n).enumerate().for_each(|(x, plane)| plane.copy_from_slice(&u[x % n * n * n..][..n * n]));
        });
        // the points that are not halos, of these planes
        let own = |p: Planes| Brick { lo: [p.lo, GHOST, GHOST], hi: [p.hi, GHOST + n, GHOST + n] };
        let mut before = None;
        for (w, window) in plan.windows.iter().enumerate() {
            let (stored, load) = (slab(window.stored, width), window.load);
            {
                let (end, late) = (Planes::new(load.lo.max(n), load.hi), lane.fault == Fault::WrappedLate);
                let mut parts = Vec::new();
                if load.lo < n {
                    parts.push(Part { home: u.as_ref(), of: n, first: load.lo, count: load.hi.min(n) - load.lo });
                }
                if !end.is_empty() && !late {
                    parts.push(Part { home: first.as_ref(), of: WRAP, first: end.lo - n, count: end.len() });
                }
                if late {
                    parts.extend(around(end, n).into_iter().map(|(first, count)| Part { home: u.as_ref(), of: n, first, count }));
                }
                lane.bring(card, w, &parts, n, nf)?;
            }
            if let Some(before) = before {
                lane.shift(card, before, window, width, nf)?;
            }
            lane.unpack(card, w, &stored, own(load), nf)?;
            lane.taken(card, w)?;
            halos(card, lane, START, &stored, load, n, nf)?;
            for (k, planes) in window.stages.iter().enumerate().filter(|(_, p)| !p.is_empty()) {
                let background = at(tau + NODES[k] * dt);
                let piece = own(*planes);
                if k > 0 {
                    lane.sums(card, &stored, &piece, nf, false)?;
                }
                let (x, y, mut out, mut sums) = lane.of_stage(k);
                if fluid {
                    let read = slab(Planes::new(planes.lo - GHOST, planes.hi + GHOST), width);
                    kernels.primitives(card, &x, &mut q.as_view_mut(), &stored, &read, background.floor)?;
                }
                // (the kernel asks for the number of planes only to find the faces, which this box has not)
                let launch = Launch { numbers: &Numbers::of(*equations, k, dt), stored: &stored, piece: &piece, n: n + WRAP, nf, h: *h, lapse: gauge.map(|_| background.lapse), floor: background.floor };
                launch.run(card, &x, &y, &mut out, &mut sums, &q.as_view())?;
                if k < 3 {
                    lane.sums(card, &stored, &piece, nf, true)?;
                    halos(card, lane, if k == 1 { EVEN } else { ODD }, &stored, *planes, n, nf)?;
                }
            }
            before = Some(window);
            if window.save().is_empty() {
                continue;
            }
            let save = own(window.save());
            if equations.params.impose_algebraic_constraints {
                let region = Region { first: stored.index(save.lo), across: [width; 2], points: stored.points(), size: save.size() };
                impose(&card.gpu.stream, &card.impose, &mut lane.arrays[EVEN].as_view_mut(), region)?;
            }
            lane.send(card, w, &stored, save, u.as_mut(), &around(window.save(), n), n, nf)?;
        }
        lane.through()?;
        lane.synchronize(card)
    }

    /// The state, point-major on the n³ box.
    pub fn download(&self, out: &mut [f64]) {
        transpose_to_point_major(self.u.as_ref(), self.nf, out);
    }
}

/// Fill the layers across y and z of `planes` of the array `a` from the opposite side.
fn halos(card: &Card, lane: &mut Lane, a: usize, stored: &Brick, planes: Planes, n: usize, nf: usize) -> Result<(), String> {
    let (first, end) = (GHOST, n + GHOST);
    // y first, between the layers across z; then z, over all of y
    for axis in [1, 2] {
        for (to, from) in [(0, n), (end, first)] {
            let (mut size, mut there) = ([planes.len(), n, n], [planes.lo, first, first]);
            (size[axis], there[axis]) = (GHOST, to);
            if axis == 2 {
                (size[1], there[1]) = (n + 2 * GHOST, 0);
            }
            let mut here = there;
            here[axis] = from;
            let Lane { arrays, dense, .. } = lane;
            bricks::launch(card, &mut dense.as_view_mut(), Place::dense(size), &arrays[a].as_view(), Place::stored(stored, here), size, nf)?;
            let mut out: CudaViewMut<f64> = arrays[a].as_view_mut();
            bricks::launch(card, &mut out, Place::stored(stored, there), &dense.as_view(), Place::dense(size), size, nf)?;
        }
    }
    Ok(())
}

impl CosmoStepper for SweptPeriodic {
    fn step(&mut self, dt: f64, tau: f64) -> Result<(), String> {
        self.advance(dt, tau)
    }
    fn download_into(&mut self, ev: &mut CosmoEvolver) -> Result<(), String> {
        self.download(ev.grid.raw_mut());
        Ok(())
    }
    fn describe(&self) -> Option<String> {
        Some(self.plan.describe())
    }
}

impl RefinedStepper for SweptPeriodic {
    fn describe(&self) -> Option<String> {
        Some(self.plan.describe())
    }
    fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> roemer_core::Result<()> {
        self.equations = Equations::new(params, eps_ko);
        self.advance(dt, self.t)?;
        self.t += dt;
        Ok(())
    }
    fn download_into(&mut self, r: &mut RefinedTree) -> roemer_core::Result<()> {
        self.download(r.levels[0][0].grid.raw_mut());
        r.set_older(0, 0, None);
        r.t = self.t;
        Ok(())
    }
    fn download_level(&mut self, l: usize, r: &mut RefinedTree) -> roemer_core::Result<()> {
        self.download(r.levels[l][0].grid.raw_mut());
        Ok(())
    }
    fn download_shift(&mut self, r: &mut RefinedTree) -> roemer_core::Result<()> {
        self.download_level(0, r)
    }
    fn upload_from(&mut self, r: &RefinedTree) -> roemer_core::Result<()> {
        self.fill(r.levels[0][0].grid.raw());
        self.t = r.t;
        Ok(())
    }
}

impl Drop for SweptPeriodic {
    fn drop(&mut self) {
        // (main memory that a copy uses must not go before the copy is done)
        let _ = self.lane.synchronize(&self.card);
    }
}
