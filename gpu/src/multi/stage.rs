//! One launch of a fused RK4 stage on a brick of a block, and a block to time it with.

use super::cuts::{Brick, HALO};
use super::layout::{BoxAt, Spot};
use super::tree::place;
use super::{err, Card};
use crate::algebraic::{impose, Region};
use crate::device::{CudaSlice, CudaView, CudaViewMut, LaunchConfig, PushKernelArg};
use crate::{gauge_flags, kernel_numbers, RkStage, BAND};
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

/// The equations' parameters as the kernels take them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Equations {
    pub flags: [i32; 3],
    pub numbers: [f64; 4],
    pub eps_ko: f64,
    /// det γ̃ = 1 and tr Ã = 0 after every step ([`end_step`]).
    pub impose: bool,
}

impl Equations {
    pub fn new(p: &Z4cParams, eps_ko: f64) -> Self {
        Self { flags: gauge_flags(p), numbers: kernel_numbers(p), eps_ko, impose: p.impose_algebraic_constraints }
    }
}

/// `Z4cGrid::end_step` at a block's own points of its state `u` (stored on `s.stored`), if the equations ask for it. Its halo
/// is filled from the owners before every stage, so it is left alone and nothing is exchanged for this.
pub(super) fn end_step(card: &Card, equations: &Equations, u: &mut CudaViewMut<f64>, s: &Spot) -> Result<(), String> {
    if !equations.impose {
        return Ok(());
    }
    let stored = s.stored.size();
    let own = Region { first: s.stored.index(s.own.lo), across: [stored[1], stored[2]], points: s.stored.points(), size: s.own.size() };
    impose(&card.gpu.stream, &card.impose, u, own)
}

/// The numbers of a stage that are the same for every block.
pub(super) struct Numbers {
    pub equations: Equations,
    pub stage: RkStage,
    pub c_out: f64,
    pub c_acc: f64,
}

/// Where a launch computes: `points` of a block that stores `stored` of box `bx`, in groups of `threads`.
pub(super) struct Launch<'a> {
    pub stored: &'a Brick,
    pub points: &'a Brick,
    pub bx: &'a BoxAt,
    pub nf: usize,
    pub newrad: bool,
    pub threads: u32,
}

impl Launch<'_> {
    /// From the stage state x and the step's start state y to `out`; `acc` and the NewRad weights `w` hold `points` only.
    #[allow(clippy::too_many_arguments)]
    pub fn run(&self, card: &Card, s: &Numbers, x: &CudaView<f64>, y: &CudaView<f64>, out: &mut CudaViewMut<f64>, acc: &mut CudaViewMut<f64>, w: &CudaView<f64>) -> Result<(), String> {
        let (n, band, nf) = (self.bx.n as i32, BAND as i32, self.nf as i32);
        let Equations { flags, numbers: kn, eps_ko, .. } = &s.equations;
        let (newrad, st) = (self.newrad as i32, s.stage as i32);
        let place = [place(self.stored), place(self.points)];
        let inner = *self.points == self.points.common(&self.bx.interior());
        let mut k = card.gpu.stream.launch_builder(if inner { &card.stage_inner } else { &card.stage });
        k.arg(x).arg(y).arg(out).arg(acc).arg(w);
        for v in place.iter().flatten() {
            k.arg(v);
        }
        k.arg(&n).arg(&band).arg(&nf).arg(&self.bx.h).arg(eps_ko);
        k.arg(&kn[0]).arg(&kn[1]).arg(&kn[2]).arg(&kn[3]);
        k.arg(&flags[0]).arg(&flags[1]).arg(&flags[2]).arg(&newrad);
        k.arg(&st).arg(&s.c_out).arg(&s.c_acc);
        let cfg = LaunchConfig { grid_dim: (self.points.points().div_ceil(self.threads as usize) as u32, 1, 1), block_dim: (self.threads, 1, 1), shared_mem_bytes: 0 };
        unsafe { k.launch(cfg) }.map(|_| ()).map_err(err)
    }
}

/// One block of `side` points per side in flat space, to time its stage.
pub(super) struct Flat {
    points: Brick,
    stored: Brick,
    bx: BoxAt,
    nf: usize,
    x: CudaSlice<f64>,
    out: CudaSlice<f64>,
    acc: CudaSlice<f64>,
    w: CudaSlice<f64>,
}

impl Flat {
    /// Bytes on the card.
    pub fn bytes(nf: usize, side: usize) -> usize {
        8 * nf * (2 * (side + 2 * HALO).pow(3) + side.pow(3)) + 8
    }

    pub fn new(card: &Card, nf: usize, side: usize) -> Result<Self, String> {
        let n = side + 2 * HALO;
        let (stored, points) = (Brick { lo: [0; 3], hi: [n; 3] }, Brick { lo: [HALO; 3], hi: [n - HALO; 3] });
        let bx = BoxAt { n, h: 0.1, origin: [0.0; 3], parent: 0 };
        // (every point of flat space is the same)
        let flat = Z4cGrid::new(2 * HALO + 1, bx.h, Z4cBoundary::Sommerfeld);
        let (fields, npts) = (flat.raw().len() / flat.n().pow(3), n.pow(3));
        let mut state = vec![0.0; nf * npts];
        for (f, v) in flat.raw()[..fields].iter().enumerate() {
            state[f * npts..(f + 1) * npts].fill(*v);
        }
        let what = "the timing of the cards";
        Ok(Self { points, stored, bx, nf, x: card.numbers(&state, what)?, out: card.zeros(nf * npts, what)?, acc: card.zeros(nf * points.points(), what)?, w: card.zeros(1, what)? })
    }

    /// One stage, in groups of `threads`.
    pub fn launch(&mut self, card: &Card, threads: u32) -> Result<(), String> {
        let numbers = Numbers { equations: Equations::new(&Z4cParams::default(), 0.1), stage: RkStage::Middle, c_out: 1e-9, c_acc: 0.0 };
        let launch = Launch { stored: &self.stored, points: &self.points, bx: &self.bx, nf: self.nf, newrad: false, threads };
        let x = self.x.as_view();
        launch.run(card, &numbers, &x, &x, &mut self.out.as_view_mut(), &mut self.acc.as_view_mut(), &self.w.as_view())
    }
}

/// Seconds per stage of a block of `side` points per side in flat space, over `repeats` stages after one that is not counted.
#[cfg(test)]
pub(super) fn time_block(card: &Card, nf: usize, side: usize, threads: u32, repeats: usize) -> Result<f64, String> {
    let mut flat = Flat::new(card, nf, side)?;
    flat.launch(card, threads)?;
    card.synchronize()?;
    let start = std::time::Instant::now();
    (0..repeats).try_for_each(|_| flat.launch(card, threads))?;
    card.synchronize()?;
    Ok(start.elapsed().as_secs_f64() / repeats as f64)
}
