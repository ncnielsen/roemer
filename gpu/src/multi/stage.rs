//! One launch of a fused RK4 stage on a brick of a block, and the cards' speeds timed with it.

use super::cuts::{Brick, HALO};
use super::layout::BoxAt;
use super::tree::place;
use super::{err, Card};
use crate::device::{CudaView, CudaViewMut, LaunchConfig, PushKernelArg};
use crate::{gauge_flags, kernel_numbers, RkStage, BAND};
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::time::Instant;

/// The equations' parameters as the kernels take them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct Equations {
    pub flags: [i32; 3],
    pub numbers: [f64; 4],
    pub eps_ko: f64,
}

impl Equations {
    pub fn new(p: &Z4cParams, eps_ko: f64) -> Self {
        Self { flags: gauge_flags(p), numbers: kernel_numbers(p), eps_ko }
    }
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
        let Equations { flags, numbers: kn, eps_ko } = &s.equations;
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

/// Seconds per stage of a block of `side` points per side in flat space, over `repeats` stages after one that is not counted.
pub(super) fn time_block(card: &Card, nf: usize, side: usize, threads: u32, repeats: usize) -> Result<f64, String> {
    let n = side + 2 * HALO;
    let (stored, points) = (Brick { lo: [0; 3], hi: [n; 3] }, Brick { lo: [HALO; 3], hi: [n - HALO; 3] });
    let bx = BoxAt { n, h: 0.1, origin: [0.0; 3], parent: 0 };
    let flat = Z4cGrid::new(n, bx.h, Z4cBoundary::Sommerfeld);
    let (fields, npts) = (flat.raw().len() / n.pow(3), n.pow(3));
    let mut state = vec![0.0; nf * npts];
    for (i, v) in flat.raw().iter().enumerate() {
        state[i % fields * npts + i / fields] = *v;
    }
    let what = "the timing of the cards";
    let (x, mut out) = (card.numbers(&state, what)?, card.zeros(nf * npts, what)?);
    let (mut acc, w) = (card.zeros(nf * points.points(), what)?, card.zeros(1, what)?);
    let numbers = Numbers { equations: Equations::new(&Z4cParams::default(), 0.1), stage: RkStage::Middle, c_out: 1e-9, c_acc: 0.0 };
    let launch = Launch { stored: &stored, points: &points, bx: &bx, nf, newrad: false, threads };
    let mut start = Instant::now();
    for k in 0..=repeats {
        launch.run(card, &numbers, &x.as_view(), &x.as_view(), &mut out.as_view_mut(), &mut acc.as_view_mut(), &w.as_view())?;
        if k == 0 {
            card.synchronize()?;
            start = Instant::now();
        }
    }
    card.synchronize()?;
    Ok(start.elapsed().as_secs_f64() / repeats as f64)
}

/// Seconds per stage of one block, by which the cards' speeds are compared.
pub(super) fn timed(card: &Card, nf: usize) -> Result<f64, String> {
    time_block(card, nf, 64, 128, 20)
}

/// The cards' speeds, the fastest 1, from their seconds.
pub(super) fn speeds(times: &[f64]) -> Vec<f64> {
    let fastest = times.iter().copied().fold(f64::INFINITY, f64::min);
    times.iter().map(|t| fastest / t).collect()
}

/// The speeds of these cards of one computer: timed unless they are the same.
pub(super) fn measured(cards: &[Card]) -> Result<Vec<f64>, String> {
    if cards.iter().all(|c| c.name == cards[0].name) {
        return Ok(vec![1.0; cards.len()]);
    }
    Ok(speeds(&cards.iter().map(|c| timed(c, Z4C_FIELDS)).collect::<Result<Vec<_>, _>>()?))
}
