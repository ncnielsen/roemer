//! One launch of a fused RK4 stage on a brick of a block, and a block to time it with.

use super::cuts::{Brick, HALO};
use super::layout::{BoxAt, Spot};
use super::tree::place;
use super::{err, Card};
use crate::algebraic::{impose, Region};
use crate::device::{CudaSlice, CudaView, CudaViewMut, LaunchConfig, PushKernelArg};
use crate::{kernel_numbers, RkStage, BAND};
use roemer_core::spacetime::z4c::{Z4cParams, Z_ALPHA, Z_BETA, Z_CHI, Z_GT};

/// The equations of a run.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Equations {
    pub params: Z4cParams,
    pub eps_ko: f64,
}

impl Equations {
    pub fn new(p: &Z4cParams, eps_ko: f64) -> Self {
        Self { params: *p, eps_ko }
    }
}

impl Default for Equations {
    fn default() -> Self {
        Self::new(&Z4cParams::default(), 0.1)
    }
}

/// `Z4cGrid::end_step` at a block's own points of its state `u` (stored on `s.stored`), if the equations ask for it. Its halo
/// is filled from the owners before every stage, so it is left alone and nothing is exchanged for this.
pub(super) fn end_step(card: &Card, equations: &Equations, u: &mut CudaViewMut<f64>, s: &Spot) -> Result<(), String> {
    if !equations.params.impose_algebraic_constraints {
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

impl Numbers {
    /// Those of stage k (0 to 3) of a step by `dt`.
    pub fn of(equations: Equations, k: usize, dt: f64) -> Self {
        let (stage, c_out, c_acc) = [(RkStage::First, 0.5 * dt, 0.0), (RkStage::Middle, 0.5 * dt, 2.0), (RkStage::Middle, dt, 2.0), (RkStage::Last, dt / 6.0, 1.0)][k];
        Self { equations, stage, c_out, c_acc }
    }
}

/// An error if a stage at `points` of a box of `n` points per side would read outside `stored`, which no card reports: inside the box
/// the stencils reach [`HALO`] points; in its outer band (z4c.cu, `d1_axis`) 2, or the first or last five; with `newrad` a band point
/// also takes the rate at its nearest inner point. Axis by axis, so that it costs nothing beside a launch.
pub(super) fn reads_what_is_stored(stored: &Brick, points: &Brick, n: usize, newrad: bool) -> Result<(), String> {
    if points.points() == 0 {
        return Ok(());
    }
    let (inner, n_signed) = (BAND..n.saturating_sub(BAND), n as isize);
    let reach = |i: usize| {
        let i_signed = i as isize;
        let from = |i: isize| (i - HALO as isize, i + HALO as isize);
        if inner.contains(&i) {
            return from(i_signed);
        }
        let (lo, hi) = (0.max(i_signed - 2).min(n_signed - 5), (n_signed - 1).min(i_signed + 2).max(4));
        // (z4c.cu, `clamp_band`)
        let (a, b) = from(if i < BAND { BAND as isize } else { n_signed - BAND as isize - 1 });
        if newrad { (lo.min(a), hi.max(b)) } else { (lo, hi) }
    };
    for a in 0..3 {
        // what is read furthest down and up is read by one of the outermost points of the band or of the inside
        let ends = [points.lo[a], points.hi[a] - 1, BAND, n.saturating_sub(BAND + 1), n.saturating_sub(BAND)];
        for i in ends.into_iter().filter(|i| (points.lo[a]..points.hi[a]).contains(i)) {
            let (lo, hi) = reach(i);
            if lo < stored.lo[a] as isize || hi >= stored.hi[a] as isize {
                return Err(format!(
                    "a stage of a box of {n} points per side, at the points {:?} to {:?}, would read the points {lo} to {hi} of axis {a}, of which {} to {} are stored",
                    points.lo, points.hi.map(|h| h - 1), stored.lo[a], stored.hi[a] - 1
                ));
            }
        }
    }
    Ok(())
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
        reads_what_is_stored(self.stored, self.points, self.bx.n, self.newrad)?;
        let (n, band, nf) = (self.bx.n as i32, BAND as i32, self.nf as i32);
        let Equations { params, eps_ko } = &s.equations;
        let kn = kernel_numbers(params);
        let (newrad, st) = (self.newrad as i32, s.stage as i32);
        let place = [place(self.stored), place(self.points)];
        let stage = card.stages.get("z4c_rk4_block", params, *eps_ko, self.nf)?;
        let mut k = card.gpu.stream.launch_builder(&stage);
        k.arg(x).arg(y).arg(out).arg(acc).arg(w);
        for v in place.iter().flatten() {
            k.arg(v);
        }
        k.arg(&n).arg(&band).arg(&nf).arg(&self.bx.h).arg(eps_ko);
        k.arg(&kn[0]).arg(&kn[1]).arg(&kn[2]).arg(&kn[3]);
        k.arg(&newrad);
        k.arg(&st).arg(&s.c_out).arg(&s.c_acc);
        let cfg = LaunchConfig { grid_dim: (self.points.points().div_ceil(self.threads as usize) as u32, 1, 1), block_dim: (self.threads, 1, 1), shared_mem_bytes: 0 };
        unsafe { k.launch(cfg) }.map(|_| ()).map_err(err)
    }
}

/// `nf` fields of a cube of `n` points per side to time stages with: flat space and a shift, with a small wave in every field. Where a
/// field is constant its derivatives are exactly 0, and dividing a 0 takes a card longer than dividing any other number (a routine of
/// its own); without a shift the kernels skip the advection; with χ, the lapse or det γ̃ near 0 every group of threads computes the equations
/// twice (`z4c_point_exact`). None of this happens in a run.
pub(super) fn waves(nf: usize, n: usize) -> Vec<f64> {
    let npts = n.pow(3);
    let mut mean = vec![0.0; nf];
    [Z_CHI, Z_GT, Z_GT + 3, Z_GT + 5, Z_ALPHA].into_iter().for_each(|f| mean[f] = 1.0);
    mean[Z_BETA..Z_BETA + 3].copy_from_slice(&[0.01, -0.01, 0.005]);
    let mut state = Vec::with_capacity(nf * npts);
    for (f, mean) in mean.into_iter().enumerate() {
        let [x, y, z] = [0.31, 0.37, 0.43].map(|k| (0..n).map(|i| (k * i as f64 + f as f64).sin()).collect::<Vec<_>>());
        for x in x {
            for y in &y {
                state.extend(z.iter().map(|z| mean + 0.001 * x * y * z));
            }
        }
    }
    state
}

/// A block of [`waves`], to time stages with.
pub(super) struct Sample {
    /// All that is computed, and the points stored: these and a halo, or a whole box with its outer boundary.
    points: Brick,
    stored: Brick,
    bx: BoxAt,
    nf: usize,
    whole: bool,
    equations: Equations,
    x: CudaSlice<f64>,
    out: CudaSlice<f64>,
    acc: CudaSlice<f64>,
    w: CudaSlice<f64>,
}

impl Sample {
    /// Bytes on the card of a block of `side` points per side.
    pub fn bytes(nf: usize, side: usize) -> usize {
        8 * nf * (2 * (side + 2 * HALO).pow(3) + side.pow(3)) + 8
    }

    /// Bytes on the card of a whole box of `n` points per side.
    pub fn bytes_of_box(nf: usize, n: usize) -> usize {
        8 * (3 * nf + 1) * n.pow(3)
    }

    pub fn new(card: &Card, equations: &Equations, nf: usize, side: usize) -> Result<Self, String> {
        Self::with(card, equations, nf, side + 2 * HALO, HALO)
    }

    /// The coarsest level's kernel: a whole box, with the fall-off weights (NewRad) that run files have unless they say otherwise.
    pub fn of_box(card: &Card, equations: &Equations, nf: usize, n: usize) -> Result<Self, String> {
        Self::with(card, equations, nf, n, 0)
    }

    fn with(card: &Card, equations: &Equations, nf: usize, n: usize, halo: usize) -> Result<Self, String> {
        let (stored, points) = (Brick { lo: [0; 3], hi: [n; 3] }, Brick { lo: [halo; 3], hi: [n - halo; 3] });
        let bx = BoxAt { join: Default::default(), edges: Default::default(), n, h: 0.1, origin: [0.0; 3], parent: 0 };
        let (state, npts) = (waves(nf, n), n.pow(3));
        let (what, whole) = ("the timing of the cards", halo == 0);
        let w = if whole { card.numbers(&vec![0.5; npts], what)? } else { card.zeros(1, what)? };
        Ok(Self { points, stored, bx, nf, whole, equations: *equations, x: card.numbers(&state, what)?, out: card.zeros(nf * npts, what)?, acc: card.zeros(nf * points.points(), what)?, w })
    }

    /// One stage, in groups of `threads`.
    pub fn launch(&mut self, card: &Card, threads: u32) -> Result<(), String> {
        self.launch_part(card, threads, self.points.size()[0])
    }

    /// One stage of `side` points per side of the block only.
    pub fn launch_part(&mut self, card: &Card, threads: u32, side: usize) -> Result<(), String> {
        let numbers = Numbers { equations: self.equations, stage: RkStage::Middle, c_out: 1e-9, c_acc: 0.0 };
        let points = Brick { lo: self.points.lo, hi: self.points.lo.map(|v| v + side) };
        let launch = Launch { stored: &self.stored, points: &points, bx: &self.bx, nf: self.nf, newrad: self.whole, threads };
        let x = self.x.as_view();
        launch.run(card, &numbers, &x, &x, &mut self.out.as_view_mut(), &mut self.acc.as_view_mut(), &self.w.as_view())
    }
}

/// Seconds per stage of a block of `side` points per side, over `repeats` stages after one that is not counted.
#[cfg(test)]
pub(super) fn time_block(card: &Card, nf: usize, side: usize, threads: u32, repeats: usize) -> Result<f64, String> {
    let mut sample = Sample::new(card, &Equations::default(), nf, side)?;
    sample.launch(card, threads)?;
    card.synchronize()?;
    let start = std::time::Instant::now();
    (0..repeats).try_for_each(|_| sample.launch(card, threads))?;
    card.synchronize()?;
    Ok(start.elapsed().as_secs_f64() / repeats as f64)
}

#[cfg(test)]
mod tests {
    use super::*;
    use roemer_core::spacetime::z4c::{Z_GAM, Z_KHAT, Z_THETA};

    /// A card divides in line only if the numerator is larger than this (read from the machine code of the kernels, NVIDIA's compiler).
    const IN_LINE: f64 = 2.004168360008973e-292;

    /// Of the 180 divisions per point for the derivatives and the advection as the equations have them (the printed kernels replace most by products), how many call the separate routine: the mean over
    /// all groups of 32 threads, where one thread's call holds up the group. `u`: a cube of `n` points per side, of which `points` are computed.
    fn slow_divisions(u: &[f64], n: usize, points: &Brick) -> f64 {
        use rayon::prelude::*;
        let (npts, stride) = (n.pow(3), [n * n, n, 1]);
        let first: Vec<usize> = [Z_CHI, Z_KHAT, Z_THETA, Z_ALPHA].into_iter().chain(Z_GT..Z_GT + 6).chain(Z_GAM..Z_GAM + 3).chain(Z_BETA..Z_BETA + 3).collect();
        let second: Vec<usize> = [Z_CHI, Z_ALPHA].into_iter().chain(Z_GT..Z_GT + 6).chain(Z_BETA..Z_BETA + 3).collect();
        let at: Vec<usize> = points.iter().map(|[x, y, z]| (x * n + y) * n + z).collect();
        let w = [1.0, -8.0, 0.0, 8.0, -1.0];
        let slow = |p: usize, out: &mut [bool; 180]| {
            let mut k = 0;
            let mut add = |v: f64| {
                out[k] |= v.abs() < IN_LINE;
                k += 1;
            };
            for (a, s) in stride.into_iter().enumerate() {
                for f in &first {
                    let v = |i: isize| u[(f * npts + p).wrapping_add_signed(i * s as isize)];
                    add(-v(2) + 8.0 * v(1) - 8.0 * v(-1) + v(-2));
                }
                for (b, t) in stride.into_iter().enumerate().skip(a) {
                    for f in &second {
                        let v = |i: isize, j: isize| u[(f * npts + p).wrapping_add_signed(i * s as isize + j * t as isize)];
                        add(if a == b {
                            -v(2, 0) + 16.0 * v(1, 0) - 30.0 * v(0, 0) + 16.0 * v(-1, 0) - v(-2, 0)
                        } else {
                            let mut sum = 0.0;
                            for (i, wi) in w.iter().enumerate().filter(|w| *w.1 != 0.0) {
                                for (j, wj) in w.iter().enumerate().filter(|w| *w.1 != 0.0) {
                                    sum += wi * wj * v(i as isize - 2, j as isize - 2);
                                }
                            }
                            sum
                        });
                    }
                }
                // (without a shift the kernel skips these)
                if (0..3).all(|b| u[(Z_BETA + b) * npts + p] == 0.0) {
                    continue;
                }
                let beta = u[(Z_BETA + a) * npts + p];
                for f in 0..22 {
                    let d = if beta >= 0.0 { 1 } else { -1 };
                    let v = |i: isize| u[(f * npts + p).wrapping_add_signed(d * i * s as isize)];
                    add(-3.0 * v(-1) - 10.0 * v(0) + 18.0 * v(1) - 6.0 * v(2) + v(3));
                }
            }
        };
        let groups = at.len().div_ceil(32);
        let all = at.par_chunks(32).map(|g| {
            let mut out = [false; 180];
            g.iter().for_each(|p| slow(*p, &mut out));
            out.iter().filter(|o| **o).count()
        }).sum::<usize>();
        all as f64 / groups as f64
    }

    /// Whether a launch is refused, against the stencils of each of its points as the kernels have them.
    #[test]
    fn a_stage_that_reads_outside_its_block_is_refused() {
        // the points on one axis that point i of n reads
        let read = |i: isize, n: isize, newrad: bool| -> Vec<isize> {
            let near = |i: isize, r: isize| (i - r..=i + r).collect::<Vec<_>>();
            let b = BAND as isize;
            if i >= b && i < n - b {
                return near(i, 3);
            }
            let mut all = if i < 2 { (0..5).collect() } else if i >= n - 2 { (n - 5..n).collect() } else { near(i, 2) };
            if newrad {
                all.extend(near(if i < b { b } else { n - b - 1 }, 3));
            }
            all
        };
        let (mut refused, mut taken) = (0, 0);
        for n in 1..=14usize {
            for (from, to) in (0..n).flat_map(|a| (a + 1..=n).map(move |b| (a, b))) {
                for (first, end) in (0..=from).flat_map(|a| (to..=n).map(move |b| (a, b))) {
                    for newrad in [false, true] {
                        let fits = (from..to).all(|i| read(i as isize, n as isize, newrad).into_iter().all(|j| j >= first as isize && j < end as isize));
                        // on each axis alone, the others whole
                        for a in 0..3 {
                            let brick = |lo, hi| {
                                let mut b = Brick { lo: [10; 3], hi: [11; 3] };
                                (b.lo[a], b.hi[a]) = (lo, hi);
                                b
                            };
                            if n < 14 && a > 0 {
                                continue;
                            }
                            let (mut stored, mut points) = (brick(first, end), brick(from, to));
                            for other in (0..3).filter(|o| *o != a) {
                                // (as this axis, or a box of 14 points, all of it stored)
                                (stored.lo[other], stored.hi[other]) = if n < 14 { (first, end) } else { (0, 14) };
                                (points.lo[other], points.hi[other]) = if n < 14 { (from, to) } else { (0, 14) };
                            }
                            let found = reads_what_is_stored(&stored, &points, n, newrad);
                            assert_eq!(found.is_ok(), fits, "{n} points, {from}..{to} of {first}..{end}, newrad {newrad}: {found:?}");
                            if fits { taken += 1 } else { refused += 1 }
                        }
                    }
                }
            }
        }
        println!("{taken} launches taken, {refused} refused, as their points say");
        assert!(taken > 1000 && refused > 1000);
        // every block of every cut there can be
        use crate::multi::cuts::{Cuts, MIN_POINTS};
        for n in 7..=70 {
            for k in 1..=Cuts::most(n) {
                for own in Cuts::in_pieces(n, [k; 3]).blocks() {
                    let stored = Brick { lo: own.lo.map(|v| v.saturating_sub(HALO)), hi: own.hi.map(|v| (v + HALO).min(n)) };
                    reads_what_is_stored(&stored, &own, n, true).unwrap();
                }
            }
        }
        assert!(MIN_POINTS > 2 * BAND);
    }

    /// The box whose inner point's stencils end outside it, and the smallest that holds them; and what is launched before a run.
    #[test]
    fn a_box_too_small_for_its_stencils_is_refused_by_name() {
        if !crate::gpu_available() {
            return;
        }
        let cards = crate::multi::BlockedTree::ready(crate::multi::tests::open(1).unwrap(), &crate::default_z4c_source(), 0).unwrap();
        let card = cards.iter().next().unwrap();
        // (22, or 28 with the Maxwell field of these kernels: with another number its rates would be written past their place)
        for nf in [22, 28] {
            let equations = &Equations::default();
            let e = Sample::of_box(card, equations, nf, 6).unwrap().launch(card, 128).unwrap_err();
            println!("{e}");
            assert!(e.contains("a box of 6 points per side") && e.contains("0 to 5 are stored"), "{e}");
            Sample::of_box(card, equations, nf, 7).unwrap().launch(card, 128).unwrap();
            Sample::new(card, equations, nf, 1).unwrap().launch(card, 128).unwrap();
            crate::multi::measure::first_launches(card, equations, nf).unwrap();
        }
        card.synchronize().unwrap();
    }

    /// The timed blocks run what a step runs: the program that a step takes from the cache, without one of their own, and like a run's points none
    /// of theirs computes the equations a second time. (In 0.17's first version all groups of the timed block did, and the predictions were twice
    /// the measured steps.)
    #[test]
    fn the_timed_blocks_take_the_path_of_a_step() {
        use super::super::planner::tests::card_boxes;
        if !crate::gpu_available() {
            return;
        }
        let (p, eps) = (Z4cParams::default(), 0.1);
        let source = crate::multi::blocks_source(&crate::default_z4c_source());
        for (name, mut tree) in card_boxes(true) {
            let mut b = crate::multi::BlockedTree::on(&tree, crate::multi::tests::open(1).unwrap(), Default::default(), None, None).unwrap();
            assert_eq!(b.cards.iter().next().unwrap().stages.count("z4c_rk4_block"), 1, "{name}: timed");
            b.step(1e-3, &p, eps).unwrap();
            assert_eq!(b.cards.iter().next().unwrap().stages.count("z4c_rk4_block"), 1, "{name}: a step takes another program than the timing");
            // the same program, which gives 1 instead of every rate where it computes the point again
            let card = b.cards.iter().next().unwrap();
            let text = crate::stages::program(&source, "z4c_rk4_block", &p, eps, 22);
            let rates = "for (int f = 0; f < 22; f++) rv_out[f] = rv[f];";
            assert_eq!(text.matches(rates).count(), 1);
            card.stages.put("z4c_rk4_block", &p, eps, 22, &text.replace(rates, "for (int f = 0; f < 22; f++) rv_out[f] = outside != 0;"));
            let again = |sample: &mut Sample, state: &[f64], n: usize| {
                sample.launch(card, 128).unwrap();
                let out = card.gpu.stream.clone_dtoh(&sample.out).unwrap();
                let at = |i: usize| ((i / (n * n)), (i / n) % n, i % n);
                let inside = |i: usize| [at(i).0, at(i).1, at(i).2].iter().all(|v| (HALO..n - HALO).contains(v));
                (0..n.pow(3)).filter(|i| inside(*i) && out[*i] - state[*i] > 5e-10).count()
            };
            for side in [12, 27] {
                let n = side + 2 * HALO;
                let mut sample = Sample::new(card, &Equations::new(&p, eps), 22, side).unwrap();
                assert_eq!(again(&mut sample, &waves(22, n), n), 0, "the timed block of {side}³");
                // (that it is noticed: the same waves about 0)
                let zero: Vec<f64> = waves(22, n).chunks(n.pow(3)).flat_map(|f| f.iter().map(|v| v - f[0].round()).collect::<Vec<_>>()).collect();
                sample.x = card.numbers(&zero, "test").unwrap();
                let found = again(&mut sample, &zero, n);
                println!("{side}³ of waves about 0: {found} of {} points compute the equations again", side.pow(3));
                assert!(found > 0);
            }
            tree.step(1e-3, &p, eps);
            for g in tree.levels.iter().flatten().map(|b| &b.grid).filter(|g| g.n() > 2 * HALO) {
                let (n, raw) = (g.n(), g.raw());
                let state: Vec<f64> = (0..22).flat_map(|f| raw.iter().skip(f).step_by(22).copied()).collect();
                let mut sample = Sample::new(card, &Equations::new(&p, eps), 22, n - 2 * HALO).unwrap();
                sample.x = card.numbers(&state, "test").unwrap();
                assert_eq!(again(&mut sample, &state, n), 0, "{name}: a box of the run");
            }
        }
    }

    /// Q-b: the timed blocks divide as a run does, and flat space does not.
    #[test]
    fn the_timed_blocks_divide_no_zeros() {
        let inner = |n: usize| Brick { lo: [HALO; 3], hi: [n - HALO; 3] };
        for n in [30, 45, 65, 70] {
            let slow = slow_divisions(&waves(22, n), n, &inner(n));
            println!("Q-b: waves, {n}³ stored: {slow:.4} of 180 divisions per point call the separate routine");
            assert!(slow < 1.0, "{n}: {slow}");
        }
        for shift in [0.0, 0.01] {
            let flat: Vec<f64> = waves(22, 15).chunks(15 * 15 * 15).enumerate().flat_map(|(f, v)| vec![if f < Z_BETA { v[0].round() } else { shift }; v.len()]).collect();
            let slow = slow_divisions(&flat, 15, &inner(15));
            println!("Q-b: flat space with a shift of {shift}: {slow:.1} of 180");
            assert!(slow > 100.0, "{slow}");
        }
    }

    /// Q-b: the same count for the boxes of the planner's test on real cards, at the start and after a step.
    #[test]
    #[ignore = "a count on the processor, about an hour with two threads"]
    fn how_the_boxes_of_the_card_test_divide() {
        use super::super::planner::tests::card_boxes;
        // (the uniform boxes first: a step of the others takes the processor much longer)
        let mut boxes = card_boxes(false);
        boxes.rotate_left(2);
        for (name, mut t) in boxes {
            for step in 0..2 {
                if step > 0 {
                    t.step(1e-3, &Z4cParams::default(), 0.1);
                }
                let of = |l: usize| {
                    let b = &t.levels[l][0].grid;
                    let n = b.n();
                    slow_divisions(b.raw(), n, &Brick { lo: [HALO; 3], hi: [n - HALO; 3] })
                };
                println!("Q-b: {name}, after {step} steps, by level: {:.1?}", (0..t.levels.len()).map(of).collect::<Vec<_>>());
            }
        }
    }
}
