//! Mesh refinement on the GPU: [`GpuRefined`] evolves the levels of a
//! `numerical_relativity::mesh::refinement::Refined` hierarchy on the graphics card, computationally equivalent to the
//! processor (identical to the last bit; kernels in `refine.cu`).
//!
//! Every level is a [`GpuZ4c`] on one stream, sharing the compiled Z4c kernels: level 0 with its outer
//! (Sommerfeld/NewRad) boundary, finer levels with the interior right-hand side only (their band is
//! prescribed: filled from the parent). Berger–Oliger with RK4 as on the processor: a level takes two
//! steps per parent step, its band refilled at every stage by 4th-order Lagrange interpolation in space
//! (the weights computed on the host by `sphere::axis_stencil` itself) and quadratic interpolation in
//! time; afterwards the parent takes the child's values where they coincide (injection).
//!
//! Moving a level (`follow`) goes through the processor objects: download, move with
//! `Refined::follow`, upload. Moves happen every few steps at most, and this keeps them identical.

use crate::device::{self, CudaFunction, CudaSlice, PushKernelArg};
use crate::refine_tree::{copy_state, fill_band, restrict_into, MISSING};
use crate::step::{bytes, bytes_of, execute, fused, CardBoxes};
use crate::{blocks, to_field_major, to_point_major, GpuZ4c, Storage};
use numerical_relativity::mesh::refinement::{Refined, RESTRICT_MARGIN};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::mesh::step::{BoxId, Plan};
use numerical_relativity::run::runner::RefinedStepper;
use numerical_relativity::analysis::sphere::axis_stencil;
use numerical_relativity::spacetime::z4c::Z4cParams;

/// The kernel source.
pub(crate) const REFINE_SRC: &str = concat!(include_str!("band.cu"), include_str!("refine.cu"));
/// Width of a level's boundary band (the Z4c stencils' reach).
const BAND: usize = 3;

/// The number of points of an nx·ny·nz box within `w` of a face (`band_count` of `band.cu`).
pub(crate) fn band_points(n: [usize; 3], w: usize) -> usize {
    let inside: usize = n.iter().map(|m| m.saturating_sub(2 * w)).product();
    n.iter().product::<usize>() - inside
}

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// A refined hierarchy on the GPU.
pub struct GpuRefined {
    levels: Vec<GpuZ4c>,
    /// Per level: the states before and after its step ([`Self::step_by_hand`] only); the RK4 work buffers are the level's own (`GpuZ4c::rk4_stage`).
    old: Vec<Option<CudaSlice<f64>>>,
    new: Vec<Option<CudaSlice<f64>>>,
    /// Per level l ≥ 1: its parent's state at the previous parent time, and whether there is one.
    older: Vec<Option<CudaSlice<f64>>>,
    has_older: Vec<bool>,
    /// Per level l ≥ 1: interpolation stencils of its band in its parent (base and weights per axis).
    stencils: Vec<Option<(CudaSlice<i32>, CudaSlice<f64>)>>,
    origins: Vec<[f64; 3]>,
    pub t: f64,
    f_fill: CudaFunction,
    f_restrict: CudaFunction,
    /// What the last step did, in order.
    plan: Option<Plan>,
}

impl GpuRefined {
    /// The hierarchy `r` (its levels' fields, time, origins and time history) on the GPU.
    pub fn new(r: &Refined) -> numerical_relativity::Result<Self> {
        Self::new_s(r).map_err(numerical_relativity::Error::device)
    }

    fn new_s(r: &Refined) -> Result<Self, String> {
        let g0 = &r.levels[0];
        let mut l0 = GpuZ4c::for_grid(g0, Storage::Rk4)?;
        l0.set_radpower(g0.radpower())?;
        let mut levels = vec![l0];
        for g in &r.levels[1..] {
            let z = levels[0].sibling(g.n(), g.h(), g.raw(), Storage::Rk4)?;
            levels.push(z);
        }
        let k = levels[0].gpu.load(REFINE_SRC, &["rf_fill_band", "rf_restrict"])?;
        let s = levels[0].gpu.stream.clone();
        let size = |z: &GpuZ4c| z.nf * z.n * z.n * z.n;
        let mut me = Self {
            old: levels.iter().map(|_| None).collect(),
            new: levels.iter().map(|_| None).collect(),
            older: (0..levels.len()).map(|l| if l == 0 { Ok(None) } else { s.alloc_zeros::<f64>(size(&levels[l - 1])).map(Some) }).collect::<Result<_, _>>().map_err(err)?,
            has_older: vec![false; levels.len()],
            stencils: (0..levels.len()).map(|_| None).collect(),
            origins: Vec::new(),
            t: 0.0,
            f_fill: k[0].clone(),
            f_restrict: k[1].clone(),
            plan: None,
            levels,
        };
        me.upload_from(r)?;
        Ok(me)
    }

    /// Replace the GPU state by `r`'s (after a move or a restart from a checkpoint): fields, time,
    /// origins and time history; the band stencils are recomputed.
    pub fn upload_from(&mut self, r: &Refined) -> numerical_relativity::Result<()> {
        self.upload_from_s(r).map_err(numerical_relativity::Error::device)
    }

    fn upload_from_s(&mut self, r: &Refined) -> Result<(), String> {
        assert_eq!(r.levels.len(), self.levels.len(), "the number of levels is fixed");
        let (t, origins, older) = r.checkpoint_state();
        for (z, g) in self.levels.iter_mut().zip(&r.levels) {
            assert_eq!((z.n, z.h), (g.n(), g.h()));
            z.upload_state(g.raw())?;
        }
        let s = self.levels[0].gpu.stream.clone();
        for l in 1..self.levels.len() {
            self.has_older[l] = older[l].is_some();
            if let Some(o) = &older[l] {
                let nf = self.levels[l - 1].nf;
                s.memcpy_htod(&to_field_major(o, nf), self.older[l].as_mut().unwrap()).map_err(err)?;
            }
        }
        self.t = t;
        self.origins = origins;
        for l in 1..self.levels.len() {
            let (c, p) = (&r.levels[l], &r.levels[l - 1]);
            let (n, h) = (c.n(), c.h());
            let off: [f64; 3] = std::array::from_fn(|a| self.origins[l][a] - self.origins[l - 1][a]);
            let coord = |i: usize| (i as f64 - (n - 1) as f64 / 2.0) * h;
            let mut base = vec![0i32; 3 * n];
            let mut wt = vec![0.0f64; 3 * n * 4];
            for a in 0..3 {
                for i in 0..n {
                    // only band points are used; others may lie anywhere, give them a harmless stencil
                    let x = coord(i) + off[a];
                    if let Some((b, w)) = axis_stencil(x, p.n(), p.h()) {
                        base[a * n + i] = b as i32;
                        wt[(a * n + i) * 4..(a * n + i) * 4 + 4].copy_from_slice(&w);
                    } else if i < BAND || i >= n - BAND {
                        return Err(format!("level {l} band point outside its parent"));
                    }
                }
            }
            self.stencils[l] = Some((s.clone_htod(&base).map_err(err)?, s.clone_htod(&wt).map_err(err)?));
        }
        Ok(())
    }

    /// Copy the GPU state into `r` (fields, time, origins, time history), e.g. for observers or a
    /// checkpoint.
    pub fn download_into(&self, r: &mut Refined) -> numerical_relativity::Result<()> {
        self.download_into_s(r).map_err(numerical_relativity::Error::device)
    }

    fn download_into_s(&self, r: &mut Refined) -> Result<(), String> {
        for (z, g) in self.levels.iter().zip(r.levels.iter_mut()) {
            z.download_state(g.raw_mut())?;
        }
        let s = &self.levels[0].gpu.stream;
        let mut older = vec![None; self.levels.len()];
        for l in 1..self.levels.len() {
            if self.has_older[l] {
                let v = s.clone_dtoh(self.older[l].as_ref().unwrap()).map_err(err)?;
                older[l] = Some(to_point_major(&v, self.levels[l - 1].nf));
            }
        }
        r.restore_state(self.t, self.origins.clone(), older);
        Ok(())
    }

    /// Refined::fill_band of level l from its parent's old/new (and older) states at fraction s.
    fn fill(&mut self, l: usize, s: f64) -> Result<(), String> {
        let has = self.has_older[l];
        let (w_older, w_old, w_new) = if has { (0.5 * s * (s - 1.0), 1.0 - s * s, 0.5 * s * (s + 1.0)) } else { (0.0, 1.0 - s, s) };
        let (lo, hi) = self.levels.split_at_mut(l);
        let (p, c) = (&lo[l - 1], &mut hi[0]);
        let (nc, nf, band, np, has_i) = (c.n as i32, c.nf as i32, BAND as i32, p.n as i32, has as i32);
        let (base, wt) = self.stencils[l].as_ref().unwrap();
        let older = self.older[l].as_ref().unwrap();
        let points = band_points([c.n; 3], BAND);
        let mut b = c.gpu.stream.launch_builder(&self.f_fill);
        b.arg(&mut c.u).arg(&nc).arg(&nf).arg(&band).arg(self.old[l - 1].as_ref().unwrap()).arg(self.new[l - 1].as_ref().unwrap()).arg(older).arg(&has_i).arg(&np);
        b.arg(&w_older).arg(&w_old).arg(&w_new).arg(base).arg(wt);
        unsafe { b.launch(blocks(c.nf * points)) }.map(|_| ()).map_err(err)
    }

    /// Refined::rk4_level: one RK4 step of level l, its band refilled at every stage when l > 0
    /// (this step covers the parent fractions s0 .. s0 + ds). The stages are fused (`GpuZ4c::rk4_stage`):
    /// level 0 with its outer boundary band, finer levels on the interior only, their band then filled.
    fn rk4_level(&mut self, l: usize, dt: f64, params: &Z4cParams, eps_ko: f64, s0: f64, ds: f64) -> Result<(), String> {
        use crate::RkStage::{First, Last, Middle};
        let with_band = l == 0;
        let fill = |me: &mut Self, frac: f64| if l > 0 { me.fill(l, s0 + frac * ds) } else { Ok(()) };
        self.levels[l].rk4_stage(First, 0.5 * dt, 0.0, with_band, params, eps_ko)?;
        fill(self, 0.5)?;
        self.levels[l].rk4_stage(Middle, 0.5 * dt, 2.0, with_band, params, eps_ko)?;
        fill(self, 0.5)?;
        self.levels[l].rk4_stage(Middle, dt, 2.0, with_band, params, eps_ko)?;
        fill(self, 1.0)?;
        self.levels[l].rk4_stage(Last, dt / 6.0, 1.0, with_band, params, eps_ko)?;
        fill(self, 1.0)?;
        self.levels[l].end_step(params)
    }

    /// Refined::advance: level l and all finer levels by dt.
    fn advance(&mut self, l: usize, dt: f64, params: &Z4cParams, eps_ko: f64, s0: f64, ds: f64) -> Result<(), String> {
        let s = self.levels[l].gpu.stream.clone();
        copy_state(&self.levels[l], &mut self.old[l])?;
        self.rk4_level(l, dt, params, eps_ko, s0, ds)?;
        if l + 1 < self.levels.len() {
            copy_state(&self.levels[l], &mut self.new[l])?;
            for half in 0..2 {
                self.advance(l + 1, 0.5 * dt, params, eps_ko, 0.5 * half as f64, 0.5)?;
            }
            s.memcpy_dtod(self.old[l].as_ref().unwrap(), self.older[l + 1].as_mut().unwrap()).map_err(err)?;
            self.has_older[l + 1] = true;
            self.restrict(l)?;
        }
        Ok(())
    }

    /// Refined::restrict of level l + 1 into level l.
    fn restrict(&mut self, l: usize) -> Result<(), String> {
        let (lo_l, hi_l) = self.levels.split_at_mut(l + 1);
        let (p, c) = (&mut lo_l[l], &hi_l[0]);
        let (np, nc) = (p.n, c.n);
        let off: [i32; 3] = std::array::from_fn(|a| {
            let d = self.origins[l + 1][a] - self.origins[l][a];
            (((np - 1) / 2) as i64 + (d / p.h).round() as i64 - ((nc - 1) / 4) as i64) as i32
        });
        let lo = RESTRICT_MARGIN + (RESTRICT_MARGIN % 2);
        // a box no wider than its margins has no interior to restrict (as on the processor)
        if nc <= 2 * lo {
            return Ok(());
        }
        let m = (nc - 2 * lo).div_ceil(2);
        let (npi, nci, nf, loi) = (np as i32, nc as i32, p.nf as i32, lo as i32);
        let mut b = p.gpu.stream.launch_builder(&self.f_restrict);
        b.arg(&mut p.u).arg(&c.u).arg(&npi).arg(&nci).arg(&nf).arg(&off[0]).arg(&off[1]).arg(&off[2]).arg(&loi);
        unsafe { b.launch(blocks(m * m * m * p.nf)) }.map(|_| ()).map_err(err)
    }

    /// One step of the coarsest level by dt (level l takes 2^l steps), as `Refined::step`.
    pub fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> numerical_relativity::Result<()> {
        self.step_s(dt, params, eps_ko).map_err(numerical_relativity::Error::device)
    }

    fn step_s(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        let mut plan = self.plan.take();
        execute(Plan::kept(&mut plan, vec![vec![0]; self.levels.len()]), dt, &mut ChainStep { chain: self, params, eps_ko })?;
        self.plan = plan;
        self.t += dt;
        Ok(())
    }

    /// The bytes of its arrays on the card (every field named, as in [`GpuZ4c::held`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn held(&self) -> u64 {
        let Self { levels, old, new, older, has_older: _, stencils, origins: _, t: _, f_fill: _, f_restrict: _, plan: _ } = self;
        levels.iter().map(GpuZ4c::held).sum::<u64>() + bytes_of(old) + bytes_of(new) + bytes_of(older) + stencils.iter().flatten().map(|(base, wt)| bytes(base) + bytes(wt)).sum::<u64>()
    }

    /// [`Self::step`] in the order written by hand, for the comparison of `examples/step_list_speed.rs` only.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn step_by_hand(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        self.advance(0, dt, params, eps_ko, 0.0, 0.0)?;
        self.t += dt;
        Ok(())
    }

    /// Global position of level l's centre.
    pub fn origin(&self, l: usize) -> [f64; 3] {
        self.origins[l]
    }
}

/// The levels for [`execute`], with what the equations need.
struct ChainStep<'a> {
    chain: &'a mut GpuRefined,
    params: &'a Z4cParams,
    eps_ko: f64,
}

/// As the tree's (`refine_tree.rs`): the states before and after the step in `y0` and in the memory of the sum.
impl CardBoxes for ChainStep<'_> {
    fn stage(&mut self, b: BoxId, stage: usize, dt: f64) -> Result<(), String> {
        let (kind, c_out, c_acc) = fused(stage, dt);
        self.chain.levels[b.level].rk4_stage(kind, c_out, c_acc, b.level == 0, self.params, self.eps_ko)
    }
    fn finish(&mut self, b: BoxId) -> Result<(), String> {
        self.chain.levels[b.level].end_step(self.params)
    }
    fn band(&mut self, b: BoxId, p: BoxId, at: f64) -> Result<(), String> {
        let c = &mut *self.chain;
        let (up, here) = c.levels.split_at_mut(b.level);
        let parent = &up[p.level];
        let older = (c.older[b.level].as_ref().ok_or(MISSING)?, c.has_older[b.level]);
        fill_band(&c.f_fill, &mut here[0], parent.y0.as_ref().ok_or(MISSING)?, parent.acc.as_ref().ok_or(MISSING)?, older, parent.n, c.stencils[b.level].as_ref().ok_or(MISSING)?, at)
    }
    fn keep(&mut self, b: BoxId) -> Result<(), String> {
        self.chain.levels[b.level].keep_in_sum()
    }
    fn hand(&mut self, b: BoxId, p: BoxId) -> Result<(), String> {
        let c = &mut *self.chain;
        let parent = &c.levels[p.level];
        parent.gpu.stream.memcpy_dtod(parent.y0.as_ref().ok_or(MISSING)?, c.older[b.level].as_mut().ok_or(MISSING)?).map_err(err)?;
        c.has_older[b.level] = true;
        Ok(())
    }
    fn inject(&mut self, b: BoxId, p: BoxId) -> Result<(), String> {
        let c = &mut *self.chain;
        let (up, here) = c.levels.split_at_mut(b.level);
        restrict_into(&c.f_restrict, &mut up[p.level], c.origins[p.level], &here[0], c.origins[b.level])
    }
}

/// A tree with one box per level as the `Refined` chain it is (fields cloned).
fn chain_of(r: &RefinedTree) -> Result<Refined, String> {
    if !r.is_chain() {
        return Err("this evolver takes one box per level: build a GpuRefinedTree for a tree with several".into());
    }
    if r.join_order() != Default::default() {
        return Err("this evolver joins its boxes with 4 points per axis: build a GpuRefinedTree for a tree of another order".into());
    }
    let mut c = Refined::new(r.levels.iter().map(|l| l[0].grid.clone()).collect());
    let older = (0..r.levels.len()).map(|l| r.older(l, 0).map(|v| v.to_vec())).collect();
    c.restore_state(r.t, r.levels.iter().map(|l| l[0].origin).collect(), older);
    Ok(c)
}

/// [`GpuRefined`] as a runner stepper for a tree with one box per level (kept for comparison).
pub fn chain_stepper(r: &RefinedTree) -> Result<Box<dyn RefinedStepper>, String> {
    Ok(Box::new(GpuRefined::new(&chain_of(r)?)?))
}

impl RefinedStepper for GpuRefined {
    fn step(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) -> numerical_relativity::Result<()> {
        GpuRefined::step(self, dt, params, eps_ko).map_err(Into::into)
    }
    fn download_into(&mut self, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        for (l, z) in self.levels.iter().enumerate() {
            z.download_state(r.levels[l][0].grid.raw_mut())?;
            r.levels[l][0].origin = self.origins[l];
        }
        let s = self.levels[0].gpu.stream.clone();
        for l in 1..self.levels.len() {
            let v = if self.has_older[l] {
                let v = s.clone_dtoh(self.older[l].as_ref().unwrap()).map_err(err)?;
                Some(to_point_major(&v, self.levels[l - 1].nf))
            } else {
                None
            };
            r.set_older(l, 0, v);
        }
        r.t = self.t;
        Ok(())
    }
    fn download_level(&mut self, l: usize, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        self.levels[l].download_state(r.levels[l][0].grid.raw_mut()).map_err(Into::into)
    }
    fn download_shift(&mut self, r: &mut RefinedTree) -> numerical_relativity::Result<()> {
        use numerical_relativity::spacetime::z4c::Z_BETA;
        for (z, lev) in self.levels.iter().zip(r.levels.iter_mut()) {
            let npts = z.n * z.n * z.n;
            let v = z.gpu.stream.clone_dtoh(&z.u.slice(Z_BETA * npts..(Z_BETA + 3) * npts)).map_err(err)?;
            let st = z.nf;
            let raw = lev[0].grid.raw_mut();
            for p in 0..npts {
                for i in 0..3 {
                    raw[p * st + Z_BETA + i] = v[i * npts + p];
                }
            }
        }
        Ok(())
    }
    fn upload_from(&mut self, r: &RefinedTree) -> numerical_relativity::Result<()> {
        GpuRefined::upload_from(self, &chain_of(r)?).map_err(Into::into)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gpu_available;
    use numerical_relativity::mesh::refinement::nested_cubes;

    fn pulse(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
        let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        let r2s = (x[0] - 0.4) * (x[0] - 0.4) + x[1] * x[1] + x[2] * x[2];
        ([1.0 + 0.01 * (-r2s).exp(), 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0 + 0.05 * (-r2).exp(), [0.02 * (-r2).exp(), 0.0, 0.0])
    }

    /// `band_count` and `band_point` against a scan of the box: every point of the band once, in the order of memory (cubes as the
    /// trees use them, the unequal sides of the magnetic state, boxes no wider than their two bands).
    #[test]
    fn band_point_counts_through_the_band() {
        if !gpu_available() {
            println!("band_point skipped: no GPU device");
            return;
        }
        let gpu = crate::Gpu::new().unwrap();
        let src = format!(
            "{}\n{}",
            include_str!("band.cu"),
            r#"extern "C" __global__ void band_list(int* out, int nx, int ny, int nz, int w) {
    long long t = (long long)blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= band_count(nx, ny, nz, w)) return;
    band_point(t, nx, ny, nz, w, out + 3 * t);
}"#
        );
        let f = gpu.load(&src, &["band_list"]).unwrap();
        for (n, w) in [([45, 45, 45], 3), ([24, 24, 24], 2), ([24, 24, 24], 4), ([16, 17, 17], 2), ([17, 16, 17], 4), ([17, 17, 16], 4), ([9, 11, 7], 3), ([7, 7, 7], 3), ([6, 6, 6], 3), ([5, 9, 9], 3), ([9, 4, 9], 2), ([9, 9, 5], 4)] {
            let mut expected = Vec::new();
            for x in 0..n[0] {
                for y in 0..n[1] {
                    for z in 0..n[2] {
                        if [x, y, z].iter().zip(&n).any(|(&c, &m)| c < w || c + w >= m) {
                            expected.extend([x as i32, y as i32, z as i32]);
                        }
                    }
                }
            }
            let points = band_points(n, w);
            assert_eq!(3 * points, expected.len(), "{n:?}, width {w}: the count");
            // (room for the whole last block of threads: zeros after the band's points)
            expected.resize(3 * (points + 256), 0);
            let mut out = gpu.stream.alloc_zeros::<i32>(expected.len()).unwrap();
            let ([nx, ny, nz], wi) = (n.map(|m| m as i32), w as i32);
            let mut k = gpu.stream.launch_builder(&f[0]);
            k.arg(&mut out).arg(&nx).arg(&ny).arg(&nz).arg(&wi);
            unsafe { k.launch(blocks(points)) }.unwrap();
            assert!(gpu.stream.clone_dtoh(&out).unwrap() == expected, "{n:?}, width {w}: the points");
        }
    }

    fn count(r: &Refined, g: &Refined) -> (usize, f64) {
        let mut n = 0;
        let mut m = 0.0f64;
        for (a, b) in r.levels.iter().zip(&g.levels) {
            for (x, y) in a.raw().iter().zip(b.raw()) {
                if x.to_bits() != y.to_bits() {
                    n += 1;
                    m = m.max((x - y).abs());
                }
            }
        }
        (n, m)
    }

    /// GR1: three levels, the coarsest with the NewRad boundary; a pulse through both interfaces; the
    /// finest two boxes moved (follow) every third step; a stop and resume through the processor
    /// objects. Every level is computationally equivalent to the processor's, and so are the origins.
    #[test]
    fn gpu_refined_matches_cpu() {
        if !gpu_available() {
            println!("GR1 skipped: no GPU device");
            return;
        }
        let params = Z4cParams::default();
        let make = || {
            let mut levels = nested_cubes(29, 0.4, 3);
            levels[0].set_radpower(Some(1.0));
            let mut r = Refined::new(levels);
            r.fill_from_adm(pulse);
            r
        };
        let (mut cpu, mut mirror) = (make(), make());
        let mut gpu = GpuRefined::new(&mirror).unwrap();
        let dt = 0.25 * 0.4;
        let target = |s: usize| [0.05 * s as f64, -0.03 * s as f64, 0.0];
        for s in 0..9 {
            if s % 3 == 2 {
                cpu.follow(1, target(s));
                gpu.download_into(&mut mirror).unwrap();
                mirror.follow(1, target(s));
                gpu.upload_from(&mirror).unwrap();
            }
            if s == 5 {
                // stop and resume: a fresh GPU hierarchy from the downloaded state
                gpu.download_into(&mut mirror).unwrap();
                gpu = GpuRefined::new(&mirror).unwrap();
            }
            cpu.step(dt, &params, 0.1);
            gpu.step(dt, &params, 0.1).unwrap();
        }
        gpu.download_into(&mut mirror).unwrap();
        let (n, m) = count(&cpu, &mirror);
        let total: usize = cpu.levels.iter().map(|g| g.raw().len()).sum();
        println!("GR1 refined, 3 levels (n = 29), 9 coarse steps, boxes moved 3 times, resumed once: {n} of {total} values differ (max |Δ| {m:.1e}); origins {:?}", mirror.origin(2));
        assert_eq!(n, 0);
        assert_eq!((0..3).map(|l| cpu.origin(l)).collect::<Vec<_>>(), (0..3).map(|l| mirror.origin(l)).collect::<Vec<_>>());
        assert_eq!(cpu.t, mirror.t);
    }
}

#[cfg(test)]
mod run_file_tests {
    use crate::gpu_available;
    use numerical_relativity::run::output::RunOutput;
    use numerical_relativity::run::runner::{run_with, RunOptions};

    /// GR2: a black-hole run file with every observer (constraints, horizon, track, adm, psi4 with its
    /// flux) and `device = "gpu"` writes series computationally equivalent to the processor's, also when
    /// stopped and resumed.
    #[test]
    fn gpu_puncture_run_file_matches_cpu() {
        if !gpu_available() {
            println!("GR2 skipped: no GPU device");
            return;
        }
        let text = r#"
format = 2
[grid]
spacing = 0.4
points = 25
levels = 3
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 1.0
position = [0.05, 0.05, 0.05]
[gauge]
initial_lapse = "pre-collapsed"
[evolution]
t_end = 0.8
[[observe]]
kind = "constraints"
every = 0.2
level = 2
r_in = 1.5
r_out = 2.2
[[observe]]
kind = "horizon"
every = 0.4
puncture = 1
r0 = 0.55
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "adm"
every = 0.4
radius = 3.0
[[observe]]
kind = "psi4"
every = 0.2
radius = 2.4
"#;
        let base = std::env::temp_dir().join(format!("nr_gpu_bh_{}", std::process::id()));
        let cpu_rf = numerical_relativity::run::runfile::parse(text).unwrap();
        let gpu_rf = numerical_relativity::run::runfile::parse(&text.replace("t_end = 0.8", "t_end = 0.8\ndevice = \"gpu\"")).unwrap();
        let opts = crate::gpu_options();
        let (dc, dg, dr) = (base.join("cpu"), base.join("gpu"), base.join("resume"));
        run_with(&cpu_rf, "bh", &dc, &[], &RunOptions::default(), |_| {}).unwrap();
        run_with(&gpu_rf, "bh", &dg, &[], &opts, |_| {}).unwrap();
        let stop = opts.clone().stop_after_steps(Some(4));
        run_with(&gpu_rf, "bh", &dr, &[], &stop, |_| {}).unwrap();
        run_with(&gpu_rf, "bh", &dr, &[], &opts, |_| {}).unwrap();
        // stopped on one device and resumed on the other (interface review A3), both ways round
        let (dcg, dgc) = (base.join("cpu_then_gpu"), base.join("gpu_then_cpu"));
        run_with(&cpu_rf, "bh", &dcg, &[], &stop, |_| {}).unwrap();
        run_with(&gpu_rf, "bh", &dcg, &[], &opts, |_| {}).unwrap();
        run_with(&gpu_rf, "bh", &dgc, &[], &stop, |_| {}).unwrap();
        run_with(&cpu_rf, "bh", &dgc, &[], &opts, |_| {}).unwrap();
        let read = |d: &std::path::Path| RunOutput::read(&d.join("bh.h5")).unwrap();
        let (c, g, r) = (read(&dc), read(&dg), read(&dr));
        let (cg, gc) = (read(&dcg), read(&dgc));
        let bits = |x: &Vec<Vec<f64>>| x.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>();
        for s in ["constraints", "horizon", "track", "adm", "psi4"] {
            let (sc, sg, sr) = (c.series(s).unwrap(), g.series(s).unwrap(), r.series(s).unwrap());
            println!("GR2 {s}: {} rows; GPU {}, resumed GPU {}", sc.rows.len(), if bits(&sc.rows) == bits(&sg.rows) { "equals the processor" } else { "DIFFERS" }, if bits(&sc.rows) == bits(&sr.rows) { "equal" } else { "DIFFERENT" });
            assert_eq!(bits(&sc.rows), bits(&sg.rows), "{s}: GPU run differs from the processor");
            assert_eq!(bits(&sc.rows), bits(&sr.rows), "{s}: resumed GPU run differs");
            assert_eq!(bits(&sc.rows), bits(&cg.series(s).unwrap().rows), "{s}: processor run resumed on the GPU differs");
            assert_eq!(bits(&sc.rows), bits(&gc.series(s).unwrap().rows), "{s}: GPU run resumed on the processor differs");
        }
        let _ = std::fs::remove_dir_all(&base);
    }
}

#[cfg(test)]
mod follow_tests {
    use crate::gpu_available;
    use numerical_relativity::run::output::RunOutput;
    use numerical_relativity::run::runner::{run_with, RunOptions};

    /// GR3: boxes that follow a puncture placed off their centre (`follow = 1`): the processor and the
    /// GPU write computationally equivalent series; the horizon is found around the moved boxes.
    #[test]
    fn gpu_follow_run_file_matches_cpu() {
        if !gpu_available() {
            println!("GR3 skipped: no GPU device");
            return;
        }
        let text = r#"
format = 2
[grid]
spacing = 0.4
points = 25
levels = 3
follow = 1
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 1.0
position = [0.12, 0.05, 0.05]
[gauge]
initial_lapse = "pre-collapsed"
[evolution]
t_end = 0.6
[[observe]]
kind = "horizon"
every = 0.3
puncture = 1
r0 = 0.5
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "constraints"
every = 0.3
level = 2
r_in = 1.5
r_out = 2.2
"#;
        let base = std::env::temp_dir().join(format!("nr_gpu_follow_{}", std::process::id()));
        let cpu_rf = numerical_relativity::run::runfile::parse(text).unwrap();
        let gpu_rf = numerical_relativity::run::runfile::parse(&text.replace("t_end = 0.6", "t_end = 0.6\ndevice = \"gpu\"")).unwrap();
        let opts = crate::gpu_options();
        let (dc, dg) = (base.join("cpu"), base.join("gpu"));
        run_with(&cpu_rf, "bh", &dc, &[], &RunOptions::default(), |_| {}).unwrap();
        run_with(&gpu_rf, "bh", &dg, &[], &opts, |_| {}).unwrap();
        let read = |d: &std::path::Path| RunOutput::read(&d.join("bh.h5")).unwrap();
        let (c, g) = (read(&dc), read(&dg));
        let bits = |x: &Vec<Vec<f64>>| x.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>();
        for s in ["horizon", "track", "constraints"] {
            let (sc, sg) = (c.series(s).unwrap(), g.series(s).unwrap());
            println!("GR3 {s}: {} rows; GPU {}", sc.rows.len(), if bits(&sc.rows) == bits(&sg.rows) { "equals the processor" } else { "DIFFERS" });
            assert_eq!(bits(&sc.rows), bits(&sg.rows), "{s}: GPU run differs from the processor");
        }
        let h = &c.series("horizon").unwrap().rows;
        println!("GR3 horizon M_irr {:?}", h.iter().map(|r| r[1]).collect::<Vec<_>>());
        assert!(h.iter().all(|r| (r[1] - 1.0).abs() < 0.05), "horizon around the moved boxes: {h:?}");
        let _ = std::fs::remove_dir_all(&base);
    }

    /// GR8: an adaptive binary from a run file (`[grid.adaptive]`, roadmap 3d): the GPU regrids through
    /// the processor and writes series computationally equivalent to the processor's.
    #[test]
    fn gpu_adaptive_run_file_matches_cpu() {
        if !gpu_available() {
            println!("GR8 skipped: no GPU device");
            return;
        }
        let text = r#"
format = 2
[grid]
spacing = 0.8
points = 29
levels = 3
adaptive = true
regrid_every = 2
criterion = "lapse_gradient"
threshold = 0.05
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 0.5
position = [-2.95, 0.05, 0.05]
[[initial_data.puncture]]
mass = 0.5
position = [2.95, 0.05, 0.05]
[gauge]
initial_lapse = "pre-collapsed"
[evolution]
t_end = 1.6
[[observe]]
kind = "track"
every = 0.2
[[observe]]
kind = "constraints"
every = 0.4
level = 1
r_out = 6.0
"#;
        let base = std::env::temp_dir().join(format!("nr_gpu_adaptive_{}", std::process::id()));
        let cpu_rf = numerical_relativity::run::runfile::parse(text).unwrap();
        let gpu_rf = numerical_relativity::run::runfile::parse(&text.replace("t_end = 1.6", "t_end = 1.6\ndevice = \"gpu\"")).unwrap();
        let opts = crate::gpu_options();
        let (dc, dg) = (base.join("cpu"), base.join("gpu"));
        run_with(&cpu_rf, "bbh", &dc, &[], &RunOptions::default(), |_| {}).unwrap();
        run_with(&gpu_rf, "bbh", &dg, &[], &opts, |_| {}).unwrap();
        let read = |d: &std::path::Path| RunOutput::read(&d.join("bbh.h5")).unwrap();
        let (c, g) = (read(&dc), read(&dg));
        let bits = |x: &Vec<Vec<f64>>| x.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>();
        for s in ["track", "constraints"] {
            let (sc, sg) = (c.series(s).unwrap(), g.series(s).unwrap());
            println!("GR8 {s}: {} rows; GPU {}", sc.rows.len(), if bits(&sc.rows) == bits(&sg.rows) { "equals the processor" } else { "DIFFERS" });
            assert_eq!(bits(&sc.rows), bits(&sg.rows), "{s}: GPU run differs from the processor");
        }
        let _ = std::fs::remove_dir_all(&base);
    }
}
