//! Cosmology on the GPU: periodic Z4c grids, and the radiation-filled universe of
//! `numerical_relativity::spacetime::cosmology` (the radiation fluid, the cosmological lapse), computationally equivalent (identical to the last bit) to the processor.
//!
//! Periodic boundaries by ghost points: the state lives on a padded box of (n + 6)³ points, the periodic box's n³
//! points inside three ghost layers that a kernel (`cosmo_periodic_fill`) copies from the opposite side before every
//! right-hand side. The Z4c kernels then run unchanged on the interior (their stencils reach three points: the
//! derivatives, the upwind advection, Kreiss–Oliger), with the same values in the same order as
//! `Z4cGrid::rhs` of a periodic grid. The radiation fluid (`cosmology.cu`, written line by line from
//! `numerical_relativity::spacetime::cosmology::fluid`) is a matter model of the Z4c kernels for its stress-energy (its
//! pointwise right-hand side zero), and its flux form and the cosmological lapse are written by `cosmo_rhs` after the
//! Z4c right-hand side, as `CosmoEvolver::rhs_of` does. A run file's one periodic grid outside cosmology
//! (`[grid] boundary = "periodic"`, vacuum or a boson or Proca star's field) evolves here too. Classical RK4 with the processor's arithmetic.
//!
//! Memory: the state and the right-hand side (`GpuZ4c`'s u and r), the step's start and the RK4 sum, the fluid's
//! primitive states and one field of NewRad weights `GpuZ4c` keeps: 4 × 26 + 4 + 1 = 109 values, 872 bytes per
//! padded point (a vacuum grid: 4 × 22 + 1 = 89). 256³ (262³ padded) takes 15.7 GB, which a 24 GB card holds;
//! 512³ (518³ padded) 121 GB, which needs a card of more than 128 GB (H200).

use crate::algebraic::Region;
use crate::device::{self, CudaFunction, CudaSlice, PushKernelArg};
use crate::step::{bytes, execute, CardBoxes};
use crate::{blocks, Gpu, GpuMatter, GpuZ4c, Storage};
use numerical_relativity::mesh::step::{BoxId, Plan, NODES, WEIGHTS};
use numerical_relativity::spacetime::cosmology::fluid::Radiation;
use numerical_relativity::spacetime::cosmology::{CosmoEvolver, CosmoGauge, CosmoStepper, COSMO_FIELDS};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GT, Z_KHAT, Z_THETA};

/// The kernel source.
pub(crate) const COSMOLOGY_SRC: &str = include_str!("cosmology.cu");
/// Ghost layers of the padded box.
pub(crate) const GHOST: usize = 3;

/// sym6, det6, inverse6 as in z4c.cu (the cosmology module is compiled on its own).
const RAD_HELPERS: &str = r#"
__device__ __forceinline__ int sym6(int i, int j) {
    int a = i <= j ? i : j, b = i <= j ? j : i;
    if (a == 0) return b;
    if (a == 1) return b + 2;
    return 5;
}
__device__ __forceinline__ double det6(const double* s) {
    double xx = s[0], xy = s[1], xz = s[2], yy = s[3], yz = s[4], zz = s[5];
    return xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
}
__device__ void inverse6(const double* s, double* o) {
    double xx = s[0], xy = s[1], xz = s[2], yy = s[3], yz = s[4], zz = s[5];
    double d = det6(s);
    o[0] = (yy * zz - yz * yz) / d;
    o[1] = (xz * yz - xy * zz) / d;
    o[2] = (xy * yz - xz * yy) / d;
    o[3] = (xx * zz - xz * xz) / d;
    o[4] = (xy * xz - xx * yz) / d;
    o[5] = (xx * yy - xy * xy) / d;
}
"#;

fn offsets() -> String {
    format!("#define F_CHI {Z_CHI}\n#define F_GT {Z_GT}\n#define F_KHAT {Z_KHAT}\n#define F_AT {Z_AT}\n#define F_THETA {Z_THETA}\n#define F_ALPHA {Z_ALPHA}\n#define F_BETA {Z_BETA}\n#define NZ4C_F {Z4C_FIELDS}\n")
}

/// The program of the periodic grids' and the radiation fluid's kernels.
pub(crate) fn cosmology_source() -> String {
    format!("{}{RAD_HELPERS}\n#define NZ4C NZ4C_F\n{COSMOLOGY_SRC}", offsets())
}

/// The part of `cosmology.cu` the Z4c kernels also take (the recovery, the metric).
fn rad_common() -> &'static str {
    let s = COSMOLOGY_SRC;
    let a = s.find("// ---- RAD_COMMON begin ----").expect("marker");
    let b = s.find("// ---- RAD_COMMON end ----").expect("marker");
    &s[a..b]
}

/// The kernel source of blocks (`multi::periodic`): the Z4c kernels with the radiation fluid, then `cosmology.cu`'s functions.
pub(crate) fn block_source() -> String {
    use numerical_relativity::spacetime::matter::Matter;
    let (own, common) = (COSMOLOGY_SRC, rad_common());
    format!("{}\n{}{}", crate::z4c_source(&Radiation.cuda_source(), Radiation.field_names().len()), offsets(), own.replacen(common, "", 1))
}

/// The radiation fluid's matter functions for the Z4c kernels: its stress-energy (`cosmology::fluid::stress_energy`)
/// and a zero pointwise right-hand side.
impl GpuMatter for Radiation {
    fn cuda_source(&self) -> String {
        format!(
            "{}\n{}",
            rad_common(),
            r#"
__device__ void matter_stress_energy(const MatterPoint* p, Matter* out) {
    double gi[6];
    inverse6(p->gamma, gi);
    double sqrtg = sqrt(det6(p->gamma));
    double q[4];
    rad_con2prim(p->f, gi, sqrtg, q);
    double pr = q[0] * RAD_CS2;
    double e = p->f[0] / sqrtg;
    double s[3] = {p->f[1] / sqrtg, p->f[2] / sqrtg, p->f[3] / sqrtg};
    double vl[3];
    for (int i = 0; i < 3; i++) vl[i] = p->gamma[sym6(i, 0)] * q[1] + p->gamma[sym6(i, 1)] * q[2] + p->gamma[sym6(i, 2)] * q[3];
    const int I6[6] = {0, 0, 0, 1, 1, 2}, J6[6] = {0, 1, 2, 1, 2, 2};
    for (int c = 0; c < 6; c++) out->s_ij[c] = s[I6[c]] * vl[J6[c]] + pr * p->gamma[c];
    double sv = s[0] * q[1] + s[1] * q[2] + s[2] * q[3];
    out->rho = e;
    for (int i = 0; i < 3; i++) out->s_i[i] = s[i];
    out->s = sv + 3.0 * pr;
}
__device__ void matter_rhs(const MatterPoint* p, const MatterDerivs* d, double* out) {
    for (int f = 0; f < 4; f++) out[f] = 0.0;
}
__device__ void matter_radiative(int f, double* asym, double* speed) { *asym = 0.0; *speed = 1.0; }
"#
        )
    }
}

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// Point-major data of an n³ periodic box (nf values per point) → the padded box (ghosts filled periodically).
pub(crate) fn pad(data: &[f64], n: usize, nf: usize) -> Vec<f64> {
    let np = n + 2 * GHOST;
    let mut out = vec![0.0; np * np * np * nf];
    for ix in 0..np {
        for iy in 0..np {
            for iz in 0..np {
                let w = |i: usize| (i + n - GHOST) % n;
                let src = ((w(ix) * n + w(iy)) * n + w(iz)) * nf;
                let dst = ((ix * np + iy) * np + iz) * nf;
                out[dst..dst + nf].copy_from_slice(&data[src..src + nf]);
            }
        }
    }
    out
}

/// The interior of point-major padded data.
pub(crate) fn unpad(padded: &[f64], n: usize, nf: usize, out: &mut [f64]) {
    let np = n + 2 * GHOST;
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let src = (((ix + GHOST) * np + iy + GHOST) * np + iz + GHOST) * nf;
                let dst = ((ix * n + iy) * n + iz) * nf;
                out[dst..dst + nf].copy_from_slice(&padded[src..src + nf]);
            }
        }
    }
}

/// A periodic Z4c grid on the GPU, vacuum or with a matter model's fields (equal to `Z4cGrid::step_rk4` of a periodic
/// grid), or with the radiation fluid and the cosmological lapse (equal to `CosmoEvolver::step`).
pub struct GpuPeriodic {
    z: GpuZ4c,
    n: usize,
    h: f64,
    nf: usize,
    params: Z4cParams,
    eps_ko: f64,
    /// The cosmological lapse.
    gauge: Option<CosmoGauge>,
    /// The four fields after Z4c's are the radiation fluid's.
    fluid: bool,
    q: CudaSlice<f64>,
    y0: CudaSlice<f64>,
    acc: CudaSlice<f64>,
    f_fill: CudaFunction,
    f_prim: CudaFunction,
    f_rhs: CudaFunction,
    f_copy: CudaFunction,
}

impl GpuPeriodic {
    /// A vacuum periodic grid (22 fields per point) from point-major data of an n³ box.
    pub fn vacuum(n: usize, h: f64, data: &[f64], params: Z4cParams, eps_ko: f64) -> Result<Self, String> {
        let z = GpuZ4c::with_storage(n + 2 * GHOST, h, Z4C_FIELDS, &pad(data, n, Z4C_FIELDS), Storage::Rk4)?;
        Self::finish(z, n, h, Z4C_FIELDS, params, eps_ko, None)
    }

    /// The periodic grid `g` with its matter, if any (a built-in model, as [`GpuZ4c::for_grid`]).
    pub fn of_grid(g: &Z4cGrid, params: Z4cParams, eps_ko: f64) -> Result<Self, String> {
        let [n, ny, nz] = g.dims();
        if g.boundary() != Z4cBoundary::Periodic || ny != n || nz != n {
            return Err("GpuPeriodic takes a periodic cube".into());
        }
        let nf = g.raw().len() / (n * n * n);
        let z = GpuZ4c::with_source(n + 2 * GHOST, g.h(), nf, &pad(g.raw(), n, nf), Storage::Rk4, crate::grid_source(g, None)?)?;
        Self::finish(z, n, g.h(), nf, params, eps_ko, None)
    }

    /// The parameters of the steps from here on.
    pub(crate) fn set_params(&mut self, params: Z4cParams, eps_ko: f64) {
        self.params = params;
        self.eps_ko = eps_ko;
    }

    /// Replace the state by point-major data of the n³ box.
    pub(crate) fn upload(&mut self, data: &[f64]) -> Result<(), String> {
        self.z.upload_state(&pad(data, self.n, self.nf)).map_err(Into::into)
    }

    /// A cosmological evolver's state on the GPU.
    pub fn cosmology(ev: &CosmoEvolver) -> Result<Self, String> {
        let n = ev.grid.dims()[0];
        let z = GpuZ4c::with_matter(n + 2 * GHOST, ev.grid.h(), &pad(ev.grid.raw(), n, COSMO_FIELDS), Storage::Rk4, &Radiation)?;
        Self::finish(z, n, ev.grid.h(), COSMO_FIELDS, ev.params, ev.eps_ko, Some(ev.gauge))
    }

    fn finish(z: GpuZ4c, n: usize, h: f64, nf: usize, params: Z4cParams, eps_ko: f64, gauge: Option<CosmoGauge>) -> Result<Self, String> {
        let gpu = Gpu { ctx: z.gpu.ctx.clone(), stream: z.gpu.stream.clone() };
        let k = gpu.load(&cosmology_source(), &["cosmo_periodic_fill", "cosmo_prim", "cosmo_rhs", "cosmo_copy"])?;
        let np = n + 2 * GHOST;
        let len = nf * np * np * np;
        let s = &gpu.stream;
        let fluid = gauge.is_some() && nf > Z4C_FIELDS;
        Ok(Self {
            fluid,
            q: s.alloc_zeros::<f64>(if fluid { 4 * np * np * np } else { 1 }).map_err(err)?,
            y0: s.alloc_zeros::<f64>(len).map_err(err)?,
            acc: s.alloc_zeros::<f64>(len).map_err(err)?,
            f_fill: k[0].clone(),
            f_prim: k[1].clone(),
            f_rhs: k[2].clone(),
            f_copy: k[3].clone(),
            z,
            n,
            h,
            nf,
            params,
            eps_ko,
            gauge,
        })
    }

    fn len(&self) -> usize {
        let np = self.n + 2 * GHOST;
        self.nf * np * np * np
    }

    /// r = rhs(u) at the interior at time τ: ghosts, Z4c, then the fluid and the lapse.
    fn rhs(&mut self, tau: f64) -> Result<(), String> {
        let np = self.n + 2 * GHOST;
        let npts = np * np * np;
        let (ni, nf) = (self.n as i32, self.nf as i32);
        {
            let mut b = self.z.gpu.stream.launch_builder(&self.f_fill);
            b.arg(&mut self.z.u).arg(&ni).arg(&nf);
            unsafe { b.launch(blocks(npts)) }.map_err(err)?;
        }
        let fluid = self.fluid as i32;
        let floor = self.gauge.map(|g| g.chi_floor(tau));
        let floor_or_0 = floor.unwrap_or(0.0);
        if fluid == 1 {
            let mut b = self.z.gpu.stream.launch_builder(&self.f_prim);
            b.arg(&self.z.u).arg(&mut self.q).arg(&ni).arg(&floor_or_0);
            unsafe { b.launch(blocks(npts)) }.map_err(err)?;
        }
        self.z.rhs_interior_with_floor(&self.params, self.eps_ko, floor)?;
        if let Some(g) = self.gauge {
            let c = g.lapse_coefficients(tau);
            let lapse = 1i32;
            let mut b = self.z.gpu.stream.launch_builder(&self.f_rhs);
            b.arg(&self.z.u).arg(&self.q).arg(&mut self.z.r).arg(&ni).arg(&self.h).arg(&fluid).arg(&lapse).arg(&c[0]).arg(&c[1]).arg(&c[2]).arg(&floor_or_0);
            unsafe { b.launch(blocks(self.n * self.n * self.n)) }.map_err(err)?;
        }
        Ok(())
    }

    fn axpy_to(&mut self, from_acc: bool, c: f64) -> Result<(), String> {
        // u = y0 + c·k, k the right-hand side r or the sum acc
        let (n, len) = (self.len(), self.len() as i64);
        let mut b = self.z.gpu.stream.launch_builder(&self.z.axpy_to);
        b.arg(&self.y0).arg(if from_acc { &self.acc } else { &self.z.r }).arg(&mut self.z.u).arg(&c).arg(&len);
        unsafe { b.launch(blocks(n)) }.map(|_| ()).map_err(err)
    }

    fn acc_add(&mut self, c: f64) -> Result<(), String> {
        let (n, len) = (self.len(), self.len() as i64);
        let mut b = self.z.gpu.stream.launch_builder(&self.z.axpy_inplace);
        b.arg(&mut self.acc).arg(&self.z.r).arg(&c).arg(&len);
        unsafe { b.launch(blocks(n)) }.map(|_| ()).map_err(err)
    }

    fn copy(&mut self, to_y0: bool) -> Result<(), String> {
        // y0 = u (to_y0), or acc = r
        let (n, len) = (self.len(), self.len() as i64);
        let mut b = self.z.gpu.stream.launch_builder(&self.f_copy);
        if to_y0 {
            b.arg(&self.z.u).arg(&mut self.y0).arg(&len);
        } else {
            b.arg(&self.z.r).arg(&mut self.acc).arg(&len);
        }
        unsafe { b.launch(blocks(n)) }.map(|_| ()).map_err(err)
    }

    /// One classical RK4 step from time τ, with the processor's arithmetic (`Z4cGrid::step_rk4`,
    /// `CosmoEvolver::step`).
    pub fn step(&mut self, dt: f64, tau: f64) -> Result<(), String> {
        execute(Plan::one_box(), dt, &mut OnePeriodic { g: self, tau })
    }

    /// [`Self::step`] in the order written by hand, for the comparison of `examples/step_list_speed.rs` only.
    pub fn step_by_hand(&mut self, dt: f64, tau: f64) -> Result<(), String> {
        self.copy(true)?;
        self.rhs(tau)?;
        self.copy(false)?;
        self.axpy_to(false, 0.5 * dt)?;
        self.rhs(tau + 0.5 * dt)?;
        self.acc_add(2.0)?;
        self.axpy_to(false, 0.5 * dt)?;
        self.rhs(tau + 0.5 * dt)?;
        self.acc_add(2.0)?;
        self.axpy_to(false, dt)?;
        self.rhs(tau + dt)?;
        self.acc_add(1.0)?;
        self.axpy_to(true, dt / 6.0)?;
        self.end_step()
    }

    fn end_step(&mut self) -> Result<(), String> {
        // (the ghost layers are filled before they are read)
        let np = self.n + 2 * GHOST;
        let own = Region { first: (GHOST * np + GHOST) * np + GHOST, across: [np; 2], points: np.pow(3), size: [self.n; 3] };
        self.z.end_step_in(&self.params, own)
    }

    /// The bytes of its arrays on the card (every field named, as in [`GpuZ4c::held`]).
    pub fn held(&self) -> u64 {
        let Self { z, n: _, h: _, nf: _, params: _, eps_ko: _, gauge: _, fluid: _, q, y0, acc, f_fill: _, f_prim: _, f_rhs: _, f_copy: _ } = self;
        z.held() + bytes(q) + bytes(y0) + bytes(acc)
    }

    /// Wait until the card has finished.
    pub fn synchronize(&self) -> Result<(), String> {
        self.z.gpu.stream.synchronize().map_err(err)
    }

    /// The state, point-major on the n³ box (as `Z4cGrid::raw`).
    pub fn download(&self, out: &mut [f64]) -> Result<(), String> {
        let np = self.n + 2 * GHOST;
        let mut padded = vec![0.0; np * np * np * self.nf];
        self.z.download_state(&mut padded)?;
        unpad(&padded, self.n, self.nf, out);
        Ok(())
    }

    /// Bytes on the GPU per padded point.
    pub fn bytes_per_point(nf: usize) -> usize {
        8 * (4 * nf + if nf > Z4C_FIELDS { 4 } else { 0 } + 1)
    }
}

/// The grid for [`execute`], its step beginning at time `tau`.
struct OnePeriodic<'a> {
    g: &'a mut GpuPeriodic,
    tau: f64,
}

impl CardBoxes for OnePeriodic<'_> {
    fn begin(&mut self, _b: BoxId) -> Result<(), String> {
        self.g.copy(true)
    }
    fn stage(&mut self, _b: BoxId, stage: usize, dt: f64) -> Result<(), String> {
        self.g.rhs(self.tau + NODES[stage] * dt)?;
        if stage == 0 { self.g.copy(false)? } else { self.g.acc_add(WEIGHTS[stage])? }
        if stage + 1 < WEIGHTS.len() { self.g.axpy_to(false, NODES[stage + 1] * dt) } else { self.g.axpy_to(true, dt / 6.0) }
    }
    fn finish(&mut self, _b: BoxId) -> Result<(), String> {
        self.g.end_step()
    }
}

impl CosmoStepper for GpuPeriodic {
    fn step(&mut self, dt: f64, tau: f64) -> Result<(), String> {
        GpuPeriodic::step(self, dt, tau)
    }
    fn download_into(&mut self, ev: &mut CosmoEvolver) -> Result<(), String> {
        self.download(ev.grid.raw_mut())
    }
}

/// The GPU stepper of cosmological runs (`RunOptions::cosmology_gpu`).
pub fn cosmo_stepper(ev: &CosmoEvolver) -> Result<Box<dyn CosmoStepper>, String> {
    if ev.exterior.is_some() {
        return Err("the GPU has no FLRW exterior yet (CosmoEvolver::exterior): run on the processor".into());
    }
    Ok(Box::new(GpuPeriodic::cosmology(ev)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use numerical_relativity::spacetime::cosmology::random_field::Lognormal;
    use numerical_relativity::spacetime::cosmology::{cosmo_params, initial};
    use numerical_relativity::spacetime::z4c::{Damping, Formulation as Scheme};

    fn differ(a: &[f64], b: &[f64]) -> usize {
        a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits() && !(**x == 0.0 && **y == 0.0)).count()
    }

    /// GF31: a periodic Z4c grid on the GPU, vacuum with the moving-puncture gauge (1+log, Gamma driver, shift
    /// advection) and Kreiss–Oliger dissipation, every scheme: every value equal to `Z4cGrid::step_rk4` of the
    /// periodic grid after several steps.
    #[test]
    fn gf31_periodic_z4c_equals_processor() {
        if !crate::gpu_available() {
            println!("GF31 skipped: no GPU device");
            return;
        }
        let n = 12;
        let h = 0.25;
        let l = n as f64 * h;
        let k = 2.0 * std::f64::consts::PI / l;
        for scheme in [Scheme::Z4c, Scheme::Bssn, Scheme::Ccz4] {
            let mut cpu = Z4cGrid::new(n, h, Z4cBoundary::Periodic);
            cpu.fill_from_adm(|x| {
                let s = (k * x[0]).sin() * (k * x[1]).cos();
                let c = (k * x[2]).cos();
                let g = [1.0 + 0.05 * s, 0.02 * c, 0.01 * s * c, 1.0 - 0.03 * c, 0.015 * s, 1.0 + 0.02 * s * c];
                let kk = [0.01 * c, -0.02 * s, 0.005, 0.03 * s * c, 0.01 * c, -0.02 * s];
                (g, kk, 1.0 + 0.1 * s * c, [0.02 * c, -0.01 * s, 0.015 * s * c])
            });
            let params = Z4cParams { formulation: scheme, damping: if scheme == Scheme::Bssn { Damping::NONE } else { Damping::default() }, ..Z4cParams::default() };
            let mut gpu = GpuPeriodic::vacuum(n, h, cpu.raw(), params, 0.1).unwrap();
            let dt = 0.25 * h;
            for _ in 0..4 {
                cpu.step_rk4(dt, &params, 0.1);
                gpu.step(dt, 0.0).unwrap();
            }
            let mut out = vec![0.0; cpu.raw().len()];
            gpu.download(&mut out).unwrap();
            let d = differ(cpu.raw(), &out);
            let change = cpu.raw().iter().enumerate().filter(|(i, _)| i % Z4C_FIELDS == Z_ALPHA).map(|(_, v)| (v - 1.0).abs()).fold(0.0, f64::max);
            println!("GF31 periodic vacuum Z4c on the GPU ({scheme:?}, {n}³, 1+log, Gamma driver, KO 0.1), 4 RK4 steps: {d} of {} values differ (max |α − 1| {change:.3})", out.len());
            assert_eq!(d, 0);
        }
    }

    /// GF32: the radiation-filled universe of a Gaussian curvature perturbation on the GPU (the fluid's WENO-Z5/HLLE
    /// fluxes and sources, its stress-energy in the Z4c equations, the cosmological lapse, periodic ghosts): every
    /// value equal to `CosmoEvolver::step` after several steps, BSSN and Z4c with dissipation.
    #[test]
    fn gf32_cosmology_equals_processor() {
        if !crate::gpu_available() {
            println!("GF32 skipped: no GPU device");
            return;
        }
        let gauge = CosmoGauge { h0: 10.0, mu_l: 4.0 };
        let spec = initial::CurvatureSpec { spectrum: Lognormal { amplitude: 0.05, width: 0.3, k_star: 2.0 }, seed: 11 };
        for (scheme, ko) in [(Scheme::Bssn, 0.0), (Scheme::Z4c, 0.05)] {
            let mut cpu = initial::build(12, 2.0 * std::f64::consts::PI, Some(&spec), cosmo_params(scheme, 0.02, 0.0), ko, gauge);
            let mut gpu = GpuPeriodic::cosmology(&cpu).unwrap();
            for _ in 0..4 {
                let dt = cpu.time_step(0.25, 0.01, 10.0);
                gpu.step(dt, cpu.tau).unwrap();
                cpu.step(dt);
            }
            let mut out = vec![0.0; cpu.grid.raw().len()];
            gpu.download(&mut out).unwrap();
            let d = differ(cpu.grid.raw(), &out);
            let vmax = cpu.primitives().iter().map(|q| q[1].abs()).fold(0.0, f64::max);
            println!(
                "GF32 radiation universe on the GPU ({scheme:?}, KO {ko}, 12³, A_ζ = 0.05), 4 RK4 steps to τ = {:.5}: {d} of {} values differ (max |v^x| {vmax:.2e}); {} bytes per point",
                cpu.tau,
                out.len(),
                GpuPeriodic::bytes_per_point(COSMO_FIELDS)
            );
            assert_eq!(d, 0);
        }
    }

    /// GF33: a cosmological run file (format 3, the registry's kinds, the one run loop) on the GPU (`gpu_options`):
    /// every series of its output (flrw, constraints, gw_spectrum and its _at and _k) computationally equivalent to the processor's
    /// run; stopped on the GPU and resumed on the processor, the same again. The FLRW exterior is refused on the GPU.
    #[test]
    fn gf33_cosmology_run_file_equals_processor() {
        if !crate::gpu_available() {
            println!("GF33 skipped: no GPU device");
            return;
        }
        let text = "format = 3\n[grid]\npoints = 10\nspacing = 0.6283185307179586\nboundary = \"periodic\"\n[initial_data]\nkind = \"curvature_perturbation\"\na_zeta = 1e-3\nsigma = 0.3\nk_star = 1.0\nh0 = 5.0\nseed = 4\n[evolution]\nt_end = 0.3\ndissipation = 0.02\nformulation = \"z4c\"\n[[observe]]\nkind = \"gw_spectrum\"\nevery = 0.1\n[[observe]]\nkind = \"flrw\"\nevery = 0.05\n[[observe]]\nkind = \"constraints\"\nevery = 0.1\n";
        let cpu = numerical_relativity::run::runfile::parse(text).unwrap();
        let gpu = numerical_relativity::run::runfile::parse(&format!("{text}[device]\nkind = \"gpu\"\n")).unwrap();
        let dir = std::env::temp_dir().join(format!("nr_gf33_{}", std::process::id()));
        numerical_relativity::run::runner::run(&cpu, "c", &dir.join("cpu"), &[], |_| {}).unwrap();
        numerical_relativity::run::runner::run_with(&gpu, "c", &dir.join("gpu"), &[], &crate::gpu_options(), |_| {}).unwrap();
        // stopped on the GPU after 20 steps, resumed on the processor
        numerical_relativity::run::runner::run_with(&gpu, "c", &dir.join("mixed"), &[], &crate::gpu_options().checkpoint_minutes(1e9).stop_after_steps(Some(20)), |_| {}).unwrap();
        numerical_relativity::run::runner::run(&cpu, "c", &dir.join("mixed"), &[], |_| {}).unwrap();
        let read = |d: &str| numerical_relativity::run::output::RunOutput::read(&dir.join(d).join("c.h5")).unwrap();
        let (a, b, m) = (read("cpu"), read("gpu"), read("mixed"));
        let mut rows = 0;
        for (name, s) in a.all_series() {
            assert_eq!(Some(s), b.series(name), "series {name} (GPU)");
            assert_eq!(Some(s), m.series(name), "series {name} (GPU, then processor)");
            rows += s.rows.len();
        }
        let ext = numerical_relativity::run::runfile::parse(&format!("{}[device]\nkind = \"gpu\"\n", text.replace("points = 10", "points = 16").replace("kind = \"curvature_perturbation\"\na_zeta = 1e-3\nsigma = 0.3\nk_star = 1.0", "kind = \"curvature_bump\"\namplitude = 1e-3\nwidth = 0.5").replace("seed = 4\n", "[cosmology]\nexterior = \"flrw\"\n")));
        assert!(ext.unwrap_err().contains("exterior"));
        std::fs::remove_dir_all(&dir).ok();
        println!("GF33 cosmological run file on the GPU (10³, Z4c, KO 0.02): {rows} rows of {} series equal to the processor's, also stopped on the GPU and resumed on the processor", a.all_series().count());
    }

    /// GF36: the `fields` observer of a cosmological run (δ, every component of h^TT, the gauge quantities; a plane and
    /// the volume): the files of the GPU's run equal the processor's byte for byte, and the other series are those of
    /// the GPU's run without it.
    #[test]
    fn gf36_cosmology_fields_equal_processor() {
        if !crate::gpu_available() {
            println!("GF36 skipped: no GPU device");
            return;
        }
        let bare = "format = 3\n[grid]\npoints = 10\nspacing = 0.6283185307179586\nboundary = \"periodic\"\n[initial_data]\nkind = \"curvature_perturbation\"\na_zeta = 1e-3\nsigma = 0.3\nk_star = 1.0\nh0 = 5.0\nseed = 4\n[evolution]\nt_end = 0.3\ndissipation = 0.0\nformulation = \"bssn\"\n[[observe]]\nkind = \"gw_spectrum\"\nevery = 0.1\n[[observe]]\nkind = \"flrw\"\nevery = 0.05\n";
        let all = numerical_relativity::spacetime::cosmology::fields::FIELDS.map(|f| format!("\"{f}\"")).join(", ");
        let text = format!("{bare}[[observe]]\nkind = \"fields\"\nevery = 0.05\nplane = \"xy\"\n[[observe]]\nkind = \"fields\"\nevery = 0.05\nfields = [{all}]\n");
        let on = |t: &str, gpu: bool| numerical_relativity::run::runfile::parse(&format!("{t}[device]\nkind = \"{}\"\n", if gpu { "gpu" } else { "cpu" })).unwrap();
        let dir = std::env::temp_dir().join(format!("nr_gf36_{}", std::process::id()));
        numerical_relativity::run::runner::run(&on(&text, false), "c", &dir.join("cpu"), &[], |_| {}).unwrap();
        numerical_relativity::run::runner::run_with(&on(&text, true), "c", &dir.join("gpu"), &[], &crate::gpu_options(), |_| {}).unwrap();
        numerical_relativity::run::runner::run_with(&on(bare, true), "c", &dir.join("bare"), &[], &crate::gpu_options(), |_| {}).unwrap();
        let read = |d: &str| numerical_relativity::run::output::RunOutput::read(&dir.join(d).join("c.h5")).unwrap();
        let (a, b, c) = (read("cpu"), read("gpu"), read("bare"));
        for (name, s) in a.all_series() {
            assert_eq!(Some(s), b.series(name), "series {name} (GPU)");
        }
        for (name, s) in c.all_series() {
            assert_eq!(Some(s), b.series(name), "series {name} (GPU, without the fields)");
        }
        let mut files = 0;
        for entry in std::fs::read_dir(dir.join("cpu")).unwrap().map(|e| e.unwrap().path()).filter(|p| p.is_dir() && p.file_name().unwrap().to_str().unwrap().starts_with("c_fields")) {
            for f in std::fs::read_dir(&entry).unwrap().map(|e| e.unwrap().path()) {
                let other = dir.join("gpu").join(entry.file_name().unwrap()).join(f.file_name().unwrap());
                assert_eq!(std::fs::read(&f).unwrap(), std::fs::read(&other).unwrap(), "{}", other.display());
                files += 1;
            }
        }
        assert!(files >= 4, "{files}");
        std::fs::remove_dir_all(&dir).ok();
        println!("GF36 field output of a cosmological run on the GPU: {files} files equal to the processor's byte for byte, every other series as without it");
    }
}
