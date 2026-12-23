//! The initial-data solve on the GPU: the conjugate-gradient iterations of the Poisson
//! problems in the conformal transverse-traceless (CTT) solve run on the graphics card, computationally equivalent to the
//! processor's (identical to the last bit; kernels in `poisson.cu`).
//!
//! Where the time goes: a CTT solve ([`numerical_relativity::initial_data::einstein_maxwell::solve_with_momentum`]) is four
//! linear Poisson solves for the momentum constraint and one per fixed-point step of the Hamiltonian
//! constraint, each by plain conjugate gradients with hundreds of iterations (about 1 200 on 339³ points);
//! every iteration is a Laplacian, two dot products and three vector updates over the whole grid. The work
//! around them (sources, boundary values, Ā_ij) is a few passes per solve, so the iterations are well over
//! 95% of the time, and only they move to the card. The set-up and the finishing step are the processor's
//! own code ([`DirichletSystem`]), shared by both.
//!
//! Computational equivalence:
//! - the kernels do the processor's operations in its order, compiled without fused multiply-add;
//! - the dot products are summed in the fixed order of [`numerical_relativity::initial_data::poisson::dot`]: every kernel
//!   runs [`DOT_PARTIALS`] threads, thread k visits the points k, k + K, k + 2K, … and adds its products
//!   in that order; the partial sums are copied to the host and added there by [`sum_partials`], the
//!   processor's own function;
//! - the scalars α and β, and the stopping test, are computed on the host as on the processor.
//!
//! Only plain conjugate gradients ([`numerical_relativity::initial_data::poisson::PoissonMethod::ConjugateGradient`], which
//! older results use) is on the card; the multigrid-preconditioned method stays on the processor.

use crate::device::{self, CudaFunction, CudaSlice, LaunchConfig, PushKernelArg};
use crate::Gpu;
use numerical_relativity::initial_data::einstein_maxwell::{solve_with_momentum_using, MomentumData};
use numerical_relativity::initial_data::poisson::{free_space_boundary, laplacian_scale, sum_partials, DirichletSystem, PoissonSolution, DOT_PARTIALS, RESIDUAL_ACCEPTED};

/// The kernel source.
pub(crate) const POISSON_SRC: &str = include_str!("poisson.cu");

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// Exactly [`DOT_PARTIALS`] threads, 256 per block.
fn partial_threads() -> LaunchConfig {
    let threads = 256u32;
    LaunchConfig { grid_dim: (DOT_PARTIALS.div_ceil(threads as usize) as u32, 1, 1), block_dim: (threads, 1, 1), shared_mem_bytes: 0 }
}

/// Plain conjugate gradients for the Poisson problems of one n³ grid on the GPU: the work vectors stay on
/// the card from one solve to the next.
pub struct GpuPoisson {
    gpu: Gpu,
    n: usize,
    h: f64,
    u: CudaSlice<f64>,
    r: CudaSlice<f64>,
    p: CudaSlice<f64>,
    ap: CudaSlice<f64>,
    partial: CudaSlice<f64>,
    partial_host: Vec<f64>,
    f_apply: CudaFunction,
    f_update: CudaFunction,
    f_direction: CudaFunction,
}

impl GpuPoisson {
    /// Open the GPU and allocate the four work vectors of an n³ grid with spacing h (32 n³ bytes).
    pub fn new(n: usize, h: f64) -> Result<Self, String> {
        let gpu = Gpu::new()?;
        let k = gpu.load(POISSON_SRC, &["cg_apply_dot", "cg_update_dot", "cg_direction"])?;
        let npts = n * n * n;
        let s = gpu.stream.clone();
        Ok(Self {
            n,
            h,
            u: s.alloc_zeros::<f64>(npts).map_err(err)?,
            r: s.alloc_zeros::<f64>(npts).map_err(err)?,
            p: s.alloc_zeros::<f64>(npts).map_err(err)?,
            ap: s.alloc_zeros::<f64>(npts).map_err(err)?,
            partial: s.alloc_zeros::<f64>(DOT_PARTIALS).map_err(err)?,
            partial_host: vec![0.0; DOT_PARTIALS],
            f_apply: k[0].clone(),
            f_update: k[1].clone(),
            f_direction: k[2].clone(),
            gpu,
        })
    }

    /// The dot product whose partial sums the last kernel wrote ([`sum_partials`] on the host).
    fn finish_dot(&mut self) -> Result<f64, String> {
        let s = &self.gpu.stream;
        s.memcpy_dtoh(&self.partial, &mut self.partial_host[..]).map_err(err)?;
        s.synchronize().map_err(err)?;
        Ok(sum_partials(&self.partial_host))
    }

    /// ap = −∇²p; returns p·ap.
    fn apply_dot(&mut self) -> Result<f64, String> {
        let (n, c, k) = (self.n as i32, laplacian_scale(self.h), DOT_PARTIALS as i64);
        let mut b = self.gpu.stream.launch_builder(&self.f_apply);
        b.arg(&self.p);
        b.arg(&mut self.ap);
        b.arg(&n);
        b.arg(&c);
        b.arg(&k);
        b.arg(&mut self.partial);
        unsafe { b.launch(partial_threads()) }.map_err(err)?;
        self.finish_dot()
    }

    /// u += α p, r −= α ap; returns r·r.
    fn update_dot(&mut self, alpha: f64) -> Result<f64, String> {
        let (npts, k) = (self.n.pow(3) as i64, DOT_PARTIALS as i64);
        let mut b = self.gpu.stream.launch_builder(&self.f_update);
        b.arg(&mut self.u);
        b.arg(&mut self.r);
        b.arg(&self.p);
        b.arg(&self.ap);
        b.arg(&alpha);
        b.arg(&npts);
        b.arg(&k);
        b.arg(&mut self.partial);
        unsafe { b.launch(partial_threads()) }.map_err(err)?;
        self.finish_dot()
    }

    /// p = r + β p.
    fn direction(&mut self, beta: f64) -> Result<(), String> {
        let (npts, k) = (self.n.pow(3) as i64, DOT_PARTIALS as i64);
        let mut b = self.gpu.stream.launch_builder(&self.f_direction);
        b.arg(&mut self.p);
        b.arg(&self.r);
        b.arg(&beta);
        b.arg(&npts);
        b.arg(&k);
        unsafe { b.launch(partial_threads()) }.map(|_| ()).map_err(err)
    }

    /// Solve the system to relative residual `tol` (or `max_iter` iterations) by plain conjugate
    /// gradients: [`numerical_relativity::initial_data::poisson::solve_dirichlet`] with
    /// [`numerical_relativity::initial_data::poisson::PoissonMethod::ConjugateGradient`], computationally equivalent.
    pub fn solve(&mut self, system: &DirichletSystem, tol: f64, max_iter: usize) -> Result<PoissonSolution, String> {
        assert_eq!((system.n, system.h), (self.n, self.h), "the system belongs to another grid");
        let s = self.gpu.stream.clone();
        // u = 0, r = p = b, r·r on the host (the processor's dot of the same b).
        s.memset_zeros(&mut self.u).map_err(err)?;
        s.memcpy_htod(&system.b[..], &mut self.r).map_err(err)?;
        s.memcpy_dtod(&self.r, &mut self.p).map_err(err)?;
        let mut rr = numerical_relativity::initial_data::poisson::dot(&system.b, &system.b);
        let mut iterations = 0;
        while iterations < max_iter && rr.sqrt() / system.bnorm > tol {
            let alpha = rr / self.apply_dot()?;
            let rr_new = self.update_dot(alpha)?;
            let beta = rr_new / rr;
            self.direction(beta)?;
            rr = rr_new;
            iterations += 1;
        }
        let mut u = vec![0.0; self.n.pow(3)];
        s.memcpy_dtoh(&self.u, &mut u[..]).map_err(err)?;
        s.synchronize().map_err(err)?;
        Ok(system.solution(&u, iterations, rr))
    }

    /// [`numerical_relativity::initial_data::poisson::solve_free_space`] with plain conjugate gradients, on the GPU.
    pub fn solve_free_space(&mut self, f: &[f64], tol: f64, max_iter: usize) -> Result<PoissonSolution, String> {
        let system = DirichletSystem::new(f, self.n, self.h, free_space_boundary(f, self.n, self.h));
        self.solve(&system, tol, max_iter)
    }
}

/// The CTT solve with its Poisson iterations on the GPU: computationally equivalent to
/// [`numerical_relativity::initial_data::einstein_maxwell::solve_with_momentum`] with
/// [`numerical_relativity::initial_data::poisson::PoissonMethod::ConjugateGradient`]; a
/// linear solve that does not converge is an error there too.
pub fn solve_with_momentum(n: usize, h: f64, em: impl Fn([f64; 3]) -> ([f64; 3], [f64; 3]), tol: f64, max_iter: usize) -> Result<MomentumData, String> {
    let mut gpu = GpuPoisson::new(n, h)?;
    // The tolerance and iteration limit of every linear solve, as in initial_data.
    solve_with_momentum_using(n, h, em, tol, max_iter, |f| gpu.solve_free_space(f, 1e-13, 20_000)?.reached(RESIDUAL_ACCEPTED))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gpu_available;
    use numerical_relativity::initial_data::poisson::{solve_free_space, PoissonMethod};

    /// Conformal fields with momentum, as in the CTT test I3: Ē = ∇ × (ẑ g), B̄ = ∇ × (x̂ g),
    /// g = A e^{−r²/s²}.
    fn moving_pulse(x: [f64; 3]) -> ([f64; 3], [f64; 3]) {
        let (amp, s) = (0.3, 1.0);
        let g = amp * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) / (s * s)).exp();
        let k = -2.0 / (s * s) * g;
        ([k * x[1], -k * x[0], 0.0], [0.0, k * x[2], -k * x[1]])
    }

    /// Number of values that differ in their bits, and the largest difference.
    fn compare(a: &[f64], b: &[f64]) -> (usize, f64) {
        assert_eq!(a.len(), b.len());
        a.iter().zip(b).fold((0, 0.0f64), |(c, m), (x, y)| if x.to_bits() == y.to_bits() { (c, m) } else { (c + 1, m.max((x - y).abs())) })
    }

    /// GP15: a free-space Poisson solve by plain CG on the GPU is computationally equivalent to the processor's
    /// (`solve_free_space`, `PoissonMethod::ConjugateGradient`): every value of φ, the
    /// iteration count and the residual. n = 65 (274 625 points), so the reduction order spans several
    /// rows of the 65 536 partial sums.
    #[test]
    fn gpu_poisson_matches_cpu() {
        if !gpu_available() {
            println!("GP15 skipped: no GPU device");
            return;
        }
        let (n, half, s) = (65, 6.0, 0.7);
        let h = 2.0 * half / (n - 1) as f64;
        let c = |i: usize| numerical_relativity::spacetime::boundary::coord(i, n, h);
        let f: Vec<f64> = (0..n * n * n)
            .map(|p| {
                let x = [c(p / (n * n)), c((p / n) % n) - 0.4, c(p % n) + 0.3];
                4.0 * std::f64::consts::PI * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) / (s * s)).exp() * (1.0 + 0.2 * x[0])
            })
            .collect();
        let cpu = solve_free_space(&f, n, h, 1e-13, 20_000, PoissonMethod::ConjugateGradient);
        let gpu = GpuPoisson::new(n, h).unwrap().solve_free_space(&f, 1e-13, 20_000).unwrap();
        let (differ, max) = compare(&cpu.phi, &gpu.phi);
        println!(
            "GP15 GPU vs CPU Poisson (plain CG), n = {n}: {} vs {} iterations, residual {:.3e} vs {:.3e}; {differ} of {} values differ (max {max:.1e})",
            gpu.iterations, cpu.iterations, gpu.relative_residual, cpu.relative_residual, cpu.phi.len()
        );
        assert_eq!(gpu.iterations, cpu.iterations);
        assert_eq!(gpu.relative_residual.to_bits(), cpu.relative_residual.to_bits());
        assert_eq!(differ, 0, "the GPU solve differs from the processor's");
    }

    /// The CTT data on the processor and on the GPU, with the wall time of each.
    fn ctt_both(n: usize) -> (MomentumData, MomentumData, f64, f64) {
        let h = 12.0 / (n - 1) as f64;
        let t = std::time::Instant::now();
        let cpu = numerical_relativity::initial_data::einstein_maxwell::solve_with_momentum(n, h, moving_pulse, 1e-12, 100, PoissonMethod::ConjugateGradient).unwrap();
        let t_cpu = t.elapsed().as_secs_f64();
        let t = std::time::Instant::now();
        let gpu = solve_with_momentum(n, h, moving_pulse, 1e-12, 100).unwrap();
        (cpu, gpu, t_cpu, t.elapsed().as_secs_f64())
    }

    /// Every value of ψ and Ā_ij, the ADM mass and the iteration count must be equal.
    fn assert_ctt_equal(label: &str, n: usize, cpu: &MomentumData, gpu: &MomentumData, t_cpu: f64, t_gpu: f64) {
        let (dpsi, mpsi) = compare(&cpu.psi, &gpu.psi);
        let flat = |d: &MomentumData| d.a_bar.iter().flatten().copied().collect::<Vec<f64>>();
        let (da, ma) = compare(&flat(cpu), &flat(gpu));
        println!(
            "{label} GPU vs CPU CTT solve, n = {n}: {} vs {} fixed-point iterations, M = {:.12e} vs {:.12e}; ψ: {dpsi} values differ (max {mpsi:.1e}), Ā: {da} (max {ma:.1e}); CPU {t_cpu:.1} s, GPU {t_gpu:.1} s",
            gpu.iterations, cpu.iterations, gpu.adm_mass, cpu.adm_mass
        );
        assert_eq!(gpu.iterations, cpu.iterations);
        assert_eq!(gpu.adm_mass.to_bits(), cpu.adm_mass.to_bits());
        assert_eq!((dpsi, da), (0, 0), "the GPU CTT data differ from the processor's");
    }

    /// A linear solve on the card that does not converge ends the constraint solve with its residual.
    #[test]
    fn a_linear_solve_that_fails_ends_the_constraint_solve() {
        if !gpu_available() {
            println!("skipped: no GPU device");
            return;
        }
        let em = |x: [f64; 3]| if x == [0.0; 3] { ([f64::NAN; 3], [0.0; 3]) } else { moving_pulse(x) };
        let e = solve_with_momentum(17, 0.75, em, 1e-10, 100).unwrap_err();
        assert!(e.contains("relative residual of NaN"), "{e}");
    }

    /// GP16: the CTT solve with its Poisson iterations on the GPU is computationally equivalent to the processor's:
    /// every value of ψ and Ā_ij, the ADM mass and the iteration count (n = 65).
    #[test]
    fn gpu_ctt_matches_cpu() {
        if !gpu_available() {
            println!("GP16 skipped: no GPU device");
            return;
        }
        let n = 65;
        let (cpu, gpu, t_cpu, t_gpu) = ctt_both(n);
        assert_ctt_equal("GP16", n, &cpu, &gpu, t_cpu, t_gpu);
    }

    /// GP17: the same at n = 129 (2.1 M points, 33 rows of partial sums), with the wall times of both
    /// (the speed-up is reported, not asserted). About a minute on the processor.
    #[test]
    fn gpu_ctt_speed_and_equality() {
        if !gpu_available() {
            println!("GP17 skipped: no GPU device");
            return;
        }
        let n = 129;
        let (cpu, gpu, t_cpu, t_gpu) = ctt_both(n);
        assert_ctt_equal("GP17", n, &cpu, &gpu, t_cpu, t_gpu);
        println!("GP17 speed-up of the CTT solve: {:.1}×", t_cpu / t_gpu);
    }
}
