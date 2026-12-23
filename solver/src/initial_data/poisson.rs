//! Poisson solver ∇²φ = f on the uniform grid (conjugate gradients, plain or
//! multigrid-preconditioned).
//!
//! Used for initial data: the linear-gravity starting data of M3, the constraint
//! equations of M7 and the Bowen–York punctures.
//!
//! The Laplacian is the same 4th-order 5-point-per-axis stencil the evolution
//! uses, so the solution is consistent with the evolved equations to round-off.
//! Unknowns are the points `[2, n−2)³`; the two outermost layers hold Dirichlet
//! values. For a source of compact support those are set from the multipole
//! expansion of the free-space solution,
//! ```text
//!   φ(x) = −(1/4π) ∫ f(x′)/|x − x′| d³x′ ≈ −(1/4π) [ M/r + D·x/r³ ],
//!   M = ∫ f,  D = ∫ f x′,
//! ```
//! so the error from truncating the domain falls like 1/r³ at the boundary.
//! Coordinates are grid-centred ([`crate::spacetime::boundary::coord`]).
//!
//! The linear system is solved by conjugate gradients (CG), either plain or
//! preconditioned with one multigrid V-cycle ([`PoissonMethod`]). Both stop at the
//! same relative residual of the 4th-order system, so they agree to the tolerance;
//! the preconditioned one needs a few iterations where plain CG needs hundreds.
//!
//! Dot products are summed in a fixed order ([`dot`]), so a solve gives the same bits on any
//! number of threads, and the GPU's plain CG (crate `numerical-relativity-gpu`)
//! gives the same bits as this one.

use crate::spacetime::boundary::coord;
use crate::initial_data::multigrid::VCycle;
use rayon::prelude::*;

/// How [`solve_dirichlet`] solves its linear system. Both methods stop at the same
/// relative residual, so their solutions differ only at the level of the tolerance.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PoissonMethod {
    /// Plain conjugate gradients. Data recorded with it (run-file
    /// format 1) uses this, so its results stay byte-identical.
    ConjugateGradient,
    /// Conjugate gradients preconditioned with one multigrid V-cycle of the
    /// 2nd-order Laplacian ([`crate::initial_data::multigrid`]); far fewer iterations. The default.
    #[default]
    Multigrid,
}

/// Width of the Dirichlet layer (reach of the 4th-order stencil).
const DIRICHLET: usize = 2;

/// Result of a solve.
#[derive(Debug, Clone)]
pub struct PoissonSolution {
    /// φ on all n³ points (flat, stride 1).
    pub phi: Vec<f64>,
    pub iterations: usize,
    /// Final residual ‖∇²φ − f‖₂ / ‖f‖₂ over the unknowns.
    pub relative_residual: f64,
}

/// The largest relative residual at which a solve inside a constraint solver ([`crate::initial_data::einstein_maxwell`],
/// the punctures' nested boxes) is accepted: far above what a converged solve leaves (they are asked for 10⁻¹³), far
/// below the discretisation's error.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const RESIDUAL_ACCEPTED: f64 = 1e-10;

impl PoissonSolution {
    /// φ, if the relative residual is at most `most`: a solve that stopped at its largest number of iterations is not a
    /// solution, and nothing else says so.
    pub fn reached(self, most: f64) -> Result<Vec<f64>, String> {
        match self.relative_residual <= most {
            true => Ok(self.phi),
            false => Err(format!("the Poisson solve stopped after {} iterations at a relative residual of {:e} (at most {most:e} is needed)", self.iterations, self.relative_residual)),
        }
    }
}

#[inline]
fn idx(n: usize, ix: usize, iy: usize, iz: usize) -> usize {
    (ix * n + iy) * n + iz
}

/// 4th-order Laplacian of `u` at every unknown point (zero elsewhere).
fn laplacian(u: &[f64], n: usize, h: f64) -> Vec<f64> {
    let c = laplacian_scale(h);
    let r = DIRICHLET..n - DIRICHLET;
    let mut out = vec![0.0; u.len()];
    out.par_chunks_mut(n * n).enumerate().for_each(|(ix, slab)| {
        if !r.contains(&ix) {
            return;
        }
        for iy in r.clone() {
            for iz in r.clone() {
                let u0 = u[idx(n, ix, iy, iz)];
                let d2 = |p2: f64, p1: f64, m1: f64, m2: f64| -p2 + 16.0 * p1 - 30.0 * u0 + 16.0 * m1 - m2;
                let s = d2(u[idx(n, ix + 2, iy, iz)], u[idx(n, ix + 1, iy, iz)], u[idx(n, ix - 1, iy, iz)], u[idx(n, ix - 2, iy, iz)])
                    + d2(u[idx(n, ix, iy + 2, iz)], u[idx(n, ix, iy + 1, iz)], u[idx(n, ix, iy - 1, iz)], u[idx(n, ix, iy - 2, iz)])
                    + d2(u[idx(n, ix, iy, iz + 2)], u[idx(n, ix, iy, iz + 1)], u[idx(n, ix, iy, iz - 1)], u[idx(n, ix, iy, iz - 2)]);
                slab[iy * n + iz] = c * s;
            }
        }
    });
    out
}

fn is_unknown(n: usize, ix: usize, iy: usize, iz: usize) -> bool {
    let r = DIRICHLET..n - DIRICHLET;
    r.contains(&ix) && r.contains(&iy) && r.contains(&iz)
}

/// Number of partial sums of [`dot`]: the fixed reduction order shared with the GPU solve.
pub const DOT_PARTIALS: usize = 1 << 16;

/// Dot product a·b in a fixed order, the same on every machine and thread count (rayon's own
/// `sum` splits the work where threads happen to steal it, so its rounding varies from run to
/// run). Partial sum k adds the products of the points k, k + K, k + 2K, … in that order, from
/// +0.0, with K = [`DOT_PARTIALS`]; [`sum_partials`] adds the K partial sums in order. The GPU
/// solve (crate `numerical-relativity-gpu`) computes the same partial sums, one thread each, and
/// adds them on the host with [`sum_partials`], so both are computationally equivalent (identical to the last bit).
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    const BLOCK: usize = 1024;
    let len = a.len();
    let mut partial = vec![0.0; DOT_PARTIALS];
    partial.par_chunks_mut(BLOCK).enumerate().for_each(|(c, out)| {
        // Points c·BLOCK + j·K + t for t in 0..BLOCK: row j of this block's partial sums.
        let mut start = c * BLOCK;
        while start < len {
            let end = (start + BLOCK).min(len);
            for ((s, x), y) in out.iter_mut().zip(&a[start..end]).zip(&b[start..end]) {
                *s += x * y;
            }
            start += DOT_PARTIALS;
        }
    });
    sum_partials(&partial)
}

/// The sum of the partial sums of [`dot`], in order from +0.0.
pub fn sum_partials(partial: &[f64]) -> f64 {
    partial.iter().fold(0.0, |s, v| s + v)
}

/// The multigrid cube of the unknowns and the inner Dirichlet layer: grid indices
/// `[1, n−1)` per axis, i.e. n − 3 intervals, the outer nodes being boundary.
pub(crate) fn to_multigrid(r: &[f64], n: usize) -> Vec<f64> {
    let m = n - 2;
    (0..m * m * m).into_par_iter().map(|q| r[idx(n, q / (m * m) + 1, (q / m) % m + 1, q % m + 1)]).collect()
}

/// Inverse of [`to_multigrid`]: zero outside the cube.
pub(crate) fn from_multigrid(e: &[f64], n: usize) -> Vec<f64> {
    let m = n - 2;
    let mut out = vec![0.0; n * n * n];
    out.par_chunks_mut(n * n).enumerate().skip(1).take(m).for_each(|(ix, slab)| {
        for iy in 1..n - 1 {
            for iz in 1..n - 1 {
                slab[iy * n + iz] = e[((ix - 1) * m + iy - 1) * m + iz - 1];
            }
        }
    });
    out
}

/// The linear system of a Dirichlet problem ∇²φ = f: φ = φ_b + u, where φ_b carries the
/// boundary values (zero inside) and u vanishes on the boundary, so that A u = b with
/// A = −∇² (symmetric positive definite on the unknowns) and b = −(f − ∇²φ_b) on the unknowns.
///
/// The processor's [`solve_dirichlet`] and the GPU solve share this set-up and [`Self::solution`],
/// so that only the conjugate-gradient iteration differs in where it runs.
#[derive(Debug, Clone)]
pub struct DirichletSystem {
    pub n: usize,
    pub h: f64,
    /// The boundary values on the two outermost layers, zero on the unknowns.
    pub phi_b: Vec<f64>,
    /// The right-hand side b, zero outside the unknowns.
    pub b: Vec<f64>,
    /// ‖b‖₂ (at least 1e-300): the scale of the relative residual.
    pub bnorm: f64,
}

impl DirichletSystem {
    /// The system for source `f` (on all n³ points; values outside the unknowns are ignored) and
    /// Dirichlet values `boundary(x)` on the two outermost layers.
    pub fn new(f: &[f64], n: usize, h: f64, boundary: impl Fn([f64; 3]) -> f64) -> Self {
        assert_eq!(f.len(), n * n * n);
        assert!(n > 2 * DIRICHLET, "grid too small");
        let mut phi_b = vec![0.0; f.len()];
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    if !is_unknown(n, ix, iy, iz) {
                        phi_b[idx(n, ix, iy, iz)] = boundary([coord(ix, n, h), coord(iy, n, h), coord(iz, n, h)]);
                    }
                }
            }
        }
        let lap_b = laplacian(&phi_b, n, h);
        let mask: Vec<f64> = (0..f.len())
            .map(|p| {
                let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
                if is_unknown(n, ix, iy, iz) { 1.0 } else { 0.0 }
            })
            .collect();
        let b: Vec<f64> = (0..f.len()).map(|p| -(f[p] - lap_b[p]) * mask[p]).collect();
        let bnorm = dot(&b, &b).sqrt().max(1e-300);
        Self { n, h, phi_b, b, bnorm }
    }

    /// The solution φ = φ_b + u from the solved u, with the iteration count and the final r·r.
    pub fn solution(&self, u: &[f64], iterations: usize, rr: f64) -> PoissonSolution {
        let phi: Vec<f64> = self.phi_b.iter().zip(u).map(|(a, b)| a + b).collect();
        PoissonSolution { phi, iterations, relative_residual: rr.sqrt() / self.bnorm }
    }
}

/// The coefficient 1/(12h²) of the 4th-order Laplacian ([`laplacian`]).
pub fn laplacian_scale(h: f64) -> f64 {
    1.0 / (12.0 * h * h)
}

/// Solve ∇²φ = f with Dirichlet values `boundary(x)` on the two outermost
/// layers, to relative residual `tol` (or `max_iter` iterations), by `method`.
///
/// `f` is given on all n³ points (values outside the unknowns are ignored).
pub fn solve_dirichlet(
    f: &[f64],
    n: usize,
    h: f64,
    boundary: impl Fn([f64; 3]) -> f64,
    tol: f64,
    max_iter: usize,
    method: PoissonMethod,
) -> PoissonSolution {
    let system = DirichletSystem::new(f, n, h, boundary);
    let b = &system.b;
    let fnorm = system.bnorm;

    let apply = |u: &[f64]| -> Vec<f64> { laplacian(u, n, h).into_iter().map(|v| -v).collect() };

    // Preconditioner z = M r: one V-cycle for the 2nd-order operator on the
    // unknowns (zero Dirichlet values on layer 1); none for plain CG (z = r).
    let vcycle = match method {
        PoissonMethod::ConjugateGradient => None,
        PoissonMethod::Multigrid => Some(VCycle::new(n - 3, h)),
    };
    let precondition = |r: &[f64]| vcycle.as_ref().map(|v| from_multigrid(&v.apply(&to_multigrid(r, n)), n));

    // Plain CG here is mirrored step by step by the GPU solve (crate `numerical-relativity-gpu`,
    // `poisson.cu`): change both together.
    let mut u = vec![0.0; f.len()];
    let mut r = b.clone();
    let z = precondition(&r);
    let mut p = z.clone().unwrap_or_else(|| r.clone());
    let mut rr = dot(&r, &r);
    let mut rz = z.as_ref().map_or(rr, |z| dot(&r, z));
    let mut iterations = 0;
    while iterations < max_iter && rr.sqrt() / fnorm > tol {
        let ap = apply(&p);
        let alpha = rz / dot(&p, &ap);
        u.par_iter_mut().zip(&p).for_each(|(u, p)| *u += alpha * p);
        r.par_iter_mut().zip(&ap).for_each(|(r, ap)| *r -= alpha * ap);
        rr = dot(&r, &r);
        let z = precondition(&r);
        let z: &[f64] = z.as_deref().unwrap_or(&r);
        // Plain CG: r·z = r·r, reuse it (keeps the arithmetic of the original CG).
        let rz_new = if vcycle.is_some() { dot(&r, z) } else { rr };
        let beta = rz_new / rz;
        p.par_iter_mut().zip(z).for_each(|(p, z)| *p = z + beta * *p);
        rz = rz_new;
        iterations += 1;
    }
    system.solution(&u, iterations, rr)
}

/// Dirichlet values for a source of (effectively) compact support: the monopole + dipole
/// free-space expansion −(1/4π)[M/r + D·x/r³], M = ∫f, D = ∫f x.
pub fn free_space_boundary(f: &[f64], n: usize, h: f64) -> impl Fn([f64; 3]) -> f64 {
    let h3 = h * h * h;
    let mut m = 0.0;
    let mut d = [0.0; 3];
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let v = f[idx(n, ix, iy, iz)] * h3;
                m += v;
                let x = [coord(ix, n, h), coord(iy, n, h), coord(iz, n, h)];
                for k in 0..3 {
                    d[k] += v * x[k];
                }
            }
        }
    }
    let four_pi = 4.0 * std::f64::consts::PI;
    move |x: [f64; 3]| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        -(m / r + (d[0] * x[0] + d[1] * x[1] + d[2] * x[2]) / (r * r * r)) / four_pi
    }
}

/// Solve ∇²φ = f for a source of (effectively) compact support, with
/// boundary values from the monopole + dipole free-space expansion ([`free_space_boundary`]).
pub fn solve_free_space(f: &[f64], n: usize, h: f64, tol: f64, max_iter: usize, method: PoissonMethod) -> PoissonSolution {
    solve_dirichlet(f, n, h, free_space_boundary(f, n, h), tol, max_iter, method)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    /// [`dot`] follows its documented order exactly (partial sums over the points k, k + K, …,
    /// then the partial sums in order), whatever the thread count; the GPU solve relies on it.
    #[test]
    fn dot_has_the_documented_order() {
        let len = 3 * DOT_PARTIALS + 12_345;
        let a: Vec<f64> = (0..len).map(|i| ((i as f64) * 0.37).sin() * 1e3).collect();
        let b: Vec<f64> = (0..len).map(|i| ((i as f64) * 0.11).cos() + 1e-9 * i as f64).collect();
        let partial: Vec<f64> = (0..DOT_PARTIALS).map(|k| (k..len).step_by(DOT_PARTIALS).fold(0.0, |s, i| s + a[i] * b[i])).collect();
        let expected = sum_partials(&partial);
        assert_eq!(dot(&a, &b).to_bits(), expected.to_bits());
        let one_thread = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap().install(|| dot(&a, &b));
        assert_eq!(one_thread.to_bits(), expected.to_bits());
    }

    /// Manufactured solution: φ_exact = e^{−|x−c|²/s²}, f = ∇²φ_exact, with
    /// exact Dirichlet values. Returns the max error of the solve.
    fn gaussian_case(n: usize) -> f64 {
        let s = 0.8;
        let half = 5.0;
        let h = 2.0 * half / (n - 1) as f64;
        let c = [0.3, -0.2, 0.1];
        let exact = |x: [f64; 3]| {
            let r2 = (x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2);
            (-r2 / (s * s)).exp()
        };
        // ∇² e^{−r²/s²} = (4r²/s⁴ − 6/s²) e^{−r²/s²}
        let lap = |x: [f64; 3]| {
            let r2 = (x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2);
            (4.0 * r2 / s.powi(4) - 6.0 / (s * s)) * (-r2 / (s * s)).exp()
        };
        let mut f = vec![0.0; n * n * n];
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    f[idx(n, ix, iy, iz)] = lap([coord(ix, n, h), coord(iy, n, h), coord(iz, n, h)]);
                }
            }
        }
        let sol = solve_dirichlet(&f, n, h, exact, 1e-12, 5000, PoissonMethod::ConjugateGradient);
        assert!(sol.relative_residual < 1e-12, "CG did not converge: {:e}", sol.relative_residual);
        assert!(sol.clone().reached(1e-10).is_ok());
        // stopped at its largest number of iterations: said, and no solution
        let e = solve_dirichlet(&f, n, h, exact, 1e-12, 3, PoissonMethod::ConjugateGradient).reached(1e-10).unwrap_err();
        assert!(e.contains("stopped after 3 iterations"), "{e}");
        let mut err: f64 = 0.0;
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let x = [coord(ix, n, h), coord(iy, n, h), coord(iz, n, h)];
                    err = err.max((sol.phi[idx(n, ix, iy, iz)] - exact(x)).abs());
                }
            }
        }
        err
    }

    /// With exact Dirichlet values the solution converges at 4th order.
    #[test]
    fn dirichlet_solution_converges_at_fourth_order() {
        // n = 21 has under 2 points per Gaussian width and is pre-asymptotic
        // (measured order 3.40 for 21 → 41); 41 → 81 gives 3.87.
        let (e1, e2) = (gaussian_case(41), gaussian_case(81));
        let order = (e1 / e2).log2();
        println!("Poisson: {e1:.2e} → {e2:.2e}, order {order:.2}");
        assert!(order > 3.6, "order {order:.2}");
    }

    /// Free-space solve of ∇²φ = 4πρ for a unit Gaussian charge reproduces
    /// the exact potential φ = −Q erf(r/s)/r with Q = ∫ρ.
    #[test]
    fn free_space_gaussian_charge() {
        // Measured: 1.96e-2 (n=25), 1.39e-3 (49), 9.17e-5 (97): order 3.8–3.9,
        // so the multipole boundary values add no visible error.
        let (e1, e2) = (free_space_case(49), free_space_case(97));
        let order = (e1 / e2).log2();
        assert!(order > 3.6, "order {order:.2}");
        assert!(e2 < 2e-4, "error {e2:e}");
    }
    fn free_space_case(n: usize) -> f64 {
        let (half, s) = (6.0, 0.7);
        let h = 2.0 * half / (n - 1) as f64;
        let norm = 1.0 / (PI.powf(1.5) * s * s * s); // ∫ρ = 1
        let mut f = vec![0.0; n * n * n];
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let x = [coord(ix, n, h), coord(iy, n, h), coord(iz, n, h)];
                    let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
                    f[idx(n, ix, iy, iz)] = 4.0 * PI * norm * (-r2 / (s * s)).exp();
                }
            }
        }
        let sol = solve_free_space(&f, n, h, 1e-12, 5000, PoissonMethod::ConjugateGradient);
        // erf(x) = (2/√π) ∫₀ˣ e^{−t²} dt by composite Simpson (≈1e-15 for x ≤ 6);
        // erf(x) = 1 to double precision for x > 6.
        let erf = |x: f64| {
            if x > 6.0 {
                return 1.0;
            }
            let m = 4000;
            let dt = x / m as f64;
            let mut sum = 1.0 + (-x * x).exp();
            for k in 1..m {
                let t = k as f64 * dt;
                sum += if k % 2 == 1 { 4.0 } else { 2.0 } * (-t * t).exp();
            }
            2.0 / PI.sqrt() * sum * dt / 3.0
        };
        let mut err: f64 = 0.0;
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let x = [coord(ix, n, h), coord(iy, n, h), coord(iz, n, h)];
                    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                    let exact = if r < 1e-12 { -2.0 / (PI.sqrt() * s) } else { -erf(r / s) / r };
                    err = err.max((sol.phi[idx(n, ix, iy, iz)] - exact).abs());
                }
            }
        }
        println!("free-space Gaussian n={n}: max error {err:.2e} ({} iterations)", sol.iterations);
        err
    }

    /// Grid spacing and the source/exact solution of a manufactured problem on
    /// all n³ points.
    fn manufactured(n: usize, half: f64, exact: impl Fn([f64; 3]) -> f64, lap: impl Fn([f64; 3]) -> f64) -> (f64, Vec<f64>, Vec<f64>) {
        let h = 2.0 * half / (n - 1) as f64;
        let points = |g: &dyn Fn([f64; 3]) -> f64| -> Vec<f64> {
            (0..n * n * n).map(|p| g([coord(p / (n * n), n, h), coord((p / n) % n, n, h), coord(p % n, n, h)])).collect()
        };
        (h, points(&lap), points(&exact))
    }

    fn max_diff(a: &[f64], b: &[f64]) -> f64 {
        a.iter().zip(b).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)
    }

    /// Multigrid-preconditioned CG against plain CG on the Gaussian of
    /// [`gaussian_case`], at odd/even and non-power-of-two sizes: the same residual,
    /// the same solution to the tolerance, far fewer iterations.
    /// Measured (tol 1e-12; CG → MG-PCG iterations, max |φ_MG − φ_CG|):
    /// n = 33: 163 → 14, 1.5e-13; 49: 249 → 14, 7.6e-14; 65: 335 → 14, 7.8e-14;
    /// 97: 512 → 13, 5.3e-14 (|φ| ≤ 1).
    #[test]
    fn multigrid_matches_cg_on_gaussian() {
        let (s, c) = (0.8, [0.3, -0.2, 0.1]);
        let r2 = move |x: [f64; 3]| (x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2);
        let exact = move |x: [f64; 3]| (-r2(x) / (s * s)).exp();
        let lap = move |x: [f64; 3]| (4.0 * r2(x) / s.powi(4) - 6.0 / (s * s)) * (-r2(x) / (s * s)).exp();
        let tol = 1e-12;
        for n in [33, 49, 65, 97] {
            let (h, f, phi_exact) = manufactured(n, 5.0, exact, lap);
            let cg = solve_dirichlet(&f, n, h, exact, tol, 5000, PoissonMethod::ConjugateGradient);
            let mg = solve_dirichlet(&f, n, h, exact, tol, 5000, PoissonMethod::Multigrid);
            let diff = max_diff(&cg.phi, &mg.phi);
            let err = max_diff(&mg.phi, &phi_exact);
            println!(
                "Gaussian n={n}: CG {} it (res {:.1e}), MG-PCG {} it (res {:.1e}), |MG−CG| {diff:.1e}, |MG−exact| {err:.1e}",
                cg.iterations, cg.relative_residual, mg.iterations, mg.relative_residual
            );
            assert!(cg.relative_residual <= tol && mg.relative_residual <= tol);
            assert!(diff < 1e-11, "n={n}: difference {diff:e}");
            assert!(mg.iterations <= 20 && 5 * mg.iterations < cg.iterations, "n={n}: {} vs {}", mg.iterations, cg.iterations);
        }
    }

    /// A polynomial of degree ≤ 5 in each coordinate, which the 4th-order stencil
    /// differentiates exactly: the discrete solution is the polynomial itself, so
    /// both methods must reproduce it to the solver tolerance.
    #[test]
    fn multigrid_reproduces_polynomial_exactly() {
        let exact = |x: [f64; 3]| x[0].powi(4) * x[1] + x[1].powi(3) * x[2] * x[2] - x[0] * x[2].powi(5) + 1.0;
        let lap = |x: [f64; 3]| {
            12.0 * x[0] * x[0] * x[1] + 6.0 * x[1] * x[2] * x[2] + 2.0 * x[1].powi(3) - 20.0 * x[0] * x[2].powi(3)
        };
        for n in [33, 49] {
            let (h, f, phi_exact) = manufactured(n, 1.0, exact, lap);
            for method in [PoissonMethod::ConjugateGradient, PoissonMethod::Multigrid] {
                let sol = solve_dirichlet(&f, n, h, exact, 1e-13, 5000, method);
                let err = max_diff(&sol.phi, &phi_exact);
                println!("polynomial n={n} {method:?}: {} it, max error {err:.1e}", sol.iterations);
                assert!(sol.relative_residual <= 1e-13);
                assert!(err < 1e-12, "n={n} {method:?}: error {err:e}");
            }
        }
    }

    /// Wall time of both methods on a free-space Gaussian charge (tol 1e-13), n = 129
    /// or `POISSON_N`. Ignored (slow): `cargo test --release -p numerical-relativity
    /// poisson::tests::timing -- --ignored --nocapture`. Measured on the laptop (4 cores,
    /// 8 threads), n = 129: CG 451 iterations, 6.1 s; MG-PCG 15 iterations, 1.3 s;
    /// max |φ_MG − φ_CG| = 2.0e-13.
    #[test]
    #[ignore]
    fn timing_cg_vs_multigrid() {
        let n: usize = std::env::var("POISSON_N").map_or(129, |s| s.parse().unwrap());
        let (half, s) = (6.0, 0.7);
        let (h, f, _) = manufactured(n, half, |_| 0.0, |x| 4.0 * PI * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) / (s * s)).exp());
        let mut phis = Vec::new();
        for method in [PoissonMethod::ConjugateGradient, PoissonMethod::Multigrid] {
            let t = std::time::Instant::now();
            let sol = solve_free_space(&f, n, h, 1e-13, 20_000, method);
            println!("n={n} {method:?}: {} iterations, residual {:.1e}, {:.2} s", sol.iterations, sol.relative_residual, t.elapsed().as_secs_f64());
            phis.push(sol.phi);
        }
        println!("max |φ_MG − φ_CG| = {:.1e}", max_diff(&phis[0], &phis[1]));
    }
}
