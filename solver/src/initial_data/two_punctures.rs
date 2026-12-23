//! Spectral-accuracy Bowen–York puncture data for one or two black holes, after
//! Ansorg, Brügmann & Tichy, *A single-domain spectral method for black hole puncture data*,
//! PRD 70, 064011 (2004), arXiv:gr-qc/0404056 (the "TwoPunctures" method).
//!
//! # What is solved
//!
//! Conformally flat data γ_ij = ψ⁴δ_ij, K_ij = ψ⁻²Â_ij with the flat-space Bowen–York curvature Â_ij
//! of punctures with bare masses m_i, momenta P_i and spins S_i
//! ([`crate::initial_data::punctures::bowen_york_curvature`]); the momentum constraint holds exactly. The
//! Hamiltonian constraint Δψ + ⅛ Â_ijÂ^ij ψ⁻⁷ = 0 is solved by the puncture method (Brandt & Brügmann
//! 1997): ψ = 1 + 1/α + u with 1/α = Σ m_i/(2r_i), and u regular everywhere, u → 0 at infinity:
//!
//! Δu + ⅛ Â_ijÂ^ij (1 + 1/α + u)⁻⁷ = 0.
//!
//! This is the same equation as [`crate::initial_data::punctures::BowenYorkData`] solves with finite differences
//! on the evolution grid; here it is solved once, on all of space, to round-off, and then evaluated
//! at any point (every box of every refinement level).
//!
//! # Coordinates
//!
//! The punctures sit at x = ±b on the local x axis (half separation b; centre and axis taken from
//! the two positions; one puncture is paired with a massless partner at distance 2b). Prolate
//! spheroidal coordinates x + iρ = b cosh(X + iR), ρ = (y² + z²)^½, φ = atan2(z, y), are
//! compactified by
//!
//! A = tanh(X/2) ∈ [0, 1],  B = tan(R/2 − π/4) ∈ [−1, 1],
//!
//! i.e. x = b (A² + 1)/(A² − 1) · 2B/(1 + B²),  ρ = b · 2A/(1 − A²) · (1 − B²)/(1 + B²)
//! (eqs. 5–6 of the paper). A = 1 is spatial infinity, A = 0 the segment between the punctures,
//! B = ±1 the axis outside it; the punctures are the points (A, B) = (0, ∓1). Near a puncture
//! r = b(X² + R²)/2, a polynomial in X and R: the terms of u at a puncture, r³ (n·P̂)² for momenta and
//! r³ sin²θ for spins (u is only C² in Cartesian coordinates), are r times polynomials in the
//! Cartesian coordinates and therefore smooth in (A, B, φ), and the expansion converges exponentially.
//!
//! In these coordinates the flat Laplacian, multiplied by W = b²(sinh²X + sin²R), is
//!
//! W Δu = (1 − A²)²/4 (u_AA + u_A/A) + (1 + B²)²/4 (u_BB − 2B u_B/(1 − B²))
//!        + [(1 + B²)²/(1 − B²)² + (1 − A²)²/(4A²)] u_φφ,
//!
//! a sum of an A part, a B part and a separable φ part (derived here from the prolate spheroidal
//! scale factors; it agrees with the paper's operator).
//!
//! # Discretisation and solver
//!
//! Collocation at the Chebyshev–Gauss points in A (mapped to [−1, 1]) and in B, equally spaced points
//! in φ (Fourier). u vanishes at infinity: u = (A − 1)·U with U a polynomial of degree n_A − 1, so
//! the A derivatives come from the interpolant through the n_A Gauss points and the point A = 1 where
//! u = 0. The nonlinear equation is solved by Newton–Raphson; each linear step by BiCGStab,
//! preconditioned by the exact inverse, Fourier mode by Fourier mode in φ, of the first step's operator
//! with its nonlinear coefficient averaged over φ (a blocked dense LU of size n_A n_B per wavenumber,
//! factorised once: about 1.5 s at the default resolution on 8 threads, 3 Newton steps of 2–3 Krylov
//! iterations each). u at any point is the spectral interpolant (Chebyshev × Chebyshev × Fourier),
//! n_A n_B n_φ operations per point.
//!
//! # Accuracy
//!
//! u converges exponentially with (n_A, n_B, n_φ) (tests below). For the R1 binary (m = 0.483 at
//! ±3.257, P = ±0.133 perpendicular to the axis) the largest difference at a set of points against
//! 48 × 48 × 16 falls from 1e-3 at 8 × 8 × 4 to 1e-10 at the default 40 × 40 × 16
//! ([`SpectralResolution::default`]), and 48 agrees with 52 to 1e-12. Brill–Lindquist data (no
//! momenta, no spins) give u = 0 exactly. The ADM mass follows from the
//! coefficient of 1/r at infinity, M_ADM = Σ m_i − 2b U(A = 1) (for R1 0.995703306754, equal to the
//! volume integral M_ADM − Σ m_i = (1/2π)∫⅛ÂÂψ⁻⁷ d³x to 1e-12); the masses at the punctures from
//! M_i = m_i (1 + u_i + m_j/(4b)).

use crate::initial_data::punctures::{bowen_york_curvature, BowenYork, InitialLapse};
use rayon::prelude::*;

/// Collocation points: Chebyshev in A and B, Fourier in φ.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SpectralResolution {
    pub n_a: usize,
    pub n_b: usize,
    pub n_phi: usize,
}

impl Default for SpectralResolution {
    /// 40 × 40 × 16: u converged to about 1e-10 for binaries like R1.
    fn default() -> Self {
        Self { n_a: 40, n_b: 40, n_phi: 16 }
    }
}

impl SpectralResolution {
    /// The allowed range: n_a, n_b in 4..=64, n_φ in 1..=64. The preconditioner holds one dense
    /// (n_a n_b)² matrix per wavenumber, 8 (n_a n_b)² (n_φ/2 + 1) bytes (180 MB at the default,
    /// 1.2 GB at 64 × 64 × 16), which sets the upper limits.
    pub fn check(&self) -> crate::Result<()> {
        self.check_s().map_err(crate::Error::initial_data)
    }

    fn check_s(&self) -> Result<(), String> {
        if !(4..=64).contains(&self.n_a) || !(4..=64).contains(&self.n_b) || !(1..=64).contains(&self.n_phi) {
            return Err(format!(
                "spectral resolution n_a = {}, n_b = {}, n_phi = {}: use n_a, n_b in 4..=64 and n_phi in 1..=64",
                self.n_a, self.n_b, self.n_phi
            ));
        }
        Ok(())
    }
}

/// Barycentric differentiation matrix on arbitrary distinct nodes (row-major, n × n).
fn diff_matrix(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    let w: Vec<f64> = (0..n).map(|j| 1.0 / (0..n).filter(|&k| k != j).map(|k| x[j] - x[k]).product::<f64>()).collect();
    let mut d = vec![0.0; n * n];
    for i in 0..n {
        let mut s = 0.0;
        for j in 0..n {
            if i != j {
                d[i * n + j] = (w[j] / w[i]) / (x[i] - x[j]);
                s += d[i * n + j];
            }
        }
        d[i * n + i] = -s;
    }
    d
}

fn matmul(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut c = vec![0.0; n * n];
    for i in 0..n {
        for k in 0..n {
            let aik = a[i * n + k];
            for j in 0..n {
                c[i * n + j] += aik * b[k * n + j];
            }
        }
    }
    c
}

/// Real Fourier basis on n equally spaced points: (wavenumber, is_sine) for each coefficient.
fn fourier_modes(n: usize) -> Vec<(usize, bool)> {
    let mut m = vec![(0, false)];
    for k in 1..=(n - 1) / 2 {
        m.push((k, false));
        m.push((k, true));
    }
    if n % 2 == 0 && n > 1 {
        m.push((n / 2, false));
    }
    m
}

fn fourier_basis(k: usize, sine: bool, phi: f64) -> f64 {
    if sine {
        (k as f64 * phi).sin()
    } else {
        (k as f64 * phi).cos()
    }
}

/// Analysis matrix: coefficient m = Σ_j F[m][j] u(φ_j), φ_j = 2πj/n.
fn fourier_analysis(n: usize) -> Vec<f64> {
    let modes = fourier_modes(n);
    let mut f = vec![0.0; n * n];
    for (m, &(k, sine)) in modes.iter().enumerate() {
        let norm = if k == 0 || 2 * k == n { 1.0 / n as f64 } else { 2.0 / n as f64 };
        for j in 0..n {
            let phi = 2.0 * std::f64::consts::PI * j as f64 / n as f64;
            f[m * n + j] = norm * fourier_basis(k, sine, phi);
        }
    }
    f
}

/// Chebyshev–Gauss nodes cos(π(i + ½)/n) and the analysis matrix to Chebyshev coefficients.
fn chebyshev_gauss(n: usize) -> (Vec<f64>, Vec<f64>) {
    let th: Vec<f64> = (0..n).map(|i| std::f64::consts::PI * (i as f64 + 0.5) / n as f64).collect();
    let x = th.iter().map(|t| t.cos()).collect();
    let mut c = vec![0.0; n * n];
    for m in 0..n {
        let norm = if m == 0 { 1.0 / n as f64 } else { 2.0 / n as f64 };
        for i in 0..n {
            c[m * n + i] = norm * (m as f64 * th[i]).cos();
        }
    }
    (x, c)
}

/// Chebyshev polynomials T_0..T_{n−1} at x ∈ [−1, 1].
fn chebyshev_t(x: f64, out: &mut [f64]) {
    let n = out.len();
    if n == 0 {
        return;
    }
    out[0] = 1.0;
    if n > 1 {
        out[1] = x;
    }
    for m in 2..n {
        out[m] = 2.0 * x * out[m - 1] - out[m - 2];
    }
}

/// Dense LU factorisation with partial pivoting.
struct Lu {
    n: usize,
    a: Vec<f64>,
    piv: Vec<usize>,
}

impl Lu {
    /// Blocked right-looking factorisation: panels of `BLOCK` columns, the trailing update row by row
    /// in parallel (each row streams once per panel, not once per column).
    fn new(mut a: Vec<f64>, n: usize) -> Result<Self, String> {
        const BLOCK: usize = 48;
        let mut piv = vec![0; n];
        let mut k0 = 0;
        while k0 < n {
            let k1 = (k0 + BLOCK).min(n);
            // the panel: columns k0..k1, all rows below k0
            for k in k0..k1 {
                let (p, mx) = (k..n).map(|i| (i, a[i * n + k].abs())).fold((k, -1.0), |b, c| if c.1 > b.1 { c } else { b });
                if mx == 0.0 || !mx.is_finite() {
                    return Err("two punctures: singular preconditioner".into());
                }
                piv[k] = p;
                if p != k {
                    for j in 0..n {
                        a.swap(k * n + j, p * n + j);
                    }
                }
                let akk = a[k * n + k];
                let (top, bottom) = a.split_at_mut((k + 1) * n);
                let rowk = &top[k * n + k + 1..k * n + k1];
                for row in bottom.chunks_mut(n) {
                    let l = row[k] / akk;
                    row[k] = l;
                    if l != 0.0 {
                        for (x, y) in row[k + 1..k1].iter_mut().zip(rowk) {
                            *x -= l * y;
                        }
                    }
                }
            }
            if k1 < n {
                // U12 = L11⁻¹ A12
                for k in k0..k1 {
                    let (top, bottom) = a.split_at_mut((k + 1) * n);
                    let rowk = &top[k * n + k1..(k + 1) * n];
                    for row in bottom.chunks_mut(n).take(k1 - k - 1) {
                        let l = row[k];
                        for (x, y) in row[k1..].iter_mut().zip(rowk) {
                            *x -= l * y;
                        }
                    }
                }
                // A22 −= L21 U12
                let (top, bottom) = a.split_at_mut(k1 * n);
                let top = &top[k0 * n..];
                bottom.par_chunks_mut(n).for_each(|row| {
                    for k in k0..k1 {
                        let l = row[k];
                        if l != 0.0 {
                            let rowk = &top[(k - k0) * n + k1..(k - k0 + 1) * n];
                            for (x, y) in row[k1..].iter_mut().zip(rowk) {
                                *x -= l * y;
                            }
                        }
                    }
                });
            }
            k0 = k1;
        }
        Ok(Self { n, a, piv })
    }

    fn solve(&self, b: &mut [f64]) {
        let n = self.n;
        for k in 0..n {
            b.swap(k, self.piv[k]);
        }
        for i in 0..n {
            let s: f64 = (0..i).map(|j| self.a[i * n + j] * b[j]).sum();
            b[i] -= s;
        }
        for i in (0..n).rev() {
            let s: f64 = (i + 1..n).map(|j| self.a[i * n + j] * b[j]).sum();
            b[i] = (b[i] - s) / self.a[i * n + i];
        }
    }
}

/// The spectral discretisation: nodes, 1D operators, coefficients.
struct Grid {
    na: usize,
    nb: usize,
    np: usize,
    /// A ∈ (0, 1) at the nodes
    a: Vec<f64>,
    /// B ∈ (−1, 1)
    b: Vec<f64>,
    /// A operator (1 − A²)²/4 (∂_AA + ∂_A/A) on u with u(A = 1) = 0, n_A × n_A
    pa: Vec<f64>,
    /// B operator (1 + B²)²/4 (∂_BB − 2B/(1 − B²) ∂_B), n_B × n_B
    qb: Vec<f64>,
    /// ∂_φφ, n_φ × n_φ
    dpp: Vec<f64>,
    /// coefficient of u_φφ at (i, j)
    g: Vec<f64>,
}

impl Grid {
    fn new(res: SpectralResolution) -> Self {
        let (na, nb, np) = (res.n_a, res.n_b, res.n_phi);
        // A: Gauss nodes in s = 2A − 1, plus s = 1 (u = 0 there)
        let (s, _) = chebyshev_gauss(na);
        let mut sx = s.clone();
        sx.push(1.0);
        let d1 = diff_matrix(&sx);
        let d2 = matmul(&d1, &d1, na + 1);
        let a: Vec<f64> = s.iter().map(|s| 0.5 * (s + 1.0)).collect();
        let mut pa = vec![0.0; na * na];
        for i in 0..na {
            let c = (1.0 - a[i] * a[i]).powi(2) / 4.0;
            for j in 0..na {
                // d/dA = 2 d/ds
                pa[i * na + j] = c * (4.0 * d2[i * (na + 1) + j] + 2.0 * d1[i * (na + 1) + j] / a[i]);
            }
        }
        let (b, _) = chebyshev_gauss(nb);
        let e1 = diff_matrix(&b);
        let e2 = matmul(&e1, &e1, nb);
        let mut qb = vec![0.0; nb * nb];
        for i in 0..nb {
            let c = (1.0 + b[i] * b[i]).powi(2) / 4.0;
            for j in 0..nb {
                qb[i * nb + j] = c * (e2[i * nb + j] - 2.0 * b[i] / (1.0 - b[i] * b[i]) * e1[i * nb + j]);
            }
        }
        let fa = fourier_analysis(np);
        let modes = fourier_modes(np);
        let mut dpp = vec![0.0; np * np];
        for j in 0..np {
            let phi = 2.0 * std::f64::consts::PI * j as f64 / np as f64;
            for (m, &(k, sine)) in modes.iter().enumerate() {
                let v = -((k * k) as f64) * fourier_basis(k, sine, phi);
                for l in 0..np {
                    dpp[j * np + l] += v * fa[m * np + l];
                }
            }
        }
        let mut g = vec![0.0; na * nb];
        for i in 0..na {
            for j in 0..nb {
                let (aa, bb) = (a[i], b[j]);
                g[i * nb + j] = (1.0 + bb * bb).powi(2) / (1.0 - bb * bb).powi(2) + (1.0 - aa * aa).powi(2) / (4.0 * aa * aa);
            }
        }
        Self { na, nb, np, a, b, pa, qb, dpp, g }
    }

    fn len(&self) -> usize {
        self.na * self.nb * self.np
    }

    /// W Δu at every node (u given at the nodes).
    fn laplacian(&self, u: &[f64]) -> Vec<f64> {
        let (na, nb, np) = (self.na, self.nb, self.np);
        let mut out = vec![0.0; self.len()];
        out.par_chunks_mut(nb * np).enumerate().for_each(|(i, o)| {
            for j in 0..nb {
                for k in 0..np {
                    let mut s = 0.0;
                    for l in 0..na {
                        s += self.pa[i * na + l] * u[(l * nb + j) * np + k];
                    }
                    for l in 0..nb {
                        s += self.qb[j * nb + l] * u[(i * nb + l) * np + k];
                    }
                    let mut t = 0.0;
                    for l in 0..np {
                        t += self.dpp[k * np + l] * u[(i * nb + j) * np + l];
                    }
                    o[j * np + k] = s + self.g[i * nb + j] * t;
                }
            }
        });
        out
    }
}

/// The local frame of the binary: centre, unit axis e1 (from the second puncture to the first) and
/// two unit vectors perpendicular to it.
#[derive(Clone, Copy, Debug)]
struct Frame {
    centre: [f64; 3],
    e: [[f64; 3]; 3],
    b: f64,
}

impl Frame {
    fn new(p0: [f64; 3], p1: [f64; 3]) -> Self {
        let d = [p0[0] - p1[0], p0[1] - p1[1], p0[2] - p1[2]];
        let len = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let e1 = [d[0] / len, d[1] / len, d[2] / len];
        // a second axis: the coordinate axis least aligned with e1, made orthogonal
        let k = (0..3).min_by(|&a, &b| e1[a].abs().total_cmp(&e1[b].abs())).unwrap();
        let mut t = [0.0; 3];
        t[k] = 1.0;
        let dot = t[0] * e1[0] + t[1] * e1[1] + t[2] * e1[2];
        let mut e2 = [t[0] - dot * e1[0], t[1] - dot * e1[1], t[2] - dot * e1[2]];
        let n2 = (e2[0] * e2[0] + e2[1] * e2[1] + e2[2] * e2[2]).sqrt();
        e2 = e2.map(|v| v / n2);
        let e3 = [e1[1] * e2[2] - e1[2] * e2[1], e1[2] * e2[0] - e1[0] * e2[2], e1[0] * e2[1] - e1[1] * e2[0]];
        let centre = [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1]), 0.5 * (p0[2] + p1[2])];
        Self { centre, e: [e1, e2, e3], b: 0.5 * len }
    }

    /// The point with spectral coordinates (A, B, φ).
    fn point(&self, a: f64, b: f64, phi: f64) -> [f64; 3] {
        let x = self.b * (a * a + 1.0) / (a * a - 1.0) * 2.0 * b / (1.0 + b * b);
        let rho = self.b * 2.0 * a / (1.0 - a * a) * (1.0 - b * b) / (1.0 + b * b);
        let (y, z) = (rho * phi.cos(), rho * phi.sin());
        let e = &self.e;
        std::array::from_fn(|c| self.centre[c] + x * e[0][c] + y * e[1][c] + z * e[2][c])
    }

    /// (A, 1 − A, B, φ) of a point, with care for round-off near the axis, the segment and infinity.
    fn spectral(&self, p: [f64; 3]) -> (f64, f64, f64, f64) {
        let d = [p[0] - self.centre[0], p[1] - self.centre[1], p[2] - self.centre[2]];
        let e = &self.e;
        let dot = |v: &[f64; 3]| d[0] * v[0] + d[1] * v[1] + d[2] * v[2];
        let (x, y, z) = (dot(&e[0]), dot(&e[1]), dot(&e[2]));
        let b = self.b;
        let rho2 = y * y + z * z;
        let rho = rho2.sqrt();
        let r1 = ((x - b).powi(2) + rho2).sqrt();
        let r2 = ((x + b).powi(2) + rho2).sqrt();
        let s = r1 + r2;
        // r1 r2 − (b² − x²), without cancellation
        let q = if b * b > x * x { rho2 * (2.0 * x * x + 2.0 * b * b + rho2) / (r1 * r2 + b * b - x * x) } else { r1 * r2 + x * x - b * b };
        let sinh_x = (2.0 * rho2 + 2.0 * q).sqrt() / (2.0 * b);
        let cosh_x = s / (2.0 * b);
        let a = sinh_x / (1.0 + cosh_x);
        // 1 − A = (1 + cosh X − sinh X)/(1 + cosh X), and cosh X − sinh X = 1/(cosh X + sinh X)
        let one_minus_a = (1.0 + 1.0 / (cosh_x + sinh_x)) / (1.0 + cosh_x);
        let cos_r = 2.0 * x / s;
        let sin_r = if sinh_x > 0.0 { (rho / (b * sinh_x)).min(1.0) } else { (1.0 - cos_r * cos_r).max(0.0).sqrt() };
        let bb = -cos_r / (1.0 + sin_r);
        let phi = z.atan2(y);
        (a, one_minus_a, bb, phi)
    }
}

fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// Spectral Bowen–York puncture data: see the module documentation.
pub struct TwoPunctures {
    /// the punctures as given (global coordinates)
    pub punctures: Vec<BowenYork>,
    frame: Frame,
    pub resolution: SpectralResolution,
    /// u at the collocation points, index (i_A n_B + i_B) n_φ + i_φ
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub u_nodes: Vec<f64>,
    /// Chebyshev × Chebyshev × Fourier coefficients of U = u/(A − 1)
    coef: Vec<f64>,
    /// Newton steps taken
    pub newton_iterations: usize,
    /// max |W(Δu + ⅛ÂÂψ⁻⁷)| at the collocation points after the last step
    pub residual: f64,
}

impl TwoPunctures {
    /// Solve for one or two punctures (positions distinct) to round-off.
    /// An error is a [`crate::Error::InitialData`].
    pub fn solve(punctures: &[BowenYork], res: SpectralResolution) -> crate::Result<Self> {
        Self::solve_s(punctures, res).map_err(crate::Error::initial_data)
    }

    fn solve_s(punctures: &[BowenYork], res: SpectralResolution) -> Result<Self, String> {
        if punctures.is_empty() || punctures.len() > 2 {
            return Err(format!("two punctures: 1 or 2 punctures, not {}", punctures.len()));
        }
        res.check().map_err(|e| format!("two punctures: {e}"))?;
        let frame = if punctures.len() == 2 {
            let (p0, p1) = (punctures[0].position, punctures[1].position);
            if p0 == p1 {
                return Err("two punctures: the two positions coincide".into());
            }
            Frame::new(p0, p1)
        } else {
            // a massless partner at distance 2 m: the map is the same, the data are one puncture's
            let p0 = punctures[0].position;
            let p1 = [p0[0] - 2.0 * punctures[0].mass, p0[1], p0[2]];
            Frame::new(p0, p1)
        };
        let grid = Grid::new(res);
        let (na, nb, np) = (grid.na, grid.nb, grid.np);
        let n = grid.len();
        // per node: W ÂÂ/8 and 1 + 1/α
        let mut src = vec![0.0; n];
        let mut psi0 = vec![0.0; n];
        src.par_iter_mut().zip(psi0.par_iter_mut()).enumerate().for_each(|(p, (s, q))| {
            let (i, j, k) = (p / (nb * np), (p / np) % nb, p % np);
            let (a, b) = (grid.a[i], grid.b[j]);
            let phi = 2.0 * std::f64::consts::PI * k as f64 / np as f64;
            let x = frame.point(a, b, phi);
            let ah = bowen_york_curvature(punctures, x);
            let aa = ah[0] * ah[0] + ah[3] * ah[3] + ah[5] * ah[5] + 2.0 * (ah[1] * ah[1] + ah[2] * ah[2] + ah[4] * ah[4]);
            let sinh_x = 2.0 * a / (1.0 - a * a);
            let sin_r = (1.0 - b * b) / (1.0 + b * b);
            let w = frame.b * frame.b * (sinh_x * sinh_x + sin_r * sin_r);
            *s = w * aa / 8.0;
            *q = 1.0 + punctures.iter().map(|p| p.mass / (2.0 * dist(x, p.position))).sum::<f64>();
        });
        let mut u = vec![0.0; n];
        let residual_of = |u: &[f64]| -> Vec<f64> {
            let mut f = grid.laplacian(u);
            f.par_iter_mut().enumerate().for_each(|(p, f)| *f += src[p] * (psi0[p] + u[p]).powi(-7));
            f
        };
        // (NaN if any value is: `f64::max` alone passes over it, and a field of NaN would count as solved)
        let largest = |f: &[f64]| f.iter().fold(0.0f64, |m, v| if v.is_nan() || m.is_nan() { f64::NAN } else { m.max(v.abs()) });
        let mut f = residual_of(&u);
        let mut res_max = largest(&f);
        if !res_max.is_finite() {
            return Err("two punctures: the equation's source is not finite: check the masses, positions, momenta and spins".into());
        }
        let mut it = 0;
        let fa = fourier_analysis(np);
        let modes = fourier_modes(np);
        let mut lus: Vec<(usize, Lu)> = Vec::new();
        while res_max > 0.0 {
            it += 1;
            if it > 40 {
                return Err(format!("two punctures: Newton did not converge (residual {res_max:e})"));
            }
            // Jacobian diagonal −7 W ÂÂ/8 ψ⁻⁸, and its φ average for the preconditioner
            let jd: Vec<f64> = (0..n).map(|p| -7.0 * src[p] * (psi0[p] + u[p]).powi(-8)).collect();
            let cbar: Vec<f64> = (0..na * nb).map(|ij| jd[ij * np..(ij + 1) * np].iter().sum::<f64>() / np as f64).collect();
            let mut ks: Vec<usize> = modes.iter().map(|m| m.0).collect();
            ks.dedup();
            // the preconditioner is factorised once, with the coefficient of the first step (the Krylov
            // solver uses the exact Jacobian of every step)
            if lus.is_empty() {
                lus = ks
                    .par_iter()
                    .map(|&k| {
                        let m = na * nb;
                        let mut mat = vec![0.0; m * m];
                        for i in 0..na {
                            for j in 0..nb {
                                let r = i * nb + j;
                                for l in 0..na {
                                    mat[r * m + l * nb + j] += grid.pa[i * na + l];
                                }
                                for l in 0..nb {
                                    mat[r * m + i * nb + l] += grid.qb[j * nb + l];
                                }
                                mat[r * m + r] += -((k * k) as f64) * grid.g[r] + cbar[r];
                            }
                        }
                        Lu::new(mat, m).map(|lu| (k, lu))
                    })
                    .collect::<Result<_, _>>()?;
            }
            let precond = |r: &[f64]| -> Vec<f64> {
                // to Fourier coefficients along φ, solve mode by mode, back
                let m = na * nb;
                let mut c = vec![0.0; n];
                for ij in 0..m {
                    for (mi, _) in modes.iter().enumerate() {
                        c[ij * np + mi] = (0..np).map(|l| fa[mi * np + l] * r[ij * np + l]).sum();
                    }
                }
                let sols: Vec<Vec<f64>> = modes
                    .par_iter()
                    .enumerate()
                    .map(|(mi, &(k, _))| {
                        let mut v: Vec<f64> = (0..m).map(|ij| c[ij * np + mi]).collect();
                        lus.iter().find(|(kk, _)| *kk == k).unwrap().1.solve(&mut v);
                        v
                    })
                    .collect();
                let mut out = vec![0.0; n];
                for ij in 0..m {
                    for l in 0..np {
                        let phi = 2.0 * std::f64::consts::PI * l as f64 / np as f64;
                        out[ij * np + l] = modes.iter().enumerate().map(|(mi, &(k, s))| sols[mi][ij] * fourier_basis(k, s, phi)).sum();
                    }
                }
                out
            };
            let jac = |v: &[f64]| -> Vec<f64> {
                let mut o = grid.laplacian(v);
                o.iter_mut().zip(&jd).zip(v).for_each(|((o, d), v)| *o += d * v);
                o
            };
            let rhs: Vec<f64> = f.iter().map(|v| -v).collect();
            let (du, _, rel) = bicgstab(&jac, &precond, &rhs, 1e-11, 200);
            if !(rel <= SOLVED) {
                return Err(format!("two punctures: the linear solve failed (relative residual {rel:e}, Newton iteration {it})"));
            }
            let du_max = largest(&du);
            u.iter_mut().zip(&du).for_each(|(u, d)| *u += d);
            f = residual_of(&u);
            let new_res = largest(&f);
            if !new_res.is_finite() {
                return Err("two punctures: Newton diverged".into());
            }
            // stop at round-off: the correction is negligible, or the residual stops falling
            let stop = du_max < 1e-14 || (new_res > 0.5 * res_max && du_max < 1e-11);
            res_max = new_res;
            if stop {
                break;
            }
        }
        // coefficients of U = u/(A − 1)
        let (_, ca) = chebyshev_gauss(na);
        let (_, cb) = chebyshev_gauss(nb);
        let big_u: Vec<f64> = (0..n).map(|p| u[p] / (grid.a[p / (nb * np)] - 1.0)).collect();
        let mut t1 = vec![0.0; n];
        for p in 0..n {
            let (i, j, k) = (p / (nb * np), (p / np) % nb, p % np);
            t1[p] = (0..np).map(|l| fa[k * np + l] * big_u[(i * nb + j) * np + l]).sum();
        }
        let mut t2 = vec![0.0; n];
        for p in 0..n {
            let (i, j, k) = (p / (nb * np), (p / np) % nb, p % np);
            t2[p] = (0..nb).map(|l| cb[j * nb + l] * t1[(i * nb + l) * np + k]).sum();
        }
        let mut coef = vec![0.0; n];
        for p in 0..n {
            let (i, j, k) = (p / (nb * np), (p / np) % nb, p % np);
            coef[p] = (0..na).map(|l| ca[i * na + l] * t2[(l * nb + j) * np + k]).sum();
        }
        Ok(Self { punctures: punctures.to_vec(), frame, resolution: res, u_nodes: u, coef, newton_iterations: it, residual: res_max })
    }

    /// U = u/(A − 1) at spectral coordinates (s = 2A − 1, B, φ).
    fn big_u(&self, s: f64, b: f64, phi: f64) -> f64 {
        let SpectralResolution { n_a: na, n_b: nb, n_phi: np } = self.resolution;
        let mut ta = [0.0; 64];
        let mut tb = [0.0; 64];
        chebyshev_t(s.clamp(-1.0, 1.0), &mut ta[..na]);
        chebyshev_t(b.clamp(-1.0, 1.0), &mut tb[..nb]);
        // the Fourier basis in the order of fourier_modes: 1, cos φ, sin φ, cos 2φ, …, (cos(nφ/2 φ))
        let mut fp = [0.0; 64];
        fp[0] = 1.0;
        for k in 1..=(np - 1) / 2 {
            let (sn, cs) = (k as f64 * phi).sin_cos();
            fp[2 * k - 1] = cs;
            fp[2 * k] = sn;
        }
        if np % 2 == 0 && np > 1 {
            fp[np - 1] = (0.5 * np as f64 * phi).cos();
        }
        let fp = &fp[..np];
        let mut sum = 0.0;
        for i in 0..na {
            let mut si = 0.0;
            for j in 0..nb {
                let c = &self.coef[(i * nb + j) * np..(i * nb + j + 1) * np];
                let sk: f64 = c.iter().zip(fp).map(|(c, f)| c * f).sum();
                si += tb[j] * sk;
            }
            sum += ta[i] * si;
        }
        sum
    }

    /// The regular part u of the conformal factor at a point (any point but infinity).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn u(&self, x: [f64; 3]) -> f64 {
        let (a, one_minus_a, b, phi) = self.frame.spectral(x);
        -one_minus_a * self.big_u(2.0 * a - 1.0, b, phi)
    }

    /// ψ = 1 + Σ m_i/(2r_i) + u.
    pub fn psi(&self, x: [f64; 3]) -> f64 {
        1.0 + self.punctures.iter().map(|p| p.mass / (2.0 * dist(x, p.position))).sum::<f64>() + self.u(x)
    }

    /// The spectral coordinates (A, B, φ) of a point (A ∈ [0, 1], B ∈ [−1, 1]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn spectral_coordinates(&self, x: [f64; 3]) -> (f64, f64, f64) {
        let (a, _, b, phi) = self.frame.spectral(x);
        (a, b, phi)
    }

    /// The point with spectral coordinates (A, B, φ).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn point(&self, a: f64, b: f64, phi: f64) -> [f64; 3] {
        self.frame.point(a, b, phi)
    }

    /// ADM mass M = Σ m_i − 2b ⟨U(A = 1)⟩ (u → (M − Σm)/(2r), 1 − A → b/r), U averaged over directions
    /// at infinity; also the spread of U(1, B, φ) over those directions (zero up to truncation).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn adm_mass_and_spread(&self) -> (f64, f64) {
        let mut vals = Vec::new();
        for j in 0..=8 {
            for k in 0..8 {
                vals.push(self.big_u(1.0, -1.0 + 0.25 * j as f64, 2.0 * std::f64::consts::PI * k as f64 / 8.0));
            }
        }
        let mean = vals.iter().sum::<f64>() / vals.len() as f64;
        let spread = vals.iter().fold(0.0f64, |m, v| m.max((v - mean).abs()));
        let msum: f64 = self.punctures.iter().map(|p| p.mass).sum();
        (msum - 2.0 * self.frame.b * mean, 2.0 * self.frame.b * spread)
    }

    /// ADM mass of the data.
    pub fn adm_mass(&self) -> f64 {
        self.adm_mass_and_spread().0
    }

    /// u at each puncture.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn u_at_punctures(&self) -> Vec<f64> {
        // puncture 1 is (A, B) = (0, −1), puncture 2 (0, +1): s = −1, u = −U
        let b_of = [-1.0, 1.0];
        (0..self.punctures.len()).map(|i| -self.big_u(-1.0, b_of[i], 0.0)).collect()
    }

    /// The ADM mass of each puncture's own asymptotic end, M_i = m_i (1 + u_i + Σ_{j≠i} m_j/(2 d_ij)).
    pub fn puncture_masses(&self) -> Vec<f64> {
        let u = self.u_at_punctures();
        (0..self.punctures.len())
            .map(|i| {
                let p = &self.punctures[i];
                let others: f64 = self.punctures.iter().enumerate().filter(|&(j, _)| j != i).map(|(_, q)| q.mass / (2.0 * dist(p.position, q.position))).sum();
                p.mass * (1.0 + u[i] + others)
            })
            .collect()
    }

    /// ADM data (γ_ij, K_ij, α, β^i) at any point, for [`crate::spacetime::z4c_grid::Z4cGrid::fill_from_adm`] and
    /// [`crate::mesh::refinement_tree::RefinedTree::fill_from_adm`] (global coordinates): γ_ij = ψ⁴δ_ij,
    /// K_ij = ψ⁻²Â_ij, the initial lapse (pre-collapsed: ψ⁻²), zero shift.
    pub fn adm(&self, lapse: InitialLapse) -> impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync + '_ {
        move |x| {
            let s = self.psi(x);
            let p4 = s.powi(4);
            let k = bowen_york_curvature(&self.punctures, x).map(|v| v / (s * s));
            let alpha = match lapse {
                InitialLapse::One => 1.0,
                InitialLapse::PreCollapsed => 1.0 / (s * s),
            };
            ([p4, 0.0, 0.0, p4, 0.0, p4], k, alpha, [0.0; 3])
        }
    }
}

/// A linear solve that leaves more than this part of its right-hand side has done nothing (its small correction would
/// pass for convergence).
const SOLVED: f64 = 0.5;

/// Right-preconditioned BiCGStab for J x = b, from x = 0; stops at ‖r‖ ≤ tol ‖b‖.
fn bicgstab(j: &dyn Fn(&[f64]) -> Vec<f64>, m: &dyn Fn(&[f64]) -> Vec<f64>, b: &[f64], tol: f64, max_iter: usize) -> (Vec<f64>, usize, f64) {
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let n = b.len();
    let bn = dot(b, b).sqrt();
    let mut x = vec![0.0; n];
    if bn == 0.0 {
        return (x, 0, 0.0);
    }
    let mut r = b.to_vec();
    let r0 = r.clone();
    let (mut rho, mut alpha, mut omega) = (1.0, 1.0, 1.0);
    let mut v = vec![0.0; n];
    let mut p = vec![0.0; n];
    let mut best = (f64::INFINITY, x.clone());
    let mut iters = 0;
    for _ in 0..max_iter {
        iters += 1;
        let rho_new = dot(&r0, &r);
        if rho_new == 0.0 {
            break;
        }
        let beta = (rho_new / rho) * (alpha / omega);
        rho = rho_new;
        for i in 0..n {
            p[i] = r[i] + beta * (p[i] - omega * v[i]);
        }
        let ph = m(&p);
        v = j(&ph);
        alpha = rho / dot(&r0, &v);
        let s: Vec<f64> = (0..n).map(|i| r[i] - alpha * v[i]).collect();
        let sh = m(&s);
        let t = j(&sh);
        let tt = dot(&t, &t);
        omega = if tt > 0.0 { dot(&t, &s) / tt } else { 0.0 };
        for i in 0..n {
            x[i] += alpha * ph[i] + omega * sh[i];
            r[i] = s[i] - omega * t[i];
        }
        let rn = dot(&r, &r).sqrt();
        if rn < best.0 {
            best = (rn, x.clone());
        }
        if rn <= tol * bn || omega == 0.0 || !rn.is_finite() {
            break;
        }
    }
    (best.1, iters, best.0 / bn)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn r1() -> Vec<BowenYork> {
        vec![
            BowenYork { mass: 0.483, position: [3.257, 0.0, 0.0], momentum: [0.0, 0.133, 0.0], spin: [0.0; 3] },
            BowenYork { mass: 0.483, position: [-3.257, 0.0, 0.0], momentum: [0.0, -0.133, 0.0], spin: [0.0; 3] },
        ]
    }

    /// Points near and between the punctures, far away, and next to a puncture.
    /// A source that is not a number was "solved" by u = 0, with a residual of 0.
    #[test]
    fn a_source_that_is_not_a_number_is_refused() {
        let mut p = r1();
        p[0].momentum[1] = f64::NAN;
        let e = TwoPunctures::solve(&p, SpectralResolution { n_a: 12, n_b: 12, n_phi: 4 }).err().unwrap();
        assert!(e.contains("not finite"), "{e:?}");
    }

    fn sample_points() -> Vec<[f64; 3]> {
        vec![[0.0, 0.0, 0.0], [3.0, 0.5, 0.2], [-3.5, -0.3, 0.4], [1.0, 2.0, -1.5], [10.0, -7.0, 3.0], [0.3, 0.1, 50.0], [3.257, 0.01, 0.02]]
    }

    /// The coordinate map and its inverse agree, the punctures sit at (A, B) = (0, ∓1), and far away
    /// 1 − A → b/r.
    #[test]
    fn coordinate_map_round_trip() {
        let f = Frame::new([1.0, 2.0, -0.5], [-1.5, 0.5, 0.3]);
        for &(a, b, phi) in &[(0.3, 0.2, 1.0), (0.01, -0.95, 4.0), (0.999, 0.7, 2.5), (0.5, -0.999, 6.0), (1e-4, 0.0, 0.3)] {
            let x = f.point(a, b, phi);
            let (a2, oma, b2, phi2) = f.spectral(x);
            let dphi = (phi2 - phi).rem_euclid(2.0 * std::f64::consts::PI);
            assert!((a2 - a).abs() < 1e-13 && (oma - (1.0 - a)).abs() < 1e-13 && (b2 - b).abs() < 1e-12, "{a} {b}: {a2} {b2}");
            assert!(dphi.min(2.0 * std::f64::consts::PI - dphi) < 1e-10);
        }
        let p = f.point(0.0, -1.0, 0.0);
        assert!((0..3).all(|c| (p[c] - [1.0, 2.0, -0.5][c]).abs() < 1e-14), "{p:?}");
        let q = f.point(0.0, 1.0, 0.0);
        assert!((0..3).all(|c| (q[c] - [-1.5, 0.5, 0.3][c]).abs() < 1e-14), "{q:?}");
        let far = [f.centre[0] + 1e6, f.centre[1] + 3e5, f.centre[2]];
        let r = (1e12f64 + 9e10).sqrt();
        let (_, oma, _, _) = f.spectral(far);
        assert!((oma * r / f.b - 1.0).abs() < 1e-5);
    }

    /// The collocation operator W Δ against the analytic Laplacian of u = 1/(1 + |x − c|²),
    /// Δu = (2|x − c|² − 6)/(1 + |x − c|²)³ (u ~ 1/r², so u = (A − 1)U with U smooth): the error
    /// converges exponentially (it is largest at the nodes next to the punctures, where the operator's
    /// 1/A and 1/(1 − B²) terms amplify the truncation error of the derivatives).
    #[test]
    fn operator_matches_the_laplacian() {
        let f = Frame::new([1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]);
        let c = [0.3, 0.2, -0.1];
        let fun = |x: [f64; 3]| {
            let q = (x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2);
            (1.0 / (1.0 + q), (2.0 * q - 6.0) / (1.0 + q).powi(3))
        };
        let err = |n: usize| {
            let g = Grid::new(SpectralResolution { n_a: n, n_b: n, n_phi: 16 });
            let (nb, np) = (g.nb, g.np);
            let mut u = vec![0.0; g.len()];
            let mut lap = vec![0.0; g.len()];
            for p in 0..g.len() {
                let (i, j, k) = (p / (nb * np), (p / np) % nb, p % np);
                let x = f.point(g.a[i], g.b[j], 2.0 * std::f64::consts::PI * k as f64 / np as f64);
                let (v, l) = fun(x);
                let sinh_x = 2.0 * g.a[i] / (1.0 - g.a[i] * g.a[i]);
                let sin_r = (1.0 - g.b[j] * g.b[j]) / (1.0 + g.b[j] * g.b[j]);
                u[p] = v;
                lap[p] = l * f.b * f.b * (sinh_x * sinh_x + sin_r * sin_r);
            }
            g.laplacian(&u).iter().zip(&lap).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)
        };
        let e: Vec<f64> = [20, 30, 40, 50].iter().map(|&n| err(n)).collect();
        println!("W Δu − exact, n = 20, 30, 40, 50: {:?}", e.iter().map(|v| format!("{v:.2e}")).collect::<Vec<_>>());
        assert!(e[3] < 1e-2 * e[1] && e[2] < e[1] && e[1] < e[0], "{e:?}");
    }

    /// Zero momenta and spins: Brill–Lindquist, u = 0 exactly.
    #[test]
    fn brill_lindquist_limit_is_exact() {
        let mut p = r1();
        p[0].momentum = [0.0; 3];
        p[1].momentum = [0.0; 3];
        let tp = TwoPunctures::solve(&p, SpectralResolution { n_a: 12, n_b: 12, n_phi: 4 }).unwrap();
        assert!(tp.u_nodes.iter().all(|&v| v == 0.0));
        assert_eq!(tp.u([1.0, 2.0, 3.0]), 0.0);
        assert_eq!(tp.adm_mass(), 0.483 + 0.483);
    }

    /// Exponential convergence of u with the resolution for the R1 binary (momenta perpendicular to
    /// the axis), the ADM mass and the masses of the punctures.
    #[test]
    fn r1_converges_exponentially() {
        let pts = sample_points();
        let reference = TwoPunctures::solve(&r1(), SpectralResolution { n_a: 48, n_b: 48, n_phi: 16 }).unwrap();
        let uref: Vec<f64> = pts.iter().map(|&x| reference.u(x)).collect();
        let mut errs = Vec::new();
        for (n, np) in [(8, 4), (16, 8), (24, 12), (32, 16), (40, 16)] {
            let tp = TwoPunctures::solve(&r1(), SpectralResolution { n_a: n, n_b: n, n_phi: np }).unwrap();
            let e = pts.iter().zip(&uref).map(|(&x, u)| (tp.u(x) - u).abs()).fold(0.0, f64::max);
            println!("R1 {n} × {n} × {np}: max |u − u_ref| = {e:.2e} ({} Newton steps, residual {:.1e}), M_ADM {:.12}", tp.newton_iterations, tp.residual, tp.adm_mass());
            errs.push(e);
        }
        let (m, spread) = reference.adm_mass_and_spread();
        let pm = reference.puncture_masses();
        println!("R1: M_ADM = {m:.10} (spread over directions {spread:.1e}), puncture masses {:.6} {:.6}, u at the punctures {:.10}, u(0) = {:.10}", pm[0], pm[1], reference.u_at_punctures()[0], uref[0]);
        assert!(errs[4] < 2e-10, "{errs:?}");
        assert!(errs.windows(2).all(|w| w[1] < 0.2 * w[0]), "{errs:?}");
        assert!(spread < 1e-11);
        // Brügmann et al. 2008: E_ADM = 0.996 (rounded; the ADM mass of these data is 0.99570),
        // puncture masses 0.505
        assert!((m - 0.9957).abs() < 1e-4 && (pm[0] - 0.505).abs() < 5e-4 && (pm[0] - pm[1]).abs() < 1e-12, "{m} {pm:?}");
    }

    /// An independent check of the ADM mass: integrating Δu = −⅛ÂÂψ⁻⁷ over all of space gives
    /// M_ADM − Σm_i = (1/2π) ∫ ⅛ÂÂψ⁻⁷ d³x, here by Fejér quadrature in (A, B) and the trapezoidal rule in
    /// φ (d³x = W b sinh X sin R dX dR dφ). Also: the interpolant reproduces u at the collocation points.
    #[test]
    fn adm_mass_equals_the_volume_integral() {
        let res = SpectralResolution::default();
        let tp = TwoPunctures::solve(&r1(), res).unwrap();
        let g = Grid::new(res);
        let (nb, np) = (g.nb, g.np);
        let interp = (0..g.len())
            .map(|p| {
                let (i, j, k) = (p / (nb * np), (p / np) % nb, p % np);
                let x = tp.point(g.a[i], g.b[j], 2.0 * std::f64::consts::PI * k as f64 / np as f64);
                (tp.u(x) - tp.u_nodes[p]).abs()
            })
            .fold(0.0, f64::max);
        let fejer = |n: usize| -> (Vec<f64>, Vec<f64>) {
            (0..n)
                .map(|k| {
                    let th = std::f64::consts::PI * (k as f64 + 0.5) / n as f64;
                    let s: f64 = (1..=n / 2).map(|j| (2.0 * j as f64 * th).cos() / (4.0 * (j * j) as f64 - 1.0)).sum();
                    (th.cos(), 2.0 / n as f64 * (1.0 - 2.0 * s))
                })
                .unzip()
        };
        let volume = |n: usize, nphi: usize| {
            let (xs, ws) = fejer(n);
            let b = tp.frame.b;
            let mut sum = 0.0;
            for (s, wa) in xs.iter().zip(&ws) {
                let a = 0.5 * (s + 1.0);
                for (bb, wb) in xs.iter().zip(&ws) {
                    let sinh_x = 2.0 * a / (1.0 - a * a);
                    let sin_r = (1.0 - bb * bb) / (1.0 + bb * bb);
                    let w = b * b * (sinh_x * sinh_x + sin_r * sin_r);
                    let jac = w * b * sinh_x * sin_r / (1.0 - a * a) * 2.0 / (1.0 + bb * bb);
                    for k in 0..nphi {
                        let x = tp.point(a, *bb, 2.0 * std::f64::consts::PI * k as f64 / nphi as f64);
                        let ah = bowen_york_curvature(&tp.punctures, x);
                        let aa = ah[0] * ah[0] + ah[3] * ah[3] + ah[5] * ah[5] + 2.0 * (ah[1] * ah[1] + ah[2] * ah[2] + ah[4] * ah[4]);
                        sum += wa * wb * 2.0 * std::f64::consts::PI / nphi as f64 * aa / 8.0 * tp.psi(x).powi(-7) * jac;
                    }
                }
            }
            0.483 * 2.0 + sum / (2.0 * std::f64::consts::PI)
        };
        let (m_vol_30, m_vol) = (volume(30, 12), volume(48, 16));
        let m = tp.adm_mass();
        println!("R1: M_ADM from 1/r {m:.12}, from the volume integral {m_vol:.12} (n = 30: {m_vol_30:.12}); interpolant at the nodes {interp:.1e}");
        assert!(interp < 1e-13, "{interp:e}");
        assert!((m - m_vol).abs() < 1e-10, "{m} {m_vol}");
    }

    /// Spinning and boosted punctures: exponential convergence for one spinning puncture, and agreement
    /// with the finite-difference solver ([`crate::initial_data::punctures::BowenYorkData`]) within that solver's
    /// error, which falls with its grid.
    #[test]
    fn spin_and_finite_difference_agreement() {
        use crate::initial_data::punctures::{staggered, BowenYorkData};
        let pts = [[2.0, 1.0, 0.5], [-1.5, 2.5, 0.0], [0.5, -0.5, 3.0]];
        let p = vec![BowenYork { mass: 1.0, position: [0.0; 3], momentum: [0.0; 3], spin: [0.0, 0.0, 0.2] }];
        let r = TwoPunctures::solve(&p, SpectralResolution { n_a: 40, n_b: 40, n_phi: 8 }).unwrap();
        let mut errs = Vec::new();
        for n in [12, 20, 28] {
            let tp = TwoPunctures::solve(&p, SpectralResolution { n_a: n, n_b: n, n_phi: 8 }).unwrap();
            errs.push(pts.iter().map(|&x| (tp.u(x) - r.u(x)).abs()).fold(0.0, f64::max));
        }
        println!("spin 0.2, n = 12, 20, 28: max |u − u_40| = {:?}", errs.iter().map(|v| format!("{v:.2e}")).collect::<Vec<_>>());
        assert!(errs[2] < 1e-9 && errs[2] < 1e-3 * errs[0], "{errs:?}");
        // a boosted, spinning binary with unequal masses against finite differences (half width 8)
        let fd_err = |n: usize| {
            let h = 16.0 / (n - 1) as f64;
            let p = vec![
                BowenYork { mass: 0.6, position: staggered([1.0, 0.0, 0.0], h), momentum: [0.0, 0.1, 0.0], spin: [0.0, 0.0, 0.1] },
                BowenYork { mass: 0.4, position: staggered([-1.5, 0.0, 0.0], h), momentum: [0.0, -0.1, 0.05], spin: [0.05, 0.0, 0.0] },
            ];
            let fd = BowenYorkData::solve(p.clone(), n, h, 1e-12).unwrap();
            let tp = TwoPunctures::solve(&p, SpectralResolution { n_a: 32, n_b: 32, n_phi: 16 }).unwrap();
            let mut e = 0.0f64;
            for x in pts {
                let idx = |c: f64| ((c / h) + (n - 1) as f64 / 2.0).round() as usize;
                let (ix, iy, iz) = (idx(x[0]), idx(x[1]), idx(x[2]));
                let c = |i: usize| (i as f64 - (n - 1) as f64 / 2.0) * h;
                e = e.max((fd.u[(ix * n + iy) * n + iz] - tp.u([c(ix), c(iy), c(iz)])).abs());
            }
            e
        };
        let (e1, e2) = (fd_err(33), fd_err(65));
        println!("binary with spins and momenta: max |u_FD − u_spectral| {e1:.2e} (FD n = 33) → {e2:.2e} (n = 65)");
        assert!(e2 < 0.3 * e1 && e2 < 1e-3, "{e1:e} {e2:e}");
    }
}
