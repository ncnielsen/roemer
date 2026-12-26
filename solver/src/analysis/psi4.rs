//! Gravitational radiation in the nonlinear code: the Weyl scalar Ψ₄
//! (research plan, D3).
//!
//! From the 3+1 data, in vacuum, the electric and magnetic parts of the Weyl
//! tensor are
//! ```text
//!   E_ij = R_ij + K K_ij − K_ik K^k_j,
//!   B_ij = sym( ε_i^kl D_k K_lj ),     ε^ikl = [ikl]/√γ,
//! ```
//! and with the tetrad vector m̄ = (θ̂ − i φ̂)/√2
//! ```text
//!   Ψ₄ = (E_ij − i B_ij) m̄^i m̄^j.
//! ```
//! θ̂ and φ̂ have unit length and are orthogonal in the grid's metric γ ([`angular_vectors`]: Gram–Schmidt from
//! (−y, x, 0) and (x, y, z), as Brügmann et al., Phys. Rev. D 77, 024027, 2008, arXiv:gr-qc/0610128).
//! For an outgoing wave the E and B parts contribute equally, so
//! |Ψ₄| = 2 |E_ij m̄^i m̄^j|. For an ingoing one they cancel. The test with the
//! Teukolsky wave checks this, and with it the sign convention of B.
//! Matter terms of E_ij are omitted: extraction happens outside the sources.

use crate::spacetime::z4c::{inverse, sym6};

/// E_ij and B_ij (6 components each, xx, xy, xz, yy, yz, zz) from the physical
/// metric γ, its first derivatives `dgamma[k]` = ∂_kγ, the Ricci tensor of γ,
/// the extrinsic curvature K and its first derivatives `dk[k]` = ∂_kK.
pub fn weyl_eb(gamma: &[f64; 6], dgamma: &[[f64; 6]; 3], ricci: &[f64; 6], k: &[f64; 6], dk: &[[f64; 6]; 3]) -> ([f64; 6], [f64; 6]) {
    let gi = inverse(gamma);
    let g = |i: usize, j: usize| gamma[sym6(i, j)];
    let gu = |i: usize, j: usize| gi[sym6(i, j)];
    let kk = |i: usize, j: usize| k[sym6(i, j)];
    let ktr: f64 = (0..3).map(|i| (0..3).map(|j| gu(i, j) * kk(i, j)).sum::<f64>()).sum();
    // Christoffel symbols Γ^m_kl
    let dg = |c: usize, i: usize, j: usize| dgamma[c][sym6(i, j)];
    let mut chr = [[[0.0; 3]; 3]; 3];
    for m in 0..3 {
        for a in 0..3 {
            for b in 0..3 {
                chr[m][a][b] = 0.5 * (0..3).map(|l| gu(m, l) * (dg(a, l, b) + dg(b, l, a) - dg(l, a, b))).sum::<f64>();
            }
        }
    }
    // D_k K_lj
    let dkk = |kk_: usize, l: usize, j: usize| {
        dk[kk_][sym6(l, j)] - (0..3).map(|m| chr[m][kk_][l] * kk(m, j) + chr[m][kk_][j] * kk(l, m)).sum::<f64>()
    };
    let sqrt_g = (crate::spacetime::z4c::det(gamma)).sqrt();
    let levi = |a: usize, b: usize, c: usize| -> f64 {
        match (a, b, c) {
            (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1.0,
            (0, 2, 1) | (2, 1, 0) | (1, 0, 2) => -1.0,
            _ => 0.0,
        }
    };
    let mut e = [0.0; 6];
    let mut bm = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            // ε_i^kl D_k K_lj = γ_im [mkl]/√γ D_k K_lj
            let mut s = 0.0;
            for m in 0..3 {
                for kx in 0..3 {
                    for l in 0..3 {
                        let lv = levi(m, kx, l);
                        if lv != 0.0 {
                            s += g(i, m) * lv * dkk(kx, l, j);
                        }
                    }
                }
            }
            bm[i][j] = s / sqrt_g;
        }
    }
    let mut b = [0.0; 6];
    for (c, (i, j)) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].into_iter().enumerate() {
        // K_ik K^k_j = K_ik γ^kl K_lj
        let kkj: f64 = (0..3).map(|a| (0..3).map(|l| kk(i, a) * gu(a, l) * kk(l, j)).sum::<f64>()).sum();
        e[c] = ricci[c] + ktr * kk(i, j) - kkj;
        b[c] = 0.5 * (bm[i][j] + bm[j][i]);
    }
    (e, b)
}

/// The unit vectors θ̂ and φ̂ at position `x` (relative to the centre), orthonormal in the metric `g` (xx, xy, xz, yy,
/// yz, zz): Gram–Schmidt with the triad of Brügmann et al. 2008. φ̂ keeps the direction u = (−y, x, 0); the radial vector
/// v = (x, y, z) gives up its part along u; θ̂ is w^i = γ^ia ε_abc u^b v^c. The covector ε_abc u^b v^c is the flat θ̂, whether or
/// not v has given up that part, so θ̂ is the flat one with its index raised by γ. Each is divided by its length in γ.
pub fn angular_vectors(g: &[f64; 6], x: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
    let rho = (x[0] * x[0] + x[1] * x[1]).sqrt();
    let (st, ct) = (rho / r, x[2] / r);
    let (cp, sp) = if rho > 0.0 { (x[0] / rho, x[1] / rho) } else { (1.0, 0.0) };
    let gi = inverse(g);
    let low = [ct * cp, ct * sp, -st];
    let up: [f64; 3] = std::array::from_fn(|i| (0..3).map(|a| gi[sym6(i, a)] * low[a]).sum());
    let len = (0..3).map(|i| up[i] * low[i]).sum::<f64>().sqrt();
    let u = [-sp, cp, 0.0];
    let lu = (0..3).map(|i| (0..3).map(|j| g[sym6(i, j)] * u[i] * u[j]).sum::<f64>()).sum::<f64>().sqrt();
    (up.map(|v| v / len), u.map(|v| v / lu))
}

/// Ψ₄ = (E − iB)_ij m̄^i m̄^j at position `x` (relative to the centre), with m̄ = (θ̂ − iφ̂)/√2 and θ̂, φ̂ orthonormal in the
/// metric `g` there ([`angular_vectors`]). Returns (Re, Im). The processor and the GPU paths use this one function.
pub fn psi4_from_eb(e: &[f64; 6], b: &[f64; 6], g: &[f64; 6], x: [f64; 3]) -> [f64; 2] {
    let (th, ph) = angular_vectors(g, x);
    let contract = |t: &[f64; 6], u: &[f64; 3], v: &[f64; 3]| -> f64 {
        let mut s = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                s += t[sym6(i, j)] * u[i] * v[j];
            }
        }
        s
    };
    // X m̄m̄ = ½(X_θθ − X_φφ) − i X_θφ
    let q = |t: &[f64; 6]| 0.5 * (contract(t, &th, &th) - contract(t, &ph, &ph));
    let p = |t: &[f64; 6]| contract(t, &th, &ph);
    // (E − iB) m̄m̄ = (q(E) − i p(E)) − i (q(B) − i p(B))
    [q(e) - p(b), -p(e) - q(b)]
}

/// E_ij m̄^i m̄^j (Re, Im), the electric part of Ψ₄ alone.
pub fn electric_part(e: &[f64; 6], g: &[f64; 6], x: [f64; 3]) -> [f64; 2] {
    psi4_from_eb(e, &[0.0; 6], g, x)
}

/// The flat metric (xx, xy, xz, yy, yz, zz).
pub const FLAT: [f64; 6] = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];

/// The physical metric γ = γ̃/χ from (χ, γ̃), a grid's first seven fields.
pub fn physical_metric(u: &[f64; 7]) -> [f64; 6] {
    std::array::from_fn(|c| u[1 + c] / u[0])
}

/// Where a grid's χ and γ̃ (its fields 0 to 6) lie in memory: field c of point p at `data[p·stride + c·step]`.
#[derive(Clone, Copy)]
pub struct MetricFields<'a> {
    data: &'a [f64],
    stride: usize,
    step: usize,
}

impl<'a> MetricFields<'a> {
    /// The state of a grid, `nf` fields per point ([`crate::spacetime::z4c_grid::Z4cGrid::raw`]).
    pub fn point_major(data: &'a [f64], nf: usize) -> Self {
        Self { data, stride: nf, step: 1 }
    }

    /// Field by field, each over all `npts` points.
    pub fn field_major(data: &'a [f64], npts: usize) -> Self {
        Self { data, stride: 1, step: npts }
    }

    /// γ at `x`: χ and γ̃ interpolated (4×4×4 Lagrange), then γ̃/χ.
    fn at(&self, n: usize, h: f64, x: [f64; 3]) -> [f64; 6] {
        physical_metric(&std::array::from_fn(|c| crate::analysis::sphere::interpolate(self.data, n, h, self.stride, c * self.step, x).expect("sphere outside the grid")))
    }
}

/// The output's attribute that names the angular vectors of its Ψ₄ ([`Psi4Vectors`]).
pub const PSI4_VECTORS: &str = "psi4_vectors";

/// The angular vectors an output's Ψ₄ was taken with.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Psi4Vectors {
    /// Unit length in the flat metric: outputs without the attribute.
    Flat,
    /// Orthonormal in the grid's metric.
    Orthonormal,
    /// Flat before this time, orthonormal from it on: a run resumed there from a checkpoint with flat vectors (a checkpoint
    /// is written before the observations of its time, so the row at that time is written after the resume).
    OrthonormalFrom(f64),
}

impl Psi4Vectors {
    /// Of an output, from its attribute. An error is a [`crate::Error::Waveform`].
    pub fn of(o: &crate::run::output::RunOutput) -> crate::Result<Self> {
        match o.attr(PSI4_VECTORS) {
            None => Ok(Self::Flat),
            Some("orthonormal") => Ok(Self::Orthonormal),
            Some(a) => a.strip_prefix("orthonormal from t = ").and_then(|t| t.parse().ok()).map(Self::OrthonormalFrom).ok_or_else(|| crate::Error::waveform(format!("attribute {PSI4_VECTORS} = \"{a}\": not known"))),
        }
    }

    /// The factor that brings a Ψ₄ recorded at time `t` on the sphere of isotropic radius `r` around mass `m` to
    /// orthonormal vectors: 1/(1 + m/2r)⁴ for flat ones, γ being (1 + m/2r)⁴ δ far out.
    pub fn correction(&self, t: f64, r: f64, m: f64) -> f64 {
        match self {
            Self::Orthonormal => 1.0,
            Self::OrthonormalFrom(t0) if t >= t0 - 1e-9 => 1.0,
            _ => (1.0 + m / (2.0 * r)).powi(-4),
        }
    }
}

impl std::fmt::Display for Psi4Vectors {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            Self::Flat => write!(f, "flat"),
            Self::Orthonormal => write!(f, "orthonormal"),
            Self::OrthonormalFrom(t) => write!(f, "orthonormal from t = {t:?}"),
        }
    }
}

/// Name the vectors in the output of a run that records Ψ₄.
pub(crate) fn note_vectors(rf: &crate::run::runfile::RunFile, out: &mut crate::run::output::RunOutput) {
    let field = |v: &toml::Value| v.as_str().is_some_and(|s| s.contains("psi4"));
    if rf.observe.iter().any(|o| matches!(o.kind.as_str(), "waves" | "psi4") || o.keys.get("fields").and_then(|v| v.as_array()).is_some_and(|a| a.iter().any(field))) {
        out.set_attr(PSI4_VECTORS, &Psi4Vectors::Orthonormal.to_string());
    }
}

/// After `out` was taken from a checkpoint at time `t`: if its Ψ₄ so far has flat vectors, say from when it has not.
pub(crate) fn note_vectors_resumed(rf: &crate::run::runfile::RunFile, out: &mut crate::run::output::RunOutput, t: f64) {
    if out.attr(PSI4_VECTORS).is_none() {
        note_vectors(rf, out);
        if out.attr(PSI4_VECTORS).is_some() {
            out.set_attr(PSI4_VECTORS, &Psi4Vectors::OrthonormalFrom(t).to_string());
        }
    }
}

// ---------------------------------------------------------------------------
// Modes and radiated energy and angular momentum
// ---------------------------------------------------------------------------

fn factorial(n: i64) -> f64 {
    (1..=n).map(|k| k as f64).product()
}

/// Spin-weighted spherical harmonic ₛY_lm(θ, φ) (Goldberg et al. 1967, the
/// convention of numerical relativity, e.g. ₋₂Y₂₀ = ¼√(15/2π) sin²θ).
/// Returns (Re, Im).
pub fn spin_weighted_ylm(s: i64, l: i64, m: i64, theta: f64, phi: f64) -> [f64; 2] {
    assert!(l >= s.abs() && m.abs() <= l);
    // Goldberg et al. (1967), as numerical relativity uses it:
    // ₛY_lm = (−1)^m √((l+m)!(l−m)!(2l+1) / (4π (l+s)!(l−s)!)) sin^{2l}(θ/2)
    //         Σ_r C(l−s, r) C(l+s, r+s−m) (−1)^{l−r−s} cot^{2r+s−m}(θ/2) e^{imφ},
    // written with sin^{2l−p}(θ/2) cos^p(θ/2), p = 2r+s−m ≥ 0, so the poles are regular.
    // (Review B8: the earlier Wigner-d form had the wrong sign for odd m.)
    let binom = |n: i64, k: i64| -> f64 { if k < 0 || k > n { 0.0 } else { factorial(n) as f64 / (factorial(k) * factorial(n - k)) as f64 } };
    let (c, sn) = ((0.5 * theta).cos(), (0.5 * theta).sin());
    let norm = ((factorial(l + m) * factorial(l - m)) as f64 * (2 * l + 1) as f64 / (4.0 * std::f64::consts::PI * (factorial(l + s) * factorial(l - s)) as f64)).sqrt();
    let mut sum = 0.0;
    for r in 0..=(l - s) {
        let b = binom(l - s, r) * binom(l + s, r + s - m);
        if b == 0.0 {
            continue;
        }
        let p = 2 * r + s - m;
        if p < 0 || p > 2 * l {
            continue;
        }
        let sign = if (l - r - s).rem_euclid(2) == 0 { 1.0 } else { -1.0 };
        sum += sign * b * sn.powi((2 * l - p) as i32) * c.powi(p as i32);
    }
    let sgn_m = if m.rem_euclid(2) == 0 { 1.0 } else { -1.0 };
    let a = sgn_m * norm * sum;
    [a * (m as f64 * phi).cos(), a * (m as f64 * phi).sin()]
}

/// Mode coefficient ∮ Ψ₄ conj(₋₂Y_lm) dΩ of values at the nodes of `sphere`.
pub fn psi4_mode(sphere: &crate::analysis::sphere::SphereQuadrature, psi4: &[[f64; 2]], l: i64, m: i64) -> [f64; 2] {
    let mut c = [0.0; 2];
    for (q, p) in sphere.nodes.iter().zip(psi4) {
        let y = spin_weighted_ylm(-2, l, m, q.theta, q.phi);
        // p · conj(y)
        c[0] += q.weight * (p[0] * y[0] + p[1] * y[1]);
        c[1] += q.weight * (p[1] * y[0] - p[0] * y[1]);
    }
    c
}

/// Radiated energy and angular momentum through a sphere from Ψ₄ sampled in
/// time (Ruiz et al. 2008):
/// ```text
///   dE/dt   =  (r²/16π) ∮ |∫Ψ₄ dt|² dΩ,
///   dJ_z/dt = −(r²/16π) Re ∮ conj(∫Ψ₄ dt) ∂_φ(∬Ψ₄ dt dt′) dΩ.
/// ```
/// The time integrals start at zero, so Ψ₄ must start at zero (the wave must
/// not yet have reached the sphere). Trapezoidal rule in time; ∂_φ spectral
/// along each ring of the quadrature.
#[derive(Debug, Clone)]
pub struct Psi4Flux {
    pub sphere: crate::analysis::sphere::SphereQuadrature,
    prev: Option<Vec<[f64; 2]>>,
    int1: Vec<[f64; 2]>,
    int2: Vec<[f64; 2]>,
    last: (f64, f64),
    /// Radiated energy and angular momentum so far.
    pub energy: f64,
    pub angular_momentum: f64,
}

impl Psi4Flux {
    /// The accumulator state as a flat list (for run checkpoints): has-prev
    /// flag, prev, ∫Ψ₄, ∬Ψ₄ (2 per node each), last (power, torque), E, J.
    pub fn checkpoint_state(&self) -> Vec<f64> {
        let mut v = vec![self.prev.is_some() as u8 as f64];
        if let Some(p) = &self.prev {
            v.extend(p.iter().flatten());
        }
        v.extend(self.int1.iter().flatten());
        v.extend(self.int2.iter().flatten());
        v.extend([self.last.0, self.last.1, self.energy, self.angular_momentum]);
        v
    }

    /// How many rings the sphere of a state written by [`Self::checkpoint_state`] has; None if no sphere has a state of that length.
    pub(crate) fn rings_of_state(v: &[f64]) -> Option<usize> {
        let per_node = if *v.first()? != 0.0 { 6 } else { 4 };
        // (n rings of 2n nodes)
        let n = ((v.len().checked_sub(5)? / per_node / 2) as f64).sqrt().round() as usize;
        (n > 0 && 5 + per_node * 2 * n * n == v.len()).then_some(n)
    }

    /// Restore what [`Self::checkpoint_state`] wrote.
    pub fn restore_state(&mut self, v: &[f64]) {
        let n = self.int1.len();
        let pairs = |s: &[f64]| -> Vec<[f64; 2]> { s.chunks(2).map(|c| [c[0], c[1]]).collect() };
        let mut o = 1;
        self.prev = if v[0] != 0.0 {
            o += 2 * n;
            Some(pairs(&v[1..1 + 2 * n]))
        } else {
            None
        };
        self.int1 = pairs(&v[o..o + 2 * n]);
        self.int2 = pairs(&v[o + 2 * n..o + 4 * n]);
        let t = &v[o + 4 * n..];
        assert_eq!(t.len(), 4, "Psi4Flux checkpoint length");
        self.last = (t[0], t[1]);
        self.energy = t[2];
        self.angular_momentum = t[3];
    }

    pub fn new(sphere: crate::analysis::sphere::SphereQuadrature) -> Self {
        let n = sphere.nodes.len();
        Self { sphere, prev: None, int1: vec![[0.0; 2]; n], int2: vec![[0.0; 2]; n], last: (0.0, 0.0), energy: 0.0, angular_momentum: 0.0 }
    }

    /// Add the next sample (Ψ₄ at every node, a time `dt` after the previous
    /// one; `dt` is ignored for the first sample). Returns (dE/dt, dJ_z/dt).
    pub fn add(&mut self, psi4: &[[f64; 2]], dt: f64) -> (f64, f64) {
        assert_eq!(psi4.len(), self.int1.len());
        if let Some(prev) = &self.prev {
            for i in 0..psi4.len() {
                let old1 = self.int1[i];
                for c in 0..2 {
                    self.int1[i][c] += 0.5 * dt * (prev[i][c] + psi4[i][c]);
                    self.int2[i][c] += 0.5 * dt * (old1[c] + self.int1[i][c]);
                }
            }
        }
        let (power, torque) = flux_from_integrals(&self.sphere, &self.int1, &self.int2);
        if self.prev.is_some() {
            self.energy += 0.5 * dt * (self.last.0 + power);
            self.angular_momentum += 0.5 * dt * (self.last.1 + torque);
        }
        self.last = (power, torque);
        self.prev = Some(psi4.to_vec());
        (power, torque)
    }
}

/// Power and torque (dE/dt, dJ_z/dt) from ∫Ψ₄ and ∬Ψ₄ at the nodes of a
/// sphere (see [`Psi4Flux`]).
pub fn flux_from_integrals(sphere: &crate::analysis::sphere::SphereQuadrature, int1: &[[f64; 2]], int2: &[[f64; 2]]) -> (f64, f64) {
    let r2 = sphere.radius * sphere.radius;
    let nphi = sphere.n_phi;
    let mut p = 0.0;
    let mut tq = 0.0;
    for ring in 0..sphere.n_theta {
        let base = ring * nphi;
        let re: Vec<f64> = (0..nphi).map(|k| int2[base + k][0]).collect();
        let im: Vec<f64> = (0..nphi).map(|k| int2[base + k][1]).collect();
        let (dre, dim) = (crate::analysis::flux::ring_derivative(&re), crate::analysis::flux::ring_derivative(&im));
        for k in 0..nphi {
            let q = &sphere.nodes[base + k];
            let a = int1[base + k];
            p += q.weight * (a[0] * a[0] + a[1] * a[1]);
            // Re(conj(a) · d) = a_re d_re + a_im d_im
            tq += q.weight * (a[0] * dre[k] + a[1] * dim[k]);
        }
    }
    let power = r2 / (16.0 * std::f64::consts::PI) * p;
    let torque = -r2 / (16.0 * std::f64::consts::PI) * tq;
    (power, torque)
}

fn twiddles(n: usize) -> Vec<(f64, f64)> {
    (0..n).map(|m| {
        let a = 2.0 * std::f64::consts::PI * m as f64 / n as f64;
        (a.cos(), a.sin())
    }).collect()
}

/// Forward: c_k = (1/N) Σ_j x_j e^{−2πi jk/N}.
fn coefficients(series: &[[f64; 2]], tw: &[(f64, f64)]) -> Vec<[f64; 2]> {
    let n = series.len();
    (0..n).map(|k| {
        let (mut re, mut im) = (0.0, 0.0);
        for (j, x) in series.iter().enumerate() {
            let (c, s) = tw[(j * k) % n];
            re += x[0] * c + x[1] * s;
            im += x[1] * c - x[0] * s;
        }
        [re / n as f64, im / n as f64]
    }).collect()
}

/// The Fourier coefficients of a complex series, as [`ffi_integrals`] takes them.
pub(crate) fn dft(series: &[[f64; 2]]) -> Vec<[f64; 2]> {
    coefficients(series, &twiddles(series.len()))
}

/// Fixed-frequency integration (Reisswig & Pollney, CQG 28, 195015, 2011) of
/// a complex time series sampled every `dt`: with Ψ(t) = Σ c_k e^{iω_k t},
/// ```text
///   ∫Ψ = Σ c_k/(iω'_k) e^{iω_k t},   ∬Ψ = −Σ c_k/ω'_k² e^{iω_k t},
///   ω'_k = ω_k if |ω_k| ≥ ω₀, else ±ω₀ (+ω₀ for ω_k = 0).
/// ```
/// Frequencies below ω₀ are not amplified, so slow non-radiative offsets do
/// not grow into drifts. Direct DFT (O(N²)); the series is treated as
/// periodic, so it should start and end near zero.
pub fn ffi_integrals(series: &[[f64; 2]], dt: f64, omega0: f64) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
    let n = series.len();
    let tw = twiddles(n);
    let coef = coefficients(series, &tw);
    let mut c1 = vec![[0.0; 2]; n];
    let mut c2 = vec![[0.0; 2]; n];
    for k in 0..n {
        let kk = if k <= n / 2 { k as f64 } else { k as f64 - n as f64 };
        let w = 2.0 * std::f64::consts::PI * kk / (n as f64 * dt);
        let wp = if w.abs() >= omega0 { w } else if w < 0.0 { -omega0 } else { omega0 };
        let c = coef[k];
        // c/(iω') = −i c/ω'
        c1[k] = [c[1] / wp, -c[0] / wp];
        c2[k] = [-c[0] / (wp * wp), -c[1] / (wp * wp)];
    }
    let inverse = |cs: &[[f64; 2]]| -> Vec<[f64; 2]> {
        (0..n).map(|j| {
            let (mut re, mut im) = (0.0, 0.0);
            for (k, c) in cs.iter().enumerate() {
                let (co, si) = tw[(j * k) % n];
                re += c[0] * co - c[1] * si;
                im += c[0] * si + c[1] * co;
            }
            [re, im]
        }).collect()
    };
    (inverse(&c1), inverse(&c2))
}

/// Radiated energy and J_z, with the power and torque at every sample, from
/// a stored Ψ₄ time series on a sphere (`series[t][node]`, every `dt`), the
/// time integrals by fixed-frequency integration with cut-off ω₀.
#[derive(Debug, Clone)]
pub struct FfiFlux {
    pub energy: f64,
    pub angular_momentum: f64,
    pub power: Vec<f64>,
    pub torque: Vec<f64>,
}

pub fn ffi_flux(sphere: &crate::analysis::sphere::SphereQuadrature, series: &[Vec<[f64; 2]>], dt: f64, omega0: f64) -> FfiFlux {
    use rayon::prelude::*;
    let nodes = sphere.nodes.len();
    let per_node: Vec<(Vec<[f64; 2]>, Vec<[f64; 2]>)> = (0..nodes)
        .into_par_iter()
        .map(|i| {
            let s: Vec<[f64; 2]> = series.iter().map(|row| row[i]).collect();
            ffi_integrals(&s, dt, omega0)
        })
        .collect();
    let (mut power, mut torque) = (Vec::with_capacity(series.len()), Vec::with_capacity(series.len()));
    for t in 0..series.len() {
        let int1: Vec<[f64; 2]> = per_node.iter().map(|(a, _)| a[t]).collect();
        let int2: Vec<[f64; 2]> = per_node.iter().map(|(_, b)| b[t]).collect();
        let (p, tq) = flux_from_integrals(sphere, &int1, &int2);
        power.push(p);
        torque.push(tq);
    }
    let trap = |v: &[f64]| v.windows(2).map(|w| 0.5 * dt * (w[0] + w[1])).sum::<f64>();
    FfiFlux { energy: trap(&power), angular_momentum: trap(&torque), power, torque }
}

#[cfg(test)]
mod tests {
    use super::spin_weighted_ylm as swy;

    /// ₋₂Y₂m against their closed forms (the convention of numerical relativity), every m,
    /// so a sign error for odd m (review B8) is caught.
    #[test]
    fn spin_weighted_harmonics_l2_match_closed_forms() {
        let pi = std::f64::consts::PI;
        let (th, ph): (f64, f64) = (0.7, 0.3);
        let (st, ct) = (th.sin(), th.cos());
        let exact: [(i64, f64); 5] = [
            (2, (5.0 / (64.0 * pi)).sqrt() * (1.0 + ct).powi(2)),
            (1, (5.0 / (16.0 * pi)).sqrt() * st * (1.0 + ct)),
            (0, (15.0 / (32.0 * pi)).sqrt() * st * st),
            (-1, (5.0 / (16.0 * pi)).sqrt() * st * (1.0 - ct)),
            (-2, (5.0 / (64.0 * pi)).sqrt() * (1.0 - ct).powi(2)),
        ];
        for (m, a) in exact {
            let y = swy(-2, 2, m, th, ph);
            let (re, im) = (a * (m as f64 * ph).cos(), a * (m as f64 * ph).sin());
            assert!((y[0] - re).abs() < 1e-14 && (y[1] - im).abs() < 1e-14, "m = {m}: {y:?} vs ({re}, {im})");
        }
    }

    use super::*;
    use crate::analysis::sphere::SphereQuadrature;
    use std::f64::consts::PI;

    /// Orthonormality of ₋₂Y_lm under the sphere quadrature, and the known
    /// closed forms ₋₂Y₂₀ = ¼√(15/2π) sin²θ, ₋₂Y₂₂ = ½√(5/π) cos⁴(θ/2) e^{2iφ}.
    #[test]
    fn spin_weighted_harmonics() {
        let (th, ph): (f64, f64) = (0.7, 0.3);
        let y20 = spin_weighted_ylm(-2, 2, 0, th, ph);
        assert!((y20[0] - 0.25 * (15.0 / (2.0 * PI)).sqrt() * th.sin().powi(2)).abs() < 1e-14);
        let y22 = spin_weighted_ylm(-2, 2, 2, th, ph);
        let a = 0.5 * (5.0 / PI).sqrt() * (0.5 * th).cos().powi(4);
        assert!((y22[0] - a * (2.0 * ph).cos()).abs() < 1e-14 && (y22[1] - a * (2.0 * ph).sin()).abs() < 1e-14);
        let sphere = SphereQuadrature::new(1.0, 10);
        let modes: Vec<(i64, i64)> = (2..=4).flat_map(|l| (-l..=l).map(move |m| (l, m))).collect();
        for &(l1, m1) in &modes {
            let vals: Vec<[f64; 2]> = sphere.nodes.iter().map(|q| spin_weighted_ylm(-2, l1, m1, q.theta, q.phi)).collect();
            for &(l2, m2) in &modes {
                let c = psi4_mode(&sphere, &vals, l2, m2);
                let want = if (l1, m1) == (l2, m2) { 1.0 } else { 0.0 };
                assert!((c[0] - want).abs() < 1e-12 && c[1].abs() < 1e-12, "({l1},{m1})·({l2},{m2}) = {c:?}");
            }
        }
    }

    /// A circular binary in the quadrupole approximation, I_ij = μa² n_i n_j,
    /// n = (cos ωt, sin ωt, 0), counter-clockwise: far away
    /// Ψ₄ = −ḧ_ij m̄^i m̄^j = −(2/r) I⁽⁴⁾_ij(t − r) m̄^i m̄^j (as for the outgoing
    /// Teukolsky wave of the D3 test, Ψ₄ = 2E m̄m̄ with E = −½ḧ). The amplitude
    /// is switched on smoothly so that Ψ₄ starts from zero. In the steady state
    /// P = (32/5) μ²a⁴ω⁶ and dJ_z/dt = P/ω > 0. Also checks that Ψ₄ is
    /// carried by the ℓ = 2, m = ±2 modes.
    #[test]
    fn circular_binary_energy_and_angular_momentum() {
        let (mu, a, w, radius, tau) = (1.0, 1.0, 0.5, 100.0, 20.0);
        let sphere = SphereQuadrature::new(radius, 12);
        // envelope: the C⁴ smoothstep e(x) = x⁵(126 − 420x + 540x² − 315x³ + 70x⁴),
        // x = u/τ, so that Ψ₄ ∝ (e I)⁽⁴⁾ has no delta functions at the ends of the ramp.
        let coef = [0.0, 0.0, 0.0, 0.0, 0.0, 126.0, -420.0, 540.0, -315.0, 70.0];
        let env = |u: f64, k: usize| -> f64 {
            if u <= 0.0 {
                return 0.0;
            }
            if u >= tau {
                return if k == 0 { 1.0 } else { 0.0 };
            }
            let x = u / tau;
            let mut v = 0.0;
            for (p, c) in coef.iter().enumerate() {
                if p >= k {
                    let fall: f64 = (0..k).map(|j| (p - j) as f64).product();
                    v += c * fall * x.powi((p - k) as i32);
                }
            }
            v / tau.powi(k as i32)
        };
        // I_xx = ½μa²(1 + cos 2ωu), I_yy = ½μa²(1 − cos 2ωu), I_xy = ½μa² sin 2ωu
        let i_der = |u: f64, k: usize| -> [f64; 6] {
            let x = 2.0 * w * u;
            let f = (2.0 * w).powi(k as i32);
            let (cs, sn) = match k % 4 {
                0 => (x.cos(), x.sin()),
                1 => (-x.sin(), x.cos()),
                2 => (-x.cos(), -x.sin()),
                _ => (x.sin(), -x.cos()),
            };
            let c0 = if k == 0 { 1.0 } else { 0.0 };
            let s = 0.5 * mu * a * a;
            [s * (c0 + f * cs), s * f * sn, 0.0, s * (c0 - f * cs), 0.0, 0.0]
        };
        let binom = [1.0, 4.0, 6.0, 4.0, 1.0];
        let i4 = |u: f64| -> [f64; 6] {
            let mut out = [0.0; 6];
            for k in 0..=4 {
                let ik = i_der(u, 4 - k);
                for c in 0..6 {
                    out[c] += binom[k] * env(u, k) * ik[c];
                }
            }
            out
        };
        let mut flux = Psi4Flux::new(sphere.clone());
        let dt = 0.02;
        let t_end = radius + tau + 4.0 * PI / w;
        let mut t = radius - 1.0;
        let (mut p_sum, mut j_sum, mut cnt) = (0.0, 0.0, 0);
        let mut last_psi = Vec::new();
        let mut first = true;
        while t <= t_end + 1e-9 {
            let u = t - radius;
            let d4 = i4(u);
            let psi: Vec<[f64; 2]> = sphere
                .nodes
                .iter()
                .map(|q| {
                    let e = d4.map(|v| -0.5 * (2.0 / radius) * v); // E = −½ḧ, ḧ = (2/r) I⁽⁴⁾
                    let pe = electric_part(&e, &FLAT, q.x);
                    [2.0 * pe[0], 2.0 * pe[1]]
                })
                .collect();
            let (p, tq) = flux.add(&psi, if first { 0.0 } else { dt });
            first = false;
            if u > tau + 1.0 {
                p_sum += p;
                j_sum += tq;
                cnt += 1;
            }
            last_psi = psi;
            t += dt;
        }
        let p_exact = 32.0 / 5.0 * mu * mu * a.powi(4) * w.powi(6);
        let (p, tq) = (p_sum / cnt as f64, j_sum / cnt as f64);
        let total: f64 = (2..=4).flat_map(|l| (-l..=l).map(move |m| (l, m))).map(|(l, m)| {
            let c = psi4_mode(&sphere, &last_psi, l, m);
            c[0] * c[0] + c[1] * c[1]
        }).sum();
        let c22 = psi4_mode(&sphere, &last_psi, 2, 2);
        let c2m2 = psi4_mode(&sphere, &last_psi, 2, -2);
        let frac22 = (c22[0].powi(2) + c22[1].powi(2) + c2m2[0].powi(2) + c2m2[1].powi(2)) / total;
        println!("Ψ₄ flux, circular binary: P/P_exact = {:.6}, (dJ/dt)·ω/P = {:.6}, ℓ=2,|m|=2 fraction {frac22:.6}, E = {:.4e}, J = {:.4e}",
            p / p_exact, tq * w / p, flux.energy, flux.angular_momentum);
        assert!((p / p_exact - 1.0).abs() < 1e-3, "power");
        assert!((tq * w / p - 1.0).abs() < 1e-3, "dJ/dt = P/ω");
        assert!(frac22 > 1.0 - 1e-10, "not a pure ℓ = 2, |m| = 2 signal");
    }

    /// Fixed-frequency integration against the time-domain [`Psi4Flux`] on a
    /// steady circular binary Ψ₄ switched on and off by smooth ramps (which
    /// leave integration constants that spoil time-domain integration), plus a
    /// slow non-radiative bump (as a junk offset at an extraction sphere).
    /// FFI must give the analytic plateau power and dJ/dt = P/ω, and its
    /// totals must barely change when the bump is added.
    #[test]
    fn fixed_frequency_integration() {
        let (mu, a, w, radius) = (1.0, 1.0, 0.5, 50.0);
        let sphere = SphereQuadrature::new(radius, 12);
        let (dt, t_end, ramp) = (0.1, 120.0, 20.0);
        let n = (t_end / dt) as usize;
        let smooth = |x: f64| if x <= 0.0 { 0.0 } else if x >= 1.0 { 1.0 } else { x * x * x * (10.0 - 15.0 * x + 6.0 * x * x) };
        let window = |t: f64| smooth(t / ramp) * smooth((t_end - t) / ramp);
        // steady I⁽⁴⁾ of the binary: (2ω)⁴ · ½μa² (cos, sin, −cos) 2ωt
        let i4 = |t: f64| -> [f64; 6] {
            let (x, f, s) = (2.0 * w * t, (2.0 * w).powi(4), 0.5 * mu * a * a);
            [s * f * x.cos(), s * f * x.sin(), 0.0, -s * f * x.cos(), 0.0, 0.0]
        };
        let peak = 2.0 * (2.0 / radius) * 0.5 * mu * a * a * (2.0 * w).powi(4);
        let make = |bump: f64| -> Vec<Vec<[f64; 2]>> {
            (0..n).map(|j| {
                let t = j as f64 * dt;
                let d4 = i4(t);
                let b = bump * peak * (-((t - 50.0) / 12.0).powi(2)).exp();
                sphere.nodes.iter().map(|q| {
                    let e = d4.map(|v| -0.5 * (2.0 / radius) * v);
                    let pe = electric_part(&e, &FLAT, q.x);
                    // a slowly rotating m = 1 bump, b e^{iΩt} (x + iy)/r with Ω = 0.2
                    // below the cut-off, so that it carries angular momentum too
                    let (c, sn) = ((0.2 * t).cos(), (0.2 * t).sin());
                    let (xr, yr) = (q.x[0] / radius, q.x[1] / radius);
                    let bb = [b * (c * xr - sn * yr), b * (sn * xr + c * yr)];
                    [window(t) * 2.0 * pe[0] + bb[0], window(t) * 2.0 * pe[1] + bb[1]]
                }).collect()
            }).collect()
        };
        let time_domain = |series: &[Vec<[f64; 2]>]| {
            let mut f = Psi4Flux::new(sphere.clone());
            let mut out = Vec::new();
            for (j, row) in series.iter().enumerate() {
                out.push(f.add(row, if j == 0 { 0.0 } else { dt }));
            }
            (f.energy, f.angular_momentum, out)
        };
        let p_exact = 32.0 / 5.0 * mu * mu * a.powi(4) * w.powi(6);
        let plateau = |v: &[f64]| {
            let r: Vec<f64> = (0..n).filter(|&j| (40.0..80.0).contains(&(j as f64 * dt))).map(|j| v[j]).collect();
            r.iter().sum::<f64>() / r.len() as f64
        };
        let omega0 = 0.5 * 2.0 * w;
        let clean = make(0.0);
        let bumped = make(0.01);
        let f0 = ffi_flux(&sphere, &clean, dt, omega0);
        let f1 = ffi_flux(&sphere, &bumped, dt, omega0);
        let (e_td0, j_td0, _) = time_domain(&clean);
        let (e_td1, j_td1, _) = time_domain(&bumped);
        let (pp, tq) = (plateau(&f0.power), plateau(&f0.torque));
        println!(
            "FFI: plateau P/P_exact = {:.5}, (dJ/dt)ω/P = {:.5}; E, J {:.4e}, {:.4e}; with a 1% slow bump: FFI ΔE/E = {:.1e}, ΔJ/J = {:.1e}; time domain ΔE/E = {:.1e}, ΔJ/J = {:.1e}",
            pp / p_exact, tq * w / pp, f0.energy, f0.angular_momentum,
            f1.energy / f0.energy - 1.0, f1.angular_momentum / f0.angular_momentum - 1.0,
            e_td1 / e_td0 - 1.0, j_td1 / j_td0 - 1.0
        );
        assert!((pp / p_exact - 1.0).abs() < 2e-3, "plateau power");
        assert!((tq * w / pp - 1.0).abs() < 2e-3, "dJ/dt = P/ω");
        assert!((f1.energy / f0.energy - 1.0).abs() < 1e-2 && (f1.angular_momentum / f0.angular_momentum - 1.0).abs() < 1e-2, "FFI sensitive to the slow bump");
        assert!((e_td1 / e_td0 - 1.0).abs() > 10.0 * (f1.energy / f0.energy - 1.0).abs(), "time domain should suffer from the bump");
        assert!((j_td1 / j_td0 - 1.0).abs() > 10.0 * (f1.angular_momentum / f0.angular_momentum - 1.0).abs().max(1e-4), "time-domain J should suffer from the bump");
    }
}

/// Ψ₄ at the nodes of `sphere` from Weyl fields `w` (point-major, 12 per point, as
/// [`crate::spacetime::z4c_grid::Z4cGrid::weyl_fields`]) and the `metric` of the same grid, both by 4×4×4 Lagrange
/// interpolation.
pub fn sample_psi4(w: &[f64], metric: MetricFields, n: usize, h: f64, sphere: &crate::analysis::sphere::SphereQuadrature) -> Vec<[f64; 2]> {
    use rayon::prelude::*;
    sphere
        .nodes
        .par_iter()
        .map(|q| {
            let v: [f64; 12] = std::array::from_fn(|c| crate::analysis::sphere::interpolate(w, n, h, 12, c, q.x).expect("sphere outside the grid"));
            psi4_from_eb(&v[0..6].try_into().unwrap(), &v[6..12].try_into().unwrap(), &metric.at(n, h, q.x), q.x)
        })
        .collect()
}

/// Ψ₄ of an exact linear wave on Schwarzschild (l = 2, m = 0, odd parity, Regge–Wheeler gauge), read by the code on
/// spheres at finite radius, against the same wave's value at null infinity.
#[cfg(test)]
pub(crate) mod wave_on_schwarzschild {
    use super::*;
    use crate::cce::complex::C64;
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

    fn c(re: f64, im: f64) -> C64 {
        C64::new(re, im)
    }

    /// Σ a_k R^−k with a₀ = 1 and a_{k+1} = (p(k) a_k − 2M q(k) a_{k−1}) / (2iω(k+1)): an asymptotic series, cut at its
    /// smallest term. Returns the sum and its R derivative.
    fn series(w: f64, m: f64, r: f64, p: impl Fn(f64) -> f64, q: impl Fn(f64) -> f64) -> (C64, C64) {
        let (mut prev, mut a) = (c(0.0, 0.0), c(1.0, 0.0));
        let (mut s, mut ds, mut last) = (a, c(0.0, 0.0), f64::MAX);
        for k in 0..40 {
            let kf = k as f64;
            let next = (a * p(kf) - prev * (2.0 * m * q(kf))) * c(0.0, -1.0) * (1.0 / (2.0 * w * (kf + 1.0)));
            let t = next * r.powi(-(k + 1));
            let size = t.re.hypot(t.im);
            if k > 4 && (size > last || size < 1e-16) {
                break;
            }
            last = size;
            s = s + t;
            ds = ds - t * ((kf + 1.0) / r);
            (prev, a) = (a, next);
        }
        (s, ds)
    }

    /// r ψ₄ (Kinnersley's tetrad) of an outgoing l mode at areal radius `r` over its value at infinity (Teukolsky's
    /// equation, s = −2, time e^{−iωt} at fixed t − r*).
    pub(crate) fn finite_radius(l: f64, w: f64, m: f64, r: f64) -> C64 {
        let lam = (l - 1.0) * (l + 2.0);
        series(w, m, r, |k| k * k - 3.0 * k - lam, |k| (k - 2.0) * (k - 4.0)).0
    }

    /// The code's Ψ₄ (E_ij, B_ij from the grid's metric and curvature, then `psi4_from_eb`) times the areal radius, as
    /// a complex amplitude at fixed retarded time, at isotropic radius `rb`.
    fn code_r_psi4(w: f64, m: f64, rb: f64, flat: bool) -> (C64, f64) {
        let areal = |rb: f64| rb * (1.0 + m / (2.0 * rb)).powi(2);
        let r0 = areal(rb);
        let star = |r: f64| if m == 0.0 { r } else { r + 2.0 * m * (r / (2.0 * m) - 1.0).ln() };
        // the wave's metric at a point: (h_ij, β_i) for the phase angle `ph` = ωt − ωr*(r0)
        let wave = |x: [f64; 3], ph: f64| -> ([f64; 6], [f64; 3]) {
            let rb = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            let r = areal(rb);
            let f = 1.0 - 2.0 * m / r;
            let (g, dg) = series(w, m, r, |k| k * (k + 1.0) - 6.0, |k| k * k - 4.0);
            let arg = w * (star(r) - star(r0)) - ph;
            let e = c(arg.cos(), arg.sin());
            let q = g * e;
            let dq = (dg + g * c(0.0, w / f)) * e;
            // h₁ = R Q / f, ∂_t h₀ = f ∂_R (R Q)
            let h1 = q.re * r / f;
            let h0 = ((q + dq * r) * c(0.0, 1.0) * (f / w)).re;
            let s: [f64; 3] = [-x[1], x[0], 0.0].map(|v| -3.0 * x[2] * v / rb.powi(3));
            let dr = 1.0 - m * m / (4.0 * rb * rb);
            let n = x.map(|v| v / rb * dr);
            let h = std::array::from_fn(|c| {
                let (i, j) = crate::spacetime::z4c::SYM6[c];
                h1 * (n[i] * s[j] + n[j] * s[i])
            });
            (h, s.map(|v| v * h0))
        };
        let dir = [0.6, 0.48, 0.64];
        let x0 = dir.map(|v| v * rb);
        let (n, h, eps) = (17, 0.2, 1e-5);
        let read = |ph: f64, eps: f64| -> [f64; 2] {
            let mut z = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            z.fill_from_adm(|y: [f64; 3]| {
                let x: [f64; 3] = std::array::from_fn(|a| y[a] + x0[a]);
                let rb = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                let psi = 1.0 + m / (2.0 * rb);
                let alpha = (1.0 - m / (2.0 * rb)) / psi;
                let (hij, beta) = wave(x, ph);
                // 6th-order differences (step 0.05) for ∂_iβ_j, a step in the phase for ∂_t h_ij
                let d = 0.05;
                let six = |g: &dyn Fn(f64) -> f64| (45.0 * (g(d) - g(-d)) - 9.0 * (g(2.0 * d) - g(-2.0 * d)) + g(3.0 * d) - g(-3.0 * d)) / (60.0 * d);
                let db: [[f64; 3]; 3] = std::array::from_fn(|i| {
                    std::array::from_fn(|j| {
                        six(&|e| {
                            let mut y = x;
                            y[i] += e;
                            wave(y, ph).1[j]
                        })
                    })
                });
                let ht: [f64; 6] = std::array::from_fn(|c| w * six(&|e| wave(x, ph + e).0[c]));
                // Γ^k_ij of ψ⁴δ: δ^k_i v_j + δ^k_j v_i − δ_ij v_k, v = 2 ∂ln ψ
                let v = x.map(|a| -m * a / (rb.powi(3) * psi));
                let vb: f64 = (0..3).map(|k| v[k] * beta[k]).sum();
                let mut g = [0.0; 6];
                let mut kij = [0.0; 6];
                for (c, &(i, j)) in crate::spacetime::z4c::SYM6.iter().enumerate() {
                    let delta = if i == j { 1.0 } else { 0.0 };
                    g[c] = psi.powi(4) * delta + eps * hij[c];
                    let sym = db[i][j] + db[j][i] - 2.0 * (v[j] * beta[i] + v[i] * beta[j] - delta * vb);
                    kij[c] = eps * (sym - ht[c]) / (2.0 * alpha);
                }
                (g, kij, alpha, [0.0; 3])
            });
            let mid = n / 2;
            let mid = [mid; 3].map(|i| (i, z.coord(i)));
            let (e, b) = z.weyl_at(mid[0].0, mid[1].0, mid[2].0);
            let g = if flat { FLAT } else { z.physical_metric_at(mid[0].0, mid[1].0, mid[2].0) };
            psi4_from_eb(&e, &b, &g, std::array::from_fn(|a| x0[a] + mid[a].1))
        };
        // the wave's part (±ε); the odd m = 0 wave is imaginary; the phases 0 and π/2 give its complex amplitude
        let part = |ph: f64| (read(ph, eps)[1] - read(ph, -eps)[1]) / (2.0 * eps);
        (c(part(0.0), part(std::f64::consts::FRAC_PI_2)) * r0, r0)
    }

    /// On flat space the code's r Ψ₄ is the exact wave. On Schwarzschild it is larger by 1/(1 − 2M/R) alone (the normal
    /// observer's tetrad is not Kinnersley's), within 2·10⁻⁴ (V1). With flat vectors, as older outputs have, it is larger
    /// by a further (1 + M/2r)⁴, which [`Psi4Vectors::correction`] takes off (V5).
    #[test]
    fn psi4_at_finite_radius_against_infinity() {
        let abs = |z: C64| z.re.hypot(z.im);
        for w in [0.2, 0.55] {
            let at = |m: f64, rb: f64, flat: bool| {
                let (z, r) = code_r_psi4(w, m, rb, flat);
                (abs(z), abs(finite_radius(2.0, w, m, r)), r)
            };
            let (z, f, _) = at(0.0, 50.0, false);
            let norm = z / f; // the amplitude at infinity
            for rb in [30.0, 100.0] {
                let (z, f, _) = at(0.0, rb, false);
                assert!((z / f / norm - 1.0).abs() < 1e-4, "flat space, r = {rb}: {}", z / f / norm);
            }
            for rb in [30.0, 50.0, 100.0] {
                let (z, f, r) = at(1.0, rb, false);
                let tetrad = 1.0 / (1.0 - 2.0 / r);
                let (measured, formula) = (z / norm, tetrad * f);
                let old = at(1.0, rb, true).0 / norm;
                let corrected = old * Psi4Vectors::Flat.correction(0.0, rb, 1.0);
                println!(
                    "ω = {w}, r = {rb}: r Ψ₄ over its value at infinity {measured:.5}; formula {formula:.5} = tetrad {tetrad:.5} × near zone {f:.5}; flat vectors {old:.5}, corrected {corrected:.5}"
                );
                assert!((measured / formula - 1.0).abs() < 2e-4, "ω = {w}, r = {rb}: {measured} against {formula}");
                assert!((corrected / measured - 1.0).abs() < 2e-4, "ω = {w}, r = {rb}: {corrected} against {measured}");
            }
        }
    }

    /// V2 and V3: in the flat metric θ̂ and φ̂ are the usual ones; in metrics far from flat they are orthonormal, orthogonal to the
    /// radial vector made orthogonal to φ̂, and right-handed; φ̂ keeps its direction.
    #[test]
    fn angular_vectors_are_orthonormal_in_any_metric() {
        let mut seed = 7u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0
        };
        for k in 0..2000 {
            let x: [f64; 3] = if k == 0 { [0.0, 0.0, 1.0] } else { [rnd(), rnd(), rnd()].map(|v| 50.0 * v) };
            let r = x.iter().map(|v| v * v).sum::<f64>().sqrt();
            let rho = x[0].hypot(x[1]);
            let (c, s) = if rho > 0.0 { (x[0] / rho, x[1] / rho) } else { (1.0, 0.0) };
            let usual = ([x[2] / r * c, x[2] / r * s, -rho / r], [-s, c, 0.0]);
            let (th, ph) = angular_vectors(&FLAT, x);
            for i in 0..3 {
                assert!((th[i] - usual.0[i]).abs() < 1e-14 && (ph[i] - usual.1[i]).abs() < 1e-14, "{th:?} {ph:?}");
            }
            // g = AᵀA + 0.3 δ
            let a: [[f64; 3]; 3] = std::array::from_fn(|_| [rnd(), rnd(), rnd()]);
            let g: [f64; 6] = std::array::from_fn(|c| {
                let (i, j) = crate::spacetime::z4c::SYM6[c];
                (0..3).map(|k| a[k][i] * a[k][j]).sum::<f64>() + if i == j { 0.3 } else { 0.0 }
            });
            let dot = |u: &[f64; 3], v: &[f64; 3]| (0..3).map(|i| (0..3).map(|j| g[sym6(i, j)] * u[i] * v[j]).sum::<f64>()).sum::<f64>();
            let (th, ph) = angular_vectors(&g, x);
            let n = x.map(|v| v / r);
            let along = dot(&n, &ph);
            let n: [f64; 3] = std::array::from_fn(|i| n[i] - along * ph[i]);
            for (v, want) in [(dot(&th, &th), 1.0), (dot(&ph, &ph), 1.0), (dot(&th, &ph), 0.0), (dot(&n, &th), 0.0), (dot(&n, &ph), 0.0)] {
                assert!((v - want).abs() < 1e-13, "{v} against {want} for {g:?}");
            }
            let triple = n[0] * (th[1] * ph[2] - th[2] * ph[1]) + n[1] * (th[2] * ph[0] - th[0] * ph[2]) + n[2] * (th[0] * ph[1] - th[1] * ph[0]);
            assert!(triple > 0.0 && ph[2] == 0.0 && (ph[0] * c + ph[1] * s).abs() < 1e-14);
        }
    }
}
