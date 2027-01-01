//! Spin-weighted spherical harmonics on a Gauss–Legendre × equiangular grid: transforms, the ð and ð̄ operators,
//! filtering and evaluation at arbitrary points.
//!
//! **Convention.** ₛY_lm(θ, φ) of Goldberg et al. (J. Math. Phys. 8, 2155, 1967), the convention of numerical
//! relativity and of [`crate::analysis::psi4::spin_weighted_ylm`] (₋₂Y₂₀ = ¼√(15/2π) sin²θ), evaluated stably through Wigner's
//! d-functions, ₛY_lm(θ, φ) = (−1)^m √((2l+1)/4π) d^l_{m,−s}(θ) e^{imφ}, with d^l from Jacobi polynomials and their
//! three-term recurrence (DLMF 18.9.2) instead of the alternating Goldberg sum (whose cancellations lose every digit
//! by l ≈ 30). The unit test checks the two against each other.
//!
//! **ð.** For the dyad q^A = (−1, −i/sin θ) of Moxon, Scheel & Teukolsky 2020 (arXiv:2007.01339, eqs. 7 and 12),
//! ð v = −(sin θ)^s (∂_θ + i ∂_φ / sin θ)(sin θ)^{−s} v, and on the harmonics
//! ð ₛY_lm = √((l−s)(l+s+1)) ₛ₊₁Y_lm, ð̄ ₛY_lm = −√((l+s)(l−s+1)) ₛ₋₁Y_lm (Moxon et al. 2021, arXiv:2110.08635,
//! eqs. 6a–b). The unit test checks these against finite differences of the definition.
//!
//! **Grid.** n_θ = l_max + 1 Gauss–Legendre nodes in cos θ and n_φ = 2 l_max + 1 equally spaced φ (as the libsharp
//! grid of the SpECTRE characteristic code): no point at the poles, and the forward transform of a function band-limited
//! to l_max is exact to round-off. Point p = i_θ n_φ + k_φ.

use super::complex::C64;
use std::sync::OnceLock;

/// The index of mode (l, m) in a coefficient vector of length (l_max + 1)²: l² + l + m.
#[inline]
pub fn mode_index(l: usize, m: i64) -> usize {
    ((l * l + l) as i64 + m) as usize
}

/// ln n! for n ≤ 400.
fn ln_factorial(n: usize) -> f64 {
    static T: OnceLock<Vec<f64>> = OnceLock::new();
    let t = T.get_or_init(|| {
        let mut v = vec![0.0; 401];
        for k in 1..=400 {
            v[k] = v[k - 1] + (k as f64).ln();
        }
        v
    });
    t[n]
}

/// Wigner d^l_{m, m'}(θ) for l = max(|m|, |m'|) … l_max (entry l − l_first), through the symmetries
/// d_{m m'} = (−1)^{m−m'} d_{m' m} = (−1)^{m−m'} d_{−m, −m'} = d_{−m', −m} reduced to M ≥ |M'|, where
/// d^l_{M M'} = √((l+M)!(l−M)! / ((l+M')!(l−M')!)) sin^{M−M'}(θ/2) cos^{M+M'}(θ/2) P^{(M−M', M+M')}_{l−M}(cos θ).
pub fn wigner_d_column(l_max: usize, m: i64, mp: i64, theta: f64) -> Vec<f64> {
    let l_first = m.unsigned_abs().max(mp.unsigned_abs()) as usize;
    if l_first > l_max {
        return Vec::new();
    }
    // reduce to (M, M') with M ≥ |M'| and a sign
    let parity = |k: i64| if k.rem_euclid(2) == 0 { 1.0 } else { -1.0 };
    let (big, small, sign) = if m >= mp.abs() {
        (m, mp, 1.0)
    } else if mp >= m.abs() {
        (mp, m, parity(m - mp))
    } else if -m >= mp.abs() {
        (-m, -mp, parity(m - mp))
    } else {
        (-mp, -m, 1.0)
    };
    let (a, b) = ((big - small) as f64, (big + small) as f64);
    let x = theta.cos();
    let (sh, ch) = ((0.5 * theta).sin(), (0.5 * theta).cos());
    let trig = sh.powi((big - small) as i32) * ch.powi((big + small) as i32);
    // √(binomial(2M, M+M')) at l = M
    let big_u = big as usize;
    let mut pref = (0.5 * (ln_factorial(2 * big_u) - ln_factorial((big + small) as usize) - ln_factorial((big - small) as usize))).exp();
    let mut out = Vec::with_capacity(l_max + 1 - l_first);
    let (mut p_prev, mut p) = (0.0, 1.0);
    for l in big_u..=l_max {
        let n = (l - big_u) as f64;
        if l > big_u {
            // P_n from P_{n−1}, P_{n−2} (DLMF 18.9.2)
            let p_new = if l == big_u + 1 {
                (a + 1.0) + (a + b + 2.0) * (x - 1.0) * 0.5
            } else {
                let c = 2.0 * n + a + b;
                ((c - 1.0) * (c * (c - 2.0) * x + a * a - b * b) * p - 2.0 * (n + a - 1.0) * (n + b - 1.0) * c * p_prev) / (2.0 * n * (n + a + b) * (c - 2.0))
            };
            p_prev = p;
            p = p_new;
            let lf = l as f64;
            pref *= ((lf + big as f64) * (lf - big as f64) / ((lf + small as f64) * (lf - small as f64))).sqrt();
        }
        if l >= l_first {
            out.push(sign * pref * trig * p);
        }
    }
    out
}

/// ₛY_lm(θ, 0) for every (l, m) with l ≤ `l_max` ([`mode_index`]; zero for l < |s|). ₛY_lm(θ, φ) is this times e^{imφ}.
pub fn swsh_theta_factors(s: i64, l_max: usize, theta: f64) -> Vec<f64> {
    let mut out = vec![0.0; (l_max + 1) * (l_max + 1)];
    for m in -(l_max as i64)..=(l_max as i64) {
        let sign_m = if m.rem_euclid(2) == 0 { 1.0 } else { -1.0 };
        let col = wigner_d_column(l_max, m, -s, theta);
        let l_first = m.unsigned_abs().max(s.unsigned_abs()) as usize;
        for (k, d) in col.iter().enumerate() {
            let l = l_first + k;
            out[mode_index(l, m)] = sign_m * ((2 * l + 1) as f64 / (4.0 * std::f64::consts::PI)).sqrt() * d;
        }
    }
    out
}

/// ₛY_lm(θ, φ).
pub fn swsh(s: i64, l: usize, m: i64, theta: f64, phi: f64) -> C64 {
    swsh_theta_factors(s, l, theta)[mode_index(l, m)] * C64::cis(m as f64 * phi)
}

/// The collocation grid of one l_max with its transform tables.
pub struct Grid {
    pub l_max: usize,
    pub n_theta: usize,
    pub n_phi: usize,
    pub theta: Vec<f64>,
    pub phi: Vec<f64>,
    /// Quadrature weight of each point (Gauss–Legendre weight × 2π/n_φ): Σ_p w_p f_p = ∮ f dΩ.
    pub weights: Vec<f64>,
    /// e^{−imφ_k}, [k][m + l_max].
    phase: Vec<C64>,
    /// ₛY_lm(θ_i, 0) for s = −3 … 3: [s + 3][i (l_max+1)² + mode].
    tables: [OnceLock<Vec<f64>>; 7],
}

impl Grid {
    pub fn new(l_max: usize) -> Self {
        Self::with_n_phi(l_max, 2 * l_max + 1)
    }

    /// A grid with `n_phi` ≥ 2 l_max + 1 points per ring (an even number keeps φ + π on the grid, so the aliasing of
    /// nonlinear products, m → m ± n_φ, keeps the parity of m).
    pub fn with_n_phi(l_max: usize, n_phi: usize) -> Self {
        Self::with_points(l_max, l_max + 1, n_phi)
    }

    /// A grid of `n_theta` rings to read the modes up to `l_max` of data that hold higher ones too: with the l_max + 1 rings of
    /// [`Self::new`] every order from l_max + 2 on is partly taken for a mode, with more rings only those above
    /// 2 `n_theta` − 1 − l_max. 2 `n_theta` points per ring ([`Self::new`]'s for l_max + 1 rings).
    pub fn with_rings(l_max: usize, n_theta: usize) -> Self {
        Self::with_points(l_max, n_theta, if n_theta == l_max + 1 { 2 * l_max + 1 } else { 2 * n_theta })
    }

    fn with_points(l_max: usize, n_theta: usize, n_phi: usize) -> Self {
        assert!(l_max >= 2, "l_max ≥ 2");
        assert!(n_theta > l_max, "n_theta ≥ l_max + 1");
        assert!(n_phi >= 2 * l_max + 1, "n_phi ≥ 2 l_max + 1");
        let (x, w) = crate::analysis::sphere::gauss_legendre(n_theta);
        // θ ascending from the north pole: cos θ descending
        let theta_rings: Vec<f64> = x.iter().rev().map(|c| c.acos()).collect();
        let w_rings: Vec<f64> = w.iter().rev().copied().collect();
        let dphi = 2.0 * std::f64::consts::PI / n_phi as f64;
        let mut theta = Vec::with_capacity(n_theta * n_phi);
        let mut phi = Vec::with_capacity(n_theta * n_phi);
        let mut weights = Vec::with_capacity(n_theta * n_phi);
        for i in 0..n_theta {
            for k in 0..n_phi {
                theta.push(theta_rings[i]);
                phi.push(k as f64 * dphi);
                weights.push(w_rings[i] * dphi);
            }
        }
        let nm = 2 * l_max + 1;
        let mut phase = vec![C64::ZERO; n_phi * nm];
        for k in 0..n_phi {
            for (j, m) in (-(l_max as i64)..=(l_max as i64)).enumerate() {
                phase[k * nm + j] = C64::cis(-(m as f64) * k as f64 * dphi);
            }
        }
        Self { l_max, n_theta, n_phi, theta, phi, weights, phase, tables: Default::default() }
    }

    /// Number of points.
    pub fn size(&self) -> usize {
        self.n_theta * self.n_phi
    }
    /// Number of modes, (l_max + 1)².
    pub fn n_modes(&self) -> usize {
        (self.l_max + 1) * (self.l_max + 1)
    }

    fn table(&self, s: i64) -> &[f64] {
        assert!(s.abs() <= 3, "spin weight {s}: |s| ≤ 3");
        self.tables[(s + 3) as usize].get_or_init(|| {
            let nm = self.n_modes();
            let mut t = vec![0.0; self.n_theta * nm];
            for i in 0..self.n_theta {
                let f = swsh_theta_factors(s, self.l_max, self.theta[i * self.n_phi]);
                t[i * nm..(i + 1) * nm].copy_from_slice(&f);
            }
            t
        })
    }

    /// The coefficients a_lm = ∮ f conj(ₛY_lm) dΩ of a spin-s function given at the points.
    pub fn forward(&self, s: i64, f: &[C64]) -> Vec<C64> {
        self.forward_from(s, f, 0)
    }

    /// [`Self::forward`] with the modes from `l_from` on alone.
    fn forward_from(&self, s: i64, f: &[C64], l_from: usize) -> Vec<C64> {
        debug_assert_eq!(f.len(), self.size());
        let (l_max, nm, np) = (self.l_max as i64, self.n_modes(), self.n_phi);
        let nmm = 2 * self.l_max + 1;
        let table = self.table(s);
        let mut a = vec![C64::ZERO; nm];
        let mut ring = vec![C64::ZERO; nmm];
        for i in 0..self.n_theta {
            ring.iter_mut().for_each(|v| *v = C64::ZERO);
            for k in 0..np {
                let v = f[i * np + k];
                let ph = &self.phase[k * nmm..(k + 1) * nmm];
                for j in 0..nmm {
                    ring[j] += v * ph[j];
                }
            }
            let w = self.weights[i * np];
            let t = &table[i * nm..(i + 1) * nm];
            for l in (s.unsigned_abs() as usize).max(l_from)..=self.l_max {
                for m in -(l as i64)..=(l as i64) {
                    let idx = mode_index(l, m);
                    a[idx] += ring[(m + l_max) as usize] * (w * t[idx]);
                }
            }
        }
        a
    }

    /// The values at the points of the spin-s function with coefficients `a`.
    pub fn inverse(&self, s: i64, a: &[C64]) -> Vec<C64> {
        self.inverse_from(s, a, 0)
    }

    /// [`Self::inverse`] with the modes from `l_from` on alone.
    fn inverse_from(&self, s: i64, a: &[C64], l_from: usize) -> Vec<C64> {
        let (l_max, nm, np) = (self.l_max as i64, self.n_modes(), self.n_phi);
        let nmm = 2 * self.l_max + 1;
        let table = self.table(s);
        let mut f = vec![C64::ZERO; self.size()];
        let mut ring = vec![C64::ZERO; nmm];
        for i in 0..self.n_theta {
            ring.iter_mut().for_each(|v| *v = C64::ZERO);
            let t = &table[i * nm..(i + 1) * nm];
            for l in (s.unsigned_abs() as usize).max(l_from)..=self.l_max {
                for m in -(l as i64)..=(l as i64) {
                    let idx = mode_index(l, m);
                    ring[(m + l_max) as usize] += a[idx] * t[idx];
                }
            }
            for k in 0..np {
                let ph = &self.phase[k * nmm..(k + 1) * nmm];
                let mut v = C64::ZERO;
                for j in 0..nmm {
                    v += ring[j] * ph[j].conj();
                }
                f[i * np + k] = v;
            }
        }
        f
    }

    /// ð of a spin-s function (nodal in, nodal out, spin s + 1).
    pub fn eth(&self, s: i64, f: &[C64]) -> Vec<C64> {
        let mut a = self.forward(s, f);
        eth_coefficients(s, self.l_max, &mut a);
        self.inverse(s + 1, &a)
    }

    /// ð̄ of a spin-s function (spin s − 1).
    pub fn ethbar(&self, s: i64, f: &[C64]) -> Vec<C64> {
        let mut a = self.forward(s, f);
        ethbar_coefficients(s, self.l_max, &mut a);
        self.inverse(s - 1, &a)
    }

    /// A sequence of ð (+1) and ð̄ (−1) applied right to left in `ops` order of application (first element first) to a
    /// spin-s function, in one forward and one inverse transform.
    pub fn eths(&self, s: i64, ops: &[i8], f: &[C64]) -> Vec<C64> {
        let mut a = self.forward(s, f);
        let mut spin = s;
        for &o in ops {
            if o > 0 {
                eth_coefficients(spin, self.l_max, &mut a);
                spin += 1;
            } else {
                ethbar_coefficients(spin, self.l_max, &mut a);
                spin -= 1;
            }
        }
        self.inverse(spin, &a)
    }

    /// The part of the spin-s field `f` in the modes above `l_filter`. Subtracted from `f` it gives what [`Self::filter`] gives, except
    /// for rounding: the modes that stay do not go through the two transforms, so that repeating it adds no rounding to them.
    pub fn part_above(&self, s: i64, f: &[C64], l_filter: usize) -> Vec<C64> {
        self.inverse_from(s, &self.forward_from(s, f, l_filter + 1), l_filter + 1)
    }

    /// Zero the modes with l > `l_filter` (pseudo-spectral aliasing control, as the SpECTRE angular filter).
    pub fn filter(&self, s: i64, f: &mut [C64], l_filter: usize) {
        if l_filter >= self.l_max {
            return;
        }
        let mut a = self.forward(s, f);
        for l in (l_filter + 1)..=self.l_max {
            for m in -(l as i64)..=(l as i64) {
                a[mode_index(l, m)] = C64::ZERO;
            }
        }
        f.copy_from_slice(&self.inverse(s, &a));
    }

    /// The unit vectors of the points.
    pub fn unit_vectors(&self) -> Vec<[f64; 3]> {
        self.theta.iter().zip(&self.phi).map(|(t, p)| [t.sin() * p.cos(), t.sin() * p.sin(), t.cos()]).collect()
    }
}

/// a_lm → √((l−s)(l+s+1)) a_lm (now the coefficients of a spin s + 1 function).
pub fn eth_coefficients(s: i64, l_max: usize, a: &mut [C64]) {
    for l in 0..=l_max {
        let li = l as i64;
        let f = if li < s.abs() || li < (s + 1).abs() { 0.0 } else { (((li - s) * (li + s + 1)) as f64).sqrt() };
        for m in -li..=li {
            a[mode_index(l, m)] *= f;
        }
    }
}

/// a_lm → −√((l+s)(l−s+1)) a_lm (spin s − 1).
pub fn ethbar_coefficients(s: i64, l_max: usize, a: &mut [C64]) {
    for l in 0..=l_max {
        let li = l as i64;
        let f = if li < s.abs() || li < (s - 1).abs() { 0.0 } else { -(((li + s) * (li - s + 1)) as f64).sqrt() };
        for m in -li..=li {
            a[mode_index(l, m)] *= f;
        }
    }
}

/// Evaluates spin-s expansions at arbitrary points (spectral interpolation): the harmonics at the points are computed
/// once and applied to any number of coefficient vectors.
pub struct Interpolator {
    pub l_max: usize,
    s: i64,
    /// ₛY_lm at each point, [point][mode].
    values: Vec<C64>,
    n_points: usize,
}

impl Interpolator {
    pub fn new(s: i64, l_max: usize, theta: &[f64], phi: &[f64]) -> Self {
        let nm = (l_max + 1) * (l_max + 1);
        let mut values = vec![C64::ZERO; theta.len() * nm];
        for (p, (&t, &ph)) in theta.iter().zip(phi).enumerate() {
            let f = swsh_theta_factors(s, l_max, t);
            for l in 0..=l_max {
                for m in -(l as i64)..=(l as i64) {
                    let idx = mode_index(l, m);
                    values[p * nm + idx] = f[idx] * C64::cis(m as f64 * ph);
                }
            }
        }
        Self { l_max, s, values, n_points: theta.len() }
    }

    pub fn spin(&self) -> i64 {
        self.s
    }

    /// Σ a_lm ₛY_lm at every point.
    pub fn apply(&self, a: &[C64]) -> Vec<C64> {
        let nm = (self.l_max + 1) * (self.l_max + 1);
        (0..self.n_points).map(|p| self.values[p * nm..(p + 1) * nm].iter().zip(a.iter()).map(|(y, c)| *y * *c).sum()).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The stable Wigner-d evaluation equals the Goldberg sum of `psi4::spin_weighted_ylm` (accurate at low l).
    #[test]
    #[allow(clippy::approx_constant)] // 1.5707 is a sample angle near the equator, not pi/2
    fn harmonics_match_the_goldberg_formula() {
        let mut worst: f64 = 0.0;
        for s in -2..=2i64 {
            for l in (s.unsigned_abs() as usize)..=7 {
                for m in -(l as i64)..=(l as i64) {
                    for &(t, p) in &[(0.3, 0.7), (1.2, 2.5), (2.9, 5.1), (1.5707, 0.0)] {
                        let a = swsh(s, l, m, t, p);
                        let b = crate::analysis::psi4::spin_weighted_ylm(s, l as i64, m, t, p);
                        worst = worst.max((a.re - b[0]).abs()).max((a.im - b[1]).abs());
                    }
                }
            }
        }
        assert!(worst < 1e-12, "largest difference {worst:e}");
    }

    /// ð and ð̄ on the harmonics agree with finite differences of their definition (Moxon et al. 2020, eq. 12).
    #[test]
    fn eth_matches_its_definition() {
        let h = 1e-5;
        let eth_fd = |s: i64, f: &dyn Fn(f64, f64) -> C64, t: f64, p: f64, bar: bool| {
            // ð v = −(sin θ)^s (∂_θ ± i ∂_φ / sin θ)(sin θ)^{−s} v  (ð̄: the conjugate operator, (sin θ)^{−s}, −i)
            let ss = if bar { -s } else { s };
            let g = |t: f64, p: f64| f(t, p) * t.sin().powi(-ss as i32);
            let dt = (g(t + h, p) - g(t - h, p)) / (2.0 * h);
            let dp = (g(t, p + h) - g(t, p - h)) / (2.0 * h);
            let i = C64::new(0.0, if bar { -1.0 } else { 1.0 });
            -(dt + i * dp / t.sin()) * t.sin().powi(ss as i32)
        };
        let mut worst: f64 = 0.0;
        for s in -2..=2i64 {
            for l in 3..=5usize {
                for m in [-2i64, 0, 1, 3] {
                    let (t, p) = (1.1, 0.4);
                    let f = |t: f64, p: f64| swsh(s, l, m, t, p);
                    if s < 3 {
                        let e = eth_fd(s, &f, t, p, false);
                        let x = swsh(s + 1, l, m, t, p) * (((l as i64 - s) * (l as i64 + s + 1)) as f64).sqrt();
                        worst = worst.max((e - x).abs());
                    }
                    if s > -3 {
                        let e = eth_fd(s, &f, t, p, true);
                        let x = swsh(s - 1, l, m, t, p) * -(((l as i64 + s) * (l as i64 - s + 1)) as f64).sqrt();
                        worst = worst.max((e - x).abs());
                    }
                }
            }
        }
        assert!(worst < 1e-7, "largest difference {worst:e}");
    }

    /// Forward then inverse transform reproduces a band-limited function to round-off; ð of a product is consistent.
    #[test]
    fn transforms_are_exact_for_band_limited_functions() {
        let g = Grid::new(12);
        for s in -2..=2i64 {
            let mut a = vec![C64::ZERO; g.n_modes()];
            for l in (s.unsigned_abs() as usize)..=12 {
                for m in -(l as i64)..=(l as i64) {
                    a[mode_index(l, m)] = C64::new((l as f64 * 0.37 + m as f64 * 0.11).sin(), (l as f64 * 0.21 - m as f64).cos() / (1.0 + l as f64));
                }
            }
            let f = g.inverse(s, &a);
            let b = g.forward(s, &f);
            let err = a.iter().zip(&b).map(|(x, y)| (*x - *y).abs()).fold(0.0, f64::max);
            assert!(err < 1e-12, "s = {s}: transform error {err:e}");
            // spectral interpolation at the grid points reproduces the values
            let ip = Interpolator::new(s, 12, &g.theta[..20], &g.phi[..20]);
            let v = ip.apply(&a);
            let err = v.iter().zip(&f).map(|(x, y)| (*x - *y).abs()).fold(0.0, f64::max);
            assert!(err < 1e-12, "s = {s}: interpolation error {err:e}");
        }
        // ð̄ð of a spin-0 function = −l(l+1) times it; the quadrature integrates |Y|² to 1
        let f: Vec<C64> = g.theta.iter().zip(&g.phi).map(|(t, p)| swsh(0, 3, 2, *t, *p)).collect();
        let lap = g.eths(0, &[1, -1], &f);
        let err = lap.iter().zip(&f).map(|(x, y)| (*x + *y * 12.0).abs()).fold(0.0, f64::max);
        assert!(err < 1e-12, "ð̄ð Y₃₂ = −12 Y₃₂: error {err:e}");
        let norm: f64 = f.iter().zip(&g.weights).map(|(v, w)| v.norm_sqr() * w).sum();
        assert!((norm - 1.0).abs() < 1e-13, "∮|Y|² = {norm}");
    }

    /// The harmonics stay accurate at high l (orthonormality on the grid).
    /// More rings read the same modes of data that hold nothing higher, and are not misled by orders that l_max + 1 rings
    /// take for a mode; l_max + 1 rings are the grid of `new`.
    #[test]
    fn more_rings_read_the_modes_apart_from_higher_orders() {
        let l_max = 8;
        let read = |g: &Grid| {
            let y = |l, m, i: usize| swsh(0, l, m, g.theta[i], g.phi[i]);
            // orders 16 and 15 alias to 2 and 3 with 9 rings
            g.forward(0, &(0..g.size()).map(|i| y(2, 0, i) + y(16, 0, i) + y(15, 0, i)).collect::<Vec<_>>())
        };
        let (few, enough) = (read(&Grid::with_rings(l_max, l_max + 1)), read(&Grid::with_rings(l_max, 24)));
        let (two, three) = (mode_index(2, 0), mode_index(3, 0));
        assert!((few[two].re - 1.0).abs() > 0.05 && few[three].re.abs() > 0.05, "{:?} {:?}", few[two], few[three]);
        assert!(enough.iter().enumerate().all(|(k, a)| (*a - C64::real((k == two) as u8 as f64)).abs() < 1e-12));
        let (new, same) = (Grid::new(l_max), Grid::with_rings(l_max, l_max + 1));
        assert_eq!((new.theta, new.phi, new.weights), (same.theta, same.phi, same.weights));
    }

    #[test]
    fn high_degree_harmonics_are_orthonormal() {
        let g = Grid::new(40);
        for &(s, l1, m1, l2, m2) in &[(-2i64, 40usize, 3i64, 40usize, 3i64), (1, 37, -5, 37, -5), (2, 33, 0, 35, 0), (0, 40, 40, 40, 40)] {
            let y1: Vec<C64> = g.theta.iter().zip(&g.phi).map(|(t, p)| swsh(s, l1, m1, *t, *p)).collect();
            let y2: Vec<C64> = g.theta.iter().zip(&g.phi).map(|(t, p)| swsh(s, l2, m2, *t, *p)).collect();
            let ip: C64 = y1.iter().zip(&y2).zip(&g.weights).map(|((a, b), w)| *a * b.conj() * *w).sum();
            let expect = if (l1, m1) == (l2, m2) { 1.0 } else { 0.0 };
            assert!((ip - C64::real(expect)).abs() < 1e-12, "⟨{s}Y{l1}{m1}, {s}Y{l2}{m2}⟩ = {ip:?}");
        }
    }
}
