//! A Gaussian random curvature perturbation ζ(x) on the periodic lattice (roadmap 7g), and the 3D FFT.
//!
//! Spectrum (Letter arXiv:2612.13329, Eq. 1; companion Eq. 14): the lognormal 𝒫_ζ(k) = A_ζ/(√(2π) σ)
//! exp[−ln²(k/k⋆)/(2σ²)], with A_ζ = ∫𝒫_ζ d ln k. Conventions (Letter SM Eq. S14, companion Eq. 13):
//! ζ(x) = ∫d³k/(2π)³ ζ_k e^{ik·x}, ⟨ζ_k ζ_k′⟩ = (2π)³ δ³(k + k′) P_ζ(k), P_ζ = 2π²𝒫_ζ/k³. On a box of side L with
//! N³ points this is ζ(x) = L⁻³ Σ_k ζ_k e^{ik·x} over k = 2πn/L with ⟨|ζ_k|²⟩ = L³ P_ζ(k), so that ⟨ζ²⟩ = ∫𝒫_ζ d ln k.
//!
//! The realization: each mode n = (n_x, n_y, n_z) (integers in (−N/2, N/2)) gets ζ_k = √(L³P_ζ(k)) (a + ib)/√2 with
//! a, b independent standard normal numbers drawn from a generator seeded by (seed, n) alone — SplitMix64 (Steele,
//! Lea & Flood 2014) of the seed and the mode's indices, then Box–Muller — for the modes of one half of k-space
//! (n_z > 0, or n_z = 0 and n_y > 0, or n_z = n_y = 0 and n_x > 0); the other half is the complex conjugate
//! (ζ_{−k} = ζ_k*, so ζ(x) is real). ζ_0 = 0 (zero mean), and the modes with a component at the Nyquist index −N/2
//! are zero. Since a mode's value depends only on the seed and n, grids of different N carry the same realization
//! of their common modes (a resolution study sees the same field), and the scan over A_ζ at fixed seed scales one
//! realization by √A_ζ, as the papers do.
//!
//! FFT: `rustfft` (pure Rust, chosen for 0.11: no C library, any N), applied along z, y and x.

use rustfft::num_complex::Complex64;
use std::f64::consts::PI;

/// The lognormal spectrum: A_ζ, σ_ζ and k⋆.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Lognormal {
    pub amplitude: f64,
    pub width: f64,
    pub k_star: f64,
}

impl Lognormal {
    /// 𝒫_ζ(k) (Letter Eq. 1).
    pub fn dimensionless(&self, k: f64) -> f64 {
        let l = (k / self.k_star).ln();
        self.amplitude / ((2.0 * PI).sqrt() * self.width) * (-(l * l) / (2.0 * self.width * self.width)).exp()
    }
    /// P_ζ(k) = 2π²𝒫_ζ(k)/k³.
    pub fn power(&self, k: f64) -> f64 {
        2.0 * PI * PI * self.dimensionless(k) / (k * k * k)
    }
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Two independent standard normal numbers for mode n under `seed` (SplitMix64 + Box–Muller).
pub fn mode_normals(seed: u64, n: [i64; 3]) -> (f64, f64) {
    let mut s = seed ^ 0x5DEE_CE66_D1CE_4E5B;
    for c in n {
        s = splitmix64(&mut s) ^ (c as u64).wrapping_mul(0xD6E8_FEB8_6659_FD93);
    }
    let _ = splitmix64(&mut s);
    // uniform in (0, 1]: 53 random bits
    let u1 = ((splitmix64(&mut s) >> 11) as f64 + 1.0) / (1u64 << 53) as f64;
    let u2 = ((splitmix64(&mut s) >> 11) as f64) / (1u64 << 53) as f64;
    let r = (-2.0 * u1.ln()).sqrt();
    (r * (2.0 * PI * u2).cos(), r * (2.0 * PI * u2).sin())
}

/// Signed mode index of FFT bin i on N points: 0, 1, …, N/2 − 1, −N/2, …, −1.
pub fn signed(i: usize, n: usize) -> i64 {
    if i < n.div_ceil(2) { i as i64 } else { i as i64 - n as i64 }
}

/// Whether mode n is in the half of k-space whose values are drawn (the rest are conjugates).
fn drawn_half(n: [i64; 3]) -> bool {
    n[2] > 0 || (n[2] == 0 && n[1] > 0) || (n[2] == 0 && n[1] == 0 && n[0] > 0)
}

/// ζ_k on the N³ FFT bins of a box of side L (index `(ix·N + iy)·N + iz`, bin order of [`signed`]).
pub fn zeta_modes(spec: &Lognormal, n: usize, length: f64, seed: u64) -> Vec<Complex64> {
    let nyq = if n.is_multiple_of(2) { Some(-(n as i64) / 2) } else { None };
    let vol = length * length * length;
    let mut out = vec![Complex64::new(0.0, 0.0); n * n * n];
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let m = [signed(ix, n), signed(iy, n), signed(iz, n)];
                if m == [0, 0, 0] || m.iter().any(|&c| Some(c) == nyq) {
                    continue;
                }
                let (rep, conj) = if drawn_half(m) { (m, false) } else { ([-m[0], -m[1], -m[2]], true) };
                let k = 2.0 * PI / length * ((rep[0] * rep[0] + rep[1] * rep[1] + rep[2] * rep[2]) as f64).sqrt();
                let (a, b) = mode_normals(seed, rep);
                let amp = (vol * spec.power(k) / 2.0).sqrt();
                let z = Complex64::new(amp * a, amp * b);
                out[(ix * n + iy) * n + iz] = if conj { z.conj() } else { z };
            }
        }
    }
    out
}

/// In-place 3D FFT of N³ values (index `(ix·N + iy)·N + iz`): forward Σ_x f(x) e^{−2πi n·x/N}, or inverse with
/// e^{+2πi…} (unnormalized both ways).
pub fn fft3(data: &mut [Complex64], n: usize, inverse: bool) {
    use rayon::prelude::*;
    assert_eq!(data.len(), n * n * n);
    let mut planner = rustfft::FftPlanner::<f64>::new();
    let fft = if inverse { planner.plan_fft_inverse(n) } else { planner.plan_fft_forward(n) };
    // along z: contiguous lines
    data.par_chunks_mut(n).for_each(|line| fft.process(line));
    // along y and x: gather each line, transform, scatter
    for axis in [1usize, 0] {
        let stride = if axis == 1 { n } else { n * n };
        let lines: Vec<(usize, Vec<Complex64>)> = (0..n * n)
            .into_par_iter()
            .map(|l| {
                let base = if axis == 1 { (l / n) * n * n + l % n } else { l };
                let mut line: Vec<Complex64> = (0..n).map(|k| data[base + k * stride]).collect();
                fft.process(&mut line);
                (base, line)
            })
            .collect();
        for (base, line) in lines {
            for (k, v) in line.into_iter().enumerate() {
                data[base + k * stride] = v;
            }
        }
    }
}

/// ζ(x) and its first and second derivatives at the N³ points x = (i, j, k)·L/N, from the modes (derivatives
/// spectral: ∂_j → ik_j): returns (ζ, ∂_iζ [3 per point], ∂_i∂_jζ [6 per point, xx xy xz yy yz zz]).
#[allow(clippy::type_complexity)]
pub fn zeta_field(modes: &[Complex64], n: usize, length: f64) -> (Vec<f64>, Vec<[f64; 3]>, Vec<[f64; 6]>) {
    let vol = length * length * length;
    let kv = |i: usize| 2.0 * PI / length * signed(i, n) as f64;
    let synth = |f: &dyn Fn([f64; 3]) -> Complex64| -> Vec<f64> {
        let mut d: Vec<Complex64> = (0..n * n * n)
            .map(|p| {
                let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
                modes[p] * f([kv(ix), kv(iy), kv(iz)])
            })
            .collect();
        fft3(&mut d, n, true);
        d.iter().map(|c| c.re / vol).collect()
    };
    let one = Complex64::new(1.0, 0.0);
    let i = Complex64::new(0.0, 1.0);
    let zeta = synth(&|_| one);
    let first: Vec<Vec<f64>> = (0..3).map(|a| synth(&|k: [f64; 3]| i * k[a])).collect();
    let second: Vec<Vec<f64>> = crate::spacetime::z4c::SYM6.iter().map(|&(a, b)| synth(&|k: [f64; 3]| Complex64::new(-k[a] * k[b], 0.0))).collect();
    let npts = n * n * n;
    let d1 = (0..npts).map(|p| [first[0][p], first[1][p], first[2][p]]).collect();
    let d2 = (0..npts).map(|p| std::array::from_fn(|c| second[c][p])).collect();
    (zeta, d1, d2)
}
