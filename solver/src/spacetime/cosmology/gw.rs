//! The gravitational-wave spectrum of a cosmological run (roadmap 7g).
//!
//! As the Letter (arXiv:2612.13329, Eqs. 3–4; SM Eqs. S21–S30) defines it: the proper volume V = ∫√γ d³x gives the
//! scale factor a_V = (V/L³)^{1/3} and the average ⟨X⟩_V = V⁻¹∫X√γ d³x; with zero shift (the only gauge here; the
//! papers' periodic box removes the shift's divergence anyway) the expansion rates are 𝓗_V = (1/a_V) da_V/dτ =
//! −⟨αK⟩_V/3 (S22) and H_V = 𝓗_V/⟨α⟩_V = −⟨αK⟩_V/(3⟨α⟩_V) (S23, the rate in t_V, dt_V = ⟨α⟩_V dτ). The metric
//! perturbation q_ij = γ_ij/a_V² − δ_ij has ∂_τ q_ij = [−2αK_ij − 2𝓗_V γ_ij]/a_V² (S24 with β = 0), and the input
//! of the projection is D_ij = ∂_τ q_ij/⟨α⟩_V (S25). The box Fourier transform D̂_ij(k) = ∫D_ij e^{−ik·x} d³x (S26)
//! is the FFT times Δx³; the transverse-traceless part is D̂^TT_ij = Λ_ij,lm D̂_lm with Λ_ij,lm = P_il P_jm −
//! ½P_ij P_lm, P_ij = δ_ij − k_L,i k_L,j/k_L², the fourth-order centred-derivative symbol k_L,i = [8 sin(k_iΔx) −
//! sin(2k_iΔx)]/(6Δx) (S27–S28), traces and contractions with δ_ij. Then (S30)
//! ```text
//!   Ω_GW(k) = k³/(24π² L³ H_V²) ∫dΩ_k/(4π) Σ_ij |D̂^TT_ij(k)|².
//! ```
//! The shell average: bin m ≥ 1 holds the modes k = 2πn/L with round(|n|) = m, at k_m = 2πm/L (so the first bin is
//! k_min = 2π/L, as the Letter's SM Sec. IV says), up to m = N/2; ∫dΩ/(4π) is the mean over the bin's modes. The
//! Ã_ij variant (companion arXiv:2612.13345, Eqs. 41–42) projects D^Ã_ij = −2Ã_ij instead, with the same
//! normalization by H_V. The second-order reference ([`super::second_order`]) projects h′_ij/a_ref with H_ref.

#![allow(clippy::needless_range_loop)] // index loops over points and tensor components

use super::{CosmoEvolver, COSMO_FIELDS};
use crate::spacetime::z4c::{Z_ALPHA, Z_AT, Z_CHI, Z_GT, Z_KHAT, Z_THETA};
use rustfft::num_complex::Complex64;
use std::f64::consts::PI;

/// The proper-volume measures of a slice (SM Eqs. S21–S23).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VolumeMeasures {
    /// a_V = (V/L³)^{1/3}.
    pub a_v: f64,
    /// ⟨α⟩_V.
    pub alpha_v: f64,
    /// 𝓗_V = (1/a_V) da_V/dτ = −⟨αK⟩_V/3.
    pub conformal_hubble_v: f64,
    /// H_V = 𝓗_V/⟨α⟩_V.
    pub hubble_v: f64,
    /// ⟨ρ⟩_V, the fluid's rest-frame energy density averaged.
    pub rho_v: f64,
}

/// The proper-volume measures of the evolver's slice.
pub fn volume_measures(ev: &CosmoEvolver) -> VolumeMeasures {
    let d = ev.grid.raw();
    let h = ev.grid.h();
    let npts = ev.layout().points();
    let prims = ev.primitives();
    let (mut v, mut sa, mut sak, mut sr) = (0.0, 0.0, 0.0, 0.0);
    for p in 0..npts {
        let b = p * COSMO_FIELDS;
        let mut gt = [0.0; 6];
        gt.copy_from_slice(&d[b + Z_GT..b + Z_GT + 6]);
        let (_, _, sqrtg) = super::fluid::metric(d[b + Z_CHI], &gt);
        let alpha = d[b + Z_ALPHA];
        let ktr = d[b + Z_KHAT] + 2.0 * d[b + Z_THETA];
        v += sqrtg;
        sa += alpha * sqrtg;
        sak += alpha * ktr * sqrtg;
        sr += prims[p][0] * sqrtg;
    }
    let length = h * ev.grid.dims()[0] as f64;
    let a_v = (v * h * h * h / (length * length * length)).cbrt();
    let alpha_v = sa / v;
    let conformal_hubble_v = -(sak / v) / 3.0;
    VolumeMeasures { a_v, alpha_v, conformal_hubble_v, hubble_v: conformal_hubble_v / alpha_v, rho_v: sr / v }
}

/// D_ij = ∂_τ q_ij/⟨α⟩_V at every point (SM Eqs. S24–S25), with the measures used.
pub fn d_metric(ev: &CosmoEvolver) -> (Vec<[f64; 6]>, VolumeMeasures) {
    let m = volume_measures(ev);
    let d = ev.grid.raw();
    let out = (0..ev.layout().points())
        .map(|p| {
            let b = p * COSMO_FIELDS;
            let chi = d[b + Z_CHI];
            let ktr = d[b + Z_KHAT] + 2.0 * d[b + Z_THETA];
            let alpha = d[b + Z_ALPHA];
            std::array::from_fn(|c| {
                let g = d[b + Z_GT + c] / chi;
                let k = d[b + Z_AT + c] / chi + g * ktr / 3.0;
                (-2.0 * alpha * k - 2.0 * m.conformal_hubble_v * g) / (m.a_v * m.a_v) / m.alpha_v
            })
        })
        .collect();
    (out, m)
}

/// D^Ã_ij = −2Ã_ij at every point (companion Eq. 42).
pub fn d_conformal_at(ev: &CosmoEvolver) -> Vec<[f64; 6]> {
    let d = ev.grid.raw();
    (0..ev.layout().points()).map(|p| std::array::from_fn(|c| -2.0 * d[p * COSMO_FIELDS + Z_AT + c])).collect()
}

/// The fourth-order centred-derivative symbol k_L = [8 sin(kΔx) − sin(2kΔx)]/(6Δx) (SM Eq. S28).
pub fn lattice_momentum(k: f64, h: f64) -> f64 {
    (8.0 * (k * h).sin() - (2.0 * k * h).sin()) / (6.0 * h)
}

/// Σ_ij |Λ_ij,lm D̂_lm|² for the lattice momentum `kl` (S27): the TT projection with P_ij = δ_ij − k̂_i k̂_j.
pub fn tt_power(dhat: &[Complex64; 6], kl: [f64; 3]) -> f64 {
    let k2 = kl[0] * kl[0] + kl[1] * kl[1] + kl[2] * kl[2];
    if k2 == 0.0 {
        return 0.0;
    }
    let p = |i: usize, j: usize| (if i == j { 1.0 } else { 0.0 }) - kl[i] * kl[j] / k2;
    let dm = |i: usize, j: usize| dhat[crate::spacetime::z4c::sym6(i, j)];
    // P D P and tr(P D)
    let mut pdp = [[Complex64::new(0.0, 0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = Complex64::new(0.0, 0.0);
            for l in 0..3 {
                for m in 0..3 {
                    s += p(i, l) * dm(l, m) * p(m, j);
                }
            }
            pdp[i][j] = s;
        }
    }
    let mut tr = Complex64::new(0.0, 0.0);
    for l in 0..3 {
        for m in 0..3 {
            tr += p(l, m) * dm(l, m);
        }
    }
    let mut sum = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            sum += (pdp[i][j] - 0.5 * p(i, j) * tr).norm_sqr();
        }
    }
    sum
}

/// One bin of a spectrum: k, Ω_GW(k), and the number of modes averaged.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpectrumBin {
    pub k: f64,
    pub omega: f64,
    pub modes: usize,
}

/// Ω_GW(k) (SM Eq. S30) of the symmetric tensor field `d` (6 components per point) on the periodic N³ box of side
/// `length`, normalized by the Hubble rate `hubble`: bins m = 1 … N/2.
pub fn spectrum(d: &[[f64; 6]], n: usize, length: f64, hubble: f64) -> Vec<SpectrumBin> {
    let npts = n * n * n;
    assert_eq!(d.len(), npts);
    let h = length / n as f64;
    let dv = h * h * h;
    let comps: Vec<Vec<Complex64>> = (0..6)
        .map(|c| {
            let mut a: Vec<Complex64> = d.iter().map(|v| Complex64::new(v[c] * dv, 0.0)).collect();
            super::random_field::fft3(&mut a, n, false);
            a
        })
        .collect();
    let nb = n / 2;
    let mut sum = vec![0.0; nb + 1];
    let mut count = vec![0usize; nb + 1];
    for p in 0..npts {
        let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
        let m = [ix, iy, iz].map(|i| super::random_field::signed(i, n));
        let r = ((m[0] * m[0] + m[1] * m[1] + m[2] * m[2]) as f64).sqrt();
        let bin = r.round() as usize;
        if bin == 0 || bin > nb {
            continue;
        }
        let kl = m.map(|c| lattice_momentum(2.0 * PI / length * c as f64, h));
        let dhat: [Complex64; 6] = std::array::from_fn(|c| comps[c][p]);
        sum[bin] += tt_power(&dhat, kl);
        count[bin] += 1;
    }
    (1..=nb)
        .map(|b| {
            let k = 2.0 * PI / length * b as f64;
            let mean = if count[b] > 0 { sum[b] / count[b] as f64 } else { 0.0 };
            SpectrumBin { k, omega: k * k * k / (24.0 * PI * PI * length.powi(3) * hubble * hubble) * mean, modes: count[b] }
        })
        .collect()
}

/// The phase-averaged variant of [`spectrum`]: Ω_GW(k) from ½(|D̂^TT|² + k_L²|Q̂^TT|²) instead of |D̂^TT|², with Q_ij
/// the strain whose time derivative D_ij is (Q = q_ij/⟨α⟩_V in full GR, h_ij/a_ref at second order). For a free wave
/// Q ∝ cos(kτ), D ∝ −k sin(kτ) the instantaneous |D̂|² oscillates between 0 and twice its mean; this sum is the mean
/// at every instant, so two runs whose waves differ only in phase give the same value. A diagnostic: the papers'
/// spectra (SM Eq. S30) are the instantaneous |D̂^TT|² of `spectrum`.
pub fn spectrum_phase_averaged(d: &[[f64; 6]], q: &[[f64; 6]], n: usize, length: f64, hubble: f64) -> Vec<SpectrumBin> {
    let npts = n * n * n;
    assert!(d.len() == npts && q.len() == npts);
    let h = length / n as f64;
    let dv = h * h * h;
    let fft = |f: &[[f64; 6]]| -> Vec<Vec<Complex64>> {
        (0..6)
            .map(|c| {
                let mut a: Vec<Complex64> = f.iter().map(|v| Complex64::new(v[c] * dv, 0.0)).collect();
                super::random_field::fft3(&mut a, n, false);
                a
            })
            .collect()
    };
    let (cd, cq) = (fft(d), fft(q));
    let nb = n / 2;
    let mut sum = vec![0.0; nb + 1];
    let mut count = vec![0usize; nb + 1];
    for p in 0..npts {
        let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
        let m = [ix, iy, iz].map(|i| super::random_field::signed(i, n));
        let bin = ((m[0] * m[0] + m[1] * m[1] + m[2] * m[2]) as f64).sqrt().round() as usize;
        if bin == 0 || bin > nb {
            continue;
        }
        let kl = m.map(|c| lattice_momentum(2.0 * PI / length * c as f64, h));
        let kl2 = kl[0] * kl[0] + kl[1] * kl[1] + kl[2] * kl[2];
        let dh: [Complex64; 6] = std::array::from_fn(|c| cd[c][p]);
        let qh: [Complex64; 6] = std::array::from_fn(|c| cq[c][p]);
        sum[bin] += 0.5 * (tt_power(&dh, kl) + kl2 * tt_power(&qh, kl));
        count[bin] += 1;
    }
    (1..=nb)
        .map(|b| {
            let k = 2.0 * PI / length * b as f64;
            let mean = if count[b] > 0 { sum[b] / count[b] as f64 } else { 0.0 };
            SpectrumBin { k, omega: k * k * k / (24.0 * PI * PI * length.powi(3) * hubble * hubble) * mean, modes: count[b] }
        })
        .collect()
}

/// The strain of a full-GR slice for [`spectrum_phase_averaged`]: Q_ij = (γ_ij/a_V² − δ_ij)/⟨α⟩_V.
pub fn strain_metric(ev: &CosmoEvolver, m: &VolumeMeasures) -> Vec<[f64; 6]> {
    let d = ev.grid.raw();
    (0..ev.layout().points())
        .map(|p| {
            let b = p * COSMO_FIELDS;
            std::array::from_fn(|c| {
                let delta = if [0, 3, 5].contains(&c) { 1.0 } else { 0.0 };
                (d[b + Z_GT + c] / d[b + Z_CHI] / (m.a_v * m.a_v) - delta) / m.alpha_v
            })
        })
        .collect()
}

/// Ω_GW(k) of a full-GR slice: the metric estimator (S30) and the Ã_ij variant (companion Eq. 42), with the
/// measures.
pub fn gr_spectra(ev: &CosmoEvolver) -> (Vec<SpectrumBin>, Vec<SpectrumBin>, VolumeMeasures) {
    let n = ev.grid.dims()[0];
    let length = ev.grid.h() * n as f64;
    let (dm, m) = d_metric(ev);
    let s_met = spectrum(&dm, n, length, m.hubble_v);
    let s_at = spectrum(&d_conformal_at(ev), n, length, m.hubble_v);
    (s_met, s_at, m)
}

/// The energy in a spectrum, ∫Ω d ln k between the bins kmin and kmax (trapezoid in ln k), as the Letter's Eq. 7.
pub fn integrated(s: &[SpectrumBin], kmax: f64) -> f64 {
    let mut e = 0.0;
    for w in s.windows(2) {
        if w[1].k <= kmax + 1e-12 {
            e += 0.5 * (w[0].omega + w[1].omega) * (w[1].k / w[0].k).ln();
        }
    }
    e
}
