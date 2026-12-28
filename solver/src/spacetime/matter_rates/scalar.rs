//! The massless scalar field at a point (the equations: `spacetime::matter::ScalarField`).

use super::{inverse_metric_slopes, Point, Slopes, Sources};
use crate::spacetime::real::Real;
use crate::spacetime::z4c::{det, inverse, sym6, SYM6};

/// ρ, S_i, S_ij and S of the field.
pub(crate) fn stress_energy<T: Real>(f: &[T], p: &Point<T>) -> Sources<T> {
    let n = T::c;
    let gi = inverse(&p.gamma);
    let (pi, psi) = (f[1], [f[2], f[3], f[4]]);
    let mut psi2 = n(0.0);
    for i in 0..3 {
        for j in 0..3 {
            psi2 += gi[sym6(i, j)] * psi[i] * psi[j];
        }
    }
    Sources {
        rho: n(0.5) * (pi * pi + psi2),
        s_i: psi.map(|psi| -pi * psi),
        s_ij: std::array::from_fn(|c| {
            let (i, j) = SYM6[c];
            psi[i] * psi[j] - n(0.5) * p.gamma[c] * (psi2 - pi * pi)
        }),
        s: -n(0.5) * psi2 + n(1.5) * pi * pi,
    }
}

/// The rates of the field.
pub(crate) fn rates<T: Real>(f: &[T], df: &[[T; 3]], p: &Point<T>, d: &Slopes<T>, out: &mut [T]) {
    let (phi, pi, psi) = wave_rates(f[1], &[f[2], f[3], f[4]], &df[1], &[df[2], df[3], df[4]], p, d);
    out[0] = phi;
    out[1] = pi;
    out[2..5].copy_from_slice(&psi);
}

/// ∂_t φ, ∂_t Π and ∂_t Ψ_i of a massless real field; `dpsi[j][i]` = ∂_i Ψ_j.
pub(crate) fn wave_rates<T: Real>(pi: T, psi: &[T; 3], dpi: &[T; 3], dpsi: &[[T; 3]; 3], p: &Point<T>, d: &Slopes<T>) -> (T, T, [T; 3]) {
    let (alpha, beta) = (p.alpha, &p.beta);
    let gi = inverse(&p.gamma);
    let sqrtg = det(&p.gamma).sqrt();
    let (dgi, dsq) = inverse_metric_slopes(&gi, sqrtg, &d.dgamma);
    let phidot = alpha * pi + beta[0] * psi[0] + beta[1] * psi[1] + beta[2] * psi[2];
    let psidot = std::array::from_fn(|i| {
        let mut v = d.dalpha[i] * pi + alpha * dpi[i];
        for j in 0..3 {
            v += d.dbeta[i][j] * psi[j] + beta[j] * dpsi[j][i];
        }
        v
    });
    let mut div = T::c(0.0);
    for i in 0..3 {
        for j in 0..3 {
            let g = gi[sym6(i, j)];
            div += (d.dalpha[i] * sqrtg * g + alpha * dsq[i] * g + alpha * sqrtg * dgi[i][sym6(i, j)]) * psi[j] + alpha * sqrtg * g * dpsi[j][i];
        }
    }
    (phidot, beta[0] * dpi[0] + beta[1] * dpi[1] + beta[2] * dpi[2] + div / sqrtg + alpha * p.ktr * pi, psidot)
}
