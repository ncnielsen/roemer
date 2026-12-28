//! The complex scalar field at a point, and its potentials (the equations and conventions: `fields::complex_scalar`).

use super::scalar::wave_rates;
use super::{Point, Slopes, Sources};
use crate::spacetime::real::Real;
use crate::spacetime::z4c::{inverse, sym6, SYM6};

/// The self-interaction potential V(|φ|²), μ = 1 (the conventions: [`crate::fields::complex_scalar`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Potential {
    /// V = |φ|².
    Mini,
    /// V = |φ|² + ½ λ |φ|⁴.
    SelfInteracting { lambda: f64 },
    /// V = |φ|² (1 − 2|φ|²/σ₀²)².
    Solitonic { sigma0: f64 },
}

impl Potential {
    /// V and V′ = dV/d|φ|² at a2 = |φ|². The operations are those of the CUDA (`cs_potential`).
    #[inline]
    pub fn eval(&self, a2: f64) -> (f64, f64) {
        self.at(a2)
    }

    fn at<T: Real>(&self, a2: T) -> (T, T) {
        let n = T::c;
        match *self {
            Potential::Mini => (a2, n(1.0)),
            Potential::SelfInteracting { lambda } => (a2 + n(0.5 * lambda) * a2 * a2, n(1.0) + n(lambda) * a2),
            Potential::Solitonic { sigma0 } => {
                let s2 = n(sigma0 * sigma0);
                let f = n(1.0) - n(2.0) * a2 / s2;
                (a2 * f * f, f * f - n(4.0) * a2 * f / s2)
            }
        }
    }

    /// Short name, as in run files.
    pub fn name(&self) -> &'static str {
        match self {
            Potential::Mini => "mini",
            Potential::SelfInteracting { .. } => "self_interacting",
            Potential::Solitonic { .. } => "solitonic",
        }
    }
}

/// Number of matter fields.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const CS_FIELDS: usize = 10;

/// ρ, S_i, S_ij and S of the field with this potential.
pub(crate) fn stress_energy<T: Real>(potential: &Potential, f: &[T], p: &Point<T>) -> Sources<T> {
    let n = T::c;
    let gi = inverse(&p.gamma);
    let (v, _) = potential.at(f[0] * f[0] + f[1] * f[1]);
    let p2 = f[2] * f[2] + f[3] * f[3];
    let mut q2 = n(0.0);
    for c in 0..2 {
        let psi = [f[4 + 3 * c], f[5 + 3 * c], f[6 + 3 * c]];
        for i in 0..3 {
            for j in 0..3 {
                q2 += gi[sym6(i, j)] * psi[i] * psi[j];
            }
        }
    }
    Sources {
        rho: n(0.5) * (p2 + q2) + n(0.5) * v,
        s_i: std::array::from_fn(|i| -f[2] * f[4 + i] - f[3] * f[7 + i]),
        s_ij: std::array::from_fn(|c| {
            let (i, j) = SYM6[c];
            f[4 + i] * f[4 + j] + f[7 + i] * f[7 + j] - n(0.5) * p.gamma[c] * (q2 - p2 + v)
        }),
        s: -n(0.5) * q2 + n(1.5) * p2 - n(1.5) * v,
    }
}

/// The rates of its fields: each part as the real field ([`wave_rates`]), and the potential's term.
pub(crate) fn rates<T: Real>(potential: &Potential, f: &[T], df: &[[T; 3]], p: &Point<T>, d: &Slopes<T>, out: &mut [T]) {
    let (_, dv) = potential.at(f[0] * f[0] + f[1] * f[1]);
    for c in 0..2 {
        let o = 4 + 3 * c;
        let (phi, pi, psi) = wave_rates(f[2 + c], &[f[o], f[o + 1], f[o + 2]], &df[2 + c], &[df[o], df[o + 1], df[o + 2]], p, d);
        out[c] = phi;
        out[2 + c] = pi - p.alpha * dv * f[c];
        out[o..o + 3].copy_from_slice(&psi);
    }
}
