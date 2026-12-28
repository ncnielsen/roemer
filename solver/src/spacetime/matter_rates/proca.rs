//! The complex Proca field at a point (the equations and conventions: `fields::proca`).

#![allow(clippy::needless_range_loop)] // index loops in the tensors' notation

use super::{inverse_metric_slopes, Point, Slopes, Sources};
use crate::spacetime::real::Real;
use crate::spacetime::z4c::{det, inverse, sym6};

/// Offsets among the matter fields: Φ at `P_PHI + c`, a_i at `P_A + 3c + i`, E^i at `P_E + 3c + i`, b^i at
/// `P_B + 3c + i`, Z at `P_Z + c`, for the real (c = 0) and imaginary (c = 1) parts.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const P_PHI: usize = 0;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const P_A: usize = 2;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const P_E: usize = 8;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const P_B: usize = 14;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const P_Z: usize = 20;
/// Number of matter fields.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const P_FIELDS: usize = 22;

/// ρ, S_i, S_ij and S of the field of mass `mu`.
pub(crate) fn stress_energy<T: Real>(mu: f64, f: &[T], p: &Point<T>) -> Sources<T> {
    let (n, zero) = (T::c, T::c(0.0));
    let g = &p.gamma;
    let gi = inverse(g);
    let sq = det(g).sqrt();
    let mu2 = n(mu * mu);
    let mut e2 = zero;
    let mut b2 = zero;
    let mut a2 = zero;
    let mut p2 = zero;
    let mut s_i = [zero; 3];
    let mut s_ij = [zero; 6];
    for c in 0..2 {
        let phi = f[P_PHI + c];
        let a = [f[P_A + 3 * c], f[P_A + 3 * c + 1], f[P_A + 3 * c + 2]];
        let e = [f[P_E + 3 * c], f[P_E + 3 * c + 1], f[P_E + 3 * c + 2]];
        let b = [f[P_B + 3 * c], f[P_B + 3 * c + 1], f[P_B + 3 * c + 2]];
        let mut el = [zero; 3];
        let mut bl = [zero; 3];
        for i in 0..3 {
            for j in 0..3 {
                el[i] += g[sym6(i, j)] * e[j];
                bl[i] += g[sym6(i, j)] * b[j];
            }
            bl[i] = bl[i] / sq;
        }
        for i in 0..3 {
            e2 += el[i] * e[i];
            b2 += bl[i] * b[i];
            for j in 0..3 {
                a2 += gi[sym6(i, j)] * a[i] * a[j];
            }
        }
        p2 += phi * phi;
        // ε_ijk E^j B^k = [ijk] E^j b^k
        s_i[0] += e[1] * b[2] - e[2] * b[1] + mu2 * phi * a[0];
        s_i[1] += e[2] * b[0] - e[0] * b[2] + mu2 * phi * a[1];
        s_i[2] += e[0] * b[1] - e[1] * b[0] + mu2 * phi * a[2];
        for i in 0..3 {
            for j in i..3 {
                s_ij[sym6(i, j)] += -(el[i] * el[j] + bl[i] * bl[j]) + mu2 * a[i] * a[j];
            }
        }
    }
    // b2 so far sums γ_ij b^i b^j/√γ: one more 1/√γ makes B²
    b2 = b2 / sq;
    let em = n(0.5) * (e2 + b2);
    for i in 0..3 {
        for j in i..3 {
            s_ij[sym6(i, j)] += g[sym6(i, j)] * (em - n(0.5) * mu2 * (a2 - p2));
        }
    }
    Sources { rho: em + n(0.5) * mu2 * (p2 + a2), s_i, s_ij, s: em + mu2 * (n(1.5) * p2 - n(0.5) * a2) }
}

/// The rates of its fields.
pub(crate) fn rates<T: Real>(mu: f64, kappa: f64, f: &[T], df: &[[T; 3]], p: &Point<T>, d: &Slopes<T>, out: &mut [T]) {
    let (n, zero) = (T::c, T::c(0.0));
    let g = &p.gamma;
    let gi = inverse(g);
    let sq = det(g).sqrt();
    let mu2 = n(mu * mu);
    let al = p.alpha;
    let be = &p.beta;
    let (dgi, dsq) = inverse_metric_slopes(&gi, sq, &d.dgamma);
    for c in 0..2 {
        let (io_phi, io_a, io_e, io_b, io_z) = (P_PHI + c, P_A + 3 * c, P_E + 3 * c, P_B + 3 * c, P_Z + c);
        let phi = f[io_phi];
        let z = f[io_z];
        let a = [f[io_a], f[io_a + 1], f[io_a + 2]];
        let e = [f[io_e], f[io_e + 1], f[io_e + 2]];
        let b = [f[io_b], f[io_b + 1], f[io_b + 2]];
        let mut au = [zero; 3];
        let mut el = [zero; 3];
        let mut bl = [zero; 3];
        for i in 0..3 {
            for j in 0..3 {
                au[i] += gi[sym6(i, j)] * a[j];
                el[i] += g[sym6(i, j)] * e[j];
                bl[i] += g[sym6(i, j)] * b[j];
            }
        }
        // Φ: −a^i ∂_i α + α (K Φ − D_i a^i − Z) + β^i ∂_i Φ
        let mut diva = zero;
        let mut adal = zero;
        let mut bdphi = zero;
        for i in 0..3 {
            for j in 0..3 {
                diva += dgi[i][sym6(i, j)] * a[j] + gi[sym6(i, j)] * df[io_a + j][i];
            }
            diva += au[i] * dsq[i] / sq;
            adal += au[i] * d.dalpha[i];
            bdphi += be[i] * df[io_phi][i];
        }
        out[io_phi] = -adal + al * (p.ktr * phi - diva - z) + bdphi;
        // a_i: −α (E_i + ∂_i Φ) − Φ ∂_i α + β^j ∂_j a_i + a_j ∂_i β^j
        for i in 0..3 {
            let mut v = -al * (el[i] + df[io_phi][i]) - phi * d.dalpha[i];
            for j in 0..3 {
                v += be[j] * df[io_a + i][j] + a[j] * d.dbeta[i][j];
            }
            out[io_a + i] = v;
        }
        // E^i: α K E^i + α γ^ij ∂_j Z + α μ² a^i + (1/√γ)[ijk] ∂_j(α γ_kl b^l/√γ) + β^j ∂_j E^i − E^j ∂_j β^i
        let mut q = [[zero; 3]; 3]; // q[j][k] = ∂_j(α γ_kl b^l/√γ)
        for j in 0..3 {
            for k in 0..3 {
                let mut v = d.dalpha[j] * bl[k];
                for l in 0..3 {
                    v += al * d.dgamma[j][sym6(k, l)] * b[l] + al * g[sym6(k, l)] * df[io_b + l][j];
                }
                q[j][k] = v / sq - al * bl[k] * dsq[j] / (sq * sq);
            }
        }
        let curl = [q[1][2] - q[2][1], q[2][0] - q[0][2], q[0][1] - q[1][0]];
        for i in 0..3 {
            let mut v = al * p.ktr * e[i] + al * mu2 * au[i] + curl[i] / sq;
            for j in 0..3 {
                v += al * gi[sym6(i, j)] * df[io_z][j] + be[j] * df[io_e + i][j] - e[j] * d.dbeta[j][i];
            }
            out[io_e + i] = v;
        }
        // b^i: [ijk] ∂_j W_k, W_k = −α γ_kl E^l − (β × b)_k
        let mut dw = [[zero; 3]; 3];
        for j in 0..3 {
            let db = [df[io_b][j], df[io_b + 1][j], df[io_b + 2][j]];
            let dbe = &d.dbeta[j];
            let cr1 = [dbe[1] * b[2] - dbe[2] * b[1], dbe[2] * b[0] - dbe[0] * b[2], dbe[0] * b[1] - dbe[1] * b[0]];
            let cr2 = [be[1] * db[2] - be[2] * db[1], be[2] * db[0] - be[0] * db[2], be[0] * db[1] - be[1] * db[0]];
            for k in 0..3 {
                let mut v = -d.dalpha[j] * el[k];
                for l in 0..3 {
                    v -= al * d.dgamma[j][sym6(k, l)] * e[l] + al * g[sym6(k, l)] * df[io_e + l][j];
                }
                dw[j][k] = v - cr1[k] - cr2[k];
            }
        }
        out[io_b] = dw[1][2] - dw[2][1];
        out[io_b + 1] = dw[2][0] - dw[0][2];
        out[io_b + 2] = dw[0][1] - dw[1][0];
        // Z: α (D_i E^i + μ² Φ − κ Z) + β^i ∂_i Z
        let mut dive = zero;
        let mut bdz = zero;
        for i in 0..3 {
            dive += df[io_e + i][i] + e[i] * dsq[i] / sq;
            bdz += be[i] * df[io_z][i];
        }
        out[io_z] = al * (dive + mu2 * phi - n(kappa) * z) + bdz;
    }
}
