//! Maxwell's equations at a point of a curved slice, with and without divergence cleaning, and the field's stress-energy
//! (the equations: `fields::maxwell`).

use crate::spacetime::real::Real;
use crate::spacetime::z4c::{det as det6, inverse, sym6};
use std::f64::consts::PI;

/// Lower an index with γ (6 components).
pub(crate) fn lower<T: Real>(gamma: &[T; 6], v: &[T; 3]) -> [T; 3] {
    let mut out = [T::c(0.0); 3];
    for i in 0..3 {
        out[i] = (0..3).map(|j| gamma[sym6(i, j)] * v[j]).sum();
    }
    out
}

/// Spatial derivatives needed by [`maxwell_rhs`]: `dgamma[k]` = ∂_k γ_ij,
/// `dalpha[k]` = ∂_k α, `dbeta[j][i]` = ∂_j β^i, `de[j][i]` = ∂_j E^i,
/// `db[j][i]` = ∂_j B^i.
#[derive(Debug, Clone, Copy, Default)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub struct MaxwellDerivs<T = f64> {
    pub dgamma: [[T; 6]; 3],
    pub dalpha: [T; 3],
    pub dbeta: [[T; 3]; 3],
    pub de: [[T; 3]; 3],
    pub db: [[T; 3]; 3],
}

/// ε^{ijk} ∂_j(α V_k) with V_k = γ_kl V^l, given V^l and its derivatives.
fn curl_alpha<T: Real>(gamma: &[T; 6], alpha: T, v: &[T; 3], dv: &[[T; 3]; 3], d: &MaxwellDerivs<T>) -> [T; 3] {
    let sqrt_g = det6(gamma).sqrt();
    let vl = lower(gamma, v);
    // ∂_j(α V_k) = ∂_jα V_k + α (∂_j γ_kl V^l + γ_kl ∂_j V^l)
    let dav = |j: usize, k: usize| -> T {
        let dvk: T = (0..3).map(|l| d.dgamma[j][sym6(k, l)] * v[l] + gamma[sym6(k, l)] * dv[j][l]).sum();
        d.dalpha[j] * vl[k] + alpha * dvk
    };
    [
        (dav(1, 2) - dav(2, 1)) / sqrt_g,
        (dav(2, 0) - dav(0, 2)) / sqrt_g,
        (dav(0, 1) - dav(1, 0)) / sqrt_g,
    ]
}

/// Right-hand side (∂_t E^i, ∂_t B^i) at one point. `ktr` = K (trace of the
/// extrinsic curvature), `current` = J^i.
#[allow(clippy::too_many_arguments)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn maxwell_rhs<T: Real>(
    e: &[T; 3],
    b: &[T; 3],
    gamma: &[T; 6],
    ktr: T,
    alpha: T,
    beta: &[T; 3],
    current: &[T; 3],
    d: &MaxwellDerivs<T>,
) -> ([T; 3], [T; 3]) {
    let ce = curl_alpha(gamma, alpha, e, &d.de, d);
    let cb = curl_alpha(gamma, alpha, b, &d.db, d);
    let mut edot = [T::c(0.0); 3];
    let mut bdot = [T::c(0.0); 3];
    for i in 0..3 {
        let lie_e: T = (0..3).map(|j| beta[j] * d.de[j][i] - e[j] * d.dbeta[j][i]).sum();
        let lie_b: T = (0..3).map(|j| beta[j] * d.db[j][i] - b[j] * d.dbeta[j][i]).sum();
        edot[i] = cb[i] - T::c(4.0 * PI) * alpha * current[i] + alpha * ktr * e[i] + lie_e;
        bdot[i] = -ce[i] + alpha * ktr * b[i] + lie_b;
    }
    (edot, bdot)
}

/// Divergence cleaning (option, off unless the matter [`MaxwellCleaning`] is chosen):
/// the extended Maxwell system of Komissarov (2007, MNRAS 382, 995), in the 3+1 form of
/// Palenzuela, Lehner & Yoshida (2010, Phys. Rev. D 81, 084007, arXiv:0911.3889, eqs. 23–30), the
/// curved-spacetime version of the hyperbolic/parabolic cleaning of Dedner et al. (2002, J. Comput.
/// Phys. 175, 645). Two scalars Ψ (for D_iE^i) and φ (for D_iB^i), with
/// ∇_a(F^{ab} + g^{ab}Ψ) = −4πI^b − κ n^bΨ and ∇_a(*F^{ab} + g^{ab}φ) = −κ n^bφ, give, with no charges,
/// ```text
///   ∂_t E^i = [Maxwell, above] − α γ^{ij} ∂_jΨ
///   ∂_t B^i = [Maxwell, above] − α γ^{ij} ∂_jφ
///   ∂_t Ψ   = β^j ∂_jΨ − α D_iE^i − ακ Ψ
///   ∂_t φ   = β^j ∂_jφ − α D_iB^i − ακ φ
/// ```
/// with D_iV^i = ∂_iV^i + Γ^j_{ji}V^i, Γ^j_{ji} = ½ γ^{jk} ∂_iγ_jk. In flat space Ψ obeys the telegraph
/// equation ∂_t²Ψ + κ∂_tΨ = ∇²Ψ (and so does D_iE^i): a violation of wavenumber k > κ/2 travels at the
/// speed of light and its amplitude falls as e^{−κt/2}; Ψ and φ do not enter the stress–energy.
///
/// Returns the terms added to (∂_t E^i, ∂_t B^i) and the right-hand sides (∂_tΨ, ∂_tφ). `dpsi[k]` = ∂_kΨ,
/// `dphi[k]` = ∂_kφ. Every sum starts at 0.0 and runs in index order (the GPU code does the same).
#[allow(clippy::too_many_arguments)]
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn cleaning_terms<T: Real>(
    e: &[T; 3],
    b: &[T; 3],
    psi: T,
    phi: T,
    gamma: &[T; 6],
    alpha: T,
    beta: &[T; 3],
    kappa: T,
    d: &MaxwellDerivs<T>,
    dpsi: &[T; 3],
    dphi: &[T; 3],
) -> ([T; 3], [T; 3], T, T) {
    let gi = inverse(gamma);
    let mut contr = [T::c(0.0); 3];
    for (i, c) in contr.iter_mut().enumerate() {
        let mut s = T::c(0.0);
        for j in 0..3 {
            for k in 0..3 {
                s += gi[sym6(j, k)] * d.dgamma[i][sym6(j, k)];
            }
        }
        *c = T::c(0.5) * s;
    }
    let (mut dive, mut divb) = (T::c(0.0), T::c(0.0));
    for i in 0..3 {
        dive += d.de[i][i] + contr[i] * e[i];
        divb += d.db[i][i] + contr[i] * b[i];
    }
    let (mut ge, mut gb) = ([T::c(0.0); 3], [T::c(0.0); 3]);
    for i in 0..3 {
        let (mut s, mut t) = (T::c(0.0), T::c(0.0));
        for j in 0..3 {
            s += gi[sym6(i, j)] * dpsi[j];
            t += gi[sym6(i, j)] * dphi[j];
        }
        ge[i] = -(alpha * s);
        gb[i] = -(alpha * t);
    }
    let (mut ap, mut af) = (T::c(0.0), T::c(0.0));
    for j in 0..3 {
        ap += beta[j] * dpsi[j];
        af += beta[j] * dphi[j];
    }
    let psidot = ap - alpha * dive - alpha * kappa * psi;
    let phidot = af - alpha * divb - alpha * kappa * phi;
    (ge, gb, psidot, phidot)
}

/// 3+1 stress–energy of the field on a slice with metric γ (lower spatial
/// indices; same conventions as `AdmMatter` (legacy feature)):
/// ρ = (E² + B²)/8π, S_i = ε_ijk E^j B^k/4π (ε_ijk = √γ `[ijk]`),
/// S_ij = [−E_iE_j − B_iB_j + ½ γ_ij (E² + B²)]/4π, S = γ^ij S_ij = ρ.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn em_matter<T: Real>(e: &[T; 3], b: &[T; 3], gamma: &[T; 6]) -> (T, [T; 3], [T; 6], T) {
    let el = lower(gamma, e);
    let bl = lower(gamma, b);
    let e2: T = (0..3).map(|i| e[i] * el[i]).sum();
    let b2: T = (0..3).map(|i| b[i] * bl[i]).sum();
    let rho = (e2 + b2) / T::c(8.0 * PI);
    let sq = det6(gamma).sqrt();
    let s_i = [
        sq * (e[1] * b[2] - e[2] * b[1]) / T::c(4.0 * PI),
        sq * (e[2] * b[0] - e[0] * b[2]) / T::c(4.0 * PI),
        sq * (e[0] * b[1] - e[1] * b[0]) / T::c(4.0 * PI),
    ];
    let mut s_ij = [T::c(0.0); 6];
    for (c, &(i, j)) in crate::spacetime::z4c::SYM6.iter().enumerate() {
        s_ij[c] = (-el[i] * el[j] - bl[i] * bl[j] + T::c(0.5) * gamma[c] * (e2 + b2)) / T::c(4.0 * PI);
    }
    let gi = inverse(gamma);
    let s: T = (0..3).map(|i| (0..3).map(|j| gi[sym6(i, j)] * s_ij[sym6(i, j)]).sum::<T>()).sum();
    (rho, s_i, s_ij, s)
}
