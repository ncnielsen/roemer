//! Maxwell's equations on a curved spatial slice (research plan, M6a).
//!
//! With E^i and B^i measured by the normal observer (E^i = F^{iμ} n_μ,
//! B^i = ½ ε^{ijk} F_jk, ε^{ijk} = `[ijk]`/√γ), the 3+1 Maxwell equations
//! (Baumgarte & Shapiro 2003) are
//! ```text
//!   ∂_t E^i = ε^{ijk} ∂_j(α B_k) − 4πα J^i + α K E^i + β^j ∂_j E^i − E^j ∂_j β^i
//!   ∂_t B^i = −ε^{ijk} ∂_j(α E_k)           + α K B^i + β^j ∂_j B^i − B^j ∂_j β^i
//! ```
//! (ε^{ijk} D_j V_k = ε^{ijk} ∂_j V_k because the Christoffel symbols cancel
//! by antisymmetry; the α K terms come from ∂_t √γ = −α K √γ acting on the
//! densitised fields √γ E^i, √γ B^i). Constraints: D_i E^i = 4πρ_e,
//! D_i B^i = 0.
//!
//! The field acts on gravity through its 3+1 stress–energy, [`em_matter`].

use crate::spacetime::z4c::{inverse, sym6};
use std::f64::consts::PI;

fn det6(s: &[f64; 6]) -> f64 {
    crate::spacetime::z4c::det(s)
}

/// Lower an index with γ (6 components).
fn lower(gamma: &[f64; 6], v: &[f64; 3]) -> [f64; 3] {
    let mut out = [0.0; 3];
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
pub struct MaxwellDerivs {
    pub dgamma: [[f64; 6]; 3],
    pub dalpha: [f64; 3],
    pub dbeta: [[f64; 3]; 3],
    pub de: [[f64; 3]; 3],
    pub db: [[f64; 3]; 3],
}

/// ε^{ijk} ∂_j(α V_k) with V_k = γ_kl V^l, given V^l and its derivatives.
fn curl_alpha(gamma: &[f64; 6], alpha: f64, v: &[f64; 3], dv: &[[f64; 3]; 3], d: &MaxwellDerivs) -> [f64; 3] {
    let sqrt_g = det6(gamma).sqrt();
    let vl = lower(gamma, v);
    // ∂_j(α V_k) = ∂_jα V_k + α (∂_j γ_kl V^l + γ_kl ∂_j V^l)
    let dav = |j: usize, k: usize| -> f64 {
        let dvk: f64 = (0..3).map(|l| d.dgamma[j][sym6(k, l)] * v[l] + gamma[sym6(k, l)] * dv[j][l]).sum();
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
pub fn maxwell_rhs(
    e: &[f64; 3],
    b: &[f64; 3],
    gamma: &[f64; 6],
    ktr: f64,
    alpha: f64,
    beta: &[f64; 3],
    current: &[f64; 3],
    d: &MaxwellDerivs,
) -> ([f64; 3], [f64; 3]) {
    let ce = curl_alpha(gamma, alpha, e, &d.de, d);
    let cb = curl_alpha(gamma, alpha, b, &d.db, d);
    let mut edot = [0.0; 3];
    let mut bdot = [0.0; 3];
    for i in 0..3 {
        let lie_e: f64 = (0..3).map(|j| beta[j] * d.de[j][i] - e[j] * d.dbeta[j][i]).sum();
        let lie_b: f64 = (0..3).map(|j| beta[j] * d.db[j][i] - b[j] * d.dbeta[j][i]).sum();
        edot[i] = cb[i] - 4.0 * PI * alpha * current[i] + alpha * ktr * e[i] + lie_e;
        bdot[i] = -ce[i] + alpha * ktr * b[i] + lie_b;
    }
    (edot, bdot)
}

/// Divergence cleaning (option, off unless the matter [`crate::spacetime::matter::MaxwellCleaning`] is chosen):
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
pub fn cleaning_terms(
    e: &[f64; 3],
    b: &[f64; 3],
    psi: f64,
    phi: f64,
    gamma: &[f64; 6],
    alpha: f64,
    beta: &[f64; 3],
    kappa: f64,
    d: &MaxwellDerivs,
    dpsi: &[f64; 3],
    dphi: &[f64; 3],
) -> ([f64; 3], [f64; 3], f64, f64) {
    let gi = inverse(gamma);
    let mut contr = [0.0; 3];
    for (i, c) in contr.iter_mut().enumerate() {
        let mut s = 0.0;
        for j in 0..3 {
            for k in 0..3 {
                s += gi[sym6(j, k)] * d.dgamma[i][sym6(j, k)];
            }
        }
        *c = 0.5 * s;
    }
    let (mut dive, mut divb) = (0.0, 0.0);
    for i in 0..3 {
        dive += d.de[i][i] + contr[i] * e[i];
        divb += d.db[i][i] + contr[i] * b[i];
    }
    let (mut ge, mut gb) = ([0.0; 3], [0.0; 3]);
    for i in 0..3 {
        let (mut s, mut t) = (0.0, 0.0);
        for j in 0..3 {
            s += gi[sym6(i, j)] * dpsi[j];
            t += gi[sym6(i, j)] * dphi[j];
        }
        ge[i] = -(alpha * s);
        gb[i] = -(alpha * t);
    }
    let (mut ap, mut af) = (0.0, 0.0);
    for j in 0..3 {
        ap += beta[j] * dpsi[j];
        af += beta[j] * dphi[j];
    }
    let psidot = ap - alpha * dive - alpha * kappa * psi;
    let phidot = af - alpha * divb - alpha * kappa * phi;
    (ge, gb, psidot, phidot)
}

/// Norms of the Maxwell constraint violations on a region of a grid ([`em_constraints`]).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct EmConstraints {
    /// Points of the region (inside the ball, with the full stencil on the grid).
    pub points: usize,
    /// RMS and largest |D_iE^i| = |γ^{-1/2} ∂_i(√γ E^i)| (no charges: should be 0).
    pub div_e_rms: f64,
    pub div_e_max: f64,
    /// RMS and largest |D_iB^i|.
    pub div_b_rms: f64,
    pub div_b_max: f64,
    /// RMS and largest |E| = (γ_ij E^i E^j)^{1/2} and |B|: the scale the divergences compare with.
    pub e_rms: f64,
    pub e_max: f64,
    pub b_rms: f64,
    pub b_max: f64,
}

impl EmConstraints {
    /// max(div_e_max, div_b_max) / (e_max / σ): how large the divergences are beside the field (at most
    /// 10⁻² is good for a pulse of width σ). Infinite if the field vanishes while a divergence does not.
    pub fn relative_to(&self, sigma: f64) -> f64 {
        let d = self.div_e_max.max(self.div_b_max);
        if d == 0.0 { 0.0 } else { d * sigma / self.e_max }
    }
}

/// The constraint violations D_iE^i and D_iB^i of the electromagnetic field of `grid` (Maxwell matter, plain
/// or with cleaning: E^i, B^i follow the 22 Z4c fields) over the points with |x − centre| ≤ `radius`, the
/// grid's two outermost layers left out (the stencil). D_iV^i = γ^{-1/2} ∂_i(√γ V^i) with fourth-order centred
/// differences of √γ V^i, √γ = (det γ̃_ij/χ³)^{1/2}. Cheap (one pass);
/// runs in parallel over x, and the partial sums of the planes are added in order: the same bits on any number of threads.
pub fn em_constraints(grid: &crate::spacetime::z4c_grid::Z4cGrid, centre: [f64; 3], radius: f64) -> EmConstraints {
    em_constraints_where(grid, centre, radius, &|_| true)
}

/// [`em_constraints`] over the points of the ball for which `keep(x)` holds (`x` in the grid's own coordinates):
/// on a hierarchy of boxes, each point measured once, on the finest box that holds its stencil.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn em_constraints_where(grid: &crate::spacetime::z4c_grid::Z4cGrid, centre: [f64; 3], radius: f64, keep: &(dyn Fn([f64; 3]) -> bool + Sync)) -> EmConstraints {
    use crate::spacetime::z4c::{Z_CHI, Z_GT};
    use crate::spacetime::z4c_grid::{Z_B, Z_E};
    use rayon::prelude::*;
    let [nx, ny, nz] = grid.dims();
    let h = grid.h();
    let sqrt_g = |ix: usize, iy: usize, iz: usize| -> ([f64; 6], f64) {
        let chi = crate::spacetime::z4c_grid::floored_chi(grid.get(ix, iy, iz, Z_CHI));
        let mut g = [0.0; 6];
        for (c, v) in g.iter_mut().enumerate() {
            *v = grid.get(ix, iy, iz, Z_GT + c) / chi;
        }
        let s = det6(&g).sqrt();
        (g, s)
    };
    let dens = |ix: usize, iy: usize, iz: usize, off: usize| -> [f64; 3] {
        let (_, s) = sqrt_g(ix, iy, iz);
        [0, 1, 2].map(|i| s * grid.get(ix, iy, iz, off + i))
    };
    type Acc = (usize, f64, f64, f64, f64, f64, f64, f64, f64);
    let zero: Acc = (0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    let r2max = radius * radius;
    let planes: Vec<Acc> = (2..nx.saturating_sub(2))
        .into_par_iter()
        .map(|ix| {
            let mut a = zero;
            for iy in 2..ny.saturating_sub(2) {
                for iz in 2..nz.saturating_sub(2) {
                    let x = grid.point(ix, iy, iz);
                    let r2: f64 = (0..3).map(|k| (x[k] - centre[k]).powi(2)).sum();
                    if r2 > r2max || !keep(x) {
                        continue;
                    }
                    let (g, s) = sqrt_g(ix, iy, iz);
                    let mut div = [0.0; 2];
                    for (q, off) in [Z_E, Z_B].into_iter().enumerate() {
                        let mut sum = 0.0;
                        for k in 0..3 {
                            let at = |m: isize| {
                                let mut ii = [ix, iy, iz];
                                ii[k] = (ii[k] as isize + m) as usize;
                                dens(ii[0], ii[1], ii[2], off)[k]
                            };
                            sum += (-at(2) + 8.0 * at(1) - 8.0 * at(-1) + at(-2)) / (12.0 * h);
                        }
                        div[q] = (sum / s).abs();
                    }
                    let e = [0, 1, 2].map(|i| grid.get(ix, iy, iz, Z_E + i));
                    let bv = [0, 1, 2].map(|i| grid.get(ix, iy, iz, Z_B + i));
                    let (el, bl) = (lower(&g, &e), lower(&g, &bv));
                    let e2: f64 = (0..3).map(|i| e[i] * el[i]).sum();
                    let b2: f64 = (0..3).map(|i| bv[i] * bl[i]).sum();
                    a.0 += 1;
                    a.1 += div[0] * div[0];
                    a.2 = a.2.max(div[0]);
                    a.3 += div[1] * div[1];
                    a.4 = a.4.max(div[1]);
                    a.5 += e2;
                    a.6 = a.6.max(e2.max(0.0).sqrt());
                    a.7 += b2;
                    a.8 = a.8.max(b2.max(0.0).sqrt());
                }
            }
            a
        })
        .collect();
    let acc = planes.iter().fold(zero, |p, q| (p.0 + q.0, p.1 + q.1, p.2.max(q.2), p.3 + q.3, p.4.max(q.4), p.5 + q.5, p.6.max(q.6), p.7 + q.7, p.8.max(q.8)));
    if acc.0 == 0 {
        return EmConstraints::default();
    }
    let c = acc.0 as f64;
    EmConstraints {
        points: acc.0,
        div_e_rms: (acc.1 / c).sqrt(),
        div_e_max: acc.2,
        div_b_rms: (acc.3 / c).sqrt(),
        div_b_max: acc.4,
        e_rms: (acc.5 / c).max(0.0).sqrt(),
        e_max: acc.6,
        b_rms: (acc.7 / c).max(0.0).sqrt(),
        b_max: acc.8,
    }
}

/// 3+1 stress–energy of the field on a slice with metric γ (lower spatial
/// indices; same conventions as `AdmMatter` (legacy feature)):
/// ρ = (E² + B²)/8π, S_i = ε_ijk E^j B^k/4π (ε_ijk = √γ `[ijk]`),
/// S_ij = [−E_iE_j − B_iB_j + ½ γ_ij (E² + B²)]/4π, S = γ^ij S_ij = ρ.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn em_matter(e: &[f64; 3], b: &[f64; 3], gamma: &[f64; 6]) -> (f64, [f64; 3], [f64; 6], f64) {
    let el = lower(gamma, e);
    let bl = lower(gamma, b);
    let e2: f64 = (0..3).map(|i| e[i] * el[i]).sum();
    let b2: f64 = (0..3).map(|i| b[i] * bl[i]).sum();
    let rho = (e2 + b2) / (8.0 * PI);
    let sq = det6(gamma).sqrt();
    let s_i = [
        sq * (e[1] * b[2] - e[2] * b[1]) / (4.0 * PI),
        sq * (e[2] * b[0] - e[0] * b[2]) / (4.0 * PI),
        sq * (e[0] * b[1] - e[1] * b[0]) / (4.0 * PI),
    ];
    let mut s_ij = [0.0; 6];
    for (c, &(i, j)) in crate::spacetime::z4c::SYM6.iter().enumerate() {
        s_ij[c] = (-el[i] * el[j] - bl[i] * bl[j] + 0.5 * gamma[c] * (e2 + b2)) / (4.0 * PI);
    }
    let gi = inverse(gamma);
    let s: f64 = (0..3).map(|i| (0..3).map(|j| gi[sym6(i, j)] * s_ij[sym6(i, j)]).sum::<f64>()).sum();
    (rho, s_i, s_ij, s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spacetime::linear::{em_stress_energy, sym_index};

    /// In flat space the matter terms equal the flat-space EM stress–energy
    /// of the linear code (ρ = T_00, S_i = −T_0i, S_ij = T_ij) and S = ρ in a
    /// curved metric.
    #[test]
    fn em_matter_flat_limit_and_trace() {
        let e = [0.3, -1.1, 0.4];
        let b = [0.7, 0.2, -0.5];
        let (rho, s_i, s_ij, s) = em_matter(&e, &b, &[1.0, 0.0, 0.0, 1.0, 0.0, 1.0]);
        let t = em_stress_energy(e, b);
        assert!((rho - t[sym_index(0, 0)]).abs() < 1e-15);
        for i in 0..3 {
            assert!((s_i[i] + t[sym_index(0, i + 1)]).abs() < 1e-15);
        }
        for (c, &(i, j)) in crate::spacetime::z4c::SYM6.iter().enumerate() {
            assert!((s_ij[c] - t[sym_index(i + 1, j + 1)]).abs() < 1e-15);
        }
        assert!((s - rho).abs() < 1e-15);
        let curved = [1.2, 0.1, -0.05, 0.9, 0.07, 1.1];
        let (rho2, _, _, s2) = em_matter(&e, &b, &curved);
        assert!((s2 - rho2).abs() < 1e-14, "S ≠ ρ in a curved metric");
    }

    /// The cleaning terms on a curved slice: with Ψ = φ = 0, κ = 0, β = 0, ∂_tΨ = −α D_iE^i and
    /// ∂_tφ = −α D_iB^i, D_iV^i = γ^{-1/2} ∂_i(√γ V^i) by differences of an analytic field; with Ψ, φ ≠ 0 the
    /// E and B terms are −α γ^{ij} ∂_jΨ, −α γ^{ij} ∂_jφ and the damping −ακΨ, −ακφ.
    #[test]
    fn cleaning_terms_on_a_curved_slice() {
        let gam = |x: [f64; 3]| [1.2 + 0.1 * x[0].sin(), 0.05 * x[1], -0.03, 0.9 + 0.2 * x[2] * x[0], 0.04 * x[0].cos(), 1.1 + 0.1 * x[1] * x[1]];
        let ef = |x: [f64; 3]| [0.3 * x[1].sin() + 0.1 * x[0], -0.2 * x[0] * x[2], 0.5 * x[2].cos()];
        let bf = |x: [f64; 3]| [0.1 * x[2], 0.7 * (x[0] + x[1]).sin(), -0.4 * x[1] * x[2]];
        let x = [0.4, -0.3, 0.7];
        let h = 1e-4;
        let shift = |k: usize, s: f64| {
            let mut y = x;
            y[k] += s;
            y
        };
        let mut d = MaxwellDerivs::default();
        let (mut dive, mut divb) = (0.0, 0.0);
        for k in 0..3 {
            let (gp, gm) = (gam(shift(k, h)), gam(shift(k, -h)));
            for c in 0..6 {
                d.dgamma[k][c] = (gp[c] - gm[c]) / (2.0 * h);
            }
            let (ep, em, bp, bm) = (ef(shift(k, h)), ef(shift(k, -h)), bf(shift(k, h)), bf(shift(k, -h)));
            for i in 0..3 {
                d.de[k][i] = (ep[i] - em[i]) / (2.0 * h);
                d.db[k][i] = (bp[i] - bm[i]) / (2.0 * h);
            }
            let (sp, sm) = (det6(&gp).sqrt(), det6(&gm).sqrt());
            dive += (sp * ep[k] - sm * em[k]) / (2.0 * h);
            divb += (sp * bp[k] - sm * bm[k]) / (2.0 * h);
        }
        let g = gam(x);
        let sq = det6(&g).sqrt();
        let (dive, divb) = (dive / sq, divb / sq);
        let alpha = 0.8;
        let (ge, gb, pd, fd) = cleaning_terms(&ef(x), &bf(x), 0.0, 0.0, &g, alpha, &[0.0; 3], 0.0, &d, &[0.0; 3], &[0.0; 3]);
        println!("−α D·E: {pd:+.10} vs {:+.10}; −α D·B: {fd:+.10} vs {:+.10}", -alpha * dive, -alpha * divb);
        assert!((pd + alpha * dive).abs() < 1e-7 && (fd + alpha * divb).abs() < 1e-7);
        assert_eq!(ge, [0.0; 3]);
        assert_eq!(gb, [0.0; 3]);
        let (dpsi, dphi, beta, kappa) = ([0.3, -0.1, 0.2], [0.05, 0.4, -0.2], [0.1, -0.2, 0.05], 0.7);
        let (ge, gb, pd2, fd2) = cleaning_terms(&ef(x), &bf(x), 0.6, -0.4, &g, alpha, &beta, kappa, &d, &dpsi, &dphi);
        let gi = inverse(&g);
        for i in 0..3 {
            let s: f64 = (0..3).map(|j| gi[sym6(i, j)] * dpsi[j]).sum();
            let t: f64 = (0..3).map(|j| gi[sym6(i, j)] * dphi[j]).sum();
            assert!((ge[i] + alpha * s).abs() < 1e-15 && (gb[i] + alpha * t).abs() < 1e-15);
        }
        let adv = |v: &[f64; 3]| (0..3).map(|j| beta[j] * v[j]).sum::<f64>();
        assert!((pd2 - (pd + adv(&dpsi) - alpha * kappa * 0.6)).abs() < 1e-14);
        assert!((fd2 - (fd + adv(&dphi) + alpha * kappa * 0.4)).abs() < 1e-14);
    }

    /// Flat spacetime in tilted coordinates T = t + f(x), X = x, Y = y,
    /// Z = z, with f = ε sin(κx). The new slices have γ_xx = 1 − f′²,
    /// β_x = −f′, α = 1/√(1 − f′²) and non-zero K_ij, all static. A plane
    /// wave of the inertial frame, transformed to these coordinates, must
    /// satisfy the curved-slice Maxwell equations: the right-hand side must
    /// equal the time derivative of the transformed fields at fixed x.
    #[test]
    fn plane_wave_in_tilted_coordinates() {
        let (eps, kap) = (0.3, 0.8);
        let fp = |x: f64| eps * kap * (kap * x).cos(); // f′
        let fx = |x: f64| eps * (kap * x).sin();
        // Inertial plane wave: k along (1, 2, 2)/3, E ⟂ k.
        let kdir = [1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0];
        let kw = 1.7;
        let e0 = [2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0]; // ⟂ kdir
        let b0 = [
            kdir[1] * e0[2] - kdir[2] * e0[1],
            kdir[2] * e0[0] - kdir[0] * e0[2],
            kdir[0] * e0[1] - kdir[1] * e0[0],
        ];
        // F_ab in inertial coordinates (T, X, Y, Z): F_{i0} = E_i, F_ij = [ijk] B_k.
        let f_inertial = |tt: f64, x: [f64; 3]| -> [[f64; 4]; 4] {
            let c = (kw * (kdir[0] * x[0] + kdir[1] * x[1] + kdir[2] * x[2] - tt)).cos();
            let (e, b) = ([e0[0] * c, e0[1] * c, e0[2] * c], [b0[0] * c, b0[1] * c, b0[2] * c]);
            let mut f = [[0.0; 4]; 4];
            for i in 0..3 {
                f[i + 1][0] = e[i];
                f[0][i + 1] = -e[i];
            }
            f[1][2] = b[2];
            f[2][1] = -b[2];
            f[2][3] = b[0];
            f[3][2] = -b[0];
            f[3][1] = b[1];
            f[1][3] = -b[1];
            f
        };
        // ADM quantities of the tilted coordinates at x.
        let adm = |x: [f64; 3]| {
            let p = fp(x[0]);
            let gamma = [1.0 - p * p, 0.0, 0.0, 1.0, 0.0, 1.0];
            let beta_up = [-p / (1.0 - p * p), 0.0, 0.0];
            let alpha = 1.0 / (1.0 - p * p).sqrt();
            (gamma, alpha, beta_up)
        };
        // (E^i, B^i) of the normal observer in tilted coordinates at (t, x).
        let fields = |t: f64, x: [f64; 3]| -> ([f64; 3], [f64; 3]) {
            let tt = t + fx(x[0]);
            let fi = f_inertial(tt, x);
            // Λ^a_μ = ∂X^a/∂x^μ: T = t + f(x) ⇒ Λ^0_0 = 1, Λ^0_1 = f′; spatial identity.
            let mut lam = [[0.0; 4]; 4];
            for a in 0..4 {
                lam[a][a] = 1.0;
            }
            lam[0][1] = fp(x[0]);
            let mut f = [[0.0; 4]; 4];
            for mu in 0..4 {
                for nu in 0..4 {
                    let mut s = 0.0;
                    for a in 0..4 {
                        for b in 0..4 {
                            s += lam[a][mu] * lam[b][nu] * fi[a][b];
                        }
                    }
                    f[mu][nu] = s;
                }
            }
            // Inverse 4-metric of the tilted coordinates:
            // g^00 = −1/α², g^0i = β^i/α², g^ij = γ^ij − β^iβ^j/α².
            let (gamma, alpha, beta) = adm(x);
            let gi = inverse(&gamma);
            let mut ginv = [[0.0; 4]; 4];
            ginv[0][0] = -1.0 / (alpha * alpha);
            for i in 0..3 {
                ginv[0][i + 1] = beta[i] / (alpha * alpha);
                ginv[i + 1][0] = beta[i] / (alpha * alpha);
                for j in 0..3 {
                    ginv[i + 1][j + 1] = gi[sym6(i, j)] - beta[i] * beta[j] / (alpha * alpha);
                }
            }
            // E^i = F^{iμ} n_μ with n_μ = (−α, 0, 0, 0): E^i = −α F^{i0}.
            let mut e = [0.0; 3];
            for i in 0..3 {
                let mut fi0 = 0.0;
                for a in 0..4 {
                    for b in 0..4 {
                        fi0 += ginv[i + 1][a] * ginv[0][b] * f[a][b];
                    }
                }
                e[i] = -alpha * fi0;
            }
            let sq = det6(&gamma).sqrt();
            let b = [f[2][3] / sq, f[3][1] / sq, f[1][2] / sq];
            (e, b)
        };
        let h = 1e-4;
        for x in [[0.3, -0.2, 0.5], [1.4, 0.7, -0.9]] {
            let (e, b) = fields(0.0, x);
            let (gamma, alpha, beta) = adm(x);
            // K_ij = −(1/2α)(∂_tγ_ij − D_iβ_j − D_jβ_i); static ⇒ K = (1/α) γ^ij D_iβ_j = D_iβ^i/α.
            // D_iβ^i = (1/√γ) ∂_i(√γ β^i).
            let sqb = |xx: f64| {
                let (g, _, bb) = adm([xx, 0.0, 0.0]);
                det6(&g).sqrt() * bb[0]
            };
            let ktr = (sqb(x[0] + h) - sqb(x[0] - h)) / (2.0 * h) / det6(&gamma).sqrt() / alpha;
            let shift = |k: usize, s: f64| {
                let mut y = x;
                y[k] += s;
                y
            };
            let mut d = MaxwellDerivs::default();
            for k in 0..3 {
                let (gp, ap, bp) = adm(shift(k, h));
                let (gm, am, bm) = adm(shift(k, -h));
                for c in 0..6 {
                    d.dgamma[k][c] = (gp[c] - gm[c]) / (2.0 * h);
                }
                d.dalpha[k] = (ap - am) / (2.0 * h);
                let (ep, bfp) = fields(0.0, shift(k, h));
                let (em, bfm) = fields(0.0, shift(k, -h));
                for i in 0..3 {
                    d.dbeta[k][i] = (bp[i] - bm[i]) / (2.0 * h);
                    d.de[k][i] = (ep[i] - em[i]) / (2.0 * h);
                    d.db[k][i] = (bfp[i] - bfm[i]) / (2.0 * h);
                }
            }
            let (edot, bdot) = maxwell_rhs(&e, &b, &gamma, ktr, alpha, &beta, &[0.0; 3], &d);
            let (ep, bp) = fields(h, x);
            let (em, bm) = fields(-h, x);
            for i in 0..3 {
                let et = (ep[i] - em[i]) / (2.0 * h);
                let bt = (bp[i] - bm[i]) / (2.0 * h);
                println!("x={x:?} i={i}: Ė rhs {:+.8} exact {:+.8} | Ḃ rhs {:+.8} exact {:+.8}", edot[i], et, bdot[i], bt);
                assert!((edot[i] - et).abs() < 1e-6 && (bdot[i] - bt).abs() < 1e-6, "component {i}");
            }
        }
    }
}
