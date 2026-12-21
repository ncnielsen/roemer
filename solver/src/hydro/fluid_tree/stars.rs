//! Initial data for one or more TOV stars at given positions, each moving with a given velocity (the kind
//! `"stars"` of run files).
//!
//! **One moving star** is the static TOV star of [`Tov`] seen from a frame in which it moves with constant
//! velocity v: the Lorentz-boosted star, an exact solution. On the slice t = 0 of the moving frame the 4-metric is
//! g_μν(x) = Λ^a_μ Λ^b_ν g'_ab(x′), with g′ the star's static isotropic metric diag(−α², ψ⁴, ψ⁴, ψ⁴) at the star-frame
//! position x′ = Λ(x − x₀) (Λ the boost with −v: t′ = γ(t − v·x), x′ = x + (γ − 1)(x·n)n − γvt). The 3+1 data follow
//! (e.g. Gourgoulhon, 3+1 Formalism, Springer 2012, eqs. 5.48–5.50 and 4.63): γ_ij = g_ij, β_i = g_0i,
//! α² = β_iβ^i − g_00, and K_ij = (−∂_t γ_ij + D_iβ_j + D_jβ_i)/(2α); the time and space derivatives of the boosted
//! metric are taken by 4th-order differences of the exact expression (step 10⁻³). The fluid is at rest in the
//! star's frame: its coordinate velocity is v, so the Eulerian velocity is v^i_E = (v^i + β^i)/α; density and
//! pressure are the star's at x′. A star at rest is [`Tov::at`] at the shifted position, computationally equivalent
//! (identical to the last bit).
//!
//! **Several stars** are superposed: γ_ij = δ_ij + Σ_A (γ^A_ij − δ_ij), K_ij = Σ_A K^A_ij, α = 1 + Σ_A (α_A − 1),
//! β^i = Σ_A β^i_A, the fluid of the star whose matter is at the point (the stars must not touch), its Eulerian
//! velocity with the superposed lapse and shift. This is approximate: the constraints are violated at the order of
//! each star's field at the other (M/d), and the stars are not in quasi-equilibrium orbit. The same superposition is
//! used for boosted black holes before solving the constraints; quasi-equilibrium binary-neutron-star data are
//! imported from other codes ([`crate::initial_data::lorene`], [`crate::initial_data::fuka`]).

use crate::hydro::fluid3d::{Prim5, Tov};

/// One star: its polytrope, central density, position and velocity.
pub struct MovingStar {
    pub tov: Tov,
    pub position: [f64; 3],
    pub velocity: [f64; 3],
}

/// A star a refined fluid run tracks by its centre of rest mass (boxes that follow it, the `track` observer): its
/// initial centre, the radius within which the centre of rest mass is taken, its central density (matter above
/// 10⁻³ of it counts).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrackedStar {
    pub position: [f64; 3],
    pub radius: f64,
    pub rho_c: f64,
}

impl MovingStar {
    /// The star as a run tracks it.
    pub fn tracked(&self) -> TrackedStar {
        TrackedStar { position: self.position, radius: self.tov.radius_isotropic, rho_c: self.tov.at([0.0; 3]).1[0] }
    }
}

type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);
const DELTA: [f64; 6] = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];
const PAIRS: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];

impl MovingStar {
    fn speed2(&self) -> f64 {
        self.velocity.iter().map(|v| v * v).sum()
    }

    /// The boost matrix Λ^a_μ (lab → star frame).
    fn boost(&self) -> [[f64; 4]; 4] {
        let v = self.velocity;
        let v2 = self.speed2();
        let g = 1.0 / (1.0 - v2).sqrt();
        let mut l = [[0.0; 4]; 4];
        l[0][0] = g;
        for i in 0..3 {
            l[0][1 + i] = -g * v[i];
            l[1 + i][0] = -g * v[i];
            for j in 0..3 {
                l[1 + i][1 + j] = if i == j { 1.0 } else { 0.0 } + (g - 1.0) * v[i] * v[j] / v2;
            }
        }
        l
    }

    /// The 4-metric g_μν at lab time t and position x.
    fn metric4(&self, l: &[[f64; 4]; 4], t: f64, x: [f64; 3]) -> [[f64; 4]; 4] {
        let xl = [t, x[0] - self.position[0], x[1] - self.position[1], x[2] - self.position[2]];
        let xp: [f64; 4] = std::array::from_fn(|a| (0..4).map(|m| l[a][m] * xl[m]).sum());
        let ((g, _, alpha, _), _) = self.tov.at([xp[1], xp[2], xp[3]]);
        let gp = [-alpha * alpha, g[0], g[3], g[5]];
        std::array::from_fn(|m| std::array::from_fn(|n| (0..4).map(|a| l[a][m] * l[a][n] * gp[a]).sum()))
    }

    /// ADM data (γ_ij, K_ij, α, β^i) and the primitives at the global point `x`.
    pub fn at(&self, x: [f64; 3]) -> (Adm, Prim5) {
        let local = [x[0] - self.position[0], x[1] - self.position[1], x[2] - self.position[2]];
        if self.speed2() == 0.0 {
            return self.tov.at(local);
        }
        let l = self.boost();
        let adm3 = |t: f64, x: [f64; 3]| -> ([f64; 6], [f64; 3]) {
            let g4 = self.metric4(&l, t, x);
            (std::array::from_fn(|c| g4[1 + PAIRS[c].0][1 + PAIRS[c].1]), [g4[0][1], g4[0][2], g4[0][3]])
        };
        let (g, beta_l) = adm3(0.0, x);
        let gi = crate::spacetime::z4c::inverse(&g);
        let sym = |i: usize, j: usize| [[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j];
        let beta: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| gi[sym(i, j)] * beta_l[j]).sum());
        let g00 = self.metric4(&l, 0.0, x)[0][0];
        let alpha = ((0..3).map(|i| beta[i] * beta_l[i]).sum::<f64>() - g00).sqrt();
        // 4th-order differences: in time (∂_t γ_ij) and along each axis (∂_k γ_ij, ∂_k β_j)
        let d = 1e-3;
        let diff = |f: &dyn Fn(f64) -> ([f64; 6], [f64; 3])| -> ([f64; 6], [f64; 3]) {
            let (a, b, c, e) = (f(-2.0 * d), f(-d), f(d), f(2.0 * d));
            (std::array::from_fn(|k| (a.0[k] - 8.0 * b.0[k] + 8.0 * c.0[k] - e.0[k]) / (12.0 * d)), std::array::from_fn(|k| (a.1[k] - 8.0 * b.1[k] + 8.0 * c.1[k] - e.1[k]) / (12.0 * d)))
        };
        let (dt_g, _) = diff(&|s| adm3(s, x));
        let ds: Vec<([f64; 6], [f64; 3])> = (0..3)
            .map(|k| {
                diff(&|s| {
                    let mut y = x;
                    y[k] += s;
                    adm3(0.0, y)
                })
            })
            .collect();
        // Γ_lij β^l with Γ_lij = ½(∂_i γ_lj + ∂_j γ_li − ∂_l γ_ij)
        let k: [f64; 6] = std::array::from_fn(|c| {
            let (i, j) = PAIRS[c];
            let gam: f64 = (0..3).map(|m| 0.5 * (ds[i].0[sym(m, j)] + ds[j].0[sym(m, i)] - ds[m].0[sym(i, j)]) * beta[m]).sum();
            let dbij = ds[i].1[j] + ds[j].1[i] - 2.0 * gam;
            (-dt_g[c] + dbij) / (2.0 * alpha)
        });
        let ((_, _, _, _), q) = self.tov.at({
            let xl = [0.0, local[0], local[1], local[2]];
            std::array::from_fn(|a| (0..4).map(|m| l[1 + a][m] * xl[m]).sum())
        });
        let mut q = q;
        if q[0] > 0.0 {
            for i in 0..3 {
                q[1 + i] = (self.velocity[i] + beta[i]) / alpha;
            }
        }
        ((g, k, alpha, beta), q)
    }
}

/// Several stars superposed (see the module's notes): ADM data and primitives at the global point `x`.
pub fn superposed(stars: &[MovingStar], x: [f64; 3]) -> (Adm, Prim5) {
    if stars.len() == 1 {
        return stars[0].at(x);
    }
    let (mut g, mut k, mut alpha, mut beta) = (DELTA, [0.0; 6], 1.0, [0.0; 3]);
    let mut prim: Option<(Prim5, [f64; 3])> = None;
    for s in stars {
        let ((gs, ks, a, b), q) = s.at(x);
        for c in 0..6 {
            g[c] += gs[c] - DELTA[c];
            k[c] += ks[c];
        }
        alpha += a - 1.0;
        for i in 0..3 {
            beta[i] += b[i];
        }
        if q[0] > 0.0 && prim.is_none() {
            prim = Some((q, s.velocity));
        }
    }
    let q = match prim {
        Some((mut q, v)) => {
            for i in 0..3 {
                q[1 + i] = (v[i] + beta[i]) / alpha;
            }
            q
        }
        None => [0.0; 5],
    };
    ((g, k, alpha, beta), q)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A boosted star's data: at rest they are the TOV data at the shifted position, computationally equivalent; moving
    /// with v along x, the metric, shift and lapse at the centre are those of the boosted 4-metric written out by hand
    /// (g_00 = γ²(−α² + v²ψ⁴), g_0x = γ²v(α² − ψ⁴), g_xx = γ²(ψ⁴ − v²α²)), K_xy and K_xz vanish there by symmetry,
    /// the fluid's coordinate velocity αv_E − β is v, and far away K_ij is small and there is no matter.
    #[test]
    fn a_boosted_star() {
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        let rest = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [1.0, 0.0, 0.0], velocity: [0.0; 3] };
        let x = [3.0, 0.5, 0.2];
        let (a, b) = (rest.at(x), tov.at([2.0, 0.5, 0.2]));
        assert_eq!(format!("{a:?}"), format!("{b:?}"));
        let v = 0.3;
        let mv = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.0; 3], velocity: [v, 0.0, 0.0] };
        let ((g, k, alpha, beta), q) = mv.at([0.0; 3]);
        let ((g0, _, a0, _), q0) = tov.at([0.0; 3]);
        let gv2 = 1.0 / (1.0 - v * v);
        // the boosted 4-metric at the centre: g_00 = γ²(−α² + v² ψ⁴), g_0x = γ² v (α² − ψ⁴), g_xx = γ²(ψ⁴ − v² α²)
        let (psi4, a2) = (g0[0], a0 * a0);
        assert!((g[0] - gv2 * (psi4 - v * v * a2)).abs() < 1e-12);
        assert!((g[3] - psi4).abs() < 1e-12);
        let beta_x = gv2 * v * (a2 - psi4) / g[0];
        assert!((beta[0] - beta_x).abs() < 1e-12, "{} vs {beta_x}", beta[0]);
        let g00 = gv2 * (-a2 + v * v * psi4);
        assert!((alpha - (beta[0] * beta[0] * g[0] - g00).sqrt()).abs() < 1e-12);
        // the star is stationary in its frame and K_ij is symmetric under x → −x at the centre: K_xy, K_xz vanish
        assert!(k[1].abs() < 1e-8 && k[2].abs() < 1e-8, "{k:?}");
        assert_eq!(q[0], q0[0]);
        assert!(((q[1] * alpha - beta[0]) - v).abs() < 1e-12);
        // far away the spacetime is nearly flat: K_ij small
        let ((_, kf, _, _), qf) = mv.at([40.0, 3.0, 0.0]);
        assert!(kf.iter().all(|v| v.abs() < 1e-3) && qf[0] == 0.0, "{kf:?}");
    }
}
