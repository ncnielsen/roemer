//! Scalar–Gauss–Bonnet gravity on the grids of the generalized harmonic code: the fields at a point, the
//! [`PointKernel`], initial data from a known metric, and the view of the metric fields as a GH grid.
//!
//! The grids, the refinement tree, excision and its refill are [`crate::spacetime::gh`]'s. The fields are ordered so that those with
//! second derivatives (g_ab, φ) and those with dissipation (g_ab, φ, ∂_t g_ab, ∂_t φ) come first, as the grid asks.

use super::equations::{second_time_derivatives, system, Jet, MghParams, M4, PAIRS};
use crate::spacetime::gh::data::{metric_derivatives, Spacetime};
use crate::spacetime::gh::equations::SYM4;
use crate::spacetime::gh::grid::{GhGrid, PointDerivs, PointKernel};

/// Fields per point: g_ab (10), φ, ∂_t g_ab (10), ∂_t φ (or q, [`ScalarScheme`]), the gauge source H_a (4), the coupling's factor w.
pub const NF: usize = 27;
pub const G: usize = 0;
pub const PHI: usize = 10;
pub const Q: usize = 11;
/// ∂_t φ; with [`ScalarScheme::Upwind`] q = ∂_t φ − β^i ∂_i φ.
pub const DPHI: usize = 21;
pub const H: usize = 22;
/// w, constant in time: the coupling is w λ. 1 everywhere, or falling to 0 inside a horizon ([`switch_off`]).
pub const W: usize = 26;

/// The flat values of the fields.
pub fn flat() -> Vec<f64> {
    let mut v = vec![0.0; NF];
    v[0] = -1.0;
    for k in [4, 7, 9] {
        v[k] = 1.0;
    }
    v[W] = 1.0;
    v
}

/// How the scalar is evolved.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ScalarScheme {
    /// With ∂_t φ and centred differences; [`GhGrid::set_shift_term`] acts on it as on the metric.
    #[default]
    Centred,
    /// With q = ∂_t φ − β^i ∂_i φ, lopsided differences along the shift ([`GhGrid::along_shift`]) and no shift term:
    /// ∂_t φ = q + β^i ∂_i φ and ∂_t q = ∂_t²φ − (∂_t β^i) ∂_i φ − β^i ∂_i ∂_t φ.
    ///
    /// The second differences of φ then carry γ^ij, which is positive inside the horizon too, and the errors made there do not travel out on
    /// the grid. The point equations stay the same: q is turned into ∂_t φ before they are solved, and their ∂_t²φ into ∂_t q after that.
    /// The derivation: `verification/scalar-quiet-inside-0.20/PLAN.md`.
    Upwind,
}

/// β^i, and its derivatives as `[a][i]` = ∂_a β^i, from those of g_ab: ∂β^i = γ^ij (∂g_0j − ∂γ_jk β^k).
fn shift_and_derivatives(g: &M4, dg: &[M4; 4]) -> ([f64; 3], [[f64; 3]; 4]) {
    let (gxx, gxy, gxz, gyy, gyz, gzz) = (g[1][1], g[1][2], g[1][3], g[2][2], g[2][3], g[3][3]);
    let cxx = gyy * gzz - gyz * gyz;
    let cxy = gxz * gyz - gxy * gzz;
    let cxz = gxy * gyz - gxz * gyy;
    let cyy = gxx * gzz - gxz * gxz;
    let cyz = gxy * gxz - gxx * gyz;
    let czz = gxx * gyy - gxy * gxy;
    let idet = 1.0 / (gxx * cxx + gxy * cxy + gxz * cxz);
    let gup = [[cxx * idet, cxy * idet, cxz * idet], [cxy * idet, cyy * idet, cyz * idet], [cxz * idet, cyz * idet, czz * idet]];
    // (the same operations as the grid's shift, hence the same bits as in its lopsided differences)
    let b = [
        (cxx * g[0][1] + cxy * g[0][2] + cxz * g[0][3]) * idet,
        (cxy * g[0][1] + cyy * g[0][2] + cyz * g[0][3]) * idet,
        (cxz * g[0][1] + cyz * g[0][2] + czz * g[0][3]) * idet,
    ];
    let mut db = [[0.0; 3]; 4];
    for a in 0..4 {
        let mut w = [0.0; 3];
        for j in 0..3 {
            w[j] = dg[a][0][j + 1] - (dg[a][j + 1][1] * b[0] + dg[a][j + 1][2] * b[1] + dg[a][j + 1][3] * b[2]);
        }
        for i in 0..3 {
            db[a][i] = gup[i][0] * w[0] + gup[i][1] * w[1] + gup[i][2] * w[2];
        }
    }
    (b, db)
}

/// The shift-symmetric theory, β(φ) = λφ, with the gauge source advected at a constant velocity (zero: frozen).
#[derive(Clone, Copy, Debug)]
pub struct SgbKernel {
    /// λ, of dimension length².
    pub lambda: f64,
    pub params: MghParams,
    pub velocity: [f64; 3],
    pub scalar: ScalarScheme,
}

impl SgbKernel {
    /// The jet of the point equations from the fields and the grid's derivatives (with [`ScalarScheme::Upwind`] it holds q where ∂_t φ belongs, until
    /// [`PointKernel::rhs_along`] converts it).
    pub fn jet(&self, u: &[f64], d: &PointDerivs) -> Jet {
        let full = |f: &dyn Fn(usize) -> f64| -> M4 { std::array::from_fn(|a| std::array::from_fn(|b| f(SYM4[a][b]))) };
        let mut j = Jet { g: full(&|k| u[G + k]), dg: [[[0.0; 4]; 4]; 4], ddg: [[[[0.0; 4]; 4]; 4]; 4], dphi: [0.0; 4], ddphi: [[0.0; 4]; 4], hh: [0.0; 4], dh: [[0.0; 4]; 4] };
        j.dg[0] = full(&|k| u[Q + k]);
        j.dphi[0] = u[DPHI];
        for a in 0..4 {
            j.hh[a] = u[H + a];
        }
        for i in 0..3 {
            j.dg[i + 1] = full(&|k| d.d1[i][G + k]);
            j.dphi[i + 1] = d.d1[i][PHI];
            j.ddg[0][i + 1] = full(&|k| d.d1[i][Q + k]);
            j.ddg[i + 1][0] = j.ddg[0][i + 1];
            j.ddphi[0][i + 1] = d.d1[i][DPHI];
            j.ddphi[i + 1][0] = d.d1[i][DPHI];
            for k in 0..3 {
                let s = crate::spacetime::gh::equations::SYM3[i][k];
                j.ddg[i + 1][k + 1] = full(&|c| d.d2[s][G + c]);
                j.ddphi[i + 1][k + 1] = d.d2[s][PHI];
            }
            for a in 0..4 {
                j.dh[i + 1][a] = d.d1[i][H + a];
                j.dh[0][a] -= self.velocity[i] * d.d1[i][H + a];
            }
        }
        j
    }

    /// C_a = H_a + g̃^bc Γ_abc at a point.
    pub fn constraint(&self, u: &[f64], d: &PointDerivs) -> [f64; 4] {
        system(&self.jet(u, d), self.lambda * u[W], 0.0, &self.params).constraint
    }
}

impl PointKernel for SgbKernel {
    fn nf(&self) -> usize {
        NF
    }
    fn second_order(&self) -> usize {
        PHI + 1
    }
    fn dissipated(&self) -> usize {
        H
    }
    /// φ gets no shift term with [`ScalarScheme::Upwind`].
    fn shifted(&self) -> usize {
        match self.scalar {
            ScalarScheme::Centred => PHI + 1,
            ScalarScheme::Upwind => PHI,
        }
    }
    fn along(&self) -> &[usize] {
        match self.scalar {
            ScalarScheme::Centred => &[],
            ScalarScheme::Upwind => &[PHI, DPHI],
        }
    }
    /// The rates with [`ScalarScheme::Upwind`]; `along` = β^i ∂_i φ and β^i ∂_i q.
    fn rhs_along(&self, u: &[f64], d: &PointDerivs, along: &[f64], out: &mut [f64]) {
        let mut j = self.jet(u, d);
        let (b, db) = shift_and_derivatives(&j.g, &j.dg);
        // ∂_t φ and ∂_i ∂_t φ from q
        let p = u[DPHI] + along[0];
        let mut along_p = 0.0;
        let mut along_q = 0.0;
        for i in 0..3 {
            let mut dp = d.d1[i][DPHI];
            for k in 0..3 {
                dp += db[i + 1][k] * j.dphi[k + 1] + b[k] * j.ddphi[i + 1][k + 1];
            }
            j.ddphi[0][i + 1] = dp;
            j.ddphi[i + 1][0] = dp;
            along_p += b[i] * dp;
            along_q += b[i] * d.d1[i][DPHI];
        }
        j.dphi[0] = p;
        out[..Q].copy_from_slice(&u[Q..H]);
        out[PHI] = p;
        match second_time_derivatives(&j, self.lambda * u[W], 0.0, &self.params) {
            Some(x) => {
                out[Q..H].copy_from_slice(&x);
                let moving = db[0][0] * j.dphi[1] + db[0][1] * j.dphi[2] + db[0][2] * j.dphi[3];
                out[DPHI] = x[PHI] - moving - along_p + (along[1] - along_q);
            }
            None => out[Q..H].fill(f64::NAN),
        }
        out[H..H + 4].copy_from_slice(&j.dh[0]);
        out[W] = 0.0;
    }
    /// NaN in ∂_t² where the equations cannot be solved for it, so that a run stops at its finiteness check.
    fn rhs(&self, u: &[f64], d: &PointDerivs, out: &mut [f64]) {
        let j = self.jet(u, d);
        out[..Q].copy_from_slice(&u[Q..H]);
        match second_time_derivatives(&j, self.lambda * u[W], 0.0, &self.params) {
            Some(x) => out[Q..H].copy_from_slice(&x),
            None => out[Q..H].fill(f64::NAN),
        }
        out[H..H + 4].copy_from_slice(&j.dh[0]);
        out[W] = 0.0;
    }
}

/// The fields of a known spacetime at (t, x) with φ and ∂_t φ, and the gauge source H_a = −g̃^bc Γ_abc that keeps its
/// coordinates in the modified harmonic gauge with `a_tilde` (so C_a = 0).
pub fn fields(st: &dyn Spacetime, t: f64, x: [f64; 3], phi: [f64; 2], a_tilde: f64) -> [f64; NF] {
    let psi = st.metric(t, x);
    let d = metric_derivatives(st, t, x);
    let mut u = [0.0; NF];
    u[G..G + 10].copy_from_slice(&psi);
    u[PHI] = phi[0];
    u[Q..Q + 10].copy_from_slice(&d[0]);
    u[DPHI] = phi[1];
    u[W] = 1.0;
    let mut g = [[0.0; 4]; 4];
    for (k, &(a, b)) in PAIRS.iter().enumerate() {
        g[a][b] = psi[k];
        g[b][a] = psi[k];
    }
    let (gi, _, n) = super::equations::inverse(&g);
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                u[H + a] -= (gi[b][c] - a_tilde * n[b] * n[c]) * (d[b][SYM4[a][c]] - 0.5 * d[a][SYM4[b][c]]);
            }
        }
    }
    u
}

/// The factor of the coupling at radius r: 1 from `outer` on, 0 up to `inner`, between them the polynomial of degree 5 with
/// two continuous derivatives. With both radii inside the horizon the excision surface lies in general relativity with
/// a free scalar, and nothing outside the horizon sees the change (East & Ripley 2021, Sec. III C, name this way).
pub fn switch_off(r: f64, inner: f64, outer: f64) -> f64 {
    let s = ((r - inner) / (outer - inner)).clamp(0.0, 1.0);
    s * s * s * (10.0 - 15.0 * s + 6.0 * s * s)
}

/// The static scalar of a Schwarzschild black hole in the decoupling limit, φ = (2λ/Mr)(1 + M/r + 4M²/3r²), regular at the
/// horizon: from r²(1 − 2M/r)φ′ = 16λM²/r³ − 2λ/M.
pub fn decoupled_scalar(lambda: f64, mass: f64, r: f64) -> f64 {
    2.0 * lambda / (mass * r) * (1.0 + mass / r + 4.0 * mass * mass / (3.0 * r * r))
}

/// The metric fields as a GH grid (same points, same excision), for the measurements written for it: ADM data, the
/// apparent-horizon finder. Its H_a is this formulation's, so the GH constraint of the view is not this system's.
pub fn gh_view(g: &GhGrid) -> Result<GhGrid, String> {
    assert_eq!(g.nf(), NF);
    let mut v = GhGrid::new(g.n(), g.h(), g.boundary(), g.origin);
    for (o, u) in v.raw_mut().chunks_exact_mut(24).zip(g.raw().chunks_exact(NF)) {
        o[..10].copy_from_slice(&u[G..G + 10]);
        o[10..20].copy_from_slice(&u[Q..Q + 10]);
        o[20..24].copy_from_slice(&u[H..H + 4]);
    }
    v.set_excision(g.excision())?;
    Ok(v)
}
