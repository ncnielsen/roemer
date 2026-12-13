//! Constraint-preserving, radiation-controlling outer boundary conditions for Z4c (roadmap 7c).
//!
//! The conditions of Ruiz, Hilditch & Bernuzzi, PRD 83, 024025 (2011), arXiv:1010.0523, in the form
//! used for 3D evolutions by Hilditch et al., PRD 88, 084057 (2013), arXiv:1212.2901, sec. II
//! ("Boundary conditions", their eqs. for ∂_t K̂, Γ̃^s, Θ, Ã_ss, Γ̃^A, Ã_sA, Ã^TF_AB). Transcribed
//! from the paper's LaTeX source. With the unit normal s^i of the boundary (unit with respect to
//! the physical metric γ_ij), the projector q^i_j = δ^i_j − s^i s_j and capital indices A, B for
//! projected components (projectors and s are never moved through a derivative):
//!
//! ```text
//!  ∂_t Θ    ≐ −α ∂_sΘ + β^i∂_iΘ                                         (constraint: absorbing)
//!  ∂_t K̂    ≐ −α√μ_L (∂_sK̂ + K̂/r) − D^AD_Aα + β^i∂_iK̂                    (lapse: radiative)
//!  ∂_t Γ̃^s  ≐ η β^i∂_iΓ̃^s + (η/c)[β^iβ^j∂_i∂_jβ^s + β^i(∂_iβ^j)∂_jβ^s] − (η²/c) β^i∂_iβ^s
//!  ∂_t Γ̃^A  ≐ −√c [∂_sΓ̃^A − ∂̃^AΓ̃^s] + ∂̃^B∂_Bβ^A + (4/3)∂̃^A∂_sβ^s + ⅓∂̃^A∂_Bβ^B
//!             − ⅔α ∂̃^A(2K̂ + Θ) + β^j∂_jΓ̃^A                              (shift)
//!  ∂_t Ã_ss ≐ (bulk) − αχ{2D̃^iÃ_is − ⅔D̃_s(2K̂+Θ) + ⅔χ∂_s Z^s − ⅓χ ∂_A Z^A
//!             − 3D̃^i(ln χ)Ã_is − κ₁ Z_s}                                 (constraints: absorbing)
//!  ∂_t Ã_sA ≐ (bulk) − αχ{D̃^iÃ_iA − ⅔D̃_AK̂ − ⅓D̃_AΘ − (3/2)D̃^i(ln χ)Ã_iA − ½κ₁ Z_A
//!             + ½χ q_Ai ∂_s Z^i}                                         (constraints: absorbing)
//!  ∂_t Ã^TF_AB ≐ −α[D̃_sÃ_AB − D̃_(AÃ_B)s + ½Ã_s(A D̃_B)ln χ − ½Ã_AB D̃_s ln χ
//!             + Ã^i_AÃ_iB − ⅔Ã_AB(K̂ + 2Θ)]^TF − χ D_AD_B^TF α + L_β Ã^TF_AB   (Ψ₀ ≐ 0)
//! ```
//!
//! with Z^i = Γ̃^i − γ̃^jk Γ̃^i_jk, Z_i lowered with γ̃, ∂̃^A = q^A_i γ̃^ij ∂_j, c = α²μ_S the
//! (constant) Gamma-driver coefficient (¾ here, or 1) and α√μ̃_S_T = √c the transverse shift speed.
//! The paper writes the scalar and vector sectors of Ã in full; those differ from the bulk
//! equation only by the constraint combinations written in braces above (checked term by term:
//! the lapse, Ricci, quadratic and Lie-derivative terms are the bulk's), so they are applied as
//! the bulk right-hand side plus that difference. In our gauge μ_L = 2/α (1+log, α√μ_L = √(2α))
//! or μ_L = 1 (harmonic slicing, α√μ_L = α). The trace of ∂_tÃ_ij is left as the bulk's (the
//! qq part takes −δ_ss), since tr Ã = 0 is algebraic. α, β^i, χ and γ̃_ij follow the bulk
//! equations at the boundary, as in the paper.
//!
//! # On the cube
//!
//! The paper's boundary is a sphere (spherical shells around the boxes). Here it is the cube of points
//! two cells inside the grid's edge (the innermost layer of the 3-cell band), where all the bulk
//! derivative stencils still fit: on its faces, edges and corners alike, K̂, Ã, Θ and Γ̃ follow the
//! conditions above and α, β, χ, γ̃ the bulk equations, with the radial normal s_i ∝ x_i/r (r from the
//! grid centre; smooth across edges and corners, as the radiative condition's direction) and a
//! 4th-order-accurate Kreiss–Oliger term (reach 2) for dissipation. The two outer layers are ghost
//! points, as in the paper's recipe: their right-hand side is the 4th-degree Lagrange extrapolation of
//! the right-hand side along each axis ([`extrapolate_ghosts`]; x, then y, then z, so edges and corners
//! extrapolate already-filled values), plus a relaxation over one cell-crossing time towards the
//! extrapolation of the evolved values. Matter fields keep their radiative condition.
//!
//! # Status (13 Dec 2026): experimental
//!
//! The conditions are consistent (an outgoing Teukolsky wave satisfies them to 1.7% → 0.76% → 0.29% at
//! 32, 48, 64 points: `cpbc_conditions_hold_for_an_outgoing_wave`), but this cubic discretisation does
//! not yet absorb better than the radiative condition: for a linear Teukolsky wave leaving the box
//! [−4, 4]³ the Hamiltonian constraint inside r ≤ 2.5 after the wave reaches the faces is 2–4× larger
//! than with the radiative (NewRad) condition, and grid-scale noise on flat space grows (polynomially) at
//! the corners of the boundary cube. Variants tried (one-sided stencils on the whole band, the face
//! normal, radiative edges and corners, a radiative metric at the boundary, radiative ghosts) were
//! worse or unstable. Use the radiative boundary for production.

use crate::z4c::{
    full, inverse, sym6, Z4cDerivs, Z4cParams, CHI_FLOOR, SYM6, Z4C_FIELDS, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GAM, Z_GT,
    Z_KHAT, Z_THETA,
};

/// Which condition the outer boundary band of a (non-periodic) Z4c grid applies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum OuterBoundary {
    /// Sommerfeld for every field (with the NewRad correction if a power is set). The default.
    #[default]
    Radiative,
    /// The constraint-preserving, radiation-controlling conditions of this module for the Z4c
    /// fields (needs the Z4c scheme, 1+log or harmonic slicing and the Gamma driver). Experimental: see the
    /// module's status.
    ConstraintPreserving,
}

impl OuterBoundary {
    /// The run-file name.
    pub fn name(self) -> &'static str {
        match self {
            OuterBoundary::Radiative => "radiative",
            OuterBoundary::ConstraintPreserving => "constraint-preserving",
        }
    }
}

/// Why the constraint-preserving condition cannot be used with these parameters, if it cannot.
pub fn unsupported(p: &Z4cParams) -> Option<String> {
    if p.scheme != crate::z4c::Scheme::Z4c {
        return Some("the constraint-preserving boundary is derived for Z4c, not CCZ4/Z4cc".into());
    }
    if !p.evolve_lapse {
        return Some("the constraint-preserving boundary needs an evolved lapse (1+log or harmonic)".into());
    }
    if !p.evolve_shift || p.harmonic_shift {
        return Some("the constraint-preserving boundary needs the Gamma-driver shift".into());
    }
    None
}

/// Weights of a 4th-order first-derivative stencil at index `i` of an axis of `n` points:
/// (first index, weights × 12h, number of points). Centred where i ± 2 exist, one-sided at the
/// two outermost points on each side (the stencils of [`crate::boundary`]).
#[inline]
pub(crate) fn d1_stencil(i: usize, n: usize) -> (usize, [f64; 6], usize) {
    if i == 0 {
        (0, [-25.0, 48.0, -36.0, 16.0, -3.0, 0.0], 5)
    } else if i == 1 {
        (0, [-3.0, -10.0, 18.0, -6.0, 1.0, 0.0], 5)
    } else if i == n - 1 {
        (n - 5, [3.0, -16.0, 36.0, -48.0, 25.0, 0.0], 5)
    } else if i == n - 2 {
        (n - 5, [-1.0, 6.0, -18.0, 10.0, 3.0, 0.0], 5)
    } else {
        (i - 2, [1.0, -8.0, 0.0, 8.0, -1.0, 0.0], 5)
    }
}

/// Weights of a 4th-order second-derivative stencil at index `i` (× 12h²), as [`d1_stencil`];
/// the one-sided ones reach 6 points.
#[inline]
pub(crate) fn d2_stencil(i: usize, n: usize) -> (usize, [f64; 6], usize) {
    if i == 0 {
        (0, [45.0, -154.0, 214.0, -156.0, 61.0, -10.0], 6)
    } else if i == 1 {
        (0, [10.0, -15.0, -4.0, 14.0, -6.0, 1.0], 6)
    } else if i == n - 1 {
        (n - 6, [-10.0, 61.0, -156.0, 214.0, -154.0, 45.0], 6)
    } else if i == n - 2 {
        (n - 6, [1.0, -6.0, 14.0, -4.0, -15.0, 10.0], 6)
    } else {
        (i - 2, [-1.0, 16.0, -30.0, 16.0, -1.0, 0.0], 5)
    }
}

/// All first and second derivatives of the Z4c fields at a band point (one-sided where needed),
/// plus ∂_kÃ_ij (`dat[k][c]`), and the plain advection β^k∂_k u_f (`adv`).
pub(crate) fn band_derivs(
    val: &impl Fn(usize, usize, usize, usize) -> f64,
    idx: [usize; 3],
    n: usize,
    h: f64,
    beta: [f64; 3],
) -> (Z4cDerivs, [[f64; 6]; 3], [f64; Z4C_FIELDS]) {
    let at = |p: [usize; 3], f: usize| val(p[0], p[1], p[2], f);
    let s1: [(usize, [f64; 6], usize); 3] = std::array::from_fn(|a| d1_stencil(idx[a], n));
    let c1 = 1.0 / (12.0 * h);
    let c2 = 1.0 / (12.0 * h * h);
    let d1 = |a: usize, f: usize| {
        let (st, w, len) = s1[a];
        let mut s = 0.0;
        let mut p = idx;
        for (k, wk) in w.iter().enumerate().take(len) {
            p[a] = st + k;
            s += wk * at(p, f);
        }
        s * c1
    };
    let d2 = |a: usize, b: usize, f: usize| {
        if a == b {
            let (st, w, len) = d2_stencil(idx[a], n);
            let mut s = 0.0;
            let mut p = idx;
            for (k, wk) in w.iter().enumerate().take(len) {
                p[a] = st + k;
                s += wk * at(p, f);
            }
            s * c2
        } else {
            let (sa, wa, la) = s1[a];
            let (sb, wb, lb) = s1[b];
            let mut s = 0.0;
            let mut p = idx;
            for (i, wi) in wa.iter().enumerate().take(la) {
                if *wi == 0.0 {
                    continue;
                }
                p[a] = sa + i;
                for (j, wj) in wb.iter().enumerate().take(lb) {
                    if *wj == 0.0 {
                        continue;
                    }
                    p[b] = sb + j;
                    s += wi * wj * at(p, f);
                }
            }
            s * c1 * c1
        }
    };
    let mut df = [[0.0; 3]; Z4C_FIELDS];
    for (f, row) in df.iter_mut().enumerate() {
        for (a, v) in row.iter_mut().enumerate() {
            *v = d1(a, f);
        }
    }
    let mut d = Z4cDerivs::default();
    let mut dat = [[0.0; 6]; 3];
    for k in 0..3 {
        d.dchi[k] = df[Z_CHI][k];
        d.dkhat[k] = df[Z_KHAT][k];
        d.dtheta[k] = df[Z_THETA][k];
        d.dalpha[k] = df[Z_ALPHA][k];
        for c in 0..6 {
            d.dgt[k][c] = df[Z_GT + c][k];
            dat[k][c] = df[Z_AT + c][k];
        }
        for i in 0..3 {
            d.dgam[k][i] = df[Z_GAM + i][k];
            d.dbeta[k][i] = df[Z_BETA + i][k];
        }
        for l in k..3 {
            let set = |arr: &mut [f64; 9], v: f64| {
                arr[k * 3 + l] = v;
                arr[l * 3 + k] = v;
            };
            set(&mut d.ddchi, d2(k, l, Z_CHI));
            set(&mut d.ddalpha, d2(k, l, Z_ALPHA));
            for c in 0..6 {
                let v = d2(k, l, Z_GT + c);
                d.ddgt[k * 3 + l][c] = v;
                d.ddgt[l * 3 + k][c] = v;
            }
            for i in 0..3 {
                let v = d2(k, l, Z_BETA + i);
                d.ddbeta[k * 3 + l][i] = v;
                d.ddbeta[l * 3 + k][i] = v;
            }
        }
    }
    let mut adv = [0.0; Z4C_FIELDS];
    if beta.iter().any(|v| *v != 0.0) {
        for (f, a) in adv.iter_mut().enumerate() {
            *a = beta[0] * df[f][0] + beta[1] * df[f][1] + beta[2] * df[f][2];
        }
    }
    (d, dat, adv)
}

/// The constraint-preserving boundary right-hand side at one point at coordinate position `x`
/// (relative to the grid centre): `bulk` is [`crate::z4c::z4c_rhs`] at the point (from the same
/// one-sided derivatives), `adv` the advection β^k∂_k u used in it. Returns the right-hand side
/// with K̂, Ã_ij, Θ and Γ̃^i replaced by the conditions of this module; the other fields keep the
/// bulk values.
pub fn cp_rhs(
    u: &[f64; Z4C_FIELDS],
    d: &Z4cDerivs,
    dat: &[[f64; 6]; 3],
    adv: &[f64; Z4C_FIELDS],
    bulk: &[f64; Z4C_FIELDS],
    x: [f64; 3],
    p: &Z4cParams,
) -> [f64; Z4C_FIELDS] {
    let mut out = *bulk;
    let chi = u[Z_CHI].max(CHI_FLOOR);
    let mut gt = [0.0; 6];
    let mut at = [0.0; 6];
    gt.copy_from_slice(&u[Z_GT..Z_GT + 6]);
    at.copy_from_slice(&u[Z_AT..Z_AT + 6]);
    let (khat, theta, alpha) = (u[Z_KHAT], u[Z_THETA], u[Z_ALPHA]);
    let gam = [u[Z_GAM], u[Z_GAM + 1], u[Z_GAM + 2]];
    let beta = [u[Z_BETA], u[Z_BETA + 1], u[Z_BETA + 2]];
    let ktr = khat + 2.0 * theta;
    let gi = inverse(&gt);
    let (gm, gim, am) = (full(&gt), full(&gi), full(&at));
    let dgm = [full(&d.dgt[0]), full(&d.dgt[1]), full(&d.dgt[2])];
    let g = |i: usize, j: usize| gm[3 * i + j];
    let ginv = |i: usize, j: usize| gim[3 * i + j];
    let a = |i: usize, j: usize| am[3 * i + j];
    let dg = |k: usize, i: usize, j: usize| dgm[k][3 * i + j];
    let ddg = |k: usize, l: usize, i: usize, j: usize| d.ddgt[k * 3 + l][sym6(i, j)];
    let del = |i: usize, j: usize| if i == j { 1.0 } else { 0.0 };

    // normal: s_i ∝ x_i/r, unit with γ^ij = χγ̃^ij; s^i = γ^ij s_j
    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
    let xh = [x[0] / r, x[1] / r, x[2] / r];
    let mut nn = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            nn += chi * ginv(i, j) * xh[i] * xh[j];
        }
    }
    let nn = nn.sqrt();
    let s_lo = [xh[0] / nn, xh[1] / nn, xh[2] / nn];
    let s_up: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| chi * ginv(i, j) * s_lo[j]).sum());
    // q^i_j = δ^i_j − s^i s_j, q_ij = γ_ij − s_i s_j, q^ij = γ^ij − s^i s^j
    let qm = |i: usize, j: usize| del(i, j) - s_up[i] * s_lo[j];
    let q_lo = |i: usize, j: usize| g(i, j) / chi - s_lo[i] * s_lo[j];
    let q_up = |i: usize, j: usize| chi * ginv(i, j) - s_up[i] * s_up[j];
    let ds = |v: &[f64; 3]| s_up[0] * v[0] + s_up[1] * v[1] + s_up[2] * v[2];

    // conformal Christoffels Γ̃^k_ij (first index up), Γ̃_kij (lowered), Γ̃^i_d
    let mut cl = [[[0.0; 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                cl[k][i][j] = 0.5 * (dg(i, k, j) + dg(j, k, i) - dg(k, i, j));
            }
        }
    }
    let mut cu = [[[0.0; 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                cu[k][i][j] = (0..3).map(|l| ginv(k, l) * cl[l][i][j]).sum();
            }
        }
    }
    let gam_d: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| (0..3).map(|k| ginv(j, k) * cu[i][j][k]).sum::<f64>()).sum());
    // ∂_m Γ̃^i_d with Γ̃^i_d = γ̃^il γ̃^jk Γ̃_ljk and ∂_m γ̃^ab = −γ̃^ac γ̃^bd ∂_m γ̃_cd
    let dginv = |m: usize, a: usize, b: usize| -> f64 {
        let mut s = 0.0;
        for c in 0..3 {
            for e in 0..3 {
                s -= ginv(a, c) * ginv(b, e) * dg(m, c, e);
            }
        }
        s
    };
    let mut dgam_d = [[0.0; 3]; 3];
    for m in 0..3 {
        let dgi: [[f64; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|b| dginv(m, a, b)));
        for i in 0..3 {
            let mut s = 0.0;
            for l in 0..3 {
                for j in 0..3 {
                    for k in 0..3 {
                        let dcl = 0.5 * (ddg(m, j, l, k) + ddg(m, k, l, j) - ddg(m, l, j, k));
                        s += dgi[i][l] * ginv(j, k) * cl[l][j][k] + ginv(i, l) * dgi[j][k] * cl[l][j][k] + ginv(i, l) * ginv(j, k) * dcl;
                    }
                }
            }
            dgam_d[m][i] = s;
        }
    }
    // Z^i = Γ̃^i − Γ̃^i_d, ∂_m Z^i, Z_i = γ̃_ij Z^j
    let z_up: [f64; 3] = std::array::from_fn(|i| gam[i] - gam_d[i]);
    let dz: [[f64; 3]; 3] = std::array::from_fn(|m| std::array::from_fn(|i| d.dgam[m][i] - dgam_d[m][i]));
    let z_lo: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| g(i, j) * z_up[j]).sum());
    // physical Christoffels and D_iD_jα
    let dchi = d.dchi;
    let mut ddal = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = d.ddalpha[i * 3 + j];
            for k in 0..3 {
                let up: f64 = (0..3).map(|l| ginv(k, l) * dchi[l]).sum();
                let cp = cu[k][i][j] - (del(k, i) * dchi[j] + del(k, j) * dchi[i] - g(i, j) * up) / (2.0 * chi);
                s -= cp * d.dalpha[k];
            }
            ddal[i][j] = s;
        }
    }
    // D̃_kÃ_ij
    let mut da = [[[0.0; 3]; 3]; 3];
    for k in 0..3 {
        for i in 0..3 {
            for j in 0..3 {
                let mut s = dat[k][sym6(i, j)];
                for l in 0..3 {
                    s -= cu[l][k][i] * a(l, j) + cu[l][k][j] * a(i, l);
                }
                da[k][i][j] = s;
            }
        }
    }
    let dlnchi = [dchi[0] / chi, dchi[1] / chi, dchi[2] / chi];
    let dkt: [f64; 3] = std::array::from_fn(|k| 2.0 * d.dkhat[k] + d.dtheta[k]);

    // ---- Θ and K̂ ----
    out[Z_THETA] = -alpha * ds(&d.dtheta) + adv[Z_THETA];
    let lapse_speed = if p.harmonic { alpha } else { (2.0 * alpha).sqrt() };
    let mut lap_q = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            lap_q += q_up(i, j) * ddal[i][j];
        }
    }
    out[Z_KHAT] = -lapse_speed * (ds(&d.dkhat) + khat / r) - lap_q + adv[Z_KHAT];

    // ---- Γ̃^i ----
    let c = if p.driver_unit { 1.0 } else { 0.75 };
    let eta = p.eta;
    let (mut b_dgs, mut bb_ddbs, mut b_db_dbs, mut b_dbs) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..3 {
        for k in 0..3 {
            b_dgs += beta[i] * s_lo[k] * d.dgam[i][k];
            b_dbs += beta[i] * s_lo[k] * d.dbeta[i][k];
            for j in 0..3 {
                bb_ddbs += beta[i] * beta[j] * s_lo[k] * d.ddbeta[i * 3 + j][k];
                b_db_dbs += beta[i] * d.dbeta[i][j] * s_lo[k] * d.dbeta[j][k];
            }
        }
    }
    let gam_s = eta * b_dgs + eta / c * (bb_ddbs + b_db_dbs) - eta * eta / c * b_dbs;
    // ∂̃^A f = q^A_m γ̃^mn ∂_n f: the operator P^an = q^a_m γ̃^mn
    let pq: [[f64; 3]; 3] = std::array::from_fn(|a| std::array::from_fn(|nn| (0..3).map(|m| qm(a, m) * ginv(m, nn)).sum()));
    // q^j_m γ̃^mn (for ∂̃^B∂_B)
    let mut v_a = [0.0; 3];
    let vt = c.sqrt();
    for (aa, v) in v_a.iter_mut().enumerate() {
        let (mut ds_g, mut dt_gs, mut t1, mut t2, mut t3, mut t4, mut adv_a) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        for k in 0..3 {
            ds_g += qm(aa, k) * ds(&[d.dgam[0][k], d.dgam[1][k], d.dgam[2][k]]);
            adv_a += qm(aa, k) * adv[Z_GAM + k];
            for nn in 0..3 {
                for j in 0..3 {
                    // ∂̃^B∂_Bβ^A = q^A_k q^j_m γ̃^mn ∂_n∂_jβ^k = q^A_k pq[j][n] ∂_n∂_jβ^k
                    t1 += qm(aa, k) * pq[j][nn] * d.ddbeta[nn * 3 + j][k];
                }
            }
        }
        for nn in 0..3 {
            let mut gs = 0.0;
            for l in 0..3 {
                gs += s_lo[l] * d.dgam[nn][l];
            }
            dt_gs += pq[aa][nn] * gs;
            t4 += pq[aa][nn] * dkt[nn];
            for j in 0..3 {
                for k in 0..3 {
                    let w = d.ddbeta[nn * 3 + j][k];
                    t2 += pq[aa][nn] * s_up[j] * s_lo[k] * w;
                    t3 += pq[aa][nn] * qm(j, k) * w;
                }
            }
        }
        *v = -vt * (ds_g - dt_gs) + t1 + 4.0 / 3.0 * t2 + t3 / 3.0 - 2.0 / 3.0 * alpha * t4 + adv_a;
    }
    for i in 0..3 {
        out[Z_GAM + i] = s_up[i] * gam_s + v_a[i];
    }

    // ---- Ã_ij ----
    // D̃^iÃ_ik and D̃^i(ln χ)Ã_ik (free index k down)
    let w: [f64; 3] = std::array::from_fn(|k| (0..3).map(|i| (0..3).map(|j| ginv(i, j) * da[j][i][k]).sum::<f64>()).sum());
    let la: [f64; 3] = std::array::from_fn(|k| (0..3).map(|i| (0..3).map(|j| ginv(i, j) * dlnchi[j] * a(i, k)).sum::<f64>()).sum());
    let mut ds_zs = 0.0; // s_i ∂_s Z^i
    let mut div_qz = 0.0; // q^j_i ∂_j Z^i
    for i in 0..3 {
        for j in 0..3 {
            ds_zs += s_lo[i] * s_up[j] * dz[j][i];
            div_qz += qm(j, i) * dz[j][i];
        }
    }
    let z_s: f64 = (0..3).map(|k| s_up[k] * z_lo[k]).sum();
    let delta_ss = -alpha * chi * (2.0 * ds(&w) - 2.0 / 3.0 * ds(&dkt) + 2.0 / 3.0 * chi * ds_zs - chi * div_qz / 3.0 - 3.0 * ds(&la) - p.kappa1 * z_s);
    // vector sector: y_k, projected v_a = q^k_a y_k
    let y: [f64; 3] = std::array::from_fn(|k| {
        let mut qdz = 0.0;
        for i in 0..3 {
            qdz += q_lo(k, i) * ds(&[dz[0][i], dz[1][i], dz[2][i]]);
        }
        w[k] - 2.0 / 3.0 * d.dkhat[k] - d.dtheta[k] / 3.0 - 1.5 * la[k] - 0.5 * p.kappa1 * z_lo[k] + 0.5 * chi * qdz
    });
    let v: [f64; 3] = std::array::from_fn(|aa| -alpha * chi * (0..3).map(|k| qm(k, aa) * y[k]).sum::<f64>());
    // tensor sector: the full condition T_ij, then its projected trace-free part minus the bulk's
    let a_s: [f64; 3] = std::array::from_fn(|i| (0..3).map(|k| a(i, k) * s_up[k]).sum());
    let ds_lnchi = ds(&dlnchi);
    let div_beta = d.dbeta[0][0] + d.dbeta[1][1] + d.dbeta[2][2];
    let mut diff = [[0.0; 3]; 3];
    for (cc, &(i, j)) in SYM6.iter().enumerate() {
        let t1 = ds(&[da[0][i][j], da[1][i][j], da[2][i][j]]);
        let t2: f64 = 0.5 * (0..3).map(|k| s_up[k] * (da[i][j][k] + da[j][i][k])).sum::<f64>();
        let t3 = 0.25 * (a_s[i] * dlnchi[j] + a_s[j] * dlnchi[i]);
        let t4 = 0.5 * a(i, j) * ds_lnchi;
        let t5: f64 = (0..3).map(|k| (0..3).map(|l| ginv(k, l) * a(k, i) * a(l, j)).sum::<f64>()).sum();
        let t6 = 2.0 / 3.0 * a(i, j) * ktr;
        let lie: f64 = adv[Z_AT + cc] + (0..3).map(|k| a(i, k) * d.dbeta[j][k] + a(j, k) * d.dbeta[i][k]).sum::<f64>() - 2.0 / 3.0 * a(i, j) * div_beta;
        let t = -alpha * (t1 - t2 + t3 - t4 + t5 - t6) - chi * ddal[i][j] + lie;
        diff[i][j] = t - bulk[Z_AT + cc];
        diff[j][i] = diff[i][j];
    }
    let mut tr_q = 0.0;
    for k in 0..3 {
        for l in 0..3 {
            tr_q += q_up(k, l) * diff[k][l];
        }
    }
    for (cc, &(i, j)) in SYM6.iter().enumerate() {
        let mut pd = 0.0;
        for k in 0..3 {
            for l in 0..3 {
                pd += qm(k, i) * qm(l, j) * diff[k][l];
            }
        }
        pd -= 0.5 * q_lo(i, j) * tr_q;
        let delta = s_lo[i] * s_lo[j] * delta_ss - 0.5 * q_lo(i, j) * delta_ss + s_lo[i] * v[j] + s_lo[j] * v[i] + pd;
        out[Z_AT + cc] = bulk[Z_AT + cc] + delta;
    }
    out
}

/// Lagrange weights (degree 4) for the ghost one and two cells outside the surface, from the surface
/// and the next four points inward.
const GHOST_W: [[f64; 5]; 2] = [[5.0, -10.0, 10.0, -5.0, 1.0], [15.0, -40.0, 45.0, -24.0, 5.0]];

/// Set the first `nf` values per point of `a` (n³ points, `stride` values each) on the two outer layers
/// of the grid by extrapolation along the axes from the layers 2..6 inside: x first (for y, z in the
/// surface's range), then y (all x), then z (all x and y), so that edges and corners extrapolate
/// already-filled values. Linear in `a`, so applied to right-hand sides it keeps the ghosts the
/// extrapolation of the evolved values through any Runge–Kutta step.
pub fn extrapolate_ghosts(a: &mut [f64], n: usize, stride: usize, nf: usize) {
    assert!(n >= 11, "the extrapolation needs n ≥ 11");
    let idx = |p: [usize; 3]| ((p[0] * n + p[1]) * n + p[2]) * stride;
    for axis in 0..3 {
        // the other two axes: the surface's range for axes still to come, everything for those done
        let range = |ax: usize| if ax < axis { 0..n } else { 2..n - 2 };
        let (o1, o2) = match axis {
            0 => (1, 2),
            1 => (0, 2),
            _ => (0, 1),
        };
        for i1 in range(o1) {
            for i2 in range(o2) {
                let at = |k: usize| {
                    let mut p = [0; 3];
                    p[axis] = k;
                    p[o1] = i1;
                    p[o2] = i2;
                    idx(p)
                };
                for (g, w) in GHOST_W.iter().enumerate() {
                    // low side: ghost 1 − g from 2..6; high side: ghost n − 2 + g from n − 3 down
                    let (lo, hi) = (at(1 - g), at(n - 2 + g));
                    for f in 0..nf {
                        let mut sl = 0.0;
                        let mut sh = 0.0;
                        for (k, wk) in w.iter().enumerate() {
                            sl += wk * a[at(2 + k) + f];
                            sh += wk * a[at(n - 3 - k) + f];
                        }
                        a[lo + f] = sl;
                        a[hi + f] = sh;
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The band stencils are exact for polynomials of degree 4 (first) and 5 (second, one-sided).
    #[test]
    fn band_stencils_are_exact_on_polynomials() {
        let n = 9;
        let h = 0.3;
        let f = |x: f64| 1.0 - 2.0 * x + 0.5 * x * x - 0.3 * x * x * x + 0.1 * x.powi(4);
        let df = |x: f64| -2.0 + x - 0.9 * x * x + 0.4 * x * x * x;
        let ddf = |x: f64| 1.0 - 1.8 * x + 1.2 * x * x;
        for i in 0..n {
            let (st, w, len) = d1_stencil(i, n);
            let s: f64 = (0..len).map(|k| w[k] * f((st + k) as f64 * h)).sum::<f64>() / (12.0 * h);
            assert!((s - df(i as f64 * h)).abs() < 1e-10, "d1 at {i}: {s} vs {}", df(i as f64 * h));
            let (st, w, len) = d2_stencil(i, n);
            let s: f64 = (0..len).map(|k| w[k] * f((st + k) as f64 * h)).sum::<f64>() / (12.0 * h * h);
            assert!((s - ddf(i as f64 * h)).abs() < 1e-9, "d2 at {i}: {s} vs {}", ddf(i as f64 * h));
        }
    }

    /// The ghost extrapolation reproduces a polynomial of degree 4 in each variable on every ghost point,
    /// faces, edges and corners.
    #[test]
    fn ghost_extrapolation_is_exact_on_polynomials() {
        let n = 13;
        let f = |x: f64, y: f64, z: f64| 1.0 + x - 0.5 * y * y + 0.1 * z.powi(3) * x - 0.02 * (x * y).powi(2) + 0.003 * z.powi(4);
        let mut a = vec![0.0; n * n * n * 2];
        let mut exact = a.clone();
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let p = ((ix * n + iy) * n + iz) * 2;
                    let v = f(ix as f64, iy as f64, iz as f64);
                    exact[p] = v;
                    exact[p + 1] = 7.0;
                    let ghost = [ix, iy, iz].iter().any(|&i| i < 2 || i > n - 3);
                    a[p] = if ghost { 1e3 } else { v };
                    a[p + 1] = 7.0;
                }
            }
        }
        extrapolate_ghosts(&mut a, n, 2, 1);
        for (p, (x, e)) in a.iter().zip(&exact).enumerate() {
            assert!((x - e).abs() < 1e-8 * e.abs().max(1.0), "value {p}: {x} vs {e}");
        }
    }
}
