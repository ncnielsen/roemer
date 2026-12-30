//! The ultra-relativistic perfect fluid p = ρ/3 (radiation) on a periodic grid.
//!
//! As in Ning, Zeng, Cai & Wang 2026 (Letter arXiv:2612.13329, Supplemental Material Eqs. S4–S13; companion
//! arXiv:2612.13345, Eqs. 7–12 and Appendix A): the fluid has no rest-mass density, its Eulerian projections are
//! E = (ρ + p)W² − p, S_i = (ρ + p)W² v_i, S_ij = (ρ + p)W² v_i v_j + p γ_ij (S5), and the densitized conserved
//! variables U = (Ẽ, S̃_i) = √γ (E, S_i) obey ∂_τ U + ∂_j F^j = Q (S7) with
//! ```text
//!   F^j_E  = Ẽ (α v^j − β^j) + α √γ p v^j,          F^j_Si = S̃_i (α v^j − β^j) + α √γ p δ_i^j      (S8)
//!   Q_E    = α √γ S^ij K_ij − √γ S^i ∂_i α,
//!   Q_Si   = −Ẽ ∂_i α + S̃_j ∂_i β^j + ½ α √γ S^jk ∂_i γ_jk                                      (S9)
//! ```
//! The recovery of the primitive variables is analytic (S10–S11, companion A1–A3 with ω = 1/3): with E = Ẽ/√γ,
//! S_i = S̃_i/√γ and S² = γ^ij S_i S_j, ρ = √(4E² − 3S²) − E, v^i = γ^ij S_j/(E + p). (The companion's A3 for ω = 1/3,
//! [√((2/3)²E² + (4/3)(E² − S²)) − (2/3)E]/(2/3), is the same expression.) A state with S² ≥ E² (faster than light;
//! never reached in the tests) has S² replaced by (1 − 10⁻¹²)E² in the recovery and its velocity scaled to match;
//! the conserved variables are left as they are.
//!
//! Discretization (S12–S13, companion Appendix A.2): the primitive variables (ρ, v^i) are reconstructed to the faces
//! component by component with WENO-Z5 — ideal weights d = (1/10, 6/10, 3/10), Jiang–Shu smoothness indicators β_r,
//! τ₅ = |β₀ − β₂|, weights ŵ_r = d_r (1 + (τ₅/(β_r + ε))^p) with p = 2 and ε = 10⁻¹² (the papers' values; the
//! Valencia fluid's `wenoz` uses p = 1, ε = 10⁻⁴⁰) — the right state by reflecting the stencil; χ, γ̃_ij, α and β^i
//! are interpolated to the face with (−u₋₁ + 7u₀ + 7u₁ − u₂)/12 (consistent with the flux difference; see [`midpoint4`]); the HLLE flux
//! F̂ = [s₊F_L − s₋F_R + s₊s₋(U_R − U_L)]/(s₊ − s₋) with s₋ ≤ 0 ≤ s₊ bounding the relativistic acoustic speeds
//! (c_s = 1/√3) of both states. A reconstructed state with ρ ≤ 0 or v² ≥ 1 falls back to its cell's value (first
//! order; not reached in the tests). The update is −(F̂_{i+½} − F̂_{i−½})/Δx summed over the axes plus Q, whose
//! derivatives are fourth-order centred differences. No Kreiss–Oliger dissipation acts on the fluid.
//!
//! The conserved variables live at the grid points of the spacetime (the faces half-way between), on a periodic
//! cube. The functions here are written as the GPU kernels (`cosmology.cu` in the GPU crate) repeat them, operation
//! for operation.

#![allow(clippy::needless_range_loop)] // index loops written as the GPU kernels are

use crate::spacetime::matter::{Matter, MatterDerivs, MatterPoint, StressEnergy};
use crate::spacetime::z4c::{det, inverse, sym6, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GT, Z_KHAT, Z_THETA};
use crate::spacetime::z4c_grid::at_least;

/// Sound speed squared of radiation, c_s² = ω = 1/3.
pub const CS2: f64 = 1.0 / 3.0;
/// The fluid's evolved fields: Ẽ, S̃_x, S̃_y, S̃_z.
pub const RAD_FIELDS: usize = 4;
/// WENO-Z5's ε (S12).
pub const WENO_EPS: f64 = 1e-12;

/// The primitive state at a point: ρ, v^i (contravariant Eulerian velocity).
pub type RadPrim = [f64; 4];

/// The recovery (S10–S11): densitized (Ẽ, S̃_i), the inverse metric γ^ij and √γ → (ρ, v^x, v^y, v^z).
pub fn con2prim(u: &[f64], gi: &[f64; 6], sqrtg: f64) -> RadPrim {
    let e = u[0] / sqrtg;
    let s = [u[1] / sqrtg, u[2] / sqrtg, u[3] / sqrtg];
    let mut s_up = [0.0; 3];
    for i in 0..3 {
        s_up[i] = gi[sym6(i, 0)] * s[0] + gi[sym6(i, 1)] * s[1] + gi[sym6(i, 2)] * s[2];
    }
    let s2 = s_up[0] * s[0] + s_up[1] * s[1] + s_up[2] * s[2];
    let smax = (1.0 - 1e-12) * (e * e);
    let (s2c, scale) = if s2 > smax { (smax, (smax / s2).sqrt()) } else { (s2, 1.0) };
    let rho = (4.0 * (e * e) - 3.0 * s2c).sqrt() - e;
    let p = rho * CS2;
    let w = scale / (e + p);
    [rho, s_up[0] * w, s_up[1] * w, s_up[2] * w]
}

/// The physical metric from χ and γ̃_ij: (γ_ij, γ^ij, √γ).
pub fn metric(chi: f64, gt: &[f64; 6]) -> ([f64; 6], [f64; 6], f64) {
    let mut g = [0.0; 6];
    for c in 0..6 {
        g[c] = gt[c] / chi;
    }
    (g, inverse(&g), det(&g).sqrt())
}

/// The densitized conserved state of primitive `q` with the metric (γ_ij, √γ): (Ẽ, S̃_i), and v_i v^i.
pub fn prim2con(q: &RadPrim, g: &[f64; 6], sqrtg: f64) -> ([f64; 4], f64) {
    let mut v_lo = [0.0; 3];
    for i in 0..3 {
        v_lo[i] = g[sym6(i, 0)] * q[1] + g[sym6(i, 1)] * q[2] + g[sym6(i, 2)] * q[3];
    }
    let vsq = v_lo[0] * q[1] + v_lo[1] * q[2] + v_lo[2] * q[3];
    let p = q[0] * CS2;
    let hw2 = (q[0] + p) / (1.0 - vsq);
    let e = hw2 - p;
    ([sqrtg * e, sqrtg * (hw2 * v_lo[0]), sqrtg * (hw2 * v_lo[1]), sqrtg * (hw2 * v_lo[2])], vsq)
}

/// The radiation fluid's stress-energy at a point (S5): from the densitized fields, γ_ij, γ^ij and √γ.
pub fn stress_energy(u: &[f64], g: &[f64; 6], gi: &[f64; 6], sqrtg: f64) -> StressEnergy {
    let q = con2prim(u, gi, sqrtg);
    let p = q[0] * CS2;
    let e = u[0] / sqrtg;
    let s = [u[1] / sqrtg, u[2] / sqrtg, u[3] / sqrtg];
    let mut v_lo = [0.0; 3];
    for i in 0..3 {
        v_lo[i] = g[sym6(i, 0)] * q[1] + g[sym6(i, 1)] * q[2] + g[sym6(i, 2)] * q[3];
    }
    let mut s_ij = [0.0; 6];
    for (c, &(i, j)) in crate::spacetime::z4c::SYM6.iter().enumerate() {
        s_ij[c] = s[i] * v_lo[j] + p * g[c];
    }
    let sv = s[0] * q[1] + s[1] * q[2] + s[2] * q[3];
    StressEnergy { rho: e, s_i: s, s_ij, s: sv + 3.0 * p }
}

/// The radiation fluid as a [`Matter`] model on a [`crate::spacetime::z4c_grid::Z4cGrid`]: four fields (Ẽ, S̃_i) after the
/// Z4c fields, sourcing gravity through their stress-energy. Its own right-hand side here is zero: the fluxes need
/// the neighbours' reconstructed states, so [`fluid_rhs`] supplies the fluid's time derivative (the cosmological
/// evolver, [`crate::spacetime::cosmology::CosmoEvolver`], writes it over these zeros).
#[derive(Debug, Clone, Copy, Default)]
pub struct Radiation;

impl Matter for Radiation {
    fn name(&self) -> &str {
        "radiation"
    }
    fn field_names(&self) -> &[&'static str] {
        &["e_tilde", "s_tilde_x", "s_tilde_y", "s_tilde_z"]
    }
    fn stress_energy(&self, p: &MatterPoint, _: &MatterDerivs) -> StressEnergy {
        let gi = inverse(&p.gamma);
        stress_energy(p.fields, &p.gamma, &gi, det(&p.gamma).sqrt())
    }
    fn rhs(&self, _p: &MatterPoint, _d: &MatterDerivs, out: &mut [f64]) {
        out.iter_mut().for_each(|v| *v = 0.0);
    }
}

/// WENO-Z5 (S12, p = 2, ε = 10⁻¹²): the value at the right face of cell f[2] from f[0..5].
pub fn weno_z5(f: [f64; 5]) -> f64 {
    let (fm2, fm1, f0, fp1, fp2) = (f[0], f[1], f[2], f[3], f[4]);
    let p0 = (2.0 * fm2 - 7.0 * fm1 + 11.0 * f0) / 6.0;
    let p1 = (-fm1 + 5.0 * f0 + 2.0 * fp1) / 6.0;
    let p2 = (2.0 * f0 + 5.0 * fp1 - fp2) / 6.0;
    let (t0, s0) = (fm2 - 2.0 * fm1 + f0, fm2 - 4.0 * fm1 + 3.0 * f0);
    let (t1, s1) = (fm1 - 2.0 * f0 + fp1, fm1 - fp1);
    let (t2, s2) = (f0 - 2.0 * fp1 + fp2, 3.0 * f0 - 4.0 * fp1 + fp2);
    let b0 = 13.0 / 12.0 * (t0 * t0) + 0.25 * (s0 * s0);
    let b1 = 13.0 / 12.0 * (t1 * t1) + 0.25 * (s1 * s1);
    let b2 = 13.0 / 12.0 * (t2 * t2) + 0.25 * (s2 * s2);
    let tau = (b0 - b2).abs();
    let (r0, r1, r2) = (tau / (b0 + WENO_EPS), tau / (b1 + WENO_EPS), tau / (b2 + WENO_EPS));
    let a0 = 0.1 * (1.0 + r0 * r0);
    let a1 = 0.6 * (1.0 + r1 * r1);
    let a2 = 0.3 * (1.0 + r2 * r2);
    (a0 * p0 + a1 * p1 + a2 * p2) / (a0 + a1 + a2)
}

/// The face value half-way between u[1] and u[2] of u[0..4] in the sense of the conservative (Shu–Osher) flux
/// difference, as WENO reconstructs the fluid: (−u₋₁ + 7u₀ + 7u₁ − u₂)/12, whose difference over Δx is the fourth-order
/// centred derivative. (The point-value midpoint (−1, 9, 9, −1)/16 made the fluid–gravity coupling second order:
/// test K4.)
#[inline]
pub fn midpoint4(u: [f64; 4]) -> f64 {
    (-u[0] + 7.0 * u[1] + 7.0 * u[2] - u[3]) / 12.0
}

/// The geometry a face needs: χ, γ̃_ij (6), α, β^i (3), interpolated to the face.
pub const FACE_GEOM: usize = 11;

/// The flux, the conserved state and the acoustic speeds (λ₋, λ₊) along `a` of primitive `q` at a face with metric
/// (γ_ij, γ^ij, √γ), lapse and shift.
fn side(q: &RadPrim, a: usize, g: &[f64; 6], gi: &[f64; 6], sqrtg: f64, alpha: f64, beta: &[f64; 3]) -> ([f64; 4], [f64; 4], f64, f64) {
    let (u, vsq) = prim2con(q, g, sqrtg);
    let p = q[0] * CS2;
    let va = q[1 + a];
    let adv = alpha * va - beta[a];
    let ap = alpha * sqrtg * p;
    let mut f = [u[0] * adv + ap * va, u[1] * adv, u[2] * adv, u[3] * adv];
    f[1 + a] += ap;
    let gaa = gi[sym6(a, a)];
    let disc = (1.0 - vsq) * (gaa * (1.0 - vsq * CS2) - va * va * (1.0 - CS2));
    let sq = CS2.sqrt() * disc.max(0.0).sqrt();
    let fac = alpha / (1.0 - vsq * CS2);
    let lp = fac * (va * (1.0 - CS2) + sq) - beta[a];
    let lm = fac * (va * (1.0 - CS2) - sq) - beta[a];
    (f, u, lm, lp)
}

/// Whether a reconstructed primitive state is physical: ρ > 0 and v² < 1 with the face metric.
fn physical(q: &RadPrim, g: &[f64; 6]) -> bool {
    let mut vsq = 0.0;
    for i in 0..3 {
        vsq += (g[sym6(i, 0)] * q[1] + g[sym6(i, 1)] * q[2] + g[sym6(i, 2)] * q[3]) * q[1 + i];
    }
    q[0] > 0.0 && vsq < 1.0
}

/// The HLLE flux at the face between cells s[2] and s[3] along `a`: `s` the primitive states of the six cells
/// around the face (three on each side), `geom` the face geometry ([`FACE_GEOM`] values).
pub fn face_flux(s: &[RadPrim; 6], a: usize, geom: &[f64; FACE_GEOM]) -> [f64; 4] {
    let mut gt = [0.0; 6];
    gt.copy_from_slice(&geom[1..7]);
    let (g, gi, sqrtg) = metric(geom[0], &gt);
    let (alpha, beta) = (geom[7], [geom[8], geom[9], geom[10]]);
    let mut ql = [0.0; 4];
    let mut qr = [0.0; 4];
    for c in 0..4 {
        ql[c] = weno_z5([s[0][c], s[1][c], s[2][c], s[3][c], s[4][c]]);
        qr[c] = weno_z5([s[5][c], s[4][c], s[3][c], s[2][c], s[1][c]]);
    }
    if !physical(&ql, &g) {
        ql = s[2];
    }
    if !physical(&qr, &g) {
        qr = s[3];
    }
    let (fl, ul, lml, lpl) = side(&ql, a, &g, &gi, sqrtg, alpha, &beta);
    let (fr, ur, lmr, lpr) = side(&qr, a, &g, &gi, sqrtg, alpha, &beta);
    let sp = 0.0f64.max(lpl.max(lpr));
    let sm = 0.0f64.min(lml.min(lmr));
    let mut out = [0.0; 4];
    for c in 0..4 {
        out[c] = (sp * fl[c] - sm * fr[c] + sp * sm * (ur[c] - ul[c])) / (sp - sm);
    }
    out
}

/// The geometric source Q (S9) at a point: `z` the 22 Z4c fields there, `dz[k][f]` = ∂_k of field f (only χ, γ̃,
/// α, β are read), `u` the densitized fluid fields, `q` the primitive state.
pub fn source(z: &[f64], dz: &[[f64; 22]; 3], u: &[f64], q: &RadPrim) -> [f64; 4] {
    let chi = z[Z_CHI];
    let mut gt = [0.0; 6];
    gt.copy_from_slice(&z[Z_GT..Z_GT + 6]);
    let (g, gi, sqrtg) = metric(chi, &gt);
    let ktr = z[Z_KHAT] + 2.0 * z[Z_THETA];
    let mut k = [0.0; 6];
    for c in 0..6 {
        k[c] = z[Z_AT + c] / chi + g[c] * ktr / 3.0;
    }
    let alpha = z[Z_ALPHA];
    let p = q[0] * CS2;
    let s = [u[1] / sqrtg, u[2] / sqrtg, u[3] / sqrtg];
    let mut s_up = [0.0; 3];
    for i in 0..3 {
        s_up[i] = gi[sym6(i, 0)] * s[0] + gi[sym6(i, 1)] * s[1] + gi[sym6(i, 2)] * s[2];
    }
    // S^ij = S^i v^j + p γ^ij
    let mut sk = 0.0;
    let mut sup = [0.0; 6];
    for i in 0..3 {
        for j in 0..3 {
            let v = s_up[i] * q[1 + j] + p * gi[sym6(i, j)];
            sk += v * k[sym6(i, j)];
            if i <= j {
                sup[sym6(i, j)] = v;
            }
        }
    }
    let mut sda = 0.0;
    for i in 0..3 {
        sda += s_up[i] * dz[i][Z_ALPHA];
    }
    let mut out = [alpha * sqrtg * sk - sqrtg * sda, 0.0, 0.0, 0.0];
    for i in 0..3 {
        // ∂_i γ_jk = ∂_i γ̃_jk/χ − γ̃_jk ∂_i χ/χ²
        let mut sdg = 0.0;
        for j in 0..3 {
            for l in 0..3 {
                let c = sym6(j, l);
                let dg = dz[i][Z_GT + c] / chi - z[Z_GT + c] * dz[i][Z_CHI] / (chi * chi);
                sdg += sup[c] * dg;
            }
        }
        let mut sdb = 0.0;
        for j in 0..3 {
            sdb += u[1 + j] * dz[i][Z_BETA + j];
        }
        out[1 + i] = -u[0] * dz[i][Z_ALPHA] + sdb + 0.5 * alpha * sqrtg * sdg;
    }
    out
}

/// Data on a periodic box of `dims` points, `stride` values per point, the point index `(ix·ny + iy)·nz + iz`.
#[derive(Clone, Copy, Debug)]
pub struct PeriodicLayout {
    pub dims: [usize; 3],
    pub h: f64,
}

impl PeriodicLayout {
    #[inline]
    pub fn index(&self, ix: usize, iy: usize, iz: usize) -> usize {
        (ix * self.dims[1] + iy) * self.dims[2] + iz
    }
    /// The point `k` steps from point `p` (given as indices) along `axis`, wrapping.
    #[inline]
    pub fn shifted(&self, i: [usize; 3], axis: usize, k: isize) -> usize {
        let mut j = i;
        j[axis] = (i[axis] as isize + k).rem_euclid(self.dims[axis] as isize) as usize;
        self.index(j[0], j[1], j[2])
    }
    pub fn points(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2]
    }
    #[inline]
    pub fn coords(&self, p: usize) -> [usize; 3] {
        let [_, ny, nz] = self.dims;
        [p / (ny * nz), (p / nz) % ny, p % nz]
    }
}

/// The fluid's right-hand side on a periodic box: `geom` holds the 22 Z4c fields of every point (`gs` values per
/// point, the Z4c fields first), `fluid` the densitized fluid fields (`fs` values per point from offset `fo`). Writes
/// −Σ_a (F̂_{a,i+½} − F̂_{a,i−½})/Δx + Q into `out` (`os` values per point from offset `oo`), overwriting what is
/// there. χ is taken no smaller than `chi_floor`, at the points and on the faces. Returns the primitive states (ρ, v^i) of every point.
#[allow(clippy::too_many_arguments)]
pub fn fluid_rhs(lay: &PeriodicLayout, geom: &[f64], gs: usize, fluid: &[f64], fs: usize, fo: usize, out: &mut [f64], os: usize, oo: usize, chi_floor: f64) -> Vec<RadPrim> {
    use rayon::prelude::*;
    let npts = lay.points();
    let h = lay.h;
    // the primitive states
    let prims: Vec<RadPrim> = (0..npts)
        .into_par_iter()
        .map(|p| {
            let z = &geom[p * gs..p * gs + 22];
            let mut gt = [0.0; 6];
            gt.copy_from_slice(&z[Z_GT..Z_GT + 6]);
            let (_, gi, sqrtg) = metric(at_least(z[Z_CHI], chi_floor), &gt);
            con2prim(&fluid[p * fs + fo..p * fs + fo + 4], &gi, sqrtg)
        })
        .collect();
    // face fluxes: faces[a][p] is the face between p and its neighbour +1 along a
    const GEOM_FIELDS: [usize; FACE_GEOM] = [Z_CHI, Z_GT, Z_GT + 1, Z_GT + 2, Z_GT + 3, Z_GT + 4, Z_GT + 5, Z_ALPHA, Z_BETA, Z_BETA + 1, Z_BETA + 2];
    let faces: Vec<Vec<[f64; 4]>> = (0..3)
        .map(|a| {
            (0..npts)
                .into_par_iter()
                .map(|p| {
                    let i = lay.coords(p);
                    let s: [RadPrim; 6] = std::array::from_fn(|k| prims[lay.shifted(i, a, k as isize - 2)]);
                    let nb: [usize; 4] = std::array::from_fn(|k| lay.shifted(i, a, k as isize - 1));
                    let mut fg: [f64; FACE_GEOM] = std::array::from_fn(|c| midpoint4(std::array::from_fn(|k| geom[nb[k] * gs + GEOM_FIELDS[c]])));
                    fg[0] = at_least(fg[0], chi_floor);
                    face_flux(&s, a, &fg)
                })
                .collect()
        })
        .collect();
    let rows: Vec<[f64; 4]> = (0..npts)
        .into_par_iter()
        .map(|p| {
            let i = lay.coords(p);
            let mut z: [f64; 22] = geom[p * gs..p * gs + 22].try_into().expect("22 fields");
            z[Z_CHI] = at_least(z[Z_CHI], chi_floor);
            let mut dz = [[0.0; 22]; 3];
            for k in 0..3 {
                let at = |s: isize, f: usize| geom[lay.shifted(i, k, s) * gs + f];
                for f in [Z_CHI, Z_GT, Z_GT + 1, Z_GT + 2, Z_GT + 3, Z_GT + 4, Z_GT + 5, Z_ALPHA, Z_BETA, Z_BETA + 1, Z_BETA + 2] {
                    dz[k][f] = (-at(2, f) + 8.0 * at(1, f) - 8.0 * at(-1, f) + at(-2, f)) / (12.0 * h);
                }
            }
            let u = &fluid[p * fs + fo..p * fs + fo + 4];
            let q = source(&z, &dz, u, &prims[p]);
            let mut r = [0.0; 4];
            for c in 0..4 {
                let mut div = 0.0;
                for a in 0..3 {
                    div += (faces[a][p][c] - faces[a][lay.shifted(i, a, -1)][c]) / h;
                }
                r[c] = q[c] - div;
            }
            r
        })
        .collect();
    for (p, r) in rows.iter().enumerate() {
        out[p * os + oo..p * os + oo + 4].copy_from_slice(r);
    }
    prims
}
