//! Higher-order numerics for the relativistic fluid: the reconstruction of the primitive variables to
//! the cell faces, the Riemann solver at a face, and a positivity-preserving limiter of the face fluxes. Shared by
//! the one-level fluid ([`crate::hydro::fluid3d::Fluid3d`]) and the cell-centred fluid of refined runs
//! ([`crate::hydro::fluid_cells::CellFluid`]); the GPU kernels (`fluid.cu`) repeat every function here with the same
//! operations in the same order.
//!
//! **Reconstruction** ([`Reconstruction`]), component by component on (ρ, v^i, p), from the six cells around a face
//! (three on each side):
//! - `mc`, the default: linear with the monotonized-central limiter (van Leer 1977), second order; two cells on
//!   each side.
//! - `wenoz`: fifth-order WENO-Z of Borges, Carmona, Costa & Don 2008 (J. Comput. Phys. 227, 3191), as written out
//!   by Mignone, Tzeferacos & Bodo 2010 (J. Comput. Phys. 229, 5896, arXiv:1001.2832, eqs. 33–35): the three
//!   third-order candidates, the Jiang–Shu smoothness indicators, the global indicator τ₅ = |β₀ − β₂|, weights
//!   α_k = d_k (1 + τ₅/(β_k + ε)) with d = (1/10, 3/5, 3/10) and ε = 10⁻⁴⁰.
//! - `ppm`: the piecewise parabolic method of Colella & Woodward 1984 (J. Comput. Phys. 54, 174) as given for
//!   relativistic hydrodynamics by Mignone, Plewa & Bodo 2005 (ApJS 160, 199, arXiv:astro-ph/0505200, appendix B)
//!   on a uniform grid: the fourth-order interface value from the limited slopes (B2–B6), flattening at strong
//!   shocks (B12–B18, with β_max = 0.85, β_min = 0.75, Z_max = 0.75, Z_min = 0.25 of Miller & Colella 2002), then
//!   the monotonicity constraints (B9–B11). Simplified as Athena++ and others do for multidimensional flows: no
//!   contact steepening (which Mignone et al. also use only in one dimension), no multidimensional limiter (B8) or
//!   artificial viscosity (B19), and the flattening coefficient of each cell is its own one-dimensional χ̃ along
//!   the axis (B14 takes the minimum over the neighbours along every axis), so that the stencil stays three cells.
//! - `mp5`: the fifth-order monotonicity-preserving scheme of Suresh & Huynh 1997 (J. Comput. Phys. 136, 83), as
//!   written out by Mignone et al. 2010 (eqs. 36–41, α = 4), the reconstruction of WhiskyTHC (Radice, Rezzolla &
//!   Galeazzi 2014, Class. Quantum Grav. 31, 075012).
//!
//! A reconstructed state with ρ ≤ 0 or p ≤ 0 falls back to the cell's value (first order), as before; for the
//! higher-order schemes also a state faster than light (v_i v^i ≥ 1 with the face's metric), as Mignone, Plewa &
//! Bodo do for PPM.
//!
//! **Riemann solver** ([`Riemann`]): `hlle` (the default; Harten, Lax & van Leer 1983, Einfeldt 1988, with the
//! curved-space characteristic speeds), or `hllc`, the relativistic HLLC solver of Mignone & Bodo 2005 (MNRAS 364,
//! 126, arXiv:astro-ph/0506414, eqs. 9–18), which restores the contact wave that HLLE smears. In the curved
//! spacetime it is solved, as Kiuchi et al. 2022 (Phys. Rev. D 106, 124041, arXiv:2205.04487, sec. III.B–C) and
//! White, Stone & Gammie 2016 (ApJS 225, 22) do, in the frame of the Eulerian observer with the face's unit normal
//! n_j = δ^a_j/√γ^aa: there the equations are those of special relativity, with the normal velocity v_n = v^a/√γ^aa,
//! the normal momentum S_n = γ^aj S_j/√γ^aa, the total energy E = τ + D, and the face moving with the interface
//! velocity β^a/(α√γ^aa) (Kiuchi et al. eq. 3.62); the coordinate flux is √γ α √γ^aa (F − v_face U) of the state
//! of the Riemann fan at the face. The wave speeds are Davis's estimates, the HLLE ones. Written covariantly
//! (S*_j = [S_j(λ − v_n) + (p* − p) n_j]/(λ − λ*)), the transverse momentum needs no explicit tetrad.
//!
//! **Positivity** (`positivity = true`): the limiter of Hu, Adams & Shu 2013 (J. Comput. Phys. 242, 169) for the
//! rest-mass density, in the form WhiskyTHC uses it in general relativity (Radice, Rezzolla & Galeazzi 2014, sec.
//! 3.2.3): at every face the flux is θF + (1 − θ)F^LF, F^LF the first-order Lax–Friedrichs flux of the two cells
//! with the largest of their characteristic speeds, and θ ∈ [0, 1] the largest value for which both half-updates
//! D_i − 2λF^D and D_{i+1} + 2λF^D (λ = Δt/Δx of the Euler stage) stay at or above 10⁻¹³ D of their cell; θ = 0
//! where even the Lax–Friedrichs flux does not reach that. As in WhiskyTHC the one-dimensional form is used in
//! three dimensions (their "α_i = 1"). Every stage of the TVD Runge–Kutta scheme is a convex combination of such
//! Euler steps, so in one dimension the conserved density D = √γ ρW stays positive through a step, at star surfaces
//! and in the atmosphere, without the floor having to act. In three dimensions each of a cell's six faces may take up
//! to half of its D, three times D in all, so there the limiter only reduces negative densities (WhiskyTHC: "to a
//! reasonable extent"); the floor still acts where it does not suffice.
//!
//! **The metric at a face** ([`FaceMetric`]): the mean of the two cells' α, β^i and γ_ij, the cubic through four
//! cells ([`Valencia::four_point`]), or cubics through the grid's points.

#![allow(clippy::needless_range_loop)] // index loops over the five variables, written as the GPU kernels are

use crate::hydro::fluid3d::{lower, Cons5, Metric, Prim5, Valencia, SYM};

/// How the primitive variables are reconstructed to the faces (`[fluid] reconstruction`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Reconstruction {
    /// Linear, monotonized-central limiter (second order; the default).
    #[default]
    Mc,
    /// WENO-Z, fifth order.
    WenoZ,
    /// The piecewise parabolic method.
    Ppm,
    /// Monotonicity-preserving, fifth order.
    Mp5,
}

impl Reconstruction {
    /// The run-file name.
    pub fn name(self) -> &'static str {
        match self {
            Self::Mc => "mc",
            Self::WenoZ => "wenoz",
            Self::Ppm => "ppm",
            Self::Mp5 => "mp5",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        [Self::Mc, Self::WenoZ, Self::Ppm, Self::Mp5].into_iter().find(|r| r.name() == s)
    }

    /// The code the GPU kernels take (`fluid.cu`'s `REC_` values).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn code(self) -> i32 {
        match self {
            Self::Mc => 0,
            Self::WenoZ => 1,
            Self::Ppm => 2,
            Self::Mp5 => 3,
        }
    }
}

/// The approximate Riemann solver at a face (`[fluid] riemann`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Riemann {
    /// HLLE (the default).
    #[default]
    Hlle,
    /// Relativistic HLLC (Mignone & Bodo 2005).
    Hllc,
}

impl Riemann {
    pub fn name(self) -> &'static str {
        match self {
            Self::Hlle => "hlle",
            Self::Hllc => "hllc",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        [Self::Hlle, Self::Hllc].into_iter().find(|r| r.name() == s)
    }

    /// The code the GPU kernels take.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn code(self) -> i32 {
        match self {
            Self::Hlle => 0,
            Self::Hllc => 1,
        }
    }
}

/// How the metric at a face is made from the cells' (`[fluid] face_metric`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FaceMetric {
    /// The mean of the two cells at the face (second order; the default).
    #[default]
    Mean,
    /// From the four cells about the face along its axis (fourth order in the cells' values where the metric is smooth). On
    /// the processor and without a magnetic field only ([`crate::hydro::fluid_options::FluidOptions::processor_only`]).
    FourPoint,
    /// A candidate improvement: straight from the grid's points by cubics, and not at the faces only: in the cells too (values
    /// and derivatives), and the stress-energy back to the points likewise (`crate::hydro::points_to_cells`). On one level,
    /// where the cells sit on the points ([`crate::hydro::fluid3d::Fluid3d`]), the same as [`FaceMetric::FourPoint`]. On
    /// the processor and without a magnetic field only; the neutrinos' own fluxes keep their mean of two cells.
    FromPoints,
}

impl FaceMetric {
    /// The run-file name.
    pub fn name(self) -> &'static str {
        match self {
            Self::Mean => "mean",
            Self::FourPoint => "four_point",
            Self::FromPoints => "from_points",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        [Self::Mean, Self::FourPoint, Self::FromPoints].into_iter().find(|r| r.name() == s)
    }
}

/// The fluid's numerical scheme at the faces. The default: MC reconstruction, the HLLE solver, no positivity
/// limiter, the metric at a face the mean of its two cells'.
#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub struct FluidScheme {
    pub reconstruction: Reconstruction,
    pub riemann: Riemann,
    /// The positivity-preserving flux limiter for the rest-mass density.
    pub positivity: bool,
    /// The metric at the faces.
    pub face_metric: FaceMetric,
}

/// Written by hand, as [`crate::hydro::fluid3d::Atmosphere`]'s: `face_metric` is printed only when it is not the default.
impl std::fmt::Debug for FluidScheme {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut d = f.debug_struct("FluidScheme");
        d.field("reconstruction", &self.reconstruction).field("riemann", &self.riemann).field("positivity", &self.positivity);
        if self.face_metric != FaceMetric::default() {
            d.field("face_metric", &self.face_metric);
        }
        d.finish()
    }
}

impl FluidScheme {
    /// Ghost cells a refined box needs inside its edges: 2 for MC (its stencil), 4 for the others (their stencil
    /// is 3; a box's active cells must start on a parent cell's edge, two fine cells per parent cell).
    pub fn ghost(&self) -> usize {
        if self.reconstruction == Reconstruction::Mc { 2 } else { 4 }
    }

    /// Whether this is the default scheme.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
}

/// MC-limited slope of three consecutive values.
pub(crate) fn mc(a: f64, b: f64, c: f64) -> f64 {
    let (dl, dr) = (b - a, c - b);
    if dl * dr <= 0.0 { 0.0 } else { dl.signum() * (2.0 * dl.abs()).min(2.0 * dr.abs()).min(0.5 * (dl + dr).abs()) }
}

fn minmod(a: f64, b: f64) -> f64 {
    if a > 0.0 && b > 0.0 {
        a.min(b)
    } else if a < 0.0 && b < 0.0 {
        a.max(b)
    } else {
        0.0
    }
}

fn minmod4(a: f64, b: f64, c: f64, d: f64) -> f64 {
    if a > 0.0 && b > 0.0 && c > 0.0 && d > 0.0 {
        a.min(b).min(c).min(d)
    } else if a < 0.0 && b < 0.0 && c < 0.0 && d < 0.0 {
        a.max(b).max(c).max(d)
    } else {
        0.0
    }
}

/// WENO-Z: the value at the right face of cell f[2] from f[0..5] (Mignone et al. 2010, eqs. 33–35).
pub(crate) fn weno_z(f: [f64; 5]) -> f64 {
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
    let eps = 1e-40;
    let a0 = 0.1 * (1.0 + tau / (b0 + eps));
    let a1 = 0.6 * (1.0 + tau / (b1 + eps));
    let a2 = 0.3 * (1.0 + tau / (b2 + eps));
    (a0 * p0 + a1 * p1 + a2 * p2) / (a0 + a1 + a2)
}

/// MP5: the value at the right face of cell f[2] from f[0..5] (Mignone et al. 2010, eqs. 36–41).
pub(crate) fn mp5(f: [f64; 5]) -> f64 {
    let (fm2, fm1, f0, fp1, fp2) = (f[0], f[1], f[2], f[3], f[4]);
    let alpha = 4.0;
    let v = (2.0 * fm2 - 13.0 * fm1 + 47.0 * f0 + 27.0 * fp1 - 3.0 * fp2) / 60.0;
    let f_mp = f0 + minmod(fp1 - f0, alpha * (f0 - fm1));
    if (v - f0) * (v - f_mp) < 0.0 {
        return v;
    }
    let dm1 = fm2 - 2.0 * fm1 + f0;
    let d0 = fm1 - 2.0 * f0 + fp1;
    let d1 = f0 - 2.0 * fp1 + fp2;
    let dp = minmod4(4.0 * d0 - d1, 4.0 * d1 - d0, d0, d1);
    let dm = minmod4(4.0 * d0 - dm1, 4.0 * dm1 - d0, d0, dm1);
    let f_ul = f0 + alpha * (f0 - fm1);
    let f_md = 0.5 * (f0 + fp1) - 0.5 * dp;
    let f_lc = f0 + 0.5 * (f0 - fm1) + 4.0 / 3.0 * dm;
    let f_min = f0.min(fp1).min(f_md).max(f0.min(f_ul).min(f_lc));
    let f_max = f0.max(fp1).max(f_md).min(f0.max(f_ul).max(f_lc));
    v + minmod(f_min - v, f_max - v)
}

/// PPM's flattening coefficient χ of a cell from the pressures p[0..5] around it (the cell p[2]) and its and the
/// next cell's normal velocity (Mignone, Plewa & Bodo 2005, eqs. B15–B18; Miller & Colella's constants).
#[allow(clippy::manual_clamp)] // min/max as the kernel's fmin/fmax (a NaN gives the bound, clamp would keep it)
pub(crate) fn ppm_flattening(p: [f64; 5], v0: f64, vp1: f64) -> f64 {
    let w = (p[4] - p[0]).abs();
    let dp = (p[3] - p[1]).abs();
    let beta = if w > 0.0 { dp / w } else { 0.0 };
    let chi_min = ((0.85 - beta) / (0.85 - 0.75)).min(1.0).max(0.0);
    if vp1 < v0 {
        let z = dp / p[1].min(p[3]);
        chi_min.max(((0.75 - z) / (0.75 - 0.25)).max(0.0).min(1.0))
    } else {
        1.0
    }
}

/// PPM: the values at the left and right faces of cell f[2] from f[0..5], flattened with `chi` (Mignone, Plewa &
/// Bodo 2005, eqs. B2–B7 on a uniform grid, B12–B13, then B9–B11).
pub(crate) fn ppm(f: [f64; 5], chi: f64) -> (f64, f64) {
    let (fm2, fm1, f0, fp1, fp2) = (f[0], f[1], f[2], f[3], f[4]);
    let dm1 = mc(fm2, fm1, f0);
    let d0 = mc(fm1, f0, fp1);
    let d1 = mc(f0, fp1, fp2);
    let mut qm = 0.5 * (fm1 + f0) - (d0 - dm1) / 6.0;
    let mut qp = 0.5 * (f0 + fp1) - (d1 - d0) / 6.0;
    qm = chi * qm + (1.0 - chi) * f0;
    qp = chi * qp + (1.0 - chi) * f0;
    if (qp - f0) * (f0 - qm) <= 0.0 {
        return (f0, f0);
    }
    let dq = qp - qm;
    let m6 = dq * (f0 - 0.5 * (qp + qm));
    let d2 = dq * dq / 6.0;
    if m6 > d2 {
        qm = 3.0 * f0 - 2.0 * qp;
    } else if m6 < -d2 {
        qp = 3.0 * f0 - 2.0 * qm;
    }
    (qm, qp)
}

/// The left and right states at the face between cells s[2] and s[3] (s: the cells three on each side; MC uses
/// s[1..5] only) along `axis`.
pub(crate) fn reconstruct(rec: Reconstruction, s: &[Prim5; 6], axis: usize) -> (Prim5, Prim5) {
    let mut l = [0.0; 5];
    let mut r = [0.0; 5];
    match rec {
        Reconstruction::Mc => {
            for v in 0..5 {
                l[v] = s[2][v] + 0.5 * mc(s[1][v], s[2][v], s[3][v]);
                r[v] = s[3][v] - 0.5 * mc(s[2][v], s[3][v], s[4][v]);
            }
        }
        Reconstruction::WenoZ | Reconstruction::Mp5 => {
            let one = if rec == Reconstruction::WenoZ { weno_z } else { mp5 };
            for v in 0..5 {
                l[v] = one([s[0][v], s[1][v], s[2][v], s[3][v], s[4][v]]);
                r[v] = one([s[5][v], s[4][v], s[3][v], s[2][v], s[1][v]]);
            }
        }
        Reconstruction::Ppm => {
            let ax = 1 + axis;
            let chi_l = ppm_flattening([s[0][4], s[1][4], s[2][4], s[3][4], s[4][4]], s[2][ax], s[3][ax]);
            let chi_r = ppm_flattening([s[1][4], s[2][4], s[3][4], s[4][4], s[5][4]], s[3][ax], s[4][ax]);
            for v in 0..5 {
                l[v] = ppm([s[0][v], s[1][v], s[2][v], s[3][v], s[4][v]], chi_l).1;
                r[v] = ppm([s[1][v], s[2][v], s[3][v], s[4][v], s[5][v]], chi_r).0;
            }
        }
    }
    (l, r)
}

/// Whether the primitive state is slower than light in the metric `m` (v_i v^i < 1).
pub(crate) fn subluminal(m: &Metric, q: &Prim5) -> bool {
    let v = [q[1], q[2], q[3]];
    let vl = lower(&m.g, v);
    let mut v2 = 0.0;
    for i in 0..3 {
        v2 += v[i] * vl[i];
    }
    v2 < 1.0
}

impl Valencia<'_> {
    /// The HLLE flux between the states `l` and `r` at a face with the metric `m`, normal to axis `a`.
    pub(crate) fn hlle(&self, m: &Metric, l: &Prim5, r: &Prim5, a: usize) -> Cons5 {
        let (fl, lml, lpl) = self.flux(m, l, a);
        let (fr, lmr, lpr) = self.right().flux(m, r, a);
        let (sl, sr) = (lml.min(lmr).min(0.0), lpl.max(lpr).max(0.0));
        let (ul, ur) = (self.to_cons(m, l), self.right().to_cons(m, r));
        std::array::from_fn(|v| if sr - sl > 0.0 { (sr * fl[v] - sl * fr[v] + sl * sr * (ur[v] - ul[v])) / (sr - sl) } else { 0.0 })
    }

    /// One side of the HLLC problem in the face's Eulerian frame: the conserved (D, S_j, E = τ + D) and their
    /// normal fluxes, undensitized, with v_n, S_n and p.
    fn hllc_side(&self, m: &Metric, q: &Prim5, a: usize, sqa: f64) -> ([f64; 5], [f64; 5], f64, f64) {
        let u = self.to_cons(m, q);
        let d = u[0] / m.sqrtg;
        let s = [u[1] / m.sqrtg, u[2] / m.sqrtg, u[3] / m.sqrtg];
        let e = u[4] / m.sqrtg + d;
        let vn = q[1 + a] / sqa;
        let mut sn = 0.0;
        for j in 0..3 {
            sn += m.gi[SYM[a][j]] * s[j];
        }
        sn /= sqa;
        let mut f = [d * vn, s[0] * vn, s[1] * vn, s[2] * vn, sn];
        f[1 + a] += q[4] / sqa;
        ([d, s[0], s[1], s[2], e], f, vn, sn)
    }

    /// The relativistic HLLC flux (Mignone & Bodo 2005) between `l` and `r` at a face with the metric `m`, normal
    /// to axis `a`, solved in the face's Eulerian frame (see the module's notes).
    pub(crate) fn hllc(&self, m: &Metric, l: &Prim5, r: &Prim5, a: usize) -> Cons5 {
        let (fl, lml, lpl) = self.flux(m, l, a);
        let (fr, lmr, lpr) = self.right().flux(m, r, a);
        let (sl, sr) = (lml.min(lmr), lpl.max(lpr));
        if sl >= 0.0 {
            return fl;
        }
        if sr <= 0.0 {
            return fr;
        }
        let sqa = m.gi[SYM[a][a]].sqrt();
        let an = m.alpha * sqa;
        let vface = m.beta[a] / an;
        let lam_l = (sl + m.beta[a]) / an;
        let lam_r = (sr + m.beta[a]) / an;
        let (ul, gl, vnl, snl) = self.hllc_side(m, l, a, sqa);
        let (ur, gr, vnr, snr) = self.right().hllc_side(m, r, a, sqa);
        let (pl, pr) = (l[4], r[4]);
        let (fml, fmr) = (snl * vnl + pl, snr * vnr + pr);
        let dl = lam_r - lam_l;
        let e_hll = (lam_r * ur[4] - lam_l * ul[4] + gl[4] - gr[4]) / dl;
        let m_hll = (lam_r * snr - lam_l * snl + fml - fmr) / dl;
        let fe_hll = (lam_r * gl[4] - lam_l * gr[4] + lam_r * lam_l * (ur[4] - ul[4])) / dl;
        let fm_hll = (lam_r * fml - lam_l * fmr + lam_r * lam_l * (snr - snl)) / dl;
        // F_E λ² − (E + F_m) λ + m = 0, the root with the minus sign (written so that F_E → 0 is regular)
        let b = e_hll + fm_hll;
        let disc = b * b - 4.0 * fe_hll * m_hll;
        let lc = 2.0 * m_hll / (b + disc.max(0.0).sqrt());
        let ps = -lc * fe_hll + fm_hll;
        let (lam, u, g, vn, p) = if vface <= lc { (lam_l, ul, gl, vnl, pl) } else { (lam_r, ur, gr, vnr, pr) };
        let den = lam - lc;
        let w = lam - vn;
        let mut us = [0.0; 5];
        us[0] = u[0] * w / den;
        for j in 0..3 {
            let mut t = u[1 + j] * w;
            if j == a {
                t += (ps - p) / sqa;
            }
            us[1 + j] = t / den;
        }
        us[4] = (u[4] * w + ps * lc - p * vn) / den;
        let mut gs = [0.0; 5];
        for k in 0..5 {
            gs[k] = g[k] + lam * (us[k] - u[k]) - vface * us[k];
        }
        let c = m.sqrtg * an;
        [c * gs[0], c * gs[1], c * gs[2], c * gs[3], c * (gs[4] - gs[0])]
    }

    /// The positivity limiter at a face (Hu, Adams & Shu 2013 in WhiskyTHC's form): the flux `f` blended with the
    /// Lax–Friedrichs flux of the cell values `qb`, `qc` (conserved `ub`, `uc`, densitized) so that both cells'
    /// half-updates of D by 2λ = 2Δt/Δx stay positive.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn limit_positivity(&self, m: &Metric, qb: &Prim5, qc: &Prim5, ub: &Cons5, uc: &Cons5, a: usize, lambda: f64, f: Cons5) -> Cons5 {
        let (fb, lmb, lpb) = self.flux(m, qb, a);
        let (fc, lmc, lpc) = self.right().flux(m, qc, a);
        let amax = lmb.abs().max(lpb.abs()).max(lmc.abs()).max(lpc.abs());
        let mut flf = [0.0; 5];
        for v in 0..5 {
            flf[v] = 0.5 * (fb[v] + fc[v] - amax * (uc[v] - ub[v]));
        }
        let lam2 = 2.0 * lambda;
        let theta = |lo: f64, hi: f64, eps: f64| -> f64 {
            if hi >= eps {
                1.0
            } else if lo < eps {
                0.0
            } else {
                (lo - eps) / (lo - hi)
            }
        };
        let tb = theta(ub[0] - lam2 * flf[0], ub[0] - lam2 * f[0], 1e-13 * ub[0]);
        let tc = theta(uc[0] + lam2 * flf[0], uc[0] + lam2 * f[0], 1e-13 * uc[0]);
        let th = tb.min(tc);
        if th < 1.0 {
            let mut out = [0.0; 5];
            for v in 0..5 {
                out[v] = th * f[v] + (1.0 - th) * flf[v];
            }
            out
        } else {
            f
        }
    }

    /// The flux through the face between cells s[2] and s[3] (the cells three on each side, `ub` and `uc` the
    /// conserved variables of s[2] and s[3], `m_b` and `m_c` their metric) along `axis`, by `scheme`; `lambda` = Δt/Δx
    /// of the stage (the positivity limiter's). With the default scheme the MC–HLLE operations.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn face_flux(&self, scheme: &FluidScheme, mf: &Metric, s: &[Prim5; 6], ub: &Cons5, uc: &Cons5, axis: usize, lambda: f64) -> Cons5 {
        self.face_flux_ye(scheme, mf, s, None, ub, uc, axis, lambda).0
    }

    /// [`Valencia::face_flux`], and whether the flux was set to zero (not finite): the same operations.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn face_flux_zeroed(&self, scheme: &FluidScheme, mf: &Metric, s: &[Prim5; 6], ub: &Cons5, uc: &Cons5, axis: usize, lambda: f64) -> (Cons5, bool) {
        let (f, _, zeroed) = self.face_flux_ye(scheme, mf, s, None, ub, uc, axis, lambda);
        (f, zeroed)
    }

    /// [`Valencia::face_flux`] with the electron fractions and temperatures (y = ln T) of the six cells, `ys` = (Y_e,
    /// ln T) (a tabulated EOS): both reconstructed as the density is, each side's state with its own Y_e and T (its
    /// pressure the reconstructed one, ε and the sound speed from the table at (ρ, T, Y_e)), and the flux of D Y_e is
    /// the flux of D times the upwind face value of Y_e, F_{DY_e} = F_D Y_e^{L or R} (by the sign of F_D): the
    /// consistent advection of a passive mass fraction (Plewa & Müller 1999, A&A 342, 179, sec. 2), which keeps a
    /// uniform Y_e uniform and the sum of D Y_e conserved (with refluxing, across levels too). Without `ys` the flux
    /// without Y_e, and 0. The third value: whether the flux was set to zero (not finite; then the flux
    /// of D Y_e is zero too).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn face_flux_ye(&self, scheme: &FluidScheme, mf: &Metric, s: &[Prim5; 6], ys: Option<(&[f64; 6], &[f64; 6])>, ub: &Cons5, uc: &Cons5, axis: usize, lambda: f64) -> (Cons5, f64, bool) {
        let (l, r) = reconstruct(scheme.reconstruction, s, axis);
        let ((yl, yr), (tl, tr)) = match ys {
            Some((y, t)) => (reconstruct_scalar(scheme.reconstruction, s, y, axis), reconstruct_scalar(scheme.reconstruction, s, t, axis)),
            None => ((0.0, 0.0), (0.0, 0.0)),
        };
        let lin = scheme.reconstruction == Reconstruction::Mc;
        let lok = l[0] > 0.0 && l[4] > 0.0 && (lin || subluminal(mf, &l));
        let rok = r[0] > 0.0 && r[4] > 0.0 && (lin || subluminal(mf, &r));
        let l = if lok { l } else { s[2] };
        let r = if rok { r } else { s[3] };
        let v = match ys {
            Some((y, t)) => {
                let (yl, tl) = if lok { (yl, tl) } else { (y[2], t[2]) };
                let (yr, tr) = if rok { (yr, tr) } else { (y[3], t[3]) };
                self.with_state(yl, tl, yr, tr)
            }
            None => *self,
        };
        let f = match scheme.riemann {
            Riemann::Hlle => v.hlle(mf, &l, &r, axis),
            Riemann::Hllc => v.hllc(mf, &l, &r, axis),
        };
        let f = if scheme.positivity {
            let vc = match ys {
                Some((y, t)) => self.with_state(y[2], t[2], y[3], t[3]),
                None => *self,
            };
            vc.limit_positivity(mf, &s[2], &s[3], ub, uc, axis, lambda, f)
        } else {
            f
        };
        // A face state faster than light in the face's metric (a cell value subluminal at its own centre can be
        // superluminal in the metric averaged to the face next to a young black hole, where √γ changes by a factor
        // of several from cell to cell) has no flux: W, D and every term are NaN. BAM sets "the numerical fluxes to
        // zero whenever the velocity becomes larger than the speed of light" (Thierfelder, Bernuzzi & Brügmann
        // 2011, Phys. Rev. D 84, 044012, sec. IV.D); so does this, for any flux that is not finite (and the flux of
        // D Y_e with it). A finite flux is unchanged.
        if !f.iter().all(|v| v.is_finite()) {
            return ([0.0; 5], 0.0, true);
        }
        let fy = if ys.is_some() { f[0] * if f[0] >= 0.0 { v.ye } else { v.ye_r } } else { 0.0 };
        (f, fy, false)
    }
}

/// The face values of a scalar (Y_e) carried with the cells `s` (`ys[k]` in cell k), reconstructed as the
/// density is: in the density's place of [`reconstruct`] (the PPM flattening still from the pressure and velocity).
pub(crate) fn reconstruct_scalar(rec: Reconstruction, s: &[Prim5; 6], ys: &[f64; 6], axis: usize) -> (f64, f64) {
    let t: [Prim5; 6] = std::array::from_fn(|k| {
        let mut q = s[k];
        q[0] = ys[k];
        q
    });
    let (l, r) = reconstruct(rec, &t, axis);
    (l[0], r[0])
}

#[cfg(test)]
mod tests;
