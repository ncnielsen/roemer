//! The staggered magnetic field on a block of cells (one box of a refinement tree, or a test domain): the curl of
//! the vector potential, the field at the cells, the fluxes of D, S_i, τ with the field, the electric fields at
//! the edges and the rates of A_i and Φ̃. The cell-centred fluid ([`crate::hydro::fluid_cells::CellFluid`]) and the tests'
//! periodic domains call the same functions.
//!
//! **Layout.** A block has `dims` cells per axis and dims + 1 vertices; every staggered quantity is stored on the
//! vertex lattice (index `(i (n_y + 1) + j)(n_z + 1) + k`), using the entries its staggering defines:
//! A_x at (cell i, vertex j, vertex k), A_y at (vertex, cell, vertex), A_z at (vertex, vertex, cell), Φ̃ at the
//! vertices; B̃^x at the x-faces (vertex i, cell j, cell k), B̃^y, B̃^z likewise (Etienne et al. 2015, Table 1).
//! The magnetic state is one vector [A_x | A_y | A_z | Φ̃] of 4 (dims + 1)³ values.
//!
//! **Active region.** The cells `lo..hi` per axis are updated, the rest are ghosts. The vertices `lo..=hi` (Φ̃)
//! and the edges with their vertex indices in `lo..=hi` and their cell index in `lo..hi` (A_i) are updated; the
//! faces of the active region's boundary thus belong to it, so a refined box evolves its boundary edges with its
//! own electric fields and the restriction hands them to the parent (see [`crate::hydro::fluid_tree`]).
//!
//! **Discrete operators** (Etienne et al. 2015, sec. 3.2–3.3):
//! - curl (eqs. 27–30, densitized: B̃^x = ∂_y A_z − ∂_z A_y by differences of neighbouring edges over h): the
//!   divergence of every cell, the sum of its six face values' differences, vanishes to round-off;
//! - the field at a cell centre, the mean of its two faces' values over √γ (as Gardiner & Stone 2005, J. Comput.
//!   Phys. 205, 509, and Mignone & Bodo 2006, MNRAS 368, 1040, eqs. 74–75): the primitive B^i of the recovery and
//!   of the reconstruction;
//! - at a face along a, the normal field is the face's own B̃^a/√γ (no reconstruction: it is continuous), the
//!   transverse components are reconstructed from the cells with the fluid's reconstruction;
//! - the electric field at an edge along c, with (a, b) the next two axes, by the HLL formula of eq. 33:
//!   E^c = [c₊ᵃc₊ᵇ E_LL + c₊ᵃc₋ᵇ E_LR + c₋ᵃc₊ᵇ E_RL + c₋ᵃc₋ᵇ E_RR]/[(c₊ᵃ + c₋ᵃ)(c₊ᵇ + c₋ᵇ)]
//!   \+ c₊ᵃc₋ᵃ/(c₊ᵃ + c₋ᵃ) (B̃ᵇ_R − B̃ᵇ_L) − c₊ᵇc₋ᵇ/(c₊ᵇ + c₋ᵇ) (B̃ᵃ_R − B̃ᵃ_L),
//!   with E_XY = −(v^a_XY B̃ᵇ_X − v^b_XY B̃ᵃ_Y): the velocities reconstructed to the a-faces (state X, the side
//!   along a), then along b (state Y); B̃ᵇ from the b-faces reconstructed along a, B̃ᵃ from the a-faces along b; the
//!   speeds c± the largest of the two neighbouring faces' ("we set them equal to the maximum over the two
//!   neighboring interface values for simplicity, as suggested in [Del Zanna et al. 2003]"). The velocity is the
//!   coordinate velocity v^i = α v^i_(n) − β^i with α and β averaged to the edge. The second reconstruction (along
//!   a face) and the reconstructions of B̃ use the fluid's reconstruction without PPM's flattening (which needs the
//!   pressure of cells, not of faces);
//! - ∂_t A_c = −E^c − ∂_c(αΦ − β^j A_j), the scalar at the vertices (A_j there the mean of the two edges along j),
//!   differenced between the edge's two vertices;
//! - ∂_t Φ̃ = −∂_j(α√γ γ^{jm} A_m) + ∂_j(β^j Φ̃) − ξαΦ̃ (eq. 34): the flux at the j-edges with A_m there the mean of
//!   the four neighbouring m-edges and the metric the mean of the edge's two vertices (eq. 35), differenced to the
//!   vertex; the shift term by the second-order one-sided differences on the upwind side (eqs. 36–38: D⁻ where
//!   β^m < 0, D⁺ otherwise).

#![allow(clippy::needless_range_loop)] // index loops over the axes, as the GPU kernels are written

use super::{Field3, VMetric};
use crate::hydro::fluid_cells::Coupling;
use crate::hydro::fluid3d::{Cons5, Metric, Prim5, Valencia, SYM};
use crate::hydro::fluid_cells::{Faces, FacesYe};
use crate::hydro::fluid_scheme::{mc, mp5, ppm, ppm_flattening, reconstruct, subluminal, weno_z, FluidScheme, Reconstruction};
use rayon::prelude::*;

/// What a face hands to the electric fields: the HLLE flux, the reconstructed Eulerian velocities on its two sides,
/// its speeds (c₊, c₋); with a tabulated EOS also the flux of D Y_e (F_D times the upwind face value of Y_e, as
/// [`Valencia::face_flux_ye`]).
#[derive(Clone, Copy, Default)]
pub(crate) struct FaceData {
    pub f: Cons5,
    pub fy: f64,
    pub vl: [f64; 3],
    pub vr: [f64; 3],
    pub cp: f64,
    pub cm: f64,
}

/// A block of cells with its metric (cells and vertices) and the scheme.
pub(crate) struct Block<'a> {
    /// Cells per axis.
    pub dims: [usize; 3],
    /// The active cells per axis, `lo..hi`.
    pub lo: [usize; 3],
    pub hi: [usize; 3],
    pub h: f64,
    pub cells: &'a [Metric],
    pub verts: &'a [VMetric],
    /// How a face's metric comes from them ([`Coupling`]).
    pub coupling: Coupling,
    pub scheme: FluidScheme,
    pub xi: f64,
}

/// The left and right values at the face between f[2] and f[3] of one quantity, by `rec`, with PPM's flattening
/// coefficients `chi` (1: none).
pub(crate) fn reconstruct_scalar(rec: Reconstruction, f: [f64; 6], chi: (f64, f64)) -> (f64, f64) {
    match rec {
        Reconstruction::Mc => (f[2] + 0.5 * mc(f[1], f[2], f[3]), f[3] - 0.5 * mc(f[2], f[3], f[4])),
        Reconstruction::WenoZ => (weno_z([f[0], f[1], f[2], f[3], f[4]]), weno_z([f[5], f[4], f[3], f[2], f[1]])),
        Reconstruction::Mp5 => (mp5([f[0], f[1], f[2], f[3], f[4]]), mp5([f[5], f[4], f[3], f[2], f[1]])),
        Reconstruction::Ppm => (ppm([f[0], f[1], f[2], f[3], f[4]], chi.0).1, ppm([f[1], f[2], f[3], f[4], f[5]], chi.1).0),
    }
}

/// PPM's flattening coefficients of the two cells at a face (as [`crate::hydro::fluid_scheme::reconstruct`] takes them).
fn chis(rec: Reconstruction, s: &[Prim5; 6], axis: usize) -> (f64, f64) {
    if rec != Reconstruction::Ppm {
        return (1.0, 1.0);
    }
    let ax = 1 + axis;
    (ppm_flattening([s[0][4], s[1][4], s[2][4], s[3][4], s[4][4]], s[2][ax], s[3][ax]), ppm_flattening([s[1][4], s[2][4], s[3][4], s[4][4], s[5][4]], s[3][ax], s[4][ax]))
}

impl Block<'_> {
    pub fn ncells(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2]
    }

    /// Vertices (and staggered entries) per component.
    pub fn nverts(&self) -> usize {
        (self.dims[0] + 1) * (self.dims[1] + 1) * (self.dims[2] + 1)
    }

    #[inline]
    pub fn cidx(&self, c: [usize; 3]) -> usize {
        (c[0] * self.dims[1] + c[1]) * self.dims[2] + c[2]
    }

    #[inline]
    pub fn vidx(&self, c: [usize; 3]) -> usize {
        (c[0] * (self.dims[1] + 1) + c[1]) * (self.dims[2] + 1) + c[2]
    }

    #[inline]
    fn cell_of(&self, p: usize) -> [usize; 3] {
        let (dy, dz) = (self.dims[1], self.dims[2]);
        [p / (dy * dz), (p / dz) % dy, p % dz]
    }

    #[inline]
    fn vert_of(&self, p: usize) -> [usize; 3] {
        let (dy, dz) = (self.dims[1] + 1, self.dims[2] + 1);
        [p / (dy * dz), (p / dz) % dy, p % dz]
    }

    /// The densitized field at the faces from the vector potential (the curl): entry `vidx` holds (B̃^x, B̃^y, B̃^z)
    /// of the x-, y- and z-faces with that index (zero where the face does not exist).
    pub fn face_fields(&self, mag: &[f64]) -> Vec<Field3> {
        let nv = self.nverts();
        let (ax, ay, az) = (&mag[0..nv], &mag[nv..2 * nv], &mag[2 * nv..3 * nv]);
        let d = self.dims;
        let h = self.h;
        (0..nv)
            .into_par_iter()
            .map(|p| {
                let c = self.vert_of(p);
                let mut b = [0.0; 3];
                let up = |c: [usize; 3], a: usize| {
                    let mut e = c;
                    e[a] += 1;
                    self.vidx(e)
                };
                // B̃^x at (vertex i, cell j, cell k) = (A_z(j+1) − A_z(j))/h − (A_y(k+1) − A_y(k))/h
                if c[1] < d[1] && c[2] < d[2] {
                    b[0] = (az[up(c, 1)] - az[p]) / h - (ay[up(c, 2)] - ay[p]) / h;
                }
                // B̃^y at (cell i, vertex j, cell k) = (A_x(k+1) − A_x(k))/h − (A_z(i+1) − A_z(i))/h
                if c[0] < d[0] && c[2] < d[2] {
                    b[1] = (ax[up(c, 2)] - ax[p]) / h - (az[up(c, 0)] - az[p]) / h;
                }
                // B̃^z at (cell i, cell j, vertex k) = (A_y(i+1) − A_y(i))/h − (A_x(j+1) − A_x(j))/h
                if c[0] < d[0] && c[1] < d[1] {
                    b[2] = (ay[up(c, 0)] - ay[p]) / h - (ax[up(c, 1)] - ax[p]) / h;
                }
                b
            })
            .collect()
    }

    /// The field B^i at every cell centre: the mean of its two faces' B̃^i over the cell's √γ.
    pub fn cell_fields(&self, bt: &[Field3]) -> Vec<Field3> {
        (0..self.ncells())
            .into_par_iter()
            .map(|p| {
                let c = self.cell_of(p);
                let s = self.cells[p].sqrtg;
                std::array::from_fn(|a| {
                    let mut e = c;
                    e[a] += 1;
                    0.5 * (bt[self.vidx(c)][a] + bt[self.vidx(e)][a]) / s
                })
            })
            .collect()
    }

    /// The discrete divergence ∂_i B̃^i of cell `c` (the sum of the differences of its opposite faces over h).
    pub fn divergence(&self, bt: &[Field3], c: [usize; 3]) -> f64 {
        let mut s = 0.0;
        for a in 0..3 {
            let mut e = c;
            e[a] += 1;
            s += (bt[self.vidx(e)][a] - bt[self.vidx(c)][a]) / self.h;
        }
        s
    }

    /// The stencil width of the reconstruction on each side of a face (3; MC uses 2).
    fn width(&self) -> usize {
        if self.scheme.reconstruction == Reconstruction::Mc { 2 } else { 3 }
    }

    /// The face data of every a-face the electric fields and the active cells need: the face index c[a] in lo..=hi,
    /// the transverse cell indices within `width` of the active cells. With a tabulated EOS (`ye`, `lt` the cells'
    /// Y_e and ln T; empty otherwise) both are reconstructed as the density is and each side's state carries its
    /// own, as the hydrodynamic [`Valencia::face_flux_ye`] does.
    #[allow(clippy::too_many_arguments)]
    fn faces_along(&self, val: &Valencia, a: usize, q: &[Prim5], bc: &[Field3], bt: &[Field3], u: &[Cons5], ye: &[f64], lt: &[f64], lambda: f64) -> Vec<FaceData> {
        let tab = !ye.is_empty();
        let w = self.width();
        let lin = self.scheme.reconstruction == Reconstruction::Mc;
        let rec = self.scheme.reconstruction;
        let stride = {
            let mut e = [0usize; 3];
            e[a] = 1;
            self.cidx(e)
        };
        (0..self.ncells())
            .into_par_iter()
            .map(|p| {
                let c = self.cell_of(p);
                let ok = (0..3).all(|t| if t == a { (self.lo[t]..=self.hi[t]).contains(&c[t]) } else { c[t] + w >= self.lo[t] && c[t] < self.hi[t] + w });
                if !ok {
                    return FaceData::default();
                }
                let idx: [usize; 6] = std::array::from_fn(|k| {
                    let k = if lin { k.clamp(1, 4) } else { k };
                    p + k * stride - 3 * stride
                });
                let st: [Prim5; 6] = std::array::from_fn(|k| q[idx[k]]);
                let sb: [Field3; 6] = std::array::from_fn(|k| bc[idx[k]]);
                let (bi, ci) = (idx[2], idx[3]);
                let (l, r) = reconstruct(rec, &st, a);
                let ch = chis(rec, &st, a);
                let mean = || Valencia::mean(&self.cells[bi], &self.cells[ci]);
                let mf = match self.coupling {
                    Coupling::Mean => mean(),
                    Coupling::FourthOrder => crate::hydro::points_to_cells::face(self.verts, self.dims.map(|d| d + 1), c, a).unwrap_or_else(mean),
                };
                let lok = l[0] > 0.0 && l[4] > 0.0 && (lin || subluminal(&mf, &l));
                let rok = r[0] > 0.0 && r[4] > 0.0 && (lin || subluminal(&mf, &r));
                let l = if lok { l } else { st[2] };
                let r = if rok { r } else { st[3] };
                let (v, vc) = if tab {
                    let ys: [f64; 6] = std::array::from_fn(|k| ye[idx[k]]);
                    let ts: [f64; 6] = std::array::from_fn(|k| lt[idx[k]]);
                    let (yl, yr) = crate::hydro::fluid_scheme::reconstruct_scalar(rec, &st, &ys, a);
                    let (tl, tr) = crate::hydro::fluid_scheme::reconstruct_scalar(rec, &st, &ts, a);
                    let (yl, tl) = if lok { (yl, tl) } else { (ys[2], ts[2]) };
                    let (yr, tr) = if rok { (yr, tr) } else { (ys[3], ts[3]) };
                    (val.with_state(yl, tl, yr, tr), val.with_state(ys[2], ts[2], ys[3], ts[3]))
                } else {
                    (*val, *val)
                };
                let bn = bt[self.vidx(c)][a] / mf.sqrtg;
                let mut fl = [0.0; 3];
                let mut fr = [0.0; 3];
                for t in 0..3 {
                    if t == a {
                        fl[t] = bn;
                        fr[t] = bn;
                    } else {
                        let (x, y) = reconstruct_scalar(rec, std::array::from_fn(|k| sb[k][t]), ch);
                        fl[t] = if lok { x } else { sb[2][t] };
                        fr[t] = if rok { y } else { sb[3][t] };
                    }
                }
                let (f, cp, cm) = v.hlle_mhd(&mf, &l, &r, &fl, &fr, a);
                let f = if self.scheme.positivity { vc.limit_positivity_mhd(&mf, &st[2], &st[3], &sb[2], &sb[3], &u[bi], &u[ci], a, lambda, f) } else { f };
                // a face whose flux or speeds are not finite (a state faster than light in the face's metric next to
                // a young black hole) has no flux, and hands the electric fields no velocity and no speed (review 4.2
                // of 16 Dec 2026: the hydrodynamic face flux's safeguard, Thierfelder et al. 2011 sec. IV.D, which
                // this path computes apart from; [`super::finite_face`])
                if !super::finite_face(&f, cp, cm) {
                    return FaceData::default();
                }
                let fy = if tab { f[0] * if f[0] >= 0.0 { v.ye } else { v.ye_r } } else { 0.0 };
                FaceData { f, fy, vl: [l[1], l[2], l[3]], vr: [r[1], r[2], r[3]], cp, cm }
            })
            .collect()
    }

    /// The rates of the conserved variables (active cells), of the magnetic state (active edges and vertices) and
    /// the face fluxes, for the primitives `q`, the cell fields `bc`, the face fields `bt` (from `mag`) and the
    /// conserved `u`; `lambda` = Δt/Δx of the stage (the positivity limiter's). With a tabulated EOS (`ye`, `lt` the
    /// cells' Y_e and ln T, empty otherwise) also the rate of D Y_e (flux differences, no source) and its face
    /// fluxes, as the hydrodynamic [`crate::hydro::fluid_cells::CellFluid::rhs_ye`].
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    pub fn rates(&self, val: &Valencia, q: &[Prim5], bc: &[Field3], bt: &[Field3], u: &[Cons5], mag: &[f64], ye: &[f64], lt: &[f64], lambda: f64) -> (Vec<Cons5>, Vec<f64>, Faces, Vec<f64>, FacesYe) {
        let nv = self.nverts();
        let tab = !ye.is_empty();
        let faces: [Vec<FaceData>; 3] = std::array::from_fn(|a| self.faces_along(val, a, q, bc, bt, u, ye, lt, lambda));
        let (lo, hi, h) = (self.lo, self.hi, self.h);
        // the conserved variables' rates, as the hydrodynamic CellFluid::rhs (the same order of operations)
        let kuy: Vec<(Cons5, f64)> = (0..self.ncells())
            .into_par_iter()
            .map(|p| {
                let c = self.cell_of(p);
                let mut o = [0.0; 5];
                let mut oy = 0.0;
                if (0..3).all(|a| (lo[a]..hi[a]).contains(&c[a])) {
                    for a in 0..3 {
                        let mut e = c;
                        e[a] += 1;
                        let (f0, f1) = (&faces[a][p].f, &faces[a][self.cidx(e)].f);
                        for v in 0..5 {
                            o[v] -= (f1[v] - f0[v]) / h;
                        }
                        if tab {
                            oy -= (faces[a][self.cidx(e)].fy - faces[a][p].fy) / h;
                        }
                    }
                    let vs = if tab { val.with_state(ye[p], lt[p], ye[p], lt[p]) } else { *val };
                    let s = vs.source_mhd(&self.cells[p], &q[p], &bc[p], &u[p]);
                    for v in 0..5 {
                        o[v] += s[v];
                    }
                }
                (o, oy)
            })
            .collect();
        let ku: Vec<Cons5> = kuy.iter().map(|o| o.0).collect();
        let kye: Vec<f64> = if tab { kuy.iter().map(|o| o.1).collect() } else { Vec::new() };
        let flux_faces: Faces = std::array::from_fn(|a| faces[a].iter().map(|f| f.f).collect());
        let faces_ye: FacesYe = std::array::from_fn(|a| if tab { faces[a].iter().map(|f| f.fy).collect() } else { Vec::new() });
        // the scalar G = αΦ − β^j A_j at the active vertices
        let active_v = |c: [usize; 3]| (0..3).all(|a| (lo[a]..=hi[a]).contains(&c[a]));
        let pot = |c: [usize; 3], j: usize| {
            let mut e = c;
            e[j] -= 1;
            0.5 * (mag[j * nv + self.vidx(e)] + mag[j * nv + self.vidx(c)])
        };
        let g: Vec<f64> = (0..nv)
            .into_par_iter()
            .map(|p| {
                let c = self.vert_of(p);
                if !active_v(c) {
                    return 0.0;
                }
                let m = &self.verts[p];
                let mut s = m.alpha * mag[3 * nv + p] / m.sqrtg;
                for j in 0..3 {
                    s -= m.beta[j] * pot(c, j);
                }
                s
            })
            .collect();
        let lin = self.scheme.reconstruction == Reconstruction::Mc;
        let rec = self.scheme.reconstruction;
        let none = (1.0, 1.0);
        // the electric fields and the rates of A_c at the active c-edges
        let mut kmag = vec![0.0; 4 * nv];
        for cax in 0..3 {
            let (a, b) = ((cax + 1) % 3, (cax + 2) % 3);
            let rates: Vec<f64> = (0..nv)
                .into_par_iter()
                .map(|p| {
                    let e = self.vert_of(p);
                    let ok = (0..3).all(|t| if t == cax { (lo[t]..hi[t]).contains(&e[t]) } else { (lo[t]..=hi[t]).contains(&e[t]) });
                    if !ok {
                        return 0.0;
                    }
                    let at = |da: isize, db: isize| -> [usize; 3] {
                        let mut x = e;
                        x[a] = (x[a] as isize + da) as usize;
                        x[b] = (x[b] as isize + db) as usize;
                        x
                    };
                    let kk = |k: usize| -> isize { (if lin { k.clamp(1, 4) } else { k }) as isize - 3 };
                    // the a-faces' velocities reconstructed along b, for X = L, R
                    let fa = &faces[a];
                    let mut vel = [[[0.0f64; 2]; 2]; 2]; // [X][Y][component a or b]
                    for (xi, side) in [0usize, 1].into_iter().enumerate() {
                        for (ci, comp) in [a, b].into_iter().enumerate() {
                            let vals: [f64; 6] = std::array::from_fn(|k| {
                                let fd = &fa[self.cidx(at(0, kk(k)))];
                                if side == 0 { fd.vl[comp] } else { fd.vr[comp] }
                            });
                            let (yl, yr) = reconstruct_scalar(rec, vals, none);
                            vel[xi][0][ci] = yl;
                            vel[xi][1][ci] = yr;
                        }
                    }
                    // B̃^b of the b-faces along a; B̃^a of the a-faces along b
                    let bb: [f64; 6] = std::array::from_fn(|k| bt[self.vidx(at(kk(k), 0))][b]);
                    let (bb_l, bb_r) = reconstruct_scalar(rec, bb, none);
                    let ba: [f64; 6] = std::array::from_fn(|k| bt[self.vidx(at(0, kk(k)))][a]);
                    let (ba_l, ba_r) = reconstruct_scalar(rec, ba, none);
                    // speeds: the two neighbouring a-faces (b cells e[b] − 1, e[b]) and b-faces (a cells e[a] − 1, e[a])
                    let (f1, f2) = (&faces[a][self.cidx(at(0, -1))], &faces[a][self.cidx(at(0, 0))]);
                    let (cpa, cma) = (f1.cp.max(f2.cp), f1.cm.max(f2.cm));
                    let (g1, g2) = (&faces[b][self.cidx(at(-1, 0))], &faces[b][self.cidx(at(0, 0))]);
                    let (cpb, cmb) = (g1.cp.max(g2.cp), g1.cm.max(g2.cm));
                    // the edge's lapse and shift: the mean of its two vertices along c
                    let mut up = e;
                    up[cax] += 1;
                    let (m0, m1) = (&self.verts[p], &self.verts[self.vidx(up)]);
                    let alpha = 0.5 * (m0.alpha + m1.alpha);
                    let (beta_a, beta_b) = (0.5 * (m0.beta[a] + m1.beta[a]), 0.5 * (m0.beta[b] + m1.beta[b]));
                    let bsx = [bb_l, bb_r];
                    let bsy = [ba_l, ba_r];
                    let mut ex = [[0.0; 2]; 2];
                    for x in 0..2 {
                        for y in 0..2 {
                            let va = alpha * vel[x][y][0] - beta_a;
                            let vb = alpha * vel[x][y][1] - beta_b;
                            ex[x][y] = -(va * bsx[x] - vb * bsy[y]);
                        }
                    }
                    let (sa, sb) = (cpa + cma, cpb + cmb);
                    let emf = if sa > 0.0 && sb > 0.0 {
                        (cpa * cpb * ex[0][0] + cpa * cmb * ex[0][1] + cma * cpb * ex[1][0] + cma * cmb * ex[1][1]) / (sa * sb) + cpa * cma / sa * (bb_r - bb_l) - cpb * cmb / sb * (ba_r - ba_l)
                    } else {
                        0.25 * (ex[0][0] + ex[0][1] + ex[1][0] + ex[1][1])
                    };
                    // an electric field or a rate that is not finite is zero: A_c is never reset, so a NaN here would
                    // stay in the field for the rest of the run (review 4.2)
                    let emf = if super::finite(emf) { emf } else { 0.0 };
                    let r = -emf - (g[self.vidx(up)] - g[p]) / h;
                    if super::finite(r) { r } else { 0.0 }
                })
                .collect();
            kmag[cax * nv..(cax + 1) * nv].copy_from_slice(&rates);
        }
        // the gauge: the flux α√γ γ^{jm} A_m at the j-edges, then the rate of Φ̃ at the active vertices
        let edge_flux = |j: usize, e: [usize; 3]| -> f64 {
            // e: the j-edge (cell index along j, vertices otherwise)
            let mut up = e;
            up[j] += 1;
            let (m0, m1) = (&self.verts[self.vidx(e)], &self.verts[self.vidx(up)]);
            let gm: [f64; 6] = std::array::from_fn(|k| 0.5 * (m0.g[k] + m1.g[k]));
            let gi = crate::spacetime::z4c::inverse(&gm);
            let sq = crate::spacetime::z4c::det(&gm).sqrt();
            let alpha = 0.5 * (m0.alpha + m1.alpha);
            let mut s = 0.0;
            for mm in 0..3 {
                let am = if mm == j {
                    mag[mm * nv + self.vidx(e)]
                } else {
                    // the four m-edges about the j-edge: cell e[m] − 1, e[m] along m, vertex e[j], e[j] + 1 along j
                    let mut t = 0.0;
                    for dm in 0..2 {
                        for dj in 0..2 {
                            let mut x = e;
                            x[mm] = x[mm] + dm - 1;
                            x[j] += dj;
                            t += mag[mm * nv + self.vidx(x)];
                        }
                    }
                    0.25 * t
                };
                s += gi[SYM[j][mm]] * am;
            }
            alpha * sq * s
        };
        let xi = self.xi;
        let kphi: Vec<f64> = (0..nv)
            .into_par_iter()
            .map(|p| {
                let c = self.vert_of(p);
                if !active_v(c) {
                    return 0.0;
                }
                let m = &self.verts[p];
                let mut r = 0.0;
                for j in 0..3 {
                    let mut lo_e = c;
                    lo_e[j] -= 1;
                    r -= (edge_flux(j, c) - edge_flux(j, lo_e)) / h;
                }
                let f = |c: [usize; 3], j: usize, d: isize| {
                    let mut x = c;
                    x[j] = (x[j] as isize + d) as usize;
                    let q = self.vidx(x);
                    self.verts[q].beta[j] * mag[3 * nv + q]
                };
                for j in 0..3 {
                    let d = if m.beta[j] < 0.0 { (f(c, j, -2) - 4.0 * f(c, j, -1) + 3.0 * f(c, j, 0)) / (2.0 * h) } else { (-f(c, j, 2) + 4.0 * f(c, j, 1) - 3.0 * f(c, j, 0)) / (2.0 * h) };
                    r += d;
                }
                r - xi * m.alpha * mag[3 * nv + p]
            })
            .collect();
        kmag[3 * nv..].copy_from_slice(&kphi);
        (ku, kmag, flux_faces, kye, faces_ye)
    }
}
