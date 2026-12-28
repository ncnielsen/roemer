//! The electric and magnetic parts E_ij, B_ij of the Weyl tensor at a grid point, written once for both devices ([`Real`]), and the
//! physical extrinsic curvature K_ij whose differences they need.

use super::oplist::{OpList, Placed, Rec, Strides, LANES, PART};
use super::real::Real;
use super::z4c::{floored_chi, inverse, sym6, Z4C_FIELDS, Z_AT, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA};
use super::z4c_rates::{d1, d2, d2_mixed, ricci_conformal};
use crate::analysis::stencil_points::StencilPoints;
use std::ops::Range;

/// The evolved fields that [`e_and_b`] reads, by the number it gives them: χ, γ̃, Γ̃. Those of K_ij follow.
pub(crate) const EVOLVED: [usize; 10] = [
    Z_CHI, Z_GT, Z_GT + 1, Z_GT + 2, Z_GT + 3, Z_GT + 4, Z_GT + 5, Z_GAM, Z_GAM + 1, Z_GAM + 2,
];
/// All that it reads.
pub(crate) const READS: usize = EVOLVED.len() + 6;
/// How far from the point.
pub(crate) const REACH: usize = 2;

/// The physical extrinsic curvature K_ij = Ã_ij/χ + γ̃_ij K/(3χ) of the point with the fields `u`.
#[inline(always)]
pub(crate) fn k_physical<T: Real>(u: impl Fn(usize) -> T) -> [T; 6] {
    let chi = floored_chi(u(Z_CHI));
    let ktr = u(Z_KHAT) + T::c(2.0) * u(Z_THETA);
    std::array::from_fn(|c| u(Z_AT + c) / chi + u(Z_GT + c) / chi * ktr / T::c(3.0))
}

/// E_ij and B_ij (6 components each, xx, xy, xz, yy, yz, zz) from the physical
/// metric γ, its first derivatives `dgamma[k]` = ∂_kγ, the Ricci tensor of γ,
/// the extrinsic curvature K and its first derivatives `dk[k]` = ∂_kK.
pub fn weyl_eb<T: Real>(gamma: &[T; 6], dgamma: &[[T; 6]; 3], ricci: &[T; 6], k: &[T; 6], dk: &[[T; 6]; 3]) -> ([T; 6], [T; 6]) {
    let n = T::c;
    let gi = inverse(gamma);
    let g = |i: usize, j: usize| gamma[sym6(i, j)];
    let gu = |i: usize, j: usize| gi[sym6(i, j)];
    let kk = |i: usize, j: usize| k[sym6(i, j)];
    let ktr: T = (0..3).map(|i| (0..3).map(|j| gu(i, j) * kk(i, j)).sum::<T>()).sum();
    // Christoffel symbols Γ^m_kl
    let dg = |c: usize, i: usize, j: usize| dgamma[c][sym6(i, j)];
    let mut chr = [[[n(0.0); 3]; 3]; 3];
    for m in 0..3 {
        for a in 0..3 {
            for b in 0..3 {
                chr[m][a][b] = n(0.5) * (0..3).map(|l| gu(m, l) * (dg(a, l, b) + dg(b, l, a) - dg(l, a, b))).sum::<T>();
            }
        }
    }
    // D_k K_lj
    let dkk = |kk_: usize, l: usize, j: usize| {
        dk[kk_][sym6(l, j)] - (0..3).map(|m| chr[m][kk_][l] * kk(m, j) + chr[m][kk_][j] * kk(l, m)).sum::<T>()
    };
    let sqrt_g = (crate::spacetime::z4c::det(gamma)).sqrt();
    let levi = |a: usize, b: usize, c: usize| -> f64 {
        match (a, b, c) {
            (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1.0,
            (0, 2, 1) | (2, 1, 0) | (1, 0, 2) => -1.0,
            _ => 0.0,
        }
    };
    let mut e = [n(0.0); 6];
    let mut bm = [[n(0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            // ε_i^kl D_k K_lj = γ_im [mkl]/√γ D_k K_lj
            let mut s = n(0.0);
            for m in 0..3 {
                for kx in 0..3 {
                    for l in 0..3 {
                        let lv = levi(m, kx, l);
                        if lv != 0.0 {
                            s += g(i, m) * n(lv) * dkk(kx, l, j);
                        }
                    }
                }
            }
            bm[i][j] = s / sqrt_g;
        }
    }
    let mut b = [n(0.0); 6];
    for (c, (i, j)) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].into_iter().enumerate() {
        // K_ik K^k_j = K_ik γ^kl K_lj
        let kkj: T = (0..3).map(|a| (0..3).map(|l| kk(i, a) * gu(a, l) * kk(l, j)).sum::<T>()).sum();
        e[c] = ricci[c] + ktr * kk(i, j) - kkj;
        b[c] = n(0.5) * (bm[i][j] + bm[j][i]);
    }
    (e, b)
}

/// The physical metric γ = γ̃/χ from (χ, γ̃), a grid's first seven fields, with the floor of χ ([`floored_chi`]) as in E_ij and B_ij.
pub fn physical_metric(u: &[f64; 7]) -> [f64; 6] {
    let chi = floored_chi(u[0]);
    std::array::from_fn(|c| u[1 + c] / chi)
}

/// Where a grid's χ and γ̃ (its fields 0 to 6) lie in memory: field c of point p at `data[p·stride + c·step]`.
#[derive(Clone, Copy)]
pub struct MetricFields<'a> {
    data: &'a [f64],
    stride: usize,
    step: usize,
}

impl<'a> MetricFields<'a> {
    /// The state of a grid, `nf` fields per point ([`crate::spacetime::z4c_grid::Z4cGrid::raw`]).
    pub fn point_major(data: &'a [f64], nf: usize) -> Self {
        Self { data, stride: nf, step: 1 }
    }

    /// Field by field, each over all `npts` points.
    pub fn field_major(data: &'a [f64], npts: usize) -> Self {
        Self { data, stride: 1, step: npts }
    }

    /// γ at `x`: χ and γ̃ interpolated (4×4×4 Lagrange), then γ̃/χ.
    pub(crate) fn at(&self, n: usize, h: f64, x: [f64; 3]) -> [f64; 6] {
        physical_metric(&std::array::from_fn(|c| crate::analysis::sphere::interpolate(self.data, n, h, self.stride, c * self.step, x).expect("sphere outside the grid")))
    }
}

/// E_ij and B_ij in vacuum ([`weyl_eb`]), each xx, xy, xz, yy, yz, zz. `at(f, offset)`: number f of what is read
/// ([`EVOLVED`], then K_ij) near the point.
#[inline(always)]
pub(crate) fn e_and_b<T: Real>(at: impl Fn(usize, [isize; 3]) -> T, h: T) -> [T; 12] {
    const K: usize = EVOLVED.len();
    let along = |f: usize, a: usize, k: isize| at(f, std::array::from_fn(|b| if a == b { k } else { 0 }));
    let first = |k: usize, f: usize| d1(|s| along(f, k, s), h);
    // (∂_k∂_l and ∂_l∂_k add the same terms in another order)
    let second = |kl: usize, f: usize| match (kl / 3, kl % 3) {
        (k, l) if k == l => d2(|s| along(f, k, s), h),
        (k, l) => d2_mixed(|i, j| at(f, std::array::from_fn(|c| if c == k { i } else if c == l { j } else { 0 })), h),
    };
    let here = |f: usize| at(f, [0; 3]);
    let chi = floored_chi(here(0));
    let gt: [T; 6] = std::array::from_fn(|c| here(1 + c));
    let gam: [T; 3] = std::array::from_fn(|i| here(7 + i));
    let dchi: [T; 3] = std::array::from_fn(|k| first(k, 0));
    let dgt: [[T; 6]; 3] = std::array::from_fn(|k| std::array::from_fn(|c| first(k, 1 + c)));
    let dgam: [[T; 3]; 3] = std::array::from_fn(|k| std::array::from_fn(|i| first(k, 7 + i)));
    let ddchi: [T; 9] = std::array::from_fn(|kl| second(kl, 0));
    let ddgt: [[T; 6]; 9] = std::array::from_fn(|kl| std::array::from_fn(|c| second(kl, 1 + c)));
    let dk: [[T; 6]; 3] = std::array::from_fn(|k| std::array::from_fn(|c| first(k, K + c)));
    let ricci = ricci_conformal(chi, &dchi, &ddchi, &gt, &dgt, &ddgt, &gam, &dgam);
    let gamma: [T; 6] = std::array::from_fn(|c| gt[c] / chi);
    let dgamma: [[T; 6]; 3] = std::array::from_fn(|k| std::array::from_fn(|c| dgt[k][c] / chi - gt[c] * dchi[k] / (chi * chi)));
    let (e, b) = weyl_eb(&gamma, &dgamma, &ricci, &std::array::from_fn(|c| here(K + c)), &dk);
    std::array::from_fn(|c| if c < 6 { e[c] } else { b[c - 6] })
}

/// [`e_and_b`] written down; its parameter is h.
pub(crate) fn write_down() -> OpList {
    OpList::record(|| e_and_b(Rec::field, Rec::param(0)).to_vec())
}

/// [`k_physical`] written down, with the evolved fields by their own numbers.
pub(crate) fn write_down_k() -> OpList {
    OpList::record(|| k_physical(|f| Rec::field(f, [0; 3])).to_vec())
}

/// Columns along y that are taken at a time.
const COLUMNS: usize = 16;
/// Planes along x.
const PLANES: usize = 4;

/// E_ij and B_ij at `points` of a cube where every index is in `inside`: 12 numbers for each point of the cube. The others hold
/// zero, or their value where it comes along at no cost.
/// `data`: the evolved fields, `stride` numbers for each point. (`inside` stays [`REACH`] points away from the cube's faces.)
pub(crate) fn of_cube(data: &[f64], stride: usize, h: f64, points: &StencilPoints, inside: Range<usize>) -> Vec<f64> {
    use rayon::prelude::*;
    let n = points.n();
    let mut out = vec![0.0; n * n * n * 12];
    if inside.is_empty() {
        return out;
    }
    assert!(inside.start >= REACH && inside.end + REACH <= n && stride >= Z4C_FIELDS && data.len() == n * n * n * stride);
    // a tile holds the numbers of each field along z side by side, from the first point of the cube on
    let row = n + PART;
    let s = Strides { field: row as isize, y: (row * READS) as isize, x: (row * READS * (COLUMNS + 2 * REACH)) as isize };
    let list: Placed = write_down().place(s);
    let size = s.x as usize * (PLANES + 2 * REACH);
    out.par_chunks_mut(PLANES * n * n * 12).enumerate().for_each_init(
        || (vec![0.0; size], list.prepare(&[h])),
        |(tile, work), (chunk, out)| {
            let x0 = PLANES * chunk;
            let xs = x0.max(inside.start)..(x0 + PLANES).min(inside.end);
            for y0 in inside.clone().step_by(COLUMNS) {
                let ys = y0..(y0 + COLUMNS).min(inside.end);
                let mut runs: Vec<(usize, usize, Range<usize>)> = Vec::new();
                for (ix, iy) in xs.clone().flat_map(|ix| ys.clone().map(move |iy| (ix, iy))) {
                    for zs in points.column(ix, iy, &inside) {
                        // (points between two runs come along where they cost nothing: the list takes PART at a time)
                        let parts = |r: Range<usize>| r.len().div_ceil(PART);
                        match runs.last_mut() {
                            Some((x, y, r)) if (*x, *y) == (ix, iy) && parts(r.start..zs.end) <= parts(r.clone()) + parts(zs.clone()) => r.end = zs.end,
                            _ => runs.push((ix, iy, zs)),
                        }
                    }
                }
                // what they read along z, for all columns of the tile
                let mut read: Vec<Range<usize>> = runs.iter().map(|r| r.2.start - REACH..r.2.end + REACH).collect();
                read.sort_unstable_by_key(|r| r.start);
                read.dedup_by(|b, a| b.start <= a.end && { a.end = a.end.max(b.end); true });
                let column = |ix: usize, iy: usize| (ix + REACH - xs.start) * s.x as usize + (iy + REACH - y0) * s.y as usize;
                for (ix, iy, zs) in (xs.start - REACH..xs.end + REACH).flat_map(|ix| (y0 - REACH..ys.end + REACH).map(move |iy| (ix, iy))).flat_map(|(ix, iy)| read.iter().map(move |r| (ix, iy, r.clone()))) {
                    let from = &data[((ix * n + iy) * n + zs.start) * stride..][..zs.len() * stride];
                    let rows = &mut tile[column(ix, iy)..][..READS * row];
                    // (some neighbours at a time, field by field, so that the compiler takes them together)
                    const SOME: usize = 8;
                    for (from, z0) in from.chunks(SOME * stride).zip(zs.step_by(SOME)) {
                        let mut u = [[1.0; SOME]; Z4C_FIELDS];
                        for (i, from) in from.chunks_exact(stride).enumerate() {
                            (0..Z4C_FIELDS).for_each(|f| u[f][i] = from[f]);
                        }
                        let mut k_ij = [[0.0; SOME]; 6];
                        for i in 0..SOME {
                            let k = k_physical(|f| u[f][i]);
                            (0..6).for_each(|c| k_ij[c][i] = k[c]);
                        }
                        let count = from.len() / stride;
                        for (from, to) in EVOLVED.iter().map(|e| &u[*e]).chain(&k_ij).zip(rows.chunks_exact_mut(row)) {
                            to[z0..z0 + count].copy_from_slice(&from[..count]);
                        }
                    }
                }
                for (ix, iy, zs) in runs {
                    for z0 in zs.clone().step_by(LANES) {
                        let (point, count) = (column(ix, iy) + z0, LANES.min(zs.end - z0));
                        list.run(tile, point, count, work, |_, _| unreachable!("no numbers from outside"));
                        let out = &mut out[(((ix - x0) * n + iy) * n + z0) * 12..][..count * 12];
                        for c in 0..12 {
                            for (out, v) in out.chunks_exact_mut(12).zip(list.output(c, tile, point, work)) {
                                out[c] = *v;
                            }
                        }
                    }
                }
            }
        },
    );
    out
}

#[cfg(test)]
#[path = "weyl_tests.rs"]
mod tests;
