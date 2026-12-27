//! The electric and magnetic parts E_ij, B_ij of the Weyl tensor at a grid point, written once for both devices ([`Real`]), and the
//! physical extrinsic curvature K_ij whose differences they need.

use super::oplist::{OpList, Placed, Rec, Strides, LANES, PART};
use super::real::Real;
use super::z4c::{Z4C_FIELDS, Z_AT, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA};
use super::z4c_rates::{d1, d2, d2_mixed, ricci_conformal};
use crate::analysis::near::Near;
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
    let chi = u(Z_CHI);
    let ktr = u(Z_KHAT) + T::c(2.0) * u(Z_THETA);
    std::array::from_fn(|c| u(Z_AT + c) / chi + u(Z_GT + c) / chi * ktr / T::c(3.0))
}

/// E_ij and B_ij in vacuum ([`crate::analysis::psi4::weyl_eb`]), each xx, xy, xz, yy, yz, zz. `at(f, offset)`: number f of what is read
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
    let chi = here(0);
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
    let (e, b) = crate::analysis::psi4::weyl_eb(&gamma, &dgamma, &ricci, &std::array::from_fn(|c| here(K + c)), &dk);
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

/// E_ij and B_ij at the points `near` of a cube where every index is in `inside`: 12 numbers for each point of the cube, zero at all others.
/// `data`: the evolved fields, `stride` numbers for each point. (`inside` stays [`REACH`] points away from the cube's faces.)
pub(crate) fn of_cube(data: &[f64], stride: usize, h: f64, near: &Near, inside: Range<usize>) -> Vec<f64> {
    use rayon::prelude::*;
    let n = near.n();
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
                let runs = || xs.clone().flat_map(|ix| ys.clone().map(move |iy| (ix, iy))).flat_map(|(ix, iy)| near.column(ix, iy, &inside).map(move |zs| (ix, iy, zs)));
                let Some(zs) = runs().map(|r| r.2).reduce(|a, b| a.start.min(b.start)..a.end.max(b.end)) else { continue };
                let zs = zs.start - REACH..zs.end + REACH;
                let column = |ix: usize, iy: usize| (ix + REACH - xs.start) * s.x as usize + (iy + REACH - y0) * s.y as usize;
                for (ix, iy) in (xs.start - REACH..xs.end + REACH).flat_map(|ix| (y0 - REACH..ys.end + REACH).map(move |iy| (ix, iy))) {
                    let from = &data[((ix * n + iy) * n + zs.start) * stride..][..zs.len() * stride];
                    let rows = &mut tile[column(ix, iy)..][..READS * row];
                    for (e, to) in EVOLVED.iter().zip(rows.chunks_exact_mut(row)) {
                        to[zs.clone()].iter_mut().zip(from.chunks_exact(stride)).for_each(|(to, u)| *to = u[*e]);
                    }
                    let k_rows = &mut rows[EVOLVED.len() * row..];
                    for (iz, u) in zs.clone().zip(from.chunks_exact(stride)) {
                        for (c, k) in k_physical(|f| u[f]).into_iter().enumerate() {
                            k_rows[c * row + iz] = k;
                        }
                    }
                }
                for (ix, iy, zs) in runs() {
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
