//! The metric from the grid's points to the cells and their faces, and the stress-energy back to the points, by cubics:
//! the candidate improvement [`FaceMetric::FromPoints`](crate::hydro::fluid_scheme::FaceMetric::FromPoints)
//! (`verification/star-balance/fourth-order-metric/PLAN.md`).
//!
//! **Weights.** Every place asked for lies on a point or midway between two along each axis. The cubic through four values
//! one spacing apart has the value (−f₀ + 9f₁ + 9f₂ − f₃)/16 in its middle and (5f₀ + 15f₁ − 5f₂ + f₃)/16 half a spacing from
//! its first value (Lagrange); both have an error of order h⁴. The second serves next to the edge of a box. In three
//! dimensions the weights are products, one axis after the other.
//!
//! **Where it cannot be used** the mean of the nearest values stays: a metric that is none (a lapse that is not positive,
//! γ_ij not positive definite or not a number), derivatives in the outermost two cells (which take no force), and the
//! stress-energy at points with atmosphere among their 64 cells, at the two outermost layers of points, and where the
//! energy density would not be positive.

use crate::hydro::fluid3d::Metric;
use crate::hydro::fluid_cells::Vertex;
use rayon::prelude::*;

/// What a face's metric is made of, at a point: α, β^i, γ_ij.
pub(crate) type PointMetric = [f64; 10];

const MID: [f64; 4] = [-0.0625, 0.5625, 0.5625, -0.0625];
const EDGE: [f64; 4] = [0.3125, 0.9375, -0.3125, 0.0625];

/// Along one axis: the first of the four indices and their weights for the place midway between the indices `i` and
/// `i + 1`, all four in `lo..hi`. None where that place is not between two indices of the range, or fewer than four exist.
pub(crate) fn midway(i: usize, lo: usize, hi: usize) -> Option<(usize, [f64; 4])> {
    if i < lo || i + 1 >= hi || hi - lo < 4 {
        return None;
    }
    if i == lo {
        Some((lo, EDGE))
    } else if i + 2 >= hi {
        Some((hi - 4, [EDGE[3], EDGE[2], EDGE[1], EDGE[0]]))
    } else {
        Some((i - 1, MID))
    }
}

/// Whether γ_ij and the lapse are those of a spacetime (false also for values that are not numbers).
fn is_metric(alpha: f64, g: &[f64; 6]) -> bool {
    alpha > 0.0 && alpha.is_finite() && g[0] > 0.0 && g[0] * g[3] - g[1] * g[1] > 0.0 && crate::spacetime::z4c::det(g) > 0.0 && g.iter().all(|v| v.is_finite())
}

/// The metric of every cell of a box of `n` points per side from its `points`; `mean(p)` is today's, the mean of cell
/// `p`'s eight corners.
pub(crate) fn cells(points: &[Vertex], n: usize, mean: impl Fn(usize) -> Metric + Sync) -> Vec<Metric> {
    let nc = n - 1;
    let mut out: Vec<Metric> = Vec::with_capacity(nc * nc * nc);
    let rows: Vec<Vec<Metric>> = (0..nc * nc)
        .into_par_iter()
        .map(|ij| {
            let (i, j) = (ij / nc, ij % nc);
            // the sums over the 4 x 4 points about the cell in x and y, for each z
            let row = |lo: usize, hi: usize, add: fn(&mut Vertex, f64, &Vertex)| -> Option<Vec<Vertex>> {
                let ((fx, wx), (fy, wy)) = (midway(i, lo, hi)?, midway(j, lo, hi)?);
                let mut r = vec![Vertex::ZERO; n];
                for (a, wa) in wx.iter().enumerate() {
                    for (b, wb) in wy.iter().enumerate() {
                        let (w, at) = (wa * wb, ((fx + a) * n + fy + b) * n);
                        for (s, v) in r[lo..hi].iter_mut().zip(&points[at + lo..at + hi]) {
                            add(s, w, v);
                        }
                    }
                }
                Some(r)
            };
            let values = row(0, n, Vertex::add_values);
            // (the derivatives exist two points inside the box's edge)
            let derivatives = row(2, n - 2, Vertex::add_derivatives);
            (0..nc)
                .map(|k| {
                    let m0 = mean(ij * nc + k);
                    let (Some(values), Some((f, w))) = (&values, midway(k, 0, n)) else { return m0 };
                    let mut s = Vertex::ZERO;
                    for c in 0..4 {
                        s.add_values(w[c], &values[f + c]);
                    }
                    if !is_metric(s.alpha, &s.g) || s.k.iter().chain(&s.beta).any(|v| !v.is_finite()) {
                        return m0;
                    }
                    let mut m = Metric { g: s.g, gi: crate::spacetime::z4c::inverse(&s.g), sqrtg: crate::spacetime::z4c::det(&s.g).sqrt(), k: s.k, alpha: s.alpha, beta: s.beta, ..m0 };
                    if let (Some(d), Some((f, w))) = (&derivatives, midway(k, 2, n - 2)) {
                        for c in 0..4 {
                            s.add_derivatives(w[c], &d[f + c]);
                        }
                        (m.dalpha, m.dbeta, m.dg) = (s.dalpha, s.dbeta, s.dg);
                    }
                    m
                })
                .collect()
        })
        .collect();
    rows.into_iter().for_each(|r| out.extend(r));
    out
}

/// The metric at the low face along `axis` of cell `c`: the face lies on the points along its axis and midway between them
/// along the other two. Without K_ij and derivatives, which no flux uses. None where it is no metric.
pub(crate) fn face(points: &[PointMetric], n: usize, c: [usize; 3], axis: usize) -> Option<Metric> {
    let (a, b) = [(1, 2), (0, 2), (0, 1)][axis];
    let stride = [n * n, n, 1];
    let ((fa, wa), (fb, wb)) = (midway(c[a], 0, n)?, midway(c[b], 0, n)?);
    let first = c[axis] * stride[axis] + fa * stride[a] + fb * stride[b];
    let mut s = [0.0; 10];
    for i in 0..4 {
        for j in 0..4 {
            let (w, v) = (wa[i] * wb[j], &points[first + i * stride[a] + j * stride[b]]);
            for q in 0..10 {
                s[q] += w * v[q];
            }
        }
    }
    let g = [s[4], s[5], s[6], s[7], s[8], s[9]];
    if !is_metric(s[0], &g) || s[1..4].iter().any(|v| !v.is_finite()) {
        return None;
    }
    Some(Metric { g, gi: crate::spacetime::z4c::inverse(&g), sqrtg: crate::spacetime::z4c::det(&g).sqrt(), k: [0.0; 6], alpha: s[0], beta: [s[1], s[2], s[3]], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] })
}

/// The eleven values of the stress-energy (the energy density first) at the points of a box from its `nc`³ cells;
/// `thin(p)`: whether cell `p` is atmosphere; `mean(p)`: today's value at point `p`, the mean of its eight cells.
pub(crate) fn stress_to_points(cells: &[[f64; 11]], nc: usize, thin: impl Fn(usize) -> bool + Sync, mean: impl Fn(usize) -> [f64; 11] + Sync) -> Vec<[f64; 11]> {
    let n = nc + 1;
    // point i lies midway between the cells i − 1 and i; two of its four on each side
    let inside = |i: usize| i >= 2 && i + 2 <= nc;
    let rows: Vec<Vec<[f64; 11]>> = (0..n * n)
        .into_par_iter()
        .map(|ij| {
            let (i, j) = (ij / n, ij % n);
            let row = (inside(i) && inside(j)).then(|| {
                let mut r = vec![([0.0; 11], false); nc];
                for (a, wa) in MID.iter().enumerate() {
                    for (b, wb) in MID.iter().enumerate() {
                        let (w, at) = (wa * wb, ((i + a - 2) * nc + j + b - 2) * nc);
                        for (k, (s, t)) in r.iter_mut().enumerate() {
                            for q in 0..11 {
                                s[q] += w * cells[at + k][q];
                            }
                            *t |= thin(at + k);
                        }
                    }
                }
                r
            });
            (0..n)
                .map(|k| {
                    let p = ij * n + k;
                    let Some(row) = row.as_ref().filter(|_| inside(k)) else { return mean(p) };
                    let four = &row[k - 2..k + 2];
                    if four.iter().any(|c| c.1) {
                        return mean(p);
                    }
                    let s: [f64; 11] = std::array::from_fn(|q| (0..4).map(|c| MID[c] * four[c].0[q]).sum());
                    if s[0] > 0.0 && s.iter().all(|v| v.is_finite()) { s } else { mean(p) }
                })
                .collect()
        })
        .collect();
    rows.concat()
}

#[cfg(test)]
mod tests;
