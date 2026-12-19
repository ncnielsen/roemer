//! Reading the light and the geometry off the refinement boxes: the 3+1 quantities at a point, interpolation to
//! any point, and volume integrals over the whole tree (each region counted once, by its finest box).

use numerical_relativity::fields::maxwell::em_matter;
use numerical_relativity::mesh::refinement_tree::{Node, RefinedTree};
use numerical_relativity::analysis::sphere::interpolate;
use numerical_relativity::spacetime::z4c::{inverse, sym6, Z_ALPHA, Z_BETA, Z_CHI, Z_GT};
use numerical_relativity::spacetime::z4c_grid::{floored_chi, Z_B, Z_E};
use rayon::prelude::*;

/// The fields a point needs: χ, γ̃_ij (6), α, β^i (3), E^i (3), B^i (3), in this order.
pub const OFFSETS: [usize; 17] = [Z_CHI, Z_GT, Z_GT + 1, Z_GT + 2, Z_GT + 3, Z_GT + 4, Z_GT + 5, Z_ALPHA, Z_BETA, Z_BETA + 1, Z_BETA + 2, Z_E, Z_E + 1, Z_E + 2, Z_B, Z_B + 1, Z_B + 2];

/// The light and the slice at one point (G = c = 1, Gaussian units).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Light {
    pub alpha: f64,
    pub beta: [f64; 3],
    /// γ_ij (6 components) and √γ.
    pub gamma: [f64; 6],
    pub sqrt_g: f64,
    /// ρ = (E² + B²)/8π.
    pub rho: f64,
    /// E_iE^i − B_iB^i.
    pub e2_minus_b2: f64,
    /// S_i = ε_ijk E^j B^k/4π (ε_ijk = √γ [ijk]) and S^i.
    pub s_low: [f64; 3],
    pub s_up: [f64; 3],
    /// S^i_j = γ^ik S_kj, `s_mixed[i][j]`.
    pub s_mixed: [[f64; 3]; 3],
}

impl Light {
    /// From the 17 values of [`OFFSETS`].
    pub fn from_values(v: &[f64; 17]) -> Self {
        let chi = floored_chi(v[0]);
        let gamma: [f64; 6] = std::array::from_fn(|c| v[1 + c] / chi);
        let (e, b) = ([v[11], v[12], v[13]], [v[14], v[15], v[16]]);
        let (rho, s_low, s_ij, _) = em_matter(&e, &b, &gamma);
        let gi = inverse(&gamma);
        let s_up = std::array::from_fn(|i| (0..3).map(|j| gi[sym6(i, j)] * s_low[j]).sum());
        let s_mixed = std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| gi[sym6(i, k)] * s_ij[sym6(k, j)]).sum()));
        let lower = |u: [f64; 3]| -> [f64; 3] { std::array::from_fn(|i| (0..3).map(|j| gamma[sym6(i, j)] * u[j]).sum()) };
        let (el, bl) = (lower(e), lower(b));
        let e2_minus_b2 = (0..3).map(|i| e[i] * el[i] - b[i] * bl[i]).sum();
        let sqrt_g = numerical_relativity::spacetime::z4c::det(&gamma).max(0.0).sqrt();
        Self { alpha: v[7], beta: [v[8], v[9], v[10]], gamma, sqrt_g, rho, e2_minus_b2, s_low, s_up, s_mixed }
    }

    /// The energy density of the light, √γ(αρ − β^jS_j) (the time component of −T^μ_ν (∂_t)^ν, densitised by
    /// α√γ): its integral is the energy whose flux is [`Self::energy_flux`].
    pub fn energy_density(&self) -> f64 {
        self.sqrt_g * (self.alpha * self.rho - dot(self.beta, self.s_low))
    }

    /// The angular-momentum density about the axis through `centre` along z, √γ S_φ with φ^i = (−y, x, 0) relative
    /// to `centre` (`x` global).
    pub fn spin_density(&self, x: [f64; 3], centre: [f64; 3]) -> f64 {
        self.sqrt_g * dot(self.s_low, phi(x, centre))
    }

    /// The outward energy flux density through a coordinate sphere, α√γ(αS^i − ρβ^i + β^iS_jβ^j/α − S^i_jβ^j) n_i
    /// (n_i = x_i/r about `centre`): per unit coordinate area.
    pub fn energy_flux(&self, n: [f64; 3]) -> f64 {
        let (a, b) = (self.alpha, self.beta);
        let sb = dot(self.s_low, b);
        let v: [f64; 3] = std::array::from_fn(|i| a * self.s_up[i] - self.rho * b[i] + b[i] * sb / a - dot(self.s_mixed[i], b));
        a * self.sqrt_g * dot(v, n)
    }

    /// The outward flux density of angular momentum about z, √γ(αS^i_φ − β^iS_φ) n_i.
    pub fn spin_flux(&self, x: [f64; 3], centre: [f64; 3], n: [f64; 3]) -> f64 {
        let p = phi(x, centre);
        let s_phi = dot(self.s_low, p);
        let v: [f64; 3] = std::array::from_fn(|i| self.alpha * dot(self.s_mixed[i], p) - self.beta[i] * s_phi);
        self.sqrt_g * dot(v, n)
    }
}

pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// φ^i = (−(y − c_y), x − c_x, 0).
pub fn phi(x: [f64; 3], c: [f64; 3]) -> [f64; 3] {
    [-(x[1] - c[1]), x[0] - c[0], 0.0]
}

/// The values per point of a box's grid.
pub fn stride(node: &Node) -> usize {
    let n = node.grid.n();
    node.grid.raw().len() / (n * n * n)
}

/// The 17 values of [`OFFSETS`] at grid point `p` (its index) of `node`.
pub fn values_at(node: &Node, p: usize) -> [f64; 17] {
    let st = stride(node);
    let row = &node.grid.raw()[p * st..(p + 1) * st];
    // boxes without the field (vacuum): E = B = 0
    OFFSETS.map(|o| row.get(o).copied().unwrap_or(0.0))
}

/// The 17 values at the global point `x`, by fourth-order Lagrange interpolation on `node` (`None` when the
/// stencil leaves the box).
pub fn values_near(node: &Node, x: [f64; 3]) -> Option<[f64; 17]> {
    let (n, h, st) = (node.grid.n(), node.grid.h(), stride(node));
    let local = std::array::from_fn(|a| x[a] - node.origin[a]);
    let mut out = [0.0; 17];
    for (k, o) in OFFSETS.iter().enumerate().filter(|(_, o)| **o < st) {
        out[k] = interpolate(node.grid.raw(), n, h, st, *o, local).ok()?;
    }
    Some(out)
}

/// The finest box (level, index) whose interpolation stencil reaches `x`; with `level`, a box of that level only.
pub fn box_for(r: &RefinedTree, x: [f64; 3], level: Option<usize>) -> Option<(usize, usize)> {
    // the four-point stencil about x needs one point below and two above: |x − origin| < half-width − h per axis
    let fits = |n: &Node| (0..3).all(|a| (x[a] - n.origin[a]).abs() < n.half_width() - 1.01 * n.grid.h());
    let levels: Vec<usize> = match level {
        Some(l) => vec![l],
        None => (0..r.levels.len()).rev().collect(),
    };
    levels.into_iter().filter(|&l| l < r.levels.len()).find_map(|l| r.levels[l].iter().position(fits).map(|i| (l, i)))
}

/// The light at the global point `x` (interpolated on the box of [`box_for`]).
pub fn light_at(r: &RefinedTree, x: [f64; 3], level: Option<usize>) -> Result<(Light, usize), String> {
    let (l, i) = box_for(r, x, level).ok_or_else(|| format!("the point {x:?} is in no box{}", level.map_or(String::new(), |l| format!(" of level {}", l + 1))))?;
    let v = values_near(&r.levels[l][i], x).ok_or_else(|| format!("the point {x:?}: the interpolation leaves box {} of level {}", i + 1, l + 1))?;
    Ok((Light::from_values(&v), l))
}

/// The share of a point's cell that a box covers along one axis: 1 strictly inside, ½ on its face, 0 outside.
fn cover_1d(d: f64, hw: f64, h: f64) -> f64 {
    let tol = 1e-6 * h;
    if d < hw - tol {
        1.0
    } else if d <= hw + tol {
        0.5
    } else {
        0.0
    }
}

/// ∫ f over the tree: every box's points with the trapezoidal weights of its own faces, less the share its finer
/// boxes cover (so that every region is counted once, by its finest box; the boxes are aligned with their
/// parents' points). `f(x, h, light)` returns `k` values (global `x`, the box's spacing `h`). The sums are taken in a fixed order, so the
/// result does not depend on the number of threads.
pub fn integrate(r: &RefinedTree, k: usize, f: &(dyn Fn([f64; 3], f64, &Light) -> Vec<f64> + Sync)) -> Vec<f64> {
    let mut total = vec![0.0; k];
    for l in 0..r.levels.len() {
        let finer: &[Node] = r.levels.get(l + 1).map_or(&[], |v| &v[..]);
        for node in &r.levels[l] {
            let (n, h, hw, o) = (node.grid.n(), node.grid.h(), node.half_width(), node.origin);
            let coord = |i: usize| (i as f64 - 0.5 * (n as f64 - 1.0)) * h;
            let parts: Vec<Vec<f64>> = (0..n)
                .into_par_iter()
                .map(|ix| {
                    let mut acc = vec![0.0; k];
                    for iy in 0..n {
                        for iz in 0..n {
                            let local = [coord(ix), coord(iy), coord(iz)];
                            let x = [local[0] + o[0], local[1] + o[1], local[2] + o[2]];
                            // own faces (trapezoid), less the finer boxes' share
                            let own: f64 = local.iter().map(|&d| cover_1d(d.abs(), hw, h)).product();
                            let covered = finer.iter().map(|c| (0..3).map(|a| cover_1d((x[a] - c.origin[a]).abs(), c.half_width(), h)).product::<f64>()).fold(0.0, f64::max);
                            let w = own * (1.0 - covered);
                            if w == 0.0 {
                                continue;
                            }
                            let light = Light::from_values(&values_at(node, (ix * n + iy) * n + iz));
                            for (a, v) in acc.iter_mut().zip(f(x, h, &light)) {
                                *a += w * v;
                            }
                        }
                    }
                    acc
                })
                .collect();
            let cell = h * h * h;
            for p in parts {
                for (t, v) in total.iter_mut().zip(p) {
                    *t += cell * v;
                }
            }
        }
    }
    total
}

/// The share of the cell of size `h` at distance `d` from the centre that lies inside the sphere of radius `radius`:
/// 1 inside, 0 outside, linear across one cell (so that a volume integral changes smoothly as light crosses the
/// sphere).
pub fn ball_weight(d: f64, radius: f64, h: f64) -> f64 {
    ((radius - d) / h + 0.5).clamp(0.0, 1.0)
}
