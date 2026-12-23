//! The ADM mass when the metric far away is a constant other than δ.
//!
//! The mass formula of [`Z4cGrid::adm_mass`] assumes coordinates in which γ_ij → δ_ij. Superposed data need not have them: Helfer et al.'s
//! adjusted superposition of two boson stars tends to f_ij = 2δ_ij − ½[γ_B(x_A) + γ_A(x_B)]_ij. Written covariantly with respect
//! to the flat metric f, whose derivative vanishes where its components are constant, the same integral is
//!
//!   M = (√det f / 16π) ∮ f^ik f^jl (∂_jγ_il − ∂_iγ_jl) n_k dS,
//!
//! n and dS those of the coordinate sphere. It is the usual formula for f = δ and does not change under a constant linear change of
//! the coordinates, up to the shape of the surface: exact only as the radius grows, with an error O(M/R).

use super::{sym6, Z4cGrid, Z_CHI, Z_GT};
use rayon::prelude::*;

/// The inverse and the determinant of a symmetric matrix (xx, xy, xz, yy, yz, zz).
fn inverse(g: &[f64; 6]) -> ([f64; 6], f64) {
    let [xx, xy, xz, yy, yz, zz] = *g;
    let det = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
    ([(yy * zz - yz * yz) / det, (xz * yz - xy * zz) / det, (xy * yz - xz * yy) / det, (xx * zz - xz * xz) / det, (xy * xz - xx * yz) / det, (xx * yy - xy * xy) / det], det)
}

impl Z4cGrid {
    /// The ADM mass on the coordinate sphere of radius `radius` for a metric that tends to the constant `far` (xx, xy, xz, yy, yz, zz):
    /// see the module's text. `n_theta` as in [`Self::adm_mass`].
    pub fn adm_mass_far(&self, radius: f64, n_theta: usize, far: &[f64; 6]) -> f64 {
        let n = self.cube();
        let inner = self.interior();
        let (lo, hi) = (inner.start, inner.end);
        let (fi, det) = inverse(far);
        let mut v = vec![0.0; n * n * n * 3];
        v.par_chunks_mut(n * n * 3).enumerate().for_each(|(ix, slab)| {
            if ix < lo || ix >= hi {
                return;
            }
            for iy in lo..hi {
                for iz in lo..hi {
                    let b = self.base(ix, iy, iz);
                    let chi = self.data[b + Z_CHI];
                    // ∂_kγ_ij = ∂_kγ̃_ij/χ − γ̃_ij ∂_kχ/χ²
                    let mut dg = [[0.0; 6]; 3];
                    for (k, dk) in dg.iter_mut().enumerate() {
                        let dchi = self.d1(ix, iy, iz, k, Z_CHI);
                        for (c, d) in dk.iter_mut().enumerate() {
                            *d = self.d1(ix, iy, iz, k, Z_GT + c) / chi - self.data[b + Z_GT + c] * dchi / (chi * chi);
                        }
                    }
                    // w_i = f^jl (∂_jγ_il − ∂_iγ_jl), then its index raised with f
                    let w: [f64; 3] = std::array::from_fn(|i| {
                        let mut s = 0.0;
                        for j in 0..3 {
                            for l in 0..3 {
                                s += fi[sym6(j, l)] * (dg[j][sym6(i, l)] - dg[i][sym6(j, l)]);
                            }
                        }
                        s
                    });
                    let o = (iy * n + iz) * 3;
                    for k in 0..3 {
                        slab[o + k] = (0..3).map(|i| fi[sym6(i, k)] * w[i]).sum();
                    }
                }
            }
        });
        let sphere = crate::analysis::sphere::SphereQuadrature::new(radius, n_theta);
        let mut m = 0.0;
        for q in &sphere.nodes {
            let mut flux = 0.0;
            for k in 0..3 {
                flux += crate::analysis::sphere::interpolate(&v, n, self.h, 3, k, q.x).expect("sphere outside the grid") * q.x[k] / radius;
            }
            m += q.weight * flux;
        }
        m * radius * radius * det.sqrt() / (16.0 * std::f64::consts::PI)
    }
}

#[cfg(test)]
#[path = "adm_far_tests.rs"]
mod tests;
