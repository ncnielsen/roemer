//! The scalar on the apparent horizon.

use super::grid::{gh_view, PHI, NF};

use crate::spacetime::gh::grid::GhGrid;
use crate::analysis::horizon::Horizon;
use crate::analysis::sphere::{gauss_legendre, interpolate, ylm};

/// ⟨φ⟩ = ∫ φ dA / ∫ dA over the horizon `h` (found on this grid's metric, in coordinates centred on the grid), with the
/// proper area element of γ_ij; also the area, as a check against the finder's. None if the surface leaves the grid.
pub fn average_scalar(g: &GhGrid, h: &Horizon, n_theta: usize) -> Option<(f64, f64)> {
    let view = gh_view(g).ok()?;
    let (n, dx) = (g.n(), g.h());
    let radius = |th: f64, ph: f64| -> f64 {
        let mut r = 0.0;
        let mut i = 0;
        for l in 0..=h.l_max {
            for m in -(l as i64)..=(l as i64) {
                let y = ylm(l, m.abs(), th, ph);
                r += h.coefficients[i] * match m.signum() {
                    0 => y[0],
                    1 => std::f64::consts::SQRT_2 * y[0],
                    _ => std::f64::consts::SQRT_2 * y[1],
                };
                i += 1;
            }
        }
        r
    };
    let x = |th: f64, ph: f64| -> [f64; 3] {
        let r = radius(th, ph);
        [h.centre[0] + r * th.sin() * ph.cos(), h.centre[1] + r * th.sin() * ph.sin(), h.centre[2] + r * th.cos()]
    };
    let (mu, w) = gauss_legendre(n_theta);
    let dphi = std::f64::consts::PI / n_theta as f64;
    let (mut s, mut area) = (0.0, 0.0);
    for (k, &ct) in mu.iter().enumerate() {
        let th = ct.acos();
        for j in 0..2 * n_theta {
            let ph = j as f64 * dphi;
            let p = x(th, ph);
            const E: f64 = 1e-4;
            let (a, b, c, d) = (x(th + E, ph), x(th - E, ph), x(th, ph + E), x(th, ph - E));
            let et: [f64; 3] = std::array::from_fn(|i| (a[i] - b[i]) / (2.0 * E));
            let ep: [f64; 3] = std::array::from_fn(|i| (c[i] - d[i]) / (2.0 * E));
            let mut gam = [0.0; 6];
            for (q, f) in [4, 5, 6, 7, 8, 9].into_iter().enumerate() {
                gam[q] = interpolate(view.raw(), n, dx, 24, f, p).ok()?;
            }
            let dot = |u: &[f64; 3], v: &[f64; 3]| {
                let mut t = 0.0;
                for i in 0..3 {
                    for l in 0..3 {
                        t += gam[crate::spacetime::gh::equations::SYM3[i][l]] * u[i] * v[l];
                    }
                }
                t
            };
            // dA = √(g_θθ g_φφ − g_θφ²) dθ dφ, dθ = d(cos θ)/sin θ
            let da = (dot(&et, &et) * dot(&ep, &ep) - dot(&et, &ep).powi(2)).max(0.0).sqrt() / th.sin() * w[k] * dphi;
            s += da * interpolate(g.raw(), n, dx, NF, PHI, p).ok()?;
            area += da;
        }
    }
    Some((s / area, area))
}
