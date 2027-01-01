//! The exact holes of docs/plan_shells_s3_motion.md, moving along x with a constant speed, by formula: metric, first derivatives, gauge source and its derivatives.
//!
//! X = (γ(x − vt), y, z) is the hole's rest frame. Both metrics are stationary there; g_ab = Λ^c_a Λ^d_b g'_cd(X), and ∂_t = −v∂_x on every component.
//! Kerr–Schild: g' = η + 2H l l, H = Mr³/(r⁴ + a²z²). Because l is null, geodesic and free of shear, Γ'_a = (2M/Σ) l_a with Σ = r² + a²z²/r²,
//! so the gauge source is H_a = −(2M/Σ) l_a. Harmonic Schwarzschild (Cook & Scheel 1997, PRD 56, 4775): H_a = 0.

use numerical_relativity::spacetime::gh::data::Spacetime;
use numerical_relativity::spacetime::gh::equations::{split, PAIRS};
use std::ops::{Add, Div, Mul, Neg, Sub};

/// A number with its three derivatives in the rest frame.
#[derive(Clone, Copy, Debug)]
struct V([f64; 4]);

impl V {
    fn c(x: f64) -> V {
        V([x, 0.0, 0.0, 0.0])
    }
    fn sqrt(self) -> V {
        let s = self.0[0].sqrt();
        let i = 0.5 / s;
        V([s, self.0[1] * i, self.0[2] * i, self.0[3] * i])
    }
}
impl Add for V {
    type Output = V;
    fn add(self, o: V) -> V {
        V(std::array::from_fn(|i| self.0[i] + o.0[i]))
    }
}
impl Sub for V {
    type Output = V;
    fn sub(self, o: V) -> V {
        V(std::array::from_fn(|i| self.0[i] - o.0[i]))
    }
}
impl Neg for V {
    type Output = V;
    fn neg(self) -> V {
        V(self.0.map(|x| -x))
    }
}
impl Mul for V {
    type Output = V;
    fn mul(self, o: V) -> V {
        V(std::array::from_fn(|i| if i == 0 { self.0[0] * o.0[0] } else { self.0[0] * o.0[i] + self.0[i] * o.0[0] }))
    }
}
impl Div for V {
    type Output = V;
    fn div(self, o: V) -> V {
        let (i, q) = (1.0 / o.0[0], self.0[0] / o.0[0]);
        V(std::array::from_fn(|k| if k == 0 { q } else { (self.0[k] - q * o.0[k]) * i }))
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Hole {
    /// Kerr–Schild, mass 1, with this spin along z.
    KerrSchild(f64),
    /// Schwarzschild in harmonic coordinates, mass 1: horizon at r = 1.
    Harmonic,
}

/// g_ab, ∂_t g_ab, ∂_i g_ab, H_a, ∂_i H_a at one point of the box's frame.
#[derive(Clone, Copy, Debug)]
pub struct Exact {
    pub g: [f64; 10],
    pub q: [f64; 10],
    pub dg: [[f64; 10]; 3],
    pub h: [f64; 4],
    pub dh: [[f64; 4]; 3],
}

impl Exact {
    /// The evolved fields: g and Q, or g and P = Q − β^i ∂_i g.
    pub fn state(&self, p_form: bool) -> [f64; 20] {
        let mut u = [0.0; 20];
        u[..10].copy_from_slice(&self.g);
        u[10..].copy_from_slice(&self.q);
        if p_form {
            let b = split(&self.g).beta_up;
            for f in 0..10 {
                u[10 + f] -= (0..3).map(|i| b[i] * self.dg[i][f]).sum::<f64>();
            }
        }
        u
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Moving {
    pub hole: Hole,
    pub v: f64,
    pub gamma: f64,
}

impl Moving {
    pub fn new(hole: Hole, v: f64) -> Moving {
        assert!(v.abs() < 1.0);
        Moving { hole, v, gamma: 1.0 / (1.0 - v * v).sqrt() }
    }

    /// The fields at the distance x − (vt, 0, 0) from the hole's centre (the same at all times).
    pub fn at(&self, d: [f64; 3]) -> Exact {
        let (v, gam) = (self.v, self.gamma);
        let x = [V([gam * d[0], 1.0, 0.0, 0.0]), V([d[1], 0.0, 1.0, 0.0]), V([d[2], 0.0, 0.0, 1.0])];
        // covector of the rest frame to one of the box's frame
        let boost = |w: [V; 4]| -> [V; 4] {
            let (g, gv) = (V::c(gam), V::c(gam * v));
            [g * w[0] - gv * w[1], g * w[1] - gv * w[0], w[2], w[3]]
        };
        let (g, h): ([V; 10], [V; 4]) = match self.hole {
            Hole::KerrSchild(a) => {
                let aa = V::c(a * a);
                let az2 = aa * x[2] * x[2];
                let b = x[0] * x[0] + x[1] * x[1] + x[2] * x[2] - aa;
                let r2 = V::c(0.5) * b + (V::c(0.25) * b * b + az2).sqrt();
                let r = r2.sqrt();
                let hh = r * r2 / (r2 * r2 + az2);
                let den = r2 + aa;
                let l = boost([V::c(1.0), (r * x[0] + V::c(a) * x[1]) / den, (r * x[1] - V::c(a) * x[0]) / den, x[2] / r]);
                let s = V::c(-2.0) * r2 / (r2 * r2 + az2);
                let eta = [-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0];
                let mut g = [V::c(0.0); 10];
                for (k, &(i, j)) in PAIRS.iter().enumerate() {
                    g[k] = V::c(eta[k]) + V::c(2.0) * hh * l[i] * l[j];
                }
                (g, l.map(|l| s * l))
            }
            Hole::Harmonic => {
                let one = V::c(1.0);
                let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                let n = [x[0] / r, x[1] / r, x[2] / r];
                let areal = r + one;
                let s = V::c(2.0) / areal;
                let across = areal / r * (areal / r);
                let along = (one + s) * (one + s * s) - across;
                let mut m = [[V::c(0.0); 4]; 4];
                m[0][0] = s - one;
                for i in 0..3 {
                    m[0][i + 1] = s * s * n[i];
                    m[i + 1][0] = m[0][i + 1];
                    for j in 0..3 {
                        m[i + 1][j + 1] = along * n[i] * n[j] + if i == j { across } else { V::c(0.0) };
                    }
                }
                // one index at a time
                let m = m.map(boost);
                let t: [[V; 4]; 4] = std::array::from_fn(|b| boost([m[0][b], m[1][b], m[2][b], m[3][b]]));
                (PAIRS.map(|(a, b)| t[b][a]), [V::c(0.0); 4])
            }
        };
        let sc = [gam, 1.0, 1.0];
        let dg: [[f64; 10]; 3] = std::array::from_fn(|i| std::array::from_fn(|f| sc[i] * g[f].0[i + 1]));
        Exact {
            g: g.map(|g| g.0[0]),
            q: dg[0].map(|d| -v * d),
            dg,
            h: h.map(|h| h.0[0]),
            dh: std::array::from_fn(|i| std::array::from_fn(|f| sc[i] * h[f].0[i + 1])),
        }
    }

    /// Mass of the horizon: irreducible mass.
    pub fn irreducible_mass(&self) -> f64 {
        match self.hole {
            Hole::KerrSchild(a) => (0.5 * (1.0 + (1.0 - a * a).sqrt())).sqrt(),
            Hole::Harmonic => 1.0,
        }
    }
    /// The horizon's radius |X| along the axis and across it.
    pub fn horizon(&self) -> [f64; 2] {
        match self.hole {
            Hole::KerrSchild(a) => {
                let r = 1.0 + (1.0 - a * a).sqrt();
                [r, (r * r + a * a).sqrt()]
            }
            Hole::Harmonic => [1.0; 2],
        }
    }
}

impl Spacetime for Moving {
    fn metric(&self, t: f64, x: [f64; 3]) -> [f64; 10] {
        self.at([x[0] - self.v * t, x[1], x[2]]).g
    }
    fn harmonic(&self) -> bool {
        self.hole == Hole::Harmonic
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use numerical_relativity::spacetime::gh::data::{fields, gamma_trace, metric_derivatives, KerrSchild};

    /// F1a: the formulas against the solver's data (sixth-order differences of its own metric), and Γ_a = 0 for the harmonic hole.
    #[test]
    fn f1a_formulas() {
        let pts = [[1.7, 0.6, -0.9], [-1.5, 1.2, 1.4], [0.3, -2.4, 0.2], [-2.2, 0.1, 0.0], [3.0, 3.5, -2.0]];
        for v in [0.0, 0.1, 0.5] {
            for a in [0.0, 0.7] {
                let m = Moving::new(Hole::KerrSchild(a), v);
                let ks = KerrSchild { mass: 1.0, spin: a, position: [0.0; 3], velocity: [v, 0.0, 0.0] };
                for x in pts {
                    let t = 0.8;
                    let (e, f) = (m.at([x[0] - v * t, x[1], x[2]]), fields(&ks, t, x));
                    let d = metric_derivatives(&ks, t, x);
                    for k in 0..10 {
                        assert!((e.g[k] - f[k]).abs() < 1e-12, "g {k}");
                        assert!((e.q[k] - f[10 + k]).abs() < 1e-9, "Q {k}: {} {}", e.q[k], f[10 + k]);
                        for i in 0..3 {
                            assert!((e.dg[i][k] - d[i + 1][k]).abs() < 1e-9, "dg {i} {k}");
                        }
                    }
                    for c in 0..4 {
                        assert!((e.h[c] - f[20 + c]).abs() < 1e-9, "H {c}: {} {}", e.h[c], f[20 + c]);
                    }
                }
            }
            let m = Moving::new(Hole::Harmonic, v);
            for x in pts {
                let g = gamma_trace(&m.metric(0.3, x), &metric_derivatives(&m, 0.3, x));
                assert!(g.iter().all(|g| g.abs() < 1e-9), "{g:?}");
            }
            // the derivatives of H_a and of the harmonic metric against differences
            for m in [Moving::new(Hole::KerrSchild(0.7), v), m] {
                for x in pts {
                    for i in 0..3 {
                        let s = |k: f64| {
                            let mut y = x;
                            y[i] += k * 1e-3;
                            m.at(y)
                        };
                        let (e, a, b, c, d) = (m.at(x), s(-2.0), s(-1.0), s(1.0), s(2.0));
                        for f in 0..4 {
                            let n = (a.h[f] - d.h[f] + 8.0 * (c.h[f] - b.h[f])) / 12e-3;
                            assert!((e.dh[i][f] - n).abs() < 1e-9, "dH {i} {f}: {} {n}", e.dh[i][f]);
                        }
                        for f in 0..10 {
                            let n = (a.g[f] - d.g[f] + 8.0 * (c.g[f] - b.g[f])) / 12e-3;
                            assert!((e.dg[i][f] - n).abs() < 1e-9, "dg {i} {f}: {} {n}", e.dg[i][f]);
                        }
                    }
                }
            }
        }
    }
}
