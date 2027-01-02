//! Spacetimes with known metrics for the GH system: the Apples-with-Apples gauge and linear waves (Alcubierre et
//! al. 2004, CQG 21, 589, gr-qc/0305023, as [`crate::spacetime::testbeds`] states them), flat space, and Kerr–Schild black
//! holes (Kerr 1963 in Kerr–Schild form; Schwarzschild for spin 0), at rest or boosted, and Schwarzschild in harmonic coordinates.
//!
//! The evolved fields come from the 4-metric g_ab(t, x): ψ_ab = g_ab, Q_ab = ∂_t g_ab, and the gauge source that
//! keeps these coordinates, H_a = −Γ_a (Lindblom et al. 2006, Eq. 6), with the derivatives taken by sixth-order
//! differences of the analytic metric (step 10⁻², errors near 10⁻¹² for the black holes outside r = M).

use super::equations::{split, NF, PAIRS, SYM4};
use std::f64::consts::PI;

/// A spacetime given by its metric.
pub trait Spacetime: Sync {
    /// g_ab at time t and position x (10 components, [`super::equations::SYM4`] order).
    fn metric(&self, t: f64, x: [f64; 3]) -> [f64; 10];
    /// Whether H_a = 0 keeps the coordinates (harmonic coordinates): the gauge source is then set to 0 exactly.
    fn harmonic(&self) -> bool {
        false
    }
}

/// d/ds of f at s = 0 by sixth-order central differences.
fn ddiff<const N: usize>(f: impl Fn(f64) -> [f64; N], delta: f64) -> [f64; N] {
    let (m3, m2, m1, p1, p2, p3) = (f(-3.0 * delta), f(-2.0 * delta), f(-delta), f(delta), f(2.0 * delta), f(3.0 * delta));
    std::array::from_fn(|k| (-m3[k] + 9.0 * m2[k] - 45.0 * m1[k] + 45.0 * p1[k] - 9.0 * p2[k] + p3[k]) / (60.0 * delta))
}

/// The difference step.
pub const DELTA: f64 = 1e-2;

/// ∂_c g_ab at (t, x): c = 0 time, c = 1..3 space.
pub fn metric_derivatives(st: &dyn Spacetime, t: f64, x: [f64; 3]) -> [[f64; 10]; 4] {
    let mut d = [[0.0; 10]; 4];
    d[0] = ddiff(|s| st.metric(t + s, x), DELTA);
    for i in 0..3 {
        d[i + 1] = ddiff(
            |s| {
                let mut y = x;
                y[i] += s;
                st.metric(t, y)
            },
            DELTA,
        );
    }
    d
}

/// Γ_a = g^bc Γ_abc = g^bc (∂_b g_ac − ½ ∂_a g_bc) from the metric and its derivatives.
pub fn gamma_trace(psi: &[f64; 10], d: &[[f64; 10]; 4]) -> [f64; 4] {
    let s = split(psi);
    let mut out = [0.0; 4];
    for a in 0..4 {
        let mut v = 0.0;
        for b in 0..4 {
            for c in 0..4 {
                v += s.gi[b][c] * (d[b][SYM4[a][c]] - 0.5 * d[a][SYM4[b][c]]);
            }
        }
        out[a] = v;
    }
    out
}

/// The [`NF`] fields of the spacetime at (t, x): ψ, Q and H = −Γ (0 for harmonic coordinates).
pub fn fields(st: &dyn Spacetime, t: f64, x: [f64; 3]) -> [f64; NF] {
    let psi = st.metric(t, x);
    let d = metric_derivatives(st, t, x);
    let mut u = [0.0; NF];
    u[..10].copy_from_slice(&psi);
    u[10..20].copy_from_slice(&d[0]);
    if !st.harmonic() {
        let g = gamma_trace(&psi, &d);
        for a in 0..4 {
            u[20 + a] = -g[a];
        }
    }
    u
}

/// Flat space.
pub struct Flat;

impl Spacetime for Flat {
    fn metric(&self, _t: f64, _x: [f64; 3]) -> [f64; 10] {
        [-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0]
    }
    fn harmonic(&self) -> bool {
        true
    }
}

/// The gauge wave ds² = −H dt² + H dx² + dy² + dz², H = 1 + A sin 2π(x − t) (period 1; [`crate::spacetime::testbeds::Testbed::GaugeWave`]):
/// flat space in harmonic coordinates (√−g g^ab is constant), so H_a = 0.
pub struct GaugeWave {
    pub amplitude: f64,
}

impl Spacetime for GaugeWave {
    fn metric(&self, t: f64, x: [f64; 3]) -> [f64; 10] {
        let hh = 1.0 + self.amplitude * (2.0 * PI * (x[0] - t)).sin();
        [-hh, 0.0, 0.0, 0.0, hh, 0.0, 0.0, 1.0, 0.0, 1.0]
    }
    fn harmonic(&self) -> bool {
        true
    }
}

/// The linearised plane wave ds² = −dt² + dx² + (1 + b)dy² + (1 − b)dz², b = A sin 2π(x − t)
/// ([`crate::spacetime::testbeds::Testbed::LinearWave`], A = 10⁻⁸): harmonic to first order in A (Γ_t = O(A²)).
pub struct LinearWave {
    pub amplitude: f64,
}

impl Spacetime for LinearWave {
    fn metric(&self, t: f64, x: [f64; 3]) -> [f64; 10] {
        let b = self.amplitude * (2.0 * PI * (x[0] - t)).sin();
        [-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0 + b, 0.0, 1.0 - b]
    }
    fn harmonic(&self) -> bool {
        true
    }
}

/// A Kerr black hole in Kerr–Schild coordinates, g_ab = η_ab + 2H l_a l_b with H = M r³/(r⁴ + a²z²),
/// l_a = (1, (rx + ay)/(r² + a²), (ry − ax)/(r² + a²), z/r) and r⁴ − (ρ² − a²)r² − a²z² = 0 (ρ² = x² + y² + z²),
/// spin a = J/M along z; moving with constant velocity v (|v| < 1) through `position` at t = 0: the lab metric is
/// Λ^c_a Λ^d_b g'_cd(x') with x' the black hole's rest frame (a Lorentz boost, η invariant).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KerrSchild {
    pub mass: f64,
    pub spin: f64,
    pub position: [f64; 3],
    pub velocity: [f64; 3],
}

impl KerrSchild {
    pub fn schwarzschild(mass: f64) -> Self {
        Self { mass, spin: 0.0, position: [0.0; 3], velocity: [0.0; 3] }
    }

    /// The centre at time t.
    pub fn centre(&self, t: f64) -> [f64; 3] {
        std::array::from_fn(|i| self.position[i] + self.velocity[i] * t)
    }

    /// The distance from the centre to the nearest point of the horizon, at one time of these coordinates. At rest the horizon is the spheroid
    /// (x² + y²)/(r₊² + a²) + z²/r₊² = 1 with r₊ = M + √(M² − a²); motion flattens it along the velocity by 1/γ.
    pub fn nearest_horizon(&self) -> f64 {
        let r = self.mass + (self.mass * self.mass - self.spin * self.spin).sqrt();
        let v2 = self.velocity.iter().map(|v| v * v).sum::<f64>();
        if v2 == 0.0 {
            return r;
        }
        // x ↦ x + (γ − 1)(n·x)n takes the surface to the spheroid, which gives a quadratic form whose largest eigenvalue is 1/distance². It belongs to the
        // plane of the axis and the velocity: across it the form has the spheroid's smallest value
        let (across, along) = (1.0 / (r * r + self.spin * self.spin), 1.0 / (r * r));
        let g = 1.0 / (1.0 - v2).sqrt() - 1.0;
        let (nz2, np2) = (self.velocity[2] * self.velocity[2] / v2, 1.0 - self.velocity[2] * self.velocity[2] / v2);
        let (b, c) = ([1.0 + g * np2, 1.0 + g * nz2], g * (np2 * nz2).max(0.0).sqrt());
        let m = [across * b[0] * b[0] + along * c * c, across * c * c + along * b[1] * b[1]];
        let mixed = c * (across * b[0] + along * b[1]);
        let most = 0.5 * (m[0] + m[1]) + (0.25 * (m[0] - m[1]).powi(2) + mixed * mixed).sqrt();
        1.0 / most.sqrt()
    }

    /// H and l_a in the rest frame at the rest-frame position x.
    fn rest(&self, x: [f64; 3]) -> (f64, [f64; 4]) {
        let (m, a) = (self.mass, self.spin);
        let rho2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        let b = rho2 - a * a;
        let r2 = 0.5 * b + (0.25 * b * b + a * a * x[2] * x[2]).sqrt();
        let r = r2.sqrt();
        let hh = m * r * r2 / (r2 * r2 + a * a * x[2] * x[2]);
        let l = [1.0, (r * x[0] + a * x[1]) / (r2 + a * a), (r * x[1] - a * x[0]) / (r2 + a * a), x[2] / r];
        (hh, l)
    }
}

/// The boost: Λ^c_a (rows c: rest frame, columns a: lab) and the rest-frame event of the lab event (t, x).
fn boost(velocity: [f64; 3], position: [f64; 3], t: f64, x: [f64; 3]) -> ([[f64; 4]; 4], [f64; 4]) {
    let v = velocity;
    let v2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    let mut lam = [[0.0; 4]; 4];
    let y = [x[0] - position[0], x[1] - position[1], x[2] - position[2]];
    if v2 == 0.0 {
        for a in 0..4 {
            lam[a][a] = 1.0;
        }
        return (lam, [t, y[0], y[1], y[2]]);
    }
    let gam = 1.0 / (1.0 - v2).sqrt();
    lam[0][0] = gam;
    for i in 0..3 {
        lam[0][i + 1] = -gam * v[i];
        lam[i + 1][0] = -gam * v[i];
        for j in 0..3 {
            lam[i + 1][j + 1] = if i == j { 1.0 } else { 0.0 } + (gam - 1.0) * v[i] * v[j] / v2;
        }
    }
    let ev = [t, y[0], y[1], y[2]];
    let mut out = [0.0; 4];
    for c in 0..4 {
        for a in 0..4 {
            out[c] += lam[c][a] * ev[a];
        }
    }
    (lam, out)
}

impl Spacetime for KerrSchild {
    fn metric(&self, t: f64, x: [f64; 3]) -> [f64; 10] {
        let (lam, ev) = boost(self.velocity, self.position, t, x);
        let (hh, lr) = self.rest([ev[1], ev[2], ev[3]]);
        let mut l = [0.0; 4];
        for a in 0..4 {
            for c in 0..4 {
                l[a] += lam[c][a] * lr[c];
            }
        }
        let eta = [-1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0];
        let mut g = [0.0; 10];
        for (k, &(a, b)) in PAIRS.iter().enumerate() {
            g[k] = eta[k] + 2.0 * hh * l[a] * l[b];
        }
        g
    }
}

/// A black hole without spin in harmonic coordinates that are regular through the future horizon (Cook & Scheel 1997, PRD 56, 4775; Cook 2000,
/// Living Rev. Relativ. 3, 5, gr-qc/0007085, Eqs. 95–103 with a = Q = 0; derived in verification/harmonic-start-0.19/PLAN.md): with the areal
/// radius R, r = R − M and t = T + 2M ln|1 − 2M/R| (T the static time), n^i = x^i/r and s = 2M/R,
/// g_tt = −(1 − s), g_ti = s² n_i, g_ij = (R/r)² (δ_ij − n_i n_j) + (1 + s)(1 + s²) n_i n_j.
///
/// The horizon is at r = M, and the coordinates end at r = 0. Moving with a constant velocity it is the Lorentz boost of this, as [`KerrSchild`]
/// is of its own, and harmonic too: the gauge source is 0.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HarmonicSchwarzschild {
    pub mass: f64,
    pub position: [f64; 3],
    pub velocity: [f64; 3],
}

impl Spacetime for HarmonicSchwarzschild {
    fn metric(&self, t: f64, x: [f64; 3]) -> [f64; 10] {
        let (lam, ev) = boost(self.velocity, self.position, t, x);
        let r = (ev[1] * ev[1] + ev[2] * ev[2] + ev[3] * ev[3]).sqrt();
        let n = [ev[1] / r, ev[2] / r, ev[3] / r];
        let areal = r + self.mass;
        let s = 2.0 * self.mass / areal;
        let across = (areal / r) * (areal / r);
        let along = (1.0 + s) * (1.0 + s * s) - across;
        let mut rest = [[0.0; 4]; 4];
        rest[0][0] = s - 1.0;
        for i in 0..3 {
            rest[0][i + 1] = s * s * n[i];
            rest[i + 1][0] = rest[0][i + 1];
            for j in 0..3 {
                rest[i + 1][j + 1] = along * (n[i] * n[j]) + if i == j { across } else { 0.0 };
            }
        }
        if self.velocity == [0.0; 3] {
            return PAIRS.map(|(a, b)| rest[a][b]);
        }
        PAIRS.map(|(a, b)| (0..4).flat_map(|c| (0..4).map(move |d| (c, d))).map(|(c, d)| lam[c][a] * lam[d][b] * rest[c][d]).sum())
    }
    fn harmonic(&self) -> bool {
        true
    }
}

/// The robust-stability test's data (Alcubierre et al. 2004, Sec. 4.1): flat space plus noise of amplitude
/// 10⁻¹⁰/ρ² on ψ and Q (xorshift, as [`crate::spacetime::testbeds::initial_grid`]); the gauge source 0.
pub fn add_noise(data: &mut [f64], rho: usize) {
    let amp = 1e-10 / (rho * rho) as f64;
    let mut state: u64 = 0x9E37_79B9_7F4A_7C15 ^ rho as u64;
    for (i, v) in data.iter_mut().enumerate() {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        if i % NF >= 20 {
            continue;
        }
        *v += amp * (2.0 * (state >> 11) as f64 / (1u64 << 53) as f64 - 1.0);
    }
}
