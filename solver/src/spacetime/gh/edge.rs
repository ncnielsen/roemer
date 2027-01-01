//! The constraint-preserving outer edge: what the outermost points add to ∂_t Q_ab.
//!
//! Sources: Lindblom et al. 2006 (gr-qc/0512093, Sec. 5) for the method, the constraints and the gravitational wave; Rinne, Lindblom &
//! Scheel 2007 (arXiv:0704.0782) for the coordinates. They write first-order equations; the form for second-order ones, derived from the
//! papers, is in `context_ai_assisted_development/08_documentation/spec_harmonic_edge_0.20.md`, whose sections 3 to 5 and 10 this file follows.
//!
//! The ordinary equations with one-sided differences give X_ab = ∂_t Q_ab. The second derivative of ψ_ab along the normal, which no point
//! outside supports, is then replaced by the one for which, along the outgoing direction d^a = t^a + n^a,
//!
//! - a violation of the constraints goes out and none comes in: D C_a + C_a/r + ½γ₀ (C_a − t_a d^b C_b) = 0, D = d^a ∂_a;
//! - the coordinates' part obeys (D + 3/r)(D + 1/r)(ψ − η)_ab = its value for the given solution;
//! - the gravitational wave's part Ψ₀, R_acbe d^c d^e without trace on the surface, has its value for the given solution.

use super::equations::{point, GhDerivs, GhParams, Numbers, G, PAIRS, Q, SYM3, SYM4};
use crate::spacetime::real::Real;

/// What is given for the part of the gravitational wave.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EdgeWave {
    /// The Weyl scalar Ψ₀ (Lindblom et al. 2006).
    Weyl,
    /// The same condition on the metric as for the coordinates' part.
    Metric,
}

/// The directions at a point of the edge.
struct Frame<T> {
    /// d^a = t^a + n^a and d_a.
    d: [T; 4],
    d_low: [T; 4],
    /// m^a = t^a − n^a and m_a.
    m: [T; 4],
    m_low: [T; 4],
    /// P_ab, P^ab, and P_a^c at `[a][c]`.
    low: [[T; 4]; 4],
    up: [[T; 4]; 4],
    mixed: [[T; 4]; 4],
    /// ½ α (α + β^i n_i).
    factor: T,
}

/// Σ_a v_a w_a.
fn dot<T: Real>(v: &[T; 4], w: &[T; 4]) -> T {
    v[0] * w[0] + v[1] * w[1] + v[2] * w[2] + v[3] * w[3]
}

/// P_a^c P_b^d S_cd − ½ P_ab P^cd S_cd of a symmetric S.
fn wave_part<T: Real>(f: &Frame<T>, s: &[T; 10]) -> [T; 10] {
    let n = T::c;
    let half: [[T; 4]; 4] = std::array::from_fn(|a| std::array::from_fn(|d| dot(&f.mixed[a], &std::array::from_fn(|c| s[SYM4[c][d]]))));
    let mut trace = n(0.0);
    for c in 0..4 {
        trace += dot(&f.up[c], &std::array::from_fn(|d| s[SYM4[c][d]]));
    }
    PAIRS.map(|(a, b)| dot(&half[a], &f.mixed[b]) - n(0.5) * f.low[a][b] * trace)
}

/// The directions, what the condition on the constraints leaves (K_a), and the tensor W_ab: W_ab d^b is the coordinates' part, and W_ab on the
/// surface without trace is the wave's.
struct Parts<T> {
    frame: Frame<T>,
    k: [T; 4],
    w: [T; 10],
}

/// `rate`: ∂_t Q_ab of the ordinary equations; `x`: the place from the grid's centre, at the distance `r`.
fn parts<T: Real>(u: &[T], d: &GhDerivs<T>, rate: &[T; 10], p: &Numbers<T>, x: &[T; 3], r: T, wave: EdgeWave) -> Parts<T> {
    let n = T::c;
    let pt = point(u, d, p);
    let s = &pt.s;
    // the unit normal of the sphere through the point, in the slice
    let raised: [T; 3] = std::array::from_fn(|i| s.gup[i][0] * x[0] + s.gup[i][1] * x[1] + s.gup[i][2] * x[2]);
    let inverse = n(1.0) / (raised[0] * x[0] + raised[1] * x[1] + raised[2] * x[2]).sqrt();
    let normal: [T; 4] = [n(0.0), raised[0] * inverse, raised[1] * inverse, raised[2] * inverse];
    let along = (s.beta_up[0] * x[0] + s.beta_up[1] * x[1] + s.beta_up[2] * x[2]) * inverse;
    let normal_low: [T; 4] = [along, x[0] * inverse, x[1] * inverse, x[2] * inverse];
    let ialpha = n(1.0) / s.alpha;
    let t: [T; 4] = [ialpha, -s.beta_up[0] * ialpha, -s.beta_up[1] * ialpha, -s.beta_up[2] * ialpha];
    let t_low: [T; 4] = [-s.alpha, n(0.0), n(0.0), n(0.0)];
    let one = |a: usize, b: usize| n(if a == b { 1.0 } else { 0.0 });
    let f = Frame {
        d: std::array::from_fn(|a| t[a] + normal[a]),
        d_low: std::array::from_fn(|a| t_low[a] + normal_low[a]),
        m: std::array::from_fn(|a| t[a] - normal[a]),
        m_low: std::array::from_fn(|a| t_low[a] - normal_low[a]),
        low: std::array::from_fn(|a| std::array::from_fn(|b| s.g[a][b] + t_low[a] * t_low[b] - normal_low[a] * normal_low[b])),
        up: std::array::from_fn(|a| std::array::from_fn(|b| s.gi[a][b] + t[a] * t[b] - normal[a] * normal[b])),
        mixed: std::array::from_fn(|a| std::array::from_fn(|c| one(a, c) + t_low[a] * t[c] - normal_low[a] * normal[c])),
        factor: n(0.5) * s.alpha * (s.alpha + along),
    };
    // ∂_c ∂_e ψ of component k
    let second = |c: usize, e: usize, k: usize| match (c, e) {
        (0, 0) => rate[k],
        (0, i) | (i, 0) => d.dq[i - 1][k],
        (i, j) => d.ddg[SYM3[i - 1][j - 1]][k],
    };
    // D ψ, ∂_e D ψ (d^c held) and D D ψ
    let first: [T; 10] = std::array::from_fn(|k| dot(&f.d, &std::array::from_fn(|c| pt.dg[c][PAIRS[k].0][PAIRS[k].1])));
    let of_first: [[T; 10]; 4] = std::array::from_fn(|e| std::array::from_fn(|k| dot(&f.d, &std::array::from_fn(|c| second(c, e, k)))));
    let twice: [T; 10] = std::array::from_fn(|k| dot(&f.d, &std::array::from_fn(|e| of_first[e][k])));

    // the constraints: C_a and D C_a = D H_a + (D g^be) Γ_abe + g^be D Γ_abe
    let c: [T; 4] = std::array::from_fn(|a| pt.hh[a] + pt.trace[a]);
    let lifted: [[T; 4]; 4] = std::array::from_fn(|b| std::array::from_fn(|q| dot(&s.gi[b], &std::array::from_fn(|q2| first[SYM4[q2][q]]))));
    let inverse_change: [[T; 4]; 4] = std::array::from_fn(|b| std::array::from_fn(|e| -dot(&lifted[b], &s.gi[e])));
    let iradius = n(1.0) / r;
    let outward = dot(&f.d, &c);
    let k: [T; 4] = std::array::from_fn(|a| {
        let mut v = dot(&f.d, &std::array::from_fn(|q| pt.dh[q][a]));
        for b in 0..4 {
            for e in 0..4 {
                let of_gamma = n(0.5) * (of_first[b][SYM4[a][e]] + of_first[e][SYM4[a][b]] - of_first[a][SYM4[b][e]]);
                v += inverse_change[b][e] * pt.gam[a][b][e] + s.gi[b][e] * of_gamma;
            }
        }
        v + c[a] * iradius + n(0.5) * p.gamma0 * (c[a] - t_low[a] * outward)
    });

    // the coordinates, and the wave by the metric
    let coordinates: [T; 10] = std::array::from_fn(|k| {
        let away = u[G + k] - n(super::grid::GhGrid::flat(G + k));
        -(twice[k] + n(4.0) * iradius * first[k] + n(2.0) * iradius * iradius * away)
    });
    let w = match wave {
        EdgeWave::Metric => coordinates,
        EdgeWave::Weyl => {
            // R_acbe d^c d^e = ½ (d^e ∂_b D g_ae + d^c ∂_a D g_cb − d^c d^e ∂_a ∂_b g_ce − D D g_ab) + Γ_fcb Γ^f_ae d^c d^e − Γ_fce Γ^f_ab d^c d^e
            let with_d: [[T; 4]; 4] = std::array::from_fn(|q| std::array::from_fn(|b| dot(&f.d, &std::array::from_fn(|c| pt.gam[q][c][b]))));
            let lifted: [[T; 4]; 4] = std::array::from_fn(|q| std::array::from_fn(|a| dot(&s.gi[q], &std::array::from_fn(|o| with_d[o][a]))));
            let both: [T; 4] = std::array::from_fn(|q| dot(&with_d[q], &f.d));
            let both_up: [T; 4] = std::array::from_fn(|q| dot(&s.gi[q], &both));
            let along_d: [[T; 4]; 4] = std::array::from_fn(|q| std::array::from_fn(|a| dot(&f.d, &std::array::from_fn(|e| of_first[q][SYM4[a][e]]))));
            let curvature = PAIRS.map(|(a, b)| {
                let mut on_d = n(0.0);
                for c in 0..4 {
                    on_d += f.d[c] * dot(&f.d, &std::array::from_fn(|e| second(a, b, SYM4[c][e])));
                }
                let mut v = n(0.5) * (along_d[b][a] + along_d[a][b] - on_d - twice[SYM4[a][b]]);
                v += dot(&std::array::from_fn(|q| with_d[q][b]), &std::array::from_fn(|q| lifted[q][a]));
                v - dot(&std::array::from_fn(|q| pt.gam[q][a][b]), &both_up)
            });
            let (of_metric, of_curvature) = (wave_part(&f, &coordinates), wave_part(&f, &curvature));
            std::array::from_fn(|k| coordinates[k] - of_metric[k] + n(2.0) * of_curvature[k])
        }
    };
    Parts { frame: f, k, w }
}

/// What a point of the edge adds to ∂_t Q_ab; `given`: W_ab of the given solution.
#[allow(clippy::too_many_arguments)]
fn change<T: Real>(u: &[T], d: &GhDerivs<T>, rate: &[T; 10], p: &Numbers<T>, x: &[T; 3], r: T, wave: EdgeWave, given: &[T; 10]) -> [T; 10] {
    let n = T::c;
    let Parts { frame: f, k, w } = parts(u, d, rate, p, x, r, wave);
    let w: [T; 10] = std::array::from_fn(|c| w[c] - given[c]);
    let g: [T; 4] = std::array::from_fn(|a| dot(&f.d, &std::array::from_fn(|b| w[SYM4[a][b]])));
    let (gd, gm, kd, km) = (dot(&g, &f.d), dot(&g, &f.m), dot(&k, &f.d), dot(&k, &f.m));
    let on = |v: &[T; 4]| -> [T; 4] { std::array::from_fn(|a| dot(&f.mixed[a], v)) };
    let (g_on, k_on, wave) = (on(&g), on(&k), wave_part(&f, &w));
    let (dl, ml) = (&f.d_low, &f.m_low);
    std::array::from_fn(|c| {
        let (a, b) = PAIRS[c];
        let mut v = n(0.25) * (gd * ml[a] * ml[b] + gm * (ml[a] * dl[b] + dl[a] * ml[b]) + n(2.0) * km * dl[a] * dl[b]);
        v += -n(0.5) * (ml[a] * g_on[b] + ml[b] * g_on[a]) - (dl[a] * k_on[b] + dl[b] * k_on[a]);
        v += f.low[a][b] * kd + wave[c];
        f.factor * v
    })
}

/// A point of the edge: the fields, their derivatives, ∂_t Q_ab of the ordinary equations, and the place from the grid's centre.
pub(super) struct EdgePoint<'a> {
    pub u: &'a [f64],
    pub d: GhDerivs,
    pub rate: [f64; 10],
    pub x: [f64; 3],
}

impl EdgePoint<'_> {
    fn radius(&self) -> f64 {
        (self.x[0] * self.x[0] + self.x[1] * self.x[1] + self.x[2] * self.x[2]).sqrt()
    }
    /// What the point adds to ∂_t Q_ab.
    pub fn change(&self, p: &GhParams, wave: EdgeWave, given: &[f64; 10]) -> [f64; 10] {
        change(self.u, &self.d, &self.rate, &p.numbers(), &self.x, self.radius(), wave, given)
    }
    /// W_ab, which a given solution is asked for.
    pub fn given(&self, p: &GhParams, wave: EdgeWave) -> [f64; 10] {
        parts(self.u, &self.d, &self.rate, &p.numbers(), &self.x, self.radius(), wave).w
    }
    /// What is left of the condition on the constraints, and W_ab, after ∂_t Q_ab and ∂_n∂_n ψ_ab have changed: for the tests.
    #[cfg(test)]
    pub fn left(&self, p: &GhParams, wave: EdgeWave) -> ([f64; 4], [f64; 10]) {
        let all = parts(self.u, &self.d, &self.rate, &p.numbers(), &self.x, self.radius(), wave);
        (all.k, all.w)
    }
}

const _: () = assert!(Q == 10);
