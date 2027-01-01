//! Stage S3 (docs/plan_shells_s3_rest.md, docs/plan_shells_s3_motion.md): one black hole with Einstein's equations on the shell of
//! `crate::shell`, alone or overlapping a Cartesian box, at rest or moving along x.
//!
//! Evolved are the 20 fields g_ab and Q_ab = ∂_t g_ab of the solver's second-order generalized harmonic system (`gh::equations`, called unchanged);
//! the gauge source H_a is the exact data's, frozen. Inertial Cartesian components on both grids. On the shell the differences are taken
//! along q = (R, ξ, η) and turned into Cartesian derivatives with ∂_iq^a and ∂_i∂_jq^a. Same points, stencils, interpolation, inner
//! edge, dissipation and time step as `crate::shell` (variant V1).
//!
//! Motion: the shell's points are fixed in the hole's rest frame X = (γ(x − vt), y, z), R = |X|, so edges and cut are contracted with the hole, and
//! v∂_x of every evolved field is added on the shell. The box's lattice stands still. During a step its points keep their division into evolved ones,
//! ghosts (cut − 3γh ≤ R < cut) and unused ones; the interpolation weights are made anew at every stage. After a step: all ghosts at the new time under the
//! old division, the window moves on if it must, the new division, all ghosts again. `crate::gh_motion` has the saved state, the horizon and the tests.
//! At rest (`motion` false) weights and division are made once.
//!
//! Variants: W0 no cure; W1 the solver's shift term Σ_a (β^a)² δ⁶_a g/(12Δ_a²) in ∂_tQ, along the grid's own directions; W2 evolves
//! P = Q − β^i∂_i g instead of Q.
//!
//! The box holds z ≥ 0; the mirror image flips the components with an odd number of z indices.

use crate::exact::{Exact, Hole, Moving};
use numerical_relativity::spacetime::gh::data::{fields, KerrSchild};
use numerical_relativity::spacetime::gh::equations::{constraint, rhs_point, split, GhDerivs, GhParams, NF};
use rayon::prelude::*;
use std::f64::consts::FRAC_PI_4;

pub(crate) const G: usize = 3;
/// Evolved fields: g_ab (0..10) and Q_ab or P_ab (10..20).
pub const NE: usize = 20;
pub(crate) type U = [f64; NE];
pub(crate) const EVOLVED: u8 = 1;
const GHOST: u8 = 2;
const BOUNDARY: u8 = 3;
const MIRROR: u8 = 4;
const HOLE: u8 = 0;
/// Signs under z → −z: g_ab in the order tt, tx, ty, tz, xx, xy, xz, yy, yz, zz, then Q; and H_a.
pub(crate) const PAR: U = [1., 1., 1., -1., 1., 1., -1., 1., -1., 1., 1., 1., 1., -1., 1., 1., -1., 1., -1., 1.];
const PARH: [f64; 4] = [1., 1., 1., -1.];
/// (i, j) in the order xx, xy, xz, yy, yz, zz.
const S3: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cure {
    W0,
    W1,
    W2,
}

#[derive(Clone, Debug)]
pub struct Params {
    pub hole: Hole,
    /// Speed along x, not negative.
    pub v: f64,
    /// Weights and division made anew at every stage and step; needed for v > 0, and at v = 0 the same to the last bit (test F1b).
    pub motion: bool,
    /// Control a: the shell's advection times this.
    pub advect: f64,
    /// Control c: released points start from the shell's value of one step earlier.
    pub late_release: bool,
    /// > 0: a box that does not follow the hole and reaches this much further ahead (test F6).
    pub ahead: f64,
    /// The measures' smooth weight: 0 below the first radius, 1 above the second.
    pub weight: [f64; 2],
    pub cure: Cure,
    pub n_per_m: usize,
    pub r_in: f64,
    pub r_cut: f64,
    pub r_out: f64,
    pub half: f64,
    pub cartesian: bool,
    pub sigma_ko: f64,
    pub courant: f64,
    pub gamma0: f64,
    pub sponge_w: f64,
    pub sponge_sigma: f64,
}

impl Params {
    /// The plan's numbers.
    pub fn plan(spin: f64, cure: Cure, n_per_m: usize, cartesian: bool) -> Params {
        let hole = Hole::KerrSchild(spin);
        Params { hole, v: 0.0, motion: false, advect: 1.0, late_release: false, ahead: 0.0, weight: [1.7, 2.1], cure, n_per_m, r_in: 1.3, r_cut: 2.0, r_out: 2.55, half: 5.0, cartesian, sigma_ko: 0.3, courant: 0.25, gamma0: 1.0, sponge_w: 1.5, sponge_sigma: 20.0 }
    }

    /// The numbers of docs/plan_shells_s3_motion.md.
    pub fn moving(hole: Hole, v: f64, cure: Cure, n_per_m: usize, cartesian: bool) -> Params {
        let mut p = Params { hole, v, motion: true, ..Params::plan(0.0, cure, n_per_m, cartesian) };
        if hole == Hole::Harmonic {
            (p.r_in, p.r_cut, p.r_out, p.weight) = (0.6, 1.3, 1.85, [0.7, 1.1]);
        }
        p
    }
}

#[inline]
fn lag6(t: f64) -> [f64; 6] {
    const D: [f64; 6] = [-120.0, 24.0, -12.0, 12.0, -24.0, 120.0];
    std::array::from_fn(|i| (0..6).filter(|&j| j != i).map(|j| t - j as f64).product::<f64>() / D[i])
}

struct AngGhost {
    ab: usize,
    p: usize,
    first: usize,
    step: usize,
    w: [f64; 6],
}

/// A 6 × 6 × 6 interpolation: target, first source, strides, weights, and whether the source is the mirror image.
pub(crate) struct Interp {
    to: usize,
    from: usize,
    w: [[f64; 6]; 3],
    flip: bool,
}

pub struct Sim {
    pub p: Params,
    pub h: f64,
    pub dt: f64,
    pub t: f64,
    pub(crate) steps: usize,
    pub(crate) mv: Moving,
    /// Exact values by formula at any time; otherwise stored once (Kerr–Schild at rest, the solver's data).
    analytic: bool,
    /// Cells the window has moved on.
    pub(crate) win: i64,
    /// Points released by the last step, and by all.
    pub released: Vec<usize>,
    pub released_total: usize,
    pub na: usize,
    pub nr: usize,
    pub(crate) m: usize,
    dang: f64,
    /// Points of the box along y, z ≥ 0 and x (ghosts included).
    pub n: usize,
    pub nz: usize,
    pub nx: usize,
    pub su: Vec<U>,
    pub cu: Vec<U>,
    /// The exact fields (g, Q or P) where they are evolved or prescribed.
    se: Vec<U>,
    ce: Vec<U>,
    /// H_a and ∂_iH_a.
    sh: Vec<[f64; 16]>,
    ch: Vec<[f64; 16]>,
    pub(crate) kind: Vec<u8>,
    ghosts: Vec<usize>,
    ang: Vec<Vec<AngGhost>>,
    to_cart: Vec<Interp>,
    to_shell: Vec<Interp>,
    boundary: Vec<usize>,
    sponge: Vec<f64>,
    gh: GhParams,
    work: Vec<Vec<U>>,
}

/// First, second (diagonal and mixed) and sixth differences of a point's fields along the three index directions.
pub(crate) struct D<const N: usize> {
    d1: [[f64; N]; 3],
    /// (00, 01, 02, 11, 12, 22)
    d2: [[f64; N]; 6],
    d6: [[f64; N]; 3],
}

#[inline]
fn first<const N: usize>(u: &[[f64; N]], q: usize, s: usize, d: f64) -> [f64; N] {
    let (a, b, c, e) = (&u[q - 2 * s], &u[q - s], &u[q + s], &u[q + 2 * s]);
    let i12 = 1.0 / (12.0 * d);
    std::array::from_fn(|f| (a[f] - e[f] + 8.0 * (c[f] - b[f])) * i12)
}

#[inline]
fn diffs(u: &[U], q: usize, s: [usize; 3], d: [f64; 3]) -> D<NE> {
    let mut o = D { d1: [[0.0; NE]; 3], d2: [[0.0; NE]; 6], d6: [[0.0; NE]; 3] };
    let v0 = &u[q];
    for a in 0..3 {
        let st = s[a];
        let (m3, m2, m1, p1, p2, p3) = (&u[q - 3 * st], &u[q - 2 * st], &u[q - st], &u[q + st], &u[q + 2 * st], &u[q + 3 * st]);
        let (i1, i2) = (1.0 / (12.0 * d[a]), 1.0 / (12.0 * d[a] * d[a]));
        let e = [0, 3, 5][a];
        for f in 0..NE {
            o.d1[a][f] = (m2[f] - p2[f] + 8.0 * (p1[f] - m1[f])) * i1;
            o.d6[a][f] = m3[f] + p3[f] - 6.0 * (m2[f] + p2[f]) + 15.0 * (m1[f] + p1[f]) - 20.0 * v0[f];
        }
        for f in 0..10 {
            o.d2[e][f] = (16.0 * (m1[f] + p1[f]) - m2[f] - p2[f] - 30.0 * v0[f]) * i2;
        }
    }
    const C: [(isize, f64); 4] = [(-2, 1.0), (-1, -8.0), (1, 8.0), (2, -1.0)];
    for (e, a, b) in [(1, 0, 1), (2, 0, 2), (4, 1, 2)] {
        let i = 1.0 / (144.0 * d[a] * d[b]);
        for (ka, wa) in C {
            for (kb, wb) in C {
                let v = &u[(q as isize + ka * s[a] as isize + kb * s[b] as isize) as usize];
                let w = wa * wb * i;
                for f in 0..10 {
                    o.d2[e][f] += w * v[f];
                }
            }
        }
    }
    o
}

/// ∂_iq^a (`jac[a][i]`) and ∂_i∂_jq^a (`hes[a][ij]`) at y on a patch with axis `ax`; q = (R, ξ, η).
pub(crate) fn map_derivs(ax: usize, y: [f64; 3]) -> ([[f64; 3]; 3], [[f64; 6]; 3]) {
    let r = (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).sqrt();
    let mut jac = [[0.0; 3]; 3];
    let mut full = [[[0.0; 3]; 3]; 3];
    for i in 0..3 {
        jac[0][i] = y[i] / r;
        for j in 0..3 {
            full[0][i][j] = (if i == j { 1.0 } else { 0.0 } - y[i] * y[j] / (r * r)) / r;
        }
    }
    for a in 1..3 {
        let v = (ax + a) % 3;
        let (yu, yv) = (y[ax], y[v]);
        let s = yu * yu + yv * yv;
        jac[a][ax] = -yv / s;
        jac[a][v] = yu / s;
        full[a][ax][ax] = 2.0 * yu * yv / (s * s);
        full[a][v][v] = -full[a][ax][ax];
        full[a][ax][v] = (yv * yv - yu * yu) / (s * s);
        full[a][v][ax] = full[a][ax][v];
    }
    let mut hes = [[0.0; 6]; 3];
    for a in 0..3 {
        for (e, (i, j)) in S3.into_iter().enumerate() {
            hes[a][e] = full[a][i][j];
        }
    }
    (jac, hes)
}

/// The solver's derivative block from differences along q: g, the second slot, and the frozen H's derivatives.
#[inline]
fn cartesian_derivs(d: &D<NE>, h: &[f64; 16], jac: &[[f64; 3]; 3], hes: &[[f64; 6]; 3]) -> GhDerivs {
    let mut o = GhDerivs::default();
    for i in 0..3 {
        for a in 0..3 {
            let j = jac[a][i];
            for f in 0..10 {
                o.dg[i][f] += j * d.d1[a][f];
                o.dq[i][f] += j * d.d1[a][10 + f];
            }
        }
        for c in 0..4 {
            o.dh[i][c] = h[4 + 4 * i + c];
        }
    }
    const E: [[usize; 3]; 3] = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];
    for (e, (i, j)) in S3.into_iter().enumerate() {
        for a in 0..3 {
            for b in 0..3 {
                let w = jac[a][i] * jac[b][j];
                let s = &d.d2[E[a][b]];
                for f in 0..10 {
                    o.ddg[e][f] += w * s[f];
                }
            }
            let w = hes[a][e];
            for f in 0..10 {
                o.ddg[e][f] += w * d.d1[a][f];
            }
        }
    }
    o
}

/// ∂β^j along the direction whose metric derivative is `d` (also for ∂_t, with Q): γ^jk(∂β_k − ∂γ_kl β^l).
#[inline]
fn d_shift(gup: &[[f64; 3]; 3], b: &[f64; 3], d: &[f64]) -> [f64; 3] {
    const T: [usize; 3] = [1, 2, 3];
    const E: [[usize; 3]; 3] = [[4, 5, 6], [5, 7, 8], [6, 8, 9]];
    let v: [f64; 3] = std::array::from_fn(|k| d[T[k]] - (0..3).map(|l| d[E[k][l]] * b[l]).sum::<f64>());
    std::array::from_fn(|j| (0..3).map(|k| gup[j][k] * v[k]).sum())
}

/// From P and ∂_iP (in the Q slots) to Q and ∂_iQ, with the same second differences as the equations use, so that ββ∂∂g cancels.
pub(crate) fn rebuild_q(u: &mut [f64; NF], d: &mut GhDerivs) -> ([[f64; 3]; 3], [f64; 3]) {
    let s = split(&u[..10]);
    let b = s.beta_up;
    const E: [[usize; 3]; 3] = [[0, 1, 2], [1, 3, 4], [2, 4, 5]];
    for i in 0..3 {
        let db = d_shift(&s.gup, &b, &d.dg[i]);
        for f in 0..10 {
            for j in 0..3 {
                d.dq[i][f] += db[j] * d.dg[j][f] + b[j] * d.ddg[E[i][j]][f];
            }
        }
    }
    for f in 0..10 {
        for j in 0..3 {
            u[10 + f] += b[j] * d.dg[j][f];
        }
    }
    (s.gup, b)
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Diag {
    pub t: f64,
    /// RMS over the weighted volume: all ten g_ab, and C_a.
    pub metric: f64,
    pub constraint: f64,
    /// Largest error of any g_ab on the whole shell and on the box (sponge included).
    pub shell_max: f64,
    pub box_max: f64,
    /// Radius of the largest error on the shell.
    pub shell_max_r: f64,
    /// Smallest inward speed of the slowest signal at the inner edge; negative: signals enter.
    pub edge: f64,
}

/// H_a and ∂_iH_a in the order of the stored source.
#[inline]
fn source(e: &Exact) -> [f64; 16] {
    let mut o = [0.0; 16];
    o[..4].copy_from_slice(&e.h);
    for i in 0..3 {
        o[4 + 4 * i..8 + 4 * i].copy_from_slice(&e.dh[i]);
    }
    o
}

/// Smooth weight: 0 below w[0], 1 above w[1].
fn weight(r: f64, w: [f64; 2]) -> f64 {
    let x = ((r - w[0]) / (w[1] - w[0])).clamp(0.0, 1.0);
    x * x * x * (10.0 - 15.0 * x + 6.0 * x * x)
}

impl Sim {
    pub fn new(p: Params) -> Sim {
        let h = 1.0 / p.n_per_m as f64;
        let nr = ((p.r_out - p.r_in) / h).round() as usize;
        assert!(((p.r_out - p.r_in) - nr as f64 * h).abs() < 1e-9, "shell thickness not a multiple of h");
        let na = 2 * p.n_per_m;
        let m = na + 2 * G;
        let (n, nz) = if p.cartesian { ((2.0 * p.half / h).round() as usize + 1 + 2 * G, (p.half / h).round() as usize + 1 + 2 * G) } else { (0, 0) };
        let nx = if p.cartesian { n + (p.ahead / h).round() as usize } else { 0 };
        let nb = nx * n * nz;
        assert!(p.v >= 0.0 && (p.motion || p.v == 0.0), "a moving hole needs motion, towards +x");
        let (mv, analytic) = (Moving::new(p.hole, p.v), p.v != 0.0 || p.hole == Hole::Harmonic);
        let spin = if let Hole::KerrSchild(a) = p.hole { a } else { 0.0 };
        let ks = KerrSchild { mass: 1.0, spin, position: [0.0; 3], velocity: [0.0; 3] };
        let gh = GhParams { gamma0: p.gamma0, velocity: [p.v, 0.0, 0.0], ..Default::default() };
        let ns = 6 * (nr + 1 + 2 * G) * m * m;
        let nan = [f64::NAN; NE];
        let mut s = Sim {
            h,
            dt: p.courant * h,
            t: 0.0,
            steps: 0,
            mv,
            analytic,
            win: 0,
            released: Vec::new(),
            released_total: 0,
            na,
            nr,
            m,
            dang: 2.0 * FRAC_PI_4 / na as f64,
            n,
            nz,
            nx,
            su: Vec::new(),
            cu: Vec::new(),
            se: vec![nan; ns],
            ce: if analytic { Vec::new() } else { vec![nan; nb] },
            sh: vec![[f64::NAN; 16]; ns],
            ch: Vec::new(),
            kind: vec![HOLE; nb],
            ghosts: Vec::new(),
            ang: Vec::new(),
            to_cart: Vec::new(),
            to_shell: Vec::new(),
            boundary: Vec::new(),
            sponge: vec![0.0; nb],
            gh,
            work: Vec::new(),
            p,
        };
        s.ang = (0..6).map(|q| s.angular_ghosts(q)).collect();
        // the box's points
        for q in 0..nb {
            let (i, j, k) = (q / (n * nz), (q / nz) % n, q % nz);
            s.kind[q] = if k < G {
                MIRROR
            } else if i < G || i >= nx - G || j < G || j >= n - G || k >= nz - G {
                s.boundary.push(q);
                BOUNDARY
            } else {
                let (w, l) = (s.p.sponge_w, s.p.half);
                let mut x = s.cpos(q);
                x[0] = if x[0] > s.p.ahead { x[0] - s.p.ahead } else { x[0].min(0.0) };
                s.sponge[q] = s.p.sponge_sigma * x.iter().map(|x| ((x.abs() - (l - w)) / w).max(0.0).powi(6)).sum::<f64>();
                EVOLVED
            };
        }
        s.divide(None);
        s.locate_ghosts(0.0);
        if analytic {
            let w2 = s.p.cure == Cure::W2;
            let v: Vec<Option<Exact>> = (0..ns)
                .into_par_iter()
                .map(|q| {
                    let (p, i, a, b) = s.sinv(q);
                    let ok = |a: usize| (G..G + na).contains(&a);
                    (ok(a) && ok(b) && i >= G).then(|| mv.at(s.offset(s.spos(p, i, a, b))))
                })
                .collect();
            for (q, e) in v.iter().enumerate() {
                if let Some(e) = e {
                    s.se[q] = e.state(w2);
                    s.sh[q] = source(e);
                }
            }
            s.su = s.se.clone();
            s.cu = vec![nan; nb];
            s.set_exact(0);
            return s;
        }
        // exact fields wherever they are evolved or prescribed; H and Q's exact values
        let w2 = s.p.cure == Cure::W2;
        let exact = |x: [f64; 3]| -> ([f64; NE], [f64; 4]) {
            let f = fields(&ks, 0.0, x);
            let mut u: U = f[..NE].try_into().unwrap();
            if w2 {
                // P = Q − β^i∂_i g
                let sp = split(&f[..10]);
                let d = numerical_relativity::spacetime::gh::data::metric_derivatives(&ks, 0.0, x);
                for c in 0..10 {
                    u[10 + c] -= (0..3).map(|i| sp.beta_up[i] * d[i + 1][c]).sum::<f64>();
                }
            }
            (u, f[NE..].try_into().unwrap())
        };
        let v: Vec<Option<(U, [f64; 4])>> = (0..ns)
            .into_par_iter()
            .map(|q| {
                let (p, i, a, b) = s.sinv(q);
                let ok = |a: usize| (G..G + na).contains(&a);
                (ok(a) && ok(b) && i >= G).then(|| exact(s.spos(p, i, a, b)))
            })
            .collect();
        let mut hs = vec![[f64::NAN; 4]; ns];
        for (q, v) in v.iter().enumerate() {
            if let Some((u, hh)) = v {
                s.se[q] = *u;
                hs[q] = *hh;
            }
        }
        let v: Vec<Option<(U, [f64; 4])>> = (0..nb).into_par_iter().map(|q| (s.kind[q] == EVOLVED || s.kind[q] == BOUNDARY).then(|| exact(s.cpos(q)))).collect();
        let mut hc = vec![[f64::NAN; 4]; nb];
        for (q, v) in v.iter().enumerate() {
            if let Some((u, hh)) = v {
                s.ce[q] = *u;
                hc[q] = *hh;
            }
        }
        // H is frozen: its ghosts and derivatives once, by the same rules as the evolved fields
        let (eh, ch) = (hs.clone(), hc.clone());
        s.prepare(&mut hs, &mut hc, &eh, &|q| ch[q], &PARH);
        let sh: Vec<[f64; 16]> = (0..ns)
            .into_par_iter()
            .map(|q| {
                let (p, i, a, b) = s.sinv(q);
                let ok = |a: usize| (G..G + na).contains(&a);
                let mut o = [f64::NAN; 16];
                if ok(a) && ok(b) && (G..=G + nr).contains(&i) {
                    let (jac, _) = map_derivs(p / 2, s.spos(p, i, a, b));
                    let dd = [first(&hs, q, m * m, h), first(&hs, q, m, s.dang), first(&hs, q, 1, s.dang)];
                    o[..4].copy_from_slice(&hs[q]);
                    for i in 0..3 {
                        for c in 0..4 {
                            o[4 + 4 * i + c] = (0..3).map(|a| jac[a][i] * dd[a][c]).sum();
                        }
                    }
                }
                o
            })
            .collect();
        let chh: Vec<[f64; 16]> = (0..nb)
            .into_par_iter()
            .map(|q| {
                let mut o = [f64::NAN; 16];
                if s.kind[q] == EVOLVED {
                    o[..4].copy_from_slice(&hc[q]);
                    for (i, st) in [n * nz, nz, 1].into_iter().enumerate() {
                        o[4 + 4 * i..8 + 4 * i].copy_from_slice(&first(&hc, q, st, h));
                    }
                }
                o
            })
            .collect();
        (s.sh, s.ch) = (sh, chh);
        s.su = s.se.clone();
        s.cu = s.ce.clone();
        s.refresh();
        s
    }

    #[inline]
    pub(crate) fn sidx(&self, p: usize, i: usize, a: usize, b: usize) -> usize {
        ((p * (self.nr + 1 + 2 * G) + i) * self.m + a) * self.m + b
    }
    pub(crate) fn sinv(&self, q: usize) -> (usize, usize, usize, usize) {
        let (m, l) = (self.m, self.nr + 1 + 2 * G);
        (q / (m * m * l), (q / (m * m)) % l, (q / m) % m, q % m)
    }
    #[inline]
    fn radius(&self, i: usize) -> f64 {
        self.p.r_in + (i as f64 - G as f64) * self.h
    }
    #[inline]
    fn angle(&self, a: usize) -> f64 {
        -FRAC_PI_4 + (a as f64 - G as f64 + 0.5) * self.dang
    }
    fn dir(&self, p: usize, a: usize, b: usize) -> [f64; 3] {
        let (x, y) = (self.angle(a).tan(), self.angle(b).tan());
        let s = if p % 2 == 0 { 1.0 } else { -1.0 } / (1.0 + x * x + y * y).sqrt();
        let ax = p / 2;
        let mut n = [0.0; 3];
        n[ax] = s;
        n[(ax + 1) % 3] = s * x;
        n[(ax + 2) % 3] = s * y;
        n
    }
    /// Position in the hole's rest frame.
    pub fn spos(&self, p: usize, i: usize, a: usize, b: usize) -> [f64; 3] {
        let (n, r) = (self.dir(p, a, b), self.radius(i));
        [r * n[0], r * n[1], r * n[2]]
    }
    /// Position in the box's frame.
    #[inline]
    pub(crate) fn cpos(&self, q: usize) -> [f64; 3] {
        let (n, nz) = (self.n, self.nz);
        let e = G as f64 * self.h;
        [-self.p.half - e + (q / (n * nz)) as f64 * self.h + self.win as f64 * self.h, -self.p.half - e + ((q / nz) % n) as f64 * self.h, -e + (q % nz) as f64 * self.h]
    }
    /// The hole's centre at time t.
    #[inline]
    pub(crate) fn centre(&self, t: f64) -> f64 {
        self.p.v * t
    }
    /// From the rest frame to the distance from the hole's centre in the box's frame, and back.
    #[inline]
    pub(crate) fn offset(&self, x: [f64; 3]) -> [f64; 3] {
        [x[0] / self.mv.gamma, x[1], x[2]]
    }
    #[inline]
    pub(crate) fn rest(&self, x: [f64; 3], c: f64) -> [f64; 3] {
        [self.mv.gamma * (x[0] - c), x[1], x[2]]
    }
    #[inline]
    fn radius_at(&self, q: usize, c: f64) -> f64 {
        let x = self.rest(self.cpos(q), c);
        (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
    }
    /// The exact values at a point of the box.
    #[inline]
    fn cart_exact(&self, q: usize, t: f64) -> Exact {
        let x = self.cpos(q);
        self.mv.at([x[0] - self.centre(t), x[1], x[2]])
    }
    /// The same as an evolved state.
    pub(crate) fn cart_state(&self, q: usize, t: f64) -> U {
        if self.analytic { self.cart_exact(q, t).state(self.p.cure == Cure::W2) } else { self.ce[q] }
    }

    /// The division of the box's points under the shell at the present time and window. `before`: the centre under the old division; every released
    /// point must have been a ghost then.
    pub(crate) fn divide(&mut self, before: Option<f64>) {
        self.released.clear();
        self.ghosts.clear();
        if !self.p.cartesian {
            return;
        }
        let (n, nz, h, c) = (self.n, self.nz, self.h, self.centre(self.t));
        let rg = self.p.r_cut - 3.0 * self.mv.gamma * h * (1.0 + 1e-12);
        let reach = self.p.r_cut + 6.0 * h;
        let range = |x: f64, o: f64, n: usize| (((x - reach - o) / h).floor().max(G as f64) as usize, (((x + reach - o) / h).ceil() as usize).min(n - G - 1));
        let (i0, i1) = range(c, self.cpos(0)[0], self.nx);
        let (j0, j1) = range(0.0, self.cpos(0)[1], n);
        for i in i0..=i1 {
            for j in j0..=j1 {
                for k in G..=(j1 - j0) / 2 + G {
                    let q = (i * n + j) * nz + k;
                    let d = self.radius_at(q, c);
                    self.kind[q] = if d >= self.p.r_cut {
                        EVOLVED
                    } else if d >= rg {
                        self.ghosts.push(q);
                        GHOST
                    } else {
                        HOLE
                    };
                    if let (Some(b), EVOLVED) = (before, self.kind[q]) {
                        let d = self.radius_at(q, b);
                        if d < self.p.r_cut {
                            assert!(d >= rg, "released a point without a value");
                            self.released.push(q);
                        }
                    }
                }
            }
        }
        self.released_total += self.released.len();
    }

    /// Interpolation weights of all ghosts at time t, under the present division and window.
    pub(crate) fn locate_ghosts(&mut self, t: f64) {
        if !self.p.cartesian {
            return;
        }
        let (c, na, nr) = (self.centre(t), self.na, self.nr);
        let s = &*self;
        let a: Vec<Interp> = s.ghosts.par_iter().map(|&q| s.shell_source(q, s.rest(s.cpos(q), c))).collect();
        let b: Vec<Interp> = (0..6 * G * na * na)
            .into_par_iter()
            .map(|q| {
                let (p, l, a, b) = (q / (G * na * na), (q / (na * na)) % G, (q / na) % na, q % na);
                let x = s.offset(s.spos(p, G + nr + 1 + l, a + G, b + G));
                s.cart_source(s.sidx(p, G + nr + 1 + l, a + G, b + G), [c + x[0], x[1], x[2]])
            })
            .collect();
        (self.to_cart, self.to_shell) = (a, b);
    }

    /// The window follows the hole, a whole cell at a time. True if it moved.
    fn follow(&mut self, cu: &mut [U]) -> bool {
        if !self.p.cartesian || self.p.ahead > 0.0 {
            return false;
        }
        let want = (self.centre(self.t) / self.h + 0.5).floor() as i64;
        let moved = want > self.win;
        while self.win < want {
            cu.copy_within(self.n * self.nz.., 0);
            self.win += 1;
        }
        moved
    }

    /// The exact solution as the state after `steps` steps.
    pub fn set_exact(&mut self, steps: usize) {
        self.steps = steps;
        self.t = steps as f64 * self.dt;
        self.win = if self.p.ahead > 0.0 || !self.p.cartesian { 0 } else { (self.centre(self.t) / self.h + 0.5).floor() as i64 };
        self.divide(None);
        self.locate_ghosts(self.t);
        let s = &*self;
        let cu: Vec<U> = (0..s.cu.len()).into_par_iter().map(|q| if s.kind[q] == EVOLVED { s.cart_state(q, s.t) } else { [f64::NAN; NE] }).collect();
        self.cu = cu;
        self.su = self.se.clone();
        self.refresh();
    }

    fn locate(&self, x: [f64; 3]) -> (usize, f64, f64) {
        let mut ax = 0;
        for k in 1..3 {
            if x[k].abs() > x[ax].abs() {
                ax = k;
            }
        }
        let p = 2 * ax + if x[ax] >= 0.0 { 0 } else { 1 };
        let f = |v: f64| ((v / x[ax]).atan() + FRAC_PI_4) / self.dang - 0.5 + G as f64;
        (p, f(x[(ax + 1) % 3]), f(x[(ax + 2) % 3]))
    }

    fn angular_ghosts(&self, p: usize) -> Vec<AngGhost> {
        let (na, m) = (self.na, self.m);
        let inside = |a: usize| (G..G + na).contains(&a);
        let mut out = Vec::new();
        for ab in 0..m * m {
            let (a, b) = (ab / m, ab % m);
            if inside(a) && inside(b) {
                continue;
            }
            let (q, fa, fb) = self.locate(self.dir(p, a, b));
            let near = |f: f64| (f - f.round()).abs() < 1e-7;
            let along_b = near(fa) && inside(fa.round() as usize);
            assert!(along_b || (near(fb) && inside(fb.round() as usize)), "ghost not on a grid line: {fa} {fb}");
            let f = if along_b { fb } else { fa };
            let base = ((f.floor() as isize) - 2).clamp(G as isize, (G + na - 6) as isize) as usize;
            let w = lag6(f - base as f64);
            let (first, step) = if along_b { (fa.round() as usize * m + base, 1) } else { (base * m + fb.round() as usize, m) };
            out.push(AngGhost { ab, p: q, first, step, w });
        }
        out
    }

    pub(crate) fn shell_source(&self, to: usize, x: [f64; 3]) -> Interp {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let (p, fa, fb) = self.locate(x);
        let fr = (r - self.p.r_in) / self.h + G as f64;
        assert!(fr >= G as f64 && fr <= (G + self.nr) as f64, "outside the shell: r = {r}");
        let bi = ((fr.floor() as isize) - 2).clamp(G as isize, (G + self.nr - 5) as isize) as usize;
        let (ba, bb) = (fa.floor() as usize - 2, fb.floor() as usize - 2);
        Interp { to, from: self.sidx(p, bi, ba, bb), w: [lag6(fr - bi as f64), lag6(fa - ba as f64), lag6(fb - bb as f64)], flip: false }
    }

    fn cart_source(&self, to: usize, x: [f64; 3]) -> Interp {
        let e = G as f64 * self.h;
        let f = [(x[0] - self.win as f64 * self.h + self.p.half + e) / self.h, (x[1] + self.p.half + e) / self.h, (x[2].abs() + e) / self.h];
        let b: [usize; 3] = std::array::from_fn(|k| f[k].floor() as usize - 2);
        let from = (b[0] * self.n + b[1]) * self.nz + b[2];
        for i in 0..6 {
            for j in 0..6 {
                for k in 0..6 {
                    let kd = self.kind[from + (i * self.n + j) * self.nz + k];
                    assert!(kd == EVOLVED || kd == MIRROR, "the shell's ghost at {x:?} reads a point of kind {kd}");
                }
            }
        }
        Interp { to, from, w: std::array::from_fn(|k| lag6(f[k] - b[k] as f64)), flip: x[2] < 0.0 }
    }

    pub(crate) fn interp<const N: usize>(u: &[[f64; N]], it: &Interp, s: [usize; 2], par: &[f64; N]) -> [f64; N] {
        let mut v = [0.0; N];
        for i in 0..6 {
            for a in 0..6 {
                let wia = it.w[0][i] * it.w[1][a];
                let q = it.from + i * s[0] + a * s[1];
                for b in 0..6 {
                    let w = wia * it.w[2][b];
                    let x = &u[q + b];
                    for f in 0..N {
                        v[f] += w * x[f];
                    }
                }
            }
        }
        if it.flip {
            for f in 0..N {
                v[f] *= par[f];
            }
        }
        v
    }

    pub(crate) fn fill_angular<const N: usize>(&self, su: &mut [[f64; N]], lo: usize, hi: usize) {
        let (m, nl) = (self.m, hi - lo);
        let r: &[[f64; N]] = su;
        let v: Vec<Vec<[f64; N]>> = (0..6 * nl)
            .into_par_iter()
            .map(|k| {
                let (p, i) = (k / nl, lo + k % nl);
                self.ang[p]
                    .iter()
                    .map(|g| {
                        let base = self.sidx(g.p, i, 0, 0) + g.first;
                        let mut o = [0.0; N];
                        for (k, w) in g.w.iter().enumerate() {
                            let x = &r[base + k * g.step];
                            for f in 0..N {
                                o[f] += w * x[f];
                            }
                        }
                        o
                    })
                    .collect()
            })
            .collect();
        for (k, v) in v.iter().enumerate() {
            let base = ((k / nl) * (self.nr + 1 + 2 * G) + lo + k % nl) * m * m;
            for (g, v) in self.ang[k / nl].iter().zip(v) {
                su[base + g.ab] = *v;
            }
        }
    }

    /// All ghost values, in the order of `crate::shell`.
    fn prepare<const N: usize>(&self, su: &mut [[f64; N]], cu: &mut [[f64; N]], se: &[[f64; N]], ce: &(dyn Fn(usize) -> [f64; N] + Sync), par: &[f64; N]) {
        let (nr, na, nz, m) = (self.nr, self.na, self.nz, self.m);
        let edge: Vec<[f64; N]> = self.boundary.par_iter().with_min_len(1024).map(|&q| ce(q)).collect();
        for (&q, v) in self.boundary.iter().zip(&edge) {
            cu[q] = *v;
        }
        if self.p.cartesian {
            cu.par_chunks_mut(nz).for_each(|c| {
                for k in 0..G {
                    let v = c[2 * G - k];
                    c[k] = std::array::from_fn(|f| par[f] * v[f]);
                }
            });
        }
        self.fill_angular(su, G, G + nr + 1);
        if self.p.cartesian {
            let layer = m * m;
            let sr: &[[f64; N]] = su;
            let cg: Vec<[f64; N]> = self.to_cart.par_iter().map(|i| Self::interp(sr, i, [layer, m], par)).collect();
            let cr: &[[f64; N]] = cu;
            let sg: Vec<[f64; N]> = self.to_shell.par_iter().map(|i| Self::interp(cr, i, [self.n * nz, nz], par)).collect();
            for (v, i) in cg.iter().zip(&self.to_cart) {
                cu[i.to] = *v;
                let k = i.to % nz;
                if k > G && k <= 2 * G {
                    cu[i.to - 2 * (k - G)] = std::array::from_fn(|f| par[f] * v[f]);
                }
            }
            for (v, i) in sg.iter().zip(&self.to_shell) {
                su[i.to] = *v;
            }
        } else {
            for p in 0..6 {
                for i in G + nr + 1..2 * G + nr + 1 {
                    for a in G..G + na {
                        let q = self.sidx(p, i, a, G);
                        su[q..q + na].copy_from_slice(&se[q..q + na]);
                    }
                }
            }
        }
        for p in 0..6 {
            for i in (0..G).rev() {
                for a in G..G + na {
                    for b in G..G + na {
                        let q = self.sidx(p, i, a, b);
                        let mut v = [0.0; N];
                        for (k, w) in [5.0, -10.0, 10.0, -5.0, 1.0].into_iter().enumerate() {
                            let x = &su[q + (k + 1) * m * m];
                            for f in 0..N {
                                v[f] += w * x[f];
                            }
                        }
                        su[q] = v;
                    }
                }
            }
        }
        self.fill_angular(su, 0, G);
        self.fill_angular(su, G + nr + 1, 2 * G + nr + 1);
    }

    /// The state and derivatives the solver's functions take, at an evolved shell point.
    pub(crate) fn shell_point(&self, su: &[U], q: usize) -> ([f64; NF], GhDerivs, D<NE>, [[f64; 3]; 3]) {
        let (p, i, a, b) = self.sinv(q);
        let (mut jac, mut hes) = map_derivs(p / 2, self.spos(p, i, a, b));
        if self.p.v != 0.0 {
            // ∂X/∂x = γ
            let g = self.mv.gamma;
            for a in 0..3 {
                jac[a][0] *= g;
                hes[a][0] *= g * g;
                hes[a][1] *= g;
                hes[a][2] *= g;
            }
        }
        let d = diffs(su, q, [self.m * self.m, self.m, 1], [self.h, self.dang, self.dang]);
        let mut u = [0.0; NF];
        u[..NE].copy_from_slice(&su[q]);
        u[NE..].copy_from_slice(&self.sh[q][..4]);
        (u, cartesian_derivs(&d, &self.sh[q], &jac, &hes), d, jac)
    }

    fn cart_point(&self, cu: &[U], q: usize, e: &Option<Exact>) -> ([f64; NF], GhDerivs, D<NE>, [[f64; 3]; 3]) {
        let d = diffs(cu, q, [self.n * self.nz, self.nz, 1], [self.h; 3]);
        let mut u = [0.0; NF];
        u[..NE].copy_from_slice(&cu[q]);
        let ch = e.as_ref().map_or_else(|| self.ch[q], source);
        u[NE..].copy_from_slice(&ch[..4]);
        let mut g = GhDerivs::default();
        for i in 0..3 {
            g.dg[i].copy_from_slice(&d.d1[i][..10]);
            g.dq[i].copy_from_slice(&d.d1[i][10..]);
            g.dh[i].copy_from_slice(&ch[4 + 4 * i..8 + 4 * i]);
        }
        for e in 0..6 {
            g.ddg[e].copy_from_slice(&d.d2[e][..10]);
        }
        (u, g, d, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    }

    fn point_rhs(&self, (mut u, mut g, d, jac): ([f64; NF], GhDerivs, D<NE>, [[f64; 3]; 3]), spacing: [f64; 3], advect: f64) -> U {
        let mut o = [0.0; NE];
        if self.p.cure == Cure::W2 {
            let (gup, b) = rebuild_q(&mut u, &mut g);
            let r = rhs_point(&u, &g, &self.gh);
            let bt = d_shift(&gup, &b, &u[10..20]);
            o.copy_from_slice(&r[..NE]);
            for f in 0..10 {
                for j in 0..3 {
                    o[10 + f] -= bt[j] * g.dg[j][f] + b[j] * g.dq[j][f];
                }
            }
        } else {
            let r = rhs_point(&u, &g, &self.gh);
            o.copy_from_slice(&r[..NE]);
            if self.p.cure == Cure::W1 {
                let b = split(&u[..10]).beta_up;
                for a in 0..3 {
                    let ba = jac[a][0] * b[0] + jac[a][1] * b[1] + jac[a][2] * b[2];
                    let w = ba * ba / (12.0 * spacing[a] * spacing[a]);
                    for f in 0..10 {
                        o[10 + f] += w * d.d6[a][f];
                    }
                }
            }
        }
        let ko = self.p.sigma_ko / (64.0 * self.h);
        for a in 0..3 {
            for f in 0..NE {
                o[f] += ko * d.d6[a][f];
            }
        }
        if advect != 0.0 {
            for a in 0..3 {
                let w = advect * jac[a][0];
                for f in 0..NE {
                    o[f] += w * d.d1[a][f];
                }
            }
        }
        o
    }

    pub(crate) fn rhs(&self, su: &[U], cu: &[U], t: f64, ks: &mut [U], kc: &mut [U]) {
        let (m, na, nr) = (self.m, self.na, self.nr);
        let nl = nr + 1 + 2 * G;
        let advect = self.p.v * self.p.advect;
        // one row of a layer per task: enough of them for many threads
        ks.par_chunks_mut(m).enumerate().for_each(|(k, out)| {
            let (a, i) = (k % m, (k / m) % nl);
            if !(G..G + na).contains(&a) || !(G..=G + nr).contains(&i) {
                return;
            }
            for b in G..G + na {
                out[b] = self.point_rhs(self.shell_point(su, k * m + b), [self.h, self.dang, self.dang], advect);
            }
        });
        if !self.p.cartesian {
            return;
        }
        let nz = self.nz;
        kc.par_chunks_mut(nz).enumerate().for_each(|(k, out)| {
            for (z, o) in out.iter_mut().enumerate() {
                let q = k * nz + z;
                if self.kind[q] != EVOLVED {
                    *o = [0.0; NE];
                    continue;
                }
                let e = self.analytic.then(|| self.cart_exact(q, t));
                *o = self.point_rhs(self.cart_point(cu, q, &e), [self.h; 3], 0.0);
                if self.sponge[q] > 0.0 {
                    let ce = e.map_or_else(|| self.ce[q], |e| e.state(self.p.cure == Cure::W2));
                    for f in 0..NE {
                        o[f] -= self.sponge[q] * (cu[q][f] - ce[f]);
                    }
                }
            }
        });
    }

    pub(crate) fn refresh(&mut self) {
        let (mut su, mut cu) = (std::mem::take(&mut self.su), std::mem::take(&mut self.cu));
        self.prepare(&mut su, &mut cu, &self.se, &|q| self.cart_state(q, self.t), &PAR);
        (self.su, self.cu) = (su, cu);
    }

    /// Random noise of the given size on every evolved value; with a box, mirror-symmetric like the box.
    pub fn kick(&mut self, size: f64) {
        let sym = self.p.cartesian;
        let noise = |x: [f64; 3]| -> U {
            let z = if sym { x[2].abs() } else { x[2] };
            let mut k = 0x9E37_79B9_7F4A_7C15u64;
            for v in [x[0], x[1], z] {
                k = (k ^ ((v * 1e6).round() as i64 as u64)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
                k ^= k >> 31;
            }
            std::array::from_fn(|f| {
                k ^= k << 13;
                k ^= k >> 7;
                k ^= k << 17;
                size * (2.0 * (k >> 11) as f64 / (1u64 << 53) as f64 - 1.0) * if sym && x[2] < 0.0 { PAR[f] } else { 1.0 }
            })
        };
        for q in 0..self.su.len() {
            let (p, i, a, b) = self.sinv(q);
            let ok = |a: usize| (G..G + self.na).contains(&a);
            if ok(a) && ok(b) && (G..=G + self.nr).contains(&i) {
                let e = noise(self.spos(p, i, a, b));
                (0..NE).for_each(|f| self.su[q][f] += e[f]);
            }
        }
        for q in 0..self.cu.len() {
            if self.kind[q] == EVOLVED {
                let e = noise(self.cpos(q));
                (0..NE).for_each(|f| self.cu[q][f] += e[f]);
            }
        }
        self.refresh();
    }

    pub fn step(&mut self) {
        let (t, dt) = (self.t, self.dt);
        let mut su = std::mem::take(&mut self.su);
        let mut cu = std::mem::take(&mut self.cu);
        if self.work.is_empty() {
            self.work = [su.len(), cu.len()].iter().flat_map(|&l| (0..3).map(move |_| vec![[0.0; NE]; l])).collect();
        }
        let mut work = std::mem::take(&mut self.work);
        let [ks, ys, s0, kc, yc, c0] = &mut work[..] else { unreachable!() };
        for (d, s) in [(&mut *ys, &su), (&mut *s0, &su), (&mut *yc, &cu), (&mut *c0, &cu)] {
            d.par_iter_mut().zip(s.par_iter()).with_min_len(4096).for_each(|(d, s)| *d = *s);
        }
        for (st, (b, next)) in [(1.0 / 6.0, 0.5), (1.0 / 3.0, 0.5), (1.0 / 3.0, 1.0), (1.0 / 6.0, 0.0)].into_iter().enumerate() {
            let ts = t + [0.0, 0.5, 0.5, 1.0][st] * dt;
            if st > 0 {
                if self.p.motion {
                    self.locate_ghosts(ts);
                }
                self.prepare(ys, yc, &self.se, &|q| self.cart_state(q, ts), &PAR);
            }
            self.rhs(ys, yc, ts, ks, kc);
            let up = |acc: &mut Vec<U>, y: &mut Vec<U>, u0: &Vec<U>, k: &Vec<U>| {
                acc.par_iter_mut().zip(y.par_iter_mut()).zip(u0.par_iter().zip(k.par_iter())).with_min_len(1024).for_each(|((ac, y), (u, k))| {
                    for f in 0..NE {
                        ac[f] += dt * b * k[f];
                        y[f] = u[f] + next * dt * k[f];
                    }
                });
            };
            up(&mut su, ys, s0, ks);
            up(&mut cu, yc, c0, kc);
        }
        self.work = work;
        self.steps += 1;
        self.t = self.steps as f64 * dt;
        (self.su, self.cu) = (su, cu);
        if !self.p.motion {
            self.refresh();
            return;
        }
        // ghosts of the new state under the old division: the values released points start from
        self.locate_ghosts(self.t);
        self.refresh();
        let mut cu = std::mem::take(&mut self.cu);
        self.follow(&mut cu);
        self.cu = cu;
        self.divide(Some(self.centre(t)));
        if self.p.late_release {
            for &q in &self.released {
                let i = self.shell_source(q, self.rest(self.cpos(q), self.centre(t)));
                self.cu[q] = Self::interp(&self.su, &i, [self.m * self.m, self.m], &PAR);
            }
        }
        self.locate_ghosts(self.t);
        self.refresh();
    }

    /// Volume element (with the smooth weight) of an evolved shell point inside the cut.
    fn shell_volume(&self, i: usize, a: usize, b: usize) -> f64 {
        let r = self.radius(i);
        let wr = (self.p.r_cut.min(r + 0.5 * self.h) - (r - 0.5 * self.h)).max(0.0);
        let (x, y) = (self.angle(a).tan(), self.angle(b).tan());
        let dom = (1.0 + x * x) * (1.0 + y * y) / (1.0 + x * x + y * y).powf(1.5) * self.dang * self.dang;
        weight(r, self.p.weight) * wr * r * r * dom / self.mv.gamma
    }
    /// The same for a point of the box: zero in the sponge, and doubled off the mirror plane.
    fn cart_volume(&self, q: usize) -> f64 {
        let x = self.cpos(q);
        let lim = self.p.half - self.p.sponge_w;
        let c = self.centre(self.t);
        // the middle of the window that follows the hole, also in the long box
        let mid = (c / self.h + 0.5).floor() * self.h;
        if self.kind[q] != EVOLVED || [x[0] - mid, x[1], x[2]].iter().any(|v| v.abs() > lim + 1e-9) {
            return 0.0;
        }
        let r = self.radius_at(q, c);
        weight(r, self.p.weight) * self.h.powi(3) * if q % self.nz == G { 1.0 } else { 2.0 }
    }

    fn shell_points(&self) -> impl ParallelIterator<Item = (usize, usize, usize, usize, usize)> + '_ {
        let na = self.na;
        (0..6 * (self.nr + 1) * na * na).into_par_iter().map(move |k| {
            let (p, i, a, b) = (k / ((self.nr + 1) * na * na), (k / (na * na)) % (self.nr + 1) + G, (k / na) % na + G, k % na + G);
            (self.sidx(p, i, a, b), p, i, a, b)
        })
    }

    pub fn diag(&self) -> Diag {
        let con = |(mut u, mut g, _, _): ([f64; NF], GhDerivs, D<NE>, [[f64; 3]; 3])| -> f64 {
            if self.p.cure == Cure::W2 {
                rebuild_q(&mut u, &mut g);
            }
            constraint(&u, &g, &self.gh).iter().map(|c| c * c).sum()
        };
        // metric, constraint, volume, max, its radius, edge margin
        type A = [f64; 6];
        let zero = || [0.0, 0.0, 0.0, 0.0, 0.0, f64::INFINITY];
        let add = |x: A, y: A| -> A {
            let (mx, r) = if x[3] >= y[3] || x[3].is_nan() { (x[3], x[4]) } else { (y[3], y[4]) };
            [x[0] + y[0], x[1] + y[1], x[2] + y[2], mx, r, if y[5].is_nan() { f64::NEG_INFINITY } else { x[5].min(y[5]) }]
        };
        let err = |u: &U, e: &U| -> (f64, f64) {
            let (mut s, mut m) = (0.0, 0.0f64);
            for f in 0..10 {
                let d = (u[f] - e[f]).abs();
                s += d * d;
                m = if d.is_finite() { m.max(d) } else { f64::INFINITY };
            }
            (s, m)
        };
        let s = self
            .shell_points()
            .map(|(q, p, i, a, b)| {
                let (e2, mx) = err(&self.su[q], &self.se[q]);
                let v = self.shell_volume(i, a, b);
                let c = if v > 0.0 { con(self.shell_point(&self.su, q)) } else { 0.0 };
                let edge = if i == G {
                    let sp = split(&self.su[q][..10]);
                    let mut n = self.dir(p, a, b);
                    if self.p.v != 0.0 {
                        n[0] *= self.mv.gamma;
                        let l = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                        n = n.map(|n| n / l);
                    }
                    let br: f64 = (0..3).map(|k| sp.beta_up[k] * n[k]).sum();
                    let grr: f64 = (0..3).map(|k| (0..3).map(|l| sp.gup[k][l] * n[k] * n[l]).sum::<f64>()).sum();
                    br - sp.alpha * grr.sqrt() + self.p.v * n[0]
                } else {
                    f64::INFINITY
                };
                [v * e2, v * c, v, mx, self.radius(i), edge]
            })
            .reduce(zero, add);
        let c = (0..self.cu.len())
            .into_par_iter()
            .filter(|&q| self.kind[q] == EVOLVED)
            .map(|q| {
                let e = self.analytic.then(|| self.cart_exact(q, self.t));
                let (e2, mx) = err(&self.cu[q], &e.map_or_else(|| self.ce[q], |e| e.state(false)));
                let v = self.cart_volume(q);
                [v * e2, if v > 0.0 { v * con(self.cart_point(&self.cu, q, &e)) } else { 0.0 }, v, mx, 0.0, f64::INFINITY]
            })
            .reduce(zero, add);
        let v = s[2] + c[2];
        Diag { t: self.t, metric: ((s[0] + c[0]) / v).sqrt(), constraint: ((s[1] + c[1]) / v).sqrt(), shell_max: s[3], box_max: c[3], shell_max_r: s[4], edge: s[5] }
    }

    /// RMS over the box's points between two distances from the hole's centre, in the box's frame: all ten g_ab against the exact solution, and C_a.
    /// The ring must lie outside the cut.
    pub fn ring(&self, lo: f64, hi: f64) -> [f64; 2] {
        assert!(lo > self.p.r_cut && self.p.cartesian);
        let c = self.centre(self.t);
        let s = (0..self.cu.len())
            .into_par_iter()
            .filter(|&q| self.kind[q] == EVOLVED)
            .filter_map(|q| {
                let x = self.cpos(q);
                let d = ((x[0] - c).powi(2) + x[1] * x[1] + x[2] * x[2]).sqrt();
                if !(lo..=hi).contains(&d) {
                    return None;
                }
                let e = self.analytic.then(|| self.cart_exact(q, self.t));
                let x = e.map_or_else(|| self.ce[q], |e| e.state(false));
                let (mut u, mut g, _, _) = self.cart_point(&self.cu, q, &e);
                let e2: f64 = (0..10).map(|f| (self.cu[q][f] - x[f]).powi(2)).sum();
                if self.p.cure == Cure::W2 {
                    rebuild_q(&mut u, &mut g);
                }
                let c2: f64 = constraint(&u, &g, &self.gh).iter().map(|c| c * c).sum();
                let w = if q % self.nz == G { 1.0 } else { 2.0 };
                Some([w * e2, w * c2, w])
            })
            .reduce(|| [0.0; 3], |a, b| [a[0] + b[0], a[1] + b[1], a[2] + b[2]]);
        [(s[0] / s[2]).sqrt(), (s[1] / s[2]).sqrt()]
    }

    /// The error of g_ab at every evolved shell point: position, volume weight of the metric error, ten components.
    pub fn shell_errors(&self) -> Vec<[f64; 14]> {
        self.shell_points()
            .map(|(q, p, i, a, b)| {
                let x = self.spos(p, i, a, b);
                let mut o = [0.0; 14];
                o[..3].copy_from_slice(&x);
                o[3] = self.shell_volume(i, a, b);
                (0..10).for_each(|f| o[4 + f] = self.su[q][f] - self.se[q][f]);
                o
            })
            .collect::<Vec<_>>()
    }

    /// RMS difference of g_ab between two runs over all evolved points of the shell (inside the horizon too) and of the box.
    pub fn difference(&self, o: &Sim) -> f64 {
        let sq = |x: &U, y: &U| (0..10).map(|f| (x[f] - y[f]).powi(2)).sum::<f64>();
        let s: f64 = self.shell_points().map(|(q, ..)| sq(&self.su[q], &o.su[q])).sum();
        let ev = |q: &usize| self.kind[*q] == EVOLVED;
        let c: f64 = (0..self.cu.len()).into_par_iter().filter(ev).map(|q| sq(&self.cu[q], &o.cu[q])).sum();
        let n = 6 * (self.nr + 1) * self.na * self.na + self.kind.iter().filter(|k| **k == EVOLVED).count();
        ((s + c) / n as f64).sqrt()
    }

    /// RMS and largest right-hand side on the present state, on the shell beyond radius `r_min`, on the box, and on the box's points within three cells
    /// of a ghost. For a moving hole the exact −v∂_x of the state is taken off on the box. Zero for exact data (tests E1, F1c).
    pub fn residual(&self, r_min: f64) -> [[f64; 2]; 3] {
        let (mut ks, mut kc) = (vec![[0.0; NE]; self.su.len()], vec![[0.0; NE]; self.cu.len()]);
        self.rhs(&self.su, &self.cu, self.t, &mut ks, &mut kc);
        let fold = |it: Vec<U>| {
            let n = it.len().max(1) as f64;
            let s: f64 = it.iter().flat_map(|u| u[10..].iter()).map(|x| x * x).sum();
            [(s / n).sqrt(), it.iter().flat_map(|u| u.iter()).fold(0.0f64, |m, x| if x.is_finite() { m.max(x.abs()) } else { f64::INFINITY })]
        };
        let s: Vec<U> = self.shell_points().filter(|&(_, _, i, _, _)| self.radius(i) > r_min).map(|(q, ..)| ks[q]).collect();
        let ev: Vec<usize> = (0..self.cu.len()).filter(|&q| self.kind[q] == EVOLVED).collect();
        let c: Vec<U> = ev
            .par_iter()
            .map(|&q| {
                let mut o = kc[q];
                if self.p.v != 0.0 {
                    let (x, d) = (self.cpos(q), 1e-2);
                    let at = |k: f64| self.mv.at([x[0] - self.centre(self.t) + k * d, x[1], x[2]]).state(self.p.cure == Cure::W2);
                    let u = [at(-3.0), at(-2.0), at(-1.0), at(1.0), at(2.0), at(3.0)];
                    for f in 0..NE {
                        o[f] += self.p.v * (u[5][f] - u[0][f] - 9.0 * (u[4][f] - u[1][f]) + 45.0 * (u[3][f] - u[2][f])) / (60.0 * d);
                    }
                }
                o
            })
            .collect();
        let near = |q: usize| [self.n * self.nz, self.nz, 1].into_iter().any(|s| (1..=3).any(|k| self.kind[q - k * s] == GHOST || self.kind[q + k * s] == GHOST));
        let cn = ev.iter().zip(&c).filter(|(q, _)| near(**q)).map(|(_, c)| *c).collect();
        [fold(s), fold(c), fold(cn)]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The map's first and second derivatives against differences of the map itself.
    #[test]
    fn map_derivatives() {
        let q = |ax: usize, y: [f64; 3]| [(y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).sqrt(), (y[(ax + 1) % 3] / y[ax]).atan(), (y[(ax + 2) % 3] / y[ax]).atan()];
        let e = 1e-4;
        for (ax, y) in [(0, [1.5, 0.4, -0.7]), (1, [0.3, -1.4, 0.9]), (2, [-0.6, 0.5, 1.7])] {
            let (jac, hes) = map_derivs(ax, y);
            let at = |i: usize, si: f64, j: usize, sj: f64| {
                let mut z = y;
                z[i] += si * e;
                z[j] += sj * e;
                q(ax, z)
            };
            for a in 0..3 {
                for i in 0..3 {
                    let d = (at(i, 1.0, i, 0.0)[a] - at(i, -1.0, i, 0.0)[a]) / (2.0 * e);
                    assert!((d - jac[a][i]).abs() < 1e-7, "{ax} {a} {i}: {d} {}", jac[a][i]);
                }
                for (k, (i, j)) in S3.into_iter().enumerate() {
                    let d = (at(i, 1.0, j, 1.0)[a] - at(i, 1.0, j, -1.0)[a] - at(i, -1.0, j, 1.0)[a] + at(i, -1.0, j, -1.0)[a]) / (4.0 * e * e);
                    assert!((d - hes[a][k]).abs() < 1e-5, "{ax} {a} {i}{j}: {d} {}", hes[a][k]);
                }
            }
        }
    }

    /// Test E1: the right-hand side of the exact data falls at order ≥ 3.5 away from the inner edge, for every variant.
    #[test]
    #[ignore = "a few minutes; run with --ignored --nocapture"]
    fn e1_right_hand_side() {
        let ns = [12usize, 16, 20];
        for cure in [Cure::W1, Cure::W2] {
            for spin in [0.0, 0.7] {
                let r: Vec<_> = ns.iter().map(|&n| Sim::new(Params::plan(spin, cure, n, true)).residual(1.8)).collect();
                for (g, name) in ["shell", "box"].into_iter().enumerate() {
                    for (k, what) in ["rms", "max"].into_iter().enumerate() {
                        let e: Vec<f64> = r.iter().map(|r| r[g][k]).collect();
                        let o: Vec<f64> = (0..2).map(|i| (e[i] / e[i + 1]).ln() / (ns[i + 1] as f64 / ns[i] as f64).ln()).collect();
                        let end = (e[0] / e[2]).ln() / (ns[2] as f64 / ns[0] as f64).ln();
                        println!("{cure:?} spin {spin} {name} {what}: {} orders {o:.2?}, ends {end:.2}", e.iter().map(|x| format!("{x:.3e}")).collect::<Vec<_>>().join(", "));
                        assert!(k == 1 || end >= 3.5, "order {end}");
                    }
                }
            }
        }
    }

    /// A few steps stay finite and the error small, with and without the box, and mirror symmetry holds on the shell.
    #[test]
    fn a_few_steps() {
        for (cure, cart) in [(Cure::W1, true), (Cure::W2, false)] {
            let mut p = Params::plan(0.7, cure, 8, cart);
            (p.half, p.sponge_w) = (4.0, 1.0);
            let mut s = Sim::new(p);
            for _ in 0..8 {
                s.step();
            }
            let d = s.diag();
            println!("{cure:?} {cart}: {d:?}");
            assert!(d.metric < 1e-2 && d.edge > 0.05, "{d:?}");
            // patches 4 (+z) and 5 (−z): the same point mirrored has the same (a, b) up to the sign of both angles
            let (na, q) = (s.na, |p, a, b| s.sidx(p, G + 2, a + G, b + G));
            for (a, b) in [(1, 3), (4, 0)] {
                let (u, v) = (s.su[q(4, a, b)], s.su[q(5, na - 1 - a, na - 1 - b)]);
                for f in 0..NE {
                    assert!((u[f] - PAR[f] * v[f]).abs() < 1e-11, "field {f}: {} {}", u[f], v[f]);
                }
            }
        }
    }
}
