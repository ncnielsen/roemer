//! Stage S2: a comoving spherical shell overlapping the Cartesian grid (docs/plan_shells.md).
//!
//! The model problem of stages 2a–2c (`crate::kerr`): a massless scalar on Kerr–Schild with the hole at c_h(t). The shell is
//! centred at c_s(t) (= c_h for a shell that tracks the hole), six inflated-cube patches in (R, ξ, η), points
//! R_i = R_in + i ΔR (i = 0..=nr), ξ and η at the centres of `na` equal cells over [−π/4, π/4]. On the patch with axis A and
//! sign s the unit vector is n = s (e_A + tan ξ e_B + tan η e_C)/D, (A, B, C) cyclic, so ξ = atan(x_B/x_A), η = atan(x_C/x_A).
//! Fields are the same scalars ψ and P on both grids (inertial components: nothing is transformed).
//!
//! On the shell ∂_t|_ξ = ∂_t|_x + ċ_s·∇, so with β̃ = β(x − c_h) − ċ_h + ċ_s
//!   ∂_tψ = P/(1 + 2H) + β̃^i∂_iψ,   ∂_tP = β̃^i∂_iP + (∂_iβ^i) P + γ^ij∂_i∂_jψ + (∂_iγ^ij)∂_jψ,
//! and the Cartesian grid has the same with ċ_s = 0. Background derivatives are analytic. Fourth-order centred differences
//! (narrow second derivatives, products for the mixed ones), RK4, Kreiss–Oliger (σ/64h) δ⁶ along every index direction.
//!
//! Joining, at every stage and at the positions of that stage, in this order: Cartesian mirror and boundary layers; the
//! shell's angular ghosts (3 layers, 1D six-point Lagrange from evolved points of the neighbour); Cartesian ghosts
//! (R_cut − 3h ≤ R < R_cut) from the shell and the shell's outer ghosts from evolved Cartesian points (6 × 6 × 6 Lagrange);
//! the inner ghosts by extrapolation; the angular ghosts of the radial ghost layers. The set of Cartesian ghosts is fixed during
//! a step; a point the cut uncovers keeps the value interpolated from the shell at the new time.

use crate::kerr::Kerr;
use rayon::prelude::*;
use std::f64::consts::FRAC_PI_4;

const G: usize = 3;
const EVOLVED: u8 = 1;
const GHOST: u8 = 2;
const BOUNDARY: u8 = 3;
const MIRROR: u8 = 4;
const HOLE: u8 = 0;

#[derive(Clone, Debug)]
pub struct Params {
    pub kerr: Kerr,
    /// h = 1/n_per_m.
    pub n_per_m: usize,
    pub half: f64,
    pub r_in: f64,
    pub r_cut: f64,
    pub r_out: f64,
    /// Hole: c_h = (A sin ωt, 0, 0); shell: the same function with its own amplitude.
    pub hole_amp: f64,
    pub shell_amp: f64,
    pub omega: f64,
    pub sigma_ko: f64,
    pub courant: f64,
    /// Points of the extrapolation at the inner edge (5: quartic, 4: cubic).
    pub k_in: usize,
    /// false: the shell alone, the exact field at its outer ghosts (T1).
    pub cartesian: bool,
    /// Gaussian shell added to ψ (as stage 2a).
    pub pulse_amp: f64,
    pub sponge_w: f64,
    pub sponge_sigma: f64,
}

/// Background with the derivatives the equations need: 1/(1+2H), β, γ^ij, ∂_iβ^i, ∂_iγ^ij.
#[derive(Clone, Copy, Debug, Default)]
pub struct Bg {
    pub a0: f64,
    pub beta: [f64; 3],
    pub g: [[f64; 3]; 3],
    pub divb: f64,
    pub divg: [f64; 3],
}

pub fn background(k: &Kerr, x: [f64; 3]) -> Bg {
    background_exact(k, x).0
}

/// The background and the exact stationary field (ψ_s, P_s) of `Kerr::exact`, sharing the common factors.
#[inline]
pub fn background_exact(k: &Kerr, x: [f64; 3]) -> (Bg, F2) {
    let (m, a) = (k.m, k.a);
    let [px, py, z] = x;
    let b = px * px + py * py + z * z - a * a;
    let s = (b * b + 4.0 * a * a * z * z).sqrt();
    let r2 = 0.5 * (b + s);
    let r = r2.sqrt();
    let ir_s = 1.0 / (r * s);
    let dr = [r2 * px * ir_s, r2 * py * ir_s, (r2 + a * a) * z * ir_s];
    let q = r2 * r2 + a * a * z * z;
    let h = m * r * r2 / q;
    // f = 2H/(1 + 2H) = 2 m r³/(q + 2 m r³)
    let w = 1.0 / (q + 2.0 * m * r * r2);
    let f = 2.0 * m * r * r2 * w;
    let mut df = [0.0; 3];
    for i in 0..3 {
        let dn = 6.0 * m * r2 * dr[i];
        let dq = 4.0 * r * r2 * dr[i] + if i == 2 { 2.0 * a * a * z } else { 0.0 };
        df[i] = (dn - f * (dq + dn)) * w;
    }
    let id = 1.0 / (r2 + a * a);
    let l = [(r * px + a * py) * id, (r * py - a * px) * id, z / r];
    let mut dl = [[0.0; 3]; 3]; // dl[i][j] = ∂_i l_j
    for i in 0..3 {
        let t = 2.0 * r * dr[i] * id;
        dl[i][0] = (dr[i] * px + if i == 0 { r } else if i == 1 { a } else { 0.0 }) * id - l[0] * t;
        dl[i][1] = (dr[i] * py + if i == 1 { r } else if i == 0 { -a } else { 0.0 }) * id - l[1] * t;
        dl[i][2] = (if i == 2 { 1.0 } else { 0.0 } - l[2] * dr[i]) / r;
    }
    let divl = dl[0][0] + dl[1][1] + dl[2][2];
    let ldf = l[0] * df[0] + l[1] * df[1] + l[2] * df[2];
    let mut out = Bg { a0: 1.0 / (1.0 + 2.0 * h), divb: ldf + f * divl, ..Default::default() };
    for j in 0..3 {
        out.beta[j] = f * l[j];
        for i in 0..3 {
            out.g[i][j] = if i == j { 1.0 } else { 0.0 } - f * l[i] * l[j];
        }
        out.divg[j] = -(ldf + f * divl) * l[j] - f * (l[0] * dl[0][j] + l[1] * dl[1][j] + l[2] * dl[2][j]);
    }
    // ψ_s = 1 + q P₂-like(r − m) P₂(cos θ), cos θ = z/r = l_z, and P_s = −2H l·∇ψ_s
    let (c, u) = (l[2], r - m);
    let (pc, px2) = (0.5 * (3.0 * c * c - 1.0), 0.5 * (3.0 * u * u - (m * m - a * a)));
    let (fr, fc) = (crate::kerr::Q2 * 3.0 * u * pc, crate::kerr::Q2 * px2 * 3.0 * c);
    let mut lg = 0.0;
    for i in 0..3 {
        lg += l[i] * (fr * dr[i] + fc * dl[i][2]);
    }
    (out, [1.0 + crate::kerr::Q2 * px2 * pc, -2.0 * h * lg])
}

/// Six-point Lagrange weights at t for the nodes 0..=5.
#[inline]
fn lag6(t: f64) -> [f64; 6] {
    const D: [f64; 6] = [-120.0, 24.0, -12.0, 12.0, -24.0, 120.0];
    let mut w = [0.0; 6];
    for (i, wi) in w.iter_mut().enumerate() {
        let mut p = 1.0;
        for j in 0..6 {
            if j != i {
                p *= t - j as f64;
            }
        }
        *wi = p / D[i];
    }
    w
}

/// Outflow of the state, one grid's two fields.
type F2 = [f64; 2];

struct AngGhost {
    a: usize,
    b: usize,
    /// patch, first (a, b) of the six sources, step in (a, b), weights
    p: usize,
    a0: usize,
    b0: usize,
    da: usize,
    db: usize,
    w: [f64; 6],
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Diag {
    pub t: f64,
    /// √∫(e_P² + |∇e_ψ|²) outside the horizon (shell inside R_cut, Cartesian outside).
    pub energy: f64,
    /// RMS e_ψ beyond 2.5M outside the sponge (shell alone: over R ≥ R_cut).
    pub far: f64,
    /// max |e_ψ| on the whole shell, inside the horizon included, and outside the horizon on both grids.
    pub shell_max: f64,
    pub out_max: f64,
    pub uncovered: usize,
}

pub struct Sim {
    pub p: Params,
    pub h: f64,
    pub dt: f64,
    pub t: f64,
    steps: usize,
    // shell
    pub na: usize,
    pub nr: usize,
    m: usize,
    dr: f64,
    dang: f64,
    pub su: Vec<F2>,
    scoef: Vec<[f64; 14]>,
    ang: Vec<Vec<AngGhost>>,
    // Cartesian
    pub n: usize,
    pub nz: usize,
    pub cu: Vec<F2>,
    pub kind: Vec<u8>,
    ghosts: Vec<usize>,
    boundary: Vec<usize>,
    sponge: Vec<f64>,
    ccoef: Vec<(Bg, F2)>,
    /// Work arrays of `step`: right-hand side, stage and start state of (shell, Cartesian).
    work: Vec<Vec<F2>>,
    pub uncovered: usize,
}

impl Sim {
    pub fn new(p: Params) -> Sim {
        let h = 1.0 / p.n_per_m as f64;
        let nr = ((p.r_out - p.r_in) / h).round() as usize;
        assert!(((p.r_out - p.r_in) - nr as f64 * h).abs() < 1e-9, "shell thickness not a multiple of h");
        let na = 2 * p.n_per_m;
        let m = na + 2 * G;
        let (n, nz) = if p.cartesian { ((2.0 * p.half / h).round() as usize + 1 + 2 * G, (p.half / h).round() as usize + 1 + 2 * G) } else { (0, 0) };
        let mut s = Sim {
            h,
            dt: p.courant * h,
            t: 0.0,
            steps: 0,
            na,
            nr,
            m,
            dr: h,
            dang: 2.0 * FRAC_PI_4 / na as f64,
            su: vec![[f64::NAN; 2]; 6 * (nr + 1 + 2 * G) * m * m],
            scoef: Vec::new(),
            ang: Vec::new(),
            n,
            nz,
            cu: vec![[f64::NAN; 2]; n * n * nz],
            kind: vec![HOLE; n * n * nz],
            ghosts: Vec::new(),
            boundary: Vec::new(),
            sponge: vec![0.0; n * n * nz],
            ccoef: Vec::new(),
            work: Vec::new(),
            uncovered: 0,
            p,
        };
        s.ang = (0..6).map(|q| s.angular_ghosts(q)).collect();
        for q in 0..s.kind.len() {
            let (i, j, k) = (q / (n * nz), (q / nz) % n, q % nz);
            s.kind[q] = if k < G {
                MIRROR
            } else if i < G || i >= n - G || j < G || j >= n - G || k >= nz - G {
                s.boundary.push(q);
                BOUNDARY
            } else {
                EVOLVED
            };
            if s.kind[q] == EVOLVED {
                let (w, l) = (s.p.sponge_w, s.p.half);
                s.sponge[q] = s.p.sponge_sigma * s.cpos(q).iter().map(|x| ((x.abs() - (l - w)) / w).max(0.0).powi(6)).sum::<f64>();
            }
        }
        s.set_mask(0.0);
        s.uncovered = 0;
        let ch = s.hole(0.0).0;
        let cs = s.shell(0.0).0;
        for q in 0..s.cu.len() {
            if s.kind[q] == EVOLVED {
                s.cu[q] = s.initial(s.cpos(q), ch);
            }
        }
        for q in 0..6 {
            for i in 0..=nr {
                for a in G..G + na {
                    for b in G..G + na {
                        let nn = s.dir(q, a, b);
                        let r = s.radius(i + G);
                        let ix = s.sidx(q, i + G, a, b);
                        s.su[ix] = s.initial([cs[0] + r * nn[0], cs[1] + r * nn[1], cs[2] + r * nn[2]], ch);
                    }
                }
            }
        }
        s
    }

    fn initial(&self, x: [f64; 3], c: [f64; 3]) -> F2 {
        let (e, p) = self.p.kerr.exact(x[0] - c[0], x[1] - c[1], x[2] - c[2]);
        let rg = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        [e + self.p.pulse_amp * (-(rg - 3.0).powi(2)).exp() * (1.0 + 0.3 * (x[0] + x[1]) / rg.max(1e-12)), p]
    }

    /// Position and velocity of the hole and of the shell.
    pub fn hole(&self, t: f64) -> ([f64; 3], f64) {
        ([self.p.hole_amp * (self.p.omega * t).sin(), 0.0, 0.0], self.p.hole_amp * self.p.omega * (self.p.omega * t).cos())
    }
    pub fn shell(&self, t: f64) -> ([f64; 3], f64) {
        ([self.p.shell_amp * (self.p.omega * t).sin(), 0.0, 0.0], self.p.shell_amp * self.p.omega * (self.p.omega * t).cos())
    }

    #[inline]
    fn sidx(&self, p: usize, i: usize, a: usize, b: usize) -> usize {
        ((p * (self.nr + 1 + 2 * G) + i) * self.m + a) * self.m + b
    }
    /// Radius of the radial index i (ghosts included, i = G at R_in).
    #[inline]
    fn radius(&self, i: usize) -> f64 {
        self.p.r_in + (i as f64 - G as f64) * self.dr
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
    /// The patch that owns a direction, and the fractional (a, b) indices on it (ghost offset included).
    #[inline]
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
        for a in 0..m {
            for b in 0..m {
                if inside(a) && inside(b) {
                    continue;
                }
                let (q, fa, fb) = self.locate(self.dir(p, a, b));
                let near = |f: f64| (f - f.round()).abs() < 1e-7;
                // one of the two coordinates is a grid line of the neighbour; interpolate along the other
                let along_b = near(fa) && inside(fa.round() as usize);
                assert!(along_b || (near(fb) && inside(fb.round() as usize)), "ghost not on a grid line: {fa} {fb}");
                let f = if along_b { fb } else { fa };
                let base = ((f.floor() as isize) - 2).clamp(G as isize, (G + na - 6) as isize) as usize;
                let w = lag6(f - base as f64);
                out.push(if along_b { AngGhost { a, b, p: q, a0: fa.round() as usize, b0: base, da: 0, db: 1, w } } else { AngGhost { a, b, p: q, a0: base, b0: fb.round() as usize, da: 1, db: 0, w } });
            }
        }
        out
    }

    #[inline]
    fn cpos(&self, q: usize) -> [f64; 3] {
        let (n, nz) = (self.n, self.nz);
        let e = G as f64 * self.h;
        [-self.p.half - e + (q / (n * nz)) as f64 * self.h, -self.p.half - e + ((q / nz) % n) as f64 * self.h, -e + (q % nz) as f64 * self.h]
    }

    /// Evolved, ghost and unused Cartesian points around the shell's centre at time t.
    fn set_mask(&mut self, t: f64) {
        if !self.p.cartesian {
            return;
        }
        let c = self.shell(t).0;
        let (rc, rg) = (self.p.r_cut, self.p.r_cut - 3.0 * self.h * (1.0 + 1e-12));
        self.ghosts.clear();
        let reach = if self.steps == 0 { f64::INFINITY } else { rc + 3.0 * self.h };
        let near = |x: f64, c: f64| (x - c).abs() <= reach;
        let (n, nz) = (self.n, self.nz);
        let mut q = 0;
        while q < self.kind.len() {
            if q % nz == 0 {
                let x = self.cpos(q);
                if !near(x[0], c[0]) {
                    q += n * nz;
                    continue;
                }
                if !near(x[1], 0.0) {
                    q += nz;
                    continue;
                }
            }
            q += 1;
            let q = q - 1;
            let k = self.kind[q];
            if k == BOUNDARY || k == MIRROR {
                continue;
            }
            let x = self.cpos(q);
            let d = ((x[0] - c[0]).powi(2) + x[1] * x[1] + x[2] * x[2]).sqrt();
            let nk = if d >= rc { EVOLVED } else if d >= rg { GHOST } else { HOLE };
            if nk == EVOLVED && k != EVOLVED {
                assert!(k == GHOST || self.steps == 0, "uncovered a point without a value");
                self.uncovered += 1;
            }
            if nk == GHOST {
                self.ghosts.push(q);
            } else if nk == HOLE {
                self.cu[q] = [f64::NAN; 2];
            }
            self.kind[q] = nk;
        }
    }

    fn fill_angular(&self, su: &mut [F2], lo: usize, hi: usize) {
        for p in 0..6 {
            for i in lo..hi {
                for g in &self.ang[p] {
                    let mut v = [0.0; 2];
                    for (k, w) in g.w.iter().enumerate() {
                        let s = su[self.sidx(g.p, i, g.a0 + k * g.da, g.b0 + k * g.db)];
                        v[0] += w * s[0];
                        v[1] += w * s[1];
                    }
                    su[self.sidx(p, i, g.a, g.b)] = v;
                }
            }
        }
    }

    /// The shell's fields at ξ (relative to its centre).
    fn from_shell(&self, su: &[F2], xi: [f64; 3]) -> F2 {
        let r = (xi[0] * xi[0] + xi[1] * xi[1] + xi[2] * xi[2]).sqrt();
        let (p, fa, fb) = self.locate(xi);
        let fr = (r - self.p.r_in) / self.dr + G as f64;
        let bi = ((fr.floor() as isize) - 2).clamp(G as isize, (G + self.nr - 5) as isize) as usize;
        debug_assert!(fr >= G as f64 && fr <= (G + self.nr) as f64, "outside the shell: r = {r}");
        let (ba, bb) = ((fa.floor() as usize) - 2, (fb.floor() as usize) - 2);
        let (wr, wa, wb) = (lag6(fr - bi as f64), lag6(fa - ba as f64), lag6(fb - bb as f64));
        let mut v = [0.0; 2];
        for i in 0..6 {
            for a in 0..6 {
                let w = wr[i] * wa[a];
                let q = self.sidx(p, bi + i, ba + a, bb);
                let mut s = [0.0; 2];
                for b in 0..6 {
                    s[0] += wb[b] * su[q + b][0];
                    s[1] += wb[b] * su[q + b][1];
                }
                v[0] += w * s[0];
                v[1] += w * s[1];
            }
        }
        v
    }

    /// The Cartesian fields at x (z → −z symmetric); reads evolved points (and their mirror images) only.
    fn from_cartesian(&self, cu: &[F2], x: [f64; 3]) -> F2 {
        let e = G as f64 * self.h;
        let f = [(x[0] + self.p.half + e) / self.h, (x[1] + self.p.half + e) / self.h, (x[2].abs() + e) / self.h];
        let b = [f[0].floor() as usize - 2, f[1].floor() as usize - 2, f[2].floor() as usize - 2];
        let w = [lag6(f[0] - b[0] as f64), lag6(f[1] - b[1] as f64), lag6(f[2] - b[2] as f64)];
        let mut v = [0.0; 2];
        for i in 0..6 {
            for j in 0..6 {
                let q = ((b[0] + i) * self.n + b[1] + j) * self.nz + b[2];
                let mut s = [0.0; 2];
                for k in 0..6 {
                    debug_assert!(self.kind[q + k] == EVOLVED || self.kind[q + k] == MIRROR);
                    s[0] += w[2][k] * cu[q + k][0];
                    s[1] += w[2][k] * cu[q + k][1];
                }
                let wij = w[0][i] * w[1][j];
                v[0] += wij * s[0];
                v[1] += wij * s[1];
            }
        }
        v
    }

    /// All ghost values of a state at time t.
    fn prepare(&self, su: &mut [F2], cu: &mut [F2], t: f64) {
        let (ch, _) = self.hole(t);
        let (cs, _) = self.shell(t);
        let (nr, na) = (self.nr, self.na);
        if self.p.cartesian {
            let (n, nz) = (self.n, self.nz);
            for &q in &self.boundary {
                let x = self.cpos(q);
                let (e, p) = self.p.kerr.exact(x[0] - ch[0], x[1], x[2]);
                cu[q] = [e, p];
            }
            cu.par_chunks_mut(nz).for_each(|c| {
                for k in 0..G {
                    c[k] = c[2 * G - k];
                }
            });
            let _ = n;
        }
        self.fill_angular(su, G, G + nr + 1);
        // both transfers read evolved points and the ghosts filled above
        let sr: &[F2] = su;
        let cr: &[F2] = cu;
        let cg: Vec<F2> = self
            .ghosts
            .par_iter()
            .map(|&q| {
                let x = self.cpos(q);
                self.from_shell(sr, [x[0] - cs[0], x[1] - cs[1], x[2] - cs[2]])
            })
            .collect();
        let sg: Vec<F2> = (0..6 * G * na * na)
            .into_par_iter()
            .map(|e| {
                let (p, l, a, b) = (e / (G * na * na), (e / (na * na)) % G, (e / na) % na, e % na);
                let nn = self.dir(p, a + G, b + G);
                let r = self.radius(G + nr + 1 + l);
                let x = [cs[0] + r * nn[0], cs[1] + r * nn[1], cs[2] + r * nn[2]];
                if self.p.cartesian {
                    self.from_cartesian(cr, x)
                } else {
                    let (e, p) = self.p.kerr.exact(x[0] - ch[0], x[1], x[2]);
                    [e, p]
                }
            })
            .collect();
        for (v, &q) in cg.iter().zip(&self.ghosts) {
            cu[q] = *v;
            // the mirror image of a ghost next to the plane z = 0
            let k = q % self.nz;
            if k > G && k <= 2 * G {
                cu[q - 2 * (k - G)] = *v;
            }
        }
        for (e, v) in sg.iter().enumerate() {
            let (p, l, a, b) = (e / (G * na * na), (e / (na * na)) % G, (e / na) % na, e % na);
            su[self.sidx(p, G + nr + 1 + l, a + G, b + G)] = *v;
        }
        let w: &[f64] = match self.p.k_in {
            5 => &[5.0, -10.0, 10.0, -5.0, 1.0],
            4 => &[4.0, -6.0, 4.0, -1.0],
            k => panic!("k_in = {k}"),
        };
        for p in 0..6 {
            for i in (0..G).rev() {
                for a in G..G + na {
                    for b in G..G + na {
                        let mut v = [0.0; 2];
                        for (k, wk) in w.iter().enumerate() {
                            let s = su[self.sidx(p, i + 1 + k, a, b)];
                            v[0] += wk * s[0];
                            v[1] += wk * s[1];
                        }
                        su[self.sidx(p, i, a, b)] = v;
                    }
                }
            }
        }
        self.fill_angular(su, 0, G);
        self.fill_angular(su, G + nr + 1, 2 * G + nr + 1);
    }

    /// Shell coefficients at time t: a0, B^a (3), div β, G^ab (RR, Rξ, Rη, ξξ, ξη, ηη), L^a (3).
    fn shell_coef(&self, p: usize, i: usize, a: usize, b: usize, ch: [f64; 3], cs: [f64; 3], dv: f64) -> [f64; 14] {
        let n = self.dir(p, a, b);
        let r = self.radius(i);
        let y = [r * n[0], r * n[1], r * n[2]];
        let bg = background(&self.p.kerr, [y[0] + cs[0] - ch[0], y[1], y[2]]);
        let ax = p / 2;
        let mut jac = [n, [0.0; 3], [0.0; 3]];
        let mut lap = [0.0; 3];
        let tr = bg.g[0][0] + bg.g[1][1] + bg.g[2][2];
        let mut gnn = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                gnn += bg.g[i][j] * n[i] * n[j];
            }
        }
        lap[0] = (tr - gnn) / r;
        for d in 1..3 {
            let v = (ax + d) % 3;
            let (yu, yv) = (y[ax], y[v]);
            let s = yu * yu + yv * yv;
            jac[d][ax] = -yv / s;
            jac[d][v] = yu / s;
            lap[d] = (2.0 * yu * yv * (bg.g[ax][ax] - bg.g[v][v]) + 2.0 * (yv * yv - yu * yu) * bg.g[ax][v]) / (s * s);
        }
        let mut be = bg.beta;
        be[0] += dv;
        let dot = |u: &[f64; 3], v: &[f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
        let mut o = [0.0; 14];
        o[0] = bg.a0;
        o[4] = bg.divb;
        for d in 0..3 {
            o[1 + d] = dot(&be, &jac[d]);
            o[11 + d] = lap[d] + dot(&bg.divg, &jac[d]);
        }
        for (e, (d1, d2)) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].into_iter().enumerate() {
            for i in 0..3 {
                o[5 + e] += jac[d1][i] * dot(&bg.g[i], &jac[d2]);
            }
        }
        o
    }

    fn update_coef(&mut self, t: f64) {
        let ((ch, vh), (cs, vs)) = (self.hole(t), self.shell(t));
        let relative = self.p.hole_amp != self.p.shell_amp;
        if self.scoef.is_empty() || relative {
            let (m, na) = (self.m, self.na);
            let this = &*self;
            let v: Vec<[f64; 14]> = (0..6 * (this.nr + 1 + 2 * G) * m * m)
                .into_par_iter()
                .map(|q| {
                    let (b, a, i, p) = (q % m, (q / m) % m, (q / (m * m)) % (this.nr + 1 + 2 * G), q / (m * m * (this.nr + 1 + 2 * G)));
                    let ok = |a: usize| (G..G + na).contains(&a);
                    if ok(a) && ok(b) && (G..=G + this.nr).contains(&i) { this.shell_coef(p, i, a, b, ch, cs, vs - vh) } else { [0.0; 14] }
                })
                .collect();
            self.scoef = v;
        }
        if self.p.cartesian && self.p.hole_amp == 0.0 && self.ccoef.is_empty() {
            let this = &*self;
            // the hole is at rest: every point the cut may ever uncover gets its coefficients once
            let v: Vec<(Bg, F2)> = (0..this.kind.len())
                .into_par_iter()
                .map(|q| {
                    let x = this.cpos(q);
                    if x[0] * x[0] + x[1] * x[1] + x[2] * x[2] < 1.0 { Default::default() } else { background_exact(&this.p.kerr, x) }
                })
                .collect();
            self.ccoef = v;
        }
    }

    fn rhs(&self, su: &[F2], cu: &[F2], t: f64, ks: &mut [F2], kc: &mut [F2]) {
        let (h, m, na, nr) = (self.h, self.m, self.na, self.nr);
        let ko = self.p.sigma_ko / (64.0 * h);
        let d = [self.dr, self.dang, self.dang];
        let layer = m * m;
        let nlay = nr + 1 + 2 * G;
        ks.par_chunks_mut(layer).enumerate().for_each(|(pl, out)| {
            let i = pl % nlay;
            if !(G..=G + nr).contains(&i) {
                return;
            }
            for a in G..G + na {
                for b in G..G + na {
                    let q = pl * layer + a * m + b;
                    let c = &self.scoef[q];
                    let e = derivs(su, q, [layer, m, 1], d);
                    let mut k = [c[0] * su[q][1] + ko * e.ko[0], c[4] * su[q][1] + ko * e.ko[1]];
                    for x in 0..3 {
                        k[0] += c[1 + x] * e.d1[x][0];
                        k[1] += c[1 + x] * e.d1[x][1] + c[11 + x] * e.d1[x][0];
                    }
                    k[1] += c[5] * e.d2[0] + c[8] * e.d2[1] + c[10] * e.d2[2] + 2.0 * (c[6] * e.mx[0] + c[7] * e.mx[1] + c[9] * e.mx[2]);
                    out[a * m + b] = k;
                }
            }
        });
        if !self.p.cartesian {
            return;
        }
        let (n, nz) = (self.n, self.nz);
        let (ch, vh) = self.hole(t);
        let stat = !self.ccoef.is_empty();
        kc.par_chunks_mut(n * nz).enumerate().for_each(|(i, out)| {
            for (jk, o) in out.iter_mut().enumerate() {
                let q = i * n * nz + jk;
                if self.kind[q] != EVOLVED {
                    continue;
                }
                let x = self.cpos(q);
                let y = [x[0] - ch[0], x[1], x[2]];
                let (bg, [es, ep]) = if stat { self.ccoef[q] } else { background_exact(&self.p.kerr, y) };
                let e = derivs(cu, q, [n * nz, nz, 1], [h; 3]);
                let be = [bg.beta[0] - vh, bg.beta[1], bg.beta[2]];
                let mut k = [bg.a0 * cu[q][1] + ko * e.ko[0], bg.divb * cu[q][1] + ko * e.ko[1]];
                for a in 0..3 {
                    k[0] += be[a] * e.d1[a][0];
                    k[1] += be[a] * e.d1[a][1] + bg.divg[a] * e.d1[a][0] + bg.g[a][a] * e.d2[a];
                }
                k[1] += 2.0 * (bg.g[0][1] * e.mx[0] + bg.g[0][2] * e.mx[1] + bg.g[1][2] * e.mx[2]);
                if self.sponge[q] > 0.0 {
                    k[0] -= self.sponge[q] * (cu[q][0] - es);
                    k[1] -= self.sponge[q] * (cu[q][1] - ep);
                }
                *o = k;
            }
        });
    }

    pub fn step(&mut self) {
        let (t, dt) = (self.t, self.dt);
        let mut su = std::mem::take(&mut self.su);
        let mut cu = std::mem::take(&mut self.cu);
        self.update_coef(t);
        self.prepare(&mut su, &mut cu, t);
        if self.work.is_empty() {
            self.work = [su.len(), cu.len()].iter().flat_map(|&l| (0..3).map(move |_| vec![[0.0; 2]; l])).collect();
        }
        let mut work = std::mem::take(&mut self.work);
        let [ks, ys, s0, kc, yc, c0] = &mut work[..] else { unreachable!() };
        for (d, s) in [(&mut *ys, &su), (&mut *s0, &su), (&mut *yc, &cu), (&mut *c0, &cu)] {
            d.copy_from_slice(s);
        }
        // su, cu accumulate the result; ys, yc hold the stage
        for (st, (b, next)) in [(1.0 / 6.0, 0.5), (1.0 / 3.0, 0.5), (1.0 / 3.0, 1.0), (1.0 / 6.0, 0.0)].into_iter().enumerate() {
            let ts = t + [0.0, 0.5, 0.5, 1.0][st] * dt;
            if st > 0 {
                self.update_coef(ts);
                self.prepare(ys, yc, ts);
            }
            self.rhs(ys, yc, ts, ks, kc);
            let up = |acc: &mut Vec<F2>, y: &mut Vec<F2>, u0: &Vec<F2>, k: &Vec<F2>| {
                acc.par_iter_mut().zip(y.par_iter_mut()).zip(u0.par_iter().zip(k.par_iter())).with_min_len(4096).for_each(|((ac, y), (u, k))| {
                    for f in 0..2 {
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
        // ghosts of the new state with the old cut: the values uncovered points start from
        self.prepare(&mut su, &mut cu, self.t);
        self.su = su;
        self.cu = cu;
        if self.p.shell_amp != 0.0 {
            self.set_mask(self.t);
            let (mut su, mut cu) = (std::mem::take(&mut self.su), std::mem::take(&mut self.cu));
            self.prepare(&mut su, &mut cu, self.t);
            self.su = su;
            self.cu = cu;
        }
    }

    /// Fill the ghosts of the present state (needed before `diag` at t = 0).
    pub fn refresh(&mut self) {
        let (mut su, mut cu) = (std::mem::take(&mut self.su), std::mem::take(&mut self.cu));
        self.prepare(&mut su, &mut cu, self.t);
        self.su = su;
        self.cu = cu;
        self.update_coef(self.t);
    }

    pub fn diag(&self) -> Diag {
        let kerr = self.p.kerr;
        let rp = kerr.r_plus();
        let ch = self.hole(self.t).0;
        let cs = self.shell(self.t).0;
        let mut d = Diag { t: self.t, uncovered: self.uncovered, ..Default::default() };
        let (m, na) = (self.m, self.na);
        let mut en = 0.0;
        let (mut far, mut cnt) = (0.0, 0.0);
        for p in 0..6 {
            for i in G..=G + self.nr {
                let r = self.radius(i);
                // radial weight: the part of the point's cell inside R_cut
                let wr = (self.p.r_cut.min(r + 0.5 * self.dr) - (r - 0.5 * self.dr)).max(0.0);
                for a in G..G + na {
                    for b in G..G + na {
                        let q = self.sidx(p, i, a, b);
                        let n = self.dir(p, a, b);
                        let y = [r * n[0] + cs[0] - ch[0], r * n[1], r * n[2]];
                        let (es, gs) = kerr.exact_grad(y[0], y[1], y[2]);
                        let ep = self.su[q][1] - kerr.exact(y[0], y[1], y[2]).1;
                        let e = self.su[q][0] - es;
                        if !e.is_finite() {
                            d.shell_max = f64::INFINITY;
                            d.energy = f64::INFINITY;
                            return d;
                        }
                        d.shell_max = d.shell_max.max(e.abs());
                        let (x, yy) = (self.angle(a).tan(), self.angle(b).tan());
                        let dom = (1.0 + x * x) * (1.0 + yy * yy) / (1.0 + x * x + yy * yy).powf(1.5) * self.dang * self.dang;
                        if !self.p.cartesian && r >= self.p.r_cut {
                            far += e * e * dom * r * r;
                            cnt += dom * r * r;
                        }
                        if kerr.r(y[0], y[1], y[2]) <= rp {
                            continue;
                        }
                        d.out_max = d.out_max.max(e.abs());
                        if wr == 0.0 {
                            continue;
                        }
                        // gradient from the patch derivatives
                        let dv = derivs(&self.su, q, [m * m, m, 1], [self.dr, self.dang, self.dang]).d1;
                        let ax = p / 2;
                        let z = [r * n[0], r * n[1], r * n[2]];
                        let mut g = [n[0] * dv[0][0], n[1] * dv[0][0], n[2] * dv[0][0]];
                        for k in 1..3 {
                            let v = (ax + k) % 3;
                            let s = z[ax] * z[ax] + z[v] * z[v];
                            g[ax] -= z[v] / s * dv[k][0];
                            g[v] += z[ax] / s * dv[k][0];
                        }
                        en += (ep * ep + (0..3).map(|k| (g[k] - gs[k]).powi(2)).sum::<f64>()) * dom * r * r * wr;
                    }
                }
            }
        }
        if self.p.cartesian {
            let (n, nz, h) = (self.n, self.nz, self.h);
            let lim = self.p.half - self.p.sponge_w;
            let parts: Vec<[f64; 4]> = (0..n)
                .into_par_iter()
                .map(|i| {
                    let mut s = [0.0f64; 4];
                    for q in i * n * nz..(i + 1) * n * nz {
                        if self.kind[q] != EVOLVED {
                            continue;
                        }
                        let x = self.cpos(q);
                        let y = [x[0] - ch[0], x[1], x[2]];
                        let (es, gs) = kerr.exact_grad(y[0], y[1], y[2]);
                        let ep = self.cu[q][1] - kerr.exact(y[0], y[1], y[2]).1;
                        let e = self.cu[q][0] - es;
                        let w = if q % nz == G { 1.0 } else { 2.0 };
                        if y[0] * y[0] + y[1] * y[1] + y[2] * y[2] >= 6.25 && x.iter().all(|v| v.abs() <= lim) {
                            s[0] += w * e * e;
                            s[1] += w;
                        }
                        s[2] = s[2].max(if e.is_finite() { e.abs() } else { f64::INFINITY });
                        let dv = derivs(&self.cu, q, [n * nz, nz, 1], [h; 3]).d1;
                        s[3] += w * h * h * h * (ep * ep + (0..3).map(|k| (dv[k][0] - gs[k]).powi(2)).sum::<f64>());
                    }
                    s
                })
                .collect();
            for s in parts {
                far += s[0];
                cnt += s[1];
                d.out_max = d.out_max.max(s[2]);
                en += s[3];
            }
        }
        d.far = (far / cnt).sqrt();
        d.energy = en.sqrt();
        d
    }

    /// Largest error of the right-hand side on the exact stationary field at time t, away from the inner edge (radii
    /// above 1.8, the same region on every grid): (shell, Cartesian). On the shell ∂_t|_ξ ψ_s = (ċ_s − ċ_h)·∇ψ_s; test T0.
    pub fn rhs_error(&mut self, t: f64) -> (f64, f64) {
        self.t = t;
        self.set_mask(t);
        let ((ch, vh), (cs, vs)) = (self.hole(t), self.shell(t));
        let kerr = self.p.kerr;
        for q in 0..self.cu.len() {
            if self.kind[q] == EVOLVED {
                let x = self.cpos(q);
                let e = kerr.exact(x[0] - ch[0], x[1], x[2]);
                self.cu[q] = [e.0, e.1];
            }
        }
        let na = self.na;
        let mut pts = Vec::new();
        for p in 0..6 {
            for i in G..=G + self.nr {
                for a in G..G + na {
                    for b in G..G + na {
                        let (n, r) = (self.dir(p, a, b), self.radius(i));
                        let y = [r * n[0] + cs[0] - ch[0], r * n[1], r * n[2]];
                        let q = self.sidx(p, i, a, b);
                        let e = kerr.exact(y[0], y[1], y[2]);
                        self.su[q] = [e.0, e.1];
                        if r > 1.8 {
                            pts.push((q, y));
                        }
                    }
                }
            }
        }
        self.scoef.clear();
        self.refresh();
        let (mut ks, mut kc) = (vec![[0.0; 2]; self.su.len()], vec![[0.0; 2]; self.cu.len()]);
        self.rhs(&self.su, &self.cu, t, &mut ks, &mut kc);
        let es = pts.iter().map(|&(q, y)| (ks[q][0] - (vs - vh) * kerr.exact_grad(y[0], y[1], y[2]).1[0]).abs()).fold(0.0, f64::max);
        // with the shell tracking the hole (or either at rest) P is checked too
        let es = if vs == vh { pts.iter().map(|&(q, _)| ks[q][1].abs()).fold(es, f64::max) } else { es };
        let mut ec: f64 = 0.0;
        for q in 0..self.cu.len() {
            if self.kind[q] == EVOLVED && self.sponge[q] == 0.0 {
                let x = self.cpos(q);
                let g = kerr.exact_grad(x[0] - ch[0], x[1], x[2]).1;
                ec = ec.max((kc[q][0] + vh * g[0]).abs());
                if vh == 0.0 {
                    ec = ec.max(kc[q][1].abs());
                }
            }
        }
        (es, ec)
    }

    /// ψ and P at the Cartesian points shared by the grids (multiples of 1/4, z ≥ 0; NaN where not evolved).
    pub fn common(&self) -> Vec<F2> {
        let s = self.p.n_per_m / 4;
        let (mx, mz) = ((self.n - 1 - 2 * G) / s + 1, (self.nz - 1 - 2 * G) / s + 1);
        let mut out = Vec::new();
        for i in 0..mx {
            for j in 0..mx {
                for k in 0..mz {
                    let q = ((G + i * s) * self.n + G + j * s) * self.nz + G + k * s;
                    out.push(if self.kind[q] == EVOLVED { self.cu[q] } else { [f64::NAN; 2] });
                }
            }
        }
        out
    }
}

struct D {
    d1: [F2; 3],
    d2: [f64; 3],
    mx: [f64; 3],
    ko: F2,
}

/// Centred differences at q: first derivatives of ψ and P, second derivatives of ψ (diagonal; mixed 01, 02, 12), and Σ δ⁶.
#[inline(always)]
fn derivs(u: &[F2], q: usize, st: [usize; 3], d: [f64; 3]) -> D {
    assert!(q >= 3 * st[0] && q + 3 * st[0] < u.len());
    // SAFETY: evolved points have three layers of points on every side, so with the check above every offset used here
    // (at most 3 along an axis, 2 + 2 across two axes) stays inside the array.
    let at = |i: usize| -> F2 { unsafe { *u.get_unchecked(i) } };
    let mut o = D { d1: [[0.0; 2]; 3], d2: [0.0; 3], mx: [0.0; 3], ko: [0.0; 2] };
    let u0 = at(q);
    for a in 0..3 {
        let s = st[a];
        let (m3, m2, m1, p1, p2, p3) = (at(q - 3 * s), at(q - 2 * s), at(q - s), at(q + s), at(q + 2 * s), at(q + 3 * s));
        let i12 = 1.0 / (12.0 * d[a]);
        for f in 0..2 {
            o.d1[a][f] = ((m2[f] - p2[f]) + 8.0 * (p1[f] - m1[f])) * i12;
            o.ko[f] += (m3[f] + p3[f]) - 6.0 * (m2[f] + p2[f]) + 15.0 * (m1[f] + p1[f]) - 20.0 * u0[f];
        }
        o.d2[a] = (16.0 * (m1[0] + p1[0]) - (m2[0] + p2[0]) - 30.0 * u0[0]) * i12 / d[a];
    }
    for (e, (a, b)) in [(0usize, 1usize), (0, 2), (1, 2)].into_iter().enumerate() {
        let (sa, sb) = (st[a], st[b]);
        let row = |c: usize| (at(c - 2 * sb)[0] - at(c + 2 * sb)[0]) + 8.0 * (at(c + sb)[0] - at(c - sb)[0]);
        o.mx[e] = ((row(q - 2 * sa) - row(q + 2 * sa)) + 8.0 * (row(q + sa) - row(q - sa))) / (144.0 * d[a] * d[b]);
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params(n: usize) -> Params {
        Params { kerr: Kerr { m: 1.0, a: 0.7 }, n_per_m: n, half: 4.0, r_in: 1.3, r_cut: 2.0, r_out: 2.55, hole_amp: 0.0, shell_amp: 0.0, omega: 0.3, sigma_ko: 0.0, courant: 0.25, k_in: 5, cartesian: true, pulse_amp: 0.0, sponge_w: 1.0, sponge_sigma: 0.0 }
    }

    #[test]
    fn background_derivatives() {
        let k = Kerr { m: 1.0, a: 0.7 };
        for x in [[1.1, 0.4, 0.6], [-1.5, 0.9, -0.8], [0.3, -0.2, 1.4]] {
            let (b, ex) = background_exact(&k, x);
            let ko = k.exact(x[0], x[1], x[2]);
            assert!((ex[0] - ko.0).abs() < 1e-13 && (ex[1] - ko.1).abs() < 1e-13);
            let o = k.background(x[0], x[1], x[2]);
            assert!((b.a0 - o.a0).abs() < 1e-14 && (b.beta[1] - o.beta[1]).abs() < 1e-14 && (b.g[0][2] - o.gup[2]).abs() < 1e-14);
            let e = 1e-4;
            let (mut db, mut dg) = (0.0, [0.0; 3]);
            for i in 0..3 {
                let (mut p, mut m) = (x, x);
                p[i] += e;
                m[i] -= e;
                let (p, m) = (background(&k, p), background(&k, m));
                db += (p.beta[i] - m.beta[i]) / (2.0 * e);
                for j in 0..3 {
                    dg[j] += (p.g[i][j] - m.g[i][j]) / (2.0 * e);
                }
            }
            assert!((db - b.divb).abs() < 1e-6, "{db} {}", b.divb);
            for j in 0..3 {
                assert!((dg[j] - b.divg[j]).abs() < 1e-6, "{j}: {} {}", dg[j], b.divg[j]);
            }
        }
    }

    /// T0: the right-hand side on the exact field, ghosts from the joining, converges at order ≥ 3.5: at rest, with the
    /// shell tracking the moving hole, and with the shell moving past a hole at rest.
    #[test]
    fn t0_right_hand_side() {
        for (hole, shell) in [(0.0, 0.0), (1.0, 1.0), (0.0, 0.15)] {
            let e: Vec<(f64, f64)> = [8, 12, 16]
                .iter()
                .map(|&n| Sim::new(Params { hole_amp: hole, shell_amp: shell, ..params(n) }).rhs_error(0.7))
                .collect();
            let ord = |a: f64, b: f64, r: f64| (a / b).ln() / r.ln();
            eprintln!("hole {hole} shell {shell}: {e:?}, orders shell {:.2} {:.2}, Cartesian {:.2} {:.2}", ord(e[0].0, e[1].0, 1.5), ord(e[1].0, e[2].0, 4.0 / 3.0), ord(e[0].1, e[1].1, 1.5), ord(e[1].1, e[2].1, 4.0 / 3.0));
            assert!(ord(e[0].0, e[2].0, 2.0) >= 3.5 && ord(e[0].1, e[2].1, 2.0) >= 3.5);
        }
    }

    /// No unused (NaN) Cartesian point is ever read, moving included.
    #[test]
    fn stays_finite_moving() {
        let mut s = Sim::new(Params { hole_amp: 1.0, shell_amp: 1.0, sigma_ko: 0.1, sponge_sigma: 20.0, ..params(8) });
        for _ in 0..64 {
            s.step();
        }
        let d = s.diag();
        assert!(d.energy < 1e-1 && d.uncovered > 0, "{d:?}");
    }
}
