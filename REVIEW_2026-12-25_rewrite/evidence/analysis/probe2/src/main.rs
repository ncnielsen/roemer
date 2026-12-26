// Probe ANA-1: exact four-metrics (closed form) -> (gamma, K, alpha, beta) by 8th-order differences, and an independent
// Riemann tensor of the four-metric; compared with the code's E, B, Psi4, horizons, charges.
use numerical_relativity::analysis::{horizon::*, psi4::*, sphere::*};
use numerical_relativity::initial_data::punctures::*;
use numerical_relativity::spacetime::z4c_grid::*;
use std::time::Instant;
type M4 = [[f64; 4]; 4];
type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);
const IJ: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
const C1: [f64; 4] = [4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0];
const C2: [f64; 5] = [-205.0 / 72.0, 8.0 / 5.0, -1.0 / 5.0, 8.0 / 315.0, -1.0 / 560.0];
fn d1(g: &dyn Fn([f64; 4]) -> M4, x: [f64; 4], a: usize, d: f64) -> M4 {
    let mut r = [[0.0; 4]; 4];
    for (k, c) in C1.iter().enumerate() {
        let (mut p, mut m) = (x, x);
        p[a] += d * (k + 1) as f64;
        m[a] -= d * (k + 1) as f64;
        let (gp, gm) = (g(p), g(m));
        for i in 0..4 { for j in 0..4 { r[i][j] += c * (gp[i][j] - gm[i][j]) / d; } }
    }
    r
}
fn d2(g: &dyn Fn([f64; 4]) -> M4, x: [f64; 4], a: usize, b: usize, d: f64) -> M4 {
    if a != b {
        let f = |y: [f64; 4]| d1(g, y, a, d);
        return d1(&f, x, b, d);
    }
    let mut r = [[0.0; 4]; 4];
    let g0 = g(x);
    for i in 0..4 { for j in 0..4 { r[i][j] = C2[0] * g0[i][j] / d / d; } }
    for k in 1..5 {
        let (mut p, mut m) = (x, x);
        p[a] += d * k as f64;
        m[a] -= d * k as f64;
        let (gp, gm) = (g(p), g(m));
        for i in 0..4 { for j in 0..4 { r[i][j] += C2[k] * (gp[i][j] + gm[i][j]) / d / d; } }
    }
    r
}
fn inv4(m: &M4) -> M4 {
    let mut a = *m;
    let mut r = [[0.0; 4]; 4];
    for i in 0..4 { r[i][i] = 1.0; }
    for c in 0..4 {
        let p = (c..4).max_by(|&i, &j| a[i][c].abs().partial_cmp(&a[j][c].abs()).unwrap()).unwrap();
        a.swap(c, p); r.swap(c, p);
        let q = a[c][c];
        for j in 0..4 { a[c][j] /= q; r[c][j] /= q; }
        for i in 0..4 { if i != c { let f = a[i][c]; for j in 0..4 { a[i][j] -= f * a[c][j]; r[i][j] -= f * r[c][j]; } } }
    }
    r
}
/// Riemann tensor with all indices down.
fn riemann(g: &dyn Fn([f64; 4]) -> M4, x: [f64; 4], d: f64) -> Vec<f64> {
    let g0 = g(x);
    let gi = inv4(&g0);
    let dg: Vec<M4> = (0..4).map(|a| d1(g, x, a, d)).collect();
    let mut ddg = vec![[[0.0; 4]; 4]; 16];
    for a in 0..4 { for b in a..4 { let v = d2(g, x, a, b, d); ddg[4 * a + b] = v; ddg[4 * b + a] = v; } }
    let mut gl = [[[0.0; 4]; 4]; 4]; // Gamma_{e bc}
    for e in 0..4 { for b in 0..4 { for c in 0..4 { gl[e][b][c] = 0.5 * (dg[b][e][c] + dg[c][e][b] - dg[e][b][c]); } } }
    let mut r = vec![0.0; 256];
    for a in 0..4 { for b in 0..4 { for c in 0..4 { for dd in 0..4 {
        let mut v = 0.5 * (ddg[4 * b + c][a][dd] + ddg[4 * a + dd][b][c] - ddg[4 * a + c][b][dd] - ddg[4 * b + dd][a][c]);
        for e in 0..4 { for f in 0..4 { v += gi[e][f] * (gl[e][b][c] * gl[f][a][dd] - gl[e][b][dd] * gl[f][a][c]); } }
        r[64 * a + 16 * b + 4 * c + dd] = v;
    } } } }
    r
}
fn adm_of(g: &dyn Fn([f64; 4]) -> M4, x3: [f64; 3], d: f64) -> Adm {
    let x = [0.0, x3[0], x3[1], x3[2]];
    let g0 = g(x);
    let gi = inv4(&g0);
    let al = (-1.0 / gi[0][0]).sqrt();
    let bu = [gi[0][1] * al * al, gi[0][2] * al * al, gi[0][3] * al * al];
    let dg: Vec<M4> = (0..4).map(|a| d1(g, x, a, d)).collect();
    // K_ij = -alpha Gamma^0_ij
    let mut k = [0.0; 6];
    let mut ga = [0.0; 6];
    for (s, &(i, j)) in IJ.iter().enumerate() {
        ga[s] = g0[i + 1][j + 1];
        let mut v = 0.0;
        for e in 0..4 { v += gi[0][e] * 0.5 * (dg[i + 1][e][j + 1] + dg[j + 1][e][i + 1] - dg[e][i + 1][j + 1]); }
        k[s] = -al * v;
    }
    (ga, k, al, bu)
}
/// Kerr in Kerr-Schild form, spin direction s (unit), boosted with velocity v along unit vector b (Lorentz).
#[derive(Clone, Copy)]
struct Kerr { m: f64, a: f64, s: [f64; 3], v: f64, b: [f64; 3] }
impl Kerr {
    fn g(&self, x: [f64; 4]) -> M4 {
        let gm = 1.0 / (1.0 - self.v * self.v).sqrt();
        // rest-frame coordinates X = Lambda x : hole moves with +v along b
        let bx = self.b[0] * x[1] + self.b[1] * x[2] + self.b[2] * x[3];
        let t0 = gm * (x[0] - self.v * bx);
        let par = gm * (bx - self.v * x[0]);
        let y: Vec<f64> = (0..3).map(|i| x[i + 1] + (par - bx) * self.b[i]).collect();
        let _ = t0;
        let z = y[0] * self.s[0] + y[1] * self.s[1] + y[2] * self.s[2];
        let r2 = y[0] * y[0] + y[1] * y[1] + y[2] * y[2];
        let q = r2 - self.a * self.a;
        let rr = 0.5 * (q + (q * q + 4.0 * self.a * self.a * z * z).sqrt());
        let r = rr.sqrt();
        let h = 2.0 * self.m * r * rr / (rr * rr + self.a * self.a * z * z);
        // l_i = (r y - a s x y... )/(r^2+a^2) + a z s/(r (r^2+a^2)): l = [r y + a (y x s) + a^2 z s / r]/(r^2+a^2)
        let c = [y[1] * self.s[2] - y[2] * self.s[1], y[2] * self.s[0] - y[0] * self.s[2], y[0] * self.s[1] - y[1] * self.s[0]];
        let l0: Vec<f64> = (0..3).map(|i| (r * y[i] + self.a * c[i] + self.a * self.a * z * self.s[i] / r) / (rr + self.a * self.a)).collect();
        // rest frame covector (1, l0); to the lab: l_mu = L_nu Lambda^nu_mu
        let lb = l0[0] * self.b[0] + l0[1] * self.b[1] + l0[2] * self.b[2];
        let lt = gm * (1.0 - self.v * lb);
        let lp = gm * (lb - self.v);
        let l = [lt, l0[0] + (lp - lb) * self.b[0], l0[1] + (lp - lb) * self.b[1], l0[2] + (lp - lb) * self.b[2]];
        let mut g = [[0.0; 4]; 4];
        for i in 0..4 { for j in 0..4 { g[i][j] = h * l[i] * l[j]; } }
        g[0][0] -= 1.0;
        for i in 1..4 { g[i][i] += 1.0; }
        g
    }
}
fn unit(v: [f64; 3]) -> [f64; 3] { let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt(); [v[0] / n, v[1] / n, v[2] / n] }
fn mat(g: &[f64; 6]) -> [[f64; 3]; 3] { [[g[0], g[1], g[2]], [g[1], g[3], g[4]], [g[2], g[4], g[5]]] }
/// exact Psi4 = C(n, mbar, n, mbar), n = (u - r)/sqrt2, mbar = (th - i ph)/sqrt2, with th, ph from Gram-Schmidt in gamma
/// done here (theta first), r the outward unit normal orthogonal to them.
fn exact_psi4(g: &dyn Fn([f64; 4]) -> M4, x3: [f64; 3], d: f64, adm: &Adm) -> ([f64; 2], [f64; 6], [f64; 6], ([f64; 3], [f64; 3])) {
    let r = riemann(g, [0.0, x3[0], x3[1], x3[2]], d);
    let (ga, _, al, be) = adm;
    let gm = mat(ga);
    let dot = |a: &[f64; 3], b: &[f64; 3]| { let mut s = 0.0; for i in 0..3 { for j in 0..3 { s += gm[i][j] * a[i] * b[j]; } } s };
    let rho = (x3[0] * x3[0] + x3[1] * x3[1]).sqrt();
    let rad = (rho * rho + x3[2] * x3[2]).sqrt();
    let th0 = [x3[0] * x3[2] / rho / rad, x3[1] * x3[2] / rho / rad, -rho / rad];
    let ph0 = [-x3[1] / rho, x3[0] / rho, 0.0];
    let (thc, phc) = angular_vectors(ga, x3);
    // which of the two the code normalises first: take the code's vectors, check orthonormality and span below
    let n1 = dot(&thc, &thc) - 1.0; let n2 = dot(&phc, &phc) - 1.0; let n3 = dot(&thc, &phc);
    let tang = [thc[0] * x3[0] + thc[1] * x3[1] + thc[2] * x3[2], phc[0] * x3[0] + phc[1] * x3[1] + phc[2] * x3[2]];
    assert!(n1.abs() < 1e-12 && n2.abs() < 1e-12 && n3.abs() < 1e-12 && tang[0].abs() < 1e-10 && tang[1].abs() < 1e-10, "tetrad {n1} {n2} {n3} {tang:?}");
    let _ = (th0, ph0);
    // outward normal: gamma^{ij} x_j normalised
    let det = gm[0][0] * (gm[1][1] * gm[2][2] - gm[1][2] * gm[1][2]) - gm[0][1] * (gm[0][1] * gm[2][2] - gm[1][2] * gm[0][2]) + gm[0][2] * (gm[0][1] * gm[1][2] - gm[1][1] * gm[0][2]);
    let up = [
        [gm[1][1] * gm[2][2] - gm[1][2] * gm[1][2], gm[0][2] * gm[1][2] - gm[0][1] * gm[2][2], gm[0][1] * gm[1][2] - gm[0][2] * gm[1][1]],
        [gm[0][2] * gm[1][2] - gm[0][1] * gm[2][2], gm[0][0] * gm[2][2] - gm[0][2] * gm[0][2], gm[0][1] * gm[0][2] - gm[0][0] * gm[1][2]],
        [gm[0][1] * gm[1][2] - gm[0][2] * gm[1][1], gm[0][1] * gm[0][2] - gm[0][0] * gm[1][2], gm[0][0] * gm[1][1] - gm[0][1] * gm[0][1]],
    ];
    let mut nr = [0.0; 3];
    for i in 0..3 { for j in 0..3 { nr[i] += up[i][j] / det * x3[j]; } }
    let nn = dot(&nr, &nr).sqrt();
    for v in nr.iter_mut() { *v /= nn; }
    let u = [1.0 / al, -be[0] / al, -be[1] / al, -be[2] / al];
    let s = 0.5f64.sqrt();
    let n4 = [s * u[0], s * (u[1] - nr[0]), s * (u[2] - nr[1]), s * (u[3] - nr[2])];
    let mre = [0.0, s * thc[0], s * thc[1], s * thc[2]];
    let mim = [0.0, -s * phc[0], -s * phc[1], -s * phc[2]];
    let con = |a: &[f64; 4], b: &[f64; 4], c: &[f64; 4], dd: &[f64; 4]| { let mut t = 0.0; for i in 0..4 { for j in 0..4 { for k in 0..4 { for l in 0..4 { t += r[64 * i + 16 * j + 4 * k + l] * a[i] * b[j] * c[k] * dd[l]; } } } } t };
    let re = con(&n4, &mre, &n4, &mre) - con(&n4, &mim, &n4, &mim);
    let im = con(&n4, &mre, &n4, &mim) + con(&n4, &mim, &n4, &mre);
    // E_ij = R_{u i u j}; B from B_ij = -1/2 eps_i^{kl} R_{kl j u}  (the sign is compared, not assumed)
    let e4 = |i: usize| { let mut v = [0.0; 4]; v[i + 1] = 1.0; v };
    let mut e = [0.0; 6]; let mut b = [0.0; 6];
    let sq = det.sqrt();
    let eps = |i: usize, j: usize, k: usize| -> f64 { ((j as f64 - i as f64) * (k as f64 - i as f64) * (k as f64 - j as f64)) / 2.0 };
    for (q, &(i, j)) in IJ.iter().enumerate() {
        e[q] = con(&u, &e4(i), &u, &e4(j));
        let mut t = 0.0;
        for k in 0..3 { for l in 0..3 { if k == l { continue; }
            // eps_i^{kl} = gamma_im eps^{mkl}, eps^{mkl} = [mkl]/sqrt(det)
            let mut w = 0.0; for m in 0..3 { if m != k && m != l { w += gm[i][m] * eps(m, k, l) / sq; } }
            if w != 0.0 { t += 0.5 * w * con(&e4(k), &e4(l), &e4(j), &u); }
        } }
        b[q] = t;
    }
    ([re, im], e, b, (thc, phc))
}
// ---------------------------------------------------------------- probe ANA-2
use numerical_relativity::analysis::fields_output::*;
use numerical_relativity::analysis::waveforms::*;
use numerical_relativity::run::output::{RunOutput, Series};
use std::f64::consts::PI;
#[allow(dead_code)]
mod copied;
type C = (f64, f64);
fn mul(a: C, b: C) -> C { (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0) }
fn addm(a: &mut C, b: C, w: f64) { a.0 += b.0 * w; a.1 += b.1 * w; }
fn re(a: C, b: C) -> f64 { a.0 * b.0 - a.1 * b.1 }
fn lev(i: usize, j: usize, k: usize) -> f64 { ((j as f64 - i as f64) * (k as f64 - i as f64) * (k as f64 - j as f64)) / 2.0 }
/// Outgoing linear vacuum wave: mass quadrupole q, mass octupole o, current quadrupole s, each times f(u) = exp(-u^2/2sig^2 - i w u).
struct Src { q: [[C; 3]; 3], o: [[[C; 3]; 3]; 3], s: [[C; 3]; 3], w: f64, sig: f64 }
impl Src {
    fn new(w: f64, sig: f64) -> Self {
        let mut seed = 7u64;
        let mut rnd = || { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((seed >> 33) as f64 / (1u64 << 31) as f64) * 2.0 - 1.0 };
        let mut two = |amp: f64| { let mut t = [[(0.0, 0.0); 3]; 3]; for i in 0..3 { for j in i..3 { let c = (amp * rnd(), amp * rnd()); t[i][j] = c; t[j][i] = c; } }
            let tr = (t[0][0].0 + t[1][1].0 + t[2][2].0, t[0][0].1 + t[1][1].1 + t[2][2].1); for i in 0..3 { t[i][i].0 -= tr.0 / 3.0; t[i][i].1 -= tr.1 / 3.0; } t };
        let (q, s) = (two(1.0), two(1.0));
        let mut seed3 = 99u64;
        let mut r3 = || { seed3 = seed3.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((seed3 >> 33) as f64 / (1u64 << 31) as f64) * 2.0 - 1.0 };
        let mut o = [[[(0.0, 0.0); 3]; 3]; 3];
        for i in 0..3 { for j in i..3 { for k in j..3 { let c = (4.0 * r3(), 4.0 * r3()); for p in [[i, j, k], [i, k, j], [j, i, k], [j, k, i], [k, i, j], [k, j, i]] { o[p[0]][p[1]][p[2]] = c; } } } }
        let tr: Vec<C> = (0..3).map(|k| { let mut t = (0.0, 0.0); for a in 0..3 { addm(&mut t, o[a][a][k], 1.0); } t }).collect();
        for i in 0..3 { for j in 0..3 { for k in 0..3 { let d = |a: usize, b: usize| if a == b { 0.2 } else { 0.0 };
            addm(&mut o[i][j][k], tr[k], -d(i, j)); addm(&mut o[i][j][k], tr[j], -d(i, k)); addm(&mut o[i][j][k], tr[i], -d(j, k)); } } }
        Self { q, o, s, w, sig }
    }
    /// f and its derivatives up to the 8th
    fn f(&self, u: f64) -> [C; 9] {
        let e = (-u * u / (2.0 * self.sig * self.sig)).exp();
        let p = (-u / (self.sig * self.sig), -self.w);
        let mut d = [(0.0, 0.0); 9];
        d[0] = (e * (self.w * u).cos(), -e * (self.w * u).sin());
        d[1] = mul(p, d[0]);
        for n in 1..8 { let mut v = mul(p, d[n]); addm(&mut v, d[n - 1], -(n as f64) / (self.sig * self.sig)); d[n + 1] = v; }
        d
    }
    /// h_{mu nu} (lower indices, harmonic gauge) at (t, x)
    fn h(&self, x: [f64; 4]) -> M4 {
        let r = (x[1] * x[1] + x[2] * x[2] + x[3] * x[3]).sqrt();
        let n = [x[1] / r, x[2] / r, x[3] / r];
        let f = self.f(x[0] - r);
        let i1 = 1.0 / r; let (i2, i3, i4) = (i1 * i1, i1 * i1 * i1, i1 * i1 * i1 * i1);
        let comb = |c: &[(usize, f64)]| { let mut v = (0.0, 0.0); for &(k, w) in c { addm(&mut v, f[k], w); } v };
        let mut qn = [(0.0, 0.0); 3]; let mut sn = [(0.0, 0.0); 3]; let mut on = [[(0.0, 0.0); 3]; 3];
        for i in 0..3 { for a in 0..3 { addm(&mut qn[i], self.q[i][a], n[a]); addm(&mut sn[i], self.s[i][a], n[a]); for b in 0..3 { addm(&mut on[i][a], self.o[i][a][b], n[b]); } } }
        let mut onn = [(0.0, 0.0); 3]; for i in 0..3 { for a in 0..3 { addm(&mut onn[i], on[i][a], n[a]); } }
        let (mut qnn, mut onnn) = ((0.0, 0.0), (0.0, 0.0)); for i in 0..3 { addm(&mut qnn, qn[i], n[i]); addm(&mut onnn, onn[i], n[i]); }
        let h00 = 2.0 * re(qnn, comb(&[(2, i1), (1, 3.0 * i2), (0, 3.0 * i3)])) + 2.0 / 3.0 * re(onnn, comb(&[(3, i1), (2, 6.0 * i2), (1, 15.0 * i3), (0, 15.0 * i4)]));
        let (c0, c1, c2) = (comb(&[(2, i1), (1, i2)]), comb(&[(3, i1), (2, 3.0 * i2), (1, 3.0 * i3)]), comb(&[(2, i1), (1, 3.0 * i2), (0, 3.0 * i3)]));
        let mut h0 = [0.0; 3];
        for j in 0..3 { h0[j] = 2.0 * re(qn[j], c0) + 2.0 / 3.0 * re(onn[j], c1); for p in 0..3 { for q in 0..3 { let e = lev(j, p, q); if e != 0.0 { h0[j] += 4.0 / 3.0 * e * n[q] * re(sn[p], c2); } } } }
        let mut m = [[0.0; 4]; 4];
        let (d0, d1, d2) = (comb(&[(2, i1)]), comb(&[(3, i1), (2, i2)]), comb(&[(2, i1), (1, i2)]));
        for j in 0..3 { for k in j..3 {
            let mut v = 2.0 * re(self.q[j][k], d0) + 2.0 / 3.0 * re(on[j][k], d1);
            for p in 0..3 { for q in 0..3 { let (e1, e2) = (lev(p, q, j), lev(p, q, k)); if e1 != 0.0 { v += 4.0 / 3.0 * e1 * n[q] * re(self.s[k][p], d2); } if e2 != 0.0 { v += 4.0 / 3.0 * e2 * n[q] * re(self.s[j][p], d2); } } }
            if j == k { v += 0.5 * h00; }
            m[j + 1][k + 1] = v; m[k + 1][j + 1] = v;
        } }
        m[0][0] = 0.5 * h00;
        for j in 0..3 { m[0][j + 1] = -h0[j]; m[j + 1][0] = -h0[j]; }
        m
    }
    /// r (h+ - i hx) at infinity, differentiated `k` times in u
    fn h_inf(&self, u: f64, n: [f64; 3], th: [f64; 3], ph: [f64; 3], k: usize) -> [f64; 2] {
        let f = self.f(u);
        let mut t = [[0.0; 3]; 3];
        for i in 0..3 { for j in 0..3 {
            t[i][j] = 2.0 * re(self.q[i][j], f[2 + k]);
            for a in 0..3 { t[i][j] += 2.0 / 3.0 * n[a] * re(self.o[i][j][a], f[3 + k]); }
            for p in 0..3 { for q in 0..3 { t[i][j] += 4.0 / 3.0 * n[q] * (lev(p, q, i) * re(self.s[j][p], f[2 + k]) + lev(p, q, j) * re(self.s[i][p], f[2 + k])); } }
        } }
        let c = |a: &[f64; 3], b: &[f64; 3]| { let mut s = 0.0; for i in 0..3 { for j in 0..3 { s += t[i][j] * a[i] * b[j]; } } s };
        [0.5 * (c(&th, &th) - c(&ph, &ph)), -c(&th, &ph)]
    }
    /// Psi4 = R(n, mbar, n, mbar) of the linear Riemann tensor, flat tetrad n = (d_t - r)/sqrt2, mbar = (th - i ph)/sqrt2
    fn psi4(&self, t: f64, x: [f64; 3]) -> [f64; 2] {
        let (nr, th, ph) = frame(x);
        let s = 0.5f64.sqrt();
        let nn = [s, -s * nr[0], -s * nr[1], -s * nr[2]];
        let (e1, e2) = ([0.0, th[0], th[1], th[2]], [0.0, ph[0], ph[1], ph[2]]);
        let x4 = [t, x[0], x[1], x[2]];
        let d = 0.05;
        let sec = |v: [f64; 4]| -> M4 { let mut r = [[0.0; 4]; 4]; let g0 = self.h(x4); for i in 0..4 { for j in 0..4 { r[i][j] = C2[0] * g0[i][j] / d / d; } }
            for k in 1..5 { let st = d * k as f64; let (gp, gm) = (self.h(std::array::from_fn(|a| x4[a] + st * v[a])), self.h(std::array::from_fn(|a| x4[a] - st * v[a]))); for i in 0..4 { for j in 0..4 { r[i][j] += C2[k] * (gp[i][j] + gm[i][j]) / d / d; } } } r };
        let sum = |a: [f64; 4], b: [f64; 4]| -> [f64; 4] { std::array::from_fn(|i| a[i] + b[i]) };
        let (dn, d1, d2) = (sec(nn), sec(e1), sec(e2));
        let (n1, n2, t12) = (sec(sum(nn, e1)), sec(sum(nn, e2)), sec(sum(e1, e2)));
        let con = |m: &M4, a: &[f64; 4], b: &[f64; 4]| { let mut s = 0.0; for i in 0..4 { for j in 0..4 { s += m[i][j] * a[i] * b[j]; } } s };
        let mix = |ab: &M4, a: &M4, b: &M4, p: &[f64; 4], q: &[f64; 4]| 0.5 * (con(ab, p, q) - con(a, p, q) - con(b, p, q));
        // d_mbar d_n h(n, mbar)
        let re1 = 0.5 * (mix(&n1, &dn, &d1, &nn, &e1) - mix(&n2, &dn, &d2, &nn, &e2));
        let im1 = -0.5 * (mix(&n1, &dn, &d1, &nn, &e2) + mix(&n2, &dn, &d2, &nn, &e1));
        let (re2, im2) = (0.5 * (con(&dn, &e1, &e1) - con(&dn, &e2, &e2)), -con(&dn, &e1, &e2));
        let (re3, im3) = (0.5 * (con(&d1, &nn, &nn) - con(&d2, &nn, &nn)), -mix(&t12, &d1, &d2, &nn, &nn));
        [0.5 * (2.0 * re1 - re2 - re3), 0.5 * (2.0 * im1 - im2 - im3)]
    }
    /// Radiated (E, J, P) from the moments (the published multipole formulae)
    fn moments(&self) -> (f64, [f64; 3], [f64; 3]) {
        let (mut e, mut j, mut p) = (0.0, [0.0; 3], [0.0; 3]);
        let du = 0.02; let top = 7.0 * self.sig; let nt = (2.0 * top / du) as usize;
        for it in 0..=nt {
            let f = self.f(-top + it as f64 * du);
            let q = |i: usize, a: usize, k: usize| re(self.q[i][a], f[k]); let s = |i: usize, a: usize, k: usize| re(self.s[i][a], f[k]); let o = |i: usize, a: usize, b: usize, k: usize| re(self.o[i][a][b], f[k]);
            for i in 0..3 { for a in 0..3 { e += du * (q(i, a, 3).powi(2) / 5.0 + 16.0 / 45.0 * s(i, a, 3).powi(2)); for b in 0..3 { e += du * o(i, a, b, 4).powi(2) / 189.0; p[i] += du * 2.0 / 63.0 * o(i, a, b, 4) * q(a, b, 3); } } }
            for i in 0..3 { for a in 0..3 { for b in 0..3 { let l = lev(i, a, b); if l == 0.0 { continue; } for c in 0..3 {
                j[i] += du * l * (2.0 / 5.0 * q(a, c, 2) * q(b, c, 3) + 32.0 / 45.0 * s(a, c, 2) * s(b, c, 3));
                p[i] += du * l * 16.0 / 45.0 * q(a, c, 3) * s(b, c, 3);
                for d in 0..3 { j[i] += du * l / 63.0 * o(a, c, d, 3) * o(b, c, d, 4); }
            } } } }
        }
        (e, j, p)
    }
}
fn frame(x: [f64; 3]) -> ([f64; 3], [f64; 3], [f64; 3]) {
    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt(); let rho = (x[0] * x[0] + x[1] * x[1]).sqrt();
    ([x[0] / r, x[1] / r, x[2] / r], [x[0] * x[2] / rho / r, x[1] * x[2] / rho / r, -rho / r], [-x[1] / rho, x[0] / rho, 0.0])
}
fn arg(i: usize, d: f64) -> f64 { std::env::args().nth(i).and_then(|v| v.parse().ok()).unwrap_or(d) }
fn wave_series(src: &Src, radii: &[f64], nt: usize, l_max: i64, t0: f64, dt: f64, n: usize) -> Series {
    let mut columns = vec!["t".to_string()];
    for r in radii { for (l, m) in mode_list(l_max) { columns.push(format!("r{r}_l{l}m{m}_re")); columns.push(format!("r{r}_l{l}m{m}_im")); } }
    let sph: Vec<SphereQuadrature> = radii.iter().map(|&r| SphereQuadrature::new(r, nt)).collect();
    let rows: Vec<Vec<f64>> = (0..n).map(|k| { let t = t0 + k as f64 * dt; let mut row = vec![t];
        for s in &sph { let far = (t - s.radius).abs() > 7.5 * src.sig; let p: Vec<[f64; 2]> = s.nodes.iter().map(|q| if far { [0.0; 2] } else { src.psi4(t, q.x) }).collect(); for v in modes(s, &p, l_max) { row.extend(v); } } row }).collect();
    mk(&columns, &rows)
}
fn mk(columns: &[String], rows: &[Vec<f64>]) -> Series { let mut o = RunOutput::new(); o.declare("waves", &columns.iter().map(String::as_str).collect::<Vec<_>>()); for r in rows { o.push("waves", r); } o.series("waves").unwrap().clone() }
fn rel(a: f64, b: f64) -> String { format!("{a:+.6e} against {b:+.6e} ({:+.1e})", (a - b) / b.abs().max(1e-300)) }
fn ang(a: [f64; 3], b: [f64; 3]) -> f64 { let (a, b) = (unit(a), unit(b)); let c = [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; ((c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt()).atan2(a[0] * b[0] + a[1] * b[1] + a[2] * b[2]).to_degrees() }
fn main() {
    let mode = std::env::args().nth(1).unwrap_or_default();
    let src = Src::new(1.0, 8.0);
    match mode.as_str() {
        "ylm" => for (th, ph) in [(0.7, 0.4), (1.9, -2.1), (2.8, 5.0)] { for l in 2..=8i64 { for m in -l..=l { let y = spin_weighted_ylm(-2, l, m, th, ph); println!("{th} {ph} {l} {m} {:.17e} {:.17e}", y[0], y[1]); } } },
        "wave" => {
            // the input itself: harmonic gauge and vacuum
            let x = [3.0, 4.0, -5.0, 6.0]; let g = |y: [f64; 4]| src.h(y);
            let tr = |m: &M4| -m[0][0] + m[1][1] + m[2][2] + m[3][3];
            let ds: Vec<M4> = (0..4).map(|a| d1(&g, x, a, 0.05)).collect();
            let mut worst = 0.0f64; let mut size = 0.0f64;
            for b in 0..4 { let mut v = 0.0; for a in 0..4 { let s = if a == 0 { -1.0 } else { 1.0 }; let hb = |d: usize| ds[d][a][b] - if a == b { 0.5 * s * tr(&ds[d]) } else { 0.0 }; v += s * hb(a); size = size.max(hb(a).abs()); } worst = worst.max(v.abs()); }
            println!("input: harmonic gauge violated by {:.1e} of a term", worst / size);
            let (e, j, p) = src.moments();
            println!("from the moments: E {e:.8} J {:?} P {:?}", j, p);
            // one far sphere
            let r = 400.0; let (nt, lm) = (12, 4i64); let s = SphereQuadrature::new(r, nt);
            let (dt, n) = (0.25, 460usize); let t0 = r - 57.5;
            let mut flux = Psi4Flux::new(SphereQuadrature::new(r, nt)); let mut rows = Vec::new(); let mut worst = vec![0.0f64; 5]; let mut top = 0.0f64;
            let (mut hm, mut em) = (Vec::new(), Vec::new());
            for k in 0..n { let t = t0 + dt * k as f64; let p: Vec<[f64; 2]> = s.nodes.iter().map(|q| src.psi4(t, q.x)).collect(); flux.add(&p, dt);
                let m = modes(&s, &p, lm);
                let inf = |k: usize| -> Vec<[f64; 2]> { let v: Vec<[f64; 2]> = s.nodes.iter().map(|q| { let (n, th, ph) = frame(q.x); src.h_inf(t - r, n, th, ph, k) }).collect(); modes(&s, &v, lm) };
                let (h0, h2) = (inf(0), inf(2));
                for (i, &(l, _)) in mode_list(lm).iter().enumerate() { for c in 0..2 { worst[l as usize] = worst[l as usize].max((r * m[i][c] + h2[i][c]).abs()); top = top.max(h2[i][c].abs()); } }
                rows.push(m.iter().map(|v| [r * v[0], r * v[1]]).collect::<Vec<_>>()); hm.push(h0); em.push(h2); }
            println!("r = {r}: largest |r psi_lm + d2/du2 (h+ - i hx)_lm| over the largest mode: l=2 {:.1e}, l=3 {:.1e}, l=4 {:.1e}", worst[2] / top, worst[3] / top, worst[4] / top);
            println!("Psi4Flux:  E {}  J_z {}", rel(flux.energy, e), rel(flux.angular_momentum, j[2]));
            let (er, jr) = radiated(&rows, lm, dt, 0.25);
            println!("radiated:  E {}  J_z {}", rel(er, e), rel(jr, j[2]));
            // linear momentum: (1/16pi) int dt oint n_i |sum_lm int psi_lm Y|^2 from the code's modes
            let list = mode_list(lm); let ints: Vec<Vec<[f64; 2]>> = (0..list.len()).map(|k| ffi_integrals(&rows.iter().map(|r| r[k]).collect::<Vec<_>>(), dt, 0.25).0).collect();
            let mut pp = [0.0; 3]; for q in &s.nodes { let y: Vec<[f64; 2]> = list.iter().map(|&(l, m)| spin_weighted_ylm(-2, l, m, q.theta, q.phi)).collect(); for k in 0..n { let mut a = (0.0, 0.0); for i in 0..list.len() { addm(&mut a, mul((ints[i][k][0], ints[i][k][1]), (y[i][0], y[i][1])), 1.0); } for c in 0..3 { pp[c] += q.weight * q.x[c] / r * (a.0 * a.0 + a.1 * a.1) * dt / (16.0 * PI); } } }
            for c in 0..3 { println!("momentum from the modes, component {c}: {}", rel(pp[c], p[c])); }
            // strain
            let mut w = [0.0f64; 2]; let mut hs = 0.0f64;
            for k in 0..list.len() { let st = strain(&rows.iter().map(|r| r[k]).collect::<Vec<_>>(), dt, 0.25); for t in 0..n { for c in 0..2 { w[0] = w[0].max((st[t][c] - hm[t][k][c]).abs()); w[1] = w[1].max((st[t][c] + hm[t][k][c]).abs()); hs = hs.max(hm[t][k][c].abs()); } } }
            println!("strain(): largest |strain - h| / max h {:.1e};  |strain + h| / max h {:.1e}", w[0] / hs, w[1] / hs);
            // three radii through analyse, mass 0
            let radii = [15.0, 30.0, 60.0]; let sr = wave_series(&src, &radii, nt, lm, -45.0, 0.25, 652);
            for order in [1usize, 2] { let a = analyse(&sr, Psi4Vectors::Orthonormal, 0.0, order, None).unwrap(); let x = a.extrapolated.as_ref().unwrap();
                println!("analyse, order {order}: E at the radii {:?}, omega0 {:.4}, notes {:?}", a.e_rad.iter().map(|v| v / e - 1.0).collect::<Vec<_>>(), a.omega0, a.notes);
                println!("   extrapolated: E {}  J_z {}", rel(x.e_rad, e), rel(x.j_z, j[2]));
                println!("   formula order {order}: relative error of E at the radii {:?}, of J_z {:?}", a.one_sphere.e_rad[order - 1].iter().map(|v| v / e - 1.0).collect::<Vec<_>>(), a.one_sphere.j_z[order - 1].iter().map(|v| v / j[2] - 1.0).collect::<Vec<_>>()); }
            // per l: the formula's error of a mode against the exact mode at infinity
            for (kr, r) in radii.iter().enumerate() { let mut out = String::new(); for l in [2i64, 3] { for order in [0usize, 1, 2] { let (mut w, mut tp) = (0.0f64, 0.0f64);
                for (k, &(ll, _)) in list.iter().enumerate() { if ll != l { continue; } let c0 = 1 + 2 * (kr * list.len() + k); let ps: Vec<[f64; 2]> = sr.rows.iter().map(|q| [r * q[c0], r * q[c0 + 1]]).collect(); let v = if order == 0 { ps } else { at_infinity(&ps, l, *r, 0.0, 0.25, 0.25, order) };
                    for (it, q) in sr.rows.iter().enumerate().step_by(5) { let v0: Vec<[f64; 2]> = s.nodes.iter().map(|nq| { let (n, th, ph) = frame(nq.x); src.h_inf(q[0] - r, n, th, ph, 2) }).collect(); let ex = modes(&s, &v0, 3)[k]; for c in 0..2 { w = w.max((v[it][c] + ex[c]).abs()); tp = tp.max(ex[c].abs()); } } }
                out += &format!(" l={l} order {order}: {:.1e}", w / tp); } } println!("r = {r}: error of r psi_lm at infinity{out}"); }
        }
        "grid" => {
            // the whole chain from (gamma, K) on a grid, at one time
            let eps = 1e-5; let r = 7.5; let t0 = 7.0; let g = move |x: [f64; 4]| { let s = Src::new(1.0, 8.0); let _ = &s; x };
            let _ = g; let sref = &src; let met = move |x: [f64; 4]| { let mut m = sref.h([x[0] + t0, x[1], x[2], x[3]]); for i in 0..4 { for j in 0..4 { m[i][j] *= eps; } m[i][i] += if i == 0 { -1.0 } else { 1.0 }; } m };
            let s = SphereQuadrature::new(r, 12); let ex = modes(&s, &s.nodes.iter().map(|q| src.psi4(t0, q.x)).collect::<Vec<_>>(), 4);
            let mut last = [0.0; 3];
            for (n, h) in [(65usize, 0.3), (97, 0.2)] { let mut gr = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
                gr.fill_from_adm(|x| if x[0] * x[0] + x[1] * x[1] + x[2] * x[2] < 16.0 { (FLAT, [0.0; 6], 1.0, [0.0; 3]) } else { adm_of(&met, x, 0.05) });
                let p = sample_psi4(&gr.weyl_fields(), gr.metric_fields(), n, h, &s); let m = modes(&s, &p, 4);
                let top = ex.iter().flatten().fold(0.0f64, |a, v| a.max(v.abs())); let mut e = [0.0f64; 3];
                for (i, &(l, _)) in mode_list(4).iter().enumerate() { for c in 0..2 { e[l as usize - 2] = e[l as usize - 2].max((m[i][c] / eps - ex[i][c]).abs() / top); } }
                println!("grid n {n} h {h}: largest error of a mode of Psi4 on r = {r}, over the largest mode: l=2 {:.1e} l=3 {:.1e} l=4 {:.1e}; orders {:?}", e[0], e[1], e[2], if last[0] > 0.0 { (0..3).map(|i| ((last[i] / e[i]) as f64).ln() / 1.5f64.ln()).collect() } else { vec![] }); last = e; }
        }
        "hole" => {
            let (n, h) = (arg(2, 81.0) as usize, arg(3, 0.06));
            for (a, d) in [(0.9, [1.0, 2.0, 2.0])] {
                let k = Kerr { m: 1.0, a, s: unit(d), v: 0.0, b: [1.0, 0.0, 0.0] }; let g = move |x: [f64; 4]| k.g(x);
                let mut gr = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld); gr.fill_from_adm(|x| { let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2]; if r2 < 1.1 { (FLAT, [0.0; 6], 1.0, [0.0; 3]) } else { adm_of(&g, x, 0.01) } });
                let rp = 1.0 + (1.0 - a * a as f64).sqrt(); let s = HorizonSettings { l_max: 6, n_theta: 14, tol: 1e-7, ..Default::default() }; let t = Instant::now();
                let Some(z) = find_horizon(&gr, [0.0; 3], rp * 1.1, &s) else { println!("a {a} {d:?}: not found"); continue; };
                let sp = horizon_spin(&gr, &z, 14).unwrap(); let ak = horizon_akv(&gr, &z, 14, 6, 4).unwrap();
                let jn = sp.angular_momentum.iter().map(|v| v * v).sum::<f64>().sqrt();
                println!("a {a} axis {d:?}: M_irr {} | |J| {} angle to the axis {:.4} deg | M_H {:.6} chi {:.6} | J_akv {:.6} axis off {:.4} deg lambda {:?} | M_2 {:.5} M_4 {:.5} J_3 {:.5} J_2 {:.1e} M_3 {:.1e} ({:.0} s)", rel(z.irreducible_mass, (rp / 2.0).sqrt()), rel(jn, a), ang(sp.angular_momentum, d), sp.mass, sp.chi, ak.angular_momentum, ang(ak.axis, d), ak.lambda, ak.mass_multipoles[2], ak.mass_multipoles[4], ak.spin_multipoles[3], ak.spin_multipoles[2], ak.mass_multipoles[3], t.elapsed().as_secs_f64());
            }
        }
        "kick" => {
            let radii = [15.0, 30.0, 60.0]; let (nt, lm) = (12, 4i64); let sr = wave_series(&src, &radii, nt, lm, -45.0, 0.25, 652); let (e, j, p) = src.moments(); let list = mode_list(lm); let n = sr.rows.len();
            let s = SphereQuadrature::new(1.0, nt); let ys: Vec<Vec<[f64; 2]>> = s.nodes.iter().map(|q| list.iter().map(|&(l, m)| spin_weighted_ylm(-2, l, m, q.theta, q.phi)).collect()).collect();
            for (kr, r) in radii.iter().enumerate() { for order in [0usize, 1, 2] {
                let ints: Vec<Vec<[f64; 2]>> = (0..list.len()).map(|k| { let c0 = 1 + 2 * (kr * list.len() + k); let ps: Vec<[f64; 2]> = sr.rows.iter().map(|q| [r * q[c0], r * q[c0 + 1]]).collect(); let v = if order == 0 { ps } else { at_infinity(&ps, list[k].0, *r, 0.0, 0.25, 0.25, order) }; ffi_integrals(&v, 0.25, 0.25).0 }).collect();
                let mut pp = [0.0; 3]; for (q, y) in s.nodes.iter().zip(&ys) { for k in 0..n { let mut a = (0.0, 0.0); for i in 0..list.len() { addm(&mut a, mul((ints[i][k][0], ints[i][k][1]), (y[i][0], y[i][1])), 1.0); } for c in 0..3 { pp[c] += q.weight * q.x[c] * (a.0 * a.0 + a.1 * a.1) * 0.25 / (16.0 * PI); } } }
                println!("r = {r}, formula order {order} (0: as recorded): momentum relative errors {:?}", (0..3).map(|c| pp[c] / p[c] - 1.0).collect::<Vec<_>>()); } }
            // the same wave in other units: t, r, M by lam, Psi4 by 1/lam^2; E/lam and J/lam^2 must not change
            for lam in [1.0, 10.0, 50.0, 100.0, 200.0] { let mut cols = vec!["t".to_string()]; for r in radii { for (l, m) in &list { for c in ["re", "im"] { cols.push(format!("r{}_l{l}m{m}_{c}", r * lam)); } } }
                let rows: Vec<Vec<f64>> = sr.rows.iter().map(|q| q.iter().enumerate().map(|(i, v)| if i == 0 { v * lam } else { v / lam / lam }).collect()).collect(); let a = analyse(&mk(&cols, &rows), Psi4Vectors::Orthonormal, 0.0, 2, None).unwrap(); let x = a.extrapolated.as_ref().unwrap();
                println!("units times {lam}: E {} J_z {}, omega0 times the unit {:.4}, notes {:?}", rel(x.e_rad / lam, e), rel(x.j_z / lam / lam, j[2]), a.omega0 * lam, a.notes); }
        }
        "shape" => { for l in [6usize, 8] { let c = vec![0.1; (l + 1) * (l + 1)]; for _ in 0..3 { let t = Instant::now(); let mut s = 0.0; let k = 200000; for i in 0..k { s += copied::shape(&c, l, 0.3 + 1e-5 * i as f64 % 2.5, 0.1 + 1e-5 * i as f64); } println!("l_max {l}: one evaluation of the surface's radius {:.0} ns ({})", t.elapsed().as_secs_f64() / k as f64 * 1e9, s.is_finite()); } } }
        "cpu" => {
            // processor time (not wall time) of the horizon observer's parts, and of one step of the same box
            let cpu = || { let s = std::fs::read_to_string("/proc/self/stat").unwrap(); let v: Vec<f64> = s.rsplit(')').next().unwrap().split_whitespace().skip(11).take(2).map(|x| x.parse().unwrap()).collect(); (v[0] + v[1]) / 100.0 };
            let (n, h) = (65usize, 1.0 / 32.0); let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld); let o = 0.5 * h; g.fill_from_adm(brill_lindquist(vec![Puncture { mass: 1.0, position: [o; 3] }], InitialLapse::PreCollapsed));
            for l in [6usize, 8] { let s = HorizonSettings { l_max: l, n_theta: 2 * l + 2, tol: 1e-7, ..Default::default() }; let nodes = 2 * s.n_theta * s.n_theta;
                let t = cpu(); let mut z = None; for _ in 0..4 { z = find_horizon(&g, [o; 3], 0.65, &s); } let z = z.unwrap(); let a = (cpu() - t) / 4.0;
                let t = cpu(); let mut z2 = None; for _ in 0..4 { z2 = find_horizon(&g, [o; 3], 0.505, &s); } let b = (cpu() - t) / 4.0;
                let t = cpu(); for _ in 0..40 { horizon_spin(&g, &z, s.n_theta).unwrap(); } let c = (cpu() - t) / 40.0; let t = cpu(); for _ in 0..10 { horizon_akv(&g, &z, s.n_theta, l, 4).unwrap(); } let d = (cpu() - t) / 10.0;
                let co = vec![0.1; (l + 1) * (l + 1)]; let k = 3_000_000; let t = cpu(); let mut acc = 0.0; for i in 0..k { acc += copied::shape(&co, l, 0.3 + 1e-6 * i as f64 % 2.5, 0.1 + 1e-6 * i as f64); } let e = (cpu() - t) / k as f64;
                let mut map = std::collections::HashMap::new(); for q in 0..8000usize { map.insert(q * 17, [q as f64; 30]); } let m = 20_000_000usize; let mut sum = [0.0f64; 30]; let t = cpu(); let mut key = 0usize; for i in 0..m { key = (key + if i % 4 == 3 { 61 } else { 1 }) % 8000; let v = *map.get(&(key * 17)).unwrap(); for q in 0..30 { sum[q] += 0.01 * v[q]; } } let f = (cpu() - t) / m as f64;
                let per = a / (z.iterations * nodes) as f64;
                println!("l_max {l}: search from 1.3 r {:.0} ms ({} steps, {} points, {:.1} us each), from 1.01 r {:.0} ms ({} steps), spin {:.1} ms, approximate symmetry {:.0} ms | radius function {:.0} ns, 19 of them {:.0} % of a point; hash lookup with sum {:.1} ns, 64 of them {:.0} % ({})", a * 1e3, z.iterations, nodes, per * 1e6, b * 1e3, z2.unwrap().iterations, c * 1e3, d * 1e3, e * 1e9, 19.0 * e / per * 100.0, f * 1e9, 64.0 * f / per * 100.0, acc + sum[0] > 0.0); }
            let t = cpu(); g.step_rk4(0.25 * h, &Default::default(), 0.3); println!("one step of this 65^3 box: {:.0} ms", (cpu() - t) * 1e3);
            let t = cpu(); for _ in 0..3 { std::hint::black_box(g.weyl_fields()); } println!("Weyl field of the whole box: {:.0} ms", (cpu() - t) / 3.0 * 1e3);
        }
        "moving" => {
            let d = BowenYorkData::solve(vec![BowenYork { mass: 1.0, position: [0.025; 3], momentum: [0.3, 0.0, 0.0], spin: [0.0; 3] }], 65, 0.05, 1e-10).unwrap();
            let mut g = Z4cGrid::new(65, 0.05, Z4cBoundary::Sommerfeld); g.fill_from_adm(d.adm(InitialLapse::PreCollapsed)); let s = HorizonSettings { l_max: 6, n_theta: 14, tol: 1e-7, ..Default::default() };
            for c in [[0.025; 3], [0.025, 0.075, 0.025], [0.025, 0.125, 0.025]] { let z = find_horizon(&g, c, 0.7, &s).unwrap(); let sp = horizon_spin(&g, &z, 14).unwrap(); let ak = horizon_akv(&g, &z, 14, 6, 4).unwrap(); println!("hole without spin, momentum 0.3 along x, searched about {c:?}: centroid {:?}, J {:?}, chi {:.4}, J_akv {:.2e}, M_irr {:.6}", z.centroid(), sp.angular_momentum, sp.chi, ak.angular_momentum, z.irreducible_mass); }
        }
        "xdmf" => {
            let dir = std::path::PathBuf::from(std::env::args().nth(2).unwrap()); let _ = std::fs::create_dir_all(&dir);
            let rf = numerical_relativity::run::runfile::parse("format = 2\n[grid]\nspacing = 0.5\npoints = 33\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 1.0\nposition = [0.01, 0.01, 0.01]\n[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"fields\"\nevery = 1.0\nprecision = \"single\"\n").unwrap();
            let o = rf.observe[0].clone();
            let f = FieldsObserver::new(&o, "fields", "x", &dir, 7, false, [0.0; 3]).unwrap(); let mut out = RunOutput::new(); f.declare(&mut out);
            let mut gr = Z4cGrid::new(9, 0.1, Z4cBoundary::Sommerfeld); gr.fill_from_adm(|_| (FLAT, [0.0; 6], 1.0, [0.0; 3]));
            let mut total = 0u64; let mut sizes = Vec::new();
            for k in 0..60 { let v: Vec<BoxView> = (0..14).map(|b| BoxView { level: b / 2, index: b % 2, grid: &gr, origin: [b as f64 + 0.123456789, 0.1, 0.2], fluid: None, source: None, rad: None, magnetic: None }).collect(); f.observe(&mut out, k as f64 * 0.7, &v).unwrap(); let l = std::fs::metadata(f.xdmf_path()).unwrap().len(); total += l; sizes.push(l); }
            println!("14 boxes, {} fields: index after 1, 2, 30, 60 outputs: {} {} {} {} bytes; written in all for 60 outputs {total}", f.spec.fields.len(), sizes[0], sizes[1], sizes[29], sizes[59]);
            for k in 60..1000 { out.push("fields", &[k as f64 * 0.7, 14.0]); for b in 0..14 { let (x, y) = (b as f64 + 0.123456789, k as f64); out.push("fields_blocks", &[y, (b / 2 + 1) as f64, (b % 2 + 1) as f64, x, 0.1, 0.2, 0.1, 9.0, 9.0, 9.0]); } }
            let t = Instant::now(); let l = f.xdmf(&out).len(); println!("after 1000 outputs: {l} bytes, built in {:.2} s", t.elapsed().as_secs_f64());
            // exact sum without writing: size is linear in the outputs apart from the digits of the time, so sum the increments
            let mut o2 = RunOutput::new(); f.declare(&mut o2); let base = f.xdmf(&o2).len(); let mut inc = Vec::new(); for k in 0..1000usize { let mut o3 = RunOutput::new(); f.declare(&mut o3); o3.push("fields", &out.series("fields").unwrap().rows[k]); for r in &out.series("fields_blocks").unwrap().rows[14 * k..14 * k + 14] { let mut r = r.clone(); r[0] = 0.0; o3.push("fields_blocks", &r); } inc.push(f.xdmf(&o3).len() - base); }
            let (mut size, mut sum) = (base, 0usize); for i in &inc { size += i; sum += size; } println!("sum over 1000 outputs: {sum} bytes (last file by the sum {size})");
        }
        "t37" => for n in [129usize] {
            let h = 16.0 / (n as f64 - 1.0) * 4.0; let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| { let k = Kerr { m: 1.0, a: 0.5, s: unit([1.0, 2.0, 2.0]), v: 0.0, b: [1.0, 0.0, 0.0] }; if x[0] * x[0] + x[1] * x[1] + x[2] * x[2] < 9.0 { (FLAT, [0.0; 6], 1.0, [0.0; 3]) } else { adm_of(&move |y: [f64; 4]| k.g(y), x, 0.05) } });
            let s = SphereQuadrature::new(20.0, 12); let mut ratio = Vec::new();
            for rep in 0..3 { let t = Instant::now(); let full = sample_psi4(&g.weyl_fields(), g.metric_fields(), n, h, &s); let a = t.elapsed().as_secs_f64();
                let t = Instant::now(); let mut need: Vec<usize> = Vec::new(); for q in &s.nodes { let b: [usize; 3] = std::array::from_fn(|c| axis_stencil(q.x[c], n, h).unwrap().0); for i in 0..4 { for j in 0..4 { for k in 0..4 { need.push(((b[0] + i) * n + b[1] + j) * n + b[2] + k); } } } } need.sort_unstable(); need.dedup();
                let mut w = vec![0.0; 12 * n * n * n]; for &p in &need { let (e, b) = g.weyl_at(p / n / n, p / n % n, p % n); w[12 * p..12 * p + 6].copy_from_slice(&e); w[12 * p + 6..12 * p + 12].copy_from_slice(&b); } let few = sample_psi4(&w, g.metric_fields(), n, h, &s); let b = t.elapsed().as_secs_f64();
                let same = full.iter().zip(&few).all(|(x, y)| x[0].to_bits() == y[0].to_bits() && x[1].to_bits() == y[1].to_bits());
                let mut c = f64::NAN; if rep == 9 { let mut g2 = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld); g2.raw_mut().copy_from_slice(g.raw()); let t = Instant::now(); g2.step_rk4(0.25 * h, &Default::default(), 0.3); c = t.elapsed().as_secs_f64(); }
                println!("n {n}: whole box {a:.3} s, {} points {b:.4} s, ratio {:.0}, same bits {same}; one step of this box {c:.2} s", need.len(), a / b); ratio.push(a / b); } },
        "t40" => {
            let (n, h) = (65usize, 1.0 / 32.0); let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld); let o = 0.5 * h; let d = BowenYorkData::solve(vec![BowenYork { mass: 1.0, position: [o; 3], momentum: [0.1, 0.0, 0.0], spin: [0.0, 0.1, 0.2] }], n, h, 1e-9).unwrap(); g.fill_from_adm(d.adm(InitialLapse::PreCollapsed));
            for l in [6usize, 8] { let s = HorizonSettings { l_max: l, n_theta: 2 * l + 2, tol: 1e-7, ..Default::default() }; let z0 = find_horizon(&g, [o; 3], 0.6, &s).unwrap(); let mut c = z0.coefficients.clone(); for v in c.iter_mut() { *v *= 1.01; }
                for _ in 0..3 { let t = Instant::now(); let a = find_horizon(&g, [o; 3], 1.3 * z0.mean_radius, &s).unwrap(); let ta = t.elapsed().as_secs_f64(); let t = Instant::now(); let b = find_horizon_from(&g, [o; 3], c.clone(), &s).unwrap(); let tb = t.elapsed().as_secs_f64(); let t = Instant::now(); horizon_spin(&g, &a, s.n_theta).unwrap(); let tc = t.elapsed().as_secs_f64(); let t = Instant::now(); horizon_akv(&g, &a, s.n_theta, l, 4).unwrap(); let td = t.elapsed().as_secs_f64();
                    println!("l_max {l}: flow from 1.3 r {ta:.3} s ({} steps), Newton from the last surface (1 % off) {tb:.3} s ({} steps), relative difference of M_irr {:.1e}; spin {tc:.3} s, AKV {td:.3} s", a.iterations, b.iterations, (a.irreducible_mass / b.irreducible_mass - 1.0).abs()); }
                // 64 lookups of 240-byte records per node and step: standard hash map against a dense array
                let mut map = std::collections::HashMap::new(); let mut dense = vec![[0.0f64; 30]; 20 * 20 * 20]; let mut keys = Vec::new(); for i in 0..20usize { for j in 0..20 { for k in 0..20 { let key = (i * n + j) * n + k; map.insert(key, [key as f64; 30]); dense[(i * 20 + j) * 20 + k] = [key as f64; 30]; keys.push((key, (i * 20 + j) * 20 + k)); } } }
                let reps = 40; let mut acc = [0.0f64; 30]; let t = Instant::now(); for _ in 0..reps { for (k, _) in &keys { let v = *map.get(k).unwrap(); for q in 0..30 { acc[q] += v[q]; } } } let th = t.elapsed().as_secs_f64() / (reps * keys.len()) as f64; let t = Instant::now(); for _ in 0..reps { for (_, k) in &keys { let v = &dense[*k]; for q in 0..30 { acc[q] += v[q]; } } } let tdn = t.elapsed().as_secs_f64() / (reps * keys.len()) as f64;
                let nodes = 2 * s.n_theta * s.n_theta; println!("  a lookup with its sum: hash map {:.1} ns, dense {:.1} ns ({}); one evaluation of the surface has {} lookups", th * 1e9, tdn * 1e9, acc[0] > 0.0, nodes * 64); }
        }
        "pipe" => {
            let dir = std::env::args().nth(2).unwrap(); let radii = [15.0, 30.0, 60.0]; let mut out = RunOutput::new(); let s = wave_series(&src, &radii, 12, 4, -45.0, 0.25, 652);
            out.declare("waves", &s.columns.iter().map(String::as_str).collect::<Vec<_>>()); for r in &s.rows { out.push("waves", r); } out.set_attr("psi4_vectors", "orthonormal"); out.write(std::path::Path::new(&format!("{dir}/wave.h5"))).unwrap();
            for (tag, mass, order, w0) in [("a", 1.0, 2usize, None), ("b", 0.5, 1, Some(0.2))] { let a = analyse(&s, Psi4Vectors::Orthonormal, mass, order, w0).unwrap(); let x = a.extrapolated.as_ref().unwrap(); let mut t = format!("omega0 {:e}\n", a.omega0); for (i, v) in a.e_rad.iter().enumerate() { t += &format!("e_rad {v:e}\nj_z {:e}\ne_f {:e}\nj_f {:e}\n", a.j_z[i], a.one_sphere.e_rad[1][i], a.one_sphere.j_z[1][i]); } t += &format!("e_inf {:e}\nj_inf {:e}\n", x.e_rad, x.j_z);
                for (k, (l, m)) in a.modes.iter().enumerate() { for i in 0..x.u.len() { t += &format!("{l} {m} {i} {:e} {:e} {:e} {:e} {:e}\n", x.u[i], x.psi4[k][i][0], x.psi4[k][i][1], x.strain[k][i][0], x.strain[k][i][1]); } } std::fs::write(format!("{dir}/rust_{tag}.txt"), t).unwrap(); }
            let two = mk(&s.columns[..1 + 2 * 2 * 21], &s.rows.iter().map(|r| r[..1 + 2 * 2 * 21].to_vec()).collect::<Vec<_>>()); let a = analyse(&two, Psi4Vectors::Orthonormal, 1.0, 2, None).unwrap(); println!("two radii, order 2: extrapolated is none: {}, notes {:?}", a.extrapolated.is_none(), a.notes);
        }
        _ => println!("modes: ylm wave grid hole moving xdmf t37 t40 pipe"),
    }
    let _ = (inv4(&[[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0]]), mat(&FLAT), exact_psi4 as usize);
}
