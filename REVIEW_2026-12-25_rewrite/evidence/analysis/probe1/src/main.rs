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
    assert!(n1.abs() < 1e-12 && n2.abs() < 1e-12 && n3.abs() < 1e-12, "tetrad {n1} {n2} {n3} {tang:?}");
    let _ = (th0, ph0);
    // outward normal: gamma^{ij} x_j normalised
    let det = gm[0][0] * (gm[1][1] * gm[2][2] - gm[1][2] * gm[1][2]) - gm[0][1] * (gm[0][1] * gm[2][2] - gm[1][2] * gm[0][2]) + gm[0][2] * (gm[0][1] * gm[1][2] - gm[1][1] * gm[0][2]);
    let up = [
        [gm[1][1] * gm[2][2] - gm[1][2] * gm[1][2], gm[0][2] * gm[1][2] - gm[0][1] * gm[2][2], gm[0][1] * gm[1][2] - gm[0][2] * gm[1][1]],
        [gm[0][2] * gm[1][2] - gm[0][1] * gm[2][2], gm[0][0] * gm[2][2] - gm[0][2] * gm[0][2], gm[0][1] * gm[0][2] - gm[0][0] * gm[1][2]],
        [gm[0][1] * gm[1][2] - gm[0][2] * gm[1][1], gm[0][1] * gm[0][2] - gm[0][0] * gm[1][2], gm[0][0] * gm[1][1] - gm[0][1] * gm[0][1]],
    ];
    // the documented definition, computed here: phi = (-y, x, 0) normalised, r = (x, y, z) made orthogonal to phi, theta = phi x r
    let _ = up;
    let norm = |v: [f64; 3]| { let n = dot(&v, &v).sqrt(); [v[0] / n, v[1] / n, v[2] / n] };
    let low = |v: &[f64; 3]| { let mut w = [0.0; 3]; for i in 0..3 { for j in 0..3 { w[i] += gm[i][j] * v[j]; } } w };
    let ph1 = norm([-x3[1], x3[0], 0.0]);
    let c = dot(&x3, &ph1);
    let nr = norm([x3[0] - c * ph1[0], x3[1] - c * ph1[1], x3[2] - c * ph1[2]]);
    let (pl, rl) = (low(&ph1), low(&nr));
    let q = det.sqrt();
    let th1 = [(pl[1] * rl[2] - pl[2] * rl[1]) / q, (pl[2] * rl[0] - pl[0] * rl[2]) / q, (pl[0] * rl[1] - pl[1] * rl[0]) / q];
    let off = (0..3).map(|i| (th1[i] - thc[i]).abs().max((ph1[i] - phc[i]).abs())).fold(0.0, f64::max);
    assert!(off < 1e-12, "the code's vectors are not the documented ones: {off:e}");
    let (thc, phc) = (th1, ph1);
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
/// Patch of the exact data about x0 (13^3 points): the code's E, B, Psi4 at its centre.
fn patch(g: &(dyn Fn([f64; 4]) -> M4 + Sync), x0: [f64; 3], h: f64, d: f64) -> ([f64; 2], [f64; 6], [f64; 6]) {
    let mut gr = Z4cGrid::new(13, h, Z4cBoundary::Sommerfeld);
    gr.fill_from_adm(|x| adm_of(g, [x[0] + x0[0], x[1] + x0[1], x[2] + x0[2]], d));
    let (e, b) = gr.weyl_at(6, 6, 6);
    let ga = gr.physical_metric_at(6, 6, 6);
    (psi4_from_eb(&e, &b, &ga, x0), e, b)
}
fn maxdiff(a: &[f64], b: &[f64]) -> f64 { a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max) }
fn maxabs(a: &[f64]) -> f64 { a.iter().map(|x| x.abs()).fold(0.0, f64::max) }
fn f(i: usize) -> f64 { std::env::args().nth(i).unwrap().parse().unwrap() }
fn main() {
    let mode = std::env::args().nth(1).unwrap_or_default();
    match mode.as_str() {
        "plane" => {
            // linear plane wave travelling along n = (2,3,6)/7, both polarisations, at x = n r; exact Psi4 = -(h+'' - i hx'')
            let n = [2.0 / 7.0, 3.0 / 7.0, 6.0 / 7.0];
            let (eps, w) = (1e-6, 1.0);
            let x0 = [n[0] * 7.0, n[1] * 7.0, n[2] * 7.0];
            let (th, ph) = angular_vectors(&FLAT, x0);
            let hp = move |u: f64| eps * (w * u).sin();
            let hx = move |u: f64| 0.6 * eps * (1.3 * w * u + 0.4).cos();
            let (hpp, hxx) = (move |u: f64| -eps * w * w * (w * u).sin(), move |u: f64| -0.6 * eps * 1.69 * w * w * (1.3 * w * u + 0.4).cos());
            let g = move |x: [f64; 4]| { let u = x[0] - (n[0] * x[1] + n[1] * x[2] + n[2] * x[3]); let mut m = [[0.0; 4]; 4]; m[0][0] = -1.0;
                for i in 0..3 { m[i + 1][i + 1] = 1.0; }
                for i in 0..3 { for j in 0..3 { m[i + 1][j + 1] += hp(u) * (th[i] * th[j] - ph[i] * ph[j]) + hx(u) * (th[i] * ph[j] + ph[i] * th[j]); } } m };
            println!("theta {th:?} phi {ph:?}");
            for t in [0.0, 1.1] {
                let gt = move |x: [f64; 4]| g([x[0] + t, x[1], x[2], x[3]]);
                let u = t - 7.0;
                for h in [0.2, 0.1, 0.05] {
                    let (p, _, _) = patch(&gt, x0, h, 0.05);
                    println!("t {t} h {h}: code Psi4/eps = ({:+.8}, {:+.8});  -(h+'' - i hx'')/eps = ({:+.8}, {:+.8})", p[0] / eps, p[1] / eps, -hpp(u) / eps, hxx(u) / eps);
                }
            }
        }
        "kerr" => {
            // generic: tilted spin, boost in another direction
            let k = Kerr { m: 1.0, a: 0.8, s: unit([1.0, 2.0, 2.0]), v: 0.4, b: unit([2.0, -1.0, 3.0]) };
            let g = move |x: [f64; 4]| k.g(x);
            for x0 in [[3.0, 1.0, 2.0], [-2.0, 4.0, 1.5]] {
                let a = adm_of(&g, x0, 0.02);
                let (p, e, b, _) = exact_psi4(&g, x0, 0.02, &a);
                let mut last = 0.0;
                for h in [0.2, 0.1, 0.05, 0.025] {
                    let (pc, ec, bc) = patch(&g, x0, h, 0.02);
                    let bm: Vec<f64> = b.iter().map(|v| -v).collect();
                    let (de, db, dbm) = (maxdiff(&ec, &e) / maxabs(&e), maxdiff(&bc, &b) / maxabs(&b), maxdiff(&bc, &bm) / maxabs(&b));
                    let dp = ((pc[0] - p[0]).powi(2) + (pc[1] - p[1]).powi(2)).sqrt() / (p[0].hypot(p[1]));
                    println!("x {x0:?} h {h}: rel. error E {de:.2e}, B {:.2e} (sign {}), Psi4 {dp:.2e} (order {:.2}); exact Psi4 ({:+.6e},{:+.6e}) code ({:+.6e},{:+.6e})", db.min(dbm), if db < dbm { "+1/2 eps R_kl j u" } else { "-1/2 eps R_kl j u" }, (last / dp as f64).log2(), p[0], p[1], pc[0], pc[1]);
                    last = dp;
                }
            }
        }
        "falloff" => {
            for (name, k) in [("Schwarzschild at rest", Kerr { m: 1.0, a: 0.0, s: [0.0, 0.0, 1.0], v: 0.0, b: [1.0, 0.0, 0.0] }), ("Kerr a=0.8 at rest", Kerr { m: 1.0, a: 0.8, s: [0.0, 0.0, 1.0], v: 0.0, b: [1.0, 0.0, 0.0] }), ("Schwarzschild v=0.2", Kerr { m: 1.0, a: 0.0, s: [0.0, 0.0, 1.0], v: 0.2, b: unit([1.0, 0.0, 0.0]) })] {
                let g = move |x: [f64; 4]| k.g(x);
                let mut last = f64::NAN;
                for r in [10.0, 20.0, 40.0, 80.0] {
                    let u = unit([1.0, 1.0, 1.3]);
                    let x0 = [u[0] * r, u[1] * r, u[2] * r];
                    let (pc, _, _) = patch(&g, x0, r / 100.0, r / 100.0);
                    let a = pc[0].hypot(pc[1]);
                    println!("{name} r {r}: |Psi4| code {a:.3e} (exponent {:.2}), exact {:.3e}", (last / a).log2(), { let ad = adm_of(&g, x0, r / 100.0); let p = exact_psi4(&g, x0, r / 100.0, &ad).0; p[0].hypot(p[1]) });
                    last = a;
                }
            }
        }
        "bl" => {
            let (d, n, h, l) = (f(2), f(3) as usize, f(4), f(5) as usize);
            let off = 0.5 * h;
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            let p = [[off, off, d + off], [off, off, -d + off]];
            g.fill_from_adm(brill_lindquist(p.iter().map(|&position| Puncture { mass: 0.5, position }).collect(), InitialLapse::PreCollapsed));
            let s = HorizonSettings { l_max: l, n_theta: 2 * l + 4, tol: 1e-7, ..Default::default() };
            let t = Instant::now();
            let show = |name: &str, hz: &Option<Horizon>, t: f64| match hz {
                None => println!("d {d} {name}: none  ({t:.1} s)"),
                Some(z) => { let sh = |th: f64| { let mut v = 0.0; for l in 0..=z.l_max { v += z.coefficients[l * l + l] * ylm(l, 0, th, 0.0)[0]; } v };
                    println!("d {d} {name}: M_irr {:.6} area {:.5} pole {:.4} equator {:.4} (l=0,m=0 basis) max|Theta| {:.2e} it {} ({t:.1} s)", z.irreducible_mass, z.area, sh(0.0), sh(std::f64::consts::FRAC_PI_2), z.max_expansion, z.iterations); }
            };
            let c = find_common_horizon(&g, [off; 3], &p, 1.0, &s);
            show("find_common_horizon", &c, t.elapsed().as_secs_f64());
            for r0 in [0.7, 1.0, 1.5] { if r0 < h * (n as f64 / 2.0 - 5.0) { let t = Instant::now(); show(&format!("find_horizon from r0 = {r0}"), &find_horizon(&g, [off; 3], r0, &s), t.elapsed().as_secs_f64()); } }
        }
        _ => println!("modes: plane kerr falloff bl"),
    }
    let _ = SphereQuadrature::new(1.0, 4);
}
