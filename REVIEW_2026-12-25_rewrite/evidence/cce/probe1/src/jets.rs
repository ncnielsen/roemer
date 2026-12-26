// Independent check of the volume equations: Ricci tensor of a random Bondi-Sachs metric by second-order jets in (u,r,theta,phi)
use numerical_relativity::cce::complex::C64;
use numerical_relativity::cce::equations as eq;
use std::ops::*;
pub struct Rng(pub u64);
impl Rng { pub fn f(&mut self) -> f64 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; (self.0 >> 11) as f64 / (1u64 << 53) as f64 * 2.0 - 1.0 } }
#[derive(Clone, Copy)] pub struct T { pub v: f64, pub d: [f64; 4], pub h: [[f64; 4]; 4] }
impl T {
    pub fn c(v: f64) -> T { T { v, d: [0.0; 4], h: [[0.0; 4]; 4] } }
    pub fn var(v: f64, i: usize) -> T { let mut t = T::c(v); t.d[i] = 1.0; t }
    fn rnd(g: &mut Rng, v0: f64, a: f64) -> T { let mut t = T::c(v0 + a * g.f()); for i in 0..4 { t.d[i] = a * g.f(); for j in 0..=i { let x = a * g.f(); t.h[i][j] = x; t.h[j][i] = x; } } t }
    fn ch(self, f0: f64, f1: f64, f2: f64) -> T { let mut o = T::c(f0); for i in 0..4 { o.d[i] = f1 * self.d[i]; for j in 0..4 { o.h[i][j] = f1 * self.h[i][j] + f2 * self.d[i] * self.d[j]; } } o }
    fn exp(self) -> T { let e = self.v.exp(); self.ch(e, e, e) }
    fn sqrt(self) -> T { let s = self.v.sqrt(); self.ch(s, 0.5 / s, -0.25 / (s * s * s)) }
    fn inv(self) -> T { let x = 1.0 / self.v; self.ch(x, -x * x, 2.0 * x * x * x) }
    fn sin(self) -> T { let (s, c) = self.v.sin_cos(); self.ch(s, c, -s) }
    fn cos(self) -> T { let (s, c) = self.v.sin_cos(); self.ch(c, -s, -c) }
    fn dx(self, a: usize) -> T { T { v: self.d[a], d: self.h[a], h: [[0.0; 4]; 4] } }
}
impl Add for T { type Output = T; fn add(self, o: T) -> T { let mut r = self; r.v += o.v; for i in 0..4 { r.d[i] += o.d[i]; for j in 0..4 { r.h[i][j] += o.h[i][j]; } } r } }
impl Neg for T { type Output = T; fn neg(self) -> T { self * -1.0 } }
impl Sub for T { type Output = T; fn sub(self, o: T) -> T { self + (-o) } }
impl Mul<f64> for T { type Output = T; fn mul(self, a: f64) -> T { let mut r = self; r.v *= a; for i in 0..4 { r.d[i] *= a; for j in 0..4 { r.h[i][j] *= a; } } r } }
impl Mul for T { type Output = T; fn mul(self, o: T) -> T { let mut r = T::c(self.v * o.v); for i in 0..4 { r.d[i] = self.d[i] * o.v + self.v * o.d[i]; for j in 0..4 { r.h[i][j] = self.h[i][j] * o.v + self.d[i] * o.d[j] + self.d[j] * o.d[i] + self.v * o.h[i][j]; } } r } }
#[derive(Clone, Copy)] struct Z { re: T, im: T }
impl Z {
    fn re(t: T) -> Z { Z { re: t, im: T::c(0.0) } }
    fn conj(self) -> Z { Z { re: self.re, im: -self.im } }
    fn dx(self, a: usize) -> Z { Z { re: self.re.dx(a), im: self.im.dx(a) } }
    fn s(self, t: T) -> Z { Z { re: self.re * t, im: self.im * t } }
    fn v(self) -> C64 { C64::new(self.re.v, self.im.v) }
}
impl Add for Z { type Output = Z; fn add(self, o: Z) -> Z { Z { re: self.re + o.re, im: self.im + o.im } } }
impl Sub for Z { type Output = Z; fn sub(self, o: Z) -> Z { Z { re: self.re - o.re, im: self.im - o.im } } }
impl Mul for Z { type Output = Z; fn mul(self, o: Z) -> Z { Z { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re } } }
#[derive(Clone, Copy)] struct F { j: Z, b: T, u: Z, w: T, rr: T }
struct Cx { sin: T, isin: T, cot: T, r: T, at_y: bool, er: Z }
impl Cx {
    fn eth(&self, f: Z, s: f64) -> Z { let (a, b) = (f.dx(2), f.dx(3).s(self.isin)); let c = self.cot * s;
        let e = Z { re: -(a.re - b.im - f.re * c), im: -(a.im + b.re - f.im * c) }; if self.at_y { e + f.dx(1).s(self.r) * self.er } else { e } }
    fn ethbar(&self, f: Z, s: f64) -> Z { let (a, b) = (f.dx(2), f.dx(3).s(self.isin)); let c = self.cot * s;
        let e = Z { re: -(a.re + b.im + f.re * c), im: -(a.im - b.re + f.im * c) }; if self.at_y { e + f.dx(1).s(self.r) * self.er.conj() } else { e } }
}
fn cx(rr: T, r0: f64, th: f64, at_y: bool) -> Cx {
    let t = T::var(th, 2); let sin = t.sin(); let isin = sin.inv(); let cot = t.cos() * isin;
    let mut c = Cx { sin, isin, cot, r: T::var(r0, 1), at_y: false, er: Z::re(T::c(0.0)) };
    c.er = c.eth(Z::re(rr), 0.0).s(rr.inv()); c.at_y = at_y; c
}
fn inv4(m: [[f64; 4]; 4]) -> [[f64; 4]; 4] { let mut a = [[0.0; 8]; 4]; for i in 0..4 { for j in 0..4 { a[i][j] = m[i][j]; } a[i][4 + i] = 1.0; }
    for c in 0..4 { let p = (c..4).max_by(|&i, &j| a[i][c].abs().total_cmp(&a[j][c].abs())).unwrap(); a.swap(c, p); let d = a[c][c]; for j in 0..8 { a[c][j] /= d; } for i in 0..4 { if i != c { let f = a[i][c]; for j in 0..8 { a[i][j] -= f * a[c][j]; } } } }
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][4 + j])) }
pub fn ricci(g: &[[T; 4]; 4]) -> [[f64; 4]; 4] {
    let gi = inv4(std::array::from_fn(|i| std::array::from_fn(|j| g[i][j].v)));
    let mut dgi = [[[0.0; 4]; 4]; 4]; // [e][a][b]
    for e in 0..4 { for a in 0..4 { for b in 0..4 { for c in 0..4 { for d in 0..4 { dgi[e][a][b] -= gi[a][c] * g[c][d].d[e] * gi[d][b]; } } } } }
    let lo = |a: usize, b: usize, c: usize| 0.5 * (g[a][b].d[c] + g[a][c].d[b] - g[b][c].d[a]);
    let dlo = |a: usize, b: usize, c: usize, e: usize| 0.5 * (g[a][b].h[c][e] + g[a][c].h[b][e] - g[b][c].h[a][e]);
    let up = |a: usize, b: usize, c: usize| (0..4).map(|d| gi[a][d] * lo(d, b, c)).sum::<f64>();
    let dup = |a: usize, b: usize, c: usize, e: usize| (0..4).map(|d| dgi[e][a][d] * lo(d, b, c) + gi[a][d] * dlo(d, b, c, e)).sum::<f64>();
    std::array::from_fn(|b| std::array::from_fn(|c| (0..4).map(|a| dup(a, b, c, a) - dup(a, b, a, c) + (0..4).map(|d| up(a, a, d) * up(d, b, c) - up(a, c, d) * up(d, b, a)).sum::<f64>()).sum()))
}
fn ric(f: &F, c: &Cx) -> [f64; 6] {
    let (j, r) = (f.j, c.r); let k = (T::c(1.0) + j.re * j.re + j.im * j.im).sqrt(); let s = c.sin;
    let h = [[k + j.re, s * j.im], [s * j.im, s * s * (k - j.re)]];
    let ua = [-f.u.re, -(f.u.im * c.isin)]; let e = (f.b * 2.0).exp(); let r2 = r * r;
    let low: [T; 2] = std::array::from_fn(|a| h[a][0] * ua[0] + h[a][1] * ua[1]);
    let mut g = [[T::c(0.0); 4]; 4];
    g[0][0] = r2 * (low[0] * ua[0] + low[1] * ua[1]) - e * (T::c(1.0) + r * f.w); g[0][1] = -e; g[1][0] = -e;
    for a in 0..2 { g[0][a + 2] = -(r2 * low[a]); g[a + 2][0] = g[0][a + 2]; for b in 0..2 { g[a + 2][b + 2] = r2 * h[a][b]; } }
    let q = ricci(&g); let sv = s.v; let hh = |a: usize, b: usize| h[a][b].v; let det = hh(0, 0) * hh(1, 1) - hh(0, 1) * hh(0, 1);
    [q[1][1], -q[1][2], -q[1][3] / sv, (hh(1, 1) * q[2][2] - 2.0 * hh(0, 1) * q[2][3] + hh(0, 0) * q[3][3]) / det, q[2][2] - q[3][3] / (sv * sv), 2.0 * q[2][3] / sv]
}
fn code(f: &F, c: &Cx) -> [(C64, f64); 5] {
    let (j, r, jb) = (f.j, c.r, f.j.conj()); let k = (T::c(1.0) + j.re * j.re + j.im * j.im).sqrt(); let kz = Z::re(k); let ir = f.rr.inv();
    let dy = |x: Z| x.dx(1).s(r * r * ir * 0.5); let omy = f.rr * r.inv() * 2.0; let w1 = omy.v; let b = Z::re(f.b);
    let (dyj, dyb, dyu, dyw) = (dy(j), dy(b), dy(f.u), dy(Z::re(f.w))); let ur = f.u.dx(1);
    let q = (j * ur.conj() + kz * ur).s(r * r * (f.b * -2.0).exp()); let dur = f.rr.dx(0) * ir;
    let h = j.dx(0) + j.dx(1).s(r * dur); let jj = j * jb; let (kv, rv) = (C64::real(k.v), C64::real(f.rr.v)); let e2 = C64::real((2.0 * f.b.v).exp());
    let eb = c.eth(b, 0.0); let (jv, uv, wv, qv) = (j.v(), f.u.v(), C64::real(f.w.v), q.v());
    let (edb, ejj, ejdj, bdj, bj, er) = (c.eth(dyb, 0.0).v(), c.eth(jj, 0.0), c.eth(jb * dyj, 0.0).v(), c.ethbar(dyj, 2.0).v(), c.ethbar(j, 2.0), c.er.v());
    let eeb = c.eth(eb, 1.0).v(); let eebb = c.eth(c.ethbar(b, 0.0), -1.0).v(); let eebj = c.eth(bj, 1.0).v(); let eebjj = c.eth(c.ethbar(jj, 0.0), -1.0).v();
    let (bdu, bbj, bu) = (c.ethbar(dyu, 1.0).v(), c.ethbar(bj, 1.0).v(), c.ethbar(f.u, 1.0).v());
    let pack = |l: C64, rhs: C64| (l - rhs, l.abs() + rhs.abs() + 1e-300);
    let e_b = pack(dyb.v(), eq::beta_integrand(dyj.v(), jv, w1));
    let e_q = pack(dy(q).v() * w1 + qv * 2.0, eq::q_pole(eb.v()) + eq::q_regular(dyb.v(), dyj.v(), jv, edb, ejj.v(), ejdj, bdj, bj.v(), er, kv) * w1);
    let e_u = pack(dyu.v(), eq::u_integrand(e2, jv, qv, kv, rv));
    let e_w = pack(dyw.v() * w1 + wv * 2.0, eq::w_pole(bu) + eq::w_regular(dyu.v(), e2, jv, qv, eb.v(), eeb, eebb, eebj, eebjj, ejj.v(), bdu, bbj, bj.v(), er, kv, rv) * w1);
    let eu = c.eth(f.u, 1.0).v(); let bjbu = c.ethbar(jb * f.u, -1.0).v();
    let x = eq::HInputs { dy_dy_j: dy(dyj).v(), dy_j: dyj.v(), dy_w: dyw.v(), exp_2_beta: e2, j: jv, q: qv, u: uv, w: wv, eth_beta: eb.v(), eth_eth_beta: eeb, eth_ethbar_beta: eebb, eth_ethbar_j: eebj, eth_ethbar_j_jbar: eebjj, eth_j_jbar: ejj.v(),
        eth_q: c.eth(q, 1.0).v(), eth_u: eu, eth_ubar_dy_j: c.eth(f.u.conj() * dyj, 1.0).v(), ethbar_dy_j: bdj, ethbar_ethbar_j: bbj, ethbar_j: bj.v(), ethbar_jbar_dy_j: c.ethbar(jb * dyj, 0.0).v(),
        ethbar_jbar_q_minus_2_eth_beta: c.ethbar(jb * (q - eb.s(T::c(2.0))), -1.0).v(), ethbar_q: c.ethbar(q, 1.0).v(), ethbar_u: bu, du_r: C64::real(dur.v), eth_r: er, k: kv, omy: w1, r: rv };
    let (l, lc) = eq::h_linear_factors(dyj.v(), jv, w1); let hv = h.v();
    let e_h = pack(dy(h).v() * w1 + l * hv + lc * hv.conj(), eq::h_pole(jv, uv, wv, eu, bj.v(), bjbu, bu, kv) + eq::h_regular(&x) * w1);
    [e_b, e_q, e_u, e_w, e_h]
}
pub fn run() {
    let mut g = Rng(0x9E3779B97F4A7C15); let names = ["beta", "Q", "U", "W", "H"];
    for amp in [0.05, 0.4] {
        let (mut ok, mut wrong, mut before, mut rmax) = ([0.0f64; 5], [f64::MAX; 5], [f64::MAX; 5], 0.0f64);
        for _ in 0..200 {
            let mut rr = T::rnd(&mut g, 3.0, 2.0 * amp); rr.d[1] = 0.0; for a in 0..4 { rr.h[1][a] = 0.0; rr.h[a][1] = 0.0; }
            let (r0, th) = (rr.v * (1.2 + 2.0 * g.f().abs()), 0.4 + 2.3 * g.f().abs());
            let mut f = F { j: Z { re: T::rnd(&mut g, 0.0, amp), im: T::rnd(&mut g, 0.0, amp) }, b: T::rnd(&mut g, 0.0, amp), u: Z { re: T::rnd(&mut g, 0.0, amp), im: T::rnd(&mut g, 0.0, amp) }, w: T::rnd(&mut g, 0.0, amp), rr };
            let c = cx(rr, r0, th, false);
            for (k, e) in code(&f, &c).iter().enumerate() { before[k] = before[k].min(e.0.abs() / e.1); }
            for _ in 0..4 {
                let k = (T::c(1.0) + f.j.re * f.j.re + f.j.im * f.j.im).sqrt(); let (jr, kr) = (f.j.dx(1), k.dx(1)); let br = (jr.re * jr.re + jr.im * jr.im - kr * kr) * c.r * 0.125;
                f.b.d[1] = br.v; for a in 0..4 { f.b.h[1][a] = br.d[a]; f.b.h[a][1] = br.d[a]; }
                let solve2 = |f: &mut F, set: &dyn Fn(&mut F, f64, f64), at: usize| { let b0 = ric(f, &c); let (mut f1, mut f2) = (*f, *f); set(&mut f1, 1.0, 0.0); set(&mut f2, 0.0, 1.0); let (b1, b2) = (ric(&f1, &c), ric(&f2, &c));
                    let (a11, a21, a12, a22) = (b1[at] - b0[at], b1[at + 1] - b0[at + 1], b2[at] - b0[at], b2[at + 1] - b0[at + 1]); let det = a11 * a22 - a12 * a21; let (x, y) = (-b0[at], -b0[at + 1]); set(f, (x * a22 - a12 * y) / det, (a11 * y - a21 * x) / det); };
                solve2(&mut f, &|f, x, y| { f.u.re.h[1][1] += x; f.u.im.h[1][1] += y }, 1);
                let b0 = ric(&f, &c)[3]; let mut f1 = f; f1.w.d[1] += 1.0; f.w.d[1] -= b0 / (ric(&f1, &c)[3] - b0);
                solve2(&mut f, &|f, x, y| { f.j.re.h[0][1] += x; f.j.re.h[1][0] += x; f.j.im.h[0][1] += y; f.j.im.h[1][0] += y }, 4);
            }
            rmax = rmax.max(ric(&f, &c).iter().fold(0.0, |a, b| a.max(b.abs())));
            for (k, e) in code(&f, &c).iter().enumerate() { ok[k] = ok[k].max(e.0.abs() / e.1); }
            for (k, e) in code(&f, &cx(rr, r0, th, true)).iter().enumerate() { wrong[k] = wrong[k].min(e.0.abs() / e.1); }
        }
        println!("amplitude {amp}: 200 random metrics made Ricci-flat in the six main components (largest left {rmax:.1e}); relative residual of the code's equations:");
        for k in 0..5 { println!("  {:4}: largest {:.1e} | smallest with derivatives at constant y {:.1e} | smallest before solving {:.1e}", names[k], ok[k], wrong[k], before[k]); }
    }
}
