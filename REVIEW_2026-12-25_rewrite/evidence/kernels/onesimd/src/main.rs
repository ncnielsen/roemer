//! Speed of the one source in lanes: the generic code in a crate built for AVX2, and the recorded code in lanes (C and Rust).
#![allow(dead_code)]
mod emit; mod lanes; mod nr; mod physics; mod point; mod real;
use emit::*; use lanes::*; use physics::Damping; use point::*; use real::*;
const F: usize = 22;
fn state(n: usize, h: f64) -> Vec<f64> {
    let mut d = vec![0.0; n * n * n * F];
    let mut s = 0x9e3779b97f4a7c15u64;
    let mut rnd = || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5 };
    let c = (n - 1) as f64 / 2.0;
    for (p, u) in d.chunks_exact_mut(F).enumerate() {
        let x = [(p / (n * n)) as f64 - c, ((p / n) % n) as f64 - c, (p % n) as f64 - c].map(|x| x * h);
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt() + 1e-3;
        let psi = 1.0 + 0.5 / r;
        for v in u.iter_mut() { *v = 0.05 * rnd(); }
        u[Z_CHI] += psi.powi(-4) - 0.02;
        u[Z_ALPHA] += psi.powi(-2);
        for c in [0, 3, 5] { u[Z_GT + c] += 1.0; }
        if x[0] > 0.3 * c * h { for i in 0..3 { u[Z_BETA + i] = 0.0; } }
    }
    d
}
#[derive(Clone, Copy)] struct Aos<'a> { u: &'a [f64], p: usize, st: [isize; 3] }
#[derive(Clone, Copy)] struct Soa<'a> { u: &'a [f64], np: usize, p: usize, st: [isize; 3] }
#[inline(always)] fn moved(p: usize, st: [isize; 3], o: [isize; 3]) -> usize { (p as isize + o[0] * st[0] + o[1] * st[1] + o[2] * st[2]) as usize }
impl Near<f64> for Aos<'_> { #[inline(always)] fn at(self, f: usize, o: [isize; 3]) -> f64 { self.u[moved(self.p, self.st, o) * F + f] } }
impl Near<f64> for Soa<'_> { #[inline(always)] fn at(self, f: usize, o: [isize; 3]) -> f64 { self.u[f * self.np + moved(self.p, self.st, o)] } }
impl Near<F4> for Aos<'_> { #[inline(always)] fn at(self, f: usize, o: [isize; 3]) -> F4 { let b = moved(self.p, self.st, o) * F + f; F4::from([self.u[b], self.u[b + F], self.u[b + 2 * F], self.u[b + 3 * F]]) } }
impl Near<F4> for Soa<'_> { #[inline(always)] fn at(self, f: usize, o: [isize; 3]) -> F4 { F4::load(&self.u[f * self.np + moved(self.p, self.st, o)..]) } }
#[derive(Clone, Copy)] struct Taped;
impl Near<Rec> for Taped { fn at(self, f: usize, o: [isize; 3]) -> Rec { push(Node::Load(f as u32, o.map(|x| x as i8))) } }
const K1: f64 = 0.02; const K2: f64 = 0.1; const ETA: f64 = 1.7; const EPS: f64 = 0.3; const FLOOR: f64 = 1e-6;
fn params<R: Real>(num: impl Fn(&'static str, f64) -> R) -> Z4cParams<R> {
    Z4cParams { formulation: Formulation::Z4c, damping: Damping { kappa1: num("kappa1", K1), kappa2: num("kappa2", K2), divide_by_lapse: false },
        gauge: Gauge { lapse: Lapse::OnePlusLog, shift: Shift::GammaDriver { eta: num("eta", ETA), coefficient: DriverCoefficient::ThreeQuarters } }, ko_shift_weight: None, ricci_metric: false, sqrt_chi: false, dissipate: true }
}
macro_rules! near { (Aos, $u:ident, $n:ident, $q:ident) => { Aos { u: $u, p: $q, st: [($n * $n) as isize, $n as isize, 1] } }; (Soa, $u:ident, $n:ident, $q:ident) => { Soa { u: $u, np: $n * $n * $n, p: $q, st: [($n * $n) as isize, $n as isize, 1] } }; }
macro_rules! loops { ($name:ident, $r:ty, $near:ident, $lanes:expr, $put:expr) => {
    #[inline(never)] fn $name(u: &[f64], out: &mut [f64], n: usize, h: f64) {
        let p = params(|_, x| <$r as Real>::c(x));
        let (hr, er, fl) = (<$r as Real>::c(h), <$r as Real>::c(EPS), <$r as Real>::c(FLOOR));
        for ix in 3..n - 3 { for iy in 3..n - 3 { let mut iz = 3; while iz < n - 3 {
            let z = iz.min(n - 3 - $lanes); let q = (ix * n + iy) * n + z;
            let r = rhs_point(near!($near, u, n, q), hr, er, &p, fl);
            #[allow(clippy::redundant_closure_call)] ($put)(out, n * n * n, q, &r);
            iz += $lanes;
        } } } } } }
loops!(aos1, f64, Aos, 1, |o: &mut [f64], _np: usize, q: usize, r: &[f64; F]| o[q * F..q * F + F].copy_from_slice(r));
loops!(soa1, f64, Soa, 1, |o: &mut [f64], np: usize, q: usize, r: &[f64; F]| for f in 0..F { o[f * np + q] = r[f] });
loops!(aos4, F4, Aos, 4, |o: &mut [f64], _np: usize, q: usize, r: &[F4; F]| for f in 0..F { let a = r[f].lanes(); for k in 0..4 { o[(q + k) * F + f] = a[k] } });
loops!(soa4, F4, Soa, 4, |o: &mut [f64], np: usize, q: usize, r: &[F4; F]| for f in 0..F { o[f * np + q..f * np + q + 4].copy_from_slice(&r[f].lanes()) });

fn main() {
    let (n, h) = (std::env::args().nth(1).map_or(43, |s| s.parse().unwrap()), 0.11);
    let g = state(n, h);
    let np = n * n * n;
    let mut us = vec![0.0; g.len()];
    for p in 0..np { for f in 0..F { us[f * np + p] = g[p * F + f]; } }
    let t = trace(true, || { let q = params::<Rec>(|s, _| push(Node::Arg(s))); rhs_point(Taped, push(Node::Arg("h")), push(Node::Arg("eps")), &q, push(Node::Arg("chi_floor"))).to_vec() });
    let order = t.used();
    let dfs = t.depth_first();
    let gcc = |f: &[&'static str]| [&["g++", "-ffp-contract=off", "-shared", "-fPIC", "-w"][..], f].concat();
    let mut v: Vec<(String, bool, Rows)> = Vec::new();
    for (what, src, ext, cmd, soa) in [
        ("recorded C, scalar, field-major, -O2", c_lanes(&t, &order, 1, true), "cpp", gcc(&["-O2", "-fno-tree-vectorize"]), true),
        ("recorded C, scalar, point-major, -O2", c_lanes(&t, &order, 1, false), "cpp", gcc(&["-O2", "-fno-tree-vectorize"]), false),
        ("recorded C, 2 lanes (SSE2, any x86-64), field-major", c_lanes(&t, &order, 2, true), "cpp", gcc(&["-O2"]), true),
        ("recorded C, 4 lanes, field-major", c_lanes(&t, &order, 4, true), "cpp", gcc(&["-O2", "-mavx2"]), true),
        ("recorded C, 4 lanes, field-major, depth first", c_lanes(&t, &dfs, 4, true), "cpp", gcc(&["-O2", "-mavx2"]), true),
        ("recorded C, 4 lanes, point-major", c_lanes(&t, &order, 4, false), "cpp", gcc(&["-O2", "-mavx2"]), false),
        ("recorded C, 8 lanes, field-major", c_lanes(&t, &order, 8, true), "cpp", gcc(&["-O2", "-mavx512f"]), true),
        ("recorded Rust, 4 lanes, field-major", rust_lanes(&t, &order, true), "rs", vec!["rustc", "-O", "--edition", "2024", "--crate-type", "cdylib", "--crate-name", "rows"], true),
    ] {
        let k = v.len();
        let (r, s) = compile(&src, &format!("lanes{k}"), ext, &cmd);
        println!("  {what}: {} kB of source, compiled in {s:.1} s", src.len() / 1000);
        v.push((what.into(), soa, r));
    }
    let mut lib = vec![0.0; g.len()];
    aos1(&g, &mut lib, n, h);
    let mut o = vec![0.0; g.len()];
    let differ = |o: &[f64], soa: bool| { let mut bad = 0; for ix in 3..n-3 { for iy in 3..n-3 { for iz in 3..n-3 { let p = (ix*n+iy)*n+iz; for f in 0..F { let (x, y) = (lib[p*F+f], if soa { o[f*np+p] } else { o[p*F+f] }); bad += (x.to_bits() != y.to_bits()) as usize; } } } } bad };
    type Own = fn(&[f64], &mut [f64], usize, f64);
    let own: [(&str, bool, Own); 4] = [("generic f64, point-major", false, aos1), ("generic f64, field-major", true, soa1), ("generic 4 lanes, point-major", false, aos4), ("generic 4 lanes, field-major", true, soa4)];
    let pts = (n - 6).pow(3) as f64;
    let total = own.len() + v.len();
    let mut times = vec![Vec::new(); total];
    let mut bad = vec![0; total];
    for rep in 0..9 { for k in 0..total {
        let t0 = cpu_time();
        let soa = if k < own.len() { own[k].2(if own[k].1 { &us } else { &g }, &mut o, n, h); own[k].1 } else { let (_, soa, r) = &v[k - own.len()]; unsafe { r(if *soa { us.as_ptr() } else { g.as_ptr() }, o.as_mut_ptr(), n as i64, h, EPS, K1, K2, ETA, FLOOR) }; *soa };
        times[k].push((cpu_time() - t0) / pts * 1e9);
        if rep == 0 { bad[k] = differ(&o, soa); o.iter_mut().for_each(|x| *x = 0.0); }
    } }
    println!("ns per interior point, one thread (n = {n}): smallest, median, largest of 9; values that differ from f64 of {}", pts as usize * F);
    for k in 0..total { times[k].sort_by(f64::total_cmp); let t = &times[k]; println!("  {:52} {:7.0} {:7.0} {:7.0}   {}", if k < own.len() { own[k].0 } else { &v[k - own.len()].0 }, t[0], t[4], t[8], bad[k]); }
}
