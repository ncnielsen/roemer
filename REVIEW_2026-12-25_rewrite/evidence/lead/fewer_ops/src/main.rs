//! One source for the Z4c right-hand side: f64, four and eight lanes, and C made by recording. See convert.py.
mod gh;
mod cheaper;
mod z4c_tape;
mod gh_physics;
mod tape;
mod emit;
mod lanes;
mod physics;
mod point;
mod real;
use emit::*;
use numerical_relativity::spacetime::z4c as nr;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use physics::Damping;
use point::*;
use real::*;
use std::time::Instant;

const F: usize = 22;

/// A strong, asymmetric state: a puncture-like χ and lapse, random parts of every field, a shift of both signs that is zero in a part of the box.
fn state(n: usize, h: f64) -> Z4cGrid {
    let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    let mut s = 0x9e3779b97f4a7c15u64;
    let mut rnd = || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5 };
    let c = (n - 1) as f64 / 2.0;
    for (p, u) in g.raw_mut().chunks_exact_mut(F).enumerate() {
        let x = [(p / (n * n)) as f64 - c, ((p / n) % n) as f64 - c, (p % n) as f64 - c].map(|x| x * h);
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let psi = 1.0 + 0.5 / r;
        for v in u.iter_mut() { *v = 0.05 * rnd(); }
        u[Z_CHI] += psi.powi(-4) - 0.02;
        u[Z_ALPHA] += psi.powi(-2);
        for c in [0, 3, 5] { u[Z_GT + c] += 1.0; }
        if x[0] > 0.3 * c * h { for i in 0..3 { u[Z_BETA + i] = 0.0; } }
    }
    g
}

#[derive(Clone, Copy)]
struct Aos<'a> { u: &'a [f64], p: usize, st: [isize; 3] }
#[derive(Clone, Copy)]
struct Soa<'a> { u: &'a [f64], np: usize, p: usize, st: [isize; 3] }
#[inline(always)]
fn moved(p: usize, st: [isize; 3], o: [isize; 3]) -> usize { (p as isize + o[0] * st[0] + o[1] * st[1] + o[2] * st[2]) as usize }
impl Near<f64> for Aos<'_> { #[inline(always)] fn at(self, f: usize, o: [isize; 3]) -> f64 { self.u[moved(self.p, self.st, o) * F + f] } }
impl Near<f64> for Soa<'_> { #[inline(always)] fn at(self, f: usize, o: [isize; 3]) -> f64 { self.u[f * self.np + moved(self.p, self.st, o)] } }
impl Near<F4> for Aos<'_> { #[inline(always)] fn at(self, f: usize, o: [isize; 3]) -> F4 { let b = moved(self.p, self.st, o) * F + f; F4::from([self.u[b], self.u[b + F], self.u[b + 2 * F], self.u[b + 3 * F]]) } }
impl Near<F4> for Soa<'_> { #[inline(always)] fn at(self, f: usize, o: [isize; 3]) -> F4 { F4::load(&self.u[f * self.np + moved(self.p, self.st, o)..]) } }
impl Near<F8> for Soa<'_> { #[inline(always)] fn at(self, f: usize, o: [isize; 3]) -> F8 { F8::load(&self.u[f * self.np + moved(self.p, self.st, o)..]) } }
#[derive(Clone, Copy)]
struct Taped;
impl Near<Rec> for Taped { fn at(self, f: usize, o: [isize; 3]) -> Rec { push(Node::Load(f as u32, o.map(|x| x as i8))) } }

/// The run's numbers, in any scalar.
fn params<R: Real>(p: &nr::Z4cParams, num: impl Fn(&'static str, f64) -> R) -> Z4cParams<R> {
    Z4cParams {
        formulation: p.formulation,
        damping: Damping { kappa1: num("kappa1", p.damping.kappa1), kappa2: num("kappa2", p.damping.kappa2), divide_by_lapse: p.damping.divide_by_lapse },
        gauge: Gauge { lapse: p.gauge.lapse, shift: match p.gauge.shift {
            nr::Shift::Frozen => Shift::Frozen,
            nr::Shift::Harmonic => Shift::Harmonic,
            nr::Shift::GammaDriver { eta, coefficient } => Shift::GammaDriver { eta: num("eta", eta), coefficient },
        } },
        ko_shift_weight: (p.ko_shift_weight != 0.0).then(|| num("ko_shift", p.ko_shift_weight)),
        ricci_metric: p.ricci_gamma == nr::RicciGamma::FromMetric,
        sqrt_chi: p.dissipation_weight == nr::DissipationWeight::SqrtChi,
        dissipate: true,
    }
}

type Loop = (usize, f64, f64);
macro_rules! loops {
    ($name:ident, $r:ty, $near:ident, $lanes:expr, $(#[$feat:meta])* , $put:expr) => {
        $(#[$feat])*
        fn $name(u: &[f64], out: &mut [f64], (n, h, eps): Loop, p: &Z4cParams<$r>) {
            let (hr, er, fl) = (<$r as Real>::c(h), <$r as Real>::c(eps), <$r as Real>::c(nr::CHI_FLOOR));
            for ix in 3..n - 3 { for iy in 3..n - 3 {
                let mut iz = 3;
                while iz < n - 3 {
                    // (the last lanes again rather than a remainder)
                    let z = iz.min(n - 3 - $lanes);
                    let q = (ix * n + iy) * n + z;
                    let r = rhs_point(near!($near, u, n, q), hr, er, p, fl);
                    #[allow(clippy::redundant_closure_call)]
                    ($put)(out, n * n * n, q, &r);
                    iz += $lanes;
                }
            } }
        }
    };
}
macro_rules! near {
    (Aos, $u:ident, $n:ident, $q:ident) => { Aos { u: $u, p: $q, st: [($n * $n) as isize, $n as isize, 1] } };
    (Soa, $u:ident, $n:ident, $q:ident) => { Soa { u: $u, np: $n * $n * $n, p: $q, st: [($n * $n) as isize, $n as isize, 1] } };
}
loops!(aos1, f64, Aos, 1, , |o: &mut [f64], _np: usize, q: usize, r: &[f64; F]| o[q * F..q * F + F].copy_from_slice(r));
loops!(soa1, f64, Soa, 1, , |o: &mut [f64], np: usize, q: usize, r: &[f64; F]| for f in 0..F { o[f * np + q] = r[f] });
loops!(aos4, F4, Aos, 4, #[target_feature(enable = "avx2")], |o: &mut [f64], _np: usize, q: usize, r: &[F4; F]| for f in 0..F { let a = r[f].lanes(); for k in 0..4 { o[(q + k) * F + f] = a[k] } });
loops!(soa4, F4, Soa, 4, #[target_feature(enable = "avx2")], |o: &mut [f64], np: usize, q: usize, r: &[F4; F]| for f in 0..F { o[f * np + q..f * np + q + 4].copy_from_slice(&r[f].lanes()) });
loops!(soa8, F8, Soa, 8, #[target_feature(enable = "avx512f")], |o: &mut [f64], np: usize, q: usize, r: &[F8; F]| for f in 0..F { o[f * np + q..f * np + q + 8].copy_from_slice(&r[f].lanes()) });
// f64 code for a processor with AVX2 (does the compiler find lanes by itself?)
loops!(soa1v, f64, Soa, 1, #[target_feature(enable = "avx2")], |o: &mut [f64], np: usize, q: usize, r: &[f64; F]| for f in 0..F { o[f * np + q] = r[f] });

fn record(p: &nr::Z4cParams, share: bool) -> Traced {
    trace(share, || {
        let q = params::<Rec>(p, |s, _| push(Node::Arg(s)));
        rhs_point(Taped, push(Node::Arg("h")), push(Node::Arg("eps")), &q, push(Node::Arg("chi_floor"))).to_vec()
    })
}

/// The C program: the point function and a loop over the interior.
fn c_program(t: &Traced, order: &[u32], simd: bool) -> String {
    let off = |o: [i8; 3]| { let mut s = String::new(); for (a, n) in o.iter().zip(["sx", "sy", "1"]) { if *a != 0 { s += &format!(" {} {}*{n}", if *a < 0 { "-" } else { "+" }, a.abs()); } } s };
    let body = t.c(order, |f, o| format!("u[{f}*np + p{}]", off(o)), |f| format!("r[{f}*np + p]"));
    format!("#include <cmath>\nusing std::fmax; using std::sqrt; using std::fabs;\ntypedef double Num; typedef bool Mask;\nstatic inline __attribute__((always_inline)) void point(const double* __restrict__ u, double* __restrict__ r, long np, long p, long sx, long sy, double h, double eps, double kappa1, double kappa2, double eta, double ko_shift, double chi_floor) {{\n{body}}}\nextern \"C\" void rows(const double* __restrict__ u, double* __restrict__ r, long n, double h, double eps, double kappa1, double kappa2, double eta, double ko_shift, double chi_floor) {{\n  for (long ix = 3; ix < n - 3; ix++) for (long iy = 3; iy < n - 3; iy++) {{\n    {}\n    for (long iz = 3; iz < n - 3; iz++) point(u, r, n*n*n, (ix*n + iy)*n + iz, n*n, n, h, eps, kappa1, kappa2, eta, ko_shift, chi_floor);\n  }}\n}}\n", if simd { "#pragma GCC ivdep" } else { "" })
}
unsafe extern "C" { fn dlopen(n: *const std::ffi::c_char, f: i32) -> *mut std::ffi::c_void; fn dlsym(h: *mut std::ffi::c_void, n: *const std::ffi::c_char) -> *mut std::ffi::c_void; }
type Rows = unsafe extern "C" fn(*const f64, *mut f64, i64, f64, f64, f64, f64, f64, f64, f64);
fn compile(src: &str, name: &str, flags: &[&str]) -> (Rows, f64) {
    let dir = std::path::Path::new("<SCRATCH>/areas/lead/fewer_ops/tmp");
    let (c, so) = (dir.join(format!("{name}.cpp")), dir.join(format!("{name}.so")));
    std::fs::write(&c, src).unwrap();
    let t = Instant::now();
    let ok = std::process::Command::new("g++").args(flags).args(["-ffp-contract=off", "-shared", "-fPIC", "-w", "-o"]).arg(&so).arg(&c).status().unwrap().success();
    assert!(ok);
    let s = t.elapsed().as_secs_f64();
    let p = std::ffi::CString::new(so.to_str().unwrap()).unwrap();
    unsafe { let h = dlopen(p.as_ptr(), 2); assert!(!h.is_null()); let f = dlsym(h, c"rows".as_ptr()); assert!(!f.is_null()); (std::mem::transmute::<*mut std::ffi::c_void, Rows>(f), s) }
}

fn soa(a: &[f64]) -> Vec<f64> { let np = a.len() / F; let mut o = vec![0.0; a.len()]; for p in 0..np { for f in 0..F { o[f * np + p] = a[p * F + f]; } } o }
/// Values whose bits differ at interior points (`a` point-major).
fn differ(a: &[f64], b: impl Fn(usize, usize) -> f64, n: usize) -> (usize, usize) {
    let (mut bad, mut all) = (0, 0);
    for ix in 3..n - 3 { for iy in 3..n - 3 { for iz in 3..n - 3 { let p = (ix * n + iy) * n + iz; for f in 0..F {
        let (x, y) = (a[p * F + f], b(p, f));
        all += 1;
        bad += (x.to_bits() != y.to_bits() && !(x.is_nan() && y.is_nan())) as usize;
    } } } }
    (bad, all)
}

fn main() {
    if std::env::args().nth(1).as_deref() == Some("gh") { return gh::run(); }
    if std::env::args().nth(1).as_deref() == Some("tape") { return z4c_tape::run(); }
    if std::env::args().nth(1).as_deref() == Some("cheap") { return cheap(); }
    let (n, h, eps) = (43, 0.11, 0.3); // (37 interior points: not a multiple of 4 or 8)
    let g = state(n, h);
    let us = soa(g.raw());
    let np = n * n * n;
    let eta = 1.7;
    let puncture = nr::Z4cParams::default().with_damping(0.02, 0.1).with_gauge(nr::Gauge { lapse: Lapse::OnePlusLog, shift: nr::Shift::GammaDriver { eta, coefficient: DriverCoefficient::ThreeQuarters } });
    let all = |o: nr::DissipationWeight, w: f64, d: bool, f: Formulation, l: Lapse, s: nr::Shift, k: f64| puncture.with_formulation(f).with_damping(k, 0.1).with_damping_divided_by_lapse(d).with_gauge(nr::Gauge { lapse: l, shift: s }).with_ko_shift_weight(w).with_dissipation_weight(o);
    use nr::DissipationWeight::*;
    let gd = |c| nr::Shift::GammaDriver { eta, coefficient: c };
    let sets = [
        ("Z4c, 1+log, Gamma driver", puncture),
        ("BSSN", all(One, 0.0, false, Formulation::Bssn, Lapse::OnePlusLog, gd(DriverCoefficient::One), 0.0)),
        ("CCZ4, kappa1/alpha", all(One, 0.0, true, Formulation::Ccz4, Lapse::OnePlusLog, gd(DriverCoefficient::ThreeQuarters), 0.1)),
        ("Z4cc, harmonic", all(SqrtChi, 0.2, false, Formulation::Z4cc, Lapse::Harmonic, nr::Shift::Harmonic, 0.1)),
        ("Z4c, all options", all(SqrtChi, 0.2, true, Formulation::Z4c, Lapse::Harmonic, nr::Shift::Frozen, 0.1).with_ricci_gamma(nr::RicciGamma::FromMetric)),
    ];
    println!("bits: values that differ from Z4cGrid::rhs at the {} interior points", (n - 6usize).pow(3));
    for (k, (what, p)) in sets.iter().enumerate() {
        let lib = g.rhs(p, eps);
        let mut o = vec![0.0; F * np];
        let mut row = Vec::new();
        aos1(g.raw(), &mut o, (n, h, eps), &params(p, |_, x| x));
        row.push(("f64", differ(&lib, |p, f| o[p * F + f], n)));
        unsafe { aos4(g.raw(), &mut o, (n, h, eps), &params(p, |_, x| F4::c(x))); }
        row.push(("4 lanes, point-major", differ(&lib, |p, f| o[p * F + f], n)));
        unsafe { soa4(&us, &mut o, (n, h, eps), &params(p, |_, x| F4::c(x))); }
        row.push(("4 lanes, field-major", differ(&lib, |p, f| o[f * np + p], n)));
        if is_x86_feature_detected!("avx512f") { unsafe { soa8(&us, &mut o, (n, h, eps), &params(p, |_, x| F8::c(x))); } row.push(("8 lanes", differ(&lib, |p, f| o[f * np + p], n))); }
        let t = record(p, true);
        let order = t.used();
        let (rows, _) = compile(&c_program(&t, &order, false), &format!("onesource{k}"), &["-O1"]);
        let e = |f: fn(&nr::Z4cParams) -> f64| f(p);
        unsafe { rows(us.as_ptr(), o.as_mut_ptr(), n as i64, h, eps, e(|p| p.damping.kappa1), e(|p| p.damping.kappa2), eta, e(|p| p.ko_shift_weight), nr::CHI_FLOOR); }
        row.push(("emitted C, g++ -O1", differ(&lib, |p, f| o[f * np + p], n)));
        println!("  {what}: {}", row.iter().map(|(w, (b, a))| format!("{w} {b} of {a}")).collect::<Vec<_>>().join("; "));
        let raw = record(p, false);
        println!("    operations as written {} (loads {}), shared {}: {:?}", raw.asked, raw.counts(&raw.used())[0].1, order.len(), t.counts(&order));
        println!("    without sharing {:?}", raw.counts(&raw.used()));
        println!("    alive at once: source order {}, depth first {}", t.alive(&order), t.alive(&t.depth_first()));
    }
    if std::env::args().nth(1).as_deref() != Some("time") { return; }
    // --- time (processor time of one thread) ---
    let n = std::env::args().nth(2).map_or(67, |s| s.parse().unwrap());
    let np = n * n * n;
    let g = state(n, h);
    let us = soa(g.raw());
    let p = &puncture;
    let t = record(p, true);
    let order = t.used();
    let gcc = |f: &[&'static str]| [&["g++", "-ffp-contract=off", "-shared", "-fPIC", "-w"][..], f].concat();
    let mut v: Vec<(&str, bool, lanes::Rows)> = Vec::new();
    for (what, src, ext, cmd, field_major) in [
        ("recorded C, scalar, point-major", lanes::c_lanes(&t, &order, 1, false), "cpp", gcc(&["-O2", "-fno-tree-vectorize"]), false),
        ("recorded C, 2 lanes (SSE2), point-major", lanes::c_lanes(&t, &order, 2, false), "cpp", gcc(&["-O2"]), false),
        ("recorded C, 4 lanes (AVX2), point-major", lanes::c_lanes(&t, &order, 4, false), "cpp", gcc(&["-O2", "-mavx2"]), false),
        ("recorded C, 4 lanes (AVX2), field-major", lanes::c_lanes(&t, &order, 4, true), "cpp", gcc(&["-O2", "-mavx2"]), true),
        ("recorded C, 8 lanes (AVX-512), field-major", lanes::c_lanes(&t, &order, 8, true), "cpp", gcc(&["-O2", "-mavx512f"]), true),
        ("recorded Rust, 4 lanes (AVX2), point-major", lanes::rust_lanes(&t, &order, false), "rs", vec!["rustc", "-O", "--edition", "2024", "--crate-type", "cdylib", "--crate-name", "rows"], false),
        ("recorded Rust, 4 lanes (AVX2), field-major", lanes::rust_lanes(&t, &order, true), "rs", vec!["rustc", "-O", "--edition", "2024", "--crate-type", "cdylib", "--crate-name", "rows"], true),
    ] {
        let (r, s) = lanes::compile(&src, &format!("time{}", v.len()), ext, &cmd);
        println!("  {what}: {} kB of source, compiled in {s:.1} s", src.len() / 1000);
        v.push((what, field_major, r));
    }
    let copies: Vec<lanes::Copy> = ["target", "target_v3"].iter().map(|d| lanes::Copy::open(&format!("<SCRATCH>/areas/kernels/libcopy/{d}/release/liblibcopy.so"), g.raw(), n, h)).collect();
    use numerical_relativity::spacetime::boundary::{sommerfeld_rhs, RadiativeField};
    let flat = |f: usize| if f == Z_CHI || f == Z_ALPHA || [1, 4, 6].contains(&f) { 1.0 } else { 0.0 };
    let fields: Vec<RadiativeField> = (0..F).map(|f| RadiativeField { offset: f, asymptotic: flat(f), speed: if f == Z_ALPHA { std::f64::consts::SQRT_2 } else { 1.0 } }).collect();
    let pts = ((n - 6) * (n - 6) * (n - 6)) as f64;
    let mut o = vec![0.0; F * np];
    let names: Vec<&str> = ["library Z4cGrid::rhs with its boundary", "library boundary and allocation alone", "library's text, release profile (fat LTO)", "library's text, release profile, for AVX2"].into_iter().chain(v.iter().map(|b| b.0)).collect();
    let lib = g.rhs(p, eps);
    let run = |r: lanes::Rows, u: &[f64], out: &mut [f64], threads: usize| {
        let (u, out) = (u.as_ptr() as usize, out.as_mut_ptr() as usize);
        let job = |a: usize, b: usize| unsafe { r(u as *const f64, out as *mut f64, n as i64, a as i64, b as i64, h, eps, p.damping.kappa1, p.damping.kappa2, eta, nr::CHI_FLOOR) };
        if threads == 1 { return job(3, n - 3); }
        // (planes handed out one by one, as rayon does)
        let next = std::sync::atomic::AtomicUsize::new(3);
        std::thread::scope(|s| for _ in 0..threads { s.spawn(|| loop { let a = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed); if a >= n - 3 { break; } job(a, a + 1) }); });
    };
    let under = (0..np).filter(|q| g.raw()[q * F + Z_CHI] < nr::CHI_FLOOR).count();
    println!("points with chi below its floor: {under}");
    let threads = std::env::args().nth(3).map_or(1, |s| s.parse().unwrap());
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
    // one thread: its processor time; more: the time on the clock
    let clock = std::time::Instant::now();
    let now = || if threads == 1 { lanes::cpu_time() } else { clock.elapsed().as_secs_f64() };
    let mut times = vec![Vec::new(); names.len()];
    for round in 0..11 {
        for k in 0..names.len() {
            if threads > 1 && (k == 2 || k == 3) { times[k].push(f64::NAN); continue; }
            let mut check = None;
            let s = match k {
                0 => pool.install(|| { let t0 = now(); std::hint::black_box(g.rhs(p, eps)); now() - t0 }),
                1 => pool.install(|| { let t0 = now(); let mut r = vec![0.0; F * np]; sommerfeld_rhs(g.raw(), &mut r, n, h, F, 3, &fields); std::hint::black_box(&r); now() - t0 }),
                2 | 3 => { check = Some(false); copies[k - 2].time(eps, p.damping.kappa1, p.damping.kappa2, eta, &mut o) }
                _ => { let (_, field_major, r) = v[k - 4]; check = Some(field_major); let t0 = now(); run(r, if field_major { &us } else { g.raw() }, &mut o, threads); now() - t0 }
            };
            times[k].push(s / pts * 1e9);
            if let (0, Some(field_major)) = (round, check) {
                let (bad, all) = if field_major { differ(&lib, |p, f| o[f * np + p], n) } else { differ(&lib, |p, f| o[p * F + f], n) };
                println!("  {}: {bad} of {all} values differ from the library", names[k]);
                o.iter_mut().for_each(|x| *x = 0.0);
            }
        }
    }
    println!("{} per interior point, {threads} thread(s), n = {n}, ns: smallest, median, largest of 11", if threads == 1 { "processor time" } else { "time on the clock" });
    for (w, t) in names.iter().zip(times.iter_mut()) { t.sort_by(f64::total_cmp); println!("  {w:48} {:7.1} {:7.1} {:7.1}", t[0], t[5], t[10]); }
}

/// What the rounding rules cost: the recorded program of a puncture run in four steps (cheaper.rs), its values against the
/// same program in extended precision, its time, and its text for the card.
fn cheap() {
    let dir = "<SCRATCH>/areas/lead/fewer_ops/tmp";
    std::fs::create_dir_all(dir).unwrap();
    let (n, h, eps, eta) = (std::env::args().nth(2).map_or(43, |s| s.parse().unwrap()), 0.11, 0.3, 1.7);
    let p = nr::Z4cParams::default().with_damping(0.02, 0.1).with_gauge(nr::Gauge { lapse: Lapse::OnePlusLog, shift: nr::Shift::GammaDriver { eta, coefficient: DriverCoefficient::ThreeQuarters } });
    let p = &p;
    let g = state(n, h);
    let us = soa(g.raw());
    let np = n * n * n;
    let lib = soa(&g.rhs(p, eps));
    let t = record(p, true);
    let mut v: Vec<(String, lanes::Rows)> = Vec::new();
    let g0 = cheaper::step(0, &t);
    // the reference: the recorded statements in the processor's 80-bit numbers
    let exact = {
        let (once, body) = g0.text("long double", "bool", |f, o| format!("(long double)u[{f}*np + (p + ({})*sx + ({})*sy + ({}))]", o[0], o[1], o[2]), |f, v| format!("    r[{f}*np + p] = (double)({v});\n"));
        let src = format!("#include <cmath>\nusing std::fmax; using std::fabs; using std::sqrt;\nextern \"C\" void rows(const double* u, double* r, long n, long x0, long x1, double h, double eps, double kappa1, double kappa2, double eta, double chi_floor0) {{ const long double chi_floor = chi_floor0;\n const long np = n*n*n, sx = n*n, sy = n;\n{}for (long ix = x0; ix < x1; ix++) for (long iy = 3; iy < n - 3; iy++) for (long iz = 3; iz < n - 3; iz++) {{ const long p = (ix*n + iy)*n + iz;\n{body} }} }}\n", once.replace("const double", "const long double"));
        let (r, _) = lanes::compile(&src, "exact", "cpp", &["g++", "-O1", "-ffp-contract=off", "-shared", "-fPIC", "-w"]);
        let mut o = vec![0.0; F * np];
        unsafe { r(us.as_ptr(), o.as_mut_ptr(), n as i64, 3, n as i64 - 3, h, eps, p.damping.kappa1, p.damping.kappa2, eta, nr::CHI_FLOOR) };
        o
    };
    std::fs::write(format!("{dir}/card_0.txt"), cheaper::card(&g0)).unwrap();
    for level in 0..4 {
        let g = cheaper::step(level, &t);
        println!("step {level}: {}", g.counts());
        std::fs::write(format!("{dir}/card_{level}.txt"), cheaper::card(&g)).unwrap();
        for l in [4, 8] {
            let (r, s) = lanes::compile(&cheaper::lanes(&g, l), &format!("cheap{level}_{l}"), "cpp", &["g++", "-O2", "-ffp-contract=off", "-shared", "-fPIC", "-w", "-mavx2", "-mfma", if l == 8 { "-mavx512f" } else { "-mavx2" }]);
            let _ = s;
            v.push((format!("step {level}, {l} lanes"), r));
        }
    }
    let run = |r: lanes::Rows, o: &mut [f64]| unsafe { r(us.as_ptr(), o.as_mut_ptr(), n as i64, 3, n as i64 - 3, h, eps, p.damping.kappa1, p.damping.kappa2, eta, nr::CHI_FLOOR) };
    let inside: Vec<usize> = (0..np).filter(|q| [q / (n * n), q / n % n, q % n].iter().all(|&i| i >= 3 && i < n - 3)).collect();
    // the error in units of the last digit of the field's typical size (rms over the box)
    let size: Vec<f64> = (0..F).map(|f| (inside.iter().map(|q| exact[f * np + q].powi(2)).sum::<f64>() / inside.len() as f64).sqrt()).collect();
    let error = |o: &[f64]| (0..F).map(|f| (inside.iter().map(|q| (o[f * np + q] - exact[f * np + q]).powi(2)).sum::<f64>() / inside.len() as f64).sqrt() / size[f] / f64::EPSILON).fold((0.0, 0.0f64), |(s, m), x| (s + x / F as f64, m.max(x)));
    let bad = |o: &[f64]| (0..F).map(|f| inside.iter().filter(|&&q| o[f * np + q].to_bits() != lib[f * np + q].to_bits()).count()).sum::<usize>();
    let (m, w) = error(&lib);
    println!("library: rms error against 80-bit numbers, in units of 2^-52 of the field's size: mean over the fields {m:.2}, worst field {w:.2}");
    let mut o = vec![0.0; F * np];
    let mut times = vec![Vec::new(); v.len()];
    for (name, r) in &v { run(*r, &mut o); let (m, w) = error(&o); println!("  {name}: {} of {} values differ from the library; error mean {m:.2}, worst {w:.2}", bad(&o), F * inside.len()); }
    for _ in 0..11 { for (k, (_, r)) in v.iter().enumerate() { let t0 = lanes::cpu_time(); run(*r, &mut o); times[k].push((lanes::cpu_time() - t0) / inside.len() as f64 * 1e9); } }
    println!("processor time per interior point, one thread, n = {n}, ns: smallest, median, largest of 11");
    for ((name, _), t) in v.iter().zip(times.iter_mut()) { t.sort_by(f64::total_cmp); println!("  {name:20} {:7.1} {:7.1} {:7.1}", t[0], t[5], t[10]); }
}
