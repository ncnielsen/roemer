//! Cost per point of the processor's right-hand side, and of the same operations on lanes (same bits).
mod lanes;
mod lanes_rhs;
use lanes::*;
use numerical_relativity::spacetime::z4c::*;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
const F: usize = Z4C_FIELDS;
const B: usize = 3;
#[repr(C)] struct Ts { s: i64, n: i64 }
unsafe extern "C" { fn clock_gettime(id: i32, t: *mut Ts) -> i32; }
/// processor time of the whole process in seconds (other programs on the machine do not count)
fn cpu() -> f64 { let mut t = Ts { s: 0, n: 0 }; unsafe { clock_gettime(2, &mut t); } t.s as f64 + 1e-9 * t.n as f64 }

/// The interior right-hand side on field-major data `soa[f*n^3 + p]`, W points of z at a time (operations of z4c_grid.rs).
#[inline(always)]
fn soa_rhs<const W: usize>(soa: &[f64], out: &mut [f64], n: usize, h: f64, p: &Z4cParams, eps: f64) {
    let n3 = n * n * n;
    let sa = [n * n, n, 1usize];
    let h2 = h * h;
    let scale = eps / (64.0 * h) * 1.0;
    let m = Matter::<W> { rho: V::ZERO, s_i: [V::ZERO; 3], s_ij: [V::ZERO; 6], s: V::ZERO };
    for ix in B..n - B { for iy in B..n - B {
        let mut iz = B;
        while iz < n - B {
            let start = iz.min(n - B - W); // the last group overlaps the one before
            let c = (ix * n + iy) * n + start;
            let at = |f: usize, a: usize, k: isize| -> V<W> { V::load(&soa[((f * n3 + c) as isize + k * sa[a] as isize) as usize..]) };
            let d1 = |f: usize, a: usize| (-at(f, a, 2) + 8.0 * at(f, a, 1) - 8.0 * at(f, a, -1) + at(f, a, -2)) / (12.0 * h);
            let d2 = |f: usize, a: usize, b: usize| -> V<W> {
                if a == b { return (-at(f, a, 2) + 16.0 * at(f, a, 1) - 30.0 * at(f, a, 0) + 16.0 * at(f, a, -1) - at(f, a, -2)) / (12.0 * h2); }
                let w = [1.0, -8.0, 0.0, 8.0, -1.0];
                let mut s = V::<W>::ZERO;
                let b0 = (f * n3 + c) as isize;
                for i in [0usize, 1, 3, 4] { for j in [0usize, 1, 3, 4] {
                    s += w[i] * w[j] * V::<W>::load(&soa[(b0 + (i as isize - 2) * sa[a] as isize + (j as isize - 2) * sa[b] as isize) as usize..]);
                } }
                s / (144.0 * h2)
            };
            let mut u = [V::<W>::ZERO; F];
            for f in 0..F { u[f] = at(f, 2, 0); }
            let mut d = Derivs::<W>::ZERO;
            for k in 0..3 {
                d.dchi[k] = d1(Z_CHI, k); d.dkhat[k] = d1(Z_KHAT, k); d.dtheta[k] = d1(Z_THETA, k); d.dalpha[k] = d1(Z_ALPHA, k);
                for q in 0..6 { d.dgt[k][q] = d1(Z_GT + q, k); }
                for i in 0..3 { d.dgam[k][i] = d1(Z_GAM + i, k); d.dbeta[k][i] = d1(Z_BETA + i, k); }
                for l in k..3 {
                    let v = d2(Z_CHI, k, l); d.ddchi[k * 3 + l] = v; d.ddchi[l * 3 + k] = v;
                    let v = d2(Z_ALPHA, k, l); d.ddalpha[k * 3 + l] = v; d.ddalpha[l * 3 + k] = v;
                    for q in 0..6 { let v = d2(Z_GT + q, k, l); d.ddgt[k * 3 + l][q] = v; d.ddgt[l * 3 + k][q] = v; }
                    for i in 0..3 { let v = d2(Z_BETA + i, k, l); d.ddbeta[k * 3 + l][i] = v; d.ddbeta[l * 3 + k][i] = v; }
                }
            }
            let beta = [u[Z_BETA], u[Z_BETA + 1], u[Z_BETA + 2]];
            let mut any = [false; W];
            for q in 0..W { any[q] = beta.iter().any(|b| b.0[q] != 0.0); }
            let mut adv = [V::<W>::ZERO; F];
            if any.iter().any(|x| *x) {
                let start: f64 = ([] as [f64; 0]).iter().copied().sum::<f64>();
                for f in 0..F {
                    let mut s = V::<W>::splat(start);
                    for k in 0..3 {
                        let (m3, m2, m1, z0, p1, p2, p3) = (at(f, k, -3), at(f, k, -2), at(f, k, -1), u[f], at(f, k, 1), at(f, k, 2), at(f, k, 3));
                        let up = (-3.0 * m1 - 10.0 * z0 + 18.0 * p1 - 6.0 * p2 + p3) / (12.0 * h);
                        let dn = -(-3.0 * p1 - 10.0 * z0 + 18.0 * m1 - 6.0 * m2 + m3) / (12.0 * h);
                        let mut g = up;
                        for q in 0..W { if !(beta[k].0[q] >= 0.0) { g.0[q] = dn.0[q]; } }
                        s += beta[k] * g;
                    }
                    for q in 0..W { if any[q] { adv[f].0[q] = s.0[q]; } }
                }
            }
            let mut r = lanes_rhs::z4c_rhs_with_floor::<W>(&u, &d, &adv, &m, p, CHI_FLOOR);
            if eps != 0.0 {
                for f in 0..F {
                    let mut s = V::<W>::ZERO;
                    for a in 0..3 { s += at(f, a, 3) - 6.0 * at(f, a, 2) + 15.0 * at(f, a, 1) - 20.0 * u[f] + 15.0 * at(f, a, -1) - 6.0 * at(f, a, -2) + at(f, a, -3); }
                    r[f] += scale * s;
                }
            }
            for f in 0..F { out[f * n3 + c..f * n3 + c + W].copy_from_slice(&r[f].0); }
            iz = start + W;
        }
    } }
}
#[target_feature(enable = "avx2")] unsafe fn avx2_4(s: &[f64], o: &mut [f64], n: usize, h: f64, p: &Z4cParams, e: f64) { soa_rhs::<4>(s, o, n, h, p, e) }
#[target_feature(enable = "avx512f")] unsafe fn avx512_8(s: &[f64], o: &mut [f64], n: usize, h: f64, p: &Z4cParams, e: f64) { soa_rhs::<8>(s, o, n, h, p, e) }
#[inline(never)] fn base_1(s: &[f64], o: &mut [f64], n: usize, h: f64, p: &Z4cParams, e: f64) { soa_rhs::<1>(s, o, n, h, p, e) }
#[inline(never)] fn base_2(s: &[f64], o: &mut [f64], n: usize, h: f64, p: &Z4cParams, e: f64) { soa_rhs::<2>(s, o, n, h, p, e) }

/// As `soa_rhs`, but every stencil value along an axis is read once and used for the first and second derivative, the advection and
/// the dissipation. `nested`: mixed derivatives as a difference of a difference (other rounding than the code) from buffered planes.
#[inline(always)]
fn once_rhs<const W: usize>(soa: &[f64], out: &mut [f64], n: usize, h: f64, p: &Z4cParams, eps: f64, buf: Option<&mut Vec<f64>>) {
    let n3 = n * n * n;
    let sa = [n * n, n, 1usize];
    let h2 = h * h;
    let scale = eps / (64.0 * h) * 1.0;
    let start0: f64 = ([] as [f64; 0]).iter().copied().sum::<f64>();
    let m = Matter::<W> { rho: V::ZERO, s_i: [V::ZERO; 3], s_ij: [V::ZERO; 6], s: V::ZERO };
    const SECOND: [usize; 11] = [Z_CHI, 1, 2, 3, 4, 5, 6, Z_ALPHA, 19, 20, 21];
    let nested = buf.is_some();
    let mut none = Vec::new();
    let buf = buf.unwrap_or(&mut none);
    let nn = n * n;
    if nested { buf.resize(2 * 11 * nn, 0.0); }
    let c1 = 1.0 / (12.0 * h);
    for ix in B..n - B {
        if nested {
            // D_x u and D_y u of the eleven fields on the plane ix
            for (q, &f) in SECOND.iter().enumerate() {
                for iy in 1..n - 1 {
                    let mut iz = 1;
                    while iz < n - 1 {
                        let z = iz.min(n - 1 - W);
                        let c = f * n3 + (ix * n + iy) * n + z;
                        let l = |o: usize| V::<W>::load(&soa[o..]);
                        let dx = (l(c - 2 * nn) - l(c + 2 * nn) + 8.0 * (l(c + nn) - l(c - nn))) * c1;
                        buf[q * nn + iy * n + z..][..W].copy_from_slice(&dx.0);
                        if iy >= 2 && iy < n - 2 {
                            let dy = (l(c - 2 * n) - l(c + 2 * n) + 8.0 * (l(c + n) - l(c - n))) * c1;
                            buf[(11 + q) * nn + iy * n + z..][..W].copy_from_slice(&dy.0);
                        }
                        iz = z + W;
                    }
                }
            }
        }
        for iy in B..n - B {
        let mut iz = B;
        while iz < n - B {
            let start = iz.min(n - B - W);
            let c = (ix * n + iy) * n + start;
            let mut u = [V::<W>::ZERO; F];
            for f in 0..F { u[f] = V::load(&soa[f * n3 + c..]); }
            let beta = [u[Z_BETA], u[Z_BETA + 1], u[Z_BETA + 2]];
            let mut any = [false; W];
            for q in 0..W { any[q] = beta.iter().any(|b| b.0[q] != 0.0); }
            let some = any.iter().any(|x| *x);
            let (mut g1, mut g2, mut adv, mut ko) = ([[V::<W>::ZERO; 3]; F], [[V::<W>::ZERO; 3]; F], [V::<W>::ZERO; F], [V::<W>::ZERO; F]);
            for f in 0..F {
                let second = f <= 6 || f >= Z_ALPHA;
                let mut s = V::<W>::splat(start0);
                for a in 0..3 {
                    let o = f * n3 + c;
                    let l = |k: usize| V::<W>::load(&soa[k..]);
                    let (m3, m2, m1, z0, p1, p2, p3) = (l(o - 3 * sa[a]), l(o - 2 * sa[a]), l(o - sa[a]), u[f], l(o + sa[a]), l(o + 2 * sa[a]), l(o + 3 * sa[a]));
                    g1[f][a] = (-p2 + 8.0 * p1 - 8.0 * m1 + m2) / (12.0 * h);
                    if second { g2[f][a] = (-p2 + 16.0 * p1 - 30.0 * z0 + 16.0 * m1 - m2) / (12.0 * h2); }
                    if some {
                        let up = (-3.0 * m1 - 10.0 * z0 + 18.0 * p1 - 6.0 * p2 + p3) / (12.0 * h);
                        let dn = -(-3.0 * p1 - 10.0 * z0 + 18.0 * m1 - 6.0 * m2 + m3) / (12.0 * h);
                        let mut g = up;
                        for q in 0..W { if !(beta[a].0[q] >= 0.0) { g.0[q] = dn.0[q]; } }
                        s += beta[a] * g;
                    }
                    ko[f] += p3 - 6.0 * p2 + 15.0 * p1 - 20.0 * z0 + 15.0 * m1 - 6.0 * m2 + m3;
                }
                if some { for q in 0..W { if any[q] { adv[f].0[q] = s.0[q]; } } }
            }
            let mixed = |f: usize, a: usize, b: usize| -> V<W> {
                let w = [1.0, -8.0, 0.0, 8.0, -1.0];
                if nested {
                    // (x,y): D_y of D_x; (x,z): D_z of D_x; (y,z): D_z of D_y
                    let q = SECOND.iter().position(|&g| g == f).unwrap();
                    let o = (if a == 0 { q } else { 11 + q }) * nn + iy * n + start;
                    let st = if b == 1 { n } else { 1 };
                    let l = |k: usize| V::<W>::load(&buf[k..]);
                    return (l(o - 2 * st) - l(o + 2 * st) + 8.0 * (l(o + st) - l(o - st))) * c1;
                }
                let mut s = V::<W>::ZERO;
                let b0 = (f * n3 + c) as isize;
                for i in [0usize, 1, 3, 4] { for j in [0usize, 1, 3, 4] {
                    s += w[i] * w[j] * V::<W>::load(&soa[(b0 + (i as isize - 2) * sa[a] as isize + (j as isize - 2) * sa[b] as isize) as usize..]);
                } }
                s / (144.0 * h2)
            };
            let mut d = Derivs::<W>::ZERO;
            for k in 0..3 {
                d.dchi[k] = g1[Z_CHI][k]; d.dkhat[k] = g1[Z_KHAT][k]; d.dtheta[k] = g1[Z_THETA][k]; d.dalpha[k] = g1[Z_ALPHA][k];
                for q in 0..6 { d.dgt[k][q] = g1[Z_GT + q][k]; }
                for i in 0..3 { d.dgam[k][i] = g1[Z_GAM + i][k]; d.dbeta[k][i] = g1[Z_BETA + i][k]; }
                for l in k..3 {
                    let v2 = |f: usize| if k == l { g2[f][k] } else { mixed(f, k, l) };
                    let v = v2(Z_CHI); d.ddchi[k * 3 + l] = v; d.ddchi[l * 3 + k] = v;
                    let v = v2(Z_ALPHA); d.ddalpha[k * 3 + l] = v; d.ddalpha[l * 3 + k] = v;
                    for q in 0..6 { let v = v2(Z_GT + q); d.ddgt[k * 3 + l][q] = v; d.ddgt[l * 3 + k][q] = v; }
                    for i in 0..3 { let v = v2(Z_BETA + i); d.ddbeta[k * 3 + l][i] = v; d.ddbeta[l * 3 + k][i] = v; }
                }
            }
            let mut r = lanes_rhs::z4c_rhs_with_floor::<W>(&u, &d, &adv, &m, p, CHI_FLOOR);
            if eps != 0.0 { for f in 0..F { r[f] += scale * ko[f]; } }
            for f in 0..F { out[f * n3 + c..f * n3 + c + W].copy_from_slice(&r[f].0); }
            iz = start + W;
        }
    } }
}
#[inline(never)] fn once_1(s: &[f64], o: &mut [f64], n: usize, h: f64, p: &Z4cParams, e: f64) { once_rhs::<1>(s, o, n, h, p, e, None) }
#[target_feature(enable = "avx2")] unsafe fn once_4(s: &[f64], o: &mut [f64], n: usize, h: f64, p: &Z4cParams, e: f64) { once_rhs::<4>(s, o, n, h, p, e, None) }
#[target_feature(enable = "avx2")] unsafe fn nested_4(s: &[f64], o: &mut [f64], n: usize, h: f64, p: &Z4cParams, e: f64, b: &mut Vec<f64>) { once_rhs::<4>(s, o, n, h, p, e, Some(b)) }
#[inline(never)] fn nested_1(s: &[f64], o: &mut [f64], n: usize, h: f64, p: &Z4cParams, e: f64, b: &mut Vec<f64>) { once_rhs::<1>(s, o, n, h, p, e, Some(b)) }

fn grid(n: usize, h: f64, shift: bool) -> Z4cGrid {
    let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    let s = if shift { 0.1 } else { 0.0 };
    g.fill_from_adm(|x| {
        let w = |a: f64, b: f64, c: f64| (a * x[0] + b * x[1] + c * x[2]).sin();
        ([1.0 + 0.1 * w(0.3, 0.1, 0.2), 0.03 * w(0.2, 0.4, 0.1), 0.02 * w(0.1, 0.3, 0.5), 1.1 + 0.1 * w(0.5, 0.2, 0.1), 0.02 * w(0.3, 0.3, 0.2), 0.9 + 0.1 * w(0.1, 0.1, 0.6)],
         [0.03 * w(0.4, 0.1, 0.2), 0.01 * w(0.2, 0.2, 0.1), 0.02 * w(0.1, 0.5, 0.3), 0.03 * w(0.3, 0.2, 0.2), 0.01 * w(0.1, 0.4, 0.4), 0.02 * w(0.2, 0.6, 0.1)],
         0.8 + 0.1 * w(0.2, 0.3, 0.1), [s * w(0.1, 0.4, 0.2), s * w(0.4, 0.2, 0.1), s * w(0.3, 0.2, 0.3)])
    });
    let st = g.fields_per_point();
    for (i, v) in g.raw_mut().iter_mut().enumerate() { if i % st == Z_THETA { *v = 1e-3 * ((i / st) as f64 * 0.01).sin(); } }
    g
}
fn stats(name: &str, mut t: Vec<f64>, per: f64) { t.sort_by(f64::total_cmp); let k = 1e9 / per; println!("{name:66} {:8.0} ns/point (fastest {:.0}, slowest {:.0})", t[t.len() / 2] * k, t[0] * k, t[t.len() - 1] * k); }

fn main() {
    let n: usize = std::env::args().nth(1).map_or(33, |s| s.parse().unwrap());
    let reps: usize = std::env::args().nth(2).map_or(7, |s| s.parse().unwrap());
    rayon::ThreadPoolBuilder::new().num_threads(1).build_global().unwrap();
    let h = 0.2;
    let g = grid(n, h, true);
    let g0 = grid(n, h, false);
    let inner = ((n - 2 * B) as f64).powi(3);
    let p = Z4cParams::default();
    let cc = p.with_formulation(Formulation::Ccz4);
    let n3 = n * n * n;
    let soa: Vec<f64> = (0..F).flat_map(|f| g.raw().chunks(F).map(move |c| c[f]).collect::<Vec<_>>()).collect();
    // the pointwise functions alone, on 512 stored points
    let (us, ds, ads): (Vec<[f64; F]>, Vec<Z4cDerivs>, Vec<[f64; F]>) = {
        let mut a = (Vec::new(), Vec::new(), Vec::new());
        let mut s = 0.37f64;
        for q in 0..512 {
            let mut u = [0.0; F]; u.copy_from_slice(&g.raw()[(n3 / 3 + q) * F..(n3 / 3 + q + 1) * F]);
            let mut r = || { s = (s * 3.9) * (1.0 - s); 0.1 * (s - 0.5) };
            let mut d = Z4cDerivs::default();
            for k in 0..3 { d.dchi[k] = r(); d.dkhat[k] = r(); d.dtheta[k] = r(); d.dalpha[k] = r(); for c in 0..6 { d.dgt[k][c] = r(); } for c in 0..3 { d.dgam[k][c] = r(); d.dbeta[k][c] = r(); } }
            for k in 0..9 { d.ddchi[k] = r(); d.ddalpha[k] = r(); for c in 0..6 { d.ddgt[k][c] = r(); } for c in 0..3 { d.ddbeta[k][c] = r(); } }
            a.0.push(u); a.1.push(d); a.2.push([0.01; F]);
        }
        a
    };
    let m = Z4cMatter::default();
    let mut t: Vec<Vec<f64>> = vec![Vec::new(); 18];
    let mut out = vec![vec![0.0; F * n3]; 8];
    let mut buf = Vec::new();
    let mut sink = 0.0;
    let mut code = Vec::new();
    for _ in 0..reps {
        let mut time = |i: usize, f: &mut dyn FnMut()| { let a = cpu(); f(); t[i].push(cpu() - a); };
        time(0, &mut || { code = g.rhs(&p, 0.1); });
        time(1, &mut || { sink += g.rhs(&cc, 0.1)[1000]; });
        time(2, &mut || { sink += g.rhs(&p, 0.0)[1000]; });
        time(3, &mut || { sink += g0.rhs(&p, 0.0)[1000]; });
        time(4, &mut || { for r in 0..20 { for q in 0..512 { sink += z4c_rhs(&us[q], &ds[q], &ads[(q + r) % 512], &m, &p)[8]; } } });
        time(5, &mut || { for r in 0..20 { for q in 0..512 { sink += z4c_rhs(&us[q], &ds[q], &ads[(q + r) % 512], &m, &cc)[8]; } } });
        time(6, &mut || base_1(&soa, &mut out[0], n, h, &p, 0.1));
        time(7, &mut || base_2(&soa, &mut out[1], n, h, &p, 0.1));
        if is_x86_feature_detected!("avx2") { time(8, &mut || unsafe { avx2_4(&soa, &mut out[2], n, h, &p, 0.1) }); }
        if is_x86_feature_detected!("avx512f") { time(9, &mut || unsafe { avx512_8(&soa, &mut out[3], n, h, &p, 0.1) }); }
        time(13, &mut || once_1(&soa, &mut out[4], n, h, &p, 0.1));
        time(14, &mut || unsafe { once_4(&soa, &mut out[5], n, h, &p, 0.1) });
        time(15, &mut || nested_1(&soa, &mut out[6], n, h, &p, 0.1, &mut buf));
        time(16, &mut || unsafe { nested_4(&soa, &mut out[7], n, h, &p, 0.1, &mut buf) });
        let mut g2 = g.clone();
        time(10, &mut || g2.step_rk4(0.01, &p, 0.1));
        time(11, &mut || { let v = vec![0.0f64; F * n3]; let mut v = std::hint::black_box(v); v.iter_mut().step_by(512).for_each(|x| *x = 1.0); sink += v[512]; });
        time(12, &mut || { let mut a = g.raw().to_vec(); let k = &code; for _ in 0..4 { a.iter_mut().zip(g.raw()).zip(k).for_each(|((s, y), k)| *s = y + 0.005 * k); std::hint::black_box(&mut a); } sink += a[7]; });
    }
    println!("n = {n}, {inner} interior points of {n3}, one thread, processor time, median of {reps} interleaved repetitions");
    stats("Z4cGrid::rhs, Z4c, dissipation, shift", t[0].clone(), inner);
    stats("Z4cGrid::rhs, CCZ4, dissipation, shift", t[1].clone(), inner);
    stats("Z4cGrid::rhs, Z4c, no dissipation, shift", t[2].clone(), inner);
    stats("Z4cGrid::rhs, Z4c, no dissipation, no shift", t[3].clone(), inner);
    stats("z4c_rhs alone (derivatives given), Z4c", t[4].clone(), 20.0 * 512.0);
    stats("z4c_rhs alone (derivatives given), CCZ4", t[5].clone(), 20.0 * 512.0);
    stats("same operations, field-major, lanes of 1 (baseline build)", t[6].clone(), inner);
    stats("same operations, field-major, lanes of 2 (baseline build)", t[7].clone(), inner);
    if !t[8].is_empty() { stats("same operations, field-major, lanes of 4 (AVX2, no FMA)", t[8].clone(), inner); }
    if !t[9].is_empty() { stats("same operations, field-major, lanes of 8 (AVX-512)", t[9].clone(), inner); }
    stats("each stencil value read once, lanes of 1 (baseline)", t[13].clone(), inner);
    stats("each stencil value read once, lanes of 4 (AVX2)", t[14].clone(), inner);
    stats("same + mixed derivatives nested, lanes of 1 (other rounding)", t[15].clone(), inner);
    stats("same + mixed derivatives nested, lanes of 4 (other rounding)", t[16].clone(), inner);
    stats("step_rk4 / 4 (per interior point and stage)", t[10].clone(), 4.0 * inner);
    stats("allocating one state and touching its pages", t[11].clone(), n3 as f64);
    stats("one copy of the state and four update loops", t[12].clone(), n3 as f64);
    for (i, w) in [(0, "lanes of 1"), (1, "lanes of 2"), (2, "lanes of 4"), (3, "lanes of 8"), (4, "read once, lanes of 1"), (5, "read once, lanes of 4"), (6, "nested mixed, lanes of 1"), (7, "nested mixed, lanes of 4")] {
        let (mut diff, mut cmp, mut rel) = (0usize, 0usize, 0.0f64);
        for ix in B..n - B { for iy in B..n - B { for iz in B..n - B { let c = (ix * n + iy) * n + iz; for f in 0..F { cmp += 1; diff += (out[i][f * n3 + c].to_bits() != code[c * F + f].to_bits()) as usize; rel = rel.max((out[i][f * n3 + c] - code[c * F + f]).abs()); } } } }
        println!("{w}: {diff} of {cmp} values differ from Z4cGrid::rhs in any bit, largest difference {rel:.1e}");
    }
    std::hint::black_box(sink);
}
