// P9b: the cost per point of the sGB right-hand side, its parts, the same bits with centred stencils over strides, and the cost of a refined box's band fill.
#[path = "../fast.rs"] #[allow(dead_code)] mod fast;
use numerical_relativity::analysis::sphere::interpolate;
use numerical_relativity::spacetime::gh::{data::{fields, KerrSchild}, excision::Excision, grid::{GhBoundary, GhGrid, PointDerivs, PointKernel, BAND}, tree::GhTree};
use numerical_relativity::spacetime::sgb::{equations::{system, MghParams}, grid as sg, linear::{solve, NU}};
use std::hint::black_box;
#[repr(C)] struct Ts { s: i64, n: i64 }
unsafe extern "C" { fn clock_gettime(id: i32, t: *mut Ts) -> i32; }
fn cpu() -> f64 { let mut t = Ts { s: 0, n: 0 }; unsafe { clock_gettime(3, &mut t) }; t.s as f64 + 1e-9 * t.n as f64 }
fn med(v: &mut Vec<f64>) -> (f64, f64, f64) { v.sort_by(f64::total_cmp); (v[v.len() / 2], v[0], v[v.len() - 1]) }
fn main() { rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap().install(|| { sgb(); band(); }) }
fn sgb() {
    let (n, h) = (25usize, 0.4);
    let ks = KerrSchild { mass: 1.0, spin: 0.7, position: [0.0; 3], velocity: [0.0; 3] };
    let mp = MghParams { a_tilde: 0.2, a_hat: 0.4, kappa: -1.0, rho: 0.0 };
    let ker = sg::SgbKernel { lambda: 0.05, params: mp, velocity: [0.0; 3] };
    let mut g = GhGrid::new(n, h, GhBoundary::Fixed, [0.0; 3]).with_fields(sg::flat());
    g.fill_with(|x, row| { let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt().max(0.5); let mut u = sg::fields(&ks, 0.0, x, [sg::decoupled_scalar(0.05, 1.0, r), 0.0], 0.2); u[sg::W] = sg::switch_off(r, 1.5, 1.9); row.copy_from_slice(&u) });
    g.set_shift_term(true); g.set_copy_reach(3).unwrap(); g.set_excision(Some(Excision::sphere([0.0; 3], 1.2))).unwrap();
    g.step_kernel_with(0.1, &ker, 0.1, |_, _| {});
    let fp = fast::fast_points(&g);
    let inner: Vec<usize> = (0..n * n * n).filter(|q| fp[*q]).collect();
    let np = inner.len() as f64;
    let st = [(n * n * sg::NF) as isize, (n * sg::NF) as isize, sg::NF as isize];
    let (i12h, i12h2) = (1.0 / (12.0 * h), 1.0 / (12.0 * h * h));
    // the same bits from the centred stencils
    let mut diff = 0;
    let quick = |q: usize| -> PointDerivs { let (mut d1, mut d2) = ([[0.0; 27]; 3], [[0.0; 11]; 6]); fast::centred::<27, 11>(g.raw(), (q * 27) as isize, st, i12h, i12h2, &mut d1, &mut d2);
        let mut d = PointDerivs { d1: [[0.0; 32]; 3], d2: [[0.0; 12]; 6] }; for a in 0..3 { d.d1[a][..27].copy_from_slice(&d1[a]); } for a in 0..6 { d.d2[a][..11].copy_from_slice(&d2[a]); } d };
    let kernel: &dyn PointKernel = black_box(&ker);
    for &q in &inner { let d = g.point_derivs(q / (n * n), (q / n) % n, q % n, 11); let e = quick(q); let (mut a, mut b) = ([0.0; 27], [0.0; 27]); kernel.rhs(&g.raw()[q * 27..q * 27 + 27], &d, &mut a); kernel.rhs(&g.raw()[q * 27..q * 27 + 27], &e, &mut b); diff += a.iter().zip(&b).filter(|(x, y)| x.to_bits() != y.to_bits()).count(); }
    println!("sGB, {n}^3, {} points with centred stencils: {diff} of {} right-hand sides differ in their bits with the centred stencils over strides", inner.len(), 27 * inner.len());
    let names = ["whole right-hand side as shipped (per centred point)", "point_derivs as shipped", "centred derivatives, fast", "kernel (jet + system + solve)", "  jet", "  system (the 11 x 11 matrix)", "  solve"];
    let mut t: Vec<Vec<f64>> = vec![vec![]; names.len()];
    for _ in 0..7 {
        let mut k = 0; let mut m = |f: &mut dyn FnMut()| { let c = cpu(); f(); t[k].push((cpu() - c) / np * 1e9); k += 1; };
        m(&mut || { black_box(g.rhs_kernel(kernel, 0.1)); });
        let mut ds = Vec::with_capacity(inner.len());
        m(&mut || for &q in &inner { ds.push(g.point_derivs(q / (n * n), (q / n) % n, q % n, 11)); });
        m(&mut || for &q in &inner { black_box(quick(q)); });
        let mut o = [0.0; 27];
        m(&mut || for (d, &q) in ds.iter().zip(&inner) { kernel.rhs(&g.raw()[q * 27..q * 27 + 27], d, &mut o); black_box(&o); });
        let mut js = Vec::with_capacity(inner.len());
        m(&mut || for (d, &q) in ds.iter().zip(&inner) { js.push(ker.jet(&g.raw()[q * 27..q * 27 + 27], d)); });
        let mut ss = Vec::with_capacity(inner.len());
        m(&mut || for j in &js { ss.push(system(j, 0.05, 0.0, &mp)); });
        m(&mut || for s in &mut ss { let mut r = [0.0; NU]; for k in 0..NU { r[k] = -s.source[k]; } black_box(solve(&mut s.matrix, &mut r)); });
    }
    println!("CPU time per point in ns, one thread, 7 interleaved repeats: median (least - most)");
    for (s, v) in names.iter().zip(&mut t) { let (a, b, c) = med(v); println!("  {s:55} {a:9.0}  ({b:.0} - {c:.0})"); }
}
/// The band of a refined box from its parent: as shipped (weights and three interpolations per field) against the same sums with the weights made once per point.
fn band() {
    const NF: usize = 24;
    let (n, h0) = (33usize, 0.8);
    let ks = KerrSchild { mass: 1.0, spin: 0.7, position: [0.0; 3], velocity: [0.0; 3] };
    let mut p = GhGrid::new(n, h0, GhBoundary::Fixed, [0.0; 3]); p.fill(|x| fields(&ks, 0.0, x));
    let old = p.raw().to_vec(); let new: Vec<f64> = old.iter().map(|v| v * 1.001).collect(); let older: Vec<f64> = old.iter().map(|v| v * 0.999).collect();
    let mut c1 = GhGrid::new(n, 0.5 * h0, GhBoundary::Fixed, [0.0; 3]); let mut c2 = c1.clone();
    let edge = |i: usize| i < BAND || i >= n - BAND;
    let pts: Vec<usize> = (0..n * n * n).filter(|q| edge(q / (n * n)) || edge((q / n) % n) || edge(q % n)).collect();
    // interpolate()'s sums with the weights once per point, all fields of a stencil point together
    let lag = |x: f64| -> (usize, [f64; 4]) { let s = x / h0 + 0.5 * (n as f64 - 1.0); let i = s.floor(); let _ = i; let mut i0 = s.floor(); if i0 > (n - 3) as f64 { i0 = (n - 3) as f64; } if i0 < 1.0 { i0 = 1.0; } let t = s - i0; (i0 as usize - 1, [-t * (t - 1.0) * (t - 2.0) / 6.0, (t * t - 1.0) * (t - 2.0) / 2.0, -t * (t + 1.0) * (t - 2.0) / 2.0, t * (t * t - 1.0) / 6.0]) };
    let s = 0.25; let (wo, w0, w1) = (0.5 * s * (s - 1.0), 1.0 - s * s, 0.5 * s * (s + 1.0));
    let quick = |g: &mut GhGrid| for &q in &pts {
        let x = g.point(q / (n * n), (q / n) % n, q % n); let w = [lag(x[0]), lag(x[1]), lag(x[2])];
        let mut v = [0.0; NF];
        for (state, wt) in [(&old, w0), (&new, w1), (&older, wo)] {
            let mut sum = [0.0; NF];
            for a in 0..4 { let mut sy = [0.0; NF]; for b in 0..4 { let mut sz = [0.0; NF]; for c in 0..4 { let k = (((w[0].0 + a) * n + w[1].0 + b) * n + w[2].0 + c) * NF; let r: &[f64; NF] = state[k..k + NF].try_into().unwrap(); for f in 0..NF { sz[f] += w[2].1[c] * r[f]; } } for f in 0..NF { sy[f] += w[1].1[b] * sz[f]; } } for f in 0..NF { sum[f] += w[0].1[a] * sy[f]; } }
            for f in 0..NF { v[f] += wt * sum[f]; }
        }
        g.raw_mut()[q * NF..q * NF + NF].copy_from_slice(&v);
    };
    let (mut ta, mut tb) = (vec![], vec![]);
    for _ in 0..7 { let c = cpu(); GhTree::fill_band(&mut c1, (&old, &new, Some(&older), 0.0, 0.5, n, h0, [0.0; 3]), s); ta.push(cpu() - c); let c = cpu(); quick(&mut c2); tb.push(cpu() - c); }
    let e = pts.iter().flat_map(|q| q * NF..q * NF + NF).map(|i| (c1.raw()[i] - c2.raw()[i]).abs()).fold(0.0, f64::max);
    let _ = interpolate(&old, n, h0, NF, 0, [0.1, 0.0, 0.0]);
    let evolved = (n - 6).pow(3) as f64;
    let (a, b) = (med(&mut ta), med(&mut tb));
    println!("band of a refined {n}^3 box ({} points, {} evolved): one fill as shipped {:.0} ms ({:.0} - {:.0}) = {:.0} ns per evolved point; weights once per point {:.1} ms ({:.1} - {:.1}) = {:.0} ns; largest difference {e:.0e}", pts.len(), evolved, a.0 * 1e3, a.1 * 1e3, a.2 * 1e3, a.0 / evolved * 1e9, b.0 * 1e3, b.1 * 1e3, b.2 * 1e3, b.0 / evolved * 1e9);
}
