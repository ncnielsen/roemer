// P9: the cost per point of the GH right-hand side as shipped, and of the same operations without the indirections.
mod fast;
use numerical_relativity::spacetime::gh::{data::{fields, KerrSchild}, equations as eq, equations::GhParams, excision::Excision, grid::{GhBoundary, GhGrid, GhKernel, PointKernel, BAND}};
use std::hint::black_box;
#[repr(C)] struct Ts { s: i64, n: i64 }
unsafe extern "C" { fn clock_gettime(id: i32, t: *mut Ts) -> i32; }
/// CPU time of this thread (the machine is shared; the wall clock would count the others).
fn cpu() -> f64 { let mut t = Ts { s: 0, n: 0 }; unsafe { clock_gettime(3, &mut t) }; t.s as f64 + 1e-9 * t.n as f64 }
fn main() {
    let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
    pool.install(run);
}
fn med(v: &mut Vec<f64>) -> (f64, f64, f64) { v.sort_by(f64::total_cmp); (v[v.len() / 2], v[0], v[v.len() - 1]) }
fn run() {
    let (n, h) = (33usize, 0.4);
    let ks = KerrSchild { mass: 1.0, spin: 0.7, position: [0.0; 3], velocity: [0.0; 3] };
    let p = GhParams { gamma0: 1.0, ..Default::default() };
    let mut g = GhGrid::new(n, h, GhBoundary::Radiative, [0.0; 3]);
    g.fill(|x| fields(&ks, 0.0, x));
    g.set_shift_term(true); g.set_copy_reach(3).unwrap();
    g.set_excision(Some(Excision::sphere([0.0; 3], 1.5))).unwrap();
    // two steps, so that no symmetry of the data hides a difference
    for _ in 0..2 { g.step_rk4(0.1, &p, 0.1); }
    let fp = fast::fast_points(&g);
    let inner: Vec<usize> = (0..n * n * n).filter(|q| { let i = [q / (n * n), (q / n) % n, q % n]; i.iter().all(|&c| c >= BAND && c < n - BAND) && g.active(*q) }).collect();
    println!("grid {n}^3: {} evolved points, {} of them with centred stencils throughout, {} copies", inner.len(), fp.iter().filter(|b| **b).count(), g.copy_list().len());
    let a = g.rhs(&p, 0.1);
    let mut b = vec![0.0; a.len()];
    fast::rhs_into(&g, &fp, &p, 0.1, &mut b);
    let diff = a.iter().zip(&b).filter(|(x, y)| x.to_bits() != y.to_bits()).count();
    println!("right-hand side: {diff} of {} values differ in their bits", a.len());
    let (mut g1, mut g2) = (g.clone(), g.clone());
    let mut w = fast::Work::new(&g2);
    for _ in 0..3 { g1.step_rk4(0.1, &p, 0.1); fast::step(&mut g2, &mut w, &fp, 0.1, &p, 0.1, |_, _| {}); }
    println!("three RK4 steps: {} values differ in their bits", g1.raw().iter().zip(g2.raw()).filter(|(x, y)| x.to_bits() != y.to_bits()).count());
    let np = inner.len() as f64;
    let mut t: Vec<(&str, Vec<f64>)> = ["rhs as shipped", "rhs fast", "point_derivs", "PointDerivs->GhDerivs copy", "rhs_point (dyn kernel, incl. copy)", "centred derivatives, fast", "RK4 step as shipped", "RK4 step fast", "radiative band as shipped", "radiative band fast"].into_iter().map(|s| (s, vec![])).collect();
    let st = [(n * n * 24) as isize, (n * 24) as isize, 24];
    let ghk = GhKernel(&p); let kernel: &dyn PointKernel = black_box(&ghk);
    for _ in 0..9 {
        let mut k = 0;
        let mut m = |t: &mut Vec<(&str, Vec<f64>)>, f: &mut dyn FnMut()| { let c = cpu(); f(); t[k].1.push((cpu() - c) / np * 1e9); k += 1; };
        m(&mut t, &mut || { black_box(g.rhs(&p, 0.1)); });
        m(&mut t, &mut || fast::rhs_into(&g, &fp, &p, 0.1, &mut b));
        let mut ds = Vec::with_capacity(inner.len());
        m(&mut t, &mut || for &q in &inner { ds.push(g.point_derivs(q / (n * n), (q / n) % n, q % n, 10)); });
        m(&mut t, &mut || for d in &ds { black_box(GhKernel::derivs(d)); });
        let mut o = [0.0; 24];
        m(&mut t, &mut || for (d, &q) in ds.iter().zip(&inner) { kernel.rhs(&g.raw()[q * 24..q * 24 + 24], d, &mut o); black_box(&o); });
        let (mut d1, mut d2) = ([[0.0; 24]; 3], [[0.0; 10]; 6]);
        m(&mut t, &mut || for &q in &inner { fast::centred(g.raw(), (q * 24) as isize, st, 1.0 / (12.0 * h), 1.0 / (12.0 * h * h), &mut d1, &mut d2); black_box((&d1, &d2)); });
        m(&mut t, &mut || g1.step_rk4(0.1, &p, 0.1));
        m(&mut t, &mut || fast::step(&mut g2, &mut w, &fp, 0.1, &p, 0.1, |_, _| {}));
        let _ = eq::NF;
        // the band alone: the whole right-hand side of a grid with and without it
        let mut gf = g.clone(); gf.set_boundary(GhBoundary::Fixed);
        let c = cpu(); black_box(gf.rhs(&p, 0.1)); let f0 = cpu() - c; let c = cpu(); black_box(g.rhs(&p, 0.1)); t[8].1.push((cpu() - c - f0) / np * 1e9);
        let c = cpu(); fast::band(&g, &mut b); t[9].1.push((cpu() - c) / np * 1e9);
    }
    println!("CPU time per evolved point in ns, one thread, 9 interleaved repeats: median (least - most)");
    for (s, v) in &mut t { let (a, b, c) = med(v); println!("  {s:38} {a:9.0}  ({b:.0} - {c:.0})"); }
}
