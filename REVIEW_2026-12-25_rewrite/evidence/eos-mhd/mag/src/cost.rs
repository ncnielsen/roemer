use crate::Rng;
use numerical_relativity::hydro::eos::{Eos, GammaLaw};
use numerical_relativity::hydro::fluid3d::{Atmosphere, Metric};
/// What the magnetised functions cost where there is no field, against the unmagnetised ones (Gamma-law; one thread; alternating).
pub fn run() {
    let g = [1.2, 0.1, 0.0, 1.1, 0.05, 1.3];
    let m = Metric { g, gi: numerical_relativity::spacetime::z4c::inverse(&g), sqrtg: numerical_relativity::spacetime::z4c::det(&g).sqrt(), k: [0.01; 6], alpha: 0.8, beta: [0.05, -0.02, 0.01], dalpha: [0.01; 3], dbeta: [[0.01; 3]; 3], dg: [[0.01; 6]; 3] };
    let eos: Eos = GammaLaw { gamma: 2.0 }.into();
    let val = Atmosphere::default().valencia(&eos, 1e-12);
    let mut r = Rng(9);
    let st: Vec<([f64; 5], [f64; 5])> = (0..20000).map(|_| {
        let rho = r.l(1e-5, 1e-3);
        let q = [rho, r.r(-0.3, 0.3), r.r(-0.3, 0.3), r.r(-0.3, 0.3), 100.0 * rho * rho * r.r(1.0, 1.5)];
        (q, val.to_cons(&m, &q))
    }).collect();
    let near = |q: &[f64; 5]| [q[0] * 1.001, q[1], q[2], q[3], q[4] * 1.003];
    let zero = [0.0; 3];
    let same = st.iter().all(|(q, _)| (0..3).all(|a| { let (f, l, p) = val.flux(&m, q, a); let (f1, l1, p1) = val.flux_mhd(&m, q, &zero, a); f.iter().zip(&f1).all(|(x, y)| x == y) && l == l1 && p == p1 }));
    let mut t = [vec![], vec![], vec![], vec![]];
    let mut worst = 0.0f64;
    for _ in 0..9 {
        let time = |f: &dyn Fn() -> f64| { let s = std::time::Instant::now(); std::hint::black_box(f()); s.elapsed().as_secs_f64() * 1e9 / st.len() as f64 };
        t[0].push(time(&|| st.iter().map(|(q, _)| (0..3).map(|a| val.flux(&m, q, a).0[4]).sum::<f64>()).sum()) / 3.0);
        t[1].push(time(&|| st.iter().map(|(q, _)| (0..3).map(|a| val.flux_mhd(&m, q, &zero, a).0[4]).sum::<f64>()).sum()) / 3.0);
        t[2].push(time(&|| st.iter().map(|(q, u)| val.to_prim(&m, u, &near(q)).unwrap()[4]).sum()));
        t[3].push(time(&|| st.iter().map(|(q, u)| val.to_prim_mhd_t(&m, u, &[1e-30, 0.0, 0.0], &near(q), None).unwrap().0[4]).sum()));
    }
    for (q, u) in &st {
        worst = worst.max((val.to_prim_mhd_t(&m, u, &[1e-30, 0.0, 0.0], q, None).unwrap().0[4] / q[4] - 1.0).abs());
    }
    for v in t.iter_mut() { v.sort_by(|a, b| a.total_cmp(b)); }
    println!("ns per call (least, median, largest of 9): flux and speeds of one side: unmagnetised {:.0} {:.0} {:.0}, magnetised function with B = 0 {:.0} {:.0} {:.0}; values equal: {same}", t[0][0], t[0][4], t[0][8], t[1][0], t[1][4], t[1][8]);
    println!("   recovery: Newton on p (guess off by 0.3 %) {:.0} {:.0} {:.0}, bracketed solver of the magnetised fluid {:.0} {:.0} {:.0}; its worst relative error of p {worst:.1e}", t[2][0], t[2][4], t[2][8], t[3][0], t[3][4], t[3][8]);
}
