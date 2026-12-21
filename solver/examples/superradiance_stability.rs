//! Where does the Proca field round an excised hole become unstable? One box, the outer band fixed; every M the largest value of each
//! group of fields and where it sits (Kerr's r, and the availability code: L/R points to the excised region per axis).
//!
//!     superradiance_stability SPIN H POINTS R_EX DISSIPATION T_END COPY_REACH SPHERE(0|1) ONE_SIDED(0|1)
use numerical_relativity::fields::proca::ProcaField;
use numerical_relativity::fields::superradiance::{flat, initial_data, ProcaKernel, NF};
use numerical_relativity::spacetime::gh::data::KerrSchild;
use numerical_relativity::spacetime::gh::grid::GhBoundary;
use numerical_relativity::spacetime::gh::stencils::{left, right};
use numerical_relativity::spacetime::gh::tree::GhTree;
use numerical_relativity::spacetime::gh::Excision;

fn main() {
    let a: Vec<f64> = std::env::args().skip(1).map(|s| s.parse().unwrap()).collect();
    assert_eq!(a.len(), 9);
    let (spin, h, n, rex, ko, t_end) = (a[0], a[1], a[2] as usize, a[3], a[4], a[5]);
    let ks = KerrSchild { mass: 1.0, spin, position: [0.0; 3], velocity: [0.0; 3] };
    let mut t = GhTree::nested_with(n, h, 1, [0.0; 3], GhBoundary::Fixed, &flat()).unwrap();
    t.fill_with(|x, u| initial_data(&ks, 1.0, 6.25, x, u));
    let g = &mut t.levels[0][0].grid;
    g.set_copy_reach(a[6] as u32).unwrap();
    if a[8] != 0.0 {
        g.set_copy_rhs(false).unwrap();
    }
    g.set_excision(Some(if a[7] != 0.0 { Excision::sphere([0.0; 3], rex) } else { Excision::spheroid([0.0; 3], rex, spin) })).unwrap();
    let k = ProcaKernel(ProcaField::new(0.4, 1.0));
    let dt = 0.25 * h;
    let every = (1.0 / dt).round() as usize;
    for s in 1..=(t_end / dt).round() as usize {
        g.step_kernel_with(dt, &k, ko, |_, _| {});
        if s % every != 0 {
            continue;
        }
        print!("t {:5.1}", s as f64 * dt);
        for (name, lo, hi) in [("phi", 0, 2), ("a", 2, 8), ("E", 8, 14), ("b", 14, 20), ("Z", 20, 22)] {
            let (mut m, mut at) = (0.0f64, 0);
            for (p, u) in g.raw().chunks(NF).enumerate() {
                if g.active(p) {
                    for v in &u[lo..hi] {
                        if v.abs() > m || v.is_nan() {
                            (m, at) = (v.abs(), p);
                        }
                    }
                }
            }
            let x = g.point(at / (n * n), (at / n) % n, at % n);
            let b = x.iter().map(|v| v * v).sum::<f64>() - spin * spin;
            let r = (0.5 * b + (0.25 * b * b + spin * spin * x[2] * x[2]).sqrt()).sqrt();
            let c = g.codes().unwrap()[at];
            let cs: String = (0..3).map(|q| format!("{}{}", left(c, q), right(c, q))).collect::<Vec<_>>().join("/");
            print!(" | {name} {m:.2e} r {r:.2} ({:.2},{:.2},{:.2}) {cs}", x[0], x[1], x[2]);
        }
        println!();
    }
}
