//! A Proca test field round a Kerr hole (release 0.12, in development): energy and angular momentum outside the horizon against time.
//!
//!     superradiance OUT.csv SPIN MU H_FINEST POINTS LEVELS T_END EXCISION_RADIUS DISSIPATION EVERY
//!
//! SR_BLOB set: a Gaussian with every m instead of East's data; SR_KAPPA: the damping of the Gauss constraint (1). EXCISION_RADIUS is Kerr's radial coordinate on the excised spheroid; EVERY: measure each so many M.
use numerical_relativity::fields::proca::ProcaField;
use numerical_relativity::fields::superradiance::{amplitude_tree, azimuthal, blob, energy_and_spin_tree, flat, initial_data, shells, ProcaKernel};
use numerical_relativity::spacetime::gh::data::KerrSchild;
use numerical_relativity::spacetime::gh::excision::Excision;
use numerical_relativity::spacetime::gh::grid::GhBoundary;
use numerical_relativity::spacetime::gh::tree::GhTree;
use std::io::Write;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(a.len() == 11, "usage: superradiance OUT.csv SPIN MU H_FINEST POINTS LEVELS T_END EXCISION_RADIUS DISSIPATION EVERY");
    let f = |i: usize| a[i].parse::<f64>().unwrap();
    let (spin, mu, hf, n, levels, t_end, rex, ko) = (f(2), f(3), f(4), f(5) as usize, f(6) as usize, f(7), f(8), f(9));
    let ks = KerrSchild { mass: 1.0, spin, position: [0.0; 3], velocity: [0.0; 3] };
    let h0 = hf * (1u64 << (levels - 1)) as f64;
    let mut tree = GhTree::nested_with(n, h0, levels, [0.0; 3], GhBoundary::Fixed, &flat()).unwrap();
    if std::env::var("SR_BLOB").is_ok() {
        tree.fill_with(|x, u| blob(&ks, [2.0, 1.0, 0.7], 0.7, [x[0], x[1], x[2]], u));
    } else {
        tree.fill_with(|x, u| initial_data(&ks, 1.0, 1.0 / (mu * mu), [x[0], x[1], x[2]], u));
    }
    tree.set_copy_reach(3).unwrap();
    tree.set_excision(Some(Excision::spheroid([0.0; 3], rex, spin))).unwrap();
    let field = ProcaField::new(mu, std::env::var("SR_KAPPA").map_or(1.0, |v| v.parse().unwrap()));
    let kernel = ProcaKernel(field.clone());
    let mut out = std::fs::File::create(&a[1]).unwrap();
    writeln!(out, "t,energy,angular_momentum,seconds,amplitude_re,amplitude_im").unwrap();
    // OUT.csv.shells: per measurement and shell of Kerr radius energy, angular momentum and the rms of Z, then |Phi_m|, m = -4..4, on three circles
    let mut sh = std::fs::File::create(format!("{}.shells", a[1])).unwrap();
    let edges = [1.0 + (1.0 - spin * spin).sqrt(), 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 1e9];
    let (dt, t0) = (0.25 * h0, std::time::Instant::now());
    let mut gpu = numerical_relativity_gpu::superradiance::tree(&tree, &kernel, ko).unwrap();
    let every = ((f(10) / dt).round() as usize).max(1);
    let mut e0 = 0.0;
    for s in 0..=(t_end / dt).round() as usize {
        if s % every != 0 {
            gpu.step(dt).unwrap();
            continue;
        }
        gpu.download(&mut tree).unwrap();
        let [e, j] = energy_and_spin_tree(&tree, &field, &ks);
        let c = amplitude_tree(&tree, 1.0 / (mu * mu), 3.0);
        if s == 0 {
            e0 = e;
        }
        write!(sh, "t {:.1}", s as f64 * dt).unwrap();
        for q in shells(&tree, &field, &ks, &edges) {
            write!(sh, " | {:.3e} {:.3e} {:.1e}", q[0] / e0, q[1] / e0, q[2] / e0.sqrt()).unwrap();
        }
        for (rho, z) in [(1.8, 0.15), (3.0, 0.5), (6.0, 0.5)] {
            write!(sh, " | m").unwrap();
            azimuthal(&tree, rho, z).iter().for_each(|v| write!(sh, " {:.1e}", v / e0.sqrt()).unwrap());
        }
        writeln!(sh).unwrap();
        writeln!(out, "{:.6},{:.10e},{:.10e},{:.1},{:.12e},{:.12e}", s as f64 * dt, e / e0, j / e0, t0.elapsed().as_secs_f64(), c[0], c[1]).unwrap();
        if !e.is_finite() || e > 1e3 * e0 {
            println!("stopped at t = {}: energy {e}", s as f64 * dt);
            return;
        }
        gpu.step(dt).unwrap();
    }
}
