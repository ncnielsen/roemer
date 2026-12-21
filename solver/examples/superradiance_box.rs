//! The Proca field round a Kerr hole on nested boxes, on the processor: does the field between the horizon and 1.5M grow when the finest box's edge
//! comes close to the horizon? The Gaussian of `blob` (every m) as in the card's `SR_BLOB` runs; every EVERY M the energy, angular momentum and
//! rms Z in the shells between Kerr radii r₊, 1.5, 2, 3, 5 and beyond, and the energy outside the horizon.
//!
//!     superradiance_box SPIN H_FINEST POINTS LEVELS T_END EXCISION_RADIUS DISSIPATION EVERY
use numerical_relativity::fields::proca::ProcaField;
use numerical_relativity::fields::superradiance::{blob, energy_and_spin_tree, flat, shells, ProcaKernel};
use numerical_relativity::spacetime::gh::data::KerrSchild;
use numerical_relativity::spacetime::gh::grid::GhBoundary;
use numerical_relativity::spacetime::gh::tree::GhTree;
use numerical_relativity::spacetime::gh::Excision;

fn main() {
    let v: Vec<f64> = std::env::args().skip(1).map(|s| s.parse().unwrap()).collect();
    assert_eq!(v.len(), 8, "superradiance_box SPIN H_FINEST POINTS LEVELS T_END EXCISION_RADIUS DISSIPATION EVERY");
    let (spin, hf, n, levels, t_end, rex, ko, every) = (v[0], v[1], v[2] as usize, v[3] as usize, v[4], v[5], v[6], v[7]);
    let ks = KerrSchild { mass: 1.0, spin, position: [0.0; 3], velocity: [0.0; 3] };
    let h0 = hf * (1u64 << (levels - 1)) as f64;
    let mut tree = GhTree::nested_with(n, h0, levels, [0.0; 3], GhBoundary::Fixed, &flat()).unwrap();
    tree.fill_with(|x, u| blob(&ks, [2.0, 1.0, 0.7], 0.7, x, u));
    // the finest box must hold the ergoregion (0.13); SR_ANY_LAYOUT=1 for the diagnostics of a layout that breaks the rule
    if std::env::var("SR_ANY_LAYOUT").map_or(true, |v| v != "1") {
        if let Err(e) = numerical_relativity::fields::superradiance_layout::check(&tree, &ks) {
            eprintln!("{e} (SR_ANY_LAYOUT=1 runs it anyway)");
            std::process::exit(1);
        }
    }
    tree.set_copy_reach(3).unwrap();
    tree.set_excision(Some(Excision::spheroid([0.0; 3], rex, spin))).unwrap();
    let field = ProcaField::new(0.4, 1.0);
    let kernel = ProcaKernel(field.clone());
    let edges = [1.0 + (1.0 - spin * spin).sqrt(), 1.5, 2.0, 3.0, 5.0, 1e9];
    let dt = 0.25 * h0;
    let each = ((every / dt).round() as usize).max(1);
    println!("# finest half-width {:.3}M, outer {:.2}M; columns: t | per shell E J rmsZ | energy outside the horizon | seconds", hf * (n - 1) as f64 / 2.0, h0 * (n - 1) as f64 / 2.0);
    let t0 = std::time::Instant::now();
    for s in 1..=(t_end / dt).round() as usize {
        tree.step_kernel_with(dt, &kernel, ko, &|_, _| {});
        if s % each != 0 {
            continue;
        }
        print!("{:.2}", s as f64 * dt);
        for q in shells(&tree, &field, &ks, &edges) {
            print!(" | {:.4e} {:.4e} {:.3e}", q[0], q[1], q[2]);
        }
        println!(" | {:.5e} | {:.0}", energy_and_spin_tree(&tree, &field, &ks)[0], t0.elapsed().as_secs_f64());
    }
}
