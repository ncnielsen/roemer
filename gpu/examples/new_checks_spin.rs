//! Checks 5 and 6 of `verification/new-checks-0.16c`. Prints numbers; judges nothing (that is `judge.py`).
//!
//!     new_checks_spin spin POINTS SPACING T_END EVERY [processor]
//!     new_checks_spin star CENTRAL_AMPLITUDE
//!     new_checks_spin moving FILE.h5
//!
//! `spin`: a hole of spin (0.1, 0.2, 0.3)M in Kerr–Schild coordinates (Lindblom et al. 2006, arXiv:gr-qc/0512093, Sec. 5), cut out of the
//! grid at r = 1.5M, in the generalized harmonic formulation with the settings of a run file. Four nested cubes of POINTS points a side,
//! the finest of the given SPACING. A run file has the spin along z only; the start data here are the same solution with the spin in any direction.
//! `star`: the mass, boson number, frequency and size of a mini boson star, from the start data's own solver.
//! `moving`: the boson number, the largest |φ| and the place of the star from the output of a run.
use roemer_core::fields::complex_scalar::Potential;
use roemer_core::initial_data::boson_star::{BosonStar, SolveOptions};
use roemer_core::run::output::RunOutput;
use roemer_core::spacetime::gh::grid::GhBoundary;
use roemer_core::spacetime::gh::run::GhDevice;
use roemer_gpu::gh::GhGpu;
#[path = "../../solver/examples/spinning_hole/hole.rs"]
mod hole;
use hole::{agrees_with_the_run_file, boxes, params, row, steps, Kerr, COLUMNS, DISSIPATION, LEVELS, SPIN};

fn spinning_hole(a: &[String]) {
    agrees_with_the_run_file();
    let number = |i: usize| a[i].parse::<f64>().unwrap();
    let (n, h, t_end, every) = (number(0) as usize, number(1), number(2), number(3));
    let coarse = h * (1 << (LEVELS - 1)) as f64;
    let exact = Kerr { a: SPIN };
    let mut tree = boxes(&exact, n, coarse, GhBoundary::Fixed);
    let (params, dissipation) = (params(), DISSIPATION);
    let (per_row, dt) = steps(every, 0.25, coarse);
    println!("{COLUMNS}");
    println!("{}", row(&tree, &exact, &params, 0.0, true));
    let mut card = if a.get(4).is_some_and(|s| s == "processor") { None } else { Some(GhGpu.stepper(&tree, &params, dissipation).expect("a graphics card")) };
    let rows = (t_end / every).round() as usize;
    for k in 1..=rows {
        for _ in 0..per_row {
            match &mut card {
                Some(c) => c.step(dt).expect("a step on the card"),
                None => tree.step(dt, &params, dissipation),
            }
        }
        if let Some(c) = &mut card {
            c.download(&mut tree).expect("the state");
        }
        let t = k as f64 * every;
        if !tree.finite() {
            println!("# not finite at t = {t}");
            return;
        }
        println!("{}", row(&tree, &exact, &params, t, k % 10 == 0 || k == rows));
    }
}

/// The series `noether` and `track` of a run file's output, side by side.
fn moving_star(path: &str) {
    let o = RunOutput::read(std::path::Path::new(path)).expect("the run's output");
    let series = |name: &str| o.series(name).unwrap_or_else(|| panic!("no series {name}"));
    let (n, p, c) = (series("noether"), series("track"), series("constraints"));
    assert_eq!(p.columns, ["t", "x1", "y1", "z1"]);
    assert!(n.rows.len() == p.rows.len() && n.rows.len() == c.rows.len(), "the series have different lengths");
    println!("t,number,amplitude,x,y,z,hamiltonian");
    for ((a, b), c) in n.rows.iter().zip(&p.rows).zip(&c.rows) {
        assert!((a[0] - b[0]).abs() < 1e-9 && (a[0] - c[0]).abs() < 1e-9, "the series have different times");
        println!("{:.6},{:.10},{:.10},{:.8},{:.8},{:.8},{:.6e}", a[0], a[1], a[2], b[1], b[2], b[3], c[1]);
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(|s| s.as_str()) {
        Some("spin") if a.len() >= 5 => spinning_hole(&a[1..]),
        Some("star") if a.len() == 2 => {
            let s = BosonStar::solve(Potential::Mini, a[1].parse().unwrap(), SolveOptions::default()).expect("the star");
            let (p, q) = (s.isotropic(0.0), s.isotropic(0.24));
            println!("mass,number,omega,r99,centre,at_024");
            println!("{:.10},{:.10},{:.10},{:.6},{:.10},{:.10}", s.mass, s.number, s.omega, s.r99, p[0], q[0]);
        }
        Some("moving") if a.len() == 2 => moving_star(&a[1]),
        _ => {
            eprintln!("see the head of gpu/examples/new_checks_spin.rs");
            std::process::exit(2);
        }
    }
}
