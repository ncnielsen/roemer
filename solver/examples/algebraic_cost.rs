//! The cost of imposing det γ̃ = 1 and tr Ã = 0 after every step (`Z4cParams::impose_algebraic_constraints`) on the processor: seconds per step
//! without and with it, in turn, on one grid and on two refined levels.
//!
//! `RAYON_NUM_THREADS=2 cargo run --release -p numerical-relativity --example algebraic_cost [POINTS] [REPEATS]`
use numerical_relativity::mesh::refinement::{nested_cubes, Refined};
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::time::Instant;

fn data(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
    let f = 0.05 * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) / 4.0).exp();
    ([1.0 + f, 0.2 * f, 0.0, 1.0 - f, 0.1 * f, 1.0 + 0.5 * f], [f, 0.1 * f, 0.0, -f, 0.0, 0.2 * f], 1.0 - f, [f, -f, 0.5 * f])
}

/// The quickest of `repeats` steps without and with the option, taken in turn.
fn compare(name: &str, points: usize, repeats: usize, mut step: impl FnMut(&Z4cParams)) {
    let off = Z4cParams::default();
    let on = off.with_impose_algebraic_constraints(true);
    let mut best = [f64::INFINITY; 2];
    // (the first step on refined levels is quicker: it has no earlier parent state to interpolate in time)
    (0..2).for_each(|_| step(&off));
    for k in 0..2 * repeats {
        // (off, on, on, off, ...: neither always comes first)
        let which = (k + k / 2) % 2;
        let t = Instant::now();
        step([&off, &on][which]);
        best[which] = best[which].min(t.elapsed().as_secs_f64());
    }
    println!("{name}: {:.4} s a step without, {:.4} s with it: {:+.2} % ({:.1} ns more per point and step)", best[0], best[1], 100.0 * (best[1] / best[0] - 1.0), 1e9 * (best[1] - best[0]) / points as f64);
}

fn main() {
    let arg = |k: usize, default: usize| std::env::args().nth(k).map_or(default, |v| v.parse().expect("a number"));
    let (n, repeats) = (arg(1, 61), arg(2, 10));
    let mut g = Z4cGrid::new(n, 0.1, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(data);
    compare(&format!("one grid of {n}³"), n.pow(3), repeats, |p| g.step_rk4(0.02, p, 0.1));
    let t = Instant::now();
    (0..20).for_each(|_| g.impose_algebraic_constraints());
    println!("the operation alone: {:.1} ns per point", 1e9 * t.elapsed().as_secs_f64() / 20.0 / n.pow(3) as f64);
    let nf = n / 4 * 4 + 1;
    let mut r = Refined::new(nested_cubes(nf, 0.2, 2));
    r.fill_from_adm(data);
    compare(&format!("two levels of {nf}³"), 3 * nf.pow(3), repeats.div_ceil(2), |p| r.step(0.04, p, 0.1));
}
