//! An unstable boson star that collapses to a black hole, from the text of a run file: does χ fall to 0 or below at the puncture that forms, and is the
//! field finite then? A measurement, no criteria.
//! `cargo test --release -p roemer-core --test boson_star_collapse_chi -- --ignored --nocapture --test-threads 1`

use numerical_relativity::spacetime::z4c::*;
use numerical_relativity::spacetime::z4c_grid::Z4cGrid;

/// Mini star, A_ctr = 0.12 (the largest mass is at 0.077), field and momenta raised by 1 %, as `unstable_star_collapses` in the crate's own tests, here
/// with 4 and 5 levels: 4 and 8 cells of the finest spacing per mass of the hole (star's mass about 0.6).
#[test]
#[ignore = "a measurement, some minutes"]
fn chi_when_a_star_collapses() {
    for (n, h0, levels) in [(25usize, 1.2, 4usize), (25, 1.2, 5)] {
        let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"complex_scalar\"\n[grid]\nspacing = {h0}\npoints = {n}\nlevels = {levels}\n[complex_scalar]\npotential = \"mini\"\n[initial_data]\nkind = \"boson_star\"\n[[initial_data.star]]\ncentral_amplitude = 0.12\nposition = [0.0, 0.0, 0.0]\n[gauge]\neta = 2.0\n[evolution]\nt_end = 60.0\n[evolution.damping]\nkappa1 = 0.02\n");
        let rf = numerical_relativity::run::runfile::parse(&text).unwrap();
        let mut r = numerical_relativity::run::runner::build(&rf).unwrap();
        for node in r.levels.iter_mut().flatten() {
            let st = node.grid.raw().len() / node.grid.n().pow(3);
            for row in node.grid.raw_mut().chunks_mut(st) {
                row[Z4C_FIELDS..].iter_mut().for_each(|v| *v *= 1.01);
            }
        }
        let (p, dt) = (Z4cParams::default().with_damping(0.02, 0.0), 0.25 * h0);
        println!("== {levels} levels of {n}³, spacing {h0} to {}", h0 / f64::from(1u32 << (levels - 1)));
        let lowest = |g: &Z4cGrid, f: usize| {
            let n = g.n();
            (0..n * n * n).map(|q| [q / (n * n), q / n % n, q % n]).map(|[i, j, k]| (g.raw()[g.index(i, j, k) + f], g.point(i, j, k))).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap()
        };
        for s in 1..=(60.0 / dt) as usize {
            r.step(dt, &p, 0.1);
            let g = &r.levels[levels - 1][0].grid;
            let (chi, alpha) = (lowest(g, Z_CHI), lowest(g, Z_ALPHA));
            let bad = r.levels.iter().flatten().map(|b| b.grid.raw().iter().filter(|v| !v.is_finite()).count()).sum::<usize>();
            if s % 10 == 0 || chi.0 < 1e-4 || bad > 0 {
                println!("t = {:.2}: smallest chi {:e} at {:?}, smallest lapse {:e}, {bad} values not finite", s as f64 * dt, chi.0, chi.1, alpha.0);
            }
            if bad > 0 {
                break;
            }
        }
    }
}
