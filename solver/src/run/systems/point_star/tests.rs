//! Tests of the star on one level as the run file sets it up.
use super::*;
use crate::spacetime::z4c::{Z_ALPHA, Z_CHI};

/// The outer boundary must leave a star at rest at rest. Outside it χ and α are f₀ + a/r + c/r² + …; the plain Sommerfeld
/// condition moves the 1/r² term at the rate v c/r³ (c = 5M²/2 for χ, M²/2 for α), and the NewRad correction must
/// remove that. With the correction's power 1 a part 1 − (r/r_i)² was left, and f₀ itself was free: the lapse of a star
/// in equilibrium rose by 8 % in 900 (verification/soft-checks/star_drift/README.md).
#[test]
#[ignore = "fails with the boundary correction's power 1; passes with 3 (star_drift/README.md, the repair)"]
fn outer_boundary_holds_a_star_at_rest() {
    let text = "format = 3\n[grid]\nspacing = 0.75\npoints = 41\n[initial_data]\nkind = \"tov\"\nk = 100.0\ngamma = 2.0\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n";
    let rf = crate::run::runfile::parse(text).unwrap();
    let opts = crate::run::runner::RunOptions::default();
    let (fz, _, half) = build(&rf, "star", opts.pieces(), &mut |_| {}).unwrap();
    let rhs = fz.grid.rhs(&fz.params, 0.0);
    let (n, c, m) = (fz.grid.n(), (fz.grid.n() - 1) / 2, 1.4002f64);
    let plain = |v: f64, c: f64| v * c * m * m / half.powi(3);
    for (name, f, want) in [("chi", Z_CHI, plain(1.0, 2.5)), ("alpha", Z_ALPHA, plain(2f64.sqrt(), 0.5))] {
        let got = rhs[fz.grid.index(n - 1, c, c) + f].abs();
        println!("{name}: rate at the face's centre {got:.2e}, plain Sommerfeld {want:.2e}, ratio {:.3}", got / want);
        assert!(got < 0.1 * want, "{name}: the boundary moves a star at rest: {got:.2e} per time unit");
    }
}
