// XCTS star: which solution, from which central density on, through run files, and with the star's own metric as first guess; adjusted superposition
use numerical_relativity::hydro::eos::PiecewisePolytrope;
use numerical_relativity::hydro::fluid3d::Tov;
use numerical_relativity::initial_data::xcts::{solve, TovMatter, XctsGrid, XctsMatter, XctsOptions, XctsProblem};
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner;
type V = [f64; 3];
fn one(tov: &Tov, n: usize, guess: bool) -> String {
    let h = 2.0 * 1.6 * tov.radius_isotropic / (n - 1) as f64; let m = TovMatter(tov); let pr = XctsProblem { matter: Some(&m), ..Default::default() };
    let own = |x: V| -> Option<[f64; 5]> { let ((g, _, a, _), _) = tov.at(x); let p = g[0].powf(0.25); Some([p - 1.0, a * p - 1.0, 0.0, 0.0, 0.0]) };
    let mut grid = XctsGrid::new(n, h, [0.0; 3]); if guess { grid.initial = Some(&own); }
    match solve(&pr, &grid, &XctsOptions::default()) { Err(e) => format!("ERROR {e}"), Ok(s) => { let ((g, _, a, _), _) = tov.at([0.0; 3]); let p = s.at([0.0; 3]).unwrap(); let ro = (n as f64 - 9.0) / 2.0 * h; let u = s.regular_at([ro, 0.0, 0.0]).unwrap()[0];
        format!("psi(0) {:.5} (star {:.5}), lapse(0) {:.5} (star {a:.5}), mass {:.4} (star {:.4}), Newton {}, residual {:.0e}", p.psi, g[0].powf(0.25), p.lapse, 2.0 * ro * u, tov.mass, s.newton_iterations, s.residual) } }
}
fn main() {
    println!("== Gamma = 2, K = 100 (maximum mass 1.6373 at rho_c = 3.18e-3), 33^3 points");
    for rc in [2.0e-3, 2.4e-3, 2.6e-3, 2.8e-3, 3.0e-3, 3.4e-3, 4.0e-3, 7.993e-3] { let t = Tov::solve(100.0, 2.0, rc); println!("  rho_c {rc:.3e} M/R {:.4}: from flat space: {}", t.mass / t.radius, one(&t, 33, false)); println!("  {:33}from the star's metric: {}", "", one(&t, 33, true)); }
    println!("== through run files: runner::build");
    let file = |kind: &str, star: &str, fluid: &str| format!("format = 3\n[grid]\nspacing = 0.35\npoints = 33\n[initial_data]\nkind = \"{kind}\"\n{star}\n[evolution]\nt_end = 1.0\n{fluid}");
    for (nm, t) in [("xcts, rho_c 7.993e-3", file("xcts", "[initial_data.star]\nrho_c = 7.993e-3", "")), ("tov, rho_c 7.993e-3", file("tov", "rho_c = 7.993e-3", "")), ("xcts, eos sly, rho_c 1.45e-3", file("xcts", "[initial_data.star]\nrho_c = 1.45e-3", "[fluid]\neos = \"sly\"\n").replace("0.35", "0.6")), ("tov, eos sly, rho_c 1.45e-3", file("tov", "rho_c = 1.45e-3", "[fluid]\neos = \"sly\"\n").replace("0.35", "0.6"))] {
        let rf = match parse(&t) { Ok(r) => r, Err(e) => { println!("  {nm}: PARSE {e}"); continue } };
        let val = runner::validate(&rf).map(|_| "valid".to_string()).unwrap_or_else(|e| format!("refused: {e}"));
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| runner::build(&rf)));
        println!("  {nm}: validate: {val}; build: {}", match r { Err(_) => "PANIC".into(), Ok(Err(e)) => format!("ERROR {e}"), Ok(Ok(tr)) => { let g = &tr.levels[0][0].grid; let c = 16; let x = g.point(c, c, 28)[2]; format!("psi(0) = {:.5}, lapse(0) = {:.5}, mass from psi at r = {x:.1}: {:.4}", g.get(c, c, c, 0).powf(-0.25), g.get(c, c, c, 18), 2.0 * x * (g.get(c, c, 28, 0).powf(-0.25) - 1.0)) } });
        for l in runner::describe(&rf).lines().filter(|l| l.contains("XCTS") || l.contains("star")) { println!("      check | {}", l.trim()); }
    }
    let sly = PiecewisePolytrope::builtin("sly").unwrap(); let t = Tov::solve_cold(&sly, 1.45e-3);
    println!("== sources of a SLy star: inside {:?}, outside {:?}; cold(0) = {:?}", TovMatter(&t).sources([1.0, 0.0, 0.0]), TovMatter(&t).sources([20.0, 0.0, 0.0]), sly.cold(0.0));
    println!("== two stars at rest, plain and adjusted (the companion's metric at the star's centre taken off, as for two boson stars): rest mass of one star");
    let s = Tov::solve(100.0, 2.0, 1.28e-3);
    let mass = |shift: V, sub: f64| { let (h, n) = (0.4, 24i32); let mut m = 0.0; for i in -n..n { for j in -n..n { for k in -n..n { let x = [(i as f64 + 0.5) * h, (j as f64 + 0.5) * h, (k as f64 + 0.5) * h]; let ((g, ..), q) = s.at(x); if q[0] > 0.0 { let p = if shift[0] == 0.0 { g[0] } else { g[0] + s.at([x[0] - shift[0], x[1], x[2]]).0.0[0] - sub }; m += q[0] * p.powf(1.5) * h * h * h; } } } } m };
    let alone = mass([0.0; 3], 0.0);
    for d in [20.0, 30.47, 60.0] { let b = s.at([d, 0.0, 0.0]).0.0[0]; println!("  d = {d}: plain {:+.2} %, adjusted {:+.2} %", 100.0 * (mass([d, 0.0, 0.0], 1.0) / alone - 1.0), 100.0 * (mass([d, 0.0, 0.0], b) / alone - 1.0)); }
}
