// XCTS with every source at once: a boosted TOV star is an exact solution with a curved conformal metric, its time
// derivative, K, dK/dt and a momentum density. Second part: what a wrong sign or a missing term does. Third: SLy star.
use numerical_relativity::hydro::eos::PiecewisePolytrope;
use numerical_relativity::hydro::fluid3d::Tov;
use numerical_relativity::hydro::fluid_tree::stars::MovingStar;
use numerical_relativity::initial_data::xcts::{solve, XctsGrid, XctsMatter, XctsOptions, XctsProblem};
type V = [f64; 3];
type T6 = [f64; 6];
fn det(g: &T6) -> f64 { g[0] * (g[3] * g[5] - g[4] * g[4]) - g[1] * (g[1] * g[5] - g[4] * g[2]) + g[2] * (g[1] * g[4] - g[3] * g[2]) }
fn inv(g: &T6) -> T6 { let d = det(g); [(g[3] * g[5] - g[4] * g[4]) / d, (g[2] * g[4] - g[1] * g[5]) / d, (g[1] * g[4] - g[2] * g[3]) / d, (g[0] * g[5] - g[2] * g[2]) / d, (g[1] * g[2] - g[0] * g[4]) / d, (g[0] * g[3] - g[1] * g[1]) / d] }
fn m(g: &T6, i: usize, j: usize) -> f64 { g[[[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j]] }
struct Exact(MovingStar);
impl Exact {
    fn psi(&self, x: V) -> f64 { det(&self.0.at(x).0.0).powf(1.0 / 12.0) }
    fn gbar(&self, x: V) -> T6 { let g = self.0.at(x).0.0; let s = det(&g).powf(-1.0 / 3.0); g.map(|v| v * s) }
    fn k(&self, x: V) -> f64 { let ((g, k, _, _), _) = self.0.at(x); let gi = inv(&g); (0..3).map(|i| (0..3).map(|j| m(&gi, i, j) * m(&k, i, j)).sum::<f64>()).sum() }
    // every field depends on x - v t only: d/dt = -v.grad, 4th order along v
    fn dt<const N: usize>(&self, f: impl Fn(V) -> [f64; N], x: V) -> [f64; N] {
        let v = self.0.velocity; let s = v.iter().map(|c| c * c).sum::<f64>().sqrt(); let d = 0.05;
        let at = |t: f64| f(std::array::from_fn(|i| x[i] + t * v[i] / s));
        let (a, b, c, e) = (at(-2.0 * d), at(-d), at(d), at(2.0 * d));
        std::array::from_fn(|i| -s * (a[i] - 8.0 * b[i] + 8.0 * c[i] - e[i]) / (12.0 * d))
    }
    fn regular(&self, x: V) -> [f64; 5] { let ((g, _, a, b), _) = self.0.at(x); let p = det(&g).powf(1.0 / 12.0); [p - 1.0, a * p - 1.0, b[0], b[1], b[2]] }
}
struct Fluid<'a> { e: &'a Exact, momentum: f64, power: i32 }
impl XctsMatter for Fluid<'_> {
    fn sources(&self, x: V) -> [f64; 5] {
        let ((g, _, _, _), q) = self.e.0.at(x);
        if q[0] <= 0.0 { return [0.0; 5]; }
        let en = self.e.0.tov.energy_density(q[0], q[4]); let v = [q[1], q[2], q[3]];
        let vl: V = std::array::from_fn(|i| (0..3).map(|j| m(&g, i, j) * v[j]).sum());
        let v2: f64 = (0..3).map(|i| v[i] * vl[i]).sum(); let w2 = 1.0 / (1.0 - v2); let h = (en + q[4]) * w2;
        let f = det(&g).powf(1.0 / 12.0).powi(self.power);
        [f * (h - q[4]), f * (h * v2 + 3.0 * q[4]), f * self.momentum * h * vl[0], f * self.momentum * h * vl[1], f * self.momentum * h * vl[2]]
    }
    fn psi_power(&self) -> i32 { self.power }
}
#[derive(Clone, Copy)]
struct Set { ubar: f64, dtk: f64, momentum: f64, power: i32, far: bool }
const ALL: Set = Set { ubar: 1.0, dtk: 1.0, momentum: 1.0, power: 0, far: false };
fn run(name: &str, e: &Exact, n: usize, s: Set) -> [f64; 4] {
    let h = 24.0 / (n - 1) as f64;
    let gbar = |x: V| e.gbar(x); let gdot = |x: V| e.dt(|y| e.gbar(y), x).map(|v| v * s.ubar);
    let k = |x: V| e.k(x); let kdot = |x: V| e.dt(|y| [e.k(y)], x)[0] * s.dtk;
    let fl = Fluid { e, momentum: s.momentum, power: s.power };
    let pr = XctsProblem { conformal_metric: Some(&gbar), conformal_metric_dot: Some(&gdot), mean_curvature: Some(&k), mean_curvature_dot: Some(&kdot), matter: Some(&fl), ..Default::default() };
    let b = |x: V| Some(e.regular(x));
    let mut grid = XctsGrid::new(n, h, [0.0; 3]); if !s.far { grid.boundary = Some(&b); }
    let t = std::time::Instant::now();
    match solve(&pr, &grid, &XctsOptions { max_newton: if s.far { std::env::args().nth(2).map_or(40, |v| v.parse().unwrap()) } else { 40 }, ..Default::default() }) {
        Err(x) => { println!("  {name}, n = {n}: ERROR {x}, after {:.0} s", t.elapsed().as_secs_f64()); [f64::NAN; 4] }
        Ok(sol) => {
            let mut er = [0.0f64; 4]; let mut size = [0.0f64; 4];
            let first = { let c = |i: usize| (i as f64 - (n - 1) as f64 / 2.0) * h; let (i, j, k) = (n / 2 + 4, n / 2 + 1, n / 2 - 3); (sol.at_index(i + n * (j + n * k)).k - e.k([c(i), c(j), c(k)])).abs() < 1e-6 };
            for iz in 2..n - 2 { for iy in 2..n - 2 { for ix in 2..n - 2 {
                let c = |i: usize| (i as f64 - (n - 1) as f64 / 2.0) * h; let x = [c(ix), c(iy), c(iz)];
                // the flat index: whichever of the two orders holds, tested on the sampled K below
                let p = if first { ix + n * (iy + n * iz) } else { iz + n * (iy + n * ix) }; let pt = sol.at_index(p); let ((_, kij, a, be), _) = e.0.at(x); let psi = e.psi(x);
                let (_, ks, _, _) = pt.adm();
                assert!((pt.k - e.k(x)).abs() < 1e-6, "index order: {} {}", pt.k, e.k(x));
                er[0] = er[0].max((pt.psi - psi).abs()); er[1] = er[1].max((pt.lapse - a).abs());
                for i in 0..3 { er[2] = er[2].max((pt.shift[i] - be[i]).abs()); size[2] = size[2].max(be[i].abs()); }
                for i in 0..6 { er[3] = er[3].max((ks[i] - kij[i]).abs()); size[3] = size[3].max(kij[i].abs()); }
                size[0] = size[0].max(psi - 1.0); size[1] = size[1].max(1.0 - a);
            } } }
            println!("  {name}, n = {n}, h = {h:.3}: largest error of psi {:.2e}, lapse {:.2e}, shift {:.2e}, K_ij {:.2e} (sizes {:.2e} {:.2e} {:.2e} {:.2e}); Newton {}, linear {}, residual {:.0e}, {:.0} s", er[0], er[1], er[2], er[3], size[0], size[1], size[2], size[3], sol.newton_iterations, sol.linear_iterations, sol.residual, t.elapsed().as_secs_f64());
            er
        }
    }
}
struct Scaled<'a>(&'a Tov, i32);
impl XctsMatter for Scaled<'_> {
    fn sources(&self, x: V) -> [f64; 5] { let ((g, _, _, _), q) = self.0.at(x); if q[0] <= 0.0 { return [0.0; 5]; } let f = g[0].powf(0.25).powi(self.1); [f * self.0.energy_density(q[0], q[4]), f * 3.0 * q[4], 0.0, 0.0, 0.0] }
    fn psi_power(&self) -> i32 { self.1 }
}
struct Safe<'a>(&'a Tov);
impl XctsMatter for Safe<'_> { fn sources(&self, x: V) -> [f64; 5] { let q = self.0.at(x).1; if q[0] <= 0.0 { [0.0; 5] } else { [self.0.energy_density(q[0], q[4]), 3.0 * q[4], 0.0, 0.0, 0.0] } } }
fn main() {
    let part = std::env::args().nth(1).unwrap();
    let v = [0.3 * 0.6, -0.3 * 0.48, 0.3 * 0.64];
    let e = Exact(MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.0; 3], velocity: v });
    if part == "conv" {
        println!("== boosted TOV star (M = 1.4002, v = 0.3 oblique to the axes) as exact solution of XCTS, exact boundary values");
        let a = run("all terms", &e, 33, ALL); let b = run("all terms", &e, 49, ALL);
        println!("  orders 33 -> 49: {:?}", (0..4).map(|i| ((a[i] / b[i]).ln() / 1.5f64.ln() * 100.0).round() / 100.0).collect::<Vec<_>>());
    } else if part == "mut" {
        println!("== the same with one input wrong (33 points)");
        run("all right", &e, 33, ALL);
        run("sources given as psi^8 times themselves, psi_power = 8", &e, 33, Set { power: 8, ..ALL });
        run("momentum density with the other sign", &e, 33, Set { momentum: -1.0, ..ALL });
        run("no momentum density", &e, 33, Set { momentum: 0.0, ..ALL });
        run("ubar with the other sign", &e, 33, Set { ubar: -1.0, ..ALL });
        run("no dK/dt", &e, 33, Set { dtk: 0.0, ..ALL });
        run("far-field boundary values instead of the exact ones", &e, 33, Set { far: true, ..ALL });
    } else if part == "conv3" {
        println!("== boosted star, three grids"); run("Gamma 2", &e, 65, ALL);
    } else if part == "smooth" {
        let e = Exact(MovingStar { tov: Tov::solve(4.5, 5.0 / 3.0, 1e-3), position: [0.0; 3], velocity: v });
        println!("== boosted star with Gamma = 5/3 (M 0.6268), whose density ends more smoothly");
        let r: Vec<_> = [33, 49, 65].iter().map(|&n| run("Gamma 5/3", &e, n, ALL)).collect();
        println!("  orders 33 -> 65: {:?}", (0..4).map(|i| ((r[0][i] / r[2][i]).ln() / 2.0f64.ln() * 100.0).round() / 100.0).collect::<Vec<_>>());
    } else if part == "far" {
        println!("== boosted star with far-field boundary values instead of the exact ones"); run("Gamma 2", &e, 33, Set { far: true, ..ALL });
    } else if part == "power" {
        println!("== which cure for the second solution: the star's metric as first guess, or the sources given as psi^8 times themselves (psi_power = 8) from flat space; 33 points");
        let sly = PiecewisePolytrope::builtin("sly").unwrap(); let apr = PiecewisePolytrope::builtin("apr4").unwrap();
        let mut stars: Vec<(String, Tov)> = [1.28e-3, 2.8e-3, 2.9e-3, 3.0e-3, 3.4e-3, 7.993e-3].iter().map(|&r| (format!("Gamma 2, rho_c {r:.3e}"), Tov::solve(100.0, 2.0, r))).collect();
        for r in [1.8e-3, 1.9e-3, 2.0e-3, 2.1e-3, 2.4e-3] { stars.push((format!("sly, rho_c {r:.3e}"), Tov::solve_cold(&sly, r))); }
        for r in [1.8e-3, 3.0e-3] { stars.push((format!("apr4, rho_c {r:.3e}"), Tov::solve_cold(&apr, r))); }
        for (name, t) in &stars {
            let n = 33; let h = 3.2 * t.radius_isotropic / (n - 1) as f64;
            let own = |x: V| -> Option<[f64; 5]> { let ((g, _, a, _), _) = t.at(x); let p = g[0].powf(0.25); Some([p - 1.0, a * p - 1.0, 0.0, 0.0, 0.0]) };
            let ((g0, _, a, _), _) = t.at([0.0; 3]);
            println!("  {name}: M {:.4}, M/R {:.3}, psi(0) {:.5}, lapse(0) {a:.5}", t.mass, t.mass / t.radius, g0[0].powf(0.25));
            for (label, power, guess) in [("as it is (flat guess)", 0, false), ("star's metric as guess", 0, true), ("psi_power 8, flat guess", 8, false)] {
                let mt = Scaled(t, power); let pr = XctsProblem { matter: Some(&mt), ..Default::default() }; let mut g = XctsGrid::new(n, h, [0.0; 3]); if guess { g.initial = Some(&own); }
                match solve(&pr, &g, &XctsOptions { max_newton: 16, ..Default::default() }) { Err(x) => println!("      {label}: ERROR {x}"), Ok(s) => { let p = s.at([0.0; 3]).unwrap(); let r = 1.4 * t.radius_isotropic; let u = s.at([r, 0.0, 0.0]).unwrap().psi - 1.0;
                    println!("      {label}: mass {:.4}, psi(0) {:.5}, lapse(0) {:.5}, Newton {}, residual {:.0e}{}", 2.0 * r * u, p.psi, p.lapse, s.newton_iterations, s.residual, if (2.0 * r * u / t.mass - 1.0).abs() > 0.01 { "   <-- not this star" } else { "" }) } }
            }
        }
    } else {
        println!("== piecewise polytropes as XCTS stars, with zero sources where the density is zero");
        for (name, rc) in [("sly", 1.45e-3), ("apr4", 1.45e-3), ("sly", 2.0e-3)] {
            let t = Tov::solve_cold(&PiecewisePolytrope::builtin(name).unwrap(), rc); let n = 41; let h = 3.2 * t.radius_isotropic / (n - 1) as f64; let mt = Safe(&t);
            let own = |x: V| -> Option<[f64; 5]> { let ((g, _, a, _), _) = t.at(x); let p = g[0].powf(0.25); Some([p - 1.0, a * p - 1.0, 0.0, 0.0, 0.0]) };
            for guess in [false, true] {
                let pr = XctsProblem { matter: Some(&mt), ..Default::default() }; let mut g = XctsGrid::new(n, h, [0.0; 3]); if guess { g.initial = Some(&own); }
                match solve(&pr, &g, &XctsOptions::default()) { Err(x) => println!("  {name} {rc}: guess {guess}: ERROR {x}"), Ok(s) => { let ((g0, _, a, _), _) = t.at([0.0; 3]); let p = s.at([0.0; 3]).unwrap(); let r = 1.4 * t.radius_isotropic; let u = s.at([r, 0.0, 0.0]).unwrap().psi - 1.0;
                    println!("  {name} rho_c {rc:.2e}, first guess {}: psi(0) {:.5} (star {:.5}), lapse(0) {:.5} (star {a:.5}), mass {:.4} (star {:.4}), M/R {:.3}, Newton {}", if guess { "the star" } else { "flat" }, p.psi, g0[0].powf(0.25), p.lapse, 2.0 * r * u, t.mass, t.mass / t.radius, s.newton_iterations) } }
            }
        }
    }
}
