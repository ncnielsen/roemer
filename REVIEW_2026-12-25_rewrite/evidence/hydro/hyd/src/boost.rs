// Exact boosted star: d_t u = -v d_x u. Residual of the discrete right-hand side for all five equations, and the sum over the star (numerical drag).
use crate::bal::*;
use crate::star::exact;
use numerical_relativity::hydro::eos::{Eos, GammaLaw};
use numerical_relativity::hydro::fluid3d::{Atmosphere, Tov};
use numerical_relativity::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
use numerical_relativity::hydro::fluid_tree::stars::MovingStar;
use rayon::prelude::*;
pub fn run() {
    let v = 0.3;
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.0; 3], velocity: [v, 0.0, 0.0] };
    let adm = |x: [f64; 3]| star.at(x).0;
    let prim = |x: [f64; 3]| star.at(x).1;
    let eos: Eos = GammaLaw { gamma: 2.0 }.into();
    let val = Atmosphere::default().valencia(&eos, 1e-300);
    let cons = |x: [f64; 3]| { let (g, k, al, be) = adm(x); let m = numerical_relativity::hydro::fluid3d::Metric { g, gi: numerical_relativity::spacetime::z4c::inverse(&g), sqrtg: numerical_relativity::spacetime::z4c::det(&g).sqrt(), k, alpha: al, beta: be, dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] }; val.to_cons(&m, &prim(x)) };
    let hc = Riemann::Hllc;
    let (code, four, ex) = (How::Code, How::Fourth, How::Exact);
    let sch = FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: false };
    println!("# boosted star v = {v}: |rate + v d_x u_exact| / scale; scale: D, tau: their largest exact rate over the points; S: weight sqrt(g) rho h W^2 |d alpha|");
    let pts = [[1.0, 2.0, 1.5], [3.0, 1.0, -2.0], [-2.0, 3.0, 1.0], [-4.0, -1.0, 2.0]];
    for (name, var) in [("MC-HLLE, code metric", Var { cell: code, face: code, rec: MC, riemann: Riemann::Hlle }), ("MC-HLLE, exact metric", Var { cell: ex, face: ex, rec: MC, riemann: Riemann::Hlle }), ("WENO-Z-HLLC, code metric", Var { cell: code, face: code, rec: WZ, riemann: hc }), ("WENO-Z-HLLC, 4th order", Var { cell: four, face: four, rec: WZ, riemann: hc }), ("WENO-Z-HLLC, exact metric", Var { cell: ex, face: ex, rec: WZ, riemann: hc })] {
        let mut rows: Vec<[f64; 3]> = Vec::new();
        for h in [0.5, 0.25, 0.125] {
            let mut e = [0.0f64; 3]; // D, S, tau: rms
            for x0 in pts {
                let p = Patch::new(x0, h, &adm, &prim, sch, 1e-300);
                let (o, _, _) = p.rate([6, 6, 6], &var);
                let d = 0.02;
                let c = [-2.0, -1.0, 1.0, 2.0].map(|s| cons([x0[0] + s * d, x0[1], x0[2]]));
                let du: [f64; 5] = std::array::from_fn(|k| (c[0][k] - 8.0 * c[1][k] + 8.0 * c[2][k] - c[3][k]) / (12.0 * d));
                let me = exact(&adm, x0, 0.02);
                let u = cons(x0);
                let w = (u[4] + u[0]) * me.dalpha.iter().map(|a| a * a).sum::<f64>().sqrt();
                e[0] += ((o[0] + v * du[0]) / (v * du[0])).powi(2) / 4.0;
                e[1] += (1..4).map(|k| (o[k] + v * du[k]).powi(2)).sum::<f64>() / (w * w) / 4.0;
                e[2] += ((o[4] + v * du[4]) / (v * du[4])).powi(2) / 4.0;
            }
            rows.push(e.map(f64::sqrt));
        }
        for (k, n) in ["D", "S", "tau"].iter().enumerate() {
            println!("{name:27} {n:4} {} | orders {:.2} {:.2}", rows.iter().map(|r| format!("{:.2e}", r[k])).collect::<Vec<_>>().join(" "), (rows[0][k] / rows[1][k]).log2(), (rows[1][k] / rows[2][k]).log2());
        }
    }
}
/// whole star: d/dt of the total S_x and tau + D of the discrete equations (exactly zero for the exact star), Cowling, boosted star with speed v
pub fn drag() {
    use numerical_relativity::hydro::fluid_cells::CellFluid;
    use numerical_relativity::hydro::fluid_options::FluidOptions;
    use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    let _ = rayon::current_num_threads();
    println!("# boosted star: (dP_x/dt)/P_x, (dE/dt)/E, d/dt of the x moment of D over D minus v, per unit time; star centre at an offset (0.1, 0.23, 0.31) h");
    for v in [0.0, 0.15, 0.3] {
        for h in [1.0, 0.5, 0.333333333333, 0.25] {
            let off = [0.1 * h, 0.23 * h, 0.31 * h];
            let star = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: off, velocity: [v, 0.0, 0.0] };
            let n = 2 * ((10.0 / h) as usize) + 8;
            let mut grid = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            grid.fill_from_adm(|x| star.at(x).0);
            for (name, sch) in [("MC-HLLE", FluidScheme::default()), ("WENO-Z-HLLC", FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: false })] {
                for how in ["code", "exact at cells", "exact at cells and faces"] {
                    let eos: Eos = GammaLaw { gamma: 2.0 }.into();
                    let mut cf = CellFluid::new(&grid, [0.0; 3], FluidOptions::new(eos, 1e-14).with_scheme(sch), |x| star.at(x).1);
                    if how != "code" {
                        let adm = |x: [f64; 3]| star.at(x).0;
                        let m: Vec<_> = (0..cf.u.len()).into_par_iter().map(|p| exact(&adm, cf.centre_of(p), 0.02)).collect();
                        cf.metric = m;
                        let val = cf.val();
                        let u: Vec<_> = (0..cf.u.len()).map(|p| val.to_cons(&cf.metric[p], &cf.q[p])).collect();
                        cf.u = u;
                    }
                    let u = cf.u.clone();
                    if false {
                    }
                    let (k, _) = cf.rhs(&u).unwrap();
                    let vol = h * h * h;
                    let sum = |f: &dyn Fn(usize) -> f64| (0..u.len()).map(f).sum::<f64>() * vol;
                    let (px, e, d) = (sum(&|p| u[p][1]), sum(&|p| u[p][4] + u[p][0]), sum(&|p| u[p][0]));
                    let (dp, dp2, de) = (sum(&|p| k[p][1]), sum(&|p| k[p][2]), sum(&|p| k[p][4]));
                    let dx = sum(&|p| k[p][0] * cf.centre_of(p)[0]) / d;
                    println!("v {v:4} h {h:.3} {name:12} {how:25} dPx/dt/E {:+.3e} ({:+.3e} of Px) dPy/dt/E {:+.3e} dE/dt/E {:+.3e} dx/dt - v {:+.3e}", dp / e, if v > 0.0 { dp / px } else { 0.0 }, dp2 / e, de / e, dx - v);
                    if how == "exact at cells" { break; }
                }
            }
        }
    }
}
