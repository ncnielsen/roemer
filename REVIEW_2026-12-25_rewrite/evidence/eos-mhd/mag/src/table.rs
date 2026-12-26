use numerical_relativity::hydro::eos::tabulated::{self as tb, model::IdealModel, Table, HEADER, NQ, Q_CHI, Q_KAPPA, Q_LNE, Q_LNP};
use numerical_relativity::hydro::eos::{self, Eos, GammaLaw, Hybrid, PiecewisePolytrope, Tabulated};
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

pub fn model() -> IdealModel {
    IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 5.0 / 3.0, a: 1e-3 }
}
pub fn tree(eos: Eos, n: usize, prim: impl Fn([f64; 3]) -> [f64; 5] + Sync) -> Result<FluidTree, String> {
    let h = 2.0 / (n - 1) as f64;
    let mut t = RefinedTree::new(vec![vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
    t.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    FluidTree::new(t, FluidOptions::new(eos, 1e-10), prim, Z4cParams::default(), 0.1, true).map_err(|e| format!("{e}"))
}
const RHO: f64 = 1.2e-3;
const YE: f64 = 0.16;
pub fn run(dir: &str) {
    std::fs::create_dir_all(dir).unwrap();
    let m = model();
    let n = [61usize, 41, 13];
    let good = tb::synthetic(m, n, 1e-2);
    let p0 = format!("{dir}/good.h5");
    good.write_stellarcollapse(p0.as_ref(), 1e18).unwrap();
    let t0 = 0.0123f64;
    let (pt, et) = m.p_eps(RHO, t0, YE);
    let (ct, kt) = m.chi_kappa(RHO, t0, YE);
    println!("true values at rho = {RHO}, T = {t0} MeV, Ye = {YE}: p = {pt:.4e}, eps = {et:.4e}, c_s^2 = {:.3}", (ct + pt * kt / (RHO * RHO)) / (1.0 + et + pt / RHO));
    let (i, _) = good.locate(0, RHO.ln());
    let (j, _) = good.locate(1, t0.ln());
    let (k, _) = good.locate(2, YE);
    let off = HEADER + n[0] + n[1] + n[2];
    let at = move |q: usize| off + NQ * (i + n[0] * (j + n[1] * k)) + q;
    let all = move |t: &mut Table, q: usize, f: &dyn Fn(f64) -> f64| for z in 0..n[0] * n[1] * n[2] { t.data[off + NQ * z + q] = f(t.data[off + NQ * z + q]); };
    let cases: Vec<(&str, Box<dyn Fn(&mut Table)>)> = vec![
        ("as written", Box::new(|_| {})),
        ("one logpress NaN", Box::new(move |t| t.data[at(Q_LNP)] = f64::NAN)),
        ("one logpress +inf", Box::new(move |t| t.data[at(Q_LNP)] = f64::INFINITY)),
        ("one logenergy NaN", Box::new(move |t| t.data[at(Q_LNE)] = f64::NAN)),
        ("one dpdrhoe NaN", Box::new(move |t| t.data[at(Q_CHI)] = f64::NAN)),
        ("dpdrhoe negative everywhere", Box::new(move |t| all(t, Q_CHI, &|x| -x.abs()))),
        ("dpdrhoe times 100", Box::new(move |t| all(t, Q_CHI, &|x| 100.0 * x))),
        ("dpderho NaN everywhere", Box::new(move |t| all(t, Q_KAPPA, &|_| f64::NAN))),
    ];
    let mut files = vec![];
    for (name, f) in cases {
        let mut t = tb::synthetic(m, n, 1e-2);
        f(&mut t);
        let p = format!("{dir}/{}.h5", name.replace(' ', "_"));
        t.write_stellarcollapse(p.as_ref(), 1e18).unwrap();
        files.push((name.to_string(), p));
    }
    // the same values with the axes in the other order and the shape saying so
    {
        let f = hdf5_pure::File::open(&p0).unwrap();
        let mut b = hdf5_pure::FileBuilder::new();
        for d in ["pointsrho", "pointstemp", "pointsye"] {
            b.create_dataset(d).with_i32_data(&f.dataset(d).unwrap().read_i32().unwrap());
        }
        for d in ["logrho", "logtemp", "ye", "energy_shift"] {
            b.create_dataset(d).with_f64_data(&f.dataset(d).unwrap().read_f64().unwrap());
        }
        for d in ["logpress", "logenergy", "dpdrhoe", "dpderho", "mu_e", "mu_p", "mu_n", "Xn", "Xp"] {
            let v = f.dataset(d).unwrap().read_f64().unwrap();
            let mut w = vec![0.0; v.len()];
            for a in 0..n[0] {
                for c in 0..n[1] {
                    for e in 0..n[2] {
                        w[(a * n[1] + c) * n[2] + e] = v[(e * n[1] + c) * n[0] + a];
                    }
                }
            }
            b.create_dataset(d).with_f64_data(&w).with_shape(&[n[0] as u64, n[1] as u64, n[2] as u64]);
        }
        let p = format!("{dir}/axes_reversed.h5");
        std::fs::write(&p, b.finish().unwrap()).unwrap();
        files.push(("axes in the other order (shape 61,41,13 in the file)".into(), p));
    }
    for (name, p) in files {
        let t = match Table::read(p.as_ref(), 1e-2) {
            Err(e) => { println!("{name}: REFUSED: {e}"); continue; }
            Ok(t) => t,
        };
        let t: &'static Table = Box::leak(Box::new(t));
        let y = t0.ln();
        let (e, c, ka) = t.state_t(RHO, y, YE);
        let p1 = t.pressure_at(RHO, y, YE);
        let eos = Eos::Tabulated(Tabulated::new(t, 1e-2, -1.0));
        let (h, cs2) = eos.enthalpy_cs2_t(RHO, p1, YE, y);
        println!("{name}: ACCEPTED. p = {p1:.4e}, eps = {e:.4e}, chi = {c:.3e}, kappa = {ka:.3e}, h = {h:.4}, c_s^2 = {cs2:.3}; p(rho, eps true) = {:.4e}; cold p = {:.4e}, cold Ye = {:.3}; warning about equilibrium: {}", t.pressure_of_eps(RHO, et, YE), t.cold_pressure(RHO), t.cold_ye(RHO), t.without_equilibrium().is_some());
        // a box of gas at rest at that density, three steps in fixed flat space
        let pc = t.cold_pressure(RHO);
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| -> String {
            let mut ft = match tree(eos, 17, |x| [RHO * (1.0 + 0.2 * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) / 0.1).exp()), 0.0, 0.0, 0.0, pc]) { Ok(f) => f, Err(e) => return format!("not started: {e}") };
            for s in 0..3 {
                if let Err(e) = ft.step(0.02) { return format!("step {s}: stopped: {e}"); }
            }
            let f = &ft.fluids[0][0];
            let bad = f.u.iter().filter(|u| u.iter().any(|v| !v.is_finite())).count();
            let c = f.cell_at([0.05, 0.05, 0.05]).unwrap();
            format!("three steps done without a message; {bad} cells not finite, at the centre rho = {:.4e}, p = {:.4e}, v = {:.2e}, T = {:.3e} MeV; budget {:?}", f.q[c][0], f.q[c][4], f.q[c][1], f.temp[c].exp(), ft.budget.cells)
        }));
        println!("     evolved: {}", r.unwrap_or_else(|_| "panicked".into()));
    }
}

pub fn nan() {
    let (n, i) = (f64::NAN, f64::INFINITY);
    println!("ln: NaN -> {:e}, inf -> {:e}, -1 -> {:e}, 0 -> {:e}, 1e-310 -> {:e}", eos::ln(n), eos::ln(i), eos::ln(-1.0), eos::ln(0.0), eos::ln(1e-310));
    println!("exp: NaN -> {:e}, inf -> {:e}, 710 -> {:e}, -800 -> {:e}", eos::exp(n), eos::exp(i), eos::exp(710.0), eos::exp(-800.0));
    println!("pow(NaN, 0.62) = {:e}, pow(NaN, 2) = {:e}, pow(-1, 2) = {:e}, pow(-1e-3, 0.5) = {:e}, pow(inf, 0.5) = {:e}", eos::pow(n, 0.62), eos::pow(n, 2.0), eos::pow(-1.0, 2.0), eos::pow(-1e-3, 0.5), eos::pow(i, 0.5));
    let cold = PiecewisePolytrope::new(100.0, &[2.0], &[]).unwrap();
    let hy = Hybrid { cold, gamma_th: 5.0 / 3.0 };
    println!("cold piecewise polytrope: p(NaN) = {:e}, eps(NaN) = {:e}; hybrid eps(NaN, 1e-4) = {:e}, eps(1e-3, NaN) = {:e}", cold.pressure(n), cold.cold(n).0, hy.eps(n, 1e-4), hy.eps(1e-3, n));
    let t: &'static Table = Box::leak(Box::new(tb::synthetic(model(), [61, 41, 13], 1e-2)));
    let y = 0.0123f64.ln();
    println!("table: p(1.2e-3, T, 0.15) = {:.3e}; p(NaN, T, Ye) = {:.3e}, p(rho, NaN, Ye) = {:.3e}, p(rho, T, NaN) = {:.3e}; ln T(rho, eps = NaN) = {:.3} (lowest {:.3}); p(rho, eps = NaN) = {:.3e}", t.pressure_at(RHO, y, YE), t.pressure_at(n, y, YE), t.pressure_at(RHO, n, YE), t.pressure_at(RHO, y, n), t.y_of_eps(RHO, n, YE), t.ranges()[1].0.ln(), t.pressure_of_eps(RHO, n, YE));
    // a cell whose conserved D, tau or D Ye is NaN, in the evolution
    let eos = Eos::Tabulated(Tabulated::new(t, 1e-2, -1.0));
    let pc = t.cold_pressure(RHO);
    for what in ["D", "S", "tau", "D Ye"] {
        for e in [eos, GammaLaw { gamma: 2.0 }.into()] {
            if what == "D Ye" && !e.is_tabulated() { continue; }
            let mut ft = tree(e, 17, |_| [RHO, 0.0, 0.0, 0.0, pc]).unwrap();
            let f = &mut ft.fluids[0][0];
            let c = f.cell_at([0.05, 0.05, 0.05]).unwrap();
            let far = f.cell_at([0.45, 0.05, 0.05]).unwrap();
            let y0 = if e.is_tabulated() { f.ye[far] } else { 0.0 };
            match what { "D" => f.u[c][0] = f64::NAN, "S" => f.u[c][2] = f64::NAN, "tau" => f.u[c][4] = f64::NAN, _ => f.dye[c] = f64::NAN }
            let mut msg = String::from("no message in 40 steps");
            for s in 0..40 {
                if let Err(x) = ft.step(0.02) { msg = format!("stopped at step {s}: {x}"); break; }
            }
            let f = &ft.fluids[0][0];
            let bad = f.dye.iter().filter(|v| !v.is_finite()).count();
            println!("NaN in {what} of one cell ({}): {}", if e.is_tabulated() { "table" } else { "Gamma-law" }, msg.chars().take(200).collect::<String>());
            if what == "D Ye" {
                println!("     then: cells with D Ye not finite {bad}, Ye there {:.4}, 3 cells away {:.4} (before {:.4}), T there {:.3e} MeV (before 1e-2), sum of D Ye = {}", f.ye[c], f.ye[far], y0, f.temp[c].exp(), f.dye_sum());
            }
        }
    }
}
