use crate::Rng;
use numerical_relativity::hydro::eos::{builtin_names, tabulated as tb, Eos, GammaLaw, Hybrid, PiecewisePolytrope, Tabulated};
use numerical_relativity::hydro::eos::tabulated::Table;
/// p(rho, eps), c_s^2 and the first law, by central differences against the code's functions.
pub fn run() {
    let mut r = Rng(5);
    println!("piecewise polytropes with thermal part (Gamma_th 1.75): 20000 random points and the pieces' edges");
    for name in builtin_names() {
        let Ok(cold) = PiecewisePolytrope::builtin(name) else { continue };
        let hy = Hybrid { cold, gamma_th: 1.75 };
        let eos: Eos = Eos::Hybrid(hy);
        let mut at = (0.0, 0.0, 0.0, 0.0, 0.0, 0, 0.0, 0.0);
        let mut many = 0;
        let (mut cs, mut law, mut back, mut top, mut low) = (0.0f64, 0.0f64, 0.0f64, (0.0f64, 0.0), 1.0f64);
        for _ in 0..20000 {
            let rho = r.l(1e-12, 5e-3);
            let ec = hy.eps(rho, cold.pressure(rho));
            let eps = ec + r.l(1e-6, 1.0);
            let p = |rho: f64, e: f64| eos.pressure(rho, e);
            let (dr, de) = (1e-5 * rho, 1e-5 * eps);
            if cold.piece(rho - dr) != cold.piece(rho + dr) { continue; }
            let p0 = p(rho, eps);
            let chi = (p(rho + dr, eps) - p(rho - dr, eps)) / (2.0 * dr);
            let kap = (p(rho, eps + de) - p(rho, eps - de)) / (2.0 * de);
            let h = 1.0 + eps + p0 / rho;
            let c = (chi + p0 / (rho * rho) * kap) / h;
            let c1 = eos.cs2(rho, p0, eos.enthalpy(rho, p0));
            if (c1 / c - 1.0).abs() > cs { cs = (c1 / c - 1.0).abs(); at = (rho, eps, ec, c, c1, cold.piece(rho), cold.pressure(rho), p0); }
            if (c1 / c - 1.0).abs() > 1e-4 { many += 1; }
            back = back.max((eos.eps(rho, p0) / eps - 1.0).abs());
            // the cold curve: d eps/d rho = p/rho^2
            let f = |x: f64| hy.eps(x, cold.pressure(x));
            let d = (f(rho + dr) - f(rho - dr)) / (2.0 * dr);
            law = law.max((d * rho * rho / cold.pressure(rho) - 1.0).abs());
            let cc = eos.cs2(rho, cold.pressure(rho), 1.0 + ec + cold.pressure(rho) / rho);
            if cc > top.0 { top = (cc, rho); }
            low = low.min(cc);
        }
        println!("  {name:8} c_s^2 against differences {cs:.1e}, first law on the cold curve {law:.1e}, eps(rho, p(rho, eps)) {back:.1e}; largest cold c_s^2 below rho = 5e-3: {:.3} at {:.2e}, least {low:.1e}", top.0, top.1);
        if name == "sly" || name == "ms1b" { println!("      worst c_s^2 at (rho, eps, eps_c, by differences, code, piece, p_c, p) = {at:?}; points off by more than 1e-4: {many}"); }
    }
    let bad = PiecewisePolytrope::new(100.0, &[0.9, 2.0], &[1e-4]);
    println!("first exponent 0.9 with two pieces: {}", match &bad { Ok(c) => format!("accepted; cold eps at rho = 1e-12, 1e-6: {:.3e}, {:.3e}", Hybrid { cold: *c, gamma_th: 1.75 }.eps(1e-12, c.pressure(1e-12)), Hybrid { cold: *c, gamma_th: 1.75 }.eps(1e-6, c.pressure(1e-6))), Err(e) => format!("refused: {e}") });
    let _ = GammaLaw { gamma: 2.0 };
    // tables of the same closed form, spacing as published tables have
    println!("table of a cold polytrope with thermal part: c_s^2 from the file's derivatives against the slope of the interpolated p(rho, eps)");
    for n in [[61usize, 41, 13], [181, 121, 40]] {
        let t: &'static Table = Box::leak(Box::new(tb::synthetic(crate::table::model(), n, 1e-2)));
        let eos = Eos::Tabulated(Tabulated::new(t, 1e-2, -1.0));
        let (mut d, mut inv, mut ex) = (vec![], 0.0f64, vec![]);
        for _ in 0..20000 {
            let (rho, temp, ye) = (r.l(1e-10, 5e-3), r.l(2e-2, 80.0), r.r(0.05, 0.55));
            let y = f64::ln(temp);
            let e = t.eps_at(rho, y, ye);
            inv = inv.max((t.y_of_eps(rho, e, ye) - y).abs());
            let p0 = t.pressure_of_eps(rho, e, ye);
            let (dr, de) = (1e-6 * rho, 1e-6 * e);
            let chi = (t.pressure_of_eps(rho + dr, e, ye) - t.pressure_of_eps(rho - dr, e, ye)) / (2.0 * dr);
            let kap = (t.pressure_of_eps(rho, e + de, ye) - t.pressure_of_eps(rho, e - de, ye)) / (2.0 * de);
            let c = (chi + p0 / (rho * rho) * kap) / (1.0 + e + p0 / rho);
            let (_, c1) = eos.enthalpy_cs2_t(rho, p0, ye, y);
            d.push((c1 / c - 1.0).abs());
            let (pt, et) = crate::table::model().p_eps(rho, temp, ye);
            let (ct, kt) = crate::table::model().chi_kappa(rho, temp, ye);
            ex.push((c1 / ((ct + pt * kt / (rho * rho)) / (1.0 + et + pt / rho)) - 1.0).abs());
        }
        d.sort_by(|a, b| a.total_cmp(b));
        ex.sort_by(|a, b| a.total_cmp(b));
        println!("  {n:?}: difference median {:.1e}, 99 % {:.1e}, largest {:.1e}; against the exact gas: median {:.1e}, largest {:.1e}; T(eps(T)) - T in ln T at most {inv:.1e}", d[10000], d[19800], d[19999], ex[10000], ex[19999]);
        let [(r0, r1), (t0, t1), _] = t.ranges();
        for (what, rho, e) in [("eps half of the lowest", 1e-4, 0.5 * t.eps_at(1e-4, t0.ln(), 0.2)), ("eps ten times the highest", 1e-4, 10.0 * t.eps_at(1e-4, t1.ln(), 0.2)), ("rho a tenth of the lowest", 0.1 * r0, 1e-2), ("rho ten times the highest", 10.0 * r1, 5.0)] {
            println!("    {what}: ln T = {:.3} (table {:.3} to {:.3}), p = {:.3e}, exact gas (Gamma_th part) {:.3e}", t.y_of_eps(rho, e, 0.2), t0.ln(), t1.ln(), t.pressure_of_eps(rho, e, 0.2), { let m = crate::table::model(); let pc = m.k * rho * rho; pc + 2.0 / 3.0 * rho * (e - pc / rho) });
        }
    }
}
