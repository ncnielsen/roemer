//! Convergence of the tabulated equation of state (decision D30; convergence audit of 19 Dec 2026, gap 7).
//!
//! The table tests in `eos::tabulated` use an ideal-gas table, for which the trilinear interpolation in
//! (ln ρ, ln T, Y_e) of ln p and ln ε is exact, so they cannot see the interpolation's order. Here the table is built
//! from a closed form for which it is not exact ([`convergence::EOS_MODEL`]: a cold polytrope plus an ideal-gas
//! thermal part), three tables each with half the node spacing of the one before (Δ ln ρ = Δ ln T = 0.144, 0.072,
//! 0.036 and ΔY_e = 0.05, 0.025, 0.0125). At 2000 fixed points between the nodes: the largest relative error of
//! p(ρ, T, Y_e), ε(ρ, T, Y_e), of the temperature inversions T(ρ, p, Y_e) and T(ρ, ε, Y_e), and of c_s²(ρ, p, Y_e)
//! (the inversion, then χ and κ interpolated). Trilinear interpolation is second order in the spacing, and so is
//! the inversion of the interpolant: the measured orders must be 2.
use numerical_relativity::convergence::{self, EOS_MODEL};
use numerical_relativity::hydro::eos::tabulated::Table;
use numerical_relativity::hydro::eos::{Eos, Tabulated};

/// The largest relative errors at the points: p, ε, T(ρ, p, Y_e), T(ρ, ε, Y_e), c_s²(ρ, p, Y_e).
fn errors(t: &'static Table) -> [f64; 5] {
    let eos = Eos::Tabulated(Tabulated::new(t, 0.1, -1.0));
    let mut worst = [0.0f64; 5];
    for (rho, temp, ye) in convergence::eos_table_points() {
        let (p, eps) = EOS_MODEL.p_eps(rho, temp, ye);
        let (_, cs2) = convergence::eos_model_h_cs2(rho, temp, ye);
        let y = temp.ln();
        let (_, cs2_t) = eos.enthalpy_cs2_y(rho, p, ye);
        let e = [
            t.pressure_at(rho, y, ye) / p - 1.0,
            t.eps_at(rho, y, ye) / eps - 1.0,
            t.y_of_p(rho, p, ye).exp() / temp - 1.0,
            t.y_of_eps(rho, eps, ye).exp() / temp - 1.0,
            cs2_t / cs2 - 1.0,
        ];
        for (w, e) in worst.iter_mut().zip(e) {
            *w = w.max(e.abs());
        }
    }
    worst
}

#[test]
fn tabulated_eos_interpolation_and_inversion_converge_at_second_order() {
    let names = ["p(rho, T, Ye)", "eps(rho, T, Ye)", "T(rho, p, Ye)", "T(rho, eps, Ye)", "c_s^2(rho, p, Ye)"];
    let errs: Vec<[f64; 5]> = (0..3).map(|s| errors(Box::leak(Box::new(convergence::eos_table(s))))).collect();
    let [r, _, _] = convergence::EOS_TABLE_RANGES;
    for (s, e) in errs.iter().enumerate() {
        println!("table spacing d ln rho = d ln T = {:.4}, d Ye = {:.4}: largest relative errors {}", (r.1 / r.0).ln() / (64 << s) as f64, 0.05 / (1 << s) as f64, names.iter().zip(e).map(|(n, v)| format!("{n} {v:.2e}")).collect::<Vec<_>>().join(", "));
    }
    for q in 0..5 {
        let orders: Vec<f64> = errs.windows(2).map(|w| (w[0][q] / w[1][q]).log2()).collect();
        println!("{}: orders {:.2}, {:.2} (expected 2)", names[q], orders[0], orders[1]);
        for o in orders {
            assert!((1.8..2.3).contains(&o), "{}: order {o:.2}, expected 2", names[q]);
        }
    }
}
