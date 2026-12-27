//! The beta processes with one nucleon's final states blocked and with both, at eight points: the table of
//! `verification/neutrino-blocking/RESULTS.md`.
//!
//! ```text
//! cargo run --release -p numerical-relativity --example neutrino_blocking [-- TABLE.h5]
//! ```
//!
//! Without a table (stellarcollapse.org) the chemical potentials are those of the tests' closed form
//! (`model_composition`), whose nucleons are not degenerate. Free rates and opacities in transparent matter (all optical
//! depths 0), in the units of Ruffert, Janka & Schäfer 1996.

use numerical_relativity::hydro::eos::{ln, tabulated, DENSITY_UNIT_CGS, LENGTH_UNIT_CGS};
use numerical_relativity::hydro::neutrinos::{cell_rates, model_composition, nucleons, Leakage};

fn main() {
    let table = std::env::args().nth(1).map(|p| tabulated::load(std::path::Path::new(&p), 0.1).expect("a table of stellarcollapse.org"));
    let rates = |both_nucleons| Leakage { both_nucleons, pair: false, plasmon: false, bremsstrahlung: false, ..Default::default() }.params();
    let (one, both) = (rates(false), rates(true));
    println!("| ρ | T | Y_e | blocked | κ_a(ν_e) | κ_a(ν̄_e) | R_β(ν_e) | R_β(ν̄_e) | Q_β(ν_e) | Q_β(ν̄_e) |");
    println!("|---|---|---|---|---|---|---|---|---|---|");
    let mut notes = Vec::new();
    for (rho, t, ye) in [(1e10, 2.0, 0.3), (1e12, 5.0, 0.1), (1e13, 5.0, 0.1), (1e13, 10.0, 0.3), (1e14, 10.0, 0.1), (1e14, 20.0, 0.06), (1e14, 10.0, 0.55), (5e14, 30.0, 0.1)] {
        let code = rho / DENSITY_UNIT_CGS;
        let c = table.map_or_else(|| model_composition(code, t, ye), |tb| tb.composition_at(code, ln(t), ye));
        let [y_np, y_pn] = nucleons::factors(nucleons::per_state(), rho, t, ye);
        for (p, name) in [(&one, "one"), (&both, "both")] {
            let r = cell_rates(p, code, ln(t), ye, &c, &[0.0; 6], false);
            let k = r.kappa_a.map(|k| k / LENGTH_UNIT_CGS);
            println!("| {rho:.0e} | {t} | {ye} | {name} | {:.3e} | {:.3e} | {:.3e} | {:.3e} | {:.3e} | {:.3e} |", k[0], k[1], r.r_free[0], r.r_free[1], r.q_free[0], r.q_free[1]);
        }
        notes.push(format!("{rho:.0e} {t} {ye}: mu_e {:.6} mu_p {:.6} mu_n {:.6} MeV; both: Y_np {y_np:.6e}, Y_pn {y_pn:.6e}", c[0], c[1], c[2]));
    }
    println!("\nρ in g/cm³, T in MeV, κ_a (number) in 1/cm, R in 1/(cm³ s), Q in MeV/(cm³ s)\n{}", notes.join("\n"));
}
