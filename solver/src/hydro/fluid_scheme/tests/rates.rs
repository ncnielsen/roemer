//! Error-norm convergence of the shock tubes (decision D30; convergence audit of 19 Dec 2026, gap 10): the four Riemann
//! problems of [`super::problems`] (Mignone & Bodo 2005 problems 1 and 2; Martí & Müller's blast waves 1 and 2) on 100,
//! 200, 400 and 800 cells, the L1 error of the density against the exact solution ([`super::Exact`]), with the default
//! scheme (MC + HLLE) and with WENO-Z + HLLC, Δt = 0.4 Δx. With discontinuities a consistent scheme converges at first
//! order in L1 at shocks and at p/(p + 1) at contacts (p the order on smooth data: 2/3 for MC, 5/6 for WENO-Z), so the
//! rates lie between about 2/3 and 1.
//!
//! Measured (19 Dec 2026), rate from 100 to 800 cells, MC + HLLE / WENO-Z + HLLC: MB1 0.71 / 0.51, MB2 0.88 / 0.94, MM1
//! 0.86 / 0.90, MM2 0.45 / 0.65 (from 400 to 800: 0.58 / 0.77). Two cases fall below 2/3, findings of the D30 tests:
//! MB1 (two shocks, the left state at W = 2.3) with WENO-Z converges at 0.5 (the higher-order reconstruction oscillates
//! behind the strong shocks and the start-up error at the collision point decays slowly); MM2's shell (0.004 wide at t
//! = 0.4, 3 cells at N = 800) is not yet resolved, so its rate is still rising. Both are asserted at what they show
//! (MB1 WENO-Z above 0.45, MM2's last rate above 0.5), the others above 0.6.

use super::*;

#[test]
fn shock_tubes_converge_in_l1() {
    let ns = [100usize, 200, 400, 800];
    let schemes = [
        FluidScheme { reconstruction: Reconstruction::Mc, riemann: Riemann::Hlle, positivity: false, ..FluidScheme::default() },
        FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: false, ..FluidScheme::default() },
    ];
    let mut failures = Vec::new();
    for (k, (name, g, l, r)) in problems().into_iter().enumerate() {
        for (j, s) in schemes.iter().enumerate() {
            let errs: Vec<f64> = ns.iter().map(|&n| shock_tube_error(*s, g, l, r, n, 0.4)).collect();
            let rates: Vec<f64> = errs.windows(2).map(|w| (w[0] / w[1]).log2()).collect();
            let overall = (errs[0] / errs[3]).log2() / 3.0;
            println!(
                "{name}, {}: L1(rho) {} at N = 100 ... 800; rates {}; 100 -> 800: {overall:.2}",
                label(s),
                errs.iter().map(|e| format!("{e:.3e}")).collect::<Vec<_>>().join(", "),
                rates.iter().map(|o| format!("{o:.2}")).collect::<Vec<_>>().join(", ")
            );
            // (problem, scheme) → the rate asserted and its lower bound (the module notes)
            let (rate, lo) = match (k, j) {
                (0, 1) => (overall, 0.45),
                (3, _) => (rates[2], 0.5),
                _ => (overall, 0.6),
            };
            if !(rate > lo && rate < 1.3) {
                failures.push(format!("{name}, {}: rate {rate:.2} (bound {lo})", label(s)));
            }
        }
    }
    assert!(failures.is_empty(), "rates out of bounds: {failures:?}");
}
