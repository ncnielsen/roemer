//! Both nucleons' final states in the beta processes: the criteria of `verification/neutrino-blocking/PLAN.md` (2 to 7, 9, 11
//! and 12; 8 is in `reference_points_tests.rs`, 10 in the GPU crate).

use super::nucleons::{factors, final_states, ideal_excess, per_state, M_N_C2};
use super::tests::{composition, flat_tree, hot_sphere, leak_table, lost_equals_carried, ruffert};
use super::*;
use crate::hydro::eos::ln;
use crate::hydro::fluid_options::FluidOptions;
use crate::hydro::fluid_tree::FluidTree;
use crate::spacetime::z4c::Z4cParams;

const GAMMA_32: f64 = 0.886226925452758;

fn ideal_eta(r: f64) -> f64 {
    ln(r) + ideal_excess(r)
}

fn both() -> Leakage {
    Leakage { both_nucleons: true, ..Default::default() }
}

/// ∫₀^∞ x^{1/2} g(x) dx/Γ(3/2) for a g that is smooth on the scale 1 and vanishes above `top`: x = t², and the trapezoidal
/// rule, which converges exponentially for the even function 2t² g(t²).
fn momenta(top: f64, g: impl Fn(f64) -> f64) -> f64 {
    let h = 0.2 / top.sqrt().max(8.0);
    let n = (top.sqrt() / h) as usize + 1;
    (1..=n).map(|i| (i as f64 * h).powi(2)).map(|x| 2.0 * x * g(x)).sum::<f64>() * h / GAMMA_32
}
/// F_{1/2}(η)/Γ(3/2).
fn half(eta: f64) -> f64 {
    momenta(eta.max(0.0) + 60.0, |x| 1.0 / ((x - eta).exp() + 1.0))
}
/// The η of a given F_{1/2}(η)/Γ(3/2), by bisection of the integral.
fn eta_by_bisection(r: f64) -> f64 {
    let (mut lo, mut hi) = (r.ln() - 1.0, r.ln().max(0.0) + 2.0 * r.powf(2.0 / 3.0) + 1.0);
    while hi - lo > 1e-13 * hi.abs().max(1.0) {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if half(mid) < r { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}
/// The number of places of each nucleon's species, n_Q/N_A in g/cm³, from B6 of ILEAS, written out again.
fn density_of_states(t: f64) -> f64 {
    let hc = 1.23984198e-10f64;
    4.0 * std::f64::consts::PI / hc.powi(3) * (2.0 * M_N_C2 * t).powf(1.5) * GAMMA_32 / 6.02214076e23
}
/// Y_np = ∫ f_n (1 − f_p) and Y_pn = ∫ f_p (1 − f_n) over the momenta, per baryon; the degeneracies with them.
fn by_quadrature(rho: f64, t: f64, ye: f64) -> ([f64; 2], [f64; 2]) {
    let x = rho / density_of_states(t);
    let (en, ep) = (eta_by_bisection((1.0 - ye) * x), eta_by_bisection(ye * x));
    let top = en.max(ep).max(0.0) + 60.0;
    let f = |x: f64, eta: f64| 1.0 / ((x - eta).exp() + 1.0);
    let free = |x: f64, eta: f64| 1.0 / ((eta - x).exp() + 1.0);
    ([momenta(top, |e| f(e, en) * free(e, ep)) / x, momenta(top, |e| f(e, ep) * free(e, en)) / x], [en, ep])
}

const DENSITIES: [f64; 9] = [1e8, 1e10, 1e11, 1e12, 1e13, 5e13, 1e14, 3e14, 1e15];
const TEMPERATURES: [f64; 5] = [1.0, 3.0, 8.0, 20.0, 50.0];
const FRACTIONS: [f64; 12] = [0.03, 0.1, 0.25, 0.4, 0.499, 0.4999, 0.49996, 0.5, 0.50001, 0.5002, 0.55, 0.6];

fn states() -> impl Iterator<Item = (f64, f64, f64)> {
    DENSITIES.into_iter().flat_map(|r| TEMPERATURES.into_iter().flat_map(move |t| FRACTIONS.into_iter().map(move |y| (r, t, y))))
}

/// Criterion 2.
#[test]
fn degeneracy_of_an_ideal_gas_against_the_integral() {
    // F_{1/2}(0) = (1 − 2^{−1/2}) ζ(3/2) Γ(3/2) in closed form
    assert!((half(0.0) / ((1.0 - 0.5f64.sqrt()) * 2.612375348685488) - 1.0).abs() < 1e-14);
    let mut worst = (0.0f64, 0.0);
    for k in 0..=1700 {
        let eta = -25.0 + 0.25 * k as f64;
        let e = (ideal_eta(half(eta)) - eta).abs();
        if e > worst.0 {
            worst = (e, eta);
        }
    }
    println!("degeneracy of an ideal gas, eta from -25 to 400: largest error {:.2e}, at {}", worst.0, worst.1);
    assert!(worst.0 < 1e-9);
}

/// Criteria 3, 5, 6 and 7; how far today's one factor is from the balance.
#[test]
fn final_states_of_both_nucleons_against_the_integrals() {
    let c = per_state();
    let (mut worst, mut limit, mut mirror, mut balance, mut today) = ((0.0f64, (0.0, 0.0, 0.0)), 0.0f64, 0.0f64, 0.0f64, (1.0f64, (0.0, 0.0, 0.0)));
    let (mut n, mut strong) = (0, 0);
    let p = Leakage::default().params();
    for (rho, t, ye) in states() {
        let got = factors(c, rho, t, ye);
        let (want, [en, ep]) = by_quadrature(rho, t, ye);
        for k in 0..2 {
            assert!(got[k] >= 0.0 && got[k] <= [1.0 - ye, ye][k], "{rho:e} {t} {ye}: {got:?}");
            if want[k] > 1e-200 {
                let e = (got[k] / want[k] - 1.0).abs();
                if e > worst.0 {
                    worst = (e, (rho, t, ye));
                }
                n += 1;
            }
        }
        let other = factors(c, rho, t, 1.0 - ye);
        mirror = mirror.max((got[0] / other[1] - 1.0).abs());
        let x = c * rho / t.powf(1.5);
        let delta = ideal_eta(ye * x) - ideal_eta((1.0 - ye) * x);
        if got[0].min(got[1]) > 1e-200 {
            // the exponent as the program has it (beside Y_e = ½ the difference is lost in rounding there)
            let exact = if (2.0 * ye - 1.0).abs() < 1e-4 { ep - en } else { delta };
            let e = (got[1] / got[0] / exact.exp() - 1.0).abs();
            if (2.0 * ye - 1.0).abs() >= 1e-4 {
                balance = balance.max(e);
            } else {
                assert!(e < 1e-9, "{rho:e} {t} {ye}: {e:e}");
            }
        }
        if (ep - en).abs() > 20.0 {
            strong += 1;
            let (big, small) = if ye < 0.5 { (got[0], got[1]) } else { (got[1], got[0]) };
            let d = (1.0 - 2.0 * ye).abs();
            limit = limit.max((big / d - 1.0).abs());
            if small > 1e-200 {
                limit = limit.max((small / (d * (-(ep - en).abs()).exp()) - 1.0).abs());
            }
        }
        // today: the factors behind the absorption opacities, with the model's composition
        let cm = composition(rho / DENSITY_UNIT_CGS, t, ye);
        let one = cell_rates(&p, rho / DENSITY_UNIT_CGS, ln(t), ye, &cm, &[0.0; 6], true);
        let two = cell_rates(&both().params(), rho / DENSITY_UNIT_CGS, ln(t), ye, &cm, &[0.0; 6], true);
        for k in 0..2 {
            let ratio = two.kappa_a[k] / one.kappa_a[k];
            if ratio < today.0 {
                today = (ratio, (rho, t, ye));
            }
        }
    }
    println!(
        "both nucleons' factors at {n} values against the integrals over the momenta: largest relative difference {:.2e} at {:?}; {strong} states with |eta_n - eta_p| > 20: from the limits {limit:.2e}; Y_np(Ye) and Y_pn(1 - Ye) {mirror:.2e}; Y_pn/Y_np and exp(eta_p - eta_n) {balance:.2e}; smallest ratio of an absorption opacity to today's {:.2e} at {:?}",
        worst.0, worst.1, today.0, today.1
    );
    assert!(worst.0 < 1e-7 && limit < 1e-6 && mirror < 1e-9 && balance < 1e-12);
    assert!(strong > 10);
}

/// Criterion 4.
#[test]
fn both_factors_are_the_free_fractions_in_dilute_matter() {
    let (one, two) = (Leakage::default().params(), both().params());
    let (mut worst, mut rates, mut n, mut least) = (0.0f64, 0.0f64, 0, 1.0f64);
    for rho in [1e5, 1e7, 1e9, 1e10] {
        for t in TEMPERATURES {
            for ye in FRACTIONS {
                let x = rho / density_of_states(t);
                let missing = [ye * x / 8f64.sqrt(), (1.0 - ye) * x / 8f64.sqrt()];
                if missing[0].max(missing[1]) > 1e-3 {
                    continue;
                }
                n += 1;
                least = least.min(missing[0].min(missing[1]));
                let y = factors(per_state(), rho, t, ye);
                for k in 0..2 {
                    let gone = 1.0 - y[k] / [1.0 - ye, ye][k];
                    // (what is left of 1 − … in rounding)
                    worst = worst.max(((gone - missing[k]).abs() - 1e-11).max(0.0) / missing[k]);
                }
                let c = composition(rho / DENSITY_UNIT_CGS, t, ye);
                for tau in [[0.0; 6], [0.2, 0.5, 1.0, 0.3, 0.8, 2.0]] {
                    let [a, b] = [&one, &two].map(|p| cell_rates(p, rho / DENSITY_UNIT_CGS, ln(t), ye, &c, &tau, false));
                    let all = |r: &CellRates| [&r.kappa[..], &r.kappa_a, &r.kappa_s, &r.r_free, &r.q_free, &r.r_eff, &r.q_eff].concat();
                    for (u, v) in all(&a).into_iter().zip(all(&b)).filter(|(u, _)| *u != 0.0) {
                        rates = rates.max((v / u - 1.0).abs() / (2.0 * missing[0].max(missing[1]) + 1e-11));
                    }
                }
            }
        }
    }
    println!("dilute matter, {n} states (the missing part from {least:.1e}): the missing part against n/(2^1.5 n_Q), largest relative difference {worst:.2e}; rates and opacities differ from today's by {rates:.2} of twice that part");
    assert!(n > 100 && worst < 0.01 && rates < 1.0);
}

/// Criterion 9.
#[test]
fn rates_with_both_nucleons_match_the_published_formulas() {
    let two = both().params();
    let (mut worst, mut n) = (0.0f64, 0);
    for rho in [1e8, 3e10, 1e12, 2e13, 3e14, 8e14] {
        for t in [0.3, 1.0, 4.0, 12.0, 40.0] {
            for ye in [0.03, 0.1, 0.27, 0.45, 0.5, 0.55] {
                let c = composition(rho / DENSITY_UNIT_CGS, t, ye);
                let (y, _) = by_quadrature(rho, t, ye);
                for tau in [[0.0; 6], [0.2, 0.5, 1.0, 0.3, 0.8, 2.0], [30.0, 50.0, 80.0, 40.0, 70.0, 120.0]] {
                    let r = cell_rates(&two, rho / DENSITY_UNIT_CGS, ln(t), ye, &c, &tau, false);
                    let (k, rf, qf, re, qe) = ruffert(rho, t, ye, &c, &tau, Some(y));
                    let got = [&r.kappa.map(|k| k / LENGTH_UNIT_CGS)[..], &r.r_free, &r.q_free, &r.r_eff, &r.q_eff].concat();
                    for (a, b) in got.into_iter().zip([&k[..], &rf, &qf, &re, &qe].concat()) {
                        worst = worst.max(if a == b { 0.0 } else { (a / b - 1.0).abs() });
                    }
                    n += 1;
                }
            }
        }
    }
    println!("rates with both nucleons blocked at {n} states against Ruffert et al. (1996) with the integrals' factors: largest relative difference {worst:.2e}");
    assert!(worst < 1e-7, "{worst:e}");
}

/// Criterion 11, a dense transparent gas: the leakage's step against the one-zone equations with the rates written out a
/// second time; and Y_e with one nucleon blocked.
#[test]
fn a_dense_transparent_gas_with_both_nucleons_follows_the_one_zone_equations() {
    let tb = leak_table();
    let (rho_cgs, ye0) = (1e13, 0.3);
    let rho = rho_cgs / DENSITY_UNIT_CGS;
    let rhs = |ye: f64, eps: f64| {
        let y = tb.y_of_eps(rho, eps, ye);
        let (_, _, _, re, qe) = ruffert(rho_cgs, y.exp(), ye, &tb.composition_at(rho, y, ye), &[0.0; 6], Some(by_quadrature(rho_cgs, y.exp(), ye).0));
        let r = M_U_CGS * TIME_UNIT_CGS / DENSITY_UNIT_CGS * (re[1] - re[0]);
        let q = -MEV_ERG * TIME_UNIT_CGS / (DENSITY_UNIT_CGS * C_CGS * C_CGS) * (qe[0] + qe[1] + 4.0 * qe[2]);
        (r / rho, q / rho)
    };
    let eps0 = tb.eps_at(rho, ln(5.0), ye0);
    let (r0, _) = rhs(ye0, eps0);
    let t_end = 0.1 * ye0 / r0.abs();
    let (mut ye, mut eps) = (ye0, eps0);
    let dt = t_end / 200.0;
    for _ in 0..200 {
        let k1 = rhs(ye, eps);
        let k2 = rhs(ye + 0.5 * dt * k1.0, eps + 0.5 * dt * k1.1);
        let k3 = rhs(ye + 0.5 * dt * k2.0, eps + 0.5 * dt * k2.1);
        let k4 = rhs(ye + dt * k3.0, eps + dt * k3.1);
        ye += dt / 6.0 * (k1.0 + 2.0 * k2.0 + 2.0 * k3.0 + k4.0);
        eps += dt / 6.0 * (k1.1 + 2.0 * k2.1 + 2.0 * k3.1 + k4.1);
    }
    let run = |lk: Leakage, steps: usize| {
        let p = lk.params();
        // (the tree starts at the table's cold Y_e; `set_ye` keeps the temperature)
        let pr = tb.pressure_at(rho, ln(5.0), tb.cold_ye(rho));
        let mut ft = FluidTree::new(flat_tree(&[vec![(9, 0.1, [0.0; 3])]]), FluidOptions::new(Eos::Tabulated(crate::hydro::eos::Tabulated::new(tb, 1e-3, ye0)), 1e-14), |_| [rho, 0.0, 0.0, 0.0, pr], Z4cParams::default(), 0.1, true).unwrap();
        ft.set_ye(|_| ye0).unwrap();
        ft.enable_leakage(lk).unwrap();
        let f = &mut ft.fluids[0][0];
        let c = f.idx(4, 4, 4);
        f.tau.fill([0.0; 6]);
        let start = (f.ye[c], tb.eps_at(rho, f.temp[c], f.ye[c]));
        assert!((start.1 / eps0 - 1.0).abs() < 1e-6 && (start.0 - ye0).abs() < 1e-12, "{start:?}, {eps0}");
        for _ in 0..steps {
            apply_sources(f, &p, t_end / steps as f64);
            f.update_primitives().unwrap();
        }
        (f.ye[c], tb.eps_at(rho, f.temp[c], f.ye[c]))
    };
    let error = |a: (f64, f64)| ((a.0 - ye).abs() / (ye - ye0).abs(), (a.1 - eps).abs() / (eps - eps0).abs());
    let (a, b, today) = (error(run(both(), 50)), error(run(both(), 100)), run(Leakage::default(), 100).0);
    println!(
        "transparent gas of {rho_cgs:e} g/cm^3, 5 MeV, Ye {ye0}, t = {:.3e} s: Ye {ye:.6} with both nucleons blocked, {today:.6} with one; errors of the step (of the change of Ye, of the energy) {:.2e} {:.2e} in 50 steps, {:.2e} {:.2e} in 100",
        t_end * TIME_UNIT_CGS,
        a.0,
        a.1,
        b.0,
        b.1
    );
    assert!(b.0 < 0.02 && b.1 < 0.02 && a.0 / b.0 > 1.6 && a.1 / b.1 > 1.6, "{a:?} {b:?}");
    assert!(today < ye && ye < ye0);
}

/// Criterion 11, the hot sphere on two levels; and the change of Y_e in it with one and with both.
#[test]
fn a_hot_sphere_with_both_nucleons_loses_what_the_neutrinos_carry() {
    lost_equals_carried(both());
    let change = |lk: Option<Leakage>| {
        let mut ft = hot_sphere(2, lk);
        let y0 = ft.total_ye();
        for _ in 0..8 {
            ft.step(0.025).unwrap();
        }
        (ft.total_ye() - y0) / y0
    };
    let base = change(None);
    println!("hot sphere to t = 0.2: relative change of the lepton number {:.4e} with one nucleon blocked, {:.4e} with both (without neutrinos {base:.1e}, taken off)", change(Some(Leakage::default())) - base, change(Some(both())) - base);
}

/// A13 and A14 where both nucleons are equally many, and where nothing is left of one side.
#[test]
fn final_states_at_the_edges() {
    let [a, b] = final_states(0.0, 0.0, 0.3);
    assert_eq!([a, b], [0.3, 0.3]);
    // the series and the formula meet
    for delta in [1e-3f64, -1e-3] {
        let (s, f) = (final_states(delta * 0.4, delta * (1.0 - 1e-12), 0.4), final_states(delta * 0.4, delta, 0.4));
        assert!((s[0] / f[0] - 1.0).abs() < 1e-11 && (s[1] / f[1] - 1.0).abs() < 1e-11, "{s:?} {f:?}");
    }
    // far beyond the range of the exponential
    assert_eq!(final_states(-0.9, -5000.0, 1.8e-4), [0.9, 0.0]);
    assert_eq!(final_states(0.9, 5000.0, 1.8e-4), [0.0, 0.9]);
    for ye in [1e-12, 0.0, 1.0] {
        let y = factors(per_state(), 1e14, 5.0, ye);
        assert!(y.iter().all(|v| (0.0..=1.0).contains(v)), "{ye}: {y:?}");
    }
}

/// `nucleon_blocking` reaches the rates of both schemes, is `"one"` where a file does not say it, and is refused where it would do nothing.
#[test]
fn the_key_reaches_the_rates() {
    let read = |text: &str| super::piece::parse(&text.parse().unwrap());
    for scheme in ["leakage", "m1"] {
        for (line, both) in [("", false), ("nucleon_blocking = \"one\"", false), ("nucleon_blocking = \"both\"", true)] {
            assert_eq!(read(&format!("scheme = \"{scheme}\"\n{line}")).unwrap().rates().both_nucleons, both, "{scheme} {line}");
        }
        let e = read(&format!("scheme = \"{scheme}\"\nprocesses = [\"pair\"]\nnucleon_blocking = \"both\"")).unwrap_err();
        assert!(e.contains("nucleon_blocking has no effect"), "{e}");
    }
}
