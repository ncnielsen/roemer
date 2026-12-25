//! The weight at one point against its definition, through `Z4cGrid::rhs` (runs: `tests/dissipation_weight_runs.rs`; order of
//! accuracy: `tests/convergence_dissipation_weight.rs`).
use super::*;
use crate::spacetime::z4c::{Z4cParams, Z4C_FIELDS, Z_CHI};
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

const N: usize = 17;
const FIELDS: usize = Z4C_FIELDS + 6;
const ON: Z4cParamsOf = |p| p.with_dissipation_weight(DissipationWeight::SqrtChi);
type Z4cParamsOf = fn(Z4cParams) -> Z4cParams;

/// An electromagnetic field in a curved space, χ between about 0.2 and 3, every field varying in every direction.
fn state() -> Z4cGrid {
    let mut g = Z4cGrid::new_with_maxwell(N, 0.3, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(|x| {
        let f = (0.7 * x[0]).sin() * (0.4 * x[1]).cos() + 0.3 * (0.5 * x[2]).sin();
        let s = (1.3 * f).exp();
        ([s * (1.0 + 0.2 * f), 0.05 * s * x[0].cos(), 0.03 * s * f, s * (1.1 - 0.1 * f), 0.04 * s * x[1].sin(), s * 0.9], [0.1 * f, -0.02, 0.03 * x[2].cos(), 0.05, 0.01 * f, -0.07 * f], 1.0 - 0.1 * f, [0.05 * (0.6 * x[2]).sin(), -0.3 * f, 0.02])
    });
    g.fill_em(|x| ([0.3 * x[1].sin(), 0.05 * x[0], 0.1], [0.1 * x[2].cos(), 0.2, -0.25 * (x[0] * x[1]).sin()]));
    for (k, v) in g.raw_mut().iter_mut().enumerate() {
        *v += 1e-3 * ((k % 1013) as f64 * 1.7).sin();
    }
    g
}

fn chi(g: &Z4cGrid, point: usize) -> f64 {
    g.raw()[point * FIELDS + Z_CHI]
}

/// Whether point `p` is in the outer band, which has the radiative condition and no dissipation.
fn band(p: usize) -> bool {
    [p / (N * N), (p / N) % N, p % N].iter().any(|i| *i < 3 || *i >= N - 3)
}

#[test]
fn the_names_and_the_factor() {
    use DissipationWeight::{One, SqrtChi};
    for w in [One, SqrtChi] {
        assert_eq!(DissipationWeight::parse(w.name()), Some(w));
    }
    assert_eq!((DissipationWeight::parse("chi"), DissipationWeight::default()), (None, One));
    for chi in [0.0, -0.0, 1e-300, 1e-6, 0.25, 1.0, 9.0, -1e-9, f64::NAN, f64::NEG_INFINITY] {
        assert_eq!(One.at(chi), 1.0);
        let expected = if chi > 0.0 { chi.sqrt() } else { 0.0 };
        assert_eq!(SqrtChi.at(chi).to_bits(), expected.to_bits(), "{chi}");
    }
    assert_eq!([SqrtChi.at(0.25), SqrtChi.at(9.0)], [0.5, 3.0]);
}

/// The dissipation's part of the right-hand side, rhs(σ) − rhs(0), is √χ times that without the weight, in all 22 fields and the
/// matter's 6, with and without the shift weight (whose whole σ₀ + c_p |β^a| is weighted). The outer band has none.
#[test]
fn the_dissipation_of_every_field_is_multiplied_by_sqrt_chi() {
    let g = state();
    let chis: Vec<f64> = (0..N * N * N).map(|p| chi(&g, p)).collect();
    println!("chi from {:.3} to {:.3}", chis.iter().copied().fold(f64::MAX, f64::min), chis.iter().copied().fold(0.0, f64::max));
    assert!(chis.iter().any(|c| *c < 0.35) && chis.iter().any(|c| *c > 2.0));
    for (sigma, shift) in [(0.1, 0.0), (0.1, 8.0 / 3.0), (0.0, 8.0 / 3.0)] {
        let p = Z4cParams::default().with_ko_shift_weight(shift);
        let (plain, on, none) = (g.rhs(&p, sigma), g.rhs(&ON(p), sigma), g.rhs(&p.with_ko_shift_weight(0.0), 0.0));
        let (mut worst, mut seen) = (0.0f64, [0.0f64; FIELDS]);
        for i in 0..plain.len() {
            let (point, field) = (i / FIELDS, i % FIELDS);
            if band(point) {
                assert_eq!((plain[i].to_bits(), on[i].to_bits()), (none[i].to_bits(), none[i].to_bits()), "field {field} of the band");
                continue;
            }
            let (d, w) = (plain[i] - none[i], on[i] - none[i]);
            // (the differences carry the round-off of the whole rate)
            worst = worst.max((w - chi(&g, point).sqrt() * d).abs() / plain[i].abs().max(none[i].abs()).max(1.0));
            seen[field] = seen[field].max(d.abs());
        }
        println!("sigma {sigma}, shift weight {shift:.3}: off by {worst:.1e} at most; smallest of the fields' largest terms {:.1e}", seen.iter().copied().fold(f64::MAX, f64::min));
        assert!(worst < 1e-14, "{worst:e}");
        assert!(seen.iter().all(|s| *s > 1e-6), "a field without dissipation: {seen:?}");
    }
}

/// Points with χ = 0, −0, χ < 0 or NaN: where the plain dissipation gives a finite rate the weighted one does, and at such a point (its
/// neighbours' weights aside) the rate is that without dissipation.
#[test]
fn a_chi_that_is_not_positive_gives_no_new_nan() {
    let good = state();
    for bad in [0.0, -0.0, -1e-9, -0.3, f64::NAN] {
        let mut g = good.clone();
        let at = |x: usize| (x * N + 8) * N + 8;
        for x in [5, 8] {
            g.raw_mut()[at(x) * FIELDS + Z_CHI] = bad;
        }
        for shift in [0.0, 1.5] {
            let p = Z4cParams::default().with_ko_shift_weight(shift);
            let (plain, on, none) = (g.rhs(&p, 0.3), g.rhs(&ON(p), 0.3), g.rhs(&p.with_ko_shift_weight(0.0), 0.0));
            let new = plain.iter().zip(&on).filter(|(a, b)| a.is_finite() && !b.is_finite()).count();
            assert_eq!(new, 0, "chi = {bad}, shift weight {shift}");
            for i in at(8) * FIELDS..(at(8) + 1) * FIELDS {
                assert!(on[i].to_bits() == none[i].to_bits() || on[i].is_nan() && none[i].is_nan(), "chi = {bad}: {} against {}", on[i], none[i]);
            }
        }
    }
}

/// Without the weight nothing changes, and where χ = 1 the weight changes nothing either.
#[test]
fn a_weight_of_one_changes_no_bit() {
    let mut g = state();
    let bits = |v: Vec<f64>| v.into_iter().map(f64::to_bits).collect::<Vec<_>>();
    g.raw_mut().iter_mut().skip(Z_CHI).step_by(FIELDS).for_each(|c| *c = 1.0);
    for shift in [0.0, 1.5] {
        let p = Z4cParams::default().with_ko_shift_weight(shift);
        assert_eq!(bits(g.rhs(&p, 0.1)), bits(g.rhs(&ON(p), 0.1)));
    }
}

/// `Debug` (texts and records of runs) names the weight only when it is on.
#[test]
fn it_is_printed_only_when_on() {
    let p = Z4cParams::default();
    assert!(!format!("{p:?}").contains("weight: O") && !format!("{p:?}").contains("dissipation_weight"));
    assert!(format!("{:?}", ON(p)).contains("dissipation_weight: SqrtChi"));
}
