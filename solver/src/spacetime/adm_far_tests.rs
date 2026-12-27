//! The marks of `benchmarks/runs/boson_stars/plan_adm_far_metric_0.14.md`.

use crate::spacetime::z4c::sym6;
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

const DELTA: [f64; 6] = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];

/// AᵀA of a symmetric A.
fn square(a: &[f64; 6]) -> [f64; 6] {
    let mut f = [0.0; 6];
    for i in 0..3 {
        for j in i..3 {
            f[sym6(i, j)] = (0..3).map(|k| a[sym6(k, i)] * a[sym6(k, j)]).sum();
        }
    }
    f
}

/// Schwarzschild, M = 1, isotropic in x′ = A x: γ_ij = ψ(|A x|)⁴ (AᵀA)_ij; the masses (new, present) on the sphere of radius `r`.
fn masses(a: &[f64; 6], r: f64) -> (f64, f64) {
    let f = square(a);
    let n = 49;
    let mut g = Z4cGrid::new(n, 2.6 * r / (n - 1) as f64, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(|x| {
        let y: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| a[sym6(i, j)] * x[j]).sum());
        // (the hole itself is off the sphere by far; keep its centre finite)
        let rr = (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).sqrt().max(0.05 * r);
        let p4 = (1.0 + 0.5 / rr).powi(4);
        (f.map(|c| p4 * c), [0.0; 6], 1.0, [0.0; 3])
    });
    (g.adm_mass_far(r, 24, &f), g.adm_mass(r, 24))
}

#[test]
fn the_mass_does_not_depend_on_the_coordinates_far_away() {
    let scaled = [0.977, 0.0, 0.0, 0.977, 0.0, 0.977];
    // eigenvalues 0.9207, 1.0793 (the xy block) and 1.02
    let sheared = [1.03, 0.0624, 0.0, 0.97, 0.0, 1.02];
    for (name, a) in [("scaled", scaled), ("sheared", sheared)] {
        let m: Vec<(f64, f64)> = [25.0, 50.0, 100.0].iter().map(|&r| masses(&a, r)).collect();
        let err: Vec<f64> = m.iter().map(|v| v.0 - 1.0).collect();
        // error ∝ 1/R: twice the outer value less the inner one
        let (new, old) = (2.0 * m[2].0 - m[1].0, 2.0 * m[2].1 - m[1].1);
        println!("{name}: errors at R = 25, 50, 100: {err:.5?}; extrapolated {new:.5}, with the formula for δ {old:.5}");
        for (e, r) in err.iter().zip([25.0, 50.0, 100.0]) {
            assert!(e.abs() < 2.0 / r, "{name}: error {e} at R = {r}");
        }
        for w in err.windows(2) {
            assert!((1.8..2.2).contains(&(w[0] / w[1])), "{name}: the error falls by {}", w[0] / w[1]);
        }
        assert!((new - 1.0).abs() < 0.005, "{name}: {new}");
        if name == "scaled" {
            assert!((old - 1.0).abs() > 0.01, "the formula for δ is right too ({old}): this tests nothing");
        }
    }
}

#[test]
fn it_is_the_usual_mass_when_the_far_metric_is_delta() {
    let (r, a) = (25.0, DELTA);
    let (new, old) = masses(&a, r);
    assert!((new / old - 1.0).abs() < 1e-12, "{new} against {old}");
}

/// The adjusted superposition's far metric from the data equals the metric very far away, and the head-on's file (its star, distance, speed and
/// coarsest spacing) gives a second mass column; a plain superposition and one star give none.
#[test]
fn the_adjusted_superposition_knows_its_far_metric() {
    use crate::run::registry::InitialData;
    let spec = |superposition: &str, second: &str| {
        let t = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"complex_scalar\"\n[grid]\nspacing = 4.0\npoints = 129\n[complex_scalar]\npotential = \"solitonic\"\nsigma0 = 0.2\n[initial_data]\nkind = \"boson_star\"\n{superposition}[[initial_data.star]]\ncentral_amplitude = 0.17\nposition = [-16.0, 0.0, 0.0]\nvelocity = [0.1, 0.0, 0.0]\n[gauge]\neta = 2.0\n{second}[evolution]\nt_end = 4.0\n[evolution.damping]\nkappa1 = 0.02\n");
        let rf = crate::run::runfile::parse(&t).unwrap();
        crate::run::registry::Registry::builtin().initial_data_of(&rf).unwrap().unwrap()
    };
    let second = "[[initial_data.star]]\ncentral_amplitude = 0.17\nposition = [16.0, 0.0, 0.0]\nvelocity = [-0.1, 0.0, 0.0]\n";
    let one: Box<dyn InitialData> = spec("", "");
    assert!(one.far_metric().is_none(), "one star");
    assert!(spec("superposition = \"plain\"\n", second).far_metric().is_none(), "plain");
    let data = spec("superposition = \"adjusted\"\n", second);
    let f = data.far_metric().expect("adjusted");
    let stars = data.as_any().unwrap().downcast_ref::<crate::initial_data::boson_star::BosonStarSpec>().unwrap().data().unwrap();
    for x in [[1e7, 0.0, 0.0], [0.0, 1e7, 0.0], [-4e6, 5e6, 8e6]] {
        let g = stars.at(x).gamma;
        for c in 0..6 {
            assert!((g[c] - f[c]).abs() < 1e-6, "component {c}: {} against {}", g[c], f[c]);
        }
    }
    let mut g = Z4cGrid::new(129, 4.0, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(|x| {
        let d = stars.at(x);
        (d.gamma, d.k, d.alpha, d.beta)
    });
    for r in [100.0, 200.0] {
        println!("head-on's data, sphere at {r}: M_ADM {:.5}, with the far metric {:.5}", g.adm_mass(r, 16), g.adm_mass_far(r, 16, &f));
    }
    println!("far metric {f:.5?}");
}
