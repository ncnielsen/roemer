//! A field beside a puncture where χ falls to 0 or below: matter is given χ no smaller than the spacetime takes it. The test, and two measurements
//! (`context_ai_assisted_development/08_documentation/matter_chi_floor.md`):
//! `cargo test --release -p roemer-core --test scalar_field_beside_a_puncture -- --ignored --nocapture --test-threads 1`

use numerical_relativity::fields::complex_scalar::{self, ComplexScalarField, Potential};
use numerical_relativity::fields::proca::{self, ProcaField};
use numerical_relativity::spacetime::matter::{Matter, Maxwell, MaxwellCleaning, ScalarField};
use numerical_relativity::spacetime::z4c::*;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;

#[path = "point_matter/models.rs"]
mod written;

const N: usize = 49;
const H: f64 = 1.0 / 3.0;
const HOLE: [f64; 3] = [0.05, 0.03, 0.02];
const STEPS: usize = 48;
const EPS: f64 = 0.1;

fn models() -> Vec<(&'static str, Option<Arc<dyn Matter>>)> {
    let mut all: Vec<(&'static str, Option<Arc<dyn Matter>>)> = vec![
        ("vacuum", None),
        ("Maxwell", Some(Arc::new(Maxwell))),
        ("Maxwell with cleaning", Some(Arc::new(MaxwellCleaning::new(0.1)))),
        ("scalar field", Some(Arc::new(ScalarField))),
        ("complex scalar field", Some(Arc::new(ComplexScalarField::new(Potential::Mini)))),
        ("Proca", Some(Arc::new(ProcaField::new(1.0, 1.0)))),
    ];
    all.push(("the example, as an extension writes it", Some(Arc::new(written::Scalar { m: 1.0 }))));
    all
}

fn points(n: usize) -> impl Iterator<Item = (usize, usize, usize)> {
    (0..n).flat_map(move |i| (0..n).flat_map(move |j| (0..n).map(move |k| (i, j, k))))
}

fn from_hole(x: [f64; 3]) -> ([f64; 3], f64) {
    let d: [f64; 3] = std::array::from_fn(|a| x[a] - HOLE[a]);
    (d, d.iter().map(|v| v * v).sum::<f64>().sqrt())
}

/// A hole of mass 1 at rest, its lapse ψ⁻², and in the first field (with its gradient, where the model has it among its fields) a shell of this amplitude.
fn start(n: usize, m: &Option<Arc<dyn Matter>>, amplitude: f64) -> Z4cGrid {
    let mut g = match m {
        None => Z4cGrid::new(n, H, Z4cBoundary::Sommerfeld),
        Some(m) => Z4cGrid::new_with_matter(n, H, Z4cBoundary::Sommerfeld, m.clone()),
    };
    g.fill_from_adm(|x| {
        let psi: f64 = 1.0 + 0.5 / from_hole(x).1;
        let g = psi.powi(4);
        ([g, 0.0, 0.0, g, 0.0, g], [0.0; 6], psi.powi(-2), [0.0; 3])
    });
    let gradient = m.as_ref().and_then(|m| match m.name() {
        "complex-scalar-field" => Some(4),
        "scalar-field" => Some(2),
        _ => None,
    });
    if m.is_some() {
        // (of Maxwell's field that is E^x, of Proca's Φ: no solution of the constraints, which does not matter here)
        for (i, j, k) in points(n) {
            let (d, r) = from_hole(g.point(i, j, k));
            let at = g.index(i, j, k) + Z4C_FIELDS;
            let phi = amplitude * (-(r - 3.5) * (r - 3.5)).exp();
            g.raw_mut()[at] = phi;
            if let Some(o) = gradient {
                for a in 0..3 {
                    g.raw_mut()[at + o + a] = -2.0 * (r - 3.5) * phi * d[a] / r;
                }
            }
        }
    }
    g
}

fn name(m: &Option<Arc<dyn Matter>>, f: usize) -> String {
    const Z: [&str; Z4C_FIELDS] = [
        "chi", "gt_xx", "gt_xy", "gt_xz", "gt_yy", "gt_yz", "gt_zz", "Khat", "At_xx", "At_xy", "At_xz", "At_yy", "At_yz", "At_zz", "Theta", "Gam_x", "Gam_y", "Gam_z", "alpha",
        "beta_x", "beta_y", "beta_z",
    ];
    if f < Z4C_FIELDS { Z[f].into() } else { m.as_ref().unwrap().field_names()[f - Z4C_FIELDS].into() }
}

/// The first values that are not finite in `of`, by distance from the hole.
fn not_finite(g: &Z4cGrid, m: &Option<Arc<dyn Matter>>, of: &[f64]) -> (usize, String, Option<(usize, usize, usize)>) {
    let st = Z4C_FIELDS + m.as_ref().map_or(0, |m| m.field_names().len());
    let bad: Vec<_> = points(g.n()).filter(|p| of[g.index(p.0, p.1, p.2)..][..st].iter().any(|v| !v.is_finite())).collect();
    let first = bad.iter().copied().min_by(|a, b| from_hole(g.point(a.0, a.1, a.2)).1.total_cmp(&from_hole(g.point(b.0, b.1, b.2)).1));
    let names = first.map_or(String::new(), |p| {
        let row = &of[g.index(p.0, p.1, p.2)..][..st];
        (0..st).filter(|f| !row[*f].is_finite()).map(|f| format!("{}={}", name(m, f), row[f])).collect::<Vec<_>>().join(" ")
    });
    (bad.len(), names, first)
}

fn describe(g: &Z4cGrid, p: (usize, usize, usize)) -> String {
    let u = &g.raw()[g.index(p.0, p.1, p.2)..][..Z4C_FIELDS];
    let chi = u[Z_CHI];
    let c: [f64; 6] = std::array::from_fn(|c| u[Z_GT + c] / chi);
    let det = c[0] * (c[3] * c[5] - c[4] * c[4]) - c[1] * (c[1] * c[5] - c[4] * c[2]) + c[2] * (c[1] * c[4] - c[3] * c[2]);
    format!("point {p:?} at {:?}: chi {chi:e}, alpha {:e}, gt {:?}, det of gamma = gt/chi {det:e}, its root {:e}", g.point(p.0, p.1, p.2), u[Z_ALPHA], &u[Z_GT..Z_GT + 6], det.sqrt())
}

/// The first numbers of each point, those of the spacetime.
fn spacetime(g: &Z4cGrid) -> Vec<u64> {
    points(g.n()).flat_map(|p| g.raw()[g.index(p.0, p.1, p.2)..][..Z4C_FIELDS].iter().map(|v| v.to_bits())).collect()
}

#[test]
fn a_field_stays_finite_where_chi_falls_below_zero() {
    let n = 25;
    let mut vacuum = None;
    let mut lowest = f64::INFINITY;
    for (what, m) in models() {
        for amplitude in [0.0, 1e-3] {
            let mut g = start(n, &m, amplitude);
            for _ in 0..4 {
                g.step_rk4(0.25 * H, &Z4cParams::default(), EPS);
                lowest = lowest.min(g.chi_floor().smallest);
            }
            assert!(g.raw().iter().all(|v| v.is_finite()), "{what}, amplitude {amplitude}");
            if amplitude == 0.0 {
                let now = spacetime(&g);
                assert!(*vacuum.get_or_insert(now.clone()) == now, "{what}: the spacetime of a field that is 0 is not vacuum's");
            }
        }
    }
    assert!(lowest < 0.0, "chi stayed at {lowest}: the test has lost its case");
}

/// What the observers write of `g`, each with its name.
fn observed(g: &Z4cGrid, name: &str) -> Vec<(&'static str, Vec<f64>)> {
    let n = g.n();
    let c = g.constraints(3.0);
    let (ham, mom) = g.constraint_fields(None);
    let inside = |v: &[f64]| points(n).filter(|p| [p.0, p.1, p.2].iter().all(|i| (4..n - 4).contains(i))).map(|(i, j, k)| v[(i * n + j) * n + k]).collect::<Vec<_>>();
    let metric = points(n).flat_map(|(i, j, k)| g.physical_metric_at(i, j, k)).collect();
    let mut all = vec![
        ("the constraints' norms", vec![c.hamiltonian_rms, c.momentum_rms, c.phi_momentum]),
        ("H", inside(&ham)),
        ("|M|", inside(&mom)),
        ("E_ij and B_ij", g.weyl_fields()),
        ("the metric of Psi_4", metric),
        ("Komar's angular momentum", vec![g.komar_angular_momentum_z(1.0, 8)]),
        ("the defect of the Killing vector", g.killing_defect_storage(&[2.0])),
    ];
    match name {
        "Maxwell" | "Maxwell with cleaning" => all.push(("div E and div B", vec![g.divergence_in_ball(Z4C_FIELDS, 2.0), g.divergence_in_ball(Z4C_FIELDS + 3, 2.0)])),
        "complex scalar field" => all.push(("the Noether charge", vec![complex_scalar::noether_charge(g)])),
        "Proca" => {
            all.push(("the Noether charge", vec![proca::noether_charge(g)]));
            all.push(("Gauss' constraint", proca::gauss_constraint_rms(g, 1.0, 2.0).to_vec()));
        }
        _ => {}
    }
    all
}

#[test]
fn what_the_observers_write_is_finite_where_chi_falls_below_zero() {
    let (mut lowest, mut wrong) = (f64::INFINITY, Vec::new());
    for (what, m) in models() {
        let mut g = start(25, &m, 1e-3);
        for step in 0..4 {
            lowest = lowest.min(g.chi_floor().smallest);
            wrong.extend(observed(&g, what).into_iter().filter(|w| !w.1.iter().all(|v| v.is_finite())).map(|w| format!("{what}, step {step}: {}", w.0)));
            g.step_rk4(0.25 * H, &Z4cParams::default(), EPS);
        }
    }
    assert!(lowest < 0.0, "chi stayed at {lowest}: the test has lost its case");
    assert!(wrong.is_empty(), "not finite: {wrong:#?}");
}

/// One step as `step_rk4` does it, and after each right-hand side what is not finite in it.
#[test]
#[ignore = "a measurement"]
fn which_number_is_the_first() {
    let (dt, p) = (0.25 * H, Z4cParams::default());
    for (what, m) in models() {
        for amplitude in [0.0, 1e-3] {
            let mut g = start(N, &m, amplitude);
            println!("== {what}, amplitude {amplitude}: {N}³, h {H}, hole {HOLE:?}, dt {dt}");
            let (mut seen, mut low, mut lowest) = (false, None, f64::INFINITY);
            for step in 1..=STEPS {
                let mut by_hand = g.clone();
                let y = g.raw().to_vec();
                let mut sum = vec![0.0; y.len()];
                let mut stage = g.clone();
                for (s, (w, ahead)) in [(1.0, 0.5), (2.0, 0.5), (2.0, 1.0), (1.0, 0.0)].into_iter().enumerate() {
                    let below = points(N).filter(|p| stage.raw()[stage.index(p.0, p.1, p.2) + Z_CHI] <= 0.0).collect::<Vec<_>>();
                    lowest = points(N).map(|p| stage.raw()[stage.index(p.0, p.1, p.2) + Z_CHI]).fold(lowest, f64::min);
                    if let (None, Some(b)) = (low, below.first()) {
                        low = Some((step, s + 1));
                        println!("   chi <= 0 first in the state of step {step}, stage {}: {} points; {}", s + 1, below.len(), describe(&stage, *b));
                    }
                    let k = stage.rhs(&p, EPS);
                    if !seen {
                        let state = not_finite(&stage, &m, stage.raw());
                        let rate = not_finite(&stage, &m, &k);
                        if state.0 > 0 {
                            println!("   the STATE is not finite in step {step}, stage {}: {} points: {}", s + 1, state.0, state.1);
                        }
                        if rate.0 > 0 {
                            seen = true;
                            println!("   first not finite: the RATE in step {step}, stage {}: {} points: {}\n   {}", s + 1, rate.0, rate.1, describe(&stage, rate.2.unwrap()));
                        }
                    }
                    for i in 0..y.len() {
                        sum[i] += w * k[i];
                        stage.raw_mut()[i] = y[i] + ahead * dt * k[i];
                    }
                }
                by_hand.raw_mut().iter_mut().zip(&sum).for_each(|(v, a)| *v += dt / 6.0 * a);
                g.step_rk4(dt, &p, EPS);
                if step <= 3 {
                    // the project's step is this one (but for the rounding of the sum, and what it does at its end)
                    let d = g.raw().iter().zip(by_hand.raw()).map(|(a, b)| if a.is_nan() && b.is_nan() { 0.0 } else { (a - b).abs() }).fold(0.0, f64::max);
                    println!("   step {step}: step_rk4 and the step written out here differ by at most {d:e}");
                }
                if step == STEPS {
                    let e = not_finite(&g, &m, g.raw());
                    println!("   after {STEPS} steps: {} of {} points not finite; smallest chi seen {lowest:e}", e.0, N * N * N);
                }
            }
        }
    }
}

/// Three nested boxes about a hole of mass 1 at rest with the resolution that the guide asks for, 10 cells per mass, and more; the field has amplitude 0.
#[test]
#[ignore = "a measurement"]
fn at_the_resolution_of_the_guide() {
    // cells per mass, and the hole's place in cells of the finest box
    let half = [0.5; 3];
    let (small, other) = ([0.15, 0.09, 0.06], [0.3, 0.2, 0.4]);
    let mut failed = 0;
    for (cells, place) in [(10.0, half), (10.0, small), (10.0, other), (16.0, half), (16.0, small)] {
        let mut vacuum = None;
        for (what, m) in models() {
            let (n, finest) = (25, 1.0 / cells);
            let hole = place.map(|c| c * finest);
            let grids = (0..3).map(|l| {
                let h = finest * f64::from(1u32 << (2 - l));
                let g = match &m {
                    None => Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld),
                    Some(m) => Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, m.clone()),
                };
                vec![(g, [0.0; 3])]
            });
            let mut r = RefinedTree::new(grids.collect()).unwrap();
            r.fill_from_adm(|x| {
                let d = (0..3).map(|a| (x[a] - hole[a]).powi(2)).sum::<f64>().sqrt();
                let psi: f64 = 1.0 + 0.5 / d;
                let g = psi.powi(4);
                ([g, 0.0, 0.0, g, 0.0, g], [0.0; 6], psi.powi(-2), [0.0; 3])
            });
            let dt = finest * 4.0 * 0.25;
            let (mut lowest, mut when, mut stopped) = (f64::INFINITY, 0.0, None);
            for s in 1..=(4.0 / dt) as usize {
                r.step(dt, &Z4cParams::default(), EPS);
                let c = r.levels.iter().flatten().map(|b| b.grid.chi_floor().smallest).fold(f64::INFINITY, f64::min);
                if c < lowest {
                    (lowest, when) = (c, s as f64 * dt);
                }
                let bad = r.levels.iter().flatten().map(|b| b.grid.raw().iter().filter(|v| !v.is_finite()).count()).sum::<usize>();
                if bad > 0 {
                    stopped = Some((s as f64 * dt, bad));
                    break;
                }
            }
            let now: Vec<u64> = r.levels.iter().flatten().flat_map(|b| spacetime(&b.grid)).collect();
            let differ = vacuum.get_or_insert(now.clone()).iter().zip(&now).filter(|(a, b)| a != b).count();
            failed += (stopped.is_some() || differ > 0) as usize;
            println!("{differ} values of the spacetime differ from vacuum's; {cells} cells per mass, hole {place:?} cells off a point, {what}: smallest chi after a step {lowest:e} at t = {when}; {}",
                stopped.map_or("finite to t = 4".to_string(), |(t, n)| format!("{n} VALUES NOT FINITE at t = {t}")));
        }
    }
    assert_eq!(failed, 0);
}
