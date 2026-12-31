//! Matter written as point functions, as an extension writes it: against the built-in models, bit for bit, and against exact solutions.
#[path = "point_matter/models.rs"]
mod models;

use models::{Exponential, Proca, Scalar, Solitonic};
use roemer_core::fields::complex_scalar::{ComplexScalarField, Potential};
use roemer_core::fields::proca::ProcaField;
use roemer_core::mesh::refinement_tree::RefinedTree;
use roemer_core::spacetime::matter::{Matter, MatterDerivs, MatterPoint, Near, PointMatter, Real, StressEnergy};
use roemer_core::spacetime::z4c::{Gauge, Z4cParams, Z4C_FIELDS, Z_ALPHA, Z_CHI, Z_GT};
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;
use std::time::Instant;

struct Random(u64);
impl Random {
    /// Between −1 and 1.
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / 2f64.powi(52) - 1.0
    }
}

/// Random fields round flat space; with `far`, χ ≤ 0 at some points, no shift at some, and numbers of 10^−310 to 10^290.
fn fill(g: &mut Z4cGrid, far: bool) {
    let (mut r, n) = (Random(7), g.n());
    let stride = g.raw().len() / n.pow(3);
    for u in g.raw_mut().chunks_mut(stride) {
        for (f, v) in u.iter_mut().enumerate() {
            let flat = [Z_CHI, Z_ALPHA, Z_GT, Z_GT + 3, Z_GT + 5].contains(&f);
            *v = f64::from(u8::from(flat)) + 0.2 * r.next();
            if far && r.next() > 0.97 {
                *v = r.next() * 10f64.powf(-10.0 + 300.0 * r.next());
            }
        }
        if far && r.next() > 0.8 {
            u[Z_CHI] = -u[Z_CHI].abs();
        }
        if far && r.next() > 0.5 {
            u[Z_ALPHA + 1..Z_ALPHA + 4].fill(0.0);
        }
    }
}

fn compare(what: &str, a: &[f64], b: &[f64]) {
    let different = a.iter().zip(b).filter(|(a, b)| a.to_bits() != b.to_bits() && !(a.is_nan() && b.is_nan())).count();
    let finite = a.iter().filter(|v| v.is_finite() && **v != 0.0).count();
    println!("{what}: {different} of {} values differ, {finite} of them finite and not zero", a.len());
    assert!(different == 0 && finite > a.len() / 10, "{what}");
}

/// A built-in model and its copy.
fn pairs() -> [(Arc<dyn Matter>, Arc<dyn Matter>); 2] {
    [
        (Arc::new(ComplexScalarField::new(Potential::Solitonic { sigma0: 0.3 })), Arc::new(Solitonic { sigma0: 0.3 })),
        (Arc::new(ProcaField::new(0.7, 0.3)), Arc::new(Proca { mu: 0.7, kappa: 0.3 })),
    ]
}

#[test]
fn a_copy_of_a_built_in_model_gives_its_bits() {
    let p = Z4cParams::default();
    for (own, copy) in pairs() {
        for boundary in [Z4cBoundary::Sommerfeld, Z4cBoundary::Periodic] {
            for far in [false, true] {
                let [a, b] = [&own, &copy].map(|m| {
                    let mut g = Z4cGrid::new_with_matter(21, 0.3, boundary, m.clone());
                    fill(&mut g, far);
                    g
                });
                for (eps_ko, floor) in [(0.0, None), (0.1, None), (0.1, Some(1e-3))] {
                    let what = format!("{} {boundary:?} far {far} dissipation {eps_ko} floor {floor:?}", copy.name());
                    compare(&what, &a.rhs_with_floor(&p, eps_ko, floor), &b.rhs_with_floor(&p, eps_ko, floor));
                }
                if boundary == Z4cBoundary::Sommerfeld && !far {
                    let [a, b] = [a, b].map(|g| g.constraints(2.0));
                    assert_eq!(a, b, "{}: the constraints", copy.name());
                }
            }
        }
    }
}

/// The functions of a model, called at each point.
struct Asked<M>(M);
impl<M: Matter> Matter for Asked<M> {
    fn name(&self) -> &str {
        self.0.name()
    }
    fn field_names(&self) -> &[&'static str] {
        self.0.field_names()
    }
    fn stress_energy(&self, p: &MatterPoint, d: &MatterDerivs) -> StressEnergy {
        self.0.stress_energy(p, d)
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        self.0.rhs(p, d, out)
    }
}

/// Without second derivatives the functions themselves can be called at each point: the same bits as from the list.
#[test]
fn the_list_does_what_the_functions_do() {
    for far in [false, true] {
        let grid = |m: Arc<dyn Matter>| {
            let mut g = Z4cGrid::new_with_matter(17, 0.3, Z4cBoundary::Periodic, m);
            fill(&mut g, far);
            g.rhs(&Z4cParams::default(), 0.0)
        };
        compare("solitonic", &grid(Arc::new(Solitonic { sigma0: 0.3 })), &grid(Arc::new(Asked(Solitonic { sigma0: 0.3 }))));
        compare("proca", &grid(Arc::new(Proca { mu: 0.7, kappa: 0.3 })), &grid(Arc::new(Asked(Proca { mu: 0.7, kappa: 0.3 }))));
        compare("exponential", &grid(Arc::new(Exponential { m: 0.7, wave: false })), &grid(Arc::new(Asked(Exponential { m: 0.7, wave: false }))));
    }
}

/// A stress-energy with derivatives of the fields in it, asked of a `Matter` at each point: the bits of the list, in the rates of the spacetime and in the constraints.
#[test]
fn a_matter_gets_the_derivatives_for_its_stress_energy() {
    let grids = [Arc::new(Scalar { m: 0.7 }) as Arc<dyn Matter>, Arc::new(Asked(Scalar { m: 0.7 }))].map(|m| {
        let mut g = Z4cGrid::new_with_matter(17, 0.3, Z4cBoundary::Sommerfeld, m);
        fill(&mut g, false);
        g
    });
    // (the rates of the model's own fields have second derivatives, which a `Matter` does not get)
    let spacetime = |g: &Z4cGrid| g.rhs(&Z4cParams::default(), 0.0).chunks(Z4C_FIELDS + 2).flat_map(|u| u[..Z4C_FIELDS].to_vec()).collect::<Vec<_>>();
    compare("a scalar field's effect on the spacetime", &spacetime(&grids[0]), &spacetime(&grids[1]));
    let [a, b] = grids.map(|g| g.constraints(2.0));
    assert!(a == b && format!("{a:?}").find("NaN").is_none(), "{a:?} {b:?}");
}

/// Within 3 units in the last place of the standard library's, and the edges.
#[test]
fn own_exponential_and_logarithm() {
    let ulps = |a: f64, b: f64| (a.to_bits() as i64 - b.to_bits() as i64).abs();
    let (mut worst_e, mut worst_l) = (0, 0);
    for i in -70_000..=70_000 {
        let y = i as f64 * 0.010_1;
        if y.abs() < 707.0 {
            worst_e = worst_e.max(ulps(Real::exp(y), f64::exp(y)));
            let x = f64::exp(y);
            // near 1 the logarithm is small: there the error is against 1
            worst_l = worst_l.max(((Real::ln(x) - f64::ln(x)).abs() / f64::ln(x).abs().max(1.0) / f64::EPSILON).ceil() as i64);
        }
    }
    println!("largest difference: exp {worst_e}, ln {worst_l} units in the last place");
    assert!(worst_e <= 3 && worst_l <= 3);
    assert_eq!([Real::exp(-800.0), Real::exp(0.0), Real::exp(800.0)], [0.0, 1.0, f64::INFINITY]);
    assert_eq!([Real::ln(0.0), Real::ln(1.0), Real::ln(f64::INFINITY)], [f64::NEG_INFINITY, 0.0, f64::INFINITY]);
    assert!(<f64 as Real>::ln(-1.0).is_nan() && <f64 as Real>::ln(f64::NAN).is_nan() && <f64 as Real>::exp(f64::NAN).is_nan());
}

/// φ = A cos x cos y cos z cos ωt in a periodic box of flat space, ω² = 3 + m².
#[test]
fn a_massive_standing_wave_converges() {
    let (m, a, t_end) = (1.0f64, 1e-6, 1.0);
    let omega = (3.0 + m * m).sqrt();
    let errors = [33usize, 49, 65].map(|n| {
        let h = 2.0 * std::f64::consts::PI / n as f64;
        let mut g = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Periodic, Arc::new(Scalar { m }));
        g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
        let shape = |g: &Z4cGrid, i: usize, j: usize, k: usize| g.point(i, j, k).map(f64::cos).iter().product::<f64>();
        let each = move || (0..n).flat_map(move |i| (0..n).flat_map(move |j| (0..n).map(move |k| (i, j, k))));
        for (i, j, k) in each() {
            let (at, v) = (g.index(i, j, k) + Z4C_FIELDS, a * shape(&g, i, j, k));
            g.raw_mut()[at] = v;
        }
        let steps = (t_end / (0.25 * h)).ceil();
        let p = Z4cParams::default().with_damping(0.0, 0.0).with_gauge(Gauge::frozen());
        for _ in 0..steps as usize {
            g.step_rk4(t_end / steps, &p, 0.0);
        }
        let e = each().map(|(i, j, k)| (g.raw()[g.index(i, j, k) + Z4C_FIELDS] / a - shape(&g, i, j, k) * (omega * t_end).cos()).abs()).fold(0.0, f64::max);
        println!("n = {n}: largest error of φ/A {e:.3e}");
        e
    });
    let order = |i: usize, r: f64| (errors[i] / errors[i + 1]).ln() / r.ln();
    let orders = [order(0, 49.0 / 33.0), order(1, 65.0 / 49.0)];
    println!("orders {orders:?}");
    assert!(orders.iter().all(|o| *o >= 3.5), "{orders:?}");
}

/// A shell of the massive field about a black hole: the example against the built-in complex scalar field, which has first-order form.
#[test]
fn near_a_black_hole_as_the_complex_scalar_field() {
    // at the same distance from the nearest points of each grid
    let centre = [0.125; 3];
    let differences = [33usize, 49, 65].map(|n| {
        let h = 16.0 / (n - 1) as f64;
        let from = |x: [f64; 3]| std::array::from_fn::<f64, 3, _>(|a| x[a] - centre[a]);
        let radius = |x: [f64; 3]| from(x).iter().map(|v| v * v).sum::<f64>().sqrt();
        let evolved = [Arc::new(Scalar { m: 1.0 }) as Arc<dyn Matter>, Arc::new(ComplexScalarField::new(Potential::Mini))].map(|m| {
            let own = m.field_names().len() == 2;
            let mut g = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, m);
            g.fill_from_adm(|x| {
                let psi = 1.0 + 0.5 / radius(x).max(1e-6);
                let g = psi.powi(4);
                ([g, 0.0, 0.0, g, 0.0, g], [0.0; 6], psi.powi(-2), [0.0; 3])
            });
            for (i, j, k) in (0..n).flat_map(|i| (0..n).flat_map(move |j| (0..n).map(move |k| (i, j, k)))) {
                let (x, at) = (g.point(i, j, k), g.index(i, j, k) + Z4C_FIELDS);
                let r = radius(x);
                let phi = 1e-3 * (-(r - 3.5) * (r - 3.5)).exp();
                g.raw_mut()[at] = phi;
                if !own {
                    let d = from(x).map(|v| -2.0 * (r - 3.5) * phi * v / r);
                    g.raw_mut()[at + 4..at + 7].copy_from_slice(&d);
                }
            }
            let steps = (2.0 / (0.25 * h)).round();
            for _ in 0..steps as usize {
                g.step_rk4(2.0 / steps, &Z4cParams::default(), 0.1);
            }
            g
        });
        let [a, b] = &evolved;
        let (mut e, mut largest) = (0.0f64, 0.0f64);
        for (i, j, k) in (0..n).flat_map(|i| (0..n).flat_map(move |j| (0..n).map(move |k| (i, j, k)))) {
            if (1.5..4.0).contains(&radius(a.point(i, j, k))) {
                let [x, y] = [a, b].map(|g| g.raw()[g.index(i, j, k) + Z4C_FIELDS]);
                e = e.max((x - y).abs());
                largest = largest.max(y.abs());
            }
        }
        println!("n = {n}: largest difference of φ {:.3e} of its largest value", e / largest);
        e / largest
    });
    let orders = [(differences[0] / differences[1]).ln() / 1.5f64.ln(), (differences[1] / differences[2]).ln() / (4.0f64 / 3.0).ln()];
    println!("orders {orders:?}");
    assert!(orders.iter().all(|o| *o >= 3.0), "{orders:?}");
}

#[test]
fn boxes_with_other_parameters_are_refused() {
    let boxes = |inner: f64| {
        let g = |h, m| Z4cGrid::new_with_matter(25, h, Z4cBoundary::Sommerfeld, Arc::new(Scalar { m }));
        RefinedTree::new(vec![vec![(g(0.5, 1.0), [0.0; 3])], vec![(g(0.25, inner), [0.0; 3])]])
    };
    assert!(boxes(1.0).is_ok());
    let e = boxes(1.5).map(|_| ()).unwrap_err().to_string();
    assert!(e.contains("massive-scalar") && e.contains("level 1"), "{e}");
}

/// One field too many.
struct Many;
impl PointMatter for Many {
    fn name(&self) -> &str {
        "many-fields"
    }
    fn field_names(&self) -> &[&'static str] {
        &["f"; 33]
    }
    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        at.stress_energy(T::c(0.0), [T::c(0.0); 3], |_, _| T::c(0.0))
    }
    fn rates<T: Real>(&self, _: &Near<T>, _: &mut [T]) {}
}

#[test]
#[should_panic(expected = "the matter 'many-fields' has 33 fields, and at most 32 can be evolved")]
fn more_fields_than_a_grid_holds_are_refused() {
    Z4cGrid::new_with_matter(9, 0.3, Z4cBoundary::Sommerfeld, Arc::new(Many));
}

/// `cargo test --release -p roemer-core --test point_matter speed -- --ignored --nocapture`, on one thread.
#[test]
#[ignore = "a measurement"]
fn speed() {
    rayon::ThreadPoolBuilder::new().num_threads(1).build_global().unwrap();
    let n = 65;
    let pair = |a: Arc<dyn Matter>, b: Arc<dyn Matter>| {
        let grids = [a, b].map(|m| {
            let mut g = Z4cGrid::new_with_matter(n, 0.3, Z4cBoundary::Sommerfeld, m);
            fill(&mut g, false);
            g.rhs(&Z4cParams::default(), 0.1);
            g
        });
        let mut t = [vec![], vec![]];
        for _ in 0..15 {
            for (g, t) in grids.iter().zip(&mut t) {
                let s = Instant::now();
                std::hint::black_box(g.rhs(&Z4cParams::default(), 0.1));
                t.push(s.elapsed().as_nanos() as f64 / (n - 6).pow(3) as f64);
            }
        }
        t.map(|mut t| {
            t.sort_by(f64::total_cmp);
            t[7]
        })
    };
    let [a, b] = pair(Arc::new(Asked(Scalar { m: 0.5 })), Arc::new(Scalar { m: 0.5 }));
    println!("the example: called at each point {a:.0} ns a point, as a list {b:.0} ns: {:.2} times as fast", a / b);
    for (own, copy) in pairs() {
        let name = copy.name().to_string();
        let [a, b] = pair(own, copy);
        println!("{name}: built in {a:.0} ns a point, copy {b:.0} ns: {:.3} times as fast", a / b);
    }
    for m in [Arc::new(Scalar { m: 0.25 }) as Arc<dyn Matter>, Arc::new(Solitonic { sigma0: 0.4 }), Arc::new(Proca { mu: 0.4, kappa: 0.1 })] {
        let mut t: Vec<f64> = (0..7)
            .map(|_| {
                let s = Instant::now();
                Z4cGrid::new_with_matter(9, 0.3, Z4cBoundary::Sommerfeld, m.clone());
                s.elapsed().as_secs_f64() * 1e3
            })
            .collect();
        t.sort_by(f64::total_cmp);
        println!("{}: written down in {:.2} ms", m.name(), t[3]);
    }
}
