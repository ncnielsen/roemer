//! The models in the list of operations against the same models asked at each point, as they were written before ([`by_hand`]): the same bits.

use super::*;
use crate::spacetime::matter::{MatterDerivs, MatterPoint};
use crate::fields::complex_scalar::ComplexScalarField;
use crate::fields::proca::ProcaField;
use crate::spacetime::dissipation_weight::DissipationWeight;
use crate::spacetime::matter::{Matter, Maxwell, MaxwellCleaning, ScalarField};
use crate::spacetime::z4c::*;
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;

mod by_hand;

type Model = Arc<dyn Matter>;

/// Each model as it is and as it was, with parameters that change operations (a mass of 1, no damping).
fn models() -> Vec<(Model, Model)> {
    let complex = |potential| -> (Model, Model) { (Arc::new(ComplexScalarField { potential }), Arc::new(by_hand::ComplexScalarField { potential })) };
    let proca = |mu, kappa| -> (Model, Model) { (Arc::new(ProcaField { mu, kappa }), Arc::new(by_hand::ProcaField { mu, kappa })) };
    vec![
        (Arc::new(Maxwell), Arc::new(by_hand::Maxwell)),
        (Arc::new(MaxwellCleaning::new(0.1)), Arc::new(by_hand::MaxwellCleaning { kappa: 0.1 })),
        (Arc::new(MaxwellCleaning::new(0.0)), Arc::new(by_hand::MaxwellCleaning { kappa: 0.0 })),
        (Arc::new(ScalarField), Arc::new(by_hand::ScalarField)),
        complex(Potential::Mini),
        complex(Potential::SelfInteracting { lambda: 100.0 }),
        complex(Potential::Solitonic { sigma0: 0.2 }),
        proca(0.4, 1.0),
        proca(1.0, 0.0),
    ]
}

struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Numbers without any smoothness, with χ of zero and below and points without a shift; `far`: also numbers of 10^−310 to 10^290 and blocks of
/// zeros of either sign.
fn fill(data: &mut [f64], stride: usize, far: bool) {
    let mut r = Random(0x2545_f491_4f6c_dd1d);
    let half = data.len() / 2;
    for (i, u) in data.chunks_mut(stride).enumerate() {
        u.iter_mut().for_each(|u| *u = 0.2 * r.next() - 0.1);
        for diagonal in [Z_GT, Z_GT + 3, Z_GT + 5] {
            u[diagonal] += 1.0;
        }
        u[Z_CHI] = 0.1 + 0.8 * r.next();
        u[Z_ALPHA] = 0.1 + 0.8 * r.next();
        match (r.next() * 20.0) as usize {
            0 => u[Z_CHI] = -0.01 * r.next(),
            1 => u[Z_CHI] = 0.0,
            2 => u[Z_CHI] = 1e-9 * r.next(),
            3 => u[Z_BETA..Z_BETA + 3].copy_from_slice(&[-0.0, 0.0, 0.0]),
            _ => {}
        }
        if far {
            if r.next() < 0.03 {
                u[(r.next() * stride as f64) as usize] *= [1e-290, 1e-310, 1e200, 1e290][(r.next() * 4.0) as usize];
            }
            if i * stride < half {
                (u[Z_THETA], u[Z_GAM], u[Z4C_FIELDS], u[Z4C_FIELDS + 3]) = (0.0, -0.0, -0.0, 0.0);
            }
        }
    }
}

/// Options that change which operations are done, or in what order.
fn options() -> [(Z4cParams, f64); 5] {
    let p = Z4cParams::default().with_damping(0.03, 0.1);
    [
        (p, 0.3),
        (p.with_formulation(Formulation::Bssn).with_shift(Shift::Frozen), 0.0),
        (p.with_formulation(Formulation::Ccz4).with_ko_shift_weight(8.0 / 3.0), 0.2),
        (p.with_formulation(Formulation::Z4cc).with_lapse(Lapse::Harmonic).with_shift(Shift::Harmonic), 0.3),
        (p.with_damping_divided_by_lapse(true).with_lapse(Lapse::Frozen).with_dissipation_weight(DissipationWeight::SqrtChi), 0.3),
    ]
}

/// (values that differ, values compared); two NaN are the same.
fn different(a: &[f64], b: &[f64]) -> (usize, usize) {
    assert_eq!(a.len(), b.len());
    (a.iter().zip(b).filter(|(a, b)| a.to_bits() != b.to_bits() && !(a.is_nan() && b.is_nan())).count(), a.len())
}

#[test]
fn models_in_the_list_have_the_bits_of_the_functions_before() {
    let (n, h) = (11, 0.37);
    let mut r = Random(77);
    let outside: Arc<Vec<Z4cMatter>> = Arc::new(
        (0..n * n * n).map(|_| Z4cMatter { rho: r.next(), s_i: [(); 3].map(|_| r.next() - 0.5), s_ij: [(); 6].map(|_| r.next() - 0.5), s: r.next() }).collect(),
    );
    let mut sum = (0, 0, 0);
    for (now, before) in models() {
        let written = now.written().expect("a built-in model");
        assert_eq!(written.fields(), now.field_names().len());
        assert!(before.written().is_none());
        for (k, (p, eps)) in options().into_iter().enumerate() {
            let boundary = [Z4cBoundary::Sommerfeld, Z4cBoundary::Periodic][k % 2];
            let [mut a, mut b] = [&now, &before].map(|m| Z4cGrid::new_with_matter(n, h, boundary, m.clone()));
            for (far, floor, source) in [(false, None, k == 1), (false, Some(1e-4), true), (true, None, k == 2), (true, Some(0.3), false)] {
                for g in [&mut a, &mut b] {
                    let stride = Z4C_FIELDS + now.field_names().len();
                    fill(g.raw_mut(), stride, far);
                    g.set_source(source.then(|| outside.clone()));
                }
                let (now, before) = (a.rhs_with_floor(&p, eps, floor), b.rhs_with_floor(&p, eps, floor));
                let (d, all) = different(&now, &before);
                assert_eq!(d, 0, "{written:?}, options {k}, far {far}, floor {floor:?}, source {source}: {d} of {all}");
                sum = (sum.0 + d, sum.1 + all, sum.2 + now.iter().filter(|a| a.is_finite() && **a != 0.0).count());
            }
        }
    }
    println!("{} of {} values differ; {} are finite and not zero", sum.0, sum.1, sum.2);
    assert!(sum.2 * 2 > sum.1);
}

/// The same for the functions of [`Matter`], which the constraints and test fields use.
#[test]
fn models_at_a_point_have_the_bits_of_the_functions_before() {
    let mut r = Random(5);
    for (now, before) in models() {
        let nf = now.field_names().len();
        for _ in 0..2000 {
            let mut of = |size: f64| size * (2.0 * r.next() - 1.0);
            let fields: Vec<f64> = (0..nf).map(|_| of(1.0)).collect();
            let near: Vec<[f64; 3]> = (0..nf).map(|_| [(); 3].map(|_| of(1.0))).collect();
            let mut p = MatterPoint::flat(&fields);
            p.gamma = p.gamma.map(|g| g + of(0.4));
            (p.alpha, p.beta, p.ktr) = (0.5 + of(0.4), [(); 3].map(|_| of(1.0)), of(1.0));
            let d = MatterDerivs { dgamma: [(); 3].map(|_| [(); 6].map(|_| of(1.0))), dalpha: [(); 3].map(|_| of(1.0)), dbeta: [(); 3].map(|_| [(); 3].map(|_| of(1.0))), dfields: &near };
            let [a, b] = [&now, &before].map(|m| {
                let mut out = vec![0.0; nf];
                m.rhs(&p, &d, &mut out);
                out.extend(Sources::numbers(&m.stress_energy(&p, &d)));
                out
            });
            assert_eq!(different(&a, &b).0, 0, "{:?}", now.written());
        }
    }
}

#[test]
fn a_model_is_read_back_from_its_line() {
    for (m, _) in models() {
        let m = m.written().unwrap();
        assert_eq!(Written::from_line(&m.line()), Some(m));
    }
    let a = Written::MaxwellCleaning { kappa: 0.1 };
    assert_ne!(a, Written::MaxwellCleaning { kappa: 0.1f64.next_up() });
    assert_eq!(Written::from_line("a-model-of-another-kind 0 0"), None);
    assert_eq!(Written::from_line(""), None);
}

/// The time per point of the right-hand side with each model in the list and asked at each point, on one core, taken in turns; the middle of `NR_REPEAT`
/// (15) each: `RAYON_NUM_THREADS=1 cargo test --release -p roemer-core --lib --features internals matter_speed -- --ignored --nocapture`.
#[test]
#[ignore = "a measurement"]
fn matter_speed() {
    let repeat = std::env::var("NR_REPEAT").ok().and_then(|v| v.parse().ok()).unwrap_or(15);
    let n = 65;
    let points = ((n - 6) * (n - 6) * (n - 6)) as f64;
    for (now, before) in models() {
        let grids = [&now, &before].map(|m| {
            let mut g = Z4cGrid::new_with_matter(n, 0.1, Z4cBoundary::Sommerfeld, m.clone());
            let stride = Z4C_FIELDS + now.field_names().len();
            for (i, u) in g.raw_mut().chunks_mut(stride).enumerate() {
                u.iter_mut().enumerate().for_each(|(f, u)| *u = 1e-3 * ((i * (f + 3)) as f64 * 1e-3).sin());
                [Z_CHI, Z_ALPHA, Z_GT, Z_GT + 3, Z_GT + 5].into_iter().for_each(|f| u[f] += 1.0);
            }
            g
        });
        let mut times = [Vec::new(), Vec::new()];
        for _ in 0..repeat + 1 {
            for (g, t) in grids.iter().zip(&mut times) {
                let start = std::time::Instant::now();
                std::hint::black_box(g.rhs(&Z4cParams::default(), 0.3));
                t.push(start.elapsed().as_secs_f64() * 1e9 / points);
            }
        }
        let [now_ns, before_ns] = times.map(|mut t| {
            t.remove(0);
            t.sort_by(f64::total_cmp);
            t[t.len() / 2]
        });
        println!("{:?}: {now_ns:.0} ns a point in the list, {before_ns:.0} ns asked at each point: {:.2} times faster", now.written().unwrap(), before_ns / now_ns);
    }
}
