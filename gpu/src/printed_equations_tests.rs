//! The right-hand side printed from the equations' one text ([`numerical_relativity::spacetime::card`]) against the kernel written by hand:
//! the same bits, for every kind of option, in vacuum and with matter.

use super::*;
use numerical_relativity::fields::complex_scalar::{ComplexScalarField, Potential};
use numerical_relativity::fields::proca::ProcaField;
use numerical_relativity::spacetime::cosmology::fluid::Radiation;
use numerical_relativity::spacetime::matter::{Maxwell, MaxwellCleaning, ScalarField};
use numerical_relativity::spacetime::z4c::*;

struct Random(u64);

impl Random {
    /// In [0, 1).
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    /// One of 0 … n − 1.
    fn of(&mut self, n: usize) -> usize {
        (self.next() * n as f64) as usize
    }
}

/// Numbers without any smoothness, with what a kernel may treat apart: χ of zero and below, no shift (also as −0), or none along one axis. With `far`
/// also numbers so small or so large that a quotient by the inverse would be wrong, and blocks of zeros of either sign.
fn fields(r: &mut Random, n: usize, nf: usize, far: bool) -> Vec<f64> {
    let mut d: Vec<f64> = (0..nf * n * n * n).map(|_| 0.2 * r.next() - 0.1).collect();
    for p in d.chunks_mut(nf) {
        for diagonal in [1, 4, 6] {
            p[diagonal] += 1.0;
        }
        p[0] = 0.1 + 0.8 * r.next();
        p[18] = 0.1 + 0.8 * r.next();
        match r.of(20) {
            0 => p[0] = -0.01 * r.next(),
            1 => p[0] = 0.0,
            2 => p[0] = 1e-9 * r.next(),
            _ => {}
        }
        match r.of(10) {
            0 => p[19..22].fill(0.0),
            1 => p[19..22].copy_from_slice(&[-0.0, 0.0, 0.0]),
            2 => p[20] = 0.0,
            _ => {}
        }
        if far && r.of(12) == 0 {
            let f = 1 + r.of(21);
            p[f] *= [1e-290, 1e-310, 1e200, 1e290][r.of(4)];
        }
    }
    if far {
        for (f, value) in [(14, 0.0), (15, -0.0), (7, 1e-295)] {
            d.chunks_mut(nf).take(n * n * n / 2).for_each(|p| p[f] = value);
        }
    }
    d
}

/// (values that differ, values compared); two NaN are the same.
fn different(a: &[f64], b: &[f64]) -> (usize, usize) {
    assert_eq!(a.len(), b.len());
    (a.iter().zip(b).filter(|(a, b)| a.to_bits() != b.to_bits() && !(a.is_nan() && b.is_nan())).count(), a.len())
}

/// The kinds of options: formulation (with Γ̃ from the metric in the Ricci tensor as the fifth), lapse, shift, damping, dissipation, its weight.
const KINDS: [usize; 6] = [5, 3, 4, 2, 4, 2];

fn options(c: [usize; 6]) -> (Z4cParams, f64) {
    use numerical_relativity::spacetime::dissipation_weight::DissipationWeight;
    let p = Z4cParams::default()
        .with_formulation([Formulation::Z4c, Formulation::Bssn, Formulation::Ccz4, Formulation::Z4cc, Formulation::Z4c][c[0]])
        .with_ricci_gamma(if c[0] == 4 { RicciGamma::FromMetric } else { RicciGamma::Evolved })
        .with_lapse([Lapse::OnePlusLog, Lapse::Harmonic, Lapse::Frozen][c[1]])
        .with_shift([
            Shift::GammaDriver { eta: 1.7, coefficient: DriverCoefficient::ThreeQuarters },
            Shift::GammaDriver { eta: 0.9, coefficient: DriverCoefficient::One },
            Shift::Harmonic,
            Shift::Frozen,
        ][c[2]])
        .with_damping(0.03, 0.1)
        .with_damping_divided_by_lapse(c[3] == 1)
        .with_dissipation_weight([DissipationWeight::One, DissipationWeight::SqrtChi][c[5]]);
    match c[4] {
        0 => (p, 0.3),
        1 => (p, 0.0),
        2 => (p.with_ko_shift_weight(8.0 / 3.0), 0.0),
        _ => (p.with_ko_shift_weight(8.0 / 3.0), 0.2),
    }
}

/// The grid with the function by hand, and the one with the printed function.
fn both(n: usize, h: f64, data: &[f64], matter: Option<&dyn GpuMatter>) -> [GpuZ4c; 2] {
    let printed = match matter {
        None => GpuZ4c::new(n, h, Z4C_FIELDS, data).unwrap(),
        Some(m) => GpuZ4c::with_matter(n, h, data, Storage::Rk4, m).unwrap(),
    };
    let mut hand = printed.sibling(n, h, data, Storage::Rk4).unwrap();
    hand.stages = printed.stages.by_hand();
    [hand, printed]
}

/// (values that differ, values compared): the right-hand side with `matter`, with and without a floor of χ, on both sets of fields.
fn compare_matter(c: [usize; 6], matter: &dyn GpuMatter) -> (usize, usize) {
    let (p, eps) = options(c);
    let (n, h, nf) = (11, 0.37, Z4C_FIELDS + matter.field_names().len());
    let mut r = Random(0x2545_f491_4f6c_dd1d);
    let data = [false, true].map(|far| fields(&mut r, n, nf, far));
    let mut grids = both(n, h, &data[0], Some(matter));
    let mut sum = (0, 0);
    for d in &data {
        for floor in [None, Some(1e-4)] {
            let [a, b] = grids.each_mut().map(|g| {
                g.upload_state(d).unwrap();
                g.rhs_interior_with_floor(&p, eps, floor).unwrap();
                g.download_rhs().unwrap()
            });
            let (d, all) = different(&a, &b);
            sum = (sum.0 + d, sum.1 + all);
        }
    }
    if sum.0 > 0 {
        println!("{c:?} with {}: {} of {} differ", matter.name(), sum.0, sum.1);
    }
    sum
}

/// (values that differ, values compared) for one set of options: the right-hand side with and without a floor of χ on both sets of fields, and two
/// whole steps with each outer boundary; the right-hand side with Maxwell's field too.
fn compare(c: [usize; 6]) -> (usize, usize) {
    let (p, eps) = options(c);
    let (n, h) = (11, 0.37);
    let mut r = Random(0x2545_f491_4f6c_dd1d);
    let [usual, far] = [false, true].map(|far| fields(&mut r, n, Z4C_FIELDS, far));
    let [mut hand, mut printed] = both(n, h, &usual, None);
    let mut sum = compare_matter(c, &Maxwell);
    let mut add = |what: &str, a: &[f64], b: &[f64]| {
        let (d, all) = different(a, b);
        if d > 0 {
            let first = a.iter().zip(b).position(|(a, b)| a.to_bits() != b.to_bits() && !(a.is_nan() && b.is_nan())).unwrap();
            println!("{c:?} {what}: {d} of {all} differ, first {first}: {:e} {:e}", a[first], b[first]);
        }
        sum = (sum.0 + d, sum.1 + all);
    };
    for (name, data) in [("usual", &usual), ("far", &far)] {
        for floor in [None, Some(1e-4)] {
            let [a, b] = [&mut hand, &mut printed].map(|g| {
                g.upload_state(data).unwrap();
                g.rhs_interior_with_floor(&p, eps, floor).unwrap();
                g.download_rhs().unwrap()
            });
            add(&format!("rhs, {name}, floor {floor:?}"), &a, &b);
        }
        for power in [None, Some(4.0)] {
            let [a, b] = [&mut hand, &mut printed].map(|g| {
                g.set_radpower(power).unwrap();
                g.upload_state(data).unwrap();
                g.step_rk4(1e-3, &p, eps).unwrap();
                g.step_rk4(1e-3, &p, eps).unwrap();
                let mut s = vec![0.0; data.len()];
                g.download_state(&mut s).unwrap();
                s
            });
            add(&format!("two steps, {name}, boundary {power:?}"), &a, &b);
        }
    }
    sum
}

/// Sets of options in which every two options of different kinds occur together.
fn pairs() -> Vec<[usize; 6]> {
    let mut left = std::collections::BTreeSet::new();
    for (a, b) in (0..6).flat_map(|a| (a + 1..6).map(move |b| (a, b))) {
        left.extend((0..KINDS[a]).flat_map(|i| (0..KINDS[b]).map(move |j| (a, i, b, j))));
    }
    let mut sets = Vec::new();
    while !left.is_empty() {
        let covers = |c: &[usize; 6]| left.iter().filter(|(a, i, b, j)| c[*a] == *i && c[*b] == *j).count();
        let best = all().max_by_key(covers).unwrap();
        left.retain(|(a, i, b, j)| best[*a] != *i || best[*b] != *j);
        sets.push(best);
    }
    sets
}

fn all() -> impl Iterator<Item = [usize; 6]> {
    (0..KINDS.iter().product()).map(|mut k: usize| {
        KINDS.map(|n| {
            let i = k % n;
            k /= n;
            i
        })
    })
}

fn compare_sets(sets: &[[usize; 6]]) {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let mut sum = (0, 0);
    for &c in sets {
        let s = compare(c);
        sum = (sum.0 + s.0, sum.1 + s.1);
    }
    println!("{} sets of options, {} values, {} differ", sets.len(), sum.1, sum.0);
    assert_eq!(sum.0, 0);
}

#[test]
fn printed_equations_give_the_bits_of_the_kernel_by_hand() {
    // (a compilation each: a few seconds in a build of the tests, so that only some sets are tried there)
    compare_sets(&pairs()[..4]);
}

/// Every kind of matter that has kernels, with one set of options.
#[test]
fn printed_equations_give_the_bits_of_the_kernel_by_hand_with_matter() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let models: [&dyn GpuMatter; 6] = [
        &ScalarField,
        &MaxwellCleaning::new(0.1),
        &ProcaField::new(0.4, 1.0),
        &ComplexScalarField { potential: Potential::Solitonic { sigma0: 0.2 } },
        &crate::fluid::SourceFields,
        &Radiation,
    ];
    for m in models {
        let (differ, all) = compare_matter([0; 6], m);
        println!("{}: {all} values, {differ} differ", m.name());
        assert_eq!(differ, 0);
    }
}

/// Every two options together (some 20 sets, five compilations each).
#[test]
#[ignore = "about ten minutes on the emulated card"]
fn printed_equations_give_the_same_bits_for_every_pair_of_options() {
    compare_sets(&pairs());
}

/// All 960 sets: part `NR_PART` (from 0) of `NR_PARTS`.
#[test]
#[ignore = "hours on the emulated card"]
fn printed_equations_give_the_same_bits_for_every_set_of_options() {
    let number = |name: &str, or: usize| std::env::var(name).ok().and_then(|v| v.parse().ok()).unwrap_or(or);
    let (part, parts) = (number("NR_PART", 0), number("NR_PARTS", 1));
    compare_sets(&all().skip(part).step_by(parts).collect::<Vec<_>>());
}
