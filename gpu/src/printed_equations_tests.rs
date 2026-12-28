//! The card's right-hand side, printed from the equations as they are written once ([`numerical_relativity::spacetime::card`]), against the
//! processor's: the same bits, for every kind of option, in vacuum and with matter.

use super::*;
use numerical_relativity::fields::complex_scalar::{ComplexScalarField, Potential};
use numerical_relativity::fields::proca::ProcaField;
use numerical_relativity::spacetime::matter::{Matter, MatterDerivs, MatterPoint, Maxwell, MaxwellCleaning, ScalarField, StressEnergy};
use numerical_relativity::spacetime::z4c::*;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

pub(crate) struct Random(pub u64);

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
pub(crate) fn fields(r: &mut Random, n: usize, nf: usize, far: bool) -> Vec<f64> {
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
pub(crate) fn different(a: &[f64], b: &[f64]) -> (usize, usize) {
    assert_eq!(a.len(), b.len());
    (a.iter().zip(b).filter(|(a, b)| a.to_bits() != b.to_bits() && !(a.is_nan() && b.is_nan())).count(), a.len())
}

/// The kinds of options: formulation (with Γ̃ from the metric in the Ricci tensor as the fifth), lapse, shift, damping, dissipation, its weight.
const KINDS: [usize; 6] = [5, 3, 4, 2, 4, 2];

pub(crate) fn options(c: [usize; 6]) -> (Z4cParams, f64) {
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

/// The values of the points inside, where the printed function is used.
fn inside(n: usize, all: &[f64]) -> Vec<f64> {
    let nf = all.len() / (n * n * n);
    let r = || BAND..n - BAND;
    r().flat_map(|x| r().flat_map(move |y| r().map(move |z| ((x * n + y) * n + z) * nf))).flat_map(|p| &all[p..p + nf]).copied().collect()
}

/// (values that differ, values compared) for one set of options and the matter of `cpu`: the right-hand side with and without a floor of χ, and, if
/// asked for, two whole steps with each outer boundary; on both sets of fields, with the text for NVIDIA's compiler and with the one for AMD's.
pub(crate) fn compare_grids(c: [usize; 6], mut cpu: Z4cGrid, asked: Option<&dyn GpuMatter>, steps: bool) -> (usize, usize) {
    let (p, eps) = options(c);
    let (n, h, nf) = (cpu.n(), cpu.h(), cpu.raw().len() / cpu.n().pow(3));
    let mut r = Random(0x2545_f491_4f6c_dd1d);
    let data = [("usual", fields(&mut r, n, nf, false)), ("far", fields(&mut r, n, nf, true))];
    let mut card = match asked {
        None => GpuZ4c::for_grid(&cpu, Storage::Rk4).unwrap(),
        Some(m) => GpuZ4c::with_matter(n, h, &data[0].1, Storage::Rk4, m).unwrap(),
    };
    let mut pieces = card.stages.in_pieces().map(|stages| {
        let mut pieces = card.sibling(n, h, &data[0].1, Storage::Rk4).unwrap();
        pieces.stages = stages;
        pieces
    });
    let mut cards: Vec<_> = [("", &mut card)].into_iter().chain(pieces.as_mut().map(|p| (", in pieces", p))).collect();
    let of = cpu.matter().map_or("vacuum".to_string(), |m| m.name().to_string());
    let mut sum = (0, 0);
    let mut add = |what: String, a: &[f64], b: &[f64]| {
        let (d, all) = different(a, b);
        if d > 0 {
            let first = a.iter().zip(b).position(|(a, b)| a.to_bits() != b.to_bits() && !(a.is_nan() && b.is_nan())).unwrap();
            println!("{c:?} {} {what}: {d} of {all} differ, first {first}: {:e} {:e}", of, a[first], b[first]);
        }
        sum = (sum.0 + d, sum.1 + all);
    };
    for (name, data) in &data {
        for floor in [None, Some(1e-4)] {
            cpu.raw_mut().copy_from_slice(data);
            let right = inside(n, &cpu.rhs_with_floor(&p, eps, floor));
            for (text, card) in &mut cards {
                card.upload_state(data).unwrap();
                card.rhs_interior_with_floor(&p, eps, floor).unwrap();
                add(format!("rhs, {name}, floor {floor:?}{text}"), &right, &inside(n, &card.download_rhs().unwrap()));
            }
        }
        for power in [None, Some(4.0)].into_iter().filter(|_| steps) {
            cpu.raw_mut().copy_from_slice(data);
            cpu.set_radpower(power);
            (0..2).for_each(|_| cpu.step_rk4(1e-3, &p, eps));
            for (text, card) in &mut cards {
                card.set_radpower(power).unwrap();
                card.upload_state(data).unwrap();
                (0..2).for_each(|_| card.step_rk4(1e-3, &p, eps).unwrap());
                let mut s = vec![0.0; data.len()];
                card.download_state(&mut s).unwrap();
                add(format!("two steps, {name}, boundary {power:?}{text}"), cpu.raw(), &s);
            }
        }
    }
    sum
}

const SIZE: (usize, f64) = (11, 0.37);

fn compare_matter<M: Matter + 'static>(c: [usize; 6], m: M) -> (usize, usize) {
    let m = std::sync::Arc::new(m);
    compare_grids(c, Z4cGrid::new_with_matter(SIZE.0, SIZE.1, Z4cBoundary::Sommerfeld, m), None, false)
}

fn compare_asked<M: GpuMatter + 'static>(c: [usize; 6], m: M) -> (usize, usize) {
    let m = std::sync::Arc::new(m);
    compare_grids(c, Z4cGrid::new_with_matter(SIZE.0, SIZE.1, Z4cBoundary::Sommerfeld, m.clone()), Some(&*m), false)
}

/// In vacuum with steps, and with Maxwell's field.
fn compare(c: [usize; 6]) -> (usize, usize) {
    let (a, b) = (compare_grids(c, Z4cGrid::new(SIZE.0, SIZE.1, Z4cBoundary::Sommerfeld), None, true), compare_matter(c, Maxwell));
    (a.0 + b.0, a.1 + b.1)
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

pub(crate) fn all() -> impl Iterator<Item = [usize; 6]> {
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
fn printed_equations_give_the_bits_of_the_processor() {
    // (compilations for each: a few seconds in a build of the tests, so that only some sets are tried there)
    compare_sets(&pairs()[..4]);
}

/// The matter models that both devices have, with one set of options. (A fluid's sources and radiation: tests of the fluid and of cosmology.)
#[test]
fn printed_equations_give_the_bits_of_the_processor_with_matter() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let complex = |potential| ComplexScalarField { potential };
    let of = |set: [usize; 6]| {
        [
            ("Maxwell", compare_matter(set, Maxwell)),
            ("scalar field", compare_matter(set, ScalarField)),
            ("Maxwell with cleaning", compare_matter(set, MaxwellCleaning::new(0.1))),
            ("Proca", compare_matter(set, ProcaField::new(0.4, 1.0))),
            ("complex scalar field, mini", compare_matter(set, complex(Potential::Mini))),
            ("complex scalar field, self-interacting", compare_matter(set, complex(Potential::SelfInteracting { lambda: 100.0 }))),
            ("complex scalar field, solitonic", compare_matter(set, complex(Potential::Solitonic { sigma0: 0.2 }))),
            ("Maxwell, asked at each point", compare_asked(set, Asked(Maxwell))),
        ]
    };
    // (default options; and CCZ4 with other gauges, damping and dissipation)
    let all = [[0; 6], [2, 1, 2, 1, 3, 1]].map(of).concat();
    println!("(values that differ, values compared): {all:?}");
    assert!(all.iter().all(|(_, (differ, _))| *differ == 0));
}

/// Every two options together (some 20 sets).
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

/// The same model for the kernels that know only its functions, which they ask at each point, as they do with a user's.
struct Asked<M>(M);

impl<M: GpuMatter> Matter for Asked<M> {
    fn name(&self) -> &str {
        self.0.name()
    }
    fn field_names(&self) -> &[&'static str] {
        self.0.field_names()
    }
    fn stress_energy(&self, p: &MatterPoint) -> StressEnergy {
        self.0.stress_energy(p)
    }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) {
        self.0.rhs(p, d, out)
    }
}

impl<M: GpuMatter> GpuMatter for Asked<M> {
    fn cuda_source(&self) -> String {
        self.0.cuda_source()
    }
}

/// A model whose equations are printed with the spacetime's is named in the source and needs nothing from its functions; one that is asked is not.
#[test]
fn only_built_in_models_are_printed() {
    let p = Z4cParams::default();
    let asks = |source: &str, nf: usize| stages::program(source, "z4c_rk4_interior", &p, 0.1, nf).contains("\nmatter_at_point(u,");
    assert!(!asks(&default_z4c_source(), 28) && !asks(&default_z4c_source(), 22));
    let by_hand: [&dyn GpuMatter; 4] = [&ProcaField::new(0.4, 1.0), &MaxwellCleaning::new(0.1), &ScalarField, &ComplexScalarField { potential: Potential::Mini }];
    assert!(by_hand.iter().all(|m| asks(&matter_source(*m), Z4C_FIELDS + m.field_names().len())));
    assert!(asks(&multi::blocks_source(&matter_source(&Asked(Maxwell))), 28));
    assert!(!asks(&multi::blocks_source(&matter_source(&Maxwell)), 28));
}

/// On a real card: the time of a step with Maxwell's field, printed with the spacetime and asked at each point, in turns, and of the compilation of its
/// kernel. The other models are not printed for cards (commit e7c941f2 measures them too). (Criteria: `rebuild_equations_others.md`.)
#[test]
#[ignore = "a measurement on a real card, some minutes"]
fn matter_speed() {
    fn measure<M: GpuMatter + Copy>(m: M) {
        let nf = Z4C_FIELDS + m.field_names().len();
        for n in [65, 129] {
            let mut data = vec![0.0; nf * n * n * n];
            for (i, u) in data.chunks_mut(nf).enumerate() {
                u.iter_mut().enumerate().for_each(|(f, u)| *u = 1e-3 * ((i * (f + 3)) as f64 * 1e-3).sin());
                [Z_CHI, Z_ALPHA, Z_GT, Z_GT + 3, Z_GT + 5].into_iter().for_each(|f| u[f] += 1.0);
            }
            let (h, p, eps, dt) = (0.37, Z4cParams::default(), 0.1, 1e-9);
            let mut cards = [GpuZ4c::with_matter(n, h, &data, Storage::Rk4, &Asked(m)).unwrap(), GpuZ4c::with_matter(n, h, &data, Storage::Rk4, &m).unwrap()];
            let steps = |card: &mut GpuZ4c, count: usize| {
                let start = std::time::Instant::now();
                (0..count).for_each(|_| card.step_rk4(dt, &p, eps).unwrap());
                card.gpu.stream.synchronize().unwrap();
                start.elapsed().as_secs_f64() / count as f64
            };
            // (the first step compiles)
            let compile = [0, 1].map(|k| steps(&mut cards[k], 1));
            let bits = cards.each_ref().map(|card| {
                let mut s = vec![0.0; data.len()];
                card.download_state(&mut s).unwrap();
                s
            });
            let (differ, all) = different(&bits[0], &bits[1]);
            let mut times = [vec![], vec![]];
            for turn in 0..20 {
                let one = steps(&mut cards[turn % 2], 2);
                times[turn % 2].push(steps(&mut cards[turn % 2], ((0.3 / one) as usize).clamp(1, 2000)));
            }
            let [asked, printed] = times.map(|mut t| {
                t.sort_by(f64::total_cmp);
                t[t.len() / 2] / (n * n * n) as f64 * 1e9
            });
            println!(
                "{} {n}³: asked {asked:.3} ns, printed {printed:.3} ns a point and step: ratio {:.3}; first step {:.2} s, {:.2} s; {differ} of {all} values differ",
                m.name(),
                asked / printed,
                compile[0],
                compile[1]
            );
            assert_eq!(differ, 0);
        }
    }
    measure(Maxwell);
}

/// Every macro of a program is defined for the compiler that reads it: none is left after the preprocessor, with what NVIDIA's defines and with what
/// AMD's does. (The emulated card's compiler takes a branch of its own, so it does not see that one is missing for the others.)
#[cfg(feature = "emulate")]
#[test]
fn every_macro_is_defined_for_both_compilers() {
    use std::io::Write;
    use std::process::{Command, Stdio};
    let left = |source: &str, compiler: &str| -> Vec<String> {
        let mut run = Command::new("g++").args(["-E", "-P", "-x", "c++", "-w", "-", compiler]).stdin(Stdio::piped()).stdout(Stdio::piped()).spawn().unwrap();
        let mut input = run.stdin.take().unwrap();
        let text = source.to_string();
        let writer = std::thread::spawn(move || input.write_all(text.as_bytes()).unwrap());
        let out = run.wait_with_output().unwrap();
        writer.join().unwrap();
        assert!(out.status.success());
        let out = String::from_utf8(out.stdout).unwrap();
        let words: std::collections::HashSet<&str> = out.split(|c: char| !c.is_alphanumeric() && c != '_').collect();
        let defined = source.lines().filter_map(|l| l.trim_start().strip_prefix("#define "));
        let names = defined.map(|l| l.split(|c: char| !c.is_alphanumeric() && c != '_').next().unwrap());
        names.filter(|n| words.contains(n)).map(String::from).collect()
    };
    let (nvidia, amd) = ("-D__CUDACC_RTC__", "-D__HIPRTC__");
    let p = Z4cParams::default();
    let models: [(&str, Option<Arc<dyn Matter>>); 5] = [
        ("vacuum", None),
        ("Maxwell", Some(Arc::new(Maxwell))),
        ("Proca", Some(Arc::new(ProcaField::new(0.4, 1.0)))),
        ("a list with 10 fields", Some(Arc::new(crate::point_matter_tests::models::Solitonic { sigma0: 0.2 }))),
        ("a list with 22 fields", Some(Arc::new(crate::point_matter_tests::models::Proca { mu: 0.4, kappa: 1.0 }))),
    ];
    for (what, m) in models {
        let nf = Z4C_FIELDS + m.as_ref().map_or(0, |m| m.field_names().len());
        let grid = m.map_or_else(|| Z4cGrid::new(9, 0.3, Z4cBoundary::Sommerfeld), |m| Z4cGrid::new_with_matter(9, 0.3, Z4cBoundary::Sommerfeld, m));
        let source = crate::grid_source(&grid).unwrap();
        let [for_nvidia, for_amd] = [source.clone(), format!("#define IN_PIECES\n{source}")].map(|s| stages::program(&s, "z4c_rk4_interior", &p, 0.1, nf));
        // a model of many fields has a text of its own for NVIDIA only
        let own = |program: &str| program.contains(&format!("double x[{}];\n{{\ndouble rv[", 11 + nf - Z4C_FIELDS));
        assert_eq!([own(&for_nvidia), own(&for_amd)], [what == "a list with 22 fields", false], "{what}");
        for (program, compiler) in [(&for_nvidia, nvidia), (&for_amd, amd)] {
            assert_eq!(left(program, compiler), [""; 0], "{what}, {compiler}");
        }
        // the check sees a missing one: the text in pieces is AMD's alone
        assert!(left(&for_amd, nvidia).contains(&"PIECE".to_string()), "{what}");
    }
    for (mu_l, mu_s) in [(0.0, 0.0), (0.3, 0.3)] {
        let source = crate::gh::printed_source(&numerical_relativity::spacetime::gh::GhParams { gamma0: 1.0, mu_l, mu_s, ..Default::default() });
        for (program, compiler) in [(source.clone(), nvidia), (format!("#define IN_PIECES\n{source}"), amd)] {
            assert_eq!(left(&program, compiler), [""; 0], "generalized harmonic, {mu_l}, {compiler}");
        }
    }
}
