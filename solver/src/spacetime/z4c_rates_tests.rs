use super::*;
use crate::spacetime::dissipation_weight::DissipationWeight;
use crate::spacetime::oplist::LANES;

const N: [usize; 3] = [7, 7, 6 + 2 * LANES];

/// Fields with some points without a shift and some with χ ≤ 0, one field after another along z.
struct Box3 {
    data: Vec<f64>,
    strides: Strides,
}

impl Box3 {
    fn random(fields: usize) -> Self {
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut random = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x >> 11) as f64 / (1u64 << 52) as f64 - 1.0
        };
        let strides = Strides { field: N[2] as isize, y: (N[2] * fields) as isize, x: (N[2] * fields * N[1]) as isize };
        let mut data = vec![0.0; N[0] * N[1] * N[2] * fields];
        for (i, row) in data.chunks_mut(N[2]).enumerate() {
            for (iz, v) in row.iter_mut().enumerate() {
                let r = 0.1 * random();
                *v = match i % fields {
                    Z_CHI if iz % 11 == 3 => -0.01,
                    Z_CHI if iz % 11 == 5 => 0.0,
                    Z_CHI | Z_ALPHA => 0.6 + 3.0 * r,
                    f if f == Z_GT || f == Z_GT + 3 || f == Z_GT + 5 => 1.0 + r,
                    f if (Z_BETA..Z_BETA + 3).contains(&f) && iz % 7 == 2 => if f == Z_BETA { -0.0 } else { 0.0 },
                    _ => r,
                };
            }
        }
        Self { data, strides }
    }
    fn place(&self, z: usize, f: usize, o: [isize; 3]) -> usize {
        let s = self.strides;
        ((3 + o[0]) * s.x + (3 + o[1]) * s.y + f as isize * s.field + z as isize + o[2]) as usize
    }
}

const NUMBERS: Numbers<f64> = Numbers { h: 0.37, eps_ko: 0.3, ko_shift_weight: 8.0 / 3.0, chi_floor: 1e-4, kappa1: 0.03, kappa2: 0.1, eta: 1.7 };

fn options() -> Vec<Options> {
    let driver = |coefficient| Shift::GammaDriver { eta: 1.0, coefficient };
    let mut all = Vec::new();
    for formulation in [Formulation::Z4c, Formulation::Bssn, Formulation::Ccz4, Formulation::Z4cc] {
        for (k, (lapse, shift)) in [
            (Lapse::OnePlusLog, driver(DriverCoefficient::ThreeQuarters)),
            (Lapse::Harmonic, Shift::Harmonic),
            (Lapse::Frozen, driver(DriverCoefficient::One)),
            (Lapse::OnePlusLog, Shift::Frozen),
        ]
        .into_iter()
        .enumerate()
        {
            let p = Z4cParams::default()
                .with_formulation(formulation)
                .with_lapse(lapse)
                .with_shift(shift)
                .with_damping_divided_by_lapse(k % 2 == 1)
                .with_ko_shift_weight(if k == 2 { 1.0 } else { 0.0 })
                .with_dissipation_weight(if k > 1 { DissipationWeight::SqrtChi } else { DissipationWeight::One });
            all.push(Options::new(&p, if k == 3 { 0.0 } else { 0.3 }, k > 0, k));
        }
    }
    all
}

/// The list gives the bits of the same text over `f64`, with four numbers per instruction (where the processor has them) and with the
/// build's own.
#[test]
fn the_list_gives_the_bits_of_the_text() {
    for o in options() {
        let mut b = Box3::random(Z4C_FIELDS + o.others);
        let input = |k: usize, i: usize| 0.01 * ((k * 37 + i * 11) % 23) as f64 - 0.1;
        let kept = RowRates::new(o, &NUMBERS, b.strides);
        let mut plain = write_down(&o).place(b.strides);
        plain.without_avx2();
        let plain = RowRates { list: Arc::new(plain), numbers: kept.numbers };
        for rates in [kept, plain] {
            let mut work = rates.prepare();
            for (z, points) in [(3, LANES), (3 + LANES, LANES), (40, 5), (17, 33)] {
                let point = b.place(z, 0, [0; 3]);
                rates.run(&mut b.data, point, points, &mut work, input);
                for i in 0..points {
                    let sources = if o.sources { Sources::from_numbers(|k| input(k, i)) } else { Sources::vacuum() };
                    let text = interior(&o, &NUMBERS, |f, d| b.data[b.place(z + i, f, d)], &sources, |f| input(SOURCES + f, i));
                    for (f, r) in text.iter().enumerate() {
                        assert_eq!(rates.rate(f, &b.data, point, &work)[i].to_bits(), r.to_bits(), "{o:?} field {f} point {}", z + i);
                    }
                }
            }
        }
    }
}

/// Zeros keep their sign, sums of more terms than one step takes go on in the next, and a product with a sum has two roundings.
#[test]
fn sums_round_as_the_text() {
    fn text<T: Real>(x: [T; 4]) -> Vec<T> {
        let [a, b, c, d] = x;
        let mut long = T::c(0.0);
        for k in 0..21 {
            long += T::c(k as f64 - 9.7) * a;
            long -= b * c;
        }
        vec![a * b - c, c - a * b, a + b, a - b, -a + b * c - d, long, -(a * b) + c * d, a * T::c(0.0), T::choose(a.gt(b), long, d), [a, b].into_iter().sum(), a.max(b), (a * a).sqrt() / c.abs()]
    }
    let list = OpList::record(|| text(std::array::from_fn(|f| Rec::field(f, [0; 3])))).place(Strides { x: 0, y: 0, field: LANES as isize });
    let values = [0.0, -0.0, 0.1, -0.3, 1.0 / 3.0, 1e300, 1e-300, 7.7];
    let mut fields: Vec<f64> = (0..4 * LANES).map(|i| values[(i * 5 + i / LANES * 3 + i / 8) % 8]).collect();
    let mut work = list.prepare(&[]);
    list.run(&mut fields, 0, LANES, &mut work, |_, _| 0.0);
    for i in 0..LANES {
        for (f, r) in text(std::array::from_fn(|f| fields[f * LANES + i])).iter().enumerate() {
            let have = list.output(f, &fields, 0, &work)[i];
            assert!(have.to_bits() == r.to_bits() || (have.is_nan() && r.is_nan()), "output {f} point {i}: {have:e} {r:e}");
        }
    }
}

/// An operation on equal operands is written down once: a point of Z4c needs about 6,000, where the text asks for about 10,000.
#[test]
fn equal_operations_are_done_once() {
    let o = options()[0];
    let n = write_down(&o).operations();
    assert!((5_000..7_500).contains(&n), "{n}");
}

/// The same record printed as C, one line per operation, on one term: the way to the text of the card's program.
#[test]
fn a_term_prints_as_c() {
    let list = OpList::record(|| vec![advect_upwind4(|k| Rec::field(0, [0, 0, k]), Rec::param(1), Rec::param(0))]);
    assert_eq!(
        list.c_text(),
        "\
const double t0 = -0x1.8p+1 * u0(0,0,-1);
const double t1 = 0x1.4p+3 * u0(0,0,0);
const double t2 = t0 - t1;
const double t3 = 0x1.2p+4 * u0(0,0,1);
const double t4 = t2 + t3;
const double t5 = 0x1.8p+2 * u0(0,0,2);
const double t6 = t4 - t5;
const double t7 = t6 + u0(0,0,3);
const double t8 = -0x1.8p+1 * u0(0,0,1);
const double t9 = t8 - t1;
const double t10 = u0(0,0,-1) * 0x1.2p+4;
const double t11 = t9 + t10;
const double t12 = 0x1.8p+2 * u0(0,0,-2);
const double t13 = t11 - t12;
const double t14 = t13 + u0(0,0,-3);
const double t15 = -t14;
const double t16 = p[1] >= 0.0;
const double t17 = t16 ? t7 : t15;
const double t18 = p[0] * 0x1.8p+3;
const double t19 = t17 / t18;
const double t20 = p[1] * t19;
"
    );
}
