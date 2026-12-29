//! `plan_stars_many_gpus.md`, section 9 (C1): a periodic box in blocks on several cards is identical, in every bit, to one card
//! and to the processor, and each mistake named there is noticed. (In emulation, as `multi::tests`.)

use super::super::tests::{assignments, differing, in_order, open_on_both, saved_for, ASSIGNMENTS};
#[cfg(all(feature = "emulate", not(feature = "hip")))]
use super::super::tests::open;
use super::*;
use crate::cosmology::GpuPeriodic;
use crate::gpu_available;
use roemer_core::spacetime::cosmology::random_field::Lognormal;
use roemer_core::spacetime::cosmology::{cosmo_params, initial};
use roemer_core::spacetime::z4c::{Damping, Formulation, Lapse};
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

const EMULATED: bool = cfg!(all(feature = "emulate", not(feature = "hip")));

/// Numbers of `k` equal cards, so that each gets a part whatever else this machine does.
fn alike(k: usize) -> Option<Layer> {
    Some(saved_for(COSMO_FIELDS, k))
}

/// A run: its start on the processor, and the state after every step (with the step's size and start time).
struct Case {
    name: String,
    start: Box<dyn Fn(usize, Options, LeftOut) -> Option<BlockedPeriodic>>,
    after: Vec<(f64, f64, Vec<f64>)>,
}

/// GF32's universe with `n` points per side; `lapse`: what the Z4c equations do with the lapse (frozen in a cosmological run).
fn universe(n: usize, scheme: Formulation, ko: f64, lapse: Lapse, steps: usize) -> Case {
    universe_with(n, cosmo_params(scheme, 0.02, 0.0), ko, lapse, steps)
}

fn universe_with(n: usize, params: Z4cParams, ko: f64, lapse: Lapse, steps: usize) -> Case {
    let scheme = params.formulation;
    let spec = initial::CurvatureSpec { spectrum: Lognormal { amplitude: 0.05, width: 0.3, k_star: 2.0 }, seed: 11 };
    let mut cpu = initial::build(n, 2.0 * std::f64::consts::PI, Some(&spec), params, ko, CosmoGauge { h0: 10.0, mu_l: 4.0 });
    cpu.params.gauge.lapse = lapse;
    let start = cpu.clone();
    let mut one = GpuPeriodic::cosmology(&cpu).unwrap();
    let mut after = Vec::new();
    for _ in 0..steps {
        let (dt, tau) = (cpu.time_step(0.25, 0.01, 10.0), cpu.tau);
        one.step(dt, tau).unwrap();
        cpu.step(dt);
        after.push((dt, tau, check_one(&one, cpu.grid.raw())));
    }
    assert!(differing(&after[steps - 1].2, start.grid.raw()) > cpu.grid.raw().len() / 2, "the state must change");
    Case { name: format!("universe, {scheme:?}, dissipation {ko}, {n}³"), start: Box::new(move |k, options, left_out| {
            let (cards, link) = open_on_both(k)?;
            Some(BlockedPeriodic::cosmology_on(&start, cards, options, alike(k), link, left_out).unwrap())
        }), after }
}

/// GF31's periodic vacuum grid with the moving-puncture gauge.
fn vacuum(n: usize, scheme: Formulation, steps: usize) -> Case {
    vacuum_with(n, Z4cParams { formulation: scheme, damping: if scheme == Formulation::Bssn { Damping::NONE } else { Damping::default() }, ..Z4cParams::default() }, steps)
}

fn vacuum_with(n: usize, params: Z4cParams, steps: usize) -> Case {
    let scheme = params.formulation;
    let h = 0.25;
    let k = 2.0 * std::f64::consts::PI / (n as f64 * h);
    let mut cpu = Z4cGrid::new(n, h, Z4cBoundary::Periodic);
    cpu.fill_from_adm(|x| {
        let s = (k * x[0]).sin() * (k * x[1]).cos();
        let c = (k * x[2]).cos();
        let g = [1.0 + 0.05 * s, 0.02 * c, 0.01 * s * c, 1.0 - 0.03 * c, 0.015 * s, 1.0 + 0.02 * s * c];
        let kk = [0.01 * c, -0.02 * s, 0.005, 0.03 * s * c, 0.01 * c, -0.02 * s];
        (g, kk, 1.0 + 0.1 * s * c, [0.02 * c, -0.01 * s, 0.015 * s * c])
    });
    let start = cpu.raw().to_vec();
    let mut one = GpuPeriodic::vacuum(n, h, &start, params, 0.1).unwrap();
    let mut after = Vec::new();
    for _ in 0..steps {
        cpu.step_rk4(0.25 * h, &params, 0.1);
        one.step(0.25 * h, 0.0).unwrap();
        after.push((0.25 * h, 0.0, check_one(&one, cpu.raw())));
    }
    let problem = Problem { n, h, nf: Z4C_FIELDS, params, eps_ko: 0.1, gauge: None };
    Case { name: format!("vacuum, {scheme:?}, {n}³"), start: Box::new(move |k, options, left_out| {
            let (cards, link) = open_on_both(k)?;
            Some(BlockedPeriodic::on(problem, &start, cards, options, alike(k), link, left_out).unwrap())
        }), after }
}

/// The one card's state, equal to the processor's.
fn check_one(one: &GpuPeriodic, cpu: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; cpu.len()];
    one.download(&mut out).unwrap();
    assert!(cpu.iter().all(|v| v.is_finite()), "the reference blew up");
    // (the sign of a zero may differ between the processor and a card, as in GF31 and GF32)
    assert_eq!(cpu.iter().zip(&out).filter(|(a, b)| a != b).count(), 0, "one card and the processor");
    out
}

impl Case {
    /// The values that differ from one card's, summed over the steps; None without `k` cards.
    fn differing(&self, k: usize, options: Options, left_out: LeftOut) -> Option<usize> {
        let mut b = (self.start)(k, options, left_out)?;
        assert!((0..k).all(|c| k == 1 || b.plan.spots.iter().any(|s| s.card == c)) || b.plan.spots.len() < k, "a card without a block");
        let mut out = vec![0.0; self.after[0].2.len()];
        let mut d = 0;
        for (dt, tau, expected) in &self.after {
            b.step(*dt, *tau).unwrap();
            b.download(&mut out).unwrap();
            d += differing(&out, expected);
        }
        Some(d)
    }

    fn matches(&self, k: usize, options: Options, how: &str) {
        if let Some(d) = self.differing(k, options, LeftOut::Nothing) {
            println!("GM10 {}: {k} cards, {how}: {d} of {} values differ over {} steps", self.name, self.after.len() * self.after[0].2.len(), self.after.len());
            assert_eq!(d, 0);
        }
    }
}

fn about(points: Option<usize>, assignment: usize, pieces: Option<bool>) -> Options {
    Options { block_points: points, assign: ASSIGNMENTS[assignment].1, pieces, equations: None }
}

/// U2-a, a part, for [`super::super::pair`]: universes and a vacuum grid on 1 + 1 and 2 + 1 cards (`k` = 2 and 3), blocks in every order.
pub(in crate::multi) fn on_two_computers() {
    let u = universe(24, Formulation::Z4c, 0.05, Lapse::Frozen, 2);
    u.matches(2, about(Some(12), 0, Some(true)), "blocks of about 12, in pieces");
    u.matches(3, about(Some(8), 2, Some(true)), "blocks of about 8, scattered, in pieces");
    u.matches(2, about(Some(12), 1, Some(false)), "blocks of about 12, reversed, whole");
    u.matches(2, about(None, 0, None), "the chosen cuts");
    universe(16, Formulation::Bssn, 0.0, Lapse::Frozen, 3).matches(2, about(Some(8), 0, None), "blocks of 8");
    vacuum(16, Formulation::Ccz4, 2).matches(3, about(Some(8), 2, Some(true)), "blocks of about 8, scattered, in pieces");
}

/// The same with one card here and two there.
pub(in crate::multi) fn on_one_and_two() {
    universe(24, Formulation::Z4c, 0.05, Lapse::Frozen, 2).matches(3, about(Some(8), 2, Some(true)), "blocks of about 8, scattered, in pieces");
    universe(16, Formulation::Bssn, 0.0, Lapse::Frozen, 2).matches(3, about(Some(8), 0, Some(false)), "blocks of 8, whole");
}

/// U2-b: what is not waited for changes values.
pub(in crate::multi) fn without_the_waits() {
    let (u, options) = (universe(16, Formulation::Z4c, 0.05, Lapse::Frozen, 2), about(Some(8), 0, Some(true)));
    for left_out in [LeftOut::Nothing, LeftOut::Arrival, LeftOut::PackEvent] {
        let d = u.differing(2, options, left_out).unwrap();
        println!("U2-b without {left_out:?}: {d} of {} values differ", 2 * u.after[0].2.len());
        assert_eq!(d > 0, left_out != LeftOut::Nothing, "{left_out:?}");
    }
}

/// An empty universe of `n` points per side, on these cards and those behind the link; two equal cards and a quick cable, whose free
/// memory alone is asked for.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
pub(in crate::multi) fn plain(n: usize, options: Options, link: Link) -> Result<(CosmoEvolver, BlockedPeriodic), String> {
    use roemer_core::run::machine::Between;
    let ev = initial::build(n, 2.0 * std::f64::consts::PI, None, cosmo_params(Formulation::Bssn, 0.02, 0.0), 0.0, CosmoGauge { h0: 10.0, mu_l: 4.0 });
    let mut given = saved_for(COSMO_FIELDS, 2);
    given.set.cards.iter_mut().for_each(|c| c.values[0] = None);
    given.set.links = vec![(Between::Computers, [Some(1.0), Some(100.0)])];
    let b = BlockedPeriodic::on_cards(&ev, open(1).unwrap(), options, Some(given), Some(link))?;
    Ok((ev, b))
}

/// GM10 (C1-a): a part of the matrix.
#[test]
fn a_periodic_box_in_blocks_matches_one_card() {
    if !gpu_available() {
        println!("GM10 skipped: no GPU device");
        return;
    }
    // one block, its own neighbour on every side
    let small = universe(12, Formulation::Bssn, 0.0, Lapse::Frozen, 2);
    small.matches(1, about(None, 0, None), "whole");
    small.matches(2, about(None, 0, None), "whole, a card without work");
    let u = universe(24, Formulation::Z4c, 0.05, Lapse::Frozen, 2);
    u.matches(2, about(Some(12), 0, Some(true)), "blocks of about 12, in pieces");
    u.matches(3, about(Some(8), 2, Some(true)), "blocks of about 8, scattered, in pieces");
    u.matches(4, about(Some(12), 1, Some(false)), "blocks of about 12, reversed, whole");
    u.matches(2, about(None, 0, None), "the chosen cuts");
    in_order(Some(5));
    u.matches(3, about(Some(12), 2, Some(true)), "blocks of about 12, scattered, in pieces, a random order");
    in_order(None);
    let v = vacuum(16, Formulation::Ccz4, 2);
    v.matches(3, about(Some(8), 2, Some(true)), "blocks of about 8, scattered, in pieces");
}

/// GM10 (floor): a universe at a = 1500, where the floor of χ of every other run would act everywhere, with points below its own
/// floor (`CosmoGauge::chi_floor`): blocks, one card and the processor agree, and the state is one in which both floors matter.
#[test]
fn a_late_universe_with_points_below_its_floor_matches() {
    if !gpu_available() {
        println!("GM10 (floor) skipped: no GPU device");
        return;
    }
    use roemer_core::spacetime::cosmology::{fluid, FlrwShell};
    use roemer_core::spacetime::z4c::{CHI_FLOOR, Z_CHI, Z_KHAT};
    let (n, tau, gauge) = (16, 150.0, CosmoGauge { h0: 10.0, mu_l: 4.0 });
    for scheme in [Formulation::Bssn, Formulation::Z4c, Formulation::Ccz4] {
        let mut cpu = initial::build(n, 2.0 * std::f64::consts::PI, None, cosmo_params(scheme, 0.02, 0.0), 0.05, gauge);
        cpu.tau = tau;
        FlrwShell { layers: n }.impose(cpu.grid.raw_mut(), n, &gauge, tau);
        let floor = gauge.chi_floor(tau);
        for p in 0..n * n * n {
            let u = &mut cpu.grid.raw_mut()[p * COSMO_FIELDS..(p + 1) * COSMO_FIELDS];
            let w = (p as f64 * 0.7).sin();
            u[Z_CHI] *= 1.0 + 0.05 * w;
            u[Z_KHAT] *= 1.0 - 0.03 * w;
            u[Z4C_FIELDS] *= 1.0 + 0.02 * w;
            u[Z4C_FIELDS + 1] = 0.01 * w * u[Z4C_FIELDS];
            if p % 97 == 5 {
                u[Z_CHI] = 0.5 * floor;
            }
        }
        // what the floor changes here: for the spacetime with the metric its fluid gives it, and for the fluid
        let g = &cpu.grid;
        let fluid_rates = |floor: f64| {
            let mut r = vec![0.0; g.raw().len()];
            fluid::fluid_rhs(&cpu.layout(), g.raw(), COSMO_FIELDS, g.raw(), COSMO_FIELDS, Z4C_FIELDS, &mut r, COSMO_FIELDS, Z4C_FIELDS, floor);
            r
        };
        let d = |a: &[f64], b: &[f64]| a.iter().zip(b).filter(|(a, b)| a != b).count();
        let spacetime = d(&g.rhs_with_floor(&cpu.params, 0.05, Some(floor)), &g.rhs_with_floor(&cpu.params, 0.05, Some(0.1 * floor)));
        let (fluid, old) = (d(&fluid_rates(floor), &fluid_rates(0.0)), d(&g.rhs(&cpu.params, 0.05), &g.rhs_with_floor(&cpu.params, 0.05, Some(floor))));
        println!("GM10 (floor) {scheme:?}: {} of {} points below; the floor changes {spacetime} rates of the spacetime and {fluid} of the fluid; the old one would change {old}", g.chi_floor_of(floor).points, n * n * n);
        assert!(spacetime > 0 && fluid > 0 && old > 0 && floor < CHI_FLOOR);
        let start = cpu.clone();
        let mut one = GpuPeriodic::cosmology(&cpu).unwrap();
        let mut after = Vec::new();
        for _ in 0..2 {
            let (dt, tau) = (1e-7, cpu.tau);
            one.step(dt, tau).unwrap();
            cpu.step(dt);
            after.push((dt, tau, check_one(&one, cpu.grid.raw())));
        }
        assert!(cpu.grid.chi_floor_of(gauge.chi_floor(cpu.tau)).points > 0, "the floor acts to the end");
        let case = Case { name: format!("late universe, {scheme:?}, {n}³"), start: Box::new(move |k, options, left_out| {
                let (cards, link) = open_on_both(k)?;
                Some(BlockedPeriodic::cosmology_on(&start, cards, options, alike(k), link, left_out).unwrap())
            }), after };
        case.matches(1, about(Some(8), 0, None), "blocks of 8");
        case.matches(2, about(Some(8), 0, Some(true)), "blocks of 8");
    }
}

/// GM10 with the constraint damping κ₁/α (`Damping::divide_by_lapse`).
#[test]
fn a_periodic_box_with_damping_divided_by_the_lapse_matches_one_card() {
    if !gpu_available() {
        println!("GM10 skipped: no GPU device");
        return;
    }
    let u = universe_with(24, cosmo_params(Formulation::Z4c, 0.5, 0.0).with_damping_divided_by_lapse(true), 0.05, Lapse::Frozen, 2);
    let v = vacuum_with(16, Z4cParams::default().with_formulation(Formulation::Ccz4).with_damping(0.5, 0.0).with_damping_divided_by_lapse(true), 2);
    let plain = universe_with(24, cosmo_params(Formulation::Z4c, 0.5, 0.0), 0.05, Lapse::Frozen, 2);
    assert!(differing(&u.after[1].2, &plain.after[1].2) > u.after[1].2.len() / 8, "the option changed too few values");
    for case in [&u, &v] {
        case.matches(3, about(Some(8), 2, Some(true)), "damping divided by the lapse, blocks of about 8, scattered, in pieces");
    }
}

/// GM10, the whole matrix.
#[test]
#[ignore = "about 11 minutes of one processor thread in emulation; run it before a merge"]
pub(in crate::multi) fn a_periodic_box_in_blocks_matches_one_card_whole_matrix() {
    use Formulation::{Bssn, Ccz4, Z4c};
    let cases = [universe(24, Bssn, 0.0, Lapse::Frozen, 4), universe(24, Z4c, 0.05, Lapse::Frozen, 4), vacuum(24, Z4c, 4), vacuum(24, Bssn, 4), vacuum(24, Ccz4, 4)];
    for case in &cases {
        for block_points in [Some(8), Some(12), Some(24), None] {
            for k in 1..=4 {
                for (a, (order, _)) in assignments(k).iter().enumerate() {
                    for pieces in [Some(true), Some(false), None] {
                        case.matches(k, about(block_points, a, pieces), &format!("blocks of about {block_points:?}, {order}, pieces {pieces:?}"));
                    }
                }
            }
        }
    }
    for seed in 1..=10 {
        in_order(Some(seed));
        let k = 2 + seed as usize % 3;
        for (points, pieces) in [(Some(8), true), (Some(12), true), (Some(12), false)] {
            cases[1].matches(k, about(points, seed as usize % 3, Some(pieces)), &format!("blocks of about {points:?}, pieces {pieces}, order {seed}"));
        }
    }
    in_order(None);
}

/// GM11 (C1-b): each mistake changes values. (The events only in emulation.)
#[test]
fn what_is_wrong_in_a_periodic_box_is_noticed() {
    if !gpu_available() {
        println!("GM11 skipped: no GPU device");
        return;
    }
    use LeftOut::*;
    let u = universe(16, Formulation::Z4c, 0.05, Lapse::Frozen, 2);
    let options = about(Some(8), 0, Some(true));
    let of = 2 * u.after[0].2.len();
    let events: &[LeftOut] = if EMULATED { &[PackEvent, CopyEvent, Arrival, FarPrimitives] } else { &[] };
    for &left_out in [Nothing, Wrapped, Message].iter().chain(events) {
        let Some(d) = u.differing(2, options, left_out) else { return };
        println!("GM11 {left_out:?}: {d} of {of} values differ");
        assert_eq!(d > 0, left_out != Nothing, "{left_out:?}");
    }
    // the lapse term before the dissipation: where the Z4c equations leave the lapse alone (every cosmological run) their rate is 0
    // before the dissipation, and the order of the two other terms changes nothing; where they do not, it does
    let d = u.differing(2, options, LapseFirst).unwrap();
    println!("GM11 LapseFirst in a cosmological run: {d} of {of} values differ");
    assert_eq!(d, 0);
    let moving = universe(16, Formulation::Z4c, 0.05, Lapse::OnePlusLog, 2);
    for left_out in [Nothing, LapseFirst] {
        let d = moving.differing(2, options, left_out).unwrap();
        println!("GM11 {left_out:?} with the 1+log lapse underneath: {d} of {of} values differ");
        assert_eq!(d > 0, left_out != Nothing, "{left_out:?}");
    }
}

/// C1-h: every halo point comes from the owner of its periodic image, once; the pieces cover the own points once; the inner piece
/// reads no point, and no primitive, that waits for another card.
#[test]
fn a_periodic_halo_and_its_pieces_are_right() {
    let mut inner_points = 0;
    for (n, points, cards, a) in [(12, None, 1, 0), (12, Some(8), 2, 0), (16, Some(8), 2, 0), (17, Some(8), 3, 2), (24, Some(8), 4, 2), (24, Some(12), 3, 1), (33, Some(11), 2, 2), (97, None, 2, 0), (97, None, 4, 0)] {
        let plan = PeriodicPlan::new(n, &about(points, a, Some(true)), &Machine::of_saved(COSMO_FIELDS, cards)).unwrap();
        let image = |i: [usize; 3]| i.map(|v| (v + n - GHOST) % n + GHOST);
        let owner = |i: [usize; 3]| {
            let mut all = plan.spots.iter().enumerate().filter(|(_, s)| s.own.contains(image(i)));
            let (b, _) = all.next().expect("an owner");
            assert!(all.next().is_none(), "two owners");
            b
        };
        let mut filled: Vec<Vec<Option<(usize, usize)>>> = plan.spots.iter().map(|s| vec![None; s.stored.points()]).collect();
        for c in plan.halos(true) {
            assert!(filled[c.to][c.to_at].replace((c.from, c.at)).is_none(), "a halo point twice");
        }
        for (b, s) in plan.spots.iter().enumerate() {
            let step = if n > 40 { 5 } else { 1 };
            for i in s.stored.iter().step_by(step) {
                let expected = (!s.own.contains(i)).then(|| (owner(i), plan.spots[owner(i)].stored.index(image(i))));
                assert_eq!(filled[b][s.stored.index(i)], expected, "{n} points, block {b}, point {i:?}");
            }
            let work = plan.work(b);
            let times = |bricks: &mut dyn Iterator<Item = &Brick>, whole: &Brick| {
                let mut seen = vec![0; whole.points()];
                bricks.flat_map(|p| p.iter()).for_each(|i| seen[whole.index(i)] += 1);
                seen.iter().all(|&v| v == 1)
            };
            assert!(times(&mut work.pieces.iter(), &s.own) && times(&mut work.near.iter().chain(&work.far), &s.stored));
            for i in work.pieces.inner.iter().flat_map(|p| p.iter()).step_by(step) {
                inner_points += 1;
                for axis in 0..3 {
                    let to = |d: [i64; 3]| moved(i, d);
                    let own_card = |i: [usize; 3]| s.own.contains(i) || plan.spots[owner(i)].card == s.card;
                    for v in [-3, -2, -1, 1, 2, 3] {
                        let mut d = [0; 3];
                        d[axis] = v;
                        assert!(own_card(to(d)) && work.near[0].contains(to(d)), "{n} points, block {b}: {i:?} reads {:?}", to(d));
                    }
                    for (v, w) in [(2, 2), (2, -2), (-2, 2), (-2, -2)] {
                        let mut d = [0; 3];
                        (d[axis], d[(axis + 1) % 3]) = (v, w);
                        assert!(own_card(to(d)), "{n} points, block {b}: {i:?} reads {:?}", to(d));
                    }
                }
            }
        }
    }
    assert!(inner_points > 10_000);
}

/// C1-e: the bytes on each card against the estimate of `roemer check`.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn a_periodic_boxs_memory_is_as_estimated() {
    use crate::device::card_bytes;
    let ev = initial::build(48, 2.0 * std::f64::consts::PI, None, cosmo_params(Formulation::Bssn, 0.02, 0.0), 0.0, CosmoGauge { h0: 10.0, mu_l: 4.0 });
    for points in [None, Some(16)] {
        for k in 1..=4 {
            let options = about(points, 0, None);
            let estimate = PeriodicPlan::new(48, &options, &Machine::of_saved(COSMO_FIELDS, k)).unwrap().bytes(COSMO_FIELDS, k);
            assert!((0..k).all(|c| card_bytes(c).0 == 0), "something is left on the cards");
            let b = BlockedPeriodic::on_cards(&ev, open(k).unwrap(), options, alike(k), None).unwrap();
            for (c, e) in estimate.iter().enumerate() {
                let off = card_bytes(c).0 as f64 / *e as f64 - 1.0;
                println!("C1-e 48³, blocks of about {points:?}, card {} of {k}: {:.2} MB estimated ({:+.3} %)", c + 1, *e as f64 / 1e6, 100.0 * off);
                assert!(off.abs() < 0.02);
            }
            drop(b);
        }
    }
    for n in [256, 512] {
        for k in [1, 2, 4, 6, 8] {
            let bytes = PeriodicPlan::new(n, &Options::default(), &Machine::of_saved(COSMO_FIELDS, k)).unwrap().bytes(COSMO_FIELDS, k);
            println!("{n}³ on {k} cards: {:.1} GB on the fullest, {:.1} GB in all", *bytes.iter().max().unwrap() as f64 / 1e9, bytes.iter().sum::<u64>() as f64 / 1e9);
        }
    }
}

/// The numbers a universe is planned with are those of its own kernels, and measuring gives every byte back.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn a_universe_is_timed_with_its_fluid() {
    let params = cosmo_params(Formulation::Bssn, 0.02, 0.0);
    let before = crate::device::card_bytes(0).0;
    let whole = here(open(1).unwrap(), Timed::cosmology(&params, 0.0, true)).unwrap();
    // the same block, the fluid's terms left out
    let (card, kernels) = Kernels::on(open(1).unwrap().remove(0), &kernels_source()).unwrap();
    let mut smallest = [f64::INFINITY; 2];
    // (five rounds; on a busy computer more, until each has once run undisturbed)
    for round in 0..100 {
        if round >= 5 && smallest[1] > 1.1 * smallest[0] {
            break;
        }
        for (nf, smallest) in [Z4C_FIELDS, COSMO_FIELDS].into_iter().zip(&mut smallest) {
            let mut block = Sample::new(&card, &kernels, Timed::cosmology(&params, 0.0, true), nf, 16).unwrap();
            let start = std::time::Instant::now();
            block.launch(&card, None).unwrap();
            card.synchronize().unwrap();
            *smallest = smallest.min(start.elapsed().as_secs_f64());
            // (the halo is not computed)
            let (out, q, npts) = (card.gpu.stream.clone_dtoh(&block.out.as_view()).unwrap(), card.gpu.stream.clone_dtoh(&block.q.as_view()).unwrap(), block.stored.points());
            let bad: Vec<usize> = (0..nf).filter(|f| block.points.iter().any(|i| !out[f * npts + block.stored.index(i)].is_finite())).collect();
            assert!(bad.is_empty() && q.iter().all(|v| v.is_finite()), "{nf} fields: {bad:?}; q[0] {}", q[0]);
        }
    }
    let point = whole.cards[0].values[2].unwrap();
    println!("a universe: {point:.0} ns per point and stage; a block of 16³: {:.0} ns, without the fluid {:.0} ns", 1e9 * smallest[1] / 4096.0, 1e9 * smallest[0] / 4096.0);
    assert_eq!(whole.cards[0].values[5], Some(0.0), "no outer boundary");
    assert_eq!(whole.fields, Some(COSMO_FIELDS));
    assert!(smallest[1] > 1.1 * smallest[0]);
    drop(card);
    assert_eq!(crate::device::card_bytes(0).0, before);
}

/// A step's time worked out by hand: one block, its own neighbour; two halves, which send both faces to each other.
#[test]
fn a_universes_step_is_the_sum_of_its_parts() {
    let n = 96usize;
    let mut m = Machine::of_saved(COSMO_FIELDS, 1);
    let one = PeriodicPlan::new(n, &Options { block_points: Some(n), ..Options::default() }, &m).unwrap();
    let halo = ((n + 6).pow(3) - n.pow(3)) as f64;
    let by_hand = 4.0 * (m.launch(0) + m.point(0) * (n as f64).powi(3) + m.halo(0) * halo);
    assert!((one.seconds(&m) / by_hand - 1.0).abs() < 1e-12, "{} and {by_hand}", one.seconds(&m));
    m = Machine::of_saved(COSMO_FIELDS, 2);
    // (so dear a border that two halves are the quickest cut)
    m.cards.iter_mut().for_each(|c| c.values[3].value = 2.2);
    let two = PeriodicPlan::new(n, &Options { pieces: Some(false), ..Options::default() }, &m).unwrap();
    assert_eq!(two.spots.len(), 2);
    // (computed whole, a block waits for everything)
    let (delay, bandwidth) = m.between(0, 1);
    let sent = (2 * 3 * (n + 6) * (n + 6)) as f64;
    let half = ((n / 2 + 6) * (n + 6).pow(2) - n.pow(3) / 2) as f64;
    let by_hand = 4.0 * (m.launch(0) + m.point(0) * (n as f64).powi(3) / 2.0 + m.halo(0) * half + delay + 8.0 * COSMO_FIELDS as f64 * sent / bandwidth);
    assert!((two.seconds(&m) / by_hand - 1.0).abs() < 1e-12, "{} and {by_hand}", two.seconds(&m));
}
