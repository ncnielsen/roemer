//! `plan_ram_expansion_1.0.md`: X1 to X3 (every value equals the processor's), X5 (bytes moved), X6 (memory) and X8 (faults are noticed).

use super::plan::{Ask, PeriodicPlan};
use super::windows::WRAP;
use super::*;
use crate::cosmology::GpuPeriodic;
use crate::gpu_available;
use crate::multi::tests::{differing, open};
use roemer_core::mesh::join::JoinOrder;
use roemer_core::mesh::refinement_tree::{FollowTarget, RefineCriterion, RefinedTree, RegridSettings};
use roemer_core::run::runner::RefinedStepper;
use roemer_core::spacetime::cosmology::random_field::Lognormal;
use roemer_core::spacetime::cosmology::{cosmo_params, initial, CosmoEvolver, CosmoGauge};
use roemer_core::spacetime::matter::{Matter, Maxwell};
use roemer_core::fields::proca::ProcaField;
use roemer_core::fields::complex_scalar::{ComplexScalarField, Potential};
use roemer_core::spacetime::z4c::{Damping, Formulation, Z4cParams, Z4C_FIELDS};
use roemer_core::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::sync::Arc;

const EPS: f64 = 0.1;

fn pulse(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
    let at = |c: f64, z: f64| (-((x[0] - c).powi(2) + x[1].powi(2) + z * x[2].powi(2))).exp();
    let (a, b) = (at(-4.8, 1.0), at(4.8, 0.5));
    ([1.0 + 0.01 * a, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0 + 0.05 * a + 0.03 * b, [0.02 * b, 0.0, 0.0])
}

/// Two chains of boxes on three levels, with a pulse in every field.
fn two_chains(matter: Option<Arc<dyn Matter>>, newrad: bool, join: JoinOrder) -> RefinedTree {
    // (joins of order 6 need the inner boxes further from the edge)
    let (root, common) = if join == JoinOrder::Four { (29, 17) } else { (33, 21) };
    let mut layout = RefinedTree::puncture_layout_with(root, common, 0.8, 3, 1, [0.0; 3], &[[-4.8, 0.0, 0.0], [4.8, 0.0, 0.0]], matter.clone());
    for (g, _) in layout[2].iter_mut() {
        let side = if join == JoinOrder::Four { 9 } else { 13 };
        *g = match &matter {
            Some(m) => Z4cGrid::new_with_matter(side, 0.2, Z4cBoundary::Sommerfeld, m.clone()),
            None => Z4cGrid::new(side, 0.2, Z4cBoundary::Sommerfeld),
        };
    }
    let mut t = RefinedTree::new(layout).unwrap();
    t.set_join_order(join).unwrap();
    t.levels[0][0].grid.set_radpower(newrad.then_some(1.0));
    t.fill_from_adm(pulse);
    if let Some(m) = matter {
        let nf = Z4C_FIELDS + m.field_names().len();
        for b in t.levels.iter_mut().flatten() {
            let (n, h, o) = (b.grid.n(), b.grid.h(), b.origin);
            for (p, v) in b.grid.raw_mut().chunks_mut(nf).enumerate() {
                let x: [f64; 3] = std::array::from_fn(|a| (([p / (n * n), p / n % n, p % n][a]) as f64 - 0.5 * (n as f64 - 1.0)) * h + o[a]);
                let g = 1e-2 * (-((x[0] - 1.0).powi(2) + x[1].powi(2) + x[2].powi(2)) / 8.0).exp();
                v[Z4C_FIELDS..].iter_mut().enumerate().for_each(|(f, v)| *v = g * (0.3 * f as f64 + 0.4 * x[f % 3]).cos());
            }
        }
    }
    t
}

/// The values of `a` and `b` that differ, the time histories included.
fn trees_differ(a: &RefinedTree, b: &RefinedTree) -> usize {
    let mut d = 0;
    for (l, (a_level, b_level)) in a.levels.iter().zip(&b.levels).enumerate() {
        assert_eq!(a_level.len(), b_level.len(), "level {l}: boxes");
        for (i, (x, y)) in a_level.iter().zip(b_level).enumerate() {
            assert_eq!((x.origin, x.parent), (y.origin, y.parent), "box ({l}, {i})");
            assert_eq!(a.older(l, i).is_some(), b.older(l, i).is_some(), "box ({l}, {i}): time history");
            d += differing(x.grid.raw(), y.grid.raw()) + a.older(l, i).map_or(0, |o| differing(o, b.older(l, i).unwrap()));
        }
    }
    d
}

/// How many boxes stay on the card.
const HOMES: [(&str, usize); 3] = [("every box on the card", usize::MAX), ("some", 2), ("none", 0)];

fn ask(on_card: usize, thick: Option<usize>) -> Ask {
    Ask { budget: u64::MAX, thick, on_card: Some(on_card) }
}

/// The bytes that `steps` steps moved and the memory held are what the plan says.
fn counted(g: &SweptTree, before: Moved, steps: u64) {
    let (now, takes) = (g.moved(), g.takes());
    let moved = Moved { to_card: now.to_card - before.to_card, to_host: now.to_host - before.to_host };
    assert_eq!(moved, takes.moved.times(steps), "X5");
    assert_eq!(g.held(), takes.card, "X6: the arrays");
}

/// `steps` steps of the tree while its boxes follow two points that approach (and merge), then regrids: 0 values differ from the processor.
fn follows(name: &str, make: &dyn Fn() -> RefinedTree, params: &Z4cParams, asks: &[(&str, Ask)], steps: usize) {
    if !gpu_available() {
        println!("{name} skipped: no GPU device");
        return;
    }
    let boxes = |t: &RefinedTree| t.levels.iter().map(|l| l.len()).sum::<usize>();
    let mut cpu = make();
    let join = cpu.join_order();
    let mut swept: Vec<_> = asks.iter().map(|(_, a)| (SweptTree::new(&make(), open(1).unwrap().remove(0), *a).unwrap(), make())).collect();
    let (mut moves, mut merges, mut regrids) = (0, 0, 0);
    let regrid = RegridSettings { from: 1, criterion: RefineCriterion::LapseGradient, threshold: 0.004, buffer: 1, ..Default::default() };
    for step in 0..steps {
        cpu.step(0.2, params, EPS);
        for (g, _) in &mut swept {
            let before = g.moved();
            g.step(0.2, params, EPS).unwrap();
            counted(g, before, 1);
        }
        let x = 4.8 - 0.45 * (step + 1) as f64;
        let points = [[-x, 0.0, 0.0], [x, 0.0, 0.0]];
        let target = FollowTarget::Punctures(&points);
        if x > 0.0 {
            let (before, changed) = (boxes(&cpu), cpu.follow_to(1, target).unwrap());
            moves += changed as usize;
            merges += before - boxes(&cpu);
            for (g, mirror) in &mut swept {
                assert_eq!(g.follow(mirror, 1, target).unwrap(), changed);
            }
        } else if join == JoinOrder::Four {
            let q = 1.0 - 0.4 * (step % 3) as f64;
            let tagger = move |_l: usize, x: [f64; 3], _h: f64| (x[0] - q).abs() < 0.7 && (x[1] - 0.4).abs() < 0.7 && x[2].abs() < 0.7;
            let report = cpu.regrid(&regrid, Some(&tagger)).unwrap();
            regrids += report.changed as usize;
            for (g, mirror) in &mut swept {
                assert_eq!(RefinedStepper::regrid(g, mirror, &mut |r| r.regrid(&regrid, Some(&tagger))).unwrap(), report);
            }
        }
        for ((g, mirror), (which, _)) in swept.iter_mut().zip(asks) {
            g.download_into(mirror).unwrap();
            assert_eq!(trees_differ(&cpu, mirror), 0, "{name}, {which}, step {step}");
        }
    }
    assert!(cpu.levels.iter().flatten().all(|b| b.grid.raw().iter().all(|v| v.is_finite())));
    println!("{name}: {steps} steps, {moves} moves, {merges} boxes merged, {regrids} regrids, plans {:?}: 0 values differ", asks.iter().map(|a| a.0).collect::<Vec<_>>());
    assert!(moves >= 3 && merges >= 1, "{moves} moves, {merges} merges");
}

fn homes() -> Vec<(&'static str, Ask)> {
    HOMES.iter().map(|(name, k)| (*name, ask(*k, None))).collect()
}

fn scheme(formulation: Formulation, impose: bool) -> Z4cParams {
    let damping = if formulation == Formulation::Bssn { Damping::NONE } else { Damping::default() };
    Z4cParams { formulation, damping, impose_algebraic_constraints: impose, ..Z4cParams::default() }
}

/// X1.
#[test]
fn a_swept_tree_that_moves_and_merges_matches_the_processor() {
    follows("X1, Z4c", &|| two_chains(None, true, JoinOrder::Four), &Z4cParams::default(), &homes(), 14);
}

/// X1: the other equations, edges and joins.
#[test]
fn a_swept_tree_matches_with_every_scheme_edge_and_join() {
    follows("X1, BSSN, constraints imposed, NewRad", &|| two_chains(None, true, JoinOrder::Four), &scheme(Formulation::Bssn, true), &homes()[1..], 5);
    follows("X1, CCZ4, Sommerfeld", &|| two_chains(None, false, JoinOrder::Four), &scheme(Formulation::Ccz4, false), &homes()[1..], 5);
    follows("X1, Z4c, joins of order 6, constraints imposed", &|| two_chains(None, true, JoinOrder::Six), &scheme(Formulation::Z4c, true), &homes()[1..], 5);
}

/// X1: windows of every thickness, also of one plane.
#[test]
fn the_thickness_of_the_windows_changes_no_value() {
    if !gpu_available() {
        return;
    }
    let (make, p) = (|| two_chains(None, true, JoinOrder::Four), Z4cParams::default());
    let mut cpu = make();
    (0..3).for_each(|_| cpu.step(0.2, &p, EPS));
    for thick in [1, 2, 3, 5, 8, 13, 28, 29] {
        let mut g = SweptTree::new(&make(), open(1).unwrap().remove(0), ask(1, Some(thick))).unwrap();
        (0..3).for_each(|_| g.step(0.2, &p, EPS).unwrap());
        counted(&g, Moved::default(), 3);
        let mut mirror = make();
        g.download_into(&mut mirror).unwrap();
        assert_eq!(trees_differ(&cpu, &mirror), 0, "windows of {thick}");
    }
    println!("X1: windows of 1 to 29 planes: 0 values differ");
}

/// X2.
#[test]
fn a_swept_tree_with_matter_matches_the_processor() {
    let matters: [(&str, Arc<dyn Matter>); 3] =
        [("light", Arc::new(Maxwell)), ("a boson star's field", Arc::new(ComplexScalarField::new(Potential::Solitonic { sigma0: 0.2 }))), ("a Proca field", Arc::new(ProcaField::new(0.4, 1.0)))];
    for (name, m) in matters {
        follows(&format!("X2, {name}"), &|| two_chains(Some(m.clone()), true, JoinOrder::Four), &Z4cParams::default(), &homes()[1..], 5);
    }
}

/// The shift at the points a run follows, without the rest.
#[test]
fn the_shift_at_a_point_is_the_whole_states() {
    if !gpu_available() {
        return;
    }
    let (make, p) = (|| two_chains(None, true, JoinOrder::Four), Z4cParams::default());
    let mut cpu = make();
    cpu.step(0.2, &p, EPS);
    let points = [[-4.7, 0.1, 0.05], [4.75, -0.1, 0.0], [0.3, 1.0, 2.0]];
    for (name, on_card) in HOMES {
        let mut g = SweptTree::new(&make(), open(1).unwrap().remove(0), ask(on_card, None)).unwrap();
        g.step(0.2, &p, EPS).unwrap();
        let mut r = make();
        r.levels.iter_mut().flatten().for_each(|b| b.grid.raw_mut().fill(f64::NAN));
        g.download_shift_near(&mut r, &points).unwrap();
        for x in points {
            assert_eq!(r.shift_at(x).unwrap().map(f64::to_bits), cpu.shift_at(x).unwrap().map(f64::to_bits), "{name}: {x:?}");
        }
    }
}

/// X6: a budget is kept while the run is built and steps, whatever it is, and one that cannot be kept is refused with the least that can.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn a_swept_tree_stays_within_its_budget() {
    let (make, p) = (|| two_chains(None, true, JoinOrder::Four), Z4cParams::default());
    let swept = |ask: Ask| SweptTree::new(&make(), open(1).unwrap().remove(0), ask);
    let (none, all) = (swept(ask(0, Some(4))).unwrap().takes(), swept(Ask::within(u64::MAX)).unwrap().takes());
    assert!(none.card < all.card && all.moved == Moved::default() && all.host == 0);
    let mut seen = std::collections::BTreeSet::new();
    for k in 0..=8 {
        let budget = none.card + (all.card - none.card) * k / 8;
        let held = crate::device::card_bytes(0).0;
        crate::device::reset_device_peak();
        let mut g = swept(Ask::within(budget)).unwrap();
        g.step(0.2, &p, EPS).unwrap();
        let peak = crate::device::card_bytes(0).1 - held;
        assert!(peak <= g.takes().card && g.takes().card <= budget, "{peak} of {} planned, {budget} allowed", g.takes().card);
        counted(&g, Moved::default(), 1);
        seen.insert(g.takes().moved.to_card);
    }
    assert!(seen.len() >= 3, "the budget must decide what waits in main memory: {seen:?}");
    let e = swept(Ask::within(none.card / 4)).err().unwrap();
    assert!(e.contains("RAM expansion needs at least") && e.contains("the budget is"), "{e}");
}

/// While it lives, the streams of the emulated cards run ahead of each other at random, as far as their events allow.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
struct Ahead;

#[cfg(all(feature = "emulate", not(feature = "hip")))]
impl Ahead {
    fn at_random(seed: u64) -> Self {
        crate::device::run_ahead(Some(seed));
        Self
    }
}

#[cfg(all(feature = "emulate", not(feature = "hip")))]
impl Drop for Ahead {
    fn drop(&mut self) {
        crate::device::run_ahead(None);
    }
}

/// X1 and X3 in other orders that the events allow a card.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn the_order_of_the_streams_changes_no_value() {
    let (make, p) = (|| two_chains(None, true, JoinOrder::Four), Z4cParams::default());
    let mut cpu = make();
    (0..2).for_each(|_| cpu.step(0.2, &p, EPS));
    for seed in 1..=4 {
        let _streams = Ahead::at_random(seed);
        let mut g = SweptTree::new(&make(), open(1).unwrap().remove(0), ask(seed as usize % 3, Some(6))).unwrap();
        (0..2).for_each(|_| g.step(0.2, &p, EPS).unwrap());
        let mut mirror = make();
        g.download_into(&mut mirror).unwrap();
        assert_eq!(trees_differ(&cpu, &mirror), 0, "seed {seed}");
        let (mut cpu, mut g) = a_universe(16, Formulation::Bssn, ask(0, Some(5)));
        for _ in 0..2 {
            let dt = cpu.time_step(0.25, 0.01, 10.0);
            g.advance(dt, cpu.tau).unwrap();
            cpu.step(dt);
        }
        assert_eq!(state(&g, cpu.grid.raw().len()).iter().zip(cpu.grid.raw()).filter(|(a, b)| a != b).count(), 0, "a universe, seed {seed}");
    }
    println!("X1, X3: four other orders of the streams: 0 values differ");
}

/// X8.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn what_is_wrong_in_a_sweep_is_noticed() {
    let (make, p) = (|| two_chains(None, true, JoinOrder::Four), Z4cParams::default());
    let mut cpu = make();
    (0..2).for_each(|_| cpu.step(0.2, &p, EPS));
    let run = |fault: Fault| {
        // (what is late shows only if the streams run ahead of each other)
        let _streams = Ahead::at_random(7);
        let mut g = SweptTree::new(&make(), open(1).unwrap().remove(0), ask(0, Some(8))).unwrap();
        g.fault(fault);
        (0..2).for_each(|_| g.step(0.2, &p, EPS).unwrap());
        let mut mirror = make();
        g.download_into(&mut mirror).unwrap();
        trees_differ(&cpu, &mirror)
    };
    assert_eq!(run(Fault::None), 0);
    for fault in [Fault::KeptPlane, Fault::SavedEarly, Fault::PatchesExchanged] {
        let d = run(fault);
        println!("X8: {fault:?}: {d} values differ");
        assert!(d > 0, "{fault:?} is not noticed");
    }
    let universe = |fault: Fault| {
        let _streams = Ahead::at_random(7);
        let (mut cpu, mut g) = a_universe(16, Formulation::Bssn, ask(0, Some(5)));
        g.fault(fault);
        let dt = cpu.time_step(0.25, 0.01, 10.0);
        g.advance(dt, cpu.tau).unwrap();
        cpu.step(dt);
        state(&g, cpu.grid.raw().len()).iter().zip(cpu.grid.raw()).filter(|(a, b)| a != b).count()
    };
    assert_eq!(universe(Fault::None), 0);
    for fault in [Fault::KeptPlane, Fault::SavedEarly, Fault::WrappedLate] {
        let d = universe(fault);
        println!("X8: a universe, {fault:?}: {d} values differ");
        assert!(d > 0, "{fault:?} is not noticed");
    }
}

fn a_universe(n: usize, scheme: Formulation, ask: Ask) -> (CosmoEvolver, SweptPeriodic) {
    let spec = initial::CurvatureSpec { spectrum: Lognormal { amplitude: 0.05, width: 0.3, k_star: 2.0 }, seed: 11 };
    let cpu = initial::build(n, 2.0 * std::f64::consts::PI, Some(&spec), cosmo_params(scheme, 0.02, 0.0), EPS, CosmoGauge { h0: 10.0, mu_l: 4.0 });
    let g = SweptPeriodic::cosmology(&cpu, open(1).unwrap().remove(0), &ask).unwrap();
    (cpu, g)
}

fn state(g: &SweptPeriodic, len: usize) -> Vec<f64> {
    let mut out = vec![0.0; len];
    g.download(&mut out);
    out
}

/// The values that differ from those without RAM expansion in any bit, and from the processor's (where a zero may have the other sign, as on
/// every card).
fn differs(g: &SweptPeriodic, one: &GpuPeriodic, cpu: &[f64]) -> [usize; 2] {
    let (swept, mut out) = (state(g, cpu.len()), vec![0.0; cpu.len()]);
    one.download(&mut out).unwrap();
    [differing(&swept, &out), swept.iter().zip(cpu).filter(|(a, b)| a != b).count()]
}

fn periodic_counted(g: &SweptPeriodic, steps: u64) {
    assert_eq!(g.moved(), g.takes().moved.times(steps), "X5");
    assert_eq!(g.held(), g.takes().card, "X6");
}

/// X3.
#[test]
fn a_swept_universe_matches_the_processor() {
    if !gpu_available() {
        return;
    }
    for (scheme, n, thick) in [(Formulation::Bssn, 16, Some(1)), (Formulation::Bssn, 16, Some(7)), (Formulation::Z4c, 20, None), (Formulation::Bssn, 12, Some(100)), (Formulation::Z4c, 28, Some(9))] {
        let (mut cpu, mut g) = a_universe(n, scheme, ask(0, thick));
        let mut one = GpuPeriodic::cosmology(&cpu).unwrap();
        for _ in 0..3 {
            let dt = cpu.time_step(0.25, 0.01, 10.0);
            g.advance(dt, cpu.tau).unwrap();
            one.step(dt, cpu.tau).unwrap();
            cpu.step(dt);
            assert_eq!(differs(&g, &one, cpu.grid.raw()), [0; 2], "{scheme:?}, {n}³, windows {thick:?}");
        }
        assert!(cpu.grid.raw().iter().all(|v| v.is_finite()));
        periodic_counted(&g, 3);
        println!("X3: a universe, {scheme:?}, {n}³, windows {thick:?}: 0 values differ over 3 steps");
    }
}

/// X3: the vacuum grid.
#[test]
fn a_swept_periodic_grid_matches_the_processor() {
    if !gpu_available() {
        return;
    }
    for (scheme, impose) in [(Formulation::Z4c, false), (Formulation::Bssn, true)] {
        let (n, p) = (18, self::scheme(scheme, impose));
        let k = 2.0 * std::f64::consts::PI / n as f64;
        let mut cpu = RefinedTree::new(vec![vec![(Z4cGrid::new(n, 0.3, Z4cBoundary::Periodic), [0.0; 3])]]).unwrap();
        cpu.fill_from_adm(|x| {
            let s = |a: usize| (k * x[a] / 0.3).sin();
            ([1.0 + 0.01 * s(1), 0.0, 0.0, 1.0 + 0.01 * s(2), 0.0, 1.0], [0.0; 6], 1.0 + 0.02 * s(0), [0.01 * s(1), 0.0, 0.005 * s(0)])
        });
        let mut g = SweptPeriodic::vacuum(&cpu, open(1).unwrap().remove(0), &ask(0, Some(6))).unwrap();
        let mut one = GpuPeriodic::of_grid(&cpu.levels[0][0].grid, p, EPS).unwrap();
        for _ in 0..3 {
            cpu.step(0.07, &p, EPS);
            one.step(0.07, 0.0).unwrap();
            RefinedStepper::step(&mut g, 0.07, &p, EPS).unwrap();
            assert_eq!(differs(&g, &one, cpu.levels[0][0].grid.raw()), [0; 2], "{scheme:?}");
        }
        periodic_counted(&g, 3);
        println!("X3: a periodic grid, {scheme:?}: 0 values differ over 3 steps");
    }
}


/// What section 2 of the plan says: a universe loads its state once, and 24 planes more.
#[test]
fn a_universe_moves_its_state_once_a_step() {
    let p = PeriodicPlan::new(512, 26, &Ask::within(24_000_000_000)).unwrap();
    let plane = 8 * 26 * 512 * 512;
    assert_eq!(p.takes.moved, Moved { to_card: (512 + WRAP as u64) * plane, to_host: 512 * plane });
    assert!(p.takes.card < 24_000_000_000);
}

/// X7: seconds per step with and without RAM expansion, on a real card with 24 GB (`NR_RAM_POINTS`: other points per side of the tree's
/// boxes). At most twice the time, also with every box in main memory.
#[test]
#[ignore = "a real card: minutes"]
fn ram_expansion_takes_at_most_twice_the_time() {
    use roemer_core::spacetime::cosmology::CosmoStepper;
    use std::time::Instant;
    let points = |name: &str, or: usize| std::env::var(name).ok().map_or(or, |v| v.parse().unwrap());
    // (the first step makes the time histories; then the median of five)
    let seconds = |step: &mut dyn FnMut()| {
        step();
        let mut all: Vec<f64> = (0..5).map(|_| { let start = Instant::now(); step(); start.elapsed().as_secs_f64() }).collect();
        all.sort_by(f64::total_cmp);
        all[2]
    };
    let mut slow = Vec::new();
    let (n, p) = (points("NR_RAM_POINTS", 161), Z4cParams::default());
    let make = || {
        let mut t = RefinedTree::new((0..5).map(|l| vec![(Z4cGrid::new(n, 0.8 / (1 << l) as f64, Z4cBoundary::Sommerfeld), [0.0; 3])]).collect()).unwrap();
        t.fill_from_adm(pulse);
        t
    };
    let tree = make();
    let whole = {
        let mut g = crate::GpuRefinedTree::new(&tree).unwrap();
        // (a step ends with the card at rest)
        seconds(&mut || { RefinedStepper::step(&mut g, 0.2, &p, EPS).unwrap(); g.synchronize().unwrap() })
    };
    println!("X7: five boxes of {n}³: {whole:.3} s without RAM expansion");
    for on_card in [5, 2, 1, 0] {
        let mut g = SweptTree::new(&tree, open(1).unwrap().remove(0), ask(on_card, None)).unwrap();
        let t = seconds(&mut || { g.step(0.2, &p, EPS).unwrap(); g.synchronize().unwrap() });
        println!("X7: {on_card} of them on the card: {t:.3} s, {:.2} times as long; {}", t / whole, RefinedStepper::describe(&g).unwrap());
        slow.extend((t > 2.0 * whole).then_some((on_card, t / whole)));
    }
    drop(tree);
    let n = points("NR_RAM_UNIVERSE", 256);
    let (cpu, mut g) = a_universe(n, Formulation::Bssn, ask(0, None));
    let dt = cpu.time_step(0.25, 0.01, 10.0);
    // (its step ends with the card at rest)
    let swept = seconds(&mut || g.advance(dt, cpu.tau).unwrap());
    let text = CosmoStepper::describe(&g).unwrap();
    drop(g);
    let mut g = GpuPeriodic::cosmology(&cpu).unwrap();
    let whole = seconds(&mut || { CosmoStepper::step(&mut g, dt, cpu.tau).unwrap(); g.synchronize().unwrap() });
    println!("X7: a universe of {n}³: {whole:.3} s without, {swept:.3} s with RAM expansion, {:.2} times as long; {text}", swept / whole);
    slow.extend((swept > 2.0 * whole).then_some((usize::MAX, swept / whole)));
    assert!(slow.is_empty(), "more than twice the time (boxes on the card, ratio; the universe last): {slow:?}");
}
