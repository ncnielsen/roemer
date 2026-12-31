//! V2 (`plan_multi_gpu.md`, 4q): matter in blocks: the fields of boson and Proca stars, Maxwell with divergence cleaning, and a
//! user's own model (a `PointMatter`), identical in every bit to one card and to the processor.

use super::*;
use roemer_core::fields::complex_scalar::{ComplexScalarField, Potential};
use roemer_core::fields::proca::{star as proca_star, ProcaField};
use roemer_core::initial_data::boson_star::{self, BosonStar, BosonStarData, Superposition};
use crate::point_matter_tests::models::{Scalar, Solitonic};
use roemer_core::spacetime::matter::{MatterDerivs, MatterPoint, MaxwellCleaning, StressEnergy};
use roemer_core::spacetime::z4c::Z4C_FIELDS;

const SOLITONIC: Potential = Potential::Solitonic { sigma0: 0.2 };
const CLEANING: MaxwellCleaning = MaxwellCleaning::new(1.0);

/// A model with its data on a tree.
pub(in crate::multi) struct Kind {
    pub name: &'static str,
    pub matter: Arc<dyn Matter>,
    fill: Box<dyn Fn(&mut RefinedTree)>,
}

/// Every matter field of `t` a different smooth profile round x = ±4.6, from field `first` on.
fn ripple(t: &mut RefinedTree, first: usize, size: f64) {
    for node in t.levels.iter_mut().flatten() {
        let (n, o) = (node.grid.n(), node.origin);
        let st = node.grid.raw().len() / n.pow(3);
        for p in 0..n.pow(3) {
            let x = node.grid.point(p / (n * n), (p / n) % n, p % n);
            let x: [f64; 3] = std::array::from_fn(|a| x[a] + o[a]);
            for f in first..st - Z4C_FIELDS {
                let c = if f % 2 == 0 { 4.6 } else { -4.6 };
                let r2 = (x[0] - c).powi(2) + x[1] * x[1] + (1.0 + 0.1 * f as f64) * x[2] * x[2];
                node.grid.raw_mut()[p * st + Z4C_FIELDS + f] = size * (1.0 + 0.3 * x[1] + 0.05 * f as f64 * x[2]) * (-r2 / 6.0).exp();
            }
        }
    }
}

/// A boosted star of this potential, off the boxes' centres, with a phase; its lapse, shift and curvature too.
fn boson(name: &'static str, potential: Potential, amplitude: f64) -> Kind {
    let star = Arc::new(BosonStar::solve(potential, amplitude, boson_star::SolveOptions { dr: 2e-3, ..Default::default() }).unwrap());
    let placed = boson_star::PlacedStar { star, position: [4.9, -0.3, 0.2], velocity: [0.25, 0.1, -0.05], phase: 0.7 };
    let data = BosonStarData::new(vec![placed], Superposition::Plain).unwrap();
    Kind { name, matter: Arc::new(ComplexScalarField::new(potential)), fill: Box::new(move |t| data.fill_tree(t)) }
}

pub(in crate::multi) fn proca() -> Kind {
    let star = Arc::new(proca_star::ProcaStar::solve(0.03, proca_star::SolveOptions { dr: 2e-3, ..Default::default() }).unwrap());
    let placed = proca_star::PlacedStar { star, position: [4.9, -0.3, 0.2], velocity: [0.25, 0.1, -0.05], phase: 0.7 };
    let data = proca_star::ProcaStarData::new(vec![placed]).unwrap();
    // (the cleaning variable is 0 in the data: give it values)
    let fill = move |t: &mut RefinedTree| {
        data.fill_tree(t);
        ripple(t, 20, 1e-3);
    };
    Kind { name: "a Proca star", matter: Arc::new(ProcaField::new(1.0, 1.0)), fill: Box::new(fill) }
}

pub(in crate::multi) fn cleaning() -> Kind {
    Kind { name: "Maxwell with cleaning", matter: Arc::new(CLEANING), fill: Box::new(|t| ripple(t, 0, 1e-2)) }
}

pub(in crate::multi) fn users() -> Kind {
    Kind { name: "a user's scalar field", matter: Arc::new(Scalar { m: 0.5 }), fill: Box::new(|t| ripple(t, 0, 1e-2)) }
}

/// The boson star with a copy of its field written as a user would. The star's data ask for the built-in field: they are made on a tree of the same
/// boxes that has it.
pub(in crate::multi) fn copied() -> Kind {
    let star = solitonic();
    let fill = move |t: &mut RefinedTree| {
        let same = |g: &Z4cGrid| Z4cGrid::new_with_matter(g.n(), g.h(), Z4cBoundary::Sommerfeld, star.matter.clone());
        let mut with = RefinedTree::new(t.levels.iter().map(|l| l.iter().map(|b| (same(&b.grid), b.origin)).collect()).collect()).unwrap();
        (star.fill)(&mut with);
        for (to, from) in t.levels.iter_mut().flatten().zip(with.levels.iter().flatten()) {
            to.grid.raw_mut().copy_from_slice(from.grid.raw());
        }
    };
    Kind { name: "a boson star with a user's field", matter: Arc::new(Solitonic { sigma0: 0.2 }), fill: Box::new(fill) }
}

pub(in crate::multi) fn solitonic() -> Kind {
    boson("a boson star (solitonic)", SOLITONIC, 0.147)
}

impl Kind {
    /// Layout W with this matter.
    fn wide(&self) -> RefinedTree {
        let mut t = two_chains(Some(self.matter.clone()));
        (self.fill)(&mut t);
        t
    }

    /// Layout W with fewer points, for the short tests: still every box is cut (33 points, 2 × 21, 2 × 17).
    fn narrow(&self) -> RefinedTree {
        self.chains([33, 21, 17], 5.6)
    }

    /// The small chains of GM5, centred at ±x.
    fn small(&self, x: f64) -> RefinedTree {
        self.chains([29, 17, 9], x)
    }

    /// Two chains of boxes centred at ±x, with these points per side on each level.
    fn chains(&self, [root, first, second]: [usize; 3], x: f64) -> RefinedTree {
        let mut layout = RefinedTree::puncture_layout_with(root, first, 0.8, 3, 1, [0.0; 3], &[[-x, 0.0, 0.0], [x, 0.0, 0.0]], Some(self.matter.clone()));
        for (g, _) in layout[2].iter_mut() {
            *g = Z4cGrid::new_with_matter(second, 0.2, Z4cBoundary::Sommerfeld, self.matter.clone());
        }
        let mut t = RefinedTree::new(layout).unwrap();
        t.levels[0][0].grid.set_radpower(Some(1.0));
        t.fill_from_adm(small_pulse);
        (self.fill)(&mut t);
        t
    }

    fn one_card(&self, t: &RefinedTree) -> GpuRefinedTree {
        GpuRefinedTree::new(t).unwrap()
    }

    /// On k cards, if the machine has them, the last ones perhaps on the second computer; planned with the saved numbers, so that all get a part whatever else this machine does.
    fn blocks(&self, t: &RefinedTree, k: usize, options: Options) -> Option<BlockedTree> {
        let (cards, link) = open_on_both(k)?;
        let two = link.is_some();
        let b = BlockedTree::on(t, cards, options, Some(saved(k)), link).unwrap();
        // (the chosen cuts may leave a small tree on one card)
        assert!(!two || options.block_points.is_none() || b.levels.iter().flat_map(|l| &l.plan.spots).any(|s| !b.cards.has(s.card)), "no block on the other computer");
        Some(b)
    }

    fn fields(&self) -> usize {
        Z4C_FIELDS + self.matter.field_names().len()
    }
}

/// A tree with a kind's fields: [`Kind::wide`] or [`Kind::narrow`].
type Start = fn(&Kind) -> RefinedTree;

/// Copy the state and time histories of `from` into `to`, which has the same boxes.
fn copy_state(from: &RefinedTree, to: &mut RefinedTree) {
    for l in 0..from.levels.len() {
        for i in 0..from.levels[l].len() {
            to.levels[l][i].grid.raw_mut().copy_from_slice(from.levels[l][i].grid.raw());
            to.set_older(l, i, from.older(l, i).map(|o| o.to_vec()));
        }
    }
    to.t = from.t;
}

/// The processor's tree after each of `steps` steps from `start`, checked against one card and against standing still.
fn expected(kind: &Kind, start: Start, steps: usize) -> Vec<RefinedTree> {
    let (mut cpu, mut mirror) = (start(kind), start(kind));
    let mut one = kind.one_card(&mirror);
    let mut after = Vec::new();
    for _ in 0..steps {
        cpu.step(0.2, &Z4cParams::default(), 0.1);
        one.step(0.2, &Z4cParams::default(), 0.1).unwrap();
        one.download_into(&mut mirror).unwrap();
        assert_eq!(trees_differ(&cpu, &mirror).0, 0, "{}: one card and the processor", kind.name);
        let mut copy = start(kind);
        copy_state(&cpu, &mut copy);
        after.push(copy);
    }
    // every matter field of every box is finite and has moved
    let last = after.last().unwrap();
    for (a, b) in start(kind).levels.iter().flatten().zip(last.levels.iter().flatten()) {
        let st = kind.fields();
        for f in Z4C_FIELDS..st {
            let values = || b.grid.raw().iter().skip(f).step_by(st);
            assert!(values().all(|v| v.is_finite()), "{}: field {f} is not finite", kind.name);
            assert!(values().zip(a.grid.raw().iter().skip(f).step_by(st)).any(|(x, y)| x != y), "{}: field {f} never changes: no test", kind.name);
        }
    }
    after
}

/// `kind` on k cards cut by `options`, compared with `after` at every step. After the first step the state moves to a tree on
/// `then.0` cards, cut by `then.1`.
fn matter_matches(kind: &Kind, start: Start, after: &[RefinedTree], (k, options): (usize, Options), then: (usize, Options), how: &str) {
    let mut mirror = start(kind);
    let Some(mut b) = kind.blocks(&mirror, k, options) else { return };
    let mut total = 0;
    for (step, expected) in after.iter().enumerate() {
        if step == 1 {
            drop(b);
            let Some(next) = kind.blocks(&mirror, then.0, then.1) else { return };
            b = next;
        }
        b.step(0.2, &Z4cParams::default(), 0.1).unwrap();
        b.download_into(&mut mirror).unwrap();
        let (d, n) = trees_differ(expected, &mirror);
        assert_eq!(d, 0, "{}, {k} cards, {how}, step {step}: {d} of {n} values differ", kind.name);
        total += n;
    }
    println!("GM10 {}: {k} cards, then {}, {how}: 0 of {total} values differ over {} steps", kind.name, then.0, after.len());
}

/// GM10 (V2-a): a refinement tree with matter, in blocks.
fn a_tree_with(kind: Kind) {
    if !gpu_available() {
        println!("GM10 skipped: no GPU device");
        return;
    }
    let after = expected(&kind, Kind::narrow, 2);
    matter_matches(&kind, Kind::narrow, &after, (2, about(8, 2)), (3, about(12, 0)), "blocks of about 8, scattered, then of about 12, in order");
    matter_matches(&kind, Kind::narrow, &after[..1], (2, Options::default()), (2, Options::default()), "the chosen cuts");
}

#[test]
fn a_boson_star_in_blocks_matches_one_card() {
    a_tree_with(solitonic());
}

#[test]
fn a_proca_star_in_blocks_matches_one_card() {
    a_tree_with(proca());
}

#[test]
fn maxwell_with_cleaning_in_blocks_matches_one_card() {
    a_tree_with(cleaning());
}

#[test]
fn a_users_matter_in_blocks_matches_one_card() {
    a_tree_with(users());
    a_tree_with(copied());
}

/// GM10, the whole matrix: every model, 1 to 4 cards, every assignment, pieces and whole, random orders; and each way of cutting
/// of the short test, for every step.
#[test]
#[ignore = "long in emulation; run it before a merge"]
fn matter_in_blocks_matches_one_card_whole_matrix() {
    let kinds = [solitonic(), boson("a boson star (mini)", Potential::Mini, 0.07), boson("a boson star (self-interacting)", Potential::SelfInteracting { lambda: 40.0 }, 0.05), proca(), cleaning(), users(), copied()];
    for kind in kinds {
        let after = expected(&kind, Kind::wide, 3);
        let mut seed = 0;
        for k in 1..=4 {
            for (a, (order, _)) in assignments(k).iter().enumerate() {
                seed += 1;
                in_order((seed % 2 == 0).then_some(seed));
                let (points, pieces) = ([8, 11, 12][a], [Some(true), Some(false), None][(seed % 3) as usize]);
                let options = Options { pieces, ..about(points, a) };
                matter_matches(&kind, Kind::wide, &after, (k, options), (1 + k % 4, options), &format!("blocks of about {points}, {order}, pieces {pieces:?}, order {seed}"));
            }
        }
        in_order(None);
        for ((k, then), options, how) in [((2, 3), about(8, 2), "blocks of about 8, scattered"), ((3, 2), about(12, 0), "blocks of about 12, in order"), ((2, 2), Options::default(), "the chosen cuts")] {
            matter_matches(&kind, Kind::wide, &after, (k, options), (then, options), how);
        }
    }
}

/// GM11 (V2-b): the boxes move on the cards and merge, with a field in them.
pub(in crate::multi) fn moves_with(kind: Kind, k: usize) {
    if !gpu_available() {
        println!("GM11 skipped: no GPU device");
        return;
    }
    let p = Z4cParams::default();
    let (mut cpu, mut mirror, mut mirror_one) = (kind.small(4.0), kind.small(4.0), kind.small(4.0));
    let Some(mut b) = kind.blocks(&mirror, k, SMALL) else { return };
    let mut one = kind.one_card(&mirror_one);
    let points = approach(4.0);
    let mut seen = Followed::default();
    for step in 0..6 {
        cpu.step(0.2, &p, 0.1);
        one.step(0.2, &p, 0.1).unwrap();
        b.step(0.2, &p, 0.1).unwrap();
        let pts = points(step);
        let target = FollowTarget::Punctures(&pts);
        if cpu.needs_follow_to(1, target) {
            if cpu.plan_follow(1, target).is_some() { seen.on_cards += 1 } else { seen.with_merges += 1 }
            cpu.follow(1, &pts).unwrap();
            one.follow(&mut mirror_one, 1, target).unwrap();
            assert!(b.follow(&mut mirror, 1, target).unwrap());
        }
        b.download_into(&mut mirror).unwrap();
        one.download_into(&mut mirror_one).unwrap();
        let (d, n) = trees_differ(&cpu, &mirror);
        assert_eq!((d, trees_differ(&cpu, &mirror_one).0), (0, 0), "{}, {k} cards, step {step}: of {n} values, blocks and one card", kind.name);
    }
    assert!(seen.on_cards >= 1 && seen.with_merges == 1, "{seen:?}");
    println!("GM11 {}: {k} cards, {} moves and a merge: 0 values differ over 6 steps", kind.name, seen.on_cards);
}

#[test]
fn a_boson_stars_boxes_move_and_merge() {
    moves_with(solitonic(), 2);
}

/// W6 of `benchmarks/runs/several_cards/PLAN.md`.
#[test]
#[ignore = "for a computer with four cards; in emulation some minutes"]
fn a_boson_star_on_one_to_four_cards() {
    one_to_four().for_each(|k| moves_with(solitonic(), k));
}

#[test]
fn boxes_with_a_users_matter_move_and_merge() {
    moves_with(users(), 3);
}

/// GM12 (V2-g): the halos of the matter fields alone left out, on each level, change values.
#[test]
fn a_missing_matter_halo_is_noticed() {
    if !gpu_available() {
        println!("GM12 skipped: no GPU device");
        return;
    }
    for kind in [solitonic(), users()] {
        let mut good = kind.narrow();
        good.step(0.2, &Z4cParams::default(), 0.1);
        for left_out in [LeftOut::Nothing, LeftOut::MatterHalos(0), LeftOut::MatterHalos(1), LeftOut::MatterHalos(2)] {
            let mut out = kind.narrow();
            let Some(mut b) = kind.blocks(&out, 2, about(8, 0)) else { return };
            b.left_out = left_out;
            b.step(0.2, &Z4cParams::default(), 0.1).unwrap();
            b.download_into(&mut out).unwrap();
            let (d, total) = trees_differ(&good, &out);
            println!("GM12 {} {left_out:?}: {d} of {total} values differ", kind.name);
            assert_eq!(d > 0, left_out != LeftOut::Nothing, "{} {left_out:?}", kind.name);
        }
    }
}

/// V2-f: the bytes on each card against the estimate, for each number of fields; the peak while boxes move.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn memory_with_matter_is_as_estimated() {
    use crate::device::{card_bytes, reset_device_peak};
    for kind in [users(), cleaning(), solitonic(), proca()] {
        for k in 1..=3 {
            let start = kind.wide();
            let estimate = memory::bytes(&plans(&start, Some(8), k), kind.fields(), true, k).unwrap();
            assert!((0..k).all(|c| card_bytes(c).0 == 0), "something is left on the cards");
            let b = kind.blocks(&start, k, Options { block_points: Some(8), ..Options::default() }).unwrap();
            for (c, &e) in estimate.iter().enumerate() {
                let off = card_bytes(c).0 as f64 / e as f64 - 1.0;
                println!("{} ({} fields), card {} of {k}: {:.2} MB held, {:+.3} % from the estimate", kind.name, kind.fields(), c + 1, card_bytes(c).0 as f64 / 1e6, 100.0 * off);
                assert!(off.abs() < 0.02);
            }
            drop(b);
            // a move of every chain box
            let mut r = kind.small(4.8);
            let options = Options { block_points: Some(8), ..Options::default() };
            let estimate = memory::bytes(&plans(&r, Some(8), k), kind.fields(), true, k).unwrap();
            let mut b = kind.blocks(&r, k, options).unwrap();
            reset_device_peak();
            assert!(b.follow(&mut r, 1, FollowTarget::Punctures(&[[-4.8, 0.9, 0.0], [4.8, -0.9, 0.0]])).unwrap());
            for (c, &e) in estimate.iter().enumerate() {
                let peak = card_bytes(c).1 as f64 / e as f64;
                println!("  a move of small boxes: peak on card {} {peak:.3} of the estimate", c + 1);
                assert!(peak < 1.05);
            }
        }
    }
}

/// Six fields, as Maxwell has, but other equations.
struct SixDecayingFields;

impl Matter for SixDecayingFields {
    fn name(&self) -> &str {
        "six-decaying-fields"
    }
    fn field_names(&self) -> &[&'static str] {
        &["a", "b", "c", "d", "e", "f"]
    }
    fn stress_energy(&self, _p: &MatterPoint, _: &MatterDerivs) -> StressEnergy {
        StressEnergy { rho: 0.0, s_i: [0.0; 3], s_ij: [0.0; 6], s: 0.0 }
    }
    fn rhs(&self, p: &MatterPoint, _d: &MatterDerivs, out: &mut [f64]) {
        out.iter_mut().zip(p.fields).for_each(|(o, f)| *o = -f);
    }
}

/// V2-h: refused by name: a model with functions of its own, two models in one tree, also if only a parameter differs.
#[test]
fn unknown_matter_is_refused_by_name() {
    if open(2).is_none() {
        return;
    }
    let tree = |a: Arc<dyn Matter>, b: Arc<dyn Matter>| {
        let grid = |n, h, m| vec![(Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, m), [0.0; 3])];
        RefinedTree::new(vec![grid(17, 0.4, a), grid(17, 0.2, b)]).map_err(|e| e.to_string())
    };
    let same = |m: Arc<dyn Matter>| tree(m.clone(), m);
    let refused = |r: Result<RefinedTree, String>, says: &[&str]| {
        let e = r.and_then(|r| BlockedTree::new(&r, open(2).unwrap(), Options::default()).map(|_| ())).expect_err("refused");
        println!("{e}");
        assert!(says.iter().all(|s| e.contains(s)), "no {says:?} in: {e}");
    };
    refused(same(Arc::new(SixDecayingFields)), &["six-decaying-fields", "PointMatter"]);
    refused(tree(Arc::new(CLEANING), Arc::new(MaxwellCleaning::new(0.5))), &["level 1", CLEANING.name(), "parameters"]);
    refused(tree(Arc::new(Scalar { m: 1.0 }), Arc::new(Scalar { m: 0.5 })), &["level 1", "massive-scalar", "parameters"]);
    refused(tree(Arc::new(Maxwell), Arc::new(SixDecayingFields)), &["level 1", "six-decaying-fields", Maxwell.name()]);
}

/// Matter with functions of its own is refused by name on both computers, before a card is given work.
#[test]
fn two_computers_refuse_matter_that_only_a_processor_runs() {
    let Some(cards) = open(1) else { return };
    let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
    let socket = std::net::TcpStream::connect(listener.local_addr().unwrap()).unwrap();
    let other = std::thread::spawn(move || pair::assist(listener.accept().unwrap().0, open(1).unwrap(), Patience::default()));
    let grid = Z4cGrid::new_with_matter(17, 0.4, Z4cBoundary::Sommerfeld, Arc::new(SixDecayingFields));
    let tree = RefinedTree::new(vec![vec![(grid, [0.0; 3])]]).unwrap();
    let here = BlockedTree::on_two_computers(&tree, cards, Options::default(), socket, Patience::default()).map(|_| ());
    for e in [here, other.join().unwrap()] {
        let e = e.expect_err("refused");
        assert!(e.contains("six-decaying-fields") && e.contains("run on the processor only"), "{e}");
    }
}

/// For two computers (`pair::tests`): a tree that goes on in other blocks after its first step, on `k` cards and then on `then`.
pub(in crate::multi) fn a_tree_on_both(kind: &Kind, k: usize, then: usize) {
    let after = expected(kind, Kind::narrow, 2);
    matter_matches(kind, Kind::narrow, &after, (k, about(8, 2)), (then, about(12, 0)), "blocks of about 8, scattered, then of about 12, in order");
}
