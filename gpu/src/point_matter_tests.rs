//! Matter written as point functions, as an extension writes it, on a card: the bits of the processor, on every way through the kernels.

#[path = "../../solver/tests/point_matter/models.rs"]
pub(crate) mod models;

use super::*;
use crate::multi::{tests::open, BlockedTree, Options};
use crate::printed_equations_tests::{compare_grids, different, fields, Random};
use models::{Exponential, Proca, Scalar, Solitonic};
use numerical_relativity::fields::complex_scalar::{ComplexScalarField, Potential};
use numerical_relativity::fields::proca::ProcaField;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::matter::{Near, PointMatter, Real, StressEnergy};
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS, Z_ALPHA, Z_CHI, Z_GT};
use numerical_relativity::spacetime::z4c_grid::Z4cBoundary;
use std::sync::Arc;

/// Fields that tend to other values than 0 and at other speeds than light's, and none at all.
struct Decaying<const N: usize>;

impl<const N: usize> PointMatter for Decaying<N> {
    fn name(&self) -> &str {
        "decaying"
    }
    fn field_names(&self) -> &[&'static str] {
        &["a", "b", "c"][..N]
    }
    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        at.stress_energy(at.k * at.k, at.dalpha, |a, b| at.gamma(a, b))
    }
    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
        (0..N).for_each(|f| out[f] = -at.f(f));
    }
    fn radiative(&self, f: usize) -> (f64, f64) {
        [(1.0, 0.5), (-0.1, 1.0), (1e-300, 1.0 / 3.0)][f]
    }
}

/// Random numbers, among them χ ≤ 0, no shift, 10^−310 and 10^290. The right-hand side at every point, with both texts, against the processor; then a
/// whole step on one card with both texts, in slabs, and in blocks on 1, 2 and 4 cards. In a step such numbers would spread over the box and leave
/// nothing to compare: there the largest, χ < 0.1 and a metric without an inverse stand in one corner only.
#[test]
fn point_functions_give_the_bits_of_the_processor_everywhere() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let (n, h, dt, eps, p) = (33, 0.37, 1e-3, 0.1, Z4cParams::default());
    let models: [Arc<dyn Matter>; 6] =
        [Arc::new(Exponential { m: 0.7, wave: true }), Arc::new(Scalar { m: 0.7 }), Arc::new(Solitonic { sigma0: 0.2 }), Arc::new(Proca { mu: 0.4, kappa: 1.0 }), Arc::new(Decaying::<3>), Arc::new(Decaying::<0>)];
    for m in models {
        let nf = Z4C_FIELDS + m.field_names().len();
        let (differ, all) = compare_grids([0; 6], Z4cGrid::new_with_matter(17, h, Z4cBoundary::Sommerfeld, m.clone()), None, false);
        println!("{} with {nf} fields, right-hand sides: {differ} of {all} differ", m.name());
        assert!(differ == 0 && all > 0, "{}", m.name());
        let mut start = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, m.clone());
        start.raw_mut().copy_from_slice(&fields(&mut Random(0x2545_f491_4f6c_dd1d), n, nf, true));
        for (i, u) in start.raw_mut().chunks_mut(nf).enumerate() {
            if [i / (n * n), (i / n) % n, i % n].iter().any(|&k| k >= 4) {
                u[Z_CHI] = u[Z_CHI].max(0.1);
                u.iter_mut().filter(|v| v.abs() > 1e10).for_each(|v| *v = 0.0);
                // (else the determinant is below 0 at some points, and its root not a number)
                [Z_GT, Z_GT + 3, Z_GT + 5].into_iter().for_each(|f| u[f] = u[f].max(0.5));
            }
        }
        start.set_radpower(Some(1.0));
        let same = |what: &str, a: &[f64], b: &[f64]| {
            let (differ, all) = different(a, b);
            let finite = a.iter().filter(|v| v.is_finite()).count();
            println!("{} with {nf} fields, {what}: {differ} of {all} differ, {finite} finite", m.name());
            assert!(differ == 0 && finite > all / 2, "{} {what}", m.name());
        };
        let mut out = vec![0.0; start.raw().len()];
        let mut cpu = start.clone();
        cpu.step_rk4(dt, &p, eps);
        let mut card = GpuZ4c::for_grid(&start, Storage::Rk4).unwrap();
        let mut pieces = card.stages.in_pieces().map(|stages| {
            let mut pieces = card.sibling(n, h, start.raw(), Storage::Rk4).unwrap();
            pieces.stages = stages;
            pieces
        });
        for (what, card) in [("one card", &mut card)].into_iter().chain(pieces.as_mut().map(|p| ("one card, in pieces", p))) {
            card.set_radpower(start.radpower()).unwrap();
            card.step_rk4(dt, &p, eps).unwrap();
            card.download_state(&mut out).unwrap();
            same(what, cpu.raw(), &out);
        }
        let mut whole = GpuZ4c::for_grid(&start, Storage::LowStorage).unwrap();
        whole.set_radpower(start.radpower()).unwrap();
        let mut slabs = RamExpansionZ4c::with_source(n, h, nf, start.raw(), 6, Some(grid_source(&start).unwrap())).unwrap();
        slabs.set_radpower(start.radpower()).unwrap();
        let mut other = out.clone();
        whole.step_lsrk(dt, &p, eps).unwrap();
        slabs.step_lsrk(dt, &p, eps).unwrap();
        whole.download_state(&mut out).unwrap();
        slabs.download_state(&mut other).unwrap();
        same("slabs", &out, &other);
        for cards in [1, 2, 4] {
            let Some(cards) = open(cards) else { continue };
            let count = cards.len();
            let mut tree = RefinedTree::new(vec![vec![(start.clone(), [0.0; 3])]]).unwrap();
            let mut blocks = BlockedTree::new(&tree, cards, Options { block_points: Some(8), ..Options::default() }).unwrap();
            blocks.step(dt, &p, eps).unwrap();
            blocks.download_into(&mut tree).unwrap();
            same(&format!("in blocks on {count} cards"), cpu.raw(), tree.levels[0][0].grid.raw());
        }
    }
}

/// On a real card: the time of a step with a built-in model and with its copy written as an extension's, in turns, and of the first step, which
/// compiles the kernels. The copy is always printed from its list; each line says whether the built-in model is, or has its kernels by hand
/// (`Written::printed_on_cards`), as the ratio means something else then. (Criteria: `rebuild_extensions.md`, E4.)
#[test]
#[ignore = "a measurement on a real card, some minutes"]
fn point_functions_speed() {
    let pairs: [[Arc<dyn Matter>; 2]; 2] = [
        [Arc::new(ComplexScalarField::new(Potential::Solitonic { sigma0: 0.2 })), Arc::new(Solitonic { sigma0: 0.2 })],
        [Arc::new(ProcaField::new(0.4, 1.0)), Arc::new(Proca { mu: 0.4, kappa: 1.0 })],
    ];
    let (h, dt, eps, p) = (0.37, 1e-9, 0.1, Z4cParams::default());
    let sizes: &[usize] = if cfg!(feature = "emulate") { &[33] } else { &[65, 129] };
    for pair in pairs {
        let form = if pair[0].written().is_some_and(|w| w.printed_on_cards()) { "printed" } else { "by hand" };
        for &n in sizes {
            let mut cards = pair.each_ref().map(|m| {
                let mut g = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, m.clone());
                let nf = Z4C_FIELDS + m.field_names().len();
                for (i, u) in g.raw_mut().chunks_mut(nf).enumerate() {
                    u.iter_mut().enumerate().for_each(|(f, u)| *u = 1e-3 * ((i * (f + 3)) as f64 * 1e-3).sin());
                    [Z_CHI, Z_ALPHA, Z_GT, Z_GT + 3, Z_GT + 5].into_iter().for_each(|f| u[f] += 1.0);
                }
                GpuZ4c::for_grid(&g, Storage::Rk4).unwrap()
            });
            let steps = |card: &mut GpuZ4c, count: usize| {
                let start = std::time::Instant::now();
                (0..count).for_each(|_| card.step_rk4(dt, &p, eps).unwrap());
                card.gpu.stream.synchronize().unwrap();
                start.elapsed().as_secs_f64() / count as f64
            };
            let first = [0, 1].map(|k| steps(&mut cards[k], 1));
            let states = cards.each_ref().map(|card| {
                let mut s = vec![0.0; (Z4C_FIELDS + pair[0].field_names().len()) * n * n * n];
                card.download_state(&mut s).unwrap();
                s
            });
            let (differ, all) = different(&states[0], &states[1]);
            let mut times = [vec![], vec![]];
            for turn in 0..20 {
                let one = steps(&mut cards[turn % 2], 2);
                times[turn % 2].push(steps(&mut cards[turn % 2], ((0.3 / one) as usize).clamp(1, 2000)));
            }
            let [built_in, copy] = times.map(|mut t| {
                t.sort_by(f64::total_cmp);
                t[t.len() / 2] / (n * n * n) as f64 * 1e9
            });
            println!(
                "{} {n}³: built in, {form}, {built_in:.3} ns, copy {copy:.3} ns a point and step: the copy is {:.3} times as fast; first step {:.2} s, {:.2} s; {differ} of {all} values differ",
                pair[1].name(),
                built_in / copy,
                first[0],
                first[1]
            );
            assert_eq!(differ, 0);
        }
    }
}
