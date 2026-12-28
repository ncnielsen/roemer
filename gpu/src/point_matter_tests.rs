//! Matter written as point functions, as an extension writes it, on a card: the bits of the processor, on every way through the kernels.

#[path = "../../solver/tests/point_matter/models.rs"]
pub(crate) mod models;

use super::*;
use crate::multi::{tests::open, BlockedTree, Options};
use crate::printed_equations_tests::{different, fields, Random};
use models::{Proca, Scalar, Solitonic};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::matter::{Near, PointMatter, Real, StressEnergy};
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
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

/// One box of random numbers (among them χ ≤ 0, no shift, 10^−310 and 10^290): two steps on the processor, on one card with both texts, in slabs, and
/// in blocks on 1, 2 and 4 cards.
#[test]
fn point_functions_give_the_bits_of_the_processor_everywhere() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let (n, h, dt, eps, p) = (21, 0.37, 1e-3, 0.1, Z4cParams::default());
    let models: [Arc<dyn Matter>; 5] =
        [Arc::new(Scalar { m: 0.7 }), Arc::new(Solitonic { sigma0: 0.2 }), Arc::new(Proca { mu: 0.4, kappa: 1.0 }), Arc::new(Decaying::<3>), Arc::new(Decaying::<0>)];
    for m in models {
        let nf = Z4C_FIELDS + m.field_names().len();
        for far in [false, true] {
            let mut start = Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, m.clone());
            start.raw_mut().copy_from_slice(&fields(&mut Random(0x2545_f491_4f6c_dd1d), n, nf, far));
            start.set_radpower(Some(1.0));
            let same = |what: &str, a: &[f64], b: &[f64]| {
                let (differ, all) = different(a, b);
                let finite = a.iter().filter(|v| v.is_finite()).count();
                println!("{} with {nf} fields, far {far}, {what}: {differ} of {all} differ, {finite} finite", m.name());
                assert!(differ == 0 && finite > all / 20, "{} {what}", m.name());
            };
            let mut out = vec![0.0; start.raw().len()];
            let mut cpu = start.clone();
            (0..2).for_each(|_| cpu.step_rk4(dt, &p, eps));
            let mut card = GpuZ4c::for_grid(&start, Storage::Rk4).unwrap();
            let mut pieces = card.sibling(n, h, start.raw(), Storage::Rk4).unwrap();
            pieces.stages = card.stages.in_pieces();
            for (what, card) in [("one card", &mut card), ("one card, in pieces", &mut pieces)] {
                card.set_radpower(start.radpower()).unwrap();
                (0..2).for_each(|_| card.step_rk4(dt, &p, eps).unwrap());
                card.download_state(&mut out).unwrap();
                same(what, cpu.raw(), &out);
            }
            let mut whole = GpuZ4c::for_grid(&start, Storage::LowStorage).unwrap();
            whole.set_radpower(start.radpower()).unwrap();
            let mut slabs = RamExpansionZ4c::with_source(n, h, nf, start.raw(), 6, Some(grid_source(&start).unwrap())).unwrap();
            slabs.set_radpower(start.radpower()).unwrap();
            let mut other = out.clone();
            (0..2).for_each(|_| whole.step_lsrk(dt, &p, eps).unwrap());
            (0..2).for_each(|_| slabs.step_lsrk(dt, &p, eps).unwrap());
            whole.download_state(&mut out).unwrap();
            slabs.download_state(&mut other).unwrap();
            same("slabs", &out, &other);
            for cards in [1, 2, 4] {
                let Some(cards) = open(cards) else { continue };
                let count = cards.len();
                let mut tree = RefinedTree::new(vec![vec![(start.clone(), [0.0; 3])]]).unwrap();
                let mut blocks = BlockedTree::new(&tree, cards, Options { block_points: Some(8), ..Options::default() }).unwrap();
                (0..2).for_each(|_| blocks.step(dt, &p, eps).unwrap());
                blocks.download_into(&mut tree).unwrap();
                same(&format!("in blocks on {count} cards"), cpu.raw(), tree.levels[0][0].grid.raw());
            }
        }
    }
}
