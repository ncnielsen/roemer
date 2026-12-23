//! The dissipation times √χ (`Z4cParams::dissipation_weight`) in blocks on several cards: identical, in every bit, to one card
//! and to the processor. (Stars, moving boxes and the periodic box: `tests/dissipation_weight_on_the_card.rs`.)

use super::*;
use numerical_relativity::spacetime::z4c::{DissipationWeight, Formulation};

/// GM3's tree: vacuum, with the shift weight, with κ₁/α (whose bit of the kernels' flag word is the next one), and Maxwell.
#[test]
fn a_tree_with_the_dissipation_weighted_matches_one_card() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let steps = 2;
    let (z4c, ccz4) = (Z4cParams::default(), Z4cParams::default().with_formulation(Formulation::Ccz4).with_damping(0.5, 0.0).with_damping_divided_by_lapse(true));
    for (name, matter, off) in [("vacuum", None, z4c), ("the shift weight", None, z4c.with_ko_shift_weight(8.0 / 3.0)), ("CCZ4, damping divided by the lapse", None, ccz4), ("Maxwell", Some(Arc::new(Maxwell) as Arc<dyn Matter>), z4c)] {
        let on = off.with_dissipation_weight(DissipationWeight::SqrtChi);
        let start = || two_chains(matter.clone());
        let (mut cpu, mut plain, mut mirror) = (start(), start(), start());
        let mut one = GpuRefinedTree::new(&mirror).unwrap();
        for _ in 0..steps {
            cpu.step(0.2, &on, 0.1);
            plain.step(0.2, &off, 0.1);
            one.step(0.2, &on, 0.1).unwrap();
        }
        one.download_into(&mut mirror).unwrap();
        assert_eq!(trees_differ(&cpu, &mirror).0, 0, "{name}: one card and the processor");
        let (changed, total) = trees_differ(&cpu, &plain);
        assert!(changed > total / 4, "{name}: the option changed only {changed} of {total} values");
        for (k, options, how) in [(2, about(8, 0), "blocks of about 8, in order"), (3, about(8, 2), "blocks of about 8, scattered"), (2, Options::default(), "the chosen cuts")] {
            let mut out = start();
            let Some(mut b) = blocked_tree(&out, k, options) else { continue };
            for _ in 0..steps {
                b.step(0.2, &on, 0.1).unwrap();
            }
            b.download_into(&mut out).unwrap();
            let d = trees_differ(&cpu, &out).0;
            println!("dissipation weighted, {name}: {k} cards, {how}: {d} of {total} values differ (the option changed {changed})");
            assert_eq!(d, 0);
        }
    }
}
