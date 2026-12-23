//! The constraint damping κ₁/α (`Damping::divide_by_lapse`) in blocks on several cards: identical, in every bit, to one card
//! and to the processor. (The refined star is in `star::tests`, the periodic box in `periodic::tests`.)

use super::*;
use numerical_relativity::spacetime::z4c::Formulation;

/// GM3's tree, vacuum and Maxwell, Z4c and CCZ4.
#[test]
fn a_tree_with_damping_divided_by_the_lapse_matches_one_card() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let steps = 2;
    for (name, matter, formulation) in [("vacuum", None, Formulation::Z4c), ("vacuum", None, Formulation::Ccz4), ("Maxwell", Some(Arc::new(Maxwell) as Arc<dyn Matter>), Formulation::Z4c)] {
        let off = Z4cParams::default().with_formulation(formulation).with_damping(0.5, 0.0);
        let on = off.with_damping_divided_by_lapse(true);
        let start = || two_chains(matter.clone());
        let (mut cpu, mut plain, mut mirror) = (start(), start(), start());
        let mut one = GpuRefinedTree::new(&mirror).unwrap();
        for _ in 0..steps {
            cpu.step(0.2, &on, 0.1);
            plain.step(0.2, &off, 0.1);
            one.step(0.2, &on, 0.1).unwrap();
        }
        one.download_into(&mut mirror).unwrap();
        assert_eq!(trees_differ(&cpu, &mirror).0, 0, "{name}, {formulation:?}: one card and the processor");
        let (changed, total) = trees_differ(&cpu, &plain);
        assert!(changed > total / 4, "{name}, {formulation:?}: the option changed only {changed} of {total} values");
        for (k, options, how) in [(2, about(8, 0), "blocks of about 8, in order"), (3, about(8, 2), "blocks of about 8, scattered"), (2, Options::default(), "the chosen cuts")] {
            let mut out = start();
            let Some(mut b) = blocked_tree(&out, k, options) else { continue };
            for _ in 0..steps {
                b.step(0.2, &on, 0.1).unwrap();
            }
            b.download_into(&mut out).unwrap();
            let d = trees_differ(&cpu, &out).0;
            println!("damping divided by the lapse, {name}, {formulation:?}: {k} cards, {how}: {d} of {total} values differ (the option changed {changed})");
            assert_eq!(d, 0);
        }
    }
}
