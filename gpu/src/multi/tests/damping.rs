//! The constraint damping κ₁/α (`Damping::divide_by_lapse`) and CCZ4's κ₃ (`Damping::kappa3`) in blocks on several cards: identical, in every bit, to one card
//! and to the processor. (The refined star is in `star::tests`, the periodic box in `periodic::tests`.)

use super::*;
use roemer_core::spacetime::z4c::Formulation;

/// GM3's tree, vacuum and Maxwell, Z4c and CCZ4.
#[test]
fn a_tree_with_damping_divided_by_the_lapse_matches_one_card() {
    let cases = [("vacuum", None, Formulation::Z4c), ("vacuum", None, Formulation::Ccz4), ("Maxwell", Some(Arc::new(Maxwell) as Arc<dyn Matter>), Formulation::Z4c)];
    an_option_matches_one_card("damping divided by the lapse", cases, |p| p.with_damping_divided_by_lapse(true));
}

/// The same with κ₃ = 0.5 (CCZ4 only).
#[test]
fn a_tree_with_kappa3_matches_one_card() {
    let cases = [("vacuum", None, Formulation::Ccz4), ("Maxwell", Some(Arc::new(Maxwell) as Arc<dyn Matter>), Formulation::Ccz4)];
    an_option_matches_one_card("κ₃ = 0.5", cases, |p| p.with_kappa3(0.5));
}

fn an_option_matches_one_card<const N: usize>(option: &str, cases: [(&str, Option<Arc<dyn Matter>>, Formulation); N], with: impl Fn(Z4cParams) -> Z4cParams) {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let steps = 2;
    for (name, matter, formulation) in cases {
        let off = Z4cParams::default().with_formulation(formulation).with_damping(0.5, 0.0);
        let on = with(off);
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
            println!("{option}, {name}, {formulation:?}: {k} cards, {how}: {d} of {total} values differ (the option changed {changed})");
            assert_eq!(d, 0);
        }
    }
}
