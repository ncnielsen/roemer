//! Boxes joined with 6 points per axis (`[evolution] join_order = 6`) in blocks on several cards: identical, in every bit, to one card and to the
//! processor, and other than with 4. (Run files: `tests/join_order_on_the_card.rs`; two computers: `tests/golden_computers.rs`.)

use super::*;
use numerical_relativity::mesh::join::JoinOrder;

/// GM3's tree, vacuum and Maxwell, steps and a move.
#[test]
fn a_tree_joined_with_six_points_matches_one_card() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let (steps, params) = (2, Z4cParams::default());
    for (name, matter) in [("vacuum", None), ("Maxwell", Some(Arc::new(Maxwell) as Arc<dyn Matter>))] {
        let start = || {
            let mut t = two_chains(matter.clone());
            t.set_join_order(JoinOrder::Six).unwrap();
            t
        };
        let (mut cpu, mut other, mut mirror) = (start(), two_chains(matter.clone()), start());
        let mut one = GpuRefinedTree::new(&mirror).unwrap();
        for _ in 0..steps {
            cpu.step(0.2, &params, 0.1);
            other.step(0.2, &params, 0.1);
            one.step(0.2, &params, 0.1).unwrap();
        }
        one.download_into(&mut mirror).unwrap();
        assert_eq!(trees_differ(&cpu, &mirror).0, 0, "{name}: one card and the processor");
        let (changed, total) = trees_differ(&cpu, &other);
        assert!(changed > 0, "{name}: the order changed nothing");
        assert!(one.upload_from(&other).is_err());
        for (k, options, how) in [(2, about(8, 0), "blocks of about 8, in order"), (3, about(8, 2), "blocks of about 8, scattered"), (2, Options::default(), "the chosen cuts")] {
            let mut out = start();
            let Some(mut b) = blocked_tree(&out, k, options) else { continue };
            for _ in 0..steps {
                b.step(0.2, &params, 0.1).unwrap();
            }
            b.download_into(&mut out).unwrap();
            let d = trees_differ(&cpu, &out).0;
            println!("joined with six points, {name}: {k} cards, {how}: {d} of {total} values differ (the order changed {changed})");
            assert_eq!(d, 0);
        }
    }
}
