//! The long comparisons of stars in blocks with one card. They run before every merge that touches `gpu/src/multi` or a star's kernels,
//! and before every release: `cargo test --release -p roemer-gpu --features emulate --lib star::tests::before_a_merge -- --ignored`.

use super::*;

/// F1-b, the whole matrix.
#[test]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn a_star_in_blocks_matches_one_card_whole_matrix() {
    let best = scheme(Reconstruction::WenoZ, Riemann::Hllc, true);
    for case in [still(4), boosted(best, true, 4), boosted(best, false, 4), boosted(scheme(Reconstruction::Mc, Riemann::Hlle, false), true, 4), interventions()] {
        for block_points in [Some(8), Some(12), Some(N), None] {
            for k in 1..=3 {
                for (a, (order, _)) in assignments(k).iter().enumerate() {
                    case.matches(k, about(block_points, a), &format!("blocks of about {block_points:?}, {order}"));
                }
            }
        }
    }
}

/// F2-b, the whole matrix.
#[test]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn a_refined_star_in_blocks_matches_one_card_whole_matrix() {
    for case in [two_boxes(2), refined(Prolongation::Mc, false, 2), refined(Prolongation::Mc, true, 2), falling_back(), every_path(false)] {
        for block_points in [Some(8), Some(12), Some(65), None] {
            for k in 1..=3 {
                for (a, (order, _)) in assignments(k).iter().enumerate() {
                    case.matches(k, about(block_points, a), &format!("blocks of about {block_points:?}, {order}"));
                }
            }
        }
    }
}

/// F4-b, the whole matrix.
#[test]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn a_magnetised_star_in_blocks_matches_one_card_whole_matrix() {
    for case in [magnetised_star(2), magnetised_falling_back(), magnetised_electrons()] {
        for block_points in [Some(8), Some(12), Some(65), None] {
            for k in 1..=3 {
                for (a, (order, _)) in assignments(k).iter().enumerate() {
                    case.matches(k, about(block_points, a), &format!("blocks of about {block_points:?}, {order}"));
                }
            }
        }
    }
}

/// F5-a to F5-d, all cases.
#[test]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn a_star_with_neutrinos_in_blocks_matches_one_card_every_case() {
    let (one, two) = (|| vec![vec![(N, 0.7, CENTRE)]], two_hot_boxes);
    let warm = M1 { initial: Initial::Equilibrium, ..Default::default() };
    let eddington = M1 { closure: ClosureKind::Eddington, ..Default::default() };
    let cases: [&dyn Fn() -> Case; 8] = [
        &|| leaking(one(), false, 2, 2),
        &|| leaking(two(), false, 1, 2),
        &|| leaking(two(), true, 2, 2),
        &|| radiating(one(), false, warm, 2),
        &|| radiating(one(), true, eddington, 2),
        &|| radiating(two(), false, M1::default(), 2),
        &|| radiating(two(), true, warm, 2),
        &|| radiating_boxes_that_merge(),
    ];
    for case in cases {
        let c = case();
        c.matches(2, about(None, 0), "the chosen cuts");
        c.matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    }
    for (name, m1) in [("magnetised hot star with M1", true), ("magnetised hot star with leakage", false)] {
        let c = Case::new(name, 0.175, 2, move || hot_magnetised(m1));
        c.matches(2, about(None, 0), "the chosen cuts");
        for seed in 1..=3 {
            in_order(Some(seed));
            c.matches(3, about(Some(8), 2), &format!("blocks of about 8, scattered, random order {seed}"));
        }
        in_order(None);
    }
}

/// Two cards with the chosen cuts, and three with small blocks.
fn on_two_and_three(cases: impl IntoIterator<Item = Case>) {
    for c in cases {
        c.matches(2, about(None, 0), "the chosen cuts");
        c.matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    }
}

/// F1-b, F2-b and F4-b: the random orders that the short tests leave out.
#[test]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn stars_in_more_random_orders() {
    for case in [boosted(scheme(Reconstruction::WenoZ, Riemann::Hllc, true), true, 4), two_boxes(2), magnetised_star(2)] {
        (2..=5).for_each(|seed| in_a_random_order(&case, seed));
    }
}

/// F2-a: the prolongations and the fixed spacetime.
#[test]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn a_refined_star_with_each_prolongation() {
    on_two_and_three([refined(Prolongation::Minmod, false, 3), refined(Prolongation::Mc, false, 3), refined(Prolongation::Minmod, true, 3)]);
}

/// F3-d and F4-d: every star and blob with a table.
#[test]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn every_star_with_a_table() {
    on_two_and_three([with_table(Prolongation::Minmod), with_table(Prolongation::Mc), electrons_crossing(), magnetised_table_star(), magnetised_electrons()]);
}

/// F4-a to F4-c: both blobs, both strong fields, and boxes that merge.
#[test]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn every_magnetised_star() {
    let blobs = [false, true].map(|plain| magnetised_blob(plain, 6));
    blobs.iter().for_each(stays_free_of_divergence);
    on_two_and_three(blobs);
    on_two_and_three([strongly_magnetised(true), strongly_magnetised(false), magnetised_boxes_that_merge()]);
}

/// F3-g: the memory on 1 to 3 cards, with the chosen cuts and with small blocks.
#[test]
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn a_stars_memory_with_every_cut() {
    memory_is_as_estimated(&[None, Some(8)], 1..=3);
}

/// F5-f: M1 with a magnetic field from a run file.
#[test]
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn a_magnetised_run_file_with_m1() {
    run_file_with_neutrinos("m1", "", "[fluid.magnetic]\na_b = 4.0\n", 1.25, &["fluid", "neutrinos", "magnetic"], true);
}

/// F6-b and F6-c with M1.
#[test]
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn the_uneven_work_of_stars_with_neutrinos() {
    work::count_with_neutrinos();
}

/// U-a of `plan_uneven_work_0.18.md`, whole.
#[test]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn every_star_with_shares_that_follow_the_matter() {
    if crate::gpu_available() {
        uneven::every_star();
    }
}

/// U-d of `plan_uneven_work_0.18.md`.
#[test]
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[ignore = "long in emulation; before every merge that touches gpu/src/multi or a star's kernels, and before every release"]
fn the_busiest_card_goes_fewer_rounds_with_m1() {
    work::the_busiest_card_goes_fewer_rounds();
}

/// One card, as a run on several takes it, then two, three and four: the chosen cuts, and small blocks.
fn on_one_to_four(cases: impl IntoIterator<Item = Case>) {
    for c in cases {
        for k in crate::multi::tests::one_to_four() {
            c.matches(k, about(None, 0), "the chosen cuts");
            c.matches(k, about(Some(8), 2), "blocks of about 8, scattered");
        }
    }
}

/// W2 of `benchmarks/runs/several_cards/PLAN.md`.
#[test]
#[ignore = "for a computer with four cards; in emulation some minutes"]
fn stars_on_a_tree_on_one_to_four_cards() {
    on_one_to_four([refined(Prolongation::Mc, false, 2), two_boxes(2), boxes_that_merge(), with_table(Prolongation::Mc)]);
}

/// W3.
#[test]
#[ignore = "for a computer with four cards; in emulation some minutes"]
fn magnetised_stars_on_one_to_four_cards() {
    on_one_to_four([magnetised_star(2), magnetised_boxes_that_merge(), magnetised_table_star()]);
}

/// W4.
#[test]
#[ignore = "for a computer with four cards; in emulation some minutes"]
fn stars_with_neutrinos_on_one_to_four_cards() {
    let warm = M1 { initial: Initial::Equilibrium, ..Default::default() };
    on_one_to_four([leaking(two_hot_boxes(), false, 2, 2), radiating(two_hot_boxes(), false, warm, 2), radiating_boxes_that_merge()]);
    on_one_to_four([Case::new("magnetised hot star with M1", 0.175, 2, || hot_magnetised(true))]);
}

/// T2-a, whole: every comparison above of values with one card, on the cards that a test on two computers has.
pub fn everything() {
    a_star_in_blocks_matches_one_card_whole_matrix();
    a_refined_star_in_blocks_matches_one_card_whole_matrix();
    a_magnetised_star_in_blocks_matches_one_card_whole_matrix();
    a_star_with_neutrinos_in_blocks_matches_one_card_every_case();
    stars_in_more_random_orders();
    a_refined_star_with_each_prolongation();
    every_star_with_a_table();
    every_magnetised_star();
}
