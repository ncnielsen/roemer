//! The step from the list gives what the order written by hand gives, bit by bit, and moves no more bytes (goes with that order).

use super::*;
use crate::emulate::{device_bytes, reset_device_peak};
use crate::fluid_tree::tests::{blob, differing_mhd, frontier_tree, hot_leaking_star, hot_m1_star, star_field, tree, ye_blob, FLAT};
use crate::gpu_available;
use numerical_relativity::hydro::eos::GammaLaw;
use numerical_relativity::hydro::fluid3d::Tov;
use numerical_relativity::hydro::fluid_options::{FluidOptions, Prolongation};
use numerical_relativity::hydro::mhd::MhdParams;

const O: [f64; 3] = [0.0; 3];

/// `steps` steps of `make`'s star both ways, without RAM expansion and, if `expand`, with three budgets.
fn both_ways(what: &str, make: &dyn Fn() -> FluidTree, dt: f64, steps: usize, expand: bool) {
    let mut budgets = vec![None];
    if expand {
        let ft = make();
        let (bytes, shared) = residency::fluid_bytes(&GpuFluidTree::layout(&ft), &GpuFluidTree::physics(&ft));
        let (least, mixed) = tiers::test_budgets(&bytes, shared);
        budgets.extend([Some(u64::MAX / 2), Some(mixed), Some(least)]);
    }
    for budget in budgets {
        let run = |by_hand: bool| {
            let mut state = make();
            let base = device_bytes().0;
            reset_device_peak();
            let mem = budget.map_or(GpuMemory::default(), |b| GpuMemory { ram_expansion: true, budget: Some(b) });
            let mut gpu = GpuFluidTree::with_memory(&state, mem).unwrap();
            for _ in 0..steps {
                if by_hand { gpu.step_by_hand(dt) } else { gpu.step(dt) }.unwrap();
            }
            let (now, peak) = device_bytes();
            gpu.download_into(&mut state).unwrap();
            let moved = gpu.tier_stats().map(|t| (t.to_device, t.to_host));
            let told = (format!("{:?}", gpu.budget()), gpu.covered_resets(), gpu.excised());
            (state, now - base, peak - base, moved, told)
        };
        let (hand, list) = (run(true), run(false));
        let (diff, total, _) = differing_mhd(&hand.0, &list.0);
        println!("{what}, budget {budget:?}: {diff} of {total} values differ; bytes held by hand {}, from the list {}, at most {} and {}; moved {:?} and {:?}", hand.1, list.1, hand.2, list.2, hand.3, list.3);
        assert_eq!((diff, &hand.4), (0, &list.4), "{what}, budget {budget:?}");
        assert!(list.1 <= hand.1 && list.2 <= hand.2, "{what}: more bytes on the card");
        assert_eq!(hand.3, list.3, "{what}: other traffic");
    }
}

#[test]
fn list_and_hand_agree_for_the_frontier_star_with_ram_expansion() {
    if gpu_available() {
        both_ways("table, transport, field, spacetime, two boxes in one", &frontier_tree, 0.175, 3, true);
    }
}

#[test]
fn list_and_hand_agree_for_neutrinos() {
    if !gpu_available() {
        return;
    }
    let boxes = vec![vec![(25, 0.7, O)], vec![(33, 0.35, O)], vec![(13, 0.175, [-2.1, 0.0, 0.0]), (13, 0.175, [2.1, 0.0, 0.0])]];
    for cowling in [false, true] {
        both_ways(&format!("leakage, fixed spacetime {cowling}"), &|| hot_leaking_star(&boxes, cowling, Default::default()), 0.175, 2, true);
        both_ways(&format!("transport, fixed spacetime {cowling}"), &|| hot_m1_star(&boxes, cowling, Default::default()), 0.175, 2, true);
    }
}

#[test]
fn list_and_hand_agree_for_gases_with_and_without_a_field() {
    if !gpu_available() {
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let pc = tov.at(O).1[4];
    let boxes = vec![vec![(25, 1.0, O)], vec![(33, 0.5, O)], vec![(13, 0.25, [-3.0, 0.0, 0.0]), (13, 0.25, [3.0, 0.0, 0.0])]];
    for (cowling, how) in [(false, Prolongation::Minmod), (false, Prolongation::Mc), (true, Prolongation::Mc)] {
        for (field, corrected) in [(false, true), (true, true), (true, false)] {
            let make = || {
                let opts = FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_prolongation(how);
                let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), opts, |x| tov.at(x).1, Z4cParams::default(), 0.1, cowling).unwrap();
                if field {
                    f.enable_mhd(MhdParams::new(1.5 / 0.25), star_field(pc, 4.0)).unwrap();
                }
                f.reflux = corrected;
                f
            };
            both_ways(&format!("gas, fixed spacetime {cowling}, {how:?}, field {field}, corrected {corrected}"), &make, 0.25, 2, field && corrected);
        }
    }
    both_ways("a table's gas", &|| ye_blob(Default::default(), Prolongation::Mc), 0.025, 4, false);
    let small = [vec![(33, 0.1, O)], vec![(17, 0.05, [0.2, 0.0, 0.0])]];
    let flat = || FluidTree::new(tree(&small, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob([-0.4, 0.0, 0.0], [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
    both_ways("a blob", &flat, 0.025, 4, false);
}

/// A lapse that is no number in one of two finest boxes: the same recovery fails, and it is told in the same words.
#[test]
fn list_and_hand_tell_a_failure_in_the_same_words() {
    if !gpu_available() {
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let boxes = vec![vec![(25, 0.7, O)], vec![(33, 0.35, O)], vec![(13, 0.175, [-2.1, 0.0, 0.0]), (17, 0.175, [2.1, 0.0, 0.0])]];
    for how in [Prolongation::Minmod, Prolongation::Mc] {
        let told = |by_hand: bool| {
            let opts = FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_prolongation(how);
            let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), opts, |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
            let middle = (17 * 17 * 17) / 2;
            let grid = &mut f.tree.levels[2][1].grid;
            let fields = grid.raw().len() / 17usize.pow(3);
            grid.raw_mut()[middle * fields + numerical_relativity::spacetime::z4c::Z_ALPHA] = f64::NAN;
            let mut gpu = GpuFluidTree::new(&f).unwrap();
            if by_hand { gpu.step_by_hand(0.175) } else { gpu.step(0.175) }.err().map(|e| format!("{e}, box {:?}", e.offending_box()))
        };
        let (hand, list) = (told(true), told(false));
        println!("{hand:?}");
        assert!(hand.is_some() && hand == list, "by hand {hand:?}, from the list {list:?}");
    }
}

#[test]
fn list_and_hand_agree_on_one_grid() {
    use crate::fluid::{GpuFluid, GpuFluidZ4c};
    use numerical_relativity::hydro::fluid3d::{Fluid3d, FluidZ4c};
    use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    if !gpu_available() {
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let mut grid = Z4cGrid::new(33, 0.5, Z4cBoundary::Sommerfeld);
    grid.fill_from_adm(|x| tov.at(x).0);
    let fluid = Fluid3d::new(&grid, FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1);
    let (mut a, mut b) = (GpuFluid::new(&fluid, &grid).unwrap(), GpuFluid::new(&fluid, &grid).unwrap());
    let star = FluidZ4c { grid, fluid, params: Z4cParams::default(), eps_ko: 0.1 };
    let (mut c, mut d) = (GpuFluidZ4c::new(&star).unwrap(), GpuFluidZ4c::new(&star).unwrap());
    for _ in 0..4 {
        a.step_by_hand(0.125).unwrap();
        b.step(0.125).unwrap();
        c.step_by_hand(0.125).unwrap();
        d.step(0.125).unwrap();
    }
    let bits = |v: Vec<[f64; 5]>| v.iter().flatten().map(|x| x.to_bits()).collect::<Vec<_>>();
    let ((au, aq), (bu, bq)) = (a.download().unwrap(), b.download().unwrap());
    assert!(bits(au) == bits(bu) && bits(aq) == bits(bq), "fixed spacetime");
    let ((cu, cq), (du, dq)) = (c.download_fluid().unwrap(), d.download_fluid().unwrap());
    assert!(bits(cu) == bits(du) && bits(cq) == bits(dq), "with its spacetime");
    let z = |v: Vec<f64>| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    assert_eq!(z(c.download_z4c().unwrap()), z(d.download_z4c().unwrap()));
}
