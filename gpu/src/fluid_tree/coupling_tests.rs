//! The coupling of points and cells to fourth order (`[fluid] coupling = "fourth_order"`) on one card: every value of every box is the
//! processor's, bit for bit (criteria C3 and C5 of `verification/star-balance/fourth-order-metric/PLAN_0.18.md`).

use super::tests::*;
use super::*;
use crate::gpu_available;
use roemer_core::hydro::eos::GammaLaw;
use roemer_core::hydro::fluid3d::Tov;
use roemer_core::hydro::fluid_cells::Coupling;
use roemer_core::hydro::fluid_options::{FluidOptions, Prolongation};
use roemer_core::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
use roemer_core::hydro::fluid_tree::stars::MovingStar;
use roemer_core::hydro::mhd::MhdParams;
use roemer_core::mesh::refinement_tree::FollowTarget;

/// `ft` with this coupling.
pub(crate) fn coupled(mut ft: FluidTree, coupling: Coupling) -> FluidTree {
    for (f, b) in ft.fluids.iter_mut().flatten().zip(ft.tree.levels.iter().flatten()) {
        f.coupling = coupling;
        f.refresh_metric(&b.grid);
    }
    ft
}

pub(crate) fn to_fourth(ft: FluidTree) -> FluidTree {
    coupled(ft, Coupling::FourthOrder)
}

fn star(scheme: FluidScheme, cowling: bool, field: bool) -> FluidTree {
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let boxes = [vec![(25, 1.0, [0.0; 3])], vec![(25, 0.5, [0.0; 3])]];
    let options = FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_scheme(scheme).with_coupling(Coupling::FourthOrder);
    let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), options, |x| tov.at(x).1, Z4cParams::default(), 0.1, cowling).unwrap();
    if field {
        f.enable_mhd(MhdParams::new(1.5 / 0.25), star_field(tov.at([0.0; 3]).1[4], 4.0)).unwrap();
    }
    f
}

/// Both devices from `make`, some steps: 0 values differ after each. The option acts: the run by means is another.
fn same_on_both(name: &str, dt: f64, steps: usize, make: impl Fn() -> FluidTree) {
    let (mut cpu, mut mirror) = (make(), make());
    assert!(cpu.fluids.iter().flatten().all(|f| f.coupling == Coupling::FourthOrder));
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let mut means = coupled(make(), Coupling::Mean);
    let mut total = 0;
    for step in 0..steps {
        cpu.step(dt).unwrap();
        gpu.step(dt).unwrap();
        means.step(dt).unwrap();
        total = assert_equal_mhd(&format!("{name}, step {step}"), &cpu, &gpu, &mut mirror);
    }
    let other = differing(&cpu, &means).0;
    println!("coupling to fourth order, {name}: 0 of {total} values differ over {steps} steps; {other} from the run by means");
    assert!(other > total / 100, "{name}: the option does nothing");
}

#[test]
fn a_star_with_every_reconstruction_is_the_processors() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    for (reconstruction, riemann, positivity) in [
        (Reconstruction::Mc, Riemann::Hlle, false),
        (Reconstruction::Ppm, Riemann::Hlle, false),
        (Reconstruction::Mp5, Riemann::Hllc, false),
        (Reconstruction::WenoZ, Riemann::Hllc, true),
    ] {
        for cowling in [false, true] {
            let how = FluidScheme { reconstruction, riemann, positivity };
            same_on_both(&format!("{reconstruction:?}, fixed spacetime {cowling}"), 0.25, 2, || star(how, cowling, false));
        }
    }
}

#[test]
fn a_magnetised_star_is_the_processors() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let how = FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hlle, positivity: true };
    for cowling in [false, true] {
        same_on_both(&format!("magnetised, fixed spacetime {cowling}"), 0.25, 3, || star(how, cowling, true));
    }
}

#[test]
fn a_star_with_a_table_and_leakage_is_the_processors() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let boxes = [vec![(25, 0.7, [0.0; 3])], vec![(25, 0.35, [0.0; 3])]];
    let few = roemer_core::hydro::neutrinos::Leakage { initial_sweeps: 30, ..Default::default() };
    same_on_both("table, leakage", 0.175, 2, || to_fourth(hot_leaking_star(&boxes, false, few)));
}

/// A star followed by its finest box.
#[test]
fn boxes_that_follow_a_star_are_the_processors() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.3, 0.0, 0.0], velocity: [0.2, 0.0, 0.0] };
    let boxes = [vec![(25, 1.0, [0.0; 3])], vec![(25, 0.5, [0.0; 3])], vec![(17, 0.25, [0.0; 3])]];
    let options = FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_prolongation(Prolongation::Mc).with_coupling(Coupling::FourthOrder);
    let make = || FluidTree::new(tree(&boxes, |x| star.at(x).0), options, |x| star.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
    let (mut cpu, mut mirror) = (make(), make());
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let mut moves = 0;
    for step in 0..4 {
        cpu.step(0.25).unwrap();
        gpu.step(0.25).unwrap();
        let before = cpu.tree.levels[2][0].origin;
        let to = FollowTarget::Point([0.5 * (step + 1) as f64, 0.0, 0.0]);
        cpu.follow_to(1, to).unwrap();
        RefinedFluidStepper::follow(&mut gpu, &mut mirror, 1, to).unwrap();
        moves += (cpu.tree.levels[2][0].origin != before) as usize;
        assert!(cpu.fluids.iter().flatten().all(|f| f.coupling == Coupling::FourthOrder), "a moved box lost its coupling");
        assert_equal(&format!("followed, step {step}"), &cpu, &gpu, &mut mirror);
    }
    println!("coupling to fourth order, a followed star: {moves} moves of the finest box");
    assert!(moves > 0);
}

/// Table, M1 and a field on three levels, whose finest boxes move and merge: on the card, and with every box in the host's memory.
#[test]
fn every_physics_with_ram_expansion_is_the_processors() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let make = || to_fourth(frontier_tree());
    let ft = make();
    let (bytes, shared) = residency::fluid_bytes(&GpuFluidTree::layout(&ft), &GpuFluidTree::physics(&ft));
    let (least, _) = tiers::test_budgets(&bytes, shared);
    let mut cpu = make();
    let memory = [GpuMemory::default(), GpuMemory { ram_expansion: true, budget: Some(least) }];
    let mut runs: Vec<_> = memory.into_iter().map(|m| (GpuFluidTree::with_memory(&ft, m).unwrap(), make())).collect();
    let mut merged = false;
    for step in 0..4 {
        cpu.step(0.175).unwrap();
        let x = (2.1 - 0.5 * (step + 1) as f64).max(0.35);
        let target = [[-x, 0.0, 0.0], [x, 0.0, 0.0]];
        cpu.follow_to(2, FollowTarget::Punctures(&target)).unwrap();
        for (k, (gpu, mirror)) in runs.iter_mut().enumerate() {
            gpu.step(0.175).unwrap();
            RefinedFluidStepper::follow(gpu, mirror, 2, FollowTarget::Punctures(&target)).unwrap();
            assert_equal_mhd(&format!("step {step}, run {k}"), &cpu, gpu, mirror);
        }
        merged |= cpu.tree.levels[2].len() == 1;
    }
    assert!(merged, "the boxes did not merge");
}

/// Every byte of a run without the option and with it is in the estimate, the table or the small buffers ([`small_buffers`]), so the bytes that
/// the option adds are foreseen exactly; and how much that is for a star on two levels.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn the_added_memory_is_foreseen() {
    use crate::emulate::device_bytes;
    let how = FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: true };
    let cases: [(&str, Box<dyn Fn() -> FluidTree>, f64); 4] = [
        ("star", Box::new(move || star(how, false, false)), 0.25),
        ("star, fixed spacetime", Box::new(move || star(how, true, false)), 0.25),
        ("magnetised star", Box::new(move || star(how, false, true)), 0.25),
        ("every physics", Box::new(|| to_fourth(frontier_tree())), 0.175),
    ];
    for (name, make, dt) in cases {
        let [means, fourth] = [Coupling::Mean, Coupling::FourthOrder].map(|c| {
            let ft = coupled(make(), c);
            let base = device_bytes().0;
            let mut gpu = GpuFluidTree::new(&ft).unwrap();
            gpu.step(dt).unwrap();
            let (bytes, shared) = residency::fluid_bytes(&GpuFluidTree::layout(&ft), &GpuFluidTree::physics(&ft));
            let table = if let roemer_core::hydro::eos::Eos::Tabulated(t) = &ft.fluids[0][0].eos { 8 * t.table.data.len() as u64 } else { 0 };
            let (held, estimate) = (device_bytes().0 - base, residency::bytes_without_expansion(&bytes, shared));
            assert_eq!(held, estimate + table + small_buffers(&mut gpu), "{name}, {c:?}");
            (held as i64, estimate as i64)
        });
        println!("{name}: {} bytes by means (estimate {:+}), {} to fourth order (estimate {:+}): {:.4} times", means.0, means.1 - means.0, fourth.0, fourth.1 - fourth.0, fourth.0 as f64 / means.0 as f64);
        assert_eq!(fourth.0 - means.0, fourth.1 - means.1, "{name}");
    }
}
