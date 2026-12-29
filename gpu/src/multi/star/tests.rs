//! `plan_stars_many_gpus.md`, section 10 (F1): a star on one level in blocks on several cards is identical, in every bit, to one
//! card and to the processor, and each mistake named there is noticed. (In emulation, as `multi::tests`.)

use super::super::tests::{assignments, in_order, open, ASSIGNMENTS};
use super::*;
use crate::fluid_tree::tests::{assert_equal_mhd, blob, differing_mhd as differing, hot_star, hot_leaking_star, hot_m1_star, star_field, totals, tree, twisted, ye_blob, FLAT};
use crate::fluid_tree::GpuFluidTree;
use crate::gpu_available;
use roemer_core::hydro::eos::GammaLaw;
use roemer_core::hydro::failure::BoxState;
use roemer_core::hydro::fluid3d::{Atmosphere, FailedRecovery, Tov};
use roemer_core::hydro::fluid_cells::Prolongation;
use roemer_core::hydro::fluid_budget::{scenario, FluidBudget, Path};
use roemer_core::hydro::fluid_options::FluidOptions;
use roemer_core::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
use roemer_core::hydro::fluid_tree::stars::MovingStar;
use roemer_core::mesh::refinement_tree::FollowTarget;
use roemer_core::run::residency::FluidPhysics;
use roemer_core::run::runner::RefinedFluidStepper;
use roemer_core::hydro::m1::{ClosureKind, Initial, M1};
use roemer_core::hydro::mhd::{MhdParams, OuterPotential};
use roemer_core::hydro::neutrinos::Leakage;
use roemer_core::spacetime::z4c::{Z_ALPHA, Z_KHAT};
use roemer_core::spacetime::z4c::{Shift, Z4cParams};

/// Layers of points round a block, with the means between points and cells.
fn halo(layers: impl Into<Halo>) -> (Halo, Coupling) {
    (layers.into(), Coupling::Mean)
}

const EMULATED: bool = cfg!(all(feature = "emulate", not(feature = "hip")));
const N: usize = 25;
const CENTRE: [f64; 3] = [0.0; 3];

/// A star: how it starts, its step, and the one card's state after every step (equal to the processor's).
struct Case {
    name: String,
    start: Box<dyn Fn() -> FluidTree>,
    dt: f64,
    /// The points that the boxes from a level on follow after each step.
    follow: Option<Follow>,
    after: Vec<FluidTree>,
}

type Follow = (usize, fn(usize) -> [[f64; 3]; 2]);

/// How a run in blocks compares with one card.
#[derive(Debug, Default, PartialEq)]
struct Outcome {
    /// Values that differ, summed over the steps, and those of them that are NaN.
    values: usize,
    nan: usize,
    /// The first step's budgets that differ, or counts, or the excision's flag.
    counts: Option<String>,
    /// The error that stopped it.
    stopped: Option<String>,
}

/// The budget without the ghost cells that fell back in the prolongation: a run on several cards does not count them
/// (`RefinedFluidStepper::counts_fall_back`), and its log says so.
fn without_fall_back(budget: &FluidBudget) -> FluidBudget {
    FluidBudget { fell_back: 0, parents_value: 0, ..budget.clone() }
}

impl Case {
    fn new(name: &str, dt: f64, steps: usize, start: impl Fn() -> FluidTree + 'static) -> Self {
        Self::following(name, dt, steps, None, start)
    }

    fn following(name: &str, dt: f64, steps: usize, follow: Option<Follow>, start: impl Fn() -> FluidTree + 'static) -> Self {
        let mut cpu = start();
        let mut one = GpuFluidTree::new(&cpu).unwrap();
        let mut mirror = start();
        let after = (0..steps).map(|step| {
            cpu.step(dt).unwrap();
            one.step(dt).unwrap();
            let mut state = start();
            if let Some((from, target)) = follow {
                cpu.follow_to(from, FollowTarget::Punctures(&target(step))).unwrap();
                one.follow(&mut mirror, from, FollowTarget::Punctures(&target(step))).unwrap();
                // (the boxes where they are now)
                for s in 0..=step {
                    state.follow_to(from, FollowTarget::Punctures(&target(s))).unwrap();
                }
            }
            assert_equal_mhd(&format!("{name}, step {step}"), &cpu, &one, &mut state);
            assert_eq!(state.budget.to_text(), cpu.budget.to_text(), "{name}, step {step}: one card and the processor");
            assert!(cpu.fluids.iter().flatten().flat_map(|f| f.u.iter().flatten()).all(|v| v.is_finite()), "{name}: the reference blew up");
            state
        });
        Self { name: name.into(), after: after.collect(), start: Box::new(start), dt, follow }
    }

    /// The case in blocks on `k` cards; None without the cards.
    fn compared(&self, k: usize, options: Options, left_out: LeftOut) -> Option<Outcome> {
        self.compared_in(|state, _| Some(BlockedFluidTree::on(state, open(k)?, options, left_out).unwrap()), None)
    }

    /// The case in the blocks that `made` gives for a state (the second time for `again`); before step `again` they are made anew from
    /// the state, as a run that goes on from a checkpoint makes them.
    fn compared_in(&self, made: impl Fn(&FluidTree, bool) -> Option<BlockedFluidTree>, again: Option<usize>) -> Option<Outcome> {
        let mut state = (self.start)();
        let mut b = made(&state, false)?;
        let mut found = Outcome::default();
        for (step, one) in self.after.iter().enumerate() {
            if again == Some(step) {
                drop(b);
                b = made(&state, true)?;
            }
            if let Err(e) = b.step(self.dt) {
                found.stopped = Some(e.to_string());
                break;
            }
            if let Some((from, target)) = self.follow {
                b.follow(&mut state, from, FollowTarget::Punctures(&target(step))).unwrap();
            }
            b.download_into(&mut state).unwrap();
            found.values += differing(one, &state).0;
            // (what the observer of a magnetic field reads)
            let of_cells = |f: &FluidTree| f.fluids.iter().flatten().flat_map(|f| f.bc.iter().flatten().map(|v| v.to_bits()).collect::<Vec<u64>>()).collect::<Vec<u64>>();
            found.values += of_cells(one).iter().zip(&of_cells(&state)).filter(|(a, b)| a != b).count();
            let spacetime = state.tree.levels.iter().flatten().flat_map(|b| b.grid.raw());
            let fluid = state.fluids.iter().flatten().flat_map(|f| f.u.iter().chain(&f.q).flatten().chain(&f.dye).chain(&f.mag));
            found.nan += spacetime.chain(fluid).filter(|v| v.is_nan()).count();
            let reported = |f: &FluidTree| format!("{} {} {} {}", without_fall_back(&f.budget).to_text(), f.covered_resets(), f.strong_field_resets(), f.excised());
            if reported(one) != reported(&state) {
                found.counts.get_or_insert(format!("step {step}: {} / {}", one.budget.summary(), state.budget.summary()));
            }
        }
        Some(found)
    }

    fn matches(&self, k: usize, options: Options, how: &str) {
        if let Some(found) = self.compared(k, options, LeftOut::Nothing) {
            println!("{}: {k} cards, {how}: {} values differ over {} steps, budget and counts {}", self.name, found.values, self.after.len(), if found.counts.is_none() { "identical" } else { "DIFFER" });
            assert_eq!(found, Outcome::default());
        }
    }
}

fn about(points: Option<usize>, assignment: usize) -> Options {
    Options { block_points: points, assign: ASSIGNMENTS[assignment].1, ..Options::default() }
}

fn scheme(reconstruction: Reconstruction, riemann: Riemann, positivity: bool) -> FluidScheme {
    FluidScheme { reconstruction, riemann, positivity }
}

/// GF6's star on one level.
fn still(steps: usize) -> Case {
    Case::new("TOV star, MC", 0.25, steps, still_tree)
}

fn still_tree() -> FluidTree {
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    FluidTree::new(tree(&[vec![(N, 1.0, CENTRE)]], |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap()
}

/// A star that moves, with an atmosphere profile; `fall_off`: NewRad at the outer boundary.
fn boosted(how: FluidScheme, fall_off: bool, steps: usize) -> Case {
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [0.3, -0.2, 0.0], velocity: [0.2, 0.1, 0.0] };
    let atmosphere = Atmosphere { profile: Some((5.0, 1.5)), ..Atmosphere::default() };
    let name = format!("boosted star, {how:?}, {}", if fall_off { "NewRad" } else { "plain boundary" });
    Case::new(&name, 0.25, steps, move || {
        let mut t = tree(&[vec![(N, 1.0, CENTRE)]], |x| star.at(x).0);
        t.levels[0][0].grid.set_radpower(fall_off.then_some(2.0));
        let options = FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_scheme(how).with_atmosphere(atmosphere);
        FluidTree::new(t, options, |x| star.at(x).1, Z4cParams::default().with_shift(Shift::gamma_driver(0.25)), 0.1, false).unwrap()
    })
}

/// `scenario::tree_with` and `scenario::force` on one level: cells that make every path of the budget act but the covered one,
/// which one level does not have.
fn interventions() -> Case {
    let tov = Tov::solve(100.0, 2.0, 7.993e-3);
    Case::new("interventions", 0.125, 2, move || {
        let adm = |x: [f64; 3]| {
            let (mut adm, _) = tov.at(x);
            let r = (0..3).map(|a| (x[a] - scenario::LOW_LAPSE[a]).powi(2)).sum::<f64>().sqrt();
            if r < 2.0 {
                adm.2 *= 1.0 - 0.9 * (std::f64::consts::FRAC_PI_2 * (r - 1.0).max(0.0)).cos().powi(2);
            }
            adm
        };
        let atmosphere = Atmosphere { reset_below: Some(1e-6), cold_below: Some(1e-4), ..Atmosphere::default() };
        let options = FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_atmosphere(atmosphere);
        let mut ft = FluidTree::new(tree(&[vec![(N, 0.5, CENTRE)]], adm), options, |x| tov.at(x).1, Z4cParams::default().with_shift(Shift::gamma_driver(0.25)), 0.5, false).unwrap();
        let (centre, radius) = scenario::EXCISION;
        ft.set_excision(1.0, radius, centre);
        let f = &mut ft.fluids[0][0];
        let bad = |d: f64| [d, 10.0 * d, 0.0, 0.0, d];
        // (the cut is at x = 0: these lie on both sides of it)
        let mut cells = vec![
            ([0.25, -5.25, 0.25], [1e-6, 0.0, 0.0, 0.0, -1e-6]),
            ([-0.25, -5.25, 0.25], [1e-6, 0.0, 0.0, 0.0, -1e-6]),
            ([0.25, 5.25, 0.25], bad(5e-7)),
            ([-0.25, 5.25, -0.75], bad(5e-7)),
            ([-0.75, 0.25, 5.25], bad(5e-5)),
            (scenario::LOW_LAPSE, bad(1e-3)),
            ([centre[0] + 0.5, centre[1] + 0.5, centre[2]], bad(1e-3)),
            ([centre[0] - 0.5, centre[1] - 0.5, centre[2]], bad(1e-3)),
        ];
        let hot = [(1e-6, 1e-5, 1.05), (1e-6, 1e-4, 1.05), (1e-5, 1e-4, 1.05), (1e-5, 1e-3, 1.05), (1e-6, 1e-5, 1.5), (1e-5, 1e-4, 1.5)];
        cells.extend(hot.iter().enumerate().map(|(k, &(d, tau, s)): (usize, &(f64, f64, f64))| ([-2.25 + k as f64, -4.25, -4.25], [d, s * (tau + d), 0.0, 0.0, tau])));
        for (x, u) in cells {
            let p = f.cell_at(x).unwrap();
            let sg = f.sqrt_gamma(p);
            f.u[p] = u.map(|v| v * sg);
        }
        for d in [[0.0; 3], [-0.5, 0.0, 0.0], [0.0, -0.5, 0.0]] {
            let p = f.cell_at(std::array::from_fn(|a| centre[a] + d[a])).unwrap();
            f.set_primitive(p, [1e-6, 0.0, 0.0, 0.0, 1e-9]);
        }
        // faster than light at a face, beside the cut
        let p = f.idx(11, 4, 12);
        let sg = f.sqrt_gamma(p);
        let gxx = sg.powf(2.0 / 3.0);
        let (w, rho, pr) = (10.0f64, 1e-4, 1e-6);
        let vx = (1.0 - 1.0 / (w * w)).sqrt() / gxx.sqrt();
        let rhw2 = rho * (1.0 + 2.0 * pr / rho) * w * w;
        f.u[p] = [sg * rho * w, sg * rhw2 * gxx * vx, 0.0, 0.0, sg * (rhw2 - pr - rho * w)];
        for i in 0..f.ghost() {
            for j in 0..f.nc {
                for k in 0..f.nc {
                    let p = f.idx(i, j, k);
                    f.set_primitive(p, [1e-6, 0.3, 0.0, 0.0, 1e-9]);
                }
            }
        }
        ft
    })
}

/// The case on 3 cards, in a random order of what the cards do.
fn in_a_random_order(c: &Case, seed: u64) {
    in_order(Some(seed));
    c.matches(3, about(Some(8), 2), &format!("blocks of about 8, scattered, random order {seed}"));
    in_order(None);
}

/// F1-a, and a part of F1-b.
#[test]
fn a_star_in_blocks_matches_one_card() {
    if !gpu_available() {
        println!("F1 skipped: no GPU device");
        return;
    }
    let c = still(20);
    c.matches(2, about(None, 0), "one cut along x");
    let c = boosted(scheme(Reconstruction::WenoZ, Riemann::Hllc, true), true, 4);
    c.matches(1, about(Some(8), 0), "blocks of about 8");
    c.matches(2, about(None, 0), "the chosen cuts");
    c.matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    c.matches(3, about(Some(12), 1), "blocks of about 12, reversed");
    in_a_random_order(&c, 1);
    for how in [Reconstruction::Mp5, Reconstruction::Ppm] {
        boosted(scheme(how, Riemann::Hlle, false), false, 2).matches(2, about(Some(12), 2), "blocks of about 12, scattered");
    }
}

/// F1-c: what the recovery and the faces count is counted once, and the budget is the same.
#[test]
fn interventions_beside_a_cut_are_counted_once() {
    if !gpu_available() {
        println!("F1 skipped: no GPU device");
        return;
    }
    let c = interventions();
    let last = c.after.last().unwrap();
    println!("F1 interventions: {}, strong-field resets {}, excised {}", last.budget.summary(), last.strong_field_resets(), last.excised());
    let acted = |p: &Path| last.budget.cells[*p as usize] > 0;
    assert_eq!(Path::ALL.iter().filter(|p| !acted(p)).collect::<Vec<_>>(), [&Path::Covered]);
    assert!(last.budget.zero_fluxes > 0 && last.budget.outflow < 0.0 && last.strong_field_resets() > 0 && last.excised());
    c.matches(2, about(None, 0), "one cut along x");
    c.matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    if let Some(found) = c.compared(2, about(None, 0), LeftOut::HalosCounted) {
        println!("F1 with the halo cells counted: {found:?}");
        assert!(found.values == 0 && found.counts.is_some());
    }
}

/// F1-d: of cells that fail in different blocks and stages, the one named is the lowest of the first recovery that fails.
#[test]
fn a_failed_recovery_is_named_as_on_one_card() {
    if !gpu_available() {
        println!("F1 skipped: no GPU device");
        return;
    }
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    for cells in [&[(12, 5, 7)][..], &[(20, 3, 3), (13, 20, 9)]] {
        let start = || {
            let mut ft = FluidTree::new(tree(&[vec![(N, 1.0, CENTRE)]], |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
            for &(i, j, k) in cells {
                let p = ft.fluids[0][0].idx(i, j, k);
                ft.fluids[0][0].u[p] = [f64::NAN; 5];
            }
            ft
        };
        let expected = GpuFluidTree::new(&start()).unwrap().step(0.25).unwrap_err().to_string();
        for (k, options) in [(2, about(None, 0)), (2, about(None, 1)), (3, about(Some(8), 0)), (3, about(Some(8), 2))] {
            let Some(cards) = open(k) else { continue };
            let e = BlockedFluidTree::on(&start(), cards, options, LeftOut::Nothing).unwrap().step(0.25).unwrap_err().to_string();
            assert_eq!(e, expected, "{k} cards");
        }
        println!("F1 failure: {expected}");
    }
}

/// F1-e: each mistake is noticed.
#[test]
fn mistakes_change_a_star() {
    if !gpu_available() {
        println!("F1 skipped: no GPU device");
        return;
    }
    let case = boosted(scheme(Reconstruction::WenoZ, Riemann::Hllc, true), true, 2);
    let mut mistakes = vec![LeftOut::Message, LeftOut::ThirdLayer, LeftOut::HaloRecovery, LeftOut::FourthLayer];
    if EMULATED {
        // (on real cards a missing event may do no harm)
        mistakes.extend([LeftOut::PackEvent, LeftOut::Arrival, LeftOut::CopyEvent]);
    }
    let mut unnoticed = Vec::new();
    for left_out in mistakes {
        let Some(found) = case.compared(2, about(Some(12), 2), left_out) else { continue };
        println!("F1 {left_out:?}: {found:?}");
        if found.values == 0 && found.stopped.is_none() {
            unnoticed.push(left_out);
        }
    }
    // the budget alone differs: the state does not depend on the cuts, the order of its sums along z does
    if let Some(found) = case.compared(2, about(None, 0), LeftOut::CutAlongZ) {
        println!("F1 CutAlongZ: {found:?}");
        assert!(found.values == 0 && found.counts.is_some(), "only the budget must differ");
    }
    assert_eq!(unnoticed, [], "not noticed");
}

fn one_box(n: usize) -> BoxAt {
    BoxAt { join: Default::default(), n, h: 1.0, origin: CENTRE, parent: 0 }
}

/// F1-g: the plan of the blocks, point by point.
#[test]
fn a_star_is_cut_along_x_and_y_at_even_points() {
    for (n, above) in [(25, 3), (25, 4), (33, 4), (97, 4), (98, 3), (17, 4)] {
        for (cards, block_points) in [(1, None), (2, None), (3, None), (4, None), (6, None), (8, None), (2, Some(8)), (3, Some(12)), (2, Some(200))] {
            let p = StarPlan::new(vec![one_box(n)], halo(above), &about(block_points, 0), &vec![1.0; cards]);
            p.check().unwrap();
            let owned: usize = p.spots().iter().map(|s| s.own.points()).sum();
            assert_eq!(owned, n.pow(3));
            for s in p.spots() {
                assert!(s.own.lo.iter().all(|v| v % 2 == 0) && s.own.size().iter().all(|v| *v >= super::super::cuts::MIN_POINTS), "{s:?}");
                assert_eq!((s.own.lo[2], s.own.hi[2]), (0, n));
            }
            let of = |copies: Vec<Copy>, stored: &dyn Fn(&Spot) -> Brick, side: usize| {
                let mut seen: Vec<Vec<bool>> = p.spots().iter().map(|s| stored(s).iter().map(|i| s.own.contains(i)).collect()).collect();
                for c in copies {
                    let (from, to) = (&p.spots()[c.from], &p.spots()[c.to]);
                    let i = stored(to).point(c.to_at);
                    assert_eq!((stored(from).point(c.at), from.own.contains(i)), (i, true));
                    assert!(i.iter().all(|v| *v < side));
                    assert!(!std::mem::replace(&mut seen[c.to][c.to_at], true), "a value comes twice");
                }
                assert!(seen.iter().flatten().all(|v| *v), "a value does not come");
            };
            of([p.halo_points(false), p.halo_points(true)].concat(), &|s| s.stored, n);
            of(p.halo_cells(), &|s| cells(&s.stored), n - 1);
        }
    }
    let blocks = |cards| StarPlan::new(vec![one_box(193)], halo(4), &Options::default(), &vec![1.0; cards]).spots().len();
    assert_eq!([1, 2, 3, 4, 6, 7, 8].map(blocks), [1, 2, 3, 4, 6, 7, 8]);
}

// ---- F2 (section 11): refinement trees ----

const STAR: f64 = 1.28e-3;

fn gamma2() -> FluidOptions {
    FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10)
}

/// GF6's star on three levels.
fn refined(prolongation: Prolongation, cowling: bool, steps: usize) -> Case {
    let tov = Tov::solve(100.0, 2.0, STAR);
    let name = format!("TOV star on 3 levels, {}, {}", if cowling { "fixed spacetime" } else { "coupled" }, prolongation.name());
    Case::new(&name, 0.25, steps, move || {
        let boxes = [vec![(N, 1.0, CENTRE)], vec![(N, 0.5, CENTRE)], vec![(N, 0.25, CENTRE)]];
        FluidTree::new(tree(&boxes, |x| tov.at(x).0), gamma2().with_prolongation(prolongation), |x| tov.at(x).1, Z4cParams::default(), 0.1, cowling).unwrap()
    })
}

/// A moving star with two boxes on the finest level, and the best scheme.
fn two_boxes(steps: usize) -> Case {
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, STAR), position: [0.3, -0.2, 0.0], velocity: [0.2, 0.1, 0.0] };
    Case::new("boosted star, two boxes on the finest of 3 levels, WENO-Z", 0.25, steps, move || {
        let boxes = [vec![(N, 1.0, CENTRE)], vec![(33, 0.5, CENTRE)], vec![(17, 0.25, [-3.5, 0.0, 0.0]), (17, 0.25, [3.5, 1.0, -0.5])]];
        let mut t = tree(&boxes, |x| star.at(x).0);
        t.levels[0][0].grid.set_radpower(Some(2.0));
        assert_eq!(t.levels[2].len(), 2, "the boxes have merged");
        let options = gamma2().with_scheme(scheme(Reconstruction::WenoZ, Riemann::Hllc, true)).with_prolongation(Prolongation::Mc);
        FluidTree::new(t, options, |x| star.at(x).1, Z4cParams::default().with_shift(Shift::gamma_driver(0.25)), 0.1, false).unwrap()
    })
}

/// GF8's blob that crosses the edge of a box.
fn crossing(reflux: bool) -> Case {
    Case::new(&format!("blob across a box edge, refluxing {reflux}"), 0.025, 16, move || {
        let boxes = [vec![(33, 0.1, CENTRE)], vec![(17, 0.05, [0.2, 0.0, 0.0])]];
        let options = FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10);
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), options, blob([-0.4, 0.0, 0.0], [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
        f.reflux = reflux;
        f
    })
}

/// GF22's cells: every path of the budget acts, the covered one too.
fn every_path(cowling: bool) -> Case {
    Case::new(&format!("every path of the budget, cowling {cowling}"), 0.25, scenario::steps(cowling), move || {
        let mut f = scenario::tree_with(cowling, FailedRecovery::Atmosphere);
        scenario::force(&mut f);
        f
    })
}

/// A star like GF34's, whose surface moves across the edge of a box: ghost cells fall back.
fn falling_back() -> Case {
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 7.993e-3), position: CENTRE, velocity: [-0.45, 0.0, 0.0] };
    Case::new("moving star, MC prolongation with its fall-back", 0.25, 3, move || {
        let boxes = [vec![(N, 1.0, CENTRE)], vec![(N, 0.5, CENTRE)], vec![(N, 0.25, CENTRE)]];
        FluidTree::new(tree(&boxes, |x| star.at(x).0), gamma2().with_prolongation(Prolongation::Mc), |x| star.at(x).1, Z4cParams::default(), 0.1, false).unwrap()
    })
}

/// GF16's and GF17's cells, on smaller boxes.
fn resetting(name: &str, cell: [usize; 3], value: [f64; 5], how: FluidScheme, excision: Option<(f64, Option<f64>)>) -> Case {
    let tov = Tov::solve(100.0, 2.0, 7.993e-3);
    Case::new(name, 0.25, 2, move || {
        let boxes = [vec![(N, 1.0, CENTRE)], vec![(33, 0.5, CENTRE)]];
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), gamma2().with_scheme(how), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
        if let Some((radius, strong)) = excision {
            f.set_excision(0.2, radius, [-9.75, 0.5, 0.5]);
            f.fluids.iter_mut().flatten().for_each(|b| b.strong_sqrt_gamma = strong.unwrap_or(b.strong_sqrt_gamma));
        }
        let p = f.fluids[0][0].idx(cell[0], cell[1], cell[2]);
        f.fluids[0][0].u[p] = value;
        f
    })
}

/// F2-a with the constraint damping κ₁/α (`Damping::divide_by_lapse`), a moving star on two levels.
#[test]
fn a_refined_star_with_damping_divided_by_the_lapse_matches_one_card() {
    if !gpu_available() {
        println!("F2 skipped: no GPU device");
        return;
    }
    let case = |on: bool| {
        let star = MovingStar { tov: Tov::solve(100.0, 2.0, STAR), position: [0.3, -0.2, 0.0], velocity: [0.2, 0.1, 0.0] };
        Case::new(&format!("boosted star on 2 levels, damping divided by the lapse {on}"), 0.25, 3, move || {
            let boxes = [vec![(N, 1.0, CENTRE)], vec![(N, 0.5, CENTRE)]];
            let params = Z4cParams::default().with_damping(0.5, 0.0).with_damping_divided_by_lapse(on);
            FluidTree::new(tree(&boxes, |x| star.at(x).0), gamma2(), |x| star.at(x).1, params, 0.1, false).unwrap()
        })
    };
    let (on, off) = (case(true), case(false));
    let (changed, total) = (differing(&on.after[2], &off.after[2]).0, on.after[2].tree.levels.iter().flatten().map(|b| b.grid.raw().len()).sum::<usize>());
    assert!(changed > total / 4, "the option changed only {changed} values");
    on.matches(2, about(None, 0), "one cut per box");
    on.matches(3, about(Some(8), 2), "blocks of about 8, scattered");
}

/// F2-a, and parts of F2-b and F2-c.
#[test]
fn a_refined_star_in_blocks_matches_one_card() {
    if !gpu_available() {
        println!("F2 skipped: no GPU device");
        return;
    }
    refined(Prolongation::Mc, false, 3).matches(2, about(None, 0), "one cut per box");
    in_a_random_order(&two_boxes(2), 1);
    falling_back().matches(3, about(Some(8), 2), "blocks of about 8, scattered");
}

/// F2-c: mass, momentum and energy across a box's edge.
#[test]
fn a_blob_crosses_a_box_edge_as_on_one_card() {
    if !gpu_available() {
        println!("F2 skipped: no GPU device");
        return;
    }
    for reflux in [true, false] {
        let c = crossing(reflux);
        let (first, last) = (totals(&(c.start)()), totals(c.after.last().unwrap()));
        let drift: [f64; 5] = std::array::from_fn(|v| ((last[v] - first[v]) / first[v].abs().max(1e-3 * first[0].abs())).abs());
        println!("F2 {}: relative change of (D, S, tau) {}", c.name, drift.map(|d| format!("{d:.2e}")).join(", "));
        assert_eq!([0, 1, 2, 4].iter().all(|&v| drift[v] < 1e-13), reflux);
        c.matches(2, about(None, 0), "one cut per box");
        c.matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    }
}

/// F2-d.
#[test]
fn resets_and_the_budget_on_a_tree_are_as_on_one_card() {
    if !gpu_available() {
        println!("F2 skipped: no GPU device");
        return;
    }
    for cowling in [true, false] {
        let c = every_path(cowling);
        let last = c.after.last().unwrap();
        assert!(last.budget.cells.iter().all(|n| *n > 0) && last.budget.zero_fluxes > 0);
        println!("F2 {}: {}", c.name, last.budget.summary());
        c.matches(2, about(None, 0), "one cut per box");
        c.matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    }
    let plain = scheme(Reconstruction::Mc, Riemann::Hlle, false);
    let stuck = [1e-3, 10.0, 0.0, 0.0, 1e-3];
    let c = resetting("covered cell", [12, 11, 13], [f64::NAN; 5], scheme(Reconstruction::WenoZ, Riemann::Hllc, true), None);
    assert!(c.after.last().unwrap().covered_resets() > 0);
    c.matches(3, about(Some(12), 2), "blocks of about 12, scattered");
    for (name, radius, strong) in [("near the horizon", 1.1, None), ("strong field", 0.0, Some(0.5))] {
        let c = resetting(name, [3, 12, 12], stuck, plain, Some((radius, strong)));
        assert!(c.after.last().unwrap().strong_field_resets() > 0);
        c.matches(3, about(Some(12), 2), "blocks of about 12, scattered");
    }
}

/// F2-e: each mistake is noticed.
#[test]
fn mistakes_change_a_refined_star() {
    if !gpu_available() {
        println!("F2 skipped: no GPU device");
        return;
    }
    // (no point that evolves and no active face reads a ghost cell across a cut with MC, whose ghost layers are 2: the stress-energy
    // beside the box's band does with WENO-Z, whose ghost layers are 4)
    let (case, wide) = (falling_back(), two_boxes(1));
    let mut unnoticed = Vec::new();
    for left_out in [LeftOut::GhostsLate, LeftOut::FallBack, LeftOut::MetricEarly, LeftOut::FaceSums, LeftOut::Means, LeftOut::KeptMetric, LeftOut::PatchesExchanged, LeftOut::OddCut] {
        let case = if left_out == LeftOut::GhostsLate { &wide } else { &case };
        let Some(found) = case.compared(2, about(Some(8), 2), left_out) else { continue };
        println!("F2 {left_out:?}: {found:?}");
        if found.values == 0 && found.stopped.is_none() {
            unnoticed.push(left_out);
        }
    }
    assert_eq!(unnoticed, [], "not noticed");
}

/// F2-f: of cells that fail in two sibling boxes, the first box's in its second half step and the second's in its first, the one is
/// named that one card meets first: the first box's.
#[test]
fn a_failure_in_the_first_box_is_named_before_an_earlier_one_in_its_sibling() {
    if !gpu_available() {
        println!("F2 skipped: no GPU device");
        return;
    }
    let tov = Tov::solve(100.0, 2.0, STAR);
    // in the first box one point with a wild extrinsic curvature, which one step can still take and the next cannot; in the second a cell no step can
    let start = |wild: f64, second: bool| {
        let boxes = [vec![(33, 1.0, CENTRE)], vec![(17, 0.5, [-6.0, 0.0, 0.0]), (17, 0.5, [4.0, 0.0, 0.0])]];
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), gamma2(), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
        f.tree.levels[1][0].grid.raw_mut()[((8 * 17 + 8) * 17 + 8) * Z4C_FIELDS + Z_KHAT] += wild;
        if second {
            let p = f.fluids[1][1].idx(9, 5, 8);
            f.fluids[1][1].u[p] = [f64::NAN; 5];
        }
        f
    };
    // (blocks tell when a failure comes: [1, box, half step, 0])
    let when = |f: &FluidTree| {
        let mut b = BlockedFluidTree::on(f, open(1)?, about(Some(8), 0), LeftOut::Nothing).unwrap();
        b.advance(0, 0.25, 0.0, 0.0, &mut Vec::new()).unwrap();
        b.failure.take().map(|f| f.when)
    };
    assert_eq!(when(&start(18.0, false)), Some(vec![1, 0, 1, 0]));
    assert_eq!(when(&start(0.0, true)), Some(vec![1, 1, 0, 0]));
    let expected = GpuFluidTree::new(&start(18.0, true)).unwrap().step(0.25).unwrap_err().to_string();
    assert!(expected.contains("in box (1, 0)"), "{expected}");
    println!("F2 failure in the second half step: {expected}");
    for (k, options) in [(2, about(None, 0)), (2, about(None, 1)), (3, about(Some(8), 2))] {
        let Some(cards) = open(k) else { continue };
        let e = BlockedFluidTree::on(&start(18.0, true), cards, options, LeftOut::Nothing).unwrap().step(0.25).unwrap_err().to_string();
        assert_eq!(e, expected, "{k} cards");
    }
}

/// F2-g: what goes between two levels, cell by cell; an odd cut and corrections that overlap are refused.
#[test]
fn the_levels_of_a_star_exchange_every_cell_once() {
    let at = |n, h, x: f64| BoxAt { join: Default::default(), n, h, origin: [x, 0.0, 0.0], parent: 0 };
    let off = |b: &BoxAt, p: &BoxAt| -> [usize; 3] { std::array::from_fn(|a| (((b.origin[a] - (b.n - 1) as f64 / 2.0 * b.h) - (p.origin[a] - (p.n - 1) as f64 / 2.0 * p.h)) / p.h).round() as usize) };
    for ghost in [2, 4] {
        for (cards, block_points) in [(1, None), (2, None), (3, Some(8)), (4, Some(12))] {
            let plan = |boxes: Vec<BoxAt>| StarPlan::new(boxes, halo(4), &about(block_points, 2), &vec![1.0; cards]);
            let up = plan(vec![at(49, 1.0, 0.0)]);
            let level = plan(vec![at(33, 0.5, -10.0), at(25, 0.5, 9.0)]);
            let boxes = &level.points.boxes;
            let offs: Vec<[usize; 3]> = boxes.iter().map(|b| off(b, &up.points.boxes[0])).collect();
            // the cell that a place of a block stands for
            let cell = |p: &StarPlan, b: usize, place: usize| cells(&p.spots()[b].stored).point(place);
            // every ghost cell finds its parent and the 26 cells round it on its patch, each once and from its owner
            for (b, s) in level.spots().iter().enumerate() {
                let nc = boxes[s.bx].n - 1;
                let is_ghost = |c: [usize; 3]| c.iter().any(|&v| v < ghost || v >= nc - ghost);
                let mine: Vec<[usize; 3]> = level.own_cells(s).iter().filter(|&c| is_ghost(c)).collect();
                let Some(from) = level.ghosts(s, offs[s.bx], ghost) else {
                    assert!(mine.is_empty());
                    continue;
                };
                let mut come = vec![0; from.patch.points()];
                for &i in &from.needed {
                    let c = up.copy_cell(0, i, b, from.patch.index(i));
                    assert_eq!((cell(&up, c.from, c.at), up.spots()[c.from].own.contains(i)), (i, true));
                    come[c.to_at] += 1;
                }
                assert!(come.iter().all(|&n| n <= 1));
                for c in mine {
                    let parent: [usize; 3] = std::array::from_fn(|a| offs[s.bx][a] + c[a] / 2);
                    (Brick { lo: parent.map(|v| v - 1), hi: parent.map(|v| v + 2) }).iter().for_each(|i| assert_eq!(come[from.patch.index(i)], 1));
                }
            }
            // the restriction and the refluxing
            let found = level.upward(&up, &offs, ghost).unwrap();
            for c in &found.means {
                let (child, s) = (cell(&level, c.from, found.children[c.from][c.at] as usize), &level.spots()[c.from]);
                assert!(s.own.contains(child) && s.own.contains(child.map(|v| v + 1)) && child.iter().all(|v| v % 2 == 0));
                let parent: [usize; 3] = std::array::from_fn(|a| offs[s.bx][a] + child[a] / 2);
                assert_eq!((cell(&up, c.to, c.to_at), up.spots()[c.to].own.contains(parent)), (parent, true));
            }
            let sides: Vec<usize> = boxes.iter().map(|b| (b.n - 1) / 2 - ghost).collect();
            assert_eq!(found.means.len(), sides.iter().map(|m| m.pow(3)).sum::<usize>());
            for c in &found.sums {
                let s = &level.spots()[c.from];
                let split = |p: &StarPlan, b: usize, face: i32| {
                    let n = cells(&p.spots()[b].stored).points();
                    (face as usize / n, cell(p, b, face as usize % n))
                };
                let (axis, fine) = split(&level, c.from, found.fine[c.from][c.at]);
                let (same, coarse) = split(&up, c.to, found.face[c.to][c.to_at]);
                assert_eq!((axis, coarse), (same, std::array::from_fn(|a| offs[s.bx][a] + fine[a] / 2)));
                let mut last = fine.map(|v| v + 1);
                last[axis] = fine[axis];
                assert!(s.own.contains(fine) && s.own.contains(last));
                let mut outside = coarse;
                outside[axis] -= (fine[axis] == ghost) as usize;
                assert_eq!((cell(&up, c.to, found.cell[c.to][c.to_at] as usize), up.spots()[c.to].own.contains(outside)), (outside, true));
            }
            assert_eq!(found.sums.len(), sides.iter().map(|m| 6 * m * m).sum::<usize>());
            // two boxes whose corrections meet
            let close = plan(vec![at(33, 0.5, -10.0), at(33, 0.5, 2.0)]);
            let offs: Vec<[usize; 3]> = close.points.boxes.iter().map(|b| off(b, &up.points.boxes[0])).collect();
            assert!(close.upward(&up, &offs, ghost).is_err());
        }
    }
    let odd = StarPlan::cut(vec![at(33, 1.0, 0.0)], halo(4), |_| [2, 1, 1], 1, &Options::default(), &[1.0; 2]);
    assert!(odd.check().unwrap_err().contains("odd point"));
}

// ---- F3 (section 12): boxes that move, tables, the failure ring ----

/// Two stars on orbits, each in a box of its own; the boxes move toward each other by three cells a step and merge.
/// Two stars in boxes that merge once they follow [`nearer`].
fn merging_stars() -> FluidTree {
    let text = "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 41\nlevels = 2\n[grid.chains]\nfirst_level = 2\npoints = 21\n[initial_data]\nkind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [-9.0, 0.0, 0.0]\nvelocity = [0.0, 0.05, 0.0]\nk = 100.0\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [9.0, 0.0, 0.0]\nvelocity = [0.0, -0.05, 0.0]\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
    roemer_core::run::runner::build_fluid_tree(&roemer_core::run::runfile::parse(text).unwrap()).unwrap()
}

/// Where the boxes of [`merging_stars`] go after a step.
fn nearer(step: usize) -> [[f64; 3]; 2] {
    let x = (9.0 - 1.5 * (step + 1) as f64).max(4.5);
    [[-x, 0.0, 0.0], [x, 0.0, 0.0]]
}

fn boxes_that_merge() -> Case {
    Case::following("two stars whose boxes merge", 0.25, 4, Some((1, nearer)), merging_stars)
}

/// The frontier test's star with a table, on two levels.
fn with_table(prolongation: Prolongation) -> Case {
    Case::new(&format!("hot star with a table, {}", prolongation.name()), 0.175, 2, move || hot_star(&[vec![(N, 0.7, CENTRE)], vec![(33, 0.35, CENTRE)]], prolongation))
}

/// GR23's blob, whose Y_e is its own, across a box's edge.
fn electrons_crossing() -> Case {
    Case::new("blob of high Y_e across a box edge", 0.025, 8, || ye_blob(scheme(Reconstruction::WenoZ, Riemann::Hllc, true), Prolongation::Mc))
}

/// F3-c.
#[test]
fn boxes_that_move_and_merge_are_as_on_one_card() {
    if !gpu_available() {
        println!("F3 skipped: no GPU device");
        return;
    }
    let c = boxes_that_merge();
    let boxes: Vec<usize> = c.after.iter().map(|f| f.tree.levels[1].len()).collect();
    println!("F3 boxes on the finest level after each step: {boxes:?}");
    assert!(boxes[0] == 2 && boxes[3] == 1);
    for (k, points, a) in [(1, Some(8), 0), (2, None, 0), (3, Some(8), 2)] {
        c.matches(k, about(points, a), &format!("blocks of about {points:?}"));
    }
}

/// F3-d.
#[test]
fn a_star_with_a_table_is_as_on_one_card() {
    if !gpu_available() {
        println!("F3 skipped: no GPU device");
        return;
    }
    for c in [with_table(Prolongation::Minmod), electrons_crossing()] {
        c.matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    }
}

/// F3-e: each mistake is noticed.
#[test]
fn mistakes_change_boxes_that_move_and_electrons() {
    if !gpu_available() {
        println!("F3 skipped: no GPU device");
        return;
    }
    let mut unnoticed = Vec::new();
    for (left_out, case) in [(LeftOut::OldPrimitives, boxes_that_merge()), (LeftOut::ElectronHalo, with_table(Prolongation::Mc)), (LeftOut::ElectronFaces, electrons_crossing())] {
        let Some(found) = case.compared(2, about(Some(8), 2), left_out) else { continue };
        println!("F3 {left_out:?}: {found:?}");
        if found.values == 0 && found.stopped.is_none() {
            unnoticed.push(left_out);
        }
    }
    assert_eq!(unnoticed, [], "not noticed");
}

/// F3-f: the ring, and what a failure leaves behind.
#[test]
fn the_failure_ring_is_as_on_one_card() {
    if !gpu_available() {
        println!("F3 skipped: no GPU device");
        return;
    }
    let same = |one: &[BoxState], many: &[BoxState]| {
        assert_eq!(one.len(), many.len());
        for (a, b) in one.iter().zip(many) {
            assert_eq!((a.level, a.index, a.t.to_bits(), a.origin, a.n), (b.level, b.index, b.t.to_bits(), b.origin, b.n));
            let bits = |s: &BoxState| s.z.iter().chain(s.u.iter().flatten()).map(|v| v.to_bits()).collect::<Vec<_>>();
            assert_eq!(bits(a), bits(b), "box ({}, {}) at t = {}", a.level, a.index, a.t);
        }
    };
    let c = two_boxes(3);
    let mut one = GpuFluidTree::new(&(c.start)()).unwrap();
    one.set_failure_ring(3);
    (0..3).for_each(|_| one.step(c.dt).unwrap());
    let ring = one.failure_ring().unwrap();
    for (k, options) in [(2, about(None, 0)), (3, about(Some(8), 2))] {
        let Some(cards) = open(k) else { continue };
        let mut b = BlockedFluidTree::on(&(c.start)(), cards, options, LeftOut::Nothing).unwrap();
        b.set_failure_ring(3);
        (0..3).for_each(|_| b.step(c.dt).unwrap());
        same(&ring, &b.failure_ring().unwrap());
        println!("F3 ring on {k} cards: times {:?}", ring.iter().map(|e| (e.index, e.t)).collect::<Vec<_>>());
    }
    // one box on the finest level, which fails in its second half step: the state too; two boxes, of which the second fails
    let tov = Tov::solve(100.0, 2.0, STAR);
    let failing = |second: bool| {
        let mut finest = vec![(17, 0.5, [-6.0, 0.0, 0.0])];
        finest.extend(second.then_some((17, 0.5, [4.0, 0.0, 0.0])));
        let mut f = FluidTree::new(tree(&[vec![(33, 1.0, CENTRE)], finest], |x| tov.at(x).0), gamma2(), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
        if second {
            let p = f.fluids[1][1].idx(9, 5, 8);
            f.fluids[1][1].u[p] = [f64::NAN; 5];
        } else {
            f.tree.levels[1][0].grid.raw_mut()[((8 * 17 + 8) * 17 + 8) * Z4C_FIELDS + Z_KHAT] += 18.0;
        }
        f
    };
    for second in [false, true] {
        let (mut one, mut state) = (GpuFluidTree::new(&failing(second)).unwrap(), failing(second));
        one.set_failure_ring(3);
        let error = one.step(0.25).unwrap_err().to_string();
        one.download_into(&mut state).unwrap();
        let ring = one.failure_ring().unwrap();
        assert_eq!(ring.len(), 1 + second as usize);
        for (k, options) in [(2, about(None, 0)), (3, about(Some(8), 2))] {
            let Some(cards) = open(k) else { continue };
            let mut b = BlockedFluidTree::on(&failing(second), cards, options, LeftOut::Nothing).unwrap();
            b.set_failure_ring(3);
            assert_eq!(b.step(0.25).unwrap_err().to_string(), error);
            same(&ring, &b.failure_ring().unwrap());
            if !second {
                let mut blocks = failing(second);
                b.download_into(&mut blocks).unwrap();
                assert_eq!(differing(&state, &blocks).0, 0, "the failed state");
            }
            println!("F3 failure (second box: {second}) on {k} cards: ring of {} and error equal{}", ring.len(), if second { "" } else { ", state too" });
        }
    }
}

/// F3-g, F4-h and F5-g: the bytes on each card against the estimate of `roemer check`.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn a_stars_memory_is_as_estimated() {
    memory_is_as_estimated(&[Some(8)], 3..=3);
}

#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn memory_is_as_estimated(sizes: &[Option<usize>], cards: std::ops::RangeInclusive<usize>) {
    use crate::device::card_bytes;
    let tov = Tov::solve(100.0, 2.0, STAR);
    let boxes = [vec![(33, 1.0, CENTRE)], vec![(25, 0.5, [-6.0, 0.0, 0.0]), (17, 0.5, [6.0, 1.0, 0.0])]];
    let wide = gamma2().with_scheme(scheme(Reconstruction::WenoZ, Riemann::Hllc, true));
    let plain = |fixed: bool, options: FluidOptions| {
        let mut t = tree(&boxes, |x| tov.at(x).0);
        t.levels[0][0].grid.set_radpower(Some(1.0));
        FluidTree::new(t, options, |x| tov.at(x).1, Z4cParams::default(), 0.1, fixed).unwrap()
    };
    let trees = [("coupled, WENO-Z", plain(false, wide)), ("fixed spacetime", plain(true, gamma2())), ("with a table", hot_star(&[vec![(N, 0.7, CENTRE)], vec![(33, 0.35, CENTRE)]], Prolongation::Mc)), ("magnetised", (magnetised_star(0).start)()), ("leakage", hot_leaking_star(&two_hot_boxes(), false, few_sweeps())), ("magnetised, M1", hot_magnetised(true))];
    let fourth = crate::fluid_tree::coupling_tests::to_fourth;
    let trees = trees.into_iter().chain([("coupled to fourth order", fourth(plain(false, wide))), ("coupled to fourth order, fixed spacetime", fourth(plain(true, gamma2()))), ("coupled to fourth order, magnetised, M1", fourth(hot_magnetised(true)))]);
    for (name, ft) in &trees.collect::<Vec<_>>() {
        let f = &ft.fluids[0][0];
        let table = if let roemer_core::hydro::eos::Eos::Tabulated(t) = &f.eos { Some(t.table.data.len()) } else { None };
        let run = Physics { ghost: f.ghost(), table, fixed: ft.cowling, field: ft.mhd(), leakage: ft.leakage.is_some(), m1: ft.m1.is_some(), coupling: f.coupling, reflux: true, newrad: ft.tree.levels[0][0].grid.radpower().is_some() };
        let levels: Vec<Vec<BoxAt>> = ft.tree.levels.iter().map(|l| l.iter().map(|b| BoxAt { join: Default::default(), n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect()).collect();
        for &points in sizes {
            for k in cards.clone() {
                let options = about(points, 0);
                let estimate = shares(&levels, run, &options, &Machine::of_saved(Z4C_FIELDS, k)).unwrap().cards;
                assert!((0..k).all(|c| card_bytes(c).0 == 0), "something is left on the cards");
                let mut b = BlockedFluidTree::on(ft, open(k).unwrap(), options, LeftOut::Nothing).unwrap();
                b.step(0.1).unwrap();
                for (c, e) in estimate.iter().enumerate() {
                    let off = card_bytes(c).0 as f64 / *e as f64 - 1.0;
                    println!("F3-g {name}, blocks of about {points:?}, card {} of {k}: {:.2} MB estimated ({:+.3} %)", c + 1, *e as f64 / 1e6, 100.0 * off);
                    assert!(off.abs() < 0.01);
                }
            }
        }
    }
}

// ---- F4 (section 13): the magnetic field ----

const BLOB_AT: [f64; 3] = [-0.4, 0.0, 0.0];

/// GF18's blob, with the limits and the extrapolation at the outer boundary or without.
fn magnetised_blob(plain: bool, steps: usize) -> Case {
    Case::new(&format!("magnetised blob across a box edge, limits and extrapolation {}", !plain), 0.025, steps, move || {
        let boxes = [vec![(33, 0.1, CENTRE)], vec![(17, 0.05, [0.2, 0.0, 0.0])]];
        let options = FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10);
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), options, blob(BLOB_AT, [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
        let params = if plain { MhdParams::plain(1.5 / 0.025) } else { MhdParams::new(1.5 / 0.025) };
        f.enable_mhd(params, twisted(BLOB_AT, 0.15)).unwrap();
        f
    })
}

/// The blob in a potential that reaches the outer boundary and is curved along every axis, so that the ghost layers of level 0 matter.
fn field_at_the_outer_boundary(outer: OuterPotential, steps: usize) -> Case {
    Case::new(&format!("field at the outer boundary, a_outer {}", outer.name()), 0.025, steps, move || {
        let boxes = [vec![(33, 0.1, CENTRE)], vec![(17, 0.05, [0.2, 0.0, 0.0])]];
        let options = FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10);
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), options, blob(BLOB_AT, [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
        let wave = |x: [f64; 3], shift: f64| 0.02 * (1.3 * x[0] - 0.9 * x[1] + 1.7 * x[2] + shift).sin();
        f.enable_mhd(MhdParams { outer, ..MhdParams::new(1.5 / 0.025) }, |x, _| [wave(x, 0.0), wave(x, 1.0), wave(x, 2.0)]).unwrap();
        f
    })
}

/// GF19's star.
fn magnetised_star(steps: usize) -> Case {
    let tov = Tov::solve(100.0, 2.0, STAR);
    Case::new("magnetised star on 2 levels, coupled, PPM", 0.25, steps, move || {
        let options = gamma2().with_scheme(scheme(Reconstruction::Ppm, Riemann::Hlle, false));
        let mut f = FluidTree::new(tree(&[vec![(N, 1.0, CENTRE)], vec![(N, 0.5, CENTRE)]], |x| tov.at(x).0), options, |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
        f.enable_mhd(MhdParams::new(1.5 / 0.25), star_field(tov.at(CENTRE).1[4], 4.0)).unwrap();
        f
    })
}

/// GF20's stars, whose magnetic pressure reaches the gas pressure.
fn strongly_magnetised(on_two: bool) -> Case {
    use roemer_core::hydro::eos::{Eos, Hybrid, PiecewisePolytrope};
    let eos = Eos::Hybrid(Hybrid { cold: PiecewisePolytrope::builtin("sly").unwrap(), gamma_th: 1.75 });
    let tov = Tov::solve_eos(&eos, 0.0, 1.45e-3);
    let (boxes, how) = match on_two {
        true => (vec![vec![(N, 1.0, CENTRE)], vec![(N, 0.5, CENTRE)]], scheme(Reconstruction::WenoZ, Riemann::Hlle, true)),
        false => (vec![vec![(33, 0.5, CENTRE)]], scheme(Reconstruction::Mp5, Riemann::Hlle, false)),
    };
    let make = move |a_b: f64| {
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(eos, 1e-10).with_scheme(how), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
        f.enable_mhd(MhdParams::new(3.0), star_field(tov.at(CENTRE).1[4], a_b)).unwrap();
        f
    };
    // the amplitude for a largest b²/2p of about 1, as there
    let trial = make(1.0);
    let ratio = |(q, b): (&[f64; 5], &[f64; 3])| if q[0] > 1e-6 { 0.5 * b.iter().map(|v| v * v).sum::<f64>() / q[4] } else { 0.0 };
    let most = trial.fluids.iter().flatten().flat_map(|f| f.q.iter().zip(&f.bc).map(ratio)).fold(0.0, f64::max);
    Case::new(&format!("strongly magnetised SLy star, {how:?}"), 0.125, 2, move || make((1.0 / most).sqrt()))
}

/// The moving star whose ghost cells fall back, with a field.
fn magnetised_falling_back() -> Case {
    let star = MovingStar { tov: Tov::solve(100.0, 2.0, 7.993e-3), position: CENTRE, velocity: [-0.45, 0.0, 0.0] };
    Case::new("moving magnetised star, MC prolongation with its fall-back", 0.25, 2, move || {
        let boxes = [vec![(N, 1.0, CENTRE)], vec![(N, 0.5, CENTRE)], vec![(N, 0.25, CENTRE)]];
        let mut f = FluidTree::new(tree(&boxes, |x| star.at(x).0), gamma2().with_prolongation(Prolongation::Mc), |x| star.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
        f.enable_mhd(MhdParams::new(1.5), star_field(star.at(CENTRE).1[4], 4.0)).unwrap();
        f
    })
}

/// The two stars whose boxes merge, with a field in each.
fn magnetised_boxes_that_merge() -> Case {
    let plain = boxes_that_merge();
    Case::following("two magnetised stars whose boxes merge", plain.dt, 4, plain.follow, move || {
        let mut f = (plain.start)();
        let centre = |x: [f64; 3]| [9.0f64.copysign(x[0]), 0.0, 0.0];
        let most = f.fluids.iter().flatten().flat_map(|b| b.q.iter().map(|q| q[4])).fold(0.0, f64::max);
        let potential = |x: [f64; 3], p: f64| roemer_core::hydro::mhd::star_potential(x, centre(x), p, 0.04 * most, 1.0, 4.0);
        f.enable_mhd(MhdParams::new(1.5), |x, p| [potential(x, p).0, potential(x, p).1, 0.0]).unwrap();
        f
    })
}

/// GF21's star with a table.
fn magnetised_table_star() -> Case {
    let eos = crate::eos::tests::table_eos();
    let tov = Tov::solve_eos(&eos, 0.0, STAR);
    Case::new("magnetised star with a table, PPM", 0.175, 2, move || {
        let options = FluidOptions::new(eos, 1e-10).with_scheme(scheme(Reconstruction::Ppm, Riemann::Hlle, false));
        let mut f = FluidTree::new(tree(&[vec![(N, 0.7, CENTRE)], vec![(N, 0.35, CENTRE)]], |x| tov.at(x).0), options, |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
        f.enable_mhd(MhdParams::new(1.5 / 0.175), star_field(tov.at(CENTRE).1[4], 4.0)).unwrap();
        f
    })
}

/// And its blob with a Y_e of its own.
fn magnetised_electrons() -> Case {
    Case::new("magnetised blob of high Y_e across a box edge", 0.025, 6, || {
        let mut f = ye_blob(scheme(Reconstruction::WenoZ, Riemann::Hlle, true), Prolongation::Minmod);
        f.enable_mhd(MhdParams::new(1.5 / 0.025), twisted(BLOB_AT, 1.5e-3)).unwrap();
        f
    })
}

/// (What an absolute rounding error in A over h² makes of the largest B.)
fn stays_free_of_divergence(c: &Case) {
    let (_, divergence, _, most) = c.after.last().unwrap().magnetic_diagnostics();
    println!("F4 {}: largest div B {divergence:.1e}, largest B {most:.3}", c.name);
    assert!(most > 0.0 && divergence < 1e-10 * most / 0.05, "{divergence}");
}

/// F4-a, F4-b and F4-c.
#[test]
fn a_magnetised_star_in_blocks_matches_one_card() {
    if !gpu_available() {
        println!("F4 skipped: no GPU device");
        return;
    }
    let c = magnetised_blob(false, 6);
    stays_free_of_divergence(&c);
    c.matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    in_a_random_order(&magnetised_star(2), 1);
    for case in [strongly_magnetised(true), magnetised_falling_back()] {
        case.matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    }
}

/// Every outer boundary of the vector potential in blocks as on one card; and each is its own, so a block that took another would be seen.
#[test]
fn every_outer_boundary_of_the_potential_is_as_on_one_card() {
    if !gpu_available() {
        println!("F4 skipped: no GPU device");
        return;
    }
    let cases = [OuterPotential::Extrapolate, OuterPotential::Gradient, OuterPotential::Fixed].map(|o| field_at_the_outer_boundary(o, 3));
    for (a, b) in [(0, 1), (0, 2), (1, 2)] {
        let n = differing(cases[a].after.last().unwrap(), cases[b].after.last().unwrap()).0;
        println!("{} against {}: {n} values differ", cases[a].name, cases[b].name);
        assert!(n > 0);
    }
    for c in &cases {
        c.matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    }
    cases[1].matches(2, about(None, 0), "whole boxes");
}

/// F4-d.
#[test]
fn a_magnetised_star_with_a_table_is_as_on_one_card() {
    if !gpu_available() {
        println!("F4 skipped: no GPU device");
        return;
    }
    magnetised_electrons().matches(3, about(Some(8), 2), "blocks of about 8, scattered");
}

/// F4-e: each mistake is noticed.
#[test]
fn mistakes_change_a_magnetised_star() {
    if !gpu_available() {
        println!("F4 skipped: no GPU device");
        return;
    }
    let (blob, star, falling) = (magnetised_blob(false, 3), magnetised_star(1), magnetised_falling_back());
    let mut unnoticed = Vec::new();
    // (the fall-back is no mark: it shows that ghost cells fall back)
    let wrong = [(LeftOut::FieldHalo, &blob), (LeftOut::FieldFourthLayer, &star), (LeftOut::FieldEdges, &blob), (LeftOut::FieldPatches, &blob), (LeftOut::FieldMeans, &blob), (LeftOut::FieldAtStart, &blob), (LeftOut::FallBack, &falling)];
    for (left_out, case) in wrong {
        let Some(found) = case.compared(2, about(Some(8), 2), left_out) else { continue };
        println!("F4 {left_out:?}: {found:?}");
        if found.values == 0 && found.stopped.is_none() {
            unnoticed.push(left_out);
        }
    }
    assert_eq!(unnoticed, [], "not noticed");
}

/// F4-g: a cell without primitives, and a metric that is not finite inside the excised sphere.
#[test]
fn a_magnetised_failure_is_named_as_on_one_card() {
    if !gpu_available() {
        println!("F4 skipped: no GPU device");
        return;
    }
    let tov = Tov::solve(100.0, 2.0, STAR);
    let start = |metric: bool| {
        let mut f = FluidTree::new(tree(&[vec![(N, 1.0, CENTRE)]], |x| tov.at(x).0), gamma2(), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
        f.enable_mhd(MhdParams::new(1.5), star_field(tov.at(CENTRE).1[4], 4.0)).unwrap();
        if metric {
            f.set_excision(0.2, 3.0, CENTRE);
            f.tree.levels[0][0].grid.raw_mut()[((12 * N + 12) * N + 12) * Z4C_FIELDS + Z_ALPHA] = f64::NAN;
            f.fluids[0][0].refresh_metric(&f.tree.levels[0][0].grid);
        } else {
            for c in [[12, 5, 7], [12, 17, 3], [11, 20, 20]] {
                let p = f.fluids[0][0].idx(c[0], c[1], c[2]);
                f.fluids[0][0].u[p] = [f64::NAN; 5];
            }
        }
        f
    };
    for metric in [false, true] {
        let expected = GpuFluidTree::new(&start(metric)).unwrap().step(0.25).unwrap_err().to_string();
        println!("F4 failure: {expected}");
        for (k, options) in [(2, about(None, 0)), (2, about(None, 1)), (3, about(Some(8), 2))] {
            let Some(cards) = open(k) else { continue };
            let e = BlockedFluidTree::on(&start(metric), cards, options, LeftOut::Nothing).unwrap().step(0.25).unwrap_err().to_string();
            assert_eq!(e, expected, "{k} cards");
        }
    }
}

/// Two stars with a box each, whose `constraints` shell lies about the first one's box, on two cards, and stopped there,
/// on three, and on the processor.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn two_stars_on_several_cards_have_the_processors_constraints() {
    let star = |x: &str, v: &str| format!("[[initial_data.star]]\nk = 100.0\nrho_c = 1.28e-3\nposition = [{x}, 0.0, 0.0]\nvelocity = [0.0, {v}, 0.0]\n");
    let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 41\nlevels = 2\n[grid.chains]\nfirst_level = 2\npoints = 21\n[initial_data]\nkind = \"stars\"\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n{}{}[evolution]\nt_end = 1.5\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"fluid\"\nevery = 0.25\n[[observe]]\nkind = \"constraints\"\nevery = 0.25\n", star("-10.0", "0.3"), star("10.0", "-0.3"));
    run_on_cards_and_processor("two_stars", &text, &["fluid", "constraints"], true);
}

/// A star that crosses the middle of a coarse cell on the way; its box follows it.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
const FOLLOWED: &str = "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 41\nlevels = 2\n[grid.follow]\nbody = 1\n[initial_data]\nkind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [0.0, 0.4, 0.0]\nvelocity = [0.0, 0.5, 0.0]\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.5\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"track\"\nevery = 0.25\n[[observe]]\nkind = \"constraints\"\nevery = 0.25\n";

/// One star whose box follows it: the `constraints` shell lies about that box, which moves by a coarse cell.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn a_followed_star_on_several_cards_has_the_processors_constraints() {
    run_on_cards_and_processor("followed_star", FOLLOWED, &["track", "constraints"], true);
}

/// The same on one card, stopped and resumed. The box does move: where it stands still the first row is the same and the last
/// is not.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn a_followed_star_on_one_card_has_the_processors_constraints() {
    use roemer_core::run::{output::RunOutput, runfile::parse, runner::{run_with, RunOptions}};
    crate::refusal_tests::run_file_on_both("followed_star", FOLLOWED, &["track", "constraints"]);
    let dir = std::env::temp_dir().join(format!("nr_followed_{}", std::process::id()));
    let rows = |name: &str, text: &str| {
        run_with(&parse(text).unwrap(), name, &dir, &[], &RunOptions::default(), |_| {}).unwrap();
        RunOutput::read(&dir.join(format!("{name}.h5"))).unwrap().series("constraints").unwrap().rows.clone()
    };
    let (moves, stands) = (rows("moves", FOLLOWED), rows("stands", &FOLLOWED.replace("[grid.follow]\nbody = 1\n", "")));
    println!("{moves:?}\n{stands:?}");
    assert!(moves[0] == stands[0] && moves.last() != stands.last());
    std::fs::remove_dir_all(&dir).ok();
}

/// F4-f: GR24's run on two cards, and stopped there, on three, and on the processor.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn a_magnetised_run_file_on_several_cards_writes_the_processors_output() {
    use crate::fluid_tree::tests::MAGNETISED_RUN;
    run_on_cards_and_processor("mhd", MAGNETISED_RUN, &["fluid", "constraints", "magnetic"], true);
}

/// The same with `outer_boundary = "gradient"`.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn a_magnetised_run_file_with_the_gradient_boundary_on_several_cards_writes_the_processors_output() {
    let text = crate::fluid_tree::tests::MAGNETISED_RUN.replace("[fluid.magnetic]\n", "[fluid.magnetic]\nouter_boundary = \"gradient\"\n");
    assert!(text.contains("outer_boundary"));
    run_on_cards_and_processor("mhd_gradient", &text, &["fluid", "constraints", "magnetic"], true);
}

/// `text` on two cards, and if `stopped` also stopped there, on three, and on the processor: the `series` of the processor's run.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn run_on_cards_and_processor(name: &str, text: &str, series: &[&str], stopped: bool) {
    use crate::fluid_tree::tests::run_file_tests::bits;
    use roemer_core::run::output::RunOutput;
    use roemer_core::run::runner::run_with;
    let base = std::env::temp_dir().join(format!("nr_cards_{name}_star_{}", std::process::id()));
    let on = |device: &str| roemer_core::run::runfile::parse(&format!("{text}\n[device]\n{device}\n")).unwrap();
    let (cpu, two, three) = (on("kind = \"cpu\""), on("kind = \"gpu\"\ngpus = 2\nblock_points = 8"), on("kind = \"gpu\"\ngpus = 3\nblock_points = 12"));
    let run = |dir: &str, legs: &[&roemer_core::run::runfile::RunFile]| {
        let (dir, mut log) = (base.join(dir), Vec::new());
        for (k, rf) in legs.iter().enumerate() {
            // (counted from the start of the run, not of the leg)
            let stop = (k + 1 < legs.len()).then_some(2 * (k + 1));
            run_with(rf, "star", &dir, &[], &crate::gpu_options().checkpoint_minutes(1e9).stop_after_steps(stop), |line| log.push(line.to_string())).unwrap();
        }
        (RunOutput::read(&dir.join("star.h5")).unwrap(), log)
    };
    let expected = run("cpu", &[&cpu]).0;
    for (dir, legs) in [("two", vec![&two]), ("legs", vec![&two, &three, &cpu])].into_iter().take(1 + stopped as usize) {
        let (found, log) = run(dir, &legs);
        assert!(log.iter().any(|l| l.contains("2 cards") || l.contains("blocks")), "{log:?}");
        for s in series {
            let (a, b) = (expected.series(s).unwrap(), found.series(s).unwrap());
            assert!(!a.rows.is_empty());
            assert_eq!(bits(&a.rows), bits(&b.rows), "{dir}: {s}");
        }
        let resumed: Vec<&String> = log.iter().filter(|l| l.contains("resuming at step")).collect();
        assert!(resumed.len() + 1 == legs.len() && resumed.iter().enumerate().all(|(k, l)| l.contains(&format!("at step {} ", 2 * (k + 1)))), "{dir}: {resumed:?}");
        // the processor's part counts the ghost cells that fell back, and says since when
        if let (true, Some(l)) = (dir == "legs", log.iter().find(|l| l.contains(": fall-back to t = "))) {
            println!("{l}");
            assert!(l.contains("before, on several cards, the ghost cells were not counted"), "{l}");
        }
    }
    println!("F4, F5 run file, {name}: 2 cards{} write the processor's output", if stopped { ", and 2, 3 and the processor in turn," } else { "" });
    std::fs::remove_dir_all(&base).ok();
}

// ---- F5 (section 14): neutrinos ----

fn two_hot_boxes() -> Vec<Vec<(usize, f64, [f64; 3])>> {
    vec![vec![(N, 0.7, CENTRE)], vec![(N, 0.35, CENTRE)]]
}

/// (Converged depths at the start take most of a test's time; these go on changing in every step.)
fn few_sweeps() -> Leakage {
    Leakage { initial_sweeps: 30, ..Default::default() }
}

/// GF23's and GR26's star.
fn leaking(boxes: Vec<Vec<(usize, f64, [f64; 3])>>, fixed: bool, sweeps: usize, steps: usize) -> Case {
    let name = format!("hot star with leakage, {} levels, {}, {sweeps} sweeps", boxes.len(), if fixed { "fixed spacetime and MC" } else { "coupled" });
    Case::new(&name, 0.175, steps, move || hot_leaking_star(&boxes, fixed, Leakage { sweeps, ..few_sweeps() }))
}

/// GF25's and GR27's star.
fn radiating(boxes: Vec<Vec<(usize, f64, [f64; 3])>>, fixed: bool, m1: M1, steps: usize) -> Case {
    let name = format!("hot star with M1, {} levels, {}, {:?}, {:?} radiation", boxes.len(), if fixed { "fixed spacetime and MC" } else { "coupled" }, m1.closure, m1.initial);
    Case::new(&name, 0.175, steps, move || hot_m1_star(&boxes, fixed, m1))
}

/// The hot star with a magnetic field, and M1 or leakage.
fn hot_magnetised(m1: bool) -> FluidTree {
    let boxes = two_hot_boxes();
    let mut f = if m1 { hot_m1_star(&boxes, false, M1 { initial: Initial::Equilibrium, ..Default::default() }) } else { hot_leaking_star(&boxes, false, few_sweeps()) };
    let most = f.fluids.iter().flatten().flat_map(|b| b.q.iter().map(|q| q[4])).fold(0.0, f64::max);
    f.enable_mhd(MhdParams::new(1.5 / 0.175), star_field(most, 4.0)).unwrap();
    f
}

/// Two hot stars with M1 in the boxes of [`merging_stars`].
fn merging_hot_stars() -> FluidTree {
    let boxes: Vec<Vec<(usize, f64, [f64; 3])>> = merging_stars().tree.levels.iter().map(|l| l.iter().map(|b| (b.grid.n(), b.grid.h(), b.origin)).collect()).collect();
    let eos = crate::leakage::tests::leak_eos();
    let tov = Tov::solve_eos(&eos, 0.0, STAR);
    let near = |x: [f64; 3]| [x[0] - 9.0f64.copysign(x[0]), x[1], x[2]];
    let hot = |x: [f64; 3]| {
        let mut q = tov.at(near(x)).1;
        q[4] *= 1.1;
        q
    };
    let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(eos, 1e-10), hot, Z4cParams::default(), 0.1, true).unwrap();
    f.set_ye_with(|_, rho, lt| roemer_core::hydro::neutrinos::model_beta_ye(rho, lt.exp())).unwrap();
    f.enable_m1(M1 { initial: Initial::Equilibrium, ..Default::default() }).unwrap();
    f
}

fn radiating_boxes_that_merge() -> Case {
    Case::following("two hot stars with M1 whose boxes merge", 0.25, 4, Some((1, nearer)), merging_hot_stars)
}

/// What goes to a card comes back: every array of the fluid's state with a value of its own in every place, up and down
/// again without a step, on one card and in blocks on two. So an array that one of the two ways forgets shows itself,
/// also one added later (each is named by [`Kept`]).
#[test]
fn every_array_of_the_state_comes_back() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let mut seen = Vec::new();
    for m1 in [false, true] {
        let kept = FluidPhysics { mhd: true, table: true, leakage: !m1, m1, ..Default::default() }.kept();
        let mut given = hot_magnetised(m1);
        let mut x = 0.0;
        for f in given.fluids.iter_mut().flatten() {
            for &k in &kept {
                for v in f.kept_mut(k) {
                    x += 1.0;
                    *v = 1.0 + x * 1e-9;
                }
            }
        }
        let same = |way: &str, back: &FluidTree| {
            for (a, b) in given.fluids.iter().flatten().zip(back.fluids.iter().flatten()) {
                for &k in &kept {
                    assert!(a.kept(k).iter().zip(b.kept(k)).all(|(a, b)| a.to_bits() == b.to_bits()), "{way}: {k:?} does not come back");
                }
            }
        };
        let mut back = hot_magnetised(m1);
        GpuFluidTree::new(&given).unwrap().download_into(&mut back).unwrap();
        same("one card", &back);
        if let Some(cards) = open(2) {
            back.fluids.iter_mut().flatten().for_each(|f| kept.iter().for_each(|&k| f.kept_mut(k).fill(0.0)));
            BlockedFluidTree::on(&given, cards, about(Some(8), 0), LeftOut::Nothing).unwrap().download_into(&mut back).unwrap();
            same("blocks", &back);
        }
        seen.extend(kept);
    }
    // (all nine were there)
    for k in Kept::of_matter(true, true).into_iter().chain(Kept::of_neutrinos(true, true)) {
        assert!(seen.contains(&k), "{k:?}");
    }
}

/// F5-c: leakage and M1 on two levels, each with a magnetic field: every kernel and every message.
#[test]
fn a_star_with_neutrinos_in_blocks_matches_one_card() {
    if !gpu_available() {
        println!("F5 skipped: no GPU device");
        return;
    }
    for (name, m1) in [("magnetised hot star with leakage", false), ("magnetised hot star with M1", true)] {
        in_a_random_order(&Case::new(name, 0.175, 2, move || hot_magnetised(m1)), 1);
    }
}

/// F5-e: each mistake is noticed.
#[test]
fn mistakes_change_a_star_with_neutrinos() {
    if !gpu_available() {
        println!("F5 skipped: no GPU device");
        return;
    }
    let (leaks, radiates) = (leaking(two_hot_boxes(), false, 2, 1), radiating(two_hot_boxes(), true, M1 { initial: Initial::Equilibrium, ..Default::default() }, 3));
    let mut unnoticed = Vec::new();
    let wrong = [
        (LeftOut::DepthsBetweenSweeps, &leaks),
        (LeftOut::HalfStepRadiation, &radiates),
        (LeftOut::AfterSources, &leaks),
        (LeftOut::RadiationMeans, &radiates),
        (LeftOut::RadiationFaces, &radiates),
        (LeftOut::RadiationPatches, &radiates),
        (LeftOut::LeftPerBlock, &radiates),
    ];
    for (left_out, case) in wrong {
        let Some(found) = case.compared(2, about(Some(8), 2), left_out) else { continue };
        println!("F5 {left_out:?}: {found:?}");
        if found.values == 0 && found.stopped.is_none() {
            unnoticed.push(left_out);
        }
    }
    assert_eq!(unnoticed, [], "not noticed");
}

/// F5-h: a box must not read optical depths that its sibling changes, and a block of level 0 must hold active cells.
#[test]
fn boxes_that_read_each_others_depths_are_refused() {
    let at = |x: f64| BoxAt { join: Default::default(), n: 17, h: 0.5, origin: [x, 0.0, 0.0], parent: 0 };
    let plan = |boxes: Vec<BoxAt>| StarPlan::new(boxes, halo(3), &about(None, 0), &[1.0; 2]);
    let (apart, over) = (plan(vec![at(-6.0), at(6.0)]), plan(vec![at(-2.0), at(1.0)]));
    let offs = |x: [usize; 2]| x.map(|i| [i, 8, 8]);
    // (a parent of 49 points: the first cell of a box 8 cells wide round x is 24 + x - 4)
    apart.check_depths(&offs([14, 26]), 4).unwrap();
    // side by side, sharing a face
    plan(vec![at(-4.0), at(4.0)]).check_depths(&offs([16, 24]), 4).unwrap();
    assert!(over.check_depths(&offs([18, 21]), 4).unwrap_err().contains("reads optical depths that its sibling"));
    // (a block has at least MIN_POINTS points per side, so only more ghost layers than there are can fail)
    let level = StarPlan::new(vec![BoxAt { join: Default::default(), n: 25, h: 1.0, origin: CENTRE, parent: 0 }], halo(3), &about(Some(8), 0), &[1.0; 2]);
    level.check_outflow(4).unwrap();
    assert!(level.check_outflow(8).unwrap_err().contains("neutrinos need larger blocks"));
}

/// F5-f: leakage; and M1 in two steps without a field.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn a_run_file_with_neutrinos_on_several_cards_writes_the_processors_output() {
    let series = ["fluid", "neutrinos"];
    run_file_with_neutrinos("leakage", "initial_sweeps = 30\n", "", 1.25, &series, true);
    run_file_with_neutrinos("m1", "", "", 0.5, &series, false);
}

/// The run file of a hot star up to `t_end`, with these `keys` of the neutrinos and more of the fluid.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn run_file_with_neutrinos(scheme: &str, keys: &str, fluid: &str, t_end: f64, series: &[&str], stopped: bool) {
    let dir = std::env::temp_dir().join(format!("nr_cards_neutrinos_{scheme}_{t_end}_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let table = dir.join("table.h5");
    crate::leakage::tests::leak_table().write_stellarcollapse(&table, 0.0).unwrap();
    let observe = series.iter().map(|k| format!("[[observe]]\nkind = \"{k}\"\nevery = 0.25\n")).collect::<String>();
    let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 25\nlevels = 2\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\npressure_factor = 1.1\n[gauge]\neta = 2.0\n[evolution]\nt_end = {t_end:?}\n[evolution.damping]\nkappa1 = 0.02\n{fluid}[fluid.atmosphere]\nrho_atm = 1e-10\n[fluid.eos]\nkind = \"tabulated\"\ntable = \"{}\"\ncold_temperature_mev = 0.001\natm_temperature_mev = 0.001\n[neutrinos]\nscheme = \"{scheme}\"\n{keys}{observe}", table.display());
    run_on_cards_and_processor(&format!("{scheme}_{t_end}"), &text, series, stopped);
    std::fs::remove_dir_all(&dir).ok();
}

#[cfg(all(feature = "emulate", not(feature = "hip")))]
mod work;

mod before_a_merge;
mod cost;
mod uneven;

// ---- section 19: two computers ----

/// T2-a, a part: every kind of physics on 1 + 1 cards, or on three with small blocks.
pub(in crate::multi) fn on_two_computers(k: usize) {
    let warm = M1 { initial: Initial::Equilibrium, ..Default::default() };
    let best = scheme(Reconstruction::WenoZ, Riemann::Hllc, true);
    let (options, how) = if k == 2 { (about(None, 0), "the chosen cuts") } else { (about(Some(8), 2), "blocks of about 8, scattered") };
    if k > 2 {
        [two_boxes(2), magnetised_electrons(), to_fourth(two_boxes(2))].iter().for_each(|c| c.matches(k, options, how));
        return;
    }
    for c in [boosted(best, true, 2), two_boxes(2), crossing(true), with_table(Prolongation::Mc), magnetised_star(2), leaking(two_hot_boxes(), false, 2, 2), radiating(two_hot_boxes(), false, warm, 2), boxes_that_merge(), to_fourth(magnetised_star(2))] {
        c.matches(k, options, how);
    }
}

/// T2-a: stars with neutrinos whose boxes merge, on three cards of two computers.
pub(in crate::multi) fn neutrinos_and_boxes_that_merge() {
    radiating_boxes_that_merge().matches(3, about(Some(8), 2), "blocks of about 8, scattered");
}

/// T2-a, whole.
pub(in crate::multi) fn whole_matrix() {
    before_a_merge::everything();
}

/// T2-i.
pub(in crate::multi) fn failures() {
    a_failed_recovery_is_named_as_on_one_card();
    a_failure_in_the_first_box_is_named_before_an_earlier_one_in_its_sibling();
    a_magnetised_failure_is_named_as_on_one_card();
    the_failure_ring_is_as_on_one_card();
}

/// T2-b (2) and (3), and T2-c: each of these must change values.
pub(in crate::multi) fn mistakes_on_two_computers() {
    let noticed = |c: Case, all: &[LeftOut]| {
        for &left_out in all {
            let Some(found) = c.compared(2, about(None, 0), left_out) else { return };
            println!("{} on two computers, {left_out:?}: {} values differ, {:?}", c.name, found.values, found.stopped);
            assert!(found.values > 0 || found.stopped.is_some(), "{left_out:?} is not noticed");
        }
    };
    noticed(crossing(true), &[LeftOut::FaceSums, LeftOut::Told(Number::Gamma)]);
    if EMULATED {
        noticed(two_boxes(2), &[LeftOut::PackEvent, LeftOut::Arrival]);
    }
    noticed(magnetised_star(2), &[LeftOut::Told(Number::Xi)]);
    noticed(leaking(two_hot_boxes(), false, 2, 2), &[LeftOut::Told(Number::Rates)]);
    // (a sphere that both computers have half of)
    let excised = Case::new("excised star", 0.1, 1, || {
        let mut f = still_tree();
        f.set_excision(2.0, 2.0, CENTRE);
        f
    });
    assert!(excised.after[0].excised());
    noticed(excised, &[LeftOut::Told(Number::Excision)]);
}

/// A star of the kinds whose memory and traffic are counted, and what `roemer check` knows of it.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
pub(in crate::multi) fn known(ft: &FluidTree) -> (Vec<Vec<BoxAt>>, Physics) {
    let f = &ft.fluids[0][0];
    let run = Physics { ghost: f.ghost(), table: crate::eos::table_of(&f.eos).map(<[f64]>::len), fixed: ft.cowling, field: ft.mhd(), leakage: ft.leakage.is_some(), m1: ft.m1.is_some(), coupling: f.coupling, reflux: true, newrad: ft.tree.levels[0][0].grid.radpower().is_some() };
    (ft.tree.levels.iter().map(|l| l.iter().map(|b| BoxAt { join: Default::default(), n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect()).collect(), run)
}

impl BlockedFluidTree {
    /// What `roemer check` says of this run of `ft`.
    #[cfg(all(feature = "emulate", not(feature = "hip")))]
    pub(in crate::multi) fn estimate(&self, ft: &FluidTree) -> Shares {
        let (levels, run) = known(ft);
        shares(&levels, run, &self.options, self.planned_with()).unwrap()
    }

    /// Bytes both ways, in a step of two cards on two computers, of the order and of what the cards report.
    #[cfg(all(feature = "emulate", not(feature = "hip")))]
    pub(in crate::multi) fn report_bytes(&self) -> usize {
        let (header, message) = (32, |values: usize| 8 * values + 32 * values.div_ceil(super::super::link::SLICE));
        let mut all = header + 16 + 2 * header;
        for (l, level) in self.levels.iter().enumerate() {
            let flags = FLAGS * RECOVERIES * level.plan.points.boxes.len();
            let closings = if l + 1 < self.levels.len() { 2 } else { 1 };
            let outer = if l == 0 { STATES * self.outer_at[1].len() } else { 0 };
            // (with a magnetic field no rows)
            assert!(self.problem.field.is_some());
            all += (1 << l) * (message(flags) * (2 * closings - 1) + message(flags + outer));
        }
        if self.problem.m1.is_some() {
            all += message(RADIATION * self.outer_at[1].len());
        }
        all + message(2)
    }
}

/// The numbers of a star, without a table.
pub(in crate::multi) fn one_star_problem() -> Problem {
    Problem::of(&still_tree())
}

/// The states of [`memory_is_as_estimated`].
#[cfg(all(feature = "emulate", not(feature = "hip")))]
pub(in crate::multi) fn of_every_physics() -> Vec<(&'static str, FluidTree)> {
    let tov = Tov::solve(100.0, 2.0, STAR);
    let boxes = [vec![(33, 1.0, CENTRE)], vec![(25, 0.5, [-6.0, 0.0, 0.0]), (17, 0.5, [6.0, 1.0, 0.0])]];
    let wide = gamma2().with_scheme(scheme(Reconstruction::WenoZ, Riemann::Hllc, true));
    let plain = |fixed: bool, options: FluidOptions| {
        let mut t = tree(&boxes, |x| tov.at(x).0);
        t.levels[0][0].grid.set_radpower(Some(1.0));
        FluidTree::new(t, options, |x| tov.at(x).1, Z4cParams::default(), 0.1, fixed).unwrap()
    };
    vec![("coupled, WENO-Z", plain(false, wide)), ("fixed spacetime", plain(true, gamma2())), ("with a table", hot_star(&[vec![(N, 0.7, CENTRE)], vec![(33, 0.35, CENTRE)]], Prolongation::Mc)), ("magnetised", (magnetised_star(0).start)()), ("leakage", hot_leaking_star(&two_hot_boxes(), false, few_sweeps())), ("coupled to fourth order", crate::fluid_tree::coupling_tests::to_fourth(plain(false, wide))), ("magnetised, M1", hot_magnetised(true))]
}

/// A star in one box of `n` points per side, with MC.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
pub(in crate::multi) fn one_star(n: usize) -> FluidTree {
    let tov = Tov::solve(100.0, 2.0, STAR);
    FluidTree::new(tree(&[vec![(n, 24.0 / (n - 1) as f64, CENTRE)]], |x| tov.at(x).0), gamma2(), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap()
}

#[cfg(all(feature = "emulate", not(feature = "hip")))]
pub(in crate::multi) fn in_blocks(ft: &FluidTree, k: usize) -> BlockedFluidTree {
    BlockedFluidTree::on(ft, open(k).unwrap(), about(None, 0), LeftOut::Nothing).unwrap()
}

/// Every number of the matter arrives as it was sent.
#[test]
fn a_problem_arrives_as_it_was_sent() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    for ft in [still_tree(), (magnetised_star(0).start)(), hot_magnetised(true), hot_leaking_star(&two_hot_boxes(), false, few_sweeps()), crate::fluid_tree::coupling_tests::to_fourth(still_tree())] {
        let (sent, mut w) = (Problem::of(&ft), pair::Writer::default());
        sent.write(&mut w);
        let bytes = w.bytes();
        let arrived = Problem::read(&mut pair::Reader::new(&bytes), sent.equations).unwrap();
        assert_eq!(arrived, sent);
        assert!(Problem::read(&mut pair::Reader::new(&bytes[..bytes.len() - 8]), sent.equations).is_err());
    }
}

/// T2-l: cuts by the cards' speeds only where they are worth it and fit.
#[test]
fn faster_cards_get_more_of_a_star() {
    let same = |a: &StarPlan, b: &StarPlan| a.spots() == b.spots();
    let (new, even) = (|n: usize, s: &[f64]| StarPlan::new(vec![one_box(n)], halo(3), &Options::default(), s), |n: usize, s: &[f64]| StarPlan::even(vec![one_box(n)], halo(3), &Options::default(), s));
    for n in [97, 129, 193] {
        for k in 1..=8 {
            for speeds in [vec![1.0; k], (0..k).map(|c| 1.0 - 0.05 * (c % 2) as f64).collect::<Vec<f64>>()] {
                assert!(same(&new(n, &speeds), &even(n, &speeds)), "{n}, {speeds:?}");
            }
        }
    }
    for speeds in [[2.0, 1.0], [1.0, 2.0]] {
        let p = new(129, &speeds);
        p.check().unwrap();
        let longest = p.spots().iter().map(|s| s.own.points() as f64 / speeds[s.card]).fold(0.0, f64::max);
        println!("T2-l speeds {speeds:?}: {:?}, {:.3} of the ideal", p.spots().iter().map(|s| s.own.size()[0]).collect::<Vec<_>>(), longest / (129f64.powi(3) / 3.0));
        assert!(longest <= 1.05 * 129f64.powi(3) / 3.0);
    }
    // where the larger share does not fit, the even one is taken
    let (levels, run) = (vec![vec![one_box(129)]], Physics { ghost: 2, table: None, fixed: false, field: false, leakage: false, m1: false, coupling: Coupling::Mean, reflux: true, newrad: false });
    let of = |free: f64| {
        let mut m = Machine::of_speeds(&[2.0, 1.0]);
        m.cards.iter_mut().for_each(|c| c.values[0].value = free);
        shares(&levels, run, &Options::default(), &m).unwrap().cards
    };
    let (by_speed, alike) = (of(1000.0), shares(&levels, run, &Options::default(), &Machine::of_speeds(&[1.0; 2])).unwrap().cards);
    let least = *alike.iter().max().unwrap();
    println!("T2-l by speed {by_speed:?} bytes, alike {alike:?}");
    assert!(by_speed[0] > least && by_speed[1] > 0);
    assert_eq!(of(1.02 * least as f64 / 0.97 / 1e9), alike);
}

/// The same with unequal cards, given: 0 values differ, and the faster one has the larger block.
pub(in crate::multi) fn on_unequal_cards() {
    let c = two_boxes(2);
    let mut state = (c.start)();
    let mut set = Machine::of_saved(Z4C_FIELDS, 2).as_set();
    set.cards[1].values[2] = set.cards[0].values[2].map(|v| 2.0 * v);
    let (own, socket) = pair::tests::share(2);
    let cards: Vec<Gpu> = open(own).unwrap();
    let link = socket.map(|s| pair::tests::greeted(s, &cards[0]).unwrap());
    let mut b = BlockedFluidTree::with_shares(&state, cards, Options::default(), Some(Layer::new("the test", set)), link, LeftOut::Nothing, 0.0).unwrap();
    let points: Vec<usize> = b.levels[0].plan.spots().iter().map(|s| s.own.points()).collect();
    println!("T2-l two unequal computers: blocks of {points:?} points on level 1");
    assert!(points[0] > points[1] && points[1] > 0);
    for one in &c.after {
        b.step(c.dt).unwrap();
        b.download_into(&mut state).unwrap();
        assert_eq!(differing(one, &state).0, 0);
    }
}

// ---- the coupling of points and cells to fourth order (criteria C1, C4 and C5 of verification/star-balance/fourth-order-metric/PLAN_0.18.md) ----

/// The case with that coupling.
fn to_fourth(c: Case) -> Case {
    let Case { name, start, dt, follow, after } = c;
    Case::following(&format!("{name}, coupled to fourth order"), dt, after.len(), follow, move || crate::fluid_tree::coupling_tests::to_fourth(start()))
}

#[test]
fn stars_coupled_to_fourth_order_are_as_on_one_card() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let c = to_fourth(boosted(scheme(Reconstruction::WenoZ, Riemann::Hllc, true), true, 2));
    c.matches(1, about(Some(8), 0), "blocks of about 8");
    c.matches(2, about(None, 0), "the chosen cuts");
    c.matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    in_a_random_order(&c, 1);
    for how in [Reconstruction::Mp5, Reconstruction::Ppm] {
        to_fourth(boosted(scheme(how, Riemann::Hlle, false), false, 1)).matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    }
    for c in [refined(Prolongation::Mc, false, 2), refined(Prolongation::Mc, true, 2), two_boxes(2), falling_back()] {
        to_fourth(c).matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    }
}

#[test]
fn moving_boxes_coupled_to_fourth_order_are_as_on_one_card() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    to_fourth(boxes_that_merge()).matches(3, about(Some(8), 2), "blocks of about 8, scattered");
}

#[test]
fn magnetised_stars_coupled_to_fourth_order_are_as_on_one_card() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    for c in [magnetised_star(2), strongly_magnetised(true), magnetised_falling_back()] {
        to_fourth(c).matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    }
}

#[test]
fn hot_stars_coupled_to_fourth_order_are_as_on_one_card() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    for (name, m1) in [("magnetised hot star with leakage", false), ("magnetised hot star with M1", true)] {
        to_fourth(Case::new(name, 0.175, 2, move || hot_magnetised(m1))).matches(3, about(Some(8), 2), "blocks of about 8, scattered");
    }
}

/// Each mistake in what the coupling to fourth order adds is noticed.
#[test]
fn mistakes_change_a_star_coupled_to_fourth_order() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    let (star, field) = (to_fourth(two_boxes(1)), to_fourth(magnetised_star(1)));
    let radiates = to_fourth(radiating(two_hot_boxes(), false, M1 { initial: Initial::Equilibrium, ..Default::default() }, 1));
    let mut unnoticed = Vec::new();
    let wrong = [
        (LeftOut::CouplingLayer { above: false }, &star),
        (LeftOut::CouplingLayer { above: true }, &star),
        (LeftOut::CouplingShift, &field),
        (LeftOut::CouplingChi, &radiates),
    ];
    for (left_out, case) in wrong {
        let Some(found) = case.compared(2, about(Some(8), 2), left_out) else { continue };
        println!("{left_out:?}: {found:?}");
        if found.values == 0 && found.stopped.is_none() {
            unnoticed.push(left_out);
        }
    }
    assert_eq!(unnoticed, [], "not noticed");
}

/// Without the coupling to fourth order a block stores and receives what it did before there was one: 3 layers of points below, 3 or 4
/// above, the cells between; every cell and point of them once, those above the third layer apart. With it, one layer more on each side, and
/// the same cells travel.
#[test]
fn only_the_coupling_to_fourth_order_widens_the_halo() {
    type Places = Vec<(usize, [usize; 3])>;
    for above in [3, 4] {
        for (cards, points) in [(1, None), (2, None), (3, Some(8)), (4, Some(12))] {
            let boxes = || vec![one_box(33), BoxAt { origin: [40.0, 0.0, 0.0], ..one_box(25) }];
            let plan = |coupling| StarPlan::new(boxes(), (Halo::from(above), coupling), &about(points, 2), &vec![1.0; cards]);
            let (means, fourth) = (plan(Coupling::Mean), plan(Coupling::FourthOrder));
            let at = |p: &StarPlan, copies: Vec<Copy>, of_cells: bool| -> Places {
                let mut v: Places = copies.iter().map(|c| (c.to, if of_cells { cells(&p.spots()[c.to].stored).point(c.to_at) } else { p.spots()[c.to].stored.point(c.to_at) })).collect();
                v.sort();
                v
            };
            let (mut near, mut far, mut of_cells) = (Places::new(), Places::new(), Places::new());
            for (b, s) in means.spots().iter().enumerate() {
                let n = boxes()[s.bx].n;
                let was = Brick { lo: s.own.lo.map(|v| v.saturating_sub(3)), hi: s.own.hi.map(|v| (v + above).min(n)) };
                assert_eq!(s.stored, was);
                let wider = Brick { lo: s.own.lo.map(|v| v.saturating_sub(4)), hi: s.own.hi.map(|v| (v + above + 1).min(n)) };
                assert_eq!((fourth.spots()[b].own, fourth.spots()[b].stored), (s.own, wider));
                for i in was.iter().filter(|&i| !s.own.contains(i)) {
                    if (0..3).any(|a| i[a] >= s.own.hi[a] + 3) { far.push((b, i)) } else { near.push((b, i)) }
                }
                of_cells.extend(cells(&was).iter().filter(|&i| !s.own.contains(i)).map(|i| (b, i)));
            }
            for v in [&mut near, &mut far, &mut of_cells] {
                v.sort();
            }
            assert_eq!((at(&means, means.halo_points(false), false), at(&means, means.halo_points(true), false), at(&means, means.halo_cells(), true)), (near.clone(), far.clone(), of_cells.clone()));
            assert_eq!(at(&means, means.far_corners(), false), far);
            assert_eq!((at(&fourth, fourth.halo_points(false), false), at(&fourth, fourth.far_corners(), false), at(&fourth, fourth.halo_cells(), true)), (near, far, of_cells));
        }
    }
}
