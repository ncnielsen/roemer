//! `plan_stars_many_gpus.md`, section 10 (F1): a star on one level in blocks on several cards is identical, in every bit, to one
//! card and to the processor, and each mistake named there is noticed. (In emulation, as `multi::tests`.)

use super::super::tests::{assignments, in_order, open, ASSIGNMENTS};
use super::*;
use crate::fluid_tree::tests::{assert_equal, differing, tree};
use crate::fluid_tree::GpuFluidTree;
use crate::gpu_available;
use numerical_relativity::hydro::eos::GammaLaw;
use numerical_relativity::hydro::fluid3d::{Atmosphere, Tov};
use numerical_relativity::hydro::fluid_budget::{scenario, Path};
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
use numerical_relativity::hydro::fluid_tree::stars::MovingStar;
use numerical_relativity::spacetime::z4c::{Shift, Z4cParams};

const EMULATED: bool = cfg!(all(feature = "emulate", not(feature = "hip")));
const N: usize = 25;
const CENTRE: [f64; 3] = [0.0; 3];

/// A star: how it starts, its step, and the one card's state after every step (equal to the processor's).
struct Case {
    name: String,
    start: Box<dyn Fn() -> FluidTree>,
    dt: f64,
    after: Vec<FluidTree>,
}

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

impl Case {
    fn new(name: &str, dt: f64, steps: usize, start: impl Fn() -> FluidTree + 'static) -> Self {
        let mut cpu = start();
        let mut one = GpuFluidTree::new(&cpu).unwrap();
        let after = (0..steps).map(|step| {
            cpu.step(dt).unwrap();
            one.step(dt).unwrap();
            let mut state = start();
            assert_equal(&format!("{name}, step {step}"), &cpu, &one, &mut state);
            assert_eq!(state.budget.to_text(), cpu.budget.to_text(), "{name}, step {step}: one card and the processor");
            assert!(cpu.fluids[0][0].u.iter().flatten().chain(cpu.tree.levels[0][0].grid.raw()).all(|v| v.is_finite()), "{name}: the reference blew up");
            state
        });
        Self { name: name.into(), after: after.collect(), start: Box::new(start), dt }
    }

    /// The case in blocks on `k` cards; None without the cards.
    fn compared(&self, k: usize, options: Options, left_out: LeftOut) -> Option<Outcome> {
        let mut state = (self.start)();
        let mut b = BlockedFluidTree::on(&state, open(k)?, options, left_out).unwrap();
        let mut found = Outcome::default();
        for (step, one) in self.after.iter().enumerate() {
            if let Err(e) = b.step(self.dt) {
                found.stopped = Some(e.to_string());
                break;
            }
            b.download_into(&mut state).unwrap();
            found.values += differing(one, &state).0;
            let f = &state.fluids[0][0];
            found.nan += state.tree.levels[0][0].grid.raw().iter().chain(f.u.iter().chain(&f.q).flatten()).filter(|v| v.is_nan()).count();
            let reported = |f: &FluidTree| format!("{} {} {} {}", f.budget.to_text(), f.covered_resets(), f.strong_field_resets(), f.excised());
            if reported(one) != reported(&state) {
                found.counts.get_or_insert(format!("step {step}: {} / {}", one.budget.summary(), state.budget.summary()));
            }
        }
        Some(found)
    }

    fn matches(&self, k: usize, options: Options, how: &str) {
        if let Some(found) = self.compared(k, options, LeftOut::Nothing) {
            println!("F1 {}: {k} cards, {how}: {} values differ over {} steps, budget and counts {}", self.name, found.values, self.after.len(), if found.counts.is_none() { "identical" } else { "DIFFER" });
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
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    Case::new("TOV star, MC", 0.25, steps, move || {
        FluidTree::new(tree(&[vec![(N, 1.0, CENTRE)]], |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap()
    })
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
    for seed in 1..=5 {
        in_order(Some(seed));
        c.matches(3, about(Some(8), 2), &format!("blocks of about 8, scattered, random order {seed}"));
    }
    in_order(None);
    for how in [Reconstruction::Mp5, Reconstruction::Ppm] {
        boosted(scheme(how, Riemann::Hlle, false), false, 2).matches(2, about(Some(12), 2), "blocks of about 12, scattered");
    }
}

/// F1-b, the whole matrix.
#[test]
#[ignore = "some minutes in emulation; run it before a merge"]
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
            let e = BlockedFluidTree::new(&start(), cards, options).unwrap().step(0.25).unwrap_err().to_string();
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

/// F1-g: the plan of the blocks, point by point.
#[test]
fn a_star_is_cut_along_x_and_y_at_even_points() {
    for (n, above) in [(25, 3), (25, 4), (33, 4), (97, 4), (98, 3), (17, 4)] {
        for (cards, block_points) in [(1, None), (2, None), (3, None), (4, None), (6, None), (8, None), (2, Some(8)), (3, Some(12)), (2, Some(200))] {
            let p = StarPlan::new(n, above, &about(block_points, 0), &vec![1.0; cards]);
            let owned: usize = p.spots.iter().map(|s| s.own.points()).sum();
            assert_eq!(owned, n.pow(3));
            for s in &p.spots {
                assert!(s.own.lo.iter().all(|v| v % 2 == 0) && s.own.size().iter().all(|v| *v >= super::super::cuts::MIN_POINTS), "{s:?}");
                assert_eq!((s.own.lo[2], s.own.hi[2]), (0, n));
            }
            let of = |copies: Vec<Copy>, stored: &dyn Fn(&Spot) -> Brick, side: usize| {
                let mut seen: Vec<Vec<bool>> = p.spots.iter().map(|s| stored(s).iter().map(|i| s.own.contains(i)).collect()).collect();
                for c in copies {
                    let (from, to) = (&p.spots[c.from], &p.spots[c.to]);
                    let i = stored(to).at(c.to_at);
                    assert_eq!((stored(from).at(c.at), from.own.contains(i)), (i, true));
                    assert!(i.iter().all(|v| *v < side));
                    assert!(!std::mem::replace(&mut seen[c.to][c.to_at], true), "a value comes twice");
                }
                assert!(seen.iter().flatten().all(|v| *v), "a value does not come");
            };
            of([p.points(false), p.points(true)].concat(), &|s| s.stored, n);
            of(p.cells(), &|s| cells(&s.stored), n - 1);
        }
    }
    let blocks = |cards| StarPlan::new(193, 4, &Options::default(), &vec![1.0; cards]).spots.len();
    assert_eq!([1, 2, 3, 4, 6, 7, 8].map(blocks), [1, 2, 3, 4, 6, 7, 8]);
}

/// What does not run in blocks yet is refused by name.
#[test]
fn a_star_that_cannot_run_in_blocks_is_refused() {
    let Some(cards) = gpu_available().then(|| open(1)).flatten() else { return };
    let two_levels = scenario::tree(false);
    let e = BlockedFluidTree::new(&two_levels, cards, Options::default()).err().unwrap();
    assert!(e.contains("more than one level"), "{e}");
}
