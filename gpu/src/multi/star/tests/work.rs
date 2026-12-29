//! F6 (section 15): how uneven the work inside a star is, counted.

use super::super::memory::bytes_of;
use super::super::plan::{cells, Matter, StarPlan};
use super::*;
use crate::emulate::work::{self, Launch, CLOSURE, KINDS, NEWTON, RECOVERY};
use crate::multi::cuts::Brick;

/// One step's launches with counts, box by box.
struct Counted {
    name: String,
    boxes: Vec<Vec<BoxAt>>,
    /// Per box: the launches, and the cells with matter.
    launches: Vec<Vec<Vec<Launch>>>,
    matter: Vec<Vec<Vec<bool>>>,
}

/// The counts of a launch with one thread per ghost cell (in the order of memory, `band.cu`) by the box's cells.
fn by_cell(launch: Launch, nc: usize, ghost: usize) -> Launch {
    assert_eq!(launch.counts.len().div_ceil(256), crate::refine::band_points([nc; 3], ghost).div_ceil(256), "{}: threads that are not ghost cells", launch.kernel);
    let inside = |v: usize| (ghost..nc - ghost).contains(&v);
    let mut counts = vec![[0; KINDS]; nc.pow(3)];
    let ghosts = (0..counts.len()).filter(|p| ![p / (nc * nc), p / nc % nc, p % nc].into_iter().all(inside));
    ghosts.zip(&launch.counts).for_each(|(p, count)| counts[p] = *count);
    Launch { counts, ..launch }
}

/// Count a step from `start`; the state after it must be that without counts.
fn counted(name: &str, start: &FluidTree, dt: f64, copy: impl Fn() -> FluidTree) -> Counted {
    let run = |count: bool| {
        work::count(count);
        let mut one = GpuFluidTree::new(start).unwrap();
        work::count(false);
        work::taken();
        one.step(dt).unwrap();
        let mut after = copy();
        one.download_into(&mut after).unwrap();
        (after, work::taken())
    };
    let ((after, launches), (plain, none)) = (run(true), run(false));
    assert!(none.is_empty(), "counts without counters");
    assert_eq!(differing(&after, &plain).0, 0, "{name}: counting changed a value");
    let boxes: Vec<Vec<BoxAt>> = start.tree.levels.iter().map(|l| l.iter().map(|b| BoxAt { join: Default::default(), n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect()).collect();
    let mut found: Vec<Vec<Vec<Launch>>> = boxes.iter().map(|l| l.iter().map(|_| Vec::new()).collect()).collect();
    let mut here = None;
    let mut launches = launches.into_iter().peekable();
    while let Some(launch) = launches.next() {
        // (the first closure of M1's step comes just before the coefficients)
        let numbers = match launches.peek() {
            Some(next) if launch.kernel == "m1_closures" && next.kernel == "m1_coef" => &next.numbers,
            _ => &launch.numbers,
        };
        // these are given the box's spacing and place: what follows is of the same box
        let placed = ["fc_to_prim", "fc_update_prim", "fc_ghost_check", "mh_to_prim_cells", "mh_update_prim", "mh_ghost_check", "m1_coef"];
        if let [h, x, y, z, ..] = numbers[..] && (placed.contains(&launch.kernel.as_str()) || launch.kernel == "m1_closures") {
            let far = |b: &BoxAt| [x, y, z].iter().zip(b.origin).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
            here = boxes.iter().enumerate().flat_map(|(l, bs)| bs.iter().enumerate().map(move |(i, b)| (l, i, b))).filter(|b| b.2.h == h).min_by(|a, b| far(a.2).total_cmp(&far(b.2))).map(|b| (b.0, b.1));
        }
        if launch.counts.iter().flatten().any(|c| *c > 0) {
            let (l, i) = here.expect("a box");
            let nc = boxes[l][i].n - 1;
            let launch = if launch.kernel.ends_with("_ghost_check") { by_cell(launch, nc, start.fluids[l][i].ghost()) } else { launch };
            assert_eq!(launch.counts.len().div_ceil(256), nc.pow(3).div_ceil(256), "{}: threads that are not cells", launch.kernel);
            found[l][i].push(launch);
        }
    }
    let above = |f: &roemer_core::hydro::fluid_cells::CellFluid, p: usize| f.q[p][0] > 1.000001 * f.rho_atm;
    let matter = after.fluids.iter().map(|l| l.iter().map(|f| (0..f.nc.pow(3)).map(|p| above(f, p)).collect()).collect()).collect();
    Counted { name: name.into(), boxes, launches: found, matter }
}

/// Of a block: its points, its cells with matter, and of each kind of loop the sum over its cells and that over groups of 32
/// neighbouring threads, each as long as its slowest.
#[derive(Clone, Copy, Default)]
struct Work {
    points: f64,
    matter: f64,
    kinds: [[f64; 2]; 3],
}

/// The recovery, the closure and M1's solve.
const LOOPS: [&str; 3] = ["recovery", "closure", "M1's solve"];

impl Counted {
    fn block(&self, l: usize, i: usize, own: &Brick, stored: &Brick) -> Work {
        let nc = self.boxes[l][i].n - 1;
        let at = |c: [usize; 3]| (c[0] * nc + c[1]) * nc + c[2];
        let own_cells = own.common(&Brick { lo: [0; 3], hi: [nc; 3] });
        let mut w = Work { points: own.points() as f64, matter: own_cells.iter().filter(|c| self.matter[l][i][at(*c)]).count() as f64, ..Work::default() };
        let stored = cells(stored);
        let near = |c: [usize; 3], by: usize| (0..3).all(|a| c[a] + by >= own.lo[a] && c[a] < own.hi[a] + by);
        for launch in &self.launches[l][i] {
            // the halo's cells are recovered too, and the closure is needed one cell around
            let each = |count: &[u16; KINDS], c: [usize; 3]| -> [usize; 3] {
                let of = |by: usize, n: u16| if near(c, by) { n as usize } else { 0 };
                [RECOVERY.iter().map(|k| of(9, count[*k])).sum(), of(1, count[CLOSURE]), of(0, count[NEWTON])]
            };
            let (mut most, mut n) = ([0; 3], 0);
            let mut group = |most: &mut [usize; 3]| {
                (0..3).for_each(|k| w.kinds[k][1] += 32.0 * most[k] as f64);
                *most = [0; 3];
            };
            let mut sums = [0usize; 3];
            for c in stored.iter() {
                let counts = each(&launch.counts[at(c)], c);
                (0..3).for_each(|k| (sums[k], most[k]) = (sums[k] + counts[k], most[k].max(counts[k])));
                n += 1;
                if n % 32 == 0 {
                    group(&mut most);
                }
            }
            group(&mut most);
            (0..3).for_each(|k| w.kinds[k][0] += sums[k] as f64);
        }
        w
    }

    /// The blocks of every level: their cards and their work.
    fn blocks(&self, plans: &[StarPlan]) -> Vec<Vec<(usize, Work)>> {
        plans.iter().enumerate().map(|(l, p)| p.spots().iter().map(|s| (s.card, self.block(l, s.bx, &s.own, &s.stored))).collect()).collect()
    }

    /// The plans with shares that follow the matter, a cell of which is `extra` points of work.
    fn plans(&self, k: usize, points: Option<usize>, extra: f64) -> Vec<StarPlan> {
        let level = |(b, m): (&Vec<BoxAt>, &Vec<Vec<bool>>)| {
            StarPlan::following(b.clone(), halo(Halo::of(2)), &about(points, 0), &vec![1.0; k], super::super::plan::Shared::BySpeed, &Matter { extra, cells: m.clone() })
        };
        self.boxes.iter().zip(&self.matter).map(level).collect()
    }
}

/// How much longer the busiest cards take than cards that share evenly; the levels, finer ones with twice as many steps, follow each
/// other.
fn excess(blocks: &[Vec<(usize, Work)>], k: usize, of: impl Fn(&Work) -> f64) -> f64 {
    let (mut busiest, mut even) = (0.0, 0.0);
    for (l, level) in blocks.iter().enumerate() {
        let mut cards = vec![0.0; k];
        level.iter().for_each(|(c, w)| cards[*c] += of(w));
        busiest += (1 << l) as f64 * cards.iter().copied().fold(0.0, f64::max);
        even += (1 << l) as f64 * cards.iter().sum::<f64>() / k as f64;
    }
    if even > 0.0 { busiest / even - 1.0 } else { 0.0 }
}

const RATIOS: [f64; 4] = [0.5, 1.0, 2.0, 4.0];

fn table(c: &Counted) {
    for (l, b) in c.boxes.iter().enumerate() {
        for (i, b) in b.iter().enumerate() {
            let all = Brick { lo: [0; 3], hi: [b.n; 3] };
            let w = c.block(l, i, &all, &all);
            let per: Vec<String> = LOOPS.iter().zip(w.kinds).map(|(n, [sum, groups])| format!("{n} {:.2} ({:.2})", sum / w.points, groups / w.points)).collect();
            println!("F6 {}, level {l}, box {i}: {}³ points, {:.1} % with matter; rounds per point and step (in groups of 32): {}", c.name, b.n, 100.0 * w.matter / w.points, per.join(", "));
        }
    }
    for k in 2..=4 {
        for points in [None, Some(8)] {
            let blocks = c.blocks(&c.plans(k, points, 0.0));
            let percent = |of: &dyn Fn(&Work) -> f64| format!("{:.0}", 100.0 * excess(&blocks, k, of));
            let loops: Vec<String> = (0..3).map(|n| percent(&|w: &Work| w.kinds[n][1])).collect();
            let work: Vec<String> = RATIOS.iter().map(|r| percent(&|w: &Work| w.points + r * w.matter)).collect();
            println!("F6 {}, {k} cards, {}: excess in % of points {}, matter {}, {} {}, work at r = 0.5, 1, 2, 4: {}", c.name, if points.is_none() { "chosen cuts" } else { "blocks of about 8" }, percent(&|w: &Work| w.points), percent(&|w: &Work| w.matter), LOOPS.join("/"), loops.join("/"), work.join(", "));
            for extra in [1.0, 4.0] {
                let of = |w: &Work| w.points + extra * w.matter;
                let (before, after) = (excess(&blocks, k, of), excess(&c.blocks(&c.plans(k, points, extra)), k, of));
                let pass = after <= (0.5 * before).max(0.1);
                println!("F6-c {}, {k} cards, {}, r = {extra}: excess {:.0} % by points, {:.0} % by work{}", c.name, if points.is_none() { "chosen cuts" } else { "blocks of about 8" }, 100.0 * before, 100.0 * after, if pass { "" } else { ": missed" });
                // (too few blocks on some level cannot be shared evenly)
                let few = blocks.iter().any(|level| level.len() < 3 * k);
                assert!(after <= before + 1e-12 && (pass || few));
            }
        }
    }
}

/// F6-a, and F6-b and F6-c without neutrinos.
#[test]
fn the_uneven_work_of_a_star_is_counted() {
    let large = || {
        let tov = Tov::solve(100.0, 2.0, STAR);
        FluidTree::new(tree(&[vec![(65, 0.5, CENTRE)]], |x| tov.at(x).0), gamma2(), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap()
    };
    let c = counted("star on 65³", &large(), 0.125, large);
    // the recovery goes round exactly where there is matter: the last one of the step, the cells that the box evolves
    let last = c.launches[0][0].iter().rev().find(|l| l.kernel == "fc_update_prim").expect("a recovery");
    let (nc, g) = (64, 4);
    let evolved = |p: &usize| [p / (nc * nc), p / nc % nc, p % nc].iter().all(|v| (g..nc - g).contains(v));
    let counted_cells = (0..nc * nc * nc).filter(evolved).filter(|&p| RECOVERY.iter().any(|k| last.counts[p][*k] > 0));
    let matter = (0..nc * nc * nc).filter(evolved).filter(|&p| c.matter[0][0][p]);
    assert!(counted_cells.eq(matter), "the cells that are counted are not those with matter");
    table(&c);
    let boosted = two_boxes(0);
    table(&counted(&boosted.name, &(boosted.start)(), boosted.dt, &boosted.start));
}

/// F6-b and F6-c with M1; one of the long tests.
pub(super) fn count_with_neutrinos() {
    // the merging stars, before their boxes merge and after
    let merged = || {
        let mut f = merging_hot_stars();
        for step in 0..4 {
            f.follow_to(1, FollowTarget::Punctures(&nearer(step))).unwrap();
        }
        assert_eq!(f.tree.levels[1].len(), 1, "the boxes have not merged");
        f
    };
    table(&counted("two hot stars with M1, apart", &merging_hot_stars(), 0.25, merging_hot_stars));
    table(&counted("two hot stars with M1, merged boxes", &merged(), 0.25, merged));
    table(&counted("magnetised hot star with M1", &hot_magnetised(true), 0.175, || hot_magnetised(true)));
}

/// F6-d and F6-e: shares that follow the matter change no value, also when boxes move and merge; and the memory is as estimated.
#[test]
fn shares_that_follow_the_matter_change_no_value() {
    use crate::device::card_bytes;
    let c = boxes_that_merge();
    for (extra, cards) in [(1.0, vec![(3, None), (2, Some(8))]), (10.0, vec![(3, None)])] {
        for (k, points) in cards {
            let options = about(points, 0);
            let mut state = (c.start)();
            let mut b = BlockedFluidTree::with_shares(&state, open(k).unwrap(), options, BlockedFluidTree::alike(k), None, LeftOut::Nothing, extra).unwrap();
            let mut values = 0;
            for (step, one) in c.after.iter().enumerate() {
                b.step(c.dt).unwrap();
                b.follow(&mut state, 1, FollowTarget::Punctures(&nearer(step))).unwrap();
                b.download_into(&mut state).unwrap();
                values += differing(one, &state).0;
                assert_eq!(without_fall_back(&one.budget).to_text(), without_fall_back(&state.budget).to_text());
            }
            println!("F6-d {}, r = {extra}, {k} cards, blocks of about {points:?}: {values} values differ over {} steps", c.name, c.after.len());
            assert_eq!(values, 0);
            // the plans of the boxes where they are now
            let levels: Vec<Vec<BoxAt>> = state.tree.levels.iter().map(|l| l.iter().map(|b| BoxAt { join: Default::default(), n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect()).collect();
            let plans: Vec<StarPlan> = b.levels.iter().map(|l| l.plan.clone()).collect();
            let even: Vec<StarPlan> = levels.iter().map(|b| StarPlan::new(b.clone(), halo(Halo::of(2)), &options, &vec![1.0; k])).collect();
            // (a cut through the middle between two stars is even already)
            assert!(k == 2 || plans.iter().zip(&even).any(|(p, e)| p.spots() != e.spots()), "the shares do not follow the matter");
            let run = Physics { ghost: state.fluids[0][0].ghost(), table: None, fixed: state.cowling, field: false, leakage: false, m1: false, coupling: state.fluids[0][0].coupling, reflux: true, newrad: state.tree.levels[0][0].grid.radpower().is_some() };
            for (card, estimate) in bytes_of(&plans, &levels, run, k).unwrap().1.iter().enumerate() {
                let off = card_bytes(card).0 as f64 / *estimate as f64 - 1.0;
                println!("F6-e r = {extra}, card {} of {k}: {:.2} MB estimated ({:+.3} %)", card + 1, *estimate as f64 / 1e6, 100.0 * off);
                assert!(off.abs() < 0.01);
            }
        }
    }
}

/// F6-f: without extra work the shares are today's.
#[test]
fn matter_that_is_no_work_changes_no_share() {
    let boxes = vec![BoxAt { join: Default::default(), n: 33, h: 1.0, origin: [-9.0, 0.0, 0.0], parent: 0 }, BoxAt { join: Default::default(), n: 25, h: 1.0, origin: [9.0, 0.0, 0.0], parent: 0 }];
    let matter = Matter { extra: 0.0, cells: Vec::new() };
    for speeds in [vec![1.0; 3], vec![1.0, 0.5, 0.25, 1.0]] {
        for points in [None, Some(8), Some(12)] {
            let (a, b) = (StarPlan::new(boxes.clone(), halo(3), &about(points, 0), &speeds), StarPlan::following(boxes.clone(), halo(3), &about(points, 0), &speeds, super::super::plan::Shared::BySpeed, &matter));
            assert_eq!(a.spots(), b.spots());
        }
    }
    // the cuts follow the work, at even points and with no block thinner than allowed
    let corner = Matter { extra: 4.0, cells: vec![(0..32usize.pow(3)).map(|p| p / 1024 < 12 && p / 32 % 32 < 12).collect()] };
    let plan = StarPlan::following(boxes[..1].to_vec(), halo(3), &about(None, 0), &[1.0; 4], super::super::plan::Shared::BySpeed, &corner);
    let sides: Vec<[usize; 3]> = plan.spots().iter().map(|s| s.own.size()).collect();
    assert!(sides[0][0] < 16 && sides[0][1] < 16 && sides.iter().all(|s| s[0] >= 8 && s[1] >= 8), "{sides:?}");
    plan.check().unwrap();
}

/// F7: what shares cut for a wrong r cost, on stars of 9.6 round their centres in boxes of 97 and 129 points per side.
#[test]
fn a_wrong_cost_of_matter_costs_little() {
    let level = |n: usize, half: f64, centres: &[[f64; 3]]| {
        let h = 2.0 * half / (n - 1) as f64;
        let at = |i: usize| (i as f64 + 0.5) * h - half;
        let cells = Brick { lo: [0; 3], hi: [n - 1; 3] };
        let inside = |c: [usize; 3]| centres.iter().any(|s| (0..3).map(|a| (at(c[a]) - s[a]).powi(2)).sum::<f64>() < 9.6 * 9.6);
        (vec![BoxAt { join: Default::default(), n, h, origin: CENTRE, parent: 0 }], cells.iter().map(inside).collect::<Vec<bool>>())
    };
    let layouts = [
        ("one star, half-width 12", level(97, 12.0, &[CENTRE])),
        ("one star, half-width 20", level(129, 20.0, &[CENTRE])),
        ("one star off centre", level(97, 20.0, &[[4.0, 3.0, 0.0]])),
        ("two stars, half-width 24", level(129, 24.0, &[[-12.0, 0.0, 0.0], [12.0, 0.0, 0.0]])),
    ];
    const FACTORS: [f64; 9] = [0.0, 0.5, 0.7, 0.8, 0.9, 1.1, 1.25, 1.5, 2.0];
    for r in [0.5, 1.0, 4.0, 16.0, 64.0] {
        let mut worst = [0.0f64; FACTORS.len()];
        for (name, (boxes, mask)) in &layouts {
            for k in 2..=4 {
                for points in [None, Some(24)] {
                    let matter = |extra: f64| Matter { extra, cells: vec![mask.clone()] };
                    // the busiest card's true work over the mean, with shares cut for `extra`
                    let busiest = |extra: f64| {
                        let plan = StarPlan::following(boxes.clone(), halo(3), &about(points, 0), &vec![1.0; k], super::super::plan::Shared::BySpeed, &matter(extra));
                        let mut cards = vec![0.0; k];
                        plan.spots().iter().for_each(|s| cards[s.card] += matter(r).work(0, boxes[0].n - 1, &s.own));
                        cards.iter().copied().fold(0.0, f64::max) * k as f64 / cards.iter().sum::<f64>()
                    };
                    let right = busiest(r);
                    let lost: Vec<f64> = FACTORS.iter().map(|f| 100.0 * (busiest(f * r) / right - 1.0)).collect();
                    lost.iter().zip(&mut worst).for_each(|(l, w)| *w = w.max(*l));
                    println!("F7 {name}, {k} cards, blocks of {points:?}, r = {r}: excess {:.1} %; lost in % with r times {FACTORS:?}: {}", 100.0 * (right - 1.0), lost.iter().map(|l| format!("{l:.1}")).collect::<Vec<_>>().join(", "));
                }
            }
        }
        // (a fifth more or less, F7 in the plan)
        assert!(worst[3].max(worst[6]) <= 10.0, "r = {r}: {worst:?}");
        println!("F7 worst of all, r = {r}: {}", FACTORS.iter().zip(worst).map(|(f, w)| format!("x{f}: {w:.1} %")).collect::<Vec<_>>().join(", "));
    }
}

/// F7: where shares that follow the matter do not fit the cards, the even ones are taken; where those do not fit either, the run
/// stops before anything is allocated.
#[test]
fn shares_that_do_not_fit_are_not_taken() {
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let state = FluidTree::new(tree(&[vec![(49, 0.7, CENTRE)]], |x| tov.at(x).0), gamma2(), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
    let (options, k) = (about(None, 0), 3);
    let with = |bytes: f64| {
        let mut set = Machine::of_saved(Z4C_FIELDS, k).as_set();
        set.cards.iter_mut().for_each(|c| c.values[0] = Some(bytes / 1e9));
        BlockedFluidTree::with_shares(&state, open(k).unwrap(), options, Some(Layer::new("the test", set)), None, LeftOut::Nothing, 10.0)
    };
    let levels: Vec<Vec<BoxAt>> = state.tree.levels.iter().map(|l| l.iter().map(|b| BoxAt { join: Default::default(), n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect()).collect();
    let spots = |b: &BlockedFluidTree| b.levels.iter().map(|l| l.plan.spots().to_vec()).collect::<Vec<_>>();
    let run = Physics { ghost: state.fluids[0][0].ghost(), table: None, fixed: state.cowling, field: false, leakage: false, m1: false, coupling: state.fluids[0][0].coupling, reflux: true, newrad: state.tree.levels[0][0].grid.radpower().is_some() };
    let most = |plans: &[StarPlan]| bytes_of(plans, &levels, run, k).unwrap().1.into_iter().max().unwrap() as f64;
    let roomy = with(24e9).unwrap();
    let even: Vec<StarPlan> = levels.iter().map(|b| StarPlan::new(b.clone(), halo(Halo::of(run.ghost)), &options, &vec![1.0; k])).collect();
    let (follow, even_most) = (most(&roomy.levels.iter().map(|l| l.plan.clone()).collect::<Vec<_>>()), most(&even));
    println!("F7 the fullest card: {:.2} MB with shares that follow the matter, {:.2} MB with even ones", follow / 1e6, even_most / 1e6);
    assert!(follow > 1.01 * even_most);
    // (`planner::check_cards` fills a card to 97 % of what it has free)
    let free = |bytes: f64| bytes / 0.97;
    let tight = with(free(0.5 * (follow + even_most))).unwrap();
    assert!(spots(&tight) == even.iter().map(|p| p.spots().to_vec()).collect::<Vec<_>>() && spots(&tight) != spots(&roomy));
    let e = with(free(0.99 * even_most)).err().expect("too little memory");
    assert!(e.contains("not enough GPU memory"), "{e}");
}

/// U-d of `plan_uneven_work_0.18.md`: the rounds that the cards go, not the planner's estimate of them, for the M1 star of the test
/// `cost_of_matter`; one of the long tests.
pub(super) fn the_busiest_card_goes_fewer_rounds() {
    use super::uneven::M1_ON_A100;
    let make = |half: f64| move || hot_m1_star(&[vec![(97, half / 48.0, CENTRE)]], false, M1 { initial: Initial::Equilibrium, ..Default::default() });
    let count = |half: f64| counted(&format!("hot star with M1, half-width {half}"), &make(half)(), 0.25 * half / 48.0, make(half));
    let all = Brick { lo: [0; 3], hi: [97; 3] };
    // a round of the closure, in points: the box full of matter costs M1_ON_A100 more
    let full = count(4.0).block(0, 0, &all, &all);
    let round = M1_ON_A100 * full.matter / full.kinds[1][1];
    let (star, start) = (count(12.0), make(12.0)());
    let boxes = &star.boxes[0];
    let work = |extra: f64| {
        let plan = StarPlan::following(boxes.clone(), halo(Halo::of(start.fluids[0][0].ghost())), &about(None, 0), &[1.0; 3], super::super::plan::Shared::BySpeed, &matter_of(&start, 0, extra));
        let mut cards = [0.0; 3];
        plan.spots().iter().for_each(|s| {
            let w = star.block(0, s.bx, &s.own, &s.stored);
            cards[s.card] += w.points + round * w.kinds[1][1];
        });
        println!("U-d r = {extra}: slabs of {:?} points, work of the cards in points {:.0?}", plan.spots().iter().map(|s| s.own.size()[0]).collect::<Vec<_>>(), cards);
        cards.into_iter().fold(0.0, f64::max)
    };
    let saved = 1.0 - work(M1_ON_A100) / work(0.0);
    println!("U-d the busiest of 3 cards has {:.1} % less to do", 100.0 * saved);
    assert!(saved >= 0.05, "{saved}");
}
