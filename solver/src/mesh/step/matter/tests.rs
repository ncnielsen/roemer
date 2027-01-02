//! The checker against planted faults, on stars of a few numbers in which every operation matters.

use super::*;
use crate::mesh::join::Edges;
use rayon::prelude::*;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

/// A box: number 0 of the fluid, the spacetime, the depths and the neutrinos is what comes from the parent or from outside. Every function
/// mixes what it reads, so that a value taken too early, too late or from the wrong place shows in the result.
#[derive(Clone, PartialEq, Debug, Default)]
struct Toy {
    u: [f64; 6],
    z: [f64; 4],
    q: [f64; 6],
    metric: f64,
    depths: [f64; 3],
    radiation: [f64; 3],
    closure: f64,
    earlier: Option<[f64; 4]>,
    // what is remembered in a step
    start: Option<([f64; 6], [f64; 4])>,
    before: Option<([f64; 6], [f64; 4])>,
    after: Option<([f64; 6], [f64; 4], [f64; 3])>,
    radiation_before: Option<[f64; 3]>,
    own: Option<[f64; 2]>,
    over: Option<[f64; 2]>,
}

/// The arrays that all boxes share.
#[derive(Clone, PartialEq, Debug, Default)]
struct Shared {
    rates: Option<([f64; 6], [f64; 4], f64)>,
    star: Option<([f64; 3], f64)>,
}

#[derive(Clone, PartialEq, Debug)]
struct Star {
    plan: Plan,
    boxes: Vec<Vec<Toy>>,
    shared: Shared,
    outflow: f64,
    record: Vec<f64>,
}

fn mean_of(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}

fn between(a: &[f64], b: &[f64], at: f64) -> f64 {
    (1.0 - at) * mean_of(a) + at * mean_of(b)
}

impl Toy {
    fn new(level: usize, index: usize) -> Self {
        let s = |k: usize| 1.0 + 0.1 * (level as f64 + 1.7 * index as f64 + 0.37 * k as f64).sin();
        let mut t = Self { u: std::array::from_fn(s), z: std::array::from_fn(|k| s(k + 7)), depths: std::array::from_fn(|k| s(k + 13)), radiation: std::array::from_fn(|k| s(k + 17)), closure: 0.3, metric: 1.0, ..Self::default() };
        t.recover();
        t
    }
    fn primitives(&mut self) {
        self.q = std::array::from_fn(|k| (self.u[k] * self.metric).sin() + 0.2 * self.u[(k + 1) % 6]);
    }
    fn recover(&mut self) {
        self.primitives();
        self.u.iter_mut().zip(&self.q).for_each(|(u, q)| *u += 1e-3 * q * q);
    }
}

impl Star {
    fn new(plan: &Plan) -> Self {
        let boxes = plan.parents.iter().enumerate().map(|(l, p)| (0..p.len()).map(|i| Toy::new(l, i)).collect()).collect();
        Self { plan: plan.clone(), boxes, shared: Shared::default(), outflow: 0.0, record: Vec::new() }
    }

    /// One operation; None if it has not what it needs.
    fn carry_out(&mut self, op: &Op, m: Matter, dt: f64) -> Option<()> {
        let b = op.of();
        let dt = dt * 0.5f64.powi(b.level as i32);
        let (up, down) = self.boxes.split_at_mut(b.level);
        let mut parent = (b.level > 0).then(|| &mut up[b.level - 1][self.plan.parents[b.level][b.index]]);
        let a = &mut down[0][b.index];
        let shared = &mut self.shared;
        match *op {
            // (they only mark places in the list, or let arrays go)
            Op::Enter { .. } | Op::Leave { .. } => {}
            Op::Sums { .. } => a.own = Some([0.0; 2]),
            Op::Metric { .. } => a.metric = 1.0 + 0.1 * mean_of(&a.z).sin(),
            Op::Depths { .. } => a.depths[0] = mean_of(&parent?.depths),
            Op::Leak { .. } => {
                a.depths = std::array::from_fn(|k| (a.depths[k] + a.depths[(k + 1) % 3] * a.q[k]).cos() * a.metric);
                (0..6).for_each(|k| a.u[k] -= 0.1 * dt * a.depths[k % 3] * a.q[k]);
            }
            Op::HoldRadiation { .. } => a.radiation_before = Some(a.radiation),
            Op::RadiationGhosts { substep, at, .. } => {
                let ghost = match parent {
                    Some(p) => between(&p.radiation_before?, &p.after?.2, at),
                    None => at.cos(),
                } * a.metric;
                *(if substep == 1 { &mut shared.star.as_mut()?.0[0] } else { &mut a.radiation[0] }) = ghost;
            }
            Op::Radiation { substep, .. } => {
                let mix = |r: &[f64; 3], c: f64| -> [f64; 3] { std::array::from_fn(|k| (r[k] * r[(k + 2) % 3] + c * a.q[k]).sin() * a.metric) };
                if substep == 0 {
                    let c = 0.1 * mean_of(&a.radiation);
                    let r = mix(&a.radiation, c);
                    shared.star = Some((std::array::from_fn(|k| a.radiation[k] + 0.5 * dt * r[k]), c));
                    shared.rates = None;
                } else {
                    let (star, c) = shared.star.as_mut()?;
                    let r = mix(star, *c);
                    a.radiation = std::array::from_fn(|k| a.radiation[k] + dt * r[k]);
                    (0..6).for_each(|k| a.u[k] -= dt * 0.1 * r[k % 3]);
                    // (from here on its place holds the fluxes)
                    *c = dt * mean_of(&r);
                }
            }
            Op::RadiationDone { .. } => {
                a.closure = mean_of(&a.radiation).cos();
                let flux = shared.star?.1;
                [&mut a.own, &mut a.over].into_iter().flatten().for_each(|s| s[1] += flux);
            }
            Op::Hold { .. } => a.before = Some((a.u, a.z)),
            Op::Cells { at, .. } => {
                let p = parent?;
                a.u[0] = between(&p.before?.0, &p.after?.0, at) + if m.metric_for_cells { 0.1 * a.metric } else { 0.0 };
            }
            Op::Begin { .. } => a.start = Some((a.u, a.z)),
            Op::Rates { .. } => {
                a.primitives();
                let ku = std::array::from_fn(|k| (a.q[k] * a.q[(k + 5) % 6]).cos() * a.metric + 0.1 * a.closure);
                let kz = std::array::from_fn(|k| (a.z[k] * a.z[(k + 3) % 4]).sin() + 0.1 * a.q[k]);
                shared.rates = Some((ku, kz, a.q[1] * a.q[0] * dt));
                shared.star = None;
            }
            Op::Fluxes { stage, .. } => {
                let flux = flux_weight(stage.min(STAGES - 1), dt) * shared.rates?.2;
                [&mut a.own, &mut a.over].into_iter().flatten().for_each(|s| s[0] += flux);
                if b.level == 0 {
                    self.outflow += flux;
                }
            }
            Op::Combine { stage, .. } => {
                let ((u0, z0), (ku, kz, _)) = (a.start?, shared.rates?);
                let (ca, cb, cc) = (stage < STAGES).then(|| mean(stage, dt))?;
                a.u = std::array::from_fn(|k| ca * u0[k] + cb * a.u[k] + cc * ku[k]);
                if m.spacetime {
                    a.z = std::array::from_fn(|k| ca * z0[k] + cb * a.z[k] + cc * kz[k]);
                }
            }
            Op::Band { at, .. } => {
                let p = parent?;
                a.z[0] = between(&p.before?.1, &p.after?.1, at) + 0.1 * at * (at - 1.0) * a.earlier.as_ref().map_or(0.0, |v| mean_of(v));
            }
            Op::Edge { at, .. } => a.u[0] = at.sin() + 0.1 * a.z[1],
            Op::Finish { .. } => a.z.iter_mut().for_each(|v| *v += 1e-3 * *v * *v),
            Op::Recover { .. } => a.recover(),
            Op::Record { .. } => self.record.push(mean_of(&a.u) + mean_of(&a.q)),
            Op::Keep { .. } => a.after = Some((a.u, a.z, a.radiation)),
            Op::Hand { .. } => a.earlier = Some(parent?.before?.1),
            // (the check refuses it)
            Op::Refill { .. } => return None,
            Op::Inject { .. } => parent?.z[1 + b.index % 3] = a.z[2],
            Op::Open { .. } => a.over = m.corrected.then_some([0.0; 2]),
            Op::Average { .. } => {
                let p = parent.as_mut()?;
                (p.u[3], p.depths[1], p.radiation[1], p.closure) = (mean_of(&a.u), mean_of(&a.depths), mean_of(&a.radiation), a.closure);
            }
            Op::Correct { .. } => {
                let p = parent.as_mut()?;
                let (own, over) = (p.own?, a.over?);
                p.u[3] += own[0] - over[0];
                p.u[4] += own[0] - 0.5 * over[0];
                p.radiation[1] += own[1] - over[1];
            }
            Op::Close { .. } => a.over = None,
            Op::Release { .. } => (a.start, a.before, a.after, a.radiation_before, a.own) = (None, None, None, None, None),
        }
        Some(())
    }

    fn step(&mut self, plan: &Plan, dt: f64) -> Option<()> {
        let m = plan.matter?;
        plan.ops.iter().try_for_each(|op| self.carry_out(op, m, dt))
    }
}

/// The star after a step by `plan` and one more by the right one, None if the first could not be carried out.
fn result(plan: &Plan, right: &Plan) -> Option<Star> {
    let mut star = Star::new(right);
    star.step(plan, 0.3)?;
    star.shared = Shared::default();
    star.step(right, 0.3)?;
    Some(star)
}

fn every_physics() -> impl Iterator<Item = Matter> {
    let yes_no = [false, true];
    [Neutrinos::None, Neutrinos::Leakage, Neutrinos::Transport].into_iter().flat_map(move |neutrinos| {
        yes_no.into_iter().flat_map(move |spacetime| yes_no.into_iter().flat_map(move |corrected| yes_no.into_iter().map(move |metric_for_cells| Matter { spacetime, neutrinos, corrected, metric_for_cells })))
    })
}

/// Lists for 200 layouts drawn at random, each with every physics, pass the checker; every box takes 2^l steps of three stages.
#[test]
fn lists_of_random_layouts_are_accepted() {
    let mut seed = 11u64;
    let mut draw = |below: usize| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 33) as usize % below
    };
    for _ in 0..200 {
        let mut parents = vec![vec![0]];
        for l in 1..1 + draw(6) {
            let above = parents[l - 1].len();
            let boxes = 1 + draw(3);
            parents.push((0..boxes).map(|_| draw(above)).collect());
        }
        for m in every_physics() {
            let plan = Plan::of_matter(parents.clone(), m);
            let count = |f: fn(&Op) -> bool| plan.ops.iter().filter(|o| f(o)).count();
            let steps = parents.iter().enumerate().map(|(l, p)| p.len() << l).sum::<usize>();
            assert_eq!(count(|o| matches!(o, Op::Rates { .. })), STAGES * steps);
            assert_eq!(count(|o| matches!(o, Op::Record { .. })), parents.last().unwrap().len() << (parents.len() - 1));
            let mut slot = Some(plan);
            assert_eq!(Plan::kept(&mut slot, parents.clone()).matter, None, "a star's list is not one of the vacuum");
        }
    }
}

/// Every other form of an operation: for another box, stage, substep or time.
fn others(op: Op, boxes: &[BoxId]) -> Vec<Op> {
    let mut v = Vec::new();
    for &b in boxes {
        let mut o = op;
        match &mut o {
            Op::Begin { b: x } | Op::Rates { b: x, .. } | Op::Combine { b: x, .. } | Op::Band { b: x, .. } | Op::Edge { b: x, .. } | Op::Finish { b: x } | Op::Keep { b: x } => *x = b,
            Op::Hand { b: x } | Op::Inject { b: x } | Op::Refill { b: x } | Op::Release { b: x } | Op::Enter { b: x } | Op::Sums { b: x } | Op::Metric { b: x } | Op::Depths { b: x } => *x = b,
            Op::Leak { b: x } | Op::HoldRadiation { b: x } | Op::RadiationGhosts { b: x, .. } | Op::Radiation { b: x, .. } | Op::RadiationDone { b: x } => *x = b,
            Op::Hold { b: x } | Op::Cells { b: x, .. } | Op::Fluxes { b: x, .. } | Op::Recover { b: x } | Op::Record { b: x } | Op::Leave { b: x } => *x = b,
            Op::Open { b: x } | Op::Average { b: x } | Op::Correct { b: x } | Op::Close { b: x } => *x = b,
        }
        v.push(o);
    }
    for n in 0..4 {
        let mut o = op;
        match &mut o {
            Op::Rates { stage: x, .. } | Op::Combine { stage: x, .. } | Op::Fluxes { stage: x, .. } | Op::RadiationGhosts { substep: x, .. } | Op::Radiation { substep: x, .. } => *x = n,
            _ => continue,
        }
        v.push(o);
    }
    for time in [0.0, 0.25, 0.5, 0.75, 1.0] {
        let mut o = op;
        match &mut o {
            Op::Band { at, .. } | Op::Edge { at, .. } | Op::RadiationGhosts { at, .. } | Op::Cells { at, .. } => *at = time,
            _ => continue,
        }
        v.push(o);
    }
    v
}

/// Every operation removed, doubled, exchanged with each later one, or in another form: what the checker accepts gives the same bits.
fn plant(layouts: &[&[&[usize]]]) {
    let (mut planted, mut refused, accepted) = (0, 0, AtomicUsize::new(0));
    let harmless = AtomicUsize::new(0);
    for layout in layouts {
        for m in every_physics() {
            let right = Plan::of_matter(layout.iter().map(|l| l.to_vec()).collect(), m);
            let expected = result(&right, &right).unwrap();
            assert!(expected.boxes.iter().flatten().flat_map(|b| b.u).all(f64::is_finite));
            let boxes: Vec<BoxId> = layout.iter().enumerate().flat_map(|(level, l)| (0..l.len()).map(move |index| BoxId { level, index })).collect();
            let mut lists: Vec<(usize, usize, Option<Op>)> = Vec::new(); // operation n: removed (n, n), doubled (n, MAX), exchanged with a later one (n, m), another one
            for (n, op) in right.ops.iter().enumerate() {
                lists.extend([(n, n, None), (n, usize::MAX, None)]);
                lists.extend((n + 1..right.ops.len()).map(|m| (n, m, None)));
                lists.extend(others(*op, &boxes).into_iter().map(|o| (n, n, Some(o))));
            }
            let found = lists
                .par_iter()
                .map(|&(n, with, other)| {
                    let mut ops = right.ops.clone();
                    match other {
                        Some(o) => ops[n] = o,
                        None if with == n => _ = ops.remove(n),
                        None if with == usize::MAX => ops.insert(n, ops[n]),
                        None => ops.swap(n, with),
                    }
                    if ops == right.ops {
                        return [0, 0];
                    }
                    let plan = Plan { parents: right.parents.clone(), matter: Some(m), edges: Edges::default(), ops };
                    let same = result(&plan, &right).is_some_and(|r| r == expected);
                    harmless.fetch_add(same as usize, Relaxed);
                    let ok = plan.check().is_ok();
                    assert!(same || !ok, "a fault that changes the result was not found: {m:?}, {layout:?}, operation {n}, {:?}, {}", right.ops[n], if let Some(o) = other { format!("as {o:?}") } else { format!("with {:?}", right.ops.get(with)) });
                    accepted.fetch_add(ok as usize, Relaxed);
                    [1, !ok as usize]
                })
                .reduce(|| [0, 0], |a, b| [a[0] + b[0], a[1] + b[1]]);
            planted += found[0];
            refused += found[1];
        }
    }
    let (accepted, harmless) = (accepted.into_inner(), harmless.into_inner());
    println!("{planted} faults planted, {harmless} of them change nothing; the checker refused {refused} and accepted {accepted}, all harmless");
    assert!(planted > 50_000 && refused + accepted == planted && accepted <= harmless);
}

#[test]
fn every_harmful_fault_is_found() {
    plant(&[&[&[0]], &[&[0], &[0]]]);
}

#[test]
#[ignore = "some minutes; run it when the list or its checker changes"]
fn every_harmful_fault_is_found_on_more_boxes() {
    plant(&[&[&[0]], &[&[0], &[0]], &[&[0], &[0, 0]], &[&[0], &[0], &[0]], &[&[0], &[0, 0], &[1]]]);
}
