//! The checker against planted faults, on boxes of a few numbers in which every operation matters.

use super::*;

/// Boxes of six numbers: number 0 is the band, 3 is common with the parent. Every function mixes what it reads, so that a value taken at
/// a wrong time or stage shows in the result.
#[derive(Clone, PartialEq, Debug)]
struct Toy {
    parents: Vec<Vec<usize>>,
    values: Vec<Vec<Vec<f64>>>,
    earlier: Vec<Vec<Option<Vec<f64>>>>,
}

impl Toy {
    fn new(parents: &[Vec<usize>]) -> Self {
        let at = |l: usize, i: usize| (0..6).map(|k| 1.0 + 0.1 * (l as f64 + 1.7 * i as f64 + 0.37 * k as f64).sin()).collect();
        Self {
            parents: parents.to_vec(),
            values: parents.iter().enumerate().map(|(l, p)| (0..p.len()).map(|i| at(l, i)).collect()).collect(),
            earlier: parents.iter().map(|p| vec![None; p.len()]).collect(),
        }
    }
}

impl Boxes for Toy {
    fn values(&mut self, b: BoxId) -> &mut [f64] {
        &mut self.values[b.level][b.index]
    }
    fn rates(&self, b: BoxId) -> Vec<f64> {
        let u = &self.values[b.level][b.index];
        (0..u.len()).map(|k| if k == 0 { 0.0 } else { (u[k] * u[k - 1]).sin() + 0.3 * u[(k + 1) % u.len()] }).collect()
    }
    fn edge(&mut self, at: f64) {
        self.values[0][0][0] = (1.0 + at).cos();
    }
    fn finish(&mut self, b: BoxId) {
        self.values(b).iter_mut().for_each(|v| *v += 1e-3 * *v * *v);
    }
    fn band(&mut self, b: BoxId, parent: Interval, at: f64) {
        let mean = |v: &[f64]| v.iter().sum::<f64>() / 6.0;
        let earlier = self.earlier[b.level][b.index].as_ref().map_or(0.0, |v| mean(v));
        self.values(b)[0] = (1.0 - at * at) * mean(parent.before) + at * mean(parent.after) + 0.1 * at * (at - 1.0) * earlier;
    }
    fn hand(&mut self, b: BoxId, earlier: Vec<f64>) {
        self.earlier[b.level][b.index] = Some(earlier);
    }
    fn inject(&mut self, b: BoxId) {
        let v = self.values[b.level][b.index][3];
        let p = self.parents[b.level][b.index];
        self.values[b.level - 1][p][3 + b.index % 3] = v;
    }
    fn refill(&mut self, b: BoxId) {
        let p = self.parents[b.level][b.index];
        let now = &self.values[b.level - 1][p];
        self.values[b.level][b.index][0] = now.iter().map(|v| v * v).sum::<f64>() / 7.0;
    }
}

/// The toy after a step by the plan and one more by the right plan (which shows a wrong history too), None if the executor stopped.
fn result(plan: &Plan) -> Option<Toy> {
    let mut toy = Toy::new(&plan.parents);
    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| execute(plan, 0.3, &mut toy))).ok()?;
    execute(&Plan::with_edges(plan.parents.clone(), plan.edges), 0.3, &mut toy);
    Some(toy)
}

fn draw(seed: &mut u64, below: usize) -> usize {
    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    (*seed >> 33) as usize % below
}

/// Plans for 200 layouts drawn at random pass the checker; every box takes 2^l steps of four stages.
#[test]
fn plans_of_random_layouts_are_right() {
    let mut seed = 7;
    for _ in 0..200 {
        let mut parents = vec![vec![0]];
        for l in 1..1 + draw(&mut seed, 6) {
            let above = parents[l - 1].len();
            let boxes = 1 + draw(&mut seed, 3);
            parents.push((0..boxes).map(|_| draw(&mut seed, above)).collect());
        }
        let plan = Plan::new(parents.clone());
        let rates = plan.ops.iter().filter(|o| matches!(o, Op::Rates { .. })).count();
        assert_eq!(rates, parents.iter().enumerate().map(|(l, p)| 4 * p.len() << l).sum::<usize>());
        // kept while the boxes lie as they did, made anew when they do not
        let mut slot = Some(Plan { parents: parents.clone(), matter: None, edges: Edges::default(), ops: Vec::new() });
        assert!(Plan::kept(&mut slot, parents).ops.is_empty());
        assert_eq!(Plan::kept(&mut slot, vec![vec![0], vec![0; 4]]).ops, Plan::new(vec![vec![0], vec![0; 4]]).ops);
        // with the edges filled again the same list has one operation more for every step of a box's parent
        let edges = Edges { refill: true, ..Edges::default() };
        let more = Plan::kept_with(&mut slot, plan.parents.clone(), edges);
        let (refills, rest): (Vec<Op>, Vec<Op>) = more.ops.iter().partition(|o| matches!(o, Op::Refill { .. }));
        assert_eq!(refills.len(), plan.parents.iter().skip(1).enumerate().map(|(l, p)| p.len() << l).sum::<usize>());
        assert_eq!(rest, plan.ops);
    }
}

/// Every operation of small plans removed, doubled, exchanged with every later one, or given another box, stage or time: what the checker
/// accepts gives the same bits.
#[test]
fn every_harmful_fault_is_found() {
    let layouts: [&[&[usize]]; 5] = [&[&[0]], &[&[0], &[0]], &[&[0], &[0, 0]], &[&[0], &[0], &[0]], &[&[0], &[0, 0], &[1]]];
    let (mut planted, mut harmless, mut accepted) = (0, 0, 0);
    let refill = Edges { refill: true, ..Edges::default() };
    for (layout, edges) in layouts.into_iter().flat_map(|l| [(l, Edges::default()), (l, refill)]) {
        let right = Plan::with_edges(layout.iter().map(|l| l.to_vec()).collect(), edges);
        let expected = result(&right).unwrap();
        let mut plant = |ops: Vec<Op>| {
            if ops == right.ops {
                return;
            }
            let plan = Plan { parents: right.parents.clone(), matter: None, edges, ops };
            planted += 1;
            let same = result(&plan).is_some_and(|r| r == expected);
            harmless += same as usize;
            if plan.check().is_ok() {
                accepted += 1;
                assert!(same, "a fault that changes the result was not found: {:?} instead of {:?}", plan.ops, right.ops);
            }
        };
        let boxes: Vec<BoxId> = layout.iter().enumerate().flat_map(|(level, l)| (0..l.len()).map(move |index| BoxId { level, index })).collect();
        for n in 0..right.ops.len() {
            let with = |op: Op| {
                let mut ops = right.ops.clone();
                ops[n] = op;
                ops
            };
            let op = right.ops[n];
            let mut fewer = right.ops.clone();
            fewer.remove(n);
            plant(fewer);
            let mut more = right.ops.clone();
            more.insert(n, op);
            plant(more);
            for m in n + 1..right.ops.len() {
                let mut ops = right.ops.clone();
                ops.swap(n, m);
                plant(ops);
            }
            for &b in &boxes {
                plant(with(match op {
                    Op::Begin { .. } => Op::Begin { b },
                    Op::Rates { stage, .. } => Op::Rates { b, stage },
                    Op::Combine { stage, .. } => Op::Combine { b, stage },
                    Op::Band { at, .. } => Op::Band { b, at },
                    Op::Edge { at, .. } => Op::Edge { b, at },
                    Op::Finish { .. } => Op::Finish { b },
                    Op::Keep { .. } => Op::Keep { b },
                    Op::Hand { .. } => Op::Hand { b },
                    Op::Inject { .. } => Op::Inject { b },
                    Op::Refill { .. } => Op::Refill { b },
                    Op::Release { .. } => Op::Release { b },
                    _ => unreachable!(),
                }));
            }
            for stage in 0..5 {
                match op {
                    Op::Rates { b, .. } => plant(with(Op::Rates { b, stage })),
                    Op::Combine { b, .. } => plant(with(Op::Combine { b, stage })),
                    _ => (),
                }
            }
            for at in [0.0, 0.25, 0.5, 0.75, 1.0] {
                match op {
                    Op::Band { b, .. } => plant(with(Op::Band { b, at })),
                    Op::Edge { b, .. } => plant(with(Op::Edge { b, at })),
                    _ => (),
                }
            }
        }
    }
    println!("{planted} faults planted, {harmless} of them change nothing; the checker accepted {accepted}, all harmless");
    assert!(planted > 20_000 && accepted <= harmless);
}
