//! Two systems (Z4c punctures on a tree of six boxes; an excised black hole in generalized harmonic form on three
//! nested boxes) stepped by one schedule, compared bit for bit with today's two trees; and planted schedule faults.
mod schedule;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::gh::{data::{fields, KerrSchild}, equations::GhParams, excision::Excision, grid::{GhBoundary, GhGrid, GhKernel}, tree::GhTree};
use numerical_relativity::spacetime::{z4c::Z4cParams, z4c_grid::Z4cGrid};
use rayon::prelude::*;
use schedule::*;
use std::{sync::Mutex, time::Instant};

/// Today's grids behind the three functions (they own their state, so this prototype copies it in: a cost the
/// comparison of times below includes).
struct Z4 { grids: Vec<Mutex<Z4cGrid>>, params: Z4cParams, eps: f64, fields: usize }
fn load(to: &mut [f64], from: &[f64]) { to.par_chunks_mut(1 << 14).zip(from.par_chunks(1 << 14)).for_each(|(a, b)| a.copy_from_slice(b)); }
impl Physics for Z4 {
    fn fields(&self) -> usize { self.fields }
    fn rhs(&self, b: usize, u: &[f64]) -> Vec<f64> { let mut g = self.grids[b].lock().unwrap(); load(g.raw_mut(), u); g.rhs(&self.params, self.eps) }
    fn end_step(&self, b: usize, u: &mut [f64]) { if self.params.impose_algebraic_constraints { let mut g = self.grids[b].lock().unwrap(); load(g.raw_mut(), u); g.end_step(&self.params); load(u, g.raw()); } }
}
struct Gh { grids: Vec<Mutex<GhGrid>>, params: GhParams, eps: f64 }
impl Physics for Gh {
    fn fields(&self) -> usize { 24 }
    fn rhs(&self, b: usize, u: &[f64]) -> Vec<f64> { let mut g = self.grids[b].lock().unwrap(); load(g.raw_mut(), u); g.rhs_kernel(&GhKernel(&self.params), self.eps) }
    fn end_step(&self, b: usize, u: &mut [f64]) { let mut g = self.grids[b].lock().unwrap(); load(g.raw_mut(), u); g.refill(); load(u, g.raw()); }
}

fn vacuum(big: bool) -> RefinedTree {
    let c = [[7.03, 0.02, 0.01], [-6.97, 0.02, 0.01]];
    let (n, m) = if big { (61, 41) } else { (41, 25) };
    let h0 = if big { 1.5 } else { 2.0 };
    let mut t = RefinedTree::new(RefinedTree::puncture_layout(n, m, h0, 4, 2, [0.0; 3], &c)).unwrap();
    t.fill_from_adm(move |x| {
        let psi = 1.0 + c.iter().map(|p| 0.25 / (0..3).map(|a| (x[a] - p[a]).powi(2)).sum::<f64>().sqrt()).sum::<f64>();
        let g = psi.powi(4);
        ([g, 0.0, 0.0, g, 0.0, g], [0.0; 6], psi.powi(-2), [0.0; 3])
    });
    t
}
fn hole() -> GhTree {
    let ks = KerrSchild::schwarzschild(1.0);
    let mut t = GhTree::nested(41, 1.0, 3, [0.0; 3], GhBoundary::Radiative).unwrap();
    t.fill(|x| fields(&ks, 0.0, x));
    t.set_excision(Some(Excision::sphere([0.0; 3], 1.5))).unwrap();
    t
}

/// Boxes in order, parents first, with the parent's place in that order.
fn layout<'a>(levels: impl Iterator<Item = Vec<(usize, f64, [f64; 3], usize)>> + 'a) -> Layout {
    let (mut boxes, mut above, mut here) = (Vec::new(), 0, 0);
    for (l, level) in levels.enumerate() {
        for (n, h, origin, p) in level { boxes.push(Geom { n, h, origin, parent: (l > 0).then_some(above + p) }); }
        (above, here) = (here, boxes.len());
    }
    Layout { boxes }
}
fn differ(a: &[f64], b: &[f64]) -> usize { assert_eq!(a.len(), b.len()); a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits()).count() }

fn main() {
    // arguments: number of steps, then any of: z4c z4c-imposed z4c-big gh faults
    let steps = std::env::args().nth(1).map_or(2, |v| v.parse().unwrap());
    let want = |name: &str| std::env::args().skip(2).any(|a| a == name);
    for (name, impose, big) in [("z4c", false, false), ("z4c-imposed", true, false), ("z4c-big", false, true)] {
        if !want(name) { continue; }
        let params = Z4cParams { impose_algebraic_constraints: impose, ..Z4cParams::default() };
        let (mut old, new) = (vacuum(big), vacuum(big));
        let l = layout(new.levels.iter().map(|v| v.iter().map(|n| (n.grid.n(), n.grid.h(), n.origin, n.parent)).collect()));
        let grids: Vec<_> = new.levels.into_iter().flatten().map(|n| n.grid).collect();
        let states: Vec<_> = grids.iter().map(|g| g.raw().to_vec()).collect();
        let physics = Z4 { fields: grids[0].raw().len() / grids[0].n().pow(3), grids: grids.into_iter().map(Mutex::new).collect(), params, eps: 0.3 };
        let mut s = Stepper::new(l, states, &physics);
        let dt = 0.25 * s.layout.boxes[0].h;
        let (mut a, mut b) = (0.0, 0.0);
        for _ in 0..steps { let t = Instant::now(); old.step(dt, &params, 0.3); a += t.elapsed().as_secs_f64(); let t = Instant::now(); s.step(dt); b += t.elapsed().as_secs_f64(); }
        let bad: usize = old.levels.iter().flatten().enumerate().map(|(i, n)| differ(n.grid.raw(), s.state(i))).sum();
        let all: usize = old.levels.iter().flatten().map(|n| n.grid.raw().len()).sum();
        println!("Z4c, {} boxes, constraints imposed {impose}, {} points: {steps} steps, {bad} of {all} numbers differ; today {:.2} s, schedule {:.2} s", s.layout.boxes.len(), all / physics.fields, a, b);
    }
    if want("gh") {
        let params = GhParams { gamma0: 1.0, ..Default::default() };
        let (mut old, new) = (hole(), hole());
        let l = layout(new.levels.iter().map(|v| v.iter().map(|n| (n.grid.n(), n.grid.h(), n.grid.origin, n.parent)).collect()));
        let grids: Vec<_> = new.levels.into_iter().flatten().map(|n| n.grid).collect();
        let states: Vec<_> = grids.iter().map(|g| g.raw().to_vec()).collect();
        let physics = Gh { grids: grids.into_iter().map(Mutex::new).collect(), params, eps: 0.2 };
        let mut s = Stepper::new(l, states, &physics);
        let (mut a, mut b) = (0.0, 0.0);
        for _ in 0..steps { let t = Instant::now(); old.step(0.2, &params, 0.2); a += t.elapsed().as_secs_f64(); let t = Instant::now(); s.step(0.2); b += t.elapsed().as_secs_f64(); }
        let bad: usize = old.levels.iter().flatten().enumerate().map(|(i, n)| differ(n.grid.raw(), s.state(i))).sum();
        let all: usize = old.levels.iter().flatten().map(|n| n.grid.raw().len()).sum();
        println!("generalized harmonic, {} boxes, excised hole: {steps} steps, {bad} of {all} numbers differ; today {:.2} s, schedule {:.2} s", s.layout.boxes.len(), a, b);
    }
    if want("faults") { faults(); }
}

/// The checker on right schedules and on schedules with one planted fault each: an operation left out, two neighbours
/// exchanged, a time or a buffer wrong. For a fault that the checker lets pass, the faulty schedule is executed on a cheap
/// wave equation: the same bits as without the fault (harmless), or not (missed).
fn faults() {
    let c = |n: usize, h: f64, x: f64, p| Geom { n, h, origin: [x, 0.0, 0.0], parent: p };
    let l = Layout { boxes: vec![c(41, 1.0, 0.0, None), c(33, 0.5, 0.0, Some(0)), c(17, 0.25, 3.0, Some(1)), c(17, 0.25, -3.0, Some(1)), c(9 + 8, 0.125, 3.0, None)] };
    let l = Layout { boxes: l.boxes[..4].to_vec() };
    let mut known = vec![false; l.boxes.len()];
    let start = known.clone();
    let first = plan(&l, &mut known, 1.0);
    let after = known.clone();
    let next = plan(&l, &mut known, 1.0);
    println!("checker: {} boxes, {} operations per step", l.boxes.len(), next.len());
    println!("  first step:  {:?}", check(&l, &first, &start, 1.0));
    println!("  second step: {:?}", check(&l, &next, &after, 1.0));
    let wave = Wave { n: l.boxes.iter().map(|g| g.n).collect(), h: l.boxes.iter().map(|g| g.h).collect() };
    let states: Vec<Vec<f64>> = l.boxes.iter().map(|g| (0..g.n.pow(3)).flat_map(|p| {
        let x: [f64; 3] = std::array::from_fn(|a| ([p / (g.n * g.n), p / g.n % g.n, p % g.n][a] as f64 - (g.n - 1) as f64 / 2.0) * g.h + g.origin[a]);
        [(-(x[0] * x[0] + 1.3 * x[1] * x[1] + 0.7 * x[2] * x[2]) / 20.0).exp(), 0.1 * (0.3 * x[0] - 0.2 * x[1] + 0.1 * x[2]).sin()]
    }).collect()).collect();
    // the time step 1 of the schedules stands for 0.25: only the coefficients see it
    let scaled = |ops: &[Op]| -> Vec<Op> { ops.iter().map(|o| match *o { Op::Stage { b, k, c } => Op::Stage { b, k, c: 0.25 * c }, Op::Finish { b, dt } => Op::Finish { b, dt: 0.25 * dt }, o => o }).collect() };
    let result = |second: &[Op]| -> Vec<Vec<f64>> {
        let mut s = Stepper::new(l.clone(), states.clone(), &wave);
        for ops in [scaled(&first), scaled(second), scaled(&next)] { for o in ops { s.run(o); } }
        (0..l.boxes.len()).map(|b| s.state(b).to_vec()).collect()
    };
    let right = result(&next);
    let mut list: Vec<(String, Vec<Op>)> = Vec::new();
    for i in 0..next.len() {
        let mut o = next.clone(); let gone = o.remove(i); list.push((format!("operation {i} left out: {gone:?}"), o));
        if i + 1 < next.len() { let mut o = next.clone(); o.swap(i, i + 1); list.push((format!("operations {i} and {} exchanged: {:?}, {:?}", i + 1, next[i], next[i + 1]), o)); }
        let mut o = next.clone();
        match &mut o[i] { Op::Band { s, .. } => *s = if *s == 0.5 { 1.0 } else { 0.5 }, Op::Stage { c, .. } => *c *= 0.5, Op::Finish { dt, .. } => *dt *= 0.5, Op::Rhs { of_y0, .. } => *of_y0 = !*of_y0, _ => continue }
        list.push((format!("operation {i} at a wrong time or from the wrong buffer: {:?}", next[i]), o));
        let mut o = next.clone();
        if let Op::Band { history, .. } = &mut o[i] { *history = false; list.push((format!("operation {i} without the history: {:?}", next[i]), o)); }
    }
    let t = Instant::now();
    let passed: Vec<&(String, Vec<Op>)> = list.iter().filter(|(_, o)| check(&l, o, &after, 1.0).is_ok()).collect();
    println!("  {} planted faults: {} found ({:.1} ms each)", list.len(), list.len() - passed.len(), 1e3 * t.elapsed().as_secs_f64() / list.len() as f64);
    let same = |a: &[Vec<f64>]| a.iter().zip(&right).all(|(x, y)| differ(x, y) == 0);
    let (harmless, missed): (Vec<_>, Vec<_>) = passed.into_iter().partition(|(_, o)| same(&result(o)));
    println!("  let pass: {} harmless (executed: the same bits), {} missed", harmless.len(), missed.len());
    for (m, _) in missed.iter().take(12) { println!("    missed: {m}"); }
    // the other way round: does the checker complain about schedules that give the right bits?
    let strict = list.iter().filter(|(_, o)| check(&l, o, &after, 1.0).is_err()).step_by(23).filter(|(_, o)| std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| same(&result(o)))).unwrap_or(false)).count();
    println!("  of every 23rd found fault, {strict} would have given the same bits");
}
