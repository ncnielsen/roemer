//! Bookkeeping of the refinement boxes: random moves, merges and regrids with exact (tri-cubic) data, and single questions.
use numerical_relativity::mesh::refinement_tree::{adaptive::*, *};
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn s(&mut self) -> f64 {
        2.0 * self.u() - 1.0
    }
    fn pick(&mut self, v: &[usize]) -> usize {
        v[(self.u() * v.len() as f64) as usize]
    }
}

/// tri-cubic polynomial of field f, exact for the four-point interpolation; |u| about 1
fn poly(f: usize, x: [f64; 3], l: f64) -> f64 {
    (0..3)
        .map(|a| {
            let u = x[a] / l;
            let c = |k: usize| (((f * 7 + a * 3 + k * 5) % 11) as f64 - 5.0) / 5.0;
            1.3 + u * (c(1) + u * (c(2) + u * c(3)))
        })
        .product()
}

fn fill(t: &mut RefinedTree, l: f64) {
    for nd in t.levels.iter_mut().flatten() {
        let (n, o) = (nd.grid.n(), nd.origin);
        let pts: Vec<[f64; 3]> = (0..n * n * n).map(|p| nd.grid.point(p / (n * n), p / n % n, p % n)).collect();
        let st = nd.grid.raw().len() / pts.len();
        for (p, row) in nd.grid.raw_mut().chunks_mut(st).enumerate() {
            let x = std::array::from_fn(|a| pts[p][a] + o[a]);
            row.iter_mut().enumerate().for_each(|(f, v)| *v = poly(f, x, l));
        }
    }
}

/// nesting, alignment, no overlap (tolerance relative to the spacing); the largest error of the data
fn check(t: &RefinedTree, l: f64, data: bool) -> Result<f64, String> {
    for (lev, nodes) in t.levels.iter().enumerate().skip(1) {
        for (i, nd) in nodes.iter().enumerate() {
            let p = t.levels[lev - 1].get(nd.parent).ok_or(format!("level {lev} box {i}: parent {} does not exist", nd.parent))?;
            let hp = p.grid.h();
            for a in 0..3 {
                let d = nd.origin[a] - p.origin[a];
                if ((d / hp) - (d / hp).round()).abs() > 1e-7 {
                    return Err(format!("level {lev} box {i}: off the parent's points by {:e} cells", (d / hp) - (d / hp).round()));
                }
                if d.abs() + nd.half_width() > p.half_width() - 4.0 * hp + 1e-7 * hp {
                    return Err(format!("level {lev} box {i}: margin to the parent {:.3} cells", (p.half_width() - d.abs() - nd.half_width()) / hp));
                }
            }
            for (j, o) in nodes.iter().enumerate().skip(i + 1) {
                if (0..3).all(|a| (nd.origin[a] - o.origin[a]).abs() < nd.half_width() + o.half_width() - 1e-7 * hp) {
                    return Err(format!("level {lev}: boxes {i} and {j} overlap"));
                }
            }
        }
    }
    let mut e: f64 = 0.0;
    if data {
        for nd in t.levels.iter().flatten() {
            let n = nd.grid.n();
            let st = nd.grid.raw().len() / (n * n * n);
            for (p, row) in nd.grid.raw().chunks(st).enumerate() {
                let y = nd.grid.point(p / (n * n), p / n % n, p % n);
                let x = std::array::from_fn(|a| y[a] + nd.origin[a]);
                for f in [0, 7, 21] {
                    e = e.max((row[f] - poly(f, x, l)).abs());
                }
            }
        }
    }
    Ok(e)
}

fn fuzz(cases: usize, seed: u64) {
    let mut r = Rng(seed);
    let (mut ops, mut merges, mut stopped, mut lost_silent, mut lost_cases, mut refused, mut worst) = (0, 0, 0, 0usize, 0usize, 0, 0.0f64);
    let mut stops: std::collections::BTreeMap<String, usize> = Default::default();
    let mut bad: Vec<String> = vec![];
    for case in 0..cases {
        let (n, nc) = (r.pick(&[41, 49]), r.pick(&[9, 13, 17]));
        let (levels, split) = (r.pick(&[4, 5]), r.pick(&[1, 2, 3]));
        let h0 = [1.0, 0.8, 0.3, 2.0, 1.0 / 3.0][r.pick(&[0, 1, 2, 3, 4])];
        let big = 0.5 * (n - 1) as f64 * h0;
        let k = r.pick(&[2, 3, 4]);
        let c: [f64; 3] = std::array::from_fn(|_| if r.u() < 0.5 { 0.0 } else { 0.37 * h0 * r.s() });
        let reach = 0.3 * big / (1 << (split - 1)) as f64;
        let mut p: Vec<[f64; 3]> = (0..k).map(|_| std::array::from_fn(|a| c[a] + reach * r.s())).collect();
        let lay = RefinedTree::puncture_layout(n, nc, h0, levels, split, c, &p);
        let Ok(mut t) = RefinedTree::new(lay) else {
            refused += 1;
            continue;
        };
        fill(&mut t, big);
        let hf = h0 / (1 << (levels - 1)) as f64;
        // the largest step of a hole per coarse step: speed up to 0.5 at Courant number 0.25
        let vmax = 0.125 * h0 * r.u();
        let mut v: Vec<[f64; 3]> = p.iter().map(|_| std::array::from_fn(|_| vmax * r.s())).collect();
        let mut lost = vec![false; k];
        for step in 0..60 {
            for (q, w) in p.iter_mut().zip(&mut v) {
                for a in 0..3 {
                    q[a] += w[a];
                    if (q[a] - c[a]).abs() > reach {
                        w[a] = -w[a];
                    }
                    if r.u() < 0.05 {
                        w[a] = vmax * r.s();
                    }
                }
            }
            let before: usize = t.levels.iter().map(|l| l.len()).sum();
            ops += 1;
            match t.follow(split.saturating_sub(r.pick(&[0, 1])).max(1), &p) {
                Err(e) => {
                    stopped += 1;
                    *stops.entry(e.to_string().chars().filter(|c| !c.is_ascii_digit()).take(60).collect()).or_default() += 1;
                    break;
                }
                Ok(_) => {}
            }
            let after: usize = t.levels.iter().map(|l| l.len()).sum();
            merges += before - after;
            match check(&t, big, step % 6 == 5 || before != after) {
                Ok(e) => worst = worst.max(e),
                Err(e) => {
                    bad.push(format!("case {case} step {step}: {e}"));
                    break;
                }
            }
            for (i, q) in p.iter().enumerate() {
                let inside = t.levels[levels - 1].iter().any(|nd| nd.contains(*q));
                if !inside && !lost[i] {
                    lost[i] = true;
                    lost_silent += 1;
                }
            }
        }
        lost_cases += lost.iter().any(|l| *l) as usize;
        let _ = hf;
    }
    println!("follow: {cases} cases ({refused} layouts refused), {ops} updates, {merges} merges, largest error of the tri-cubic data {worst:.1e}");
    println!("  broken invariants: {}{}", bad.len(), bad.iter().take(5).map(|b| format!("\n    {b}")).collect::<String>());
    println!("  runs stopped with an error: {stopped} {stops:?}");
    println!("  holes that ended up outside every finest box with no message: {lost_silent} (in {lost_cases} cases)");
}

fn regrid(cases: usize, seed: u64) {
    let mut r = Rng(seed);
    let (mut ops, mut clipped, mut uncovered, mut capped, mut refused, mut worst, mut changed, mut nondet) = (0, 0, 0, 0, 0, 0.0f64, 0, 0);
    let mut bad: Vec<String> = vec![];
    let mut errs: std::collections::BTreeMap<String, usize> = Default::default();
    for case in 0..cases {
        let (n, levels) = (r.pick(&[33, 41]), r.pick(&[3, 4]));
        let h0 = [1.0, 0.8, 0.3][r.pick(&[0, 1, 2])];
        let big = 0.5 * (n - 1) as f64 * h0;
        let k = r.pick(&[1, 2, 3, 4, 5]);
        let lay = (0..levels).map(|l| vec![(Z4cGrid::new(if l == 0 { n } else { 17 }, h0 / (1 << l) as f64, Z4cBoundary::Sommerfeld), [0.0; 3])]).collect();
        let mut t = RefinedTree::new(lay).unwrap();
        fill(&mut t, big);
        let s = RegridSettings { criterion: RefineCriterion::parse("none").unwrap(), buffer: r.pick(&[0, 1, 2, 3]), min_box: r.pick(&[9, 13]), max_boxes: r.pick(&[4, 8]), ..RegridSettings::default() };
        let pts = r.pick(&[9, 13, 17]);
        let mut p: Vec<[f64; 3]> = (0..k).map(|_| std::array::from_fn(|_| 0.6 * big * r.s())).collect();
        for step in 0..12 {
            p.iter_mut().for_each(|q| q.iter_mut().for_each(|x| *x = (*x + 0.5 * h0 * r.s()).clamp(-0.8 * big, 0.8 * big)));
            let tg = PunctureTags { positions: p.clone(), points: pts };
            ops += 1;
            let plan = |t: &RefinedTree| t.plan_regrid(&s, Some(&tg)).map(|p| format!("{:?}", t.levels.len()) + &format!("{}", std::mem::size_of_val(&p)));
            let _ = plan;
            let mut t2_layout = None;
            if step == 5 {
                // the same regrid with another number of threads: same boxes, same bits
                let mut t2 = RefinedTree::new(t.levels.iter().map(|l| l.iter().map(|nd| (nd.grid.clone(), nd.origin)).collect()).collect()).unwrap();
                let pool = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
                pool.install(|| t2.regrid(&s, Some(&tg))).ok();
                t2_layout = Some(t2);
            }
            let rep = match t.regrid(&s, Some(&tg)) {
                Ok(rep) => rep,
                Err(e) => {
                    refused += 1;
                    *errs.entry(e.to_string().chars().filter(|c| !c.is_ascii_digit()).take(80).collect()).or_default() += 1;
                    break;
                }
            };
            if let Some(t2) = t2_layout {
                let same = t.levels.iter().flatten().zip(t2.levels.iter().flatten()).all(|(a, b)| a.origin == b.origin && a.grid.raw().iter().zip(b.grid.raw()).all(|(x, y)| x.to_bits() == y.to_bits()));
                nondet += (!same) as usize;
            }
            changed += rep.changed as usize;
            clipped += rep.clipped;
            match check(&t, big, rep.changed) {
                Ok(e) => worst = worst.max(e),
                Err(e) => {
                    bad.push(format!("case {case} step {step}: {e}"));
                    break;
                }
            }
            if rep.clipped == 0 {
                let full = t.levels.iter().any(|l| l.len() >= s.max_boxes);
                let miss = p.iter().filter(|q| !t.levels[levels - 1].iter().any(|nd| nd.contains(**q))).count();
                if full { capped += miss } else { uncovered += miss }
            }
        }
    }
    println!("regrid: {cases} cases, {ops} regrids ({changed} changed the boxes), clipped boxes {clipped}, errors {refused} {errs:?}");
    println!("  largest error of the tri-cubic data {worst:.1e}; other bits with 1 thread: {nondet}; broken invariants: {}{}", bad.len(), bad.iter().take(6).map(|b| format!("\n    {b}")).collect::<String>());
    println!("  tagged centres outside every finest box though nothing was reported as clipped: {uncovered} (and {capped} at the limit of max_boxes)");
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let cases = a.get(1).map_or(150, |v| v.parse().unwrap());
    if a.len() > 2 && a[2] == "mutant" {
        mutant();
        return;
    }
    if a.len() > 2 && a[2] == "spiral" {
        spiral();
        return;
    }
    if a.len() > 2 && a[2] == "last" {
        last();
        return;
    }
    if a.len() > 2 {
        fuzz(cases, 1);
        fuzz(cases, 99);
        more();
        return;
    }
    fuzz(cases, 1);
    fuzz(cases, 99);
    regrid(cases, 5);
    single();
}

/// single questions
fn single() {
    let flat = |x: [f64; 3]| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0 + 0.1 * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])).exp(), [0.0; 3]);
    let p = Z4cParams::default();
    // 1. does a small box act on its parent?
    for nc in [9usize, 13, 17] {
        let run = |boxes: usize| {
            let mut lay = vec![vec![(Z4cGrid::new(25, 0.4, Z4cBoundary::Sommerfeld), [0.0; 3])]];
            if boxes > 1 {
                lay.push(vec![(Z4cGrid::new(nc, 0.2, Z4cBoundary::Sommerfeld), [0.0; 3])]);
            }
            let mut t = RefinedTree::new(lay).unwrap();
            t.fill_from_adm(flat);
            (0..4).for_each(|_| t.step(0.1, &p, 0.1));
            t.levels[0][0].grid.raw().to_vec()
        };
        let (u, v) = (run(1), run(2));
        println!("box of {nc} points: coarse values changed by the refined box after 4 steps: {}", u.iter().zip(&v).filter(|(a, b)| a.to_bits() != b.to_bits()).count());
    }
    // 2. exact margin of four parent cells, at growing distance from the origin
    let mut r = Rng(3);
    for size in [100.0, 1e3, 3e3, 1e4, 3e4, 1e5] {
        let (mut bad, mut tot) = (0, 0);
        for _ in 0..400 {
            let h0 = size / 40.0 * (0.8 + 0.4 * r.u());
            let c: [f64; 3] = std::array::from_fn(|_| 0.0);
            // 81 points: half-width 40 cells; child 41 points of h0/2: half-width 10 cells, so at most 26 cells off the middle
            let o: [f64; 3] = std::array::from_fn(|a| c[a] + if a == 0 { 26.0 * h0 } else { (20.0 * r.s()).round() * h0 });
            // only the arithmetic of `fits` (refinement_tree.rs:112): |d| + hc <= hp_half - 4 hp + 1e-12
            let (hc, hp_half) = (0.5 * 40.0 * (0.5 * h0), 0.5 * 80.0 * h0);
            let d: [f64; 3] = std::array::from_fn(|a| o[a] - c[a]);
            tot += 1;
            bad += !d.iter().all(|x: &f64| x.abs() + hc <= hp_half - 4.0 * h0 + 1e-12) as usize;
        }
        println!("box exactly at the allowed margin, half-width of the parent {size:e}: refused {bad} of {tot}");
    }
    // 3. two holes merge their boxes and part again
    let lay = RefinedTree::puncture_layout(41, 21, 1.0, 5, 2, [0.0; 3], &[[-3.0, 0.02, 0.01], [3.0, 0.02, 0.01]]);
    let mut t = RefinedTree::new(lay).unwrap();
    let mut line = String::new();
    for k in 0..=32 {
        let d = if k <= 13 { 3.0 - 0.2 * k as f64 } else { 0.4 + 0.2 * (k - 13) as f64 };
        let ps = [[-d, 0.02, 0.01], [d, 0.02, 0.01]];
        if let Err(e) = t.follow(2, &ps) {
            line += &format!(" stop at {d:.1}: {e}");
            break;
        }
        if k % 4 == 1 || k == 32 {
            line += &format!(" {d:.1}:{}/{}", t.finest_at(ps[0]).0, t.finest_at(ps[1]).0);
        }
    }
    println!("two holes approach and part (half separation: finest level of each, 4 is the finest):{line}; boxes per level {:?}", t.levels.iter().map(|l| l.len()).collect::<Vec<_>>());
    // 4. how often boxes move in the orbit of the R1 run (h0 = 2, 81 points, 7 levels, chains of 45 points from level 4)
    let rr = 3.257;
    for (om, name) in [(0.055, "R1 at the start, speed 0.18"), (0.1, "late inspiral, speed 0.33")] {
        let at = |t: f64| { let (s, c) = (om * t as f64).sin_cos(); [[rr * c, rr * s, 0.004], [-rr * c, -rr * s, 0.004]] };
        // (small boxes of the same half-widths in cells would move alike; the fields are not needed, so 81 -> 81 with no data)
        let mut t = RefinedTree::new(RefinedTree::puncture_layout(81, 45, 2.0, 7, 4, [0.0; 3], &at(0.0))).unwrap();
        let steps = 200;
        let mut linear = [0usize; 7];
        for k in 1..=steps {
            let before: Vec<Vec<[f64; 3]>> = t.levels.iter().map(|l| l.iter().map(|n| n.origin).collect()).collect();
            t.follow(4, &at(0.5 * k as f64)).unwrap();
            for l in 1..7 {
                if t.levels[l].iter().zip(&before[l]).any(|(a, b)| a.origin != *b) {
                    linear[l] += 1;
                }
            }
        }
        let l: Vec<String> = (4..7).map(|l| format!("level {l} moves in {} of {steps} coarse steps{}", linear[l], if l < 6 { format!(" (its children: {:.1} % of the parent steps linear)", 100.0 * linear[l] as f64 / (steps << l) as f64) } else { String::new() })).collect();
        println!("{name}: {}", l.join("; "));
    }
    // 5. adaptive: a tagged ball of radius 0.15 box widths moving at speed v; coarse steps at which its centre region sticks out of a level
    for v in [0.1, 0.3, 0.5, 1.0] {
        let h0 = 1.0;
        let lay = (0..5).map(|l| vec![(Z4cGrid::new(if l == 0 { 61 } else { 17 }, h0 / (1 << l) as f64, Z4cBoundary::Sommerfeld), [-12.0, 0.0, 0.0])]).enumerate().map(|(l, mut v)| { if l == 0 { v[0].1 = [0.0; 3] } v }).collect();
        let mut t = RefinedTree::new(lay).unwrap();
        let s = RegridSettings { criterion: RefineCriterion::parse("none").unwrap(), ..RegridSettings::default() };
        let mut out = [0usize; 5];
        let mut x = -12.0;
        let steps = 64;
        for k in 0..steps {
            // every = 4 coarse steps (the default), as in the run loop
            if k % 4 == 0 {
                let c = x;
                // on every level the object needs 3 cells of the level about its centre
                let tg = move |_l: usize, y: [f64; 3], h: f64| (y[0] - c).abs() <= 3.0 * h && y[1].abs() <= 3.0 * h && y[2].abs() <= 3.0 * h;
                t.regrid(&s, Some(&tg)).unwrap();
            }
            x += v * 0.25 * h0;
            for l in 1..5 {
                let hp = h0 / (1 << (l - 1)) as f64;
                let need = [[x - 3.0 * hp, 0.0, 0.0], [x + 3.0 * hp, 0.0, 0.0]];
                if !need.iter().all(|q| t.levels[l].iter().any(|nd| nd.contains(*q))) {
                    out[l] += 1;
                }
            }
        }
        println!("adaptive, defaults (every 4, buffer 2), speed {v}: share of the coarse steps in which the tagged region sticks out of level 1..4: {:?} %", out[1..].iter().map(|o| 100 * o / steps).collect::<Vec<_>>());
    }
}

fn more() {
    // 6. passes of regridding until a hole away from the centre has its finest box (the runner makes at most four before the data are set)
    for levels in [4usize, 5, 6, 7] {
        for (what, off) in [("hole at (4.03, 0.02, 0.01)", 4.03), ("hole at (9.03, 0.02, 0.01)", 9.03)] {
            let n = 41;
            let lay = (0..levels).map(|l| vec![(Z4cGrid::new(n, 1.0 / (1 << l) as f64, Z4cBoundary::Sommerfeld), [0.0; 3])]).collect();
            let mut t = RefinedTree::new(lay).unwrap();
            let s = RegridSettings { criterion: RefineCriterion::parse("none").unwrap(), ..RegridSettings::default() };
            let p = [off, 0.02, 0.01];
            let tg = PunctureTags { positions: vec![p], points: 17 };
            let mut line = String::new();
            for _ in 0..8 {
                let rep = t.regrid(&s, Some(&tg)).unwrap();
                line += &format!(" {}{}", t.finest_at(p).0, if rep.changed { "" } else { "*" });
            }
            println!("{levels} levels of {n} points, h0 = 1, {what}: finest level at the hole after pass 1, 2, ..:{line} (wanted {}; * = pass changed nothing)", levels - 1);
        }
    }
    // 7. a fast hole and many levels
    for (levels, nc) in [(8usize, 17usize), (9, 17), (9, 33), (10, 33)] {
        for v in [0.3, 0.5] {
            let mut t = RefinedTree::new(RefinedTree::puncture_layout(33, nc, 2.0, levels, 1, [0.0; 3], &[[0.004, 0.004, 0.004]])).unwrap();
            let mut msg = String::from("no message");
            let mut x = 0.004;
            for k in 0..10 {
                x += v * 0.5;
                if let Err(e) = t.follow(1, &[[x, 0.004, 0.004]]) {
                    msg = format!("step {k}: {e}");
                    break;
                }
            }
            println!("{levels} levels, chain boxes of {nc} points, speed {v}, 10 coarse steps: finest level at the hole {} of {} ({msg})", t.finest_at([x, 0.004, 0.004]).0, levels - 1);
        }
    }
    // 8. merging: which box's value does a point take that lies in the band of one and inside the other?
    let ps = [[-1.6, 0.02, 0.01], [1.6, 0.02, 0.01]];
    let mut t = RefinedTree::new(RefinedTree::puncture_layout(41, 17, 1.0, 3, 1, [0.0; 3], &ps)).unwrap();
    println!("before: {:?}", t.levels.iter().map(|l| l.iter().map(|n| (n.origin[0], n.half_width())).collect::<Vec<_>>()).collect::<Vec<_>>());
    let l = 2;
    let (o, hw) = (t.levels[l].iter().map(|n| n.origin).collect::<Vec<_>>(), t.levels[l][0].half_width());
    for (i, nd) in t.levels[l].iter_mut().enumerate() {
        let n = nd.grid.n();
        let st = nd.grid.raw().len() / (n * n * n);
        for (p, row) in nd.grid.raw_mut().chunks_mut(st).enumerate() {
            let q = [p / (n * n), p / n % n, p % n];
            let band = q.iter().any(|v| *v < 3 || *v >= n - 3);
            row.fill(if band { 10.0 + i as f64 } else { i as f64 });
        }
    }
    let q = [[-0.9, 0.02, 0.01], [0.9, 0.02, 0.01]];
    let r = t.follow(1, &q);
    let h = t.levels[l][0].grid.h();
    if t.levels[l].len() == 1 {
        let nd = &t.levels[l][0];
        let n = nd.grid.n();
        let (mut both, mut from_band) = (0, 0);
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let y = nd.grid.point(ix, iy, iz);
                    let x: [f64; 3] = std::array::from_fn(|a| y[a] + nd.origin[a]);
                    let inner = |i: usize| (0..3).all(|a| (x[a] - o[i][a]).abs() <= hw - 3.0 * h + 1e-9);
                    let inside = |i: usize| (0..3).all(|a| (x[a] - o[i][a]).abs() <= hw + 1e-9);
                    if (inside(0) && !inner(0) && inner(1)) || (inside(1) && !inner(1) && inner(0)) {
                        both += 1;
                        from_band += (nd.grid.get(ix, iy, iz, 0) >= 10.0) as usize;
                    }
                }
            }
        }
        println!("merge {r:?}: points in the band of one box and inside the other {both}, of them filled with the band's value {from_band}");
    } else {
        println!("no merge: {r:?} {:?}", t.levels[l].len());
    }
}

fn last() {
    use numerical_relativity::run::{runfile, runner};
    // 9. the runner's own start of an adaptive run
    for (levels, d) in [(6usize, 10.03), (7, 10.03), (8, 10.03), (7, 5.03)] {
        let text = format!("format = 2\n[grid]\nspacing = 2.0\npoints = 41\nlevels = {levels}\nadaptive = true\ncriterion = \"none\"\npuncture_points = 17\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 0.5\nposition = [-{d}, 0.02, 0.01]\n[[initial_data.puncture]]\nmass = 0.5\nposition = [{d}, 0.02, 0.01]\n[gauge]\ninitial_lapse = \"pre-collapsed\"\n[evolution]\nt_end = 1.0\n");
        let rf = match runfile::parse(&text) { Ok(r) => r, Err(e) => { println!("run file refused: {e}"); continue; } };
        println!("adaptive run file, {levels} levels of 41 points, h0 = 2, holes at +-{d}: roemer check says {:?}", runner::check_layout(&rf).map_err(|e| e.to_string()));
        match runner::build(&rf) {
            Ok(t) => println!("  built: finest level at the holes {} and {} of {}; boxes per level {:?}", t.finest_at([-d, 0.02, 0.01]).0, t.finest_at([d, 0.02, 0.01]).0, levels - 1, t.levels.iter().map(|l| l.len()).collect::<Vec<_>>()),
            Err(e) => println!("  build: {e}"),
        }
    }
    // 10. the ignored test pulse_through_the_interface_converges, with the history dropped before every step (mutant: linear in time)
    use numerical_relativity::spacetime::z4c::Z_ALPHA;
    let pulse = |x: [f64; 3]| {
        let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0 + 0.02 * (-r2).exp(), [0.0; 3])
    };
    let params = Z4cParams::default();
    for (name, drop) in [("as it is", 0usize), ("history dropped before every step (linear in time)", 1), ("history dropped before every 2nd step", 2)] {
        let run = |n: usize, h0: f64| {
            let lay = (0..2).map(|l| vec![(Z4cGrid::new(n, h0 / (1 << l) as f64, Z4cBoundary::Sommerfeld), [0.0; 3])]).collect();
            let mut r = RefinedTree::new(lay).unwrap();
            r.fill_from_adm(pulse);
            let mut u = Z4cGrid::new(2 * n - 1, h0 / 2.0, Z4cBoundary::Sommerfeld);
            u.fill_from_adm(pulse);
            let dt = 0.25 * h0;
            for k in 0..(2.0 / dt).round() as usize {
                if drop > 0 && k % drop == 0 {
                    r.set_older(1, 0, None);
                }
                r.step(dt, &params, 0.1);
                (0..2).for_each(|_| u.step_rk4(0.5 * dt, &params, 0.1));
            }
            let f = &r.levels[1][0].grid;
            let (nf, off) = (f.n(), (u.n() - f.n()) / 2);
            let mut d = 0.0f64;
            for i in 3..nf - 3 {
                for j in 3..nf - 3 {
                    for k in 3..nf - 3 {
                        d = d.max((f.get(i, j, k, Z_ALPHA) - u.get(i + off, j + off, k + off, Z_ALPHA)).abs());
                    }
                }
            }
            d
        };
        let (d1, d2) = (run(17, 0.5), run(33, 0.25));
        println!("pulse_through_the_interface_converges, {name}: {d1:.2e} -> {d2:.2e}, order {:.2}: the test {}", (d1 / d2).log2(), if (d1 / d2).log2() > 3.0 && d2 < 1e-4 { "passes" } else { "fails" });
    }
}

/// 11. a slow circular inspiral on the inner levels of the R1 layout (45-point chains of half-width 2.75 and 1.375 in an 81-point box of half-width 10)
fn spiral() {
    for (q, d0, d1, turns) in [(1.0f64, 8.4, 7.2, 1.5), (1.0, 6.51, 5.4, 1.5), (2.0, 8.4, 7.2, 1.5)] {
        let at = |d: f64, ph: f64| { let (r1, r2) = (d / (1.0 + q), d * q / (1.0 + q)); let (s, c) = ph.sin_cos(); [[r1 * c, r1 * s, 0.004], [-r2 * c, -r2 * s, 0.004]] };
        let steps = 240;
        let mut t = RefinedTree::new(RefinedTree::puncture_layout(81, 45, 0.5, 4, 2, [0.0; 3], &at(d0, 0.0))).unwrap();
        let (mut msg, mut low, mut merged) = (String::from("no error"), String::new(), String::new());
        for k in 1..=steps {
            let f = k as f64 / steps as f64;
            let (d, ph) = (d0 + (d1 - d0) * f, turns * std::f64::consts::TAU * f);
            let ps = at(d, ph);
            if let Err(e) = t.follow(2, &ps) {
                msg = format!("STOP at separation {d:.2}, angle {:.0} degrees: {e}", ph.to_degrees() % 360.0);
                break;
            }
            if merged.is_empty() && t.levels[2].len() == 1 {
                merged = format!("level 2 merged at separation {d:.2}, angle {:.0}, new half-width {:.2}; ", ph.to_degrees() % 360.0, t.levels[2][0].half_width());
            }
            let l = [t.finest_at(ps[0]).0, t.finest_at(ps[1]).0];
            if l != [3, 3] && low.is_empty() {
                low = format!("; finest level {l:?} instead of 3 from separation {d:.2}, angle {:.0} on", ph.to_degrees() % 360.0);
            }
        }
        println!("mass ratio {q}, separation {d0} to {d1} in {turns} turns: {merged}{msg}{low}; boxes per level at the end {:?}", t.levels.iter().map(|l| l.len()).collect::<Vec<_>>());
    }
}

/// 12. pulse_through_the_interface_converges with the older state dropped before every step: bounds from the difference to the unchanged program and
/// the unchanged program's own numbers against the uniform grid (1.59e-4 and 6.52e-6, out_last.txt)
fn mutant() {
    use numerical_relativity::spacetime::z4c::Z_ALPHA;
    let pulse = |x: [f64; 3]| {
        let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0 + 0.02 * (-r2).exp(), [0.0; 3])
    };
    let p = Z4cParams::default();
    let run = |n: usize, h0: f64, drop: bool| {
        let mut r = RefinedTree::new((0..2).map(|l| vec![(Z4cGrid::new(n, h0 / (1 << l) as f64, Z4cBoundary::Sommerfeld), [0.0; 3])]).collect()).unwrap();
        r.fill_from_adm(pulse);
        let dt = 0.25 * h0;
        for _ in 0..(2.0 / dt).round() as usize {
            if drop {
                r.set_older(1, 0, None);
            }
            r.step(dt, &p, 0.1);
        }
        let g = &r.levels[1][0].grid;
        let m = g.n();
        let mut v = vec![];
        for i in 3..m - 3 { for j in 3..m - 3 { for k in 3..m - 3 { v.push(g.get(i, j, k, Z_ALPHA)); } } }
        v
    };
    let mut d = vec![];
    for (n, h0, now) in [(17usize, 0.5, 1.59e-4), (33, 0.25, 6.52e-6)] {
        let (a, b) = (run(n, h0, false), run(n, h0, true));
        let e = a.iter().zip(&b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max);
        println!("{n} points: program against program without history: {e:.2e}; so the mutant's error against the uniform grid lies in {:.2e} .. {:.2e} (unchanged: {now:.2e})", (now - e).max(0.0f64), now + e);
        d.push((now, e));
    }
    println!("order of the mutant at least {:.2}, at most {:.2}; the test asks for more than 3 and an error below 1e-4", ((d[0].0 - d[0].1) / (d[1].0 + d[1].1)).log2(), ((d[0].0 + d[0].1) / (d[1].0 - d[1].1).max(1e-12)).log2());
}
