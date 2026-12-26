//! Probe A: random refinement trees in blocks on several emulated cards against the processor's tree, bit for bit.
//! With my copy of the GPU crate (its internals public, else unchanged): cuts at any points, any card for any block.
use numerical_relativity::mesh::refinement_tree::{FollowTarget, RefineCriterion, RefinedTree, RegridSettings};
use numerical_relativity::run::runner::RefinedStepper;
use numerical_relativity::spacetime::matter::{Matter, Maxwell, MaxwellCleaning};
use numerical_relativity::spacetime::z4c::*;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::multi::cuts::{along_curve, Brick};
use numerical_relativity_gpu::multi::cuts::Cuts;
use numerical_relativity_gpu::multi::layout::{BoxAt, LevelPlan};
use numerical_relativity_gpu::multi::machine::Machine;
use numerical_relativity_gpu::multi::tree::{Shape, Values};
use numerical_relativity_gpu::multi::{BlockedTree, Options};
use numerical_relativity_gpu::{device, Gpu};
use std::cell::Cell;
use std::sync::Arc;
use std::time::Instant;

struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ 0x1234_5678_9abc_def1)
    }
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn pick<T: Copy>(&mut self, v: &[T]) -> T {
        v[self.below(v.len())]
    }
    fn chance(&mut self, p: f64) -> bool {
        self.unit() < p
    }
}

thread_local! {
    static ASSIGN: Cell<(u64, usize)> = const { Cell::new((0, 0)) };
}

/// Scattered, all on one, alternating, one card left out, by the curve: chosen by the seed.
fn random_assign(blocks: &[Brick], speeds: &[f64]) -> Vec<usize> {
    let (seed, mode) = ASSIGN.get();
    let k = speeds.len();
    let mut r = Rng::new(seed ^ blocks.len() as u64);
    match mode {
        0 => blocks.iter().map(|_| r.below(k)).collect(),
        1 => vec![r.below(k); blocks.len()],
        2 => (0..blocks.len()).map(|i| i % k).collect(),
        3 => {
            let out = r.below(k);
            blocks.iter().map(|_| loop {
                let c = r.below(k);
                if c != out || k == 1 {
                    break c;
                }
            }).collect()
        }
        _ => along_curve(blocks, speeds),
    }
}

/// Boxes per level: (points, spacing, centre), of different sizes, some of them close to each other.
fn layout(r: &mut Rng, levels: usize) -> Vec<Vec<(usize, f64, [f64; 3])>> {
    let h0 = 0.8;
    let small = std::env::var("SMALL").is_ok();
    let n0 = if levels == 1 { 7 + r.below(if small { 20 } else { 35 }) } else if small { r.pick(&[17usize, 21, 21, 25]) } else { r.pick(&[17usize, 21, 25, 29, 33, 37]) };
    let c0 = if r.chance(0.5) { [0.0; 3] } else { [0.3, -0.7, 0.1] };
    let mut all = vec![vec![(n0, h0, c0)]];
    for l in 1..levels {
        let hp = h0 / (1u64 << (l - 1)) as f64;
        let h = hp / 2.0;
        let mut here: Vec<(usize, f64, [f64; 3], usize)> = Vec::new();
        let want = r.pick(&[1usize, 1, 2, 2, 3, 4]);
        for _ in 0..60 {
            if here.len() == want {
                break;
            }
            let p = r.below(all[l - 1].len());
            let (pn, _, pc) = all[l - 1][p];
            let n = if small { r.pick(&[9usize, 13, 17, 17, 21, 25]) } else { r.pick(&[9usize, 9, 13, 13, 17, 21, 25, 29]) };
            // |d| + half <= parent half - 4 cells, in parent cells
            let room = ((pn - 1) as i64 / 2) - 4 - ((n - 1) as i64 / 4);
            if room < 0 {
                continue;
            }
            let d: [i64; 3] = std::array::from_fn(|_| r.below(2 * room as usize + 1) as i64 - room);
            let c: [f64; 3] = std::array::from_fn(|a| pc[a] + d[a] as f64 * hp);
            let half = |n: usize| (n - 1) as f64 / 2.0 * h;
            // (boxes that overlap would merge: leave them out)
            if here.iter().any(|b| (0..3).all(|a| (b.2[a] - c[a]).abs() <= half(b.0) + half(n) + 1e-9)) {
                continue;
            }
            here.push((n, h, c, p));
        }
        if here.is_empty() {
            break;
        }
        all.push(here.into_iter().map(|b| (b.0, b.1, b.2)).collect());
    }
    all
}

fn tree(l: &[Vec<(usize, f64, [f64; 3])>], matter: &Option<Arc<dyn Matter>>, newrad: Option<f64>, seed: u64) -> Result<RefinedTree, String> {
    let grid = |n: usize, h: f64| match matter {
        Some(m) => Z4cGrid::new_with_matter(n, h, Z4cBoundary::Sommerfeld, m.clone()),
        None => Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld),
    };
    let mut t = RefinedTree::new(l.iter().map(|b| b.iter().map(|b| (grid(b.0, b.1), b.2)).collect()).collect()).map_err(|e| e.to_string())?;
    t.levels[0][0].grid.set_radpower(newrad);
    t.fill_from_adm(|x| {
        let a = (-((x[0] - 1.0).powi(2) + x[1] * x[1] + 0.5 * x[2] * x[2]) / 9.0).exp();
        let b = (-((x[0] + 2.0).powi(2) + (x[1] - 0.5).powi(2) + x[2] * x[2]) / 4.0).exp();
        ([1.0 + 0.02 * a, 0.004 * b, 0.0, 1.0 + 0.01 * b, -0.003 * a, 1.0], [0.01 * b, 0.0, 0.002 * a, 0.0, 0.0, -0.01 * a], 1.0 - 0.05 * a, [0.03 + 0.02 * a, -0.02 + 0.03 * b, 0.015])
    });
    // every value its own noise: a halo point that is not the latest one shows
    let mut r = Rng::new(seed ^ 0xabcdef);
    for v in t.levels.iter_mut().flatten().flat_map(|b| b.grid.raw_mut().iter_mut()) {
        *v += 1e-5 * (r.unit() - 0.5);
    }
    Ok(t)
}

fn copy_of(from: &RefinedTree, blank: impl Fn() -> RefinedTree) -> RefinedTree {
    let mut to = blank();
    let layout: Vec<Vec<(usize, [f64; 3], usize)>> = from.levels.iter().map(|l| l.iter().map(|b| (b.grid.n(), b.origin, b.parent)).collect()).collect();
    to.set_layout(&layout).unwrap();
    for l in 0..from.levels.len() {
        for i in 0..from.levels[l].len() {
            to.levels[l][i].grid.raw_mut().copy_from_slice(from.levels[l][i].grid.raw());
            to.set_older(l, i, from.older(l, i).map(|o| o.to_vec()));
        }
    }
    to.t = from.t;
    to
}

/// (values that differ, values, values of the reference that are not finite); a layout that differs is an error.
fn differ(a: &RefinedTree, b: &RefinedTree) -> Result<(usize, usize, usize), String> {
    let (mut d, mut n, mut bad) = (0, 0, 0);
    let mut cmp = |x: &[f64], y: &[f64]| {
        n += x.len();
        d += x.iter().zip(y).filter(|(p, q)| p.to_bits() != q.to_bits()).count();
        bad += x.iter().filter(|v| !v.is_finite()).count();
    };
    for l in 0..a.levels.len() {
        if a.levels[l].len() != b.levels[l].len() {
            return Err(format!("level {l}: {} and {} boxes", a.levels[l].len(), b.levels[l].len()));
        }
        for i in 0..a.levels[l].len() {
            let (x, y) = (&a.levels[l][i], &b.levels[l][i]);
            if (x.origin, x.parent, x.grid.n()) != (y.origin, y.parent, y.grid.n()) {
                return Err(format!("box ({l}, {i}) lies elsewhere"));
            }
            cmp(x.grid.raw(), y.grid.raw());
            match (a.older(l, i), b.older(l, i)) {
                (Some(x), Some(y)) => cmp(x, y),
                (None, None) => {}
                _ => return Err(format!("box ({l}, {i}): one has a time history, the other none")),
            }
        }
    }
    Ok((d, n, bad))
}

/// Cut points of an axis of n points: none, or parts of at least 8 points at random places.
fn random_axis(r: &mut Rng, n: usize) -> Vec<usize> {
    let mut at = vec![0];
    while n - at[at.len() - 1] >= 16 && r.chance(0.75) {
        let last = at[at.len() - 1];
        let most = n - last - 8;
        // (thin parts often)
        let d = if r.chance(0.5) { 8 + r.below((most - 8).min(3) + 1) } else { 8 + r.below(most - 8 + 1) };
        at.push(last + d);
    }
    at.push(n);
    at
}

/// The tree on k cards with random cuts and cards; also what they are.
fn random_blocks(r: &mut Rng, t: &RefinedTree, k: usize, options: Options, newrad: bool) -> Result<(BlockedTree, String), String> {
    let nf = t.levels[0][0].grid.raw().len() / t.levels[0][0].grid.n().pow(3);
    let mut plans = Vec::new();
    let mut said = String::new();
    for level in &t.levels {
        let boxes: Vec<BoxAt> = level.iter().map(|b| BoxAt { n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect();
        let cuts: Vec<Cuts> = boxes.iter().map(|b| Cuts::at(std::array::from_fn(|_| random_axis(r, b.n)))).collect();
        said += &format!(" {:?}", cuts.iter().map(|c| c.starts().clone()).collect::<Vec<_>>());
        let mut plan = LevelPlan::on_cards(boxes, cuts, |own| random_assign(own, &vec![1.0; k]));
        plan.in_pieces = r.chance(0.7);
        said += &format!(" on {:?} {}", plan.cards(), if plan.in_pieces { "in pieces" } else { "whole" });
        plans.push(plan);
    }
    let z4c = numerical_relativity_gpu::multi::tree::kernels_of(t, None)?;
    let cards = BlockedTree::ready((0..k).map(Gpu::open).collect::<Result<Vec<_>, _>>()?, &z4c.1, 0)?;
    let names: Vec<_> = cards.iter().map(|c| (c.number, c.name.clone())).collect();
    let mut b = BlockedTree::empty(cards, names, nf, newrad, options, Some(Machine::of_saved(nf, k)), None)?;
    let has_older = (0..t.levels.len()).map(|l| (0..t.levels[l].len()).map(|i| t.older(l, i).is_some()).collect()).collect();
    b.build(&Shape { t: t.t, plans, has_older }, Values::Tree(t))?;
    Ok((b, said))
}

fn params(r: &mut Rng) -> (Z4cParams, f64) {
    let f = r.pick(&[Formulation::Z4c, Formulation::Z4c, Formulation::Ccz4, Formulation::Z4cc, Formulation::Bssn]);
    let mut p = Z4cParams::default().with_formulation(f);
    p = if f == Formulation::Bssn { p.with_damping(0.0, 0.0) } else { p.with_damping(0.05, 0.0) };
    if r.chance(0.3) && f != Formulation::Bssn {
        p = p.with_damping_divided_by_lapse(true);
    }
    if r.chance(0.3) {
        p = p.with_ko_shift_weight(8.0 / 3.0);
    }
    if r.chance(0.3) {
        p = p.with_dissipation_weight(DissipationWeight::SqrtChi);
    }
    if r.chance(0.4) {
        p = p.with_impose_algebraic_constraints(true);
    }
    if r.chance(0.2) && f == Formulation::Z4c {
        p = p.with_ricci_gamma(RicciGamma::FromMetric);
    }
    p = p.with_lapse(r.pick(&[Lapse::OnePlusLog, Lapse::OnePlusLog, Lapse::Harmonic, Lapse::Frozen]));
    p = p.with_shift(r.pick(&[Shift::gamma_driver(2.0), Shift::gamma_driver(2.0), Shift::GammaDriver { eta: 1.0, coefficient: DriverCoefficient::One }, Shift::Harmonic, Shift::Frozen]));
    (p, r.pick(&[0.0, 0.1, 0.4]))
}

fn case(seed: u64) -> Result<String, String> {
    let mut r = Rng::new(seed);
    let levels = 1 + r.below(4);
    let l = layout(&mut r, levels);
    let matter: Option<Arc<dyn Matter>> = match r.below(6) {
        0 => Some(Arc::new(Maxwell)),
        1 => Some(Arc::new(MaxwellCleaning::new(1.0))),
        _ => None,
    };
    let newrad = r.chance(0.6).then_some(1.0);
    let make = || tree(&l, &matter, newrad, seed).unwrap();
    let mut cpu = tree(&l, &matter, newrad, seed)?;
    let mut mirror = make();
    let (p, eps) = params(&mut r);
    let k = 1 + r.below(8);
    ASSIGN.set((seed, r.below(5)));
    let options = |r: &mut Rng| Options { block_points: if r.chance(0.8) { Some(8 + r.below(20)) } else { None }, assign: random_assign, pieces: r.pick(&[None, Some(true), Some(true), Some(false)]) };
    let mut o = options(&mut r);
    let order = r.chance(0.7).then(|| r.next() >> 8);
    device::run_ahead(order);
    let mut what = format!("seed {seed}: boxes {:?}, {} fields, newrad {newrad:?}, {k} cards, blocks {:?}, assign {}, pieces {:?}, order {order:?}, {:?} eps {eps}", l.iter().map(|b| b.iter().map(|b| b.0).collect::<Vec<_>>()).collect::<Vec<_>>(), 22 + matter.as_ref().map_or(0, |m| m.field_names().len()), o.block_points, ASSIGN.get().1, o.pieces, p.formulation);
    let (mut b, said) = random_blocks(&mut r, &mirror, k, o, newrad.is_some()).map_err(|e| format!("{what}: refused: {e}"))?;
    what += &said;
    let steps = 1 + r.below(3);
    let dt = 0.1;
    let mut done = String::new();
    for step in 0..steps {
        cpu.step(dt, &p, eps);
        b.step(dt, &p, eps).map_err(|e| format!("{what}: step {step}: {e}"))?;
        // a move toward one point or several, a regrid, a stop and a resumption
        match r.below(6) {
            0 | 1 if cpu.levels.len() > 1 => {
                let c = cpu.levels[1][0].origin;
                let mut q: Vec<[f64; 3]> = Vec::new();
                for n in cpu.levels[1..].iter().flatten() {
                    if r.chance(0.6) {
                        q.push(std::array::from_fn(|a| n.origin[a] + (r.unit() - 0.5) * 2.0));
                    }
                }
                if q.is_empty() {
                    q.push(c.map(|v| v + 0.5));
                }
                let from = 1 + r.below(cpu.levels.len() - 1);
                // (a move that the processor refuses leaves it half moved: such cases end here)
                let plan = cpu.plan_follow(from, FollowTarget::Punctures(&q));
                let mut trial = copy_of(&cpu, make);
                if trial.follow_to(from, FollowTarget::Punctures(&q)).is_ok() {
                    cpu.follow_to(from, FollowTarget::Punctures(&q)).unwrap();
                    b.follow(&mut mirror, from, FollowTarget::Punctures(&q)).map_err(|e| format!("{what}{done}: a move that the processor makes: {e}"))?;
                    done += match plan {
                        Some(p) if p.is_empty() => " -",
                        Some(_) => " move",
                        None => " merge",
                    };
                }
            }
            2 if cpu.levels.len() > 1 => {
                let s = RegridSettings { from: 1, criterion: RefineCriterion::LapseGradient, threshold: 0.002 + 0.004 * r.unit(), buffer: r.below(3), ..Default::default() };
                let mut trial = copy_of(&cpu, make);
                if trial.regrid(&s, None).is_ok() {
                    let e = cpu.regrid(&s, None).unwrap();
                    let g = RefinedStepper::regrid(&mut b, &mut mirror, &mut |t| t.regrid(&s, None)).map_err(|e| format!("{what}{done}: a regrid: {e}"))?;
                    if e != g {
                        return Err(format!("{what}{done}: regrid reports differ"));
                    }
                    done += if e.changed { " regrid" } else { " -" };
                }
            }
            3 => {
                b.download_into(&mut mirror)?;
                drop(b);
                let k = 1 + r.below(8);
                o = options(&mut r);
                ASSIGN.set((seed ^ 77, r.below(5)));
                let (new, said) = random_blocks(&mut r, &mirror, k, o, newrad.is_some()).map_err(|e| format!("{what}{done}: resumed on {k}: refused: {e}"))?;
                b = new;
                done += &format!(" resumed on {k}{said}");
            }
            _ => {}
        }
        b.download_into(&mut mirror)?;
        let (d, n, bad) = differ(&cpu, &mirror).map_err(|e| format!("{what}{done}: {e}"))?;
        if bad > 0 {
            what += &format!(" ({bad} not finite)");
            return Ok(format!("BLEW UP {what}"));
        }
        if d > 0 {
            return Err(format!("DIFFER {what}{done}: step {step}: {d} of {n}"));
        }
    }
    Ok(format!("{what}, {steps} steps{done}"))
}

fn main() {
    let a: Vec<u64> = std::env::args().skip(1).map(|v| v.parse().unwrap()).collect();
    let (first, count, seconds) = (a[0], a[1], a[2] as f64);
    let start = Instant::now();
    let (mut ok, mut bad, mut blew) = (0, 0, 0);
    for seed in first..first + count {
        if start.elapsed().as_secs_f64() > seconds {
            break;
        }
        let t = Instant::now();
        let found = std::panic::catch_unwind(|| case(seed));
        match found {
            Ok(Ok(s)) if s.starts_with("BLEW") => {
                blew += 1;
                println!("{s}");
            }
            Ok(Ok(s)) => {
                ok += 1;
                if std::env::var("QUIET").is_err() {
                    println!("ok {:.1} s {s}", t.elapsed().as_secs_f64());
                }
            }
            Ok(Err(e)) => {
                bad += 1;
                println!("ERROR {e}");
            }
            Err(p) => {
                bad += 1;
                let m = p.downcast_ref::<String>().cloned().or(p.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default();
                println!("PANIC seed {seed}: {m}");
            }
        }
    }
    println!("{ok} cases equal, {blew} blew up, {bad} with an error, {:.0} s", start.elapsed().as_secs_f64());
}
