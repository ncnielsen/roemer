//! Probe: what a tree in blocks holds on each card against the program's estimate, at the start and at the peak of a move;
//! and the processor time that the planner takes, with memory to spare and without.
use numerical_relativity::mesh::refinement_tree::{FollowTarget, RefinedTree};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::multi::cuts::Cuts;
use numerical_relativity_gpu::multi::layout::{BoxAt, LevelPlan};
use numerical_relativity_gpu::multi::machine::{Layer, Machine};
use numerical_relativity_gpu::multi::{memory, planner, BlockedTree, Options};
use numerical_relativity_gpu::{device, Gpu};

type Boxes = Vec<Vec<(usize, f64, [f64; 3])>>;

fn tree(l: &Boxes) -> RefinedTree {
    let mut t = RefinedTree::new(l.iter().map(|b| b.iter().map(|b| (Z4cGrid::new(b.0, b.1, Z4cBoundary::Sommerfeld), b.2)).collect()).collect()).unwrap();
    t.levels[0][0].grid.set_radpower(Some(1.0));
    t.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    t
}

fn held(name: &str, l: &Boxes, k: usize, moves: &[[f64; 3]]) {
    let mut r = tree(l);
    let given = Layer::new("given", Machine::of_saved(22, k).as_set());
    let mut b = BlockedTree::on(&r, (0..k).map(|c| Gpu::open(c).unwrap()).collect(), Options::default(), Some(given), None).unwrap();
    let plans: Vec<LevelPlan> = b.levels.iter().map(|l| l.plan.clone()).collect();
    let (exact, quick) = (memory::bytes(&plans, 22, true, k).unwrap(), memory::quick_bytes(&plans, 22, true, k));
    let off = |v: u64, e: u64| 100.0 * (v as f64 / e as f64 - 1.0);
    let now: Vec<u64> = (0..k).map(|c| device::card_bytes(c).0 as u64).collect();
    let line = |v: &[u64], e: &[u64]| v.iter().zip(e).map(|(v, e)| if *e < 1000 { "-".to_string() } else { format!("{:+.2}", off(*v, *e)) }).collect::<Vec<_>>().join(" ");
    println!("{name}, {k} cards, blocks {:?}: MB {:?}; built against bytes() [{}] %, against quick_bytes() [{}] %", plans.iter().map(|p| p.spots.len()).collect::<Vec<_>>(), now.iter().map(|b| b / 1_000_000).collect::<Vec<_>>(), line(&now, &exact), line(&now, &quick));
    for by in moves {
        let q: Vec<[f64; 3]> = r.levels.last().unwrap().iter().map(|n| std::array::from_fn(|a| n.origin[a] + by[a])).collect();
        device::reset_device_peak();
        let changed = b.follow(&mut r, 1, FollowTarget::Punctures(&q));
        let peak: Vec<u64> = (0..k).map(|c| device::card_bytes(c).1 as u64).collect();
        let after: Vec<u64> = (0..k).map(|c| device::card_bytes(c).0 as u64).collect();
        println!("    moved toward {by:?} ({changed:?}): peak against quick_bytes() [{}] %, held after it [{}] %", line(&peak, &quick), line(&after, &quick));
    }
}

/// Seconds of processor time of this program, all threads.
fn cpu() -> f64 {
    let s = std::fs::read_to_string("/proc/self/stat").unwrap();
    let f: Vec<&str> = s[s.rfind(')').unwrap() + 2..].split(' ').collect();
    (f[11].parse::<f64>().unwrap() + f[12].parse::<f64>().unwrap()) / 100.0
}

fn planned() {
    let at = |n, h, x: f64, parent| BoxAt { n, h, origin: [x, 0.0, 0.0], parent };
    let mut boxes = vec![vec![at(97, 4.0, 0.0, 0)], vec![at(97, 2.0, 0.0, 0)], vec![at(97, 1.0, 0.0, 0)], vec![at(161, 0.5, 0.0, 0)]];
    boxes.push(vec![at(97, 0.25, -13.0, 0), at(97, 0.25, 13.0, 0)]);
    for l in 1..3 {
        let h = 0.25 / (1 << l) as f64;
        boxes.push(vec![at(97, h, -13.0, 0), at(97, h, 13.0, 1)]);
    }
    for k in [2usize, 4, 8] {
        let m = Machine::of_saved(22, k);
        let need: u64 = memory::quick_bytes(&planner::quickest(&boxes, &Options::default(), &m), 22, true, k).iter().sum();
        // memory to spare; every card alike and nearly full; one card with a third of the others' memory, all nearly full; too little
        for (what, of) in [("to spare", vec![4.0; k]), ("nearly full", vec![1.06; k]), ("one small card", (0..k).map(|c| if c == 0 { 0.4 } else { 1.0 + 0.72 / (k - 1) as f64 }).collect()), ("too little", vec![1.01; k])] {
            let mut m = m.clone();
            for (c, f) in of.iter().enumerate() {
                m.cards[c].values[0].value = f * need as f64 / k as f64 / 1e9 / 0.97;
            }
            let t = cpu();
            let p = planner::plan(&boxes, &Options::default(), &m, true);
            let took = cpu() - t;
            println!("planner, 7 levels, 10 boxes, {k} cards, memory {what}: {took:.2} s of processor time: {}", match p {
                Ok(p) => format!("fits, fullest card at {:.1} % of its free memory", 100.0 * p.bytes.iter().enumerate().map(|(c, b)| *b as f64 / m.free(c)).fold(0.0, f64::max)),
                Err(e) => format!("refused: {}", &e[..e.len().min(110)]),
            });
        }
    }
}

fn boxes_of(r: &RefinedTree) -> Vec<Vec<BoxAt>> {
    r.levels.iter().map(|l| l.iter().map(|b| BoxAt { n: b.grid.n(), h: b.grid.h(), origin: b.origin, parent: b.parent }).collect()).collect()
}

/// Cards with just the free memory at which the planner accepts the tree; then the finest boxes move by one cell of their parents.
fn limited(name: &str, l: &Boxes, k: usize, by: f64) {
    let mut r = tree(l);
    let mut m = Machine::of_saved(22, k);
    let need = planner::plan(&boxes_of(&r), &Options::default(), &m, true).unwrap().bytes;
    let limit = (*need.iter().max().unwrap() as f64 / 0.97 * 1.0005) as u64;
    m.cards.iter_mut().for_each(|c| c.values[0].value = limit as f64 / 1e9);
    device::set_card_limit(Some(limit));
    let made = BlockedTree::on(&r, (0..k).map(|c| Gpu::open(c).unwrap()).collect(), Options::default(), Some(Layer::new("given", m.as_set())), None);
    let mut b = match made {
        Ok(b) => b,
        Err(e) => return println!("{name}, {k} cards of {:.1} MB: not started: {e}", limit as f64 / 1e6),
    };
    let full = (0..k).map(|c| format!("{:.1}", 100.0 * device::card_bytes(c).0 as f64 / limit as f64)).collect::<Vec<_>>().join(" ");
    let q: Vec<[f64; 3]> = r.levels.last().unwrap().iter().map(|n| n.origin.map(|v| v + by)).collect();
    device::reset_device_peak();
    let what = format!("{name}, {k} cards of {:.1} MB: accepted and started, the cards are full to [{full}] %; the first move", limit as f64 / 1e6);
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| b.follow(&mut r, 1, FollowTarget::Punctures(&q)))) {
        Ok(Ok(_)) => println!("{what} goes well, at its peak [{}] %", (0..k).map(|c| format!("{:.1}", 100.0 * device::card_bytes(c).1 as f64 / limit as f64)).collect::<Vec<_>>().join(" ")),
        Ok(Err(e)) => println!("{what} fails: {e}"),
        Err(p) => println!("{what} panics: {}", p.downcast_ref::<String>().cloned().unwrap_or_default()),
    }
    std::process::exit(0);
}

/// Two cards, the first with a fifth of the memory: from what sum on does the planner find a plan, and from what sum on would whole boxes
/// on either card do (every way to share them is tried)?
fn uneven() {
    let at = |n, h, x: f64, parent| BoxAt { n, h, origin: [x, 0.0, 0.0], parent };
    let mut boxes = vec![vec![at(97, 4.0, 0.0, 0)], vec![at(97, 2.0, 0.0, 0)], vec![at(97, 1.0, 0.0, 0)], vec![at(161, 0.5, 0.0, 0)], vec![at(97, 0.25, -13.0, 0), at(97, 0.25, 13.0, 0)]];
    boxes.extend((1..3).map(|l| vec![at(97, 0.25 / (1 << l) as f64, -13.0, 0), at(97, 0.25 / (1 << l) as f64, 13.0, 1)]));
    let count: usize = boxes.iter().map(|b| b.len()).sum();
    let ways: Vec<Vec<u64>> = (0..1usize << count).map(|bits| {
        let mut i = 0;
        let plans: Vec<LevelPlan> = boxes.iter().map(|b| {
            let cards: Vec<usize> = b.iter().map(|_| { i += 1; bits >> (i - 1) & 1 }).collect();
            LevelPlan::on_cards(b.clone(), b.iter().map(|b| Cuts::in_pieces(b.n, [1; 3])).collect(), |_| cards.clone())
        }).collect();
        memory::quick_bytes(&plans, 22, true, 2)
    }).collect();
    let need: u64 = memory::quick_bytes(&planner::quickest(&boxes, &Options::default(), &Machine::of_saved(22, 2)), 22, true, 2).iter().sum();
    for small in [0.1, 0.2, 0.3, 0.4] {
        let mut said = Vec::new();
        for slack in [1.0, 1.02, 1.04, 1.06, 1.08, 1.1, 1.15, 1.2, 1.25, 1.3, 1.4, 1.5] {
            let usable = [small, 1.0 - small].map(|f| f * slack * need as f64);
            let mut m = Machine::of_saved(22, 2);
            (0..2).for_each(|c| m.cards[c].values[0].value = usable[c] / 0.97 / 1e9);
            let planned = planner::plan(&boxes, &Options::default(), &m, true).is_ok();
            let whole = ways.iter().any(|w| (0..2).all(|c| w[c] as f64 <= usable[c]));
            said.push(format!("{slack}: {}/{}", if planned { "yes" } else { "no" }, if whole { "yes" } else { "no" }));
        }
        println!("first card {:.0} % of the memory; usable memory over the need of the quickest plan ({:.2} GB): planner / whole boxes: {}", 100.0 * small, need as f64 / 1e9, said.join(", "));
    }
}

fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("uneven") => return uneven(),
        Some("limited") => {
            let k: usize = std::env::args().nth(3).unwrap().parse().unwrap();
            return match std::env::args().nth(2).unwrap().as_str() {
                "four" => limited("65 points and four boxes of 41 on the finest of 2 levels", &vec![vec![(65, 1.0, [0.0; 3])], vec![(41, 0.5, [-14.0, -14.0, 0.0]), (41, 0.5, [14.0, -14.0, 0.0]), (41, 0.5, [-14.0, 14.0, 0.0]), (41, 0.5, [14.0, 14.0, 0.0])]], k, 0.8),
                "two" => limited("65, 65, two of 49, two of 49 points on 4 levels", &vec![vec![(65, 2.0, [0.0; 3])], vec![(65, 1.0, [0.0; 3])], vec![(49, 0.5, [-14.0, 0.0, 0.0]), (49, 0.5, [14.0, 0.0, 0.0])], vec![(49, 0.25, [-14.0, 0.0, 0.0]), (49, 0.25, [14.0, 0.0, 0.0])]], k, 0.4),
                _ => limited("65 and 49 points on 2 levels", &vec![vec![(65, 1.0, [0.0; 3])], vec![(49, 0.5, [0.0; 3])]], k, 0.8),
            };
        }
        _ => {}
    }
    if std::env::args().nth(1).as_deref() == Some("plan") {
        return planned();
    }
    let one = |n0: usize, n1: usize| -> Boxes { vec![vec![(n0, 1.0, [0.0; 3])], vec![(n1, 0.5, [0.0; 3])]] };
    let diagonal = [[1.2, 1.2, 1.2], [1.2, 0.0, 0.0], [-1.2, -1.2, -1.2]];
    for k in [1, 2, 3] {
        held("33 and 41 points", &one(33, 41), k, &diagonal);
        held("41 and 65 points", &one(41, 65), k, &diagonal);
    }
    let chain: Boxes = vec![vec![(65, 1.0, [0.0; 3])], vec![(65, 0.5, [0.0; 3])], vec![(65, 0.25, [0.0; 3])]];
    held("three levels of 65 points", &chain, 2, &[[0.6, 0.6, 0.6]]);
    held("41 and 65 points", &one(41, 65), 2, &[[3.4, 3.4, 3.4]]);
}
