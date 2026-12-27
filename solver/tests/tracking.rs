//! The path of a puncture (`RefinedTree::track_from`): second order in time, on the hole and not ahead of it, and the same after a resume.
//! (Cards and two computers against the processor: `gpu/tests/golden_cards.rs`, `gpu/tests/golden_computers.rs`.)

use numerical_relativity::mesh::refinement::{nested_cubes, Refined};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::{build, run_with, RunOptions};
use numerical_relativity::spacetime::z4c::Z_CHI;

/// A shift linear in space (so that the interpolation is exact) that varies in time, whose path from (x0, y0, 0) is known:
/// −β = (x cos t, sin 2t, 0).
fn minus_beta(x: [f64; 3], t: f64) -> [f64; 3] {
    [x[0] * t.cos(), (2.0 * t).sin(), 0.0]
}

fn path(x0: [f64; 3], t: f64) -> [f64; 3] {
    [x0[0] * t.sin().exp(), x0[1] + 0.5 * (1.0 - (2.0 * t).cos()), 0.0]
}

const FLAT: [f64; 6] = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];

fn fill(tree: &mut RefinedTree, chain: &mut Refined, t: f64) {
    let adm = |x: [f64; 3]| (FLAT, [0.0; 6], 1.0, minus_beta(x, t).map(|b| -b));
    tree.fill_from_adm(adm);
    chain.fill_from_adm(adm);
}

#[test]
fn the_path_is_second_order_in_time() {
    let x0 = [0.31, -0.23, 0.0];
    let mut tree = RefinedTree::new(nested_cubes(21, 0.8, 2).into_iter().map(|g| vec![(g, [0.0; 3])]).collect()).unwrap();
    let mut chain = Refined::new(nested_cubes(21, 0.8, 2));
    // the largest errors with the steps 0.2, 0.1, 0.05: of this rule and of the former one (the shift at the step's end alone, at the
    // place of its beginning)
    let mut errors = Vec::new();
    for k in 0..3 {
        let (n, dt) = (10 << k, 0.2 / (1 << k) as f64);
        let (mut x, mut former, mut worst) = (x0, x0, [0.0f64; 2]);
        for s in 0..n {
            let t = (s + 1) as f64 * dt;
            fill(&mut tree, &mut chain, t - dt);
            let start = tree.shift_at(x).unwrap();
            assert_eq!(start, chain.shift_at(x));
            fill(&mut tree, &mut chain, t);
            let next = tree.track_from(x, start, dt).unwrap();
            assert_eq!(next, chain.track_from(x, start, dt));
            (x, former) = (next, tree.try_track(former, dt).unwrap());
            for (w, y) in worst.iter_mut().zip([x, former]) {
                *w = (0..3).map(|a| (y[a] - path(x0, t)[a]).abs()).fold(*w, f64::max);
            }
        }
        errors.push(worst);
    }
    let order = |rule: usize| [0, 1].map(|k| (errors[k][rule] / errors[k + 1][rule]).log2());
    println!("errors {errors:?}: orders {:?}, of the former rule {:?}", order(0), order(1));
    assert!(order(0).iter().all(|p| (p - 2.0).abs() < 0.2), "{:?}", order(0));
    assert!(order(1).iter().all(|p| (p - 1.0).abs() < 0.2), "{:?}", order(1));
}

/// Outside every box there is no shift, neither at the puncture nor at the place it is predicted at.
#[test]
fn outside_every_box_there_is_none() {
    let tree = RefinedTree::new(nested_cubes(21, 0.8, 2).into_iter().map(|g| vec![(g, [0.0; 3])]).collect()).unwrap();
    assert_eq!(tree.shift_at([100.0, 0.0, 0.0]), None);
    assert_eq!(tree.shift_at([f64::NAN, 0.0, 0.0]), None);
    assert_eq!(tree.track_from([0.1, 0.0, 0.0], [-1000.0, 0.0, 0.0], 0.1), None);
}

/// The place of the smallest χ near `x` on the finest box: the grid point and the vertex of a parabola along each axis.
fn hole(r: &RefinedTree, x: [f64; 3]) -> [f64; 3] {
    let node = &r.levels.last().unwrap()[0];
    let g = &node.grid;
    let n = g.n();
    let points = (0..n * n * n).map(|p| [p / (n * n), (p / n) % n, p % n]).filter(|i| i.iter().all(|&i| i > 0 && i + 1 < n));
    let chi = |i: [usize; 3]| g.get(i[0], i[1], i[2], Z_CHI);
    let i = points.min_by(|&a, &b| chi(a).total_cmp(&chi(b))).unwrap();
    let p = g.point(i[0], i[1], i[2]);
    let found = std::array::from_fn(|a| {
        let (mut l, mut u) = (i, i);
        (l[a], u[a]) = (l[a] - 1, u[a] + 1);
        let (l, m, u) = (chi(l), chi(i), chi(u));
        node.origin[a] + p[a] + 0.5 * g.h() * (l - u) / (l - 2.0 * m + u)
    });
    assert!((0..3).all(|a| (found[a] - x[a]).abs() < 1.0), "{found:?} {x:?}");
    found
}

/// A hole with momentum on boxes that follow it: its path stays on the smallest χ. The former rule's runs ahead, in steady motion by the
/// way of one step of the coarsest level: it takes the shift, which moves with the hole, from the step's end to the place of its beginning.
#[test]
fn the_path_stays_on_a_moving_hole() {
    let rf = parse("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 1.6\npoints = 25\nlevels = 4\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.07, 0.07, 0.07]\nmomentum = [0.3, 0.0, 0.0]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n").unwrap();
    let mut r = build(&rf).unwrap();
    let dt = 0.4;
    let mut x = rf.initial_data.puncture_positions()[0];
    let mut former = x;
    let mut off = Vec::new();
    for s in 1..=15 {
        let start = r.shift_at(x).unwrap();
        r.step(dt, &rf.gauge.params, 0.1);
        (x, former) = (r.track_from(x, start, dt).unwrap(), r.try_track(former, dt).unwrap());
        let at = hole(&r, x);
        let ahead = [x[0] - at[0], former[0] - at[0]];
        println!("t = {:.1}: hole at {:.4}, path ahead by {:+.4}, by the former rule {:+.4}", s as f64 * dt, at[0], ahead[0], ahead[1]);
        if s >= 8 {
            off.push(ahead);
        }
        r.follow(1, &[x]).unwrap();
    }
    let mean = |k: usize| off.iter().map(|o| o[k]).sum::<f64>() / off.len() as f64;
    println!("mean from t = 3.2: {:+.4}, by the former rule {:+.4}", mean(0), mean(1));
    assert!(mean(1) > 0.02 && mean(0).abs() < 0.3 * mean(1), "{} {}", mean(0), mean(1));
}

/// Two holes with momentum in boxes that follow them: stopped twice and resumed, the path is that of the straight run to the last bit.
#[test]
fn a_resumed_run_has_the_same_path() {
    let hole = |s: f64| format!("[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [{}, 0.05, 0.05]\nmomentum = [0.0, {}, 0.0]\n", s * 2.79, s * 0.2);
    let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.8\npoints = 21\nlevels = 2\n[grid.chains]\nfirst_level = 2\npoints = 9\n[initial_data]\nkind = \"punctures\"\n{}{}[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 2.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"track\"\nevery = 0.2\n", hole(1.0), hole(-1.0));
    let rf = parse(&text).unwrap();
    let dir = std::env::temp_dir().join(format!("tracking_{}", std::process::id()));
    let run = |name: &str, stops: &[Option<usize>]| {
        for &stop in stops {
            run_with(&rf, name, &dir, &[], &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(stop), |_| ()).unwrap();
        }
        RunOutput::read(&dir.join(format!("{name}.h5"))).unwrap().series("track").unwrap().rows.clone()
    };
    let (straight, resumed) = (run("straight", &[None]), run("resumed", &[Some(1), Some(4), None]));
    assert_eq!(straight.len(), 11);
    assert!(straight[0][1..] != straight[10][1..]);
    let bits = |rows: &[Vec<f64>]| rows.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&straight), bits(&resumed));
    let _ = std::fs::remove_dir_all(&dir);
}
