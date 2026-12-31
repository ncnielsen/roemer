//! The black hole in harmonic coordinates and the error against the exact solution: criteria 11 to 16 and 19 to 21 of
//! verification/harmonic-start-0.19/PLAN.md. (Criterion 10 is `check_harmonic_hole.py` there.)

use super::data::{self, HarmonicSchwarzschild, KerrSchild, Spacetime};
use super::equations::{self, GhParams, G, NF};
use super::run::{build, metric_error};
use super::runfile::{parse, Shell};
use super::tests::{residual, run_black_hole_of};
use crate::analysis::horizon::{find_horizon, HorizonSettings};
use crate::run::output::RunOutput;
use crate::run::runner::RunOptions;
use std::f64::consts::PI;

const AT_REST: HarmonicSchwarzschild = HarmonicSchwarzschild { mass: 1.0, position: [0.0; 3], velocity: [0.0; 3] };
const MOVING: HarmonicSchwarzschild = HarmonicSchwarzschild { velocity: [0.1, 0.0, 0.0], ..AT_REST };

/// A run file of the hole, excised inside r = 0.75M.
fn file(spacing: f64, points: usize, levels: usize, speed: f64, t_end: f64, observers: &str) -> String {
    format!(
        "format = 4\ndefaults = \"0.18\"\nsystem = \"vacuum\"\n[grid]\nspacing = {spacing}\npoints = {points}\nlevels = {levels}\n{}[initial_data]\nkind = \"harmonic_schwarzschild\"\nmass = 1.0\n\
         position = [0.0, 0.0, 0.0]\nvelocity = [{speed}, 0.0, 0.0]\n[evolution]\nformulation = \"gh\"\nt_end = {t_end}\n[[excision]]\nbody = 1\nradius = 0.75\n{observers}",
        if levels > 1 { "[grid.follow]\nbody = 1\n" } else { "" }
    )
}

fn run(name: &str, text: &str) -> RunOutput {
    let dir = std::env::temp_dir().join(format!("gh_harmonic_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    super::run::run(text, "hole", &dir, &[], None, &RunOptions::default(), &mut |_| {}).unwrap();
    let o = RunOutput::read(&dir.join("hole.h5")).unwrap();
    let _ = std::fs::remove_dir_all(&dir);
    o
}

fn order(coarse: f64, fine: f64) -> f64 {
    (coarse / fine).log2()
}

/// Criterion 11: the coordinates are harmonic: Γ_a = 0, at rest and moving, outside the horizon and inside.
#[test]
fn its_coordinates_are_harmonic() {
    for velocity in [[0.0; 3], [0.1, 0.0, 0.0], [0.3, 0.1, -0.2]] {
        let hole = HarmonicSchwarzschild { velocity, position: [0.1, -0.2, 0.05], ..AT_REST };
        // (the hole's own radius: across the motion as here, along it times γ)
        let (v2, mut worst) = (velocity.iter().map(|v| v * v).sum::<f64>(), [0.0f64; 2]);
        for i in 0..4000 {
            let u = |k: u64| ((i as u64 * k + k / 3) % 1009) as f64 / 1009.0 * 8.0 - 4.0;
            let y = [u(37), u(211), u(523)];
            let along = (0..3).map(|a| y[a] * velocity[a]).sum::<f64>();
            let r = (y.iter().map(|y| y * y).sum::<f64>() + along * along / (1.0 - v2)).sqrt();
            if r < 0.75 {
                continue;
            }
            let x = std::array::from_fn(|a| y[a] + hole.position[a]);
            let trace = data::gamma_trace(&hole.metric(0.0, x), &data::metric_derivatives(&hole, 0.0, x));
            let most = trace.iter().fold(0.0f64, |m, c| m.max(c.abs()));
            assert!(most.is_finite());
            let w = &mut worst[(r < 1.5) as usize];
            *w = w.max(most);
        }
        println!("velocity {velocity:?}: |C_a| at most {:.1e} from 1.5M on, {:.1e} from 0.75M on", worst[0], worst[1]);
        assert!(worst[0] > 0.0 && worst[1] > 0.0 && worst[0] <= 1e-10 && worst[1] <= 1e-7);
    }
    let u = data::fields(&MOVING, 0.0, [1.0, 1.0, 0.0]);
    assert!(u[equations::H..].iter().all(|h| *h == 0.0));
}

/// Criterion 12: it solves the evolution equations with H_a = 0.
#[test]
fn it_solves_the_equations() {
    for velocity in [[0.0; 3], [0.1, 0.0, 0.0], [0.3, 0.1, -0.2]] {
        let hole = HarmonicSchwarzschild { velocity, ..AT_REST };
        for (x, limit) in [([3.0, 1.0, -0.5], 1e-7), ([1.2, 0.4, 0.7], 1e-7), ([0.5, -1.1, 0.9], 1e-7), ([0.6, -0.5, 0.5], 1e-6)] {
            for gamma0 in [0.0, 1.0] {
                let e = residual(&hole, &GhParams { gamma0, ..GhParams::default() }, 0.0, x, &|_, _| [0.0; 4]);
                println!("velocity {velocity:?} at {x:?}, γ₀ {gamma0}: {e:.1e}");
                assert!(e <= limit, "{e:e}");
            }
        }
    }
}

/// Criteria 13 and 14: the constraints on the grid converge at fourth order; the horizon is at r = M with the area 16πM².
#[test]
fn its_constraints_and_its_horizon_on_the_grid() {
    // from the formula: g_tt = 0 and the metric's area of the sphere r = M
    let g = AT_REST.metric(0.0, [0.0, 0.0, 1.0]);
    assert!(g[0].abs() <= 1e-12 && (4.0 * PI * g[4] - 16.0 * PI).abs() <= 1e-12 * 16.0 * PI, "{g:?}");
    for speed in [0.0, 0.1] {
        let mut all = Vec::new();
        for (h, n) in [(0.1, 49), (0.05, 97)] {
            let tree = build(&parse(&file(h, n, 1, speed, 1.0, "")).unwrap()).unwrap();
            let g = &tree.levels[0][0].grid;
            let c = g.constraint_rms(&GhParams::default(), |x| {
                let r2 = x.iter().map(|x| x * x).sum::<f64>();
                r2 > 1.5 * 1.5 && r2 <= 4.0
            });
            let z = g.to_z4c();
            let k = z.constraints_in_shell([0.0; 3], 1.5, 2.0);
            println!("speed {speed}, h = {h}: |C_a| {c:.3e}, Hamiltonian {:.3e}, momentum {:.3e} ({} points)", k.hamiltonian_rms, k.momentum_rms, k.points);
            all.push([c, k.hamiltonian_rms, k.momentum_rms]);
            if h == 0.05 {
                let s = find_horizon(&z, [0.0; 3], 1.5, &HorizonSettings::default()).unwrap();
                println!("speed {speed}: area / 16πM² − 1 = {:.2e}, mean radius {:.6}", s.area / (16.0 * PI) - 1.0, s.mean_radius);
                assert!((s.area / (16.0 * PI) - 1.0).abs() <= 1e-3);
                assert!(speed != 0.0 || (s.mean_radius - 1.0).abs() <= 1e-3);
            }
        }
        let orders: [f64; 3] = std::array::from_fn(|k| order(all[0][k], all[1][k]));
        println!("speed {speed}: orders {orders:.2?}");
        assert!(orders.iter().all(|o| *o >= 3.5), "{orders:?}");
    }
}

/// Criterion 15: it stays the exact solution on a cube whose edge has it, to t = 2M. (`GH_COARSE`: another coarse spacing than 0.2M; the fine
/// one is half of it.)
fn stays(hole: HarmonicSchwarzschild, least: f64) {
    let h: f64 = std::env::var("GH_COARSE").map_or(0.2, |v| v.parse().unwrap());
    let [a, b] = [h, 0.5 * h].map(|h| run_black_hole_of(&hole, 1.0, |t| hole.velocity.map(|v| v * t), hole.velocity, 3.2, h, 0.75, 2.0, 1.0, true, 0.1, false, true));
    let (e, c) = (order(a.0, b.0), order(a.1, b.1));
    println!("velocity {:?}: error {:.3e} and {:.3e}, order {e:.2}; |C| {:.3e} and {:.3e}, order {c:.2}", hole.velocity, a.0, b.0, a.1, b.1);
    assert!(e >= least, "order {e}");
}

#[test]
#[ignore = "minutes; misses criterion 15: order 2.69, not 3 (README.md there)"]
fn it_stays_as_it_is_at_rest() {
    stays(AT_REST, 3.0);
}

#[test]
#[ignore = "minutes"]
fn it_moves_as_it_should() {
    stays(MOVING, 1.0);
}

/// Criterion 16: run files, three levels, h = 0.1M at the hole, to t = 4M: the horizon keeps its size.
#[test]
#[ignore = "minutes"]
fn its_horizon_keeps_its_size_at_rest() {
    keeps_its_size(0.0);
}

#[test]
#[ignore = "minutes; misses criterion 16: no horizon found at t = 4M (README.md there)"]
fn its_horizon_keeps_its_size_when_it_moves() {
    keeps_its_size(0.1);
}

fn keeps_its_size(speed: f64) {
    let seen = "[[observe]]\nkind = \"horizon\"\nevery = 0.5\n[[observe]]\nkind = \"constraints\"\nevery = 0.5\n[[observe]]\nkind = \"metric_error\"\nevery = 0.5\nr_min = 1.5\nr_max = 2.4\n";
    let o = run(&format!("size_{speed}"), &file(0.4, 33, 3, speed, 4.0, seen));
    let [h, c, e] = ["horizon", "constraints", "metric_error"].map(|s| &o.series(s).unwrap().rows);
    for ((h, c), e) in h.iter().zip(c).zip(e) {
        println!("speed {speed}, t = {:.1}: found {}, M_irr {:.5}, mean radius {:.5}, x = {:+.4}; |C| {:.2e}; error {:.2e}, of the rates {:.2e}", h[0], h[1], h[3], h[4], h[5], c[1], e[1], e[2]);
    }
    assert_eq!(h.len(), 9);
    assert!(h.iter().all(|r| r[1] == 1.0 && (r[4] / h[0][4] - 1.0).abs() <= 0.02));
}

/// Criterion 19: at the start the error is zero to rounding, in both coordinates, at rest and moving, over levels.
#[test]
fn the_error_is_zero_at_the_start() {
    for speed in [0.0, 0.1] {
        let harmonic = file(0.4, 33, 2, speed, 1.0, "");
        let kerr_schild = harmonic.replace("harmonic_schwarzschild\"", "kerr_schild\"\nkerr_a = 0.3");
        for text in [harmonic, kerr_schild] {
            let rf = parse(&text).unwrap();
            let (g, q, points) = metric_error(&build(&rf).unwrap(), &rf.data, Shell { r_min: 1.5, r_max: 2.4 }, 0.0);
            println!("{:?}: {g:.1e}, {q:.1e}, {points} points", rf.data);
            assert!(points > 1000 && g <= 1e-13 && q <= 1e-13);
        }
    }
}

/// Criterion 20: a known change of the metric is given back; every place counts once, by its volume; the shell is about the exact centre.
#[test]
fn the_error_of_a_known_change() {
    let rf = parse(&file(0.4, 33, 2, 0.1, 1.0, "")).unwrap();
    let mut tree = build(&rf).unwrap();
    for g in tree.levels.iter_mut().flatten().map(|n| &mut n.grid) {
        g.raw_mut().chunks_mut(NF).for_each(|u| u[G + 4] += 1e-3);
    }
    let of = |tree: &super::tree::GhTree, r_min: f64, r_max: f64, t: f64| metric_error(tree, &rf.data, Shell { r_min, r_max }, t);
    // the second shell reaches over the edge of the finer box (evolved to 2.6M from its centre)
    for (r_min, r_max) in [(1.5, 2.4), (1.5, 4.0)] {
        let (g, q, _) = of(&tree, r_min, r_max, 0.0);
        assert!((g - 1e-3).abs() <= 1e-12 && q <= 1e-13, "{g:e} {q:e}");
    }
    // a change on the coarse level alone, under the finer box, is not seen; the points are those of the fine level
    let mut coarse = build(&rf).unwrap();
    coarse.levels[0][0].grid.raw_mut().chunks_mut(NF).for_each(|u| u[G + 4] += 1e-3);
    let (g, _, points) = of(&coarse, 1.5, 2.4, 0.0);
    let volume = 4.0 / 3.0 * PI * (2.4f64.powi(3) - 1.5f64.powi(3)) / 0.2f64.powi(3);
    assert!(g <= 1e-13 && (points as f64 / volume - 1.0).abs() < 0.05, "{g:e}, {points} points for {volume}");
    // the exact solution moves on: against that of t = 1 the untouched start is wrong
    assert!(of(&build(&rf).unwrap(), 1.5, 2.4, 1.0).0 > 1e-3);
}

/// Criterion 21: the observer in run files converges.
#[test]
#[ignore = "minutes"]
fn the_error_of_a_run_at_rest_converges() {
    converges(0.0, 3.0);
}

#[test]
#[ignore = "minutes"]
fn the_error_of_a_moving_run_converges() {
    converges(0.1, 1.0);
}

fn converges(speed: f64, least: f64) {
    let last = [(0.4, 33), (0.2, 65)].map(|(h, n)| {
        let o = run(&format!("error_{speed}_{h}"), &file(h, n, 2, speed, 2.0, "[[observe]]\nkind = \"metric_error\"\nevery = 0.5\nr_min = 1.5\nr_max = 2.4\n"));
        let s = o.series("metric_error").unwrap();
        assert_eq!(s.columns, ["t", "metric_error", "rate_error", "points"]);
        s.rows.iter().for_each(|r| println!("speed {speed}, h = {}: t = {:.1}: {:.3e}, rates {:.3e}, {} points", h / 2.0, r[0], r[1], r[2], r[3]));
        assert!(s.rows[0][1] <= 1e-13);
        s.rows.last().unwrap()[1]
    });
    let o = order(last[0], last[1]);
    println!("speed {speed}: order {o:.2}");
    assert!(o >= least);
}

/// What the run files refuse, by name.
#[test]
fn the_run_files_of_the_hole() {
    let shell = |r_min: f64, r_max: f64| format!("[[observe]]\nkind = \"metric_error\"\nevery = 0.5\nr_min = {r_min}\nr_max = {r_max}\n");
    let good = file(0.4, 33, 2, 0.1, 1.0, &shell(1.5, 2.4));
    let rf = parse(&good).unwrap();
    assert_eq!((rf.data.horizon_radius(), rf.params.gamma0), (Some(1.0), 1.0));
    let rest = parse(&good.replace("velocity = [0.1", "velocity = [0.0")).unwrap();
    assert_eq!((rest.boundary, rf.boundary), (super::GhBoundary::Fixed, super::GhBoundary::Radiative));
    for (from, to, what) in [
        ("radius = 0.75", "radius = 1.5", "[[excision]] radius = 1.5"),
        ("velocity = [0.1", "velocity = [1.1", "[initial_data] velocity"),
        ("mass = 1.0", "mass = 1.0\nkerr_a = 0.1", "kerr_a"),
        ("r_max = 2.4", "r_max = 1.4", "r_max must be above r_min"),
        ("r_max = 2.4", "r_max = 5.2", "the shell leaves the grid"),
        ("[evolution]\n", "[gauge]\nmu_s = 0.1\n[evolution]\n", "the run leaves the coordinates of its data"),
    ] {
        let e = parse(&good.replace(from, to)).expect_err(to);
        assert!(e.contains(what), "{to}: {e}");
    }
    parse(&good.replace("[evolution]\n", "[gauge]\nsource = \"harmonic\"\n[evolution]\n")).unwrap();
    let ks = good.replace("harmonic_schwarzschild", "kerr_schild");
    parse(&ks).unwrap();
    assert!(parse(&ks.replace("[evolution]\n", "[gauge]\nsource = \"harmonic\"\n[evolution]\n")).unwrap_err().contains("the run leaves the coordinates"));
    // the hole of the same place and motion in Kerr–Schild coordinates
    assert_eq!(rf.data.black_hole(), Some(KerrSchild { velocity: [0.1, 0.0, 0.0], ..KerrSchild::schwarzschild(1.0) }));
}
