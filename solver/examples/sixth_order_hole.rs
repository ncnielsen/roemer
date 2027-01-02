//! The gates of `verification/sixth-order-0.20/PLAN_BOXES.md`: prints numbers and the criteria they are held against.
//!
//!     sixth_order_hole gate0                          # the right-hand sides of an exact hole at rest, fourth against sixth order
//!     sixth_order_hole cube PER_MASS ORDER T_END DIR  # gate A: the hole on one cube with PER_MASS points per mass; goes on from a saved state
//!     sixth_order_hole cost PER_MASS PAIRS            # gate A: time of a step on that cube, sixth order over fourth
//!     sixth_order_hole judge a1|a3|a4 DIR COST        # A1 and A2, A3, or A4, from the files that `cube` wrote
//!     sixth_order_hole boxes PER_MASS ORDER JOIN DIR  # gate B: the hole on three boxes, the finest with PER_MASS points per mass, to t = 20M
//!     sixth_order_hole wave POINTS ORDER JOIN DIR     # gate B: the gauge wave through three boxes, the coarsest with POINTS a wavelength, 10 crossings
//!     sixth_order_hole cost-boxes PER_MASS PAIRS      # gate B: time of a step on the hole's boxes, 6/6 over 4/4
//!     sixth_order_hole judge-boxes b1|b3 DIR COST     # B1 and B2, or B3, from the files that `boxes` and `wave` wrote
//!
//! `boxes` and `wave` save their state every 15 minutes (GATE_SAVE_SECONDS: another number of seconds) and go on from it.
use roemer_core::mesh::join::JoinOrder;
use roemer_core::spacetime::gh::{
    Excision, GhBoundary, GhGrid, GhParams,
    data::{GaugeWave, KerrSchild, Spacetime, fields},
    equations::{G, H, NF},
    tree::GhTree,
};
use std::f64::consts::PI;
use std::path::{Path, PathBuf};

/// The shells in which errors are measured, in units of the mass.
const SHELLS: [[f64; 2]; 2] = [[2.0, 2.5], [2.5, 3.0]];
const DISSIPATION: f64 = 0.5;

/// The hole's place between the points, in units of the spacing.
const BETWEEN: [f64; 3] = [0.3, 0.2, 0.1];

fn params() -> GhParams {
    GhParams {
        gamma0: 1.0,
        ..GhParams::default()
    }
}

/// The gain at equal computing time: E₄(h) / (E₆(h) c^(p/4)).
fn gain(fourth: f64, sixth: f64, order: f64, cost: f64) -> f64 {
    fourth / (sixth * cost.powf(0.25 * order))
}

fn order(coarse: f64, fine: f64, ratio: f64) -> f64 {
    (coarse / fine).ln() / ratio.ln()
}

/// The order of ∂_x ∂_y and ∂_x² of a sine between 32 and 64 points a wavelength.
fn orders_on_a_sine(sixth: bool) -> [f64; 2] {
    let errors = [32usize, 64].map(|n| {
        let mut g = GhGrid::new_box([n, n, 1], 1.0 / n as f64);
        g.set_sixth_order(sixth).unwrap();
        let (k, sine) = (2.0 * PI, |x: f64| (2.0 * PI * x + 0.3).sin());
        g.fill(|x| [sine(x[0]) * sine(x[1]); NF]);
        let mut squares = [0.0; 2];
        for p in 0..n * n {
            let (x, d) = (
                g.point(p / n, p % n, 0),
                g.point_derivs(p / n, p % n, 0, 10),
            );
            let cosine = |x: f64| k * (k * x + 0.3).cos();
            squares[0] += (d.d2[1][0] - cosine(x[0]) * cosine(x[1])).powi(2);
            squares[1] += (d.d2[0][0] + k * k * sine(x[0]) * sine(x[1])).powi(2);
        }
        squares.map(|s| s / (n * n) as f64)
    });
    [0, 1].map(|i| 0.5 * (errors[0][i] / errors[1][i]).log2())
}

/// The root mean square of ∂_t g_ab and ∂_t Q_ab of the exact hole in each shell. They should be zero.
fn rates(h: f64, sixth: bool) -> [f64; 2] {
    let hole = KerrSchild::schwarzschild(1.0);
    // room for the widest stencil beyond the outer shell
    let half = (3.0 / h).ceil() as usize + 6;
    let mut g = GhGrid::new_box([2 * half + 1; 3], h);
    g.origin = BETWEEN.map(|b| (b - half as f64) * h);
    g.set_sixth_order(sixth).unwrap();
    g.fill(|x| fields(&hole, 0.0, x));
    let rates = g.rhs(&params(), DISSIPATION);
    let [_, ny, nz] = g.dims();
    let (mut squares, mut count) = ([0.0; 2], [0usize; 2]);
    for p in 0..g.npts() {
        let x = g.point(p / (ny * nz), (p / nz) % ny, p % nz);
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        if let Some(s) = SHELLS.iter().position(|s| r >= s[0] && r < s[1]) {
            squares[s] += rates[p * NF + G..p * NF + H]
                .iter()
                .map(|v| v * v)
                .sum::<f64>();
            count[s] += H - G;
        }
    }
    [0, 1].map(|s| (squares[s] / count[s] as f64).sqrt())
}

fn gate0() {
    for sixth in [false, true] {
        let [mixed, second] = orders_on_a_sine(sixth);
        println!(
            "sine, order {}: mixed derivative {mixed:.3}, second {second:.3}",
            if sixth { 6 } else { 4 }
        );
    }
    let spacings = [0.1, 1.0 / 15.0, 0.05];
    let all = spacings.map(|h| [false, true].map(|sixth| rates(h, sixth)));
    let mut met = true;
    for (s, shell) in SHELLS.iter().enumerate() {
        println!("shell {} to {} M", shell[0], shell[1]);
        for (h, e) in spacings.iter().zip(&all) {
            println!(
                "  h = {h:.4}: fourth {:.4e}, sixth {:.4e}",
                e[0][s], e[1][s]
            );
        }
        let of = |k: usize| {
            [0, 1].map(|i| {
                order(
                    all[i][k][s],
                    all[i + 1][k][s],
                    spacings[i] / spacings[i + 1],
                )
            })
        };
        let (four, six) = (of(0), of(1));
        println!("  orders: fourth {four:.2?}, sixth {six:.2?}");
        let g = gain(all[0][0][s], all[0][1][s], six[0], 1.29);
        println!("  gain at 0.1M at equal computing time: {g:.2}");
        met &= g >= 3.0;
    }
    println!(
        "G0 (at least 3 in both shells): {}",
        if met { "met" } else { "MISSED" }
    );
}

/// Half the width of the cube, in units of the mass.
const HALF: usize = 4;

/// The hole at rest on one cube, as a run file would set each order: a fixed outer band, simple excision inside 1.5M, the shift term.
fn cube(per_mass: usize, sixth: bool) -> GhGrid {
    let hole = KerrSchild::schwarzschild(1.0);
    let h = 1.0 / per_mass as f64;
    let n = 2 * HALF * per_mass + 1;
    let mut g = GhGrid::new(n, h, GhBoundary::Fixed, BETWEEN.map(|b| b * h));
    g.fill(|x| fields(&hole, 0.0, x));
    g.set_copy_reach(3).unwrap();
    g.set_shift_term(true);
    g.set_sixth_order(sixth).unwrap();
    g.set_excision(Some(Excision::sphere([0.0; 3], 1.5)))
        .unwrap();
    g.check_copied_radius(2.0).unwrap();
    g
}

fn step(g: &mut GhGrid) {
    g.step_rk4(0.25 * g.h(), &params(), DISSIPATION);
}

fn radius(g: &GhGrid, p: usize) -> ([f64; 3], f64) {
    let [_, ny, nz] = g.dims();
    let x = g.point(p / (ny * nz), (p / nz) % ny, p % nz);
    (x, (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt())
}

/// The root mean square error of the ten components of g_ab in each shell, and that of |C| outside 2M.
fn measure(g: &GhGrid) -> [f64; 3] {
    let hole = KerrSchild::schwarzschild(1.0);
    let (mut squares, mut count) = ([0.0; 2], [0usize; 2]);
    for p in 0..g.npts() {
        let (x, r) = radius(g, p);
        if let Some(s) = SHELLS.iter().position(|s| r >= s[0] && r < s[1]) {
            let exact = hole.metric(0.0, x);
            squares[s] += (0..10)
                .map(|c| (g.raw()[p * NF + G + c] - exact[c]).powi(2))
                .sum::<f64>();
            count[s] += 10;
        }
    }
    let [a, b] = [0, 1].map(|s| (squares[s] / count[s] as f64).sqrt());
    let outside = |x: [f64; 3]| x.iter().map(|x| x * x).sum::<f64>() > 4.0;
    [a, b, g.constraint_rms(&params(), outside)]
}

fn table(dir: &Path, per_mass: usize, order: usize, t_end: usize) -> PathBuf {
    dir.join(format!("h1over{per_mass}_order{order}_t{t_end}.csv"))
}

/// The rows of a table: t, the two errors, |C|.
fn rows(file: &Path) -> Vec<[f64; 4]> {
    let text = std::fs::read_to_string(file).unwrap_or_else(|e| panic!("{}: {e}", file.display()));
    let row = |l: &str| -> [f64; 4] {
        let v: Vec<f64> = l.split(',').map(|v| v.parse().unwrap()).collect();
        v.try_into().unwrap()
    };
    text.lines()
        .skip(1)
        .filter(|l| !l.starts_with('#'))
        .map(row)
        .collect()
}

/// Puts `bytes` in `file` at once, so that a stop leaves the old or the new content.
fn replace(file: &Path, bytes: &[u8]) {
    let beside = file.with_extension("part");
    std::fs::write(&beside, bytes).unwrap();
    std::fs::rename(&beside, file).unwrap();
}

/// A row every 1M. The state is saved with every row, and a run that was stopped goes on from it.
fn run_cube(per_mass: usize, order: usize, t_end: usize, dir: &Path) {
    std::fs::create_dir_all(dir).unwrap();
    let (out, state) = (
        table(dir, per_mass, order, t_end),
        table(dir, per_mass, order, t_end).with_extension("state"),
    );
    let mut g = cube(per_mass, order == 6);
    let mut table = Vec::new();
    if let Ok(bytes) = std::fs::read(&state) {
        let numbers: Vec<f64> = bytes
            .chunks_exact(8)
            .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
            .collect();
        let (t, values) = numbers.split_first().unwrap();
        g.raw_mut().copy_from_slice(values);
        table = rows(&out).into_iter().filter(|r| r[0] <= *t).collect();
        assert_eq!(
            table.len(),
            *t as usize + 1,
            "{}: rows are missing",
            out.display()
        );
        println!("goes on at t = {t}");
    }
    println!(
        "{} points per axis, copies to radius {:.3}",
        g.n(),
        g.copied_radius()
    );
    for t in table.len()..=t_end {
        if t > 0 {
            (0..4 * per_mass).for_each(|_| step(&mut g));
        }
        assert!(g.finite(), "not finite at t = {t}");
        let [a, b, c] = measure(&g);
        table.push([t as f64, a, b, c]);
        println!("{t},{a:e},{b:e},{c:e}");
        let lines: String = table
            .iter()
            .map(|[t, a, b, c]| format!("{t},{a:e},{b:e},{c:e}\n"))
            .collect();
        replace(
            &out,
            format!("t,error_2_to_2.5,error_2.5_to_3,constraint\n{lines}").as_bytes(),
        );
        let bytes: Vec<u8> = [t as f64]
            .iter()
            .chain(g.raw())
            .flat_map(|v| v.to_le_bytes())
            .collect();
        replace(&state, &bytes);
    }
}

fn cost(per_mass: usize, pairs: usize) {
    compare(
        [false, true].map(|sixth| cube(per_mass, sixth)),
        pairs,
        step,
    );
}

/// The time of a step of the second over that of the first, in turns.
fn compare<T>(mut both: [T; 2], pairs: usize, step: impl Fn(&mut T)) {
    let mut time = |k: usize| {
        let begin = std::time::Instant::now();
        step(&mut both[k]);
        begin.elapsed().as_secs_f64()
    };
    // one step each that does not count
    (time(0), time(1));
    let mut ratios: Vec<f64> = (0..pairs)
        .map(|pair| {
            let mut seconds = [0.0; 2];
            for k in [pair % 2, 1 - pair % 2] {
                seconds[k] = time(k);
            }
            println!(
                "{pair},{:.4},{:.4},{:.4}",
                seconds[0],
                seconds[1],
                seconds[1] / seconds[0]
            );
            seconds[1] / seconds[0]
        })
        .collect();
    ratios.sort_by(f64::total_cmp);
    let median = 0.5 * (ratios[(pairs - 1) / 2] + ratios[pairs / 2]);
    println!(
        "# median {median:.4}, from {:.4} to {:.4}",
        ratios[0],
        ratios[pairs - 1]
    );
}

/// Where the errors of gate B are measured, in units of the mass: near the hole, and across the joins.
const SHELLS_OF_BOXES: [[f64; 2]; 3] = [[2.0, 2.5], [2.5, 3.0], [3.5, 6.0]];

/// Three nested boxes of `n` points about `centre`, the coarsest of spacing `h0` with a fixed outer band.
fn boxes(n: usize, h0: f64, centre: [f64; 3], order: usize, join: usize) -> GhTree {
    let mut tree = GhTree::nested(n, h0, 3, centre, GhBoundary::Fixed).unwrap();
    tree.set_join_order(JoinOrder::of(join).unwrap()).unwrap();
    tree.set_sixth_order(order == 6).unwrap();
    tree
}

/// The hole at rest on boxes of half-width 12.8M, 6.4M and 3.2M, with the settings of [`cube`].
fn hole_on_boxes(per_mass: usize, order: usize, join: usize) -> GhTree {
    assert_eq!(32 * per_mass % 5, 0, "a multiple of 5 points per mass");
    let (hole, h) = (KerrSchild::schwarzschild(1.0), 1.0 / per_mass as f64);
    let place = BETWEEN.map(|b| b * h);
    let mut tree = boxes(32 * per_mass / 5 + 1, 4.0 * h, place, order, join);
    tree.fill(|x| fields(&hole, 0.0, x));
    tree.set_copy_reach(3).unwrap();
    tree.set_shift_term(true);
    tree.set_excision(Some(Excision::sphere([0.0; 3], 1.5)))
        .unwrap();
    tree.check_copied_radius(2.0).unwrap();
    tree
}

/// The exact wave in the outer band of `g` at time `t`. It depends on x alone.
fn wave_at_the_edge(g: &mut GhGrid, wave: &GaugeWave, t: f64) {
    let (n, band) = (g.n(), g.band());
    let planes: Vec<[f64; NF]> = (0..n).map(|i| fields(wave, t, g.point(i, 0, 0))).collect();
    let inside = |i: usize| i >= band && i < n - band;
    for (p, row) in g.raw_mut().chunks_exact_mut(NF).enumerate() {
        let i = [p / (n * n), (p / n) % n, p % n];
        if !i.into_iter().all(inside) {
            row.copy_from_slice(&planes[i[0]]);
        }
    }
}

/// The sum of squares, the number and the largest of the errors of g_ab in each of `N` places (`place` of a point: its number). Each point counts
/// once, on the finest box that evolves it.
fn errors_of_boxes<const N: usize>(
    tree: &GhTree,
    exact: impl Fn([f64; 3]) -> [f64; 10],
    place: impl Fn([f64; 3]) -> Option<usize>,
) -> [(f64, usize, f64); N] {
    let mut all = [(0.0, 0, 0.0f64); N];
    // half the width of what a box evolves
    let half = |g: &GhGrid| ((g.n() - 1) as f64 / 2.0 - g.band() as f64 + 1e-6) * g.h();
    let evolves = |g: &GhGrid, x: [f64; 3]| (0..3).all(|a| (x[a] - g.origin[a]).abs() <= half(g));
    for (l, level) in tree.levels.iter().enumerate() {
        let g = &level[0].grid;
        let finer = tree.levels.get(l + 1).map(|b| &b[0].grid);
        for p in 0..g.npts() {
            let (x, _) = radius(g, p);
            if !evolves(g, x) || finer.is_some_and(|f| evolves(f, x)) {
                continue;
            }
            if let Some(k) = place(x) {
                let e = exact(x);
                for (c, e) in e.iter().enumerate() {
                    let d = (g.raw()[p * NF + G + c] - e).abs();
                    all[k] = (all[k].0 + d * d, all[k].1 + 1, all[k].2.max(d));
                }
            }
        }
    }
    all
}

/// Everything a tree needs to go on, and the steps done.
fn save(file: &Path, tree: &GhTree, steps: usize) {
    let mut bytes = Vec::new();
    let mut put = |v: &[f64]| bytes.extend(v.iter().flat_map(|v| v.to_le_bytes()));
    put(&[steps as f64, tree.t]);
    for node in tree.levels.iter().flatten() {
        put(node.grid.raw());
        put(&[node.older().is_some() as u8 as f64]);
        put(node.older().unwrap_or(&[]));
    }
    replace(file, &bytes);
}

/// The steps done of the state in `file`, which `tree` then holds.
fn load(file: &Path, tree: &mut GhTree) -> Option<usize> {
    let bytes = std::fs::read(file).ok()?;
    let mut numbers = bytes
        .chunks_exact(8)
        .map(|b| f64::from_le_bytes(b.try_into().unwrap()));
    let mut next = || numbers.next().expect("a whole state");
    let steps = next() as usize;
    tree.t = next();
    for l in 0..tree.levels.len() {
        let node = &mut tree.levels[l][0];
        node.grid.raw_mut().iter_mut().for_each(|v| *v = next());
        if next() == 1.0 {
            // (the parent's earlier state has the parent's size, and all boxes have the same)
            let older = (0..node.grid.raw().len()).map(|_| next()).collect();
            node.set_older(Some(older));
        }
    }
    assert!(numbers.next().is_none(), "{}: too long", file.display());
    Some(steps)
}

/// Evolves `tree` to row `last`, a row of `measure` every `per_row` steps, into `out`.
fn run_boxes(
    mut tree: GhTree,
    out: &Path,
    head: &str,
    [per_row, last]: [usize; 2],
    step: impl Fn(&mut GhTree),
    measure: impl Fn(&GhTree, f64) -> [f64; 3],
) {
    let state = out.with_extension("state");
    let seconds = std::env::var("GATE_SAVE_SECONDS").map_or(900.0, |v| v.parse().unwrap());
    let write = |table: &[[f64; 4]], end: &str| {
        let row = |[t, a, b, c]: &[f64; 4]| format!("{t},{a:e},{b:e},{c:e}\n");
        let lines: String = table.iter().map(row).collect();
        replace(out, format!("{head}\n{lines}{end}").as_bytes());
    };
    let ended = std::fs::read_to_string(out).is_ok_and(|t| t.ends_with("# end\n"));
    if ended {
        return println!("{}: done before", out.display());
    }
    let (mut steps, mut table) = (0, Vec::new());
    if let Some(done) = load(&state, &mut tree) {
        steps = done;
        table = rows(out);
        // (the row of the state itself is written again)
        let before = steps.div_ceil(per_row);
        table.truncate(before);
        assert_eq!(table.len(), before, "rows are missing");
        println!("{}: goes on after {steps} steps", out.display());
    }
    let mut saved = std::time::Instant::now();
    loop {
        if steps % per_row == 0 && table.len() == steps / per_row {
            if !tree.levels.iter().flatten().all(|b| b.grid.finite()) {
                write(&table, &format!("# not finite at t = {}\n# end\n", tree.t));
                break;
            }
            let t = (steps / per_row) as f64;
            let [a, b, c] = measure(&tree, t);
            println!("{}: {t},{a:e},{b:e},{c:e}", out.display());
            table.push([t, a, b, c]);
            write(&table, "");
        }
        if steps == per_row * last {
            write(&table, "# end\n");
            break;
        }
        step(&mut tree);
        steps += 1;
        if saved.elapsed().as_secs_f64() >= seconds {
            save(&state, &tree, steps);
            saved = std::time::Instant::now();
        }
    }
    // (what is left of an ended run is its table)
    std::fs::remove_file(&state).ok();
}

fn name_of(dir: &Path, what: &str, size: usize, order: usize, join: usize) -> PathBuf {
    dir.join(format!("{what}{size}_order{order}_join{join}.csv"))
}

/// A step of the coarsest box takes a quarter of its spacing: the time the finest has for 1/PER_MASS of a mass.
fn step_boxes(tree: &mut GhTree) {
    let dt = 0.25 * tree.levels[0][0].grid.h();
    tree.step(dt, &params(), DISSIPATION);
}

fn run_hole_on_boxes(per_mass: usize, order: usize, join: usize, dir: &Path) {
    let hole = KerrSchild::schwarzschild(1.0);
    let place = |x: [f64; 3]| {
        let r = x.iter().map(|x| x * x).sum::<f64>().sqrt();
        SHELLS_OF_BOXES.iter().position(|s| r >= s[0] && r < s[1])
    };
    run_boxes(
        hole_on_boxes(per_mass, order, join),
        &name_of(dir, "hole", per_mass, order, join),
        "t,error_2_to_2.5,error_2.5_to_3,error_3.5_to_6",
        [per_mass, 20],
        step_boxes,
        |tree, _| {
            errors_of_boxes(tree, |x| hole.metric(0.0, x), place)
                .map(|(sum, count, _)| (sum / count as f64).sqrt())
        },
    );
}

/// The wave of amplitude 0.1 and length 1 on boxes of width 1, 1/2 and 1/4; dissipation as in check 8.
fn run_wave(points: usize, order: usize, join: usize, dir: &Path) {
    let wave = GaugeWave { amplitude: 0.1 };
    let mut tree = boxes(points + 1, 1.0 / points as f64, [0.0; 3], order, join);
    tree.fill(|x| fields(&wave, 0.0, x));
    let dt = 0.25 / points as f64;
    run_boxes(
        tree,
        &name_of(dir, "wave", points, order, join),
        "t,error,largest_error,error_on_the_finest_box",
        [4 * points, 10],
        |tree| tree.step_with(dt, &params(), 0.1, &|g, t| wave_at_the_edge(g, &wave, t)),
        |tree, t| {
            let inner = &tree.levels[2][0].grid;
            let half = (inner.n() - 1) as f64 / 2.0 * inner.h();
            let finest = |x: [f64; 3]| x.iter().all(|x| x.abs() < half);
            let [all, inside]: [_; 2] = [
                errors_of_boxes::<1>(tree, |x| wave.metric(t, x), |_| Some(0))[0],
                errors_of_boxes::<1>(tree, |x| wave.metric(t, x), |x| finest(x).then_some(0))[0],
            ];
            let rms = |(sum, count, _): (f64, usize, f64)| (sum / count as f64).sqrt();
            [rms(all), all.2, rms(inside)]
        },
    );
}

/// The rows of an ended run; `None`, and a line that says so, if it did not stay finite.
fn whole(
    dir: &Path,
    what: &str,
    size: usize,
    order: usize,
    join: usize,
    last: usize,
) -> Option<Vec<[f64; 4]>> {
    let file = name_of(dir, what, size, order, join);
    let text = std::fs::read_to_string(&file).unwrap_or_else(|e| panic!("{}: {e}", file.display()));
    assert!(
        text.ends_with("# end\n"),
        "{}: the run has not ended",
        file.display()
    );
    let rows = rows(&file);
    if rows.len() == last + 1 {
        return Some(rows);
    }
    println!(
        "{}: not finite after row {}",
        file.display(),
        rows.len() - 1
    );
    None
}

fn judge_boxes(which: &str, dir: &Path, cost: f64) {
    if which == "b3" {
        let mut met = true;
        for points in [32, 64] {
            let [four, six] = [4, 6].map(|o| whole(dir, "wave", points, o, o, 10));
            let (Some(four), Some(six)) = (four, six) else {
                met = false;
                continue;
            };
            println!("{points} points a wavelength: t, error with 4/4, with 6/6, times smaller");
            for (a, b) in four.iter().zip(&six).skip(1) {
                println!(
                    "  {:>2}  {:.4e}  {:.4e}  {:.2}",
                    a[0],
                    a[1],
                    b[1],
                    a[1] / b[1]
                );
                met &= b[1] <= a[1];
            }
        }
        return verdict("B3 (6/6 at no output larger than 4/4)", met);
    }
    // the largest error from t = 5M on, in each shell
    let largest = |per_mass: usize, order: usize, join: usize| {
        let rows = whole(dir, "hole", per_mass, order, join, 20);
        let most =
            |rows: Vec<[f64; 4]>, k: usize| rows[5..].iter().map(|r| r[k]).fold(0.0, f64::max);
        rows.map_or([f64::INFINITY; 3], |rows| {
            [1, 2, 3].map(|k| most(rows.clone(), k))
        })
    };
    let [four, mixed_join, mixed_order, six] =
        [(4, 4), (4, 6), (6, 4), (6, 6)].map(|(o, j)| largest(10, o, j));
    let [finer_four, finer_six] = [4, 6].map(|o| largest(15, o, o));
    let (mut gains, mut orders) = (true, true);
    for (s, shell) in SHELLS_OF_BOXES.iter().enumerate() {
        println!("shell {} to {} M (differences/joins)", shell[0], shell[1]);
        println!(
            "  h = M/10: 4/4 {:.4e}, 4/6 {:.4e}, 6/4 {:.4e}, 6/6 {:.4e}",
            four[s], mixed_join[s], mixed_order[s], six[s]
        );
        println!(
            "  h = M/15: 4/4 {:.4e}, 6/6 {:.4e}",
            finer_four[s], finer_six[s]
        );
        let of = |coarse: f64, fine: f64| order(coarse, fine, 1.5);
        let p = of(six[s], finer_six[s]);
        let gain = gain(four[s], six[s], p, cost);
        println!(
            "  orders: 4/4 {:.2}, 6/6 {p:.2}; gain of 6/6 at M/10 at equal computing time: {gain:.2}",
            of(four[s], finer_four[s])
        );
        // (written so that a number that is none misses)
        gains &= gain >= 3.0;
        orders &= p >= 5.0;
    }
    verdict("B1 (gain at least 3 in all three shells)", gains);
    verdict("B2 (order at least 5 in all three shells)", orders);
}

fn verdict(name: &str, met: bool) {
    println!("{name}: {}", if met { "met" } else { "MISSED" });
}

/// The largest error from t = 5M to 10M in each shell.
fn errors(dir: &Path, per_mass: usize, order: usize) -> [f64; 2] {
    let rows = rows(&table(dir, per_mass, order, 10));
    assert_eq!(rows.len(), 11, "the run has not ended");
    [1, 2].map(|k| rows[5..].iter().map(|r| r[k]).fold(0.0, f64::max))
}

fn judge(which: &str, dir: &Path, cost: f64) {
    if which == "a3" {
        let c: Vec<f64> = rows(&table(dir, 10, 6, 100)).iter().map(|r| r[3]).collect();
        assert_eq!(c.len(), 101, "the run has not ended");
        let largest = |c: &[f64]| c.iter().copied().fold(0.0, f64::max);
        let (before, after) = (largest(&c[..10]), largest(&c[10..]));
        println!(
            "|C| before 10M at most {before:.4e}, from then on {after:.4e}: {:.3} times",
            after / before
        );
        return verdict("A3 (at most 1.5 times)", after <= 1.5 * before);
    }
    // the gain is judged at the first spacing for A1, at the second for A4
    let (spacings, judged) = match which {
        "a1" => ([10, 15], 0),
        "a4" => ([15, 20], 1),
        _ => panic!("a1, a3 or a4"),
    };
    let e = spacings.map(|n| [4, 6].map(|o| errors(dir, n, o)));
    let (mut gains, mut orders) = (true, true);
    for (s, shell) in SHELLS.iter().enumerate() {
        println!("shell {} to {} M", shell[0], shell[1]);
        for (n, e) in spacings.iter().zip(&e) {
            println!("  h = M/{n}: fourth {:.4e}, sixth {:.4e}", e[0][s], e[1][s]);
        }
        let [four, six] = [0, 1].map(|k| {
            order(
                e[0][k][s],
                e[1][k][s],
                spacings[1] as f64 / spacings[0] as f64,
            )
        });
        let gain = gain(e[judged][0][s], e[judged][1][s], six, cost);
        println!(
            "  orders: fourth {four:.2}, sixth {six:.2}; gain at M/{}: {gain:.2}",
            spacings[judged]
        );
        gains &= gain >= 3.0;
        orders &= six >= 5.0;
    }
    let [gain, order] = if which == "a1" {
        ["A1", "A2"]
    } else {
        ["A4, gain", "A4, order"]
    };
    verdict(&format!("{gain} (at least 3 in both shells)"), gains);
    verdict(&format!("{order} (at least 5 in both shells)"), orders);
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(|s| s.as_str()) {
        Some("gate0") if a.len() == 1 => gate0(),
        Some("cube") if a.len() == 5 && ["4", "6"].contains(&a[2].as_str()) => {
            let n = |i: usize| a[i].parse().unwrap();
            run_cube(n(1), n(2), n(3), Path::new(&a[4]))
        }
        Some("cost") if a.len() == 3 => cost(a[1].parse().unwrap(), a[2].parse().unwrap()),
        Some(what @ ("boxes" | "wave"))
            if a.len() == 5 && a[2..4].iter().all(|o| ["4", "6"].contains(&o.as_str())) =>
        {
            let n = |i: usize| a[i].parse().unwrap();
            let dir = Path::new(&a[4]);
            std::fs::create_dir_all(dir).unwrap();
            match what {
                "boxes" => run_hole_on_boxes(n(1), n(2), n(3), dir),
                _ => run_wave(n(1), n(2), n(3), dir),
            }
        }
        Some("cost-boxes") if a.len() == 3 => {
            let per_mass = a[1].parse().unwrap();
            let both = [4, 6].map(|o| hole_on_boxes(per_mass, o, o));
            compare(both, a[2].parse().unwrap(), step_boxes)
        }
        Some("judge-boxes") if a.len() == 4 && ["b1", "b3"].contains(&a[1].as_str()) => {
            judge_boxes(&a[1], Path::new(&a[2]), a[3].parse().unwrap())
        }
        Some("judge") if a.len() == 4 => judge(&a[1], Path::new(&a[2]), a[3].parse().unwrap()),
        _ => panic!("see the head of solver/examples/sixth_order_hole.rs"),
    }
}
