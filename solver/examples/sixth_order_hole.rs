//! The gates of `verification/sixth-order-0.20/PLAN_BOXES.md`: prints numbers and the criteria they are held against.
//!
//!     sixth_order_hole gate0                          # the right-hand sides of an exact hole at rest, fourth against sixth order
//!     sixth_order_hole cube PER_MASS ORDER T_END DIR  # gate A: the hole on one cube with PER_MASS points per mass; goes on from a saved state
//!     sixth_order_hole cost PER_MASS PAIRS            # gate A: time of a step on that cube, sixth order over fourth
//!     sixth_order_hole judge a1|a3|a4 DIR COST        # A1 and A2, A3, or A4, from the files that `cube` wrote
use roemer_core::spacetime::gh::{
    Excision, GhBoundary, GhGrid, GhParams,
    data::{KerrSchild, Spacetime, fields},
    equations::{G, H, NF},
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
    text.lines().skip(1).map(row).collect()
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
    let mut grids = [false, true].map(|sixth| cube(per_mass, sixth));
    let mut time = |k: usize| {
        let begin = std::time::Instant::now();
        step(&mut grids[k]);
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
        Some("judge") if a.len() == 4 => judge(&a[1], Path::new(&a[2]), a[3].parse().unwrap()),
        _ => panic!("see the head of solver/examples/sixth_order_hole.rs"),
    }
}
