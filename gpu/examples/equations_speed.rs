//! The vacuum right-hand side printed from the equations' one text against the kernel written by hand, on a real card: the same bits, and how fast.
//! The deciding measurement of step 3 of `plan_rebuild_0.17.md`; its criteria are in `rebuild_equations_card.md`. One to two minutes.
//!
//! `cargo run --release -p numerical-relativity-gpu --example equations_speed` (AMD: with `--features hip`; with `quick`: small grids, to try the program)

use numerical_relativity::spacetime::card::{Order, PointFunction};
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS};
use numerical_relativity_gpu::{device, Gpu, GpuZ4c, Storage};
use std::time::Instant;

type Res<T> = Result<T, String>;
const EPS: f64 = 0.1;
const ROUNDS: usize = 5;
/// Half the width of the domain.
const HALF: f64 = 5.0;

/// Smooth fields near flat space, no two alike and none zero, the shift included.
fn state(n: usize) -> Vec<f64> {
    let x = |i: usize| -HALF + 2.0 * HALF * i as f64 / (n - 1) as f64;
    let mut d = Vec::with_capacity(Z4C_FIELDS * n * n * n);
    for p in 0..n * n * n {
        let at = [x(p / (n * n)), x(p / n % n), x(p % n)];
        for f in 0..Z4C_FIELDS {
            let k = |a: usize| 0.3 + 0.05 * ((f * (a + 2)) % 7) as f64;
            let flat = if [0, 1, 4, 6, 18].contains(&f) { 1.0 } else { 0.0 };
            d.push(flat + 0.011 + 0.01 * (k(0) * at[0] + k(1) * at[1] + k(2) * at[2] + f as f64).sin());
        }
    }
    d
}

/// Seconds per call, over so many calls.
fn time(g: &mut GpuZ4c, calls: usize, mut work: impl FnMut(&mut GpuZ4c) -> Res<()>) -> Res<f64> {
    g.synchronize().map_err(|e| e.to_string())?;
    let t = Instant::now();
    for _ in 0..calls {
        work(g)?;
    }
    g.synchronize().map_err(|e| e.to_string())?;
    Ok(t.elapsed().as_secs_f64() / calls as f64)
}

/// The middle, the smallest and the largest.
fn spread(mut t: Vec<f64>) -> [f64; 3] {
    t.sort_by(f64::total_cmp);
    [t[t.len() / 2], t[0], t[t.len() - 1]]
}

fn different(a: &[f64], b: &[f64]) -> usize {
    a.iter().zip(b).filter(|(a, b)| a.to_bits() != b.to_bits() && !(a.is_nan() && b.is_nan())).count()
}

fn main() -> Res<()> {
    let begun = Instant::now();
    let quick = std::env::args().any(|a| a == "quick");
    let (sizes, seconds): (&[usize], f64) = if quick { (&[17, 25], 0.02) } else { (&[65, 129, 193], 0.25) };
    let error = |e: numerical_relativity::Error| e.to_string();
    let p = Z4cParams::default();
    let (backend, (_, card)) = (device::BACKEND, device::card_name(&Gpu::open(0)?.ctx));
    println!("{card}, {backend}; Z4c, 1+log, Gamma driver, dissipation; {ROUNDS} rounds, the kernels in turns\n");

    // the kernels, compiled once
    let orders = [("printed, by output", Order::ByOutput), ("printed, few alive", Order::FewAlive { read_again_after: 30 })];
    let small = state(13);
    let mut kernels = Vec::new();
    let t = Instant::now();
    kernels.push(("by hand", GpuZ4c::new(13, 0.1, Z4C_FIELDS, &small).map_err(error)?));
    println!("by hand: compiled in {:.1} s", t.elapsed().as_secs_f64());
    for (name, order) in orders {
        let t = Instant::now();
        kernels.push((name, GpuZ4c::with_printed_equations(13, 0.1, &small, &p, EPS, order)?));
        let f = PointFunction::new(&p, EPS, order);
        println!("{name}: compiled in {:.1} s; {} operations in double precision, at most {} numbers alive as written", t.elapsed().as_secs_f64(), f.operations, f.alive);
    }

    println!("\n| grid | kernel | step, ns per point and stage (smallest–largest) | speed | right-hand side, ns per point | speed | values that differ |\n|---|---|---|---|---|---|---|");
    let mut fast_enough = vec![true; kernels.len()];
    let mut differ = 0;
    for &n in sizes {
        let (h, data) = (2.0 * HALF / (n - 1) as f64, state(n));
        // one grid for all, so that they use the same memory
        let mut g = kernels[0].1.sibling(n, h, &data, Storage::Rk4)?;
        g.set_radpower(Some(4.0)).map_err(error)?;

        // the bits: the right-hand side, and two steps of a usual length
        let mut results: Vec<[Vec<f64>; 2]> = Vec::new();
        let mut wrong = Vec::new();
        for (_, k) in &kernels {
            g.take_equations_of(k);
            g.upload_state(&data).map_err(error)?;
            g.rhs(&p, EPS).map_err(error)?;
            let rates = g.download_rhs().map_err(error)?;
            for _ in 0..2 {
                g.step_rk4(0.25 * h, &p, EPS).map_err(error)?;
            }
            let mut after = vec![0.0; data.len()];
            g.download_state(&mut after).map_err(error)?;
            if results.is_empty() {
                // (that something was computed)
                assert!(different(&after, &data) > data.len() / 2 && after.iter().all(|x| x.is_finite()));
                results.push([rates, after]);
                wrong.push(0);
            } else {
                wrong.push(different(&results[0][0], &rates) + different(&results[0][1], &after));
            }
        }
        drop(results);
        differ += wrong.iter().sum::<usize>();

        // the times: steps so short that the state stays what it is
        g.upload_state(&data).map_err(error)?;
        let step = |g: &mut GpuZ4c| g.step_rk4(1e-9 * h, &p, EPS).map_err(|e| e.to_string());
        let rates = |g: &mut GpuZ4c| g.rhs_interior(&p, EPS);
        let calls = |one: f64| ((seconds / one).ceil() as usize).max(1);
        time(&mut g, 2, step)?;
        time(&mut g, 2, rates)?;
        let (steps, evaluations) = (calls(time(&mut g, 2, step)?), calls(time(&mut g, 2, rates)?));
        let mut times = vec![[Vec::new(), Vec::new()]; kernels.len()];
        for round in 0..ROUNDS {
            for i in 0..kernels.len() {
                let i = (i + round) % kernels.len();
                g.take_equations_of(&kernels[i].1);
                times[i][0].push(time(&mut g, steps, step)?);
                times[i][1].push(time(&mut g, evaluations, rates)?);
            }
        }
        let times: Vec<[[f64; 3]; 2]> = times.into_iter().map(|t| t.map(spread)).collect();
        for (i, (name, _)) in kernels.iter().enumerate() {
            let [s, r] = times[i];
            let ns = |t: f64| 1e9 * t / (4 * n * n * n) as f64;
            // (the interior alone: three points at each side have no right-hand side of this kernel)
            let [speed, speed_rates] = [times[0][0][0] / s[0], times[0][1][0] / r[0]].map(|x| (100.0 * x).round() / 100.0);
            fast_enough[i] &= speed >= 1.0;
            println!(
                "| {n}³ | {name} | {:.2} ({:.2}–{:.2}) | {speed:.2} | {:.2} | {speed_rates:.2} | {} |",
                ns(s[0]), ns(s[1]), ns(s[2]), 1e9 * r[0] / (n - 6).pow(3) as f64, wrong[i]
            );
        }
    }
    println!("\nspeed: the middle time by hand divided by that of the kernel; at least 1.00 for whole steps at every size is the criterion (B3)");
    for (i, (name, _)) in kernels.iter().enumerate().skip(1) {
        println!("{name}: B3 {}", if fast_enough[i] { "met" } else { "NOT met" });
    }
    println!("values that differ: {differ} (B2: {})", if differ == 0 { "met" } else { "NOT met" });
    println!("{:.0} s in all", begun.elapsed().as_secs_f64());
    if differ > 0 { Err(format!("{differ} values differ")) } else { Ok(()) }
}
