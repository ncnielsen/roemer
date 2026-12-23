//! What a card needs for one launch, for blocks of different sizes and for a refinement tree: the numbers of step S0 of
//! `plan_multi_gpu.md`. About 20 minutes on an RTX 4090.
//!
//! `cargo run --release -p numerical-relativity-gpu --example block_speed` (with `quick`: small grids, to try the program)

use numerical_relativity::mesh::refinement_tree::{FollowTarget, RefinedTree};
use numerical_relativity::run::runner::RefinedStepper;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::device::{LaunchConfig, PushKernelArg};
use numerical_relativity_gpu::multi::{BlockedTree, Options};
use numerical_relativity_gpu::{Gpu, GpuRefinedTree, GpuZ4c};
use std::time::Instant;

type Res<T> = Result<T, String>;
const EPS: f64 = 0.1;

/// A smooth pulse with a shift that is nowhere zero (a zero shift would skip the advection terms).
fn pulse(x: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
    let a = (-(x[0] * x[0] + x[1] * x[1] + 0.5 * x[2] * x[2]) / 9.0).exp();
    ([1.0 + 0.01 * a, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0 - 0.05 * a, [0.01 + 0.02 * a, -0.01, 0.005])
}

/// Mean seconds of `step` over at least `seconds` (and one call) after one call that is not counted; `sync` waits for the card.
fn time<T>(s: &mut T, seconds: f64, step: impl Fn(&mut T) -> Res<()>, sync: impl Fn(&T) -> Res<()>) -> Res<f64> {
    step(s)?;
    sync(s)?;
    let (t, mut calls) = (Instant::now(), 0);
    while calls < 1 || t.elapsed().as_secs_f64() < seconds {
        step(s)?;
        sync(s)?;
        calls += 1;
    }
    Ok(t.elapsed().as_secs_f64() / calls as f64)
}

/// Part 1: One launch of a kernel that does nothing: the processor's time to issue it, and all of it.
fn launches(count: usize) -> Res<()> {
    let gpu = Gpu::open(0)?;
    let e = |e| format!("{e:?}");
    let f = gpu.load("extern \"C\" __global__ void nothing(double* a, int n) { if (n < 0) a[0] = 0.0; }", &["nothing"])?;
    let mut a = gpu.stream.alloc_zeros::<f64>(1).map_err(e)?;
    for (name, grid) in [("1 block of 128 threads", 1), ("864 blocks (48³ points)", 864)] {
        gpu.stream.synchronize().map_err(e)?;
        let t = Instant::now();
        for _ in 0..count {
            let mut k = gpu.stream.launch_builder(&f[0]);
            k.arg(&mut a).arg(&0i32);
            unsafe { k.launch(LaunchConfig { grid_dim: (grid, 1, 1), block_dim: (128, 1, 1), shared_mem_bytes: 0 }) }.map_err(e)?;
        }
        let issued = t.elapsed().as_secs_f64();
        gpu.stream.synchronize().map_err(e)?;
        println!("launch, {name}: issued in {:.2} µs, done in {:.2} µs", 1e6 * issued / count as f64, 1e6 * t.elapsed().as_secs_f64() / count as f64);
    }
    Ok(())
}

fn grid(n: usize) -> Z4cGrid {
    let mut g = Z4cGrid::new(n, 0.1, Z4cBoundary::Sommerfeld);
    g.fill_from_adm(pulse);
    g
}

/// ns per point and stage of a step that took `seconds`.
fn ns(seconds: f64, points: usize) -> f64 {
    1e9 * seconds / (4 * points) as f64
}

/// Part 2: One uniform grid: as one box (`GpuZ4c`), and in blocks on one card.
fn uniform(sizes: &[usize], blocks: &[usize], seconds: f64) -> Res<()> {
    let p = Z4cParams::default();
    for &n in sizes {
        let g = grid(n);
        let mut one = GpuZ4c::new(n, 0.1, 22, g.raw())?;
        let t = time(&mut one, seconds, |z| z.step_rk4(1e-4, &p, EPS).map_err(Into::into), |z| z.synchronize())?;
        println!("uniform {n}³, one box: {:.2} ns per point and stage", ns(t, n * n * n));
        drop(one);
        let tree = RefinedTree::new(vec![vec![(g, [0.0; 3])]])?;
        for &block_points in blocks.iter().filter(|&&b| b <= n) {
            let mut b = BlockedTree::new(&tree, vec![Gpu::open(0)?], Options { block_points: Some(block_points), ..Options::default() })?;
            let t = time(&mut b, seconds, |b| b.step(1e-4, &p, EPS), |b| b.synchronize())?;
            println!("uniform {n}³, blocks of about {block_points}: {:.2} ns per point and stage", ns(t, n * n * n));
        }
    }
    Ok(())
}

/// Mean seconds to move every chain's boxes by a cell or more, there and back twice.
fn moves<T: RefinedStepper>(g: &mut T, start: &RefinedTree, holes: &[[f64; 3]], sync: impl Fn(&T) -> Res<()>) -> Res<f64> {
    let boxes = start.levels.iter().map(|l| l.iter().map(|b| (b.grid.empty_like_with(None), b.origin)).collect()).collect();
    let mut layout = RefinedTree::new(boxes)?;
    sync(g)?;
    let t = Instant::now();
    for k in 0..4 {
        let to: Vec<[f64; 3]> = holes.iter().map(|h| [h[0], h[1] + if k % 2 == 0 { 0.25 } else { 0.0 }, h[2]]).collect();
        if !g.follow(&mut layout, 4, FollowTarget::Punctures(&to)).map_err(|e| e.to_string())? {
            return Err("the boxes did not move".into());
        }
    }
    sync(g)?;
    Ok(t.elapsed().as_secs_f64() / 4.0)
}

/// Part 3: The R1 binary's boxes (four common levels of `points` per side, then chains of `chain`), apart and merged: one card's
/// tree and the same in blocks.
fn trees(points: usize, chain: usize, merged: usize, levels: usize, blocks: &[usize], seconds: f64) -> Res<()> {
    let p = Z4cParams::default();
    for (name, n_chain, holes) in [("apart", chain, vec![[-3.25, 0.0, 0.0], [3.25, 0.0, 0.0]]), ("merged", merged, vec![[0.0; 3]])] {
        let layout = RefinedTree::puncture_layout(points, n_chain, 2.0, levels, 4, [0.0; 3], &holes);
        let mut t = RefinedTree::new(layout)?;
        t.levels[0][0].grid.set_radpower(Some(1.0));
        t.fill_from_adm(pulse);
        let boxes: Vec<Vec<usize>> = t.levels.iter().map(|l| l.iter().map(|b| b.grid.n()).collect()).collect();
        // points × steps of one coarse step
        let work: usize = boxes.iter().enumerate().map(|(l, b)| b.iter().map(|n| n.pow(3)).sum::<usize>() << l).sum();
        println!("R1's boxes {name}: {boxes:?}, {:.1} M point-steps per coarse step", work as f64 / 1e6);
        let mut one = GpuRefinedTree::new(&t)?;
        let sync = |g: &GpuRefinedTree| g.synchronize();
        let s = time(&mut one, seconds, |g| g.step(1e-3, &p, EPS).map_err(Into::into), sync)?;
        let m = moves(&mut one, &t, &holes, sync)?;
        println!("  one card's tree: {s:.3} s per coarse step, {:.2} ns per point and stage; {:.1} ms to move the boxes", ns(s, work), 1e3 * m);
        drop(one);
        for &block_points in blocks {
            let mut b = BlockedTree::new(&t, vec![Gpu::open(0)?], Options { block_points: Some(block_points), ..Options::default() })?;
            let s = time(&mut b, seconds, |b| b.step(1e-3, &p, EPS), |b| b.synchronize())?;
            let m = moves(&mut b, &t, &holes, |b| b.synchronize())?;
            println!("  blocks of about {block_points}: {s:.3} s per coarse step, {:.2} ns per point and stage; {:.1} ms to move the boxes", ns(s, work), 1e3 * m);
        }
    }
    Ok(())
}

/// Part 4: The same step for a while: does the card slow down when it is warm?
fn sustained(n: usize, minutes: f64) -> Res<()> {
    let p = Z4cParams::default();
    let mut z = GpuZ4c::new(n, 0.1, 22, grid(n).raw())?;
    let start = Instant::now();
    while start.elapsed().as_secs_f64() < 60.0 * minutes {
        let t = time(&mut z, 10.0f64.min(20.0 * minutes), |z| z.step_rk4(1e-6, &p, EPS).map_err(Into::into), |z| z.synchronize())?;
        println!("sustained, {n}³, after {:.0} s: {:.2} ns per point and stage", start.elapsed().as_secs_f64(), ns(t, n * n * n));
    }
    Ok(())
}

fn main() -> Res<()> {
    if std::env::args().any(|a| a == "quick") {
        launches(10)?;
        uniform(&[17], &[8, 17], 0.0)?;
        trees(49, 21, 25, 5, &[24], 0.0)?;
        return sustained(17, 0.001);
    }
    launches(100_000)?;
    uniform(&[24, 32, 48, 64, 97, 129, 149], &[24, 32, 48, 64, 97], 5.0)?;
    trees(81, 45, 97, 7, &[32, 48, 64, 128], 20.0)?;
    sustained(149, 3.0)
}
