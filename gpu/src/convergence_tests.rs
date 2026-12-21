//! Convergence on the GPU path (D30; convergence audit of 19 Dec 2026, gap 2): exact-solution problems run through
//! the GPU code, each checking two things: the order of the error against the exact solution measured from the GPU
//! runs, and that the GPU run is computationally equivalent to the processor's (identical to the last bit) on the coarsest grid (so the processor's
//! convergence tests cover the GPU kernels on these data, and the GPU's order is the processor's).
//!
//! - GC1: the Teukolsky (1982) ℓ = 2 wave on one box with the Sommerfeld band (`GpuRefinedTree` with one level),
//!   frozen gauge, n = 25, 49; expected 4.
//! - GC2: the Teukolsky wave crossing a refinement interface (two levels, the fine box of half-width 1 inside one of
//!   half-width 4), to t = 1.5, when the wave has moved out through the interface; expected 2–4 (the interface's time
//!   interpolation is 2nd order), asserted > 3.
//! - GC3: an oblique free-streaming M1 pulse (E a Gaussian, F = E n, n = (1, 1, 0)/√2, exact advection at the speed
//!   of light) through a static low-density fluid with every neutrino process off, on one box of the fluid tree
//!   (`GpuFluidTree`), h = 0.1, 0.05 (3 and 6 cells per width); expected 2 asymptotically, but at this resolution the
//!   scheme's limiter (first-order flux at the extremum) gives 1.5, as on the processor (`m1::convergence_tests`, which
//!   follows the order to 1.8 at 25–50 cells per width along an axis); asserted > 1.3.
//!   The M1 diffusion limit of `m1::tests::diffusion_limit` needs fixed scattering opacities,
//!   which only the processor's test harness can set (the GPU computes the coefficients from the table), so it is not
//!   run here.
//!
//! Without a device (and without `--features emulate`) the tests say so and pass. On a card:
//! `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib convergence_tests -- --nocapture --test-threads 1`

use crate::fluid_tree::GpuFluidTree;
use crate::gpu_available;
use crate::refine_tree::GpuRefinedTree;
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_tree::FluidTree;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::{Gauge, Z4cParams, Z_CHI, Z_GT};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

#[path = "../../solver/tests/common/teukolsky.rs"]
mod teukolsky;
use teukolsky::teukolsky_data_about;

/// The wave's centre: off the grid points (the boxes are centred on the origin, which is a point of every box).
const CENTRE: [f64; 3] = [0.013, 0.021, 0.034];

fn teukolsky_data(t: f64) -> impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync {
    teukolsky_data_about(t, CENTRE)
}

/// The number of values of two trees that differ in their bits, and the number compared.
fn tree_differs(a: &RefinedTree, b: &RefinedTree) -> (usize, usize) {
    let (mut diff, mut total) = (0, 0);
    for (x, y) in a.levels.iter().flatten().zip(b.levels.iter().flatten()) {
        assert_eq!(x.origin, y.origin);
        total += x.grid.raw().len();
        diff += x.grid.raw().iter().zip(y.grid.raw()).filter(|(u, v)| u.to_bits() != v.to_bits()).count();
    }
    (diff, total)
}

/// The relative metric error of the Teukolsky wave at time t on every level within r ≤ r_max (on the coarse levels
/// outside the next finer box), 2 points of each box's edge left out.
fn teukolsky_tree_error(t: &RefinedTree, time: f64, r_max: f64) -> f64 {
    let exact = teukolsky_data(time);
    let (mut e, mut scale): (f64, f64) = (0.0, 0.0);
    for (l, level) in t.levels.iter().enumerate() {
        for nd in level {
            let g = &nd.grid;
            let n = g.n();
            for i in 2..n - 2 {
                for j in 2..n - 2 {
                    for k in 2..n - 2 {
                        let p = g.point(i, j, k);
                        let x = [p[0] + nd.origin[0], p[1] + nd.origin[1], p[2] + nd.origin[2]];
                        if x[0] * x[0] + x[1] * x[1] + x[2] * x[2] > r_max * r_max {
                            continue;
                        }
                        if l + 1 < t.levels.len() && t.levels[l + 1].iter().any(|c| c.contains(x)) {
                            continue;
                        }
                        let (ge, _, _, _) = exact(x);
                        let chi = g.get(i, j, k, Z_CHI);
                        for c in 0..6 {
                            let d = (g.get(i, j, k, Z_GT + c) / chi - ge[c]).abs();
                            e = if d.is_nan() { f64::INFINITY } else { e.max(d) };
                            let flat = if c == 0 || c == 3 || c == 5 { 1.0 } else { 0.0 };
                            scale = scale.max((ge[c] - flat).abs());
                        }
                    }
                }
            }
        }
    }
    e / scale
}

/// Run a Teukolsky tree on the GPU to t_end (and on the processor too when `with_cpu`): the GPU's error, and the
/// number of values that differ from the processor's run (0 when not compared) out of the total.
fn teukolsky_on_gpu(layout: &dyn Fn() -> Vec<Vec<(Z4cGrid, [f64; 3])>>, h0: f64, t_end: f64, r_max: f64, with_cpu: bool) -> (f64, usize, usize) {
    let make = || {
        let mut t = RefinedTree::new(layout()).unwrap();
        t.fill_from_adm(teukolsky_data(0.0));
        t
    };
    let mut t = make();
    let params = Z4cParams::default().with_damping(0.0, 0.0).with_gauge(Gauge::frozen());
    let dt = 0.25 * h0;
    let steps = (t_end / dt).round() as usize;
    let mut gpu = GpuRefinedTree::new(&t).unwrap();
    let mut cpu = if with_cpu { Some(make()) } else { None };
    for _ in 0..steps {
        gpu.step(dt, &params, 0.0).unwrap();
        if let Some(c) = cpu.as_mut() {
            c.step(dt, &params, 0.0);
        }
    }
    gpu.download_into(&mut t).unwrap();
    let (diff, total) = match &cpu {
        Some(c) => tree_differs(c, &t),
        None => (0, 0),
    };
    (teukolsky_tree_error(&t, steps as f64 * dt, r_max), diff, total)
}

/// GC1: the Teukolsky wave on one box on the GPU, n = 25, 49 (half-width 3) to t = 0.5: order > 3.5, and the GPU
/// is computationally equivalent to the processor at n = 25.
#[test]
fn gpu_teukolsky_wave_converges() {
    if !gpu_available() {
        println!("GC1 skipped: no GPU device");
        return;
    }
    let run = |n: usize, with_cpu: bool| {
        let h = 6.0 / (n - 1) as f64;
        teukolsky_on_gpu(&|| vec![vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), [0.0; 3])]], h, 0.5, 1.5, with_cpu)
    };
    let (e1, diff, total) = run(25, true);
    let (e2, _, _) = run(49, false);
    let order = (e1 / e2).log2();
    println!("GC1 Teukolsky wave on the GPU ({}), n = 25/49, t = 0.5: relative metric error {e1:.3e} -> {e2:.3e}, order {order:.2} (expected 4); n = 25: {diff} of {total} values differ from the processor", crate::device::BACKEND);
    assert_eq!(diff, 0, "the GPU differs from the processor in {diff} of {total} values");
    assert!(order > 3.5, "order {order:.2}");
}

/// GC2: the Teukolsky wave through a refinement interface on the GPU: coarse half-width 4 at h0 = 0.25, 0.125, a fine
/// box of half-width 1 at h0/2, to t = 1.5; the error within r ≤ 2.5 on both levels. Order > 3, and the GPU is computationally equivalent
/// to the processor at h0 = 0.25.
#[test]
fn gpu_teukolsky_wave_through_a_refinement_interface_converges() {
    if !gpu_available() {
        println!("GC2 skipped: no GPU device");
        return;
    }
    let run = |h0: f64, with_cpu: bool| {
        let n0 = (4.0 / h0).round() as usize * 2 + 1;
        let n1 = (1.0 / (0.5 * h0)).round() as usize * 2 + 1;
        let layout = || vec![vec![(Z4cGrid::new(n0, h0, Z4cBoundary::Sommerfeld), [0.0; 3])], vec![(Z4cGrid::new(n1, 0.5 * h0, Z4cBoundary::Sommerfeld), [0.0; 3])]];
        teukolsky_on_gpu(&layout, h0, 1.5, 2.5, with_cpu)
    };
    let (e1, diff, total) = run(0.25, true);
    let (e2, _, _) = run(0.125, false);
    let order = (e1 / e2).log2();
    println!("GC2 Teukolsky wave through a refinement interface on the GPU ({}), h0 = 0.25/0.125, t = 1.5: relative metric error {e1:.3e} -> {e2:.3e}, order {order:.2} (expected 2-4); h0 = 0.25: {diff} of {total} values differ from the processor", crate::device::BACKEND);
    assert_eq!(diff, 0, "the GPU differs from the processor in {diff} of {total} values");
    assert!(order > 3.0, "order {order:.2}");
}

/// The free-streaming pulse on the fluid tree: one box of `n` points (half-width 1.2), a static fluid at ρ = 10⁻⁸
/// in flat space (Cowling), M1 with every process off; the pulse in ν_e.
fn m1_pulse_tree(n: usize) -> FluidTree {
    use numerical_relativity::hydro::m1::{Initial, M1};
    let h = 2.4 / (n - 1) as f64;
    let mut t = RefinedTree::new(vec![vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
    t.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    let eos = crate::leakage::tests::leak_eos();
    let rho = 1e-8;
    // the table's cold part p = K ρ² (K = 100) with a little heat
    let mut f = FluidTree::new(t, FluidOptions::new(eos, 1e-10), |_| [rho, 0.0, 0.0, 0.0, 1.1 * 100.0 * rho * rho], Z4cParams::default(), 0.1, true).unwrap();
    f.set_ye_with(|_, rho, lt| numerical_relativity::hydro::neutrinos::model_beta_ye(rho, lt.exp())).unwrap();
    let off = numerical_relativity::hydro::neutrinos::Leakage { beta: false, pair: false, plasmon: false, bremsstrahlung: false, ..Default::default() };
    f.enable_m1(M1 { initial: Initial::Zero, rates: off, ..Default::default() }).unwrap();
    let fl = &mut f.fluids[0][0];
    for p in 0..fl.rad.len() {
        let e = m1_pulse_exact(fl.centre_of(p), 0.0);
        let r = &mut fl.rad[p];
        *r = [0.0; numerical_relativity::hydro::m1::NR];
        r[0] = e;
        r[1] = e;
        r[2] = e * std::f64::consts::FRAC_1_SQRT_2;
        r[3] = e * std::f64::consts::FRAC_1_SQRT_2;
    }
    f
}

/// The exact pulse: a Gaussian of width 0.3 from (−0.25, −0.25, 0) moving along (1, 1, 0)/√2 at the speed of light.
fn m1_pulse_exact(x: [f64; 3], t: f64) -> f64 {
    let s = std::f64::consts::FRAC_1_SQRT_2 * t;
    let d = [x[0] + 0.25 - s, x[1] + 0.25 - s, x[2]];
    (-(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) / 0.09).exp()
}

/// The relative L1 error of E of ν_e over the active cells.
fn m1_pulse_error(f: &FluidTree, t: f64) -> f64 {
    let fl = &f.fluids[0][0];
    let nc = fl.nc;
    let (mut err, mut norm) = (0.0, 0.0);
    for p in 0..fl.rad.len() {
        let c = [p / (nc * nc), (p / nc) % nc, p % nc];
        if !(0..3).all(|a| fl.active(c[a])) {
            continue;
        }
        let ex = m1_pulse_exact(fl.centre_of(p), t);
        err += (fl.rad[p][1] - ex).abs();
        norm += ex;
    }
    err / norm
}

/// GC3: the oblique free-streaming M1 pulse on the GPU, h = 0.1, 0.05, to t = 0.5: order > 1.3 (measured 1.48; 2 only
/// asymptotically, see the module's notes), and the GPU is computationally equivalent to the processor at h = 0.1 (radiation, fluid and
/// spacetime of the box).
#[test]
fn gpu_m1_free_streaming_pulse_converges() {
    if !gpu_available() {
        println!("GC3 skipped: no GPU device");
        return;
    }
    let run = |n: usize, with_cpu: bool| {
        let mut f = m1_pulse_tree(n);
        let h = 2.4 / (n - 1) as f64;
        let dt = 0.25 * h;
        let steps = (0.5 / dt).round() as usize;
        let mut gpu = GpuFluidTree::new(&f).unwrap();
        let mut cpu = if with_cpu { Some(m1_pulse_tree(n)) } else { None };
        for _ in 0..steps {
            gpu.step(dt).unwrap();
            if let Some(c) = cpu.as_mut() {
                c.step(dt).unwrap();
            }
        }
        gpu.download_into(&mut f).unwrap();
        let (mut diff, mut total) = (0, 0);
        if let Some(c) = &cpu {
            let (a, b) = (&c.fluids[0][0], &f.fluids[0][0]);
            for (x, y) in [(a.rad.iter().flatten().copied().collect::<Vec<f64>>(), b.rad.iter().flatten().copied().collect::<Vec<f64>>()), (a.chi.iter().flatten().copied().collect(), b.chi.iter().flatten().copied().collect())] {
                total += x.len();
                diff += x.iter().zip(&y).filter(|(u, v)| u.to_bits() != v.to_bits()).count();
            }
            let (d, t) = tree_differs(&c.tree, &f.tree);
            diff += d;
            total += t;
            for (x, y) in a.u.iter().zip(&b.u) {
                total += x.len();
                diff += x.iter().zip(y).filter(|(u, v)| u.to_bits() != v.to_bits()).count();
            }
        }
        (m1_pulse_error(&f, steps as f64 * dt), diff, total, f.m1_fallbacks)
    };
    let (e1, diff, total, fb1) = run(25, true);
    let (e2, _, _, fb2) = run(49, false);
    let order = (e1 / e2).log2();
    println!(
        "GC3 oblique free-streaming M1 pulse on the GPU ({}), h = 0.1/0.05, t = 0.5: relative L1 error {e1:.3e} -> {e2:.3e}, order {order:.2} (expected 1.5 at this resolution, 2 asymptotically); h = 0.1: {diff} of {total} values differ from the processor; fallbacks {fb1}, {fb2}",
        crate::device::BACKEND
    );
    assert_eq!(diff, 0, "the GPU differs from the processor in {diff} of {total} values");
    assert!(order > 1.3, "order {order:.2}");
}
