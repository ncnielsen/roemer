//! Convergence on the GPU (decision D30; convergence audit of 19 Dec 2026, gaps 1, 2 and 4): the problems with known
//! answers of the processor's convergence tests ([`numerical_relativity::convergence`]) run through the GPU's code
//! paths at three resolutions. On the coarsest grid the processor runs the same problem and every value must be
//! computationally equivalent (identical to the last bit); the GPU's own errors must fall at the expected order. With `--features emulate` the kernels
//! run as C++ on the processor (minutes), on a card in seconds.

use crate::fluid::GpuFluid;
use crate::fluid_tree::GpuFluidTree;
use crate::gpu_available;
use numerical_relativity::convergence::{self, wave_steps, wave_time};
use numerical_relativity::hydro::fluid_scheme::Reconstruction;
use numerical_relativity::hydro::fluid_options::Prolongation;
use numerical_relativity::hydro::fluid_tree::FluidTree;

const NS: [usize; 3] = [17, 33, 65];

/// The number of values whose bits differ between two point-major arrays.
fn differ(a: &[[f64; 5]], b: &[[f64; 5]]) -> usize {
    a.iter().flatten().zip(b.iter().flatten()).filter(|(x, y)| x.to_bits() != y.to_bits()).count()
}

/// The conserved and primitive variables of every box of two trees: the number of values that differ.
fn differ_tree(a: &FluidTree, b: &FluidTree) -> usize {
    let mut d = 0;
    for (la, lb) in a.fluids.iter().zip(&b.fluids) {
        for (fa, fb) in la.iter().zip(lb) {
            d += differ(&fa.u, &fb.u) + differ(&fa.q, &fb.q);
        }
    }
    d
}

fn orders(e: &[f64]) -> Vec<f64> {
    e.windows(2).map(|w| (w[0] / w[1]).log2()).collect()
}

/// GF-C1: the oblique wave through the single-grid fluid (`GpuFluid`, MC + HLLE): equal to the processor at n = 17,
/// second order.
#[test]
fn gpu_single_grid_fluid_oblique_wave_converges() {
    if !gpu_available() {
        println!("GF-C1 skipped: no GPU device");
        return;
    }
    let rec = Reconstruction::Mc;
    let t_end = wave_time(rec);
    let mut errs = Vec::new();
    for (k, &n) in NS.iter().enumerate() {
        let (g, mut cpu) = convergence::wave_fluid3d(n, rec);
        let mut gpu = GpuFluid::new(&cpu, &g).unwrap();
        let (steps, dt) = wave_steps(g.h(), rec, t_end);
        for _ in 0..steps {
            gpu.step(dt).unwrap();
            if k == 0 {
                cpu.step(dt).unwrap();
            }
        }
        let (u, q) = gpu.download().unwrap();
        if k == 0 {
            let d = differ(&cpu.u, &u) + differ(&cpu.q, &q);
            println!("GF-C1 n = {n}, {steps} steps: {d} of {} values differ from the processor", 10 * u.len());
            assert_eq!(d, 0);
        }
        errs.push(convergence::wave_error_points(&g, &q, t_end));
    }
    let o = orders(&errs);
    println!("GF-C1 oblique wave on the GPU, Fluid3d MC: L1(rho) {errs:?}; orders {:.2}, {:.2} (expected 2)", o[0], o[1]);
    assert!((1.8..2.5).contains(&o[1]), "order {:.2}", o[1]);
}

/// The oblique wave on the refinement-tree fluid on the GPU (`GpuFluidTree`) at the three resolutions: the errors,
/// after checking equality with the processor at the coarsest.
fn tree_errors_on_the_gpu(what: &str, rec: Reconstruction, refined: bool) -> Vec<f64> {
    let t_end = wave_time(rec);
    let mut errs = Vec::new();
    for (k, &n) in NS.iter().enumerate() {
        let (mut cpu, mut mirror) = (convergence::wave_tree(n, rec, refined, Prolongation::Mc), convergence::wave_tree(n, rec, refined, Prolongation::Mc));
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let (steps, dt) = wave_steps(2.0 / (n - 1) as f64, rec, t_end);
        for _ in 0..steps {
            gpu.step(dt).unwrap();
            if k == 0 {
                cpu.step(dt).unwrap();
            }
        }
        gpu.download_into(&mut mirror).unwrap();
        if k == 0 {
            let d = differ_tree(&cpu, &mirror);
            println!("{what} n = {n}, {steps} steps: {d} values differ from the processor");
            assert_eq!(d, 0);
        }
        errs.push(convergence::wave_error_tree(&mirror, t_end));
    }
    errs
}

/// GF-C2: through a refined box (MC): equal to the processor at n = 17, second order.
#[test]
fn gpu_tree_fluid_oblique_wave_through_a_refined_box_converges() {
    if !gpu_available() {
        println!("GF-C2 skipped: no GPU device");
        return;
    }
    let errs = tree_errors_on_the_gpu("GF-C2", Reconstruction::Mc, true);
    let o = orders(&errs);
    println!("GF-C2 oblique wave on the GPU, FluidTree with a refined box, MC: L1(rho) {errs:?}; orders {:.2}, {:.2} (expected 2)", o[0], o[1]);
    assert!((1.8..2.5).contains(&o[1]), "order {:.2}", o[1]);
}

/// GF-C3: one level, WENO-Z: equal to the processor at n = 17, fifth order (above 4.5).
#[test]
fn gpu_tree_fluid_oblique_wave_wenoz_converges() {
    if !gpu_available() {
        println!("GF-C3 skipped: no GPU device");
        return;
    }
    let errs = tree_errors_on_the_gpu("GF-C3", Reconstruction::WenoZ, false);
    let o = orders(&errs);
    println!("GF-C3 oblique wave on the GPU, FluidTree one level, WENO-Z: L1(rho) {errs:?}; orders {:.2}, {:.2} (expected 5)", o[0], o[1]);
    assert!((4.5..9.0).contains(&o[1]), "order {:.2}", o[1]);
}

/// GF-C4: the circularly polarised Alfvén wave along (1, 2, 0)/√5 on the refinement-tree fluid with the magnetic field
/// (`GpuFluidTree`, constrained transport, MC + HLLE; [`convergence::alfven_tree`]) at n = 17, 33, 65 to t = 0.2:
/// equal to the processor at n = 17 (the fluid and the magnetic state), and the error of v^z in |x|, |y|, |z| ≤ 0.5
/// falls at second order.
#[test]
fn gpu_oblique_alfven_wave_converges() {
    if !gpu_available() {
        println!("GF-C4 skipped: no GPU device");
        return;
    }
    let t_end = convergence::ALFVEN_TREE_TIME;
    let mut errs = Vec::new();
    for (k, &n) in NS.iter().enumerate() {
        let (mut cpu, mut mirror) = (convergence::alfven_tree(n), convergence::alfven_tree(n));
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let h = 2.0 / (n - 1) as f64;
        let steps = (t_end / (0.25 * h)).ceil() as usize;
        let dt = t_end / steps as f64;
        for _ in 0..steps {
            gpu.step(dt).unwrap();
            if k == 0 {
                cpu.step(dt).unwrap();
            }
        }
        gpu.download_into(&mut mirror).unwrap();
        if k == 0 {
            let mut d = differ_tree(&cpu, &mirror);
            for (fa, fb) in cpu.fluids.iter().flatten().zip(mirror.fluids.iter().flatten()) {
                let (ma, mb) = (&fa.mag, &fb.mag);
                d += ma.iter().zip(mb).filter(|(x, y)| x.to_bits() != y.to_bits()).count();
            }
            println!("GF-C4 n = {n}, {steps} steps: {d} values differ from the processor");
            assert_eq!(d, 0);
        }
        errs.push(convergence::alfven_error_tree(&mirror, t_end));
    }
    let o = orders(&errs);
    println!("GF-C4 oblique Alfven wave on the GPU, FluidTree with the field, MC: L1(v_z) {errs:?}; orders {:.2}, {:.2} (expected 2)", o[0], o[1]);
    assert!((1.8..2.5).contains(&o[1]), "order {:.2}", o[1]);
}

/// GF-C5: Michel accretion onto a Schwarzschild black hole (Kerr–Schild, Cowling, hydro-excision inside 1.5 M;
/// [`convergence::michel_tree`]) on the GPU at h = M/2, M/4, M/8 to t = 1 M: equal to the processor at h = M/2, and
/// the error of ρ in 2.2 M ≤ r ≤ 3.6 M falls at second order (MC).
#[test]
fn gpu_michel_accretion_converges() {
    if !gpu_available() {
        println!("GF-C5 skipped: no GPU device");
        return;
    }
    let t_end = 1.0;
    let mut errs = Vec::new();
    for (k, &h) in [0.5, 0.25, 0.125].iter().enumerate() {
        let (mut cpu, mut mirror) = (convergence::michel_tree(h, 4.0, Reconstruction::Mc), convergence::michel_tree(h, 4.0, Reconstruction::Mc));
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let steps = (t_end / (0.15 * h)).ceil() as usize;
        let dt = t_end / steps as f64;
        for _ in 0..steps {
            gpu.step(dt).unwrap();
            if k == 0 {
                cpu.step(dt).unwrap();
            }
        }
        gpu.download_into(&mut mirror).unwrap();
        if k == 0 {
            let d = differ_tree(&cpu, &mirror);
            println!("GF-C5 h = {h}, {steps} steps: {d} values differ from the processor");
            assert_eq!(d, 0);
        }
        errs.push(convergence::michel_error(&mirror));
    }
    let o = orders(&errs);
    println!("GF-C5 Michel accretion on the GPU: errors {errs:?}; orders {:.2}, {:.2} (expected 2)", o[0], o[1]);
    assert!((1.8..2.5).contains(&o[1]), "order {:.2}", o[1]);
}

/// The TOV star's F and H1 with the spacetime fixed at finest spacings 1, 0.5, 0.25 (or NR_FMODE_SPACINGS) on the card alone, five F periods
/// (`solver/tests/convergence_tov_fmode.rs` on the processor). NR_FMODE_SERIES=DIR writes the central density.
#[test]
#[ignore = "long: run with --ignored on a card"]
fn gpu_tov_fmode_converges() {
    assert!(gpu_available(), "no GPU device");
    let f_ref = convergence::TOV_F_COWLING_KHZ * 1e3 * convergence::TIME_UNIT_S;
    let hs: Vec<f64> = std::env::var("NR_FMODE_SPACINGS").map_or(vec![1.0, 0.5, 0.25], |v| v.split(',').map(|x| x.trim().parse().expect("a spacing")).collect());
    let mut errs = Vec::new();
    for &hf in &hs {
        let t0 = std::time::Instant::now();
        let mut mirror = convergence::tov_tree(hf, true, -0.005);
        let mut gpu = GpuFluidTree::new(&mirror).unwrap();
        let dt = 0.5 * hf;
        let (mut ts, mut rho) = (vec![0.0], vec![mirror.density_at([0.0; 3])]);
        for k in 1..=(5.0 / f_ref / dt).ceil() as usize {
            gpu.step(dt).unwrap();
            gpu.download_density(&mut mirror).unwrap();
            ts.push(k as f64 * dt);
            rho.push(mirror.density_at([0.0; 3]));
        }
        if let Ok(dir) = std::env::var("NR_FMODE_SERIES") {
            let rows: String = ts.iter().zip(&rho).map(|(t, r)| format!("{t} {r:e}\n")).collect();
            std::fs::write(format!("{dir}/gpu_central_density_{hf}.txt"), rows).expect("the series");
        }
        let [f, h1] = convergence::fundamental_and_overtone(&ts, &rho, f_ref, convergence::H1_OVER_F_COWLING).map(convergence::to_khz);
        errs.push(f / convergence::TOV_F_COWLING_KHZ - 1.0);
        println!("finest h = {hf}: F {f:.4} kHz ({:+.2} %), H1 {h1:.4} kHz ({:+.2} %), {:.0} s", 100.0 * errs[errs.len() - 1], 100.0 * (h1 / convergence::TOV_OVERTONES_COWLING_KHZ[0] - 1.0), t0.elapsed().as_secs_f64());
    }
    for w in errs.windows(2) {
        println!("order {:.2}", (w[0].abs() / w[1].abs()).log2());
    }
    assert!(errs[errs.len() - 1].abs() < errs[0].abs(), "{errs:?}");
}

/// GF-C6: the stable TOV star's F-mode on the GPU (two levels, finest spacing 1, Cowling; [`convergence::tov_tree`]),
/// five periods: the central density is computationally equivalent to the processor's at every coarse step, and the frequency is
/// the processor's test's (`tov_fmode_cowling_coarse`). The convergence runs are ignored: `gpu_tov_fmode_converges` here,
/// and the processor's.
#[test]
fn gpu_tov_fmode_matches_cpu() {
    if !gpu_available() {
        println!("GF-C6 skipped: no GPU device");
        return;
    }
    let hf = 1.0;
    let (mut cpu, mut mirror) = (convergence::tov_tree(hf, true, -0.005), convergence::tov_tree(hf, true, -0.005));
    let mut gpu = GpuFluidTree::new(&mirror).unwrap();
    let f_ref = convergence::TOV_F_COWLING_KHZ * 1e3 * convergence::TIME_UNIT_S;
    let t_end = 5.0 / f_ref;
    let dt = 0.5 * hf;
    let steps = (t_end / dt).ceil() as usize;
    let (mut ts, mut rho) = (vec![0.0], vec![cpu.density_at([0.0; 3])]);
    for k in 1..=steps {
        cpu.step(dt).unwrap();
        gpu.step(dt).unwrap();
        gpu.download_density(&mut mirror).unwrap();
        let (a, b) = (cpu.density_at([0.0; 3]), mirror.density_at([0.0; 3]));
        assert_eq!(a.to_bits(), b.to_bits(), "step {k}: central density {a:e} on the processor, {b:e} on the GPU");
        ts.push(k as f64 * dt);
        rho.push(b);
    }
    gpu.download_into(&mut mirror).unwrap();
    let d = differ_tree(&cpu, &mirror);
    let khz = convergence::to_khz(convergence::fundamental_and_overtone(&ts, &rho, f_ref, convergence::H1_OVER_F_COWLING)[0]);
    println!("GF-C6 TOV F-mode on the GPU, finest h = {hf}, Cowling: {khz:.4} kHz (reference {}), {steps} steps; at the end {d} values differ from the processor", convergence::TOV_F_COWLING_KHZ);
    assert_eq!(d, 0);
    assert!((khz / convergence::TOV_F_COWLING_KHZ - 1.0).abs() < 0.25, "{khz} kHz");
}
