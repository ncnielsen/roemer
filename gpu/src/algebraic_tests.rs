//! The card's operation against the processor's, bit for bit; the paths of run files are compared in `tests/algebraic_on_the_card.rs`.
use super::*;
use crate::cosmology::GpuPeriodic;
use crate::{gpu_available, GpuRefined, RamExpansionZ4c, Storage};
use numerical_relativity::mesh::refinement::{nested_cubes, Refined};
use numerical_relativity::run::simulation::{CpuZ4c, Evolver, Integrator};
use numerical_relativity::spacetime::z4c::{Formulation, Z4C_FIELDS, Z_GT};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

fn on(f: Formulation) -> Z4cParams {
    Z4cParams::default().with_formulation(f).with_impose_algebraic_constraints(true)
}

/// Assert the same bits (every NaN is the same).
fn same(label: &str, cpu: &[f64], gpu: &[f64]) {
    let bits = |v: f64| if v.is_nan() { f64::NAN.to_bits() } else { v.to_bits() };
    let bad = cpu.iter().zip(gpu).filter(|(a, b)| bits(**a) != bits(**b)).count();
    assert!(cpu.len() == gpu.len() && bad == 0, "{label}: {bad} of {} values differ", cpu.len());
}

/// Wavy data: every field varies in every direction, on a grid of n³ points.
fn wavy(n: usize, h: f64, boundary: Z4cBoundary) -> Z4cGrid {
    let mut g = Z4cGrid::new(n, h, boundary);
    fill(&mut g);
    g
}

fn data(l: f64) -> impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync {
    move |x| {
        let s: [f64; 3] = std::array::from_fn(|a| (2.0 * std::f64::consts::PI * x[a] / l).sin());
        let e = 0.03;
        ([1.0 + e * s[1], e * s[2], 0.5 * e * s[0], 1.0 - e * s[0], e * s[1], 1.0 + e * s[2]], [e * s[0], 0.2 * e, e * s[1], 0.0, -e * s[2], 0.4 * e * s[0]], 1.0 - e * s[0], [e * s[1], -e * s[2], e * s[0]])
    }
}

fn fill(g: &mut Z4cGrid) {
    let l = g.n() as f64 * g.h();
    g.fill_from_adm(data(l));
}

fn skip(test: &str) -> bool {
    let none = !gpu_available();
    if none {
        println!("{test} skipped: no GPU device");
    }
    none
}

/// The kernel alone: determinants over many decades, and broken points, which stay as they are.
#[test]
fn the_kernel_is_the_processors_operation() {
    if skip("algebraic kernel") {
        return;
    }
    let mut g = wavy(9, 0.5, Z4cBoundary::Sommerfeld);
    for (p, u) in g.raw_mut().chunks_exact_mut(Z4C_FIELDS).enumerate() {
        let scale = 10f64.powf((p % 200) as f64 - 100.0);
        u[Z_GT..Z_GT + 6].iter_mut().for_each(|v| *v *= scale);
        match p % 97 {
            1 => u[Z_GT] = f64::NAN,
            2 => u[Z_GT] = -u[Z_GT],
            3 => u[Z_GT + 3] = f64::INFINITY,
            4 => u[Z_GT..Z_GT + 6].fill(0.0),
            _ => {}
        }
    }
    let mut z = GpuZ4c::for_grid(&g, Storage::Rk4).unwrap();
    z.end_step(&Z4cParams::default()).unwrap();
    let mut out = vec![0.0; g.raw().len()];
    z.download_state(&mut out).unwrap();
    same("without the option", g.raw(), &out);
    z.end_step(&on(Formulation::Z4c)).unwrap();
    z.download_state(&mut out).unwrap();
    g.impose_algebraic_constraints();
    same("the kernel", g.raw(), &out);
}

/// One grid with the outer band, RK4, every formulation.
#[test]
fn a_grid_steps_as_on_the_processor() {
    if skip("a grid with the algebraic constraints imposed") {
        return;
    }
    for f in Formulation::ALL {
        let (n, h, p) = (17, 0.4, on(f));
        let mut g = wavy(n, h, Z4cBoundary::Sommerfeld);
        let mut z = GpuZ4c::for_grid(&g, Storage::Rk4).unwrap();
        for _ in 0..3 {
            g.step_rk4(0.1, &p, 0.1);
            z.step_rk4(0.1, &p, 0.1).unwrap();
        }
        let mut out = vec![0.0; g.raw().len()];
        z.download_state(&mut out).unwrap();
        same(&format!("{f:?}"), g.raw(), &out);
        let v = g.algebraic_violation();
        assert!(v.det < 1e-13 && v.trace < 1e-13, "{f:?}: {v:?}");
    }
}

/// The low-storage integrator: the processor, the card, and the card with the state in the processor's memory in slabs.
#[test]
fn the_low_storage_steps_are_the_same_on_every_path() {
    if skip("low storage with the algebraic constraints imposed") {
        return;
    }
    let (n, h, p) = (19, 0.4, on(Formulation::Z4c));
    let g = wavy(n, h, Z4cBoundary::Sommerfeld);
    let mut cpu = CpuZ4c::from_params(g.clone(), p, Integrator::LowStorageRk4, 0.1);
    let mut z = GpuZ4c::for_grid(&g, Storage::LowStorage).unwrap();
    let mut slabs = RamExpansionZ4c::new(n, h, Z4C_FIELDS, g.raw(), 5).unwrap();
    for k in 0..2 {
        cpu.step(0.1 * k as f64, 0.1).unwrap();
        z.step_lsrk(0.1, &p, 0.1).unwrap();
        slabs.step_lsrk(0.1, &p, 0.1).unwrap();
    }
    let mut out = vec![0.0; g.raw().len()];
    z.download_state(&mut out).unwrap();
    same("on the card", cpu.host().raw(), &out);
    slabs.download_state(&mut out).unwrap();
    same("in slabs", cpu.host().raw(), &out);
    let v = cpu.host().algebraic_violation();
    assert!(v.det < 1e-13 && v.trace < 1e-13, "{v:?}");
}

/// A periodic grid (the ghost layers of the card's box are not part of the state).
#[test]
fn a_periodic_grid_steps_as_on_the_processor() {
    if skip("a periodic grid with the algebraic constraints imposed") {
        return;
    }
    let p = on(Formulation::Ccz4);
    let mut g = wavy(14, 0.3, Z4cBoundary::Periodic);
    let mut z = GpuPeriodic::of_grid(&g, p, 0.1).unwrap();
    for _ in 0..3 {
        g.step_rk4(0.07, &p, 0.1);
        z.step(0.07, 0.0).unwrap();
    }
    let mut out = vec![0.0; g.raw().len()];
    z.download(&mut out).unwrap();
    same("periodic", g.raw(), &out);
}

/// Fixed refinement (`GpuRefined`; trees are compared through run files).
#[test]
fn fixed_refinement_steps_as_on_the_processor() {
    if skip("fixed refinement with the algebraic constraints imposed") {
        return;
    }
    let p = on(Formulation::Z4c);
    let mut r = Refined::new(nested_cubes(21, 0.4, 3));
    r.fill_from_adm(data(8.0));
    let mut z = GpuRefined::new(&r).unwrap();
    for _ in 0..2 {
        r.step(0.1, &p, 0.1);
        z.step(0.1, &p, 0.1).unwrap();
    }
    let mut card = Refined::new(nested_cubes(21, 0.4, 3));
    z.download_into(&mut card).unwrap();
    for (l, (a, b)) in r.levels.iter().zip(&card.levels).enumerate() {
        same(&format!("level {l}"), a.raw(), b.raw());
        let v = a.algebraic_violation();
        assert!(v.det < 1e-13 && v.trace < 1e-13, "level {l}: {v:?}");
    }
}
