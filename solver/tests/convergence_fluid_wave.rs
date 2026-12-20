//! The production 3D fluid updates on a smooth problem with a known answer (decision D30; convergence audit of
//! 19 Dec 2026, gap 1(a)): the oblique density wave of [`convergence::EntropyWave::OBLIQUE`] (ρ = 1 + 0.2 sin(π(x +
//! y − 0.5 t)), v = (0.3, 0.2, 0.1), p = 1, Γ = 5/3; an exact solution, oblique to the grid and moving along all three
//! axes) through the single-grid fluid (`Fluid3d`, vertex-centred) and the refinement-tree fluid (`FluidTree`,
//! cell-centred; one level, and with a refined box whose faces the wave crosses), on [−1, 1]³ with 17, 33 and 65
//! points per side (h = 1/8, 1/16, 1/32 on level 0). The mean |ρ − ρ_exact| over |x|, |y|, |z| ≤ 0.5 falls at the
//! order of the reconstruction where the solution is smooth: 2 for MC (to t = 0.1), 5 for WENO-Z (to t = 0.05, Δt ∝
//! h^{5/3}); through a refined box the coarse–fine interface (limited linear prolongation, second order; the MC
//! prolongation, `[fluid] prolongation = "mc"`, the run files' default since 0.10) sets the order. The tree's cells
//! start with the wave's cell means and are measured against them (`convergence::wave_tree`). The orders asserted
//! are those between the two finer grids (the coarsest, 11 points per wavelength along an axis, is not yet in the
//! asymptotic range for every scheme).
use numerical_relativity::convergence::{self, wave_steps, wave_time};
use numerical_relativity::hydro::fluid_options::Prolongation;
use numerical_relativity::hydro::fluid_scheme::Reconstruction;

const NS: [usize; 3] = [17, 33, 65];

fn orders(e: &[f64]) -> Vec<f64> {
    e.windows(2).map(|w| (w[0] / w[1]).log2()).collect()
}

fn fluid3d_errors(rec: Reconstruction) -> Vec<f64> {
    let t_end = wave_time(rec);
    NS.iter()
        .map(|&n| {
            let (g, mut f) = convergence::wave_fluid3d(n, rec);
            let (steps, dt) = wave_steps(g.h(), rec, t_end);
            for _ in 0..steps {
                f.step(dt).unwrap();
            }
            convergence::wave_error_points(&g, &f.q, t_end)
        })
        .collect()
}

fn tree_errors(rec: Reconstruction, refined: bool, how: Prolongation) -> Vec<f64> {
    let t_end = wave_time(rec);
    NS.iter()
        .map(|&n| {
            let mut f = convergence::wave_tree(n, rec, refined, how);
            let (steps, dt) = wave_steps(2.0 / (n - 1) as f64, rec, t_end);
            for _ in 0..steps {
                f.step(dt).unwrap();
            }
            convergence::wave_error_tree(&f, t_end)
        })
        .collect()
}

fn report(what: &str, e: &[f64], expected: f64, range: std::ops::Range<f64>) {
    let o = orders(e);
    println!("{what}: L1(rho) {} at n = 17, 33, 65; orders {:.2}, {:.2} (expected {expected})", e.iter().map(|v| format!("{v:.3e}")).collect::<Vec<_>>().join(", "), o[0], o[1]);
    assert!(range.contains(&o[1]), "{what}: order {:.2}, expected {expected}", o[1]);
}

#[test]
fn single_grid_fluid_oblique_wave_mc() {
    report("Fluid3d, oblique wave, MC + HLLE", &fluid3d_errors(Reconstruction::Mc), 2.0, 1.8..2.5);
}

/// The fifth-order scheme converges faster than 5 between these grids (the WENO-Z weights still approach the
/// optimal ones); asserted: above 4.5.
#[test]
fn single_grid_fluid_oblique_wave_wenoz() {
    report("Fluid3d, oblique wave, WENO-Z + HLLE", &fluid3d_errors(Reconstruction::WenoZ), 5.0, 4.5..9.0);
}

#[test]
fn tree_fluid_oblique_wave_mc() {
    report("FluidTree (one level), oblique wave, MC + HLLE", &tree_errors(Reconstruction::Mc, false, Prolongation::Mc), 2.0, 1.8..2.5);
}

#[test]
fn tree_fluid_oblique_wave_wenoz() {
    report("FluidTree (one level), oblique wave, WENO-Z + HLLE", &tree_errors(Reconstruction::WenoZ, false, Prolongation::Mc), 5.0, 4.5..9.0);
}

#[test]
fn tree_fluid_oblique_wave_through_a_refined_box_mc() {
    report("FluidTree (refined box), oblique wave, MC + HLLE", &tree_errors(Reconstruction::Mc, true, Prolongation::Mc), 2.0, 1.8..2.5);
}

/// With WENO-Z the error is the interface's once the grids resolve the wave (n = 65: about 1e-7 against 4e-9 on
/// one level): the prolongation into the box's ghost cells (limited linear) and their time interpolation (linear)
/// are second order, so the order is at most 2 (asserted: above 1.8). The finding of 19 Dec 2026 (D30): with the
/// minmod prolongation of the releases before 0.10 the order was 1.47 (cell centre values; 1.45 with the cell means
/// of `wave_tree`), its one-sided slopes leaving an O(h²) error with a large, non-smooth coefficient in the ghost
/// cells; with MC slopes and AMReX's range limiter ([`Prolongation::Mc`], the run files' default since 0.10) the
/// interface converges at second order.
#[test]
fn tree_fluid_oblique_wave_through_a_refined_box_wenoz() {
    report("FluidTree (refined box), oblique wave, WENO-Z + HLLE", &tree_errors(Reconstruction::WenoZ, true, Prolongation::Mc), 2.0, 1.8..2.8);
}
