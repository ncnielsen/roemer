//! The circularly polarised Alfvén wave along an oblique direction (decision D30; convergence audit of
//! 19 Dec 2026, gap 4): along a grid axis the constrained transport's edge EMFs reduce to a one-dimensional update;
//! along n = (1, 2, 0)/√5 both transverse EMF components and their corner averages act.

use super::*;
use crate::convergence::AlfvenWave;

/// Del Zanna et al. 2007's wave (ρ = p = B₀ = η = 1, Γ = 4/3) along n = (1, 2, 0)/√5 on a periodic box of 2N × N × 1
/// cells, L_y = 1, L_x = 2 (k = π√5: one wavelength across the box along each axis), to half a period T/2 =
/// λ/2v_A, MC and HLLE, Δt = 0.4 Δx. The L1 error of v^z against the exact state at N = 12, 24, 48: second order;
/// ∇·B̃ at round-off. (Measured 19 Dec 2026 at N = 16, 32, 64: over a whole period orders 2.48, 2.24; over half a
/// period 2.46, 2.15; four minutes, too long for a regular test.)
#[test]
fn oblique_alfven_wave_converges_at_second_order() {
    let theta = 2f64.atan();
    let w = AlfvenWave { rho: 1.0, p: 1.0, b0: 1.0, eta: 1.0, gamma: 4.0 / 3.0, theta, k: std::f64::consts::PI * 5f64.sqrt() };
    let t_end = 0.5 * 2.0 * std::f64::consts::PI / w.k / w.speed();
    let mut errs = Vec::new();
    for n in [12usize, 24, 48] {
        let h = 1.0 / n as f64;
        let (lx, ly) = (2.0, 1.0);
        let mut aoff = [[0.0; 3]; 3];
        // A_z = B₀ y' + periodic: y' = −x sin θ + y cos θ grows by −L_x sin θ along x, L_y cos θ along y
        aoff[0][2] = -w.b0 * lx * theta.sin();
        aoff[1][2] = w.b0 * ly * theta.cos();
        let mut d = Domain::new([2 * n, n, 1], h, [0.0; 3], [true; 3], aoff, Eos::GammaLaw(GammaLaw { gamma: w.gamma }), mc_hlle(), |x| w.prim(x, 0.0), |x| w.potential(x));
        d.fill();
        d.run(t_end, 0.4);
        let g = d.g;
        let (mut err, mut cells) = (0.0, 0usize);
        for p in 0..d.u.len() {
            let c = d.block().cell_of_pub(p);
            if (0..3).all(|a| (g..d.dims[a] - g).contains(&c[a])) {
                let x: [f64; 3] = std::array::from_fn(|a| (c[a] as f64 - g as f64 + 0.5) * h);
                err += (d.q[p][3] - w.prim(x, t_end)[3]).abs();
                cells += 1;
            }
        }
        err /= cells as f64;
        let (div, bmax) = d.divergence();
        println!("oblique Alfven wave, {}x{n} cells: L1(v_z) = {err:.3e}, max|div B| = {div:.1e} (|B| {bmax:.2})", 2 * n);
        assert!(div < 1e-12 * bmax / h, "div B {div:e}");
        errs.push(err);
    }
    let orders: Vec<f64> = errs.windows(2).map(|w| (w[0] / w[1]).log2()).collect();
    println!("oblique Alfven wave: orders {:.2}, {:.2} (expected 2)", orders[0], orders[1]);
    assert!((1.8..2.5).contains(&orders[1]), "order {:.2}, expected 2", orders[1]);
}
