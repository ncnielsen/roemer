//! The circularly polarised Alfvén wave along an oblique direction through the production GRMHD update on the
//! refinement tree (decision D30; convergence audit of 19 Dec 2026, gap 4): [`convergence::alfven_tree`] (Del Zanna
//! et al. 2007's wave, ρ = p = B₀ = η = 1, Γ = 4/3, along (1, 2, 0)/√5 with wavelength 2; constrained transport,
//! MC + HLLE, flat, Cowling) on [−1, 1]³ with 17, 33, 65 points per side, to t = 0.2 (the outer ghosts are held at
//! the initial state; what that sets off does not reach the measured cube |x|, |y|, |z| ≤ 0.5 by then). The mean
//! |v^z − v^z_exact| falls at second order. (The periodic two-dimensional version over a whole period is
//! `mhd::tests::oblique`.)
use numerical_relativity::convergence;
use numerical_relativity::hydro::mhd::OuterPotential;
use std::time::Instant;

#[test]
fn tree_oblique_alfven_wave_converges_at_second_order() {
    converges(OuterPotential::Extrapolate);
}

/// The same with the outer boundary `outer_boundary = "gradient"`.
#[test]
fn tree_oblique_alfven_wave_converges_with_the_gradient_boundary() {
    converges(OuterPotential::Gradient);
}

fn converges(outer: OuterPotential) {
    let t_end = convergence::ALFVEN_TREE_TIME;
    let mut errs = Vec::new();
    for n in [17usize, 33, 65] {
        let t0 = Instant::now();
        let mut f = convergence::alfven_tree_outer(n, outer);
        let h = 2.0 / (n - 1) as f64;
        let steps = (t_end / (0.25 * h)).ceil() as usize;
        for _ in 0..steps {
            f.step(t_end / steps as f64).unwrap();
        }
        let e = convergence::alfven_error_tree(&f, t_end);
        let (_, div, _, bmax) = f.magnetic_diagnostics();
        println!("oblique Alfven wave on the tree, {}, n = {n}: L1(v_z) {e:.3e}, max|div B| {div:.1e} (|B| {bmax:.2}), {:.1} s", outer.name(), t0.elapsed().as_secs_f64());
        errs.push(e);
    }
    let o: Vec<f64> = errs.windows(2).map(|w| (w[0] / w[1]).log2()).collect();
    println!("oblique Alfven wave on the tree: orders {:.2}, {:.2} (expected 2)", o[0], o[1]);
    assert!((1.8..2.5).contains(&o[1]), "order {:.2}, expected 2", o[1]);
}
