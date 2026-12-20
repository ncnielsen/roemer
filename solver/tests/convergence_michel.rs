//! Michel accretion onto a Schwarzschild black hole (decision D30; convergence audit of 19 Dec 2026, gap 1(b)): the
//! standard test of the fluid's curved-spacetime fluxes and sources. The spacetime is fixed (Cowling) in
//! Kerr–Schild coordinates (M = 1), the fluid the exact stationary transonic solution (`convergence::michel`: Γ =
//! 4/3, sonic radius 8 M) at the start, held at the atmosphere inside r = 1.5 M (inside the horizon, where every
//! characteristic points inward), the outer ghost cells at the exact solution, on one box of the refinement-tree
//! fluid of half-width 4 M ([`convergence::michel_tree`]). The solution must stay what it is: the mean relative
//! error of ρ in the shell 2.2 M ≤ r ≤ 3.6 M falls at second order with MC (spacings M/2, M/4, M/8). The regular
//! test runs to t = 1 M (the error then is the departure the truncation error drives); the ignored one to 20 M,
//! where the error has grown to the discrete solution's.
use numerical_relativity::convergence;
use numerical_relativity::hydro::fluid_scheme::Reconstruction;

fn errors(t_end: f64) -> Vec<f64> {
    [0.5, 0.25, 0.125]
        .iter()
        .map(|&h| {
            let t0 = std::time::Instant::now();
            let mut f = convergence::michel_tree(h, 4.0, Reconstruction::Mc);
            let steps = (t_end / (0.15 * h)).ceil() as usize;
            for _ in 0..steps {
                f.step(t_end / steps as f64).unwrap();
            }
            let e = convergence::michel_error(&f);
            println!("Michel accretion, h = {h} M, t = {t_end} M: mean |rho/rho_exact - 1| in 2.2 M <= r <= 3.6 M = {e:.3e} (strong-field resets {}, {:.0} s)", f.strong_field_resets(), t0.elapsed().as_secs_f64());
            assert_eq!(f.strong_field_resets(), 0);
            e
        })
        .collect()
}

fn check(e: &[f64]) {
    let o: Vec<f64> = e.windows(2).map(|w| (w[0] / w[1]).log2()).collect();
    println!("Michel accretion: orders {:.2}, {:.2} (expected 2)", o[0], o[1]);
    assert!((1.8..2.5).contains(&o[1]), "order {:.2}, expected 2", o[1]);
}

#[test]
fn michel_accretion_converges_at_second_order() {
    check(&errors(1.0));
}

#[test]
#[ignore = "about half an hour; run with --ignored"]
fn michel_accretion_converges_at_second_order_to_20m() {
    check(&errors(20.0));
}
