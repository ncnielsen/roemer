//! Growth of the shortest waves in scalar–Gauss–Bonnet gravity: East & Ripley 2021 (arXiv:2011.03547), Sec. IV A, Fig. 1.
//! A periodic square of side L = 1 (no dependence on z), φ = 0.01 sin 2πx sin 2πy at rest, λ = 0.025, H_a = 0, flat space with
//! white noise in ∂_t g_ab of amplitude f₀ 16^−i on the grids h = 1/(N₀ 2^i). The difference of ∂_t g_ab between successive
//! grids, summed over the points of the coarsest (Eq. 25), must not grow faster on finer grids in the modified gauge.
//!
//!     sgb_hyperbolicity A_TILDE A_HAT DISSIPATION T_END N0 GRIDS [cpu]
//!
//! The environment variable SGB_LAMBDA sets another λ (0: the gauge alone).
//!
//! Prints t and the norm of each successive difference over its value at t = 0.
use roemer_core::spacetime::gh::GhGrid;
use roemer_core::spacetime::sgb::equations::MghParams;
use roemer_core::spacetime::sgb::grid::{self, ScalarScheme, SgbKernel, DPHI, G, NF, PHI, Q};

const OUT: usize = 50; // samples per unit of time

/// ∂_t g_ab at the points of the coarsest grid, at every sample.
fn evolve(n: usize, n0: usize, noise: f64, k: &SgbKernel, eps: f64, t_end: f64, cpu: bool) -> Vec<Vec<f64>> {
    let h = 1.0 / n as f64;
    let mut g = GhGrid::new_box([n, n, 1], h).with_fields(grid::flat());
    let mut s = 0x9e37_79b9_7f4a_7c15u64 ^ n as u64;
    let mut rnd = || {
        s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (s >> 33) as f64 / (1u64 << 31) as f64 * 2.0 - 1.0
    };
    let w = 2.0 * std::f64::consts::PI;
    for (p, u) in g.raw_mut().chunks_exact_mut(NF).enumerate() {
        let (x, y) = ((p / n) as f64 * h, (p % n) as f64 * h);
        u.copy_from_slice(&grid::flat());
        u[PHI] = 0.01 * (w * x).sin() * (w * y).sin();
        u[DPHI] = 0.0;
        for c in 0..10 {
            u[Q + c] = noise * rnd();
        }
        debug_assert_eq!(G, 0);
    }
    let per = (4 * n).div_ceil(OUT); // time step at most h/4
    let dt = 1.0 / (OUT * per) as f64;
    let mut gpu = if cpu { None } else { Some(roemer_gpu::sgb::grid(&g, k, eps).expect("the GPU")) };
    let pick = |g: &GhGrid| -> Vec<f64> {
        let m = n / n0;
        (0..n0 * n0).flat_map(|p| (0..10).map(move |c| (p, c))).map(|(p, c)| g.raw()[((p / n0) * m * n + (p % n0) * m) * NF + Q + c]).collect()
    };
    let mut out = vec![pick(&g)];
    for _ in 0..(t_end * OUT as f64).round() as usize {
        match &mut gpu {
            Some(d) => {
                (0..per).for_each(|_| d.step(dt).expect("a step"));
                d.download(&mut g).expect("the download");
            }
            None => (0..per).for_each(|_| g.step_kernel_with(dt, k, eps, |_, _| {})),
        }
        out.push(pick(&g));
    }
    out
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    assert!(a.len() >= 7, "usage: sgb_hyperbolicity A_TILDE A_HAT DISSIPATION T_END N0 GRIDS [cpu]");
    let f = |i: usize| a[i].parse::<f64>().expect("a number");
    let (eps, t_end, n0, grids) = (f(3), f(4), f(5) as usize, f(6) as usize);
    let k = SgbKernel { lambda: std::env::var("SGB_LAMBDA").map_or(0.025, |v| v.parse().expect("a number")), params: MghParams { a_tilde: f(1), a_hat: f(2), kappa: 0.0, rho: 0.0 }, velocity: [0.0; 3], scalar: ScalarScheme::Centred };
    let runs: Vec<Vec<Vec<f64>>> = (0..grids).map(|i| evolve(n0 << i, n0, 5e-6 * (128.0 / (n0 << i) as f64).powi(4), &k, eps, t_end, a.len() > 7)).collect();
    println!("# (A_tilde, A_hat) = ({}, {}), dissipation {eps}; t, then |difference| / |difference at 0| for h = {}", a[1], a[2], (0..grids - 1).map(|i| format!("1/{}", n0 << i)).collect::<Vec<_>>().join(", "));
    let norm = |i: usize, j: usize| runs[i][j].iter().zip(&runs[i + 1][j]).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt();
    for j in 0..runs[0].len() {
        let v: Vec<String> = (0..grids - 1).map(|i| format!("{:.4}", norm(i, j) / norm(i, 0))).collect();
        println!("{:.2} {}", j as f64 / OUT as f64, v.join(" "));
    }
}
