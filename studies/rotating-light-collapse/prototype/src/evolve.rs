//! A scouting evolution: constraint-solved pulse on nested boxes about the origin, full Einstein–Maxwell equations (Z4c).
use crate::{packet::{density, Packet}, trapped::expansion};
use numerical_relativity::{analysis::horizon::*, initial_data::einstein_maxwell::solve_with_momentum, initial_data::poisson::PoissonMethod, mesh::refinement::Refined, spacetime::z4c::*, spacetime::z4c_grid::*};

/// Six-point Lagrange interpolation in each direction of `f` on a centred grid of n³ points.
fn interpolate<const K: usize>(f: &(dyn Fn(usize) -> [f64; K] + Sync), n: usize, h: f64, x: [f64; 3]) -> [f64; K] {
    let (mut w, mut i0) = ([[0.0; 6]; 3], [0usize; 3]);
    for a in 0..3 {
        let s = x[a] / h + 0.5 * (n as f64 - 1.0);
        let b = ((s.floor() as isize) - 2).clamp(0, n as isize - 6) as usize;
        i0[a] = b;
        for i in 0..6 { w[a][i] = (0..6).filter(|&m| m != i).map(|m| (s - (b + m) as f64) / (i as f64 - m as f64)).product(); }
    }
    let mut out = [0.0; K];
    for i in 0..6 { for j in 0..6 { for k in 0..6 {
        let v = f(((i0[0] + i) * n + i0[1] + j) * n + i0[2] + k);
        let c = w[0][i] * w[1][j] * w[2][k];
        for q in 0..K { out[q] += c * v[q]; }
    } } }
    out
}

pub fn run(a: &[f64]) {
    let (amplitude, kappa, sigma, ns, hs, n0, h0, nf, levels, t_end) = (a[0], a[1], a[2], a[3] as usize, a[4], a[5] as usize, a[6], a[7] as usize, a[8] as usize, a[9]);
    let clock = std::time::Instant::now();
    let p = Packet { amplitude, omega: 1.0, sigma, r0: 4.0 * sigma, kappa };
    let (u, j) = p.energy_and_spin();
    let d = solve_with_momentum(ns, hs, |x| p.fields(0.0, x), 1e-9, 200, PoissonMethod::Multigrid);
    let m = d.adm_mass;
    println!("## A {amplitude} κ {kappa} σ {sigma}: U {u:.4} M {m:.4} J {j:.4} J/M² {:.3}; finest spacing M/{:.0}", j / (m * m), m * (1 << (levels - 1)) as f64 / h0);
    let mut r = Refined::new((0..levels).map(|l| Z4cGrid::new_with_maxwell(if l == 0 { n0 } else { nf }, h0 / (1 << l) as f64, Z4cBoundary::Sommerfeld)).collect());
    let psi = |x: [f64; 3]| interpolate::<1>(&|q| [d.psi[q]], ns, hs, x)[0];
    r.fill_from_adm(|x| {
        let (s, k) = (psi(x), interpolate::<6>(&|q| d.a_bar[q], ns, hs, x));
        let p4 = s.powi(4);
        ([p4, 0.0, 0.0, p4, 0.0, p4], k.map(|v| v / (s * s)), 1.0 / (s * s), [0.0; 3])
    });
    for g in r.levels.iter_mut() { g.fill_em(|x| { let p6 = psi(x).powi(6); let (e, b) = p.fields(0.0, x); (e.map(|v| v / p6), b.map(|v| v / p6)) }); }
    let params = Z4cParams::default().with_damping(0.02, 0.0).with_shift(numerical_relativity::spacetime::z4c::Shift::gamma_driver(1.0 / m));
    let dt = 0.25 * h0;
    let (steps, every) = ((t_end / dt).round() as usize, (0.5 / dt).round().max(1.0) as usize);
    let half = |l: usize, r: &Refined| 0.5 * (r.levels[l].n() as f64 - 1.0) * r.levels[l].h();
    let mut last = 0.0;
    for s in 0..=steps {
        if s % every == 0 {
            let (mut lapse, mut chi, mut rho) = (f64::MAX, f64::MAX, 0.0f64);
            for g in &r.levels { let st = g.raw().len() / g.n().pow(3); for q in g.raw().chunks_exact(st) {
                lapse = lapse.min(q[Z_ALPHA]); chi = chi.min(q[Z_CHI]);
                // E_iE^i + B_iB^i with the conformal metric close to flat (a scouting measure)
                rho = rho.max(density([q[Z_E], q[Z_E + 1], q[Z_E + 2]], [q[Z_B], q[Z_B + 1], q[Z_B + 2]]).0 / q[Z_CHI]);
            } }
            if !(rho.is_finite() && chi.is_finite()) { println!("t {:.2}: not finite, stopped", s as f64 * dt); return; }
            let spin: Vec<String> = (1..levels.min(4)).map(|l| { let q = 0.75 * half(l, &r); format!("{:.3} in {q:.1}", r.levels[l].komar_angular_momentum_z(q, 14)) }).collect();
            let mut line = format!("t {:6.2}: lapse {lapse:.4} χ {chi:.4} ρ_max {rho:.3e} J {}", s as f64 * dt, spin.join(", "));
            if lapse < 0.4 {
                let top = &r.levels[levels - 1];
                let shells = expansion(top, 1.0, 0.8 * half(levels - 1, &r));
                line += &format!(" | mean Θ < 0 to {:.2}", shells.iter().filter(|b| b.2 < 0.0).map(|b| b.0).fold(0.0, f64::max));
                let tries = if last > 0.0 { vec![1.1 * last, 1.4 * last] } else { [0.3, 0.5, 0.75, 1.0, 1.4].map(|q| q * m).to_vec() };
                let hit = tries.iter().find_map(|&r0| {
                    let l = (1..levels).rev().find(|&l| half(l, &r) > 1.5 * r0)?;
                    let hz = find_horizon(&r.levels[l], [0.0; 3], r0, &HorizonSettings { l_max: 6, n_theta: 16, tol: 1e-5, max_iter: 400, ..Default::default() })?;
                    (hz.max_expansion < 0.1).then_some((l, hz))
                });
                if let Some((l, hz)) = hit {
                    last = hz.mean_radius;
                    line += &format!(" | HORIZON M_irr {:.4} r {:.3} = {:.0} cells, Θ {:.0e}", hz.irreducible_mass, hz.mean_radius, hz.mean_radius / r.levels[l].h(), hz.max_expansion);
                    if let Some(q) = horizon_spin(&r.levels[l], &hz, 16) { line += &format!(", M {:.4} = {:.0}%, spin {:.3}", q.mass, 100.0 * q.mass / m, q.chi); }
                }
            }
            println!("{line} [{:.0} s]", clock.elapsed().as_secs_f64());
        }
        if s < steps { r.step(dt, &params, 0.1); }
    }
}
