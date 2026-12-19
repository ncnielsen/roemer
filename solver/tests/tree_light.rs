//! Electromagnetic fields on the refinement tree (rotating-light study, item S1; validation V2 of
//! `studies/rotating-light-collapse/docs/plan.md`): a very weak light pulse, an exact solution of Maxwell's equations
//! in flat space, runs in from all sides through every box of a nested tree, focuses at the centre and leaves.
//! Against the exact solution: the field errors on every level, and the energy U and angular momentum J_z on the
//! coarsest level (which holds the finer boxes' values by restriction).
//!
//! The quick test runs a narrower pulse in a smaller tree; the ignored ones hold the long version (the plan's coarse
//! grid to t = 14) and the convergence on two spacings:
//! `cargo test --release -p numerical-relativity --test tree_light -- --ignored --nocapture`

use numerical_relativity::spacetime::matter::Maxwell;
use numerical_relativity::mesh::refinement::nested_cubes;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::{Z_B, Z_E};
use std::f64::consts::{FRAC_1_SQRT_2, PI};
use std::sync::Arc;

/// The light pulse of the study's prototype (`prototype/src/packet.rs`): electric and magnetic dipoles
/// p = ([c], κ[s], 0), m = (0, √(1 − κ²)[s], 0) built from c = G cos ω(u − r0), s = G sin ω(u − r0),
/// G(u) = (A/√2) exp(−(u − r0)²/2σ²), `[q](t, r) = (q(t + r) − q(t − r))/r`. Gaussian units, G = c = 1.
#[derive(Clone, Copy)]
struct Packet {
    amplitude: f64,
    omega: f64,
    sigma: f64,
    r0: f64,
    kappa: f64,
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

impl Packet {
    /// The k-th derivatives (k = 0..=3) of c and s at u.
    fn profile(&self, u: f64, k: usize) -> [f64; 2] {
        let (x, s2, w) = (u - self.r0, self.sigma * self.sigma, self.omega);
        let g = self.amplitude * FRAC_1_SQRT_2 * (-x * x / (2.0 * s2)).exp();
        let mul = |a: (f64, f64), b: (f64, f64)| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
        let q = (-x / s2, -w);
        let q2 = mul(q, q);
        let poly = match k {
            0 => (1.0, 0.0),
            1 => q,
            2 => (q2.0 - 1.0 / s2, q2.1),
            3 => {
                let q3 = mul(q2, q);
                (q3.0 - 3.0 * q.0 / s2, q3.1 - 3.0 * q.1 / s2)
            }
            _ => panic!("derivatives up to the third"),
        };
        let v = mul(poly, ((w * x).cos(), -(w * x).sin()));
        [g * v.0, -g * v.1]
    }

    /// (E, B) at time t and point x.
    fn fields(&self, t: f64, x: [f64; 3]) -> ([f64; 3], [f64; 3]) {
        let (kp, km) = (self.kappa, (1.0 - self.kappa * self.kappa).max(0.0).sqrt());
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        if r < 1e-4 {
            let d3 = self.profile(t, 3);
            return ([-4.0 / 3.0 * d3[0], -4.0 / 3.0 * kp * d3[1], 0.0], [0.0, -4.0 / 3.0 * km * d3[1], 0.0]);
        }
        let n = [x[0] / r, x[1] / r, x[2] / r];
        let gp: [[f64; 2]; 3] = std::array::from_fn(|k| self.profile(t + r, k));
        let gm: [[f64; 2]; 3] = std::array::from_fn(|k| self.profile(t - r, k));
        let d1: [f64; 2] = std::array::from_fn(|i| (gp[1][i] + gm[1][i]) / r - (gp[0][i] - gm[0][i]) / (r * r));
        let d2: [f64; 2] = std::array::from_fn(|i| (gp[2][i] - gm[2][i]) / r - 2.0 * (gp[1][i] + gm[1][i]) / (r * r) + 2.0 * (gp[0][i] - gm[0][i]) / (r * r * r));
        let dt: [f64; 2] = std::array::from_fn(|i| (gp[2][i] + gm[2][i]) / r - (gp[1][i] - gm[1][i]) / (r * r));
        let p = |q: [f64; 2]| [q[0], kp * q[1], 0.0];
        let m = |q: [f64; 2]| [0.0, km * q[1], 0.0];
        let dip = |v1: [f64; 3], v2: [f64; 3]| {
            let nb: f64 = (0..3).map(|i| n[i] * (v2[i] - v1[i] / r)).sum();
            std::array::from_fn::<f64, 3, _>(|i| -(v2[i] + v1[i] / r) + n[i] * nb)
        };
        let (ep, bm, cm, cp) = (dip(p(d1), p(d2)), dip(m(d1), m(d2)), cross(n, m(dt)), cross(n, p(dt)));
        (std::array::from_fn(|i| ep[i] - cm[i]), std::array::from_fn(|i| bm[i] + cp[i]))
    }

    /// Flat-space energy U = ⅔∫(c″² + s″²)du and angular momentum J_z = ⅔κ∫(c′s″ − s′c″)du.
    fn energy_and_spin(&self) -> (f64, f64) {
        let (n, w) = (20000, 9.0 * self.sigma);
        let h = 2.0 * w / n as f64;
        let (mut u, mut j) = (0.0, 0.0);
        for i in 0..=n {
            let x = self.r0 - w + i as f64 * h;
            let (a, b) = (self.profile(x, 1), self.profile(x, 2));
            u += b[0] * b[0] + b[1] * b[1];
            j += a[0] * b[1] - a[1] * b[0];
        }
        (2.0 / 3.0 * h * u, 2.0 / 3.0 * h * self.kappa * j)
    }
}

/// The study's weak pulse: A = 10⁻³ (energy density ~10⁻⁸, so gravity plays no part), ω = 1, σ = 2, r0 = 8, κ = 1.
const PULSE: Packet = Packet { amplitude: 1e-3, omega: 1.0, sigma: 2.0, r0: 8.0, kappa: 1.0 };

/// One measurement: time, relative field error per level (points six or more from a box's edge), and U, J_z on
/// level 0 as fractions of the exact values.
struct Sample {
    t: f64,
    errors: Vec<f64>,
    u: f64,
    j: f64,
}

/// Nested cubes of `n` points (spacing `h0` on level 0, halved per level), every box with electromagnetic fields,
/// the pulse `p` in flat space; evolved with Δt = h0/4 to `t_end`, measured every `every` time units.
fn run(p: Packet, n: usize, h0: f64, levels: usize, t_end: f64, every: f64) -> Vec<Sample> {
    let layout = nested_cubes(n, h0, levels).into_iter().map(|g| vec![(g, [0.0; 3])]).collect();
    let mut tree = RefinedTree::new(RefinedTree::layout_with_matter(layout, Arc::new(Maxwell))).unwrap();
    tree.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    tree.fill_em(|x| p.fields(0.0, x));
    let params = Z4cParams::default().with_damping(0.02, 0.0).with_shift(numerical_relativity::spacetime::z4c::Shift::gamma_driver(2.0));
    let (u_exact, j_exact) = p.energy_and_spin();
    let dt = 0.25 * h0;
    let (steps, each) = ((t_end / dt).round() as usize, (every / dt).round() as usize);
    let mut out = Vec::new();
    for s in 0..=steps {
        if s % each == 0 {
            let t = s as f64 * dt;
            let mut errors = Vec::new();
            let (mut u, mut j) = (0.0, 0.0);
            for (l, level) in tree.levels.iter().enumerate() {
                let g = &level[0].grid;
                assert!(g.has_maxwell(), "level {l} lost its electromagnetic fields");
                let (m, h, st) = (g.n(), g.h(), g.raw().len() / g.n().pow(3));
                let c = |i: usize| (i as f64 - 0.5 * (m as f64 - 1.0)) * h;
                let (mut err, mut all) = (0.0, 0.0);
                for i in 0..m {
                    for k in 0..m {
                        for q in 0..m {
                            let v = &g.raw()[((i * m + k) * m + q) * st..][..st];
                            let (e, b) = ([v[Z_E], v[Z_E + 1], v[Z_E + 2]], [v[Z_B], v[Z_B + 1], v[Z_B + 2]]);
                            let x = [c(i), c(k), c(q)];
                            if l == 0 {
                                let w = h * h * h;
                                u += w * (0..3).map(|a| e[a] * e[a] + b[a] * b[a]).sum::<f64>() / (8.0 * PI);
                                let s = cross(e, b);
                                j += w * (x[0] * s[1] - x[1] * s[0]) / (4.0 * PI);
                            }
                            if [i, k, q].iter().all(|z| (6..m - 6).contains(z)) {
                                let (ee, be) = p.fields(t, x);
                                for a in 0..3 {
                                    err += (e[a] - ee[a]).powi(2) + (b[a] - be[a]).powi(2);
                                    all += ee[a] * ee[a] + be[a] * be[a];
                                }
                            }
                        }
                    }
                }
                errors.push((err / all).sqrt());
            }
            let line: Vec<String> = errors.iter().enumerate().map(|(l, e)| format!("level {l} {e:.2e}")).collect();
            println!("n {n} h0 {h0}: t {t:5.2}: {}  U {:.5} J {:.5}", line.join("  "), u / u_exact, j / j_exact);
            out.push(Sample { t, errors, u: u / u_exact, j: j / j_exact });
        }
        if s < steps {
            tree.step(dt, &params, 0.1);
        }
    }
    out
}

/// The exact pulse itself: U and J_z from its formulas (the prototype's V1 values).
#[test]
fn the_pulse_has_the_studys_energy_and_spin() {
    let q = Packet { amplitude: 1.0, ..PULSE };
    let (u, j) = q.energy_and_spin();
    assert!((u - 2.12325).abs() < 1e-5 && (j - 1.62475).abs() < 1e-5, "U {u} J {j}");
}

/// V2, quick (two minutes): a narrower pulse (σ = 1.5, r0 = 6) in a smaller tree (45 points, spacing 0.5 to 0.125,
/// half-widths 11, 5.5, 2.75) to t = 2, the pulse on its way in through every box: U and J kept to 3 % (2.3 % with
/// this coarse spacing for the narrower pulse), the field errors below 5 % on every level and falling with the
/// spacing from level to level. (The plan's coarse grid gives the checked 1.2 % at t = 4: the long test.)
#[test]
fn light_crosses_the_tree_quick() {
    let samples = run(Packet { sigma: 1.5, r0: 6.0, ..PULSE }, 45, 0.5, 3, 2.0, 2.0);
    let last = samples.last().unwrap();
    assert_eq!(last.t, 2.0);
    assert!((last.u - 1.0).abs() < 0.03 && (last.j - 1.0).abs() < 0.03, "U {} J {}", last.u, last.j);
    for (l, e) in last.errors.iter().enumerate() {
        assert!(*e < 0.05, "level {l}: field error {e}");
    }
    assert!(last.errors.windows(2).all(|w| w[1] < 0.5 * w[0]), "errors per level {:?}", last.errors);
}

/// V2, long: the plan's pulse (σ = 2, r0 = 8) in, through the centre at t ≈ 8 and out to t = 14 on the plan's coarse
/// grid (65 points, spacing 0.5 → 0.125, half-widths 16, 8, 4): U and J kept to 2 % throughout (measured: at most
/// 1.3 %, 1.2 % at t = 4 as the plan checked for the chain of boxes, 0.9 % at t = 14).
#[test]
#[ignore = "about half an hour with four threads: run with --ignored"]
fn light_crosses_the_tree_to_t14() {
    let coarse = run(PULSE, 65, 0.5, 3, 14.0, 2.0);
    for c in &coarse {
        assert!((c.u - 1.0).abs() < 0.02 && (c.j - 1.0).abs() < 0.02, "t {}: U {} J {}", c.t, c.u, c.j);
    }
    assert_eq!(coarse.last().unwrap().t, 14.0);
}

/// V2, convergence: the quick test's narrower pulse (σ = 1.5, r0 = 6) to t = 4, when it lies across all three boxes
/// (half-widths 12, 6, 3), on spacings 0.5 and 0.4 (49 and 61 points): the field errors on every box and the
/// deviations of U and J fall at roughly fourth order, (5/4)⁴ ≈ 2.4.
#[test]
#[ignore = "about twenty minutes with four threads: run with --ignored"]
fn light_on_the_tree_converges() {
    let p = Packet { sigma: 1.5, r0: 6.0, ..PULSE };
    let coarse = run(p, 49, 0.5, 3, 4.0, 2.0);
    let fine = run(p, 61, 0.4, 3, 4.0, 2.0);
    for (c, f) in coarse.iter().zip(&fine).skip(1) {
        assert_eq!(c.t, f.t);
        let ratios: Vec<String> = c.errors.iter().zip(&f.errors).map(|(a, b)| format!("{:.2}", a / b)).collect();
        println!(
            "t {:4.1}: U − 1: {:.2e} / {:.2e} = {:.2}, J − 1: {:.2e} / {:.2e} = {:.2}, field error ratios per box {}",
            c.t,
            c.u - 1.0,
            f.u - 1.0,
            (c.u - 1.0) / (f.u - 1.0),
            c.j - 1.0,
            f.j - 1.0,
            (c.j - 1.0) / (f.j - 1.0),
            ratios.join(" ")
        );
    }
    let (c, f) = (coarse.last().unwrap(), fine.last().unwrap());
    assert!((c.u - 1.0) / (f.u - 1.0) > 2.0 && (c.j - 1.0) / (f.j - 1.0) > 2.0, "U and J: {} → {}, {} → {}", c.u, f.u, c.j, f.j);
    for l in 0..c.errors.len() {
        assert!(c.errors[l] / f.errors[l] > 2.0, "box {l}: field errors {} and {}", c.errors[l], f.errors[l]);
    }
}
