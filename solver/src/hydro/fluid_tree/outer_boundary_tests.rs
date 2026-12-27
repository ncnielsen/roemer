//! The outer boundary of the vector potential (`[fluid.magnetic] outer_boundary`) in the simplest problem it can get wrong: a gas at
//! rest in flat space without a field, but with a vector potential that is a gradient, A_i = ∂_i φ (taken by the
//! grid's own differences, so that curl A = 0 to round-off). The generalized Lorenz gauge moves A and Φ̃ about as
//! waves; the field must stay zero. Found with the magnetised star of
//! verification/frontier-bns/results/magnetised_star.

use super::*;
use crate::hydro::mhd::OuterPotential;
use crate::hydro::eos::GammaLaw;
use crate::hydro::fluid_options::FluidOptions;
use crate::hydro::mhd::MhdParams;
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

/// √(∫B²) over the active cells relative to √(∫|A|²)/L of the start, sampled every `every` steps of `steps`, for a
/// box of `n` points and length 2 (the fluid held at rest; RK3 as the tree's), sound speed about 0.6.
fn field_from_nothing(n: usize, how: OuterPotential, steps: usize, every: usize) -> Vec<f64> {
    let h = 2.0 / (n - 1) as f64;
    let flat = ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]);
    let mut t = RefinedTree::new(vec![vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
    t.fill_from_adm(|_| flat);
    let mut ft = FluidTree::new(t, FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), |_| [1.0, 0.0, 0.0, 0.0, 0.5], Z4cParams::default(), 0.1, true).unwrap();
    let dt = 0.25 * h;
    ft.enable_mhd(MhdParams::new(1.5 / dt), |_, _| [0.0; 3]).unwrap();
    let f = &mut ft.fluids[0][0];
    let (nc, g) = (f.nc, f.ghost());
    let nv = (nc + 1).pow(3);
    // a small amplitude: the magnetic pressure stays far below the gas's
    let phi = |x: [f64; 3]| 1e-6 * (-((x[0] - 0.15).powi(2) + (x[1] + 0.1).powi(2) + (x[2] - 0.05).powi(2)) / 0.08).exp();
    let mut norm = 0.0;
    for p in 0..nv {
        let c = [p / (nc + 1).pow(2), (p / (nc + 1)) % (nc + 1), p % (nc + 1)];
        for k in 0..3 {
            if c[k] < nc {
                let x = f.vertex_at(c, [0.0; 3]);
                let mut y = x;
                y[k] += h;
                f.mag[k * nv + p] = (phi(y) - phi(x)) / h;
                norm += f.mag[k * nv + p].powi(2);
            }
        }
    }
    let size = |f: &CellFluid| -> f64 {
        let act = |p: usize| f.active(p / (nc * nc)) && f.active((p / nc) % nc) && f.active(p % nc);
        ((0..f.q.len()).filter(|&p| act(p)).map(|p| f.bc[p].iter().map(|b| b * b).sum::<f64>()).sum::<f64>() / norm).sqrt()
    };
    f.refresh_fields();
    let mut out = vec![size(f)];
    for s in 1..=steps {
        let m0 = f.mag.clone();
        for (a, b) in [(0.0, 1.0), (0.75, 0.25), (1.0 / 3.0, 2.0 / 3.0)] {
            let bt = f.face_fields();
            f.refresh_fields();
            let k = f.block().rates(&f.val(), &f.q, &f.bc, &bt, &f.u, &f.mag, &f.ye, &f.temp, dt / h).1;
            for i in 0..m0.len() {
                f.mag[i] = a * m0[i] + b * (f.mag[i] + dt * k[i]);
            }
            if how != OuterPotential::Fixed {
                extrapolate_mag(&mut f.mag, nc, g, how == OuterPotential::Gradient);
            }
        }
        if s % every == 0 {
            f.refresh_fields();
            out.push(size(f));
        }
    }
    out
}

/// The two older boundaries make a field out of a potential that has none, one that does not vanish with the spacing;
/// `gradient` keeps it at round-off.
#[test]
fn a_gauge_wave_leaves_no_field_at_the_outer_boundary() {
    let largest = |n: usize, how: OuterPotential| field_from_nothing(n, how, 6 * (n - 1), n - 1).into_iter().fold(0.0, f64::max);
    for how in [OuterPotential::Extrapolate, OuterPotential::Fixed] {
        let b = [17, 25].map(|n| largest(n, how));
        println!("{}: field from nothing {:.2e} (17 points), {:.2e} (25)", how.name(), b[0], b[1]);
        assert!(b[0] > 1e-3 && b[1] > 1e-3, "the fault this test records is gone from {}: {b:?}", how.name());
    }
    for n in [17, 25] {
        let b = largest(n, OuterPotential::Gradient);
        println!("gradient: {b:.1e} ({n} points)");
        assert!(b < 1e-13, "{b}");
    }
}

/// A uniform field in a gas at rest stays as it is, to round-off, under `gradient` as under `extrapolate`: A is linear.
#[test]
fn the_gradient_boundary_keeps_a_uniform_field() {
    let (nc, g) = (12usize, 3usize);
    let n = nc + 1;
    let nv = n * n * n;
    // B = curl A with A_i = M_ij x_j, sampled at the edges' centres
    let m = [[0.2, -0.5, 0.3], [0.7, 0.1, -0.4], [-0.6, 0.9, -0.3]];
    let a = |k: usize, c: [usize; 3]| (0..3).map(|j| m[k][j] * (c[j] as f64 + if j == k { 0.5 } else { 0.0 })).sum::<f64>();
    let mut mag = vec![0.0; 4 * nv];
    for k in 0..3 {
        for p in 0..nv {
            let c = [p / (n * n), (p / n) % n, p % n];
            if mag_entry(nc, g, c, k).1 {
                mag[k * nv + p] = a(k, c);
            }
        }
    }
    extrapolate_mag(&mut mag, nc, g, true);
    let want = [m[2][1] - m[1][2], m[0][2] - m[2][0], m[1][0] - m[0][1]];
    let at = |k: usize, c: [usize; 3]| mag[k * nv + (c[0] * n + c[1]) * n + c[2]];
    let mut worst = 0.0f64;
    for p in 0..nv {
        let c = [p / (n * n), (p / n) % n, p % n];
        for f in 0..3 {
            let (u, v) = ((f + 1) % 3, (f + 2) % 3);
            if c[u] < nc && c[v] < nc {
                let up = |x: usize| { let mut e = c; e[x] += 1; e };
                let b = at(v, up(u)) - at(v, c) - (at(u, up(v)) - at(u, c));
                worst = worst.max((b - want[f]).abs());
            }
        }
    }
    println!("uniform field in the ghost layers: largest error {worst:.1e}");
    assert!(worst < 1e-13, "{worst}");
}
