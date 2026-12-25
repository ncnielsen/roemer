//! The magnetic field on refined boxes (roadmap 0.10): ∇·B̃ at round-off on every box, the conserved totals kept
//! by refluxing with the magnetised fluxes, the flux of B̃ through the coarse–fine interface the same on both
//! levels, the field turned off reproducing the hydrodynamics, computationally equivalent (identical to the last bit),
//! and a magnetised TOV star.

use super::*;
use crate::hydro::eos::GammaLaw;
use crate::hydro::fluid3d::Tov;
use crate::hydro::mhd::MhdParams;
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use crate::hydro::fluid_options::FluidOptions;

const FLAT: ([f64; 6], [f64; 6], f64, [f64; 3]) = ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]);

fn tree(boxes: &[Vec<(usize, f64, [f64; 3])>], adm: impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync) -> RefinedTree {
    let mut t = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
    t.fill_from_adm(adm);
    t
}

fn blob(centre: [f64; 3], v: [f64; 3]) -> impl Fn([f64; 3]) -> Prim5 + Sync {
    move |x: [f64; 3]| {
        let r: f64 = (0..3).map(|a| (x[a] - centre[a]).powi(2)).sum::<f64>().sqrt();
        let bump = if r < 0.3 { 2.0 * (std::f64::consts::FRAC_PI_2 * r / 0.3).cos().powi(2) } else { 0.0 };
        [1.0 + bump, v[0], v[1], v[2], 1.0]
    }
}

/// A compact vector potential with all three components about `centre` (radius 0.35): a twisted field.
fn twisted(centre: [f64; 3], a0: f64) -> impl Fn([f64; 3], f64) -> [f64; 3] + Sync {
    move |x: [f64; 3], _p: f64| {
        let d: [f64; 3] = std::array::from_fn(|a| x[a] - centre[a]);
        let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        let w = if r < 0.35 { (std::f64::consts::FRAC_PI_2 * r / 0.35).cos().powi(3) } else { 0.0 };
        [a0 * w * (-d[1] + 0.3 * d[2]), a0 * w * (d[0] - 0.2 * d[2]), a0 * w * (0.5 + d[0] * d[1])]
    }
}

/// max |∇·B̃| over every cell of every box (ghosts included) relative to max |B̃| / h of that box.
fn worst_divergence(f: &FluidTree) -> f64 {
    let mut worst = 0.0f64;
    for lv in &f.fluids {
        for b in lv {
            let bt = b.face_fields();
            let nc = b.nc;
            let bmax = bt.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
            for q in 0..nc * nc * nc {
                let c = [q / (nc * nc), (q / nc) % nc, q % nc];
                worst = worst.max(b.divergence(&bt, c).abs() / (bmax / b.h));
            }
        }
    }
    worst
}

/// The flux of B̃ through every coarse face on the boundary of a child's active region (after the restriction)
/// against the mean of the four child faces tiling it: the largest difference relative to max |B̃|.
fn interface_flux_mismatch(f: &FluidTree, l: usize, c: usize) -> f64 {
    let (off, m) = f.covered(l, c);
    let p = f.tree.levels[l][c].parent;
    let (pf, cf) = (&f.fluids[l - 1][p], &f.fluids[l][c]);
    let (pb, cb) = (pf.face_fields(), cf.face_fields());
    let (pn, n, g) = (pf.nc + 1, cf.nc + 1, cf.ghost());
    let pv = |c: [usize; 3]| (c[0] * pn + c[1]) * pn + c[2];
    let cv = |c: [usize; 3]| (c[0] * n + c[1]) * n + c[2];
    let bmax = pb.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
    let mut worst = 0.0f64;
    for a in 0..3 {
        let (b, d) = ((a + 1) % 3, (a + 2) % 3);
        for side in 0..2 {
            for i in 0..m {
                for j in 0..m {
                    let mut pc = [0usize; 3];
                    pc[a] = off[a] + 1 + side * m;
                    pc[b] = off[b] + 1 + i;
                    pc[d] = off[d] + 1 + j;
                    let mut s = 0.0;
                    for e in 0..4 {
                        let mut fc = [0usize; 3];
                        fc[a] = g + side * 2 * m;
                        fc[b] = g + 2 * i + (e >> 1);
                        fc[d] = g + 2 * j + (e & 1);
                        s += cb[cv(fc)][a];
                    }
                    worst = worst.max((pb[pv(pc)][a] - 0.25 * s).abs() / bmax);
                }
            }
        }
    }
    worst
}

/// A magnetised blob (a twisted field, all three components, magnetic pressure up to about 5% of the gas pressure,
/// which spreads the field as the blob moves)
/// crossing the edge of a refined box in flat space: ∇·B̃ stays at round-off in every cell of both boxes (ghosts
/// included), the flux of B̃ through the coarse–fine interface is the same seen from both levels, and with
/// refluxing the rest mass, momentum and energy (magnetic included) summed over the composite grid are conserved to
/// round-off.
#[test]
fn a_magnetised_blob_crosses_a_refined_box() {
    let boxes = vec![vec![(33, 0.1, [0.0; 3])], vec![(17, 0.05, [0.2, 0.0, 0.0])]];
    let c0 = [-0.4, 0.0, 0.0];
    let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob(c0, [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
    f.enable_mhd(MhdParams::new(1.5 / 0.025), twisted(c0, 0.15)).unwrap();
    let (e0, d0, _, bmax0) = f.magnetic_diagnostics();
    println!("initial: E_mag {e0:.4e}, max|div B| {d0:.1e}, max|B| {bmax0:.3}");
    assert!(worst_divergence(&f) < 1e-13);
    let t0: [f64; 5] = std::array::from_fn(|v| f.total(v));
    for _ in 0..16 {
        f.step(0.025).unwrap();
    }
    let t1: [f64; 5] = std::array::from_fn(|v| f.total(v));
    let drift: Vec<f64> = (0..5).map(|v| ((t1[v] - t0[v]) / t0[v].abs().max(1e-3 * t0[0].abs())).abs()).collect();
    let (e1, d1, l2, bmax1) = f.magnetic_diagnostics();
    let wd = worst_divergence(&f);
    let mis = interface_flux_mismatch(&f, 1, 0);
    println!("after 16 coarse steps: E_mag {e1:.4e}, max|div B| {d1:.1e} (L2 {l2:.1e}), max|B| {bmax1:.3}; worst div relative to |B|/h {wd:.1e}; interface flux mismatch {mis:.1e}; totals drift {drift:?}");
    assert!(f.fluids[1][0].q.iter().any(|q| q[0] > 1.5), "the blob entered the box");
    assert!(wd < 1e-12, "{wd}");
    assert!(mis < 1e-13, "{mis}");
    for v in [0, 1, 2, 4] {
        assert!(drift[v] < 1e-13, "component {v}: {:e}", drift[v]);
    }
    assert!(e1 > 0.3 * e0 && e1 < e0, "{e1} against {e0}");
}

/// The field turned on with A = 0 reproduces the hydrodynamic tree, computationally equivalent: a TOV star on two
/// levels coupled to Z4c, every conserved and primitive variable and every spacetime value after three coarse steps.
#[test]
fn a_zero_field_is_the_hydrodynamics_bit_for_bit() {
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let boxes = vec![vec![(25, 1.0, [0.0; 3])], vec![(25, 0.5, [0.0; 3])]];
    let make = || FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
    let mut a = make();
    let mut b = make();
    b.enable_mhd(MhdParams::new(1.5 / 0.25), |_, _| [0.0; 3]).unwrap();
    for _ in 0..3 {
        a.step(0.25).unwrap();
        b.step(0.25).unwrap();
    }
    let first = |x: &[f64], y: &[f64]| x.iter().zip(y).position(|(a, b)| a.to_bits() != b.to_bits()).map(|i| (i, x[i], y[i]));
    for l in 0..2 {
        let (fa, fb) = (&a.fluids[l][0], &b.fluids[l][0]);
        assert_eq!(first(fa.u.as_flattened(), fb.u.as_flattened()), None, "level {l}: u");
        assert_eq!(first(fa.q.as_flattened(), fb.q.as_flattened()), None, "level {l}: q");
        assert_eq!(first(a.tree.levels[l][0].grid.raw(), b.tree.levels[l][0].grid.raw()), None, "level {l}: spacetime");
    }
    assert!(b.fluids[1][0].mag.iter().all(|&v| v == 0.0));
}

/// The vector potential of the star of `tov` (centre 0) with IllinoisGRMHD's field (Etienne et al. 2015, appendix
/// B: n_s = 1, P_cut = 4% of the central pressure), the amplitude `a_b`, from the pressure at the edges.
fn star_field(tov: &Tov, a_b: f64) -> impl Fn([f64; 3], f64) -> [f64; 3] + Sync + '_ {
    let pc = tov.at([0.0; 3]).1[4];
    move |x: [f64; 3], p: f64| {
        let (ax, ay) = crate::hydro::mhd::star_potential(x, [0.0; 3], p, 0.04 * pc, 1.0, a_b);
        [ax, ay, 0.0]
    }
}

/// A magnetised TOV star (K = 100, Γ = 2, ρ_c = 1.28e-3) on two levels (h = 0.5, 0.25 at the centre), Cowling, the
/// poloidal field of Etienne et al. 2015 (appendix B) with the largest magnetic-to-gas pressure ratio about 10⁻³
/// (theirs: 0.83 × 10⁻³), to t = 5: ∇·B̃ at round-off on both boxes throughout, the star in equilibrium as the
/// unmagnetised one (central density within a per cent), the magnetic energy within a few per cent.
#[test]
fn a_magnetised_tov_star_stays_in_equilibrium() {
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let boxes = vec![vec![(41, 0.5, [0.0; 3])], vec![(41, 0.25, [0.0; 3])]];
    let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
    let dt = 0.125;
    let params = MhdParams::new(1.5 / dt);
    // the amplitude for a largest b²/(2p) of 10⁻³ (b² ∝ A_b², so one trial fixes it)
    let ratio = |f: &FluidTree| {
        let mut r = 0.0f64;
        for lv in &f.fluids {
            for b in lv {
                for (q, bc) in b.q.iter().zip(&b.bc) {
                    if q[0] > 1e-6 {
                        r = r.max(0.5 * (bc[0] * bc[0] + bc[1] * bc[1] + bc[2] * bc[2]) / q[4]);
                    }
                }
            }
        }
        r
    };
    let mut trial = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
    trial.enable_mhd(params, star_field(&tov, 1.0)).unwrap();
    let a_b = (1e-3 / ratio(&trial)).sqrt();
    f.enable_mhd(params, star_field(&tov, a_b)).unwrap();
    let (rho0, m0) = (f.density_at([0.0; 3]), f.rest_mass());
    let (e0, _, _, bmax0) = f.magnetic_diagnostics();
    println!("magnetised TOV: A_b = {a_b:.4e}, max b^2/(2p) = {:.2e}, max |B| = {bmax0:.3e} ({:.2e} G), E_mag = {e0:.4e}", ratio(&f), bmax0 * crate::hydro::mhd::B_UNIT_GAUSS);
    let mut dev = 0.0f64;
    let mut wd = 0.0f64;
    for _ in 0..40 {
        f.step(dt).unwrap();
        dev = dev.max((f.density_at([0.0; 3]) / rho0 - 1.0).abs());
        wd = wd.max(worst_divergence(&f));
    }
    let (e1, d1, l2, _) = f.magnetic_diagnostics();
    println!("to t = 5: max |rho_c/rho_c(0) - 1| = {dev:.3e}, rest mass {:.2e}, E_mag {:.4} of the initial, max|div B| {d1:.1e} (L2 {l2:.1e}), worst relative to |B|/h {wd:.1e}", f.rest_mass() / m0 - 1.0, e1 / e0);
    assert!(wd < 1e-12, "{wd}");
    assert!(dev < 0.01, "{dev}");
    assert!((e1 / e0 - 1.0).abs() < 0.05, "{}", e1 / e0);
    assert!((f.rest_mass() / m0 - 1.0).abs() < 1e-4);
}

/// The ideal gas p = (Γ − 1) ρ ε as a table (ε = a T e^{Y_e}, a = 10⁻³; ln p and ln ε linear in (ln ρ, ln T, Y_e), so
/// that the trilinear interpolation is exact to round-off), on axes wide enough for a TOV star and its atmosphere:
/// ρ from 10⁻¹⁴ to 10⁻², T from 10⁻⁶ to 10³ MeV (ε from about 10⁻⁹ to 1), Y_e from 0.01 to 0.6, β-equilibrium at
/// Y_e = 0.1. The atmosphere at Y_e = 0.1 and the temperature where ε = 10⁻⁶, the Γ-law atmosphere's specific
/// energy.
fn wide_ideal_gas(gamma: f64) -> crate::hydro::eos::Eos {
    use crate::hydro::eos::tabulated::{NodeValues, Table};
    let a = 1e-3;
    let axes = [((1e-14f64).ln(), (1e-2f64).ln(), 61), ((1e-6f64).ln(), (1e3f64).ln(), 46), (0.01, 0.6, 13)];
    let t = Table::from_fn(axes, 0.0, 1e-3, "wide ideal gas", |rho, t, ye| {
        let eps = a * t * ye.exp();
        NodeValues { p: (gamma - 1.0) * rho * eps, eps, chi: (gamma - 1.0) * eps, kappa: (gamma - 1.0) * rho, mu_nu: ye - 0.1 }
    })
    .unwrap();
    let t: &'static Table = Box::leak(Box::new(t));
    crate::hydro::eos::Eos::Tabulated(crate::hydro::eos::Tabulated::new(t, 1e-6 / (a * 0.1f64.exp()), 0.1))
}

/// A magnetised TOV star (K = 100, Γ = 2, ρ_c = 1.28e-3; the poloidal field of Etienne et al. 2015, max b²/2p =
/// 10⁻³) on two levels, Cowling, PPM, evolved to t = 2 once with the Γ-law and once with the Γ = 2 ideal gas as a
/// table ([`wide_ideal_gas`]; Y_e = 0.1 everywhere, its β-equilibrium). Initially the two agree to round-off
/// (10⁻¹⁴: the table's T from p and its ε, h through ln, exp and the inversion). The pointwise physics agrees to
/// round-off at every step ([`crate::hydro::mhd::tests`]'s `the_magnetised_physics_with_an_ideal_gas_table_is_the_gamma_laws`),
/// but the evolutions differ by truncation error, not round-off: a table's face states carry their own temperature,
/// reconstructed as the density is (as the hydrodynamic table runs do), so that ε at a face is ε(ρ_f, T_f, Y_e,f)
/// while the Γ-law's is p_f/((Γ − 1)ρ_f); the two face values differ at the order of the reconstruction. So the
/// test checks what holds: in the bulk of the star (ρ > 0.1 ρ_c) the differences of ρ, v, p and of E_mag are small
/// (below 2 × 10⁻³ of the central values; measured: ρ 2.2 × 10⁻⁴ → 9.6 × 10⁻⁵, p 1.6 × 10⁻³ → 2.6 × 10⁻⁴, E_mag
/// 1.8 × 10⁻⁴ → 3.0 × 10⁻⁵ for h halved, v 2.1 × 10⁻⁴ at both), those of ρ, p and E_mag fall when the grid is
/// refined, and Y_e stays 0.1 to round-off. The velocities' part that does not fall comes from the table's sound
/// speed: χ and κ are interpolated linearly on the table's grid (as in the hydrodynamic check of the table, c_s² to a
/// few per cent here), which changes the HLLE dissipation. (At the surface and in the atmosphere the two differ by
/// more: the table clamps T at its lowest value.)
#[test]
fn a_magnetised_star_from_an_ideal_gas_table_is_the_gamma_law_star() {
    use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction};
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let scheme = FluidScheme { reconstruction: Reconstruction::Ppm, ..Default::default() };
    let (rho_c, p_c) = (tov.at([0.0; 3]).1[0], tov.at([0.0; 3]).1[4]);
    let run = |n: usize, h: f64, steps: usize| {
        let boxes = vec![vec![(n, h, [0.0; 3])], vec![(n, 0.5 * h, [0.0; 3])]];
        let dt = 0.25 * h;
        let params = MhdParams::new(1.5 / dt);
        let make = |eos: crate::hydro::eos::Eos, a_b: f64| {
            let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(eos, 1e-10).with_scheme(scheme), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
            f.enable_mhd(params, star_field(&tov, a_b)).unwrap();
            f
        };
        let gl = crate::hydro::eos::Eos::GammaLaw(GammaLaw { gamma: 2.0 });
        let trial = make(gl, 1.0);
        let mut r = 0.0f64;
        for b in trial.fluids.iter().flatten() {
            for (q, bc) in b.q.iter().zip(&b.bc) {
                if q[0] > 1e-6 {
                    r = r.max(0.5 * (bc[0] * bc[0] + bc[1] * bc[1] + bc[2] * bc[2]) / q[4]);
                }
            }
        }
        let a_b = (1e-3 / r).sqrt();
        let mut a = make(gl, a_b);
        let mut b = make(wide_ideal_gas(2.0), a_b);
        assert!(b.has_ye() && b.mhd());
        // in the bulk of the star (ρ > 0.1 ρ_c): |Δρ|/ρ_c, max |Δv^i|, |Δp|/p_c
        let compare = |a: &FluidTree, b: &FluidTree| {
            let mut w = [0.0f64; 3];
            for (fa, fb) in a.fluids.iter().flatten().zip(b.fluids.iter().flatten()) {
                for (qa, qb) in fa.q.iter().zip(&fb.q) {
                    if qa[0] > 0.1 * rho_c {
                        w[0] = w[0].max((qa[0] - qb[0]).abs() / rho_c);
                        w[1] = w[1].max((1..4).map(|i| (qa[i] - qb[i]).abs()).fold(0.0, f64::max));
                        w[2] = w[2].max((qa[4] - qb[4]).abs() / p_c);
                    }
                }
            }
            w
        };
        let w0 = compare(&a, &b);
        for _ in 0..steps {
            a.step(dt).unwrap();
            b.step(dt).unwrap();
        }
        let w = compare(&a, &b);
        let (ea, eb) = (a.magnetic_diagnostics().0, b.magnetic_diagnostics().0);
        let ye_dev = b.fluids.iter().flatten().flat_map(|f| f.ye.iter()).fold(0.0f64, |m, y| m.max((y - 0.1).abs()));
        (w0, w, (eb / ea - 1.0).abs(), ye_dev)
    };
    let (w0, w1, e1, y1) = run(25, 1.0, 8);
    let (_, w2, e2, y2) = run(49, 0.5, 16);
    println!(
        "magnetised star, Gamma-law against the ideal-gas table (2 levels, PPM, Cowling, to t = 2), in the star: initially rho {:.1e}, v {:.1e}, p {:.1e}; h = 1, 0.5: rho {:.1e}, v {:.1e}, p {:.1e}, E_mag {e1:.1e}; h = 0.5, 0.25: rho {:.1e}, v {:.1e}, p {:.1e}, E_mag {e2:.1e} (of rho_c, c, p_c, E_mag); max |Ye - 0.1| {:.1e}",
        w0[0],
        w0[1],
        w0[2],
        w1[0],
        w1[1],
        w1[2],
        w2[0],
        w2[1],
        w2[2],
        y1.max(y2)
    );
    assert!(w0.iter().all(|x| *x < 1e-13), "{w0:?}");
    assert!(w1.iter().chain(&w2).all(|x| *x < 2e-3) && e1.max(e2) < 1e-3, "{w1:?} {w2:?} {e1} {e2}");
    // the density, pressure and E_mag differences fall with h (the reconstruction's part); the velocities' stays at
    // about 2 × 10⁻⁴, the part of the table's sound speed (χ, κ interpolated on its own grid, not the run's)
    assert!(w1[0] > 1.5 * w2[0] && w1[2] > 1.5 * w2[2] && e1 > 1.5 * e2, "{w1:?} {w2:?}");
    assert!(y1.max(y2) < 1e-13);
}

/// D Y_e with the field on refined levels: a magnetised blob (the twisted field) of the ideal-gas table with a Y_e of
/// its own (0.1 outside, up to 0.45 inside) crosses the edge of a refined box in flat space (MC, and WENO-Z with the
/// positivity limiter). With refluxing ∫ D Y_e d³x over the composite grid stays what it was to round-off, as D, S_i
/// and τ do; ∇·B̃ stays at round-off; a uniform Y_e stays uniform.
#[test]
fn d_ye_with_the_field_is_conserved_on_refined_levels() {
    use crate::hydro::fluid_scheme::{FluidScheme, Reconstruction};
    let t: &'static crate::hydro::eos::tabulated::Table = Box::leak(Box::new(crate::hydro::eos::tabulated::ideal_gas(5.0 / 3.0, 1e-2, [61, 41, 13])));
    let eos = crate::hydro::eos::Eos::Tabulated(crate::hydro::eos::Tabulated::new(t, 1e-3, -1.0));
    let c0 = [-0.4, 0.0, 0.0];
    let b = blob(c0, [0.4, 0.05, 0.0]);
    let prim = move |x: [f64; 3]| {
        let q = b(x);
        [1e-3 * q[0], q[1], q[2], q[3], 1e-4]
    };
    for (scheme, uniform) in [(FluidScheme::default(), false), (FluidScheme { reconstruction: Reconstruction::WenoZ, positivity: true, ..Default::default() }, false), (FluidScheme::default(), true)] {
        let n = if scheme.ghost() > 2 { 21 } else { 17 };
        let boxes = vec![vec![(33, 0.1, [0.0; 3])], vec![(n, 0.05, [0.2, 0.0, 0.0])]];
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(eos, 1e-10).with_scheme(scheme), &prim, Z4cParams::default(), 0.1, true).unwrap();
        f.set_ye(|x| {
            if uniform {
                return 0.3;
            }
            let r: f64 = (0..3).map(|a| (x[a] - c0[a]).powi(2)).sum::<f64>().sqrt();
            0.1 + if r < 0.3 { 0.35 * (std::f64::consts::FRAC_PI_2 * r / 0.3).cos().powi(2) } else { 0.0 }
        })
        .unwrap();
        f.enable_mhd(MhdParams::new(1.5 / 0.025), twisted(c0, 1.5e-3)).unwrap();
        let (y0, m0) = (f.total_ye(), f.rest_mass());
        let (e0, ..) = f.magnetic_diagnostics();
        for _ in 0..12 {
            f.step(0.025).unwrap();
        }
        let (y1, m1) = (f.total_ye(), f.rest_mass());
        let (e1, ..) = f.magnetic_diagnostics();
        let wd = worst_divergence(&f);
        let dev = f.fluids.iter().flatten().flat_map(|g| g.ye.iter().zip(&g.q).filter(|(_, q)| q[0] > 1e-8).map(|(y, _)| (y - 0.3).abs())).fold(0.0f64, f64::max);
        println!(
            "magnetised Ye blob across a box edge ({}{}, uniform Ye: {uniform}): 12 steps, integral of D Ye {:.1e}, rest mass {:.1e}, E_mag {:.3} of the initial, worst div {wd:.1e}{}",
            scheme.reconstruction.name(),
            if scheme.positivity { " + positivity" } else { "" },
            (y1 / y0 - 1.0).abs(),
            (m1 / m0 - 1.0).abs(),
            e1 / e0,
            if uniform { format!(", max |Ye - 0.3| {dev:.1e}") } else { String::new() }
        );
        assert!((y1 / y0 - 1.0).abs() < 1e-13 && (m1 / m0 - 1.0).abs() < 1e-13);
        assert!(wd < 1e-12, "{wd}");
        assert!(e1 > 0.3 * e0 && e1 < 1.5 * e0);
        if uniform {
            assert!(dev < 1e-13, "{dev:e}");
        } else {
            assert!(f.fluids[1][0].ye.iter().any(|y| *y > 0.3), "the blob's Ye has entered the box");
        }
    }
}

/// IllinoisGRMHD's operators on the magnetic state: the prolongation ([`prolong_mag`]) is exact for A cubic along the
/// vertex directions and quadratic (as line averages) along an edge's own axis, i.e. third order; and the level-0
/// extrapolation ([`extrapolate_mag`]) reproduces a linear potential exactly in every ghost entry.
#[test]
fn the_magnetic_prolongation_is_third_order_and_the_extrapolation_linear() {
    let pn = 12usize;
    let pnc = pn - 1;
    // A_k at parent entry i (vertex units; along its own axis k the edge centre i + ½), as a line average along k
    let poly = |x: [f64; 3], k: usize| -> f64 {
        let (a, b) = ((k + 1) % 3, (k + 2) % 3);
        // cubic in the vertex directions, quadratic along k
        0.3 + 0.7 * x[a] - 0.2 * x[a] * x[a] + 0.05 * x[a].powi(3) + 0.4 * x[b] * x[b] * x[b] - 0.1 * x[a] * x[b] + 0.25 * x[k] * x[k] - 0.6 * x[k]
    };
    // the line average along k over [x_k − w/2, x_k + w/2] of the quadratic part: x² + w²/12
    let avg = |x: [f64; 3], k: usize, w: f64| -> f64 { poly(x, k) + 0.25 * w * w / 12.0 };
    let mut worst = 0.0f64;
    for k in 0..3 {
        let mut pm = vec![0.0; pn * pn * pn];
        for i in 0..pn {
            for j in 0..pn {
                for l in 0..pn {
                    let mut x = [i as f64, j as f64, l as f64];
                    x[k] += 0.5;
                    pm[(i * pn + j) * pn + l] = avg(x, k, 1.0);
                }
            }
        }
        let off = [3usize, 3, 3];
        for c0 in 0..8 {
            for c1 in 0..8 {
                for c2 in 0..8 {
                    let c = [c0, c1, c2];
                    let mut x: [f64; 3] = std::array::from_fn(|a| off[a] as f64 + 0.5 * c[a] as f64);
                    x[k] += 0.25;
                    let want = avg(x, k, 0.5);
                    let got = prolong_mag(&pm, pn, off, c, k);
                    worst = worst.max((got - want).abs());
                }
            }
        }
    }
    let _ = pnc;
    println!("prolongation of a cubic (vertex directions) / quadratic (own axis) potential: largest error {worst:.1e}");
    assert!(worst < 1e-12, "{worst}");
    // extrapolation of a linear potential on a box of 12 cells with 2 ghost layers
    let (nc, g) = (12usize, 2usize);
    let n = nc + 1;
    let nv = n * n * n;
    let lin = |k: usize, c: [usize; 3]| 0.1 * k as f64 + 0.3 * c[0] as f64 - 0.7 * c[1] as f64 + 0.2 * c[2] as f64;
    let mut mag = vec![0.0; 4 * nv];
    for k in 0..4 {
        for p in 0..nv {
            let c = [p / (n * n), (p / n) % n, p % n];
            if mag_entry(nc, g, c, k).1 {
                mag[k * nv + p] = lin(k, c);
            }
        }
    }
    extrapolate_mag(&mut mag, nc, g, false);
    let mut bad = 0.0f64;
    for k in 0..4 {
        for p in 0..nv {
            let c = [p / (n * n), (p / n) % n, p % n];
            if mag_entry(nc, g, c, k).0 {
                bad = bad.max((mag[k * nv + p] - lin(k, c)).abs());
            }
        }
    }
    assert!(bad < 1e-12, "{bad}");
}

/// GRMHD and M1 together (the scratch branch `try/grmhd-m1`, the first time the two 0.10 branches meet): a hot star
/// of the neutrino tests' synthetic table (pressure raised 10 %, Y_e in β-equilibrium) on two levels (h = 0.7,
/// 0.35), coupled to Z4c, with M1 radiation in equilibrium at the start. (1) With a field of zero the run equals the
/// unmagnetised M1 run as closely as the magnetised path with a table already follows the hydrodynamic one without
/// neutrinos (not computationally equivalent with a table, unlike the Γ-law: 2.5 × 10⁻¹⁰ in the spacetime, 2 × 10⁻⁷ in
/// the fluid after 3 steps): the magnetised path must hand the spacetime the radiation's stress-energy too, which the
/// merge left out. (2) With IllinoisGRMHD's poloidal field (largest
/// b²/(2p) about 10⁻²), 6 coarse steps: every value finite, ∇·B̃ at round-off on both boxes, no failed implicit
/// solve; the centre's density, the radiation's energy and the magnetic energy against the runs with only one of
/// the two (for the record).
#[test]
fn a_magnetised_hot_star_with_m1_neutrinos() {
    use crate::hydro::m1::{Initial, M1};
    use crate::hydro::neutrinos::tests::{leak_eos, leak_table};
    let _ = leak_table();
    let eos = leak_eos();
    let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
    let pc = tov.at([0.0; 3]).1[4];
    let boxes = vec![vec![(25, 0.7, [0.0; 3])], vec![(25, 0.35, [0.0; 3])]];
    let dt = 0.175;
    let make = |a_b: Option<f64>, m1: bool| -> FluidTree {
        let prim = |x: [f64; 3]| {
            let mut q = tov.at(x).1;
            q[4] *= 1.1;
            q
        };
        let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), FluidOptions::new(eos, 1e-10), prim, Z4cParams::default(), 0.1, false).unwrap();
        f.set_ye_with(|_, rho, lt| crate::hydro::neutrinos::model_beta_ye(rho, lt.exp())).unwrap();
        if let Some(a) = a_b {
            f.enable_mhd(MhdParams::new(1.5 / dt), move |x: [f64; 3], p: f64| {
                let (ax, ay) = crate::hydro::mhd::star_potential(x, [0.0; 3], p, 0.04 * pc, 1.0, a);
                [ax, ay, 0.0]
            })
            .unwrap();
        }
        if m1 {
            f.enable_m1(M1 { initial: Initial::Equilibrium, ..Default::default() }).unwrap();
        }
        f
    };
    let ratio = |f: &FluidTree| {
        let mut r = 0.0f64;
        for lv in &f.fluids {
            for b in lv {
                for (q, bc) in b.q.iter().zip(&b.bc) {
                    if q[0] > 1e-6 {
                        r = r.max(0.5 * (bc[0] * bc[0] + bc[1] * bc[1] + bc[2] * bc[2]) / q[4]);
                    }
                }
            }
        }
        r
    };
    // the largest difference of two runs' spacetime, conserved variables and radiation, relative to each array's
    // largest value
    let diff = |a: &FluidTree, b: &FluidTree| -> [f64; 3] {
        let rel = |x: &[f64], y: &[f64]| {
            let m = x.iter().fold(0.0f64, |m, v| m.max(v.abs()));
            x.iter().zip(y).fold(0.0f64, |d, (p, q)| d.max((p - q).abs())) / m.max(1e-300)
        };
        let mut d = [0.0f64; 3];
        for l in 0..2 {
            let (fa, fb) = (&a.fluids[l][0], &b.fluids[l][0]);
            d[0] = d[0].max(rel(a.tree.levels[l][0].grid.raw(), b.tree.levels[l][0].grid.raw()));
            d[1] = d[1].max(rel(fa.u.as_flattened(), fb.u.as_flattened()));
            if !fa.rad.is_empty() {
                d[2] = d[2].max(rel(fa.rad.as_flattened(), fb.rad.as_flattened()));
            }
        }
        d
    };
    // (1) a field of zero: with M1 against M1 alone, and (for the scale) without neutrinos against the hydrodynamics
    let (mut a, mut b) = (make(None, true), make(Some(0.0), true));
    let (mut c, mut e) = (make(None, false), make(Some(0.0), false));
    for _ in 0..3 {
        for f in [&mut a, &mut b, &mut c, &mut e] {
            f.step(dt).unwrap();
        }
    }
    let (d_m1, d_hydro) = (diff(&a, &b), diff(&c, &e));
    println!("a field of zero, 3 coarse steps: with M1 against M1 alone, largest relative differences (spacetime, fluid, radiation) {:.1e} {:.1e} {:.1e}; without neutrinos against the hydrodynamics {:.1e} {:.1e}", d_m1[0], d_m1[1], d_m1[2], d_hydro[0], d_hydro[1]);
    // the radiation follows the matter's temperature and the atmosphere's edge, so its difference is larger (cells
    // that cross the atmosphere's threshold in one run and not in the other); the spacetime's is the test of the
    // radiation's stress-energy in the magnetised path
    assert!(d_m1[0] <= 2.0 * d_hydro[0] && d_m1[1] <= 2.0 * d_hydro[1], "{d_m1:?} {d_hydro:?}");
    // (2) the field on, against each alone
    let a_b = (1e-2 / ratio(&make(Some(1.0), false))).sqrt();
    let mut runs = [make(Some(a_b), true), make(Some(a_b), false), make(None, true)];
    let r0 = ratio(&runs[0]);
    let rho0 = runs[0].density_at([0.0; 3]);
    let (e_mag0, _, _, _) = runs[0].magnetic_diagnostics();
    let e_rad0 = runs[0].radiation_total(1) + runs[0].radiation_total(6) + runs[0].radiation_total(11);
    let mut wd = 0.0f64;
    for _ in 0..6 {
        for f in runs.iter_mut() {
            f.step(dt).unwrap();
        }
        wd = wd.max(worst_divergence(&runs[0]));
    }
    let both = &runs[0];
    let finite = both.fluids.iter().flatten().all(|f| f.u.as_flattened().iter().chain(f.rad.as_flattened()).chain(&f.mag).all(|v| v.is_finite()));
    let (e_mag, d1, _, _) = both.magnetic_diagnostics();
    let e_rad = both.radiation_total(1) + both.radiation_total(6) + both.radiation_total(11);
    let e_rad_m1 = runs[2].radiation_total(1) + runs[2].radiation_total(6) + runs[2].radiation_total(11);
    println!(
        "magnetised hot star with M1 on 2 levels, coupled, max b^2/(2p) {r0:.2e}, 6 coarse steps (t = {:.2}): finite {finite}, worst div B relative to |B|/h {wd:.1e} (max {d1:.1e}); rho_c/rho_c(0) - 1 = {:.3e} (field only {:.3e}, M1 only {:.3e}); E_mag {:.4} of the initial (field only {:.4}); radiation energy {:.4} of the initial (M1 only {:.4}); {} fallbacks, {} failures",
        6.0 * dt,
        both.density_at([0.0; 3]) / rho0 - 1.0,
        runs[1].density_at([0.0; 3]) / rho0 - 1.0,
        runs[2].density_at([0.0; 3]) / rho0 - 1.0,
        e_mag / e_mag0,
        runs[1].magnetic_diagnostics().0 / e_mag0,
        e_rad / e_rad0,
        e_rad_m1 / e_rad0,
        both.m1_fallbacks,
        both.m1_failures
    );
    assert!(finite);
    assert!(wd < 1e-12, "{wd}");
    assert_eq!(both.m1_failures, 0);
    assert!(e_rad > 0.0 && e_mag > 0.0);
}

/// Hot matter in a flat box (one level, 17 cells of h = 0.1; ρ = 10⁻⁴, T = 10 MeV, Y_e in β-equilibrium; Cowling)
/// with a uniform field B_z of b²/(2p) = `beta_inv` and, from `neutrinos`, leakage or M1 switched on.
fn magnetised_hot_box(beta_inv: f64, neutrinos: impl FnOnce(&mut FluidTree)) -> FluidTree {
    use crate::hydro::neutrinos::tests::{flat_tree, leak_eos, pressure};
    let p = pressure(1e-4, 10.0);
    let prim = move |_: [f64; 3]| -> Prim5 { [1e-4, 0.0, 0.0, 0.0, p] };
    let mut f = FluidTree::new(flat_tree(&[vec![(17, 0.1, [0.0; 3])]]), FluidOptions::new(leak_eos(), 1e-10), prim, Z4cParams::default(), 0.1, true).unwrap();
    f.set_ye_with(|_, rho, lt| crate::hydro::neutrinos::model_beta_ye(rho, lt.exp())).unwrap();
    if beta_inv > 0.0 {
        // b² = B² at rest: B = √(2 p beta_inv); A = B (−y, x, 0)/2
        let b0 = (2.0 * p * beta_inv).sqrt();
        f.enable_mhd(MhdParams::new(30.0), move |x: [f64; 3], _| [-0.5 * b0 * x[1], 0.5 * b0 * x[0], 0.0]).unwrap();
    }
    neutrinos(&mut f);
    f
}

/// The smallest fluid part of τ (τ − √γ (B² + E²)/2, [`crate::hydro::mhd::tau_em`]) over the box's active cells, relative
/// to the field's part there.
fn min_fluid_tau(f: &FluidTree) -> f64 {
    let b = &f.fluids[0][0];
    let (nc, g) = (b.nc, b.ghost());
    let mut worst = f64::INFINITY;
    for p in 0..b.u.len() {
        let c = [p / (nc * nc), (p / nc) % nc, p % nc];
        if (0..3).all(|a| c[a] >= g && c[a] < nc - g) {
            let em = crate::hydro::mhd::tau_em(&b.metric[p], &b.q[p], &b.bc[p]);
            worst = worst.min((b.u[p][4] - em) / em);
        }
    }
    worst
}

/// The fluid part of τ of every active cell cut to `frac` of itself (the field's part and the primitives kept): a
/// magnetically dominated cell whose matter has almost no energy left to radiate.
fn cut_fluid_tau(f: &mut FluidTree, frac: f64) {
    let b = &mut f.fluids[0][0];
    for p in 0..b.u.len() {
        let em = crate::hydro::mhd::tau_em(&b.metric[p], &b.q[p], &b.bc[p]);
        b.u[p][4] = em + frac * (b.u[p][4] - em);
    }
}

/// Review 4.5 (M1): the τ ≥ 0 limit of the exchange (θ_E, [`crate::hydro::m1::theta`]) applies to the fluid's τ, not to τ
/// with the magnetic energy. Hot matter (10 MeV) with a field of b²/(2p) = 10, no radiation at the start, and the
/// fluid's τ cut to 10⁻⁶ of itself: the matter would emit far more than it has (to the radiation's equilibrium
/// energy within the step). With the limit on τ the field's energy paid for it and the fluid's τ
/// went negative (−8 × 10⁻⁵ of the field's part); on the fluid's τ the emission is scaled down and the fluid's τ stays
/// ≥ 0 to round-off.
#[test]
fn m1_exchange_leaves_the_magnetic_energy_alone() {
    use crate::hydro::m1::{Initial, M1};
    let mut f = magnetised_hot_box(10.0, |f| f.enable_m1(M1 { initial: Initial::Zero, ..Default::default() }).unwrap());
    cut_fluid_tau(&mut f, 1e-6);
    let before = min_fluid_tau(&f);
    f.m1_box(0, 0, 0.05, None).unwrap();
    let after = min_fluid_tau(&f);
    let e_rad = f.radiation_total(1) + f.radiation_total(6) + f.radiation_total(11);
    println!("M1 exchange in a magnetised cell (b^2/2p = 10): min fluid tau / field tau {before:.3e} before the step, {after:.3e} after; radiation energy {e_rad:.3e}");
    assert!(e_rad > 0.0);
    assert!(after >= -1e-12, "{after}");
}

/// Review 4.5 (leakage): the cooling's semi-implicit positivity (Radice et al. 2016, eq. 31) keeps the fluid's τ
/// positive, not τ with the magnetic energy. The box of [`m1_exchange_leaves_the_magnetic_energy_alone`] with
/// leakage, the fluid's τ cut to 10⁻⁹ of itself, one leakage step of Δt = 1: before, the cooling took the field's
/// energy (fluid τ −3 × 10⁻⁵ of the field's part); now the fluid's τ stays positive.
#[test]
fn leakage_cooling_leaves_the_magnetic_energy_alone() {
    let mut f = magnetised_hot_box(10.0, |f| {
        f.enable_leakage(crate::hydro::neutrinos::Leakage::default()).unwrap();
    });
    cut_fluid_tau(&mut f, 1e-9);
    let before = min_fluid_tau(&f);
    f.leak_box(0, 0, 1.0);
    let after = min_fluid_tau(&f);
    println!("leakage cooling in a magnetised cell (b^2/2p = 10): min fluid tau / field tau {before:.3e} before the step, {after:.3e} after");
    assert!(after >= 0.0, "{after}");
}

/// Main's covered-cell reset (16 Dec 2026) on the magnetised recovery: a failed recovery in a parent cell deep
/// under a child's active cells (which the restriction replaces after the child's steps) gives the atmosphere and is
/// counted, not fatal; after the steps every conserved value, the magnetic state and every primitive outside the
/// covered cells are computationally equivalent to the run without the failure. A NaN in an uncovered cell still stops
/// the run. A magnetised blob with the twisted field in flat space on two levels (40 parent cells of h = 0.1, the
/// child's 60 active cells covering parent cells 5 ..= 34, of which 9 ..= 30 lie at least `COVERED_MARGIN` inside).
#[test]
fn a_failed_magnetised_recovery_in_a_covered_cell_is_reset_not_fatal() {
    let boxes = vec![vec![(41, 0.1, [0.0; 3])], vec![(65, 0.05, [0.0; 3])]];
    let make = || {
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob([0.0; 3], [0.2, 0.1, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
        f.enable_mhd(MhdParams::new(1.5 / 0.025), twisted([0.0; 3], 0.15)).unwrap();
        f
    };
    let (mut clean, mut broken) = (make(), make());
    let mask = broken.covered_mask(0, 0);
    assert_eq!(mask.iter().filter(|&&c| c).count(), 22 * 22 * 22);
    let centre = broken.fluids[0][0].idx(20, 19, 21);
    assert!(mask[centre] && broken.fluids[0][0].bc[centre] != [0.0; 3]);
    broken.fluids[0][0].u[centre] = [f64::NAN; 5];
    for step in 0..3 {
        clean.step(0.025).unwrap();
        broken.step(0.025).unwrap();
        for l in 0..2 {
            let (a, b) = (&clean.fluids[l][0], &broken.fluids[l][0]);
            assert!(a.u.as_flattened().iter().zip(b.u.as_flattened()).all(|(x, y)| x.to_bits() == y.to_bits()), "step {step}, level {l}: u differs");
            assert!(a.mag.iter().zip(&b.mag).all(|(x, y)| x.to_bits() == y.to_bits()), "step {step}, level {l}: the magnetic state differs");
            let cov = if l == 0 { clean.covered_mask(0, 0) } else { Vec::new() };
            let same_q = (0..a.q.len()).filter(|&p| !cov.get(p).copied().unwrap_or(false)).all(|p| a.q[p].map(f64::to_bits) == b.q[p].map(f64::to_bits));
            assert!(same_q, "step {step}, level {l}: q differs outside the covered cells");
        }
    }
    assert_eq!(clean.covered_resets(), 0);
    let resets = broken.covered_resets();
    println!("magnetised covered cell made NaN: {resets} recoveries reset in covered cells, the state after 3 steps equal to the clean run's bit for bit");
    assert!(resets > 0);
    let mut outside = make();
    let p = outside.fluids[0][0].idx(3, 20, 20);
    outside.fluids[0][0].u[p] = [f64::NAN; 5];
    let e = outside.step(0.025).expect_err("an uncovered NaN stops the run");
    println!("uncovered NaN: {e}");
}

/// Main's strong-field reset (16 Dec 2026) on the magnetised recovery: with the excision on, a failed recovery
/// within 1.2 times the excision radius R (outside the horizon) is reset to the atmosphere and counted, one beyond
/// 1.2 R stops the run; one where √γ exceeds `strong_sqrt_gamma` is reset (the threshold lowered below flat space's
/// 1 here), with the default threshold it stops the run. A magnetised blob (twisted field) in flat space, the cell
/// made NaN (the magnetised recovery's non-finite check, review 4.2).
#[test]
fn a_failed_magnetised_recovery_in_the_strong_field_is_reset_not_fatal() {
    use crate::hydro::fluid_cells::NEAR_HORIZON;
    let boxes = vec![vec![(41, 0.1, [0.0; 3])]];
    let r_exc = 0.6;
    let run = |i: usize, strong: Option<f64>| -> (Result<(), String>, u64) {
        let mut f = FluidTree::new(tree(&boxes, |_| FLAT), FluidOptions::new(GammaLaw { gamma: 5.0 / 3.0 }, 1e-10), blob([0.0; 3], [0.2, 0.1, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
        f.enable_mhd(MhdParams::new(1.5 / 0.025), twisted([0.0; 3], 0.15)).unwrap();
        f.set_excision(0.2, r_exc, [0.0; 3]);
        if let Some(s) = strong {
            for b in f.fluids.iter_mut().flatten() {
                b.strong_sqrt_gamma = s;
            }
        }
        let p = f.fluids[0][0].idx(i, 20, 20);
        f.fluids[0][0].u[p] = [f64::NAN; 5];
        let r = f.step(0.025).map_err(String::from);
        (r, f.strong_field_resets())
    };
    // cell (i, 20, 20) at x = (i + 0.5 − 20) · 0.1: i = 26 at 0.65 (R < r < 1.2 R = 0.72), i = 28 at 0.85 (> 1.2 R)
    assert!(0.65 > r_exc && 0.65 < NEAR_HORIZON * r_exc && 0.85 > NEAR_HORIZON * r_exc);
    let (near, n_near) = run(26, None);
    assert!(near.is_ok() && n_near > 0, "{near:?}");
    let (far, _) = run(28, None);
    let e = far.expect_err("a failure beyond 1.2 R stops the run");
    assert!(e.contains("con2prim"), "{e}");
    let (strong, n_strong) = run(36, Some(0.5));
    assert!(strong.is_ok() && n_strong > 0, "{strong:?}");
    let (weak, _) = run(36, None);
    assert!(weak.is_err());
    println!("magnetised: near the horizon {n_near} reset, beyond 1.2 R stops ({e}); sqrt(gamma) above the threshold {n_strong} reset, below it stops");
}

/// Review 4 (the GRMHD + M1 combination): after the neutrinos' exchange in strongly magnetised cells (b²/(2p) from
/// 0.8 to 10) the magnetised recovery fails no more often than without neutrinos (none of the 64 cells fails in any
/// of the three; the exchange changes τ by up to 4 × 10⁻² of the fluid's τ with M1, 2 × 10⁻⁴ with leakage). A few cells (a flat box of 9
/// points, h = 0.1: 4³ active cells), ρ from 3 × 10⁻⁵ to 9 × 10⁻⁵ and T from 4 to 22 MeV across them, a uniform field
/// with b²/(2p) = 10 in the cell of lowest pressure; M1 from no radiation (the matter emits strongly in the first
/// step) and leakage, against no neutrinos. Right after the exchange of the first step every cell's recovery is tried
/// (no failure allowed), then 4 full steps run (a failure would stop them) for each; the counts are printed.
#[test]
fn the_magnetised_recovery_after_the_neutrino_exchange_fails_no_more_often() {
    use crate::hydro::m1::{Initial, M1};
    use crate::hydro::neutrinos::tests::{flat_tree, leak_eos, pressure};
    let prim = |x: [f64; 3]| -> Prim5 {
        let s = [(x[0] + 0.2) / 0.4, (x[1] + 0.2) / 0.4, (x[2] + 0.2) / 0.4].map(|v: f64| v.clamp(0.0, 1.0));
        let rho = 2e-5 + 8e-5 * s[0];
        let t = 3.0 * 10f64.powf(s[1]);
        [rho, 0.0, 0.0, 0.0, pressure(rho, t)]
    };
    let p_min = (0..64).map(|k| prim([(k % 4) as f64 * 0.1 - 0.15, ((k / 4) % 4) as f64 * 0.1 - 0.15, 0.0])[4]).fold(f64::INFINITY, f64::min);
    let b0 = (20.0 * p_min).sqrt();
    let make = |nu: u8| {
        let mut f = FluidTree::new(flat_tree(&[vec![(9, 0.1, [0.0; 3])]]), FluidOptions::new(leak_eos(), 1e-10), prim, Z4cParams::default(), 0.1, true).unwrap();
        f.set_ye_with(|_, rho, lt| crate::hydro::neutrinos::model_beta_ye(rho, lt.exp())).unwrap();
        f.enable_mhd(MhdParams::new(30.0), move |x: [f64; 3], _| [-0.5 * b0 * x[1], 0.5 * b0 * x[0], 0.0]).unwrap();
        match nu {
            1 => f.enable_m1(M1 { initial: Initial::Zero, ..Default::default() }).unwrap(),
            2 => {
                f.enable_leakage(crate::hydro::neutrinos::Leakage::default()).unwrap();
            }
            _ => {}
        }
        f
    };
    let active = |f: &CellFluid| -> Vec<usize> {
        let (nc, g) = (f.nc, f.ghost());
        (0..f.u.len()).filter(|&p| (0..3).all(|a| (g..nc - g).contains(&[p / (nc * nc), (p / nc) % nc, p % nc][a]))).collect()
    };
    let dt = 0.025;
    let (mut lo, mut hi) = (f64::INFINITY, 0.0f64);
    let mut failures = [0usize; 3];
    let mut changed = [0.0f64; 3];
    for nu in 0..3u8 {
        let mut f = make(nu);
        let cells = active(&f.fluids[0][0]);
        assert_eq!(cells.len(), 64);
        let tau0: Vec<f64> = cells.iter().map(|&p| f.fluids[0][0].u[p][4]).collect();
        match nu {
            1 => f.m1_box(0, 0, dt, None).unwrap(),
            2 => f.leak_box(0, 0, dt),
            _ => {}
        }
        let b = f.fluids[0][0].clone();
        for (k, &p) in cells.iter().enumerate() {
            let bc = b.bc[p];
            let r = 0.5 * (bc[0] * bc[0] + bc[1] * bc[1] + bc[2] * bc[2]) / b.q[p][4];
            (lo, hi) = (lo.min(r), hi.max(r));
            changed[nu as usize] = changed[nu as usize].max(((b.u[p][4] - tau0[k]) / (tau0[k] - crate::hydro::mhd::tau_em(&b.metric[p], &b.q[p], &bc))).abs());
            let mut c = b.clone();
            if c.recover_cell(p, b.q[p]).is_err() {
                failures[nu as usize] += 1;
            }
        }
        for s in 0..4 {
            f.step(dt).unwrap_or_else(|e| panic!("neutrinos {nu}, step {s}: {e}"));
        }
    }
    println!(
        "64 magnetised cells, b^2/(2p) {lo:.2} .. {hi:.2}: failed recoveries right after the exchange: none {}, M1 {}, leakage {} (largest change of tau over the fluid's tau: M1 {:.2e}, leakage {:.2e}); 4 steps of each ran",
        failures[0], failures[1], failures[2], changed[1], changed[2]
    );
    assert!(lo < 2.0 && hi > 9.0, "{lo} {hi}");
    assert!(changed[1] > 1e-2 && changed[2] > 1e-5, "{changed:?}");
    assert!(failures[1] <= failures[0] && failures[2] <= failures[0], "{failures:?}");
}
