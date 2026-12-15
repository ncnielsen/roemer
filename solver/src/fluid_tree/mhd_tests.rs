//! The magnetic field on refined boxes (roadmap 0.10): ∇·B̃ at round-off on every box, the conserved totals kept
//! by refluxing with the magnetised fluxes, the flux of B̃ through the coarse–fine interface the same on both
//! levels, the field turned off reproducing the hydrodynamics bit for bit, and a magnetised TOV star.

use super::*;
use crate::fluid::GammaLaw;
use crate::fluid3d::Tov;
use crate::mhd::MhdParams;
use crate::z4c_grid::{Z4cBoundary, Z4cGrid};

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
    let mut f = FluidTree::new(tree(&boxes, |_| FLAT), GammaLaw { gamma: 5.0 / 3.0 }, 1e-10, blob(c0, [0.4, 0.05, 0.0]), Z4cParams::default(), 0.1, true).unwrap();
    f.enable_mhd(MhdParams { xi: 1.5 / 0.025 }, twisted(c0, 0.15)).unwrap();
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

/// The field turned on with A = 0 reproduces the hydrodynamic tree bit for bit: a TOV star on two levels coupled to
/// Z4c, every conserved and primitive variable and every spacetime value after three coarse steps.
#[test]
fn a_zero_field_is_the_hydrodynamics_bit_for_bit() {
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let boxes = vec![vec![(25, 1.0, [0.0; 3])], vec![(25, 0.5, [0.0; 3])]];
    let make = || FluidTree::new(tree(&boxes, |x| tov.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| tov.at(x).1, Z4cParams::default(), 0.1, false).unwrap();
    let mut a = make();
    let mut b = make();
    b.enable_mhd(MhdParams { xi: 1.5 / 0.25 }, |_, _| [0.0; 3]).unwrap();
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
        let (ax, ay) = crate::mhd::star_potential(x, [0.0; 3], p, 0.04 * pc, 1.0, a_b);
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
    let mut f = FluidTree::new(tree(&boxes, |x| tov.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
    let dt = 0.125;
    let params = MhdParams { xi: 1.5 / dt };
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
    let mut trial = FluidTree::new(tree(&boxes, |x| tov.at(x).0), GammaLaw { gamma: 2.0 }, 1e-10, |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
    trial.enable_mhd(params, star_field(&tov, 1.0)).unwrap();
    let a_b = (1e-3 / ratio(&trial)).sqrt();
    f.enable_mhd(params, star_field(&tov, a_b)).unwrap();
    let (rho0, m0) = (f.density_at([0.0; 3]), f.rest_mass());
    let (e0, _, _, bmax0) = f.magnetic_diagnostics();
    println!("magnetised TOV: A_b = {a_b:.4e}, max b^2/(2p) = {:.2e}, max |B| = {bmax0:.3e} ({:.2e} G), E_mag = {e0:.4e}", ratio(&f), bmax0 * crate::mhd::B_UNIT_GAUSS);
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
