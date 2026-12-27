use super::*;
use crate::hydro::eos::tabulated::{model::IdealModel, synthetic, Table};
use crate::hydro::fluid3d::Prim5;
use crate::hydro::fluid_tree::FluidTree;
use crate::mesh::refinement_tree::RefinedTree;
use crate::spacetime::z4c::Z4cParams;
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use crate::hydro::fluid_options::FluidOptions;

const FLAT: ([f64; 6], [f64; 6], f64, [f64; 3]) = ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]);

pub(crate) fn composition(rho: f64, t: f64, ye: f64) -> [f64; NC] {
    model_composition(rho, t, ye)
}

/// The synthetic table of the neutrino tests: the ideal model (cold polytrope K = 100, Γ = 2, thermal Γ_th = 1.75,
/// ε_th = 10⁻³ T (1 + Y_e)) with [`composition`].
pub(crate) fn leak_table() -> &'static Table {
    use std::sync::OnceLock;
    static T: OnceLock<&'static Table> = OnceLock::new();
    T.get_or_init(|| {
        let mut t = synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [121, 61, 25], 1e-3);
        t.set_composition(composition);
        Box::leak(Box::new(t))
    })
}

pub(crate) fn leak_eos() -> Eos {
    Eos::Tabulated(crate::hydro::eos::Tabulated::new(leak_table(), 1e-3, -1.0))
}

/// F_k(z) by quadrature (composite Simpson on [0, max(z, 0) + 80] with 200 000 intervals).
fn fermi_quadrature(k: usize, z: f64) -> f64 {
    let b = z.max(0.0) + 80.0;
    let n = 200_000;
    let h = b / n as f64;
    let f = |x: f64| x.powi(k as i32) / ((x - z).exp() + 1.0);
    let mut s = f(0.0) + f(b);
    for i in 1..n {
        s += if i % 2 == 1 { 4.0 } else { 2.0 } * f(i as f64 * h);
    }
    s * h / 3.0
}

/// The Fermi integrals of Takahashi et al. 1978 against quadrature: their stated accuracy, and the ratios of the
/// small-argument form equal to the quotients where these do not underflow.
#[test]
fn fermi_integrals_against_quadrature() {
    let mut worst = [0.0f64; 6];
    for k in 2..=5 {
        let mut z = -30.0;
        while z <= 60.0 {
            let e = (fermi(k, z) / fermi_quadrature(k, z) - 1.0).abs();
            worst[k] = worst[k].max(e);
            z += 0.37;
        }
    }
    println!("Fermi integrals F_2..F_5 (Takahashi et al. 1978) against quadrature, z in [-30, 60]: largest relative errors {:.2e} {:.2e} {:.2e} {:.2e}", worst[2], worst[3], worst[4], worst[5]);
    for k in 2..=5 {
        assert!(worst[k] < 3e-3, "F_{k}: {}", worst[k]);
    }
    for z in [-700.0, -50.0, -3.0, 0.0, 1e-3] {
        for (m, n) in [(4, 2), (5, 3), (5, 4), (4, 3)] {
            let r = fermi_ratio(m, n, z);
            if z > -600.0 {
                assert!((r / (fermi(m, z) / fermi(n, z)) - 1.0).abs() < 1e-14, "{m}/{n} at {z}");
            }
            assert!(r.is_finite() && r > 0.0);
        }
    }
    // deep in the small-argument branch the ratio tends to m!/n!
    assert!((fermi_ratio(5, 4, -800.0) / 5.0 - 1.0).abs() < 1e-12);
}

/// Ruffert, Janka & Schäfer 1996 (A&A 311, 532), appendices A and B, written out term by term as printed (with
/// the library's exp and powers, the constants spelt out again), with NRPyLeakage's choices where the paper leaves
/// one (bremsstrahlung, D = 6); Y_np and Y_pn are `both` where given, else as the solver's default has them, which departs
/// from A13 and A14 (one factor and its guards): returns κ_j (cm⁻¹, [νe, ν̄e, νx] × j), the free and
/// the effective rates R, Q per species.
#[allow(clippy::type_complexity)]
pub(super) fn ruffert(rho: f64, t: f64, ye: f64, c: &[f64; NC], tau: &[f64; 6], both: Option<[f64; 2]>) -> ([f64; 6], [f64; 3], [f64; 3], [f64; 3], [f64; 3]) {
    let pi = std::f64::consts::PI;
    let (sigma0, alpha, me, hc, na, c_light, alpha_s) = (1.76e-44, 1.25, 0.51099895, 1.23984198e-10, 6.02214076e23, 2.99792458e10, 1.0 / 137.036);
    let cv = 0.5 + 2.0 * 0.23;
    let ca = 0.5;
    let fd = |k: usize, z: f64| -> f64 {
        // Takahashi et al. 1978 (as NRPyLeakage)
        let (big, small_c): ([f64; 4], (f64, f64, f64)) = match k {
            2 => ([0.0, 1.0 / 3.0, 3.2899, 1.8246], (2.0, 0.1092, 0.8908)),
            3 => ([0.0, 0.25, 4.9348, 1.9039], (6.0, 0.0559, 0.9069)),
            4 => ([0.0, 0.2, 6.5797, 1.9484], (24.0, 0.0287, 0.9257)),
            _ => ([0.0, 1.0 / 6.0, 8.2247, 1.9727], (120.0, 0.0147, 0.9431)),
        };
        if z > 1e-3 {
            match k {
                2 => (big[1] * z.powi(3) + big[2] * z) / (1.0 - (-big[3] * z).exp()),
                3 => (big[1] * z.powi(4) + big[2] * z * z + 11.3644) / (1.0 + (-big[3] * z).exp()),
                4 => (big[1] * z.powi(5) + big[2] * z.powi(3) + 45.4576 * z) / (1.0 - (-big[3] * z).exp()),
                _ => (big[1] * z.powi(6) + big[2] * z.powi(4) + 113.6439 * z * z + 236.5323) / (1.0 + (-big[3] * z).exp()),
            }
        } else {
            small_c.0 * z.exp() / (small_c.1 * (small_c.2 * z).exp() + 1.0)
        }
    };
    let (mu_e, mu_p, mu_n, xn, xp) = (c[0], c[1], c[2], c[3].clamp(0.0, 1.0), c[4].clamp(0.0, 1.0));
    let eta_e = mu_e / t;
    let eta_eq = (mu_e - (mu_n - mu_p)) / t; // A5
    let eta = [eta_eq * (1.0 - (-tau[0]).exp()), -eta_eq * (1.0 - (-tau[1]).exp()), 0.0]; // A2–A4
    // A13–A14 with the nucleons' degeneracies without rest masses: η_p − η_n = −(μ̂ − Q)/T (A5 keeps Q apart)
    let q = 1.2935;
    let ehat = (-(mu_n - mu_p - q) / t).exp();
    let mut y_np = if ye < 0.5 { (2.0 * ye - 1.0) / (ehat - 1.0) } else { 1.0 - ye }; // A13
    let mut y_pn = if ye > 0.5 { ehat * (2.0 * ye - 1.0) / (ehat - 1.0) } else { ye }; // A14
    if y_np.is_nan() || y_np < 0.0 || y_np > 1.0 - ye {
        y_np = 1.0 - ye;
    }
    if y_pn.is_nan() || y_pn < 0.0 || y_pn > ye {
        y_pn = ye;
    }
    if let Some(y) = both {
        [y_np, y_pn] = y;
    }
    let a_rho = na * rho;
    let y_nn = (1.0 - ye) / (1.0 + 2.0 / 3.0 * (mu_n / t).max(0.0)); // A8
    let y_pp = ye / (1.0 + 2.0 / 3.0 * ((mu_p + q) / t).max(0.0));
    let (csn, csp) = ((1.0 + 5.0 * alpha * alpha) / 24.0, (4.0 * (cv - 1.0) * (cv - 1.0) + 5.0 * alpha * alpha) / 24.0); // A1
    let mut kappa = [0.0; 6];
    for s in 0..3 {
        for j in 0..2 {
            let ratio = fd(4 + j, eta[s]) / fd(2 + j, eta[s]);
            let ks = (csn * y_nn + csp * y_pp) * sigma0 * a_rho * (t / me).powi(2) * ratio; // A6
            let ka = match s {
                0 => (1.0 + 3.0 * alpha * alpha) / 4.0 * sigma0 * a_rho * y_np * (t / me).powi(2) * ratio / (1.0 + (-(fd(5, eta[0]) / fd(4, eta[0]) - eta_e)).exp()), // A11, A15
                1 => (1.0 + 3.0 * alpha * alpha) / 4.0 * sigma0 * a_rho * y_pn * (t / me).powi(2) * ratio / (1.0 + (-(fd(5, eta[1]) / fd(4, eta[1]) + eta_e)).exp()), // A12, A16
                _ => 0.0,
            };
            kappa[3 * j + s] = ks + ka; // A17–A19
        }
    }
    let hc3 = hc * hc * hc;
    let eps = |n: i32, sgn: f64| 8.0 * pi / hc3 * t.powi(n) * fd(n as usize - 1, sgn * eta_e); // B5–B7
    let block_b = |sgn: f64, eta_nu: f64| 1.0 / (1.0 + (-(fd(5, sgn * eta_e) / fd(4, sgn * eta_e) - eta_nu)).exp()); // B3, B4
    let rb = [
        (1.0 + 3.0 * alpha * alpha) / 8.0 * sigma0 * c_light / (me * me) * a_rho * y_pn * eps(5, 1.0) * block_b(1.0, eta[0]), // B1
        (1.0 + 3.0 * alpha * alpha) / 8.0 * sigma0 * c_light / (me * me) * a_rho * y_np * eps(5, -1.0) * block_b(-1.0, eta[1]), // B2
        0.0,
    ];
    let qb = [rb[0] * eps(6, 1.0) / eps(5, 1.0), rb[1] * eps(6, -1.0) / eps(5, -1.0), 0.0]; // B14, B15
    let x_ee = 0.5 * fd(4, eta_e) / fd(3, eta_e) + 0.5 * fd(4, -eta_e) / fd(3, -eta_e);
    let block_ee = |eta_nu: f64| 1.0 / (1.0 + (-(x_ee - eta_nu)).exp()); // B9
    let c12e = (cv - ca).powi(2) + (cv + ca).powi(2);
    let c12x = (cv - ca).powi(2) + (cv + ca - 2.0).powi(2);
    let ree_e = c12e / 36.0 * sigma0 * c_light / (me * me) * eps(4, 1.0) * eps(4, -1.0) * block_ee(eta[0]) * block_ee(eta[1]); // B8
    let ree_x = c12x / 9.0 * sigma0 * c_light / (me * me) * eps(4, 1.0) * eps(4, -1.0) * block_ee(0.0).powi(2) / 4.0; // B10, per species
    let fq_ee = 0.5 * (eps(5, 1.0) * eps(4, -1.0) + eps(4, 1.0) * eps(5, -1.0)) / (eps(4, 1.0) * eps(4, -1.0)); // B16
    let gamma = 5.565e-2 * ((pi * pi + 3.0 * eta_e * eta_e) / 3.0).sqrt();
    let block_g = |eta_nu: f64| 1.0 / (1.0 + (-(1.0 + 0.5 * gamma * gamma / (1.0 + gamma) - eta_nu)).exp()); // B13
    let pl = pi.powi(3) / (3.0 * alpha_s) * sigma0 * c_light / (me * me) * t.powi(8) / hc3.powi(2) * gamma.powi(6) * (-gamma).exp() * (1.0 + gamma);
    let rg_e = cv * cv * pl * block_g(eta[0]) * block_g(eta[1]); // B11
    let rg_x = 4.0 * (cv - 1.0).powi(2) * pl * block_g(0.0).powi(2) / 4.0; // B12, per species
    let fq_g = 0.5 * t * (2.0 + gamma * gamma / (1.0 + gamma)); // B17
    let rbr = 2.9988e7 * 0.5 * t.powf(4.5) * rho * rho * (xn * xn + xp * xp + 28.0 / 3.0 * xn * xp);
    let qbr = 6.5428e7 / 2.9988e7 * t * rbr;
    let r_free = [rb[0] + ree_e + rg_e + rbr, rb[1] + ree_e + rg_e + rbr, ree_x + rg_x + rbr];
    let q_free = [qb[0] + ree_e * fq_ee + rg_e * fq_g + qbr, qb[1] + ree_e * fq_ee + rg_e * fq_g + qbr, ree_x * fq_ee + rg_x * fq_g + qbr];
    let mut r_eff = [0.0; 3];
    let mut q_eff = [0.0; 3];
    for s in 0..3 {
        let n = 4.0 * pi / hc3 * t.powi(3) * fd(2, eta[s]); // B18
        let e = 4.0 * pi / hc3 * t.powi(4) * fd(3, eta[s]); // B19
        let tdiff0 = 6.0 * tau[s] * tau[s] / (c_light * kappa[s]);
        let tdiff1 = 6.0 * tau[3 + s] * tau[3 + s] / (c_light * kappa[3 + s]);
        // (with NRPyLeakage's floor of the densities, 10⁻¹⁵ cm⁻³)
        r_eff[s] = r_free[s] / (1.0 + tdiff0 * r_free[s] / n.max(1e-15)); // B22
        q_eff[s] = q_free[s] / (1.0 + tdiff1 * q_free[s] / e.max(1e-15)); // B23
    }
    (kappa, r_free, q_free, r_eff, q_eff)
}

/// The rates of [`cell_rates`] against Ruffert et al.'s formulas written out independently ([`ruffert`]) at states
/// from a cold neutron star's interior to a hot, transparent wind: equal to round-off.
#[test]
fn rates_match_the_published_formulas() {
    let p = Leakage::default().params();
    let mut worst = 0.0f64;
    let mut n = 0;
    for &rho_cgs in &[1e8, 3e10, 1e12, 2e13, 3e14, 8e14] {
        for &t in &[0.3, 1.0, 4.0, 12.0, 40.0] {
            for &ye in &[0.03, 0.1, 0.27, 0.45, 0.55] {
                for tau in [[0.0; 6], [0.2, 0.5, 1.0, 0.3, 0.8, 2.0], [30.0, 50.0, 80.0, 40.0, 70.0, 120.0]] {
                    let rho = rho_cgs / DENSITY_UNIT_CGS;
                    let c = composition(rho, t, ye);
                    let r = cell_rates(&p, rho, crate::hydro::eos::ln(t), ye, &c, &tau, false);
                    let (k, rf, qf, re, qe) = ruffert(rho_cgs, t, ye, &c, &tau, None);
                    let rel = |a: f64, b: f64| if a == b { 0.0 } else { ((a - b) / b.abs().max(1e-300)).abs() };
                    for j in 0..6 {
                        worst = worst.max(rel(r.kappa[j] / LENGTH_UNIT_CGS, k[j]));
                    }
                    for s in 0..3 {
                        for (a, b) in [(r.r_free[s], rf[s]), (r.q_free[s], qf[s]), (r.r_eff[s], re[s]), (r.q_eff[s], qe[s])] {
                            let e = rel(a, b);
                            if e > 1e-11 {
                                println!("rho {rho_cgs:e}, T {t}, Ye {ye}, tau {tau:?}, species {s}: {a:e} vs {b:e}");
                            }
                            worst = worst.max(e);
                        }
                    }
                    n += 1;
                }
            }
        }
    }
    let rho = 1e14 / DENSITY_UNIT_CGS;
    let r = cell_rates(&p, rho, crate::hydro::eos::ln(10.0), 0.1, &composition(rho, 10.0, 0.1), &[0.0; 6], false);
    println!(
        "leakage rates at {n} states against Ruffert et al. (1996) written out independently: largest relative difference {worst:.2e}; at 1e14 g/cm^3, 10 MeV, Ye 0.1 (free): R = {:.4e} {:.4e} {:.4e} /cm^3/s, Q = {:.4e} {:.4e} {:.4e} MeV/cm^3/s, kappa_0 = {:.4e} {:.4e} {:.4e} /cm",
        r.r_free[0],
        r.r_free[1],
        r.r_free[2],
        r.q_free[0],
        r.q_free[1],
        r.q_free[2],
        r.kappa[0] / LENGTH_UNIT_CGS,
        r.kappa[1] / LENGTH_UNIT_CGS,
        r.kappa[2] / LENGTH_UNIT_CGS
    );
    assert!(worst < 1e-11, "{worst:e}");
}

/// Review 4.1 (16 Dec 2026): for dilute, non-degenerate free nucleons the phase-space factors of A13–A14 must be
/// the free fractions, Y_np = 1 − Y_e and Y_pn = Y_e. Read back from [`cell_rates`]' absorption opacities (at τ = 0
/// all η_ν vanish, so κ_0(ν_e) − κ_0(ν_x) is the absorption on neutrons alone, likewise ν̄_e on protons) with the
/// composition of [`model_composition`] (μ_p relative to the neutron's mass, as the stellarcollapse tables). With
/// μ̂ in place of μ̂ − Q the ratio was 0.15 at T = 2 MeV, Y_e = 0.48.
#[test]
fn nucleon_factors_are_the_free_fractions_in_dilute_matter() {
    let p = Leakage::default().params();
    let mut worst = 0.0f64;
    for &rho_cgs in &[1e7, 1e9, 1e10] {
        for &t in &[2.0, 5.0, 10.0] {
            for &ye in &[0.1, 0.3, 0.4, 0.48] {
                let rho = rho_cgs / DENSITY_UNIT_CGS;
                let c = composition(rho, t, ye);
                // dilute: the nucleons are far from degenerate
                assert!(c[C_MU_N] / t < -5.0 && (c[C_MU_P] + Q_NP) / t < -5.0, "not dilute at {rho_cgs:e}, {t}");
                let r = cell_rates(&p, rho, crate::hydro::eos::ln(t), ye, &c, &[0.0; 6], true);
                let eta_e = c[C_MU_E] / t;
                let base = p[P_K0] * rho_cgs * t * t * p[P_CA4] * fermi_ratio(4, 2, 0.0) * p[P_KAPPA_CODE];
                let y_np = (r.kappa[0] - r.kappa[2]) / (base * block(eta_e - fermi_ratio(5, 4, 0.0)));
                let y_pn = (r.kappa[1] - r.kappa[2]) / (base * block(-eta_e - fermi_ratio(5, 4, 0.0)));
                let e = ((y_np / (1.0 - ye) - 1.0).abs()).max((y_pn / ye - 1.0).abs());
                if e > 1e-10 {
                    println!("rho {rho_cgs:e}, T {t}, Ye {ye}: Y_np/(1 - Ye) = {:.4}, Y_pn/Ye = {:.4}", y_np / (1.0 - ye), y_pn / ye);
                }
                worst = worst.max(e);
            }
        }
    }
    println!("dilute nucleons: largest relative difference of Y_np, Y_pn from 1 - Ye, Ye: {worst:.2e}");
    assert!(worst < 1e-10, "{worst:e}");
}

/// A tree of boxes (per level: points, spacing, centre) in flat space.
pub(crate) fn flat_tree(boxes: &[Vec<(usize, f64, [f64; 3])>]) -> RefinedTree {
    let mut t = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
    t.fill_from_adm(|_| FLAT);
    t
}

/// The pressure of the test table at (ρ, T) and the β-equilibrium Y_e of its cold slice (the cells' initial Y_e).
pub(crate) fn pressure(rho: f64, t: f64) -> f64 {
    let tb = leak_table();
    tb.pressure_at(rho, crate::hydro::eos::ln(t), tb.cold_ye(rho))
}

/// The optical depths of a uniform sphere (ρ = 1.6 × 10⁻⁴, about 10¹⁴ g/cm³, T = 10 MeV, radius 1.23) in a cold
/// atmosphere, from the sweeps to convergence, against the integral along straight rays, κ (R − r): ν_x's κ is
/// constant inside (η_νx = 0), so the exact depth of a cell is κ times its distance to the surface. Along a row of
/// cells next to an axis the path of least resistance is that ray: within κh/2 (the surface lies between cell
/// centres). Off the axes the city-block paths overestimate, at most by √3 (checked more than three coarse cells
/// below the surface, where the half-cell offset of the surface matters less). On two levels (a refined box across the
/// surface) the same holds within κ times the coarse spacing.
#[test]
fn optical_depth_of_a_uniform_sphere() {
    let (rho_s, t_s, radius) = (1.6e-4, 10.0, 1.23);
    let prim = move |x: [f64; 3]| -> Prim5 {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        if r < radius { [rho_s, 0.0, 0.0, 0.0, pressure(rho_s, t_s)] } else { [1e-11, 0.0, 0.0, 0.0, 0.0] }
    };
    let p = Leakage::default().params();
    let tb = leak_table();
    let ye = tb.cold_ye(rho_s);
    let kx = cell_rates(&p, rho_s, crate::hydro::eos::ln(t_s), ye, &tb.composition_at(rho_s, crate::hydro::eos::ln(t_s), ye), &[0.0; 6], true).kappa[NUX];
    for levels in [1, 2] {
        let boxes = if levels == 1 { vec![vec![(41, 0.1, [0.0; 3])]] } else { vec![vec![(41, 0.1, [0.0; 3])], vec![(25, 0.05, [0.8, 0.0, 0.0])]] };
        let mut ft = FluidTree::new(flat_tree(&boxes), FluidOptions::new(leak_eos(), 1e-10), prim, Z4cParams::default(), 0.1, true).unwrap();
        let (its, change) = ft.enable_leakage(Leakage::default()).unwrap();
        let (mut axis_err, mut worst_ratio) = (0.0f64, 0.0f64);
        let finest = ft.fluids.len() - 1;
        for (l, lv) in ft.fluids.iter().enumerate() {
            let f = &lv[0];
            for q in 0..f.u.len() {
                let c = [q / (f.nc * f.nc), (q / f.nc) % f.nc, q % f.nc];
                if !(0..3).all(|a| f.active(c[a])) || f.q[q][0] < rho_s * 0.5 {
                    continue;
                }
                let x = f.centre_of(q);
                let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                let exact_r = kx * (radius - r);
                if radius - r > 0.3 {
                    worst_ratio = worst_ratio.max(f.tau[q][NUX] / exact_r);
                }
                // the row next to the +x axis (y = z = h/2) of the finest level, its cells right of the centre
                if l == finest && (x[1] - 0.5 * f.h).abs() < 1e-9 && (x[2] - 0.5 * f.h).abs() < 1e-9 && x[0] > 0.0 {
                    let ray = kx * ((radius * radius - x[1] * x[1] - x[2] * x[2]).sqrt() - x[0]);
                    axis_err = axis_err.max((f.tau[q][NUX] - ray).abs() / (kx * 0.1));
                }
            }
        }
        println!(
            "uniform sphere (kappa_x = {:.4e} per code length, depth at the centre {:.3}), {levels} level(s): {its} sweeps (change {change:.1e}); next to the +x axis |tau - kappa (R - x)| at most {axis_err:.3} kappa h_coarse; tau/(kappa (R - r)) at most {worst_ratio:.3} (sqrt 3 = 1.732; cells deeper than 3 coarse cells)",
            kx,
            kx * radius
        );
        assert!(change < 1e-8);
        let lim = if levels == 1 { 0.5 } else { 1.0 };
        assert!(axis_err <= lim + 1e-9, "{axis_err}");
        assert!(worst_ratio < 3f64.sqrt() + 0.2, "{worst_ratio}");
    }
}

/// An optically thin gas (NRPyLeakage's test, Werneck et al. 2023 sec. IV.B, at T = 1 MeV, Y_e 0.5 and 0.005, at
/// rest in flat space; ρ = 10⁻¹¹ in code units, 6 × 10⁶ g/cm³, ten times theirs: the synthetic table starts at
/// 10⁻¹⁴ and the atmosphere's reset lies at 100 ρ_atm): the leakage's operator-split step on a box against
/// the one-zone equations dY_e/dt = R/ρ, dε/dt = Q/ρ integrated by RK4 with a 100 times smaller step; the step is
/// first order: halving Δt at least about halves the difference.
#[test]
fn an_optically_thin_gas_cools_as_the_one_zone_equations() {
    let tb = leak_table();
    let p = Leakage::default().params();
    let rho = 1e-11;
    for ye0 in [0.5, 0.005] {
        // the one-zone right-hand side at (Y_e, ε)
        let rhs = |ye: f64, eps: f64| -> (f64, f64) {
            let y = tb.y_of_eps(rho, eps, ye);
            let r = cell_rates(&p, rho, y, ye, &tb.composition_at(rho, y, ye), &[0.0; 6], false);
            (r.r_src / rho, r.q_src / rho)
        };
        let eps0 = tb.eps_at(rho, 0.0, ye0);
        let (_, q0) = rhs(ye0, eps0);
        let t_end = 0.3 * eps0 / q0.abs();
        let reference = {
            let n = 20_000;
            let dt = t_end / n as f64;
            let (mut ye, mut eps) = (ye0, eps0);
            for _ in 0..n {
                let k1 = rhs(ye, eps);
                let k2 = rhs(ye + 0.5 * dt * k1.0, eps + 0.5 * dt * k1.1);
                let k3 = rhs(ye + 0.5 * dt * k2.0, eps + 0.5 * dt * k2.1);
                let k4 = rhs(ye + dt * k3.0, eps + dt * k3.1);
                ye += dt / 6.0 * (k1.0 + 2.0 * k2.0 + 2.0 * k3.0 + k4.0);
                eps += dt / 6.0 * (k1.1 + 2.0 * k2.1 + 2.0 * k3.1 + k4.1);
            }
            (ye, eps)
        };
        let run = |steps: usize| -> (f64, f64) {
            let boxes = vec![vec![(9, 0.1, [0.0; 3])]];
            let pr = tb.pressure_at(rho, 0.0, tb.cold_ye(rho));
            let mut ft = FluidTree::new(flat_tree(&boxes), FluidOptions::new(Eos::Tabulated(crate::hydro::eos::Tabulated::new(tb, 1e-3, ye0)), 1e-14), |_| [rho, 0.0, 0.0, 0.0, pr], Z4cParams::default(), 0.1, true).unwrap();
            ft.set_ye(|_| ye0).unwrap();
            ft.enable_leakage(Leakage::default()).unwrap();
            let f = &mut ft.fluids[0][0];
            let c = f.idx(4, 4, 4);
            for f_tau in f.tau.iter_mut() {
                *f_tau = [0.0; 6];
            }
            let dt = t_end / steps as f64;
            for _ in 0..steps {
                apply_sources(f, &p, dt);
                f.update_primitives().unwrap();
            }
            (f.ye[c], tb.eps_at(rho, f.temp[c], f.ye[c]))
        };
        let (a, b) = (run(50), run(100));
        let ea = ((a.0 - reference.0).abs() / (reference.0 - ye0).abs(), (a.1 - reference.1).abs() / (reference.1 - eps0).abs());
        let eb = ((b.0 - reference.0).abs() / (reference.0 - ye0).abs(), (b.1 - reference.1).abs() / (reference.1 - eps0).abs());
        println!(
            "optically thin gas, Ye(0) = {ye0}, t = {:.4e} s: one-zone Ye {:.6} eps {:.6e} (from {eps0:.6e}); leakage step, 50 steps: errors (of the change) Ye {:.2e} eps {:.2e}; 100 steps: {:.2e} {:.2e}",
            t_end * TIME_UNIT_CGS,
            reference.0,
            reference.1,
            ea.0,
            ea.1,
            eb.0,
            eb.1
        );
        assert!(eb.1 < 0.02 && ea.1 / eb.1 > 1.6, "energy: {ea:?} {eb:?}");
        assert!(eb.0 < 0.02 && ea.0 / eb.0 > 1.6, "Ye: {ea:?} {eb:?}");
    }
}

/// A hot sphere at rest (ρ = 1.6 × 10⁻⁴ (1 − (r/0.6)²) above the atmosphere, T = 8 MeV, Y_e in β-equilibrium of the
/// composition at each cell's ρ and T) in flat space, Cowling, on one level (h = 0.1) or two (a box of h = 0.05 at
/// (0.2, 0, 0) across the surface).
pub(super) fn hot_sphere(levels: usize, leakage: Option<Leakage>) -> FluidTree {
    let prim = |x: [f64; 3]| -> Prim5 {
        let r2 = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) / 0.36;
        let rho = 1.6e-4 * (1.0 - r2);
        if rho > 1.6e-6 { [rho, 0.0, 0.0, 0.0, pressure(rho, 8.0)] } else { [1e-11, 0.0, 0.0, 0.0, 0.0] }
    };
    let boxes = if levels == 1 { vec![vec![(33, 0.1, [0.0; 3])]] } else { vec![vec![(33, 0.1, [0.0; 3])], vec![(25, 0.05, [0.2, 0.0, 0.0])]] };
    let mut ft = FluidTree::new(flat_tree(&boxes), FluidOptions::new(leak_eos(), 1e-10), prim, Z4cParams::default(), 0.1, true).unwrap();
    ft.set_ye_with(|_, rho, lt| model_beta_ye(rho, lt.exp())).unwrap();
    if let Some(lk) = leakage {
        ft.enable_leakage(lk).unwrap();
    }
    ft
}

/// Zero rates: with the leakage switched on but every process off, a hot sphere on two levels evolves exactly as
/// without neutrinos (every value computationally equivalent, identical to the last bit: the leakage's machinery, ghost
/// and restricted optical depths, sweeps, sources, leaves the fluid and its refluxing alone; ∫ D Y_e changes by the
/// atmosphere's resets at the expanding surface, as without neutrinos).
#[test]
fn zero_rates_give_the_run_without_neutrinos() {
    let off = Leakage { beta: false, pair: false, plasmon: false, bremsstrahlung: false, ..Default::default() };
    let (mut a, mut b) = (hot_sphere(2, Some(off)), hot_sphere(2, None));
    let y0 = a.total_ye();
    for _ in 0..6 {
        a.step(0.025).unwrap();
        b.step(0.025).unwrap();
    }
    let mut diff = 0;
    let mut total = 0;
    for (fa, fb) in a.fluids.iter().flatten().zip(b.fluids.iter().flatten()) {
        for (x, y) in fa.u.iter().flatten().chain(&fa.dye).chain(&fa.temp).zip(fb.u.iter().flatten().chain(&fb.dye).chain(&fb.temp)) {
            total += 1;
            diff += (x.to_bits() != y.to_bits()) as usize;
        }
    }
    let drift = (a.total_ye() / y0 - 1.0).abs();
    println!("zero rates, hot sphere on two levels, 6 coarse steps: {diff} of {total} values differ from the run without neutrinos; integral of D Ye changed by {drift:.1e}");
    assert_eq!(diff, 0);
}

/// The matter's budget: on two levels (flat space, Cowling) the energy ∫ τ d³x and the lepton number ∫ D Y_e d³x
/// the hot sphere loses equal what the luminosities say the neutrinos carry, ∫ L dt and m_u ∫ (N_ν̄e − N_νe) dt
/// (trapezoidal in the coarse steps; L, N from [`FluidTree::luminosities`] in erg/s and 1/s, converted to code
/// units), to the accuracy of the time integration: first order (the difference falls by half and more when the
/// step is halved).
#[test]
fn energy_and_lepton_number_lost_equal_what_the_neutrinos_carry() {
    lost_equals_carried(Leakage::default());
}

pub(super) fn lost_equals_carried(lk: Leakage) {
    let l3 = LENGTH_UNIT_CGS * LENGTH_UNIT_CGS * LENGTH_UNIT_CGS;
    let e_code = TIME_UNIT_CGS / (DENSITY_UNIT_CGS * C_CGS * C_CGS * l3);
    let n_code = M_U_CGS * TIME_UNIT_CGS / (DENSITY_UNIT_CGS * l3);
    let rates = |ft: &mut FluidTree| {
        let l = ft.luminosities(false);
        ((l[0] + l[1] + l[2]) * e_code, (l[4] - l[3]) * n_code)
    };
    let t_end = 0.2;
    // the changes without neutrinos (the atmosphere's resets at the expanding surface), subtracted
    let base = |steps: usize| {
        let mut ft = hot_sphere(2, None);
        let (e0, y0) = (ft.total(4), ft.total_ye());
        for _ in 0..steps {
            ft.step(t_end / steps as f64).unwrap();
        }
        (e0 - ft.total(4), ft.total_ye() - y0)
    };
    let run = |steps: usize| {
        let (be, by) = base(steps);
        let mut ft = hot_sphere(2, Some(lk));
        let (e0, y0) = (ft.total(4), ft.total_ye());
        let dt = t_end / steps as f64;
        let (mut ie, mut iy) = (0.0, 0.0);
        let mut prev = rates(&mut ft);
        for _ in 0..steps {
            ft.step(dt).unwrap();
            let now = rates(&mut ft);
            ie += 0.5 * dt * (prev.0 + now.0);
            iy += 0.5 * dt * (prev.1 + now.1);
            prev = now;
        }
        let (de, dy) = (e0 - ft.total(4) - be, ft.total_ye() - y0 - by);
        let l = ft.luminosities(false);
        println!(
            "hot sphere on two levels to t = {t_end}, {steps} coarse steps: energy lost (less the run without neutrinos' {be:.2e}) {de:.6e}, by the luminosities {ie:.6e} (relative difference {:.2e}); lepton number change (less {by:.2e}) {dy:.6e}, by the number luminosities {iy:.6e} ({:.2e}); at the end L = {:.3e} {:.3e} {:.3e} erg/s, mean energies {:.2} {:.2} {:.2} MeV",
            (de / ie - 1.0).abs(),
            (dy / iy - 1.0).abs(),
            l[0],
            l[1],
            l[2],
            l[0] / l[3] / MEV_ERG,
            l[1] / l[4] / MEV_ERG,
            l[2] / l[5] / MEV_ERG
        );
        ((de / ie - 1.0).abs(), (dy / iy - 1.0).abs(), de)
    };
    let (a, b) = (run(8), run(16));
    assert!(a.2 > 0.0);
    // first order in the step (operator split, trapezoidal sampling of the luminosities at the coarse steps)
    assert!(b.0 < 0.7 * a.0 && b.1 < 0.7 * a.1, "{a:?} {b:?}");
    assert!(b.0 < 0.06 && b.1 < 0.08, "{b:?}");
}

/// With a real table (`NR_EOS_TABLE=/path/LS220_….h5 cargo test --release -p numerical-relativity --lib
/// leakage_with_a_real_table -- --ignored --nocapture`): a hot neutron star, the 1.5 M_sun TOV star of the table's
/// cold slice (8 × 10¹⁴ g/cm³) heated to T = 10 MeV (Y_e of the cold slice) above 10¹⁰ g/cm³, on one level (h = 0.6)
/// and on two (h = 0.6, 0.3). These grids do not resolve the layer that the neutrinos leave, about 0.15 thick: the luminosities
/// are far below their limit for zero spacing (ν_e at h = 0.6: 13 % of it) and those of the two grids need not agree. That they converge is
/// `star_tests`' matter (`verification/neutrino-leakage-convergence/`). Checks, of what a coarse grid can show: the interior is opaque
/// (τ_νe > 10 at the centre); the mean energies lie between 2T and 4T (thermal neutrinos of small degeneracy have
/// ⟨E⟩ = T F₃/F₂ ≈ 3.15 T); and the coarse cells outside the fine box, where the star sticks out of it, emit the same on both grids
/// (its cold surface is bound, with τ < 0, and must survive the averaging of the fine level).
#[test]
#[ignore = "needs a stellarcollapse.org table: NR_EOS_TABLE=path"]
fn leakage_with_a_real_table() {
    let Ok(path) = std::env::var("NR_EOS_TABLE") else { return };
    let t = crate::hydro::eos::tabulated::load(std::path::Path::new(&path), 0.01).unwrap();
    let eos = Eos::Tabulated(crate::hydro::eos::Tabulated::new(t, 0.01, -1.0));
    let tov = crate::hydro::fluid3d::Tov::solve_eos(&eos, 0.0, 8e14 / DENSITY_UNIT_CGS);
    let p = Leakage::default().params();
    // the rates at a few states of the table (for the record)
    for (rho_cgs, temp) in [(1e12, 5.0), (1e13, 8.0), (1e14, 10.0), (5e14, 20.0)] {
        let rho = rho_cgs / DENSITY_UNIT_CGS;
        let ye = t.cold_ye(rho);
        let y = crate::hydro::eos::ln(temp);
        let c = t.composition_at(rho, y, ye);
        let r = cell_rates(&p, rho, y, ye, &c, &[0.0; 6], false);
        println!(
            "LS220 at {rho_cgs:.0e} g/cm^3, {temp} MeV, Ye {ye:.4}: mu_e {:.3} mu_p {:.3} mu_n {:.3} MeV, Xn {:.3} Xp {:.3}; free Q = {:.3e} {:.3e} {:.3e} MeV/cm^3/s, kappa_1 = {:.3e} {:.3e} {:.3e} /cm",
            c[0],
            c[1],
            c[2],
            c[3],
            c[4],
            r.q_free[0],
            r.q_free[1],
            r.q_free[2],
            r.kappa[3] / LENGTH_UNIT_CGS,
            r.kappa[4] / LENGTH_UNIT_CGS,
            r.kappa[5] / LENGTH_UNIT_CGS
        );
    }
    let (mut lums, mut outside) = (Vec::new(), Vec::new());
    for levels in [1, 2] {
        let boxes = if levels == 1 { vec![vec![(41, 0.6, [0.0; 3])]] } else { vec![vec![(41, 0.6, [0.0; 3])], vec![(41, 0.3, [0.0; 3])]] };
        let mut tree = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
        tree.fill_from_adm(|x| tov.at(x).0);
        let mut ft = FluidTree::new(tree, FluidOptions::new(eos, 1e-10), |x| tov.at(x).1, Z4cParams::default(), 0.1, true).unwrap();
        let hot = crate::hydro::eos::ln(10.0);
        for f in ft.fluids.iter_mut().flatten() {
            for q in 0..f.u.len() {
                if f.q[q][0] > 1e10 / DENSITY_UNIT_CGS {
                    f.temp[q] = hot;
                }
            }
        }
        ft.set_ye_with(|_, rho, _| t.cold_ye(rho)).unwrap();
        let t0 = std::time::Instant::now();
        let (its, change) = ft.enable_leakage(Leakage::default()).unwrap();
        let l = ft.luminosities(false);
        let fin = ft.fluids.last().unwrap();
        let c = fin[0].cell_at([1e-3; 3]).unwrap();
        let tau_c = fin[0].tau[c];
        println!(
            "LS220 hot star (M = {:.3}), {levels} level(s): {its} sweeps ({:.1} s, change {change:.1e}); tau at the centre {:.1} {:.1} {:.1} (number); L = {:.3e} {:.3e} {:.3e} erg/s (nu_x: four species), mean energies {:.2} {:.2} {:.2} MeV",
            tov.mass,
            t0.elapsed().as_secs_f64(),
            tau_c[0],
            tau_c[1],
            tau_c[2],
            l[0],
            l[1],
            l[2],
            l[0] / l[3] / MEV_ERG,
            l[1] / l[4] / MEV_ERG,
            l[2] / l[5] / MEV_ERG
        );
        assert!(tau_c[0] > 10.0);
        lums.push(l);
        let em: Vec<_> = ft.fluids.iter().map(|lv| emission(&lv[0], &p)).collect();
        outside.push([0, 1, 2].map(|k| {
            ft.composite_sum_at(|l, i, q, vol| {
                let far = ft.fluids[l][i].centre_of(q).iter().any(|x| x.abs() > 5.5);
                if far { em[l][q][k] * vol } else { 0.0 }
            })
        }));
        println!("  outside the fine box: L = {:.5e} {:.5e} {:.5e} erg/s", outside.last().unwrap()[0], outside.last().unwrap()[1], outside.last().unwrap()[2]);
        // the same star with both nucleons' final states blocked, for the record
        ft.enable_leakage(Leakage { both_nucleons: true, ..Default::default() }).unwrap();
        let b = ft.luminosities(false);
        println!("  both nucleons blocked, over the above: L {:.4} {:.4} {:.4}, number {:.4} {:.4} {:.4}; net lepton number carried off (N_nue - N_anue) {:.4e} -> {:.4e} 1/s", b[0] / l[0], b[1] / l[1], b[2] / l[2], b[3] / l[3], b[4] / l[4], b[5] / l[5], l[3] - l[4], b[3] - b[4]);
    }
    for k in 0..3 {
        assert!(outside[0][k] > 0.3 * lums[0][k] && (outside[1][k] / outside[0][k] - 1.0).abs() < 1e-5, "species {k}, outside the fine box: {} vs {}", outside[0][k], outside[1][k]);
    }
    for l in &lums {
        for k in 0..3 {
            let e = l[k] / l[3 + k] / MEV_ERG;
            assert!((20.0..40.0).contains(&e), "species {k}: mean energy {e} MeV");
        }
    }
}
