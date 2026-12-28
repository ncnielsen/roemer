//! Where the magnetic energy of the isolated magnetised star goes (verification/frontier-bns/results/emag_diagnosis): the
//! star of `runs/emag_star_coarse.toml` on one level on its fixed spacetime (Cowling), with the energy budget of the
//! field measured in the run. On a static metric with zero shift the induction equation gives, with
//! E_α = ½ ∫ α √γ B² d³x, J̃^i = ε^{ijk} ∂_j(α B_k) and E = −v × B,
//!
//!   dE_α/dt = ∫ α √γ ε_{ijk} J̃^i v^j B^k d³x = −(the work of the Lorentz force on the fluid),
//!
//! so the integral of the right-hand side over the run is (minus) the energy the field gave to the fluid, and what is
//! left of the change of E_α is the scheme's dissipation. Not a test of a tolerance: ignored, run by hand with
//!
//!   EMD_TABLE=….h5 EMD_H=0.25 EMD_B=1 EMD_T=200 cargo test --release -p roemer-core emag_diagnosis -- --ignored --nocapture
//!
//! EMD_PCUT and EMD_NS are the field's P_cut/P_c and n_s (0.4, 2); EMD_B multiplies the field (1: E_mag = 6.995e-6), EMD_HW is the box's half-width (default 8.5), EMD_EVERY the output's interval,
//! EMD_EXTRA further lines of `[fluid]`, EMD_REC another reconstruction.

use crate::hydro::fluid_cells::CellFluid;
use super::*;
use crate::hydro::fluid3d::lower;

fn env(k: &str, d: f64) -> f64 {
    std::env::var(k).ok().map_or(d, |v| v.parse().unwrap())
}

/// (E_α, the rate of work P = ∫ α √γ ε_{ijk} J̃^i v^j B^k, kinetic energy of the meridional and of the azimuthal motion,
/// the largest |v| where ρ > 10⁻⁵)
fn budget(f: &CellFluid) -> [f64; 5] {
    let nc = f.nc;
    let id = |c: [usize; 3]| (c[0] * nc + c[1]) * nc + c[2];
    // α B_k
    let ab: Vec<[f64; 3]> = (0..f.q.len())
        .map(|p| {
            let m = f.metric_at(p);
            lower(&m.g, f.bc[p]).map(|x| m.alpha * x)
        })
        .collect();
    let vol = f.h.powi(3);
    let mut o = [0.0f64; 5];
    for p in 0..f.q.len() {
        let c = [p / (nc * nc), (p / nc) % nc, p % nc];
        if !c.iter().all(|&x| f.active(x)) {
            continue;
        }
        let m = f.metric_at(p);
        let d = |a: usize, k: usize| {
            let (mut u, mut l) = (c, c);
            u[a] += 1;
            l[a] -= 1;
            (ab[id(u)][k] - ab[id(l)][k]) / (2.0 * f.h)
        };
        let j = [d(1, 2) - d(2, 1), d(2, 0) - d(0, 2), d(0, 1) - d(1, 0)];
        let b = f.bc[p];
        let v = [f.q[p][1], f.q[p][2], f.q[p][3]];
        let vxb = [v[1] * b[2] - v[2] * b[1], v[2] * b[0] - v[0] * b[2], v[0] * b[1] - v[1] * b[0]];
        o[0] += 0.5 * vol * m.sqrtg * (0..3).map(|i| ab[p][i] * b[i]).sum::<f64>();
        o[1] += vol * m.alpha * m.sqrtg * (0..3).map(|i| j[i] * vxb[i]).sum::<f64>();
        let vl = lower(&m.g, v);
        let v2: f64 = (0..3).map(|i| v[i] * vl[i]).sum();
        let x = f.centre_of(p);
        let w = (x[0] * x[0] + x[1] * x[1]).sqrt().max(1e-12);
        // conformally flat metric: v_φ² = ψ⁴ (v·φ̂)²
        let vp2 = m.g[0] * ((v[1] * x[0] - v[0] * x[1]) / w).powi(2);
        let (y, t) = f.ye_at(p);
        let h = f.eos.enthalpy_t(f.q[p][0], f.q[p][4], y, t);
        let half = 0.5 * vol * m.alpha * m.sqrtg * f.q[p][0] * h;
        o[2] += half * (v2 - vp2);
        o[3] += half * vp2;
        if f.q[p][0] > 1e-5 {
            o[4] = o[4].max(v2.sqrt());
        }
    }
    o
}

#[test]
#[ignore = "an experiment of hours, run by hand"]
fn emag_diagnosis() {
    let (h, bf, t_end, hw, every) = (env("EMD_H", 0.25), env("EMD_B", 1.0), env("EMD_T", 8.0), env("EMD_HW", 8.5), env("EMD_EVERY", 1.0));
    let n = 2 * (hw / h).round() as usize + 1;
    let rec = std::env::var("EMD_REC").unwrap_or("ppm".into());
    let extra = std::env::var("EMD_EXTRA").unwrap_or_default();
    let text = format!(
        "format = 4\n\
         defaults = \"0.16\"\n\
         system = \"fluid\"\n\
         [grid]\n\
         spacing = {h}\n\
         points = {n}\n\
         [initial_data]\n\
         kind = \"tov\"\n\
         rho_c = 1.173917e-3\n\
         [evolution]\n\
         t_end = {t_end}\n\
         cowling = true\n\
         [fluid]\n\
         reconstruction = \"{rec}\"\n\
         riemann = \"hlle\"\n\
         {extra}\n\
         [fluid.eos]\n\
         kind = \"tabulated\"\n\
         table = \"{}\"\n\
         cold_temperature_mev = 0.01\n\
         atm_temperature_mev = 0.01\n\
         [fluid.atmosphere]\n\
         rho_atm = 9.99e-14\n\
         profile = {{ r0 = 50.11, power = 6.0 }}\n\
         rho_floor = \"table\"\n\
         temperature_power = 0.4\n\
         [fluid.magnetic]\n\
         e_mag = {:e}\n\
         p_cut = {}\n\
         n_s = {}\n\
         xi = 0.1875\n",
        6.995e-6 * bf * bf,
        env("EMD_NS", 2.0),
        env("EMD_PCUT", 0.4),
        std::env::var("EMD_TABLE").expect("EMD_TABLE")
    );
    let rf = crate::run::runfile::parse(&text).unwrap();
    let mut ft = build_fluid_tree_with(&rf, None).unwrap();
    let dt = rf.evolution.courant * h;
    let per = (every / dt).round() as usize;
    println!("# h {h} points {n} B x{bf} rec {rec} dt {dt} extra {extra}");
    println!("t,E_mag,B_max,E_alpha,work,E_kin_mer,E_kin_phi,v_max,rho_c");
    {
        // the field region (P > P_cut): its isotropic equatorial radius, and the mean Alfvén speed there,
        // v_A² = ∫ α √γ b² / ∫ α √γ (ρh + b²)
        let f = &ft.fluids[0][0];
        let pc = f.q[f.cell_at([0.0; 3]).unwrap()][4];
        let (mut r, mut sb, mut sr) = (0.0f64, 0.0, 0.0);
        for p in 0..f.q.len() {
            if f.q[p][4] > env("EMD_PCUT", 0.4) * pc {
                let m = f.metric_at(p);
                let x = f.centre_of(p);
                r = r.max((x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt());
                let bl = lower(&m.g, f.bc[p]);
                let b2: f64 = (0..3).map(|i| f.bc[p][i] * bl[i]).sum();
                let (y, t) = f.ye_at(p);
                let w = m.alpha * m.sqrtg;
                sb += w * b2;
                sr += w * (f.q[p][0] * f.eos.enthalpy_t(f.q[p][0], f.q[p][4], y, t) + b2);
            }
        }
        let m = f.metric_at(f.cell_at([0.0; 3]).unwrap());
        println!("# field region: isotropic radius {r:.3}; mean v_A = {:.5}; centre: alpha {:.4}, psi^2 {:.4}, rho h {:.5e}", (sb / sr).sqrt(), m.alpha, m.g[0].sqrt(), f.q[f.cell_at([0.0; 3]).unwrap()][0] * f.eos.enthalpy_t(f.q[f.cell_at([0.0; 3]).unwrap()][0], pc, f.ye_at(f.cell_at([0.0; 3]).unwrap()).0, f.ye_at(f.cell_at([0.0; 3]).unwrap()).1));
    }
    // ∫ P dt by the trapezoidal rule at every step
    let b0 = budget(&ft.fluids[0][0]);
    let (mut last, mut work, mut step) = (b0[1], 0.0, 0usize);
    loop {
        let b = budget(&ft.fluids[0][0]);
        if step > 0 {
            work += 0.5 * dt * (last + b[1]);
        }
        last = b[1];
        if step % per == 0 {
            let (e, _, _, bm) = ft.magnetic_diagnostics();
            println!("{:.4},{e:.9e},{bm:.6e},{:.9e},{work:.6e},{:.5e},{:.5e},{:.4e},{:.8e}", step as f64 * dt, b[0], b[2], b[3], b[4], ft.density_at([0.0; 3]));
        }
        if step as f64 * dt >= t_end - 1e-9 {
            break;
        }
        ft.step(dt).unwrap();
        step += 1;
    }
}
