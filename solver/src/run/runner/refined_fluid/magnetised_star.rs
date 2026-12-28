//! The isolated magnetised star's energy budget (verification/frontier-bns/results/magnetised_star, whose PLAN.md was
//! written before the runs): what takes the star's magnetic energy, and does the numerical part converge?
//!
//! **The budget.** As in [`super::emag_diagnosis`], on a static metric without shift E_α = ½ ∫ α √γ B² d³x changes only
//! by the work of the Lorentz force, dE_α/dt = −∫ α v·(J × B); the rest of its change is the scheme's. Here the
//! integrals run over the composite grid, so the budget can also be taken on refined levels with a live spacetime
//! (where it holds up to the metric's own small changes).
//!
//! **A star in equilibrium with its field** ([`Balanced`]), for which the continuum loss is zero. On the fixed
//! spherical metric ds² = −α² dt² + ψ⁴ (dr² + r² dΩ²) of a barotropic TOV star an axisymmetric field with
//! A_φ = a(r) sin²θ and α B_φ = λ A_φ (a twisted torus: the classical solution of Prendergast 1956, ApJ 123, 498, on
//! this metric) has a Lorentz force ρh k ∇A_φ, a gradient per enthalpy, if
//!
//!   −(α a′/ψ²)′ + 2 α a/(ψ² r²) = λ² ψ² a/α + k α ρh ψ⁶ r².
//!
//! a and a′ vanish at a radius R_c inside the star for the eigenvalue λ, so there is no field outside R_c and B is
//! continuous there with a kink (the same smoothness as A_φ ∝ max(P − P_cut, 0)²). The first integral of the Euler
//! equation, H + ln α − k A_φ = const with dH = dp/(ρh), is met by giving each point the fluid of the unmagnetised star
//! at the radius where ln α is lower by k A_φ. What is left out, the change of ρh in the equation for a, is of the
//! relative order B²/2p.
//!
//! The experiment (`magnetised_star`) is ignored and run by hand; its settings are environment variables (see [`Case`]).
//! The field's equilibrium has a test of its own, which runs with the others.

use crate::hydro::fluid_cells::CellFluid;
use super::*;
use crate::hydro::fluid3d::lower;
use rayon::prelude::*;
use std::io::{Read, Write};

fn env(k: &str, d: f64) -> f64 {
    std::env::var(k).ok().map_or(d, |v| v.parse().unwrap())
}

fn env_s(k: &str, d: &str) -> String {
    std::env::var(k).unwrap_or(d.into())
}

/// The twisted-torus field in equilibrium with a TOV star on the star's fixed metric, amplitude 1 (k = 1).
pub(super) struct Balanced {
    pub r_c: f64,
    pub lambda: f64,
    dr: f64,
    /// s = a/r² on the uniform radii i·dr up to R_c.
    s: Vec<f64>,
    /// α and ψ² there.
    alpha: Vec<f64>,
    psi2: Vec<f64>,
}

/// α, ψ² and ρh at isotropic radius r.
fn tov_state(tov: &Tov, r: f64) -> (f64, f64, f64) {
    let ((g, _, alpha, _), q) = tov.at([r, 0.0, 0.0]);
    (alpha, g[0].sqrt(), if q[0] > 0.0 { tov.energy_density(q[0], q[4]) + q[4] } else { 0.0 })
}

impl Balanced {
    /// The solution with the lowest eigenvalue λ for the confining radius `r_c`, on `n` steps (RK4).
    pub fn solve(tov: &Tov, r_c: f64, n: usize) -> Result<Self, String> {
        let dr = r_c / n as f64;
        // the background at the steps and half steps
        let bg: Vec<(f64, f64, f64)> = (0..=2 * n).into_par_iter().map(|i| tov_state(tov, 0.5 * dr * i as f64)).collect();
        // (a, y = α a′/ψ²) for the source strength k; a = r² near the centre for the homogeneous solution
        let integrate = |lambda: f64, k: f64, a2: f64| -> Vec<[f64; 2]> {
            let f = |i: usize, u: [f64; 2]| -> [f64; 2] {
                let r = 0.5 * dr * i as f64;
                let (al, p2, rh) = bg[i];
                [p2 * u[1] / al, 2.0 * al * u[0] / (p2 * r * r) - lambda * lambda * p2 * u[0] / al - k * al * rh * p2.powi(3) * r * r]
            };
            let mut out = vec![[0.0; 2]; n + 1];
            // the first step from the series: a = a2 r² + O(r⁴), y = 2 α a2 r/ψ²
            out[1] = [a2 * dr * dr, 2.0 * bg[2].0 * a2 * dr / bg[2].1];
            for i in 1..n {
                let u = out[i];
                let ad = |u: [f64; 2], k: [f64; 2], c: f64| [u[0] + c * k[0], u[1] + c * k[1]];
                let k1 = f(2 * i, u);
                let k2 = f(2 * i + 1, ad(u, k1, 0.5 * dr));
                let k3 = f(2 * i + 1, ad(u, k2, 0.5 * dr));
                let k4 = f(2 * i + 2, ad(u, k3, dr));
                out[i + 1] = std::array::from_fn(|v| u[v] + dr / 6.0 * (k1[v] + 2.0 * k2[v] + 2.0 * k3[v] + k4[v]));
            }
            out
        };
        // a = c a_h + a_p with a(R_c) = a′(R_c) = 0: the determinant vanishes at the eigenvalue
        let det = |lambda: f64| -> f64 {
            let (h, p) = (integrate(lambda, 0.0, 1.0)[n], integrate(lambda, 1.0, 0.0)[n]);
            h[0] * p[1] - p[0] * h[1]
        };
        let (mut lo, step) = (0.5 / r_c, 0.1 / r_c);
        let mut dlo = det(lo);
        let mut hi = lo;
        let mut dhi = dlo;
        while dlo * dhi > 0.0 {
            (lo, dlo) = (hi, dhi);
            hi += step;
            if hi * r_c > 15.0 {
                return Err(format!("no twisted-torus eigenvalue below λ R_c = 15 for R_c = {r_c}"));
            }
            dhi = det(hi);
        }
        for _ in 0..100 {
            let mid = 0.5 * (lo + hi);
            if det(mid) * dlo > 0.0 { lo = mid } else { hi = mid }
        }
        let lambda = 0.5 * (lo + hi);
        let (h, p) = (integrate(lambda, 0.0, 1.0), integrate(lambda, 1.0, 0.0));
        let c = if h[n][0].abs() * r_c > h[n][1].abs() * 1e-3 { -p[n][0] / h[n][0] } else { -p[n][1] / h[n][1] };
        let mut s: Vec<f64> = (0..=n).map(|i| (c * h[i][0] + p[i][0]) / (dr * i as f64).powi(2)).collect();
        s[0] = s[1];
        Ok(Self { r_c, lambda, dr, s, alpha: (0..=n).map(|i| bg[2 * i].0).collect(), psi2: (0..=n).map(|i| bg[2 * i].1).collect() })
    }

    /// (a/r², λ ψ² a/(α r²)) at radius r, linear between the steps.
    fn at(&self, r: f64) -> (f64, f64) {
        if r >= self.r_c {
            return (0.0, 0.0);
        }
        let i = ((r / self.dr) as usize).min(self.s.len() - 2);
        let w = r / self.dr - i as f64;
        let l = |a: &[f64]| a[i] + w * (a[i + 1] - a[i]);
        let s = l(&self.s);
        (s, self.lambda * l(&self.psi2) * s / l(&self.alpha))
    }

    /// The vector potential: A_φ = a sin²θ and A_r = λ ψ² a cos θ/α, whose curl is the azimuthal field.
    pub fn potential(&self, x: [f64; 3]) -> [f64; 3] {
        let (s, t) = self.at((x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt());
        [-s * x[1] + t * x[2] * x[0], s * x[0] + t * x[2] * x[1], t * x[2] * x[2]]
    }

    /// A_φ = a sin²θ.
    pub fn a_phi(&self, x: [f64; 3]) -> f64 {
        self.at((x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()).0 * (x[0] * x[0] + x[1] * x[1])
    }
}

/// Lay `amp` times the balanced field on the star of `ft` and give the cells the fluid that balances it.
fn lay_balanced(ft: &mut FluidTree, tov: &Tov, b: &Balanced, params: crate::hydro::mhd::MhdParams, amp: f64) -> Result<(), String> {
    ft.enable_mhd(params, |x, _| b.potential(x).map(|a| amp * a))?;
    // ln α of the star on a uniform radial table (monotonic)
    let n = 40000;
    let rs = tov.radius_isotropic;
    let nu: Vec<f64> = (0..=n).into_par_iter().map(|i| tov_state(tov, rs * i as f64 / n as f64).0.ln()).collect();
    for f in ft.fluids.iter_mut().flatten() {
        let new: Vec<Option<([f64; 5], f64, f64)>> = (0..f.q.len())
            .into_par_iter()
            .map(|p| {
                let x = f.centre_of(p);
                let d = amp * amp * b.a_phi(x);
                if d == 0.0 {
                    return None;
                }
                let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                let target = tov_state(tov, r).0.ln() - d;
                let i = nu.partition_point(|&v| v < target);
                let r1 = if i == 0 { 0.0 } else { rs / n as f64 * ((i - 1) as f64 + (target - nu[i - 1]) / (nu[i] - nu[i - 1])) };
                let q = tov.at([r1, 0.0, 0.0]).1;
                let ye = if let Eos::Tabulated(t) = &f.eos { t.table.cold_ye(q[0]) } else { 0.0 };
                Some((q, ye, f.eos.lt_of_p(q[0], q[4], ye)))
            })
            .collect();
        for (p, v) in new.into_iter().enumerate() {
            let Some((q, ye, lt)) = v else { continue };
            f.q[p] = q;
            f.u[p] = f.val().with_state(ye, lt, ye, lt).to_cons(f.metric_at(p), &q);
            if !f.ye.is_empty() {
                f.ye[p] = ye;
                f.temp[p] = lt;
                f.dye[p] = f.u[p][0] * ye;
            }
        }
        f.recompute_conserved();
    }
    Ok(())
}

/// The columns of [`budget`] in the output.
const COLUMNS: &str = "E_alpha,E_alpha_tor,E_alpha_outside,E_kin_mer,E_kin_phi,v_max";

/// (E_α, its azimuthal part, its part outside the star's radius `rs`, kinetic energy of the meridional and of the
/// azimuthal motion, the rate P = ∫ α √γ ε_{ijk} J̃^i v^j B^k with J̃^i = ε^{ijk} ∂_j(α B_k)/√γ, the largest |v| where
/// ρ > 10⁻⁵) over the composite grid.
fn budget(ft: &FluidTree, rs: f64) -> [f64; 7] {
    let mut o = [0.0f64; 7];
    for l in 0..ft.fluids.len() {
        for i in 0..ft.fluids[l].len() {
            let f = &ft.fluids[l][i];
            let mask = ft.composite_mask(l, i);
            let nc = f.nc;
            let id = |c: [usize; 3]| (c[0] * nc + c[1]) * nc + c[2];
            let ab: Vec<[f64; 3]> = (0..f.q.len()).into_par_iter().map(|p| lower(&f.metric_at(p).g, f.bc[p]).map(|x| f.metric_at(p).alpha * x)).collect();
            let vol = f.h.powi(3);
            // summed in index order: the same numbers for any number of threads
            let cells: Vec<[f64; 7]> = (0..f.q.len())
                .into_par_iter()
                .map(|p| {
                    let c = [p / (nc * nc), (p / nc) % nc, p % nc];
                    if !c.iter().all(|&x| f.active(x)) || !(mask.is_empty() || mask[p]) {
                        return [0.0; 7];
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
                    let x = f.centre_of(p);
                    let w = (x[0] * x[0] + x[1] * x[1]).sqrt().max(1e-12);
                    // conformally flat metric: v_φ² = ψ⁴ (v·φ̂)²
                    let hat = |u: [f64; 3]| m.g[0] * ((u[1] * x[0] - u[0] * x[1]) / w).powi(2);
                    let e = 0.5 * vol * m.sqrtg * (0..3).map(|i| ab[p][i] * b[i]).sum::<f64>();
                    let vl = lower(&m.g, v);
                    let v2: f64 = (0..3).map(|i| v[i] * vl[i]).sum();
                    let (y, t) = f.ye_at(p);
                    let half = 0.5 * vol * m.alpha * m.sqrtg * f.q[p][0] * f.eos.enthalpy_t(f.q[p][0], f.q[p][4], y, t);
                    [
                        e,
                        0.5 * vol * m.alpha * m.sqrtg * hat(b),
                        if x[2] * x[2] + w * w > rs * rs { e } else { 0.0 },
                        half * (v2 - hat(v)),
                        half * hat(v),
                        vol * m.alpha * m.sqrtg * (0..3).map(|i| j[i] * vxb[i]).sum::<f64>(),
                        if f.q[p][0] > 1e-5 { v2.sqrt() } else { 0.0 },
                    ]
                })
                .collect();
            for c in cells {
                for k in 0..6 {
                    o[k] += c[k];
                }
                o[6] = o[6].max(c[6]);
            }
        }
    }
    o
}

/// One RK3 step of the magnetic state alone, the fluid held as it is (one level): with the fluid at rest the continuum
/// solution is static, so every change is the scheme's diffusion at the scheme's own wave speeds.
fn frozen_step(f: &mut CellFluid, dt: f64) {
    let m0 = f.mag.clone();
    let (nc, g) = (f.nc, f.ghost());
    for (a, b) in [(0.0, 1.0), (0.75, 0.25), (1.0 / 3.0, 2.0 / 3.0)] {
        let bt = f.face_fields();
        f.refresh_fields();
        let k = f.block().rates(&f.val(), &f.q, &f.bc, &bt, &f.u, &f.mag, &f.ye, &f.temp, dt / f.h).1;
        for i in 0..m0.len() {
            f.mag[i] = a * m0[i] + b * (f.mag[i] + dt * k[i]);
        }
        if let Some(o) = f.mhd.map(|m| m.outer).filter(|&o| o != crate::hydro::mhd::OuterPotential::Fixed) {
            crate::hydro::fluid_tree::extrapolate_mag(&mut f.mag, nc, g, o == crate::hydro::mhd::OuterPotential::Gradient);
        }
    }
    f.refresh_fields();
}

/// The arrays of the state, for checkpoints.
fn state(ft: &mut FluidTree, cowling: bool) -> Vec<&mut [f64]> {
    let mut o: Vec<&mut [f64]> = Vec::new();
    for f in ft.fluids.iter_mut().flatten() {
        o.push(f.u.as_flattened_mut());
        o.push(f.q.as_flattened_mut());
        o.push(f.bc.as_flattened_mut());
        o.extend([&mut f.mag[..], &mut f.dye[..], &mut f.ye[..], &mut f.temp[..]]);
    }
    if !cowling {
        for n in ft.tree.levels.iter_mut().flatten() {
            o.push(n.grid.raw_mut());
        }
    }
    o
}

/// The experiment. EMS_TABLE: the EOS table; EMS_H: the finest spacing; EMS_HW: the finest box's half-width; EMS_T,
/// EMS_EVERY: end and output interval; EMS_B: the field's factor (1: E_mag = 6.995e-6); EMS_FIELD: `cut` (A_φ ∝
/// max(P − P_cut, 0)², EMS_PCUT = 0.4) or `balanced` (EMS_RC its radius); EMS_FROZEN = 1: the fluid held at rest;
/// EMS_LIVE = 1: four levels coupled to Z4c instead of one on the fixed spacetime; EMS_CKPT: a checkpoint file,
/// written every EMS_CKPT_EVERY and read if it exists; EMS_REC: the reconstruction; EMS_OUTER: `outer_boundary`.
///
///   EMS_TABLE=….h5 EMS_H=0.25 EMS_T=512 cargo test --release -p roemer-core magnetised_star::experiment -- --ignored --nocapture
#[test]
#[ignore = "an experiment of hours, run by hand"]
fn experiment() {
    let (h, bf, t_end, hw, every) = (env("EMS_H", 0.25), env("EMS_B", 1.0), env("EMS_T", 8.0), env("EMS_HW", 8.5), env("EMS_EVERY", 1.0));
    let (field, rec) = (env_s("EMS_FIELD", "cut"), env_s("EMS_REC", "ppm"));
    let (frozen, live) = (env("EMS_FROZEN", 0.0) != 0.0, env("EMS_LIVE", 0.0) != 0.0);
    let table = std::env::var("EMS_TABLE").expect("EMS_TABLE");
    let n = 2 * (hw / h).round() as usize + 1;
    let e_mag = 6.995e-6 * bf * bf;
    let rho_c = 1.173917e-3;
    let head = if live {
        format!(
            "format = 4\n\
             defaults = \"0.16\"\n\
             system = \"fluid\"\n\
             [grid]\n\
             spacing = {}\n\
             points = 49\n\
             levels = 4\n\
             [grid.chains]\n\
             first_level = 4\n\
             common_points = 49\n\
             points = {n}\n\
             [initial_data]\n\
             kind = \"stars\"\n\
             [[initial_data.star]]\n\
             rho_c = {rho_c}\n\
             position = [0.0, 0.0, 0.0]\n\
             [gauge]\n\
             eta = 0.2\n\
             [evolution]\n\
             dissipation = 0.5\n\
             t_end = {t_end}\n\
             [evolution.damping]\n\
             kappa1 = 0.02\n\
             kappa2 = 0.0\n",
            8.0 * h
        )
    } else {
        format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = {h}\npoints = {n}\n[initial_data]\nkind = \"tov\"\nrho_c = {rho_c}\n[evolution]\nt_end = {t_end}\ncowling = true\n")
    };
    let amplitude = if field == "cut" { format!("e_mag = {e_mag:e}\nn_s = 2\np_cut = {}\n", env("EMS_PCUT", 0.4)) } else { String::new() };
    let text = format!(
        "{head}[fluid]\nreconstruction = \"{rec}\"\nriemann = \"hlle\"\n[fluid.magnetic]\nxi = 0.1875\nouter_boundary = \"{}\"\n{amplitude}\
         [fluid.eos]\nkind = \"tabulated\"\ntable = \"{table}\"\ncold_temperature_mev = 0.01\natm_temperature_mev = 0.01\n\
         [fluid.atmosphere]\nrho_atm = 9.99e-14\nprofile = {{ r0 = 50.11, power = 6.0 }}\nrho_floor = \"table\"\ntemperature_power = 0.4\n",
        env_s("EMS_OUTER", "extrapolate")
    );
    let rf = crate::run::runfile::parse(&text).unwrap();
    let mut ft = build_fluid_tree_with(&rf, None).unwrap();
    let tov = stars_of(&rf, None).unwrap().2.remove(0).tov;
    println!("# {field} h {h} points {n} B x{bf} rec {rec} frozen {frozen} live {live}");
    if field == "balanced" {
        let b = Balanced::solve(&tov, env("EMS_RC", 5.0), 20000).unwrap();
        let params = ft.fluids[0][0].mhd.unwrap();
        ft.enable_mhd(params, |x, _| b.potential(x)).unwrap();
        let amp = (e_mag / ft.magnetic_diagnostics().0).sqrt();
        ft = build_hydro_tree(&rf, None).unwrap();
        lay_balanced(&mut ft, &tov, &b, params, amp).unwrap();
        println!("# balanced: R_c {} lambda R_c {:.5} amplitude {amp:.6e} largest shift of ln h {:.3e}", b.r_c, b.lambda * b.r_c, amp * amp * (0..500).map(|i| b.a_phi([b.r_c * i as f64 / 500.0, 0.0, 0.0])).fold(0.0, f64::max));
    }
    let dt = rf.evolution.courant * rf.grid.spacing;
    let per = (every / dt).round().max(1.0) as usize;
    let rs = tov.radius_isotropic;
    let ckpt = std::env::var("EMS_CKPT").ok();
    let ck_per = (env("EMS_CKPT_EVERY", 32.0) / dt).round() as usize;
    let mut run = [0.0f64; 4]; // step, ∫P dt, the last P and its step
    run[2] = budget(&ft, rs)[5];
    if let Some(mut file) = ckpt.as_ref().and_then(|c| std::fs::File::open(c).ok()) {
        let mut get = |a: &mut [f64]| {
            let mut b = vec![0u8; 8 * a.len()];
            file.read_exact(&mut b).unwrap();
            a.iter_mut().zip(b.chunks_exact(8)).for_each(|(v, c)| *v = f64::from_le_bytes(c.try_into().unwrap()));
        };
        get(&mut run);
        state(&mut ft, !live).into_iter().for_each(&mut get);
        ft.tree.t = run[0] * dt;
        if live {
            for l in 0..ft.fluids.len() {
                for i in 0..ft.fluids[l].len() {
                    ft.fluids[l][i].refresh_metric(&ft.tree.levels[l][i].grid);
                }
            }
        }
        println!("# resumed at t = {}", run[0] * dt);
    }
    println!("t,E_mag,B_max,{COLUMNS},work,rho_c,interventions,floor_cells");
    let row = |ft: &FluidTree, run: &[f64; 4], b: &[f64; 7]| {
        let (e, _, _, bm) = ft.magnetic_diagnostics();
        let c = &ft.budget.cells;
        let fl = c[crate::hydro::fluid_budget::Path::Floor as usize];
        let e_s: Vec<String> = [b[0], b[1], b[2], b[3], b[4], b[6]].iter().map(|x| format!("{x:.9e}")).collect();
        println!("{:.4},{e:.9e},{bm:.6e},{},{:.9e},{:.8e},{},{fl}", run[0] * dt, e_s.join(","), run[1], ft.density_at([0.0; 3]), c.iter().sum::<u64>() - fl - c[0]);
        std::io::stdout().flush().unwrap();
    };
    row(&ft, &run, &budget(&ft, rs));
    let (clock, first) = (std::time::Instant::now(), run[0]);
    while run[0] * dt < t_end - 1e-9 {
        if frozen {
            frozen_step(&mut ft.fluids[0][0], dt);
        } else {
            ft.step(dt).unwrap();
        }
        run[0] += 1.0;
        let step = run[0] as usize;
        let (out, keep) = (step % per == 0, ckpt.is_some() && step % ck_per == 0);
        // the work rate every fourth step (Δt ≤ 0.5, the star's shortest oscillation periods are above 30)
        if step % 4 == 0 || out || keep {
            let b = budget(&ft, rs);
            run = [run[0], run[1] + 0.5 * dt * (run[0] - run[3]) * (run[2] + b[5]), b[5], run[0]];
            if out {
                row(&ft, &run, &b);
            }
        }
        if let (Some(c), true) = (&ckpt, keep) {
            let tmp = format!("{c}.new");
            let mut w = std::io::BufWriter::new(std::fs::File::create(&tmp).unwrap());
            let mut put = |a: &[f64]| a.iter().for_each(|v| w.write_all(&v.to_le_bytes()).unwrap());
            put(&run);
            state(&mut ft, !live).into_iter().for_each(|a| put(a));
            w.flush().unwrap();
            std::fs::rename(&tmp, c).unwrap();
        }
    }
    println!("# {:.3} s per step", clock.elapsed().as_secs_f64() / (run[0] - first).max(1.0));
}

/// The twisted torus is an equilibrium: on a Γ = 2 star the acceleration left over by the Lorentz force and the change
/// of the fluid, −∇(H + ln α) + (J × B)/ρh, taken by centred differences of the field B = curl A, falls with the spacing at second
/// order, and is small against the Lorentz force alone.
#[test]
fn the_twisted_torus_is_in_equilibrium() {
    let tov = Tov::solve(100.0, 2.0, 1.28e-3);
    let b = Balanced::solve(&tov, 5.5, 20000).unwrap();
    let curl = |f: &dyn Fn([f64; 3]) -> [f64; 3], x: [f64; 3], h: f64| -> [f64; 3] {
        let d = |a: usize, k: usize| {
            let (mut u, mut l) = (x, x);
            u[a] += h;
            l[a] -= h;
            (f(u)[k] - f(l)[k]) / (2.0 * h)
        };
        [d(1, 2) - d(2, 1), d(2, 0) - d(0, 2), d(0, 1) - d(1, 0)]
    };
    // the largest residual relative to the largest Lorentz force, over points inside R_c
    let residual = |h: f64| -> f64 {
        let (mut worst, mut force) = (0.0f64, 0.0f64);
        for i in 0..200 {
            let r = 0.6 + 4.3 * (i % 20) as f64 / 19.0;
            let th = 0.2 + 1.2 * (i / 20) as f64 / 9.0;
            let x = [r * th.sin() * 0.8, r * th.sin() * 0.6, r * th.cos()];
            let st = |x: [f64; 3]| tov_state(&tov, (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt());
            // B^i = curl A/√γ, α B_i = α B̃^i/ψ²
            let bt = |x: [f64; 3]| curl(&|y| b.potential(y), x, h);
            let ab = |x: [f64; 3]| {
                let (al, p2, _) = st(x);
                bt(x).map(|v| al * v / p2)
            };
            let (al, p2, rh) = st(x);
            let sg = p2.powi(3);
            let j = curl(&ab, x, h).map(|v| v / (al * sg));
            let bb = bt(x); // √γ B^k, so that ε_ijk J^j B^k = [ijk] J^j B̃^k
            let lf = [j[1] * bb[2] - j[2] * bb[1], j[2] * bb[0] - j[0] * bb[2], j[0] * bb[1] - j[1] * bb[0]];
            for a in 0..3 {
                let (mut u, mut l) = (x, x);
                u[a] += h;
                l[a] -= h;
                let g = (b.a_phi(u) - b.a_phi(l)) / (2.0 * h); // ∇(H + ln α) for amplitude 1, k = 1
                worst = worst.max((lf[a] / rh - g).abs());
                force = force.max((lf[a] / rh).abs());
            }
        }
        worst / force
    };
    let (r1, r2, r3) = (residual(0.2), residual(0.1), residual(0.05));
    let (p1, p2) = ((r1 / r2).log2(), (r2 / r3).log2());
    println!("lambda R_c = {:.4}; residual/force {r1:.3e}, {r2:.3e}, {r3:.3e}: orders {p1:.2}, {p2:.2}", b.lambda * b.r_c);
    assert!(p1 > 1.8 && p2 > 1.8, "orders {p1}, {p2}");
    assert!(r3 < 5e-3, "residual {r3}");
}
