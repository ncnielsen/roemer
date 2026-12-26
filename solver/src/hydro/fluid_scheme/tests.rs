//! Tests of the higher-order fluid numerics: relativistic shock tubes against the exact Riemann solution, the order
//! of convergence on a smooth problem, and the pieces (reconstructions, HLLC, the positivity limiter) on their own.
//! The shock tubes and the smooth problem run in one dimension with [`Valencia::face_flux`] (the function the 3D
//! fluids call at every face) on flat space; the 3D tests (stars, one level and refined) are in [`crate::hydro::fluid3d`]
//! and [`crate::hydro::fluid_tree`].

use super::*;
use crate::hydro::eos::Eos;
use crate::hydro::eos::GammaLaw;

/// The Γ-law gas as the fluids' equation of state (roadmap 5e).
fn gas(gamma: f64) -> Eos {
    Eos::GammaLaw(GammaLaw { gamma })
}

const FLAT_G: [f64; 6] = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];

/// Flat space as a face or cell metric.
pub(crate) fn flat() -> Metric {
    Metric { g: FLAT_G, gi: FLAT_G, sqrtg: 1.0, k: [0.0; 6], alpha: 1.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] }
}

/// A line of cells along x on flat space, evolved by TVD RK3 with the face fluxes of `scheme`: periodic, or
/// outflow (the edge cells copied outward).
struct Line {
    eos: Eos,
    scheme: FluidScheme,
    h: f64,
    periodic: bool,
    /// The cells' metric; empty: flat.
    metric: Vec<Metric>,
    u: Vec<Cons5>,
    q: Vec<Prim5>,
}

impl Line {
    fn new(gamma: f64, scheme: FluidScheme, n: usize, x0: f64, x1: f64, periodic: bool, prim: impl Fn(f64) -> Prim5) -> Self {
        let eos = gas(gamma);
        let val = Valencia::new(&eos, 1e-12);
        let h = (x1 - x0) / n as f64;
        let q: Vec<Prim5> = (0..n).map(|i| prim(x0 + (i as f64 + 0.5) * h)).collect();
        let u = q.iter().map(|q| val.to_cons(&flat(), q)).collect();
        Self { eos, scheme, h, periodic, metric: Vec::new(), u, q }
    }

    /// The same cells with the metric `m(x)` of each.
    fn with_metric(mut self, x0: f64, m: impl Fn(f64) -> Metric) -> Self {
        self.metric = (0..self.q.len()).map(|i| m(x0 + (i as f64 + 0.5) * self.h)).collect();
        self.u = self.q.iter().zip(&self.metric).map(|(q, m)| self.val().to_cons(m, q)).collect();
        self
    }

    fn at(&self, i: usize) -> Metric {
        if self.metric.is_empty() { flat() } else { self.metric[i] }
    }

    fn val(&self) -> Valencia<'_> {
        Valencia::new(&self.eos, 1e-12)
    }

    fn cell(&self, i: isize) -> usize {
        let n = self.u.len() as isize;
        (if self.periodic { i.rem_euclid(n) } else { i.clamp(0, n - 1) }) as usize
    }

    fn rhs(&mut self, u: &[Cons5], dt: f64) -> Vec<Cons5> {
        let n = u.len();
        let q: Vec<Prim5> = (0..n).map(|i| self.val().to_prim(&self.at(i), &u[i], &self.q[i]).unwrap()).collect();
        self.q.clone_from(&q);
        let faces: Vec<Cons5> = (0..=n as isize)
            .map(|f| {
                let idx: [usize; 6] = std::array::from_fn(|k| self.cell(f - 3 + k as isize));
                let s: [Prim5; 6] = std::array::from_fn(|k| q[idx[k]]);
                let m = [1, 2, 3, 4].map(|k| self.at(idx[k]));
                let mf = match self.scheme.face_metric {
                    FaceMetric::Mean => Valencia::mean(&m[1], &m[2]),
                    FaceMetric::FourPoint | FaceMetric::FromPoints => Valencia::four_point([&m[0], &m[1], &m[2], &m[3]]),
                };
                self.val().face_flux(&self.scheme, &mf, &s, &u[idx[2]], &u[idx[3]], 0, dt / self.h)
            })
            .collect();
        (0..n)
            .map(|i| {
                let s = if self.metric.is_empty() { [0.0; 5] } else { self.val().source(&self.metric[i], &q[i], &u[i]) };
                std::array::from_fn(|v| -(faces[i + 1][v] - faces[i][v]) / self.h + s[v])
            })
            .collect()
    }

    fn step(&mut self, dt: f64) {
        let comb = |a: f64, x: &[Cons5], b: f64, y: &[Cons5], c: f64, k: &[Cons5]| -> Vec<Cons5> {
            x.iter().zip(y).zip(k).map(|((x, y), k)| std::array::from_fn(|v| a * x[v] + b * y[v] + c * k[v])).collect()
        };
        let u0 = self.u.clone();
        let k = self.rhs(&u0, dt);
        let u1 = comb(1.0, &u0, 0.0, &u0, dt, &k);
        let k = self.rhs(&u1, dt);
        let u2 = comb(0.75, &u0, 0.25, &u1, 0.25 * dt, &k);
        let k = self.rhs(&u2, dt);
        self.u = comb(1.0 / 3.0, &u0, 2.0 / 3.0, &u2, 2.0 / 3.0 * dt, &k);
        self.q = (0..self.u.len()).map(|i| self.val().to_prim(&self.at(i), &self.u[i], &self.q[i]).unwrap()).collect();
    }

    /// Evolve to `t_end` with Δt = `cfl`·h (the last step shortened).
    fn run(&mut self, t_end: f64, cfl: f64) {
        let mut t = 0.0;
        while t < t_end - 1e-12 {
            let dt = (cfl * self.h).min(t_end - t);
            self.step(dt);
            t += dt;
        }
    }
}

/// A state of the one-dimensional Riemann problem: density, normal velocity, pressure.
#[derive(Clone, Copy, Debug)]
struct St {
    rho: f64,
    v: f64,
    p: f64,
}

/// The exact solution of the relativistic Riemann problem without tangential velocity for a Γ-law gas, after
/// Martí & Müller 1994 (J. Fluid Mech. 258, 317) in the form of Pons, Martí & Müller 2000 (J. Fluid Mech. 422, 125,
/// arXiv:astro-ph/0005038; §3 rarefactions, eq. 3.10 with v_t = 0 integrated along the isentrope; §4 shocks, the
/// Taub adiabat eq. 4.16, the mass flux eq. 4.17, the shock speed eq. 4.14 and the post-shock velocity eq. 4.12;
/// §5 the pressure of the intermediate states from v_L*(p) = v_R*(p)).
struct Exact {
    g: f64,
    l: St,
    r: St,
    p: f64,
    v: f64,
    rho_l: f64,
    rho_r: f64,
    /// The shock speeds (NaN for a rarefaction).
    vs_l: f64,
    vs_r: f64,
}

impl Exact {
    fn enthalpy(g: f64, rho: f64, p: f64) -> f64 {
        1.0 + g / (g - 1.0) * p / rho
    }

    fn sound(g: f64, rho: f64, p: f64) -> f64 {
        (g * p / (rho * Self::enthalpy(g, rho, p))).sqrt()
    }

    /// ∫ dp/(ρ h c_s) from `pa` to `pb` along the isentrope through `a` (Simpson in ln p).
    fn rarefaction_integral(g: f64, a: St, pb: f64) -> f64 {
        let n = 2000;
        let (s0, s1) = (a.p.ln(), pb.ln());
        let ds = (s1 - s0) / n as f64;
        let f = |s: f64| {
            let p = s.exp();
            let rho = a.rho * (p / a.p).powf(1.0 / g);
            p / (rho * Self::enthalpy(g, rho, p) * Self::sound(g, rho, p))
        };
        let mut sum = f(s0) + f(s1);
        for k in 1..n {
            sum += if k % 2 == 1 { 4.0 } else { 2.0 } * f(s0 + k as f64 * ds);
        }
        sum * ds / 3.0
    }

    /// Velocity and density behind the wave from state `a` (ahead) to pressure `pb`; `sign` −1 for the left wave,
    /// +1 for the right; and the shock speed (NaN for a rarefaction).
    fn behind(g: f64, a: St, pb: f64, sign: f64) -> (f64, f64, f64) {
        if pb <= a.p {
            let w = a.v.atanh() + sign * Self::rarefaction_integral(g, a, pb);
            (w.tanh(), a.rho * (pb / a.p).powf(1.0 / g), f64::NAN)
        } else {
            let ha = Self::enthalpy(g, a.rho, a.p);
            let x = (g - 1.0) * (a.p - pb) / (g * pb);
            let (qa, qb, qc) = (1.0 + x, -x, ha * (a.p - pb) / a.rho - ha * ha);
            let hb = (-qb + (qb * qb - 4.0 * qa * qc).sqrt()) / (2.0 * qa);
            let rho_b = g * pb / ((g - 1.0) * (hb - 1.0));
            let j2 = -(a.p - pb) / (ha / a.rho - hb / rho_b);
            let j = sign * j2.sqrt();
            let wa = 1.0 / (1.0 - a.v * a.v).sqrt();
            let r2w2 = a.rho * a.rho * wa * wa;
            let vs = (r2w2 * a.v + sign * j.abs() * (j2 + r2w2 * (1.0 - a.v * a.v)).sqrt()) / (r2w2 + j2);
            let ws = 1.0 / (1.0 - vs * vs).sqrt();
            let vb = (ha * wa * a.v + ws * (pb - a.p) / j) / (ha * wa + (pb - a.p) * (ws * a.v / j + 1.0 / (a.rho * wa)));
            (vb, rho_b, vs)
        }
    }

    fn new(g: f64, l: St, r: St) -> Self {
        // v_L*(p) − v_R*(p) falls with p: bisection in ln p
        let (mut lo, mut hi) = ((l.p.min(r.p) * 1e-6).ln(), (l.p.max(r.p) * 1e6).ln());
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            let p = mid.exp();
            if Self::behind(g, l, p, -1.0).0 > Self::behind(g, r, p, 1.0).0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let p = (0.5 * (lo + hi)).exp();
        let (vl, rho_l, vs_l) = Self::behind(g, l, p, -1.0);
        let (vr, rho_r, vs_r) = Self::behind(g, r, p, 1.0);
        Self { g, l, r, p, v: 0.5 * (vl + vr), rho_l, rho_r, vs_l, vs_r }
    }

    /// The characteristic speed (v ± c_s)/(1 ± v c_s) of a state.
    fn lambda(g: f64, s: St, sign: f64) -> f64 {
        let c = Self::sound(g, s.rho, s.p);
        (s.v + sign * c) / (1.0 + sign * s.v * c)
    }

    /// The density at ξ = x/t.
    fn rho(&self, xi: f64) -> f64 {
        self.state(xi).rho
    }

    /// The state at ξ = x/t.
    fn state(&self, xi: f64) -> St {
        let g = self.g;
        let (a, sign, rho_star, vs) = if xi < self.v { (self.l, -1.0, self.rho_l, self.vs_l) } else { (self.r, 1.0, self.rho_r, self.vs_r) };
        let star = St { rho: rho_star, v: self.v, p: self.p };
        // ahead of the wave (−: left of it on the left side)
        let ahead = |x: f64| sign * x > sign * 0.0;
        if !vs.is_nan() {
            return if ahead(xi - vs) { a } else { star };
        }
        let (head, tail) = (Self::lambda(g, a, sign), Self::lambda(g, star, sign));
        if ahead(xi - head) {
            return a;
        }
        if !ahead(xi - tail) {
            return star;
        }
        // in the fan: the pressure whose characteristic speed is ξ (between p* and the pressure ahead)
        let (mut lo, mut hi) = (self.p.ln(), a.p.ln());
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            let (v, rho, _) = Self::behind(g, a, mid.exp(), sign);
            let lam = Self::lambda(g, St { rho, v, p: mid.exp() }, sign);
            // at p* the speed is the tail's, at the pressure ahead the head's
            if sign * (lam - xi) > 0.0 {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        let p = (0.5 * (lo + hi)).exp();
        let (v, rho, _) = Self::behind(g, a, p, sign);
        St { rho, v, p }
    }
}

/// The test problems: Mignone & Bodo 2005 (MNRAS 364, 126), sec. 4.2–4.5, on x ∈ [0, 1] with the jump at 0.5, to
/// t = 0.4. Their problems 3 and 4 are the blast waves of Martí & Müller (Living Rev. Relativ. 6, 7, 2003, sec. 6.2,
/// problems 1 and 2), the right pressure of problem 3 set to 2/3·10⁻⁶ as theirs.
fn problems() -> Vec<(&'static str, f64, St, St)> {
    vec![
        ("MB1: two shocks, Γ = 4/3", 4.0 / 3.0, St { rho: 1.0, v: 0.9, p: 1.0 }, St { rho: 1.0, v: 0.0, p: 10.0 }),
        ("MB2: two rarefactions, Γ = 5/3", 5.0 / 3.0, St { rho: 1.0, v: -0.6, p: 10.0 }, St { rho: 10.0, v: 0.5, p: 20.0 }),
        ("MM1: blast wave 1, Γ = 5/3", 5.0 / 3.0, St { rho: 10.0, v: 0.0, p: 40.0 / 3.0 }, St { rho: 1.0, v: 0.0, p: 2.0 / 3.0 * 1e-6 }),
        ("MM2: blast wave 2, Γ = 5/3", 5.0 / 3.0, St { rho: 1.0, v: 0.0, p: 1000.0 }, St { rho: 1.0, v: 0.0, p: 0.01 }),
    ]
}

fn all_schemes() -> Vec<FluidScheme> {
    let mut out = Vec::new();
    for rec in [Reconstruction::Mc, Reconstruction::WenoZ, Reconstruction::Ppm, Reconstruction::Mp5] {
        for riemann in [Riemann::Hlle, Riemann::Hllc] {
            out.push(FluidScheme { reconstruction: rec, riemann, positivity: false, ..FluidScheme::default() });
        }
    }
    out
}

fn label(s: &FluidScheme) -> String {
    format!("{}+{}{}", s.reconstruction.name(), s.riemann.name(), if s.positivity { "+pp" } else { "" })
}

/// L1 error of the density against the exact solution (Σ |ρ_i − ρ(x_i)| Δx) of a shock tube on `n` cells.
fn shock_tube_error(scheme: FluidScheme, g: f64, l: St, r: St, n: usize, cfl: f64) -> f64 {
    let ex = Exact::new(g, l, r);
    let mut line = Line::new(g, scheme, n, 0.0, 1.0, false, |x| {
        let s = if x < 0.5 { l } else { r };
        [s.rho, s.v, 0.0, 0.0, s.p]
    });
    let t = 0.4;
    line.run(t, cfl);
    let h = line.h;
    line.q.iter().enumerate().map(|(i, q)| (q[0] - ex.rho(((i as f64 + 0.5) * h - 0.5) / t)).abs() * h).sum()
}

/// The exact solver: across each shock the Rankine–Hugoniot conditions hold (the flux minus V_s times the
/// conserved variables is the same on both sides, Pons et al. eqs. 4.1–4.2), the intermediate states share p* and
/// v*, and the blast waves reach the largest Lorentz factors Mignone & Bodo quote (sec. 4.4–4.5: "γ_max ∼ 1.4"
/// and "∼ 3.7").
#[test]
fn the_exact_riemann_solver_is_consistent() {
    for (name, g, l, r) in problems() {
        let e = Exact::new(g, l, r);
        let (vl, _, _) = Exact::behind(g, l, e.p, -1.0);
        let (vr, _, _) = Exact::behind(g, r, e.p, 1.0);
        println!("{name}: p* = {:.5}, v* = {:.5} (W* = {:.3}), ρ_L* = {:.5}, ρ_R* = {:.5}; shock speeds {:.4}, {:.4}", e.p, e.v, 1.0 / (1.0 - e.v * e.v).sqrt(), e.rho_l, e.rho_r, e.vs_l, e.vs_r);
        assert!((vl - vr).abs() < 1e-10, "{name}: {vl} vs {vr}");
        let m = flat();
        for (a, rho_b, vs) in [(l, e.rho_l, e.vs_l), (r, e.rho_r, e.vs_r)] {
            if vs.is_nan() {
                continue;
            }
            let (qa, qb) = ([a.rho, a.v, 0.0, 0.0, a.p], [rho_b, e.v, 0.0, 0.0, e.p]);
            let (fa, fb) = (Valencia::new(&gas(g), 1e-12).flux(&m, &qa, 0).0, Valencia::new(&gas(g), 1e-12).flux(&m, &qb, 0).0);
            let (ua, ub) = (Valencia::new(&gas(g), 1e-12).to_cons(&m, &qa), Valencia::new(&gas(g), 1e-12).to_cons(&m, &qb));
            for v in 0..5 {
                let (ja, jb) = (fa[v] - vs * ua[v], fb[v] - vs * ub[v]);
                assert!((ja - jb).abs() < 1e-8 * (1.0 + ja.abs()), "{name}, component {v}: {ja} vs {jb}");
            }
        }
    }
    let p = problems();
    let w = |k: usize| {
        let e = Exact::new(p[k].1, p[k].2, p[k].3);
        1.0 / (1.0 - e.v * e.v).sqrt()
    };
    assert!((w(2) - 1.4).abs() < 0.05 && (w(3) - 3.7).abs() < 0.2, "{} {}", w(2), w(3));
}

/// Every reconstruction with HLLE and HLLC on the four shock tubes (400 cells, Δt = 0.2 Δx): the L1 error of the
/// density against the exact solution. Each converges to the solution (error below a few per cent of the density
/// scale), stays positive, and HLLC resolves the contact of MB2 better than HLLE for every reconstruction; the
/// fifth-order reconstructions beat MC on the smooth rarefactions of MB2.
#[test]
fn shock_tubes_against_the_exact_solution() {
    let n = 400;
    let mut table = Vec::new();
    for (name, g, l, r) in problems() {
        let mut row = Vec::new();
        for s in all_schemes() {
            let e = shock_tube_error(s, g, l, r, n, 0.2);
            row.push(e);
        }
        println!("{name}, {n} cells, L1(ρ): {}", all_schemes().iter().zip(&row).map(|(s, e)| format!("{} {e:.4}", label(s))).collect::<Vec<_>>().join(", "));
        table.push(row);
    }
    // limits: well below the jumps' sizes (ρ ranges 1–10)
    for (row, (name, ..)) in table.iter().zip(problems()) {
        for (e, s) in row.iter().zip(all_schemes()) {
            assert!(e.is_finite() && *e < 0.15, "{name} {}: {e}", label(&s));
        }
    }
    let mb2 = &table[1];
    for k in 0..4 {
        assert!(mb2[2 * k + 1] < mb2[2 * k], "MB2: HLLC {} against HLLE {} with {}", mb2[2 * k + 1], mb2[2 * k], label(&all_schemes()[2 * k]));
    }
    for k in [1, 3] {
        assert!(mb2[2 * k] < mb2[0], "MB2: {} {} against MC {}", label(&all_schemes()[2 * k]), mb2[2 * k], mb2[0]);
    }
}

/// The blast waves with the positivity limiter on: the same errors to within a few per cent (the limiter acts only
/// where a half-update of D would fall below 10⁻¹³ of its cell), every density positive.
#[test]
fn blast_waves_with_the_positivity_limiter() {
    let p = problems();
    for k in [2, 3] {
        let (name, g, l, r) = p[k];
        for rec in [Reconstruction::Mc, Reconstruction::WenoZ, Reconstruction::Ppm, Reconstruction::Mp5] {
            let off = FluidScheme { reconstruction: rec, riemann: Riemann::Hllc, positivity: false, ..FluidScheme::default() };
            let on = FluidScheme { positivity: true, ..off };
            let (e0, e1) = (shock_tube_error(off, g, l, r, 400, 0.2), shock_tube_error(on, g, l, r, 400, 0.2));
            println!("{name}, {}: L1(ρ) {e0:.4} without the limiter, {e1:.4} with", label(&on));
            assert!(e1 < 1.1 * e0 + 1e-3, "{e0} → {e1}");
        }
    }
}

/// The order of convergence on a smooth problem: a density wave ρ = 1 + 0.2 sin 2πx advected with v = 0.5 at
/// uniform pressure (Γ = 5/3, periodic, one period, t = 2), Δt ∝ Δx^{5/3} so that the time error of RK3 falls as
/// Δx⁵. The L1 error of the density at N = 32 … 256 cells and the orders between them: 5 for WENO-Z and MP5, 2 for
/// MC and PPM (both clip smooth extrema to first order, as Del Zanna et al. 2007 note for PPM), PPM with half MC's
/// error.
#[test]
fn convergence_on_a_smooth_wave() {
    let (g, t_end) = (5.0 / 3.0, 2.0);
    let wave = |x: f64| [1.0 + 0.2 * (2.0 * std::f64::consts::PI * x).sin(), 0.5, 0.0, 0.0, 1.0];
    for rec in [Reconstruction::Mc, Reconstruction::WenoZ, Reconstruction::Ppm, Reconstruction::Mp5] {
        let s = FluidScheme { reconstruction: rec, riemann: Riemann::Hllc, positivity: false, ..FluidScheme::default() };
        let mut errs = Vec::new();
        for n in [32usize, 64, 128, 256] {
            let mut line = Line::new(g, s, n, 0.0, 1.0, true, wave);
            let h = line.h;
            let cfl = 0.4 * (h / (1.0 / 32.0)).powf(2.0 / 3.0);
            line.run(t_end, cfl);
            let e: f64 = line.q.iter().enumerate().map(|(i, q)| (q[0] - wave((i as f64 + 0.5) * h)[0]).abs() * h).sum();
            errs.push(e);
        }
        let orders: Vec<f64> = errs.windows(2).map(|w| (w[0] / w[1]).log2()).collect();
        println!("smooth wave, {}: L1(ρ) {} at N = 32, 64, 128, 256; orders {}", rec.name(), errs.iter().map(|e| format!("{e:.3e}")).collect::<Vec<_>>().join(", "), orders.iter().map(|o| format!("{o:.2}")).collect::<Vec<_>>().join(", "));
        let last = orders[orders.len() - 1];
        match rec {
            Reconstruction::WenoZ | Reconstruction::Mp5 => assert!(last > 4.5, "{}: order {last}", rec.name()),
            Reconstruction::Ppm => assert!(last > 1.8, "ppm: order {last}"),
            Reconstruction::Mc => assert!(last > 1.5, "mc: order {last}"),
        }
    }
}

/// WENO-Z and MP5 are exact for polynomials up to degree 4 on smooth data (the fifth-order interface value of the
/// cell averages); every reconstruction is exact for a constant and keeps a jump monotone.
#[test]
fn reconstructions_on_polynomials_and_jumps() {
    // cell averages of x⁴ on cells [i − ½, i + ½], i = −2..2: (i + ½)⁵/5 − (i − ½)⁵/5; the face value at x = ½ is 1/16
    let avg = |i: f64| ((i + 0.5).powi(5) - (i - 0.5).powi(5)) / 5.0;
    let f = [avg(-2.0), avg(-1.0), avg(0.0), avg(1.0), avg(2.0)];
    let lin = |i: f64| 1.0 + 0.5 * i;
    let fl = [lin(-2.0), lin(-1.0), lin(0.0), lin(1.0), lin(2.0)];
    assert!((weno_z(fl) - 1.25).abs() < 1e-14, "{}", weno_z(fl));
    assert!((mp5(fl) - 1.25).abs() < 1e-14, "{}", mp5(fl));
    // the unlimited fifth-order value of x⁴ (WENO-Z weights near the ideal ones on this smooth, monotone-free data)
    let v = (2.0 * f[0] - 13.0 * f[1] + 47.0 * f[2] + 27.0 * f[3] - 3.0 * f[4]) / 60.0;
    assert!((v - 1.0 / 16.0).abs() < 1e-14, "{v}");
    for c in [weno_z([3.0; 5]), mp5([3.0; 5]), ppm([3.0; 5], 1.0).0, ppm([3.0; 5], 1.0).1] {
        assert!((c - 3.0).abs() < 1e-15, "{c}");
    }
    // a jump: the face values stay within the neighbouring values
    let jump = [1.0, 1.0, 1.0, 10.0, 10.0];
    for (name, v) in [("wenoz", weno_z(jump)), ("mp5", mp5(jump)), ("ppm", ppm(jump, 1.0).1)] {
        assert!((1.0..=10.0).contains(&v), "{name}: {v}");
    }
    let jump = [1.0, 1.0, 10.0, 10.0, 10.0];
    for (name, v) in [("wenoz", weno_z(jump)), ("mp5", mp5(jump)), ("ppm", ppm(jump, 1.0).0)] {
        assert!((1.0..=10.0).contains(&v), "{name}: {v}");
    }
}

/// HLLC and HLLE agree for supersonic flow (one-sided fluxes), HLLC keeps a stationary contact exactly (zero mass
/// flux, the pressure flux p), and on a curved face metric with lapse and shift HLLC's flux of a uniform state equals
/// the Valencia flux.
#[test]
fn hllc_contacts_and_curved_faces() {
    let eos = gas(5.0 / 3.0);
    let val = Valencia::new(&eos, 1e-12);
    let m = flat();
    // stationary contact
    let (l, r) = ([1.0, 0.0, 0.0, 0.0, 1.0], [10.0, 0.0, 0.0, 0.0, 1.0]);
    let fc = val.hllc(&m, &l, &r, 0);
    let fe = val.hlle(&m, &l, &r, 0);
    println!("stationary contact: HLLC flux {fc:?}, HLLE {fe:?}");
    assert!(fc[0].abs() < 1e-15 && (fc[1] - 1.0).abs() < 1e-14 && fc[4].abs() < 1e-15);
    assert!(fe[0].abs() > 0.1, "HLLE smears the contact: {fe:?}");
    // supersonic: both upwind
    let (l, r) = ([1.0, 0.9, 0.0, 0.0, 0.01], [2.0, 0.8, 0.1, 0.0, 0.02]);
    assert_eq!(val.hllc(&m, &l, &r, 0), val.flux(&m, &l, 0).0);
    // a curved face: uniform state, any axis, the Valencia flux (to round-off)
    let g = [1.2, 0.1, -0.05, 1.1, 0.02, 0.9];
    let gi = crate::spacetime::z4c::inverse(&g);
    let mc = Metric { g, gi, sqrtg: crate::spacetime::z4c::det(&g).sqrt(), k: [0.0; 6], alpha: 0.8, beta: [0.1, -0.2, 0.05], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] };
    let s = [1.0, 0.2, -0.1, 0.3, 0.5];
    for a in 0..3 {
        let f = val.hllc(&mc, &s, &s, a);
        let want = val.flux(&mc, &s, a).0;
        for v in 0..5 {
            assert!((f[v] - want[v]).abs() < 1e-13 * (1.0 + want[v].abs()), "axis {a}, {v}: {f:?} vs {want:?}");
        }
    }
}

/// The positivity limiter: a dense cell next to a near-empty one with a fast outflow, where the high-order flux would
/// empty the near-empty cell's neighbour; with the limiter both half-updates stay at or above 10⁻¹³ of their cell,
/// and where they already do the flux is unchanged.
#[test]
fn the_positivity_limiter_keeps_half_updates_positive() {
    let eos = gas(2.0);
    let val = Valencia::new(&eos, 1e-12);
    let m = flat();
    let (qb, qc) = ([1e-10, 0.0, 0.0, 0.0, 1e-16], [1e-3, -0.5, 0.0, 0.0, 1e-4]);
    let (ub, uc) = (val.to_cons(&m, &qb), val.to_cons(&m, &qc));
    // a high-order flux that takes mass out of cell b (to the right) faster than it holds
    let f = [1e-6, 0.0, 0.0, 0.0, 1e-6];
    let lambda = 0.25;
    let g = val.limit_positivity(&m, &qb, &qc, &ub, &uc, 0, lambda, f);
    let (hb, hc) = (ub[0] - 2.0 * lambda * g[0], uc[0] + 2.0 * lambda * g[0]);
    println!("limited flux {:.3e} (was {:.3e}): half-updates {hb:.3e}, {hc:.3e}", g[0], f[0]);
    // at or above 10⁻¹³ D_b, to the round-off of the fluxes that cancel there (|2λF| ~ 10⁻⁷ D_c here)
    let roundoff = 1e-15 * 2.0 * lambda * (f[0].abs() + uc[0]);
    assert!(hb >= 1e-13 * ub[0] - roundoff && hc > 0.0, "{hb} {roundoff}");
    // a harmless flux is not touched
    let f = [1e-12, 0.0, 0.0, 0.0, 1e-12];
    assert_eq!(val.limit_positivity(&m, &qb, &qc, &ub, &uc, 0, lambda, f), f);
}

/// Where the limiter acts: a slab moving at 0.9 into a near-empty atmosphere (ρ 10⁻¹⁰ against 1) with a large
/// step, Δt = 0.6 Δx, so that a half-update of the slab's leading cell by its high-order flux would be negative
/// (2 · 0.6 · 0.9 > 1). With the limiter (WENO-Z, HLLC) D stays positive after every step, and the run differs from
/// the one without: the limiter acted.
#[test]
fn the_positivity_limiter_acts_at_a_vacuum_edge() {
    let g = 5.0 / 3.0;
    let slab = |x: f64| if x < 0.5 { [1.0, 0.9, 0.0, 0.0, 1.0] } else { [1e-10, 0.0, 0.0, 0.0, 1e-16] };
    let run = |pp: bool| {
        let s = FluidScheme { reconstruction: Reconstruction::WenoZ, riemann: Riemann::Hllc, positivity: pp, ..FluidScheme::default() };
        let mut line = Line::new(g, s, 200, 0.0, 1.0, false, slab);
        let mut dmin = f64::INFINITY;
        for _ in 0..10 {
            line.step(0.6 * line.h);
            dmin = dmin.min(line.u.iter().map(|u| u[0]).fold(f64::INFINITY, f64::min));
        }
        (line.u, dmin)
    };
    let (with, dmin) = run(true);
    println!("vacuum edge with the limiter: smallest D after a step {dmin:.3e}");
    assert!(dmin > 0.0);
    let without = std::panic::catch_unwind(|| run(false));
    match &without {
        Ok((u, d)) => println!("without the limiter: smallest D {d:.3e}, {} of {} cells differ", u.iter().zip(&with).filter(|(a, b)| a != b).count(), u.len()),
        Err(_) => println!("without the limiter the run fails"),
    }
    assert!(without.map_or(true, |(u, _)| u != with), "the limiter never acted");
}

/// A conformally flat metric ψ⁴δ_ij with lapse `alpha` (as a TOV star or a puncture in isotropic coordinates).
fn conformal(psi4: f64, alpha: f64) -> Metric {
    let g = [psi4, 0.0, 0.0, psi4, 0.0, psi4];
    Metric { g, gi: crate::spacetime::z4c::inverse(&g), sqrtg: psi4.powf(1.5), k: [0.0; 6], alpha, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] }
}

/// The failure of the 0.9 benchmark next to its young black hole, piece by piece (roadmap 0.9). (1) A cell state
/// that is subluminal in its own metric (W = 100) is faster than light in the metric averaged to the face with its
/// neighbour nearer the hole (√γ 41 against 60): every reconstruction falls back to the cell value, and the flux was
/// NaN; now it is zero (BAM: "the numerical fluxes to zero whenever the velocity becomes larger than the speed of
/// light", Thierfelder et al. 2011), for every scheme, and a subluminal face's flux is unchanged, computationally
/// equivalent (identical to the last bit). (2) Conserved variables that are not finite have no primitives: the
/// recovery's cold fallback inside a collapse (α < 0.2) returned NaN primitives as a success, which reached the
/// spacetime as its source; now an error. (3) The cold fallback's velocity is capped at W = 10 (IllinoisGRMHD's
/// GAMMA_SPEED_LIMIT): a state with |S| ≥ τ + D got W ≈ 740 before (v^i = S^i/(τ + D + p), p = (Γ − 1) D 10⁻⁶), and a
/// stress-energy D h W some 700 times its energy τ + D.
#[test]
fn faces_and_recoveries_next_to_a_young_black_hole_stay_finite() {
    let eos = gas(2.0);
    let val = Valencia::new(&eos, 1e-10);
    // (1) cell b: ψ⁴ = 41^(2/3) (√γ = 41), α = 0.21; its neighbour c nearer the hole: √γ = 60, α = 0.18
    let (mb, mc) = (conformal(41f64.powf(2.0 / 3.0), 0.21), conformal(60f64.powf(2.0 / 3.0), 0.18));
    let w: f64 = 100.0;
    let vx = (1.0 - 1.0 / (w * w)).sqrt() / mb.g[0].sqrt(); // v^x with γ_xx (v^x)² = 1 − 1/W²
    let cell = [1e-4, vx, 0.0, 0.0, 1e-8];
    let st = [cell; 6];
    let (ub, uc) = (val.to_cons(&mb, &cell), val.to_cons(&mc, &cell));
    for scheme in all_schemes() {
        let f = val.face_flux(&scheme, &Valencia::mean(&mb, &mc), &st, &ub, &uc, 0, 0.1);
        assert_eq!(f, [0.0; 5], "{}: {f:?}", label(&scheme));
        // a subluminal state gives the flux of before: the Riemann solver's, limited
        let slow = [1e-4, 0.5 * vx, 0.0, 0.0, 1e-8];
        let ss = [slow; 6];
        let (us, ut) = (val.to_cons(&mb, &slow), val.to_cons(&mc, &slow));
        let g = val.face_flux(&scheme, &Valencia::mean(&mb, &mc), &ss, &us, &ut, 0, 0.1);
        let mf = Valencia::mean(&mb, &mc);
        let raw = match scheme.riemann {
            Riemann::Hlle => val.hlle(&mf, &slow, &slow, 0),
            Riemann::Hllc => val.hllc(&mf, &slow, &slow, 0),
        };
        let want = if scheme.positivity { val.limit_positivity(&mf, &slow, &slow, &us, &ut, 0, 0.1, raw) } else { raw };
        // (the reconstructions of a uniform stencil are the cell value to round-off)
        assert!(g.iter().zip(&want).all(|(a, b)| (a - b).abs() <= 1e-12 * b.abs().max(1e-30)) && g.iter().any(|v| *v != 0.0), "{}: {g:?} vs {want:?}", label(&scheme));
    }
    // the face's own Riemann solver on the superluminal state: NaN (what the run got)
    let mf = Valencia::mean(&mb, &mc);
    assert!(val.hlle(&mf, &cell, &cell, 0).iter().any(|v| v.is_nan()));
    // (2) NaN conserved variables, inside a collapse (α = 0.1) and outside it
    for alpha in [0.1, 0.5] {
        let m = conformal(4.0, alpha);
        let r = val.to_prim(&m, &[f64::NAN, 0.0, 0.0, 0.0, 1e-3], &[1e-3, 0.0, 0.0, 0.0, 1e-6]);
        assert!(r.is_err(), "α = {alpha}: {r:?}");
    }
    // (3) |S| above τ + D in the cold fallback's range: W at most 10
    let m = conformal(4.0, 0.1);
    let (d, tau) = (1e-5, 1e-6);
    let s = 2.0 * (tau + d) * m.sqrtg * m.g[0].sqrt();
    let q = val.to_prim(&m, &[d * m.sqrtg, s, 0.0, 0.0, tau * m.sqrtg], &[1e-5, 0.0, 0.0, 0.0, 1e-9]).unwrap();
    let v2 = m.g[0] * q[1] * q[1];
    let wq = 1.0 / (1.0 - v2).sqrt();
    println!("cold fallback: v² = {v2}, W = {wq}");
    assert!(wq <= 10.0 * (1.0 + 1e-12) && wq > 9.9, "W = {wq}");
    // the stress-energy's energy density ρhW² − p against the cell's τ + D: at most W h
    let e_src = q[0] * eos.enthalpy(q[0], q[4]) * wq * wq - q[4];
    assert!(e_src < 11.0 * (tau + d), "{e_src:e} against {:e}", tau + d);
}

/// The shock tubes at four resolutions: their L1 convergence rates.
mod face_metric;
mod rates;
