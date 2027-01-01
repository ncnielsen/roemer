//! Tests of the magnetic field (roadmap 0.10): the pointwise physics against the hydrodynamic one (with B = 0
//! computationally equivalent, identical to the last bit) and against itself (the recovery inverts the conserved
//! variables), then the staggered scheme of [`super::block`] on periodic test domains: the circularly polarized Alfvén
//! wave of Del Zanna et al. 2007 (convergence against their Table 1), the field-loop advection of Gardiner & Stone 2005
//! in the relativistic form of Beckwith & Stone 2011 (∇·B to round-off), and the relativistic Brio–Wu shock tube
//! (Balsara 2001 test 1) against the exact solution of Giacomazzo & Rezzolla 2006 (their Table 7).

use super::block::Block;
use super::*;
use crate::hydro::eos::GammaLaw;
use crate::hydro::fluid3d::Atmosphere;
use crate::hydro::fluid_scheme::FluidScheme;

fn flat() -> Metric {
    let g = [1.0, 0.0, 0.0, 1.0, 0.0, 1.0];
    Metric { g, gi: g, sqrtg: 1.0, k: [0.0; 6], alpha: 1.0, beta: [0.0; 3], dalpha: [0.0; 3], dbeta: [[0.0; 3]; 3], dg: [[0.0; 6]; 3] }
}

/// A curved metric with every component set (for the pointwise comparisons).
fn curved() -> Metric {
    let g = [1.1, 0.05, -0.02, 0.95, 0.03, 1.2];
    Metric {
        g,
        gi: crate::spacetime::z4c::inverse(&g),
        sqrtg: crate::spacetime::z4c::det(&g).sqrt(),
        k: [0.01, -0.02, 0.003, 0.02, 0.01, -0.015],
        alpha: 0.8,
        beta: [0.05, -0.03, 0.02],
        dalpha: [0.01, -0.02, 0.03],
        dbeta: [[0.01, 0.0, 0.002], [0.0, -0.01, 0.003], [0.001, 0.002, 0.004]],
        dg: [[0.01, 0.0, 0.0, 0.02, 0.0, -0.01], [0.0, 0.01, 0.0, 0.0, 0.0, 0.01], [0.02, 0.0, 0.01, 0.0, 0.0, 0.0]],
    }
}

fn eoses() -> Vec<Eos> {
    let sly = crate::hydro::eos::PiecewisePolytrope::builtin("sly").unwrap();
    vec![Eos::GammaLaw(GammaLaw { gamma: 5.0 / 3.0 }), Eos::Hybrid(crate::hydro::eos::Hybrid { cold: sly, gamma_th: 1.75 })]
}

/// With B = 0 the magnetised conserved variables, fluxes, sources and stress-energy are computationally equivalent to
/// the hydrodynamic ones, in a curved metric.
#[test]
fn zero_field_is_the_hydrodynamics_bit_for_bit() {
    let m = curved();
    for eos in eoses() {
        let val = Atmosphere::default().valencia(&eos, 1e-12);
        let q = [1.3e-3, 0.21, -0.13, 0.07, 2.1e-4];
        let z = [0.0; 3];
        let u = val.to_cons(&m, &q);
        assert_eq!(val.to_cons_mhd(&m, &q, &z), u);
        for a in 0..3 {
            let (f, lm, lp) = val.flux(&m, &q, a);
            let (g, km, kp) = val.flux_mhd(&m, &q, &z, a);
            assert_eq!(f, g);
            assert_eq!((lm, lp), (km, kp));
            let r = [1.1e-3, 0.11, -0.03, 0.17, 1.6e-4];
            assert_eq!(val.hlle(&m, &q, &r, a), val.hlle_mhd(&m, &q, &r, &z, &z, a).0);
        }
        assert_eq!(val.source(&m, &q, &u), val.source_mhd(&m, &q, &z, &u));
        assert_eq!(val.to_prim(&m, &u, &q), val.to_prim_mhd(&m, &u, &z, &q));
    }
}

/// The recovery (Palenzuela et al. 2015) inverts the conserved variables: from random magnetised states, Γ-law and
/// piecewise polytrope, magnetisations b²/ρ from 10⁻⁶ to 10, Lorentz factors up to 5, in a curved metric.
#[test]
fn the_magnetised_recovery_inverts_the_conserved_variables() {
    let m = curved();
    let mut seed = 12345u64;
    let mut rnd = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut worst = 0.0f64;
    for eos in eoses() {
        let val = Atmosphere::default().valencia(&eos, 1e-14);
        for _ in 0..2000 {
            let rho = 10f64.powf(-8.0 + 5.0 * rnd());
            let p = rho * 10f64.powf(-3.0 + 3.0 * rnd()) + eos.atm_pressure(rho);
            let p = match eos {
                Eos::Hybrid(h) => h.cold.pressure(rho) * (1.0 + 2.0 * rnd()),
                _ => p,
            };
            let vmax = 0.98 * rnd();
            let dir = [rnd() - 0.5, rnd() - 0.5, rnd() - 0.5];
            let n = (dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]).sqrt();
            let v: [f64; 3] = std::array::from_fn(|i| vmax * dir[i] / n / 1.2);
            let sigma = 10f64.powf(-6.0 + 7.0 * rnd());
            let bdir = [rnd() - 0.5, rnd() - 0.5, rnd() - 0.5];
            let bn = (bdir[0] * bdir[0] + bdir[1] * bdir[1] + bdir[2] * bdir[2]).sqrt();
            let b: Field3 = std::array::from_fn(|i| (sigma * rho).sqrt() * bdir[i] / bn);
            let q = [rho, v[0], v[1], v[2], p];
            let u = val.to_cons_mhd(&m, &q, &b);
            let r = val.to_prim_mhd(&m, &u, &b, &[rho, 0.0, 0.0, 0.0, p]).unwrap();
            for k in 0..5 {
                let scale = if k == 0 { rho } else if k == 4 { p } else { 1.0 };
                let e = (r[k] - q[k]).abs() / scale;
                // the pressure of a fast, strongly magnetised gas is a small part of its energy: its relative error is
                // the round-off of τ over p
                let allow = if k == 4 { 1e-8 * (1.0 + (u[4] / m.sqrtg) / p) } else { 1e-8 };
                assert!(e < allow, "{eos:?}: {k}: {} vs {} (rho {rho:e} p {p:e} sigma {sigma:e} v {v:?})", r[k], q[k]);
                if k != 4 {
                    worst = worst.max(e);
                }
            }
        }
    }
    println!("largest relative error of rho, v: {worst:.2e}");
}

/// The cold recovery (IllinoisGRMHD's fallback, the pressure set to the cold one): a magnetised surface cell whose
/// τ is too small for its motion and field (no pressure fits) recovers D and S exactly, with the cold pressure.
#[test]
fn the_cold_recovery_keeps_d_and_s() {
    let m = curved();
    for eos in eoses() {
        let val = Atmosphere::default().valencia(&eos, 1e-12);
        let (rho, v, b) = (2e-8, [0.3, -0.2, 0.1], [3e-4, 1e-4, -2e-4]);
        let q = [rho, v[0], v[1], v[2], eos.cold_recovery_pressure(rho)];
        let mut u = val.to_cons_mhd(&m, &q, &b);
        u[4] *= 0.5; // below what the motion and the field need
        let r = val.to_prim_mhd(&m, &u, &b, &q).unwrap();
        let back = val.to_cons_mhd(&m, &r, &b);
        for k in 0..4 {
            let scale = if k == 0 { u[0] } else { u[1].abs().max(u[2].abs()).max(u[3].abs()) };
            assert!(((back[k] - u[k]) / scale).abs() < 1e-10, "{eos:?} {k}: {} vs {}", back[k], u[k]);
        }
        assert_eq!(r[4], eos.cold_recovery_pressure(r[0]));
    }
}

/// A test domain of `dims` cells (flat space), periodic along the axes marked so (A jumping by `aoff[axis][k]` per
/// period, for a uniform field), the other ghosts held at their initial values; evolved by TVD RK3 with the
/// rates of [`Block`].
pub(crate) struct Domain {
    pub dims: [usize; 3],
    pub g: usize,
    pub h: f64,
    pub x0: [f64; 3],
    pub periodic: [bool; 3],
    pub aoff: [[f64; 3]; 3],
    pub eos: Eos,
    pub scheme: FluidScheme,
    pub xi: f64,
    pub cells: Vec<Metric>,
    pub verts: Vec<VMetric>,
    pub u: Vec<Cons5>,
    pub q: Vec<Prim5>,
    pub mag: Vec<f64>,
}

impl Domain {
    /// `active` cells per axis on [x0, x0 + active h), ghosts `scheme.ghost()` on each side.
    #[allow(clippy::too_many_arguments)]
    pub fn new(active: [usize; 3], h: f64, x0: [f64; 3], periodic: [bool; 3], aoff: [[f64; 3]; 3], eos: Eos, scheme: FluidScheme, prim: impl Fn([f64; 3]) -> Prim5, pot: impl Fn([f64; 3]) -> [f64; 3]) -> Self {
        let g = scheme.ghost();
        let dims = active.map(|n| n + 2 * g);
        let nc = dims[0] * dims[1] * dims[2];
        let nv = (dims[0] + 1) * (dims[1] + 1) * (dims[2] + 1);
        let vm = VMetric { g: [1.0, 0.0, 0.0, 1.0, 0.0, 1.0], sqrtg: 1.0, alpha: 1.0, beta: [0.0; 3] };
        let mut d = Self { dims, g, h, x0, periodic, aoff, eos, scheme, xi: 0.0, cells: vec![flat(); nc], verts: vec![vm; nv], u: vec![[0.0; 5]; nc], q: vec![[0.0; 5]; nc], mag: vec![0.0; 4 * nv] };
        // A_k at its edge's centre: the cell centre along k, vertices otherwise
        for p in 0..nv {
            let c = d.block().vert_of_pub(p);
            for k in 0..3 {
                let x: [f64; 3] = std::array::from_fn(|a| d.x0[a] + (c[a] as f64 - g as f64 + if a == k { 0.5 } else { 0.0 }) * h);
                d.mag[k * nv + p] = pot(x)[k];
            }
        }
        for p in 0..nc {
            let c = d.block().cell_of_pub(p);
            let x: [f64; 3] = std::array::from_fn(|a| d.x0[a] + (c[a] as f64 - g as f64 + 0.5) * h);
            d.q[p] = prim(x);
        }
        let bt = d.block().face_fields(&d.mag);
        let bc = d.block().cell_fields(&bt);
        let val = Atmosphere::default().valencia(&d.eos, 1e-12);
        for p in 0..nc {
            d.u[p] = val.to_cons_mhd(&d.cells[p], &d.q[p], &bc[p]);
        }
        d
    }

    pub fn block(&self) -> Block<'_> {
        let g = self.g;
        Block { dims: self.dims, lo: [g; 3], hi: self.dims.map(|n| n - g), h: self.h, cells: &self.cells, verts: &self.verts, coupling: Default::default(), scheme: self.scheme, xi: self.xi }
    }

    /// The periodic ghosts of u and of the magnetic state.
    fn fill(&mut self) {
        let (g, dims) = (self.g, self.dims);
        let nv = (dims[0] + 1) * (dims[1] + 1) * (dims[2] + 1);
        for a in 0..3 {
            if !self.periodic[a] {
                continue;
            }
            let n = dims[a] - 2 * g;
            let wrap = |i: usize| -> (usize, i64) {
                let k = i as i64 - g as i64;
                let m = k.div_euclid(n as i64);
                ((g as i64 + k.rem_euclid(n as i64)) as usize, m)
            };
            for p in 0..self.u.len() {
                let c = self.block().cell_of_pub(p);
                let (w, m) = wrap(c[a]);
                if m != 0 {
                    let mut s = c;
                    s[a] = w;
                    self.u[p] = self.u[self.block().cidx(s)];
                    self.q[p] = self.q[self.block().cidx(s)];
                }
            }
            for p in 0..nv {
                let c = self.block().vert_of_pub(p);
                let (w, m) = wrap(c[a]);
                if m != 0 {
                    let mut s = c;
                    s[a] = w;
                    let sp = self.block().vidx(s);
                    for k in 0..4 {
                        let off = if k < 3 { m as f64 * self.aoff[a][k] } else { 0.0 };
                        self.mag[k * nv + p] = self.mag[k * nv + sp] + off;
                    }
                }
            }
        }
    }

    /// The primitives of every cell (and the cell fields) from u and the magnetic state.
    fn recover(&mut self, u: &[Cons5], mag: &[f64]) -> (Vec<Field3>, Vec<Field3>) {
        let bt = self.block().face_fields(mag);
        let bc = self.block().cell_fields(&bt);
        let val = Atmosphere::default().valencia(&self.eos, 1e-12);
        for p in 0..u.len() {
            self.q[p] = val.to_prim_mhd(&self.cells[p], &u[p], &bc[p], &self.q[p]).unwrap_or_else(|e| panic!("cell {p}: {e}"));
        }
        (bt, bc)
    }

    fn rates(&mut self, u: &[Cons5], mag: &[f64], dt: f64) -> (Vec<Cons5>, Vec<f64>) {
        let (bt, bc) = self.recover(u, mag);
        let val = Atmosphere::default().valencia(&self.eos, 1e-12);
        let q = self.q.clone();
        let (ku, km, _, _, _) = self.block().rates(&val, &q, &bc, &bt, u, mag, &[], &[], dt / self.h);
        (ku, km)
    }

    pub fn step(&mut self, dt: f64) {
        let comb = |a: f64, x: &[Cons5], b: f64, y: &[Cons5], c: f64, k: &[Cons5]| -> Vec<Cons5> { x.iter().zip(y).zip(k).map(|((x, y), k)| std::array::from_fn(|v| a * x[v] + b * y[v] + c * k[v])).collect() };
        let combm = |a: f64, x: &[f64], b: f64, y: &[f64], c: f64, k: &[f64]| -> Vec<f64> { x.iter().zip(y).zip(k).map(|((x, y), k)| a * x + b * y + c * k).collect() };
        let (u0, m0) = (self.u.clone(), self.mag.clone());
        let (k0, l0) = self.rates(&u0, &m0, dt);
        self.u = comb(1.0, &u0, 0.0, &u0, dt, &k0);
        self.mag = combm(1.0, &m0, 0.0, &m0, dt, &l0);
        self.fill();
        let (u1, m1) = (self.u.clone(), self.mag.clone());
        let (k1, l1) = self.rates(&u1, &m1, dt);
        self.u = comb(0.75, &u0, 0.25, &u1, 0.25 * dt, &k1);
        self.mag = combm(0.75, &m0, 0.25, &m1, 0.25 * dt, &l1);
        self.fill();
        let (u2, m2) = (self.u.clone(), self.mag.clone());
        let (k2, l2) = self.rates(&u2, &m2, dt);
        self.u = comb(1.0 / 3.0, &u0, 2.0 / 3.0, &u2, 2.0 / 3.0 * dt, &k2);
        self.mag = combm(1.0 / 3.0, &m0, 2.0 / 3.0, &m2, 2.0 / 3.0 * dt, &l2);
        self.fill();
        let (u, m) = (self.u.clone(), self.mag.clone());
        self.recover(&u, &m);
    }

    pub fn run(&mut self, t_end: f64, cfl: f64) {
        let mut t = 0.0;
        while t < t_end - 1e-12 {
            let dt = (cfl * self.h).min(t_end - t);
            self.step(dt);
            t += dt;
        }
    }

    /// The cell fields now.
    pub fn fields(&self) -> Vec<Field3> {
        let bt = self.block().face_fields(&self.mag);
        self.block().cell_fields(&bt)
    }

    /// max |∇·B̃| over the active cells, and max |B̃| over the faces (to scale it).
    pub fn divergence(&self) -> (f64, f64) {
        let b = self.block();
        let bt = b.face_fields(&self.mag);
        let mut dmax = 0.0f64;
        let mut bmax = 0.0f64;
        for p in 0..self.u.len() {
            let c = b.cell_of_pub(p);
            if (0..3).all(|a| (self.g..self.dims[a] - self.g).contains(&c[a])) {
                dmax = dmax.max(b.divergence(&bt, c).abs());
                bmax = bmax.max(bt[b.vidx(c)].iter().fold(0.0f64, |m, x| m.max(x.abs())));
            }
        }
        (dmax, bmax)
    }

    /// The active cells' centres along x (other indices at the first active cell) with their values.
    pub fn line(&self) -> Vec<(f64, usize)> {
        let g = self.g;
        (g..self.dims[0] - g).map(|i| (self.x0[0] + (i as f64 - g as f64 + 0.5) * self.h, self.block().cidx([i, g, g]))).collect()
    }
}

impl Block<'_> {
    fn cell_of_pub(&self, p: usize) -> [usize; 3] {
        let (dy, dz) = (self.dims[1], self.dims[2]);
        [p / (dy * dz), (p / dz) % dy, p % dz]
    }

    fn vert_of_pub(&self, p: usize) -> [usize; 3] {
        let (dy, dz) = (self.dims[1] + 1, self.dims[2] + 1);
        [p / (dy * dz), (p / dz) % dy, p % dz]
    }
}

fn mc_hlle() -> FluidScheme {
    FluidScheme::default()
}

/// The large-amplitude circularly polarized Alfvén wave of Del Zanna, Zanotti, Bucciantini & Londrillo 2007 (A&A
/// 473, 11, arXiv:0704.3206, sec. 4.1): ρ = p = B₀ = η = 1, Γ = 4/3, B^y = ηB₀ cos kx, B^z = ηB₀ sin kx,
/// v^{y,z} = −v_A B^{y,z}/B₀ with the exact v_A of their eq. 85, on a periodic [0, 2π) (k = 1), one period
/// T = 2π/v_A. The L1 error of v^z against the initial state: second order with MC, the errors of the same size as
/// their Table 1's MC2 column (1-D: 3.63e-2, 7.14e-3, 1.55e-3, 3.69e-4 at N = 16 … 128). Their scheme is a
/// finite-difference one with an HLL-type flux; ours HLLE on finite volumes with the staggered field.
#[test]
fn alfven_wave_converges_at_second_order() {
    let (rho, p, b0, eta, gamma): (f64, f64, f64, f64, f64) = (1.0, 1.0, 1.0, 1.0, 4.0 / 3.0);
    let h_spec = 1.0 + gamma / (gamma - 1.0) * p / rho;
    let kk = rho * h_spec + b0 * b0 * (1.0 + eta * eta);
    let va2 = 2.0 * b0 * b0 / kk / (1.0 + (1.0 - (2.0 * eta * b0 * b0 / kk).powi(2)).sqrt());
    let va = va2.sqrt();
    let l = 2.0 * std::f64::consts::PI;
    let t_end = l / va;
    let published = [(16usize, 3.63e-2), (32, 7.14e-3), (64, 1.55e-3), (128, 3.69e-4)];
    let mut errs = Vec::new();
    for &(n, theirs) in &published {
        let h = l / n as f64;
        let prim = |x: [f64; 3]| {
            let (by, bz) = (eta * b0 * x[0].cos(), eta * b0 * x[0].sin());
            [rho, 0.0, -va * by / b0, -va * bz / b0, p]
        };
        // A_y = −ηB₀ cos(x), A_z = B₀ y − ηB₀ sin(x): B̃^x = B₀, B̃^y = ηB₀ cos x, B̃^z = ηB₀ sin x
        let pot = |x: [f64; 3]| [0.0, -eta * b0 * x[0].cos(), b0 * x[1] - eta * b0 * x[0].sin()];
        let mut aoff = [[0.0; 3]; 3];
        aoff[1][2] = b0 * h; // one active cell along y: L_y = h
        let mut d = Domain::new([n, 1, 1], h, [0.0; 3], [true; 3], aoff, Eos::GammaLaw(GammaLaw { gamma }), mc_hlle(), prim, pot);
        d.fill();
        d.run(t_end, 0.4);
        let err: f64 = d.line().iter().map(|&(x, p)| (d.q[p][3] - prim([x, 0.0, 0.0])[3]).abs() * h).sum::<f64>() / l;
        let (div, bmax) = d.divergence();
        println!("Alfven wave N = {n}: L1(v_z) = {err:.3e} (Del Zanna et al. 2007, MC2: {theirs:.2e}), max|div B| = {div:.1e} (|B| {bmax:.2})");
        assert!(div < 1e-12 * bmax / h);
        assert!(err < 1.5 * theirs, "N = {n}: {err} against {theirs}");
        errs.push(err);
    }
    for w in errs.windows(2).skip(1) {
        let order = (w[0] / w[1]).log2();
        println!("order {order:.2}");
        assert!(order > 1.8, "order {order}");
    }
}

/// The relativistic Brio–Wu shock tube, test 1 of Balsara 2001 (ApJS 132, 83; van Putten 1993): Γ = 2, B^x = 0.5,
/// left (ρ, p, B^y) = (1, 1, 1), right (0.125, 0.1, −1), on [0, 1] with the jump at 0.5, to t = 0.4, MC and HLLE,
/// Δt = 0.4 Δx. Against the exact solution of Giacomazzo & Rezzolla 2006 (J. Fluid Mech. 562, 223,
/// arXiv:gr-qc/0507102, Table 7): across the contact (at x = 0.5 + 0.2555 t) the total pressure 0.7062, v^x 0.2555
/// and B^y −0.4285 are continuous; the density is 0.7092 on its left and 0.2695 on its right. The numerical
/// solution has the compound wave the exact solver excludes by construction (Mignone & Bodo 2006, sec. 4.2.1), so
/// the plateaus are compared at a few per cent. The L1 differences of ρ from the solution on 1600 cells fall with
/// resolution (about first order: a solution with discontinuities; measured against 1600 cells: 1.74e-2, 8.76e-3,
/// 4.60e-3 on 100, 200, 400 cells). ∇·B stays at round-off, B^z at zero. Measured
/// (15 Dec 2026): at the contact on 1600 cells p_tot 0.7060, v^x 0.2554, B^y −0.4279, ρ 0.7078 | 0.2691; on 800
/// cells within 0.5% of these.
#[test]
fn brio_wu_shock_tube_against_the_exact_solution() {
    let gamma = 2.0;
    let bx = 0.5;
    let run = |n: usize| -> (Vec<(f64, Prim5, Field3)>, f64) {
        let h = 1.0 / n as f64;
        let prim = |x: [f64; 3]| {
            if x[0] < 0.5 { [1.0, 0.0, 0.0, 0.0, 1.0] } else { [0.125, 0.0, 0.0, 0.0, 0.1] }
        };
        // A_z = B^x y − ∫₀ˣ B^y: B̃^x = B^x, B̃^y = B^y
        let pot = |x: [f64; 3]| [0.0, 0.0, bx * x[1] - if x[0] < 0.5 { x[0] } else { 1.0 - x[0] }];
        let mut aoff = [[0.0; 3]; 3];
        aoff[1][2] = bx * h;
        let mut d = Domain::new([n, 1, 1], h, [0.0; 3], [false, true, true], aoff, Eos::GammaLaw(GammaLaw { gamma }), mc_hlle(), prim, pot);
        d.fill();
        d.run(0.4, 0.4);
        let b = d.fields();
        let (div, bmax) = d.divergence();
        assert!(div < 1e-12 * bmax / h, "div {div}");
        (d.line().iter().map(|&(x, p)| (x, d.q[p], b[p])).collect(), h)
    };
    let (fine, hf) = run(800);
    for (_, _, b) in &fine {
        assert_eq!(b[2], 0.0);
    }
    let at = |sol: &[(f64, Prim5, Field3)], x: f64| sol.iter().min_by(|a, b| (a.0 - x).abs().total_cmp(&(b.0 - x).abs())).copied().unwrap();
    let xc = 0.5 + 0.2555 * 0.4;
    let (_, q, b) = at(&fine, xc);
    let ptot = q[4] + 0.5 * ((b[0] * b[0] + b[1] * b[1] + b[2] * b[2]) * (1.0 - (q[1] * q[1] + q[2] * q[2])) + (b[0] * q[1] + b[1] * q[2]).powi(2));
    let (_, ql, _) = at(&fine, xc - 0.03);
    let (_, qr, _) = at(&fine, xc + 0.02);
    println!("Brio-Wu (800 cells) at the contact x = {xc:.4}: p_tot {ptot:.4} (exact 0.7062), v^x {:.4} (0.2555), B^y {:.4} (-0.4285); rho left {:.4} (0.7092), right {:.4} (0.2695)", q[1], b[1], ql[0], qr[0]);
    assert!((ptot / 0.7062 - 1.0).abs() < 0.03, "{ptot}");
    assert!((q[1] / 0.2555 - 1.0).abs() < 0.05, "{}", q[1]);
    assert!((b[1] / -0.4285 - 1.0).abs() < 0.05, "{}", b[1]);
    assert!((ql[0] / 0.7092 - 1.0).abs() < 0.05, "{}", ql[0]);
    assert!((qr[0] / 0.2695 - 1.0).abs() < 0.05, "{}", qr[0]);
    let mut errs = Vec::new();
    for n in [100usize, 200] {
        let (sol, h) = run(n);
        let e: f64 = sol.iter().map(|&(x, q, _)| (q[0] - at(&fine, x).1[0]).abs() * h).sum();
        println!("Brio-Wu N = {n}: L1(rho) against 800 cells {e:.3e}");
        errs.push(e);
    }
    let _ = hf;
    assert!((errs[0] / errs[1]).log2() > 0.6, "{errs:?}");
}

/// The field-loop advection of Gardiner & Stone 2005 (J. Comput. Phys. 205, 509) in the relativistic setting of
/// Beckwith & Stone 2011 (ApJS 193, 6, arXiv:1101.3573, sec. 4.2): A_z = A₀(R − r) for r ≤ R (A₀ = 10⁻³, R = 0.3)
/// on the periodic [−1, 1] × [−0.5, 0.5], ρ = 1, p = 3, Γ = 5/3, v = (0.2, 0.1, 0)/√6, Courant number 0.4, one
/// here on 64 × 32 cells to a quarter crossing (t = 0.5/v^x; the full crossing of their test takes four minutes:
/// it ends with the loop back in place, ∇·B̃ 9 × 10⁻¹⁹ against |B̃| 5 × 10⁻⁴, B^z = 0, 29% of the magnetic
/// energy left; 70% at 128 × 64, 86% at 256 × 128, and with PPM 80% and 92% at 64 × 32 and 128 × 64:
/// [`field_loop_energy_study`] and the guide's table). ∇·B stays at round-off (they: "∂_i B^i = 0 to machine accuracy"), B^z exactly zero ("|b_z|
/// remains exactly zero"), the loop moves with the flow, its magnetic energy decays by numerical dissipation (they
/// report |b| down by 6% after two crossings on 256 × 128 cells with HLLD; HLLE, which does not resolve the
/// Alfvén waves and diffuses with the fast speed, about nine times the advection speed here, on a grid four times
/// coarser loses much more).
#[test]
fn field_loop_keeps_div_b_at_round_off() {
    let (nx, ny) = (64usize, 32usize);
    let h = 2.0 / nx as f64;
    let s6 = 6f64.sqrt();
    let v = [0.2 / s6, 0.1 / s6, 0.0];
    let prim = |_: [f64; 3]| [1.0, v[0], v[1], v[2], 3.0];
    let (a0, r0) = (1e-3, 0.3);
    let pot = |x: [f64; 3]| {
        let r = (x[0] * x[0] + x[1] * x[1]).sqrt();
        [0.0, 0.0, if r <= r0 { a0 * (r0 - r) } else { 0.0 }]
    };
    let mut d = Domain::new([nx, ny, 1], h, [-1.0, -0.5, 0.0], [true; 3], [[0.0; 3]; 3], Eos::GammaLaw(GammaLaw { gamma: 5.0 / 3.0 }), mc_hlle(), prim, pot);
    d.fill();
    let energy = |d: &Domain| -> f64 {
        let b = d.fields();
        let g = d.g;
        let mut e = 0.0;
        for i in g..d.dims[0] - g {
            for j in g..d.dims[1] - g {
                let p = d.block().cidx([i, j, g]);
                e += 0.5 * (b[p][0] * b[p][0] + b[p][1] * b[p][1]) * h * h;
            }
        }
        e
    };
    let e0 = energy(&d);
    let t_end = 0.5 / v[0];
    d.run(t_end, 0.4);
    let (div, bmax) = d.divergence();
    let e1 = energy(&d);
    let bz = d.fields().iter().fold(0.0f64, |m, b| m.max(b[2].abs()));
    // the loop's centre: the field-energy-weighted mean position
    let b = d.fields();
    let (mut cx, mut cy, mut w) = (0.0, 0.0, 0.0);
    for i in d.g..d.dims[0] - d.g {
        for j in d.g..d.dims[1] - d.g {
            let p = d.block().cidx([i, j, d.g]);
            let e = b[p][0] * b[p][0] + b[p][1] * b[p][1];
            cx += e * (-1.0 + (i - d.g) as f64 * h + 0.5 * h);
            cy += e * (-0.5 + (j - d.g) as f64 * h + 0.5 * h);
            w += e;
        }
    }
    println!("field loop after a quarter crossing: max|div B| = {div:.1e} (max|B~| {bmax:.2e}, h {h}), max|B^z| = {bz:e}, magnetic energy {:.3} of the initial, centre ({:.3}, {:.3})", e1 / e0, cx / w, cy / w);
    assert!(div < 1e-11 * bmax / h);
    assert_eq!(bz, 0.0);
    assert!(e1 / e0 > 0.5 && e1 / e0 < 1.0, "{}", e1 / e0);
    // the loop's centre has moved with the flow by v t = (0.5, 0.25) (its y-extent wraps through the periodic
    // boundary, so only x is compared)
    assert!((cx / w - 0.5).abs() < 2.0 * h, "{}", cx / w);
    let _ = cy;
}

/// The field loop's magnetic energy against resolution and reconstruction (task of roadmap 0.10; slow, run by hand):
/// `NR_FIELD_LOOP = "nx reconstruction crossings"` (e.g. "128 mc 1"), the setting of
/// [`field_loop_keeps_div_b_at_round_off`] on nx × nx/2 cells, the magnetic energy E = ½ ∫ B² d²x relative to the
/// initial one printed at every quarter crossing (a crossing: t = 2/v^x = 24.49).
#[test]
#[ignore]
fn field_loop_energy_study() {
    let spec = std::env::var("NR_FIELD_LOOP").unwrap_or_else(|_| "64 mc 1".into());
    let w: Vec<&str> = spec.split_whitespace().collect();
    let nx: usize = w[0].parse().unwrap();
    let rec = crate::hydro::fluid_scheme::Reconstruction::parse(w[1]).unwrap();
    let crossings: f64 = w[2].parse().unwrap();
    let ny = nx / 2;
    let h = 2.0 / nx as f64;
    let s6 = 6f64.sqrt();
    let v = [0.2 / s6, 0.1 / s6, 0.0];
    let prim = |_: [f64; 3]| [1.0, v[0], v[1], v[2], 3.0];
    let (a0, r0) = (1e-3, 0.3);
    // the loop's centre at the origin, its copies one period away (the potential is periodic only up to them)
    let pot = |x: [f64; 3]| {
        let r = (x[0] * x[0] + x[1] * x[1]).sqrt();
        [0.0, 0.0, if r <= r0 { a0 * (r0 - r) } else { 0.0 }]
    };
    let scheme = FluidScheme { reconstruction: rec, ..Default::default() };
    let mut d = Domain::new([nx, ny, 1], h, [-1.0, -0.5, 0.0], [true; 3], [[0.0; 3]; 3], Eos::GammaLaw(GammaLaw { gamma: 5.0 / 3.0 }), scheme, prim, pot);
    d.fill();
    let energy = |d: &Domain| -> f64 {
        let b = d.fields();
        let g = d.g;
        let mut e = 0.0;
        for i in g..d.dims[0] - g {
            for j in g..d.dims[1] - g {
                let p = d.block().cidx([i, j, g]);
                e += 0.5 * (b[p][0] * b[p][0] + b[p][1] * b[p][1]) * h * h;
            }
        }
        e
    };
    let e0 = energy(&d);
    let crossing = 2.0 / v[0];
    let quarters = (4.0 * crossings).round() as usize;
    let start = std::time::Instant::now();
    for k in 1..=quarters {
        d.run(0.25 * crossing, 0.4);
        let (div, bmax) = d.divergence();
        println!(
            "field loop {nx}x{ny} {}: {:.2} crossings, E/E0 = {:.4}, sqrt(E/E0) = {:.4}, max|div B| {:.1e} of |B|/h, {:.0} s",
            rec.name(),
            0.25 * k as f64,
            energy(&d) / e0,
            (energy(&d) / e0).sqrt(),
            div / (bmax / h),
            start.elapsed().as_secs_f64()
        );
    }
}

/// The magnetised physics with a table (roadmap 0.10): the ideal gas p = (Γ − 1) ρ ε as a synthetic table
/// ([`crate::hydro::eos::tabulated::ideal_gas`], ε = a T e^{Y_e}: its interpolation exact to round-off) against the Γ-law,
/// for 3000 random magnetised states (ρ 10⁻⁸ … 10⁻³, ε 10⁻⁴ … 1, Y_e 0.05 … 0.5, b²/ρ 10⁻⁶ … 10, v up to 0.82) in
/// a curved metric, each state carrying its Y_e and T (from p by the table's inversion): the conserved variables, the
/// fluxes, the sources and the stress-energy agree to 10⁻¹² relative, and the table's magnetised recovery
/// (P(ρ, ε, Y_e) through the T inversion, T from the root's ε) returns the Γ-law's primitives to 10⁻¹² and T to
/// 10⁻¹². Round-off, not computationally equivalent: the table evaluates p and ε through ln, exp and the T inversion.
/// The characteristic speeds are the exception: the table's sound speed comes from its interpolated χ and κ, which are
/// not linear in the table's variables (bounded as the hydrodynamic check bounds c_s²).
#[test]
fn the_magnetised_physics_with_an_ideal_gas_table_is_the_gamma_laws() {
    let (gamma, a) = (5.0 / 3.0, 1e-2);
    let t: &'static crate::hydro::eos::tabulated::Table = Box::leak(Box::new(crate::hydro::eos::tabulated::ideal_gas(gamma, a, [61, 41, 13])));
    let tab = Eos::Tabulated(crate::hydro::eos::Tabulated::new(t, 1e-3, 0.1));
    let gl = Eos::GammaLaw(GammaLaw { gamma });
    let m = curved();
    let mut seed = 777u64;
    let mut rnd = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let vg = Atmosphere::default().valencia(&gl, 1e-14);
    let vt0 = Atmosphere::default().valencia(&tab, 1e-14);
    let rel = |x: f64, y: f64, s: f64| (x - y).abs() / s.max(1e-300);
    let mut worst = [0.0f64; 6];
    for _ in 0..3000 {
        let rho = 10f64.powf(-8.0 + 5.0 * rnd());
        let eps = 10f64.powf(-4.0 + 4.0 * rnd());
        let p = (gamma - 1.0) * rho * eps;
        let ye = 0.05 + 0.45 * rnd();
        let vmax = 0.98 * rnd();
        let dir = [rnd() - 0.5, rnd() - 0.5, rnd() - 0.5];
        let n = (dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]).sqrt();
        let v: [f64; 3] = std::array::from_fn(|i| vmax * dir[i] / n / 1.2);
        let sigma = 10f64.powf(-6.0 + 7.0 * rnd());
        let bdir = [rnd() - 0.5, rnd() - 0.5, rnd() - 0.5];
        let bn = (bdir[0] * bdir[0] + bdir[1] * bdir[1] + bdir[2] * bdir[2]).sqrt();
        let b: Field3 = std::array::from_fn(|i| (sigma * rho).sqrt() * bdir[i] / bn);
        let q = [rho, v[0], v[1], v[2], p];
        let lt = tab.lt_of_p(rho, p, ye);
        let vt = vt0.with_state(ye, lt, ye, lt);
        let (ug, ut) = (vg.to_cons_mhd(&m, &q, &b), vt.to_cons_mhd(&m, &q, &b));
        let us = ug.iter().fold(0.0f64, |s, x| s.max(x.abs()));
        for k in 0..5 {
            worst[0] = worst[0].max(rel(ug[k], ut[k], us));
        }
        for ax in 0..3 {
            let ((fg, lmg, lpg), (ft, lmt, lpt)) = (vg.flux_mhd(&m, &q, &b, ax), vt.flux_mhd(&m, &q, &b, ax));
            let fs = fg.iter().fold(0.0f64, |s, x| s.max(x.abs()));
            for k in 0..5 {
                worst[1] = worst[1].max(rel(fg[k], ft[k], fs));
            }
            worst[5] = worst[5].max(rel(lmg, lmt, 1.0)).max(rel(lpg, lpt, 1.0));
        }
        let (sg, st) = (vg.source_mhd(&m, &q, &b, &ug), vt.source_mhd(&m, &q, &b, &ug));
        let ss = sg.iter().fold(0.0f64, |s, x| s.max(x.abs()));
        let (eg, et) = (vg.stress_energy_mhd(&m, &q, &b), vt.stress_energy_mhd(&m, &q, &b));
        let es = eg.iter().fold(0.0f64, |s, x| s.max(x.abs()));
        for k in 0..5 {
            worst[2] = worst[2].max(rel(sg[k], st[k], ss));
        }
        for k in 0..11 {
            worst[2] = worst[2].max(rel(eg[k], et[k], es));
        }
        // the recovery of the same conserved variables
        let guess = [rho, 0.0, 0.0, 0.0, p];
        let rg = vg.to_prim_mhd(&m, &ug, &b, &guess).unwrap();
        let (rt, lt_r, _) = vt0.with_state(ye, 0.0, ye, 0.0).to_prim_mhd_t(&m, &ug, &b, &guess, None).unwrap();
        for k in 0..5 {
            let scale = if k == 0 {
                rho
            } else if k == 4 {
                p * (1.0 + (ug[4] / m.sqrtg) / p)
            } else {
                1.0
            };
            worst[3] = worst[3].max(rel(rg[k], rt[k], scale));
        }
        worst[4] = worst[4].max(rel(lt_r.exp(), lt.exp(), lt.exp() * (1.0 + (ug[4] / m.sqrtg) / p)));
    }
    println!(
        "magnetised physics, ideal-gas table against the Gamma-law, 3000 states: largest relative difference conserved {:.1e}, fluxes {:.1e}, sources and stress-energy {:.1e}, recovered primitives {:.1e} (p relative to tau), T {:.1e}; characteristic speeds {:.1e} (the table's interpolation of chi, kappa)",
        worst[0], worst[1], worst[2], worst[3], worst[4], worst[5]
    );
    assert!(worst[..3].iter().all(|w| *w < 1e-12), "{worst:?}");
    assert!(worst[3] < 1e-12 && worst[4] < 1e-12, "{worst:?}");
    // the speeds take c_s² h = χ + p κ/ρ² from the table's χ = (Γ − 1)ε and κ = (Γ − 1)ρ, interpolated linearly in
    // (ln ρ, ln T, Y_e): exponential there, they err by about (Δ ln T)²/8 (Δ ln T = 0.29 here), as in the
    // hydrodynamic check of crate::hydro::eos::tabulated (c_s² to 3 × 10⁻²)
    assert!(worst[5] < 3e-2, "{worst:?}");
}

/// IllinoisGRMHD's limits after the magnetised recovery ([`MhdParams`], Etienne et al. 2015, sec. 3.4): a state
/// with W = 20 comes back with W = 10 exactly (to round-off) and its direction kept; a pressure below 0.9 P_cold is
/// raised to it, one above 100 P_cold is lowered to it only at low density; with the defaults off nothing changes.
#[test]
fn igm_limits_cap_w_and_bound_the_pressure() {
    let m = curved();
    let eos = Eos::GammaLaw(GammaLaw { gamma: 2.0 });
    let val = Atmosphere::default().valencia(&eos, 1e-10);
    let l = MhdParams { k_cold: 100.0, ..MhdParams::new(1.0) };
    let w_of = |q: &Prim5| {
        let vl = lower(&m.g, [q[1], q[2], q[3]]);
        1.0 / (1.0 - (q[1] * vl[0] + q[2] * vl[1] + q[3] * vl[2])).sqrt()
    };
    // W = 20 along a direction
    let dir = [0.3, -0.5, 0.2];
    let dl = lower(&m.g, dir);
    let n2 = dir[0] * dl[0] + dir[1] * dl[1] + dir[2] * dl[2];
    let v = (1.0 - 1.0 / 400.0f64).sqrt() / n2.sqrt();
    let rho = 1e-3;
    let pc = 100.0 * crate::hydro::eos::pow(rho, 2.0);
    let q = [rho, v * dir[0], v * dir[1], v * dir[2], pc];
    let (r, ch) = val.limit_mhd(&m, q, &l);
    println!("W 20 -> {:.15}; v ratios {:?}", w_of(&r), [r[1] / q[1], r[2] / q[2], r[3] / q[3]]);
    assert!(ch && (w_of(&r) - 10.0).abs() < 1e-11);
    assert!((r[1] / q[1] - r[2] / q[2]).abs() < 1e-15 && (r[1] / q[1] - r[3] / q[3]).abs() < 1e-15);
    // the pressure floor, at any density; the ceiling only below 100 ρ_atm
    let (r, ch) = val.limit_mhd(&m, [rho, 0.0, 0.0, 0.0, 0.5 * pc], &l);
    assert!(ch && r[4] == 0.9 * pc);
    let (r, ch) = val.limit_mhd(&m, [rho, 0.0, 0.0, 0.0, 500.0 * pc], &l);
    assert!(!ch && r[4] == 500.0 * pc);
    let low = 5e-9;
    let pl = 100.0 * crate::hydro::eos::pow(low, 2.0);
    let (r, ch) = val.limit_mhd(&m, [low, 0.0, 0.0, 0.0, 500.0 * pl], &l);
    assert!(ch && r[4] == 100.0 * pl);
    // off: unchanged
    assert_eq!(val.limit_mhd(&m, q, &MhdParams::plain(1.0)), (q, false));
    // without K the Γ-law has no cold curve: only the cap acts
    assert_eq!(val.limit_mhd(&m, [rho, 0.0, 0.0, 0.0, 0.5 * pc], &MhdParams::new(1.0)), ([rho, 0.0, 0.0, 0.0, 0.5 * pc], false));
}

/// Review 4.2 (16 Dec 2026): the magnetised path computes its own face fluxes and electric fields, so the collapse
/// safeguards of the hydrodynamic path (a flux that is not finite is zero; non-finite conserved variables are a failed
/// recovery) must hold here too. (1) One cell of a magnetised field loop holds a state that is subluminal in its own
/// metric but faster than light in the metric averaged to its faces (as next to a young black hole): before, its
/// faces' fluxes and the rates of the cells about it were NaN (12 face values and 14 rates with MC; from there the
/// velocities, and with them the electric fields and A_i, which nothing resets, the step after); now those faces
/// carry nothing and every rate is finite. (2) A low-density
/// cell whose field is not finite was silently made atmosphere by the magnetised recovery (its failure branch below
/// `reset_below`); now it is a failed recovery, as one with non-finite conserved variables.
#[test]
fn a_superluminal_cell_leaves_the_fluxes_and_the_field_finite() {
    let n = 12usize;
    let h = 1.0 / n as f64;
    let pot = |x: [f64; 3]| {
        let r = (x[0] * x[0] + x[1] * x[1]).sqrt();
        [0.0, 0.0, if r <= 0.3 { 1e-3 * (0.3 - r) } else { 0.0 }]
    };
    let prim = |_: [f64; 3]| [1.0, 0.05, 0.02, 0.0, 3.0];
    for scheme in [mc_hlle(), FluidScheme { reconstruction: crate::hydro::fluid_scheme::Reconstruction::WenoZ, ..FluidScheme::default() }] {
        let mut d = Domain::new([n, n, n], h, [-0.5; 3], [true; 3], [[0.0; 3]; 3], Eos::GammaLaw(GammaLaw { gamma: 5.0 / 3.0 }), scheme, prim, pot);
        d.fill();
        // one cell where γ_xx is a quarter of its neighbours' (√γ changing by factors from cell to cell, as next to
        // a young black hole) moving with v^x = 1.9: v² = 0.90 in its own metric, 2.3 in the metric averaged to its
        // x-faces
        let bad = d.block().cidx([d.g + n / 2, d.g + n / 2, d.g + n / 2]);
        let gb = [0.25, 0.0, 0.0, 1.0, 0.0, 1.0];
        d.cells[bad].g = gb;
        d.cells[bad].gi = crate::spacetime::z4c::inverse(&gb);
        d.cells[bad].sqrtg = crate::spacetime::z4c::det(&gb).sqrt();
        let b = d.block();
        let bt = b.face_fields(&d.mag);
        let bc = b.cell_fields(&bt);
        let mut q = d.q.clone();
        q[bad] = [1.0, 1.9, 0.0, 0.0, 3.0];
        let val = Atmosphere::default().valencia(&d.eos, 1e-12);
        let (ku, km, faces, _, _) = b.rates(&val, &q, &bc, &bt, &d.u, &d.mag, &[], &[], 0.4);
        let bad_u = ku.iter().flatten().filter(|v| !v.is_finite()).count();
        let bad_m = km.iter().filter(|v| !v.is_finite()).count();
        let bad_f = faces.iter().flatten().flatten().filter(|v| !v.is_finite()).count();
        let zeroed = faces[0][bad].iter().all(|v| *v == 0.0);
        println!("{:?}: one cell superluminal at its faces: {bad_f} face values, {bad_u} conserved rates, {bad_m} magnetic rates not finite; its low x-face zeroed: {zeroed}", scheme.reconstruction);
        assert_eq!((bad_f, bad_u, bad_m), (0, 0, 0));
        assert!(zeroed);
    }
    // (2) the recovery: a field or a state that is not finite is an error, also below reset_below
    let val = Atmosphere::default().valencia(&Eos::GammaLaw(GammaLaw { gamma: 5.0 / 3.0 }), 1e-10);
    let m = flat();
    let q = [1e-7, 0.0, 0.0, 0.0, 1e-9];
    let u = val.to_cons_mhd(&m, &q, &[1e-4, 0.0, 0.0]);
    assert!(val.to_prim_mhd(&m, &u, &[f64::NAN, 0.0, 0.0], &q).is_err());
    assert!(val.to_prim_mhd(&m, &[f64::NAN, u[1], u[2], u[3], u[4]], &[1e-4, 0.0, 0.0], &q).is_err());
    assert!(val.to_prim_mhd(&m, &u, &[1e-4, 0.0, 0.0], &q).is_ok());
}

/// The Alfvén wave along an oblique direction.
mod oblique;
mod star_defaults;
