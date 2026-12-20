//! The model problem of stage 2a: the massless scalar field on a fixed Kerr–Schild hole, at rest or moving by a
//! translation x = ξ + c(t) along x, on a uniform Cartesian grid with an excised sphere |ξ| < R_ex, and two closures of
//! the excision boundary (see `results/stage2a/README.md`):
//!
//! - **E1** ghost points inside the sphere, filled by extrapolation along the radial (normal) direction in the form of
//!   Szilágyi et al. (gr-qc/0612150, Eq. (extrap)): Σ_i (v^i D_{±i})^k u = 0 at the ghost point, v the displacement from
//!   the centre, D_± the one-sided first differences with the sign of v^i, applied from the outermost ghost inwards
//!   (k = 3 is theirs, quadratic; k = 4 cubic); centred stencils and dissipation everywhere outside;
//! - **E3** buffered staircase excision: the points inside the sphere are not used, the GH branch's one-sided and biased
//!   fourth-order stencils next to them, dissipation only where three evolved points lie on both sides, and points the
//!   surface uncovers filled by cubic ("fourth-order") extrapolation along the grid line most nearly normal; no
//!   outflow check.
//!
//! Interior: fourth-order differences (the GH branch's stencils), the second derivatives γ^ij ∂_i∂_jψ with the narrow
//! D2 on the diagonal and D1·D1 for the mixed terms, ∂_i(β^i P) as the difference of the product, (∂_iγ^ij) from the
//! analytic γ^ij by the same differences; RK4; Kreiss–Oliger σ h⁵(D₊D₋)³/64 on ψ and P as the GH branch.
//! The mask is frozen during a step and updated at full steps (the plan's M2). Outer boundary: three layers set to the
//! exact stationary field, and a sponge (relaxation to the exact field) in the outer `sponge_w` of the box.
//!
//! Symmetry: Kerr with spin along z is invariant under z → −z (H and l_x, l_y even, l_z odd), the hole moves along x
//! and the data are even in z, so only z ≥ 0 is evolved; three mirror layers z = −h, −2h, −3h copy ψ and P from +z.

use crate::kerr::Kerr;
use crate::stencils::{first, left, right, second};
use rayon::prelude::*;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Closure {
    /// Normal-direction ghost fill with the k-th difference set to zero (k = 3: Szilágyi et al.).
    E1 { k: u32 },
    /// Buffered staircase with one-sided stencils and cubic extrapolation into uncovered points.
    E3,
}

#[derive(Clone, Debug)]
pub struct Params {
    pub kerr: Kerr,
    /// h = 1/n_per_m (in units of M).
    pub n_per_m: usize,
    /// The grids share the points at multiples of 1/common (n_per_m is a multiple of it, `half` too).
    pub common: usize,
    /// Box half-width in x and y; z runs from 0 to `half`.
    pub half: f64,
    /// Radius of the excised sphere.
    pub r_ex: f64,
    /// The hole's centre: (A sin ωt, 0, 0).
    pub osc_amp: f64,
    pub osc_omega: f64,
    pub sigma_ko: f64,
    pub courant: f64,
    pub closure: Closure,
    /// Gaussian shell added to ψ at t = 0: A exp(−(R − R₀)²/w²)(1 + 0.3 (x + y)/R), R the distance from the box centre.
    pub pulse_amp: f64,
    pub pulse_r0: f64,
    pub pulse_w: f64,
    pub sponge_w: f64,
    pub sponge_sigma: f64,
}

pub const EXCISED: u8 = 0;
pub const EVOLVED: u8 = 1;
pub const GHOST: u8 = 2;
pub const BOUNDARY: u8 = 3;
pub const MIRROR: u8 = 4;
const NB: usize = 3;
/// Points nearer the centre than this have no background (the ring singularity is at R = a, Schwarzschild's at 0);
/// never read.
fn r_min(kerr: &Kerr) -> f64 {
    if kerr.a == 0.0 { 0.2 } else { 0.75 }
}
/// Full availability: three usable points on both sides along every axis.
const FULLC: u16 = 0xfff;

/// Diagnostics of the error e = ψ − ψ_s, P − P_s at one time (sums weighted for the mirror half).
#[derive(Clone, Copy, Debug, Default)]
pub struct Diag {
    pub t: f64,
    /// RMS and max of e_ψ and RMS of e_P over evolved points with |ξ| ≥ 2.5 outside the sponge.
    pub far_rms: f64,
    pub far_max: f64,
    pub far_rms_p: f64,
    /// Energy-like norm h³ Σ (e_P² + |Dψ − ∇ψ_s|²) over evolved points outside the horizon (r > r₊).
    pub energy: f64,
    /// max |e_ψ| and max |ψ| over evolved points outside the horizon.
    pub out_max: f64,
    pub out_psi_max: f64,
    /// max |e_ψ| over evolved points with |ξ| < 2.5 (next to the excision).
    pub near_max: f64,
    /// Points uncovered so far, and uncovered points whose fill lacked a full stencil.
    pub uncovered: usize,
    pub fill_short: usize,
}

pub struct Sim {
    pub p: Params,
    pub n: usize,
    pub nz: usize,
    pub h: f64,
    pub dt: f64,
    pub t: f64,
    pub steps: usize,
    pub psi: Vec<f64>,
    pub pi: Vec<f64>,
    pub kind: Vec<u8>,
    code: Vec<u16>,
    coef: Vec<[f64; 10]>,
    divg: Vec<[f64; 3]>,
    coef_t: f64,
    sponge: Vec<(usize, f64)>,
    sponge_target: Vec<(f64, f64)>,
    boundary: Vec<usize>,
    boundary_target: Vec<(f64, f64)>,
    mirror: Vec<(usize, usize)>,
    ghosts: Vec<usize>,
    centre_mask: [f64; 3],
    pub uncovered: usize,
    pub fill_short: usize,
    s_psi: Vec<f64>,
    s_pi: Vec<f64>,
    k_psi: Vec<f64>,
    k_pi: Vec<f64>,
    a_psi: Vec<f64>,
    a_pi: Vec<f64>,
    bp: Vec<[f64; 3]>,
    /// Seconds spent in the right-hand sides, in prepare (boundary, ghosts, background) and in the mask updates.
    pub timing: [f64; 3],
}

impl Sim {
    pub fn new(p: Params) -> Sim {
        let h = 1.0 / p.n_per_m as f64;
        // the evolved box is |x|, |y| ≤ half, 0 ≤ z ≤ half on every grid; the boundary layers lie outside it
        let n = (2.0 * p.half * p.n_per_m as f64).round() as usize + 1 + 2 * NB;
        let nz = (p.half * p.n_per_m as f64).round() as usize + 1 + 2 * NB;
        let np = n * n * nz;
        let dt = p.courant * h;
        let mut s = Sim {
            n,
            nz,
            h,
            dt,
            t: 0.0,
            steps: 0,
            psi: vec![0.0; np],
            pi: vec![0.0; np],
            kind: vec![EVOLVED; np],
            code: vec![0; np],
            coef: vec![[0.0; 10]; np],
            divg: vec![[0.0; 3]; np],
            coef_t: f64::NAN,
            sponge: Vec::new(),
            sponge_target: Vec::new(),
            boundary: Vec::new(),
            boundary_target: Vec::new(),
            mirror: Vec::new(),
            ghosts: Vec::new(),
            centre_mask: [0.0; 3],
            uncovered: 0,
            fill_short: 0,
            s_psi: vec![0.0; np],
            s_pi: vec![0.0; np],
            k_psi: vec![0.0; np],
            k_pi: vec![0.0; np],
            a_psi: vec![0.0; np],
            a_pi: vec![0.0; np],
            bp: vec![[0.0; 3]; np],
            timing: [0.0; 3],
            p,
        };
        let (w, l) = (s.p.sponge_w, s.p.half);
        for i in 0..n {
            for j in 0..n {
                for k in 0..nz {
                    let q = s.idx(i, j, k);
                    if k < NB {
                        s.kind[q] = MIRROR;
                        s.mirror.push((q, s.idx(i, j, 2 * NB - k)));
                        continue;
                    }
                    if i < NB || i >= n - NB || j < NB || j >= n - NB || k >= nz - NB {
                        s.kind[q] = BOUNDARY;
                        s.boundary.push(q);
                        continue;
                    }
                    let x = s.pos(q);
                    let mut sig = 0.0;
                    for xa in x {
                        let u = ((xa.abs() - (l - w)) / w).max(0.0);
                        sig += u.powi(6);
                    }
                    if sig > 0.0 {
                        s.sponge.push((q, s.p.sponge_sigma * sig));
                    }
                }
            }
        }
        s.sponge_target = vec![(0.0, 0.0); s.sponge.len()];
        s.boundary_target = vec![(0.0, 0.0); s.boundary.len()];
        let c = s.centre(0.0);
        s.set_mask(c, true);
        let kerr = s.p.kerr;
        let (amp, r0, pw) = (s.p.pulse_amp, s.p.pulse_r0, s.p.pulse_w);
        let pos: Vec<[f64; 3]> = (0..np).map(|q| s.pos(q)).collect();
        s.psi.par_iter_mut().zip(s.pi.par_iter_mut()).enumerate().for_each(|(q, (ps, pp))| {
            let x = pos[q];
            let xi = [x[0] - c[0], x[1] - c[1], x[2] - c[2]];
            if (xi[0] * xi[0] + xi[1] * xi[1] + xi[2] * xi[2]).sqrt() < r_min(&kerr) {
                return;
            }
            let (e, ep) = kerr.exact(xi[0], xi[1], xi[2]);
            let rg = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            let g = amp * (-(rg - r0).powi(2) / (pw * pw)).exp() * (1.0 + 0.3 * (x[0] + x[1]) / rg.max(1e-12));
            *ps = e + g;
            *pp = ep;
        });
        s
    }

    #[inline]
    pub fn idx(&self, i: usize, j: usize, k: usize) -> usize {
        (i * self.n + j) * self.nz + k
    }

    #[inline]
    fn strides(&self) -> [usize; 3] {
        [self.n * self.nz, self.nz, 1]
    }

    #[inline]
    pub fn pos(&self, q: usize) -> [f64; 3] {
        let (n, nz) = (self.n, self.nz);
        let (i, j, k) = (q / (n * nz), (q / nz) % n, q % nz);
        let o = self.origin();
        [o[0] + i as f64 * self.h, o[1] + j as f64 * self.h, o[2] + k as f64 * self.h]
    }

    /// Position of the point (0, 0, 0).
    #[inline]
    pub fn origin(&self) -> [f64; 3] {
        let e = NB as f64 * self.h;
        [-self.p.half - e, -self.p.half - e, -e]
    }

    pub fn centre(&self, t: f64) -> [f64; 3] {
        [self.p.osc_amp * (self.p.osc_omega * t).sin(), 0.0, 0.0]
    }

    pub fn velocity(&self, t: f64) -> [f64; 3] {
        [self.p.osc_amp * self.p.osc_omega * (self.p.osc_omega * t).cos(), 0.0, 0.0]
    }

    fn moving(&self) -> bool {
        self.p.osc_amp != 0.0
    }

    fn usable(&self, kd: u8) -> bool {
        match self.p.closure {
            Closure::E1 { .. } => kd != EXCISED,
            Closure::E3 => kd != EXCISED && kd != GHOST,
        }
    }

    /// Recompute the kinds and availability codes around the centre `c` (everywhere if `all`); fills uncovered points
    /// (E3) and rebuilds the ghost list (E1).
    fn set_mask(&mut self, c: [f64; 3], all: bool) {
        let (n, nz, h) = (self.n, self.nz, self.h);
        let dims = [n, n, nz];
        let st = self.strides();
        let r_ex = self.p.r_ex;
        let ghost_depth = 3.5 * h;
        let origin = self.origin();
        let reach = r_ex + 6.0 * h;
        let (mut lo, mut hi) = ([0usize; 3], [n - 1, n - 1, nz - 1]);
        if !all {
            for a in 0..3 {
                let m0 = self.centre_mask[a].min(c[a]) - reach;
                let m1 = self.centre_mask[a].max(c[a]) + reach;
                lo[a] = ((m0 - origin[a]) / h).floor().max(0.0) as usize;
                hi[a] = (((m1 - origin[a]) / h).ceil() as usize).min(dims[a] - 1);
            }
        }
        let mut newly = Vec::new();
        let mut ghosts: Vec<(f64, usize)> = Vec::new();
        for i in lo[0]..=hi[0] {
            for j in lo[1]..=hi[1] {
                for k in lo[2]..=hi[2] {
                    let q = self.idx(i, j, k);
                    if self.kind[q] == BOUNDARY || self.kind[q] == MIRROR {
                        continue;
                    }
                    let x = self.pos(q);
                    let d = ((x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2)).sqrt();
                    let nk = if d >= r_ex {
                        EVOLVED
                    } else if matches!(self.p.closure, Closure::E1 { .. }) && d > r_ex - ghost_depth {
                        GHOST
                    } else {
                        EXCISED
                    };
                    if nk == EVOLVED && self.kind[q] != EVOLVED && !all {
                        newly.push(q);
                    }
                    if nk == GHOST {
                        ghosts.push((d, q));
                    }
                    self.kind[q] = nk;
                }
            }
        }
        if !all && !ghosts.is_empty() {
            // ghosts outside the box cannot exist (the box covers the sphere and its band)
        }
        self.uncovered += newly.len();
        if self.p.closure == Closure::E3 {
            for &q in &newly {
                self.kind[q] = EXCISED;
            }
            for &q in &newly {
                let x = self.pos(q);
                let xi = [x[0] - c[0], x[1] - c[1], x[2] - c[2]];
                let a = (0..3).max_by(|&u, &v| xi[u].abs().partial_cmp(&xi[v].abs()).unwrap()).unwrap();
                let sgn: isize = if xi[a] > 0.0 { 1 } else { -1 };
                let nb = |m: isize| (q as isize + m * sgn * st[a] as isize) as usize;
                if !(1..=4).all(|m| self.kind[nb(m)] == EVOLVED || self.kind[nb(m)] == BOUNDARY) {
                    self.fill_short += 1;
                }
                let w = [4.0, -6.0, 4.0, -1.0];
                let (mut vp, mut vq) = (0.0, 0.0);
                for m in 1..=4 {
                    vp += w[m - 1] * self.psi[nb(m as isize)];
                    vq += w[m - 1] * self.pi[nb(m as isize)];
                }
                self.psi[q] = vp;
                self.pi[q] = vq;
            }
            for &q in &newly {
                self.kind[q] = EVOLVED;
            }
        }
        // availability codes (box widened by 3)
        let clo = [lo[0].saturating_sub(3), lo[1].saturating_sub(3), lo[2].saturating_sub(3)];
        let chi = [(hi[0] + 3).min(n - 1), (hi[1] + 3).min(n - 1), (hi[2] + 3).min(nz - 1)];
        for i in clo[0]..=chi[0] {
            for j in clo[1]..=chi[1] {
                for k in clo[2]..=chi[2] {
                    let q = self.idx(i, j, k);
                    if !self.usable(self.kind[q]) {
                        self.code[q] = 0;
                        continue;
                    }
                    let ijk = [i, j, k];
                    let mut code = 0u16;
                    for a in 0..3 {
                        let mut l = 0;
                        while l < 3 && ijk[a] > l && self.usable(self.kind[q - (l + 1) * st[a]]) {
                            l += 1;
                        }
                        let mut r = 0;
                        while r < 3 && ijk[a] + r + 1 < dims[a] && self.usable(self.kind[q + (r + 1) * st[a]]) {
                            r += 1;
                        }
                        code |= ((l | (r << 2)) as u16) << (4 * a);
                    }
                    self.code[q] = code;
                }
            }
        }
        if matches!(self.p.closure, Closure::E1 { .. }) {
            ghosts.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
            self.ghosts = ghosts.into_iter().map(|v| v.1).collect();
        }
        self.centre_mask = c;
    }

    /// Background coefficients, sponge and boundary targets at time t.
    fn background_at(&mut self, t: f64) {
        if self.coef_t == t {
            return;
        }
        let first_time = self.coef_t.is_nan();
        self.coef_t = t;
        if !first_time && !self.moving() {
            return;
        }
        let c = self.centre(t);
        let u = self.velocity(t);
        let kerr = self.p.kerr;
        let rmin = r_min(&kerr);
        let (n, nz, h) = (self.n, self.nz, self.h);
        let origin = self.origin();
        let xi_of = move |q: usize| {
            let (i, j, k) = (q / (n * nz), (q / nz) % n, q % nz);
            [origin[0] + i as f64 * h - c[0], origin[1] + j as f64 * h - c[1], origin[2] + k as f64 * h - c[2]]
        };
        self.coef.par_chunks_mut(n * nz).enumerate().for_each(|(i, slab)| {
            for (jk, cf) in slab.iter_mut().enumerate() {
                let xi = xi_of(i * n * nz + jk);
                if xi[0] * xi[0] + xi[1] * xi[1] + xi[2] * xi[2] < rmin * rmin {
                    *cf = [0.0; 10];
                    continue;
                }
                let bg = kerr.background(xi[0], xi[1], xi[2]);
                *cf = [bg.a0, bg.beta[0] - u[0], bg.beta[1] - u[1], bg.beta[2] - u[2], bg.gup[0], bg.gup[1], bg.gup[2], bg.gup[3], bg.gup[4], bg.gup[5]];
            }
        });
        let coef = &self.coef;
        let i12h = 1.0 / (12.0 * h);
        let st = [n * nz, nz, 1];
        self.divg.par_chunks_mut(n * nz).enumerate().for_each(|(i, slab)| {
            for (jk, dv) in slab.iter_mut().enumerate() {
                let (j, k) = (jk / nz, jk % nz);
                if i < 2 || j < 2 || k < 2 || i + 2 >= n || j + 2 >= n || k + 2 >= nz {
                    *dv = [0.0; 3];
                    continue;
                }
                let q = i * n * nz + jk;
                const G: [[usize; 3]; 3] = [[4, 5, 6], [5, 7, 8], [6, 8, 9]];
                let mut out = [0.0; 3];
                for (jj, o) in out.iter_mut().enumerate() {
                    let mut s = 0.0;
                    for (ii, &sa) in st.iter().enumerate() {
                        let g = G[ii][jj];
                        s += coef[q - 2 * sa][g] - 8.0 * coef[q - sa][g] + 8.0 * coef[q + sa][g] - coef[q + 2 * sa][g];
                    }
                    *o = s * i12h;
                }
                *dv = out;
            }
        });
        let sp = &self.sponge;
        self.sponge_target.par_iter_mut().enumerate().for_each(|(m, tg)| {
            let xi = xi_of(sp[m].0);
            *tg = kerr.exact(xi[0], xi[1], xi[2]);
        });
        let bd = &self.boundary;
        self.boundary_target.par_iter_mut().enumerate().for_each(|(m, tg)| {
            let xi = xi_of(bd[m]);
            *tg = kerr.exact(xi[0], xi[1], xi[2]);
        });
    }

    fn prepare(&mut self, which: u8, t: f64) {
        let t0 = std::time::Instant::now();
        self.prepare_inner(which, t);
        self.timing[1] += t0.elapsed().as_secs_f64();
    }

    /// Boundary layers, (E1) ghost points and mirror layers of the state (0: main, 1: stage) at time t.
    fn prepare_inner(&mut self, which: u8, t: f64) {
        self.background_at(t);
        let st = self.strides();
        let origin = self.origin();
        let (psi, pi) = if which == 0 { (&mut self.psi, &mut self.pi) } else { (&mut self.s_psi, &mut self.s_pi) };
        for (m, &q) in self.boundary.iter().enumerate() {
            psi[q] = self.boundary_target[m].0;
            pi[q] = self.boundary_target[m].1;
        }
        if let Closure::E1 { k } = self.p.closure {
            let c = self.centre_mask;
            let w: &[f64] = match k {
                2 => &[2.0, -1.0],
                3 => &[3.0, -3.0, 1.0],
                4 => &[4.0, -6.0, 4.0, -1.0],
                _ => panic!("k = {k} not supported"),
            };
            let (n, nz, h) = (self.n, self.nz, self.h);
            for &q in &self.ghosts {
                let (i, j, kk) = (q / (n * nz), (q / nz) % n, q % nz);
                let xi = [origin[0] + i as f64 * h - c[0], origin[1] + j as f64 * h - c[1], origin[2] + kk as f64 * h - c[2]];
                let (mut np, mut nq, mut den) = (0.0, 0.0, 0.0);
                for a in 0..3 {
                    if xi[a].abs() < 1e-12 {
                        continue;
                    }
                    let sa = st[a] as isize * if xi[a] > 0.0 { 1 } else { -1 };
                    let wt = xi[a].abs().powi(3);
                    let (mut ep, mut eq) = (0.0, 0.0);
                    for (m, &wm) in w.iter().enumerate() {
                        let r = (q as isize + (m as isize + 1) * sa) as usize;
                        ep += wm * psi[r];
                        eq += wm * pi[r];
                    }
                    np += wt * ep;
                    nq += wt * eq;
                    den += wt;
                }
                psi[q] = np / den;
                pi[q] = nq / den;
            }
        }
        for &(q, src) in &self.mirror {
            psi[q] = psi[src];
            pi[q] = pi[src];
        }
    }

    fn rhs(&mut self, which: u8) {
        let t0 = std::time::Instant::now();
        self.rhs_inner(which);
        self.timing[0] += t0.elapsed().as_secs_f64();
    }

    /// Right-hand side of the state `which` (0: main, 1: stage) into k_psi, k_pi.
    fn rhs_inner(&mut self, which: u8) {
        let (n, nz, h) = (self.n, self.nz, self.h);
        let slab = n * nz;
        let (psi, pi) = if which == 0 { (&self.psi, &self.pi) } else { (&self.s_psi, &self.s_pi) };
        let (kind, code, coef, divg) = (&self.kind, &self.code, &self.coef, &self.divg);
        let i12h = 1.0 / (12.0 * h);
        let i12h2 = 1.0 / (12.0 * h * h);
        let i144h2 = 1.0 / (144.0 * h * h);
        let ko = self.p.sigma_ko / (64.0 * h);
        let strides = [slab as isize, nz as isize, 1isize];
        self.bp.par_iter_mut().enumerate().for_each(|(q, b)| {
            let cf = &coef[q];
            *b = [cf[1] * pi[q], cf[2] * pi[q], cf[3] * pi[q]];
        });
        let bp = &self.bp;
        self.k_psi.par_chunks_mut(slab).zip(self.k_pi.par_chunks_mut(slab)).enumerate().for_each(|(i, (kp, kq))| {
            let base = i * slab;
            let mut jk = 0;
            while jk < slab {
                let q = base + jk;
                if kind[q] != EVOLVED {
                    kp[jk] = 0.0;
                    kq[jk] = 0.0;
                    jk += 1;
                    continue;
                }
                if code[q] == FULLC {
                    let row_end = (jk / nz + 1) * nz;
                    let mut e = jk + 1;
                    while e < row_end && kind[base + e] == EVOLVED && code[base + e] == FULLC {
                        e += 1;
                    }
                    for t in jk..e {
                        let qq = base + t;
                        let (a, b) = full_point(qq, strides, psi, pi, bp, &coef[qq], &divg[qq], i12h, i12h2, i144h2, ko);
                        kp[t] = a;
                        kq[t] = b;
                    }
                    jk = e;
                    continue;
                }
                let c = code[q] as u32;
                let qi = q as isize;
                let mut dpsi = [0.0; 3];
                let mut d2 = [0.0; 3];
                let mut dbp = 0.0;
                let mut diss_p = 0.0;
                let mut diss_q = 0.0;
                for a in 0..3 {
                    let (l, r) = (left(c, a), right(c, a));
                    let sa = strides[a];
                    let s1 = first(l, r);
                    for m in 0..s1.len {
                        let o = (qi + s1.off[m] as isize * sa) as usize;
                        dpsi[a] += s1.w[m] * psi[o];
                        dbp += s1.w[m] * bp[o][a];
                    }
                    let s2 = second(l, r);
                    for m in 0..s2.len {
                        d2[a] += s2.w[m] * psi[(qi + s2.off[m] as isize * sa) as usize];
                    }
                    if l == 3 && r == 3 {
                        let v = |f: &[f64], m: isize| f[(qi + m * sa) as usize];
                        diss_p += v(psi, 3) - 6.0 * v(psi, 2) + 15.0 * v(psi, 1) - 20.0 * v(psi, 0) + 15.0 * v(psi, -1) - 6.0 * v(psi, -2) + v(psi, -3);
                        diss_q += v(pi, 3) - 6.0 * v(pi, 2) + 15.0 * v(pi, 1) - 20.0 * v(pi, 0) + 15.0 * v(pi, -1) - 6.0 * v(pi, -2) + v(pi, -3);
                    }
                }
                for d in dpsi.iter_mut() {
                    *d *= i12h;
                }
                dbp *= i12h;
                for d in d2.iter_mut() {
                    *d *= i12h2;
                }
                // mixed second derivatives: D_a applied to D_b at the neighbours
                let mut mixed = [0.0; 3];
                for (mi, &(a, b)) in [(0usize, 1usize), (0, 2), (1, 2)].iter().enumerate() {
                    let sa = first(left(c, a), right(c, a));
                    let mut acc = 0.0;
                    for m in 0..sa.len {
                        let o = qi + sa.off[m] as isize * strides[a];
                        let cb = code[o as usize] as u32;
                        let sb = first(left(cb, b), right(cb, b));
                        let mut inner = 0.0;
                        for mm in 0..sb.len {
                            inner += sb.w[mm] * psi[(o + sb.off[mm] as isize * strides[b]) as usize];
                        }
                        acc += sa.w[m] * inner;
                    }
                    mixed[mi] = acc * i144h2;
                }
                let cf = &coef[q];
                let dg = &divg[q];
                kp[jk] = cf[0] * pi[q] + cf[1] * dpsi[0] + cf[2] * dpsi[1] + cf[3] * dpsi[2] + ko * diss_p;
                kq[jk] = dbp + cf[4] * d2[0] + cf[7] * d2[1] + cf[9] * d2[2] + 2.0 * (cf[5] * mixed[0] + cf[6] * mixed[1] + cf[8] * mixed[2]) + dg[0] * dpsi[0] + dg[1] * dpsi[1] + dg[2] * dpsi[2] + ko * diss_q;
                jk += 1;
            }
        });
        for (m, &(q, sig)) in self.sponge.iter().enumerate() {
            if self.kind[q] == EVOLVED {
                let (tp, tq) = self.sponge_target[m];
                self.k_psi[q] -= sig * (psi[q] - tp);
                self.k_pi[q] -= sig * (pi[q] - tq);
            }
        }
    }

    /// One RK4 step; the mask is updated afterwards.
    pub fn step(&mut self) {
        let (t, dt) = (self.t, self.dt);
        self.prepare(0, t);
        self.rhs(0);
        {
            let (ps, pq) = (&self.psi, &self.pi);
            let (kp, kq) = (&self.k_psi, &self.k_pi);
            self.a_psi.par_iter_mut().zip(self.s_psi.par_iter_mut()).enumerate().for_each(|(q, (a, s))| {
                *a = kp[q];
                *s = ps[q] + 0.5 * dt * kp[q];
            });
            self.a_pi.par_iter_mut().zip(self.s_pi.par_iter_mut()).enumerate().for_each(|(q, (a, s))| {
                *a = kq[q];
                *s = pq[q] + 0.5 * dt * kq[q];
            });
        }
        for (ts, fac) in [(t + 0.5 * dt, 0.5 * dt), (t + 0.5 * dt, dt)] {
            self.prepare(1, ts);
            self.rhs(1);
            let (ps, pq) = (&self.psi, &self.pi);
            let (kp, kq) = (&self.k_psi, &self.k_pi);
            self.a_psi.par_iter_mut().zip(self.s_psi.par_iter_mut()).enumerate().for_each(|(q, (a, s))| {
                *a += 2.0 * kp[q];
                *s = ps[q] + fac * kp[q];
            });
            self.a_pi.par_iter_mut().zip(self.s_pi.par_iter_mut()).enumerate().for_each(|(q, (a, s))| {
                *a += 2.0 * kq[q];
                *s = pq[q] + fac * kq[q];
            });
        }
        self.prepare(1, t + dt);
        self.rhs(1);
        {
            let (kp, kq, ap, aq) = (&self.k_psi, &self.k_pi, &self.a_psi, &self.a_pi);
            self.psi.par_iter_mut().enumerate().for_each(|(q, v)| *v += dt / 6.0 * (ap[q] + kp[q]));
            self.pi.par_iter_mut().enumerate().for_each(|(q, v)| *v += dt / 6.0 * (aq[q] + kq[q]));
        }
        self.steps += 1;
        self.t = self.steps as f64 * dt;
        let tn = self.t;
        // ghosts of the new state with the old mask (newly uncovered points keep their extrapolated values), then the mask
        self.prepare(0, tn);
        if self.moving() {
            let c = self.centre(tn);
            let t0 = std::time::Instant::now();
            self.set_mask(c, false);
            self.timing[2] += t0.elapsed().as_secs_f64();
            self.prepare(0, tn);
        }
    }

    /// Error diagnostics against the exact stationary field (meaningful once the pulse has gone).
    pub fn diag(&self) -> Diag {
        let c = self.centre(self.t);
        let kerr = self.p.kerr;
        let rp = kerr.r_plus();
        let (n, nz, h) = (self.n, self.nz, self.h);
        let i12h = 1.0 / (12.0 * h);
        let st = self.strides();
        let lim = self.p.half - self.p.sponge_w;
        let parts: Vec<[f64; 8]> = (0..n)
            .into_par_iter()
            .map(|i| {
                let mut acc = [0.0f64; 8];
                for jk in 0..n * nz {
                    let q = i * n * nz + jk;
                    if self.kind[q] != EVOLVED {
                        continue;
                    }
                    let x = self.pos(q);
                    let wgt = if x[2].abs() < 1e-12 { 1.0 } else { 2.0 };
                    let xi = [x[0] - c[0], x[1] - c[1], x[2] - c[2]];
                    let d = (xi[0] * xi[0] + xi[1] * xi[1] + xi[2] * xi[2]).sqrt();
                    let (es, eps) = kerr.exact(xi[0], xi[1], xi[2]);
                    let e = self.psi[q] - es;
                    let ep = self.pi[q] - eps;
                    if d >= 2.5 && x.iter().all(|v| v.abs() <= lim) {
                        acc[0] += wgt * e * e;
                        acc[1] += wgt;
                        acc[2] = acc[2].max(e.abs());
                        acc[3] += wgt * ep * ep;
                    }
                    if d < 2.5 {
                        acc[7] = acc[7].max(e.abs());
                    }
                    if kerr.r(xi[0], xi[1], xi[2]) > rp {
                        acc[5] = acc[5].max(e.abs());
                        acc[6] = acc[6].max(self.psi[q].abs());
                        let c0 = self.code[q] as u32;
                        if (0..3).all(|a| left(c0, a) >= 2 && right(c0, a) >= 2) {
                            let (_, g) = kerr.exact_grad(xi[0], xi[1], xi[2]);
                            let mut s = ep * ep;
                            for a in 0..3 {
                                let sa = st[a];
                                let dv = (self.psi[q - 2 * sa] - 8.0 * self.psi[q - sa] + 8.0 * self.psi[q + sa] - self.psi[q + 2 * sa]) * i12h;
                                s += (dv - g[a]).powi(2);
                            }
                            acc[4] += wgt * s * h * h * h;
                        }
                    }
                }
                acc
            })
            .collect();
        let mut t = [0.0f64; 8];
        for a in parts {
            t[0] += a[0];
            t[1] += a[1];
            t[2] = t[2].max(a[2]);
            t[3] += a[3];
            t[4] += a[4];
            t[5] = t[5].max(a[5]);
            t[6] = t[6].max(a[6]);
            t[7] = t[7].max(a[7]);
        }
        Diag {
            t: self.t,
            far_rms: (t[0] / t[1]).sqrt(),
            far_max: t[2],
            far_rms_p: (t[3] / t[1]).sqrt(),
            energy: t[4],
            out_max: t[5],
            out_psi_max: t[6],
            near_max: t[7],
            uncovered: self.uncovered,
            fill_short: self.fill_short,
        }
    }

    /// ψ, P and the kind at the points shared by all grids (multiples of 1/common, z ≥ 0): (counts mx, mz, values).
    pub fn common(&self) -> (usize, usize, Vec<f64>) {
        let s = self.p.n_per_m / self.p.common;
        let mx = (self.n - 1 - 2 * NB) / s + 1;
        let mz = (self.nz - 1 - 2 * NB) / s + 1;
        let mut out = Vec::with_capacity(3 * mx * mx * mz);
        for i in 0..mx {
            for j in 0..mx {
                for k in 0..mz {
                    let q = self.idx(NB + i * s, NB + j * s, NB + k * s);
                    out.push(self.psi[q]);
                    out.push(self.pi[q]);
                    out.push(self.kind[q] as f64);
                }
            }
        }
        (mx, mz, out)
    }

    /// The largest Σ_a (|β^a| + α√γ^aa) over evolved points (for the Courant factor).
    pub fn max_speed_sum(&mut self) -> f64 {
        self.background_at(self.t);
        let mut best: f64 = 0.0;
        for q in 0..self.kind.len() {
            if self.kind[q] != EVOLVED {
                continue;
            }
            let cf = &self.coef[q];
            let g = [cf[4], cf[7], cf[9]];
            let mut s = 0.0;
            for a in 0..3 {
                s += cf[1 + a].abs() + (cf[0] * g[a]).sqrt();
            }
            best = best.max(s);
        }
        best
    }
}

/// The right-hand side at a point with three usable points on both sides along every axis: centred stencils only.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn full_point(q: usize, st: [isize; 3], psi: &[f64], pi: &[f64], bp: &[[f64; 3]], cf: &[f64; 10], dg: &[f64; 3], i12h: f64, i12h2: f64, i144h2: f64, ko: f64) -> (f64, f64) {
    // SAFETY: a point with full availability has three usable points on both sides along every axis, so every offset
    // used here (at most 3 along an axis, 2 + 2 across two axes) stays inside the grid.
    let u = |o: isize| -> f64 { unsafe { *psi.get_unchecked((q as isize + o) as usize) } };
    let w = |o: isize| -> f64 { unsafe { *pi.get_unchecked((q as isize + o) as usize) } };
    let b = |o: isize, a: usize| -> f64 { unsafe { *bp.get_unchecked((q as isize + o) as usize).get_unchecked(a) } };
    let u0 = u(0);
    let w0 = w(0);
    let mut dpsi = [0.0; 3];
    let mut d2 = [0.0; 3];
    let mut dbp = 0.0;
    let mut dp = 0.0;
    let mut dq = 0.0;
    for a in 0..3 {
        let s = st[a];
        let (um1, up1, um2, up2, um3, up3) = (u(-s), u(s), u(-2 * s), u(2 * s), u(-3 * s), u(3 * s));
        dpsi[a] = (um2 - 8.0 * um1 + 8.0 * up1 - up2) * i12h;
        d2[a] = (-um2 + 16.0 * um1 - 30.0 * u0 + 16.0 * up1 - up2) * i12h2;
        dbp += b(-2 * s, a) - 8.0 * b(-s, a) + 8.0 * b(s, a) - b(2 * s, a);
        dp += up3 - 6.0 * up2 + 15.0 * up1 - 20.0 * u0 + 15.0 * um1 - 6.0 * um2 + um3;
        dq += w(3 * s) - 6.0 * w(2 * s) + 15.0 * w(s) - 20.0 * w0 + 15.0 * w(-s) - 6.0 * w(-2 * s) + w(-3 * s);
    }
    dbp *= i12h;
    const C: [f64; 4] = [1.0, -8.0, 8.0, -1.0];
    const O: [isize; 4] = [-2, -1, 1, 2];
    let mut mixed = [0.0; 3];
    for (mi, &(a, bb)) in [(0usize, 1usize), (0, 2), (1, 2)].iter().enumerate() {
        let mut acc = 0.0;
        for i in 0..4 {
            let oa = O[i] * st[a];
            let inner = u(oa - 2 * st[bb]) - 8.0 * u(oa - st[bb]) + 8.0 * u(oa + st[bb]) - u(oa + 2 * st[bb]);
            acc += C[i] * inner;
        }
        mixed[mi] = acc * i144h2;
    }
    let kp = cf[0] * w0 + cf[1] * dpsi[0] + cf[2] * dpsi[1] + cf[3] * dpsi[2] + ko * dp;
    let kq = dbp + cf[4] * d2[0] + cf[7] * d2[1] + cf[9] * d2[2] + 2.0 * (cf[5] * mixed[0] + cf[6] * mixed[1] + cf[8] * mixed[2]) + dg[0] * dpsi[0] + dg[1] * dpsi[1] + dg[2] * dpsi[2] + ko * dq;
    (kp, kq)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn params(n_per_m: usize, closure: Closure) -> Params {
        Params {
            kerr: Kerr { m: 1.0, a: 0.7 },
            n_per_m,
            common: 4,
            half: 4.0,
            r_ex: 1.3,
            osc_amp: 0.0,
            osc_omega: 0.0,
            sigma_ko: 0.0,
            courant: 0.25,
            closure,
            pulse_amp: 0.0,
            pulse_r0: 3.0,
            pulse_w: 0.6,
            sponge_w: 1.0,
            sponge_sigma: 0.0,
        }
    }

    /// The discrete right-hand side of the exact stationary field converges to zero at fourth order away from the
    /// excision; next to the staircase (one-sided stencils, large coefficient gradients) the local residual falls
    /// faster than second order at these spacings. Run for both closures (E1's ghosts carry the extrapolated field).
    #[test]
    fn residual_of_the_exact_field() {
        for closure in [Closure::E3, Closure::E1 { k: 4 }] {
            let mut res = Vec::new();
            for n in [8usize, 16] {
                let mut s = Sim::new(params(n, closure));
                s.prepare(0, 0.0);
                s.rhs(0);
                let (mut far, mut near) = (0.0f64, 0.0f64);
                for q in 0..s.kind.len() {
                    if s.kind[q] != EVOLVED {
                        continue;
                    }
                    let x = s.pos(q);
                    let d = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                    let r = s.k_psi[q].abs().max(s.k_pi[q].abs());
                    if d > 2.0 && x.iter().all(|v| v.abs() < 3.0) {
                        far = far.max(r);
                    } else if d < 2.0 {
                        near = near.max(r);
                    }
                }
                res.push((far, near));
            }
            let pf = (res[0].0 / res[1].0).log2();
            let pn = (res[0].1 / res[1].1).log2();
            eprintln!("{closure:?}: residual (far, near) {res:?}: orders {pf:.2}, {pn:.2}");
            assert!(pf > 3.5, "far order {pf}");
            assert!(pn > 1.0, "near order {pn}");
        }
    }

    /// Grid sizes and the position of the plane z = 0 (index NB in z).
    #[test]
    fn grid_layout() {
        let s = Sim::new(params(8, Closure::E3));
        assert_eq!(s.n, 65 + 6);
        assert_eq!(s.nz, 33 + 6);
        let q = s.idx(35, 35, 3);
        assert_eq!(s.pos(q), [0.0, 0.0, 0.0]);
    }
}
