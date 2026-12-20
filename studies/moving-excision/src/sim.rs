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
    /// Stage 2b: ghost fill along the true surface normal with interpolation. For a ghost point g at distance d from
    /// the centre (unit normal n = ξ_g/d), the field is interpolated at k points on the normal line g + s n and
    /// extrapolated back to g by the Lagrange polynomial of degree k − 1 through them (k = 4: cubic, the order of
    /// E1c); ghosts are filled from the outermost inwards and every node used must be an evolved point or a ghost
    /// filled before g.
    ///
    /// - `planes = true` (E4, the closure judged in stage 2b): the k points are the intersections of the normal with
    ///   the grid planes x_a = x_{g,a} + j h sgn(n_a), j = 1..k, a the axis of the largest |n_a| (so s_j = j h/|n_a|);
    ///   on each plane bicubic Lagrange interpolation on 4 × 4 nodes biased outwards by the signs of the other two
    ///   components (every node then lies farther from the centre than g, by at least h(1/|n_a| − |n_b| − |n_c|) > 0).
    ///   The higher-order form of the interpolated normal copy of Yo, Baumgarte & Shapiro (gr-qc/0209066).
    /// - `planes = false` (the first design, unstable in trials; kept for the record): the k points at s = s₀ + jh,
    ///   tricubic interpolation on 4 × 4 × 4 nodes biased outwards, s₀ the smallest multiple of h/4 from h/2 for which
    ///   the nodes are available (up to 1.75h).
    ///
    /// `cubic = true`: (bi/tri)cubic interpolation as above (E4); `false`: (bi/tri)linear on the two nodes enclosing
    /// the point (trials only).
    E4 { k: u32, planes: bool, cubic: bool },
    /// Stage 2c: the scalar analogue of the solver's simple excision with copies along Kerr's ingoing null direction
    /// (`feat/superradiance`, ff510b2, `Excision::upstream` and `GhGrid::set_excision`). The points inside the sphere are
    /// not used (no ghosts); an evolved point without two evolved points on both sides along some axis does not compute
    /// its own right-hand side: its time derivatives (of ψ and P) are copied from the first point with two evolved points
    /// on both sides along every axis on the line q + k s, k = 1..12, s the grid direction (one of 26) nearest to where
    /// what reaches q comes from: the spatial part of minus Kerr's ingoing principal null vector, l (Kerr–Schild), and
    /// for the moving hole l − ċ (in the grid's coordinates x = ξ + c(t) an ingoing ray has dx/dt = −l + ċ). Every
    /// other evolved point uses centred stencils (one-sided ones only at its neighbours for the mixed derivatives, as the
    /// GH branch); dissipation only along axes with three evolved points on both sides. The excised shell 4√3 h deep is
    /// refilled after every step by cubic extrapolation along the grid axis most nearly away from the centre from the
    /// first four evolved points on it (the GH branch's `refills`); nothing evolved reads it, and a point the sphere
    /// uncovers starts from that value (with `Uncover::Keep`).
    E5,
    /// Design trial of stage 2c: E5 with the copy made in the hole's frame, where the field is stationary: the time
    /// derivative along the hole's worldline, ∂_t|_ξ = ∂_t|_x + ċ·∇, is copied along the rest-frame direction l, i.e.
    /// ∂_tu(q) = ∂_tu(src) + ċ·(∇u(src) − ∇u(q)) for u = ψ, P (gradients by the point's own stencils). At rest it is E5.
    E5h,
}

/// What a point uncovered by the moving sphere starts from.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Uncover {
    /// The closure's own value: E1 the ghost value, E5 the refilled value, E3 its cubic fill along the grid line.
    Keep,
    /// Stage 2c, F3' (judged): quartic extrapolation (nodes 1..5 along an axis, weights 5, −10, 10, −5, 1) along the
    /// upstream null direction v = l − ċ in Szilágyi's axis-weighted form (as E1 approximates the normal): the average of
    /// the quartic extrapolations along each axis in the direction sgn(v_a), weighted by |v_a|³, over the axes whose
    /// five nodes are evolved; from evolved points at the same time. Uncovered points are filled from the farthest from
    /// the centre inwards, so one filled before may serve as a source.
    Null5,
    /// Design trial: the same quartic extrapolation along the grid direction (one of 26) nearest to v, as E5's copies
    /// (nodes spaced |s| h, up to √3 h).
    Null5Grid,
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
    /// The fill of uncovered points (E1, E5).
    pub uncover: Uncover,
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
    /// E4: per ghost (in fill order) the range of its terms in `e4_terms`; the terms (point, weight); the fill order of
    /// every ghost point (u32::MAX elsewhere).
    e4_range: Vec<(u32, u32)>,
    e4_terms: Vec<(usize, f64)>,
    grank: Vec<u32>,
    /// E4: the largest s₀/h used at the last mask update, and ghosts for which no s₀ ≤ 4h worked (then filled by the
    /// last s₀ tried with whatever nodes it has: counted, never expected).
    pub e4_s0_max: f64,
    pub e4_fail: usize,
    centre_mask: [f64; 3],
    pub uncovered: usize,
    pub fill_short: usize,
    /// E5: the copies (point, source), the refills of the excised shell (point, sources, weights), and at the last mask
    /// update: the copies, the largest k of a source, and the copies along whose direction signals do not travel one
    /// way (both characteristic speeds of the line, −β̃·ŝ ± α√γ^ss with β̃ = β − ċ, pointing from the source to the
    /// point); the largest such count over all updates.
    copies: Vec<(usize, usize)>,
    refills: Vec<(usize, [usize; 4], [f64; 4])>,
    pub copy_n: usize,
    pub copy_kmax: usize,
    pub copy_twoway: usize,
    pub copy_twoway_max: usize,
    /// F3': uncovered points filled along the null direction so far.
    pub null_fills: usize,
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
            e4_range: Vec::new(),
            e4_terms: Vec::new(),
            grank: Vec::new(),
            e4_s0_max: 0.0,
            e4_fail: 0,
            centre_mask: [0.0; 3],
            uncovered: 0,
            fill_short: 0,
            copies: Vec::new(),
            refills: Vec::new(),
            copy_n: 0,
            copy_kmax: 0,
            copy_twoway: 0,
            copy_twoway_max: 0,
            null_fills: 0,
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
        s.set_mask(c, true, 0.0);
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
            Closure::E1 { .. } | Closure::E4 { .. } | Closure::E5 | Closure::E5h => kd != EXCISED,
            Closure::E3 => kd != EXCISED && kd != GHOST,
        }
    }

    fn is_e5(&self) -> bool {
        matches!(self.p.closure, Closure::E5 | Closure::E5h)
    }

    /// Closures with ghost points inside the sphere (E1, E4).
    fn has_ghosts(&self) -> bool {
        matches!(self.p.closure, Closure::E1 { .. } | Closure::E4 { .. })
    }

    /// Recompute the kinds and availability codes around the centre `c` (everywhere if `all`); fills uncovered points
    /// (E3) and rebuilds the ghost list (E1).
    fn set_mask(&mut self, c: [f64; 3], all: bool, t: f64) {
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
                    } else if self.has_ghosts() && d > r_ex - ghost_depth {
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
        if self.has_ghosts() {
            if self.grank.len() == self.kind.len() {
                for &q in &self.ghosts {
                    self.grank[q] = u32::MAX;
                }
            }
            ghosts.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
            self.ghosts = ghosts.into_iter().map(|v| v.1).collect();
        }
        if let Closure::E4 { k, planes, cubic } = self.p.closure {
            self.e4_stencils(c, k as usize, planes, cubic);
        }
        let u = self.velocity(t);
        if self.is_e5() {
            let uc = if self.p.closure == Closure::E5h { [0.0; 3] } else { u };
            self.e5_lists(c, uc, lo, hi);
        }
        if self.p.uncover != Uncover::Keep && !newly.is_empty() {
            assert!(self.p.closure != Closure::E3, "F3' is for E1 and E5");
            self.fill_null(&newly, c, u, self.p.uncover == Uncover::Null5Grid);
        }
        self.centre_mask = c;
    }

    /// The grid direction (one of 26) nearest to l − u at ξ (relative to the hole): where what reaches the point comes
    /// from (see `Closure::E5`).
    pub fn upstream(&self, xi: [f64; 3], u: [f64; 3]) -> [isize; 3] {
        let (_, _, l) = self.p.kerr.hl(xi[0], xi[1], xi[2]);
        let v = [l[0] - u[0], l[1] - u[1], l[2] - u[2]];
        let (mut best, mut s) = (f64::NEG_INFINITY, [0isize; 3]);
        for j in (0..27isize).filter(|j| *j != 13) {
            let t = [j / 9 - 1, (j / 3) % 3 - 1, j % 3 - 1];
            let cs = (0..3).map(|q| t[q] as f64 * v[q]).sum::<f64>() / ((t[0] * t[0] + t[1] * t[1] + t[2] * t[2]) as f64).sqrt();
            if cs > best {
                (best, s) = (cs, t);
            }
        }
        s
    }

    /// Whether signals travel one way along s at ξ (towards −s, from q + s to q): both speeds of the line, −β̃·ŝ ± α√γ^ss,
    /// negative, β̃ = β − u.
    fn one_way(&self, xi: [f64; 3], u: [f64; 3], s: [isize; 3]) -> bool {
        let bg = self.p.kerr.background(xi[0], xi[1], xi[2]);
        let nn = ((s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) as f64).sqrt();
        let e = [s[0] as f64 / nn, s[1] as f64 / nn, s[2] as f64 / nn];
        let b: f64 = (0..3).map(|a| (bg.beta[a] - u[a]) * e[a]).sum();
        let g = &bg.gup;
        let gss = g[0] * e[0] * e[0] + g[3] * e[1] * e[1] + g[5] * e[2] * e[2] + 2.0 * (g[1] * e[0] * e[1] + g[2] * e[0] * e[2] + g[4] * e[1] * e[2]);
        -b + (bg.a0 * gss).sqrt() < 0.0
    }

    /// E5: the copies and the refills of the excised shell for the mask about c (velocity u), rebuilt in the box lo..hi
    /// (which holds every copy and refilled point).
    fn e5_lists(&mut self, c: [f64; 3], u: [f64; 3], lo: [usize; 3], hi: [usize; 3]) {
        let (n, nz, h) = (self.n, self.nz, self.h);
        let dims = [n as isize, n as isize, nz as isize];
        let st = self.strides();
        let full2 = |code: u16| (0..3).all(|a| left(code as u32, a) >= 2 && right(code as u32, a) >= 2);
        self.copies.clear();
        self.refills.clear();
        let (mut kmax, mut twoway) = (0usize, 0usize);
        let depth = 4.0 * 3f64.sqrt() * h;
        for i in lo[0]..=hi[0] {
            for j in lo[1]..=hi[1] {
                for k in lo[2]..=hi[2] {
                    let q = self.idx(i, j, k);
                    let x = self.pos(q);
                    let xi = [x[0] - c[0], x[1] - c[1], x[2] - c[2]];
                    let ijk = [i as isize, j as isize, k as isize];
                    let at = |s: [isize; 3], m: isize| -> Option<usize> {
                        let jj: [isize; 3] = std::array::from_fn(|a| ijk[a] + m * s[a]);
                        (0..3).all(|a| jj[a] >= 0 && jj[a] < dims[a]).then(|| jj[0] as usize * st[0] + jj[1] as usize * st[1] + jj[2] as usize)
                    };
                    if self.kind[q] == EVOLVED {
                        let code = self.code[q];
                        if full2(code) {
                            continue;
                        }
                        // l and r < 2 on one axis cannot happen for this sphere and these spacings (checked in the tests)
                        let s = self.upstream(xi, u);
                        let src = (1..=12isize).find(|&m| at(s, m).is_some_and(|p| self.kind[p] == EVOLVED && full2(self.code[p])));
                        match src {
                            Some(m) => {
                                self.copies.push((q, at(s, m).unwrap()));
                                kmax = kmax.max(m as usize);
                                if !self.one_way(xi, u, s) {
                                    twoway += 1;
                                }
                            }
                            None => panic!("E5: no full point along {s:?} from {x:?}"),
                        }
                    } else if self.kind[q] == EXCISED {
                        let d = (xi[0] * xi[0] + xi[1] * xi[1] + xi[2] * xi[2]).sqrt();
                        if d <= self.p.r_ex - depth {
                            continue;
                        }
                        let a = (0..3).max_by(|&p, &r| xi[p].abs().partial_cmp(&xi[r].abs()).unwrap()).unwrap();
                        let mut s = [0isize; 3];
                        s[a] = if xi[a] >= 0.0 { 1 } else { -1 };
                        let Some(k0) = (1..=8isize).find(|&m| at(s, m).is_some_and(|p| self.kind[p] == EVOLVED)) else { continue };
                        let src: Option<Vec<usize>> = (0..4).map(|m| at(s, k0 + m).filter(|&p| self.kind[p] == EVOLVED)).collect();
                        if let Some(src) = src {
                            let xs: [f64; 4] = std::array::from_fn(|m| (k0 + m as isize) as f64);
                            let w: [f64; 4] = std::array::from_fn(|m| (0..4).filter(|&l| l != m).map(|l| (0.0 - xs[l]) / (xs[m] - xs[l])).product());
                            self.refills.push((q, [src[0], src[1], src[2], src[3]], w));
                        }
                    }
                }
            }
        }
        self.copy_n = self.copies.len();
        self.copy_kmax = kmax;
        self.copy_twoway = twoway;
        self.copy_twoway_max = self.copy_twoway_max.max(twoway);
    }

    /// E5: refill the excised shell of the main state (after a step).
    fn apply_refills(&mut self) {
        for &(q, src, w) in &self.refills {
            self.psi[q] = w[0] * self.psi[src[0]] + w[1] * self.psi[src[1]] + w[2] * self.psi[src[2]] + w[3] * self.psi[src[3]];
            self.pi[q] = w[0] * self.pi[src[0]] + w[1] * self.pi[src[1]] + w[2] * self.pi[src[2]] + w[3] * self.pi[src[3]];
        }
    }

    /// F3': the points just uncovered (main state, kinds already updated) by quartic extrapolation along the upstream
    /// null direction, from the farthest from the centre inwards.
    fn fill_null(&mut self, newly: &[usize], c: [f64; 3], u: [f64; 3], grid_dir: bool) {
        let (n, nz) = (self.n, self.nz);
        let dims = [n as isize, n as isize, nz as isize];
        let st = self.strides();
        let dist = |x: [f64; 3]| ((x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2)).sqrt();
        let mut order: Vec<(f64, usize)> = newly.iter().map(|&q| (dist(self.pos(q)), q)).collect();
        order.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
        let mut pending: std::collections::HashSet<usize> = newly.iter().copied().collect();
        const W: [f64; 5] = [5.0, -10.0, 10.0, -5.0, 1.0];
        for &(_, q) in &order {
            let x = self.pos(q);
            let xi = [x[0] - c[0], x[1] - c[1], x[2] - c[2]];
            let ijk = [(q / (n * nz)) as isize, ((q / nz) % n) as isize, (q % nz) as isize];
            let line = |s: [isize; 3]| -> Option<Vec<usize>> {
                (1..=5isize)
                    .map(|m| {
                        let jj: [isize; 3] = std::array::from_fn(|a| ijk[a] + m * s[a]);
                        if (0..3).any(|a| jj[a] < 0 || jj[a] >= dims[a]) {
                            return None;
                        }
                        let p = jj[0] as usize * st[0] + jj[1] as usize * st[1] + jj[2] as usize;
                        ((self.kind[p] == EVOLVED || self.kind[p] == BOUNDARY) && !pending.contains(&p)).then_some(p)
                    })
                    .collect()
            };
            let extrap = |src: &[usize]| -> (f64, f64) {
                let (mut vp, mut vq) = (0.0, 0.0);
                for m in 0..5 {
                    vp += W[m] * self.psi[src[m]];
                    vq += W[m] * self.pi[src[m]];
                }
                (vp, vq)
            };
            let val = if grid_dir {
                line(self.upstream(xi, u)).map(|src| extrap(&src))
            } else {
                let (_, _, l) = self.p.kerr.hl(xi[0], xi[1], xi[2]);
                let v = [l[0] - u[0], l[1] - u[1], l[2] - u[2]];
                let (mut np, mut nq, mut den) = (0.0, 0.0, 0.0);
                for a in 0..3 {
                    if v[a].abs() < 1e-12 {
                        continue;
                    }
                    let mut s = [0isize; 3];
                    s[a] = if v[a] > 0.0 { 1 } else { -1 };
                    if let Some(src) = line(s) {
                        let (vp, vq) = extrap(&src);
                        let wt = v[a].abs().powi(3);
                        np += wt * vp;
                        nq += wt * vq;
                        den += wt;
                    }
                }
                (den > 0.0).then(|| (np / den, nq / den))
            };
            match val {
                Some((vp, vq)) => {
                    self.psi[q] = vp;
                    self.pi[q] = vq;
                    self.null_fills += 1;
                }
                None => self.fill_short += 1,
            }
            pending.remove(&q);
        }
    }

    /// E4: the fill stencils of the ghosts (in fill order) about the centre c; see `Closure::E4`.
    fn e4_stencils(&mut self, c: [f64; 3], k: usize, planes: bool, cubic: bool) {
        let np = self.kind.len();
        if self.grank.len() != np {
            self.grank = vec![u32::MAX; np];
        }
        for (o, &q) in self.ghosts.iter().enumerate() {
            self.grank[q] = o as u32;
        }
        let (n, nz, h) = (self.n, self.nz, self.h);
        let dims = [n as isize, n as isize, nz as isize];
        let st = self.strides();
        let origin = self.origin();
        self.e4_range.clear();
        self.e4_terms.clear();
        self.e4_s0_max = 0.0;
        let mut terms: Vec<(usize, f64)> = Vec::with_capacity(64 * k);
        // tricubic Lagrange weights on the nodes 0, 1, 2, 3 at t ∈ [0, 1)
        let lin = !cubic;
        let lag = |t: f64| if lin { [1.0 - t, t, 0.0, 0.0] } else { [-(t - 1.0) * (t - 2.0) * (t - 3.0) / 6.0, t * (t - 2.0) * (t - 3.0) / 2.0, -t * (t - 1.0) * (t - 3.0) / 2.0, t * (t - 1.0) * (t - 2.0) / 6.0] };
        for o in 0..self.ghosts.len() {
            let g = self.ghosts[o];
            let xg = self.pos(g);
            let xi = [xg[0] - c[0], xg[1] - c[1], xg[2] - c[2]];
            let d = (xi[0] * xi[0] + xi[1] * xi[1] + xi[2] * xi[2]).sqrt();
            let nrm = [xi[0] / d, xi[1] / d, xi[2] / d];
            let gi = [(g / (n * nz)) as isize, ((g / nz) % n) as isize, (g % nz) as isize];
            let ad = (0..3).max_by(|&u, &v| nrm[u].abs().partial_cmp(&nrm[v].abs()).unwrap()).unwrap();
            let sd: isize = if nrm[ad] >= 0.0 { 1 } else { -1 };
            let mut s0q = 2usize; // s₀ in units of h/4 (first design)
            let mut ok = false;
            while s0q <= 16 {
                terms.clear();
                let s0 = s0q as f64 * 0.25 * h;
                let nodes: Vec<f64> = if planes { (1..=k).map(|j| j as f64 * h / nrm[ad].abs()).collect() } else { (0..k).map(|j| s0 + j as f64 * h).collect() };
                let mut good = true;
                'samples: for j in 0..k {
                    // extrapolation weight of sample j to distance 0
                    let mut we = 1.0;
                    for m in 0..k {
                        if m != j {
                            we *= (0.0 - nodes[m]) / (nodes[j] - nodes[m]);
                        }
                    }
                    let p = [xg[0] + nodes[j] * nrm[0], xg[1] + nodes[j] * nrm[1], xg[2] + nodes[j] * nrm[2]];
                    let mut base = [0isize; 3];
                    let mut sgn = [1isize; 3];
                    let mut wa = [[0.0; 4]; 3];
                    for a in 0..3 {
                        if planes && a == ad {
                            base[a] = gi[a] + (j as isize + 1) * sd;
                            sgn[a] = sd;
                            wa[a] = [1.0, 0.0, 0.0, 0.0];
                            continue;
                        }
                        let f = (p[a] - origin[a]) / h;
                        if nrm[a] >= 0.0 {
                            let b = f.floor();
                            base[a] = b as isize;
                            sgn[a] = 1;
                            wa[a] = lag(f - b);
                        } else {
                            let b = f.ceil();
                            base[a] = b as isize;
                            sgn[a] = -1;
                            wa[a] = lag(b - f);
                        }
                    }
                    for i0 in 0..4 {
                        let wi = wa[0][i0];
                        if wi.abs() < 1e-14 {
                            continue;
                        }
                        for i1 in 0..4 {
                            let wj = wa[1][i1];
                            if wj.abs() < 1e-14 {
                                continue;
                            }
                            for i2 in 0..4 {
                                let wk = wa[2][i2];
                                if wk.abs() < 1e-14 {
                                    continue;
                                }
                                let ii = [base[0] + sgn[0] * i0 as isize, base[1] + sgn[1] * i1 as isize, base[2] + sgn[2] * i2 as isize];
                                if (0..3).any(|a| ii[a] < 0 || ii[a] >= dims[a]) {
                                    good = false;
                                    break 'samples;
                                }
                                let q = ii[0] as usize * st[0] + ii[1] as usize * st[1] + ii[2] as usize;
                                let kd = self.kind[q];
                                let avail = kd == EVOLVED || kd == BOUNDARY || (kd == GHOST && self.grank[q] < o as u32);
                                if !avail {
                                    good = false;
                                    break 'samples;
                                }
                                terms.push((q, we * wi * wj * wk));
                            }
                        }
                    }
                }
                if good {
                    ok = true;
                    break;
                }
                if planes {
                    break;
                }
                s0q += 1;
            }
            if !ok {
                self.e4_fail += 1;
                self.fill_short += 1;
            }
            self.e4_s0_max = self.e4_s0_max.max(if planes { 1.0 / nrm[ad].abs() } else { s0q as f64 * 0.25 });
            terms.sort_by_key(|t| t.0);
            let start = self.e4_terms.len() as u32;
            for &(q, w) in &terms {
                let len = self.e4_terms.len() as u32;
                match self.e4_terms.last_mut() {
                    Some(last) if last.0 == q && len > start => last.1 += w,
                    _ => self.e4_terms.push((q, w)),
                }
            }
            self.e4_range.push((start, self.e4_terms.len() as u32));
        }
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
        if let Closure::E4 { .. } = self.p.closure {
            for (o, &g) in self.ghosts.iter().enumerate() {
                let (a, b) = self.e4_range[o];
                let (mut vp, mut vq) = (0.0, 0.0);
                for &(q, w) in &self.e4_terms[a as usize..b as usize] {
                    vp += w * psi[q];
                    vq += w * pi[q];
                }
                psi[g] = vp;
                pi[g] = vq;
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
        if self.p.closure == Closure::E5h && self.moving() {
            let u = self.velocity(self.coef_t);
            let grad = |f: &[f64], q: usize| -> f64 {
                let c = code[q] as u32;
                let mut g = 0.0;
                for (a, &ua) in u.iter().enumerate() {
                    if ua == 0.0 {
                        continue;
                    }
                    let s1 = first(left(c, a), right(c, a));
                    let mut d = 0.0;
                    for m in 0..s1.len {
                        d += s1.w[m] * f[(q as isize + s1.off[m] as isize * strides[a]) as usize];
                    }
                    g += ua * d * i12h;
                }
                g
            };
            for &(q, src) in &self.copies {
                self.k_psi[q] = self.k_psi[src] + grad(psi, src) - grad(psi, q);
                self.k_pi[q] = self.k_pi[src] + grad(pi, src) - grad(pi, q);
            }
        } else {
            for &(q, src) in &self.copies {
                self.k_psi[q] = self.k_psi[src];
                self.k_pi[q] = self.k_pi[src];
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
        if self.is_e5() {
            self.apply_refills();
        }
        if self.moving() {
            let c = self.centre(tn);
            let t0 = std::time::Instant::now();
            self.set_mask(c, false, tn);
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
            uncover: Uncover::Keep,
        }
    }

    /// The discrete right-hand side of the exact stationary field converges to zero at fourth order away from the
    /// excision; next to the staircase (one-sided stencils, large coefficient gradients) the local residual falls
    /// faster than second order at these spacings. Run for both closures (E1's ghosts carry the extrapolated field).
    #[test]
    fn residual_of_the_exact_field() {
        for closure in [Closure::E3, Closure::E1 { k: 4 }, Closure::E5] {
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

    /// Stage 2b: the ghost fills of E1c and E4 reproduce the exact field at the ghost points at fourth order (cubic
    /// extrapolation; E4 also tricubic interpolation), and E4 finds its stencils with s₀ ≤ 4h for every ghost.
    #[test]
    fn ghost_fill_order() {
        for closure in [Closure::E1 { k: 4 }, Closure::E4 { k: 4, planes: true, cubic: true }, Closure::E4 { k: 4, planes: false, cubic: true }] {
            let mut errs = Vec::new();
            for n in [8usize, 16, 32] {
                let mut s = Sim::new(params(n, closure));
                let exact: Vec<(usize, f64, f64)> = s.ghosts.iter().map(|&q| (q, s.psi[q], s.pi[q])).collect();
                s.prepare(0, 0.0);
                let e = exact.iter().map(|&(q, a, b)| (s.psi[q] - a).abs().max((s.pi[q] - b).abs())).fold(0.0f64, f64::max);
                assert_eq!(s.fill_short, 0);
                errs.push(e);
                if let Closure::E4 { .. } = closure {
                    eprintln!("E4 n = {n}: {} ghosts, largest s0 = {} h, {} terms", s.ghosts.len(), s.e4_s0_max, s.e4_terms.len());
                }
            }
            let p1 = (errs[0] / errs[1]).log2();
            let p2 = (errs[1] / errs[2]).log2();
            eprintln!("{closure:?}: max ghost error {errs:?}: orders {p1:.2}, {p2:.2}");
            assert!(p1 > 3.0 && p2 > 3.0, "orders {p1}, {p2}");
        }
    }

    /// Stage 2c, E5: every evolved point without two evolved points on both sides along some axis has a copy source
    /// with two on both sides along every axis, none has fewer than two on both sides of one axis, and the copies'
    /// directions are counted where signals do not travel one way along them (at rest, and with the hole's velocity
    /// 0.3 along x as at peak speed). The right-hand side of the exact field is then exact at fourth order away from
    /// the excision, as for the other closures.
    #[test]
    fn e5_copies() {
        for (amp, om) in [(0.0, 0.0), (1.0, 0.3)] {
            for n in [12usize, 16, 24] {
                let mut p = params(n, Closure::E5);
                p.osc_amp = amp;
                p.osc_omega = om;
                let s = Sim::new(p);
                let mut short = 0;
                for q in 0..s.kind.len() {
                    if s.kind[q] != EVOLVED {
                        continue;
                    }
                    let c = s.code[q] as u32;
                    assert!((0..3).all(|a| left(c, a) >= 2 || right(c, a) >= 2), "a point with fewer than two on both sides");
                    if !(0..3).all(|a| left(c, a) >= 2 && right(c, a) >= 2) {
                        short += 1;
                    }
                }
                assert_eq!(short, s.copies.len());
                for &(_, src) in &s.copies {
                    let c = s.code[src] as u32;
                    assert!(s.kind[src] == EVOLVED && (0..3).all(|a| left(c, a) >= 2 && right(c, a) >= 2));
                }
                eprintln!("E5 n = {n}, velocity {}: {} copies, largest step {}, not one way {}", amp * om, s.copy_n, s.copy_kmax, s.copy_twoway);
            }
        }
    }

    /// Stage 2c, F3': the quartic extrapolation along the upstream null direction reproduces a smooth field at the
    /// points the sphere uncovers when it moves by 0.3 h along x, at order about 5 (n = 12, 24, 48 in a smaller box; the
    /// coarsest pair is not yet asymptotic: the five nodes along a body diagonal span 0.7M at n = 12), for both closures.
    #[test]
    fn null_fill_order() {
        for closure in [Closure::E1 { k: 4 }, Closure::E5] {
            let (mut errs, mut keep, mut grid) = (Vec::new(), Vec::new(), Vec::new());
            for n in [12usize, 24, 48] {
                let mut row = [0.0f64; 3];
                for (o, uncover) in [Uncover::Null5, Uncover::Keep, Uncover::Null5Grid].into_iter().enumerate() {
                    let mut p = params(n, closure);
                    (p.half, p.sponge_w) = (2.75, 0.5);
                    p.uncover = uncover;
                    p.osc_amp = 1.0;
                    p.osc_omega = 0.3;
                    let mut s = Sim::new(p);
                    let exact: Vec<(f64, f64)> = s.psi.iter().zip(&s.pi).map(|(a, b)| (*a, *b)).collect();
                    let before = s.kind.clone();
                    for q in 0..s.kind.len() {
                        if s.kind[q] == GHOST || s.kind[q] == EXCISED {
                            s.psi[q] = 0.0;
                            s.pi[q] = 0.0;
                        }
                    }
                    // the closure's own values first (E1: the ghosts; E5: the refilled shell), as in a step
                    s.prepare(0, 0.0);
                    if closure == Closure::E5 {
                        s.apply_refills();
                    }
                    s.set_mask([0.3 * s.h, 0.0, 0.0], false, 0.0);
                    let (mut e, mut m) = (0.0f64, 0);
                    for q in 0..s.kind.len() {
                        if s.kind[q] == EVOLVED && before[q] != EVOLVED {
                            e = e.max((s.psi[q] - exact[q].0).abs()).max((s.pi[q] - exact[q].1).abs());
                            m += 1;
                        }
                    }
                    assert!(m > 0 && s.fill_short == 0, "{m} uncovered, {} short", s.fill_short);
                    if uncover != Uncover::Keep {
                        assert_eq!(s.null_fills, m);
                    }
                    row[o] = e;
                }
                errs.push(row[0]);
                keep.push(row[1]);
                grid.push(row[2]);
            }
            let p1 = (errs[0] / errs[1]).log2();
            let p2 = (errs[1] / errs[2]).log2();
            let k1 = (keep[0] / keep[1]).log2();
            let k2 = (keep[1] / keep[2]).log2();
            eprintln!("{closure:?}: max error at uncovered points, F3' {errs:?}: orders {p1:.2}, {p2:.2}; kept values {keep:?}: orders {k1:.2}, {k2:.2}; along the grid direction {grid:?}");
            assert!(p1 > 3.0 && p2 > 4.0, "orders {p1}, {p2}");
            assert!(errs[2] < keep[2], "F3' less accurate than the kept value on the finest grid");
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
