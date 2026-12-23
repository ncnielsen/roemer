//! One grid of the GH fields: fourth-order finite differences, Kreiss–Oliger dissipation, RK4, a periodic or an
//! outer boundary, and excision.
//!
//! Layout: [`NF`] values per point, point (ix, iy, iz) at `((ix·ny + iy)·nz + iz)·NF` (as `Z4cGrid`). A periodic grid
//! has its point i at `origin + i·h` (the testbeds' convention); any other grid is centred on `origin`, point i
//! at `origin + (i − (n−1)/2)·h`.

use super::equations::{rhs_point, GhDerivs, GhParams, G, H, NF, Q};

/// The most fields per point a grid holds ([`PointKernel::nf`]).
pub const MAX_FIELDS: usize = 32;
/// The most fields with second derivatives ([`PointKernel::second_order`]).
pub const MAX_SECOND: usize = 12;

/// The derivatives a [`PointKernel`] gets at a point: the first derivatives of every field (`d1[axis][field]`) and the
/// second derivatives of the leading [`PointKernel::second_order`] fields (`d2[pair][field]`, pairs xx, xy, xz, yy, yz,
/// zz), by the grid's stencils (centred, or biased/one-sided at the excision surface).
#[derive(Clone, Copy, Debug)]
pub struct PointDerivs {
    pub d1: [[f64; MAX_FIELDS]; 3],
    pub d2: [[f64; MAX_SECOND]; 6],
}

/// What a grid evolves: the right-hand side at a point. The GH system is [`GhKernel`]; another system on the same
/// grids, refinement and excision (scalar–Gauss–Bonnet: the metric fields first, then its own) implements this.
pub trait PointKernel: Sync {
    /// Fields per point (at most [`MAX_FIELDS`]); the grid's must match.
    fn nf(&self) -> usize;
    /// The leading fields whose second derivatives the kernel needs (at most [`MAX_SECOND`]).
    fn second_order(&self) -> usize;
    /// The leading fields that get Kreiss–Oliger dissipation.
    fn dissipated(&self) -> usize;
    /// The time derivatives at a point (`out`: nf values).
    fn rhs(&self, u: &[f64], d: &PointDerivs, out: &mut [f64]);
}

/// The GH system as a [`PointKernel`]: 24 fields, second derivatives of the 10 metric components, dissipation on ψ and Q.
pub struct GhKernel<'a>(pub &'a GhParams);

impl GhKernel<'_> {
    /// The GH derivatives from the generic ones.
    pub fn derivs(d: &PointDerivs) -> GhDerivs {
        let mut g = GhDerivs::default();
        for a in 0..3 {
            for c in 0..10 {
                g.dg[a][c] = d.d1[a][G + c];
                g.dq[a][c] = d.d1[a][Q + c];
            }
            for c in 0..4 {
                g.dh[a][c] = d.d1[a][H + c];
            }
        }
        for k in 0..6 {
            for c in 0..10 {
                g.ddg[k][c] = d.d2[k][G + c];
            }
        }
        g
    }
}

impl PointKernel for GhKernel<'_> {
    fn nf(&self) -> usize {
        NF
    }
    fn second_order(&self) -> usize {
        10
    }
    fn dissipated(&self) -> usize {
        H
    }
    fn rhs(&self, u: &[f64], d: &PointDerivs, out: &mut [f64]) {
        out.copy_from_slice(&rhs_point(u, &Self::derivs(d), self.0));
    }
}
use super::excision::{self, Excision, Geometry, Refill};
use super::stencils::{self, Stencil, ACTIVE, FULL};
use rayon::prelude::*;

/// Points of the outer band (radiative or fixed): three, the reach of the dissipation.
pub const BAND: usize = 3;

/// The outer boundary.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GhBoundary {
    /// Every axis periodic.
    Periodic,
    /// The radiative (Sommerfeld) condition on every field in the outer band: ∂_t u = −(x^i/r)∂_i u − (u − u₀)/r with
    /// u₀ the flat values (ψ = η, Q = 0, H = 0).
    Radiative,
    /// The band is not evolved (its values set from outside: a refined box's parent, or an exact solution).
    Fixed,
}

/// One copied time derivative of simple excision: rhs(point) = w[0]·rhs(src[0]) + w[1]·rhs(src[1]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RhsCopy {
    pub point: usize,
    pub src: [usize; 2],
    pub w: [f64; 2],
}

/// β^i from the ten components of g_ab.
fn shift(g: &[f64]) -> [f64; 3] {
    let (gxx, gxy, gxz, gyy, gyz, gzz) = (g[4], g[5], g[6], g[7], g[8], g[9]);
    let cxx = gyy * gzz - gyz * gyz;
    let cxy = gxz * gyz - gxy * gzz;
    let cxz = gxy * gyz - gxz * gyy;
    let cyy = gxx * gzz - gxz * gxz;
    let cyz = gxy * gxz - gxx * gyz;
    let czz = gxx * gyy - gxy * gxy;
    let idet = 1.0 / (gxx * cxx + gxy * cxy + gxz * cxz);
    [(cxx * g[1] + cxy * g[2] + cxz * g[3]) * idet, (cxy * g[1] + cyy * g[2] + cyz * g[3]) * idet, (cxz * g[1] + cyz * g[2] + czz * g[3]) * idet]
}

/// A grid of the GH fields.
#[derive(Clone)]
pub struct GhGrid {
    dims: [usize; 3],
    h: f64,
    boundary: GhBoundary,
    /// Global position of the centre (non-periodic) or of point 0 (periodic).
    pub origin: [f64; 3],
    data: Vec<f64>,
    /// Fields per point (24 for GH) and their flat values (radiative band, deep excised points).
    nf: usize,
    flat: Vec<f64>,
    excision: Option<Excision>,
    /// "Simple excision" (Alcubierre & Brügmann 2001, PRD 63, 104006, gr-qc/0008067, Sec. III: "copies the time
    /// derivative of every field at the boundary from its value one grid-point out along the normal direction ... at
    /// edges and corners ... the diagonal"): the points next to the sphere (those without two evolved points on both
    /// sides along some axis) take the time derivatives of the first point with centred stencils along their outward
    /// diagonal. The default; false: one-sided differences there.
    copy_rhs: bool,
    /// The points a full point needs on both sides along every axis: 2 (the centred stencils), or 3, which the dissipation
    /// reaches too (with 2, the points next to the copied ones have none along some axis).

    copy_reach: u32,
    /// [`Self::set_shift_term`].
    shift_term: bool,
    /// The copies.
    copies: Vec<RhsCopy>,
    /// Availability codes (with an excision), see [`stencils`].
    codes: Option<Vec<u32>>,
    refills: Vec<Refill>,
}

impl GhGrid {
    /// A cubic grid of n³ points with spacing h centred on `origin` (n > 2·BAND + 4).
    pub fn new(n: usize, h: f64, boundary: GhBoundary, origin: [f64; 3]) -> Self {
        assert!(boundary == GhBoundary::Periodic || n > 2 * BAND + 4, "a GH grid needs more than {} points", 2 * BAND + 4);
        Self { dims: [n; 3], h, boundary, origin, data: vec![0.0; n * n * n * NF], nf: NF, flat: (0..NF).map(Self::flat).collect(), excision: None, copy_rhs: true, copy_reach: 2, shift_term: false, copies: Vec::new(), codes: None, refills: Vec::new() }
    }

    /// A periodic box of `dims` points (the testbeds' channel: [50ρ, 1, 1]); point 0 at the origin.
    pub fn new_box(dims: [usize; 3], h: f64) -> Self {
        Self { dims, h, boundary: GhBoundary::Periodic, origin: [0.0; 3], data: vec![0.0; dims[0] * dims[1] * dims[2] * NF], nf: NF, flat: (0..NF).map(Self::flat).collect(), excision: None, copy_rhs: true, copy_reach: 2, shift_term: false, copies: Vec::new(), codes: None, refills: Vec::new() }
    }

    /// The same grid holding `nf` fields per point with flat values `flat` (zeroed): for another [`PointKernel`].
    pub fn with_fields(mut self, flat: Vec<f64>) -> Self {
        assert!(!flat.is_empty() && flat.len() <= MAX_FIELDS, "at most {MAX_FIELDS} fields");
        self.nf = flat.len();
        self.data = vec![0.0; self.npts() * self.nf];
        self.flat = flat;
        self
    }

    /// Adds (β^i)² δ_i⁶u/(12h²) to ∂_t²u of the fields with second derivatives (off by default; it vanishes like h⁴).
    ///
    /// In ∂_t²u = 2β^i∂_i∂_t u + (α²γ^ij − β^iβ^j)∂_i∂_j u the centred second difference has the symbol −4s(1 + s/3)/h²,
    /// s = sin²(kh/2), the square of the first difference −4s(1 − s)(1 + 2s/3)²/h². Where the shift exceeds the speed of
    /// light their difference makes the shortest waves grow like 1/h, which only the dissipation opposes. The term turns
    /// the second difference that multiplies β^iβ^i into −4s(1 + s/3 − 4s²/3)/h², never larger than the square of the first,
    /// so that the frequencies of the shifted wave equation stay real at every wavelength.
    ///
    /// The instability is Calabrese's (2004, gr-qc/0410062): it comes from the space discretization alone, for any time integrator, and
    /// dissipation cures it only in large amounts. The cure is his Method 3 (Eq. 10), β²D₀² for the shift's part and D₊D₋ for the
    /// wave operator's, with a stencil of seven points in place of the nine of the first difference applied twice.
    ///
    /// **Next to an excised region it needs [`Self::set_copy_reach`]`(3)`**, simple excision and some dissipation: with a reach of 2
    /// the first evolved points lack the term and stay unstable (the 1D model of `examples/excision_1d.rs`).
    pub fn set_shift_term(&mut self, on: bool) {
        self.shift_term = on;
    }
    pub fn shift_term(&self) -> bool {
        self.shift_term
    }

    /// Fields per point.
    pub fn nf(&self) -> usize {
        self.nf
    }

    pub fn dims(&self) -> [usize; 3] {
        self.dims
    }
    pub fn n(&self) -> usize {
        self.dims[0]
    }
    pub fn h(&self) -> f64 {
        self.h
    }
    pub fn boundary(&self) -> GhBoundary {
        self.boundary
    }
    pub fn set_boundary(&mut self, b: GhBoundary) {
        assert!(b != GhBoundary::Periodic && self.boundary != GhBoundary::Periodic, "a grid's periodicity is fixed");
        self.boundary = b;
    }
    pub fn raw(&self) -> &[f64] {
        &self.data
    }
    pub fn raw_mut(&mut self) -> &mut [f64] {
        &mut self.data
    }
    pub fn excision(&self) -> Option<Excision> {
        self.excision
    }
    /// The availability codes (None without excision: every point evolved with centred stencils).
    pub fn codes(&self) -> Option<&[u32]> {
        self.codes.as_deref()
    }
    /// The excised points refilled after a step.
    pub fn refill_list(&self) -> &[Refill] {
        &self.refills
    }
    pub fn npts(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2]
    }

    #[inline]
    pub fn index(&self, ix: usize, iy: usize, iz: usize) -> usize {
        (ix * self.dims[1] + iy) * self.dims[2] + iz
    }

    /// The global coordinate of index i along axis a.
    pub fn coord(&self, a: usize, i: usize) -> f64 {
        match self.boundary {
            GhBoundary::Periodic => self.origin[a] + i as f64 * self.h,
            _ => self.origin[a] + (i as f64 - 0.5 * (self.dims[a] as f64 - 1.0)) * self.h,
        }
    }

    pub fn point(&self, ix: usize, iy: usize, iz: usize) -> [f64; 3] {
        [self.coord(0, ix), self.coord(1, iy), self.coord(2, iz)]
    }

    pub fn geometry(&self) -> Geometry {
        Geometry { dims: self.dims, h: self.h, corner: self.point(0, 0, 0) }
    }

    /// The values at a point.
    pub fn at(&self, ix: usize, iy: usize, iz: usize) -> &[f64] {
        let b = self.index(ix, iy, iz) * self.nf;
        &self.data[b..b + self.nf]
    }

    /// Set every point from `f(x)` (global coordinates) = the [`NF`] fields.
    pub fn fill(&mut self, f: impl Fn([f64; 3]) -> [f64; NF] + Sync) {
        assert_eq!(self.nf, NF, "fill takes the GH fields; use fill_with");
        self.fill_with(|x, row| row.copy_from_slice(&f(x)));
    }

    /// Set every point: `f(x, row)` writes the nf fields at x (global coordinates).
    pub fn fill_with(&mut self, f: impl Fn([f64; 3], &mut [f64]) + Sync) {
        let [_, ny, nz] = self.dims;
        let pts: Vec<[f64; 3]> = (0..self.npts()).map(|p| self.point(p / (ny * nz), (p / nz) % ny, p % nz)).collect();
        let nf = self.nf;
        self.data.par_chunks_mut(nf).zip(pts.par_iter()).for_each(|(row, x)| f(*x, row));
    }

    /// Excise the sphere (or stop excising with None); refills the excised shell from the evolved points.
    pub fn set_excision(&mut self, ex: Option<Excision>) -> Result<(), String> {
        assert!(ex.is_none() || self.boundary != GhBoundary::Periodic, "excision on a periodic grid");
        match ex {
            None => {
                self.excision = None;
                self.codes = None;
                self.refills.clear();
                self.copies.clear();
            }
            Some(e) => {
                let geo = self.geometry();
                let codes = excision::mask(&geo, &e, BAND)?;
                self.refills = excision::refills(&geo, &e, &codes);
                // the deep excised points (never read) hold flat space, so that no singular value stays on the grid
                let mut refilled = vec![false; self.npts()];
                for r in &self.refills {
                    refilled[r.point] = true;
                }
                for p in 0..self.npts() {
                    if codes[p] & ACTIVE == 0 && !refilled[p] {
                        for f in 0..self.nf {
                            self.data[p * self.nf + f] = self.flat[f];
                        }
                    }
                }
                self.copies.clear();
                if self.copy_rhs {
                    let [_, ny, nz] = self.dims;
                    let reach = self.copy_reach;
                    let full = |c: u32| c & ACTIVE != 0 && (0..3).all(|a| stencils::left(c, a) >= reach && stencils::right(c, a) >= reach);
                    for p in 0..self.npts() {
                        let c = codes[p];
                        if c & ACTIVE == 0 || full(c) {
                            continue;
                        }
                        let s: [i64; 3] = std::array::from_fn(|a| if stencils::left(c, a) < reach { 1 } else if stencils::right(c, a) < reach { -1 } else { 0 });
                        let idx = [p / (ny * nz), (p / nz) % ny, p % nz];
                        // a spinning hole: along the null direction, which runs more slantwise, so farther to a full point
                        let (s, most) = e.upstream(self.point(idx[0], idx[1], idx[2])).map_or((s, 4i64), |u| (u, 12));
                        let at = |k: i64| -> Option<usize> {
                            let j: [i64; 3] = std::array::from_fn(|a| idx[a] as i64 + k * s[a]);
                            (0..3).all(|a| j[a] >= BAND as i64 && j[a] + (BAND as i64) < self.dims[a] as i64).then(|| self.index(j[0] as usize, j[1] as usize, j[2] as usize))
                        };
                        let src = (1..=most).find(|&k| at(k).is_some_and(|q| full(codes[q])));
                        let cp = src.and_then(|k| at(k)).map(|q1| RhsCopy { point: p, src: [q1, q1], w: [1.0, 0.0] });
                        match cp {
                            Some(c) => self.copies.push(c),
                None => return Err(format!("excision: no full point inward of {:?}", self.point(idx[0], idx[1], idx[2]))),
                        }
                    }
                }
                self.codes = Some(codes);
                self.excision = Some(e);
                self.refill();
            }
        }
        Ok(())
    }

    /// Choose simple excision (copied time derivatives at the surface's points) or one-sided differences.
    pub fn set_copy_rhs(&mut self, on: bool) -> Result<(), String> {
        self.copy_rhs = on;
        let e = self.excision;
        if e.is_some() {
            self.set_excision(e)?;
        }
        Ok(())
    }

    /// Choose how many evolved points on both sides (2 or 3) a point needs not to be copied. The modified harmonic gauge
    /// of scalar–Gauss–Bonnet needs 3: with 2 an excised black hole blows up at h = 0.2M.
    pub fn set_copy_reach(&mut self, reach: u32) -> Result<(), String> {
        assert!(reach == 2 || reach == 3, "a copy reach of 2 or 3");
        self.copy_reach = reach;
        let e = self.excision;
        if e.is_some() {
            self.set_excision(e)?;
        }
        Ok(())
    }

    pub fn copy_rhs(&self) -> bool {
        self.copy_rhs
    }

    /// The copied time derivatives of simple excision.
    pub fn copy_list(&self) -> &[RhsCopy] {
        &self.copies
    }

    /// Refill the excised shell (after a step).
    pub fn refill(&mut self) {
        let r = std::mem::take(&mut self.refills);
        excision::apply_refills(&mut self.data, self.nf, &r);
        self.refills = r;
    }

    /// Whether point p is evolved (not excised).
    pub fn active(&self, p: usize) -> bool {
        self.codes.as_ref().is_none_or(|c| c[p] & ACTIVE != 0)
    }

    /// The index of the neighbour `o` points from (ix, iy, iz) along axis a (wrapping on a periodic grid).
    #[inline]
    fn nb(&self, idx: [usize; 3], a: usize, o: i32) -> usize {
        let mut j = idx;
        let v = idx[a] as i64 + o as i64;
        j[a] = if self.boundary == GhBoundary::Periodic { v.rem_euclid(self.dims[a] as i64) as usize } else { v as usize };
        self.index(j[0], j[1], j[2])
    }

    /// Σ w u along axis a with stencil s at idx, field f (not yet divided by 12 h or 12 h²).
    #[inline]
    fn apply(&self, s: &Stencil, idx: [usize; 3], a: usize, f: usize) -> f64 {
        let mut v = 0.0;
        for k in 0..s.len {
            v += s.w[k] * self.data[self.nb(idx, a, s.off[k]) * self.nf + f];
        }
        v
    }

    #[inline]
    fn code(&self, p: usize) -> u32 {
        self.codes.as_ref().map_or(FULL, |c| c[p])
    }

    /// The derivatives at an evolved point: first derivatives of every field, second derivatives of the leading
    /// `second` fields (mixed ones as the first derivative along a, stencil of this point, of the first derivative
    /// along b, stencil of each point it reaches).
    pub fn point_derivs(&self, ix: usize, iy: usize, iz: usize, second: usize) -> PointDerivs {
        let idx = [ix, iy, iz];
        let p = self.index(ix, iy, iz);
        let code = self.code(p);
        let i12h = 1.0 / (12.0 * self.h);
        let i12h2 = 1.0 / (12.0 * self.h * self.h);
        let mut d = PointDerivs { d1: [[0.0; MAX_FIELDS]; 3], d2: [[0.0; MAX_SECOND]; 6] };
        for a in 0..3 {
            let s1 = stencils::first(stencils::left(code, a), stencils::right(code, a));
            let s2 = stencils::second(stencils::left(code, a), stencils::right(code, a));
            for c in 0..self.nf {
                d.d1[a][c] = self.apply(s1, idx, a, c) * i12h;
            }
            for c in 0..second {
                d.d2[super::equations::SYM3[a][a]][c] = self.apply(s2, idx, a, c) * i12h2;
            }
        }
        for (a, b) in [(0usize, 1usize), (0, 2), (1, 2)] {
            let sa = stencils::first(stencils::left(code, a), stencils::right(code, a));
            for c in 0..second {
                let mut v = 0.0;
                for k in 0..sa.len {
                    let q = self.nb(idx, a, sa.off[k]);
                    let qi = [q / (self.dims[1] * self.dims[2]), (q / self.dims[2]) % self.dims[1], q % self.dims[2]];
                    let cq = self.code(q);
                    let sb = stencils::first(stencils::left(cq, b), stencils::right(cq, b));
                    v += sa.w[k] * (self.apply(sb, qi, b, c) * i12h);
                }
                d.d2[super::equations::SYM3[a][b]][c] = v * i12h;
            }
        }
        d
    }

    /// The GH derivatives at an evolved point.
    pub fn derivs(&self, ix: usize, iy: usize, iz: usize) -> GhDerivs {
        GhKernel::derivs(&self.point_derivs(ix, iy, iz, 10))
    }

    /// Evolved index range along an axis.
    fn interior_axis(&self, a: usize) -> std::ops::Range<usize> {
        match self.boundary {
            GhBoundary::Periodic => 0..self.dims[a],
            _ => BAND..self.dims[a] - BAND,
        }
    }

    /// The right-hand side of the GH system (point-major, like the data). Public as the reference for the GPU port.
    pub fn rhs(&self, params: &GhParams, eps_ko: f64) -> Vec<f64> {
        self.rhs_kernel(&GhKernel(params), eps_ko)
    }

    /// The right-hand side of any [`PointKernel`] (its nf must be the grid's).
    pub fn rhs_kernel(&self, kernel: &dyn PointKernel, eps_ko: f64) -> Vec<f64> {
        let nf = self.nf;
        assert_eq!(kernel.nf(), nf, "the kernel's field count is not the grid's");
        let (second, dissipated) = (kernel.second_order(), kernel.dissipated());
        let [_, ny, nz] = self.dims;
        let ranges = [self.interior_axis(0), self.interior_axis(1), self.interior_axis(2)];
        let mut rhs = vec![0.0; self.data.len()];
        let scale = eps_ko / (64.0 * self.h);
        let i12h2 = 1.0 / (12.0 * self.h * self.h);
        rhs.par_chunks_mut(ny * nz * nf).enumerate().for_each(|(ix, slab)| {
            if !ranges[0].contains(&ix) {
                return;
            }
            for iy in ranges[1].clone() {
                for iz in ranges[2].clone() {
                    let p = self.index(ix, iy, iz);
                    let code = self.code(p);
                    if code & ACTIVE == 0 {
                        continue;
                    }
                    let d = self.point_derivs(ix, iy, iz, second);
                    let row = &mut slab[(iy * nz + iz) * nf..(iy * nz + iz + 1) * nf];
                    kernel.rhs(&self.data[p * nf..p * nf + nf], &d, row);
                    if self.shift_term {
                        let idx = [ix, iy, iz];
                        let b = shift(&self.data[p * nf..p * nf + 10]);
                        for f in 0..second {
                            let mut s = 0.0;
                            for a in 0..3 {
                                if stencils::left(code, a) == 3 && stencils::right(code, a) == 3 {
                                    let v = |k: i32| self.data[self.nb(idx, a, k) * nf + f];
                                    s += b[a] * b[a] * (v(3) - 6.0 * v(2) + 15.0 * v(1) - 20.0 * v(0) + 15.0 * v(-1) - 6.0 * v(-2) + v(-3));
                                }
                            }
                            row[second + f] += i12h2 * s;
                        }
                    }
                    if eps_ko != 0.0 {
                        let idx = [ix, iy, iz];
                        // σ h⁵ (D₊D₋)³/64 along the axes with three evolved points on both sides; ψ and Q only
                        for (f, rv) in row.iter_mut().enumerate().take(dissipated) {
                            let mut s = 0.0;
                            for a in 0..3 {
                                if stencils::left(code, a) == 3 && stencils::right(code, a) == 3 {
                                    let v = |k: i32| self.data[self.nb(idx, a, k) * nf + f];
                                    s += v(3) - 6.0 * v(2) + 15.0 * v(1) - 20.0 * v(0) + 15.0 * v(-1) - 6.0 * v(-2) + v(-3);
                                }
                            }
                            *rv += scale * s;
                        }
                    }
                }
            }
        });
        for c in &self.copies {
            for f in 0..nf {
                rhs[c.point * nf + f] = c.w[0] * rhs[c.src[0] * nf + f] + c.w[1] * rhs[c.src[1] * nf + f];
            }
        }
        if self.boundary == GhBoundary::Radiative {
            self.radiative_rhs(&mut rhs);
        }
        rhs
    }

    /// The flat value of field f (ψ = η, the rest 0).
    pub fn flat(f: usize) -> f64 {
        match f {
            0 => -1.0,
            4 | 7 | 9 => 1.0,
            _ => 0.0,
        }
    }

    /// The radiative condition in the band (coordinates relative to the grid's centre).
    fn radiative_rhs(&self, rhs: &mut [f64]) {
        let [nx, ny, nz] = self.dims;
        let i12h = 1.0 / (12.0 * self.h);
        for ix in 0..nx {
            for iy in 0..ny {
                for iz in 0..nz {
                    let idx = [ix, iy, iz];
                    if (0..3).all(|a| idx[a] >= BAND && idx[a] + BAND < self.dims[a]) {
                        continue;
                    }
                    let x: [f64; 3] = std::array::from_fn(|a| (idx[a] as f64 - 0.5 * (self.dims[a] as f64 - 1.0)) * self.h);
                    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                    let p = self.index(ix, iy, iz);
                    for f in 0..self.nf {
                        let mut adv = 0.0;
                        for a in 0..3 {
                            let l = idx[a].min(3) as u32;
                            let rr = (self.dims[a] - 1 - idx[a]).min(3) as u32;
                            let s = stencils::first(l, rr);
                            adv += x[a] / r * (self.apply(s, idx, a, f) * i12h);
                        }
                        rhs[p * self.nf + f] = -adv - (self.data[p * self.nf + f] - self.flat[f]) / r;
                    }
                }
            }
        }
    }

    /// One RK4 step; `stage(grid, frac)` sets values from outside after each stage (frac of the step: ½, ½, 1, 1),
    /// e.g. a refined box's band from its parent. The excised shell is refilled at the end.
    pub fn step_rk4_with(&mut self, dt: f64, params: &GhParams, eps_ko: f64, stage: impl FnMut(&mut GhGrid, f64)) {
        self.step_kernel_with(dt, &GhKernel(params), eps_ko, stage);
    }

    /// [`Self::step_rk4_with`] for any [`PointKernel`].
    pub fn step_kernel_with(&mut self, dt: f64, kernel: &dyn PointKernel, eps_ko: f64, mut stage: impl FnMut(&mut GhGrid, f64)) {
        let y0 = self.data.clone();
        let set = |g: &mut GhGrid, k: &[f64], c: f64| g.data.par_iter_mut().zip(y0.par_iter()).zip(k.par_iter()).for_each(|((v, y), k)| *v = y + c * k);
        let k1 = self.rhs_kernel(kernel, eps_ko);
        set(self, &k1, 0.5 * dt);
        stage(self, 0.5);
        let k2 = self.rhs_kernel(kernel, eps_ko);
        set(self, &k2, 0.5 * dt);
        stage(self, 0.5);
        let k3 = self.rhs_kernel(kernel, eps_ko);
        set(self, &k3, dt);
        stage(self, 1.0);
        let k4 = self.rhs_kernel(kernel, eps_ko);
        self.data.par_iter_mut().enumerate().for_each(|(i, v)| *v = y0[i] + dt / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]));
        stage(self, 1.0);
        self.refill();
    }

    /// One RK4 step.
    pub fn step_rk4(&mut self, dt: f64, params: &GhParams, eps_ko: f64) {
        self.step_rk4_with(dt, params, eps_ko, |_, _| {});
    }

    /// The constraint C_a = H_a + Γ_a at every evolved interior point (NaN elsewhere): 4 values per point. (On a
    /// grid of another kernel the first 24 fields must be the GH ones, as for [`Self::adm_all`] and [`Self::to_z4c`].)
    pub fn constraint_field(&self, params: &GhParams) -> Vec<f64> {
        let [_, ny, nz] = self.dims;
        let ranges = [self.interior_axis(0), self.interior_axis(1), self.interior_axis(2)];
        let mut out = vec![f64::NAN; self.npts() * 4];
        out.par_chunks_mut(ny * nz * 4).enumerate().for_each(|(ix, slab)| {
            if !ranges[0].contains(&ix) {
                return;
            }
            for iy in ranges[1].clone() {
                for iz in ranges[2].clone() {
                    let p = self.index(ix, iy, iz);
                    if !self.active(p) {
                        continue;
                    }
                    let d = self.derivs(ix, iy, iz);
                    let c = super::equations::constraint(&self.data[p * self.nf..p * self.nf + self.nf], &d, params);
                    slab[(iy * nz + iz) * 4..(iy * nz + iz) * 4 + 4].copy_from_slice(&c);
                }
            }
        });
        out
    }

    /// The RMS of |C| = (Σ_a C_a²)^½ over the evolved interior points with `keep(x)`.
    pub fn constraint_rms(&self, params: &GhParams, keep: impl Fn([f64; 3]) -> bool) -> f64 {
        let c = self.constraint_field(params);
        let [_, ny, nz] = self.dims;
        let (mut s, mut k) = (0.0, 0usize);
        for p in 0..self.npts() {
            let v = &c[p * 4..p * 4 + 4];
            if v[0].is_nan() || !keep(self.point(p / (ny * nz), (p / nz) % ny, p % nz)) {
                continue;
            }
            s += v[0] * v[0] + v[1] * v[1] + v[2] * v[2] + v[3] * v[3];
            k += 1;
        }
        // (no point: not a number, rather than a constraint that holds perfectly)
        (s / k as f64).sqrt()
    }

    /// Whether every value is finite.
    pub fn finite(&self) -> bool {
        self.data.par_iter().all(|v| v.is_finite())
    }

    /// The derivatives at any point, the stencils chosen by the grid's edges only (excision ignored): for the
    /// measurements (ADM data on every point).
    fn derivs_anywhere(&self, ix: usize, iy: usize, iz: usize) -> GhDerivs {
        if self.boundary == GhBoundary::Periodic {
            return self.derivs(ix, iy, iz);
        }
        let idx = [ix, iy, iz];
        let edge_code = |q: [usize; 3]| {
            let mut c = ACTIVE;
            for a in 0..3 {
                let l = q[a].min(3) as u32;
                let r = (self.dims[a] - 1 - q[a]).min(3) as u32;
                c |= l << (4 * a) | r << (4 * a + 2);
            }
            c
        };
        let i12h = 1.0 / (12.0 * self.h);
        let mut d = GhDerivs::default();
        let code = edge_code(idx);
        for a in 0..3 {
            let s1 = stencils::first(stencils::left(code, a), stencils::right(code, a));
            for c in 0..10 {
                d.dg[a][c] = self.apply(s1, idx, a, G + c) * i12h;
            }
        }
        d
    }

    /// ADM data (γ_ij, K_ij, N, β^i) at every point (K from the first derivatives; on excised points from their
    /// refilled or stale values).
    pub fn adm_all(&self) -> Vec<([f64; 6], [f64; 6], f64, [f64; 3])> {
        let [_, ny, nz] = self.dims;
        (0..self.npts())
            .into_par_iter()
            .map(|p| {
                let (ix, iy, iz) = (p / (ny * nz), (p / nz) % ny, p % nz);
                let d = self.derivs_anywhere(ix, iy, iz);
                super::equations::adm(&self.data[p * self.nf..p * self.nf + self.nf], &d)
            })
            .collect()
    }

    /// The same spacetime as a `Z4cGrid` (from the ADM data, Θ = 0), for the measurements written for Z4c: the
    /// Hamiltonian and momentum constraints, the apparent-horizon finder. Excised points far inside the sphere
    /// (not refilled) carry flat data. The Z4c grid's coordinates are this grid's minus `origin` (it is centred on
    /// it; a periodic grid keeps x = i·h).
    pub fn to_z4c(&self) -> crate::spacetime::z4c_grid::Z4cGrid {
        use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
        let adm = self.adm_all();
        let deep: Vec<bool> = match &self.codes {
            None => vec![false; self.npts()],
            Some(c) => {
                let mut refilled = vec![false; self.npts()];
                for r in &self.refills {
                    refilled[r.point] = true;
                }
                (0..self.npts()).map(|p| c[p] & ACTIVE == 0 && !refilled[p]).collect()
            }
        };
        let [nx, ny, nz] = self.dims;
        let mut z = match self.boundary {
            GhBoundary::Periodic => Z4cGrid::new_box(self.dims, self.h),
            _ => Z4cGrid::new(nx, self.h, Z4cBoundary::Sommerfeld),
        };
        let h = self.h;
        let periodic = self.boundary == GhBoundary::Periodic;
        z.fill_from_adm(|x| {
            let idx: [usize; 3] = std::array::from_fn(|a| if periodic { (x[a] / h).round() as usize } else { (x[a] / h + 0.5 * (self.dims[a] as f64 - 1.0)).round() as usize });
            let p = (idx[0] * ny + idx[1]) * nz + idx[2];
            if deep[p] {
                ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3])
            } else {
                adm[p]
            }
        });
        z
    }
}
