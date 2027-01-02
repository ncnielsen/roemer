//! One grid of the GH fields: fourth-order finite differences (sixth order on request), Kreiss–Oliger dissipation, RK4, a periodic or an
//! outer boundary, and excision.
//!
//! Layout: [`NF`] values per point, point (ix, iy, iz) at `((ix·ny + iy)·nz + iz)·NF` (as `Z4cGrid`). A periodic grid
//! has its point i at `origin + i·h` (the testbeds' convention); any other grid is centred on `origin`, point i
//! at `origin + (i − (n−1)/2)·h`.

use super::equations::{
    G, GROUP, GhDerivs, GhParams, H, ListedRates, NF, Q, rhs_point, spatial_determinant,
};

/// The most fields per point a grid holds ([`PointKernel::nf`]).
pub const MAX_FIELDS: usize = 32;
/// The most fields with second derivatives ([`PointKernel::second_order`]).
pub const MAX_SECOND: usize = 12;
/// The most fields with lopsided differences along the shift ([`PointKernel::along`]).
pub const MAX_ALONG: usize = 2;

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
    /// The leading fields that [`GhGrid::set_shift_term`] acts on, at most [`Self::second_order`], which is the default.
    fn shifted(&self) -> usize {
        self.second_order()
    }
    /// The fields whose derivative along the shift, β^i ∂_i u, the kernel wants from the lopsided differences of
    /// [`GhGrid::along_shift`] (none by default; at most [`MAX_ALONG`]): [`Self::rhs_along`] is then called in place of [`Self::rhs`].
    fn along(&self) -> &[usize] {
        &[]
    }
    /// The time derivatives at a point with `along[k]` = β^i ∂_i of the field [`Self::along`]`()[k]`.
    fn rhs_along(&self, u: &[f64], d: &PointDerivs, _along: &[f64], out: &mut [f64]) {
        self.rhs(u, d, out);
    }
    /// The time derivatives at a point (`out`: nf values).
    fn rhs(&self, u: &[f64], d: &PointDerivs, out: &mut [f64]);
    /// The same as a list for many points at once, if there is one; a grid then does not ask [`Self::rhs`].
    #[doc(hidden)]
    fn listed(&self) -> Option<ListedRates> {
        None
    }
    /// The parameters of the GH system, if this is that system: for [`GhBoundary::ConstraintPreserving`], which no other has.
    #[doc(hidden)]
    fn harmonic(&self) -> Option<&GhParams> {
        None
    }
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
    fn listed(&self) -> Option<ListedRates> {
        Some(ListedRates::harmonic(self.0))
    }
    fn harmonic(&self) -> Option<&GhParams> {
        Some(self.0)
    }
}
use super::edge::{self, Face, FacePoint};
use super::excision::{self, Excision, Geometry, Refill};
use super::stencils::{
    self, ACTIVE, CENTRED, D1_C, D1_SIXTH, D2_C, D2_SIXTH, EDGE_DISSIPATION, EDGE_ROWS,
    EIGHTH_DIFFERENCE, FULL, SHIFT_TERM_SIXTH, Stencil,
};
use super::tree::{GhBox, GhBoxes};
use crate::mesh::step::{Plan, execute};
use rayon::prelude::*;

/// Points of the outer band (radiative or fixed): three, the reach of the dissipation.
pub const BAND: usize = 3;

/// How a refusal names [`GhGrid::set_sixth_order`].
#[doc(hidden)]
pub const SIXTH_ORDER: &str = "differences of sixth order";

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
    /// Every point is evolved, with differences that sum by parts. On the faces C_a = 0 is asked for, and that what comes in of the
    /// coordinates and of gravitational waves is that of a given solution: flat space, or the state at [`GhGrid::hold_edge`]. Only for the GH
    /// system itself, with constraint damping and a small shift at the edge: C_a = 0 throws violations of the constraints back.
    ConstraintPreserving,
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
    [
        (cxx * g[1] + cxy * g[2] + cxz * g[3]) * idet,
        (cxy * g[1] + cyy * g[2] + cyz * g[3]) * idet,
        (cxz * g[1] + cyz * g[2] + czz * g[3]) * idet,
    ]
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
    /// [`Self::set_sixth_order`].
    sixth_order: bool,
    /// The given solution at [`Self::face_points`] ([`Self::hold_edge`]); empty: flat space.
    edge_given: Vec<[f64; 10]>,
    /// The copies.
    copies: Vec<RhsCopy>,
    /// Availability codes (with an excision), see [`stencils`].
    codes: Option<Vec<u32>>,
    refills: Vec<Refill>,
}

impl GhGrid {
    /// A cubic grid of n³ points with spacing h centred on `origin` (n > 2·BAND + 4).
    pub fn new(n: usize, h: f64, boundary: GhBoundary, origin: [f64; 3]) -> Self {
        assert!(
            boundary == GhBoundary::Periodic || n > 2 * BAND + 4,
            "a GH grid needs more than {} points",
            2 * BAND + 4
        );
        Self {
            dims: [n; 3],
            h,
            boundary,
            origin,
            data: vec![0.0; n * n * n * NF],
            nf: NF,
            flat: (0..NF).map(Self::flat).collect(),
            excision: None,
            copy_rhs: true,
            copy_reach: 2,
            shift_term: false,
            sixth_order: false,
            edge_given: Vec::new(),
            copies: Vec::new(),
            codes: None,
            refills: Vec::new(),
        }
    }

    /// A periodic box of `dims` points (the testbeds' channel: [50ρ, 1, 1]); point 0 at the origin.
    pub fn new_box(dims: [usize; 3], h: f64) -> Self {
        Self {
            dims,
            h,
            boundary: GhBoundary::Periodic,
            origin: [0.0; 3],
            data: vec![0.0; dims[0] * dims[1] * dims[2] * NF],
            nf: NF,
            flat: (0..NF).map(Self::flat).collect(),
            excision: None,
            copy_rhs: true,
            copy_reach: 2,
            shift_term: false,
            sixth_order: false,
            edge_given: Vec::new(),
            copies: Vec::new(),
            codes: None,
            refills: Vec::new(),
        }
    }

    /// The same grid holding `nf` fields per point with flat values `flat` (zeroed): for another [`PointKernel`].
    pub fn with_fields(mut self, flat: Vec<f64>) -> Self {
        assert!(
            !flat.is_empty() && flat.len() <= MAX_FIELDS,
            "at most {MAX_FIELDS} fields"
        );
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
    ///
    /// On a grid with [`Self::set_sixth_order`] it is the eighth difference ([`stencils::SHIFT_TERM_SIXTH`]) and vanishes like h⁶.
    pub fn set_shift_term(&mut self, on: bool) {
        self.shift_term = on;
    }
    pub fn shift_term(&self) -> bool {
        self.shift_term
    }

    /// Differences of sixth order in space (off by default), for a periodic box or one with a fixed outer band; for refined boxes
    /// [`GhTree::set_sixth_order`](super::tree::GhTree::set_sixth_order).
    ///
    /// First and second derivatives take 7 points along an axis, mixed ones 36. The dissipation then takes the eighth
    /// difference, −σ h⁷ (D₊D₋)⁴/256, which is of seventh order. Like the one of fourth-order grids it damps the shortest wave at the
    /// rate σ/h along each axis.
    ///
    /// The outer band is four points wide, one more than at fourth order. Next to an excised sphere every point that would read an
    /// excised one takes the time derivatives of a point farther out (simple excision): see [`Self::copied_radius`].
    ///
    /// An error, which names the reason, for a radiative or a constraint-preserving edge, one-sided differences at the sphere and a spinning hole. A graphics
    /// card refuses a grid with the option.
    pub fn set_sixth_order(&mut self, on: bool) -> Result<(), String> {
        if on && self.boundary == GhBoundary::Radiative {
            return Err(format!("{SIXTH_ORDER} have no radiative edge"));
        }
        if on && self.boundary == GhBoundary::ConstraintPreserving {
            return Err(format!("{SIXTH_ORDER} have no constraint-preserving edge"));
        }
        if on && self.boundary != GhBoundary::Periodic && self.dims.iter().any(|n| *n <= 12) {
            return Err(format!("{SIXTH_ORDER} need more than 12 points per axis"));
        }
        if on && !self.copy_rhs {
            return Err(format!("{SIXTH_ORDER} have no one-sided differences"));
        }
        let before = std::mem::replace(&mut self.sixth_order, on);
        if let Some(e) = self.excision.filter(|_| on != before) {
            self.set_excision(Some(e))
                .inspect_err(|_| self.sixth_order = before)?;
        }
        Ok(())
    }

    /// Points of the outer band of this grid, the reach of the dissipation.
    pub fn band(&self) -> usize {
        if self.sixth_order { BAND + 1 } else { BAND }
    }

    /// The largest distance from the excised sphere's centre of a point with copied time derivatives; 0 if there is none. It must
    /// lie inside the horizon: outside, the copies can reach the rest of the grid.
    pub fn copied_radius(&self) -> f64 {
        let Some(e) = self.excision else { return 0.0 };
        let [_, ny, nz] = self.dims;
        self.copies
            .iter()
            .map(|c| {
                let x = self.point(c.point / (ny * nz), (c.point / nz) % ny, c.point % nz);
                (0..3)
                    .map(|a| (x[a] - e.centre[a]).powi(2))
                    .sum::<f64>()
                    .sqrt()
            })
            .fold(0.0, f64::max)
    }

    /// An error if a point with copied time derivatives lies at `horizon` or beyond.
    pub fn check_copied_radius(&self, horizon: f64) -> Result<(), String> {
        let radius = self.copied_radius();
        if radius < horizon {
            return Ok(());
        }
        Err(format!(
            "the points with copied time derivatives reach radius {radius:.3}, the horizon is at {horizon:.3}: take a smaller spacing or a smaller excised sphere"
        ))
    }

    /// Marks the points that read no excised one ([`CENTRED`]) and gives the others a source: the first marked point along the outward
    /// diagonal.
    fn sixth_order_copies(&self, e: &Excision, codes: &mut [u32]) -> Result<Vec<RhsCopy>, String> {
        let [_, ny, nz] = self.dims;
        let band = self.band() as i64;
        // what a point reads: 4 points along the axes, 3 by 3 in the planes
        let mut axes = Vec::new();
        let mut corners = Vec::new();
        for a in 0..3 {
            for k in (-4i64..=4).filter(|k| *k != 0) {
                let mut o = [0; 3];
                o[a] = k;
                axes.push(o);
            }
            for (k, l) in (-3i64..=3).flat_map(|k| (-3i64..=3).map(move |l| (k, l))) {
                if k != 0 && l != 0 {
                    let mut o = [0; 3];
                    (o[a], o[(a + 1) % 3]) = (k, l);
                    corners.push(o);
                }
            }
        }
        let place = |p: usize| [p / (ny * nz), (p / nz) % ny, p % nz].map(|i| i as i64);
        let inside =
            |j: [i64; 3]| (0..3).all(|a| j[a] >= band && j[a] + band < self.dims[a] as i64);
        let index = |j: [i64; 3]| self.index(j[0] as usize, j[1] as usize, j[2] as usize);
        let moved = |j: [i64; 3], o: [i64; 3], k: i64| std::array::from_fn(|a| j[a] + k * o[a]);
        let near = e.radius + 5.0 * self.h;
        let missing = |j: [i64; 3], offsets: &[[i64; 3]]| -> [i64; 3] {
            let mut outward = [0; 3];
            for o in offsets {
                if codes[index(moved(j, *o, 1))] & ACTIVE == 0 {
                    (0..3).for_each(|a| outward[a] -= o[a].signum());
                }
            }
            outward.map(i64::signum)
        };
        let (mut centred, mut left) = (vec![false; codes.len()], Vec::new());
        for p in (0..codes.len()).filter(|p| codes[*p] & ACTIVE != 0) {
            let j = place(p);
            if !inside(j) {
                continue;
            }
            let x = self.point(j[0] as usize, j[1] as usize, j[2] as usize);
            let far = (0..3).map(|a| (x[a] - e.centre[a]).powi(2)).sum::<f64>() > near * near;
            let reads_excised = |offsets: &[[i64; 3]]| {
                offsets
                    .iter()
                    .any(|o| codes[index(moved(j, *o, 1))] & ACTIVE == 0)
            };
            if far || !(reads_excised(&axes) || reads_excised(&corners)) {
                centred[p] = true;
            } else {
                left.push((p, j, x));
            }
        }
        let mut copies = Vec::with_capacity(left.len());
        for (p, j, x) in left {
            // away from what is missing along the axes, or in the planes if nothing is along them
            let along = Some(missing(j, &axes)).filter(|s| *s != [0; 3]);
            let s = along.unwrap_or_else(|| missing(j, &corners));
            let source = (1..=8)
                .map(|k| moved(j, s, k))
                .take_while(|q| inside(*q))
                .map(index)
                .find(|q| centred[*q])
                .ok_or_else(|| {
                    format!("excision: no point with its own time derivatives outward of {x:?}")
                })?;
            copies.push(RhsCopy {
                point: p,
                src: [source; 2],
                w: [1.0, 0.0],
            });
        }
        codes
            .iter_mut()
            .zip(centred)
            .filter(|(_, c)| *c)
            .for_each(|(code, _)| *code |= CENTRED);
        Ok(copies)
    }

    pub fn sixth_order(&self) -> bool {
        self.sixth_order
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
        assert!(
            !self.sixth_order || b == GhBoundary::Fixed,
            "{SIXTH_ORDER} have neither a radiative nor a constraint-preserving edge"
        );
        assert!(
            b != GhBoundary::Periodic && self.boundary != GhBoundary::Periodic,
            "a grid's periodicity is fixed"
        );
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
        Geometry {
            dims: self.dims,
            h: self.h,
            corner: self.point(0, 0, 0),
        }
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
        let pts: Vec<[f64; 3]> = (0..self.npts())
            .map(|p| self.point(p / (ny * nz), (p / nz) % ny, p % nz))
            .collect();
        let nf = self.nf;
        self.data
            .par_chunks_mut(nf)
            .zip(pts.par_iter())
            .for_each(|(row, x)| f(*x, row));
    }

    /// Excise the sphere (or stop excising with None); refills the excised shell from the evolved points.
    pub fn set_excision(&mut self, ex: Option<Excision>) -> Result<(), String> {
        if self.sixth_order && ex.is_some_and(|e| e.spin != 0.0) {
            return Err(format!(
                "{SIXTH_ORDER} are not available for a spinning hole"
            ));
        }
        assert!(
            ex.is_none() || self.boundary != GhBoundary::Periodic,
            "excision on a periodic grid"
        );
        match ex {
            None => {
                self.excision = None;
                self.codes = None;
                self.refills.clear();
                self.copies.clear();
            }
            Some(e) => {
                let geo = self.geometry();
                let mut codes = excision::mask(&geo, &e, self.band())?;
                if (0..self.npts()).any(|p| self.near_edge(self.place(p), EDGE_ROWS + 2) && codes[p] != FULL) {
                    return Err("excision: the excised region is too near a constraint-preserving edge".into());
                }
                let sixth = self
                    .sixth_order
                    .then(|| self.sixth_order_copies(&e, &mut codes))
                    .transpose()?;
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
                if let Some(copies) = sixth {
                    self.copies = copies;
                } else if self.copy_rhs {
                    let [_, ny, nz] = self.dims;
                    let reach = self.copy_reach;
                    let full = |c: u32| {
                        c & ACTIVE != 0
                            && (0..3).all(|a| {
                                stencils::left(c, a) >= reach && stencils::right(c, a) >= reach
                            })
                    };
                    for p in 0..self.npts() {
                        let c = codes[p];
                        if c & ACTIVE == 0 || full(c) {
                            continue;
                        }
                        let s: [i64; 3] = std::array::from_fn(|a| {
                            if stencils::left(c, a) < reach {
                                1
                            } else if stencils::right(c, a) < reach {
                                -1
                            } else {
                                0
                            }
                        });
                        let idx = [p / (ny * nz), (p / nz) % ny, p % nz];
                        // a spinning hole: along the null direction, which runs more slantwise, so farther to a full point
                        let (s, most) = e
                            .upstream(self.point(idx[0], idx[1], idx[2]))
                            .map_or((s, 4i64), |u| (u, 12));
                        let at = |k: i64| -> Option<usize> {
                            let j: [i64; 3] = std::array::from_fn(|a| idx[a] as i64 + k * s[a]);
                            (0..3)
                                .all(|a| {
                                    j[a] >= BAND as i64
                                        && j[a] + (BAND as i64) < self.dims[a] as i64
                                })
                                .then(|| self.index(j[0] as usize, j[1] as usize, j[2] as usize))
                        };
                        let src = (1..=most).find(|&k| at(k).is_some_and(|q| full(codes[q])));
                        let cp = src.and_then(|k| at(k)).map(|q1| RhsCopy {
                            point: p,
                            src: [q1, q1],
                            w: [1.0, 0.0],
                        });
                        match cp {
                            Some(c) => self.copies.push(c),
                            None => {
                                return Err(format!(
                                    "excision: no full point inward of {:?}",
                                    self.point(idx[0], idx[1], idx[2])
                                ));
                            }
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
        if self.sixth_order && !on {
            return Err(format!("{SIXTH_ORDER} have no one-sided differences"));
        }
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

    /// Whether the equations give point p its time derivatives: an evolved point, on a sixth-order grid only if it reads no excised one.
    fn has_rates(&self, p: usize) -> bool {
        let wanted = if self.sixth_order { CENTRED } else { ACTIVE };
        self.codes.as_ref().is_none_or(|c| c[p] & wanted != 0)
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
        j[a] = if self.boundary == GhBoundary::Periodic {
            v.rem_euclid(self.dims[a] as i64) as usize
        } else {
            v as usize
        };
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
        if self.sixth_order {
            return self.point_derivs_sixth(idx, second);
        }
        if self.near_edge(idx, EDGE_ROWS) {
            return self.point_derivs_at_edge(idx, second);
        }
        let p = self.index(ix, iy, iz);
        let code = self.code(p);
        let i12h = 1.0 / (12.0 * self.h);
        let i12h2 = 1.0 / (12.0 * self.h * self.h);
        let mut d = PointDerivs {
            d1: [[0.0; MAX_FIELDS]; 3],
            d2: [[0.0; MAX_SECOND]; 6],
        };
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
                    let qi = [
                        q / (self.dims[1] * self.dims[2]),
                        (q / self.dims[2]) % self.dims[1],
                        q % self.dims[2],
                    ];
                    let cq = self.code(q);
                    let sb = stencils::first(stencils::left(cq, b), stencils::right(cq, b));
                    v += sa.w[k] * (self.apply(sb, qi, b, c) * i12h);
                }
                d.d2[super::equations::SYM3[a][b]][c] = v * i12h;
            }
        }
        d
    }

    /// The indices of point `p`.
    fn place(&self, p: usize) -> [usize; 3] {
        let [_, ny, nz] = self.dims;
        [p / (ny * nz), (p / nz) % ny, p % nz]
    }

    /// Whether the point is one of the `rows` outermost along some axis of a grid with a constraint-preserving edge.
    #[inline]
    fn near_edge(&self, idx: [usize; 3], rows: usize) -> bool {
        self.boundary == GhBoundary::ConstraintPreserving
            && (0..3).any(|a| idx[a] < rows || idx[a] + rows >= self.dims[a])
    }

    /// Adds `scale` Σ w u along axis a with the stencil `s` at point `p` to `out`, for the leading fields that `out` has.
    #[inline]
    fn add_stencil(&self, s: &Stencil, p: usize, a: usize, scale: f64, out: &mut [f64]) {
        let stride = [self.dims[1] * self.dims[2], self.dims[2], 1][a] as isize;
        for k in 0..s.len {
            let w = scale * s.w[k];
            let from = p.wrapping_add_signed(s.off[k] as isize * stride) * self.nf;
            out.iter_mut()
                .zip(&self.data[from..])
                .for_each(|(v, u)| *v += w * u);
        }
    }

    /// [`Self::point_derivs`] next to a constraint-preserving edge. (No excised point is near: [`Self::set_excision`].)
    fn point_derivs_at_edge(&self, idx: [usize; 3], second: usize) -> PointDerivs {
        let (i12h, i12h2) = (1.0 / (12.0 * self.h), 1.0 / (12.0 * self.h * self.h));
        let p = self.index(idx[0], idx[1], idx[2]);
        let mut d = PointDerivs {
            d1: [[0.0; MAX_FIELDS]; 3],
            d2: [[0.0; MAX_SECOND]; 6],
        };
        let along: [(Stencil, Stencil); 3] =
            std::array::from_fn(|a| stencils::at_edge(idx[a], self.dims[a]));
        for a in 0..3 {
            self.add_stencil(&along[a].0, p, a, i12h, &mut d.d1[a][..self.nf]);
            let own = &mut d.d2[super::equations::SYM3[a][a]][..second];
            self.add_stencil(&along[a].1, p, a, i12h2, own);
        }
        if second == 0 {
            return d;
        }
        for (a, b) in [(0usize, 1usize), (0, 2), (1, 2)] {
            let (along_a, along_b) = (&along[a].0, &along[b].0);
            let out = &mut d.d2[super::equations::SYM3[a][b]][..second];
            for k in 0..along_a.len {
                let mut q = idx;
                q[a] = (q[a] as i32 + along_a.off[k]) as usize;
                let q = self.index(q[0], q[1], q[2]);
                self.add_stencil(along_b, q, b, along_a.w[k] * i12h * i12h, out);
            }
        }
        d
    }

    /// What a [`ListedRates`] reads at an evolved point, one after the other: the fields, their first derivatives along x, y, z, and the second ones of the
    /// leading `second` fields. They have the bits of [`Self::point_derivs`]; where every stencil is centred, all fields are taken together.
    fn give(&self, idx: [usize; 3], second: usize, given: &mut [f64]) {
        let nf = self.nf;
        let p = self.index(idx[0], idx[1], idx[2]);
        if self.sixth_order {
            given[..nf].copy_from_slice(&self.data[p * nf..][..nf]);
            return self.sixth_order_derivatives(idx, second, &mut given[nf..]);
        }
        let mut k = 0;
        let mut row = |values: &[f64]| {
            given[k..][..values.len()].copy_from_slice(values);
            k += values.len();
        };
        row(&self.data[p * nf..][..nf]);
        let Some(near) = self.centred(idx) else {
            let d = self.point_derivs(idx[0], idx[1], idx[2], second);
            d.d1.iter().for_each(|d| row(&d[..nf]));
            d.d2.iter().for_each(|d| row(&d[..second]));
            return;
        };
        let i12h = 1.0 / (12.0 * self.h);
        let i12h2 = 1.0 / (12.0 * self.h * self.h);
        // the first `count` fields at the point p + o
        let at = |o: isize, count: usize| &self.data[p.wrapping_add_signed(o) * nf..][..count];
        let first = |from: isize, along: &[isize; 4], out: &mut [f64]| {
            let [a, b, c, d] = along.map(|o| at(from + o, out.len()));
            let [wa, wb, wc, wd] = [D1_C.w[0], D1_C.w[1], D1_C.w[2], D1_C.w[3]];
            for (f, out) in out.iter_mut().enumerate() {
                *out = (0.0 + wa * a[f] + wb * b[f] + wc * c[f] + wd * d[f]) * i12h;
            }
        };
        let mut v = [0.0; MAX_FIELDS];
        for along in &near {
            first(0, along, &mut v[..nf]);
            row(&v[..nf]);
        }
        for (a, b) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)] {
            let mut v = [0.0; MAX_SECOND];
            let v = &mut v[..second];
            if a == b {
                let [m2, m1, p1, p2] = near[a].map(|o| at(o, second));
                let here = at(0, second);
                let w = D2_C.w;
                for (f, v) in v.iter_mut().enumerate() {
                    *v = (0.0
                        + w[0] * m2[f]
                        + w[1] * m1[f]
                        + w[2] * here[f]
                        + w[3] * p1[f]
                        + w[4] * p2[f])
                        * i12h2;
                }
            } else {
                for (o, w) in near[a].iter().zip(D1_C.w) {
                    let mut inner = [0.0; MAX_SECOND];
                    first(*o, &near[b], &mut inner[..second]);
                    v.iter_mut().zip(&inner).for_each(|(v, x)| *v += w * x);
                }
                v.iter_mut().for_each(|v| *v *= i12h);
            }
            row(v);
        }
    }

    /// How far away the points at −k and k along each axis are, for k = 1 to `K`.
    #[inline]
    fn pairs<const K: usize>(&self, idx: [usize; 3]) -> [[[isize; 2]; K]; 3] {
        let p = self.index(idx[0], idx[1], idx[2]) as isize;
        std::array::from_fn(|a| {
            std::array::from_fn(|k| {
                [-1, 1].map(|side| self.nb(idx, a, side * (k as i32 + 1)) as isize - p)
            })
        })
    }

    /// The derivatives of [`Self::set_sixth_order`], one after the other: the first ones of every field along x, y, z, then the
    /// second ones of the leading `second` fields (xx, xy, xz, yy, yz, zz). Every difference of equal values is exactly zero.
    fn sixth_order_derivatives(&self, idx: [usize; 3], second: usize, out: &mut [f64]) {
        let nf = self.nf;
        let p = self.index(idx[0], idx[1], idx[2]);
        let near = self.pairs::<3>(idx);
        let i60h = 1.0 / (60.0 * self.h);
        let i180h2 = 1.0 / (180.0 * self.h * self.h);
        // the first `count` fields at the point p + o
        let at = |o: isize, count: usize| &self.data[p.wrapping_add_signed(o) * nf..][..count];
        let first = |from: isize, along: &[[isize; 2]; 3], out: &mut [f64]| {
            let [[m1, p1], [m2, p2], [m3, p3]] =
                along.map(|pair| pair.map(|o| at(from + o, out.len())));
            let [w1, w2, w3] = D1_SIXTH;
            for (f, out) in out.iter_mut().enumerate() {
                *out = (w1 * (p1[f] - m1[f]) + w2 * (p2[f] - m2[f]) + w3 * (p3[f] - m3[f])) * i60h;
            }
        };
        let (firsts, seconds) = out.split_at_mut(3 * nf);
        for (along, out) in near.iter().zip(firsts.chunks_exact_mut(nf)) {
            first(0, along, out);
        }
        if second == 0 {
            return;
        }
        for ((a, b), out) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
            .into_iter()
            .zip(seconds.chunks_exact_mut(second))
        {
            if a == b {
                let [[m1, p1], [m2, p2], [m3, p3]] =
                    near[a].map(|pair| pair.map(|o| at(o, second)));
                let here = at(0, second);
                let [w1, w2, w3] = D2_SIXTH;
                for (f, out) in out.iter_mut().enumerate() {
                    let u = here[f];
                    let twice = |m: f64, p: f64| (p - u) + (m - u);
                    *out = (w1 * twice(m1[f], p1[f])
                        + w2 * twice(m2[f], p2[f])
                        + w3 * twice(m3[f], p3[f]))
                        * i180h2;
                }
            } else {
                // the first derivative along a of the first derivative along b
                let mut sum = [0.0; MAX_SECOND];
                for ([m, p], w) in near[a].iter().zip(D1_SIXTH) {
                    let (mut left, mut right) = ([0.0; MAX_SECOND], [0.0; MAX_SECOND]);
                    first(*m, &near[b], &mut left[..second]);
                    first(*p, &near[b], &mut right[..second]);
                    for (s, (l, r)) in sum.iter_mut().zip(left.iter().zip(&right)) {
                        *s += w * (r - l);
                    }
                }
                out.iter_mut()
                    .zip(&sum)
                    .for_each(|(out, s)| *out = s * i60h);
            }
        }
    }

    /// [`Self::point_derivs`] with [`Self::set_sixth_order`].
    fn point_derivs_sixth(&self, idx: [usize; 3], second: usize) -> PointDerivs {
        let nf = self.nf;
        let mut values = [0.0; 3 * MAX_FIELDS + 6 * MAX_SECOND];
        self.sixth_order_derivatives(idx, second, &mut values);
        let mut d = PointDerivs {
            d1: [[0.0; MAX_FIELDS]; 3],
            d2: [[0.0; MAX_SECOND]; 6],
        };
        let (firsts, seconds) = values.split_at(3 * nf);
        d.d1.iter_mut()
            .zip(firsts.chunks_exact(nf))
            .for_each(|(d, v)| d[..nf].copy_from_slice(v));
        for (k, d) in d.d2.iter_mut().enumerate() {
            d[..second].copy_from_slice(&seconds[k * second..][..second]);
        }
        d
    }

    /// The shift term and the dissipation of [`Self::set_sixth_order`], −σ h⁷ (D₊D₋)⁴/256, added to the rates `row` of a point.
    fn add_eighth_differences(
        &self,
        idx: [usize; 3],
        row: &mut [f64],
        second: usize,
        dissipated: usize,
        eps_ko: f64,
    ) {
        if self.shift_term {
            let p = self.index(idx[0], idx[1], idx[2]);
            let b = shift(&self.data[p * self.nf..p * self.nf + 10]);
            let sum = self.eighth_differences(idx, second, b.map(|b| b * b));
            let scale = SHIFT_TERM_SIXTH / (self.h * self.h);
            row[second..]
                .iter_mut()
                .zip(&sum[..second])
                .for_each(|(r, s)| *r -= scale * s);
        }
        if eps_ko != 0.0 {
            let sum = self.eighth_differences(idx, dissipated, [1.0; 3]);
            let scale = eps_ko / (256.0 * self.h);
            row[..dissipated]
                .iter_mut()
                .zip(&sum)
                .for_each(|(r, s)| *r -= scale * s);
        }
    }

    /// The sum over the axes of `factor` times the eighth difference of the first `count` fields.
    fn eighth_differences(
        &self,
        idx: [usize; 3],
        count: usize,
        factor: [f64; 3],
    ) -> [f64; MAX_FIELDS] {
        let nf = self.nf;
        let p = self.index(idx[0], idx[1], idx[2]);
        let here = &self.data[p * nf..][..count];
        let mut sum = [0.0; MAX_FIELDS];
        for (along, factor) in self.pairs::<4>(idx).into_iter().zip(factor) {
            let [[m1, p1], [m2, p2], [m3, p3], [m4, p4]] = along
                .map(|pair| pair.map(|o| &self.data[p.wrapping_add_signed(o) * nf..][..count]));
            let [w1, w2, w3, w4] = EIGHTH_DIFFERENCE;
            for (f, s) in sum[..count].iter_mut().enumerate() {
                let u = here[f];
                let twice = |m: f64, p: f64| (p - u) + (m - u);
                *s += factor
                    * (w1 * twice(m1[f], p1[f])
                        + w2 * twice(m2[f], p2[f])
                        + w3 * twice(m3[f], p3[f])
                        + w4 * twice(m4[f], p4[f]));
            }
        }
        sum
    }

    /// How far away the points at −2, −1, 1, 2 along each axis are, if all differences at the point are centred ones.
    fn centred(&self, idx: [usize; 3]) -> Option<[[isize; 4]; 3]> {
        if self.near_edge(idx, EDGE_ROWS) {
            return None;
        }
        let p = self.index(idx[0], idx[1], idx[2]);
        let near: [[isize; 4]; 3] = std::array::from_fn(|a| {
            [-2, -1, 1, 2].map(|k| self.nb(idx, a, k) as isize - p as isize)
        });
        let wide = |q: usize, a: usize| {
            self.codes.is_none()
                || (stencils::left(self.code(q), a) >= 2 && stencils::right(self.code(q), a) >= 2)
        };
        let all = self.codes.is_none()
            || ((0..3).all(|a| wide(p, a))
                && [(0, 1), (0, 2), (1, 2)]
                    .iter()
                    .all(|&(a, b)| near[a].iter().all(|&o| wide(p.wrapping_add_signed(o), b))));
        all.then_some(near)
    }

    /// Adds the shift term ([`Self::set_shift_term`]) and the Kreiss–Oliger dissipation, σ h⁵ (D₊D₋)³/64 of the first `dissipated` fields, to the rates of a
    /// point, along the axes with three evolved points on both sides.
    fn add_sixth_differences(
        &self,
        idx: [usize; 3],
        row: &mut [f64],
        [second, shifted, dissipated]: [usize; 3],
        eps_ko: f64,
    ) {
        if !self.shift_term && eps_ko == 0.0 {
            return;
        }
        if self.sixth_order {
            return self.add_eighth_differences(idx, row, second, dissipated, eps_ko);
        }
        let nf = self.nf;
        let p = self.index(idx[0], idx[1], idx[2]);
        let code = self.code(p);
        let at_edge = self.near_edge(idx, EDGE_ROWS);
        // Σ over the axes of factor · (D₊D₋)³ of the leading fields
        let sum = |count: usize, factor: Option<[f64; 3]>| {
            let mut s = [0.0; MAX_FIELDS];
            for a in
                (0..3).filter(|&a| stencils::left(code, a) == 3 && stencils::right(code, a) == 3)
            {
                if at_edge && (idx[a] < EDGE_ROWS || idx[a] + EDGE_ROWS >= self.dims[a]) {
                    continue;
                }
                let [m3, m2, m1, u, p1, p2, p3]: [&[f64]; 7] = std::array::from_fn(|k| {
                    &self.data[self.nb(idx, a, k as i32 - 3) * nf..][..count]
                });
                for (f, s) in s[..count].iter_mut().enumerate() {
                    let v = p3[f] - 6.0 * p2[f] + 15.0 * p1[f] - 20.0 * u[f] + 15.0 * m1[f]
                        - 6.0 * m2[f]
                        + m3[f];
                    *s += factor.map_or(v, |x| x[a] * v);
                }
            }
            s
        };
        if self.shift_term {
            let b = shift(&self.data[p * nf..p * nf + 10]);
            let i12h2 = 1.0 / (12.0 * self.h * self.h);
            let s = sum(shifted, Some(b.map(|b| b * b)));
            row[second..]
                .iter_mut()
                .zip(&s[..shifted])
                .for_each(|(r, s)| *r += i12h2 * s);
        }
        if eps_ko != 0.0 {
            let scale = eps_ko / (64.0 * self.h);
            row.iter_mut()
                .zip(&sum(dissipated, None)[..dissipated])
                .for_each(|(r, s)| *r += scale * s);
            if at_edge {
                self.add_edge_dissipation(idx, &mut row[..dissipated], scale);
            }
        }
    }

    /// The dissipation along the axes whose edge is near.
    fn add_edge_dissipation(&self, idx: [usize; 3], row: &mut [f64], scale: f64) {
        for a in 0..3 {
            let (left, right) = (idx[a], self.dims[a] - 1 - idx[a]);
            let (i, side) = match (left < EDGE_ROWS, right < EDGE_ROWS) {
                (true, _) => (left, 1),
                (_, true) => (right, -1),
                _ => continue,
            };
            for (k, w) in EDGE_DISSIPATION[i].iter().enumerate() {
                let from = self.nb(idx, a, side * (k as i32 - i as i32)) * self.nf;
                row.iter_mut()
                    .zip(&self.data[from..])
                    .for_each(|(r, u)| *r += scale * w * u);
            }
        }
    }

    /// Whether the grid has the three points on both sides that [`Self::along_shift`] reads, at every point that is not copied.
    pub fn admits_along_shift(&self) -> Result<(), String> {
        if self.sixth_order {
            return Err(format!("{SIXTH_ORDER} have no form with lopsided differences along the shift"));
        }
        if self.excision.is_some() && !(self.copy_rhs && self.copy_reach == 3) {
            return Err("lopsided differences along the shift need three evolved points on both sides: next to an excised region use copied time derivatives with a copy reach of 3".into());
        }
        Ok(())
    }

    /// β^i ∂_i of the listed fields at an evolved point, by fourth-order differences that lean to where the shift points:
    /// along each axis (−3, −10, 18, −6, 1)/12h at the offsets −1 to 3 for β^i > 0 and the mirror image for β^i < 0.
    ///
    /// In ∂_t u = β^i ∂_i u the signal comes from there. Written without a branch: with d_n = u(n) − u(−n) and the sixth difference δ⁶,
    /// 12h β^i ∂_i u = Σ_i [β^i (10.5 d₁ − 3 d₂ + 0.5 d₃) + 0.5 |β^i| δ_i⁶u].
    ///
    /// An axis without three evolved points on both sides adds nothing: simple excision with a reach of 3 overwrites the rates of
    /// such a point ([`Self::admits_along_shift`]).
    pub fn along_shift(&self, idx: [usize; 3], fields: &[usize]) -> [f64; MAX_ALONG] {
        let nf = self.nf;
        let p = self.index(idx[0], idx[1], idx[2]);
        let code = self.code(p);
        let b = shift(&self.data[p * nf..p * nf + 10]);
        let i12h = 1.0 / (12.0 * self.h);
        let mut out = [0.0; MAX_ALONG];
        for (out, &f) in out.iter_mut().zip(fields) {
            let mut s = 0.0;
            for a in 0..3 {
                if stencils::left(code, a) == 3 && stencils::right(code, a) == 3 {
                    let v = |k: i32| self.data[self.nb(idx, a, k) * nf + f];
                    let (d1, d2, d3) = (v(1) - v(-1), v(2) - v(-2), v(3) - v(-3));
                    let sixth = v(3) - 6.0 * v(2) + 15.0 * v(1) - 20.0 * v(0) + 15.0 * v(-1) - 6.0 * v(-2) + v(-3);
                    s += b[a] * (10.5 * d1 - 3.0 * d2 + 0.5 * d3) + 0.5 * b[a].abs() * sixth;
                }
            }
            *out = s * i12h;
        }
        out
    }

    /// The GH derivatives at an evolved point.
    pub fn derivs(&self, ix: usize, iy: usize, iz: usize) -> GhDerivs {
        GhKernel::derivs(&self.point_derivs(ix, iy, iz, 10))
    }

    /// The points of the six faces where [`GhBoundary::ConstraintPreserving`] sets its conditions, one face after the other; a point of an
    /// edge or corner comes once for each face it is on.
    fn face_points(&self) -> Vec<(usize, Face)> {
        (0..3)
            .flat_map(|axis| [false, true].map(|upper| Face { axis, upper }))
            .flat_map(|face| {
                let at = if face.upper { self.dims[face.axis] - 1 } else { 0 };
                (0..self.npts())
                    .filter(move |&p| self.place(p)[face.axis] == at)
                    .map(move |p| (p, face))
            })
            .collect()
    }

    fn face_point(&self, p: usize, face: Face) -> FacePoint<'_> {
        let idx = self.place(p);
        // (the conditions need first derivatives only)
        let mut d = GhKernel::derivs(&self.point_derivs_at_edge(idx, 0));
        let through = stencils::through_edge(face.upper);
        d.dg[face.axis] = [0.0; 10];
        self.add_stencil(&through, p, face.axis, 1.0 / (12.0 * self.h), &mut d.dg[face.axis]);
        let from_centre =
            (0..3).map(|a| (idx[a] as f64 - 0.5 * (self.dims[a] as f64 - 1.0)) * self.h);
        FacePoint {
            u: &self.data[p * self.nf..][..self.nf],
            d,
            face,
            r: from_centre.map(|x| x * x).sum::<f64>().sqrt(),
        }
    }

    /// The present state is the given solution of [`GhBoundary::ConstraintPreserving`]: what comes in of the coordinates and of
    /// gravitational waves stays as it is now. For a solution that does not depend on time, such as a black hole at rest.
    pub fn hold_edge(&mut self) {
        assert_eq!(self.boundary, GhBoundary::ConstraintPreserving);
        self.edge_given = self
            .face_points()
            .par_iter()
            .map(|&(p, face)| self.face_point(p, face).given())
            .collect();
    }

    /// The largest shift on the faces over the speed of light, (γ_ij β^i β^j)^½/α: what the limit of a constraint-preserving edge is for.
    pub fn edge_shift(&self) -> f64 {
        (0..self.npts())
            .into_par_iter()
            .filter(|&p| {
                let idx = self.place(p);
                (0..3).any(|a| idx[a] == 0 || idx[a] + 1 == self.dims[a])
            })
            .map(|p| edge::shift_speed(&self.data[p * self.nf..][..self.nf]))
            // (not a number: larger than any limit)
            .map(|v| if v.is_nan() { f64::INFINITY } else { v })
            .reduce(|| 0.0, f64::max)
    }

    /// The conditions on the faces, added to rates that are those of the equations.
    fn add_edge_conditions(&self, rhs: &mut [f64], params: &GhParams) {
        let points = self.face_points();
        let changes: Vec<[f64; 10]> = points
            .par_iter()
            .enumerate()
            .map(|(k, &(p, face))| {
                let given = self.edge_given.get(k).unwrap_or(&[0.0; 10]);
                self.face_point(p, face).change(params, given, self.h)
            })
            .collect();
        for ((p, _), change) in points.into_iter().zip(changes) {
            rhs[p * self.nf + Q..][..10]
                .iter_mut()
                .zip(change)
                .for_each(|(r, c)| *r += c);
        }
    }

    /// Evolved index range along an axis.
    fn evolved_axis(&self, a: usize) -> std::ops::Range<usize> {
        match self.boundary {
            GhBoundary::ConstraintPreserving => 0..self.dims[a],
            _ => self.interior_axis(a),
        }
    }

    /// The indices along an axis of the points with centred stencils about them.
    fn interior_axis(&self, a: usize) -> std::ops::Range<usize> {
        match self.boundary {
            GhBoundary::Periodic => 0..self.dims[a],
            _ => self.band()..self.dims[a] - self.band(),
        }
    }

    /// The right-hand side of the GH system (point-major, like the data). Public as the reference for the GPU port.
    pub fn rhs(&self, params: &GhParams, eps_ko: f64) -> Vec<f64> {
        self.rhs_kernel(&GhKernel(params), eps_ko)
    }

    /// The right-hand side of any [`PointKernel`] (its nf must be the grid's).
    pub fn rhs_kernel(&self, kernel: &dyn PointKernel, eps_ko: f64) -> Vec<f64> {
        let nf = self.nf;
        assert_eq!(
            kernel.nf(),
            nf,
            "the kernel's field count is not the grid's"
        );
        let (second, along) = (kernel.second_order(), kernel.along());
        let counts = [second, kernel.shifted(), kernel.dissipated()];
        if !along.is_empty() {
            self.admits_along_shift().unwrap_or_else(|why| panic!("{why}"));
        }
        let [_, ny, nz] = self.dims;
        let ranges = [
            self.evolved_axis(0),
            self.evolved_axis(1),
            self.evolved_axis(2),
        ];
        let mut rhs = vec![0.0; self.data.len()];
        let listed = kernel.listed();
        rhs.par_chunks_mut(ny * nz * nf).enumerate().for_each_init(
            || listed.as_ref().map(ListedRates::prepare),
            |working, (ix, slab)| {
                if !ranges[0].contains(&ix) {
                    return;
                }
                let evolved = ranges[1]
                    .clone()
                    .flat_map(|iy| ranges[2].clone().map(move |iz| [ix, iy, iz]))
                    .filter(|&[_, iy, iz]| self.has_rates(self.index(ix, iy, iz)));
                let place = |[_, iy, iz]: [usize; 3]| (iy * nz + iz) * nf..(iy * nz + iz + 1) * nf;
                if let (Some(list), Some((work, given))) = (&listed, working) {
                    let points: Vec<[usize; 3]> = evolved.collect();
                    for group in points.chunks(GROUP) {
                        // (some points at a time, so that a line of the cache is written once)
                        const SOME: usize = 8;
                        for (n, some) in group.chunks(SOME).enumerate() {
                            let mut rows = [[0.0; 4 * MAX_FIELDS + 6 * MAX_SECOND]; SOME];
                            rows.iter_mut()
                                .zip(some)
                                .for_each(|(row, &idx)| self.give(idx, second, row));
                            for (k, given) in given.chunks_mut(GROUP).take(list.reads).enumerate() {
                                given[n * SOME..][..some.len()]
                                    .iter_mut()
                                    .zip(&rows)
                                    .for_each(|(v, row)| *v = row[k]);
                            }
                        }
                        list.run(given, group.len(), work);
                        for f in 0..nf {
                            for (&idx, r) in group.iter().zip(list.rate(f, given, work)) {
                                slab[place(idx).start + f] = *r;
                            }
                        }
                        group.iter().for_each(|&idx| {
                            self.add_sixth_differences(
                                idx,
                                &mut slab[place(idx)],
                                counts,
                                eps_ko,
                            )
                        });
                    }
                } else {
                    for idx @ [ix, iy, iz] in evolved {
                        let row = &mut slab[place(idx)];
                        let (u, d) = (self.at(ix, iy, iz), self.point_derivs(ix, iy, iz, second));
                        if along.is_empty() {
                            kernel.rhs(u, &d, row);
                        } else {
                            let values = self.along_shift(idx, along);
                            kernel.rhs_along(u, &d, &values[..along.len()], row);
                        }
                        self.add_sixth_differences(idx, row, counts, eps_ko);
                    }
                }
            },
        );
        for c in &self.copies {
            for f in 0..nf {
                rhs[c.point * nf + f] =
                    c.w[0] * rhs[c.src[0] * nf + f] + c.w[1] * rhs[c.src[1] * nf + f];
            }
        }
        if self.boundary == GhBoundary::ConstraintPreserving {
            let params = kernel
                .harmonic()
                .expect("the constraint-preserving edge is for the GH system");
            self.add_edge_conditions(&mut rhs, params);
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
                    let x: [f64; 3] = std::array::from_fn(|a| {
                        (idx[a] as f64 - 0.5 * (self.dims[a] as f64 - 1.0)) * self.h
                    });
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
                        rhs[p * self.nf + f] =
                            -adv - (self.data[p * self.nf + f] - self.flat[f]) / r;
                    }
                }
            }
        }
    }

    /// One RK4 step; `stage(grid, frac)` sets values from outside after each stage (frac of the step: ½, ½, 1, 1),
    /// e.g. a refined box's band from its parent. The excised shell is refilled at the end.
    pub fn step_rk4_with(
        &mut self,
        dt: f64,
        params: &GhParams,
        eps_ko: f64,
        stage: impl FnMut(&mut GhGrid, f64),
    ) {
        self.step_kernel_with(dt, &GhKernel(params), eps_ko, stage);
    }

    /// [`Self::step_rk4_with`] for any [`PointKernel`].
    pub fn step_kernel_with(
        &mut self,
        dt: f64,
        kernel: &dyn PointKernel,
        eps_ko: f64,
        mut stage: impl FnMut(&mut GhGrid, f64),
    ) {
        let one = GhBox {
            grid: self,
            parent: 0,
            older: &mut None,
        };
        execute(
            Plan::one_box(),
            dt,
            &mut GhBoxes {
                levels: vec![vec![one]],
                kernel,
                eps_ko,
                join: Default::default(),
                outer: &mut stage,
            },
        );
    }

    /// One RK4 step.
    pub fn step_rk4(&mut self, dt: f64, params: &GhParams, eps_ko: f64) {
        self.step_rk4_with(dt, params, eps_ko, |_, _| {});
    }

    /// The constraint C_a = H_a + Γ_a at every evolved interior point (NaN elsewhere): 4 values per point. (On a
    /// grid of another kernel the first 24 fields must be the GH ones, as for [`Self::adm_all`] and [`Self::to_z4c`].)
    pub fn constraint_field(&self, params: &GhParams) -> Vec<f64> {
        let [_, ny, nz] = self.dims;
        let ranges = [
            self.interior_axis(0),
            self.interior_axis(1),
            self.interior_axis(2),
        ];
        let mut out = vec![f64::NAN; self.npts() * 4];
        out.par_chunks_mut(ny * nz * 4)
            .enumerate()
            .for_each(|(ix, slab)| {
                if !ranges[0].contains(&ix) {
                    return;
                }
                for iy in ranges[1].clone() {
                    for iz in ranges[2].clone() {
                        let p = self.index(ix, iy, iz);
                        if !self.has_rates(p) {
                            continue;
                        }
                        let d = self.derivs(ix, iy, iz);
                        let c = super::equations::constraint(
                            &self.data[p * self.nf..p * self.nf + self.nf],
                            &d,
                            params,
                        );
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

    /// The first evolved point whose spatial metric has a determinant that is not positive, and how many there are; `None`
    /// if there is none. Excised points do not count: no evolved point reads them.
    pub(crate) fn wrong_determinant(&self) -> Option<(usize, usize)> {
        let wrong = |&(p, u): &(usize, &[f64])| {
            let det = spatial_determinant(u);
            (det.is_nan() || det <= 0.0) && self.active(p)
        };
        self.data
            .par_chunks_exact(self.nf)
            .enumerate()
            .filter(wrong)
            .map(|(p, _)| (p, 1))
            .reduce_with(|a, b| (a.0.min(b.0), a.1 + b.1))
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
                (0..self.npts())
                    .map(|p| c[p] & ACTIVE == 0 && !refilled[p])
                    .collect()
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
            let idx: [usize; 3] = std::array::from_fn(|a| {
                if periodic {
                    (x[a] / h).round() as usize
                } else {
                    (x[a] / h + 0.5 * (self.dims[a] as f64 - 1.0)).round() as usize
                }
            });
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
