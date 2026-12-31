//! Z4c on the grid (research plan, M5b).
//!
//! 22 fields per point (layout of [`crate::spacetime::z4c`]: χ, γ̃, K̂, Ã, Θ, Γ̃, α, β),
//! 4th-order central derivatives, 4th-order upwind advection along β,
//! 6th-order Kreiss–Oliger dissipation, classical RK4. Two boundary modes:
//! periodic (for the standard test problems) or a 3-cell Sommerfeld band
//! (χ, γ̃ → flat values, α → 1 at speed √2, everything else → 0).

pub use crate::spacetime::boundary::OuterEdge;
use crate::mesh::join::JoinOrder;
use crate::mesh::step::{execute, Plan, Z4cBox, Z4cBoxes};
use crate::spacetime::boundary::{coord, d1_axis, sommerfeld_rhs, sommerfeld_rhs_newrad, RadiativeField};
use crate::spacetime::z4c::{
    SYM6,
    from_adm, inverse, sym6, Z4cMatter, Z4cParams, Z4C_FIELDS, Z_ALPHA, Z_BETA,
    Z_AT, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA,
};
use crate::spacetime::matter::MAX_MATTER_FIELDS;
use crate::spacetime::oplist::{Strides, LANES, PART};
use crate::spacetime::weyl;
use crate::spacetime::matter_rates::{seen_by_matter, Point, Slopes, Written};
use crate::spacetime::z4c_rates::{self, Numbers, Options, RowRates, Sources, SOURCES};
use crate::analysis::stencil_points::StencilPoints;
use crate::analysis::sphere::SphereQuadrature;
use rayon::prelude::*;

const BAND: usize = 3;
/// Columns along y that the right-hand side takes at a time.
const COLUMNS: usize = 16;

/// Cells between a box's face and a sphere on which Ψ₄ is taken: the constraint band, two more points for ∂K, and one for the
/// four points of the interpolation. Nearer to the face the interpolation takes in points where
/// [`Z4cGrid::weyl_fields`] is zero.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const PSI4_MARGIN: f64 = 6.0;

/// The same for the ADM mass ([`Z4cGrid::adm_mass`]): the band, and one point for the interpolation.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const ADM_MARGIN: f64 = 4.0;

const F: usize = Z4C_FIELDS;

/// Constraint norms over a whole periodic grid ([`Z4cGrid::periodic_constraints`]).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct PeriodicConstraints {
    pub hamiltonian_linf: f64,
    pub hamiltonian_l2: f64,
    pub momentum_linf: f64,
    pub momentum_l2: f64,
}

/// A matter source from outside the grid for the constraints: `(ix, iy, iz, √γ) → (E, S_i)`.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub type ExternalSource<'a> = dyn Fn(usize, usize, usize, f64) -> (f64, [f64; 3]) + Sync + 'a;

/// Constraint violation inside a sphere ([`Z4cGrid::constraints`]).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct ConstraintReport {
    /// RMS of the Hamiltonian constraint H.
    pub hamiltonian_rms: f64,
    /// RMS of |M| = √(γ^ij M_i M_j).
    pub momentum_rms: f64,
    /// (1/8π)∫√γ φ^i M_i d³x with φ = ∂_φ: the residual of J_K = L_z + S_V + residual.
    pub phi_momentum: f64,
    /// Grid points used.
    pub points: usize,
}

/// Boundary treatment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Z4cBoundary {
    /// The box repeats after n·h along each axis. Its points count from 0 ([`Z4cGrid::coord`]); in a run file it lies about
    /// `[grid] centre`.
    Periodic,
    /// Outgoing waves; the points count from the box's middle.
    Sommerfeld,
}

/// Offset of the electric field E^i when the grid carries Maxwell fields
/// (B^i follows at +3).
pub const Z_E: usize = Z4C_FIELDS;
pub const Z_B: usize = Z4C_FIELDS + 3;

/// A point's ADM data: γ_ij, K_ij (xx, xy, xz, yy, yz, zz), α, β^i.
pub(crate) type AdmPoint = ([f64; 6], [f64; 6], f64, [f64; 3]);

/// n³ grid of Z4c fields, optionally with the electromagnetic field
/// (Einstein–Maxwell: 28 fields per point).
#[derive(Clone)]
pub struct Z4cGrid {
    n: usize,
    /// Points along x, y, z: (n, n, n) except for periodic boxes made by [`Z4cGrid::new_box`].
    dims: [usize; 3],
    h: f64,
    boundary: Z4cBoundary,
    /// A periodic box whose coordinates count from its middle ([`Z4cGrid::set_centred`]).
    centred: bool,
    /// Where the point 0 of the grid's coordinates lies in the run's ([`Z4cGrid::set_origin`]): for matter, which is given the place in the run's.
    origin: [f64; 3],
    /// Fields per point: 22, or 28 with Maxwell.
    stride: usize,
    data: Vec<f64>,
    /// NewRad correction power for the Sommerfeld band (None: plain condition).
    radpower: Option<f64>,
    /// The boundary band is set from outside (a refined level filled from its parent):
    /// its right-hand side is zero instead of the Sommerfeld condition.
    prescribed: bool,
    /// Matter coupled to gravity; its fields follow the Z4c fields at every point.
    matter: Option<std::sync::Arc<dyn crate::spacetime::matter::Matter>>,
    /// Its operations, if they are known: then they are in the list of the spacetime's.
    written: Option<Written>,
    /// Stress-energy from outside, one value per point (point index `(ix·ny + iy)·nz + iz`),
    /// added to that of `matter`: for matter evolved by its own scheme, such as the fluid of
    /// the fluid module (`fluid3d`). None: no extra source (the code path is the one
    /// without it).
    source: Option<std::sync::Arc<Vec<Z4cMatter>>>,
}

impl Z4cGrid {
    pub fn new(n: usize, h: f64, boundary: Z4cBoundary) -> Self {
        assert!(n > 2 * BAND);
        Self { n, dims: [n; 3], h, boundary, centred: false, origin: [0.0; 3], stride: F, data: vec![0.0; n * n * n * F], radpower: None, prescribed: false, matter: None, written: None, source: None }
    }

    /// A periodic box of `dims` = (nx, ny, nz) points with spacing `h`, for problems that vary
    /// along fewer than three axes, such as the standard "Apples with Apples" tests (a channel
    /// of 50ρ × 3 × 3 points). Evolution, initial data and [`Self::periodic_constraints`] work
    /// on such boxes; the measurements on spheres need a cube and refuse them.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn new_box(dims: [usize; 3], h: f64) -> Self {
        assert!(dims.iter().all(|&d| d >= 1));
        let npts = dims[0] * dims[1] * dims[2];
        Self { n: dims[0], dims, h, boundary: Z4cBoundary::Periodic, centred: false, origin: [0.0; 3], stride: F, data: vec![0.0; npts * F], radpower: None, prescribed: false, matter: None, written: None, source: None }
    }

    /// Fields per point: the 22 of Z4c and the matter's.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn fields_per_point(&self) -> usize {
        self.stride
    }

    /// Points along x, y and z.
    pub fn dims(&self) -> [usize; 3] {
        self.dims
    }

    /// The side length of a cubic grid; panics for a non-cubic box, so that code written for
    /// cubes (spheres, outer boundary, GPU) never silently misreads one.
    fn cube(&self) -> usize {
        assert!(self.dims == [self.n; 3], "this operation needs a cubic grid; the grid is {:?}", self.dims);
        self.n
    }

    /// Einstein–Maxwell grid: the Z4c fields plus E^i, B^i at [`Z_E`], [`Z_B`].
    pub fn new_with_maxwell(n: usize, h: f64, boundary: Z4cBoundary) -> Self {
        Self::new_with_matter(n, h, boundary, std::sync::Arc::new(crate::spacetime::matter::Maxwell))
    }

    /// Z4c coupled to `matter`, whose fields follow the 22 Z4c fields at every point.
    pub fn new_with_matter(n: usize, h: f64, boundary: Z4cBoundary, matter: std::sync::Arc<dyn crate::spacetime::matter::Matter>) -> Self {
        assert!(n > 2 * BAND);
        let nm = matter.field_names().len();
        assert!(nm <= MAX_MATTER_FIELDS, "the matter '{}' has {nm} fields, and at most {MAX_MATTER_FIELDS} can be evolved", matter.name());
        let stride = F + nm;
        Self { n, dims: [n; 3], h, boundary, centred: false, origin: [0.0; 3], stride, data: vec![0.0; n * n * n * stride], radpower: None, prescribed: false, written: matter.written(), matter: Some(matter), source: None }
    }

    /// An empty grid of the same size, boundary condition, NewRad power and prescribed band, coupled to `matter`
    /// (none: vacuum); the fields are zero.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn empty_like_with(&self, matter: Option<std::sync::Arc<dyn crate::spacetime::matter::Matter>>) -> Self {
        let mut g = match matter {
            Some(m) => Self::new_with_matter(self.n, self.h, self.boundary, m),
            None => Self::new(self.n, self.h, self.boundary),
        };
        g.radpower = self.radpower;
        g.prescribed = self.prescribed;
        g.centred = self.centred;
        g.origin = self.origin;
        g
    }

    /// A new empty box of `n` points per side and spacing `h` (Sommerfeld boundary) with this grid's matter, for
    /// refinement boxes created during a run (moved, merged or regridded boxes keep the run's matter).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn empty_box(&self, n: usize, h: f64) -> Self {
        match &self.matter {
            Some(m) => Self::new_with_matter(n, h, Z4cBoundary::Sommerfeld, m.clone()),
            None => Self::new(n, h, Z4cBoundary::Sommerfeld),
        }
    }

    /// Whether `o` has the same matter model: the same operations, or of a model that is asked at each point the same name and fields.
    pub(crate) fn same_matter(&self, o: &Self) -> bool {
        let of = |g: &Self| g.matter().map(|m| (m.name().to_string(), m.field_names().to_vec()));
        self.written == o.written && of(self) == of(o)
    }

    /// The matter model, if any.
    pub fn matter(&self) -> Option<&dyn crate::spacetime::matter::Matter> {
        self.matter.as_deref()
    }

    /// Use the NewRad-corrected Sommerfeld condition
    /// ([`crate::spacetime::boundary::sommerfeld_rhs_newrad`]) with the given fall-off
    /// power; None restores the plain condition.
    pub fn set_radpower(&mut self, power: Option<f64>) {
        self.radpower = power;
    }

    /// Hamiltonian and momentum constraints inside |x| ≤ `radius`, from the
    /// physical metric and extrinsic curvature by 4th-order differences:
    /// H = R + K² − K_ij K^ij − 16πρ, M_i = D_j K^j_i − D_i K − 8πS_i (ρ, S_i from the
    /// matter, if any). Also (1/8π)∫√γ φ^i M_i d³x, φ = ∂_φ, the residual term of
    /// J_K = L_z + S_V + residual. Points closer than 4 cells to the edge are skipped.
    pub fn constraints(&self, radius: f64) -> ConstraintReport {
        let (n, h) = (self.cube(), self.h);
        let (mut h2, mut m2, mut phim, mut count) = (0.0, 0.0, 0.0, 0usize);
        self.constraint_sweep([4..n - 4, 4..n - 4, 4..n - 4], None, |x| x[0] * x[0] + x[1] * x[1] + x[2] * x[2] <= radius * radius, |x, ham, mom, mm, sqrtg| {
            h2 += ham * ham;
            m2 += mm;
            phim += sqrtg * (-x[1] * mom[0] + x[0] * mom[1]) * h * h * h / (8.0 * std::f64::consts::PI);
            count += 1;
        });
        let c = count.max(1) as f64;
        ConstraintReport { hamiltonian_rms: (h2 / c).sqrt(), momentum_rms: (m2 / c).sqrt(), phi_momentum: phim, points: count }
    }

    /// [`Self::constraints`] restricted to the shell `r_in` < |x − centre| ≤ `r_out`, e.g. around
    /// a black-hole puncture, where H is infinite by construction. A shell that holds no point gives NaN.
    pub fn constraints_in_shell(&self, centre: [f64; 3], r_in: f64, r_out: f64) -> ConstraintReport {
        self.constraints_in_shell_with(centre, r_in, r_out, None)
    }

    /// [`Self::constraints_in_shell`] with the matter source given from outside the grid (e.g. a fluid
    /// evolved next to it): `source(ix, iy, iz, √γ)` returns the energy density E and momentum density S_i.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn constraints_in_shell_with(&self, centre: [f64; 3], r_in: f64, r_out: f64, source: Option<&ExternalSource<'_>>) -> ConstraintReport {
        let n = self.cube();
        let (mut h2, mut m2, mut count) = (0.0, 0.0, 0usize);
        self.constraint_sweep([4..n - 4, 4..n - 4, 4..n - 4], source, |x| {
            let r2 = (x[0] - centre[0]).powi(2) + (x[1] - centre[1]).powi(2) + (x[2] - centre[2]).powi(2);
            r2 > r_in * r_in && r2 <= r_out * r_out
        }, |_, ham, _, mm, _| {
            h2 += ham * ham;
            m2 += mm;
            count += 1;
        });
        // (a shell without a point: 0/0, not a number, rather than constraints that hold perfectly)
        let c = count as f64;
        ConstraintReport { hamiltonian_rms: (h2 / c).sqrt(), momentum_rms: (m2 / c).sqrt(), phi_momentum: 0.0, points: count }
    }

    /// Hamiltonian and momentum constraints at every point of a periodic grid (a cube or a
    /// box from [`Self::new_box`]), with derivatives wrapping across the identified faces:
    /// the norms the "Apples with Apples" tests report. L2 is the RMS over the points;
    /// |M| = (γ^ij M_i M_j)^½.
    pub fn periodic_constraints(&self) -> PeriodicConstraints {
        assert_eq!(self.boundary, Z4cBoundary::Periodic, "periodic_constraints needs a periodic grid");
        let [nx, ny, nz] = self.dims;
        let (mut hl, mut h2, mut ml, mut m2, mut count) = (0.0f64, 0.0, 0.0f64, 0.0, 0usize);
        self.constraint_sweep([0..nx, 0..ny, 0..nz], None, |_| true, |_, ham, _, mm, _| {
            hl = hl.max(ham.abs());
            h2 += ham * ham;
            ml = ml.max(mm.sqrt());
            m2 += mm;
            count += 1;
        });
        let c = count.max(1) as f64;
        PeriodicConstraints { hamiltonian_linf: hl, hamiltonian_l2: (h2 / c).sqrt(), momentum_linf: ml, momentum_l2: (m2 / c).sqrt() }
    }

    /// H and the covariant M_i at every point of a periodic grid, in point order (with the grid's matter, as
    /// [`Self::periodic_constraints`]): for constraint-solved initial data and the cosmological constraint norms
    /// ([`crate::spacetime::cosmology`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn periodic_constraint_vectors(&self) -> Vec<(f64, [f64; 3])> {
        assert_eq!(self.boundary, Z4cBoundary::Periodic, "periodic_constraint_vectors needs a periodic grid");
        let [nx, ny, nz] = self.dims;
        let mut out = Vec::with_capacity(nx * ny * nz);
        self.constraint_sweep([0..nx, 0..ny, 0..nz], None, |_| true, |_, ham, mom, _, _| out.push((ham, mom)));
        out
    }

    /// The Hamiltonian constraint H and |M| = (γ^ij M_i M_j)^½ at every point (x-major order, as the grid's
    /// points), with the matter source from outside the grid if given (as [`Self::constraints_in_shell_with`]).
    /// NaN within 4 points of a face of a radiative grid, where the stencils would leave the grid; a periodic
    /// grid has values everywhere. For 3D output (`fields` observer).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn constraint_fields(&self, source: Option<&ExternalSource<'_>>) -> (Vec<f64>, Vec<f64>) {
        let [nx, ny, nz] = self.dims;
        let ranges = match self.boundary {
            Z4cBoundary::Periodic => [0..nx, 0..ny, 0..nz],
            Z4cBoundary::Sommerfeld => [4..nx - 4, 4..ny - 4, 4..nz - 4],
        };
        let mut order = Vec::new();
        for ix in ranges[0].clone() {
            for iy in ranges[1].clone() {
                for iz in ranges[2].clone() {
                    order.push((ix * ny + iy) * nz + iz);
                }
            }
        }
        let (mut ham, mut mom) = (vec![f64::NAN; nx * ny * nz], vec![f64::NAN; nx * ny * nz]);
        let mut k = 0;
        self.constraint_sweep(ranges, source, |_| true, |_, h, _, mm, _| {
            ham[order[k]] = h;
            mom[order[k]] = mm.sqrt();
            k += 1;
        });
        (ham, mom)
    }

    /// The indices along each axis where [`Self::weyl_fields`] computes E_ij and B_ij (zero elsewhere).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn weyl_range(&self) -> std::ops::Range<usize> {
        let inner = self.interior();
        inner.start + 2..inner.end - 2
    }

    /// H and M_i at every point of `ranges` whose coordinates pass `keep`, in index order:
    /// `visit(x, H, M_i, γ^ij M_i M_j, √γ)`. Neighbours wrap on a periodic grid.
    fn constraint_sweep(
        &self,
        ranges: [std::ops::Range<usize>; 3],
        source: Option<&ExternalSource<'_>>,
        keep: impl Fn([f64; 3]) -> bool + Sync,
        mut visit: impl FnMut([f64; 3], f64, [f64; 3], f64, f64),
    ) {
        let h = self.h;
        let [nx, ny, nz] = self.dims;
        let periodic = self.boundary == Z4cBoundary::Periodic;
        // physical γ_ij and K_ij everywhere (12 per point)
        let mut gk = vec![0.0; 12 * nx * ny * nz];
        gk.par_chunks_mut(12 * ny * nz).enumerate().for_each(|(ix, slab)| {
            for iy in 0..ny {
                for iz in 0..nz {
                    let (g, _, k, _, _) = self.adm_point(ix, iy, iz);
                    let o = 12 * (iy * nz + iz);
                    slab[o..o + 6].copy_from_slice(&g);
                    slab[o + 6..o + 12].copy_from_slice(&k);
                }
            }
        });
        let wrap = |i: isize, d: usize| if periodic { i.rem_euclid(d as isize) as usize } else { i as usize };
        let at_q = |q: [isize; 3], c: usize| gk[12 * ((wrap(q[0], nx) * ny + wrap(q[1], ny)) * nz + wrap(q[2], nz)) + c];
        let d1 = |ix: usize, iy: usize, iz: usize, a: usize, c: usize| {
            let s = |o: isize| {
                let mut q = [ix as isize, iy as isize, iz as isize];
                q[a] += o;
                at_q(q, c)
            };
            (-s(2) + 8.0 * s(1) - 8.0 * s(-1) + s(-2)) / (12.0 * h)
        };
        let d2 = |ix: usize, iy: usize, iz: usize, a: usize, b: usize, c: usize| {
            if a == b {
                let s = |o: isize| {
                    let mut q = [ix as isize, iy as isize, iz as isize];
                    q[a] += o;
                    at_q(q, c)
                };
                (-s(2) + 16.0 * s(1) - 30.0 * s(0) + 16.0 * s(-1) - s(-2)) / (12.0 * h * h)
            } else {
                let s = |oa: isize, ob: isize| {
                    let mut q = [ix as isize, iy as isize, iz as isize];
                    q[a] += oa;
                    q[b] += ob;
                    at_q(q, c)
                };
                let w = [(-2isize, 1.0), (-1, -8.0), (1, 8.0), (2, -1.0)];
                let mut v = 0.0;
                for (oa, wa) in w {
                    for (ob, wb) in w {
                        v += wa * wb * s(oa, ob);
                    }
                }
                v / (144.0 * h * h)
            }
        };
        let sym = |i: usize, j: usize| [[0, 1, 2], [1, 3, 4], [2, 4, 5]][i][j];
        // every point on its own (in parallel, slab by slab), then visited in index order: the same values and the
        // same order of summation as a plain loop
        let point = |ix: usize, iy: usize, iz: usize| -> Option<([f64; 3], f64, [f64; 3], f64, f64)> {
            let x = [self.coord(ix), self.coord(iy), self.coord(iz)];
            if !keep(x) {
                return None;
            }
            let (g, gi, k, ktr, sqrtg) = self.adm_point(ix, iy, iz);
            let gl = |i: usize, j: usize| g[sym(i, j)];
            let gu = |i: usize, j: usize| gi[sym(i, j)];
            let kl = |i: usize, j: usize| k[sym(i, j)];
            let mut dg = [[0.0; 6]; 3];
            let mut dk = [[0.0; 6]; 3];
            let mut ddg = [[[0.0; 6]; 3]; 3];
            for a in 0..3 {
                for c in 0..6 {
                    dg[a][c] = d1(ix, iy, iz, a, c);
                    dk[a][c] = d1(ix, iy, iz, a, 6 + c);
                    for b in a..3 {
                        let v = d2(ix, iy, iz, a, b, c);
                        ddg[a][b][c] = v;
                        ddg[b][a][c] = v;
                    }
                }
            }
            // Γ_kij (lowered), Γ^k_ij, ∂_l Γ^k_ij
            let mut gl3 = [[[0.0; 3]; 3]; 3];
            let mut dgl3 = [[[[0.0; 3]; 3]; 3]; 3];
            for kk in 0..3 {
                for i in 0..3 {
                    for j in 0..3 {
                        gl3[kk][i][j] = 0.5 * (dg[i][sym(kk, j)] + dg[j][sym(kk, i)] - dg[kk][sym(i, j)]);
                        for l in 0..3 {
                            dgl3[l][kk][i][j] = 0.5 * (ddg[l][i][sym(kk, j)] + ddg[l][j][sym(kk, i)] - ddg[l][kk][sym(i, j)]);
                        }
                    }
                }
            }
            let mut gam = [[[0.0; 3]; 3]; 3];
            let mut dgam = [[[[0.0; 3]; 3]; 3]; 3];
            for kk in 0..3 {
                for i in 0..3 {
                    for j in 0..3 {
                        let mut v = 0.0;
                        for m in 0..3 {
                            v += gu(kk, m) * gl3[m][i][j];
                        }
                        gam[kk][i][j] = v;
                        for l in 0..3 {
                            let mut w = 0.0;
                            for m in 0..3 {
                                // ∂_l γ^km = −γ^ka γ^mb ∂_l γ_ab
                                let mut dgu = 0.0;
                                for a in 0..3 {
                                    for b in 0..3 {
                                        dgu -= gu(kk, a) * gu(m, b) * dg[l][sym(a, b)];
                                    }
                                }
                                w += dgu * gl3[m][i][j] + gu(kk, m) * dgl3[l][m][i][j];
                            }
                            dgam[l][kk][i][j] = w;
                        }
                    }
                }
            }
            // R_ij = ∂_k Γ^k_ij − ∂_j Γ^k_ik + Γ^k_kl Γ^l_ij − Γ^k_jl Γ^l_ik
            let mut rs = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    let mut r = 0.0;
                    for kk in 0..3 {
                        r += dgam[kk][kk][i][j] - dgam[j][kk][i][kk];
                        for l in 0..3 {
                            r += gam[kk][kk][l] * gam[l][i][j] - gam[kk][j][l] * gam[l][i][kk];
                        }
                    }
                    rs += gu(i, j) * r;
                }
            }
            let mut kk2 = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    for a in 0..3 {
                        for b in 0..3 {
                            kk2 += gu(i, a) * gu(j, b) * kl(i, j) * kl(a, b);
                        }
                    }
                }
            }
            let (rho, s_i) = match (source, self.matter.as_deref()) {
                (Some(f), _) => f(ix, iy, iz, sqrtg),
                (None, Some(m)) => {
                    let b = self.base(ix, iy, iz);
                    let u = &self.data[b..b + F];
                    let p = crate::spacetime::matter::MatterPoint {
                        fields: &self.data[b + F..b + self.stride],
                        gamma: g,
                        alpha: u[Z_ALPHA],
                        beta: [u[Z_BETA], u[Z_BETA + 1], u[Z_BETA + 2]],
                        ktr,
                        x: self.place(ix, iy, iz),
                    };
                    let se = match self.written {
                        // the built-in models' stress-energy holds no derivatives
                        Some(w) if !matches!(w, Written::Listed(_)) => w.stress_energy_at(&p),
                        _ => {
                            let near = |f: usize| std::array::from_fn(|a| self.d1(ix, iy, iz, a, f));
                            let slopes = Slopes {
                                dgamma: dg,
                                dalpha: near(Z_ALPHA),
                                dbeta: std::array::from_fn(|a| std::array::from_fn(|i| self.d1(ix, iy, iz, a, Z_BETA + i))),
                            };
                            let first: Vec<[f64; 3]> = (F..self.stride).map(near).collect();
                            let second = |f: usize, c: usize| self.d2(ix, iy, iz, SYM6[c].0, SYM6[c].1, F + f);
                            match self.written {
                                Some(w) => w.sources_and_rates(p.fields, &first, second, &Point { gamma: g, alpha: p.alpha, beta: p.beta, ktr }, &slopes).0,
                                None => m.stress_energy(&p, &crate::spacetime::matter::MatterDerivs { dgamma: slopes.dgamma, dalpha: slopes.dalpha, dbeta: slopes.dbeta, dfields: &first }),
                            }
                        }
                    };
                    (se.rho, se.s_i)
                }
                (None, None) => (0.0, [0.0; 3]),
            };
            let ham = rs + ktr * ktr - kk2 - 16.0 * std::f64::consts::PI * rho;
            // M_i = γ^jk (∂_k K_ji − Γ^m_kj K_mi − Γ^m_ki K_jm) − ∂_i K − 8π S_i
            let mut mom = [0.0; 3];
            for i in 0..3 {
                let mut v = 0.0;
                for j in 0..3 {
                    for kk in 0..3 {
                        let mut t = dk[kk][sym(j, i)];
                        for m in 0..3 {
                            t -= gam[m][kk][j] * kl(m, i) + gam[m][kk][i] * kl(j, m);
                        }
                        v += gu(j, kk) * t;
                    }
                }
                // ∂_i K = ∂_i γ^jk K_jk + γ^jk ∂_i K_jk
                let mut dtr = 0.0;
                for j in 0..3 {
                    for kk in 0..3 {
                        let mut dgu = 0.0;
                        for a in 0..3 {
                            for b in 0..3 {
                                dgu -= gu(j, a) * gu(kk, b) * dg[i][sym(a, b)];
                            }
                        }
                        dtr += dgu * kl(j, kk) + gu(j, kk) * dk[i][sym(j, kk)];
                    }
                }
                mom[i] = v - dtr - 8.0 * std::f64::consts::PI * s_i[i];
            }
            let mut mm = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    mm += gu(i, j) * mom[i] * mom[j];
                }
            }
            let _ = gl;
            Some((x, ham, mom, mm, sqrtg))
        };
        let xs: Vec<usize> = ranges[0].clone().collect();
        for batch in xs.chunks(16) {
            let rows: Vec<Vec<_>> = batch
                .par_iter()
                .map(|&ix| {
                    let mut row = Vec::new();
                    for iy in ranges[1].clone() {
                        for iz in ranges[2].clone() {
                            row.extend(point(ix, iy, iz));
                        }
                    }
                    row
                })
                .collect();
            for (x, ham, mom, mm, sqrtg) in rows.into_iter().flatten() {
                visit(x, ham, mom, mm, sqrtg);
            }
        }
    }

    /// Leave the boundary band of a Sommerfeld grid to be set from outside (its right-hand
    /// side becomes zero), as for a refined level whose band is filled from its parent
    /// ([`crate::mesh::refinement`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn set_prescribed_boundary(&mut self, on: bool) {
        assert_eq!(self.boundary, Z4cBoundary::Sommerfeld, "only a Sommerfeld grid has a band to prescribe");
        self.prescribed = on;
    }

    /// The NewRad power of the outer boundary (None: plain Sommerfeld).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn radpower(&self) -> Option<f64> {
        self.radpower
    }

    /// How the outer faces are treated.
    pub fn boundary(&self) -> Z4cBoundary {
        self.boundary
    }

    /// True for the Maxwell matter, plain or with divergence cleaning (E^i, B^i at [`Z_E`], [`Z_B`]).
    pub fn has_maxwell(&self) -> bool {
        self.matter.as_ref().is_some_and(|m| m.name() == "maxwell" || m.name() == "maxwell-cleaning")
    }

    /// Set the electromagnetic field everywhere from `em(x) = (E^i, B^i)`.
    pub fn fill_em(&mut self, em: impl Fn([f64; 3]) -> ([f64; 3], [f64; 3]) + Sync) {
        assert!(self.has_maxwell());
        let (n, st) = (self.cube(), self.stride);
        let pts: Vec<f64> = (0..n).map(|i| self.coord(i)).collect();
        self.data.par_chunks_mut(st).enumerate().for_each(|(p, row)| {
            let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
            let (e, b) = em([pts[ix], pts[iy], pts[iz]]);
            row[Z_E..Z_E + 3].copy_from_slice(&e);
            row[Z_B..Z_B + 3].copy_from_slice(&b);
        });
    }

    /// Set the matter's fields everywhere: `fill` gets each point (from the middle of the grid) and the fields there.
    pub fn fill_matter(&mut self, fill: impl Fn([f64; 3], &mut [f64]) + Sync) {
        let (n, st) = (self.cube(), self.stride);
        let pts: Vec<f64> = (0..n).map(|i| self.coord(i)).collect();
        self.data.par_chunks_mut(st).enumerate().for_each(|(p, row)| fill([pts[p / (n * n)], pts[(p / n) % n], pts[p % n]], &mut row[F..]));
    }

    /// Points per side of a cubic grid (for a box: along x; see [`Self::dims`]).
    pub fn n(&self) -> usize { self.n }
    pub fn h(&self) -> f64 { self.h }
    pub fn raw(&self) -> &[f64] { &self.data }
    /// The largest lapse on the grid (values that are not finite do not count).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn largest_lapse(&self) -> f64 {
        let fields = self.data.len() / self.dims().iter().product::<usize>();
        self.data.iter().skip(Z_ALPHA).step_by(fields).filter(|a| a.is_finite()).fold(f64::NEG_INFINITY, |m, a| m.max(*a))
    }
    /// The points at which the floor of χ acts ([`crate::spacetime::chi_floor`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn chi_floor(&self) -> crate::spacetime::chi_floor::FloorCount {
        let fields = self.data.len() / self.dims().iter().product::<usize>();
        crate::spacetime::chi_floor::FloorCount::of(self.data.iter().skip(Z_CHI).step_by(fields).copied())
    }

    /// [`Self::chi_floor`] for another floor than [`crate::spacetime::z4c::CHI_FLOOR`].
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn chi_floor_of(&self, floor: f64) -> crate::spacetime::chi_floor::FloorCount {
        crate::spacetime::chi_floor::FloorCount::below(floor, self.data.iter().skip(Z_CHI).step_by(self.stride).copied())
    }
    pub fn raw_mut(&mut self) -> &mut [f64] { &mut self.data }

    /// Coordinate of index i: grid-centred, or on a periodic grid x = i·h (period n·h) unless it is centred too
    /// ([`Self::set_centred`]).
    pub fn coord(&self, i: usize) -> f64 {
        match self.boundary {
            Z4cBoundary::Periodic if !self.centred => i as f64 * self.h,
            _ => coord(i, self.n, self.h),
        }
    }

    /// Count the coordinates of a periodic cube from its middle, as those of a radiative grid: what a box on a
    /// refinement tree needs, whose `origin` is its middle (initial data, tracking, spheres).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn set_centred(&mut self) {
        self.cube();
        self.centred = true;
    }

    pub fn point(&self, ix: usize, iy: usize, iz: usize) -> [f64; 3] {
        [self.coord(ix), self.coord(iy), self.coord(iz)]
    }

    /// Of a box on a refinement tree: its centre in the coordinates of the run. The tree sets it wherever it places a box. The grid's own
    /// coordinates ([`Self::point`]) stay as they are.
    pub(crate) fn set_origin(&mut self, origin: [f64; 3]) {
        self.origin = origin;
    }

    /// A point in the coordinates of the run.
    fn place(&self, ix: usize, iy: usize, iz: usize) -> [f64; 3] {
        let x = self.point(ix, iy, iz);
        std::array::from_fn(|a| x[a] + self.origin[a])
    }

    #[inline]
    fn base(&self, ix: usize, iy: usize, iz: usize) -> usize {
        ((ix * self.dims[1] + iy) * self.dims[2] + iz) * self.stride
    }

    pub fn get(&self, ix: usize, iy: usize, iz: usize, f: usize) -> f64 {
        self.data[self.base(ix, iy, iz) + f]
    }

    /// Initialise from ADM data `adm(x) = (γ_ij, K_ij, α, β^i)` with Θ = 0;
    /// Γ̃^i = −∂_j γ̃^ij by 4th-order differences at every point: one-sided ones on
    /// the outer two layers of a Sommerfeld grid, whose values the right-hand side
    /// of the last interior points reads.
    pub fn fill_from_adm(&mut self, adm: impl Fn([f64; 3]) -> AdmPoint + Sync) {
        let Ok(()) = self.fill_points(|x, _| Ok::<_, std::convert::Infallible>(adm(x)));
    }

    /// [`Self::fill_from_adm`] from data that may fail and that also set the matter's fields, which they get as they are. The error is that of the
    /// first point, in the order of the grid's data.
    pub(crate) fn fill_points<E: Send>(&mut self, at: impl Fn([f64; 3], &mut [f64]) -> Result<AdmPoint, E> + Sync) -> Result<(), E> {
        let [nx, ny, nz] = self.dims;
        let pts: Vec<f64> = (0..nx.max(ny).max(nz)).map(|i| self.coord(i)).collect();
        let st = self.stride;
        let set = |(p, row): (usize, &mut [f64])| {
            let (ix, iy, iz) = (p / (ny * nz), (p / nz) % ny, p % nz);
            let (g, k, alpha, beta) = at([pts[ix], pts[iy], pts[iz]], &mut row[F..])?;
            let z = from_adm(&g, &k);
            row[Z_CHI] = z.chi;
            row[Z_GT..Z_GT + 6].copy_from_slice(&z.gamma_t);
            row[Z_KHAT] = z.k_hat;
            row[crate::spacetime::z4c::Z_AT..crate::spacetime::z4c::Z_AT + 6].copy_from_slice(&z.a_t);
            row[Z_THETA] = 0.0;
            row[Z_GAM..Z_GAM + 3].fill(0.0);
            row[Z_ALPHA] = alpha;
            row[Z_BETA..Z_BETA + 3].copy_from_slice(&beta);
            Ok(())
        };
        if let Some(e) = self.data.par_chunks_mut(st).enumerate().filter_map(|c| set(c).err()).find_first(|_| true) {
            return Err(e);
        }
        let inv: Vec<[f64; 6]> = (0..nx * ny * nz)
            .map(|p| {
                let mut g = [0.0; 6];
                g.copy_from_slice(&self.data[p * st + Z_GT..p * st + Z_GT + 6]);
                inverse(&g)
            })
            .collect();
        let centred: [_; 3] = std::array::from_fn(|a| self.deriv_range(a));
        for ix in 0..nx {
            for iy in 0..ny {
                for iz in 0..nz {
                    let here = [ix, iy, iz];
                    let mut gam = [0.0; 3];
                    for i in 0..3 {
                        for j in 0..3 {
                            if centred[j].contains(&here[j]) {
                                let at = |k: isize| {
                                    let (x, y, z) = self.shifted(ix, iy, iz, j, k);
                                    inv[(x * ny + y) * nz + z][sym6(i, j)]
                                };
                                gam[i] -= (-at(2) + 8.0 * at(1) - 8.0 * at(-1) + at(-2)) / (12.0 * self.h);
                            } else {
                                let along = |m: usize| {
                                    let mut q = here;
                                    q[j] = m;
                                    inv[(q[0] * ny + q[1]) * nz + q[2]][sym6(i, j)]
                                };
                                gam[i] -= d1_axis(along, here[j], self.dims[j], self.h);
                            }
                        }
                    }
                    let b = self.base(ix, iy, iz);
                    self.data[b + Z_GAM..b + Z_GAM + 3].copy_from_slice(&gam);
                }
            }
        }
        Ok(())
    }

    /// Indices where 4th-order central derivatives exist.
    fn deriv_range(&self, axis: usize) -> std::ops::Range<usize> {
        match self.boundary {
            Z4cBoundary::Periodic => 0..self.dims[axis],
            Z4cBoundary::Sommerfeld => 2..self.n - 2,
        }
    }

    /// Evolved (non-boundary) indices.
    fn interior(&self) -> std::ops::Range<usize> {
        match self.boundary {
            Z4cBoundary::Periodic => 0..self.cube(),
            Z4cBoundary::Sommerfeld => BAND..self.n - BAND,
        }
    }

    /// Evolved indices along one axis (a box is periodic, so all of them).
    fn interior_axis(&self, axis: usize) -> std::ops::Range<usize> {
        match self.boundary {
            Z4cBoundary::Periodic => 0..self.dims[axis],
            Z4cBoundary::Sommerfeld => BAND..self.n - BAND,
        }
    }

    #[inline]
    fn shifted(&self, ix: usize, iy: usize, iz: usize, axis: usize, k: isize) -> (usize, usize, usize) {
        let w = |i: usize| match self.boundary {
            Z4cBoundary::Periodic => (i as isize + k).rem_euclid(self.dims[axis] as isize) as usize,
            Z4cBoundary::Sommerfeld => (i as isize + k) as usize,
        };
        match axis {
            0 => (w(ix), iy, iz),
            1 => (ix, w(iy), iz),
            _ => (ix, iy, w(iz)),
        }
    }

    /// Distance in `data` between neighbours along `axis`.
    #[inline]
    fn axis_stride(&self, axis: usize) -> usize {
        match axis {
            0 => self.dims[1] * self.dims[2] * self.stride,
            1 => self.dims[2] * self.stride,
            _ => self.stride,
        }
    }

    #[inline]
    fn at(&self, ix: usize, iy: usize, iz: usize, axis: usize, k: isize, f: usize) -> f64 {
        if self.boundary == Z4cBoundary::Sommerfeld {
            // Interior stencils never leave the grid: a plain offset.
            let i = self.base(ix, iy, iz) as isize + k * self.axis_stride(axis) as isize;
            return self.data[i as usize + f];
        }
        let (x, y, z) = self.shifted(ix, iy, iz, axis, k);
        self.data[self.base(x, y, z) + f]
    }

    #[inline]
    fn d1(&self, ix: usize, iy: usize, iz: usize, a: usize, f: usize) -> f64 {
        z4c_rates::d1(|k| self.at(ix, iy, iz, a, k, f), self.h)
    }

    /// ∂_a∂_b u_f (4th order; mixed derivatives as products of 1D stencils).
    fn d2(&self, ix: usize, iy: usize, iz: usize, a: usize, b: usize, f: usize) -> f64 {
        if a == b {
            return z4c_rates::d2(|k| self.at(ix, iy, iz, a, k, f), self.h);
        }
        if self.boundary == Z4cBoundary::Sommerfeld {
            // interior stencils never leave the grid: plain offsets
            let here = (self.base(ix, iy, iz) + f) as isize;
            let (sa, sb) = (self.axis_stride(a) as isize, self.axis_stride(b) as isize);
            return z4c_rates::d2_mixed(|i, j| self.data[(here + i * sa + j * sb) as usize], self.h);
        }
        z4c_rates::d2_mixed(
            |i, j| {
                let (x, y, z) = self.shifted(ix, iy, iz, a, i);
                self.at(x, y, z, b, j, f)
            },
            self.h,
        )
    }

    /// The right-hand side of the evolution (point-major, like the data);
    /// public as the reference for the GPU port.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn rhs(&self, params: &Z4cParams, eps_ko: f64) -> Vec<f64> {
        self.rhs_with_floor(params, eps_ko, None)
    }

    /// [`Self::rhs`] with χ taken no smaller than `chi_floor`, in the spacetime's equations and in the metric the matter is given. `None`:
    /// [`crate::spacetime::z4c::CHI_FLOOR`].
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn rhs_with_floor(&self, params: &Z4cParams, eps_ko: f64, chi_floor: Option<f64>) -> Vec<f64> {
        let st = self.stride;
        let [_, ny, nz] = self.dims;
        let active = [self.interior_axis(0), self.interior_axis(1), self.interior_axis(2)];
        // a matter model whose operations are known is in the list, another one is asked at each point
        let written = self.written;
        let asked = self.matter.as_deref().filter(|_| written.is_none());
        let options = Options::new(params, eps_ko, asked.is_some() || self.source.is_some(), st - F, written);
        let floor = chi_floor.unwrap_or(crate::spacetime::z4c::CHI_FLOOR);
        let numbers = Numbers {
            h: self.h,
            eps_ko,
            ko_shift_weight: params.ko_shift_weight,
            chi_floor: floor,
            kappa1: params.damping.kappa1,
            kappa2: params.damping.kappa2,
            eta: params.eta_or_default(),
        };
        // The points are taken in tiles, columns along z: a tile's fields, with the points its stencils reach, are copied to an array
        // that holds the values of each field along z side by side. Few planes make small tiles (which copy more), so that every thread has some.
        let planes = (active[0].len() / (2 * rayon::current_num_threads())).clamp(2, 8);
        let row = nz + 2 * BAND + PART;
        let strides = Strides { field: row as isize, y: (row * st) as isize, x: (row * st * (COLUMNS + 2 * BAND)) as isize };
        let rates = RowRates::new(options, &numbers, strides);
        let mut rhs = vec![0.0; self.data.len()];
        rhs.par_chunks_mut(planes * ny * nz * st).enumerate().for_each_init(
            || (vec![0.0; strides.x as usize * (planes + 2 * BAND)], rates.prepare()),
            |(tile, work), (chunk, out)| {
                let x0 = planes * chunk;
                let xs = x0.max(active[0].start)..(x0 + planes).min(active[0].end);
                for y0 in active[1].clone().step_by(COLUMNS) {
                    let ys = y0..(y0 + COLUMNS).min(active[1].end);
                    if xs.is_empty() || ys.is_empty() {
                        continue;
                    }
                    // where the tile keeps point (0, 0, 0) of its columns
                    let column = |ix: usize, iy: usize| (ix + BAND - xs.start) * strides.x as usize + (iy + BAND - ys.start) * strides.y as usize;
                    self.copy_columns(&xs, &ys, tile, strides);
                    for (ix, iy) in xs.clone().flat_map(|ix| ys.clone().map(move |iy| (ix, iy))) {
                        let out = &mut out[((ix - x0) * ny + iy) * nz * st..][..nz * st];
                        for z0 in active[2].clone().step_by(LANES) {
                            let count = LANES.min(active[2].end - z0);
                            let mut given = [[0.0; LANES]; SOURCES + MAX_MATTER_FIELDS];
                            if options.has_inputs() {
                                for i in 0..count {
                                    let own = &mut out[(z0 + i) * st + F..(z0 + i + 1) * st];
                                    let matter = self.matter_at(asked, ix, iy, z0 + i, floor, own);
                                    for (g, v) in given.iter_mut().zip(Sources::numbers(&matter).iter().chain(own.iter())) {
                                        g[i] = *v;
                                    }
                                }
                            }
                            let point = column(ix, iy) + BAND + z0;
                            rates.run(tile, point, count, work, |k, i| given[k][i]);
                            for f in 0..st {
                                let rate = rates.rate(f, tile, point, work);
                                for (out, r) in out[z0 * st..].chunks_exact_mut(st).zip(&rate[..count]) {
                                    out[f] = *r;
                                }
                            }
                        }
                    }
                }
            },
        );
        if self.boundary == Z4cBoundary::Sommerfeld && !self.prescribed {
            let fields: Vec<RadiativeField> = (0..st)
                .map(|f| {
                    let (flat, speed) = if f >= F {
                        self.matter.as_ref().map_or((0.0, 1.0), |m| m.radiative(f - F))
                    } else {
                        let flat = if f == Z_CHI || f == Z_ALPHA { 1.0 } else if (Z_GT..Z_GT + 6).contains(&f) && [0, 3, 5].contains(&(f - Z_GT)) { 1.0 } else { 0.0 };
                        let speed = if f == Z_ALPHA { std::f64::consts::SQRT_2 } else { 1.0 };
                        (flat, speed)
                    };
                    RadiativeField { offset: f, asymptotic: flat, speed }
                })
                .collect();
            match self.radpower {
                Some(p) => sommerfeld_rhs_newrad(&self.data, &mut rhs, self.n, self.h, st, BAND, &fields, p),
                None => sommerfeld_rhs(&self.data, &mut rhs, self.n, self.h, st, BAND, &fields),
            }
        }
        rhs
    }

    /// The columns `xs` × `ys` with [`BAND`] more on every side, to `tile`: its rows hold one field along z, from the point BAND before the
    /// first to the BAND after the last. In a periodic box what lies beyond an end is what stands at the other.
    fn copy_columns(&self, xs: &std::ops::Range<usize>, ys: &std::ops::Range<usize>, tile: &mut [f64], strides: Strides) {
        let (st, [nx, ny, nz], row) = (self.stride, self.dims, strides.field as usize);
        let wrap = |i: usize, n: usize| (i as isize - BAND as isize).rem_euclid(n as isize) as usize;
        for tx in 0..xs.len() + 2 * BAND {
            for ty in 0..ys.len() + 2 * BAND {
                let from = &self.data[self.base(wrap(xs.start + tx, nx), wrap(ys.start + ty, ny), 0)..][..nz * st];
                let to = &mut tile[tx * strides.x as usize + ty * strides.y as usize..][..row * st];
                for (f, to) in to.chunks_exact_mut(row).enumerate() {
                    for (to, from) in to[BAND..BAND + nz].iter_mut().zip(from.chunks_exact(st)) {
                        *to = from[f];
                    }
                    if self.boundary == Z4cBoundary::Periodic {
                        for i in (0..BAND).chain(BAND + nz..nz + 2 * BAND) {
                            to[i] = to[BAND + wrap(i, nz)];
                        }
                    }
                }
            }
        }
    }

    /// What `matter` sources at a point, with the source from outside; `out` gets the rates of its own fields, without the
    /// dissipation. The metric it sees takes χ no smaller than `chi_floor`.
    fn matter_at(&self, model: Option<&dyn crate::spacetime::matter::Matter>, ix: usize, iy: usize, iz: usize, chi_floor: f64, out: &mut [f64]) -> Z4cMatter {
        use crate::spacetime::matter::{MatterDerivs, MatterPoint};
        let mut matter = Z4cMatter::default();
        if let Some(m) = model {
            let (b, st) = (self.base(ix, iy, iz), self.stride);
            let u = &self.data[b..b + F];
            let chi = at_least(u[Z_CHI], chi_floor);
            let d = |k: usize, f: usize| self.d1(ix, iy, iz, k, f);
            let mut dfields = [[0.0; 3]; MAX_MATTER_FIELDS];
            for (f, df) in dfields.iter_mut().take(st - F).enumerate() {
                *df = std::array::from_fn(|k| d(k, F + f));
            }
            let (point, near) = seen_by_matter(|f| u[f], d, chi);
            let md = MatterDerivs { dgamma: near.dgamma, dalpha: near.dalpha, dbeta: near.dbeta, dfields: &dfields[..st - F] };
            let p = MatterPoint {
                fields: &self.data[b + F..b + st],
                gamma: point.gamma,
                alpha: point.alpha,
                beta: point.beta,
                ktr: point.ktr,
                x: self.place(ix, iy, iz),
            };
            matter = m.stress_energy(&p, &md);
            m.rhs(&p, &md, out);
        }
        if let Some(src) = self.source.as_deref() {
            let e = &src[self.base(ix, iy, iz) / self.stride];
            matter.rho += e.rho;
            matter.s += e.s;
            for i in 0..3 {
                matter.s_i[i] += e.s_i[i];
            }
            for c in 0..6 {
                matter.s_ij[c] += e.s_ij[c];
            }
        }
        matter
    }

    /// Electric and magnetic Weyl parts E_ij, B_ij ([`weyl::weyl_eb`],
    /// vacuum form) at every interior point: 12 values per point (E then B,
    /// each xx, xy, xz, yy, yz, zz), zero within two cells of the interior's
    /// edge, where ∂K would need points outside it.
    pub fn weyl_fields(&self) -> Vec<f64> {
        self.weyl_on(&StencilPoints::cube(self.cube(), self.weyl_range()))
    }

    /// [`Self::weyl_fields`] at `points`; the others are not to be read.
    pub(crate) fn weyl_on(&self, points: &StencilPoints) -> Vec<f64> {
        weyl::of_cube(&self.data, self.stride, self.h, points, self.weyl_range())
    }

    /// The grid points that the interpolation to `spheres` reads.
    pub(crate) fn stencil_points(&self, spheres: &[SphereQuadrature]) -> StencilPoints {
        StencilPoints::places(spheres.iter().flat_map(|s| s.nodes.iter().map(|q| q.x)), self.cube(), self.h).expect("sphere outside the grid")
    }

    /// Where the metric lies in [`Self::raw`], for `analysis::psi4::sample_psi4`.
    pub fn metric_fields(&self) -> weyl::MetricFields<'_> {
        weyl::MetricFields::point_major(&self.data, self.stride)
    }

    /// The physical metric γ_ij = γ̃_ij/χ at a point.
    pub fn physical_metric_at(&self, ix: usize, iy: usize, iz: usize) -> [f64; 6] {
        weyl::physical_metric(&std::array::from_fn(|c| self.get(ix, iy, iz, c)))
    }

    /// E_ij and B_ij at one point of [`Self::weyl_range`] (in each direction), the same values, computationally
    /// equivalent (identical to the last bit), as [`Self::weyl_fields`] there, without computing the whole box: for
    /// output on a plane or a thinned grid.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn weyl_at(&self, ix: usize, iy: usize, iz: usize) -> ([f64; 6], [f64; 6]) {
        let near = |o: [isize; 3]| {
            &self.data[self.base(ix.wrapping_add_signed(o[0]), iy.wrapping_add_signed(o[1]), iz.wrapping_add_signed(o[2]))..][..F]
        };
        // K_ij at the points along each axis whose differences are taken
        const R: isize = weyl::REACH as isize;
        let k_ij: [[[f64; 6]; 2 * weyl::REACH + 1]; 3] = std::array::from_fn(|a| {
            std::array::from_fn(|i| {
                let u = near(std::array::from_fn(|b| if a == b { i as isize - R } else { 0 }));
                weyl::k_physical(|f| u[f])
            })
        });
        let at = |f: usize, o: [isize; 3]| match weyl::EVOLVED.get(f) {
            Some(&e) => near(o)[e],
            None => {
                let a = o.iter().position(|&k| k != 0).unwrap_or(0);
                k_ij[a][(o[a] + R) as usize][f - weyl::EVOLVED.len()]
            }
        };
        let v = weyl::e_and_b(at, self.h);
        (std::array::from_fn(|c| v[c]), std::array::from_fn(|c| v[6 + c]))
    }

    /// ADM mass from the surface integral on a coordinate sphere of radius
    /// `radius` (Cartesian, asymptotically flat coordinates):
    /// M = (1/16π) ∮ (∂_jγ_ij − ∂_iγ_jj) n^i dS, with ∂γ from 4th-order
    /// differences of γ = γ̃/χ, interpolated to `n_theta` Gauss–Legendre rings.
    /// It is exact only as R → ∞; at finite R the error is O(M/R).
    /// The sphere must lie [`ADM_MARGIN`] cells inside the grid.
    pub fn adm_mass(&self, radius: f64, n_theta: usize) -> f64 {
        let flux = self.flux_through(radius, n_theta, |dg| {
            std::array::from_fn(|i| {
                let mut s = 0.0;
                for j in 0..3 {
                    s += dg[j][sym6(i, j)] - dg[i][sym6(j, j)];
                }
                s
            })
        });
        flux * radius * radius / (16.0 * std::f64::consts::PI)
    }

    /// ∮ v_i n^i dΩ on the sphere of radius `radius` with `n_theta` rings, v from the derivatives ∂_kγ_ij (`[k][ij]`) of the physical metric.
    fn flux_through(&self, radius: f64, n_theta: usize, v: impl Fn(&[[f64; 6]; 3]) -> [f64; 3] + Sync) -> f64 {
        let sphere = [SphereQuadrature::new(radius, n_theta)];
        let v = self.stencil_points(&sphere).values(self.interior(), |ix, iy, iz| {
            let b = self.base(ix, iy, iz);
            let chi = self.data[b + Z_CHI];
            // ∂_kγ_ij = ∂_kγ̃_ij/χ − γ̃_ij ∂_kχ/χ²
            v(&std::array::from_fn(|k| {
                let dchi = self.d1(ix, iy, iz, k, Z_CHI);
                std::array::from_fn(|c| self.d1(ix, iy, iz, k, Z_GT + c) / chi - self.data[b + Z_GT + c] * dchi / (chi * chi))
            }))
        });
        let mut sum = 0.0;
        for q in &sphere[0].nodes {
            let mut flux = 0.0;
            for i in 0..3 {
                let vi = crate::analysis::sphere::interpolate(&v, self.cube(), self.h, 3, i, q.x).expect("sphere outside the grid");
                flux += vi * q.x[i] / radius;
            }
            sum += q.weight * flux;
        }
        sum
    }

    /// ADM angular momentum about the z axis from the surface integral
    /// J_z = (1/8π) ∮ (K_ij − K γ_ij) φ^i n^j dS, φ = (−y, x, 0), on a
    /// coordinate sphere of radius `radius` (`n_theta` Gauss–Legendre rings).
    pub fn adm_angular_momentum_z(&self, radius: f64, n_theta: usize) -> f64 {
        self.moment_z(radius, n_theta, |[ix, iy, iz], x, r| {
            let u = &self.data[self.base(ix, iy, iz)..][..F];
            let chi = u[Z_CHI];
            let ktr = u[Z_KHAT] + 2.0 * u[Z_THETA];
            let phi = [-x[1], x[0], 0.0];
            let mut s = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    let c = sym6(i, j);
                    let gamma = u[Z_GT + c] / chi;
                    let k = u[Z_AT + c] / chi + gamma * ktr / 3.0;
                    s += (k - ktr * gamma) * phi[i] * x[j] / r;
                }
            }
            s
        })
    }

    /// (1/8π) ∮ f dS on the sphere of radius `radius` with `n_theta` rings; `f(point, x, |x|)` at grid points off the centre.
    fn moment_z(&self, radius: f64, n_theta: usize, f: impl Fn([usize; 3], [f64; 3], f64) -> f64 + Sync) -> f64 {
        let sphere = [SphereQuadrature::new(radius, n_theta)];
        let f = self.stencil_points(&sphere).values(0..self.cube(), |ix, iy, iz| {
            let x = [self.coord(ix), self.coord(iy), self.coord(iz)];
            let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            [if r == 0.0 { 0.0 } else { f([ix, iy, iz], x, r) }]
        });
        let integral = sphere[0].integrate_field(&f, self.cube(), self.h, 1, 0).expect("sphere outside the grid");
        integral * radius * radius / (8.0 * std::f64::consts::PI)
    }

    /// Physical γ_ij, γ^ij, K_ij (lower), K and √γ at one point.
    /// Lapse, its gradient, shift and its gradient (`dbeta[j][i]` = ∂_j β^i) at an interior grid
    /// point, by 4th-order differences (e.g. for the source terms of a fluid).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn gauge_with_derivatives(&self, ix: usize, iy: usize, iz: usize) -> (f64, [f64; 3], [f64; 3], [[f64; 3]; 3]) {
        let alpha = self.get(ix, iy, iz, Z_ALPHA);
        let beta = [self.get(ix, iy, iz, Z_BETA), self.get(ix, iy, iz, Z_BETA + 1), self.get(ix, iy, iz, Z_BETA + 2)];
        let dalpha = std::array::from_fn(|a| self.d1(ix, iy, iz, a, Z_ALPHA));
        let dbeta = std::array::from_fn(|j| std::array::from_fn(|i| self.d1(ix, iy, iz, j, Z_BETA + i)));
        (alpha, dalpha, beta, dbeta)
    }

    /// Physical γ_ij, K_ij, lapse and shift at any grid point (no derivatives, so also on the outer layers):
    /// for the cell-centred fluid of refined runs, whose metric is averaged from the cell's corners.
    /// χ is taken no smaller than [`crate::spacetime::z4c::CHI_FLOOR`] ([`floored_chi`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn adm_gauge_at(&self, ix: usize, iy: usize, iz: usize) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
        let (g, _, k, _, _) = self.adm_point_with(ix, iy, iz, floored_chi);
        let beta = [self.get(ix, iy, iz, Z_BETA), self.get(ix, iy, iz, Z_BETA + 1), self.get(ix, iy, iz, Z_BETA + 2)];
        (g, k, self.get(ix, iy, iz, Z_ALPHA), beta)
    }

    /// Set (or clear) the stress-energy added from outside, one value per point (see the field
    /// `source`).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn set_source(&mut self, source: Option<std::sync::Arc<Vec<Z4cMatter>>>) {
        if let Some(s) = &source {
            assert_eq!(s.len(), self.dims.iter().product::<usize>(), "one source value per point");
        }
        self.source = source;
    }

    /// Physical γ_ij, K_ij and ∂_k γ_ij (4th-order differences of γ = γ̃/χ) at an interior
    /// grid point of a cubic grid, e.g. for horizon finding ([`crate::analysis::horizon`]).
    /// χ is taken no smaller than [`crate::spacetime::z4c::CHI_FLOOR`] ([`floored_chi`]), as in the right-hand side.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn adm_with_derivatives(&self, ix: usize, iy: usize, iz: usize) -> ([f64; 6], [f64; 6], [[f64; 6]; 3]) {
        let (g, _, k, _, _) = self.adm_point_with(ix, iy, iz, floored_chi);
        let chi = floored_chi(self.get(ix, iy, iz, Z_CHI));
        let mut dg = [[0.0; 6]; 3];
        for (a, row) in dg.iter_mut().enumerate() {
            let dchi = self.d1(ix, iy, iz, a, Z_CHI);
            for (c, v) in row.iter_mut().enumerate() {
                *v = self.d1(ix, iy, iz, a, Z_GT + c) / chi - self.get(ix, iy, iz, Z_GT + c) * dchi / (chi * chi);
            }
        }
        (g, k, dg)
    }

    /// Second derivatives ∂_a∂_b γ_ij of the physical metric γ = γ̃/χ (4th-order differences of γ̃ and χ,
    /// combined by the product rule) at an interior grid point of a cubic grid, indexed [a][b][ij]; for the
    /// 3-Ricci tensor on horizons ([`crate::analysis::horizon::horizon_akv`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn adm_second_derivatives(&self, ix: usize, iy: usize, iz: usize) -> [[[f64; 6]; 3]; 3] {
        let chi = floored_chi(self.get(ix, iy, iz, Z_CHI));
        let dchi: [f64; 3] = std::array::from_fn(|a| self.d1(ix, iy, iz, a, Z_CHI));
        let mut out = [[[0.0; 6]; 3]; 3];
        for a in 0..3 {
            for b in a..3 {
                let ddchi = self.d2(ix, iy, iz, a, b, Z_CHI);
                for c in 0..6 {
                    let gt = self.get(ix, iy, iz, Z_GT + c);
                    let (da, db) = (self.d1(ix, iy, iz, a, Z_GT + c), self.d1(ix, iy, iz, b, Z_GT + c));
                    let v = self.d2(ix, iy, iz, a, b, Z_GT + c) / chi - (da * dchi[b] + db * dchi[a]) / (chi * chi) - gt * ddchi / (chi * chi)
                        + 2.0 * gt * dchi[a] * dchi[b] / (chi * chi * chi);
                    out[a][b][c] = v;
                    out[b][a][c] = v;
                }
            }
        }
        out
    }

    fn adm_point(&self, ix: usize, iy: usize, iz: usize) -> ([f64; 6], [f64; 6], [f64; 6], f64, f64) {
        self.adm_point_with(ix, iy, iz, |c| self.chi_of_observers(c))
    }

    /// χ as the written numbers divide by it: [`floored_chi`], but as it is in a periodic box, a universe's χ falling below that with the expansion.
    fn chi_of_observers(&self, chi: f64) -> f64 {
        if self.boundary == Z4cBoundary::Periodic { chi } else { floored_chi(chi) }
    }

    /// [`Self::adm_point`] with χ taken as `chi(χ)`.
    fn adm_point_with(&self, ix: usize, iy: usize, iz: usize, chi: impl Fn(f64) -> f64) -> ([f64; 6], [f64; 6], [f64; 6], f64, f64) {
        let u = &self.data[self.base(ix, iy, iz)..self.base(ix, iy, iz) + F];
        let chi = chi(u[Z_CHI]);
        let ktr = u[Z_KHAT] + 2.0 * u[Z_THETA];
        let gamma: [f64; 6] = std::array::from_fn(|c| u[Z_GT + c] / chi);
        let k: [f64; 6] = std::array::from_fn(|c| u[Z_AT + c] / chi + gamma[c] * ktr / 3.0);
        let ginv = crate::spacetime::z4c::inverse(&gamma);
        (gamma, ginv, k, ktr, crate::spacetime::z4c::det(&gamma).sqrt())
    }

    /// Komar angular momentum about z on the coordinate sphere `radius`:
    /// J_K = (1/8π) ∮ K_ij φ^i s^j dA, with s the unit normal and dA the area
    /// element of the curved 3-metric, φ = (−y, x, 0) tangent to the slice. On a
    /// coordinate sphere s^j dA = √γ γ^jk n_k dA_flat (n the flat unit normal),
    /// so the integrand is √γ K_i^k φ^i n_k; the trace term of the ADM form
    /// drops out because φ^i n_i = 0. With an exact axial Killing vector J_K
    /// would equal the matter angular momentum inside the sphere;
    /// without one, J_K − L_z(r) is
    /// [`Self::killing_defect_storage`] up to the momentum-constraint residual.
    /// Differs from [`Self::adm_angular_momentum_z`] (flat measure, flat normal,
    /// trace term) at second order in ε, the order of that term itself.
    pub fn komar_angular_momentum_z(&self, radius: f64, n_theta: usize) -> f64 {
        let shell = 4.0 * self.h;
        self.moment_z(radius, n_theta, |[ix, iy, iz], x, r| {
            // (only on a periodic grid, whose coordinates begin at a corner)
            if (r - radius).abs() > shell {
                return 0.0;
            }
            let (_, ginv, k, _, sqrtg) = self.adm_point(ix, iy, iz);
            let phi = [-x[1], x[0], 0.0];
            let mut s = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    for l in 0..3 {
                        s += k[sym6(i, j)] * ginv[sym6(j, l)] * phi[i] * x[l] / r;
                    }
                }
            }
            sqrtg * s
        })
    }

    /// The Killing-defect term of the Komar integral as a volume integral,
    /// inside each radius (same sharp cut-off as the EM L_z):
    /// S_V(r) = (1/16π) ∫_{|x|<r} √γ (K^ij − K γ^ij) (L_φ γ)_ij d³x,
    /// (L_φ γ)_ij = φ^k ∂_k γ_ij + γ_kj ∂_i φ^k + γ_ik ∂_j φ^k. From the
    /// momentum constraint D_j(K^j_i − δ^j_i K) = 8π S_i, Gauss' theorem gives
    /// J_K(r) = L_z(r) + S_V(r) + (constraint residual); S_V
    /// vanishes where the geometry is axisymmetric. Derivatives 4th order; points within two cells of the
    /// boundary are skipped (the radii lie well inside the box).
    pub fn killing_defect_storage(&self, radii: &[f64]) -> Vec<f64> {
        let rmax = radii.iter().cloned().fold(0.0, f64::max);
        self.cube();
        let (lo, hi) = (self.deriv_range(0).start, self.deriv_range(0).end);
        let dphi = |i: usize, k: usize| -> f64 {
            // ∂_i φ^k for φ = (−y, x, 0)
            match (i, k) {
                (1, 0) => -1.0,
                (0, 1) => 1.0,
                _ => 0.0,
            }
        };
        let h3 = self.h * self.h * self.h;
        // the partial sums of each plane, added in the planes' order: the same bits on any number of threads
        let planes: Vec<Vec<f64>> = (lo..hi)
            .into_par_iter()
            .map(|ix| {
                let mut sums = vec![0.0; radii.len()];
                for (iy, iz) in (lo..hi).flat_map(|b| (lo..hi).map(move |c| (b, c))) {
                    let x = self.point(ix, iy, iz);
                    let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
                    if r2 > rmax * rmax {
                        continue;
                    }
                    let (gamma, ginv, k, ktr, sqrtg) = self.adm_point(ix, iy, iz);
                    let chi = self.chi_of_observers(self.get(ix, iy, iz, Z_CHI));
                    let phi = [-x[1], x[0], 0.0];
                    // ∂_a γ_ij = ∂_a γ̃_ij / χ − γ_ij ∂_a χ / χ
                    let dchi: [f64; 3] = std::array::from_fn(|a| self.d1(ix, iy, iz, a, Z_CHI));
                    let mut lie = [0.0; 6];
                    for c in 0..6 {
                        for a in 0..3 {
                            let dg = self.d1(ix, iy, iz, a, Z_GT + c) / chi - gamma[c] * dchi[a] / chi;
                            lie[c] += phi[a] * dg;
                        }
                    }
                    let pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
                    for (c, &(i, j)) in pairs.iter().enumerate() {
                        for kk in 0..3 {
                            lie[c] += gamma[sym6(kk, j)] * dphi(i, kk) + gamma[sym6(i, kk)] * dphi(j, kk);
                        }
                    }
                    // K^ij = γ^ia γ^jb K_ab; contract (K^ij − K γ^ij) with (L_φγ)_ij
                    let mut kup = [0.0; 6];
                    for (c, &(i, j)) in pairs.iter().enumerate() {
                        for a in 0..3 {
                            for b in 0..3 {
                                kup[c] += ginv[sym6(i, a)] * ginv[sym6(j, b)] * k[sym6(a, b)];
                            }
                        }
                    }
                    let mut s = 0.0;
                    for (c, &(i, j)) in pairs.iter().enumerate() {
                        let w = if i == j { 1.0 } else { 2.0 };
                        s += w * (kup[c] - ktr * ginv[c]) * lie[c];
                    }
                    let dv = sqrtg * s * h3 / (16.0 * std::f64::consts::PI);
                    for (sum, r) in sums.iter_mut().zip(radii) {
                        if r2 <= r * r {
                            *sum += dv;
                        }
                    }
                }
                sums
            })
            .collect();
        planes.iter().fold(vec![0.0; radii.len()], |mut all, plane| {
            all.iter_mut().zip(plane).for_each(|(a, p)| *a += p);
            all
        })
    }

    /// The right-hand side of every field (no dissipation), e.g. to read
    /// off constraint residuals of initial data: with Θ = 0, ∂_tΘ is ½α times
    /// the Hamiltonian-constraint residual.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn rhs_at_t0(&self, params: &Z4cParams) -> Vec<f64> {
        self.rhs(params, 0.0)
    }

    /// Storage index of point (ix, iy, iz); add a field offset.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn index(&self, ix: usize, iy: usize, iz: usize) -> usize {
        self.base(ix, iy, iz)
    }

    /// RMS over |x| ≤ `radius` of the covariant divergence D_iV^i of a vector
    /// field stored at `off` (e.g. [`Z_E`] or [`Z_B`]):
    /// D_iV^i = (1/√γ) ∂_i(√γ V^i) with √γ = χ^{−3/2} (det γ̃ = 1).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn divergence_in_ball(&self, off: usize, radius: f64) -> f64 {
        let n = self.cube();
        let range = self.deriv_range(0);
        let (mut sum, mut count) = (0.0, 0usize);
        for ix in range.clone() {
            for iy in range.clone() {
                for iz in range.clone() {
                    let x = self.point(ix, iy, iz);
                    if x[0] * x[0] + x[1] * x[1] + x[2] * x[2] > radius * radius {
                        continue;
                    }
                    let mut div = 0.0;
                    for i in 0..3 {
                        let f = |k: isize| {
                            let (a, b, c) = self.shifted(ix, iy, iz, i, k);
                            let base = self.base(a, b, c);
                            self.chi_of_observers(self.data[base + Z_CHI]).powf(-1.5) * self.data[base + off + i]
                        };
                        div += (-f(2) + 8.0 * f(1) - 8.0 * f(-1) + f(-2)) / (12.0 * self.h);
                    }
                    div *= self.chi_of_observers(self.get(ix, iy, iz, Z_CHI)).powf(1.5);
                    sum += div * div;
                    count += 1;
                }
            }
        }
        let _ = n;
        if count == 0 { 0.0 } else { (sum / count as f64).sqrt() }
    }

    /// One RK4 step.
    pub fn step_rk4(&mut self, dt: f64, params: &Z4cParams, eps_ko: f64) {
        let one = Z4cBox { grid: self, origin: [0.0; 3], cells: [0; 3], parent: 0, older: &mut None };
        execute(Plan::one_box(), dt, &mut Z4cBoxes { levels: vec![vec![one]], join: JoinOrder::Four, params, eps_ko });
    }
}

#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub use super::z4c::floored_chi;

/// χ, at least `floor`; a χ that is not a number stays so.
#[inline]
pub(crate) fn at_least(chi: f64, floor: f64) -> f64 {
    if chi < floor { floor } else { chi }
}

#[path = "adm_far.rs"]
mod adm_far;

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    fn flat(_: [f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
        ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3])
    }

    /// Γ̃^i of new initial data is right up to the faces of a box, at fourth order: against centred differences
    /// in a wider box. The last interior points read it there.
    #[test]
    fn initial_gamma_is_right_up_to_the_faces() {
        let filled = |n: usize, h: f64| {
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| {
                let f = (0.9 * x[0] + 0.3).sin() * (0.7 * x[1]).cos() * (0.8 * x[2] + 0.2).cos();
                ([1.0 + 0.1 * f, 0.02 * f, 0.01 * f, 1.0 - 0.05 * f, 0.03 * f, 1.0 + 0.03 * f], [0.0; 6], 1.0, [0.0; 3])
            });
            g
        };
        // the largest error on the outer two layers and the largest value there
        let ends = |n: usize, h: f64| {
            let (g, wide) = (filled(n, h), filled(n + 8, h));
            let (mut error, mut size) = (0.0f64, 0.0f64);
            for p in 0..n * n * n {
                let [x, y, z] = [p / (n * n), p / n % n, p % n];
                if [x, y, z].iter().any(|i| !(2..n - 2).contains(i)) {
                    for f in Z_GAM..Z_GAM + 3 {
                        let exact = wide.get(x + 4, y + 4, z + 4, f);
                        error = error.max((g.get(x, y, z, f) - exact).abs());
                        size = size.max(exact.abs());
                    }
                }
            }
            (error, size)
        };
        let ((coarse, size), (fine, _)) = (ends(17, 0.2), ends(33, 0.1));
        println!("Γ̃ on the outer two layers: size {size:.1e}, error {coarse:.1e} and {fine:.1e} with half the spacing");
        assert!(coarse < 0.02 * size && coarse / fine > 12.0, "{coarse:e} {fine:e} of {size:e}");
    }

    /// Flat space is an exact stationary solution in both boundary modes.
    #[test]
    fn flat_space_stays_flat() {
        for bc in [Z4cBoundary::Periodic, Z4cBoundary::Sommerfeld] {
            let mut g = Z4cGrid::new(9, 0.2, bc);
            g.fill_from_adm(flat);
            let before = g.raw().to_vec();
            for _ in 0..5 {
                g.step_rk4(0.05, &Z4cParams::default(), 0.1);
            }
            let drift = g.raw().iter().zip(&before).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
            assert!(drift < 1e-14, "{bc:?}: drift {drift:e}");
        }
    }

    /// Gauge wave (Alcubierre et al. 2004): ds² = −H dt² + H dx² + dy² + dz²,
    /// H = 1 − A sin(2π(x − t)/d), an exact solution of flat space in
    /// harmonic slicing with zero shift: γ_xx = H, α = √H,
    /// K_xx = −πA cos(2π(x − t)/d)/(d √H).
    fn gauge_wave(amp: f64, t: f64) -> impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync {
        move |x: [f64; 3]| {
            let ph = 2.0 * PI * (x[0] - t);
            let hh = 1.0 - amp * ph.sin();
            ([hh, 0.0, 0.0, 1.0, 0.0, 1.0], [-PI * amp * ph.cos() / hh.sqrt(), 0.0, 0.0, 0.0, 0.0, 0.0], hh.sqrt(), [0.0; 3])
        }
    }

    fn gauge_wave_error(n: usize, t_end: f64) -> f64 {
        let amp = 0.01;
        let h = 1.0 / n as f64;
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Periodic);
        g.fill_from_adm(gauge_wave(amp, 0.0));
        let params = Z4cParams::default().with_damping(0.0, 0.0).with_lapse(crate::spacetime::z4c::Lapse::Harmonic).with_shift(crate::spacetime::z4c::Shift::Frozen);
        let dt = 0.25 * h;
        let steps = (t_end / dt).round() as usize;
        for _ in 0..steps {
            g.step_rk4(dt, &params, 0.0);
        }
        let t = steps as f64 * dt;
        let exact = gauge_wave(amp, t);
        let mut err: f64 = 0.0;
        for ix in 0..n {
            let x = g.point(ix, 0, 0);
            let (ge, _, ae, _) = exact(x);
            // γ_xx = γ̃_xx/χ
            let gxx = g.get(ix, 0, 0, Z_GT) / g.get(ix, 0, 0, Z_CHI);
            err = err.max((gxx - ge[0]).abs()).max((g.get(ix, 0, 0, Z_ALPHA) - ae).abs());
        }
        err
    }

    /// Test Z3: the gauge wave converges to the exact solution at 4th order.
    #[test]
    fn gauge_wave_converges() {
        let (e1, e2) = (gauge_wave_error(10, 1.0), gauge_wave_error(20, 1.0));
        let order = (e1 / e2).log2();
        println!("Z3 gauge wave (A = 0.01, t = 1): error {e1:.2e} → {e2:.2e}, order {order:.2}");
        assert!(order > 3.5, "order {order:.2}");
        assert!(e2 < 5e-5, "error {e2:e} at n = 20 (relative to A = 0.01)");
    }

    /// A periodic channel (nx × 3 × 3), and a line one point wide (nx × 1 × 1), evolve exactly
    /// like the matching line of a full cube when the data vary along x only: the y and z
    /// stencils see identical values in all three.
    #[test]
    fn channel_box_equals_cube_bit_for_bit() {
        let (n, h) = (12, 1.0 / 12.0);
        let params = Z4cParams::default().with_damping(0.0, 0.0).with_lapse(crate::spacetime::z4c::Lapse::Harmonic).with_shift(crate::spacetime::z4c::Shift::Frozen);
        let mut cube = Z4cGrid::new(n, h, Z4cBoundary::Periodic);
        let mut chan = Z4cGrid::new_box([n, 3, 3], h);
        cube.fill_from_adm(gauge_wave(0.1, 0.0));
        chan.fill_from_adm(gauge_wave(0.1, 0.0));
        for _ in 0..20 {
            cube.step_rk4(0.25 * h, &params, 0.01);
            chan.step_rk4(0.25 * h, &params, 0.01);
        }
        let mut diff = 0usize;
        for ix in 0..n {
            for f in 0..F {
                if cube.get(ix, 5, 7, f).to_bits() != chan.get(ix, 1, 2, f).to_bits() {
                    diff += 1;
                }
            }
        }
        assert_eq!(diff, 0, "{diff} values differ between channel and cube");
        // a line one point wide (what the benchmark runner uses) is the same again
        let mut line = Z4cGrid::new_box([n, 1, 1], h);
        line.fill_from_adm(gauge_wave(0.1, 0.0));
        for _ in 0..20 {
            line.step_rk4(0.25 * h, &params, 0.01);
        }
        let d1 = (0..n).flat_map(|ix| (0..F).map(move |f| (ix, f))).filter(|&(ix, f)| line.get(ix, 0, 0, f).to_bits() != chan.get(ix, 1, 2, f).to_bits()).count();
        assert_eq!(d1, 0, "{d1} values differ between the 1-wide line and the 3-wide channel");
        let (pc, pb) = (cube.periodic_constraints(), chan.periodic_constraints());
        println!("channel vs cube: H∞ {:e} / {:e}, H2 {:e} / {:e}", pc.hamiltonian_linf, pb.hamiltonian_linf, pc.hamiltonian_l2, pb.hamiltonian_l2);
        // the maximum is the same set of point values; the RMS sums them in another order
        assert_eq!(pc.hamiltonian_linf.to_bits(), pb.hamiltonian_linf.to_bits());
        assert!((pc.hamiltonian_l2 / pb.hamiltonian_l2 - 1.0).abs() < 1e-12);
    }

    /// The whole-box constraint monitor converges to zero at 4th order on a genuinely 3D
    /// metric with zero curvature: flat space in warped periodic coordinates,
    /// γ_ij = Σ_a J^a_i J^a_j with J^a_i = δ^a_i + ∂_i f^a, f = ε (sin 2πy, sin 2πz, sin 2πx).
    /// (The gauge wave is no test here: its slices are flat in one dimension, H is round-off.)
    #[test]
    fn periodic_constraints_converge_on_warped_flat_space() {
        let eps = 0.03;
        let warped = move |x: [f64; 3]| {
            let w = 2.0 * PI * eps;
            let mut j = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
            j[0][1] += w * (2.0 * PI * x[1]).cos();
            j[1][2] += w * (2.0 * PI * x[2]).cos();
            j[2][0] += w * (2.0 * PI * x[0]).cos();
            let g = |a: usize, b: usize| (0..3).map(|c| j[c][a] * j[c][b]).sum::<f64>();
            ([g(0, 0), g(0, 1), g(0, 2), g(1, 1), g(1, 2), g(2, 2)], [0.0; 6], 1.0, [0.0; 3])
        };
        let h_of = |n: usize| {
            let mut g = Z4cGrid::new_box([n, n, n], 1.0 / n as f64);
            g.fill_from_adm(warped);
            g.periodic_constraints()
        };
        let (a, b) = (h_of(16), h_of(32));
        let order = (a.hamiltonian_linf / b.hamiltonian_linf).log2();
        let order2 = (a.hamiltonian_l2 / b.hamiltonian_l2).log2();
        println!("warped flat space: H∞ {:.2e} → {:.2e} (order {order:.2}), H2 order {order2:.2}, M∞ {:.1e}", a.hamiltonian_linf, b.hamiltonian_linf, b.momentum_linf);
        assert!(order > 3.7 && order2 > 3.7, "orders {order:.2}, {order2:.2}");
        assert!(b.momentum_linf == 0.0, "K = 0 gives M = 0 exactly");
    }

    /// Measurements on spheres need a cube and refuse a channel outright.
    #[test]
    #[should_panic(expected = "needs a cubic grid")]
    fn channel_box_refuses_sphere_measurements() {
        let mut g = Z4cGrid::new_box([20, 3, 3], 0.05);
        g.fill_from_adm(flat);
        let _ = g.adm_mass(0.3, 8);
    }

    /// Test Z1 (short form): flat space plus random noise of amplitude 1e-10
    /// in every field, periodic box, harmonic slicing, zero shift, κ₁ = 0.02.
    ///
    /// Criterion: no exponential growth. Within the first crossing time the
    /// deviation jumps to ~1e-8: the curvature's direct response to grid-scale
    /// noise (second derivatives amplify it by ~1/h²), not growth. After that,
    /// measured over 20 crossing times (`diagnose_noise_growth`): K̂, Ã, Θ
    /// decay (damping), while Γ̃, χ, γ̃ grow *linearly* by ~1e-9 per crossing
    /// time, the known zero-speed modes of a frozen-shift formulation. So the
    /// test compares t = 10 with t = 1 and allows less than a factor 5.
    #[test]
    fn robust_stability_noise_does_not_grow() {
        let n = 12;
        let h = 1.0 / n as f64;
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Periodic);
        g.fill_from_adm(flat);
        let mut state: u64 = 0x2545F4914F6CDD1D;
        let flat_vals = g.raw().to_vec();
        for (i, v) in g.raw_mut().iter_mut().enumerate() {
            if i % F >= Z_BETA {
                continue; // keep β = 0 (frozen shift)
            }
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let r = ((state >> 11) as f64 / (1u64 << 53) as f64) * 2.0 - 1.0;
            *v += 1e-10 * r;
        }
        let dev = |g: &Z4cGrid| g.raw().iter().zip(&flat_vals).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        let params = Z4cParams::default().with_damping(0.02, 0.0).with_lapse(crate::spacetime::z4c::Lapse::Harmonic).with_shift(crate::spacetime::z4c::Shift::Frozen);
        let dt = 0.25 * h;
        let per = (1.0 / dt).round() as usize;
        let mut d1 = 0.0;
        for c in 1..=10 {
            for _ in 0..per {
                g.step_rk4(dt, &params, 0.1);
            }
            if c == 1 {
                d1 = dev(&g);
            }
        }
        let d10 = dev(&g);
        println!("Z1 robust stability: max deviation {d1:.2e} at t = 1 → {d10:.2e} at t = 10");
        assert!(d10 < 5.0 * d1, "exponential-looking growth: {d1:e} → {d10:e}");
    }

    /// Linear wave (Alcubierre et al. 2004): γ = δ + b with
    /// b_yy = −b_zz = A sin(2π(x − t)), α = 1, β = 0, K_ij = −½ ∂_t b_ij.
    /// With A = 1e-8 the nonlinear terms are below round-off, so this is an
    /// exact solution of the evolved equations.
    fn linear_wave(amp: f64, t: f64) -> impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync {
        move |x: [f64; 3]| {
            let ph = 2.0 * PI * (x[0] - t);
            let b = amp * ph.sin();
            let kb = PI * amp * ph.cos(); // −½ ∂_t b = π A cos
            ([1.0, 0.0, 0.0, 1.0 + b, 0.0, 1.0 - b], [0.0, 0.0, 0.0, kb, 0.0, -kb], 1.0, [0.0; 3])
        }
    }

    fn linear_wave_error(n: usize) -> f64 {
        let amp = 1e-8;
        let h = 1.0 / n as f64;
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Periodic);
        g.fill_from_adm(linear_wave(amp, 0.0));
        let params = Z4cParams::default().with_damping(0.0, 0.0).with_lapse(crate::spacetime::z4c::Lapse::Harmonic).with_shift(crate::spacetime::z4c::Shift::Frozen);
        let dt = 0.25 * h;
        let steps = (1.0 / dt).round() as usize;
        for _ in 0..steps {
            g.step_rk4(dt, &params, 0.0);
        }
        let exact = linear_wave(amp, steps as f64 * dt);
        let mut err: f64 = 0.0;
        for ix in 0..n {
            let (ge, _, _, _) = exact(g.point(ix, 0, 0));
            let gyy = g.get(ix, 0, 0, Z_GT + 3) / g.get(ix, 0, 0, Z_CHI);
            err = err.max((gyy - ge[3]).abs());
        }
        err / amp
    }

    /// Test Z2: the linear wave converges at 4th order (error relative to A).
    #[test]
    fn linear_wave_converges() {
        let (e1, e2) = (linear_wave_error(10), linear_wave_error(20));
        let order = (e1 / e2).log2();
        println!("Z2 linear wave (A = 1e-8, t = 1): relative error {e1:.2e} → {e2:.2e}, order {order:.2}");
        assert!(order > 3.5, "order {order:.2}");
    }


    /// n-th derivative of F(x) = x e^{−x²}: with g = e^{−x²},
    /// g^(k) = (−1)^k H_k(x) g (Hermite polynomials) and (x g)^(n) = x g^(n) + n g^(n−1).
    fn teukolsky_f(x: f64, n: usize) -> f64 {
        let hermite = |k: usize| {
            let (mut h0, mut h1) = (1.0, 2.0 * x);
            if k == 0 {
                return h0;
            }
            for i in 1..k {
                (h0, h1) = (h1, 2.0 * x * h1 - 2.0 * i as f64 * h0);
            }
            h1
        };
        let g = |k: usize| if k % 2 == 0 { 1.0 } else { -1.0 } * hermite(k) * (-x * x).exp();
        x * g(n) + if n > 0 { n as f64 * g(n - 1) } else { 0.0 }
    }

    /// Teukolsky (1982) even-parity ℓ = 2, m = 0 linearized wave in TT gauge
    /// (α = 1, β = 0), regular at the origin: F^(n) = F^(n)(t − r) −
    /// (−1)^n F^(n)(t + r). Returns h_ij at (t, x); with `dt_order` = 1 it
    /// returns ∂_t h_ij (each derivative raised by one, signs kept). Checked numerically
    /// to be traceless, transverse and a solution of □h = 0.
    fn teukolsky_h(amp: f64, t: f64, x: [f64; 3], dt_order: usize) -> [f64; 6] {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let f: Vec<f64> = (0..5)
            .map(|k| {
                // ∂_t of F^(k)(t − r) − (−1)^k F^(k)(t + r): the sign stays (−1)^k
                let n = k + dt_order;
                let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
                amp * (teukolsky_f(t - r, n) - sign * teukolsky_f(t + r, n))
            })
            .collect();
        let (r2, r3, r4, r5) = (r * r, r * r * r, r.powi(4), r.powi(5));
        let a = 3.0 * (f[2] / r3 + 3.0 * f[1] / r4 + 3.0 * f[0] / r5);
        let b = -(f[3] / r2 + 3.0 * f[2] / r3 + 6.0 * f[1] / r4 + 6.0 * f[0] / r5);
        let c = 0.25 * (f[4] / r + 2.0 * f[3] / r2 + 9.0 * f[2] / r3 + 21.0 * f[1] / r4 + 21.0 * f[0] / r5);
        let rho = (x[0] * x[0] + x[1] * x[1]).sqrt();
        let (st, ct) = (rho / r, x[2] / r);
        let (cp, sp) = if rho > 0.0 { (x[0] / rho, x[1] / rho) } else { (1.0, 0.0) };
        // orthonormal basis and components
        let er = [x[0] / r, x[1] / r, x[2] / r];
        let et = [ct * cp, ct * sp, -st];
        let ep = [-sp, cp, 0.0];
        let hrr = a * (2.0 - 3.0 * st * st);
        let hrt = b * (-3.0 * st * ct);
        let htt = 3.0 * c * st * st - a;
        let hpp = -3.0 * c * st * st + a * (3.0 * st * st - 1.0);
        let comp = |i: usize, j: usize| {
            hrr * er[i] * er[j] + hrt * (er[i] * et[j] + et[i] * er[j]) + htt * et[i] * et[j] + hpp * ep[i] * ep[j]
        };
        [comp(0, 0), comp(0, 1), comp(0, 2), comp(1, 1), comp(1, 2), comp(2, 2)]
    }

    /// Test Z4: the Teukolsky quadrupole wave (amplitude 1e-8, so linear to
    /// round-off) evolved with frozen lapse and shift, the gauge in which it
    /// is exact. The metric in |x| ≤ 1.5 at t = 0.5 (out of reach of the
    /// boundary) converges to the analytic solution at 4th order. Even n keeps
    /// grid points off the origin and the z axis, where the formula is 0/0.
    #[test]
    fn teukolsky_wave_converges() {
        let (amp, half, t_end) = (1e-8, 3.0, 0.5);
        let data = move |t: f64| {
            move |x: [f64; 3]| {
                let hij = teukolsky_h(amp, t, x, 0);
                let hd = teukolsky_h(amp, t, x, 1);
                let g = [1.0 + hij[0], hij[1], hij[2], 1.0 + hij[3], hij[4], 1.0 + hij[5]];
                let k = hd.map(|v| -0.5 * v);
                (g, k, 1.0, [0.0; 3])
            }
        };
        let err = |n: usize| {
            let h = 2.0 * half / (n - 1) as f64;
            let mut z = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            z.fill_from_adm(data(0.0));
            let params = Z4cParams::default().with_damping(0.0, 0.0).with_gauge(crate::spacetime::z4c::Gauge::frozen());
            let dt = 0.25 * h;
            let steps = (t_end / dt).round() as usize;
            for _ in 0..steps {
                z.step_rk4(dt, &params, 0.0);
            }
            let exact = data(steps as f64 * dt);
            let (mut e, mut scale): (f64, f64) = (0.0, 0.0);
            for ix in 0..n {
                for iy in 0..n {
                    for iz in 0..n {
                        let x = z.point(ix, iy, iz);
                        if x[0] * x[0] + x[1] * x[1] + x[2] * x[2] > 1.5 * 1.5 {
                            continue;
                        }
                        let (ge, _, _, _) = exact(x);
                        let chi = z.get(ix, iy, iz, Z_CHI);
                        for c in 0..6 {
                            let g = z.get(ix, iy, iz, Z_GT + c) / chi;
                            e = e.max((g - ge[c]).abs());
                            let flat = if c == 0 || c == 3 || c == 5 { 1.0 } else { 0.0 };
                            scale = scale.max((ge[c] - flat).abs());
                        }
                    }
                }
            }
            e / scale
        };
        let (e1, e2) = (err(30), err(60));
        let order = (e1 / e2).log2();
        println!("Z4 Teukolsky wave (A = 1e-8, t = 0.5): relative metric error {e1:.2e} → {e2:.2e}, order {order:.2}");
        assert!(order > 3.5, "order {order:.2}");
        assert!(e2 < 1e-2, "relative error {e2:e}");
    }

    /// Criterion S1 of `spec_outer_edge_0.18.md`, section 11: the exact star at rest, the edge at 21 and 22 as in its runs, no dissipation. The
    /// rate of χ at the outermost point in the middle of a face, where it should be zero, is with the interior's rate falling off as 1/r³ at
    /// least 10 times smaller than with the default.
    #[test]
    fn a_star_at_rest_and_the_fall_off_at_the_edge() {
        let tov = crate::hydro::fluid3d::Tov::solve(100.0, 2.0, 1.28e-3);
        for (n, h) in [(29, 1.5), (45, 1.0)] {
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| tov.at(x).0);
            let [default, plain, cubed] = [Some(1.0), None, Some(3.0)].map(|power| {
                g.set_radpower(power);
                let r = g.rhs(&Z4cParams::default(), 0.0);
                let middle = |f: usize| r[((n / 2) * n + n / 2) * F + f];
                let last = |f: usize| {
                    let outermost = |q: usize| [q / (n * n), q / n % n, q % n].iter().any(|&i| i == 0 || i == n - 1);
                    (0..n * n * n).filter(|&q| outermost(q)).fold(0.0f64, |m, q| m.max(r[q * F + f].abs()))
                };
                [middle(Z_CHI), middle(Z_ALPHA), last(Z_CHI), last(Z_ALPHA)]
            });
            let factor = (default[0] / cubed[0]).abs();
            println!("S1: edge {}: chi, alpha in the middle of a face; largest at the last layer", 0.5 * (n - 1) as f64 * h);
            for (name, v) in [("interior_rate", default), ("sommerfeld", plain), ("fall_off = 3", cubed)] {
                println!("  {name}: {:+.2e}, {:+.2e}; {:.2e}, {:.2e}", v[0], v[1], v[2], v[3]);
            }
            println!("  chi: {factor:.1} times smaller than with the default");
            assert!(factor >= 10.0, "{factor}");
        }
    }

    /// Test D4: the ADM mass of Schwarzschild data in isotropic coordinates,
    /// γ = ψ⁴δ with ψ = 1 + M/2r. For conformally flat data the integrand is
    /// −8ψ³∂_rψ/16π, so the surface integral at radius R is exactly
    /// M ψ(R)³ (→ M as R → ∞). The grid value converges to it at 4th order,
    /// and the 1/R correction is the expected one at two radii.
    #[test]
    fn adm_mass_of_schwarzschild() {
        let (mass, half) = (0.1, 8.0);
        let psi = move |r: f64| 1.0 + mass / (2.0 * r);
        let data = move |x: [f64; 3]| {
            let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            let p4 = psi(r).powi(4);
            ([p4, 0.0, 0.0, p4, 0.0, p4], [0.0; 6], 1.0, [0.0; 3])
        };
        let measure = |n: usize, radius: f64| {
            let h = 2.0 * half / (n - 1) as f64;
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(data);
            g.adm_mass(radius, 12)
        };
        let exact = |radius: f64| mass * psi(radius).powi(3);
        let (r1, r2) = (5.0, 6.5);
        let (e32, e64) = ((measure(32, r1) - exact(r1)).abs(), (measure(64, r1) - exact(r1)).abs());
        let order = (e32 / e64).ln() / (63.0f64 / 31.0).ln();
        let (m1, m2) = (measure(64, r1), measure(64, r2));
        println!("D4 ADM mass (M = {mass}): R = {r1}: {m1:.8} (exact {:.8}), R = {r2}: {m2:.8} (exact {:.8}); error {e32:.2e} → {e64:.2e}, order {order:.2}",
            exact(r1), exact(r2));
        assert!(order > 3.5, "order {order:.2}");
        assert!(e64 / mass < 1e-4, "relative error {:.2e}", e64 / mass);
        assert!(((m1 - m2) / (exact(r1) - exact(r2)) - 1.0).abs() < 0.01, "1/R correction");
    }

    /// Test D5: Bowen–York spinning data, γ = δ, K_ij = (3/r³)(ε_kil S^l n^k n_j
    /// + ε_kjl S^l n^k n_i) (traceless, divergence-free). Its angular-momentum
    /// integral equals S_z exactly on every sphere, and the x and y spin
    /// components must not leak into J_z.
    #[test]
    fn komar_angular_momentum_of_conformal_bowen_york_spin() {
        // γ = ψ⁴δ with a spherical ψ (φ = ∂_φ is Killing), K_ij = ψ⁻² K̃_ij of
        // Bowen–York spin: the Komar integrand √γ K_i^k φ^i n_k is ψ-free, so
        // J_K = S_z on every sphere, and L_φγ = 0 so the Killing-defect
        // term vanishes. The flat-measure ADM form is off by ψ⁻² ≈ 6%.
        let spin = [0.05, -0.03, 0.2];
        let levi = |a: usize, b: usize, c: usize| -> f64 {
            match (a, b, c) {
                (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1.0,
                (0, 2, 1) | (2, 1, 0) | (1, 0, 2) => -1.0,
                _ => 0.0,
            }
        };
        let psi = |r: f64| 1.0 + 0.3 * (-r * r / 4.0).exp();
        let data = move |x: [f64; 3]| {
            let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            let nv = [x[0] / r, x[1] / r, x[2] / r];
            let p4 = psi(r).powi(4);
            let mut k = [0.0; 6];
            for (c, (i, j)) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].into_iter().enumerate() {
                let mut v = 0.0;
                for kk in 0..3 {
                    for l in 0..3 {
                        v += levi(kk, i, l) * spin[l] * nv[kk] * nv[j] + levi(kk, j, l) * spin[l] * nv[kk] * nv[i];
                    }
                }
                k[c] = 3.0 / (r * r * r) * v / (psi(r) * psi(r));
            }
            ([p4, 0.0, 0.0, p4, 0.0, p4], k, 1.0, [0.0; 3])
        };
        let (half, n) = (6.0, 64);
        let h = 2.0 * half / (n - 1) as f64;
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(data);
        let (k2, k3) = (g.komar_angular_momentum_z(2.0, 12), g.komar_angular_momentum_z(3.0, 12));
        let a3 = g.adm_angular_momentum_z(3.0, 12);
        let sv = g.killing_defect_storage(&[2.0, 3.0]);
        println!("Komar J_z of conformal Bowen–York spin S_z = {}: r = 2: {k2:.8}, r = 3: {k3:.8}; flat-measure ADM r = 3: {a3:.6}; S_V = {sv:?}", spin[2]);
        for j in [k2, k3] {
            assert!((j / spin[2] - 1.0).abs() < 1e-3, "Komar J_z = {j}");
        }
        assert!((a3 / spin[2] - 1.0).abs() > 0.03, "the flat-measure form should miss the conformal factor");
        // S_V sums the 1/r³ field of the puncture; L_φγ = 0 up to truncation
        for v in sv {
            assert!(v.abs() < 1e-3 * spin[2], "Killing-defect storage {v}");
        }
    }

    #[test]
    fn killing_defect_storage_of_manufactured_trace_data() {
        // A non-zero check of S_V (review F1, 10 Dec). γ = ψ⁴δ with an off-axis ψ and
        // K_ij = γ_ij K/3 with a chosen K(x). Then L_φγ = 4(φ·∂ln ψ)γ and
        // (K^ij − Kγ^ij)(L_φγ)_ij = −8K φ·∂ln ψ, so S_V = −(1/2π)∫ψ⁶ K φ·∂ln ψ d³x,
        // summed here with analytic derivatives over the same lattice points.
        let c = [1.0, 0.0, 0.0];
        let psi = move |x: [f64; 3]| {
            let d2 = (x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2);
            1.0 + 0.3 * (-d2 / 2.0).exp()
        };
        let grad_psi = move |x: [f64; 3]| {
            let d2 = (x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2);
            let e = 0.3 * (-d2 / 2.0).exp();
            [-e * (x[0] - c[0]), -e * (x[1] - c[1]), -e * (x[2] - c[2])]
        };
        let ktr = |x: [f64; 3]| 0.1 * (-(x[0] * x[0] + (x[1] - 1.0).powi(2) + x[2] * x[2])).exp();
        let data = move |x: [f64; 3]| {
            let p4 = psi(x).powi(4);
            let k = p4 * ktr(x) / 3.0;
            ([p4, 0.0, 0.0, p4, 0.0, p4], [k, 0.0, 0.0, k, 0.0, k], 1.0, [0.0; 3])
        };
        let (half, n) = (5.0, 72);
        let h = 2.0 * half / (n - 1) as f64;
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(data);
        let radii = [2.0, 3.0];
        let sv = g.killing_defect_storage(&radii);
        let range = g.deriv_range(0);
        for (r, v) in radii.iter().zip(&sv) {
            let mut exact = 0.0;
            for ix in range.clone() {
                for iy in range.clone() {
                    for iz in range.clone() {
                        let x = [g.coord(ix), g.coord(iy), g.coord(iz)];
                        if x[0] * x[0] + x[1] * x[1] + x[2] * x[2] > r * r {
                            continue;
                        }
                        let (p, dp) = (psi(x), grad_psi(x));
                        let phi_dlnpsi = (-x[1] * dp[0] + x[0] * dp[1]) / p;
                        exact += -p.powi(6) * ktr(x) * phi_dlnpsi * h * h * h / (2.0 * PI);
                    }
                }
            }
            println!("S_V manufactured, r = {r}: grid {v:.10e}, closed form {exact:.10e}");
            assert!(exact.abs() > 1e-4, "the test needs a non-zero S_V");
            assert!((v / exact - 1.0).abs() < 1e-4, "S_V = {v}, expected {exact}");
        }
    }

    #[test]
    fn killing_defect_storage_closes_the_momentum_constraint() {
        // Review F1, physics check of S_V's sign and factor: Bowen–York spin (vacuum away
        // from its puncture) written in stretched coordinates x = (x'/s, y', z'), so
        // φ' = (−y', x', 0) is not Killing, with the puncture OUTSIDE the sphere. In vacuum the
        // momentum constraint then gives J_K(r) = S_V(r) (L_z = 0, no residual).
        let spin = [0.0, 0.0, 0.2];
        let s = 1.3;
        let cp = [0.0, 4.6, 0.0]; // puncture position in x (and x'), outside r = 3
        let levi = |a: usize, b: usize, c: usize| -> f64 {
            match (a, b, c) {
                (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1.0,
                (0, 2, 1) | (2, 1, 0) | (1, 0, 2) => -1.0,
                _ => 0.0,
            }
        };
        let jac = [1.0 / s, 1.0, 1.0]; // ∂x^a/∂x'^i, diagonal
        let data = move |xp: [f64; 3]| {
            let x = [xp[0] / s - cp[0], xp[1] - cp[1], xp[2] - cp[2]];
            let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt().max(0.3);
            let nv = [x[0] / r, x[1] / r, x[2] / r];
            let mut k = [0.0; 6];
            for (cc, (i, j)) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].into_iter().enumerate() {
                let mut v = 0.0;
                for kk in 0..3 {
                    for l in 0..3 {
                        v += levi(kk, i, l) * spin[l] * nv[kk] * nv[j] + levi(kk, j, l) * spin[l] * nv[kk] * nv[i];
                    }
                }
                k[cc] = 3.0 / (r * r * r) * v * jac[i] * jac[j];
            }
            ([jac[0] * jac[0], 0.0, 0.0, 1.0, 0.0, 1.0], k, 1.0, [0.0; 3])
        };
        let mut res = vec![];
        for n in [64, 96, 128] {
            let half = 6.0;
            let h = 2.0 * half / (n - 1) as f64;
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(data);
            let r = 3.0;
            let jk = g.komar_angular_momentum_z(r, 24);
            let sv = g.killing_defect_storage(&[r])[0];
            println!("puncture outside r = {r}, n = {n}: J_K = {jk:.6e}, S_V = {sv:.6e}, ratio {:.5}", sv / jk);
            res.push((jk, sv));
        }
        let (jk, sv) = res[2];
        assert!(jk.abs() > 1e-3 * spin[2], "the stretched data must hold angular momentum inside r: J_K = {jk}");
        assert!((sv / jk - 1.0).abs() < 0.02, "S_V = {sv}, J_K = {jk}");
    }

    /// Constraint monitor (review A6): on data satisfying the constraints exactly, H and M
    /// fall with resolution at about 4th order; a rescaled K (which breaks H) is detected.
    #[test]
    fn constraint_monitor_converges_on_exact_data() {
        // Schwarzschild, isotropic, time-symmetric, puncture at c (outside the measured ball):
        // ψ = 1 + M/(2|x − c|), γ = ψ⁴δ, K = 0  →  H = 0, M = 0.
        let c = [0.0, 0.0, 4.5];
        let schw = move |x: [f64; 3]| {
            let r = ((x[0] - c[0]).powi(2) + (x[1] - c[1]).powi(2) + (x[2] - c[2]).powi(2)).sqrt();
            let p4 = (1.0 + 0.5 / (2.0 * r)).powi(4);
            ([p4, 0.0, 0.0, p4, 0.0, p4], [0.0; 6], 1.0, [0.0; 3])
        };
        // Bowen–York spin in flat space (momentum constraint satisfied, H = −K_ij K^ij ≠ 0),
        // puncture at c as well
        let levi = |a: usize, b: usize, cc: usize| -> f64 {
            match (a, b, cc) {
                (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1.0,
                (0, 2, 1) | (2, 1, 0) | (1, 0, 2) => -1.0,
                _ => 0.0,
            }
        };
        let by = move |scale: f64| {
            move |x: [f64; 3]| {
                let y = [x[0] - c[0], x[1] - c[1], x[2] - c[2]];
                let r = (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).sqrt();
                let nv = [y[0] / r, y[1] / r, y[2] / r];
                let spin = [0.0, 0.0, 0.3];
                let mut k = [0.0; 6];
                for (cc, (i, j)) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].into_iter().enumerate() {
                    let mut v = 0.0;
                    for kk in 0..3 {
                        for l in 0..3 {
                            v += levi(kk, i, l) * spin[l] * nv[kk] * nv[j] + levi(kk, j, l) * spin[l] * nv[kk] * nv[i];
                        }
                    }
                    k[cc] = scale * 3.0 / (r * r * r) * v;
                }
                ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], k, 1.0, [0.0; 3])
            }
        };
        let mut hs = Vec::new();
        let mut ms = Vec::new();
        for n in [41, 61] {
            let half = 5.0;
            let h = 2.0 * half / (n - 1) as f64;
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(schw);
            let a = g.constraints(2.5);
            let mut bg = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            bg.fill_from_adm(by(1.0));
            let m = bg.constraints(2.5);
            println!("constraints, n = {n}: Schwarzschild H_rms {:.3e} M_rms {:.3e}; Bowen–York M_rms {:.3e} (H_rms {:.3e}), ∫φ·M/8π {:.3e}, {} points", a.hamiltonian_rms, a.momentum_rms, m.momentum_rms, m.hamiltonian_rms, m.phi_momentum, a.points);
            hs.push(a.hamiltonian_rms);
            ms.push(m.momentum_rms);
            assert!(a.momentum_rms < 1e-12, "K = 0 has no momentum constraint violation");
        }
        let ord = |e: &[f64]| (e[0] / e[1]).ln() / (60.0f64 / 40.0).ln();
        println!("constraints: order H {:.2}, order M {:.2}", ord(&hs), ord(&ms));
        assert!(ord(&hs) > 3.0 && ord(&ms) > 3.0);
        // detection: flat Bowen–York data violate H = −K_ij K^ij ≠ 0 (no conformal factor
        // solved); the monitor must report it, at a level that does not fall with resolution
        let mut hb = Vec::new();
        for n in [41, 61] {
            let h = 10.0 / (n - 1) as f64;
            let mut b = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            b.fill_from_adm(by(1.0));
            hb.push(b.constraints(2.5).hamiltonian_rms);
        }
        println!("constraints, Bowen–York without conformal factor: H_rms {:.3e}, {:.3e} (a real violation stays)", hb[0], hb[1]);
        assert!(hb[1] > 1e-5 && (hb[0] / hb[1] - 1.0).abs() < 0.05);
    }

    #[test]
    fn adm_angular_momentum_of_bowen_york_spin() {
        let spin = [0.05, -0.03, 0.2];
        let levi = |a: usize, b: usize, c: usize| -> f64 {
            match (a, b, c) {
                (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1.0,
                (0, 2, 1) | (2, 1, 0) | (1, 0, 2) => -1.0,
                _ => 0.0,
            }
        };
        let data = move |x: [f64; 3]| {
            let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            let nv = [x[0] / r, x[1] / r, x[2] / r];
            let mut k = [0.0; 6];
            for (c, (i, j)) in [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].into_iter().enumerate() {
                let mut v = 0.0;
                for kk in 0..3 {
                    for l in 0..3 {
                        v += levi(kk, i, l) * spin[l] * nv[kk] * nv[j] + levi(kk, j, l) * spin[l] * nv[kk] * nv[i];
                    }
                }
                k[c] = 3.0 / (r * r * r) * v;
            }
            ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], k, 1.0, [0.0; 3])
        };
        let (half, n) = (6.0, 48);
        let h = 2.0 * half / (n - 1) as f64;
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(data);
        let (j3, j5) = (g.adm_angular_momentum_z(3.0, 12), g.adm_angular_momentum_z(4.5, 12));
        println!("D5 ADM J_z of Bowen–York spin S_z = {}: R = 3: {j3:.8}, R = 4.5: {j5:.8}", spin[2]);
        for j in [j3, j5] {
            assert!((j / spin[2] - 1.0).abs() < 1e-4, "J_z = {j}");
        }
    }

    /// Analytic E_ij, B_ij of the linear Teukolsky wave in TT gauge:
    /// E_ij = −½ ∂_t²h_ij (R_ij = −½∇²h_ij = −½ḧ_ij in vacuum),
    /// B_ij = ε_ikl ∂_k K_lj = −½ ε_ikl ∂_k ḣ_lj (∂_k by 4th-order differences
    /// of the analytic ḣ with a small step), symmetrised.
    fn teukolsky_eb(amp: f64, t: f64, x: [f64; 3]) -> ([f64; 6], [f64; 6]) {
        use crate::spacetime::z4c::sym6;
        let e = teukolsky_h(amp, t, x, 2).map(|v| -0.5 * v);
        let eps = 1e-3;
        let mut dhd = [[0.0; 6]; 3];
        for k in 0..3 {
            let at = |s: f64| {
                let mut y = x;
                y[k] += s * eps;
                teukolsky_h(amp, t, y, 1)
            };
            let (m2, m1, p1, p2) = (at(-2.0), at(-1.0), at(1.0), at(2.0));
            for c in 0..6 {
                dhd[k][c] = (-p2[c] + 8.0 * p1[c] - 8.0 * m1[c] + m2[c]) / (12.0 * eps);
            }
        }
        let levi = |a: usize, b: usize, c: usize| -> f64 {
            match (a, b, c) {
                (0, 1, 2) | (1, 2, 0) | (2, 0, 1) => 1.0,
                (0, 2, 1) | (2, 1, 0) | (1, 0, 2) => -1.0,
                _ => 0.0,
            }
        };
        let mut bm = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        bm[i][j] += levi(i, k, l) * (-0.5) * dhd[k][sym6(l, j)];
                    }
                }
            }
        }
        let b = std::array::from_fn(|c| {
            let (i, j) = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)][c];
            0.5 * (bm[i][j] + bm[j][i])
        });
        (e, b)
    }

    /// Test D3 (and the Ψ₄ part of Z4): Ψ₄ extracted from the evolved
    /// Teukolsky wave on a sphere of radius 2 at t = 1.5 converges to the
    /// analytic Ψ₄ at 4th order. There the wave is purely outgoing (the
    /// ingoing part F(t + r) is ~e^{−12}), so the magnetic part must double the
    /// electric one, |Ψ₄| = 2|E m̄m̄|: this fixes the sign convention of B.
    #[test]
    fn psi4_of_teukolsky_wave() {
        use crate::analysis::psi4::{electric_part, psi4_from_eb, FLAT};
        use crate::analysis::sphere::SphereQuadrature;
        let (amp, half, t_end, radius) = (1e-8, 4.0, 1.5, 2.0);
        let sphere = SphereQuadrature::new(radius, 8);
        let data = move |t: f64| {
            move |x: [f64; 3]| {
                let hij = teukolsky_h(amp, t, x, 0);
                let hd = teukolsky_h(amp, t, x, 1);
                let g = [1.0 + hij[0], hij[1], hij[2], 1.0 + hij[3], hij[4], 1.0 + hij[5]];
                (g, hd.map(|v| -0.5 * v), 1.0, [0.0; 3])
            }
        };
        // analytic Ψ₄ on the sphere at time t, and the outgoing-wave check
        let analytic = |t: f64| {
            let mut exact = Vec::new();
            let (mut ratio_num, mut ratio_den) = (0.0, 0.0);
            for q in &sphere.nodes {
                let (e, b) = teukolsky_eb(amp, t, q.x);
                let p = psi4_from_eb(&e, &b, &FLAT, q.x);
                let pe = electric_part(&e, &FLAT, q.x);
                ratio_num += q.weight * (p[0] * p[0] + p[1] * p[1]);
                ratio_den += q.weight * 4.0 * (pe[0] * pe[0] + pe[1] * pe[1]);
                exact.push(p);
            }
            (exact, (ratio_num / ratio_den).sqrt())
        };
        let (_, outgoing) = analytic(t_end);
        // Even n keeps grid points off the origin and the z axis (0/0 in the data).
        let err = |n: usize| {
            let h = 2.0 * half / (n - 1) as f64;
            let mut z = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            z.fill_from_adm(data(0.0));
            let params = Z4cParams::default().with_damping(0.0, 0.0).with_gauge(crate::spacetime::z4c::Gauge::frozen());
            let dt = 0.25 * h;
            let steps = (t_end / dt).round() as usize;
            for _ in 0..steps {
                z.step_rk4(dt, &params, 0.0);
            }
            let (exact, _) = analytic(steps as f64 * dt);
            let scale = exact.iter().map(|p| p[0].hypot(p[1])).fold(0.0, f64::max);
            let w = z.weyl_fields();
            let mut e: f64 = 0.0;
            for (q, ex) in sphere.nodes.iter().zip(&exact) {
                let v: Vec<f64> = (0..12).map(|c| crate::analysis::sphere::interpolate(&w, n, h, 12, c, q.x).unwrap()).collect();
                let p = psi4_from_eb(&v[0..6].try_into().unwrap(), &v[6..12].try_into().unwrap(), &FLAT, q.x);
                let d = (p[0] - ex[0]).hypot(p[1] - ex[1]);
                assert!(d.is_finite(), "non-finite Ψ₄ at {:?}: {p:?} vs {ex:?}, E,B = {v:?}", q.x);
                e = e.max(d);
            }
            e / scale
        };
        let (e1, e2) = (err(32), err(64));
        let order = (e1 / e2).ln() / (63.0f64 / 31.0).ln();
        println!("D3 Ψ₄ of the Teukolsky wave (R = 2, t = 1.5): outgoing check |Ψ₄|/2|E m̄m̄| = {outgoing:.5}; relative error {e1:.2e} → {e2:.2e}, order {order:.2}");
        assert!((outgoing - 1.0).abs() < 1e-2, "outgoing wave must have |Ψ₄| = 2|E m̄m̄|: {outgoing}");
        assert!(order > 3.5, "order {order:.2}");
    }

    /// The margin of a sphere of Ψ₄: on the exact Teukolsky wave its (2,0) mode is right with [`PSI4_MARGIN`] cells to the
    /// face and has no part in (4,0), and is wrong by several per cent at four cells, where the interpolation takes in points
    /// without a value (zero).
    #[test]
    fn psi4_needs_its_margin_from_the_face() {
        use crate::analysis::psi4::{psi4_mode, sample_psi4, FLAT};
        use crate::analysis::sphere::SphereQuadrature;
        // (80 points: with 50 the grid's own error is 2 % of this mode at this time, at which it is small on the sphere at 6 cells)
        let (amp, half, t, n) = (1e-8, 4.0, 2.2, 80usize);
        let h = 2.0 * half / (n - 1) as f64;
        let mut z = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        z.fill_from_adm(|x: [f64; 3]| {
            let (hij, hd) = (teukolsky_h(amp, t, x, 0), teukolsky_h(amp, t, x, 1));
            ([1.0 + hij[0], hij[1], hij[2], 1.0 + hij[3], hij[4], 1.0 + hij[5]], hd.map(|v| -0.5 * v), 1.0, [0.0; 3])
        });
        let w = z.weyl_fields();
        // the (2,0) mode against the exact one, and the share of (4,0)
        let at = |margin: f64| {
            let sphere = SphereQuadrature::new(half - margin * h, 12);
            let own = sample_psi4(&w, z.metric_fields(), n, h, &sphere);
            let exact: Vec<[f64; 2]> = sphere
                .nodes
                .iter()
                .map(|q| {
                    let (e, b) = teukolsky_eb(amp, t, q.x);
                    crate::analysis::psi4::psi4_from_eb(&e, &b, &FLAT, q.x)
                })
                .collect();
            let abs = |p: &[[f64; 2]], l: i64| psi4_mode(&sphere, p, l, 0).iter().map(|v| v * v).sum::<f64>().sqrt();
            (abs(&own, 2) / abs(&exact, 2), abs(&own, 4) / abs(&own, 2))
        };
        let (good, near) = (at(PSI4_MARGIN), at(4.0));
        println!("(2,0) against the exact mode and (4,0)/(2,0): {good:?} at {PSI4_MARGIN} cells, {near:?} at 4");
        assert!((good.0 - 1.0).abs() < 0.005 && good.1 < 0.002, "{good:?}");
        assert!((near.0 - 1.0).abs() > 0.03 && near.1 > 0.02, "{near:?}");
    }

    /// The ADM mass on a sphere [`ADM_MARGIN`] cells inside a grid is that of the same data on a larger grid; nearer to the
    /// face it is not. And a shell without a point has no constraints (they were 0, as if they held).
    #[test]
    fn adm_mass_needs_its_margin_and_an_empty_shell_gives_nan() {
        use crate::initial_data::punctures::{brill_lindquist, InitialLapse, Puncture};
        let h = 0.4;
        let grid = |n: usize| {
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(brill_lindquist(vec![Puncture { mass: 1.0, position: [0.05, 0.05, 0.05] }], InitialLapse::PreCollapsed));
            g
        };
        let (small, large) = (grid(25), grid(33));
        let off = |margin: f64| {
            let r = 12.0 * h - margin * h;
            let (a, b) = (small.adm_mass(r, 16), large.adm_mass(r, 16));
            (a / b - 1.0).abs()
        };
        let (good, near) = (off(ADM_MARGIN), off(2.0));
        println!("ADM mass against the larger grid: {good:.1e} at {ADM_MARGIN} cells, {near:.1e} at 2");
        assert!(good < 1e-12 && near > 1e-3, "{good:e} {near:e}");
        let c = small.constraints_in_shell([0.0; 3], 100.0, 101.0);
        assert!(c.points == 0 && c.hamiltonian_rms.is_nan() && c.momentum_rms.is_nan());
        assert!(small.constraints_in_shell([0.0; 3], 1.5, 2.2).hamiltonian_rms > 0.0);
    }

    /// Ψ₄ as a field of the 3D output (`psi4_re`, `psi4_im`; [`crate::analysis::fields_output::psi4_at`]) is the Ψ₄ of the
    /// wave extraction: on an evolved Teukolsky wave, `weyl_at` is computationally equivalent to `weyl_fields` at every
    /// point, and at the grid points of a shell 1 ≤ r ≤ 3 the field equals `sample_psi4` (the `waves` observer's
    /// interpolation, exact at grid points when h is a power of two), computationally equivalent, and the analytic Ψ₄
    /// to the truncation error.
    #[test]
    fn psi4_field_equals_the_wave_extraction() {
        use crate::analysis::psi4::{psi4_from_eb, sample_psi4, FLAT};
        use crate::analysis::sphere::{SphereNode, SphereQuadrature};
        let (amp, n, h, dt, steps) = (1e-8, 32, 0.25, 0.0625, 8);
        let mut z = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        z.fill_from_adm(|x: [f64; 3]| {
            let hij = teukolsky_h(amp, 0.0, x, 0);
            let hd = teukolsky_h(amp, 0.0, x, 1);
            ([1.0 + hij[0], hij[1], hij[2], 1.0 + hij[3], hij[4], 1.0 + hij[5]], hd.map(|v| -0.5 * v), 1.0, [0.0; 3])
        });
        let params = Z4cParams::default().with_damping(0.0, 0.0).with_gauge(crate::spacetime::z4c::Gauge::frozen());
        for _ in 0..steps {
            z.step_rk4(dt, &params, 0.0);
        }
        let t = steps as f64 * dt;
        let w = z.weyl_fields();
        let ok = z.weyl_range();
        let mut points = Vec::new();
        for ix in ok.clone() {
            for iy in ok.clone() {
                for iz in ok.clone() {
                    let p = (ix * n + iy) * n + iz;
                    let (e, b) = z.weyl_at(ix, iy, iz);
                    for c in 0..6 {
                        assert_eq!(e[c].to_bits(), w[12 * p + c].to_bits(), "E at {ix} {iy} {iz}");
                        assert_eq!(b[c].to_bits(), w[12 * p + 6 + c].to_bits(), "B at {ix} {iy} {iz}");
                    }
                    let x = [z.coord(ix), z.coord(iy), z.coord(iz)];
                    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                    if (1.0..=3.0).contains(&r) {
                        points.push(([ix, iy, iz], x));
                    }
                }
            }
        }
        let nodes = points.iter().map(|(_, x)| SphereNode { theta: 0.0, phi: 0.0, x: *x, weight: 0.0 }).collect();
        let shell = SphereQuadrature { radius: 2.0, n_theta: 0, n_phi: 0, nodes };
        let extracted = sample_psi4(&w, z.metric_fields(), n, h, &shell);
        let (mut worst, mut scale) = (0.0f64, 0.0f64);
        for ((p, x), want) in points.iter().zip(&extracted) {
            let got = crate::analysis::fields_output::psi4_at(&z, *p, [0.0; 3]);
            assert_eq!([got[0].to_bits(), got[1].to_bits()], [want[0].to_bits(), want[1].to_bits()], "Ψ₄ at {x:?}");
            let (e, b) = teukolsky_eb(amp, t, *x);
            let exact = psi4_from_eb(&e, &b, &FLAT, *x);
            worst = worst.max((got[0] - exact[0]).hypot(got[1] - exact[1]));
            scale = scale.max(exact[0].hypot(exact[1]));
        }
        println!("Ψ₄ field = wave extraction bit for bit at {} grid points (1 ≤ r ≤ 3, t = {t}); against the analytic Teukolsky Ψ₄: {:.2e} of its maximum", points.len(), worst / scale);
        assert!(points.len() > 1000);
        assert!(worst / scale < 0.05, "Ψ₄ field against the analytic wave: {}", worst / scale);
    }

    /// Coupling wiring: a uniform static E field (B = 0) on flat data is a
    /// solution of Maxwell's equations, and its stress–energy gives exact
    /// right-hand sides: K̂̇ = 4πα(S + ρ) = E², Θ̇ = −8πρ = −E²,
    /// Ã̇_ij = −8π S_ij^TF = 2E_iE_j − ⅔δ_ij E², and Ė = Ḃ = χ̇ = Γ̃̇ = 0.
    #[test]
    fn maxwell_coupling_wiring() {
        let ev = [0.3, 0.1, -0.2];
        let mut g = Z4cGrid::new_with_maxwell(9, 0.25, Z4cBoundary::Periodic);
        g.fill_from_adm(flat);
        g.fill_em(|_| (ev, [0.0; 3]));
        let params = Z4cParams::default().with_damping(0.0, 0.0).with_shift(crate::spacetime::z4c::Shift::gamma_driver(0.0));
        let r = g.rhs(&params, 0.0);
        let p = g.base(4, 4, 4);
        let e2: f64 = ev.iter().map(|v| v * v).sum();
        assert!((r[p + Z_KHAT] - e2).abs() < 1e-14, "K̂̇ = {}", r[p + Z_KHAT]);
        assert!((r[p + Z_THETA] + e2).abs() < 1e-14, "Θ̇ = {}", r[p + Z_THETA]);
        for (c, &(i, j)) in crate::spacetime::z4c::SYM6.iter().enumerate() {
            let expect = 2.0 * ev[i] * ev[j] - if i == j { 2.0 / 3.0 * e2 } else { 0.0 };
            assert!((r[p + crate::spacetime::z4c::Z_AT + c] - expect).abs() < 1e-14, "Ã̇[{c}]");
        }
        for f in [Z_CHI, Z_GAM, Z_GAM + 1, Z_GAM + 2, Z_E, Z_E + 1, Z_E + 2, Z_B, Z_B + 1, Z_B + 2] {
            assert!(r[p + f].abs() < 1e-14, "field {f}: {}", r[p + f]);
        }
    }

    /// Test E1: a weak EM plane wave (A = 1e-6) on the coupled
    /// Einstein–Maxwell grid converges to the exact wave at 4th order; its
    /// gravitational effect is O(A²) and leaves the metric flat to 1e-10.
    #[test]
    fn maxwell_plane_wave_on_z4c_grid() {
        let amp = 1e-6;
        let run = |n: usize| {
            let h = 1.0 / n as f64;
            let mut g = Z4cGrid::new_with_maxwell(n, h, Z4cBoundary::Periodic);
            g.fill_from_adm(flat);
            g.fill_em(|x| {
                let c = (2.0 * PI * x[0]).cos();
                ([0.0, 0.0, amp * c], [0.0, -amp * c, 0.0])
            });
            let params = Z4cParams::default().with_damping(0.02, 0.0).with_lapse(crate::spacetime::z4c::Lapse::Harmonic).with_shift(crate::spacetime::z4c::Shift::Frozen);
            let dt = 0.25 * h;
            let steps = (1.0 / dt).round() as usize;
            for _ in 0..steps {
                g.step_rk4(dt, &params, 0.0);
            }
            let t = steps as f64 * dt;
            let (mut err, mut metric): (f64, f64) = (0.0, 0.0);
            for ix in 0..n {
                let x = g.point(ix, 0, 0);
                let c = (2.0 * PI * (x[0] - t)).cos();
                err = err.max((g.get(ix, 0, 0, Z_E + 2) - amp * c).abs()).max((g.get(ix, 0, 0, Z_B + 1) + amp * c).abs());
                metric = metric.max((g.get(ix, 0, 0, Z_GT) / g.get(ix, 0, 0, Z_CHI) - 1.0).abs());
            }
            (err / amp, metric)
        };
        let ((e1, m1), (e2, m2)) = (run(10), run(20));
        let order = (e1 / e2).log2();
        println!("E1 EM wave on Z4c grid: relative error {e1:.2e} → {e2:.2e}, order {order:.2}; |γ_xx − 1| ≤ {:.1e}", m1.max(m2));
        assert!(order > 3.5, "order {order:.2}");
        assert!(m1.max(m2) < 1e-10, "metric disturbed by more than O(A²)");
    }

    /// Test E2: Einstein–Maxwell evolution of constraint-satisfying data for
    /// a moving EM pulse (M7b), with 1+log slicing, Gamma-driver shift and
    /// damping. The Maxwell constraints D_iE^i = 0 and D_iB^i = 0 on the
    /// evolving slice stay at truncation level and converge with resolution.
    #[test]
    fn maxwell_constraints_on_evolving_slice() {
        use crate::initial_data::einstein_maxwell::solve_with_momentum;
        let (half, s, amp, t_end) = (6.0, 1.0, 0.3, 1.0);
        let em = move |x: [f64; 3]| {
            let g = amp * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) / (s * s)).exp();
            let k = -2.0 / (s * s) * g;
            ([k * x[1], -k * x[0], 0.0], [0.0, k * x[2], -k * x[1]])
        };
        let run = |n: usize| {
            let h = 2.0 * half / (n - 1) as f64;
            let d = solve_with_momentum(n, h, em, 1e-13, 100, crate::initial_data::poisson::PoissonMethod::default()).unwrap();
            let idx = |x: [f64; 3]| {
                let i = |c: f64| ((c / h) + 0.5 * (n as f64 - 1.0)).round() as usize;
                (i(x[0]) * n + i(x[1])) * n + i(x[2])
            };
            let (psi, a_bar) = (d.psi.clone(), d.a_bar.clone());
            let mut g = Z4cGrid::new_with_maxwell(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| {
                let p = idx(x);
                let p4 = psi[p].powi(4);
                let k: Vec<f64> = a_bar[p].iter().map(|a| a / (psi[p] * psi[p])).collect();
                ([p4, 0.0, 0.0, p4, 0.0, p4], [k[0], k[1], k[2], k[3], k[4], k[5]], 1.0, [0.0; 3])
            });
            g.fill_em(|x| {
                let p6 = psi[idx(x)].powi(6);
                let (e, b) = em(x);
                ([e[0] / p6, e[1] / p6, e[2] / p6], [b[0] / p6, b[1] / p6, b[2] / p6])
            });
            let params = Z4cParams::default();
            let dt = 0.25 * h;
            for _ in 0..(t_end / dt).round() as usize {
                g.step_rk4(dt, &params, 0.1);
            }
            assert!(g.raw().iter().all(|v| v.is_finite()));
            (g.divergence_in_ball(Z_E, 2.0), g.divergence_in_ball(Z_B, 2.0))
        };
        let ((e1, b1), (e2, b2)) = (run(25), run(49));
        println!(
            "E2 at t = 1: div E {e1:.2e} → {e2:.2e} (order {:.2}), div B {b1:.2e} → {b2:.2e} (order {:.2})",
            (e1 / e2).log2(),
            (b1 / b2).log2()
        );
        assert!((e1 / e2).log2() > 2.5 && (b1 / b2).log2() > 2.5, "Maxwell constraints not converging");
    }

    #[test]
    #[ignore]
    fn diagnose_noise_growth() {
        let n = 12;
        let h = 1.0 / n as f64;
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Periodic);
        g.fill_from_adm(flat);
        let mut state: u64 = 0x2545F4914F6CDD1D;
        let flat_vals = g.raw().to_vec();
        for (i, v) in g.raw_mut().iter_mut().enumerate() {
            if i % F >= Z_BETA { continue; }
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let r = ((state >> 11) as f64 / (1u64 << 53) as f64) * 2.0 - 1.0;
            *v += 1e-10 * r;
        }
        let groups = [("chi", 0, 1), ("gt", 1, 7), ("khat", 7, 8), ("at", 8, 14), ("theta", 14, 15), ("gam", 15, 18), ("alpha", 18, 19)];
        let params = Z4cParams::default().with_damping(0.02, 0.0).with_lapse(crate::spacetime::z4c::Lapse::Harmonic).with_shift(crate::spacetime::z4c::Shift::Frozen);
        let dt = 0.25 * h;
        let per = (1.0 / dt).round() as usize;
        for c in 0..=20 {
            let mut line = format!("t={c:2}");
            for (name, a, b) in groups {
                let m = g.raw().chunks(F).zip(flat_vals.chunks(F)).map(|(r, f)| (a..b).map(|k| (r[k] - f[k]).abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
                line += &format!(" {name}={m:.1e}");
            }
            println!("{line}");
            for _ in 0..per { g.step_rk4(dt, &params, 0.1); }
        }
    }

    /// The shift-weighted dissipation σ_a = σ₀ + c_p |β^a| (`Z4cParams::ko_shift_weight`; arXiv:2612.25040, Eq. 45,
    /// per direction): (a) with |β^a| = b along every axis it is the plain dissipation of strength σ₀ + c_p b;
    /// (b) with β along x only and data that do not vary along x, it is the plain σ₀ (the weight acts along x
    /// alone, where the stencil vanishes), while data that vary along x feel it.
    #[test]
    fn shift_weighted_dissipation() {
        let (n, h, s0, w, b) = (21, 0.25, 0.1, 8.0 / 3.0, 0.3);
        let state = |beta: [f64; 3], along_x: bool| {
            let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(move |x| {
                let f = (0.9 * x[1]).sin() * (0.7 * x[2]).cos() + if along_x { 0.4 * (1.1 * x[0]).sin() } else { 0.0 };
                ([1.0 + 0.1 * f, 0.02 * f, 0.0, 1.0 - 0.05 * f, 0.01 * f, 1.0 + 0.03 * f], [0.05 * f, 0.0, 0.01 * f, -0.02 * f, 0.0, 0.03 * f], 1.0 - 0.1 * f, beta)
            });
            g
        };
        // compared at points 6 or more from every face: Γ̃ⁱ on the outer two layers comes from one-sided differences,
        // which the dissipation stencil (reach 3) of the outer interior points sees along every axis
        let rel = |a: &[f64], c: &[f64]| {
            let st = a.len() / (n * n * n);
            let inner = |i: usize| (6..n - 6).contains(&i);
            let (mut diff, mut scale) = (0.0f64, 0.0f64);
            for (i, (x, y)) in a.iter().zip(c).enumerate() {
                let p = i / st;
                if inner(p / (n * n)) && inner((p / n) % n) && inner(p % n) {
                    diff = diff.max((x - y).abs());
                    scale = scale.max(x.abs());
                }
            }
            diff / scale
        };
        let on = Z4cParams::default().with_ko_shift_weight(w);
        let off = Z4cParams::default();
        // (a) |β^a| = b on every axis
        let g = state([b, -b, b], true);
        let (weighted, equivalent, plain) = (g.rhs(&on, s0), g.rhs(&off, s0 + w * b), g.rhs(&off, s0));
        let (d, dp) = (rel(&weighted, &equivalent), rel(&weighted, &plain));
        println!("(a) |β^a| = {b}: weighted vs plain σ₀ + c_p b: {d:.1e}; vs plain σ₀: {dp:.1e}");
        assert!(d < 1e-13 && dp > 1e-6, "(a) {d:e} {dp:e}");
        // (b) β along x only
        let g = state([b, 0.0, 0.0], false);
        let d = rel(&g.rhs(&on, s0), &g.rhs(&off, s0));
        let gx = state([b, 0.0, 0.0], true);
        let dx = rel(&gx.rhs(&on, s0), &gx.rhs(&off, s0));
        println!("(b) β = ({b}, 0, 0): data constant along x: {d:.1e}; varying along x: {dx:.1e}");
        assert!(d < 1e-13 && dx > 1e-6, "(b) {d:e} {dx:e}");
    }
}

#[cfg(test)]
#[path = "on_spheres_tests.rs"]
mod on_spheres_tests;
