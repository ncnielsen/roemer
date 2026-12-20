//! Black-hole excision (roadmap 2n): the points inside a sphere within the apparent horizon are not evolved.
//!
//! Every point carries an availability code ([`super::stencils`]): per axis how many evolved points lie on each
//! side (up to 3). Two treatments of the evolved points next to the sphere (those without two evolved points on
//! both sides along some axis):
//!
//! - **simple excision** (the default; Alcubierre & Brügmann 2001, PRD 63, 104006, gr-qc/0008067, Sec. III): their
//!   time derivatives are copied from the first point with centred stencils along their outward diagonal. Next to a
//!   spinning hole's spheroid they are copied along Kerr's ingoing null direction instead ([`Excision::upstream`]): the light cones
//!   lean along it, and at spin 0.99M, r = 0.9M, signals travel both ways along the diagonal of 69 % of these points
//!   (exponential growth at h = 0.03M, which the null direction removed; 16 % are left, within about 30° of the poles, where 2H is barely
//!   above 1 and the rounding to a grid direction spoils it by up to 0.1);
//! - **one-sided differences**: fourth-order biased or one-sided stencils that do not reach into the sphere.
//!   Inside the horizon every characteristic leaves through the excision surface *along its normal* (Pretorius 2005,
//!   East & Ripley 2021, Sec. III C), but a one-sided stencil along a grid axis also needs both characteristic speeds
//!   along that axis, −β^x ± N√γ^xx, to point into the sphere; on Kerr–Schild slices that fails for points of the
//!   jagged surface whose normal is far from the axis unless r < 2M/3, and those evolutions blow up (test
//!   `excised_schwarzschild_is_stable_for_long_times` and the diagnostic `excision_schemes_stability`).
//!
//! Kreiss–Oliger dissipation acts only along axes with three evolved points on both sides.
//!
//! The excised points nearest the surface (a shell 4√3 h deep) are refilled after every step by cubic
//! extrapolation along the grid line that points most nearly away from the centre, from the first four evolved
//! points on it. Nothing evolved reads them; they give the measurements (horizon finder, constraints) smooth values
//! there and they are the values a point starts from when the sphere moves off it ("repopulated", East & Ripley
//! Sec. III C).

use super::stencils::{ACTIVE, FULL};

/// The excised region, in global coordinates: a sphere, or for `spin` ≠ 0 the spheroid on which Kerr's radial coordinate
/// is `radius`, (x² + y²)/(radius² + spin²) + z²/radius² < 1 about the centre (in Kerr–Schild coordinates the horizon is the
/// spheroid of radius M + √(M² − spin²), the ring singularity the one of radius 0: near spin M no sphere fits between them).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Excision {
    pub centre: [f64; 3],
    pub radius: f64,
    /// J/M of the spheroid, the axis along z; 0: a sphere.
    pub spin: f64,
}

impl Excision {
    pub fn sphere(centre: [f64; 3], radius: f64) -> Self {
        Self { centre, radius, spin: 0.0 }
    }
    /// The surface on which Kerr's radial coordinate is `radius`.
    pub fn spheroid(centre: [f64; 3], radius: f64, spin: f64) -> Self {
        Self { centre, radius, spin }
    }
    /// The largest distance of the surface from the centre.
    pub fn reach(&self) -> f64 {
        if self.spin == 0.0 { self.radius } else { (self.radius * self.radius + self.spin * self.spin).sqrt() }
    }
    /// For a spinning hole: the grid direction (one of 26) nearest to minus the spatial part of Kerr's ingoing null vector at x in Kerr–Schild
    /// coordinates, l = ((r x + a y)/(r² + a²), (r y − a x)/(r² + a²), z/r): where what reaches x comes from. Signals travel one way along a
    /// direction s if 2H (l·s)² > 1; the angle to the nearest grid direction is at most 27.4°, so this holds wherever 2H > 1.27
    /// (not near the poles of a hole close to spin M, where 2H is about 1 between the horizons). None for a sphere.
    pub fn upstream(&self, x: [f64; 3]) -> Option<[i64; 3]> {
        if self.spin == 0.0 {
            return None;
        }
        let (a, d): (f64, [f64; 3]) = (self.spin, std::array::from_fn(|q| x[q] - self.centre[q]));
        let b = d[0] * d[0] + d[1] * d[1] + d[2] * d[2] - a * a;
        let r = (0.5 * b + (0.25 * b * b + a * a * d[2] * d[2]).sqrt()).sqrt();
        let w = r * r + a * a;
        let l = [(r * d[0] + a * d[1]) / w, (r * d[1] - a * d[0]) / w, d[2] / r];
        let (mut best, mut s) = (f64::NEG_INFINITY, [0i64; 3]);
        for j in (0..27i64).filter(|j| *j != 13) {
            let t = [j / 9 - 1, (j / 3) % 3 - 1, j % 3 - 1];
            let c = (0..3).map(|q| t[q] as f64 * l[q]).sum::<f64>() / ((t[0] * t[0] + t[1] * t[1] + t[2] * t[2]) as f64).sqrt();
            if c > best {
                (best, s) = (c, t);
            }
        }
        Some(s)
    }
    /// Whether x is excised.
    pub fn contains(&self, x: [f64; 3]) -> bool {
        let d = [x[0] - self.centre[0], x[1] - self.centre[1], x[2] - self.centre[2]];
        let r2 = self.radius * self.radius;
        if self.spin == 0.0 {
            d[0].powi(2) + d[1].powi(2) + d[2].powi(2) < r2
        } else {
            (d[0] * d[0] + d[1] * d[1]) / (r2 + self.spin * self.spin) + d[2] * d[2] / r2 < 1.0
        }
    }
}

/// What the mask of a grid needs to know about it.
#[derive(Clone, Copy, Debug)]
pub struct Geometry {
    pub dims: [usize; 3],
    pub h: f64,
    /// The global coordinates of point (0, 0, 0).
    pub corner: [f64; 3],
}

impl Geometry {
    pub fn point(&self, ix: usize, iy: usize, iz: usize) -> [f64; 3] {
        [self.corner[0] + ix as f64 * self.h, self.corner[1] + iy as f64 * self.h, self.corner[2] + iz as f64 * self.h]
    }
    pub fn npts(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2]
    }
}

/// The availability codes of every point of a non-periodic grid with the sphere `ex` removed. Errors where an
/// evolved point has fewer than two points on both sides along an axis (a sphere too small for the spacing) or the
/// sphere reaches within `band + 3` points of a face.
pub fn mask(geo: &Geometry, ex: &Excision, band: usize) -> Result<Vec<u32>, String> {
    let [nx, ny, nz] = geo.dims;
    let active: Vec<bool> = (0..geo.npts())
        .map(|p| {
            let (ix, iy, iz) = (p / (ny * nz), (p / nz) % ny, p % nz);
            !ex.contains(geo.point(ix, iy, iz))
        })
        .collect();
    let mut codes = vec![FULL; geo.npts()];
    let lim = band + 3;
    for ix in 0..nx {
        for iy in 0..ny {
            for iz in 0..nz {
                let p = (ix * ny + iy) * nz + iz;
                if !active[p] {
                    let edge = ix < lim || iy < lim || iz < lim || ix + lim >= nx || iy + lim >= ny || iz + lim >= nz;
                    if edge {
                        return Err(format!("excision: the sphere (radius {}) reaches the edge of a box (spacing {})", ex.radius, geo.h));
                    }
                    codes[p] = 0;
                    continue;
                }
                let idx = [ix, iy, iz];
                let mut code = ACTIVE;
                for a in 0..3 {
                    let count = |dir: i64| {
                        let mut c = 0u32;
                        for k in 1..=3i64 {
                            let mut j = idx;
                            let v = idx[a] as i64 + dir * k;
                            if v < 0 || v >= geo.dims[a] as i64 {
                                return 3; // the grid's own edge: the band's condition handles it
                            }
                            j[a] = v as usize;
                            if !active[(j[0] * ny + j[1]) * nz + j[2]] {
                                break;
                            }
                            c += 1;
                        }
                        c
                    };
                    let (l, r) = (count(-1), count(1));
                    if l < 2 && r < 2 {
                        return Err(format!("excision: a point at {:?} has fewer than two evolved neighbours on both sides (sphere radius {} too small for spacing {})", geo.point(ix, iy, iz), ex.radius, geo.h));
                    }
                    code |= l << (4 * a) | r << (4 * a + 2);
                }
                codes[p] = code;
            }
        }
    }
    Ok(codes)
}

/// One excised point to refill: its index and the extrapolation's sources (four points along an axis) and weights.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Refill {
    pub point: usize,
    pub src: [usize; 4],
    pub w: [f64; 4],
}

/// The Lagrange weights at 0 of the nodes k0, k0 + 1, k0 + 2, k0 + 3 (the operations of `gh_weights` on the GPU).
pub fn weights(k0: usize) -> [f64; 4] {
    let x: [f64; 4] = std::array::from_fn(|j| (k0 + j) as f64);
    let mut w = [0.0; 4];
    for j in 0..4 {
        let mut v = 1.0;
        for l in 0..4 {
            if l != j {
                v *= (0.0 - x[l]) / (x[j] - x[l]);
            }
        }
        w[j] = v;
    }
    w
}

/// The excised points to refill (shell 4√3 h deep) with their sources, in point order.
pub fn refills(geo: &Geometry, ex: &Excision, codes: &[u32]) -> Vec<Refill> {
    let [_, ny, nz] = geo.dims;
    let depth = 4.0 * 3f64.sqrt() * geo.h;
    let mut out = Vec::new();
    for p in 0..geo.npts() {
        if codes[p] & ACTIVE != 0 {
            continue;
        }
        let idx = [p / (ny * nz), (p / nz) % ny, p % nz];
        let x = geo.point(idx[0], idx[1], idx[2]);
        let d = [x[0] - ex.centre[0], x[1] - ex.centre[1], x[2] - ex.centre[2]];
        let r = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        // (a spheroid: every excised point with sources within reach)
        if ex.spin == 0.0 && r <= ex.radius - depth {
            continue;
        }
        let mut a = 0;
        for k in 1..3 {
            if d[k].abs() > d[a].abs() {
                a = k;
            }
        }
        let s: i64 = if d[a] >= 0.0 { 1 } else { -1 };
        let at = |k: i64| -> Option<usize> {
            let v = idx[a] as i64 + s * k;
            if v < 0 || v >= geo.dims[a] as i64 {
                return None;
            }
            let mut j = idx;
            j[a] = v as usize;
            Some((j[0] * ny + j[1]) * nz + j[2])
        };
        let Some(k0) = (1..=8).find(|&k| at(k).is_some_and(|q| codes[q] & ACTIVE != 0)) else { continue };
        let src: Option<Vec<usize>> = (0..4).map(|j| at(k0 + j).filter(|&q| codes[q] & ACTIVE != 0)).collect();
        if let Some(src) = src {
            out.push(Refill { point: p, src: [src[0], src[1], src[2], src[3]], w: weights(k0 as usize) });
        }
    }
    out
}

/// Refill the excised shell of `data` (`stride` values per point).
pub fn apply_refills(data: &mut [f64], stride: usize, refills: &[Refill]) {
    for r in refills {
        for f in 0..stride {
            let v = r.w[0] * data[r.src[0] * stride + f] + r.w[1] * data[r.src[1] * stride + f] + r.w[2] * data[r.src[2] * stride + f] + r.w[3] * data[r.src[3] * stride + f];
            data[r.point * stride + f] = v;
        }
    }
}

#[cfg(test)]
#[path = "excision_tests.rs"]
mod tests;
