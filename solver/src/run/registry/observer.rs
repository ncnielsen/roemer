//! Observers of extensions: the trait [`Observer`] and what it sees, the [`View`]. A view reads the boxes as the run holds them on its first
//! computer, whole, wherever they are computed; so no value depends on how a run is spread over cards and computers.

use crate::analysis::sampler::{Fluid, Place, Sampler};
use crate::analysis::sphere::{axis_stencil, SphereNode, SphereQuadrature};
use crate::hydro::fluid3d::Prim5;
use crate::run::{Need, ObserveCx, Restore, StepObserver};
use crate::spacetime::z4c_grid::Z4cBoundary;
use crate::spacetime::z4c::{det, to_adm, Z4cPoint, Z4C_FIELDS, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GT, Z_KHAT, Z_THETA};
use rayon::prelude::*;
use std::borrow::Cow;
use std::sync::OnceLock;

/// An extension's observer. It has the columns that [`BuiltObserver`](super::BuiltObserver) names, and is asked at the times of `every` in the
/// run file.
pub trait Observer: Send {
    /// One observation at the time `t`: a row for its series, one number for each column; `None`: no row this time.
    fn observe(&mut self, t: f64, view: &View) -> crate::Result<Option<Vec<f64>>>;
    /// Whether it also works at every step, with [`Self::step`]. A run on a card brings its whole state to the processor for that.
    fn each_step(&self) -> bool {
        false
    }
    /// The work of a step, at its time `t`, before an observation at the same time ([`Self::each_step`]).
    fn step(&mut self, _t: f64, _view: &View) -> crate::Result<()> {
        Ok(())
    }
    /// After the work of a step: a reason to end the run here. Its output is then complete, and the reason is in the output's attribute
    /// `result`.
    fn stop_request(&mut self) -> Option<String> {
        None
    }
    /// What a checkpoint must hold for the observer to go on with the same values.
    fn save(&self) -> Vec<f64> {
        Vec::new()
    }
    /// Take over what [`Self::save`] gave.
    fn restore(&mut self, _saved: &[f64]) -> crate::Result<()> {
        Ok(())
    }
}

/// The state of the run at a point.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct Point<'a> {
    /// The place, in the coordinates of the run.
    pub x: [f64; 3],
    /// The spatial metric γ_ij: xx, xy, xz, yy, yz, zz.
    pub gamma: [f64; 6],
    /// The extrinsic curvature K_ij, in the same order.
    pub k: [f64; 6],
    /// The lapse α.
    pub lapse: f64,
    /// The shift β^i.
    pub shift: [f64; 3],
    /// The fields of the matter that the boxes carry, in the order of its
    /// [`field_names`](crate::spacetime::matter::Matter::field_names).
    pub matter: &'a [f64],
    /// The fluid's rest-mass density, pressure and velocity v^i, 0 without a fluid. A fluid that lives in the cells between the points is
    /// averaged to them.
    pub density: f64,
    pub pressure: f64,
    pub velocity: [f64; 3],
}

impl Point<'_> {
    /// √γ, with which a sum becomes one over the proper volume.
    pub fn sqrt_det(&self) -> f64 {
        det(&self.gamma).sqrt()
    }
}

/// The run as an observer sees it: refinement levels, each with one box or several. Levels count from 0, the coarsest. What is measured is a
/// function of a [`Point`], such as `|p| p.lapse` or `|p| p.matter[0].abs()`. Every value is the same, to the last bit, on a processor with any
/// number of threads, on a card and on several.
pub struct View<'a> {
    boxes: Sampler<'a>,
    /// The fluid at the points of each box, once it is asked for.
    fluid: Vec<Vec<OnceLock<Cow<'a, [Prim5]>>>>,
    tracked: &'a [[f64; 3]],
    dt: f64,
}

impl<'a> View<'a> {
    fn new(boxes: Sampler<'a>, tracked: &'a [[f64; 3]], dt: f64) -> Self {
        let fluid = (0..boxes.levels()).map(|l| boxes.level(l).iter().map(|_| OnceLock::new()).collect()).collect();
        Self { boxes, fluid, tracked, dt }
    }

    /// How many levels there are.
    pub fn levels(&self) -> usize {
        self.boxes.levels()
    }
    /// The finest level.
    pub fn finest(&self) -> usize {
        self.levels() - 1
    }
    /// The spacing of the points on a level.
    pub fn spacing(&self, level: usize) -> f64 {
        self.boxes.level(level)[0].grid.h()
    }
    /// The step of the coarsest level.
    pub fn dt(&self) -> f64 {
        self.dt
    }
    /// The middle of the grid, `[grid] centre`.
    pub fn centre(&self) -> [f64; 3] {
        self.boxes.centre
    }
    /// The bodies that the run follows, at their present places: punctures, or stars that boxes or an observer follow.
    pub fn tracked(&self) -> &[[f64; 3]] {
        self.tracked
    }

    /// `f` at the place `x`, interpolated with cubics from the points round it, on the finest box that has them. On a point of the grid it is the
    /// value there. An error if `x` lies outside the grid or next to its edge.
    pub fn sample(&self, x: [f64; 3], f: impl Fn(&Point) -> f64) -> crate::Result<f64> {
        let (b, [(bx, wx), (by, wy), (bz, wz)]) = self.place_of(x).ok_or_else(|| format!("{x:?} lies outside the grid, or within two points of its edge"))?;
        let points = self.points_of(b);
        let mut sum = 0.0;
        for (i, wx) in wx.iter().enumerate() {
            for (j, wy) in wy.iter().enumerate() {
                for (k, wz) in wz.iter().enumerate() {
                    let w = wx * wy * wz;
                    // (a point without weight need not be finite)
                    if w != 0.0 {
                        sum += w * f(&points.at(bx + i, by + j, bz + k));
                    }
                }
            }
        }
        Ok(sum)
    }

    /// The box from which the place `x` is interpolated, the finest that has the points round it, with the first point and the weights along each
    /// axis.
    fn place_of(&self, x: [f64; 3]) -> Option<(&Place<'a>, [(usize, [f64; 4]); 3])> {
        (0..self.levels()).rev().flat_map(|l| self.boxes.level(l)).find_map(|b| {
            let (at, n, h) = (b.local(x), b.grid.n(), b.grid.h());
            let [Some(x), Some(y), Some(z)] = at.map(|c| axis_stencil(c, n, h)) else { return None };
            Some((b, [x, y, z]))
        })
    }

    /// `f` on the sphere of coordinate radius `radius` about [`Self::centre`], as [`Self::sample`] finds it at `n_theta` × 2 `n_theta` places:
    /// the places with their weights, and the values. The sphere integrates them over the solid angle and takes their modes
    /// ([`SphereQuadrature::project`]).
    pub fn sphere(&self, radius: f64, n_theta: usize, f: impl Fn(&Point) -> f64 + Sync) -> crate::Result<(SphereQuadrature, Vec<f64>)> {
        if !(radius > 0.0 && radius.is_finite() && n_theta > 0) {
            return Err(format!("a sphere of radius {radius} with {n_theta} rings").into());
        }
        let sphere = SphereQuadrature::new(radius, n_theta);
        let place = |q: &SphereNode| std::array::from_fn(|a| q.x[a] + self.centre()[a]);
        // the fluid of the boxes that the sphere meets, once, before the threads ask for it
        for (b, _) in sphere.nodes.iter().filter_map(|q| self.place_of(place(q))) {
            self.points_of(b);
        }
        let values: Vec<crate::Result<f64>> = sphere.nodes.par_iter().map(|q| self.sample(place(q), &f)).collect();
        let values = values.into_iter().collect::<crate::Result<_>>()?;
        Ok((sphere, values))
    }

    /// The largest value of `f` on the points of a level; not a number if one of them is not. For the smallest take that of −f.
    pub fn max(&self, level: usize, f: impl Fn(&Point) -> f64 + Sync) -> f64 {
        let larger = |a: f64, b: f64| if a.is_nan() || b.is_nan() { f64::NAN } else { a.max(b) };
        self.boxes.level(level).iter().fold(f64::NEG_INFINITY, |m, b| {
            let (points, [nx, ny, nz]) = (self.points_of(b), b.grid.dims());
            let slab = |ix: usize| (0..ny * nz).fold(f64::NEG_INFINITY, |m, p| larger(m, f(&points.at(ix, p / nz, p % nz))));
            (0..nx).into_par_iter().map(slab).collect::<Vec<_>>().into_iter().fold(m, larger)
        })
    }

    /// ∫ f d³x over the boxes of a level: the sum over its points of `f` times the volume that belongs to the point. Take f times
    /// [`Point::sqrt_det`] for the proper volume.
    pub fn sum(&self, level: usize, f: impl Fn(&Point) -> f64 + Sync) -> f64 {
        self.add(level, false, &f)
    }

    /// ∫ f d³x over the whole grid, each place counted once, on the finest level that has it.
    pub fn total(&self, f: impl Fn(&Point) -> f64 + Sync) -> f64 {
        (0..self.levels()).map(|l| self.add(l, true, &f)).fold(0.0, |a, b| a + b)
    }

    /// [`Self::sum`], with `uncovered` only over what the next finer level does not cover. The volume of a point is made of eight parts, one towards
    /// each corner; a part belongs to the first box that holds it. Each slab of a box is added up by itself, then the slabs in their order.
    fn add(&self, level: usize, uncovered: bool, f: &(impl Fn(&Point) -> f64 + Sync)) -> f64 {
        let boxes = self.boxes.level(level);
        let finer = if uncovered && level < self.finest() { self.boxes.level(level + 1) } else { &[] };
        let mut total = 0.0;
        for (i, b) in boxes.iter().enumerate() {
            let (points, [nx, ny, nz], h) = (self.points_of(b), b.grid.dims(), b.grid.h());
            let part = 0.125 * h * h * h;
            // along each axis, for both halves of each point's cell: whether it lies in the box, and in each box that takes it away
            let own = [nx, ny, nz].map(|n| (0..2 * n).map(|c| b.grid.boundary() == Z4cBoundary::Periodic || (c != 0 && c != 2 * n - 1)).collect::<Vec<_>>());
            let away: Vec<[Vec<bool>; 3]> = boxes[..i]
                .iter()
                .chain(finer)
                .map(|o| {
                    std::array::from_fn(|a| {
                        let half = |c: usize| b.grid.coord(c / 2) + b.origin[a] + if c % 2 == 0 { -0.25 * h } else { 0.25 * h };
                        (0..2 * [nx, ny, nz][a]).map(|c| (half(c) - o.origin[a]).abs() < o.half_width()).collect()
                    })
                })
                .filter(|o: &[Vec<bool>; 3]| o.iter().all(|a| a.contains(&true)))
                .collect();
            let slab = |ix: usize| {
                let mut s = 0.0;
                for iy in 0..ny {
                    for iz in 0..nz {
                        let parts = (0..8)
                            .filter(|d| {
                                let c = [2 * ix + (d >> 2), 2 * iy + (d >> 1 & 1), 2 * iz + (d & 1)];
                                (0..3).all(|a| own[a][c[a]]) && !away.iter().any(|o| (0..3).all(|a| o[a][c[a]]))
                            })
                            .count();
                        if parts > 0 {
                            s += parts as f64 * part * f(&points.at(ix, iy, iz));
                        }
                    }
                }
                s
            };
            for s in (0..nx).into_par_iter().map(slab).collect::<Vec<_>>() {
                total += s;
            }
        }
        total
    }

    fn points_of<'s>(&'s self, b: &'s Place<'a>) -> Points<'s> {
        // found outside the lock: it is parallel work, and a thread that waits for it may take up another place of the same box, whose lock it
        // would then hold itself. Two threads that ask at once both find it, with the same bits
        let fluid = b.fluid.map(|f: Fluid<'a>| {
            let kept = &self.fluid[b.level][b.index];
            if kept.get().is_none() {
                let _ = kept.set(f.primitives());
            }
            &kept.get().expect("set above")[..]
        });
        let raw = b.grid.raw();
        Points { place: b, raw, stride: raw.len() / b.grid.dims().iter().product::<usize>(), fluid }
    }
}

/// The points of a box.
#[derive(Clone, Copy)]
struct Points<'s> {
    place: &'s Place<'s>,
    raw: &'s [f64],
    stride: usize,
    fluid: Option<&'s [Prim5]>,
}

impl<'s> Points<'s> {
    fn at(&self, ix: usize, iy: usize, iz: usize) -> Point<'s> {
        let (g, [_, ny, nz]) = (self.place.grid, self.place.grid.dims());
        let p = (ix * ny + iy) * nz + iz;
        let u = &self.raw[p * self.stride..(p + 1) * self.stride];
        let (local, o) = (g.point(ix, iy, iz), self.place.origin);
        let six = |f: usize| std::array::from_fn(|c| u[f + c]);
        let (gamma, k) = to_adm(&Z4cPoint { chi: u[Z_CHI], gamma_t: six(Z_GT), k_hat: u[Z_KHAT], a_t: six(Z_AT), theta: u[Z_THETA] });
        let q = self.fluid.map_or([0.0; 5], |f| f[p]);
        Point {
            x: std::array::from_fn(|a| local[a] + o[a]),
            gamma,
            k,
            lapse: u[Z_ALPHA],
            shift: std::array::from_fn(|a| u[Z_BETA + a]),
            matter: &u[Z4C_FIELDS..],
            density: q[0],
            velocity: [q[1], q[2], q[3]],
            pressure: q[4],
        }
    }
}

/// An extension's observer in the run's loop.
pub(super) struct Viewed {
    pub observer: Box<dyn Observer>,
    /// How many columns its series has.
    pub columns: usize,
}

impl Viewed {
    fn with<T>(&mut self, cx: &ObserveCx, f: impl FnOnce(&mut dyn Observer, &View) -> crate::Result<T>) -> crate::Result<T> {
        let boxes = cx.view.sampler().ok_or("an extension's observer sees vacuum spacetime and stars, on refinement boxes or on one grid")?;
        f(self.observer.as_mut(), &View::new(boxes, &cx.shared.tracked, cx.dt))
    }
}

impl StepObserver for Viewed {
    fn needs(&self) -> Need {
        if self.observer.each_step() { Need::All } else { Need::Nothing }
    }
    fn has_every_step(&self) -> bool {
        self.observer.each_step()
    }
    fn every_step(&mut self, cx: &mut ObserveCx) -> crate::Result<()> {
        let t = cx.t;
        self.with(cx, |o, v| o.step(t, v))
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let t = cx.t;
        let row = self.with(cx, |o, v| o.observe(t, v))?;
        match &row {
            Some(r) if r.len() != self.columns => Err(format!("{}: a row of {} values for {} columns", cx.series, r.len(), self.columns).into()),
            _ => Ok(row),
        }
    }
    fn stop_request(&mut self) -> Option<String> {
        self.observer.stop_request()
    }
    fn save(&self) -> Vec<f64> {
        self.observer.save()
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> crate::Result<()> {
        self.observer.restore(v)
    }
}

#[cfg(test)]
#[path = "observer_tests.rs"]
mod tests;
