//! How a finer box takes values from its parent between the parent's points (run-file key `[evolution] join_order`): its band at every
//! stage, and the points it newly covers when it moves, merges or is made anew. Tensor-product Lagrange interpolation on 4 points per
//! axis (cubic, exact to degree 3) or on 6 (exact to degree 5), centred on the cell the point lies in. The interpolation in time and the
//! way back (the parent takes the child's values at common points) are the same for both. [`Edges`] has the choices about the way back.

use crate::analysis::sphere::{axis_stencil, interpolate};
use crate::mesh::grid::BAND;

/// Points per axis of the interpolation from a parent box: the order of its error.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum JoinOrder {
    /// Four points per axis: cubic, the default.
    #[default]
    Four,
    /// Six points per axis: of degree five.
    Six,
}

/// The most points per axis of any order.
pub(crate) const MOST: usize = 6;

impl JoinOrder {
    /// The order `n` (4 or 6).
    pub fn of(n: usize) -> Option<Self> {
        [Self::Four, Self::Six].into_iter().find(|o| o.points() == n)
    }

    /// Points per axis.
    pub fn points(self) -> usize {
        match self {
            Self::Four => 4,
            Self::Six => 6,
        }
    }

    /// The cells of the parent between a box's face and its parent's: with fewer the stencils of the box's band would read the outer three
    /// points of the parent, which are themselves interpolated (or the outer boundary).
    pub fn margin(self) -> usize {
        self.margin_beside(BAND)
    }

    /// [`Self::margin`] where the outer `band` points of the parent are interpolated or belong to the outer boundary.
    pub(crate) fn margin_beside(self, band: usize) -> usize {
        self.points() / 2 - 1 + band
    }

    /// Along one axis of a box of `n` points, spacing `h` (coordinates about its centre): the first point of the stencil for `x`, and its
    /// weights (the first [`Self::points`] of them). None if the stencil would leave the box.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn stencil(self, x: f64, n: usize, h: f64) -> Option<(usize, [f64; MOST])> {
        let mut w = [0.0; MOST];
        match self {
            Self::Four => {
                let (base, four) = axis_stencil(x, n, h)?;
                w[..4].copy_from_slice(&four);
                Some((base, w))
            }
            Self::Six => {
                let s = x / h + 0.5 * (n as f64 - 1.0);
                let i0 = s.floor();
                // points i0 − 2 … i0 + 3
                if !(i0 >= 2.0 && i0 + 3.0 <= (n - 1) as f64) {
                    return None;
                }
                Some((i0 as usize - 2, lagrange6(s - i0)))
            }
        }
    }

    /// The value at `x` of field `f` of `state` (a box of `n` points, spacing `h`, `st` values per point).
    pub(crate) fn interpolate(self, state: &[f64], n: usize, h: f64, st: usize, f: usize, x: [f64; 3]) -> Option<f64> {
        match self {
            Self::Four => interpolate(state, n, h, st, f, x).ok(),
            Self::Six => {
                let mut v = [0.0];
                self.sum(&self.stencils(x, n, h)?, &state[f..], n, st, &mut v);
                Some(v[0])
            }
        }
    }

    /// The values at `x` of the first `out.len()` fields: [`Self::interpolate`] with the stencils found once.
    pub(crate) fn interpolate_all(self, state: &[f64], n: usize, h: f64, st: usize, x: [f64; 3], out: &mut [f64]) -> Option<()> {
        self.sum(&self.stencils(x, n, h)?, state, n, st, out);
        Some(())
    }

    fn stencils(self, x: [f64; 3], n: usize, h: f64) -> Option<[(usize, [f64; MOST]); 3]> {
        Some([self.stencil(x[0], n, h)?, self.stencil(x[1], n, h)?, self.stencil(x[2], n, h)?])
    }

    /// (The sums of [`interpolate`] and of the card's `rf_interp`, in their order, for several fields side by side.)
    fn sum(self, [(bx, wx), (by, wy), (bz, wz)]: &[(usize, [f64; MOST]); 3], state: &[f64], n: usize, st: usize, out: &mut [f64]) {
        const SIDE: usize = 32;
        let w = self.points();
        let add = |to: &mut [f64], w: f64, v: &[f64]| to.iter_mut().zip(v).for_each(|(t, v)| *t += w * v);
        for (k, out) in out.chunks_mut(SIDE).enumerate() {
            let (f, nf) = (k * SIDE, out.len());
            let (mut plane, mut row) = ([0.0; SIDE], [0.0; SIDE]);
            let (plane, row) = (&mut plane[..nf], &mut row[..nf]);
            out.fill(0.0);
            for a in 0..w {
                plane.fill(0.0);
                for b in 0..w {
                    let first = ((bx + a) * n + by + b) * n + bz;
                    row.fill(0.0);
                    for c in 0..w {
                        add(row, wz[c], &state[(first + c) * st + f..][..nf]);
                    }
                    add(plane, wy[b], row);
                }
                add(out, wx[a], plane);
            }
        }
    }

    /// Why a box (half-width `hc`, centre `origin`) of level `l` is refused in a parent of spacing `hp`.
    pub(crate) fn too_near(self, l: usize, hc: f64, origin: [f64; 3], hp: f64) -> String {
        self.too_near_beside(BAND, l, hc, origin, hp)
    }

    /// [`Self::too_near`] with the margin [`Self::margin_beside`] `band`.
    pub(crate) fn too_near_beside(self, band: usize, l: usize, hc: f64, origin: [f64; 3], hp: f64) -> String {
        let (p, m) = (self.points(), self.margin_beside(band));
        format!(
            "[evolution] join_order = {p}: the box of level {l} (half-width {hc}, centre {origin:?}) must lie {m} cells ({}) inside its box of level {}, whose points its interpolation reads: make level {} larger or level {l} smaller{}",
            m as f64 * hp,
            l - 1,
            l - 1,
            if self == Self::Four { String::new() } else { format!(", or use join_order = 4, which needs {} cells", Self::Four.margin_beside(band)) }
        )
    }
}

/// What a parent takes back from its boxes, and what their edges make of it (run-file keys `[evolution] join_uncopied` and `join_refill`).
///
/// ```
/// use roemer_core::mesh::join::Edges;
/// let mut edges = Edges::default();
/// edges.uncopied = 0;
/// assert_eq!((Edges::default().copied_from(), edges.copied_from()), (6, 4));
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct Edges {
    /// Layers of the parent's points, counted from the box's edge inwards, that keep their own values (1).
    pub uncopied: usize,
    /// Fill the box's edge once more when its parent has taken the values of all its boxes (false).
    pub refill: bool,
}

impl Default for Edges {
    fn default() -> Self {
        Self { uncopied: 1, refill: false }
    }
}

impl Edges {
    /// The most layers that may be left out.
    pub const MOST_UNCOPIED: usize = 8;

    /// Points at each face of a box that are filled from its parent.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn width(self) -> usize {
        BAND
    }

    /// The first point of a box, counted from its face, that its parent takes (an even number: these lie on the parent's points).
    pub fn copied_from(self) -> usize {
        2 * self.width().div_ceil(2) + 2 * self.uncopied
    }

    /// Whether filling the edge again can change it: whether its interpolation of order `join` reads a point that the parent took from the
    /// box. (A box beside it is too far away for that.)
    pub fn refill_acts(self, join: JoinOrder) -> bool {
        // (the innermost filled point that lies between two of the parent's has this many of the parent's points to its inner side)
        self.uncopied + 1 < join.points() / 2
    }

    /// An error that names the first choice that is not the default, for `what`, which has the default only.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn only_default(self, what: &str) -> Result<(), String> {
        let key = match self {
            e if e.uncopied != Self::default().uncopied => format!("join_uncopied = {}", e.uncopied),
            e if e.refill => "join_refill = true".to_string(),
            _ => return Ok(()),
        };
        Err(format!("[evolution] {key} is not available {what}: leave it out"))
    }

    /// Whether the choices can be used with order `join`; the error says why not.
    pub(crate) fn check(self, join: JoinOrder) -> Result<(), String> {
        if self.uncopied > Self::MOST_UNCOPIED {
            return Err(format!("[evolution] join_uncopied = {}: a whole number from 0 to {}", self.uncopied, Self::MOST_UNCOPIED));
        }
        if self.refill && !self.refill_acts(join) {
            let most = join.points() / 2 - 2;
            return Err(format!(
                "[evolution] join_refill = true has no effect with join_order = {} and join_uncopied = {} (the edge of a box reads no value that its parent took from it): leave it out, or use join_uncopied {}{}",
                join.points(),
                self.uncopied,
                if most == 0 { "= 0".to_string() } else { format!("≤ {most}") },
                if join == JoinOrder::Four && self.uncopied == 1 { ", or join_order = 6" } else { "" }
            ));
        }
        Ok(())
    }

    /// Why a box of `n` points of level `l` is refused, if its parent would take nothing from it. (With the default a small box is taken as it is.)
    pub(crate) fn takes_something(self, l: usize, n: usize) -> Result<(), String> {
        if self == Self::default() || n > 2 * self.copied_from() {
            return Ok(());
        }
        Err(format!(
            "[evolution] join_uncopied = {}: the box of level {l} has {n} points per side, and its parent would take none of them; it needs {} or more",
            self.uncopied,
            2 * self.copied_from() + 1
        ))
    }
}

/// The weights of the points −2 … 3 for a point `t` ∈ [0, 1) from point 0 (exactly 0 and 1 at t = 0).
fn lagrange6(t: f64) -> [f64; 6] {
    let [a, b, c, d, e, f] = [t + 2.0, t + 1.0, t, t - 1.0, t - 2.0, t - 3.0];
    [
        -b * c * d * e * f / 120.0,
        a * c * d * e * f / 24.0,
        -a * b * d * e * f / 12.0,
        a * b * c * e * f / 12.0,
        -a * b * c * d * f / 24.0,
        a * b * c * d * e / 120.0,
    ]
}

#[cfg(test)]
mod tests;
