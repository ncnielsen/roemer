//! How a finer box takes values from its parent between the parent's points (run-file key `[evolution] join_order`): its band at every
//! stage, and the points it newly covers when it moves, merges or is made anew. Tensor-product Lagrange interpolation on 4 points per
//! axis (cubic, exact to degree 3) or on 6 (exact to degree 5), centred on the cell the point lies in. The interpolation in time and the
//! way back (the parent takes the child's values at common points) are the same for both.

use crate::analysis::sphere::{axis_stencil, interpolate};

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
        self.points() / 2 + 2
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

    /// (The sums of [`interpolate`] and of the card's `rf_interp`, in their order.)
    fn sum(self, [(bx, wx), (by, wy), (bz, wz)]: &[(usize, [f64; MOST]); 3], state: &[f64], n: usize, st: usize, out: &mut [f64]) {
        let w = self.points();
        for (f, o) in out.iter_mut().enumerate() {
            let mut sum = 0.0;
            for a in 0..w {
                let mut sy = 0.0;
                for b in 0..w {
                    let row = ((bx + a) * n + by + b) * n + bz;
                    let mut sz = 0.0;
                    for c in 0..w {
                        sz += wz[c] * state[(row + c) * st + f];
                    }
                    sy += wy[b] * sz;
                }
                sum += wx[a] * sy;
            }
            *o = sum;
        }
    }

    /// Why a box (half-width `hc`, centre `origin`) of level `l` is refused in a parent of spacing `hp`.
    pub(crate) fn too_near(self, l: usize, hc: f64, origin: [f64; 3], hp: f64) -> String {
        let (p, m) = (self.points(), self.margin());
        format!(
            "[evolution] join_order = {p}: the box of level {l} (half-width {hc}, centre {origin:?}) must lie {m} cells ({}) inside its box of level {}, whose points its interpolation reads: make level {} larger or level {l} smaller{}",
            m as f64 * hp,
            l - 1,
            l - 1,
            if self == Self::Four { "" } else { ", or use join_order = 4, which needs 4 cells" }
        )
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
