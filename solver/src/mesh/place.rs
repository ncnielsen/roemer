//! The places of refinement boxes in whole numbers, and what is decided with them: whether a box fits its parent, whether two boxes
//! overlap, which points coincide. A box's `n` counts its points per side.

/// A box's centre, counted from the centre of the coarsest box in whole cells of the level above it (zero for the coarsest box itself).
pub type Cells = [i64; 3];

/// Box `child`'s centre counted from its parent's, in cells of the parent.
pub fn offset(child: Cells, parent: Cells) -> Cells {
    std::array::from_fn(|a| child[a] - 2 * parent[a])
}

/// Box `c`'s centre after a move by `by` cells of its parent.
pub fn moved(c: Cells, by: Cells) -> Cells {
    std::array::from_fn(|a| c[a] + by[a])
}

/// The whole cells of spacing `h` nearest to the way from `from` to `to`.
pub fn nearest(from: [f64; 3], to: [f64; 3], h: f64) -> Cells {
    std::array::from_fn(|a| ((to[a] - from[a]) / h).round() as i64)
}

/// The place of a box centred on `origin` whose parent (spacing `h`) is centred on `up` and lies at `parent`; None if `origin` is not on a
/// point of the parent's lattice (to 10⁻⁹ cells, and the rounding of the two positions).
pub fn read(origin: [f64; 3], up: [f64; 3], parent: Cells, h: f64) -> Option<Cells> {
    let d = nearest(up, origin, h);
    let on = |a: usize| {
        let rounding = 4.0 * f64::EPSILON * (origin[a].abs() + up[a].abs()) / h;
        ((origin[a] - up[a]) / h - d[a] as f64).abs() <= 1e-9 + rounding
    };
    (0..3).all(on).then(|| std::array::from_fn(|a| 2 * parent[a] + d[a]))
}

/// Whether a box lies inside its parent, `margin` cells of it or more from its faces; `d`: its [`offset`].
pub fn fits(n: usize, d: Cells, parent_n: usize, margin: usize) -> bool {
    // in quarters of a parent's cell
    d.iter().all(|d| 4 * d.abs() + n as i64 - 1 + 4 * margin as i64 <= 2 * (parent_n as i64 - 1))
}

/// Whether two boxes of one level (closed cubes) overlap.
pub fn overlap(a: Cells, a_n: usize, b: Cells, b_n: usize) -> bool {
    (0..3).all(|k| 4 * (a[k] - b[k]).abs() <= (a_n + b_n) as i64 - 2)
}

/// The parent's point that coincides with point 0 of its child; `d`: the child's [`offset`].
pub fn first_point(parent_n: usize, n: usize, d: Cells) -> Cells {
    d.map(|d| ((parent_n - 1) / 2) as i64 + d - ((n - 1) / 4) as i64)
}

/// Point 0 of box `a` counted in the points of box `b` of the same level.
pub fn between(a: Cells, a_n: usize, b: Cells, b_n: usize) -> Cells {
    std::array::from_fn(|k| 2 * (a[k] - b[k]) + ((b_n - 1) / 2) as i64 - ((a_n - 1) / 2) as i64)
}

/// Point `i` of a box in another of `n` points, if that one holds it; `from`: [`between`] the two.
pub fn point_in(i: [usize; 3], from: Cells, n: usize) -> Option<[usize; 3]> {
    let at: Cells = std::array::from_fn(|a| i[a] as i64 + from[a]);
    at.iter().all(|&v| v >= 0 && (v as usize) < n).then(|| at.map(|v| v as usize))
}

#[cfg(test)]
mod tests;
