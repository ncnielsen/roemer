//! The layout rule of a superradiance run (0.13): the finest box must hold the ergoregion, with a margin.
//!
//! With the finest box's faces inside the ergoregion the field grows where a refinement interface cuts the strong
//! field just outside the horizon, a mode of the grid, not of Kerr (a = 0.99M, Mμ = 0.4, h = 0.05M, four levels:
//! finest half-width 1.7M, rms of the Gauss constraint's Z just outside the horizon growing at 0.027/M from 64M to
//! 144M; half-width 2.0M, the same run, flat to 88M; the 0.12 run at h = 0.025M with half-width 1.7M grew too).
//! The ergoregion r ≤ M + √(M² − a² cos²θ) reaches √(4M² + a²) from the axis in Kerr–Schild coordinates (at the equator,
//! where x² + y² = r² + a²); the rule asks for that plus [`MARGIN_POINTS`] points of the finest spacing on every side.

use crate::spacetime::gh::data::KerrSchild;
use crate::spacetime::gh::tree::GhTree;

/// The points of the finest box between the ergoregion and its faces, at least.
pub const MARGIN_POINTS: f64 = 4.0;

/// The ergoregion's largest coordinate distance from the hole: √(4M² + a²).
pub fn ergoregion_extent(ks: &KerrSchild) -> f64 {
    (4.0 * ks.mass * ks.mass + ks.spin * ks.spin).sqrt()
}

/// The finest box's least distance from the hole to its faces.
pub fn finest_half_width(tree: &GhTree, ks: &KerrSchild) -> f64 {
    let g = &tree.levels[tree.levels.len() - 1][0].grid;
    let d = g.dims();
    let (lo, hi) = (g.point(0, 0, 0), g.point(d[0] - 1, d[1] - 1, d[2] - 1));
    (0..3).map(|a| (ks.position[a] - lo[a]).min(hi[a] - ks.position[a])).fold(f64::INFINITY, f64::min)
}

/// Refuses a layout whose finest box does not hold the ergoregion and [`MARGIN_POINTS`] points beyond it, with the
/// number of points per side that would.
pub fn check(tree: &GhTree, ks: &KerrSchild) -> Result<(), String> {
    let g = &tree.levels[tree.levels.len() - 1][0].grid;
    let h = g.h();
    let need = ergoregion_extent(ks) + MARGIN_POINTS * h;
    let have = finest_half_width(tree, ks);
    if have + 1e-9 * h >= need {
        return Ok(());
    }
    // boxes have 4k + 1 points
    let mut n = 2 * (need / h).ceil() as usize + 1;
    while (n - 1) % 4 != 0 {
        n += 1;
    }
    Err(format!(
        "the finest box (half-width {have:.3}M at spacing {h}M) must hold the ergoregion ({:.3}M at spin {}) and {MARGIN_POINTS} points beyond it, {need:.3}M: use at least {n} points per side",
        ergoregion_extent(ks),
        ks.spin
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fields::superradiance::flat;
    use crate::spacetime::gh::grid::GhBoundary;

    fn layout(n: usize, hf: f64, levels: usize) -> GhTree {
        GhTree::nested_with(n, hf * (1u64 << (levels - 1)) as f64, levels, [0.0; 3], GhBoundary::Fixed, &flat()).unwrap()
    }

    /// The layout that grew (h = 0.05M, 69 points, half-width 1.7M) is refused, and so is 81 points (2.0M, below
    /// 2.23M + 0.2M); the number of points the message names is accepted, and four fewer are not.
    #[test]
    fn the_finest_box_must_hold_the_ergoregion() {
        let ks = KerrSchild { mass: 1.0, spin: 0.99, position: [0.0; 3], velocity: [0.0; 3] };
        assert!((finest_half_width(&layout(69, 0.05, 4), &ks) - 1.7).abs() < 1e-12);
        let e = check(&layout(69, 0.05, 4), &ks).unwrap_err();
        assert!(e.contains("ergoregion") && e.contains("at least 101 points"), "{e}");
        assert!(check(&layout(81, 0.05, 4), &ks).is_err());
        assert!(check(&layout(101, 0.05, 4), &ks).is_ok());
        assert!(check(&layout(97, 0.05, 4), &ks).is_err());
        // without spin the ergoregion is the horizon's sphere, 2M
        let s = KerrSchild { spin: 0.0, ..ks };
        assert!((ergoregion_extent(&s) - 2.0).abs() < 1e-15);
        assert!(check(&layout(97, 0.05, 4), &s).is_ok());
    }
}
