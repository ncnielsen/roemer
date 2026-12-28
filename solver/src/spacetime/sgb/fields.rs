//! What the `fields` observer of a scalar–Gauss–Bonnet run ([`super::run::fields`]) writes: the scalar φ and the lapse on the boxes, on a plane or the
//! whole box, as XDMF + HDF5 files for visualisations ([`crate::analysis::fields_output`], whose files and keys it shares:
//! `fields`, `levels`, `stride`, `precision`, `plane`, `plane_at`).
//!
//! `phi` is the evolved scalar, `alpha` the lapse of g_ab (α² = β_i β^i − g_tt). Excised points are written as NaN.

use super::grid::{G, PHI};
use crate::analysis::fields_output::{Block, FieldsObserver};
use crate::spacetime::gh::GhGrid;

/// The fields of a scalar–Gauss–Bonnet run.
pub const FIELDS: [&str; 2] = ["phi", "alpha"];

/// The lapse of the ten components g_ab (tt, tx, ty, tz, xx, xy, xz, yy, yz, zz).
pub fn lapse(g: &[f64]) -> f64 {
    crate::fields::superradiance::Background::new(g, &[[0.0; 10]; 3]).alpha
}

/// Box `g` of level `level`, every `stride`-th point, z slowest; with a plane the layer of points nearest to it
/// (`None` if the plane misses the box).
pub(crate) fn block(writer: &FieldsObserver, level: usize, g: &GhGrid) -> Option<Block> {
    let spec = &writer.spec;
    let dims = g.dims();
    let x00 = g.point(0, 0, 0);
    let cut = writer.cut(dims, |a, at| (at - x00[a]) / g.h(), false)?;
    let nf = g.raw().len() / (dims[0] * dims[1] * dims[2]);
    let data = spec
        .fields
        .iter()
        .map(|f| {
            let value = |[ix, iy, iz]: [usize; 3]| {
                let p = g.index(ix, iy, iz);
                let u = &g.raw()[p * nf..(p + 1) * nf];
                match (g.active(p), f.as_str()) {
                    (false, _) => f64::NAN,
                    (true, "phi") => u[PHI],
                    (true, _) => lapse(&u[G..G + 10]),
                }
            };
            (f.clone(), cut.points().map(value).collect())
        })
        .collect();
    let [ix, iy, iz] = cut.first();
    Some(Block { level, index: 0, x0: g.point(ix, iy, iz), dx: g.h() * spec.stride as f64, dims: cut.dims(), data })
}

#[cfg(test)]
#[path = "fields_tests.rs"]
mod tests;
