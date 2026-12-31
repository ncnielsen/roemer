//! The points of a run file's boxes at which imported data are needed: what `roemer lorene-points` and `roemer fuka-points` write
//! ([`crate::initial_data::lorene::write_points`]) and the exporters evaluate.

use super::runfile::RunFile;
use super::runner::{check_refined_stars, layout, refined_fluid_run};
use crate::initial_data::lorene::{cell_centres, key};

/// The grid points of every box of `rf`'s initial layout, global coordinates, each once; for a run whose fluid
/// lives on the cells of refined boxes ([`refined_fluid_run`]: `[grid] levels > 1`) also the
/// centres of every box's cells (ghost cells included), where the fluid's primitives are taken
/// ([`crate::hydro::fluid_cells::CellFluid::new`]). One-level runs: the points only, as before.
///
/// Boxes that follow the stars (`[grid.chains]`, `[grid.follow]`) are laid out about the centres of the run file's
/// `[[initial_data.star_centre]]` entries, as `kind = "stars"` lays them out about its stars.
pub fn points_of(rf: &RunFile) -> Result<Vec<[f64; 3]>, String> {
    if refined_fluid_run(rf) {
        check_refined_stars(rf)?;
    }
    let r = layout(rf)?;
    let mut seen = std::collections::HashSet::new();
    let mut pts = Vec::new();
    for node in r.levels.iter().flatten() {
        let n = node.grid.n();
        let o = node.origin;
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let p = node.grid.point(ix, iy, iz);
                    let x = [p[0] + o[0], p[1] + o[1], p[2] + o[2]];
                    if seen.insert(key(x)) {
                        pts.push(x);
                    }
                }
            }
        }
    }
    if refined_fluid_run(rf) {
        for node in r.levels.iter().flatten() {
            for x in cell_centres(node.grid.n() - 1, node.grid.h(), node.origin) {
                if seen.insert(key(x)) {
                    pts.push(x);
                }
            }
        }
    }
    Ok(pts)
}
