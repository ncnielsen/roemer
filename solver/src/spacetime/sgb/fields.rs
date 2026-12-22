//! The `fields` observer of a scalar–Gauss–Bonnet run: the scalar φ and the lapse on the boxes, on a plane or the
//! whole box, as XDMF + HDF5 files for visualisations ([`crate::analysis::fields_output`], whose files and keys it shares:
//! `fields`, `levels`, `stride`, `precision`, `plane`, `plane_at`).
//!
//! `phi` is the evolved scalar, `alpha` the lapse of g_ab (α² = β_i β^i − g_tt). Excised points are written as NaN.

use super::grid::{G, PHI};
use super::run::SgbSystem;
use crate::analysis::fields_output::{Block, FieldsObserver, FieldsSpec};
use crate::run::runfile::ObserveSpec;
use crate::run::system::Need;
use crate::run::{ObserveCx, Observer, SystemView};
use crate::spacetime::gh::GhGrid;
use std::path::Path;

/// The fields of a scalar–Gauss–Bonnet run.
pub const FIELDS: [&str; 2] = ["phi", "alpha"];

/// The keys of a `fields` observer of a run of `levels` levels.
pub fn parse(o: &ObserveSpec, levels: usize) -> Result<FieldsSpec, String> {
    FieldsSpec::parse_with(o, levels, &FIELDS, &|f| {
        if FIELDS.contains(&f) {
            Ok(())
        } else {
            Err(format!("fields observer: unknown field '{f}' of a scalar–Gauss–Bonnet run (one of {})", FIELDS.join(", ")))
        }
    })
}

/// The lapse of the ten components g_ab (tt, tx, ty, tz, xx, xy, xz, yy, yz, zz).
pub fn lapse(g: &[f64]) -> f64 {
    crate::fields::superradiance::Background::new(g, &[[0.0; 10]; 3]).alpha
}

/// The observer: the shared writer and the sampling of the nested boxes (one per level, centred on the hole).
pub struct Fields {
    writer: FieldsObserver,
}

impl Fields {
    pub fn new(o: &ObserveSpec, levels: usize, series: &str, run_name: &str, out_dir: &Path) -> Result<Self, String> {
        Ok(Self { writer: FieldsObserver::with_spec(parse(o, levels)?, series, run_name, out_dir, [0.0; 3]) })
    }

    pub fn declare(&self, out: &mut crate::run::output::RunOutput) {
        self.writer.declare(out);
    }

    /// Box `g` of level `level`, every `stride`-th point, z slowest; with a plane the layer of points nearest to it
    /// (`None` if the plane misses the box).
    pub(crate) fn block(&self, level: usize, g: &GhGrid) -> Option<Block> {
        let spec = &self.writer.spec;
        let dims = g.dims();
        let x00 = g.point(0, 0, 0);
        let mut idx: [Vec<usize>; 3] = std::array::from_fn(|a| (0..dims[a]).step_by(spec.stride).collect());
        if let Some((a, at)) = spec.plane {
            let k = ((at.unwrap_or(self.writer.centre[a]) - x00[a]) / g.h()).round();
            if k < 0.0 || k > (dims[a] - 1) as f64 {
                return None;
            }
            idx[a] = vec![k as usize];
        }
        let nf = g.raw().len() / (dims[0] * dims[1] * dims[2]);
        let data = spec
            .fields
            .iter()
            .map(|f| {
                let mut v = Vec::with_capacity(idx[0].len() * idx[1].len() * idx[2].len());
                for &iz in &idx[2] {
                    for &iy in &idx[1] {
                        for &ix in &idx[0] {
                            let p = g.index(ix, iy, iz);
                            let u = &g.raw()[p * nf..(p + 1) * nf];
                            v.push(match (g.active(p), f.as_str()) {
                                (false, _) => f64::NAN,
                                (true, "phi") => u[PHI],
                                (true, _) => lapse(&u[G..G + 10]),
                            });
                        }
                    }
                }
                (f.clone(), v)
            })
            .collect();
        let x0 = g.point(idx[0][0], idx[1][0], idx[2][0]);
        Some(Block { level, index: 0, x0, dx: g.h() * spec.stride as f64, dims: std::array::from_fn(|a| idx[a].len()), data })
    }
}

impl Observer for Fields {
    fn needs(&self) -> Need {
        Need::All
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> Result<Option<Vec<f64>>, String> {
        let sys: &SgbSystem = match cx.view {
            SystemView::Ext(a) => a.downcast_ref::<SgbSystem>().ok_or("a scalar–Gauss–Bonnet observer on another system")?,
            _ => return Err("observes scalar–Gauss–Bonnet runs only".into()),
        };
        let blocks: Vec<Block> = sys
            .tree
            .levels
            .iter()
            .enumerate()
            .filter(|(l, _)| self.writer.spec.levels.contains(l))
            .filter_map(|(l, nodes)| self.block(l, &nodes[0].grid))
            .collect();
        self.writer.write(cx.out, cx.t, &blocks)?;
        Ok(None)
    }
}

#[cfg(test)]
#[path = "fields_tests.rs"]
mod tests;
