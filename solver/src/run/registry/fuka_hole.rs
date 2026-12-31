//! `[initial_data] kind = "fuka_hole"`: its keys read into a [`HoleSpec`], the points at which FUKA's data are needed, and the data as initial data
//! of the registry.

use super::{keys::Keys, table as rows, FillCx, InitialData, PointState};
use crate::initial_data::fuka_hole::{shell_points, HoleData, HoleSpec, FUKA_HOLE};
use crate::mesh::refinement_tree::RefinedTree;
use crate::run::import_points::points_of;
use crate::run::runfile::{InitialDataSpec, RunFile};
use crate::run::runner::layout;

impl HoleSpec {
    /// From the `[initial_data]` table as the reader keeps it (without `kind`; with `gauge_from_data`).
    pub fn from_table(t: &toml::Table) -> Result<Self, String> {
        let mut t = t.clone();
        let gauge_from_data = t.remove("gauge_from_data").and_then(|v| v.as_bool()).unwrap_or(true);
        let k = Keys::read(&t, "", rows::FUKA_HOLE)?;
        Ok(Self { file: k.word("file").into(), horizon_radius: k.num("horizon_radius"), mass: k.opt_num("mass"), spin: k.opt_num("dimensionless_spin"), filling_order: k.int("filling_order"), gauge_from_data })
    }

    /// The spec of a run file of this kind.
    pub fn of(rf: &RunFile) -> Option<Self> {
        match &rf.initial_data {
            InitialDataSpec::Other { kind, table } if kind == FUKA_HOLE => Self::from_table(table).ok(),
            _ => None,
        }
    }

    /// The points of `rf` for `fuka-export`: the grid's, then the spheres'.
    pub fn points(&self, rf: &RunFile) -> Result<Vec<[f64; 3]>, String> {
        self.check_grid(rf, &layout(rf)?)?;
        let mut p = points_of(rf)?;
        p.extend(shell_points(self.horizon_radius));
        Ok(p)
    }

    /// The boxes must be known beforehand and the finest must hold the horizon.
    fn check_grid(&self, rf: &RunFile, r: &RefinedTree) -> Result<(), String> {
        if rf.grid.adaptive.is_some() {
            return Err("[grid.adaptive]: the values are known only at the points of roemer fuka-points, so the boxes must be fixed: leave it out".into());
        }
        if rf.grid.periodic {
            return Err("[boundary] kind = \"periodic\": the hole is alone in space; leave it out".into());
        }
        if !self.held_by(r) {
            return Err(format!("the finest box does not hold the hole at the origin (horizon radius {}) with 4 cells to spare: FUKA's hole sits at the origin, and the finest box must cover it", self.horizon_radius));
        }
        Ok(())
    }
}

impl InitialData for HoleSpec {
    fn describe(&self) -> String {
        let gauge = if self.gauge_from_data { "lapse and shift from the data" } else { "standard initial gauge ([gauge] initial, zero shift)" };
        match HoleData::load(self) {
            Ok(d) => format!("{}; {gauge}", d.describe()),
            Err(e) => format!("a black hole from FUKA ({e})"),
        }
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        vec![[0.0; 3]]
    }
    fn at(&self, _x: [f64; 3], _p: &mut PointState) -> crate::Result<()> {
        Err("FUKA's values are known at the points of the boxes only".into())
    }
    fn fill_tree(&self, r: &mut RefinedTree, cx: &FillCx) -> Option<crate::Result<()>> {
        Some(self.check_grid(cx.rf, r).map_err(Into::into).and_then(|()| self.fill(r, cx.lapse)))
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}
