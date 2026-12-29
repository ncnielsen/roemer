//! `[initial_data] kind = "proca_star"`: its keys read into a [`ProcaStarSpec`], and that as initial data of the registry.

use super::{keys::Keys, table::{PROCA_DAMPING, PROCA_STAR}, FillCx, InitialData};
use crate::fields::proca::star::{ProcaStarSpec, StarChoice, StarSpec};
use crate::fields::proca::ProcaField;
use crate::mesh::refinement_tree::RefinedTree;
use crate::run::runfile::checks;
use crate::spacetime::matter::Matter;
use std::sync::Arc;

/// The checks of a run file's `[initial_data]` values, with `[initial_data] ` left out of the messages (the
/// registry's parser puts `[initial_data] proca_star: ` in front).
impl ProcaStarSpec {
    /// From the `[initial_data]` table of `kind = "proca_star"` (without `kind`) with `gauss` of `[evolution.damping]`.
    pub fn from_table(id: &toml::Table) -> Result<Self, String> {
        let id = Keys::read_with(id, "initial_data", [PROCA_STAR, PROCA_DAMPING])?;
        let list = id.list("star");
        if list.is_empty() {
            return Err("kind = \"proca_star\" needs at least one [[initial_data.star]]".into());
        }
        let mut stars = Vec::new();
        for t in &list {
            let choice = match (t.opt_num("central_potential"), t.opt_num("frequency")) {
                (Some(p), None) => StarChoice::CentralPotential(p),
                (None, Some(w)) => StarChoice::Frequency(w),
                _ => return Err(t.say("give one of central_potential and frequency")),
            };
            stars.push(StarSpec { choice, position: t.vec3("position"), velocity: t.vec3("velocity"), phase: t.num("phase") });
        }
        checks::bodies(&list)?;
        checks::speeds(&list)?;
        Ok(ProcaStarSpec { stars, kappa: id.num("gauss"), dr: id.num("dr") })
    }
}

/// `kind = "proca_star"` as initial data of the registry ([`super::builtin`]): every box carries the Proca
/// field (μ = 1, damping κ); the stars are solved once when the boxes are filled.
impl InitialData for ProcaStarSpec {
    fn describe(&self) -> String {
        format!("{} Proca star(s) (plain superposition), Gauss-constraint damping κ = {}", self.stars.len(), self.kappa)
    }
    fn matter(&self) -> Option<Arc<dyn Matter>> {
        Some(Arc::new(ProcaField::new(1.0, self.kappa)))
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        self.stars.iter().map(|s| s.position).collect()
    }
    fn fill_tree(&self, r: &mut RefinedTree, _cx: &FillCx) -> crate::Result<()> {
        self.data()?.fill_tree(r);
        Ok(())
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}
