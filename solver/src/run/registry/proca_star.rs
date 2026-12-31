//! `[initial_data] kind = "proca_star"`: its keys read into a [`ProcaStarSpec`], and that as initial data of the registry.

use super::{keys::Keys, table::{PROCA_DAMPING, PROCA_STAR}, InitialData, PointState, RunInfo};
use crate::fields::proca::star::{ProcaStarData, ProcaStarSpec, StarChoice, StarSpec};
use crate::fields::proca::ProcaField;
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
/// field (μ = 1, damping κ); the stars are solved once, before the first point.
pub(crate) struct ProcaStars {
    spec: ProcaStarSpec,
    solved: Option<ProcaStarData>,
}

impl ProcaStars {
    pub fn from_table(id: &toml::Table) -> Result<Self, String> {
        Ok(Self { spec: ProcaStarSpec::from_table(id)?, solved: None })
    }
}

impl InitialData for ProcaStars {
    fn describe(&self) -> String {
        format!("{} Proca star(s) (plain superposition), Gauss-constraint damping κ = {}", self.spec.stars.len(), self.spec.kappa)
    }
    fn matter(&self) -> Option<Arc<dyn Matter>> {
        Some(Arc::new(ProcaField::new(1.0, self.spec.kappa)))
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        self.spec.stars.iter().map(|s| s.position).collect()
    }
    fn prepare(&mut self, _run: &RunInfo) -> crate::Result<()> {
        self.solved = Some(self.spec.data()?);
        Ok(())
    }
    fn at(&self, x: [f64; 3], p: &mut PointState) -> crate::Result<()> {
        let d = self.solved.as_ref().ok_or("the stars are not solved yet")?.at(x);
        (p.gamma, p.k, p.lapse, p.shift) = (d.gamma, d.k, d.alpha, d.beta);
        p.matter.copy_from_slice(&d.fields);
        Ok(())
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(&self.spec)
    }
}
