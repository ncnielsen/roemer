//! `[initial_data] kind = "boson_star"`: its keys read into a [`BosonStarSpec`], and that as initial data of the registry.

use super::{keys::Keys, table::{BOSON_STAR, COMPLEX_SCALAR}, FillCx, InitialData};
use crate::fields::complex_scalar::{ComplexScalarField, Potential};
use crate::initial_data::boson_star::{BosonStarSpec, StarSpec, Superposition};
use crate::mesh::refinement_tree::RefinedTree;
use crate::run::runfile::checks;
use crate::spacetime::matter::Matter;
use std::sync::Arc;

/// The checks of a run file's `[initial_data]` values, with `[initial_data] ` left out of the messages (the
/// registry's parser puts `[initial_data] boson_star: ` in front).
impl BosonStarSpec {
    /// From the `[initial_data]` table of `kind = "boson_star"` (without `kind`) with the keys of `[complex_scalar]`.
    pub fn from_table(id: &toml::Table) -> Result<Self, String> {
        let id = Keys::read_with(id, "initial_data", [BOSON_STAR, COMPLEX_SCALAR])?;
        let potential = match id.word("potential") {
            "self_interacting" => Potential::SelfInteracting { lambda: id.num("lambda") },
            "solitonic" => Potential::Solitonic { sigma0: id.num("sigma0") },
            _ => Potential::Mini,
        };
        let list = id.list("star");
        if list.is_empty() {
            return Err("kind = \"boson_star\" needs at least one [[initial_data.star]]".into());
        }
        let stars: Vec<_> = list.iter().map(|t| StarSpec { central_amplitude: t.num("central_amplitude"), position: t.vec3("position"), velocity: t.vec3("velocity"), phase: t.num("phase") }).collect();
        checks::bodies(&list)?;
        checks::speeds(&list)?;
        let superposition = match id.opt_word("superposition") {
            None if stars.len() == 2 => Superposition::Adjusted,
            Some("adjusted") if stars.len() != 2 => return Err(format!("superposition = \"adjusted\" (Helfer et al. 2021) is for two stars, not {}", stars.len())),
            Some("adjusted") => Superposition::Adjusted,
            _ => Superposition::Plain,
        };
        Ok(BosonStarSpec { potential, superposition, stars, dr: id.num("dr") })
    }
}

/// `kind = "boson_star"` as initial data of the registry ([`super::builtin`]): every box carries the
/// complex scalar field; the stars are solved once when the boxes are filled.
impl InitialData for BosonStarSpec {
    fn describe(&self) -> String {
        format!(
            "{} boson star(s), {} potential, {} superposition",
            self.stars.len(),
            self.potential.name(),
            if self.stars.len() == 1 { "no" } else if self.superposition == Superposition::Adjusted { "adjusted (Helfer et al. 2021)" } else { "plain" }
        )
    }
    fn matter(&self) -> Option<Arc<dyn Matter>> {
        Some(Arc::new(ComplexScalarField::new(self.potential)))
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        self.stars.iter().map(|s| s.position).collect()
    }
    /// |φ|²: the stars are tracked by its centroid.
    fn tracking_density(&self, matter: &[f64]) -> Option<f64> {
        Some(matter[0] * matter[0] + matter[1] * matter[1])
    }
    /// Not δ for the adjusted superposition of two stars.
    fn far_metric(&self) -> Option<[f64; 6]> {
        if self.stars.len() < 2 || self.superposition != Superposition::Adjusted {
            return None;
        }
        self.data().ok().map(|d| d.far_metric())
    }
    fn fill_tree(&self, r: &mut RefinedTree, _cx: &FillCx) -> crate::Result<()> {
        self.data()?.fill_tree(r);
        Ok(())
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}
