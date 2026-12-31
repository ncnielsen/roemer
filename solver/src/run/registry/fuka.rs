//! `[initial_data] kind = "fuka"`: its keys read into a [`FukaImport`], and that as initial data of the registry.

use super::{FillCx, InitialData};
use crate::initial_data::fuka::{FukaImport, KIND};
use crate::initial_data::lorene::LoreneData;
use crate::mesh::refinement_tree::RefinedTree;
use crate::run::runfile::imported_spec;

impl FukaImport {
    /// From the `[initial_data]` table as the reader keeps it (with the fluid's `eos` and `rho_atm`).
    pub fn from_table(t: &toml::Table) -> Result<Self, String> {
        imported_spec(t, KIND).map(Self)
    }
}

impl InitialData for FukaImport {
    /// The data set read and checked against the evolution's EOS (as `roemer check` reports it).
    fn describe(&self) -> String {
        let spec = &self.0;
        let gauge = if spec.gauge_from_data { "lapse and shift from the data set" } else { "standard initial gauge ([gauge] initial, zero shift)" };
        match LoreneData::load(spec) {
            Ok((d, _)) => format!("{}; ρ_max = {:.4e}, atmosphere {:e}; {gauge}", d.describe(), d.rho_max(), spec.rho_atm),
            Err(e) => format!("imported from FUKA ({e})"),
        }
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        self.0.star_centres.clone()
    }
    fn fill_tree(&self, _r: &mut RefinedTree, _cx: &FillCx) -> crate::Result<()> {
        Err("FUKA's data are a fluid's: the fluid systems set them up (as LORENE's), not a vacuum tree".into())
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}
