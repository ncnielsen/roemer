//! The common types in one import: `use numerical_relativity::prelude::*;` (interface review B9).
//!
//! A vacuum or matter evolution on one grid, the refinement tree, the fluids, run files and the library's own loop.
//! Everything else is a `use` of its module away; the prelude holds no functions and no names that clash.

pub use crate::error::{Error, Result};
pub use crate::hydro::eos::Eos;
pub use crate::hydro::fluid3d::{Fluid3d, Tov};
pub use crate::hydro::fluid_options::FluidOptions;
pub use crate::hydro::fluid_tree::FluidTree;
pub use crate::initial_data::punctures::{BowenYork, Puncture};
pub use crate::mesh::refinement_tree::RefinedTree;
pub use crate::run::extension::Extension;
pub use crate::run::output::RunOutput;
pub use crate::run::registry::Registry;
pub use crate::run::runfile::RunFile;
pub use crate::run::runner::RunOptions;
pub use crate::run::simulation::{CheckpointConfig, Evolver, Simulation};
pub use crate::spacetime::matter::{Matter, StressEnergy};
pub use crate::spacetime::z4c::{Formulation, Gauge, Lapse, Shift, Z4cParams};
pub use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
