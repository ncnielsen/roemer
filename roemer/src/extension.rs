//! What an extension needs, for one `use roemer::extension::*;`: the trait [`Extension`] and the entries of the [`Registry`], the traits behind
//! the entries, a matter model as functions of a point ([`PointMatter`]), and the software's [`Result`]. `Result` takes the place of the standard library's: write
//! `std::result::Result` for that one.

pub use roemer_core::mesh::refinement_tree::RefinedTree;
pub use roemer_core::run::extension::Extension;
pub use roemer_core::run::registry::{
    number, toml, BuiltObserver, FillCx, InitialData, InitialDataEntry, KeySpec, KeyType, MatterEntry, ObserverArgs, ObserverEntry, Physics, Registry, SectionEntry, Start, SystemKind,
};
pub use roemer_core::run::runfile::RunFile;
pub use roemer_core::run::{ObserveCx, Observer, SystemView};
pub use roemer_core::spacetime::matter::{Matter, MatterDerivs, MatterPoint, Near, PointMatter, Real, StressEnergy};
pub use roemer_core::{Error, Result};
