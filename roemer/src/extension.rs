//! What an extension needs, for one `use roemer::extension::*;`: the trait [`Extension`] and the entries of the [`Registry`], the traits behind
//! the entries, a matter model as functions of a point ([`PointMatter`]), and the software's [`Result`]. `Result` takes the place of the standard library's: write
//! `std::result::Result` for that one.

pub use numerical_relativity::mesh::refinement_tree::RefinedTree;
pub use numerical_relativity::run::extension::Extension;
pub use numerical_relativity::run::registry::{
    number, toml, BuiltObserver, FillCx, InitialData, InitialDataEntry, KeySpec, KeyType, MatterEntry, ObserverArgs, ObserverEntry, Physics, Registry, SectionEntry, Start, SystemKind,
};
pub use numerical_relativity::run::runfile::RunFile;
pub use numerical_relativity::run::{ObserveCx, Observer, SystemView};
pub use numerical_relativity::spacetime::matter::{Matter, MatterDerivs, MatterPoint, Near, PointMatter, Real, StressEnergy};
pub use numerical_relativity::{Error, Result};
