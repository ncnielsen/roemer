//! The extension registry: the pieces a run file
//! can name, built in or added by extensions.
//!
//! Four kinds of piece, each an *entry*: plain data (names, keys, documentation) and function pointers, so that a
//! C interface can wrap them later without changing them.
//!
//! - [`InitialDataEntry`]: a `[initial_data] kind`. Built-in kinds (`flat`, `punctures`, `tov`, `stars`, `xcts`,
//!   `lorene`) are read by [`crate::run::runfile`] itself; an extension's kind, and the built-in `boson_star`,
//!   `proca_star` and `fuka` ([`builtin`]), are checked against their keys and built into an [`InitialData`] (what
//!   the boxes carry, how they are filled; FUKA's data, a fluid, are filled by the fluid systems through
//!   [`crate::run::runfile::InitialDataSpec::imported`], as LORENE's).
//! - [`ObserverEntry`]: an `[[observe]] kind`, with its keys and the systems it observes. An extension's observer is
//!   an [`Observer`], which sees the run through a [`View`] and has columns of its own.
//! - [`SectionEntry`]: a top-level table of the run file (built in: `[grid]`, `[gauge]`, …). An extension's table
//!   is built into a [`Physics`].
//! - [`MatterEntry`]: a table that gives every box its matter, and does nothing else.
//!
//! A [`Registry`] holds the entries. [`Registry::builtin`] has the built-in ones; [`Registry::with`] adds those of a
//! program's extensions ([`crate::run::extension::Extension::register`]). A name registered twice is an error naming both
//! owners. A run file names an extension's piece with the extension's name before it (`kind = "my_light:div_e"`), and its table inside
//! `[extension]` (`[extension.my_light]`), so that no name can be taken twice. [`crate::run::runfile::parse_with`] reads a run file against a registry, and the runner finds the extension's
//! pieces through [`crate::run::runner::RunOptions::registry`]; [`crate::run::runfile::parse`] and the runner's functions
//! without a registry use the built-in one.
//!
//! An extension's initial data, tables and observers run on refinement boxes of vacuum spacetime
//! ([`SystemKind::VacuumTree`]); observers may also be registered for the fluid systems. A run with an extension's pieces is
//! computed on a card if its matter is built in or a [`PointMatter`](crate::spacetime::matter::PointMatter).

mod boson_star;
mod fuka;
mod fuka_hole;
mod initial_data;
mod observer;
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub mod builtin;
pub(crate) mod keys;
mod proca_star;
pub(crate) mod table;

use crate::error::ResultExt;
use crate::spacetime::matter::{Matter, MAX_MATTER_FIELDS};
use crate::mesh::refinement_tree::RefinedTree;
use crate::run::StepObserver;
pub use crate::run::SystemKind;
pub(crate) use initial_data::Prepared;
#[doc(hidden)]
pub use initial_data::FillCx;
pub use initial_data::{InitialData, PointState, RunInfo};
pub use keys::KeySpec;
pub use observer::{Observer, Point, View};
/// The TOML crate whose tables the entries are built from, so that an extension uses the same version.
pub use toml;
use crate::run::runfile::{InitialDataSpec, ObserveSpec, RunFile};
use std::sync::{Arc, OnceLock};

/// The type of a run-file key ([`KeySpec`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum KeyType {
    /// A number (an integer is taken as one).
    Number,
    /// A whole number ≥ 0.
    Integer,
    /// A string.
    Text,
    /// A list of numbers.
    Numbers,
    /// A list of strings.
    Texts,
    /// Three numbers [x, y, z].
    Vec3,
    /// A list of [x, y, z].
    Vec3s,
    /// Three whole numbers.
    Integers3,
    /// "all" or a list of whole numbers.
    AllOrIntegers,
    /// A whole number, "all" or a list of whole numbers.
    IntegerOrIntegers,
    /// The path of a file that the run reads, from the folder of the run file. The builder gets it as the program can open it. The file's
    /// content belongs to what the run is: a checkpoint continues with the same content only.
    File,
    /// true or false.
    Bool,
    /// A table (`[initial_data.star]`) with the keys that the row gives it ([`KeySpec::keys`]); an extension's row must give them.
    Table,
    /// A list of tables (`[[initial_data.star]]`), as [`Self::Table`].
    Tables,
    /// Any value but a table, also in a list; the entry's build function checks it.
    Any,
}

impl KeyType {
    /// What a value of this type is, for error messages ("a number").
    pub fn describe(self) -> &'static str {
        match self {
            Self::Number => "a number",
            Self::Integer => "a whole number ≥ 0",
            Self::Text => "a string",
            Self::Numbers => "a list of numbers",
            Self::Texts => "a list of strings",
            Self::Vec3 => "three numbers [x, y, z]",
            Self::Vec3s => "a list of [x, y, z]",
            Self::Integers3 => "three whole numbers [nx, ny, nz]",
            Self::AllOrIntegers => "\"all\" or a list of whole numbers",
            Self::IntegerOrIntegers => "a whole number, \"all\" or a list of whole numbers",
            Self::File => "a file's path",
            Self::Bool => "true or false",
            Self::Table => "a table",
            Self::Tables => "a list of tables ([[…]])",
            Self::Any => "any value",
        }
    }

    /// Whether `v` is of this type.
    pub fn admits(self, v: &toml::Value) -> bool {
        let number = |v: &toml::Value| v.is_float() || v.is_integer();
        let integer = |v: &toml::Value| v.as_integer().is_some_and(|i| i >= 0);
        let list = |v: &toml::Value, f: &dyn Fn(&toml::Value) -> bool| v.as_array().is_some_and(|a| a.iter().all(f));
        let vec3 = |v: &toml::Value| v.as_array().is_some_and(|a| a.len() == 3 && a.iter().all(number));
        match self {
            Self::Number => number(v),
            Self::Integer => integer(v),
            Self::Text => v.is_str(),
            Self::Numbers => list(v, &number),
            Self::Texts => list(v, &|x| x.is_str()),
            Self::Vec3 => vec3(v),
            Self::Vec3s => list(v, &vec3),
            Self::Integers3 => vec3(v) && list(v, &integer),
            Self::AllOrIntegers => v.as_str() == Some("all") || list(v, &integer),
            Self::IntegerOrIntegers => integer(v) || v.as_str() == Some("all") || list(v, &integer),
            Self::File => v.as_str().is_some_and(|s| !s.is_empty()),
            Self::Bool => v.is_bool(),
            Self::Table => v.is_table(),
            Self::Tables => list(v, &|x| x.is_table()),
            Self::Any => true,
        }
    }
}

/// An extension's top-level table, built from it by [`SectionEntry::build`] (checks only, when the file is read).
pub trait Physics: Send + Sync {
    /// One line for `roemer check`.
    fn describe(&self) -> String;
    /// The matter every box carries, if this table supplies it (at most one piece of a run file does).
    fn matter(&self) -> Option<Arc<dyn Matter>> {
        None
    }
    /// After the initial data are set (and before a checkpoint is restored): adjust the tree. Returns a note that
    /// goes into the output as the attribute named after the table, and into the log.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    fn setup_tree(&self, _r: &mut RefinedTree, _rf: &RunFile) -> crate::Result<Option<String>> {
        Ok(None)
    }
    /// The physics as `Any` ([`ObserverArgs`]).
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        None
    }
    /// Checks against the whole run file (when it is read, after the table's own keys): for example a table that
    /// needs a tabulated equation of state.
    fn check(&self, _rf: &RunFile) -> crate::Result<()> {
        Ok(())
    }
    /// The extra memory per point of the boxes, in doubles (for `roemer check` and the memory estimate).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    fn memory_doubles_per_point(&self) -> f64 {
        0.0
    }
    /// Stars on refinement boxes ([`SystemKind::FluidTree`]): after the fluid tree is built (and before a checkpoint
    /// is restored), switch the physics on in it. Returns a note that goes into the output as the attribute named
    /// after the table, and into the log.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    fn setup_fluid(&self, _ft: &mut crate::hydro::fluid_tree::FluidTree, _rf: &RunFile) -> crate::Result<Option<String>> {
        Ok(None)
    }
    /// The physics' own state in the fluid tree, as named checkpoint sections (for example `leakage.tau`, `m1.rad`:
    /// box by box in the tree's order, f64 sections are checked for finite values before a checkpoint is written).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    fn save_fluid(&self, _ft: &crate::hydro::fluid_tree::FluidTree) -> Vec<crate::run::checkpoint::Section> {
        Vec::new()
    }
    /// The state of [`Physics::save_fluid`] back into the fluid tree, after its boxes are rebuilt from a checkpoint
    /// (resumed or branched).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    fn restore_fluid(&self, _ft: &mut crate::hydro::fluid_tree::FluidTree, _ck: &crate::run::checkpoint::Checkpoint) -> crate::Result<()> {
        Ok(())
    }
    /// At the end of a run and when it fails: notes of the physics' state into the output's attributes (counters).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    fn note_fluid(&self, _ft: &crate::hydro::fluid_tree::FluidTree, _out: &mut crate::run::output::RunOutput) {}
    /// Names the `fields` observer can write because this physics is on (for example the radiation's).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    fn fields(&self) -> &'static [&'static str] {
        &[]
    }
}

/// Builds an extension's initial data from its `[initial_data]` table (without `kind`).
pub type InitialDataBuild = fn(&toml::Table) -> crate::Result<Box<dyn InitialData>>;
/// Builds an extension's physics from its top-level table.
pub type SectionBuild = fn(&toml::Table) -> crate::Result<Box<dyn Physics>>;
/// Makes an extension's matter from its table.
pub type MatterBuild = fn(&toml::Table) -> crate::Result<Arc<dyn Matter>>;
/// Builds an extension's observer for one `[[observe]]` of a run.
pub type ObserverBuild = fn(&ObserverArgs) -> crate::Result<BuiltObserver>;

/// Where the lapse and shift at the start come from (`[gauge] initial`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[non_exhaustive]
pub enum Start {
    /// The data have none: the run file chooses the lapse, and the shift is zero.
    #[default]
    Chosen,
    /// The data have a lapse and shift, taken unless the run file chooses another lapse.
    Data,
    /// The data's own, always.
    Own,
}

/// A `[initial_data] kind`.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct InitialDataEntry {
    pub kind: &'static str,
    /// The keys of `[initial_data]` besides `kind`, checked before [`Self::build`] is called; also those of the tables in it,
    /// at any depth ([`KeySpec::keys`]).
    pub keys: &'static [KeySpec],
    /// The system that evolves these data. An extension's: [`SystemKind::VacuumTree`], or [`SystemKind::FluidTree`] for stars, whose run files
    /// have `system = "fluid"`.
    pub systems: &'static [SystemKind],
    /// Where the lapse and shift at the start come from.
    pub start: Start,
    pub doc: &'static str,
    /// `None`: a built-in kind, read by [`crate::run::runfile`] itself.
    pub build: Option<InitialDataBuild>,
}

impl InitialDataEntry {
    /// A kind built by `build`: without keys, for vacuum spacetime on refinement boxes.
    pub const fn new(kind: &'static str, build: InitialDataBuild) -> Self {
        Self { kind, keys: &[], systems: &[SystemKind::VacuumTree], start: Start::Chosen, doc: "", build: Some(build) }
    }

    /// Its keys (default: none).
    pub const fn keys(mut self, keys: &'static [KeySpec]) -> Self {
        self.keys = keys;
        self
    }

    /// The systems it applies to (default: [`SystemKind::VacuumTree`]).
    pub const fn systems(mut self, systems: &'static [SystemKind]) -> Self {
        self.systems = systems;
        self
    }

    /// Where the lapse and shift at the start come from (default: [`Start::Chosen`]).
    pub const fn start(mut self, start: Start) -> Self {
        self.start = start;
        self
    }

    /// Its line of documentation (`roemer extensions`).
    pub const fn doc(mut self, doc: &'static str) -> Self {
        self.doc = doc;
        self
    }

    /// The `system` of the run files with these data (`star`: with a star, for `xcts`).
    pub(crate) fn run_file_systems(&self, star: bool) -> &'static [&'static str] {
        match (self.kind, self.systems.first()) {
            ("boson_star", _) => &["complex_scalar"],
            ("proca_star", _) => &["proca"],
            ("xcts", _) if star => &["fluid"],
            ("xcts", _) => &["vacuum"],
            (_, Some(SystemKind::Cosmology)) => &["cosmology"],
            (_, Some(SystemKind::PointStar | SystemKind::FluidTree)) => &["fluid"],
            (_, Some(SystemKind::Ext("sgb"))) => &["scalar_gauss_bonnet"],
            _ => &["vacuum"],
        }
    }
}

/// An `[[observe]] kind`.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct ObserverEntry {
    pub kind: &'static str,
    /// Its keys besides `kind` and `every`.
    pub keys: &'static [KeySpec],
    /// The systems it observes.
    pub systems: &'static [SystemKind],
    /// The `[initial_data]` kinds it needs (one of them), or a top-level table written `"[name]"` (all of those);
    /// empty: any. A name that this extension has registered is its own piece, any other a built-in one.
    pub requires: &'static [&'static str],
    pub doc: &'static str,
    /// `None`: a built-in kind, made by the systems themselves.
    pub build: Option<ObserverBuild>,
}

impl ObserverEntry {
    /// A kind built by `build`: without keys, for vacuum spacetime on refinement boxes, with any initial data.
    pub const fn new(kind: &'static str, build: ObserverBuild) -> Self {
        Self { kind, keys: &[], systems: &[SystemKind::VacuumTree], requires: &[], doc: "", build: Some(build) }
    }

    /// Its keys (default: none).
    pub const fn keys(mut self, keys: &'static [KeySpec]) -> Self {
        self.keys = keys;
        self
    }

    /// The systems it applies to (default: [`SystemKind::VacuumTree`]).
    pub const fn systems(mut self, systems: &'static [SystemKind]) -> Self {
        self.systems = systems;
        self
    }

    /// The `[initial_data]` kinds or tables it needs (default: any).
    pub const fn requires(mut self, requires: &'static [&'static str]) -> Self {
        self.requires = requires;
        self
    }

    /// Its line of documentation (`roemer extensions`).
    pub const fn doc(mut self, doc: &'static str) -> Self {
        self.doc = doc;
        self
    }
}

/// A table of a run file: a built-in one stands at the top; that of an extension is `[extension.NAME]` if it has the extension's name, else
/// `[extension.NAME.TABLE]`.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct SectionEntry {
    pub table: &'static str,
    /// Its keys (checked before [`Self::build`] is called).
    pub keys: &'static [KeySpec],
    /// The systems it applies to.
    pub systems: &'static [SystemKind],
    pub doc: &'static str,
    /// `None`: a built-in table, read by [`crate::run::runfile`] itself, or one of a [`MatterEntry`].
    pub build: Option<SectionBuild>,
    /// Of a [`MatterEntry`].
    pub(crate) matter: Option<MatterBuild>,
}

impl SectionEntry {
    /// A table built by `build`: without keys, for vacuum spacetime on refinement boxes.
    pub const fn new(table: &'static str, build: SectionBuild) -> Self {
        Self { table, keys: &[], systems: &[SystemKind::VacuumTree], doc: "", build: Some(build), matter: None }
    }

    /// Its keys (default: none).
    pub const fn keys(mut self, keys: &'static [KeySpec]) -> Self {
        self.keys = keys;
        self
    }

    /// The systems it applies to (default: [`SystemKind::VacuumTree`]).
    pub const fn systems(mut self, systems: &'static [SystemKind]) -> Self {
        self.systems = systems;
        self
    }

    /// Its line of documentation (`roemer extensions`).
    pub const fn doc(mut self, doc: &'static str) -> Self {
        self.doc = doc;
        self
    }

    /// Whether it is built from its table by [`Self::built`].
    pub(crate) fn is_built(&self) -> bool {
        self.build.is_some() || self.matter.is_some()
    }

    /// The physics of the table `t`; `None`: read by the package itself.
    pub(crate) fn built(&self, t: &toml::Table) -> Option<crate::Result<Box<dyn Physics>>> {
        match self.matter {
            Some(m) => Some(m(t).map(|m| Box::new(Supplied(m)) as Box<dyn Physics>)),
            None => self.build.map(|b| b(t)),
        }
    }
}

/// The physics of a [`MatterEntry`].
struct Supplied(Arc<dyn Matter>);

impl Physics for Supplied {
    fn describe(&self) -> String {
        format!("the matter {} ({} fields)", self.0.name(), self.0.field_names().len())
    }
    fn matter(&self) -> Option<Arc<dyn Matter>> {
        Some(self.0.clone())
    }
}

/// A table that gives every box its matter: for a run of vacuum spacetime on refinement boxes, whose initial data then hold the matter's fields too.
#[derive(Clone, Copy, Debug)]
#[non_exhaustive]
pub struct MatterEntry {
    pub table: &'static str,
    /// Its keys (checked before [`Self::build`] is called).
    pub keys: &'static [KeySpec],
    pub doc: &'static str,
    pub build: MatterBuild,
}

impl MatterEntry {
    /// The table `table`, from whose keys `build` makes the model.
    pub const fn new(table: &'static str, build: MatterBuild) -> Self {
        Self { table, keys: &[], doc: "", build }
    }

    /// Its keys (default: none).
    pub const fn keys(mut self, keys: &'static [KeySpec]) -> Self {
        self.keys = keys;
        self
    }

    /// Its line of documentation (`roemer extensions`).
    pub const fn doc(mut self, doc: &'static str) -> Self {
        self.doc = doc;
        self
    }
}

/// The number under `key` in the table that a build function gets. The key's row makes sure that there is one: a [`KeyType::Number`] or
/// [`KeyType::Integer`] that is required or has a default; else this panics.
pub fn number(t: &toml::Table, key: &str) -> f64 {
    let v = t.get(key).and_then(|v| v.as_float().or(v.as_integer().map(|i| i as f64)));
    v.unwrap_or_else(|| panic!("the key `{key}`: its row must be a number that is required or has a default"))
}

/// The three numbers under `key` in the table that a build function gets. The key's row makes sure of them: a [`KeyType::Vec3`] that is required or
/// has a default ([`KeySpec::or_zeros`]); else this panics.
pub fn vec3(t: &toml::Table, key: &str) -> [f64; 3] {
    let of = |v: &toml::Value| v.as_float().or(v.as_integer().map(|i| i as f64));
    let v = t.get(key).and_then(|v| v.as_array()).and_then(|a| <[f64; 3]>::try_from(a.iter().filter_map(of).collect::<Vec<_>>()).ok());
    v.unwrap_or_else(|| panic!("the key `{key}`: its row must be a Vec3 that is required or has a default"))
}

/// What an extension's observer is built with.
#[non_exhaustive]
pub struct ObserverArgs<'a> {
    pub spec: &'a ObserveSpec,
    pub rf: &'a RunFile,
    /// The system it observes.
    pub system: SystemKind,
    /// Its series in the output (its `name`, or the kind).
    pub series: &'a str,
    /// The run's name and output folder (for observers that write files of their own).
    pub name: &'a str,
    pub out_dir: &'a std::path::Path,
    /// The run's initial data, prepared, when an extension provides them.
    pub initial_data: Option<&'a dyn InitialData>,
}

impl ObserverArgs<'_> {
    /// The number under `key` in the observer's `[[observe]]`. The key's row makes sure that there is one: it is required or has a default; else
    /// this panics. For other keys and types: [`Self::spec`].
    pub fn number(&self, key: &str) -> f64 {
        self.spec.number(key).unwrap_or_else(|| panic!("the key `{key}`: its row must be a number that is required or has a default"))
    }
}

/// An extension's observer for one run: the columns of its series and the observer. Its rows are pushed by the loop
/// ([`Observer::observe`] returning `Some(row)`); its state goes into the checkpoint through [`Observer::save`].
#[non_exhaustive]
pub struct BuiltObserver {
    pub columns: Vec<String>,
    #[doc(hidden)]
    pub observer: Box<dyn StepObserver>,
}

impl BuiltObserver {
    /// An observer and the names of its columns.
    pub fn new<C: Into<String>>(columns: impl IntoIterator<Item = C>, observer: impl Observer + 'static) -> Self {
        let columns: Vec<String> = columns.into_iter().map(Into::into).collect();
        Self { observer: Box::new(observer::Viewed { observer: Box::new(observer), columns: columns.len() }), columns }
    }

    /// One of the run's loop itself, which sees the system as the program holds it. This carries no promise.
    #[doc(hidden)]
    pub fn of_steps<C: Into<String>>(columns: impl IntoIterator<Item = C>, observer: impl StepObserver + 'static) -> Self {
        Self { columns: columns.into_iter().map(Into::into).collect(), observer: Box::new(observer) }
    }
}

/// Who registered an entry: `roemer` (built in) or an extension's name.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub const BUILTIN: &str = "roemer";

/// An entry, who registered it, and what a run file calls it.
#[derive(Clone)]
struct Piece<E> {
    owner: &'static str,
    name: String,
    entry: E,
}

/// The pieces a run file can name. See the module's description.
#[derive(Clone)]
pub struct Registry {
    initial_data: Vec<Piece<InitialDataEntry>>,
    observers: Vec<Piece<ObserverEntry>>,
    sections: Vec<Piece<SectionEntry>>,
    /// The owner of entries registered now.
    owner: &'static str,
}

impl std::fmt::Debug for Registry {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Registry").field("initial_data", &self.initial_data_kinds()).field("observers", &self.observer_kinds()).field("sections", &self.section_tables()).finish()
    }
}

impl Registry {
    /// The built-in pieces (made once).
    pub fn builtin() -> &'static Registry {
        static B: OnceLock<Registry> = OnceLock::new();
        B.get_or_init(builtin::registry)
    }

    /// The built-in pieces and those of `exts`, registered in order ([`crate::run::extension::Extension::register`]).
    /// A kind or table registered twice is an error naming both owners.
    /// An error is a [`crate::Error::Extension`].
    pub fn with(exts: &[&dyn crate::run::extension::Extension]) -> crate::Result<Registry> {
        let mut r = Registry::builtin().clone();
        for e in exts {
            r.owner = e.name();
            check_name(r.owner).map_err(crate::Error::extension)?;
            e.register(&mut r).map_err(|err| crate::Error::extension(format!("extension {}: {err}", e.name())))?;
        }
        r.owner = BUILTIN;
        Ok(r)
    }

    /// An empty registry (no built-in pieces): for tests and the built-in list itself.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn empty() -> Registry {
        Registry { initial_data: Vec::new(), observers: Vec::new(), sections: Vec::new(), owner: BUILTIN }
    }

    /// Register entries under `owner` (code that extends a registry by hand rather than through
    /// [`Registry::with`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn as_owner(&mut self, owner: &'static str, f: impl FnOnce(&mut Registry) -> crate::Result<()>) -> crate::Result<()> {
        let before = std::mem::replace(&mut self.owner, owner);
        let r = f(self);
        self.owner = before;
        r
    }

    fn taken(what: &str, name: &str, first: &str, second: &str) -> String {
        format!("{what} '{name}' is registered twice: by {first} and by {second}")
    }

    /// Every table among an extension's keys has rows of its own, so that a wrong key is found at any depth.
    fn check_keys(&self, piece: &str, keys: &[KeySpec]) -> Result<(), String> {
        if self.owner == BUILTIN {
            return Ok(());
        }
        keys.iter().filter(|k| matches!(k.ty, KeyType::Table | KeyType::Tables)).try_for_each(|k| {
            if k.keys.is_empty() {
                return Err(format!("{piece}: the key '{}' is a table, and its row does not list the keys in it: add them with KeySpec::keys", k.name));
            }
            self.check_keys(piece, k.keys)
        })
    }

    /// What a run file calls the piece `piece` of the present owner.
    fn named(&self, piece: &str) -> String {
        if self.owner == BUILTIN { piece.into() } else { format!("{}:{piece}", self.owner) }
    }

    /// Add an initial-data kind.
    /// An error is a [`crate::Error::Extension`].
    pub fn initial_data(&mut self, e: InitialDataEntry) -> crate::Result<()> {
        self.initial_data_s(e).map_err(crate::Error::extension)
    }

    fn initial_data_s(&mut self, e: InitialDataEntry) -> Result<(), String> {
        let name = self.named(e.kind);
        if let Some(p) = self.initial_data.iter().find(|p| p.name == name) {
            return Err(Self::taken("initial data kind", &name, p.owner, self.owner));
        }
        check_name(e.kind)?;
        self.check_keys(&format!("initial data kind '{}'", e.kind), e.keys)?;
        if e.build.is_none() && self.owner != BUILTIN {
            return Err(format!("initial data kind '{}': an extension's entry needs a build function", e.kind));
        }
        // (built-in kinds with a build function may be fluid data, run by the fluid systems themselves: `fuka`)
        if self.owner != BUILTIN && e.systems != [SystemKind::VacuumTree] && e.systems != [SystemKind::FluidTree] {
            return Err(format!("initial data kind '{}': an extension's initial data run on vacuum_tree or, with a fluid, on fluid_tree (set systems = &[SystemKind::VacuumTree] or &[SystemKind::FluidTree])", e.kind));
        }
        self.initial_data.push(Piece { owner: self.owner, name, entry: e });
        Ok(())
    }

    /// Add an observer kind.
    /// An error is a [`crate::Error::Extension`].
    pub fn observer(&mut self, e: ObserverEntry) -> crate::Result<()> {
        self.observer_s(e).map_err(crate::Error::extension)
    }

    fn observer_s(&mut self, e: ObserverEntry) -> Result<(), String> {
        let name = self.named(e.kind);
        if let Some(p) = self.observers.iter().find(|p| p.name == name) {
            return Err(Self::taken("observer kind", &name, p.owner, self.owner));
        }
        check_name(e.kind)?;
        self.check_keys(&format!("observer kind '{}'", e.kind), e.keys)?;
        if e.build.is_none() && self.owner != BUILTIN {
            return Err(format!("observer kind '{}': an extension's entry needs a build function", e.kind));
        }
        if e.build.is_some() && e.systems.iter().any(|s| matches!(s, SystemKind::SingleGrid | SystemKind::Ext(_))) {
            return Err(format!("observer kind '{}': observers of run files observe vacuum_tree, point_star or fluid_tree", e.kind));
        }
        if self.owner != BUILTIN && e.systems.contains(&SystemKind::Cosmology) {
            return Err(format!("observer kind '{}': an extension's observers see vacuum_tree, point_star and fluid_tree, not a universe", e.kind));
        }
        self.observers.push(Piece { owner: self.owner, name, entry: e });
        Ok(())
    }

    /// Add a top-level table.
    /// An error is a [`crate::Error::Extension`].
    pub fn section(&mut self, e: SectionEntry) -> crate::Result<()> {
        self.section_s(e).map_err(crate::Error::extension)
    }

    /// Add a table that gives every box its matter.
    /// An error is a [`crate::Error::Extension`].
    pub fn matter(&mut self, e: MatterEntry) -> crate::Result<()> {
        self.section(SectionEntry { table: e.table, keys: e.keys, systems: &[SystemKind::VacuumTree], doc: e.doc, build: None, matter: Some(e.build) })
    }

    fn section_s(&mut self, e: SectionEntry) -> Result<(), String> {
        let name = section_name(self.owner, e.table);
        if let Some(p) = self.sections.iter().find(|p| p.name == name) {
            return Err(Self::taken("run-file table", &name, p.owner, self.owner));
        }
        check_name(e.table)?;
        self.check_keys(&format!("run-file table '{}'", e.table), e.keys)?;
        if !e.is_built() && self.owner != BUILTIN {
            return Err(format!("run-file table '{}': an extension's entry needs a build function", e.table));
        }
        // (the built-in tables with build functions, `[neutrinos]`, apply to stars on refinement boxes: their physics
        // lives in the core crates, where the fluid tree and the GPU crate know it)
        if e.is_built() && e.systems != [SystemKind::VacuumTree] && self.owner != BUILTIN {
            return Err(format!("run-file table '{}': an extension's tables apply to vacuum_tree only (set systems = [SystemKind::VacuumTree])", e.table));
        }
        self.sections.push(Piece { owner: self.owner, name, entry: e });
        Ok(())
    }

    /// The entry of an initial-data kind, by the name a run file gives it.
    pub fn initial_data_entry(&self, kind: &str) -> Option<&InitialDataEntry> {
        self.initial_data.iter().find(|p| p.name == kind).map(|p| &p.entry)
    }
    /// The entry of an observer kind, by the name a run file gives it.
    pub fn observer_entry(&self, kind: &str) -> Option<&ObserverEntry> {
        self.observers.iter().find(|p| p.name == kind).map(|p| &p.entry)
    }
    /// The entry of a table, by the name a run file gives it.
    pub fn section_entry(&self, table: &str) -> Option<&SectionEntry> {
        self.sections.iter().find(|p| p.name == table).map(|p| &p.entry)
    }
    /// Every initial-data kind, as a run file names it, in the order registered.
    pub fn initial_data_kinds(&self) -> Vec<&str> {
        self.initial_data.iter().map(|p| p.name.as_str()).collect()
    }
    /// Every observer kind, as a run file names it, in the order registered.
    pub fn observer_kinds(&self) -> Vec<&str> {
        self.observers.iter().map(|p| p.name.as_str()).collect()
    }
    /// Every table, as a run file names it, in the order registered.
    pub fn section_tables(&self) -> Vec<&str> {
        self.sections.iter().map(|p| p.name.as_str()).collect()
    }

    /// The pieces `owner` registered (`roemer extensions`): one line per piece, `initial data <kind>: <doc>`,
    /// `observer <kind>: <doc>`, `table [<name>]: <doc>`, each followed by its keys.
    pub fn pieces_of(&self, owner: &str) -> Vec<String> {
        let keys = |k: &[KeySpec]| {
            if k.is_empty() {
                String::new()
            } else {
                format!(" (keys: {})", k.iter().map(|k| k.name).collect::<Vec<_>>().join(", "))
            }
        };
        let doc = |d: &str| if d.is_empty() { String::new() } else { format!(": {d}") };
        let mut v = Vec::new();
        v.extend(self.initial_data.iter().filter(|p| p.owner == owner).map(|p| format!("initial data kind \"{}\"{}{}", p.name, doc(p.entry.doc), keys(p.entry.keys))));
        v.extend(self.sections.iter().filter(|p| p.owner == owner).map(|p| format!("table [{}]{}{}", p.name, doc(p.entry.doc), keys(p.entry.keys))));
        v.extend(self.observers.iter().filter(|p| p.owner == owner).map(|p| format!("observer kind \"{}\"{}{}", p.name, doc(p.entry.doc), keys(p.entry.keys))));
        v
    }

    /// The error for a piece `what` of an extension that the program does not have.
    pub(crate) fn no_extension(&self, name: &str, what: &str) -> String {
        format!("{what}: this file needs the extension `{name}`, which this program does not have")
    }

    /// The error for an `[[observe]] kind` that is not registered, without the place.
    fn unknown_observer(&self, kind: &str) -> String {
        if let Some((name, _)) = kind.split_once(':').filter(|(n, _)| !self.has_extension(n)) {
            return self.no_extension(name, &format!("kind = \"{kind}\""));
        }
        let kinds = self.observer_kinds();
        format!("kind: '{kind}'{} (one of {})", suggestion(kind, kinds.iter().copied()), kinds.join(", "))
    }

    fn has_extension(&self, name: &str) -> bool {
        self.initial_data.iter().map(|p| p.owner).chain(self.observers.iter().map(|p| p.owner)).chain(self.sections.iter().map(|p| p.owner)).any(|o| o == name)
    }

    /// The error for an `[initial_data] kind` that is not registered: the kinds there are, and the nearest name.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn unknown_initial_data(&self, kind: &str) -> String {
        let at = format!("[initial_data] kind = \"{kind}\"");
        if let Some((name, _)) = kind.split_once(':').filter(|(n, _)| !self.has_extension(n)) {
            return self.no_extension(name, &at);
        }
        let kinds = self.initial_data_kinds();
        // (a kind of another of the program's equations)
        if self.observer_kinds().len() > 3 && builtin::gh().initial_data_entry(kind).is_some() {
            return format!("{at} belongs to [evolution] formulation = \"gh\" and to system = \"scalar_gauss_bonnet\" (kinds: {})", kinds.join(", "));
        }
        if self.observer_kinds().len() <= 3 && Self::builtin().initial_data_entry(kind).is_some() {
            return format!("{at} is not available with these equations (kinds: {})", kinds.join(", "));
        }
        format!("{at}: not a kind this program knows{} (kinds: {})", suggestion(kind, kinds.iter().copied()), kinds.join(", "))
    }

    /// The error for a top-level key that is not a registered table.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn unknown_section(&self, key: &str) -> String {
        let tables: Vec<&str> = self.section_tables().into_iter().filter(|t| !t.contains('.')).collect();
        let names = ["format", "defaults", "system"].into_iter().chain(tables.iter().copied());
        format!("unknown section or key '{key}'{} (tables: {})", suggestion(key, names), tables.join(", "))
    }

    /// The extension's initial data of `rf`, built ([`InitialDataEntry::build`]); `None` for a built-in kind.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn initial_data_of(&self, rf: &RunFile) -> crate::Result<Option<Box<dyn InitialData>>> {
        self.initial_data_of_s(rf).or_kind(crate::Error::run_file)
    }

    fn initial_data_of_s(&self, rf: &RunFile) -> crate::Result<Option<Box<dyn InitialData>>> {
        let Some((kind, table)) = rf.initial_data.registered() else { return Ok(None) };
        let e = self.initial_data_entry(kind).ok_or_else(|| self.unknown_initial_data(kind))?;
        match e.build {
            Some(b) => b(table).map(Some).map_err(|e| e.prefixed(format!("[initial_data] {kind}"))),
            None => Err(format!("[initial_data] kind = \"{kind}\": read by the package, not as an extension's table").into()),
        }
    }

    /// The initial data of `rf` that a build function makes, prepared for the run ([`InitialData::prepare`]); `None` for a kind that the
    /// package reads itself.
    pub(crate) fn prepared(&self, rf: &RunFile) -> crate::Result<Option<Prepared>> {
        let Some(data) = self.initial_data_of(rf)? else { return Ok(None) };
        let kind = d_kind(rf);
        let entry = self.initial_data_entry(kind).ok_or_else(|| self.unknown_initial_data(kind))?;
        Prepared::new(data, entry, rf).map(Some).map_err(|e| e.prefixed(format!("[initial_data] {kind}")))
    }

    /// The extensions' physics of `rf` (its extension tables, built), in the file's order.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn physics_of(&self, rf: &RunFile) -> crate::Result<Vec<(String, Box<dyn Physics>)>> {
        self.physics_of_s(rf).or_kind(crate::Error::run_file)
    }

    fn physics_of_s(&self, rf: &RunFile) -> crate::Result<Vec<(String, Box<dyn Physics>)>> {
        rf.sections
            .iter()
            .map(|(name, t)| {
                let e = self.section_entry(name).ok_or_else(|| self.unknown_section(name))?;
                let built = e.built(t).ok_or_else(|| format!("[{name}] is read by the package"))?;
                Ok((name.clone(), built.map_err(|e| e.map_message(|m| format!("[{name}] {m}")))?))
            })
            .collect()
    }

    /// The matter of `rf`'s boxes: from its initial data or one of its extension tables (at most one supplies it).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn matter_of(&self, rf: &RunFile) -> crate::Result<Option<Arc<dyn Matter>>> {
        self.matter_of_s(rf).or_kind(crate::Error::run_file)
    }

    fn matter_of_s(&self, rf: &RunFile) -> crate::Result<Option<Arc<dyn Matter>>> {
        Ok(self.supplied(rf)?.map(|(_, m)| m))
    }

    /// The piece that supplies the matter, and the matter.
    fn supplied(&self, rf: &RunFile) -> crate::Result<Option<(String, Arc<dyn Matter>)>> {
        let mut found: Vec<(String, Arc<dyn Matter>)> = Vec::new();
        if let Some(d) = self.initial_data_of(rf)?
            && let Some(m) = d.matter()
        {
            found.push((format!("[initial_data] kind = \"{}\"", d_kind(rf)), m));
        }
        for (name, p) in self.physics_of(rf)? {
            if let Some(m) = p.matter() {
                found.push((format!("[{name}]"), m));
            }
        }
        match found.len() {
            0 => Ok(None),
            1 => Ok(found.pop()),
            _ => Err(format!("{} and {} both supply the boxes' matter; a run carries one", found[0].0, found[1].0).into()),
        }
    }

    /// The system that runs `rf`.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn system_of(rf: &RunFile) -> SystemKind {
        if crate::spacetime::cosmology::run::is_cosmological(rf) {
            return SystemKind::Cosmology;
        }
        if rf.initial_data.is_star() {
            if crate::run::runner::refined_fluid_run(rf) { SystemKind::FluidTree } else { SystemKind::PointStar }
        } else {
            SystemKind::VacuumTree
        }
    }

    /// The extensions' observers of a run on `system`: one entry per `[[observe]]`, `Some` for an extension's kind
    /// (built), `None` for a built-in one.
    pub(crate) fn ext_observers(&self, rf: &RunFile, system: SystemKind, name: &str, out_dir: &std::path::Path, initial_data: Option<&dyn InitialData>) -> crate::Result<Vec<Option<BuiltObserver>>> {
                rf.observe
            .iter()
            .enumerate()
            .map(|(i, o)| {
                let Some(build) = self.observer_entry(&o.kind).and_then(|e| e.build) else { return Ok(None) };
                let args = ObserverArgs { spec: o, rf, system, series: &o.name, name, out_dir, initial_data };
                let b = build(&args).map_err(|e| e.prefixed(format!("[[observe {}]] {}", i + 1, o.kind)))?;
                Ok(Some(b))
            })
            .collect()
    }

    /// The checks of the extensions' pieces on a parsed file (also made by [`crate::run::runfile::parse_with`]): each
    /// extension observer's system and required initial data, each table's system.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn check_pieces(&self, rf: &RunFile) -> crate::Result<()> {
        self.check_pieces_s(rf).or_kind(crate::Error::run_file)
    }

    fn check_pieces_s(&self, rf: &RunFile) -> crate::Result<()> {
        let system = Self::system_of(rf);
        if system == SystemKind::Cosmology {
            crate::spacetime::cosmology::run::check(rf)?;
        }
        // (a star's grids have the radiative boundary only; the key was ignored)
        if rf.grid.periodic && rf.initial_data.is_star() {
            return Err(format!("[boundary] kind = \"periodic\" is not available for stars (kind = \"{}\"): leave it out", d_kind(rf)).into());
        }
        // (the default is what such runs had all along)
        let edge = rf.evolution.outer_edge;
        if edge != Default::default() && (rf.grid.periodic || rf.evolution.cowling) {
            let why = if rf.grid.periodic { "a periodic box (it has no edge)" } else { "cowling = true (the spacetime is not evolved)" };
            return Err(format!("[boundary] kind = \"{}\" has no effect with {why}: leave it out", edge.name()).into());
        }
        if rf.evolution.outer_edge_fall_off != 1.0 && (edge != Default::default() || rf.grid.periodic || rf.evolution.cowling) {
            return Err("[boundary] fall_off acts with kind = \"interior_rate\" only: leave it out".into());
        }
        let join = rf.evolution.join_order;
        if join != Default::default() {
            let n = join.points();
            if rf.initial_data.is_star() {
                return Err(format!("[evolution] join_order = {n} is for runs without a fluid; the boxes of a fluid's run are joined with order 4, its cells in a way of their own ([fluid] prolongation): leave it out").into());
            }
            if rf.grid.levels < 2 {
                return Err(format!("[evolution] join_order = {n} has no effect with one level (nothing is joined): leave it out").into());
            }
        }
        let edges = rf.evolution.join_edges;
        edges.check(join)?;
        if rf.initial_data.is_star() {
            edges.only_default("with a fluid")?;
        }
        if rf.grid.levels < 2 {
            edges.only_default("with one level (nothing is joined)")?;
        }
        if rf.device.is_gpu() && rf.device.memory.ram_expansion {
            edges.only_default("with RAM expansion")?;
        }
        if rf.device.is_gpu() && edges.refill && !rf.device.cards.first_card_only() {
            return Err("[evolution] join_refill = true is not available on several cards or in blocks: leave it out".into());
        }
        if let Some((kind, _)) = rf.initial_data.registered() {
            self.initial_data_entry(kind).ok_or_else(|| self.unknown_initial_data(kind))?;
        }
        if let Some((piece, m)) = self.supplied(rf)? {
            let (name, n) = (m.name(), m.field_names().len());
            if n > MAX_MATTER_FIELDS {
                return Err(format!("{piece}: the matter \"{name}\" has {n} fields, and at most {MAX_MATTER_FIELDS} can be evolved").into());
            }
            // (a universe's matter has kernels of its own)
            if rf.device.is_gpu() && system != SystemKind::Cosmology && m.written().is_none() {
                return Err(format!(
                    "[device] kind = \"gpu\": the matter \"{name}\" of {piece} is a `Matter` with functions of its own, which run on the processor only. Write it as a `PointMatter` to run on a card, or choose kind = \"cpu\""
                )
                .into());
            }
        }
        for (name, p) in self.physics_of(rf)? {
            p.check(rf).map_err(|e| e.map_message(|m| if m.starts_with('[') { m.to_string() } else { format!("[{name}] {m}") }))?;
        }
        for name in rf.sections.keys() {
            let e = self.section_entry(name).ok_or_else(|| self.unknown_section(name))?;
            if !e.systems.contains(&system) {
                return Err(format!("[{name}] applies to {} runs, and this file runs as {}", systems_text(e.systems), system.name()).into());
            }
        }
        if rf.initial_data.is_star()
            && let Some((piece, m)) = self.supplied(rf)?
        {
            return Err(format!("{piece}: the matter \"{}\" cannot be evolved beside a fluid", m.name()).into());
        }
        for (i, o) in rf.observe.iter().enumerate() {
            let Some(e) = self.observer_entry(&o.kind) else { continue };
            if e.build.is_none() {
                continue;
            }
            if !e.systems.contains(&system) {
                return Err(format!("[[observe {}]] {}: observes {} runs, and this file runs as {}", i + 1, o.kind, systems_text(e.systems), system.name()).into());
            }
            let owner = self.observers.iter().find(|p| p.name == o.kind).map_or(BUILTIN, |p| p.owner);
            let (tables, kinds): (Vec<&str>, Vec<&str>) = e.requires.iter().partition(|r| r.starts_with('['));
            for t in tables {
                let t = t.trim_start_matches('[').trim_end_matches(']');
                let own = section_name(owner, t);
                let t = if self.section_entry(&own).is_some() { own } else { t.to_string() };
                if !rf.sections.contains_key(&t) {
                    return Err(format!("[[observe {}]] {}: needs [{t}]", i + 1, o.kind).into());
                }
            }
            let kinds: Vec<String> = kinds
                .into_iter()
                .map(|k| Some(format!("{owner}:{k}")).filter(|own| self.initial_data.iter().any(|p| p.name == *own)).unwrap_or_else(|| k.to_string()))
                .collect();
            if !kinds.is_empty() && !kinds.iter().any(|k| k == d_kind(rf)) {
                return Err(format!("[[observe {}]] {}: needs [initial_data] kind = {}", i + 1, o.kind, kinds.iter().map(|k| format!("\"{k}\"")).collect::<Vec<_>>().join(" or ")).into());
            }
        }
        Ok(())
    }
}

/// The table `table` of `owner` as a run file writes it.
fn section_name(owner: &str, table: &str) -> String {
    match owner {
        BUILTIN => table.to_string(),
        o if o == table => format!("{}.{o}", keys::EXTENSION),
        o => format!("{}.{o}.{table}", keys::EXTENSION),
    }
}

/// The runner's checks and descriptions with this registry's pieces ([`crate::run::runner`]'s functions of the same
/// names use the built-in registry).
impl Registry {
    /// [`crate::run::runner::validate`].
    pub fn validate(&self, rf: &RunFile) -> crate::Result<()> {
        crate::run::runner::validate_in(rf, self).or_kind(crate::Error::run_file)
    }
    /// [`crate::run::runner::describe`], with the lines of an extension's initial data and tables.
    pub fn describe(&self, rf: &RunFile) -> String {
        crate::run::runner::describe_in(rf, self)
    }
    /// [`crate::run::runner::check_layout`].
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn check_layout(&self, rf: &RunFile) -> crate::Result<()> {
        crate::run::runner::check_layout_in(rf, self).or_kind(crate::Error::run_file)
    }
    /// The boxes of a vacuum run, planned without making a grid ([`crate::run::cards::layouts`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn box_layouts(&self, rf: &RunFile) -> crate::Result<Vec<crate::run::cards::Layout>> {
        crate::run::cards::layouts(rf, self).map_err(crate::Error::run_file)
    }
    /// [`crate::run::runner::memory_estimate_gb`], with the matter's fields.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn memory_estimate_gb(&self, rf: &RunFile) -> f64 {
        crate::run::runner::memory_estimate_gb_in(rf, self)
    }
    /// [`crate::run::runner::build`] (a vacuum tree's boxes with their initial data), then each extension table's
    /// [`Physics::setup_tree`].
    /// An error is a [`crate::Error::InitialData`] (or the kind it has, e.g. a table that is not known).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn build(&self, rf: &RunFile) -> crate::Result<RefinedTree> {
        self.build_with_masses(rf).map(|b| b.0)
    }

    /// [`Registry::build`] and the masses of the bodies ([`crate::run::masses`]).
    pub(crate) fn build_with_masses(&self, rf: &RunFile) -> crate::Result<(RefinedTree, Vec<crate::run::masses::Mass>)> {
        let (mut r, masses, _) = crate::run::runner::build_with_masses(rf, None, self).or_kind(crate::Error::initial_data)?;
        for (_, p) in self.physics_of(rf)? {
            p.setup_tree(&mut r, rf).or_kind(crate::Error::initial_data)?;
        }
        Ok((r, masses))
    }
}

/// The guide's page of every key of a run file (`docs/guide/src/run-file-keys.md`), written from the table of keys.
#[doc(hidden)]
pub fn keys_page() -> String {
    let (mut out, mut seen) = (KEYS_PAGE.to_string(), Vec::new());
    out += &keys::top_reference();
    let parts = [
        ("The blocks", "", Registry::builtin()),
        ("The generalized harmonic formulation", "With `system = \"vacuum\"` and `[evolution] formulation = \"gh\"`.\n\n", builtin::gh()),
        ("Scalar–Gauss–Bonnet gravity", "With `system = \"scalar_gauss_bonnet\"`.\n\n", builtin::sgb()),
    ];
    for (title, when, reg) in parts {
        out += &format!("## {title}\n\n{when}");
        out += &keys::reference(reg, &mut seen);
    }
    out.trim_end().to_string() + "\n"
}

const KEYS_PAGE: &str = "# Every key of a run file

Every table and key of a run file, with the values it may have, its default and its unit. How they work together is told in the
[run-file reference](run-files.md). The program prints a message that names the key when a file has one that is unknown, has a value that is not
allowed, contradicts another key, or would change nothing in the run.

Units: G = c = 1, with a length L of your choice (for stars with a named equation of state or a table, the mass of the Sun: 1.4766 km). A key
in another unit has the unit in its name. A key without a default is required or, with a dash, may be left out: then what it is for is not
done. Numbers are finite, whole numbers 0 or more. The path of a file counts from the folder of the run file.

";

/// The `[initial_data] kind` of `rf` (the built-in kinds' names too).
fn d_kind(rf: &RunFile) -> &str {
    match &rf.initial_data {
        InitialDataSpec::Flat => "flat",
        InitialDataSpec::Punctures(..) => "punctures",
        InitialDataSpec::Tov { .. } => "tov",
        InitialDataSpec::Xcts(_) => "xcts",
        InitialDataSpec::Stars { .. } => "stars",
        InitialDataSpec::Lorene(_) => "lorene",
        InitialDataSpec::Other { kind, .. } => kind,
        InitialDataSpec::Fluid(f) => &f.kind,
    }
}

fn systems_text(s: &[SystemKind]) -> String {
    s.iter().map(|k| k.name()).collect::<Vec<_>>().join(" or ")
}

/// A name of an extension or a piece: lower-case letters, digits and `_`, as the built-in ones.
fn check_name(n: &str) -> Result<(), String> {
    if n.is_empty() || !n.chars().all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_') {
        return Err(format!("'{n}': a name is lower-case letters, digits and '_'"));
    }
    Ok(())
}

/// The edit distance of two names (Levenshtein, by characters).
fn distance(a: &str, b: &str) -> usize {
    let (a, b): (Vec<char>, Vec<char>) = (a.chars().collect(), b.chars().collect());
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for i in 1..=a.len() {
        let mut prev = row[0];
        row[0] = i;
        for j in 1..=b.len() {
            let cur = row[j];
            row[j] = (prev + usize::from(a[i - 1] != b[j - 1])).min(row[j] + 1).min(row[j - 1] + 1);
            prev = cur;
        }
    }
    row[b.len()]
}

/// The nearest of `names` to `given`, if close enough to be a misspelling (one edit, or up to a third of the name's
/// length): `"; did you mean 'x'?"`, else empty.
#[cfg_attr(not(feature = "internals"), doc(hidden))]
pub fn suggestion<'a>(given: &str, names: impl Iterator<Item = &'a str>) -> String {
    let best = names.map(|n| (distance(given, n), n)).filter(|(d, n)| *d > 0 && *d <= 1.max(n.chars().count() / 3)).min_by_key(|(d, _)| *d);
    best.map_or(String::new(), |(_, n)| format!("; did you mean '{n}'?"))
}

/// The built-in registry and two extension kinds that take any keys (`test:my_extension`, `test:my_kind`), for the
/// crate's tests of extension tables in identities and the parser.
#[cfg(test)]
pub(crate) fn for_tests() -> Registry {
    struct Nothing;
    impl InitialData for Nothing {
        fn describe(&self) -> String {
            "nothing".into()
        }
        fn at(&self, _x: [f64; 3], _p: &mut PointState) -> crate::Result<()> {
            Err("a test kind".into())
        }
    }
    const ANY: &[KeySpec] = &[KeySpec::new("amplitude", KeyType::Any), KeySpec::new("name", KeyType::Any), KeySpec::new("list", KeyType::Any), KeySpec::new("nested", KeyType::Any)];
    let mut r = Registry::builtin().clone();
    r.as_owner("test", |r| {
        for kind in ["my_extension", "my_kind"] {
            r.initial_data(InitialDataEntry { kind, keys: ANY, systems: &[SystemKind::VacuumTree], start: Start::Chosen, doc: "", build: Some(|_| Ok(Box::new(Nothing))) })?;
        }
        Ok(())
    })
    .unwrap();
    r
}

#[cfg(test)]
mod tests;
