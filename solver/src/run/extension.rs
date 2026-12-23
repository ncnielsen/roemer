//! Extensions: how a crate adds to `roemer` without changing it: a research project's experiment, new
//! physics, an importer of initial data, observers, private research code.
//!
//! The software reads format-3 run files itself. A research project that needs more (its own run-file format, its own
//! runner and measurements) implements [`Extension`] in its crate; a program is then built with the extensions
//! it wants, so the general tool installs without any research project:
//!
//! ```ignore
//! // the whole main.rs of a program with one extension
//! fn main() -> std::process::ExitCode {
//!     roemer::cli::main_with(std::env::args().skip(1).collect(), &[&my_project::MyProject])
//! }
//! ```
//!
//! An extension can also add pieces to the software's own format-3 run files through the registry
//! ([`Extension::register`], [`crate::run::registry`]): an initial-data kind, a top-level table that sets up physics (the
//! matter on the boxes), an observer. `roemer extensions` lists them.
//!
//! `roemer` itself ships each of the repository's extensions behind a cargo feature
//! (`cargo install roemer --features NAME`). Extensions are compiled in, not loaded at run time: Rust has no
//! stable binary interface, and compiled-in code keeps GPU support and results that are computationally equivalent
//! (identical to the last bit).
use std::path::Path;

/// An extension of `roemer`: pieces of format-2 run files ([`Self::register`]: initial data, tables, observers) and
/// whole run files the package does not read itself ([`Self::claims`], [`Self::check`], [`Self::run`]). An extension
/// may do either or both.
pub trait Extension: Sync {
    /// Short name, as in the cargo feature that enables it (e.g. `"name"`).
    fn name(&self) -> &'static str;
    /// One line: what it adds (`roemer extensions`).
    fn about(&self) -> &'static str;
    /// Add the extension's pieces of format-2 run files to the registry: initial-data kinds, top-level tables,
    /// observers ([`crate::run::registry`]). A name another extension (or the package) already registered is an error.
    /// Default: none.
    fn register(&self, _r: &mut crate::run::registry::Registry) -> crate::Result<()> {
        Ok(())
    }
    /// Whether this extension reads a whole run file with this text. Called only for files that are not format 2;
    /// a file two extensions claim is an error ([`claimant`]). Default: no file.
    fn claims(&self, _text: &str) -> bool {
        false
    }
    /// Parse and check a file it claims; a one-line description of the run, or what is wrong.
    fn check(&self, _name: &str, _text: &str) -> crate::Result<String> {
        Err(format!("extension {} reads no run files of its own", self.name()).into())
    }
    /// Run a file it claims, writing its results into `out`; progress lines go to `log`.
    fn run(&self, _name: &str, _text: &str, _out: &Path, _log: &mut dyn FnMut(&str)) -> crate::Result<()> {
        Err(format!("extension {} reads no run files of its own", self.name()).into())
    }
    /// `roemer convert`: the file rewritten in the extension's current format (written as FILE.toml), if the extension
    /// converts; `None` if it has nothing to convert.
    fn convert(&self, _text: &str) -> Option<crate::Result<String>> {
        None
    }
    /// Whether the run evolves on the GPU, so that `roemer` prepares the next file's initial data (with
    /// [`prepare`](Self::prepare)) on the processor meanwhile. Default: no.
    fn evolves_on_gpu(&self, _text: &str) -> bool {
        false
    }
    /// The run's initial data, computed ahead (on another thread, while the previous run evolves): `None` if the
    /// extension prepares nothing or the run does not need it now (finished, or resuming from a checkpoint). The result
    /// is handed to [`run_prepared`](Self::run_prepared) when the file's turn comes; it must be exactly what
    /// [`run`](Self::run) would compute itself, so results stay computationally equivalent. Default: `None`.
    fn prepare(&self, _name: &str, _text: &str, _out: &Path) -> Option<crate::Result<Prepared>> {
        None
    }
    /// [`run`](Self::run) with initial data from [`prepare`](Self::prepare). Default: ignores them and runs.
    fn run_prepared(&self, name: &str, text: &str, out: &Path, _prepared: Prepared, log: &mut dyn FnMut(&str)) -> crate::Result<()> {
        self.run(name, text, out, log)
    }
}

/// Initial data an extension prepared ahead ([`Extension::prepare`]); only the extension itself knows the type.
pub type Prepared = Box<dyn std::any::Any + Send>;

/// The extension that reads a (non-format-2) run file with this text: `None` when none claims it, an error naming
/// both when two do.
pub fn claimant<'a>(extensions: &[&'a dyn Extension], text: &str) -> crate::Result<Option<&'a dyn Extension>> {
    let mut it = extensions.iter().filter(|e| e.claims(text));
    match (it.next(), it.next()) {
        (Some(a), Some(b)) => Err(format!("two extensions read this file: {} and {} (a program is built with one reader per run-file format)", a.name(), b.name()).into()),
        (a, _) => Ok(a.copied()),
    }
}
