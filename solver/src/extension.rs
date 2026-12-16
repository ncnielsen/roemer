//! Extensions: how a crate adds to `roemer` without changing it (roadmap 6x-g): a study's experiment, new
//! physics, an importer of initial data, observers, private research code.
//!
//! The package reads format-2 run files itself. A study that needs more (its own run-file format, its own
//! runner and measurements) implements [`Extension`] in its crate; a program is then built with the extensions
//! it wants, so the general tool installs without any study:
//!
//! ```ignore
//! // the whole main.rs of a program with one extension
//! fn main() -> std::process::ExitCode {
//!     roemer::cli::main_with(std::env::args().skip(1).collect(), &[&my_study::MyStudy])
//! }
//! ```
//!
//! `roemer` itself ships each of the repository's extensions behind a cargo feature
//! (`cargo install roemer --features NAME`). Extensions are compiled in, not loaded at run time: Rust has no
//! stable binary interface, and compiled-in code keeps GPU support and bit-for-bit results.
use std::path::Path;

/// An extension of `roemer`: run files the package does not read itself.
pub trait Extension: Sync {
    /// Short name, as in the cargo feature that enables it (e.g. `"name"`).
    fn name(&self) -> &'static str;
    /// One line: what it adds (`roemer extensions`).
    fn about(&self) -> &'static str;
    /// Whether this extension reads a run file with this text. Called only for files that are not format 2;
    /// the first extension that claims a file handles it.
    fn claims(&self, text: &str) -> bool;
    /// Parse and check the file; a one-line description of the run, or what is wrong.
    fn check(&self, name: &str, text: &str) -> Result<String, String>;
    /// Run the file, writing its results into `out`; progress lines go to `log`.
    fn run(&self, name: &str, text: &str, out: &Path, log: &mut dyn FnMut(&str)) -> Result<(), String>;
    /// `roemer convert`: the file rewritten in the extension's current format (written as FILE.toml), if the extension
    /// converts; `None` if it has nothing to convert.
    fn convert(&self, _text: &str) -> Option<Result<String, String>> {
        None
    }
    /// Whether the run evolves on the GPU, so that `roemer` prepares the next file's initial data (with
    /// [`prepare`](Self::prepare)) on the processor meanwhile (roadmap 3w-a). Default: no.
    fn evolves_on_gpu(&self, _text: &str) -> bool {
        false
    }
    /// The run's initial data, computed ahead (on another thread, while the previous run evolves): `None` if the
    /// extension prepares nothing or the run does not need it now (finished, or resuming from a checkpoint). The result
    /// is handed to [`run_prepared`](Self::run_prepared) when the file's turn comes; it must be exactly what
    /// [`run`](Self::run) would compute itself, so results stay bit for bit the same. Default: `None`.
    fn prepare(&self, _name: &str, _text: &str, _out: &Path) -> Option<Result<Prepared, String>> {
        None
    }
    /// [`run`](Self::run) with initial data from [`prepare`](Self::prepare). Default: ignores them and runs.
    fn run_prepared(&self, name: &str, text: &str, out: &Path, _prepared: Prepared, log: &mut dyn FnMut(&str)) -> Result<(), String> {
        self.run(name, text, out, log)
    }
}

/// Initial data an extension prepared ahead ([`Extension::prepare`]); only the extension itself knows the type.
pub type Prepared = Box<dyn std::any::Any + Send>;
