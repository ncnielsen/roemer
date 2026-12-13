//! Study plugins: how a study's own crate extends `nr-run` (roadmap 6x-g).
//!
//! The package reads format-2 run files itself. A study that needs more (its own run-file format, its own
//! runner and measurements) implements [`StudyPlugin`] in its crate; a program is then built with the plugins
//! it wants, so the general tool installs without any study:
//!
//! ```ignore
//! // the whole main.rs of a program with one study plugin
//! fn main() -> std::process::ExitCode {
//!     nr_run::main_with(std::env::args().skip(1).collect(), &[&my_study::Plugin])
//! }
//! ```
//!
//! `nr-run` itself ships each of the repository's study plugins behind a cargo feature
//! (`cargo install nr-run --features NAME`). Plugins are compiled in, not loaded at run time: Rust has no
//! stable binary interface, and compiled-in code keeps GPU support and bit-for-bit results.
use std::path::Path;

/// A study's extension of `nr-run`: run files the package does not read itself.
pub trait StudyPlugin: Sync {
    /// Short name, as in the cargo feature that enables it (e.g. `"name"`).
    fn name(&self) -> &'static str;
    /// One line: what it adds (`nr-run plugins`).
    fn about(&self) -> &'static str;
    /// Whether this plugin reads a run file with this text. Called only for files that are not format 2;
    /// the first plugin that claims a file handles it.
    fn claims(&self, text: &str) -> bool;
    /// Parse and check the file; a one-line description of the run, or what is wrong.
    fn check(&self, name: &str, text: &str) -> Result<String, String>;
    /// Run the file, writing its results into `out`; progress lines go to `log`.
    fn run(&self, name: &str, text: &str, out: &Path, log: &mut dyn FnMut(&str)) -> Result<(), String>;
    /// `nr-run convert`: the file rewritten in the plugin's current format (written as FILE.toml), if the plugin
    /// converts; `None` if it has nothing to convert.
    fn convert(&self, _text: &str) -> Option<Result<String, String>> {
        None
    }
}
