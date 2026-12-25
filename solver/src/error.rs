//! The crate's error type: one [`Error`] for the public functions, with a variant per kind
//! of problem, so that a program (or the Python interface) can tell a bad run file from initial data that cannot
//! be set up, a checkpoint that cannot be resumed, a GPU that cannot be used or a run that failed while evolving.
//!
//! - **The text:** every variant holds its whole message, and `Display` prints exactly it (outputs' `result`
//!   attributes and logs depend on that).
//! - **Kinds by origin:** the run loop, the run-file reader, the registry, the checkpoint code, the initial-data
//!   solvers and the GPU backend say what kind their errors are. An extension's functions may name the kind too
//!   (`Err(Error::initial_data("…"))`); it arrives with the caller of the run. An error made from a text
//!   (`Err("…".into())`, [`Error::Other`]) gets the kind of the place that called the function ([`Error::or_kind`]).
//!   Code of your own that returns `String` can use `?` on both sides; an [`Error`] passed through it loses its kind.
//! - **Failures in a box:** [`Error::Numerics`] names the box `(level, index)` where a step failed, when known
//!   ([`Error::in_box`]); the failure snapshot of a refined fluid run uses it.

use std::fmt;

/// What can go wrong (see the module's description). `#[non_exhaustive]`: match with a `_` arm.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// A run file that cannot be read or fails its checks (a mistyped key, an unknown kind, a layout that cannot
    /// work).
    RunFile { message: String },
    /// An extension that cannot be registered (a duplicate kind, a table claimed twice).
    Extension { message: String },
    /// Initial data that cannot be set up: a solver that did not converge, a data file that is missing or does
    /// not cover the grid.
    InitialData { message: String },
    /// An equation of state that cannot be built or read (a table, piecewise-polytropic parameters).
    Eos { message: String },
    /// A checkpoint that cannot be read, resumed, branched from or written.
    Checkpoint { message: String },
    /// A GPU that cannot be used (none present, the driver, memory, kernel compilation).
    Device { message: String },
    /// A run's output that cannot be read or written.
    Output { message: String },
    /// A waveform that cannot be analysed.
    Waveform { message: String },
    /// A run that failed while evolving: a failed recovery, a state that is not finite. `offending_box`: the box
    /// `(level, index)` named by the failure, when known.
    Numerics { message: String, offending_box: Option<(usize, usize)> },
    /// The operating system refused (a file or folder that cannot be made, read or written).
    Io { message: String, kind: std::io::ErrorKind },
    /// An inconsistent configuration of a library [`crate::run::simulation::Simulation`] (`configuration: …`), or a
    /// layout of boxes that cannot work ([`crate::mesh::refinement_tree::RefinedTree::new`]).
    Config { message: String },
    /// A system or matter the chosen backend cannot run (`unsupported: …`).
    Unsupported { message: String },
    /// Anything else, also an error made from a text alone.
    Other(String),
}

/// The result of the crate's public functions.
pub type Result<T, E = Error> = std::result::Result<T, E>;

impl Error {
    pub fn run_file(m: impl Into<String>) -> Self {
        Error::RunFile { message: m.into() }
    }
    pub fn extension(m: impl Into<String>) -> Self {
        Error::Extension { message: m.into() }
    }
    pub fn initial_data(m: impl Into<String>) -> Self {
        Error::InitialData { message: m.into() }
    }
    pub fn eos(m: impl Into<String>) -> Self {
        Error::Eos { message: m.into() }
    }
    pub fn checkpoint(m: impl Into<String>) -> Self {
        Error::Checkpoint { message: m.into() }
    }
    pub fn device(m: impl Into<String>) -> Self {
        Error::Device { message: m.into() }
    }
    pub fn output(m: impl Into<String>) -> Self {
        Error::Output { message: m.into() }
    }
    pub fn waveform(m: impl Into<String>) -> Self {
        Error::Waveform { message: m.into() }
    }
    /// A failure while evolving, in no particular box.
    pub fn numerics(m: impl Into<String>) -> Self {
        Error::Numerics { message: m.into(), offending_box: None }
    }
    /// A failure in box `(l, i)`: the message `box (l, i): <e>`.
    pub fn in_box(l: usize, i: usize, e: impl fmt::Display) -> Self {
        Error::Numerics { message: format!("box ({l}, {i}): {e}"), offending_box: Some((l, i)) }
    }
    /// A failure in box `(l, i)` with the message `m` as it is.
    pub fn numerics_in(l: usize, i: usize, m: impl Into<String>) -> Self {
        Error::Numerics { message: m.into(), offending_box: Some((l, i)) }
    }
    /// The operating system's error `e` about `what` (a path): the message `<what>: <e>`.
    pub fn io(what: impl fmt::Display, e: &std::io::Error) -> Self {
        Error::Io { message: format!("{what}: {e}"), kind: e.kind() }
    }
    /// `configuration: <m>`.
    pub fn config(m: impl fmt::Display) -> Self {
        Error::Config { message: format!("configuration: {m}") }
    }
    /// `unsupported: <m>`.
    pub fn unsupported(m: impl fmt::Display) -> Self {
        Error::Unsupported { message: format!("unsupported: {m}") }
    }
    pub fn other(m: impl Into<String>) -> Self {
        Error::Other(m.into())
    }

    /// The whole message (what `Display` prints).
    pub fn message(&self) -> &str {
        match self {
            Error::RunFile { message }
            | Error::Extension { message }
            | Error::InitialData { message }
            | Error::Eos { message }
            | Error::Checkpoint { message }
            | Error::Device { message }
            | Error::Output { message }
            | Error::Waveform { message }
            | Error::Numerics { message, .. }
            | Error::Io { message, .. }
            | Error::Config { message }
            | Error::Unsupported { message }
            | Error::Other(message) => message,
        }
    }

    fn message_mut(&mut self) -> &mut String {
        match self {
            Error::RunFile { message }
            | Error::Extension { message }
            | Error::InitialData { message }
            | Error::Eos { message }
            | Error::Checkpoint { message }
            | Error::Device { message }
            | Error::Output { message }
            | Error::Waveform { message }
            | Error::Numerics { message, .. }
            | Error::Io { message, .. }
            | Error::Config { message }
            | Error::Unsupported { message }
            | Error::Other(message) => message,
        }
    }

    /// The box `(level, index)` a [`Error::Numerics`] names, if any.
    pub fn offending_box(&self) -> Option<(usize, usize)> {
        match self {
            Error::Numerics { offending_box, .. } => *offending_box,
            _ => None,
        }
    }

    /// The same error with `<prefix>: ` before its message (its kind and box kept).
    pub fn prefixed(mut self, prefix: impl fmt::Display) -> Self {
        let m = self.message_mut();
        *m = format!("{prefix}: {m}");
        self
    }

    /// The same error with its message replaced by `f(message)` (its kind and box kept).
    pub fn map_message(mut self, f: impl FnOnce(&str) -> String) -> Self {
        let m = self.message_mut();
        *m = f(m);
        self
    }

    /// An [`Error::Other`] made the kind `kind` (e.g. `Error::initial_data`); an error of a kind stays as it is.
    pub fn or_kind(self, kind: fn(String) -> Error) -> Self {
        match self {
            Error::Other(m) => kind(m),
            e => e,
        }
    }

    /// Whether the message contains `pat` (for tests and callers that looked into the `String` errors).
    pub fn contains(&self, pat: &str) -> bool {
        self.message().contains(pat)
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.message())
    }
}

impl std::error::Error for Error {}

/// An error equals a text when its message does.
impl PartialEq<str> for Error {
    fn eq(&self, other: &str) -> bool {
        self.message() == other
    }
}

impl PartialEq<&str> for Error {
    fn eq(&self, other: &&str) -> bool {
        self.message() == *other
    }
}

impl PartialEq<String> for Error {
    fn eq(&self, other: &String) -> bool {
        self.message() == other
    }
}

impl From<String> for Error {
    fn from(m: String) -> Self {
        Error::Other(m)
    }
}

impl From<&str> for Error {
    fn from(m: &str) -> Self {
        Error::Other(m.to_string())
    }
}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Error::Io { message: e.to_string(), kind: e.kind() }
    }
}

impl From<crate::run::checkpoint::Error> for Error {
    fn from(e: crate::run::checkpoint::Error) -> Self {
        Error::Checkpoint { message: e.to_string() }
    }
}

/// The text of an error, for code of your own that returns `String` (its kind is lost).
impl From<Error> for String {
    fn from(e: Error) -> Self {
        match e {
            Error::Other(m) => m,
            e => e.to_string(),
        }
    }
}

/// Giving errors a kind on the way out of a function.
pub trait ResultExt<T> {
    /// Errors without a kind (`String`s, [`Error::Other`]) become `kind`; errors of a kind stay as they are.
    fn or_kind(self, kind: fn(String) -> Error) -> Result<T>;
}

impl<T> ResultExt<T> for std::result::Result<T, String> {
    fn or_kind(self, kind: fn(String) -> Error) -> Result<T> {
        self.map_err(kind)
    }
}

impl<T> ResultExt<T> for Result<T> {
    fn or_kind(self, kind: fn(String) -> Error) -> Result<T> {
        self.map_err(|e| e.or_kind(kind))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Display is the message as it is; prefixes keep the kind and the box; strings convert both ways.
    #[test]
    fn messages_kinds_and_boxes() {
        let e = Error::in_box(1, 0, "con2prim failed");
        assert_eq!(e.to_string(), "box (1, 0): con2prim failed");
        assert_eq!(e.offending_box(), Some((1, 0)));
        let e = e.prefixed("t = 2");
        assert_eq!(e.to_string(), "t = 2: box (1, 0): con2prim failed");
        assert_eq!(e.offending_box(), Some((1, 0)));
        assert_eq!(Error::config("x").to_string(), "configuration: x");
        let o: Error = "plain".to_string().into();
        assert_eq!(o, Error::Other("plain".into()));
        assert!(matches!(o.clone().or_kind(Error::initial_data), Error::InitialData { .. }));
        assert!(matches!(Error::checkpoint("c").or_kind(Error::initial_data), Error::Checkpoint { .. }));
        let s: String = Error::run_file("bad key").into();
        assert_eq!(s, "bad key");
        let r: std::result::Result<(), String> = Err("m".into());
        assert_eq!(r.or_kind(Error::device).unwrap_err(), Error::device("m"));
        let io = std::io::Error::new(std::io::ErrorKind::NotFound, "gone");
        assert_eq!(Error::io("a.h5", &io).to_string(), "a.h5: gone");
    }
}
