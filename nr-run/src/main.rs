//! The `nr-run` program: the library's [`nr_run::main_with`] with the study plugins enabled as cargo features.
fn main() -> std::process::ExitCode {
    nr_run::main_with(std::env::args().skip(1).collect(), &nr_run::builtin_plugins())
}
