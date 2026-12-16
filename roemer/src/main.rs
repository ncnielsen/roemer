//! The `roemer` program: the library's [`roemer::cli::main_with`] with the extensions enabled as cargo features.
fn main() -> std::process::ExitCode {
    roemer::cli::main_with(std::env::args().skip(1).collect(), &roemer::cli::builtin_extensions())
}
