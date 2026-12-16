# Extending the software: extensions

Sooner or later a study outgrows what a run file can say. When that happens, you shouldn't have to fork the
software to carry on: it's built to be extended without changing it. Two extension points cover most needs:

- **Your own matter** plugs into the evolution through the `Matter` trait, on the processor and the GPU
  ([Your own matter](matter.md)).
- **Your own code** plugs into the `roemer` program as an *extension*: its own run-file format, its own runner
  and measurements, its own conversion of old files. This chapter describes extensions.

An extension adds to Roemer without changing Roemer: a study's experiment, new physics, an importer of initial
data, observers, or private research code. It lives in its own crate. The software never depends on it, and the
general `roemer` installs without it; a program that needs it is built with it. Extensions are compiled in, not
loaded at run time (see [Why compiled in](#why-compiled-in)). The spacetime-pumping study is the first extension,
and it's used as the example throughout.

## When to write an extension

Before you write one, check whether you need to. Often you don't:

| Your runs need | Use |
|---|---|
| Grids, black holes, stars, the built-in observers | a format-2 run file; no extension |
| A new kind of matter | the `Matter` trait, from your own code (the library or an extension's runner); a format-2 run file has no key that selects it |
| Their own run files, runner or measurements, run by `roemer` like any other file | an extension |
| Full control in your own program | the library directly ([Using the library](library.md)) |

## The interface

The whole interface is one trait. An extension implements `numerical_relativity::extension::Extension`:

| Method | What it does |
|---|---|
| `name()` | a short name, the same as the cargo feature that enables it (for example `pump`) |
| `about()` | one line for `roemer extensions` |
| `claims(text)` | whether the extension reads a run file with this text; asked only for files that are not format 2, and the first extension that claims a file handles it |
| `check(name, text)` | parse and check the file: a one-line description, or what is wrong |
| `run(name, text, out, log)` | run the file, write the results into the folder `out`, report progress through `log` |
| `convert(text)` | optional: the file rewritten in the extension's current format, for `roemer convert` |
| `evolves_on_gpu(text)` | optional: whether the run evolves on the GPU, so `roemer` prepares the next file meanwhile |
| `prepare(name, text, out)` | optional: the run's initial data, computed ahead on another thread (or `None`: nothing to prepare now) |
| `run_prepared(name, text, out, prepared, log)` | optional: `run` with those data; by default it ignores them and calls `run` |

Only the first five are required. The last three are there for speed: they let `roemer` solve the next
file's initial data on the processor while the GPU evolves the current one
([GPU: several runs in a row](gpu.md#several-runs-in-a-row-initial-data-prepared-ahead)). `prepare` must compute
exactly what `run` would compute itself, so the results do not change; the pumping study prepares its CTT solve.

You get one thing for free: `roemer` reads and checks every file before it runs any of them, so a mistake in the
tenth file is found before hours of computing on the first nine. Format-2 files are always read by the software
itself.

## Writing one

Here's the skeleton of an extension. Most of the work is in your own parser and runner; the extension just
connects them to `roemer`:

```rust
# mod my_study {
#     pub struct Spec { pub points: usize, pub t_end: f64 }
#     pub fn parse(_text: &str) -> Result<Spec, String> { todo!() }
#     pub fn run(_spec: &Spec, _out: &std::path::Path, _name: &str, _log: impl FnMut(&str)) -> Result<(), String> { todo!() }
# }
use numerical_relativity::extension::Extension;
use std::path::Path;

pub struct MyStudy;

impl Extension for MyStudy {
    fn name(&self) -> &'static str { "my-study" }
    fn about(&self) -> &'static str { "my study: its run files (format my-1)" }
    fn claims(&self, text: &str) -> bool { text.contains("format = \"my-1\"") }
    fn check(&self, _name: &str, text: &str) -> Result<String, String> {
        let spec = my_study::parse(text)?;           // your parser
        Ok(format!("{} points, to t = {}", spec.points, spec.t_end))
    }
    fn run(&self, name: &str, text: &str, out: &Path, log: &mut dyn FnMut(&str)) -> Result<(), String> {
        let spec = my_study::parse(text)?;
        my_study::run(&spec, out, name, |line| log(line)) // your runner, built on the library
    }
}
```

Your runner is built on the library like any other program: the evolvers, matter, observers, checkpoints and the
GPU backend are all available, and the GPU results stay equal to the processor's bit for bit.

## Building a program with extensions

To use your extension, you build your own copy of `roemer` with it. That's easier than it sounds, because
`roemer` is also a library, and a program with your extension is one function:

```rust,no_run
# mod my_study {
#     pub struct MyStudy;
#     impl numerical_relativity::extension::Extension for MyStudy {
#         fn name(&self) -> &'static str { "my-study" }
#         fn about(&self) -> &'static str { "" }
#         fn claims(&self, _text: &str) -> bool { false }
#         fn check(&self, _name: &str, _text: &str) -> Result<String, String> { todo!() }
#         fn run(&self, _name: &str, _text: &str, _out: &std::path::Path, _log: &mut dyn FnMut(&str)) -> Result<(), String> { todo!() }
#     }
# }
// src/main.rs
fn main() -> std::process::ExitCode {
    roemer::cli::main_with(std::env::args().skip(1).collect(), &[&my_study::MyStudy])
}
```

It behaves exactly like `roemer` (`run`, `check`, `convert`, `testbed`, `waves`, `extensions`), with your run
files added. Several extensions can be listed together.

The repository's own extensions are built into `roemer` behind cargo features instead:

```sh
cargo install roemer --features pump     # with the spacetime-pumping study
roemer extensions                        # lists the extensions built in
```

## Why compiled in

You might wonder why extensions are compiled into the program rather than loaded from shared libraries at run
time. The reason is that Rust has no stable binary interface, so a separately compiled extension would have to
match the program's compiler and every dependency exactly, and loading it would need unsafe code. Compiled in, an
extension is checked by the compiler against the version of the software it is built with, costs nothing at run
time, and keeps the guarantees of the rest of the code: GPU support and results that are identical bit for bit.

## Keeping extensions working

There's a catch with compiled-in extensions: one that is off by default is not compiled by a default build, so a
change in the software could break it unnoticed. Two tests prevent that for the repository's extensions:

- `roemer`'s test `extension_features` builds `roemer` with every extension feature listed in its `Cargo.toml`
  (`[package.metadata.roemer] extensions`), and checks that each is registered.
- Each extension's crate tests the extension through `roemer`'s library: which files it claims, that every run
  file of the study checks, and that its runs work. The pumping study's test also requires the same bytes whether
  the next run's initial data are prepared ahead or not.

Both run with `cargo test --workspace`. If you're adding a new extension to the repository, it adds its feature to
`roemer/Cargo.toml` (the feature, the `extensions` list) and one line in `builtin_extensions()`, and brings a test
of its own.

## The pumping study as an example

If you'd like to see a real one, `studies/spacetime-pumping/src/extension.rs` is a complete extension in about
eighty lines: it claims the study's run files (format 1), checks that the light pulses fit the box, runs the
nonlinear code and its linear partner, and prepares its CTT initial data ahead. (Until 0.9 it also read the older
`key = value` form and converted it to format 1.) Its results are byte for byte those of the program before the extension interface
existed.

## Not yet

One limit to be aware of: today an extension handles whole run files. Extensions that add pieces to format-2 run
files instead (an initial-data kind, a source, an observer) are planned for 1.0, with the stable interface (see the
[roadmap](https://numericalsolution.com/roadmap.html)).
