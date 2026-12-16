# Extending the software: study plugins

Sooner or later a study outgrows what a run file can say. When that happens, you shouldn't have to fork the
software to carry on: it's built to be extended without changing it. Two extension points cover most needs:

- **Your own matter** plugs into the evolution through the `Matter` trait, on the processor and the GPU
  ([Your own matter](matter.md)).
- **Your own study** plugs into the `roemer` program as a *study plugin*: its own run-file format, its own runner
  and measurements, its own conversion of old files. This chapter describes plugins.

A plugin lives in the study's own crate. The software never depends on it, and the general `roemer` installs
without it; a program that needs the study is built with it. The spacetime-pumping study is the first plugin,
and it's used as the example throughout.

## When to write a plugin

Before you write one, check whether you need to. Often you don't:

| Your runs need | Use |
|---|---|
| Grids, black holes, stars, the built-in observers | a format-2 run file; no plugin |
| A new kind of matter | the `Matter` trait, from a format-2 run or from code |
| Their own run files, runner or measurements, run by `roemer` like any other file | a study plugin |
| Full control in your own program | the library directly ([Using the library](library.md)) |

## The interface

The whole interface is one trait. A plugin implements `numerical_relativity::plugin::StudyPlugin`:

| Method | What it does |
|---|---|
| `name()` | a short name, the same as the cargo feature that enables it (for example `pump`) |
| `about()` | one line for `roemer plugins` |
| `claims(text)` | whether the plugin reads a run file with this text; asked only for files that are not format 2, and the first plugin that claims a file handles it |
| `check(name, text)` | parse and check the file: a one-line description, or what is wrong |
| `run(name, text, out, log)` | run the file, write the results into the folder `out`, report progress through `log` |
| `convert(text)` | optional: the file rewritten in the plugin's current format, for `roemer convert` |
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

Here's the skeleton of a plugin. Most of the work is in your own parser and runner; the plugin just connects
them to `roemer`:

```rust
# mod my_study {
#     pub struct Spec { pub points: usize, pub t_end: f64 }
#     pub fn parse(_text: &str) -> Result<Spec, String> { todo!() }
#     pub fn run(_spec: &Spec, _out: &std::path::Path, _name: &str, _log: impl FnMut(&str)) -> Result<(), String> { todo!() }
# }
use numerical_relativity::plugin::StudyPlugin;
use std::path::Path;

pub struct Plugin;

impl StudyPlugin for Plugin {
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

## Building a program with plugins

To use your plugin, you build your own copy of `roemer` with it. That's easier than it sounds, because
`roemer` is also a library, and a program with your plugin is one function:

```rust,no_run
# mod my_study {
#     pub struct Plugin;
#     impl numerical_relativity::plugin::StudyPlugin for Plugin {
#         fn name(&self) -> &'static str { "my-study" }
#         fn about(&self) -> &'static str { "" }
#         fn claims(&self, _text: &str) -> bool { false }
#         fn check(&self, _name: &str, _text: &str) -> Result<String, String> { todo!() }
#         fn run(&self, _name: &str, _text: &str, _out: &std::path::Path, _log: &mut dyn FnMut(&str)) -> Result<(), String> { todo!() }
#     }
# }
// src/main.rs
fn main() -> std::process::ExitCode {
    roemer::cli::main_with(std::env::args().skip(1).collect(), &[&my_study::Plugin])
}
```

It behaves exactly like `roemer` (`run`, `check`, `convert`, `testbed`, `waves`, `plugins`), with your run files
added. Several plugins can be listed together.

The repository's own studies are built into `roemer` behind cargo features instead:

```sh
cargo install roemer --features pump     # with the spacetime-pumping study
roemer plugins                           # lists the plugins built in
```

## Why compiled in

You might wonder why plugins are compiled into the program rather than loaded from shared libraries at run
time. The reason is that Rust has no stable binary interface, so a separately compiled plugin would have to match the program's compiler and every dependency
exactly, and loading it would need unsafe code. Compiled in, a plugin is checked by the compiler against the
version of the software it is built with, costs nothing at run time, and keeps the guarantees of the rest of the code: GPU
support and results that are identical bit for bit.

## Keeping plugins working

There's a catch with compiled-in plugins: one that is off by default is not compiled by a default build, so a
change in the software could break it unnoticed. Two tests prevent that for the repository's plugins:

- `roemer`'s test `plugin_features` builds `roemer` with every plugin feature listed in its `Cargo.toml`
  (`[package.metadata.roemer] plugins`), and checks that each is registered.
- Each plugin's crate tests the plugin through `roemer`'s library: which files it claims, that every run file of
  the study checks, and that its runs work. The pumping study's test also runs a file and its converted form and
  requires the same bytes.

Both run with `cargo test --workspace`. If you're adding a new plugin to the repository, it adds its feature to `roemer/Cargo.toml`
(the feature, the `plugins` list) and one line in `builtin_plugins()`, and brings a test of its own.

## The pumping study as an example

If you'd like to see a real one, `studies/spacetime-pumping/src/plugin.rs` is a complete plugin in about eighty lines: it claims the study's run
files (format 1 and the older `key = value` form), checks that the light pulses fit the box, runs the nonlinear
code and its linear partner, prepares its CTT initial data ahead, and converts format 0 to format 1. Its results are byte for byte those of the
program before plugins existed.

## Not yet

One limit to be aware of: today a plugin handles whole run files. Plugins that add pieces to format-2 run files instead (an initial-data
kind, a source, an observer) are a possible later step on the [roadmap](https://numericalsolution.com/roadmap.html).
