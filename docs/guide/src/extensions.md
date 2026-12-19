# Extending the software: extensions

Sooner or later a study outgrows what a run file can say. When that happens, you shouldn't have to fork the
software to carry on: it's built to be extended without changing it. Two extension points cover most needs:

- **Your own matter** plugs into the evolution through the `Matter` trait, on the processor and the GPU
  ([Your own matter](matter.md)).
- **Your own code** plugs into the `roemer` program as an *extension*. Since 0.10 an extension can add **pieces
  to ordinary format-2 run files** (an initial-data kind, a top-level table that puts matter on the boxes, an
  observer) through the *registry*, and it can still bring **whole run files** of its own (its own format, runner
  and measurements). This chapter describes both.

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
| Your own initial data, matter on the boxes, or measurements, in otherwise ordinary runs | an extension that registers pieces of format-2 files ([below](#pieces-of-format-2-run-files-the-registry)) |
| A new kind of matter in your own program | the `Matter` trait ([Your own matter](matter.md)) |
| Their own run files, runner or measurements, run by `roemer` like any other file | an extension that claims its files |
| Full control in your own program | the library directly ([Using the library](library.md)) |

## The interface

The whole interface is one trait. An extension implements `numerical_relativity::run::extension::Extension`:

| Method | What it does |
|---|---|
| `name()` | a short name, the same as the cargo feature that enables it (for example `pump`) |
| `about()` | one line for `roemer extensions` |
| `register(registry)` | optional: add pieces of format-2 run files ([the registry](#pieces-of-format-2-run-files-the-registry)) |
| `claims(text)` | optional: whether the extension reads a whole run file with this text; asked only for files that are not format 2. Two extensions that claim the same file are an error |
| `check(name, text)` | parse and check the file: a one-line description, or what is wrong |
| `run(name, text, out, log)` | run the file, write the results into the folder `out`, report progress through `log` |
| `convert(text)` | optional: the file rewritten in the extension's current format, for `roemer convert` |
| `evolves_on_gpu(text)` | optional: whether the run evolves on the GPU, so `roemer` prepares the next file meanwhile |
| `prepare(name, text, out)` | optional: the run's initial data, computed ahead on another thread (or `None`: nothing to prepare now) |
| `run_prepared(name, text, out, prepared, log)` | optional: `run` with those data; by default it ignores them and calls `run` |

Only `name` and `about` are required. An extension that reads its own files implements `claims`, `check` and
`run`; one that adds pieces of format-2 files implements `register`. The last three are there for speed: they let `roemer` solve the next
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
use numerical_relativity::run::extension::Extension;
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
#     impl numerical_relativity::run::extension::Extension for MyStudy {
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
cargo install roemer --features light    # with the rotating-light study's pieces of format-2 files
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

## Pieces of format-2 run files: the registry

Often a study needs only one new piece in otherwise ordinary runs: its own initial data, matter on the boxes, or a
measurement. Since 0.10 an extension adds such pieces to format-2 run files, which then check, run, checkpoint,
resume and branch like any other: there is one run loop, and the pieces plug into it.

The pieces a program knows are held in a **registry** (`numerical_relativity::run::registry::Registry`). The built-in
ones (the tables `[grid]`, `[gauge]`, …, the initial-data kinds `flat`, `punctures`, `tov`, …, the observers
`constraints`, `horizon`, …) are entries in it too. An extension adds its own in `register`; a name that the
package or another extension already registered stops the program at start with both owners named:

```text
roemer: extension clash: initial data kind 'light_pulse' is registered twice: by light and by clash
```

Three kinds of entry:

| Entry | Names | Built into | Does |
|---|---|---|---|
| `InitialDataEntry` | `[initial_data] kind = "…"` | `InitialData` | fills the boxes (`fill_tree`), may say which matter they carry (`matter`) and where its objects are (`positions`, for chains of boxes), describes itself for `roemer check` |
| `SectionEntry` | a top-level table `[…]` | `Physics` | supplies the boxes' matter (`matter`), adjusts the tree after the initial data (`setup_tree`, its note stored in the output); checks the whole file (`check`), adds to the memory estimate (`memory_doubles_per_point`); for stars on refinement boxes switches its physics on in the fluid tree (`setup_fluid`) and keeps its state in named checkpoint sections (`save_fluid`, `restore_fluid`, `note_fluid`, `fields`) |
| `ObserverEntry` | `[[observe]] kind = "…"` | `BuiltObserver` | the columns of its series and an `Observer` of the run loop; its state goes into checkpoints (`save`, `restore`) |

Every entry lists its keys with their types (`KeySpec`, `KeyType`), so a misspelt or mistyped key is refused when
the file is read, with the nearest name suggested. The entry's build function then checks the values; it runs when
the file is read, so it must only check, not solve: solving belongs in `fill_tree`. An observer entry names the
systems it observes and, if it needs them, the initial-data kinds it requires (`requires`; a top-level table it
needs is written there as `"[name]"`, as the built-in `neutrinos` observer requires `"[neutrinos]"`).

Here is a complete extension that registers a table, an initial-data kind and an observer:

```rust,no_run
use numerical_relativity::run::extension::Extension;
use numerical_relativity::spacetime::matter::{Matter, Maxwell};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::run::registry::*;
use numerical_relativity::run::{ObserveCx, Observer, SystemView};
use std::sync::Arc;

/// `[light]`: electromagnetic fields on every box.
struct Light;
impl Physics for Light {
    fn describe(&self) -> String { "Maxwell's equations on every box".into() }
    fn matter(&self) -> Option<Arc<dyn Matter>> { Some(Arc::new(Maxwell)) }
}

/// `kind = "toroidal_pulse"`: a divergence-free electric field in flat space.
struct Pulse { amplitude: f64 }
impl InitialData for Pulse {
    fn describe(&self) -> String { format!("a toroidal electric field, A = {}", self.amplitude) }
    fn fill_tree(&self, r: &mut RefinedTree, _cx: &FillCx) -> Result<(), String> {
        r.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
        let a = self.amplitude;
        r.fill_em(|x| {
            let f = a * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])).exp();
            ([-x[1] * f, x[0] * f, 0.0], [0.0; 3])
        });
        Ok(())
    }
}

/// `kind = "div_e"`: the divergence of E inside a ball, on the coarsest box.
struct DivE { radius: f64 }
impl Observer for DivE {
    fn observe(&mut self, cx: &mut ObserveCx) -> Result<Option<Vec<f64>>, String> {
        let SystemView::Tree(v) = cx.view else { return Err("div_e observes refinement boxes".into()) };
        let c = numerical_relativity::fields::maxwell::em_constraints(&v.r.levels[0][0].grid, [0.0; 3], self.radius);
        Ok(Some(vec![cx.t, c.div_e_rms, c.div_e_max]))
    }
}

const VACUUM: &[SystemKind] = &[SystemKind::VacuumTree];

pub struct MyLight;
impl Extension for MyLight {
    fn name(&self) -> &'static str { "my-light" }
    fn about(&self) -> &'static str { "light on the boxes of format-2 runs" }
    fn register(&self, r: &mut Registry) -> numerical_relativity::Result<()> {
        r.section(SectionEntry { table: "light", keys: &[], systems: VACUUM, gpu: true, doc: "Maxwell on every box",
                                 build: Some(|_t| Ok(Box::new(Light))) })?;
        r.initial_data(InitialDataEntry {
            kind: "toroidal_pulse",
            keys: &[KeySpec { name: "amplitude", ty: KeyType::Number, doc: "A" }],
            systems: VACUUM,
            gpu: false,
            doc: "a toroidal electric field",
            build: Some(|t| {
                let amplitude = t.get("amplitude").and_then(|v| v.as_float()).unwrap_or(1e-3);
                if amplitude < 0.0 { return Err(format!("amplitude = {amplitude}: use A ≥ 0")); }
                Ok(Box::new(Pulse { amplitude }))
            }),
        })?;
        r.observer(ObserverEntry {
            kind: "div_e",
            keys: &[KeySpec { name: "radius", ty: KeyType::Number, doc: "the ball" }],
            systems: VACUUM,
            requires: &[],
            doc: "div E inside a ball",
            build: Some(|a| Ok(BuiltObserver {
                columns: vec!["t".into(), "div_e_rms".into(), "div_e_max".into()],
                observer: Box::new(DivE { radius: a.spec.number("radius").unwrap_or(4.0) }),
            })),
        })
    }
}

fn main() -> std::process::ExitCode {
    roemer::cli::main_with(std::env::args().skip(1).collect(), &[&MyLight])
}
```

A run file of this program then reads:

```toml
format = 3
[grid]
spacing = 0.5
points = 49
levels = 3
[initial_data]
kind = "toroidal_pulse"
amplitude = 1e-3
[light]
[evolution]
t_end = 10.0
[[observe]]
kind = "div_e"
every = 0.5
radius = 4.0
```

`roemer extensions` lists each extension's pieces with their keys, `roemer check` describes and checks the file
(the memory counts the matter's fields), and `roemer run` runs, checkpoints and resumes it. The extension's table
and initial-data keys are part of the checkpoint's identity, so a resume with other values is refused.

**Observers that work at every step, or end a run.** An `Observer` of the run loop can do more than push rows at
its times:

| Method | Does |
|---|---|
| `has_every_step`, `every_step` | work at every step (before the observations), for example a flux accumulated in time |
| `needs` | what a GPU run copies back on steps without observations, for that work (`Need::Level(l)`, or `Need::All`) |
| `save`, `restore` | the observer's state (what it accumulated) in the checkpoint, so that a resumed run gives the same rows bit for bit |
| `stop_request` | asked after the observations at every step: a reason ends the run cleanly, with `result` = "stopped at t = …: reason", the output written and the checkpoint removed |

A stop condition (a lapse below zero outside every horizon, a constraint over its limit) is an observer whose
`stop_request` returns its reason; an error returned from `observe` instead fails the run, without a `result`.

**A real one.** The rotating-light study (`studies/rotating-light-collapse/`, `cargo install roemer --features
light`) is the first extension built on the registry: an initial-data kind (`light_pulse`, a constraint solve in
`fill_tree`), a table (`[light]`, Maxwell or Maxwell with divergence cleaning on every box, `gpu: true`) and five
observers, among them a light budget accumulated at every step and a stop condition. Its tests show the pattern
for an extension of your own: the pieces' checks, the observers against exact solutions, resume and GPU equal bit
for bit.

From your own Rust code, parse with the program's registry and pass it to the runner:

```rust,no_run
# fn f(text: &str, exts: &[&dyn numerical_relativity::run::extension::Extension]) -> numerical_relativity::Result<()> {
use numerical_relativity::run::registry::Registry;
use numerical_relativity::run::runner::{run_with, RunOptions};
let reg = std::sync::Arc::new(Registry::with(exts)?);
let rf = numerical_relativity::run::runfile::parse_with(text, &reg)?;
println!("{}", reg.describe(&rf));
run_with(&rf, "run", std::path::Path::new("results"), &[], &RunOptions::default().registry(reg.clone()), |l| println!("{l}"))?;
# Ok(())
# }
```

`runfile::parse` and the runner's functions without a registry know the built-in pieces only, and so do the Python
module and `roemer cluster`.

### Built-in pieces with build functions: boson and Proca stars

The registry's built-in entries are of two sorts. The older pieces (`flat`, `punctures`, `tov`, …, and the observers
`constraints` to `tracers`) are read by the parser and made by the systems themselves; their entries list keys and
documentation only. The fundamental fields (0.10) are built-in entries *with* build functions, written exactly as
an extension writes its own: `kind = "boson_star"` and `kind = "proca_star"` are `InitialDataEntry`s whose
`InitialData` (`boson_star::BosonStarSpec`, `proca::star::ProcaStarSpec`) gives the boxes' matter
(`ComplexScalarField`, `ProcaField`), the stars' positions (for `[grid.chains]`), the description and `fill_tree`;
`noether` is one `ObserverEntry` that `requires` either kind. They are built in rather than an extension because
their matter lives in the core crates, where the GPU crate knows its device functions (so the entries say
`gpu: true`), and because every program, the Python module and `roemer cluster` should read these files without a
list of extensions. Their code (`solver/src/registry/builtin.rs`, `fields`) is a good second example after the one
above.

FUKA's binary-neutron-star data (`kind = "fuka"`, 0.10) are the one built-in entry with a build function that is
not vacuum: `fuka::FukaImport` parses the table (with the evolution's equation of state, which the parser copies
from `[fluid]` into it), describes the data set and gives the stars' centres as its `positions`, so that chains of
boxes are laid out about them; the fluid systems (`point_star`, `fluid_tree`) fill the boxes from the data on
LORENE's import path (`runfile::InitialDataSpec::imported`), and the values file is hashed into the checkpoint's
`[inputs]` as LORENE's is. Extensions can't register fluid initial data yet (below).

### A built-in table with state: `[neutrinos]`

The neutrino physics of 0.10 (leakage and the M1 transport, [Neutrinos](neutrinos.md)) is the first table moved
onto the registry (design of 0.10, section 4): `[neutrinos]` is a built-in `SectionEntry` with a build function
and `neutrinos` a built-in `ObserverEntry` with one (`solver/src/neutrinos/piece.rs`), and the run loop, the runner
and the run-file reader contain no neutrino code. Its `Physics`:

| Hook | `[neutrinos]` |
|---|---|
| `check` | refuses the table without a tabulated equation of state |
| `memory_doubles_per_point` | the optical depths (leakage) or the radiation (M1) |
| `setup_fluid` | switches the scheme on in the fluid tree after the initial data (the leakage's first sweeps); its note becomes the output's attribute `neutrinos` |
| `save_fluid`, `restore_fluid` | the checkpoint sections `leakage.tau`, or `m1.rad`, `m1.chi`, `m1.boundary` and `m1.counters` |
| `note_fluid` | M1's counters `m1_fallbacks`, `m1_failures` in the output's attributes |
| `fields` | `nu_E`, `nu_flux_factor` for the `fields` observer (M1) |

The operator-split sources still act inside the core crates' fluid tree and the GPU's fluid-tree stepper, which is
why the entries are built in (with `gpu: true`): a plug-in with processor and GPU halves comes with the C interface.

**Limits in 0.10.**

- An extension's initial data and tables run on refinement boxes of vacuum spacetime (the `vacuum_tree` system:
  any matter, no fluid). Observers may also be registered for the fluid systems (`point_star`, `fluid_tree`).
- On the GPU, an extension's initial data and tables run only if their entries say `gpu: true`, which is right when
  the GPU crate knows the matter they put on the boxes (vacuum, `Maxwell`, `MaxwellCleaning`, and the built-in
  `ComplexScalarField` and `ProcaField`). New matter on the GPU needs
  its device functions in the GPU crate.
- Boxes that follow objects (`[grid] follow`) follow punctures and stars; an extension's objects get chains of
  boxes (`[grid.chains]`) at their `positions`, which stay where they started.
- An extension's `Physics` on vacuum boxes keeps no state of its own in checkpoints (the matter's fields are part of
  the boxes' state). The hooks for stars on refinement boxes (`setup_fluid`, `save_fluid`, `restore_fluid`,
  `note_fluid`) are used by the built-in `[neutrinos]` (below); sources that act inside a step stay in the core
  crates' fluid tree and GPU stepper until the C interface (1.0).
- The entries are plain data and function pointers, and the traits are object-safe, so that a C interface for
  extensions loaded at run time can wrap them in 1.0 without changing them.
