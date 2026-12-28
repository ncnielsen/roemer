# Extending the software: extensions

Sooner or later a research project outgrows what a run file can say. When that happens, you shouldn't have to fork the
software to carry on: it's built to be extended without changing it. Two extension points cover most needs:

- **Your own matter** plugs into the evolution as functions of a point, `PointMatter`, on the processor and the GPU
  ([Your own matter](matter.md)).
- **Your own code** plugs into the `roemer` program as an *extension*. An extension can add **pieces
  to ordinary run files** (an initial-data kind, a table that puts matter on the boxes, an
  observer) through the *registry*, and it can bring **whole run files** of its own (its own format, runner
  and measurements). This chapter describes both.

An extension adds to Roemer without changing Roemer: a research project's experiment, new physics, an importer of initial
data, observers, or private research code. It lives in its own crate. The software never depends on it, and the
general `roemer` installs without it; a program that needs it is built with it. Extensions are compiled in, not
loaded at run time (see [Why compiled in](#why-compiled-in)).

## When to write an extension

Before you write one, check whether you need to. Often you don't:

| Your runs need | Use |
|---|---|
| Grids, black holes, stars, the built-in observers | a run file; no extension |
| Your own initial data, matter on the boxes, or measurements, in otherwise ordinary runs | an extension that registers pieces of run files ([below](#pieces-of-run-files-the-registry)) |
| A new kind of matter in your own program | the `PointMatter` trait ([Your own matter](matter.md)) |
| Their own run files, runner or measurements, run by `roemer` like any other file | an extension that claims its files |
| Full control in your own program | the library directly ([Using the library](library.md)) |

## The interface

The whole interface is one trait. An extension implements `numerical_relativity::run::extension::Extension`:

| Method | What it does |
|---|---|
| `name()` | a short name (for example `my_project`): lower-case letters, digits and `_`. Run files name the extension's pieces with it |
| `about()` | one line for `roemer extensions` |
| `register(registry)` | optional: add pieces of run files ([the registry](#pieces-of-run-files-the-registry)) |
| `claims(text)` | optional: whether the extension reads a whole run file with this text; asked only for files of another format than the software's own. Two extensions that claim the same file are an error |
| `check(name, text)` | parse and check the file: a one-line description, or what is wrong |
| `run(name, text, out, log)` | run the file, write the results into the folder `out`, report progress through `log` |
| `convert(text)` | optional: the file rewritten in the extension's current format, for `roemer convert` |
| `evolves_on_gpu(text)` | optional: whether the run evolves on the GPU, so `roemer` prepares the next file meanwhile |
| `prepare(name, text, out)` | optional: the run's initial data, computed ahead on another thread (or `None`: nothing to prepare now) |
| `run_prepared(name, text, out, prepared, log)` | optional: `run` with those data; by default it ignores them and calls `run` |

Only `name` and `about` are required. An extension that reads its own files implements `claims`, `check` and
`run`; one that adds pieces of run files implements `register`. The last three are there for speed: they let `roemer` solve the next
file's initial data on the processor while the GPU evolves the current one
([GPU: several runs in a row](gpu.md#several-runs-in-a-row-initial-data-prepared-ahead)). `prepare` must compute
exactly what `run` would compute itself, so the results do not change.

You get one thing for free: `roemer` reads and checks every file before it runs any of them, so a mistake in the
tenth file is found before hours of computing on the first nine.

## Writing one

Here's the skeleton of an extension. Most of the work is in your own parser and runner; the extension just
connects them to `roemer`:

```rust
# mod my_project {
#     pub struct Spec { pub points: usize, pub t_end: f64 }
#     pub fn parse(_text: &str) -> Result<Spec, String> { todo!() }
#     pub fn run(_spec: &Spec, _out: &std::path::Path, _name: &str, _log: impl FnMut(&str)) -> Result<(), String> { todo!() }
# }
use numerical_relativity::run::extension::Extension;
use numerical_relativity::Result;
use std::path::Path;

pub struct MyProject;

impl Extension for MyProject {
    fn name(&self) -> &'static str { "my_project" }
    fn about(&self) -> &'static str { "my project: its run files (format my-1)" }
    fn claims(&self, text: &str) -> bool { text.contains("format = \"my-1\"") }
    fn check(&self, _name: &str, text: &str) -> Result<String> {
        let spec = my_project::parse(text)?;           // your parser
        Ok(format!("{} points, to t = {}", spec.points, spec.t_end))
    }
    fn run(&self, name: &str, text: &str, out: &Path, log: &mut dyn FnMut(&str)) -> Result<()> {
        let spec = my_project::parse(text)?;
        my_project::run(&spec, out, name, |line| log(line))?; // your runner, built on the library
        Ok(())
    }
}
```

Your runner is built on the library like any other program: the evolvers, matter, observers, checkpoints and the
GPU backend are all available, and the GPU results stay computationally equivalent (identical to the last bit) to the processor's.

## Building a program with extensions

To use your extension, you build your own copy of `roemer` with it. That's easier than it sounds, because
`roemer` is also a library, and a program with your extension is one function:

```rust,no_run
# mod my_project {
#     pub struct MyProject;
#     impl numerical_relativity::run::extension::Extension for MyProject {
#         fn name(&self) -> &'static str { "my_project" }
#         fn about(&self) -> &'static str { "" }
#         fn claims(&self, _text: &str) -> bool { false }
#         fn check(&self, _name: &str, _text: &str) -> numerical_relativity::Result<String> { todo!() }
#         fn run(&self, _name: &str, _text: &str, _out: &std::path::Path, _log: &mut dyn FnMut(&str)) -> numerical_relativity::Result<()> { todo!() }
#     }
# }
// src/main.rs
fn main() -> std::process::ExitCode {
    roemer::cli::main_with(std::env::args().skip(1).collect(), &[&my_project::MyProject])
}
```

It behaves exactly like `roemer` (`run`, `check`, `convert`, `testbed`, `waves`, `extensions`), with your run
files added. Several extensions can be listed together.

`roemer extensions` lists the extensions a program has. `roemer` itself has none.

## Why compiled in

You might wonder why extensions are compiled into the program rather than loaded from shared libraries at run
time. The reason is that Rust has no stable binary interface, so a separately compiled extension would have to
match the program's compiler and every dependency exactly, and loading it would need unsafe code. Compiled in, an
extension is checked by the compiler against the version of the software it is built with, costs nothing at run
time, and keeps the guarantees of the rest of the code: GPU support and computationally equivalent results.

## Keeping extensions working

A change in the software can break an extension, and you want to hear of it from a test. Test the extension through
`roemer`'s library: which files it claims, that every run file of your project checks, and that its runs work. If it
prepares initial data ahead, test also that the results have the same bytes with and without that.

## Pieces of run files: the registry

Often a research project needs only one new piece in otherwise ordinary runs: its own initial data, matter on the boxes, or a
measurement. An extension adds such pieces to run files, which then check, run, checkpoint,
resume and branch like any other: there is one run loop, and the pieces plug into it.

The pieces a program knows are held in a **registry** (`numerical_relativity::run::registry::Registry`). The built-in
ones (the tables `[grid]`, `[gauge]`, …, the initial-data kinds `flat`, `punctures`, `tov`, …, the observers
`constraints`, `horizon`, …) are entries in it too. An extension adds its own in `register`.
A run file names them after the extension, so that no name can be taken twice: an initial-data kind or an observer is `"EXTENSION:PIECE"`
(`kind = "my_light:div_e"`), and a table is `[extension.EXTENSION]` if it has the extension's name, else `[extension.EXTENSION.TABLE]`.
A piece that one extension registers twice stops the program at start:

```text
roemer: extension pulses: initial data kind 'pulses:light_pulse' is registered twice: by pulses and by pulses
```

Four kinds of entry:

| Entry | Names | Built into | Does |
|---|---|---|---|
| `InitialDataEntry` | `[initial_data] kind = "…"` | `InitialData` | fills the boxes (`fill_tree`), may say which matter they carry (`matter`) and where its objects are (`positions`, for chains of boxes), describes itself for `roemer check` |
| `MatterEntry` | a table `[extension.…]` | `Matter` | gives every box its matter |
| `SectionEntry` | a table `[extension.…]` | `Physics` | supplies the boxes' matter (`matter`), adjusts the tree after the initial data (`setup_tree`, its note stored in the output); checks the whole file (`check`), adds to the memory estimate (`memory_doubles_per_point`); for stars on refinement boxes switches its physics on in the fluid tree (`setup_fluid`) and keeps its state in named checkpoint sections (`save_fluid`, `restore_fluid`, `note_fluid`, `fields`) |
| `ObserverEntry` | `[[observe]] kind = "…"` | `BuiltObserver` | the columns of its series and an `Observer` of the run loop; its state goes into checkpoints (`save`, `restore`) |

An entry is made with `new` (its name and its build function) and what differs from the defaults: `keys`, `doc`,
`systems` (default: vacuum spacetime on refinement boxes) and, for observers, `requires`. Entries can therefore gain settings without breaking an extension. The
methods for stars (`setup_fluid`, `save_fluid`, `restore_fluid`, `note_fluid`, `fields`) and `memory_doubles_per_point` need the feature `internals` and
[carry no promise](library.md#what-you-can-rely-on).

Every entry lists its keys (`KeySpec`) with their types (`KeyType`), so a misspelt or mistyped key is refused when
the file is read, with the nearest name suggested. A key can say more of itself, and the file is then checked against it
before your build function is called: `required()`, the range of a number (`above`, `from`, `below`, `to`), the `words` a text may be, and
the `keys` of a nested table. Its default (`or`, `or_whole`, `or_flag`, `or_word`, `or_zeros`) stands in the
table that your build function gets when the file leaves the key out; one described in words with `or_computed` is worked out by the build function itself. `unit` is documentation. Numbers that are not finite are always refused.
The build function checks what takes several values together; it runs when
the file is read, so it must only check, not solve: solving belongs in `fill_tree`. An observer entry names the
systems it observes and, if it needs them, the initial-data kinds it requires (`requires`; a top-level table it
needs is written there as `"[name]"`, as the built-in `neutrinos` observer requires `"[neutrinos]"`).
A required name that your extension has registered means its own piece, without the extension's name before it; any other name means a built-in one.

### Matter of your own in run files

This is a whole program: a scalar field with mass, a table that puts it on the boxes, and initial data for it. `roemer::extension` holds what an extension needs. The model's two functions are
explained in [Your own matter](matter.md).

```rust,no_run
//! A real scalar field with mass, for ordinary run files, on the processor and on cards.
use roemer::extension::*;
use std::sync::Arc;

/// ∇²φ = m²φ, with Π = (∂_t φ − β^a ∂_a φ)/α.
struct Scalar { m: f64 }

impl PointMatter for Scalar {
    fn name(&self) -> &str { "massive-scalar" }
    fn field_names(&self) -> &[&'static str] { &["phi", "pi"] }

    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        let (phi, pi, dphi) = (at.f(0), at.f(1), at.d(0));
        let half = T::c(0.5);
        let potential = T::c(self.m * self.m) * phi * phi;
        let (kinetic, gradient) = (pi * pi, at.dot(&dphi, &dphi));
        let l = half * (kinetic - gradient - potential);
        let rho = half * (kinetic + gradient + potential);
        at.stress_energy(rho, dphi.map(|d| -pi * d), |a, b| dphi[a] * dphi[b] + at.gamma(a, b) * l)
    }

    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
        let (phi, pi, dphi, dpi) = (at.f(0), at.f(1), at.d(0), at.d(1));
        out[0] = at.along_shift(&dphi) + at.alpha * pi;
        out[1] = at.along_shift(&dpi)
            + at.alpha * (at.k * pi + at.laplacian(0) - T::c(self.m * self.m) * phi)
            + at.dot(&at.dalpha, &dphi);
    }
}

/// φ = A exp(−r²), at rest, in flat space.
struct Pulse { amplitude: f64 }

impl InitialData for Pulse {
    fn describe(&self) -> String { format!("a pulse of the scalar field, A = {}", self.amplitude) }
    fn fill_tree(&self, r: &mut RefinedTree, _cx: &FillCx) -> Result<()> {
        r.fill_flat();
        r.fill_matter(|x, f| f[0] = self.amplitude * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])).exp());
        Ok(())
    }
}

const MASS: &[KeySpec] = &[KeySpec::new("mass", KeyType::Number).from(0.0).required().doc("m, in 1/M")];
const AMPLITUDE: &[KeySpec] = &[KeySpec::new("amplitude", KeyType::Number).or(1e-3).doc("A")];

pub struct ScalarField;

impl Extension for ScalarField {
    fn name(&self) -> &'static str { "scalar" }
    fn about(&self) -> &'static str { "a real scalar field with mass" }
    fn register(&self, r: &mut Registry) -> Result<()> {
        r.matter(MatterEntry::new("scalar", |t| Ok(Arc::new(Scalar { m: number(t, "mass") }))).keys(MASS))?;
        r.initial_data(InitialDataEntry::new("pulse", |t| Ok(Box::new(Pulse { amplitude: number(t, "amplitude") }))).keys(AMPLITUDE))
    }
}

fn main() -> std::process::ExitCode {
    roemer::cli::main_with(std::env::args().skip(1).collect(), &[&ScalarField])
}
```

Its `Cargo.toml` needs `roemer` and nothing else. A run file says which matter the boxes carry, and nothing about the hardware beyond `[device]`, as every run file:

```toml
format = 4
defaults = "0.17"
system = "vacuum"
[grid]
spacing = 0.5
points = 49
levels = 2
[extension.scalar]
mass = 0.5
[initial_data]
kind = "scalar:pulse"
amplitude = 1e-3
[gauge]
eta = 2.0
[evolution]
t_end = 10.0
[evolution.damping]
kappa1 = 0.02
[device]
kind = "gpu"
[[observe]]
kind = "constraints"
every = 0.5
```

`fill_flat` makes the spacetime flat on every box, and `fill_matter` sets the matter's fields, with the place in the coordinates of the run. For other spacetimes there is `fill_from_adm`. `number(t, "mass")` takes a number from the table that a build
function gets; the key's row makes sure that it is there. The matter can stand beside built-in initial data too, for example `kind = "punctures"`: its fields are then 0 at the start. One piece of a run file brings matter; two are refused.

A run on a card needs matter that is built in or a `PointMatter`. A `Matter` with functions of its own runs on the processor, and `roemer check` says so if the file asks for a card:

```text
roemer: my.toml: [device] kind = "gpu": the matter "own-light" of [extension.light] is a `Matter` with functions of its own, which run on the
processor only. Write it as a `PointMatter` to run on a card, or choose kind = "cpu"
```

### A table, initial data and an observer

Here is an extension that registers one of each:

```rust,no_run
use numerical_relativity::run::extension::Extension;
use numerical_relativity::spacetime::matter::{Matter, Maxwell};
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::run::registry::*;
use numerical_relativity::run::{ObserveCx, Observer, SystemView};
use std::sync::Arc;

/// `[extension.my_light]`: electromagnetic fields on every box.
struct Light;
impl Physics for Light {
    fn describe(&self) -> String { "Maxwell's equations on every box".into() }
    fn matter(&self) -> Option<Arc<dyn Matter>> { Some(Arc::new(Maxwell)) }
}

/// `kind = "my_light:toroidal_pulse"`: a divergence-free electric field in flat space.
struct Pulse { amplitude: f64 }
impl InitialData for Pulse {
    fn describe(&self) -> String { format!("a toroidal electric field, A = {}", self.amplitude) }
    fn fill_tree(&self, r: &mut RefinedTree, _cx: &FillCx) -> numerical_relativity::Result<()> {
        r.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
        let a = self.amplitude;
        r.fill_em(|x| {
            let f = a * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])).exp();
            ([-x[1] * f, x[0] * f, 0.0], [0.0; 3])
        });
        Ok(())
    }
}

/// `kind = "my_light:div_e"`: the divergence of E inside a ball, on the coarsest box.
struct DivE { radius: f64 }
impl Observer for DivE {
    fn observe(&mut self, cx: &mut ObserveCx) -> numerical_relativity::Result<Option<Vec<f64>>> {
        let SystemView::Tree(v) = cx.view else { return Err("div_e observes refinement boxes".into()) };
        let c = numerical_relativity::fields::maxwell::em_constraints(&v.r.levels[0][0].grid, [0.0; 3], self.radius);
        Ok(Some(vec![cx.t, c.div_e_rms, c.div_e_max]))
    }
}

const PULSE_KEYS: &[KeySpec] = &[KeySpec::new("amplitude", KeyType::Number).from(0.0).or(1e-3).doc("A")];
fn pulse(t: &toml::Table) -> numerical_relativity::Result<Box<dyn InitialData>> {
    let amplitude = t["amplitude"].as_float().unwrap(); // a number: the key's row says so, with its default
    Ok(Box::new(Pulse { amplitude }))
}

const DIV_E_KEYS: &[KeySpec] = &[KeySpec::new("radius", KeyType::Number).above(0.0).or(4.0).doc("the ball")];
fn div_e(a: &ObserverArgs) -> numerical_relativity::Result<BuiltObserver> {
    Ok(BuiltObserver::new(["t", "div_e_rms", "div_e_max"], DivE { radius: a.spec.number("radius").unwrap() }))
}

pub struct MyLight;
impl Extension for MyLight {
    fn name(&self) -> &'static str { "my_light" }
    fn about(&self) -> &'static str { "light on the boxes" }
    fn register(&self, r: &mut Registry) -> numerical_relativity::Result<()> {
        r.section(SectionEntry::new("my_light", |_t| Ok(Box::new(Light))).doc("Maxwell on every box"))?;
        r.initial_data(InitialDataEntry::new("toroidal_pulse", pulse).keys(PULSE_KEYS).doc("a toroidal electric field"))?;
        r.observer(ObserverEntry::new("div_e", div_e).keys(DIV_E_KEYS).doc("div E inside a ball"))
    }
}

fn main() -> std::process::ExitCode {
    roemer::cli::main_with(std::env::args().skip(1).collect(), &[&MyLight])
}
```

A run file of this program then reads:

```toml
format = 4
defaults = "0.17"
system = "vacuum"
[grid]
spacing = 0.5
points = 49
levels = 3
[initial_data]
kind = "my_light:toroidal_pulse"
amplitude = 1e-3
[extension.my_light]
[gauge]
eta = 2.0
[evolution]
t_end = 10.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "my_light:div_e"
every = 0.5
radius = 4.0
```

**Coordinates.** What the program gives your code as a place is in the coordinates of the run: `fill_from_adm` and `fill_em` of the tree, `MatterPoint::x` in a `Matter`, and `positions`. What you read from a box
yourself is not: `node.grid.point(ix, iy, iz)` and the centre of `grid.constraints` count from the middle of the box, which lies at `node.origin` in the run.

`roemer extensions` lists each extension's pieces with their keys, `roemer check` describes and checks the file
(the memory counts the matter's fields), and `roemer run` runs, checkpoints and resumes it. The keys of the extension's table and
initial data, their defaults included, are part of the checkpoint's identity, so a resume with other values is refused.

**Observers that work at every step, or end a run.** An `Observer` of the run loop can do more than push rows at
its times:

| Method | Does |
|---|---|
| `has_every_step`, `every_step` | work at every step (before the observations), for example a flux accumulated in time |
| `needs` | what a GPU run copies back on steps without observations, for that work (`Need::Level(l)`, or `Need::All`) |
| `save`, `restore` | the observer's state (what it accumulated) in the checkpoint, so that a resumed run gives computationally equivalent rows |
| `stop_request` | asked after the observations at every step: a reason ends the run cleanly, with `result` = "stopped at t = …: reason", the output written and the checkpoint removed |

A stop condition (a lapse below zero outside every horizon, a constraint over its limit) is an observer whose
`stop_request` returns its reason; an error returned from `observe` instead fails the run, with
`result` = "failed at t = …: the error" and the rows until then in the output.

Test an extension's pieces like this: the checks of their keys, the observers against exact solutions, and that a
resumed run and a run on the GPU give computationally equivalent results.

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
packages on PyPI.

### Errors of an extension

The functions of an extension return `numerical_relativity::Result`. `Err("a text".into())` is enough: the error gets the kind
of the place that called the function.

| Function | Kind of an error made from a text |
|---|---|
| a build function, `check` | `RunFile` |
| `fill_tree`, `setup_tree`, `setup_fluid` | `InitialData` |
| `every_step`, `observe` | `Numerics` |
| `restore`, `restore_fluid` | `Checkpoint` |

To say another kind, name it: `Err(Error::device("…"))`. It arrives with the caller of the run as you gave it (in Python as the
class of that kind), with the name of the table, the kind or the run put before its message.

### Built-in pieces with build functions: boson and Proca stars

The registry's built-in entries are of two sorts. Most pieces (`flat`, `punctures`, `tov`, …, and the observers
`constraints` to `tracers`) are read by the parser and made by the systems themselves; their entries list keys and
documentation only. The fundamental fields are built-in entries *with* build functions, written exactly as
an extension writes its own: `kind = "boson_star"` and `kind = "proca_star"` are `InitialDataEntry`s whose
`InitialData` (`boson_star::BosonStarSpec`, `proca::star::ProcaStarSpec`) gives the boxes' matter
(`ComplexScalarField`, `ProcaField`), the stars' positions (for `[grid.chains]`), the description and `fill_tree`;
`noether` is one `ObserverEntry` that `requires` either kind. They are built in rather than an extension because
their matter lives in the core crates, where the GPU crate knows its device functions (so the entries say
`gpu: true`), and because every program, the Python module and `roemer cluster` should read these files without a
list of extensions. Their code (`solver/src/run/registry/builtin.rs`, `fields`) is a good second example after the one
above.

FUKA's binary-neutron-star data (`kind = "fuka"`) are the one built-in entry with a build function that is
not vacuum: `fuka::FukaImport` parses the table (with the evolution's equation of state, which the parser copies
from `[fluid]` into it), describes the data set and gives the stars' centres as its `positions`, so that chains of
boxes are laid out about them; the fluid systems (`point_star`, `fluid_tree`) fill the boxes from the data on
LORENE's import path (`runfile::InitialDataSpec::imported`), and the values file is hashed into the checkpoint's
`[inputs]` as LORENE's is. Extensions can't register fluid initial data yet (below).

### A built-in table with state: `[neutrinos]`

The neutrino physics (leakage and the M1 transport, [Neutrinos](neutrinos.md)) is a table on the registry too:
`[neutrinos]` is a built-in `SectionEntry` with a build function
and `neutrinos` a built-in `ObserverEntry` with one (`solver/src/hydro/neutrinos/piece.rs`), and the run loop, the runner
and the run-file reader contain no neutrino code. Its `Physics`:

| Hook | `[neutrinos]` |
|---|---|
| `check` | refuses the table without a tabulated equation of state |
| `memory_doubles_per_point` | the optical depths (leakage) or the radiation (M1) |
| `setup_fluid` | switches the scheme on in the fluid tree after the initial data (the leakage's first sweeps); its note becomes the output's attribute `neutrinos` |
| `save_fluid`, `restore_fluid` | the checkpoint sections `leakage.tau`, or `m1.rad`, `m1.chi`, `m1.boundary` and `m1.counters` |
| `note_fluid` | M1's counters `m1_fallbacks`, `m1_failures` in the output's attributes |
| `fields` | `nu_E`, `nu_flux_factor` for the `fields` observer (M1) |

The operator-split sources act inside the core crates' fluid tree and the GPU's fluid-tree stepper, which is
why the entries are built in (with `gpu: true`): a plug-in cannot yet bring a processor and a GPU half of its own.

**Limits.**

- An extension's initial data and tables run on refinement boxes of vacuum spacetime (the `vacuum_tree` system:
  any matter, no fluid). Observers may also be registered for the fluid systems (`point_star`, `fluid_tree`).
- On the GPU, an extension's initial data and tables run only if their entries say `gpu: true`, which is right when
  the GPU crate knows the matter they put on the boxes (vacuum, `Maxwell`, `MaxwellCleaning`, and the built-in
  `ComplexScalarField` and `ProcaField`). New matter on the GPU needs
  its device functions in the GPU crate.
- Boxes that follow objects (`[grid.follow]`) follow punctures and stars; an extension's objects get chains of
  boxes (`[grid.chains]`) at their `positions`, which stay where they started.
- An extension's `Physics` on vacuum boxes keeps no state of its own in checkpoints (the matter's fields are part of
  the boxes' state). The hooks for stars on refinement boxes (`setup_fluid`, `save_fluid`, `restore_fluid`,
  `note_fluid`) are used by the built-in `[neutrinos]` (above); sources that act inside a step are part of the core
  crates' fluid tree and GPU stepper.
- Extensions cannot be loaded at run time (see [Why compiled in](#why-compiled-in)). The entries are plain data and
  function pointers, and the traits are object-safe, so that a C interface could wrap them without changing them.
