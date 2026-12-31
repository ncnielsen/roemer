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
| Your own initial data, matter on the boxes, or measurements, in otherwise ordinary runs | an extension that [registers pieces of run files](#pieces-of-run-files-the-registry) |
| A new kind of matter in your own program | the `PointMatter` trait ([Your own matter](matter.md)) |
| Their own run files, runner or measurements, run by `roemer` like any other file | an extension that claims its files |
| Full control in your own program | the library directly ([Using the library](library.md)) |

## The interface

The whole interface is one trait. An extension implements `roemer_core::run::extension::Extension`:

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
use roemer_core::run::extension::Extension;
use roemer_core::Result;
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
#     impl roemer_core::run::extension::Extension for MyProject {
#         fn name(&self) -> &'static str { "my_project" }
#         fn about(&self) -> &'static str { "" }
#         fn claims(&self, _text: &str) -> bool { false }
#         fn check(&self, _name: &str, _text: &str) -> roemer_core::Result<String> { todo!() }
#         fn run(&self, _name: &str, _text: &str, _out: &std::path::Path, _log: &mut dyn FnMut(&str)) -> roemer_core::Result<()> { todo!() }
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

The pieces a program knows are held in a **registry** (`roemer_core::run::registry::Registry`). The built-in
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
| `InitialDataEntry` | `[initial_data] kind = "…"` | `InitialData` | gives the state at any place (`at`), after it has solved or read what that takes (`prepare`); may say which matter the boxes carry (`matter`), where its bodies are (`positions`, for boxes that follow them) and which files it reads (`inputs`); describes itself for `roemer check` |
| `MatterEntry` | a table `[extension.…]` | `Matter` | gives every box its matter |
| `SectionEntry` | a table `[extension.…]` | `Physics` | supplies the boxes' matter (`matter`) and checks the whole file (`check`); with the feature `internals` it also adjusts the tree after the initial data (`setup_tree`, its note stored in the output), adds to the memory estimate (`memory_doubles_per_point`); for stars on refinement boxes switches its physics on in the fluid tree (`setup_fluid`) and keeps its state in named checkpoint sections (`save_fluid`, `restore_fluid`, `note_fluid`, `fields`) |
| `ObserverEntry` | `[[observe]] kind = "…"` | `BuiltObserver` | the columns of its series and an `Observer`, which measures what it needs in a `View` of the run; its state goes into checkpoints (`save`, `restore`) |

An entry is made with `new` (its name and its build function) and what differs from the defaults: `keys`, `doc`,
`systems` (default: vacuum spacetime on refinement boxes) and, for observers, `requires`. Entries can therefore gain settings without breaking an extension. The
methods `setup_tree`, those for stars (`setup_fluid`, `save_fluid`, `restore_fluid`, `note_fluid`, `fields`) and `memory_doubles_per_point` need the feature `internals` and
[carry no promise](library.md#what-you-can-rely-on).

Every entry lists its keys (`KeySpec`) with their types (`KeyType`), so a misspelt or mistyped key is refused when
the file is read, with the nearest name suggested. A key can say more of itself, and the file is then checked against it
before your build function is called: `required()`, the range of a number (`above`, `from`, `below`, `to`), the `words` a text may be, and
the `keys` of a table in it. A key whose value is a table must list the keys of that table, so that a wrong key is found at any depth. Its default (`or`, `or_whole`, `or_flag`, `or_word`, `or_zeros`) stands in the
table that your build function gets when the file leaves the key out; one described in words with `or_computed` is worked out by the build function itself. `unit` is documentation. Numbers that are not finite are always refused.
The build function checks what takes several values together; it runs when
the file is read, so it must only check, not solve: solving belongs in `prepare`. An observer entry names the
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
    fn at(&self, x: [f64; 3], p: &mut PointState) -> Result<()> {
        p.matter[0] = self.amplitude * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])).exp();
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
defaults = "0.18"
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

The state that `at` gets begins as flat space without matter, so the pulse sets its one field and nothing else. `number(t, "mass")` takes a number from the table that a build
function gets; the key's row makes sure that it is there. The matter can stand beside built-in initial data too, for example `kind = "punctures"`: its fields are then 0 at the start. One piece of a run file brings matter; two are refused.

A run on a card needs matter that is built in or a `PointMatter`. A `Matter` with functions of its own runs on the processor, and `roemer check` says so if the file asks for a card:

```text
roemer: my.toml: [device] kind = "gpu": the matter "own-light" of [extension.light] is a `Matter` with functions of its own, which run on the
processor only. Write it as a `PointMatter` to run on a card, or choose kind = "cpu"
```

### Initial data, an observer and a star

This program has one of each: a ring of waves as initial data, the field with mass that they are made of, an observer, and a star.

```rust,no_run
//! Four pieces of one extension for ordinary run files: a ring of waves and a star as initial data, a field with mass, and an observer.
use roemer::extension::*;
use roemer::hydro::eos::Eos;
use roemer::hydro::fluid3d::Tov;
use std::sync::Arc;

/// `kind = "waves:ring_wave"`: φ = A exp(−((ϱ − R)² + z²)/w²) with ϱ² = x² + y², at rest in flat space.
struct RingWave { amplitude: f64, radius: f64, width: f64 }

impl InitialData for RingWave {
    fn describe(&self) -> String { format!("a ring of waves, A = {}, R = {}, w = {}", self.amplitude, self.radius, self.width) }
    fn at(&self, x: [f64; 3], p: &mut PointState) -> Result<()> {
        let from_ring = (x[0] * x[0] + x[1] * x[1]).sqrt() - self.radius;
        p.matter[0] = self.amplitude * (-(from_ring * from_ring + x[2] * x[2]) / (self.width * self.width)).exp();
        Ok(())
    }
}

/// `[extension.waves.massive_scalar]`: ∇²φ = m²φ, with Π = −(∂_t φ − β^a ∂_a φ)/α.
struct MassiveScalar { m: f64 }

impl PointMatter for MassiveScalar {
    fn name(&self) -> &str { "massive-scalar" }
    fn field_names(&self) -> &[&'static str] { &["phi", "pi"] }
    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        let (phi, pi, dphi) = (at.f(0), at.f(1), at.d(0));
        let (half, potential) = (T::c(0.5), T::c(self.m * self.m) * phi * phi);
        let gradient = at.dot(&dphi, &dphi);
        let l = half * (pi * pi - gradient - potential);
        at.stress_energy(half * (pi * pi + gradient + potential), dphi.map(|d| pi * d), |a, b| dphi[a] * dphi[b] + at.gamma(a, b) * l)
    }
    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
        let (phi, pi, dphi) = (at.f(0), at.f(1), at.d(0));
        out[0] = at.along_shift(&dphi) - at.alpha * pi;
        out[1] = at.along_shift(&at.d(1)) + at.alpha * (at.k * pi - at.laplacian(0) + T::c(self.m * self.m) * phi) - at.dot(&at.dalpha, &dphi);
    }
}

/// `kind = "waves:peak"`: the largest |φ| on the finest level, and φ on the axis at height z.
struct Peak { z: f64 }

impl Observer for Peak {
    fn observe(&mut self, t: f64, view: &View) -> Result<Option<Vec<f64>>> {
        let largest = view.max(view.finest(), |p| p.matter[0].abs());
        let on_axis = view.sample([0.0, 0.0, self.z], |p| p.matter[0])?;
        Ok(Some(vec![t, largest, on_axis]))
    }
}

/// `kind = "waves:star"`: a star in equilibrium, with the Γ of `[fluid.eos]`.
struct Star { k: f64, rho_c: f64, position: [f64; 3], solved: Option<Tov> }

impl InitialData for Star {
    fn describe(&self) -> String { format!("a star of central density {} at {:?}", self.rho_c, self.position) }
    fn positions(&self) -> Vec<[f64; 3]> { vec![self.position] }
    fn prepare(&mut self, run: &RunInfo) -> Result<()> {
        let Some(Eos::GammaLaw(gas)) = run.eos() else { return Err("needs [fluid.eos] kind = \"gamma_law\"".into()) };
        self.solved = Some(Tov::solve(self.k, gas.gamma, self.rho_c));
        Ok(())
    }
    fn at(&self, x: [f64; 3], p: &mut PointState) -> Result<()> {
        let star = self.solved.as_ref().ok_or("not prepared")?;
        let ((gamma, _, lapse, _), [density, _, _, _, pressure]) = star.at([0, 1, 2].map(|a| x[a] - self.position[a]));
        (p.gamma, p.lapse, p.density, p.pressure) = (gamma, lapse, density, pressure);
        Ok(())
    }
}

const RING: &[KeySpec] = &[
    KeySpec::new("amplitude", KeyType::Number).or(1e-3).doc("A"),
    KeySpec::new("radius", KeyType::Number).above(0.0).or(3.0).doc("R"),
    KeySpec::new("width", KeyType::Number).above(0.0).or(1.0).doc("w"),
];
const MASS: &[KeySpec] = &[KeySpec::new("mass", KeyType::Number).from(0.0).required().doc("m")];
const AXIS: &[KeySpec] = &[KeySpec::new("z", KeyType::Number).or(0.0).doc("the height on the axis")];
const STAR: &[KeySpec] = &[
    KeySpec::new("k", KeyType::Number).above(0.0).or(100.0).doc("K of p = K ρ^Γ"),
    KeySpec::new("rho_c", KeyType::Number).above(0.0).required().doc("the central density"),
    KeySpec::new("position", KeyType::Vec3).or_zeros().doc("its centre"),
];

pub struct Waves;

impl Extension for Waves {
    fn name(&self) -> &'static str { "waves" }
    fn about(&self) -> &'static str { "a ring of waves, a field with mass, a star, and the field's peak" }
    fn register(&self, r: &mut Registry) -> Result<()> {
        let ring = InitialDataEntry::new("ring_wave", |t| Ok(Box::new(RingWave { amplitude: number(t, "amplitude"), radius: number(t, "radius"), width: number(t, "width") })));
        r.initial_data(ring.keys(RING).doc("a ring of waves in flat space"))?;
        r.matter(MatterEntry::new("massive_scalar", |t| Ok(Arc::new(MassiveScalar { m: number(t, "mass") }))).keys(MASS).doc("a real scalar field with mass"))?;
        let star = InitialDataEntry::new("star", |t| Ok(Box::new(Star { k: number(t, "k"), rho_c: number(t, "rho_c"), position: vec3(t, "position"), solved: None })));
        r.initial_data(star.keys(STAR).systems(&[SystemKind::FluidTree]).start(Start::Data).doc("a star in equilibrium"))?;
        let peak = ObserverEntry::new("peak", |a| Ok(BuiltObserver::new(["t", "max", "axis"], Peak { z: a.number("z") })));
        r.observer(peak.keys(AXIS).requires(&["[massive_scalar]"]).doc("the largest value of the field, and its value on the axis"))
    }
}

fn main() -> std::process::ExitCode {
    roemer::cli::main_with(std::env::args().skip(1).collect(), &[&Waves])
}
```

A run file of this program then reads:

```toml
format = 4
defaults = "0.18"
system = "vacuum"
[grid]
spacing = 0.5
points = 49
levels = 2
[extension.waves.massive_scalar]
mass = 0.4
[initial_data]
kind = "waves:ring_wave"
amplitude = 1e-3
radius = 3.0
[gauge]
eta = 2.0
[evolution]
t_end = 10.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "waves:peak"
every = 0.5
z = 1.0
```

### Initial data, point by point

The program asks `InitialData::at` for the state at each point of every box. Your code therefore needs to know nothing of boxes, and the
same data serve a run on the processor, on one card and on several, with the same bits. The parts of a `PointState`:

| Field | Is | Begins as |
|---|---|---|
| `gamma`, `k` | the spatial metric and the extrinsic curvature: xx, xy, xz, yy, yz, zz | δ, 0 |
| `lapse`, `shift` | the gauge at the start, if the entry says that the data have one (below) | 1, 0 |
| `matter` | the fields of the boxes' matter, in the order of its `field_names` | 0 |
| `density`, `pressure`, `velocity` | the fluid, for data of stars | 0 |

- `prepare` is called once in a run, before the first point. Solve and read files there, and return an error if the run file does not suit the
  data. It gets a `RunInfo`: the run file, the equation of state (`eos`) and the atmosphere's density.
- `at` is called from many threads and in any order, so its answer must depend on the place alone.
- A state that is not finite, a metric without a positive determinant and a fluid that is as fast as light are refused, with the level and the place.
- The gauge at the start is that of `[gauge] initial` in the run file. An entry with `.start(Start::Own)` gives its own lapse and shift, and one
  with `.start(Start::Data)` gives them unless the file says otherwise. Data that set a lapse without either are refused, so that it is not lost unseen.
- The files under keys of the type `KeyType::File` belong to the run: a checkpoint goes on only if their content is the same. If the data
  read other files, name them in `inputs`.

**Stars.** Data registered with `.systems(&[SystemKind::FluidTree])` fill stars on refinement boxes, as `waves:star` does. They set `density`,
`pressure` and `velocity` beside the metric, and the program puts the atmosphere where the density is below that of `[fluid.atmosphere]`.
Their run file has `system = "fluid"`, and `[fluid]` as for the built-in stars:

```toml
format = 4
defaults = "0.18"
system = "fluid"
[grid]
spacing = 1.5
points = 49
levels = 2
[initial_data]
kind = "waves:star"
rho_c = 1.28e-3
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 1.0
[evolution]
t_end = 100.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "track"
every = 5.0
```

### Observers

An `Observer` is asked at the times of its `every` and gives one row, a number for each of its columns. It sees the run through a `View`. What
is measured is a function of a `Point`, which has the place `x`, the fields of a `PointState` and `sqrt_det()`, the √γ of the proper volume:

| Method of `View` | Gives |
|---|---|
| `sample(x, f)` | `f` at a place, interpolated with cubics on the finest box there |
| `sphere(radius, n_theta, f)` | `f` on a sphere about the grid's centre, with the weights that integrate it and take its modes |
| `max(level, f)` | the largest value on a level's points |
| `sum(level, f)` | the integral ∫ f d³x over the boxes of a level |
| `total(f)` | the integral over the whole grid, each place counted once, on the finest level that has it |
| `tracked()` | the present places of the bodies that the run follows |
| `levels()`, `finest()`, `spacing(level)`, `centre()`, `dt()` | the grid; the coarsest level is 0 |

For example, the rest mass of a fluid at rest is `view.total(|p| p.density * p.sqrt_det())`. None of these values depends on the number of threads,
cards or blocks. On a run on a card the state is copied to the processor for the times of the observations.

An observer can do more than give rows:

| Method | Does |
|---|---|
| `each_step`, `step` | work at every step, for example a flux added up over time. A run on a card then copies its state at every step, which is slow |
| `save`, `restore` | what a checkpoint must keep of the observer, so that a resumed run gives the same rows |
| `stop_request` | asked after every step: a reason ends the run cleanly, with `result` = "stopped at t = …: reason", the output written and the checkpoint removed |

A stop condition, such as a constraint over its limit, is an observer whose `stop_request` returns its reason. An error returned from `observe`
fails the run instead, with `result` = "failed at t = …: the error" and the rows until then in the output.

### Checking and testing

**Coordinates.** Every place that your code gets or gives is in the coordinates of the run: in `InitialData::at` and `positions`, in `Point::x` and the places of a
`View`, and in `MatterPoint::x`.

`roemer extensions` lists each extension's pieces with their keys, `roemer check` describes and checks the file
(the memory counts the matter's fields), and `roemer run` runs, checkpoints and resumes it. The keys of the extension's table and
initial data, their defaults included, are part of the checkpoint's identity, so a resume with other values is refused.

Test an extension's pieces like this: the checks of their keys, the observers against exact solutions, and that a
resumed run and a run on the GPU give computationally equivalent results.

From your own Rust code, parse with the program's registry and pass it to the runner:

```rust,no_run
# fn f(text: &str, exts: &[&dyn roemer_core::run::extension::Extension]) -> roemer_core::Result<()> {
use roemer_core::run::registry::Registry;
use roemer_core::run::runner::{run_with, RunOptions};
let reg = std::sync::Arc::new(Registry::with(exts)?);
let rf = roemer_core::run::runfile::parse_with(text, &reg)?;
println!("{}", reg.describe(&rf));
run_with(&rf, "run", std::path::Path::new("results"), &[], &RunOptions::default().registry(reg.clone()), |l| println!("{l}"))?;
# Ok(())
# }
```

`runfile::parse` and the runner's functions without a registry know the built-in pieces only, and so does the Python
package.

### Errors of an extension

The functions of an extension return `roemer_core::Result`. `Err("a text".into())` is enough: the error gets the kind
of the place that called the function.

| Function | Kind of an error made from a text |
|---|---|
| a build function, `check` | `RunFile` |
| `prepare`, `at`, `setup_tree`, `setup_fluid` | `InitialData` |
| `step`, `observe` | `Numerics` |
| `restore`, `restore_fluid` | `Checkpoint` |

To say another kind, name it: `Err(Error::device("…"))`. It arrives with the caller of the run as you gave it (in Python as the
class of that kind), with the name of the table, the kind or the run put before its message.

### Built-in pieces with build functions: boson and Proca stars

The registry's built-in entries are of two sorts. Most pieces (`flat`, `punctures`, `tov`, …, and the observers
`constraints` to `tracers`) are read by the parser and made by the systems themselves; their entries list keys and
documentation only. The fundamental fields are built-in entries *with* build functions, written exactly as
an extension writes its own: `kind = "boson_star"` and `kind = "proca_star"` are `InitialDataEntry`s whose
`InitialData` (`boson_star::BosonStarSpec`, `proca::star::ProcaStarSpec`) gives the boxes' matter
(`ComplexScalarField`, `ProcaField`), the stars' positions (for `[grid.chains]`), the description and the state at a point (`at`);
`noether` is one `ObserverEntry` that `requires` either kind. They are built in rather than an extension because
their matter lives in the core crates, whose kernels for graphics cards are built in, and because every program, the Python module and `roemer cluster` should read these files without a
list of extensions. Their code (`solver/src/run/registry/builtin.rs`, `fields`) is a good second example after the one
above.

FUKA's binary-neutron-star data (`kind = "fuka"`) are the one built-in entry with a build function that is
not vacuum: `fuka::FukaImport` parses the table (with the evolution's equation of state, which the parser copies
from `[fluid]` into it), describes the data set and gives the stars' centres as its `positions`, so that chains of
boxes are laid out about them; the fluid systems (`point_star`, `fluid_tree`) fill the boxes from the data on
LORENE's import path (`runfile::InitialDataSpec::imported`), and the values file is hashed into the checkpoint's
`[inputs]` as LORENE's is.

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
why the entries are built in: a source that acts inside a step of the fluid cannot come from an extension.

**Limits.**

- An extension's initial data and matter run on refinement boxes, of vacuum spacetime (`system = "vacuum"`) or of stars (`system = "fluid"`), one
  of the two for each kind of data. Matter of an extension beside a fluid is refused, and so are an extension's stars with a tabulated equation of state.
  Observers may be registered for vacuum and for stars, on one grid too, and not for cosmology.
- On a graphics card run vacuum, the built-in matter and every `PointMatter`. A `Matter` with functions of its own runs on the
  processor only; a file that asks for a card with it is refused, with the name of the matter and of its table.
- On [two computers](gpu.md#several-cards-and-two-computers) your program runs on the first one only. The second runs the ordinary `roemer assist`, which gets a `PointMatter` as the list of its operations.
- Boxes that follow objects (`[grid.follow]`) follow punctures and stars; an extension's objects get chains of
  boxes (`[grid.chains]`) at their `positions`, which stay where they started.
- An extension's `Physics` on vacuum boxes keeps no state of its own in checkpoints (the matter's fields are part of
  the boxes' state). The hooks for stars on refinement boxes (`setup_fluid`, `save_fluid`, `restore_fluid`,
  `note_fluid`) are used by the built-in `[neutrinos]` (above); sources that act inside a step are part of the core
  crates' fluid tree and GPU stepper.
- Extensions cannot be loaded at run time (see [Why compiled in](#why-compiled-in)). The entries are plain data and
  function pointers, and the traits are object-safe, so that a C interface could wrap them without changing them.
