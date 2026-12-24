# Plan: a stable interface at 1.0

Written 23 December 2026 on `plan/stable-interface`, from main at a707933 (0.13.0 plus the unreleased 0.14 work). A review and a plan: no code of the
software was changed. **[run]** marks what was tried with a program built from that commit, on the processor, two threads; everything else is read
from the code at the lines given. Brought into line with decision D65 (the Author, 23 December) and with the first repairs, made for 0.14. The several-GPU work is read on `feat/multi-gpu-all`, `-stars` and `-matter`. Nothing here was tried on a real card.

## In short

- **The library is far too large to promise.** The core crate shows 1419 public functions and 275 structs; 219 of the structs have only public fields and
  can get no new field without a break, and 49 of 51 enums can get no new variant. Promise a short list, and call the rest internal (2.1, decision 1).
- **Generalized harmonic and scalar–Gauss–Bonnet files have readers of their own, and those let wrong files through.** A Courant factor of −0.25 or
  `t_end = -0.2` passes `roemer check`, takes no step and is reported "completed" **[run]**. A fault, not a matter of taste: repaired on `fix/run-file-refusals-0.14`.
- **The extension interface assumes that one computer's memory holds the whole tree.** Blocks on two computers end that. It must change before it is promised.
- **One last run-file format, 4, in 0.16,** gathers every renaming. **It replaces formats 2 and 3 and their readers go** (D65): there are no users yet. The
  repository's own run files are converted once, by a script that does not stay.
- Three versions: 0.14 (the faults), 0.15 (refusals, closing the library, the program) and 0.16 (format 4, extensions, blocks). 1.0 then changes nothing.
- **The guard finds real changes.** The inventory of 0.13.0 against main shows the renaming to RAM expansion key by key, and one changed function that
  the changelog does not name (section 5).

## 1. The inventory

`tools/stable-interface/inventory.py` writes sorted lists, one item per line, so that two versions compare with `diff`:

```sh
python3 tools/stable-interface/inventory.py                                  # from the source text, no build
python3 tools/stable-interface/inventory.py --rust --jobs 2                  # and the public Rust items
python3 tools/stable-interface/inventory.py --root OLD --out OUT_OLD --rust  # another version, unpacked with git archive
```

| List | Lines | What is in it |
|---|---|---|
| `runfiles.txt` | 533 | kinds, tables and keys of the three readers (146 main, 37 generalized harmonic, 28 sGB, `kind` and table names included), every default, the registry's types |
| `program.txt` | 69 | commands and options of `roemer`, `roemer cce` and `roemer cluster`; environment variables; exit codes |
| `formats.txt` | 169 | checkpoint container 1, identity 2 and its keys, section names and versions, output attributes |
| `python.txt` | 63 | functions with signatures, classes, fields, exceptions |
| `rust.txt` | 5648 | public items of the six published crates with signatures; `open` marks what cannot grow; `foreign` lists types of other crates |
| `differences.txt` | 1 | where parser and registry disagree: `[fluid] prolongation` is read but not listed |

| Crate | Functions | of them with `Result<_, String>` | Structs | Structs that cannot grow | Enums that cannot grow |
|---|---|---|---|---|---|
| numerical-relativity | 1419 | 137 | 275 | 219 | 49 of 51 |
| numerical-relativity-gpu | 126 | 95 | 23 | 2 | 1 of 1 |
| roemer (besides the core it re-exports) | 9 | 2 | 0 | 0 | 0 |

**What a user can depend on besides the lists:**
- Exit codes: 0 good, 1 a bad file or a failed run, 2 wrong use. `roemer waves`, `cce` and `cluster` without arguments give 1 **[run]**.
- Log lines (`== NAME: completed …`), the folder layout `OUT/NAME.h5`, `OUT/checkpoints/NAME.ckpt` and `.prev`.
- Foreign types in public signatures: `toml::Table` and `toml::Value`, `num_complex::Complex64`; in the GPU crate four types of `cudarc`.

**Limits.** The first four lists are read from the source text: a key read in a new way is missed. Refusals that depend on several keys are not listed.
`rust.txt` uses an unstable output of the compiler, so compare lists made with one compiler. `roemer`'s re-export of the core is one line.

## 2. What must change before 1.0

Ranked by importance within each version. **B** = breaking for some user. Cost is agent time for writing: S up to 5 minutes, M 5 to 15, L 15 to 40.
Each group also needs a build and one full suite; building the program once took 4.5 minutes here on two threads.

### 2.1 Version 0.14: faults (done on a branch), and 0.15: closing the library

**Done for 0.14** on `fix/run-file-refusals-0.14`: items 1, 8 and 11, `--help` and `--version` of item 7, and the refusal of two bodies at one place
(for every kind with several bodies, not only punctures). Their rows stay for the record. The limit of `courant` in item 1 is 0.75, not the main reader's 0.5:
0.75 ran 600 steps and 0.8 failed.

| # | What | Where | Why | B | Cost |
|---|---|---|---|---|---|
| 1, done | GH and sGB files: check every number as the main reader does | `spacetime/gh/runfile.rs:207-208, 313, 342`; `spacetime/sgb/runfile.rs:139, 153, 162-163`; the model is `run/runfile.rs:997, 1929, 1970` and `run/registry/mod.rs:490` | **[run]** in GH files `points = 15.7`, `levels = 1.9`, `every = 0`, `every = -1`, `courant = -0.25`, `courant = 5`, `dissipation = -3`, `spacing = -0.4` and `t_end = -0.2` all pass `roemer check`. Those run (15.7; `every = 0`; `courant = -0.25`; `t_end = -0.2`) end as "completed", exit 0. 15.7 becomes 15 by `as usize` | B, only for wrong files | S |
| 2 | Decide what is public. Keep `prelude`, `error`, `run::{runfile, registry, extension, output}`, `run::runner::{run, run_with, RunOptions}`, `run::simulation`, `spacetime::matter`, the grid and the initial data the guide uses. Put the rest behind a cargo feature `internals`, with no promise | `solver/src/lib.rs:79-90`; `gpu/src/lib.rs:40-64` | Every solver kernel is public today, e.g. `hydro::m1` with 111 lines, and test problems (`convergence`). Any improvement would be a break | B | L |
| 3 | `#[non_exhaustive]`, and constructors in place of struct literals, for what stays public | `run/system.rs:8, 39, 100, 128, 144`; `run/registry/mod.rs:116, 246, 263, 279, 294, 310`; `run/runfile.rs:213, 644, 751, 770, 868, 876`; `run/observer.rs:19`; `spacetime/matter.rs:24, 41` | Several GPUs, stars and cosmology all add variants to `SystemKind` and `SystemView` and fields to `EvolutionSpec`. An extension writes `InitialDataEntry { … }` in full, so one new field breaks every extension | B | M |
| 4 | The GPU crate shows `GpuBackend`, `gpu_options`, `GpuMatter`, `verify_matter` and the `evolvers`; nothing of `cudarc` | public fields `Gpu.ctx`, `Gpu.stream`, `GpuZ4c.u`, `GpuZ4c.r`, `GpuLinear.u` (`rust.txt`, "foreign") | A new version of `cudarc` would break our users. Also needed so that the second maker's backend is no special case | B | M |
| 5, done | `[device]` into a type of its own, `DeviceSpec` (kind, cards, memory), out of `EvolutionSpec` | `run/runfile.rs:770-815`; `evolution.cards` in `feat/multi-gpu-all` | Do it while the several-GPU keys are new. The run-file keys `gpus`, `computers`, `block_points` and `machine` stay as they are on the branch | B (library) | S |
| 6, done | One error type: `numerical_relativity::Error` everywhere that stays public, extensions included; `run::checkpoint::Error` becomes a source | 137 + 95 functions; `run/extension.rs:45-70`; `run/observer.rs:42, 50`; `run/checkpoint/mod.rs:50`; `verify_matter` | With `String` a program cannot tell a bad file from a full card. After item 2 far fewer functions are left | B | M |
| 7, done | The program: `--help` and `--version` (done); an unknown option is refused by name; failures on stderr; exit code 3 for a run that failed, 1 for a bad file | `roemer/src/cli.rs:77, 311, 372-404, 552, 572` | **[run]** `roemer --version` prints the usage and gives 2; `roemer check --outt x f.toml` says "--outt: No such file". A script cannot tell a bad file from a crashed evolution | B for scripts | S |
| 8, done | Two run files of one name in one call are refused | `roemer/src/cli.rs:545-575` | **[run]** `roemer run a/x.toml b/x.toml --out o` runs both and keeps only the second result, without a word | B | S |
| 9, done | Python: `out`, `device`, `progress`, `name` and the arguments of `waves` after `results` by keyword only; `Results` and `Waves` frozen; a class for the kind "extensions" | `python/python/numerical_relativity/__init__.py:290, 332, 390, 416` | Positional arguments fix the order for ever | B | S |
| 10, done (the list left out) | Outputs: a root attribute `output_format = 1`; column names as a list beside the joined string | `run/output.rs:84`; `roemer/src/cli.rs:131, 146, 157` | The attribute `format` is the run file's. A reader has nothing to test when the output changes | no | S |
| 11, done | "completed to t" gives the time reached; `check` prints the last step's time | `run/drive.rs:260`; `run/systems/vacuum_tree.rs:673` | **[run]** `t_end = 0.3` with a step of 0.125 is rounded to 2 steps, that is 0.25, and the result says "completed to t = 0.3" | no | S |
| 12, done | Old names out: `run_format_2*`, `NR_FARM_DIR` and `~/.nr-farm`; `NR_HIP_ARCH` → `ROEMER_HIP_ARCH`, `NR_HORIZON_DEBUG` → `ROEMER_…` | `roemer/src/cli.rs:110-122`; `cluster/src/lib.rs:186-203`; `gpu/src/device.rs:87`; `analysis/horizon.rs:1103` | Two prefixes, and a name from before the program had one | B | S |

### 2.2 Version 0.16: format 4, extensions, blocks

| # | What | Where | Why | B | Cost |
|---|---|---|---|---|---|
| 13 | Extensions fill and measure point by point, never a whole tree (section 3) | `run/registry/mod.rs:156-184, 201, 387, 431`; `run/system.rs:144` | `fill_tree(&mut RefinedTree)` and `SystemView::Tree` need the whole state in one memory. With blocks on two computers there is no such place | B | L |
| 14 | `Backend` and the steppers are internal (or sealed), not promised | `run/runner.rs:999-1130` | The branches already change them: `for_run`, `download_state`, `download_shift_near`, and `cosmology` takes the run file. Only our own GPU crate implements them | B | S |
| 15 | GH and sGB become systems of the one reader and the registry | `roemer/src/cli.rs:426-440`; `run/registry/mod.rs:574`; `spacetime/{gh,sgb}/runfile.rs` | **[run]** today: `roemer check` prints one line without grid or memory; a completed run is computed again every time, with or without `--rerun`; `--from` and `[checkpoint]` are refused. Python can neither check nor run them (the guide says so); extensions do not reach them | B (library) | L |
| 16 | **Run-file format 4 in place of 2 and 3** (table below). `run/runfile/upgrade.rs`, `roemer upgrade` and the notes on format-2 files go. A file of format 2 or 3 is refused, with the number and the guide's page | `run/runfile/upgrade.rs`; `run/runfile/no_effect.rs`; `roemer/src/cli.rs` (`upgrade`, `skip_reason`) | One word for one thing, before the names are fixed for years; one reader with one meaning (D65) | B, for nobody yet | M |
| 16b | **Our own files converted once:** the run files in `benchmarks/`, `research/` and `verification/`, the texts inside tests of the Rust crates and Python, and the guide's examples. A script outside the program does it and is deleted when it is done | 81 run files of formats 2 and 3 in the repository; 38 Rust files with a text of `format = 2`, more with format 3 | The conversion must not change a run: see "How the conversion is proved" | no | M |
| 17 | Checkpoints compare an input file by content, not by path | `run/checkpoint/identity.rs:160-169` | A run whose data folder moved is refused, though the SHA-256 is equal. The path is only reported | no | S |
| 18 | The registry is the one list of keys: the parser reads its keys from it | `run/runfile.rs:907, 1046`; `run/registry/builtin.rs:59, 161` | Two lists differ already: `[fluid] prolongation`. Only the registry's checks say "did you mean" | no | M |
| 19 | One library loop: `Simulation` for a user's own code, the runner for run files; `run::drive`, `System`, `Controller` internal | `run/simulation.rs`; `run/mod.rs`; C1 of the review of 16 December | Two loops with two `Observer` traits are both public. Keep `Simulation` as it is, promise its few types | B | S after item 2 |
| 20 | Defaults (decision 2) | GH `gamma0 = 0` (`gh/runfile.rs:249`), while the file's own example has 1.0; dissipation 0.1 in the main and GH readers, 0.5 in sGB; `eta = 2` whatever the mass | No constraint damping unless asked for. The boson-star head-on stopped after the merger with 0.1 and ran on with 0.5 (changelog, Unreleased) | B | S, plus test runs |

**Format 4 in full.** There is one meaning and one set of defaults: nothing depends on a file's format number.

| Today | Format 4 | Reason |
|---|---|---|
| `spin` of `kerr_schild` is the length a (one number); `spin` of a puncture is the angular momentum S (three) | `kerr_a` for the first; `spin` stays S | **[run]** `spin = [0, 0, 0.5]` is refused in one and needed in the other. The same word for two quantities with different units |
| `[fluid] mhd, a_b, b_max, e_mag, p_cut, n_s, xi, w_max, p_limits, a_outer` | table `[fluid.magnetic]` | Ten flat keys, while `eos` and `atmosphere` have tables of their own |
| `[grid] boundary = "radiative"` | table `[boundary]`, `kind = …` | The new outer boundaries (`plan_outer_boundaries.md` on `plan/outer-boundaries`) and extraction to null infinity need settings of their own |
| `[excision] radius` (GH: one sphere) | `[[excision]]`, one per hole, with `object = 1` or `centre` | Moving excision and binaries have two. `[fluid] excision_lapse` stays: it is another thing |
| values with hyphens and with underscores: `"from-data"`, `"gamma-driver"`, `"finite-difference"`; `"keep_density"`, `"chi_gradient"` | underscores everywhere | One rule |
| `[grid] follow`: a number or `"mean"`; true or false in GH | a number or `"mean"` everywhere | Same key, two types |
| sGB `kappa = -1` (negative damps); elsewhere damping is positive | positive | A sign error is silent in no other place |
| observer `constraint` (sGB), `constraints` (elsewhere) | `constraints` | |
| `[[observe]] every` is 1.0 if left out (main reader), required in GH and sGB | required | **[run]** Left out, it is taken as 1.0 without a word, whatever the mass scale |
| puncture without `position` is at the origin | required, also for one body | With two or more it is required since 0.14 |
| a second observer of a kind renames the first: `waves` → `waves_1` | `name` key; without it the first keeps its name, the next is `waves_2` | Adding a measurement breaks the script that read the old one |
| no key for the time between checkpoints; GH always 30 minutes (`cli.rs:148`) | `[checkpoint] minutes` | |

**How the conversion is proved.** The script writes down every changed default explicitly (a file that relied on `every = 1.0` gets that line), so no run changes. The last
version with the old readers reads each old file, the new one its converted file, and the two parsed runs must be the same, field by field: 0 differences over all
files. The golden digests of the numbers stay; attributes that hold the run file's own text change and are compared apart. Changed defaults then come as a commit of
their own, with the runs they change named.

**What becomes simpler through D65:**
- No translation 3 → 4 that must be right for ever, and none of the double tests for it: `upgrade.rs`, its tests, and with decision 3 also `checkpoint/legacy.rs`,
  `identity_v1.rs` and their tests, together about 2100 lines.
- Defaults need no format number: item 20 changes one place instead of two sets.
- Refusals hold for every file. Today a format-2 file gets a note where a format-3 file is refused.
- `roemer upgrade` and its options need no promise. The command comes back only if a format 5 comes within 1.x, where the promise holds.
- `roemer run` compares a finished output's run file with the present one as text and identity, without translating either.
- G2 needs the repository's present files only, not those of every release.
- **The price:** outputs written before 0.16 hold a run file that 0.16 cannot read, and a run stopped before 0.16 cannot be continued. Our own long runs must be
  finished, or repeated, first; the release that made an output still reads it.

**Looked at and kept:** kinds and keys of stars and tables; `[grid.chains]` and `[grid.adaptive]`; times in units of the run's mass; cgs only inside
tables, km only in the points files of LORENE and FUKA (documented); `memory_budget_gb` in 10⁹ bytes; the checkpoint container, whose optional
sections already allow growth; `Error`, `KeyType` and `RunOptions`, which are `#[non_exhaustive]`.

**What would have blocked later work:** several GPUs: 3, 5, 13, 14. Stars and cosmology in blocks: 3, 13, 14. Moving excision: `[[excision]]`, 15. New
boundaries: `[boundary]`.

## 3. Extensions in run files

**What exists** (`run/registry/mod.rs`, guide chapter "Extending"): an extension registers an initial-data kind, a table that puts matter on the boxes and
an observer. Keys are typed and checked with suggestions, observers' state goes into checkpoints, and `roemer::cli::main_with` builds the program. Two
extensions of the repository use it, and `roemer/tests/registry_extension.rs` tests it from outside.

**What is missing:**
1. *Stars.* Extensions' data and tables are refused for anything but black-hole trees (`registry/mod.rs:387, 431`).
2. *The GPU.* The entry says `gpu: true`, but a run file reaches only the three built-in models of `builtin_gpu_matter` (`gpu/src/lib.rs:685`). A user's
   own model runs on the card from Rust (`GpuRefinedTree::with_matter`), not from a run file. The flag is a promise nobody checks when the file is read.
3. *Blocks:* item 13.
4. *Input files* that an extension reads are not in the checkpoint's identity (`identity.rs:215-237` knows LORENE, FUKA and tables only).
5. *Keys inside nested tables* are the builder's to check; an unknown one can pass in silence.
6. *One matter only* per run, at most 32 fields (`spacetime/matter.rs:20`).
7. *Python* cannot add extensions: they are compiled in (D21). Stays so for 1.0; say it in the guide.

**The rule for all three pieces.** The program owns the grid, the cuts and the order of sums; the extension is asked about points. So a result cannot
depend on the number of cards or cuts. Arguments and results are numbers and slices of numbers, so the same functions can later be offered to other
languages through a C interface (D21). An entry is made by a constructor and can grow:

```rust
r.initial_data(InitialDataEntry::new("ring_wave", ring_wave).keys(KEYS).doc("a ring of scalar field"))?;
```

### 3.1 Initial data

```rust
pub trait InitialData: Send + Sync {
    fn describe(&self) -> String;
    /// Files that are read: their SHA-256 goes into the checkpoint's identity.
    fn inputs(&self) -> Vec<PathBuf> { Vec::new() }
    /// Once on every computer, before any point: solve, or read the files.
    fn prepare(&mut self, _run: &RunInfo) -> Result<()> { Ok(()) }
    /// The state at one point. Called for the points of every block in any order, from many threads.
    fn at(&self, x: [f64; 3], out: &mut PointState) -> Result<()>;
}
```

`PointState` has the metric, extrinsic curvature, lapse and shift (flat space to begin with), the matter's fields as a slice, and density, pressure and
velocity for stars. `x` is always computed from the whole box's indices, never from a block's, so that it is the same to the last bit for every cut.
`positions`, `tracking_density` and `far_metric` stay as today.

*Example: a ring of scalar field, φ = A exp(−((ϱ − R)² + z²)/w²).*

```rust
struct Ring { a: f64, r: f64, w: f64 }
impl InitialData for Ring {
    fn describe(&self) -> String { format!("a ring of scalar field, radius {}", self.r) }
    fn at(&self, x: [f64; 3], out: &mut PointState) -> Result<()> {
        let d = x[0].hypot(x[1]) - self.r;
        out.matter[0] = self.a * (-(d * d + x[2] * x[2]) / (self.w * self.w)).exp();
        Ok(())      // metric flat, momentum zero
    }
}
```

```toml
[initial_data]
kind = "ring_wave"
amplitude = 1e-3
radius = 5.0
width = 1.0
```

### 3.2 A matter source

`Matter` keeps its functions of one point. `GpuMatter` disappears into it: `device_source` returns the device's functions, and the entry's `gpu` flag goes.

```rust
pub trait Matter: Send + Sync {
    // name, field_names, stress_energy, rhs, radiative: as today
    /// The same functions for the GPU; None: processor only, and a file with kind = "gpu" is refused.
    fn device_source(&self) -> Option<String> { None }
}
```

The GPU backend compiles that text into its kernels as it does for the built-in models; blocks need nothing else, since a model sees one point and first
derivatives. `verify_matter` stays the user's test that both forms agree, and the guide asks for it.

*Example: a scalar field with a mass, ∂ₜφ = −αΠ + βⁱ∂ᵢφ, whose device form is one string.*

```rust
struct MassiveScalar { m: f64 }
impl Matter for MassiveScalar {
    fn name(&self) -> &str { "massive_scalar" }
    fn field_names(&self) -> &[&'static str] { &["phi", "pi"] }
    fn stress_energy(&self, p: &MatterPoint) -> StressEnergy { /* ρ, S_i, S_ij from phi, pi, dphi */ }
    fn rhs(&self, p: &MatterPoint, d: &MatterDerivs, out: &mut [f64]) { /* … */ }
    fn device_source(&self) -> Option<String> { Some(SOURCE.replace("MASS", &format!("{:e}", self.m))) }
}
r.section(SectionEntry::matter("massive_scalar", |t| Ok(Box::new(MassiveScalar { m: number(t, "mass")? }))).keys(&[KeySpec::new("mass", Number)]))?;
```

```toml
[massive_scalar]
mass = 0.4
```

**A gap to close with this:** today's `stress_energy` receives no derivatives (`spacetime/matter.rs:59`), and a field with a gradient energy needs them.
The complex scalar field gets round it with fields of its own for the gradient. Give `stress_energy` the derivatives too: breaking, so before 1.0; the kernels
must follow, so measure what it costs built-in models. A source that is not a field (a fluid of one's own) is not promised at 1.0.

### 3.3 An observer

```rust
pub trait Observer: Send {
    /// The fields read; only these are fetched from the cards.
    fn fields(&self) -> Fields;
    /// One row, or None. `view` samples and sums over all blocks.
    fn observe(&mut self, t: f64, view: &View) -> Result<Option<Vec<f64>>>;
    fn save(&self) -> Vec<f64> { Vec::new() }
    fn restore(&mut self, _state: &[f64]) -> Result<()> { Ok(()) }
}
```

`View` offers `sample(field, x)` (interpolated on the finest box there), `sphere(field, r, n)`, `sum(level, |p| …)` and `max(level, |p| …)`, and `tracked()`
(positions of the objects). Sums are taken in the whole box's order, so their last bit does not depend on the cuts. A level that is refined is summed
without the part that finer boxes cover, on request.

*Example: the scalar field's largest value, and its value on the axis.*

```rust
struct Peak { z: f64 }
impl Observer for Peak {
    fn fields(&self) -> Fields { Fields::matter(&["phi"]) }
    fn observe(&mut self, t: f64, v: &View) -> Result<Option<Vec<f64>>> {
        let largest = v.max(v.finest(), |p| p.matter[0].abs());
        Ok(Some(vec![t, largest, v.sample("phi", [0.0, 0.0, self.z])?]))
    }
}
r.observer(ObserverEntry::new("peak", |a| Ok((vec!["t", "max", "axis"], Box::new(Peak { z: a.number("z")? })))).keys(&[KeySpec::new("z", Number)]))?;
```

```toml
[[observe]]
kind = "peak"
every = 0.5
z = 3.0
```

**Marks, to be fixed before the code:** each example runs from a run file on the processor and on the emulated card, whole and in 1, 2 and 4 blocks, and 0
values differ; a resume in the middle too; an unknown key at any depth is refused by name; the repository's two extensions move to the interface and
their results do not change by a bit.

## 4. The promise, as the guide could say it

The text below is a draft for 1.0. It is **not** in the guide: today it would be untrue.

> ### What stays the same
>
> From version 1.0, a new version 1.x keeps what you built on 1.0 working:
> - **Your run files.** A file that runs in 1.0 runs in every later 1.x, with the same meaning and the same defaults. Should the format get a new number, files written for
>   1.0 are still read. (Files from before 0.16 are not.)
> - **The program.** Commands, options and exit codes stay. New ones may come.
> - **Your results.** Names of series, columns and attributes in the output file stay, and the file says which output format it has.
> - **Python.** Functions, argument names and exceptions stay.
> - **Your extensions and programs in Rust.** What the library's front page lists as stable stays, extensions included. You may have to compile again.
> - **Your checkpoints.** A run stopped with version 1.x resumes in any later 1.x. It does not resume in an older one.
>
> ### What may change
>
> - Anything marked *experimental*, in any version: hyperboloidal slices, generalized harmonic and scalar–Gauss–Bonnet runs, and what is behind the cargo feature `internals`.
> - The wording of messages and log lines. Do not let a script depend on them: use exit codes and the output's attributes.
> - The numbers themselves, when we find an error or improve a method. The changelog then says which runs are affected and by how much. We do not
>   change a default method within 1.x.
> - A wrong file that was accepted by mistake may be refused later, by name.
>
> ### How we tell you
>
> The changelog lists every change under Added, Changed, Deprecated or Fixed. Something that will go is first marked deprecated: it works for at least one
> more 1.x version and tells you what to use instead. It is removed only in 2.0.
>
> ### Rust
>
> The minimum version is written in `Cargo.toml` (1.88 today). It may rise in a new 1.x, never in a correction 1.x.y, and always to a version that is
> at least six months old.
>
> ### The same numbers everywhere
>
> One version of Roemer gives **computationally equivalent** results: identical to the last bit, on one processor thread or many, on the processor or a
> graphics card, on one card or several, stopped and resumed or not. Two different versions need not agree to the last bit; the changelog says when they do not.

**Before this may be printed:** format 4, items 1 to 20, and the tests of section 5 green for one release. "On one card or several" needs the test with real
cards, and for one card it is shown only for the cards the guide lists as tested. The present minimum of 1.88 is only declared: `rust-toolchain.toml`
and the automatic tests use the current stable compiler, so no test builds with 1.88 today.

## 5. The tests that guard it

| Test | What it does | Cost to build | Cost to run |
|---|---|---|---|
| **G1 Snapshot** | The inventory's lists are kept in the repository. A test makes them again and fails on any difference: removed or changed lines are named "breaking". A changed list is committed with its changelog line | S | seconds for the four text lists; the Rust list 14 s here once the dependencies are built (two threads), some minutes the first time; with one fixed compiler |
| **G2 Own files** | Every run file of the repository is read by the present reader (`every_repository_run_file_parses`, exists). From 1.0 also the files of each 1.x release, once per content, with their canonical text recorded, so that a changed default is found, not only a refusal | S, from 1.0 | under a second |
| **G3 Every key** | Done for format 3 on `fix/run-file-refusals-0.14` (`run::runfile::every_key`): 26 small files use every key of the three readers together (326 names, asked of the program itself). A key in no file fails, and so does a table that does not refuse an unknown key by name. In 0.16 the files are converted like the others | S for format 4 | 0.4 s |
| **G4 Checkpoints** | One small checkpoint per system from every release since 0.16 resumes, with the recorded digest where the numbers are unchanged. Precedent: `solver/tests/fixtures` (15.6 MB) | S per release | short runs |
| **G5 Extension** | An extension crate outside the workspace, written against 1.0, never edited, must compile and run | S | one build |
| **G6 Oldest compiler** | `cargo check` with 1.88 | S | one build, before each release |

**Tried [run]:**
- **Corpus, used once.** It showed what the repairs for 0.14 refuse; it does not stay as a test (D65). The release tags and main hold 159 different run files of format 2 and 3 (57 and 102; the first in 0.5.0). The present reader accepts 133. The other 26 stop at an
  equation-of-state table that is not in the repository: the reader opens it while parsing. A reader that checks a file without its data would close that gap, and users
  need it too (checking on a laptop, running elsewhere). No file was refused for its keys. (GH and sGB files went through `roemer check`, the others through the reader alone,
  so a refusal that only comes from the layout is not covered.)
- **Why G3.** Those files use 65 of the 109 keys of the main reader's tables and 16 of its 34 observer keys, and **no file in any release is a generalized harmonic run** (0 of 27 keys).
  sGB: two files, 17 of 18 keys. A corpus of the repository's own files alone would guard barely half of the interface.
- **G1 on real changes, 0.13.0 against main:** 29 Rust lines removed, 39 added; run files 2 and 2; program, formats and Python none. The removed ones are the RAM-expansion names of the
  changelog, and `run::systems::vacuum_tree::observers`, whose changed arguments the changelog does not mention. It is internal, which is the case for item 2.
- G1 did **not** see the keys that 0.14 refuses in combination with others. Only G2 and G3 can.

G1 can start now, in 0.15, before anything is promised: the snapshot then shows each planned break. G3 exists and is the main guard of
run files, since there is no corpus of old ones; G4 and G5 come with 0.16.

## 6. Order

0. **0.14:** the faults (1, 8, 11, part of 7), on `fix/run-file-refusals-0.14`.
1. **0.15:** G1; then 2, 3, 4, 5, 6; the rest of 7, and 9, 10, 12 together. Merge after the several-GPU branches: 3 and 5 touch `runfile.rs`, `system.rs` and `cli.rs`, as they do.
2. **0.16:** 14 and 13 with stars and cosmology in blocks (the new interface is tested by the thing that needs it); then 15, 18, 16 with 16b, 20, 17, 19; G4 and G5; the two extensions moved. 15 comes before 16, so that only one reader learns format 4.
3. **1.0:** only the promise in the guide, G6, and the files of 1.0 recorded for G2. The readers of old checkpoints go with those of old run files, in 0.16.

If 0.16 becomes too large, format 4 (16, 18, 20) is the part that can be cut out and tested alone; the extension interface is not, because blocks change it.

## 7. Decisions of the Author (D65, 23 December)

1. **The Rust library:** the short list of item 2 is promised; everything else is behind the feature `internals`, without a promise.
2. **Format 4 in 0.16, with better defaults:** yes, and, changed from the recommendation, **no support for older run files**, since there are no users yet. Defaults that change:
   constraint damping on for generalized harmonic runs, `every` and `position` required. Dissipation and `eta` stay until runs show better values; 0.5 is so far supported
   by one boson-star run.
3. **Checkpoints:** 1.0 reads those of 0.16 and later. The readers for 0.9 and before, and identity version 1, go.
4. **Generalized harmonic and scalar–Gauss–Bonnet runs** are marked experimental at 1.0, though read by the one reader.
5. **The minimum Rust version** rises only in 1.x, to a version at least six months old.

**Cost, writing only** (each group also needs a build and a full suite): 16 falls from L to M, 16b is new (M), G2 needs nothing before 1.0, and the readers' removal is S. So 0.16 costs
about the same to write as before, and every later version less.

## 8. Marks for 0.15

Fixed on 23 December 2026, before the code, on `feat/stable-interface-0.15` (the joined several-GPU code with 0.14 merged). A missed mark stays here.

| Mark | Step | What must hold |
|---|---|---|
| I1 | G1 | One planted change in each of the five lists (a run-file key taken out, an option taken out, a section's version, a Python argument, the arguments of a public Rust function) fails the check and is called breaking: 5 of 5. An added optional key is called new, not breaking. Without a change: 0 differences |
| I2 | Item 2 | Without the feature `internals` the core crate's list has at most 1700 lines (5034 before) and the GPU crate's at most 120 (639 before). Every library path in the guide's Rust examples is in the list |
| I3 | Item 3 | No `open` struct or enum is left in `run` and `spacetime::matter`, except types whose fields can never grow, each named with its reason. The repository's two extensions and the test extension make their entries with constructors only |
| I4 | Item 4 | No type of `cudarc` in the GPU crate's list (8 before) |
| I5 | All | The golden and the identity tests pass unchanged. No line that computes a value changes (read from the diff). The builds for CUDA, HIP and the emulator compile, and so do all tests, examples and research crates |

Items 5, 6, the rest of 7, 9, 10 and 12 get their marks before their code.

**Results.**
- **I1: pass.** Tried on a copy of the merged code: `[checkpoint] keep_last` taken out, `--stdout` renamed, `leakage.tau` at version 2, `out` of Python's `run` renamed and an
  argument more for `Tov::surface_tags`: 5 of 5 fail and are called breaking. A new key `[checkpoint] minutes` is called new. Unchanged: 0 differences. The Rust list is
  compared in the automatic checks, not by `cargo test`, because it needs one fixed compiler (1.92.0) and a build of the documentation.
- **I2: pass.** The core crate's list has 1543 lines (5037 on the merged code), the GPU crate's 110 (695). The check also looks up every library path of the guide's Rust
  examples in the list: 100 paths, all found.
  The guide's extension and 16 examples of its library chapters also compile in a separate program that does not switch the feature on.
- **I3: pass.** One `open` type is left there: `runner::SharedTagger`, a wrapper round one shared tagger, which has nothing to grow. `matter::StressEnergy` is
  `z4c::Z4cMatter` (ρ, S_i, S_ij, S: the whole 3+1 split) and stays open too. The settings of other modules (`HorizonSettings`, `XctsOptions`, …) stay open, so that
  `..Default::default()` keeps working in users' programs. The test extension uses constructors only.
- **I4: pass.** No type of `cudarc` in the GPU crate's list. Types of the core's internal modules still appear in it (`LinearGrid`, `BoxState`, `FluidBudget`,
  `CosmoEvolver`): they are named in signatures and carry no promise.
- **I5: pass, for items 2 to 4.** `golden_runs` (22 tests), `identity_v1_golden`, `identity_v2_golden` and `fluid_options_golden` pass and none of them was changed. In the
  diff no line that computes a value changed. `cargo check --release` of the whole workspace with tests, examples and research crates passes, and of the GPU crate as it is and with `hip`
  and `emulate`. Nothing was run on a real card.

### Second part: items 5, 6, the rest of 7, 9, 10 and 12

Marks fixed on 23 December 2026, before the code.

| Mark | Step | What must hold |
|---|---|---|
| I6 | Item 5 | `RunFile.device` is a `DeviceSpec` (kind, cards, memory); `EvolutionSpec` holds none of the three. The kind is an enum, so that a program cannot name a device that is silently taken as the processor. 0 lines of the recorded run-file list change through this step. The identity tests and the `Debug` text of a run file (part of old checkpoints) are unchanged |
| I7 | Item 6 | No function, function type or trait method in the lists of the core, the GPU crate and `roemer` returns `Result<…, String>`. An error that an extension gives a kind keeps it up to the caller of the runner; one without a kind gets that of its place (initial data, numerics, run file). The messages stay as they are |
| I8 | Rest of item 7 | For every command: an option it does not know is refused by name, exit code 2, and nothing runs; so is an unknown command, and an option that the command would ignore. Failures stand on stderr and none on stdout. Exit codes 0 (done), 1 (refused before anything ran), 2 (the command line is not understood), 3 (a run failed), each shown by a test of the program |
| I9 | Item 9 | In Python only `path` and `results` can be given by position; `Results` and `Waves` cannot be assigned to; an extension that cannot be registered raises a class of its own |
| I10 | Item 10 | Every HDF5 file the program writes says `output_format = 1` at its root. The reader refuses a later number and says why, and reads files without the attribute. Column names that the file cannot hold (a comma, a slash, two of one name) are refused before the first step. The second half of item 10, the names as a list as well, is left out: it repeats what the file says already, and is a feature, not a repair (D71) |
| I11 | Item 12 | None of the old names is left in the code or in scripts that call it: `run_format_2*`, `NR_FARM_DIR`, `~/.nr-farm`, `NR_HIP_ARCH`, `NR_HORIZON_DEBUG` |
| I12 | All | As I5, for this part; the lists are recorded last, after the merge of the option for the algebraic constraints |

**Results.**
- **I6: pass.** The recorded run-file list is unchanged (559 lines), and so are the identity tests and the `Debug` text of a run file. The text of `EvolutionSpec` alone lost `device`, so
  one unit test that printed it has a new expectation.
- **I7: pass.** No line of the three lists returns a `Result<…, String>`. A test runs an extension that fails in its two build functions, `fill_tree`, `every_step`, `observe` and
  `restore`, each once with a kind of its own and once without: 12 of 12 arrive as they should. The messages are the same. Not covered: `run::checkpoint::Error` is not in the list and stays as it is; the two research
  crates keep functions of their own that return a `String`; the matter of an extension that fails only on several cards loses its kind there (`gpu/src/multi/run.rs`, left alone by this branch).
- **I8: pass.** One test gives each of 22 commands two unknown options in two places and 32 other command lines that are wrong (an option of another command, one without effect, a value that cannot be read, a second
  file, an unknown command): exit code 2, the reason by name, nothing on stdout, nothing made in the folder. Another shows the codes 0, 1 and 3 and that no failure is on stdout. Found on the way and mended:
  `roemer testbed --t-end 2` with the default `--every 10` computed nothing and said "completed to t = 2"; `roemer cce --l-max 2.5` computed with 2; `roemer cluster run 5m` took 60 s; `roemer waves --out` without enough radii
  wrote no file and ended with 0. `check --data` says it now when a kind of run file has no initial data that it could set up. `cluster` and `cce` follow the same codes.
- **I9: pass.** Tested with the module built from this code: 20 of 20 of the package's tests.
- **I10: pass.** The three writers (a run's output, the `fields` observer, the failure snapshot) say 1. Not among them: `Table::write_stellarcollapse`, which writes another program's format for tests.
  Names are checked once at the start of the run loop, so those of the built-in observers too.
- **I11: pass.** The five names are left in the changelog and in old documents only. `NR_HIP_ARCHS` (a test's list of architectures) and the other `NR_…` variables were not part of the item and stay.
- **I12: missed as it is written, for step 10.** Six recorded digests of the golden corpus changed (`branch_courant`, `cosmology`, `failure_snapshot` on both devices, `refined_tov`,
  `tov_tracers_fields`), in the line for "the other files" only: it is over the bytes of the 3D output and of the failure snapshots, and those now carry `output_format`. With the
  two lines that write the attribute taken out, all six passed as recorded before; with them the snapshot is 50 bytes longer. The digests of the results did not change in any case, nor did the
  identity tests, `fluid_options_golden` and `run_loop`. The rest holds: no line that computes a value changed (read from the diff); the whole workspace compiles with all tests, examples and
  research crates, and the GPU crate with `hip` and `emulate`; 12 emulated tests of the GPU functions that were wrapped pass. Nothing was run on a real card. The lists are recorded for this branch alone,
  since the option for the algebraic constraints was not merged yet: record them once more after that merge.

## 9. Silent faults: a read through the solver, the GPU crate and `roemer`

23 December 2026, after D71 ("nothing may give a wrong or a missing statement without a word"). Classes: **wrong** (a number that is not what its name says), **misleading** (a missing or untrue
statement), **harmless**. Lines are those of `538a30ae`.

**Measured first.** Ψ₄ is computed no nearer than 5 points to a box's face and is zero beyond; the interpolation takes 4 points. So a sphere needs a distance of 6h from the face. The code asked for 3h.
On an exact Teukolsky wave (n = 49, 81 and 129; two times each) the (2,0) mode was, against the exact one:

| Distance to the face | 3.0h | 3.5h | 4h | 4.8h | 5h | 6h | 7h |
|---|---|---|---|---|---|---|---|
| amplitude, lowest and highest (corrected in section 13) | 0.73 to 0.93 | 0.82 to 0.92 | 0.91 to 0.97 | 1.000 to 1.006 | 1.002 to 1.010 | 0.999 to 1.000 | 0.998 to 1.000 |

and up to 0.20 of it appeared in (4,0), which the wave does not have (0.026 to 0.070 at 4h, below 4 × 10⁻⁴ from 6h on).

| No. | Where | Fault | Class |
|---|---|---|---|
| A | `run/runner.rs` 97, 549; `systems/vacuum_tree.rs` 383, 500; `run/simulation.rs` 213, 283 | `waves` and `psi4` spheres nearer than 6h to a face read zeros; the radius of `psi4` is not looked at at all | wrong |
| B | `spacetime/z4c_grid.rs` 959, `spacetime/adm_far.rs` 25 | the same for the `adm` observer's sphere (needs 4h); its radius is not looked at | wrong |
| C | `spacetime/z4c_grid.rs` 188 | a `constraints` shell that holds no grid point gives H = M = 0, a perfect result | wrong |
| D | `initial_data/punctures.rs` 166; `initial_data/einstein_maxwell.rs` 40, 133 | a linear or outer solve that stops at its largest number of iterations is used as if it had converged | wrong |
| E | `run/drive.rs` | an end before the start (a branch or a resume with an earlier `t_end`) runs nothing and says "completed to t = t_end" | misleading |
| F | `run/drive.rs`, `fail` and the check for non-finite values | if the output cannot be written either, the reason of the failure is lost | misleading |
| G | `systems/fluid_tree.rs` 128 | the failure ring that cannot be fetched from the card is taken as empty | misleading |
| H | `analysis/fields_output.rs` | a plane outside the grid: an output without points, for ever | misleading |
| I | `hydro/neutrinos/piece.rs` 370, `fluid_tree/transport.rs` 226 | `radii` and `n_theta` with `scheme = "leakage"` are ignored; M1 spheres that leave the grid lose the points outside | misleading, wrong |
| J | `spacetime/sgb/runfile.rs` 118 | entries of `switch_off` that are not numbers are dropped | misleading |
| K | `roemer/src/cli.rs` 690, 896, 317, 342 | `convert` of a file it does not convert prints nothing and ends with 0; `testbed` ignores files it cannot write; an output that cannot be read, or that belongs to another run file, is overwritten without a word | misleading |
| L | `spacetime/cosmology/run.rs` | a peak of the spectrum that the grid does not hold is left out of the initial data | wrong |

**Marks**, fixed before the code:

| Mark | What must hold |
|---|---|
| S1 | A: a `waves` sphere is taken on the finest level that holds it with 6h; a radius that not even level 0 holds is refused by name, for `waves` and `psi4`, and by `Simulation`. On the exact wave, at the largest radius allowed, the (2,0) mode is within 0.5 % and (4,0) below 0.2 % of it; at 4h the old answer is off by more than 3 % (so that the test can see the fault) |
| S2 | B: the radius of `adm` is refused beyond 4h from the face. At the largest radius allowed the mass equals that of the same data on a larger grid to 10⁻¹² |
| S3 | C to L: each has a test that fails on the old code, and each message names the key or the file |
| S4 | A run whose radii were good gives the same bits. Digests of the golden corpus change only for run files in the zones of A and B, and each is named with its reason |

**Added while mending** (after the marks were fixed):

| No. | Where | Fault | Class |
|---|---|---|---|
| M | `spacetime/gh/grid.rs` 625, `spacetime/sgb/run.rs` 167 | as C, for generalized harmonic and scalar–Gauss–Bonnet runs: no point gives a constraint of 0. Now not a number | wrong |
| M2 | `systems/fluid_tree.rs` 412 | as C, with the *default* shell: in a run of two stars it is about the grid's centre, and on the finest level, the default, no star's box is there. H = M = 0 for the whole inspiral. Found by the golden case `refined_stars`. Now NaN, with a line in the log. Whether the shell should be about the star's box, as in vacuum, is a question for the Author | wrong |
| N | `runner/reach.rs`, `cut_shells` | an `r_out` beyond the level's points: the norm covers the part inside only. Still computed, as the shell inside a cube is a fair choice; the log says it | misleading |
| O | `cluster/src/lib.rs` 311 | a job whose files cannot be read is left out of the list; unknown keys in job and worker files are passed over. Now said, and refused | misleading |

**Found and not mended**, for a decision or for others' branches:

| Where | What | Class |
|---|---|---|
| `spacetime/z4c_grid.rs`, format 2 and `Simulation` | spheres in the zones of A and B are only warned of, not refused: a stored output of 0.9 lies there. Can be refused in 0.16 | wrong, but said |
| `initial_data/einstein_maxwell.rs` 47, 138; `gpu/src/poisson.rs` 171; `pulse.rs` 245 | the inner linear solves inside the outer iteration are used without a look at their residual; only the outer change is checked. `solve_time_symmetric` says its residual, and no caller looks | possibly wrong |
| `systems/fluid_tree.rs` 893, `vacuum_tree.rs` 588 and 625, `star_tracking.rs` 66, `gh/run.rs` 201 and 331, `sgb/run.rs` 125 | a failure there does not write the output nor its `result`: the file on disk is the last one written (up to 5 minutes older) and does not say that the run failed. The screen does. The same for an observer's error in `drive` | misleading |
| `runner/refined_fluid.rs` 349 | a kept excision radius that cannot be read is left out without a line; the radius then comes from the last horizons alone | misleading |
| `systems/fluid_tree.rs` 814 | a star in which no matter is found keeps its last centre without a line | misleading |
| `systems/fluid_tree.rs` 97 | ghost cells that fell back count as none when a run goes from several cards to one | misleading |
| `gpu/src/multi/run.rs` 254 | the error loses its kind | misleading |
| `gh/run.rs`, `horizon` | a horizon that is not found is a row of zeros with found = 0, without a line; elsewhere NaN | harmless |
| `roemer/src/cli.rs` 217 | `gpu_usable` does not give the driver's reason | misleading |
| `run/output.rs` 144 | attributes that are not text are left out when an output is read | harmless |
| `run/resume.rs` 259 | a checkpoint that cannot be looked into gives no identity, as one without | misleading |
| `spacetime/cosmology/run.rs` 281 | the schedule ends at 10⁸ steps, whatever `t_end` is | wrong, out of reach in practice |
| `[[observe]] every` below the time step | a row at every step, without a line | harmless |
| `cce/cli.rs` 223 and 323 | a radius in the file that is not a number is taken as missing | harmless |
| `--rerun` for GH, sGB and extension files | no effect: these always run again | harmless |

*Not read in detail:* the single-card files of the GPU crate beyond their fall-backs, the FUKA and LORENE readers, the limits of the TOV and Proca solvers, the waves' post-processing.

**The marks, as they came out** (processor only; nothing was run on a real card):

| Mark | Result |
|---|---|
| S1 | **Partly missed.** Run files of format 3: met, with the exact wave as fixed. `Simulation` and format 2 only warn in the log: a stored 0.9 output has spheres in the zone, and a refusal would have broken them |
| S2 | Met for format 3; format 2 warns |
| S3 | **Partly missed.** C, D, E, F, H, I, J, K and L have tests. G has none: it needs a card that fails while its memory is read. P has none of its own (the test of D covers the function it calls). Not every test was run against the old code to see it fail |
| S4 | **Missed as written.** It allowed new digests for the zones of A and B only; two changed, both because of C. `bl_single`: its run file, whose shell was empty, now has other radii and another level. `refined_stars`: only H = M = 0, which are now NaN; with the old line put back the old digest came out to the last bit. The other 15 cases are unchanged |

**Results that used a sphere in the zone:** `benchmarks/results/black_holes/head_on_waves.md` (r = 18) and `benchmarks/runs/boson_stars/results_m11_0.14/README.md` (r = 60 and 120), both marked there and
to be computed again; `verification/neutron-star-merger/miss` runs e2 and e5 (r = 300). The fine FUKA run (r = 100 and 200) lies at 5.96h, where the measured error is below 1 %.

## 10. Silent faults, second part

Read on 23 December 2026: failures that the output does not state, linear solves whose residual nobody looks at, the single places left over from section 9, and the files not read there:
the waves' post-processing, the FUKA and LORENE readers, the characteristic evolution's reader.

| No. | Where | Fault | Class |
|---|---|---|---|
| A | `run/drive.rs`, `run/system.rs` | an error of an observer, of a synchronisation, of a checkpoint, and every `StepFailure::raw` (moving boxes, tracking, regridding, generalized harmonic, scalar–Gauss–Bonnet) ends the run without `result` and without writing the output: the file is up to 5 minutes older and does not say that the run failed | misleading |
| B | `initial_data/einstein_maxwell.rs` 47, 138; `gpu/src/poisson.rs` 171; `spacetime/linear.rs` 596 | the inner linear solves are used whatever their residual is | wrong |
| C | `runner/refined_fluid.rs` 349 | a kept excision radius that is not a number is left out without a word | misleading |
| D | `systems/fluid_tree.rs` 814, `systems/star_tracking.rs` | a star in which no matter is found keeps its last centre without a word, and its boxes stand still | misleading |
| E | `systems/fluid_tree.rs` 97 | a run that goes from several cards to one says a total of ghost cells that fell back as if it were the whole run's | wrong |
| F | `run/resume.rs` 259 | a checkpoint that cannot be looked into gives no identity | to be checked |
| G | `roemer/src/cli.rs` 217 | "no usable graphics card" without the driver's reason | misleading |
| H | `gpu/src/multi/run.rs` 247, 254, 280 | the error loses its kind | misleading |
| I | `analysis/waveforms.rs`, ω₀ | the default cut-off is a quarter of the (2,2) mode's mean frequency, also where that mode is only noise (a head-on collision along z). Measured on a model signal of ω = 0.37 with noise of 10⁻¹² in (2,2): ω₀ comes out 4 to 17 times too high (sampled every 1 to 0.25), and the energy is 36 to 95 % too low | wrong |
| J | `analysis/waveforms.rs`, extrapolation | a run shorter than the delay between the radii has no or only a few retarded times in common: E = J_z = 0, or that of a scrap of the wave, stated as the value at infinity | wrong |
| K | `analysis/waveforms.rs` | a negative or non-finite mass, ω₀ ≤ 0, times that do not increase and values that are not numbers go through | wrong |
| L | `analysis/waveforms.rs` | a series that does not end near zero (the integration takes it as periodic), and gaps in the samples, are not mentioned | misleading |
| M | `initial_data/lorene.rs`, `fuka.rs` | imported values may have no points, a negative density, a lapse or determinant ≤ 0, or a speed ≥ 1 | wrong |
| N | `initial_data/lorene.rs` `stars_at` | values files without centres: two entries may be the same star, though the comment says they may not | wrong |
| O | `initial_data/fuka.rs` `mismatch`, `adopt_eos` | a comparison with the equation of state that gives no number counts as agreement; ε and Y_e beyond the tolerance are stated without a warning | misleading |
| P | `hydro/neutrinos/piece.rs` 271 | optical depths that did not converge at the start are stated with their change, but not as such | misleading |
| Q | `initial_data/two_punctures.rs`, `xcts.rs` | the largest residual is found with a maximum that passes over what is not a number: a solve all of whose residuals are NaN counts as converged. Read after the first rows were written | wrong |
| R | `run/runner.rs`, `waves` and `psi4` | an `n_theta` too small for `l_max` gives modes that mix (the quadrature is exact up to degree 2 n_theta − 1, the products of the modes need 2 l_max). Read after the first rows were written | wrong |
| S | `cce/worldtube.rs`, `cce/evolve.rs` | recorded values that are not numbers go into the strain at infinity, and a `--dt` that is not positive is not refused | wrong |
| T | `runner.rs` 250, `vacuum_tree.rs` 394 | `[grid] boundary = "periodic"` without cosmology: the box goes from `centre` to `centre` + points × spacing, not about `centre` as the guide says, and the shell of `constraints` about its corner holds no point: H = M = 0 in every such run (not a number since section 9). The spheres of `adm`, `psi4`, `waves` and `horizon` are placed about the box's middle, the initial data about its corner. Found by the test `a_periodic_run_file_equals_the_processors`, which section 9 left failing | wrong |

**Marks**, fixed before the code:

| Mark | What must hold |
|---|---|
| T1 | A: whatever ends a run after its first step has begun leaves an output on disk whose `result` starts with "failed at t = ", with the rows observed until then; the error returned keeps its kind and text; the checkpoint stays, and a resumed run that completes says "completed". A test for each: an observer's error, a step's, a controller's, a checkpoint's |
| T2 | B: a solve stopped at its largest number of iterations is an error that states the residual, on the processor and on the (emulated) card. Solves that converge give the same bits |
| T3 | C to H: a test each that fails on the old code, or a sentence why there is none |
| T4 | I: with (2,2) below a tenth of the strongest mode, ω₀ is within 25 % of a quarter of the wave's frequency, and the energy of the model signal within 2 % of that with the right ω₀. With (2,2) at a tenth or more ω₀ keeps its bits: every stored output of the orbiting binary gives the numbers it gave. A default ω₀ more than 1.5 times a quarter of the mode's spectral mean frequency is mentioned |
| T5 | J to P: a test each that fails on the old code. Added with Q to S, before the code of Q and R: the same for these |
| T7 | T, before the code: `constraints` on a periodic box is the norm over every point with derivatives across the faces, equal to `periodic_constraints`, not 0 for a perturbed state; `r_in` and `r_out`, and the observers on spheres, are refused by name there. The box's place is stated in the guide, not changed |
| T6 | No digest of the golden corpus changes |

**Results.**

| Mark | Result |
|---|---|
| T1 | Held. `run::drive::tests::every_failure_is_in_the_output`: an error of a step, an observer, a controller and a checkpoint, each with its rows, its kind and its text, and the resumed run |
| T2 | Held. `a_linear_solve_that_fails_ends_the_constraint_solve`, on the processor and in emulation. On the old code a field that is not a number counted as solved |
| T3 | Held for C, D, E, F (`a_refined_star_leaves_nothing_unsaid`, `a_star_that_is_lost_is_said`), G (Python's `check_info_fields`) and H (`a_check_of_several_cards_keeps_the_kind_of_an_error`). A radius that is not a number (C) cannot reach a checkpoint, whose writer refuses it; what can is a section of another length, which the test has |
| T4 | Held. Model wave (ω = 0.37), dt = 0.25, 0.5 and 1: ω₀ = 0.0925 each time, the right one, and the energy to all printed digits that with the right ω₀ (ω₀ was 1.566, 0.767, 0.406 and the energy 0.046, 0.19, 0.64 of it). The stored outputs of the orbiting binary and of the neutron stars (13 series) give the same numbers, to the last printed digit, before and after; those of the head-on collisions change: far 7.0101 → 7.0228 × 10⁻⁴, big_ko002 7.4152 → 7.4373, big 7.4303 → 7.4312, head_on_waves 10.165 → 9.870 (its published energies used a given ω₀). The boson-star head-on keeps its ω₀ and is told that it lies high |
| T5 | Held for J to S: `a_run_too_short_for_its_radii_has_no_value_at_infinity`, `nonsense_is_refused` (waves; worldtubes), `refuses_values_that_no_star_has`, `boxes_follow_imported_stars`, `reads_a_synthetic_fuka_binary`, `leakage_from_a_run_file_stops_and_resumes_bit_for_bit`, `a_source_that_is_not_a_number_is_refused`, `spheres_and_shells_outside_the_reach_are_refused`. For XCTS there is no test: no input was found that makes its linear solve get nowhere |
| T6 | Held: `golden_runs` 22 of 22 |
| T7 | Held: `a_periodic_box_has_constraints_and_no_spheres`, and on the emulated card `a_periodic_run_file_equals_the_processors` and `a_periodic_boson_star_equals_the_processors` |

**Missed by section 9:** its change of the empty `constraints` shell (not a number, was 0) and of the `radii` of the leakage left five tests failing that were not run then: `branch_tip_digests`,
`a_fuka_run_equals_superposed_table_stars`, `m1_with_fuka_data_and_a_table_stops_and_resumes_bit_for_bit`, `a_periodic_run_file_equals_the_processors` and `a_periodic_boson_star_equals_the_processors`.
The first three needed a change of the test only: with the 0 that the branch tip wrote in place of what is not a number, the digests are the recorded ones. The last two showed fault T.

**A test that did not test:** `run_on_cards_and_processor` (stars with a magnetic field or neutrinos) counted its stops from each leg's start, but `stop_after_steps` counts from the run's: the second leg ran to the end and
the third computed everything anew on the processor. It now stops at steps 2 and 4 and asserts that each leg resumed there. (`golden_cards` and `golden_computers`, with a star without either, had it right.)

**Found and not mended** (since then the periodic box, `roemer waves`, `radiation.rs`, the gaps, the tables without a root and `Tov::solve` are mended, section 12):

- The neutrinos' optical depths at the start do not converge to the default `initial_tolerance` (10⁻⁸) on two levels: after the default 2048 sweeps the relative change was 5.4 × 10⁻⁵. It is now said. Whether the
  sweeps between the levels stall there, or are only slow, is open.
- `[grid] boundary = "periodic"` without cosmology places the box from `centre` on, not about it (T). The check of the punctures takes it as centred: a puncture in the middle of the real box is refused,
  one near its corner, of which the box holds an octant, is accepted. Laying the box about `centre` (its origin at `centre` − (points − 1)/2 × spacing, `runner.rs` 250) would put all of it right; it changes the
  results of such runs, of which the repository has none.
- `roemer waves`: samples too coarse for the wave are not noticed. `analysis/radiation.rs` leaves out deposits beyond its bins without a word (library and tests only).
- The characteristic evolution interpolates across gaps in the recorded samples. `Table::beta_equilibrium` takes the nearest node where there is no root. `Tov::solve` does not check the central density against the table's range.
- No values file of LORENE or FUKA itself is on this computer: the readers were tested with synthetic files.

## 11. The constraint shell of two stars (decision D76)

In a run of two stars the shell of `constraints` lay about the centre of the grid also on a level with one box per star, where it holds no point until a box reaches the centre. It is to lie about a star's box, as in vacuum.

**The rule.** For fluid stars, two or more, the shell of a level lies about the middle of the level's first box. On a level with one box per star that is the box of star 1 (the first in the run file); it moves with the
box, and once the boxes have merged it is the merged box. On a level of one box it is that box. This is what `kind = "punctures"` and `"boson_star"` do. One star keeps the grid's `centre`. `Simulation` holds one
grid without boxes per star; its `ConstraintNorms` stay about that grid's middle.

**Marks**, fixed before the code:

| Mark | What must hold |
|---|---|
| U1 | Two stars with a box each, default shell: H and M are finite and above 0 in every row, also after the box has moved by a coarse cell, and each equals to the last bit the norm taken directly from the box of star 1 about its middle, with the fluid as source |
| U2 | On a level of one box at `centre` the rows keep their bits; so do those of one star |
| U3 | 0 values differ between the processor, one card and several (emulated), and between a run straight through and one stopped and resumed |
| U4 | The log says about which star the shell lies; the warning of a shell without a point is gone; an `r_out` beyond the box's points is still said |
| U5 | New digests only where the default shell of two stars with a box each is the shown cause. A recorded digest that holds the earlier 0 is kept, the 0 put in place of the two columns |

**Results** (23 December 2026; processor and emulated cards, no real card):

| Mark | Result |
|---|---|
| U1 | Met. Two stars to t = 4, nine rows: H 1.49·10⁻² to 1.23·10⁻², M 7.99·10⁻³ to 6.13·10⁻³, each equal to the last bit to the norm from the box that holds star 1 (1832 points); the box moved by one coarse cell at t = 2.5 |
| U2 | Met. 21 of the 22 golden runs keep their digests; so do the imported binaries whose levels have one box |
| U3 | Met. 0 values differ: processor, two emulated cards, and two, three and the processor in turn; straight through and resumed |
| U4 | Met. The log names star 1; the warning of a shell without a point is gone; an `r_out` beyond the points is still said |
| U5 | Met. One new digest, `refined_stars`. With 0 put back into H and M the new output gives the digest recorded before section 9 (`d1c21b64…`): nothing else changed. The imported binaries with a box each keep their recorded digests, 0 put in place of the two columns |

**Not covered by the decision:** one star of fluid whose box follows it keeps its shell about the grid's `centre`, so the shell may leave the box when the star moves far.

## 12. The shell of one star, the place of a periodic box (decision D78), and six silences

**One star.** Where the box of a single star of fluid follows it (`[grid] follow`, or `[grid.chains]`), the shell of `constraints` lies about the middle of the level's first box, as with two stars. A star whose boxes stand
still keeps the shell about `centre`.

**The periodic box.** A box without cosmology lies about `[grid] centre`: its points are those of a radiative box of the same `spacing` and `points`, and it repeats after points × spacing. The grid itself is told to
count its coordinates from its middle (`Z4cGrid`), and only the run files' layout asks for it: `origin` stays the box's middle, as everywhere else on the tree, so the initial data (also those solved on the grid),
the tracking, the check of the punctures, the horizon finder and the 3D output need no case of their own. The cosmological runs, the test beds and every grid built in code keep coordinates from 0. A
checkpoint written with the box in the old place must not go on in the new one: it is refused.

**Marks**, fixed before the code:

| Mark | What must hold |
|---|---|
| V1 | One star with a velocity, boxes following: every row of `constraints` equals to the last bit the norm taken directly from the box of the level about its middle, also after the box has moved |
| V2 | One star whose boxes do not follow, also away from `centre`, keeps its rows to the last bit, against the rule written out in the test (the box at `centre`, the shell about `centre`); so do two stars and vacuum. New digests only where a following box of one star is the shown cause |
| V3 | A periodic box has the points of the radiative box of the same `centre`, `spacing` and `points`, and the same initial data on them to the last bit, for punctures, punctures with momentum (solved on the grid) and a boson star, also with `centre` away from the origin. The puncture's track on both agrees to 10⁻¹² while nothing from the faces has reached it |
| V4 | The observers on spheres in a periodic box, decided so: the horizon is a surface of its own neighbourhood and is allowed if a hole in the periodic box has the horizon of the radiative box, equal to the last bit at the start and within 1 % in M_irr while nothing from the faces has reached it. `adm`, `psi4` and `waves` stand for the field far from a lone source; they stay refused if, a crossing time later, the periodic box's values differ from the radiative box's by more than 10 % |
| V5 | Cosmological runs change by no bit: the golden case `cosmology` and `thread_counts` keep their digests, and no cosmological code is touched |
| V6 | V1 and V3 give 0 differing values between the processor, one emulated card, and stop and resume; V1 also on two emulated cards. (Periodic boxes without cosmology run on one card: several are refused) |
| V7 | A checkpoint of a periodic run without cosmology from before is refused with the reason; the identities of all other run files are unchanged |
| V8 | `roemer check` prints what the log says about the shells, for one and two stars, and about spheres too near the face (format 2) |
| V9 | Said or refused, a test each: `roemer cce --mass` that is not positive; gaps in worldtube samples; `Tov` with a central density that is not positive or lies outside the table; densities of a table without β-equilibrium; deposits outside the bins of `RadiationIntegral`; samples of `roemer waves` too coarse for the wave. Good input gives the same bits and no new note |

**Not done here:** the optical depths at the start of a leakage run that do not converge (section 10, "Found and not mended"): a study of its own.

**What is known of the leakage start that does not converge** (for a study of its own; nothing was changed):

- *Seen:* `leakage_from_a_run_file_stops_and_resumes_bit_for_bit` (a star of a synthetic table on two levels) ends the default 2048 sweeps with a change of 5.4 × 10⁻⁵, against 10⁻⁸. The log and the output now say so.
- *What is iterated* (`FluidTree::enable_leakage`): one Jacobi sweep of every level, coarsest first, the finer level's ghost cells filled from the coarser depths before its sweep, and after all sweeps the coarse depths
  under a finer box replaced by the average of the fine ones. From zero, a depth can grow by about one cell's optical path a sweep.
- *What is measured:* the change is the square root of a sum over all cells and six depths, not a mean: with more cells the same change per cell gives a larger number, so a fixed 10⁻⁸ asks more of a larger run.
- *Also seen:* a uniform sphere at rest in flat space converges below 10⁻⁸ on one level and on two (`neutrinos/tests.rs`), so two levels alone are not the cause; a star's steep surface or its atmosphere may be.
- *Not known:* whether 5.4 × 10⁻⁵ still falls, stalls or alternates between two states, and how far the depths themselves are from their limit. The averaged and the interpolated depths are not those that the sweep's minimum
  would give, so that the two levels may keep pushing each other; this is a guess.
- *First steps:* write the change of every sweep, on one level and on two; compare the depths after 2048 and 16384 sweeps; measure what the difference does to the luminosity.

**The marks, as they came out** (processor and emulated cards; nothing was run on a real card):

| Mark | Result |
|---|---|
| V1 | Met: a box that follows by `follow` and one by `chains` give the norm about the box's middle in every row, to the last bit |
| V2 | Met: no recorded digest of the golden runs changed, and none was recorded anew |
| V3 | **Partly missed.** Points and initial data: equal to the last bit (99938 values each for a puncture and a moving one, 149068 for a boson star). The tracks were 2.5 × 10⁻¹⁵ apart at t = 0.5 M, but 1.1 × 10⁻¹⁰ at 1.0 M, where the test only prints them, although a wave from the face, 2 M away, at the gauge's speed of √2 needs 1.4 M. The likely cause is the stencils, whose reach of several cells a step is faster than any wave; that was not shown |
| V4 | Met, so the horizon is allowed and the far field stays refused. The hole's M_irr was 0.999069 in both boxes at the start and equal to six places until 1.5 M. At 4.0 M, on a sphere of 1.25 M: M_ADM 1.879 (periodic) against 2.469, the largest Ψ₄ 0.347 against 0.026. A first set-up with 0.2 M cells found no horizon in either box; the test uses 0.125 M |
| V5 | Met: the golden case `cosmology` and `thread_counts` keep their digests; no cosmological code was touched |
| V6 | Met: 0 differing values. The followed star on the processor, one emulated card, two, and three; stopped and resumed on the processor, on one card, and on two cards, three and the processor in turn. The periodic box (a moving puncture about a centre of its own, and a boson star) on the processor and one emulated card, there also stopped and resumed; a stop on the processor was not tried for it |
| V7 | Met: refused with the reason; the recorded identities are unchanged |
| V8 | Met, with a test of the program's output |
| V9 | Met, a test each. `Tov::solve` and its like return a star and not a result, and stay so: they panic with the reason. 17 stored outputs with waves gave no note about coarse samples. A wave faster than about 1.5 times what the samples can tell apart looks like a slow one and is not noticed |

**Found on the way:** `[grid] centre` in a cosmological run did nothing and nothing was said: its box goes from 0 on. It is refused now (format 3), as other keys without effect; no run file of the repository gives it.

## 13. Joining the waves branch: the golden case `bl_single`

Both sides changed this case. Here its run file was changed (the constraint shell on level 2, `adm` at r = 3.0, `psi4` at 2.4, `waves` at 2.0 and 2.4); on the waves branch Ψ₄ got angular vectors
of unit length in the grid's metric, at the old radii. **Written before the joined run:**

- The digest itself cannot be predicted: Ψ₄ with the new vectors at the new radii was computed on neither side, and a digest says nothing about how near two numbers are.
- `adm`, `constraints`, `horizon` and `track` keep their last rows of `feat/stable-interface-0.15`, and the digest of the other files stays.
- `psi4` and `waves` are the values of `feat/stable-interface-0.15` times (1 + M/2r)⁻⁴ with M = 1: 0.470 at r = 2.4 for the amplitudes of `psi4`, 0.410 at r = 2.0 for the first columns of `waves`; the energy in `psi4` 0.221.
  The formula met the waves branch's own change within 0.1 % at r = 3.5 (energy: 0.2 %); nearer to the hole and after 0.4 M of evolution 2 % is allowed (energy: 4 %). Columns that are zero but for rounding are left out.
- The output has the new attribute `psi4_vectors = orthonormal`.
- With the flat vectors put back in place of the new ones, and without that attribute, the digest is that of `feat/stable-interface-0.15`, to the last bit: nothing else of the join touches this run.
- No other digest changes: every other digest was changed on one side at most.

**Results.** New digest of the output: `6b152b87…`; only this file of the golden corpus was recorded again.

| Point | Result |
|---|---|
| `adm`, `constraints`, `horizon`, `track`, digest of the other files | as predicted: unchanged |
| `psi4` at r = 2.4 | 5.808451e-5 → 2.733524e-5 (0.4706) and 1.020822e-4 → 4.788604e-5 (0.4691); predicted 0.470 |
| energy in `psi4` | 1.743464e-9 → 3.810593e-10 (0.2186); predicted 0.221 |
| `waves` at r = 2.0 | 0.4092, 0.4068, 0.4058; predicted 0.410 |
| attribute | `psi4_vectors = orthonormal` |
| flat vectors put back, no attribute | the digest of `feat/stable-interface-0.15`, to the last bit |
| other digests | none changed (21 of 21) |

**What failed in the first joined run, and why.**

- `chi_floor` and `psi4_vectors_resumed` (from the waves branch): their run files have spheres 1.75 and 4 cells from the box's face, which section 9 refuses. The first now has its sphere at 0.6 (the `adm` observer only marks the time there); the second
  a box of 25 points in place of 21, with its checkpoint made anew by `8dadf694`, which still has the flat vectors.
- `program`: the waves branch says "ended at t = 1: non-finite state" where the program said "crashed (non-finite state)"; the test's text follows.
- `algebraic_on_the_card`, the three stars on two cards: the checkpoint of a star on several cards has the section `fluid.fall_back_uncounted` since section 10, which the test of the waves branch did not know. It already set
  the uncounted fall-backs aside, and now this section too; 0 of 406196 to 445500 values of the state differ from the processor's (emulated).
- `psi4_needs_its_margin_from_the_face` **does not come from the join: it fails on `8dadf694` too, and had never passed.** The run that should have shown it was ended before its result, which was overlooked. The margin of 6 cells is
  right and the test's grid was too coarse. Measured again at six times (1.6 to 3.1) and n = 49, 50, 80, 81 and 128, the (2,0) mode against the exact one:

| Distance to the face | n = 49, 50 | n = 80, 81 | n = 128 |
|---|---|---|---|
| 4h | 0.859 to 0.939 | 0.944 to 0.954 | 0.956 to 0.972 |
| 6h | 0.972 to 1.003 | 0.9985 to 1.0012 | 0.9996 to 1.0001 |
| 7h | 0.992 to 1.002 | 0.993 to 1.000 | 0.999 to 1.001 |
| 9h | 0.992 to 1.000 | 0.9987 to 1.0011 | 0.9998 to 1.0003 |

  At 4h the error stays with a finer grid; from 6h on it goes away with it, so it is the grid's own and not the face's. It is largest where the mode is small: at t = 2.2 on the test's sphere it was 20 with 50 points, and up to 159 on the others. The test now
  has 80 points and the same bounds. The table in section 9 was measured at two times only, and its "0.999 to 1.000" at 6h does not hold for n = 49 at every time.
