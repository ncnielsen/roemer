# The layers of `roemer-core` (RW-11)

Step 6 of [`plan_rebuild_0.17.md`](plan_rebuild_0.17.md), branch `rebuild/layers-0.17`, begun on 27 December 2026 from 34a7e936. D137: the layers stay modules inside `roemer-core`; a test refuses a
dependency in the wrong direction. Sections 1 to 5 were written before the test and before any change of the code; the reader of section 1 existed, since it made the table. Section 6 holds what came out.

## 1. Who uses whom today

Counted in the sources of 34a7e936: every `use` and every path that leads to another module of the crate, followed through re-exports to the module that defines the name. Outside tests there are 3043 uses, between 965 pairs of modules.
A line uses, a column is used; tests apart (the second number is that of the test code).

| uses ↓ | `error` | `mesh` | `spacetime` | `fields` | `hydro` | `initial_data` | `analysis` | `cce` | `run` |
|---|---|---|---|---|---|---|---|---|---|
| `error` | | | | | | | | | 2+0 |
| `mesh` | 12+0 | | 13+24 | | 0+1 | 0+3 | 5+1 | | |
| `spacetime` | 28+0 | 16+3 | | 5+0 | 1+4 | 2+6 | 25+16 | | 173+55 |
| `fields` | 7+0 | 3+0 | 39+18 | | | | | | 7+8 |
| `hydro` | 29+1 | 7+4 | 39+46 | | | | 1+0 | | 42+20 |
| `initial_data` | 24+1 | 3+0 | 20+50 | 4+2 | 21+27 | | 7+1 | | 34+118 |
| `analysis` | 4+1 | | 29+22 | | 1+0 | 0+18 | | 0+2 | 13+29 |
| `cce` | 4+0 | 1+0 | 6+8 | | | | 3+4 | | 19+17 |
| `run` | 250+32 | 38+8 | 105+70 | 6+0 | 128+67 | 57+11 | 59+5 | 1+0 | |

`prelude` and `convergence` use the others and nobody uses them.

**Circles.** All nine modules of the table lie in one circle. Thirteen pairs use each other directly: `run` with `error`, `spacetime`, `fields`, `hydro`, `initial_data`, `analysis` and `cce`; `spacetime` with `mesh`, `fields`, `hydro`,
`initial_data` and `analysis`; `analysis` with `hydro`. One step finer, 88 of the modules inside them form a single circle, from `spacetime::weyl` to `run::runner`; three small ones lie beside it.

The folders are therefore no layers: `spacetime` holds the equations at a point, a grid, and whole runs (`gh::run`, `sgb::run`, `cosmology::run`). The layers below place modules inside the folders one by one. No file changes its folder.

## 2. The layers, from bottom to top

A module may use its own layer and those below. A module without a line has the place of the module around it. The file `solver/tests/layers/layers.txt` is the list that holds; this table explains it.

| Layer | What belongs there | Modules |
|---|---|---|
| `base` | numbers and files without physics | `error`; `spacetime::{real, oplist}`; `analysis::sphere` (quadrature and interpolation); `cce::{complex, swsh}`; `initial_data::multigrid`; `run::output` (the output file: named series and attributes) |
| `point` | physics at one point: equations, rates, equations of state | `spacetime::{z4c, z4c_rates, weyl, card, damping, dissipation_weight, chi_floor}`, `spacetime::gh::{equations, data, stencils}`, `spacetime::sgb::{equations, linear}`, `hydro::{fluid, eos}` |
| `mesh` | boxes, transfer between them, the order of a step, outer boundaries | `mesh`, `spacetime::boundary` |
| `systems` | grids with fields, matter and fluids on them, initial data | the rest of `spacetime`, `fields`, `hydro`, `initial_data` |
| `measure` | what is read off a state | `analysis`, `cce`, `hydro::tracers`, `spacetime::sgb::{horizon, fields}`, `spacetime::cosmology::fields` |
| `run` | run file, registry, start, loop, checkpoints, observers, and the whole runs of each system | `run`; `spacetime::gh::{run, runfile}`, `spacetime::sgb::{run, runfile}`, `spacetime::cosmology::{run, piece}`, `hydro::neutrinos::piece`, `cce::{cli, observer}` |
| `front` | what only collects the others | `prelude`, `convergence` |

The review's layer of executors has no module here: cards are driven by `roemer-gpu`, the threads by loops inside the modules.

## 3. The uses that go the wrong way

45 of the 965 pairs (83 of the 3043 uses). Without them the circle of 88 falls apart: no circle crosses a layer, the largest one left is `run` with itself (38 modules).

| From | To | Pairs | What becomes of it |
|---|---|---|---|
| `error` (base) | `run::checkpoint` | 1 | **repaired:** the conversion of a checkpoint's error moves beside that error |
| `hydro::fluid_cells` (systems) | `run::state` | 1 | **repaired:** the trait `Flat` (numbers in a row in memory) moves to a module of its own in `base`; `run::state` passes it on |
| `initial_data::boson_star` (systems) | `run::registry`, its `keys` and `table`, `run::runfile::checks` | 4 | **repaired:** reading the keys and the entry in the registry move to `run::registry`; the types and their methods keep their names |
| `fields::proca::star` (systems) | the same | 4 | listed: the same move, once the branch of the equations of matter, which changes this file, is merged |
| `initial_data::fuka_hole` (systems) | `run::registry`, `keys`, `run::runfile`, `run::runner` | 4 | listed: its list of keys is a name of the module; the names must move first |
| `initial_data::fuka` (systems) | `run::registry`, `keys`, `table`, `run::runfile` | 4 | listed: the same, and it holds the run file's `LoreneSpec` |
| `initial_data::lorene` (systems) | `run::runfile`, `run::runner` | 2 | listed: `points_of` takes a run file and lays out its boxes; it belongs to `run` but its name is here |
| `mesh::{refinement, refinement_tree, step::z4c}` (mesh) | `spacetime::{z4c_grid, matter}` | 4 | listed: the boxes hold a `Z4cGrid`; the branch of the matter's step changes these files |
| `spacetime::weyl` (point) | `analysis::psi4` | 1 | listed: `weyl_eb` is a function of a point and belongs into `weyl`; the branch of the observers changes how Ψ₄ is computed |
| `spacetime::z4c_grid` (systems) | `analysis::psi4` | 1 | listed: the same; other branches change both files |
| `analysis::{fields_output, psi4}`, `hydro::tracers`, `spacetime::{cosmology, sgb}::fields` (measure) | `run` | 19 | listed: observers know the run file and the run's views of a system; the sampler of RW-9 is made to end this |

Six pairs are repaired and 39 stay on the list.

## 4. The test

`solver/tests/layers.rs`, with `layers.txt` and `exceptions.txt` beside it. It reads the sources and builds nothing else. An exception is a pair of modules with a reason. The test fails

- on a use of an upper layer that is not on the list: file, line, both modules with their layers, and what is allowed;
- on an exception that no longer occurs: the line to delete;
- when the list is longer or shorter than the number in the test, so that the list cannot grow unseen;
- on a module in the lists that does not exist, and on a new module directly under the crate without a place.

Test code is not checked: a test of a lower layer may start a whole run. Not seen: a method called on a value whose type is not named in the file.

## 5. Criteria, fixed on 27 December 2026 before the test was written and before the code was changed

| | Question | Criterion |
|---|---|---|
| L1 | Does it find what it should? | in a small crate made for this, all of these are reported with the right file and line, and nothing else: a plain `use`, a name in a nested group, a full path in a function, `super::`, a name passed on by a third module, a renamed `use`, a path through a module brought in by a `use`. Not reported: the same in a comment, in a text, in `#[cfg(test)]` code, and a use of a lower layer |
| L2 | Does it fail in the real sources? | tried by hand and undone: one wrong `use` added, one exception repaired without deleting its line, one exception added: three failures, each naming the place |
| L3 | Is the reader complete? | every `crate::` path outside comments and tests that a plain text search finds in the files is counted by the reader or explained |
| L4 | Time | the test runs in less than 1 s in cargo's ordinary test build |
| L5 | Nothing changes for users | the lists of the stable interface are the same (`inventory.py --check --rust`), nothing recorded anew; code that uses the old names compiles (`cargo check` of the workspace with tests and examples, with and without `internals`) |
| L6 | No value changes | the tests of boson stars, of the registry, checkpoints and saved state, and the golden runs with boson stars pass; nothing recorded anew. The moved functions are the same text |
| L7 | The list | 39 exceptions or fewer |

## 6. What came out

Measured on 27 December 2026.

| | Result | |
|---|---|---|
| L1 | the small crate `solver/tests/layers/example` has twelve wrong uses, at least one of each kind; all are reported at their lines and nothing else is | passed |
| L2 | each of the three trials fails and names the place. The first trial at first found nothing: see below | passed after a repair |
| L3 | a separate text search finds 3106 paths that begin with `crate::` or `super::`; the reader has all but three: one stands inside a message, two are `use` trees over several lines, which it counts at the lines of their names | passed |
| L4 | 0.70 to 0.77 s for both tests, in cargo's ordinary test build on a busy computer with 4 cores (0.1 s in a release build) | passed |
| L5 | the lists of run files, program, formats and Python are as recorded. The list of Rust names has one difference, `analysis::psi4::weyl_eb` over any number type instead of `f64`. It is older than this branch (a40ea819) and not recorded here. `cargo check` passes for the workspace with tests and examples, and for `roemer-core` without `internals` | nothing changed by this branch; the check itself reports the older difference |
| L6 | 86 tests of boson stars, registry, run files, checkpoints and saved state pass, and all 18 golden runs. No golden run has a boson star, which the criterion took for granted. In its place a run of two boson stars on two levels to t = 1 by the program before and after: 35 values in three series, none differs in a bit. The moved functions are the same text but for shortened paths | passed, with that replacement |
| L7 | 39 exceptions | passed |

**A fault of the reader, found by L2.** What followed a `#[cfg(test)] mod tests { … }` whose first line is a `use` counted as test code, so a wrong use there was missed. The small crate now has this case. The numbers of sections 1 and 3 were
corrected with the repaired reader (965 pairs instead of 954, 3043 uses instead of 3018, a circle of 88 instead of 86); the 45 wrong pairs are the same. Code under `cfg(any(test, …))` counts as ordinary code.

**After the repairs** 39 pairs (73 uses) go the wrong way. The large circle still has 88 modules: the uses on the list hold it together.
