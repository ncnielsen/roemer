# Plan for 0.10 step 1: one run loop, one checkpoint format, an extension registry, cleanup B, legacy archived, pump format 0 removed

I only read code and ran nothing. Line numbers are those on main at 92d6e9d (v0.9.0 plus logs).

## 0. What the code shows (this shapes the plan)

**The four loops:**
- Vacuum runs: `solver/src/runner.rs:1150-1553` (`run_with`). Checkpoint format NRCKPT05; it still reads 02, 03 and 04.
- One-level stars: `runner.rs:2317-2667` (`run_fluid`). Format NRCKFL01.
- Refined fluid: `solver/src/runner/refined_fluid.rs:310-836`. Format NRCKFT01.
- The pump's loop: `solver/src/simulation.rs:475-549` (`Simulation::run_until`), used from `studies/spacetime-pumping/src/phase_c.rs:493-571` and `:608+`. Its checkpoint has an f64 header, `CHECKPOINT_MAGIC = 7.0723e7+3`.
- The file you named, `studies/spacetime-pumping/src/simulation.rs`, does not exist; the pump's loop is the one in `solver/src/simulation.rs` above.
- `roemer/src/cli.rs` only dispatches files to these loops; it has no loop of its own.

**A fifth loop is on a branch.** `feat/cosmology-sigw` adds `solver/src/cosmology/run.rs` with its own checkpoint format (RMCOSMO1) and a time step that varies. The design must allow that kind of clock. `testbeds::run` is a sixth, small loop without checkpoints; leave it alone.

**0.9 already copied fixes into all three runner loops.** Each refuses to save a non-finite state, `write_checkpoint` keeps `.ckpt.prev`, `excision_radius` and `resumed_by` exist. But they are copies, and control state still lives in output attributes that are parsed back on resume: `horizon_centres`, `excision_radius`, `branch_t0` (finding 5.7). Two more gaps:
- The runner loops do not `fsync` their checkpoints.
- They do not fall back to `.prev` when the current checkpoint is unreadable. Only `Simulation` does both.

**Behaviour that differs between the loops and must be kept as a per-system policy (not unified in step 1):**
- **Excision.** One-level stars use the largest of the horizons *last found* (it can shrink), `runner.rs:2512,2622`. Refined runs use the largest *ever*, `refined_fluid.rs:700-717`. Unifying them would change the regression "star" case.
- **Per-step finiteness check.** Vacuum checks every grid value; one-level stars check grid and `u` but not `q`; refined checks grid and `u`, and its pre-checkpoint check also covers `older` and `q`.
- **Non-finite state at checkpoint time.** The runners skip the checkpoint and carry on; `Simulation` returns an error.
- **Phase timing** exists only in the vacuum loop.
- **Progress log cadence:** every 10 steps in the runners, every 50 in `Simulation`.
- `Simulation` checkpoints after step s and the runners at the start of step s+1. That is the same point in the cycle, so it is not a real difference.

**Small bug:** `runner.rs:1539-1540` adds the "regridding" time twice. It affects the timing attribute only.

**The branches:**
- Containment: tabulated-eos is inside grmhd-tables, m1 and fuka-import; leakage is inside m1; grmhd-ct is inside grmhd-tables. So the seven names are four merge chains: tabulated→leakage→m1; grmhd-ct→grmhd-tables; fuka-import; out-of-core-trees.
- All seven started about 120 commits before today's main. Since then main changed `refined_fluid.rs` by +365/−51 and `runfile.rs` by +576/−168, so every branch already conflicts.
- Each branch appends its own per-box values to NRCKFT01 at the same position: `dye/ye/temp`, `tau`, `rad/chi`, `mag`. MHD and M1 have never been combined on one branch, so their positional checkpoint data would collide. Named sections fix that.
- Today `--from` (branching) works for refined fluid runs only.

**Pump:** format 1 is parsed by translating it into format-0 lines and calling `RunSpec::parse` (`studies/spacetime-pumping/src/runfile.rs:85-128`). "Dropping the format-0 reader" therefore means refusing `key = value` *files*; `RunSpec::parse` stays as a private helper. There are 124 format-0 inputs in `runs/phase_d/*.run`. The other 109 `.run` files are copies written into result folders; they are outputs, so leave them.

**The study's prototype** (`studies/rotating-light-collapse/prototype/src/evolve.rs`) uses `refinement::Refined`, which cleanup B10 deletes.

## 1. Target module layout and types

**New `solver/src/run/`.** `runner` stays as a thin facade for one release: `run`, `run_with`, `validate`, `describe`, `build`, and deprecated `checkpoint_identities`.
- `run/mod.rs`: `pub fn run(rf: &RunFile, name: &str, out_dir: &Path, cx: &RunContext, log: &mut dyn FnMut(&str)) -> Result<Outcome, Error>`, where `RunContext { attrs, options: RunOptions, registry: &Registry, backend: Option<Arc<dyn Backend>> }`.
- `run/drive.rs`: **the** loop.
- `run/clock.rs`: `Clock { t0, dt, first, steps }` with `t(s) = t0 + s as f64 * dt`. This is bit-identical to today's `s*dt`, because `0.0 + x == x` for x ≥ 0. A `Clock::Variable` variant (time supplied by the system) is reserved for cosmology.
- `run/system.rs`:
  ```rust
  pub enum SystemKind { VacuumTree, PointStar, FluidTree, SingleGrid, Ext(&'static str) }
  pub enum Need { Nothing, All, Level(usize), Shift, Density }
  pub trait System: Send {
      fn kind(&self) -> SystemKind;
      fn sync(&mut self, need: Need) -> Result<(), Error>;          // GPU→host; no-op on the CPU
      fn step(&mut self, dt: f64) -> Result<(), StepFailure>;       // StepFailure { message, offending_box: Option<(usize,usize)> } (fixes 5.7: no box parsed from text)
      fn quick_finite(&self) -> bool;                               // each system's current per-step check, unchanged
      fn non_finite(&self) -> Option<String>;                       // everything a checkpoint holds
      fn save(&self, w: &mut CkWriter) -> Result<(), Error>;
      fn restore(&mut self, r: &CkReader, mode: Restore) -> Result<(), Error>;  // Restore::{Resume, Branch{same_step}}
      fn view(&self) -> SystemView<'_>;                             // Tree(&RefinedTree) | Star(&FluidZ4c) | FluidTree(&FluidTree) | Grid(&dyn Evolver)
      fn view_mut(&mut self) -> SystemViewMut<'_>;
      fn on_failure(&mut self, _cx: &mut FailureCx) -> Option<String> { None }  // refined: snapshot + ring
      fn policy(&self) -> Policy;                                   // excision kind, NaN-at-checkpoint, log cadence
  }
  ```
- `run/observer.rs`:
  ```rust
  pub trait Observer: Send {
      fn declare(&self, out: &mut RunOutput);
      fn needs(&self) -> Need { Need::All }
      fn is_due(&self, next: f64, t: f64, s: usize) -> bool { t + 1e-9 >= next }   // tracers: is_step(s)
      fn every_step(&mut self, _cx: &mut ObserveCx) -> Result<(), Error> { Ok(()) } // ψ4 flux accumulation
      fn observe(&mut self, cx: &mut ObserveCx) -> Result<Option<Vec<f64>>, Error>; // None: wrote itself (fields, tracers)
      fn next_after(&self, next: f64, every: f64, _cx: &ObserveCx) -> f64 { next + every } // horizon fast cadence
      fn save(&self) -> Vec<u8>; fn restore(&mut self, b: &[u8], mode: Restore) -> Result<(), Error>;
      fn carry_key(&self) -> Option<String> { None }   // carries horizon warm starts across branches by kind and centre (1.13)
  }
  ```
  `ObserverSlot { spec, series_name, next: f64, obs }` keeps today's naming rule (`kind_i` when a kind repeats) and today's `next` arithmetic exactly. `ObserveCx { view, t, s, dt, out, shared: &mut Shared }`. `Shared` is a blackboard: tracked positions, total mass, and horizons found this step (radius, centroid) for the controllers.
- `run/controller.rs`: `trait Controller { fn after_observe(&mut self, cx: &mut ControlCx); fn after_step(&mut self, cx: &mut ControlCx); fn save/restore; }`. Concrete controllers, in a fixed order: `Tracking::{Punctures, Stars}`, `Follow`, `Regrid`, `Excision{policy}`, `Resets`, `FailureRing`, `Timing`.
- `run/systems/{vacuum_tree, point_star, fluid_tree, single_grid}.rs`: each holds the processor objects plus an optional GPU stepper, and contains today's setup code from the top of each runner.
- `run/observers/*.rs`: one file per existing match arm. Kinds whose columns differ between systems get separate types: vacuum `horizon` (17 columns) vs star `horizon` (5); one-level vs refined `fluid`; `constraints` with and without a matter source.

**New `solver/src/checkpoint/`:** `mod.rs` (container, writer, reader, atomic write with `.prev` and fsync, load with `.prev` fallback), `identity.rs` (v2), `identity_v1.rs` (the frozen 0.9 `Debug` form plus today's Debug-parsing branch check, moved from `runner/branch.rs`), `legacy.rs` (readers for the old formats), `sha256.rs`, `crc32.rs`. These are written in-crate because the solver keeps its dependencies minimal.

**New `solver/src/registry/`:** see section 4.

**`solver/src/simulation.rs`** keeps its public API (`Simulation`, `Evolver`, `Observer`, `CheckpointConfig`), now built on `run::drive` through the `SingleGrid` system. That is not Breaking, and the GPU evolvers in `gpu/src/lib.rs:1619+` are unchanged.

## 2. How each loop maps onto the single loop

**What `drive` does, in today's order:**
1. Decide stop or checkpoint (`s > first`).
2. GPU sync: `All` if this is the first or last step, a checkpoint or an observer is due; otherwise the union of the per-step observers' needs (ψ4 flux → `Level(0)`).
3. If a checkpoint is due: if `non_finite()` → log and skip (or error, as `Simulation` does today: `Policy`); otherwise write it and the output, and return if stopping.
4. `every_step` for every observer.
5. The due observers in order: push the row, update `next`.
6. `after_observe` for the controllers.
7. Progress line at the policy's cadence.
8. On a synced step: `quick_finite`; on failure → `on_failure`, set `result`, write, error.
9. Write the output every 300 s.
10. `step`; on failure → `on_failure` and the same ending.
11. `after_step` for the controllers (each asks for `sync(Shift/Density)` itself).
12. At the end: `timing`, `result`, write, remove the checkpoints.

| | common | becomes a hook |
|---|---|---|
| **Vacuum** (`runner.rs:1150`) | everything above | system `VacuumTree` (`RefinedTree` + `RefinedStepper`); observers constraints, adm, horizon-vacuum (including the `CommonSearch` state), track, psi4 (`every_step` flux), waves, fields; controllers Tracking::Punctures (with the "shift has blown up" error), Follow (chains/follow), Regrid (adaptive), Timing |
| **One-level star** (`runner.rs:2317`) | same | system `PointStar` (`FluidZ4c` + `StarStepper`, cowling); observers constraints-with-source, adm, fluid, horizon-star, fields, tracers (`is_due = is_step`); controller Excision{LastFound}; the "fluid_excision" attribute note goes in `after_step` |
| **Refined fluid** (`refined_fluid.rs:310`) | same | system `FluidTree` (`FluidTree` + `RefinedFluidStepper`; `on_failure` = `failure_snapshot` with the ring); observers as above plus track and waves; horizon with `next_after` (fast cadence); controllers Excision{Largest} (radius **and** centre in a checkpoint section, no longer parsed from attributes), Resets (covered and strong-field counters), FailureRing (switched on by the first horizon), Tracking::Stars (centre of mass), Follow |
| **Simulation** (`simulation.rs:480`) | same | system `SingleGrid` (wraps `Box<dyn Evolver>`: `sync` = `before_observe(step, sample_step)`; spheres registered and ψ4 sampled before the observers); the old `Observer`s wrapped as observers due every step; `meta` and `config` go into the identity's free-text part; progress cadence 50 |

**Branching** (`--from`) becomes loop-level, so vacuum trees and one-level stars get it too. That covers S6 of the study's plan. The refined-specific rules (ghost cells, cowling) become part of the identity's *state* text, so plain equality decides them.

## 3. One checkpoint format

**File:** `<out>/checkpoints/<name>.ckpt`, previous kept as `.ckpt.prev`, written as `.ckpt.tmp` → fsync → rename. On load, a corrupt current file (CRC or length) falls back to `.prev` with a log line.

**Binary layout:**
```
"ROEMERCK" | u32 container_version=1 | u64 len + header (UTF-8 TOML) | sections… | "END." | u32 crc32(all)
section = u16 name_len, name | u32 version | u8 kind (0 = f64 state array, 1 = bytes) | u64 len | payload | u32 crc32
```

**Header (TOML):**
- `checkpoint_format = 1`, `system = "fluid_tree"` (or `vacuum_tree`, `point_star`, `single_grid`, `ext:<name>`).
- `[writer]`: version, git_commit, time_utc.
- `[identity]`:
  - `version = 2`.
  - `state = """…"""`: canonical text of `[grid]`, `[initial_data]`, formulation, cowling, fluid ghost cells, which physics pieces are present.
  - `numerics = """…"""`: dissipation, courant, t_end, `[fluid]` numerics, gauge parameters, each piece's numerics.
  - `observers = ["…", …]`.
  - Device excluded (A3).
  - Text is written by explicit functions per section, not `Debug` (B2).
- `[inputs]`: for every external file (LORENE values, EOS table, FUKA): `{ path, bytes, sha256 }`, plus LORENE's Γ and K (finding 1.14).
- `[clock]`: step, steps, and `t0`, `dt`, `t` as hex of the f64 bits.
- `[lineage]`: `started_by`, `resumed_by = [{version, git, at, t}]`, `branched_from = {path, sha256, t, step, identity_state}`.
- `[sections]`: the list of names and versions.

**Sections:**
- `system.*`: `tree.layout`, `tree.fields`, `tree.older`, `fluid.u`, `fluid.q`, later `fluid.ye`, `leakage.tau`, `m1.rad`, `mhd.mag`, …
- `observer/<i>/<kind>`, `controller/<name>`.
- `output`: the `RunOutput` bytes.
- Unknown sections are refused unless the header marks them optional.

**Rules:**
- **Finite before saving:** `System::non_finite()`, plus a generic scan of every kind-0 section. Observer sections are not scanned, because NaN rows and warm starts are legitimate there.
- **Resume** needs state, numerics and observers all equal (today's behaviour).
- **Branch** needs state equal; observers carry over by `carry_key`, and the excision and tracking controllers always carry (1.13).
- A changed input hash refuses resume and branch, naming the file (1.14).
- `resumed_by` is still also written to the output attribute.

**Migration (`checkpoint/legacy.rs`):**
- Readers for NRCKPT02–05, NRCKFL01, NRCKFT01 and Simulation v3 turn the old file into the in-memory `Checkpoint`.
- Identity v1 is compared with `identity_v1::forms(rf)`. Those are today's `checkpoint_identities` strings, frozen as hand-written printers, so later type changes (B6, B8) cannot alter them.
- The old attributes `horizon_centres`, `excision_radius` and `branch_t0` are lifted into controller sections and the clock.
- On the first resume from an old file, a copy is kept as `<name>.ckpt.v09`, so a rollback to 0.9 stays possible: 0.9 cannot read the new format.
- v1 is accepted for the 0.10 series and removed in 0.11 (Breaking, as B2 says).

## 4. The extension registry

```rust
pub struct KeySpec { pub name: &'static str, pub ty: KeyType, pub doc: &'static str }   // KeyType moved from runfile.rs:571
pub struct InitialDataEntry { pub kind: &'static str, pub keys: &'static [KeySpec], pub systems: &'static [SystemKind],
                              pub build: fn(&PieceArgs) -> Result<Box<dyn InitialData>, Error> }
pub struct ObserverEntry    { pub kind: &'static str, pub keys: &'static [KeySpec], pub systems: &'static [SystemKind],
                              pub requires: Option<&'static str>, pub build: fn(&ObserveSpec, &BuildCx) -> Result<Box<dyn Observer>, Error> }
pub struct SectionEntry     { pub table: &'static str, pub keys: &'static [KeySpec], pub systems: &'static [SystemKind],
                              pub build: fn(&PieceArgs) -> Result<Box<dyn Physics>, Error> }   // a top-level table: matter, sources
pub trait InitialData: Send + Sync {
    fn identity(&self) -> String; fn inputs(&self) -> Vec<InputFile> { vec![] }
    fn matter(&self) -> Option<Arc<dyn Matter>> { None }   // the layout makes every box with these fields
    fn positions(&self) -> Vec<[f64; 3]>; fn check(&self, rf: &RunFile) -> Result<(), Error>; fn describe(&self) -> String;
    fn fill_tree(&self, t: &mut RefinedTree, cx: &FillCx) -> Result<(), Error>;
    fn fluid(&self) -> Option<&dyn FluidData> { None }
}
pub trait Physics: Send + Sync {
    fn identity(&self) -> PieceIdentity /* { state, numerics } */; fn describe(&self, rf: &RunFile) -> String;
    fn memory_doubles_per_point(&self) -> f64;
    fn setup(&self, sys: &mut dyn System, log: &mut dyn FnMut(&str)) -> Result<Option<String>, Error>; // returns an output note
    fn save(&self, sys: &dyn System, w: &mut CkWriter) -> Result<(), Error>;
    fn restore(&self, sys: &mut dyn System, r: &CkReader) -> Result<(), Error>;
    fn fields(&self) -> &'static [&'static str] { &[] }   // extra names for the `fields` observer
}
impl Registry {
    pub fn builtin() -> &'static Registry;   // OnceLock; every built-in kind registers here
    pub fn with(exts: &[&dyn Extension]) -> Result<Registry, Error>;   // a duplicate name is an error naming both owners (5.12)
    pub fn initial_data(&mut self, e: InitialDataEntry) -> Result<(), Error>;
    pub fn observer(&mut self, e: ObserverEntry) -> Result<(), Error>;
    pub fn section(&mut self, e: SectionEntry) -> Result<(), Error>;
}
```

**How the rest of the code uses it:**
- `runfile::parse_with(text, &Registry)`; `parse(text)` uses `Registry::builtin()`.
- `check_observer` and `OBSERVER_KEYS` (`runfile.rs:628-678`) become lookups in the registry.
- An unknown kind or table gets the registered list and a nearest-name suggestion (5.5: `kind = "puncture"`).
- Built-in kinds are thin entries that call today's code. The `InitialDataSpec` enum stays as their parsed form in step 1, and `Other` dispatches to the registry.
- `Extension` (`solver/src/extension.rs`) gains `fn register(&self, _r: &mut Registry) {}`. Claiming whole files stays, because the pump uses it.
- `roemer extensions` lists each extension's pieces. Two extensions claiming one file is an error.

**Compiled in, ready for a C interface (D21):**
- Entries are plain data plus function pointers and `&'static str`.
- The traits are object-safe with no generic methods.
- State crosses the boundary only as checkpoint byte sections and f64 slices.
- So an `extern "C"` vtable shim (`roemer_ext_v1`) can wrap the entries in 1.0 without changing them.

**The branch moved to it as the test: feat/leakage**, chosen over M1:
- **What it exercises:** a top-level `[neutrinos]` table, setup (`enable_leakage` with the initial sweeps), a per-box checkpoint section (`leakage.tau`), an observer (`neutrinos`), describe, the memory estimate and an output note. That is every kind of piece except initial data, which the in-repo test extension covers.
- **Why not M1:** it is a superset of leakage (`NeutrinoSpec` enum, radiation fields in the `fields` observer, sphere radii), so it is the right *second* user. It shows the interface generalises without a redesign.
- **The port:** `neutrinos.rs` and the GPU's `leakage.rs/.cu` stay as they are. The branch's hunks in `runfile.rs` (+197), `runner.rs` (+19) and `refined_fluid.rs` (+57) are rewritten as `solver/src/neutrinos/piece.rs`, registered from `registry/builtin.rs`. Then `runner.rs`, `run/` and `runfile.rs` get **zero** leakage lines.
- **Limit, stated honestly:** the operator-split source call stays inside `FluidTree::step` and the GPU fluid-tree stepper. A real source plug-in (CPU and GPU halves) is a 1.0 item with the C interface.
- **Order:** prove the port bit for bit against the branch tip first (section 7, test 9), then fix 4.1 as its own commit.
- Leakage contains tabulated-eos, so this port is the **first merge**: tabulated-eos goes in as core EOS work, then leakage on the registry. Step 1 itself already proves the registry with an in-repo test extension (`roemer/tests/registry_extension.rs`) that adds a toy initial-data kind and an observer to an ordinary format-2 file.
- **The study (plan §4):** the light pulse registers as `InitialData` (with `matter() = Maxwell`), the light budget as an observer. S1, the GPU tree carrying matter fields, stays study work.

## 5. Cleanup B, legacy, the pump

**In step 1, because the loop or registry needs them or the branches barely touch them:**
- **B1:** archive `legacy/` (detail below).
- **B2:** identity v2, above.
- **B3:** one `Backend` trait in place of the three fn-pointer fields of `RunOptions` (`runner.rs:725-748`):
  ```rust
  trait Backend { fn star(&self, &FluidZ4c, &RunFile) -> …; fn tree(&self, &RefinedTree, &RunFile) -> …; fn fluid_tree(&self, &FluidTree, &RunFile) -> …; }
  ```
  Passing `&RunFile` lets out-of-core's `GpuMemory` fit without another signature change. `RunOptions` becomes `#[non_exhaustive]` with a builder; `gpu` exports `GpuBackend`; the duplicate factories go. Breaking.
- **B5:** `numerical_relativity::Error` for the new `run/`, `checkpoint/` and `registry/` modules, plus `StepFailure`. Converting all 122 functions comes later.
- **B10:** remove the dead code. Before that, pin the prototype's dependency to crates.io `=0.9.0` so V1 keeps building.
- **C4:** rename `run_format_2` → `run_file`, with a deprecated alias.
- **B4:** the GPU crate's public surface, right after B3.

**Recommended to wait until after the merges (owner to confirm; the approved plan has all of B in step 1):**
- **B6** (`Formulation`, `Gauge`), **B7** (`FluidOptions`), **B8** (format 3), **B9** (module groups), **B11** (Python).
- Every branch edits exactly these: `runfile.rs` +96 to +259 lines each, the `FluidTree::with_atmosphere` argument lists, `fields_output`.
- Doing them first turns six ports into six rewrites. With the registry in place, B8 later becomes mostly key renames done as registry aliases with automatic 2→3 upgrade. About 3–4 days, after step 2.

**Legacy (B1):**
1. `git subtree split -P legacy -b archive/legacy`, push it, tag it `legacy-final`.
2. `git rm -r legacy`; remove it from `Cargo.toml` members and the nightly comment.
3. Update the docs that mention it.
4. tensor-core is used by nothing but legacy, yet it is published at every release. Owner decision: archive it too and stop publishing it, or keep publishing it as a standalone crate.

**Pump format 0:**
1. Run `roemer convert` on `studies/spacetime-pumping/runs/phase_d/*.run`; the existing test `every_run_file_converts_losslessly` already asserts equal `to_text()`.
2. `git rm` the 124 `.run` inputs and keep the `.toml` files.
3. `claims()` and `parse_any` accept format 1 only; `RunSpec::parse` becomes `pub(crate)`.
4. Update `tests/extension.rs::every_repository_run_file_checks`.
5. New runs write their run-file copy as `<name>.toml`.
6. Note it in `runs/phase_d/CANCELLED.md`; the queue scripts already refuse to start.
7. Breaking: anyone outside with format-0 files converts with roemer 0.9.
8. The pump's checkpoint identity is `Debug` of `PhaseCConfig`, so it is unaffected.

## 6. Commit order (every commit green: CPU suite, the golden tests, emulated GPU suite)

**Phase 0, the safety net**
- **P0.1:** golden corpus and digests recorded on the baseline (section 7: tests 1, 3 and 4). Includes fixture checkpoints written by v0.9.0 code: vacuum NRCKPT05, star NRCKFL01, refined NRCKFT01 with tracers, horizon and excision, a branch, and Simulation v3.
- **P0.2:** pump format 0 → 1 (independent warm-up).
- **P0.3** (optional, any day): GitHub checks (5.8).

**Phase 1, the checkpoint module (no loop changes yet)**
- **C1.1:** container, CRC32, SHA-256, atomic write with `.prev` and fsync, `.prev` fallback. Unit tests and FIPS test vectors.
- **C1.2:** `identity_v1.rs` (move `checkpoint_identities` and the `branch.rs` parser) with the golden-strings test; `identity.rs` v2.
- **C1.3:** `legacy.rs`, readers tested on the fixtures.

**Phase 2, the loop, one system per commit**
- **C2.1:** `run/` skeleton (`drive`, `Clock`, traits) and `SingleGrid`; `Simulation` reimplemented on it. It writes the new format and reads v3. Pump golden and `preparing_ahead_gives_the_same_bytes` pass.
- **C2.2:** `VacuumTree` with its observers and controllers; `run_with`'s vacuum branch calls it. 21 runner tests, `gpu/src/refine.rs` tests, NRCKPT fixtures.
- **C2.3:** `PointStar`, Excision{LastFound}. Star tests, `gpu/src/fluid.rs` tests, the shortened regression star case, NRCKFL01 fixture.
- **C2.4:** `FluidTree` with Excision{Largest}, Resets, FailureRing, Tracking::Stars, the failure hook, branching on identity v2 (v1 through the frozen parser), and 1.13 and 1.14. Refined tests (8, plus the 2 ignored ones run), `gpu/src/fluid_tree/tests.rs` (16), NRCKFT01 fixture, branch tests.
- **C2.5:** delete the old loop bodies (`runner.rs` from 2667 lines to a facade); `--from` for every system, with new tests.
- **C2.6:** B3 `Backend` (GPU tests edited mechanically).

**Phase 3, the registry**
- **C3.1:** `registry/` with `KeyType`, built-in observer entries and `parse_with`.
- **C3.2:** initial-data entries; `Other` goes to the registry; suggestions for misspelt kinds.
- **C3.3:** section entries, `Extension::register`, `roemer extensions`, duplicate and claim errors, `roemer/tests/registry_extension.rs`.

**Phase 4, cleanup**
- **C4.1:** B1, legacy archived.
- **C4.2:** B5 for the run layer.
- **C4.3:** B10 (with the prototype pin).
- **C4.4:** B4.
- **C4.5:** guide (`run-files.md` on checkpoints and branching, `extensions.md` on the registry, `library.md`), CHANGELOG with Breaking marks.

**Then on the RTX 4090:** the GPU suite (52) and the integration test (17 values), without recording.

**Step 2 begins with the port:** tabulated-eos → leakage on the registry → the 4.1 fix.

## 7. Tests that prove nothing changed

1. **Golden corpus** (`solver/tests/golden_runs.rs`, emulated GPU twin in `gpu/tests/golden_gpu.rs`). About 15 short runs: Brill–Lindquist; chains with a common horizon; adaptive; BSSN; spectral and XCTS black holes; one-level TOV collapse with horizon and excision (the regression star file at `t_end` 2); TOV with tracers and fields; refined tov, stars and collapse; a branch with another Courant factor; a GPU failure snapshot; a tiny pump nonlinear plus linear run. The digest covers every series' bits and the attributes except timing, time, version and commit. It is recorded once at the baseline and compared after every commit.
2. **Stop and resume equals a straight run** for every system, including resume across devices (emulated).
3. **Old-checkpoint fixtures:** resume each and compare bit for bit with the straight run's digest.
4. **`identity_v1(parse(f))`** equals the stored 0.9 string for every run file under `benchmarks/runs` and `studies/*/runs`.
5. **All existing tests:** runner 21, refined 8 (plus 2 ignored), branch 3, simulation 2, GPU refine 4, fluid 5, fluid_tree 16, roemer, pump extension 4, Python 6.
6. **`roemer cluster compare DIR DIR`** on short-`t_end` copies of every repository run file, v0.9.0 binary against the candidate.
7. **On the RTX 4090:** integration test 17/17, GPU suite 52/52. PhaseTimes of the star and head-on cases within a few percent of 0.9, so the loop adds no downloads.
8. **The running benchmark:** `roemer cluster verify NAME 30 --from-checkpoint` with a 0.10 twin started from Study 4's live checkpoint, compared value by value.
9. **For each branch port:** before porting, record digests of the branch's own test run files at the branch tip. After porting, they must match (the GF and GR tests included); intended fixes such as 4.1 come after.

## 8. Can old checkpoints of the running benchmark resume?

**Yes, with one condition and one caveat.**

- **Condition:** build `identity_v1` and the fixtures from the release that writes those checkpoints. 0.9.1 comes before 0.10 and may add `[fluid]` keys while fixing the mass count, so the golden data should be recorded on main *after* 0.9.1 merges, or re-recorded when it does.
- **Caveat:** after the first 0.10 checkpoint the old one is kept only as `.ckpt.v09`, because 0.9 cannot read the new format.
- **What the resumed run inherits:** refined checkpoints from before 0.9 lack `excision_radius` and resume as they did under 0.9 (from the last radius found). Resume is bit for bit with the old code otherwise, since the numerics are unchanged.
- **The pump's two paused checkpoints:** resumable through the Simulation v3 reader. The study is cancelled, but the reader is about 40 lines.

## 9. Risks

- **Hidden ordering or float dependencies:** `next` arithmetic, observer push order, horizon warm starts, tracer restore, the `fresh` and sync rules. The golden corpus must include GPU-emulated paths, failure paths, tracers on the GPU and branches; anything not in it is unguarded.
- **Identity v1 drift for run files outside the corpus.** The failure mode is safe: resume is refused with "resume with roemer 0.9.x", never a wrong result.
- **Performance:** dynamic dispatch is negligible. Extra GPU downloads are the real risk, hence the timing check in test 7.
- **A parse-time registry (OnceLock):** Python and the cluster see built-ins only. That is acceptable and documented.
- **Doing all of B before the merges:** largest schedule risk (section 5).
- **Leakage port boundary:** if the registry API cannot express what M1 needs later (radiation prolongation, fields providers), it gets a second revision during step 2. Planning M1 as the second user is meant to catch that early.

## 10. Estimates (working days, Claude pace as in 0.8 and 0.9)

| Part | Days |
|---|---|
| P0 golden corpus, fixtures, identity strings | 0.5 |
| P0.2 pump conversion | 0.25 |
| C1 checkpoint container, identity v2/v1, legacy readers | 1.0 |
| C2.1 loop and SingleGrid (Simulation) | 0.75 |
| C2.2 VacuumTree | 1.0 |
| C2.3 PointStar | 0.5 |
| C2.4 FluidTree, generalised branching, 1.13, 1.14 | 1.25 |
| C2.5–C2.6 cleanup, Backend (B3) | 0.75 |
| C3 registry with test extension | 1.5 |
| C4 legacy, B5 (run layer), B10, B4, docs | 1.75 |
| 4090 verification (wall clock, mostly waiting) | 0.5 |
| **Step 1 total** | **about 9.5–10.5** |
| Leakage port and 4.1 fix (start of step 2) | 1.0–1.5 |
| B6, B7, B8, B9, B11 if deferred | 3–4 |

## 11. Branch conflicts and merging afterwards

Most to least conflict with the change:
1. **m1:** runfile +259, runner +44, refined +115, `fields_output`, two checkpoint additions.
2. **grmhd-tables:** +247/+41/+138 plus the tables-and-MHD merge.
3. **fuka-import:** +239/+33/+55; changes the types of `lorene_of`/`stars_of` throughout the refined runner and `run_fluid`.
4. **leakage:** +197/+19/+57.
5. **grmhd-ct:** +96/+28/+95.
6. **out-of-core-trees:** small, but it changes the stepper-factory signatures, so it collides with B3. B3's signature is designed so it fits.
7. **tabulated-eos:** smallest in the runner (+7/+17); its weight is in the fluid core, which step 1 does not touch.

**Procedure: port, don't merge.**
1. Record the branch-tip digests.
2. Rebase the physics files as they are (`eos/`, `neutrinos.rs`, `m1.rs`, `mhd/`, `fuka.rs`, the GPU kernels).
3. Re-express the runner and runfile hunks as registry entries and system hooks: checkpoint data as named sections, observers as entries.
4. Prove the branch-tip digests.
5. Then make the review fixes.

**Order:**
1. tabulated-eos (core EOS).
2. leakage (the registry test; fix 4.1).
3. m1 (4.3, 4.4).
4. grmhd-ct, then grmhd-tables (4.2: one shared safeguard path).
5. fuka-import (an initial-data entry, or the `Lorene` variant extended).
6. out-of-core-trees, any time after B3.

MHD and M1 together, which the frontier study needs, has never existed on any branch. Named sections remove the checkpoint collision, but a combined test is required after both are in.

Not among the six, for 0.11: boson-stars (initial data, matter and observer, the vacuum path's second registry user) and cosmology-sigw (its fifth loop becomes a system with the variable clock).

## 12. For the owner to decide

- Whether B6–B9 and B11 wait until after the merges (recommended) or stay in step 1 as approved.
- tensor-core: archive it, or keep publishing it.
- Whether 0.10 keeps the two different excision behaviours (one-level vs refined) or unifies them as an intended change, which would mean re-recording the regression star reference.

### Critical Files for Implementation
- /home/ncn/git/tensor/solver/src/runner.rs
- /home/ncn/git/tensor/solver/src/runner/refined_fluid.rs
- /home/ncn/git/tensor/solver/src/simulation.rs
- /home/ncn/git/tensor/solver/src/runfile.rs
- /home/ncn/git/tensor/solver/src/runner/branch.rs
- /home/ncn/git/tensor/solver/src/extension.rs
- /home/ncn/git/tensor/roemer/src/cli.rs
- /home/ncn/git/tensor/studies/spacetime-pumping/src/runfile.rs