# Interface review, 16 Dec 2026 (on release-0.9-rc da50411)

Read-only review by a helper, for the cleanup the user asked for (breaking changes allowed until 1.0).
Status: **decided by the user 16 Dec 00:53**: A1–A6 before 0.9 (after the roemer rename lands on the release candidate); group B at the start of 0.10 in the order given, after the six 0.10 branches are merged; `legacy` moved out of the repository to an archive (B1); the pump's 124 format-0 run files converted once and the format-0 reader removed (C3).

| # | What | Size | When |
|---|---|---|---|
| A1 | The unreleased 0.9 fluid keys (`fluid_*`, `atm_*` in [evolution], star `eos`/`gamma_th`) into a `[fluid]` table + `[fluid.atmosphere]`; `fluid_excision_lapse` (0.7) kept as an alias | M | before 0.9 |
| A2 | Reject unknown/mistyped `[[observe]]` keys (today they silently fall back to defaults) | S | before 0.9 |
| A3 | `device` out of the checkpoint identity (GPU checkpoint not resumable on CPU and vice versa; Python replaces the device) | S | before 0.9 |
| A4 | Compile the guide's 14 Rust examples as doctests (no CI today) | S | before 0.9 |
| A5 | Stale crate docs (solver lib.rs "does not do yet: black holes…", gpu "CUDA backend", history), old repository URLs | S | before 0.9 |
| A6 | Remove 17 MB of wheels committed in python/dist*; ignore dist*/ | S | before 0.9 |
| B1 | `legacy` out of the workspace (nightly+Enzyme, unpublished); decide tensor-core's role (nothing depends on it but legacy) | S | 0.10 start |
| B2 | Checkpoint identity v2: explicit, versioned, not `Debug` (accept v1 for one release) | M | 0.10, before B6/B8/B9 |
| B3 | One `Backend` trait instead of fn-pointer fields in RunOptions; RunOptions builder, `#[non_exhaustive]`; drop duplicate stepper factories | M | 0.10 |
| B4 | GPU crate: ~100 pub items, ~15 used; cudarc types leak (semver); evolver names (`GpuZ4c` should mirror `CpuZ4c`) | M | 0.10 |
| B5 | One `numerical_relativity::Error` enum instead of `Result<_, String>` (59 solver + 63 GPU fns); Python maps variants to exceptions | L | 0.10 |
| B6 | Z4cParams: `Formulation` (rename from `Scheme`), damping, one `Gauge` type instead of 5 booleans and 4 parallel gauge types | M | 0.10 |
| B7 | One `FluidOptions` instead of new/with_scheme/with_atmosphere ladders (up to 9 positional args); GammaLaw into `eos` | M | 0.10 |
| B8 | Run-file format 3 with automatic 2→3 upgrade: [gauge] scheme/kappa → [evolution] formulation/damping; one initial-gauge key; `rho_atm` into [fluid.atmosphere]; [grid.adaptive], [grid.chains]; `velocity` (tov) → `radial_velocity`; one puncture table name; a [device] table outside the identity | L | 0.10 |
| B9 | Module groups (hydro, mesh, initial_data, analysis, run…), a prelude, fix name clashes (Criterion, Sample, Shift, ScalarField); deprecated re-exports for one release | L | 0.10, last |
| B10 | Dead code: refinement::Refined + GpuRefined + chain_stepper + nested_cubes; unused pub fns | S | 0.10 |
| B11 | Python: path + `text=` in check/run, waves() takes Results, FileNotFoundError, typed exceptions, structured check() | S–M | 0.10 |
| C1 | Two run frameworks (Simulation/Evolver vs runner/Stepper): decide the library API | L | later |
| C2 | `#![warn(missing_docs)]` after the surface shrinks | M | later |
| C3 | Pump: convert 124 format-0 files; drop the format-0 reader | S | later (user) |
| C4 | nr-run lib `run_format_2` → `run_file` (with the roemer rename) | S | with the rename |

Merge order for 0.10: tabulated-eos, then grmhd-tables, leakage, fuka-import; out-of-core-trees and branch-from-checkpoint independent; then B1 → B2 → B3/B4 → B5/B6/B7 → B8 → B9. The full report (file:line evidence) is in the session transcript of 16 Dec 2026, 00:50.
