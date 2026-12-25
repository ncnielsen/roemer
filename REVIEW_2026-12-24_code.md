# Review of the code, 24 December 2026: architecture, design and module structure of the future main

Written by Claude Fable 5.2 for the Author, and for the AI that will work from it (Opus 5.6).
Two companion files of the same day: `REVIEW_2026-12-24_website.md` and `REVIEW_2026-12-24_science.md`.
Yesterday's review, `REVIEW_2026-12-23.md`, stays valid. This file refers to its IDs (CODE-n, BUG-n) and does not repeat them.

## 0. To Opus 5.6: read this first

1. **Nothing in this file is approved. Do not implement any recommendation without asking the Author first.** Ask per ID (C-1, C-2, …). An ID the Author has not accepted by name is rejected. Silence is a rejection. An accepted ID covers that ID only, not its neighbours.
2. The review was made read-only. The only file it created is this one. No program was built, no test was run, no run was made. Every statement about behaviour comes from reading the source.
3. **Re-check the evidence before you act.** The review was made on a scratch merge of the branches under development (§1), not on `main`. Line numbers refer to that merge and will have moved. Each finding carries a mark:
   - **[checked]**: I read the code at the place named.
   - **[reported]**: a reader agent reported it with a place; I did not re-read every place. Treat as a lead, not as a fact.
   - **[inferred]**: a conclusion from structure, not read line by line.
4. The standing rules of the project come before anything here: results on the card equal the processor's bit for bit; recorded results and golden digests do not change; performance does not get worse; nothing is published, rented or deployed without the Author. For every recommendation this file says whether it **moves code** (same floating-point operations in the same order) or **changes results**, and what it does to performance. Where it says "measure", measure before and after on the same computer and show the numbers to the Author.
5. Where a recommendation touches a decision of the register (`context_ai_assisted_development/08_documentation/distribution_plan.md` §1) it says "touches Dnn". The Author changes the decision first; you do not work around it.
6. The judge of this review is the Author's: **simplicity, but never at the cost of performance.** If a simplification here turns out to cost speed, it is withdrawn; say so and stop.
7. Report as you go: what you re-checked, what you found different from this file, what you did.

## 1. What was reviewed: the future main

Other agents are working on several branches that will be merged into `main`. To review what `main` will be, I merged them in a scratch copy (outside the repository; nothing was pushed). Starting point `integration/interface-0.15` (343f1149), then in this order: `main` (a38b7d2b, release 0.14.0), `integration/0.15` (91f88044), `feat/multi-gpu-all` (ecd975d9), `feat/published-ricci-0.15` (67cb50e6), `feat/dissipation-weight-0.15` (0805cad9), `diag/magnetised-star-0.14` (37c43538), `research/moving-excision-shells` (38b35967), `diag/star-drift-0.14` (b13aebdf), `feat/algebraic-constraints-0.15` (8be88f42). Conflicts were resolved towards the tree already merged; they are recorded as findings (C-1), not as solved.

Size of that tree: `solver/src` 82,482 lines (run 19,814; hydro 19,325; spacetime 17,582; initial_data 8,200; analysis 5,904; cce 5,136; fields 2,855; mesh 2,534); `gpu/src` 41,987 lines, of which `gpu/src/multi/` (new, several cards) about 15,000; 7,868 lines of kernels in `.cu` files; `roemer/src` 1,264; `cluster` 1,308; `python` 526.

Limits of this review, stated plainly:
- The run layer, the run file, the registry, the checkpoint identity, the program's front door and the merge itself I read myself (Part A).
- The interior of the physics modules, the card crate and the kernels were read by eight reader agents. They were cut off once by a usage limit and then asked to report from what they had read. Their findings are in Part B, marked [reported], each with what the reader did not get to. I re-read six of their most consequential claims in the source; those are marked [checked].
- **Not reviewed by anyone:** the importers of initial data (`lorene.rs`, `fuka.rs`), the one-dimensional stars (TOV, boson star, Proca star), the fields as matter (`solver/src/fields/**`), most of the constraint solver `xcts.rs`, the bodies of most kernel files, most of `cluster/`, the Python package, and all test modules except where cited.
- Nothing was compiled and nothing was measured. The scratch merge is known not to compile at the places listed in C-1. **Every statement about speed in this file is read from the code and is a lead, not a result.**

## 2. Purpose, and whether the code implements it

The purpose, as the repository states it: one program that evolves spacetimes and matter in numerical relativity from one run file, on the processor or on a graphics card with the same result bit for bit, with checkpoints that resume exactly, observers that write the quantities of physics, and a registry through which new physics is added without touching the loop.

How far the code implements it [checked unless marked]:

| Part of the purpose | State in the future main |
|---|---|
| One loop for every system | Done. `run::drive::drive` is one function over the trait `System`, with an order of eleven steps written at its head (drive.rs:1–31). Seven systems implement the trait. |
| One run file, one front door | Five of seven systems. Generalized harmonic and scalar Gauss-Bonnet runs have their own parsers and their own path through the program (C-7). |
| The same result on card and processor | Done for the evolved state as far as I read. Three diagnostics on the processor sum in parallel in an order that depends on thread scheduling (C-12), and one stop condition is checked at steps that depend on the device and on wall-clock time (C-13). |
| Exact resume, one checkpoint container | Done, with a compatibility layer for 0.9 that decision D65 already ends at format 4 (C-10). Three systems cannot branch from another run's checkpoint (C-2). |
| New physics without touching the loop | Partly. Extensions enter through the registry. The built-in physics does not: each option of the built-in formulation is written in nine to thirteen files (C-8), and the built-in observers are `match` arms per system (C-6). |
| A stable interface for users of the library | In documentation only. The feature `internals` hides items from the documentation; in every build that includes the card crate or the program it is switched on (C-11). |
| Several cards, two computers | Present on `feat/multi-gpu-all` as another backend behind the same traits, which is the right place (Part B, multi-card). |

The gap between purpose and the failed physics checks is the subject of the science review, not of this file.

## 3. Index of recommendations

| ID | In one line | Kind | Performance |
|---|---|---|---|
| C-1 | The merge has conflicts git does not show; build every crate after each merge | merge | none |
| C-2 | One function for start, resume and branch, in place of six copies | moves code | none |
| C-3 | One kernel system for generalized harmonic and Gauss-Bonnet | moves code (verify) | none |
| C-4 | Static dispatch and reused buffers in that system's processor path | same operations | gain, measure |
| C-5 | Split `run/runner.rs` by subject | moves code | none |
| C-6 | Built-in observers as entries, one per quantity, not arms per system | moves code; checkpoint state | none |
| C-7 | One front door: every system through the registry | moves code | none |
| C-8 | One description of each option; a typed, named flag word for the kernels | moves code | none |
| C-9 | One table of run-file keys and one set of TOML helpers | moves code | none |
| C-10 | The exact list of what format 4 deletes (D65) | deletes code | none |
| C-11 | Make the stable interface real or make it cheap | interface | none |
| C-12 | Parallel sums on the processor (four places): fix the order | changes last bits of four diagnostics | none |
| C-13 | The damping stop at steps that do not depend on device or clock | changes when a failing run stops | none to small |
| C-14 | Three moves that give the core crate layers | moves code | none |
| C-15 | The silent clamp of an observer's level (BUG-1): what is left | error in place of clamp | none |
| C-16 | Decide the kind of run once; read the input files once | moves code | small gain at start |
| C-17 | One way to be initial data | moves code | none |
| C-18 | Vacuum on a card: one driver, the block driver, once real cards have run it | other path, same arithmetic | gain (plan's measurement) |
| C-19 | Count the fall-backs on several cards too | integers only | one small kernel |
| C-20 | Small things written two to four times in `multi` | moves code | none |
| C-21 | One model of a card's memory, one margin | no hot path | none |
| C-22 | Structure of `multi`: the choice of path outside a module "in development" | moves code | none |
| C-23 | Allocations and serial passes in every processor step | same operations | gain, measure |
| C-24 | One Runge-Kutta driver for ten copies | moves code | none |
| C-25 | Work repeated at every point (inverse twice, cosmology) | same values | gain, measure |
| C-26 | One helper for the centred difference and the 3×3 inverse | moves code | none |
| C-27 | Star trees on the card: move boxes on the card | new path, same operations | **gain, measure first** |
| C-28 | One recursion skeleton for twelve drivers | moves code | none |
| C-29 | One plan type for transfers between levels | moves code (keep each rounding) | none |
| C-30 | One lattice box type | moves code | none |
| C-31 | Copies and buffers nobody reads; allocation per step on the card | same operations | card memory and copies saved |
| C-32 | `Fluid3d`: refuse the table, each face once, split the file | defect + same values | gain on that path |
| C-33 | Shared functions for magnetised and plain fluid | moves code | none |
| C-34 | Kept buffers and generics in the fluid's right-hand side | same operations | gain on the processor |
| C-35 | One thermodynamic state per side of a face | same values | **possibly large, measure first** |
| C-36 | Narrow transfers for the one-card tree | copies only | gain |
| C-37 | One sphere sampler; no whole-box field per step for the waves | same values | **gain in every run with waves** |
| C-38 | Check launch arguments under emulation; `kernel_set!` | tests and names | none |
| C-39 | Keep two writings; newer seams for the older kernels; one equality table | generated text | none |
| C-40 | Horizon finder: one sampler, dense cache, no allocation per node | same values | gain at observations |
| C-41 | The command line of the wave extraction out of the core | moves code | none |
| C-42 | One meaning of "equal" in the tests | tests only | none |
| C-43 | The extension interface and the code only one study uses | moves code; interface | none |

C-1 to C-17 are from my own reading (Part A); C-18 to C-43 are the readers' (Part B), to be verified before use. Proposed order is in §7.

---

# Part A. Findings from my own reading

## C-1. The merge has conflicts that git does not show [checked by reading, not compiled]

For the agent that integrates the branches. These are places where two branches each compile alone and the merge does not, without any textual conflict.

(a) `research/moving-excision/src/gh_shell.rs:14–15, :366` uses `numerical_relativity::spacetime::gh::…`. On the interface branch `spacetime::gh` is public only with the feature `internals` (`spacetime/mod.rs` gates `algebraic, chi_floor, damping, testbeds, boundary, cosmology, gh, linear, sgb`). `research/moving-excision/Cargo.toml` depends on the core without that feature. After both branches are merged, `cargo build -p moving-excision` fails. The repair is one line in that `Cargo.toml`.

(b) The interface branch moved the device settings from `[evolution]` to `rf.device` (`DeviceSpec { kind, cards, memory }`, `is_gpu()`). Code added on other branches still uses the old names: `gpu/src/multi/room.rs:26, :128` (`rf.evolution.cards`; a new file on `feat/multi-gpu-all`, so git reports nothing), `solver/src/run/runner.rs:713` (`rf.evolution.gpu_memory.ram_expansion`) and `:1278` (`rf.evolution.device == "gpu"`).

(c) Textual conflicts met in the scratch merge, so that they are expected: `feat/multi-gpu-all` against the interface branch in `gpu/src/multi/measure.rs`, `gpu/src/multi/run.rs` (three), `roemer/src/cli.rs` (two), `solver/src/run/runner.rs` (two); `feat/published-ricci-0.15` in `roemer/src/cli.rs`, `solver/examples/ten_checks_diagnosis.rs`, `spacetime/cosmology/run.rs`; `diag/magnetised-star-0.14` in `gpu/src/mhd.cu`, `solver/src/hydro/fluid_tree.rs`; `feat/dissipation-weight-0.15` against `feat/published-ricci-0.15` in **17 code files** (the cause is C-8).

Recommendation: after each merge into the integration branch, run `cargo check --workspace --all-targets`, and once more for the core alone without default features, before any test. Today no job builds the configuration in which the `internals` gate is real (C-11), so (a) is found only by a person building that crate.

Kind: merge hygiene. Performance: none. Touches no decision.

## C-2. Six copies of start, resume and branch [checked]

Extends CODE-3, which counted three. The same forty-five to fifty lines stand in:

- `solver/src/run/systems/vacuum_tree.rs` (`run`, :664–756)
- `solver/src/run/systems/point_star.rs` (:457–521)
- `solver/src/run/systems/fluid_tree.rs` (:940–1083)
- `solver/src/spacetime/cosmology/run.rs` (:638 to the end)
- `solver/src/spacetime/gh/run.rs`
- `solver/src/spacetime/sgb/run.rs`

Each one: makes the directories and the checkpoint path, forms `Identity::of`, the attributes and `note_vectors`, calls `resume::started`, then `match (own, &opts.branch_from)` with `resume::branch` or `resume::open`, `check_system`, `check_resume`, `restore_all`, `note_resume`, then `make_gpu`, fills `DriveSpec { CkSpec { … } }` and calls `drive::launch`. The three newest copies (cosmology, generalized harmonic, Gauss-Bonnet) lack the branch from another run (`--from`), not by decision but because the copy was made before it existed.

Recommendation: one function, generic over the system, that owns this sequence; each system supplies two things only: how to build itself fresh, and how to restore itself from an opened checkpoint. The three systems without `--from` get it without new code.

Kind: moves code. The attributes written to a checkpoint and their order must stay byte-equal; the existing resume tests and golden digests show it. Performance: none (start-up only). Depends on nothing; makes C-3 and C-7 smaller.

## C-3. Generalized harmonic and Gauss-Bonnet are one system written twice [checked]

`GhSystem` (`spacetime/gh/run.rs`) and `SgbSystem` (`spacetime/sgb/run.rs`) have the same fields and the same `impl System`, except for one line: `tree.step(dt, &params, eps)` against `tree.step_kernel_with(dt, &kernel, eps, &|_, _| {})`. Each has its own `Constraints` and `HorizonObs` observers, its own device trait (`GhDevice`, `SgbDevice`, both returning a `GhStepper`), its own run-file parser (`gh/runfile.rs` 385 lines, `sgb/runfile.rs` 187 lines). Both take the run-file text as their identity and announce themselves as `SystemKind::Ext("gh" / "sgb")` with `SystemView::Ext(&dyn Any)`.

Recommendation: one system over `GhTree` and a `PointKernel`; generalized harmonic is the instance whose kernel is the Einstein right-hand side. One `Constraints`, one `HorizonObs`, one device trait. Both formulations stay experimental at 1.0 (D65), so this is the cheapest place in the code to remove a copy.

Kind: moves code, on one condition to verify first: that `GhTree::step` and `GhTree::step_kernel_with` with the Einstein kernel perform the same operations in the same order. If `step` is a separate hand-written path, keep it as the fast path of the one system and do not route it through the kernel trait. Performance: none if that condition is respected. Touches D65 only in that both remain experimental.

## C-4. Dynamic dispatch and allocation per step in that processor path [checked]

`spacetime/gh/grid.rs`:
- `rhs_kernel(&self, kernel: &dyn PointKernel, eps_ko)` calls `kernel.rhs` through a virtual call at every grid point (:456–478).
- `GhKernel::derivs` copies a `PointDerivs` into a `GhDerivs` at every point (:42–59, :72–74).
- `step_kernel_with` (:566–582) clones `y0`, and every `rhs_kernel` allocates `vec![0.0; data.len()]`: five allocations of the whole grid per Runge-Kutta step.

Recommendation: make the functions generic over `K: PointKernel` so that the call is inlined, and keep the work arrays in the tree. The floating-point operations and their order per point do not change.

Kind: same operations; the compiler may inline differently, which does not change IEEE results as long as no fast-math option is in use (the project uses none, to my reading). Performance: a gain is likely but small against the cost of the right-hand side; **measure** on the generalized harmonic single-hole run before proposing it to the Author. This is the one place in Part A where simplicity and speed point the same way.

## C-5. `run/runner.rs` holds eight subjects in 2,064 lines [checked]

Extends CODE-13. In one file: observer helpers (`key_f64`, `key_usize`, `waves_row`), the tree layout (`layout_in`, `build_in`), `fill_initial` (:268, a match of about a hundred lines over `InitialDataSpec`), helpers for the constraint solver, `validate_in` (:494), the memory estimates (`memory_estimate_gb_in`, `fluid_buffers`, `gpu_memory_line`, with a card of 24 GiB written as the constant `CARD_BYTES`), `describe_in` (:808), `RunOptions` (:971), the device traits `Backend` (:1047), `StarStepper` (:1087), `RefinedStepper` (:1103), `RefinedFluidStepper` (:1162, about twenty methods), the dispatch `run_with` (:1262), and tests from :1307.

Recommendation: one file per subject under `run/`: `backend.rs` (the four device traits: they are the contract between the two crates and deserve to be found), `memory.rs`, `describe.rs`, `validate.rs`, `initial.rs`, and `runner.rs` left with `RunOptions` and `run_with`. The public paths stay as re-exports.

Kind: moves code. Performance: none. Note: this is the file in which every feature branch conflicts (C-1c); do it when no feature branch is open, or it will cost more in merges than it saves.

The constant of 24 GiB: the memory line printed before a run assumes one size of card. With several cards of different sizes (the multi-card branch has its own planner) one of the two is wrong for some user. See Part B, multi-card, finding on seven memory models.

## C-6. The built-in observers are `match` arms per system [checked]

Extends CODE-4. The inventory in the future main:
- 7 implementations of `System`: `CosmoSystem`, `GhSystem`, `SgbSystem`, `VacuumTree`, `SingleGrid`, `PointStar`, `FluidTreeSystem`.
- Observers: `VacObserver` (vacuum_tree.rs:389), `StarObserver` (point_star.rs:161), `FluidTreeObserver` (fluid_tree.rs:436), each a `match` on the kind string (14 arms in vacuum_tree.rs, 14 in fluid_tree.rs, 7 in point_star.rs) with its state encoded by hand as `Vec<f64>`; plus separate `Constraints`, `HorizonObs` and `Fields` structs in `gh/run.rs`, `sgb/run.rs`, `sgb/fields.rs`, `cosmology/run.rs`, `cosmology/fields.rs`.
- 13 controllers; `TrackStars` exists twice (star_tracking.rs:84 for the vacuum tree, fluid_tree.rs:857 for the fluid tree).

The registry already has the right shape for this: an `ObserverEntry` is plain data and a function, and an observer receives a `SystemView` (Tree, Star, FluidTree, Grid, Ext, Cosmology). Extensions use it. The built-in observers do not.

Recommendation: one built-in entry per quantity (constraints, horizon, waves, fields, masses, …), written once against `SystemView`, registered like an extension's. `TrackStars` once, generic over the two trees. The three `match`-observers then disappear.

Kind: moves code, with one hard edge: the state of an observer is stored in checkpoints, and three `SlotLayout`s exist only to read 0.9's formats. Do this **with or after** format 4 (C-10, D65), when those layouts go; before that the byte layout of every observer's state would have to be reproduced. Performance: none; observers run at observation steps only. The order in which observers run and write must not change (recorded outputs).

## C-7. Four front doors [checked]

Extends CODE-2. `roemer/src/cli.rs` `main_with` (:459) sorts its arguments into three lists by sniffing each file: `is_gh`, `is_sgb`, `is_run_file`, or an extension's `claims` (:600–657). Consequences that a user meets:

- Generalized harmonic and Gauss-Bonnet files run first, whatever their place on the command line (:762–770).
- Those files bypass `skip_reason`, `--rerun`, `--from`, the registry, `describe`, the memory estimate and `--data`.
- `run_gh` (:188) and `run_sgb` (:199) write `("format", "3")` by hand.
- Format-3 files go through `run_file_with` (:169) to `runner::run_with`, which decides cosmology, then star (refined fluid or point star), then vacuum tree; `Registry::system_of` (registry/mod.rs:706) makes the same decision a second time.

Recommendation: every system is a registered entry that states which run files are its own; the program asks the registry once and runs the files in the order given. Generalized harmonic and Gauss-Bonnet become two entries (or one, after C-3), and their parsers read their tables through the same helpers as the rest (C-9). `run_with` calls `Registry::system_of` in place of repeating it.

Kind: moves code. Run files of those two systems keep their text; only the path through the program changes. Performance: none. Touches D65 only in that the two stay experimental. Visible change for a user: files run in the order given, and `--rerun`, `--from`, `describe` begin to work for the two systems; say so in the changelog.

## C-8. The cost of one option [checked]

Each recent option of the built-in formulation is written, outside tests, in this many Rust files across two crates, plus the kernel:

| Option | Rust files | Kernel |
|---|---|---|
| `ricci_gamma` (D80) | 9: `spacetime/z4c.rs`, `run/runner.rs:882`, `run/runfile.rs:1853, :1906`, `run/runfile/no_effect.rs:49`, `run/registry/builtin.rs:53`, `run/checkpoint/identity.rs:530`, `run/checkpoint/identity_v1.rs:231`, `gpu/src/lib.rs`, `gpu/src/refine_tree.rs` | `z4c.cu:378, :474` |
| `impose_algebraic_constraints` (D67) | 13 | yes |
| `divide_by_lapse` (D73) | 13 | yes |
| `ko_shift_weight` | 10 | yes |

The merge shows the cost directly: two branches that each add one option conflict in 17 code files (C-1c).

The kernel receives these options as one untyped integer whose parameter is still named `harmonic`. Rust packs it in `gauge_flags` (`gpu/src/lib.rs:299–315`) as `harmonic + 2*scheme + 8*divide_by_lapse + 32*ricci`; the kernel unpacks it in `z4c.cu:377–380` as `(harmonic >> 3) & 1`, `(harmonic >> 5) & 1`, `(harmonic >> 1) & 3`, `harmonic &= 1`. Both sides are written by hand, and nothing checks that they agree except the bit-for-bit tests of each option.

Recommendation, in two steps of different size:

1. Small and safe: one Rust type for the flag word with named constants, and the same constants written into a header that the kernels include (generated at build time from the Rust constants, as CODE-6 proposed for the physical constants). Rename the parameter. The bit layout stays as it is, so the compiled kernels compute the same.
2. Larger: one table of options (name, type, default, the section of the run file, whether it enters the identity and under which name, the flag bit, the line for `describe`, the condition under which it has no effect). The parser's list of allowed keys, the registry's `KeySpec`, the identity text, the no-effect check and `describe` read that table. A new option is then one row plus its physics.

Kind: moves code. Step 2 must print the identity text byte-equal to today's, including the rule "printed only when given"; the every-key test and the identity tests show it. Performance: none; the flags are read once per kernel launch. Do step 2 together with C-9 and after C-10, because the compatibility layer is what makes each option cost two identity writers.

## C-9. Run-file keys are described in many places, and no place is the source [checked]

The same keys are listed in: the parser's lists (`check_keys(g, "grid", &[…])` at runfile.rs:1520; `FLUID_KEYS` :1175; `MHD_KEYS` :1300; the evolution list :1853); `OBSERVER_KEYS` (runfile.rs:1034, with types), **duplicated** as `BUILTIN_OBSERVER_KEYS` (registry/builtin.rs:167, whose comment says "those of OBSERVER_KEYS, with their documentation"); the `KeySpec` lists of `builtin.rs` for grid, gauge, evolution, device, checkpoint, fluid, punctures, TOV, stars, XCTS, LORENE (documented as serving only `roemer extensions`, the suggestions for misspelt names and the observers' key checks: "the parser checks the built-in tables … itself"); the identity text, twice (identity.rs, identity_v1.rs); the deny-list of `no_effect.rs`; `describe_in`; the header comment of `runfile.rs`; the guide; and, for flags, the kernels.

Two signs that this has outgrown its form:
- The test `runfile/every_key.rs` recovers the list of known keys **by provoking unknown-key errors and parsing the text of the error** ("allowed: …").
- `parse_table` is one function from runfile.rs:1481 to about :2113.

There are also at least three sets of the same small TOML helpers: `runfile.rs` (`table`, `check_keys`, `num`, `int`, `text`, `vec3`), `registry::check_keys` over `KeySpec`, `gh/runfile.rs` (`table`, `check_keys`, `num`, `vec3`, `text`, `boolean`); and further single copies in `cosmology/run.rs` (`num`), `hydro/neutrinos/piece.rs` (`int`, `num`), `cce/observer.rs` (`number`), the research observers (`num`, `vec3`), `ObserveSpec::number/integer`, and the runner's `key_f64/key_usize`.

Recommendation: the `KeySpec` tables of `builtin.rs` become the one source. The parser checks keys against them (it already does so for observers and extensions); `OBSERVER_KEYS` goes; the every-key test iterates the table; one module of TOML helpers serves all parsers, the two of C-3 included; `parse_table` is split by section.

Kind: moves code. The wording of error messages may change; tests that compare messages need a look. Performance: none.

## C-10. What format 4 deletes: the exact list [checked]

Extends CODE-11. Decision D65 already says: run-file format 4 in 0.16 with "no support for older run files: … the old readers go", and 1.0 reads checkpoints of 0.16 and later. No new decision is needed, only the list, so that the deletion is one change and nothing is left behind:

- Files: `run/runfile/upgrade.rs` (461 lines, format 2 to 3), `run/checkpoint/identity_v1.rs` (522 lines; it reproduces the `Debug` text of 0.9), `run/checkpoint/legacy.rs` (471 lines, four formats from before the container).
- The hand-written `Debug` implementations that exist because they *are* identity v1: `GridSpec`, `EosSpec`, `XctsStarSpec`, `LoreneSpec`, `InitialDataSpec`, `EvolutionSpec`, `RunFile`, `Z4cParams`, `Damping`. After the deletion they can be derived.
- Fields and functions that carry 0.9's behaviour: `failed_recovery_given`, `prolongation_given`, `unused_eta`, `atmosphere_0_9()`, `prolongation_0_9()`, `gauge_flags` in the identity (v2 prints the gauge "as the booleans of 0.9"), `resume::as_started`, `v09_path`, and two of the three `SlotLayout`s.
- The pattern "printed only when given, so that identities of runs without it are unchanged", used for `dissipation_shift_weight`, `impose_algebraic_constraints`, `ricci_gamma`, `divide_by_lapse`, `prolongation`, `rho_floor`, `temperature_power`, `common_points`. With a new identity version every key can be printed always, which removes a class of mistakes (an option that changes results but not the identity).
- The remaining silent clamp of C-15 for format-2 files.

About 1,450 lines of files, plus the scattered fields. Kind: deletes code; changes which old files are read, as D65 decided. Performance: none.

A consequence worth the Author's attention: every option added **before** 0.16 pays for the compatibility layer (two identity writers, one "only when given" rule). Three such options are on branches now. If more are planned, doing format 4 first makes each of them cheaper. That is a question of order for the Author (D65, D70, D71), not a recommendation to reorder.

## C-11. The stable interface is real in one build only [checked]

The mechanism (D65): a macro `internals!` in `solver/src/lib.rs` makes a module `pub` with the feature `internals` and `pub(crate)` without it (7 uses); 329 places in the core and 20 in the card crate carry `#[cfg_attr(not(feature = "internals"), doc(hidden))]`, and the items stay `pub`; the core has, crate-wide, `#![cfg_attr(not(feature = "internals"), allow(dead_code, unused_imports, rustdoc::private_intra_doc_links))]`.

Who switches the feature on: `gpu/Cargo.toml` unconditionally; the default feature `cli` of `roemer`; the Python crate; the two research crates that build against the core's inside. Cargo unifies features across a build. So the core is compiled without `internals` only for someone who depends on `numerical-relativity` alone, or on `roemer` with `default-features = false`. Everywhere else every item is public, and the 329 attributes only hide documentation.

What this means:
- For most users the "stable interface" is a statement in the documentation, not something the compiler holds them to. That may be exactly what the Author wants; then it should be said so in the guide, in one sentence.
- The crate-wide `allow(dead_code, unused_imports)` in the build without the feature switches off the compiler's report of dead code in exactly the build that defines the stable interface.
- No job builds that configuration (C-1a slipped through for this reason).

Recommendation, cheapest first:
1. Add one job: `cargo check -p numerical-relativity --no-default-features` and the same for `roemer`. This alone would have caught C-1a.
2. Gate whole modules with `internals!` where a module is internal as a whole, and remove the item-level attributes inside them; keep item-level attributes only in modules that are partly stable. I expect the count to fall from 329 to a few dozen; verify by doing it for one module first.
3. Replace the crate-wide `allow` by allows on the modules that need them.

Kind: interface and build only; no arithmetic. Performance: none. Touches D65 (it defines the mechanism); the Author decides whether the boundary is meant to be enforced or documented.

## C-12. Parallel sums on the processor whose order depends on scheduling [checked]

Yesterday's review listed as sound, marked [reported]: "no parallel floating-point sum (the one parallel reduction is a maximum)". That is **not so**. Three places sum floating-point numbers with rayon's `reduce`, whose tree of additions depends on how work is stolen between threads, so that two runs with more than one thread can differ in the last bits:

- `solver/src/spacetime/z4c_grid.rs:1312`, `killing_defect_storage` (it also allocates a `Vec<f64>` per grid point at :1310).
- `solver/src/spacetime/linear.rs:645`, `rms`, behind `divergence_l2`.
- `solver/src/fields/maxwell.rs:261`, `em_constraints_where`.
- A fourth, found by a reader: the field energy in `solver/src/spacetime/linear.rs`, which ends in `.sum()` on a parallel iterator at about :713 [tail checked].

Also a `.sum()` on a parallel iterator in `research/moving-excision/src/gh_shell.rs:907`. The parallel reductions that take a maximum are exact and fine.

None of the three is in the evolved state; all are diagnostics, and all are used by research crates whose results are quoted with many digits. A reader who repeats a run and finds the last digits of a published norm different has found a true defect of reproducibility, small as it is.

Recommendation: sum in a fixed order at the same cost: compute the terms in parallel per plane (or per fixed chunk), collect the partial sums in index order, add them sequentially. Remove the allocation per point at z4c_grid.rs:1310 in the same change.

Kind: **changes the last bits** of three diagnostics once, and makes them fixed afterwards. Any recorded value of those diagnostics that is compared to all digits needs a new record; ask the Author which records exist before changing. Performance: none (the same work; one allocation per point less in the first). Worth a clippy-style check in CI afterwards: a search for `reduce(||` and `.sum()` on parallel iterators with a short allow-list.

## C-13. The damping stop is checked at steps that depend on the device and on the clock [checked by reading]

The loop has grown two hooks for particular physics: `System::damping_load` and `System::chi_floor` (and `before_checkpoint`); `drive.rs` imports `spacetime::chi_floor::{FloorRecord, CHI_FLOOR_ATTR}`.

The stop for too strong damping is evaluated when the state is "fresh" (drive.rs:173–180, :295–298), and `fresh = !sys.on_device() || s == first || ck_due || observed`, where `ck_due` depends on wall-clock time (`last_ck.elapsed() > 60*minutes`). So on the processor the stop is checked at every step; on the card only at observed steps, the first step, and steps where a checkpoint happens to be due by the clock. A run that stops for this reason can therefore stop at a different step on the card than on the processor, and at different steps in two runs on the same card. The χ-floor code beside it avoids exactly this and says so ("never at a time that depends on the computer's speed").

This is a failure path only: a run that does not trip the stop is unaffected, and the evolved state is equal bit for bit until the stop. But "stopped at t = …" is a recorded result of a failed run, and D73 made this warning a documented feature.

Recommendation: check the stop at steps fixed by the step count alone (for example at every observed step and at every N-th step, the same on both devices), never because a checkpoint is due by the clock. `DampingLoad::of` (damping.rs:93) scans the largest lapse; on the processor its cost per step is negligible, on the card it needs one small reduction or a read-back at those steps.

Kind: changes the step at which a failing run stops on the processor (later than today, at the next check) or on the card (earlier). Touches D73. Performance: none on the processor; on the card one reduction at the chosen cadence: **measure**, and choose the cadence so that the cost is not visible.

A smaller point of design: if a third such hook arrives, the three (damping, χ floor, the non-finite check) are one concept, a guard that looks at the state at defined steps and may stop the run with a reason that the checkpoint records. Two instances do not justify the abstraction; three would.

## C-14. The core crate has no layers; three moves would give it some [checked]

References to other modules of the core, outside tests (counts of `crate::<module>` uses): `run` uses hydro 176, spacetime 82, initial_data 56, analysis 50, mesh 26, fields 12, as expected for the top layer. But also, backwards: **spacetime → run 69** (in `cosmology/{convergence,fields,piece,run}.rs`, `gh/{run,runfile}.rs`, `sgb/{fields,run,runfile}.rs`), initial_data → run 26 (boson_star, fuka, lorene, xcts), analysis → run 13 (fields_output, psi4, waveforms use `run::output::{RunOutput, Series}`), hydro → run 12, fields → run 6, cce → run 4; and mesh → analysis (`analysis::sphere::interpolate`, `axis_stencil`); `initial_data::lorene::points_of` uses `run::runner::layout`.

These are three different things, with three different answers:

1. **The output container lives under `run`.** `run::output::{RunOutput, Series}` is used by analysis, hydro and cce. Move it to a module of its own beside `run` (re-export the old path). Then analysis no longer depends on the run layer.
2. **Numerical utilities live in `analysis`.** Interpolation on a sphere and the axis stencil are used by the mesh. Move them to `mesh` or to a small `numerics` module.
3. **Registry adapters live inside the physics modules** (`piece.rs`, `run.rs`, `runfile.rs` of cosmology, gh, sgb; the initial-data kinds). This one is a choice, not a defect: either "each physics module brings its own adapter, in a file named `piece.rs`, and nothing else in it may use `run`", or the adapters move under `run/systems/`. I would take the first, because it is how extensions outside the crate must work anyway, and write the rule down where a new contributor finds it.

Kind: moves code. Performance: none. After these moves a simple check (a script that greps for `crate::run` outside `piece.rs` in the physics modules) keeps the layers.

## C-15. The silent clamp of an observer's level: what is left of BUG-1 [checked]

In format 3 an observer's `level` outside 1..=levels is now refused when the file is read (`runfile/no_effect.rs:100–105`: "level = {l}: the grid has levels 1 to {}"). That closes BUG-1 for run files. The clamps themselves remain (runner.rs:577; vacuum_tree.rs:312, :413) and still act for format-2 files and for run files built in code (the library and Python routes).

Recommendation: turn the three clamps into the same error. Format-2 files disappear with C-10.

Kind: a refused run in place of a silently changed one, for input that was already wrong. Performance: none.

## C-16. The kind of run is decided many times; input files are read several times [checked]

Counts of calls outside tests in the future main: `is_cosmological(` 21, `refined_fluid_run(` 18, `is_star()` 26, `physics_of(` 10, `matter_of(` 8, `initial_data_of(` 7, `Tov::solve_eos(` 10. `LoreneData::read(` is called at four places in run code (runner.rs:348, :356, :912; identity.rs:237), so a run from imported data reads and parses the file up to four times: for validation, for the description, for the identity, for the fill.

Recommendation: resolve a run file once into one value (which system, which physics and matter, the initial data loaded, the layout), and pass that value to validation, description, memory estimate, identity and the run. This is the same object that C-7 needs for the front door.

Kind: moves code. Performance: a small gain at start for imported data; none during the run.

## C-17. Two ways to be initial data [checked]

`InitialDataSpec` has the variants Flat, Punctures, Tov, Xcts, Stars, Lorene and `Other { kind, table }`. Boson star, Proca star, FUKA import and every extension go through `Other`, with FUKA singled out by `is_fuka()` and `imported()`. `fill_initial` (runner.rs:268) is a match of about a hundred lines over the built-in variants. The registry's `InitialDataEntry` already carries what `Other` needs.

Recommendation: all initial data through `InitialDataEntry`; the built-in six become entries like the others; `fill_initial` becomes a call through the entry. The enum can stay as the parsed form of the built-in tables if the identity text needs it until format 4.

Kind: moves code. The identity text of the built-in kinds must stay byte-equal until C-10. Performance: none (start-up).

---

# Part B. Findings of the reader agents, by area [reported]

Each area was read by a separate agent in the same scratch tree. What follows is my summary of each report; the places are the reader's and were not all re-read by me. Where I re-checked a claim it is marked [checked]. Treat every item as a lead to verify.

## B-1. Several cards and two computers (`gpu/src/multi/`, about 15,000 lines) [reported]

Abbreviations in this section: M = `gpu/src/multi`, G = `gpu/src`, S = `solver/src/run`.

**C-18. Each physics has three Rust drivers of a step over one arithmetic.** The kernel arithmetic is shared by compile-time defines (G/z4c.cu:655–657; M/block.cu:22–24, :43–45; G/fluid_cells.cu:35–36); the sequencing, allocation, downloads and moves are written again per driver. For vacuum there are four drivers on the card: G/refine_tree.rs:335, G/refine_tree/parts.rs:12, M/tree.rs:590, M/parts.rs:55; the last, a timed copy, already differs from M/tree.rs:600–612, so the timings are taken from a copy and not from the code that runs. The choice between drivers is made in M/run.rs:41, :51, :62 by `first_card_only()`. For vacuum, blocks on one card are already a production path, and the reader quotes the plan's measurement (plan_multi_gpu.md:508–525): 27 to 34 % quicker and 2.4 GB against about 6 GB. What still needs the one-card tree: one periodic grid, with or without a matter field (refused in M/tree.rs:282–284 and S/cards.rs:176–177), and for stars the expansion into main memory (S/cards.rs:169–173), which is wired box by box into G/fluid_tree.rs while blocks step a whole level at once. `GpuRefinedTree` is promised interface (G/lib.rs:27–29, :93).
Recommendation: when real cards have run all three physics in blocks, make the block driver the only vacuum driver and keep the one-card tree for the two cases above, or lift those two cases; time the code that runs, not a copy. Kind: changes which path runs, the same arithmetic. Performance: a gain for vacuum by the plan's own measurement; stars and cosmology not measured. Not before measurements on real cards.

**C-19. The fall-back count is unfinished on several cards, and it is the one place where a checkpoint from several cards differs.** S/runner.rs:1204–1208 defaults to "not counted"; M/star/stepper.rs:36–76 does not override; the block program leaves out `fluid_fallen.cu` (M/star.rs:1450–1464; M/star/launch.rs:358–382). The core carries the exception (S/systems/fluid_tree.rs:48, :110, :119, :256–259, :323). On one card the count is integers per parent cell (G/fluid_fallen.cu). The reader's argument: even cuts put the eight children in one block, so the owners' counts can be added on the processor without any question of order. Kind: integers only, no state touched. Performance: one small kernel per ghost fill, as on one card. The reader's confidence is medium (did not check that `code` in own cells beside a halo equals one card's).

**C-20. Inside `multi`: one transport, three engines, and small things written two to four times.** Written once and sound: `cuts`, `layout`, `route` (`Post`, `Mail`, `Parcel`), `here`, `Card`, `stage::end_step`. Written several times: the Runge-Kutta table (M/tree.rs:597, M/parts.rs:63, M/periodic.rs:286, G/refine_tree/parts.rs:19); `Band` (M/tree.rs:46, M/star.rs:129) and its launch (M/tree.rs:1016, M/star/launch.rs:335); the history check (M/tree.rs:442, M/star.rs:1484); `block_state` (M/tree.rs:1044, M/periodic.rs:420). The star's launches are written again in M/star/launch.rs from G/fluid_tree.rs:1611–1727.
Recommendation: move the band, the history check, the own-point copy and the Runge-Kutta table to one place. The expressions (`0.5 * dt`, `dt / 6.0`) must stay exactly as written. The reader advises **against** one generic engine before real cards have run all three; I agree.

**C-21. Seven models of a card's memory, two margins, three structs of the same flags.** Models: M/memory.rs:76, :89; M/periodic.rs:133; M/star/memory.rs:42; M/room.rs:41, :55 (G/cosmology.rs:327 repeats the latter); S/residency.rs:80, :109; G/fluid.rs:238. Margins: 0.97 of free memory (M/planner.rs:14) against free less 1 GB (S/residency.rs:307). Constants copied across the two crates (S/residency.rs:50–56 and G/fluid_tree.rs:67–73) with no test found that ties them. Every allocation in `multi` passes M/mod.rs:122–140.
Recommendation: one list of a block's arrays that both counts and allocates, so that the estimate cannot disagree with the allocation; one margin. Kind: no hot path. One margin changes which runs are accepted and which boxes stay on the card: the Author's choice. Together with the 24 GiB constant of C-5.

**C-22. Structure of `multi`.** The choice between one card and several, and the one-card memory formulas, live in `multi` (M/run.rs, M/room.rs), which G/lib.rs:38 calls "in development": a production decision inside a module marked as unfinished. Cycles between modules: layout↔model (M/layout.rs:7, :141, :145), stage↔tree (M/stage.rs:5), measure↔tree (M/measure.rs:13); helpers of all engines sit in M/tree.rs:220, :1016, :1037. Two types named `Traffic` (M/memory.rs:10, M/model.rs:14). `LeftOut` has 47 variants and appears on 146 lines in 9 files, passed through signatures (M/route.rs:249, :285, :364); the reader proposes to keep the controls and hold the value once in `Mail`.

Determinism, as the reader found it: "one owner" per point is structural (`Cuts::owner`, M/layout.rs:233) and all copy lists follow from it; sums are re-established on the processor by global index; even cuts are essential; cuts along x and y only, because the row sums along z are formed on the card. After a failed step the blocks hold other values than one card would (M/star.rs:998–1000); only the reported failure is equal.

Sound, to leave alone: kernel arithmetic shared by defines; `Route`/`Post`/`Mail` as the one transport and `Here<T>`, which makes two computers the same `BlockedTree` (M/pair.rs:423–435); the wire format (version, two CRC-32C, raw bits, kernel hash at the greeting, errors that end both sides, no reconnection; M/link.rs:6, :24, :174–208); no new device trait (default methods on `RefinedStepper` and two on `Backend`); the planner that "decides speed only".

Not read by this reader: about 1,500 of the 2,462 lines of G/fluid_tree.rs; the tests; bounds checks when orders from the other computer are decoded; behaviour on AMD cards; anything measured.

## B-2. Spacetime on the processor (`solver/src/spacetime/**`) [reported]

The reader confirms C-8 from the commits themselves: the commit of the published Ricci term touches 14 files, the two of the dissipation weight 35, all 14 are among the 35, and 29 hunks start at the same line. **Both branches had to repair the same line of the kernel, `harmonic >> 3` into `(harmonic >> 3) & 1`**: a mistake that the hand-packed flag word invites and a named constant would not allow. Cosmology rebuilds the formulation's parameters by hand (`cosmology.rs:104`, `cosmology/run.rs`) instead of taking the run file's, which is why one option was not forwarded there in the merge.

**C-23. Allocations and serial passes in every step.** `z4c_grid.rs:1364–1378`: five allocations of the size of the state per step, and all update passes serial; :778 allocates in every right-hand side. `cosmology.rs:201–231` the same, plus a serial lapse loop (:192–195) and five vectors per stage (`cosmology/fluid.rs:312, :324, :339`). `gh/grid.rs:531–557`: the radiative boundary is serial over all points. The band fill (`gh/tree.rs:181–210`, and the same code for Z4c in `mesh/refinement.rs:104–134`) is serial, runs at each of the four stages, and recomputes the interpolation weights for every field and parent state, up to 72 times per band point with 24 fields. Kind: element-wise, same operations. Performance: a gain on the processor, not measured; the card path is not affected.

**C-24. Ten copies of the Runge-Kutta step.** `z4c_grid.rs:1364`, `linear.rs:363`, `testbeds.rs:394`, `gh/grid.rs:566`, `cosmology.rs:201`, `cosmology/background.rs:56`, `cosmology/second_order.rs:95`, `hyperboloidal.rs:116`, `mesh/refinement.rs:156`, `mesh/refinement_tree.rs:323` (the last two the same body). They differ in hooks only: what runs after a stage, at the end of a step, and the stage time. One generic driver that takes closures and work buffers serves all and removes the allocations of C-23. Kind: moves code if each keeps its expressions (`0.5 * dt`, `dt / 6.0`) as written; the reader's confidence that all ten have the same expression is medium. **Not safe**, and not proposed: putting Z4c or the linear system on the generalized harmonic grid's differences; the two write the same derivative as different expressions (`gh/stencils.rs:22–32` against `z4c_grid.rs:718`).

**C-25. Work repeated or thrown away at every point.** The inverse of the conformal metric is computed twice per point (`z4c.rs:678` and :204 [checked that both calls exist]; the kernel does the same at `z4c.cu:84, :398`; the kernel reader estimates about 1 %). Cosmology, per point and stage: the metric's inverse and determinant three times and the recovery of primitives twice (`cosmology/fluid.rs:89, :120, :224, :318`); derivatives of χ, γ̃, α, β a second time (:346–350); derivatives of the fluid's fields computed (`z4c_grid.rs:839–843`) for a right-hand side that writes zeros. Generalized harmonic mixed derivatives: index arithmetic 120 times per point where 12 suffice (`gh/grid.rs:420–433`). The periodic wrap by `rem_euclid` at every stencil tap, written in five files. Kind: reuse of a value computed from the same input is exact; the kernel and the Rust must change together. **Not safe:** merging Z4c's two computations of the Christoffel symbols (`z4c.rs:692` against :217, :225), which associate differently. Performance: gains; measure each.

**C-26. Small numerics written many times.** The centred first difference appears with the identical expression at ten places (`z4c.rs:153`; `z4c_grid.rs:326, :647, :718, :1012, :1351`; `linear.rs:223`; `cosmology/fluid.rs:349`; `second_order.rs:59`; …) among about 40 written-out stencils in 11 files; the symmetric 3×3 inverse has seven copies with identical text (`spacetime/z4c.rs:75`, `spacetime/adm_far.rs:16`, `spacetime/matter.rs:190`, `initial_data/boson_star.rs:366`, `fields/proca.rs:91`, `fields/superradiance.rs:56`, `fields/complex_scalar.rs:98`). One inlined helper each is safe and free. `boundary.rs:85`, `hyperboloidal.rs:60` and `gh/stencils.rs:22` are other expressions and must stay as they are.

Also from this reader: `spacetime/hyperboloidal.rs` is a public module that nothing calls; `testbeds.rs` has its own Runge-Kutta step and run loop for one command of the program; production Gauss-Bonnet takes its lapse from the superradiance module (`sgb/fields.rs:31–33`). BUG-2's rounding is still at `gh/run.rs:411`, `sgb/run.rs:252`, `vacuum_tree.rs:714`; BUG-3 is confirmed. A fourth parallel sum for C-12: the field energy in `linear.rs` ends in `.sum()` on a parallel iterator (about :713) [tail checked]. `Arc<dyn Matter>` costs two virtual calls per point and stage, small beside the point function: leave.

Not read by this reader: the test modules; the card crate.

## B-3. Mesh refinement and the hierarchies of boxes [reported]

**C-27. Star trees on the card move their boxes through the processor.** The default `follow` of the fluid stepper downloads everything, follows on the processor, and uploads everything (`run/runner.rs:1180–1188` [checked]); neither card stepper overrides it (`gpu/src/fluid_tree.rs:2400`, `gpu/src/multi/star/stepper.rs:36`). The processor move clones every box's fluid twice (`hydro/fluid_tree.rs:1227`, then :1461 or :1467). Vacuum trees already have the better form: the processor makes a plan (`mesh/refinement_tree.rs:461, :490`) and the card executes it (`gpu/src/refine_tree.rs:226–241`, `gpu/src/multi/moves.rs`). Recommendation: the same plan for star trees: the processor decides, the card shifts the kept cells and prolongs the gained ones with the kernels that exist. Kind: the same operations by design, but a new path on the card that needs its own equality test. Performance: removes a round trip of the whole state at every move; for binaries the reader estimates the cost of a move at about one coarse step (unsure). **Measure how often boxes move in the merger run before deciding.** This is the largest performance lead of the review.

**C-28. One recursion, twelve drivers, ten hierarchy types.** `fn advance(` on the processor: `mesh/refinement.rs:184`, `mesh/refinement_tree.rs:349`, `spacetime/gh/tree.rs:231`, `hydro/fluid_tree.rs:805`; on the card: `gpu/src/refine.rs:194`, `refine_tree.rs:335`, `gh.rs:464`, `fluid_tree.rs:2158`, `multi/tree.rs:590`, `multi/star.rs:1029`; and two timed copies, `refine_tree/parts.rs:12` and `multi/parts.rs:55`, of which the first already differs in form from production. Recommendation: one recursion skeleton, generic over a small trait, with a timing probe that is empty in production; the timed copies go, and timings are then taken from the code that runs. `Refined` and `GpuRefined` (one box per level) have no run path: production uses two of their static helpers and a constant; `chain_stepper` (`gpu/src/refine.rs:260`) has no caller. Removing them is safe but loses examples and tests that use them and breaks promised interface (`gpu/src/lib.rs:92`): the Author's choice. Kind: moves code; the skeleton runs per box, so it costs nothing.

**C-29. Transfer between levels is copied behind those drivers.** Band fill (fourth-order Lagrange in space, quadratic in time): twice on the processor, three kernels, the time weights written five times. Injection restriction: twice on the processor, three times on the card. "Build a box from old boxes where they cover, otherwise from the parent" is written five times on the processor in two coordinate styles (`mesh/refinement.rs:223`, `mesh/refinement_tree.rs:611, :661`, `mesh/refinement_tree/adaptive.rs:538–559`, `spacetime/gh/tree.rs:311`), plus `FluidTree::rebuild`. The blocks of the multi-card code already express it as a plan of copy lists and point lists (`gpu/src/multi/bricks.rs`, `layout.rs`). Recommendation: shared functions over slices, and one plan type that every device executes; merges and regrids could then stay on the card. **Safe only if each planner keeps its own coordinate expression**: `mesh/refinement.rs:121` and `spacetime/gh/tree.rs:195–196` round differently, and unifying that expression changes results.

**C-30. One lattice box type.** A box's position is stored as a float and rounded back to lattice indices at each use: 21 such roundings in non-test tree code; the restriction offset is written five times, `fits` three times; there are two `Cube`s (`mesh/refinement_tree.rs:120`, `adaptive.rs:265`), `BoxAt` (`gpu/src/multi/layout.rs:31`) and `Brick` (`gpu/src/multi/cuts.rs:16`). Recommendation: one index box for all index arithmetic; keep the stored float origin for coordinates. Kind: moves code. **Not safe:** recomputing origins from the integers (moves accumulate origins today; `refinement_tree.rs:585–587`).

**C-31. Copies and buffers that nobody reads.** One past state of the whole parent is kept per child (`mesh/refinement_tree.rs:363`, `gpu/src/refine_tree.rs:57–58, :359`, `hydro/fluid_tree.rs:847, :854`); blocks keep only the patches the band reads. Leaf boxes copy states that are never read (`mesh/refinement_tree.rs:350`, `spacetime/gh/tree.rs:232`, `hydro/fluid_tree.rs:815–823`, `gpu/src/refine_tree.rs:339` with buffers for every box at :120–121); `GpuFluidTree` guards this correctly (:2216). `GpuGhTree` allocates and zero-fills whole states on the card inside every box step (`gpu/src/gh.rs:470–471, :487–488, :495–497`; reported by two readers). Flux registers cover whole boxes while refluxing reads only the interface (`hydro/fluid_tree.rs:288, :808, :844` against :986–1026; on the card up to 126 values per cell with a table and neutrinos, `gpu/src/fluid_tree.rs:1052–1057`; medium confidence). Kind: guarding and preallocating are safe. Performance: card memory and whole-state copies saved; memory is the scarce resource on a card, so this is worth measuring early.

Smaller items on the processor, each safe and a small gain: `fill_band` recomputes the stencil per field and time level (`mesh/refinement.rs:124`; `adaptive.rs:572` and its test show the hoisted form is bit-equal); a `Vec` per restricted point (:148); serial stage loops (`mesh/refinement_tree.rs:333, :343`); regridding on the card downloads everything although the criterion reads one field (`run/runner.rs:1146–1153`, `adaptive.rs:382`).

Sound: `FluidTree` composing `RefinedTree`; `plan_follow` with its test; one `rf_interp` behind four kernels; the index layer of the multi-card code; integer-lattice regridding. Not read: most of `gpu/src/multi/star*`, the planner, route and link.

## B-4. Fluids on the processor (`solver/src/hydro/**`, all non-test code read) [reported]

**C-32. Two star evolvers with different centring.** `Fluid3d` lives on the points of the Z4c grid and keeps one-level stars; the cell-centred tree (`CellFluid`) takes everything refined, magnetised or tabulated, one level included (`run/runner.rs:121–126`). Three separate things follow:
- A defect to repair: `Fluid3d::new` (`fluid3d.rs:300`) accepts a tabulated equation of state and then evolves it with Y_e = 0 and ln T = 0 (:231–233, :384–386). Run files cannot reach this; the library can. It should refuse the table.
- `Fluid3d::rhs` is serial and computes every face flux twice, once for each of the two cells that share the face (`fluid3d.rs:484–498` [checked]); the kernel has the same shape (`fluid.cu:803–816`). Computing each face once is bit-equal and halves the Riemann work on that path, for a face buffer and one more kernel launch. Measure.
- `fluid3d.rs` holds the pointwise physics, the atmosphere options, the TOV solver and the evolver, and 34 files import from it. Splitting it moves code only.
Retiring `Fluid3d` in favour of the cell-centred tree is **not safe** (other centring; it changes two golden digests, a checkpoint fixture, the card twin and several tests) and is not proposed.

**C-33. The magnetised pointwise code copies the hydrodynamic code.** Same body except the flux call: the positivity limiter (`mhd.rs:469–499`, `fluid_scheme.rs:391–421`) and the HLLE combination (`mhd.rs:458–465`, `fluid_scheme.rs:309–315`); near copies: the source, the face fall-back, the rate loop, the recovery ladder. The stress-energy formula exists three times (`fluid3d.rs:364–381`, `fluid_cells.rs:983–999`, `mhd.rs:550–575`), and `fluid_cells.rs:965–966` records that the magnetised branch once left the neutrino radiation out: a defect that came from the copy. `mhd.rs:248–250` says of two checks "both should call one function". Recommendation: shared inline functions that take the side fluxes already computed; add the radiation once after the branch. **Not safe:** running hydrodynamics through the magnetised functions with B = 0 (other operations, and slower).

**C-34. Serial passes, temporaries and dynamic dispatch in the fluid's right-hand side.** `fluid_cells.rs:803–823`: per axis a `Vec<(Cons5, f64, bool)>`, then three serial passes that split it; about 15 temporaries of full size per stage and box. Ghost filling is serial and reads the parent through `&dyn Fn` (`fluid_tree.rs:617–640`; `fluid_cells.rs:131, :179, :289`): by the reader's count about 200 indirect calls per ghost cell with the MC prolongation, four fills per box step. Tree operators are copied per group of variables (`fluid_tree.rs:288–335, :886–938, :974–1088`); const generics give the same sums per component. Kind: same operations. Performance: should improve on many cores; not measured; processor only.

**C-35. The equation of state is evaluated several times for the same state at a face.** `hlle` calls `flux` and then `to_cons` again (`fluid_scheme.rs:309–315`); `flux` already calls `to_cons` and `enthalpy_cs2_t` (`fluid3d.rs:811, :820`); for a piecewise polytrope the latter evaluates the cold part three times. In the source that is 10 `pow` per HLLE face for 2 distinct densities, and 8 more with the positivity limiter; with a table, 6 lookups for 2 states. The kernel has the same shape (`fluid.cu:361, :566–567`, by search only). `reconstruct_scalar` reconstructs five components to return one, twice per face. `brent` takes `&dyn Fn` in the per-cell recovery with a table (`eos/tabulated.rs:737`). Recommendation: compute one thermodynamic state per side and pass it on; pure functions of the same arguments give the same bits. Kind: same values; Rust and kernel must change together. Performance: possibly the largest gain in the fluid path, on the card too, **if the compilers do not already merge the repeated calls; measure first** (the reader is unsure).

Also: options are held in four layers and once per box, and tree-wide settings are read from box (0, 0) in seven places (`fluid_tree.rs:395, :446, :1409`, …): one options value on the tree. The rest-mass budget reaches the run loop through five mechanisms and four checkpoint sections; `tracers.rs:337–402` parses run-file keys and `failure.rs:170–245` writes files, which is why `hydro` depends on `run` (C-14); `neutrinos/piece.rs` is the cleaner pattern. HLLC or `keep_density` with a magnetic field is refused by the run file but not by the library call at `fluid_tree.rs:1388`.

Sound: `Valencia` as the one pointwise physics for both star paths; the code's own `ln`, `exp`, `pow` and the fixed summation orders; the table's O(1) location; one rate function for leakage and M1; the cosmological fluid as a separate file. BUG-8's panic exists (`neutrinos.rs:420–425`) but run files are guarded.

## B-5. The card crate, one card (`gpu/src/*.rs`) [reported]

**C-36. The one-card vacuum tree uses the wide transfers; the narrow ones exist only in the blocked stepper.** `GpuRefinedTree` overrides none of `download_state`, `download_history`, `download_shift_near`. With puncture tracking every coarse step copies the shift of every box, 3·n³ doubles each, blocking, into a fresh `Vec` (`refine_tree.rs:484–501`); every observation copies each refined box's parent-sized history (:289–295). `BlockedTree` copies only the stencil points (`multi/tree.rs:902, :914, :932`). `Need::Shift` has no user. Star tracking copies D and ρ of every cell each step (`fluid_tree.rs:1408–1436`). Kind: copies only. Performance: better.

**C-37. Measurements on a sphere compute a field on a whole box to read a few hundred points, and the wave observer does it every step.** `run/systems/vacuum_tree.rs:396–404`: `every_step` calls `weyl_fields()` on all of level 0 for one sphere [checked]; `z4c_grid.rs:929–950` fills arrays of n³×6 and n³×12; with such an observer the card downloads level 0 at every step (`Need::Level(0)`). The same pattern at observations for the ADM mass and angular momentum (`z4c_grid.rs:1032–1112`) and the waves. The card already has a sampler with stored stencils (`gpu/src/lib.rs:1315–1374`), used by the single-grid evolvers only. Recommendation: one sphere sampler that finds nodes and stencils once, evaluates the per-point function only at the stencil points (`weyl_at`, documented as bit-identical to `weyl_fields`), and interpolates in today's order. Example of the reader: 288 nodes need at most 18,432 points against 2.1 million at n = 129. Kind: safe on the processor (zeros outside the interior must stay); on the card inside the tree stepper it is a new path that needs its own equality test. Performance: strictly less work, and no download of a level per step. **A strong lead: every production run with waves pays this.**

**C-38. Nothing checks a kernel launch against the kernel's parameters.** 187 launch sites pass 1,687 positional arguments to 120 kernels (tests included); `gpu/src/emulate.rs:859` says "the arguments must match the kernel's parameters". The emulation already parses every kernel's parameter list, so a check of count and kind at launch is cheap there and costs nothing on a card. `GpuZ4c` keeps three positional lists of kernels in step by hand (`lib.rs:1026, :1033–1046, :1062–1084`); the macro `kernel_set!` (`fluid_tree.rs:300–318`) removes that, against 47 hand-numbered slots elsewhere. The reader would **not** wrap the launches themselves: the argument lists are the kernels' interface.

Smaller, all moving code: the fluid tree's table of buffers is written five times (`fluid_tree.rs:81–111, :122–214, :217–252, :266–278, :1028–1057`) and its lengths again in `run/residency.rs:80–104` (one pure `slot_lengths()` used by the estimate and the allocation; with C-21); "usable card memory" has three policies, one of them a constant 18 GB for the slab size that ignores the card (`lib.rs:2156, :2278`); refusals are decided twice, from the run file and again at construction, and "no device functions" (`lib.rs:794`) has no early twin, so `roemer check` cannot report it without a card; eight device traits plus `Evolver` (CODE-5 confirmed: one generic stepper with a fluid extension is feasible and breaks public `Backend` and two test doubles); run files reach matter on the card only through the closed list `builtin_gpu_matter` (`lib.rs:764–773`), and the registry's `gpu: true` is not tied to it; `err` is defined nine times; about 200 lines of typed views are near-verbatim in `hip.rs` and `emulate.rs`; `gpu/src/lib.rs` has 3,788 lines, 1,510 of them tests, with a natural split by subject.

Sound: the backend seam (type shadowing, four backend conditions outside it); `residency` as one pure model for the check and the stepper; the fused Runge-Kutta stage; host sums in the processor's order; the emulation as a test instrument.

## B-6. The kernels against the Rust they mirror [reported]

The reader's judgement, which I share: **the double writing of the physics should stay; what needs work is its seams.** Considered and not recommended: generating C from Rust (only the C-like modules qualify, about 1,570 lines; Z4c and the fluid would first have to be rewritten, which is where results are put at risk); generating both from a description (a third copy at the same level); running the C on the processor (recorded results would depend on each user's C++ compiler).

**C-39. Bring the older modules to the seams the newer ones already have, and make equality per function one table.**
- Indices: `gpu/src/fluid.rs:73` and `cosmology.rs:57` generate `#define F_CHI {Z_CHI}` from the Rust constants; `z4c.cu:8–16` copies the same values by hand.
- Constants: passed as exact bits in the newer modules (`exact()`, itself defined twice); decimal literals elsewhere (`z4c.cu:18, :822`, `eos.cu:70`). 189 value `#define`s restate Rust values; constants on rarely taken paths (`COLLAPSED_LAPSE`, `NEAR_HORIZON`, the χ floor as a literal `1e-6` at `fluid.cu:743`, `fluid_cells.cu:102`) would show a mismatch only if a test takes that path.
- Equality per function without a card: `gpu/src/eos.rs:142–230` compiles `eos.cu` as C++ and compares bits with the Rust; M1 and leakage likewise; that covers about 1,060 of about 4,100 lines of device functions. Extend it to Z4c, fluid, MHD, generalized harmonic and Gauss-Bonnet as one table of (Rust function, device function, inputs); the three copies of the harness become one.
- No shared header: `sym6/det6/inverse6` (`z4c.cu:20–41`) again in `cosmology.rs:33–54`; `gh_ln` is `eos_ln`; the size 53 of the metric layout is written in five places and its offsets are bare `m[12]`, `m[19]`.
- The many-card fluid makes its kernel signatures by string replacement (`gpu/src/multi/star.rs:1451–1456`), so one concept, a brick of a box, has three macro families (`STORED_*`, `FC_*`, `MH_*`).
Kind: text moved or generated; no arithmetic. Performance: none.

On the flag word (C-8): 16 run-time tests on it in the Z4c path, once per point, uniform over a launch; the reader found no evidence of cost. Compile-time specialisation would be bit-equal but multiplies the 35 programs the tests verify: not without a measurement. On speed, from the code: the coupled star on one grid makes six launches per stage, two update launches, two device copies and one download of flags, and its spacetime takes the unfused update (the fused Runge-Kutta stage gave 1.05× by the project's record); the refined fluid downloads at every stage of level 0 for the outflow budget (`gpu/src/fluid_tree.rs:1846–1847`). A point to verify: `device.rs` says the kernels use no atomics, while `fluid.cu:769` and `fluid_fallen.cu` do (integers).

Not read: the bodies of most kernel files (`mhd.cu`, `m1.cu`, `fluid_cells.cu`, `sgb.cu`, `cosmology.cu`, `leakage.cu`, the multi-card kernels).

## B-7. Analysis, wave extraction at infinity, initial data [reported]

**C-40. The horizon finder and the samplers.** The search, `horizon_spin` and `horizon_akv` each build a new sampler (`run/systems/vacuum_tree.rs:342–374`), so grid values are computed up to three times per observation; the cache is a `HashMap` with the default hasher, 64 lookups per interpolation (`analysis/horizon.rs:186, :261–274`); `expansion` makes 19 `shape()` calls per node, each allocating (:336–405, :119–157); an environment variable is read inside the flow loop (:1269, :1275); generalized harmonic and Gauss-Bonnet convert the whole box to Z4c per observer call. Sharing one sampler, a dense block for the cache, no allocation and hoisting are safe. There are six implementations of 4×4×4 cubic Lagrange sampling in **two arithmetic forms** (nested sums: `analysis/sphere.rs:77–102`, `adaptive.rs:572–593`, the card's sampler; product weights: `analysis/horizon.rs:267–311`, `cce/observer.rs:103–137`, `initial_data/punctures.rs:185–209`): a shared sampler is safe only within one form, so it must keep both. `cce/observer.rs` is the horizon's sampler without its cache. **Not safe:** unifying the three area elements of the horizon code, or switching to the analytic derivatives.

**C-41. The command line of the wave extraction at infinity sits in the core library.** `cce/cli.rs` parses arguments (:304–322) and prints (:178–390); the program imports its general argument helpers from there (`roemer/src/cli.rs:84`). With no typed entry point, Python has `waves` but not this, and the release test drives it through strings. A typed function in the library with the command line in `roemer` moves code only, as `analysis/waveforms.rs` already shows.

Also: measurements are methods of `Z4cGrid` (constraints, Weyl, ADM: `z4c_grid.rs:189–517, :929–1112`); moving them to `analysis` moves code and changes public paths (with C-14). The RMS of the generalized harmonic constraint is written twice (`gh/grid.rs:615–629`, `sgb/run.rs:149–169`); five ADM-type sphere integrals each build their own quadrature. There are two `Observer` traits (`run/simulation.rs:123`, `run/observer.rs:35`). `roemer waves` is quadratic in the length of the series (a direct transform, `analysis/psi4.rs:383–445`); a fast transform would change recorded waveform numbers and is **not** proposed without the Author. Safe to merge: Lagrange weights with derivative, `mode_list`, `real_ylm_all`, the two Brents if each keeps its cap and tolerance. **Not safe to merge:** the two BiCGSTABs, the four dense eliminations, the two sets of spin-weighted harmonics (they agree to 1e-12, not to the bit). The checkpoint's CRC-32 is bytewise and appears to run twice over each payload (`run/checkpoint/crc32.rs:41–46`, `mod.rs:220–253`; searched only): for checkpoints of many gigabytes worth one measurement.

Sound: one implementation of the Hamiltonian and momentum constraints for all systems; `psi4_from_eb` shared with the card; fixed-order sums in the Poisson solver; the wave extraction at infinity as a self-contained code; `waveforms.rs` as a pure library. **Not read:** the importers (`lorene.rs`, `fuka.rs`), the one-dimensional stars (TOV, boson star, Proca star), the fields as matter (`fields/**`), most of `xcts.rs`, parts of `two_punctures.rs`, and `cce/equations.rs`, `memory.rs`, `energy.rs`. These remain unreviewed.

## B-8. Around the core: program, extensions, crates, tests [reported]

For C-7 the reader adds: the system is chosen in four places (`run/registry/mod.rs:706–715`, `runner.rs:1287–1304`, `runner.rs:1231`, and `check_in` of `gpu/src/multi/run.rs`); the file's kind is sniffed in seven; Python copies the check (`python/src/lib.rs:124–144`), lacks the several-cards check, and answers a valid generalized harmonic file with the error "[evolution] formulation: '…' (z4c, ccz4, z4cc, bssn)". A smaller form of C-7 than a full registry entry: one function in the core `read(text, registry) → Main | Gh | Sgb | Claimed` and one `run(parsed, options)`; `Backend` gains `gh` and `sgb` that default to an error, as `cosmology` does; the promised names `roemer::cli::{run_file, run_file_with, run_gh, run_sgb}` stay as wrappers.

For C-11 the reader adds: of the 329 sites, 226 are functions, 44 constants, 18 structs, 18 fields, 11 trait methods; **only the module gate is enforced, the 329 items stay callable**; `gpu/src/lib.rs:226–238` defines `struct Gpu` twice for the two builds; the promised lists themselves name internal types (`spacetime::linear::LinearGrid`, `hydro::failure::BoxState`, `spacetime::damping::Damping`), and `Physics` has six hidden methods that name internal types; neither research extension builds on the promise alone. **Four of the five recorded lists of the interface are scraped from the source by regular expressions** (`tools/stable-interface/inventory.py`: patterns such as `cmd == "…"` and `check_keys(`), so C-7, C-9 or CODE-15 would silently break the guard: whoever changes the parser must change that tool in the same commit. The reader's two clean ends: for documentation only, drop the feature and keep plain `#[doc(hidden)]` (the macro, both `cfg` pairs, the second `Gpu` and the forwarding in six manifests go); for enforcement, the card crate must stop enabling the feature.

**C-42. What "equal" means in the tests.** About 17 hand-written helpers in `gpu/src` use four definitions: strict bits (`gh.rs:551`, `sgb.rs:47`, `refine_tree.rs:646`); bits with any NaN equal to any NaN (`algebraic_tests.rs:15`, `solver/tests/common/equality.rs`); bits with +0 and −0 forgiven (`cosmology.rs:356` [checked]); and a **tolerance**: `diff <= 1e-13 * scale` at `gpu/src/lib.rs:2404, :2419, :2464`, `1e-12` at :588, :2508, :2652, :2830, :2995 [checked]. The project's claim is equality bit for bit; the older tests of the Z4c right-hand side on the card do not assert it (the golden corpus and the newer tests do). Recommendation: one helper with a named policy for NaN and zeros; for each tolerance test decide whether it can be made exact or should say in its name that it is not. Tests only. This matters outside the code too: the website states the claim without qualification.

**C-43. The extension interface.** `convert` has no implementer, and few parts of the interface have a user. Half of the trait `Extension` (`run/extension.rs:41–70`), `prepare_ahead` and the third branch of the program serve no run file of the software. The core also carries a second physics that is used only in tests: `spacetime/linear.rs` (1,056 lines), `analysis/radiation.rs` (343), `analysis/flux.rs` (449; one function is needed by `psi4.rs:369`), `gpu/src/linear.cu` (359) and about 700 lines of `gpu/src/lib.rs` (CODE-7, grown). A verbatim move to the study's crate is safe for results (two golden digests watch it), changes published interface (`evolvers::GpuLinearEvolver`), and needs an outside crate to compile a kernel program, which the reader could not verify. safe for look-ups, **not** for integrals unless each caller keeps its order of summation. Extension data and tables run on the vacuum tree only (`registry/mod.rs:514–516, :558–560`).

Tests and crates: about 1,154 tests, 104 ignored; about 125 environment variables in 22 prefixes; experiments live as ignored tests in the core (`run/runner/refined_fluid/magnetised_star.rs`, 441 lines, 15 variables `EMS_*`). No golden digest for generalized harmonic, Gauss-Bonnet, magnetised fluids or neutrinos; cosmology now has one (CODE-1, updated). A development cycle between crates: `roemer` → optional study crates → dev-dependency `roemer`. `research/moving-excision/src/stencils.rs` is a verbatim copy of `solver/src/spacetime/gh/stencils.rs`; that crate does **not** copy the right-hand side (it calls the core's `rhs_point`), and its plan makes the return to the core a new implementation, so it needs no polishing. From yesterday, still present: CODE-8, CODE-9, CODE-10, CODE-15, BUG-4 (`cluster/src/lib.rs:466–467, :480–484`), BUG-5, BUG-6 (`python/src/lib.rs:332–336`); CODE-12 partly done.

Not read by this reader: most of `cluster/src`, the Python package beyond its list of items, `roemer/tests/*`.

---

## 6. What is sound and should be kept [checked]

- The loop is one function with its order written down (drive.rs:1–31); a failure is recorded in the output; a state that is not finite is never written to a checkpoint.
- Several cards enter as another `Backend` and `RefinedStepper` through `Backend::for_run`, not as another system.
- The registry's entries are plain data and function pointers.
- Identity v2 is explicit canonical text per part (state, numerics, observers, inputs with the SHA-256 of input files), and `[device]` is not part of the identity.
- A test exists that every key of the run file is known (its method is the subject of C-9, its existence is right).
- Format 3 refuses keys that would have no effect (`no_effect.rs`).

## 7. Proposed order, if the Author accepts any of it

1. **Now, with the merges:** C-1 (build checks), C-11 step 1 (one job).
2. **Small and independent, any time no feature branch is open in the same files:** C-12 (fixed-order sums; ask about records first), C-15, C-8 step 1 (named flags), C-4 (after measuring), C-14 moves 1 and 2.
3. **With format 4 in 0.16 (D65):** C-10 first, then C-9 and C-8 step 2, then C-6 and C-17, which become simple once the old layouts are gone.
4. **One front door:** C-2, then C-3, then C-16 and C-7.
5. **After real cards have run all physics in blocks:** C-18 to C-22.
6. **When no branch is open in `runner.rs`:** C-5.
7. **Speed, each after a measurement that shows the cost is real:** C-37 (waves every step), C-27 (moving boxes of star trees), C-35 (equation of state per face), C-36 and C-31 (transfers and memory on the card), then C-25, C-32 (faces once), and on the processor C-23, C-34, C-40. For each: measure, show the Author the number, then ask.
8. **Guards that cost little and protect the rest:** C-38 (launch arguments), C-42 (what "equal" means), C-39 (equality per function), C-12's check for parallel sums. With these in place the moves of 3 to 6 are safer.
9. **Structure inside the physics, when the area is otherwise quiet:** C-24, C-26, C-28, C-29, C-30, C-33, C-41, C-43.

Everything in 3 to 6 and 9 moves code and gains no speed; the gain is that the next option, system or observer costs one place in place of ten. The items of 7 are the only ones that promise speed, and none of them is measured: every figure in Part B about cost is read from the code. Decisions D70, D71 and D77 put failed checks before features and solidity before more features; none of this should displace the repair of a failed check.

## 8. Relation to yesterday's IDs

| Yesterday | Today |
|---|---|
| CODE-2 three front doors | four in the future main: C-7 |
| CODE-3 start and resume copied | six copies: C-2 |
| CODE-4 observers per system | inventory and path: C-6 |
| CODE-5 seven GPU traits | unchanged; the multi-card branch adds none (B-1) |
| CODE-6 physics twice | the flag word as a concrete case: C-8 |
| CODE-11 legacy readers | the exact list: C-10 |
| CODE-13 large files | `runner.rs` by subject: C-5 |
| BUG-1 observer level | closed for format 3, three clamps left: C-15 |
| "no parallel floating-point sum" (listed as sound) | refuted: C-12 |
