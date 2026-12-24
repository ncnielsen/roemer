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

Other agents are working on several branches that will be merged into `main`. To review what `main` will be, I merged them in a scratch copy (outside the repository; nothing was pushed). Starting point `integration/interface-0.15` (60ee19c3), then in this order: `main` (34672c93, release 0.14.0), `integration/0.15` (1f60bdf2), `feat/multi-gpu-all` (ae9c79dd), `feat/published-ricci-0.15` (68fcb9d3), `feat/dissipation-weight-0.15` (ad15443e), `diag/magnetised-star-0.14` (d55d83fd), `research/moving-excision-shells` (34aa5809), `diag/star-drift-0.14` (28e9dca4), `feat/algebraic-constraints-0.15` (b8bd69b0). Conflicts were resolved towards the tree already merged; they are recorded as findings (C-1), not as solved.

Size of that tree: `solver/src` 82,482 lines (run 19,814; hydro 19,325; spacetime 17,582; initial_data 8,200; analysis 5,904; cce 5,136; fields 2,855; mesh 2,534); `gpu/src` 41,987 lines, of which `gpu/src/multi/` (new, several cards) about 15,000; 7,868 lines of kernels in `.cu` files; `roemer/src` 1,264; `cluster` 1,308; `python` 526.

Limits of this review, stated plainly:
- The run layer, the run file, the registry, the checkpoint identity, the program's front door and the merge itself I read myself (Part A).
- The interior of the physics modules, the card crate and the kernels were read by eight reader agents. They were cut off once by a usage limit and then asked to report from what they had read. Their findings are in Part B, marked [reported], each with what the reader did not get to.
- Nothing was compiled. The scratch merge is known not to compile at the places listed in C-1.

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
| C-12 | Three parallel sums on the processor: fix the order | changes last bits of three diagnostics | none |
| C-13 | The damping stop at steps that do not depend on device or clock | changes when a failing run stops | none to small |
| C-14 | Three moves that give the core crate layers | moves code | none |
| C-15 | The silent clamp of an observer's level (BUG-1): what is left | error in place of clamp | none |
| C-16 | Decide the kind of run once; read the input files once | moves code | small gain at start |
| C-17 | One way to be initial data | moves code | none |

Proposed order is in §7.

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

## C-12. Three parallel sums on the processor whose order depends on scheduling [checked]

Yesterday's review listed as sound, marked [reported]: "no parallel floating-point sum (the one parallel reduction is a maximum)". That is **not so**. Three places sum floating-point numbers with rayon's `reduce`, whose tree of additions depends on how work is stolen between threads, so that two runs with more than one thread can differ in the last bits:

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

*(Further areas are added below as the readers report.)*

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

Everything in 3 to 6 moves code and gains no speed; the gain is that the next option, system or observer costs one place in place of ten. Decisions D70, D71 and D77 put failed checks before features and solidity before more features; none of this should displace the repair of a failed check.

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
