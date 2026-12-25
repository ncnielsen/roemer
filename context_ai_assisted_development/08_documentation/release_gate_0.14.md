# Release gate 0.14: audit, 23 Dec 2026

What the 0.14 release gate asks for and what exists, on branch `release/0.14` (from `integration/0.14-b`, d0b7280). No number below was measured for this audit unless marked **(laptop)**; every other
number is cited from the file, commit or coordination line it comes from. Open items are marked TO FILL, with who fills them.

## The gate, from the decisions (distribution plan, decision log)

- **D55**: 0.14 is verification: the magnetised star at rest, the eight soft checks with marks fixed beforehand, the boson-star head-on at M/11.5 with more dissipation, counting the fluid fall-back in the log. "0.14 ships what is ready first."
- **D53**: every "passed" judged against a mark fixed beforehand; failures fixed in the code, never by moving a mark; a failure is published as it is.
- **D57**: "works today" only with a test that shows it; the AMD suite (A1) when the card is there. A2, A3, A4 of `plan_scaling_matrix.md`.
- **D58**: the setting is called RAM expansion everywhere (Breaking).
- **D26/D30/D33/D42**: known-answer tests for new modules, comparisons by marks and stopping rules fixed beforehand. **D54**: a complete test record.
- **D60, D63**: several GPUs are 0.15, neutron stars and cosmology over many GPUs 0.16. Not here.

## Summary table

| Element | Test | Result | CPU = GPU | Status |
|---|---|---|---|---|
| RAM expansion, the renamed setting | `ram_expansion_keys`; `upgrade::tests`; the pooled and streamed trees (GR34–GR36) | no change of results | emulated; card: passed (GPU suite of 3dbdbdc8, 23 Dec) | merged |
| XCTS in a fixed order (A2) | same bits on 1, 2 and 7 threads (`xcts/tests.rs`) | golden case `xcts_bh` recorded anew: output changes by at most 7e-16 relative | the solve is on the processor | merged |
| Missing equality tests (A3) | `gpu/tests/run_files_on_both_devices.rs` (5), `solver/tests/thread_counts.rs`, `roemer/tests/cluster_migrate_run.rs` | GH and sGB runs now resume on the other device | passed on the RTX 4090 (23 Dec, 01:57, 320 s), before the last merges; again on 3dbdbdc8 (23 Dec, 10:33): 6 of 6 | merged |
| Stars' centres in checkpoints | `a_branch_that_begins_to_track_a_star`, `centres_tests.rs` | both devices write the same | emulated; card: passed (GPU suite of 3dbdbdc8, 23 Dec) | merged |
| Unknown and user matter, periodic grids (A4) | `refusal_tests.rs`, `fluid_tree/tests.rs`, user matter on boxes that move and merge | wrong combinations refused by name | emulated; card: passed (GPU suite of 3dbdbdc8, 23 Dec) | merged |
| Magnetised runs: a metric that is not finite inside the excised sphere | test on both devices (519808f) | the GPU stops as the processor does | emulated; card: passed (GPU suite of 3dbdbdc8, 23 Dec) | merged; `mhd.cu` changed |
| Keys without effect refused | `keys_without_effect_are_refused_by_name` | 30 keys and combinations | — | merged |
| ADM mass with a far metric | `adm_far_tests.rs`, `far_metric_tests.rs` | `M_ADM_f` 2.3 % above `M_ADM` in the head-on | emulated; card: passed (GPU suite of 3dbdbdc8, 23 Dec) | merged |
| Boson-star head-on at M/11.5, dissipation 0.5 | plan and stop rules before the run | through the merger; horizon at t = 112; E_rad 5 to 10 % below the paper's | ran on the card | a step, not a validation (`results_m11_0.14/README.md`) |
| The eight soft checks | `verification/soft-checks` on `origin/verify/soft-checks-0.14` (marks 5449c4d, before the judgement) | 2, 3, 4 **passed**; 5, 6, 7, 8 **failed**; 1 still running, open; 6: the second judgement open; 5: two likely causes | — | merged |
| `roemer cce`, which modes to trust | `high_mode_tests.rs` on `origin/fix/cce-high-modes-0.14` | the extraction is exact to l = 8; the noise is in the record: short waves trapped in the refined boxes (shown) | processor only | merged |
| The magnetised star at rest | `origin/diag/magnetised-star-0.14`, plan with five amendments in the open | the scheme's own loss converges at order 3.7 (shown); the rest is likely the field's work; the check stays failed. Found on the way: a spurious field at the outer boundary (a fault, known limitation) | the two weak-field runs on the card | code (`a_outer`) in 0.15 |
| Quicker band fill | `plan_band_kernel.md`: B1, B3, B4, B5 passed, B2 as far as run, on the emulated card | B6 to B9 **met** on the RTX 4090: fills 0.39 of the time, a coarse step 1.36 times quicker, digests the same (processor busy with other work) | emulated; RTX 4090 at 3acb48e, not at the release commit | merged |
| AMD (A1) | `gpu/amd/test_day.sh` on an RX 9070 XT | every kernel program compiles for gfx1201 with ROCm 10.2's compiler, also with the band and counting kernels; on the card: 156 of 156 passed (23 Dec, 21:02) | — | passed |
| Counting the fluid fall-back in the log (D55) | `the_log_counts_the_fall_back`, `gpu_prolongation_fall_back_matches_cpu` (GF34), `gpu_counts_the_fall_back_through_a_move_of_the_boxes` | marks C1 to C5 below met; results and output files unchanged | emulated; card: passed (GPU suite of 3dbdbdc8, 23 Dec), with the step time | built |

## Release tests

| # | What | Command | Machine | Result |
|---|---|---|---|---|
| 1 | CPU suite and emulated GPU suite on the release commit | `~/runs/suite.sh release/0.14` | iconia | **3dbdbdc8: 810 processor and 157 emulated GPU tests passed, 0 failed (23 Dec, 11:27), 12 threads.** Before: integration/0.14-a 786 and 150, 0 failed (23 Dec, 03:19); integration/0.14-b 791 and 154, 0 failed (23 Dec, 05:10) |
| 2 | Workspace build without warnings; `cargo test --workspace --release`; doc tests | checklist, section 2 | laptop | **(laptop)** 155f57ac, the code of 3dbdbdc8 (23 Dec): all targets built without warnings; doc tests 26 passed, 0 failed, 1 ignored; the processor suite is row 1. Doc tests again on the release commit |
| 3 | GPU suite on the card with the ignored tests | checklist, section 2 | RTX 4090 | **3dbdbdc8: 127 passed, 0 failed, 0 ignored** (23 Dec, 20:40; 21 617 s) |
| 4 | Golden runs on the card | checklist, section 2 | RTX 4090 | **3dbdbdc8: 22 of 22 (23 Dec, 10:21; 2584 s)** |
| 5 | Run files on both devices, on the card | checklist, section 2 | RTX 4090 | **3dbdbdc8: 6 of 6 (23 Dec, 10:33; 732 s)** |
| 6 | Release integration test (37 quantities, all with a reference) | `benchmarks/regression/run.sh` | RTX 4090 | **3dbdbdc8: all 37 quantities within tolerance (23 Dec, 14:40; 14 695 s); log `benchmarks/regression/logs/release_0.14.0.log`** |
| 7 | `cargo publish --dry-run` for all crates | checklist, section 4 | laptop | **(laptop)** passed at 6fdcd3f (23 Dec): all packaged and verified against each other, uploads aborted, and again at 155f57ac (23 Dec); the only other warnings: test files left out of the packages, as intended. Again on the release commit |
| 8 | Python wheels and sdists, `twine check`, install and `pytest` | checklist, section 3 | laptop | **(laptop)** passed at 2104d3db (23 Dec): 2 wheels, 2 sdists, 17 tests, `version()` 0.14.0, tag `manylinux_2_34`; the same at 155f57ac (23 Dec). Again on the release commit |
| 9 | The test record complete | `release_record.py check 0.14.0` | — | complete, every suite passed (23 Dec) |
| 10 | AMD suite | `gpu/amd/test_day.sh`, from the package of 3dbdbdc8 | RX 9070 XT | **3dbdbdc8: 156 passed, 0 failed, none left out for lack of memory** (23 Dec, 16:21 to 21:02; HIP 7.1.52801, Ubuntu 26.04.1) |

## Counting the fluid fall-back (D55): design and marks, fixed before the code

What is counted: every time a refined box's ghost cells (or the cells it gains when it moves) are filled with the `mc` prolongation, the child cells that `hydro::prolong_fallback` gave the minmod slopes, a lower order, and of those the ones
that hold the parent's value at the end, first order. Both devices already know these cells; nothing about them changes. The counts go into the budget's counters (`FluidBudget`), so checkpoints keep them, and into the **log only**: a new column or
attribute would change the output of every star run and the golden digests. A line every tenth coarse step, with the run's progress, when something fell back or a failed recovery was reset in the interval; a line with the totals at the end.
On the card: one new kernel of its own in a new file, reading the trial codes after the three passes. No existing kernel changes, so the branches for several GPUs are not touched; their stepper does not count, and the log then says so.

| Mark | Required |
|---|---|
| C1 | The golden digests of both devices are unchanged: `golden_runs`, and `golden_gpu` on the emulated card, nothing recorded anew |
| C2 | On the processor the counts equal an independent count from the values themselves (which children differ from their MC value, which equal the parent's) |
| C3 | On the emulated card the counts equal the processor's in every case of GF34 (a table, a magnetic field, RAM expansion among them) and in GF22 with a box that moves, and at least one case has each count above zero |
| C4 | The log's intervals add up to its total, and a run stopped and resumed ends with the straight run's total; a checkpoint without the counts still loads |
| C5 | Cost: at most 1 % of the evolution's time in the new kernel on the emulated card, in GF34's star. The step time on a real card is measured with the release tests |

**Results, 23 December (laptop, processor and emulated card; nothing on a real card):**

- C1 met: `golden_runs` 21 of 21, `golden_gpu` 22 of 22, nothing recorded anew.
- C2 met: the counts equal those from the values (1728 of 64 000 children in the moving ball; 8 and 8, and 8 and 0, in the cell where the parent's value is tried).
- C3 met, with one correction: GF22 has the `minmod` prolongation, so its counts are zero and show nothing about a move. A test of its own was added after the marks: 7872 cells after a step, 9408 after the move, 19 040 after the
  next step (192, 256 and 384 with the parent's value), equal on both devices. GF34: equal in all seven cases, straight, resumed and with RAM expansion; 1152 (table) to 129 408 cells by t = 1, and 47 808 with the parent's value at v = 0.45.
- C4 met: 60 992 + 56 448 = 117 440, the same lines after a stop at step 12 of 16; the golden fixtures, checkpoints of earlier releases without the counts, resume.
- C5 met: 0.24 % of the steps' time in the new kernel (1.39 s of 586 s over GF22 and GF34; the machine was busy with other work). The timer was taken out again.
- **Testing gap, not new:** no test holds a case where the parent's value is kept with a table or with a magnetic field (GF34 has both, but only the minmod slopes act there). In the changelog's and the guide's known limitations.
- Not counted (decided, 23 December: not needed for 0.14): resets in a run with a magnetic field, where the budget itself does not count them; faces where the positivity limiter takes the first-order flux; the step that fails. The first two need changes of `mhd.cu` and `fluid_cells.cu`, which the
  branch for stars on several GPUs changes too.

## Public API against 0.13.0

`cargo-semver-checks` is not installed on the laptop; the list is from `git diff v0.13.0` of the public items, read by hand.

- **Breaking** (in the changelog): `OutOfCore…` → `RamExpansion…` (four types); `run::residency` (four names); `run::systems::vacuum_tree::observers` has one more argument; `GpuZ4c::for_grid`, `GpuRefined::new`, `GpuRefinedTree::new` and the
  evolvers return an error for grids and matter they evolved wrongly.
- **Added**: `GpuRefinedTree::with_matter`, `GpuZ4c::for_grid_with`, `cosmology::GpuPeriodic::of_grid`, `Z4cGrid::boundary`, `Z4cGrid::adm_mass_far`, `InitialData::far_metric` and `Controller::save_with` (trait methods with a default),
  `FluidTree::find_stars`, `far_metric` of the boson-star binary, `VacuumTree::far_metric`, `run::runfile::upgrade::{RENAMED, rename_in_3}`, `FluidBudget::{fell_back, parents_value, failed_resets, fall_back_text}` (two new public fields: a literal of all fields no longer compiles), `RefinedFluidStepper::counts_fall_back` (with a default).
- Hidden from the documentation, for tests: `gh::run::run_until`, `sgb::run::run_until`.

## What was checked on the laptop, 23 December

- **Run files again, after the refusals** (code of 3dbdbdc8): 246 run files. 230 are read; the 14 of `verification/frontier-bns/runs` need the APRLDP table, which is not in the repository
  (not repeated beside the table); two of the reader's own test files name a table that is missing on purpose. Of the 15 blocks in the guide and READMEs 14 are read, and the other shows an extension's own kind. No file is newly refused.
- **The AMD package of 3dbdbdc8** (`roemer-amd-882b7e782d.tar.zst`, SHA-256 d678f0c6…): unpacks in `/var/tmp`, its three test programs start and list their tests; no test in it has run.
- **Run files, before the merges:** `roemer check` on all 202 run files with a `format` line in the repository. All are read: 188 in this worktree and the 14 of `verification/frontier-bns/runs` beside
  the APRLDP table, which is not in the repository.
- **The guide's and the READMEs' complete run files** (15 blocks): 14 are read; the other shows an extension's own kind, as intended. Every key in the 39 fragments exists in the reader.
- **Links and names in the guide and READMEs:** every relative link and anchor, every file path and every test or example named exists (`mdbook build` too: no warnings, no broken link or anchor in the HTML).
- **Bowen–York data and threads:** a small spinning binary from `kind = "punctures"` on 1, 2 and 7 threads: all rows identical. The guide's sentence that the release test's tolerance of 10⁻⁵ comes from parallel sums in
  this solve was outdated and is corrected, and so are the comments of `benchmarks/regression/reference.toml` and `solver/tests/golden/mod.rs` (no value changed). The spectral solve was read, not run: its parallel loops sum nothing across threads.
- **After the merges, the band kernel and the refusals** (code of 3dbdbdc8, GPU hidden, 2 threads): AMD compile test 2 of 2; emulated card 16 of 16 (fall-back counts, rest mass, refusals, magnetised recovery, band) and golden runs 22 of 22;
  processor 51 of 51 (run files, clock, fall-back log, refusals, boson and Proca stars); both identity tests; the 24 tests of `roemer`; the workspace builds without warnings.
- **Messages:** six named a format-2 key or an outdated status; corrected (changelog, Fixed). `gpu/test_on_amd.sh` said `cd tensor`, where the clone is called `roemer`: corrected.
- **Tests of what this branch changed** (messages only): 47 of the core crate (run files, upgrade, identities, refusals, chains), both identity tests, the 2 unit tests of `roemer`, and the 7 refusal tests on the emulated card: all passed. The
  suites have not run on this branch.

## Decisions

- Decided: 0.14 waits for the AMD suite until Thursday 24 December, afternoon. Without it, 0.14 says that the AMD code compiles and has not run on the present card, and 0.14.1 follows. It does not wait for the head-on collision.
- D64 is done, before the release: the ten further rows are judged with marks committed first (`origin/verify/ten-more-checks-0.15`): three pass, seven fail. The texts are in 0.14, the code of the judgement in 0.15.
- CITATION.cff's `date-released`, the changelog's date and the record's `released`: the release date.
