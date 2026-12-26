# Host code for one card (gpu-host)

> **Nothing here is approved.** Ask the Author before you change anything because of this page (rule zero, `../00_START_HERE.md`).
> This is the full report of one review pass. Where it differs from `../02_findings.md`, that file is right: it holds the state after the second look.
> Paths: `<REPO>` = a checkout of 0.15.0 (tag `v0.15.0`; the review was made on the commit before it, with the same program code). "Main" in this report means 0.14.0.
> `evidence/` = the folder beside `subsystems/`. Severities here are the reviewer's own.

Prefix GPH. Paths are relative to the review target (343083a0), line numbers of that commit. "Emulated" means the project's own stand-in for a card (`--features emulate`). For the probes the crate `gpu/`
was copied to `evidence/gpu-host/gpu` and its emulator given counters, a memory limit and injected errors; the probe is `evidence/gpu-host/probe1`, the logs are `evidence/gpu-host/run1..6.log` and `evidence/gpu-host/asan/`.
No real card was used, so nothing here says anything about speed or about what a driver does.

## Read

In full: `gpu/src/{lib,device,hip,emulate,tiers,refine,refine_tree,fluid,fluid_tree,m1,leakage,sgb,algebraic}.rs`, `gpu/src/emulate/{queue,work}.rs`, `gpu/src/refine_tree/parts.rs`, `gpu/src/gh.rs` 1-560,
`gpu/src/cosmology.rs` 1-330, `gpu/src/multi/room.rs`, `solver/src/run/{residency,cards,drive}.rs`.
In part: `solver/src/run/systems/{vacuum_tree,fluid_tree,point_star}.rs`, `solver/src/run/runner.rs` 600-870 and 1050-1235, `solver/src/mesh/refinement_tree.rs` 460-690, cudarc 0.19.10 (`core.rs`, `launch.rs`).

## Findings

### GPH-1. On a card, star runs give an extension's per-step observer old data; asking for `Need::Density` also spoils the observed rows and the checkpoint

- **Severity:** medium. Silent, but only an extension triggers it: the one built-in observer that works at every step is the vacuum `psi4` (`systems/vacuum_tree.rs:390-395`), and vacuum trees serve it correctly.
- **Evidence:** RUN for star trees and one-level stars (emulated card against processor, probe `need all|level|density|nothing`); READ for the cosmological system.
- **Where:** `solver/src/run/systems/fluid_tree.rs:197-206`; `solver/src/run/systems/point_star.rs:78` and `solver/src/spacetime/cosmology/run.rs:469` (`_need` is not used). Caller: `solver/src/run/drive.rs:141, 174-176`.
  Promise: `docs/guide/src/extensions.md:268` ("what a GPU run copies back on steps without observations, for that work (`Need::Level(l)`, or `Need::All`)").
  Also on `main`: yes (`fluid_tree.rs:181`, `point_star.rs:76`, the promise at `extensions.md:273` there).
- **What happens:** an observer with `has_every_step() = true` that also writes a row every 3 steps; a star on two levels of 17 points, and one on one level of 21 points; 6 steps.
  1. `needs()` = `All` or `Level(1)`. Expected: the processor's values at every step. Actual, on both grids: right at steps 0, 3 and 6, and at 4, where the run was stopped with a checkpoint; at steps 1, 2 and 5 the state of the last download (on the tree the sum of D is off by 1.3e-3 to 3.2e-3 of 3.79). Exactly the same numbers as with `Nothing`.
  2. `needs()` = `Density`, two levels. D is right at every step. But at an observation D and rho are then fetched *instead of* the whole state, so every observer of the run sees the start's values of everything else: at t = 1.125 and t = 2.25 the sum of |S_x| is off by 5.1e-3 and 1.8e-2 of 1.4.
  3. The same run stopped before step 5 and started again. On the processor it ends. On the card it dies at t = 1.5 with "con2prim failed inside the matter in box (0, 0)": the checkpoint holds new D and rho beside old momenta, energy, primitives and spacetime.
- **Why it matters:** wrong numbers in a user's series without a word, and a checkpoint that cannot be continued (or, with a gentler state, one that continues from a mixture).
- **Proposed change:** in the three `sync` functions: the whole state when `fresh` or when `need` is `All` or `Level`; `download_density` only when not `fresh`. Code only; no result of the built-in observers changes; no cost for runs without such an observer. Effort S. Keep the probe's comparison as a test, with a stop and a resume.

### GPH-2. `verify_matter` reports perfect agreement for a device function that returns NaN

- **Severity:** medium. It is the check the library tells users to run on their own matter model (`gpu/src/lib.rs:737`).
- **Evidence:** RUN (probe `nan`).
- **Where:** `gpu/src/lib.rs:755-756`: `fold(0.0, |m, (a, b)| m.max((a - b).abs()))`; `f64::max` drops a NaN. Also on `main`: yes (`lib.rs:678-679` there).
- **What happens:** Maxwell with divergence cleaning on 15^3 points, the device function of one field changed to give NaN at every point. Expected: a difference that is not zero. Actual: `(0.0, 4.0150587291644255)`, bit for bit the answer for the right function.
- **Why it matters:** 0/0 at the centre, a root of a negative number or an `out[k]` that is never set are the likely mistakes in a first device function, and they pass.
- **Proposed change:** one helper for "largest difference" that gives infinity when a value is not finite on one side only; use it here and in the crate's tests (related: C-42). Code only. Effort S.

### GPH-3. An error of the card is rarely an `Error::Device`, on star runs never; one call panics

- **Severity:** low. The run always ends and names the driver's text; only the kind and one panic are wrong.
- **Evidence:** RUN. In my copy every place that asks something of the card (allocation, copy, launch, wait) failed once, in whole runs from a run file (probe `inject`).
- **Where:** `gpu/src/fluid.rs:263-265, 336-338` (every step error becomes `Numerics`); `gpu/src/fluid_tree.rs:2231, 2376` (`Error::in_box` around everything that a box step does); makers and uploads that return plain text (`Error::Other`); the panic: `gpu/src/fluid_tree.rs:1449` (`expect`).
  Documented meaning: `solver/src/error.rs:33` ("A GPU that cannot be used (none present, the driver, memory, kernel compilation)"). Also on `main`: the panic yes (1426 there); the kinds are not the same code (`fluid.rs` names none there).
- **What happens:**

  | run | places reached | `Device` | `Numerics` | `Other` | panic |
  |---|---|---|---|---|---|
  | star, one level | 40 | 0 | 15 | 25 | 0 |
  | star, two levels | 89 | 0 | 42 | 46 | 1 |
  | vacuum tree | 25 | 10 | 0 | 15 | 0 |

  A star run that runs out of memory inside a box step gets the form "box (1, 0): <driver's text>" with `offending_box` set, like a failed recovery. `set_excision` uploads the fluid's parameters at the start of every star tree run; an error there is a panic, so (by reading) the output gets no `result`.
- **Why it matters:** a script that restarts after a card failed, but not after the physics failed, takes the wrong branch.
- **Proposed change:** a small error type of the device layer (`CardError`) that becomes `Error::Device` in one `From`; `Numerics` only where the recovery's flag is read; `set_excision` returns a `Result`. Code only. Effort S to M.

### GPH-4. A card that is full while boxes merge ends the run, although the merged state fits and lies complete on the processor

- **Severity:** low: the window is narrow, and the run ends with an error, not with wrong data.
- **Evidence:** MEASURED (bytes) and RUN (the failure and the way out), emulated.
- **Where:** `gpu/src/refine_tree.rs:142-165` and `gpu/src/fluid_tree.rs:1133-1156` without RAM expansion (`drop_level` returns at once): the new boxes of a level are made while the old ones live. Also on `main`: yes (`refine_tree.rs:138`, `fluid_tree.rs:953` there).
- **What happens:**

  | | needed after the merger | at the merger today | old boxes freed first |
  |---|---|---|---|
  | vacuum, 41^3 + 41^3 + 2 x 21^3 into 41^3 | 245.6 MB | 265.3 MB | 221.3 MB |
  | two stars, 33^3 + 2 x 21^3 into 41^3 | 254.8 MB | 276.4 MB | 256.7 MB |

  With a limit of 250 MB the vacuum merger returns "out of memory". The tree on the processor is then already the merged one; uploaded into the same card after dropping the old tree, it takes the next step and holds 245.6 MB. In the guide's two examples the window is 24.2 against 23.7 GB and 34.32 against 33.90 GB by `roemer check`'s count (`docs/guide/src/gpu.md:69, 95`).
- **Proposed change:** free the old boxes of a changed level before making the new ones. Everything has been copied to the processor before, so nothing is lost, and no value changes (same uploads). Code only, no cost. Effort S. The forecast's `peak` (`runner.rs:699-704`) becomes simpler: only the growth of the shared work arrays remains.
- **Refuted on the way:** `GpuGhTree::upload` (`gpu/src/gh.rs:381-410`) builds a whole second tree at every box move, but a step's own temporary arrays need nearly as much: 189.6 MB in a step, 194.3 MB with a move. Not worth a change for its own sake.

### GPH-5. For stars, the memory foretold for the merger is an upper bound but is printed as the need

- **Severity:** low. **Evidence:** MEASURED (emulated).
- **Where:** `solver/src/run/runner.rs:711-723` ("when the stars' boxes merge") and its line for `roemer check`; vacuum trees say "at most" (`solver/src/run/cards.rs:238`). Also on `main`: yes (`runner.rs:707` there).
- **What happens:** the two stars above: 458.4 MB foretold, at most 276.4 MB held. The forecast takes the largest box that two boxes can become (53^3); boxes that meet along an axis of the grid became one of 41^3. A card with 300 MB would be warned of a failure that does not come.
- **Proposed change:** the words "at most". Effort S.

### GPH-6. Smaller points (READ, all low)

1. `gpu/src/fluid_tree.rs:1303, 1391`: the counts of M1 fall-backs live in an `i32` for the whole run and are read back `as usize`: after 2^31 of them a card run reports about 1.8e19, the processor the right number. The neighbour `fallen` does it right (`as u32 as u64`, set to zero every step, 1557-1562). `main`: yes (1289 there). Effort S.
2. `solver/src/run/drive.rs:290`: a state that is no longer finite ends a processor run at that step, a card run only at the next observation or checkpoint; the time in `result` differs between the devices. By design, but the guide could say so.
3. `gpu/src/fluid_tree.rs:1306-1312, 1393-1396`: the same assignments written twice, as after a merge of branches. Harmless.
4. `gpu/src/lib.rs:2157, 2279`: slabs are sized for 18 GB whatever the card has (named with C-21 and C-38); by `gpu_bytes` a card of 12 GB is refused grids that fit in thinner slabs. `main`: yes (1969, 2087 there).
5. `gpu/src/lib.rs:1678-1728`: an error in the middle of `step_lsrk` returns while copies from and to page-locked memory may be in flight; dropping the stepper then frees that memory without a wait, since plain slices record no event (CUDA only). Only after another error of the card. A `Drop` that synchronises, as `GpuFluidTree` has (2446-2451), closes it. Effort S.

## Checked and found right

- **No error of the card is swallowed.** Six kinds of run and scenario (one-level star, star tree, star tree with RAM expansion, vacuum tree, moving and merging vacuum boxes, harmonic tree): 304 injected errors, all passed on, except the panic of GPH-3 and the wait in a `Drop`. All launches outside tests either end in `?` or are the function's value.
- **Memory foretold.** Vacuum tree 204.1 MB foretold and held; star tree 155.7 MB foretold and held; the project's own test finds +596 and +580 bytes of 300 and 318 MB for a star with table, field and M1. My first reading, that the moment with old and new boxes is forgotten for vacuum trees, is **refuted** where I tried it: "at most 330.6 MB" foretold, 265.3 MB held.
- **Moves, mergers, regrids, resumes:** the card moves boxes in the processor's order; a moved box and its children get new stencils and forget the older state; mergers go through the processor; the upload of a star tree covers fluid, field, electron fraction, optical depths, radiation, masks, offsets, history, budget, resets, excision and M1 counts, and the cells' metric is computed again before its first use.
- **`unsafe` on the path for one card:**

  | sites | what they rely on | verdict |
  |---|---|---|
  | about 120 launches outside tests (`fluid_tree.rs` 64, `lib.rs` 31) | number, order, type and buffer lengths of the arguments, written by hand | nobody checks them (C-38). No fault found: 0 reports of the address and undefined-behaviour checkers on the kernels in 5 runs: star steps on one and two levels, two stars merging, vacuum boxes moving and merging, a star with table, field and M1 merging and with RAM expansion, a grid in slabs |
  | page-locked memory (`lib.rs:1449`, `tiers.rs`) | the host waits before it reads, and before it frees | right; filled with zeros before use; `step_lsrk` waits for all three streams at the end of each stage; see GPH-6.5 for the error path |
  | three streams of the slab stepper (`lib.rs:1678-1728`) | cudarc orders streams by each buffer's last reader and last writer | right by reading, with one hidden dependency: two streams read `dubuf`, and only the last reader is remembered; the next upload is safe because `ubuf` is uploaded first (1693, then 1695). Swapping these two lines would make a race that no test shows |
  | HIP (`hip.rs`) | one stream for everything, a wait after each host copy, card 0 only | right by reading; freeing relies on `hipFree` waiting for the device (from memory, not looked up) |
  | `Send`/`Sync` for device types | the driver's calls may come from any thread | right for one card |

## Tests: what they would not catch

- An observer with `needs()` on a star run on the card: none exists (GPH-1).
- A NaN on one side of a "largest difference" that starts at 0.0 (GPH-2).
- A missing wait between streams of one card: the emulated card returns the same stream for `new_stream()` and ignores events (`emulate.rs:87-89, 751-760`), so the slab stepper's order is never tested.
- Out of memory on one card: the emulator has a limit only for cards opened with `open_card`.
- A failing copy or launch: only the failure ring has such a test. The injection used here is a few dozen lines in the emulator; a whole round took 3 to 46 s.
- Wrong lengths: the emulator could be run with the address checker in CI; a slab run took 57 s.

## Rewrite notes

**Today** (without tests): 9,900 lines in the files above, of them about 7,000 for the steppers with their buffers, uploads and downloads: `fluid_tree.rs` 2,430, `lib.rs` 2,330, `refine_tree.rs` 560, `gh.rs` 540, `fluid.rs` 440, `cosmology.rs` 350, `refine.rs` 310.

**One owner for buffers.** `Store { slots, pool, plan }`; a slot has an id, a length from one table (the same function as the forecast), a place (card, host, none) and which copy is current. Making, freeing, growing and moving go through it, so "free first" (GPH-4), exact forecasts and errors with the right kind are each written once. The store knows which host copy is old, so `sync(need)` can hand out a view of only what was fetched, and GPH-1 no longer compiles or stops with a message.

**Launches as data.**
```rust
enum Arg { Read(Id), Write(Id), ReadWrite(Id), Int(i32), Long(i64), Real(f64) }
enum Op  { Launch { kernel: Kernel, args: Vec<Arg>, points: usize }, Copy { from: Id, to: Id }, Swap(Id, Id), ToHost(Id), ToCard(Id), Wait }
fn step_ops(tree: &Layout, physics: &Physics, dt: f64) -> Vec<Op>;   // pure: counted, printed and compared without a card
fn run(ops: &[Op], store: &mut Store, card: &Card) -> Result<Flags, CardError>;
```
The kernels' parameter lists are parsed once from the source (the emulator does it already): number, kind and `const` are checked when the list is made. Reads and writes then come from `const`, and the hand-written lists for RAM expansion (`OWN_STEP`, `WINDOWS`, `RESTRICTED`, `OWN_REGS`, `UP_REGS`, `fluid_tree.rs:113-119`, and each `bring`) go.

**One path for residency.** "Without RAM expansion" is the plan with every box on the card. The project's test GR34 already shows that this plan gives the same bits and copies nothing; the 24 places in `fluid_tree.rs` that ask for `tiers` go. `tiers.rs` (360 lines) and `residency.rs` stay nearly as they are.

**Delete:** `refine.rs` (no run path, C-28), `refine_tree/parts.rs`, one of two `slabs()`, three NewRad weight loops down to one, the per-system uploads, downloads and recursions. **Keep:** all kernels, `device.rs`, `hip.rs`, `kernel_set!`, the emulator with NaN in reused buffers, the order of the budget sums. My estimate, not a count: 3,000 to 3,500 lines instead of 7,000.

**Risk:** the order of operations must stay, for equal bits. Do it system by system (vacuum tree first), old and new side by side on the emulator until the lists of operations and the bits agree. Results do not change; speed must be measured on a card.

## Performance

Left to the lead, as agreed. One count from before that decision (emulated, vacuum, 3 levels of 33^3, one coarse step with tracking): 59 launches, 13 whole-state copies on the card, 3 blocking reads of the shift.

## Not checked, open questions

- A real card, CUDA or HIP; Windows; whether CUDA frees page-locked memory safely during a copy.
- `eos.rs`, `poisson.rs`, `proca.rs`, `complex_scalar.rs`, `superradiance.rs`, `gpu/tests`, `gpu/examples`, `tools/memory-check.sh`: not read, apart from searches for `unsafe`, launches and dropped errors.
- Injected errors: not for M1, leakage, the field, the failure ring, sGB and the cosmological stepper. Address checker: not for leakage.
- Under the address checker the memory test passed after 57 s, but its process had not ended after 118 s. Without the checker it did not finish in 118 s either, on a busy machine. Not looked into.
