# 7. The path from today's code to the target

**Nothing here is approved. Every step needs the Author's yes for its ID before you start it (rule zero,
`00_START_HERE.md`). A yes to one step is not a yes to the next.**

I looked at the code as if I had to write it again from nothing. My advice is still **not to start from an empty folder**. The point
functions, the initial data, the wave extraction and the checks hold a lot of hard-won knowledge (see `08_keep.md`), and
the golden digests make it possible to exchange the structure under them piece by piece with proof that nothing changed.
What should be written again is the structure: grids, steppers, card code, run layer. The physics should be moved into it.

## 7.1 Rules for every step

1. **Ask first.** Use the question in `01_questions.md`. Write the answer and the date next to the ID.
2. **Check first.** The review describes commit `343083a0` (program code of 0.15.0). Confirm on today's code that the evidence still holds; if not,
   report that instead of implementing.
3. **One step, one branch, one kind of change.** Either the code moves (every bit stays) or a result changes (with a written
   expectation, committed before the run). Never both.
4. **Remove what is replaced in the same change.** A step that leaves two versions behind is not finished.
5. **Measure before and after** where speed is touched. Performance must not get worse. A real card is needed for the
   card steps; the emulator proves the bits, not the speed.
6. **Each step is useful alone**, so the work can stop after any of them.

## 7.2 Phase 0: the net (no change to the solver)

| Step | ID | What | Done when |
|---|---|---|---|
| 0.1 | RW-1 | Reference points for every system (5.3) | the file is tested on the Rust functions and on the emulated kernels; all 15 wrong versions of SPT-5 fail |
| 0.2 | RW-2 | The emulated card in the automatic checks | a changed sign in any kernel fails a pull request |
| 0.3 | RW-3 | Short default tests per system, tests from run files with default settings | the surviving planted faults of `evidence/test-quality/` that matter are caught |
| 0.4 | RW-4 | One judge library | missing, cut and NaN files end with an error |

## 7.3 Phase 1: confirmed defects

`02_findings.md` lists them by severity. They are independent of each other and of the rewrite. Ask for each one, or for a
group ("all findings marked *code only, effort S*").

## 7.4 Phase A: new structure, same bits

The order follows the benefit for users and keeps the riskiest parts late.

| Step | ID | What | Replaces | Gate | Effort |
|---|---|---|---|---|---|
| A1 | RW-5a | The Z4c family as point functions over a scalar type; the processor runs generated vector code | the pointwise text of `z4c.rs`, the loop of `Z4cGrid::rhs` | golden digests; reference points; 0 bits different for all option sets; faster per core (measured: 2.7 times without vectors, 4.5 to 6.8 times with them) | M |
| A2 | RW-5b | The kernel text of the Z4c stage from the same source | the right-hand side in `z4c.cu` | bits equal on the emulator and on a real card; **speed on a real card at least as before**, else keep the hand-written kernel | M |
| A3 | RW-6a | The plan of a step, its checker, one executor for the processor; first generalized harmonic and scalar Gauss-Bonnet, then the vacuum tree | recursions in `gh/tree.rs`, `refinement.rs`, `refinement_tree.rs` | golden digests; the checker finds every planted schedule fault | M |
| A4 | RW-7 | Positions as whole numbers | tolerances and exact comparisons of positions | golden digests; property test with random layouts | M |
| A5 | RW-6b | The same plan for one card | recursions in `refine.rs`, `refine_tree.rs`, `refine_tree/parts.rs`, `gh.rs` | bits; memory and speed on a real card | L |
| A6 | RW-6c | Several cards as executors of the same plan | recursions in `multi/tree.rs`, `multi/parts.rs`; the planted faults inside the stepper | random trees on 1 to 8 emulated cards (the probe exists in `evidence/multi/`), the cut, stalled and damaged connection (`cut_fuzz.sh`, `link_case.sh` there); stars with random cuts, which nothing tests today | L |
| A7 | RW-6d | The fluid in the same plan: fluxes, flux correction, substeps | recursions in `fluid_tree.rs` (processor and card), `multi/star.rs` | golden digests of stars and magnetised stars | L |
| A8 | RW-5c | The remaining physics as point functions: fluid, magnetised fluid, equations of state, generalized harmonic, scalar Gauss-Bonnet, neutrinos, matter fields | the other kernels | as A1, A2, system by system | L |
| A9 | RW-8 | One visitor for state | save, restore, upload, download, compare, memory formulas per system | checkpoints readable both ways during the change | M |
| A10 | RW-9 | Observers on a sampler | `SystemView` and its `match` arms | output files equal | M |
| A11 | RW-10 | The run file from one key table; one function for start, resume and branch | parser, `no_effect`, documentation of keys, six start sequences | every run file of the repository upgrades and gives the same identity and results | L |
| A12 | RW-13 | One object for the initial data; its report of asked-for and obtained masses comes first and alone | the `match` over kinds of data in five places | the bits of every initial state; the report on every run file of the repository | M (the report: S) |
| A13 | RW-11 | Crates by layer | `use crate::run` in physics modules | the workspace builds; the stable interface unchanged | M |
| any time, best first | RW-15 | The edge of a refined box, interpolated once per step of its parent and in parallel; about 40 lines on the processor, two short kernels on the card | `Refined::fill_band`, `rf_fill_band` | golden digests; bits on the emulated card; a whole run timed on 1, 4 and 8 threads and on a real card | S |
| any time | RW-14 | The card's memory: first the stress-energy once per card and shared work arrays for all boxes, which need nothing else; the rest follows from A5 | copies that nobody reads; at the end the formulas of `residency.rs` | card and processor equal in every bit; the test `fluid_memory_is_the_allocations` with the new numbers; memory and time of a star run on a real card | M, the rest L |

A11 is the one step with a date: format 4 is decided for 0.16 (D65, D86), and it is the last time that breaking changes are
free. If only one structural step is taken before 1.0, take this one together with A9, because 1.0 must read checkpoints
from 0.16 on.

A1 and A3 have running prototypes in `evidence/`. They are prototypes: they prove that the idea holds on the real
equations, and they are not written to be merged.

## 7.5 Phase B: better numerics, one at a time

These change results. Each needs its own question, its own expectation and its own digests. The evidence is in
`04_numerics.md`.

| Step | ID | Expected effect, to be written into the plan before the run | Must not change |
|---|---|---|---|
| B1 | RW-21 | the hole at rest keeps its mass and constraint with default settings, to 100 M | runs with `fixed`; every other system |
| B2 | RW-23, RW-24 | the echo of a lapse wave falls by a factor of 10 or more with harmonic slicing; no NaN at χ ≤ 0 | runs with 1+log slicing and without matter fields: same bits |
| B3 | RW-20 | force imbalance of the star at rest 80 times smaller at h = 0.5 (WENO-Z); mean shift of the central density at least 5 times smaller with WENO-Z | vacuum: same bits |
| B4 | RW-22 | order 4 at interfaces that move; nothing visible at today's resolutions | one grid without refinement: same bits |
| B5 | RW-25 | GP4 on the RTX 4090 falls by about a fifth; rounding error of a rate unchanged within 5 % | convergence tests, reference points (RW-1); all digests change in the last digits only |
| B6 | RW-26 | instructions per point 5,941 to 4,317, time in proportion on consumer cards; only after A2 and only if the Author reopens the decision of 13 December | card and processor equal in every bit |
| any time | RW-27 | each default alone. `gradient`: a gauge wave leaves no field; the star at rest and a binary as before within the marks of `plan_options.md`. Spectral solver: the mass of R1's data 0.99570 to six digits at every spacing. Formula: the marks of `plan_waves_default.md`, met on 24 December | run files that name the setting: same bits |

B3 before the next judged star or merger, because it removes a known error of the size of the marks. B4 only after A3, where it is a change of one operation.
B5 is best taken together with the first of B1 to B4 that is accepted, because then the golden digests are renewed once and not twice (keep the two effects apart in the plan: first B5 alone, whose expectation is
"last digits only", then the other).

## 7.6 When to stop

- A gate fails and the reason is not found within the planned effort: stop, report, keep the old code.
- A card step is slower on a real card: keep the hand-written version for that kernel and say so.
- The Author says no, or does not answer: the step does not happen. Silence is a no.
