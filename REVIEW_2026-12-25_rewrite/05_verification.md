# 5. Verification: what a rewrite needs before its first line

**Nothing here is approved. Ask the Author before you implement any part of it (rule zero, `00_START_HERE.md`).**

A rewrite is only as safe as the tests that judge it. This chapter says what today's tests catch, what they miss, and
what to add first. None of it changes a result of the solver.

## 5.1 What exists, and what each kind of test can say

| Kind | What it proves | What it cannot say |
|---|---|---|
| Golden digests (`solver/tests/golden*`, 22 cases on the card) | not one bit has changed | whether the old bits were right |
| Processor against card, bit for bit | the two writings agree | whether both are wrong |
| Unit tests of the equations | right on the solutions used, usually exact solutions that satisfy the constraints | wrong constraint terms, wrong signs of terms that vanish there |
| Convergence tests | the order | an error that converges at the right order; most of these tests are `#[ignore]`d |
| Physical checks against published numbers | the whole chain | which part is wrong |

The baseline is healthy: on this machine all 559 default unit tests of the core of the 0.15 candidate pass (51 more are ignored), in 202
minutes of processor time.

## 5.2 What the tests miss: planted faults

485 faults were planted into the core, each switchable by itself; for each one the unit tests that reach its line were run. **The campaign was
stopped after 62 faults**, which lie in the spacetime, generalized harmonic, Gauss-Bonnet and cosmology files, so the numbers say nothing about the other parts.

| | Faults |
|---|---|
| found by a test | 52 |
| all tests that reach the line pass | 4 |
| not found before the time limit of 150 s, some tests left out | 5 |
| no test reaches the line | 1 |

The four that pass: a sign in the determinant of the far metric (`spacetime/adm_far.rs:18`), a sign in the place of a child box (`spacetime/gh/tree.rs:337`), the time after a resume
(`spacetime/gh/run.rs:429`) and the condition for the shift term (`spacetime/gh/run.rs:70`). A fault that passes can also be harmless; these four were not looked at one by one.
`evidence/test-quality/campaign.py faults JOBS` goes on where it stopped, in the build described there.

A second, smaller experiment on the equations themselves gives the reason. Fifteen wrong versions of the Z4c, CCZ4 and Z4cc
right-hand sides (a sign or a factor in a constraint term) were run against the 11 unit tests of `z4c.rs`: **all 15
pass** (SPT-5). The two tests of the damped-wave gauge of the generalized harmonic system pass with the
gauge's sign reversed (GSC-4).

## 5.3 First step: independent reference points for every system

*Recommendation RW-1. Changes no result. Effort: S per system.*

Take random points with random fields and derivatives, off the constraint surface, compute the right answer with a program
that shares nothing with the solver, in high precision, and store points and answers as a small data file. Test the Rust
functions, every vector width, the generated or hand-written kernel (with the emulator) against the file. The run
time is milliseconds, and an error in a term that vanishes on every exact solution is found.

This review has already done it once for the systems below. The programs are in `evidence/`; what is missing is the data
file and the test.

| System | Independent program | Points | Largest relative difference |
|---|---|---|---|
| Z4c, CCZ4, Z4cc, BSSN | physical equations with exact derivatives of random polynomials, changed to the code's variables by the chain rule | 8,064 cases | 4e-13 |
| Generalized harmonic | own geometry from random metrics and their second derivatives; the result must satisfy Einstein's equations plus the damping terms | 400 | 1.4e-15 |
| Scalar Gauss-Bonnet | own field equations from the variation of the action, sign and factor fixed by the Bianchi identity | 400 | 3.6e-15 (tensor), 2.5e-15 (scalar) |
| Relativistic fluid (Valencia form) | fluxes, sources, speeds, stress-energy | 2,000 | 2.3e-13 |
| Radiation fluid, gravitational-wave spectrum (cosmology) | own stress-energy; own polarisation sums | 262,440 modes | 1.1e-14; 9e-16 per bin |
| Bowen-York curvature | closed formula; linear and angular momentum on spheres | 200 | 4.1e-16 |

This is the "independent reading of the right-hand sides" that the project asked for (PLAN-9, D71 point 3). It found
no error in the equations at a point. The defects found by this review lie elsewhere: at boundaries, in options, in the
handling of files, and in what happens when something is missing.

## 5.4 Second step: make the machine that has no card test the card's code

*Recommendation RW-2. Changes no result. Effort: S.*

No automatic check runs any kernel or any of the about 22,900 lines of card code (VER-10 of 23 December; `ci.yml` never passes
`--features emulate`). The emulator exists, compiles the same kernel text with `g++`, and needs no card. The time of the whole set on this machine was not measured to the end (8 of 367 tests were timed, all passed).

**Compare operations, not only numbers.** Today's tests compare processor and card on chosen states. This review compiled the hand-written Z4c kernel with a number
type that remembers how each result was made, did the same with the Rust text, and compared the two histories: that proves equality for all numbers on a branch, not for some. It
needs `g++` and no card, takes about 40 s for all 768 combinations of options, and reports two exchanged terms that change last bits only. The programs are in
`evidence/kernels/` (`onesource/src/tape.rs`, `tape.h`). They would make a good test for every kernel (part of RW-2 or RW-5a, as the Author likes).

**Check the card's compiler too, without a card.** The emulator compiles the kernel text with a processor's compiler, so it cannot say what NVIDIA's compiler makes of it. This review let the project's own emulated tests run with
the kernels as NVIDIA's compiler made them: its output (PTX) is translated to C, instruction by instruction, and put in the emulation's place (`evidence/lead/ptx/`, about 270 lines of Python). The stage kernel of Z4c and a coupled star on three levels give the processor's
values in every bit (0 of 437,500 per step, 0 of 2,133,475, 0 of 1,445,975 differ). So the device compiler keeps the order of the operations and adds no fused ones, at least up to PTX; the last step, made by the driver, is not covered. NVIDIA's compiler is a
Python package that needs no card, so this could be a weekly check.

**Several cards.** 1,731 random trees on 1 to 8 emulated cards agree with the processor in every bit. The project's tests use fixed layouts. Twenty random ones, with the seed printed, are a test of one minute.

What no emulator can show:

- the width of `long` on Windows (KRN-1): a test that forbids a bare `long` in kernel texts takes care of it;
- the card's own mathematical library (KRN-5);
- races between threads, and a wait that is missing between two streams of one card: the emulated card hands out the same stream for all (`gpu/src/emulate.rs:87-89`). Exchanging two lines of the slab stepper (`gpu/src/lib.rs:1693` and `:1695`) would make a race that no test shows.

## 5.5 Third step: tests of the parts, by default

*Recommendation RW-3. Changes no result. Effort: M.*

- One short convergence test per system and per transfer operator that runs by default, in one or two dimensions where the
  equations allow it, a few seconds each. Today's long versions stay for releases.
- Tests start from a run file with **default settings**. The long-time test of a black hole in the generalized harmonic system sets its
  own boundary; with the defaults of the run file it fails by a factor of 100 (GSC-1, GSC-3).
- Every key of the run file has a test that shows an effect on the result (the check `no_effect.rs` lists exceptions by
  hand).
- The plan of a time step has a checker (3.4), and a schedule with one operation removed must fail.
- Stop and resume: today's tests compare the rows of the output, not the state. `[checkpoint] keep_last` allows more: compare every section of the last checkpoint of the resumed and the straight run, for every run file in `runfile/every_key/` that
  needs no data file. The probe in `evidence/run/` does it in about 100 lines and found no difference.
- A system that does nothing, run for a million steps through the driver (0.3 s), with the spacing of the output rows checked (RUNL-5); writers that fail in the middle (RUNL-9).
- Upper limits for orders of convergence: 41 criteria in 23 test files ask only for "order at least x". An order far above the scheme's comes from errors that cancel, and should be looked at.
- Fuzzing of every reader: run files, checkpoints, tables, LORENE and FUKA files, messages between computers. What this review did in this direction is in `subsystems/`; the link between two computers was cut at 120
  random places and always ended with an error that names the other side, with no wrong number.

## 5.6 Fourth step: judges that cannot pass by accident

*Recommendation RW-4. Changes no result; some published statements change. Effort: S.*

The programs that compare results with the marks are the last link of the chain, and they accept too much. Repeated:

- `verification/ten-checks/scripts/judge.py` with an **empty folder** prints "marks: 0 pass, 0 fail" and ends with code 0;
- with invented good data and one planted fault at a time it catches none of 16: all CCZ4 files missing, runs cut at T = 101, NaN from T = 500 on, an error of a million, a
  wave that runs the wrong way (VRF-A, VRF-B);
- by the plan's own definition of a crash, CCZ4 misses rows 4 and 6 at the coarsest grid, and the page says "passed" (VRF-C);
- most judges end with code 0 when a check fails (VRF-D).

The published verdicts were made with all files present. All 458 stored verdict lines (ten checks, new checks, blind checks) were computed again from the numbers printed beside them and agree, and no mark was widened without a word. Three published statements need a
second look by the Author: VRF-C (rows 4 and 6 at the coarsest grid), VRF-G (the memory of the waves, judged at one sphere where the plan asked for both) and VRF-H (row 5).

One judge library should replace the separate scripts: marks as data (name, quantity, window, bound, source, date of the commit
that fixed it), and four possible verdicts: passed, failed, **missing**, **not finite**. Anything but "passed" ends with a non-zero
exit code. The library has a self-test with cut, empty, swapped and NaN files, as `blind-checks-0.15/test_judge.py` has
today (4,163 cases, none wrong): keep that one as the model. `subsystems/verification.md` has a proposal for the file format of the marks and 16 cases for the self-test.

## 5.7 During the rewrite

- Phase A of `07_migration.md` moves code only. The golden digests, the comparison with the card and the reference points
  must stay equal at every commit. One changed bit stops the step until it is explained.
- Phase B changes results on purpose, one change at a time. Each has a written expectation (what improves, by how much, what
  must not change), committed before the run (D53, D81), and new digests only after the Author has agreed.
- Never repair a physical check by changing its mark.
