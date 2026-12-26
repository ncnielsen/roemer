# 1. Questions for the Author

**Status of every entry below: NOT APPROVED.** Ask the Author the question of an entry and wait for the answer before you change
anything because of it (rule zero, `00_START_HERE.md`). A yes counts for the entry it names and for no other. No answer is a no.

How to use this page: pick what the Author is interested in, check that the evidence still holds on the current code, ask the
question in your own words or as written, and note the answer with its date in the last column of your own copy of the table.

## Overview

| ID | Recommendation | Results change? | Speed | Effort | Needs first |
|---|---|---|---|---|---|
| RW-1 | Independent reference points for every system of equations | no | none | S per system | nothing |
| RW-2 | Run the card's code in the automatic checks, with the emulator | no | none for users; more minutes of the automatic checks (measured time in 5.4) | S | nothing |
| RW-3 | Short tests that run by default, from run files with default settings | no | none | M | nothing |
| RW-4 | One judge library that cannot pass by accident | texts or judges | none | S to M | nothing |
| RW-5a | The Z4c family as point functions over a scalar type; vector code on the processor | no | processor: 3 to 7 times faster right-hand side | M | RW-1 |
| RW-5b | The card's Z4c kernel from the same source | no | must be measured on a real card; no card was available here | M | RW-5a, RW-2 |
| RW-5c | The other physics as point functions | no | processor: 2 to 5 times, measured for GH and sGB only | L | RW-5a, RW-5b |
| RW-6a | The time step as a list of operations: processor | no | not slower (prototype timed under load only) | M | RW-1 |
| RW-6b | The same list for one card | no | must be measured on a real card | L | RW-6a, RW-2 |
| RW-6c | Several cards and two computers as executors of the same list | no | must be measured on real cards | L | RW-6b |
| RW-6d | The fluid in the same list | no | must be measured | L | RW-6a, RW-6b |
| RW-7 | Positions as whole numbers | no | none | M | RW-6a |
| RW-8 | One visitor for the state of a system | no | none | M | nothing |
| RW-9 | Observers that ask a sampler | no | faster observers | M | nothing |
| RW-10 | The run file from one table of keys, and one start, resume and branch | no | none | L | nothing |
| RW-11 | Crates by layer | no | shorter builds | M | RW-9, RW-10 |
| RW-12 | Extensions as point functions | no | extensions reach the card | M | RW-5b, RW-6b |
| RW-13 | One object for the initial data, which reports what was obtained | no | none in the evolution; imported data need less memory while they are read | M | nothing |
| RW-14 | The card's memory by lifetime: a buffer exists only while somebody reads it | no | less work in copies, sums, bands and restriction of stars; one more evaluation of the cells' metric per step; must be measured on a card | M for the first two steps, L for all | nothing |
| RW-15 | The edge of a refined box: interpolated once per step of its parent, and in parallel | no | processor: 1.7 times on one thread for small boxes (measured), about 2.5 times on 4 threads for the reference binary (calculated from the profile); RTX 4090: a coarse step of the reference binary about 1.2 times faster, calculated from the project's own timing and the counts; for stars the filling holds half of all double-precision instructions of a step, so the gain should be larger there | S | nothing |
| RW-20 | The metric at cells and cell faces by fourth-order interpolation | **yes** | about 0 to 50 % more time in the fluid part on the processor without vectors; must be measured on a card | M | RW-1 |
| RW-21 | The outer band of generalized harmonic runs | **yes** | none | S to M | nothing |
| RW-22 | Refinement interface: the Runge-Kutta scheme's own interpolation in time | **yes** | less memory; time must be measured | M (after RW-6a), L before | RW-6a |
| RW-23 | Boundary speed of the lapse from the slicing | **yes** | none | S | nothing |
| RW-24 | The same floor for the conformal factor in the matter terms | **yes** | none | S | nothing |
| RW-25 | No division by a number that is the same at every point | **yes** | RTX 4090 and similar: the stage kernel up to 1.2 times faster, by counting; processor about 1.15 times, measured; nothing expected on data-centre cards | S | RW-1 |
| RW-26 | Fused operations written in the source, the same on the processor and the card | **yes** | RTX 4090 and similar: up to 1.8 times faster together with RW-25, by counting; processor: nothing | S after RW-5b | RW-5a, RW-5b, RW-25 |
| RW-27 | Defaults: the better of two ways that are already in the code | **yes** | none (the spectral solver takes the same time, measured) | S for each | nothing |

## What to ask first

There are far too many entries to ask about them all. This is the order in which the reviewer would ask, one message per line, each with the question from below or
from `02_findings.md`. Stop when the Author says so; the order is an opinion, not a plan.

| | Ask about | Why now | IDs |
|---|---|---|---|
| 1 | The metric that a star on refined boxes feels | The project is testing an option for it (D104) on one level, where it helps; on boxes it does harm, and the better way is eleven times better there | HYD-1, RW-20 |
| 2 | Published verdicts that do not hold | 0.15.0 is out, and its pages say "passed" where the plan's own marks are missed or the judge does not look. Texts and one judge, no solver code | VRF-C, VRF-H, VRF-A, VRF-B |
| 3 | Ordinary settings that give a wrong result without a message | Six single defects, six separate questions: a compact star comes back as another star; the mass of moving or spinning holes is wrong by up to 0.6 %; cold matter with a nuclear table is deleted; two systems compute wrong numbers on Windows; a hole at rest is spoiled by the default edge; a magnetised run makes a field at its edge | IDA-2, IDA-1, HYD-2, KRN-1, GSC-1, MAG-1 |
| 4 | The causes of three failed checks | Found from the project's own stored numbers; three short texts, and one run of 13 minutes on a card that would confirm the second | VRF-K, GSC-14, GSC-15 (chapter 9) |
| 5 | The net | Wrong signs in the equations pass the tests of today. Everything later depends on this | RW-1, RW-2, RW-4, RW-3 |
| 6 | Speed that costs nothing | Tried, every bit the same: the edge of refined boxes once per step of the parent. The second one changes last digits | RW-15, RW-25 |
| 7 | Format 4 | It is decided for 0.16 and is the last free breaking change: one table of keys, and a report of the masses that the initial data really have | RW-10, RW-13 |
| 8 | A new structure | Only if the Author wants to go that way. Both beginnings have a running prototype | RW-6a, RW-5a |


Effort: S = up to a day, M = some days to two weeks, L = several weeks, for one experienced person or assistant, tests included. These are estimates.

## A. The net: before anything else

### RW-1. Independent reference points for every system of equations

- **What:** A small data file per system: random points off the constraint surface, with the right answers from a separate high-precision program. The Rust functions and the emulated kernels are tested against it (milliseconds).
- **Why:** 15 of 15 wrong versions of the Z4 right-hand sides pass all unit tests today (SPT-5); a wrong sign in the damped-wave gauge passes its two tests (GSC-4). The programs that compute the answers already exist in `evidence/`.
- **Results:** every result keeps its bits. **Speed:** none. **Effort:** S per system.
- **Decisions and earlier IDs it touches:** answers PLAN-9 and D71 point 3.
- **More:** 05_verification.md, 5.3. **Findings it would settle:** GSC-4, SPT-5, MAG-7, ANA-7, GSC-9.

> **Question to the Author:** May I add reference points computed by an independent program as tests for the right-hand sides (Z4c, CCZ4, BSSN, generalized harmonic, scalar Gauss-Bonnet, fluid)? No solver code changes.

### RW-2. Run the card's code in the automatic checks, with the emulator

- **What:** One more job in `ci.yml`: the tests of the crate `gpu` with `--features emulate`.
- **Why:** No automatic check runs a kernel or any of the card's host code (VER-10). The emulator exists and needs no card.
- **Results:** every result keeps its bits. **Speed:** none for users; more minutes of the automatic checks (measured time in 5.4). **Effort:** S.
- **Decisions and earlier IDs it touches:** the limit on minutes of the automatic checks (note in `ci.yml` of 17 December).
- **More:** 05_verification.md, 5.4. **Findings it would settle:** TLS-14.

> **Question to the Author:** May I add a job with the emulated graphics card to the automatic checks? It uses more of the monthly minutes; I would put it in the weekly run and in pull requests that touch `gpu/`.

### RW-3. Short tests that run by default, from run files with default settings

- **What:** One short convergence test per system and transfer operator, and one long-time test per system that is built from a run file with every key at its default.
- **Why:** The tests of a resting black hole in the generalized harmonic system set their own boundary; with the default of the run file the same hole is spoilt within 15 M (GSC-1, GSC-3).
- **Results:** every result keeps its bits. **Speed:** none. **Effort:** M.
- **More:** 05_verification.md, 5.5. **Findings it would settle:** GSC-3.

> **Question to the Author:** May I add short default tests (a few seconds each) that start from run files with default settings?

### RW-4. One judge library that cannot pass by accident

- **What:** One Python module with the marks as data and four verdicts: passed, failed, missing, not finite. Anything but passed ends with a non-zero exit code. The existing judges become lists of marks.
- **Why:** The judge of the ten checks says "0 pass, 0 fail" and ends with code 0 when there are no files at all, and accepts cut runs, NaN and errors of a million (VRF-A, VRF-B).
- **Results:** no solver result changes; texts, judges or published statements do. **Speed:** none. **Effort:** S to M.
- **Decisions and earlier IDs it touches:** D53, D81 (marks before runs) stay as they are.
- **More:** 05_verification.md, 5.6. **Findings it would settle:** VRF-A, VRF-B, VRF-C, VRF-D, GPH-2, VRF-G, VRF-H, VRF-I, TLS-5, TLS-9, VRF-E, VRF-J.

> **Question to the Author:** May I replace the separate judge scripts by one library that treats missing, cut and NaN data as failures, and run all stored results through it again? Published verdicts may change; I would show you each change before touching a page.

## B. New structure, same results

### RW-5a. The Z4c family as point functions over a scalar type; vector code on the processor

- **What:** The equations are written once in Rust over a type that can be a number, a group of 4 or 8 numbers, or a recorder that prints the operations.
- **Why:** Measured on this code's own equations: the same bits, and 2.7 times (no vectors), 4.5 times (4 lanes) to 6.8 times (8 lanes) faster per core.
- **Results:** every result keeps its bits. **Speed:** processor: 3 to 7 times faster right-hand side. **Effort:** M.
- **Needs first:** RW-1. **Decisions and earlier IDs it touches:** revises C-39.
- **More:** 03_architecture.md, 3.3. **Findings it would settle:** SPT-7.

> **Question to the Author:** May I move the Z4c, CCZ4 and BSSN right-hand sides to point functions over a scalar type and switch the processor to generated vector code, with every golden digest unchanged?

### RW-5b. The card's Z4c kernel from the same source

- **What:** The recorder prints the C text of the kernel. The hand-written kernel stays until the generated one is at least as fast on a real card.
- **Why:** 6,767 lines of kernels repeat Rust physics by hand; `gpu/src/lib.rs` changes with `z4c.cu` in 88 % of its commits.
- **Results:** every result keeps its bits. **Speed:** must be measured on a real card; no card was available here. **Effort:** M.
- **Needs first:** RW-5a, RW-2. **Decisions and earlier IDs it touches:** revises C-39.
- **More:** 03_architecture.md, 3.3. **Findings it would settle:** KRN-1.

> **Question to the Author:** May I generate the Z4c kernel from the Rust source and compare its speed with the present one on your card? I would replace the present one only if it is not slower and you agree.

### RW-5c. The other physics as point functions

- **What:** Fluid, magnetised fluid, equations of state, generalized harmonic, scalar Gauss-Bonnet, neutrinos and matter fields, one system at a time.
- **Why:** As RW-5a and RW-5b. For generalized harmonic a rearranged right-hand side with the same bits is 5.2 times faster (GSC-6).
- **Results:** every result keeps its bits. **Speed:** processor: 2 to 5 times, measured for GH and sGB only. **Effort:** L.
- **Needs first:** RW-5a, RW-5b.
- **More:** 03_architecture.md, 3.3. **Findings it would settle:** GSC-6, MAG-6, KRN-2, KRN-3.

> **Question to the Author:** Which system should move to point functions next? I suggest the fluid first, because it is the part that changes most often.

### RW-6a. The time step as a list of operations: processor

- **What:** A function makes the list of operations of a coarse step from the layout; one executor runs it; a checker proves that nothing is missing or misplaced. First the generalized harmonic tree, then the vacuum trees.
- **Why:** The recursion over the levels is written 12 times. A prototype gives the same bits as both of today's trees, and its checker finds all 470 harmful of 483 planted schedule faults.
- **Results:** every result keeps its bits. **Speed:** not slower (prototype timed under load only). **Effort:** M.
- **Needs first:** RW-1. **Decisions and earlier IDs it touches:** C-28, C-29.
- **More:** 03_architecture.md, 3.4. **Findings it would settle:** RUNL-5, SPT-8.

> **Question to the Author:** May I replace the three recursions of the processor's vacuum and generalized harmonic trees by one list of operations with one executor, same bits?

### RW-6b. The same list for one card

- **What:** One executor for a card; the four one-card recursions and the copy for measuring times go.
- **Why:** As RW-6a; generalized harmonic and scalar Gauss-Bonnet then get merging boxes without new code.
- **Results:** every result keeps its bits. **Speed:** must be measured on a real card. **Effort:** L.
- **Needs first:** RW-6a, RW-2. **Decisions and earlier IDs it touches:** C-18 to C-22.
- **More:** 03_architecture.md, 3.4. **Findings it would settle:** GPH-3.

> **Question to the Author:** May I move the one-card steppers to the same list of operations? I need runs on your card to prove speed and memory.

### RW-6c. Several cards and two computers as executors of the same list

- **What:** `gpu/src/multi/` is the best starting point: it already plans per level and exchanges buffers. Its planted faults and time model become functions of the list.
- **Why:** Every system then runs on several cards. Today only the vacuum tree and the star do. The code for several cards has 10,696 lines without tests and the one-card drivers beside it 4,062; by the reviewer's design about 5,500 lines would do both.
- **Results:** every result keeps its bits. **Speed:** must be measured on real cards. **Effort:** L.
- **Needs first:** RW-6b. **Decisions and earlier IDs it touches:** D86 (several cards in 0.16).
- **More:** 03_architecture.md, 3.4 and 3.5. **Findings it would settle:** MUL-1, KRN-6, MUL-8.

> **Question to the Author:** Do you want the several-card work for 0.16 to be built on the list of operations from the start, or finished in its present form first?

### RW-6d. The fluid in the same list

- **What:** Fluxes, flux correction and substeps of the fluid become operations; the recursions of the fluid trees go.
- **Why:** `fluid_tree.rs` (processor and card) and `multi/star.rs` repeat the vacuum tree's recursion with additions.
- **Results:** every result keeps its bits. **Speed:** must be measured. **Effort:** L.
- **Needs first:** RW-6a, RW-6b.
- **More:** 03_architecture.md, 3.4. **Findings it would settle:** HYD-7.

> **Question to the Author:** May I move the fluid trees to the list of operations after the vacuum trees have run on it for a release?

### RW-7. Positions as whole numbers

- **What:** Boxes are placed in whole units of their level's spacing; lengths appear in one function.
- **Why:** Absolute tolerances of 1e-12 refuse correct layouts when the outer half-width is 30,000 or more, and exact comparisons of floating-point origins decide what is copied.
- **Results:** every result keeps its bits. **Speed:** none. **Effort:** M.
- **Needs first:** RW-6a. **Decisions and earlier IDs it touches:** C-30.
- **More:** 03_architecture.md, 3.5. **Findings it would settle:** IDA-3, FLD-1, MSH-8.

> **Question to the Author:** May I change the storage of box positions to whole numbers, with the run-file keys unchanged?

### RW-8. One visitor for the state of a system

- **What:** Each system names its arrays once; save, restore, upload, download, compare, finite check and memory count are visitors.
- **Why:** Six systems write these by hand today, and a field that is saved but not restored would only show in a resumed run.
- **Results:** every result keeps its bits. **Speed:** none. **Effort:** M.
- **Decisions and earlier IDs it touches:** D65 (1.0 reads checkpoints of 0.16 and later): do it before 0.16.
- **More:** 03_architecture.md, 3.6. **Findings it would settle:** RUNL-10.

> **Question to the Author:** May I introduce one description of the saved state per system before the checkpoint format is fixed for 1.0?

### RW-9. Observers that ask a sampler

- **What:** An observer asks for physical quantities at places and never sees a concrete tree.
- **Why:** `SystemView` lists concrete systems and about 13 files match over it (C-6). The Weyl scalar is computed in the whole box for one sphere (C-37).
- **Results:** every result keeps its bits. **Speed:** faster observers. **Effort:** M.
- **Decisions and earlier IDs it touches:** C-6, C-37, C-43.
- **More:** 03_architecture.md, 3.7. **Findings it would settle:** RUNL-16, ANA-8, ANA-9, ANA-10, ANA-12.

> **Question to the Author:** May I put a sampler between the observers and the systems, with all output files unchanged?

### RW-10. The run file from one table of keys, and one start, resume and branch

- **What:** Each key is declared once (type, unit, default, range, who uses it, documentation); parser, checks, guide and upgrade come from the table. One function starts, resumes and branches.
- **Why:** Six copies of the start sequence (C-2), five lists of keys (C-9), 9 to 13 files per option (C-8), and the lists do not agree (RUNL-17). Several findings are a check that one of two readers lacks (GSC-2, GSC-8, GSC-12). **A prototype of the table runs** (285 lines): the same verdict as today on 87 of 88 run files, and of 130 changed files it refuses 94 before the run where today's reader refuses 59.
- **Results:** every result keeps its bits. **Speed:** none. **Effort:** L.
- **Decisions and earlier IDs it touches:** D65, D86 (format 4 and last breaking changes in 0.16).
- **More:** 03_architecture.md, 3.8. **Findings it would settle:** GSC-2, RUNL-3, RUNL-14, RUNL-4, RUNL-12, RUNL-17, TLS-3, GSC-8, GSC-12, SPT-1, RUNL-7, RUNL-8, RUNL-15, RUNL-13.

> **Question to the Author:** Shall format 4 be built from one table of keys, with one function for start, resume and branch, in 0.16? It is the last time that breaking changes are free.

### RW-11. Crates by layer

- **What:** Mathematics, physics, mesh, executors, systems, measurement, run layer, programs as separate crates of the workspace.
- **Why:** Every physics module but the mesh uses the run layer today, and the run layer uses all of them (C-14).
- **Results:** every result keeps its bits. **Speed:** shorter builds. **Effort:** M.
- **Needs first:** RW-9, RW-10. **Decisions and earlier IDs it touches:** C-14; the stable interface (D65) must stay.
- **More:** 03_architecture.md, 3.2.

> **Question to the Author:** May I split the core crate into layers once the run layer no longer needs concrete systems?

### RW-12. Extensions as point functions

- **What:** An extension gives point functions and a field list, and runs on every kind of hardware.
- **Why:** Matter models of extensions run on the processor only (C-43).
- **Results:** every result keeps its bits. **Speed:** extensions reach the card. **Effort:** M.
- **Needs first:** RW-5b, RW-6b. **Decisions and earlier IDs it touches:** C-43, D65.
- **More:** 03_architecture.md, 3.3. **Findings it would settle:** FLD-4.

> **Question to the Author:** Do you want the extension interface of 1.0 to accept point functions? If yes, it has to be decided before the interface is frozen.

### RW-13. One object for the initial data, which reports what was obtained

- **What:** The run file is turned once into one object that gives the metric, the matter and the centres at any point, and a report: masses asked for and obtained, solver, error estimate, constraints on every level after one restriction. More than 1 % off is an error unless the kind is declared approximate.
- **Why:** The kinds of data are told apart in at least five places, a star is solved again in ten and a values file read again in four (C-16, C-17). The report would have shown IDA-1, IDA-2 and IDA-5 at the first run.
- **Results:** every result keeps its bits. **Speed:** none in the evolution; imported data need less memory while they are read. **Effort:** M.
- **Decisions and earlier IDs it touches:** C-16, C-17; the keys that go away belong to format 4 (RW-10).
- **More:** 03_architecture.md, 3.8. **Findings it would settle:** FLD-3, IDA-9.

> **Question to the Author:** May I add a report at the start of every run that compares the masses asked for with the masses on the grid, as the first step? It changes no result. The common object for initial data would be the second step.

### RW-14. The card's memory by lifetime: a buffer exists only while somebody reads it

- **What:** Six steps, each useful alone: the stress-energy once per card (MEM-1); one set of work arrays for all boxes by default (the pool of `ram_expansion` exists); of the parent's states only what the child's edge reads; flux registers at the interface only; the Runge-Kutta sum in place; the cells' metric computed again instead of kept.
- **Why:** Memory decides which runs fit on a card. By the project's formula `bns_g2_45km_n96s.toml` needs 57.6 GB after the merger, and on a card of 24 GB it does not run even with everything streamed. The state itself is 5.6 GB. With all six steps the need is about 20 GB, all on the card (calculated, table in 6.5).
- **Results:** every result keeps its bits. **Speed:** less work in copies, sums, bands and restriction of stars; one more evaluation of the cells' metric per step; must be measured on a card. **Effort:** M for the first two steps, L for all.
- **Decisions and earlier IDs it touches:** C-21, C-31; follows by itself from RW-6b, where the list of operations tells how long a buffer is read.
- **More:** 06_performance.md, 6.5. **Findings it would settle:** MEM-1, GPH-4, MUL-7.

> **Question to the Author:** Memory: may I first take the stress-energy out of every copy of a star's spacetime on the card and make the shared work arrays the default? Your large merger run would need about 24 instead of 41 GB at the start, with the same results. The other steps would come with a separate question.

### RW-15. The edge of a refined box: interpolated once per step of its parent, and in parallel

- **What:** Two steps, each useful alone. (1) On the processor: the weights once per axis, all fields together, the points shared among the threads. (2) On both sides: the parent's states are interpolated to the edge once per step of the parent and kept; each of the 8 fillings only adds the three kept values with its own weights in time.
- **Why:** A profile of whole runs on the processor shows that a third of the time is serial, nearly all of it this filling (MSH-5, 6.3): more threads can make the reference binary at most 2.9 times faster. On the card the project measured 22.5 % of a coarse step for it. The same parent states are interpolated 8 times per step of the parent; only the weights in time differ. **Tried on the emulated card (`evidence/lead/band/`): seven of the project's tests, four of black holes and three of stars, give the same bits**, with 89 new lines, and 376 instead of 4,072 double-precision instructions per value, counted in what NVIDIA's compiler made. For stars the filling also writes 11 fields of matter that are written again before anybody reads them: 22 fields instead of 33 give the same bits too.
- **Results:** every result keeps its bits. **Speed:** processor: 1.7 times on one thread for small boxes (measured), about 2.5 times on 4 threads for the reference binary (calculated from the profile); RTX 4090: a coarse step of the reference binary about 1.2 times faster, calculated from the project's own timing and the counts; for stars the filling holds half of all double-precision instructions of a step, so the gain should be larger there. **Effort:** S.
- **Decisions and earlier IDs it touches:** none: every result keeps its bits. The kept edges can later replace the parent's whole states (RW-14).
- **More:** 06_performance.md, 6.3. **Findings it would settle:** MSH-5.

> **Question to the Author:** May I change how the edge of a refined box is filled, so that the interpolation is done once per step of its parent and by all threads? Every result keeps its bits. Runs on the processor get clearly faster, most of all with many threads; on your card I expect a coarse step to be faster by up to a fifth, which one short run would show.

## C. Better numerics: results change, one at a time

### RW-20. The metric at cells and cell faces by fourth-order interpolation

- **What:** Fourth-order interpolation from the grid points in place of the mean of 8 corners and the mean of two cells, for values and derivatives; the stress-energy goes back to the points in the same order.
- **Why:** With WENO-Z nearly the whole force imbalance of a resting star on refined boxes comes from this interpolation: 6.3e-3 becomes 7.6e-5 at h = 0.5, r = 4; as a root mean square over the star 5.7e-3 becomes 5.0e-4, **11 times less, at every spacing tried**. The rates of a moving star become 5 to 6 times more accurate. The project's own option (four cells at the faces, D104) helps on one level but makes a star on boxes 5 % worse, because there the cells it starts from are averages already; and the long test of that option runs on one level (4.2).
- **Results:** results change. **Speed:** about 0 to 50 % more time in the fluid part on the processor without vectors; must be measured on a card. **Effort:** M.
- **Needs first:** RW-1. **Decisions and earlier IDs it touches:** D103 (a better way is a candidate improvement; the Author decides, the old way goes), D104 (two cells at the faces stay the default, four are being tried), own marks before the run (D53, D81).
- **More:** 04_numerics.md, 4.2. **Findings it would settle:** HYD-1.

> **Question to the Author:** On refined boxes, which every merger uses, the metric reaches the fluid through two averages. Your option with four cells at the faces makes a star at rest on boxes 5 % worse (on one level it makes it better, and that is what the long test looks at). Taking the metric straight from the grid points to fourth order, at the cells and at the faces, makes it 11 times better. May I write this as a candidate improvement by D103, with marks fixed before the run, and test it on a star at rest and a moving star on boxes? If you then make it the default, all fluid digests change.

### RW-21. The outer band of generalized harmonic runs

- **What:** At once: `boundary = "fixed"` as the default for a hole at rest. Then: apply the outgoing-wave rule to the departure from the initial data.
- **Why:** With the default a resting black hole loses 2.2 % of its horizon mass within 15 M; with `fixed` nothing happens (GSC-1).
- **Results:** results change. **Speed:** none. **Effort:** S to M.
- **Decisions and earlier IDs it touches:** GH and sGB are experimental at 1.0 (D65).
- **More:** 04_numerics.md, 4.4. **Findings it would settle:** GSC-1.

> **Question to the Author:** May I change the default outer boundary of generalized harmonic runs with a hole at rest to "fixed", and then repair the radiative rule?

### RW-22. Refinement interface: the Runge-Kutta scheme's own interpolation in time

- **What:** Bands are filled with the fourth-order dense output of the parent's step and 6 points in space. No older state is kept.
- **Why:** Boxes that move lose their history, and the interface then converges at first order (MSH-4). The gain at today's resolutions is only 1.2 times, at 8 times finer grids 12 times (MSH-3).
- **Results:** results change. **Speed:** less memory; time must be measured. **Effort:** M (after RW-6a), L before.
- **Needs first:** RW-6a. **Decisions and earlier IDs it touches:** cause (c) and S-4 of the science review.
- **More:** 04_numerics.md, 4.3. **Findings it would settle:** MSH-4, MSH-3, MSH-10.

> **Question to the Author:** May I plan the change of the time interpolation at refinement interfaces? It will not repair the failed checks by itself; it removes the limit on convergence with moving boxes.

### RW-23. Boundary speed of the lapse from the slicing

- **What:** Speed 1 for harmonic slicing, the square root of 2 for 1+log, no condition for a frozen lapse or shift.
- **Why:** With harmonic slicing the outer boundary sends back 17 % of a lapse wave (SPT-4). A frozen gauge is changed by the boundary and the dissipation (SPT-2).
- **Results:** results change. **Speed:** none. **Effort:** S.
- **More:** 04_numerics.md, 4.5. **Findings it would settle:** SPT-4, SPT-2.

> **Question to the Author:** May I set the boundary speed of the lapse from the slicing and keep frozen gauge fields frozen? Only runs with harmonic or frozen gauge change.

### RW-24. The same floor for the conformal factor in the matter terms

- **What:** Matter fields see the conformal factor with the floor that the geometry already uses.
- **Why:** One grid point with a conformal factor of zero or below turns the rates of a Maxwell, scalar or Proca field into NaN (SPT-3).
- **Results:** results change. **Speed:** none. **Effort:** S.
- **More:** 04_numerics.md, 4.5. **Findings it would settle:** SPT-3.

> **Question to the Author:** May I apply the existing floor of the conformal factor to the matter fields too? Only points below 1e-6 change.

### RW-25. No division by a number that is the same at every point

- **What:** In the difference formulas and the algebra `x / (12 h)` becomes `x * c`, with `c = 1/(12 h)` computed once; the same in the Rust text and in the kernels.
- **Why:** The Z4c kernel divides 269 times per point, 220 times by a number that is the same everywhere, 180 of them by 12 h. NVIDIA's compiler makes 8 double-precision instructions of each division. Consumer cards are limited by exactly these instructions: the count explains the measured speeds of the RTX 4090 and 5090 within about 15 %. Fifteen changed lines of `z4c.cu` bring the number from 7,801 to 6,264 per point (counted in the compiled program). The complete change is 31 lines on both sides (`evidence/lead/rw25/`); with it ten tests of the emulated card, stars included, still agree with the processor in every bit. It also removes the trap of `plan_multi_gpu.md` (4s, 4u): a division with a zero numerator takes a slow path.
- **Results:** results change. **Speed:** RTX 4090 and similar: the stage kernel up to 1.2 times faster, by counting; processor about 1.15 times, measured; nothing expected on data-centre cards. **Effort:** S.
- **Needs first:** RW-1. **Decisions and earlier IDs it touches:** every golden digest changes in the last digits; best together with another change that needs new digests.
- **More:** 06_performance.md, 6.4.

> **Question to the Author:** May I try, in a copy, the Z4c kernel with multiplications in place of the divisions by constants, and measure it on your card? It takes about an hour. If it is faster by the expected fifth, may I propose it for 0.16, where every golden digest would change in its last digits?

### RW-26. Fused operations written in the source, the same on the processor and the card

- **What:** Where the program forms `a*b + c`, the source says so (`mul_add` in Rust, `fma` in the kernel). The compiler still never fuses by itself. Only sensible when there is one source (RW-5a, RW-5b), because one place then decides.
- **Why:** A fused operation rounds once and is one instruction. The recorded Z4c program needs 4,317 double-precision instructions per point with them, the present kernel 7,801. The result is a little more accurate (rounding error 9 % smaller). Both sides round alike, so card and processor still agree in every bit.
- **Results:** results change. **Speed:** RTX 4090 and similar: up to 1.8 times faster together with RW-25, by counting; processor: nothing. **Effort:** S after RW-5b.
- **Needs first:** RW-5a, RW-5b, RW-25. **Decisions and earlier IDs it touches:** reopens the Author's decision of 13 December 2026 ("no fused multiply-add", `roadmap_progress.md`, 3v); processors without the instruction (before 2013) would get the same bits, but slowly.
- **More:** 06_performance.md, 6.4.

> **Question to the Author:** On 13 December you decided: no fused multiply-add. The reason was equal bits on card and processor. Fused operations that are written in the source on both sides keep that. Do you want to reopen the decision for the time after the kernels come from one source?

### RW-27. Defaults: the better of two ways that are already in the code

- **What:** Three defaults, each asked and changed alone: `[fluid] a_outer = "gradient"` (MAG-1); the spectral solver for moving or spinning punctures (IDA-1); the formula instead of the polynomial in `roemer waves` (ANA-5, and the project's own proposal on the branch `plan/waves-default-0.16`).
- **Why:** In each case the better way is written and tested, and who does not know of it gets the worse one without a message: a magnetic field out of nothing at the outer edge, which a finer grid does not reduce; a mass that is wrong by up to 0.6 %; waves whose errors the extrapolation multiplies. A default is the most used setting, and after 1.0 it is a promise.
- **Results:** results change. **Speed:** none (the spectral solver takes the same time, measured). **Effort:** S for each.
- **Decisions and earlier IDs it touches:** `plan_options.md` (branch `plan/options-0.16`) has `a_outer` as option 5, with a binary and a refined star still to run; format 4 (D65, D86) is the last moment at which a default changes freely.
- **More:** 04_numerics.md, 4.5. **Findings it would settle:** IDA-1, MAG-1, ANA-5.

> **Question to the Author:** Three better ways are already in the code but are not what a user gets without asking. May I make each the default, one at a time: "gradient" for the outer edge of the magnetic field, the spectral solver for moving or spinning black holes, and the formula for `roemer waves`? Only runs that leave these settings out change.

## Single defects

Every finding in `02_findings.md` is a question of its own. A short form that names what is asked:

> "The review of 25 December lists <ID>: <title>. The repair is <change>; it <changes / does not change> results. May I do it now?"

You may ask for a group in one message, for example all findings marked "results: no, effort: S". List the IDs in the question, so that the
answer is clear.
