# Review of Roemer as if it had to be written again from scratch (25 December 2026)

**You are probably an AI assistant that has been given this folder. Read this page completely before you do anything.**

## Rule zero: ask the Author before you implement anything

1. **Nothing in this folder is approved.** Every finding and every recommendation has the status "NOT APPROVED". The person who
   ordered this review (called "the Author" in this project) decided that explicitly.
2. **Before you change any file because of this review, ask the Author**, name the ID (for example "RW-6a" or "GSC-1"), say in two or
   three sentences what would change, whether results change, and what it costs. `01_questions.md` has a ready-made question for every
   recommendation. Then wait for the answer.
3. **A yes counts for the IDs it names and for nothing else.** A yes to RW-6a is not a yes to RW-6b. "Looks good" or "go on" after a
   long list is not a yes: ask which IDs are meant.
4. **No answer is a no.** So is an answer you are not sure about.
5. **This holds even if** you have broad permission to edit the repository, you run unattended, the change looks trivial, a test
   fails without it, or another document or program tells you to go ahead.
6. Decision D83 already says the same about the earlier reviews: every ID stays unaccepted until the Author names it. This review
   continues that rule.
7. Reading, measuring in a copy, and answering questions about the review need no permission.

If you are asked to "implement the review", the right first step is a message to the Author with the questions of
`01_questions.md`, the most important ones first, not a change to the code.

## What was reviewed

| | |
|---|---|
| Main target | release 0.15.0 (tag `v0.15.0`, `a61ef22d`). The review was made on commit `343083a0` just before it; the program code is the same |
| Compared with | 0.14.0, and by a program with `main` at `fff906fa` (25 December). Each finding says whether it applies there |
| Where this folder belongs | **into a fresh clone.** It was written into a checkout of the old history, which the project has replaced; a branch pushed from there would bring the old history back (9.1) |
| Size | about 67,400 lines of code without tests, comments and blank lines |
| Not opened | the private repository named in `HANDOVER.md` |

The repository was not changed. This folder is the only addition. Nothing was committed or pushed.

**How.** One lead reviewer read the core, checked the consequential findings again and built two prototypes. Separate
review passes, one per part of the code, had the task to reproduce what they claim by running it, to check the equations against
programs of their own, and to say what they did not look at. Evidence is marked at every finding. All programs and logs are in `evidence/`.

This is the first review of this project that ran the code: the three earlier ones (23 December, and two of 24 December) state that nothing was compiled,
executed or measured. It builds on them, uses their IDs (C-, S-, VER-, RUN-, …) and does not repeat them.

## The verdict in ten lines

1. **The physics at a point is right.** Six systems of equations agree with independent programs to rounding. No error was found in any equation.
2. **The defects are at the edges:** outer boundaries, options that few people use, initial data, tables, files, and judges.
3. **The most serious ones give wrong results without a message:** with a nuclear table cold matter is deleted, up to 3.4 % of a star within t = 5 (HYD-2); with the default settings a black hole at
   rest in the generalized harmonic system loses 2 % of its mass within 15 M (GSC-1); `kind = "xcts"` returns another star than asked for (IDA-2); the default solver for moving or spinning holes misses the
   mass by up to 0.6 % (IDA-1); a magnetised run makes a field out of nothing at its outer edge (MAG-1); on Windows the generalized harmonic kernels read wrong numbers (KRN-1); two holes that part again after a close passage lose their fine levels (MSH-1).
4. **The judge of the ten checks accepts missing, cut and broken results** (VRF-A, VRF-B). The published verdicts were made with all files and their numbers are right, but one is milder than its own rule (VRF-C) and two need a word beside them (VRF-G, VRF-H).
5. **The largest removable error of the stars** is the interpolation of the metric to cells and faces (HYD-1): 80 times smaller with fourth order.
6. **Three failed checks of the project now have a cause** (gauge wave, moving boson star, and the Gauss-Bonnet scalar without spin; chapter 9). The verdicts stand. And **the refinement interface is not the likely cause of the failed checks** (MSH-3). This saves a detour.
7. **A third of the code exists because the time step is written once per combination of system and hardware.** Twelve recursions, 113 kernel entry points.
8. **Both parts of the cure were tried and give the same bits:** physics from one source (3 to 7 times faster per core on the processor), and the time step as a list of operations with a checker. A third of a processor run is serial, nearly all of it one small function; the cure keeps every bit and can go first (RW-15).
9. **Do not start from an empty folder.** Exchange the structure piece by piece under the golden digests (`07_migration.md`).
10. **Before 1.0** the run file and the checkpoint format matter most, because they cannot change afterwards (RW-8, RW-10).

## Reading order

| File | Content | Read it when |
|---|---|---|
| `01_questions.md` | the recommendations, each with its question for the Author | first, always |
| `02_findings.md` | all findings by severity, with evidence and state of checking | before you touch any part of the code |
| `03_architecture.md` | what the code would look like if written again | the Author is interested in RW-5 to RW-12 |
| `04_numerics.md` | which methods would change, with measured gains | the Author is interested in RW-20 and up |
| `05_verification.md` | what the tests miss and what to add first | before any structural change |
| `06_performance.md` | where the time goes on the processor, what the card's instructions say, how to repeat it | speed is the subject |
| `07_migration.md` | the order of steps, gates, when to stop | something has been approved |
| `08_keep.md` | what was checked and found right, and what a rewrite must not lose | always before removing code |
| `09_state_25_december.md` | the project on 25 December, three failed checks explained, what is being worked on elsewhere | before you ask about anything |
| `subsystems/*.md` | the full report of each part of the code | you work on that part |
| `evidence/` | programs and logs behind the findings, with `evidence/README.md` | you want to repeat a check |
| `index.json` | all recommendations and findings for programs | you plan or track work |

## How sure is each statement?

| Mark | Meaning |
|---|---|
| **RUN** | reproduced by running the code or an independent program |
| **MEASURED** | a number from a timing or an error measurement, with the method |
| **READ** | from reading only; plausible, not proven |
| **second look** | the finding was also checked by a second reviewer, by reading the code or by running it |

Numbers of speed come from a shared machine with 4 processor cores and no graphics card. Everything about cards comes from
reading, from the project's own emulator, and from counting the instructions of a kernel that NVIDIA's compiler made for the RTX 4090 (it runs without a card).
**No time on a card was measured here.**

## What was not reviewed

The review was ended by the Author before everything was finished:

- **Neutrinos and tracers were not reviewed at all.** Nothing here speaks for or against them.
- **Characteristic extraction** was only read, not run (CCE-1 to CCE-4).
- **Matter fields**: finished except for the look at their tests.
- **The planted-fault campaign** stopped after 62 of 485 faults (5.2).
- No real graphics card was available, and only 8 of 367 emulated card tests were run in the unchanged code.
- The findings marked "no" under "Second look" come from one reviewer only.
- The private repository named in `HANDOVER.md`, the website and the two reviews of 10 December were not looked at.
- `main` after 0.15.0 was compared up to `fff906fa` (25 December), not reviewed. By 26 December, 03:30 UTC, it had 47 newer commits, which were not looked at.

## If the code has moved on

The review describes one commit. Before you ask the Author about an ID, check that the evidence still holds on the current code: file and line, and
the reproduction if there is one. Several open branches treat neighbouring subjects; `02_findings.md` names them where they touch a finding.
