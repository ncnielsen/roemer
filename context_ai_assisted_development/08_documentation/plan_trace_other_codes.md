# Plan: learn from other codes by tracing where the numbers part

24 December 2026, at the Author's request: *"run the failed tests in other codes as well as Roemer in parallel. Then trace both codes to understand when, why and how the numbers diverge."* Part of 0.16. Begun the same evening, with the tools; no trace has been run yet.
It joins what exists and adds the tracing: [published comparisons](plan_published_comparisons.md); the papers' own codes (`plan_papers_own_codes.md` on `plan/papers-own-codes`); the list by areas and the form of a comparison (`verification/side-by-side/` on `verify/side-by-side-0.16`).

## 1. In short

Until now we compared end results: 7.92 ms against 7.80 ms. That says *that* two codes differ. The trace follows both from the first step and finds the first time and place where they part, and which part of the calculation does it.

- **When:** the first time the difference passes a fixed small size, and how it grows from there.
- **How:** the place (centre, surface, box edge, outer edge) and the shape of the growth.
- **Why:** the one part of the method which, exchanged, makes the difference go away.

Then a repair is written from equations and papers, and the failed check is run again by criteria fixed before.

## 2. The trace, step by step

Two codes never agree to the last digit unless grid, scheme and data are the same. So the first runs are *matched*: same points, same order, same time step, same start values. Every step has a gate: if it is not passed, the next is not begun.

| | Step | What it finds |
|---|---|---|
| 1 | **Same start.** Both start values on the same points, compared field by field. If they differ, one code reads the other's | differences in the initial data |
| 2 | **Same state, same rates.** The other code's saved state is put into Roemer, which computes the rate of change of every field from it. This is compared with what the other code did in its next, very short step | a difference in an *equation*, term by term, without any history. The sharpest test of all |
| 3 | **In step.** Both run on; saved at the same times, dense at first, then sparser. Difference of every field at every point: first time above 10⁻¹⁰, 10⁻⁸, 10⁻⁶, 10⁻⁴ of its size, and where | when and where |
| 4 | **The shape of the growth** | see below |
| 5 | **Exchange one part at a time** in Roemer: outer boundary, reconstruction, floor, algebraic constraints, dissipation, gauge, box edges. Each alone, then all together. The shares are written down, also what is left over | why |
| 6 | **Finer grid, both codes.** The difference must shrink at the order of the scheme | if it shrinks: two methods, both right in the limit. If it stays: one of them is wrong |
| 7 | **Who is right?** An exact solution; a conserved quantity; else a third code. Never a majority of two | the verdict |

**Reading the growth.** A guide to where to look first, no proof:

| Growth of the difference | Usual cause |
|---|---|
| steady, in proportion to time | a small constant source: a boundary, a loss of mass |
| like t² or t³ | two waves or orbits drifting out of step |
| exponential | an instability; its rate is a fingerprint and can be compared with theory |
| a jump | an event: a reset to the floor, a failed recovery, boxes that move or merge |
| moves inward from the edge at the speed of light | the outer boundary |

**Ledgers beside the fields**, every step, in both: rest mass (floor, outer edge, box edges), angular momentum (waves, constraints), entropy at the centre, constraint norms. In the merger the fields part everywhere at once; there the ledgers say which loss came first.

## 3. The failed checks

Fifteen on the website, and three of the new checks for 0.16. Hours are machine time and guesses, unless marked *m* (from a measured speed).

### A. Trace: the cause is not known, or not confirmed

| | Failed check | Other code | What the trace asks | Hours |
|---|---|---|---|---|
| A1 | **Star at rest** | GR-Athena++, built; plan ready | Both causes are shown in Roemer (outer boundary, reconstruction). Does the other code avoid them, and how? It is also the trial of the tracing itself | 21 *m*, 16 threads |
| A2 | **Unstable star** (bounces too low) | NRPy, spherical and much finer; then GRHydro in the Einstein Toolkit (built) | Right heights first. Then: does the loss at the surface come before the first low bounce? | 4 + 6 |
| A3 | **Neutron-star merger** (late, times do not settle) | GR-Athena++, the paper's own code, N = 64 | The ledger of angular momentum: our three runs part from t = 200 on. Boxes on the same places in both | 25, after a trial |
| A4 | **Magnetised star at rest** | the Einstein Toolkit: AsterX, or an older module if it does not build | Which goes first: field at the surface, mass, or entropy (as A1)? After A1's repair | 6, a card |
| A5 | **Head-on collision of black holes** (energy 8 % high) | the Einstein Toolkit: same start data and punctures | After our own five runs that are planned. Is the difference in the motion, or only in reading the waves? Same recorded sphere through both analyses | 24 |
| A6 | **Moving black hole, cut out of the grid** | SpECTRE, same equations, another method (only its wave extraction is here so far; the rest must be built) | No matched grid is possible, so steps 2 and 3 fall away. Compared: the constraints and the direction of all signals at the cut, where nothing may come in. Beside our own work on moving excision | 4 |
| A7 | **Gauge waves, A = 0.1** (three checks: plain, shifted, and the new diagonal one) | the Einstein Toolkit, built; an exact solution exists | The plain wave's lapse agrees to t = 60. On to t = 200: does its lapse collapse too, at 138 to 157? Diagonal: is the growth like t³ shared? | 4 |
| A8 | **Gauge wave, 1000 crossings, harmonic equations** (new) | SpECTRE, if its gauge wave can be set so (to be checked) | Exponential growth, and at the rate that Babiuc et al. give? | 2 |

### B. No trace needed first: the cause is known or shown

| Failed check | What is known | What is left |
|---|---|---|
| Noise on flat space | two algebraic conditions drift; with them imposed we grow twofold, as GR-Athena++ does | make the option the code, if it hurts nowhere |
| Expanding Gowdy universe | GR-Athena++ with our settings ends at the same time; the damping becomes too strong for the time step | the two tries already in the plan for the options |
| Collapsing Gowdy universe | GR-Athena++ with our settings gives 1.9 to 2.1 times the paper's error, as we do; the paper's system is another one | step 2 only, with the paper's exact system in ours |
| Gauge wave, A = 0.01 | the Einstein Toolkit keeps the lapse's wave as we do | the same for the metric, which the paper's figure shows |
| Boson and Proca stars | three public solvers beside ours; one printed digit is open | that star in ExoZvezda's solver, minutes |
| Waves extrapolated to infinity | the length of our angular vectors; corrected in 0.15 | judge new runs, method fixed before |
| Robinson–Trautman waves (new) | a floor of a few 10⁻⁹ at the small amplitude | step 2 with SpECTRE's extraction on the same sphere |

### C. Too large for our computers

| Failed check | Instead |
|---|---|
| Magnetised merger | its parts: the magnetic field put on the stars, compared at the start; then A3 and A4 |

## 4. Order

1. **The tools, on a case with a known answer.** A small tracer (part 5), tried on a gauge wave in the Einstein Toolkit and Roemer. We plant one known difference, for example another dissipation, and the trace must find it: the right time, the right term. *Until it does, no trace is believed.*
2. **A1, star at rest.** Four other checks with stars may hang on it.
3. **A7 and A8, and the small rest of B:** cheap, no card, and run while A1 computes.
4. **A2, unstable star**, after the repair of A1.
5. **A5, black holes head-on**, when our five runs are judged.
6. **A6**, beside the work on moving excision.
7. **A4, then A3**, both with the repaired star.

**Machine time:** about 100 hours together, most on 16 threads, 6 of a card. Several can run beside each other; iconia's processor after 0.15 is out, holodeck's as long as we have it (14 GB of memory: gauge waves, NRPy, the star at 0.5). No rental.
**Work:** reading and settings are the larger part and cannot be promised in hours. After step 2 the plan is looked at again with measured times.

## 5. The tools

- **Reader:** one common form for saved states, from each code's own output: fields, points, time, units, signs. Each reader is tested on a state known exactly.
- **Rates from a given state:** a program beside Roemer that takes such a state and writes every field's rate, term by term. Test: a state of our own gives our own rates to the last bit.
- **Tracer:** first time and place above each size, the growth's shape, the ledgers, one page per comparison.
- They live in `verification/side-by-side/`, not in the product.

## 6. From the trace to Roemer: clean room design

The Author, 24 December: *"Use the plan to get inspiration from the other codes to implement in Roemer without copying."* So the trace is the means, and a better Roemer the end. For every difference where the other code does better:

1. **The reader** follows the trace into the other code and writes a note in words: what it does differently, why that helps, and the paper or textbook it rests on. No lines, names or constants of the other code, unless a paper prints them.
2. **The writer**, another session or helper, gets the note and the papers, not the code. It derives the method from the equations and writes it in Roemer's own way, for processor and cards.
3. **If no paper describes it,** we work out our own solution to the problem that the trace has shown.
4. **First as an option.** Tests with known answers, then the failed check with new criteria, then the other checks. If it helps and hurts nowhere it becomes the code (D88).
5. The guide and the page name the paper, and the other code as the source of the idea.

**What makes it a clean room** (the Author, 24 December: *"Yes. Clean room design"*):
- **A register**, `verification/side-by-side/CLEAN_ROOM.md`: which session or helper has read which files of which code, and when. Whoever has read a part of another code does not write that part of Roemer.
- **The note is the only thing that passes** from reader to writer. It is committed before the writing begins. A third party, who writes nothing, checks that it holds ideas and equations and no code.
- Questions from the writer go back in writing and are answered in the note.
- **Before a merge** someone who may see both compares the two texts: same structure, names or unusual constants without a paper behind them send the piece back.
- **A limit, said openly:** an AI assistant may have met public codes in its training. That cannot be ruled out by a wall between sessions. The comparison before the merge is there for this reason.

**First candidates, from what is known today:**

| Idea | Seen in | Would serve |
|---|---|---|
| algebraic conditions imposed at every step (in Roemer already, as an option) | GR-Athena++ and most others | noise; all long runs |
| an outer boundary that feeds no constant into the lapse | GR-Athena++ | star at rest, all stars |
| reconstruction with less entropy error, with a lower floor | GR-Athena++, its own settings | star at rest, unstable star, merger |
| treatment of the thin matter at the surface | GRHydro, NRPy | unstable star, magnetised star |

## 7. Rules

- **Nothing is copied** (section 6). The other code stays in its own folder, outside our repository.
- **It runs as published.** Only its settings change; the trace uses what it can write out itself. If something is missing, a print-out may be added to a local copy, and that copy must give the same numbers as the unchanged code.
- Latest version, recorded with the date (D93). Two spacings at least. Plan, predictions and criteria committed before the runs; the gate comes first.
- **The other code is a witness, not the judge.** If both agree and the paper does not, both can still be wrong. If the other is wrong, we do not report it to anyone without the Author.
- **A trace changes no verdict.** A check counts as passed only after a repair, a new run and criteria fixed before it. A repair must not make another check clearly worse (D88).
- Every trace gets its page on the website, also when it finds nothing.

**Stopping.** If a gate is missed twice, the set-up is wrong: the comparison is set aside and said so. If step 5 explains less than half of the difference, the cause is called *not known*, and no repair is written on a guess.

## 8. What we have at the end

For each failed check one page: the first time and place, the shape of the growth, the cause with its share, what is not explained, who is right and by what standard. And one list of what other codes do better, in words, with their papers: the source of ideas for Roemer.

**What it cannot promise:** that a cause is found every time, or that a repair follows. Two codes that share a method share its error, and then the trace is silent.
