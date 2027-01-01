# Side by side: the star at rest, by the criteria of the failed check

30 December 2026, before any of these runs. The form is that of [the folder](../README.md). Row 2 of the area of stars, "A star in equilibrium".

## 1. Question
Roemer misses two of the three criteria taken from Font et al. 2002, Fig. 3. **Does GR-Athena++ meet them on the same problem,** with Roemer's settings and with its own?

**What exists already, and is not repeated:** the gate, C1 and F1 ([star-at-rest](../star-at-rest/PLAN.md)): this star in this box at spacing 0.5, with Roemer's settings; and twelve runs on two levels to t = 50 ([star-two-levels](../star-two-levels/PLAN.md)).
**What is missing:** the check itself. Its spacings are 0.25 (to t = 20) and 0.375 (to 4.9 ms); at neither has the other code run in this box. Two runs of the first plan are the same as two here and are made only once: O1 is `o05`, O2 is `o0375`. C2 (0.375 to t = 500) is the first half of `m0375`.

## 2. The other code
GR-Athena++ **f534ca0f** (18 September 2026), still its newest on 30 December; both builds of the first plan, `build_match` and `build_cx`. Nothing is built.

## 3. The common problem
As in the first plan, section 3: K = 100, Γ = 2, ρ_c = 1.28·10⁻³, energy evolved, one level, half-width 24, open edges, step a quarter of the spacing, RK3. It is the set-up of Roemer's second judgement (`soft-checks/runs/star_box24_h0375.toml`, `_h025.toml`).

## 4. Differences that remain
The table of the first plan, section 4. Besides: Roemer's judged runs have a grid point at the star's centre, theirs has eight points round it, and the mean of four is read.

## 5. Known when this is written
- *Roemer, second judgement:* 0.13 %, 4.27 % and 3.14 %.
- *Theirs, C1, at 0.5, every 25:* largest change to 4.9 ms 13.4 %, mean 11.2 %; Roemer beside it 16.9 % and 14.6 %. To t = 20 (the gate): theirs 0.53 %, Roemer's 0.41 %.
- On two levels its own settings kept the centre to 0.07 % to t = 50.

So the row *Roemer's settings* is not blind: a run at 0.5 points to its answer. The criteria are older than all of this and are not touched.

## 6. The gate
Passed already for this problem at 0.5, with its remark (*not passed, reason found*). Here only: at t = 0 the central density is 1.2703·10⁻³ to 1.2800·10⁻³ and all values are finite.

## 7. The runs, in this order

| Run | Settings | Spacing | To t | Cell updates | Core hours | On 16 threads |
|---|---|---|---|---|---|---|
| C1 | Roemer's (MC, HLLE, floor 10⁻¹⁰, dissipation 0.1) | 0.5 | 1000 | | *exists* | |
| `o05` | its own (WENO-Z, LLF, floor 10⁻¹³, dissipation 0.5) | 0.5 | 1000 | 7.1·10⁹ | 38 | 2.4 h |
| `m0375` | Roemer's | 0.375 | 1000 | 2.2·10¹⁰ | 99 | 6.2 h |
| `o0375` | its own | 0.375 | 1000 | 2.2·10¹⁰ | 119 | 7.5 h |
| `m025` | Roemer's | 0.25 | 20 | 2.3·10⁹ | 10 | 0.6 h |
| `o025` | its own | 0.25 | 20 | 2.3·10⁹ | 12 | 0.8 h |

**278 core hours, 17.5 h on 16 threads.** *Speed, measured:* 63 000 cells a second and core with Roemer's settings, 52 000 with its own (star-at-rest/PLAN.md, section 7: trials on the full machine, on one level).
*Memory: not measured.* A guess of 2 kB a point with the ghost points: 4 GB at 0.5, 8 GB at 0.375, 28 GB at 0.25. The first minutes of each run show it.

`tools/inputs.py` writes the files (they are in `runs/`), `tools/run.sh FOLDER 16` makes the runs. The plane next to z = 0 is kept every 0.5 to 1, for the judge and a film; the whole state every 100.

## 8. Criteria (`tools/judge.py`)
**The check's own, unchanged** (`soft-checks/plan_marks.md`, section 5), applied to the other code, once for each of the two settings:

| | Criterion |
|---|---|
| 5a | the central density changes by at most 0.41 % to t = 20, at 0.25 |
| 5b | by at most 3.0 % to 4.9 ms, at 0.375 |
| 5c | its mean from 3.5 to 4.9 ms is at most 0.77 % off, at 0.375 |

**What counts as alike,** for 5b and 5c with Roemer's settings (the fractions are those of the first plan's cause A):

| Word | If |
|---|---|
| **shared** | the other code misses the criterion too, and its number is at least half of Roemer's |
| **ours** | it meets the criterion, and its number is at most a fifth of Roemer's |
| **in part** | anything else, or the two criteria give different words |

What each means for us: *ours*: the place and time where the two part is looked for next, in Roemer. *Shared*: the settings do not reach the paper's numbers in either code; whether its own settings do then says whether a choice of method is enough. *In part*: both, and the shares are published.

**Predictions:** Roemer's settings: 5a met; 5b 2.5 to 4 %, 5c 2 to 3 %: *shared* (70 %). Its own settings: all three met (85 %).

**Not concluded:** which part of its own settings helps, as five differ at once; any cause; anything about refined grids.

## 9. Stopping rules
Each run once. A crash is reported and repeated only if it came from outside; a run that was ended goes on from its restart file. A change of the central density above 30 % ends a run. No setting is tuned. Its own watch ends a run that is paused for more than 45 s: end and restart it, do not pause it.
Judged once, when `m0375` and `m025` have ended; `o0375` and `o025` are judged by themselves.

## 10. Results (31 December 2026): the other code misses the same two criteria with Roemer's settings, and meets all three with its own
Judged once by `tools/judge.py`; [results/verdict.txt](results/verdict.txt). The largest change of the central density to t = 20 (5a) and to 4.9 ms (5b), and its mean from 3.5 to 4.9 ms (5c):

| | Criterion | Roemer, second judgement | GR-Athena++, Roemer's settings | GR-Athena++, its own |
|---|---|---|---|---|
| 5a, at 0.25 | ≤ 0.41 % | 0.13 % | 0.172 % | 0.020 % |
| 5b, at 0.375 | ≤ 3.0 % | **4.27 %** | **5.289 %** | 1.640 % |
| 5c, at 0.375 | ≤ 0.77 % | **3.14 %** | **4.325 %** | 0.705 % |

- **5b shared, 5c shared: shared.** With these settings the paper's numbers are reached in neither code at this spacing.
- **Its own settings pass the check,** 5c by a small margin (0.705 of 0.77 %).
- At 0.5, reported: Roemer's settings 13.5 % and 11.3 %, its own 1.92 % and 1.68 %.
- *The predictions:* shared, and all met with its own settings, as expected; the numbers with Roemer's settings are larger than the ranges given (5b 2.5 to 4 %, 5c 2 to 3 %).
- *Not concluded:* which of its own settings helps.

## 11. Roemer with the other code's own settings: fixed before the runs (31 December 2026)
**Question.** Does Roemer meet the three criteria with the settings with which the other code does?

**Settings:** the other code's own, taken over as they are wherever Roemer has them; nothing is chosen by us and nothing is tuned: WENO-Z, dissipation 0.5, floor 10⁻¹³ with threshold 1, the plain Sommerfeld condition at the edge (`kind = "sommerfeld"`). It uses LLF, which Roemer does not have: HLLE stays. The other differences of section 4 stay. All are options of run files today; no code is changed.
**Runs:** `roemer/r025.toml` (0.25, to t = 20) and `roemer/r0375.toml` (0.375, to 4.9 ms), once each, on one RTX 4090, by the code of 0.18.0 (15706b12). Same box and points as the second judgement.
**Criteria:** 5a, 5b and 5c, unchanged; judged by the function `star` of `soft-checks/tools/judge_second.py`, unchanged. All three met: **passed with these options**, and the row says that the default settings fail and by how much. Any missed: the check stays failed, and the numbers are recorded.
**Known when this is written:** all numbers of section 10; Roemer's own at 0.5 with the plain condition (E1: −11.8 % with MC); stars on two levels with WENO-Z. From `soft-checks/star_drift` (24 December): at 0.375, with another condition at the edge and the entropy held by a law that only a star without shocks obeys, the density was 0.49 % low about t = 900; and with WENO-Z at 0.5 the star does not swell but loses 1 % of its rest mass, and with an exact edge its density is 3.0 % low about t = 900. So the direction of the answer is known. No run of Roemer with all of these settings together on this problem.
**Prediction:** all three met (40 %); 5c is the likeliest to be missed. Reported besides: the change of the rest mass.
**Not concluded, whatever comes:** which setting does it, and whether it should become the default.
**A second run in the generalized harmonic formulation:** not yet. The criteria are the paper's for the star, and Roemer evolves no fluid with that formulation.
**Stopping rules:** a crash is reported and repeated only if it came from outside. A change above 30 % ends the question: failed.

## 12. Result with the other code's settings (31 December 2026, 19:47)
**All three criteria are met: *passed with these options*.** Judged by `star` of `judge_second.py`, unchanged ([numbers](results/roemer_other_settings.json), [r025.h5](results/r025.h5), [r0375.h5](results/r0375.h5)).

| Criterion | Allowed | Roemer, these settings | Roemer, default settings | GR-Athena++, these settings |
|---|---|---|---|---|
| 5a: largest change to t = 20, spacing 0.25 | 0.41 % | 0.052 % | 0.13 % | 0.020 % |
| 5b: largest change to 4.9 ms, spacing 0.375 | 3.0 % | 1.47 % | 4.3 % | 1.64 % |
| 5c: mean from 3.5 to 4.9 ms, spacing 0.375 | 0.77 % | 0.59 % | 3.1 % | 0.71 % |

Reported besides: the rest mass changes by 1.1·10⁻⁷ of itself in 4.9 ms, the central lapse by 0.03 %. The density ends above its start (mean +0.59 %); with the default settings it falls.
**Why it counts:** the limits come from the published paper and were set on 23 December; the settings were taken over from the other code and fixed in section 11 before the runs; nothing was tuned. The direction of the answer was known (section 11), and the default settings failed twice.
**The default settings still fail.** Which setting does it is not concluded, nor whether any should become the default.

## 13. Which setting does it: one turned back at a time. Written 1 January 2027, 14:57, before the runs
**Question.** Section 12 passed with four settings changed together. Which of them matters?
**Runs,** all at 0.375 to 4.9 ms as `r0375`, by the code of 0.18.0, on one RTX 4090, 1.7 hours each: `default` (all four as in the failed check; the control, which has to fail 5b and 5c again), then `limiter` (MC in place of WENO-Z), `edge` (the default outer edge in place of the plain Sommerfeld condition), `dissipation` (0.1 in place of 0.5), `floor` (10⁻¹⁰ with threshold 100 in place of 10⁻¹³ with 1). Each of the last four changes only its one setting against `r0375`.
**Word** (`tools/judge_one.py`), from the mean change of the central density between 3.5 and 4.9 ms, as the fraction of the way from `r0375` back to `default`: at least 0.6, the setting **carries it**; at most 0.2, it **does not**; between, it **takes part**. If no fraction reaches 0.2 the settings act only together, and that is the answer.
**Known:** at 0.5 the plain condition alone did not save the star (E1, −11.8 % with MC); WENO-Z at 0.5 lost rest mass. **Prediction:** limiter carries it (60 %); edge takes part (50 %); dissipation and floor do not (70 % each).
**What follows:** the answer goes to the Author with the cost of the setting, as a question about the defaults. The check's verdict does not change.
**A second run in the generalized harmonic formulation:** not yet, as in section 11.

**`default` and `limiter` read, 1 January 2027, 18:18.** The control fails again, as it must: −3.14 %. With MC in place of WENO-Z the density falls by 2.32 %, where `r0375` has +0.59 %: 0.78 of the way back. **The reconstruction carries it.** The other three run.

**`edge` read, 1 January 2027, 20:28:** +0.48 %, 0.03 of the way back: the outer edge **does not** carry it. Two runs are left.

**`dissipation` and `floor` read, 1 January 2027, 23:19, all five runs done:**

| Turned back to the default | Mean change, 3.5 to 4.9 ms | Of the way back | Word | Rest mass at the end |
|---|---|---|---|---|
| none (`r0375`) | +0.59 % | 0 | | −1.1·10⁻⁷ |
| reconstruction (MC for WENO-Z) | −2.32 % | 0.78 | **carries it** | +2.6·10⁻⁹ |
| atmosphere (10⁻¹⁰ with threshold 100 for 10⁻¹³ with 1) | −1.12 % | 0.46 | **takes part** | **−1.1·10⁻²** |
| outer edge | +0.48 % | 0.03 | does not | −9.6·10⁻⁸ |
| dissipation (0.1 for 0.5) | +0.57 % | 0.01 | does not | −1.1·10⁻⁷ |
| all four (`default`) | −3.14 % | 1 | | −4.0·10⁻⁴ |

**So two settings do it, and they belong together.** WENO-Z with the default atmosphere loses 1.1 % of the star's rest mass in 4.9 ms, 27 times as much as the default reconstruction does; with the thin atmosphere it loses nothing. (The rest mass was not part of the word; it is read from the same runs.) With either the default edge or the default dissipation the star still meets 5b and 5c.
**Predictions:** the limiter and the dissipation as predicted; the edge and the atmosphere the other way round.
**Cost:** the runs with WENO-Z took 5454 to 6600 s and those with MC 5480 and 6497 s, beside other work. No difference shows.
**For the Author:** whether the two become the usual choice for stars. For it: this check, and the unstable star's bounces (unstable-star-3d, section 14, all four settings together). Not known: mergers, collapse, shocks and magnetic fields with the two against the defaults.
