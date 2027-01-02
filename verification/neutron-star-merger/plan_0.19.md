# The merger of two neutron stars beside another code: draft plan for 0.19 (D155; B3 of the plan of 0.18)

28 December 2026. **A draft on paper: nothing has run, nothing is queued, nothing is rented.** It becomes binding when the Author agrees; its criteria are then not changed. Rules: a failed result is first compared with another code on two spacings (D121), coarse first; criteria before runs; no mark of check 7 moves.

## 1. In short
- **The problem stays the same:** LORENE's binary `G2_I14vs14_D4R33_45km`, the one of check 7. We have its start data, and two other codes have published it.
- **Step 1, ours against the published curves:** two spacings that differ in nothing else, 0.5 and 0.375, with today's program and with the new way of the fluid's metric (D125). About 11 hours of the RTX 4090, no rental.
- **Step 2, only if step 1 says so:** GR-Athena++ run by ourselves on the same two spacings, about 3 to 10 days of iconia's processor.
- **Why not the other code first?** It is published on this very problem at three spacings (Cook et al. 2023, arXiv:2311.04989), beside a second code. What the papers do not hold is where in space two runs part. That needs our own run, and only if ours is found to be wrong.

## 2. What is known
| Merger time, ms | 0.375 (N = 64) | 0.25 (N = 96) | 0.1875 (N = 128) | limit |
|---|---|---|---|---|
| GR-Athena++, published | 7.285 | 7.643 | 7.732 | 7.80 (3rd order) to 7.85 (2nd) |
| Roemer 0.9, grids that differ in more than the spacing | 7.98 to 8.01 | 8.07 | 7.92 | none: no order |

- BAM, published at one spacing near ours: 7.827 ms with WENO-Z, but 8.479 with its entropy-limited scheme. So codes scatter by more than a millisecond at such spacings, and 7.83 is the best guess, not a certainty.
- **At 0.375 the published GR-Athena++ is 0.54 ms from its own limit, ours about 0.16.** So at equal spacing it is no more accurate than we are here. It can show whether an error falls, not what the right time is; that comes from its limit and from BAM.
- The clean series of `plan_series.md` **was never run**: N = 64 was started by accident on 24 December and stopped after five minutes. E6 and E7 (D83, `miss/PLAN.md`, amendment 6) were approved and never run either.
- Refuted: that the outer levels' spacing makes the scatter (E1, E2). Found at 0.75: the merger comes 0.26 ms later with the shift's damping η = 0.25 than with 0.05, though η is a choice of coordinates.

## 3. Step 1: ours, on the RTX 4090
**Four runs**, one program (one commit, noted), LORENE's data, WENO-Z, HLLC, dissipation 0.5, κ₁ = 0.02, η = 0.25, atmosphere with `keep_density`, to t = 2808; as `runs/series_014_n64.toml`.

| | S48 | S64 |
|---|---|---|
| finest spacing / outermost | 0.5 / 32 | 0.375 / 24 |
| levels | 7 | 7 |
| points: outer levels, common region, star box | 65³, 61³, 45³ | 89³, 81³, 57³ |
| half-widths of the same | 1024, 30, 11.0 | 1056, 30, 10.5 |
| fluid's metric | today's; from the points | today's; from the points |
| hours each | about 1.3 | 4.0 |

- The number of points must be 1 more than a multiple of 4, so S48's outer edge and star boxes differ from S64's by 3 and 5 per cent. This is said beside every result.
- **Why not 0.75 or 0.25:** at 0.75 the coarsest step gives η Δt = 3, which is refused (at most 2); 0.25 needs 45.9 GB. S64 needs 13.7 GB, S48 less.
- Order: S48 with both ways, read; then S64 with both ways.
- Beside them, unchanged and with their own rules: **E6 and E7**, 6 to 8 hours. They say whether the 0.26 ms from η fall with the spacing.

**Read** by `tools/merger_marks.py` as it stands: r = 400, record cut at t = 2800, its last 150 faded. Beside it r = 200, the phase of the wave against the published curves (`miss/cook_curves.json`), aligned at 1.5 ms, and the rest mass.

**The reference** is 7.83 ms, with 7.78 and 7.88 as its ends: it covers both limits and BAM with WENO-Z, not BAM's other scheme. e = our time less the reference. F = |e(0.5)| / |e(0.375)|. A second-order error gives F = 1.78, order 1.5 gives 1.54, order 0.5 gives 1.15.

| Word, for each of the two ways | If, with all three references |
|---|---|
| **approaches** | F ≥ 1.54, and e has the same sign on both spacings; or \|e\| ≤ 0.10 ms on both |
| **does not approach** | F ≤ 1.15 |
| **not decided** | anything else; or r = 200 and r = 400 give another word; or the time moves by more than 0.05 ms between record ends at 2600, 2700 and 2800 |

**The new way helps** if it approaches and |e(0.375)| is smaller than today's by more than 0.05 ms; **harms** if larger by more than 0.05 ms; else **no difference shown**.

**What follows**

| Word | Next |
|---|---|
| approaches | the old scatter came from the old grids and builds. N = 96 and 128 on a rented card are proposed to the Author with a price. Step 2 is not needed |
| does not approach | step 2. No suspect is named before it |
| not decided | the Author gets both choices, step 2 or a rented N = 96, with their costs |

Two spacings give one order and no proof that it holds. A pass here is not a pass of check 7: its marks need N = 128.

## 4. Step 2: GR-Athena++ on iconia's processor
**Why this code:** it reads LORENE's data itself, it is published on this binary, and it is built and known here (f534ca0f). It is also the code of the comparison for the fluid's metric.
Not chosen: the Einstein Toolkit (our build has no reader of LORENE's data; as slow), AthenaK (has a reader and runs on cards; would need the RTX 4090 and a build and trial first. **It is the way to turn to if the processor's time is too long**).

**Grid:** finest boxes fixed, over both stars; 7 levels of refinement; edge at 1536; half of space (mirror); blocks of 6 on a side, so every spacing has the same blocks. Cell centres (`-z_cx`): with vertices, as in its paper, stars lost rest mass in our trials. So **this is not exactly the published program.**

| Run | Settings | Spacing | Blocks × cells | Cell updates to t = 2496 | Hours at 5·10⁵ a second (7 to 3.5) |
|---|---|---|---|---|---|
| A1 | ours: η = 0.25, HLLE, our floor | 0.5 | 2132 × 12³ | 7.4·10¹⁰ | 41 (29 to 58) |
| A2 | its own: η = 0.667, LLF, its floor | 0.5 | 2132 × 12³ | 7.4·10¹⁰ | 41 (29 to 58) |
| A3 | its own | 0.375 | 2132 × 16³ | 2.3·10¹¹ | 129 (92 to 185) |
| A4 | ours, **only if** A1 and A2 differ by more than 0.10 ms, and after a new question | 0.375 | 2132 × 16³ | 2.3·10¹¹ | 129 (92 to 185) |

The number of blocks is counted on paper from its rules of refinement. The speeds are guessed from our earlier runs: 7·10⁵ a second for two holes, 2.8 to 4.3·10⁵ for the star on two levels with small blocks, scaled from 8 threads to 16. Memory perhaps 50 GB for A3, a guess.
**First a trial of a few steps** (under an hour): is the grid accepted, are masses those of the data (rest mass 3.250, M_ADM 2.998), what are speed and memory? If A1 to A3 then need more than 10 days, nothing starts and the Author is asked.

**Read** as in step 1, but at r = 200 and with the record cut at 2496. Shorter records do not do: on our old runs the time moves by up to 0.4 ms at r = 200 if they end at 2000 to 2100, by up to 0.03 ms between 2300 and 2800. The three ends of section 3 are here 2300, 2400 and 2496. Ours is read again in the same way. For the place: density, lapse and χ in the orbital plane every 24, in both.

**Rules**
1. **Control:** A3 within 0.15 ms of the published 7.285. If not, it is a different program from the published one, and its numbers stand for themselves; this is reported first.
2. **Does its error fall?** The words of section 3.

| Theirs (A2, A3) | It means |
|---|---|
| approaches | the fault is ours. Where and when the two part is read next |
| does not approach | on these grids neither does; ours is not shown to be wrong, and a finer pair on a card is needed |
| not decided | no conclusion |

3. **When they part:** the first retarded time after 1.5 ms from which the two waves' phases differ, for 0.5 ms or longer, by more than 0.05 rad **and** more than twice the difference between A2 and A3. **Where:** by a rule of its own, written and committed before the planes are compared. Only then may a suspect be named (D121).

## 5. Stopping rules
- Each run once. No setting is tuned after a result is seen. A run that stops with an error is reported so; only a failure of the machine allows going on from a saved state.
- After S48: if the merger is not between 7.0 and 9.5 ms, S64 waits and the run is looked at.
- After A1 and A2: if either merges before 5.5 ms or not at all by the end, 0.5 is too coarse for that code. A3 is not started, and the Author is asked.
- Watchdogs: S48 4 h, S64 10 h, A1 and A2 80 h, A3 220 h. Saved states every 2 hours.

## 6. Predictions
- **Ours, today's way:** S64 7.98 ± 0.05 ms. S48 I do not know; my earlier predictions about these runs were wrong three times. 8.1 to 8.25 would be orders 2 to 3.
- **The new way:** later or earlier by less than 0.1 ms at 0.375.
- **Theirs:** A3 7.2 to 7.4 ms; at 0.5 about 6.6 (3rd order) to 6.9 (2nd), so *approaches*.

## 7. Cost
| | RTX 4090 | iconia's processor | Rental |
|---|---|---|---|
| Step 1 | about 11 h (E6, E7: 6 to 8 h more) | under an hour (LORENE's values for S48) | none |
| Step 2 | none | about 9 days for A1 to A3 (6 to 13) | none |
| A4, if asked for | none | about 5 days (4 to 8) | none |
| N = 96 and 128 (not in this plan) | not possible | – | `plan_series.md`: 48 GB and 141 GB cards; price asked first |

Hours of the card are measured on program 0.9 (S64) or scaled from it (S48) and will be measured again.

## 8. Before the first run
- The run files, a judge for the words of section 3 and a figure (D40) are committed, the judge tried on the old runs, whose answers are known.
- The new way of the fluid's metric is in the program, on the card too.
- Step 2: its LORENE reader is built against the LORENE we have. Reading that part of the code is entered in the clean-room list; who reads it writes none of ours.
- The published waveform BAM:0027 of the CoRe database is tried again; on 16 December the server did not answer. If it comes, it stands beside the digitised curve and changes no rule.

## 9. For the Author
1. Step 1 before step 2, as recommended here, or both at once?
2. Step 2 takes the processor for more than a week. If it is needed: iconia, or AthenaK on the card?

## 10. Beside the merger: twelve small failed checks (D162, 29 December 2026)

They use the processor while the merger has the card, and do not hold it up. What is not done when the merger is ready goes on to 0.20.

| Checks | Number | First step |
|---|---|---|
| Standard tests of the equations: robust stability; gauge waves with A = 0.01 and 0.1, shifted, and along the diagonal; expanding Gowdy universe; the harmonic formulation's gauge wave over 1000 crossings | 7 | Another code runs the same test on the same grids, two spacings (D121). No cause is named before |
| Boson and Proca stars: the table of both kinds, thin-walled solitonic stars, ultra-compact Proca stars, two light Proca stars, the boson star that crosses the grid | 5 | A second solver, written by somebody who has not seen ours, for the four on numbers of stars; another code for the crossing star |

For each: criteria committed before the new run, the old failure kept in the same row (D92). A test that fails in every code stays failed, with the reason beside it.

## 11. Step 1, judged 31 December 2026, 03:45
All four runs reached t = 2808. The two on the fine grid took 2.9 h (today's way) and 4.5 h (the new way) on the RTX 4090, beside a busy processor. Merger time in ms, for records that end at 2600, 2700 and 2800; the last one is judged.

| | r = 400 | r = 200 |
|---|---|---|
| S48, today's way | 8.228, 8.163, **8.189** | 8.233, 8.192, 8.197 |
| S64, today's way | 8.025, 8.013, **8.004** | 8.017, 8.008, 8.009 |
| S48, new way | 7.544, 7.541, **7.523** | 7.546, 7.542, 7.537 |
| S64, new way | 7.721, 7.708, **7.712** | 7.723, 7.713, 7.713 |

| F = \|e(0.5)\| / \|e(0.375)\| for the reference | 7.78 | 7.83 | 7.88 | Time moves with the record's end by at most | Word |
|---|---|---|---|---|---|
| today's way | 1.8 | 2.1 | 2.5 | **0.065** ms (0.05 allowed) at r = 400; 0.041 at r = 200 | **not decided** |
| new way | 3.8 | 2.6 | 2.1 | 0.021 ms | **approaches** |

- **Today's way misses only the last condition,** and only on the coarse grid at r = 400. By the letter of section 3 it is not decided, and it is not counted as anything else.
- **The new way** errs to the other side of the reference: 0.31 ms too early at 0.5 and 0.12 ms too early at 0.375, where today's way is 0.36 and 0.17 ms too late.
- **Does the new way help?** With 7.83 its error at 0.375 is smaller by 0.056 ms (0.05 asked for), so it helps, narrowly. The plan did not say which reference counts here: with 7.78 it helps by 0.16 ms, with 7.88 it is worse by 0.04 ms, which is "no difference shown". It is not settled.
- *Reported, not judged:* the two ways are 0.67 ms apart at 0.5 and 0.29 ms at 0.375. They approach each other, as two ways of solving the same equations must.
- *The prediction* for S64 was 7.98 ± 0.05: met. That the new way would change it by less than 0.1 ms was wrong: it is 0.29.

**What follows by section 3:** for the new way N = 96 on a rented card is proposed to the Author with a price; for today's way the Author chooses between that and step 2. One run at N = 96 answers for both, if both ways are run.
**Cost of N = 96** (spacing 0.25, 45.9 GB, so a card with 48 GB or more): 5.1 times the work of S64, that is about 15 h for today's way and 23 h for the new one on a card as fast as the RTX 4090. An RTX 6000 Ada costs $0.74 an hour: about $28 for both, a limit of $45. Step 2 costs nothing but takes iconia's processor for about 9 days.

## 12. S96 on a rented card: written 31 December 2026, before the runs
The Author chose the finer grid for both ways on a rented card (31 December, 06:33): one RTX 6000 Ada at $0.74 an hour, stopped at the latest when $45 is spent.

**The runs:** `runs/s96.toml` and `runs/s96_fourth.toml`. They differ from the S64 files only in the spacing (0.25), in the point counts that keep the boxes (133, 121 and 85; half-widths 1056, 30 and 10.5, exactly S64's), in the data file and in how often the short series are written (4, one coarse step). The program is that of step 1, commit 281681df. Today's way runs first. The compiler of the card's kernels is another version than on the RTX 4090, so the last digits may differ from what that card would give.

**Read** as in section 3: r = 400 with the record cut at 2800, beside it r = 200, and the record's end at 2600 and 2700. e = our time less the reference.

**Each way on the pair 0.375 and 0.25.** F = |e(0.375)| / |e(0.25)|. The ratio of the spacings is 1.5, so order 2 gives F = 2.25, order 1.5 gives 1.84 and order 0.5 gives 1.22.

| Word | If, with all three references 7.78, 7.83 and 7.88 |
|---|---|
| **approaches** | F ≥ 1.84 and e has the same sign on both spacings; or \|e\| ≤ 0.10 ms on both |
| **does not approach** | F ≤ 1.22 |
| **not decided** | anything else; or r = 200 and r = 400 give another word; or the time at 0.25 moves by more than 0.05 ms between the three record ends |

S64 moved by 0.021 and 0.017 ms between the ends, so S48's movement no longer enters.

**A second reading that needs no reference:** the difference between the two ways is 0.67 ms at 0.5 and 0.29 ms at 0.375. Two ways of solving the same equations must agree in the limit. It **closes** if the difference at 0.25 is at most 0.16 ms (order 1.5 from 0.375), **does not close** if it is more than 0.24 ms (order 0.5), else not decided.

**What follows:** a word of "approaches" for a way ends the question for it, and step 2 is not needed. "Does not approach" leads to step 2 (D121: no suspect before it). "Not decided" goes to the Author.
**What cannot follow:** a pass of check 7, whose criteria need N = 128. The reference and the times at 0.5 and 0.375 were known when this was written; no setting is chosen from them.

**Predictions:** today's way 7.90 ± 0.04 ms; the new way 7.78 ± 0.04 ms. Both "approaches" with 7.83, and at least one of them "not decided" when all three references must agree.

**Stopping rules:** each run once; 30 hours for today's way and 40 for the new one at most, within the money. If the first ten steps show that both do not fit in the money, the new way runs alone, because the word asked for it (section 11). A saved state is written every hour and copied home, so that a failure of the rented computer does not end the run.

## 13. S96, today's way: judged 1 January 2027, 00:31
The run reached t = 2808 in 17.9 h on the rented RTX 6000 Ada. Merger time in ms, for records that end at 2600, 2700 and 2800; the last one is judged.

| | r = 400 | r = 200 |
|---|---|---|
| S96, today's way | 7.910, 7.905, **7.909** | 7.911, 7.900, 7.905 |

| F = \|e(0.375)\| / \|e(0.25)\| for the reference | 7.78 | 7.83 | 7.88 | Time moves with the record's end by at most | Word |
|---|---|---|---|---|---|
| r = 400 | 1.73 | 2.19 | 4.2 | 0.005 ms | **not decided** |
| r = 200 | 1.83 | 2.39 | 5.2 | 0.011 ms | not decided |

- **It misses by the reference 7.78 alone:** F = 1.84 is asked for with all three. With 7.83 and 7.88 it approaches.
- The error shrinks with every step: with 7.83 it is 0.36, 0.17 and 0.08 ms at the spacings 0.5, 0.375 and 0.25.
- *The prediction* was 7.90 ± 0.04: met. So was the prediction that a way may stay undecided when all three references must agree.
- The new way runs since 00:29; whether the two ways close is read when it has ended.

## 14. S96, the new way: judged 2 January 2027, 04:41: it approaches, and the two ways close
The run reached t = 2808 at 04:29 after 28.0 h on the rented RTX 6000 Ada. Merger time in ms, for records that end at 2600, 2700 and 2800; the last one is judged.

| | r = 400 | r = 200 |
|---|---|---|
| S96, the new way | 7.795, 7.777, **7.795** | 7.795, 7.787, 7.789 |

| The new way, e at 0.375 and 0.25 | 7.78 | 7.83 | 7.88 | Time moves with the record's end by at most | Word |
|---|---|---|---|---|---|
| r = 400 | −0.068, +0.015: both within 0.10 | −0.118, −0.035: F = 3.42 | −0.168, −0.085: F = 1.99 | 0.018 ms | **approaches** |
| r = 200 | −0.067, +0.009: both within 0.10 | F = 2.88 | F = 1.843, 1.84 asked: barely | 0.008 ms | approaches |

**The two ways, by the reading that needs no reference:**
| Spacing | Today's way | New way | Apart |
|---|---|---|---|
| 0.5 | 8.189 | 7.523 | 0.67 |
| 0.375 | 8.004 | 7.712 | 0.292 |
| 0.25 | 7.909 | 7.795 | **0.114** |

At most 0.16 ms was asked for: **they close**, from both sides, and the published time of about 7.83 ms lies between them on every grid. At r = 200 they are 0.116 ms apart.
- *The predictions:* 7.78 ± 0.04 for the new way: met. "Closes" was expected from it.
- The new way needs 1.56 times the time of today's way at this spacing (28.0 h against 17.9 h).
- **What it is not** (section 12): a pass of check 7, whose criteria need N = 128. That check stays failed until it has been run with its own grids.
- **What follows:** the new way's question is ended; step 2 is not needed for it. Today's way stays "not decided" by the letter, by the reference 7.78 alone.
- Cost: both runs together 46 h, about $34 of the $45 allowed. All files are home with equal checksums, and the computer has been given back.
