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
