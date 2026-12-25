# Why the merger misses its mark: plan of the diagnosis

Written 23 December 2026, before the analyses below were made. Nothing here moves a mark: soft check 7 stays **failed** whatever this finds.
The marks and the measuring method are those of `../plan_series.md`; every other number made here is a diagnostic, not a judgement.

## The question
Merger times 8.01, 8.08, 7.92 ms at N = 64, 96, 128 (mark 7.80 ± 0.09 ms at N = 128, and monotonic convergence), frequency 1297 to 1309 Hz at N = 64 (mark 1340 ± 20).
0.12 ms is 24 M☉ of 1610, and at the merger time's sensitivity to the angular momentum about 0.1 % of J. So small errors matter, and many are candidates.

## Already known when this was written (not predictions)
- Everything in `../results/README.md` and `../plan_series.md`.
- From reading the papers for this plan: the published merger times at a spacing near ours scatter by more than the miss: GR-Athena++ 7.28 ms (554 m), BAM with
  WENO-Z 7.83 ms and BAM with the entropy-limited scheme 8.48 ms (both 461 m), all in one figure (Cook et al. 2023, Fig. 19). An older series of the same
  data set, BAM with CENO (Thierfelder et al. 2011, arXiv:1104.4751, sec. VI, "Metric waveforms"), gives 7.12, 7.32, 7.47, 7.59 ms in retarded time at 460, 370, 290, 230 m, still rising.
- The same paper varies the shift's damping η: larger η merges earlier; the phase at the merger differs from η = 0 by 0.43, 0.90, 2.25, 3.20 rad for η = 0.1, 0.3, 0.6, 0.9 (at 370 m). We use 0.25, GR-Athena++ 0.67.

## Hypotheses, analyses, and what each would show

**A. Do both sides measure the same thing?**
- A1. *The published curves.* Fig. 19 and Fig. 18 of Cook et al. are vector drawings: take the curves from the drawing's own coordinates (better than the pixel reading used so far) and repeat the
  marks from them: merger lines, frequency where the line crosses the curve, phase differences. If the marks were misread, lines and curves will say so. *Prediction:* the times agree with the pixel reading to 0.02 ms.
- A2. *Definitions.* Vary what the papers leave open: mass in r* and in the frequency (2.998 or 3.030), coordinate or areal radius, extraction radius 100 to 400 and extrapolation, cut-off, integration order,
  peak of |h| against peak of |ψ₄|. True (definition explains the miss) if one admissible variant moves all runs by more than 0.09 ms or 20 Hz; *prediction:* none does, at most 0.03 ms and 15 Hz.
- A3. *Extraction.* Peak time in retarded time against radius, and amplitude and phase against 1/r. The wave at r = 400 has a wavelength of about 110 to 230 on a spacing of 12 to 16. True if the merger time's
  spread over the radii 200 to 400 exceeds 0.05 ms, or if the spread between runs shrinks at a smaller radius. *Prediction:* false.

**B. When do the runs part from each other and from the published ones?**
- B1. Orbital phase of the tracks and GW phase at each radius against time, pairwise; the curve of ω̇ against ω, which does not depend on time and phase offsets. Early parting (t < 200): initial data and gauge settling. A kink at t = 96 or
  426 to 432: the boxes' merging. Growth like the inspiral's own instability (a small early offset amplified): dissipation or initial energy and angular momentum. Late parting: tides, contact, the shock.
  *Prediction:* steady growth without a kink at the boxes' merging; the coarse run parts from the others from the start.
- B2. The same against GR-Athena++ (N = 64, and N = 96 and 128 rebuilt from the phase differences of the drawing) and the two BAM runs.
- B3. Energy against angular momentum, E_b(j), from ψ₄'s modes, against Fig. 18, and j at the merger. If our runs follow the published curve and only the time along it differs, the *rate* of loss or numerical dissipation is
  the matter; if they leave the curve, the conservative dynamics (tides, stars' structure) is.

**C. What in the numerics makes the difference?** Existing pairs of runs that differ in one thing:
- C1. *Dissipation:* `bns_n64_ko01_failed` (0.1) against `bns_n64` (0.5), same grid and build family; both passed the merger. True if the time moves by more than 0.05 ms. *Prediction:* 0.1 merges later or equal; no more than 0.05 ms.
- C2. *Rest-mass loss at the surface:* 0.9 against 0.9.3 (`keep_density`). Known: 0.024 ms. Too small to be the cause at N = 64; at N = 128 the loss was 1.6 times larger, so up to 0.04 ms.
- C3. *Rest mass of the initial data on the grid:* 3.24801, 3.24913, 3.24954 against 3.25001. Point values at the cell centres are taken as cell means. If the deficit falls as h² it is the quadrature; its angular momentum deficit then has the size of the
  miss (0.06 % at N = 64). *Prediction:* it goes as h², so it converges and cannot explain N = 128 (0.015 %).
- C4. *The stars before the merger:* ρ_max(t), drift and oscillation, in the three runs, beside the drift of one star in equilibrium (separate study). A steady fall of ρ_max means an expanding star, larger tides, an earlier merger.
  *Prediction:* drift falls with the spacing and has the wrong sign to explain a late merger.
- C5. *Time step:* `bns_expB_cfl0125` branches after the merger; it can say nothing about the inspiral unless its record begins before t = 1600. To be checked first.
- C6. *Second-order couplings:* metric at the cells as the mean of eight corners, stress-energy at the points as the mean of eight cells, linear prolongation at box edges. They act as h² ∇²/8. Read the code; judge the size on a TOV star, where the balance is exact.

**D. New runs on the processor at low resolution**, with initial data made by the exporter if it can be built. The series files' grids scaled to N = 32, 40 and 48 (spacings 0.75, 0.6, 0.5), t_end about 2100 (or 1900 if too slow), same scheme.
The cost goes as N⁴; at N = 48 about 12 h on 8 threads. Each variant changes **one** thing against a base run at the same N:
- D0. the base at N = 32, 40 (48 if the first two are of use): continues the clean series downwards. With N = 64 it gives an order without paying for anything.
- D1. η = 0.5 (0.67 would break η Δt ≤ 2 on the coarsest level; with one coarse level fewer it is allowed).
- D2. dissipation 0.1.
- D3. the common region at the finest spacing (one static box over both stars, as GR-Athena++): the moving and merging boxes.
- D4. half the time step.
A hypothesis counts as **shown at low resolution** if its variant moves the merger time by more than 0.09 ms and in the direction that closes the gap, and as **excluded at that resolution** if it moves it by less than 0.03 ms.
What happens at N = 32 need not hold at 128; so a shift found there is reported with the spacing and, if there are two spacings, with its trend.
*Predictions:* D0 merges later or irregularly as N falls (as our N = 64 against 128); D1 earlier by about 0.1 to 0.2 ms; D2 less than 0.05 ms; D3 less than 0.05 ms; D4 less than 0.03 ms.

## Stopping rules
- No variant is added because the result of another displeased; additions are written here as amendments with the reason, before they run.
- If N = 32 fails or does not hold the stars together to the merger, N = 40 is the lowest; if N = 40 fails too, part D stops.
- At most 8 threads in all; no run beyond 24 h; D stops when the base pair and D1 to D4 at one resolution are done, or on 25 December at noon.
- If a fault of the program appears: a failing test first, the repair in its own commit, and a list of the runs it changes.

## The initial data (part B of the task)
LORENE built from its public source without root, `lorene-export` against it, then the N = 64 points evaluated and compared with the values used by all earlier runs. **Agreement** means: relative difference of each field below 1e-10 of the field's largest value
(two builds of the same spectral sums). Above that, say how far and in which fields, and do not export N = 96 and 128 before it is understood. If they agree: export for `series_014_n96` and `_n128`, and `roemer check` for both.

# Amendment 1 (23 December 2026, after parts A to C were first looked at, before any new run)

**What the old runs showed, and why part D changes.** (Numbers in `README.md`.)
- The three definitions and the extraction move the time by at most 0.02 ms; dissipation 0.1 against 0.5 moves it by 0.03 ms. Both are out as causes of the time.
- The orbits of the three runs agree to 0.0007 rad and 0.003 in separation until t = 200, then part steadily: the orbital r²ω of N = 64 and N = 96 falls more slowly than that of N = 128, by 0.4 to 0.6 % of itself at t = 800. No kink at
  t = 96, 426 or 432. The radiated angular momentum differs ten times less. So the difference is an artificial torque, steady through the inspiral.
- **The three old grids are not a disordered set.** N = 96 against N = 128 is a uniform refinement of *every* level by 4/3 (8 levels each; boxes equal within 4 %). N = 64 has N = 128's *outer* spacings (24, 12, 6, 3, 1.5, 0.75) and lacks its finest level. So the three differ in two numbers,
  the outer spacing h_o (24, 32, 24) and the finest h_i (0.375, 0.25, 0.1875).

**New hypothesis E: the merger time has two errors,** T = T₀ + a h_oᵖ + b h_iᵖ. Three runs, three unknowns, so the fit itself proves nothing; what it says (times 8.008, 8.065, 7.918 of the fixed method, a and b in ms at N = 128's spacings):

| order p | a (outer levels) | b (finest) | T₀ | predicted clean N = 96 | predicted clean N = 128 |
|---|---|---|---|---|---|
| 2 | 0.159 | 0.030 | 7.729 | 7.853 | 7.799 |
| 3 | 0.094 | 0.013 | 7.811 | 7.870 | 7.836 |
| 4 | 0.062 | 0.006 | 7.850 | 7.881 | 7.860 |

If E holds, the outer levels carry most of the error, the old N = 96 was late because its outer grid was the coarsest, and the planned series, which refines everything, passes 7a and 7d. If E is wrong the series may well not.

**Test of E on the processor**, cheap because the finest spacing is 0.75: runs that differ in the outer spacing only, or in the finest only.
- E1: 6 levels, h_o = 24, h_i = 0.75: 65³ per level (half-widths 768, 384, 192, 96, 48), stars' boxes of 37³ (half-width 13.5) that merge as in the series. N = 64's levels without its finest, a little smaller to save time.
- E2: 7 levels, h_o = 48, h_i = 0.75: 33³ per level at the same half-widths, so each region down to r = 48 has twice E1's spacing; then 49³ of spacing 1.5 (half-width 36) and the same stars' boxes.
  The coarsest step is 12, so η must be at most 0.166: E1 and E2 are both run with η = 0.15.
- E3: E1 with η = 0.25, against the old N = 64: the finest level alone. E3 against E1: η alone. E4: E1 with η = 0.5: η again, the direction of GR-Athena++'s choice.
*Predictions of E:* E2 later than E1 by 0.48 ms (p = 2), 0.66 (3), 0.93 (4); E3 later than N = 64 by 0.36 (p = 2) or more. **E is refuted** if E2 − E1 is below 0.15 ms or negative.
If the runs are too slow to reach the merger, the difference of r²ω at t = 600 is judged instead: E demands that E2 lies above E1 by more than N = 64 lies above N = 128 (0.4 %).
*Prediction for η* (from the published trend): E4 earlier than E3, by 0.1 to 0.3 ms.
D0 to D4 are replaced by these; D3 (one static box) and D4 (half the step) follow on E1's grid if time allows. The stopping rules stand.

# Amendment 2 (23 December 2026, before any of the runs E1 to E5)
- E4 cannot have η = 0.5: with a coarsest step of 6 the damping would be unstable (η Δt = 3; the program refuses more than 2). **E4 is E1 with η = 0.05**, so that E4, E1, E3 have η = 0.05, 0.15, 0.25. *Prediction:* later with smaller η, by 0.05 to 0.2 ms over this range.
- **E5 is E2 with η = 0.05.** Reason: in E2 η Δt = 1.8 on the coarsest level, where the third-order step no longer damps the shift smoothly (its factor is −0.15 instead of 0.17); the old N = 96 stood at 2.0, the two others at 1.5. E5 against E4
  shows the outer spacing with η Δt small (0.6 and 0.3). If E2 − E1 is large and E5 − E4 is not, the cause is the damping's step on the coarsest level and not the spacing as such.
- Order: E1 and E2 together, then E4 and E5, then E3.

# Amendment 3 (23 December 2026, before any result of E1 to E5)
The processor is shared: E1 and E2 advance by about 1 unit of time a minute, so 1900 would take days. All five runs therefore end at **t = 648** with their last checkpoint kept (they can be continued to the merger), and the rule for that case applies: r²ω at t = 600 is judged,
E2 above E1 by more than N = 64 lies above N = 128 (0.3 to 0.4 %): **E holds**; above by less: **not shown**; E2 not above E1: **E is refuted**. The comparison is `tools/judge_low.py`, written before the first result. (E1 and E2 had run for 16 minutes, to t = 18 and 24, and were
started again from the beginning with the new end; nothing was judged from them.)

# Amendment 4 (23 December 2026, 06:25, by the lead session; E1 and E2 had run 5 minutes on the processor and no result had been seen)
- E1 to E5 move to the RTX 4090, one after the other, and go to **t = 2496**, past the merger, as amendment 1 first wanted: about an hour each at most. Nothing else in the files changes, and the program is the same (9e6e8227). The processor runs are stopped and not used.
- **Judged first is the merger time** (amendment 1): E2 later than E1 by 0.48 ms (p = 2) or more is what E predicts; below 0.15 ms or negative, **E is refuted**; between 0.15 and 0.48 ms, **not shown**. The rule for r²ω at t = 600 is reported beside it; if the two rules disagree the answer is "not shown".
- The time: peak of |h₂₂| at r = 300 with the ramp of `tools/merger_marks.py` over the last 150 of the record, the record ended at the same t for all five; the range over ends 100 and 200 earlier is given. No mark of check 7 is judged from these runs.
- No N = 48 run: at that spacing the boxes of the series cannot be reproduced (points must be 1 more than a multiple of 4), so it would not be the same series.
- Order on the card: E1, E2, then other work, then E4, E5, E3.

# Amendment 5 (23 December 2026, 17:30, before E2 has started; E1 has ended, its waves have not been read)
- **The merger time is taken at r = 200, not r = 300, in all five runs.** Ψ₄ exists only up to 5 points from a box's face, and the program (9e6e8227) takes a sphere on the finest box with 3 cells to spare; the interpolation then mixes in zeros (found on
  feat/stable-interface-0.15, f9685449; harmless from 6 cells on). In E2 and E5 r = 300 lies 3.5 cells of 24 from the face at 384; r = 200 has 7.7 cells there and 15.3 in E1, E3, E4. The run files stay as they are.
- r = 100 (7.7 and 15.3 cells) is given beside it; r = 300 is reported for E1, E3, E4 only. If r = 100 and r = 200 differ in E2 − E1 by more than 0.15 ms the answer is "not shown".
- The sphere at 200 lies on spacing 12 in E1 and 24 in E2. The waves are resolved worse in E2, which can move the time measured by itself; the difference between the two radii is the only check of that here, and it is said beside the answer.
- Everything else of amendment 4 stays: 0.48 and 0.15 ms, the ramp, the ends. Tool: `tools/judge_time.py`, committed with this.
- The merger at N = 64 (`series_014_n64`) and the older series are not touched: all their spheres have 10 cells or more.

# Amendment 6 (24 December 2026, 08:00; D83, step 0 of S-9; E3 and E4 are judged, neither new run has started)
**Question.** At a finest spacing of 0.75 the merger comes 0.257 ms later with η = 0.25 (E3) than with 0.05 (E4). η is a choice of coordinates. Does this spread vanish with the spacing, as an error of the grid must?

**Runs.** E6 is E4 (η = 0.05) and E7 is E3 (η = 0.25), each with *every* level refined by 1.5, on the graphics card with the same program (9e6e8227), to t = 2496.
- Outer spacing 16, finest 0.5; 6 levels of 97³ at the half-widths of E3 and E4 (768 … 24); steps smaller by the same 1.5. LORENE's data are evaluated anew at the new points.
- The stars' boxes have 53³ points, half-width 13.0 instead of 13.5: 55 points, which would keep 13.5, are refused (the count must be 1 more than a multiple of 4). It is the same in E6 and E7.
- The track, the fluid and the waves are written every 4 instead of 6, because the coarsest step is 4 instead of 6.
- A factor of 2 would keep every box exactly, but needs about 35 GB; the card has 24. E6 and E7 need 16.4 GB (`roemer check`) and about 3 to 4 hours each (E3 took 45 minutes; 1.5⁴ = 5.1 times the work).
- Between E6 and E7 only η differs.

**Measured:** S = merger time at η = 0.25 less that at 0.05, as in amendment 5: r = 200, ramp 150, record cut at t = 2496. S(0.75) = +0.257 ms; +0.235 and +0.248 with the record cut 100 and 200 earlier; +0.266 at r = 100.

**What each outcome means**, for |S(0.5)|:

| | \|S(0.5)\| | conclusion |
|---|---|---|
| A | ≤ 0.140 ms, that is 0.257 / 1.5^1.5: order 1.5 or better | the spread is an error of the grid that vanishes. η is no reason to doubt the series, and what is left of it at N = 64 (0.375) is at most about 0.09 ms at that order |
| B | ≥ 0.210 ms, that is 0.257 / 1.5^0.5: order 0.5 or less | the spread does not vanish at these spacings. The merger time of our runs then carries at least 0.2 ms that depends on a coordinate choice; the cause (the coupling of shift and fluid, the box edges, the reading of the time at finite radius) is looked for before any finer or rented run |
| C | between | not decided |

- **Not decided** also if S(0.5) at r = 100 and r = 200 differ by more than 0.05 ms, or if S(0.5) moves by more than 0.05 ms between the three ends of the record. (At 0.75: 0.009 and 0.022.)
- If S changes sign and is small, that is A, and it is said that no order can be given.
- Expected: order 2 to 3, S = 0.076 to 0.114 ms, outcome A. My last two predictions about these runs were wrong in sign.
- Two spacings give one order and no proof that it holds: A does not show the size of the spread at N = 96 or 128.
- Beside it, not judged: how far the merger time itself moves from 0.75 to 0.5 at each η, and where E7 lies against N = 64 (η = 0.25; 7.98 to 8.01 ms).
- **No mark of check 7 changes and nothing is rented** because of these runs. Check 7 is not judged from them.

**Stopping rules.** Each run is made once. One that stops with an error or does not reach t = 2496 is reported so, and S is not measured; it is not repeated with other settings. A run ended from outside goes on from its checkpoint, and that is said.
Tool: `tools/judge_eta.py`, committed with this; tried on E3 and E4 in the place of the new runs.

# Amendment 7 (24 December 2026; before E6 and E7 have started): a third spacing, twice as fine as E3 and E4
**Not approved and not queued.** It needs a rented card, which the Author decides on once E6 and E7 are judged. It is written now so that their result cannot shape it.

**Runs.** E8 (η = 0.05) and E9 (η = 0.25), `runs/e8.toml`, `runs/e9.toml`: E4 and E3 with every level refined by 2. Outer spacing 12, finest 0.375, 6 levels of 129³, boxes of 73³, so *all* half-widths are those of E3 and E4 (in E6 and E7 the
stars' boxes are 13.0 instead of 13.5). Written every 3. Between them only η differs. 0.375 is the finest spacing of the series' N = 64, with another ladder of levels.
- **Memory**, from `roemer check` on the same grid with two polytropes in the place of LORENE's stars: 32.5 GB at the start and **up to 43.4 GB when the stars' boxes merge**. The 35 GB of amendment 6 are the start only. A card of 48 GB, with about 4 GB to spare; not one of 40.
- **Time:** 2690 s for E3 on the RTX 4090, times 2⁴: **about 12 hours each at that card's speed, 24 for both** (an estimate; the cards' speeds differ). E7's measured time will correct it.
- LORENE's values at the new points are evaluated here first (E6's took 5 minutes with 6 processes; 2.4 times the points, about 4 GB to send).
- The same program as E3 to E7 (9e6e8227), so that the spacing is the only difference.

**When it is worth its price.** Outcome A or C of amendment 6: yes. Outcome B: **no**; amendment 6 says that the cause is looked for first, and that stays. If E6 or E7 is not measured: not before that is understood.

**What it decides**, by `tools/judge_eta3.py`, on r = 200, ramp and record as in amendment 6:

| | rule | meaning |
|---|---|---|
| 1. The spread S(0.375) | ≤ 0.091 ms (0.257 / 2^1.5) and not larger than S(0.5), or than 0.05 ms if that is more | *vanishes*: a choice of coordinates does not decide the merger time at the spacing of N = 64 |
| | ≥ 0.182 ms (0.257 / 2^0.5) | *stays*: about 0.2 ms of our merger times hang on η; no finer run before the cause is known |
| | between, or radii or record ends differ by more than 0.05 ms | *not decided* |
| 2. The merger time at each η | the differences T(0.5) − T(0.75) and T(0.375) − T(0.5) have the same sign and a ratio of at least 2.39 (order 1.5; order 2 gives 2.86), or both are at most 0.02 ms | *converges*: three spacings refined together do what the old series, whose levels were not refined together, does not (8.01, 8.08, 7.92 ms). The order and the limit are given |
| | otherwise | *does not converge* at these spacings, and no finer run of the series can be expected to settle check 7 |

- If both η converge, their limits must agree; the difference of the two is reported as the uncertainty of the limit. It is compared with the paper's 7.80 ms as an observation.
- Expected: 1 vanishes, S(0.375) of 0.03 to 0.065 ms; 2 I do not know. My record on these runs is poor.
- **No mark of check 7 changes, and check 7 is not judged from these runs**: another ladder of grids than the paper's.
- Stopping rules as in amendment 6. At most these two runs.
