# Side by side: the head-on collision

25 December 2026, before any judged run. The form is that of [the folder](../README.md).

## 1. Question
The head-on check (Sperhake et al. 2011, arXiv:1105.5391, Table I, q = 1, 12.74 M) fails: we find 5.2 % too much radiated energy (3 % allowed; 8.2 % before the repair of Ψ₄), and the final hole is 0.6 to 2 % too light. Neither the distance of the edge nor the spacing at the holes explains the energy (soft-checks/head-on-second, section 6).
**Does an established code show both on the same coarse grid? And where do the two part first?**

## 2. The other code
GR-Athena++, github.com/computationalrelativity/gr-athena, **f534ca0f** (its newest on 25 December), with its own library for two holes, github.com/computationalrelativity/TwoPuncturesC, ec563ae (no licence file; used here only, nothing of it is passed on). Built on iconia, g++ 15.2:
`configure.py --prob=z4c_two_punctures --nghost=3 -z -z_cx -omp -hdf5 -h5double -gsl`. Unchanged source.

## 3. The common problem
Two equal holes at rest, bare mass 0.5 each, 12.74 apart; time-symmetric, so the data are the sum of two known terms in both. Lapse ψ⁻² and no shift at the start; 1+log and Gamma driver (¾, η = 2) with advection; Z4c, κ₁ = 0.02, κ₂ = 0; derivatives of 4th order, dissipation 0.1 of 6th; Runge–Kutta 4; floor of χ 10⁻⁶; edge at 96.
**Two spacings**, everything else alike: `medium` as run A (2 at the edge, 1/16 at the holes, 8 cells to a hole's mass) and `coarse`, 1.2 times wider (6.7 cells). The coarse pair runs first. To t = 180.

| Differences that remain | GR-Athena++ | Roemer |
|---|---|---|
| outer edge | Sommerfeld for K̂, Θ, Γ̃, Ã only | for all, with the interior's rate |
| det γ̃ = 1, tr Ã = 0 | imposed | drift freely |
| one term of the Ricci tensor | published form | evolved Γ̃ |
| boxes round the holes | one long fixed box a level: half-lengths along × across the line 12 × 6, 9 × 3, 7.5 × 1.5 at the three finest spacings | cubes that follow each hole and merge, half-widths about 4.5, 2.3, 1.1 |
| between levels | its own transfer, one time step for all levels | ours, a step for each level |
| points | cells' centres, half of space (mirror) | grid points, all of space |
| relative to the holes, the points of the finest level | the same places | the same places |
| line of the collision | x | z; its modes are turned (l = 2: m = 0 is −½ of ours, m = ±2 is √⅜) |
| Ψ₄ | its own | ours, checked in section 4 |

## 4. What is compared
From the first steps on, every 0.5 (medium) or 0.6 (coarse), at the same times in both: in the plane through both holes the **lapse, χ and K = K̂ + 2Θ**, on the points of the finest level common to both (the same places), and at r = 25 to 45 from each code's own level by interpolation; the first time and place where the difference passes 10⁻⁴, 10⁻³ and 10⁻², with χ > 0.05 (outside the holes' inner parts) told apart from the rest.
Then the holes' paths; the waves at r = 25, 30, 35, 40, 45; the energy, by our tool `soft-checks/tools/headon_energy.py` for both; the irreducible mass of the final hole.
**One reader for both waves:** the other code saves its whole state at t = 110. Ψ₄ at r = 30 is computed from those fields by a small program of its own (from the equations) and compared with its own number. The same program on a known wave first.

**Two spacings:** for each number d = ours − theirs. d shrinks by at least a third from coarse to medium: the grids' own error (4th order would give 0.48). It keeps its size within a fifth: a real difference. Between: not decided.

## 5. Criteria and predictions

| | Criterion | Prediction |
|---|---|---|
| **Start** | at t = 0 lapse and χ agree to 10⁻⁶ of their value on the common points of the finest level, for χ > 10⁻⁴. If not: nothing further is judged until the reason is known | met |
| **W, the waves are ours** | at r = 25 to 45 the energy through each sphere, l = 2 and 4: *shared* if ours and theirs are within 2 % at every sphere; *different* if more than 3 % apart at all; else in part | shared |
| **E, the excess is ours** | the energy by the tool: *ours* if theirs lies within 3 % of the published value and ours does not; *the method's or the reading's* if theirs is outside on the same side | the reading's |
| **M, the light hole is ours** | the loss of mass that should not be there, 0.99946 − (smallest M_irr from t = 100 to 180): *shared* if theirs is at least half of ours; *ours* if at most a fifth | shared |
| **P, the paths** | distance of the holes at the same time apart by at most 0.05 until they are 1 M from each other (gauge, so it tells little) | met |

A row counts when both pairs of spacings give the same answer. Reported in any case, and at once when seen in the coarse pair: where the codes part first.
**Not concluded:** which code is right where both miss; anything about orbiting or spinning holes. W *shared* does not clear the evolution of an error both make.
**Seen before this was written:** all of our own run A and the first judgement's coarse run (their numbers are in head-on-second); of the other code only the time a trial to t = 0.5 took, one line of its waves (for the signs of the modes) and one position of a hole.

## 6. Cost and order
The trial took 27 steps in 124 s with 12 threads beside much other work: 9.6·10⁹ point updates for the coarse run, 2·10¹⁰ for the medium one. Measured again in the first minutes of the run on the quieter computer. Ours: about 15 and 25 minutes on the card.
Order: coarse pair, first report as soon as both have t = 20; medium pair. Each run once; a crash is reported and repeated only if it came from outside. No setting is tuned. 16 threads, nice 19; the star runs C3 and E2 wait meanwhile (D109).

## 7. First look at the coarse pair, 25 December, 23:25 (t up to 34; nothing judged)

- **Start:** lapse and χ agree to 4·10⁻¹⁴ on the finest level. Met.
- **Where they part first:** K at the edge of our finest boxes, 7.6·10⁻⁴ at t = 0.6; it then falls. After that the difference round the holes grows evenly, without a jump: lapse 3.5·10⁻³ at t = 20, 9.6·10⁻³ at t = 32. At r = 25 up to 7·10⁻⁴ from t = 14 on, first at the face of our box of half-width 24; at r = 35 and 45 up to 2·10⁻⁴ and 9·10⁻⁵, from t = 26 and 31 on.
- **It is a shift of the holes, and hardly anything else** (`tools/shifted.py`, added after this first look). The centre of the dip of χ, read in the same way from both codes' fields, lies nearer to the middle in ours by 0.0037 at t = 18 and 0.0104 at t = 29.4 (1.5 % of the way fallen). With our fields moved by that much the difference of the lapse falls from 8·10⁻³ to 3·10⁻⁴, that of χ from 6·10⁻³ to 1.5·10⁻⁴.
- **The paths of row P are not comparable as they stand.** By the two trackers our holes seem to be ahead by 0.019 each at t = 18 and 0.042 at t = 30. Most of that is **our tracker**: it runs ahead of our own hole's dip of χ by 0.015 at t = 18 and 0.030 at t = 30, which is the way the hole covers in 0.55 units of time, steadily from t = 8 to 44. The other code's tracker stays within 0.0011 of its dip. Ours takes one step for each step of the coarsest level (0.6 here), with the shift at the end of the step at the place of its beginning: first order in time. It places boxes and the first guess of a horizon, and is what a run reports as the path; the evolved fields do not contain it otherwise. Row P is therefore reported by both readings, and the reading from the fields is the one that says something about the evolution. This is a change made after seeing data and is told as such.
- **Not known yet:** whether the shift that remains is the grids' own error. The second spacing decides.

## 8. The final hole must be read on a finer level: an addition to our runs, 25 December, 23:25

Our run files read the horizon on level 3, 2.2 to 2.7 cells to its radius. The verdict of the second judgement (soft-checks/head-on-second, section 7) showed that nothing can be read there, not even from a hole of known mass. `medium.toml` therefore reads it on levels 4 and 5 as well (5 and 11 cells), and the coarse run, already done, is repeated as `coarse_horizon.toml` with these readings added; its evolution must come out the same, to the last digit. **Row M uses level 5 where a horizon is found there, else level 4;** both are reported. Settled before any mass of ours from these levels was seen, and before any mass of the other code.
Row M asked whether the other code's hole is too light as well. Our own 0.6 to 2 % were read on the coarse level, so its premise may be gone; if ours is then within 0.003 of 0.99946, M is answered: there was no light hole.

## 9. Short waves in our Ψ₄: a further addition to our runs, 26 December, 00:55

**Seen in the coarse pair (nothing judged):** from output to output our l = 2, m = 0 of Ψ₄ jumps by up to 10⁻⁴ (its peak is 5 to 6·10⁻⁴); the other code's is smooth, on the same spacing at the spheres.
- Periods 3 to 7, that is waves of 3 to 6 cells of the level that holds the spheres (1.2). Rough part (fourth differences) at r = 25 / 30 / 35: 1 to 2·10⁻⁶ in ours, 0.1·10⁻⁶ or less in the other code's from t = 45 on. l = 4, m = 4, which two holes on a line do not radiate, carries as much of it.
- It does not die out: from t = 110 to 180, with one hole at rest, it is as large as before.
- **It does not come from the spacing at the holes:** in the second judgement's run C (holes twice as fine, levels further out alike) it is the same as in run A to 1 % at every sphere. Dissipation at the holes does not change it either (extra run with √χ).
- It falls slowly with the spacing: from 2.4 to 2 at most a third, at some spheres not at all.
- In lapse, χ and K the part with periods below 5.5 is, from t = 60 on, about twice the other code's on both sides of our box of half-width 24.

**Question:** is it made by the reading (interpolation, second derivatives) or is it in the fields? And where does it start?
**Added to `medium.toml` and `coarse_horizon.toml`, neither of them started yet:** Ψ₄, H, M and Θ in the plane at every output, on the three coarsest levels; the whole state on levels 2 and 3 at t = 66 and 132 (coarse), 55, 110 and 165 (medium). Outputs only: the evolution must stay the same to the last digit (coarse against coarse_horizon).
**How it is read, settled before the runs:**
- `tools/psi4.py` (written from papers only) on our saved state at r = 25 to 45, beside our own number. Within a tenth of the short waves' size (3·10⁻⁵): *in the fields*. Our own number off by more than half of that size and psi4.py's near the other code's: *the reading*. Else in part. The same program on the other code's state at t = 55 and 110.
- The part of Ψ₄, H and M with periods below 5.5 by distance from the middle, on each level: the source is where it is largest beside a face, or it is spread evenly (waves caught between faces).
- Both spacings.

**Prediction:** in the fields, made at the faces between levels.

## 10. The coarse pair to t = 180, 26 December, 02:10 (one spacing: no row counts yet)

`results/coarse_waves.txt`. Energies are shares of the published value.

- **Their Ψ₄ is read in the same convention as ours but for the overall sign** (factor 1): `psi4.py` on their whole state at t = 110 gives their own number to 1 to 3·10⁻⁶, 0.4 % and 0.1 % where the wave is large. So the row W compares like with like.
- **The main wave, l = 2, is the same:** the best factor between the two is within 0.5 % of one at every sphere. What is left beside it (21 to 33 %) is mostly our short waves.
- **Energy: ours 1.037, theirs 1.006.** On this grid the other code meets the published value and we do not.
- **Three quarters of the difference are our short waves:** split by frequency, ours holds 0.023 above ω = 0.6 (l = 2 and 4), theirs 0.0002. The part below ω = 0.6 is 1.016 in ours, 1.008 in theirs. The main tone of the final hole is at ω = 0.37. A short wave also reaches below 0.6, so the split is not sharp.
- **At spacing 2 this is not all:** the same split of our earlier runs there (A, C) leaves 1.033 and 1.040 below ω = 0.6, with 0.021 above. Their medium run has to say what belongs there.
- By sphere, ours is above theirs by 2.2, 2.1, 2.2, 2.3 and 1.2 %.

| Row | Coarse pair |
|---|---|
| W | in part (between 2 and 3 % at four spheres) |
| E | **ours** |
| M | theirs loses mass: M_irr from 0.9897 at t = 102 to 0.9875 at 180, where 0.99946 was expected. Ours is read by coarse_horizon |
| P | missed by the trackers (0.50 apart at t = 66); our tracker makes part of it (section 7). By the fields 0.020 apart at t = 28.8. Later the outputs of the two codes do not fall together until the holes are one |

## 11. Twelve rings are too few for our spheres: found in our medium run while it ran, 26 December, 02:12

**What was seen** (`results/rings_medium.txt`, `results/short_waves_medium.txt`; our medium run at t = 55 and 110, the independent reader on its saved states):
- **The number on the sphere depends on how many points it has.** Roemer takes 2 l_max + 4 = 12 rings of 24 points unless told otherwise (`n_theta`). Between 8 and 24 rings l = 2, m = 0 wanders by some 10⁻⁵ to 7·10⁻⁵ and l = 4 changes even its sign; from 48 rings on it stands still to about 10⁻⁶. Our own reading is off from the settled value by up to 5·10⁻⁵ (l = 2) and 4·10⁻⁵ (l = 4, m = 4), at a wave of 4 to 6·10⁻⁴.
- **Why:** the fields hold short waves of high angular order. A sphere with few points cannot tell them from l = 2 and l = 4 and counts them there. The other code was given a sphere of 20 subdivisions, some 4000 points; our 48 rings are 4608, ours by default 288.
- **The short waves themselves are in the fields:** in the plane, Ψ₄, H and M carry them on every level. Until t = 45 they grow towards the face of our box of half-width 24 from inside and fall off outside it; later they are largest near that face and the one at 48.

So two things add up: waves made at the faces, which is where section 9 expected them, and a reading that turns them into energy.

**Added to `coarse_horizon.toml` before its start, and as a new run `medium_rings.toml`:** the same spheres a second time with 48 rings. Outputs only.
**Settled before they are seen:** the rows W and E are judged with the reading of the plan (12 rings), and shown beside it with 48. If the excess over the other code falls by more than half at both spacings, the number of points is the main cause of the excess.
**Prediction:** the part of the energy above ω = 0.6 falls to less than a fifth; the energy of the coarse run comes to 1.01 to 1.02.

## 12. The coarse run read with 12 and with 48 rings, 26 December, 02:55 (one spacing: no row counts yet)

`coarse_horizon` repeats `coarse` to the last digit: all 218 series of paths and waves are equal. `results/coarse_rings.txt`.

| Coarse run, share of the published energy | Ours, 12 rings (default) | Ours, 48 rings | Other code |
|---|---|---|---|
| at infinity, by the tool | 1.0374 | **1.0115** | 1.0059 |
| part above ω = 0.6 | 0.023 | 0.0003 | 0.0002 |
| r = 25 / 30 / 35 / 40 / 45 | 1.105 / 1.082 / 1.066 / 1.055 / 1.036 | 1.096 / 1.078 / 1.062 / 1.050 / 1.029 | 1.081 / 1.060 / 1.043 / 1.031 / 1.024 |

- **Same evolution, only more points on the sphere: the excess over the other code falls from 0.032 to 0.006.** Both predictions of section 11 are met. The second spacing has to confirm it.
- With 48 rings the spheres are 0.5 to 1.8 % above the other code's (12 rings: 1.2 to 2.3 %).
- What is left of the wave beside the other code's falls from 21 to 33 % to 11 %; the holes of the two codes meet at slightly different times, which is part of that.
- **The final hole,** t from 100 on, on level 5 (steady to 10⁻⁴): 0.9918 to 0.9919 here and 0.9953 to 0.9954 in the medium run; 0.99946 expected. So 0.0076 are missing on this grid and 0.0041 on the finer one, an order of about 3.4: the grids' own error. The other code misses 0.0120 at t = 180 on the coarse grid. Row M on this spacing: shared.

## 13. Our medium run read with 12 and with 48 rings, 26 December, 03:25 (the other code's medium run is still going)

`medium_rings` repeats `medium` to the last digit. `results/medium_rings.txt`.

| Ours, share of the published energy | 12 rings | 48 rings |
|---|---|---|
| coarse (2.4), at infinity | 1.037 | 1.012 |
| medium (2.0), at infinity | 1.052 | **1.031** |
| medium, part above ω = 0.6 | 0.019 | 0.0003 |
| medium, r = 25 / 30 / 35 / 40 / 45 | 1.104 / 1.081 / 1.067 / 1.065 / 1.045 | 1.100 / 1.079 / 1.065 / 1.059 / 1.041 |

- **The short waves leave the reading here too.** They were 0.026 of the excess on the coarse grid and 0.020 on this one.
- **But about 3 % stay on the finer grid, and section 12 said too much:** "most of the excess" holds for the coarse grid only. There, something else hides the rest: with 48 rings the energy *rises* from the coarse grid to the medium one, by 0.004 at r = 25 and by 0.012 at r = 45. The farther the wave has run over the coarse grid, the more it has lost. So the good agreement of the coarse run is in part two errors against each other.
- If this loss shrinks at 4th order, r = 45 comes to about 1.05 and the line to infinity to about 1.05 as well. That would be the old 5 % again, without the noise.
- **What decides:** the other code's medium run. If its energy rises in the same way, the loss is the grid's in both, and the rest lies in the way to infinity from spheres this near or in the published value (own uncertainty 1 to 4 %). If it stays at 1.006, the rest is ours.

## 14. Both pairs complete, 26 December, 09:30: the judgement

`results/medium_waves.txt`, `results/medium_shifted.txt`, figure `results/both_codes.png`. Their Ψ₄ on the medium grid was checked again with `psi4.py` on their saved state at t = 110: own number and that of `psi4.py` agree to 1 to 3.4·10⁻⁶ (largest wave 3.5 to 6·10⁻⁴).

| Energy over the published one | Ours, 12 rings | Ours, 48 rings | Other code |
|---|---|---|---|
| coarse, at infinity | 1.037 | 1.012 | 1.006 |
| medium, at infinity | 1.052 | 1.031 | **1.022** |
| coarse, r = 25 / 30 / 35 / 40 / 45 | 1.105 / 1.082 / 1.066 / 1.055 / 1.036 | 1.096 / 1.078 / 1.062 / 1.050 / 1.029 | 1.081 / 1.060 / 1.043 / 1.031 / 1.024 |
| medium, the same | 1.104 / 1.081 / 1.067 / 1.065 / 1.045 | 1.100 / 1.079 / 1.065 / 1.059 / 1.041 | 1.086 / 1.064 / 1.050 / 1.043 / 1.032 |

**The rows, as the plan reads them (12 rings), and with 48 rings beside it**

| Row | 12 rings, judged | 48 rings |
|---|---|---|
| **Start** | met on both grids (4·10⁻¹⁴ and 10⁻¹⁵) | |
| **W** | **in part** on both: 1.2 to 2.3 % apart (coarse), 1.2 to 2.1 % (medium; one sphere above 2 %) | shared on both: 0.5 to 1.8 % and 0.8 to 1.5 % |
| **E** | **ours** on both: theirs within 3 % of the published value, ours not | coarse: both within. Medium: ours by the letter (1.031 against a limit of 1.030), 0.009 above theirs |
| **M** | **shared** on both: ours misses 0.0076 and 0.0042, theirs 0.0120 and 0.0073 | |
| **P** | **missed** on both, by the trackers and by the fields | |

**What it says**
- **The excess of the old check was ours, and its main cause was the reading.** With 48 rings the excess over the other code falls from 0.032 to 0.006 (coarse) and from 0.029 to 0.009 (medium). By the rule of section 11 the number of points is the main cause.
- **The question of section 13 is answered: the other code's energy rises too,** by 0.017 from the coarse grid to the medium one, ours by 0.020. So most of the 3 % left on the medium grid is not ours alone: the coarse grid loses wave in both, and the way to infinity from spheres as near as 25 to 45 gives too much in both. That fits the third judgement (soft-checks/head-on-third): from spheres at 40 to 60 the energy is 1.009, from 25 to 45 it is 1.044, the same run.
- **A small difference stays, and we do not know its cause.** On four of five spheres ours is higher by 0.013 to 0.019, and this shrinks by only 8 to 17 % between the grids: by the rule of section 4 a real difference, not the grids' error. In the wave itself it is 0.5 to 0.7 % of the height. At r = 45 it grows from 0.005 to 0.009. It is smaller than the 3 % allowed, and the published value cannot tell which of the two is nearer.
- **The light hole is the grids' own error, in both.** Ours stands still from t = 100 to 180 (to 2·10⁻⁴); the other code's goes on losing 0.0019 on the medium grid and 0.0025 on the coarse one.
- **The paths:** the holes lie nearer to the middle in ours, on the medium grid by 0.0025 each at t = 18 and 0.0057 at t = 27, two thirds of the coarse grid's 0.0037 and 0.0087. That is just at the limit of what section 4 calls the grids' own error. By the fields the distance is off by more than the 0.05 allowed from about t = 52 on (0.11 at t = 66). With our fields moved by the shift, lapse and χ agree to 2·10⁻⁴ until t = 33.

**Predictions:** Start met, M met; W only with 48 rings; E wrong (the reading was to blame, but ours, not one that both share); P wrong. Section 9 (short waves in the fields, made at the faces) and section 11 met.
**Not concluded:** anything about orbiting or spinning holes, or which code is right in the last 0.9 %.
