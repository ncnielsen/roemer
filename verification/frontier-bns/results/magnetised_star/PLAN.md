# Plan: what takes the magnetised star's energy? (written and committed before the runs, 23 December 2026)

**Question.** The check "a single magnetised star at rest" failed: at t = 507 (2.5 ms) E_mag had fallen by 24.2 % at
h = 0.25 (369 m) and 21.5 % at h = 0.15 (221 m), order 0.22, where 1.5 was required. Why?
The mark is not touched here, and the check stays failed whatever comes out.

## What was measured and what was inferred before (results/emag_diagnosis, results/emag_pcut004)

- Measured: the two runs' losses; on one level, fixed spacetime, h = 0.35 and 0.25, 4 B and B/10, **to t = 30–47 only**, the work on
  the fluid and the rest ("numerical", order 3.5).
- Inferred: that work is the cause **at t = 507**. This rests on scaling 4 B at t = 48 to 1 B at t = 192, and on an extrapolation with an
  assumed order. No budget exists at the field and the time the check was judged at, and none beyond t ≈ 47.
- Not tried: a star that is in equilibrium *with* its field, the only case in which the check's assumption (no continuum loss) holds.
- The test of that diagnosis no longer starts on `main` (its run file holds keys that are refused since the merge of
  fix/silent-refusals-0.14); repaired on this branch.

## Hypotheses

- **H1, work:** the field is laid on a star that is in equilibrium without it; its force moves the matter and the field pays. Independent of h, ∝ B².
- **H2, diffusion that does not converge** (a fault or a limiter's floor): independent of B as a fraction; present in a star in equilibrium with its field.
- **H3, a sink at the edge:** atmosphere, floors, resets, the box's boundary.
- **H4, something only the full runs have** (refinement, live spacetime).

## Runs (processor; test `magnetised_star::experiment`)

The check's star, table, field energy (6.995 × 10⁻⁶) and scheme on one level of half-width 8.4–8.5, spacetime fixed, to t = 560 (at least 512).

| | Star | h | Separates |
|---|---|---|---|
| A | the check's field (P_cut = 0.4), 1 B | 0.5, 0.35, 0.25 | budget at the check's own field and time: loss = work + rest |
| B | field **in balance** with the star (twisted torus, α B_φ = λ A_φ; confined to R_c = 3.63, the radius of the check's field), same energy | 0.5, 0.35, 0.25 | H1 against H2: here the continuum loss is zero |
| C | A's field, fluid held at rest (box half-width 5) | 0.5, 0.35, 0.25 | the scheme's diffusion alone; the known answer is a static field |
| D | A's field, B/10 | 0.35 | work 100 times smaller, diffusion the same fraction |
| E | A with four levels and Z4c, if time allows | 0.35 | H4 |

R_c is set from the check's field, not from trial runs of B's loss. h = 0.15 is too expensive on the processor (over 30 h).

## Predictions at t = 507 (fractions of the initial energy)

| | H1 | H2 |
|---|---|---|
| A, h = 0.25: loss of E_mag | 0.24 ± 0.03, as the full run | the same |
| A: work, h = 0.25 | 0.12–0.20 | < 0.05 |
| A: work, h = 0.35 against 0.25 | equal within 20 % | — |
| A: rest (loss of E_α − work), order from 0.35 to 0.25 | ≥ 1.5 (guess 2–3.5) | < 1.5 |
| W + rest at h = 0.15 (rest continued with the measured order) | 0.215 ± 0.03 | — |
| B: loss of E_mag, order from 0.35 to 0.25 | ≥ 1.5 | < 1.5 |
| B: \|work\|, h = 0.25 | below a fifth of A's | — |
| C: order | ≥ 1.5 | < 1.5 if the fault is in the diffusive terms |
| D: loss | A's rest at h = 0.35 within 20 % of it | the same |

H3: the field outside the star stays below 10⁻⁴ of E_α, and no reset or cold recovery inside the field.

## Decision

- **Cause shown (H1)** if all of: A's work at h = 0.25 is at least half its loss; A's rest converges at order ≥ 1.5; B's loss converges at order ≥ 1.5 and at
  h = 0.25 is below half of A's.
- **Suspect the code (H2)** if B's or C's order is below 1.5: isolate with C (which term), write a failing test, repair.
- Anything else: not decided, and said so.
- The pair 0.35/0.25 decides; h = 0.5 has 7 cells across the field's radius and only shows the trend.

## Stopping rules

- A run stops at t = 560, or at 512 if the time of day requires. All runs end by 12:15 on 23 December; what is not finished by then is reported as not finished.
- A run with a failed recovery inside the field, or with NaN, is stopped and looked at.
- A field in B that is unstable shows as growing kinetic energy with work of the sign of A's: reported as such, the order then judged before the growth and marked so.
- If B at h = 0.5 and 0.35 loses more than A, B's set-up is examined before h = 0.25 is spent on it.

## Amendment 1 (23 December, 01:05): wider boxes; the runs of the first set-up are void

The first runs at h = 0.5 stopped with a failed recovery (A at t = 504, B at t = 284), as the stopping rule provides for. Cause, as far as seen:
a set-up error of this plan. Four layers at a box's edge are ghosts, so half-width 8.5 at h = 0.5 is active only to 6.5 and 8.4 at h = 0.35
only to 7.0, inside the star (isotropic radius 7.05). From t ≈ 370 (A) and 200 (B) the field's energy near that edge grew exponentially
(e-folding about 7 in t) to several times the star's.

- Every evolved box is now active to at least 7.5, as the check's finest box: half-widths 9.5 (h = 0.5), 9.1 (0.35), 8.5 (0.25). C: active to at least 5.5
  (7.5, 7.0, 6.5).
- Prediction: with the edge outside the star the growth at h = 0.5 is gone (energy outside the star below 10⁻⁴ of E_α to t = 560). If it is not, the edge was not its
  cause, and the growth is a finding to be isolated first.
- The two h = 0.35 runs under way (B at t = 58, A at the start) were stopped and are run again. Nothing else changes: marks, predictions and decision as above.
- What had been seen when this was written: the h = 0.5 runs, and B at h = 0.35 to t = 58 (loss 9.2 %).

## Amendment 2 (01:30): the growth at the edge

Amendment 1's prediction failed: with the edge outside the star, B at h = 0.5 still stops (t = 306, in the outermost active cell) and A's energy outside the star starts to
grow at t ≈ 480. The growth is later, not gone. Hypothesis: it is made by the outer boundary of level 0, where A_i and Φ̃ are extrapolated linearly
(`a_outer = "extrapolate"`): the curl of an extrapolated pure gauge potential is not zero, so waves of the gauge make a field in the ghost layers.
Test: run X, B at h = 0.5 with `a_outer = "fixed"` and nothing else changed. Prediction: no growth to t = 560 (energy outside below 10⁻⁴ of E_α). If it grows all the same, the hypothesis is wrong.
The runs at h = 0.35 and 0.25 go on; they count up to the time when their energy outside the star passes 10⁻⁴ of E_α, no further.

## Amendment 3 (02:02): two runs on the graphics card, if one becomes free (requested, not granted; nothing run)

**What they decide that the processor's pair cannot.** The rest of A converging between h = 0.35 and 0.25, on one level and a fixed spacetime, does not show that it
converges between the check's own grids (0.25, 0.15), with refinement and a live spacetime. The check's own two files with the field 100 times weaker show it directly:
the work, ∝ B², is 10⁴ times smaller as a fraction, the diffusion is linear in B and stays the same fraction. So the assumption of the check (no continuum loss) holds here, with everything
else as in the check.

- Run files: `runs/emag_star_coarse_weak.toml`, `runs/emag_star_medium_weak.toml` (e_mag 6.995 × 10⁻¹⁰, t_end 560 and 566.4; otherwise the check's).
- Energy budget without processor code: loss(1 B) − loss(B/100) at the same h and t is what the strength of the field adds, that is the work and its after-effects. The `magnetic` observer is all that is needed.
- Predictions at t = 507 (means over ± 0.25 ms, as `emag_convergence.py`), a guess from the earlier extrapolation to t = 211: coarse loss 0.09 ± 0.03, medium 0.02 ± 0.01, order 2–3.5;
  difference to the 1 B runs 0.15 ± 0.03 (coarse) and 0.195 ± 0.02 (medium).
- Rule: order ≥ 1.5 → the scheme's loss converges on the check's own grids: H2 and H4 rejected for the check. Order < 1.5 → suspect the code (H2 or H4), whatever A–D say.
- These runs do not turn the failed check into a passed one: they are another test.
- Stopping rule: both end at their t_end; a run that stops with an error is reported and not repeated with other settings.

## Amendment 4 (02:26): the edge's growth isolated; what is run and what is dropped

- **X** (as B at h = 0.5, `a_outer = "fixed"`) passed t = 500 without growth, where B stopped at 306 with `extrapolate`: the growth is the outer boundary's. The stricter prediction, energy outside
  below 10⁻⁴ of E_α, is **not** met: it is 1.4 × 10⁻³ from the start and falls slowly. `fixed` makes a field too, one that does not grow.
- Small test (`fluid_tree/outer_boundary_tests.rs`): gas at rest, no field, A a gradient. Both boundaries make a field out of nothing; a boundary that keeps A's normal component constant keeps it at round-off.
  Added as `a_outer = "gradient"`; the default is unchanged.
- **Y** (new): B at h = 0.5 with `a_outer = "gradient"`. Prediction: no growth to t = 560, and energy outside below X's.
- The two card runs of amendment 3 are granted (commit ac2b7655) and are judged by its rule. The 1 B runs' files are not on this machine: the differences use the READMEs' numbers.
- **Dropped for time** (the shared processor gives about a third of the speed assumed): A at h = 0.25, C, D. Their question, whether the diffusion alone converges, goes to
  the two card runs, on the check's own grids. So the decision's conditions on A at h = 0.25 are judged from the card pair and the READMEs' 1 B numbers: work(0.25) = loss(1 B) − loss(B/100). A at h = 0.35 stays: it is the only
  *direct* measurement of the work at the check's field and time.
- B at h = 0.25 gets all threads once h = 0.35 is done. If B at h = 0.35 shows growth at the edge before t = 507, B is run with `gradient` at both spacings; otherwise with the check's `extrapolate`.

## Note to amendment 4 (03:15)

- Y reached t = 560 without growth; energy outside the star 2 × 10⁻¹³ (4.6 × 10⁻⁸ of E_α), X's 6 × 10⁻⁹: prediction met.
- B at h = 0.35 with `extrapolate` passed 10⁻⁴ of E_α outside the star at t ≈ 170 and grew on (stopped at t ≈ 235). As laid down, B is run with `gradient` at both spacings; Y is its h = 0.5 run.
  A at h = 0.35 shows no growth (its field starts far from the edge) and keeps `extrapolate`.

## Amendment 5 (23 December): the time limits are lifted

- **A at h = 0.25 is taken up again** (to t = 560, `extrapolate` as A at h = 0.35), beside B at h = 0.25, four threads each. It measures directly, at the check's coarse spacing, what amendment 4 would have taken from a difference of runs.
  The predictions and conditions of the original plan apply to it. In addition: its work and the difference loss(1 B) − loss(B/100) of the full runs at h = 0.25 agree within 0.03.
- **C and D stay dropped:** both ask whether the diffusion alone converges, which the two card runs answer on the check's own grids. They are taken up only if the card pair's order is below 1.5 (then C, to find the term).
- The time stopping rule (12:15) falls away; every run goes to its t_end.
