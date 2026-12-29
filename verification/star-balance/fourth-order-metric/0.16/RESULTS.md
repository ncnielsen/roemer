# How the metric reaches the fluid: results

26 December 2026, by the plan in [`PLAN.md`](PLAN.md), whose criteria were set before any run and were not changed. The test is not blind: the review that proposed
it had measured beforehand (see the plan). `python3 judge.py` prints the tables from [`results/`](results/), where the cost (`cost.txt`) and the hole (`hole.txt`) are too. It is a *candidate improvement*, off unless a run file asks for it (`[fluid] face_metric = "from_points"`): the Author decides.

**Outcome by the plan's rule: mixed.** On refined boxes, where stars and mergers are run, the candidate is much better in nearly every number that was
the reason for the test: 11 times less force left on a star at rest, rates of a moving star 6 times better, a star that keeps its central density 6 to 23 times better with the
spacetime evolving and WENO-Z. But six of the twelve criteria are missed, most of them by small amounts in absolute terms, each told below. The four-cell option is
slightly *worse* than today on boxes in every drift.

## The criteria
Ratios are to today; below 1 is better. "MC" is MC with HLLE, "WENO-Z" is WENO-Z with HLLC and the positivity limiter.

| | Criterion | Candidate | | Four cells |
|---|---|---|---|---|
| 1 | force on a star at rest, box: WENO-Z ≤ 0.5, order ≥ 1.8; MC ≤ 1.05 | 0.087, 0.091, 0.093; order 1.93, 1.97; MC 0.98 to 1.00 | **met** | WENO-Z 1.06, MC 1.00: missed |
| 2 | rates of a moving star: WENO-Z ≤ 0.5 for S and D; MC ≤ 1.05 | S 0.17 to 0.18, D 0.15 to 0.16; MC 1.00 | **met** | S 0.97, D 0.73: missed |
| 3 | drift, two levels, fixed spacetime: WENO-Z ≤ 0.5; MC ≤ 1.05 | WENO-Z 0.12, 0.05, 0.04; MC 0.61, 0.04, **9.99** | **missed** (MC at 0.5) | 1.09 to 1.12; MC to 2.28: missed |
| 4 | drift, two levels, spacetime evolving: all ≤ 1.05, WENO-Z < 0.95 | WENO-Z 0.06, 0.04, 0.16; MC 0.25, 0.11, 0.02 | **met** | 1.02 to 1.04 (at 1.0 and 0.75): missed |
| 5 | moving star, ⟨ρ⟩: all ≤ 1.05, WENO-Z < 0.95 | WENO-Z 0.34, 0.30, 0.26; MC 0.60, 0.56, 0.52 | **met** | 1.02 to 1.04: missed |
| 6 | drift, one level, fixed: ≤ 1.05 | a box of cells: 0.02 to 0.25; cells on points: MC 0.86 to 0.89, WENO-Z **3.06, 3.53, 2.25** | **missed** (cells on points) | box 1.05 to 1.09; on points as the candidate: missed |
| 7 | rest mass: change ≤ 1.1 × today's or < 10⁻⁵ | worst 1.38 (1.0·10⁻⁴ to 1.4·10⁻⁴); only MC in a fixed spacetime | **missed** | met |
| 8 | oscillation and constraints ≤ 1.05 | H better in every run (0.16 to 0.83); oscillation to 1.31 with a fixed spacetime; M to 1.43 | **missed** | met |
| 9 | drift falls as steeply as today's, less 0.3 | the moving star yes (2.4 against 2.1); at rest several no | **missed** | not judged, no gain to lose |
| 10 | no crash, no more resets | no crash; more resets in 6 of 31 runs | **missed** | more in 4 runs: missed |
| 11 | cost ≤ 1.25 with the spacetime evolving | 1.13 (MC), 1.15 (WENO-Z) | **met** | 1.11, 1.09: met |
| 12 | which is better on boxes, four cells or today | – | – | today, by 2 to 12 % in the drift (2.28 times with MC at 0.5, fixed) |

Spacings in 1 and 2: 0.5, 0.25, 0.125; in the others 1.0, 0.75, 0.5 (stated in this order).

## The misses, one by one
- **3, MC at 0.5.** Today's drift there is −3.7·10⁻⁴, after −8.7·10⁻³ at 0.75: a fall by 23 for a spacing 1.5 times finer, far
  steeper than the scheme's order, so two errors probably cancel at this spacing. The candidate gives
  +3.7·10⁻³. The point fluid, whose cells need no carrying of the metric, gives +4.1·10⁻³ with MC, so this is likely the limiter's own drift, shown when the metric's error is gone.
  That is an explanation after the fact, and the miss stands. The mean density ⟨ρ⟩ of the same run is better (0.69).
- **6, cells on points, WENO-Z.** −1.1·10⁻³ (0.75: −1.8·10⁻³) against −0.5·10⁻³. The force left is halved there (0.54), yet the star drifts more: again errors that cancelled, or something not
  understood. With MC the force left is 12 % worse and the drift 11 to 14 % better. Here the candidate brings nothing certain. This fluid could simply stay as it is.
- **7.** With MC in a fixed spacetime the mass changes by 1.4·10⁻⁴ where today's changes by 1.0·10⁻⁴ (two levels), 0.79 against 0.68 (one). With the spacetime evolving 0.86 to 1.04.
- **8.** The momentum constraint of a star at rest with the spacetime evolving is worse by 1 to 16 % (WENO-Z) and 9 to 43 % (MC), while the Hamiltonian one halves. With the spacetime
  *fixed* the oscillation of WENO-Z on two levels is up to 31 % larger (5.1·10⁻³ to 6.7·10⁻³) at 1.0 and 0.75, equal at 0.5, and 16 % larger on one box at 0.5; the momentum constraint of MC on one box is 9 to 12 % worse; with the spacetime evolving the oscillation is 1.6 to 11 times *smaller*.
- **9.** Drifts of a few 10⁻³ change sign from one spacing to the next, so an order means little. One case deserves attention: evolving, WENO-Z, the candidate's drift is
  −9.2·10⁻³, +4.0·10⁻³, +6.3·10⁻³ at 1.0, 0.75, 0.5. **It does not fall between the last two.** Today's extrapolates (second order) to about +0.2·10⁻². On one box (C3, 0.75) it is +1.0·10⁻³, a quarter of
  that on two levels, so part of what is left seems to come from the join of the boxes; the rest from the outer edge at 21, the floor or the surface is not known.
- **10.** Moving star, WENO-Z: 72 to 80, 32 to 40, 440 to 468 resets; at rest, MC, fixed: 0 to 24, 144 to 264, and 96 to 192 on one box. In other runs fewer: evolving, MC, 960 to 0
  and 336 to 144. Where they are was not looked at.

## The drifts
| Mean of ρ_c/ρ_c(0) − 1 over the second half | Scheme | h | today | four cells | candidate |
|---|---|---|---|---|---|
| two levels, evolving (A2) | WENO-Z | 1.0 | −1.5·10⁻¹ | −1.6·10⁻¹ (1.03) | −9.2·10⁻³ (0.06) |
| two levels, evolving (A2) | WENO-Z | 0.75 | −8.9·10⁻² | −9.2·10⁻² (1.04) | +4.0·10⁻³ (0.04) |
| two levels, evolving (A2) | WENO-Z | 0.5 | −3.9·10⁻² | not run | +6.3·10⁻³ (0.16) |
| two levels, evolving (A2) | MC | 1.0 | −1.6·10⁻¹ | −1.6·10⁻¹ (1.02) | −4.0·10⁻² (0.25) |
| two levels, evolving (A2) | MC | 0.75 | −9.4·10⁻² | −9.7·10⁻² (1.03) | −9.9·10⁻³ (0.11) |
| two levels, evolving (A2) | MC | 0.5 | −4.2·10⁻² | not run | +8.2·10⁻⁴ (0.02) |
| one box, evolving (C3) | WENO-Z | 0.75 | −9.2·10⁻² | not run | +9.9·10⁻⁴ (0.01) |
| two levels, fixed (A1) | WENO-Z | 1.0 | −1.8·10⁻² | −2.0·10⁻² (1.09) | −2.1·10⁻³ (0.12) |
| two levels, fixed (A1) | WENO-Z | 0.75 | −9.6·10⁻³ | −1.1·10⁻² (1.11) | −4.5·10⁻⁴ (0.05) |
| two levels, fixed (A1) | WENO-Z | 0.5 | −4.0·10⁻³ | −4.5·10⁻³ (1.12) | +1.6·10⁻⁴ (0.04) |
| two levels, fixed (A1) | MC | 1.0 | −3.7·10⁻² | −3.8·10⁻² (1.04) | −2.2·10⁻² (0.61) |
| two levels, fixed (A1) | MC | 0.75 | −8.7·10⁻³ | −9.7·10⁻³ (1.11) | +3.4·10⁻⁴ (0.04) |
| two levels, fixed (A1) | MC | 0.5 | −3.7·10⁻⁴ | −8.5·10⁻⁴ (2.28) | +3.7·10⁻³ (9.99) |
| edge in the star, fixed (A3) | WENO-Z | 0.5 | −1.8·10⁻² | −1.9·10⁻² (1.04) | −4.7·10⁻³ (0.26) |
| edge in the star, fixed (A3) | MC | 0.5 | −1.4·10⁻² | −1.4·10⁻² (1.04) | −4.0·10⁻³ (0.29) |
| one box, fixed (C2) | WENO-Z | 1.0 | −3.0·10⁻² | −3.2·10⁻² (1.07) | −4.1·10⁻³ (0.14) |
| one box, fixed (C2) | WENO-Z | 0.75 | −1.8·10⁻² | −1.9·10⁻² (1.07) | −2.5·10⁻³ (0.14) |
| one box, fixed (C2) | WENO-Z | 0.5 | −7.9·10⁻³ | −8.4·10⁻³ (1.07) | −1.0·10⁻³ (0.13) |
| one box, fixed (C2) | MC | 1.0 | −3.4·10⁻² | −3.6·10⁻² (1.05) | −8.6·10⁻³ (0.25) |
| one box, fixed (C2) | MC | 0.75 | −1.5·10⁻² | −1.7·10⁻² (1.08) | −3.1·10⁻⁴ (0.02) |
| one box, fixed (C2) | MC | 0.5 | −6.0·10⁻³ | −6.6·10⁻³ (1.09) | +8.9·10⁻⁴ (0.15) |
| cells on points, fixed (C1) | WENO-Z | 1.0 | −1.1·10⁻³ | −3.5·10⁻³ (3.06) | −3.5·10⁻³ (3.06) |
| cells on points, fixed (C1) | WENO-Z | 0.75 | −5.2·10⁻⁴ | −1.8·10⁻³ (3.53) | −1.8·10⁻³ (3.53) |
| cells on points, fixed (C1) | WENO-Z | 0.5 | −4.7·10⁻⁴ | −1.1·10⁻³ (2.25) | −1.1·10⁻³ (2.25) |
| cells on points, fixed (C1) | MC | 1.0 | +2.1·10⁻² | +1.8·10⁻² (0.89) | +1.8·10⁻² (0.89) |
| cells on points, fixed (C1) | MC | 0.75 | +1.3·10⁻² | +1.1·10⁻² (0.89) | +1.1·10⁻² (0.89) |
| cells on points, fixed (C1) | MC | 0.5 | +4.1·10⁻³ | +3.5·10⁻³ (0.86) | +3.5·10⁻³ (0.86) |

The mean density of the moving star, largest change over 15:

| Run | Scheme | h | today | four cells | candidate |
|---|---|---|---|---|---|
| moving at 0.3 (B) | WENO-Z | 1.0 | +2.4·10⁻² | +2.5·10⁻² (1.04) | +8.2·10⁻³ (0.34) |
| moving at 0.3 (B) | WENO-Z | 0.75 | +1.3·10⁻² | +1.4·10⁻² (1.04) | +4.0·10⁻³ (0.30) |
| moving at 0.3 (B) | WENO-Z | 0.5 | +5.7·10⁻³ | +5.9·10⁻³ (1.04) | +1.5·10⁻³ (0.26) |
| moving at 0.3 (B) | MC | 1.0 | +3.8·10⁻² | +3.9·10⁻² (1.02) | +2.3·10⁻² (0.60) |
| moving at 0.3 (B) | MC | 0.75 | +2.0·10⁻² | +2.1·10⁻² (1.02) | +1.1·10⁻² (0.56) |
| moving at 0.3 (B) | MC | 0.5 | +8.5·10⁻³ | +8.7·10⁻³ (1.03) | +4.4·10⁻³ (0.52) |

## Both halves are needed
Not in the plan, looked at afterwards with a program changed for it (the change is not kept): two levels, spacetime evolving, h = 1.0, t = 50.

| Drift | today | only the metric to cells and faces | only the stress-energy back | both |
|---|---|---|---|---|
| WENO-Z | −1.54·10⁻¹ | −9.0·10⁻² | −8.6·10⁻² | −0.9·10⁻² |
| MC | −1.60·10⁻¹ | −1.05·10⁻¹ | −1.04·10⁻¹ | −4.0·10⁻² |

## One evaluation (S4, S5)
- **Stress-energy at the points**, inside the star: error 2.2·10⁻⁵, 1.4·10⁻⁶, 8.5·10⁻⁸ (order 4) against 2.5·10⁻³, 6.3·10⁻⁴, 1.6·10⁻⁴ (order 2). In the shell of the
  surface (6.5 < r < 9.5) both are the same.
- **Near a puncture** (no fluid test, only the metric): farther out than r = 0.5 M the candidate's √γ is 5 to 60 times more accurate and the lapse 80 to 400 times. Inside r = 0.25 M √γ is **worse**, by
  30 to 57 %; there both are wrong by the order of the value itself. By the plan this is a con. A star falling into a hole was not tested.

## Pros
- Criteria 1, 2, 4 and 5 met, far below 0.95 with WENO-Z, and the claims of the review confirmed inside the code: force 11 times smaller (claimed: 11), rates 5.6 to 6.5 times (claimed: 5 to 6).
- With the spacetime evolving, which is what mergers need, drift, oscillation, mean density and Hamiltonian constraint all improve, with both schemes and at all three spacings.
- A fine box whose edge cuts the star (A3): drift 0.29 (MC) and 0.26 (WENO-Z), constraints 0.34 to 0.74.
- 13 to 15 % more time per step.

## Cons
- Criteria 3, 6, 7, 8, 9 and 10 missed, as told above.
- √γ close to a puncture is worse.
- On the fluid whose cells lie on the points there is no certain gain.
- The scheme as a whole stays second order; the errors get smaller, the order does not rise. With MC on a box the force left does not change: the limiter's error is larger than the metric's.
- Processor only. The cards, the magnetic field and runs on several cards refuse it by name.

## Uncertain
- Whether the candidate's drift goes to zero with the spacing (see 9 above).
- One star, one floor, no merger, no table, no hole in the fluid. Neutrino transport accepts the option, but its own fluxes keep the mean of two cells; that pair is untested.
- Why the mass at the surface changes a little more with MC, and where the few extra resets come from.
- Of C3 (one box, evolving) only WENO-Z, today and the candidate, was run: drift 0.01 of today's, momentum constraint 1.16.
- Each run was made once. The time was measured on a laptop with one other of our jobs paused, a few steps each.

## What the cards would need
In `gpu/src/fluid_cells.cu` (and likewise the magnetic field's kernels and the path over blocks):
- `fc_vertex` already computes the 46 values of every point into the shared work array; `fc_metric` would read 64 points in place of 8. **No new memory**; about 8 times the reads of that kernel,
  or three passes along the axes.
- `fc_faces` needs lapse, shift and γ at 16 points of the face's plane, computed on the way from the spacetime's state: no new memory. Storing them would cost 10 doubles a point (80 bytes).
- `fc_stress_points` would read 64 cells in place of 8, and a flag for atmosphere.
- Where blocks are split over cards the halo must reach **one point and one cell farther** on each side. This is the largest piece of work.
- Tests that processor and card agree to the last bit, as for today's way.

The cost on a card was not measured.

## Runs left for a larger computer
`cargo build --release -p numerical-relativity --example star_metric`, copy the program out of the target folder, then
`sh verification/star-balance/fourth-order-metric/run.sh /ABSOLUTE/PATH/star_metric THREADS runs_larger_computer.txt`, then `python3 judge.py`.
- `rest 0.375 50`: does the candidate's drift, spacetime evolving, go on falling? This is the one that matters.
- `rest 0.5 50` and `one 0.75 50`: only what is missing of them (four cells; of the one box also MC) is run.

## The finer run, spacing 0.375 (information, no criterion; 26 December 2026, 13:07)
Two levels, spacetime evolving, to t = 50. Drift of the central density:

| Scheme | today | candidate |
|---|---|---|
| WENO-Z | −1.8·10⁻² | +8.3·10⁻³ |
| MC | −2.0·10⁻² | +5.0·10⁻³ |

The candidate is still the smaller by 2 to 4 times, **but its drift does not fall: with WENO-Z it is +0.4, +0.6 and +0.8 % at 0.75, 0.5 and 0.375.** Why is not known. The same star runs next in GR-Athena++ at the same spacings (D125, D121); no cause is sought before that.
