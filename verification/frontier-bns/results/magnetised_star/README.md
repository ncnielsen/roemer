# Why the magnetised star at rest fails its check — 23 December 2026

**Answer.** The check stays **failed**. It assumed that a star at rest keeps its field, so that every loss is numerical. For this star that
is false: its field is laid on a star that is in balance without it, and the field pays for the motion its force causes. That part grows when the grid is refined, because a finer grid keeps a stronger field.
The numerical part does converge on the check's own two grids, at order 3.7.

At t = 507 (2.5 ms), fractions of the initial magnetic energy:

| | h = 0.25 (369 m) | h = 0.15 (221 m) | order |
|---|---|---|---|
| the check: loss | 0.242 | 0.215 | 0.22 (1.5 required) |
| the same run with B/100: loss, the scheme's own | 0.113 | 0.017 | **3.7** |
| difference: what the strength of the field adds | 0.129 | 0.198 | — |

![the budget](magnetised_star.png)

All six processor runs are through (24 December). By the plan's own rule the cause is **not decided**: three of its four conditions are met and one is not (next section). Questions, predictions, rules and five amendments: [`PLAN.md`](PLAN.md), each part committed before the runs it judges.

## A second star, tried blind (D84): **failed** on 25 December 2026

A star of 1.755 M☉, with the plan committed before its runs ([`PLAN_blind.md`](PLAN_blind.md)), code of 0.15. The scheme's own loss converges as predicted (order 3.17, 1.5 required). **But a magnetic field grows at the outer edge of the grid, outside the star:** at h = 0.25 up to 1.5 % of the star's magnetic energy, 0.01 % allowed. No message tells of it.
Most likely it is the known fault of the default `a_outer = "extrapolate"`; two runs with `"gradient"` are to show it. The 1.35 M☉ star below passes, but shows the same growth later, so its pass holds for t ≤ 560 (2.76 ms) only.

## The new check (D68): passed on 24 December 2026; the old one stays failed

Plan, marks and judge were committed before its two runs were started ([`PLAN_new_check.md`](PLAN_new_check.md), 37c43538); output of the judge: `new_check.txt`. Means over t = 507 ± 0.25 ms:

| part | coarser grid | finer grid, new run | order | mark | |
|---|---|---|---|---|---|
| 1. loss of the field 100 times weaker | 0.01669 (h = 0.15) | 0.00640 (h = 0.12) | **4.30** | ≥ 1.5 | met |
| 2. full field: loss less the work on the star | 0.11443 (h = 0.25) | 0.05954 (h = 0.20) | **2.93** | ≥ 1.5 | met |

- Part 2's other conditions: energy outside the star at most 6 × 10⁻⁷ (mark 10⁻⁴), no intervention. In part 1 no floor, reset or cold recovery acted in either run.
- All predictions of the plan held (part 1: loss 0.0060 to 0.0090, order 2.8 to 4.6; part 2: 0.11 ± 0.02, 0.053 ± 0.015, order 2.5 to 4). A pass was expected; the plan says why.
- Each new run was ended from outside and went on from its checkpoint: part 1 once (the machine's restart, from t = 307.2), part 2 at time limits and at the restart. Nothing was changed or repeated with other settings.
- **The judgement of 0.15** (amendment to the plan, 92f6afc0; `new_check_015.txt`). *Part 2 is met:* loss − work 0.11443 (h = 0.25) and 0.05954 (h = 0.20), order **2.93**, at most 6·10⁻⁷ of the energy outside the star, no intervention; the numbers of the development version to every digit printed, as predicted. *Part 1 waits for the graphics card.* **Until it is judged the check counts as failed for 0.15.**
  The program is a build of a94cb007 (a development build of 0.15). The run at 0.25 was made on another computer; the one at 0.20 began on the first computer, was ended by us at t = 466 to free it, and went on from its checkpoint at t = 464 on the other, where the row at t = 466 came out the same to every digit.
- Part 1 ran with the program that made the pair before it (e64eb170), part 2 with the program of run A at h = 0.25 (ems5), so that the spacing is the only difference. **Neither is the code of 0.15.**
- The old check asked for order 1.5 of the *whole* loss at full field and got 0.22; it stays on record as failed, with the reason above. What the new one does not say: `PLAN_new_check.md`, last section. **G4 stays failed.**

## The plan's decision, at t = 507 (24 December, both runs at h = 0.25 complete to t = 560, no reset)

| condition for "cause shown" | measured | met |
|---|---|---|
| A's work at h = 0.25 at least half its loss | 0.117 of 0.232 (0.506) | yes, barely |
| A's loss less its work: order ≥ 1.5 from 0.35 to 0.25 | 3.5 | yes |
| B's loss: order ≥ 1.5 | 2.6 | yes |
| B's loss at h = 0.25 below half of A's | 0.205 against 0.232 | **no** |

- So the verdict is the plan's third: **not decided**. The fourth condition is not dropped, although it measured the diffusion of the twisted field and not the work (said at t = 144, before the end was known).
- What the orders do say: a loss that does not converge (H2) asked for an order below 1.5 in A's rest or in B; both are well above. B's order falls with time (3.8 at t = 48, 2.6 at 507).
- Amendment 5's condition is met: A's work, 0.117, and the full runs' loss(1 B) − loss(B/100), 0.129, agree within 0.03. So at h = 0.25 nine tenths of what the strength of the field adds is directly measured work, at the check's own time.
- The check's other spacing, h = 0.15, has no measured work; at h = 0.20 run A gives 0.144 of a loss of 0.204.

## Shown

- **The scheme's loss converges on the check's own grids.** `runs/emag_star_{coarse,medium}_weak.toml`: the check's files with B/100, so that the work (∝ B²) is 10⁴ times smaller as a fraction.
  Same star, field shape, refinement and live spacetime. Order 3.7–4.0 at every time from t = 48 (3.73 for the check's own means over ± 0.25 ms). No floor, reset or cold recovery acted. The rule of amendment 3 (order ≥ 1.5) is met: a loss that does not converge (H2) and
  a fault of refinement or the live spacetime (H4) are rejected for this check. (`tools/weak_field.py`)
- **The rest is work, measured directly to t = 211.** Run A (the check's star, one level, fixed spacetime, h = 0.25) integrates the work of an independently computed J × B. Two separate ways to split the loss agree:

  | t = 211, h = 0.25 | run A's budget | full runs |
  |---|---|---|
  | loss | 0.122 | 0.126 |
  | work, against loss(1 B) − loss(B/100) | 0.046 | 0.049 |
  | the scheme's part, against loss(B/100) | 0.0760 | 0.0767 |

- **No sink at the edge.** In A at h = 0.35 the field outside the star stays below 2.6 × 10⁻⁹ of the total up to the check's time; no reset acted inside or outside.
- **A field in balance with the star does almost no work.** Run B: a twisted torus with the same energy, in the same region (its balance is tested: residual of order 2). Its work at h = 0.25, t = 144 is 0.0025, against 0.026 for the check's field, and it falls with the
  spacing at order 3.3, where the check's rises. B's loss converges at order 3.3 there.

## Likely, not shown

- That the whole difference at h = 0.15, t = 507 (0.198) is work: measured directly at h = 0.25 only (0.117 of 0.129). The difference also holds after-effects of the motion, such as diffusion of a field the motion has changed.
- That the loss of the 1 B star tends to a value above 0.198 as h → 0. The field's part still rises from 0.129 to 0.198 and has not converged.

## Predictions that failed

- A's work at h = 0.35 was to equal that at 0.25 within 20 %: it is 32 % smaller at t = 211 (0.031, 0.046) and 45 % at t = 507 (0.064, 0.117). At 0.35 a third of the field is lost to diffusion by then, so it pushes less.
- A's work at h = 0.25 was to be 0.12 to 0.20: it is 0.117, just below.
- Work and rest of run A, the rest continued to h = 0.15 with its order, were to give the check's 0.215 ± 0.03: they give 0.136. The sum holds the work fixed, and the work grows with resolution.
- Amendment 1: a box edge outside the star was to end the growth described below. It only delayed it.
- Run X (`fixed`): energy outside the star was to stay below 10⁻⁴ of the total; it reached 3.9 × 10⁻³ and then fell slowly to 1.3 × 10⁻³.

## A fault found on the way: the outer boundary of the vector potential

- **Shown.** On level 0 the ghost values of A are extrapolated linearly (`a_outer = "extrapolate"`, the default, as IllinoisGRMHD) or held (`"fixed"`). Both make a magnetic field out of a vector potential that has none, a gradient, which the
  gauge sends outward as a wave (test `a_gauge_wave_leaves_no_field_at_the_outer_boundary`: gas at rest in flat space). With `extrapolate` and matter near the boundary that field grew exponentially: B at h = 0.5 stopped with a failed recovery at t = 306
  (`Bext_h0.5`), and at h = 0.35 its energy outside the star passed 10⁻⁴ at t = 165 (`Bext_h0.35`). With `fixed` it does not grow on (`X_h0.5`).
- **Repair**, commit 56dba498, for 0.15: `a_outer = "gradient"` keeps A's normal component constant, so a gradient is continued as a gradient. The small test then stays at 2 × 10⁻¹⁵, and the star at h = 0.5 (`B_h0.5`) runs to t = 560 with 5 × 10⁻⁸ of its energy outside.
  The Alfvén wave keeps its order (2.65, 2.35).
- **The default is unchanged, so the repair changes no existing run.** All ten magnetised run files in `runs/` use the default.
- **The failed check was not touched by the fault.** Level 0 is active to 896 (coarse) and 1075 (medium); light from the star needs longer than t = 507 to get there, and as long again to come back.
- **Not examined:** the magnetised binaries, which ran to t = 9800, long enough for the waves to reach the boundary. Whether a field grew there is not known.
- Why the growth is exponential next to matter is not explained; that the boundary causes it is shown by changing nothing else.

## What order 3.7 clears, and what it does not

It clears the scheme's own loss (reconstruction, the diffusive terms of the edge electric fields, refinement, live spacetime) for this field, in a star at rest, between 369 and 221 m, to 2.5 ms. It says nothing about:

- the strength of the Lorentz force, which vanishes in this limit (run A's budget covers it at h = 0.25 to t = 560, and tests against exact solutions exist);
- moving stars and boxes, the merger, or the growth of the field in it: **G4 stays failed and unexplained**;
- later times, or the field with P_cut = 0.04.

## Limits

- The 1 B runs' files are not on this machine: their numbers are those of `../emag_diagnosis/README.md` and `../../README.md`.
- A and B are on one level with a fixed spacetime. h = 0.5 has 7 cells across the field's radius and shows only the trend.
- The first runs at h = 0.5 were void: the box's edge lay inside the star (amendment 1). C and D of the plan were dropped (amendments 4, 5).

## Proposal

Accepted by the Author (D68) and carried out: the new check above.

## The outer boundary: all measurements in one place

The guide's chapter on [magnetic fields](../../../../docs/guide/src/magnetic-fields.md) says what a user has to know; these are the numbers behind it.

- **A star on one level, boundary 1.06 to 1.09 stellar radii from the centre.** With `"extrapolate"`, the default, the spurious field grew until the run stopped (t = 306). With `"fixed"` it reached 4 × 10⁻³ of the magnetic energy and did not keep growing.
  With `"gradient"` the same run went on to its end (t = 560) without growth, with 5 × 10⁻⁸ of the magnetic energy outside the star (finest spacing 0.5). In a small test, a gas at rest without a field, `"gradient"` leaves only rounding errors.
- **A star of 1.755 solar masses, boundary 1.17 stellar radii from the centre, spacing 0.25, the default.** It ran to t = 560 as if all were well. The field outside the star, nearly all of it in the outermost three cells of the grid, then held 1.5 % of the magnetic energy
  (0.01 % is allowed by the blind check); it passed 10⁻⁶ at t = 444 and 10⁻⁴ at t = 528. At spacing 0.20 it is 0.006 % at the end and still grows. The star of 1.35 solar masses shows the same growth later, 6 × 10⁻⁷ at t = 560. The scheme's own loss of the star of 1.755 solar masses shrinks at order 3.17, where 1.5 is asked.
- **The same star on a card** (one level, spacing 0.25, RTX 4090): at most 1.4 × 10⁻¹⁶ of its magnetic energy outside with `"gradient"`, and 0.59 at t = 560 with the default. This boundary is the cause.
- **`"gradient"` in a neutron-star binary** with the edge at 128 solar masses, to t = 1600. Four criteria, set before the runs, asked that the two edges give the same values inside, and all four were missed:

  | Quantity | Difference | Allowed |
  |---|---|---|
  | magnetic energy | 2.2 × 10⁻³ | 10⁻⁴ |
  | largest field | 4.6 × 10⁻³ | 10⁻³ |
  | rest mass | 9.3 × 10⁻⁶ | 10⁻⁶ |
  | largest density | 1.8 × 10⁻⁴ | 10⁻⁴ |

  A tiny change of the start also grows in this binary, but the largest field differs by 5.5 times what that makes. Which of the two edges is right is not known. Run files and results are in [the folder `gradient`](https://github.com/ncnielsen/roemer/tree/verify/gradient-edge-0.16/verification/frontier-bns/results/magnetised_star/gradient) on the branch `verify/gradient-edge-0.16`.
- **With a distant boundary:** in the magnetised neutron-star binary of this repository (boundary at 1024 solar masses, to t = 9800) the field near the outer boundary held at most about 10⁻⁷ of the magnetic energy, estimated from two planes ([BINARY_EDGE.md](BINARY_EDGE.md)).

## The star of 5 × 10¹⁶ G by 2.5 ms

| Loss of magnetic energy | at 369 m | at 221 m |
|---|---|---|
| whole | 24.2 % | 21.5 % |
| the scheme's own, measured with a field 100 times weaker | 11.3 % | 1.7 % |
| the rest, which grows with the field's strength | 12.9 % | 19.8 % |

The scheme's own loss shrinks on a finer grid, at order 3.7. The rest does not. Up to 1 ms, at 369 m, it was measured directly as work of the field on the matter; that all of it at 2.5 ms is such work is likely, and that measurement is open.
