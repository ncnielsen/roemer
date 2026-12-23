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

Two of the six processor runs (h = 0.25) are still going; what depends on them is marked **open**. Questions, predictions, rules and five amendments: [`PLAN.md`](PLAN.md), each part committed before the runs it judges.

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

- That the whole difference at t = 507 (0.129, 0.198) is work. It was measured directly only to t = 211. The difference also holds after-effects of the motion, such as diffusion of a field the motion has changed.
- That the loss of the 1 B star tends to a value above 0.198 as h → 0. The field's part still rises from 0.129 to 0.198 and has not converged.

## Open

- A and B at h = 0.25 from t ≈ 230 and 174 to 560. Until B is through, the plan's decision "cause shown" is **not complete**: B's order at t = 507 is missing.
- One condition of that decision will probably **not** be met: B's loss at h = 0.25 was to be below half of A's. At t = 144 it is 0.062 against 0.089. The twisted field has finer structure than the check's and diffuses more, so
  the condition measured the wrong thing. It is not changed.
- To finish: `grep -E "^#|^t,|^[0-9]" ~/runs/magstar/out/{A,B}_h0.25.txt` into `series/`, then `tools/analyse.py --plot`.

## Predictions that failed

- A's work at h = 0.35 was to equal that at 0.25 within 20 %: it is 32 % smaller (0.031, 0.046 at t = 211). At 0.35 a third of the field is lost to diffusion by then, so it pushes less.
- Amendment 1: a box edge outside the star was to end the growth described below. It only delayed it.
- Run X (`fixed`): energy outside the star was to stay below 10⁻⁴ of the total; it reached 3.9 × 10⁻³ and then fell slowly to 1.3 × 10⁻³.

## A fault found on the way: the outer boundary of the vector potential

- **Shown.** On level 0 the ghost values of A are extrapolated linearly (`a_outer = "extrapolate"`, the default, as IllinoisGRMHD) or held (`"fixed"`). Both make a magnetic field out of a vector potential that has none, a gradient, which the
  gauge sends outward as a wave (test `a_gauge_wave_leaves_no_field_at_the_outer_boundary`: gas at rest in flat space). With `extrapolate` and matter near the boundary that field grew exponentially: B at h = 0.5 stopped with a failed recovery at t = 306
  (`Bext_h0.5`), and at h = 0.35 its energy outside the star passed 10⁻⁴ at t = 165 (`Bext_h0.35`). With `fixed` it does not grow on (`X_h0.5`).
- **Repair**, commit fb045c27, for 0.15: `a_outer = "gradient"` keeps A's normal component constant, so a gradient is continued as a gradient. The small test then stays at 2 × 10⁻¹⁵, and the star at h = 0.5 (`B_h0.5`) runs to t = 560 with 5 × 10⁻⁸ of its energy outside.
  The Alfvén wave keeps its order (2.65, 2.35).
- **The default is unchanged, so the repair changes no existing run.** All ten magnetised run files in `runs/` use the default.
- **The failed check was not touched by the fault.** Level 0 is active to 896 (coarse) and 1075 (medium); light from the star needs longer than t = 507 to get there, and as long again to come back.
- **Not examined:** the magnetised binaries, which ran to t = 9800, long enough for the waves to reach the boundary. Whether a field grew there is not known.
- Why the growth is exponential next to matter is not explained; that the boundary causes it is shown by changing nothing else.

## What order 3.7 clears, and what it does not

It clears the scheme's own loss (reconstruction, the diffusive terms of the edge electric fields, refinement, live spacetime) for this field, in a star at rest, between 369 and 221 m, to 2.5 ms. It says nothing about:

- the strength of the Lorentz force, which vanishes in this limit (run A's budget covers it to t = 211, and tests against exact solutions exist);
- moving stars and boxes, the merger, or the growth of the field in it: **G4 stays failed and unexplained**;
- later times, or the field with P_cut = 0.04.

## Limits

- The 1 B runs' files are not on this machine: their numbers are those of `../emag_diagnosis/README.md` and `../../README.md`.
- A and B are on one level with a fixed spacetime. h = 0.5 has 7 cells across the field's radius and shows only the trend.
- The first runs at h = 0.5 were void: the box's edge lay inside the star (amendment 1). C and D of the plan were dropped (amendments 4, 5).

## Proposal (separate from the result; the Author decides)

The check as written cannot tell a fault from physics, whatever the grid. A correct one would judge what is known to vanish. Its mark has to be fixed before a run nobody has seen, so the pair above cannot serve as its pass:

1. the weak field (B/100) with a **new** run at h = 0.12 (`emag_star_fine.toml` with the two changed keys): order ≥ 1.5 between 0.15 and 0.12;
2. beside it, at 1 B, the energy budget: loss − work converging at order ≥ 1.5, as the test of the force.
