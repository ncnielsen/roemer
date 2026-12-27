# Where does the slow error come from? Three short runs

Written after the verdict of `PLAN.md` (order 1.2 instead of 3) and before these runs. A search for the cause: nothing here is judged as a check, and the verdict stays.

**Suspect:** the joins between boxes, which are second order in time, or what they send back into a box.

| run (`search/`) | difference from `runs/low.toml` | if the joins in time are the cause | if the places of the joins matter |
|---|---|---|---|
| repeat | none, another make of card | the same numbers as before | |
| half-step | half the time step | the error at 51M from 2M to 24M falls to about a quarter | |
| larger-boxes | boxes end at 2.25M, 4.5M, 9M, 18M, ... instead of 1.5M, 3M, 6M, 12M, ...; same spacings | | the places of the largest error move outwards with them |

Read as before: γ̃_xx against the exact slice on the axis, box by box, at 10.5M and at 51M; the smooth part and the short waves apart.
If half the step leaves the error as it is, the joins in time are ruled out, and what is left is the interpolation in space at the joins or the inside of the hole.

## What came out, 26 December 2026

Smooth part of the error of γ̃_xx on the axis, rms in 10⁻⁶ (`search/compare.py`):

| at 51M | 1.13–1.5M | 1.5–2M | 2–3M | 3–6M | 6–9M | 9–12M | 12–18M | 18–24M |
|---|---|---|---|---|---|---|---|---|
| repeat | 22.3 | 16.0 | 12.8 | 7.7 | 13.0 | 7.5 | 8.6 | 5.3 |
| half-step | 21.4 | 15.0 | 10.8 | 6.6 | 6.1 | 7.0 | 5.2 | 5.1 |
| larger-boxes | 3.1 | 6.8 | 5.8 | 6.6 | 4.4 | 5.0 | 6.7 | 4.0 |

- **repeat:** the same numbers as on the other make of card, to every digit that the fields are written with.
- **half-step:** from 2M to 24M the error falls to 0.75 of itself, not to a quarter. So the joins in time are **not the main cause**; they may hold a part of it.
- **larger-boxes:** half the points more, the same spacings: the error falls to about half from 2M to 24M and to a seventh next to the hole. So **where the boxes end does matter**. Whether the largest
  errors move outwards with the ends is not clear: they do not sit at the ends in either run.

What is left as suspects: the interpolation in space at the joins, what the finer box hands back to the coarser one, and the number of points a box has beyond its join.

## Second part: the interpolation in space, written before these runs

A band point of a finer box is interpolated from four points a side of its parent (error h⁴), and the equations take second derivatives of it. The branch `fix/join-order-0.16` lets a run take six (error h⁶).
Two runs, `search/join-6.toml` and `search/join-6-medium.toml`: as `low` and `medium` of the check, only that is changed.

- **If the four points are the main cause:** the error from 2M to 24M falls to less than half in both, and falls faster from low to medium than before (it was order 1.2).
- **If it stays above three quarters:** they are ruled out as the main cause.
- A small test with a smooth wave and no hole, made before, shows only 20 to 30 % less error next to a join with six points, and fourth order with either. So the expectation is: **not the main cause.**

What would be left then: what the finer box hands back to the coarser one, the joins' effect on the damping of the constraints, and the inside of the hole.

**What came out** (`search/compare_join.py`), rms of the smooth error from 2M to 24M at 51M, in 10⁻⁶: low 9.6 with four points and 8.5 with six (0.89 of it); medium 6.4 and 6.0 (0.95). The order from low to medium
stays near one. **The interpolation in space at the joins is ruled out as the main cause.**

## Third part: the hole itself, written before the run

At 10.5M the error falls from low to medium at order two, at 51M only at order one: something keeps feeding it. The slice is not smooth at the puncture, and the finest box resolves it no better than its spacing. Errors of the
coordinates can come out of the hole, because the lapse's own waves travel faster than light there. One run, `search/deeper.toml`: as `low`, with one more box round the hole (to 0.75M, half the finest spacing);
everything outside 0.75M is as before.

- **If the puncture feeds the error:** from 2M to 24M at 51M it falls to less than three quarters.
- **If it stays above 0.9:** the puncture is ruled out, and the boxes themselves (what is handed back, and where they end) are left.

**What came out** (`search/compare_deeper.py`): from 2M to 24M at 51M 9.39 against 9.59, that is 0.98 of it; at 10.5M 1.006. **The puncture is ruled out.**

## What is known after the three parts

| Changed | Slow error, 2M to 24M at 51M |
|---|---|
| half the time step | 0.75 |
| boxes half as wide again | about half |
| six points at the joins, coarse and medium grid | 0.89, 0.95 |
| one more box at the puncture | 0.98 |

The error does not grow with time (`search/times.py`): from the first output at 10M on it goes up and down between 2 and 18·10⁻⁶, on every grid, as waves that keep being made and pass by. So the orders between two grids at one moment scatter
from −1.5 to 2.6, and the order 1.2 of the check is one draw of these. What makes the waves is not found. Left: what the finer box hands back to the coarser one, and that each box has its own time step. The Einstein Toolkit
can start from the same slice and take one step for all boxes; that run is planned (`verification/side-by-side/trumpet/PLAN.md`).

**27 December 2026:** with the repair of the start data (`FIRST_STEP.md`) the check passes at order 4.13, and this error shrinks on finer grids at every output (`results/README.md`).
