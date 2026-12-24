# Known against planted: the tracer's answer

24 December 2026, run once at commit 5e2c8af2. Criteria: [PLAN_READ_ET.md](PLAN_READ_ET.md). The whole output: [answer_known_planted.txt](answer_known_planted.txt).

| | Answer | Criterion |
|---|---|---|
| From which step | equal at the start, different from step 1 (t = 0.0025), above 10⁻¹⁰ by step 5 | met |
| Shape | power of time, leading power 1.02; spread over the grid | met |
| **Which part** | **not decided.** Dissipation is by far the nearest, but it leaves 14.5 % over at k = 1 (18.8 % at k = 20); 10 % was allowed | **missed** |
| The value | none is given, because the part is not decided | **missed** |

By the plan's own words "not decided" is the answer. Written before anything further was looked at and before any comparison with the hidden value.

---

# Looked at afterwards

Written after the answer above was committed, and not part of it. Numbers: [look_known_planted.txt](look_known_planted.txt), from `look_known_planted.py`.

## Why the part was not decided, and a value

Field by field, the difference after one step is Roemer's dissipation times **−0.490** in the metric, K, Γ̃ˣ, α and βˣ, with at most 1 % left over. Only Ã stands out (−0.68 in xx, −0.30 in yy). In the other code's states the trace of Ã is zero to rounding after the step; in ours, at our standard settings, it is not (8.5 × 10⁻¹²). Taking the trace out of our Ã gives −0.490 there too, with 0.3 % left.
So the plant looks like dissipation times 0.510, **a value of 0.0102**. This is an estimate made after the miss: it does not turn the miss into a pass. The tolerance of 10 % did its work: it showed a second difference between the codes, the trace, that was not planted.

## Roemer against `known`, from the same start

κ₁ = κ₂ = 0, dissipation 0.02, the same Runge–Kutta step. No criterion was set; this says where the two differ, not who is right.

- **BSSN in Roemer:** after one step the largest difference is 1.6 × 10⁻¹⁰ in Ã, about 4 × 10⁻⁸ of what the step changes. Over the 20 steps it grows as t^1.0, spread over the grid: a constant source. The tracer names no term: ours do not split it.
- **That source is known now:** Roemer takes differences of χ, the other code evolves φ. On a grid the two are not the same, though both are of fourth order. Put into the published equations, this gives the difference in Ã, K and Γ̃ˣ with a factor of 0.99 to 1.02, and 1 to 4 % left over.
- **Z4c in Roemer:** the same source in Ã. In Γ̃ˣ there is another difference, four times as large after one step, that grows faster than t (leading power 1.4 at first, 1.6 over the whole). Θ is zero at the start and no longer afterwards, so the two systems of equations part; that is the likely cause and was not tested.
- **Not told by this:** one wave, one grid, 0.05 in time. Whether differences in χ or in φ matter for the times at which the wave collapses is a question for a longer run.

## The hidden value

Opened by the one who hid it on 24 December, after the answer (40a40958) and the estimate (c7f913cf) were pushed: **0.0102**, in place of 0.02. It was the only line that differed between the two input files. The estimate is right to every digit given.

**This is no pass.** The estimate was made after the miss, by looking at what was left over. What it shows: the tool's numbers were right, and its rule for naming a part fails when a second, small difference between the codes lies on top. A new version of that rule needs a new hidden setting.
