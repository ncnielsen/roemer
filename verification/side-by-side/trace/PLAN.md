# The tracing tools: proof on a known answer

24 December 2026. Step 1 of [plan_trace_other_codes.md](https://github.com/ncnielsen/roemer/blob/plan/trace-other-codes-0.16/context_ai_assisted_development/08_documentation/plan_trace_other_codes.md) (Sec. 4): until the tracer finds a difference that we planted ourselves, no trace is believed.
Written and committed before the tools are finished and before any of the runs below. The criteria are not moved afterwards; a missed one is reported as missed.

**Question.** Two runs of Roemer that differ in one known thing. Does the tracer, which is told nothing, name the right time, place, shape and part of the equations? And does it stay silent when nothing differs?

## The runs

The wave: gauge wave of amplitude 0.1, 20 points on one wavelength, Z4c, 1+log lapse and Gamma driver (coefficient 1, η = 2), κ₁ = 0.02, dissipation 0.02, time step 0.0125, to t = 4, every step saved.
The box: 29³ points, spacing 0.5, flat space with a lapse 1 + 0.01 exp(−r²/4), harmonic slicing, no shift, radiative outer boundary, time step 0.125, to t = 6, every second step saved.
Random choices come from Python's `random.Random(20261224)`, drawn in the order of the table by the script itself.

| | Planted in the second run | Draws |
|---|---|---|
| none | nothing | 1 |
| noise | every value changed at the start by up to 10⁻¹⁴ of itself | 1 |
| a | dissipation 0.02 (1 + x), x from 10⁻³ to 10⁻¹ (even in the logarithm) | 5 |
| b1 | one of the nine terms times 1.001, in the rates of the first run's state at t = 1; nothing is evolved | all nine |
| b2 | one term times 1 + δ during the whole run, δ from 10⁻⁹ to 10⁻⁷; the term from {lapse derivatives, gradient of K̂ and Θ, second derivatives of the metric, first derivatives of the metric, no derivatives} | 5 |
| c | 10⁻⁶ added to the lapse's rate in the three outer layers of the box | 1 |
| d | after a step at a time from 0.5 to 3.5 one value of one field at one point is changed by 10⁻⁷ to 10⁻⁴ of the field's size | 5 |
| e | as d, from 10⁻⁵ to 10⁻⁴, together with dissipation 0.02 × 1.1 | 3 |

## Criteria

"Size" of a field: the largest value over the grid in its group, in the first run: metric (χ, γ̃), gauge (α, β), curvature (K̂, Ã, Θ, Γ̃). Levels: 10⁻¹⁰, 10⁻⁸, 10⁻⁶, 10⁻⁴ of it.

| | The tracer must say |
|---|---|
| none | the two are the same in every bit; no time, no place, no shape |
| noise | a difference, but none above 10⁻¹⁰; no place, no shape |
| a | **time:** where the start's rates predict a level to be passed before t = 0.25, the first time within 25 % or one saved step. **Place:** spread over the grid, not one point. **Shape:** power of time, 0.75 to 1.25. **Part** (from both runs' rates of the same state): dissipation, x within 1 % |
| b1 | the right term, its factor 0.001 within 1 % |
| b2 | time and place as in a; shape a power, 0.75 to 1.25; part: the right term, δ within 1 % |
| c | **place:** the outer edge. **Shape:** inward from the edge, at 0.85 to 1.15 times the speed of light. **Time:** the first saved one after the start |
| d | **shape:** a jump. **Time:** the saved interval that holds it. **Place:** the very point. **Field:** the right one. Size within 1 % |
| e | the jump as in d (time, point, field), *and* the steady growth before it, power 0.75 to 1.25 |

**The proof is passed if every line is met.** One miss in one draw is a miss, and it is said which.
Before this, as a test and not a part of the proof: a state written and read back gives the evolution's own rates and its own next step, to the last bit.

**Prediction.** none, noise, b1, c, d: met. a and b2: the part and the place are met; the power is the least certain, because this wave has modes that grow like t² and more, and because the levels are passed while the wave turns.

**A miss would mean** that the tracer is not yet used on another code for that kind of difference.

## Added before the proof was run

The tools were finished with trial draws (seeds 1 to 4 instead of 20261224). What came out of that, and what it changes:

- **The criteria above stay as they are and count.** The trials say that the one for the time in a and b2 will probably be missed in some draws. It carries the start's rate forward in a straight line to t = 0.25, a quarter of the wave's period, and the wave has turned by then. That is a fault of the criterion, seen too late.
- **One criterion is added** for a and b2, beside the old one: the tracer's times agree within one saved step with those at which a run with a tenth of the plant passes a tenth of each level. `prove.py` finds these without the tracer's code.
- **Shape:** in the trials the plain power was 0.73 for dissipation and 1.43 for the part without derivatives, outside the criterion. The tracer now fits the first eight saved times (or a factor 8 in time) and the whole separately, and gives a leading power that allows for the bend. The power judged is the leading power at first.
- **Jumps** are now found by the departure from the smooth course before them. The first version missed some of case e.
