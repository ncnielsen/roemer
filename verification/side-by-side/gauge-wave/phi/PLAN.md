# φ in the place of χ: the first step, and the collapse of the gauge wave

25 December 2026. **An investigation, not a check.** Rows 3, 4 and 6 of the ten checks stay *failed* in the puncture gauge whatever comes out. Written and committed before the runs that are judged.

**Why.** Roemer evolves χ, the other code φ = −¼ ln χ. The tracer found that this explains nearly all of the difference between the two after one step ([RESULTS_READ_ET.md](../../trace/RESULTS_READ_ET.md)): from formulas, to 1 to 4 %. Here φ is really evolved.

**How.** An example program, [`solver/examples/gauge_wave_phi.rs`](../../../../solver/examples/gauge_wave_phi.rs). The solver is not changed and has no such setting. With φ, the program takes the differences of φ, and advects, dissipates and steps φ itself; the equations are the solver's own. It can also take the trace out of Ã after every step, as the other code's states show.

## 1. The program

| Check | Passed if |
|---|---|
| With χ it is the solver | the same table to the last digit as `gauge_wave_algebraic` without its projection, Z4c and BSSN, 100 points, 3 crossings; and as the four stored runs "off" of [../algebraic](../algebraic/README.md) to their end |
| With φ it is right to fourth order | A = 0.1, t = 1: the root mean square of the Hamiltonian constraint falls from 200 to 400 points with an order of at least 3.5, Z4c and BSSN |

## 2. One step from the other code's start

BSSN, 100 points, step 0.0025, dissipation 0.02, no damping. Four fields: Ã_xx, Ã_yy, K, Γ̃ˣ. The largest difference from the other code after one step, with φ and the trace taken out, as a part of what it is with χ as the solver does it.
**Explained** if it is at most 5 % in all four. The same after 20 steps (t = 0.05), judged apart with the same limit. φ alone and the trace alone are shown too.

## 3. The collapse

As in [../algebraic/PLAN.md](../algebraic/PLAN.md): A = 0.1, 100 and 200 points, Z4c (κ₁ = 0.02) and BSSN, to t = 200 or until the lapse is below 0.2 everywhere; the same measures, the same table of what counts as an effect, the same `judge.py`, with φ in the place of "on" and χ in the place of "off".
Also BSSN with φ **and** the trace taken out, which is nearest to the other code. Its lapse range to t = 60 at 200 points differs from the other code's by at most 7.0e-5 with χ. **Nearer** if at most half of that with φ and the trace taken out.

**Seen before.** The first row of the table in part 1 (3 crossings) has been seen: the same. With φ, Z4c and BSSN at 200 points have been seen to t = 2; the numbers were not compared with anything.
**Prediction.** Part 2: explained. Part 3: no effect on the collapse; the errors may differ in size.
**Not told by this.** Black holes, where φ is singular and χ is not; other amplitudes; a graphics card.
