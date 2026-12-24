# Does imposing the algebraic constraints change the gauge wave's collapse?

24 December 2026. **An investigation, not a check.** Rows 3, 4 and 6 of the ten checks stay *failed* in the puncture gauge whatever comes out. Written and committed before the runs.

**Why.** The tracer showed ([RESULTS_READ_ET.md](../../trace/RESULTS_READ_ET.md)) that the other code keeps the trace of Ã at zero and ours, as it stands, does not. Our setting `impose_algebraic_constraints` sets det γ̃ = 1 and tr Ã = 0 after every whole step (the other code's states show the trace zero and the determinant free).

**Question.** Does the setting change when Roemer's gauge wave at A = 0.1 collapses, or how its error grows?

**Runs.** A = 0.1, x of length 1, 1+log lapse, Gamma driver with coefficient 1 and η = 2, dissipation 0.02, Courant factor 0.25, as in [../PLAN.md](../PLAN.md). Z4c with κ₁ = 0.02, and BSSN; 100 and 200 points; the setting off and on: eight runs, to t = 200 or until the lapse is below 0.2 everywhere. A line every quarter of a crossing.
The stored Z4c runs end at t = 60, before the collapse, and there is none for BSSN; so "off" is run again. Until t = 60 its Z4c lapse must equal the stored one in all printed digits, or the runs are not used.

**What is measured**
- *Collapse:* the first time at which the largest lapse is below 0.5 (or the run is no longer finite; then that is said).
- *Error:* the wave is flat space, so the constraints are pure error. The root mean square of the Hamiltonian constraint, as the mean of its logarithm over t = 20 to 60, while the wave is resolved; and its growth rate, from a line through that logarithm, over 60 to 100.
- *Lapse:* the largest difference in its range (largest less smallest value), up to t = 60.

**What counts as an effect.** "Off" at 100 against 200 points is the measure.

| | An effect | No effect |
|---|---|---|
| Collapse | on differs from off by more than off at 100 differs from off at 200, by more than one crossing, and with the same sign at both numbers of points | otherwise |
| Size of the error | on/off, or off/on, is above the ratio of off between 100 and 200 points: **large**. Above 1.1 at both numbers of points and with the same sign: **small** | otherwise |
| Growth of the error | the rate differs by more than it does between 100 and 200 points, by more than 10 %, with the same sign at both | otherwise |
| Lapse to t = 60 | on differs from off at 200 points by more than off at 100 from off at 200 | otherwise |

**Seen before.** Z4c at 100 points with the same projection, in the diagnosis of the ten checks: "projection alone nothing" (lapse at t = 140: 0.09 with and without). Off, Z4c: collapse near t = 140 at 100 and 200 points. BSSN has not been seen beyond t = 2 (off).
**Prediction.** No effect on the collapse for Z4c; none or a small one for BSSN. The most likely cause of the collapse is that the wave becomes singular near t = 105 to 110, and no projection resolves that.
**Not told by this.** Projection after every substep, as opposed to every step; other amplitudes; φ in place of χ.
