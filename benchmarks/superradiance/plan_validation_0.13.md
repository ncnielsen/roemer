# Superradiance validation for 0.13: plan, fixed before the runs (D42)

Set-up of both runs: `gpu/examples/superradiance` (with the layout rule of `fields::superradiance_layout`),
`SR_FILTER=0.3592,80,480`, spin 0.99M, Mμ = 0.4, finest spacing 0.05M, 5 levels, t = 400M after the filter, Kerr
excision radius 0.90M, dissipation 0.5, output every 0.8M. Only the points per box differ.

**Measure.** Mω_I is half the slope of a straight line through ln E against t over the 400M (`growth_rate.py`; on
0.12's `h1_f_h05` it gives that run's 2.196·10⁻⁴); Mω_R from the unwrapped phase of the amplitude. 50M windows are
reported. A fit to the amplitude's modulus is given for information only.

**Marks** (Dolan 2018, arXiv:1806.01604, Table I): Mω_I 2.36943·10⁻⁴ within 5 %, Mω_R 0.35920565 within 0.5 %.

**Stopping rules.** S1: the rms of the Gauss-constraint field Z between r₊ and Kerr r 1.5M grows faster than 2ω_I =
4.7·10⁻⁴/M over 50M windows, sustained for 50M, after 60M of the run proper: the run is stopped by PID and no rate
counts. S2: a non-finite value stops it. S3: a watchdog of 6 h (run 1) and 9 h (run 2).

**Runs.**
1. 101 points (finest half-width 2.5M, the layout rule's minimum), plan of 21 Dec 22:17. Done 22 Dec 07:22:
   Mω_I 2.2573·10⁻⁴ (−4.73 %), Mω_R 0.359212 (+0.0016 %); S1 did not fire (`v1_f_h05_n101`).
2. 121 points (finest half-width 3.0M), decided 22 Dec 07:25 before it runs: does the rate still move with the box?

**Decision for 0.13 (the laptop session, 22 Dec 07:25, before run 2).** Superradiance is VALIDATED for 0.13 only if run
2's Mω_I is also within 5 % of Dolan 2018 by the planned energy fit. If it is not, superradiance stays EXPERIMENTAL with
both numbers stated, and the rate moving with the box is the finding. The modulus fit stays for information.

**Result of run 2** (22 Dec 13:04). Mω_I 2.2593·10⁻⁴ (−4.65 %), Mω_R 0.359209 (+0.0010 %), S1 did not fire: by the decision
above, VALIDATED for 0.13 at this configuration. The rate moves by 0.09 points from half-width 2.5M to 3.0M, against 2.6 points from 2.0M to
2.5M. In both runs three of the eight 50M windows lie outside 5 % (down to −5.7 % and −6.2 %); the plan judges the fit
over 400M. The run ran out of card memory at the end of the filter phase and was resumed from its checkpoint of twelve minutes
before; no rate had been seen.
