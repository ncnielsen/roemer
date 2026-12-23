# Plan: the R1 binary's radiated energy and angular momentum by characteristic extraction at M/48 (soft check 8)

Written 23 December 2026, before the run. Nothing is run by this plan.

## Why
Check 8 failed: `roemer waves`, extrapolating Ψ₄ from r = 30, 40, 50, gives 0.0362 and 0.0371 for the energy (orders 1 and 2; mark 0.03506 ± 2 %) and 0.2554 and 0.2367 for the angular momentum (mark 0.232 ± 0.0063). The diagnosis
(`verification/soft-checks/`) blames the extrapolation from close spheres. Characteristic extraction (CCE) needs none. **Question: does CCE from the same evolution meet the marks?**

## The run
`runs/binary_r1f_cce.toml` as it is: `binary_r1f.toml` (M/48, the run judged first) to t = 320 with worldtubes at r = 30 and 50, recorded every 0.5, l ≤ 16. 9.06 M points, 14.4 GB.
Time on the RTX 4090: about **7.5 h** (5278 s measured for the M/32 run, times 5.1 for points and steps): two nights, 00:00 to 05:30 at the latest, checkpoint every 15 min, or one go.
Then, on the processor, some minutes each: `roemer cce RUN.h5 --series cce_worldtube_N --mass 1.010` for both worldtubes, every other option at its default. (The M/32 numbers below used the program of 0.13's `feat/memory-0.13`, l_max 24.)

## The method, fixed now
`benchmarks/tools/cce_energy.py` on the two outputs:
- energy from the news, angular momentum from the news and the strain rebuilt from it (fixed-frequency integration, cut-off 0.066 |m|/2);
- modes **l = 2 to 4**, as in the first judgement. The modes l = 5 to 8 are **left out because they are noise here**: at M/32 they hold 0.0097 (r = 30) and 0.0080 (r = 50), a quarter of the signal's energy, and 0.0018 and 0.0012 of it arrive after
  the ringdown, when nothing radiates. They are reported, and are a finding of their own about `roemer cce`, to be looked into separately;
- **the whole record, from u = 0, with the initial burst.** The burst is radiation the initial data's mass pays for, and the paper gives no cut-off time for its 3.52 %. The value from 110 before the peak on is reported, not judged.

## Marks (unchanged from `verification/soft-checks/plan_marks.md`, section 8)
| | Mark |
|---|---|
| 8a radiated energy | 0.03506 ± 2 % (0.03436 to 0.03576) |
| 8b radiated angular momentum | 0.232 ± 0.0063 (0.2257 to 0.2383) |

**Both worldtubes must lie inside both marks**, as both orders had to before: otherwise the choice of the worldtube decides the answer. The first judgement (failed) stays beside this one, and `roemer waves` is not
cleared by a pass here: its error from r ≤ 50 stays as stated.

## Known when written (not blind)
The same method on the M/32 run:

| M/32 | E, judged | E without the burst | J, judged | J without the burst |
|---|---|---|---|---|
| r = 30 | 0.03486 | 0.03353 | 0.2306 | 0.2146 |
| r = 50 | 0.03418 | 0.03288 | 0.2277 | 0.2120 |

At M/32 8b would pass and 8a fail, by 0.5 % at r = 50. The rule on the burst was chosen with these numbers in view, and it matters: without the burst and the early inspiral all four energies and angular momenta lie below the marks.
The mass balance (ADM mass less the final hole's mass) is 0.0359 at M/32 and 0.0352 at M/48.

*Predictions:* E(30) 0.0345 ± 0.0005, E(50) 0.0339 ± 0.0005, J(30) 0.231 ± 0.002, J(50) 0.228 ± 0.002: **8b passes, 8a most likely fails narrowly at r = 50.**

## Checks that go with it (reported; they do not change the verdict)
- Resolution: M/32 against M/48. If E or J changes by more than its mark's half-width, the result is not resolved and does not pass.
- The integration: the output thinned twofold (at M/32 no change in five digits), and `--dt 0.1` instead of 0.2.
- The balance: radiated energy plus the final hole's mass against the ADM mass, 0.996.

## Stopping rules
After the first night (about t = 230) nothing is judged. One run; no other worldtube, cut or mode range is tried for the verdict. If 8a fails, the check stays failed, and the next question is why
the two worldtubes differ by 2 % (the news at r = 30 holds a burst of 0.0006 where r = 50 holds 0.0002).

## Amendment 1 (23 December 2026, before the run)
- The run goes in one piece, and the extraction uses the same program: main at **ffcfb2e1**, the defaults (l_max 24).
- The noise in l = 5 to 8 has been looked into (`results/cce/high_modes.md`): it is short waves of the Cauchy grid at ω ≈ 1.1/h, not made by the extraction, and was known in part since 21 December (`plan_memory.md`); this plan called it a new finding,
  which was wrong. It also puts about 1 % into the judged l = 2 to 4 at M/32. No change of the method or the marks.
- *Prediction for the noise at M/48:* the energy in l = 5 to 8 falls from 0.0097 (r = 30) and 0.0080 (r = 50) to below 0.004.

## Amendment 2 (23 December 2026, before the run): the waves observer only
- The run records Ψ₄ every 1/3 instead of 1 (its time step) and at r = 30, 35, 40, 50, 60, 70 instead of 30, 40, 50, for the work on `roemer waves` (branch diag/waves-to-infinity-0.15). Run file: `runs/binary_r1f_cce_waves.toml`,
  a new file, so that the identity record of the old one stays; on the card it stands under the old name, so the output is still `binary_r1f_cce.h5`. Evolution, both worldtubes, the extraction and all marks above are unchanged.
- Known now: the recorded Ψ₄ is contracted with vectors of unit length in the flat metric, not in γ, and so is too large by about (1 + M/2r)⁴. The marks here are judged from the worldtubes, which do not use it.
