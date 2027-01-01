# A constraint-preserving outer edge: results

By the criteria of [PLAN.md](PLAN.md). Times in M.

## R. Radial model, 1 January 2027: R1 and R2 missed with 1/r, met with 1/r + γ₀/2

Leading mode of a hole at rest, l = 0, with the edge of the specification; growth rate in 10⁻³/M, both spectral grids agree to 0.1 %.

| γ₀ | K_a with 1/r: 32M | 48M | K_a with 1/r + γ₀/2: 32M | 48M |
|---|---|---|---|---|
| 1/M (R1) | **+3.42, grows in 292** | **+2.08, grows in 482** | −8.3 | −3.9 |
| 0.5/M (R2) | **+3.96** | **+2.21** | −6.0 | −2.5 |
| 2/M (R2) | **+3.41** | **+2.08** | −9.4 | −4.2 |
| falling outwards (reported) | −10.8 | −7.3 | −10.8 | −7.3 |

- **R1 missed, R2 missed** for the edge as it was specified, with 1/r. By the plan: no code.
- **R3 met:** the held edge grows in 439.5, period 320, as in the model of `../radial-model`.
- **The other number, 1/r + γ₀/2,** was written into the plan as the alternative. With it R1 and R2 are met. But the plan's rule for taking it asks for more: that the slowest mode which breaks the constraints (κ above 0.01) fades at least 1.5 times as fast as with 1/r. At 32M it fades more slowly (rate 8.3 against 15.5), at 48M 1.8 times as fast. **So the rule is missed.** It was written for the case that both are stable; that they might not be was not foreseen.
- One mode with rate zero is left in every case: an offset is still possible, unlike what section 2 of the specification says.

**Beyond the plan, made afterwards** (`results/radial_more.txt`): fourth-order differences on 200 points give the same rates. With 1/r + c γ₀ every c tried from 0.03 to 2 is stable at 32M and γ₀ = 1/M, so the value ½ is not finely tuned. With c = ½ every distance from 16 to 96M is stable, the slowest at 96M fading in 57 000. γ₀ = 0.1 and 0.3/M still grow at 32M, as with every edge.

**(Wrong for slow violations; see section 10 of the specification.)** A likely reason (not shown): with damping, a slow violation does not travel like 1/r but dies out on the scale 1/γ₀. A condition that expects 1/r then lets it come in.

**Files:** `radial.py` (`results/radial.jsonl`), `radial_more.py`. Both need the folder `verification/radial-model`.
