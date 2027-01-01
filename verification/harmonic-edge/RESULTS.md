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

## S. The amended edge, 1 January 2027: S1 and S3 met, S2 missed in one of its six cases, S4 missed

Growth rates in 10⁻³/M. The three calculations are the spectral grids with 64 and 96 intervals and fourth-order differences on 200 points.

| | Edge | γ₀ | Leading mode, the three calculations | |
|---|---|---|---|---|
| S1 | 24M | 0.7 | −14.15, −14.15, −14.15 | met |
| S1 | 24M | 1.5 | −14.33, −14.33, −14.33 | met |
| S1 | 40M | 0.7 | −5.367, −5.367, −5.365 | met |
| S1 | 40M | 1.5 | −5.957, −5.957, −5.957 | met |
| S1 | 64M | 0.7 | −2.171, −2.172, −2.177 | met |
| S1 | 64M | 1.5 | −2.305, −2.307, −2.307 | met |
| S2 | 32M | 0.5 | −6.773, −6.773, **+0.01005** | **missed** |
| S2 | 32M | 1, 2 | −8.806; −9.712, all three | met |
| S2 | 48M | 0.5, 1, 2 | −2.687; −4.025; −4.324, all three | met |

**The miss.** The criterion allows 1·10⁻⁵/M; the differences on 200 points give 1.005·10⁻⁵. It is the mode of rate zero that every case has: the spectral grids give it as 10⁻¹⁰ and 10⁻⁹. Looked at afterwards (`results/radial_zero_mode.txt`), on 150, 200, 250 and 300 points it comes out as +1.3, +10.1, −8.2 and +1.4·10⁻⁶. It changes sign and does not approach a positive value, so it looks like the error of the differences, not like growth. The next mode is −6.8·10⁻³ on all of them. By its letter the criterion is missed all the same.

**S3, the offset,** met in all six cases: from 5000 to 10 000M the error of the metric does not grow. It stays for good, between 0.1 and 2.4 times the error of the pulse that was put in; the constraints fall to 10⁻⁹ and less.

**S4 missed:** growth begins at γ₀ = 0.407/M (32M) and 0.411/M (48M), outside 0.32 to 0.39. We cannot explain why weak damping grows. It decides nothing about the edge.

**Why the code is written all the same** (decided after these results; both misses stay misses). The radial checks choose a form of the condition and prove nothing about Roemer. The spectral grids put the mode of S2 at 10⁻⁹ or less, and with finite differences its sign changes with the number of points. What Roemer itself does is tested by the criteria in three dimensions, N, W, V and H1 to H5 of the plan, which stay exactly as they were committed. Below γ₀ = 0.5/M a run with a hole is refused.

**Reported:** with the damping that falls outwards the edge is stable at 24, 32, 48 and 64M. Every case has one mode of rate zero.

**Files:** `radial_amended.py`, `radial_zero_mode.py`, `ray.py` (the outgoing constraint wave in flat space).

## N. Noise in Roemer, 1 January 2027: N1 missed in the first of the eight cases

The edge of the specification (the formula in the outermost layer, Ψ₀ for the wave's part), flat space without shift, γ₀ = 0, 17 points. The run was stopped at 40 crossings of the 100, when it had left the linear range; the other seven cases were not run.

| Crossings | 5 | 10 | 15 | 20 | 25 | 30 | 35 | 40 |
|---|---|---|---|---|---|---|---|---|
| Root mean square of ψ − ψ_given | 2.2·10⁻⁹ | 3.4·10⁻⁹ | 4.9·10⁻⁸ | 6.8·10⁻⁷ | 9.9·10⁻⁶ | 1.4·10⁻⁴ | 2.0·10⁻³ | 6.4·10⁻² |

**N1 missed:** at most 10 times the value at 10 crossings is allowed; at 40 crossings it is 2·10⁷ times. The noise grows like e^(0.27 t), t in units of half the cube's width. N2 was not reached.

**Not a slip of the program, as far as we can tell.** `cube.py` was written apart from the Rust code. It sets up the same formulas on the same grid as one linear matrix, and has a growing mode too: rate 0.124 on 11 points, where Roemer's noise grew at 0.07 to 0.14 by 16 crossings. The unit tests find every part of the condition met to 10⁻¹² on random metrics.

**Where it grows:** in the corners of the cube. In the matrix's mode (11 points) a corner has 6.5 times the amplitude of a point on a face, in Roemer at 40 crossings 9 times. The face of a cube with a direction that is not its normal was argued in section 2 of the specification; for edges and corners there was no argument, and the radial model cannot see them.

What changes it, in the matrix on 11 points:

| Case | Largest growth rate |
|---|---|
| as specified | 0.124 |
| the metric's condition for the wave's part | 0.100 |
| γ₀ = 1 | 0.128 |
| fallback 1, the formula in all three layers | 0.234 |
| direction of the face's normal in place of the radial one | 1.00 |

The growth is faster on 17 points than on 11 (0.27, 0.12), so a finer grid does not help. 11 points are few for three layers, so the number for fallback 1 is a hint and not a verdict. The same second-order outgoing condition on a single scalar field decays in the same cube (11 and 17 points, all symmetries; slowest rate −0.095; `cube_scalar.py`). So it is the coupling of the ten components that grows. Why it does so at a corner we have not derived.

**O, the option off:** 100 tests of `gh::`, `sgb::`, the reference points and the run-file keys pass, those that compare bits among them. Eleven long ones were stopped on the laptop after 90 s and are open.

**Files:** `cube.py`, `cube_scalar.py`, `results/cube.txt`, `results/noise17.txt`, `growth_of_noise` in `solver/tests/harmonic_edge.rs`.
