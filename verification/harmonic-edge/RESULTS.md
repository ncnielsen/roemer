# A constraint-preserving outer edge: results

By the criteria of [PLAN.md](PLAN.md). Times in M.

The first code, the edge of section 4 of the specification, which missed N1 (section N below), is no longer in the source. It is in the history at commit 76dcc76e, with its tests and its run-file value; the run files `new_*.toml` and `run.sh tests` belong to it.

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
| γ₀ = 1, at the edge only (not in the equations inside: an error of `cube.py`, so not the case of Roemer) | 0.128 |
| fallback 1, the formula in all three layers | 0.234 |
| direction of the face's normal in place of the radial one | 1.00 |

The growth is faster on 17 points than on 11 (0.27, 0.12), so a finer grid does not help. 11 points are few for three layers, so the number for fallback 1 is a hint and not a verdict. The same second-order outgoing condition on a single scalar field decays in the same cube (11 and 17 points, all symmetries; slowest rate −0.095; `cube_scalar.py`). So it is the coupling of the ten components that grows. Why it does so at a corner we have not derived.

**O, the option off:** 100 tests of `gh::`, `sgb::`, the reference points and the run-file keys pass, those that compare bits among them. Eleven long ones were stopped on the laptop after 90 s and are open.

**Files:** `cube.py`, `cube_scalar.py`, `results/cube.txt`, `results/noise17.txt`, `growth_of_noise` in `solver/tests/harmonic_edge.rs`.

## E. Conditions for edges and corners, in the linear matrix, 1 January 2027: all three miss, and so do both forms of summation by parts

Rates in 1/(half width of the cube); at most 0.001 is allowed. `corner.py`, `corner_mode.py`, `penalty.py`; all output in `results/`. No Rust.

**The matrix is the right one.** With the edge of section 4 it gives 0.268 on 17 points, where Roemer's noise grew at 0.266. The iterative solver agrees with the dense one to 10⁻⁵ for a growing and for a decaying case.

**Why the noise grows (the edge of section 4).**
- **It is a mode of the grid, not of the equations.** Frequency × spacing is 1.48, 1.48, 1.52 and 1.51 on 11, 13, 15 and 17 points (about four points to a wave), while the rate rises: 0.124, 0.177, 0.224, 0.268. It also violates the constraints (|C| is 0.6 of the first derivatives inside), which no growing mode of the continuum can do: there C_a obeys a decaying problem of its own.
- **Where:** ψ_mm at the corners, 9.7 in units in which the trace is 1.8, dd 0.6, dm 0.5; dA, mA and the wave's part are zero at the corner by symmetry. ψ_mm is the component that the condition on K·m sets, the last one in the chain coordinates, trace, ψ_mA, ψ_mm.
- **Why ten components and not one:** for a fixed direction n the chain has the spectrum of one scalar field. With a direction that is oblique to the face and turns from point to point the chain closes to a loop.
- **The test of this idea is not clean (E1).** With the rays from a centre moved away by s = 1 the growth is gone (−0.014; the mode of the grid at −0.035), from 0.059 at s = 0. But at s = 4 another mode appears, slow and fast growing (0.576), so the prediction "gone at s = 4" has failed. The face normals of E-a, which do not turn on a face, remove the mode of the grid altogether (its rate is −0.28). We have no derivation that gives the rate.

| Condition | 11 points | 17 points | |
|---|---|---|---|
| E-b: radial, L_a and Ψ₀ | 0.083 (γ₀ = 0, no shift) | not run | **missed**: still the mode of the grid |
| E-a: faces together | 0.051 (γ₀ = 0), 0.053 (γ₀ = 1), no shift | 0.045 (γ₀ = 0) | **missed**: one slow mode without oscillation, hardly changed by the grid |
| E-c: faces together, L_a and Ψ₀ | no solution | | **missed**: on edges the equations solved together are singular |

**Summation by parts with a penalty** (section 11 of the specification). The operators have the properties asked for, to 10⁻¹⁵.

| Form | γ₀, shift | 11 points | 17 points | |
|---|---|---|---|---|
| S-1, with 1/r | 0, none | 0.0001 | 0.0001 (one of four classes of symmetry) | met as far as run |
| | 1, none | −0.164 | −0.152 | met |
| | 1, a fifth of the shift | −0.150 | | (reported only) |
| | 1, half the shift | −0.094 | | (reported only) |
| | 1, the full shift | **0.0269** | **0.0263** | **missed** |
| S-0, without 1/r | 0, none | 0.0001 | | met as far as run |
| | 1, none | 0.0001 | | met as far as run |
| | 1, the full shift | **0.0015** | **0.0015** | **missed**, by half of what is allowed |

Cases that are not in the table were not run or not finished, as one miss decides.

- **No growing mode of the grid is left.** Both misses are slow, without oscillation, and the same on 11 and 17 points: they belong to the conditions with a strong shift (0.37 of the speed of light), not to the differences. S-1 is stable up to half that shift at least. At the edge of a hole at 32M the shift is about 0.06.
- **With γ₀ = 0 violations of the constraints hardly leave** in S-1 and S-0: modes at frequency 2.72 = (π/2)√3 and its like, which are C_a = 0 on all faces, with rates of 0 to −0.005. That is the reflection by C_a = 0 which section 2 of the specification warns of. Damping removes them (γ₀ = 1). V1, which is measured with γ₀ = 0, would probably fail.
- **The penalty is stiff:** its fastest decay is 16 to 24 over the spacing, so the Courant factor may be at most about 0.17 without a shift and 0.12 with it, for the whole run where level 1 sets the step; N, W, V and H have 0.25.


## F. The slow mode of S-1 with the full shift, 1 January 2027: the 1/r explanation is contradicted, work stopped

The next step was to be S-1 with the term 1/r derived for a shifted background, on the explanation that 1/r, which holds for a wave without shift, feeds the slow mode. The mode was to be taken apart first, and the work to stop if that contradicts the explanation. It does. **No specification was written and no eigenvalue of the new form was computed.** `penalty_mode.py`, `leave.py`; output in `results/`.

**What the mode is** (11 points, γ₀ = 1, rate 0.0269). It is smooth, without oscillation, and keeps the constraints (C_a inside is 0.001 of the first derivatives). It is largest on the three faces where the shift points outwards, in the trace, ψ_mm and ψ_mA, the components that C_a = 0 sets. Of the penalty, the condition on h_dA (+0.06) and C_m = 0, which sets ψ_mm (+0.06), feed it; the other five conditions damp it (−0.12 together). The rest of the matrix, inside and the faces' own share, gives +0.03.

**What 1/r does to it.** Only a part of 1/r was taken, in all conditions alike:

| Part of 1/r | 0 (S-0) | 0.2 | 0.5 | 0.9 | 1 (S-1) |
|---|---|---|---|---|---|
| Rate | 0.0015 | 0.158 | 0.131 | 0.050 | 0.027 |

- Without 1/r the mode hardly grows, so the term is needed for it. But at its full strength the term **damps** the mode: a tenth less of it nearly doubles the rate. By condition, the derivative of the rate is −0.24 in all: h_dA +0.17, wave −0.22, h_dm −0.18, d^a d^b h −0.02.
- For a wave from the cube's centre in coordinates with a constant shift, 1/r becomes 1/R, R the time that light takes, |x + βR| = R (checked against the shifted wave equation). Where the shift points outwards R is larger than r, so the term gets **weaker** exactly where the mode lives. The derivative of the rate in that direction is **+0.060**: to first order the mode would grow faster, not slower. To first order only; for the change from 1 to 0.9 the first order gives 0.0507 and the eigenvalue is 0.0503.
- So the wrong spreading of the wave is not the cause. A term about a sixth stronger than 1/r would by the same slope bring the rate to zero, but that would be a fit, without a derivation.

This derivative of the new form was seen before any prediction was committed. Whoever takes the form up later must count it as known.

**The edge as it would be used** (S-1 as it is, a constant shift of 0.06, 11 points). The runs with a hole have γ₀ = 0.5, 1 and 2/M and the edge at 32M, so 16, 32 and 64 in 1/(half width):

| γ₀ | 16 | 32 | 64 | 32, 17 points |
|---|---|---|---|---|
| Rate | −0.155 | −0.122 | −0.033 | −0.144 |

A hole's shift points outwards on all six faces, which is where the mode lives; the constant shift does so on three. That case is not tested.

**How fast a violation leaves** (a pulse in the middle, shift 0.06, rms of C_a in units of its first value, time in half widths):

| Edge | γ₀ | Points | 2 | 4 | 10 | 20 | 40 |
|---|---|---|---|---|---|---|---|
| S-1 | 0 | 17 | 0.93 | 0.68 | 0.69 | 0.99 | |
| S-1 | 0 | 11 | 0.93 | 0.57 | 0.58 | 0.87 | 0.51 |
| S-1 | 32 | 11 | 0.11 | 0.07 | 0.02 | 0.004 | 0.0002 |
| section 4 (the one in Rust) | 0 | 17 | 0.13 | 0.11 | 0.22 | | |

The edge of section 4 lets a violation out within one crossing (its later rise is its growing mode of the grid). With γ₀ = 0 a violation does not leave at all in S-1: it is reflected, as C_a = 0 on every face says. Damping removes it, not the edge. V1 would be missed.

**Where it stands.** The check stays failed, and the held edge stays.

## G. S-1 as a limited option, part A, 1 January 2027: missed at the strongest damping, work stopped

`penalty_hole.py`, `bulk_mode.py`, `results/penalty_hole.txt`, `results/bulk_mode.txt`. The shift points outwards on all six faces, b = 0.06 on the middle of a face. Largest real part per half width, at most 0.001 allowed:

| γ₀ with the edge at 32M | 11 points | 17 points |
|---|---|---|
| 0.5/M (16) | −0.117 | −0.109 |
| 1/M (32) | −0.049 | −0.107 |
| 2/M (64) | **0.183, missed** | **0.086, missed** |

With a constant shift the matrix is that of `penalty.py` to 10⁻¹³, and the shift used here keeps the cube's symmetries, so that each class is solved by itself.

**What the growing mode is, as far as it was looked at.**
- It oscillates: frequency × spacing is 1.8 on 11 points and 0.8 on 17. It is not the slow mode of section F.
- It appears where the damping is hardly resolved. On 11 points with b = 0.06 the rate is −0.117, −0.049, +0.021 and +0.183 for γ₀h = 3.2, 6.4, 9.6 and 12.8. On 17 points it is −0.109, −0.107 and +0.086 for 2, 4 and 8.
- It needs the edge: on an endless grid no short wave grows for the same γ₀h and shift (wave vectors on a grid of 24 along each axis).
- It needs a shift that points outwards: −0.038 without a shift, and −0.033 with a constant one (section F), both for γ₀ = 64 on 11 points.

So with b = 0.06 all cases up to γ₀h = 6.4 are stable and all from 8 on are not. The hole's run files of this folder have a spacing of 1.6M or less at the edge, so γ₀h is at most 3.2 there. That would suggest a limit on γ₀h, but it was found after the criterion had been missed, so it does not turn the miss into a pass.

**Not done, as the plan says:** the limit for b was not measured (one case had been reached: b = 0.12, γ₀ = 16, 11 points, −0.070), and no Rust was written into this branch. The edge of section 4 is therefore still in it. The held edge stays and the check stays failed.

## H. Part A2, a limit on the damping, 1 January 2027: met

The limit γ₀h ≤ 3.2 was found after the miss of section G and fixed before these nine cases, on grids that had not been used. Shift 0.06 outwards on all six faces; largest real part per half width, at most 0.001 allowed (`results/penalty_limit.txt`):

| γ₀h at the edge | 13 points | 15 points | 19 points |
|---|---|---|---|
| 3.2 | −0.114 | −0.111 | −0.107 |
| 1.6 | −0.114 | −0.111 | −0.108 |
| 0.8 | −0.114 | −0.111 | −0.108 |

**The shift, measured on 13 points** (no criterion; `results/penalty_shift.txt`):

| b | γ₀h = 3.2 | γ₀h = 0.8 | |
|---|---|---|---|
| 0.12 | −0.069 | −0.067 | stable |
| 0.25 | **0.130** | **0.049** | not stable |
| 0.5 | **2.10** | **0.513** | not stable |

So **the limit of the option is a shift of 0.06 of the speed of light**, half of 0.12. At a distance r from a hole without spin in Kerr–Schild coordinates this ratio is 2M/r, so the edge has to be at 33.4M or farther: the edge at 32M of check H (0.0625) is refused.

**The step:** the fastest decay times the spacing was 19.7, 22.1 and 26.4 for γ₀h = 0.8, 1.6 and 3.2 at b = 0.06, the same on all three grids. The option asks for a Courant factor of at most 2.5/(18.5 + 2.8 γ₀h), which keeps the decay per step below 2.5, where RK4 is stable up to 2.78: 0.108 for γ₀h = 1.6.

The slowest mode of the nine cases does not oscillate, and its rate hardly depends on the grid or on the damping.

## I. The option in Roemer, 2 January 2027: part C

`solver/tests/harmonic_edge.rs`; output in `results/option.txt`. Criteria in [PLAN.md](PLAN.md), part C. Flat space only, no black hole.

| Check | Criterion | Found | |
|---|---|---|---|
| C1 noise, γ₀ = 1/M, shift 0.06, 21 points | no growth from 10 to 40 crossings | 1.0·10⁻¹¹ at 10, 6·10⁻¹³ at 40 (1.8·10⁻¹⁰ at the start) | met |
| C2 a violation of the constraints inside, γ₀ = 1/M, 21 points | at most 5 % left after 10 half widths | 2.3 % | met |
| C3 a wave through the edge | order at least 1.8 | 3.64 | met |
| C4 the growing case of the matrix (shift 0.37, γ₀ = 1, 11 points) | rate within 10 % of 0.02685 | 0.026855 | met |

- **C2: it is the damping that removes the violation.** With γ₀ = 0.01 per half width 48 % is left at the same time.
- **The Rust code is the matrix.** For a random disturbance of ψ and Q at every point the rates agree, number by number, within 8·10⁻⁸ where the largest is 8·10².
- Every refusal has its case in `the_constraint_preserving_edge_of_a_run_file` (`solver/src/spacetime/gh/tests.rs`).
- **C1 and C3 ran on the 32-thread machine** on 2 January, until 01:08 and 02:46. **C3 in numbers:** what the near edge does is 0.201, 0.057 and 0.062 of the wave's amplitude on 1/3, 1/6 and 1/12. The order is that of the differences point by point, not of these three sizes. The limit, about 6 %, is the reflection of a wave so near the edge that much of it arrives slantwise; it does not go away with the spacing.
- All four are met. The full tests of the branch come next, and then a plan for the spinning hole with its criteria first.

## J. The program of part D: its checks, criteria written 2 January 2027, 02:49, before it was compiled

`solver/examples/harmonic_edge_spin.rs`, called by `run_hole.sh`. All checks on the processor.

| Check | Criterion |
|---|---|
| J1 the old numbers | held edge, step 0.25, 41 points at 0.2M, to 2M with a row every 1M: the four old columns are those of `new_checks_spin spin 41 0.2 2 1 processor` of a551e78a, character by character. So are those of the same example after this change |
| J2 stopped and continued | new edge, step 0.10, 45 points at 0.2M, to 2M: a run that was killed after a saved state and started again has the same columns, except the time used, as one that was not, and the same state at the end, bit by bit |
| J3 the new edge runs | the run of J2 reaches 2M, is finite, and is not refused |
| J4 the option's refusals hold here | with the new edge, a step of 0.25 is refused, and so is the old box (41 points, edge at 32M, shift 0.0625). No result is written |

**Found, 2 January 2027, until 03:46:** all four met, one thread each, on the laptop.

| Check | Found | |
|---|---|---|
| J1 | the four columns are the same characters in all three rows. The old example, whose hole and measures moved to `solver/examples/spinning_hole/hole.rs`, writes the same file as before | met |
| J2 | killed twice, each time 20 s after a saved state, at t = 0.29M and 0.57M, between two rows: the same columns and the same SHA-256 of every number of the state at 2M | met |
| J3 | reaches 2M. Constraint error 1.015·10⁻⁴, 8.80·10⁻⁵ and 9.45·10⁻⁵ at 0, 1M and 2M; irreducible mass 0.98182 | met |
| J4 | step 0.25: "courant of at most 0.108"; 41 points: "the shift at the outer edge is 0.063 … above the limit 0.06" | met |

- **The shift at the edge** was 0.056821, 0.056824 and 0.056827 in the three rows. Two M say nothing about 1000M, but the limit of 0.06 is not far, and a run that passes it ends there and misses 5a.
- **Time.** A step of the 45-point grid took 67 s of one core (938 s for 14 steps with three rows). From the points and the steps, with cores as fast as these and no loss from sharing the work, neither of which was measured:

| Points | Steps to 1000M | One core, 1M | Core hours to 1000M | On 12 threads |
|---|---|---|---|---|
| 45 | 6300 | 7 min | 117 | 10 h; 20 h on the six threads it gets beside the control |
| 67 | 9400 | 35 min | 578 | 48 h |
| 89 | 12500 | 108 min | 1800 | 150 h |
