# The equal binary R1 on two coarse grids, read farther out: plan and rules

26 December 2026, before any run. The answer of this binary is known (check 2, SXS:BBH:1132), so **nothing here is a check that can pass**. It decides how the blind binary (`../blind-q2/NEXT_RUN.md`) is read and on what grid.

## 1. Runs
R1's data, 0.15 (71238d3d7af9), `runs/*.toml` written by `tools/make_runs.py`, to t = 300, on the RTX 4090, one after the other.

| | Spacing at the spheres | Finest | Outer edge | Memory at the start | Hours, estimated |
|---|---|---|---|---|---|
| `coarse_near_edge` | 1.875 | 1/34 | 82.5 | 3.5 GB | 0.3 to 0.7 |
| `coarse`: the same with one level more outside | 1.875 | 1/34 | 165 | 4.4 GB | 0.3 to 0.7 |
| `fine` | 1.25 | 1/51 | 165 | 14.6 GB | 1.7 to 3.4 |

Ψ₄ on spheres from r = 40 to 70, every 5, each with 48 and with 12 rings; the record for infinity at r = 50 and 70 with l to 32, and at r = 50 with l to 16, as before. Everything at every coarse step.
A sphere has to lie six cells inside its level, so 70 is the farthest that the level of spacing 1.875 holds.
The bound of the memory once the boxes merge is 42 GB for `fine`; it assumes the largest merged box on every level at once, which does not happen: R1 at M/48 has a bound of 26 GB and ran on this card. If the card is full, `fine` goes on with `ram_expansion = "auto"` from its checkpoint, and that is said.

## 2. Questions and rules
Read by `tools/read_far.py`. `roemer cce` with everything at its default.

| | Measured | Rule |
|---|---|---|
| 1. Do far spheres cost accuracy? | mismatch of Ψ₄ (2,2) with the catalogue, published formula from one sphere, 48 rings, r = 70 against r = 50 | **no** at a spacing if r = 70 has at most 1.25 times the mismatch of r = 50 there |
| 2. Does the outer edge touch the waves? | `coarse_near_edge` against `coarse`: the (2,2) wave at r = 50 and 60, no shift allowed; energy at infinity from r = 50 | **yes** if the mismatch is above 10⁻⁴ or the energy in l = 2 to 4 moves by more than 1 % |
| 3. Is the noise in l = 5 to 8 at infinity the reading? | `coarse`, r = 50: l to 16 (17 rings) against l to 32 (33 rings) | **mostly the reading** if it falls by more than half; otherwise it is in the fields |
| 4. Does the energy at infinity hang on the sphere? | l = 2 to 4, from r = 50 and from 70, `fine` | **no** if they agree within 1 % |

Reported beside it: mismatch with 12 rings; the energy against the published 0.03506 (Brügmann et al. 2008), known and missed before with 0.0342 and 0.0349 on the coarse grid of the time; the mass and spin of the final hole.

## 3. What follows for the blind binary
- 1 is *no* at 1.875: grid A (4/3 at the spheres) is enough, judged sphere r = 70. *No* only at 1.25: grid B. *Yes* at both: the judged sphere stays at 50.
- 2 is *yes*: the edge goes to 160 at least, and a run with the plain Sommerfeld edge is planned before the blind one.
- 4 is *yes*: the energy is not used in any criterion of the blind run.

## 4. Predictions
1: no at both spacings (see section 5). 2: the mismatch below 10⁻⁴; the energy within 1 %. 3: mostly the reading, less clearly than for the head-on collisions. 4: within 1 %.

## 5. Known when this is written
The reading script was tried on R1's old runs (spheres 30, 40, 50, edge 80), mismatch by the formula:

| | r = 30 | 40 | 50 |
|---|---|---|---|
| M/32, spacing 2 at the spheres | 5.4·10⁻⁴ | 7.4·10⁻⁴ | 7.2·10⁻⁴ |
| M/38, 5/3 | 4.7 | 5.5 | 5.5 |
| M/48, 4/3 | 4.3 | 4.7 | 4.7 |

**So the mismatch grows only a little with the way, even at spacing 2.**

## 6. Order and stopping
After the runs of the gradient edge and the laptop's check 5. `coarse`, `coarse_near_edge`, `fine`. A run that stops with an error is reported and not changed. No other sphere or window is tried for the rules. One figure: mismatch by sphere, and the energy by l at infinity.

## 7. Change before any run, 26 December, 07:50
**The start data come from the spectral solver** (`solver = "spectral"`), as in the blind binary's files. The default solver leaves data whose mass far out hangs on the spacing of the coarsest level (review of 25 December, IDA-1: 0.991 to 1.001 for R1, 0.9957 exact). `coarse` and `coarse_near_edge` differ in just that level, so question 2 would have compared two different binaries, and question 4 leans on the energy.
The old runs in section 5 have the default data, so they are not compared with the new ones to better than that.
