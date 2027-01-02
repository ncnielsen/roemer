# Rounding that adds up in the extraction of waves to infinity

1 January 2027, 12:16, before any run and any code for it.

**What is wrong.** On Robinson–Trautman waves of size A = 0.01 at l_max = 16 the error of the news at t = 2.5M is 1.04·10⁻¹⁰, 2.05·10⁻¹⁰ and 4.07·10⁻¹⁰ for time steps of 0.02, 0.01 and 0.005M (version 0.18, `new_checks_b robinson 0.01 16 STEP 2.5`). Half the step doubles it, so it grows with the number of steps. That is about 8·10⁻¹³ a step: small in every run so far, but it sets a floor that a finer step raises.

**What Roemer does to its state at every step** (`solver/src/cce/evolve.rs`). The state is J on the volume, the angular coordinates as unit vectors x^i, and the inertial time.

| | Operation | Can it add up? |
|---|---|---|
| a | J is replaced by its filtered self: forward and inverse transform, modes above l_max − 2 left out | yes: the two transforms are each other's inverse only to rounding, and the same small error comes back at every step. J = 0 in this solution, so here it can show little |
| b | the three x^i are replaced in the same way | the same, on numbers of size 1 |
| c | the increments of the Runge–Kutta step are added to J, x^i and the inertial time | rounding of the last digit per step, of changing sign |
| d | the time is added up, t → t + dt | as c |

What is filtered inside the right-hand side (H = ∂_u J, the velocity of x^i) is multiplied by dt and cannot give an error that grows as 1/dt.

**Why the filters must stay.** Until 21 December 2026 only H was filtered. J kept its first modes above the filter for ever, and the strain of a binary ran away. The cure was to filter the evolved state as well.

**The repair to be tried.** The filter F leaves out the modes above l_f: F = 1 − P, P the projection on the modes above l_f. Today the state becomes F(state), computed by a full round trip of all modes. The same in exact arithmetic, for a field made of the grid's modes, is state − P(state): only the high modes go through the inverse transform, and they are subtracted. The low modes are then never rewritten, so that they collect no error, while the high ones are removed at every step as before. What is left of the rounding in P sits in the high modes and is removed at the next step. If rounding from c remains, the sums can carry their lost digits along (compensated summation).

*One difference, seen while writing the code and before any run.* The grid has more points than modes. Today's filter also removes what is no mode of the grid at all; removal leaves it. Nothing but rounding can put such a part into the state, since every increment has been filtered in today's way. It is not removed either, so R6 to R8 must show that it stays small.

## Switches, one at a time

On the example above, steps 0.02, 0.01 and 0.005M, l_max = 16, A = 0.01, everything else unchanged:

| | Switch |
|---|---|
| W0 | none |
| W1 | J not filtered after the step |
| W2 | x^i not filtered after the step |
| W3 | neither |
| W4 | x^i filtered by removal, J as today |
| W5 | both by removal |
| W6 | sums of J, x^i and the inertial time compensated, filters as today |
| W7 | W5 and W6 |

An operation is said to add the rounding if the error at 0.005M without it is at least ten times smaller than with W0. W1 to W3 only find the cause. They are no repair, since the filters must stay.

J is zero in this solution. So the round trip is also measured by itself: a field of spin 2 and one of spin 0 with modes up to l_f and size 1 is filtered 125, 250, 500 and 1000 times by either form, and compared with itself before.

## Criteria

| | Criterion | Reason |
|---|---|---|
| R1 | W0 gives the three errors above to 5 % | the same fault is being looked at |
| R2 | with the repair, the error at t = 2.5M at half the step is at most 1.2 times that at the step, for 0.02 → 0.01 and 0.01 → 0.005 | flat is 1, rounding of changing sign would give 1.41, today's is 1.97 |
| R3 | with the repair, the error at 0.005M is at most a tenth of today's | otherwise another source is as large |
| R4 | filtered 1000 times by removal, both fields change by at most 2 times what they change after 125 times | shows for J what the example cannot |
| R5 | check 10 of `new-checks-0.16b` with its old criteria unchanged, all ten runs: passed, and no news error larger than 1.05 times the present one | the exact wave must not get worse |
| R6 | the case that ran away stays bounded: `off_centre_schwarzschild_in_a_rotating_frame_stays_bounded` with the repair in place of today's filter, its own limits unchanged; the largest strain after u = 30 within 1 % of today's | it fails without a filter of the state |
| R7 | the radially deformed hole, `deformed_worldtube_radiates_no_news`, its own limits unchanged, with the repair | the other case that grows at the filter's edge |
| R8 | the binary's record that ran away on 21 December (r = 30, from t = 80 to 200, l_max 16, 20 and 24, each with l_f = 14): finite, and the inertial time and the strain's (2,2) mode within 1 % of today's filter at u = 200 | the real case. It needs the saved record, which is not on this laptop |
| R9 | off: the same bits as before in every test of the extraction and in the example | nobody's run may change |
| R10 | cost of a step with the repair at most 1.05 times today's | it does less work, so more would be a fault |

R2 to R7 are judged for the repair of W5. If W5 misses R2 or R3 and W7 meets them, the repair is W7. If both miss, no option is added, and the finding is reported. No criterion is changed after a run.

**As an option**, off by default, if R1 to R7, R9 and R10 are met. R8 and a release must come before it can become the default, and that is the Author's decision.

**Second run in the generalized harmonic formulation: no.** The extraction takes the metric on a sphere, whatever equations gave it, and the exact solution here needs no evolution at all. The fault is within the extraction.

**Predictions.** W2 and W3 remove the growth, W1 and W6 change nothing that can be seen (85 %). W4 and W5 meet R2 and R3 (75 %); the error left is 10⁻¹² to 10⁻¹¹. R6 and R7 met (90 %).

**Time.** The switches: to be measured with the first run; what takes over ten minutes goes to the workstation as a script. R5 took about half an hour there by its plan's estimate. Coding: under an hour, most of it building and tests.

**Sources.** Bishop, Gómez, Lehner, Maharaj & Winicour 1997, gr-qc/9708065 (the characteristic equations); Moxon, Scheel & Teukolsky 2020, arXiv:2007.01339, and Moxon et al. 2021, arXiv:2110.08635 (the scheme), as they are cited in Roemer's own code; Roemer's plans `plan_cce_gate.md` (steps 1b to 1d) and `plan_memory.md`. The repair is derived here. No other program's source was read for this, nor notes on one. Comments in `evolve.rs` that name another program were there before.

## First runs, 1 January 2027, 13:10

One thread on the laptop. The criteria above are unchanged. Error of the news at t = 2.5M:

| | 0.02M | 0.01M | Ratio |
|---|---|---|---|
| W0, as today | 1.04·10⁻¹⁰ | 2.05·10⁻¹⁰ | 1.97 |
| W1, J not filtered | 1.04·10⁻¹⁰ | not run | |
| W2, x^i not filtered | 4.42·10⁻¹² | 4.49·10⁻¹² | 1.02 |
| W5, both filtered by removal | 4.31·10⁻¹² | 4.18·10⁻¹² | 0.97 |

The error of W5 at the first hypersurface is already 3.9·10⁻¹².

Round trip, change after 1000 times over the change after 125 times, spin 0 and spin 2:

| l_max | Replaced, as today | By removal |
|---|---|---|
| 16 | 8.00 and 8.01 | 1.39 and 1.64 |
| 24 | 8.03 and 8.02 | 1.21 and 1.19 |

- **R4: met** at both resolutions.
- **R1:** two of its three errors agree; 0.005M is not run.
- **R2:** its first half is met; 0.01 → 0.005M is not run.
- **R3:** not judged, since it is about 0.005M. The rule for saying that an operation adds the rounding is about 0.005M too. At 0.01M the error without the filter of x^i is 46 times smaller than today's.
- **Not run:** W3, W4, W6 and W7, and R5 to R10.
- J is zero in this solution, so W1 says nothing about J's filter. The round trip shows that it adds rounding in the same way.

## How R5, R8, R9 and R10 are measured

Written on 1 January 2027, before any of these runs. No criterion is changed.

- **R5** (`exact_wave.sh`, `judge_exact_wave.py`): "the present one" is today's filter in the same program on the same machine, at the same step of 0.01M. The judge of check 10 is called unchanged. On 24 December check 10 failed: at A = 0.01 its criterion 10c, that the error falls with l_max, was missed at a relative error of some 10⁻⁹. So R5 asks for more than today's filter gives.
- **R8** (`binary.sh`, `judge_binary.py`): the sphere at r = 30 of `binary_r1_cce_long.h5`, its modes up to 14, 12 radial points, steps of 0.2, from t = 80 to 200. "The inertial time within 1 %": the largest difference at a point of ů − u at u = 200, over the largest |ů − u| with today's filter. "The strain's (2,2) mode": the difference of h₂₂ on the slice u = 200, over |h₂₂| with today's filter.
- **R9**: the branch's start (91443e7d) and the branch are built with one added line that prints a hash of every number a step gives. The output of all the tests of the extraction and of the example must be the same.
- **R10**: the shortest of eight steps with each filter, taken in turns on one thread at l_max = 24 (test `cost_of_a_step`).

## All switches, 1 January 2027, 13:34

`switches.sh` at commit f2090d50, on a workstation of 32 threads. The tables are in `results/switches`. Where the laptop ran the same switch and step, the files are the same to the last byte. Error of the news at t = 2.5M:

| | 0.02M | 0.01M | 0.005M | Smaller than W0 at 0.005M |
|---|---|---|---|---|
| W0, as today | 1.04·10⁻¹⁰ | 2.05·10⁻¹⁰ | 4.07·10⁻¹⁰ | |
| W1, J not filtered | 1.04·10⁻¹⁰ | 2.05·10⁻¹⁰ | 4.07·10⁻¹⁰ | 1.0 times |
| W2, x^i not filtered | 4.42·10⁻¹² | 4.49·10⁻¹² | 4.38·10⁻¹² | 92.9 times |
| W3, neither filtered | 4.42·10⁻¹² | 4.49·10⁻¹² | 4.38·10⁻¹² | 92.9 times |
| W4, x^i by removal | 4.31·10⁻¹² | 4.18·10⁻¹² | 4.36·10⁻¹² | 93.4 times |
| W5, both by removal | 4.31·10⁻¹² | 4.18·10⁻¹² | 4.36·10⁻¹² | 93.4 times |
| W6, compensated sums | 1.04·10⁻¹⁰ | 2.05·10⁻¹⁰ | 4.07·10⁻¹⁰ | 1.0 times |
| W7, W5 and W6 | 4.38·10⁻¹² | 4.35·10⁻¹² | 4.35·10⁻¹² | 93.6 times |

- **The cause, by the rule above:** the filter of the angular coordinates x^i after each step. Without it the error is 93 times smaller at 0.005M.
- **R1: met. R2 and R3: met** for W5 (half the step gives 0.97 and 1.04 times the error). **R4: met**, as before.
- **The repair is W5.** Compensated sums (W6, W7) gain nothing, so they are taken out of the code again, and with them the other switches. What stays is the form of the filter: `replace` (W0) or `remove` (W5).
- **Predictions:** W2, W3 and W6 as predicted, W1 too, W4 and W5 within the range given.


## R5: the exact wave, 1 January 2027, 13:59

`exact_wave.sh` at commit e81e949d, on the workstation. The tables are in `results/exact-wave`. Largest error of the news over the run, by l_max:

| A | Filter | 8 | 10 | 12 | 14 | 16 |
|---|---|---|---|---|---|---|
| 0.01 | today's | 5.65·10⁻¹¹ | 2.99·10⁻¹¹ | 8.97·10⁻¹¹ | 8.48·10⁻¹¹ | 2.05·10⁻¹⁰ |
| 0.01 | the repair | 5.65·10⁻¹¹ | 3.76·10⁻¹² | 4.42·10⁻¹² | 6.38·10⁻¹² | 7.46·10⁻¹² |
| 0.1 | today's | 1.160·10⁻⁶ | 2.953·10⁻⁷ | 4.415·10⁻⁸ | 5.268·10⁻⁹ | 5.039·10⁻¹⁰ |
| 0.1 | the repair | 1.160·10⁻⁶ | 2.953·10⁻⁷ | 4.415·10⁻⁸ | 5.268·10⁻⁹ | 5.039·10⁻¹⁰ |

- **R5: met** in both parts. Check 10 passes by its old criteria with the repair, and no error is larger than today's (at most 1.000 times).
- With today's filter check 10 fails as on 24 December, on 10c at A = 0.01: the error does not fall with l_max, since it is rounding. This check is not replaced by the repaired one: it passes with the option.

## R6, R7 and R10, 1 January 2027, 14:30

One thread on the laptop, at commit e81e949d.

| | Today's filter | The repair | Limit | |
|---|---|---|---|---|
| R6, strain near u = 110 | 4.341851113870 | 4.341851113879 | finite, below 20 | met |
| R6, largest strain after u = 30 | the same number | the same number | within 1 % of today's | met, 2·10⁻¹² apart |
| R6, J above the filter at the end | 3.9·10⁻¹⁷ | 4.4·10⁻¹⁸ | 10⁻¹⁴ | met |
| R7, largest news from u = 20 | 3.92·10⁻¹⁰ | 3.99·10⁻¹⁰ | 10⁻⁶ | met |
| R7, change of h₂₀, h₄₀, h₆₀ | 1.3·10⁻¹¹, 2.5·10⁻¹⁰, 1.9·10⁻⁹ | 4.1·10⁻¹², 3.0·10⁻¹⁰, 1.6·10⁻⁹ | 10⁻⁶ | met |
| R10, shortest step at l_max = 24 | 1.645 s | 1.686 s | 1.05 times | met, 1.025 times |

- **R6, R7 and R10: met.** The prediction for R6 and R7 held. R10 was measured while other work ran on the laptop. The repair was expected to take less time than today's filter and takes no less.
- Without any filter of the state the case of R6 is no longer finite at u = 65.5, as the old test demands.
- **R9:** the test in the repository is passed: over six steps the default gives the bits of the old operation done by hand. The comparison with the branch's start over all tests of the extraction (`same_bits.sh`) is still to be run.

## R8, judged 1 January 2027, 14:32, on the 32-thread machine
**Met** for l_max 16, 20 and 24: every run is finite, and at u = 200 the inertial time and the strain's (2,2) mode differ from today's filter by at most 3.5·10⁻⁹ and 4.3·10⁻¹¹ of their size (1 % was allowed). R9 is started there when its processor is free.
