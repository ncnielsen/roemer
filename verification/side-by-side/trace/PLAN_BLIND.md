# The second proof, blind

24 December 2026. The first proof stays on record: 26 of 30 lines, not passed ([RESULTS.md](RESULTS.md)). Its wave was known while the tracer was finished, and its forecast of the time assumed a straight line. This one has other waves, another judge of the time, and draws that nobody sees before the answers.
Written and committed before the draws. The criteria are not moved.

## Order

1. `tracer.py` is frozen by the commit before this one. `blind.py` refuses to run with anything uncommitted here or in `solver/`.
2. `blind.py` draws from the operating system's random source and writes the draws to a file. It prints only the file's SHA-256.
3. It makes the pairs of runs, shuffled and numbered, takes the settings out of the headers, and asks the tracer about each pair: the two series, and two rates of one state. It writes the answers and prints their SHA-256.
4. Only then does it open the draws and judge. **One proof is run, once.** If the script itself breaks (not an answer), that is reported with the reason.

## The runs

Every pair has its own wave, drawn: length 0.5 to 3, amplitude 0.03 to 0.15 (both even in the logarithm), 30 to 60 points, with or without a shift at the start (the shifted gauge wave), over two periods, every step saved. 1+log lapse, Gamma driver with coefficient 3/4 and η = 1, κ₁ = 0.05, dissipation 0.03: all other than in the first proof.
Boxes: 29³, spacing 0.3 to 1, a pulse in the lapse of 0.005 to 0.03, 3 to 5 spacings wide, 48 steps, every second saved.

| | Pairs | Planted |
|---|---|---|
| none | 1 | nothing |
| noise | 1 | every value changed at the start by up to 3 × 10⁻¹⁵ of itself |
| a | 5 | dissipation times 1 + x, x from 0.1 to 1 |
| b1 | 9 | each of the nine terms times 1 + x, x from 10⁻⁴ to 10⁻², in the rates of one state at a drawn time |
| b2 | 5 | one of six terms (not dissipation, damping, advection) times 1 + x during the run, x from 10⁻⁷ to 10⁻⁵ |
| c | 2 | 10⁻⁷ to 10⁻⁵ added to the lapse's rate in the outer layers |
| d | 5 | one value changed once by 10⁻⁷ to 10⁻⁴ of its field's size |
| e | 3 | d from 10⁻⁵, together with a |

## Criteria

| | The tracer must say |
|---|---|
| none | the same in every bit |
| noise | a difference, nothing above 10⁻¹⁰, no place, no shape |
| **Part** (all pairs) | a, b1, b2, e: the right term, x within 1 %. c: the boundary. none, noise, d: the rates are the same |
| **Time** in a and b2 | for each level, within one saved step of the time at which another run, with a tenth of the plant, passes a tenth of the level; the same levels passed and not passed. Computed without the tracer's code |
| **Time** in c, d, e | c: the first saved one. d, e: the saved interval that holds the jump |
| **Place** | a, b2: spread over the grid, if any level is passed. c: the outer edge. d, e: the very point |
| **Shape** | a, b2, e: power of time, leading power 1 ± 0.25; **2 ± 0.25** for the derivatives of the shift where the shift is zero at the start, because that source itself grows like t. c: inward from the edge at 0.85 to 1.15 times the speed of light. d: a jump |
| **Field and size** in d, e | the right field; the size within 1 % |

**Passed if every pair meets every criterion that concerns it.** If not, the work stops there and the misses are reported.

## Seen already

- The script was tried once with the wave and the box of the first proof (`--trial`). That showed two things. The derivatives of the shift give t² there, which is right for a shift that starts from zero, so the criterion says so. And the speed of the front came out as 1.55 for a large plant: the tracer took it from fixed levels, and the first proof's 0.98 was partly the luck of the level. It now compares the courses of the layers, which does not depend on the size: 1.01 for both plants tried.
- The new waves were run without a plant at the corners of their ranges, only to see that they stay finite. The tracer has not seen them.
- One state of a new wave went through the self-test of `trace_state` (rates and next step equal to the last bit).

**Prediction.** Met for part, time, jump. Least certain: the leading power for the terms that are small at small amplitude, and the front in a coarse box.
