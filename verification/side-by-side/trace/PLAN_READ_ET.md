# The tracer on another code: known against planted

24 December 2026, after the blind proof was passed. Data: [TRACE_DATA.md](https://github.com/ncnielsen/roemer/blob/verify/side-by-side-0.16/verification/side-by-side/gauge-wave/TRACE_DATA.md): two runs of the Einstein Toolkit from the same start, dissipation 0.02 in `known`, another value in `planted`. The value is hidden and was not looked for. **That it is the dissipation was told beforehand;** only the value is blind. Written and committed before the tracer has read `planted`.

## What is run, once

    read_einstein_toolkit.py known/out KNOWN --dissipation 0.02
    read_einstein_toolkit.py planted/out PLANTED
    tracer.py states KNOWN PLANTED
    step_terms.py trace_state KNOWN PLANTED k FOLDER; tracer.py rates FOLDER FOLDER/other.state      k = 1, 2, 5, 10, 20

That code writes states, no rates. So Roemer (BSSN, the same gauge, no damping) runs k steps from the common start, with a little more of each term in turn, and the tracer finds the term whose effect is the difference. χ is left out of this: there φ is evolved and its dissipation acts on φ.

## Criteria

| | |
|---|---|
| **From which step** | equal to the last bit at the start, different at step 1 |
| **Which part** | dissipation, for every k, with at most 10 % left over |
| **The value** | from k = 1: 0.02 (1 + x). It must agree with the hidden value to 5 % of the distance between that and 0.02. The five k must agree with each other to 2 % of x |
| **Shape** | power of time, leading power 1 ± 0.25 |

If the tracer says "not decided", that is the answer. The answer is committed before anyone compares it.

**Assumed, not known:** that dissipation 0.02 means the same in both codes: ε/(64 Δx) times the sixth difference, on every evolved field. If it does not, the value is wrong by that factor, and step 3 (Roemer against `known`) would show it.

## Seen already

- `known` was read by the reader: 21 states of 100 points.
- The method on Roemer alone from the same start (Z4c with damping as the "other code", BSSN for the terms), x = 0.01, 0.1 and 1: the right term each time, x to 0.2 %, 0.02 % and 10⁻⁶; left over 5 %, 0.5 % and below 0.01 %. What is left is rounding.
