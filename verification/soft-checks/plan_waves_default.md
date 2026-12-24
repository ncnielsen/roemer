# Proposal for 0.16: the default way of `roemer waves` to infinity

24 December 2026. Written, with its marks, before `tools/waves_formula/default_choice.py` was run. Nothing in the program is changed by this; a default is the Author's decision.

## Why
`roemer waves` without options writes the waveform extrapolated by a polynomial of **order 2** in 1/R. For the R1 binary (spheres at 30, 40, 50, one sample per M) that gives a mismatch of 9.5·10⁻³ with the catalogue, against 7.8·10⁻⁴ at order 1, the order of
soft check 2. I first proposed order 1 for everyone. **That does not follow from R1, and what is already known speaks against it**: on waves with a known answer order 1 from the same spheres gives the energy 5.7 % and the angular momentum 10 % too large,
order 2 −3.4 and −2.5 % ([plan_waves_formula.md](plan_waves_formula.md)). Order 1 has the better shape there, order 2 the better energy.

## The ways compared
1. **Order 2**: today.
2. **Order 1**, always.
3. **The rule**: order 2 if the outermost radius is at least twice the innermost *and* the leading mode has at least 20 samples per period at its peak; otherwise order 1. These are the two limits for which the program prints a note since 23 December (the first after
   Boyle & Mroué 2009, arXiv:0905.3177). The rule reads radii and samples, never the result. R1 was known when the 20 was chosen.
4. **The formula**: `--method formula`, one sphere, the outermost, order 2 (Nakano et al. 2015, arXiv:1503.00718). It exists since 0.15 and needs no choice of order.

## The measurement
Waves exact at finite radius on Schwarzschild with a known value at infinity: three signals (the R1 binary's spectrum; the invented inspiral and flat signals of the test `formula_against_a_known_answer`), six sets of spheres between 30 and 200, a sample every 1, 1/2
and 1/4, each clean and with a coarse outer grid's damping: 108 cases. Measured: mismatch of (2,2) with the truth from 150 before to 26 after the peak; errors of energy and angular momentum over all modes to l = 4. No simulation and no catalogue is used to judge.

**Mark.** A way may become the default if in none of the 324 comparisons it is worse than today's by more than a factor 1.5, and in some it is better by that factor. Errors below 10⁻⁴ (mismatch) and 0.5 % (E, J) count as equal to these.
If several may, the one with the smallest largest error. If none may, the default stays and the note is made plainer. The signals are not changed afterwards.

**Known before.** The R1 signal with spheres 30, 40, 50 and samples every 1 and 1/3, and wider sets, for E and J; no mismatch, and not the invented signals with wider spheres.
**Predictions.** Order 1 may not (E and J). The rule may not either, for the same reason at near spheres. The formula may, if it does: its risk is the flat signal at 50, with much of l = 3 and 4 at low frequency (known: 0.24 and 0.56 %), and the damped outermost sphere, on which alone it stands.

## What it cannot show
A spinning remnant (0.69 for R1; the formula here is for no spin), sources off the centre, gauge effects, l above 4. For R1 itself the formula gives 4.7·10⁻⁴ against the catalogue; seen beforehand, so it supports nothing here.

## Result (24 December 2026; no mark moved, one run; [results/waves_formula/default_choice.txt](results/waves_formula/default_choice.txt))

| Way | better than today by 1.5 | worse by 1.5 | largest errors: mismatch, E, J | may become the default |
|---|---|---|---|---|
| order 2 (today) | | | 8.4·10⁻⁴, 4.6 %, 3.4 % | |
| order 1 | 20 of 324 | **196** | 3.8·10⁻⁴, 14 %, 21 % | **no** |
| the rule | 10 | **92** | 3.8·10⁻⁴, 14 %, 21 % | **no** |
| **the formula** | **99** | **0** | 6.4·10⁻⁶, 0.37 %, 0.57 % | **yes** |

As predicted for all three. **My first proposal, order 1, is withdrawn**: it would have made energies and angular momenta worse in most cases. The rule fails with it, because it falls back on order 1.

**With what caution.** The signals are waves of Schwarzschild perturbation theory, from which the formula is derived: its home ground. And the disturbances tried are milder than the real ones: order 2 misses by at most 8.4·10⁻⁴ here, by 9.5·10⁻³ on R1. So the size of the
formula's errors is not to be promised for real runs, only that no case was found in which it is the worse choice. On the real binary, seen before the marks: mismatch with the catalogue 7.2, 5.5 and 4.7·10⁻⁴ at M/32, M/38 and M/48 (order 1: 31, 16, 7.8; order 2: 1000, 255, 95).

## Proposed for 0.16
1. `--method formula` becomes the default of `roemer waves --out`, and the printed summary puts the formula's outermost sphere first. `--method polynomial --order N` stays, with its notes; when it is asked for without `--order`, 2 stays the default.
2. `nr.waves` in Python follows the same way, so that both give the same numbers without options.
3. The note that the spheres disagree (above 2 %) stays the reader's warning, since one sphere alone stands behind the number.
4. Nothing is judged again by this: soft check 2 keeps its order 1, the regression values name their order.

It changes what a command without options writes, so it belongs in the changelog under "changed", and is the Author's decision. About an hour's work with its tests. Not started.
