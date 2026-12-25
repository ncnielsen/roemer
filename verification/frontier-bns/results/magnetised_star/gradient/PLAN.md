# The new outer edge of the magnetic field, on a card and in a binary

Written and committed on 25 December 2026, before any run below had gone beyond its first two units of time.

**Why.** With `a_outer = "extrapolate"`, the default, waves of the gauge that reach the outer edge leave a magnetic field there that grows without a message. `"gradient"` keeps the field outside the blind star at rounding
(`PLAN_blind.md`, amendment 1, on `verify/blind-magnetised-star-0.15`). That was on the processor, one level, one star. Before it can take the place of today's edge (`rule_choosing_methods.md`, point 7) it has to run on a card, on refined levels and in a binary, and its drawbacks have to be known.

**Program:** the release candidate of 0.15 (71238d3d7af9, the one of the blind star), a single RTX 4090. Files in `runs/`, judge `tools/judge_gradient.py`. Each pair differs in `a_outer` alone.

## Runs

| | what | edge at | to t | time, estimated |
|---|---|---|---|---|
| star_one | the blind star of 1.755 M☉, one level, h = 0.25, fixed spacetime: the processor's run again | 8.5, 1.3 star radii | 560 | under half an hour each |
| star_two | the same star on two levels, 0.5 and 0.25 | 14, 2.2 star radii | 560 | under half an hour each |
| binary | the frontier study's binary at 369 m, spacetime evolving, without neutrinos and without its three coarsest levels | **128** instead of 1024 | 1600, before the finest boxes merge | about 2.5 h each |

The binary's edge is brought near on purpose: at 1024 the waves of the gauge arrive late and the false field is minute (`../BINARY_EDGE.md`), so the two edges could hardly be told apart. Here light crosses to the edge twelve times. No number of this binary is compared with the paper.

## Criteria

**Card** (all needed)
1. Both `gradient` runs reach t = 560.
2. Energy outside the star below 10⁻⁶ of E_mag(0) at every output, on one level and on two.
3. The card's E_mag on one level equals the processor's (`processor_h0.25.csv`) to 10⁻⁶ at every output.

If `extrapolate` stays below 10⁻⁶ too, that pair does not show the fault and says nothing about its cure; this is then said beside the result.

**Binary** (all needed)
1. Both runs reach t = 1600.
2. At no output does `gradient` have more energy beyond |x| = 96 than `extrapolate`, or than 10⁻¹² of E_mag(0) if that is more.
3. The new edge changes nothing inside: E_mag within 10⁻⁴, B_max 10⁻³, rest mass 10⁻⁶ and largest density 10⁻⁴ between the two runs, at every output until `extrapolate` has more than 10⁻⁶ at the edge.

The energy is ½ Σ b² √γ h³ from the stored volumes (W taken as 1), every 20 for the stars and every 80 for the binary.

## Predictions

- One level: `extrapolate` about 1.5·10⁻² at t = 560, as on the processor; `gradient` below 10⁻¹³. Card and processor within 10⁻⁸.
- Two levels: `extrapolate` grows, but later and less; `gradient` below 10⁻¹².
- Binary: `extrapolate` leaves a field beyond 96, far below 10⁻⁶; `gradient` at least a thousand times less. Inside the two agree to 10⁻⁶.

## Known already

The processor's runs of the blind star with both edges. Of the files here, only a trial of two units of time on the processor (all four stars; the binary for one unit), to test the files and the judge: no field had reached an edge.

## Stopping rules

Each run once; none is repeated with other settings. A run ended from outside goes on from its checkpoint. A run that stops with an error or a value that is not finite fails its part. No criterion is moved. If one is missed, the cause is looked for before the edge is proposed as the default.

A pass does not cover: matter flowing out through the edge, a merger, several cards, neutrinos.
