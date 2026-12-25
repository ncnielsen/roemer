# The binary r1: does the measured metric explain the new radiated energy?

25 December 2026. **Not blind:** the new values were known before this was written. The way of computing and the criterion below were written and committed before anything was computed.

**In short, for the Author.** Since 0.15 the wave signal Ψ₄ is measured with angular vectors of length one in the grid's own metric. For r1 the radiated energy and angular momentum fell by 1.7 and 1.8 %; the simple prediction, one hole at rest, had said about +0.6 and 0 %. Here the metric that the old run itself recorded is used in place of the simple one.

| | 0.14.0 | 0.15 | change | predicted from (1 + M/2r)⁴ |
|---|---|---|---|---|
| E_rad | 0.034142 | 0.033572 | −0.000570 (−1.67 %) | 0.034341 |
| J_z,rad | 0.245929 | 0.241387 | −0.004542 (−1.85 %) | 0.24590 |

Both are extrapolated from r = 30, 40, 50 with a straight line in 1/R, M = 1.01, t ≤ 250 (`../reference.toml`, case r1).

## The data

The old run's file (0.14.0). It holds the modes of Ψ₄ with l ≤ 4 at r = 30, 40 and 50, every 1.0, and the metric γ_ij with its harmonics to l = 16 at **r = 30 and r = 50**, every 0.5. Missing: the metric at r = 40; the modes of Ψ₄ above l = 4; the tensors E_ij and B_ij themselves.

## The weight

Ψ₄ = X_ij m̄^i m̄^j with X = E − iB. The old m̄ = (θ̂ − iφ̂)/√2 has the flat vectors. The new one has (`solver/src/analysis/psi4.rs`, `angular_vectors`)

    θ' = a θ̂ + b φ̂ + (a part along r),   φ' = e φ̂,
    a = √γ^θθ,   b = γ^φθ/√γ^θθ,   e = 1/√γ_φφ      (components along the flat unit vectors)

so m̄' = p m̄ + q m + (a part along r), with p = (a + e + ib)/2 and q = (a − e − ib)/2. The new Ψ₄ is

    Ψ₄' = p² Ψ₄   at each point of the sphere and each time.

What is left out: q times what X has besides Ψ₄ (q is of the size of the wave's strain on the sphere), and the part along r, times X_rθ and X_rφ. The file does not have them.

1. On 24 × 48 points of each sphere (Gauss nodes in cos θ) the old Ψ₄ is put together from its modes, and γ_ij from its harmonics at the same time (a straight line between samples 0.5 apart).
2. It is multiplied by p² there and taken apart into modes l ≤ 4 again, so modes may mix. This happens before any integral in time: the weight belongs inside them (the lesson of [../headon_energy](../headon_energy/README.md)).
3. **r = 40:** r (p² − 1) is taken on a straight line in 1/r between r = 30 and r = 50, at every direction, at equal retarded time t − r\* (r\* with M = 1.01 as in the analysis). Before the first and after the last sample the end value is kept.
4. The new modes go into a copy of the file, marked as having vectors of unit length, cut at t = 250, and through the solver's own `roemer waves --mass 1.01 --order 1`.

## First: is the calculation right?

| Check | Passed if |
|---|---|
| Modes taken apart and put together with p = 1, through `roemer waves` | the old values, 0.034142125 and 0.245929362, to 1e-5 of themselves |
| The metric of one hole, (1 + M/2r)⁴ δ_ij, in place of the measured one at r = 30 and 50 | the solver's own correction of the untouched old file, to 1e-3: the step at r = 40 is then tested too |
| p² against the solver's formula for m̄' on 200 random metrics, for a tensor X that has only the part Ψ₄ | to 1e-12 |

If one of them fails, the next part is not done.

## The criterion

**Explained** if both E_rad and J_z,rad come

1. within **1 %** of the new values, and
2. nearer to the new value than half of the change: 0.000285 for E_rad, 0.002271 for J_z,rad. (That is the stricter of the two.)

One calculation, by the way above. If only one of the two values passes, that is said and it is not "explained".

**Shown beside it, not judged:**
- r = 40 at equal time in place of equal retarded time;
- only the mean of p² over each sphere, without mixing of modes;
- the part of the holes' own field that the flat vectors picked up: X ⊃ (M/R³) γ_ij on the sphere, taken out of the old Ψ₄ first (it is zero with the new vectors);
- the areal radius of the spheres from the measured metric, against r (1 + M/2r)², which the analysis uses.

---

# The result: **explained**

25 December 2026, computed once after the commit of all the above (3849b44a). All three checks passed ([checks.txt](checks.txt)); every number is in [judgement.txt](judgement.txt).

| | 0.14.0 | with the measured metric | 0.15 | apart | |
|---|---|---|---|---|---|
| E_rad | 0.034142 | **0.033535** | 0.033572 | −0.11 % | passed |
| J_z,rad | 0.245929 | **0.241012** | 0.241387 | −0.16 % | passed |

**In short, for the Author.** The change comes from the new vectors, and the new vectors do what they should. The simple prediction missed because the grid around two moving holes is not the grid of one hole at rest: at r = 30 the angular metric falls from 1.068 to 1.054 during the run, where the formula says 1.069 throughout. The extrapolation from r = 30, 40, 50 to infinity makes such small differences several times larger.

**Not judged, for information**

| | E_rad, apart from 0.15 | J_z,rad |
|---|---|---|
| r = 40 at equal time | −0.06 % | −0.12 % |
| only the mean over each sphere | −0.12 % | −0.16 % |
| the holes' own field taken out of the old Ψ₄ first | −0.01 % | −0.00 % |

The last line explains the 0.1 % that was left: with flat vectors a little of the holes' own field was counted as wave, and with the new ones it is not.

**What the file lacks.** The metric at r = 40 (interpolated), the modes of Ψ₄ above l = 4, and E_ij and B_ij themselves. None of it matters at the level of 0.2 %.

**What this does not show.** It is not blind. It tests the change from the old vectors to the new, not the value itself.

## Two doubts beside the question

1. **The areal radius.** `roemer waves` multiplies Ψ₄ by R = r (1 + M/2r)², again one hole at rest. The measured R is smaller: at t = 200 by 0.61 % at r = 30 and 0.14 % at r = 50. With the measured R in that place, E_rad is 0.033939 and J_z,rad 0.243457: 1.2 and 1.0 % above the same calculation without it. So the recorded values follow the documented formula, but they carry an error of about 1 % from it. (The retarded time and the 1/R of the fit were left as they are.)
2. **Old files.** For outputs without the new vectors `roemer waves` divides by (1 + M/2r)⁴. For this run that gives 0.034341 and 0.24590, 2.3 and 1.9 % above what 0.15 measures.

**Again:** `python3 reweight.py check|judge OLD.h5 ROEMER WORK`, under a minute; it needs numpy and h5py.
