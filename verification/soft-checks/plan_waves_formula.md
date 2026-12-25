# Plan: Ψ₄ with vectors of unit length, and waves at infinity from one sphere (soft check 8)

Written 23 December 2026, before any change to the code. The failed first judgement of check 8 stays on record.

## What was found (results known)
Three factors separate the recorded Ψ₄ (times the areal radius R) from its value at infinity. An exact wave on Schwarzschild shows them to five digits
(`psi4_at_finite_radius_against_infinity`):
1. **V = (1 + M/2r)⁴**: the code's angular vectors have unit length in the flat metric, not in the grid's. An error of ours, mended in part 2;
2. **T = 1/(1 − 2M/R)**: the grid's observers do not use Kinnersley's tetrad. Every code has this at finite radius;
3. **N**: the near zone, in powers of 1/(ωR).

V is **not** why check 8 failed: the fit in 1/R removes most of it. On synthetic waves with a known answer (the spectrum of the R1 binary, exact at finite radius on
Schwarzschild; `tools/waves_formula/synthetic.py`) the error in % of energy / angular momentum is:

| spheres 30, 40, 50 | sampled every 1 | every 1/3 |
|---|---|---|
| polynomial in 1/R, order 1 | +5.7 / +10.2 | +5.7 / +10.2 |
| the same, V removed | not computed | +6.1 / +10.2 |
| polynomial, order 2 | −3.4 / −2.5 | −0.5 / −0.7 |
| polynomial, order 2, with a damping like the coarsest grid's (0.5 % of the energy at r = 50, 0.2 % at 40) | not computed | −2.5 / −1.9 |
| formula below, order 2, at r = 50 (r = 30) | +0.1 / +0.1 (+0.3 / +0.4) | the same |

Order 1 fails because the near zone's 1/R² terms are left out; order 2 because it multiplies small errors (the weights of the three spheres are about 5, −17 and 13).

## Part 1: the published formula as an option of `roemer waves`
Nakano et al. 2015 (arXiv:1503.00718, the "improved" formula, without spin) corrects T and N from a single sphere:
R ψ(∞) = (1 − 2M/R) [ Rψ − (l−1)(l+2)/(2R) ∫Rψ dt + (l−1)(l+2)(l²+l−4)/(8R²) ∬Rψ dt dt ]. "Order 1" leaves out the last term.

- `roemer waves` prints energy and angular momentum by the formula at orders 1 and 2 for every sphere, beside the polynomial. `--method formula` makes `--out` write the
  outermost sphere's modes at infinity by the formula at order 2; the default stays the polynomial.
- Notes when: the spheres' formula energies differ by more than 2 %; the outermost radius is less than twice the innermost (for the polynomial; the rule of
  thumb of Boyle & Mroué 2009, arXiv:0905.3177); a polynomial of order 2 or more has fewer than 20 samples per period at the (2,2) peak; the record ends with the (2,2) mode
  above 5 % of its peak. The initial burst is counted, as before.

| | Mark |
|---|---|
| F1 synthetic wave on Schwarzschild (M = 1.01, l = 2 to 4, samples every 1), formula of order 2 at r = 30, 40, 50 | energy and angular momentum within 0.5 % at every sphere |
| F2 the same wave, polynomial of order 1 | its energy is more than 4 % too large (the test sees the fault that made check 8 fail) |
| F3 every note | appears in its case and not in a clean one |
| **8a, 8b, second judgement**: `roemer waves binary_r1f.h5 --mass 1.01`, formula, outermost sphere (r = 50), orders 1 and 2, whole record | the old marks unchanged: energy 0.03436 to 0.03576, angular momentum 0.2257 to 0.2383, **all four numbers** |

**The second judgement is not blind.** Already computed with a Python version of the method:

| M/48 | E, order 1 | E, order 2 | J, order 1 | J, order 2 |
|---|---|---|---|---|
| r = 30 | 0.03520 | 0.03429 | 0.2390 | 0.2292 |
| r = 40 | 0.03486 | 0.03428 | 0.2360 | 0.2298 |
| r = 50 | 0.03491 | 0.03449 | 0.2366 | 0.2321 |

(That version kept the term −3M/(2R²) ∫Rψ dt of the paper's second-order formula, which the improved formula leaves out.) So r = 50 is expected to pass; **r = 30 and 40 would
miss 8a at order 2 by 0.2 %, and r = 30 would miss 8b at order 1**. The outermost sphere is chosen because the formula's error falls with R, but with these numbers in view. At M/32
the energy at r = 50 is 0.0335, outside. The blind test is the next binary run, with six spheres (30 to 70) and a sample at every coarse step.

## Part 2: vectors orthonormal in the grid's metric
**Procedure**, as Brügmann et al. 2008 (Phys. Rev. D 77, 024027, arXiv:gr-qc/0610128, their triad u, v, w): Gram–Schmidt with the physical metric γ at the node. u = φ̂ = (−y, x, 0) keeps its
direction and is normalised; v = (x, y, z) has its part along u taken off and is normalised; w^i = γ^{ia} ε_abc u^a v^b, normalised, is θ̂. Ψ₄ = (E − iB)_ij m̄^i m̄^j with
m̄ = (w − iu)/√2. γ at a node is interpolated as E and B are. The projection is one function for the processor and the card.

**Attribute** `psi4_vectors` in every output with Ψ₄: "orthonormal". An output without it has the flat vectors. `roemer waves` divides those by (1 + M/2r)⁴, so that both kinds mean
the same, and says which it read.

| | Mark |
|---|---|
| V1 the Schwarzschild test | r Ψ₄ over its value at infinity is T·N within 2·10⁻⁴ at r = 30, 50 and 100, at ω = 0.2 and 0.55 |
| V2 flat space | with γ = δ the projection equals the old one within 10⁻¹⁴; the flat-space tests pass with their marks unchanged |
| V3 any metric | for metrics far from flat the vectors are orthonormal within 10⁻¹³ and right-handed |
| V4 processor and card | 0 values differ, on the emulator (a real card later) |
| V5 old and new outputs | the wave of V1 read with the old vectors and divided by V equals the new reading within 2·10⁻⁴; `roemer waves` names what it read |
| V6 golden values | only cases with Ψ₄ change: `bl_single`. The list with old, new and predicted values is reported; **no new reference is recorded here** |

## Results (23 December 2026; no mark was moved)
| Mark | Result |
|---|---|
| F1 | **met for the R1 binary's modes** (its record as the signal, the spectrum of the table above): order 2 is −0.05 / −0.16 % at r = 30, −0.02 / −0.08 % at 40, −0.01 / −0.10 % at 50. **Missed by two invented signals** tried first, which carry far more of l = 3 and 4 at low ω: an inspiral's spectrum +1.45 / +1.80 % at r = 30 (≤ 0.07 % at 40 and 50); a flat one from ω = 0.1 +1.57 / +3.16 %, +0.50 / +1.20 %, +0.24 / +0.56 %. The mark did not name the signal; that was its fault. The formula's limits by l and ωR are in `results/waves_formula/limits.txt`: at r = 50 its energy error is below 1 % for l = 2 at ω ≥ 0.08, for l = 3 at ω ≥ 0.2, for l = 4 at ω ≥ 0.5 |
| F2 | met: +6.2 % (R1), +6.5 %, +14.3 % |
| F3 | met |
| 8a, 8b, second judgement | **met**, all four at r = 50: E 0.03490, 0.03447; J 0.2366, 0.2318. As expected r = 40 misses E at order 2 (0.03424), and r = 30 misses that (0.03419) and J at order 1 (0.2390). Read from a file of an older version, corrected by formula: the wave is about 0.3 % too small at r = 50 ([README](README.md)); no number leaves its range |
| V1 | met at r = 30, 50 and 100 for both ω |
| V2 | met |
| V3 | met, 2000 random metrics |
| V4 | met on the emulator, 0 values differ: the card with both integrators, RAM expansion, and the linear code with both. **Not run on a real card** |
| V5 | met |
| V6 | changed: `bl_single`; the other cases of the processor's corpus are unchanged. Recorded after the coordinator's decision (23 December 2026) |

The values that change (old → new; from the formula). For the golden cases the column "Predicted" was computed after the new values were seen; for the regression quantities before any run:

| Value | Old | New | Predicted |
|---|---|---|---|
| `bl_single` waves, r = 3, first non-zero mode | −3.4878e-5 | −1.8823e-5 | × (1 + 1/6)⁻⁴ = −1.8826e-5 |
| `bl_single` psi4 (2,2), r = 3.5 | 1.05013e-5 | 6.1516e-6 | × (1 + 1/7)⁻⁴ = 6.156e-6 |
| `bl_single` psi4 E_rad | 3.02647e-11 | 1.03771e-11 | 1.040e-11 |
| regression `r1` E_rad | 0.0341421 | not run | 0.0343406 (+0.58 %) |
| regression `r1` J_z_rad | 0.2459294 | not run | 0.2458999 (−0.012 %) |
| regression `r1` psi4_22_peak_r40 | 213.606560 | not run | unchanged but for the last digits |
| regression `headon` E_rad_r10 | 1.594125e-4 | not run | 1.0790e-4 (× (1 + 1/20)⁻⁸) |

A run resumed from a checkpoint with flat vectors keeps its old rows; the attribute then reads "orthonormal from t = …" and `roemer waves` corrects the old rows only. Energy already summed inside such
a checkpoint (the `psi4` observer's E_rad) is not corrected. A black-hole run resumed from a checkpoint of 0.14 (`psi4_flat_vectors.ckpt`)
is marked "orthonormal from t = 0.4", its rows from there on equal the straight run's to the last bit, and its earlier rows are corrected by `roemer waves`.

The regression references stay the old ones. The predictions and their tolerances stand beside them in `benchmarks/regression/reference.toml` (`expected_0_15`): the first run of 0.15 on the RTX 4090 decides.
