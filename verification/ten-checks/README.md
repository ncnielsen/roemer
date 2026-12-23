# Ten checks judged against marks fixed beforehand

Marks: [plan_marks.md](plan_marks.md), commit c13613f1 (23 December 2026), pushed before any result was opened. They are blind **on the judge's part only**: the
numbers of the code had been published before. Marks were not changed afterwards; what missed them is recorded as failed.

(Rows 1 to 8 are being computed; this file is completed group by group.)

## Row 9: constraint damping, generalised harmonic formulation — passed, except one part that cannot be measured

| case (γ₀ = κ, box of length 1, 100 points, no dissipation) | G05 | ours | error |
|---|---|---|---|
| κ = 20, ω = 2π, transverse, both roots | −2.220438, −17.779562 | −2.220438, −17.779562 | < 10⁻⁶ |
| κ = 20, ω = 2π, longitudinal (x) | the same (ρ = 0) | −2.220437, −17.779562 | < 10⁻⁶ |
| κ = 20, ω = 2π, time component | −1.012594, −38.987406 | −1.012542, −38.987168 | 5·10⁻⁵, 6·10⁻⁶ (relative) |
| κ = 2, ω = 2π, transverse and longitudinal | −1 ± 6.203097 i | −1.000000 ± 6.203097 i | < 10⁻⁶ |
| κ = 2, ω = 2π, time component | −2 ± 5.956376 i | −2.000059 ± 5.956388 i | 3·10⁻⁵ |
| κ = 2, ω = 0 | 0 and −κ; 0 and −2κ (time) | −2.000000; −4.000026 | 7·10⁻⁶; **the root 0 was not seen** |

Mark 1 % on every rate: **passed** (largest relative error 1.3·10⁻⁴, the driven root of C_t). The mark on the constant mode ("|Re s| ≤ 0.01 κ") **could not be judged**: the undamped root belongs to a homogeneous violation of the
Einstein constraints, and these contain only spatial derivatives at linear order, so homogeneous data cannot have one; the constraint C_a = H_a that can be set decays with the other root. This part is "no mark possible", an oversight of the plan.
A naming slip of the plan: it calls "time and longitudinal" the pair −κ ± √(κ² − ω²); in G05 eq. (19) with ρ = 0 only the time component has it, the longitudinal one shares the transverse pair, as measured.
Command: `cargo run --release -p numerical-relativity --example ten_checks_gh_damping` (seconds; results/gh_damping.csv). The existing test
`constraint_damping_rates_of_gundlach_et_al` covers only the slow roots for κ = 20.

## Row 10: boson and Proca stars — failed (the printed digits are missed by two of five stars)

| star | quantity | paper | ours | difference in units of the last digit | mark ≤ 0.5 (≤ 1.5: undecided) |
|---|---|---|---|---|---|
| mini, A = 0.0124 | M | 0.395 | 0.395020 | 0.02 | pass |
| | ω | 0.971 | 0.970734 | 0.27 | pass |
| S-170 | M | 0.7134 (E23; H21: 0.713) | 0.713056 | **3.4** | **FAIL** |
| | ω | 0.4392 | 0.439161 | 0.39 | pass |
| PS1, ω = 0.95 | M | 0.849 | 0.849225 | 0.23 | pass |
| | Q | 0.864 | 0.862250 | **1.75** | **FAIL** |
| PS2, ω = 0.90 | M | 1.036 | 1.035375 | 0.63 | undecided |
| | Q | 1.063 | 1.062473 | 0.53 | undecided |
| PS3, ω = 0.85 | M | 1.039 | 1.038579 | 0.42 | pass |
| | Q | 1.065 | 1.065213 | 0.21 | pass |

Relative size of the two failures: 0.05 % and 0.20 %. Half the radial step and twice the outer radius change no printed digit of ours. Not deciding: E23's S-160 (0.5368, 0.5375; ours 0.536569, 0.537495), S-147 (0.3606, 0.6784; ours 0.360833, 0.678010), S-100
(0.2701, 0.8506; ours 0.269924, 0.850586): masses off by 2.3, 2.3 and 1.8 units, ω by 0.05, 3.9 and 0.1. r₉₉ and compactness agree with H21/E23 to the digit (3.972; 0.2217).

**After the verdict: which side is off?** `scripts/independent_stars.py` solves the papers' own equations a second time, without any code of the solver, the boson stars in areal and the Proca stars in
isotropic radius (S17 eqs. A1–A9). It agrees with our values to 1–2·10⁻⁶ for all eight stars, at two step sizes, and gives S17's central potentials √(4π)Φ_c = 0.0214, 0.0779, 0.2121 to every printed digit. So the
papers' masses and charges are less accurate than their digits suggest, by up to 0.2 %; our solution is not at fault as far as this check can tell. The verdict stays "failed": the mark was half a printed digit. (H21 eq. 25 prints the pressure term without the factor 1/(1 − 2m/r); solved as printed it gives M = 1.052 for S-170, so it is a misprint.)
A fair claim for the website: "agrees with the published values within 0.2 %, and with a second, independent solution to 2·10⁻⁶".
Command: `cargo run --release -p numerical-relativity --example ten_checks_stars` (3 minutes; results/stars.csv), `python3 scripts/independent_stars.py`.
