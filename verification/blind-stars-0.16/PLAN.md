# Blind checks of the repaired boson and Proca stars

Written on 26 December 2026, before the solvers were run for any star below. The commit of this file, of the program and of the judge comes before the first run; `results/README.md` names it.

Three checks of 0.15 failed (`../blind-checks-0.15`): solitonic boson stars with a very thin wall, mini and massive boson stars, ultra-compact Proca stars. The solvers have been repaired since, with the published numbers of
those checks known. So they cannot be judged by them again. These are other published tables. None of the papers was named in this repository, its history or the website's data before (searched for their arXiv numbers).
The old checks stay failed, whatever comes out here.

## The tables

Every star of a table that the solver is made for is taken, and every number printed for it that describes the star itself. No star and no number is left out because of a result. Read in the papers' own sources (arXiv), not in summaries.

| | Paper, table | Stars | Printed numbers | Digits |
|---|---|---|---|---|
| A1 | arXiv:2602.16916 (v2), table of "maximum-mass and maximum-compactness configurations" | solitonic, σ = 0.02 to 0.09, two each: 16 | φ₀, ω, M, R₉₉, Q | six (φ₀ three decimals) |
| A2 | arXiv:2201.06113, table of isolated stars (four of the five also in arXiv:1710.09432) | solitonic, σ₀ = 0.05: 5 | φ_c, ω, M, N, R_M, R_N | four or five |
| A3 | arXiv:2303.17296, table of configurations | solitonic, α = 0.08: SBS1 to SBS3 | φ_c, ω, M, R | four to six |
| B1 | the same table | massive, Λ = 400: ΛBS1 to ΛBS3 | φ_c, ω, M, R | four to six |
| B2 | arXiv:2506.06442, table of solutions | without nodes: I, II (massive, Λ = 20 and 125), VII (mini) | ω (input), M, r₉₉ | three and five |
| C1 | arXiv:2006.11083, first table | Proca stars 1 to 28 | ω, M, R | five decimals |
| C2 | arXiv:2109.12345, Table 1, γ = 0 | one Proca star with a light ring | a₀(0) (input), ω, radius of the inner light ring | four, two |

Left out, for reasons that do not depend on our results:

- 2506.06442, solutions III to VI, VIII, IX: they have nodes; the solver is made for the ground state.
- Compactness (all tables): a quotient of two numbers used here. It agrees with them in every row of A1 to C1 (checked from the printed numbers), so no row contradicts itself.
- Moments of inertia and tidal numbers: the solver does not give them.
- Tables with three digits only (arXiv:2204.12949, 2111.03870, 2609.30021, 2504.17775): they test nothing at the accuracy at which the old checks failed.

## Conventions and conversion

The solver: G = μ = 1, L = R/16π − ½ ∂φ*∂φ − ½ V, V = |φ|², |φ|² + ½ λ |φ|⁴ or |φ|² (1 − 2|φ|²/σ₀²)²; frequency with lapse 1 at infinity; radii are areal.

- **A1, A2.** L = R/16π − ∂Φ*∂Φ − V, V = μ²|Φ|² (1 − 2|Φ|²/σ²)². So φ = √2 Φ and **our σ₀ = √2 σ**. Printed: φ̃₀ = √2 Φ₀/σ = φ/σ; with Λ = √(8π) σ, M̃ = Λ M, R̃ = Λ R, Q̃ = Λ² Q. The frequency is ω/μ in A1 and ω/Λ in A2.
  The charge 8πω ∫ r² e^{(u−ν)/2} Φ² dr is ours. R_N holds 99 % of the charge, R₉₉ and R_M 99 % of the mass.
  - The heading of A1's table says φ₀/(σ/2), its text φ₀ √2/σ. The text is right: the stars lie near the vacuum of the potential, which is at Φ = σ/√2.
  - A1 prints six significant digits and drops zeros at the end (4.9078 stands among 4.49225 and 3.22218); such a number has its unit in the sixth digit. φ̃₀ has three decimals.
  - A2 prints ω with ten digits (the paper of 2017: compact stars need a very fine tuning of it); it is held to six decimals, like the frequencies of 1307.4812 in the old check. Its paper of 2017 heads φ_c/σ₀ where that of 2022 has φ_c/(σ₀/√2); the second is right, for the same reason as in A1.
- **A3, B1.** Our action. V = |Φ|² + Λ|Φ|⁴, so **λ = 2Λ = 800**; V = |Φ|² (1 + |Φ|²/α²)² as printed, but with "degenerate vacuum configurations" in the text, which only a minus sign gives: **σ₀ = √2 α**. R holds **98 %** of the mass.
- **B2.** Our action with V = |Φ|² + ½ λ|Φ|⁴, Λ = λ/4π, so **λ = 4πΛ**. r₉₉ is the *isotropic* radius of the sphere that holds 99 % of the mass (the paper's C₉₉ = 0.99 M/R₉₉ with the areal R₉₉ fits this reading and no other).
  ω is the input and exact (unit 10⁻⁶).
- **C1.** The solver's action and gauge, μ = 1; R is the areal radius with 99 % of the mass.
- **C2.** κ = 8πG = 0.1 (given with the paper's figure 1, assumed for the table), so a₀ = √(8π/κ) times ours; a₀(0) with σ(∞) = 1. a₀(0) = 5 is the input and exact (10⁻⁶). The radius is that of the first minimum of σ²N/r² from the centre.

## Which of our stars is compared

As in the check of 0.15: all printed numbers are rounded, so none is singled out as the input (but the exact ones of B2 and C2). Of the family of stars with one parameter, that one is taken whose largest difference over all printed
numbers of its row, in units of their last digits, is smallest. The search (`solver/examples/blind_stars_2.rs`): 13 central amplitudes within 6 units of the printed one (A, B1), 40 from 0.003 to 0.15 (B2), 280 from 2·10⁻⁴ to 300 for the one
family of Proca stars; from the best three, closer and closer. Where several stars share a central amplitude all are looked at (`solve_all`; if that fails, `solve`).

Radial step: 10⁻³ for solitonic stars, 2.5·10⁻⁴ for the others (**a quarter of the default**: with the default the old check moved radii too much); Proca stars 5·10⁻⁴, 10⁻⁴ and 2·10⁻⁵ for central potentials up to 0.3, 10 and above, with
outer radii 1000, 200 and 100.

## Criteria

For each star:

1. **Agreement:** every printed number within **one unit of its last digit**.
2. **Our own accuracy:** half the radial step, at the same central amplitude, moves every number by **at most a quarter of that unit**.

For each table:

3. **No false star:** of every star the solver returns, the search included, the mass follows from its matter (Komar's integral, which the solver does not use) within 10⁻⁵, and the nodes are those of the ground state.
4. A star that the solver refuses or does not find is a miss.

A table **passes** if all its stars pass and criterion 3 holds; else it fails, and its misses are listed. Each table has its own verdict. "Very thin wall" is A1 to A3, "mini and massive" B1 and B2, "ultra-compact Proca" C1 and C2;
such a group passes only if all its tables pass. `judge.py` decides; no criterion is moved afterwards.

## What a pass does not cover

- Stars as initial data on a grid, their evolution, excited or rotating stars.
- **C1 has no star with a light ring**: it ends just before the first of arXiv:1709.06118 (ω = 0.8890). Only C2 lies beyond that, and the two stars missed in 0.15 (ω = 0.8911, 0.8914) lie further still.
- B with the default step.
- One parameter is fitted, so a row with n printed numbers tests n − 1 of them.

## What was known

σ = 0.05 is the potential of the old check, and the repair was tested on its two stars; one of A1's stars lies near one of them. Proca stars at ω = 0.95, 0.9, 0.85 and on the spiral had been compared before; C1 lies on the same curve. All printed numbers
above are new, and none of our values for these stars has been seen. Afterwards the program is first tried on stars compared before ("known" in it); if that shows an error in it, the correction gets its own commit before the first blind run.

## Prediction

- A1: ω, M and Q agree; **the check is at risk** at σ = 0.02, thinner than anything the repair was tested on (our σ₀ = 0.028, tested from 0.03), and in the sixth digit of R₉₉, for which the paper gives no error.
- A2, A3: pass. B1, B2: pass.
- C1: ω and M agree for all 28. **More likely missed than not in R**: five decimals are printed even for R = 184, without an error.
- C2: open.

Cost: some hours on three threads of a processor, no graphics card.

## Added before the first blind run

26 December 2026, 17:10. `run.sh`, which runs each star by itself and joins the lines, was written after the plan. The program had by then been tried on stars compared before: massive I of 1307.4812, Table II (largest difference 0.17 units, half the
step moves nothing by 0.001 units), and solitonic I there (0.29 units). Nothing in the program or the criteria was changed.

## Error in this plan, found after the runs of A3 and B1

26 December 2026, 18:05. The plan took the conversion of A3 and B1 from the action printed in arXiv:2303.17296, "our action". The paper contradicts itself there, and the plan did not notice it: from that action the source in the equation for B is
4π (ω²φ²/A + Bφ′² + V), but its printed component equations have **2π** (…). The two differ by a factor √2 in the field. With the component equations φ = Φ/√2, so **λ = 4Λ = 1600** and **σ₀ = α = 0.08**.

It was found by reading the paper again because all six stars had missed by thousands of units. So:

- The runs as planned stay in `results/` as they are: A3 and B1 failed.
- The six stars are run once more with the second reading, as groups A3c and B1c, with the same criteria. **These two are not blind**: the reading was chosen after our numbers had been seen beside the printed ones.
- The other tables are not touched.

## Error in this plan, found after the first run of C1

26 December 2026, 19:15. The planned range of central potentials of the Proca stars begins at 2·10⁻⁴. There the frequency is already 0.994 and the mass 0.32: star 1 of C1 (ω = 0.99905) lies far below the range, star 2 (0.99533) just below.
The runs as planned stay as they are and count as they come out. Stars 1 and 2 are run once more as group C1c, with central potentials from 10⁻⁵ to 10⁻³ (120 places) and the same criteria; these are **not blind**.

## A fault in run.sh

`run.sh` left out C2 when the table of the Proca family was already there, as it was from the trial on a known star. C2 was started by hand with the same program and the script was corrected. Nothing else depends on it.

## Stars near the smallest central amplitude (A2)

26 December 2026, 19:15. Two stars of A2 (compactness 0.18 and 0.22) missed by thousands of units. The family of these stars was then printed without any fit (`blind_stars_2 family`, not blind): `results/family_*.csv`. What it shows is in
`results/README.md`. It changes no verdict.
