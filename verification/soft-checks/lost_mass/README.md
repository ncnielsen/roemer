# Where a star's lost rest mass goes

24 December 2026. The plan with its marks and predictions: [PLAN.md](PLAN.md), committed before the runs. A TOV star (K = 100, Γ = 2, ρ_c = 1.28·10⁻³) coupled to Z4c, on the processor, base 25378b9a (the 0.15 line). Nothing in the scheme is changed here.

**Result. The program loses the mass, and the cause is shown: the reset to the atmosphere at the star's surface.** At every step the scheme carries a little matter from the star's edge into the first cells outside. Where D there is still at or below
D_c = `threshold` × `rho_atm` at the end of the step, the cell is set to the atmosphere and that matter is deleted; the next step starts again. What counts is D_c, not the density of the atmosphere. **Refined stars lose it too**, but their budget says so; one-level runs say nothing.

## The numbers

Change of the rest mass at t = 100 (0.49 ms), in %. `p-` and `r-` are runs of the program (`roemer run`) on one and on two levels, `t-` runs of the tool `solver/examples/lost_mass.rs`. All: `results/tables.txt`, `results/masses.txt`.

| | D_c | one level, program | two levels, program |
|---|---|---|---|
| MC, floor 10⁻¹⁰ (default; the control) | 10⁻⁸ | −0.0118 | −0.0125 |
| WENO-Z, floor 10⁻¹⁰ | 10⁻⁸ | **−0.0987** | **−0.1060** |
| MC, floor 10⁻⁸ | 10⁻⁶ | **−1.4507** | **−6.3984** |
| MC, floor 10⁻⁸, threshold 1 | 10⁻⁸ | +0.0027 (tool) | +0.0030 |

| Variation on one level (tool) | D_c | change |
|---|---|---|
| MC, floor 10⁻¹⁰, threshold 10⁴: a thin atmosphere, the same cut-off as floor 10⁻⁸ | 10⁻⁶ | −1.4578 |
| WENO-Z, threshold 1 | 10⁻¹⁰ | 0.0000 |
| MC, spacing 0.375 instead of 0.5 | 10⁻⁸ | −0.0126 |
| WENO-Z, spacing 0.375 | 10⁻⁸ | −0.0925 |
| MC, floor 10⁻⁸, half-width 24 instead of 16 | 10⁻⁶ | −2.5855 |

- **Path.** In every run that loses mass all of the loss is on the path *floor*; τ ≤ 0 and failed recoveries take none, and no mass leaves the box. The map: the reset lies between r = 8 and 8.5 (MC) or 8 and 10 (WENO-Z); the surface is at 8.13. What the fluxes bring there is what the reset takes.
- **The tool is the program**: their rest masses differ by at most 2·10⁻¹² at all 101 outputs of the three cases.

## Judged by the marks

| Mark | | |
|---|---|---|
| 1. The program loses the mass (≥ 0.05 % and ≥ 5 × control) | WENO-Z 0.099 %, 8.4 ×; floor 10⁻⁸ 1.45 %, 123 × | **met by both** |
| 2. Tool = program (10⁻⁶) | 2·10⁻¹² | met |
| 3. The budget closes | the program's own budget (two levels): remainder below 10⁻¹⁰ M. The tool: its flux part is at most 2·10⁻⁵ % (floor 10⁻⁸, atmosphere cells at the edge) | met |
| 4. The cause is shown | ≥ 99.9 % on one path, and lowering D_c a hundred times removes the loss, with either reconstruction | **shown** for both on one level; two levels with floor 10⁻⁸: **shown** (r-floor8-thr1, the amendment's run: +0.003 %, predicted below 0.04 % in size); two levels with WENO-Z: *likely* (the path only, threshold not varied) |
| 5. Refined runs are affected | WENO-Z 8.5 ×, floor 10⁻⁸ 512 × the control on two levels | **yes** |

Hypotheses: H1 (skimming by the floor) stands. Refuted: H2 (τ ≤ 0), H3 (a dense atmosphere strips the star: with threshold 1 the same atmosphere takes nothing), H4 (outflow), H5 (a fault of the tool).

## Predictions that were wrong

- **p-floor8**: −2.9 ± 0.6 predicted, −1.45 found. **t-floor8-half24** should have agreed with it within 10 %; it loses 1.8 times as much. The path is the same and the two runs agree until about t = 30, when the box's edge reaches the star. So the *amount* at this floor depends on how the star
  moves later, which the outer boundary changes (`../star_drift/` on its own branch), and 1.45 % is a size, not a constant of the scheme.
- **"The loss falls with the spacing"**: from 0.5 to 0.375 it does not with MC (+7 %) and hardly with WENO-Z (−6 %). A finer grid of this kind is no cure. Only two spacings; no order is claimed.
- **Two levels within a factor of 3 of one level**: true for MC and WENO-Z (1.06, 1.07), wrong for floor 10⁻⁸ (4.4). Why the refined star loses so much faster from t = 30 on is **not known**; the two fluids differ (cell-centred against vertex-centred), as do the boxes.
- **WENO-Z**: I held τ ≤ 0 for somewhat more likely; it takes nothing.

## Who is affected

A star whose D_c is 10⁻⁸ or more. With the defaults (MC, 10⁻¹⁰, threshold 100) the loss is 0.012 % by t = 100. No run file of the repository outside this folder combines WENO-Z, MP5 or PPM with a floor of 10⁻¹⁰ or more, or sets one of 10⁻⁹ or more: the merger files have
10⁻¹⁶ and 10⁻¹³. Not tested: tabulated equations of state, magnetic fields, PPM and MP5, the card, times beyond t = 100.

## A star that throws matter off: the migration on refined levels

Seen in two runs made for check 6, not for this plan, and known before this was written, so no prediction: `migration_refined_h020` and `_h025` (four levels, outer boundary at 96, MC, floor 10⁻¹⁰, `threshold` 100; an unstable star that expands and bounces) lose 7.7 % and 7.9 % of their rest mass by
t = 900. Their own budgets put all of it on the path *floor*; the outflow is about 5·10⁻⁸ of the mass. It hardly depends on the spacing.

**The same cut-off would explain a loss of this size, by a second way than the skimming of a star at rest. That is an estimate, not shown.** Matter that expands gets thinner, and once D ≤ D_c = 10⁻⁸ it is deleted wherever it is. A wind that carries Ṁ at speed v reaches D_c at r = (Ṁ / 4π D_c v)^½.
The budgets give a mean Ṁ of 1.3·10⁻⁴, so r√v = 32 (up to about 60 in the strongest phase, t = 300–400): r = 72 for v = 0.2, inside the boundary at 96. A wind with Ṁ below 4π·96² D_c v (2.3·10⁻⁴ for v = 0.2) never reaches the boundary at all. This fits the size, the outflow of almost nothing, and the small
dependence on the spacing, since D_c does not know the spacing. The wind's speed and radius were not measured (the runs keep no profiles), v = 0.2 is assumed, and the strongest phase needs a larger v or another geometry.

The first migration run of check 6 (one level, half-width 24) lost 11 %, which `../README.md` puts down to the boundary. One-level runs have no budget, so that split was never measured: a part of it may be the floor.

What would decide: the run at spacing 0.25 again with `threshold = 1` or `rho_atm = 1e-12` (D_c = 10⁻¹⁰). If this is right the *floor* part falls clearly and outflow, or matter falling back, takes its place; if the floor part stays, it is wrong. It needs the card and has not been made. Whether the deleted matter
would have fallen back, and so whether this has a part in the weak bounces of check 6, is not known.

## Proposed, not done

1. **A smaller default D_c**: `threshold` 1 (as GR-Athena++), or a lower default floor. It changes every star's numbers (and the golden records), and its safety is not known: here it ran to t = 100 without trouble, but reset recoveries appeared that the runs with 100 do not have (2–3·10⁴ cells in all, no mass). It needs the
   hard cases first (collapse, migration, merger).
2. **The budget for one-level runs**, as on refined levels: `Fluid3d::update_primitives` already learns the path of each reset and drops it.
3. **A warning in the log** when the rest mass has changed by more than 0.05 %: branch `warn/one-level-rest-mass`.

## The sentence for the known limitations of 0.15

> **A star slowly loses rest mass at its surface**, because each step resets to the atmosphere, and so deletes, the matter it has carried into cells with D ≤ `threshold` × `rho_atm`: for a star at rest at spacing 0.5, by t = 100, 0.01 % with the defaults (MC, `rho_atm` 10⁻¹⁰, `threshold` 100), 0.1 % with WENO-Z, and
> with MC and `rho_atm` 10⁻⁸ 1.5 to 2.6 % on one level and 6.4 % on two; the column `rest_mass` of the `fluid` series shows it, refined runs also under `floor` in `fluid_interventions`, and a run on one level says nothing about it; a smaller `threshold` or `rho_atm` avoids it in these tests.
