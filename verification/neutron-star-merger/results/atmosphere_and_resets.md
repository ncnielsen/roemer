# The atmosphere, the resets and the young black hole: what was measured

These measurements stood in the guide's chapter on neutron stars, which now has the rules and the advice only
([Atmosphere](../../../docs/guide/src/neutron-star-matter.md#atmosphere), [When the star collapses to a black hole](../../../docs/guide/src/neutron-star-collapse.md#when-the-star-collapses-to-a-black-hole),
[Interventions](../../../docs/guide/src/neutron-star-matter.md#interventions)). They are from December 2026.

## Low floors of the atmosphere: which cells fail

At `rho_atm = 1e-11` the binary's runs on a coarse grid stopped after a time
unit or two, at 10⁻¹² and below in their first step. Every failure we found (about 43 000 of them, in runs of the imported binary on one level at h = 1 with floors
from 10⁻¹⁰ to 10⁻¹⁶, with the default numerics and with WENO-Z, HLLC and the positivity limiter) was the same kind
of cell: in the stars' surface layer, moving at v ≈ 0.12 to 0.14, with an energy τ smaller than its motion alone
needs, τ < D(W − 1). Its internal energy would be negative, so no pressure fits. Truncation error does this at a
cold star's surface, where the internal energy is a few ten-thousandths of the kinetic energy. These cells have the
star's densities, D from 10⁻⁹ up to 10⁻⁵ (one per cent of the maximum on that coarse grid), not the floor's. The
fallbacks were tied to the floor, at 10⁴ and 10⁶ `rho_atm`, so a lower floor shrank them below those densities, and
the first such cell stopped the run. With the higher-order numerics there are far fewer of them (at
`rho_atm = 1e-11`, 12 in ten time units, against 14 000 in the 2.25 the default numerics lasted), so those runs got
down to 10⁻¹⁴, but at 10⁻¹⁶ they failed too, in the first step.

## Low floors on one level

The imported binary (`kind = "lorene"`, 61³ points at h = 1, coupled to Z4c) to
t = 10, with each floor, the default numerics (MC–HLLE) and WENO-Z with HLLC and the positivity limiter. "Fixed
fallbacks" means `reset_below = 1e-6` and `cold_below = 1e-4`:

| Floor, numerics | Outcome | Rest mass, change to t = 10 | Hamiltonian constraint at t = 10 |
|---|---|---|---|
| 10⁻¹⁰, MC–HLLE | runs | −2.0 × 10⁻³ | 7.37 × 10⁻⁵ |
| 10⁻¹¹, MC–HLLE | stops at t = 2.25 (a surface cell at D = 1.1 × 10⁻⁵) | | |
| 10⁻¹² … 10⁻¹⁶, MC–HLLE | stops in the first step | | |
| 10⁻¹³ and 10⁻¹⁶, MC–HLLE, fixed fallbacks | runs | −2.0 and −1.7 × 10⁻³ | 7.37 and 7.36 × 10⁻⁵ |
| 10⁻¹⁰, WENO-Z | runs | −9.0 × 10⁻⁵ | 7.31 × 10⁻⁵ |
| 10⁻¹¹, 10⁻¹², 10⁻¹³, 10⁻¹⁴, WENO-Z | runs | −1.1 × 10⁻⁵, −1.2 × 10⁻⁶, −1.3 × 10⁻⁷, −2.0 × 10⁻⁸ | 7.30 × 10⁻⁵ |
| 10⁻¹⁶, WENO-Z | stops in the first step | | |
| 10⁻¹⁶, WENO-Z, fixed fallbacks | runs | −8.7 × 10⁻⁹ | 7.30 × 10⁻⁵ |

The largest density at t = 10 is the same to five digits in every run of one scheme (9.4107 × 10⁻⁴ with MC, 9.5105 ×
10⁻⁴ with WENO-Z). Two things stand out. With WENO-Z the rest mass the stars lose falls tenfold with every factor
ten in the floor: at 10⁻¹⁰ it is mostly the reset of the stars' thin outer layer below 100 ρ_atm, not a numerical
loss. With MC–HLLE on this coarse grid the loss is the scheme's own, whatever the floor.

## Low floors on the grid of the merger

The coarse benchmark file of `verification/neutron-star-merger` (seven levels, finest
spacing 0.375, outer boundary at 1056), on the processor to t = 12, at `rho_atm = 1e-10` and at two lower floors, all
with the fallbacks at the densities above. (These runs used η = 0.2 for the Gamma driver; with η = 2 that
file stops in its second coarse step at any floor: η times the coarsest step must stay at or below 2, which run
files are checked for. The reproduction's README has the details and the choice η = 0.25.)

| | ρ_atm = 10⁻¹⁰ | 10⁻¹⁶, `pressure_floor = 1e-22` | 10⁻¹³ with `profile = { r0 = 60, power = 3 }` |
|---|---|---|---|
| atmosphere's rest mass at t = 0 | 0.95167 | about 10⁻⁶ | about 10⁻⁶ |
| total rest mass at t = 0 (the stars hold 3.24801) | 4.19968 | 3.24801 | 3.24801 |
| change of the total to t = 12 | −2.6 × 10⁻⁴ | −3.0 × 10⁻⁷ | −7.3 × 10⁻⁷ |
| ρ_max at t = 12 | 9.53666 × 10⁻⁴ | 9.53666 × 10⁻⁴ | 9.53666 × 10⁻⁴ |
| Hamiltonian constraint at t = 12 (rms, common region) | 7.75 × 10⁻⁵ | 7.74 × 10⁻⁵ | 7.74 × 10⁻⁵ |

At `rho_atm = 1e-10` the atmosphere holds almost a third as much rest mass as the stars; at either lower one it holds
a millionth of a solar mass, and the stars themselves evolve the same way (ρ_max equal to six digits, the
constraint to 0.1%). A flat floor of 10⁻¹⁶ is the simpler choice and the one the benchmark files use; the
profile is there for when you want a higher floor near the stars and a negligible one far out.

## Keeping the rest mass of failed surface recoveries

A small CPU analogue of the merger
benchmark (`verification/neutron-star-merger/runs/budget_analogue_cpu.toml`): two Γ = 2 stars on an orbit, the
benchmark's `[fluid]` settings, finest spacing 1, run to t = 300. Rest mass is given as a fraction of its initial
value:

| `[fluid.atmosphere]` | ΔM/M | interventions | outflow | of which `reset_below` | ρ_max at t = 300 | H (rms) at t = 300 |
|---|---|---|---|---|---|---|
| `reset_below = 1e-6`, `failed_recovery = "atmosphere"` | −3.06 × 10⁻⁴ | −2.60 × 10⁻⁴ | −4.6 × 10⁻⁵ | −2.59 × 10⁻⁴ (1.4 × 10⁵ resets) | 3.6615 × 10⁻⁴ | 9.008 × 10⁻⁶ |
| `reset_below = 1e-15` (every failure takes the cold recovery) | −7.2 × 10⁻⁵ | −1.2 × 10⁻⁵ (τ ≤ 0) | −6.0 × 10⁻⁵ | none | 3.6628 × 10⁻⁴ | 8.976 × 10⁻⁶ |
| `reset_below = 1e-6`, `failed_recovery = "keep_density"` | −6.1 × 10⁻⁵ | −4.3 × 10⁻⁷ | −6.0 × 10⁻⁵ | 0 (4.0 × 10⁵ corrections) | 3.6627 × 10⁻⁴ | 8.990 × 10⁻⁶ |

The three runs agree on the stars: the maximum density matches to four digits at every time we checked (t = 40,
60, 100, 200, 300), and the constraint norms match to 0.2 %. None became unstable. The two variants that keep D
remove 20 to 600 times less rest mass through interventions. What they keep partly reaches the outer boundary
later, so the outflow grows by about 30 %. The cold recovery changes only the primitives. Its cells keep their
too-small τ, so some of them later meet the lowest τ allowed and are reset there. `keep_density` raises τ to the cold value,
which leaves almost nothing for those resets. The same cell is corrected again in many steps: at ε = 10⁻⁶ the Newton
recovery of the corrected state is at its round-off. That is why there are more corrections than resets. `keep_density` is the default (above). The
merger benchmark's coarse run with it lost 275 times less rest mass to the merger
(`verification/neutron-star-merger/results/README.md`).

The rest-mass budget exists because of the merger benchmark: a run lost about 10⁻³ of its rest mass by the merger, and its outputs could not tell which rule, or the outer boundary, took it.

## The horizon must be found in time

In the collapse run of the unstable-star reproduction (`collapse_vm001_h025_box12`) the lapse at the centre falls below 0.2 at t ≈ 37, and the horizon exists from 55 on. A fluid left alone next to the young black hole failed 7 to 13 M after the
horizon formed, for a black hole of 1.45, and after twice that for a merger's remnant.

## A reset at the edge of the covered region

A failed recovery is reset in cells at least four cells inside a finer box. With a NaN in a covered cell right at the margin's edge we measured, after one step of the unstable star on two levels coupled to
Z4c, changes in the child of up to 2.6 × 10⁻⁵ of D (MC) and 1.1 × 10⁻⁵ (WENO-Z, HLLC and the limiter), in the parent up to 9.9 × 10⁻⁵ and 2.7 × 10⁻⁵: small, but not computationally equivalent. A wider margin (about 7 cells with MC, 10 with the
others) would isolate it.

## Where the runs of the merger stopped

- **Coarse, t = 4782,** as the remnant collapsed: a NaN in box (1, 0), the level of spacing 12, at (−18, 6, −6), deep under the levels of spacing 6 to 0.375 ([more](../README.md)). The reset of covered cells cures it.
- **Medium, t = 3960,** 536 M after the horizon was found: a failed recovery at r ≈ 1.98 from the centre (horizon radius 1.270), lapse 0.2018, √γ = 41. The resets just outside the horizon cure it.
- **Medium, later,** with the excised sphere and the boxes held at the grid centre: the lapse minimum had moved 0.75 along y within 540 M of the horizon's appearance, and the spacetime was NaN at a point 1.78 from the drifted hole's centre,
  inside its horizon (radius 1.86), but 2.33 from the grid centre: outside the excised sphere and outside the resets. The excision and the boxes that follow the hole cure it, with three rules for fluxes and recoveries: before them, NaN primitives of the cold
  fallback reached the spacetime as its source, and the run stopped just beyond 1.2 times the horizon's radius.
