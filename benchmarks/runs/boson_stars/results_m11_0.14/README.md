# Boson-star head-on at M/11.5 with dissipation 0.5: result of 23 December 2026

Plan, marks and stop rules, fixed before the run: `../plan_head_on_m11_0.14.md`. Run file `../head_on_soli_adjusted_m11.toml`,
program 799c6ab, RTX 4090, t = 400 in 7473 s (18.7 s per unit). No stop rule fired. Output: `head_on_soli_adjusted_m11.h5`.

This is a step, **not** the published test: the paper's coarsest resolution is M/22.9 (Helfer et al., arXiv:2108.11995).

| | result | plan |
|---|---|---|
| Horizon at the merger | first found at t = 112, at every output (1.0) from then to 400 | must be found: met |
| m_irr | 1.362 at t = 112, 1.4152 at 131 to 151, 1.4148 at 400 | reported: 0.982 of the ADM mass at t = 0 (1.4409), 0.987 of 2γM_BS = 1.434; the paper 0.99 |
| Boson number to t = 110 | 2.09397 to 2.09154, −0.12 % | within 1 %: met |
| E_rad / M at r = 60, 90, 120 | 5.97, 5.97, 5.66 · 10⁻⁴; those at 60 and 120 are too small, see below | reported beside the paper's 6.280 · 10⁻⁴: 5 %, 5 % and 10 % lower |

**The dissipation is what the earlier run lacked.** With 0.1 the same set-up stopped at t = 194, a point-to-point oscillation of the field
growing inside the hole to |φ| = 0.28. With 0.5 the largest |φ| after the collapse falls to 0.0034 at t = 200 and is
0.0044 at 400.

**The values of E_rad at r = 60 and 120 are too small** (found on 23 December 2026, not yet computed again). Both spheres lay 4 points inside their box's face (levels 3 and 2), and Ψ₄ is zero
nearer than 5 points to a face, so zeros entered the interpolation. On an exact wave this makes the (2,0) amplitude 3 to 9 % too small, and an energy goes with its square. The sphere at 90 is not touched.
This is a likely reason why the three radii do not follow f0 + f1/r. The run has to be repeated with the program that takes such spheres on the next coarser box.

**Limits.**
- E_rad has no error bar from this one run. The three radii do not follow f0 + f1/r (the fit misses them by up to 0.13 · 10⁻⁴), so, as the
  plan says, no extrapolated value is given. The low value at r = 120 may come from the spacing there (2.0), which also holds at r = 90; this is not tested.
  The free constant of the time integration moves the values by 0.7 % at 60 and 1.2 % at 120.
- The ADM mass at t = 0 less m_irr is 1.8 % of the mass, far more than the 0.06 % radiated in waves: see below.
- The finest boxes end at the star's r₉₉ (4.0 against 3.97), as stated beforehand.
- One resolution: nothing here shows convergence.
- The published resolution needs about 150 GB with the present cubic merged boxes.

## The 1.8 % between the measured total mass and the hole (looked at afterwards, in the output already written)

**It is not scalar field outside the hole.** ∫ |φ|² √γ d³x outside r = 2, from the film's plane and the symmetry about the x axis
(`field_outside.py RUN_fields.xmf`, field data not in the repository), is 2.46 for the two stars at t = 0, 3.0 · 10⁻³ at t = 112, 1.3 · 10⁻⁷
at 140 and 0.5 · 10⁻⁷ at 400, on shells out to r = 250. Nothing of note left the hole's neighbourhood or crossed the outer spheres.

**The total mass itself is not known to 1.8 %.** The adjusted superposition leaves the metric far away at a constant below δ
([Boson stars](../../../../docs/guide/src/boson-stars.md)). In this run χ along the axes gives ψ = χ^(−1/4) → about 0.988, so
γ → 0.955 δ (the initial data give diag(0.9540, 0.9549, 0.9549)), while the `adm` observer assumes δ. Five readings of the mass at t = 0:

| | M | m_irr / M |
|---|---|---|
| `adm` observer, sphere at 200 | 1.441 | 0.982 |
| the same integral with the metric's true value far away (`M_ADM_f`), sphere at 200 | 1.475 | 0.960 |
| that, extrapolated in 1/R from the spheres at 100 and 200 | 1.467 | 0.965 |
| the two stars' masses with their speed, 2γM_BS | 1.434 | 0.987 |
| that with the Newtonian attraction at this distance, −m²/d | 1.418 | 0.998 |

They differ by 4.0 %, more than the gap to be explained. Superposed data also do not satisfy the constraints, and what
the evolution makes of that part has not been separated here. So the gap is no evidence of a loss, and none is excluded either
below about 4 %. The comparison of m_irr/M with the paper's 0.99 is no sharper than this.

**It touches E_rad as well, by little.** Radius and time in the formula are coordinates. Far away the areal radius is √0.955 of r, and proper time
runs 1.023 times faster than t (the lapse at r = 200 is 1.0159 throughout the run, which extrapolates to 1.023). E goes with the square of the first and
the cube of the second: together +2.3 %, and −1.8 % if the table's third mass divides it. So about +0.5 %, an
estimate, not applied to the numbers above. Whether the paper's value contains such a correction is not known to us.

*(Corrected 23 December, 01:30: the first version of this section had an estimate of the second mass from χ alone, 1.458; the integral with the
far metric known from the initial data, `M_ADM_f` of 0.14, replaces it.)*
