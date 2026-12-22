# Boson-star head-on at M/11.5 with dissipation 0.5: result of 23 December 2026

Plan, marks and stop rules, fixed before the run: `../plan_head_on_m11_0.14.md`. Run file `../head_on_soli_adjusted_m11.toml`,
program 799c6ab, RTX 4090, t = 400 in 7473 s (18.7 s per unit). No stop rule fired. Output: `head_on_soli_adjusted_m11.h5`.

This is a step, **not** the published test: the paper's coarsest resolution is M/22.9 (Helfer et al., arXiv:2108.11995).

| | result | plan |
|---|---|---|
| Horizon at the merger | first found at t = 112, at every output (1.0) from then to 400 | must be found: met |
| m_irr | 1.362 at t = 112, 1.4152 at 131 to 151, 1.4148 at 400 | reported: 0.982 of the ADM mass at t = 0 (1.4409), 0.987 of 2γM_BS = 1.434; the paper 0.99 |
| Boson number to t = 110 | 2.09397 to 2.09154, −0.12 % | within 1 %: met |
| E_rad / M at r = 60, 90, 120 | 5.97, 5.97, 5.66 · 10⁻⁴ | reported beside the paper's 6.280 · 10⁻⁴: 5 %, 5 % and 10 % lower |

**The dissipation is what the earlier run lacked.** With 0.1 the same set-up stopped at t = 194, a point-to-point oscillation of the field
growing inside the hole to |φ| = 0.28. With 0.5 the largest |φ| after the collapse falls to 0.0034 at t = 200 and is
0.0044 at 400.

**Limits.**
- E_rad has no error bar from this one run. The three radii do not follow f0 + f1/r (the fit misses them by up to 0.13 · 10⁻⁴), so, as the
  plan says, no extrapolated value is given. The low value at r = 120 may come from the spacing there (2.0), which also holds at r = 90; this is not tested.
  The free constant of the time integration moves the values by 0.7 % at 60 and 1.2 % at 120.
- The ADM mass at t = 0 less m_irr is 1.8 % of the mass, far more than the 0.06 % radiated in waves. Where the rest is (scalar field
  leaving the hole's neighbourhood, or numerical loss) has not been measured.
- The finest boxes end at the star's r₉₉ (4.0 against 3.97), as stated beforehand.
- One resolution: nothing here shows convergence.
- The published resolution needs about 150 GB with the present cubic merged boxes.
