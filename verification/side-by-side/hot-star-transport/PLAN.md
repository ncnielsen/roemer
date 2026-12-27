# Side by side: which leakage is nearer to transport?

27 December 2026, 17:45, before any transport run. It goes on from [the hot star](../hot-star-leakage/PLAN.md): same star, same table, limits Roemer 11.64, 8.88, 2.20 and GR1D 26.3, 13.9, 6.37 (νₑ, ν̄ₑ, four ν_x; α², 10⁵² erg/s). The two differ by the rate of diffusion alone, about five times.

## 1. Questions
1. Does each program's rate follow the formula it cites?
2. Which of the two luminosities is nearer to a transport calculation of the same star?
No repair follows from this here; this session has read GR1D's leakage and does not write Roemer's neutrinos.

## 2. The formulas, read before the plan was written
| | Time or rate of diffusion | Source |
|---|---|---|
| Ruffert et al. 1996, A21 | t = 3 (Δs/c) τ, Δs the length of the path to the outside, mean opacity; the 3 "must be adjusted" against transport | astro-ph/9509006 |
| Rosswog & Liebendörfer 2003, A24, A31 to A34 | t(E) = 3 (Δx/c) τ(E), Δx = τ(E) λ(E); integrated over the spectrum: Q = 4πcgζ/((hc)³ 3χ²) T² F₁ | astro-ph/0302301 |
| O'Connor & Ott 2010, section 4.2 | the same with twice the time (6 for 3), "to obtain more reasonable" luminosities; optical depth over the **proper** length (their eq. 23) | 0912.2393 |

Question 1 is answered from these and from what each program does (section 4 of the hot star's plan), in section 6.

## 3. Two transports
**M: GR1D 20837489 with its own two-moment transport** (O'Connor 2015), by settings alone: matter held still (`do_hydro = 0`), 18 energy groups, three species, its recommended table of opacities for LS220 (`NuLib_LS220_rho82_temp65_ye51_ng18_ns3_…_20141111.h5`), no scattering on electrons and no coupling of the energies in the first runs. Equal cells of 0.04, 0.02 and 0.01 (59, 30, 15 m) to 24, evolved until the light stands still. It finds its own lapse from the heated matter; the difference from ours is recorded. Its opacities are **not** the leakage's.
**S: a solution of the transport equation with the leakage's own opacities,** written here (`tools/slab.py`): the outer part of the star as a flat layer in proper length, each energy by itself (red shift only at the end), 8 directions, elastic isotropic scattering, thermal emission by Kirchhoff's law. The opacity is Roemer's, ∝ E². For ν_x the absorption follows from the free emission and is taken as the same for all energies: an estimate. Checked first against two exact results for an even layer: πB without scattering and √ε H(μ) B with it, to 1 %.
S tells what the leakage aims at; M is another code's answer with better opacities.

## 4. Rules
| | Rule |
|---|---|
| M counts | L at infinity changes by at most 5 % between the two finest grids, and by at most 1 % over the last fifth of the run |
| S counts | its two checks are met and half the cells change L by at most 2 % |
| Nearer | d = \|ln(L of the leakage / L of transport)\|. For each species a program **is nearer** if its d is smaller by at least ln 1.25 for both transports; if the two transports name different programs or the margin is smaller: **no answer** for that species |
| Good enough | a leakage within a factor 1.5 of both transports is called fair, beyond 3 poor |

The limits of the leakages are taken at their finest grid. No factor is fitted.
**Beside it:** the free limit of a black body at the edge; Roemer's formula with 3 for 6, with Δs for τλ, and with the spectrum integrated; GR1D's with proper length.

## 5. Predictions, and what is known
**Known already:** a black sphere of 10 MeV and this size gives about 8.8·10⁵² erg/s for one species at η = 0 on the spot, times α² about 0.65: 5.7. Both leakages are above that for νₑ and ν̄ₑ, so both should be too bright there.
**Expected:** νₑ and ν̄ₑ: Roemer nearer (90 %, 75 %). ν_x: scattering keeps it well under 4 · 5.7 = 23, but above Roemer's 2.2: GR1D nearer (75 %).

## 6. Changes before any result of M, 27 December, 17:58
S is finished, M runs. Changed since the plan:
- **S solves all directions and the scattering at once** (Feautrier's form). The first version iterated cell by cell and was wrong for ν_x where a cell is optically thick: 4.58, 3.74, 3.74 on three grids. The new one passes the same two checks to 0.02 %.
- **M: grid to 24 and not 16,** since the program looks for a core out to 30 km; settings given by phase, all alike; its simpler reconstruction (`tvd`), since with `ppm` the runs stop in the first steps, where the star starts without any neutrinos. Yₑ at least 0.0351, the edge of the table.

**Added 18:15, after M's coarsest run:** its light times the lapse is the same at every radius, and not its light times the lapse squared: without the coupling of the energies the neutrinos lose no energy on the way out. So **two more runs, 0.04 and 0.02, have the coupling on** (the program's explicit one, as in its recommended settings), and these are read; the runs without it are brought to infinity with the lapse at the star's edge and serve for the convergence with the grid.
Said openly: some of M's early values (5.96, 4.40, 3.85·10⁵² at 0.16 ms on the coarsest grid, not brought to infinity) were seen in the trials before section 6 was written. No rule was changed then or now.

**Corrected 18:19:** the paragraph above was wrong about the light. The program prints the flux's component along r, which is the local observer's flux over √g_rr; the light at infinity is therefore the print times the lapse, and that is the same at every radius, as it must be. **The light needs no correction in the runs without the coupling;** only the mean energies do (30.6 without and 26.3 MeV with it, for νₑ). The coupled run on the coarsest grid ended by itself at 0.47 ms, in the lowest energy group near the centre, after its light stood still; its light is the uncoupled run's within 0.3 %. The rules are read from the uncoupled runs, as first planned.
