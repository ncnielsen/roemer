# Spherical boson stars and Proca stars: notes

Sources read: arXiv 1307.4812, 1709.06118, 1702.04532, 1806.07779, 2108.11995, 2212.08023, 1508.05395 (text only).
The folder and the papers were not on this machine at the start; they were made and downloaded again.
The table of stars in the arXiv version of 1307.4812 is its Table I (Table II there is about boundary conditions).

## Equations
Metric: ds2 = -N s^2 dt2 + dr2/N + r^2 dOmega, N = 1 - 2m/r, s(infinity) = 1, L = ln s. G = c = mu = 1.
For static matter with energy density rho = -T^t_t and radial pressure p_r = T^r_r the tt and rr Einstein
equations give  m' = 4 pi r^2 rho,  L' = 4 pi r (rho + p_r)/N.

**Scalar.** Action of 1307.4812: R/(16 pi) - |d Phi|^2 - V(|Phi|^2), Phi = phi(r) e^{-i w t}:
- rho = w^2 phi^2/(N s^2) + N phi'^2 + V;  p_r = same with -V, so L' = 8 pi r (w^2 phi^2/(N^2 s^2) + phi'^2)
- varying phi: (r^2 N s phi')'/(r^2 s) = (dV/d|Phi|^2 - w^2/(N s^2)) phi
- Noether charge Q = 8 pi w Int r^2 phi^2/(N s) dr
- V: mini phi^2; massive phi^2 + lam phi^4/2; solitonic phi^2 (1 - 2 phi^2/sigma_0^2)^2.

**Proca.** Action R/(16 pi) - F Fbar/4 - A Abar/2, A = e^{-iwt}(f dt + i g dr). Fields times sqrt(4 pi) ("4 pi G = 1").
With E = (f' - w g)/s:
- r component of the field equation: g = -w E/(s N);  t component: (r^2 E)' = r^2 f/(s N)
- so f' = s E - w^2 E/(s N)
- rho (scaled) = E^2/2 + (g^2 N + f^2/(N s^2))/2;  m' = r^2 rho;  L' = r (g^2 + f^2/(N^2 s^2))
- Q = w Int r^2 E^2/(s N) dr. The variable used for f is F = f/s.

## Units
| paper | action | conversion |
|---|---|---|
| 1307 mini | above | phi = phi~/sqrt(4 pi) |
| 1307 massive | lam = 8 pi lam~, lam~ = 100 | phi = phi~/(2 sqrt(2 pi)) |
| 1307 solitonic | sigma_0 = 0.05 | phi = sigma_0 phi~/sqrt 2; Lam = sqrt(8 pi) sigma_0; w = w~ Lam, m = m~/Lam, r = r~/Lam |
| 2108, 2212 | -(1/2)(|d phi|^2 + V) | A = sqrt2 phi, and sigma_0 = sqrt2 sigma_0(1307) |
| Proca papers | 4 pi G = 1 in the numerics; M, Q in G = 1 | none for M and Q |

R (r99) is the areal radius with m(R) = 0.99 M. Light rings: r d/dr ln(N s^2) = 2, areal radius.

## Method
Two-point boundary value problem, Gauss-Legendre collocation (polynomials of degree 10; coarse: 8) on an adaptive
mesh (60 to 240 elements; coarse: 0.7 times as many and a nearer outer edge), Newton with an exact Jacobian
(complex step), w as an unknown. Outer edge 26/k (coarse 20/k) beyond the matter, k = sqrt(1 - w^2), with the
condition of the decaying solution there. One extra equation fixes the central value, w, or a step along the family
(arc length in ln centre, w, ln M). Nothing is shot, so thin-wall stars need no tuning. Ground state: phi, or g for
Proca stars, without zeros (f then has one zero, the fundamental family of 1508.05395).

## Checks (results.log, shoot.log)
- fine against coarse: see the last column of results.csv
- first law dM = w dQ along each family
- an outward DOP853 integration written in f and g reproduces two Proca stars (shoot_check.py)

## Changes made on the way
1. The command line first used sigma_0 of 2108 without the factor sqrt 2 (see units). Found while rereading the
   action, before any solitonic star had been run.
2. The continuation stopped at a sharp turn of the sigma_0 = 0.2 family; the local direction is now recomputed there.
3. At sigma_0 = 0.05 the central amplitude is not monotonic: phi_c = 1.05 occurs three times. All are listed; the
   third is the thin-wall star of the table.
No equation or unit was changed after comparing with a printed number.

## Massive stars, 14-digit frequency
Star I at phi_c = 0.094 exactly agrees with the printed w to 5e-13. Star II at phi_c = 0.155 exactly differs by
1.2e-9 (resolved here to 1e-14); the printed w belongs to phi_c = 0.15499983, which rounds to the printed 0.155.
By the rule of step 1 that star is taken; all other numbers are within one unit either way.

## Central value in 1806.07779, Table I
The caption calls it the Proca "electric" potential at the origin, Phi_c(r = 0), "all in units of the vector field mass";
the text defines X_phi = -n^mu A_mu, i.e. |A_t|/lapse. 1702.04532 defines the same Phi = -n^mu A_mu = -i V/alpha
and sets 4 pi G_0 = 1 in the numerics. So the printed value is read as |A_t|/lapse at r = 0, 4 pi G = 1.
- PS1, PS2, PS3 (also PS4, PS5 of 1702.04532): this reading fits to 0.6 units; A_t alone is off by 20 to 5e4 units.
- PS00, PS0: this reading is off by +2.0 and +4.6 units; A_t(0) alone (4 pi G = 1) is within 0.32 units.
None of the four readings tried (with or without lapse, 4 pi G = 1 or G = 1) fits all five stars of that table.

## Files
stars.py (solver, command line), family.py (families -> *.pkl), results.py (all tables), shoot_check.py,
results.csv, local_best_1709.csv, family_proca.csv, family_solitonic.csv.
Rebuild: `family.py proca 3000 proca.pkl`, `family.py 0.1414213562373095 0.3 s02.pkl`, `family.py 0.05 0.1 s005.pkl`,
then `results.py`.
