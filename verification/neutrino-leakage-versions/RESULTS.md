# The hot star's leakage in two versions of Roemer

The test `leakage_with_a_real_table` (ignored: it needs a table) passed on 15 December 2026 and fails on 27 December. An
older version of Roemer that passes is treated here as another code: the same star, the same table (LS220, 234 × 136 × 50),
the same two grids (one level with h = 0.6; two levels with h = 0.6 and 0.3), the same quantities in the order in which they
are computed, compared bit by bit. All in units G = c = M_sun = 1 unless a unit is given.

## When it passed

ν_x: the four heavy species together. Optical depth: for the number. The test asks that the luminosities of the two grids
agree to 25 %.

| Version | Test | Levels | L(ν_e), L(ν̄_e), L(ν_x) in erg/s | Mean energies in MeV | Optical depth at the centre |
|---|---|---|---|---|---|
| 6cbeb206 (15 Dec, adds the test) | passes | 1 | 1.620e52, 1.902e52, 4.620e51 | 29.02, 32.27, 26.02 | 2501.7, 7862.9, 2535.5 |
| | | 2 | 1.626e52, 1.731e52, 4.894e51 | 29.53, 34.50, 22.30 | 2589.9, 8238.7, 2626.5 |
| 0.14.0 | passes | 1 | 1.567e52, 2.016e52, 4.620e51 | 28.86, 32.39, 26.02 | 2501.7, 7862.9, 2535.5 |
| | | 2 | 1.584e52, 1.829e52, 4.894e51 | 29.40, 34.64, 22.30 | 2587.8, 8236.5, 2624.4 |
| 0.15.0 | passes | 1, 2 | as 0.14.0 | as 0.14.0 | as 0.14.0 |
| 0.16.0 | **fails** (ν_e: 52 %) | 1 | as 0.14.0 | as 0.14.0 | as 0.14.0 |
| | | 2 | 2.388e52, 2.838e52, 6.138e51 | 28.33, 32.93, 24.58 | 2587.8, 8236.5, 2624.4 |

c7161062, the state before the option for both nucleons, gives every number of 0.16.0 to the last bit.

## Where the versions part

Equal to the last bit in every version: the table at 8100 states, its cold slice and Y_e, the star's mass, radius and profile,
the constants of the rates, the metric, and with one level the whole state on the grid.

**Between 6cbeb206 and 0.14.0: the absorption of ν_e on neutrons** (`e1_kappa_free`), on both grids, up to 11 % (one level)
and 14 % (two), in 6072 and 51 240 cells. It does not decide the test. Commit 520690f7 (17 December); its
parent fe8ba7d9 equals 6cbeb206 in every bit, and it equals 0.14.0 in every bit. A deliberate correction: Ruffert, Janka &
Schäfer 1996, A13, needs the nucleons' degeneracies without their rest masses, and the table's μ_n − μ_p contains
Q = m_n − m_p. The table itself says so: μ_n − μ_p − T ln(X_n/X_p) = 1.2935 MeV in thin hot matter. The integral behind A13:

| Cell (one level) | Y_np in 6cbeb206 | since 520690f7 | integral |
|---|---|---|---|
| r = 6.808, 3.1e10 g/cm³, Y_e = 0.362 | 0.5498 | 0.6374 | 0.6377 |
| r = 6.701, 2.7e11 g/cm³, Y_e = 0.281 | 0.6654 | 0.7168 | 0.7183 |
| r = 6.483, 1.0e14 g/cm³, Y_e = 0.035 | 0.9306 | 0.9307 | 0.9396 |

The later version is right.

**Between 0.15.0 and 0.16.0: the conserved density D as the star is set up** (`d1_cold_cons`), with two levels only, in 576
cells of the coarse level at the star's surface. 384 of them count: they lie outside the fine box, in the six caps where the star reaches
through its faces (the fine box's own cells end at 5.4, the star at 6.96). Every later difference on this grid follows from it. Commit 7c6d73d6 (26 December); its parent
efe1b2d5 equals 0.14.0 in every bit, and it equals c7161062 in every bit.

| r | D in 0.15.0 and before | since 7c6d73d6 | one level, all versions | own integration of the star |
|---|---|---|---|---|
| 6.648 | 1.90e-10 | 2.361e-6 | 2.361e-6 | 2.347e-6 |
| 6.702 | 1.89e-10 | 8.240e-7 | 8.240e-7 | 8.200e-7 |
| 6.755 | 1.88e-10 | 2.956e-7 | 2.956e-7 | 2.941e-7 |
| 6.808 | 1.87e-10 | 9.489e-8 | 9.489e-8 | 9.435e-8 |
| 6.861 | 1.86e-10 | 2.250e-8 | 2.250e-8 | 2.234e-8 |

The own integration (`regions.py`) takes the table's file alone. What the commit changed: a cell with τ ≤ 0 became atmosphere
at any density. Cold bound matter of a nuclear table has ε < 0 and so τ < 0 (here τ/D from −0.0076 to −0.0017), because ε is
counted from an arbitrary zero. With two levels the coarse level's primitives are recovered from D, S and τ once the fine
level has been averaged onto it, and there the star lost its surface; with one level nothing is recovered. It was a deliberate
correction, and the later version is right.

## Why the test passed before

Luminosities by region (erg/s; ν_e, ν̄_e, ν_x), 0.14.0 and 0.15.0 against 0.16.0 and today:

| Region | one level, both | two levels, before | two levels, today |
|---|---|---|---|
| inside the fine box | 7.46e51, 9.77e51, 2.31e51 | 1.568e52, 1.799e52, 3.83e51 | 1.567e52, 1.799e52, 3.83e51 |
| outside | 8.21e51, 1.039e52, 2.31e51 | 1.6e50, 3.0e50, 1.06e51 | 8.21e51, 1.039e52, 2.31e51 |

Two errors cancelled. Outside the box, where the spacing is 0.6 on both grids, the old version lost 98 % of the ν_e luminosity; today both grids agree there.
Inside it, half the spacing gives 2.10, 1.84 and 1.66 times the luminosity, in 0.14.0 as today (2.09, 1.87 and 1.66 in 6cbeb206). That is the
whole of the disagreement which the test now shows, and the test's 25 % was never met by the
resolved part of the star. The light comes from r = 6.5 to 7, one or two cells at h = 0.6. Which spacing is near enough
to the limit is not known from two spacings.

## Again

`run.sh COMMIT NAME` (with `NR_EOS_TABLE`) writes the quantities of one version; `measuring-code-6cbeb206.patch` is what it
adds to the oldest one. `compare.py A B` compares two versions, `regions.py` and `factor.py` give the tables above.
