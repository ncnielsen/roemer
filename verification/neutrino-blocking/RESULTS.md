# Both nucleons slow the beta processes: results

27 December 2026. Plan and criteria: [`PLAN.md`](PLAN.md), committed before the program. All on a processor; the card's kernels as C++ and in emulation. No run on a real card, no merger.

## In short

1. With `nucleon_blocking = "both"` the program does what the two papers say, to 10⁻⁹. Every criterion is met.
2. Without the key nothing changes.
3. For Y_e < ½ the emission of ν_e and the absorption of ν̄_e become smaller: by 0.1 % at 10¹⁰ g/cm³ and 2 MeV, 4 % at 10¹² g/cm³ and 29 % at 10¹³ g/cm³ (both 5 MeV), a factor 3 at 10¹⁴ g/cm³ and 10 MeV (Y_e = 0.1).
4. **With a real table the other two change as well, and grow.** Today they use the table's degeneracies, which hold the nucleons' interaction. With SFHo the absorption of ν_e and the emission of ν̄_e rise by 4 to 31 % at the points below with Y_e < ½,
   and by 7 % even at 10¹⁰ g/cm³. So with a real table today's rates do not come back exactly in thin matter. The criterion (4) is met with the closed form of the tests, whose nucleons are an ideal gas.
   At Y_e = 0.55 and 10¹⁴ g/cm³ the absorption of ν̄_e and the emission of ν_e rise by 81 %.

## The criteria

| | What | Criterion | Found |
|---|---|---|---|
| 1 | Switched off | nothing moves | every value stays: the stored digests of fluid options with leakage, the reference points, the default run files, one thread against seven. The whole suite has not run; of it 116 unit tests on fluids, neutrinos, M1 and run files did. One recorded *list* lacks the new key (`tools/stable-interface/recorded/runfiles.txt`, one line) |
| 2 | B6 solved for η | 10⁻⁹ | 4.6·10⁻¹⁰, at η = 19 |
| 3 | Factors against the integrals | 10⁻⁷ | 7.4·10⁻¹⁰, 1080 values |
| 4 | Not degenerate | missing part to 1 %; rates within twice that part | 0.05 %; at most 0.50 of twice that part (228 states) |
| 5 | Strongly degenerate | 10⁻⁶ | 1.6·10⁻⁹ (13 states) |
| 6 | Bounds; symmetry | 10⁻⁹ | kept; 1.9·10⁻¹³ |
| 7 | Y_pn/Y_np = exp(η_p − η_n) | 10⁻¹² | 9.7·10⁻¹⁴; M1's η = κ_a B to the last bit |
| 8 | Reference points with 50 digits | 10⁻¹¹ | 6.2·10⁻¹⁴ (64 values) |
| 9 | All rates against the formulas | 10⁻⁷ | 7.1·10⁻¹⁰ (540 states) |
| 10 | Processor and card | no bit | none, in 22 200 values of the leakage and 107 568 of M1, each as C++ and as emulated kernels; hot stars on two levels: leakage 1 556 567 values, M1 1 888 343, none differs |
| 11 | Transparent gas, 10¹³ g/cm³ | 2 %, half at half the step | Y_e 0.10 %, energy 0.02 %; 0.21 % and 0.04 % at twice the step. Y_e falls from 0.3 to 0.2753, with one nucleon blocked to 0.2672 |
| 11 | Hot sphere, leakage | 6 %, 8 % | 3.3 %, 2.6 %, as with `"one"` |
| 12 | M1 | Y_e to 10⁻⁹; totals as before | kept at 10¹³, 3·10¹³ and 10¹⁴ g/cm³ (at 4·10¹⁴ the test found no weak equilibrium from its starting point, already with `"one"`, so that density was replaced); energy to 2·10⁻¹³, lepton number to 1.3·10⁻¹³ |

**Changed after a first run, before any criterion was judged met:** criterion 4 failed at first. In very thin matter the missing part is 10⁻¹² to 10⁻⁹, and the rounding of η_p − η_n was larger than that. The difference is now ln(Y_p/Y_n) plus the
difference of what degeneracy adds. The criterion was not touched.

**Told, without a criterion**
- *Y_e in the small runs.* Hot sphere with leakage to t = 0.2: the lepton number rises by 2.327·10⁻³ of itself with `"one"` and 2.373·10⁻³ with `"both"`, 2 % more. Hot box with M1 to t = 0.15: it falls by 8.738·10⁻³ and 8.736·10⁻³:
  probably because the radiation there is close to its equilibrium, which does not depend on the factors (not tested). Both runs use the tests' closed form and not a real table.
- *M1's absorption in weak equilibrium,* `"both"` over `"one"`: ν_e 0.96, 0.86, 0.74 and ν̄_e 0.85, 0.51, 0.002 at 10¹³, 3·10¹³ and 10¹⁴ g/cm³.
- *Balance of emission and absorption with a real table.* At 10¹⁴ g/cm³, 10 MeV, Y_e = 0.1 the ratio Y_pn/Y_np is 0.125 today and 0.038 with both. The ratio that belongs to SFHo's own degeneracies, exp((μ_p + Q − μ_n)/T), is 0.0017.
  Today's is 74 times too large, with both it is 23 times. The rest is the interaction of the nucleons, which ILEAS leaves out too (its appendix C). This concerns the leakage; M1 takes the emission from the absorption by Kirchhoff's law.
- *A hot star with SFHo at one instant,* 10 MeV, 1.31 solar masses, leakage, spacing 0.6 (and with a box of 0.3): the energy in ν_e changes by −0.7 % (−0.8 %), in ν̄_e by +2.2 % (+2.1 %), in ν_x not at all. The net lepton number that leaves,
  a difference of the two, changes by 11 % (8 %). With LS220 and 1.5 solar masses: −0.1 %, +0.6 %, and 9 % of the net number (49 % on the finer grid, where the two almost cancel). The luminosities themselves differ by 33 to 55 % between
  the two grids, so only these ratios say something.

## The table

Free rates and opacities (number) of the beta processes alone, all optical depths 0. ρ in g/cm³, T in MeV, κ_a in 1/cm, R in 1/(cm³ s), Q in MeV/(cm³ s). Made by `cargo run --release -p numerical-relativity --example neutrino_blocking [-- TABLE.h5]`.

With the SFHo table (`Hempel_SFHoEOS_rho222_temp180_ye60_version_1.1_20120817.h5`):

| ρ | T | Y_e | blocked | κ_a(ν_e) | κ_a(ν̄_e) | R_β(ν_e) | R_β(ν̄_e) | Q_β(ν_e) | Q_β(ν̄_e) |
|---|---|---|---|---|---|---|---|---|---|
| 1e10 | 2 | 0.3 | one | 1.766e-8 | 8.958e-9 | 3.534e35 | 3.258e33 | 3.936e36 | 3.262e34 |
| 1e10 | 2 | 0.3 | both | 1.883e-8 | 8.948e-9 | 3.530e35 | 3.474e33 | 3.932e36 | 3.478e34 |
| 1e12 | 5 | 0.1 | one | 1.145e-5 | 1.867e-6 | 3.113e39 | 1.186e37 | 9.397e40 | 2.967e38 |
| 1e12 | 5 | 0.1 | both | 1.211e-5 | 1.801e-6 | 3.004e39 | 1.255e37 | 9.066e40 | 3.139e38 |
| 1e13 | 5 | 0.1 | one | 1.082e-6 | 1.867e-5 | 9.613e41 | 3.120e35 | 4.630e43 | 7.801e36 |
| 1e13 | 5 | 0.1 | both | 1.171e-6 | 1.317e-5 | 6.783e41 | 3.378e35 | 3.267e43 | 8.445e36 |
| 1e13 | 10 | 0.3 | one | 4.876e-5 | 2.240e-4 | 2.025e43 | 1.279e38 | 1.540e45 | 6.397e39 |
| 1e13 | 10 | 0.3 | both | 6.388e-5 | 2.034e-4 | 1.838e43 | 1.676e38 | 1.398e45 | 8.381e39 |
| 1e14 | 10 | 0.1 | one | 1.914e-5 | 7.468e-4 | 4.373e44 | 4.399e37 | 4.471e46 | 2.199e39 |
| 1e14 | 10 | 0.1 | both | 1.987e-5 | 2.354e-4 | 1.378e44 | 4.564e37 | 1.409e46 | 2.282e39 |
| 1e14 | 20 | 0.06 | one | 1.976e-2 | 1.792e-3 | 1.748e44 | 1.429e42 | 2.092e46 | 1.430e44 |
| 1e14 | 20 | 0.06 | both | 2.048e-2 | 1.136e-3 | 1.108e44 | 1.482e42 | 1.326e46 | 1.482e44 |
| 1e14 | 10 | 0.55 | one | 1.933e-9 | 1.448e-3 | 1.337e46 | 4.426e33 | 2.258e48 | 2.213e35 |
| 1e14 | 10 | 0.55 | both | 1.079e-9 | 2.623e-3 | 2.421e46 | 2.472e33 | 4.090e48 | 1.236e35 |
| 5e14 | 30 | 0.1 | one | 8.697e-2 | 3.360e-2 | 3.994e46 | 7.932e42 | 8.267e48 | 1.190e45 |
| 5e14 | 30 | 0.1 | both | 9.014e-2 | 1.103e-2 | 1.311e46 | 8.222e42 | 2.712e48 | 1.233e45 |

With the closed form of the tests (nucleons not degenerate in the table's place, so `"one"` is the free fraction for both):

| ρ | T | Y_e | blocked | κ_a(ν_e) | κ_a(ν̄_e) | R_β(ν_e) | R_β(ν̄_e) | Q_β(ν_e) | Q_β(ν̄_e) |
|---|---|---|---|---|---|---|---|---|---|
| 1e10 | 2 | 0.3 | one | 1.885e-8 | 8.958e-9 | 3.508e35 | 3.507e33 | 3.905e36 | 3.510e34 |
| 1e10 | 2 | 0.3 | both | 1.884e-8 | 8.948e-9 | 3.504e35 | 3.505e33 | 3.901e36 | 3.509e34 |
| 1e12 | 5 | 0.1 | one | 1.217e-5 | 1.867e-6 | 3.109e39 | 1.262e37 | 9.383e40 | 3.157e38 |
| 1e12 | 5 | 0.1 | both | 1.212e-5 | 1.801e-6 | 3.000e39 | 1.257e37 | 9.052e40 | 3.144e38 |
| 1e13 | 5 | 0.1 | one | 1.215e-6 | 1.867e-5 | 9.600e41 | 3.503e35 | 4.623e43 | 8.757e36 |
| 1e13 | 5 | 0.1 | both | 1.175e-6 | 1.317e-5 | 6.774e41 | 3.388e35 | 3.262e43 | 8.470e36 |
| 1e13 | 10 | 0.3 | one | 6.660e-5 | 2.240e-4 | 2.023e43 | 1.748e38 | 1.538e45 | 8.740e39 |
| 1e13 | 10 | 0.3 | both | 6.397e-5 | 2.034e-4 | 1.836e43 | 1.679e38 | 1.396e45 | 8.395e39 |
| 1e14 | 10 | 0.1 | one | 2.151e-5 | 7.468e-4 | 4.373e44 | 4.942e37 | 4.470e46 | 2.471e39 |
| 1e14 | 10 | 0.1 | both | 1.987e-5 | 2.354e-4 | 1.378e44 | 4.566e37 | 1.409e46 | 2.283e39 |
| 1e14 | 20 | 0.06 | one | 2.097e-2 | 1.792e-3 | 1.749e44 | 1.516e42 | 2.093e46 | 1.517e44 |
| 1e14 | 20 | 0.06 | both | 2.048e-2 | 1.136e-3 | 1.109e44 | 1.481e42 | 1.327e46 | 1.481e44 |
| 1e14 | 10 | 0.55 | one | 1.934e-9 | 4.107e-3 | 3.790e46 | 4.429e33 | 6.403e48 | 2.214e35 |
| 1e14 | 10 | 0.55 | both | 1.080e-9 | 2.623e-3 | 2.421e46 | 2.473e33 | 4.090e48 | 1.237e35 |
| 5e14 | 30 | 0.1 | one | 9.748e-2 | 3.360e-2 | 3.992e46 | 8.893e42 | 8.261e48 | 1.334e45 |
| 5e14 | 30 | 0.1 | both | 9.020e-2 | 1.103e-2 | 1.310e46 | 8.229e42 | 2.711e48 | 1.235e45 |

**Two points checked by hand,** from the formulas of the papers in a separate calculation with exact Fermi integrals (the program uses the fits of Takahashi et al. 1978), SFHo's chemical potentials and Y_e = 0.1. Example, 10¹⁴ g/cm³ and 10 MeV:
B6 gives η_n = 2.4985 and η_p = −0.7742; Y_np = (0.2 − 1)/(e^{−3.2728} − 1) = 0.8315 (A13); Y_pn = e^{−3.2728} · 0.8315 = 0.0315 (A14). Today Y_pn is 0.1 and, from SFHo's degeneracies, Y_np = 0.8013.

| ρ, T | blocked | κ_a(ν_e) | κ_a(ν̄_e) | R_β(ν_e) | R_β(ν̄_e) | Q_β(ν_e) | Q_β(ν̄_e) |
|---|---|---|---|---|---|---|---|
| 10¹⁴, 10 | one | 1.915e-5 | 7.468e-4 | 4.373e44 | 4.399e37 | 4.471e46 | 2.199e39 |
| 10¹⁴, 10 | both | 1.987e-5 | 2.354e-4 | 1.378e44 | 4.564e37 | 1.409e46 | 2.282e39 |
| 10¹³, 5 | one | 1.082e-6 | 1.867e-5 | 9.613e41 | 3.120e35 | 4.630e43 | 7.801e36 |
| 10¹³, 5 | both | 1.172e-6 | 1.317e-5 | 6.783e41 | 3.378e35 | 3.267e43 | 8.445e36 |

They agree with the program to 0.1 % or better, the size of the fits' error.

## If it became the default

- Every run with neutrinos and matter above about 10¹² g/cm³ changes, with leakage and with M1, and with a real table also thinner matter by some per cent. The runs of `verification/frontier-bns` were made with `"one"`; files with `defaults = "0.16"` would keep it.
- In the code: `.or_word("both")` with a row "before 0.17: one" in `solver/src/hydro/neutrinos/piece.rs`, and `both_nucleons: true` in `Leakage::default()`. The second moves the tests that use the default directly.
- `solver/tests/reference_points/neutrinos.txt`: its degenerate points take degeneracies that do not belong to an ideal gas at their density. The ignored test `both_nucleons_are_blocked_in_degenerate_matter` therefore cannot pass with `"both"`, and new points would be needed.
- Before that, by the rule of D103: a score against today's method, a merger with both, and a real card.
