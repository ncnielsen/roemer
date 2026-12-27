# Both nucleons slow the beta processes: plan and criteria, written before the program

Written 27 December 2026 (decision D127). A candidate improvement by the rule of D103: a switch, off by default. The criteria are committed before the program is written and are not moved afterwards; a missed one is reported as missed.

## The question

In dense matter protons and neutrons are degenerate. A reaction that turns one into the other finds many of the final states taken, and it is slower. Ruffert, Janka & Schäfer 1996 count that for both nucleons (A13 and A14).
Roemer counts one: for Y_e < ½ the neutron that absorbs, for Y_e > ½ the proton. It takes the degeneracies from the table of the equation of state.
How large is the difference, and does the program do what the papers say when both are counted?

## What the papers say

Read in their own sources, on 27 December 2026.

- **Ruffert, Janka & Schäfer 1996** (A&A 311, 532, [arXiv:astro-ph/9509006](https://arxiv.org/abs/astro-ph/9509006)), appendix A, for Y_n = 1 − Y_e and Y_p = Y_e:
  Y_np = (2 Y_e − 1)/(exp(η_p − η_n) − 1) (A13) and Y_pn = exp(η_p − η_n) Y_np (A14). η_p and η_n are "without rest masses" (text at A5).
  Y_np stands in the absorption of ν_e on neutrons (A11) and the emission of ν̄_e (B2), Y_pn in the absorption of ν̄_e on protons (A12) and the emission of ν_e (B1).
- **Ardevol-Pulpillo et al. 2019** (ILEAS, [arXiv:1808.00006](https://arxiv.org/abs/1808.00006)), appendix B: the same two factors (B4, B5; the second written as (Y_p − Y_n)/(1 − exp(η_n − η_p))), and the degeneracies from
  n_N = 4π/(hc)³ (2 m_N c² T)^{3/2} F_{1/2}(η_N) (B6). Section 2.2: with the chemical potentials of a modern equation of state the factors become "either negative or bigger than unity"; those of the ideal gas "are used only for the computation of the nucleon blocking factors".

So the degeneracies of the neutrinos (A5) and the factors of scattering (A8) stay as they are.

## What the papers leave open, and what is done

1. **The mass in B6.** "m_N" may mean two masses. With two, A13 has a pole near Y_e = ½: its numerator vanishes at Y_e = ½ and its denominator at a Y_e that is 0.0005 less. A13 is the integral over the momenta of f_n (1 − f_p), and that holds for one common mass only.
   So both nucleons get the mean mass, 938.919 MeV. Each mass is off by 0.07 %.
2. **How B6 is solved for η** is not said. Here: a formula fitted to the integral, with an error of η below 10⁻⁹, tested against the integral.
3. **Y_n and Y_p.** Ruffert et al. take 1 − Y_e and Y_e (all matter dissociated), ILEAS the free nucleons of the table. Roemer's beta processes use the first already; that stays.

## The switch

`[neutrinos] nucleon_blocking = "one"` (default, what every version so far does) or `"both"`, for the leakage and for M1. It is refused where the beta processes are switched off. In the library: `Leakage::both_nucleons`.

## Criteria

| | What | Criterion |
|---|---|---|
| 1 | Switched off | Every stored reference and digest stays. No value of a run changes |
| 2 | B6 solved for η | against the integral F_{1/2} by quadrature, η from −25 to 400: error below 10⁻⁹ |
| 3 | The factors | against ∫ f_n (1 − f_p) d³p and ∫ f_p (1 − f_n) d³p by quadrature, at densities from 10⁸ to 10¹⁵ g/cm³, 1 to 50 MeV, Y_e from 0.03 to 0.6, also ½ and its neighbourhood: relative difference below 10⁻⁷ (where the factor is above 10⁻²⁰⁰) |
| 4 | Not degenerate | the factors tend to 1 − Y_e and Y_e. The missing part is n_p/(2^{3/2} n_Q) for neutrons and n_n/(2^{3/2} n_Q) for protons, n_Q = 4π Γ(3/2)/(hc)³ (2 m c² T)^{3/2}, to 1 % where it is below 10⁻³. All rates and opacities equal today's to twice that part |
| 5 | Strongly degenerate | for Y_e < ½, Y_np → 1 − 2 Y_e and Y_pn → (1 − 2 Y_e) exp(η_p − η_n), to 10⁻⁶ where η_n − η_p > 20; for Y_e > ½ the reverse |
| 6 | Bounds and symmetry | 0 ≤ Y_np ≤ 1 − Y_e, 0 ≤ Y_pn ≤ Y_e, and Y_np(Y_e) = Y_pn(1 − Y_e) to 10⁻⁹ |
| 7 | Balance of emission and absorption | Y_pn/Y_np = exp(η_p − η_n) to 10⁻¹² (the relation of ξ_np and ξ_pn in appendix C of ILEAS), at every state of 3 above 10⁻²⁰⁰. Today it does not hold; by how much is told. With M1, η = κ_a B to the last bit, as before |
| 8 | A paper's formula with 50 digits | the stored reference points of the leakage in degenerate matter hold both factors, with degeneracies that are given. A13 and A14 as programmed, at those degeneracies, times today's rates: the opacities and rates that today are left out agree to 10⁻¹¹ |
| 9 | All rates | against Ruffert et al. written out a second time, with both factors by the quadrature of 3: below 10⁻⁷ |
| 10 | Processor and card | the device functions of the leakage and of M1 as C++ and as emulated kernels: no bit differs, for both values of the switch. Hot stars with leakage and with M1 on two levels, emulated, with `"both"`: no value differs |
| 11 | Leakage in a run | a dense transparent gas (10¹³ g/cm³, 5 MeV) in one box follows the one-zone equations with the rates of 9 to 2 %, with half the error at half the step, in Y_e and energy. Its Y_e falls slower than with `"one"`. In the hot sphere on two levels, what the matter loses equals what the neutrinos carry, to the limits that the present test has (6 % and 8 %) |
| 12 | M1 in a run | matter and trapped radiation in weak equilibrium stay there with `"both"` as with `"one"` (Y_e to 10⁻⁹): the equilibrium does not depend on the factors. Energy, momentum and lepton number are kept as in the present test. How Y_e changes in the hot box with both values is told, without a criterion |

**No criterion, but told:** how far emission and absorption of the averaged rates balance. The averages of Ruffert et al. do not balance exactly even with both factors: they leave Q out of the leptons' energies, which alone gives a factor exp(−Q/T).
And with a real table the neutrinos' equilibrium comes from the table and the factors from the ideal gas (ILEAS, appendix C).

**The table for the Author:** rates of today and with both factors at eight points of density, temperature and Y_e, in the units of the papers, two of them checked by hand from the formulas.

**Not part of this:** another score by D103 (it needs a comparison with another method's numbers and the votes, by somebody who may read them), a run of a merger, a real card, and a change of the default.
