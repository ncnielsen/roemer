# Standard benchmarks

How do you know an evolution code is right? One good way is to run the problems everyone else runs, where
the answers are known. The community "Apples with Apples" testbeds (Alcubierre et al., *Toward standard testbeds for
numerical relativity*, Class. Quantum Grav. 21, 589 (2004)) compare evolution codes on simple
problems with known answers: a periodic channel x ∈ [0, 1) of 50ρ points, ρ = 1, 2, 4, run for
1000 crossing times. `roemer` runs all of them as specified, so you can check the results yourself:

| Test | Data | Gauge (as specified) | Time step | What it checks |
|---|---|---|---|---|
| `robust-stability` | flat space + noise ±10⁻¹⁰/ρ² in every field | harmonic slicing, zero shift | dx/2 | no exponential growth |
| `linear-wave` | γ_yy = 1 + b, γ_zz = 1 − b, b = 10⁻⁸ sin 2π(x − t) | lapse 1, zero shift | dx/4 | error against the exact wave |
| `gauge-wave-0.01`, `gauge-wave-0.1` | flat space in coordinates with H = 1 + A sin 2π(x − t) | harmonic slicing, zero shift | dx/4 | error, constraints, crash time |
| `gowdy-expanding` | polarized Gowdy cosmology from t = 1 | exact lapse t^(−1/4)e^(λ/4) prescribed, zero shift | dx/4 | relative error of γ, crash time |
| `gowdy-collapsing` | the same toward the singularity, from the 20th zero of J₀(2πt) | harmonic slicing from lapse 1, zero shift | dx/4 | relative error of γ, constraints |
| `shifted-gauge-wave-0.01`, `-0.1` | the same with a shift: ds² = −H dt² + 2(H−1)dt dx + (2−H)dx² + …, H = 1 − A sin 2π(x − t) | harmonic slicing, harmonic shift | dx/4 | error, constraints, crash time |

```sh
roemer testbed gauge-wave-0.01 --rho 1,2,4 --t-end 1000 --every 10 --out results
roemer testbed robust-stability --gauge puncture --ko 0.02 --kappa1 0.02 --out results
```

You can vary the setup with these options:
- `--gauge puncture` replaces the specified gauge with 1+log slicing and the Gamma driver;
  `--gauge puncture-ch` uses the driver coefficient 1, as Cao & Hilditch (Phys. Rev. D 85, 124032,
  2012) ran Z4c.
- `--scheme z4c|ccz4|z4cc|bssn` chooses the formulation (default Z4c; see below).
- `--ko` sets the Kreiss–Oliger dissipation σ, normalised as σ/(64 dx) times the 7-point stencil
  (sixth difference), the normalisation of Daverio et al.; stable for 0 ≤ σ ≤ 2/C with Courant factor C.
- `--kappa1` sets the constraint damping κ₁.
- `--impose-algebraic-constraints true` imposes det γ̃ = 1 and tr Ã = 0 after every step ([below](#with-the-algebraic-constraints-imposed));
  the output's name then has `_imposed`.

## Settings that matter

If you run these tests yourself, the dissipation strength is the setting to watch, because it decides several
of them. With weak dissipation (σ = 0.02) the gauge waves fail. The reason is that the harmonic gauge wave has growing, constraint-satisfying modes of the equations
themselves (Babiuc, Szilágyi & Winicour 2006), and with too little dissipation a numerical instability
grows on top, faster at higher resolution. To get settings that work, follow the comparison paper of Daverio, Dirian & Mitsou
(arXiv:1810.12346), which uses σ = 1 for the gauge waves and σ = 0.05 for Gowdy, with κ = 1:

```sh
roemer testbed gauge-wave-0.1 --rho 1,2 --t-end 1000 --ko 1 --kappa1 1 --scheme ccz4 --out results
```

With these settings the A = 0.01 gauge wave converges at 4th order to t = 1000 with Z4c and CCZ4, and
the A = 0.1 gauge wave passes with damped CCZ4 (as in the paper) and, at ρ ≥ 2, with damped Z4c.
`benchmarks/runs/testbeds/run_paper_settings.sh` runs the whole matrix this way.

## CCZ4 and Z4cc

Z4c is the default formulation, but there are two others you can switch to. `Z4cParams::formulation` (run files:
`[evolution] formulation = "ccz4"`) selects the covariant conformal Z4 system (CCZ4, Alic et al. 2012) or the hybrid
Z4cc (Daverio et al.) instead of Z4c. All three evolve the same variables, so initial data, output and the
GPU layout are the same; what differs is the constraint terms they keep. Where the Z4 constraints hold (Θ = 0, Γ̂ = Γ̃) they give the Z4c right-hand side to
round-off, and they damp Θ and Z at the rates of the damped Z4 equations (both are tests in the
repository). Damping follows Alic et al.: −κ₁(2 + κ₂)Θ in the Θ equation.

## BSSN

There's a fourth formulation, BSSN (`--scheme bssn`, run files `[evolution] formulation = "bssn"`), mainly so that you can
compare with published runs that used it. It is the moving-puncture BSSN in its χ form, as Brügmann et al. 2008
(Phys. Rev. D 77, 024027, Sec. II) wrote it down: the same variables with Θ held at zero, no constraint damping,
and Γ̃ⁱ computed from the conformal metric wherever it appears undifferentiated. Compared with Z4c, that leaves
three differences: no Θ, no damping terms, and the computed Γ̃ⁱ in one term of the Ricci tensor. A test in the
repository checks that these are the only ones. So `--kappa1` does nothing with BSSN.

On the testbeds BSSN behaves as BSSN is known to: the short runs converge at fourth order like Z4c, but the gauge
waves fail sooner than with Z4c, and dissipation helps less. With robust stability the Hamiltonian constraint grows
linearly with BSSN, at the same rate at every resolution, while Z4c's stays small. That is not an exponential
instability, and it comes from the test's noise, not from the evolution: the random noise breaks the algebraic
constraints det γ̃ = 1 and Ã trace-free, and in BSSN such a violation doesn't propagate away (a constant trace of Ã
makes det γ̃ drift linearly). Data that satisfy the two algebraic constraints at t = 0 show no growth. Brügmann et al.
impose these constraints at every step; Roemer does not, in BSSN as in Z4c.

Back to the testbeds: each run writes `<test>_<gauge>_rho<ρ>.csv` with columns
`t, H_linf, H_l2, M_linf, M_l2, error, alpha_min, alpha_max`, and a `.provenance.txt` file with
the settings. A run that becomes non-finite stops and reports the time: the paper's "or until
the code crashes". The data vary along x only, so the channel is one point wide in y and z.
That's a shortcut, but a safe one: it gives results computationally equivalent (identical to the last bit) to those of the specified 3 × 3 cross-section (a
test in the repository proves it).

To run them from the library instead, use `numerical_relativity::spacetime::testbeds::{Testbed, TestbedRun, run}`.

## With the algebraic constraints imposed

An option, off by default, imposes det γ̃ = 1 and tr Ã = 0 after every step (`--impose-algebraic-constraints true`; run files: `[evolution]
impose_algebraic_constraints = true`, explained in [Run files](run-files.md); in code, `Z4cParams::with_impose_algebraic_constraints(true)`). It matters most for
data that violate the two on purpose, as the robust-stability test's noise does:

```sh
roemer testbed robust-stability --rho 1,2,4 --impose-algebraic-constraints true --out results
```

The short runs converge at fourth order with the option as they do without it, for all four formulations (`solver/tests/convergence_algebraic.rs`).
What it changes in the long runs is in `verification/algebraic-constraints`.

## Results

The results, compared with the published ones (Alcubierre et al. 2004; Daverio, Dirian & Mitsou 2018), are on
[Spacetime benchmarks](https://numericalsolution.com/verification/spacetime-benchmarks.html). The full matrix is run by
`benchmarks/runs/testbeds/run_all.sh` and summarised by `benchmarks/tools/testbeds.py`.
