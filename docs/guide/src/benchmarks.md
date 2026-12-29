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
- `--kappa1` sets the constraint damping κ₁; `--divide-by-lapse true` puts κ₁/α in its place
  ([constraint damping](run-files.md)). A damping too strong for the time step gives a warning, once.
- `--impose-algebraic-constraints true` imposes det γ̃ = 1 and tr Ã = 0 after every step ([below](#with-the-algebraic-constraints-imposed));
  the output's name then has `_imposed`.
- `--ricci-gamma from_metric` (Z4c only) takes the published form of one term of the Ricci tensor ([run files](run-files.md)); the output's name then has
  `_ricci-from-metric`.
- `--dissipation-weight sqrt_chi`, with `--ko`, multiplies the dissipation by √χ at each point ([Run files](run-files.md));
  the output's name then has `_weighted`.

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

## What to expect, and what fails

Judged against criteria taken from the published runs, not every test passes. Know these four before you read your own output:

- **Robust stability: the noise does grow.** No run crashes and the growth is not exponential, but without damping and
  dissipation the error of γ_xx rises from 1.4·10⁻⁹ at t = 10 to 1.6·10⁻⁶ at t = 1000 (Z4c, ρ = 1), eleven-fold between
  t = 500 and 1000 alone. The constraint norms stay small meanwhile, so look at the `error` column. The cause, shown at
  ρ = 1, is the algebraic constraints ([below](#the-algebraic-constraints)). The check fails without the option that imposes them and passes with it.
- **Expanding Gowdy ends early.** The runs stop being finite at t = 12 to 14 with the specified exact lapse (Gowdy time, which starts
  at 1; the output counts from 0), and are useless a little before. They end at t = 14, 16 and 17 (ρ = 1, 2, 4)
  with the algebraic slicing of Daverio et al., whose own runs reach t = 26 to 28 at ρ = 2 and 4. Until t = 10 the errors with that slicing are smaller than theirs. With `--every 10` the last line written is
  much earlier than the end; use `--every 1` to see it. The cause is the constraint damping: its rate is 2κ₁α, α grows as e^(t/2),
  and the run ends where rate × time step passes the limit of RK4, 2.785. `roemer testbed` stops there and says so. With
  `--divide-by-lapse true` the rate no longer grows: with κ₁ = 1 at ρ = 1 the command's prescribed lapse takes the run past t = 14 instead of 11, and the algebraic slicing (`solver/examples/ten_checks_diagnosis.rs`) to t = 31 to 39. They are
  not accurate that long: at ρ = 2 the relative error of Z4c is 2 % at t = 23 and 90 % at t = 37. The Z4c runs end where χ falls below 10⁻⁶, the smallest value the
  evolution uses. The check fails with this option too (`verification/new-checks-0.15/README.md`).
- **Gauge waves in the puncture gauge.** `--gauge puncture-ch` does not drive the wave to flat space, which is what Cao & Hilditch report of theirs. The results
  differ, and we do not know why. An independent program (flat space, 1+log slicing only) agrees with ours: the wave in the lapse
  survives. It also steepens, the faster the larger it is: at A = 0.1 it is smooth to t ≈ 95 and most likely becomes singular about
  t = 105 to 110. After that no grid follows it, and in our runs the lapse falls to zero everywhere at t ≈ 130 to 140, at every
  resolution. Such a run goes on to t = 1000 without an error message, so check `alpha_max`. The check fails.
  The Einstein Toolkit (ET_2026_05) does the same with the plain wave of A = 0.1: its lapse is below 0.5 everywhere first at t = 141.00, ours with BSSN at 142.50, on 200 points; 1.75 apart was allowed ([the numbers](https://github.com/ncnielsen/roemer/blob/73b3ee9b/verification/side-by-side/gauge-wave/PLAN_collapse.md)).
  So the collapse is no fault of Roemer alone. It does not show that the exact wave collapses, or that either code is right there.
  On a finer grid (ρ = 8) the waves converge to the independent program's solution, but a wave of A = 0.03 is still 3.4 % (plain) and 3.7 % (shifted) of its size away after 666 crossing times; that check, which allows 2 %, fails too.
- **Collapsing Gowdy** converges at fourth order to the exact solution, with Z4c and with CCZ4: this check passes, at resolutions that had not been computed before (ρ = 3, 6, 8;
  `verification/blind-checks-0.15/results/README.md`). An earlier check against Daverio et al. failed: Z4c's errors are 2.0 to 2.6 times those that they print for
  "Z4c", where 2 was allowed. But [their Z4c is another system](#which-z4c). CCZ4's errors are 1.3 to 1.4 times theirs.

A run that lives to t = 1000 is not yet accurate: at ρ = 1 and A = 0.1 the error of the gauge wave is then larger than the wave.

## Which Z4c

Papers use the name Z4c for more than one system. This solver has the one of Cao & Hilditch (2012); their step that imposes
the algebraic constraints is [an option](#with-the-algebraic-constraints-imposed). The "Z4c" of Daverio, Dirian & Mitsou (their equations with s = 1, c = 0) treats the constraints differently:

| equation | this solver, as Cao & Hilditch | Daverio et al., s = 1, c = 0 |
|---|---|---|
| ∂ₜΓ̃ⁱ, damping | −2ακ₁(Γ̃ⁱ − Γ̃ⁱ_d) | none |
| ∂ₜΘ, damping (κ₂ = 0) | −2ακ₁Θ | −ακΘ |
| ∂ₜΘ, other terms | none with KΘ | −αKΘ |
| ∂ₜÃᵢⱼ | α(K̂ + 2Θ)Ãᵢⱼ | αK̂Ãᵢⱼ |
| ∂ₜΘ, terms with Zⁱ = ½(Γ̃ⁱ − Γ̃ⁱ_d) | only through the Ricci tensor | + Zⁱ(α∂ᵢχ − χ∂ᵢα) |
| Ricci tensor, Γ̃ without a derivative | Γ̃ⁱ | Γ̃ⁱ_d |

Γ̃ⁱ is the evolved variable, Γ̃ⁱ_d the one computed from the conformal metric, and α the lapse. The terms agree when the
constraints hold, but the errors do not. So you can't compare the size of an error of `--scheme z4c` with that paper's Z4c curves.
You can compare its order, and you can compare CCZ4.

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
makes det γ̃ drift linearly). Data that satisfy the two algebraic constraints at t = 0 show no growth.

## The algebraic constraints

Brügmann et al. impose det γ̃ = 1 and tr Ã = 0 at every step, and so do many codes; Roemer does so only on
request ([below](#with-the-algebraic-constraints-imposed)). With BSSN a violation shows in the Hamiltonian constraint. With Z4c and CCZ4 that constraint stays small, but the metric
error of the robust-stability test grows all the same. In a trial run at ρ = 1 that imposed both after every step, the error at
t = 1000 was 2.7·10⁻⁸ instead of 1.6·10⁻⁶ and grew linearly. The test's noise breaks these constraints on purpose.

Back to the testbeds: each run writes `<test>_<gauge>_rho<ρ>.csv` with columns
`t, H_linf, H_l2, M_linf, M_l2, error, alpha_min, alpha_max`, and a `.provenance.txt` file with
the settings. A run that becomes non-finite stops and reports the time: the paper's "or until
the code crashes". The data vary along x only, so the channel is one point wide in y and z.
That's a shortcut, but a safe one: it gives results computationally equivalent (identical to the last bit) to those of the specified 3 × 3 cross-section (a
test in the repository proves it).

To run them from the library instead, use `spacetime::testbeds::{Testbed, TestbedRun, run}`, an [internal module](library.md#what-you-can-rely-on).

## With the algebraic constraints imposed

An option, off by default, imposes det γ̃ = 1 and tr Ã = 0 after every step (`--impose-algebraic-constraints true`; run files: `[evolution]
impose_algebraic_constraints = true`, explained in [Run files](run-files.md); in code, `Z4cParams::with_impose_algebraic_constraints(true)`). It matters most for
data that violate the two on purpose, as the robust-stability test's noise does:

```sh
roemer testbed robust-stability --rho 1,2,4 --impose-algebraic-constraints true --out results
```

The short runs converge at fourth order with the option as they do without it, for all four formulations (`solver/tests/convergence_algebraic.rs`).
In the long run the noise then grows only linearly or less: without damping and dissipation the error of γ_xx at t = 1000 is 2.7·10⁻⁸ instead of 1.6·10⁻⁶ (Z4c, ρ = 1), and between
t = 500 and 1000 it grows at most two-fold instead of eleven-fold, at ρ = 1, 2 and 4, with Z4c and CCZ4. In new runs with three samples of the noise the test meets all its criteria with the option, and misses eight without it (`verification/new-checks-0.15/README.md`). The other failures named above stay as they are with the option: expanding
Gowdy ends at the same times, the gauge waves in the puncture gauge behave the same, and the errors of collapsing Gowdy change by 3 % at most (`verification/algebraic-constraints/README.md`).

## Results

The results, compared with the published ones (Alcubierre et al. 2004; Daverio, Dirian & Mitsou 2018), are on
[Spacetime benchmarks](https://numericalsolution.com/verification/spacetime-benchmarks.html). The full matrix is run by
`benchmarks/runs/testbeds/run_all.sh` and summarised by `benchmarks/tools/testbeds.py`.
