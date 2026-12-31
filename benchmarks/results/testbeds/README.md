# The testbeds: what the runs showed

These results stood in the guide's page [Standard benchmarks](../../../docs/guide/src/benchmarks.md), which now says what to look for in your own runs. The criteria and verdicts are in [`verification/ten-checks`](../../../verification/ten-checks/README.md),
[`new-checks-0.15`](../../../verification/new-checks-0.15/README.md) and [`blind-checks-0.15`](../../../verification/blind-checks-0.15/results/README.md); the tables of the full matrix are in [summary.md](summary.md).

- **Robust stability: the noise does grow.** No run crashes and the growth is not exponential, but without damping and
  dissipation the error of γ_xx rises from 1.4·10⁻⁹ at t = 10 to 1.6·10⁻⁶ at t = 1000 (Z4c, ρ = 1), eleven-fold between
  t = 500 and 1000 alone. The constraint norms stay small meanwhile, so look at the `error` column. The cause, shown at
  ρ = 1, is [the algebraic constraints](../../../docs/guide/src/benchmarks.md#the-algebraic-constraints). The check fails without the option that imposes them and passes with it.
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
  The Einstein Toolkit (ET_2026_05) does the same with the plain wave of A = 0.1: its lapse is below 0.5 everywhere first at t = 141.00, ours with BSSN at 142.50, on 200 points; [1.75 apart was allowed](https://github.com/ncnielsen/roemer/blob/73b3ee9b/verification/side-by-side/gauge-wave/PLAN_collapse.md).
  So the collapse is no fault of Roemer alone. It does not show that the exact wave collapses, or that either code is right there.
  On a finer grid (ρ = 8) the waves converge to the independent program's solution, but a wave of A = 0.03 is still 3.4 % (plain) and 3.7 % (shifted) of its size away after 666 crossing times; that check, which allows 2 %, fails too.
- **Collapsing Gowdy** converges at fourth order to the exact solution, with Z4c and with CCZ4: this check passes, at resolutions that had not been computed before (ρ = 3, 6, 8;
  `verification/blind-checks-0.15/results/README.md`). An earlier check against Daverio et al. failed: Z4c's errors are 2.0 to 2.6 times those that they print for
  "Z4c", where 2 was allowed. But [their Z4c is another system](../../../docs/guide/src/benchmarks.md#which-z4c). CCZ4's errors are 1.3 to 1.4 times theirs.

A run that lives to t = 1000 is not yet accurate: at ρ = 1 and A = 0.1 the error of the gauge wave is then larger than the wave.

## The algebraic constraints imposed after every step

The short runs converge at fourth order with the option as they do without it, for all four formulations (`solver/tests/convergence_algebraic.rs`).
In the long run the noise then grows only linearly or less: without damping and dissipation the error of γ_xx at t = 1000 is 2.7·10⁻⁸ instead of 1.6·10⁻⁶ (Z4c, ρ = 1), and between
t = 500 and 1000 it grows at most two-fold instead of eleven-fold, at ρ = 1, 2 and 4, with Z4c and CCZ4. In new runs with three samples of the noise the test meets all its criteria with the option, and misses eight without it (`verification/new-checks-0.15/README.md`). The other failures named above stay as they are with the option: expanding
Gowdy ends at the same times, the gauge waves in the puncture gauge behave the same, and the errors of collapsing Gowdy change by 3 % at most (`verification/algebraic-constraints/README.md`).
