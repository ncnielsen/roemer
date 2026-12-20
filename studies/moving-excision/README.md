# Moving excision through a binary's merger

A numerical-methods study (roadmap item 2n-b): develop and test a way of excising moving black holes on roemer's Cartesian
grids that stays stable and accurate through a binary's merger, in generalized harmonic form (plain general relativity first,
scalar–Gauss–Bonnet afterwards).

**Status:** stages 0, 1, 2a and 2b done, 20 Dec 2026; **stage 2c (the last round) coded, predictions committed, judged runs on the 32-thread machine**; after gate 2c the rule is binding (no further rounds). **Gate 2b (by the Author's rule): the fallback (comoving
shells)**, as at gate 2a. On finer grids (M/12, M/16, M/24) the cubic normal-direction ghost fill (E1c) is stable at
both speeds and converges at order 3.3–3.4 at rest, but moving at up to 0.3 its finest-pair order on the energy norm is
2.5–2.9 (the error added at peak speed, where points are uncovered fastest); the fill along the true normal with
interpolation (E4, after Yo, Baumgarte & Shapiro) is unstable on every grid within 1–4M, as is every variant of it above
first order in trials. East & Ripley 2021 do not describe a normal fill (their text, read from the TeX source). Earlier,
stage 2a: the staircase with one-sided stencils (E3) blows up on every grid; E1q converges at 1.5–2.1.

- Plan: [`docs/plan.md`](docs/plan.md) — the three problems (outflow on a moving jagged surface, uncovered points, the
  merger's topology change), the success criteria C1–C3 fixed before any test, stages 0–4 with gates, the fallback
  (comoving spherical shells).
- Software it builds on: `spacetime::gh` and its excision (0.11: holes at rest and slowly moving).

- Stage 0: [`docs/literature_check_2026-12-19.md`](docs/literature_check_2026-12-19.md) — no proof of stability for a moving
  jagged excision exists, and fill methods have been compared only by experiment; fill orders in use range from first to
  fourth; a recent hybrid (a comoving shell that fills a Cartesian band, arXiv:2612.12985).
- Stage 2c (the last round): [`results/stage2c/README.md`](results/stage2c/README.md), runner `examples/stage2c.rs`, runs
  `results/stage2c/run_all.sh`, analysis `tools/stage2c_orders.py` — E5 (the solver's copies of the time derivatives along
  Kerr's ingoing null direction, adapted to the scalar and to the motion), F3' (quartic fill of uncovered points along the
  null direction), E1c + F3', E5, E5 + F3', and the hole-frame copy E5h (± F3'); design trials at M/12; predictions
  committed before the judged runs.
- Stage 2b: [`results/stage2b/README.md`](results/stage2b/README.md), runner `examples/stage2b.rs`, analysis
  `tools/stage2b_orders.py` — E1c on M/12, M/16, M/24 and E4 (fill along the true normal, interpolated), at rest and
  moving; design trials of E4; predictions committed before the runs.
- Stage 2a: [`results/stage2a/README.md`](results/stage2a/README.md), code in `src/` and `examples/stage2a.rs` (crate
  `moving-excision`), analysis `tools/stage2a_orders.py` — a massless scalar field on Kerr–Schild a = 0.7 with an exact
  stationary solution, closures E1q, E1c, E3, three grids, to 200M; predictions committed before the runs.
- Stage 1: [`results/stage1/README.md`](results/stage1/README.md), tools in `tools/` — the outflow sets (single holes,
  a binary), the 1D period-map analysis of moving excision with fills F1–F3, the spacing and its cost on the RTX 4090.
  Side findings: the GH second-order closure is unstable at an outflow surface where the shift exceeds light speed (cure:
  the ββ term as a product of first differences next to the mask); superposed boosted Kerr–Schild data are not
  Lorentzian between the holes (r₁r₂ < 16M² on the axis), so P4 and R6 need another background.


**Gate 1 review (2026-12-19 16:39):** supported with conditions — the per-axis outflow set (M1) is empty for Kerr a ≳ 0.15, confirmed independently; but item 3's closure instability is withdrawn (an artefact of the test window's far end), and item 2 is reworded (with a per-hole lapse the superposed binary metric is Lorentzian and an M1 mask exists at d = 10M). Alternatives to weigh before the fallback: normal-direction ghost fill, the embedded-boundary + comoving-band hybrid, buffered staircase judged by convergence. Review: [`docs/review_gate1_2026-12-19.md`](docs/review_gate1_2026-12-19.md). The Author decides gate 1.

**Gate 1 decision (2026-12-19 16:48, the Author): option A.** Stage 2 starts with the scalar problem on a spinning hole (Kerr a = 0.7, Kerr–Schild) testing the Cartesian alternatives — ghost fill along the surface normal (Szilágyi; East & Ripley), the embedded-boundary + comoving-band hybrid (Dailey, Zenginoğlu & Bernuzzi 2026), buffered staircase judged by convergence (Pretorius; East) — before a route is chosen: one stable at order ≥ 3 → Cartesian route; none → the fallback (comoving shells). A spinning case is added to gate 2 whichever route.

**Gate 2a (2026-12-19 23:50):** no closure stable on all three grids with order ≥ 3 → the fallback (comoving shells) by
the rule; E3 unstable everywhere (stable at order 4–5 only where stage 1's per-axis outflow set exists, Schwarzschild,
R = 0.6M); E1c stable, order 2.3–3.0. Results: [`results/stage2a/README.md`](results/stage2a/README.md). For the
independent review and the Author.

**Gate 2b (2026-12-20 06:06):** no closure stable on all three grids with order ≥ 3 → the fallback (comoving shells) by
the rule. E1c: stable, order 3.3–3.4 at rest, 2.5–2.9 (finest pair, energy norm) moving; E4 unstable everywhere.
Results: [`results/stage2b/README.md`](results/stage2b/README.md). For the independent review and the Author.

**Stage 2c (2026-12-20 07:10): the last round, chosen by the Author; after it the rule is binding** (a closure stable on all
three grids at both speeds with order ≥ 3 → the Cartesian route; none → the fallback, comoving shells; no further
rounds). Code, tests, design trials and predictions committed before the judged runs, which run on the 32-thread machine.
In the M/12 trials every moving combination blew up (E5 at every speed down to 0.03; E1c with the quartic fill within 3M;
the hole-frame copy E5h, with and without F3', at 13–15M). Gate 2c: pending the runs.
