# Moving excision through a binary's merger

A numerical-methods study (roadmap item 2n-b): develop and test a way of excising moving black holes on roemer's Cartesian
grids that stays stable and accurate through a binary's merger, in generalized harmonic form (plain general relativity first,
scalar–Gauss–Bonnet afterwards).

**Status:** stages 0 and 1 done, 19 Dec 2026; gate 1 awaits the independent review and the Author. Gate 1's rule
recommends the **fallback** (comoving spherical shells): on Kerr–Schild slices the Cartesian outflow set of a hole with
spin a = 0.7 is empty at every speed and margin, in fact for every spin above about 0.15M even at rest, while for
Schwarzschild it survives at every speed (a cube with corners at 2M/3).

- Plan: [`docs/plan.md`](docs/plan.md) — the three problems (outflow on a moving jagged surface, uncovered points, the
  merger's topology change), the success criteria C1–C3 fixed before any test, stages 0–4 with gates, the fallback
  (comoving spherical shells).
- Software it builds on: `spacetime::gh` and its excision (0.11: holes at rest and slowly moving).

- Stage 0: [`docs/literature_check_2026-12-19.md`](docs/literature_check_2026-12-19.md) — no proof of stability for a moving
  jagged excision exists, and fill methods have been compared only by experiment; fill orders in use range from first to
  fourth; a recent hybrid (a comoving shell that fills a Cartesian band, arXiv:2612.12985).
- Stage 1: [`results/stage1/README.md`](results/stage1/README.md), tools in `tools/` — the outflow sets (single holes,
  a binary), the 1D period-map analysis of moving excision with fills F1–F3, the spacing and its cost on the RTX 4090.
  Side findings: the GH second-order closure is unstable at an outflow surface where the shift exceeds light speed (cure:
  the ββ term as a product of first differences next to the mask); superposed boosted Kerr–Schild data are not
  Lorentzian between the holes (r₁r₂ < 16M² on the axis), so P4 and R6 need another background.


**Gate 1 review (2026-12-19 16:39):** supported with conditions — the per-axis outflow set (M1) is empty for Kerr a ≳ 0.15, confirmed independently; but item 3's closure instability is withdrawn (an artefact of the test window's far end), and item 2 is reworded (with a per-hole lapse the superposed binary metric is Lorentzian and an M1 mask exists at d = 10M). Alternatives to weigh before the fallback: normal-direction ghost fill, the embedded-boundary + comoving-band hybrid, buffered staircase judged by convergence. Review: [`docs/review_gate1_2026-12-19.md`](docs/review_gate1_2026-12-19.md). The Author decides gate 1.

**Gate 1 decision (2026-12-19 16:48, the Author): option A.** Stage 2 starts with the scalar problem on a spinning hole (Kerr a = 0.7, Kerr–Schild) testing the Cartesian alternatives — ghost fill along the surface normal (Szilágyi; East & Ripley), the embedded-boundary + comoving-band hybrid (Dailey, Zenginoğlu & Bernuzzi 2026), buffered staircase judged by convergence (Pretorius; East) — before a route is chosen: one stable at order ≥ 3 → Cartesian route; none → the fallback (comoving shells). A spinning case is added to gate 2 whichever route.
