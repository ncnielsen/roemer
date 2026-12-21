# Release gate 0.12: audit, 21 Dec 2026

Audit of what the 0.12 release gate asks for and what exists, on branch `release/0.12` (from `origin/main` 739406a).
Read-only for the physics: no number below was measured for this audit unless marked **(today)**; every other number is
cited from the file or commit it comes from. Places that need the card or a run not yet made are marked `TO FILL`.

## The gate, from the decisions (distribution plan, decision log)

- **D23/D25**: a release goes out once the coarse runs of its studies and benchmarks work; fine runs only when needed.
- **D26**: verify the code; convergence at the expected order on cheap problems with known answers for every physics module;
  paper reproductions are integration tests.
- **D30**: convergence tests on problems with known answers for the version's new modules: for 0.12 CCE, the memory output,
  hyperboloidal slices, superradiance, the cosmology `fields` observer (output only, no new numerics).
- **D33**: each new physics element validated against a published paper: CCE → SXS:BBH_ExtCCE:0001; memory → Mitman et al.
  2021 (arXiv:2011.01309) with the same reference; superradiance → Dolan 2018 Table I; boson-star head-on → Helfer et al. 2021
  (arXiv:2108.11995). Hyperboloidal: a known answer only (experimental, no paper check claimed).
- **D42**: runs planned around their question, stopping rules and marks fixed beforehand.
- 0.12's open decisions were pre-accepted by the Author (a9e72d6): an element that fails its marks ships as **experimental** with
  its result stated (superradiance dd2dd1f/d36c619; memory 605ee5b).
- **D44** (866f1ba): small 0.13 next, then multi-GPU.

## Summary table

| Element | D30 convergence (known answer) | D33 result | CPU = GPU | Status |
|---|---|---|---|---|
| CCE (`cce`, `roemer cce`) | Barkett et al. 2019 Sec. VI reproduced (`solver/src/cce/tests.rs`): Teukolsky wave α² scaling, time step order 4.12; rotating Schwarzschild order 3.99; Z4c → CCE pipeline orders 3.48 (strain), 3.92 (Ψ₄); bouncing black hole, off-centre Schwarzschild, strain–news consistency 1.7e-8 | SXS:BBH_ExtCCE:0001, criterion `plan_cce_gate.md` §14 committed **9df6c09** before the run: **PASSED** G1–G4 at r = 30 and 50 (table below); recheck on the fixed code passes | post-processing on the processor (no GPU path) | **met** |
| Memory (`cce::memory`) | `energy_flux_memory_of_a_single_mode` (analytic, 1e-14); `balance_report_reproduces_the_reference` (SXS excerpt, −1.12 % vs −1.1 %) | marks `plan_memory.md` (568abf3, before the code): **FAILED** (M1 17.3 % at r = 30, M2 0.9498 at r = 50) | processor only | **ships EXPERIMENTAL** (605ee5b) |
| Superradiance (`fields::superradiance`) | (prototype; no convergence order asserted) | Dolan 2018: frequency +0.002 % (0.5 % mark: pass); growth rate **−7.3 % (5 % mark: missed)** | SR1 bit for bit (emulated); on the card: `TO FILL` | **ships EXPERIMENTAL** |
| Hyperboloidal (`spacetime::hyperboloidal`) | exact wave at null infinity, 100/200/400 intervals: orders 3.98, 4.00 | none claimed | processor only | **experimental**, met as a known-answer module |
| Cosmology `fields` | output only (no numerics change; every other series unchanged) | — | GF36 byte for byte (emulated); on the card: `TO FILL` | met (emulated) |
| Boson-star head-on | — | step at M/11.5 (plan `plan_head_on_0.12.md` on `feat/boson-head-on`, 3266463): marks below | — | `TO FILL` |

## CCE: the D33 check (PASSED)

Run `studies/orbiting-binary/runs/binary_r1_cce_long.toml` (R1 binary at M/32, to t = 320, worldtubes r = 30 and 50), RTX 4090,
5278 s, program of `feat/cce-gate` 9df6c09; `roemer cce` from t = 0 with the defaults of 33814b5. Judged with
`benchmarks/tools/cce_gate_b.py` against SXS:BBH_ExtCCE:0001 (Lev5, R = 292) by the criterion of `plan_cce_gate.md` section 14,
**committed in 9df6c09 before the run**. Full window [−50, +80] M about the |h₂₂| peak (not provisional).
Source: `studies/orbiting-binary/results/cce/stageA/README.md` (e7cbc64).

| Test | r = 30 | r = 50 | Mark | Result |
|---|---|---|---|---|
| G1 (2,2) strain rebuilt from the news, mismatch | 6.5e-4 | 2.0e-4 | ≤ 1.0e-2 | pass |
| G1 (2,2) news, mismatch | 8.9e-5 | 1.4e-4 | ≤ 1.0e-2 | pass |
| G2 r = 30 against r = 50 | strain 2.1e-4, news 1.1e-4 | | below the smaller mismatch or ≤ 1.8e-3 | pass |
| G3 ringdown [+10, +40] M: ω | +0.01 % | −0.22 % | within 2 % | pass |
| G3 ringdown: γ | −4.8 % | −3.8 % | within 10 % | pass |
| G4 memory growth, ours ÷ reference | 0.93 | 0.97 | [0.8, 1.2] | pass |

**Recheck on the code of this release** (after the strain–news consistency fix, the Jacobian sign fix and the last-step fix;
`studies/orbiting-binary/results/memory/cce_gate_recheck.json`, 605ee5b): G1 strain 6.55e-4 / 2.02e-4, news 8.9e-5 / 1.40e-4;
G2 2.18e-4 / 1.14e-4; G3 ω −0.06 % / −0.22 %, γ −5.0 % / −3.8 %; G4 0.89 / 0.98: **pass**.

Caveat stated with the result: option (B), comparing strains rebuilt from the news, was chosen after the first, provisional comparison
had been seen; the full window and the memory test were blind. The late constant level of the raw strain (BMS frame) is reported, not
judged.

## Memory: the D33 check (FAILED; ships experimental)

Marks fixed in `plan_memory.md` (568abf3) before the code. Judged 21 Dec 08:05 on a new extraction of the stage A record with
`feat/memory` bddae49, window [−50, +80] M about the (2,2) news peak, l ≤ 8 (`benchmarks/tools/memory_gate.py`;
`studies/orbiting-binary/results/memory/README.md`, `memory_gate.json`).

| Mark | r = 30 | r = 50 | Mark |
|---|---|---|---|
| M0 own strain against own news | 7.9e-6 pass | 1.8e-6 pass | ≤ 1 % |
| M1 energy-flux balance law | **17.3 % FAIL** | 4.1 % pass | ≤ 5 % |
| M2 energy-flux memory against SXS | 0.994 pass | **0.9498 FAIL** | [0.95, 1.05] |
| G4 memory growth against SXS | 0.89 pass | 0.98 pass | [0.8, 1.2] |

Why it ships: neither worldtube passes all marks, so 0.12 makes no validated memory claim; under the Author's pre-acceptance for 0.12
(the same handling as superradiance) the series `memory`, the balance-law report and `roemer cce memory` ship marked EXPERIMENTAL with this
result linked (guide "Waveforms at null infinity", changelog Known limitations, `roemer` usage). Known and unexplained: a slow drift of the
even-l, m = 0 modes, ten times larger at r = 30 than at r = 50.

## Superradiance (experimental)

Dolan 2018 (arXiv:1806.01604) Table I, spin 0.99M, Mμ = 0.4, m = 1, finest spacing 0.05M to 400M (guide, Proca chapter;
`benchmarks/superradiance/`): Mω_R 0.35921 against 0.35920565 (+0.002 %, mark 0.5 %: pass); Mω_I 2.196e-4 against 2.36943e-4
(**−7.3 %, mark 5 %: missed**). At 0.025M the constraint grows near the excision surface (the closure for spinning holes), so the finer
grid cannot be used yet. Pass marks approved beforehand (8a37a94, 6c088db). Shipped experimental by the pre-accepted recommendation
(dd2dd1f, d36c619).

## Boson-star head-on (step at half the paper's resolution)

Plan `benchmarks/runs/boson_stars/plan_head_on_0.12.md` (branch `feat/boson-head-on`, 3266463, marks fixed before any run). The paper's
coarsest spacing M/22.9 needs about 64 GB (27.8 M points; chains force large boxes): it does not fit the 24 GB card. 0.12 ships the run
at M/11.5 (`head_on_soli_adjusted_m11.toml`, 10.0 M points, about 23.1 GB) as a step, not as the paper's test (decided 21 Dec 06:01).

| Mark (fixed before the run) | Result |
|---|---|
| Horizon found at the merger; m_irr reported against 0.99 M (no pass mark at this resolution) | `TO FILL` |
| Boson number within 1 % of its start until the merger | `TO FILL` |
| E_rad reported against 6.280e-4 M (Fig. 6 digitised; no pass mark at this resolution) | `TO FILL` |
| Film (D40) | `TO FILL` |
| Time per unit on the RTX 4090; cost of M/22.9 on an 80 GB card | `TO FILL` |

BOSON-STAR RESULT: TO FILL (also in `CHANGELOG.md` and `docs/guide/src/validation.md`).

## Release tests

| # | What | Command | Machine | Result |
|---|---|---|---|---|
| 1 | CPU suite and emulated GPU suite on the release commit | `~/runs/suite.sh release/0.12` | iconia (32 threads, GPU hidden) | `TO FILL` (main at ffbe6b6: CPU 734, GPU emulated 136, 0 failed) |
| 2 | Workspace build without warnings; `cargo test --workspace --release` (CPU, GPU hidden); doc tests | see the checklist, section 2 | laptop, 4 threads | **(today)** see below |
| 3 | GPU suite on the card with the ignored tests (SR1, GF36, GH1–GH4, SG1–SG2, GF31–GF34 among them) | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --lib -- --include-ignored --test-threads 1` | RTX 4090, nothing else on the card | `TO FILL` |
| 4 | Golden runs on the card | `NR_REQUIRE_GPU=1 cargo test --release -p numerical-relativity-gpu --test golden_gpu -- --test-threads 1` | RTX 4090 | `TO FILL` |
| 5 | Release integration test (17 quantities: binary R1, star collapse, head-on) | `benchmarks/regression/run.sh` | RTX 4090 | `TO FILL` (0.11.0: 17/17) |
| 6 | `cargo publish --dry-run` for all six crates | checklist, section 4 | laptop | **(today)** see below |
| 7 | Python wheels and sdists, `twine check`, install and `pytest` | checklist, section 3 | laptop | `TO FILL` |

The kernels: since v0.11.0 only `gpu/src/superradiance.cu` is new (`git diff --stat v0.11.0 HEAD -- 'gpu/src/*.cu'`); the other
kernels are byte for byte those of 0.11.0. No changed default touches the integration test's references: all 17 must pass without recording.

**(today) on the laptop, release/0.12:** RESULTS: TO FILL BY THIS AUDIT'S COMMIT (see the commit message and the checklist).

## Decisions for the Author

1. The boson-star step's result decides only its text: with the marks met, "a step at M/11.5, not validated against the paper"; with the boson
   number lost before the merger, the head-on is named a failed step in the Known limitations. The M/22.9 run on an 80 GB card is the
   Author's call (rental).
2. CITATION.cff's `date-released` is `2026-12-XX`, and the changelog's date too: set both at publishing.
