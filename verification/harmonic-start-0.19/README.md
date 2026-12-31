# Starts for the harmonic gauge

Two starts for generalized harmonic runs, and a measure of the error, checked against criteria set before the code ([PLAN.md](PLAN.md), with the derivations):

- `[gauge] fit_start = true` sets the time derivatives of the lapse and the shift at the start, so that C_a = H_a + Γ_a = 0 for the gauge source of the run;
- `[initial_data] kind = "harmonic_schwarzschild"` is a black hole without spin in harmonic coordinates, at rest or moving;
- `[[observe]] kind = "metric_error"` writes the error against the exact solution over time.

**19 of 21 criteria are met, two are missed (15 at rest, 16 moving).** All runs were made on a processor with the emulated card for the comparisons of devices, on 31 December 2026.

| # | What | Criterion | Result | |
|---|---|---|---|---|
| 1 | Fitted start: C_a with the formula's derivatives | ≤ 10⁻¹² | at most 8.9·10⁻¹⁶ (without the option 0.31 to 0.94) | met |
| 2 | Fitted start: C_a on the grid, order from 0.2M to 0.1M | ≥ 3.5 | 3.95 at rest, 3.95 moving | met |
| 3 | The same C_a against that of `source = "initial"`, point by point | ≤ 10⁻¹¹ | at most 1.3·10⁻¹⁵ | met |
| 4 | g_ab, Q_ij, H_a, K_ij with and without the option | same bits | same bits | met |
| 5 | Hamiltonian and momentum constraints with and without | same bits | same bits | met |
| 6 | A start that fits already | changes ≤ 10⁻¹¹ | at most 5.3·10⁻¹⁶ | met |
| 7 | Fitted start: processor against emulated card | same bits | same bits, straight and with the device changed half-way | met |
| 8 | Five runs without the new keys, the program before against after | same bits | same bits | met |
| 9 | Their checkpoints of the program before, resumed after | same bits | same bits | met |
| 10 | Harmonic hole by computer algebra: □x^a at rest and boosted, Ricci tensor | 0 | 0 ([output](check_harmonic_hole.txt)) | met |
| 11 | Harmonic hole: C_a with the formula's derivatives | ≤ 10⁻¹⁰ from 1.5M on, ≤ 10⁻⁷ from 0.75M on | at most 3.8·10⁻¹² and 1.4·10⁻⁹ | met |
| 12 | Harmonic hole: the evolution equations | ≤ 10⁻⁷ outside, ≤ 10⁻⁶ inside | at most 2.5·10⁻¹¹ and 3.4·10⁻¹⁰ | met |
| 13 | C_a, Hamiltonian, momentum constraint on the grid, order from 0.1M to 0.05M | ≥ 3.5 | 4.02, 4.06, 4.03, at rest and moving | met |
| 14 | Horizon: area against 16πM², mean radius against M (h = 0.05M) | within 10⁻³ | area +6.6·10⁻⁶ at rest and moving; radius +6·10⁻⁶ at rest | met |
| 15 | Error of g_ab at t = 2M on one cube with the exact solution at its edge, order from 0.2M to 0.1M | ≥ 3 at rest | 7.02·10⁻⁵ and 1.09·10⁻⁵: 2.69 | **missed** |
|  |  | ≥ 1 moving | 9.58·10⁻³ and 1.38·10⁻³: 2.80 | met |
| 16 | Three levels, 0.1M at the hole, to t = 4M: a horizon at every search, its mean radius within 2 % of the first | at rest | found 9 times of 9, within 0.04 % | met |
|  |  | moving | found 8 times of 9, within 1 %; none at t = 4M | **missed** |
| 17 | Harmonic hole: processor against emulated card | same bits | same bits, straight and with the device changed half-way | met |
| 18 | 8 and 9 with the final code | same bits | same bits | met |
| 19 | `metric_error` at t = 0 | ≤ 10⁻¹³ | 0 | met |
| 20 | `metric_error` of a known change of 10⁻³ | to 10⁻¹² | to 10⁻¹² | met |
| 21 | `metric_error` in run files at t = 2M, order from 0.2M to 0.1M | ≥ 3 at rest | 1.96·10⁻⁴ and 1.06·10⁻⁵: 4.21 | met |
|  |  | ≥ 1 moving | 1.15·10⁻³ and 2.28·10⁻⁴: 2.34 | met |

**The miss at rest (15).** The constraint C_a of the same two runs falls at order 3.99. With 0.16M and 0.08M, a pair chosen after the miss, the error falls at order 3.22 and the constraint at 4.48. So the order rises on finer grids, as if 0.2M were too coarse for this measure; that has not been shown. The miss stands.

**The miss of the moving hole (16).** The constraint outside the horizon grows from 7·10⁻⁵ to 5·10⁻² within 4M, on the grid on which the hole at rest stays at 3·10⁻⁴. The guide names the known limit: the copied time derivatives of simple excision are wrong for a moving hole.
That this is the cause here was not tested separately. Nothing was tuned.

**A moving Kerr–Schild hole in the harmonic gauge**, [`runs/moving_hole_harmonic.toml`](runs/moving_hole_harmonic.toml), a short coarse run (0.4M at the hole, to t = 4M) that only shows that it starts. It has no criterion:

| | \|C\| at t = 0 | \|C\| at t = 4M | Hamiltonian constraint at t = 4M | irreducible mass at t = 4M |
|---|---|---|---|---|
| with `fit_start` | 8.1·10⁻⁵ | 1.1·10⁻² | 6.5·10⁻² | 1.22 |
| without | 9.6·10⁻² | 1.4·10⁻² | 3.2·10⁻² | 1.08 |

The irreducible mass should stay 1. So the gauge constraint begins 1200 times smaller, and after 4M on this grid the fitted run is no better. The horizon has 5 cells to its radius there.

## How to repeat

```
python3 verification/harmonic-start-0.19/check_harmonic_hole.py
cargo test --release -p roemer-core gh::start_tests gh::harmonic_hole_tests       (two calls)
cargo test --release -p roemer-core gh::harmonic_hole_tests -- --ignored --nocapture       (15, 16, 21: minutes each)
NR_EMULATE_THREADS=1 cargo test --release -p roemer-gpu --features emulate --test run_files_on_both_devices gh_run_file
```
