# The interior's rate falling off as 1/r³ at the outer edge

The question: is `[boundary] fall_off = 3.0` better than the default (1) and than `kind = "sommerfeld"` for a star at rest, and no worse for waves, a hole at rest and a binary? The criteria were set before any run, in
[the specification](../../context_ai_assisted_development/08_documentation/spec_outer_edge_0.18.md), sections 8 and 11. All three have run: the hole at rest and the pair met their criteria, the star missed one (S4). What the tests on the processor gave (29 December 2026):

| | Asked for | Found |
|---|---|---|
| S1, the false rate of χ in the edge for the exact star | at least 10 times smaller than with the default | 12.9 (edge at 21) and 15.5 (edge at 22) |
| W3, H after a wave has left the box | at most 1.05 of the default's | 0.93 and 0.95 (32 and 48 points) |
| W4, error of Ψ₄ | at most 1.2 of the default's | 1.001 and 1.001; from t = 5 on 0.98 and 0.96 |

For the wave `"sommerfeld"` is better than both: H 0.50 and 0.69, Ψ₄ from t = 5 on 0.59 and 0.55 of the default's.

## The star, first runs, 29 December 2026: S2 met, S3 and S4 missed as written

On an RTX 4090 with 17257df1. **The criteria's own basis was missing in these runs.** S3 and S4 allow a third of the rise of the central density with `"sommerfeld"`, on record as 1.800 and 1.404 %. Here it does not rise: it falls, by 1.6 and 0.5 %, so nothing at all is allowed.

| `fall_off = 3.0` | spacing 0.75 | spacing 0.5 |
|---|---|---|
| S2: distance of the mean change from the far edge's, percentage points | 0.277, allowed 0.399: met | 0.018, allowed 0.153: met |
| S3: fall for t = 24 to 36 | 3.376 %, allowed 0: missed | 1.537 %, allowed 0: missed |
| S4: fall for t = 48 to 66, far edge | 3.297 %, allowed 0: missed | 1.894 %, allowed 0: missed |

Reported (S5): at x = 18 near the edge, χ has moved by t = 50 by -166 and -89·10⁻⁴ with the default, +90 and +71 with `"sommerfeld"`, and -3 and +4 with `fall_off = 3.0`.

**Why the basis was missing:** version 0.17.1 gives the same central density, bit for bit, so no change of the program is the reason. The recorded runs used the experiment `star_metric` with the metric taken `from_points`; run files have this only since 0.18, as `[fluid] coupling = "fourth_order"`, and the run files here did not ask for it. With the usual coupling the whole star's density falls, by 9 to 11 % at 0.75, and this covers the edge's part.

## The star again with the coupling of the recorded runs: plan, written before the runs

The files `runs/fourth_order/` are those of the star with `coupling = "fourth_order"` and nothing else changed.
**Control, first:** with `"sommerfeld"` the central density rises for t = 24 to 36 by 1.800 and 1.404 %, each to a tenth of itself. If not, nothing is concluded from S3 and S4.
**Criteria:** S2, S3 and S4 as they are, by the same `judge.py`. **Prediction:** the control and all three are met.
The first result stays on record whatever comes out. `fall_off = 3.0` is an improvement for stars only if S2 to S4 are met here and S2 above.

### Result, 29 December 2026: control, S2 and S3 met, S4 missed

The control is met: with `"sommerfeld"` the density rises by 1.877 and 1.420 %.

| `fall_off = 3.0` | spacing 0.75 | spacing 0.5 |
|---|---|---|
| S2: distance from the far edge's mean change, percentage points | 0.309, allowed 0.445: met | 0.020, allowed 0.161: met |
| S3: larger of rise and fall for t = 24 to 36 | 0.250 %, allowed 0.626: met | 0.075 %, allowed 0.473: met |
| S4: larger of rise and fall for t = 48 to 66, far edge | 0.745 %, allowed 0.284: **missed** | 0.695 %, allowed 0.259: **missed** |

In S4 the three conditions are nearly alike: the density rises by 0.853 and 0.776 % with `"sommerfeld"`, 0.730 and 0.688 % with the default and 0.745 and 0.695 % with `fall_off = 3.0`. On record the rise with `"sommerfeld"` was 1.511 and 1.327 %, so this part of the recorded runs is not repeated; why is not known.
**By the rule set before the runs `fall_off = 3.0` is not shown to be an improvement for stars.** It stays an option that a run file has to ask for. With a near edge it is clearly nearer to the far edge's star than the two others.
Every number: `results/star.txt` and `results/star_fourth_order.txt`.

## The hole at rest, 29 December 2026: H1 and H2 met

On an RTX 4090 with the program of the star's first runs, 17257df1. The interrupted run (far edge, `high`) was begun anew after a restart of the computer.

**H1**, edge at 48M, to t = 400M; the mean error over the last 100M. Allowed is twice the error with `"sommerfeld"`:

| Quantity | the default | `"sommerfeld"` | `fall_off = 3.0` | |
|---|---|---|---|---|
| lapse at 40M | 2.53e-2 | 9.77e-5 | 1.48e-4 | met |
| lapse where R = 2M | 1.15e-2 | 3.84e-4 | 5.40e-5 | met |
| K where R = 2M | 1.11e-3 | 1.36e-4 | 4.59e-5 | met |
| coordinate radius of R = 2M | 2.33e-2 | 7.16e-3 | 1.41e-3 | met |
| largest error of γ̃_xx, horizon to 40M | 5.50e-3 | 4.56e-3 | 3.02e-4 | met |

At the horizon the errors with `fall_off = 3.0` are 3 to 15 times smaller than with `"sommerfeld"` and 17 to 213 times smaller than with the default. The lapse near the edge is 1.5 times that of `"sommerfeld"`.

**H2**, edge at 192M: the largest error of γ̃_xx is 0.00244 % (0.12 % allowed), the order 4.13 (3 asked for): the same as recorded with 0.16.1 and the default condition.

Every number: `results/hole.txt`.

## The orbiting pair, 29 December 2026: P1 and P2 met

Same card and program. All three conditions ran to t = 300. The (2,2) wave against the default's, without a shift (P2; the catalogue is not needed then):

| | mismatch at r = 50, 60, 70, allowed 1e-4 | radiated energy, allowed 1 % |
|---|---|---|
| `"sommerfeld"` | 7.8e-9, 9.3e-9, 1.2e-8 | -0.02 % |
| `fall_off = 3.0` | 9.9e-10, 1.5e-9, 2.3e-9 | -0.00 % |

Every number: `results/pair.txt`.

## What follows

`fall_off = 3.0` meets the criteria of the waves, of the hole at rest and of the pair, and misses S4 of the star. By the rule set before the runs it stays an option, and the default does not change.

| File | What it is |
|---|---|
| `make_runs.py` | writes `runs/`: every problem once for each condition, only the table `[boundary]` differs |
| `run.sh` | the runs, one after another on one card; it can be stopped and started again |
| `judge.py`, `test_judge.py` | applies the criteria S2 to S5, H1, H2 and P1 to P3; its tests on made-up data |
| `results/` | the output of the tests S1, W3 and W4 below |

From the top of the repository, with everything committed, for one card with 24 GB (AMD: `--features hip`):

```sh
cargo build --release -p roemer && cargo build --release -p roemer-gpu --example stationary_trumpet
verification/outer-edge/run.sh FOLDER                       # or only some: run.sh FOLDER star-near star-far
python3 -I verification/outer-edge/judge.py star FOLDER     # S2, S3, S4; S5 reported
python3 -I verification/outer-edge/judge.py hole FOLDER     # H1, H2
python3 -I verification/outer-edge/judge.py pair FOLDER target/release/roemer H22.txt     # P; H22.txt: SXS:BBH:1132, as for benchmarks/tools/compare_catalogue.py
```

`FOLDER` lies outside the repository. `judge.py` needs numpy and h5py. S1 and the two waves are tests:

```sh
cargo test --release -p roemer-core --lib a_star_at_rest_and_the_fall_off_at_the_edge -- --nocapture            # S1
cargo test --release -p roemer-core --test outer_edge_waves -- --ignored --nocapture                              # W3, W4
```

The same bits (B): in emulation with `--features emulate`, on real cards without it.

```sh
cargo test --release -p roemer-gpu --lib multi::tests::outer_edge
cargo test --release -p roemer-gpu --test outer_edge_on_the_card
cargo test --release -p roemer-gpu --test golden_computers the_fall_off_is_the_run_files_on_both
```
