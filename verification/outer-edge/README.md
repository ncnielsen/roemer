# The interior's rate falling off as 1/r³ at the outer edge

The question: is `[boundary] fall_off = 3.0` better than the default (1) and than `kind = "sommerfeld"` for a star at rest, and no worse for waves, a hole at rest and a binary? The criteria were set before any run, in
[the specification](../../context_ai_assisted_development/08_documentation/spec_outer_edge_0.18.md), sections 8 and 11. **The runs of `runs/` have not been made yet.** What the tests on the processor gave (29 December 2026):

| | Asked for | Found |
|---|---|---|
| S1, the false rate of χ in the edge for the exact star | at least 10 times smaller than with the default | 12.9 (edge at 21) and 15.5 (edge at 22) |
| W3, H after a wave has left the box | at most 1.05 of the default's | 0.93 and 0.95 (32 and 48 points) |
| W4, error of Ψ₄ | at most 1.2 of the default's | 1.001 and 1.001; from t = 5 on 0.98 and 0.96 |

For the wave `"sommerfeld"` is better than both: H 0.50 and 0.69, Ψ₄ from t = 5 on 0.59 and 0.55 of the default's.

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
