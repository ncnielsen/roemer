# A hole that starts as the stationary trumpet

`PLAN.md` says what is asked and gives the criteria, written before the runs. This page says how to run it.

**Open before the first run.** The plan says that the exact slice is at rest for every η. That holds for its lapse, metric and curvature, but not for its shift under Roemer's Gamma driver, ∂ₜβⁱ = ¾Γ̃ⁱ − ηβⁱ + βʲ∂ⱼβⁱ: there Γ̃ⁱ = 0 and βⁱ ≠ 0, so the shift starts to change at once, at every resolution, and the spatial coordinates with it. The test `the_shift_is_not_at_rest_for_the_gamma_driver` shows it. The run files follow the plan as written; this has to be decided first.

| File | What it is |
|---|---|
| `../../gpu/examples/stationary_trumpet.rs` | the program: `run`, `check`, `accept`. It adds `kind = "stationary_trumpet"` to ordinary run files |
| `../../gpu/examples/shared/trumpet.rs` | the slice itself, from the equations |
| `runs/` | the plan's six runs; `smoke.toml` is not one of them, only a quick look at whether everything works |
| `judge.py`, `test_judge.py` | the judge, and its tests on made-up data |

From the top of the repository (an NVIDIA card; for an AMD card add `--features hip`):

```sh
cargo build --release -p numerical-relativity-gpu --example stationary_trumpet
program=target/release/examples/stationary_trumpet
cargo test --release -p numerical-relativity-gpu --example stationary_trumpet
python3 verification/stationary-trumpet/test_judge.py     # needs numpy and h5py, as judge.py does

$program accept                                           # the three criteria for the initial data
$program check verification/stationary-trumpet/runs/*.toml
for r in low medium high near-default near-plain coarse; do
  $program run verification/stationary-trumpet/runs/$r.toml FOLDER
done
python3 -I verification/stationary-trumpet/judge.py check FOLDER
python3 -I verification/stationary-trumpet/judge.py edges FOLDER
```

`FOLDER` lies outside the repository. A run that was interrupted goes on from its last checkpoint when it is started again.
Commit everything before the first run: the output records the commit, and adds `-modified` if a file differs from it.

- **Times.** 50M and 400M are not whole numbers of steps on every grid. Those runs end at the first step after it: 51M (low, coarse), 50.25M (high), 400.125M (both long ones). `judge.py` takes the first output at or after 50M.
- **Output.** The plane z = 0 of every box, every 10M (long runs: 5M): under 0.1 GB for each of the short runs, 0.2 GB for each long one.
- **The axis.** `judge.py` uses the points with y = z = 0 and their true distance from the hole; its head says how.
