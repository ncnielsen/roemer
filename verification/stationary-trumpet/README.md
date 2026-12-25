# A hole that starts as the stationary trumpet

`PLAN.md` says what is asked and gives the criteria, written before the runs. This page says how to run it.

**State: not ready to run.** The initial data are in the coordinates in which the shift is at rest (the plan's change of 25 December), but one point of their acceptance is missed: the largest rate of change of Ã_ij outside r = 0.5M falls at order 3.49, wanted 3.5 (its root mean square: 3.76; every other point is met). `judge.py` still compares with the isotropic coordinates and must not be used yet.

| File | What it is |
|---|---|
| `../../gpu/examples/stationary_trumpet.rs` | the program: `run`, `check`, `accept`. It adds `kind = "stationary_trumpet"` to ordinary run files |
| `../../gpu/examples/shared/trumpet.rs` | the slice itself, from the equations |
| `exact_slice.py` | the same slice and coordinates by a second method, for `accept` |
| `runs/` | the plan's six runs; `smoke.toml` is not one of them, only a quick look at whether everything works |
| `judge.py`, `test_judge.py` | the judge, and its tests on made-up data |

From the top of the repository (an NVIDIA card; for an AMD card add `--features hip`):

```sh
cargo build --release -p numerical-relativity-gpu --example stationary_trumpet
program=target/release/examples/stationary_trumpet
cargo test --release -p numerical-relativity-gpu --example stationary_trumpet
python3 verification/stationary-trumpet/test_judge.py     # needs numpy and h5py, as judge.py does

$program accept                                           # the criteria for the initial data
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
