# A hole that starts as the stationary trumpet

`PLAN.md` says what is asked and gives the criteria, written before the runs. This page says how to run it.

The hole starts in the coordinates in which Roemer's shift condition is at rest with η = 1 (the plan's change of 25 December). One acceptance point was missed at the coarser pair of spacings and a finer pair was added; the plan's last section tells it, and `accept` prints both.

| File | What it is |
|---|---|
| `../../gpu/examples/stationary_trumpet.rs` | the program: `run`, `check`, `accept`. It adds `kind = "stationary_trumpet:hole"` to ordinary run files |
| `../../gpu/examples/shared/trumpet.rs` | the slice itself, from the equations |
| `exact_slice.py` | the same slice and coordinates by a second method, for `accept` and `judge.py` |
| `runs/` | the plan's six runs; `smoke.toml` is not one of them, only a quick look at whether everything works |
| `trial/` | two short files for a card before the first run: a tiny grid, and empty space on the largest grid |
| `judge.py`, `test_judge.py` | the judge, and its tests on made-up data |

All commands from the top of the repository, for one NVIDIA card with 24 GB (an AMD card: add `--features hip`). First the tests, which use the processor:

```sh
cargo build --release -p numerical-relativity-gpu --example stationary_trumpet
program=target/release/examples/stationary_trumpet; here=verification/stationary-trumpet
python3 $here/test_judge.py                 # needs numpy and h5py, as judge.py does
$program accept                             # the plan's criteria for the initial data
$program check $here/runs/*.toml
```

Then the trial on the card, about a minute. It says nothing about the results: a grid far too coarse, compared only with the processor, and flat space without a hole:

```sh
$program run $here/runs/smoke.toml TRIAL && $program run $here/trial/smoke_card.toml TRIAL
for i in 0 1 2 3; do cmp TRIAL/smoke_fields/00000$i.h5 TRIAL/smoke_card_fields/00000$i.h5 && echo same; done
$program run $here/trial/memory.toml TRIAL
```

Then the runs, one after another, with nothing else on the card, and the judge once:

```sh
for r in low medium high near-default near-plain coarse; do
  CUDA_VISIBLE_DEVICES=0 $program run $here/runs/$r.toml FOLDER
done
python3 -I $here/judge.py check FOLDER | tee FOLDER/check.txt
python3 -I $here/judge.py edges FOLDER | tee FOLDER/edges.txt
```

`FOLDER` and `TRIAL` lie outside the repository. A run that was interrupted goes on from its last checkpoint when it is started again.
Commit everything before the first run: the output records the commit, and adds `-modified` if a file differs from it.

- **Times.** 50M and 400M are not whole numbers of steps on every grid. Those runs end at the first step after it: 51M (low, coarse), 50.25M (high), 400.125M (both long ones). `judge.py` takes the first output at or after 50M.
- **Output.** The plane z = 0 of every box, every 10M (long runs: 5M): under 0.1 GB for each of the short runs, 0.2 GB for each long one.
- **The axis.** `judge.py` uses the points with y = z = 0 and their true distance from the hole, and compares with `exact_slice.py`; its head says how.
