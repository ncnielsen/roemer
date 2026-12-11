# Your first run

## 1. Write a run file

Save as `first.toml`:

Every key you leave out keeps its default (see the [run-file reference](run-files.md)).
Only `amplitude` is required.

## 2. Check it

```sh
nr-run check first.toml
```

## 3. Run it

```sh
nr-run run --out results first.toml
```

`nr-run` first solves Einstein's constraints for the light's fields (the initial data),
then evolves the full nonlinear equations, then the linear partner. Progress lines report
the step, the time, the ADM mass and angular momentum, the constraint variable Θ and the
smallest lapse.

**Stopping and resuming:** stop with Ctrl-C at any time. Running the same command again
continues from the last checkpoint (written every 15 minutes by default), and finished runs
are skipped.

## 4. The results

In `results/`:

| File | Contents |
|---|---|
| `first.csv` | The nonlinear run's time series |
| `lin_first.csv` | The linear partner's time series |
| `summary.csv` | One line per run and extraction radius: radiated energy and angular momentum |
| `ffi_summary.csv` | The same by fixed-frequency integration, per cut-off frequency |
| `first.run` | The run file, as read (every value explicit) |
| `first.provenance.txt` | The program version, the git commit it was built from, the run file |

The columns are explained in the [output reference](outputs.md).

## 5. On a GPU

Add to `[run]`:

```toml
gpu = true
integrator = "lsrk"      # low-storage RK: half the memory
```

For grids larger than the GPU's memory, also add `out_of_core = "auto"`.
