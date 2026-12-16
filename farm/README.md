# roemer-farm

The run farm of Roemer, run as `roemer farm …` (`cargo install roemer`); this crate is its library
(`roemer_farm::main_with`). A run farm for independent simulation runs. A coordinator on your own machine hands jobs to the
machines that are free, over SSH, and brings the results back. It was built for the parameter scans of
[numerical-relativity](https://crates.io/crates/numerical-relativity), but any batch of runs whose code
lives in a git repository works.

- **Push model:** the coordinator does everything over SSH (keys only); workers hold no keys and never
  connect back. Put the machines in one private network (the scripts in `farm/vpn/` set up a
  self-hosted WireGuard network with Headscale) or use any SSH-reachable machines.
- **Code by commit:** each job names a commit of the repository you run `roemer farm add` in; the
  coordinator sends that tree (`git archive`) and the worker builds it, so every result is tied to its code.
- **Linux and Windows workers**, a CPU list or affinity per worker, low priority and no sleep while a job
  runs (for machines that are also used for other things), several jobs per worker.
- **Dependencies between jobs, priorities, cancel and retry**, and moving a job with its checkpoint to
  another machine.
- **Verification by duplicates:** `verify = true` in a job (or `roemer farm verify NAME`) runs it a second time
  on another worker and compares the outputs value by value (HDF5 series, CSV files): identical, round-off
  (different platforms, within a tolerance), differs (with the first differing row and the largest difference),
  or inconclusive. A duplicate can be a segment: the first minutes, or from the running job's checkpoint.

```sh
cargo install roemer
roemer farm add job.toml      # inside the git repository of the code the job runs
roemer farm run 120           # dispatch and collect every 120 s until all jobs are done
roemer farm status            # with the verdict of each verified job
roemer farm verify NAME 60    # a one-hour duplicate of a job on another worker
```

Until 0.9 the farm was the program `nr-farm`; each command is now the same after `roemer farm` (`nr-farm run 120`
→ `roemer farm run 120`). Its state folder is now
`~/.roemer-farm` (`$ROEMER_FARM_DIR`); the old `~/.nr-farm` (`$NR_FARM_DIR`) is still read, with a notice, while
the new one does not exist.

The machines (`~/.roemer-farm/workers.toml`) and the job format are described at the top of `src/lib.rs`
and in the guide chapter "Running on several machines" of
[numerical-relativity](https://numericalsolution.com/docs/). Licence: MIT OR Apache-2.0.
