<p align="center"><img src="https://numericalsolution.com/img/roemer/roemer-lockup.svg" alt="Roemer" width="420"></p>

# numerical-relativity-cluster

Roemer's cluster, run as `roemer cluster …` (`cargo install roemer`); this crate is its library
(`numerical_relativity_cluster::main_with`). It runs independent simulation runs on the machines you have
(laptops, gaming PCs, rented graphics cards, joined over SSH): a coordinator on your own machine hands jobs to the
machines that are free, over SSH, and brings the results back. It was built for the parameter scans of
[numerical-relativity](https://crates.io/crates/numerical-relativity), but any batch of runs whose code
lives in a git repository works.

- **Push model:** the coordinator does everything over SSH (keys only); workers hold no keys and never
  connect back. Put the machines in one private network (the scripts in `cluster/vpn/` set up a
  self-hosted WireGuard network with Headscale) or use any SSH-reachable machines.
- **Code by commit:** each job names a commit of the repository you run `roemer cluster add` in; the
  coordinator sends that tree (`git archive`) and the worker builds it, so every result is tied to its code.
- **Linux and Windows workers**, a CPU list or affinity per worker, low priority and no sleep while a job
  runs (for machines that are also used for other things), several jobs per worker.
- **Dependencies between jobs, priorities, cancel and retry**, and moving a job with its checkpoint to
  another machine.
- **Verification by duplicates:** `verify = true` in a job (or `roemer cluster verify NAME`) runs it a second
  time on another worker and compares the outputs value by value (HDF5 series, CSV files): identical, round-off
  (different platforms, within a tolerance), differs (with the first differing row and the largest difference),
  or inconclusive. A duplicate can be a segment: the first minutes, or from the running job's checkpoint.

```sh
cargo install roemer
roemer cluster add job.toml      # inside the git repository of the code the job runs
roemer cluster run 120           # dispatch and collect every 120 s until all jobs are done
roemer cluster status            # with the verdict of each verified job
roemer cluster verify NAME 60    # a one-hour duplicate of a job on another worker
```

Until 0.9 this was the run farm `nr-farm`; each command is now the same after `roemer cluster`
(`nr-farm run 120` → `roemer cluster run 120`). Its state folder is now `~/.roemer-cluster`
(`$ROEMER_CLUSTER_DIR`); the old `~/.nr-farm` (`$NR_FARM_DIR`) is still read, with a notice, while the new one
does not exist.

The machines (`~/.roemer-cluster/workers.toml`) and the job format are described at the top of `src/lib.rs`
and in the guide chapter "Running on several machines" of
[numerical-relativity](https://numericalsolution.com/docs/). Licence: MIT OR Apache-2.0.
