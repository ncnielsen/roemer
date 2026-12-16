# Running on several machines

*Since release 0.5.* A parameter scan or a convergence test is often many independent runs, and if you have
more than one computer, there's no reason to run them one after another on a single machine. `roemer cluster`
sends such runs, the points of a parameter scan or the resolutions of a convergence test, to the machines that
are free, and brings the results back. It runs on your own machine (the coordinator) and reaches the others over
SSH.

A "cluster" here needs no data centre: it can simply be the machines you already own, laptops, gaming PCs, a
rented graphics card, joined over SSH (and a VPN, if they are in different places).

```sh
cargo install roemer     # `roemer cluster …` is part of the program
```

Until 0.9 this was its own program, the run farm `nr-farm`; each of its commands is now the same command after
`roemer cluster` (`nr-farm add job.toml` → `roemer cluster add job.toml`, `nr-farm run 120` →
`roemer cluster run 120`, and so on for `status`, `dispatch`, `collect`, `cancel`, `retry`, `migrate`, `verify`
and `compare`, with the same arguments). Its state folder is now `~/.roemer-cluster` (`$ROEMER_CLUSTER_DIR`); an
old `~/.nr-farm` (or `$NR_FARM_DIR`) is still read, with a notice, while the new one does not exist, so renaming
the folder is all it takes. Its code is the library crate `numerical-relativity-cluster`.

## How it works

Three ideas keep it simple and the results trustworthy:

- **Push model.** The coordinator does everything over SSH with keys: it copies the code, starts the
  build and the run, checks on it and copies the results back. Workers hold no keys and never connect to
  the coordinator.
- **Code by commit.** A job names a commit of the git repository you add it from. The coordinator sends
  that tree (`git archive`) and the worker builds it, so every result belongs to known code. Builds share
  one cache per worker.
- **One job, one folder.** Everything the job writes into its folder (`$JOB`) comes back.

## The machines

You tell the coordinator about your machines once. `~/.roemer-cluster/workers.toml` (or
`$ROEMER_CLUSTER_DIR/workers.toml`) lists the workers:

```toml
[[worker]]
name = "gpu-box"
ssh = "gpu-box"             # an SSH alias from ~/.ssh/config; omit for the coordinator itself
kinds = ["cuda", "cpu"]     # what it can run: cpu, cuda, hip
dir = "roemer-cluster"         # working folder, relative to the worker's home
slots = 2                   # jobs at a time
nice = 10                   # optional: lower priority
cpus = "16-31"              # optional: the CPUs the jobs may use
env = ["RAYON_NUM_THREADS=8"]

[[worker]]
name = "windows-pc"
ssh = "winbox"
kinds = ["cuda", "cpu"]
dir = "roemer-cluster"
windows = true              # PowerShell over SSH
affinity = "0xFF000000"     # CPU mask; with `nice` set the job runs at Idle priority
nice = 10
```

The machines don't have to be dedicated. One that's also used for other things (a gaming PC, a laptop) can
give the cluster a few cores at low priority. On Windows, the machine does not go to sleep while a job runs, and
nothing in its power settings changes.

## A job

Each job is a small TOML file: what to build, what to run, and what it needs.

```toml
name = "tov-z4c-h0.25"
commit = "HEAD"             # resolved when added; "none": the job needs no code
requires = "cpu"            # cpu, cuda or hip
build = "cargo build --release -p roemer"
command = "./target/release/roemer run --out $JOB/out runs/tov_h025.toml"
inputs = []                 # files copied into $JOB first
priority = 0                # higher first
after = []                  # jobs that must be done first
```

Then you add it and let the cluster work through the queue:

```sh
roemer cluster add job.toml        # in the repository of the code
roemer cluster run 120             # dispatch and collect every 120 s until nothing is queued or running
roemer cluster status
roemer cluster cancel NAME         # stops a running job on its worker
roemer cluster retry NAME          # a failed or cancelled job back into the queue
roemer cluster migrate NAME        # a running job to another worker, resuming from its checkpoint
```

Results arrive in `~/.roemer-cluster/jobs/<name>/result/`. Since every `roemer` run file checkpoints, a job that
was stopped (or moved with `migrate`) continues where it was, so you can take a machine back at any time.

## Checking results on a second machine

*Since release 0.8.* A run can be done twice, on two different workers, and the two results compared value by
value. On one platform the software's results are identical bit for bit (the GPU equals the processor, a resumed
run equals a straight one), so a duplicate that differs points at a faulty machine, a broken installation or a
bug. Between operating systems the maths library can differ in the last bits (the initial data of one run
file on Linux and on Windows differ there), and the comparison says so instead of calling it an error.

```toml
name = "bbh-d10"
command = "./target/release/roemer run --out $JOB/out runs/bbh_d10.toml"
verify = true               # run a duplicate, bbh-d10.verify, on another worker
verify_minutes = 60         # optional: the duplicate only for its first hour (a segment)
verify_tolerance = 1e-9     # optional: the round-off allowed between platforms (the default)
```

```sh
roemer cluster verify NAME [MINUTES]          # a duplicate for a job added without `verify`
roemer cluster verify NAME [MINUTES] --from-checkpoint   # from the running job's latest checkpoint
roemer cluster compare NAME                   # compare again (after a retry, or by hand)
roemer cluster compare DIR DIR                # any two result folders, bit for bit
```

The duplicate `NAME.verify` is an ordinary job: it never runs on the worker of its job, and it appears in
`status`, can be cancelled and retried (`roemer cluster retry NAME.verify` checks again, also after it is done). When
both have finished, `roemer cluster` compares them and writes the verdict into `status` (`verify: identical`), into
`jobs/NAME/verify.txt` and into `verify-summary.txt` (one line per job):

```text
verdict: differs (on one platform the results must be identical bit for bit)
job:       bbh-d10 on gpu-box (linux), exit 0
duplicate: bbh-d10.verify on laptop (linux), exit 0
out/bbh_d10.h5 constraints: 412 rows identical
out/bbh_d10.h5 track: 412 rows, differing values: 3; first at row 380 (t = 189.5), column x1: 1.2345e0 vs
  1.2346e0; max |diff| 1e-4, relative to the column 2.9e-5 at row 412 (t = 205.5), column y2
```

**What is compared.** Every HDF5 output (`*.h5`: each series, column by column) and every CSV file (`*.csv`, and
the `*.csv.partial` of a testbed that has not finished) in the two job folders, row by row; not the checkpoints,
not the logs, not the HDF5 attributes (they hold the timing). CSV columns with wall-clock times (`seconds`,
`*wall*`, `*elapsed*`) are skipped. Rows are counted from 1, without the CSV header.

**The verdicts.**

| Verdict | Meaning |
|---|---|
| identical | every compared value equal bit for bit |
| round-off | the workers are on different platforms and every difference is at most `verify_tolerance` (default 10⁻⁹) times the largest magnitude in its column: the maths library, not the run |
| differs | any difference on one platform; between platforms a larger one; or a missing file or series, other columns, another number of rows, another exit code |
| inconclusive | nothing to compare yet (a segment stopped before its first output) |

The platform of a worker is `"windows"` for a Windows worker and `"linux"` otherwise; set `platform = "..."` in
`workers.toml` for anything else (a Mac). The tolerance is relative to the column, not to each value, so that
values crossing zero (a constraint, a coordinate) do not make it meaningless; 10⁻⁹ leaves seven orders of
magnitude for the growth of a last-bit difference in the initial data and is far below any discretisation
error of a run. A long or chaotic evolution (a merger, a collapse) may amplify round-off beyond it: then compare
on one platform, or raise `verify_tolerance` for that job and say so.

**Segments.** A full duplicate doubles the cost. With `verify_minutes` the duplicate is stopped after that long
(its exit shows `segment`) and the rows both runs have are compared. `--from-checkpoint` copies the running job's
folder, with its latest checkpoint, to another worker, and the duplicate continues from there: the rows that came
with the copy are skipped, so several such checks verify a long run piece by piece. The checkpoints themselves are
not compared: they are written by wall-clock time (every 15 minutes), so two machines write them at different
steps; the output series, which both runs write at the same simulation times, are compared instead. A format-2 run
writes its HDF5 file every 5 minutes and at each checkpoint, so a segment should be longer than that (shorter ones
come out inconclusive). The pumping study's format-1 runs write their CSV only at the end: verify them in full.

## A private network

The workers only need to be reachable by SSH. That's easy on one home network; for machines in different
places, `cluster/vpn/` in the
repository sets up a self-hosted WireGuard network (Headscale) with SSH keys only:

- `setup_server.sh` on the machine that coordinates the network: it needs one TCP port reachable from
  outside (3478; at home, one port forward on the router), a DNS name and an e-mail address for the
  certificate (`NR_VPN_NAME`, `NR_VPN_CONTACT`).
- `join.sh` on every other machine, with a one-time key from the server (`NR_VPN_SERVER`).

Do test it from outside before relying on it, for instance from a phone hotspot:
`curl -m 10 https://<server>:3478/key` must answer "capability version must be set". This matters because
some home routers accept a port range but forward nothing. One port is enough, and the network then relays
the traffic through the server.
