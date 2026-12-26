# Evidence: how to repeat the checks

The programs here were written for the review and run in a copy of the repository (the commit before the tag `v0.15.0`, same program code), never in the repository itself. They are kept so that a
finding can be repeated before anybody acts on it. They are not production code and are not meant to be merged. Paths were replaced: `<REPO>` is the
root of a checkout, `<SCRATCH>` and `<TARGET>` are free to choose.

Most Rust programs are small packages with a path dependency on the solver:

```toml
[dependencies]
numerical-relativity = { path = "<REPO>/solver", features = ["internals"] }
```

```sh
CARGO_TARGET_DIR=<TARGET> cargo build --release --offline
```

The Python programs need numpy, scipy, sympy, mpmath and h5py.

| Folder | Belongs to | What it holds |
|---|---|---|
| `stepper/` | RW-6a, 3.4 | the time step as a list of operations: `schedule.rs` (plan, executor, checker), comparison with today's trees, planted faults; results in `out/` |
| `kernels/onesource/` | RW-5a, RW-5b, 6.1 | `convert.py` turns the present source into generic Rust; `real.rs`, `emit.rs`, `lanes.rs` run and print it; `timing_quiet.log` |
| `gh-sgb-cosmo/` | GSC-1 to GSC-13, 6.2 | `p1`, `p2`: equations against own geometry; `p4_band`: the outer band; `p6_parse`: run files; `p9_perf/src/fast.rs`: the rearranged right-hand side |
| `spacetime/` | SPT-1 to SPT-6 | `check/`: the four Z4 systems against physical equations; `mut/`: wrong versions; `probe2/`: frozen gauge, floor, boundary |
| `hydro/` | HYD | `hyd/`: force balance, moving star, long runs; `bal.txt`, `rest_*.txt` |
| `mesh/` | MSH | reflection at interfaces in one and two dimensions, box bookkeeping |
| `verification/` | VRF | `j10/mut.py`: planted faults for the judge of the ten checks; `j15/` for the later judge |
| `multi/` | MUL | random trees on emulated cards, a relay that cuts and delays the link |
| `run/keytable/` | RW-10, 3.8, RUNL-17 | a working prototype of the table of keys: reader, ranges, identity, guide text |
| `run/`, `initial-data/`, `analysis/`, `eos-mhd/` | RUNL, IDA, ANA, MAG | probes of those parts |
| `test-quality/` | 5.2 | the planted-fault campaign: `gen.py` (makes the switchable faults), `campaign.py` (runs the tests), the list of faults, results |
| `kernels/tape.h`, `kernels/check_all.sh` | 08_keep.md | a number type that remembers how each result was made: compares the operations of a kernel with those of the Rust text |
| `lead/nv/` | RW-25, RW-26, 6.4 | counts of the card's instructions, made with NVIDIA's compiler; see its README |
| `lead/rw25/` | RW-25 | the change as a patch for a scratch copy (**not approved**), kernel and Rust text together, and what the emulated tests say |
| `lead/ptx/` | RW-2, 5.4, 6.4 | the card's kernels as NVIDIA's compiler makes them, translated to C and run in the project's emulated tests; counts per kernel |
| `lead/band/` | RW-15, MSH-5, 6.3 | the edge of a refined box interpolated once per step of the parent: a patch for a scratch copy (**not approved**), what the emulated tests say, counts before and after |
| `lead/profile/` | 6.3 | a small sampling profiler and where two whole runs spend their time |
| `lead/two_runs/` | RUNL-4, RUNL-6 | two processes with one run name; a panic in the first of two files |
| `lead/judge_codes/` | VRF-D | the exit codes of the judges, with failed marks and with an empty folder |
| `lead/gauge_edge.py` | MAG-1 | the outer edge's rules on a vector potential without a magnetic field, in two dimensions |
| `lead/common_horizon/` | ANA-2 | `two_surfaces.py`: both common surfaces of two holes at rest without a grid; `probe/`: which one the library's finder returns from which start |
| `lead/card_memory/` | MEM-1, RW-14, 6.5 | `memory.py`: the project's memory formula and what is left without buffers nobody reads; `star33.py`: the stage kernel with 33 and with 22 fields |
| `lead/fewer_ops/` | RW-25, RW-26, 6.4 | `src/cheaper.rs`: the recorded program with fewer divisions and with fused operations; the other files are those of `kernels/onesource/src` |
| `lead/tau_check/` | HYD-2 | `table.py` (writes an equation-of-state table with bound matter), run files, logs |
| `lead/id_check/` | IDA-1 to IDA-5 | run files and logs: reference binary with both solvers, stars with `tov` and `xcts`, two stars |
| `lead/moving_star/` | VRF-K, 9.3 | `theory.py`: the calculated path; `speed.py`: against the project's stored curves (check 6 on `main`, copies not included); two run files, results in 9.3 |
| `lead/sgb_zone/` | GSC-14 | the scalar field on a hole in one dimension, with and without the switch-off zone; `compare.txt`. `zone_near.toml` and `zone_far.toml` were prepared and not run |
| `lead/gauge_wave/` | GSC-15 | the error of the gauge wave read from the stored norms of check 8 |
| `lead/outer_edge/` | 9.4 | algebra and small runs of the outer edge's rule |
| `lead/star_faces/` | HYD-1, RW-20, 4.2 | force on a star at rest on boxes, for four ways to bring the metric to cells and faces |
| `lead/fld_main/` | FLD-3 | the bad stars run again on `main` |
| `lead/` | other second looks | `metric_check/star.py` (own star, HYD-1), `gh_user/` (run files of GSC-1 and GSC-2), `run_user/`, counts of lines, repeats and changes |

A file that is equal to one in another folder is kept once. Left out because of their size: inputs that the programs make themselves, copies of the solver, builds.
