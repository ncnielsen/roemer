# The commands of the program

Everything that you do with run files goes through one program, `roemer`. `roemer --help` shows the options of all commands. An option that a
command does not know, or that would have no effect, is refused by name.

| Command | What it does |
|---|---|
| `roemer run FILE...` | run each run file; resumable (finished runs are skipped, interrupted ones continue from their [checkpoint](checkpoints.md)); `--from CHECKPOINT` [branches](checkpoints.md#branching-from-a-checkpoint) from another run |
| `roemer check [--data] FILE...` | read each file and report the grid, the boxes and the memory, without running it; it says where the run ends when `t_end` is not a whole number of steps, and it [suggests values of options](numerical-options.md#what-roemer-check-suggests) that were measured to be better for such a run; `--full` prints each file with every default written out |
| `roemer assist --listen ADDRESS:PORT --from ADDRESS` | the helper on the second computer of a run on two computers ([Several cards and two computers](gpu.md#several-cards-and-two-computers)) |
| `roemer testbed TEST` | a standard "Apples with Apples" [testbed](benchmarks.md) |
| `roemer waves FILE.h5 --mass M` | the Ψ₄ modes of a `waves` observer: radiated energy and angular momentum through each sphere, at infinity from each sphere and by extrapolation, the strain ([Waveforms](waveforms.md)) |
| `roemer cce RUN.h5` | Cauchy-characteristic extraction: the strain, news and Ψ₄ at [null infinity](null-infinity.md) from a `cce_worldtube` record |
| `roemer cce memory CCE.h5` | the displacement memory and the balance-law report of a `roemer cce` output |
| `roemer fuka-points FILE.toml`, `roemer lorene-points FILE.toml` | the grid points at which FUKA's or LORENE's exporter evaluates a data set (a [binary](lorene.md) of neutron stars, or [one black hole](black-holes.md#a-single-black-hole-from-fuka) from FUKA) |
| `roemer convert FILE...` | write a run file for each file an extension converts |
| `roemer extensions` | list the extensions built in and the run-file pieces they add |
| `roemer --version` | the version and the git commit it was built from |
| `roemer cluster COMMAND` | runs on several machines ([Running on several machines](cluster.md)) |

**Which files to give.** `roemer run` and `roemer check` take several run files at once. With `--out DIR` the outputs go to that folder, and
the checkpoints to `checkpoints` in it. Several files on a graphics card can have their [initial data prepared ahead](gpu.md#several-runs-in-a-row-initial-data-prepared-ahead).

**No command writes over a file that it reads.** If the output would replace the file you gave, also by another spelling of its path or through a link, the
command stops before it writes and says so: give the output another name.

**Exit codes,** for scripts: 0 done; 1 refused before anything ran, or a command other than `run` and `testbed` failed; 2 the command line is not
understood; 3 a run failed (the other files were run). Failures are said on the error output.
`roemer cluster compare` ends with 1 when the results differ and with 2 when [nothing could be compared](cluster.md#checking-results-on-a-second-machine).

The [Python module](python.md) runs and checks run files with the same compiled code.
