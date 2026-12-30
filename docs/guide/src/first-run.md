# Your first run

The quickest way to get a feel for the software is to run something real. Here you'll evolve a neutron
star, a relativistic fluid coupled to Einstein's equations, at a coarse resolution on the CPU. It takes
about two and a half minutes on a laptop with 8 threads, and by the end you'll have written a run file,
run it, and read the results.

## 1. Write a run file

A run file says what to set up, how long to evolve it and what to measure along the way. Save this as
`first.toml`:

```toml
format = 4
defaults = "0.18"
system = "fluid"         # a star: matter and the spacetime about it

[grid]
spacing = 0.5            # grid spacing (units G = c = M☉ = 1)
points = 41              # per side: the box is [-10, 10]³

[initial_data]
kind = "tov"             # an equilibrium star, polytrope p = K ρ^Γ
rho_c = 1.28e-3          # its central density: mass 1.40
k = 100.0                # K

[fluid.eos]
kind = "gamma_law"
gamma = 2.0              # Γ
[fluid.atmosphere]
rho_atm = 1e-10          # the thin gas that fills the empty space

[gauge]
eta = 2.0                # damping of the shift

[evolution]
t_end = 50.0
[evolution.damping]
kappa1 = 0.02            # damping of the constraints

[[observe]]
kind = "fluid"           # central density, rest mass, central lapse
every = 1.0

[[observe]]
kind = "constraints"     # how well Einstein's constraints hold
every = 5.0
r_out = 8.0
```

Most keys have a default and may be left out. Those that set a scale of your problem, such as `rho_atm`, `eta` and `kappa1`, are
required, and `roemer` names any that is missing (see the [run-file reference](run-files.md)).

## 2. Check it

Before you spend time on a run, it's worth letting `roemer` look over the file:

```sh
roemer check first.toml
```

This parses the file and prints the grid, its memory and the observers, and lays out the boxes, without setting
up the initial data, so a file meant for a larger computer can be checked on a laptop. It warns when the memory
estimate exceeds what this machine has available (and then doesn't lay out the boxes either), and when the file
asks for the GPU (`[device] kind = "gpu"`) and no usable card is found, with the driver's reason. It also tells you how long the first disturbance
from the outer edge needs to the star: here 6.4, long before the end at 50 ([how far away the edge should be](run-files.md#how-far-away-the-edge)). It ends with exit code 1 if anything is wrong, such as a
box too small for the star. `roemer check --data first.toml` also sets up the initial data, as the run will.
It then says, as the run's log does before the first step, which mass was asked for and which was obtained: here the star's
rest mass and that of its matter on the grid. A star whose mass differs from the one asked for by more than 1 % gives a warning.

## 3. Run it

```sh
roemer run --out results first.toml
```

`roemer` builds the star's initial data, then evolves the fluid and the Z4c equations together. As it
goes, progress lines report the time and the wall-clock time.

**Stopping and resuming:** you can stop with Ctrl-C at any time. Running the same command again
continues from the last checkpoint (written every 15 minutes by default). A run whose output says it completed,
made from the same run file, is skipped with a message; `roemer run --rerun` computes it again and replaces its
output.

**In scripts:** `roemer` says how it ended with its exit code. 0: done. 1: refused before anything ran (a run file with a
mistake), or a command other than `run` and `testbed` failed. 2: the command line is not understood; an option that the
command does not know is refused by name. 3: a run failed; the other files given were still run. What went wrong is on
standard error.

A resumed run gives a result computationally equivalent (identical to the last bit) to an uninterrupted one's.

## 4. The results

Everything ends up in `results/first.h5`, a single HDF5 file: a group per observer with one dataset per
column, and the run file, the program version and the git commit as attributes. You can read it with any
HDF5 tool, for example in Python with h5py:

```python
import h5py
f = h5py.File("results/first.h5")
print(list(f["fluid"]), f["fluid/rho_c"][-1])
```

In a clone of the repository an example of the software prints a group as CSV:

```sh
cargo run --release -p roemer-core --example h5dump -- results/first.h5 fluid
```

```text
# fluid: t, rho_c, rho_max, rest_mass, alpha_c
0.000000e0, 1.280000e-3, 1.280000e-3, 1.506135e0, 6.698612e-1
...
5.000000e1, 1.106951e-3, 1.106951e-3, 1.506017e0, 6.632788e-1
```

The rest mass is conserved to 10⁻⁴. The central density, on the other hand, drifts down by 13% over
this run, and it's worth knowing why: the box ends at 10, close to the star, whose radius is about 8, and the outer
boundary disturbs it from t ≈ 15 on. With `points = 81` at the same spacing, a box twice as wide (eight times the points),
the density stays within 1.6% to t = 50. Halving the spacing in the small box helps little: the drift is then 11%. [Fluids](fluids.md) shows the converged
oscillation frequencies against the published ones, and the [list of observers](run-files.md#observers)
explains the columns. All commands of the program are listed under [Commands](library.md#commands).

## 5. On a GPU

If you have a suitable graphics card, add a `[device]` table:

```toml
[device]
kind = "gpu"
```

The results are computationally equivalent. An RTX 4090 took the steps of such a star, with 49³ points, about 40 times as fast as the eight
threads of a laptop's processor (measured in December 2026 with a development version of 0.4). The same key runs black holes with mesh refinement on the GPU (see
[Black holes and mesh refinement](black-holes.md)).

From here, the [run-file reference](run-files.md) is where you'll find everything else a run file can say.
