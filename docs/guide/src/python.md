# Python

The software can be used from Python and from notebooks: check and run run files, read their results as NumPy
arrays, and analyse gravitational waveforms. The simulations run in the same compiled code as with `roemer`, on
the processor or on a GPU, and give results that are computationally equivalent (identical to the last bit). Setting up a simulation in Python itself (an
evolver, its grid and observers as Python objects) is not available: a simulation is
described by a [run file](run-files.md).

## Installation

The Python module installs with pip (Linux, Python 3.9 or newer; one wheel for every Python
version):

```text
pip install roemer
```

```python
import roemer as nr
```

If the package `numerical-relativity` is installed too, remove it, and install `roemer` again afterwards: both hold the folder `roemer`,
and removing one takes files of the other with it. `import roemer` warns when it finds that package.

```text
pip uninstall numerical-relativity
pip install --force-reinstall --no-deps roemer
```

To build it yourself from the repository, use [maturin](https://www.maturin.rs) (needs Rust, see
[Installation](installation.md)):

```text
pip install maturin
cd python
maturin build --release          # a wheel in target/wheels/
pip install ../target/wheels/roemer-*.whl
```

or `maturin develop --release` inside a virtual environment. GPU runs need the same as `roemer`: an NVIDIA
driver (CUDA is loaded at run time) or, in a build with `--features hip`, ROCm. Without a GPU everything runs on
the processor.

## The interface

```python
import roemer as nr
```

| Function | What it does |
|---|---|
| `nr.check(path)`, `nr.check(text=...)` | Parses and checks a run file as `roemer check` does, without running it, and returns a `Check` (below). `data=True` also sets up the initial data, as `roemer check --data`. |
| `nr.run(path, *, out="results", device=None, progress=None, name=None)`, `nr.run(text=..., name=...)` | Runs a run file as `roemer run` does and returns the path of its output, `out/<name>.h5`. Resumable: started again, a run continues from its checkpoint in `out/checkpoints/`. It does not replace the completed result of another run given with `text=` (below). |
| `nr.load(path)` | Reads a run's output into a `Results`: `.series` (series name → column name → NumPy array), `.attrs` (version, git commit, the run file's text, the result). |
| `nr.waves(results, *, mass, order=2, series="waves", omega0=None)` | The waveform analysis of `roemer waves`, with the same numbers, of a `Results` or an output's path: radiated energy and J_z per radius and extrapolated to infinity, and the extrapolated modes and strain. |
| `nr.version()`, `nr.extensions()`, `nr.gpu_available()` | The software's version, the extensions built in, whether a GPU can be opened. |

**Run files.** A run file is given as a path (a `str` or a `pathlib.Path`) or as its text with `text=`; the run's
name is the file name without extension, `"run"` for text, or `name=`. The module reads run files as `roemer`
does, with the built-in kinds and tables: black holes, stars, LORENE and FUKA data, boson and Proca stars, tabulated
equations of state, `[neutrinos]`. The exception: it cannot check or run generalized harmonic and scalar–Gauss–Bonnet
files; run those with the program `roemer` (`nr.load` reads their output). A string that holds the text itself is
refused as the first argument.

**Many runs in a loop.** Give each run given with `text=` a name of its own, which is also the name of its output:

```python
for rho_c in (1.0e-3, 1.2e-3, 1.4e-3):
    nr.run(text=star.replace("RHO_C", str(rho_c)), name=f"star_{rho_c}")
```

If `out/<name>.h5` is the completed result of a run with other settings, `nr.run(text=...)` runs nothing and raises `OutputError`. The same run again is
accepted: comments, the order of the keys and the device do not make it another one.

**What `check` returns.** A `Check` with

- `kind`: the initial data's kind (`"tov"`, `"punctures"`, `"boson_star"`, …); `format`: `"format 4"`, or the
  extension that reads the file;
- `grid`: levels, points, spacing (coarsest and finest), centre, and whether the boxes follow the punctures, are
  adaptive or hold chains;
- `memory_gb`: the processor memory the run needs, and `available_gb`, what this machine has;
- `device`, `observers` (their kinds in order), `sections` (tables such as `neutrinos`);
- `warnings`: problems that do not stop the check (more memory than the machine has, then the boxes are not laid
  out; a GPU file on a machine without a GPU, which `nr.run` then runs on the processor; a constraint damping too strong
  for the time step); `notes`: what the
  reader says about the file (a default that a later version has changed, for example);
- `suggestions`: [values of options that were measured to be better for this kind of run](numerical-options.md#what-roemer-check-suggests);
  `without_advice`: the numerical options that the run can use, its file does not set and for which there is no suggestion;
- `description`: what `roemer check` prints; `str(c)` is `"format 4: "` and the description. `c.as_dict()` gives every field as a `dict`.

**Errors.** A wrong run file raises `RunFileError` with the parser's or the checks' message. The errors of the
software are subclasses of `RoemerError`:

| Exception | When | Also a |
|---|---|---|
| `RunFileError` | the run file cannot be read or fails its checks | `ValueError` |
| `DeviceError` | `device="gpu"` without a GPU, an unknown device, or a GPU stepper that cannot be made | `ValueError` |
| `InitialDataError` | the initial data cannot be set up (a solver that does not converge, a data file that is missing or does not fit) | `RuntimeError` |
| `CheckpointError` | a checkpoint that cannot be resumed (another run file's) or written | `RuntimeError` |
| `RunError` | the run failed while evolving | `RuntimeError` |
| `OutputError` | an output file that cannot be read, a series it does not have, or a result or input file that a run would replace | `ValueError` |
| `WaveformError` | a `waves` series that cannot be analysed | `ValueError` |
| `ExtensionError` | an extension built into the module cannot be registered (two claim one kind or table) | `RuntimeError` |

A missing file is `FileNotFoundError`. The class is the kind of the core's error (`roemer_core::Error`, see
[Using the library](library.md#errors)), not read from its message: `RunFile` (and `Eos`) is `RunFileError`,
`InitialData` `InitialDataError`, `Checkpoint` `CheckpointError`, `Device` `DeviceError`, `Output` `OutputError`,
`Waveform` `WaveformError`, `Extension` `ExtensionError`; a failure while evolving (`Numerics`) and anything else is a `RunError`.

**Devices.** With `device=None` a run uses the run file's `[device] kind`. A run file that asks for the GPU
runs on the processor when no GPU is present (a progress line says so; the results are the same, only slower).
`device="cpu"` or `device="gpu"` overrides the file; `"gpu"` without a GPU is an error.

**Progress.** The run's progress lines (one per output time, and the summary at the end) go to the logger
`"roemer"` at level INFO; to see them in a notebook, `logging.basicConfig(level=logging.INFO)`. Or
pass a function, `progress=print`. The run releases Python's global interpreter lock, so other threads keep
running. Ctrl-C (or an exception raised in `progress`) stops the run at its next progress line; the run resumes
from its last checkpoint when started again.

**Waveforms.** `nr.waves` returns an object with

- `radii`, `e_rad`, `j_z`: the extraction radii and the energy and z-angular momentum radiated through each
  (NumPy arrays);
- `e_rad_inf`, `j_z_inf`: the same from the modes extrapolated to null infinity (polynomial `order` in 1/R; needs
  more radii than `order`, otherwise these and the following are `None`);
- `e_rad_formula`, `j_z_formula`: the same at null infinity from each sphere alone, by the published formula at order 2;
- `vectors`: the angular vectors of the record's Ψ₄;
- `u`: the retarded time; `psi4[(l, m)]` and `strain[(l, m)]`: complex NumPy arrays of R ψ₄,lm and R h_lm
  (h = h₊ − i h×) at infinity at the times `u`;
- `omega0`, `dt`, `l_max`, `modes`: the fixed-frequency cut-off, the sample spacing and the modes;
- `notes`: a list of sentences on what makes the numbers doubtful, empty when nothing does.

The method, and which radii and samples it needs, is described in [Waveforms](waveforms.md).

## An example

The star of [Your first run](first-run.md), run, loaded and plotted from a notebook:

```python
import logging
import matplotlib.pyplot as plt
import roemer as nr

logging.basicConfig(level=logging.INFO)   # show the progress lines

c = nr.check("first.toml")                # what will be computed, and how much memory it needs
print(c)                                  # the description, as roemer check prints it
print(c.kind, c.grid.points, c.memory_gb, c.warnings)
h5 = nr.run("first.toml", out="results")  # results/first.h5
res = nr.load(h5)
res                                       # the series and their columns

fluid = res.series["fluid"]
plt.plot(fluid["t"], fluid["rho_c"] / fluid["rho_c"][0])
plt.xlabel("t [M☉]")
plt.ylabel("ρ_c / ρ_c(0)")
```

For a run with a `waves` observer, for example the binary in the repository's benchmarks, the (2,2) strain at
infinity is

```python
res = nr.load("verification/orbiting-binary/results/binary_r1m.h5")
w = nr.waves(res, mass=1.01, order=1)     # or the path itself
print(w.e_rad, w.e_rad_inf)               # per radius, and extrapolated
h22 = w.strain[(2, 2)]
plt.plot(w.u, h22.real, label="Re R h₂₂")
plt.plot(w.u, abs(h22), label="|R h₂₂|")
plt.xlabel("u [M]")
plt.legend()
```

`w.psi4[(2, 2)]` plotted the same way shows Ψ₄ itself; `numpy.unwrap(numpy.angle(h22))` its phase, whose
derivative is the wave's frequency.
