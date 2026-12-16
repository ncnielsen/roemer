# Python

The software can be used from Python and from notebooks: check and run run files, read their results as NumPy
arrays, and analyse gravitational waveforms. The simulations run in the same compiled code as with `roemer`, on
the processor or on a GPU, and give the same results bit for bit. Setting up a simulation in Python itself (an
evolver, its grid and observers as Python objects) is planned for a later release; today a simulation is
described by a [run file](run-files.md) (format 2).

## Installation

Once published, the Python module installs with pip (Linux, Python 3.9 or newer; one wheel for every Python
version):

```text
pip install numerical-relativity
```

`pip install roemer` installs the same package under the software's name. Either way the module can be imported
as `numerical_relativity` or as `roemer` (the same module).

Until then, build it from the repository with [maturin](https://www.maturin.rs) (needs Rust, see
[Installation](installation.md)):

```text
pip install maturin
cd python
maturin build --release          # a wheel in target/wheels/
pip install ../target/wheels/numerical_relativity-*.whl
```

or `maturin develop --release` inside a virtual environment. GPU runs need the same as `roemer`: an NVIDIA
driver (CUDA is loaded at run time) or, in a build with `--features hip`, ROCm. Without a GPU everything runs on
the processor.

## The interface

```python
import numerical_relativity as nr
```

| Function | What it does |
|---|---|
| `nr.check(path_or_text)` | Parses and checks a run file (a path, or its text) as `roemer check` does and returns the description (levels, points, memory, time step, observers). A wrong file raises `ValueError` with the parser's message. |
| `nr.run(path, out="results", device=None, progress=None)` | Runs a format-2 run file as `roemer run` does and returns the path of its output, `out/<name>.h5`. Resumable: started again, a run continues from its checkpoint in `out/checkpoints/`. |
| `nr.load(path)` | Reads a run's output: `.series` (series name → column name → NumPy array), `.attrs` (version, git commit, the run file's text, the result). |
| `nr.waves(path, mass, order=2, series="waves", omega0=None)` | The waveform analysis of `roemer waves`, with the same numbers: radiated energy and J_z per radius and extrapolated to infinity, and the extrapolated modes and strain. |
| `nr.version()`, `nr.extensions()`, `nr.gpu_available()` | The software's version, the extensions built in, whether a GPU can be opened. |

**Devices.** With `device=None` a run uses the run file's `[evolution] device`. A run file that asks for the GPU
runs on the processor when no GPU is present (a progress line says so; the results are the same, only slower).
`device="cpu"` or `device="gpu"` overrides the file; `"gpu"` without a GPU is an error.

**Progress.** The run's progress lines (one per output time, and the summary at the end) go to the logger
`"numerical_relativity"` at level INFO; to see them in a notebook, `logging.basicConfig(level=logging.INFO)`. Or
pass a function, `progress=print`. The run releases Python's global interpreter lock, so other threads keep
running. Ctrl-C (or an exception raised in `progress`) stops the run at its next progress line; the run resumes
from its last checkpoint when started again.

**Waveforms.** `nr.waves` returns an object with

- `radii`, `e_rad`, `j_z`: the extraction radii and the energy and z-angular momentum radiated through each
  (NumPy arrays);
- `e_rad_inf`, `j_z_inf`: the same from the modes extrapolated to null infinity (polynomial `order` in 1/R; needs
  more radii than `order`, otherwise these and the following are `None`);
- `u`: the retarded time; `psi4[(l, m)]` and `strain[(l, m)]`: complex NumPy arrays of R ψ₄,lm and R h_lm
  (h = h₊ − i h×) at infinity at the times `u`;
- `omega0`, `dt`, `l_max`, `modes`: the fixed-frequency cut-off, the sample spacing and the modes.

The method is described in [Black holes and mesh refinement](black-holes.md) and the
[output reference](outputs.md).

## An example

The star of [Your first run](first-run.md), run, loaded and plotted from a notebook:

```python
import logging
import matplotlib.pyplot as plt
import numerical_relativity as nr

logging.basicConfig(level=logging.INFO)   # show the progress lines

print(nr.check("star.toml"))              # what will be computed, and how much memory it needs
h5 = nr.run("star.toml", out="results")   # results/star.h5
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
w = nr.waves("studies/orbiting-binary/results/binary_r1m.h5", mass=1.01, order=1)
print(w.e_rad, w.e_rad_inf)               # per radius, and extrapolated
h22 = w.strain[(2, 2)]
plt.plot(w.u, h22.real, label="Re R h₂₂")
plt.plot(w.u, abs(h22), label="|R h₂₂|")
plt.xlabel("u [M]")
plt.legend()
```

`w.psi4[(2, 2)]` plotted the same way shows Ψ₄ itself; `numpy.unwrap(numpy.angle(h22))` its phase, whose
derivative is the wave's frequency.
