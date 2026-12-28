<p align="center"><img src="https://numericalsolution.com/img/roemer/roemer-lockup.svg" alt="Roemer" width="420"></p>

# Roemer for Python

**Roemer** is open-source numerical-relativity software. It solves Einstein's equations for black holes, neutron
stars and gravitational waves, on the processor or on an NVIDIA graphics card, and every GPU result is checked
to be computationally equivalent to the processor's (identical to the last bit). Website, guide, research and verification: <https://numericalsolution.com>.

From Python you describe a simulation in a short TOML file, run it, and get the results back as NumPy arrays. The
simulation runs in the same compiled code as the program `roemer`.

## Install

```sh
pip install roemer
```

Wheels for Linux x86_64 and Python 3.9 or newer; elsewhere pip builds it from source (needs Rust). The graphics card
is used when an NVIDIA card with its driver is present; otherwise the processor.

## A first run

A neutron star coupled to Einstein's equations, about two and a half minutes on a laptop. Save as `first.toml`:

```toml
format = 4
defaults = "0.17"
system = "fluid"

[grid]
spacing = 0.5
points = 41

[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0

[evolution]
t_end = 50.0
[evolution.damping]
kappa1 = 0.02

[[observe]]
kind = "fluid"
every = 1.0
```

Then:

```python
import roemer as nr

c = nr.check("first.toml")                    # checks the file; runs nothing
print(c)                                      # what it describes; c.memory_gb, c.grid, c.warnings
res = nr.load(nr.run("first.toml", out="results"))
print(res.series["fluid"]["rho_c"])           # the central density over time, as a NumPy array
```

`res.attrs` holds the code version and the run file, so every result says how it was made. Add `[device]` with
`kind = "gpu"` to run on the graphics card, with computationally equivalent results.

## What you can do

| | |
|---|---|
| `nr.check(path)` | check a run file and describe it: kind, grid, memory, warnings (a `Check`) |
| `nr.run(path, *, out="results", device=None)` | run it; started again, it continues from its checkpoint |
| `nr.load(path)` | read a run's output: `.series` (NumPy arrays) and `.attrs` |
| `nr.waves(res, mass=M)` | gravitational waveforms of a loaded output: radiated energy and angular momentum, extrapolated modes and strain |
| `nr.version()`, `nr.gpu_available()` | the version, and whether a graphics card can be used |

`check` and `run` also take the run file's text: `nr.check(text=...)`. A wrong file raises `nr.RunFileError` with
the reader's message; every error of the software is an `nr.RoemerError`.

Run files cover black holes, neutron stars, boson and Proca stars, mesh refinement (boxes follow black holes, neutron
stars and boson stars), and observers for constraints, waves, horizons, fluids and fields: [Run files](https://numericalsolution.com/docs/run-files.html).
The whole Python interface: [Python](https://numericalsolution.com/docs/python.html).

## More

- [Get started](https://numericalsolution.com/get-started.html) and the [user guide](https://numericalsolution.com/docs/)
- [Verification](https://numericalsolution.com/verification.html): how the results are checked, and the reproductions of published papers
- [Research](https://numericalsolution.com/research.html): research projects done with Roemer
- Source: <https://github.com/ncnielsen/roemer> · Licence: MIT OR Apache-2.0

If the package `numerical-relativity` is installed too, run `pip uninstall numerical-relativity` and then
`pip install --force-reinstall --no-deps roemer`: both hold the folder `roemer`.

The name honours Ole Rømer, who showed in 1676 that light takes time to travel.
