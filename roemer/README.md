<p align="center"><img src="https://numericalsolution.com/img/roemer/roemer-lockup.svg" alt="Roemer" width="420"></p>

# Roemer

**Roemer** is open-source numerical-relativity software in Rust. It solves Einstein's equations for black holes,
neutron stars and gravitational waves, on the processor or on an NVIDIA or AMD graphics card, and every GPU result
is checked to be computationally equivalent to the processor's (identical to the last bit).

This crate is the program `roemer`. You describe a simulation in a short TOML file; `roemer` checks it, runs it and
writes one HDF5 file with the results. Website, guide, research and verification: <https://numericalsolution.com>.

## What you need

- **Rust**, stable, 1.88 or newer ([rustup.rs](https://rustup.rs)). Everything runs on the processor of any machine.
- **For an NVIDIA card:** the NVIDIA driver and the NVRTC library (part of the CUDA toolkit, or the `cuda-nvrtc`
  package). No CUDA toolkit is needed to build: the kernels are compiled at run time for the card found.
- **For an AMD card:** Linux with ROCm (the HIP runtime and hipRTC).

## Install

```sh
cargo install roemer
```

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

```sh
roemer check first.toml                  # reads and checks the file, estimates memory; runs nothing
roemer run --out results first.toml      # writes results/first.h5
```

The result is one HDF5 file with the central density, rest mass and central lapse over time, the run file and the
code version. Add `[device]` with `kind = "gpu"` to run on the graphics card, with the same results to the
last bit. The guide walks through this run: [Your first run](https://numericalsolution.com/docs/first-run.html).

## What else it does

```sh
roemer run --out results a.toml b.toml   # a queue; stop with Ctrl-C and run the same command again to resume
roemer run --from CHECKPOINT new.toml    # branch a run from a checkpoint with changed numerics
roemer testbed gauge-wave-0.01           # the community "Apples with Apples" tests
roemer waves results/run.h5 --mass 1     # gravitational waveforms from a run's output
roemer cluster run 120                   # independent runs on several machines over SSH (feature "cluster")
roemer extensions                        # the extensions built in
```

Run files cover black holes (punctures, binaries, horizons), neutron stars (TOV stars, LORENE and FUKA binaries,
piecewise polytropes and nuclear tables, magnetic fields, neutrinos), boson and Proca stars, mesh refinement (boxes follow black
holes, neutron stars and boson stars), and observers for constraints, waves, horizons, fluids, tracers and fields; excised black holes at rest in general relativity and in scalar–Gauss–Bonnet gravity; and a
radiation-filled expanding universe. Every key: [Run files](https://numericalsolution.com/docs/run-files.html).

## As a library

```toml
[dependencies]
roemer = { version = "0.16", default-features = false }   # the library only, without the program
```

This crate re-exports the core crate [`numerical-relativity`](https://crates.io/crates/numerical-relativity)
unchanged, with the same version; the GPU backend is
[`numerical-relativity-gpu`](https://crates.io/crates/numerical-relativity-gpu). API:
[docs.rs/roemer](https://docs.rs/roemer).

## From Python

```sh
pip install roemer
```

```python
import roemer as nr
res = nr.load(nr.run("first.toml", out="results"))
print(res.series["fluid"]["rho_c"])
```

## More

- [Get started](https://numericalsolution.com/get-started.html) and the [user guide](https://numericalsolution.com/docs/)
- [Verification](https://numericalsolution.com/verification.html): how the results are checked, and the reproductions of published papers
- [Research](https://numericalsolution.com/research.html): research projects done with Roemer
- Source: <https://github.com/ncnielsen/roemer> · Licence: MIT OR Apache-2.0

The name honours Ole Rømer, who showed in 1676 that light takes time to travel.
