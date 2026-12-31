# Introduction

<p align="center"><img src="https://numericalsolution.com/img/roemer/roemer-logo.svg" alt="Roemer" width="300"></p>

Welcome. This guide is for anyone who wants to simulate spacetime with **Roemer**, the numerical-relativity
software whose crates are `roemer`, `roemer-core` and `roemer-gpu`: black holes
that orbit and merge, neutron stars that oscillate or collapse, and the gravitational waves they send out. The
software is open source, written in Rust, and runs on the processor or on an ordinary graphics card, with
computationally equivalent results (identical to the last bit).

You don't need to know Rust to use it. A simulation is a short text file that says what to set up, how long to
run and what to measure. One command runs it and writes everything into a single file that Python, or any tool
that reads HDF5, can open.

The guide has six parts, one for each question you may come with.

## How do I start?

[Install it](installation.md), then follow [your first run](first-run.md): a neutron star on a laptop in a few minutes. Before you use
the software for science, read the [known limitations](known-limitations.md).

## How do I simulate …?

- **Black holes:** [black holes and mesh refinement](black-holes.md), and [the generalized harmonic formulation](generalized-harmonic.md) with the inside of the hole cut out
- **Neutron stars:** [a first star](fluids.md), [nuclear matter and the atmosphere](neutron-star-matter.md), [collapse and refined grids](neutron-star-collapse.md), [magnetic fields](magnetic-fields.md) and [neutrinos](neutrinos.md)
- **Pairs of neutron stars:** initial data from [LORENE](lorene.md) or [FUKA](fuka.md)
- **Other starting points:** [a general solver of the constraint equations](initial-data.md), for black holes and matter
- **The early universe:** [cosmology](cosmology.md)
- **Other fields and theories:** [boson stars](boson-stars.md), [Proca stars](proca-stars.md), [superradiance](superradiance.md) and [scalar–Gauss–Bonnet gravity](scalar-gauss-bonnet.md)
- **Tests of the method:** [the standard benchmarks](benchmarks.md) and [hyperboloidal slices](hyperboloidal.md)

## How do I read the results?

A run writes one HDF5 file, and [the output reference](outputs.md) says what is in it. The waves are read [on the spheres of a
run](waveforms.md) or carried out [to infinity](null-infinity.md).

## How do I run it larger, or continue a run?

[The commands](commands.md) check, run and resume a run file, and [checkpoints](checkpoints.md) let a run stop and go on. Larger runs use
[a graphics card, RAM expansion or several cards](gpu.md), and many runs spread over [several machines](cluster.md).

## Where do I look something up?

The [run-file reference](run-files.md) is the chapter you'll come back to most, beside the list of [every key](run-file-keys.md). There
are also chapters on [the numerical options](numerical-options.md) and on [units and names](conventions.md).

## How do I build on it?

Use the software [from Rust](library.md) or [from Python](python.md), add [your own matter](matter.md) or
[an extension](extensions.md). [Design](design.md) explains how it is built inside, and [Running the tests](validation.md) how to check
a change.

## Elsewhere

What the software can and can't do yet is on the
[Software](https://numericalsolution.com/software.html) pages, the evidence that it is right on
[Verification](https://numericalsolution.com/verification.html), and what comes next on the
[Roadmap](https://numericalsolution.com/roadmap.html). The API reference is on
[docs.rs](https://docs.rs/roemer-core). Questions and ideas are welcome by email (the address is at the bottom of every page of
[numericalsolution.com](https://numericalsolution.com/)); reports of anything that doesn't work go to the
[issues](https://github.com/ncnielsen/roemer/issues).
