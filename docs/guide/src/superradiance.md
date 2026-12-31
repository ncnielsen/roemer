# Superradiance round a spinning black hole

A light, massive field round a fast-spinning black hole can take energy and angular momentum out of the hole and grow. Roemer computes this for a
[Proca field](proca-stars.md), without the field's effect on the hole. It runs from a program, not from a run file.

## Running it

`roemer_core::fields::superradiance`, an [internal module](library.md#what-you-can-rely-on), evolves the Proca field as a test field on a fixed Kerr background in
Cartesian Kerr–Schild coordinates, on the boxes and the excision of the generalized harmonic module (a spheroid
inside the horizon, its surface points copying time derivatives along the ingoing null direction). The program
`gpu/examples/superradiance.rs` runs it on the GPU and writes the field's energy and angular momentum outside the
horizon against time; `SR_FILTER` makes cleaner start data by filtering an earlier run in time.

The commands of the runs and their data are in the folder
[`benchmarks/superradiance`](https://github.com/ncnielsen/roemer/tree/main/benchmarks/superradiance).

## What to watch for

The programs refuse a layout whose finest box does not hold the ergoregion, √(4M² + a²) from the hole, and four points
beyond it (`fields::superradiance_layout::check`; the message names the points per side that would; `SR_ANY_LAYOUT=1`
runs such a layout anyway, for diagnostics): with the box's faces inside the ergoregion, a field grows by itself near
the horizon.

It is **compared with a paper at one configuration only**: spin 0.99M, Mμ = 0.4, the m = 1 mode, finest spacing 0.05M. Compared with Dolan 2018
(arXiv:1806.01604): passed, narrowly. The frequency agrees; the growth rate is 4.7 % low, where 5 % is allowed
([Fundamental fields](https://numericalsolution.com/verification/fundamental-fields.html)). The difference is not explained,
and no finer grid has confirmed it. For another spin, mass or spacing, compare with a known rate first.
