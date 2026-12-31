# Waveforms from the spheres of a run

The observer `waves` records the modes of Ψ₄ on spheres at finite radius. This chapter says how to turn them into the
energy, the angular momentum and the strain far away. For precise waveforms there is a second way, the
[characteristic extraction](null-infinity.md), which needs a record of its own (`cce_worldtube`) from the run.

## What to record

```toml
[[observe]]
kind = "waves"
every = 0.5
radii = [40.0, 60.0, 80.0]   # spread over a factor of two or more
```

Choose radii that are spread over a factor of two or more, and `every` so that there are 20 or more samples per period. Each sphere must keep
6 cells from a box's face; nearer there is no Ψ₄. The other keys are in [the list of keys](run-file-keys.md#observe), and what the output says
about its spheres is in the [output reference](outputs.md#waves-short-waves).

## `roemer waves`

```sh
roemer waves results/binary.h5 --mass 1.0
```

The whole command is
`roemer waves FILE.h5 --mass M [--series waves] [--order 2] [--omega0 W] [--method polynomial|formula] [--out FILE.csv]`. It gives you the radiated
energy and angular momentum

- through each sphere as recorded. At finite radius Ψ₄ is too strong: the grid's observers do not use the standard (Kinnersley's) tetrad, which makes
  Ψ₄ larger by 1/(1 − 2M/R), and the near zone adds terms in 1/(ωR). This holds for every code that reads Ψ₄ at finite radius;
- at infinity from each sphere alone, by the published formula that corrects both (Nakano et al. 2015, arXiv:1503.00718, for a hole without spin), at orders 1 and 2.
  Take the outermost sphere at order 2; the other spheres and order 1 show how far to trust it. The error grows with l and with the wavelength over R;
- at infinity by a polynomial in 1/R of the given order, fitted across the radii at equal retarded time. Use radii spread over a factor of two or more and 20 or more
  samples per period; a fit of order 2 enlarges every small error of the spheres. **The default is order 2. For spheres as close as r = 30 to 50M and about 13 samples per period, `--order 1` is the safer choice for the waveform;** a `note:` says when
  the samples are too few for order 2. On our equal-mass binary, recorded so, the (2,2) mode of Ψ₄ misses the catalogue's by 0.0008 at order 1 and by 0.0095 at order 2 (mismatch; read from an output without the attribute `psi4_vectors`, corrected as [described below](#outputs-without-psi4_vectors)). The formula above does better than either.

With `--out` you get a CSV of R ψ_lm and the strain R h_lm at infinity, by the polynomial, or with `--method formula` from the outermost sphere at order 2.

From Python, `nr.waves` makes [the same analysis](python.md#the-interface).

## What to watch for

Lines that begin with `note:` say what makes the numbers less certain: a wave that has not come and gone within the run (the integration takes
the series as periodic), spheres that disagree at infinity, radii less than a factor of two apart, samples too coarse for the wave or for a fit of order 2, a gap in the samples, an ω₀ that lies
high for the mode's spectrum, or a run too short for its radii, which then has no value by the polynomial. A sample that is not a number, a negative mass and a sphere inside the horizon are errors. The initial burst of the initial data is part of the energy.

The cut-off ω₀ of the fixed-frequency integration should
be below the signal's lowest frequency. By default it is a quarter of the (2,2) mode's mean frequency, or, when that
mode stays below a tenth of the strongest one (a head-on collision along z, where only m = 0 radiates), a quarter of
the strongest mode's.

Sum over l = 2 to 4 unless you have checked the higher modes: a grid also carries [short waves that it does not resolve](null-infinity.md#which-modes-to-trust).
The errors to expect are among the [known limitations](known-limitations.md#gravitational-waves).

<a id="outputs-without-psi4_vectors"></a>

## The attribute `psi4_vectors`

The output's attribute
`psi4_vectors` names the angular vectors of its Ψ₄: `orthonormal` in the grid's metric. In an output without it they have unit length in the flat metric, and
`roemer waves` divides by (1 + M/2r)⁴. That factor, and the areal radius r (1 + M/2r)² used for every output, hold in isotropic coordinates; in the gauge of an evolved binary
they are [about 1 % off at r = 30M](known-limitations.md#areal-radius). Extrapolated from r = 30, 40 and 50 this makes an energy or angular momentum
about 1 % wrong, and about 2 % for an output without the attribute.
