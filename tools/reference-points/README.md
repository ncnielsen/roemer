# Reference points

The right answers for the equations that the solver computes, from programs that share nothing with it. A test of the solver that starts
from an exact solution cannot see a wrong sign in a term that is zero on every solution (the constraint terms of Z4c and CCZ4, the
damped-wave gauge, a source of the magnetic field in flat space). These points lie off the constraint surface, where no term is zero.

| program | seed | data file (`solver/tests/reference_points/`) | what |
|---|---|---|---|
| `z4.py` (with `jets.py`) | 20261226 | `z4.txt`: 24 states, 240 cases | Z4c, CCZ4, Z4cc, BSSN with every lapse, shift, damping and Ricci option |
| `harmonic.py` | 20261227 | `harmonic.txt`: 48 points | the generalized harmonic system with the damped-wave gauge |
| `gauss_bonnet.py` | 20261228 | `gauss_bonnet.txt`: 40 points | scalar Gauss-Bonnet gravity, modified harmonic form |
| `fluid.py` | 20261229 to 20261231 | `fluid.txt`, `magnetised.txt`: 60 points each; `edges.txt`: 30 | conserved variables, fluxes, speeds, sources and stress-energy, without and with a field; the rates of the vector potential, also where four states meet |
| `waves.py` | 20261232 | `waves.txt`: 18 cases | spin-weighted harmonics, radiated energy and angular momentum, the spectrum of a periodic box |

Each program starts from the covariant equations of the papers that its first lines name, not from the form that the solver uses, and
says there how it reaches the solver's variables.

## Running them

Python 3 with `numpy` and `mpmath`:

    python3 tools/reference-points/z4.py            # writes the data file; the same bytes every time
    python3 tools/reference-points/gauss_bonnet.py --identity   # the factor of the Gauss-Bonnet term, from the Bianchi identity

Each takes 10 to 40 seconds. `REFERENCE_POINTS_OUT=folder` writes elsewhere. The files change only when an equation or an option is added:
if a test fails, the solver has changed, and the file is not to be made again to please it.

The tests: `cargo test --release -p numerical-relativity --lib reference_` (under five seconds) and, for the kernels without a card,
`cargo test --release -p numerical-relativity-gpu --features emulate --lib reference_points`; without the feature the second runs on the
card, if there is one.

## The format

Lines starting with `#` are remarks. `point NAME key=value ...` opens a point; each further line is a name and its numbers, written so that
reading gives the same double. The first lines of a file list the names. Indices: symmetric tensors as xx, xy, xz, yy, yz, zz.
`solver/tests/reference_points/reader.rs` reads them.

## Why these tolerances

The inputs are doubles taken as exact, and the answers are computed with 50 digits, so the whole difference is the solver's rounding: up to
some hundred terms of order one, each rounded to 1.1e-16, divided by determinants of metrics whose condition is at most about 30. Seen:
6e-16 to 3e-14 of the size of the terms. The bounds stand at least fifteen times higher, for another compiler or processor:

| test | largest difference seen | bound |
|---|---|---|
| Z4 family, point functions / on a grid | 5.8e-16 / 7.9e-15 | 2e-14 / 2e-13 |
| generalized harmonic | 6.8e-15 | 2e-13 |
| scalar Gauss-Bonnet | 1.0e-14 | 2e-13 |
| fluid, magnetised fluid | 2.9e-14 | 5e-13 |
| speeds; vector potential | 1.1e-15; 2.0e-15 | 1e-13 |

On a grid the differences divide the rounding of the fields by the square of the spacing. The fluid's S and tau are differences of the
energies and are measured against these.

## What the tests catch

Before these tests were accepted, 36 wrong versions of the solver's functions and 31 of the kernels were made in a temporary copy, one line at a
time, and each was run against them. **Every one is caught**; the largest difference it makes is at least 0.04 of the size of the terms, more than
a thousand million times the bound (the radiation and the random field have wider bounds, 1e-5 and 4 %, and their wrong versions are off by a factor 2 or
a sign). The first 15 are the ones that passed every unit test of the Z4 family when they were tried (review of December 2026).

| wrong version | function | kernel |
|---|---|---|
| Z4 Theta: sign of Z^i(alpha ∂_i chi - chi ∂_i alpha) | caught | caught |
| Z4 Theta: K Theta term dropped | caught | caught |
| Z4 K: K Theta coefficient -2 to -1 | caught | caught |
| Z4 K: Z.dchi term dropped | caught | caught |
| Z4 A_ij: sign of Z_(i ∂_j) chi | caught | caught |
| Z4 A_ij: K - 2 Theta to K | caught | caught |
| Z4 Ricci: evolved Gamma to metric Gamma | caught | caught |
| Z4 Gamma: sign of Theta d alpha | caught | caught |
| Z4 Gamma: 2/3 K Z to 1/3 K Z | caught | caught |
| Z4 Gamma: shift terms with metric Gamma | caught | caught |
| Z4c Gamma: sign of ∂_i Theta | caught | caught |
| Z4c Theta: 2/3 K^2 with Khat only | caught | caught |
| Z4c Khat: sign of kappa_2 | caught | caught |
| Z4c Gamma: damping factor 2 to 1 | caught | caught |
| Z4c chi: K to Khat | caught | caught |
| GH damped-wave gauge: lapse part's sign | caught | caught |
| GH damped-wave gauge: shift part's sign | caught | caught |
| GH constraint damping: sign | caught | caught |
| GH constraint damping: trace part dropped | caught | caught |
| sGB: auxiliary metric with a_hat for a_tilde | caught | caught |
| sGB: damping's sign | caught | caught |
| sGB: rho dropped | caught | caught |
| MHD edge field: weights of two states exchanged | caught | caught |
| MHD edge field: sign of an upwind term | caught | caught |
| MHD edge field: shift left out | caught | caught |
| MHD edge field: lapse left out | caught | caught |
| MHD gauge flux: volume element left out | caught | caught |
| MHD sources: tension left out | caught | caught |
| MHD stress-energy: magnetic pressure left out | caught | caught |
| MHD energy flux: a term left out | caught | caught |
| MHD edge field: speeds from the wrong neighbour | caught | caught |
| waves: energy times 2 | caught | – |
| waves: sign of J_z | caught | – |
| waves: harmonics' sign for odd l | caught | – |
| cosmology: spectrum's prefactor | caught | – |
| cosmology: variance of the field times 2 | caught | – |

No wrong version of the fluid without a field was tried.

**What the tests do not see:** the finite differences and upwinding (the convergence tests do), the dissipation, the outer boundary, the recovery of the
primitive variables, reconstruction and Riemann solvers across a jump other than the edge's electric field, tabulated equations of state, neutrinos,
the light and Proca fields, and `beta'' ≠ 0` in the Gauss-Bonnet kernel (the solver's kernels have a linear coupling only).
