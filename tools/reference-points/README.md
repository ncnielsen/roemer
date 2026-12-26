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
| `operators.py` | 20261233 | `operators.txt`: 101 points | on small grids of noise: centred, lopsided and one-sided differences, also beside an excised ball; dissipation with each weight; the radiative edge, with the rate inside, and the given edge |
| `jumps.py` | 20261234 | `jumps.txt`: 84 faces | reconstruction (MC, WENO-Z, PPM, MP5), HLLE and HLLC, the positivity limiter between unequal cells; HLLE with a field |
| `matter.py` | 20261235 | `matter.txt`: 305 points | piecewise polytropes and the fits of Read et al.; a table: interpolation, inversion, beta equilibrium; the recovery of the primitive variables, without and with a field, also of bound matter |
| `neutrinos.py` | 20261236 | `neutrinos.txt`: 94 points | the leakage scheme's opacities and rates, the Fermi integrals; the two-moment scheme's closure, fluxes, sources of geometry, implicit step and face flux |
| `fields.py` | 20261237 | `fields.txt`: 40 points | rates and stress-energy of light (with a current, with cleaning), the Proca field, scalar fields with each potential |

Each program starts from the covariant equations of the papers that its first lines name, not from the form that the solver uses, and
says there how it reaches the solver's variables. A scheme that is a definition (a limiter, a Riemann solver, a fit) is written from the paper that
defines it.

## Running them

Python 3 with `numpy` and `mpmath`:

    python3 tools/reference-points/z4.py            # writes the data file; the same bytes every time
    python3 tools/reference-points/gauss_bonnet.py --identity   # the factor of the Gauss-Bonnet term, from the Bianchi identity

Each takes 3 to 40 seconds. `REFERENCE_POINTS_OUT=folder` writes elsewhere. The files change only when an equation or an option is added:
if a test fails, the solver has changed, and the file is not to be made again to please it.

The tests: `cargo test --release -p numerical-relativity --lib reference_` (a few seconds) and, for the kernels without a card,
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
| differences, dissipation, outer edges | 1.8e-15 | 1e-12 |
| fluxes across jumps | 1.2e-12 (HLLC; all others 2.9e-14) | 1e-11 |
| polytropes; table and fits | 3.6e-15; 1.5e-14 | 1e-13; 1e-12 |
| recovery, in units of what the input's rounding does | 1.2e-15 | 1e-11 |
| leakage; Fermi integrals | 1.4e-14; 3.0e-16 | 1e-12; 1e-14 |
| two moments; implicit step; face | 3.4e-13; 1.7e-14; 1.8e-16 | 1e-11; 1e-9; 1e-14 |
| light, Proca and scalar fields | 9.7e-16 | 1e-13 |

On a grid the differences divide the rounding of the fields by the square of the spacing. The fluid's S and tau are differences of the
energies and are measured against these. HLLC's contact speed is the root of a quadratic equation. The recovery and the closure are iterations that
stop at 1e-14 to 1e-12 of their unknown, so their bounds follow these, not the rounding. The errors of the recovered variables are measured against `loss`, the
change that rounding the conserved variables alone makes: fast or cold matter loses digits whatever the method.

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

The second table is of the points for operators, jumps, matter, neutrinos and fields and of the tests of what passes between levels
(`transfer_tests.rs`), the first wrong versions of the fluid without a field among them: 88 of the solver's functions, 9 of the kernels
(– : not tried there). 86 and all 9 are caught, most by differences of 0.01 to 1000 times the size of the terms, the smallest by 1.8e-3 of it.
The two that are not caught do not change the answer: a looser tolerance of the recovery (1e-6; the step that meets it is Newton's and lands
within 1e-12) and a term left out of the Jacobian of the implicit neutrino step (more steps, the same root). One gap was found in this way: the
positivity limiter was first tried only where the cell before the face limits it; twelve faces with the flow to the left close it.

| wrong version | function | kernel |
|---|---|---|
| advection upwinded the wrong way | caught | caught |
| advection: a weight -6 to -5 | caught | caught |
| first difference of second order | caught | – |
| second difference of second order | caught | – |
| dissipation: sign | caught | caught |
| dissipation: √χ left out | caught | – |
| dissipation by the shift: without \|β\| | caught | caught |
| outer edge: value over r left out | caught | caught |
| outer edge: value at infinity 0 | caught | – |
| outer edge: a one-sided weight changed | caught | caught |
| outer edge: rate inside, radii upside down | caught | – |
| GH edge: sign of the derivative | caught | caught |
| GH shift term: beta for β² | caught | caught |
| GH beside a hole: centred although a point is missing | caught | – |
| band in time: weight of the older state 0 | caught | – |
| band in time: the new state alone | caught | – |
| GH band in time: linear although the older state is there | caught | – |
| restriction: the neighbouring point | caught | – |
| GH restriction: the neighbouring point | caught | – |
| interpolation of order 6: a weight's sign | caught | – |
| fluid ghosts in space: mc slopes doubled | caught | – |
| fluid ghosts in space: no slope (minmod) | caught | – |
| fluid ghosts in time: the old state alone | caught | – |
| fluid averages: 7 of 8 children | caught | – |
| potential between levels: staggered weight's sign | caught | – |
| potential between levels: 9/16 and -1/16 to 1/2 | caught | – |
| potential averaged from one edge | caught | – |
| mc: slope at most the one-sided difference | caught | – |
| WENO-Z: ideal weights 0.1 and 0.3 exchanged | caught | – |
| WENO-Z: tau from b1 | caught | – |
| MP5: 4/3 to 1 | caught | – |
| MP5: alpha 4 to 2 | caught | – |
| PPM: limiter's second case left out | caught | – |
| PPM: flattening left out | caught | – |
| PPM: flattening 0.75 to 0.7 | caught | – |
| HLLE: sign of the jump | caught | – |
| HLLE: speeds of the left state only | caught | – |
| HLLC: shift of the face left out | caught | – |
| HLLC: contact pressure without its flux | caught | – |
| HLLC: side chosen wrongly | caught | – |
| positivity: theta of one cell | caught | – |
| positivity: dt/dx for twice it | caught | – |
| fluid: p left out of the energy | caught | – |
| fluid: p v left out of the energy flux | caught | – |
| fluid: shift left out of the flux | caught | – |
| fluid: speed without g^aa | caught | – |
| fluid: source of tau, sign of K | caught | – |
| fluid: source of S, d beta left out | caught | – |
| polytropes: energy not continuous | caught | – |
| recovery: 1 - W left out of eps | caught | – |
| table: shift of the energy forgotten | caught | – |
| table: the nearest node in Y_e | caught | – |
| table: recovery without the momentum in eps | caught | – |
| table: equilibrium at the node above | caught | – |
| recovery with field: B.S left out | caught | – |
| recovery with field: B^2/2W^2 left out | caught | – |
| leakage: antineutrinos' degeneracy sign | caught | – |
| leakage: Q left out of eta_p | caught | – |
| leakage: absorption averaged as numbers for energy | caught | – |
| leakage: pairs without blocking | caught | – |
| leakage: plasmon γ⁶ to γ⁴ | caught | – |
| leakage: bremsstrahlung 28/3 to 14/3 | caught | – |
| leakage: heavy species counted once | caught | – |
| leakage: diffusion time linear in tau | caught | – |
| M1: Eddington factor 6 ξ⁴ to 4 ξ⁴ | caught | – |
| M1: thick limit without H v | caught | – |
| M1: fluid energy without 2 F v | caught | – |
| M1: number flux without H | caught | – |
| M1: F d ln(lapse) sign | caught | – |
| M1: scattering left out of the energy source | caught | – |
| M1: momentum source without H | caught | – |
| M1: number absorbed without Gamma | caught | – |
| M1 face: limiter from one side | caught | – |
| light: alpha K E sign | caught | – |
| light: current without the lapse | caught | – |
| light: curl without d(lapse) | caught | – |
| light cleaning: divergence without Christoffel symbol | caught | – |
| light cleaning: sign of kappa | caught | – |
| light: S_ij sign of B_i B_j | caught | – |
| Proca: K Phi left out | caught | – |
| Proca: mass term's sign in E | caught | – |
| Proca: Phi d(lapse) left out | caught | – |
| Proca: mass left out of the momentum | caught | – |
| Proca: Gauss constraint without the mass | caught | – |
| scalar: solitonic V' without its second term | caught | – |
| scalar: V left out of the pressure | caught | – |
| GH dissipation: sign | – | caught |

## Tests that are switched off

Three tests show where the solver differs from the equations; they are marked `#[ignore]` with the reason and must be switched on when it is mended:
`cargo test --release -p numerical-relativity --lib reference_points -- --ignored`.

| test | what it shows |
|---|---|
| `the_lapse_leaves_at_the_speed_of_its_slicing` | the radiative edge moves the lapse at √2 with every slicing; harmonic slicing moves it at 1 |
| `reference_points_of_the_recovery_of_bound_matter` | matter with a table's negative internal energy and little motion has tau ≤ 0 and is replaced by atmosphere (12 of 12 points; 2 of 12 with a field); the other 10 with a field are not recovered at all, because the search starts at h W = 1 and the root lies below |
| `both_nucleons_are_blocked_in_degenerate_matter` | Ruffert et al. reduce both nucleon fractions of the beta processes in degenerate matter (A13, A14); the solver reduces one and takes Y_e (below Y_e = 1/2) or 1 - Y_e (above) for the other |

## What is not tested here

Choices of the solver that no paper defines, so that only the solver itself could be the judge: the cell's value in place of a reconstructed state that is
no fluid; the mean of two cells' metrics at a face (the tests give both cells one metric); PPM's flattening from the cell alone, where the
paper takes the strongest of the neighbours' too (tested as the solver does it, with the paper's formula); the potential's constant normal component at the outer edge
(`gradient`); the caps and floors around the recovery and the exchange between neutrinos and matter. The second-order harmonic system's
term for the shift is taken in the form of the solver's documentation. The optical depths' sweep, the two-moment scheme's opacities from a table
and its weak equilibrium have only the solver's own tests. A wrong Jacobian of the implicit neutrino step only makes the iteration slower. At F = 0 in moving matter
the thin limit of the closure has no direction and the implicit step no unique answer: such points are left out.

The kernels are held to the reference points for the systems of equations, the differences, dissipation and edges; for the recovery, reconstruction, Riemann
solvers, equations of state, neutrinos, light, Proca and scalar fields other tests compare them with the processor, whose functions stand here.
`beta'' ≠ 0` in the Gauss-Bonnet kernel is not tested (the solver's kernels have a linear coupling only).

The order of convergence of the systems, and of what passes between levels, is tested with the solver: `transfer_tests.rs` (in `solver/src/mesh` and
`solver/src/hydro/fluid_tree`), `wave_tests.rs` (in `solver/src/fields`), and the older convergence tests of each system. Scalar Gauss-Bonnet gravity with its back-reaction has no exact
solution: only its self-convergence is tested.
