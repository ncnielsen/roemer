# Binary neutron stars: importing FUKA data

*On the processor and the GPU. The exporter, `tools/fuka-export`, builds against FUKA 3.0's
exporter-only library and against FUKA 2.4.5. The frontier reproduction's coarse
run (`verification/frontier-bns`) starts from FUKA 3.0 data at resolution 11 with a nuclear table; that run missed two of
its five criteria (see the [known limitations](validation.md#known-limitations-of-release-010)).*

[FUKA](https://github.com/FUKA-ID/fuka) (Frankfurt University/KADATH; Papenfort, Tootle, Grandclément, Most and
Rezzolla 2021, [arXiv:2103.09911](https://arxiv.org/abs/2103.09911)) computes initial data for binaries of neutron
stars and black holes. It solves the extended conformal thin-sandwich equations with the KADATH spectral library.
Unlike LORENE's published binaries, FUKA makes the data you ask for: any masses, spins, separation, and an
equation of state from a polytrope up to a stellarcollapse.org table. The frontier reproduction (of Wen et al. 2026,
model 0000: 1.35 + 1.35 M☉, 45 km, the APRLDP table at T = 0.01 MeV in β-equilibrium) starts from FUKA data.

The import works exactly like [LORENE's](lorene.md), with FUKA's exporter in LORENE's place.

## How it works

FUKA stores a solution as two files: `ID.info`, a text configuration with every parameter, and `ID.dat`, the
spectral fields (conformal factor ψ, lapse N, shift β^i, log-enthalpy H, velocity potential φ). FUKA's exporter
class for binaries, `CFMS_BNS_Exporter` (in `include/FUKA_Solvers/BNS_XCTS/utilities/BNS_XCTS_exporter.hpp` since
FUKA 3.0, `include/Solvers/bns_xcts/bns_exporter.hpp` in 2.4.5; the code behind the Einstein Toolkit's
`KadathImporter` thorn and FUKA's Python tools), evaluates them at any point and returns:

- the lapse α and the shift β^i (the usual sign);
- the 3-metric γ_ij = ψ⁴δ_ij (FUKA's data are conformally flat) and the extrinsic curvature K_ij = ψ⁴Ã_ij with
  Ã_ij = (Lβ)_ij/2N (maximal slicing, K = 0);
- the rest-mass density ρ, the specific internal energy ε and the pressure p, from the enthalpy h = e^H through
  FUKA's equation of state (zero where h = 1, outside the stars);
- the fluid's velocity relative to the Eulerian observer, v^i (the Valencia v^i).

All in FUKA's units, G = c = M☉ = 1 with the Cactus constants (`include/EOS/standalone/margherita.hh`), at points
in the evolution's coordinates, whose origin FUKA's exporter fixes (see [The origin](#the-origin)). FUKA's exporter
doesn't give Y_e or T. With a stellarcollapse table FUKA uses GRHayL's β-equilibrium at a fixed temperature `T_beta`, so `fuka-export`
adds Y_e from that (GRHayL's `ghl_tabulated_compute_Ye_from_rho`).

The three steps:

1. `roemer fuka-points run.toml` writes the grid points of the run's boxes (on refined grids also the cells'
   centres), in km;
2. `fuka-export ID.info run.points run.values` evaluates the data set there and writes the values with FUKA's
   units, its masses, the stars' centres and radii and the name of its equation of state;
3. `roemer run run.toml` reads them, converts them, and sets up the Z4c variables and the fluid, exactly as for
   LORENE's data (boxes that follow the stars, the tracking and the mass checks are the same code).

## The origin

FUKA solves in its own (Kadath's) frame, with the two stars on the x axis; `com` and `comy` in `ID.info` place the
binary's centre of mass at Kadath's (−com, comy). The exporter takes points in evolution coordinates and shifts them
into Kadath's frame:

| FUKA | evolution point (x, y, z) is Kadath's | evolution origin | star at Kadath's (x_s, 0, 0) is at |
| --- | --- | --- | --- |
| 3.0 | (x − com, y + comy, z) | the centre of mass | (x_s + com, −comy, 0) |
| 2.4.5 | (x − com, y − comy, z) | Kadath's (−com, −comy) | (x_s + com, comy, 0) |

FUKA 3.0 puts every binary exporter's origin at the centre of mass; its release notes ("Exporter origin") call the
sign of 2.4.5's y shift wrong. The software takes the exporter's origin as its own: the run's points are evolution
points, and `fuka-export` writes the stars' centres (in the values file and from `--centres`) by the same rule, so
the points, the values and the run file's `[[initial_data.star_centre]]` agree with either version. FUKA's `comy` is
non-zero after its eccentricity reduction (the `ECC_RED` stage), so the same model's stars lie 2 comy apart in y
between a 3.0 and a 2.4.5 export: take the centres from the `fuka-export` that wrote the values. The values file
states FUKA's version; the import checks that the stars' centres in its header lie on Kadath's x axis under that
version's rule, and names the version and the origin when it describes the data set (`roemer check`). Values files
of the first exporter (format `NRFVAL01`, without the version) are read as 2.4.5's.

## The equation of state

FUKA names its equation of state but doesn't send it along. The run file gives the evolution's, and the import
checks that FUKA's data agree with it. The choices, matching FUKA's `eostype`:

| FUKA's `eostype` | the run file |
| --- | --- |
| `Cold_PWPoly` (a piecewise polytrope) | `[fluid.eos] kind = "piecewise"` with `name` (a built-in fit) or `k0`, `gammas`, `densities`; and `gamma_th` |
| `Cold_PWPoly` with one piece | `[fluid.eos] kind = "gamma_law"` with `gamma` |
| `grhayl_eos_tabulated` (a stellarcollapse table, FUKA built with GRHayL) | `[fluid.eos] kind = "tabulated"` with the same table, `cold_temperature_mev` = FUKA's `T_beta` |

FUKA's `Cold_Table` (a cold, one-dimensional table in LORENE's format, e.g. `togashi.lorene`) has no counterpart
here. Use the 3D table it was cut from instead, through GRHayL; FUKA's `eos/README.md` reports "excellent agreement"
between `dd2.lorene` and `dd2.stellarcollapse` data.

When the run starts (and in `roemer check`), the import compares the data with the evolution's equation of state
at every point above 10⁻³ of the largest density: the pressure, ε, and Y_e where FUKA states it. It refuses a
relative difference of the pressure above `eos_tolerance` (default 10⁻²), and (with a table) a cold slice that
isn't at FUKA's `T_beta`. It reports the differences in the run's log and attributes, with a warning where ε or Y_e
differs by more than `eos_tolerance` (absolute). The fluid then starts on the
evolution's own cold pressure at FUKA's density: a piecewise polytrope's cold part (a Γ-law keeps FUKA's pressure);
with a table, its cold, β-equilibrated slice, so each cell starts with Y_e of the β-equilibrium and T from that
pressure (T_cold), as the TOV stars of a table do. Starting from FUKA's pressure instead would put the stars
slightly off the evolution's equilibrium by the interpolation differences between FUKA and the software.

In the run file `kind = "fuka"` is a piece of the extension registry (see [Extensions](extensions.md)): a built-in
entry whose build function reads the keys and gives the stars' centres as the positions that chains of boxes are
laid out about. The evolution's equation of state from `[fluid]` is kept with the data's keys, so it is part of the
checkpoint's identity; the values file is too, with its size and SHA-256, so a run doesn't resume after the data
set changed at the same path.

## Building FUKA

`fuka-export` needs only FUKA's exporters. FUKA 3.0 builds a library for exactly that, without MPI, ScaLAPACK or
MUMPS: the exporter-only library. It needs a C++17 compiler, CMake 3.16 or newer, Boost headers, FFTW 3, GSL and
LAPACK/BLAS. On Debian or Ubuntu:

```sh
sudo apt install g++ cmake make git libboost-dev libfftw3-dev libgsl-dev liblapack-dev libblas-dev
# for stellarcollapse tables (GRHayL):  sudo apt install libhdf5-dev
```

The source (FUKA 3.0's release candidate, FUKA-ID/fuka pull request #19, branch `release/v3.0.0`; we read commit
`c428d62` of 10 December 2026):

```sh
git clone https://github.com/FUKA-ID/fuka fuka3-export && cd fuka3-export
git fetch origin pull/19/head:rc3 && git checkout c428d62
export HOME_KADATH=$PWD
cd build_release && . compile -DKADATH_EXPORTER_ONLY=ON   # with tables: -DGRHAYL_EOS=ON as well, GRHAYL_ROOT set
```

This writes `lib/libkadath.a` and the library's build record, `lib/cmake/Kadath`, which `fuka-export` (like FUKA's
own codes) loads with `find_package(Kadath)`: the dependencies, GRHayL and the compile definitions follow the
library. Libraries the search doesn't find go on the `compile` line (`-DLAPACK_LIBRARIES=…`, `-DFFTW_LIBRARIES=…`
with `-DFFTW_INCLUDES=…`, `-DGSL_LIBRARIES=…` with `-DGSL_INCLUDE_DIR=…`). FUKA's solvers need its normal library
(MPI, ScaLAPACK, and optionally MUMPS for the sparse Newton–Krylov solves; see FUKA's `installation.md`), whose
memory pools the exporter-only library leaves out, so keep the two in separate trees (a `git worktree` at the same
commit). The binary solver is in `codes/FUKA/BNS` (`./compile`, then `mpirun -np 4 ./bin/Release/solve` writes a
first configuration, which you edit and solve).

For tables, FUKA uses GRHayL from S. Tootle's fork, branch `additional_eos_tools`
(<https://github.com/samueltootle/GRHayL>), built first with HDF5 and installed where `GRHAYL_ROOT` points. The fork
installs `include/grhayl/` and `libgrhayl.so`, while FUKA looks for `include/ghl.h`, includes `<ghl/ghl.h>` and links
`libghl`: links `include/ghl -> grhayl`, `include/ghl.h -> ghl/ghl.h` and `lib/libghl.so -> libgrhayl.so`, and
`-DGRHAYL_INCLUDE_DIR=$GRHAYL_ROOT/include`, satisfy all three (the frontier reproduction's
`data_recipe/03_build_grhayl_fuka.sh` does this).

Then build `fuka-export`:

```sh
cd tools/fuka-export && mkdir build && cd build
cmake ..        # HOME_KADATH as above; says "FUKA 3.0, exporter-only library"
make            # ./fuka-export
```

A normal 3.0 library works too. With FUKA 2.4.5 (<https://bitbucket.org/fukaws/fuka>, commit `34513e8`, which has no
`lib/cmake/Kadath`), the same `CMakeLists.txt` uses FUKA's `Cmake/CMakeExec.cmake`, as FUKA's readers do:
`cmake -DCMAKE_BUILD_TYPE=Release -DPAR_VERSION=ON ..` (with `-DGRHAYL_EOS=ON` for tables); the source picks the
version from FUKA's headers and writes it into the values.

`fuka-export` links FUKA (GPL); the software itself stays independent of it.

**A single black hole** (FUKA 3.0's `codes/FUKA/BH`, files `BH_TOTAL_BC.*`): `fuka-export` recognises it and writes the lapse, the shift, the metric and the curvature at the points outside the excision sphere, and for each point
inside it a flag and no value. The format is described in `tools/fuka-export/single_hole.cpp`; `check_single_hole.py` beside it checks an export against Einstein's equations. The section on [a single black hole](#a-single-black-hole) shows how a run starts from it.

## A run file

```toml
format = 4
defaults = "0.17"
system = "fluid"
[grid]
spacing = 6.0
points = 49
levels = 5
[grid.chains]
first_level = 5
common_points = 81
points = 57
[initial_data]
kind = "fuka"
file = "bns.values"        # what fuka-export writes (relative to the run file's folder)
eos_tolerance = 0.01       # the largest relative difference of FUKA's pressure from the evolution's
# the stars' centres, as `fuka-export --centres ID.info` prints them
[[initial_data.star_centre]]
position = [-15.2, 0.0, 0.0]
[[initial_data.star_centre]]
position = [15.2, 0.0, 0.0]
[gauge]
initial = "from_data"      # the default: lapse and shift from the data set; "one" or "pre_collapsed": that lapse, zero shift
eta = 0.25                 # η·Δt ≤ 2 on the coarsest level (roemer check refuses 2 at this spacing)
[fluid.atmosphere]
rho_atm = 1e-11
[fluid.eos]
kind = "piecewise"
name = "sly"               # FUKA's Cold_PWPoly with the same pieces
gamma_th = 1.8
[evolution]
t_end = 5000.0
[evolution.damping]
kappa1 = 0.02
```

With FUKA's `grhayl_eos_tabulated` data (the frontier reproduction's), `[fluid.eos]` names the table instead:

```toml
[fluid.eos]
kind = "tabulated"
table = "APRLDP.h5"        # the table FUKA used
cold_temperature_mev = 0.01  # FUKA's T_beta
```

Then:

```sh
fuka-export --centres ID.info                    # the [[initial_data.star_centre]] lines
roemer fuka-points bns.toml                      # writes bns.points
fuka-export -j 4 ID.info bns.points bns.values   # ID.dat next to ID.info
roemer check bns.toml                            # describes the data set and the EOS comparison
roemer run bns.toml
```

The log reports FUKA's baryon masses and the binary's ADM mass (`fuka-export` computes it as FUKA's reader does,
the surface integral of ∂_rψ at infinity) next to those on your grid, and FUKA's isolated ADM masses (their sum is
FUKA's "total mass" M_inf).

## A single black hole

`kind = "fuka_hole"` starts a run from one black hole of FUKA 3 (`BH_TOTAL_BC`): conformally flat, maximally sliced, spinning
about z, at the origin. It runs on refinement boxes of vacuum spacetime, on the processor and the GPU. It is tested with
values made from known solutions, on the processor and on an emulated card, and with FUKA's own data for a hole of spin 0.84 on an AMD card: for 98 times
the hole's mass the spin stays within 0.033 % at a finest spacing of 0.016
([the check](https://github.com/ncnielsen/roemer/tree/main/verification/fuka-hole)). In runs four times as long the errors of the constraints rise again, on two grids; the reason is not known. Spacings near 0.006 are not tested.
Read the horizon on a `level` whose box reaches at least [twice the horizon's radius](black-holes.md#apparent-horizons): the search starts from a sphere larger than the horizon and finds nothing if that does not fit. The horizon of this hole may reach a radius
of about 0.8 (0.8 of its mass), so the file below reads it on level 7. The boxes of levels 8 and 9 do not reach twice as far, and `roemer check` warns if the horizon is read there.

```toml
format = 4
defaults = "0.17"
system = "vacuum"
[grid]
spacing = 6.144
points = 65
levels = 9                 # finest spacing 0.024; its box reaches to 0.768
[initial_data]
kind = "fuka_hole"
file = "hole.values"       # what fuka-export writes
horizon_radius = 0.541624  # the radius of FUKA's excision sphere (a wrong one is refused, and the right one named)
mass = 1.0                 # optional: refuse a file with another Christodoulou mass ...
dimensionless_spin = 0.84  # ... or another dimensionless spin (both to 1 part in 10⁴)
# filling_order = 6        # see below
[gauge]
initial = "from_data"      # the default: FUKA's lapse and shift; "one" or "pre_collapsed": that lapse, zero shift
eta = 1.0
[evolution]
t_end = 100.0
courant = 0.25
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "horizon"
every = 1.0
r0 = 0.45                  # the search starts at 1.3 times this
level = 7                  # spacing 0.096; its box reaches to 3.072
```

```sh
roemer fuka-points hole.toml                                                  # writes hole.points
fuka-export -j 4 BH_TOTAL_BC.1.0.84.s0.r13.info hole.points hole.values       # its .dat beside it
roemer check hole.toml                                                        # describes the hole and the filling
roemer run hole.toml
```

One unit of length is one of FUKA's. FUKA solves outside a sphere, the apparent horizon, and has no data inside. Roemer cuts nothing out of its grid, so it
fills the inside.

**The filling.** What is inside a horizon cannot reach the outside, so a smooth filling serves in place of the true inside
([Brown et al. 2007](https://arxiv.org/abs/0707.3101), [Brown et al. 2009](https://arxiv.org/abs/0809.3533)). But FUKA's data end at the horizon itself,
and the finite differences of points outside reach in by up to four cells, so there the filling must go on as the solution
would. `fuka-points` therefore adds 8192 points on 16 spheres between 1.001 and 1.8 horizon radii. On these ln α, β^i, ln χ, K and Ã_ij are expanded in spherical harmonics (to l = 14)
and fitted in r_h/r (degree 8). Inside, every coefficient continues as its Taylor polynomial in r² about the horizon. The filling is
a polynomial in x, y and z: regular at the centre, with a positive lapse and χ, and the same for every grid. The values
outside are the file's, unchanged.

At the horizon the value and the first `filling_order` radial derivatives are the solution's, as far as the data give them. The
error a distance d inside falls as d^(N+1) for order N, and what it does to second derivatives next to the horizon as h^(N−1): with the default N = 6
at fifth order, one above the scheme's. On a hole whose inside is known, the filling changes the constraints next to the horizon by less than the scheme's own error there (2.3 · 10⁻⁵ of 4.9 · 10⁻⁵ at a
spacing of 0.04, 7 · 10⁻⁷ of 3.4 · 10⁻⁶ at 0.02); with N = 3 by far more. `roemer check` says how far the fit is from the data just outside.

**What may differ outside.** The horizon holds back what travels at the speed of light. The lapse of the 1+log slicing travels faster, so two
fillings that differ deep inside can give a slightly different *slicing* outside, and that difference does not vanish with the spacing. On a synthetic hole evolved to t = 1 with orders 3 and 6 the lapse just outside differed by 4 · 10⁻⁴ at a spacing of 0.12 and at 0.06 alike, while
the constraints farther than the stencils' reach from the horizon differed by 5 · 10⁻⁴ and 3 · 10⁻⁵. So compare what does not depend on the
coordinates: the horizon's mass and spin, waves, and the constraints a few cells outside the horizon as it is then (its coordinate radius changes in the first M). To see the filling's effect, run twice, with two values of `filling_order`.

**What is refused:** values of a binary (and those of a hole with `kind = "fuka"`), another format or FUKA before 3; points of another grid or another `horizon_radius`;
a hole that is not at the origin, whose excision surface is not a sphere or whose metric is not conformally flat; a mass or spin other than the run file's; data that the fit misses by
more than 10⁻³, or whose filling leaves a sensible range; adaptive boxes, a periodic grid, and a finest box that does not hold the horizon with 4 cells to spare; and a resume after the values file changed.

The spheres and every box's points are evaluated once, and the values take 160 bytes a point on disk and, while the run starts, in memory.

## Units and conventions

FUKA's unit of length is the Cactus value of G M☉/c², 1.4765177 km; the software's is G M☉/c² with the IAU's
G M☉ = 1.3271244 × 10²⁶ cm³/s² (the unit of the tabulated equation of state), 1.4766250 km. They differ by
7 × 10⁻⁵, and FUKA's unit of density differs from the software's by 2 × 10⁻⁴. So `roemer fuka-points` writes the
points in km with the software's unit (stated in the file), `fuka-export` converts them to FUKA's units and
echoes them back in km, and the import converts lengths, densities, pressures, the curvature, the angular velocity
and the masses with the ratios of the units (the log lists them). The shift has the usual sign (unlike LORENE's).
FUKA's centres and radii are in the frame of the points, the exporter's evolution coordinates (with FUKA 3.0 the
centre of mass at the origin, see [The origin](#the-origin)).

## How well it works

The reader is checked on synthetic data in `fuka-export`'s format (`fuka::tests`): every field comes back to
round-off, and a run matches `kind = "stars"` with the same stars and equation of state, on the processor and the GPU,
straight and resumed. Real FUKA data have been compared with LORENE's binary on the same grid:
[Neutron stars and matter](https://numericalsolution.com/verification/neutron-stars.html).

What the reader refuses, so that you know what a message means:

- data more than `eos_tolerance` off the evolution's equation of state (3 % off SLy is refused by default; with
  `eos_tolerance = 0.05` it runs, starting on SLy's pressure); with a table, a `T_beta` different from the cold slice;
- points written in LORENE's unit, and values of the other exporter;
- a header stated as 2.x with FUKA 3.0's centres (a 2.4.5-format file with 2.x's centres is read; a binary off the x
  axis is found at the run file's centres, mapped onto Kadath's (−com, comy));
- a resume after the values file changed.

Compare the constraints at t = 0 with the resolution of your FUKA solution: data at FUKA's starting resolution have
larger constraints than LORENE's benchmark.

## What is not there yet

- The data set of Wen et al. 2026 (model 0000) and its APRLDP table (SROEOS with the Timmes electrons): we make
  both (the frontier reproduction's `data_recipe`).
- FUKA's `Cold_Table` (one-dimensional tables in LORENE's format) and the hybrid `grhayl_eos_hybrid`.
- Black-hole–neutron-star and binary-black-hole data from FUKA.
