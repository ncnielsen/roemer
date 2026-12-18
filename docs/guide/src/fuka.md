# Binary neutron stars: importing FUKA data

*In development for 0.10. The software's side is done and tested with synthetic data in FUKA's format, on the
processor and (emulated) on the GPU. The exporter, `tools/fuka-export`, is written against FUKA's own exporter; it
has been built and run once with FUKA 2.4.5, on a Γ = 2 binary without GRHayL (16 December 2026, see
[How well it works](#how-well-it-works)), and builds against FUKA 3.0's exporter-only library (18 December 2026;
not yet run on 3.0 data). With a stellarcollapse table it waits for the tabulated equation of state
(see [What is not there yet](#what-is-not-there-yet)).*

[FUKA](https://github.com/FUKA-ID/fuka) (Frankfurt University/KADATH; Papenfort, Tootle, Grandclément, Most and
Rezzolla 2021, [arXiv:2103.09911](https://arxiv.org/abs/2103.09911)) computes initial data for binaries of neutron
stars and black holes. It solves the extended conformal thin-sandwich equations with the KADATH spectral library.
Unlike LORENE's published binaries, FUKA makes the data you ask for: any masses, spins, separation, and an
equation of state from a polytrope up to a stellarcollapse.org table. The 0.10 frontier study (Wen et al. 2026,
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
| `Cold_PWPoly` (a piecewise polytrope) | `[fluid] eos = "…"` (a built-in fit) or `[fluid.eos] kind = "piecewise"` with `k0`, `gammas`, `densities`; `[fluid] gamma_th` |
| `Cold_PWPoly` with one piece | `gamma` in `[initial_data]` (a Γ-law gas) |
| `grhayl_eos_tabulated` (a stellarcollapse table, FUKA built with GRHayL) | `[fluid.eos] kind = "tabulated"` with the same table, `cold_temperature` = FUKA's `T_beta`: once the tabulated equation of state is on this release line (it is being ported for 0.10; the import was first written and tested with it) |

FUKA's `Cold_Table` (a cold, one-dimensional table in LORENE's format, e.g. `togashi.lorene`) has no counterpart
here. Use the 3D table it was cut from instead, through GRHayL; FUKA's `eos/README.md` reports "excellent agreement"
between `dd2.lorene` and `dd2.stellarcollapse` data.

When the run starts (and in `roemer check`), the import compares the data with the evolution's equation of state
at every point above 10⁻³ of the largest density: the pressure, ε, and Y_e where FUKA states it. It refuses a
relative difference of the pressure above `eos_tolerance` (default 10⁻²), and (with a table) a cold slice that
isn't at FUKA's `T_beta`. It reports the differences in the run's log and attributes. The fluid then starts on the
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
`-DGRHAYL_INCLUDE_DIR=$GRHAYL_ROOT/include`, satisfy all three (the frontier study's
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

## A run file

```toml
format = 3
[grid]
spacing = 6.0
points = 49
levels = 5
[grid.chains]
from = 4
common_points = 81
points = 57
[initial_data]
kind = "fuka"
file = "bns.values"        # what fuka-export writes (relative to where roemer runs)
eos_tolerance = 0.01       # the largest relative difference of FUKA's pressure from the evolution's
# the stars' centres, as `fuka-export --centres ID.info` prints them
[[initial_data.star_centre]]
position = [-15.2, 0.0, 0.0]
[[initial_data.star_centre]]
position = [15.2, 0.0, 0.0]
[gauge]
initial = "from-data"      # the default: lapse and shift from the data set; "one" or "pre-collapsed": that lapse, zero shift
eta = 0.25                 # η·Δt ≤ 2 on the coarsest level (roemer check refuses the default 2 at this spacing)
[fluid]
eos = "sly"                # FUKA's Cold_PWPoly with the same pieces
gamma_th = 1.8
[fluid.atmosphere]
rho_atm = 1e-11
[evolution]
t_end = 5000.0
```

With FUKA's `grhayl_eos_tabulated` data (the frontier study's), `[fluid]` names the table instead, once the tabulated
equation of state is on this release line:

```toml
[fluid.eos]
kind = "tabulated"
table = "APRLDP.h5"        # the table FUKA used
cold_temperature = 0.01    # FUKA's T_beta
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

With synthetic data in `fuka-export`'s format (two TOV stars of SLy at x = ∓9, moving at ±0.3, boosted and
superposed, written in FUKA's units), the reader gives every field back to round-off, the comparison with the
evolution's SLy finds the data on its cold part, and a run with a chain of boxes per star on two levels, coupled to
Z4c, to t = 1, matches `kind = "stars"` with the same equation of state and stars to round-off; stopped and resumed
it is the same bit for bit, and a resume after the values file changed is refused
(`fuka::tests::a_fuka_run_equals_superposed_stars`). Data 3 % off SLy's pressure are refused (and run with
`eos_tolerance = 0.05`, starting on SLy's pressure), as are points written in LORENE's unit and values of the other
exporter (`fuka::tests::reads_a_synthetic_fuka_binary`). A binary off the x axis (both stars at y = −0.7, FUKA 3.0's
`comy` = 0.7, `com` = 0.4) is found at the run file's centres, its centres map onto Kadath's x axis and its origin
onto Kadath's (−com, comy); the same header stated as 2.x is refused, and a 2.4.5-format file with 2.x's centres is
read (`fuka::tests::fuka_origin_follows_the_exporter_version`). On the GPU (emulated without a card) the same binary with
chains that follow the stars equals the processor bit for bit, straight and resumed (GR32). The import was first
written with a synthetic stellarcollapse table: there the comparison found 10⁻¹⁴ in the pressure and nothing in ε
and Y_e, a `T_beta` different from the cold slice was refused, and the run matched `kind = "stars"` with the table
to 2 × 10⁻¹⁴; that test returns with the tabulated equation of state.

The first real FUKA data (16 December 2026): our own FUKA Γ = 2 binary (the benchmark's, resolution 9), exported to
the coarse benchmark grid's 7.8 M points and compared at t = 0 with LORENE's binary on the same grid: rest mass
3.24840 against 3.24801, ρ_max 9.5512 × 10⁻⁴ against 9.5466 × 10⁻⁴, FUKA's EOS equal to the evolution's to
4 × 10⁻¹⁶. The constraints at t = 0 were larger than LORENE's (H_rms 5.6 × 10⁻⁴ against 9.9 × 10⁻⁵ on the common
level): FUKA's solution was at its starting resolution; resolution 11 is solved, its comparison next.

## What is not there yet

- Tables: `[fluid.eos] kind = "tabulated"` with FUKA's `grhayl_eos_tabulated` data waits for the tabulated
  equation of state on this release line; the import's four questions to an equation of state (its cold pressure
  and ε, Y_e of its β-equilibrium, the cold slice's temperature, its highest density; `solver/src/fuka.rs`) each
  get the table's answer then, and `fuka-export` is built with GRHayL (`-DGRHAYL_EOS=ON`) to give Y_e.
- A short evolution from real FUKA data, and the constraints at resolution 11.
- The data set of Wen et al. 2026 (model 0000) and its APRLDP table (SROEOS with the Timmes electrons): we make
  both (the frontier study's `data_recipe`).
- FUKA's `Cold_Table` (one-dimensional tables in LORENE's format) and the hybrid `grhayl_eos_hybrid`.
- Black-hole–neutron-star and binary-black-hole data from FUKA.
