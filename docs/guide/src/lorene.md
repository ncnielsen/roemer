# Binary neutron stars: importing LORENE data

*On one grid level and on refined grids, with fixed boxes or with boxes that
follow the stars, on the processor and the GPU.*

The standard starting point for a binary-neutron-star merger is a quasi-equilibrium solution of the constraint
equations computed by a dedicated spectral solver. The software imports such solutions from
[LORENE](https://lorene.obspm.fr), the Meudon group's library, which also publishes a set of ready-made binaries.
This chapter shows how to bring one of them onto your grid: building LORENE, evaluating the data set at the grid's
points, and running it, and what to check in your run.

## How it works

LORENE stores a solution as spectral coefficients on its own grids (several spherical domains around each star).
Its `Bin_NS` export class evaluates the solution at any list of Cartesian points and returns the lapse, the
shift, the 3-metric, the extrinsic curvature, the baryon density, the specific internal energy and the fluid's
velocity. The software doesn't link LORENE. Instead, the import takes three steps:

1. `roemer lorene-points run.toml` writes the grid points of the run's boxes to a file (on refined grids also the
   centres of the boxes' cells, where the fluid lives there);
2. `lorene-export`, a small C++ program in `tools/lorene-export` that you build against LORENE, evaluates the data
   set at exactly those points and writes the values, in LORENE's units, to a second file;
3. `roemer run run.toml` reads the values, converts them, and sets up the Z4c variables and the fluid.

The values are taken at the grid points themselves rather than interpolated from a finer uniform grid. LORENE's
spectral evaluation is accurate to its own (spectral) precision, while interpolation would smear the stars'
surfaces, where the density's slope jumps. The price is that a new grid needs a new evaluation, which takes a few
minutes. If the grid changes after the evaluation, the run stops and tells you how many points are missing.

## Building LORENE

LORENE is C++ (with an optional Fortran part that `Bin_NS` doesn't need). It needs FFTW 3, LAPACK and BLAS, and
GSL; PGPLOT is optional and not used here. On Debian or Ubuntu the development packages are

```sh
sudo apt install g++ make libfftw3-dev liblapack-dev libblas-dev libgsl-dev
# optional, for LORENE's Fortran part:  sudo apt install gfortran
```

The source is in the Meudon group's CVS repository (`cvs -d :pserver:anonymous@octane.obspm.fr:/cvsroot checkout
Lorene`). The Einstein Toolkit keeps a snapshot of it with a few portability patches, which is what we used:

```sh
git clone https://github.com/einsteintoolkit/ExternalLibraries-LORENE
mkdir build && cd build
tar xzf ../ExternalLibraries-LORENE/dist/Lorene.tar.gz
for p in des makesystem pgplot openmp check_fopen_error eos_multi_poly eos_table_filepath infinity patchtest; do
  patch -p0 < ../ExternalLibraries-LORENE/dist/$p.patch
done
cd Lorene
export HOME_LORENE=$PWD
```

Then write `local_settings` (the compiler and the libraries) in that directory:

```make
CXX = g++
CXXFLAGS = -O2 -fPIC -DNDEBUG -w -std=gnu++11 -fpermissive
CXXFLAGS_G = $(CXXFLAGS)
F77 = false
INC = -I$(HOME_LORENE)/C++/Include -I$(HOME_LORENE)/C++/Include_extra
RANLIB = ls
MAKEDEPEND = : > $(df).d
DEPDIR = .deps
FFT_DIR = FFTW3
LIB_CXX = -lfftw3 -lstdc++ -lm
LIB_LAPACK = -llapack -lblas
LIB_PGPLOT =
LIB_GSL = -lgsl -lgslcblas
DONTBUILDDEBUGLIB = yes
```

and build the C++ library and the export library (about ten minutes on four cores; `-std=gnu++11 -fpermissive`
because LORENE's code predates current C++ standards):

```sh
make cpp export        # Lib/liblorene.a and Lib/liblorene_export.a
```

With gfortran, `make cpp fortran export` also builds the Fortran part. Without it, `lorene-export` links two
stand-ins for its 2D Poisson solver, which `Bin_NS` never calls.

**Without root access.** If the `-dev` packages are missing but the run-time libraries are installed (as on many
machines: `libfftw3-double3`, `liblapack3`, `libblas3`, `libgsl28`), you can still build: take the headers from
the sources (`fftw3.h` from `fftw-3.3.10/api/` of the FFTW tarball; every `gsl_*.h` of the GSL 2.8 tarball, copied
into one directory `include/gsl/`), make a directory of links `libfftw3.so → /usr/lib/x86_64-linux-gnu/libfftw3.so.3`
(and the same for `liblapack`, `libblas`, `libgsl`, `libgslcblas`), and add `-I…/include` to `INC` and `-L…/lib`
to the `LIB_` lines. That is how we built it for the checks below.

Now build `lorene-export`:

```sh
cd tools/lorene-export
make HOME_LORENE=/path/to/Lorene
```

`lorene-export` links LORENE, which is licensed under the GPL; the software itself stays independent of it.

## The data sets

The Meudon group publishes binaries of equal-mass Γ = 2 polytropes at several separations. The 0.9 benchmark is
`G2_I14vs14_D4R33_45km`: two irrotational stars of baryon mass 1.625 each (gravitational mass 1.515 each in
isolation), 45 km apart, ADM mass 2.9984, angular momentum 8.83542:

```sh
curl -O ftp://octane.obspm.fr/BinaryNS/GR/Polytrope/gamma2/Irrotation/EqualMass/equal_14vs14/G2_I14vs14_D4R33_45km.tar.gz
tar xzf G2_I14vs14_D4R33_45km.tar.gz        # resu.d is the solution
```

The same directory has the same binary at 50, 58, 60, 70, 80 and 100 km.

## A run file

```toml
format = 4
defaults = "0.17"
system = "fluid"
[grid]
spacing = 0.75
points = 81            # half-width 30: the stars reach about 24.4 from the centre
[initial_data]
kind = "lorene"
file = "bns.values"    # what lorene-export writes (relative to the run file's folder)
[evolution]
t_end = 200.0
[evolution.damping]
kappa1 = 0.02
[gauge]
initial = "from_data"   # lapse and shift from the data set (the default); "one" or "pre_collapsed": that lapse, zero shift
eta = 2.0
[fluid.atmosphere]
rho_atm = 1e-11        # the atmosphere's density
[fluid.eos]
kind = "from_data"     # the stars' own polytrope
[[observe]]
kind = "constraints"
every = 5.0
[[observe]]
kind = "fluid"
every = 5.0
```

The equation of state comes with the data: the stars' polytrope p = Kρ^Γ, evolved as a Γ-law gas
p = (Γ − 1)ρε (the `GammaLaw` case of the software's equation of state, with the data's Γ). The import refuses
data sets whose two stars have different equations of state, whose equation of state is not a single polytrope,
or whose values depart from the stated polytrope (the pressure (Γ − 1)ρε against Kρ^Γ, by more than 10⁻⁴ of the
central pressure: a thermal part, or another equation of state than the header says). Another `[fluid.eos] kind` than
`"from_data"` is refused for LORENE's data. Piecewise-polytropic LORENE data sets are not imported.

Then:

```sh
roemer lorene-points bns.toml                      # writes bns.points
lorene-export -j 6 resu.d bns.points bns.values    # six processes; a few minutes for a million points
roemer check bns.toml                              # describes the data set
roemer run bns.toml
```

At the start of the run the log reports the data set's own numbers next to those on your grid: the baryon mass
∫D d³x and the ADM mass. The ADM mass is taken from the conformal factor, M = −(1/2π)∮∂_rψ dS with ψ = χ^(−1/4),
which is exact for conformally flat data at any radius outside the matter; the `adm` observer's surface integral
of the metric is off by O(M/R) at the radii a small grid allows.

## Boxes that follow the stars

A merger wants the finest boxes on the stars, moving with them, and a common region where they meet: one chain of
boxes per star (`[grid.chains]`), as for `kind = "stars"` in [Neutron stars](fluids.md). There is one catch with
imported data. The boxes have to be laid out before LORENE evaluates the data at their points, so the software must
know where the stars are before it has seen any values. You give it their centres in the run file, and
`lorene-export` tells you what they are:

```sh
lorene-export --centres resu.d
```

```text
# the stars' centres in resu.d (LORENE's star 1 and star 2; unit of length 1.476687057 km)
[[initial_data.star_centre]]
position = [-15.236810, 0.000000, 0.000000]   # (-22.5000, 0.0000, 0.0000) km
[[initial_data.star_centre]]
position = [15.236810, 0.000000, 0.000000]   # (22.5000, 0.0000, 0.0000) km
```

These are the centres of the stars' own coordinate patches in LORENE, which LORENE keeps where each star's density
peaks; their distance is the separation the data set states. Paste the lines under `[initial_data]`:

```toml
format = 4
defaults = "0.17"
system = "fluid"
[grid]
spacing = 6.0
points = 49
levels = 5
[grid.chains]
first_level = 5  # level 5 holds one box per star, following it
common_points = 81  # level 4, the common region: half-width 30, holds both chains
points = 57      # half-width 10.5 at spacing 0.375: a star's radius is about 9.2
[initial_data]
kind = "lorene"
file = "bns.values"
[[initial_data.star_centre]]
position = [-15.236810, 0.0, 0.0]
[[initial_data.star_centre]]
position = [15.236810, 0.0, 0.0]
[fluid.eos]
kind = "from_data"
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 0.5              # η times the coarsest step (1.5) at most 2: the Gamma driver's damping stays stable
[evolution]
t_end = 5000.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "track"
every = 6.0
```

`roemer lorene-points` then lays the chains out about those centres and writes every box's points and cell
centres; `lorene-export` evaluates them in the same way. From then on it all works as for any other stars: each star is
tracked by its centre of rest mass (the matter above 10⁻³ of its central density within its radius of the last
centre), its chain follows it after every coarse step, and the chains merge into one box when they meet, inside
the common region. The `track` observer writes the centres.

When the run starts, it checks your centres against the data. `lorene-export` writes the stars' centres
into the values file too; each centre in the run file must lie within one cell of the finest level of one of them,
or the run stops and says by how much it missed. (For a values file without centres, from an early `lorene-export`, the
check uses the largest density evaluated near each centre instead.) For tracking, each star's radius is its largest
coordinate radius in the data set, and its central density the largest value evaluated within that radius.

Without centres in the run file, boxes that follow the stars and the `track` observer are refused, with a pointer
to `lorene-export --centres`. Adaptive refinement isn't available with imported data: its boxes come out of the data
themselves, and LORENE would have had to evaluate points nobody knew about yet.

We checked this with a synthetic binary: two TOV stars written in lorene-export's format (K = 100, Γ = 2, at
x = ∓9, moving at ±0.3 along y, boosted and superposed), with one chain per star on two levels, coupled to Z4c, to
t = 4. The run matches `kind = "stars"` with the same two stars (which sets up the same superposition, without the
round trip through LORENE's units) to 2 × 10⁻¹³; the stars move 0.80 along y, and their chains move a cell with
them; a run stopped and resumed is computationally equivalent, identical to the last bit (`lorene::tests::boxes_follow_imported_stars`). On the GPU
the same binary, with tracers and Ψ₄'s modes, gives output computationally equivalent to the processor's, also when stopped and resumed
(GR16, run without a card through the GPU crate's `emulate` feature).

## Units and conventions

LORENE gives coordinates in km, the extrinsic curvature in c/km, the baryon density in kg/m³, the specific
internal energy in c² and the velocities in c. The software works in G = c = M_sun = 1 and converts with LORENE's
own constants (G = 6.6726 × 10⁻¹¹ m³ kg⁻¹ s⁻², M_sun = 1.989 × 10³⁰ kg, as the Einstein Toolkit's importer does),
so that a solar mass of length is 1.4767 km and the masses come out as LORENE states them. `lorene-export` writes
the constants it used, and the reader refuses values made with different ones.

| LORENE | here |
|---|---|
| x^i [km] | x^i / 1.4767 |
| N, γ_ij | unchanged |
| β^i (LORENE's sign) | −β^i: LORENE's shift vector is minus the usual one |
| K_ij [c/km] | K_ij × 1.4767 |
| n_bar [kg/m³] | ρ = n_bar / 6.176 × 10²⁰ |
| ε, U^i | unchanged (U^i is the Valencia velocity v^i) |
| κ of p = κn^Γ [ρ_nuc c²/n_nuc^Γ] | K = κ ρ_nuc^(1−Γ), ρ_nuc = 1.66 × 10¹⁷ kg/m³ = 2.688 × 10⁻⁴ |

For the Γ = 2 data sets κ = 0.0332 gives K = 123.6, the value the papers that evolve them quote.

## How well it works

The import is checked on the benchmark binary at three spacings (masses, constraints, conversions, a short
evolution): [Neutron stars and matter](https://numericalsolution.com/verification/neutron-stars.html). The test `lorene::tests::lorene_benchmark_on_grids` (ignored in the
suite, as it needs the evaluated files) reproduces those numbers:
`NR_LORENE_RUNS=bns_h1.0.toml,bns_h0.75.toml,… cargo test --release -p numerical-relativity lorene_benchmark -- --ignored --nocapture`.

What to check in your own run:

- **Masses.** The baryon mass ∫D d³x on the grid should equal the data set's to the truncation error of the stars'
  surfaces. The ADM mass from the conformal factor depends on the radius of the sphere, because the orbit's extrinsic
  curvature outside it is left out: measure it at several radii and extrapolate (M − a/r^p). The `adm` observer's
  surface integral of the metric is not a measure of the mass at radii of a few tens.
- **Constraints.** Outside the stars the Hamiltonian constraint stays at the accuracy of the data set itself; inside it
  converges with the spacing; over the whole grid the stars' surfaces dominate and the convergence is about first order.
- **Resolution.** About nine points across a star's radius are enough to see the stars orbit, not for a merger: the
  rest mass falls at the stars' surfaces at such coarse spacing. A merger needs refined boxes that follow the stars
  (above).

**Atmosphere.** With the default treatment use `rho_atm = 1e-10` or more (the default): the recovery's fallbacks
for the moving stars' surface layer sit at 10⁴ and 10⁶ ρ_atm, and with `rho_atm = 1e-11` a surface cell at
D ≈ 10⁻⁵ failed after t = 1.5. For lower floors give the fallbacks as densities of their own (`reset_below`,
`cold_below` in `[fluid.atmosphere]`; see [Atmosphere](fluids.md#atmosphere)), as the benchmark run files do.

## What is not there yet

- Refined grids work with fixed boxes about `[grid] centre` and with boxes that follow the stars (see above): the
  spacetime is taken at every box's points and the fluid at every box's cell centres, both evaluated by LORENE (so
  evaluate again after changing the boxes; a values file made for one level lacks the cell centres, and the run
  says so). Adaptive refinement isn't available with imported data. A synthetic data set (a TOV star in
  lorene-export's format) runs on two fixed levels on the processor and, computationally equivalent, on the GPU (tests
  `lorene::tests::a_refined_run_from_imported_data` and GR15); a synthetic binary with chains likewise (GR16).
- Piecewise-polytropic and tabulated equations of state for LORENE's data. FUKA's data are imported with a
  piecewise polytrope, a Γ-law or a nuclear table: see [Importing FUKA data](fuka.md).
- `[device] kind = "gpu"`: refined runs from imported data are checked for computational equivalence with the processor (GR15, run
  without a card through the GPU crate's `emulate` feature); one-level runs set up the same objects as on the
  processor and haven't been tried on a card with imported data yet.
