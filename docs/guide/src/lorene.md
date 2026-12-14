# Binary neutron stars: importing LORENE data

*Since release 0.9 (roadmap 5g). One grid level for now; fluids on refined grids follow (5f).*

The standard starting point for a binary-neutron-star merger is a quasi-equilibrium solution of the constraint
equations computed by a dedicated spectral solver. The software imports such solutions from
[LORENE](https://lorene.obspm.fr), the Meudon group's library, which also publishes a set of ready-made binaries.
This chapter shows how to bring one of them onto your grid: building LORENE, evaluating the data set at the grid's
points, and running it. It also gives the checks we made on the 0.9 benchmark, so you know what to expect.

## How it works

LORENE stores a solution as spectral coefficients on its own grids (several spherical domains around each star).
Its `Bin_NS` export class evaluates the solution at any list of Cartesian points and returns the lapse, the
shift, the 3-metric, the extrinsic curvature, the baryon density, the specific internal energy and the fluid's
velocity. The software doesn't link LORENE. Instead, the import takes three steps:

1. `nr-run lorene-points run.toml` writes the grid points of the run's boxes to a file;
2. `lorene-export`, a small C++ program in `tools/lorene-export` that you build against LORENE, evaluates the data
   set at exactly those points and writes the values, in LORENE's units, to a second file;
3. `nr-run run run.toml` reads the values, converts them, and sets up the Z4c variables and the fluid.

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
format = 2
[grid]
spacing = 0.75
points = 81            # half-width 30: the stars reach about 24.4 from the centre
[initial_data]
kind = "lorene"
file = "bns.values"    # what lorene-export writes (relative to where nr-run runs)
rho_atm = 1e-11        # the atmosphere's density
initial_gauge = "lorene"   # lapse and shift from the data set; "standard": [gauge] initial_lapse, zero shift
[evolution]
t_end = 200.0
[[observe]]
kind = "constraints"
every = 5.0
[[observe]]
kind = "fluid"
every = 5.0
```

The equation of state comes with the data: the stars' polytrope p = Kρ^Γ, evolved as a Γ-law gas
p = (Γ − 1)ρε. The import refuses data sets whose two stars have different equations of state, or whose
equation of state is not a single polytrope (piecewise polytropes and tables arrive with 5d and 5e).

Then:

```sh
nr-run lorene-points bns.toml                      # writes bns.points
lorene-export -j 6 resu.d bns.points bns.values    # six processes; a few minutes for a million points
nr-run check bns.toml                              # describes the data set
nr-run run bns.toml
```

At the start of the run the log reports the data set's own numbers next to those on your grid: the baryon mass
∫D d³x and the ADM mass. The ADM mass is taken from the conformal factor, M = −(1/2π)∮∂_rψ dS with ψ = χ^(−1/4),
which is exact for conformally flat data at any radius outside the matter; the `adm` observer's surface integral
of the metric is off by O(M/R) at the radii a small grid allows.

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

RESULTS
