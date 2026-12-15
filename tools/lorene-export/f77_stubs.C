// Stand-ins for the two Fortran routines of LORENE's F77 part (the 2D Poisson solver of Map_af::poisson2d),
// linked only when LORENE was built without a Fortran compiler: Bin_NS never calls them, but the C++ library
// refers to them. If one is ever called, the program stops with a message.
#include <cstdio>
#include <cstdlib>

extern "C" void poiss2di_(...) {
    fprintf(stderr, "lorene-export: LORENE's Fortran 2D Poisson solver is needed but was not built (install gfortran and build LORENE's F77 part)\n");
    abort();
}

extern "C" void poiss2d_(...) {
    fprintf(stderr, "lorene-export: LORENE's Fortran 2D Poisson solver is needed but was not built (install gfortran and build LORENE's F77 part)\n");
    abort();
}
