// The star solver of ExoZvezda alone, without its library: AMPLITUDE SOLITONIC(0|1) SIGMA LENGTH POINTS
// Its header is included from the other repository and is not copied here. What it asks of its library is given below: a place for its messages and a way to stop.
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <cmath>
#include <array>
#include <vector>
#define CH_SPACEDIM 3
using std::endl;
static std::ostream &pout() { return std::cerr; }
struct MayDay { static void Error(const char *why) { std::cerr << why << std::endl; std::exit(3); } };
#include "ComplexPotential.hpp"
#include "BosonStarParams.hpp"
#include "BosonStarSolver.hpp"

int main(int n, char **a)
{
    if (n != 6) { std::cerr << "driver AMPLITUDE SOLITONIC SIGMA LENGTH POINTS" << endl; return 2; }
    BosonStar_params_t p{};
    p.central_amplitude_CSF = std::atof(a[1]);
    p.gridpoints = std::atoi(a[5]);
    p.niter = 17; p.PSC = 2.0; p.OMC = 0.5; p.BS_enable_matching = true; p.BS_solver_verbosity = true; // the example's values
    ComplexPotential::params_t v{};
    v.scalar_mass = 1.0; v.phi4_coeff = 0.0; v.solitonic = std::atoi(a[2]) != 0; v.sigma_solitonic = std::atof(a[3]);
    BosonStarSolver s;
    s.set_initialcondition_params(p, v, std::atof(a[4]));
    s.main();
    const int last = p.gridpoints - 1;
    std::cout.precision(12);
    std::cout << "amplitude,sigma,length,points,mass,adm_mass,frequency,radius\n" << a[1] << "," << a[3] << "," << a[4] << "," << a[5] << "," << s.boson_mass[last] << "," << s.adm_mass[last] << "," << s.get_BSfrequency() << "," << s.radius << "\n";
    return 0;
}
