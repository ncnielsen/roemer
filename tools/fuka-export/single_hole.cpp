// fuka-export for a single black hole: FUKA 3.0's BH_TOTAL_BC.*.info with its .dat, at given points OUTSIDE its
// excision sphere. Points inside get a flag and no value (NaN): FUKA solves nothing there. FUKA's own exporter fills
// the inside by an extrapolation, which is not passed on; how to fill it is for the program that reads the file.
//
//   fuka-export [-j N] BH_TOTAL_BC.1.0.84.s0.r13.info POINTS.bin VALUES.bin
//
// Units. The data are a solution without matter and so without a scale: one unit of length of the software is taken as
// one unit of FUKA's (the unit of `mch`), and no constant of nature enters. A point at x km in POINTS.bin lies at
// x / (km per unit) in FUKA's coordinates. (With stars the two units differ by 7e-5, see fuka_export.cpp.)
// The hole sits at the origin and spins about z.
//
// POINTS.bin: as in fuka_export.cpp.
// VALUES.bin: "NRFHOL01", u64 n, f64 km per unit (echoed), u64 number of scalars (16), the scalars (f64):
//    0, 1  smallest and largest radius of the excision surface, the apparent horizon (equal: a sphere)
//    2     radius where FUKA's outermost, compactified domain begins
//    3, 4  irreducible and Christodoulou mass (what the data were solved for)
//    5, 6  dimensionless spin J/M_ch^2, angular velocity parameter Omega
//    7     total (ADM) mass: -1/(2 pi) times the surface integral of dr(psi) at infinity
//    8     Komar mass: 1/(4 pi) times the surface integral of dr(alpha) at infinity
//    9,10  smallest and largest lapse on the excision surface
//   11-13  FUKA's collocation points in r, theta, phi (first domain outside the hole)
//   14     number of points flagged as inside
//   15     FUKA's version, major * 10000 + minor * 100 + patch
// then one string (u64 length + bytes: the ID.info given), then 20 arrays of n f64: x, y, z [km, as read], the flag
// (1 outside, 0 inside: all that follows is NaN), alpha, beta^x, beta^y, beta^z (the usual sign:
// dt g = -2 alpha K + L_beta g), g_xx, g_xy, g_xz, g_yy, g_yz, g_zz, K_xx, K_xy, K_xz, K_yy, K_yz, K_zz.
#include "single_hole.hpp"

#include <cmath>
#include <cstring>
#include <fstream>
#include <vector>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include "files.hpp"

bool is_single_hole(const std::string& info) {
    std::ifstream in(info);
    std::string word;
    return (in >> word) && word == "bh";
}

#if __has_include("FUKA_Solvers/BH_XCTS/utilities/BH_XCTS_exporter.hpp")
#include "Configurator/config_bco.hpp"
#include "FUKA_Solvers/BH_XCTS/utilities/BH_XCTS_exporter.hpp"
#include "FUKA_Solvers/utilities/fuka_version.hpp"
#include "bco_utilities.hpp"

using namespace Kadath;
using namespace Kadath::FUKA_Config;
using exporter_t = Kadath::FUKA_Solvers::CFMS_BH_Exporter;
using X = exporter_t::OUTPUT_VARS;

static const int NSCAL = 16;
static const int NVAL = 17; // the flag and 16 fields
// The first domain outside the hole: 0 and 1 lie inside the excision surface, and the exporter fills them.
static const int OUTSIDE = 2;

// The largest radius of the excision surface, a hair larger: a point on the surface counts as inside.
static double flag_radius(const exporter_t& ex) {
    return Kadath::bco_utils::get_rmin_rmax(*ex.get_space(), 1)[1] * (1.0 + 1e-10);
}

static void evaluate(const std::string& info, const std::vector<double>& xyz, uint64_t lo, uint64_t hi, FILE* f) {
    exporter_t ex(info);
    const double r_in = flag_radius(ex);
    const X order[16] = {X::ALPHA, X::BETA1, X::BETA2, X::BETA3, X::G11, X::G12, X::G13, X::G22,
                         X::G23,   X::G33,   X::K11,   X::K12,   X::K13, X::K22, X::K23, X::K33};
    std::vector<std::vector<double>> out(NVAL, std::vector<double>(hi - lo, NAN));
    for (uint64_t i = lo; i < hi; i++) {
        const double x = xyz[3 * i], y = xyz[3 * i + 1], z = xyz[3 * i + 2];
        const bool outside = std::sqrt(x * x + y * y + z * z) > r_in;
        out[0][i - lo] = outside ? 1.0 : 0.0;
        if (!outside) continue;
        const auto v = ex.export_pointwise(x, y, z);
        for (int k = 0; k < 16; k++) {
            if (!std::isfinite(v[order[k]])) die("a value outside the hole is not finite");
            out[k + 1][i - lo] = v[order[k]];
        }
    }
    for (auto& a : out) put(f, a.data(), 8 * a.size());
}

// A surface integral at infinity of an expression in P (conformal factor) and N (lapse).
static double at_infinity(exporter_t& ex, const char* definition, const char* name) {
    auto& space = *ex.get_space();
    const int last = space.get_nbr_domains() - 1;
    Base_tensor basis(ex.get_shift()->get_basis());
    Metric_flat flat(space, basis);
    System_of_eqs syst(space, last, last);
    flat.set_system(syst, "f");
    syst.add_cst("PI", M_PI);
    syst.add_cst("P", *ex.get_conformal_factor());
    syst.add_cst("N", *ex.get_lapse());
    syst.add_def(last, definition);
    return space.get_domain(last)->integ(syst.give_val_def(name)()(last), OUTER_BC);
}

int export_single_hole(const std::string& info, const std::string& points, const std::string& values, int jobs) {
    FILE* fp = fopen(points.c_str(), "rb");
    if (!fp) die(points + ": cannot open");
    char magic[8];
    get(fp, magic, 8);
    if (memcmp(magic, "NRLPTS01", 8) != 0) die(points + ": not a points file of roemer fuka-points");
    double km_per_unit;
    uint64_t n;
    get(fp, &km_per_unit, 8);
    get(fp, &n, 8);
    std::vector<double> km(3 * n), xyz(3 * n);
    get(fp, km.data(), 8 * km.size());
    fclose(fp);
    for (size_t i = 0; i < km.size(); i++) xyz[i] = km[i] / km_per_unit;

    // refused before the long part
    {
        kadath_config_boost<BCO_BH_INFO> cfg(info);
        const double vx = cfg(BVELX), vy = cfg(BVELY);
        if ((std::isfinite(vx) && vx != 0.0) || (std::isfinite(vy) && vy != 0.0)) die(info + ": a boosted hole (LINBOOST) is not supported");
    }
    fprintf(stderr, "fuka-export: %llu points around a single black hole, %d process(es)\n", (unsigned long long)n, jobs);

    std::vector<uint64_t> lo(jobs), hi(jobs);
    std::vector<std::string> part(jobs);
    std::vector<pid_t> kids;
    for (int c = 0; c < jobs; c++) {
        lo[c] = n * c / jobs;
        hi[c] = n * (c + 1) / jobs;
        part[c] = values + ".part" + std::to_string(c);
    }
    auto work = [&](int c) {
        FILE* f = fopen(part[c].c_str(), "wb");
        if (!f) die(part[c] + ": cannot write");
        evaluate(info, xyz, lo[c], hi[c], f);
        if (fclose(f) != 0) die(part[c] + ": write failed");
    };
    for (int c = 1; c < jobs; c++) {
        pid_t pid = fork();
        if (pid < 0) die("fork failed");
        if (pid == 0) {
            work(c);
            _exit(0);
        }
        kids.push_back(pid);
    }
    work(0);
    for (pid_t pid : kids) {
        int status = 0;
        waitpid(pid, &status, 0);
        if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) die("a worker process failed");
    }

    exporter_t ex(info);
    auto& cfg = *ex.get_bconfig();
    auto& space = *ex.get_space();
    const auto rim = Kadath::bco_utils::get_rmin_rmax(space, 1);
    const auto lapse = Kadath::bco_utils::get_field_min_max(*ex.get_lapse(), OUTSIDE, INNER_BC);
    const auto orders = space.get_domain(OUTSIDE)->get_nbr_points();
    const double r_in = flag_radius(ex);
    uint64_t inside = 0;
    for (uint64_t i = 0; i < n; i++) inside += !(std::sqrt(xyz[3 * i] * xyz[3 * i] + xyz[3 * i + 1] * xyz[3 * i + 1] + xyz[3 * i + 2] * xyz[3 * i + 2]) > r_in);
    const double scal[NSCAL] = {rim[0], rim[1], Kadath::bco_utils::get_radius(space.get_domain(space.get_nbr_domains() - 2), OUTER_BC),
                                cfg(MIRR), cfg(MCH), cfg(CHI), cfg(OMEGA),
                                at_infinity(ex, "Madm = -dr(P) / 2 / PI", "Madm"), at_infinity(ex, "Mk = dr(N) / 4 / PI", "Mk"),
                                lapse[0], lapse[1], double(orders(0)), double(orders(1)), double(orders(2)), double(inside),
                                FUKA_VERSION_MAJOR * 10000.0 + FUKA_VERSION_MINOR * 100.0 + FUKA_VERSION_PATCH};
    FILE* f = fopen(values.c_str(), "wb");
    if (!f) die(values + ": cannot write");
    const uint64_t nscal = NSCAL;
    put(f, "NRFHOL01", 8);
    put(f, &n, 8);
    put(f, &km_per_unit, 8);
    put(f, &nscal, 8);
    put(f, scal, sizeof scal);
    put_string(f, info);
    for (int a = 0; a < 3; a++) {
        std::vector<double> col(n);
        for (uint64_t i = 0; i < n; i++) col[i] = km[3 * i + a];
        put(f, col.data(), 8 * n);
    }
    std::vector<FILE*> in(jobs);
    for (int c = 0; c < jobs; c++) {
        in[c] = fopen(part[c].c_str(), "rb");
        if (!in[c]) die(part[c] + ": missing");
    }
    std::vector<double> buf;
    for (int k = 0; k < NVAL; k++) {
        for (int c = 0; c < jobs; c++) {
            buf.resize(hi[c] - lo[c]);
            get(in[c], buf.data(), 8 * buf.size());
            put(f, buf.data(), 8 * buf.size());
        }
    }
    if (fclose(f) != 0) die(values + ": write failed");
    for (int c = 0; c < jobs; c++) {
        fclose(in[c]);
        remove(part[c].c_str());
    }
    fprintf(stderr, "fuka-export: wrote %s; excision radius %.6f, %llu points inside it have no value\n", values.c_str(), rim[1], (unsigned long long)inside);
    return 0;
}
#else
int export_single_hole(const std::string& info, const std::string&, const std::string&, int) {
    die(info + ": a single black hole needs FUKA 3.0");
    return 1;
}
#endif
