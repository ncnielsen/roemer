// fuka-export: evaluate a FUKA binary-neutron-star data set (ID.info + ID.dat) at the grid points of a run file.
//
//   fuka-export [-j N] ID.info POINTS.bin VALUES.bin
//   fuka-export --centres ID.info
//
// The second form prints the stars' centres (the centres of FUKA's star domains, in the exporter's evolution
// coordinates, see "The origin" below) in the software's units, as [[initial_data.star_centre]] entries for a run
// file whose boxes follow the stars.
//
// FUKA 3.0 (github.com/FUKA-ID/fuka, release/v3.0.0 at c428d62) and 2.4.5 (bitbucket.org/fukaws/fuka, 34513e8):
// the version is found from the headers (3.0 moved the exporter to
// include/FUKA_Solvers/BNS_XCTS/utilities/BNS_XCTS_exporter.hpp; its class and calls are unchanged). Build against
// 3.0's exporter-only library (-DKADATH_EXPORTER_ONLY=ON: no MPI, ScaLAPACK or MUMPS), or its normal library, or
// 2.4.5's; see CMakeLists.txt.
//
// The origin. The points are evolution coordinates, and FUKA's exporter decides where their origin lies in
// FUKA's (Kadath's) frame, where the stars sit on the x axis. FUKA 3.0 puts it at the binary's centre of mass: the
// evolution point (x, y, z) is Kadath's (x - com, y + comy, z) (RELEASE_NOTES.MD, "Exporter origin"); 2.4.5's
// BNS exporter took (x - com, y - comy, z), the y shift with the wrong sign. The software's origin is the
// exporter's, so the centres written here follow the same rule: Kadath's (x_star, 0, 0) is (x_star + com, -comy, 0)
// with 3.0 and (x_star + com, comy, 0) with 2.4.5; the run's points, the centres and the values agree either way,
// and the values file states FUKA's version so that the software knows which (solver/src/fuka.rs). With 3.0
// data at the same points, the stars therefore lie 2 comy lower in y than with 2.4.5 (comy is non-zero after
// FUKA's eccentricity reduction, ECC_RED).
//
// POINTS.bin is written by `roemer fuka-points FILE.toml`; VALUES.bin is read by `[initial_data] kind = "fuka"`.
// The values are those of FUKA's own exporter (Kadath::FUKA_Solvers::CFMS_BNS_Exporter::export_pointwise, in
// include/FUKA_Solvers/BNS_XCTS/utilities/BNS_XCTS_exporter.hpp in 3.0 and include/Solvers/bns_xcts/bns_exporter.hpp
// in 2.4.5, the code behind the Einstein Toolkit's KadathImporter), in FUKA's units
// (G = c = M_sun = 1 with the Cactus constants of include/EOS/standalone/margherita.hh), and the software
// converts them (solver/src/fuka.rs). With FUKA built with GRHayL and a stellarcollapse table
// (eostype grhayl_eos_tabulated), Y_e of GRHayL's beta-equilibrium at FUKA's T_beta is written as well.
//
// File formats (little-endian):
//   POINTS.bin: "NRLPTS01", f64 length unit in km (the software's), u64 n, then n x (x, y, z) in km.
//   VALUES.bin: "NRFVAL02", u64 n, f64 km per unit (echoed from POINTS.bin), 3 x f64 FUKA's units (length [cm],
//               time [s], density [g/cm^3]), 27 x f64 (distance, global_omega, com, comy, madm1, madm2 (isolated
//               ADM masses), mb1, mb2 (baryon masses), chi1, chi2, the binary's ADM mass (surface integral at
//               infinity), T_beta [MeV] (NaN unless a stellarcollapse table), the centres x, y, z of star 1 and
//               of star 2 (points' frame), the coordinate radii of star 1 (towards the companion, along y, along z,
//               away from it) and of star 2, FUKA's version as major * 10000 + minor * 100 + patch, 20000 for
//               2.x), then three strings (u64 length + bytes: eostype, eosfile, the
//               ID.info given), then 26 arrays of n f64: x, y, z [km, as read], alpha, beta^x, beta^y, beta^z
//               (the usual sign), g_xx, g_xy, g_xz, g_yy, g_yz, g_zz, K_xx, K_xy, K_xz, K_yy, K_yz, K_zz, rho, eps,
//               press, v^x, v^y, v^z (Valencia: relative to the Eulerian observer), Y_e (NaN where not stated).
//
// With -j N the points are split among N processes (fork: each loads the data set itself, so the library's
// memory pools need no DEFAULT_KAD_MEM; 3.0's exporter-only library defines it anyway).
//
// This program links FUKA/KADATH (GPL); the software itself does not depend on it. See the guide's chapter on
// importing FUKA data for the build steps.

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include "Configurator/config_binary.hpp"
#if __has_include("FUKA_Solvers/BNS_XCTS/utilities/BNS_XCTS_exporter.hpp")
#include "FUKA_Solvers/BNS_XCTS/utilities/BNS_XCTS_exporter.hpp"
#if __has_include("FUKA_Solvers/utilities/fuka_version.hpp")
#include "FUKA_Solvers/utilities/fuka_version.hpp"
#endif
#define FUKA_EXPORT_V3 1
#else
#include "Solvers/bns_xcts/bns_exporter.hpp"
#define FUKA_EXPORT_V3 0
#endif

using namespace Kadath;
using namespace Kadath::FUKA_Config;
using exporter_t = Kadath::FUKA_Solvers::CFMS_BNS_Exporter;
using X = exporter_t::OUTPUT_VARS;

// FUKA's version as written to the values file: major * 10000 + minor * 100 + patch (fuka_version.hpp, 3.0 and
// later; 30000 if a 3.0 tree lacks it), 20000 for the 2.x series (no version macros).
#if defined(FUKA_VERSION_MAJOR)
static const double FUKA_VERSION_CODE = FUKA_VERSION_MAJOR * 10000.0 + FUKA_VERSION_MINOR * 100.0 + FUKA_VERSION_PATCH;
#elif FUKA_EXPORT_V3
static const double FUKA_VERSION_CODE = 30000.0;
#else
static const double FUKA_VERSION_CODE = 20000.0;
#endif
// The sign of comy in the exporter's map from evolution to Kadath coordinates, y_kadath = y + sign * comy (see "The
// origin" above): 3.0 puts the origin at the centre of mass, Kadath's (-com, comy).
static const double COMY_SIGN = FUKA_EXPORT_V3 ? 1.0 : -1.0;
static const char* ORIGIN_TEXT = FUKA_EXPORT_V3 ? "the centre of mass, Kadath's (-com, comy) (FUKA 3.0)"
                                                : "Kadath's (-com, -comy) (FUKA 2.x)";

static void die(const std::string& m) {
    fprintf(stderr, "fuka-export: %s\n", m.c_str());
    exit(1);
}

static void put(FILE* f, const void* p, size_t bytes) {
    if (fwrite(p, 1, bytes, f) != bytes) die("write failed");
}

static void get(FILE* f, void* p, size_t bytes) {
    if (fread(p, 1, bytes, f) != bytes) die("read failed (truncated file?)");
}

static void put_string(FILE* f, const std::string& s) {
    uint64_t len = s.size();
    put(f, &len, 8);
    put(f, s.data(), len);
}

// FUKA's units: the Cactus constants of include/EOS/standalone/margherita.hh (Margherita_constants::LENGTHGF,
// TIMEGF, INVRHOGF), the software's: G M_sun / c^2 with the IAU's G M_sun (solver/src/eos.rs)
static const double LENGTHGF = 6.77269222552442e-06;
static const double TIMEGF = 2.03040204956746e05;
static const double INVRHOGF = 6.17714470405638e17;

static const int NSCAL = 27; // the header's scalars
static const int NARR = 26;  // with x, y, z
static const int NVAL = 23;  // evaluated: alpha .. v^z, Y_e

// The EOS file as FUKA resolves it: a name without a path lies in $HOME_KADATH/eos/.
static std::string eos_path(const std::string& file) {
    if (file.find('/') != std::string::npos) return file;
    const char* home = std::getenv("HOME_KADATH");
    return std::string(home ? home : ".") + "/eos/" + file;
}

// T_beta [MeV] of a stellarcollapse configuration file (eos/dd2.stellarcollapse: "T_beta: 0.01"); NaN for others.
static double t_beta_of(const std::string& eos_type, const std::string& file) {
    if (eos_type != "grhayl_eos_tabulated") return NAN;
    std::ifstream in(eos_path(file));
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind("T_beta:", 0) == 0) return std::stod(line.substr(7));
    }
    return NAN;
}

// Y_e at rho: GRHayL's beta-equilibrium at T_beta (FUKA's grhayl_eos_tabulated), else NaN. GRHayL's 1D lookup
// interpolates from the nearest density node's cell, not the left one's (find_left_index_uniform_array), as for
// FUKA's pressure: written as FUKA computes it, so that the import's check (fuka::eos_mismatch, which emulates the
// lookup) sees what FUKA used. The evolution takes Y_e from its own table, not from this value.
static double ye_of(const std::string& eos_type, double rho) {
#ifdef WITH_GRHAYL_EOS
    if (eos_type == "grhayl_eos_tabulated" && rho > 0.0) {
        using eos_t = Kadath::FUKA_EOS::FUKA_EOS_Wrapper<Kadath::FUKA_EOS::fuka_eos_t, Kadath::FUKA_EOS::ghl_eos_tabulated>;
        const double r = Kadath::GHL_EOS::ghl_tabulated_check_rho(eos_t::ghl_eos_params, rho);
        return ghl_tabulated_compute_Ye_from_rho(eos_t::ghl_eos_params.get(), r);
    }
#endif
    (void)eos_type;
    (void)rho;
    return NAN;
}

// The stars' centres in the points' frame: the centres of FUKA's star domains (on Kadath's x axis), mapped to
// the exporter's evolution coordinates (the inverse of its x - com, y + COMY_SIGN * comy).
static void centres_of(exporter_t& ex, double c[6]) {
    auto& cfg = *ex.get_bconfig();
    auto& space = *ex.get_space();
    const double com = cfg(BIN_PARAMS::COM), comy = std::isnan(cfg(BIN_PARAMS::COMY)) ? 0.0 : cfg(BIN_PARAMS::COMY);
    const double x1 = Kadath::bco_utils::get_center(space, space.NS1), x2 = Kadath::bco_utils::get_center(space, space.NS2);
    const double y = -COMY_SIGN * comy;
    const double c6[6] = {x1 + com, y, 0.0, x2 + com, y, 0.0};
    for (int i = 0; i < 6; i++) c[i] = c6[i];
}

// The coordinate radius of a star along the unit direction (dx, dy, dz) from its centre: where FUKA's log-enthalpy
// reaches 0 (its fields are cut there), by stepping out to a bracket and bisecting.
static double radius_along(exporter_t& ex, const double* c, double dx, double dy, double dz, double r_max) {
    auto H = [&](double r) {
        auto v = ex.interpolate_pointwise_subset(c[0] + r * dx, c[1] + r * dy, c[2] + r * dz, {exporter_t::XCTS_H});
        return v[exporter_t::XCTS_H];
    };
    const int steps = 400;
    double lo = 0.0, hi = r_max;
    for (int k = 1; k <= steps; k++) {
        double r = r_max * k / steps;
        if (H(r) <= 1e-12) {
            hi = r;
            break;
        }
        lo = r;
    }
    for (int k = 0; k < 60; k++) {
        double m = 0.5 * (lo + hi);
        if (H(m) > 1e-12) lo = m; else hi = m;
    }
    return 0.5 * (lo + hi);
}

// The binary's ADM mass: -(2/4piG) times the surface integral of dr(P) at infinity (FUKA's BNS reader,
// codes/FUKA/BNS/src/reader.cpp).
static double adm_mass(exporter_t& ex) {
    auto& cfg = *ex.get_bconfig();
    auto& space = *ex.get_space();
    const int ndom = space.get_nbr_domains();
    Base_tensor basis(ex.get_shift()->get_basis());
    Metric_flat fmet(space, basis);
    System_of_eqs syst(space, ndom - 1, ndom - 1);
    fmet.set_system(syst, "f");
    syst.add_cst("4piG", cfg(BIN_PARAMS::QPIG));
    syst.add_cst("P", *ex.get_conformal_factor());
    syst.add_def(ndom - 1, "Madm = -dr(P) * 2 / 4piG");
    return space.get_domain(ndom - 1)->integ(syst.give_val_def("Madm")()(ndom - 1), OUTER_BC);
}

// Evaluate points [lo, hi) and write the NVAL arrays to f.
static void evaluate(const std::string& info, const std::vector<double>& xs, const std::vector<double>& ys, const std::vector<double>& zs, uint64_t lo,
                     uint64_t hi, FILE* f) {
    exporter_t ex(info);
    const std::string eos_type = ex.get_bconfig()->template eos<std::string>(EOS_PARAMS::EOSTYPE, NODES::BCO1);
    const size_t m = hi - lo;
    std::vector<std::vector<double>> out(NVAL, std::vector<double>(m));
    for (uint64_t i = lo; i < hi; i++) {
        auto v = ex.export_pointwise(xs[i], ys[i], zs[i]);
        const X order[22] = {X::ALPHA, X::BETA1, X::BETA2, X::BETA3, X::G11, X::G12, X::G13, X::G22, X::G23, X::G33, X::K11,
                             X::K12,   X::K13,   X::K22,   X::K23,   X::K33, X::RHO, X::EPS, X::PRESS, X::VEL1, X::VEL2, X::VEL3};
        for (int k = 0; k < 22; k++) out[k][i - lo] = v[order[k]];
        out[22][i - lo] = ye_of(eos_type, v[X::RHO]);
    }
    for (auto& a : out) put(f, a.data(), 8 * m);
}

int main(int argc, char** argv) {
    int jobs = 1;
    std::vector<std::string> args;
    for (int i = 1; i < argc; i++) {
        if (std::string(argv[i]) == "-j" && i + 1 < argc) {
            jobs = atoi(argv[++i]);
        } else {
            args.push_back(argv[i]);
        }
    }
    const double fuka_cm = 1.0 / LENGTHGF;
    const double ours_km = 1.3271244e26 / (2.99792458e10 * 2.99792458e10) / 1e5;
    if (args.size() == 2 && args[0] == "--centres") {
        exporter_t ex(args[1]);
        double c[6];
        centres_of(ex, c);
        const double to_ours = fuka_cm / 1e5 / ours_km;
        printf("# the stars' centres in %s (FUKA's star 1 and star 2; unit of length %.9f km; origin at %s)\n", args[1].c_str(), ours_km,
               ORIGIN_TEXT);
        for (int i = 0; i < 2; i++) {
            printf("[[initial_data.star_centre]]\nposition = [%.6f, %.6f, %.6f]   # (%.4f, %.4f, %.4f) km\n", c[3 * i] * to_ours, c[3 * i + 1] * to_ours,
                   c[3 * i + 2] * to_ours, c[3 * i] * fuka_cm / 1e5, c[3 * i + 1] * fuka_cm / 1e5, c[3 * i + 2] * fuka_cm / 1e5);
        }
        return 0;
    }
    if (args.size() != 3 || jobs < 1) {
        fprintf(stderr, "usage: fuka-export [-j N] ID.info POINTS.bin VALUES.bin | fuka-export --centres ID.info\n");
        return 2;
    }
    const std::string info = args[0], points = args[1], values = args[2];

    FILE* fp = fopen(points.c_str(), "rb");
    if (!fp) die(points + ": cannot open");
    char magic[8];
    get(fp, magic, 8);
    if (memcmp(magic, "NRLPTS01", 8) != 0) die(points + ": not a points file of roemer fuka-points");
    double km_per_unit;
    uint64_t n;
    get(fp, &km_per_unit, 8);
    get(fp, &n, 8);
    std::vector<double> xyz(3 * n);
    get(fp, xyz.data(), 8 * 3 * n);
    fclose(fp);
    // the points in FUKA's unit of length (km -> cm -> FUKA's)
    std::vector<double> xs(n), ys(n), zs(n);
    for (uint64_t i = 0; i < n; i++) {
        xs[i] = xyz[3 * i] * 1e5 / fuka_cm;
        ys[i] = xyz[3 * i + 1] * 1e5 / fuka_cm;
        zs[i] = xyz[3 * i + 2] * 1e5 / fuka_cm;
    }
    fprintf(stderr, "fuka-export: %llu points (length unit %.9f km), %d process(es); FUKA %s, origin at %s\n", (unsigned long long)n,
            km_per_unit, jobs, FUKA_EXPORT_V3 ? "3.x" : "2.x", ORIGIN_TEXT);

    std::vector<uint64_t> lo(jobs), hi(jobs);
    for (int c = 0; c < jobs; c++) {
        lo[c] = n * c / jobs;
        hi[c] = n * (c + 1) / jobs;
    }
    std::vector<pid_t> kids;
    for (int c = 1; c < jobs; c++) {
        pid_t pid = fork();
        if (pid < 0) die("fork failed");
        if (pid == 0) {
            std::string part = values + ".part" + std::to_string(c);
            FILE* f = fopen(part.c_str(), "wb");
            if (!f) die(part + ": cannot write");
            evaluate(info, xs, ys, zs, lo[c], hi[c], f);
            fclose(f);
            _exit(0);
        }
        kids.push_back(pid);
    }
    std::string part0 = values + ".part0";
    {
        FILE* f = fopen(part0.c_str(), "wb");
        if (!f) die(part0 + ": cannot write");
        evaluate(info, xs, ys, zs, lo[0], hi[0], f);
        fclose(f);
    }
    for (pid_t pid : kids) {
        int status = 0;
        waitpid(pid, &status, 0);
        if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) die("a worker process failed");
    }

    // the header: FUKA's scalars, the centres, the radii, the ADM mass
    exporter_t ex(info);
    auto& cfg = *ex.get_bconfig();
    const std::string eos_type = cfg.template eos<std::string>(EOS_PARAMS::EOSTYPE, NODES::BCO1);
    const std::string eos_file = cfg.template eos<std::string>(EOS_PARAMS::EOSFILE, NODES::BCO1);
    double cen[6];
    centres_of(ex, cen);
    double rad[8];
    for (int s = 0; s < 2; s++) {
        const double* c = cen + 3 * s;
        const double* o = cen + 3 * (1 - s);
        const double towards = (o[0] > c[0]) ? 1.0 : -1.0;
        const double r_max = 0.5 * std::fabs(o[0] - c[0]);
        rad[4 * s + 0] = radius_along(ex, c, towards, 0, 0, r_max);
        rad[4 * s + 1] = radius_along(ex, c, 0, 1, 0, 2 * r_max);
        rad[4 * s + 2] = radius_along(ex, c, 0, 0, 1, 2 * r_max);
        rad[4 * s + 3] = radius_along(ex, c, -towards, 0, 0, 2 * r_max);
    }
    const double comy = std::isnan(cfg(BIN_PARAMS::COMY)) ? 0.0 : cfg(BIN_PARAMS::COMY);
    const double scal[NSCAL] = {cfg(BIN_PARAMS::DIST), cfg(BIN_PARAMS::GOMEGA), cfg(BIN_PARAMS::COM), comy,
                             cfg(BCO_PARAMS::MADM, NODES::BCO1), cfg(BCO_PARAMS::MADM, NODES::BCO2),
                             cfg(BCO_PARAMS::MB, NODES::BCO1), cfg(BCO_PARAMS::MB, NODES::BCO2),
                             cfg(BCO_PARAMS::CHI, NODES::BCO1), cfg(BCO_PARAMS::CHI, NODES::BCO2), adm_mass(ex),
                             t_beta_of(eos_type, eos_file), cen[0], cen[1], cen[2], cen[3], cen[4], cen[5],
                             rad[0], rad[1], rad[2], rad[3], rad[4], rad[5], rad[6], rad[7], FUKA_VERSION_CODE};

    FILE* f = fopen(values.c_str(), "wb");
    if (!f) die(values + ": cannot write");
    put(f, "NRFVAL02", 8);
    put(f, &n, 8);
    put(f, &km_per_unit, 8);
    const double units[3] = {fuka_cm, 1.0 / TIMEGF, INVRHOGF};
    put(f, units, sizeof units);
    put(f, scal, sizeof scal);
    put_string(f, eos_type);
    put_string(f, eos_file);
    put_string(f, info);
    // x, y, z as read (km), then the evaluated arrays, chunk by chunk
    for (int a = 0; a < 3; a++) {
        std::vector<double> col(n);
        for (uint64_t i = 0; i < n; i++) col[i] = xyz[3 * i + a];
        put(f, col.data(), 8 * n);
    }
    std::vector<FILE*> parts(jobs, nullptr);
    for (int c = 0; c < jobs; c++) {
        std::string part = values + ".part" + std::to_string(c);
        parts[c] = fopen(part.c_str(), "rb");
        if (!parts[c]) die(part + ": missing");
    }
    std::vector<double> buf;
    for (int k = 0; k < NVAL; k++) {
        for (int c = 0; c < jobs; c++) {
            size_t m = size_t(hi[c] - lo[c]);
            buf.resize(m);
            get(parts[c], buf.data(), 8 * m);
            put(f, buf.data(), 8 * m);
        }
    }
    fclose(f);
    for (int c = 0; c < jobs; c++) {
        fclose(parts[c]);
        remove((values + ".part" + std::to_string(c)).c_str());
    }
    static_assert(NARR == 3 + NVAL, "the arrays of the format");
    fprintf(stderr, "fuka-export: wrote %s\n", values.c_str());
    return 0;
}
