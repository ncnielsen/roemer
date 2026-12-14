// lorene-export: evaluate a LORENE binary-neutron-star data set (Bin_NS) at the grid points of a run file.
//
//   lorene-export [-j N] RESU.d POINTS.bin VALUES.bin
//
// POINTS.bin is written by `nr-run lorene-points FILE.toml`; VALUES.bin is read by `[initial_data]
// kind = "lorene"`. The values are written as LORENE returns them (km, c, c/km, kg/m^3), together with the
// physical constants LORENE used, and the software converts them to G = c = M_sun = 1 (solver/src/lorene.rs).
//
// File formats (little-endian):
//   POINTS.bin: "NRLPTS01", f64 length unit in km (the software's), u64 n, then n × (x, y, z) in km.
//   VALUES.bin: "NRLVAL01", u64 n, 4 × f64 (G [SI], c [m/s], M_sun [kg], rho_nuc [kg/m^3] as in LORENE's
//               unites.h), 19 × f64 (gamma_poly1, kappa_poly1, gamma_poly2, kappa_poly2, omega [rad/s],
//               dist [km], dist_mass [km], mass1_b, mass2_b, mass_adm [M_sun], angu_mom [G M_sun^2/c],
//               rad1_x_comp, rad1_y, rad1_z, rad1_x_opp, rad2_x_comp, rad2_y, rad2_z, rad2_x_opp [km]),
//               eos_name1[100], eos_name2[100], u64 length + the data file's name, then 24 arrays of n f64:
//               x, y, z [km], N, beta^x, beta^y, beta^z [c; LORENE's sign: minus the usual shift],
//               g_xx, g_xy, g_xz, g_yy, g_yz, g_zz, K_xx, K_xy, K_xz, K_yy, K_yz, K_zz [c/km],
//               nbar [kg/m^3], ener_spec [c^2], U^x, U^y, U^z [c].
//
// With -j N the points are split among N processes (each reads the data set itself); LORENE is not used
// from several threads.
//
// This program links LORENE (GPL); the software itself does not depend on it. See the guide's chapter on
// importing LORENE data for the build steps.

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <string>
#include <vector>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include "bin_ns.h"
#include "unites.h"

static void die(const std::string& m) {
    fprintf(stderr, "lorene-export: %s\n", m.c_str());
    exit(1);
}

static void put(FILE* f, const void* p, size_t bytes) {
    if (fwrite(p, 1, bytes, f) != bytes) die("write failed");
}

static void get(FILE* f, void* p, size_t bytes) {
    if (fread(p, 1, bytes, f) != bytes) die("read failed (truncated file?)");
}

// The 24 arrays of a Bin_NS in the order of VALUES.bin.
static std::vector<const double*> arrays(const Bin_NS& b) {
    return {b.xx, b.yy, b.zz, b.nnn, b.beta_x, b.beta_y, b.beta_z, b.g_xx, b.g_xy, b.g_xz, b.g_yy, b.g_yz, b.g_zz,
            b.k_xx, b.k_xy, b.k_xz, b.k_yy, b.k_yz, b.k_zz, b.nbar, b.ener_spec, b.u_euler_x, b.u_euler_y, b.u_euler_z};
}

static const int NARR = 24;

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
    if (args.size() != 3 || jobs < 1) {
        fprintf(stderr, "usage: lorene-export [-j N] RESU.d POINTS.bin VALUES.bin\n");
        return 2;
    }
    const std::string data = args[0], points = args[1], values = args[2];

    FILE* fp = fopen(points.c_str(), "rb");
    if (!fp) die(points + ": cannot open");
    char magic[8];
    get(fp, magic, 8);
    if (memcmp(magic, "NRLPTS01", 8) != 0) die(points + ": not a points file of nr-run lorene-points");
    double km_per_unit;
    uint64_t n;
    get(fp, &km_per_unit, 8);
    get(fp, &n, 8);
    std::vector<double> xyz(3 * n);
    get(fp, xyz.data(), 8 * 3 * n);
    fclose(fp);
    std::vector<double> xs(n), ys(n), zs(n);
    for (uint64_t i = 0; i < n; i++) {
        xs[i] = xyz[3 * i];
        ys[i] = xyz[3 * i + 1];
        zs[i] = xyz[3 * i + 2];
    }
    fprintf(stderr, "lorene-export: %llu points (length unit %.9f km), %d process(es)\n", (unsigned long long)n, km_per_unit, jobs);

    // the chunks: process c evaluates [lo, hi) and writes its 24 arrays to VALUES.bin.partC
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
            int m = int(hi[c] - lo[c]);
            Bin_NS b(m, &xs[lo[c]], &ys[lo[c]], &zs[lo[c]], data.c_str());
            std::string part = values + ".part" + std::to_string(c);
            FILE* f = fopen(part.c_str(), "wb");
            if (!f) die(part + ": cannot write");
            for (const double* a : arrays(b)) put(f, a, 8 * size_t(m));
            fclose(f);
            _exit(0);
        }
        kids.push_back(pid);
    }
    int m0 = int(hi[0] - lo[0]);
    Bin_NS b(m0, &xs[0], &ys[0], &zs[0], data.c_str());
    for (pid_t pid : kids) {
        int status = 0;
        waitpid(pid, &status, 0);
        if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) die("a worker process failed");
    }

    // assemble
    FILE* f = fopen(values.c_str(), "wb");
    if (!f) die(values + ": cannot write");
    put(f, "NRLVAL01", 8);
    put(f, &n, 8);
    using namespace Unites;
    const double consts[4] = {g_si, c_si, msol_si, rhonuc_si};
    put(f, consts, sizeof consts);
    const double scal[19] = {b.gamma_poly1, b.kappa_poly1, b.gamma_poly2, b.kappa_poly2, b.omega, b.dist, b.dist_mass,
                             b.mass1_b, b.mass2_b, b.mass_adm, b.angu_mom, b.rad1_x_comp, b.rad1_y, b.rad1_z, b.rad1_x_opp,
                             b.rad2_x_comp, b.rad2_y, b.rad2_z, b.rad2_x_opp};
    put(f, scal, sizeof scal);
    put(f, b.eos_name1, 100);
    put(f, b.eos_name2, 100);
    uint64_t len = data.size();
    put(f, &len, 8);
    put(f, data.data(), len);
    std::vector<FILE*> parts(jobs, nullptr);
    for (int c = 1; c < jobs; c++) {
        std::string part = values + ".part" + std::to_string(c);
        parts[c] = fopen(part.c_str(), "rb");
        if (!parts[c]) die(part + ": missing");
    }
    std::vector<const double*> a0 = arrays(b);
    std::vector<double> buf;
    for (int k = 0; k < NARR; k++) {
        put(f, a0[k], 8 * size_t(m0));
        for (int c = 1; c < jobs; c++) {
            size_t m = size_t(hi[c] - lo[c]);
            buf.resize(m);
            get(parts[c], buf.data(), 8 * m);
            put(f, buf.data(), 8 * m);
        }
    }
    fclose(f);
    for (int c = 1; c < jobs; c++) {
        fclose(parts[c]);
        remove((values + ".part" + std::to_string(c)).c_str());
    }
    fprintf(stderr, "lorene-export: wrote %s\n", values.c_str());
    return 0;
}
