"""Parameter files of the plan's runs in the Einstein Toolkit: make_runs.py FOLDER   (from ../../trumpet/tools/trial.par; ../PLAN.md, sections 3 and 4)
write_24.par, write_16.par write the grid with flat space (fill.py puts the start fields into it); E1.par, E2.par are the runs; trial.par is E1 for four of the finest steps. After E1 broke (section 10): D1.par is E1 to t = 12.3 with outputs every 0.384; B1.par is the same hole with the Toolkit's usual equations, ML_BSSN; after B1 broke at a lapse of zero: B2.par is B1 with a least lapse of 1e-4; C1.par is E1 to t = 101.4 with the same limit. Section 12: write_24z.par, write_16z.par, S.par (B2 to t = 21.5) and E2.par (B2's settings at 0.016) have the mirror symmetry about z = 0; E2_full.par has not. Section 14: T3.par is C1 with kappa_3 = 1 and the mirror symmetry."""
import os, re, sys

here = os.path.dirname(os.path.abspath(__file__)); base = open(os.path.join(here, "../../trumpet/tools/trial.par")).read(); LEVELS = 9


def put(s, key, value):
    s, n = re.subn(rf"(?m)^{re.escape(key)}\s*=.*$", lambda m: f"{key} = {value}", s)
    return s if n else s + f"{key} = {value}\n"


def make(h0, half, points, end=None, code="ML_CCZ4", dense=False):
    s = base.replace("ML_BSSN", code)
    s = re.sub(r"(?m)^(IOHDF5|IOASCII|IOBasic|IO)::.*\n|^CarpetRegrid2::(num_levels_1|radius_1).*\n", "", s)
    for a in "xyz":
        s = put(put(put(s, f"CoordBase::{a}min", -half * h0), f"CoordBase::{a}max", half * h0), f"CoordBase::d{a}", h0)
    s = put(put(s, "Carpet::max_refinement_levels", LEVELS), "Carpet::prolongation_order_space", 5) + f"CarpetRegrid2::num_levels_1 = {LEVELS}\n"
    for l in range(1, LEVELS): s += f"CarpetRegrid2::radius_1[{l}] = {points * h0 / 2**l:.12g}\n"
    for k, v in (*((("dampk1", 0.02), ("dampk2", 0.0)) if code == "ML_CCZ4" else ()), ("epsDiss", 0.1), ("evolveA", 0), ("evolveB", 0), ("harmonicN", 1), ("harmonicF", 2.0), ("shiftGammaCoeff", 0.75), ("betaDriver", 1.33333333333333)): s = put(s, f"{code}::{k}", v)
    fine = 2 ** (LEVELS - 1); every = round(3.072 / (h0 / 4) * fine)
    s += "IO::out_dir = $parfile\nIOHDF5::one_file_per_group = no\n"
    if end is None:
        return put(s, "Cactus::cctk_itlast", 0) + 'IOHDF5::out_every = 1\nIOHDF5::out_vars = "ADMBase::metric ADMBase::curv ADMBase::lapse ADMBase::shift"\n'
    s = s.replace('ActiveThorns = "', 'ActiveThorns = "AHFinderDirect ', 1)
    s = put(s, "Cactus::cctk_itlast", round(399.36 / 3.072) * every if end == 0 else end)
    s += f'''IO::filereader_ID_dir = "."
IO::filereader_ID_files = "given_{round(h0 / 256 * 1000)}"
IO::filereader_ID_vars = "ADMBase::metric ADMBase::curv ADMBase::lapse ADMBase::shift"
IO::checkpoint_dir = $parfile
IO::recover_dir = $parfile
IO::recover = "autoprobe"
IO::checkpoint_ID = no
IO::checkpoint_every_walltime_hours = 6
IO::checkpoint_keep = 1
IOHDF5::checkpoint = yes
IOHDF5::out_every = {every}
IOHDF5::out_vars = "ML_ADMConstraints::H ADMBase::metric{{refinement_levels={{5 7}}}} ADMBase::curv{{refinement_levels={{5 7}}}} ADMBase::lapse{{refinement_levels={{5 7}}}}"
IOASCII::out1D_every = {every}
IOASCII::out1D_vars = "ADMBase::metric ADMBase::lapse ADMBase::shift"
IOASCII::out1D_y = no
IOASCII::out1D_d = no
IOASCII::out1D_xline_y = 0
IOASCII::out1D_xline_z = 0
IOASCII::out1D_zline_x = 0
IOASCII::out1D_zline_y = 0
IOASCII::out0D_every = {every}
IOASCII::out0D_vars = "SphericalSurface::sf_info"
IOBasic::outInfo_every = {fine if end == 0 else 1}
IOBasic::outInfo_vars = "Carpet::physical_time_per_hour ADMBase::alp"
AHFinderDirect::N_horizons = 1
AHFinderDirect::find_every = {every}
AHFinderDirect::origin_x[1] = 0.0
AHFinderDirect::initial_guess__coord_sphere__radius[1] = 0.55
AHFinderDirect::geometry_interpolator_name = "Lagrange polynomial interpolation"
AHFinderDirect::geometry_interpolator_pars = "order=4"
AHFinderDirect::surface_interpolator_name = "Lagrange polynomial interpolation"
AHFinderDirect::surface_interpolator_pars = "order=4"
AHFinderDirect::output_h_every = 1
AHFinderDirect::h_base_file_name = "h"
AHFinderDirect::reset_horizon_after_not_finding[1] = "no"
AHFinderDirect::which_surface_to_store_info[1] = 0
SphericalSurface::nsurfaces = 1
SphericalSurface::maxntheta = 39
SphericalSurface::maxnphi = 76
SphericalSurface::ntheta[0] = 39
SphericalSurface::nphi[0] = 76
SphericalSurface::nghoststheta[0] = 2
SphericalSurface::nghostsphi[0] = 2
'''
    if dense:
        s = re.sub(r"(?m)^(IOHDF5::out|IOASCII::out[01]D|AHFinderDirect::find)_every = .*$", lambda m: f"{m[1]}_every = 64", s); s = put(put(s, "IOBasic::outInfo_every", 16), "IOHDF5::checkpoint", "no").replace("levels={5 7}", "levels={6 7 8}")
    elif code == "ML_BSSN":
        s = put(put(s, "IO::checkpoint_every_walltime_hours", 2), "IO::checkpoint_keep", 2)
    return s


def mirror(s):
    """the upper half, z >= 0, with the plane z = 0 on the points"""
    s = put(s.replace('ActiveThorns = "', 'ActiveThorns = "ReflectionSymmetry ', 1), "CoordBase::zmin", 0)
    return s + "ReflectionSymmetry::reflection_z = yes\nReflectionSymmetry::avoid_origin_z = no\n" + ("SphericalSurface::symmetric_z[0] = yes\n" if "AHFinderDirect" in s else "")


def half(s, given): return re.sub(r'(?m)^(IO::filereader_ID_files = ).*$', rf'\1"{given}"', mirror(s))


if __name__ == "__main__":
    for n, t in {"write_24": make(6.144, 32, 29), "write_16": make(4.096, 48, 45), "E1": make(6.144, 32, 29, 0), "trial": make(6.144, 32, 29, 4), "D1": make(6.144, 32, 29, 2048, dense=True), "B1": make(6.144, 32, 29, 0, code="ML_BSSN"), "trialB": make(6.144, 32, 29, 4, code="ML_BSSN"), "B2": put(make(6.144, 32, 29, 0, code="ML_BSSN"), "ML_BSSN::minimumLapse", "1e-4"), "C1": put(put(make(6.144, 32, 29, 16896), "ML_CCZ4::minimumLapse", "1e-4"), "IOBasic::outInfo_every", 256),
                 "T3": half(put(put(put(make(6.144, 32, 29, 16896), "ML_CCZ4::minimumLapse", "1e-4"), "IOBasic::outInfo_every", 256), "ML_CCZ4::GammaShift", 1), "given_24z"),
                 "write_24z": mirror(make(6.144, 32, 29)), "write_16z": mirror(make(4.096, 48, 45)), "S": half(put(make(6.144, 32, 29, 7 * 512, code="ML_BSSN"), "ML_BSSN::minimumLapse", "1e-4"), "given_24z").replace("outInfo_every = 1\n", "outInfo_every = 256\n"),
                 "E2": half(put(make(4.096, 48, 45, 0, code="ML_BSSN"), "ML_BSSN::minimumLapse", "1e-4"), "given_16z"), "E2_full": put(make(4.096, 48, 45, 0, code="ML_BSSN"), "ML_BSSN::minimumLapse", "1e-4")}.items():
        open(os.path.join(sys.argv[1], n + ".par"), "w").write(t)
