#!/usr/bin/env python3
"""The Einstein Toolkit's input for one run of PLAN.md: inputs.py CASE RHO > run.par   (CASE: a key of CASES)
The noise takes three inputs (section 14): inputs.py CASE RHO start   the Noise module adds the noise, and after the periodic edge is filled the
fields are written to the folder CASE_RHO_start; inputs.py CASE RHO read   reads them and takes no step; inputs.py CASE RHO   the run from them."""
import sys

NOISY = [q + c for q in "gk" for c in ("xx", "xy", "xz", "yy", "yz", "zz")] + ["alp"]
GROUPS = "ADMBase::metric ADMBase::curv ADMBase::lapse"      # whole names: a pattern such as ADMBase::g.. is refused, and the module goes on

# case: (formulation, start data, amplitude, slicing, dissipation, damping, Courant factor, end, output every so many crossing times)
CASES = {
    "noise":       ("ML_CCZ4", "Minkowski",                    None, "harmonic", 0.0,  0.0, 0.5,  1000.0, 1.0),
    "noise_short": ("ML_CCZ4", "Minkowski",                    None, "harmonic", 0.0,  0.0, 0.1,  10.0,   0.1),
    "strong":      ("ML_CCZ4", "Minkowski/gauge wave",         0.1,  "harmonic", 1.0,  1.0, 0.25, 1000.0, 1.0),
    "shifted":     ("ML_CCZ4", "Minkowski/shifted gauge wave", 0.1,  "harmonic shift", 1.0, 1.0, 0.25, 1000.0, 1.0),
    "weak_punct":  ("ML_BSSN", "Minkowski/gauge wave",         0.01, "puncture", 0.02, 0.0, 0.25, 1000.0, 1.0),
    "shift_punct": ("ML_BSSN", "Minkowski/shifted gauge wave", 0.1,  "puncture", 0.02, 0.0, 0.25, 200.0,  0.25),
    "diagonal":    ("ML_CCZ4", "Minkowski/gauge wave",         0.1,  "harmonic", 1.0,  1.0, 0.25, 100.0,  1.0),
}
case, rho = sys.argv[1], int(sys.argv[2])
part = sys.argv[3] if len(sys.argv) > 3 else "run"
ml, data, a, gauge, diss, damp, courant, end, every = CASES[case]
n = 50 * rho
dx = 1.0 / n
steps = round(every * n / courant)
wide = 1.0 if case == "diagonal" else 5 * dx
noise = case.startswith("noise")
end_line = f'Cactus::terminate = "time"\nCactus::cctk_final_time = {end}' if part == "run" else 'Cactus::terminate = "iteration"\nCactus::cctk_itlast = 0'
print(f'''ActiveThorns = "ADMBase ADMCoupling ADMMacros AEILocalInterp Boundary CartGrid3D CoordBase CoordGauge Constants Exact Fortran GenericFD InitBase
IOUtil LocalInterp LocalReduce LoopControl ML_ADMConstraints {ml} {ml}_Helper MoL NewRad SpaceMask SphericalSurface StaticConformal SymBase
Time TmunuBase Carpet CarpetInterp CarpetIOBasic CarpetIOScalar CarpetIOASCII CarpetIOHDF5 CarpetLib CarpetReduce CarpetRegrid2 CarpetSlab PeriodicCarpet Slab Vectors{" Noise" if noise and part == "start" else ""}"
{end_line}
CoordBase::domainsize = "minmax"
CoordBase::xmin = -0.5
CoordBase::xmax = 0.5
CoordBase::ymin = 0
CoordBase::ymax = {wide!r}
CoordBase::zmin = 0
CoordBase::zmax = {5 * dx!r}''')
for d in "xyz":      # the lower face carries a point, the upper one is its image
    print(f"CoordBase::d{d} = {dx!r}\nCoordBase::boundary_size_{d}_lower = 3\nCoordBase::boundary_size_{d}_upper = 3\nCoordBase::boundary_shiftout_{d}_lower = 0\nCoordBase::boundary_shiftout_{d}_upper = 1")
print(f'''CartGrid3D::type = "coordbase"
PeriodicCarpet::periodic = "yes"
Carpet::domain_from_coordbase = yes
Carpet::max_refinement_levels = 1
driver::ghost_size = 3
Carpet::use_buffer_zones = yes
Carpet::init_fill_timelevels = "yes"
Carpet::poison_new_timelevels = yes
InitBase::initial_data_setup_method = "init_some_levels"
MoL::ODE_Method = "RK4"
MoL::MoL_Intermediate_Steps = 4
MoL::MoL_Num_Scratch_Levels = 1
Time::dtfac = {courant}
ADMBase::metric_type = "physical"
ADMBase::metric_timelevels = 1
ADMBase::lapse_timelevels = 1
ADMBase::shift_timelevels = 1
ADMBase::initial_shift = "{"exact" if "shifted" in data else "zero"}"
ADMBase::initial_dtlapse = "{"exact" if gauge == "harmonic shift" else "zero"}"
ADMBase::initial_dtshift = "{"exact" if gauge == "harmonic shift" else "zero"}"''')
if noise and part != "start":      # the other fields come from the files; what is read replaces the module's flat space
    print(f'''IO::filereader_ID_dir = "{case}_{rho}_start"
IO::filereader_ID_files = "{" ".join(NOISY)}"
IO::filereader_ID_vars = "{GROUPS}"''')
else:
    print(f'''Exact::exact_model = "{data}"
ADMBase::initial_data = "exact"
ADMBase::initial_lapse = "exact"''')
if noise and ml == "ML_CCZ4":      # its default, 3, is one more than Carpet's clock holds (prolongation_order_time + 1 = 2), and the reader of files then stops
    print("ML_CCZ4::timelevels = 2")
if a is not None:    # its wave is 1 - a sin, ours 1 + a sin
    print(f'''Exact::Minkowski_gauge_wave__what_fn = "sin"
Exact::Minkowski_gauge_wave__amplitude = {-a}
Exact::Minkowski_gauge_wave__lambda = 1.0        # diagonally too: it is the period along x
Exact::Minkowski_gauge_wave__omega = {2 ** 0.5 if case == "diagonal" else 1.0!r}      # as its guide says for a diagonal wave
Exact::Minkowski_gauge_wave__diagonal = {"yes" if case == "diagonal" else "no"}''')
if noise and part == "start":      # in every component of the metric and the extrinsic curvature and in the lapse
    print(f'''Noise::apply_id_noise = yes
Noise::id_vars = "{GROUPS}"
Noise::amplitude = {1e-10 / rho ** 2!r}''')
for q in ("evolution_method", "lapse_evolution_method", "shift_evolution_method", "dtlapse_evolution_method", "dtshift_evolution_method"):
    print(f'ADMBase::{q} = "{ml}"')
punct = gauge == "puncture"
print(f'''{ml}::initial_boundary_condition = "extrapolate-gammas"
{ml}::rhs_boundary_condition = "scalar"
{ml}::tile_size = -1
{ml}::harmonicN = {1 if punct else 2}
{ml}::harmonicF = {2.0 if punct else 1.0}
{ml}::evolveA = 0
{ml}::evolveB = 0
{ml}::shiftFormulation = {1 if gauge == "harmonic shift" else 0}
{ml}::shiftGammaCoeff = {1.0 if punct else 0.0}
{ml}::betaDriver = {2.0 if punct else 0.0}
{ml}::advectLapse = {0 if gauge == "harmonic" else 1}
{ml}::advectShift = {0 if gauge == "harmonic" else 1}
{ml}::fdOrder = 4
{ml}::epsDiss = {diss}''')
if ml == "ML_CCZ4":
    print(f"ML_CCZ4::dampk1 = {damp}\nML_CCZ4::dampk2 = 0.0\nML_CCZ4::GammaShift = 1.0")
print(f'''IO::out_dir = $parfile
IO::out_fileinfo = "none"''')
if part == "start":
    print(f'''IOHDF5::out_every = 1
IOHDF5::out_vars = "{GROUPS}"
IOHDF5::one_file_per_group = no''')
if part == "run":
    print('''IO::checkpoint_dir = $parfile
IO::recover_dir = $parfile
IO::recover = "autoprobe"
IO::checkpoint_every_walltime_hours = 1.0
IO::checkpoint_keep = 1
IOHDF5::checkpoint = "yes"''')
print(f'''IOBasic::outInfo_every = {steps * 10}
IOBasic::outInfo_vars = "ADMBase::alp ADMBase::gxx"
IOScalar::outScalar_every = {steps}
IOScalar::outScalar_reductions = "minimum maximum{" average" if noise else ""}"
IOScalar::outScalar_vars = "ADMBase::alp ADMBase::metric ML_ADMConstraints::H{" ADMBase::curv ML_CCZ4::ML_cons_Gamma" if noise else ""}"
IOASCII::out1D_every = {steps}
IOASCII::out1D_vars = "ADMBase::gxx ADMBase::alp"
IOASCII::out1D_x = yes
IOASCII::out1D_y = no
IOASCII::out1D_z = no
IOASCII::out1D_d = no
IOASCII::out2D_every = -1
IOASCII::out3D_every = -1''')
