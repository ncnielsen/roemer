#!/usr/bin/env python3
"""The other code's input for a gauge wave in the puncture gauge: inputs.py AMPLITUDE RHO T_END > wave.par

One wavelength, 50 RHO points along x from -0.5 (as ours), 5 points across; everything periodic."""
import sys

a, rho, end = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
n = 50 * rho
dx = 1.0 / n
every = 4 * n          # one crossing time at a Courant factor of 0.25
print(f'''ActiveThorns = "ADMBase ADMCoupling ADMMacros AEILocalInterp Boundary CartGrid3D CoordBase CoordGauge Constants Exact Fortran GenericFD InitBase
IOUtil LocalInterp LocalReduce LoopControl ML_ADMConstraints ML_BSSN ML_BSSN_Helper MoL NewRad SpaceMask SphericalSurface StaticConformal SymBase
Time TmunuBase Carpet CarpetInterp CarpetIOBasic CarpetIOScalar CarpetIOASCII CarpetLib CarpetReduce CarpetRegrid2 CarpetSlab PeriodicCarpet Slab Vectors"
Cactus::terminate = "time"
Cactus::cctk_final_time = {end}
CoordBase::domainsize = "minmax"
CoordBase::xmin = -0.5
CoordBase::xmax = 0.5
CoordBase::ymin = 0
CoordBase::ymax = {5 * dx!r}
CoordBase::zmin = 0
CoordBase::zmax = {5 * dx!r}
CoordBase::dx = {dx!r}
CoordBase::dy = {dx!r}
CoordBase::dz = {dx!r}''')
for d in "xyz":      # the lower face carries a point, the upper one is its image
    print(f"CoordBase::boundary_size_{d}_lower = 3\nCoordBase::boundary_size_{d}_upper = 3\nCoordBase::boundary_shiftout_{d}_lower = 0\nCoordBase::boundary_shiftout_{d}_upper = 1")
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
Time::dtfac = 0.25
ADMBase::metric_type = "physical"
ADMBase::metric_timelevels = 1
ADMBase::lapse_timelevels = 1
ADMBase::shift_timelevels = 1
Exact::exact_model = "Minkowski/gauge wave"
Exact::Minkowski_gauge_wave__what_fn = "sin"
Exact::Minkowski_gauge_wave__amplitude = {-a}      # its wave is 1 - a sin, ours 1 + a sin
Exact::Minkowski_gauge_wave__lambda = 1.0
ADMBase::initial_data = "exact"
ADMBase::initial_lapse = "exact"
ADMBase::initial_shift = "zero"
ADMBase::initial_dtlapse = "zero"
ADMBase::initial_dtshift = "zero"
ADMBase::evolution_method = "ML_BSSN"
ADMBase::lapse_evolution_method = "ML_BSSN"
ADMBase::shift_evolution_method = "ML_BSSN"
ADMBase::dtlapse_evolution_method = "ML_BSSN"
ADMBase::dtshift_evolution_method = "ML_BSSN"
ML_BSSN::initial_boundary_condition = "extrapolate-gammas"
ML_BSSN::rhs_boundary_condition = "scalar"
ML_BSSN::tile_size = -1
ML_BSSN::harmonicN = 1
ML_BSSN::harmonicF = 2.0
ML_BSSN::evolveA = 0
ML_BSSN::evolveB = 0
ML_BSSN::shiftGammaCoeff = 1.0
ML_BSSN::betaDriver = 2.0
ML_BSSN::advectLapse = 1
ML_BSSN::advectShift = 1
ML_BSSN::fdOrder = 4
ML_BSSN::epsDiss = 0.02
IO::out_dir = $parfile
IOBasic::outInfo_every = {every}
IOBasic::outInfo_vars = "ADMBase::alp ADMBase::gxx"
IOScalar::outScalar_every = {every}
IOScalar::outScalar_reductions = "minimum maximum"
IOScalar::outScalar_vars = "ADMBase::alp ADMBase::gxx ADMBase::betax ML_ADMConstraints::H"''')
