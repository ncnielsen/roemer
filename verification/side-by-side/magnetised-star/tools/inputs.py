"""AsterX's parameter files for ../PLAN.md: inputs.py FOLDER [NAME=VALUE ...] writes FOLDER/<run>.par.
Until they are known the values stay as @NAME@: TABLE (the table of the equation of state), YE (its electron fraction along the cold slice, text),
STAR135, STAR1755 (FUKA's stars), PC135, PC1755 (their central pressure), AB135, AB1755 (amplitude, from the trial of section 5)."""
import os, sys

# run: star, finest spacing, spacetime evolved?, half-widths of the levels (coarsest first), spacing of the coarsest
RUNS = {
    "fixed_025": ("1755", 0.25, False, [7.5], 0.25),        # Roemer's boxes 8.5 and 8.4 are active to 7.5 and 7.6
    "fixed_020": ("1755", 0.20, False, [7.6], 0.20),
    "live_025": ("135", 0.25, True, [1024, 512, 256, 128, 64, 32, 12, 8.5], 32.0),
    "live_015": ("135", 0.15, True, [1228.8, 614.4, 307.2, 153.6, 76.8, 38.4, 19.2, 12, 8.7], 38.4),
}
END, EVERY = 562.0, {False: 2.0, True: 8.0}                 # as ours: every 2 (fixed) and 8 (live)


def text(star, h, live, half, root, v):
    g = lambda k: v.get(k, f"@{k}@")
    n, steps = round(2 * half[0] / root), round(EVERY[live] / (0.25 * h)); axes = "xyz"
    assert abs(n * root - 2 * half[0]) < 1e-9 and n % 4 == 0
    grid = "".join(f"CarpetX::{a}min = -{half[0]}\nCarpetX::{a}max = {half[0]}\nCarpetX::ncells_{a} = {n}\nCarpetX::blocking_factor_{a} = 4\n"
                   f"CarpetX::boundary_{a} = \"neumann\"\nCarpetX::boundary_upper_{a} = \"neumann\"\n" for a in axes)
    thorns = "ADMBaseX AsterAnalysis AsterMasks AsterSeeds AsterX " + ("BoxInBox " if live else "") + "CarpetX HydroBaseX ID_TabEOS_HydroQuantities IOUtil KadathImporterX KadathThorn ODESolvers TimerReport TmunuBaseX" + (" Z4c" if live else "")
    space = f"""BoxInBox::num_regions = 1
BoxInBox::shape_1 = "cube"
BoxInBox::num_levels_1 = {len(half)}
BoxInBox::radius_1 = [ {", ".join(["-1.0"] + [str(float(x)) for x in half[1:]])} ]
CarpetX::regrid_every = 1000000
CarpetX::regrid_error_threshold = 0.9
AsterX::local_estimate_error = "no"
AsterX::update_tmunu = "yes"
Z4c::kappa1 = 0.02
Z4c::kappa2 = 0.0
Z4c::eta = 0.2
Z4c::epsdiss = 0.5
Z4c::boundary_conditions = "NewRadX"
""" if live else "AsterX::update_tmunu = \"no\"\n"
    return f"""ActiveThorns = "{thorns}"
Cactus::presync_mode = "mixed-error"
Cactus::terminate = "time"
Cactus::cctk_final_time = {END}
{grid}CarpetX::max_num_levels = {len(half)}
CarpetX::prolongation_type = "ddf"
CarpetX::ghost_size = 3
CarpetX::dtfac = 0.25
ODESolvers::method = "SSPRK3"
{space}ADMBaseX::initial_data = "Kadath"
ADMBaseX::initial_lapse = "Kadath"
ADMBaseX::initial_shift = "zero"
ADMBaseX::initial_dtlapse = "zero"
ADMBaseX::initial_dtshift = "zero"
HydroBaseX::initial_hydro = "Kadath"
KadathImporterX::type = "NS"
KadathImporterX::filename = "{g("STAR" + star)}"
EOSX::evolution_eos = "Tabulated3d"
EOSX::EOSTable_filename = "{g("TABLE")}"
ID_TabEOS_HydroQuantities::Y_e_filename = "{g("YE")}"
AsterSeeds::test_type = "3DTest"
AsterSeeds::test_case = "magTOV"
AsterSeeds::Afield_config = "internal dipole"
AsterSeeds::Ab = {g("AB" + star)}
AsterSeeds::press_cut = 0.4
AsterSeeds::press_max = {g("PC" + star)}
AsterSeeds::Avec_kappa = 2.0
AsterX::flux_type = "HLLE"
AsterX::vector_potential_gauge = "generalized Lorentz"
AsterX::lorenz_damp_fac = {1.5 / (0.25 * root) if live else 0.1875:g}
AsterX::local_spatial_order = 4
ReconX::reconstruction_method = "ppm"
ReconX::ppm_shock_detection = "no"
ReconX::ppm_zone_flattening = "yes"
Con2PrimFactory::c2p_prime = "Palenzuela"
Con2PrimFactory::c2p_second = "Palenzuela"
Con2PrimFactory::c2p_tol = 1e-10
Con2PrimFactory::max_iter = 100
Con2PrimFactory::rho_abs_min = 9.99e-14
Con2PrimFactory::t_atmo = 0.01
Con2PrimFactory::r_atmo = 50.11
Con2PrimFactory::n_rho_atmo = 6.0
Con2PrimFactory::Ye_lenient = "yes"
Con2PrimFactory::B_lim = 1e8
Con2PrimFactory::vw_lim = 1e8
IO::out_dir = $parfile
IO::out_every = {steps}
CarpetX::out_norm_vars = "HydroBaseX::rho HydroBaseX::Bvec AsterAnalysis::mhd_analysis AsterX::con2prim_flag"
CarpetX::out_openpmd_vars = "HydroBaseX::rho HydroBaseX::vel HydroBaseX::Bvec ADMBaseX::lapse ADMBaseX::metric AsterX::con2prim_flag"
CarpetX::openpmd_format = "HDF5"
IO::checkpoint_dir = "checkpoint_$parfile"
IO::recover_dir = "checkpoint_$parfile"
IO::checkpoint_every_walltime_hours = 1.0
IO::checkpoint_on_terminate = yes
IO::recover = "autoprobe"
CarpetX::checkpoint_method = "openpmd"
CarpetX::recover_method = "openpmd"
"""


if __name__ == "__main__":
    os.makedirs(sys.argv[1], exist_ok=True); v = dict(a.split("=", 1) for a in sys.argv[2:])
    for run, a in RUNS.items(): open(os.path.join(sys.argv[1], run + ".par"), "w").write(text(*a, v))
