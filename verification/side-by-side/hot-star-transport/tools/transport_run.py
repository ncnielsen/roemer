#!/usr/bin/env python3
"""Transport M of ../PLAN.md, section 3: transport_run.py STAR_FILE FOLDER ZONES T_END_MS EOS_TABLE OPACITY_TABLE. Writes the star as a start profile of GR1D and the settings of a run with the matter held still."""
import sys, os
import numpy as np
star, out, zones, tend, eos, opac = sys.argv[1:7]; L = 147662.5; os.makedirs(out + "/out", exist_ok=True)
s = np.loadtxt(star, skiprows=1); add = np.repeat(s[-1:], 2, 0); add[:, 2] = (10, 26); s = np.vstack([s, add])
with open(out + "/star.short", "w") as f:
    f.write(f"{len(s)}\n"); m = np.cumsum(4 * np.pi * (s[:, 2] * L) ** 2 * s[:, 3] * np.gradient(s[:, 2]) * L)
    for i, q in enumerate(s): f.write(f"{i + 1} {m[i]:.12e} {q[2] * L:.12e} {q[4] * 1.602176634e-6 / 1.380662e-16:.12e} {q[3]:.12e} 0.0 {max(q[5], 0.0351):.8f} 0.0\n")
P = dict(jobname='"hot star"', GR=1, outdir='"out"', initial_data='"Collapse"', profile_name='"star.short"', WHW02profile=0, profile_type=1, gravity_active=1, ntmax=100000000, tend=f"{float(tend) / 1e3}d0",
         geometry=2, gridtype='"unigrid"', grid_custom_rad1="20.0d5", grid_custom_dx1="3.0d4", rmax_from_profile=0, grid_rmax=f"{24 * L}d0", radial_zones=zones, ghosts1=4,
         do_hydro=0, iorder_hydro=2, cffac="0.5d0", reconstruction_method='"tvd"', ppm_origin_TVD=5, tvd_limiter='"MC"', flux_type='"HLLE"', eoskey=3, eos_table_name=f'"{eos}"',
         hybridgamma_th="1.3d0", hybridgamma1="1.31d0", hybridgamma2="2.4d0", ntinfo=1000, dynamic_output_control=1, vs_mass=0, small_output=0, dtout="1.0d-4", dtout_scalar="5.0d-6", ntout=-1, ntout_scalar=-1,
         ntout_restart=-1, dtout_restart="10.0d0", do_restart=0, restart_file_name='""', force_restart_dump=0, force_restart_output=0, do_M1=1, v_order=-1, evolution_radii=f"{23.8 * L}d0", extraction_radii=f"{22 * L}d0",
         number_species=3, number_groups=18, opacity_table=f'"{opac}"', number_eas=3, M1closure="'ME'", testcase=0, include_epannihil_kernels=0, include_nes_kernels=0, nes_evolution_type=0, energycoupling_evolution_type=0,
         M1_control=1, M1_phase1phase2_density="1.0d12", M1_phase2phase3_pbtime="0.02d0", **{f"M1_phase{i}_{k}": v for i in (1, 2, 3) for k, v in (("reconstruction", "'tvd'"), ("cffac", "0.5d0"), ("ns", 3), ("ies_way", 0), ("encpl_way", 0))}, do_M1_extra_heating=0, M1_heat_fac="1.0d0", fake_neutrinos=0, atmo_rho_rel_min="0.0d0", atmo_rho_abs_min="1.5d3", atmo_fac="0.1d0", do_rotation=0, do_turbulence=0)
open(out + "/parameters", "w").write("".join(f"{k} = {v}\n" for k, v in P.items()))
