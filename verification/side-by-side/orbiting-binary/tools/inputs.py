"""The other code's input files for ../PLAN.md: inputs.py FOLDER [END] writes FOLDER/<run>/t.inp for `coarse` and `medium`."""
import os, sys

RUNS = {"coarse": 64, "medium": 96}      # points a side on every level; blocks of 16
HALF, LEVELS = 160.0, 8                  # half the cube; levels with the coarsest
RADII = (50, 60, 70)


def text(n, end):
    side = "".join(f"nx{a} = {n}\nx{a}min = -{HALF}\nx{a}max = {HALF}\nix{a}_bc = gr_sommerfeld\nox{a}_bc = gr_sommerfeld\n" for a in (1, 2))
    radii = "".join(f"radius_{i} = {r}\n" for i, r in enumerate(RADII))
    return f"""<job>
problem_id = r1
<problem>
par_b = 3.257
par_m_plus = 0.483
par_m_minus = 0.483
target_M_plus = 0.505
target_M_minus = 0.505
par_P_plus1 = 0.0
par_P_plus2 = 0.133
par_P_plus3 = 0.0
par_P_minus1 = 0.0
par_P_minus2 = -0.133
par_P_minus3 = 0.0
give_bare_mass = true
npoints_A = 30
npoints_B = 30
npoints_phi = 16
initial_lapse_psi_exponent = -2.0
<z4c>
npunct = 2
bh_0_x = 3.257
bh_1_x = -3.257
lapse_harmonicf = 1.0
lapse_harmonic = 0.0
lapse_oplog = 2.0
lapse_advect = 1.0
shift_eta = 2.0
shift_Gamma = 0.75
shift_advect = 1.0
diss = 0.1
chi_div_floor = 1.0e-6
damp_kappa1 = 0.02
damp_kappa2 = 0.0
communicate_aux_adm = true
<z4c_amr>
method = Linf_box_in_box
<psi4_extraction>
num_radii = {len(RADII)}
{radii}lmax = 4
nlev = 20
<ahf>
num_horizons = 1
initial_radius_0 = 1.0
start_time_0 = 170.0
stop_time_0 = 1000.0
<task_triggers>
dt_Z4c_Weyl = 0.5
dt_Z4c_tracker_punctures = 0.5
dt_Z4c_AHF = 5.0
<time>
cfl_number = 0.5
tlim = {end}
integrator = rk4
ncycle_out = 16
<mesh>
bitant = true
refinement = adaptive
numlevel = {LEVELS}
derefine_count = 1
num_threads = 16
{side}nx3 = {n // 2}
x3min = 0.0
x3max = {HALF}
ix3_bc = reflecting
ox3_bc = gr_sommerfeld
<meshblock>
nx1 = 16
nx2 = 16
nx3 = 16
<output1>
file_type = hst
dt = 0.5
data_format = %.16e
<output2>
file_type = hdf5
variable = geom.z4c
x3_slice = 0.001
dt = 2.5
<output3>
file_type = rst
dt = 40.0
"""


if __name__ == "__main__":
    folder, end = sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 275.0
    for run, n in RUNS.items():
        d = os.path.join(folder, run); os.makedirs(d, exist_ok=True)
        open(os.path.join(d, "t.inp"), "w").write(text(n, end))
