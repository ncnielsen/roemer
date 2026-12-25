"""The other code's input files for ../PLAN.md: inputs.py FOLDER [END] writes FOLDER/<run>/t.inp for `coarse` and `medium`."""
import os, sys

# run: (coarsest spacing, coarsest points a side, points a side of a block)
RUNS = {"coarse": (2.4, 80, 10), "medium": (2.0, 96, 12)}
RADII = (25, 30, 35, 40, 45)
# fixed boxes, level: half-lengths along the line of the collision (x) and across it
BOXES = {1: (48, 48), 2: (24, 24), 3: (12, 6), 4: (9, 3), 5: (7.5, 1.5)}


def text(h, n, block, end):
    half = h * n / 2
    side = "".join(f"nx{a} = {n}\nx{a}min = -{half}\nx{a}max = {half}\nix{a}_bc = gr_sommerfeld\nox{a}_bc = gr_sommerfeld\n" for a in (1, 2))
    eps = 1e-3  # a box that ends on a block's face does not take in the next block
    boxes = "".join(
        f"<refinement{l}>\nlevel = {l}\nx1min = -{a - eps}\nx1max = {a - eps}\nx2min = -{b - eps}\nx2max = {b - eps}\nx3min = 0.0\nx3max = {b - eps}\n" for l, (a, b) in BOXES.items()
    )
    radii = "".join(f"radius_{i} = {r}\n" for i, r in enumerate(RADII))
    return f"""<job>
problem_id = ho
<problem>
par_b = 6.37
par_m_plus = 0.5
par_m_minus = 0.5
target_M_plus = 0.5
target_M_minus = 0.5
par_P_plus1 = 0.0
par_P_plus2 = 0.0
par_P_plus3 = 0.0
par_P_minus1 = 0.0
par_P_minus2 = 0.0
par_P_minus3 = 0.0
give_bare_mass = true
npoints_A = 30
npoints_B = 30
npoints_phi = 16
initial_lapse_psi_exponent = -2.0
<z4c>
npunct = 2
bh_0_x = 6.37
bh_1_x = -6.37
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
<psi4_extraction>
num_radii = {len(RADII)}
{radii}lmax = 4
nlev = 20
<ahf>
num_horizons = 1
initial_radius_0 = 1.0
start_time_0 = 60.0
stop_time_0 = 1000.0
<task_triggers>
dt_Z4c_Weyl = {h / 4}
dt_Z4c_tracker_punctures = {h / 4}
dt_Z4c_AHF = {6.0 if h > 2 else 4.0}
<time>
cfl_number = 0.25
tlim = {end}
integrator = rk4
ncycle_out = 16
<mesh>
bitant = true
refinement = static
num_threads = 16
{side}nx3 = {n // 2}
x3min = 0.0
x3max = {half}
ix3_bc = reflecting
ox3_bc = gr_sommerfeld
<meshblock>
nx1 = {block}
nx2 = {block}
nx3 = {block}
{boxes}<output1>
file_type = hst
dt = {h / 4}
data_format = %.16e
<output2>
file_type = hdf5
variable = geom.z4c
x3_slice = 0.001
dt = {h / 4}
<output3>
file_type = hdf5
variable = geom.z4c
dt = 55
<output4>
file_type = rst
dt = 20.0
"""


for run, a in RUNS.items():
    os.makedirs(os.path.join(sys.argv[1], run), exist_ok=True)
    with open(os.path.join(sys.argv[1], run, "t.inp"), "w") as f:
        f.write(text(*a, sys.argv[2] if len(sys.argv) > 2 else 180))
