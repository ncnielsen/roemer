"""The other code's input files for the runs of PLAN.md, section 7: inputs.py FOLDER writes FOLDER/<run>/t.inp for each."""
import os, sys

# run: (half-width, points, points per block, matched?, scheme, fixed spacetime?, end, time between outputs of the fields)
RUNS = {
    "gate": (24, 96, 24, True, "mc", False, 20, 0.5),
    "gate-fixed": (24, 96, 24, True, "mc", True, 20, 0.5),
    "F1": (24, 96, 24, True, "mc", True, 1000, 25),
    "F2": (24, 128, 32, True, "mc", True, 500, 25),
    "F3": (24, 96, 24, True, "wenoz", True, 1000, 25),
    "C1": (24, 96, 24, True, "mc", False, 1000, 25),
    "C2": (24, 128, 32, True, "mc", False, 500, 25),
    "C3": (24, 96, 24, True, "wenoz", False, 1000, 25),
    "O1": (24, 96, 24, False, "wenoz", False, 1000, 25),
    "O2": (24, 128, 32, False, "wenoz", False, 1000, 25),
    "trace": (24, 96, 24, True, "mc", False, 1, 0.125),
    "P1": (13.8, 64, 16, True, "mc", False, 1000, 25),
    "P2": (13.8, 64, 16, False, "wenoz", False, 1000, 25),
}


# The code turns every gamma >= 2 into 2.00001 (src/z4c/primitive/idealgas.hpp, line 149): hence the last number below 2.
def text(half, n, block, matched, scheme, fixed, end, every):
    floor = 1e-10 if matched else 1e-13
    axes = "".join(f"nx{a} = {n}\nx{a}min = -{half}\nx{a}max = {half}\nix{a}_bc = gr_sommerfeld\nox{a}_bc = gr_sommerfeld\n" for a in (1, 2, 3))
    return f"""<job>
problem_id = star
<problem>
rhoc = 1.28e-3
dr = 1.0e-3
npts = 200000
interp_dr = 0.01
<hydro>
gamma = 1.9999999999999998
k_adi = 100.0
bmass = 1.0
dfloor = {floor:g}
tfloor = {100 * floor:g}
dthreshold = {100.0 if matched else 1.0}
rsolver = {"hlle" if matched else "llf"}
<z4c>
cowling_true = {int(fixed)}
lapse_harmonicf = 1.0
lapse_harmonic = 0.0
lapse_oplog = 2.0
lapse_advect = 1.0
shift_eta = 2.0
shift_Gamma = 0.75
shift_advect = 1.0
diss = {0.1 if matched else 0.5}
chi_div_floor = 1.0e-5
damp_kappa1 = 0.02
damp_kappa2 = 0.0
<time>
cfl_number = 0.25
tlim = {end}
integrator = rk3
xorder = {dict(mc="lin_mc2", wenoz="weno5z")[scheme]}
ncycle_out = 100
<mesh>
num_threads = 16
refinement = none
{axes}<meshblock>
nx1 = {block}
nx2 = {block}
nx3 = {block}
<output1>
file_type = hst
dt = 1.0
data_format = %.16e
<output2>
file_type = hdf5
variable = hydro.prim
dt = {every}
<output3>
file_type = hdf5
variable = geom.z4c
dt = {every}
<output4>
file_type = rst
dt = 100.0
<output5>
file_type = hdf5
variable = hydro.cons
dt = {every}
"""


# for pictures: the plane next to z = 0, every 5, in the long runs with the spacetime evolved
FILM = "".join(f"<output{i}>\nfile_type = hdf5\nvariable = {v}\nx3_slice = 0.1\ndt = 5\n" for i, v in ((6, "hydro.prim"), (7, "geom.z4c")))

for run, a in RUNS.items():
    os.makedirs(os.path.join(sys.argv[1], run), exist_ok=True)
    with open(os.path.join(sys.argv[1], run, "t.inp"), "w") as f:
        f.write(text(*a) + (FILM if run in ("C1", "C2", "C3") else ""))
