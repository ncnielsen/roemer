"""Parameter files of the plan's runs in GRFolres' example KerrBH4dST: make_runs.py FOLDER   (../PLAN.md, sections 3 and 7)
What the plan fixes is set here; everything under "as in the example" has the value of the example's own params.txt at 5700231.
runs/a05_coarse_first.txt is the run of 30 December that broke down, with kappa1 = 2 (../PLAN.md, section 11)."""
import os, sys

L, FAR = 204.8, 1.0          # box: the outer faces 102.4 M from the hole, as Roemer's; the field's value far away and at the start
LAMBDA = 1e-4                # f'(phi) = LAMBDA phi, so the coupling is LAMBDA FAR up to parts in 10^4 (section 3)
KAPPA1 = 0.625               # the example's 2 on a coarsest spacing of 1M, times 1/3.2 for ours of 3.2M: the same kappa1 dt = 0.5 (section 11)


def make(cells, spin, order=4, end=160.0):
    return f"""verbosity = 0
output_path = "./"
chk_prefix = chk_
plot_prefix = plt_
hdf5_subpath = "hdf5"
pout_subpath = "pout"
data_subpath = "data"
print_progress_only_to_rank_0 = 1
checkpoint_interval = {round(20 / (L / cells / 4))}
plot_interval = 0

# the plan's problem
G_Newton = 1.0
kerr_mass = 1.0
kerr_spin = {spin}
scalar_amplitude = {FAR}
scalar_width = 1e8
scalar_r0 = 0.0
scalar_mass = 0.0
lambda_GB = {LAMBDA}
quadratic_factor = 0.0
quartic_factor = 0.0
cutoff_GB = 0.03
factor_GB = 100.0
N_full = {cells}
L_full = {L}
max_level = 6
stop_time = {end}
max_spatial_derivative_order = {order}
num_nonzero_asymptotic_vars = 6
nonzero_asymptotic_vars = chi h11 h22 h33 lapse phi
nonzero_asymptotic_values = 1.0 1.0 1.0 1.0 1.0 {FAR}
kappa1 = {KAPPA1}

# as in the example
regrid_interval = 4 0 0 0 0 0 0
regrid_threshold = 0.05
max_box_size = 16
min_box_size = 16
tag_buffer_size = 0
isPeriodic = 0 0 0
hi_boundary = 1 1 1
lo_boundary = 1 1 2
vars_parity = 0 0 4 6 0 5 0 0 0 4 6 0 5 0 0 1 2 3 0 1 2 3 1 2 3 0 0
vars_parity_diagnostic = 0 1 2 3 0 0 0 0
dt_multiplier = 0.25
nan_check = 1
lapse_advec_coeff = 1.0
lapse_coeff = 2.0
lapse_power = 1.0
shift_advec_coeff = 0.0
shift_Gamma_coeff = 0.75
eta = 0.5
kappa2 = -0.1
kappa3 = 1.
covariantZ4 = 1
a0 = 0.2
b0 = 0.4
sigma = 2.0
calculate_diagnostic_norms = 1

# the horizon, with what its average needs
AH_activate = 1
AH_num_ranks = 4
AH_num_points_u = 64
AH_num_points_v = 48
AH_solve_interval = 1
AH_print_interval = 1
AH_track_center = false
AH_predict_origin = false
AH_stop_if_max_fails = 1
AH_coords_subpath = "data/coords"
AH_num_extra_vars = 8
AH_extra_vars = chi phi h11 h12 h13 h22 h23 h33
"""


RUNS = {"a00_coarse": (64, 0.0), "a05_coarse": (64, 0.5), "a00_fine": (96, 0.0), "a05_fine": (96, 0.5), "a05_coarse_6th": (64, 0.5, 6), "gate": (64, 0.5, 4, 1.6)}

if __name__ == "__main__":
    for n, a in RUNS.items(): open(os.path.join(sys.argv[1], n + ".txt"), "w").write(make(*a))
