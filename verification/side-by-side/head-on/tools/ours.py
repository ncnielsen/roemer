"""Our run files for ../PLAN.md, written to ../runs: run A of the second judgement (soft-checks/head-on-second) with a plane saved, at two spacings."""
import os

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "runs")
# spacing, points, points of a moving box
# PLAN.md, section 8: the horizon also on the levels that resolve it (0.25 and 0.125, or 1.2 times that)
HORIZONS = "".join(f'[[observe]]\nkind = "horizon"\nevery = {{E}}\nlevel = {l}\nr0 = 1.0\n' for l in (4, 5))
# PLAN.md, section 9: where the short waves in our Psi4 come from
NOISE = """[[observe]]
kind = "fields"
every = {P}
fields = ["psi4_re", "H", "M", "Theta"]
plane = "xz"
levels = [1, 2, 3]
[[observe]]
kind = "fields"
every = {V}
fields = ["chi", "K", "gt_xx", "gt_xy", "gt_xz", "gt_yy", "gt_yz", "gt_zz", "At_xx", "At_xy", "At_xz", "At_yy", "At_yz", "At_zz"]
levels = [2, 3]
"""
# PLAN.md, section 11: the same spheres read with 48 rings instead of 12
RINGS = """[[observe]]
kind = "waves"
every = {P}
radii = [25.0, 30.0, 35.0, 40.0, 45.0]
l_max = 4
n_theta = 48
"""
for name, h, n, box in (("coarse", 2.4, 81, 33), ("medium", 2.0, 97, 37), ("coarse_horizon", 2.4, 81, 33), ("medium_rings", 2.0, 97, 37)):
    s = h / 64  # half a finest cell: the holes lie between grid points, as in the other code
    with open(os.path.join(HERE, name + ".toml"), "w") as f:
        f.write(f"""# Head-on collision beside GR-Athena++ (../PLAN.md): two equal holes from rest, 12.74 M apart, along z.
format = 3
[grid]
spacing = {h}
points = {n}
levels = 6
[grid.chains]
from = 3
points = {box}
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 0.5
position = [{s}, {s}, {round(6.37 + s, 8)}]
[[initial_data.puncture]]
mass = 0.5
position = [{s}, {s}, {round(-6.37 + s, 8)}]
[gauge]
initial = "pre-collapsed"
[evolution]
t_end = 180.0
[device]
kind = "gpu"
[[observe]]
kind = "track"
every = {h / 4 if h != 2.0 else 0.5}
[[observe]]
kind = "horizon"
every = {6.0 if h != 2.0 else 4.0}
level = 3
r0 = 1.0
{HORIZONS.replace("{E}", "6.0" if h != 2.0 else "4.0") if name != "coarse" else ""}[[observe]]
kind = "waves"
every = {h / 4 if h != 2.0 else 0.5}
radii = [25.0, 30.0, 35.0, 40.0, 45.0]
l_max = 4
[[observe]]
kind = "fields"
every = {h / 4 if h != 2.0 else 0.5}
fields = ["alpha", "chi", "K"]
plane = "xz"
{NOISE.replace("{P}", "0.6" if h != 2.0 else "0.5").replace("{V}", "66.0" if h != 2.0 else "55.0") if name in ("medium", "coarse_horizon") else ""}{RINGS.replace("{P}", "0.6" if h != 2.0 else "0.5") if name in ("coarse_horizon", "medium_rings") else ""}""")
