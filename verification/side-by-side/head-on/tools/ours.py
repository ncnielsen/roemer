"""Our run files for ../PLAN.md, written to ../runs: run A of the second judgement (soft-checks/head-on-second) with a plane saved, at two spacings."""
import os

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "runs")
# spacing, points, points of a moving box
for name, h, n, box in (("coarse", 2.4, 81, 33), ("medium", 2.0, 97, 37)):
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
[[observe]]
kind = "waves"
every = {h / 4 if h != 2.0 else 0.5}
radii = [25.0, 30.0, 35.0, 40.0, 45.0]
l_max = 4
[[observe]]
kind = "fields"
every = {h / 4 if h != 2.0 else 0.5}
fields = ["alpha", "chi", "K"]
plane = "xz"
""")
