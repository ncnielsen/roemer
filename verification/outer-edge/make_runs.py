#!/usr/bin/env python3
"""Writes runs/: the run files of the criteria S2 to S5, H1, H2 and P of context_ai_assisted_development/08_documentation/spec_outer_edge_0.18.md, sections 8 and 11.
Every problem is there once for each condition at the outer edge; within a problem only the table [boundary] differs."""
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
EDGES = {
    "rate": '[boundary]\nkind = "interior_rate"   # the default, written out\n',
    "sommerfeld": '[boundary]\nkind = "sommerfeld"\n',
    "cubed": '[boundary]\nkind = "interior_rate"\nfall_off = 3.0\n',
}

# Two levels of `points` each. Edge = spacing * (points - 1) / 2; the fine level has half its width.
STAR = """# Star at rest, finest spacing {fine}, edge at {edge:g}, "{name}". Written by ../../make_runs.py.
format = 4
defaults = "0.17"
system = "fluid"
[grid]
spacing = {spacing}
points = {points}
levels = 2
{boundary}[initial_data]
kind = "tov"
k = 100.0
rho_c = 1.28e-3
[gauge]
eta = 2.0
[evolution]
t_end = {t_end}
[evolution.damping]
kappa1 = 0.02
[device]
kind = "gpu"
[fluid]
reconstruction = "wenoz"
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[[observe]]
kind = "fluid"
every = {spacing}
[[observe]]
kind = "constraints"
every = {spacing}
level = 1
r_out = 15.0
[[observe]]
kind = "fields"          # the plane z = 0 of both levels; judge.py takes the line y = 0 from it
every = {spacing}
plane = "xy"
levels = "all"
fields = ["alpha", "chi"]
"""

PAIR = """# The known binary on the coarse grid of ../../../orbiting-binary/far-spheres (commit fdc6f49e, coarse.toml), edge at 165, "{name}".
# Written by ../../make_runs.py.
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 3.75
points = 89
levels = 8
[grid.chains]
first_level = 4
points = 49
{boundary}[initial_data]
kind = "punctures"
solver = "spectral"
[[initial_data.puncture]]
bare_mass = 0.483
position = [3.257, 0.0, 0.0]
momentum = [0.0, 0.133, 0.0]
[[initial_data.puncture]]
bare_mass = 0.483
position = [-3.257, 0.0, 0.0]
momentum = [0.0, -0.133, 0.0]
[gauge]
initial = "pre_collapsed"
eta = 2.0
[evolution]
t_end = 300.0
[evolution.damping]
kappa1 = 0.02
[device]
kind = "gpu"
[[observe]]
kind = "track"
every = 0.9375
[[observe]]
kind = "horizon"
name = "horizon_common"
body = "common"
every = 1.875
level = 5
r0 = 1.0
l_max = 8
[[observe]]
kind = "waves"
every = 0.9375
radii = [50.0, 60.0, 70.0]
l_max = 4
n_theta = 48
[[observe]]
kind = "constraints"
every = 10.3125
level = 5
r_in = 1.5
r_out = 2.5
[[observe]]
kind = "cce_worldtube"
every = 0.9375
radius = 70.0
l_max = 32
"""


def write(folder, name, text):
    os.makedirs(os.path.join(HERE, "runs", folder), exist_ok=True)
    with open(os.path.join(HERE, "runs", folder, name + ".toml"), "w") as f:
        f.write(text)


def main():
    for name, boundary in EDGES.items():
        # near: 21 and 22; far: 45 (44 is no whole number of cells with 4k + 1 points) and 44
        for fine, spacing, near, far in ((0.75, 1.5, 29, 61), (0.5, 1.0, 45, 89)):
            for where, points, t_end in (("near", near, 51.0), ("far", far, 72.0)):
                edge = spacing * (points - 1) / 2
                star = STAR.format(name=name, fine=fine, edge=edge, spacing=spacing, points=points, t_end=t_end, boundary=boundary)
                write(f"star-{where}", f"{name}_{fine:g}", star)
                # with the coupling of the recorded runs, which the criteria S2 to S4 were taken from
                write(f"fourth_order/star-{where}", f"{name}_{fine:g}", star.replace("[fluid]\n", '[fluid]\ncoupling = "fourth_order"\n', 1))
        write("pair", name, PAIR.format(name=name, boundary=boundary))
        # the hole at rest: the files of stationary-trumpet with another edge
        trumpet = os.path.join(HERE, "..", "stationary-trumpet", "runs")
        head = f"# {{0}} of ../../../stationary-trumpet/runs with the edge \"{name}\". Written by ../../make_runs.py.\n# Read by gpu/examples/stationary_trumpet.rs, not by `roemer`.\n"
        with open(os.path.join(trumpet, "near-default.toml")) as f:
            text = "".join(l for l in f if not l.startswith("#"))
        text, count = re.subn(r"\[boundary\]\nkind = [^\n]*\n", boundary, text)
        assert count == 1
        write("hole-near", name, head.format("near-default.toml") + text)
        if name == "cubed":
            for grid in ("low", "medium", "high"):
                with open(os.path.join(trumpet, grid + ".toml")) as f:
                    text = "".join(l for l in f if not l.startswith("#"))
                assert "[boundary]" not in text
                write(f"hole-far-{name}", grid, head.format(grid + ".toml") + text.replace("[initial_data]\n", boundary + "[initial_data]\n", 1))


if __name__ == "__main__":
    main()
