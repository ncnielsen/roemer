#!/usr/bin/env python3
"""Writes the run files of ../PLAN.md into ../runs. Two files of one problem and spacing differ only in the lines of SETTINGS."""
import os

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "runs")
MC, WENOZ = 'reconstruction = "mc"', 'reconstruction = "wenoz"'


def atmosphere(rho, threshold, kept=False):
    lines = [f"rho_atm = {rho}", f"threshold = {threshold}"]
    # what today's defaults come to at rho_atm = 1e-10 (1e4 and 1e6 times it), and what the guide asks for below 1e-10
    return lines + (["reset_below = 1e-6", "cold_below = 1e-4"] if kept else [])


SETTINGS = {
    "default": ("today's defaults, written out", [MC], atmosphere("1e-10", "100.0")),
    "bare": ("the candidate as decision D180 words it: two settings", [WENOZ], atmosphere("1e-13", "1.0")),
    "kept": ("the candidate with the two limits of the failed recoveries kept where today's defaults have them", [WENOZ], atmosphere("1e-13", "1.0", True)),
    "kept_relative": ("as kept, every density of the atmosphere relative to this star: 1e-10, 1e-3 and 0.1 of its central density", [WENOZ],
                      ["rho_atm = 8e-13", "threshold = 1.0", "reset_below = 8e-6", "cold_below = 8e-4"]),
    "kept_positivity": ("as kept, with the positivity limiter", [WENOZ, "positivity = true"], atmosphere("1e-13", "1.0", True)),
}

COLLAPSE = """[grid]
spacing = {h}
points = {n}
[initial_data]
kind = "tov"
k = 100.0
rho_c = 7.993e-3
radial_velocity = -0.01
[gauge]
eta = 2.0
[evolution]
t_end = 80.0
[evolution.damping]
kappa1 = 0.02
[device]
kind = "gpu"
{fluid}[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[[observe]]
kind = "fluid"
every = 1.0
[[observe]]
kind = "horizon"
every = 1.0
r0 = 0.5
[[observe]]
kind = "constraints"
every = 5.0
r_out = 5.0
[[observe]]
kind = "fields"         # for a film of the collapse
every = 1.0
fields = ["rho", "alpha"]
plane = "xy"
precision = "single"
"""

MAGNETISED = """[grid]
spacing = {h}
points = {n}
levels = 2
[initial_data]
kind = "tov"
k = 100.0
rho_c = 1.28e-3
[gauge]
eta = 2.0
[evolution]
t_end = 561.0
[evolution.damping]
kappa1 = 0.02
[device]
kind = "gpu"
{fluid}[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.magnetic]
b_max = 3e-5
n_s = 1
outer_boundary = "gradient"   # the default makes a field at the edge that should not exist (guide, magnetic fields)
[[observe]]
kind = "fluid"
every = 1.5
[[observe]]
kind = "magnetic"
every = 1.5
[[observe]]
kind = "constraints"
every = 15.0
r_out = 6.5
[[observe]]
kind = "fields"         # the field outside the star is read from this plane
every = 51.0
fields = ["rho", "b2"]
plane = "xz"
"""

MERGER = """[grid]
spacing = {h}
points = {n}
levels = 7
[grid.chains]
first_level = 7
common_points = {common}
points = {star}
[initial_data]
kind = "lorene"
file = "../../neutron-star-merger/data/{data}.values"
[[initial_data.star_centre]]
position = [-15.236810, 0.0, 0.0]
[[initial_data.star_centre]]
position = [15.236810, 0.0, 0.0]
[gauge]
initial = "from_data"
eta = 0.25
[evolution]
dissipation = 0.5
t_end = 2808.0
[evolution.damping]
kappa1 = 0.02
kappa2 = 0.0
[device]
kind = "gpu"
ram_expansion = true
{fluid}[fluid.eos]
kind = "from_data"
[[observe]]
kind = "track"
every = {every}
[[observe]]
kind = "fluid"
every = {every}
[[observe]]
kind = "constraints"
every = 48.0
level = 6
[[observe]]
kind = "waves"
every = {every}
radii = [100.0, 200.0, 300.0, 400.0]
l_max = 4
[[observe]]
kind = "horizon"
every = 24.0
r0 = 2.0
[[observe]]
kind = "fields"         # the orbital plane, for films
every = 24.0
fields = ["rho", "alpha"]
plane = "xy"
precision = "single"
"""

PROBLEMS = {
    "collapse_h025": ("the unstable star pushed inwards (../../unstable-star-collapse/runs/collapse_vm001_h025_box12.toml)", COLLAPSE, dict(h=0.25, n=97), ("default", "bare", "kept", "kept_relative")),
    "collapse_h0125": ("the unstable star pushed inwards (../../unstable-star-collapse/runs/collapse_vm001_h0125_box12.toml)", COLLAPSE, dict(h=0.125, n=193), ("default", "bare", "kept")),
    "magnetised_h0375": ("a weakly magnetised star at rest, 0.375 on the star", MAGNETISED, dict(h=0.75, n=65), ("default", "bare", "kept", "kept_positivity")),
    "magnetised_h025": ("a weakly magnetised star at rest, 0.25 on the star", MAGNETISED, dict(h=0.5, n=97), ("default", "bare", "kept")),
    "magnetised_h01875": ("a weakly magnetised star at rest, 0.1875 on the star (section 18 of the plan)", MAGNETISED, dict(h=0.375, n=129), ("default", "kept")),
    "merger_s48": ("two neutron stars, 0.5 on the stars: the grid of S48 (../../neutron-star-merger/plan_0.19.md)", MERGER, dict(h=32.0, n=65, common=61, star=45, every=8, data="bns_g2_45km_n48"), ("default", "bare", "kept")),
    "merger_s64": ("two neutron stars, 0.375 on the stars: the grid of S64 (../../neutron-star-merger/plan_0.19.md)", MERGER, dict(h=24.0, n=89, common=81, star=57, every=6, data="bns_g2_45km_n64"), ("default", "bare", "kept")),
}

os.makedirs(OUT, exist_ok=True)
for problem, (what, text, numbers, which) in PROBLEMS.items():
    for name in which:
        says, scheme, atm = SETTINGS[name]
        fluid = "\n".join(["[fluid]", *scheme, "[fluid.atmosphere]", *atm, ""])
        head = f'# {what}.\n# Settings: {says}. Plan: ../PLAN.md; written by ../tools/make_runs.py.\nformat = 4\ndefaults = "0.18"\nsystem = "fluid"\n'
        with open(os.path.join(OUT, f"{problem}_{name}.toml"), "w") as f:
            f.write(head + text.format(fluid=fluid, **numbers))
