"""Writes the run files of check H: a hole without spin at rest, face at 32M, four cubes, only [boundary] and the damping differ."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
TEXT = """# Check H of ../PLAN.md. Written by make_runs.py.
format = 4
defaults = "0.18"
system = "vacuum"
[grid]
spacing = {h}
points = {n}
levels = 4
[boundary]
kind = "{kind}"
[initial_data]
kind = "kerr_schild"
mass = 1.0
position = [0.0, 0.0, 0.0]
[evolution]
formulation = "gh"
t_end = {t_end}
courant = 0.25
dissipation = 0.1
[evolution.damping]
gamma0 = {g}
[[excision]]
body = 1
radius = 1.5
scheme = "copy"
[device]
kind = "{device}"
[[observe]]
kind = "constraints"
every = 4.0
[[observe]]
kind = "horizon"
every = 20.0
[[observe]]
kind = "metric_error"
every = 4.0
r_min = 2.5
r_max = 20.0
"""
for name, n, h, kind, g, t_end, device in [
    ("held_41", 41, 1.6, "fixed", 1.0, 500.0, "cpu"), ("new_41", 41, 1.6, "constraint_preserving", 1.0, 500.0, "cpu"),
    ("new_41_half", 41, 1.6, "constraint_preserving", 0.5, 500.0, "cpu"), ("held_41_double", 41, 1.6, "fixed", 2.0, 500.0, "cpu"), ("new_41_double", 41, 1.6, "constraint_preserving", 2.0, 500.0, "cpu"),
    ("held_61", 61, 16 / 15, "fixed", 1.0, 1000.0, "gpu"), ("new_61", 61, 16 / 15, "constraint_preserving", 1.0, 1000.0, "gpu"),
]:
    with open(f"{HERE}/{name}.toml", "w") as f:
        f.write(TEXT.format(n=n, h=h, kind=kind, g=g, t_end=t_end, device=device))
