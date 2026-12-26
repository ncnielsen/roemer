"""Writes ../runs/*.toml of ../PLAN.md: the equal binary R1 on two coarse grids, read farther out."""
import os

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "runs")


def observe(kind, every, **more):
    lines = [f'[[observe]]\nkind = "{kind}"', f"every = {every:.16g}"]
    return "\n".join(lines + [f"{k} = {v}" for k, v in more.items()]) + "\n"


def write(name, what, h, points, chain, levels):
    step, top = h / 4, levels - 1  # courant 1/4
    n = lambda t: max(1, round(t / step)) * step
    s = f"""# {what} See ../PLAN.md; written by ../tools/make_runs.py.
# R1: Bruegmann et al. 2008 (arXiv:gr-qc/0610128), the data of ../../runs/binary_r1.toml.
format = 3
[grid]
spacing = {h}
points = {points}
levels = {levels}
[grid.chains]
from = {levels - 5}
points = {chain}
[initial_data]
kind = "punctures"
solver = "spectral"
[[initial_data.puncture]]
mass = 0.483
position = [3.257, 0.0, 0.0]
momentum = [0.0, 0.133, 0.0]
[[initial_data.puncture]]
mass = 0.483
position = [-3.257, 0.0, 0.0]
momentum = [0.0, -0.133, 0.0]
[gauge]
initial = "pre-collapsed"
[evolution]
t_end = 300.0
[device]
kind = "gpu"
"""
    s += observe("track", n(1))
    s += observe("horizon", n(2), puncture=1, level=top - 1, r0=0.3)
    s += observe("horizon", n(2), level=top - 2, r0=1.0, l_max=8)
    radii = [40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0]  # 6 cells inside the level of spacing 1.875: at most 71.25
    s += observe("waves", step, radii=radii, l_max=4, n_theta=48)
    s += observe("waves", step, radii=radii, l_max=4, n_theta=12)
    s += observe("constraints", n(10), level=top - 2, r_in=1.5, r_out=2.5)
    for r in (50.0, 70.0):
        s += observe("cce_worldtube", step, radius=r, l_max=32)
    s += observe("cce_worldtube", step, radius=50.0, l_max=16)
    with open(os.path.join(HERE, name + ".toml"), "w") as f:
        f.write(s)


if __name__ == "__main__":
    write("coarse_near_edge", "The coarse grid without its outermost level: edge at 82.5.", 1.875, 89, 49, 7)
    write("coarse", "The coarse grid: 1.875 at the spheres, 1/34 at the holes, edge at 165.", 3.75, 89, 49, 8)
    write("fine", "The fine grid: 1.25 at the spheres, 1/51 at the holes, edge at 165.", 2.5, 133, 73, 8)
