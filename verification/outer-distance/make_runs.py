#!/usr/bin/env python3
"""Writes runs/ of PLAN.md. Within a problem the finest box, the number of points of every box, the time step on every shared level and all that is
measured are the same: only the number of coarser levels round them, and the table [boundary], differ."""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
EDGES = {
    "rate": '[boundary]\nkind = "interior_rate"   # the default, written out\n',
    "sommerfeld": '[boundary]\nkind = "sommerfeld"\n',
    "cubed": '[boundary]\nkind = "interior_rate"\nfall_off = 3.0\n',
}

HEAD = """# {title}, outer edge at {edge:g}, "{name}". Written by ../../make_runs.py.
format = 4
defaults = "0.18"
system = "{system}"
[grid]
spacing = {spacing:g}
points = {points}
levels = {levels}
{boundary}"""

HOLE = HEAD + """[initial_data]
kind = "punctures"
[[initial_data.puncture]]
bare_mass = {mass}
position = [{half_cell}, {half_cell}, {half_cell}]   # half a finest cell off the grid's points
{spin}[gauge]
initial = "pre_collapsed"
eta = {eta}
[evolution]
t_end = {t_end}
courant = {courant}
[evolution.damping]
kappa1 = {kappa1}
{device}[[observe]]
kind = "horizon"
every = {every}
r0 = {r0}
[[observe]]
kind = "constraints"     # on the second finest box, half-width {second:g}
every = {every}
level = {near}
r_in = {r_in}
r_out = {r_out}
"""

PAIR = HOLE.replace("position = [{half_cell}, {half_cell}, {half_cell}]   # half a finest cell off the grid's points\n{spin}",
                    "position = [{half_cell}, {half_cell}, 0.325]\n[[initial_data.puncture]]\nbare_mass = {mass}\nposition = [{half_cell}, {half_cell}, -0.275]\n").replace("r0 = {r0}", 'body = "common"\nr0 = {r0}')

WAVES = """[[observe]]
kind = "waves"
every = {every}
radii = {radii}
l_max = 2
"""

STAR = HEAD + """[initial_data]
kind = "stars"           # one star, on refined grids whatever the number of levels
[[initial_data.star]]
k = 100.0
rho_c = {rho_c}
position = [0.0, 0.0, 0.0]
[gauge]
eta = {eta}
[evolution]
t_end = {t_end}
[evolution.damping]
kappa1 = 0.02
{device}[fluid]
reconstruction = "wenoz"
[fluid.atmosphere]
rho_atm = 1e-11
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[[observe]]
kind = "fluid"
every = {every}
"""

# mass 1; r_in and r_out lie in the second finest box
CHEAP = dict(mass=1.0, spin="", eta=0.9, courant=0.5, kappa1=0.02, r0=0.6, r_in=1.25, r_out=2.0, half_cell=0.0625, device="")
LARGE = dict(mass=1.0, spin="", eta=0.5, courant=0.25, kappa1=0.02, r0=0.6, r_in=1.5, r_out=5.0, half_cell=0.05, device='[device]\nkind = "gpu"\n[checkpoint]\nminutes = 10.0\n')
BIG_STAR = dict(eta=0.5, device=LARGE["device"])

# fine, points: the finest box. levels: the edges by their number of levels, each with its end time (at most 2.2 edges, a whole number of the
# coarsest steps of "far"). far: the edge so far away that nothing of it arrives by its end time.
PROBLEMS = {
    "star": dict(text=STAR, title="A star at rest", system="fluid", fine=1.0, points=25, levels={1: 24.0, 2: 52.0, 3: 104.0}, far=(5, 104.0), every=4.0, rho_c=1.28e-3, eta=0.5, device=""),
    "hole": dict(text=HOLE, title="A hole at rest", system="vacuum", fine=0.125, points=25, levels={3: 12.0, 4: 26.0}, far=(6, 26.0), every=2.0, **CHEAP),
    "blind-star": dict(text=STAR, title="A denser star at rest", system="fluid", fine=0.9, points=25, levels={2: 46.8}, far=(4, 46.8), every=1.8, rho_c=2.0e-3, eta=0.5, device=""),
    # for a larger computer
    "long-star": dict(text=STAR, title="A star at rest", system="fluid", fine=0.5, points=49, levels={2: 52.0, 3: 104.0, 4: 208.0}, far=(6, 208.0), every=4.0, rho_c=1.28e-3, **BIG_STAR),
    "long-blind-star": dict(text=STAR, title="A denser star at rest", system="fluid", fine=0.45, points=49, levels={2: 46.8, 4: 187.2}, far=(6, 187.2), every=3.6, rho_c=2.0e-3, **BIG_STAR),
    "long-hole": dict(text=HOLE, title="A hole at rest", system="vacuum", fine=0.1, points=65, levels={4: 54.4, 5: 112.0, 6: 224.0}, far=(8, 224.0), every=3.2, **LARGE),
    "long-spin": dict(text=HOLE, title="A hole that spins and rings", system="vacuum", fine=0.1, points=65, levels={4: 54.4, 5: 112.0, 6: 224.0}, far=(8, 224.0), every=3.2, waves=(10.0, 20.0, 40.0),
                      **{**LARGE, "spin": "spin = [0.0, 0.0, 0.8]\n"}),
    "long-pair": dict(text=PAIR, title="Two holes that are one from the start", system="vacuum", fine=0.05, points=65, levels={6: 112.0}, far=(8, 112.0), every=1.6, waves=(10.0, 20.0),
                      **{**LARGE, "mass": 0.6, "half_cell": 0.025, "r_out": 2.5, "r_in": 1.6}),
}


def holds(p, levels, radius):
    """A sphere of waves needs six cells to the face of the coarsest box."""
    return radius <= edge(p, levels) - 6 * p["fine"] * 2 ** (levels - 1) + 1e-9


def edge(p, levels):
    return p["fine"] * 2 ** (levels - 1) * (p["points"] - 1) / 2


def text(problem, name, levels):
    p = dict(PROBLEMS[problem])
    p.update(t_end=p["levels"].get(levels, p["far"][1]))
    p.update(name=name, edge=edge(p, levels), spacing=p["fine"] * 2 ** (levels - 1), boundary=EDGES[name], near=levels - 1, second=(p["points"] - 1) * p["fine"])
    radii = [r for r in p.get("waves", ()) if holds(p, levels, r)]
    p.update(levels=levels)
    return p["text"].format(**p) + (WAVES.format(radii=radii, **p) if radii else "")


def files():
    """(problem, file's name, text) of every run, in the order of PLAN.md."""
    for problem, p in PROBLEMS.items():
        yield problem, "far", text(problem, "cubed", p["far"][0])
        for levels in p["levels"]:
            for name in EDGES:
                yield problem, f"{name}_{edge(p, levels):g}", text(problem, name, levels)


def main():
    for problem, name, content in files():
        folder = os.path.join(HERE, "runs", problem)
        os.makedirs(folder, exist_ok=True)
        with open(os.path.join(folder, name + ".toml"), "w") as f:
            f.write(content)


if __name__ == "__main__":
    main()
