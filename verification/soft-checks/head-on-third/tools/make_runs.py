"""Writes the four run files of ../PLAN.md into ../runs: the second judgement's two grids, with 96 and 48 rings on the spheres and the horizon on the levels that resolve it."""
import pathlib

HERE = pathlib.Path(__file__).resolve().parent.parent / "runs"
HERE.mkdir(exist_ok=True)
RADII = [25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0]


def run(name, about, h0, points, holes):
    off, step = h0 / 2**7 / 2, h0 / 4  # half a finest cell off the grid's points
    s = f"# Converted from format 3; the file in format 3: commit c47b1fc8\n# {about} See ../PLAN.md.\nformat = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = {h0}\npoints = {points}\nlevels = 8\n[grid.chains]\nfirst_level = 5\npoints = 45\n[initial_data]\nkind = \"punctures\"\n"
    for m, z in holes:
        s += f"[[initial_data.puncture]]\nbare_mass = {m!r}\nposition = [{off}, {off}, {round(z + off, 10)}]\n"
    s += f"[gauge]\ninitial = \"pre_collapsed\"\neta = 1.6\n[evolution]\nt_end = 200.0\n[evolution.damping]\nkappa1 = 0.02  # the default of 0.16, written out\n[device]\nkind = \"gpu\"\n[[observe]]\nkind = \"track\"\nevery = {step}\n"
    for i, l in enumerate((6, 7)):
        s += f"[[observe]]\nkind = \"horizon\"\nname = \"horizon_{i + 2}\"\nbody = \"common\"\nevery = {4 * step}\nlevel = {l}\nr0 = 1.0\n"
    for i, n in enumerate((96, 48)):
        s += f"[[observe]]\nkind = \"waves\"\nname = \"waves_{i + 4}\"\nevery = {step}\nradii = {RADII}\nl_max = 4\nn_theta = {n}\n"
    s += f"[[observe]]\nkind = \"cce_worldtube\"\nevery = {step}\nradius = 60.0\nl_max = 32\n"
    (HERE / (name + ".toml")).write_text(s)


equal = [(0.5, 6.37), (0.5, -6.37)]
half = [(1 / 3, 12.74 * 2 / 3), (2 / 3, -12.74 / 3)]  # the middle of mass at the grid's centre
for name, about, holes in (
    ("equal", "Two equal holes from rest, 12.74 M apart (Sperhake et al. 2011, arXiv:1105.5391, Table I, q = 1).", equal),
    ("half", "Two holes from rest, 12.74 M apart, one of half the mass of the other (the same table, q = 1/2).", half),
):
    run(name + "_fine", about, 4.0, 133, holes)
    run(name + "_coarse", about + " Every spacing 1.25 times wider.", 5.0, 109, holes)
