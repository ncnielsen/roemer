"""Writes the five run files of ../PLAN.md into ../runs (they are committed; this shows that they differ only where the plan says)."""
import pathlib
HERE = pathlib.Path(__file__).resolve().parent.parent / "runs"; HERE.mkdir(exist_ok=True)
def run(name, about, h0, points, levels, chain_from, chain_points, t_end, radii, eta=None, cce=()):
    off = h0 / 2 ** (levels - 1) / 2                                   # half a finest cell off the grid points, the pair moved as a whole
    s = f"# Converted from format 3; the file in format 3: commit fefcef85\n# {about}\n# See ../PLAN.md. Two equal Brill-Lindquist holes at rest, 12.74 M apart (Sperhake et al. 2011, arXiv:1105.5391, Table I, q = 1).\n"
    s += f"format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = {h0}\npoints = {points}\nlevels = {levels}\n[grid.chains]\nfirst_level = {chain_from + 1}\npoints = {chain_points}\n[initial_data]\nkind = \"punctures\"\n"
    for z in (6.37, -6.37): s += f"[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [{off}, {off}, {z + off}]\n"
    s += "[gauge]\ninitial = \"pre_collapsed\"\n" + (f"eta = {eta}\n" if eta else "eta = 2.0  # the default of 0.16, written out\n")
    s += f"[evolution]\nt_end = {t_end}\n[evolution.damping]\nkappa1 = 0.02  # the default of 0.16, written out\n[device]\nkind = \"gpu\"\n"
    s += f"[[observe]]\nkind = \"track\"\nevery = {h0 / 4}\n[[observe]]\nkind = \"horizon\"\nbody = \"common\"\nevery = {4 * h0 / 4 if h0 > 2 else 4.0}\nlevel = {chain_from}\nr0 = 1.0\n"
    s += f"[[observe]]\nkind = \"waves\"\nevery = {h0 / 4}\nradii = {[float(r) for r in radii]}\nl_max = 4\n"
    for i, r in enumerate(cce): s += f"[[observe]]\nkind = \"cce_worldtube\"\nname = \"cce_worldtube_{i + 4}\"\nevery = {h0 / 4}\nradius = {float(r)}\nl_max = 16\n"
    (HERE / (name + ".toml")).write_text(s)
near, far = (25, 30, 35, 40, 45), (25, 30, 35, 40, 45, 50, 55, 60)
run("a_repeat", "Run A: head_on_d1274_n97.toml of the first judgement again, on the card.", 2.0, 97, 6, 3, 37, 180.0, near)
run("b_boundary", "Run B: as A, with the outer boundary at 256 instead of 96.", 4.0, 129, 7, 4, 37, 180.0, near)
run("c_holes", "Run C: as A, with one finer box around each hole (0.03125, 16 cells per mass).", 2.0, 97, 7, 3, 37, 180.0, near)
run("judged_fine", "The judged run: boundary, holes and spheres together.", 4.0, 133, 8, 4, 45, 195.0, far, 1.6, (40, 60))
run("judged_coarse", "The judged run's partner, every spacing 1.25 times larger.", 5.0, 109, 8, 4, 45, 195.0, far, 1.6, (40, 60))
