#!/usr/bin/env python3
"""Applies the criteria of context_ai_assisted_development/08_documentation/spec_outer_edge_0.18.md, sections 8 and 11, to the outputs of runs/.

    python3 -I judge.py star FOLDER                       S2, S3, S4; S5 reported
    python3 -I judge.py hole FOLDER                       H1, H2
    python3 -I judge.py pair FOLDER ROEMER [H22.txt]      P1, P2; P3 if P2 is missed and the catalogue's file is given

FOLDER holds the outputs as run.sh writes them: FOLDER/star-near/cubed_0.75.h5 and so on. ROEMER: the program, for `cce` and `waves`.
"cubed" is judged: the interior's rate falling off as 1/r^3 (`[boundary] fall_off = 3.0`). Exit: 0 all met, 1 one missed, 2 something is not there.

How the words of the criteria are read (section 11, fixed before any run). All values are of the central density over its value at t = 0.
  S2  "mean change over t = 25 to 48": the mean over the outputs with 25 <= t <= 48, less 1.
  S3  "rise between two times": the largest value in the window less the first one there. "Fall": the first one less the smallest.
      Both of a condition are held against a third of the rise with "sommerfeld" on the same grid, in 24 <= t <= 36.
  S4  the same in 48 <= t <= 66, with the far edge (45 at spacing 1.5, 44 at 1.0).
"""
import importlib.util
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SPACINGS = ("0.75", "0.5")
JUDGED = ("cubed",)
MASS = 1.010                                       # of the pair, as in far-spheres
RECORDED = {"S2": {"rate": (-1.95, -0.85), "sommerfeld": (0.41, 0.63), "far": (-0.91, -0.30)}, "S3": (1.800, 1.404), "S4": (1.511, 1.327)}


class Missing(Exception):
    pass


class Verdict:
    def __init__(self):
        self.missed = []

    def say(self, what, name, met, text):
        print(f"{'met     ' if met else 'MISSED  '} {what} {name}: {text}")
        if not met:
            self.missed.append(what)

    def end(self):
        print("cubed: " + ("all met" if not self.missed else "missed: " + ", ".join(self.missed)))
        return 1 if self.missed else 0


def table(path, name):
    import h5py
    if not os.path.exists(path):
        raise Missing(f"{path} is not there")
    with h5py.File(path, "r") as f:
        text = {k: (v.decode() if isinstance(v, bytes) else str(v)) for k, v in f.attrs.items()}
        if not text.get("result", "").startswith("completed"):
            raise Missing(f"{path} has not run to its end ({text.get('result', 'no result')})")
        if name not in f:
            raise Missing(f"{path} has no {name}: it has {list(f)}")
        return {k: np.atleast_1d(v[...]) for k, v in f[name].items()}


def density(folder, where, name, fine):
    d = table(os.path.join(folder, f"star-{where}", f"{name}_{fine}.h5"), "fluid")
    return d["t"], d["rho_c"] / d["rho_c"][0]


def mean_change(t, r):
    w = (t >= 25 - 1e-9) & (t <= 48 + 1e-9)
    return 100 * (r[w].mean() - 1)


def rise_and_fall(t, r, a, b):
    w = r[(t >= a - 1e-9) & (t <= b + 1e-9)]
    return 100 * (w.max() - w[0]), 100 * (w[0] - w.min())


def star(folder):
    v = Verdict()
    apart = {}
    for k, fine in enumerate(SPACINGS):
        far = mean_change(*density(folder, "far", "sommerfeld", fine))
        near = {n: mean_change(*density(folder, "near", n, fine)) for n in ("rate", "sommerfeld", *JUDGED)}
        rec = RECORDED["S2"]
        print(f"S2, {fine}: mean change, per cent: " + ", ".join(f"{n} {x:+.3f}" for n, x in near.items()) + f"; sommerfeld, far edge {far:+.3f}"
              f"   (on record: rate {rec['rate'][k]:+.2f}, sommerfeld {rec['sommerfeld'][k]:+.2f}, far {rec['far'][k]:+.2f})")
        allowed = abs(near["rate"] - far) / 3
        for n in JUDGED:
            apart[n, fine] = abs(near[n] - far)
            v.say(f"S2 {fine}", n, apart[n, fine] <= allowed, f"{apart[n, fine]:.3f} from the far edge, allowed {allowed:.3f}")
    for what, where, a, b in (("S3", "near", 24, 36), ("S4", "far", 48, 66)):
        for k, fine in enumerate(SPACINGS):
            rise, fall = rise_and_fall(*density(folder, where, "sommerfeld", fine), a, b)
            r = rise_and_fall(*density(folder, where, "rate", fine), a, b)
            print(f"{what}, {fine}: sommerfeld rises {rise:.3f} and falls {fall:.3f} per cent (rise on record {RECORDED[what][k]:.3f}); rate {r[0]:.3f} and {r[1]:.3f}")
            for n in JUDGED:
                up, down = rise_and_fall(*density(folder, where, n, fine), a, b)
                v.say(f"{what} {fine}", n, up <= rise / 3 and down <= rise / 3, f"rises {up:.3f}, falls {down:.3f}, allowed {rise / 3:.3f}")
    for n in JUDGED:
        print(f"S5 {n}: the difference of S2 {'falls' if apart[n, '0.5'] < apart[n, '0.75'] else 'does not fall'} with the spacing")
    for where in ("near", "far"):
        for fine in SPACINGS:
            for n in ("rate", "sommerfeld", *JUDGED):
                print(f"S5 {where} {fine} {n}: " + reported(folder, where, n, fine))
    return v.end()


def reported(folder, where, name, fine):
    """χ and α at x = 18 on the axis, the rest mass and the constraints, at t = 50."""
    import h5py
    path = os.path.join(folder, f"star-{where}", f"{name}_{fine}")
    at18, spacing = [], 2 * float(fine)
    fluid, limits = table(path + ".h5", "fluid"), table(path + ".h5", "constraints")
    with h5py.File(path + ".h5", "r") as f:
        t = np.atleast_1d(f["fields/t"][...])
        blocks = {c: np.atleast_1d(f["fields_blocks/" + c][...]) for c in ("output", "level", "box", "x0", "y0", "dx", "nx", "ny")}
    late = int(np.argmax(t >= 50 - 1e-9))
    for k in (0, late):
        i = next(i for i in range(len(blocks["level"])) if blocks["output"][i] == k and blocks["level"][i] == blocks["level"].min())
        x = blocks["x0"][i] + blocks["dx"][i] * np.arange(int(blocks["nx"][i]))
        y = blocks["y0"][i] + blocks["dx"][i] * np.arange(int(blocks["ny"][i]))
        with h5py.File(f"{path}_fields/{k:06d}.h5", "r") as f:
            g = f[f"level{int(blocks['level'][i])}_box{int(blocks['box'][i])}"]
            row = int(np.argmin(abs(y)))
            at18.append([float(np.interp(18.0, x, g[c][0, row, :])) for c in ("chi", "alpha")])
    chi, alpha = (1e4 * (at18[1][c] - at18[0][c]) for c in (0, 1))
    mass = next((c for c in fluid if c in ("rest_mass", "m0", "M0", "mass")), None)
    j, i = int(np.argmax(fluid["t"] >= 50 - 1e-9)), int(np.argmax(limits["t"] >= 50 - 1e-9))
    rest = f"rest mass {100 * (fluid[mass][j] / fluid[mass][0] - 1):+.2e} %" if mass else f"(no rest mass among {list(fluid)})"
    return f"t = {t[late]:g}, x = 18 (spacing {spacing:g}): chi {chi:+.1f}e-4, alpha {alpha:+.1f}e-4; {rest}; " + ", ".join(f"{c} {limits[c][i]:.2e}" for c in limits if c.endswith("rms"))


def trumpet():
    spec = importlib.util.spec_from_file_location("trumpet_judge", os.path.join(HERE, "..", "stationary-trumpet", "judge.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def hole(folder):
    j, v = trumpet(), Verdict()
    near = {}
    for n in ("rate", "sommerfeld", *JUDGED):
        run = j.Run(os.path.join(folder, "hole-near"), n, j.MEAN[1])
        print(f"H1 run {n}: {run.ended}; commit {run.commit}")
        near[n] = j.changes(run)
    if near["sommerfeld"] is None:
        raise Missing("hole-near/sommerfeld breaks off: nothing to compare with")
    for i, what in enumerate(j.FIVE):
        print(f"H1 {what}: " + ", ".join(f"{n} {near[n][i]:.3e}" if near[n] is not None else f"{n} breaks off" for n in near))
        for n in JUDGED:
            if near[n] is None:
                v.say("H1", n, False, "breaks off")
                continue
            own, plain = float(near[n][i]), float(near["sommerfeld"][i])
            own = own if np.isfinite(own) else np.inf
            v.say(f"H1 {what}", n, max(own, plain) <= j.FLOOR or own <= 2 * plain, f"{own:.3e}, allowed {2 * plain:.3e} (or both at most {j.FLOOR:g})")
    for n in JUDGED:
        for text, ok in j.check(os.path.join(folder, f"hole-far-{n}")):
            if ok is None:
                print(f"H2 {n}: {text}")
            else:
                v.say("H2", n, bool(ok), text)
    return v.end()


def waves(path):
    d = table(path, "waves")
    return d["t"], {r: d[f"r{r}_l2m2_re"] + 1j * d[f"r{r}_l2m2_im"] for r in (50, 60, 70)}


def energy(roemer, path):
    """Radiated energy at infinity in l = 2 to 4, over the whole record, from the sphere r = 70."""
    import h5py
    out = os.path.join(tempfile.mkdtemp(), "cce.h5")
    subprocess.run([roemer, "cce", path, "--out", out], check=True, capture_output=True)
    with h5py.File(out, "r") as f:
        g = f["news"]
        u = g["u" if "u" in g else "t"][:]
        w = u >= 0
        square = sum(abs(g[f"l{l}m{m}_re"][:] + 1j * g[f"l{l}m{m}_im"][:]) ** 2 for l in range(2, 5) for m in range(-l, l + 1))
    y, x = square[w], u[w]
    return float(((y[1:] + y[:-1]) * np.diff(x)).sum() / 2 / (16 * np.pi))


def catalogue(roemer, path, h22):
    """Mismatch of Psi4 (2,2) with the catalogue at r = 70, by the published formula, as rule 6 of far-spheres."""
    import h5py
    folder = tempfile.mkdtemp()
    part, csv = os.path.join(folder, "part.h5"), os.path.join(folder, "waves.csv")
    with h5py.File(path, "r") as f, h5py.File(part, "w") as g:
        for k, a in f.attrs.items():
            g.attrs[k] = a
        f.copy("waves", g)
        for c in [c for c in g["waves"] if c != "t" and not c.startswith("r70_")]:
            del g["waves"][c]
        if "columns" in g["waves"].attrs:
            names = g["waves"].attrs["columns"]
            names = (names.decode() if isinstance(names, bytes) else names).split(",")
            g["waves"].attrs["columns"] = np.bytes_(",".join(c for c in names if c in g["waves"]))
    subprocess.run([roemer, "waves", part, "--mass", str(MASS), "--method", "formula", "--out", csv], check=True, capture_output=True)
    tool = os.path.join(HERE, "..", "..", "benchmarks", "tools", "compare_catalogue.py")
    text = subprocess.run([sys.executable, tool, csv, h22, "--mass", str(MASS)], check=True, capture_output=True, text=True).stdout
    return float(re.search(r"^Psi4: .*mismatch over \[[^]]*\] M: ([\d.e+-]+)", text, re.M)[1])


def pair(folder, roemer, h22=None):
    v = Verdict()
    path = {n: os.path.join(folder, "pair", n + ".h5") for n in ("rate", "sommerfeld", *JUDGED)}
    t0, default = waves(path["rate"])
    e0 = energy(roemer, path["rate"])
    print(f"energy at infinity in l = 2 to 4, rate: {e0:.5f}")
    for n in ("sommerfeld", *JUDGED):
        try:
            t, own = waves(path[n])
        except Missing as e:
            v.say("P1", n, False, str(e))
            continue
        v.say("P1", n, True, "ran to the end")
        at = np.arange(100.0, min(t0[-1], t[-1]), 0.5)
        take = lambda t, x: np.interp(at, t, x.real) + 1j * np.interp(at, t, x.imag)
        apart = {}
        for r in (50, 60, 70):
            a, b = take(t0, default[r]), take(t, own[r])
            apart[r] = 1 - abs(np.vdot(a, b)) / np.linalg.norm(a) / np.linalg.norm(b)
        e = energy(roemer, path[n])
        same = max(apart.values()) <= 1e-4 and abs(e / e0 - 1) <= 0.01
        text = "mismatch without a shift " + ", ".join(f"r = {r}: {x:.1e}" for r, x in apart.items()) + f" (allowed 1e-4); energy {e:.5f}, {100 * (e / e0 - 1):+.2f} % (allowed 1 %)"
        if same or not h22:
            v.say("P2", n, same, text + ("" if same else "; P3 decides and needs the catalogue's file"))
            continue
        print(f"P2 {n} is missed, so P3 decides: {text}")
        ours, theirs = catalogue(roemer, path[n], h22), catalogue(roemer, path["rate"], h22)
        word = "nearer" if theirs > 1.25 * ours else "farther" if ours > 1.25 * theirs else "not decided"
        # (rule 6 names a winner only by a factor of 1.25; without one the criterion is not met and not refuted)
        v.say("P3" if word != "not decided" else "P3 (not decided)", n, word == "nearer", f"mismatch with the catalogue at r = 70: {ours:.2e}, rate {theirs:.2e}: {word}")
    return v.end()


def main(a):
    if not a or a[0] not in ("star", "hole", "pair") or len(a) < 2 or (a[0] == "pair" and len(a) not in (3, 4)):
        print(__doc__)
        return 2
    try:
        return {"star": star, "hole": hole, "pair": pair}[a[0]](*a[1:])
    except Missing as e:
        print(f"no verdict: {e}")
        return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
