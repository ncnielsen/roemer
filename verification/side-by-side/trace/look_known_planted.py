#!/usr/bin/env python3
"""What was looked at after the answer in RESULTS_READ_ET.md: python3 look_known_planted.py PROGRAM KNOWN PLANTED FOLDER (KNOWN, PLANTED: folders of states)

1. The effect of dissipation on one step, field by field, with and without taking the trace out of At.
2. Roemer's own step from the start of KNOWN against KNOWN, and the part of it that comes from taking differences of chi instead of phi."""
import glob
import os
import shutil
import subprocess
import sys

import numpy as np

import read_einstein_toolkit as et
import tracer as tr

C = ["xx", "xy", "xz", "yy", "yz", "zz"]
NAMES = ["gt_xx", "gt_yy", "K_hat", "At_xx", "At_yy", "Gamt_x", "alpha", "beta_x"]


def load(path):
    head, v = tr.read(path)
    return {n: v[:, 0, 0, i] for i, n in enumerate(head["fields"])}


def matrix(s, p):
    m = np.zeros((len(s["chi"]), 3, 3))
    for c in C:
        i, j = "xyz".index(c[0]), "xyz".index(c[1])
        m[:, i, j] = m[:, j, i] = s[p + c]
    return m


def traceless(s):
    g, a = matrix(s, "gt_"), matrix(s, "At_")
    t = np.einsum("nij,nij->n", np.linalg.inv(g), a)
    a = a - g * t[:, None, None] / 3
    return {**s, **{"At_" + c: a[:, "xyz".index(c[0]), "xyz".index(c[1])] for c in C}}, np.abs(t).max(), np.abs(np.linalg.det(g) - 1).max()


def share(x, y):
    """Best factor m of y = m x, and what it leaves of y."""
    m = (x @ y) / (x @ x)
    return m, np.sqrt(((y - m * x)**2).sum() / (y @ y))


def main(program, known, planted, folder):
    head = tr.read(known + "/000000.state")[0]
    for name, words in (("bssn", ["formulation=bssn"]), ("z4c", ["formulation=z4c"]), ("undissipated", ["dissipation=0"])):
        out = f"{folder}/{name}"
        shutil.rmtree(out, ignore_errors=True)
        subprocess.run([program, "evolve", out, f"from={known}/000000.state", "dt=0.0025", "t_end=0.05", *words], check=True, stderr=subprocess.DEVNULL, env={**os.environ, "RAYON_NUM_THREADS": "4"})
        for p in glob.glob(out + "/*.state"):                      # in the frame of the reader's files: the same first point, no Theta
            h, v = tr.read(p)
            et.write(p, h["time"], head["first"], head["spacing"][0], head["fields"], v.reshape(-1, len(h["fields"]))[:, [h["fields"].index(f) for f in head["fields"]]], {})
    s, k, p = load(known + "/000000.state"), load(known + "/000001.state"), load(planted + "/000001.state")
    ours, none = load(folder + "/bssn/000001.state"), load(folder + "/undissipated/000001.state")
    for name, x in (("known, start", s), ("known", k), ("planted", p), ("Roemer", ours)):
        print(f"{name:13} after one step: trace of At {traceless(x)[1]:.1e}, det - 1 {traceless(x)[2]:.1e}")
    print("\nplanted - known, in units of Roemer's dissipation: factor and what is left | with the trace of At taken out")
    for n in NAMES:
        a, b = share(ours[n] - none[n], p[n] - k[n]), share(traceless(ours)[0][n] - traceless(none)[0][n], p[n] - k[n])
        print(f"  {n:7} {a[0]:+.4f} {a[1]:.4f} | {b[0]:+.4f} {b[1]:.4f}")

    h, dt, r = head["spacing"][0], 0.0025, lambda u, q: np.roll(u, -q)
    d1 = lambda u: (-r(u, 2) + 8 * r(u, 1) - 8 * r(u, -1) + r(u, -2)) / (12 * h)
    d2 = lambda u: (-r(u, 2) + 16 * r(u, 1) - 30 * u + 16 * r(u, -1) - r(u, -2)) / (12 * h * h)
    c, a, gx, gy = s["chi"], s["alpha"], s["gt_xx"], s["gt_yy"]
    phi = -np.log(c) / 4

    def rates(p1, p2):
        """The parts of the BSSN rates that hold a derivative of phi, for a metric diagonal in x with gt_yy = gt_zz."""
        gam, gam_y = d1(gx) / gx / 2, -d1(gy) / gx / 2
        xx, yy = a * (-2 * (p2 - gam * p1) + 4 * p1**2) + 4 * p1 * d1(a), a * 2 * gam_y * p1
        t = (xx / gx + 2 * yy / gy) / 3
        return {"At_xx": c * (xx - gx * t), "At_yy": c * (yy - gy * t), "K_hat": -2 * c / gx * p1 * d1(a), "Gamt_x": 12 * a * s["At_xx"] / gx**2 * p1}

    by_chi, by_phi = rates(-d1(c) / c / 4, -(d2(c) / c - (d1(c) / c)**2) / 4), rates(d1(phi), d2(phi))
    print("\n(Roemer - known) / dt after one step: largest; expected from differences of chi instead of phi; best factor and what it leaves")
    for form in ("bssn", "z4c"):
        x = load(f"{folder}/{form}/000001.state")
        for n in by_chi:
            y, e = (x[n] - k[n]) / dt, by_chi[n] - by_phi[n]
            m, left = share(e, y)
            print(f"  {form:4} {n:7} {np.abs(y).max():.2e} {np.abs(e).max():.2e}  {m:.3f} {left:.3f}")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
