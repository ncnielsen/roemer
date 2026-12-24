#!/usr/bin/env python3
"""The migrating star with threshold 1 against 100 (../PLAN_threshold.md): judge_threshold.py DEFAULT.h5 THR1.h5 [DEFAULT50.h5]"""
import sys

import h5py
import numpy as np

G = 4.92549e-3  # ms per solar mass
PATHS = ("floor_mass", "tau_nonpositive_mass", "reset_below_mass", "cold_mass", "momentum_cap_mass", "outflow", "regrid")


def read(path):
    f = h5py.File(path)
    if "fluid_interventions" not in f or "fluid" not in f:
        sys.exit(f"{path}: no budget")
    return {k: f["fluid"][k][:] for k in f["fluid"]}, {k: f["fluid_interventions"][k][:] for k in f["fluid_interventions"]}, {k: f["constraints"][k][:] for k in ("t", "H_rms", "M_rms")}


def maxima(f):
    """As tools/judge_second.py of the soft checks."""
    t, r = f["t"] * G, f["rho_c"] / f["rho_c"][0]
    m = []
    for i in range(1, len(t) - 1):
        w = abs(t - t[i]) < 0.3
        if t[i] > 0.6 and r[i] == r[w].max():
            c = np.polyfit(t[i - 1:i + 2] - t[i], r[i - 1:i + 2], 2)
            m.append((t[i] - c[1] / (2 * c[0]), r[i] - c[1] ** 2 / (4 * c[0])))
    return np.array(m[:4])


a, b = read(sys.argv[1]), read(sys.argv[2])
if len(sys.argv) > 3:
    c = read(sys.argv[3])[0]
    n = len(c["t"])
    same = all(np.array_equal(c[k], a[0][k][:n]) for k in c)
    print("the default repeated to t =", c["t"][-1], ": the same digits" if same else "OTHER DIGITS: the old default run is not the partner; not judged")
    if not same:
        sys.exit(2)
share = []
for name, (f, q, h) in (("threshold 100", a), ("threshold 1", b)):
    M = f["rest_mass"][0]
    p = {k: float(np.nansum(q[k])) / M * 100 for k in PATHS}
    share.append(p)
    print(f"{name}: to t = {f['t'][-1]:.0f}, rest mass {100 * (f['rest_mass'][-1] / M - 1):+.3f} %; " + ", ".join(f"{k} {v:+.4f}" for k, v in p.items()) + f"; mean H_rms {np.nanmean(h['H_rms']):.3e}, M_rms {np.nanmean(h['M_rms']):.3e}")
x = share[1]["floor_mass"] / share[0]["floor_mass"]
print(f"JUDGED (1): floor loss with threshold 1 / with 100 = {x:.3f}:", "the cut-off is the cause (at most 0.2)" if x <= 0.2 else "it is not (0.5 or more)" if x >= 0.5 else "in part")
bad = []
if b[0]["t"][-1] < 899 or not all(np.isfinite(v).all() for v in b[0].values()):
    bad.append("does not reach t = 900 with finite values")
bad += [f"{k} takes {share[1][k]:.3f} %" for k in PATHS[1:5] if abs(share[1][k]) > 0.05 and abs(share[1][k]) > 1.25 * abs(share[0][k])]
bad += [f"mean {k} {np.nanmean(b[2][k]) / np.nanmean(a[2][k]):.2f} times" for k in ("H_rms", "M_rms") if np.nanmean(b[2][k]) > 1.25 * np.nanmean(a[2][k])]
print("JUDGED (2), clearly worse:", "; ".join(bad) if bad else "nothing")
u, v = maxima(a[0]), maxima(b[0])
if len(v) == 4:
    print("reported: heights", u[:, 1].round(3), "->", v[:, 1].round(3), " intervals (ms)", np.diff(u[:, 0]).round(3), "->", np.diff(v[:, 0]).round(3))
