#!/usr/bin/env python3
"""Tables of the lost-mass runs (../PLAN.md): tables.py FOLDER [T]. Changes in % of the initial rest mass at time T (default 100)."""
import glob
import os
import sys
import h5py
import numpy as np

R = "4 6 7 7.5 8 8.5 9 10 12 inf".split()
D, T = sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 100.0


def bud(n):
    return np.loadtxt(f"{D}/{n}.bud", ndmin=2)


def at(a):
    return a[np.argmin(abs(a[:, 0] - T))]


tools = sorted(os.path.basename(f)[:-4] for f in glob.glob(D + "/t-*.bud"))
print(f"The tool, t = {T}\nrun              t     dM%      flux%     floor%    tau%      other%    cells floor/tau/other  largest D floor/tau/other")
for n in tools:
    a = bud(n)
    r, m = at(a), a[0, 1]
    p = 100 / m
    print(f"{n:15s} {r[0]:5.0f} {p*(r[1]-m):9.4f} {p*r[2]:9.5f} {p*r[3]:9.4f} {p*r[4]:9.4f} {p*r[5]:9.4f}  {r[6]:.2e} {r[7]:.2e} {r[8]:.2e}  {r[9]:.1e} {r[10]:.1e} {r[11]:.1e}")
print("\nBy shells of the radius (outer radius of each; %): the reset (all paths) and the change during the fluxes\n" + " " * 21 + "".join(f"{x:>9s}" for x in R))
for n in tools:
    a = bud(n)
    r, p = at(a), 100 / a[0, 1]
    s = r[12:].reshape(5, 10)
    print(f"{n:15s} reset" + "".join(f"{p*x:9.4f}" for x in s[2:].sum(0)) + f"\n{'':15s} flux " + "".join(f"{p*x:9.4f}" for x in s[1]))
print("\nThe program\nrun              t     dM%      budget")
for f in sorted(glob.glob(D + "/[pr]-*.h5")):
    n = os.path.basename(f)[:-3]
    h = h5py.File(f)
    t, m = h["fluid/t"][:], h["fluid/rest_mass"][:]
    i = np.argmin(abs(t - T))
    line = f"{n:15s} {t[i]:5.0f} {100*(m[i]/m[0]-1):9.4f}  "
    if "fluid_interventions" in h:
        g = h["fluid_interventions"]
        s = g["t"][:] <= T + 1e-6
        for k in g:
            v = g[k][:][s].sum()
            if (k.endswith("_mass") and k != "rest_mass" or k in ("outflow", "remainder")) and v != 0:
                line += f"{k} {100*v/m[0]:+.5f}  "
            if k.endswith("_cells") and v:
                line += f"{k} {v:.2e}  "
    q = f"{D}/t-{n[2:]}.bud"
    if n[0] == "p" and os.path.exists(q):
        b = bud("t-" + n[2:])
        k = min(len(b), len(m))
        line += f"largest difference from the tool: {np.abs(b[:k,1]/m[:k]-1).max():.1e} ({k} rows)"
    print(line)
