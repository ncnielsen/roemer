#!/usr/bin/env python3
"""The centre of the hole in CCZ4, both codes (../PLAN.md, section 10): centre.py TOOLKIT_RUN ROEMER_RUN.h5
Per output: t, the lapse at the point r = 0 and at the point where it is least on the finest level, chi = det(g)^(-1/3) at r = 0, and M_irr. The Toolkit's NaN are marked as such (its lapse is printed as 0 there)."""
import glob, os, re, sys
import h5py, numpy as np

F, O = sys.argv[1:3]
V = {}
for v in ("alp", "gxx", "gxy", "gxz", "gyy", "gyz", "gzz"):
    f = h5py.File(f"{F}/{v}.h5")
    for k in f:
        if m := re.search(r"it=(\d+) tl=0(?: m=0)? rl=8", k): V.setdefault(int(m[1]), {})[v] = f[k]
irr = {int(q[0]): float(q[26]) for q in (l.split() for l in open(F + "/BH_diagnostics.ah1.gp") if l[0] != "#")}
print("# Toolkit\n# t lapse(r=0) least_lapse chi(r=0) M_irr")
for it in sorted(V):
    d = V[it]; a = d["alp"]; c = tuple(int(round(-a.attrs["origin"][2 - i] / a.attrs["delta"][0])) for i in range(3)); g = np.array([[d["g" + "".join(sorted(p + q))][c] for q in "xyz"] for p in "xyz"])
    if not np.isfinite(d["gxx"][()]).all(): print(f"{a.attrs['time']:.3f} not finite: {np.mean(~np.isfinite(d['gxx'][()])):.0%} of the finest level"); continue
    print(f"{a.attrs['time']:.3f} {a[c]:.3e} {a[()].min():.3e} {np.linalg.det(g) ** (-1 / 3):.3e} {irr.get(it, np.nan):.5f}")
f = h5py.File(O); n = [k for k in f if k.startswith("horizon")]; h = f[n[0]]; print("# Roemer, horizon from", n[0], "\n# t lapse(r=0) least_lapse chi(r=0) M_irr")
for p in sorted(glob.glob(O[:-3] + "_fields/*.h5"))[: int(sys.argv[3]) if len(sys.argv) > 3 else 12]:
    with h5py.File(p) as q:
        t = q.attrs["time"]; b = q["level9_box1"]; A = b["alpha"][:, 0]; i = int(np.argmin(abs(h["t"][:] - t))); print(f"{t:.3f} {A[32, 32]:.3e} {A.min():.3e} {b['chi'][32, 0, 32]:.3e} {h['M_irr'][i]:.5f}")
