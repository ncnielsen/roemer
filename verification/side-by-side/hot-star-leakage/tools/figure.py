#!/usr/bin/env python3
"""results/hot_star.png: the luminosity against the spacing, and by radius at the finest one. figure.py FOLDER"""
import contextlib, io, os, runpy, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
with contextlib.redirect_stdout(io.StringIO()):
    j = runpy.run_path(os.path.join(here, "judge.py"))
M, hs, read, F = (j[k] for k in ("M", "hs", "read", "F")); x = np.array([float(h) for h in hs])
col, names = ("#2a78d6", "#eb6834", "#1baf7a"), ("νₑ", "ν̄ₑ", "ν_x (four)")
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4), constrained_layout=True)
for code, ls, n in (("roemer", "-", "Roemer"), ("gr1d", "--", "GR1D")):
    for k in range(3):
        ax[0].loglog(x, [M[code][h]["L2"][k] / 1e52 for h in hs], ls, color=col[k], lw=2, marker="o", ms=4, label=f"{n}, {names[k]}")
    h = hs[-1]; s = np.loadtxt(f"{F}/star/{h}_0.txt", skiprows=1); s = s[s[:, 3] > 1e6]; d = np.loadtxt(f"{F}/{code}/{h}_0.txt")[:len(s)]
    q = d[:, 4:7] * ((s[:, 1] ** 3 - s[:, 0] ** 3) * s[:, 7] * s[:, 6] ** 2)[:, None]
    for k in range(3): ax[1].plot(s[:, 1], q[:, k].cumsum() / q[:, k].sum(), ls, color=col[k], lw=2)
ax[0].invert_xaxis(); ax[0].axvspan(.3, .6, color="#e1e0d9", alpha=.6, lw=0); ax[0].text(.42, 14, "our test's\ngrids", ha="center", fontsize=8, color="#52514e")
ax[0].set_xlabel("spacing (GM☉/c² = 1.48 km), finer to the right"); ax[0].set_ylabel("luminosity (10⁵² erg/s), mean over the place of the edge"); ax[0].legend(frameon=False, fontsize=8)
ax[1].set_xlim(7.9, 8.45); ax[1].set_xlabel("radius"); ax[1].set_ylabel("share of the light from inside this radius, finest grid")
for r, t in ((8.0744, "10¹⁴"), (8.1916, "10¹³"), (8.2245, "10¹²"), (8.3369, "10¹¹")): ax[1].axvline(r, color="#c3c2b7", lw=1); ax[1].text(r, 1.02, t, ha="center", fontsize=8, color="#52514e")
ax[1].text(7.905, 1.02, "g/cm³:", fontsize=8, color="#52514e")
for a in ax: a.spines[["top", "right"]].set_visible(False)
fig.savefig(os.path.join(here, "..", "results", "hot_star.png"), dpi=140)
