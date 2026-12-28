#!/usr/bin/env python3
"""Roemer's runs in the plan's quantities (../PLAN.md, sections 5 and 6): ours.py RUN.h5 [...]
Geometric means of H_rms over four spans, g = ln(mean of 350 to 400 / mean of 200 to 250), and M_irr and J of the horizon at the start, at t = 200 and at the end."""
import sys
import h5py, numpy as np

for p in sys.argv[1:]:
    f = h5py.File(p); c = f["constraints"]; t, H = c["t"][:], c["H_rms"][:]; m = lambda a, b: np.exp(np.log(H[(t >= a) & (t <= b)]).mean())
    if t[-1] < 399: print(p, "ends at", t[-1]); continue
    print(p.split("/")[-1], "H at t = 0 %.4e; means 50-100, 200-250, 300-350, 350-400 (1e-4): %.3f %.3f %.3f %.3f; g = %.3f" % (H[0], *(1e4 * m(a, b) for a, b in ((50, 100), (200, 250), (300, 350), (350, 400))), np.log(m(350, 400) / m(200, 250))))
    for k in sorted(k for k in f if k.startswith("horizon")):
        h = f[k]; i = [0, int(np.argmin(abs(h["t"][:] - 200))), -1]; print("  ", k, "M_irr", *np.round(h["M_irr"][:][i], 6), "J", *np.round(h["J_akv"][:][i], 6), "worst residual %.2g" % np.nanmax(abs(h["residual"][:])))
