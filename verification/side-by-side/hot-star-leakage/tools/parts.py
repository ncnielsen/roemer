#!/usr/bin/env python3
"""Where the two codes part at the finest grid: parts.py FOLDER. L of nu_e, anti-nu_e, nu_x (alpha^2, 1e52 erg/s) with the free emission of one code and the diffusion of the other; and the ratios Roemer / GR1D of both by density."""
import sys, glob, os
import numpy as np
F = sys.argv[1]; h = min((os.path.basename(p).split("_")[0] for p in glob.glob(F + "/gr1d/*.txt")), key=float)
s = np.loadtxt(f"{F}/star/{h}_0.txt", skiprows=1); s = s[s[:, 3] > 1e6]; n = len(s)
r, g = np.loadtxt(f"{F}/roemer/{h}_0.txt")[:n], np.loadtxt(f"{F}/gr1d/{h}_0.txt")[:n]
w = (4 * np.pi / 3 * (s[:, 1] ** 3 - s[:, 0] ** 3) * 147662.5 ** 3 * s[:, 7] * s[:, 6] ** 2 * 1.602176634e-6 / 1e52)[:, None]
fr, dr = r[:, 10:13], 1 / np.maximum(1 / r[:, 4:7] - 1 / r[:, 10:13], 1e-300); fg, dg = g[:, 10:13], g[:, 13:16]
L = lambda f, d: (w * f / (1 + f / d)).sum(0)
for t, f, d in (("free Roemer, diffusion Roemer", fr, dr), ("free GR1D, diffusion Roemer", fg, dr), ("free Roemer, diffusion GR1D", fr, dg), ("free GR1D, diffusion GR1D", fg, dg)):
    print(f"h = {h}, {t}: " + " ".join(f"{x:.3f}" for x in L(f, d)))
q = r[:, 4:7] * w; c = q[::-1].cumsum(0)[::-1] / q.sum(0); G = g[:, 4:7] * w; C = G[::-1].cumsum(0)[::-1] / G.sum(0)
print("log rho | r | tau(energy) Roemer | tau(energy) GR1D | free R/G | diffusion R/G | share of L from outside here, Roemer | GR1D")
for x in np.arange(10, 14.01, .5):
    i = int(np.argmin(abs(np.log10(s[:, 3]) - x) + (s[:, 2] < 5) * 9)); v = lambda a: " ".join(f"{y:9.3g}" for y in a)
    print(f"{x:.1f} | {s[i, 2]:.4f} | {v(r[i, 19:22])} | {v(g[i, 22:25])} | {v(fr[i] / fg[i])} | {v(dr[i] / dg[i])} | {v(c[i])} | {v(C[i])}")
