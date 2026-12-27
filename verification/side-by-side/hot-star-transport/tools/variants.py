#!/usr/bin/env python3
"""The leakages with one choice changed, against the transports: variants.py HOT_STAR_FOLDER [name=nu_e,anti,nu_x ...]. L in 1e52 erg/s with alpha^2, at the finest grid (../PLAN.md, section 4, 'beside it')."""
import sys
import numpy as np
F, h = sys.argv[1], "0.001172_0"; LEN = 147662.5
s = np.loadtxt(f"{F}/star/{h}.txt", skiprows=1); s = s[s[:, 3] > 1e6]; n = len(s); r, g = np.loadtxt(f"{F}/roemer/{h}.txt")[:n], np.loadtxt(f"{F}/gr1d/{h}.txt")[:n]
w = (4 * np.pi / 3 * (s[:, 1] ** 3 - s[:, 0] ** 3) * LEN ** 3 * s[:, 7] * s[:, 6] ** 2 * 1.602176634e-6 / 1e52)[:, None]
fr, dr = r[:, 10:13], 1 / np.maximum(1 / r[:, 4:7] - 1 / r[:, 10:13], 1e-300); fg, dg = g[:, 10:13], g[:, 13:16]
L = lambda f, d: (w * f / (1 + f / d)).sum(0)
tau, k = r[:, 19:22], r[:, 25:28]; ds = ((s[:, 1] - s[:, 0]) * s[:, 7])[:, None]; out = lambda a: a[::-1].cumsum(0)[::-1]
Ds = out(ds); X2 = (out(k * ds) / out(k * ds / s[:, 7:8])) ** 2; x = np.linspace(1e-4, 60, 6000); F_ = lambda m: (x ** m / (np.exp(x) + 1)).sum(); S = F_(5) * F_(1) / F_(3) ** 2
rows = {"Roemer": L(fr, dr), "Roemer, 3 for 6": L(fr, 2 * dr), "Roemer, length of the path (Ruffert A21, 3)": L(fr, dr * 2 * tau / (k * Ds)), "Roemer, length of the path, 6": L(fr, dr * tau / (k * Ds)),
        "Roemer, spectrum integrated (eta = 0)": L(fr, dr * S), "GR1D": L(fg, dg), "GR1D, proper length": L(fg, dg / X2), "free emission alone, Roemer": L(fr, np.inf)}
T = {a.split("=")[0]: np.array([float(q) for q in a.split("=")[1].split(",")]) for a in sys.argv[2:]}
print(f"spectrum factor F5 F1 / F3^2 = {S:.3f}; proper length squared at the edge of the light {X2[-100, 0]:.3f}")
for name, v in rows.items(): print(f"{name:46s} " + " ".join(f"{q:8.2f}" for q in v) + "".join(f" | over {t}: " + " ".join(f"{q:5.2f}" for q in v / u) for t, u in T.items()))
