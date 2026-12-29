#!/usr/bin/env python3
"""The figure of the long comparison (../PLAN.md, section 6): figure.py, reads ../results/{B2,R1,R2}.txt, writes ../results/long.png"""
import os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../results/")
S = {"Einstein Toolkit, 0.024": ("B2.txt", "#eb6834", "-", 3, 4), "Roemer, 0.024": ("R1.txt", "#2a78d6", "-", 2, 3), "Roemer, 0.016": ("R2.txt", "#2a78d6", (0, (5, 2)), 2, 3)}
fig, ax = plt.subplots(3, 1, figsize=(8.4, 9), sharex=True, gridspec_kw=dict(height_ratios=[1.5, 1, 1]))
for n, (f, c, ls, m, j) in S.items():
    d = np.loadtxt(D + f); kw = dict(color=c, ls=ls, lw=1.8, label=n)
    ax[0].semilogy(d[:, 0], d[:, 1], **kw); ax[1].plot(d[:, 0], d[:, m], **kw); ax[2].plot(d[:, 0], 100 * (d[:, j] / 0.84 - 1), **kw)
for lo, hi in ((200, 250), (350, 400)): ax[0].axvspan(lo, hi, color="#8a8a85", alpha=0.13, lw=0)
ax[0].set_ylim(3e-5, 1e-3); ax[1].set_ylim(0.8845, 0.889)
ax[0].set_title("Constraint error H, rms over 1.5 < r < 2.4 (grey: the two spans of the rule)", loc="left", fontsize=10)
ax[1].set_title("Irreducible mass of the hole", loc="left", fontsize=10); ax[2].set_title("Spin J of the hole, departure from 0.84 in per cent (Toolkit: rotation about z; Roemer: approximate Killing vector)", loc="left", fontsize=10)
ax[2].set_xlabel("time, in units of the hole's mass"); ax[2].set_xlim(0, 400); ax[0].legend(frameon=False, fontsize=9, loc="upper left", ncol=3)
for a in ax:
    a.grid(color="#e4e3de", lw=0.6); a.set_axisbelow(True); a.tick_params(length=0, labelsize=9)
    for s in a.spines.values(): s.set_visible(False)
fig.suptitle("A black hole of spin 0.84 from the same start data in two programs", x=0.01, ha="left", fontsize=12)
fig.tight_layout(); fig.savefig(D + "long.png", dpi=130)
