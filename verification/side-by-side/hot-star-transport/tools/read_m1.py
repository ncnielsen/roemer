#!/usr/bin/env python3
"""Luminosity at infinity of transport M: read_m1.py RUN... (../PLAN.md, section 3). The program prints 4 pi r^2 times H^r, the flux's component along r, that is the local observer's flux over sqrt(g_rr). The light at infinity, alpha^2 4 pi r^2 F, is therefore alpha times the print outside the star (sqrt(g_rr) = 1 / alpha); it must be the same at every radius, and is read at five."""
import sys, re
import numpy as np
L = 147662.5
def last(p):
    B = re.split(r'"Time\s*=', open(p).read())[1:]; t = float(B[-1].split("\n")[0]); return t, np.array([[float(q) for q in l.split()] for l in B[-1].split("\n")[1:] if len(l.split()) == 2])
for run in sys.argv[1:]:
    D = np.loadtxt(run + "/out/M1_flux_lum_fluid.dat"); lab = np.loadtxt(run + "/out/M1_flux_lum.dat"); t, a = last(run + "/out/alpha.xg"); print(f"{run.rstrip('/').split('/')[-1]}: end {D[-1, 0] * 1e3:.3f} ms; lapse at r = 22: {np.interp(22 * L, *a.T):.4f}, vacuum {np.sqrt(1 - 2 * 1.5 / 22):.4f}; at 8.43: {np.interp(8.4336 * L, *a.T):.4f}")
    a22 = np.interp(22 * L, *a.T)
    m = D[:, 0] > .8 * D[-1, 0]; e = np.loadtxt(run + "/out/M1_flux_aveenergy_fluid.dat")
    for j, n in enumerate(("nue", "anue", "nux")):
        t, f = last(run + f"/out/M1_{n}_luminosity_fluid_rad.xg"); c = [np.interp(q * L, *f.T) * np.interp(q * L, *a.T) / 1e52 for q in (9, 10, 12, 16, 22)]
        v = D[m, 1 + j]; print(f"  {n:5s} L at infinity {v.mean() * a22 / 1e52:.3f}, change over the last fifth {np.ptp(v) / v.mean():.2%}, half against half {v[len(v) // 2:].mean() / v[:len(v) // 2].mean() - 1:+.2%}; at 9, 10, 12, 16, 22: " + " ".join(f"{q:.3f}" for q in c) + f"; mean energy at infinity {e[-1, 1 + j] * a22:.1f} MeV")
