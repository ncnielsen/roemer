"""The existing runs and what every analysis here needs: strain, frequency, tracks. Paths under ~/runs (read only)."""
import os, sys
import h5py, numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../tools"))
from common import MADM, MBIN, TSUN, OMEGA_INIT, psi4, rstar, ffi, phase, peak
B = os.path.expanduser("~/runs/")
RUNS = {"n64": B + "series/n64/bns_g2_45km_n64.h5", "n64kd": B + "kd_n64/bns_g2_45km_n64.h5", "n96": B + "bns_n96_a100/bns_g2_45km_n96.h5",
        "n128": B + "bns_n128_h100/bns_g2_45km_n128.h5", "n64ko01": B + "bns_n64_ko01_failed/bns_g2_45km_n64.h5"}
MS = TSUN * 1e3                       # ms per solar mass
HZ = 1 / (2 * np.pi * TSUN)           # Hz per (rad / solar mass)


def path(name): return RUNS.get(name, name)


def strain(name, r=400.0, cut=0.75, end=2800.0, ramp=150.0, m_r=MADM, coord=False, l=2, m=2):
    """u, R h_lm (complex) with the plan's ramp at the end; m_r: the mass in r*; coord: r* from the coordinate radius."""
    with h5py.File(path(name), "r") as f: t, p = psi4(f, r, l, m)
    k = t <= end; t, p = t[k], p[k] * (0.5 - 0.5 * np.cos(np.pi * np.clip((t[k][-1] - t[k]) / ramp, 0, 1)))
    t, h = ffi(t, p, cut * OMEGA_INIT * (m / 2 if m else 1))
    R, rs = rstar(r, m_r)
    if coord: R, rs = r, r + 2 * m_r * np.log(r / (2 * m_r) - 1)
    return t - rs, R * h


def merger(u, h, lo=1000, hi=2200):
    um, am = peak(u, np.abs(h), lo, hi)
    return um, am, CubicSpline(u, phase(h)).derivative()(um)


def tracks(name):
    with h5py.File(path(name), "r") as f:
        g = {k: f["track"][k][:] for k in ("t", "x1", "x2", "y1", "y2")}
    dx, dy = g["x2"] - g["x1"], g["y2"] - g["y1"]
    return g["t"], np.hypot(dx, dy), np.unwrap(np.arctan2(dy, dx))


def series(name, group, *keys):
    with h5py.File(path(name), "r") as f: return [f[group][k][:] for k in ("t",) + keys]
