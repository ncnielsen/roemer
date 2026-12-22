#!/usr/bin/env python3
"""The merger time of a run whose record ends soon after the merger.

gate_check.py finds the largest |R h22| by fixed-frequency integration, whose result is wrong near a record's end: it leaves
out the last 300 M and extrapolates over every radius, so it needs about 600 M after the merger. This tool uses a local
strain amplitude instead, |R psi4_22| / omega^2 with omega the rate of the phase, on one sphere, which does not know where
the record ends. On the two coarse runs it gives the same time whether the record ends 80 M or 850 M after the merger, and
lies 11 and 21 M before the gate tool's value on the same sphere (r = 100): OFFSET = 16 +- 10 M corrects for that.
Several files are joined in time (a run and its continuation).

    merger_time_short.py FILE.h5 [FILE2.h5 ...] [--cut T] [--radius 100]
"""
import argparse
import importlib.util
import os

import h5py
import numpy as np

spec = importlib.util.spec_from_file_location("gate_check", os.path.join(os.path.dirname(os.path.abspath(__file__)), "gate_check.py"))
gc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gc)
OFFSET, OFFSET_ERR = 16.0, 10.0
DT = 8.0
U_MIN = 1500.0      # after the junk radiation
OMEGA_MIN = 0.03    # below it the amplitude over omega^2 means nothing


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("files", nargs="+")
    ap.add_argument("--cut", type=float, default=None, help="use the record only up to this t")
    ap.add_argument("--radius", type=float, default=100.0)
    ap.add_argument("--mass", type=float, default=2.67504)
    a = ap.parse_args()
    parts = [gc.series(h5py.File(f, "r"), "waves") for f in a.files]
    w = parts[0]
    for p in parts[1:]:
        keep = w["t"] < p["t"][0] - 1e-9
        w = {k: np.concatenate([w[k][keep], p[k]]) for k in w if k in p}
    if a.cut is not None:
        keep = w["t"] <= a.cut
        w = {k: v[keep] for k, v in w.items()}
    t = np.arange(w["t"][0], w["t"][-1] + 0.5 * DT, DT)
    w = {k: np.interp(t, w["t"], v) for k, v in w.items()}
    ra = gc.areal(a.radius, a.mass)
    u = t - gc.tortoise(ra, a.mass)
    psi = ra * gc.mode(w, a.radius, 2, 2)
    omega = np.abs(np.gradient(np.unwrap(np.angle(psi)), DT))
    h = np.where(omega > OMEGA_MIN, np.abs(psi) / np.maximum(omega, OMEGA_MIN) ** 2, 0.0)
    s = (u > U_MIN) & (u < u[-1] - DT)
    i = np.where(s)[0][np.argmax(h[s])]
    d = 0.5 * (h[i - 1] - h[i + 1]) / (h[i - 1] - 2 * h[i] + h[i + 1])
    raw = u[i] + d * DT
    after = u[-1] - raw
    print(f"record t = {t[0]:.1f} ... {t[-1]:.1f}; r = {a.radius:g}: peak of |psi4|/omega^2 = {h[i]:.4f} at u = {raw:.1f} M, {after:.0f} M before the end")
    if after < 60.0:
        print("NO MERGER TIME: less than 60 M of record after the peak")
        return
    tm = raw + OFFSET
    print(f"merger: u_m = {tm:.0f} +- {OFFSET_ERR:.0f} M = {tm * gc.T_MS:.2f} +- {OFFSET_ERR * gc.T_MS:.2f} ms")


if __name__ == "__main__":
    main()
