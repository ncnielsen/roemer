#!/usr/bin/env python3
"""compare.py A B: every quantity of dump.rs in the folders A and B, in the order in which they are computed.

For each: how many numbers differ in any bit, the largest relative difference and where it is (for cells: level, radius)."""
import sys, os
import numpy as np

A, B = sys.argv[1:3]
WIDTH = dict(states=3, thermo=2, composition=5, cold_ye=1, cold_p_eps=2, shift=1, tov_mass_radius=4, tov_profile=5, constants=1,
             where=4, cold_prim=5, cold_cons=5, cold_lnT=1, cold_metric=8, hot_prim=5, hot_cons=5, hot_ye=1, hot_lnT=1, hot_metric=8,
             kappa_free=6, rates_free=6, sweeps=2, tau=6, kappa=6, rates_effective=6, emission=6, volume_counted=1, luminosities=6)
PER_CELL = tuple("cold_ hot_ d3 kappa rates tau emission volume".split())


def load(d, f):
    v = np.fromfile(os.path.join(d, f), "<f8")
    key = max((k for k in WIDTH if f[:-4].endswith(k)), key=len)
    return v.reshape(-1, WIDTH[key])


files = sorted(os.listdir(A), key=lambda f: (f.split("_")[0] if f[0] == "g" else "", f))
print(f"{'quantity':26} {'numbers':>9} {'differ':>8} {'largest relative difference':>28}  where")
for f in files:
    a, b = load(A, f), load(B, f)
    if a.shape != b.shape:
        print(f"{f[:-4]:26} shapes {a.shape} {b.shape}")
        continue
    d = a != b
    d &= ~(np.isnan(a) & np.isnan(b))
    line = f"{f[:-4]:26} {a.size:9d} {int(d.sum()):8d}"
    if d.any():
        with np.errstate(all="ignore"):
            r = np.where(d, np.abs(a - b) / np.maximum(np.abs(a), np.abs(b)), 0)
        i, j = np.unravel_index(np.argmax(r), r.shape)
        line += f" {r[i, j]:28.3e}  component {j}: {a[i, j]:.6e} -> {b[i, j]:.6e}"
        if f[0] == "g" and f[:3] not in ("",) and any(p in f for p in PER_CELL):
            w = load(A, f[:3] + "d0_where.f64")
            line += f"; h = {w[i, 3]:g}, r = {np.sqrt((w[i, :3] ** 2).sum()):.3f}; {int(d.any(axis=1).sum())} cells"
    print(line)
