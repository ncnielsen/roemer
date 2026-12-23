#!/usr/bin/env python3
"""E_rad of a head-on collision from the Psi4 modes of a `waves` observer, for a run that starts with junk radiation.

    python3 radiated_energy.py RUN.h5 M

E = 1/(16 pi) int dt sum_lm |int r psi4_lm dt'|^2, the outer integral from t0 = r + 40 M (Helfer et al., arXiv:2108.11995, Sec. 4.3).
The inner integral's constant is not fixed by the data; three choices are printed: integrated from t = 0; zero at t0; zero mean over the last
30 units. (`roemer waves` integrates by dividing by frequency above a cut-off, made for binaries, over the whole series,
junk included, and is not used here.) Needs numpy and h5py.
"""
import sys

import h5py
import numpy as np


def cumulative(t, y):
    return np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(t))])


w, M = h5py.File(sys.argv[1])["waves"], float(sys.argv[2])
t = w["t"][...]
names = [n[:-3] for n in w if n.endswith("_re")]
for r in sorted({int(n.split("_")[0][1:]) for n in names}):
    k = np.searchsorted(t, r + 40 * M)
    row = []
    for label in ("from 0", "zero at t0", "zero at the end"):
        e = 0.0
        for n in (n for n in names if n.startswith(f"r{r}_")):
            news = cumulative(t, r * (w[n + "_re"][...] + 1j * w[n + "_im"][...]))[k:]
            news = news - (0 if label == "from 0" else news[0] if label == "zero at t0" else news[-30:].mean())
            e += cumulative(t[k:], abs(news) ** 2)[-1] / (16 * np.pi)
        row.append(f"{label} {e / M:.3e}")
    print(f"r = {r}: E_rad / M: " + ", ".join(row))
