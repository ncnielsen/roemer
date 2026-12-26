#!/usr/bin/env python3
"""The other code's waveform at infinity in the form of `roemer cce`, so that the blind binary's judge reads it: as_ours.py CharacteristicExtractReduction.h5 OUT.h5

News and strain, l = 2 to 8, as they are; the same conventions (side-by-side/waves-at-infinity), only written on even steps of 0.2, which the judge's differences do not need but its files have."""
import sys

import h5py
import numpy as np

with h5py.File(sys.argv[1]) as f, h5py.File(sys.argv[2], "w") as o:
    g = f[next(k for k in f if k.startswith("Spectre"))]
    for name, theirs in (("news", "News"), ("strain", "Strain")):
        y = g[theirs][:]
        u = np.arange(y[0, 0], y[-1, 0], 0.2)
        q = o.create_group(name)
        q["u"] = u
        for l in range(2, 9):
            for m in range(-l, l + 1):
                k = 1 + 2 * (l * l + l + m)
                q[f"l{l}m{m}_re"], q[f"l{l}m{m}_im"] = np.interp(u, y[:, 0], y[:, k]), np.interp(u, y[:, 0], y[:, k + 1])
