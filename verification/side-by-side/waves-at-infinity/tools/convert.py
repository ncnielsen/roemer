#!/usr/bin/env python3
"""A `cce_worldtube` record of ours in the "metric modal" form of the other code's converter, nothing else changed.

    convert.py RUN.h5 SERIES OUT.h5 [T_END]        (needs h5py)

Our record holds a_lm (m >= 0, orthonormal harmonics with the usual sign, a_l-m = (-1)^m conj a_lm) of real functions: metric, shift, lapse
and radial derivatives. The other code also wants time derivatives: central differences of eighth order here (lower at the two ends)."""
import sys

import h5py
import numpy as np

run, series, out = sys.argv[1:4]
NAMES = {**{f"g{c}": f"g{c}" for c in ("xx", "xy", "xz", "yy", "yz", "zz")}, **{f"beta{c}": f"Shift{c}" for c in "xyz"}, "alpha": "Lapse"}


def weights(x):
    """Weights of the first derivative at 0 from the points x."""
    return np.linalg.solve(np.vander(x, increasing=True).T, np.eye(len(x))[1])


def d_dt(t, y):
    d = np.empty_like(y)
    n = len(t)
    for i in range(n):
        a = min(max(i - 4, 0), n - 9)
        s = slice(a, a + 9)
        h = t[a + 1] - t[a]
        d[i] = weights((t[s] - t[i]) / h) @ y[s] / h
    return d


with h5py.File(run) as f, h5py.File(out, "w") as o:
    g = f[series]
    t = g["t"][:]
    keep = t <= (float(sys.argv[4]) if len(sys.argv) > 4 else np.inf)
    t = t[keep]
    L = max(int(k.split("_l")[1].split("m")[0]) for k in g if k.startswith("alpha_l"))
    held = L
    L = max(L, int(sys.argv[5]) if len(sys.argv) > 5 else 0)      # modes above the record's own are written as zeros: the other code's converter keeps its Bondi fields up to the l of its input
    legend = ["time"] + [f"{p}({l},{m})" for l in range(L + 1) for m in range(-l, l + 1) for p in ("Re", "Im")]

    def table(name):
        y = np.zeros((len(t), 2 * (L + 1) ** 2))
        for l in range(held + 1):
            for m in range(l + 1):
                c = (g[f"{name}_l{l}m{m}_re"][:] + 1j * g[f"{name}_l{l}m{m}_im"][:])[keep]
                for mm, v in ((m, c), (-m, (-1) ** m * c.conj())):
                    k = 2 * (l * l + l + mm)
                    y[:, k], y[:, k + 1] = v.real, v.imag
        return y

    def put(name, y):
        d = o.create_dataset(name + ".dat", data=np.c_[t, y], maxshape=(None, y.shape[1] + 1), chunks=(4, y.shape[1] + 1))
        d.attrs.create("Legend", np.array(legend, dtype=object), dtype=h5py.string_dtype("ascii"))

    for ours, theirs in NAMES.items():
        y = table(ours)
        put(theirs, y)
        put("Dt" + theirs, d_dt(t, y))
        put("Dr" + theirs, table("dr_" + ours))
print(f"{len(t)} times, l to {L}")
