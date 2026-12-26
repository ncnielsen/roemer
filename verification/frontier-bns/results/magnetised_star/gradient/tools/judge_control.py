#!/usr/bin/env python3
"""The control of the two binaries, judged by "The control" in ../PLAN.md (needs h5py).

    judge_control.py BINARY_gradient.h5 BINARY_extrapolate.h5 BINARY_control.h5"""
import sys

import h5py
import numpy as np

FACTOR, UNTIL = 2.0, 1360.0


def largest(a, b, group, name, until):
    with h5py.File(a) as f, h5py.File(b) as g:
        ta, x, tb, y = f[group]["t"][:], f[group][name][:], g[group]["t"][:], g[group][name][:]
    m = min(len(ta), len(tb))
    assert np.allclose(ta[:m], tb[:m]), "the outputs are not at the same times"
    assert ta[-1] >= 1600.0 - 1e-6 and tb[-1] >= 1600.0 - 1e-6, "a run does not reach t = 1600: nothing is concluded"
    s = ta[:m] <= until + 1e-6
    return float(abs(x[:m][s] / y[:m][s] - 1).max())


if __name__ == "__main__":
    new, old, control = sys.argv[1:]
    good = True
    for group, name in (("magnetic", "E_mag"), ("magnetic", "B_max"), ("fluid", "rest_mass"), ("fluid", "rho_max")):
        edges = largest(new, old, group, name, 1600.0)
        spread = largest(control, old, group, name, UNTIL)
        ok = edges <= FACTOR * spread
        good &= ok
        print(f"{'met    ' if ok else 'NOT MET'}  {name:9s}: edges {edges:.2e}, spread to t = {UNTIL:.0f} {spread:.2e} (to 1600: {largest(control, old, group, name, 1600.0):.2e}), ratio {edges / spread:.2f} (<= {FACTOR:.0f})")
    print("PASS" if good else "FAIL")
    sys.exit(0 if good else 1)
