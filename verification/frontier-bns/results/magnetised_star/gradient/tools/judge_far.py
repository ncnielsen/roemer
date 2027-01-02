#!/usr/bin/env python3
"""The binary with its edge at 256, judged by "The edge twice as far away" in ../PLAN.md. Committed before its runs (needs h5py).

    judge_far.py FAR_gradient.h5 FAR_extrapolate.h5 NEAR_gradient.h5 NEAR_extrapolate.h5 NEAR_control.h5"""
import sys

import h5py
import numpy as np

QUANTITIES = (("magnetic", "E_mag"), ("magnetic", "B_max"), ("fluid", "rest_mass"), ("fluid", "rho_max"))
AGE_FROM, FACTOR, NEARER, END = 1e-10, 2.0, 2.0, 1600.0


def difference(a, b, group, name):
    """(t, |a/b - 1|) at every output."""
    with h5py.File(a) as f, h5py.File(b) as g:
        ta, x, tb, y = f[group]["t"][:], f[group][name][:], g[group]["t"][:], g[group][name][:]
    m = min(len(ta), len(tb))
    assert np.allclose(ta[:m], tb[:m]), "the outputs are not at the same times"
    assert ta[-1] >= END - 1e-6 and tb[-1] >= END - 1e-6, "a run does not reach t = 1600: nothing is concluded"
    return ta[:m], abs(x[:m] / y[:m] - 1)


def parted(a, b):
    """The first output at which E_mag differs by 1e-10 or more; None if it never does."""
    t, d = difference(a, b, "magnetic", "E_mag")
    return float(t[d >= AGE_FROM][0]) if (d >= AGE_FROM).any() else None


def part_a(far_g, far_e, near_e, control):
    start = parted(far_g, far_e)
    if start is None:
        print("A: with the edge at 256 the two edges never part by 1e-10: met")
        return True
    begin = parted(control, near_e)
    until = begin + END - start
    print(f"A: the edges part at t = {start:.0f}, the control at {begin:.0f}; the spread is taken to t = {until:.0f}")
    good = True
    for group, name in QUANTITIES:
        edges = float(difference(far_g, far_e, group, name)[1].max())
        t, d = difference(control, near_e, group, name)
        spread = float(d[t <= until + 1e-6].max())
        ok = edges <= FACTOR * spread
        good &= ok
        print(f"{'met    ' if ok else 'NOT MET'}  {name:9s}: edges {edges:.2e}, spread {spread:.2e}, ratio {edges / spread:.2f} (<= {FACTOR:.0f})")
    return good


def part_b(far, near_g, near_e):
    """Which of the near edges is nearer to both far runs, in E_mag and in B_max."""
    votes = []
    for group, name in QUANTITIES[:2]:
        for run in far:
            g, e = (float(difference(n, run, group, name)[1].max()) for n in (near_g, near_e))
            vote = "gradient" if e >= NEARER * g else "extrapolate" if g >= NEARER * e else "neither"
            votes.append(vote)
            print(f"B: {name:5s} against {run.split('/')[-1]}: gradient {g:.2e}, extrapolate {e:.2e}: {vote}")
    return votes[0] if len(set(votes)) == 1 and votes[0] != "neither" else "not decided"


if __name__ == "__main__":
    far_g, far_e, near_g, near_e, control = sys.argv[1:]
    print("A:", "MET" if part_a(far_g, far_e, near_e, control) else "MISSED")
    print("B:", part_b((far_g, far_e), near_g, near_e))
