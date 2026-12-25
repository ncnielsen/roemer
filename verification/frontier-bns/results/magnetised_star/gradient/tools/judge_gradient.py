#!/usr/bin/env python3
"""The new outer edge of A on a card and in a binary, judged by ../PLAN.md. Committed before its runs (needs h5py).

    judge_gradient.py card   ONE_gradient ONE_extrapolate TWO_gradient TWO_extrapolate PROCESSOR.csv
    judge_gradient.py binary BINARY_gradient BINARY_extrapolate

A run is given by its path without the ending: PATH.h5 and PATH_fields/*.h5."""
import glob
import sys

import h5py
import numpy as np

R_STAR = 6.419  # isotropic radius of the blind star


def series(run, group, *names):
    with h5py.File(run + ".h5") as f:
        return [f[group][n][:] for n in names]


def boxes(run):
    """(t, [(level, x, y, z, h, energy density b²/2 √γ h³)]) of every volume on disk."""
    for path in sorted(glob.glob(run + "_fields/*.h5")):
        with h5py.File(path) as g:
            out = []
            for name in g:
                d = g[name]
                if "b2" not in d:
                    continue
                o, h = d.attrs["origin_xyz"], float(np.ravel(d.attrs["spacing"])[0])
                b2, chi = d["b2"][:].astype(float), d["chi"][:].astype(float)
                z, y, x = (o[2 - k] + h * np.arange(b2.shape[k]) for k in range(3))
                z, y, x = np.meshgrid(z, y, x, indexing="ij")
                out.append((int(name.split("_")[0][5:]), x, y, z, h, 0.5 * b2 * chi**-1.5 * h**3))
            yield float(g.attrs["time"]), out


def outside(run, where):
    """Energy where `where(level, x, y, z)` holds, against time, as a fraction of E_mag(0)."""
    e0 = series(run, "magnetic", "E_mag")[0][0]
    rows = sorted((t, sum(float(e[where(l, x, y, z)].sum()) for l, x, y, z, _, e in bs) / e0) for t, bs in boxes(run))
    return np.array(rows).T


def reached(run, t_end):
    t = series(run, "magnetic", "t")[0][-1]
    print(f"{run}: ends at t = {t}")
    return t >= t_end - 1e-6


def say(ok, text):
    print(("met      " if ok else "NOT MET  ") + text)
    return ok


def card(a):
    one, one_old, two, two_old, csv = a
    good = all([say(reached(r, 560.0), f"{r} to t = 560") for r in (one, two)])
    for r in (one_old, two_old):
        reached(r, 560.0)
    ball = lambda l, x, y, z: x**2 + y**2 + z**2 > R_STAR**2
    composite = lambda l, x, y, z: (x**2 + y**2 + z**2 > R_STAR**2) & ((l == 2) | (np.maximum(np.maximum(abs(x), abs(y)), abs(z)) > 7.0))
    for new, old, where, n in ((one, one_old, ball, "one level"), (two, two_old, composite, "two levels")):
        for run, what in ((old, "extrapolate"), (new, "gradient")):
            t, y = outside(run, where)
            print(f"{n}, {what}: energy outside / E_mag(0): " + ", ".join(f"{a:.0f}: {b:.1e}" for a, b in zip(t, y) if a % 80 == 0))
            if run is new:
                good &= say(bool(np.isfinite(y).all() and y.max() < 1e-6), f"{n}, gradient: at most {y.max():.1e} outside (< 1e-6)")
            else:
                print(f"         {n}: the fault {'shows' if y.max() > 1e-6 else 'does NOT show, so this pair tells nothing about it'} with extrapolate (at most {y.max():.1e})")
    d = np.genfromtxt(csv, delimiter=",", names=True, skip_header=1)
    t, e = series(one, "magnetic", "t", "E_mag")
    both = np.intersect1d(np.round(t, 6), np.round(d["t"], 6))
    x = e[np.isin(np.round(t, 6), both)] / d["E_mag"][np.isin(np.round(d["t"], 6), both)] - 1
    good &= say(len(both) > 250 and abs(x).max() < 1e-6, f"card against processor, E_mag at {len(both)} times: at most {abs(x).max():.1e} (< 1e-6)")
    return good


def binary(a):
    new, old = a
    good = all([say(reached(r, 1600.0), f"{r} to t = 1600") for r in (new, old)])
    edge = lambda l, x, y, z: (l == 1) & (np.maximum(np.maximum(abs(x), abs(y)), abs(z)) > 96.0)
    (t, g), (to, o) = outside(new, edge), outside(old, edge)
    n = min(len(t), len(to))
    assert np.allclose(t[:n], to[:n])
    for k in range(n):
        print(f"  t = {t[k]:6.0f}: energy beyond 96 / E_mag(0): gradient {g[k]:.1e}, extrapolate {o[k]:.1e}")
    good &= say(bool((g[:n] <= np.maximum(o[:n], 1e-12)).all()), "gradient has nowhere more than extrapolate or 1e-12")
    clean = to[:n][o[:n] > 1e-6]
    until = clean[0] if len(clean) else np.inf
    print(f"         compared up to t = {min(until, 1600.0):.0f} (until extrapolate has 1e-6 at the edge)")
    for group, name, most in (("magnetic", "E_mag", 1e-4), ("magnetic", "B_max", 1e-3), ("fluid", "rest_mass", 1e-6), ("fluid", "rho_max", 1e-4)):
        (ta, a1), (tb, b1) = series(new, group, "t", name), series(old, group, "t", name)
        m = min(len(ta), len(tb))
        s = ta[:m] <= until
        x = abs(a1[:m][s] / b1[:m][s] - 1).max()
        good &= say(bool(x < most), f"{name}: the two differ by at most {x:.1e} (< {most:.0e})")
    return good


if __name__ == "__main__":
    want = {"card": 5, "binary": 2}
    if len(sys.argv) < 2 or sys.argv[1] not in want or len(sys.argv) != 2 + want[sys.argv[1]]:
        sys.exit(__doc__)
    ok = {"card": card, "binary": binary}[sys.argv[1]](sys.argv[2:])
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
