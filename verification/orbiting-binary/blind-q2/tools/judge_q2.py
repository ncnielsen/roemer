#!/usr/bin/env python3
"""The blind binary of mass ratio 2 judged by the marks of ../PLAN.md. Committed before its run.

    judge_q2.py RUN.h5 ROEMER SXS_H22.txt        (needs h5py)
    judge_q2.py --r1 RUN.h5 ROEMER SXS_H22.txt   the same measurements on the old equal-mass run: a test of this file

ROEMER: the program; it makes the waveforms here with `roemer waves RUN.h5 --mass M --method formula`, once for each sphere (the plan's second
amendment says why). Judged is the outermost sphere, r = 70 (fourth amendment; the old equal-mass run has 50); if another sphere's mismatch lies on the other side of the mark, c is not judged.
The polynomials of order 1 and 2 are printed beside it and decide nothing.
SXS_H22.txt: t, Re h22, Im h22 of the catalogue entry's highest level, extrapolated with N = 2."""
import os
import re
import shutil
import subprocess
import sys
import tempfile

import h5py
import numpy as np

r1 = "--r1" in sys.argv
run, roemer, sxs = [a for a in sys.argv[1:] if a != "--r1"]
M, MASS, SPIN, SERIES = (1.010, 0.95161, 0.68643, "horizon_3") if r1 else (1.0, 0.96124, 0.62341, "horizon_4")
FROM, TO, LEAST = 58.0, 88.0, 20.0      # R1's window, 220 to 250, counted from its first common horizon at 162

with h5py.File(run) as f:
    h = {k: f[SERIES][k][:] for k in ("t", "M_H", "chi")}
ok = np.isfinite(h["M_H"]) & (h["M_H"] > 0)
if not ok.any():
    sys.exit("NOT JUDGED: no common horizon was found")
first = h["t"][ok][0]
s = ok & (h["t"] >= first + FROM) & (h["t"] <= first + TO)
if not s.any() or np.ptp(h["t"][s]) < LEAST:
    sys.exit(f"NOT JUDGED: less than {LEAST} of the window after the common horizon (t = {first}) is in the record")
print(f"common horizon from t = {first}; means over {h['t'][s][0]} to {h['t'][s][-1]}, {s.sum()} values")
bad = 0


def mark(key, what, v, lo, hi):
    global bad
    good = bool(lo <= v <= hi)
    bad += not good
    print(f"{key} {'inside ' if good else 'OUTSIDE'} {what}: {v:.6g} (mark {lo:.6g} .. {hi:.6g})")


mark("a", "mass of the final hole over M", h["M_H"][s].mean() / M, MASS - 0.0007, MASS + 0.0007)
mark("b", "its spin chi", h["chi"][s].mean(), SPIN * 0.99, SPIN * 1.01)
tool = os.path.join(os.path.dirname(os.path.abspath(__file__)), *[".."] * 4, "benchmarks", "tools", "compare_catalogue.py")
RADII = (50, 40, 30) if r1 else (70, 60, 50)      # the first is judged


def mismatch(name, options, keep=RADII):
    """Of the waveform that `roemer waves` makes with these options from the spheres in `keep`: (mismatch, the comparison's text)."""
    with tempfile.TemporaryDirectory() as d:
        part, waves = os.path.join(d, "part.h5"), os.path.join(d, "waves.csv")
        shutil.copy(run, part)
        with h5py.File(part, "a") as f:
            for c in [c for c in f["waves"] if c != "t" and int(re.match(r"r(\d+)", c)[1]) not in keep]:
                del f["waves"][c]
            names = f["waves"].attrs["columns"].decode().split(",")
            f["waves"].attrs["columns"] = np.bytes_(",".join(c for c in names if c in f["waves"]))
        subprocess.run([roemer, "waves", part, "--mass", str(M), *options, "--out", waves], capture_output=True, check=True)
        out = subprocess.run([sys.executable, tool, waves, sxs, "--mass", str(M)], capture_output=True, text=True, check=True).stdout
    m = re.search(r"^Psi4: .*mismatch over \[([\d.+-]+), ([\d.+-]+)\] M: ([\d.e+-]+) \(shift", out, re.M)
    if "formula" in name and (float(m[1]) > -149 or float(m[2]) < 25):      # a polynomial decides nothing, so it stops nothing
        sys.exit(f"NOT JUDGED: the waveform ({name}) does not cover [-150, +25] M about its peak")
    return float(m[3]), out


one = {r: mismatch(f"formula, r = {r}", ["--method", "formula"], (r,)) for r in RADII}
print(one[RADII[0]][1])
for o in ("1", "2"):
    print(f"beside it, not judged: polynomial of order {o} over r = {', '.join(map(str, RADII[::-1]))}: mismatch {mismatch('polynomial', ['--order', o])[0]:.3g}")
print("the formula from each sphere: " + ", ".join(f"r = {r}: {v[0]:.3g}" for r, v in one.items()))
if len({v[0] <= 1e-3 for v in one.values()}) > 1:
    print("c NOT JUDGED: whether the mismatch is inside hangs on the sphere")
    print("THE CHECK", "FAILS" if bad else "IS NOT JUDGED")
    sys.exit(1)
mark("c", "mismatch of psi4_22 with the catalogue, formula from r = " + str(RADII[0]), one[RADII[0]][0], 0.0, 1e-3)
print("THE CHECK", "FAILS" if bad else "PASSES")
sys.exit(bool(bad))
