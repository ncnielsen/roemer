#!/usr/bin/env python3
"""The blind binary of mass ratio 2 judged by the marks of ../PLAN.md. Committed before its run.

    judge_q2.py RUN.h5 ROEMER SXS_H22.txt        (needs h5py)
    judge_q2.py --r1 RUN.h5 ROEMER SXS_H22.txt   the same measurements on the old equal-mass run: a test of this file

ROEMER: the program; it makes the waveform here with `roemer waves RUN.h5 --mass M --order 1` (the amendment of the plan says why order 1);
SXS_H22.txt: t, Re h22, Im h22 of the catalogue entry's highest level, extrapolated with N = 2."""
import os
import re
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
with tempfile.TemporaryDirectory() as d:
    waves = os.path.join(d, "waves.csv")
    subprocess.run([roemer, "waves", run, "--mass", str(M), "--order", "1", "--out", waves], capture_output=True, check=True)
    out = subprocess.run([sys.executable, tool, waves, sxs, "--mass", str(M)], capture_output=True, text=True, check=True).stdout
print(out)
m = re.search(r"^Psi4: .*mismatch over \[([\d.+-]+), ([\d.+-]+)\] M: ([\d.e+-]+) \(shift", out, re.M)
if float(m[1]) > -149 or float(m[2]) < 25:
    sys.exit("NOT JUDGED: the waveform does not cover [-150, +25] M about its peak")
mark("c", "mismatch of psi4_22 with the catalogue", float(m[3]), 0.0, 1e-3)
print("THE CHECK", "FAILS" if bad else "PASSES")
sys.exit(bool(bad))
