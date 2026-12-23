"""The merger times of the runs E1 to E5 (../PLAN.md, amendments 4 and 5): python3 judge_time.py FOLDER_WITH_e1.h5...
Peak of |h22| from psi4 at r = 200 (judged) and r = 100 (beside), method of ../../tools/merger_marks.py: record cut at the same t for all, its last 150 ramped to zero."""
import os, sys
import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from common import *

RAMP, CUT, END = 150.0, 0.75, 2496.0


def time(path, r, end):
    with h5py.File(path, "r") as f:
        t, p = psi4(f, r)
    if t[-1] < end - 13: sys.exit(f"{path} ends at t = {t[-1]:.0f}, before {end:.0f}: not measured")
    k = t <= end + 1e-6
    t, p = t[k], p[k] * (0.5 - 0.5 * np.cos(np.pi * np.clip((t[k][-1] - t[k]) / RAMP, 0, 1)))
    t, h = ffi(t, p, CUT * OMEGA_INIT)
    return peak(t - rstar(r)[1], np.abs(h), 1000, 1800)[0] * TSUN * 1e3


F = sys.argv[1]; have = [e for e in ("e1", "e2", "e3", "e4", "e5") if os.path.exists(os.path.join(F, e + ".h5"))]
T = {(e, r): [time(os.path.join(F, e + ".h5"), r, END - d) for d in (0, 100, 200)] for e in have for r in (100.0, 200.0)}
for (e, r), v in T.items(): print(f"{e} r = {r:.0f}: {v[0]:.3f} ms (ends 100 and 200 earlier: {v[1]:.3f}, {v[2]:.3f})")
for a, b in (("e2", "e1"), ("e5", "e4")):
    if a in have and b in have:
        d = {r: T[a, r][0] - T[b, r][0] for r in (100.0, 200.0)}
        v = "not shown (the two radii differ by more than 0.15 ms)" if abs(d[100.0] - d[200.0]) > 0.15 else "E holds" if d[200.0] >= 0.48 else "E is refuted" if d[200.0] < 0.15 else "not shown"
        print(f"{a} - {b}: r = 200 {d[200.0]:+.3f} ms, r = 100 {d[100.0]:+.3f} ms: {v}" + ("" if (a, b) == ("e2", "e1") else " (not the judged pair)"))
