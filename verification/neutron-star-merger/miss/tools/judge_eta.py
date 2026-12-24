"""Does the merger time's dependence on the shift damping shrink with the spacing? (../PLAN.md, amendment 6): python3 judge_eta.py FOLDER_WITH_e3_e4_e6_e7
Merger time as judge_time.py: peak of |h22| from psi4, record cut at the same t for all, its last 150 ramped to zero; r = 200 judged, r = 100 beside."""
import math, os, sys
import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from common import *

RAMP, CUT, END = 150.0, 0.75, 2496.0
VANISHES, STAYS, RADII, ENDS = 0.140, 0.210, 0.05, 0.05     # ms, amendment 6


def time(path, r, end):
    with h5py.File(path, "r") as f:
        t, p = psi4(f, r)
    if t[-1] < end - 13: sys.exit(f"{path} ends at t = {t[-1]:.0f}, before {end:.0f}: not measured")
    k = t <= end + 1e-6
    t, p = t[k], p[k] * (0.5 - 0.5 * np.cos(np.pi * np.clip((t[k][-1] - t[k]) / RAMP, 0, 1)))
    t, h = ffi(t, p, CUT * OMEGA_INIT)
    return peak(t - rstar(r)[1], np.abs(h), 1000, 1800)[0] * TSUN * 1e3


F = sys.argv[1]
T = {(e, r): [time(os.path.join(F, e + ".h5"), r, END - d) for d in (0, 100, 200)] for e in ("e3", "e4", "e6", "e7") for r in (100.0, 200.0)}
for (e, r), v in T.items(): print(f"{e} r = {r:.0f}: {v[0]:.3f} ms (ends 100 and 200 earlier: {v[1]:.3f}, {v[2]:.3f})")
S = {}
for name, a, b in (("0.75", "e3", "e4"), ("0.50", "e7", "e6")):
    for r in (200.0, 100.0):
        S[name, r] = [x - y for x, y in zip(T[a, r], T[b, r])]
        print(f"spread (eta 0.25 less 0.05) at spacing {name}, r = {r:.0f}: " + ", ".join(f"{x:+.3f}" for x in S[name, r]) + " ms")
c, f = S["0.75", 200.0][0], S["0.50", 200.0]
unsure = abs(f[0] - S["0.50", 100.0][0]) > RADII or max(f) - min(f) > ENDS
print("order of the spread, two grids:", f"{math.log(c / f[0]) / math.log(1.5):.2f}" if c * f[0] > 0 else "none (the sign changes)")
print("JUDGED:", "not decided (the radii or the record's ends disagree)" if unsure else "A, the spread vanishes with the spacing" if abs(f[0]) <= VANISHES else "B, the spread stays" if abs(f[0]) >= STAYS else "C, not decided")
for a, b, eta in (("e6", "e4", 0.05), ("e7", "e3", 0.25)): print(f"beside: spacing 0.50 less 0.75 at eta {eta}: {T[a, 200.0][0] - T[b, 200.0][0]:+.3f} ms")
