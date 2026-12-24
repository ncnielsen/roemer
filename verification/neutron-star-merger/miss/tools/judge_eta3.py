"""The merger time at three spacings (../PLAN.md, amendment 7): python3 judge_eta3.py FOLDER_WITH_e3_e4_e6_e7_e8_e9
Merger time as judge_eta.py. Spread S = time at eta 0.25 less that at 0.05; spacings 0.75, 0.5, 0.375."""
import math, os, sys
import h5py
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from common import *

RAMP, CUT, END = 150.0, 0.75, 2496.0
VANISHES, STAYS, RADII, ENDS, RATIO = 0.091, 0.182, 0.05, 0.05, 2.39     # amendment 7
H, PAIRS = (0.75, 0.5, 0.375), {0.25: ("e3", "e7", "e9"), 0.05: ("e4", "e6", "e8")}


def time(path, r, end):
    with h5py.File(path, "r") as f:
        t, p = psi4(f, r)
    if t[-1] < end - 13: sys.exit(f"{path} ends at t = {t[-1]:.0f}, before {end:.0f}: not measured")
    k = t <= end + 1e-6
    t, p = t[k], p[k] * (0.5 - 0.5 * np.cos(np.pi * np.clip((t[k][-1] - t[k]) / RAMP, 0, 1)))
    t, h = ffi(t, p, CUT * OMEGA_INIT)
    return peak(t - rstar(r)[1], np.abs(h), 1000, 1800)[0] * TSUN * 1e3


F = sys.argv[1]
T = {(eta, r): [[time(os.path.join(F, e + ".h5"), r, END - d) for d in (0, 100, 200)] for e in names] for eta, names in PAIRS.items() for r in (200.0, 100.0)}
for (eta, r), v in T.items(): print(f"eta {eta} r = {r:.0f}: " + "; ".join(f"h = {h}: {x[0]:.3f} ({x[1]:.3f}, {x[2]:.3f})" for h, x in zip(H, v)) + " ms")
S = {r: [[a - b for a, b in zip(x, y)] for x, y in zip(T[0.25, r], T[0.05, r])] for r in (200.0, 100.0)}
for r, v in S.items(): print(f"spread, r = {r:.0f}: " + "; ".join(f"h = {h}: " + ", ".join(f"{x:+.3f}" for x in s) for h, s in zip(H, v)) + " ms")
s = [abs(x[0]) for x in S[200.0]]
f = S[200.0][2]
unsure = abs(f[0] - S[100.0][2][0]) > RADII or max(f) - min(f) > ENDS
print("JUDGED (1), the spread:", "not decided (the radii or the record's ends disagree)" if unsure else "vanishes" if s[2] <= VANISHES and s[2] <= max(s[1], 0.05) else "stays" if s[2] >= STAYS else "not decided")
conv = {}
for eta in PAIRS:
    a, b, c = (x[0] for x in T[eta, 200.0])
    q = (b - a) / (c - b) if c != b else math.inf
    conv[eta] = q >= RATIO or max(abs(b - a), abs(c - b)) <= 0.02
    line = f"eta {eta}: differences {b - a:+.3f}, {c - b:+.3f} ms, ratio {q:.2f} (2.39 is order 1.5)"
    if q > 2:
        lo, hi = 0.1, 12.0
        g = lambda p: (H[0] ** p - H[1] ** p) / (H[1] ** p - H[2] ** p)
        for _ in range(80):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if g(mid) < q else (lo, mid)
        k = (b - c) / (H[1] ** lo - H[2] ** lo)
        line += f", order {lo:.2f}, limit {c - k * H[2] ** lo:.3f} ms"
    print(line)
print("JUDGED (2), the time:", "converges at both eta" if all(conv.values()) else "does not converge at " + ", ".join(f"eta {e}" for e, ok in conv.items() if not ok))
