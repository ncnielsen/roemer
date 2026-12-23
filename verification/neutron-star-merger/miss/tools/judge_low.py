"""The low-resolution runs E1 to E5 of ../PLAN.md against each other: python3 judge_low.py FOLDER_WITH_e1.h5...
r^2 omega of the pair (separation and rotation of the tracked centres), smoothed as in orbits.py, as relative differences in 1e-4, at the
times both runs have reached; beside them the old runs' differences at the same times. The judged time is t = 600 (PLAN.md)."""
import os, sys
from scipy.signal import savgol_filter
from runs import *

T0 = [240, 288, 336, 384, 432, 480, 528, 576, 600]
F = sys.argv[1]


def ang(name):
    t, s, p = tracks(name); T = np.arange(0, min(t[-1], 660) + 1e-9, 4.)
    if len(T) < 30: return None
    s, p = CubicSpline(t, s)(T), CubicSpline(t, p)(T)
    return T, savgol_filter(s, 25, 3)**2 * np.gradient(savgol_filter(p, 25, 3), T)


def low(e):
    p = os.path.join(F, e + ".h5")
    try: return ang(p)
    except (OSError, KeyError): return None


def row(label, a, b):
    if a is None or b is None: print(f"{label:34s} not there yet"); return {}
    last = min(a[0][-1], b[0][-1]) - 48 if min(a[0][-1], b[0][-1]) < 660 - 4 else 612
    v = {t: 1e4 * (np.interp(t, *a) / np.interp(t, *b) - 1) for t in T0 if t <= last}
    print(f"{label:34s}", " ".join(f"{v[t]:7.1f}" if t in v else "      –" for t in T0)); return v


print(f"{'relative difference of r^2 omega, 1e-4; t =':34s}", " ".join(f"{t:7d}" for t in T0))
ref = row("N = 64 against N = 128 (old)", ang("n64"), ang("n128")); row("N = 96 against N = 128 (old)", ang("n96"), ang("n128"))
R = {e: low(e) for e in ("e1", "e2", "e3", "e4", "e5")}
v = row("E2 - E1: outer spacing 48 against 24", R["e2"], R["e1"]); row("E5 - E4: the same, eta 0.05", R["e5"], R["e4"])
row("E3 - E1: eta 0.25 against 0.15", R["e3"], R["e1"]); row("E4 - E1: eta 0.05 against 0.15", R["e4"], R["e1"]); row("E1 against N = 64", R["e1"], ang("n64kd"))
if 600 in v: print("JUDGED at t = 600: E2 - E1 =", round(v[600], 1), "against", round(ref[600], 1), "for N = 64 - N = 128:", "E holds" if v[600] > ref[600] else "E is refuted" if v[600] <= 0 else "E is not shown")
