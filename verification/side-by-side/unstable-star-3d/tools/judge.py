"""The verdicts of ../PLAN.md, section 8: judge.py RUNS. RUNS holds m025, m020 and, if run, o025, o020."""
import importlib.util, os, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "../../tools"))
from centre import centre
s = importlib.util.spec_from_file_location("nrpy_judge", os.path.join(HERE, "../../unstable-star/tools/judge.py")); base = importlib.util.module_from_spec(s); s.loader.exec_module(base)

MEAN, TOL = (base.FONT + base.THIERFELDER) / 2, base.TOL       # criteria 6a, 6b of verification/soft-checks/plan_marks.md, unchanged
# Roemer, soft-checks/results/second_judgement/judgement_migration.json: three intervals (ms), four heights
OURS = {0.20: np.array([0.828429, 0.745640, 0.731977, 0.358428, 0.231515, 0.202389, 0.183523]), 0.25: np.array([0.822158, 0.732901, 0.736957, 0.309283, 0.189109, 0.164245, 0.152904])}


def seven(folder, h):
    t, r = centre(folder, h)
    with tempfile.NamedTemporaryFile("w", suffix=".txt") as f:
        f.writelines(f"{a:.17g} {b:.17g}\n" for a, b in zip(t, r * base.RHO0 / r[0])); f.flush()   # heights over the run's own first value
        return base.seven(f.name)


def word(fine):
    """Do the four heights of the other code, at 0.2 and with Roemer's settings, do what Roemer's do?"""
    inside, like = abs(fine - MEAN)[3:] <= TOL[3:], abs(fine - OURS[0.20])[3:] <= TOL[3:]
    return "OURS" if inside.all() else "SHARED" if like.all() and not inside.any() else "IN PART"


if __name__ == "__main__":
    for k, who in (("m", "Roemer's settings"), ("o", "its own settings")):
        v = {}
        for h, n in ((0.25, "025"), (0.20, "020")):
            d = os.path.join(sys.argv[1], k + n)
            if os.path.isdir(d): v[h], note = seven(d, h); print(f"{k + n}: {note}")
        if len(v) < 2: print(f"{who}: no pair yet"); continue
        if any(x is None for x in v.values()): print(f"{who}: NOT DECIDED, a run without four maxima"); continue
        print(f"{who:18s}{'0.25':>9s}{'0.2':>9s}{'asked':>9s}{'+-':>7s}{'Roemer 0.2':>12s}")
        for i, n in enumerate(base.NAMES): print(f"{n:18s}{v[0.25][i]:9.4f}{v[0.20][i]:9.4f}{MEAN[i]:9.4f}{TOL[i]:7.3f}{OURS[0.20][i]:12.4f}  {'met' if abs(v[0.20][i] - MEAN[i]) <= TOL[i] else 'missed'}")
        res = (abs(v[0.20] - v[0.25]) <= TOL).all(); ok = (abs(v[0.20] - MEAN) <= TOL).all()
        print(f"THE CHECK, {who}: {'NOT RESOLVED, so not passed' if not res else 'PASSED' if ok else 'FAILED'}")
        if k == "m": print(f"THE HEIGHTS: {word(v[0.20])}")
