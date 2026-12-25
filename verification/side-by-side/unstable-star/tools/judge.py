"""The verdicts of PLAN.md: judge.py COARSE MEDIUM FINE [--ours OURS.txt]. Each file: a text table, time first, central density second
(NRPy's out0d-hydro-grid00-*.txt; for ours: t and rho_c). Marks and rule of the maxima as in check 6 of the soft checks."""
import argparse
import numpy as np

MS, RHO0 = 4.925490947e-3, 7.993e-3
FONT = np.array([0.841, 0.765, 0.757, 0.417, 0.309, 0.250, 0.225])  # verification/soft-checks/plan_marks.md, section 6
THIERFELDER = np.array([0.838, 0.757, 0.739, 0.425, 0.316, 0.262, 0.240])
NAMES = [f"interval {i} (ms)" for i in (1, 2, 3)] + [f"height {i}" for i in (1, 2, 3, 4)]
TOL = np.r_[[0.035] * 3, [0.030] * 4]


def seven(path):
    """Three intervals between, and the heights of, the first four maxima after 0.6 ms; a maximum is the largest value within 0.3 ms."""
    a = np.array([[float(x) for x in l.strip().replace("\\n", "\n").split("\n")[-1].split()[:2]] for l in open(path) if l.strip() and (l[0] != "#" or "\\n" in l)])
    t, r = a[:, 0] * MS, a[:, 1] / RHO0
    if r.max() > 3:
        return None, f"collapses (density passes three times its start at t = {a[np.argmax(r > 3), 0]:.0f})"
    m = []
    for i in range(1, len(t) - 1):
        if t[i] > 0.6 and r[i] == r[abs(t - t[i]) < 0.3].max() and r[i] < 0.7:
            c = np.polyfit(t[i - 1 : i + 2] - t[i], r[i - 1 : i + 2], 2)
            m.append((t[i] - c[1] / (2 * c[0]), r[i] - c[1] ** 2 / (4 * c[0])))
    if len(m) < 4:
        return None, f"only {len(m)} maxima"
    m = np.array(m[:4])
    return np.r_[np.diff(m[:, 0]), m[:, 1]], f"first maximum at {m[0, 0]:.3f} ms"


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("runs", nargs=3), p.add_argument("--ours")
    a = p.parse_args()
    v = [seven(f) for f in a.runs]
    for f, (_, note) in zip(a.runs, v):
        print(f"{f}: {note}")
    if any(x is None for x, _ in v):
        raise SystemExit("NOT DECIDED: a run has no four maxima (PLAN.md, section 5: the push)")
    c, m, f = (x for x, _ in v)
    err = abs(f - m)
    mean = (FONT + THIERFELDER) / 2
    o = seven(a.ours)[0] if a.ours else None
    print(f"{'':16s}{'coarse':>9s}{'medium':>9s}{'fine':>9s}{'error':>9s}{'Font':>9s}{'Thierf.':>9s}{'ours':>9s}")
    for i, n in enumerate(NAMES):
        print(f"{n:16s}" + "".join(f"{x[i]:9.4f}" for x in (c, m, f, err, FONT, THIERFELDER)) + (f"{o[i]:9.4f}" if o is not None else ""))
    if (err > TOL / 2).any():
        print("NOT RESOLVED: the two finest runs differ by more than half a mark")
    else:
        out = abs(f - mean) > TOL + err
        inside = abs(f - mean) <= TOL
        print("THE PAPERS' NUMBERS HOLD: all seven inside the marks" if inside.all() else "THE PAPERS' NUMBERS DO NOT HOLD for: " + ", ".join(np.array(NAMES)[out]) if out.any() else "NOT DECIDED: within the error of a mark")
