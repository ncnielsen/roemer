#!/usr/bin/env python3
"""The new check of a magnetised star at rest (D68), judged by the marks of ../PLAN_new_check.md. Committed before its two runs.

    judge_new_check.py weak  MEDIUM_WEAK.h5 FINE_WEAK.h5      part 1: order of the loss from h = 0.15 to 0.12 (needs h5py)
    judge_new_check.py budget A_h0.25.txt A_h0.20.txt          part 2: order of loss − work from h = 0.25 to 0.20

Every loss is the mean over t = 507 ± 0.25 ms (the old check's window), as a fraction of the initial energy."""
import math
import sys

import numpy as np

T, HALF, ORDER = 507.0, 0.25 / 4.92549e-3, 1.5


def mean(t, y, name):
    if t[-1] < T + HALF:
        sys.exit(f"NOT JUDGED: {name} ends at t = {t[-1]}, before the window's end {T + HALF:.1f}")
    s = abs(t - T) <= HALF
    if not np.isfinite(y).all():
        sys.exit(f"FAIL: {name} holds a value that is not finite")
    return float(y[s].mean())


def verdict(what, a, b, h1, h2, ok, notes):
    p = math.log(a / b) / math.log(h1 / h2) if a > 0 and b > 0 else float("nan")
    good = p >= ORDER and ok
    print(f"{what}: {a:.5f} (h = {h1}), {b:.5f} (h = {h2}), order {p:.2f}, mark >= {ORDER}; {notes}: {'PASS' if good else 'FAIL'}")
    return 0 if good else 1


def weak(files):
    import h5py
    m, notes, ok = [], [], True
    for path, h in zip(files, (0.15, 0.12)):
        with h5py.File(path) as f:
            t, e, b = (f["magnetic"][k][:] for k in ("t", "E_mag", "B_max"))
            q = f.get("fluid_interventions")
            print(f"{path}: E_mag(0) = {e[0]:.6e}, B_max(0) = {b[0]:.4e}, interventions {'(no series)' if q is None else {k: int(q[k][:].sum()) for k in q if k != 't' and q[k].dtype.kind in 'iuf'}}")
        for x in (96, 211, 300, 400, 507):
            print(f"  t = {x}: loss {1 - np.interp(x, t, e) / e[0]:.5f}")
        same = abs(e[0] / 6.995e-10 - 1) < 1e-3
        ok &= same
        notes.append(f"field energy as asked {same}")
        m.append(mean(t, 1 - e / e[0], path))
    return verdict("loss of the weak field", *m, 0.15, 0.12, ok, ", ".join(notes))


def budget(files):
    m, notes, ok = [], [], True
    for path, h in zip(files, (0.25, 0.20)):
        rows = [r.strip() for r in open(path)]
        cols = next(r for r in rows if r.startswith("t,")).split(",")
        d = {}
        for r in rows:  # a resumed run writes its first row again: the last one counts
            if r[:1].isdigit():
                v = [float(x) for x in r.split(",")]
                d[v[0]] = v
        s = dict(zip(cols, np.array([d[k] for k in sorted(d)]).T))
        e = s["E_alpha"][0]
        loss, work = 1 - s["E_alpha"] / e, -s["work"] / e
        for x in (96, 211, 300, 400, 507):
            if s["t"][-1] >= x:
                l, w = (float(np.interp(x, s["t"], y)) for y in (loss, work))
                print(f"  h = {h}, t = {x}: loss {l:.5f}, work {w:.5f}, loss − work {l - w:.5f}")
        out, acts = float((s["E_alpha_outside"] / e).max()), int(s["interventions"][-1])
        ok &= out < 1e-4 and acts == 0
        notes.append(f"h = {h}: outside the star at most {out:.1e} (< 1e-4), interventions {acts} (0)")
        m.append(mean(s["t"], loss - work, path))
    return verdict("loss − work at full strength", *m, 0.25, 0.20, ok, "; ".join(notes))


if __name__ == "__main__":
    if len(sys.argv) != 4 or sys.argv[1] not in ("weak", "budget"):
        sys.exit(__doc__)
    sys.exit({"weak": weak, "budget": budget}[sys.argv[1]](sys.argv[2:]))
