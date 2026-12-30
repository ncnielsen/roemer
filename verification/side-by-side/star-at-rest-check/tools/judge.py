"""The verdicts of ../PLAN.md, section 8: judge.py RUNS [--c1 FOLDER]. RUNS holds m0375, o05, o0375, m025, o025 (those that exist are read);
FOLDER: the run C1 of ../../star-at-rest (matched, 0.5; its slices are star.out6)."""
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../tools"))
from centre import centre

MS = 4.925490947e-3
CRITERIA = {"5a": 0.0041, "5b": 0.030, "5c": 0.0077}          # verification/soft-checks/plan_marks.md, section 5, unchanged
OURS = {"5a": 0.0013061714, "5b": 0.0427136496, "5c": 0.0313812969}  # soft-checks/results/second_judgement/judgement_check5.json


def early(t, r):
    assert t[-1] >= 20 - 1e-6, f"ends at t = {t[-1]}"
    return abs(r[t <= 20 + 1e-6] / r[0] - 1).max()


def late(t, r):
    u, y = t * MS, r / r[0] - 1
    assert u[-1] >= 4.9, f"ends at {u[-1]:.3f} ms"
    return abs(y[u <= 4.9]).max(), abs(y[(u >= 3.5) & (u <= 4.9)].mean())


def word(key, theirs, ours=None):
    """For a criterion that Roemer misses: does the other code, with Roemer's settings, do the same?"""
    ours = OURS[key] if ours is None else ours
    if theirs > CRITERIA[key] and theirs >= ours / 2: return "SHARED"
    if theirs <= CRITERIA[key] and theirs <= ours / 5: return "OURS"
    return "IN PART"


if __name__ == "__main__":
    p = argparse.ArgumentParser(); p.add_argument("runs"); p.add_argument("--c1"); a = p.parse_args()
    have = {}
    for run, h, tag in (("C1", 0.5, "out6"), ("o05", 0.5, "out2"), ("m0375", 0.375, "out2"), ("o0375", 0.375, "out2"), ("m025", 0.25, "out2"), ("o025", 0.25, "out2")):
        d = a.c1 if run == "C1" else os.path.join(a.runs, run)
        if not d or not os.path.isdir(d): print(f"{run:6} not there"); continue
        t, r = centre(d, h, tag); v = {"5a": early(t, r)}
        if h > 0.3: v["5b"], v["5c"] = late(t, r)
        have[run] = v; print(f"{run:6} h = {h:5}: " + ", ".join(f"{k} {100 * x:.3f} % ({'met' if x <= CRITERIA[k] else 'missed'})" for k, x in v.items()))
    print("Judged: 5a at 0.25, 5b and 5c at 0.375; the other spacings are reported.")
    for who, fine, mid in (("Roemer's settings", "m025", "m0375"), ("its own settings", "o025", "o0375")):
        if fine in have and mid in have:
            v = {"5a": have[fine]["5a"], "5b": have[mid]["5b"], "5c": have[mid]["5c"]}
            print(f"THE CHECK, {who}: {'PASSED' if all(v[k] <= CRITERIA[k] for k in v) else 'FAILED'}")
    if "m0375" in have:
        w = [word(k, have["m0375"][k]) for k in ("5b", "5c")]; print(f"5b {w[0]}, 5c {w[1]}: {w[0] if w[0] == w[1] else 'IN PART'}")
