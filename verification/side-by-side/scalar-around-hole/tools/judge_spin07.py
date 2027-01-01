"""Judge of ../PLAN_SPIN07.md: judge_spin07.py gate|next|version|word FOLDER
FOLDER holds, as far as they exist, a07_gate.csv, a07_coarse.csv, a07_fine.csv, a07_finest.csv (from read_run.py) and roemer_a07_h010.csv, roemer_a07_h0067.csv, roemer_a05_h010.csv (the series `horizon` of Roemer's runs).
gate: the other code's short run. next: which run comes now; it looks at the three conditions only and never prints or uses the distance from the exact value.
version: does today's Roemer repeat check 9 at spin 0.5? word: the criterion and the word.
Ends with 0 (gate or version passed, a run to make, a word found), 1 (failed, or stop), 2 (something is missing)."""
import os, sys
import numpy as np
from judge import Missing, at, table

EXACT = 1.62693102                      # verification/new-checks-0.16/reference/horizon_average.py, spin 0.7, in lambda/M^2
AREA = 8 * np.pi * (1 + 0.51**0.5)      # in M^2
TOL = 0.003                             # criterion 9a of check 9, unchanged
SETTLED, KEPT, CHI = 0.0015, 0.01, 0.099  # the three conditions of PLAN.md, unchanged
LAMBDA = 0.001                          # Roemer's coupling; the other code's tables are already divided by theirs
CHECK9, SAME = 1.738572791257e-3, 2e-4  # Roemer 0.14.0, spin 0.5, 0.1 M, last output (99.2 M); how close a repetition must be
SPACING = {"a07_coarse": "0.05", "a07_fine": "0.0333", "a07_finest": "0.025", "roemer_a07_h010": "0.1", "roemer_a07_h0067": "0.067"}


def there(folder, name): return os.path.exists(f"{folder}/{name}.csv")


def clean(d, name):
    if not all(np.all(np.isfinite(v)) for v in d.values()): raise Missing(f"{name}: a value is not finite")
    if np.any(np.diff(d["t"]) <= 0): raise Missing(f"{name}: the times do not rise; a resumed run was joined wrongly")
    return d


def conditions(folder, name):
    """the three conditions of the other code; no word about the exact average"""
    d = clean(table(f"{folder}/{name}.csv"), name); late = d["t"] >= 20
    q = {"change": (at(d, 160) - at(d, 100)) / EXACT, "area": np.abs(d["area"][late] / AREA - 1).max(), "chi": d["least_chi"][late].min()}
    return {**q, "settled": bool(abs(q["change"]) <= SETTLED), "horizon": bool(q["area"] <= KEPT and q["chi"] >= CHI)}


def next_run(folder):
    """(run to make or None, reason). None with the reason 'judge' when the pair is complete."""
    if not there(folder, "a07_coarse"): return "a07_coarse", "first"
    c = conditions(folder, "a07_coarse")
    if not c["horizon"]: return None, "stop: the horizon is not kept, or the switch-off reaches it"
    if not there(folder, "a07_fine"): return "a07_fine", "second"
    f = conditions(folder, "a07_fine")
    if not (f["settled"] and f["horizon"]): return None, "stop: the run at 0.0333 M does not count"
    if c["settled"]: return None, "judge"
    if not there(folder, "a07_finest"): return "a07_finest", "the run at 0.05 M has not settled, so 0.0333 and 0.025 M are the pair"
    return None, "judge"


def pair(folder):
    """the two runs of the other code that are judged, chosen by the conditions alone"""
    name, why = next_run(folder)
    if name: raise Missing(f"{name} is still to be run ({why})")
    if why != "judge": return None, why
    if conditions(folder, "a07_coarse")["settled"]: return ("a07_coarse", "a07_fine"), ""
    f = conditions(folder, "a07_finest")
    return (("a07_fine", "a07_finest"), "") if f["settled"] and f["horizon"] else (None, "the run at 0.025 M does not count")


def roemer(folder, name):
    """error at 100 M, late change, largest error of the area; None if the run does not count"""
    d = clean(table(f"{folder}/{name}.csv"), name); late = d["t"] >= 20
    d = {**d, "phi": d["phi"] / LAMBDA}; area = np.abs(d["area"][late] / AREA - 1).max()
    return at(d, 100) / EXACT - 1, (at(d, 160) - at(d, 100)) / EXACT, area, bool(np.all(d["found"][late] > 0) and area <= KEPT)


def decide(other, ours):
    """other, ours: errors at 100 M, the coarser grid first"""
    meets = lambda e: [abs(x) <= TOL for x in e]
    if all(meets(other)) and all(meets(ours)): return "neither differs"
    if all(meets(other)): return "only Roemer differs"
    if not meets(other)[1] and not meets(ours)[1] and 0.5 <= other[1] / ours[1] <= 2: return "both differ alike"
    return "not decided"


def gate(d):
    late = d["t"] >= 20; start = abs(d["area"][0] / AREA - 1)
    if d["t"][0] > 0.01 or d["t"][-1] < 23: raise Missing("the gate must go from 0 to 24 M")
    early = at(d, 1.6); area = np.abs(d["area"][late] / AREA - 1).max(); chi = d["least_chi"][late].min()
    ok = [(f"start: field on the horizon {d['phi'][0]:.2e} / M^2 from its value far away, 1e-4 allowed", abs(d["phi"][0]) <= 1e-4), (f"start: area {d['area'][0]:.4f}, exact {AREA:.4f}, 0.2 % allowed", start <= 2e-3),
          (f"at 1.6 M the field is {early:.4f}: positive and below 2", 0 < early < 2), (f"from 20 M on the area is within {100 * area:.2f} %, 1 % allowed", area <= KEPT), (f"from 20 M on the least chi on the horizon is {chi:.3f}, {CHI} asked for", chi >= CHI)]
    for text, good in ok: print("met   " if good else "MISSED", text)
    return all(g for _, g in ok)


def version(d):
    i = int(np.argmin(np.abs(d["t"] - 99.2)))
    if abs(d["t"][i] - 99.2) > 0.01: raise Missing("no output at 99.2 M")
    e = d["phi"][i] / CHECK9 - 1; good = bool(abs(e) <= SAME); print(f"{'met   ' if good else 'MISSED'} spin 0.5 at 99.2 M: {100 * e:+.4f} % from check 9's run, 0.02 % allowed"); return good


def word(folder):
    for n in ("a07_coarse", "a07_fine", "a07_finest"):
        if there(folder, n):
            q = conditions(folder, n); e = at(table(f"{folder}/{n}.csv"), 100) / EXACT - 1
            print(f"other code, {SPACING[n]} M: {100 * e:+.2f} % at 100 M ({'met' if abs(e) <= TOL else 'MISSED'}); {100 * q['change']:+.3f} % more at 160 M; area within {100 * q['area']:.2f} %; least chi {q['chi']:.3f}; {'counts' if q['settled'] and q['horizon'] else 'DOES NOT COUNT'}")
    ours = []
    for n in ("roemer_a07_h010", "roemer_a07_h0067"):
        e, change, area, counts = roemer(folder, n); ours.append((e, counts))
        print(f"Roemer, {SPACING[n]} M: {100 * e:+.2f} % at 100 M ({'met' if abs(e) <= TOL else 'MISSED'}); {100 * change:+.3f} % more at 160 M (not judged); area within {100 * area:.2f} %; {'counts' if counts else 'DOES NOT COUNT'}")
    names, why = pair(folder)
    if names is None: return f"not decided: {why}"
    if not all(c for _, c in ours): return "not decided: a run of Roemer does not count"
    print("the pair of the other code: " + " and ".join(SPACING[n] + " M" for n in names))
    return decide([at(table(f"{folder}/{n}.csv"), 100) / EXACT - 1 for n in names], [e for e, _ in ours])


def main(a):
    if len(a) != 2 or a[0] not in ("gate", "next", "version", "word"): print(__doc__); return 2
    try:
        if a[0] == "gate": g = gate(clean(table(a[1] + "/a07_gate.csv"), "a07_gate")); print("gate:", "passed" if g else "failed"); return 0 if g else 1
        if a[0] == "version": g = version(table(a[1] + "/roemer_a05_h010.csv")); print("version:", "passed" if g else "failed"); return 0 if g else 1
        if a[0] == "next":
            name, why = next_run(a[1]); print(f"run {name}: {why}" if name else why); return 1 if why.startswith("stop") else 0
        print("word:", word(a[1])); return 0
    except Missing as e: print("no verdict:", e); return 2


if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
