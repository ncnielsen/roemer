"""Judge of ../PLAN.md: judge.py gate|runs FOLDER     FOLDER holds a00_coarse.csv, a05_coarse.csv, a00_fine.csv, a05_fine.csv (gate.csv) from read_run.py
The failed row's criterion 9a (verification/new-checks-0.16/PLAN.md at ac928132, unchanged): average at 100M within 0.3 % of the exact value. 9b is printed and not judged (section 8). Then the word.
Ends with 0 if a word was found (gate: passed), 1 if the gate failed, 2 if something is missing."""
import csv, os, sys
import numpy as np

EXACT = {"a00": 1.83333333, "a05": 1.76653519}; TOL = 0.003
OURS = {"a00": -0.0035, "a05": -0.0158}                            # Roemer at 0.1M, 100M, results of 24 December
AREA = {"a00": 16 * np.pi, "a05": 8 * np.pi * (1 + 0.75**0.5)}
SETTLING = {40: 0.013743, 60: -0.000224, 80: 0.000966}              # Roemer's slices, no spin
SETTLED = 0.0015                                                    # largest change from 100M to 160M that still counts as settled


class Missing(Exception): pass


def table(path):
    if not os.path.exists(path): raise Missing(f"{path} is not there")
    with open(path) as f: r = list(csv.DictReader(f))
    if not r: raise Missing(f"{path} holds no rows")
    return {k: np.array([float(q[k]) for q in r]) for k in r[0]}


def at(d, t):
    if d["t"][-1] < t - 0.9 or d["t"][0] > t: raise Missing(f"the run ends at {d['t'][-1]:.1f}, {t} is needed")
    return float(np.interp(t, d["t"], d["phi"]))


def run(d, spin):
    e = {t: at(d, t) / EXACT[spin] - 1 for t in (100, 160)}; late = d["t"] >= 20
    return {"error": e[100], "settled": abs(e[160] - e[100]) <= SETTLED, "change": e[160] - e[100], "area": np.abs(d["area"][late] / AREA[spin] - 1).max(), "chi": d["least_chi"][late].min()}


def word(r):
    """r: name -> run(). Two spacings for each spin."""
    if set(r) != {s + g for s in EXACT for g in ("_coarse", "_fine")}: return "not decided: two spacings for each spin are needed"
    if not all(q["settled"] for q in r.values()): return "not decided: a run has not settled at 100M"
    if not all(q["area"] <= 0.01 and q["chi"] >= 0.099 for q in r.values()): return "not decided: the horizon is not kept, or the switch-off reaches it"
    if all(abs(q["error"]) <= TOL for q in r.values()): return "ours"
    if all(0.5 <= r[s + "_coarse"]["error"] / OURS[s] <= 2 for s in EXACT): return "alike"
    return "not decided"


def gate(d):
    ok = [(f"start: field on the horizon {d['phi'][0]:.2e} / M^2 from its value far away", abs(d["phi"][0]) <= 1e-4), (f"start: area {d['area'][0]:.4f}, exact {AREA['a05']:.4f}", abs(d["area"][0] / AREA["a05"] - 1) <= 2e-3),
          (f"at {d['t'][-1]:.1f}M the field is {d['phi'][-1]:.4f} (positive, below 2)", d["t"][-1] >= 1.5 and 0 < d["phi"][-1] < 2)]
    for text, good in ok: print("met   " if good else "MISSED", text)
    return all(g for _, g in ok)


def main(a):
    if len(a) != 2 or a[0] not in ("gate", "runs"): print(__doc__); return 2
    try:
        if a[0] == "gate": g = gate(table(a[1] + "/gate.csv")); print("gate:", "passed" if g else "failed"); return 0 if g else 1
        r = {}
        for n in [s + g for s in EXACT for g in ("_coarse", "_fine")] + ["a05_coarse_6th"]:
            if not os.path.exists(f"{a[1]}/{n}.csv"): continue
            d = table(f"{a[1]}/{n}.csv"); q = run(d, n[:3]); print(f"{n}: {100 * q['error']:+.2f} % at 100M: {'met' if abs(q['error']) <= TOL else 'MISSED'}; {100 * q['change']:+.3f} % more at 160M; area within {100 * q['area']:.2f} %; least chi {q['chi']:.3f}")
            if n.startswith("a00"): print("  beside Roemer's curve, not judged: " + ", ".join(f"{t}M {100 * (at(d, t) / EXACT['a00'] - 1 - s):+.2f} %" for t, s in SETTLING.items()))
            if n != "a05_coarse_6th": r[n] = q
        if not r: raise Missing("no runs")
        print("word:", word(r)); return 0
    except Missing as e: print("no verdict:", e); return 2


if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
