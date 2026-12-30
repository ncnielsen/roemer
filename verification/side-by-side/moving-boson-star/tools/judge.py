"""Judge of ../PLAN.md: judge.py gate|runs THEIRS OURS     THEIRS: folder with low.csv, medium.csv, high.csv (rest.csv, trial.csv for the gate) from read_run.py; OURS: Roemer's folder results/check6
runs: the failed row's own five criteria (6a to 6e of verification/new-checks-0.16c/PLAN.md at 9930d534, unchanged) on the other code, then the word of section 8.
Ends with 0 if a word was found (gate: passed), 1 if the gate failed, 2 if something is missing."""
import csv, math, os, sys
import numpy as np

NUMBER, AMPLITUDE, V, END, START = 0.627267, 0.05, np.array([0.08, 0.06, 0.0]), 384.0, np.array([-16.0, -12.0, 0.0])
SPACING = {"low": 0.4, "medium": 0.3, "high": 0.24}
COLUMNS = ("t", "number", "amplitude", "x", "y", "z")


class Missing(Exception): pass


def table(path):
    if not os.path.exists(path): raise Missing(f"{path} is not there")
    with open(path) as f: lines = [l for l in f if l.strip()]
    stop = [l.strip() for l in lines if l[0] == "#"]; rows = list(csv.DictReader(l for l in lines if l[0] != "#"))
    if not rows: raise Missing(f"{path} holds no rows")
    return {c: np.array([float(r[c]) for r in rows]) for c in COLUMNS}, stop


def line(d, lo, hi):
    m = (d["t"] >= lo - 1e-6) & (d["t"] <= hi + 1e-6); return np.array([np.polyfit(d["t"][m], d[c][m], 1)[0] for c in "xyz"])


def values(d, stop, end=END):
    full = not stop and abs(d["t"][-1] - end) < 1e-6 and all(np.isfinite(d[c]).all() for c in COLUMNS)
    if not full: return {"full": False, "end": d["t"][-1]}
    v = line(d, end / 2, end); along = v @ V / (V @ V)
    return {"full": True, "end": end, "number": np.abs(d["number"] / NUMBER - 1).max(), "size": np.abs(d["amplitude"] / AMPLITUDE - 1).max(), "off": np.linalg.norm(v - V) / np.linalg.norm(V), "deficit": 1 - along,
            "quarters": [line(d, end * k / 4, end * (k + 1) / 4) @ V / (V @ V) / 10 for k in range(4)]}


def row(r, name):
    """the row's own criteria; None where a run is not there"""
    out = []; there = [n for n in SPACING if n in r]
    out.append(("6a", "all three runs reach 384", all(r[n]["full"] for n in there) if len(there) == 3 or not all(r[n]["full"] for n in there) else None, ", ".join(f"{n} {r[n]['end']:.0f}" for n in there)))
    h = r.get("high"); q = h if h and h["full"] else None; lost = False if h and not h["full"] else None
    for key, what, k, tol in (("6b", "boson number within 0.1 %", "number", 1e-3), ("6c", "largest field within 1 %", "size", 1e-2), ("6d", "velocity within 1 %, direction included", "off", 1e-2)):
        out.append((key, what, bool(q[k] <= tol) if q else lost, ", ".join(f"{n} {100 * r[n][k]:.4f} %" for n in there if r[n]["full"])))
    m = r.get("medium")
    if q and m and m["full"]: p = math.log(max(m["number"], 1e-15) / max(q["number"], 1e-15)) / math.log(1.25); out.append(("6e", "order of the number's error at least 3", bool(p >= 3 or max(m["number"], q["number"]) <= 1e-5), f"{p:.2f}"))
    else: out.append(("6e", "order of the number's error at least 3", lost, "-"))
    print(name); [print(f"  {k} {what}: {'not judged' if ok is None else 'met' if ok else 'MISSED'} ({text})") for k, what, ok, text in out]
    for n in there:
        if r[n]["full"]: print(f"  speed in the four quarters of the time, {n}: " + ", ".join(f"{v:.4f}" for v in r[n]["quarters"]))
    return out


def word(theirs, ours):
    """section 8, from the spacings that both have, at least low and medium"""
    names = [n for n in SPACING if n in theirs and n in ours]
    if not {"low", "medium"} <= set(names): return "not decided: two spacings are needed"
    if not all(theirs[n]["full"] for n in names): return "not decided: a run of the other code broke down"
    if all(theirs[n]["off"] <= 0.01 for n in names): return "ours"
    if all(0.5 <= theirs[n]["deficit"] / ours[n]["deficit"] <= 1.5 for n in names): return "alike"
    return "not decided"


def gate(folder):
    d, stop = table(f"{folder}/rest.csv"); ok = []
    t, _ = table(f"{folder}/trial.csv"); first = np.array([t[c][0] for c in "xyz"])
    ok.append((f"start: boson number {t['number'][0]:.6f} of {NUMBER}", abs(t["number"][0] / NUMBER - 1) <= 1e-4))
    ok.append((f"start: largest field {t['amplitude'][0]:.6f}", abs(t["amplitude"][0] / AMPLITUDE - 1) <= 3e-3))
    ok.append((f"start: place off by {np.linalg.norm(first - START):.4f}", np.linalg.norm(first - START) <= 0.02))
    end = not stop and abs(d["t"][-1] - 48) < 1e-6; ok.append((f"star at rest runs to {d['t'][-1]:.0f} of 48", end))
    ok.append((f"star at rest: moves by at most {np.sqrt(d['x']**2 + d['y']**2).max():.4f}", np.sqrt(d["x"] ** 2 + d["y"] ** 2).max() <= 0.02))
    ok.append((f"star at rest: boson number within {100 * np.abs(d['number'] / NUMBER - 1).max():.4f} %", np.abs(d["number"] / NUMBER - 1).max() <= 1e-3))
    ok.append((f"star at rest: largest field within {100 * np.abs(d['amplitude'] / AMPLITUDE - 1).max():.3f} %", np.abs(d["amplitude"] / AMPLITUDE - 1).max() <= 1e-2))
    for text, good in ok: print("met   " if good else "MISSED", text)
    return all(g for _, g in ok)


def main(a):
    if len(a) < 2 or a[0] not in ("gate", "runs") or (a[0] == "runs" and len(a) != 3): print(__doc__); return 2
    try:
        if a[0] == "gate": g = gate(a[1]); print("gate:", "passed" if g else "failed"); return 0 if g else 1
        load = lambda f: {n: values(*table(f"{f}/{n}.csv")) for n in SPACING if os.path.exists(f"{f}/{n}.csv")}
        t, o = load(a[1]), load(a[2])
        if not t or not o: raise Missing("no runs")
        row(t, "The other code"); row(o, "Roemer"); print("word:", word(t, o)); return 0
    except Missing as e: print("no verdict:", e); return 2


if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
