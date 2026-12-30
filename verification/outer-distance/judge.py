#!/usr/bin/env python3
"""Applies the criteria D1 to D5 of PLAN.md to the outputs of run.sh.

    python3 judge.py fit FOLDER PROBLEM [--write]     D1, D2, D3 and the rule; --write keeps it in results/rule_PROBLEM.json
    python3 judge.py blind FOLDER BLIND PROBLEM       D1 for the blind case; D4 and D5 against the kept rule of PROBLEM

FOLDER holds the outputs: FOLDER/star/far.h5, FOLDER/star/rate_12.h5, FOLDER/wave/rate_4.csv and so on. Nothing is read but these files, and
of the blind case nothing before its rule is kept. Exit: 0 every criterion met, 1 one missed, 2 something is not there.
Needs numpy and, for all but the wave, h5py.
"""
import json
import math
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_runs  # noqa: E402
import tov  # noqa: E402

KINDS = ("rate", "sommerfeld", "cubed")
WINDOW = 2.2            # in edges
LAPSE = math.sqrt(2.0)  # the speed of changes of the lapse, in that of light
D1, D2, D3, D4, D5 = 0.01, 2.0, 2.0, 2.0, 0.1
# the wave: finest spacing and points, levels of far, widths; as in solver/examples/outer_distance_wave.rs and run.sh
WAVES = {"wave": dict(levels=(1, 2, 3), far=5, tau=2.0), "blind-wave": dict(levels=(2,), far=4, tau=3.0)}
WAVE_GRID = dict(fine=1.0 / 3.0, points=25)
WAVE_RADIUS = 2.0


class Missing(Exception):
    pass


def text(v):
    return v.decode() if isinstance(v, bytes) else str(v)


def table(path, name):
    import h5py
    if not os.path.exists(path):
        raise Missing(f"{path} is not there")
    with h5py.File(path, "r") as f:
        result = text(f.attrs.get("result", "no result"))
        if not result.startswith("completed"):
            raise Missing(f"{path} has not run to its end ({result})")
        if name not in f:
            raise Missing(f"{path} has no {name}: it has {list(f)}")
        return {k: np.atleast_1d(v[...]) for k, v in f[name].items()}


def wave_table(path):
    if not os.path.exists(path):
        raise Missing(f"{path} is not there")
    with open(path) as f:
        lines = f.read().split("\n")
    if "end" not in lines:
        raise Missing(f"{path} has not run to its end")
    rows = np.array([[float(v) for v in l.split(",")] for l in lines[:lines.index("end")]])
    return rows[:, 0], rows[:, 1:]


def finite(name, found):
    """What a run gave, or its first time without a number."""
    for q, (t, v) in found.items():
        bad = ~np.isfinite(v).all(axis=1)
        if bad.any():
            raise Missing(f"{name}: {q} is no number from t = {t[bad][0]:g} on")
    return found


def grid_of(problem):
    """Finest spacing, points, the edges' levels, the levels of far."""
    if problem in WAVES:
        w = WAVES[problem]
        return WAVE_GRID["fine"], WAVE_GRID["points"], tuple(w["levels"]), w["far"]
    p = make_runs.PROBLEMS[problem]
    return p["fine"], p["points"], tuple(p["levels"]), p["far"][0]


def edge_of(problem, levels):
    fine, points, _, _ = grid_of(problem)
    return fine * 2 ** (levels - 1) * (points - 1) / 2


def quantities(problem, folder, name):
    """{quantity: (times, values with one row for each time)} of one run."""
    at = os.path.join(folder, problem, name)
    if problem in WAVES:
        t, v = wave_table(at + ".csv")
        return {"wave at r = 2": (t, v)}
    if make_runs.PROBLEMS[problem]["system"] == "fluid":
        d = table(at + ".h5", "fluid")
        return {"central density": (d["t"], d["rho_c"][:, None]), "rest mass": (d["t"], (d["rest_mass"] - d["rest_mass"][0])[:, None])}
    h, c = table(at + ".h5", "horizon"), table(at + ".h5", "constraints")
    found = h["M_irr"] > 0
    out = {"irreducible mass": (h["t"][found], h["M_irr"][found][:, None]), "constraint": (c["t"], c["H_rms"][:, None])}
    for r in make_runs.PROBLEMS[problem].get("waves", ()):
        if not make_runs.holds(make_runs.PROBLEMS[problem], levels_of(problem, name), r):
            continue
        w = table(at + ".h5", "waves")
        both = [w[k] for k in sorted(w) if re.fullmatch(rf"r{r:g}(\.0)?_l2m0_(re|im)", k)]
        if len(both) != 2:
            raise Missing(f"{at}.h5 has no wave (2, 0) at r = {r:g}: it has {sorted(w)}")
        out[f"wave at r = {r:g}"] = (w["t"], np.stack(both, axis=1))
    return out


def levels_of(problem, name):
    fine, points, levels, far = grid_of(problem)
    return far if name == "far" else next(l for l in levels if name.endswith(f"_{edge_of(problem, l):g}"))


def size(v):
    return np.sqrt((v ** 2).mean(axis=1))


def scale(problem, folder, quantity, far):
    """What a difference is divided by: one number, from the run with the far edge."""
    t, v = far[quantity]
    if quantity == "rest mass":
        return table(os.path.join(folder, problem, "far.h5"), "fluid")["rest_mass"][0]
    return size(v).max() if quantity.startswith("wave") else size(v)[0] if quantity != "constraint" else None


def unit(problem, folder):
    """The length in which the edge's distance is counted: the mass of the hole or star, the width of the wave."""
    if problem in WAVES:
        return WAVES[problem]["tau"]
    p = make_runs.PROBLEMS[problem]
    if p["system"] == "fluid":
        return tov.star(100.0, 2.0, p["rho_c"])[0]
    h = table(os.path.join(folder, problem, "far.h5"), "horizon")
    return h["M_H"][h["M_irr"] > 0][-1]


def radius(problem, quantity):
    """Where the quantity is measured, from the middle; None: not at a place."""
    if quantity.startswith("wave"):
        return float(quantity.split("= ")[1])
    return {"central density": 0.0, "rest mass": None, "irreducible mass": 1.0}.get(quantity, make_runs.PROBLEMS.get(problem, {}).get("r_out"))


def difference(run, far, by):
    """(times, relative difference) at the times that both runs have."""
    (t, v), (tf, vf) = run, far
    pairs = [(i, int(np.argmin(np.abs(tf - x)))) for i, x in enumerate(t)]
    pairs = [(i, j) for i, j in pairs if abs(tf[j] - t[i]) < 1e-6]
    if not pairs:
        raise Missing("no time that both runs have")
    i, j = map(list, zip(*pairs))
    return t[i], size(v[i] - vf[j]) / (size(vf[j]) if by is None else by)


def first_signal(problem, levels, r):
    """The earliest time at which anything from the edge can be at radius r: from the innermost of the three points of the edge, by the lapse."""
    fine, _, _, _ = grid_of(problem)
    return (edge_of(problem, levels) - 2 * fine * 2 ** (levels - 1) - r) / LAPSE


def measure(problem, folder):
    """{(quantity, kind): [(levels, edge, error, before, arrival), ...]}: the largest difference up to WINDOW edges, the largest one before the first
    signal over it (None: no output there after the start), and the first time at which a hundredth of it is passed."""
    _, _, levels, _ = grid_of(problem)
    far = finite("far", quantities(problem, folder, "far"))
    out = {}
    for kind in KINDS:
        for l in levels:
            e = edge_of(problem, l)
            run = finite(f"{kind}_{e:g}", quantities(problem, folder, f"{kind}_{e:g}"))
            for q in run:
                t, d = difference(run[q], far[q], scale(problem, folder, q, far))
                in_window = t <= WINDOW * e + 1e-6
                t, d = t[in_window], d[in_window]
                largest, r = d.max(), radius(problem, q)
                early = None
                if r is not None:
                    w = d[(t > 1e-9) & (t < first_signal(problem, l, r))]
                    early = w.max() / largest if len(w) and largest > 0 else None
                passed = t[d > 0.01 * largest]
                out.setdefault((q, kind), []).append((l, e, largest, early, passed[0] if len(passed) else math.nan))
    return out


class Verdict:
    def __init__(self):
        self.missed = 0

    def say(self, met, what):
        print(f"{'met     ' if met else 'MISSED  '} {what}")
        self.missed += not met

    def note(self, what):
        print(f"         {what}")

    def end(self):
        print("every criterion met" if not self.missed else f"{self.missed} missed")
        return 1 if self.missed else 0


def arrival(v, measured, problem):
    for (q, kind), rows in measured.items():
        for l, e, _, early, seen in rows:
            r = radius(problem, q)
            if r is None:
                continue
            first = first_signal(problem, l, r)
            where = f"D1 {q}, {kind}, edge {e:g}"
            if early is None:
                v.note(f"{where}: not tested, no output between the start and {first:.1f}")
            else:
                v.say(early <= D1, f"{where}: before {first:.1f} at most {early:.2e} of the largest difference, allowed {D1}; a hundredth is passed at {seen:g} = {seen / e:.2f} edges")


def rule(rows, m):
    """error = a (m/edge)^p: the power by least squares of the logarithms, a raised until no point lies above. Returns a, p, the largest factor
    between a point and the line of least squares."""
    x, y = np.log([m / e for _, e, *_ in rows]), np.log([d for _, _, d, *_ in rows])
    p, c = np.polyfit(x, y, 1)
    off = y - (p * x + c)
    return float(math.exp(c + off.max())), float(p), float(math.exp(np.abs(off).max()))


def fit(folder, problem, write=False, results=os.path.join(HERE, "results")):
    v, m, kept = Verdict(), unit(problem, folder), {}
    measured = measure(problem, folder)
    print(f"{problem}: distances counted in {m:.4f}")
    arrival(v, measured, problem)
    for (q, kind), rows in measured.items():
        v.note(f"{q}, {kind}: " + ", ".join(f"{d:.3e} with the edge at {e:g} = {e / m:.1f}" for _, e, d, *_ in rows))
        falls = [a[2] / b[2] if b[2] > 0 else math.inf for a, b in zip(rows, rows[1:])]
        d2 = min(falls) >= D2
        v.say(d2, f"D2 {q}, {kind}: smaller by {', '.join(f'{f:.2f}' for f in falls)} at each doubling, asked for {D2:g}")
        if len(rows) < 3:
            v.note(f"D3 {q}, {kind}: not judged, {len(rows)} edges")
            continue
        a, p, off = rule(rows, m)
        d3 = off <= D3
        v.say(d3, f"D3 {q}, {kind}: every point within a factor {off:.2f} of a power, allowed {D3:g}; error = {a:.3g} (m/edge)^{p:.2f}")
        kept[f"{q}, {kind}"] = dict(a=a, p=p, rule=bool(d2 and d3), nearest=rows[0][1] / m, farthest=rows[-1][1] / m)
    if write and kept:
        os.makedirs(results, exist_ok=True)
        with open(os.path.join(results, f"rule_{problem}.json"), "x") as f:   # (never written over)
            json.dump(kept, f, indent=1)
            f.write("\n")
    return v.end()


def blind(folder, case, problem, results=os.path.join(HERE, "results")):
    path = os.path.join(results, f"rule_{problem}.json")
    if not os.path.exists(path):
        raise Missing(f"{path} is not there: the rule is kept before the blind case is read")
    with open(path) as f:
        kept = json.load(f)
    v, m = Verdict(), unit(case, folder)
    measured = measure(case, folder)
    print(f"{case} against the rule of {problem}: distances counted in {m:.4f}")
    arrival(v, measured, case)
    for (q, kind), rows in measured.items():
        k = kept.get(f"{q}, {kind}")
        if k is None or not k["rule"]:
            v.note(f"{q}, {kind}: no rule was kept; measured " + ", ".join(f"{d:.3e} at {e:g}" for _, e, d, *_ in rows))
            continue
        for _, e, d, *_ in rows:
            says = k["a"] * (m / e) ** k["p"]
            inside = k["nearest"] * (1 - 1e-9) <= e / m <= k["farthest"] * (1 + 1e-9)
            part = f"{q}, {kind}, edge {e:g} = {e / m:.1f}{'' if inside else ' (outside the distances of the rule)'}: {d:.3e}, the rule says {says:.3e}"
            v.say(d <= D4 * says, f"D4 {part}; {d / says:.2f} of it, allowed {D4:g}")
            v.say(d >= D5 * says, f"D5 {part}; at least {D5} of it")
    return v.end()


def main(a):
    try:
        if a[:1] == ["fit"] and len([x for x in a if x != "--write"]) == 3:
            return fit(a[1], a[2], "--write" in a)
        if a[:1] == ["blind"] and len(a) == 4:
            return blind(a[1], a[2], a[3])
        print(__doc__)
    except Missing as e:
        print(f"not judged: {e}")
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
