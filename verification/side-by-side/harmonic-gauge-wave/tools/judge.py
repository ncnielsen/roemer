#!/usr/bin/env python3
"""The other code's gauge wave by ../PLAN.md, section 8: judge.py FOLDER     (needs h5py)

FOLDER holds p<points>_a<A>_rho<rho>/GhGaugeWave1DReductions.h5. Ends with 0 if there is an answer, 2 if a run is missing."""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AMPLITUDES, RHOS, ORDER, IN_STEP = ("0.01", "0.1"), (1, 2, 4), (3.5, 4.5), 0.3        # check 8, unchanged
SETS = {4: "4 points an element (order 4 as ours, 32 rho points a wavelength)", 6: "6 points an element (order 6, 48 rho points)"}


def ours():
    out = {}
    for a in AMPLITUDES:
        for r in RHOS:
            with open(f"{HERE}/../ours/a{a}_rho{r}.csv") as f:
                out[a, r] = {int(float(q["t"])): float(q["linf_gxx"]) for q in csv.DictReader(f)}
    return out


def paper():
    with open(f"{HERE}/../ours/babiuc_fig7.csv") as f:
        return {(r["amplitude"], int(r["rho"]), int(r["t"])): float(r["linf_gxx"]) for r in csv.DictReader(f)}


def theirs(path):
    """{crossing time: largest |error of g_xx|}"""
    import h5py
    with h5py.File(path) as f:
        d = f["Errors.dat"] if "Errors.dat" in f else f["Errors"]
        names = [n.decode() if isinstance(n, bytes) else str(n) for n in d.attrs["Legend"]]
        y = d[:]
    pick = lambda kind: [i for i, n in enumerate(names) if kind in n and "Error(SpacetimeMetric)" in n and n.rstrip(")").endswith("xx")]
    hi, lo = pick("Max"), pick("Min")
    assert len(hi) == len(lo) == 1, names
    return {int(round(r[0])): max(r[hi[0]], -r[lo[0]]) if np.isfinite(r).all() else math.inf for r in y}


def complete(d):
    return all(t in d and math.isfinite(d[t]) for t in range(0, 1001, 10))


def power(d):
    """The error grows like t to this power between 500 and 1000 (1: a wave that lags steadily)."""
    return math.log2(d[1000] / d[500]) if complete(d) and d[500] > 1e-9 else None


def check(runs, reference):
    """Check 8's criteria for one set of six runs; the answer is a list of (text, True / False / None)."""
    out = []
    for a in AMPLITUDES:
        last = {}
        for r in RHOS:
            d = runs[a, r]
            if not complete(d):
                out.append((f"8a A = {a}, rho = {r}: does not reach 1000 with finite values", False))
                continue
            out.append((f"8a A = {a}, rho = {r}: runs to 1000", True))
            worst, t = max((d[t] / reference[a, r, t], t) for t in range(100, 1001, 10))
            out.append((f"8b A = {a}, rho = {r}: largest error over the paper's, from T = 100 on: {worst:.3g} (at {t})", worst <= 1))
            last[r] = d[1000]
        for lo, hi in ((1, 2), (2, 4)):
            if lo not in last or hi not in last:
                out.append((f"8c A = {a}, rho = {lo} to {hi}: no order, a run ended early", False))
            elif last[lo] > IN_STEP * float(a):
                out.append((f"8c A = {a}, rho = {lo} to {hi}: out of step at rho = {lo} (error {last[lo]:.3g})", None if lo == 1 else False))
            else:
                p = math.log2(last[lo] / max(last[hi], 1e-300))
                out.append((f"8c A = {a}, rho = {lo} to {hi}: order {p:.2f} at T = 1000{' (above 4.5: more accurate than the criterion expects)' if p > ORDER[1] else ''}", ORDER[0] <= p <= ORDER[1]))
    return out


def word(runs, reference):
    """The answer for the strong wave on the coarsest grid, where ours misses 8a/8b."""
    d = runs["0.1", 1]
    if not complete(d) or max(d[t] / reference["0.1", 1, t] for t in range(100, 1001, 10)) > 1:
        return "alike"
    p = power(d)
    if p is None:
        return "ours alone"
    return "same kind of growth, smaller" if p >= 1.5 else "ours alone"


MEANING = {"alike": "their strong wave misses on the coarsest grid too",
           "same kind of growth, smaller": "theirs stays below the paper's error, but its error also grows faster than a steady lag",
           "ours alone": "theirs stays below the paper's error and does not grow faster than a steady lag"}


def main(folder):
    mine, reference, words, missing = ours(), paper(), [], []
    print("ours, power of t from 500 to 1000:", ", ".join(f"A = {a} rho = {r}: {power(mine[a, r]):.2f}" for a in AMPLITUDES for r in RHOS))
    for points, title in SETS.items():
        runs = {}
        for a in AMPLITUDES:
            for r in RHOS:
                p = f"{folder}/p{points}_a{a}_rho{r}/GhGaugeWave1DReductions.h5"
                if os.path.exists(p):
                    runs[a, r] = theirs(p)
                else:
                    missing.append(p)
        if len(runs) < 6:
            continue
        print(f"\n{title}")
        for (a, r), d in runs.items():
            if complete(d):
                p = power(d)
                print(f"  A = {a}, rho = {r}: error at 1000 {d[1000]:.2e}, ours {mine[a, r][1000]:.2e}; power of t {'not read' if p is None else format(p, '.2f')}")
        for text, ok in check(runs, reference):
            print(f"  {'reported' if ok is None else 'met     ' if ok else 'MISSED  '} {text}")
        words.append(word(runs, reference))
        print(f"  WORD: {words[-1]} ({MEANING[words[-1]]})")
    for p in missing:
        print("not there:", p)
    if missing:
        return 2
    print("\nANSWER:", words[0] if words[0] == words[1] else f"the two sets differ ({' / '.join(words)}): no conclusion")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
