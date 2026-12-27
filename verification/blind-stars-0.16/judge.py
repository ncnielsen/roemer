#!/usr/bin/env python3
"""Judge of the blind star checks (PLAN.md). Usage: judge.py FOLDER, with A1.csv ... C2.csv as written by blind_stars_2."""
import csv
import math
import sys

AGREE, OWN = 1.0, 0.25
# stars and printed numbers of each star
TABLES = {"A1": (16, 5), "A2": (5, 6), "A3": (3, 4), "B1": (3, 4), "B2": (3, 3), "C1": (28, 3), "C2": (1, 3)}
# the second reading of A3 and B1 and the wider search for two stars of C1: not blind and in no group (PLAN.md, last sections)
NOT_BLIND = {"A3c": (3, 4), "B1c": (3, 4), "C1c": (2, 3)}
GROUPS = {"very thin wall": ["A1", "A2", "A3"], "mini and massive": ["B1", "B2"], "ultra-compact Proca": ["C1", "C2"]}


def within(text, limit):
    """False also for what is no number."""
    v = float(text)
    return math.isfinite(v) and abs(v) <= limit


def table(lines, stars, numbers):
    """Verdict, misses, largest difference and largest change by half the step."""
    rows = list(csv.DictReader(l for l in lines if not l.startswith("#")))
    tail = [l.split(",") for l in lines if l.startswith("# returned")]
    names = list(dict.fromkeys(r["star"] for r in rows))
    misses = []
    if len(names) != stars or any(sum(r["star"] == n for r in rows) != numbers for n in names):
        misses.append(f"not complete: {len(names)} of {stars} stars, {len(rows)} of {stars * numbers} numbers")
    for r in rows:
        if not within(r["difference"], AGREE):
            misses.append(f"{r['star']} {r['quantity']}: published {r['printed']}, ours {r['ours']}, {r['difference']} units")
        if not within(r["half_step"], OWN):
            misses.append(f"{r['star']} {r['quantity']}: half the step moves it by {r['half_step']} units")
    if len(tail) != 1 or int(tail[0][3]) != 0:
        misses.append("false stars: " + (f"{tail[0][3].strip()} of {tail[0][1]}" if tail else "not counted"))
    largest = [max(rows, key=lambda r: abs(float(r[c])) if math.isfinite(float(r[c])) else math.inf, default=None) for c in ("difference", "half_step")]
    bad = {m.split()[0] for m in misses if m.split()[0] in names}
    return misses, largest, len(names) - len(bad), tail


def main(folder):
    passed = {}
    for name, (stars, numbers) in (TABLES | NOT_BLIND).items():
        try:
            lines = open(f"{folder}/{name}.csv").read().splitlines()
        except FileNotFoundError:
            print(f"{name}: not run\n")
            passed[name] = False
            continue
        misses, (d, h), good, tail = table(lines, stars, numbers)
        passed[name] = not misses
        print(f"{name}: {'PASSED' if not misses else 'FAILED'}, {good} of {stars} stars pass" + (" (NOT BLIND)" if name in NOT_BLIND else ""))
        if d:
            print(f"  largest difference {d['difference']} units ({d['star']}, {d['quantity']}), half the step moves at most {h['half_step']} units ({h['star']}, {h['quantity']})")
        if tail:
            print(f"  stars returned: {tail[0][1]}, of them no solution: {tail[0][3]}")
        for m in misses:
            print(f"  missed: {m}")
        print()
    for group, names in GROUPS.items():
        print(f"{group}: {'PASSED' if all(passed[n] for n in names) else 'FAILED'} ({', '.join(n + (' passed' if passed[n] else ' failed') for n in names)})")


if __name__ == "__main__":
    main(sys.argv[1])
