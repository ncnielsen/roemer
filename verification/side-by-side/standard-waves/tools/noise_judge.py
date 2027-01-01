#!/usr/bin/env python3
"""../PLAN.md, section 12: noise_judge.py OUT"""
import csv, statistics, sys
LIM = {"long": (500, 1000, 3.0), "short": (1, 10, 1.5)}
T = {("long", 1): 1.93, ("long", 2): 3.68, ("short", 1): 0.91, ("short", 2): 1.11}
med = {}
for kind, (a, b, lim) in LIM.items():
    for rho in (1, 2):
        for opt in ("off", "on"):
            q, last = [], []
            for s in (1, 2, 3):
                e = {round(float(r["T"]), 3): float(r["linf_g"]) for r in csv.DictReader(l for l in open(f"{sys.argv[1]}/{kind}_{rho}_{s}_{opt}.csv") if l[0] != "#")}
                q.append(e[b] / e[a]); last.append(e[b])
            med[kind, rho, opt] = statistics.median(q)
            print(f"{kind:5} rho {rho} option {opt:3}  E({b})/E({a}) = {' '.join(f'{x:.2f}' for x in q)}  median {med[kind, rho, opt]:.2f} (allowed {lim}; Toolkit {T[kind, rho]})  E({b}) = {' '.join(f'{x:.2e}' for x in last)}")
for kind, (a, b, lim) in LIM.items():
    ok = lambda o: all(med[kind, r, o] <= lim for r in (1, 2))
    print(kind, "->", "the start" if ok("off") else "the step" if ok("on") else "not decided")
