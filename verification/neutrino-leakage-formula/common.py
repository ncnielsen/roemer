#!/usr/bin/env python3
"""common.py: looked at after the verdicts, no criterion: one common factor D for all stars in both forms of the diffusion time, and how far
the references lie from each other. Reads results/, integrates the leakage again."""
import json, os
import numpy as np
from formula import distance, leak, times
from stars import STARS, profile

here = os.path.dirname(os.path.abspath(__file__))
R = [json.load(open(f"{here}/results/star{i}.json")) for i in range(1, 10)]
REF = {"T1": "T1_0.01", "T2": "T2_0.01", "S": "S_0.02", "T3": "T3_0.01"}
print("largest over smallest L among T1, T2, S (nu_e, anti-nu_e, nu_x), and among T1, T2, S, T3:")
for s in R:
    a = np.array([s[REF[k]]["NL"][1] for k in REF])
    print("  ", s["star"], np.round(a[:3].max(0) / a[:3].min(0), 2), np.array2string(a.max(0) / a.min(0), precision=3))
P = [profile(n, 0.02) for n in STARS]
T = [times(p) for p in P]
print("median of E over stars 2 to 9 with a common factor D:")
for form, name in ((0, "D tau^2/kappa"), (1, "D length tau")):
    for d in ((6, 12, 20, 28, 40) if form == 0 else (2, 3, 4, 6)):
        L = [leak(p, d * t[form]) for p, t in zip(P, T)]
        e = {k: [distance(l, np.array(s[v]["NL"])) for l, s in zip(L, R)] for k, v in REF.items()}
        print(f"  {name}, D = {d:2}:", {k: round(float(np.median(v[1:])), 2) for k, v in e.items()}, "| stars 3, 6, 8 against T1:", [round(e["T1"][i], 2) for i in (2, 5, 7)])
