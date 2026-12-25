#!/usr/bin/env python3
"""Check 3 of PLAN.md: python3 one_step.py PROGRAM THEIRS.all WORK GAMMA (that of the other code's run: 2, or 2.00001 for the first pair)
Roemer's own step from the other code's state, with each option: what is left of the difference (root mean square)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../trace"))
import star_steps as s

program, theirs, work, gamma = sys.argv[1:5]
_, b = s.states(theirs)
FIELDS = {"D": [22], "S": range(23, 26), "tau": [26]}
OPTIONS = {"neither": [], "four points": ["face=four_point"], "K rho^2": ["coldk=100"], "both": ["face=four_point", "coldk=100"]}
met = True
for k in range(4):
    print(f"step {k + 1}: left of the difference, Gamma = {gamma:7}      inside: D, S, tau            surface: D, S, tau")
    err = {n: b[k + 1] - s.step(program, work, b[k], f"gamma={gamma}", *w) for n, w in OPTIONS.items()}
    gas = (b[k + 1][27] > 1.5e-10) & ((b[k + 1] - err["neither"])[27] > 1.5e-10)
    for name, e in err.items():
        row = [s.rms(e, f, z) / s.rms(err["neither"], f, z) for z in (s.INBOX & s.ZONES["inside"], s.INBOX & s.ZONES["surface"] & gas) for f in FIELDS.values()]
        print(f"  {name:12}                                     " + " ".join(f"{x:8.1%}" for x in row[:3]) + "   " + " ".join(f"{x:8.1%}" for x in row[3:]))
        if name == "both":
            met &= max(row) <= 0.1
print("the criterion, at most 10 % with both:", "met" if met else "MISSED")
