#!/usr/bin/env python3
"""The other code's gauge wave A = 0.1 to t = 200: collapse.py input POINTS > wave.par   |   collapse.py judge FOLDER   (PLAN_collapse.md)"""
import os, subprocess, sys

OURS, WITHIN = 142.50, 1.75          # our BSSN at 200 points; its change from 100 to 200 points

if sys.argv[1] == "input":
    n = int(sys.argv[2])
    here = os.path.dirname(os.path.abspath(__file__))
    s = subprocess.run([sys.executable, here + "/inputs.py", "0.1", str(n // 50), "200"], capture_output=True, text=True, check=True).stdout
    s = s[: s.index("IOBasic::outInfo_every")]
    print(s + f'''IOBasic::outInfo_every = {40 * n}
IOBasic::outInfo_vars = "ADMBase::alp"
IOScalar::outScalar_every = {n}
IOScalar::outScalar_reductions = "minimum maximum"
IOScalar::outScalar_vars = "ADMBase::alp ADMBase::gxx ADMBase::gyy ADMBase::betax ML_ADMConstraints::H"
CarpetIOASCII::out_precision = 17
CarpetIOASCII::out1D_every = {8 * n}
CarpetIOASCII::out1D_vars = "ADMBase::alp ADMBase::gxx ADMBase::gyy"
CarpetIOASCII::out1D_x = yes
CarpetIOASCII::out1D_y = no
CarpetIOASCII::out1D_z = no
CarpetIOASCII::out1D_d = no
CarpetIOASCII::compact_format = yes''')
else:
    import numpy as np
    when = {}
    for n in (100, 200):
        d = np.genfromtxt(f"{sys.argv[2]}/c_{n}/alp.maximum.asc")
        t, a = d[:, 1], d[:, 2]
        bad, low = ~np.isfinite(a), a < 0.5
        first = lambda q: t[np.argmax(q)] if q.any() else np.inf
        when[n] = np.inf if first(bad) <= first(low) else first(low)
        print(f"{n} points: written to t = {t[-1]:g}; largest lapse below 0.5 first at {first(low):g}; not finite first at {first(bad):g}")
        if t[-1] < 199.9 and not low.any() and not bad.any():
            sys.exit("NOT JUDGED: the run is not complete")
        if first(bad) <= first(low) and bad.any():
            sys.exit("ANSWER: it breaks down before its lapse falls; not comparable")
    a, b = when[100], when[200]
    if np.isinf(b):
        print("ANSWER: the other code's wave does not collapse by t = 200" + ("" if np.isinf(a) else " at 200 points, though at 100 points it does"))
    elif abs(b - OURS) <= WITHIN:
        print(f"ANSWER: alike: {b:g} against our {OURS:g} (within {WITHIN:g})")
    elif abs(b - OURS) < abs(a - b):
        print(f"ANSWER: it collapses too, at {b:g} against our {OURS:g}; not resolved: its own change with the grid is larger")
    else:
        print(f"ANSWER: it collapses too, but at another time: {b:g} against our {OURS:g}")
