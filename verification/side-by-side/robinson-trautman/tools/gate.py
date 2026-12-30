"""The gate of ../PLAN.md, section 6: the first run (A = 0.1, l = 8) must give the exact wave's modes l = 2 to 1 part in 1000. gate.py FOLDER"""
import sys

import judge
import rt

wave = rt.Wave(0.1, -rt.RADIUS - 0.2, -rt.RADIUS + judge.END + 0.5)
data = judge.load(f"{sys.argv[1]}/a0.1/l8/CharacteristicExtractReduction.h5", 6)
r = judge.error(wave, (data[0], data[1][:, :5], data[2][:, :5]), 4)
print("gate:", "the run is too short" if r is None else f"modes l = 2, news {r[0]:.1e}, strain {r[1]:.1e}, allowed 1e-3")
sys.exit(0 if r and max(r[:2]) <= 1e-3 else 1)
