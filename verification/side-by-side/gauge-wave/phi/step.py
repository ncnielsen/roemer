#!/usr/bin/env python3
"""Part 2 of PLAN.md: python3 step.py PROGRAM KNOWN FOLDER"""
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "../../trace"))
import tracer as tr  # noqa: E402

ORDER = ["chi", *["gt_" + c for c in ("xx", "xy", "xz", "yy", "yz", "zz")], "K_hat", *["At_" + c for c in ("xx", "xy", "xz", "yy", "yz", "zz")],
         "Theta", "Gamt_x", "Gamt_y", "Gamt_z", "alpha", "beta_x", "beta_y", "beta_z"]
PLACES = dict(re.findall(r"pub const Z_([A-Z]+): usize = (\d+);", open(os.path.join(HERE, "../../../../solver/src/spacetime/z4c.rs")).read()))
for name, field in {"CHI": "chi", "GT": "gt_xx", "KHAT": "K_hat", "AT": "At_xx", "THETA": "Theta", "GAM": "Gamt_x", "ALPHA": "alpha", "BETA": "beta_x"}.items():
    assert ORDER.index(field) == int(PLACES[name]), f"{field} is not where the solver has it"
JUDGED = ["At_xx", "At_yy", "K_hat", "Gamt_x"]
CASES = [("chi, as the solver", "chi", "0"), ("chi, trace out", "chi", "1"), ("phi", "phi", "0"), ("phi, trace out", "phi", "1")]
program, known, out = sys.argv[1:]


def load(k):
    head, v = tr.read(f"{known}/{k:06d}.state")
    v = v.reshape(-1, len(head["fields"]))
    return head, np.stack([v[:, head["fields"].index(f)] if f in head["fields"] else np.zeros(len(v)) for f in ORDER], axis=1)


head, start = load(0)
np.savetxt(f"{out}/start.txt", start, fmt="%.17g")
for steps in (1, 20):
    then, theirs = load(steps)
    assert abs(then["time"] - 0.0025 * steps) < 1e-12
    print(f"after {steps} step(s): largest difference from the other code, and as a part of the first line")
    first = None
    for name, which, trace in CASES:
        subprocess.run([program, "step", f"{out}/start.txt", f"{out}/end.txt", "bssn", str(head["spacing"][0]), "0.0025", str(steps), which, trace], check=True)
        d = np.abs(np.loadtxt(f"{out}/end.txt") - theirs).max(axis=0)
        first = d if first is None else first
        print(f"  {name:20}" + "".join(f"  {f} {d[ORDER.index(f)]:.2e} ({d[ORDER.index(f)] / first[ORDER.index(f)]:7.2%})" for f in JUDGED))
        print(f"  {'':20}  all others at most {max(d[i] for i, f in enumerate(ORDER) if f not in JUDGED):.1e}")
    worst = max(d[ORDER.index(f)] / first[ORDER.index(f)] for f in JUDGED)
    print(f"  phi, trace out: at most {worst:.2%} is left: {'EXPLAINED' if worst <= 0.05 else 'NOT EXPLAINED'} (limit 5 %)")
