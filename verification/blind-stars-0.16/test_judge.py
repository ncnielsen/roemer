#!/usr/bin/env python3
"""The judge with invented data: each criterion just inside and just outside, missing rows, values that are no numbers."""
import judge

HEAD = "star,quantity,printed,unit,ours,difference,half_step"


def passes(change=None, tail="# returned,9,no_solution,0", drop=False):
    rows = [["s%d" % s, "q%d" % q, "1", "1e-3", "1", "0.99", "-0.24"] for s in range(2) for q in range(3)]
    if change:
        rows[4][change[0]] = change[1]
    if drop:
        rows.pop()
    return not judge.table([HEAD] + [",".join(r) for r in rows] + ([tail] if tail else []), 2, 3)[0]


assert passes() and passes((5, "-1.0")) and passes((6, "0.25"))
for bad in [(5, "1.01"), (5, "-1.01"), (5, "NaN"), (5, "inf"), (6, "0.26"), (6, "-0.26"), (6, "NaN"), (6, "inf")]:
    assert not passes(bad), bad
assert not passes(drop=True) and not passes(tail="# returned,9,no_solution,1") and not passes(tail=None)
print("the judge is right in 14 cases")
