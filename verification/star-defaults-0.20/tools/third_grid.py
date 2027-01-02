#!/usr/bin/env python3
"""Section 18 of ../PLAN.md: the magnetised star at 0.1875, the settings `kept` beside the defaults.  third_grid.py FOLDER"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import judge

H = {"h0375": 0.375, "h025": 0.25, "h01875": 0.1875}


def verdict(d, c):
    """(criterion, met, words) for the finest grid: d the defaults, c `kept`."""
    return [
        ("A: no more magnetic energy lost than with the defaults", abs(c["loss"]) <= abs(d["loss"]), f"{c['loss']:.4g} against {d['loss']:.4g}"),
        ("B: the loss is smaller than at 0.25", abs(c["loss"]) < abs(c["before"]), f"{c['loss']:.4g} after {c['before']:.4g}"),
        ("C: divergence times h / B at most 1e-12", c["div"] <= 1e-12, f"{c['div']:.3g}"),
        ("C: at most 1e-4 of the energy outside the star", c["outside"] is not None and c["outside"] <= 1e-4, str(c["outside"])),
        ("C: rest mass changes by at most 5e-4, and at most 5e-5 more than with the defaults", c["rest"] <= min(5e-4, d["rest"] + 5e-5), f"{c['rest']:.3g} against {d['rest']:.3g}"),
        ("C: central density at most 1.05 times the defaults' change", c["rho"] <= 1.05 * d["rho"], f"{c['rho']:.4g} against {d['rho']:.4g}"),
    ]


if __name__ == "__main__":
    v = {}
    for g, h in H.items():
        for s in ("default", "kept"):
            v[g, s] = judge.read(judge.Run(sys.argv[1], f"magnetised_{g}_{s}"), judge.magnetised, h)
            print(g, s, {k: float(f"{x:.4g}") if x is not None else None for k, x in v[g, s].items()})
    for s in ("default", "kept"):
        a, b, c = (v[g, s]["loss"] for g in H)
        print(s, "order of the loss: 0.375 to 0.25 %.2f, 0.25 to 0.1875 %.2f" % (math.log(a / b) / math.log(1.5), math.log(b / c) / math.log(4 / 3)))
    new = dict(v["h01875", "kept"], before=v["h025", "kept"]["loss"])
    out = verdict(v["h01875", "default"], new)
    for what, met, words in out:
        print("met   " if met else "MISSED", what, words)
    print("SECTION 18:", "MET" if all(m for _, m, _ in out) else "MISSED")
