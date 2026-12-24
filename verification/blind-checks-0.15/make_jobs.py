#!/usr/bin/env python3
"""Writes jobs.txt, the runs of PLAN.md: SET PROGRAM ARGUMENTS..., longest first. The file is kept in the repository; judge.py reads the same names.

    dg  ten_checks_diagnosis TEST RHO SCHEME KO KAPPA COURANT T_END GAUGE [KEY=VALUE ...]
    ref ../ten-checks/scripts/diagnosis/lapse_reference.py A N T_END EVERY plain|shifted
    st  blind_stars NAME"""
import os
RHOS = (3, 6, 8)
# amplitude of the wave: end time 60 (0.1/A)^2 and points of the two reference solutions
WAVES = {"0.03": (666, 400, 800), "0.04": (374, 400, 800)}
# paper: its stars; the time in point-steps is a guess for the order of the list only
STARS = {"macedo": ("mini-II", "massive-I", "massive-II"), "solitonic": ("solitonic-I", "solitonic-II"),
         "compact-boson": ("compact-BS1", "compact-BS2", "compact-BS3"), "compact-proca": ("compact-PS1", "compact-PS2", "compact-PS3"), "sanchis": ("PS00", "PS0")}


def jobs():
    j = []
    for r in RHOS:
        for f in ("z4c", "ccz4"):
            j.append(("collapsing", "dg", f"gowdy-collapsing {r} {f} 0.05 1 0.25 1000 specified"))
    for a, (t, *points) in WAVES.items():
        for kind in ("plain", "shifted"):
            for r in (4, 8):
                j.append(("waves", "dg", f"{'shifted-' if kind == 'shifted' else ''}gauge-wave-{a} {r} z4c 0.02 0 0.25 {t} puncture-ch every=2"))
            for n in points:
                j.append(("waves", "ref", f"{a} {n} {t} 2 {kind}"))
    for group in STARS.values():
        for s in group:
            j.append(("stars", "st", s))

    def cost(x):
        a = x[2].split()
        if x[1] == "st":
            return 5e8 if "compact" in a[0] else 1e8
        return int(a[1]) ** 2 * float(a[2]) * 2 if x[1] == "ref" else (50 * int(a[1])) ** 2 * float(a[6]) / float(a[5])
    return sorted(j, key=cost, reverse=True)


if __name__ == "__main__":
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "jobs.txt"), "w") as f:
        f.writelines(" ".join(x) + "\n" for x in jobs())
