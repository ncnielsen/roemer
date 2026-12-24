#!/usr/bin/env python3
"""Writes jobs.txt, the runs of PLAN.md: SET PROGRAM SETTINGS ARGUMENTS..., cheapest first. The file is kept in the repository; judge.py reads the same names.

    tb  ten_checks_testbeds TEST RHO SCHEME KO KAPPA COURANT T_END GAUGE [EVERY]       (SETTINGS: environment, joined by commas, or -)
    dg  ten_checks_diagnosis TEST RHO SCHEME KO KAPPA COURANT T_END GAUGE [KEY=VALUE ...]
    ref ../ten-checks/scripts/diagnosis/lapse_reference.py A N T_END EVERY plain|shifted"""
import os
R = (1, 2, 4)
# amplitude of the wave: end time and points of the two reference solutions
WAVES = {"0.07": (120, 400, 800), "0.06": (166, 400, 800), "0.08": (92, 400, 800)}
SAMPLES = {"noise_0": "IMPOSE=1", "noise_1": "IMPOSE=1,NOISE_SEED=1", "noise_2": "IMPOSE=1,NOISE_SEED=2", "noise_default": "-"}
PAPER = "project=trace gam=exact"  # Daverio et al.: tr A removed after every substep, Gamma from the exact derivative
D18_RATES = ("ktheta=2", "ktheta=1")  # damping of Theta at 2 kappa alpha, and at kappa alpha as printed


def jobs():
    j = []
    for r in R:
        for s, env in SAMPLES.items():
            for f in ("z4c", "ccz4"):
                for k in (0, 1):
                    j.append((s, "tb", env, f"robust-stability {r} {f} 0 {k} 0.1 10 specified 0.02"))
                j.append((s, "tb", env, f"robust-stability {r} {f} 0 0 0.5 1000 specified"))
            j.append((s, "tb", env, f"robust-stability {r} z4c 0.02 0.02 0.5 1000 puncture-ch"))
        for f in ("z4c", "ccz4"):
            j.append(("collapsing", "dg", "-", f"gowdy-collapsing {r} {f} 0.05 1 0.25 1000 specified"))
            j.append(("expanding", "dg", "-", f"gowdy-expanding {r} {f} 0.05 1 0.25 45 algebraic kscale=option"))
        for d in D18_RATES:
            j.append(("collapsing", "dg", "-", f"gowdy-collapsing {r} d18 0.05 1 0.25 1000 specified {d} {PAPER}"))
            j.append(("expanding", "dg", "-", f"gowdy-expanding {r} d18 0.05 1 0.25 45 algebraic kscale=none {d} {PAPER}"))
        for a, (t, *_) in WAVES.items():
            for kind in ("", "shifted-"):
                j.append(("waves", "dg", "-", f"{kind}gauge-wave-{a} {r} z4c 0.02 0 0.25 {t} puncture-ch every=2"))
    for a, (t, *points) in WAVES.items():
        for n in points:
            for kind in ("plain", "shifted"):
                j.append(("waves", "ref", "-", f"{a} {n} {t} 2 {kind}"))

    def cost(x):  # point-steps, about; the reference programs in the same measure
        a = x[3].split()
        return int(a[1]) ** 2 * float(a[2]) * 2 if x[1] == "ref" else (50 * int(a[1])) ** 2 * float(a[6]) / float(a[5])
    return sorted(j, key=cost)


def name(job):
    return job[0] + "/" + ("ref_" if job[1] == "ref" else "") + job[3].replace(" ", "_") + ".csv"


if __name__ == "__main__":
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "jobs.txt"), "w") as f:
        f.writelines(" ".join(x) + "\n" for x in jobs())
